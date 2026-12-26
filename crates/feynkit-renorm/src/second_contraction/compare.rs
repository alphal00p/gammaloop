//! The comparison of rung C on the FROZEN files of the DOT-only mode (the reference text of `networks/formats.rs`):
//! per class, production's coordinates (`<dir>/<class>/coordinates.jsonl`) expanded through the basis expressions
//! WRITTEN in its `class_bases.jsonl` line (evaluated with the second contraction's own tables) against the
//! brute-force contraction, at every external tuple in class-leg order.
//!
//! Also compared, each difference a failure naming class, graph and decoration: the sets of (graph, decoration) pairs
//! (DOTs and rules against `networks.jsonl` against `coordinates.jsonl`); the LEG JOIN (mine, [`super::join`],
//! against the one written per class leg in `networks.jsonl`: external index, edge, edge particle, vertex, vertex
//! slot, particle, state; and against the class line's `external_index`); the occurrences (every DOT vertex, its
//! rule, the row and label the decoration chooses); the class legs' slots against the model's particles; the Gram
//! matrix written in the class line against the one of this evaluation of the written elements (a difference means a
//! head is read differently). A non-empty `dimension_factor` is refused (the SM binds every dimension).

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};

use super::basis::{Element, Slot, groups_of, inner, slots_of};
use super::contract::{bind_class, contract, decorations};
use super::dot::DotGraph;
use super::invariance::{LegSpace, decode};
use super::join::LegJoin;
use super::num::K;
use super::tables::{Group, Tables};
use super::vertex::{ModelData, VertexTensors, label_rows};
use super::{Result, SecondError};

fn rec(what: impl Into<String>) -> SecondError {
    SecondError::Record(what.into())
}

/// A class line of `class_bases.jsonl`, as read.
pub struct ClassLine {
    pub class: String,
    pub status: String,
    pub raw: Value,
    /// Class fields in class order.
    pub fields: Vec<String>,
    pub legs: Vec<Value>,
    pub spaces: Vec<LegSpace>,
    pub slots: Vec<Vec<Slot>>,
    pub elements: Vec<Element>,
    pub gram: Vec<Vec<K>>,
}

/// Reads the line of `class` from `class_bases.jsonl`.
///
/// # Errors
///
/// A missing line, schema or key; a class leg whose slots disagree with the model's particle; an element refused by
/// [`Element::parse`], by name.
pub fn read_class_line(text: &str, class: &str, mm: &ModelData) -> Result<ClassLine> {
    let mut found = None;
    for (n, line) in text.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let v: Value = serde_json::from_str(line)
            .map_err(|e| rec(format!("class_bases.jsonl line {}: {e}", n + 1)))?;
        if v["schema"].as_str() != Some("gamma5.multiplet.class_basis/1") {
            return Err(rec(format!(
                "class_bases.jsonl line {}: schema {}",
                n + 1,
                v["schema"]
            )));
        }
        if v["class"].as_str() == Some(class) {
            if found.is_some() {
                return Err(rec(format!("class_bases.jsonl: class {class} twice")));
            }
            found = Some(v);
        }
    }
    let raw =
        found.ok_or_else(|| rec(format!("class_bases.jsonl has no line for class {class}")))?;
    // The sha256 of the model FILE the outputs were made from must be the file I read
    if raw["model_file_sha256"].as_str() != Some(mm.sha256.as_str()) {
        return Err(rec(format!(
            "class {class}: model_file_sha256 {} is not the sha256 {} of the model file I read",
            raw["model_file_sha256"], mm.sha256
        )));
    }
    let status = raw["status"].as_str().unwrap_or_default().to_owned();
    let legs: Vec<Value> = raw["legs"]
        .as_array()
        .ok_or_else(|| rec(format!("class {class}: no legs")))?
        .clone();
    for (k, l) in legs.iter().enumerate() {
        if l["leg"].as_u64() != Some(k as u64 + 1) {
            return Err(rec(format!("class {class}: legs[{k}] is leg {}", l["leg"])));
        }
    }
    let fields: Vec<String> = legs
        .iter()
        .map(|l| l["particle"].as_str().unwrap_or_default().to_owned())
        .collect();
    let spaces: Vec<LegSpace> = fields
        .iter()
        .map(|p| mm.particle_of_class_field(p).map(|x| x.space))
        .collect::<Result<_>>()?;
    let mut out = ClassLine {
        class: class.to_owned(),
        status,
        legs: legs.clone(),
        fields,
        spaces,
        slots: Vec::new(),
        elements: Vec::new(),
        gram: Vec::new(),
        raw: raw.clone(),
    };
    let basis = &raw["basis"];
    if basis.is_null() {
        return Ok(out);
    }
    let what = format!("class {class}");
    let groups = groups_of(&raw, &what)?;
    // the basis groups must be groups of heads, of the same kind and rank
    for g in basis["groups"].as_array().into_iter().flatten() {
        let name = g["group"].as_str().unwrap_or_default();
        let want = match (g["kind"].as_str(), g["n"].as_u64()) {
            (Some("SU"), Some(2)) => Some(Group::Su2),
            (Some("SU"), Some(3)) => Some(Group::Su3),
            _ => None,
        };
        if groups.get(name).map(|h| h.group) != want {
            return Err(rec(format!(
                "class {class}: basis group {name} ({}, {}) is not a group of heads of that kind",
                g["kind"], g["n"]
            )));
        }
    }
    out.slots = legs
        .iter()
        .map(|l| slots_of(l, &groups, &what))
        .collect::<Result<_>>()?;
    // the slots written for each leg must be the model particle's: one slot per group, of its representation
    for (k, (s, sp)) in out.slots.iter().zip(&out.spaces).enumerate() {
        let su2: Vec<_> = s
            .iter()
            .filter(|x| x.group == Group::Su2)
            .map(|x| x.rep)
            .collect();
        let col: Vec<_> = s
            .iter()
            .filter(|x| x.group == Group::Su3)
            .map(|x| x.rep)
            .collect();
        if su2 != sp.su2.into_iter().collect::<Vec<_>>()
            || col != sp.colour.into_iter().collect::<Vec<_>>()
        {
            return Err(rec(format!(
                "class {class} leg {} ({}): written slots {s:?}, the model's particle {}",
                k + 1,
                out.fields[k],
                sp.text()
            )));
        }
    }
    for e in basis["elements"].as_array().into_iter().flatten() {
        out.elements
            .push(Element::parse(e, &groups, &out.slots, class)?);
    }
    if out.elements.iter().enumerate().any(|(i, e)| e.j != i) {
        return Err(rec(format!(
            "class {class}: elements not numbered 0, 1, .."
        )));
    }
    for row in basis["gram"].as_array().into_iter().flatten() {
        out.gram.push(
            row.as_array()
                .ok_or_else(|| rec(format!("class {class}: gram row")))?
                .iter()
                .map(|x| K::parse(x.as_str().unwrap_or_default()))
                .collect::<Result<_>>()?,
        );
    }
    Ok(out)
}

pub fn labels_of(v: &Value) -> Vec<(i64, i64)> {
    v.as_array()
        .into_iter()
        .flatten()
        .map(|p| {
            (
                p[0].as_i64().unwrap_or(i64::MIN),
                p[1].as_i64().unwrap_or(i64::MIN),
            )
        })
        .collect()
}

/// Lines of a per-class file keyed by (graph, decoration).
///
/// # Errors
///
/// An unreadable line, another schema or class, a pair twice, labels not ascending, by name.
pub fn read_lines(
    text: &str,
    schema: &str,
    class: &str,
) -> Result<BTreeMap<(String, Vec<(i64, i64)>), Value>> {
    let mut out = BTreeMap::new();
    for (n, line) in text.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let v: Value =
            serde_json::from_str(line).map_err(|e| rec(format!("{schema} line {}: {e}", n + 1)))?;
        if v["schema"].as_str() != Some(schema) || v["class"].as_str() != Some(class) {
            return Err(rec(format!(
                "{schema} line {}: schema {} class {}",
                n + 1,
                v["schema"],
                v["class"]
            )));
        }
        let graph = v["graph"].as_str().unwrap_or_default().to_owned();
        let labels = labels_of(&v["labels"]);
        if labels.windows(2).any(|w| w[0] >= w[1]) {
            return Err(rec(format!(
                "{schema} line {}: labels {labels:?} not ascending",
                n + 1
            )));
        }
        if out.insert((graph.clone(), labels.clone()), v).is_some() {
            return Err(rec(format!(
                "{schema}: graph {graph} decoration {labels:?} twice"
            )));
        }
    }
    Ok(out)
}

/// The verdict of one class.
#[derive(Clone, Debug, Default)]
pub struct ClassVerdict {
    pub class: String,
    pub status: String,
    pub graphs: usize,
    pub pairs: usize,
    pub tuples_compared: u64,
    pub assignments: u64,
    pub joins_compared: usize,
    pub failures: Vec<String>,
    /// Graphs with a value disagreement (the comparison at the tuples).
    pub failing_graphs: BTreeSet<String>,
    /// (graph, decoration) pairs with a value disagreement, as `graph|[(label, vertex), ..]`.
    pub failing_pairs: BTreeSet<String>,
    /// Format findings of the written basis (named; not value disagreements).
    pub format_findings: Vec<String>,
    pub cpu_seconds: f64,
}

impl ClassVerdict {
    pub fn passed(&self) -> bool {
        self.failures.is_empty()
    }

    pub fn to_json(&self) -> Value {
        json!({
            "format": "gamma5.mu_second.rungC.verdict/1", "class": self.class, "status": self.status,
            "verdict": if self.passed() { "pass" } else { "fail" },
            "graphs": self.graphs, "pairs": self.pairs, "tuples_compared": self.tuples_compared,
            "assignments": self.assignments, "leg_joins_compared": self.joins_compared, "cpu_seconds": self.cpu_seconds,
            "failures": self.failures.iter().take(50).collect::<Vec<_>>(), "failures_total": self.failures.len(), "failing_graphs": self.failing_graphs, "failing_pairs": self.failing_pairs, "format_findings": self.format_findings,
        })
    }
}

fn tuple_text(legs: &[LegSpace], names: &[String], flat: usize) -> String {
    let dims: Vec<usize> = legs.iter().map(LegSpace::dim).collect();
    decode(flat, &dims)
        .iter()
        .zip(legs)
        .zip(names)
        .map(|((c, l), n)| {
            let (s, k) = l.split(*c);
            format!("{n}[su2 {}, colour {}]", s + 1, k + 1)
        })
        .collect::<Vec<_>>()
        .join(" ")
}

/// My join against the one written in a networks line and in the class line; the differences.
fn join_differences(mine: &[LegJoin], line: &Value, class_line: &ClassLine) -> Vec<String> {
    let mut out = Vec::new();
    let theirs = line["legs"].as_array().cloned().unwrap_or_default();
    if theirs.len() != mine.len() {
        out.push(format!(
            "{} legs written, {} derived",
            theirs.len(),
            mine.len()
        ));
        return out;
    }
    for (m, t) in mine.iter().zip(&theirs) {
        let pairs: [(&str, Value, &Value); 8] = [
            ("leg", json!(m.leg), &t["leg"]),
            ("particle", json!(m.particle), &t["particle"]),
            ("state", json!(m.state), &t["state"]),
            (
                "external_index",
                json!(m.external_index),
                &t["external_index"],
            ),
            ("edge", json!(m.edge), &t["edge"]),
            ("edge_particle", json!(m.edge_particle), &t["edge_particle"]),
            ("vertex", json!(m.vertex), &t["vertex"]),
            ("vertex_slot", json!(m.vertex_slot), &t["vertex_slot"]),
        ];
        for (k, a, b) in pairs {
            if a != *b {
                out.push(format!("class leg {}: {k} derived {a}, written {b}", m.leg));
            }
        }
        let cl = &class_line.legs[m.leg - 1];
        if json!(m.external_index) != cl["external_index"] || json!(m.state) != cl["state"] {
            out.push(format!(
                "class leg {}: external_index/state derived {}/{}, the class line writes {}/{}",
                m.leg, m.external_index, m.state, cl["external_index"], cl["state"]
            ));
        }
    }
    out
}

/// Compares one class (module documentation). `dots`: the graph files of the class.
///
/// # Errors
///
/// An unreadable input; every disagreement or refusal is a failure in the verdict, not an error.
pub fn compare_class(
    line: &ClassLine,
    networks: &BTreeMap<(String, Vec<(i64, i64)>), Value>,
    coordinates: &BTreeMap<(String, Vec<(i64, i64)>), Value>,
    dots: &[DotGraph],
    mm: &ModelData,
    tensors: &BTreeMap<String, VertexTensors>,
    tables: &Tables,
) -> Result<ClassVerdict> {
    let start = std::time::Instant::now();
    let class = line.class.as_str();
    let mut v = ClassVerdict {
        class: class.to_owned(),
        status: line.status.clone(),
        graphs: dots.len(),
        ..ClassVerdict::default()
    };
    v.format_findings = line.elements.iter().flat_map(|e| e.notes.clone()).collect();
    if line.status != "generated" {
        if line.status == "no_graphs" && dots.is_empty() && networks.is_empty() {
            v.cpu_seconds = start.elapsed().as_secs_f64();
            return Ok(v);
        }
        v.failures.push(format!(
            "class {class}: status {} with {} graph files and {} networks lines (refusal {})",
            line.status,
            dots.len(),
            networks.len(),
            line.raw["refusal"]
        ));
        return Ok(v);
    }
    if line.raw["basis"].is_null() {
        v.failures.push(format!(
            "class {class}: no basis written (a model without values?): nothing to compare"
        ));
        return Ok(v);
    }
    // this evaluation of the written elements, and its Gram matrix against the written one
    let basis: Vec<Vec<K>> = line
        .elements
        .iter()
        .map(|e| e.evaluate(tables, &line.spaces, &line.slots))
        .collect::<Result<_>>()?;
    for (j, bj) in basis.iter().enumerate() {
        for (k, bk) in basis.iter().enumerate() {
            let g = inner(bj, bk)?;
            let w = line.gram.get(j).and_then(|r| r.get(k)).copied();
            if w != Some(g) {
                v.failures.push(format!(
                    "class {class}: Gram entry ({j},{k}) of the written elements is {g} with my tables, written {}",
                    w.map_or("none".to_owned(), |x| x.text())
                ));
            }
        }
    }
    let mut mine: BTreeSet<(String, Vec<(i64, i64)>)> = BTreeSet::new();
    for dot in dots {
        let (bound, join) = match bind_class(dot, mm, tensors, &line.fields) {
            Ok(b) => b,
            Err(e) => {
                v.failures.push(format!("class {class}: refused: {e}"));
                continue;
            }
        };
        // the DOT's label integers, when present, against the rules' rows
        for dv in &dot.vertices {
            if dv.labels.is_empty() {
                continue;
            }
            let t = &tensors[&dv.rule];
            let want: BTreeSet<(i64, i64)> =
                t.labels.iter().flatten().map(|l| (*l, dv.id)).collect();
            let got: BTreeSet<(i64, i64)> = dv.labels.iter().copied().collect();
            if want != got {
                v.failures.push(format!(
                    "class {class} graph {} vertex {}: the DOT's labels {got:?} are not the rows {want:?} of rule {}",
                    dot.name, dv.id, dv.rule
                ));
            }
        }
        for (dec, mono) in decorations(&bound, tensors) {
            let key = (dot.name.clone(), mono.clone());
            mine.insert(key.clone());
            let (Some(net), Some(co)) = (networks.get(&key), coordinates.get(&key)) else {
                continue;
            };
            v.pairs += 1;
            if net["model_file_sha256"].as_str() != Some(mm.sha256.as_str()) {
                v.failures.push(format!(
                    "class {class} graph {} decoration {mono:?}: networks.jsonl model_file_sha256 {} is not the model file I read",
                    dot.name, net["model_file_sha256"]
                ));
            }
            for d in join_differences(&join, net, line) {
                v.failures.push(format!(
                    "class {class} graph {} decoration {mono:?}: LEG JOIN: {d}",
                    dot.name
                ));
            }
            v.joins_compared += join.len();
            // occurrences: every DOT vertex, its rule, row and label
            let occ = net["occurrences"].as_array().cloned().unwrap_or_default();
            let mut want_occ: Vec<Value> = Vec::new();
            let mut verts: Vec<&super::dot::DotVertex> = dot.vertices.iter().collect();
            verts.sort_by_key(|x| x.id);
            for dv in verts {
                let rows = label_rows(mm.rule(&dv.rule)?)?;
                let row = dec.get(&dv.id).copied().unwrap_or(0);
                want_occ.push(
                    json!({"vertex": dv.id, "rule": dv.rule, "row": row, "label": rows[row]}),
                );
            }
            if occ != want_occ {
                v.failures.push(format!(
                    "class {class} graph {} decoration {mono:?}: occurrences written {}, derived {}",
                    dot.name,
                    Value::Array(occ),
                    Value::Array(want_occ)
                ));
            }
            if co["network_sha256"] != net["network"]["sha256"] {
                v.failures.push(format!(
                    "class {class} graph {} decoration {mono:?}: coordinates.jsonl's network_sha256 is not networks.jsonl's",
                    dot.name
                ));
            }
            let mut c: BTreeMap<usize, K> = BTreeMap::new();
            let mut bad = None;
            for x in co["coordinates"].as_array().into_iter().flatten() {
                let j = x["j"].as_u64().unwrap_or(u64::MAX) as usize;
                if x["dimension_factor"]
                    .as_object()
                    .is_none_or(|m| !m.is_empty())
                {
                    bad = Some(format!(
                        "j={j} has a dimension_factor {} (none is unbound in the SM)",
                        x["dimension_factor"]
                    ));
                }
                if j >= basis.len() {
                    bad = Some(format!(
                        "a coordinate on j={j}, which the basis does not have"
                    ));
                    continue;
                }
                c.insert(j, K::parse(x["value"].as_str().unwrap_or_default())?);
            }
            if c.len() != basis.len() && bad.is_none() {
                bad = Some(format!(
                    "{} coordinates for {} basis elements",
                    c.len(),
                    basis.len()
                ));
            }
            if let Some(b) = bad {
                v.failures.push(format!(
                    "class {class} graph {} decoration {mono:?}: {b} (refused)",
                    dot.name
                ));
                continue;
            }
            let got = match contract(&bound, tensors, &dec) {
                Ok(x) => x,
                Err(e) => {
                    v.failures.push(format!(
                        "class {class} graph {} decoration {mono:?}: refused: {e}",
                        dot.name
                    ));
                    continue;
                }
            };
            v.assignments += got.assignments;
            let total = got.dense.len();
            let mut residual = vec![K::ZERO; total];
            let mut first: Option<(usize, K)> = None;
            for flat in 0..total {
                let mut p = K::ZERO;
                for (j, cj) in &c {
                    let b = &basis[*j];
                    if !cj.is_zero() && !b[flat].is_zero() {
                        p = p.add(&cj.mul(&b[flat])?)?;
                    }
                }
                v.tuples_compared += 1;
                residual[flat] = p.sub(&got.dense[flat])?;
                if first.is_none() && !residual[flat].is_zero() {
                    first = Some((flat, p));
                }
            }
            if let Some((flat, p)) = first {
                v.failing_graphs.insert(dot.name.clone());
                v.failing_pairs.insert(format!("{}|{:?}", dot.name, mono));
                let mut along = Vec::new();
                for (j, b) in basis.iter().enumerate() {
                    let Some(pivot) = (0..total).find(|f| !b[*f].is_zero()) else {
                        continue;
                    };
                    let lambda = residual[pivot].div(&b[pivot])?;
                    let mut fits = !lambda.is_zero();
                    for f in 0..total {
                        if fits && residual[f] != lambda.mul(&b[f])? {
                            fits = false;
                        }
                    }
                    if fits {
                        along.push(format!("j={j} ({lambda} times B_j)"));
                    }
                }
                v.failures.push(format!(
                    "class {class} graph {} decoration {mono:?} tuple {}: production (coordinates through the written \
                     basis) {p}, brute force {}; the difference lies along {}",
                    dot.name,
                    tuple_text(&line.spaces, &line.fields, flat),
                    got.dense[flat],
                    if along.is_empty() { "no single written element".to_owned() } else { along.join(", ") }
                ));
            }
        }
    }
    let net_keys: BTreeSet<_> = networks.keys().cloned().collect();
    let co_keys: BTreeSet<_> = coordinates.keys().cloned().collect();
    for (name, set) in [
        ("networks.jsonl", &net_keys),
        ("coordinates.jsonl", &co_keys),
    ] {
        for m in mine.difference(set) {
            v.failures.push(format!(
                "class {class}: graph {} decoration {:?} is missing from {name} (refused)",
                m.0, m.1
            ));
        }
        for x in set.difference(&mine) {
            v.failures.push(format!(
                "class {class}: {name} has graph {} decoration {:?}, which the graph files and rules do not give (refused)",
                x.0, x.1
            ));
        }
    }
    v.cpu_seconds = start.elapsed().as_secs_f64();
    Ok(v)
}
