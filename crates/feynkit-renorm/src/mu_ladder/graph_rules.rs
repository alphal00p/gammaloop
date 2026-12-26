//! What the graphs of a class hold: per graph its vertex rules and line fields, read from the run's DOTs; per class the
//! rules that occur with their kinds from the multiplet model (leg kinds, operator, rank: a rule of rank above 1 is
//! LABELLED). Used to derive, BEFORE a run, the graphs a planted rule must reach (rung K: the `gh_B` plant fires on the
//! graphs that hold a planted rule and a Yukawa vertex) and to state which kinds of rule a class's graphs hold.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use serde_json::{Value, json};

use crate::group_graphs::dot;

pub type Res<T> = Result<T, String>;

/// The model's rules: rule -> (leg kinds, operator, rank in the index-model block) ([`model_rules`]).
pub type ModelRules = BTreeMap<String, (Vec<String>, String, u64)>;

/// One graph: id, loops, its vertex rules (with multiplicity) and the particles of its internal lines.
#[derive(Clone, Debug)]
pub struct GraphRules {
    pub id: String,
    pub loops: u64,
    pub rules: Vec<String>,
    pub internal_particles: Vec<String>,
}

/// The graphs of a class directory (its `graphs.json` and DOTs).
pub fn read_class(dir: &Path) -> Res<Vec<GraphRules>> {
    let read = |p: &Path| std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()));
    let gj: Value = serde_json::from_str(&read(&dir.join("graphs.json"))?).map_err(|e| e.to_string())?;
    let mut out = Vec::new();
    for e in gj["graphs"].as_array().ok_or("graphs.json: no graphs")? {
        let id = e["id"].as_str().ok_or("graph id")?.to_owned();
        let g = dot::parse(&read(&dir.join(format!("{id}.dot")))?).map_err(|e| format!("{id}: {e}"))?;
        let rules: Vec<String> = g
            .nodes
            .iter()
            .filter_map(|(_, at)| at.get("interaction").cloned())
            .collect();
        let internal_particles: Vec<String> = g
            .edges
            .iter()
            .filter(|(_, _, at)| at.get("external").is_none_or(|s| s == "null"))
            .filter_map(|(_, _, at)| at.get("particle").cloned())
            .collect();
        out.push(GraphRules {
            id,
            loops: e["loops"].as_u64().ok_or("loops")?,
            rules,
            internal_particles,
        });
    }
    out.sort_by(|a, b| a.id.cmp(&b.id));
    Ok(out)
}

/// The model's rules: rule -> (leg kinds, operator, rank in the index-model block). A leg's kind is its particle's:
/// `ghost` (ghost or antighost), `source` (a BRST source), else by spin `vector` (3), `fermion` (2), `scalar` (1)
/// (the rank table's vocabulary); a rule of rank above 1 is LABELLED (one label per row, carrier 2).
pub fn model_rules(model: &Value) -> Res<ModelRules> {
    let mut kind: BTreeMap<&str, &str> = BTreeMap::new();
    for p in model["particles"].as_array().ok_or("model: particles")? {
        let name = p["name"].as_str().ok_or("particle name")?;
        let k = match (p["field_kind"].as_str(), p["spin"].as_i64()) {
            (Some("ghost" | "antighost"), _) => "ghost",
            (Some("brst_source"), _) => "source",
            (Some("field"), Some(3)) => "vector",
            (Some("field"), Some(2)) => "fermion",
            (Some("field"), Some(1)) => "scalar",
            (fk, s) => return Err(format!("particle {name}: no leg kind for field_kind {fk:?}, spin {s:?}")),
        };
        kind.insert(name, k);
    }
    let ranks = model
        .pointer("/extensions/hepkit_renorm/index_model/rules")
        .and_then(Value::as_object)
        .ok_or("model: no index_model.rules")?;
    let mut out = BTreeMap::new();
    for r in model["vertex_rules"].as_array().ok_or("model: vertex_rules")? {
        let name = r["name"].as_str().ok_or("rule name")?.to_owned();
        let kinds: Vec<String> = r["particles"]
            .as_array()
            .ok_or("rule particles")?
            .iter()
            .map(|p| {
                let p = p.as_str().unwrap_or_default();
                kind.get(p).map(|k| (*k).to_owned()).ok_or_else(|| format!("rule {name}: particle {p}"))
            })
            .collect::<Res<_>>()?;
        let rank = ranks.get(&name).and_then(|x| x["rank"].as_u64()).unwrap_or(1);
        out.insert(name, (kinds, r["operator"].as_str().unwrap_or_default().to_owned(), rank));
    }
    Ok(out)
}

/// The rule kinds a class's graphs hold: every leg kind and operator of the rules that occur, the labelled rules
/// (rank above 1) that occur, with the number of graphs holding each.
pub fn class_kinds(graphs: &[GraphRules], rank: &BTreeMap<String, (Vec<String>, String, u64)>) -> Res<Value> {
    let mut rule_graphs: BTreeMap<&str, usize> = BTreeMap::new();
    for g in graphs {
        let set: BTreeSet<&str> = g.rules.iter().map(String::as_str).collect();
        for r in set {
            *rule_graphs.entry(r).or_insert(0) += 1;
        }
    }
    let mut leg_kinds: BTreeMap<String, usize> = BTreeMap::new();
    let mut operators: BTreeMap<String, usize> = BTreeMap::new();
    let mut labelled: BTreeMap<String, usize> = BTreeMap::new();
    for (r, n) in &rule_graphs {
        let (kinds, op, rk) = rank
            .get(*r)
            .ok_or_else(|| format!("rule {r} is not in the model"))?;
        for k in kinds.iter().collect::<BTreeSet<_>>() {
            *leg_kinds.entry(k.clone()).or_insert(0) += n;
        }
        *operators.entry(op.clone()).or_insert(0) += n;
        if *rk > 1 {
            labelled.insert((*r).to_owned(), *n);
        }
    }
    let insertion: usize = operators
        .iter()
        .filter(|(op, _)| op.as_str() != "S0")
        .map(|(_, n)| *n)
        .sum();
    Ok(json!({
        "graphs": graphs.len(),
        "rules": rule_graphs.len(),
        "graphs_per_leg_kind": leg_kinds,
        "graphs_per_operator": operators,
        "graphs_with_an_insertion_rule_occurrence": insertion,
        "labelled_rules_occurring": labelled,
    }))
}

/// The graphs that hold a rule of `with` and a rule one of whose legs is of kind `and_kind` (rank table).
pub fn predict(
    graphs: &[GraphRules],
    with: &BTreeSet<String>,
    and_kind: &str,
    rank: &BTreeMap<String, (Vec<String>, String, u64)>,
) -> Res<Vec<String>> {
    let mut out = Vec::new();
    for g in graphs {
        let has_with = g.rules.iter().any(|r| with.contains(r));
        let mut has_kind = false;
        for r in &g.rules {
            let (kinds, _, _) = rank.get(r).ok_or_else(|| format!("rule {r} is not in the model"))?;
            if kinds.iter().any(|k| k == and_kind) {
                has_kind = true;
            }
        }
        if has_with && has_kind {
            out.push(g.id.clone());
        }
    }
    Ok(out)
}
