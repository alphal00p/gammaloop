//! MY pairing of the component model's rules with a multiplet model's rules, made before reading the writer's, and
//! the decision BY VALUE of every component rule left unpaired.
//!
//! Key: (operator, role, loop order, the one coupling-order map, the multiset of FIELDS). Every component rule (the
//! `bd_*` ones included: a multiplet model may carry them) must lie on the key of exactly one multiplet rule, or be
//! ZERO BY ITS OWN VALUE: its relabelled Lorentz vectors (`rigid_su2::rule_on_positions`, Laurent blocks included)
//! weighted by its colour rows (evaluated with this module's tables and the reading of MJ's colour) vanish exactly at
//! every colour tuple, over a Symbolica-verified basis of its coupling values. A rule that is neither is a finding (a
//! missing multiplet rule), and so is a key with two multiplet rules.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};

use super::atoms::AtomPool;
use super::colour::{ColourEval, MjReading, parse_colour};
use super::invariance::decode;
use super::num::K;
use super::tables::{Rep, Tables};
use super::vertex::{MjIndex, ModelData, RuleKey, lorentz_vector};
use super::{Result, SecondError};

/// The decision on one component rule's value.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ZeroDecision {
    /// Zero at every colour tuple (the number of tuples and of Lorentz-coupling directions checked).
    Zero { tuples: usize, directions: usize },
    /// Not zero: the first colour tuple and Lorentz key where it is not.
    NonZero { tuple: Vec<usize>, key: String },
}

/// Decides whether a component rule is zero by its own value.
///
/// # Errors
///
/// An unreadable colour structure, a refusal of the relabelling or of the coupling basis.
pub fn zero_by_value(
    mj: &ModelData,
    name: &str,
    tables: &Tables,
    pool: &mut AtomPool,
    reading: MjReading,
) -> Result<ZeroDecision> {
    let r = mj.rule(name)?;
    let parts = mj.rule_particles(r);
    let colours: Vec<Option<Rep>> = parts
        .iter()
        .map(|p| mj.particle(p).map(|x| x.space.colour))
        .collect::<Result<_>>()?;
    let identity: Vec<usize> = (1..=parts.len()).collect();
    let mut rows = Vec::new();
    for (i, c) in r["color_structures"]
        .as_array()
        .into_iter()
        .flatten()
        .enumerate()
    {
        let prod = parse_colour(c.as_str().unwrap_or_default())
            .map_err(|e| SecondError::Model(format!("rule {name}: {e}")))?
            .relabelled(&identity)?;
        let ev = ColourEval::new(prod, &colours, reading)
            .map_err(|e| SecondError::Model(format!("rule {name}: {e}")))?;
        rows.push((ev, lorentz_vector(mj, r, i, &parts)?));
    }
    let mut texts: Vec<&String> = Vec::new();
    for (_, lv) in &rows {
        for p in lv.values() {
            texts.extend(p.iter());
        }
    }
    let ids: Vec<usize> = texts
        .iter()
        .map(|t| pool.intern(t))
        .collect::<Result<_>>()?;
    let on = pool.on_basis(&ids)?;
    let coord: BTreeMap<&String, &Vec<K>> = texts.iter().copied().zip(on.coords.iter()).collect();
    let keys: BTreeSet<&String> = rows.iter().flat_map(|(_, lv)| lv.keys()).collect();
    let keys: Vec<&String> = keys.into_iter().collect();
    let nb = on.basis.len();
    let vecs: Vec<Vec<K>> = rows
        .iter()
        .map(|(_, lv)| -> Result<Vec<K>> {
            let mut out = vec![K::ZERO; keys.len() * nb];
            for (ki, k) in keys.iter().enumerate() {
                for p in lv.get(*k).into_iter().flatten() {
                    for (b, x) in coord[p].iter().enumerate() {
                        out[ki * nb + b] = out[ki * nb + b].add(x)?;
                    }
                }
            }
            Ok(out)
        })
        .collect::<Result<_>>()?;
    let dims: Vec<usize> = colours
        .iter()
        .map(|c| c.map_or(1, |r| r.dim(super::tables::Group::Su3)))
        .collect();
    let total: usize = dims.iter().product();
    for flat in 0..total {
        let col = decode(flat, &dims);
        let cv: Vec<K> = rows
            .iter()
            .map(|(ev, _)| ev.value(&tables.su3, &col))
            .collect::<Result<_>>()?;
        for d in 0..keys.len() * nb {
            let mut acc = K::ZERO;
            for (i, v) in vecs.iter().enumerate() {
                if !cv[i].is_zero() && !v[d].is_zero() {
                    acc = acc.add(&cv[i].mul(&v[d])?)?;
                }
            }
            if !acc.is_zero() {
                return Ok(ZeroDecision::NonZero {
                    tuple: col,
                    key: keys[d / nb].clone(),
                });
            }
        }
    }
    Ok(ZeroDecision::Zero {
        tuples: total,
        directions: keys.len() * nb,
    })
}

/// The pairing (module documentation) as a JSON document; `ok` when every component rule is paired once or zero by
/// value, every multiplet rule has a component rule, and no key has two multiplet rules.
///
/// # Errors
///
/// A multiplet rule without a key; an error of [`zero_by_value`].
pub fn pairing(
    mm: &ModelData,
    mj: &ModelData,
    index: &MjIndex,
    tables: &Tables,
    pool: &mut AtomPool,
    reading: MjReading,
) -> Result<(Value, bool)> {
    let mut by_key: BTreeMap<RuleKey, BTreeSet<String>> = BTreeMap::new();
    for ((k, _), v) in &index.by_key {
        by_key
            .entry(k.clone())
            .or_default()
            .extend(v.iter().cloned());
    }
    let mut ok = index.unkeyed.is_empty();
    let mut multiplet_by_key: BTreeMap<RuleKey, Vec<String>> = BTreeMap::new();
    let mut pairs = Vec::new();
    for (name, r) in &mm.rules {
        let k = mm.key(r)?;
        multiplet_by_key
            .entry(k.clone())
            .or_default()
            .push(name.clone());
        let mj_rules: Vec<&String> = by_key
            .get(&k)
            .map(|s| s.iter().collect())
            .unwrap_or_default();
        if mj_rules.is_empty() {
            ok = false;
        }
        pairs.push(json!({"multiplet_rule": name, "key": k.text(), "mj_rules": mj_rules}));
    }
    let shared: Vec<Value> = multiplet_by_key
        .iter()
        .filter(|(_, v)| v.len() > 1)
        .map(|(k, v)| json!({"key": k.text(), "multiplet_rules": v}))
        .collect();
    ok &= shared.is_empty();
    let mut unpaired = Vec::new();
    let mut zero = 0usize;
    for (k, rules) in &by_key {
        if multiplet_by_key.contains_key(k) {
            continue;
        }
        for r in rules {
            let d = zero_by_value(mj, r, tables, pool, reading)?;
            let entry = match &d {
                ZeroDecision::Zero { tuples, directions } => {
                    zero += 1;
                    json!({"mj_rule": r, "key": k.text(), "decision": "zero_by_value", "colour_tuples": tuples, "directions": directions})
                }
                ZeroDecision::NonZero { tuple, key } => {
                    ok = false;
                    json!({"mj_rule": r, "key": k.text(), "decision": "NON_ZERO_UNPAIRED", "colour_tuple": tuple, "lorentz_key": key})
                }
            };
            unpaired.push(entry);
        }
    }
    let paired: usize = by_key
        .iter()
        .filter(|(k, _)| multiplet_by_key.contains_key(*k))
        .map(|(_, v)| v.len())
        .sum();
    let doc = json!({
        "format": "gamma5.mu_second.pairing/2",
        "mj_sha256": mj.sha256, "model_sha256": mm.sha256,
        "key": "(operator, role, loop_order, the one coupling-order map, the multiset of fields = multiplet.name)",
        "mj_rules": index.all.len() + index.unkeyed.len(), "mj_rules_keyed": index.all.len(),
        "mj_rules_unkeyed": index.unkeyed, "mj_keys": by_key.len(),
        "multiplet_rules": mm.rules.len(), "multiplet_keys": multiplet_by_key.len(),
        "mj_rules_paired": paired, "mj_rules_unpaired_zero_by_value": zero,
        "keys_with_several_multiplet_rules": shared,
        "multiplet_rules_without_mj_rule": pairs.iter().filter(|p| p["mj_rules"].as_array().is_some_and(Vec::is_empty)).map(|p| p["multiplet_rule"].clone()).collect::<Vec<_>>(),
        "unpaired_mj_rules": unpaired,
        "pairs": pairs,
        "verdict": if ok { "pass" } else { "fail" },
    });
    Ok((doc, ok))
}
