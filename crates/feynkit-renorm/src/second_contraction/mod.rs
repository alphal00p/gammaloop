//! The SECOND, independent contraction of rung C.
//!
//! Production (route A) contracts, per graph and decoration, a network of declared group tensors and projects it onto
//! the class's invariant basis. This module checks that against a second implementation that shares with production
//! only the graph (its DOT) and the decoration list: a brute-force sum over the internal component assignments of the
//! multiplet graph, each vertex value taken from the verified COMPONENT model MJ (SU(2) in components, colour native)
//! and decomposed onto the multiplet rule's rows; no invariant tensor and no projection of its own. Production's
//! coordinates are expanded through the basis expressions WRITTEN in its class records, evaluated with this module's
//! own tables.
//!
//! - [`num`]: exact `Q(i)(sqrt 3)`, checked `i128`.
//! - [`tables`]: SU(2) from [`crate::rigid_su2`], SU(3) typed in (`lambda / 2`), `f` and `d` computed.
//! - [`colour`]: MJ's UFO colour strings.
//! - [`invariance`]: rigid invariance of dense tensors.
//! - [`atoms`]: coupling values as exact coordinates (a verified basis).
//! - [`vertex`]: the vertex tensors `G_t` of the multiplet rules from MJ.
//! - [`dot`], [`contract`]: the brute-force contraction.
//! - [`basis`], [`compare`]: the written bases and the comparison.
//!
//! INDEPENDENCE of the comparison by values (rung C, everything except [`network`]): nothing in it reads production's
//! index-model code, the port's groups or bases, or the `rules`, `tensors` and `values` of a multiplet model's
//! `index_model` block; production's networks, coordinates and written bases are read only as the text that is checked.
//! The comparison of networks (rung N, [`network`]) reads the `rules` and `tensors` of that block: both sides are
//! written with them, so an error in them is not seen there.

// Exact index arithmetic over small dense tables reads best with explicit index loops.
#![allow(
    clippy::needless_range_loop,
    clippy::type_complexity,
    clippy::too_many_arguments
)]

pub mod atoms;
pub mod basis;
pub mod colour;
pub mod compare;
pub mod contract;
pub mod dot;
pub mod invariance;
pub mod join;
pub mod network;
pub mod num;
pub mod pairing;
pub mod tables;
pub mod vertex;

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};

/// A refusal of the second contraction, by name.
#[derive(Debug, thiserror::Error)]
pub enum SecondError {
    #[error("model: {0}")]
    Model(String),
    #[error("DOT: {0}")]
    Dot(String),
    #[error("class record: {0}")]
    Record(String),
    #[error("refused: {0}")]
    Refused(String),
    #[error("check failed: {0}")]
    Check(String),
    #[error("overflow: {0}")]
    Overflow(String),
    #[error("{0}")]
    Input(String),
}

pub type Result<T> = std::result::Result<T, SecondError>;

/// Every colour structure of MJ (all rules, `bd_*` included) rigidly invariant under SU(3) on all its tuples.
/// Returns (structures checked, relations checked) and the failures by rule.
///
/// # Errors
///
/// An unreadable structure, an overflow.
pub fn check_mj_colour(
    mj: &vertex::ModelData,
    tables: &tables::Tables,
    reading: colour::MjReading,
) -> Result<(usize, usize, Vec<String>)> {
    let mut structures = 0;
    let mut relations = 0;
    let mut failures = Vec::new();
    for (name, r) in &mj.rules {
        let parts = mj.rule_particles(r);
        let legs: Vec<invariance::LegSpace> = parts
            .iter()
            .map(|p| {
                mj.particle(p).map(|x| invariance::LegSpace {
                    su2: None,
                    colour: x.space.colour,
                })
            })
            .collect::<Result<_>>()?;
        let reps: Vec<Option<tables::Rep>> = legs.iter().map(|l| l.colour).collect();
        for c in r["color_structures"].as_array().into_iter().flatten() {
            let text = c.as_str().unwrap_or_default();
            let prod = colour::parse_colour(text)
                .map_err(|e| SecondError::Model(format!("rule {name}: {e}")))?;
            let ev = colour::ColourEval::new(prod, &reps, reading)
                .map_err(|e| SecondError::Model(format!("rule {name}: {e}")))?;
            let dims: Vec<usize> = legs.iter().map(invariance::LegSpace::dim).collect();
            let total: usize = dims.iter().product();
            let dense: Vec<num::K> = (0..total)
                .map(|f| ev.value(&tables.su3, &invariance::decode(f, &dims)))
                .collect::<Result<_>>()?;
            structures += 1;
            match invariance::check_invariance(tables, &legs, &dense, &[tables::Group::Su3])? {
                Ok(n) => relations += n,
                Err(f) => failures.push(format!("MJ rule {name} colour {text}: {}", f.text())),
            }
        }
    }
    Ok((structures, relations, failures))
}

/// The coverage of a set of vertex tensors: per non-`bd_*` MJ rule the multiplet rules that used it; the
/// multiplet rules without any MJ rule; the SU(2) tuples without an MJ rule (zeros).
pub fn coverage(
    index: &vertex::MjIndex,
    tensors: &BTreeMap<String, vertex::VertexTensors>,
) -> Value {
    let mut used: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    for (m, t) in tensors {
        for r in &t.mj_rules {
            used.entry(r.as_str()).or_default().push(m.as_str());
        }
    }
    let twice: Vec<Value> = used
        .iter()
        .filter(|(_, v)| v.len() > 1)
        .map(|(k, v)| json!({"mj_rule": k, "multiplet_rules": v}))
        .collect();
    let unused: Vec<&String> = index
        .all
        .iter()
        .filter(|r| !used.contains_key(r.as_str()))
        .collect();
    let keys_of_set: BTreeSet<String> = tensors.values().map(|t| t.key.text()).collect();
    let unused_in_keys: Vec<&String> = index
        .by_key
        .iter()
        .filter(|((k, _), _)| keys_of_set.contains(&k.text()))
        .flat_map(|(_, v)| v.iter())
        .filter(|r| !used.contains_key(r.as_str()))
        .collect();
    let no_mj: Vec<&String> = tensors
        .iter()
        .filter(|(_, t)| t.mj_rules.is_empty())
        .map(|(k, _)| k)
        .collect();
    let structural: Vec<Value> = tensors
        .iter()
        .filter(|(_, t)| !t.structural_zero_su2_tuples.is_empty())
        .map(|(k, t)| json!({"rule": k, "su2_tuples_zero_on_both_sides": t.structural_zero_su2_tuples}))
        .collect();
    let zeros: Vec<Value> = tensors
        .iter()
        .filter(|(_, t)| !t.empty_su2_tuples.is_empty())
        .map(|(k, t)| json!({"rule": k, "su2_tuples_without_mj_rule": t.empty_su2_tuples}))
        .collect();
    json!({
        "mj_rules_keyed": index.all.len(), "mj_non_bd_rules": index.non_bd.len(),
        "mj_rules_used": used.len(),
        "mj_rules_used_twice": twice,
        "mj_rules_unused_total": unused.len(),
        "mj_rules_unused_on_the_keys_of_these_multiplet_rules": unused_in_keys,
        "multiplet_rules": tensors.len(),
        "multiplet_rules_without_mj_rule": no_mj,
        "zero_tuples": zeros,
        "structural_zero_tuples": structural,
    })
}
