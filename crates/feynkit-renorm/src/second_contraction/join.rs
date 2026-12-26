//! The LEG JOIN of a graph file to its class, derived by the second contraction itself.
//!
//! RULE. Each external edge of the graph file binds one vertex leg: for `ext -> v` (state `incoming`) the leg at
//! `target_slot` of `v`, whose particle is the edge particle; for `v -> ext` (state `outgoing`) the leg at
//! `source_slot` of `v`, whose particle is the edge particle's antiparticle (all legs incoming); the rule's leg
//! particle at that slot must be that particle. Each such leg has a CLASS FIELD (for a multiplet model the particle
//! itself; for the component model its `multiplet.name`). The class legs are matched to the external edges FIELD BY
//! FIELD: the class legs carrying field `F`, in class order, take the external edges whose leg has field `F`, in
//! ascending `external.index`; the multisets must be equal, else refused by name. Nothing else is assumed: in
//! particular NOT that class leg `k` is `external.index k - 1` (which fails on `gh_G Qbar src_Qbar`, external 1 = class
//! leg 3). Why ascending index within one field: two class legs of one field are interchangeable for the class
//! (identical particles), and the generator gives external indices in class order within the incoming and within the
//! outgoing legs, which one field never straddles (one field has one state). The comparison of rung C checks the join
//! against the one written in `networks.jsonl`.

use std::collections::BTreeMap;

use super::dot::DotGraph;
use super::{Result, SecondError};

/// The join of one class leg.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LegJoin {
    /// Class position, 1-based.
    pub leg: usize,
    /// The class field.
    pub field: String,
    /// The vertex leg's particle (all legs incoming).
    pub particle: String,
    pub state: String,
    pub external_index: usize,
    pub edge: i64,
    pub edge_particle: String,
    pub vertex: i64,
    pub vertex_slot: usize,
}

fn refuse(graph: &str, why: impl Into<String>) -> SecondError {
    SecondError::Refused(format!("graph {graph}: leg join: {}", why.into()))
}

/// Derives the join (module documentation). `leg_particle(rule, slot)`: the rule's leg particle; `anti(p)`: the
/// antiparticle; `field(p)`: the class field of a particle.
///
/// # Errors
///
/// An external edge without one vertex end, a state that disagrees with the edge's direction, a vertex leg whose
/// particle is not the edge's, external indices not `0..n`, class fields that are not the graph's, by name.
pub fn leg_join(
    dot: &DotGraph,
    class_fields: &[String],
    leg_particle: &dyn Fn(&str, usize) -> Result<String>,
    anti: &dyn Fn(&str) -> Result<String>,
    field: &dyn Fn(&str) -> Result<String>,
) -> Result<Vec<LegJoin>> {
    let g = dot.name.as_str();
    let vertex_of: BTreeMap<&str, (i64, &str)> = dot
        .vertices
        .iter()
        .map(|v| (v.node.as_str(), (v.id, v.rule.as_str())))
        .collect();
    let mut ext: Vec<LegJoin> = Vec::new();
    for e in &dot.edges {
        let Some((idx, state)) = &e.external else {
            continue;
        };
        let (node, slot, particle, want_state) = match (
            vertex_of.get(e.source.as_str()),
            vertex_of.get(e.target.as_str()),
        ) {
            (None, Some(_)) => (&e.target, e.target_slot, e.particle.clone(), "incoming"),
            (Some(_), None) => (&e.source, e.source_slot, anti(&e.particle)?, "outgoing"),
            _ => {
                return Err(refuse(
                    g,
                    format!("external edge {} has not exactly one vertex end", e.id),
                ));
            }
        };
        if state != want_state {
            return Err(refuse(
                g,
                format!(
                    "external edge {} runs as an {want_state} leg but its state is {state:?}",
                    e.id
                ),
            ));
        }
        let (vid, rule) = vertex_of[node.as_str()];
        let lp = leg_particle(rule, slot)?;
        if lp != particle {
            return Err(refuse(
                g,
                format!(
                    "external edge {} (particle {}, {state}) binds slot {slot} of vertex {vid} (rule {rule}), a leg of \
                     {lp}, not {particle}",
                    e.id, e.particle
                ),
            ));
        }
        ext.push(LegJoin {
            leg: 0,
            field: field(&particle)?,
            particle,
            state: state.clone(),
            external_index: *idx,
            edge: e.id,
            edge_particle: e.particle.clone(),
            vertex: vid,
            vertex_slot: slot,
        });
    }
    ext.sort_by_key(|x| x.external_index);
    if ext.iter().map(|x| x.external_index).ne(0..ext.len()) {
        return Err(refuse(
            g,
            format!(
                "external indices {:?} are not 0..{}",
                ext.iter().map(|x| x.external_index).collect::<Vec<_>>(),
                ext.len()
            ),
        ));
    }
    if ext.len() != class_fields.len() {
        return Err(refuse(
            g,
            format!(
                "{} external legs for a class of {} legs",
                ext.len(),
                class_fields.len()
            ),
        ));
    }
    let mut taken = vec![false; ext.len()];
    let mut out = Vec::new();
    for (k, f) in class_fields.iter().enumerate() {
        let Some(i) = (0..ext.len()).find(|i| !taken[*i] && ext[*i].field == *f) else {
            return Err(refuse(
                g,
                format!(
                    "class leg {} ({f}) has no external edge left with that field (graph fields {:?})",
                    k + 1,
                    ext.iter().map(|x| x.field.as_str()).collect::<Vec<_>>()
                ),
            ));
        };
        taken[i] = true;
        let mut j = ext[i].clone();
        j.leg = k + 1;
        out.push(j);
    }
    Ok(out)
}
