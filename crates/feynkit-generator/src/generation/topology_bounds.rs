//! Pruning of the topology search: external-only particles and the automatic
//! vertex bound.
//!
//! A particle with `propagating: false` (UFO's "not a propagator", the BRST
//! sources of a renormalisation model) may appear only on external legs.
//! Every vertex leg of such a particle must therefore be an external leg of
//! the process: vertex signatures that need more of them than the process
//! has are removed before enumeration, and partial graphs with an internal
//! line of such a particle are rejected during it.
//!
//! The vertex bound follows from Euler's formula. A connected graph with `E`
//! external legs, `L` loops and interaction vertices of degrees `d_v` has
//! `Σ_v (d_v − 2) = 2L − 2 + E`, so the number of vertices of degree at least
//! three is at most `2L − 2 + E + N_1`, and the number of all vertices is at
//! most `2L − 2 + E + 2 N_1 + N_2`, with `N_k` the number of `k`-point
//! vertices. One- and two-point vertices are bounded by the external-only legs
//! they must carry, or by a budget of their rules: an upper coupling-order
//! bound, the upper bound of the total loop order (loops plus vertex loop
//! orders) or the maximum count of their role.
//! Without one- or two-point vertices nothing is bounded here: the loop bound
//! of the enumeration already terminates the search.

use std::collections::{BTreeMap, BTreeSet};

use feynkit_model::{Model, ParticleId, VertexRole, VertexRuleId};
use symbolica::graph::{Graph, HalfEdge};

use super::{EdgeColor, GenerationError, InteractionSignatures, NodeColor};
use crate::{GenerationFilter, GenerationOptions};

/// The external legs of the process whose particles are external-only,
/// counted per base particle (the particle entry that represents a species
/// and its antiparticle in the topology search).
pub(super) struct ExternalOnlyLegs(BTreeMap<ParticleId, usize>);

impl ExternalOnlyLegs {
    pub(super) fn new(
        model: &Model,
        external_edges: &[(NodeColor, HalfEdge<EdgeColor>)],
    ) -> Result<Self, GenerationError> {
        let mut counts = BTreeMap::new();
        for (_, half_edge) in external_edges {
            if model
                .particle_by_id(half_edge.data.particle)?
                .is_external_only()
            {
                *counts.entry(half_edge.data.particle).or_insert(0) += 1;
            }
        }
        Ok(Self(counts))
    }

    fn total(&self) -> usize {
        self.0.values().sum()
    }
}

impl InteractionSignatures {
    /// Remove the signatures whose external-only legs cannot all be external
    /// legs of the process. With `irreducible_loops` (one-particle
    /// irreducible diagrams with at least one loop) also remove two-point
    /// signatures with an external-only leg: their other leg would be an
    /// internal bridge.
    pub(super) fn retain_external_only_matches(
        &mut self,
        model: &Model,
        available: &ExternalOnlyLegs,
        irreducible_loops: bool,
    ) -> Result<(), GenerationError> {
        let mut rejected = Vec::new();
        for signature in self.0.keys() {
            let needed = external_only_legs(model, signature)?;
            let fits = needed
                .iter()
                .all(|(particle, count)| available.0.get(particle).is_some_and(|n| n >= count));
            if !fits || irreducible_loops && signature.len() == 2 && !needed.is_empty() {
                rejected.push(signature.clone());
            }
        }
        for signature in rejected {
            self.0.remove(&signature);
        }
        Ok(())
    }

    /// The base particles of the remaining signatures that are external-only.
    pub(super) fn external_only_particles(
        &self,
        model: &Model,
    ) -> Result<BTreeSet<ParticleId>, GenerationError> {
        let mut particles = BTreeSet::new();
        for signature in self.0.keys() {
            particles.extend(external_only_legs(model, signature)?.into_keys());
        }
        Ok(particles)
    }
}

fn external_only_legs(
    model: &Model,
    signature: &[HalfEdge<EdgeColor>],
) -> Result<BTreeMap<ParticleId, usize>, GenerationError> {
    let mut legs = BTreeMap::new();
    for half_edge in signature {
        if model
            .particle_by_id(half_edge.data.particle)?
            .is_external_only()
        {
            *legs.entry(half_edge.data.particle).or_insert(0) += 1;
        }
    }
    Ok(legs)
}

/// The particle of a line of an external-only particle between two
/// interaction vertices of a (partial) topology, if there is one. The search
/// graph stores base particles on its edges and marks external nodes by their
/// external data.
pub(super) fn internal_external_only_line(
    graph: &Graph<NodeColor, EdgeColor>,
    external_only: &BTreeSet<ParticleId>,
) -> Option<ParticleId> {
    graph
        .edges()
        .iter()
        .find(|edge| {
            external_only.contains(&edge.data.particle)
                && graph.nodes()[edge.vertices.0].data.external.is_none()
                && graph.nodes()[edge.vertices.1].data.external.is_none()
        })
        .map(|edge| edge.data.particle)
}

/// A quantity that bounds the number of vertices of the rules counted
/// against it: each rule spends a positive cost of it.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum VertexBudget<'a> {
    /// An upper coupling-order bound; the cost is the rule's power.
    Order(&'a str),
    /// The loop orders left by the total-loop-order bound; the cost is the
    /// rule's loop order.
    LoopOrder,
    /// The maximum count of a role; the cost is one.
    Role(VertexRole),
}

/// An upper bound on the number of interaction vertices of every graph that
/// can pass the filters, when the signatures contain one- or two-point
/// vertices and no explicit bound is given (module documentation). `None`
/// when no such vertex is present or one of them is unbounded.
pub(super) fn automatic_vertex_bound(
    model: &Model,
    signatures: &InteractionSignatures,
    options: &GenerationOptions,
    external_legs: usize,
    external_only: &ExternalOnlyLegs,
) -> Result<Option<usize>, GenerationError> {
    // A graph with L loops spends at most `total - L` loop orders on its
    // vertices, so the bound is the largest over the enumerated loop counts
    // rather than the Euler term of the most loops plus the budget of the
    // fewest, which would let the low-loop searches explode.
    let maximum = options.maximum_enumerated_loops();
    let minimum = (*options.loop_count().start()).min(maximum);
    let mut bound = None;
    for loops in minimum..=maximum {
        let Some(at_loops) = vertex_bound_at(
            model,
            signatures,
            options,
            external_legs,
            external_only,
            loops,
        )?
        else {
            return Ok(None);
        };
        bound = Some(bound.map_or(at_loops, |bound: usize| bound.max(at_loops)));
    }
    Ok(bound)
}

/// The bound of [`automatic_vertex_bound`] for graphs with `loops` loops.
fn vertex_bound_at(
    model: &Model,
    signatures: &InteractionSignatures,
    options: &GenerationOptions,
    external_legs: usize,
    external_only: &ExternalOnlyLegs,
    loops: usize,
) -> Result<Option<usize>, GenerationError> {
    let mut budgets: BTreeMap<VertexBudget<'_>, usize> = coupling_order_maxima(options)
        .into_iter()
        .map(|(name, maximum)| (VertexBudget::Order(name), maximum))
        .collect();
    if let Some(total) = options.total_loop_order() {
        budgets.insert(VertexBudget::LoopOrder, total.end().saturating_sub(loops));
    }
    for (role, (_, maximum)) in options.role_counts().into_iter().flatten() {
        if let Some(maximum) = maximum {
            budgets.insert(VertexBudget::Role(*role), *maximum);
        }
    }
    // Weighted counts of the low-valent vertices: a one-point vertex counts
    // twice in the Euler bound.
    let mut sourced_weight = 0;
    let mut ordered_weight = 0;
    // For each budget, the smallest cost of a low-valent rule counted
    // against it.
    let mut minimal_costs: BTreeMap<VertexBudget<'_>, usize> = BTreeMap::new();
    let mut low_valent = false;
    for (signature, rules) in &signatures.0 {
        if signature.len() > 2 {
            continue;
        }
        low_valent = true;
        let weight = 3 - signature.len();
        if !external_only_legs(model, signature)?.is_empty() {
            sourced_weight = sourced_weight.max(weight);
            continue;
        }
        ordered_weight = ordered_weight.max(weight);
        for rule in rules {
            let rule = model.vertex_rule_by_id(*rule)?;
            let orders = rule.coupling_orders(model);
            let mut costs: Vec<(VertexBudget<'_>, usize)> = orders
                .iter()
                .filter(|(_, power)| **power > 0)
                .filter_map(|(name, power)| {
                    budgets
                        .keys()
                        .find(|budget| matches!(budget, VertexBudget::Order(bounded) if bounded == name))
                        .map(|budget| (*budget, *power))
                })
                .collect();
            if rule.loop_order > 0 && budgets.contains_key(&VertexBudget::LoopOrder) {
                costs.push((VertexBudget::LoopOrder, rule.loop_order as usize));
            }
            if budgets.contains_key(&VertexBudget::Role(rule.role)) {
                costs.push((VertexBudget::Role(rule.role), 1));
            }
            // Count the rule against the budget that allows the fewest of its
            // vertices.
            let Some((budget, cost)) = costs
                .into_iter()
                .min_by_key(|(budget, cost)| budgets[budget] / cost)
            else {
                return Ok(None);
            };
            minimal_costs
                .entry(budget)
                .and_modify(|minimum| *minimum = (*minimum).min(cost))
                .or_insert(cost);
        }
    }
    if !low_valent {
        return Ok(None);
    }
    let ordered_vertices = minimal_costs
        .iter()
        .map(|(budget, cost)| budgets[budget] / cost)
        .sum::<usize>();
    let base = (2 * loops + external_legs).saturating_sub(2);
    Ok(Some(
        base + sourced_weight * external_only.total() + ordered_weight * ordered_vertices,
    ))
}

/// The tightest upper bound of every coupling order over the graph filters.
fn coupling_order_maxima(options: &GenerationOptions) -> BTreeMap<&str, usize> {
    let mut maxima: BTreeMap<&str, usize> = BTreeMap::new();
    for filter in &options.graph_filters {
        let GenerationFilter::CouplingOrders(required) = filter else {
            continue;
        };
        for (name, (_, maximum)) in required {
            if let Some(maximum) = maximum {
                maxima
                    .entry(name.as_str())
                    .and_modify(|current| *current = (*current).min(*maximum))
                    .or_insert(*maximum);
            }
        }
    }
    maxima
}

/// A low-valent rule that may be inserted without limit when nothing bounds
/// the number of vertices: a one-point rule, or a two-point rule on a cycle of
/// line particles. A two-point rule takes a line of the particle entering one
/// slot to a line of the antiparticle of the other slot; if these steps form
/// no cycle, chains have bounded length and the search ends without a bound.
/// Vertices with an external-only leg are bounded by the external legs and
/// never chain. Returns the rule's name and number of legs.
pub(super) fn unbounded_insertion(
    model: &Model,
    signatures: &InteractionSignatures,
) -> Result<Option<(String, usize)>, GenerationError> {
    let mut steps: BTreeMap<ParticleId, Vec<(ParticleId, VertexRuleId)>> = BTreeMap::new();
    for (signature, rules) in &signatures.0 {
        if signature.len() > 2 || !external_only_legs(model, signature)?.is_empty() {
            continue;
        }
        for id in rules {
            let rule = model.vertex_rule_by_id(*id)?;
            let [first, second] = rule.particles[..] else {
                return Ok(Some((rule.name.clone(), rule.particles.len())));
            };
            for (entering, other) in [(first, second), (second, first)] {
                let leaving = model.particle_by_id(other)?.antiparticle;
                steps.entry(entering).or_default().push((leaving, *id));
            }
        }
    }
    let mut finished = BTreeSet::new();
    for start in steps.keys() {
        let mut path = BTreeSet::new();
        if let Some(id) = cycle_through(*start, &steps, &mut path, &mut finished) {
            return Ok(Some((model.vertex_rule_by_id(id)?.name.clone(), 2)));
        }
    }
    Ok(None)
}

/// The search limit used when an unbounded insertion is possible and nothing
/// else bounds the number of vertices.
///
/// Whether the insertions can actually occur depends on the process (a chain
/// of gluon self-energy counterterms needs a gluon line), so the search runs
/// a little beyond `2L - 2 + E`, the bound of the vertices of degree three or
/// more, and refuses the result if a graph has `2L - 2 + E + 2` vertices or
/// more: that needs two two-point insertions or a one-point one (which adds a
/// three-point vertex). Chains grow one vertex at a time, so the search limit
/// is that size; tadpoles grow two at a time and may skip it, so with a
/// one-point rule the search goes one size further. Every endless family thus
/// refuses the result instead of returning a truncated set, and searches
/// whose graphs all stay below the threshold return what an unbounded search
/// returns.
pub(super) struct SafetyBound {
    insertion: (String, usize),
    euler: usize,
}

impl SafetyBound {
    pub(super) fn new(insertion: (String, usize), loops: usize, external_legs: usize) -> Self {
        Self {
            insertion,
            euler: (2 * loops + external_legs).saturating_sub(2),
        }
    }

    pub(super) fn search_limit(&self) -> usize {
        let (_, points) = self.insertion;
        self.euler + if points == 1 { 3 } else { 2 }
    }

    /// Refuse the generated topologies if one of them reaches the threshold.
    pub(super) fn check<'a>(
        &self,
        graphs: impl IntoIterator<Item = &'a Graph<NodeColor, EdgeColor>>,
    ) -> Result<(), GenerationError> {
        let reached = graphs.into_iter().any(|graph| {
            graph
                .nodes()
                .iter()
                .filter(|node| node.data.external.is_none())
                .count()
                >= self.euler + 2
        });
        if reached {
            let (rule, points) = self.insertion.clone();
            return Err(GenerationError::UnboundedLowValentVertices { rule, points });
        }
        Ok(())
    }
}

/// A rule closing a cycle of `steps` reachable from `particle`, by depth-first
/// search; `path` holds the particles of the current path and `finished` those
/// whose successors are known to close no cycle.
fn cycle_through(
    particle: ParticleId,
    steps: &BTreeMap<ParticleId, Vec<(ParticleId, VertexRuleId)>>,
    path: &mut BTreeSet<ParticleId>,
    finished: &mut BTreeSet<ParticleId>,
) -> Option<VertexRuleId> {
    if finished.contains(&particle) {
        return None;
    }
    path.insert(particle);
    for (next, rule) in steps.get(&particle).into_iter().flatten() {
        if path.contains(next) {
            return Some(*rule);
        }
        if let Some(rule) = cycle_through(*next, steps, path, finished) {
            return Some(rule);
        }
    }
    path.remove(&particle);
    finished.insert(particle);
    None
}

#[cfg(test)]
mod tests {
    use feynkit_model::{Model, VertexRole};
    use serde_json::{Value, json};

    use super::super::{GenerationError, InteractionSignatures, ResolvedProcess};
    use super::{ExternalOnlyLegs, SafetyBound, automatic_vertex_bound, unbounded_insertion};
    use crate::{GenerationFilter, GenerationOptions, GenerationType, Process};

    /// A cubic scalar theory with a one-point and a two-point vertex of
    /// order `CT`.
    fn scalar_counterterm_model() -> Model {
        let definition: Value = json!({
            "name": "phi3_ct", "restriction": null,
            "orders": [
                {"name": "G", "expansion_order": 99, "hierarchy": 1},
                {"name": "CT", "expansion_order": 99, "hierarchy": 2}
            ],
            "parameters": [
                {"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal",
                 "parameter_type": "real", "value": [0.0, 0.0], "expression": null}
            ],
            "particles": [
                {"pdg_code": 25, "name": "phi", "antiname": "phi", "spin": 1, "color": 1,
                 "mass": "ZERO", "width": "ZERO", "texname": "phi", "antitexname": "phi",
                 "charge": 0.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0}
            ],
            "propagators": [
                {"name": "phi_prop", "particle": "phi", "numerator": "1", "denominator": "P^2"}
            ],
            "lorentz_structures": [
                {"name": "S1", "spins": [1], "structure": "1"},
                {"name": "S2", "spins": [1, 1], "structure": "1"},
                {"name": "S3", "spins": [1, 1, 1], "structure": "1"}
            ],
            "couplings": [
                {"name": "GC_G", "expression": "g", "orders": [["G", 1]], "value": null},
                {"name": "GC_CT2", "expression": "dz", "orders": [["CT", 2]], "value": null},
                {"name": "GC_CT1", "expression": "dt", "orders": [["CT", 1]], "value": null}
            ],
            "vertex_rules": [
                {"name": "V3", "particles": ["phi", "phi", "phi"], "color_structures": ["1"],
                 "lorentz_structures": ["S3"], "couplings": [["GC_G"]]},
                {"name": "V2", "particles": ["phi", "phi"], "color_structures": ["1"],
                 "lorentz_structures": ["S2"], "couplings": [["GC_CT2"]]}
            ]
        });
        Model::from_json(&definition.to_string()).unwrap()
    }

    fn bound(model: &Model, options: &GenerationOptions) -> Option<usize> {
        let process = Process::new(["phi"], ["phi"]);
        let resolved =
            ResolvedProcess::new(model, &process, GenerationType::Amplitude, options).unwrap();
        let external_edges = resolved.external_edges(model).unwrap();
        let signatures = InteractionSignatures::new(model, options).unwrap();
        let external_only = ExternalOnlyLegs::new(model, &external_edges).unwrap();
        automatic_vertex_bound(
            model,
            &signatures,
            options,
            external_edges.len(),
            &external_only,
        )
        .unwrap()
    }

    fn ct_at_most(maximum: usize) -> GenerationFilter {
        GenerationFilter::CouplingOrders([("CT".to_owned(), (0, Some(maximum)))].into())
    }

    #[test]
    fn euler_bound_counts_low_valent_vertices_by_their_orders() {
        let model = scalar_counterterm_model();
        let one_loop = GenerationOptions::default().with_loop_count(1, 1).unwrap();
        // Unbounded CT: the two-point vertices cannot be counted.
        assert_eq!(bound(&model, &one_loop), None);
        // CT <= 1 removes the CT^2 vertex before enumeration: nothing to bound.
        assert_eq!(
            bound(&model, &one_loop.clone().with_graph_filter(ct_at_most(1))),
            None
        );
        // 2 L - 2 + E = 2, plus floor(CT_max / 2) two-point vertices.
        assert_eq!(
            bound(&model, &one_loop.clone().with_graph_filter(ct_at_most(3))),
            Some(3)
        );
        assert_eq!(
            bound(&model, &one_loop.clone().with_graph_filter(ct_at_most(5))),
            Some(4)
        );

        // A one-point vertex of power 1 counts twice in the Euler bound.
        let mut definition: Value = serde_json::to_value(&model).unwrap();
        definition["vertex_rules"]
            .as_array_mut()
            .unwrap()
            .push(json!({
                "name": "V1", "particles": ["phi"], "color_structures": ["1"],
                "lorentz_structures": ["S1"], "couplings": [["GC_CT1"]]
            }));
        let model = Model::from_json(&definition.to_string()).unwrap();
        // CT power 1 is the smallest: floor(4 / 1) = 4 vertices, weight 2.
        assert_eq!(
            bound(&model, &one_loop.with_graph_filter(ct_at_most(4))),
            Some(2 + 8)
        );
    }

    #[test]
    fn euler_bound_counts_counterterms_against_the_total_loop_order() {
        // The two-point vertex as a version-2 counterterm of loop order 1.
        let mut definition: Value = serde_json::to_value(scalar_counterterm_model()).unwrap();
        definition["schema_version"] = json!(2);
        definition["orders"][1]["kind"] = json!("loop_counterterm");
        definition["couplings"][1]["orders"] = json!([["CT", 1]]);
        definition["vertex_rules"][1]["loop_order"] = json!(1);
        definition["vertex_rules"][1]["role"] = json!("ct_singular");
        let model = Model::from_json(&definition.to_string()).unwrap();
        let loops = GenerationOptions::default().with_loop_count(0, 1).unwrap();
        // Neither CT nor the total loop order is bounded.
        assert_eq!(bound(&model, &loops), None);
        // 2 L - 2 + E = 2 at one loop with no loop order left for a
        // counterterm, 0 + 1 at tree level with one: the larger bound is 2.
        let total = loops.with_graph_filter(GenerationFilter::TotalLoopOrderRange((0, 1)));
        assert_eq!(bound(&model, &total), Some(2));
        // Up to two loops at total order 2: 0 + 2, 2 + 1 and 4 + 0 vertices at
        // zero, one and two loops, not 4 + 2.
        let two_loops = GenerationOptions::default()
            .with_loop_count(0, 2)
            .unwrap()
            .with_graph_filter(GenerationFilter::TotalLoopOrderRange((0, 2)));
        assert_eq!(bound(&model, &two_loops), Some(4));
        // A role maximum is a budget too: at most two singular counterterms.
        let roles = GenerationOptions::default()
            .with_loop_count(1, 1)
            .unwrap()
            .with_graph_filter(GenerationFilter::RoleCounts(
                [(VertexRole::CtSingular, (0, Some(2)))].into(),
            ));
        assert_eq!(bound(&model, &roles), Some(4));
    }

    fn unbounded(model: &Model, options: &GenerationOptions) -> Option<(String, usize)> {
        let signatures = InteractionSignatures::new(model, options).unwrap();
        unbounded_insertion(model, &signatures).unwrap()
    }

    #[test]
    fn unbounded_low_valent_insertions_are_found() {
        let model = scalar_counterterm_model();
        let tree = GenerationOptions::default();
        // phi -> phi through the two-point vertex closes a cycle.
        assert_eq!(unbounded(&model, &tree), Some(("V2".to_owned(), 2)));
        // A coupling-order bound that excludes the rule leaves nothing to chain.
        assert_eq!(
            unbounded(&model, &tree.clone().with_graph_filter(ct_at_most(1))),
            None
        );

        // A one-point vertex can always be attached again.
        let mut definition: Value = serde_json::to_value(&model).unwrap();
        definition["vertex_rules"][1] = json!({
            "name": "V1", "particles": ["phi"], "color_structures": ["1"],
            "lorentz_structures": ["S1"], "couplings": [["GC_CT1"]]
        });
        let tadpole = Model::from_json(&definition.to_string()).unwrap();
        assert_eq!(unbounded(&tadpole, &tree), Some(("V1".to_owned(), 1)));
        // Generation refuses the endless chain of the 1 -> 1 tree (crash B9)
        // instead of overflowing its stack.
        let error = Process::new(["phi"], ["phi"])
            .generate_diagrams(model, &tree)
            .unwrap_err();
        assert!(
            matches!(
                error,
                GenerationError::UnboundedLowValentVertices { points: 2, .. }
            ),
            "{error}"
        );
    }

    #[test]
    fn safety_bounds_reach_every_endless_family() {
        // Two-point chains grow by one vertex: search to 2L - 2 + E + 2. A
        // tadpole adds two vertices and may skip that size: one further.
        let chain = SafetyBound::new(("V2".to_owned(), 2), 1, 2);
        assert_eq!(chain.search_limit(), 4);
        let tadpole = SafetyBound::new(("V1".to_owned(), 1), 1, 2);
        assert_eq!(tadpole.search_limit(), 5);
    }

    #[test]
    fn acyclic_two_point_vertices_need_no_bound() {
        // A complex scalar s mixing into the real phi: s -> phi -> s~, and no
        // rule takes s~ further, so chains end after one insertion.
        let mut definition: Value = serde_json::to_value(scalar_counterterm_model()).unwrap();
        definition["particles"].as_array_mut().unwrap().extend([
            json!({"pdg_code": 26, "name": "s", "antiname": "s~", "spin": 1, "color": 1,
                   "mass": "ZERO", "width": "ZERO", "texname": "s", "antitexname": "s~",
                   "charge": 0.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0}),
            json!({"pdg_code": -26, "name": "s~", "antiname": "s", "spin": 1, "color": 1,
                   "mass": "ZERO", "width": "ZERO", "texname": "s~", "antitexname": "s",
                   "charge": 0.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0}),
        ]);
        definition["propagators"].as_array_mut().unwrap().push(
            json!({"name": "s_prop", "particle": "s", "numerator": "1", "denominator": "P^2"}),
        );
        definition["vertex_rules"][1]["particles"] = json!(["s", "phi"]);
        let model = Model::from_json(&definition.to_string()).unwrap();
        assert_eq!(unbounded(&model, &GenerationOptions::default()), None);
    }

    #[test]
    fn no_bound_without_low_valent_vertices() {
        let model = Model::from_json(include_str!(
            "../../../feynkit-model/tests/fixtures/sm.json"
        ))
        .unwrap();
        let options = GenerationOptions::default().with_loop_count(2, 2).unwrap();
        let process = Process::new(["g"], ["g"]);
        let resolved =
            ResolvedProcess::new(&model, &process, GenerationType::Amplitude, &options).unwrap();
        let external_edges = resolved.external_edges(&model).unwrap();
        let signatures = InteractionSignatures::new(&model, &options).unwrap();
        let external_only = ExternalOnlyLegs::new(&model, &external_edges).unwrap();
        assert_eq!(
            automatic_vertex_bound(&model, &signatures, &options, 2, &external_only).unwrap(),
            None
        );
    }
}
