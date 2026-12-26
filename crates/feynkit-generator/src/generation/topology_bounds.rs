//! Pruning of the topology search: external-only particles and the automatic
//! vertex bound.
//!
//! An external-only particle (a declared BRST source of a renormalisation
//! model, `field_kind: "brst_source"`) may appear only on external legs.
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
//!
//! The one- and two-point vertices without external-only legs are counted
//! against all the budgets of their rules at once: their weighted number
//! `2 N_1 + N_2` is at most the largest total weight of a multiset of their
//! rules whose costs fit every budget together, an unbounded knapsack in
//! several dimensions solved exactly over the table of budget states. The
//! simpler count that charges each rule to a single budget and adds up the
//! budgets is never smaller; it remains the bound when the table would be
//! too large.
//!
//! During the search, [`PartialBudget`] rejects the partial topologies whose
//! completed vertices already spend more of an additive budget than any
//! completion allows.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use feynkit_model::{Model, ParticleId, VertexRole, VertexRuleId};
use symbolica::graph::{Graph, HalfEdge};

use super::assignment_budget::{AssignmentBudget, SumRange};
use super::{ColoredNode, EdgeColor, GenerationError, InteractionSignatures, NodeColor};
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
    let Some(low_valent) = LowValent::new(model, signatures, options, loops)? else {
        return Ok(None);
    };
    let base = (2 * loops + external_legs).saturating_sub(2);
    Ok(Some(
        base + low_valent.sourced_weight * external_only.total() + low_valent.ordered_capacity(),
    ))
}

/// The largest number of budget states of the joint count of the low-valent
/// vertices; beyond it the per-budget count is used.
const JOINT_STATES: usize = 1 << 16;

/// The one- and two-point signatures of a search at a given loop count: the
/// budgets that bound their vertices and what their rules spend.
struct LowValent<'a> {
    /// The budgets of the graph filters at the loop count.
    budgets: BTreeMap<VertexBudget<'a>, usize>,
    /// The largest Euler weight (`3 - legs`) of a low-valent signature with
    /// an external-only leg: such vertices are bounded by the external legs.
    sourced_weight: usize,
    /// The Euler weight and the positive costs of every rule of a low-valent
    /// signature without an external-only leg.
    ordered: Vec<(usize, Vec<(VertexBudget<'a>, usize)>)>,
}

impl<'a> LowValent<'a> {
    /// `None` when there is no low-valent signature, or when a rule of one
    /// without an external-only leg spends no budget, so that nothing bounds
    /// its vertices.
    fn new(
        model: &Model,
        signatures: &InteractionSignatures,
        options: &'a GenerationOptions,
        loops: usize,
    ) -> Result<Option<Self>, GenerationError> {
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
        // Weighted counts of the low-valent vertices: a one-point vertex
        // counts twice in the Euler bound.
        let mut sourced_weight = 0;
        let mut ordered = Vec::new();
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
                if costs.is_empty() {
                    return Ok(None);
                }
                ordered.push((weight, costs));
            }
        }
        if !low_valent {
            return Ok(None);
        }
        Ok(Some(Self {
            budgets,
            sourced_weight,
            ordered,
        }))
    }

    /// The bound on the weighted number `2 N_1 + N_2` of the low-valent
    /// vertices without an external-only leg: the joint count, or the
    /// per-budget count when the joint table would be too large.
    fn ordered_capacity(&self) -> usize {
        let vertices = self.counted_vertices();
        let largest_weight = self
            .ordered
            .iter()
            .map(|(weight, _)| *weight)
            .max()
            .unwrap_or(0);
        let counted = largest_weight * vertices;
        self.joint_capacity(vertices)
            .map_or(counted, |joint| joint.min(counted))
    }

    /// An upper bound on the number of low-valent vertices without an
    /// external-only leg: each rule is charged to the budget that allows the
    /// fewest of its vertices, and a budget allows at most its size over the
    /// smallest cost charged to it.
    fn counted_vertices(&self) -> usize {
        let mut minimal_costs: BTreeMap<VertexBudget<'a>, usize> = BTreeMap::new();
        for (_, costs) in &self.ordered {
            let Some((budget, cost)) = costs
                .iter()
                .copied()
                .min_by_key(|(budget, cost)| self.budgets[budget] / cost)
            else {
                continue;
            };
            minimal_costs
                .entry(budget)
                .and_modify(|minimum| *minimum = (*minimum).min(cost))
                .or_insert(cost);
        }
        minimal_costs
            .iter()
            .map(|(budget, cost)| self.budgets[budget] / cost)
            .sum()
    }

    /// The largest total weight of a multiset of the rules in `ordered` whose
    /// costs fit every budget at once, given that no such multiset has more
    /// than `vertices` elements; `None` when the table of budget states would
    /// exceed [`JOINT_STATES`] entries.
    ///
    /// `best[s]` is the largest weight within the budget state `s` (one
    /// spent amount per budget, stored in mixed radix): a nonempty multiset
    /// within `s` contains some rule `r`, and the rest lies within `s - c_r`,
    /// so `best[s] = max(0, max_r best[s - c_r] + w_r)` over the rules with
    /// `c_r <= s`. Every cost vector is nonzero, so `s - c_r` precedes `s`.
    fn joint_capacity(&self, vertices: usize) -> Option<usize> {
        // The budgets that some rule spends, each cut to what `vertices`
        // vertices can spend of it; no multiset within the budgets is lost.
        let mut sizes = Vec::new();
        let mut spent = Vec::new();
        for (budget, size) in &self.budgets {
            let largest = self
                .ordered
                .iter()
                .flat_map(|(_, costs)| costs)
                .filter(|(other, _)| other == budget)
                .map(|(_, cost)| *cost)
                .max();
            if let Some(largest) = largest {
                spent.push(*budget);
                sizes.push((*size).min(vertices.saturating_mul(largest)));
            }
        }
        let mut states = 1_usize;
        let mut strides = Vec::with_capacity(sizes.len());
        for size in &sizes {
            strides.push(states);
            states = states
                .checked_mul(size + 1)
                .filter(|states| *states <= JOINT_STATES)?;
        }
        // One item per cost vector, of the largest weight; a rule that does
        // not fit once is left out.
        let mut items: BTreeMap<Vec<usize>, usize> = BTreeMap::new();
        for (weight, costs) in &self.ordered {
            let vector: Vec<usize> = spent
                .iter()
                .map(|budget| {
                    costs
                        .iter()
                        .find(|(other, _)| other == budget)
                        .map_or(0, |(_, cost)| *cost)
                })
                .collect();
            if vector.iter().all(|cost| *cost == 0) {
                return None;
            }
            if vector.iter().zip(&sizes).any(|(cost, size)| cost > size) {
                continue;
            }
            items
                .entry(vector)
                .and_modify(|best| *best = (*best).max(*weight))
                .or_insert(*weight);
        }
        let items: Vec<(usize, &Vec<usize>, usize)> = items
            .iter()
            .map(|(vector, weight)| {
                let offset: usize = vector.iter().zip(&strides).map(|(c, s)| c * s).sum();
                (offset, vector, *weight)
            })
            .collect();
        let mut best = vec![0_usize; states];
        let mut digits = vec![0_usize; sizes.len()];
        for state in 0..states {
            let value = items
                .iter()
                .filter(|(_, vector, _)| {
                    vector
                        .iter()
                        .zip(&digits)
                        .all(|(cost, digit)| cost <= digit)
                })
                .map(|(offset, _, weight)| best[state - offset] + weight)
                .max()
                .unwrap_or(0);
            best[state] = value;
            for (digit, size) in digits.iter_mut().zip(&sizes) {
                if *digit < *size {
                    *digit += 1;
                    break;
                }
                *digit = 0;
            }
        }
        best.last().copied()
    }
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

/// A test of the partial topologies of the search against the upper bounds
/// of the additive vertex budgets (`assignment_budget`), and of the complete
/// ones against their lower bounds too.
///
/// The search completes the vertices in index order: when it calls the test
/// with `completed`, the vertices `0..completed` have all their legs and keep
/// them in every graph the search derives from the partial one. Each
/// completed interaction vertex will carry one rule of its signature, so it
/// spends at least the smallest cost of those rules on every resource. The
/// cycle rank `β = E − V + C` (edges, vertices and connected components) does
/// not decrease when an edge or a vertex is added and is the loop count of a
/// connected graph, so every completion has at least `β` loops. No upper
/// bound grows with the loops: only the loop-order bound depends on them, as
/// `maximum − L`. A partial graph whose smallest costs exceed a bound at `β`
/// loops therefore has no completion with an assignment within the budgets,
/// and every graph derived from it is rejected as well. The complete graphs
/// that are kept are exactly those whose smallest costs fit the upper bounds
/// and whose largest costs reach the lower bounds at their loop count: a
/// property of the isomorphism class, whatever path the search took, so
/// neither the kept classes nor their symmetry factors depend on the order of
/// the search.
#[derive(Clone)]
pub(super) struct PartialBudget(Arc<PartialBudgetTable>);

struct PartialBudgetTable {
    /// The number of resources.
    resources: usize,
    /// The ranges of the vertex sums at each loop count up to the largest
    /// enumerated one; `None` beyond the total loop order.
    ranges: Vec<Option<Vec<SumRange>>>,
    /// The costs of the rules of each signature.
    costs: BTreeMap<Vec<HalfEdge<EdgeColor>>, SignatureCosts>,
    /// The degrees of the signatures with a positive smallest cost: before a
    /// graph is complete, vertices of other degrees cannot exceed a bound.
    spending_degrees: BTreeSet<usize>,
}

/// The smallest and the largest cost of the rules of a signature, one per
/// resource.
struct SignatureCosts {
    smallest: Vec<usize>,
    largest: Vec<usize>,
}

impl PartialBudget {
    /// The test of the budgets of `budget` for graphs of at most
    /// `maximum_loops` loops; `None` when `budget` bounds nothing.
    pub(super) fn new(
        signatures: &InteractionSignatures,
        budget: &AssignmentBudget,
        maximum_loops: usize,
    ) -> Result<Option<Self>, GenerationError> {
        let ranges: Vec<Option<Vec<SumRange>>> = (0..=maximum_loops)
            .map(|loops| budget.ranges_at(loops))
            .collect();
        let resources = match ranges.first() {
            Some(Some(at_zero)) if !at_zero.is_empty() => at_zero.len(),
            _ => return Ok(None),
        };
        let mut costs = BTreeMap::new();
        let mut spending_degrees = BTreeSet::new();
        for (signature, rules) in &signatures.0 {
            let mut smallest = vec![usize::MAX; resources];
            let mut largest = vec![0; resources];
            for rule in rules {
                let cost = budget.cost(&ColoredNode::Interaction(*rule))?;
                for ((low, high), cost) in smallest.iter_mut().zip(&mut largest).zip(cost) {
                    *low = (*low).min(*cost);
                    *high = (*high).max(*cost);
                }
            }
            if rules.is_empty() {
                smallest.fill(0);
            }
            if smallest.iter().any(|cost| *cost > 0) {
                spending_degrees.insert(signature.len());
            }
            costs.insert(signature.clone(), SignatureCosts { smallest, largest });
        }
        Ok(Some(Self(Arc::new(PartialBudgetTable {
            resources,
            ranges,
            costs,
            spending_degrees,
        }))))
    }

    /// Whether some completion of `graph`, whose vertices `0..completed` are
    /// complete, can carry an assignment within the budgets (see the type).
    pub(super) fn admits(&self, graph: &Graph<NodeColor, EdgeColor>, completed: usize) -> bool {
        let table = &*self.0;
        let complete = completed >= graph.nodes().len();
        if !complete && table.spending_degrees.is_empty() {
            return true;
        }
        let mut smallest = vec![0_usize; table.resources];
        let mut largest = vec![0_usize; table.resources];
        let mut bounded_below = complete;
        let mut signature = Vec::new();
        for (index, node) in graph.nodes().iter().enumerate().take(completed) {
            if node.data.external.is_some()
                || (!complete && !table.spending_degrees.contains(&node.valence))
            {
                continue;
            }
            vertex_signature(graph, index, &mut signature);
            let Some(costs) = table.costs.get(&signature) else {
                // Not a signature of the search: its costs are unknown.
                bounded_below = false;
                continue;
            };
            for (sum, cost) in smallest.iter_mut().zip(&costs.smallest) {
                *sum = sum.saturating_add(*cost);
            }
            for (sum, cost) in largest.iter_mut().zip(&costs.largest) {
                *sum = sum.saturating_add(*cost);
            }
        }
        // Nothing spent yet fits every upper bound.
        if !complete && smallest.iter().all(|sum| *sum == 0) {
            return true;
        }
        let loops = cycle_rank(graph).min(table.ranges.len() - 1);
        let Some(ranges) = &table.ranges[loops] else {
            return false;
        };
        ranges
            .iter()
            .zip(&smallest)
            .all(|(range, sum)| *sum <= range.maximum)
            && (!bounded_below
                || ranges
                    .iter()
                    .zip(&largest)
                    .all(|(range, sum)| *sum >= range.minimum))
    }
}

/// The cycle rank `E − V + C` of a graph: the number of edges that close a
/// cycle when the edges are added one by one.
fn cycle_rank(graph: &Graph<NodeColor, EdgeColor>) -> usize {
    fn root(parent: &mut [usize], mut node: usize) -> usize {
        while parent[node] != node {
            parent[node] = parent[parent[node]];
            node = parent[node];
        }
        node
    }
    let mut parent: Vec<usize> = (0..graph.nodes().len()).collect();
    let mut rank = 0;
    for edge in graph.edges() {
        let first = root(&mut parent, edge.vertices.0);
        let second = root(&mut parent, edge.vertices.1);
        if first == second {
            rank += 1;
        } else {
            parent[first] = second;
        }
    }
    rank
}

/// The interaction signature of the vertex `node` of a search graph, keyed as
/// in [`InteractionSignatures`]: as in the interaction assignment, a
/// self-loop contributes both of its half-edges.
fn vertex_signature(
    graph: &Graph<NodeColor, EdgeColor>,
    node: usize,
    signature: &mut Vec<HalfEdge<EdgeColor>>,
) {
    signature.clear();
    for edge_id in &graph.nodes()[node].edges {
        let edge = &graph.edges()[*edge_id];
        let direction = edge.directed.then_some(edge.vertices.0 == node);
        let data = EdgeColor {
            particle: edge.data.particle,
            direction: None,
        };
        signature.push(HalfEdge { direction, data });
        if edge.vertices.0 == edge.vertices.1 {
            signature.push(HalfEdge {
                direction: direction.map(|value| !value),
                data,
            });
        }
    }
    signature.sort();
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
    use std::collections::BTreeMap;
    use std::sync::Arc;

    use feynkit_model::{Model, VertexRole};
    use serde_json::{Value, json};
    use symbolica::domains::integer::Integer;
    use symbolica::graph::{GenerationSettings, Graph};

    use super::super::assignment_budget::AssignmentBudget;
    use super::super::{
        EdgeColor, GenerationError, Generator, InteractionSignatures, NodeColor, ResolvedProcess,
    };
    use super::{
        ExternalOnlyLegs, LowValent, PartialBudget, SafetyBound, VertexBudget,
        automatic_vertex_bound, cycle_rank, unbounded_insertion, vertex_signature,
    };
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

    /// The two-point vertex of [`scalar_counterterm_model`] as a version-2
    /// singular counterterm of loop order 1, and a finite one beside it.
    fn two_point_counterterms_model() -> Model {
        let mut definition: Value = serde_json::to_value(scalar_counterterm_model()).unwrap();
        definition["schema_version"] = json!(2);
        definition["orders"][1]["kind"] = json!("loop_counterterm");
        definition["couplings"][1]["orders"] = json!([["CT", 1]]);
        definition["vertex_rules"][1]["loop_order"] = json!(1);
        definition["vertex_rules"][1]["role"] = json!("ct_singular");
        let mut finite = definition["vertex_rules"][1].clone();
        finite["name"] = json!("F2");
        finite["role"] = json!("ct_finite");
        definition["vertex_rules"]
            .as_array_mut()
            .unwrap()
            .push(finite);
        Model::from_json(&definition.to_string()).unwrap()
    }

    /// Topologies with their symmetry factors.
    type Topologies = Vec<(Graph<NodeColor, EdgeColor>, Integer)>;

    /// The topologies of `phi -> phi` with at most `vertices` interaction
    /// vertices, sorted, searched with `partial` as filter when given; and the
    /// interaction signatures of the search.
    fn phi_to_phi_topologies(
        model: &Model,
        options: &GenerationOptions,
        vertices: usize,
        partial: Option<PartialBudget>,
    ) -> (Topologies, InteractionSignatures) {
        let process = Process::new(["phi"], ["phi"]);
        let resolved =
            ResolvedProcess::new(model, &process, GenerationType::Amplitude, options).unwrap();
        let external_edges = resolved.external_edges(model).unwrap();
        let signatures = InteractionSignatures::new(model, options).unwrap();
        let generation_signatures: Vec<_> = signatures.keys().cloned().collect();
        let mut settings: GenerationSettings<NodeColor, EdgeColor> = GenerationSettings::new()
            .max_loops(options.maximum_enumerated_loops())
            .max_vertices(vertices + external_edges.len())
            .allow_self_loops(true)
            .allow_zero_flow_edges(true);
        if let Some(partial) = partial {
            settings = settings.filter_fn(Box::new(move |graph, completed| {
                partial.admits(graph, completed)
            }));
        }
        let mut graphs: Vec<_> = Graph::generate(&external_edges, &generation_signatures, settings)
            .unwrap()
            .into_iter()
            .collect();
        graphs.sort_by(|left, right| left.0.cmp(&right.0));
        (graphs, signatures)
    }

    /// Whether an interaction assignment of `graph` passes the interaction
    /// filters of `options`.
    fn has_passing_assignment(
        generator: &Generator,
        graph: &Graph<NodeColor, EdgeColor>,
        signatures: &InteractionSignatures,
        options: &GenerationOptions,
    ) -> bool {
        generator
            .assign_interactions(graph, signatures, &AssignmentBudget::unbounded())
            .unwrap()
            .iter()
            .any(|(colored, _)| {
                generator
                    .passes_interaction_filters(colored, 0, options)
                    .unwrap()
            })
    }

    #[test]
    fn the_joint_bound_counts_every_vertex_against_all_its_budgets() {
        let model = two_point_counterterms_model();
        // At one loop the vertices carry at most two loop orders, and at most
        // one of them is a finite counterterm.
        let options = GenerationOptions::default()
            .with_loop_count(1, 1)
            .unwrap()
            .with_graph_filter(GenerationFilter::TotalLoopOrderRange((0, 3)))
            .with_graph_filter(GenerationFilter::RoleCounts(
                [(VertexRole::CtFinite, (0, Some(1)))].into(),
            ));
        let signatures = InteractionSignatures::new(&model, &options).unwrap();
        let low_valent = LowValent::new(&model, &signatures, &options, 1)
            .unwrap()
            .unwrap();
        // Per budget: two singular counterterms by the loop orders and one
        // finite counterterm by its count.
        assert_eq!(low_valent.counted_vertices(), 3);
        // Jointly two: a finite counterterm spends a loop order as well.
        assert_eq!(low_valent.joint_capacity(3), Some(2));
        assert_eq!(low_valent.ordered_capacity(), 2);
        // 2 L - 2 + E = 2 plus two two-point vertices, not 2 + 3.
        assert_eq!(bound(&model, &options), Some(4));

        // The bound is reached: searched far beyond it, the largest one-loop
        // graph with an assignment that passes the filters has four
        // interaction vertices.
        let generator = Generator::new(Arc::new(model.clone()));
        let (topologies, signatures) = phi_to_phi_topologies(&model, &options, 7, None);
        let largest = topologies
            .iter()
            .filter(|(graph, _)| {
                graph.num_loops() == 1
                    && has_passing_assignment(&generator, graph, &signatures, &options)
            })
            .map(|(graph, _)| {
                graph
                    .nodes()
                    .iter()
                    .filter(|node| node.data.external.is_none())
                    .count()
            })
            .max();
        assert_eq!(largest, Some(4));
    }

    /// The largest total weight of the rules of `low_valent` within its
    /// budgets, over every multiset of them.
    fn brute_force_capacity(low_valent: &LowValent<'_>) -> usize {
        let spent = |counts: &[usize], budget: &VertexBudget<'_>| {
            counts
                .iter()
                .zip(&low_valent.ordered)
                .map(|(count, (_, costs))| {
                    count
                        * costs
                            .iter()
                            .find(|(other, _)| other == budget)
                            .map_or(0, |(_, cost)| *cost)
                })
                .sum::<usize>()
        };
        let limits: Vec<usize> = low_valent
            .ordered
            .iter()
            .map(|(_, costs)| {
                costs
                    .iter()
                    .map(|(budget, cost)| low_valent.budgets[budget] / cost)
                    .min()
                    .unwrap()
            })
            .collect();
        let mut counts = vec![0_usize; limits.len()];
        let mut best = 0_usize;
        loop {
            if low_valent
                .budgets
                .iter()
                .all(|(budget, size)| spent(&counts[..], budget) <= *size)
            {
                let weight = counts
                    .iter()
                    .zip(&low_valent.ordered)
                    .map(|(count, (weight, _))| count * weight)
                    .sum::<usize>();
                best = best.max(weight);
            }
            let mut position = 0;
            loop {
                if position == counts.len() {
                    return best;
                }
                if counts[position] < limits[position] {
                    counts[position] += 1;
                    break;
                }
                counts[position] = 0;
                position += 1;
            }
        }
    }

    #[test]
    fn the_joint_bound_is_the_exact_knapsack_optimum() {
        // Small instances from a fixed linear congruential sequence.
        let mut state = 0x2545_f491_u64;
        let mut next = move |bound: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((state >> 33) % bound) as usize
        };
        for _ in 0..300 {
            let mut budgets = BTreeMap::new();
            for name in ["A", "B", "C"] {
                budgets.insert(VertexBudget::Order(name), next(6));
            }
            let mut ordered = Vec::new();
            for _ in 0..1 + next(4) {
                let mut costs = Vec::new();
                for name in ["A", "B", "C"] {
                    let cost = next(3);
                    if cost > 0 {
                        costs.push((VertexBudget::Order(name), cost));
                    }
                }
                if costs.is_empty() {
                    costs.push((VertexBudget::Order("A"), 1));
                }
                ordered.push((1 + next(2), costs));
            }
            let low_valent = LowValent {
                budgets,
                sourced_weight: 0,
                ordered,
            };
            let vertices = low_valent.counted_vertices();
            let joint = low_valent.joint_capacity(vertices).unwrap();
            assert_eq!(joint, brute_force_capacity(&low_valent));
            assert_eq!(low_valent.ordered_capacity(), joint);
            let largest_weight = low_valent.ordered.iter().map(|(weight, _)| *weight).max();
            assert!(joint <= largest_weight.unwrap() * vertices);
        }

        // A table beyond the limit falls back to the per-budget count.
        let wide = LowValent {
            budgets: [
                (VertexBudget::Order("A"), 1000),
                (VertexBudget::Order("B"), 1000),
            ]
            .into(),
            sourced_weight: 0,
            ordered: vec![
                (1, vec![(VertexBudget::Order("A"), 1)]),
                (1, vec![(VertexBudget::Order("B"), 1)]),
            ],
        };
        assert_eq!(wide.joint_capacity(wide.counted_vertices()), None);
        assert_eq!(wide.ordered_capacity(), 2000);
    }

    #[test]
    fn partial_budgets_keep_every_topology_with_an_assignment_in_range() {
        let model = two_point_counterterms_model();
        let generator = Generator::new(Arc::new(model.clone()));
        let filter_sets = [
            vec![GenerationFilter::TotalLoopOrderRange((0, 2))],
            vec![
                GenerationFilter::TotalLoopOrderRange((1, 2)),
                GenerationFilter::RoleCounts([(VertexRole::CtFinite, (1, Some(1)))].into()),
            ],
            vec![GenerationFilter::CouplingOrders(
                [("G".to_owned(), (0, Some(2))), ("CT".to_owned(), (1, None))].into(),
            )],
        ];
        for filters in filter_sets {
            let mut options = GenerationOptions::default().with_loop_count(0, 2).unwrap();
            for filter in filters.iter().cloned() {
                options = options.with_graph_filter(filter);
            }
            let (all, signatures) = phi_to_phi_topologies(&model, &options, 5, None);
            let budget = AssignmentBudget::new(&model, &options, true);
            let partial =
                PartialBudget::new(&signatures, &budget, options.maximum_enumerated_loops())
                    .unwrap()
                    .unwrap();
            let (kept, _) = phi_to_phi_topologies(&model, &options, 5, Some(partial.clone()));

            // The search keeps exactly the complete graphs that the test
            // admits, with their symmetry factors.
            let admitted: Vec<_> = all
                .iter()
                .filter(|(graph, _)| partial.admits(graph, graph.nodes().len()))
                .cloned()
                .collect();
            assert!(kept == admitted, "{filters:?}");
            assert!(kept.len() < all.len(), "{filters:?}");

            // No topology with an assignment that passes the filters is lost.
            // The signatures of the vertices are those of the search, also
            // with self-loops.
            let (mut passing, mut self_loops) = (0, 0);
            let mut signature = Vec::new();
            for (graph, _) in &all {
                assert_eq!(cycle_rank(graph), graph.num_loops());
                if graph
                    .edges()
                    .iter()
                    .any(|edge| edge.vertices.0 == edge.vertices.1)
                {
                    self_loops += 1;
                }
                for (index, node) in graph.nodes().iter().enumerate() {
                    if node.data.external.is_none() {
                        vertex_signature(graph, index, &mut signature);
                        assert!(signatures.0.contains_key(&signature));
                    }
                }
                if has_passing_assignment(&generator, graph, &signatures, &options) {
                    passing += 1;
                    assert!(kept.iter().any(|(other, _)| other == graph), "{filters:?}");
                }
            }
            assert!(passing > 0 && self_loops > 0, "{filters:?}");
        }
    }
}
