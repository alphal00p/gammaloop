//! Additive vertex budgets of the interaction assignments.
//!
//! Three graph filters bound a sum over the interaction vertices of a diagram:
//! `TotalLoopOrderRange` (the loop count plus the vertex loop orders),
//! `RoleCounts` (the vertices of each listed role) and `CouplingOrders` (the
//! coupling powers). Each vertex adds a nonnegative cost that depends on its
//! rule only, so for a topology with `L` loops an assignment of one rule per
//! vertex passes these filters exactly when every sum of costs lies in its
//! range; for the loop order the range of the vertex sum is
//! `[minimum − L, maximum − L]`, clipped at zero, and empty for `L > maximum`.
//!
//! The search chooses the rules vertex by vertex. For every resource it keeps
//! the sum `s` of the costs chosen so far, and knows the smallest and largest
//! sums `m` and `M` that the remaining vertices can add. Every completion of a
//! branch has a total in `[s + m, s + M]`, so a branch with `s + m > maximum`
//! or `s + M < minimum` has no completion in range and is cut. At a leaf no
//! vertex remains (`m = M = 0`), so the leaves are exactly the assignments
//! whose sums all lie in their ranges: no assignment that passes the filters
//! is cut and none that fails them is kept.
//!
//! The filters are applied to the graph after canonicalization, which keeps
//! the rule of every vertex, and, for left/right-symmetrized cross sections,
//! after the CP repair of the rules (`ResolvedProcess::repair_cp_interaction_rules`).
//! The repair keeps the coupling orders of a rule by construction, but could
//! exchange a rule for a CP partner of another loop order or role. The
//! loop-order and role budgets are therefore used there only when no such
//! partner exists in the model ([`cp_repair_keeps_rule_budgets`]).

use std::collections::BTreeMap;

use feynkit_model::{Model, VertexRole};
use symbolica::graph::HalfEdge;

use super::{ColoredNode, EdgeColor, GenerationError, vertex_rule_signature};
use crate::{GenerationFilter, GenerationOptions};

/// What a resource counts at one interaction vertex.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Resource {
    /// The loop order of the rule; its range bounds the loop count plus the
    /// vertex loop orders.
    LoopOrder,
    /// One for a rule of this role.
    Role(VertexRole),
    /// The power of this coupling order in the rule.
    Order(String),
}

/// The inclusive range `minimum..=maximum` of a sum of vertex costs;
/// `usize::MAX` stands for no upper bound.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct SumRange {
    pub(super) minimum: usize,
    pub(super) maximum: usize,
}

/// The additive budgets of the graph filters and the cost of every rule of
/// the model against them.
pub(super) struct AssignmentBudget {
    resources: Vec<(Resource, SumRange)>,
    /// The costs of the rule with index `i` at `costs[i]`, one per resource.
    costs: Vec<Vec<usize>>,
    /// The costs of an external node.
    zero: Vec<usize>,
}

impl AssignmentBudget {
    /// No budget: every assignment is enumerated.
    pub(super) fn unbounded() -> Self {
        Self {
            resources: Vec::new(),
            costs: Vec::new(),
            zero: Vec::new(),
        }
    }

    /// The budgets of the graph filters of `options`. Without
    /// `rule_budgets_exact` the loop-order and role budgets are left out (see
    /// the module documentation); the coupling orders are always used.
    pub(super) fn new(
        model: &Model,
        options: &GenerationOptions,
        rule_budgets_exact: bool,
    ) -> Self {
        let mut resources = Vec::new();
        for filter in &options.graph_filters {
            match filter {
                GenerationFilter::TotalLoopOrderRange((minimum, maximum)) => {
                    if rule_budgets_exact {
                        resources.push((
                            Resource::LoopOrder,
                            SumRange {
                                minimum: *minimum,
                                maximum: *maximum,
                            },
                        ));
                    }
                }
                GenerationFilter::RoleCounts(required) => {
                    if rule_budgets_exact {
                        resources.extend(required.iter().map(|(role, (minimum, maximum))| {
                            (
                                Resource::Role(*role),
                                SumRange {
                                    minimum: *minimum,
                                    maximum: maximum.unwrap_or(usize::MAX),
                                },
                            )
                        }));
                    }
                }
                GenerationFilter::CouplingOrders(required) => {
                    resources.extend(required.iter().map(|(name, (minimum, maximum))| {
                        (
                            Resource::Order(name.clone()),
                            SumRange {
                                minimum: *minimum,
                                maximum: maximum.unwrap_or(usize::MAX),
                            },
                        )
                    }));
                }
                // Not sums of rule costs, or (the vertex and particle
                // selections) already applied to the signature table: the
                // search never cuts on them.
                GenerationFilter::SelfEnergy(_)
                | GenerationFilter::Tadpoles(_)
                | GenerationFilter::ZeroSnails(_)
                | GenerationFilter::Sewn(_)
                | GenerationFilter::ParticleVeto(_)
                | GenerationFilter::VertexAllow(_)
                | GenerationFilter::VertexVeto(_)
                | GenerationFilter::MaxNumberOfBridges(_)
                | GenerationFilter::LoopCountRange(_)
                | GenerationFilter::BlobRange(_)
                | GenerationFilter::SpectatorRange(_)
                | GenerationFilter::PerturbativeOrders(_)
                | GenerationFilter::FermionLoopCountRange(_)
                | GenerationFilter::FactorizedLoopTopologiesCountRange(_)
                | GenerationFilter::LoopOneParticleIrreducible => {}
            }
        }
        // Every assignment satisfies a role or coupling-order range from zero
        // without an upper bound. The loop-order range depends on the loops.
        resources.retain(|(resource, range)| {
            matches!(resource, Resource::LoopOrder)
                || range.minimum > 0
                || range.maximum != usize::MAX
        });
        if resources.is_empty() {
            return Self::unbounded();
        }
        let orders_needed = resources
            .iter()
            .any(|(resource, _)| matches!(resource, Resource::Order(_)));
        let costs: Vec<Vec<usize>> = model
            .vertex_rules()
            .iter()
            .map(|rule| {
                let orders = if orders_needed {
                    rule.coupling_orders(model)
                } else {
                    BTreeMap::new()
                };
                resources
                    .iter()
                    .map(|(resource, _)| match resource {
                        Resource::LoopOrder => rule.loop_order as usize,
                        Resource::Role(role) => usize::from(rule.role == *role),
                        Resource::Order(name) => orders.get(name).copied().unwrap_or(0),
                    })
                    .collect::<Vec<usize>>()
            })
            .collect();
        let zero = vec![0; resources.len()];
        Self {
            resources,
            costs,
            zero,
        }
    }

    /// Whether the budget bounds nothing.
    #[cfg(test)]
    pub(super) fn is_unbounded(&self) -> bool {
        self.resources.is_empty()
    }

    /// The ranges of the vertex sums of a graph with `loops` loops, one per
    /// resource; `None` when the loop count alone exceeds the total loop
    /// order.
    pub(super) fn ranges_at(&self, loops: usize) -> Option<Vec<SumRange>> {
        let mut ranges = Vec::with_capacity(self.resources.len());
        for (resource, range) in &self.resources {
            ranges.push(match resource {
                Resource::LoopOrder => {
                    if loops > range.maximum {
                        return None;
                    }
                    SumRange {
                        minimum: range.minimum.saturating_sub(loops),
                        maximum: range.maximum - loops,
                    }
                }
                Resource::Role(_) | Resource::Order(_) => *range,
            });
        }
        Some(ranges)
    }

    /// The costs of a node, one per resource: zero for an external node.
    pub(super) fn cost(&self, node: &ColoredNode) -> Result<&[usize], GenerationError> {
        match node {
            ColoredNode::Interaction(rule) if !self.resources.is_empty() => self
                .costs
                .get(rule.index())
                .map(Vec::as_slice)
                .ok_or_else(|| {
                    GenerationError::GraphConstruction(format!(
                        "vertex rule #{} is not a rule of the model",
                        rule.index()
                    ))
                }),
            ColoredNode::Interaction(_) | ColoredNode::External(_) => Ok(self.zero.as_slice()),
        }
    }
}

/// Calls `leaf` with every choice of one option per position, given as the
/// option indices, whose cost sums all lie in `ranges`, in lexicographic
/// order of the indices. `costs[position][option]` holds one cost per range.
/// Returns the number of search nodes entered, leaves included.
pub(super) fn for_each_within(
    costs: &[Vec<&[usize]>],
    ranges: &[SumRange],
    mut leaf: impl FnMut(&[usize]),
) -> usize {
    if costs.iter().any(Vec::is_empty) {
        return 0;
    }
    let resources = ranges.len();
    // `reach[p * resources + k]`: the smallest and the largest sum of
    // resource `k` that the positions from `p` on can add.
    let mut reach = vec![(0_usize, 0_usize); (costs.len() + 1) * resources];
    for position in (0..costs.len()).rev() {
        for resource in 0..resources {
            let (low, high) = costs[position]
                .iter()
                .fold((usize::MAX, 0_usize), |(low, high), cost| {
                    (low.min(cost[resource]), high.max(cost[resource]))
                });
            let (rest_low, rest_high) = reach[(position + 1) * resources + resource];
            reach[position * resources + resource] =
                (low.saturating_add(rest_low), high.saturating_add(rest_high));
        }
    }
    let search = Search {
        costs,
        ranges,
        reach,
    };
    let mut state = SearchState {
        totals: vec![0; resources],
        chosen: Vec::with_capacity(costs.len()),
        nodes: 0,
    };
    search.descend(0, &mut state, &mut leaf);
    state.nodes
}

struct Search<'a> {
    costs: &'a [Vec<&'a [usize]>],
    ranges: &'a [SumRange],
    reach: Vec<(usize, usize)>,
}

struct SearchState {
    totals: Vec<usize>,
    chosen: Vec<usize>,
    nodes: usize,
}

impl Search<'_> {
    fn descend<F: FnMut(&[usize])>(&self, position: usize, state: &mut SearchState, leaf: &mut F) {
        state.nodes += 1;
        if position == self.costs.len() {
            leaf(state.chosen.as_slice());
            return;
        }
        let resources = self.ranges.len();
        let rest = &self.reach[(position + 1) * resources..(position + 2) * resources];
        for (option, cost) in self.costs[position].iter().enumerate() {
            if !self.admits(&state.totals, cost, rest) {
                continue;
            }
            for (total, cost) in state.totals.iter_mut().zip(cost.iter()) {
                *total += *cost;
            }
            state.chosen.push(option);
            self.descend(position + 1, state, leaf);
            state.chosen.pop();
            for (total, cost) in state.totals.iter_mut().zip(cost.iter()) {
                *total -= *cost;
            }
        }
    }

    /// Whether adding `cost` to `totals` leaves every range reachable by the
    /// positions that follow, whose possible sums are `rest`.
    fn admits(&self, totals: &[usize], cost: &[usize], rest: &[(usize, usize)]) -> bool {
        self.ranges.iter().zip(totals).zip(cost).zip(rest).all(
            |(((range, total), cost), (low, high))| {
                let total = total.saturating_add(*cost);
                total.saturating_add(*low) <= range.maximum
                    && total.saturating_add(*high) >= range.minimum
            },
        )
    }
}

/// Whether the CP repair of the interaction rules keeps the loop order and
/// the role of every vertex it can change.
///
/// The repair replaces the rule of a vertex whose legs carry the CP conjugate
/// of the rule's signature (all directions reversed) by the one rule of that
/// signature with the same coupling orders, and fails when there is none or
/// several. It never touches a rule whose signature is its own conjugate, as
/// such a vertex always matches its rule. The loop-order and role budgets
/// stay exact when every rule that can be replaced has the same loop order
/// and role as its unique partner.
pub(super) fn cp_repair_keeps_rule_budgets(model: &Model) -> Result<bool, GenerationError> {
    type PartnerKey = (Vec<HalfEdge<EdgeColor>>, BTreeMap<String, usize>);
    let mut keys: Vec<PartnerKey> = Vec::with_capacity(model.vertex_rules().len());
    let mut partners: BTreeMap<PartnerKey, Vec<usize>> = BTreeMap::new();
    for (index, rule) in model.vertex_rules().iter().enumerate() {
        let key = (
            vertex_rule_signature(model, rule)?,
            rule.coupling_orders(model),
        );
        partners.entry(key.clone()).or_default().push(index);
        keys.push(key);
    }
    for (index, (signature, orders)) in keys.into_iter().enumerate() {
        let mut conjugate = signature
            .iter()
            .map(|half_edge| HalfEdge {
                direction: half_edge.direction.map(|direction| !direction),
                data: half_edge.data,
            })
            .collect::<Vec<_>>();
        conjugate.sort();
        if conjugate == signature {
            continue;
        }
        if let Some([partner]) = partners.get(&(conjugate, orders)).map(Vec::as_slice) {
            let rule = &model.vertex_rules()[index];
            let partner = &model.vertex_rules()[*partner];
            if partner.loop_order != rule.loop_order || partner.role != rule.role {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use feynkit_model::{Model, VertexRole};
    use serde_json::{Value, json};
    use symbolica::graph::{GenerationSettings, Graph};

    use super::super::{
        EdgeColor, Generator, InteractionAssignment, InteractionSignatures, NodeColor,
        ResolvedProcess,
    };
    use super::{AssignmentBudget, SumRange, cp_repair_keeps_rule_budgets, for_each_within};
    use crate::{GenerationFilter, GenerationOptions, GenerationType, Process};

    /// Six vertices with ten candidate rules each, as the costs
    /// `[loop order, breaking]`: one tree rule, four one-loop counterterms
    /// (one of them a breaking insertion) and five two-loop counterterms (one
    /// of them breaking).
    fn counterterm_costs() -> Vec<[usize; 2]> {
        vec![
            [0, 0],
            [1, 0],
            [1, 0],
            [1, 0],
            [1, 1],
            [2, 0],
            [2, 0],
            [2, 0],
            [2, 0],
            [2, 1],
        ]
    }

    #[test]
    fn the_search_keeps_exactly_the_assignments_in_range() {
        const VERTICES: usize = 6;
        let options = counterterm_costs();
        let row: Vec<&[usize]> = options.iter().map(|cost| cost.as_slice()).collect();
        let costs = vec![row; VERTICES];
        // One loop at total loop order three: the vertices carry two loop
        // orders, and exactly one breaking insertion.
        let ranges = [
            SumRange {
                minimum: 2,
                maximum: 2,
            },
            SumRange {
                minimum: 1,
                maximum: 1,
            },
        ];
        let mut pruned = Vec::new();
        let nodes = for_each_within(&costs, &ranges, |chosen| pruned.push(chosen.to_vec()));

        // The Cartesian product of 10^6 assignments, in the same order.
        let mut naive = Vec::new();
        let mut chosen = [0_usize; VERTICES];
        'product: loop {
            let mut sums = [0_usize; 2];
            for option in chosen {
                sums[0] += options[option][0];
                sums[1] += options[option][1];
            }
            if sums == [2, 1] {
                naive.push(chosen.to_vec());
            }
            for position in (0..VERTICES).rev() {
                chosen[position] += 1;
                if chosen[position] < options.len() {
                    continue 'product;
                }
                chosen[position] = 0;
            }
            break;
        }
        assert_eq!(pruned, naive);
        // One two-loop breaking vertex (6 placements), or a one-loop breaking
        // vertex with one of three other one-loop counterterms (6 * 5 * 3).
        assert_eq!(pruned.len(), 6 + 6 * 5 * 3);
        assert!(nodes < 1_000, "{nodes} search nodes");
    }

    #[test]
    fn an_empty_range_or_an_empty_position_has_no_leaf() {
        let options = counterterm_costs();
        let row: Vec<&[usize]> = options.iter().map(|cost| cost.as_slice()).collect();
        let costs = vec![row.clone(); 3];
        let unreachable = [
            SumRange {
                minimum: 7,
                maximum: 9,
            },
            SumRange {
                minimum: 0,
                maximum: usize::MAX,
            },
        ];
        let mut leaves = 0;
        let nodes = for_each_within(&costs, &unreachable, |_| leaves += 1);
        assert_eq!((leaves, nodes), (0, 1));
        let empty = vec![row, Vec::new()];
        assert_eq!(
            for_each_within(&empty, &unreachable[1..], |_| leaves += 1),
            0
        );
        // Without ranges every assignment is a leaf.
        let no_cost: &[usize] = &[];
        let unranged = vec![vec![no_cost; 2]; 3];
        assert_eq!(for_each_within(&unranged, &[], |_| leaves += 1), 15);
        assert_eq!(leaves, 8);
    }

    /// A version-2 cubic scalar theory with counterterms of one and two loops
    /// on the three-point vertex and of one loop on the two-point vertex; the
    /// order `X` counts loop orders.
    fn counterterm_model() -> Model {
        let rule = |name: &str, legs: usize, coupling: &str, loop_order: u32, role: &str| {
            let particles = vec!["phi"; legs];
            let structure = if legs == 3 { "S3" } else { "S2" };
            json!({
                "name": name, "particles": particles, "color_structures": ["1"],
                "lorentz_structures": [structure],
                "couplings": [[coupling]], "loop_order": loop_order, "role": role
            })
        };
        let definition: Value = json!({
            "schema_version": 2, "name": "phi3_budget", "restriction": null,
            "orders": [
                {"name": "G", "expansion_order": 99, "hierarchy": 1},
                {"name": "X", "expansion_order": 99, "hierarchy": 2}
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
                {"name": "S2", "spins": [1, 1], "structure": "1"},
                {"name": "S3", "spins": [1, 1, 1], "structure": "1"}
            ],
            "couplings": [
                {"name": "GC_T", "expression": "g", "orders": [["G", 1]], "value": null},
                {"name": "GC_1", "expression": "d1", "orders": [["G", 1], ["X", 1]], "value": null},
                {"name": "GC_2", "expression": "d2", "orders": [["G", 1], ["X", 2]], "value": null},
                {"name": "GC_M", "expression": "dm", "orders": [["X", 1]], "value": null}
            ],
            "vertex_rules": [
                rule("T3", 3, "GC_T", 0, "tree"),
                rule("C3", 3, "GC_1", 1, "ct_singular"),
                rule("F3", 3, "GC_1", 1, "ct_finite"),
                rule("D3", 3, "GC_2", 2, "ct_singular"),
                rule("C2", 2, "GC_M", 1, "ct_singular"),
                rule("F2", 2, "GC_M", 1, "ct_finite")
            ]
        });
        Model::from_json(&definition.to_string()).unwrap()
    }

    /// The topologies of `phi -> phi` with up to `loops` loops and at most
    /// `vertices` interaction vertices.
    fn topologies(
        model: &Model,
        options: &GenerationOptions,
        loops: usize,
        vertices: usize,
    ) -> (Vec<Graph<NodeColor, EdgeColor>>, InteractionSignatures) {
        let process = Process::new(["phi"], ["phi"]);
        let resolved =
            ResolvedProcess::new(model, &process, GenerationType::Amplitude, options).unwrap();
        let external_edges = resolved.external_edges(model).unwrap();
        let signatures = InteractionSignatures::new(model, options).unwrap();
        let generation_signatures: Vec<_> = signatures.keys().cloned().collect();
        let settings = GenerationSettings::new()
            .max_loops(loops)
            .max_vertices(vertices + external_edges.len())
            .allow_self_loops(true);
        let mut graphs: Vec<_> = Graph::generate(&external_edges, &generation_signatures, settings)
            .unwrap()
            .into_keys()
            .collect();
        graphs.sort();
        (graphs, signatures)
    }

    #[test]
    fn pruned_assignments_are_the_filtered_cartesian_product() {
        let model = counterterm_model();
        let generator = Generator::new(Arc::new(model.clone()));
        let filter_sets = [
            vec![GenerationFilter::TotalLoopOrderRange((2, 2))],
            vec![
                GenerationFilter::TotalLoopOrderRange((1, 2)),
                GenerationFilter::RoleCounts([(VertexRole::CtFinite, (1, Some(1)))].into()),
            ],
            vec![GenerationFilter::CouplingOrders(
                [
                    ("X".to_owned(), (1, Some(2))),
                    ("G".to_owned(), (0, Some(3))),
                ]
                .into(),
            )],
            vec![
                GenerationFilter::TotalLoopOrderRange((2, 3)),
                GenerationFilter::RoleCounts([(VertexRole::CtSingular, (0, Some(1)))].into()),
                GenerationFilter::CouplingOrders([("G".to_owned(), (2, None))].into()),
            ],
        ];
        for filters in filter_sets {
            let mut options = GenerationOptions::default().with_loop_count(0, 2).unwrap();
            for filter in filters.iter().cloned() {
                options = options.with_graph_filter(filter);
            }
            let (graphs, signatures) = topologies(&model, &options, 2, 5);
            assert!(!graphs.is_empty());
            let budget = AssignmentBudget::new(&model, &options, true);
            assert!(!budget.is_unbounded());
            let (mut kept, mut enumerated) = (0, 0);
            for graph in &graphs {
                let pruned = generator
                    .assign_interactions(graph, &signatures, &budget)
                    .unwrap();
                let naive: Vec<InteractionAssignment> = generator
                    .assign_interactions(graph, &signatures, &AssignmentBudget::unbounded())
                    .unwrap();
                enumerated += naive.len();
                let filtered: Vec<InteractionAssignment> = naive
                    .into_iter()
                    .filter(|(colored, _)| {
                        generator
                            .passes_interaction_filters(colored, 0, &options)
                            .unwrap()
                    })
                    .collect();
                assert_eq!(pruned, filtered, "{filters:?}");
                kept += pruned.len();
            }
            assert!(
                kept > 0 && kept < enumerated,
                "{filters:?}: {kept} of {enumerated}"
            );
        }
    }

    #[test]
    fn loop_order_ranges_follow_the_loop_count() {
        let model = counterterm_model();
        let options = GenerationOptions::default()
            .with_graph_filter(GenerationFilter::TotalLoopOrderRange((1, 3)))
            .with_graph_filter(GenerationFilter::RoleCounts(
                [(VertexRole::CtFinite, (0, None))].into(),
            ));
        let budget = AssignmentBudget::new(&model, &options, true);
        let range = |minimum, maximum| SumRange { minimum, maximum };
        // The unbounded role range is dropped.
        assert_eq!(budget.ranges_at(0), Some(vec![range(1, 3)]));
        assert_eq!(budget.ranges_at(2), Some(vec![range(0, 1)]));
        assert_eq!(budget.ranges_at(3), Some(vec![range(0, 0)]));
        assert_eq!(budget.ranges_at(4), None);
        // Without exact rule budgets only coupling orders remain.
        assert!(AssignmentBudget::new(&model, &options, false).is_unbounded());
    }

    #[test]
    fn cp_partners_of_another_loop_order_disable_the_rule_budgets() {
        // A complex scalar `s` and the vertices `s s phi` and `s~ s~ phi`, the
        // only rules whose signature is not its own CP conjugate: each is the
        // other's unique partner.
        let mut definition: Value = serde_json::to_value(counterterm_model()).unwrap();
        definition["schema_version"] = json!(2);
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
        let pair = |conjugate_loop_order: u32, conjugate_role: &str| {
            let mut definition = definition.clone();
            definition["vertex_rules"].as_array_mut().unwrap().extend([
                json!({"name": "SS", "particles": ["s", "s", "phi"], "color_structures": ["1"],
                       "lorentz_structures": ["S3"], "couplings": [["GC_1"]],
                       "loop_order": 1, "role": "ct_singular"}),
                json!({"name": "SSbar", "particles": ["s~", "s~", "phi"],
                       "color_structures": ["1"], "lorentz_structures": ["S3"],
                       "couplings": [["GC_1"]], "loop_order": conjugate_loop_order,
                       "role": conjugate_role}),
            ]);
            Model::from_json(&definition.to_string()).unwrap()
        };
        assert!(cp_repair_keeps_rule_budgets(&counterterm_model()).unwrap());
        assert!(cp_repair_keeps_rule_budgets(&pair(1, "ct_singular")).unwrap());
        assert!(!cp_repair_keeps_rule_budgets(&pair(2, "ct_singular")).unwrap());
        assert!(!cp_repair_keeps_rule_budgets(&pair(1, "ct_finite")).unwrap());
    }
}
