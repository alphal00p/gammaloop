//! Vertex rules that cannot occur in an accepted diagram, removed before the theory is compiled.
//!
//! Every condition below is necessary for a rule to occur in a connected diagram that the
//! generator accepts; a rule failing one occurs in no such diagram, so dropping it changes no
//! diagram. Fewer rules also merge more fields into flavour classes (see [`crate::Classes`]).
//!
//! With `d(v)` the degree of vertex `v`, its *excess* `d(v) - 2` sums over a connected diagram
//! with `L` loops and `E` legs to `2L - 2 + E`. For a coupling order `O` with graph-wide minimum
//! `O_min`, the *deficit* `excess(v) - O(v)` therefore sums to at most
//! `B = 2 L_max - 2 + E - O_min`. When every candidate rule has a nonnegative deficit, any set of
//! distinct vertices has a deficit of at most `B`, which bounds:
//!
//! - a single rule: its deficit is at most `B`;
//! - a rule together with the vertex holding a leg: a leg is attached to a vertex whose rule has
//!   the leg's stub, so a rule without that stub occurs only beside another vertex of at least
//!   the smallest deficit among the rules with the stub;
//! - two vertices joined by an edge (below).
//!
//! The fields close the conditions: a rule with more stubs of one kind than there are legs of
//! that stub joins one of them to a conjugate stub, on the same vertex as a self-loop when those
//! are admitted, or on another vertex whose rule has the conjugate stub and keeps the pair within
//! every budget. The conditions only grow stronger as rules are removed and are iterated to a
//! fixed point.

use std::collections::BTreeMap;

use feynkit_model::Model;

use super::GenerationError;
use super::enumeration::{CouplingBound, ParticleStub, ProcessExternals, VertexSignatures};
use crate::Request;

/// The stub multiset of a rule.
type StubCounts = BTreeMap<ParticleStub, usize>;

/// The deficit of every rule for one coupling order, with its graph-wide bound.
struct Budget {
    deficits: Vec<i64>,
    bound: i64,
}

/// The rules of a request with what the conditions read of them.
struct Reachability {
    stubs: Vec<StubCounts>,
    legs: StubCounts,
    budgets: Vec<Budget>,
    self_loops: bool,
}

impl VertexSignatures {
    /// Remove the rules that cannot occur in an accepted diagram of `request`; see the module
    /// documentation. Nothing is removed when a leg would be left without a rule to attach
    /// to, so a request without diagrams keeps its full theory and its own diagnostics.
    pub(crate) fn retain_reachable(
        &mut self,
        model: &Model,
        externals: &ProcessExternals,
        request: &Request,
    ) -> Result<(), GenerationError> {
        let Some(alive) = Reachability::new(model, self, externals, request)?.alive() else {
            return Ok(());
        };
        let mut keep = alive.iter().copied();
        self.rules
            .retain(|_| keep.next().expect("one flag per rule"));
        let mut keep = alive.iter().copied();
        self.stubs
            .retain(|_| keep.next().expect("one flag per rule"));
        Ok(())
    }
}

impl Reachability {
    fn new(
        model: &Model,
        signatures: &VertexSignatures,
        externals: &ProcessExternals,
        request: &Request,
    ) -> Result<Self, GenerationError> {
        let stubs: Vec<StubCounts> = signatures
            .stubs
            .iter()
            .map(|stubs| counts(stubs.iter().cloned()))
            .collect();
        let legs = counts(externals.legs().map(|(_, stub)| stub));
        let leg_count = legs.values().sum::<usize>();
        let excess = |stubs: &StubCounts| -> Option<i64> {
            i64::try_from(stubs.values().sum::<usize>())
                .ok()?
                .checked_sub(2)
        };
        // The excess of a connected diagram at the largest loop order.
        let maximum_excess = i64::try_from(*request.loops.range().end())
            .ok()
            .and_then(|loops| loops.checked_mul(2))
            .and_then(|twice| {
                i64::try_from(leg_count)
                    .ok()?
                    .checked_sub(2)?
                    .checked_add(twice)
            });
        let mut budgets = Vec::new();
        if let Some(maximum_excess) = maximum_excess {
            let bounds = &signatures.bounds;
            let orders = if bounds.iter().next().is_none() {
                Vec::new()
            } else {
                signatures
                    .rules
                    .iter()
                    .map(|&rule| Ok(model.vertex_rule_by_id(rule)?.coupling_orders(model)))
                    .collect::<Result<Vec<_>, GenerationError>>()?
            };
            for CouplingBound { name, minimum, .. } in bounds.iter() {
                let deficits = stubs
                    .iter()
                    .zip(&orders)
                    .map(|(stubs, orders)| {
                        let rule_excess = excess(stubs)?;
                        let order = i64::try_from(orders.get(name).copied().unwrap_or(0)).ok()?;
                        rule_excess.checked_sub(order)
                    })
                    .collect::<Option<Vec<_>>>();
                // The bound holds for subsets of vertices only when no deficit is negative.
                if let (Some(deficits), Ok(minimum)) = (deficits, i64::try_from(*minimum))
                    && deficits.iter().all(|&deficit| deficit >= 0)
                    && let Some(bound) = maximum_excess.checked_sub(minimum)
                {
                    budgets.push(Budget { deficits, bound });
                }
            }
        }
        Ok(Self {
            stubs,
            legs,
            budgets,
            self_loops: request.topology.admits_self_loops(),
        })
    }

    /// The surviving rules, or `None` to keep every rule.
    fn alive(&self) -> Option<Vec<bool>> {
        let mut alive = vec![true; self.stubs.len()];
        loop {
            // Per budget and leg stub, the smallest deficit of a vertex that can hold the leg.
            // A leg without a rule to attach to leaves no diagram to describe.
            let mut holders = vec![BTreeMap::new(); self.budgets.len()];
            for leg in self.legs.keys() {
                let holding = (0..alive.len())
                    .filter(|&rule| alive[rule] && self.stubs[rule].contains_key(leg))
                    .collect::<Vec<_>>();
                if holding.is_empty() {
                    return None;
                }
                for (budget, holders) in self.budgets.iter().zip(&mut holders) {
                    let smallest = holding.iter().map(|&rule| budget.deficits[rule]).min();
                    holders.insert(leg, smallest.expect("a nonempty holding set"));
                }
            }
            let removed = (0..alive.len())
                .filter(|&rule| alive[rule] && !self.admissible(rule, &alive, &holders))
                .collect::<Vec<_>>();
            if removed.is_empty() {
                break;
            }
            for rule in removed {
                alive[rule] = false;
            }
        }
        (alive.iter().any(|&alive| !alive) && alive.iter().any(|&alive| alive)).then_some(alive)
    }

    /// Whether `rule` passes every condition against the rules still `alive`.
    fn admissible(
        &self,
        rule: usize,
        alive: &[bool],
        holders: &[BTreeMap<&ParticleStub, i64>],
    ) -> bool {
        let stubs = &self.stubs[rule];
        let within = |partner: usize| {
            self.budgets
                .iter()
                .all(|budget| budget.deficits[rule] + budget.deficits[partner] <= budget.bound)
        };
        for (budget, holders) in self.budgets.iter().zip(holders) {
            let deficit = budget.deficits[rule];
            if deficit > budget.bound
                || holders
                    .iter()
                    .any(|(leg, held)| !stubs.contains_key(*leg) && deficit + held > budget.bound)
            {
                return false;
            }
        }
        stubs.iter().all(|(stub, &count)| {
            if count <= self.legs.get(stub).copied().unwrap_or(0) {
                return true;
            }
            // At least one of these stubs is paired with a conjugate stub.
            let conjugate = stub.clone().flipped();
            let self_loop = self.self_loops
                && if stub.flow.is_none() {
                    count >= 2
                } else {
                    stubs.contains_key(&conjugate)
                };
            self_loop
                || (0..alive.len()).any(|partner| {
                    alive[partner]
                        && self.stubs[partner].contains_key(&conjugate)
                        && within(partner)
                })
        })
    }
}

fn counts(stubs: impl IntoIterator<Item = ParticleStub>) -> StubCounts {
    let mut counts = StubCounts::new();
    for stub in stubs {
        *counts.entry(stub).or_default() += 1;
    }
    counts
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::generation::Generator;
    use crate::generation::enumeration::{GenerationDressingView, Pruner};
    use crate::{Classes, Loops, Orders, Process, Run, TopologyRules};
    use feynkit_model::VertexRuleId;
    use linnet::half_edge::generate::Run as EngineRun;
    use num_bigint::BigUint;
    use num_rational::BigRational;
    use std::sync::Arc;

    fn gluon_fusion(outgoing: &[&str], loops: usize, orders: Orders) -> Request {
        Process::new(["g", "g"], outgoing.iter().copied())
            .amplitude(Loops::total(loops..=loops))
            .with_orders(orders)
            .with_topology(TopologyRules::amputated())
    }

    /// The model rules of every diagram with its automorphism order, enumerated with or
    /// without the rules that reachability removes.
    fn diagrams(model: &Model, request: &Request, prune: bool) -> Vec<(Vec<VertexRuleId>, u128)> {
        let generator = Generator::new(model.clone());
        let search = generator.search(request, Classes::None).unwrap();
        let signatures = if prune {
            search.signatures
        } else {
            VertexSignatures::new(model, request).unwrap()
        };
        let pruner = Arc::new(Pruner::new(model, request, search.externals.legs().count()));
        let dressing_pruner = Arc::clone(&pruner);
        let plan = signatures
            .plan(
                model,
                &search.externals,
                request,
                Classes::None,
                move |view| pruner.keeps_skeleton(view),
                Some(move |view: &GenerationDressingView<'_>| dressing_pruner.keeps_dressing(view)),
            )
            .unwrap();
        let mut diagrams = plan
            .diagrams(&EngineRun::default())
            .unwrap()
            .map(|diagram| {
                let mut rules = diagram
                    .rules()
                    .iter()
                    .map(|&rule| signatures.rules[rule as usize])
                    .collect::<Vec<_>>();
                rules.sort();
                (rules, diagram.symmetry_factor().unwrap())
            })
            .collect::<Vec<_>>();
        diagrams.sort();
        diagrams
    }

    #[test]
    fn removed_rules_occur_in_no_accepted_diagram() {
        let model = Model::standard_model();
        let requests = [
            gluon_fusion(&["H", "g"], 1, Orders::new().exact("QCD", 3)),
            gluon_fusion(&["H", "g"], 2, Orders::new().exact("QCD", 5)),
            gluon_fusion(&["H"], 2, Orders::new().exact("QCD", 4)),
            // Without the amputation vetoes, snails and self-loops reach more rules.
            Process::new(["g", "g"], ["H"])
                .amplitude(Loops::total(1..=1))
                .with_orders(Orders::new().exact("QCD", 2)),
            Process::new(["e+", "e-"], ["mu+", "mu-"])
                .amplitude(Loops::total(1..=1))
                .with_orders(Orders::new().max("QED", 4)),
            Process::new(["u", "u~"], ["d", "d~"])
                .amplitude(Loops::total(0..=1))
                .with_orders(Orders::new().exact("QCD", 2).max("QED", 2)),
            Process::new(["e+", "e-"], ["a"]).cross_section(Loops::forward(2..=2)),
        ];
        for request in &requests {
            let pruned = diagrams(&model, request, true);
            assert!(!pruned.is_empty(), "{request:?}");
            assert_eq!(pruned, diagrams(&model, request, false), "{request:?}");
        }
    }

    #[test]
    fn three_loop_gluon_fusion_keeps_only_qcd_and_quark_yukawa_rules() {
        let model = Model::standard_model();
        let rules = |request: &Request| {
            Generator::new(model.clone())
                .search(request, Classes::Auto)
                .unwrap()
                .signatures
                .rules
        };
        let hg = gluon_fusion(&["H", "g"], 3, Orders::new().exact("QCD", 7));
        let kept = rules(&hg);
        assert_eq!(kept.len(), 15);
        let higgs = model.particle_id("H").unwrap();
        let gluon = model.particle_id("g").unwrap();
        let yukawas = kept
            .iter()
            .filter(|&&rule| {
                let rule = model.vertex_rule_by_id(rule).unwrap();
                rule.particles.contains(&higgs)
            })
            .count();
        assert_eq!(yukawas, 6);
        assert!(kept.iter().all(|&rule| {
            let rule = model.vertex_rule_by_id(rule).unwrap();
            rule.particles.contains(&higgs) || rule.particles.contains(&gluon)
        }));
        assert_eq!(
            rules(&gluon_fusion(
                &["H", "g"],
                3,
                Orders::new().exact("QCD", 7).exact("QED", 1)
            )),
            kept
        );
        assert_eq!(
            rules(&gluon_fusion(&["H"], 3, Orders::new().exact("QCD", 6))),
            kept
        );
        // The quarks now share one flavour class.
        let report = hg.explain(&model).unwrap();
        let classes = report
            .criteria
            .iter()
            .find(|criterion| criterion.criterion == "flavour classes")
            .unwrap();
        assert_eq!(
            classes.effective,
            "Auto; 1 nontrivial directed single-line classes"
        );

        let counts = hg
            .count(Arc::new(model), &Run::default().threads(1))
            .unwrap();
        assert!(counts.complete);
        assert_eq!(counts.diagrams, BigUint::from(85_446u32));
        assert_eq!(counts.sum_inv_aut, BigRational::from_integer(80_700.into()));
    }

    #[test]
    fn reachability_preserves_rule_ranks_for_hooks_and_handles_extreme_order_bounds() {
        let model = Model::from_json(
            r#"{
                "name": "hook_rank_model",
                "restriction": null,
                "orders": [{"name": "Q", "expansion_order": 99, "hierarchy": 1}],
                "parameters": [
                    {"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal", "parameter_type": "real", "value": [0.0, 0.0], "expression": null}
                ],
                "particles": [
                    {"pdg_code": 100, "name": "x", "antiname": "x", "spin": 1, "color": 1, "mass": "ZERO", "width": "ZERO", "texname": "x", "antitexname": "x", "charge": 0.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0},
                    {"pdg_code": 101, "name": "phi", "antiname": "phi", "spin": 1, "color": 1, "mass": "ZERO", "width": "ZERO", "texname": "phi", "antitexname": "phi", "charge": 0.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0}
                ],
                "propagators": [
                    {"name": "x_prop", "particle": "x", "numerator": "1", "denominator": "P^2"},
                    {"name": "phi_prop", "particle": "phi", "numerator": "1", "denominator": "P^2"}
                ],
                "lorentz_structures": [
                    {"name": "SSS1", "spins": [1, 1, 1], "structure": "1"}
                ],
                "couplings": [
                    {"name": "GC_0", "expression": "1", "orders": [], "value": null},
                    {"name": "GC_1", "expression": "1", "orders": [["Q", 1]], "value": null}
                ],
                "vertex_rules": [
                    {"name": "V_x3", "particles": ["x", "x", "x"], "color_structures": ["1"], "lorentz_structures": ["SSS1"], "couplings": [["GC_0"]]},
                    {"name": "V_phi3", "particles": ["phi", "phi", "phi"], "color_structures": ["1"], "lorentz_structures": ["SSS1"], "couplings": [["GC_1"]]}
                ],
                "functions": [],
                "form_factors": []
            }"#,
        )
        .unwrap();
        // Without a hook, reachability prunes the unreachable x^3 rule.
        let base = Process::new(["phi"], ["phi", "phi"])
            .amplitude(Loops::total(0..=0))
            .with_orders(Orders::new().exact("Q", 1));
        let generator = Generator::new(Arc::new(model.clone()));
        assert_eq!(
            generator
                .search(&base, Classes::Auto)
                .unwrap()
                .signatures
                .rules
                .len(),
            1
        );
        // With a selection hook inspecting local signature rank 1 (V_phi3),
        // reachability stays disabled so rank 1 remains stable.
        let hooked = base.clone().select(|view| {
            (0..view.n_vertices()).all(|vertex| view.rules(vertex) == Some(&[1][..]))
        });
        assert_eq!(
            generator
                .search(&hooked, Classes::Auto)
                .unwrap()
                .signatures
                .rules
                .len(),
            2
        );
        let diagrams = hooked
            .generate(Arc::new(model.clone()), &Run::default().threads(1))
            .unwrap();
        assert_eq!(diagrams.len(), 1);

        // Extreme minimum order on a 0-loop vacuum request must not panic in checked_sub.
        let extreme = Process::new([""; 0], [""; 0])
            .amplitude(Loops::total(0..=0))
            .with_orders(Orders::new().exact("Q", i64::MAX as usize));
        let _ = generator.search(&extreme, Classes::Auto);
    }
}
