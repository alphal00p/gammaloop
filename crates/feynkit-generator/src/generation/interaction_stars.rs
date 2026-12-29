//! Model-local interaction stars: ordered particle ports and their UFO-slot maps.
//!
//! A plan refers only to positions in a vertex's ordered incidence. Each use
//! binds the current edge/half-edge identities and flow; graph frames and
//! symbolic expression ownership remain with their existing owners.
use std::collections::{BTreeMap, HashMap};
use std::sync::{OnceLock, RwLock};

use super::{GeneratedGraph, GenerationError, NumeratorHalfEdge, ParticleStub, incoming_stub};
use feynkit_model::{Model, ParticleId, VertexRule, VertexRuleId};
use linnet::half_edge::involution::Flow;

pub(super) struct InteractionStars {
    incoming: Vec<ParticleStub>,
    cp_particles: Vec<Option<ParticleId>>,
    rules: Vec<RulePorts>,
}

struct Port {
    particle: ParticleId,
    stub: ParticleStub,
    spin: i64,
    color: i64,
}

pub(super) struct RulePorts {
    ports: Vec<Port>,
    signature: Vec<ParticleStub>,
    conjugate: Option<Vec<ParticleStub>>,
    cp_candidates: OnceLock<Vec<VertexRuleId>>,
    slots: RwLock<HashMap<Vec<ParticleStub>, Box<[usize]>>>,
    /// The slots of the anticommuting legs in the reference order of a rule at which every one of
    /// them ends a line. Empty for a rule that continues at most one line.
    contact: Vec<usize>,
}

/// Scratch incidence, reused across a diagram's vertices. Both ends of a loop
/// retain their separate positions even when they carry the same particle.
#[derive(Default)]
pub(super) struct InteractionStar {
    legs: Vec<NumeratorHalfEdge>,
    stubs: Vec<ParticleStub>,
}

impl InteractionStar {
    /// The legs with their stubs.
    pub(super) fn legs(&self) -> impl Iterator<Item = (&ParticleStub, &NumeratorHalfEdge)> {
        self.stubs.iter().zip(&self.legs)
    }
}

impl InteractionStars {
    pub(super) fn repair_graph(
        &self,
        graph: GeneratedGraph,
        model: &Model,
    ) -> Result<GeneratedGraph, GenerationError> {
        let mut replacements = BTreeMap::new();
        let mut star = InteractionStar::default();
        for (vertex, rule_id) in graph.vertices().enumerate() {
            model.vertex_rule_by_id(rule_id)?;
            self.read(&graph, vertex, model, &mut star)?;
            let repaired = self.repair_rule(rule_id, vertex, &star, model)?;
            if repaired != rule_id {
                replacements.insert(vertex, repaired);
            }
        }
        if replacements.is_empty() {
            return Ok(graph);
        }
        let rules = graph
            .vertices()
            .enumerate()
            .map(|(vertex, rule)| replacements.get(&vertex).copied().unwrap_or(rule))
            .collect::<Vec<_>>();
        Ok(graph.with_vertex_rules(rules))
    }

    pub(super) fn new(model: &Model) -> Self {
        // Model construction has already resolved every particle reference.
        // This prepares metadata only; rule expressions are still lowered on demand.
        let incoming: Vec<_> = model
            .particles()
            .iter()
            .map(|p| incoming_stub(model, p))
            .collect();
        // CP preserves ghost number. Charged ghost partners come from the model's
        // validated covariant quartets, at the same slot in the conjugate quartet.
        // Neutral ghosts in real color representations retain their own field.
        let mut cp_particles: Vec<_> = model
            .particles()
            .iter()
            .enumerate()
            .map(|(index, particle)| {
                if !particle.is_ghost() {
                    Some(particle.antiparticle)
                } else if particle.charge.is_zero() && matches!(particle.color, 1 | 8) {
                    Some(ParticleId::from_index(index))
                } else {
                    None
                }
            })
            .collect();
        for (&vector, members) in model.covariant_cut_multiplets() {
            let vector = model
                .particle_by_pdg(vector)
                .expect("validated quartet vector");
            let conjugate = model
                .particle_by_id(vector.antiparticle)
                .expect("validated antiparticle");
            let partners = &model.covariant_cut_multiplets()[&conjugate.pdg_code];
            for slot in [2, 3] {
                let source = model
                    .particle_id_by_pdg(members[slot])
                    .expect("validated quartet ghost");
                let target = model
                    .particle_id_by_pdg(partners[slot])
                    .expect("validated CP quartet ghost");
                cp_particles[source.index()] = Some(target);
            }
        }
        let rules = model
            .vertex_rules()
            .iter()
            .map(|rule| {
                let ports: Vec<_> = rule
                    .particles
                    .iter()
                    .map(|&id| {
                        let particle = &model.particles()[id.index()];
                        Port {
                            particle: id,
                            stub: incoming[id.index()].clone(),
                            spin: particle.spin,
                            color: particle.color,
                        }
                    })
                    .collect();
                let mut signature: Vec<_> = ports.iter().map(|p| p.stub.clone()).collect();
                signature.sort();
                let conjugate = ports
                    .iter()
                    .map(|port| {
                        cp_particles[port.particle.index()].map(|id| incoming[id.index()].clone())
                    })
                    .collect::<Option<Vec<_>>>()
                    .map(|mut signature| {
                        signature.sort();
                        signature
                    });
                let mut contact = Vec::new();
                // A file of version 1 does not state the order of the legs, and its rules
                // continue the lines through them.
                if model.schema_version() > 1 {
                    contact = (rule.reference_order(model)).expect("validated particles");
                    let flows = contact.iter().map(|&slot| ports[slot].stub.flow);
                    if flows.eq([Some(Flow::Source), Some(Flow::Sink)]) {
                        contact.clear();
                    }
                }
                RulePorts {
                    ports,
                    signature,
                    conjugate,
                    cp_candidates: OnceLock::new(),
                    slots: RwLock::default(),
                    contact,
                }
            })
            .collect();
        Self {
            incoming,
            cp_particles,
            rules,
        }
    }

    pub(super) fn cp_particle(&self, id: ParticleId) -> Result<ParticleId, GenerationError> {
        self.cp_particles[id.index()]
            .ok_or(GenerationError::UndeclaredGhostCpPartner { particle: id })
    }

    /// The particle that a beam or a cut has in the mirror image of a graph in place of `id`: the
    /// image has the CP partner of the field of the line, and the exchange of the two sides then
    /// conjugates it. So it is `id` itself for every particle but a ghost, whose ghost number CP
    /// keeps. `None` for a ghost without a CP partner.
    pub(super) fn mirror_particle(&self, id: ParticleId, model: &Model) -> Option<ParticleId> {
        let field = self.incoming[id.index()].field;
        let image = self.cp_particles[field.index()]?;
        Some(if field == id {
            model.particles()[image.index()].antiparticle
        } else {
            image
        })
    }

    pub(super) fn rule(&self, id: VertexRuleId) -> &RulePorts {
        &self.rules[id.index()]
    }

    /// Refuse several vertices with an odd number of anticommuting legs among `rules`, the rules
    /// of all vertices of a graph. The exchange of two such vertices changes the sign.
    pub(super) fn check_odd_contacts(
        &self,
        rules: impl Iterator<Item = VertexRuleId>,
        model: &Model,
    ) -> Result<(), GenerationError> {
        let mut odd = rules.filter(|&rule| self.rule(rule).contact.len() % 2 == 1);
        let (Some(first), Some(second)) = (odd.next(), odd.next()) else {
            return Ok(());
        };
        let rules = ([first, second].into_iter().chain(odd))
            .map(|rule| Ok(model.vertex_rule_by_id(rule)?.name.clone()))
            .collect::<Result<_, GenerationError>>()?;
        Err(GenerationError::SeveralOddVertices { rules })
    }

    pub(super) fn read(
        &self,
        graph: &GeneratedGraph,
        vertex: usize,
        model: &Model,
        star: &mut InteractionStar,
    ) -> Result<(), GenerationError> {
        star.legs.clear();
        star.stubs.clear();
        for (edge_id, flow) in graph.incident(vertex) {
            let edge = graph.edge(edge_id);
            let particle = model.particle_by_id(edge.particle)?;
            let entering = if flow == Flow::Sink || !edge.directed {
                edge.particle
            } else {
                particle.antiparticle
            };
            star.stubs.push(self.incoming[entering.index()].clone());
            star.legs.push(NumeratorHalfEdge {
                edge: edge_id,
                flow,
                hedge: 2 * edge_id + usize::from(flow == Flow::Sink),
                spin: 0,
                color: 1,
            });
        }
        Ok(())
    }

    pub(super) fn repair_rule(
        &self,
        rule_id: VertexRuleId,
        vertex: usize,
        star: &InteractionStar,
        model: &Model,
    ) -> Result<VertexRuleId, GenerationError> {
        let rule = model.vertex_rule_by_id(rule_id)?;
        let ports = self.rule(rule_id);
        if star.stubs.len() == ports.ports.len() && ports.with_slots(&star.stubs, |_| ()).is_ok() {
            return Ok(rule_id);
        }
        let mut actual = star.stubs.clone();
        actual.sort();
        let candidates = if Some(&actual) == ports.conjugate.as_ref() {
            ports
                .cp_candidates
                .get_or_init(|| {
                    let orders = rule.coupling_orders(model);
                    model
                        .vertex_rules()
                        .iter()
                        .enumerate()
                        .filter_map(|(i, candidate)| {
                            (Some(&self.rules[i].signature) == ports.conjugate.as_ref()
                                && candidate.coupling_orders(model) == orders)
                                .then_some(VertexRuleId::from_index(i))
                        })
                        .collect()
                })
                .as_slice()
        } else {
            &[]
        };
        match candidates {
            [candidate] => Ok(*candidate),
            _ => Err(GenerationError::InvalidCpInteractionRule {
                vertex,
                interaction: rule.name.clone(),
                candidates: candidates
                    .iter()
                    .map(|id| model.vertex_rules()[id.index()].name.clone())
                    .collect(),
            }),
        }
    }
}

impl RulePorts {
    /// Borrow a successful port permutation on a hit; allocate its key only on a
    /// miss. Failed matches retain no cached owner-dependent diagnostic.
    fn with_slots<R>(
        &self,
        stubs: &[ParticleStub],
        apply: impl FnOnce(&[usize]) -> R,
    ) -> Result<R, usize> {
        if let Some(slots) = self.slots.read().unwrap().get(stubs) {
            return Ok(apply(slots));
        }
        let mut slots = Vec::with_capacity(self.ports.len());
        for (slot, port) in self.ports.iter().enumerate() {
            let position = stubs
                .iter()
                .enumerate()
                .position(|(position, stub)| *stub == port.stub && !slots.contains(&position))
                .ok_or(slot)?;
            slots.push(position);
        }
        let result = apply(&slots);
        self.slots
            .write()
            .unwrap()
            .insert(stubs.to_vec(), slots.into_boxed_slice());
        Ok(result)
    }

    pub(super) fn bind(
        &self,
        star: &InteractionStar,
        vertex: usize,
        rule: &VertexRule,
        model: &Model,
        mut apply: impl FnMut(usize, NumeratorHalfEdge),
    ) -> Result<(), GenerationError> {
        self.with_slots(&star.stubs, |slots| {
            for (slot, &position) in slots.iter().enumerate() {
                let mut leg = star.legs[position];
                leg.spin = self.ports[slot].spin;
                leg.color = self.ports[slot].color;
                apply(slot, leg);
            }
        })
        .map_err(|slot| GenerationError::MissingInteractionLeg {
            vertex,
            interaction: rule.name.clone(),
            leg: slot + 1,
            particle: model.particles()[self.ports[slot].particle.index()]
                .name
                .clone(),
        })
    }

    /// The anticommuting legs of a contact in reference order, by whether each is a conjugate
    /// field. Empty for any other rule.
    pub(super) fn contact(&self) -> impl ExactSizeIterator<Item = bool> {
        (self.contact.iter()).map(|&slot| self.ports[slot].stub.flow == Some(Flow::Source))
    }

    /// The place of the leg with this stub among the legs of [`Self::contact`], which are all
    /// different in a graph that has a sign.
    pub(super) fn contact_leg(&self, stub: &ParticleStub) -> Option<usize> {
        (self.contact.iter()).position(|&slot| self.ports[slot].stub == *stub)
    }

    pub(super) fn spin_color(&self, slot: usize) -> (i64, i64) {
        (self.ports[slot].spin, self.ports[slot].color)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::generation::graph::{Endpoint, ExternalNode, GeneratedEdge};
    use feynkit_graph::ExternalState;
    use serde_json::json;

    #[test]
    fn star_plan_rebinds_global_ids_and_distinguishes_self_loop_ports() {
        let model = Model::phi3();
        let rule = VertexRuleId::from_index(0);
        let particle = model.vertex_rules()[0].particles[0];
        let plans = InteractionStars::new(&model);
        let external = |index| {
            Endpoint::External(ExternalNode {
                index,
                state: ExternalState::Incoming,
                particle,
            })
        };
        let edge = |source, sink| GeneratedEdge {
            source,
            sink,
            particle,
            directed: false,
        };
        let first = GeneratedGraph::new(
            [rule],
            [
                edge(external(0), Endpoint::Vertex(0)),
                edge(Endpoint::Vertex(0), Endpoint::Vertex(0)),
            ],
        );
        let second = GeneratedGraph::new(
            [rule, rule],
            [
                edge(external(0), Endpoint::Vertex(0)),
                edge(Endpoint::Vertex(1), Endpoint::Vertex(1)),
                edge(external(1), Endpoint::Vertex(1)),
            ],
        );
        let mut star = InteractionStar::default();
        let mut bound = Vec::new();
        for (graph, vertex) in [(&first, 0), (&second, 1)] {
            plans.read(graph, vertex, &model, &mut star).unwrap();
            let mut legs = Vec::new();
            plans
                .rule(rule)
                .bind(&star, vertex, &model.vertex_rules()[0], &model, |_, leg| {
                    legs.push((leg.edge, leg.hedge, leg.flow, leg.spin, leg.color))
                })
                .unwrap();
            bound.push(legs);
        }
        assert_eq!(plans.rule(rule).slots.read().unwrap().len(), 1);
        assert_eq!(
            bound[0],
            [
                (0, 1, Flow::Sink, 1, 1),
                (1, 2, Flow::Source, 1, 1),
                (1, 3, Flow::Sink, 1, 1)
            ]
        );
        assert_eq!(
            bound[1],
            [
                (1, 2, Flow::Source, 1, 1),
                (1, 3, Flow::Sink, 1, 1),
                (2, 5, Flow::Sink, 1, 1)
            ]
        );
    }

    #[test]
    fn star_plan_orders_charged_ports_and_caches_only_successes() {
        let model = Model::qed();
        let rule_id = model.vertex_rule_id("V_98").unwrap();
        let rule = model.vertex_rule_by_id(rule_id).unwrap();
        let plans = InteractionStars::new(&model);
        let edges = [2, 0, 1].into_iter().enumerate().map(|(edge, slot)| {
            let particle = rule.particles[slot];
            GeneratedEdge {
                source: Endpoint::External(ExternalNode {
                    index: edge,
                    state: ExternalState::Incoming,
                    particle,
                }),
                sink: Endpoint::Vertex(0),
                particle,
                directed: model.particle_by_id(particle).unwrap().antiparticle != particle,
            }
        });
        let graph = GeneratedGraph::new([rule_id], edges);
        let mut star = InteractionStar::default();
        plans.read(&graph, 0, &model, &mut star).unwrap();
        assert_eq!(
            plans.repair_rule(rule_id, 0, &star, &model).unwrap(),
            rule_id
        );
        let mut legs = Vec::new();
        plans
            .rule(rule_id)
            .bind(&star, 7, rule, &model, |_, leg| legs.push(leg))
            .unwrap();
        assert_eq!(
            legs.iter().map(|leg| leg.edge).collect::<Vec<_>>(),
            [1, 2, 0]
        );
        for (leg, &particle) in legs.iter().zip(&rule.particles) {
            let particle = model.particle_by_id(particle).unwrap();
            assert_eq!((leg.spin, leg.color), (particle.spin, particle.color));
        }
        assert_eq!(plans.rule(rule_id).slots.read().unwrap().len(), 1);
        star.stubs.clear();
        for vertex in [7, 19] {
            assert!(
                matches!(plans.rule(rule_id).bind(&star, vertex, rule, &model, |_, _| {}),
                Err(GenerationError::MissingInteractionLeg { vertex: actual, leg: 1, .. }) if actual == vertex)
            );
        }
        assert_eq!(plans.rule(rule_id).slots.read().unwrap().len(), 1);
    }

    #[test]
    fn star_cp_candidates_preserve_coupling_uniqueness_and_error_owner() {
        let model = Model::standard_model();
        let rule = model.vertex_rule_id("V_82").unwrap();
        let conjugate = model.vertex_rule_id("V_117").unwrap();
        let plans = InteractionStars::new(&model);
        let star = InteractionStar {
            stubs: plans.rule(rule).conjugate.clone().unwrap(),
            ..Default::default()
        };
        assert_eq!(
            plans.repair_rule(rule, 3, &star, &model).unwrap(),
            conjugate
        );
        assert_eq!(
            plans.repair_rule(rule, 4, &star, &model).unwrap(),
            conjugate
        );

        let mut definition: serde_json::Value =
            serde_json::from_str(&model.to_json().unwrap()).unwrap();
        let rules = definition["vertex_rules"].as_array_mut().unwrap();
        let mut duplicate = rules
            .iter()
            .find(|rule| rule["name"] == "V_117")
            .unwrap()
            .clone();
        duplicate["name"] = json!("V_117_duplicate");
        rules.push(duplicate);
        let ambiguous = Model::from_json(&definition.to_string()).unwrap();
        let rule = ambiguous.vertex_rule_id("V_82").unwrap();
        let plans = InteractionStars::new(&ambiguous);
        for vertex in [3, 4] {
            assert!(matches!(plans.repair_rule(rule, vertex, &star, &ambiguous),
                Err(GenerationError::InvalidCpInteractionRule { vertex: actual, candidates, .. })
                if actual == vertex && candidates == ["V_117", "V_117_duplicate"]));
        }
    }
    #[test]
    fn cp_preserves_ghost_number_and_is_an_involution() {
        let model = Model::standard_model();
        let plans = InteractionStars::new(&model);
        for (index, particle) in model.particles().iter().enumerate() {
            let id = ParticleId::from_index(index);
            let cp = plans.cp_particle(id).unwrap();
            assert_eq!(plans.cp_particle(cp).unwrap(), id, "{}", particle.name);
            let partner = model.particle_by_id(cp).unwrap();
            assert_eq!(partner.ghost_number, particle.ghost_number);
            assert_eq!(partner.charge, -particle.charge.clone());
            assert_eq!(
                plans.cp_particle(particle.antiparticle).unwrap(),
                partner.antiparticle
            );
            if !particle.is_ghost() {
                assert_eq!(cp, particle.antiparticle);
            }
        }
        for (source, target) in [
            ("ghWm", "ghWp"),
            ("ghWm~", "ghWp~"),
            ("ghA", "ghA"),
            ("ghZ", "ghZ"),
            ("ghG", "ghG"),
        ] {
            assert_eq!(
                plans
                    .cp_particle(model.particle_id(source).unwrap())
                    .unwrap(),
                model.particle_id(target).unwrap()
            );
        }
        let rule = model.vertex_rule_id("V_12").unwrap();
        let star = InteractionStar {
            stubs: plans.rule(rule).conjugate.clone().unwrap(),
            ..Default::default()
        };
        assert_eq!(
            plans.repair_rule(rule, 0, &star, &model).unwrap(),
            model.vertex_rule_id("V_13").unwrap()
        );
        let mut undeclared = model;
        undeclared.covariant_cut_multiplets_mut().clear();
        let plans = InteractionStars::new(&undeclared);
        let charged = undeclared.particle_id("ghWm").unwrap();
        assert!(
            matches!(plans.cp_particle(charged), Err(GenerationError::UndeclaredGhostCpPartner { particle }) if particle == charged)
        );
    }
}
