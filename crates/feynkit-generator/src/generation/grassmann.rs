//! The global Grassmann (Wick) sign of a diagram and the choice between it and
//! the chain factors.
//!
//! The convention is the report's `eq:m-Gamma`: `Γ_{Φ_1…Φ_n}` is the
//! coefficient of `θ_1 … θ_n`, left derivatives in the order written. For one
//! diagram, let `S` be the concatenation over its interaction vertices of the
//! Grassmann-odd fields of each vertex, in the order in which they stand in
//! the action monomial of its rule (`VertexRule::odd_leg_order`). Every odd
//! internal line is the contraction `⟨φ φ̄⟩`: the field at the end the
//! particle (positive PDG code) flows into, then the conjugate field at the
//! end it flows out of. Every external odd leg `k` replaces its vertex field
//! by `θ_k`. The sign is the parity of the permutation that takes `S` to the
//! contraction pairs followed by the `θ_k` in the requested leg order.
//!
//! Closed odd loops receive their `-1` from the pairs. Vertices with an even
//! number of odd fields commute, so with at most one odd vertex the result
//! does not depend on the order of the vertices. With two or more odd
//! vertices it does (and two equal odd vertices exchanged by an automorphism
//! make the diagram vanish), so such diagrams are rejected.
//!
//! The sign uses the slot assignment of the numerator
//! (`Generator::interaction_half_edges`). A relabelling of equal odd slots
//! at a vertex permutes its block of `S` and changes the sign by the parity
//! of that permutation, exactly as a graded-symmetric vertex rule changes the
//! numerator, so their product does not depend on the choice and graph
//! automorphisms that keep the vertex order act trivially on it.
//!
//! The chain factors know no monomial: they are the signs of vertices read in
//! the order that a rule without a declaration has
//! (`VertexRule::undeclared_odd_leg_order`), the antiparticle first. A rule
//! that declares the other order has the opposite coefficient, so each such
//! vertex multiplies the chain sign by `-1`, in amplitudes and in sewn
//! forward graphs alike.

use std::collections::HashMap;

use feynkit_graph::ExternalState;
use feynkit_model::Particle;
use linnet::half_edge::involution::Flow;
use symbolica::graph::Graph;

use super::{
    ColoredNode, DiagramSign, EdgeColor, FermionSigns, GenerationError, Generator, ResolvedProcess,
    permutation_is_odd,
};
use crate::{GenerationOptions, GenerationType, GrassmannSignMode};

/// One Grassmann-odd field of a vertex monomial.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum OddField {
    /// The source `θ_k` of external leg `k`.
    Leg(usize),
    /// The end of an internal line at its source or sink vertex.
    End { edge: usize, flow: Flow },
}

/// Process-level inputs of the sign choice, fixed for one generation call.
pub(super) struct GrassmannContext {
    /// External leg indices in the order of the `θ_k`.
    leg_order: Vec<usize>,
    /// Whether an odd external leg belongs to a within-state symmetry class,
    /// so its label (and the Wick sign) is arbitrary.
    odd_legs_symmetrized: bool,
}

impl ResolvedProcess {
    /// Validate the Grassmann options against the process.
    pub(super) fn grassmann_context(
        &self,
        options: &GenerationOptions,
    ) -> Result<GrassmannContext, GenerationError> {
        let legs = self.incoming.len()
            + match self.generation_type {
                GenerationType::Amplitude => self.outgoing[0].len(),
                GenerationType::CrossSection => self.incoming.len(),
            };
        if self.generation_type == GenerationType::CrossSection
            && (options.grassmann_sign_mode() == GrassmannSignMode::Wick
                || options.grassmann_legs().is_some())
        {
            return Err(GenerationError::UnsupportedWickSign {
                reason: "cross sections keep the chain signs of their sewn fermion lines",
            });
        }
        let leg_order = match options.grassmann_legs() {
            Some(order) => {
                let mut sorted = order.to_vec();
                sorted.sort_unstable();
                if sorted != (0..legs).collect::<Vec<_>>() {
                    return Err(GenerationError::InvalidGrassmannLegOrder {
                        order: order.to_vec(),
                        legs,
                    });
                }
                order.to_vec()
            }
            None => (0..legs).collect(),
        };
        let symmetrized = |state: ExternalState, particle: &Particle| {
            self.generation_type == GenerationType::Amplitude
                && match state {
                    ExternalState::Incoming => self.symmetrize_initial,
                    ExternalState::Outgoing => self.symmetrize_final,
                }
                && (!particle.is_fermion() || self.symmetrize_external_fermions)
                && particle.is_grassmann_odd()
        };
        let odd_legs_symmetrized = self
            .incoming
            .iter()
            .any(|particle| symmetrized(ExternalState::Incoming, particle))
            || self.generation_type == GenerationType::Amplitude
                && self.outgoing[0]
                    .iter()
                    .any(|particle| symmetrized(ExternalState::Outgoing, particle));
        Ok(GrassmannContext {
            leg_order,
            odd_legs_symmetrized,
        })
    }
}

impl Generator {
    /// Whether the declared orders of the odd legs change the chain sign of
    /// `graph`: an odd number of vertices declare an odd permutation of the
    /// order in which the chain factors read them. Defined for every graph
    /// whose chain sign is, but for a declared order of two self-conjugate
    /// legs: the direction of the line does not follow from the legs, so
    /// nothing says which order the chain factors read.
    pub(super) fn declared_orders_negative(
        &self,
        graph: &Graph<ColoredNode, EdgeColor>,
    ) -> Result<bool, GenerationError> {
        let mut negative = false;
        for node in graph.nodes() {
            let ColoredNode::Interaction(rule) = &node.data else {
                continue;
            };
            let rule = self.model.vertex_rule_by_id(*rule)?;
            let Some(declared) = &rule.grassmann_order else {
                continue;
            };
            if let [first, second] = declared[..]
                && [first, second]
                    .iter()
                    .all(|leg| self.model.particle_is_self_conjugate(rule.particles[*leg]))
            {
                return Err(GenerationError::SelfConjugateDeclaredOrder {
                    rule: rule.name.clone(),
                });
            }
            negative ^= permutation_is_odd(declared)
                != permutation_is_odd(&rule.undeclared_odd_leg_order(&self.model));
        }
        Ok(negative)
    }

    /// Choose the Grassmann bookkeeping of one diagram (see
    /// [`GrassmannSignMode`]). `chain` is the chain sign of the graph or why
    /// it is undefined.
    pub(super) fn diagram_sign(
        &self,
        graph: &Graph<ColoredNode, EdgeColor>,
        chain: Result<FermionSigns, GenerationError>,
        generation_type: GenerationType,
        options: &GenerationOptions,
        context: &GrassmannContext,
    ) -> Result<DiagramSign, GenerationError> {
        if generation_type == GenerationType::CrossSection {
            return Ok(DiagramSign::Chain(chain?));
        }
        let wick = || -> Result<DiagramSign, GenerationError> {
            if context.odd_legs_symmetrized {
                return Err(GenerationError::UnsupportedWickSign {
                    reason: "Grassmann-odd external legs are symmetrized, so their order is arbitrary",
                });
            }
            Ok(DiagramSign::Wick {
                negative: self.wick_sign_negative(graph, &context.leg_order)?,
            })
        };
        match options.grassmann_sign_mode() {
            GrassmannSignMode::Chain => Ok(DiagramSign::Chain(chain?)),
            GrassmannSignMode::Wick => wick(),
            GrassmannSignMode::Auto => {
                let Ok(chain) = chain else {
                    return wick();
                };
                if !chain.include_external_ordering || context.odd_legs_symmetrized {
                    // Symmetrized odd legs have no definite order; keep the
                    // established bookkeeping.
                    return Ok(DiagramSign::Chain(chain));
                }
                if options.grassmann_legs().is_some() {
                    return wick();
                }
                match self.wick_sign_negative(graph, &context.leg_order) {
                    Ok(negative) if negative != chain.amplitude_negative() => {
                        Ok(DiagramSign::Wick { negative })
                    }
                    // Equal signs keep the version-1 output; a Wick sign that
                    // is undefined here (a Majorana line, several odd
                    // insertions) leaves the defined chain sign in place.
                    Ok(_) | Err(_) => Ok(DiagramSign::Chain(chain)),
                }
            }
        }
    }

    /// Whether the global Wick sign of `graph` is negative, for the external
    /// legs in `leg_order` (see the module documentation).
    pub(super) fn wick_sign_negative(
        &self,
        graph: &Graph<ColoredNode, EdgeColor>,
        leg_order: &[usize],
    ) -> Result<bool, GenerationError> {
        let external_leg = |node: usize| match &graph.nodes()[node].data {
            ColoredNode::External(external) => Some(external.index),
            ColoredNode::Interaction(_) => None,
        };
        let mut monomial = Vec::new();
        let mut odd_vertices = Vec::new();
        for (vertex, node) in graph.nodes().iter().enumerate() {
            let ColoredNode::Interaction(rule_id) = &node.data else {
                continue;
            };
            let rule = self.model.vertex_rule_by_id(*rule_id)?;
            let legs = self.interaction_half_edges(graph, vertex, rule)?;
            let order = rule.odd_leg_order(&self.model);
            if order.len() % 2 == 1 {
                odd_vertices.push(vertex);
            }
            for slot in order {
                let leg = legs[slot];
                let (source, target) = graph.edges()[leg.edge].vertices;
                let other = if leg.flow == Flow::Source {
                    target
                } else {
                    source
                };
                monomial.push(match external_leg(other) {
                    Some(index) => OddField::Leg(index),
                    None => OddField::End {
                        edge: leg.edge,
                        flow: leg.flow,
                    },
                });
            }
        }
        if odd_vertices.len() > 1 {
            return Err(GenerationError::GrassmannOddInsertions {
                vertices: odd_vertices,
            });
        }
        let mut contraction = Vec::with_capacity(monomial.len());
        for (edge_id, edge) in graph.edges().iter().enumerate() {
            let particle = self.model.particle_by_id(edge.data.particle)?;
            if !particle.is_grassmann_odd() {
                continue;
            }
            // The field end is where the particle (positive PDG code) flows in.
            let (field, conjugate) = if particle.is_antiparticle() {
                (Flow::Source, Flow::Sink)
            } else {
                (Flow::Sink, Flow::Source)
            };
            let (source, target) = edge.vertices;
            match (external_leg(source), external_leg(target)) {
                (None, None) => {
                    if particle.antiparticle == edge.data.particle {
                        return Err(GenerationError::SelfConjugateGrassmannLine {
                            particle: particle.name.clone(),
                        });
                    }
                    contraction.push(OddField::End {
                        edge: edge_id,
                        flow: field,
                    });
                    contraction.push(OddField::End {
                        edge: edge_id,
                        flow: conjugate,
                    });
                }
                // An odd line joining two external legs has no vertex; it
                // enters the monomial as its contraction pair of sources.
                (Some(source_leg), Some(target_leg)) => {
                    let leg = |flow| {
                        OddField::Leg(if flow == Flow::Source {
                            source_leg
                        } else {
                            target_leg
                        })
                    };
                    monomial.push(leg(field));
                    monomial.push(leg(conjugate));
                }
                _ => {}
            }
        }
        let present = monomial
            .iter()
            .filter_map(|field| match field {
                OddField::Leg(index) => Some(*index),
                OddField::End { .. } => None,
            })
            .collect::<Vec<_>>();
        contraction.extend(
            leg_order
                .iter()
                .filter(|index| present.contains(index))
                .map(|index| OddField::Leg(*index)),
        );
        let position = contraction
            .iter()
            .enumerate()
            .map(|(position, field)| (*field, position))
            .collect::<HashMap<_, _>>();
        if position.len() != contraction.len() || contraction.len() != monomial.len() {
            return Err(GenerationError::InconsistentWickContraction);
        }
        let permutation = monomial
            .iter()
            .map(|field| {
                position
                    .get(field)
                    .copied()
                    .ok_or(GenerationError::InconsistentWickContraction)
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(permutation_is_odd(&permutation))
    }
}

#[cfg(test)]
mod tests {
    use feynkit_graph::ExternalState;
    use feynkit_model::Model;
    use symbolica::graph::Graph;

    use super::super::{ColoredNode, EdgeColor, ExternalNode, GenerationError, Generator};

    fn standard_model() -> Model {
        Model::from_json(include_str!(
            "../../../feynkit-model/tests/fixtures/sm.json"
        ))
        .unwrap()
    }

    fn native_model() -> Model {
        Model::from_json(include_str!("../../tests/fixtures/bmhv_native_v2.json")).unwrap()
    }

    fn edge(model: &Model, name: &str) -> EdgeColor {
        EdgeColor {
            particle: model.particle_id(name).unwrap(),
            direction: None,
        }
    }

    fn external(model: &Model, index: usize, state: ExternalState, name: &str) -> ColoredNode {
        ColoredNode::External(ExternalNode {
            index,
            state,
            particle: model.particle_id(name).unwrap(),
        })
    }

    /// A closed loop of ghost propagators carries -1 whatever its length.
    #[test]
    fn closed_ghost_loops_are_negative() {
        let generator = Generator::new(standard_model());
        let model = &generator.model;
        let rule = model
            .vertex_rules()
            .iter()
            .position(|rule| {
                rule.particles
                    .iter()
                    .map(|id| model.particle_by_id(*id).unwrap().name.as_str())
                    .eq(["ghG", "ghG~", "g"])
            })
            .unwrap();
        let rule = model.vertex_rule_id_at(rule).unwrap();
        for length in 1..=4 {
            let mut graph = Graph::new();
            let vertices = (0..length)
                .map(|_| graph.add_node(ColoredNode::Interaction(rule)))
                .collect::<Vec<_>>();
            for (index, vertex) in vertices.iter().enumerate() {
                let next = vertices[(index + 1) % length];
                graph
                    .add_edge(*vertex, next, true, edge(model, "ghG"))
                    .unwrap();
                let leg = graph.add_node(external(model, index, ExternalState::Incoming, "g"));
                graph
                    .add_edge(leg, *vertex, false, edge(model, "g"))
                    .unwrap();
            }
            assert!(
                generator
                    .wick_sign_negative(&graph, &(0..length).collect::<Vec<_>>())
                    .unwrap(),
                "ghost loop of length {length}"
            );
        }
    }

    /// <omega_G G> through a quark loop with the Delta insertion: -1 (the
    /// closed odd loop) for either order of the two vertices.
    #[test]
    fn one_odd_insertion_does_not_depend_on_the_vertex_order() {
        let generator = Generator::new(native_model());
        let model = &generator.model;
        let delta = ColoredNode::Interaction(model.vertex_rule_id("V_DELTA_ghGQ1Q1").unwrap());
        let gluon = ColoredNode::Interaction(model.vertex_rule_id("V_Q1Q1G").unwrap());
        for delta_first in [true, false] {
            let mut graph = Graph::new();
            let omega = graph.add_node(external(model, 0, ExternalState::Incoming, "ghG"));
            let outgoing = graph.add_node(external(model, 1, ExternalState::Outgoing, "G"));
            let (first, second) = if delta_first {
                (delta.clone(), gluon.clone())
            } else {
                (gluon.clone(), delta.clone())
            };
            let first = graph.add_node(first);
            let second = graph.add_node(second);
            let (delta_vertex, gluon_vertex) = if delta_first {
                (first, second)
            } else {
                (second, first)
            };
            graph
                .add_edge(omega, delta_vertex, true, edge(model, "ghG"))
                .unwrap();
            graph
                .add_edge(gluon_vertex, outgoing, false, edge(model, "G"))
                .unwrap();
            graph
                .add_edge(delta_vertex, gluon_vertex, true, edge(model, "Q1"))
                .unwrap();
            graph
                .add_edge(gluon_vertex, delta_vertex, true, edge(model, "Q1"))
                .unwrap();
            assert!(generator.wick_sign_negative(&graph, &[0, 1]).unwrap());
        }
    }

    /// Exchanging two equal odd legs of one vertex (<zeta omega omega>)
    /// reverses the sign: relabelling equal odd slots is graded.
    #[test]
    fn equal_odd_legs_are_antisymmetric() {
        let generator = Generator::new(native_model());
        let model = &generator.model;
        let mut graph = Graph::new();
        let vertex = graph.add_node(ColoredNode::Interaction(
            model.vertex_rule_id("V_zetaGghGghG").unwrap(),
        ));
        for (index, name) in ["zetaG", "ghG", "ghG"].into_iter().enumerate() {
            let leg = graph.add_node(external(model, index, ExternalState::Incoming, name));
            graph
                .add_edge(leg, vertex, name == "ghG", edge(model, name))
                .unwrap();
        }
        assert_ne!(
            generator.wick_sign_negative(&graph, &[0, 1, 2]).unwrap(),
            generator.wick_sign_negative(&graph, &[0, 2, 1]).unwrap()
        );
    }

    /// The two orders of the external legs of <rho omega> differ by -1, and
    /// two Delta insertions are rejected.
    #[test]
    fn leg_order_and_odd_insertions() {
        let generator = Generator::new(native_model());
        let model = &generator.model;
        let mut graph = Graph::new();
        let rho = graph.add_node(external(model, 0, ExternalState::Incoming, "rhoG"));
        let omega = graph.add_node(external(model, 1, ExternalState::Incoming, "ghG"));
        let vertex = graph.add_node(ColoredNode::Interaction(
            model.vertex_rule_id("V_rhoGghG").unwrap(),
        ));
        graph
            .add_edge(rho, vertex, false, edge(model, "rhoG"))
            .unwrap();
        graph
            .add_edge(omega, vertex, true, edge(model, "ghG"))
            .unwrap();
        assert!(!generator.wick_sign_negative(&graph, &[0, 1]).unwrap());
        assert!(generator.wick_sign_negative(&graph, &[1, 0]).unwrap());

        let delta = model.vertex_rule_id("V_DELTA_ghGQ1Q1").unwrap();
        let mut graph = Graph::new();
        let first = graph.add_node(ColoredNode::Interaction(delta));
        let second = graph.add_node(ColoredNode::Interaction(delta));
        graph
            .add_edge(first, second, true, edge(model, "Q1"))
            .unwrap();
        graph
            .add_edge(second, first, true, edge(model, "Q1"))
            .unwrap();
        for (index, vertex) in [first, second].into_iter().enumerate() {
            let leg = graph.add_node(external(model, index, ExternalState::Incoming, "ghG"));
            graph
                .add_edge(leg, vertex, true, edge(model, "ghG"))
                .unwrap();
        }
        assert!(matches!(
            generator.wick_sign_negative(&graph, &[0, 1]),
            Err(GenerationError::GrassmannOddInsertions { vertices }) if vertices == [first, second]
        ));
    }
}
