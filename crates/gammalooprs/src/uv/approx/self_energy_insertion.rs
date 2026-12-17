//! Certificates of two-loop parents over a completed one-loop on-shell quark
//! self-energy whose parent soft jet of the child's on-shell remainder
//! integrates to zero.
//!
//! A positive-degree `MUV` parent over a completed `OS` child `X = U_1 + W`
//! acts as `U[XY] + S[WY] - U S[WY]`. The local soft rearrangement `S[WY]` of
//! the on-shell remainder `W` stays in the integrand and must integrate to
//! zero, so that the analytic input is the vacuum `U[(X - W) Y]` alone. Two
//! insertions are certified:
//!
//! - The degree-two equal-mass quark bubble with two external gluons, whose
//!   integrated soft jet vanishes by the dimensional Ward identity of the mass
//!   insertion ([`Graph::has_qcd_self_energy_insertion_ward_identity`]).
//! - The degree-one closed quark triangle with three spin-1 currents, whose
//!   integrated soft jet `S_0` vanishes by Dirac parity in every dimension
//!   ([`Graph::has_vector_triangle_self_energy_insertion_parity_identity`]).

use idenso::dirac::AGS;
use idenso::tensor::SymbolicTensor;
use linnet::half_edge::involution::{Flow, Hedge, HedgePair};
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph, SubSetLike, SubSetOps};
use spenso::shadowing::TensorCollectFilter;
use spenso::structure::IndexedStructure;
use symbolica::atom::{Atom, AtomCore};
use symbolica::{function, symbol};

use crate::debug_tags;
use crate::graph::parse::NumeratorInterface;
use crate::graph::{Edge, Graph, Vertex};
use crate::model::Model;
use crate::numerator::aind::Aind;
use crate::numerator::ufo::UFO;
use crate::utils::{GS, W_};
use crate::uv::UltravioletGraph;
use crate::uv::approx::integrated::simplify;
use crate::uv::lorentz::LorentzCtx;
use crate::uv::uv_graph::UVE;

/// The quark line of a canonical one-loop QCD quark self-energy: its massive
/// flavour and mass, shared by every quark propagator of the certified parent.
struct QcdQuarkLine {
    mass: Atom,
    flavour: i64,
}

impl QcdQuarkLine {
    fn carries(&self, model: &Model, edge: &Edge) -> bool {
        edge.mass_atom(model) == self.mass
            && model
                .particle_by_id(edge.particle.particle())
                .is_ok_and(|particle| {
                    particle.is_spinor()
                        && particle.color.abs() == 3
                        && particle.pdg_code.abs() == self.flavour
                })
    }
}

fn is_gluon(model: &Model, edge: &Edge) -> bool {
    edge.mass_atom(model).is_zero()
        && model
            .particle_by_id(edge.particle.particle())
            .is_ok_and(|particle| {
                particle.pdg_code == 21 && particle.is_vector() && particle.color == 8
            })
}

/// Whether `expression` is odd under `gamma^mu -> -gamma^mu`, the
/// automorphism of the Clifford algebra that fixes `gamma5` and the chiral
/// projectors: each term carries an odd number of gamma matrices. A momentum,
/// a slashed momentum or `sigma^{mu nu}` is refused outright.
fn is_momentum_independent_odd_dirac_bilinear(expression: &Atom) -> bool {
    let momentum_free = [
        UFO.momentum,
        UFO.pslash,
        UFO.sigma,
        AGS.sigma,
        GS.emr_mom,
        GS.emr_vec,
        GS.loop_mom,
        GS.external_mom,
    ]
    .into_iter()
    .all(|symbol| !expression.contains_symbol(symbol));
    if !momentum_free || expression.is_zero() {
        return false;
    }
    let flipped = [UFO.gamma, AGS.gamma]
        .into_iter()
        .fold(expression.clone(), |flipped, gamma| {
            flipped
                .replace(function!(gamma, W_.x___))
                .with(-function!(gamma, W_.x___))
        });
    (expression + flipped).expand().is_zero()
}

impl Graph {
    /// The canonical one-loop QCD quark self-energy `child` of the connected
    /// two-loop `parent`: two boundary quarks of one massive flavour and mass,
    /// one internal quark of that line and one gluon. Its rules are certified
    /// by the caller together with the parent's.
    fn canonical_qcd_self_energy_child(
        &self,
        model: &Model,
        parent: &SuBitGraph,
        child: &SuBitGraph,
    ) -> Option<QcdQuarkLine> {
        if parent == child
            || !parent.includes(child)
            || self.n_loops(parent) != 2
            || self.n_loops(child) != 1
            || self.underlying.connected_components(parent).len() != 1
            || self.underlying.connected_components(child).len() != 1
        {
            return None;
        }
        let child_crown = self.dummy_less_full_crown(child);
        let boundary = child_crown.included_iter().collect::<Vec<_>>();
        if boundary.len() != 2 || self.flow(boundary[0]) == self.flow(boundary[1]) {
            return None;
        }
        let reference = &self[self[&boundary[0]]];
        let quark = model.particle_by_id(reference.particle.particle()).ok()?;
        let line = QcdQuarkLine {
            mass: reference.mass_atom(model),
            flavour: quark.pdg_code.abs(),
        };
        if line.mass.is_zero()
            || !quark.is_spinor()
            || quark.color.abs() != 3
            || !(1..=6).contains(&line.flavour)
            || !boundary
                .iter()
                .all(|hedge| line.carries(model, &self[self[hedge]]))
        {
            return None;
        }
        let child_edges = self.iter_edges_of(child).collect::<Vec<_>>();
        let quarks = child_edges
            .iter()
            .filter(|(_, _, edge)| line.carries(model, edge.data))
            .count();
        let gluons = child_edges
            .iter()
            .filter(|(_, _, edge)| is_gluon(model, edge.data))
            .count();
        (child_edges.len() == 2 && quarks == 1 && gluons == 1).then_some(line)
    }

    /// Compare an actual source tensor with its expected rule in the source
    /// frame. Native and legacy forms can differ only by compact slashes or
    /// dummy labels; the shared typed algebra certifies that normal-form
    /// equivalence.
    fn certifies_source_tensor(
        &self,
        expected: Atom,
        actual: &SymbolicTensor<IndexedStructure>,
    ) -> bool {
        let certificate = (|| -> color_eyre::Result<bool> {
            let expected = NumeratorInterface::admit(expected.clone(), None)?.try_into_indexed()?;
            let difference = expected.try_sub(actual)?;
            Ok(simplify(&difference, &LorentzCtx::Conventional)?
                .coefficients_are_zero(TensorCollectFilter::<0>::Tensors)?
                .is_true())
        })();
        if !certificate.as_ref().is_ok_and(|value| *value) {
            debug_tags!(#uv, #integrated, #ward, #inspect;
                stage = "qcd_insertion_ward_tensor_certificate",
                graph = %self.name,
                result = ?certificate,
                file.expected = %expected.to_canonical_string(),
                file.actual = %actual.expression().to_canonical_string(),
                "Actual source tensor did not certify the minimal QCD rule"
            );
        }
        certificate.unwrap_or(false)
    }

    /// Whether `vertex` at `node` is the minimal QCD quark-gluon vertex
    /// `GC gamma^mu T^a` of `flavour`, with its actual tensor.
    fn certifies_minimal_qcd_vertex(
        &self,
        model: &Model,
        node: usize,
        hedges: impl Iterator<Item = Hedge>,
        vertex: &Vertex,
        flavour: i64,
    ) -> bool {
        let Some(rule) = vertex
            .vertex_rule
            .and_then(|id| model.vertex_rule_by_id(id).ok())
        else {
            return false;
        };
        if rule.particles.len() != 3 {
            return false;
        }
        let position = |pdg| {
            rule.particles
                .iter()
                .position(|id| {
                    model
                        .particle_by_id(*id)
                        .is_ok_and(|particle| particle.pdg_code == pdg)
                })
                .map(|index| index + 1)
        };
        let (Some(anti), Some(fermion), Some(gluon)) =
            (position(-flavour), position(flavour), position(21))
        else {
            return false;
        };
        let minimal_spin = function!(
            UFO.gamma,
            UFO.idx(gluon, 1),
            UFO.idx(anti, 1),
            UFO.idx(fermion, 1)
        );
        let minimal_color = function!(UFO.t, gluon, fermion, anti);
        if rule.lorentz_structures.len() != 1
            || !model
                .lorentz_structure_by_id(rule.lorentz_structures[0])
                .is_ok_and(|lorentz| lorentz.structure == minimal_spin)
            || rule.color_structures != [minimal_color.clone()]
            || rule.couplings.len() != 1
            || rule.couplings[0].len() != 1
        {
            return false;
        }
        let Some(coupling) = rule.couplings[0][0].and_then(|id| model.coupling_by_id(id).ok())
        else {
            return false;
        };
        let Ok(node_label) = u16::try_from(node) else {
            return false;
        };
        let mut hedges = hedges.collect::<Vec<_>>();
        hedges.sort_by_key(|hedge| self.underlying[*hedge].ufo_order.value);
        if hedges.len() != 3
            || hedges
                .iter()
                .enumerate()
                .any(|(slot, hedge)| usize::from(self.underlying[*hedge].ufo_order.value) != slot)
        {
            return false;
        }
        let spin_slots = hedges
            .iter()
            .map(|hedge| {
                &self.underlying[*hedge]
                    .num_indices
                    .spin_indices
                    .vertex_indices
            })
            .collect::<Vec<_>>();
        let color_slots = hedges
            .iter()
            .map(|hedge| {
                &self.underlying[*hedge]
                    .num_indices
                    .color_indices
                    .vertex_indices
            })
            .collect::<Vec<_>>();
        let momenta = hedges
            .iter()
            .map(|hedge| (self.flow(*hedge), self[hedge]))
            .collect::<Vec<_>>();
        let Ok(spin) = UFO.reindex_spin(&spin_slots, &momenta, minimal_spin, |index| {
            Aind::Vertex(node_label, index as u16)
        }) else {
            return false;
        };
        let Ok(color) = UFO.reindex_color(&color_slots, minimal_color, |index| {
            Aind::Vertex(node_label, index as u16)
        }) else {
            return false;
        };
        self.certifies_source_tensor(
            Atom::var(symbol!(&format!("UFO::{}", coupling.name))) * color * spin,
            &vertex.num.value,
        )
    }

    /// Whether every edge of `subgraph` is a canonical Feynman-gauge
    /// propagator of power one: `i (pslash + m)` on `line`, `-i g` for a
    /// gluon, with their actual tensors.
    fn certifies_canonical_propagators(
        &self,
        model: &Model,
        subgraph: &SuBitGraph,
        line: &QcdQuarkLine,
    ) -> bool {
        self.iter_edges_of(subgraph).all(|(pair, edge_id, edge)| {
            let HedgePair::Paired { source, sink } = pair else {
                return false;
            };
            if edge
                .data
                .extra_data
                .vakint_edge_power
                .is_some_and(|power| power != 1)
            {
                return false;
            }
            let first = UFO.idx(1, 1);
            let second = UFO.idx(2, 1);
            let propagator = if line.carries(model, edge.data) {
                let Ok(particle) = model.particle_by_id(edge.data.particle.particle()) else {
                    return false;
                };
                let (left, right, sign) = if particle.pdg_code > 0 {
                    (second, first, 1)
                } else {
                    (first, second, -1)
                };
                Atom::i()
                    * (Atom::num(sign) * function!(UFO.pslash, &left, &right)
                        + &line.mass * function!(UFO.identity, left, right))
            } else if is_gluon(model, edge.data) {
                -Atom::i() * function!(UFO.metric, first, second)
            } else {
                return false;
            };
            let spin_slots = [
                &self.underlying[source]
                    .num_indices
                    .spin_indices
                    .edge_indices,
                &self.underlying[sink].num_indices.spin_indices.edge_indices,
            ];
            UFO.reindex_spin(
                &spin_slots,
                &[(Flow::Source, edge_id), (Flow::Sink, edge_id)],
                propagator,
                |index| Aind::Edge(edge_id.0 as u16, index as u16),
            )
            .is_ok_and(|spin| {
                self.certifies_source_tensor(
                    spin * self.underlying[source].color_kronekers(&self.underlying[sink]),
                    &edge.data.num.value,
                )
            })
        })
    }

    /// Whether a positive-degree `MUV` parent of degree `parent_dod` over the
    /// completed `OS` child keeps the soft rearrangement `S[WY]` of the
    /// child's on-shell remainder local, because its integral vanishes: the
    /// Ward-certified degree-two gluon bubble or the parity-certified
    /// degree-one vector triangle.
    pub(crate) fn has_vanishing_on_shell_soft_rearrangement(
        &self,
        model: &Model,
        parent: &SuBitGraph,
        parent_dod: i32,
        child: &SuBitGraph,
    ) -> bool {
        match parent_dod {
            1 => {
                self.has_vector_triangle_self_energy_insertion_parity_identity(model, parent, child)
            }
            2 => self.has_qcd_self_energy_insertion_ward_identity(model, parent, child),
            _ => false,
        }
    }

    /// Certify the minimal-QCD two-loop insertion for which the parent soft
    /// jet integrates to zero: a quark self-energy in an equal-mass quark
    /// bubble with two external gluons. Scheme and completed-child ownership
    /// are checked by the caller; this certifies topology and actual rules.
    pub(crate) fn has_qcd_self_energy_insertion_ward_identity(
        &self,
        model: &Model,
        parent: &SuBitGraph,
        child: &SuBitGraph,
    ) -> bool {
        let Some(line) = self.canonical_qcd_self_energy_child(model, parent, child) else {
            return false;
        };
        let parent_crown = self.dummy_less_full_crown(parent);
        if parent_crown.included_iter().count() != 2
            || !parent_crown
                .included_iter()
                .all(|hedge| is_gluon(model, &self[self[&hedge]]))
        {
            return false;
        }
        let cograph = parent.subtract(child);
        let cograph_edges = self.iter_edges_of(&cograph).collect::<Vec<_>>();
        if cograph_edges.len() != 3
            || !cograph_edges
                .iter()
                .all(|(_, _, edge)| line.carries(model, edge.data))
        {
            return false;
        }
        self.iter_nodes_of(parent).all(|(node, hedges, vertex)| {
            self.certifies_minimal_qcd_vertex(model, node.0, hedges, vertex, line.flavour)
        }) && self.certifies_canonical_propagators(model, parent, &line)
    }

    /// Certify the two-loop closed quark triangle with three spin-1 currents
    /// over its one-loop QCD quark self-energy, for which the parent soft jet
    /// of the child's on-shell remainder integrates to zero in every
    /// dimension.
    ///
    /// The degree-one parent's soft operator `S_0` sets its external momenta
    /// to zero. The remainder `W(p)` of the child depends only on the loop
    /// momentum `p` through it, and each canonical propagator `pslash + m` has
    /// an even number of gamma matrices plus powers of `p`. Each current
    /// vertex `gamma^mu (c_V + c_A gamma5)` has an odd number of gamma
    /// matrices and no momentum. The trace of the closed loop is nonzero only
    /// for an even total, so `S_0[W Y]` is odd in `p` and its integral over
    /// `p` vanishes, without pairing it with the reversed loop. A scalar or
    /// pseudoscalar current, such as the Higgs coupling of `H g g`, is even:
    /// it has no such zero and is refused.
    ///
    /// Scheme and completed-child ownership are checked by the caller; this
    /// certifies topology and actual rules: the four quark propagators and
    /// the child are canonical QCD, and each current vertex is a
    /// momentum-independent odd Dirac bilinear of the line's flavour with one
    /// spin-1 boson, in its model rule and its actual tensor.
    pub(crate) fn has_vector_triangle_self_energy_insertion_parity_identity(
        &self,
        model: &Model,
        parent: &SuBitGraph,
        child: &SuBitGraph,
    ) -> bool {
        let Some(line) = self.canonical_qcd_self_energy_child(model, parent, child) else {
            return false;
        };
        let parent_crown = self.dummy_less_full_crown(parent);
        let is_current = |hedge: &Hedge| {
            model
                .particle_by_id(self[self[hedge]].particle.particle())
                .is_ok_and(|particle| particle.is_vector())
        };
        if parent_crown.included_iter().count() != 3
            || !parent_crown.included_iter().all(|hedge| is_current(&hedge))
        {
            return false;
        }
        let cograph = parent.subtract(child);
        let cograph_edges = self.iter_edges_of(&cograph).collect::<Vec<_>>();
        if cograph_edges.len() != 4
            || !cograph_edges
                .iter()
                .all(|(_, _, edge)| line.carries(model, edge.data))
        {
            return false;
        }
        let mut currents = 0;
        let nodes_certified = self.iter_nodes_of(parent).all(|(node, hedges, vertex)| {
            let hedges = hedges.collect::<Vec<_>>();
            if hedges.iter().any(|hedge| child.includes(hedge)) {
                return self.certifies_minimal_qcd_vertex(
                    model,
                    node.0,
                    hedges.into_iter(),
                    vertex,
                    line.flavour,
                );
            }
            currents += 1;
            hedges.len() == 3
                && hedges
                    .iter()
                    .filter(|hedge| parent_crown.includes(*hedge) && is_current(hedge))
                    .count()
                    == 1
                && self.certifies_current_vertex(model, vertex, line.flavour)
        });
        nodes_certified
            && currents == 3
            && self.certifies_canonical_propagators(model, parent, &line)
    }

    /// Whether `vertex` couples `flavour` to one spin-1 boson through a
    /// momentum-independent odd Dirac bilinear, `gamma^mu (c_V + c_A gamma5)`,
    /// in every Lorentz structure of its model rule and in its actual tensor.
    fn certifies_current_vertex(&self, model: &Model, vertex: &Vertex, flavour: i64) -> bool {
        let Some(rule) = vertex
            .vertex_rule
            .and_then(|id| model.vertex_rule_by_id(id).ok())
        else {
            return false;
        };
        let particles = rule
            .particles
            .iter()
            .filter_map(|id| model.particle_by_id(*id).ok())
            .collect::<Vec<_>>();
        if rule.particles.len() != 3
            || particles.len() != 3
            || !particles
                .iter()
                .any(|particle| particle.pdg_code == flavour)
            || !particles
                .iter()
                .any(|particle| particle.pdg_code == -flavour)
            || particles
                .iter()
                .filter(|particle| particle.is_vector())
                .count()
                != 1
            || rule.lorentz_structures.is_empty()
        {
            return false;
        }
        rule.lorentz_structures.iter().all(|id| {
            model
                .lorentz_structure_by_id(*id)
                .is_ok_and(|lorentz| is_momentum_independent_odd_dirac_bilinear(&lorentz.structure))
        }) && is_momentum_independent_odd_dirac_bilinear(vertex.num.value.expression())
    }
}

#[cfg(test)]
mod tests {
    use color_eyre::Result;
    use linnet::half_edge::involution::EdgeIndex;
    use linnet::half_edge::subgraph::ModifySubSet;

    use super::*;
    use crate::initialisation::test_initialise;
    use crate::utils;

    const Z_TRIANGLE_OVER_TOP_SELF_ENERGY: &str = include_str!(
        "../../../../../tests/resources/graphs/local_muv_z_triangle_with_os_top_self_energy.dot"
    );
    const CHILD: [usize; 2] = [4, 8];
    const PARENT: [usize; 6] = [3, 4, 5, 6, 7, 8];

    fn import(source: &str) -> Result<Graph> {
        let mut graphs = Graph::from_dot(source, &utils::load_generic_model("sm"))?;
        assert_eq!(graphs.len(), 1, "one fixture graph expected");
        Ok(graphs.remove(0))
    }

    fn subgraph(graph: &Graph, edges: &[usize]) -> SuBitGraph {
        let mut selected = graph.empty_subgraph::<SuBitGraph>();
        for edge in edges {
            selected.add(graph[&EdgeIndex(*edge)].1);
        }
        selected
    }

    fn certified(graph: &Graph, degree: i32) -> bool {
        graph.has_vanishing_on_shell_soft_rearrangement(
            &graph.model,
            &subgraph(graph, &PARENT),
            degree,
            &subgraph(graph, &CHILD),
        )
    }

    #[test]
    fn vector_triangle_parity_certificate_admits_only_spin_one_currents() -> Result<()> {
        test_initialise()?;
        // A Z, photon or gluon current with two gluons: gamma^mu (c_V +
        // c_A gamma5) and gamma^mu are odd Dirac bilinears without momenta.
        for current in ["Z", "a", "g"] {
            let graph = import(
                &Z_TRIANGLE_OVER_TOP_SELF_ENERGY
                    .replace("id=0 particle=Z", &format!("id=0 particle={current}")),
            )?;
            let (parent, child) = (subgraph(&graph, &PARENT), subgraph(&graph, &CHILD));
            assert!(
                graph.has_vector_triangle_self_energy_insertion_parity_identity(
                    &graph.model,
                    &parent,
                    &child
                ),
                "the {current} g g triangle is parity certified"
            );
            assert!(certified(&graph, 1));
            // The degree selects the certificate: the triangle has no Ward one.
            assert!(!certified(&graph, 2));
            assert!(!graph.has_qcd_self_energy_insertion_ward_identity(
                &graph.model,
                &parent,
                &child
            ));
            // The child must be the proper one-loop self-energy.
            assert!(
                !graph.has_vector_triangle_self_energy_insertion_parity_identity(
                    &graph.model,
                    &parent,
                    &parent
                )
            );
        }

        // The Yukawa vertex of H g g is an even Dirac bilinear: its soft jet is
        // even in the loop momentum and does not integrate to zero.
        let higgs =
            import(&Z_TRIANGLE_OVER_TOP_SELF_ENERGY.replace("id=0 particle=Z", "id=0 particle=H"))?;
        assert!(!certified(&higgs, 1));

        // A photon in the child is not the canonical QCD self-energy.
        let photon_child =
            import(&Z_TRIANGLE_OVER_TOP_SELF_ENERGY.replace("id=8 particle=g", "id=8 particle=a"))?;
        assert!(!certified(&photon_child, 1));

        // The actual tensor is checked beside the model rule: a Z vertex whose
        // tensor is the even Yukawa one fails although its rule is the Z one.
        let mut even_current = import(Z_TRIANGLE_OVER_TOP_SELF_ENERGY)?;
        let node = even_current
            .iter_nodes_of(&subgraph(&even_current, &PARENT))
            .find(|(_, _, vertex)| vertex.name.value == "tz")
            .map(|(node, _, _)| node)
            .expect("the Z vertex");
        even_current.underlying[node].num.value = higgs.underlying[node].num.value.clone();
        assert!(!certified(&even_current, 1));

        // The degree-two bubble keeps its Ward certificate and has no parity one.
        let bubble = import(include_str!(
            "../../../../../tests/resources/graphs/paper_appendix_b1_nested_gluon_self_energy.dot"
        ))?;
        let external: SuBitGraph = bubble.external_filter();
        let parent = bubble.full_filter().subtract(&external);
        let child = subgraph(&bubble, &[3, 4]);
        assert!(bubble.has_vanishing_on_shell_soft_rearrangement(
            &bubble.model,
            &parent,
            2,
            &child
        ));
        assert!(!bubble.has_vanishing_on_shell_soft_rearrangement(
            &bubble.model,
            &parent,
            1,
            &child
        ));
        Ok(())
    }
}
