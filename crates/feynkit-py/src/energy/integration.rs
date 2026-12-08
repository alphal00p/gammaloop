//! Shared physical-edge adapter for native three-dimensional generation.
use crate::error;
use crate::error::{CffError, DiagramError};
use feynkit_cff::generalized::symbols::THERMAL_WEIGHT_WRAPPER;
use feynkit_cff::generalized::{
    LinearEnergyExpr, MomentumSignature, ParsedGraph, ThermalWeight,
    graph_io::{EnergyEdgeIndexMap, ParsedGraphExternalEdge, ParsedGraphInternalEdge},
    symbols,
};
use feynkit_graph::FeynmanDiagram;
use feynkit_kinematics::symbols as kinematics_symbols;
use linnet::half_edge::involution::{EdgeIndex, Orientation};
use pyo3::{exceptions::PyValueError, prelude::*};
use std::{collections::BTreeMap, sync::Arc};
use symbolica::{
    atom::{Atom, AtomCore, AtomView},
    domains::atom::AtomField,
    id::Replacement,
    poly::PolyVariable,
    symbol,
};

pub(crate) struct EnergyGraph {
    pub parsed: ParsedGraph,
    pub indices: EnergyEdgeIndexMap,
}
impl EnergyGraph {
    pub fn new(diagram: &FeynmanDiagram) -> PyResult<Self> {
        let basis = diagram.loop_momentum_basis();
        let internal_count = diagram
            .edges()
            .filter(|(_, _, e)| e.external.is_none())
            .count();
        let mut internal_edges = Vec::new();
        let mut external_edges = Vec::new();
        let mut internal = BTreeMap::new();
        for (id, ends, edge) in diagram.edges() {
            if edge.is_dummy {
                return Err(error::DiagramError::new_err(
                    "energy integration requires an ordinary diagram without auxiliary cut edges",
                ));
            }
            let signature = &basis.edge_signatures[&id];
            let external_signature = signature
                .external
                .integer_coefficients()
                .into_iter()
                .map(|c| c as i32)
                .collect();
            if edge.external.is_some() {
                let coordinate = basis
                    .external_edges
                    .iter()
                    .position(|e| *e == id)
                    .ok_or_else(|| {
                        error::DiagramError::new_err(
                            "external edge is absent from the momentum basis",
                        )
                    })?;
                external_edges.push(ParsedGraphExternalEdge {
                    edge_id: internal_count + coordinate,
                    source: ends.source.map(|v| v.0),
                    destination: ends.target.map(|v| v.0),
                    label: format!("p{coordinate}"),
                    external_coefficients: external_signature,
                });
            } else {
                let local = internal_edges.len();
                internal.insert(local, id.0);
                internal_edges.push(ParsedGraphInternalEdge {
                    edge_id: local,
                    tail: ends
                        .source
                        .ok_or_else(|| error::DiagramError::new_err("internal edge has no source"))?
                        .0,
                    head: ends
                        .target
                        .ok_or_else(|| error::DiagramError::new_err("internal edge has no target"))?
                        .0,
                    label: format!("q{}", id.0),
                    mass_key: Some(
                        diagram
                            .model()
                            .particle_by_id(edge.particle)
                            .map_err(error::model)?
                            .symbolic_mass(diagram.model())
                            .to_canonical_string(),
                    ),
                    signature: MomentumSignature {
                        loop_signature: signature
                            .loops
                            .integer_coefficients()
                            .into_iter()
                            .map(|c| c as i32)
                            .collect(),
                        external_signature,
                    },
                    had_pow: false,
                });
            }
        }
        let parsed = ParsedGraph {
            internal_edges,
            external_edges,
            initial_state_cut_edges: Vec::new(),
            loop_names: (0..basis.loop_edges.len())
                .map(|i| format!("k{i}"))
                .collect(),
            external_names: (0..basis.external_edges.len())
                .map(|i| format!("p{i}"))
                .collect(),
            node_name_to_internal: diagram
                .vertices()
                .map(|(id, _)| (format!("v{}", id.0), id.0))
                .collect(),
        };
        let indices = EnergyEdgeIndexMap {
            internal,
            external: basis
                .external_edges
                .iter()
                .enumerate()
                .map(|(i, id)| (i, id.0))
                .collect(),
            orientation_edge_count: diagram
                .edges()
                .map(|(id, _, _)| id.0 + 1)
                .max()
                .unwrap_or(0),
        };
        Ok(Self { parsed, indices })
    }

    /// Propagators omit chemical potentials, so CFF matches the Matsubara sum only
    /// when they flow like the conserved charges they couple to. External legs
    /// take part, so supplied external energies remain physical energies.
    pub fn require_conserved_chemical_potentials(diagram: &FeynmanDiagram) -> PyResult<()> {
        let model = diagram.model();
        let mut inflow = BTreeMap::<usize, Atom>::new();
        for (_, ends, edge) in diagram.edges() {
            let particle = model.particle_by_id(edge.particle).map_err(error::model)?;
            let Some(potential) = particle.chemical_potential else {
                continue;
            };
            let name = &model.parameter_by_id(potential).map_err(error::model)?.name;
            if name == "ZERO" {
                continue;
            }
            // Each edge carries its particle along the edge direction.
            let mu = Atom::var(symbol!(&format!("UFO::{name}")));
            for (vertex, sign) in [(ends.source, -1), (ends.target, 1)] {
                if let Some(vertex) = vertex {
                    let net = inflow.entry(vertex.0).or_insert(Atom::Zero);
                    *net = &*net + Atom::num(sign) * &mu;
                }
            }
        }
        for (vertex, net) in inflow {
            let net = model
                .expand_parameters(&net)
                .map_err(error::model)?
                .expand();
            if !net.is_zero() {
                return Err(DiagramError::new_err(format!(
                    "a medium requires chemical potentials conserved at every vertex, like the charges they couple to; vertex {vertex} has net inflow {net}"
                )));
            }
        }
        Ok(())
    }

    /// Physical thermal weight of one fixed energy flow, unwrapped for inspection.
    /// Generation tags each occupation with its edge's symbolic orientation sign.
    pub fn thermal_weight_atom(
        &self,
        weight: &ThermalWeight,
        directions: &BTreeMap<usize, Orientation>,
    ) -> PyResult<Atom> {
        let mut weight = weight.clone();
        weight.remap_internal_edges(&self.indices.internal);
        let signs = directions
            .iter()
            .filter_map(|(edge, direction)| {
                let sign = match direction {
                    Orientation::Default => 1,
                    Orientation::Reversed => -1,
                    Orientation::Undirected => return None,
                };
                Some(Replacement::new(
                    symbols::sign(EdgeIndex(*edge)),
                    Atom::num(sign),
                ))
            })
            .collect::<Vec<_>>();
        let weight = weight.to_atom().replace_multiple(&signs);
        let weight = match weight.as_view() {
            AtomView::Fun(wrapper) if wrapper.get_symbol() == *THERMAL_WEIGHT_WRAPPER => {
                wrapper.iter().next().map(|inner| inner.to_owned())
            }
            _ => None,
        }
        .unwrap_or(weight);
        if weight.contains_symbol(symbols::sign_symbol()) {
            return Err(CffError::new_err(
                "a thermal weight depends on an undirected edge",
            ));
        }
        Ok(weight)
    }

    pub fn physical_energy(&self, expression: &LinearEnergyExpr) -> LinearEnergyExpr {
        expression
            .clone()
            .remap_energy_edges(&self.indices.internal, &self.indices.external)
    }

    pub fn numerator_at(&self, numerator: &Atom, map: &[LinearEnergyExpr]) -> Atom {
        numerator.replace_multiple(self.indices.internal.iter().map(|(local, physical)| {
            symbolica::id::Replacement::new(
                feynkit_cff::symbols::external_energy_atom(
                    linnet::half_edge::involution::EdgeIndex(*physical),
                ),
                self.physical_energy(&map[*local]).to_atom(&[]),
            )
        }))
    }

    // Treat edge energies as independent polynomial coordinates: routing before
    // bounding would erase the edge-local degree certificate used by the generator.
    pub fn numerator_bounds(&self, numerator: &Atom) -> PyResult<Vec<(usize, usize)>> {
        for coordinate in 0..self.parsed.loop_names.len() {
            let energy = kinematics_symbols::loop_momentum()
                .call((coordinate, symbolica::symbol!("spenso::cind").call(0)));
            if numerator.contains(energy.as_view()) {
                return Err(PyValueError::new_err(
                    "express numerator energy dependence in physical Q(edge, cind(0)) coordinates before integration",
                ));
            }
        }
        let parameters: Vec<_> = self
            .indices
            .internal
            .values()
            .map(|edge| {
                feynkit_cff::symbols::external_energy_atom(
                    linnet::half_edge::involution::EdgeIndex(*edge),
                )
            })
            .collect();
        if parameters.is_empty() {
            return Ok(Vec::new());
        }
        let requested = parameters
            .iter()
            .cloned()
            .map(PolyVariable::try_from)
            .collect::<Result<Vec<_>, _>>()
            .map_err(PyValueError::new_err)?;
        let field = AtomField {
            statistical_zero_test: false,
            cancel_check_on_division: false,
            custom_normalization: None,
        };
        let polynomial = numerator
            .try_to_polynomial::<_, u32>(&field, Some(Arc::new(requested.clone())))
            .map_err(|_| {
                PyValueError::new_err("numerator must be polynomial in Q(edge, cind(0))")
            })?;
        let indices = requested
            .iter()
            .map(|v| {
                polynomial
                    .variables()
                    .iter()
                    .position(|p| p == v)
                    .ok_or_else(|| {
                        PyValueError::new_err("numerator polynomial changed its energy coordinates")
                    })
            })
            .collect::<PyResult<Vec<_>>>()?;
        let mut bounds = vec![0; parameters.len()];
        for (powers, coefficient) in polynomial.to_multivariate_polynomial_list(&indices, true) {
            let coefficient = coefficient.flatten(false);
            if parameters.iter().any(|p| coefficient.contains(p.as_view())) {
                return Err(PyValueError::new_err(
                    "numerator must be polynomial in Q(edge, cind(0)); energy-dependent functions and denominators are unsupported",
                ));
            }
            for (local, index) in indices.iter().enumerate() {
                bounds[local] = bounds[local].max(powers[*index] as usize);
            }
        }
        Ok(bounds
            .into_iter()
            .enumerate()
            .filter(|(_, degree)| *degree != 0)
            .collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use feynkit_model::Model;
    use serde_json::{Value, json};

    #[test]
    fn media_require_chemical_potentials_conserved_at_every_vertex() {
        Python::initialize();
        let mut definition: Value =
            serde_json::from_str(include_str!("../../tests/fixtures/scalars_2p_3p.json")).unwrap();
        let parameter = |name: &str, nature: &str, expression: Value| {
            json!({"name": name, "lhablock": null, "lhacode": null, "nature": nature,
                "parameter_type": "real", "value": [0.25, 0.0], "expression": expression})
        };
        let parameters = definition["parameters"].as_array_mut().unwrap();
        parameters.push(parameter("mu", "external", Value::Null));
        // Derived potentials cancel only after expanding their definitions.
        parameters.push(parameter("mu_copy", "internal", json!("UFO::{}::mu")));
        for (particle, potential) in [("scalar_1", "mu"), ("scalar_2", "mu_copy")] {
            let particles = definition["particles"].as_array_mut().unwrap();
            let entry = particles
                .iter_mut()
                .find(|p| p["name"] == particle)
                .unwrap();
            entry["chemical_potential"] = json!(potential);
        }
        let model = Arc::new(Model::from_json(&definition.to_string()).unwrap());
        let check = |dot: &str| {
            EnergyGraph::require_conserved_chemical_potentials(
                &FeynmanDiagram::from_dot(Arc::clone(&model), dot).unwrap(),
            )
        };
        check("digraph same { a -> b [particle=scalar_1]; b -> a [particle=scalar_1]; }").unwrap();
        check("digraph derived { a -> b [particle=scalar_1]; b -> a [particle=scalar_2]; }")
            .unwrap();
        let error =
            check("digraph broken { a -> b [particle=scalar_1]; b -> a [particle=scalar_0]; }")
                .unwrap_err()
                .to_string();
        assert!(error.contains("conserved at every vertex"), "{error}");
    }
}
