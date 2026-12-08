//! One inspection model for topology-only and bounded-numerator CFF generation.
use super::*;
use crate::energy::integration::EnergyGraph;
use feynkit_cff::generalized::{
    CffGlobalPrefactorSign, Generate3DExpressionOptions, HybridSurfaceID, MediumMode,
    RepresentationMode, generate_3d_expression,
};
use linnet::half_edge::involution::{EdgeIndex, Orientation};

#[derive(Clone)]
pub(super) struct CffTerm {
    pub path: Vec<usize>,
    pub coefficient: Atom,
    pub numerator: Atom,
    /// Medium distribution weight; one in vacuum.
    pub thermal_weight: Atom,
    pub energies: Vec<usize>,
    pub numerator_factors: Vec<usize>,
    pub energy_map: BTreeMap<usize, Atom>,
    pub origin: Option<String>,
}
impl CffTerm {
    pub fn prefactor(&self) -> Atom {
        self.energies
            .iter()
            .fold(self.coefficient.clone(), |value, edge| {
                value / (Atom::num(2) * feynkit_cff::symbols::on_shell_atom(EdgeIndex(*edge)))
            })
    }
    pub fn numerator_atom(&self, surfaces: &[PyEnergySurface]) -> Atom {
        self.numerator_factors
            .iter()
            .fold(self.numerator.clone(), |value, id| {
                value * surfaces[*id].atom(false)
            })
    }
    pub fn atom(&self, surfaces: &[PyEnergySurface]) -> Atom {
        self.path.iter().fold(
            self.prefactor() * &self.thermal_weight * self.numerator_atom(surfaces),
            |value, id| value / surfaces[*id].atom(false),
        )
    }
}
#[derive(Clone)]
pub(super) struct CffOrientationData {
    pub id: usize,
    pub directions: BTreeMap<usize, EdgeOrientation>,
    /// Exact topology-only orientation weight, already included in every
    /// family coefficient and in `expression`; unit for generalized results,
    /// whose family coefficients carry the generated prefactors.
    pub weight: Atom,
    pub terms: Vec<CffTerm>,
    pub expression: Atom,
}
impl CffOrientationData {
    pub fn atom(&self) -> Atom {
        self.expression.clone()
    }
}
#[derive(Clone)]
pub(super) struct CffKernel {
    pub orientations: Vec<CffOrientationData>,
    pub surfaces: Vec<PyEnergySurface>,
    pub report: CffReport,
}
impl CffKernel {
    pub fn to_atom(&self) -> Atom {
        self.orientations
            .iter()
            .fold(Atom::Zero, |sum, o| sum + o.atom())
    }
    pub fn term_count(&self) -> usize {
        self.orientations.iter().map(|o| o.terms.len()).sum()
    }

    pub fn from_topology(result: CffResult) -> Self {
        let surfaces: Vec<_> = (0..result.surfaces.energy_surfaces().len())
            .map(|i| SurfaceId::Energy(feynkit_cff::EnergySurfaceId(i)))
            .chain(
                (0..result.surfaces.h_surfaces().len())
                    .map(|i| SurfaceId::H(feynkit_cff::HSurfaceId(i))),
            )
            .map(|id| PyEnergySurface::from_cff(id, &result.surfaces))
            .collect();
        let keys: BTreeMap<_, _> = surfaces
            .iter()
            .enumerate()
            .map(|(i, s)| (s.cff_id.unwrap(), i))
            .collect();
        let orientations = result
            .expression
            .orientations()
            .iter()
            .map(|o| CffOrientationData {
                id: o.id.index(),
                expression: o.to_atom(),
                weight: o.weight.to_atom(),
                directions: o
                    .data
                    .orientation
                    .iter()
                    .map(|(e, d)| (e.index(), *d))
                    .collect(),
                terms: o
                    .denominator_products()
                    .into_iter()
                    .filter(|path| !path.contains(&SurfaceId::Infinite))
                    .map(|path| CffTerm {
                        path: path
                            .into_iter()
                            .filter(|s| *s != SurfaceId::Unit)
                            .map(|s| keys[&s])
                            .collect(),
                        coefficient: o.weight.to_atom(),
                        numerator: Atom::num(1),
                        thermal_weight: Atom::num(1),
                        energies: Vec::new(),
                        numerator_factors: Vec::new(),
                        energy_map: BTreeMap::new(),
                        origin: None,
                    })
                    .collect(),
            })
            .collect();
        Self {
            orientations,
            surfaces,
            report: result.report,
        }
    }

    pub fn from_numerator(
        diagram: &feynkit_graph::FeynmanDiagram,
        numerator: &Atom,
        medium_mode: MediumMode,
    ) -> PyResult<(Self, Atom, BTreeMap<usize, usize>)> {
        let graph = EnergyGraph::new(diagram)?;
        let bounds = graph.numerator_bounds(numerator)?;
        let generated = generate_3d_expression(
            &graph.parsed,
            &Generate3DExpressionOptions {
                representation: RepresentationMode::Cff,
                energy_degree_bounds: Some(bounds.clone()),
                medium_mode,
                ..Default::default()
            },
        )
        .map_err(|e| error::CffError::new_err(e.to_string()))?;
        if !generated.expression.residual_denominators.is_empty() {
            return Err(error::CffError::new_err(
                "residual four-dimensional denominators are not supported by the CFF Python constructor",
            ));
        }
        if generated
            .expression
            .surfaces
            .linear_surface_cache
            .iter()
            .any(|s| s.expression.uses_uniform_scale())
        {
            return Err(error::CffError::new_err(
                "uniform numerator sampling scales require an explicit scale",
            ));
        }
        // Native metadata owns each independent rational contour frame. Do not
        // guess a global parity from the final number of displayed factors.
        let normalization = Atom::num(generated.energy_factor_components.iter().fold(
            1,
            |sign, component| {
                sign * CffGlobalPrefactorSign::from_exponent(component.internal_edge_ids.len())
                    .product(component.source_frame)
                    .factor()
            },
        ));
        let surfaces: Vec<_> = generated
            .expression
            .surfaces
            .linear_surface_cache
            .iter_enumerated()
            .map(|(id, s)| {
                let definition = graph.physical_energy(&s.expression);
                let boundary: BTreeSet<_> = definition
                    .internal_terms
                    .iter()
                    .filter(|(_, c)| !c.is_zero())
                    .map(|(e, _)| e.0)
                    .collect();
                let mut components = Vec::<BTreeSet<usize>>::new();
                let mut remaining: BTreeSet<_> = diagram.vertices().map(|(v, _)| v.0).collect();
                while let Some(&start) = remaining.first() {
                    let mut members = BTreeSet::from([start]);
                    let mut queue = vec![start];
                    remaining.remove(&start);
                    while let Some(v) = queue.pop() {
                        for (_, ends, _) in
                            diagram.edges().filter(|(e, _, _)| !boundary.contains(&e.0))
                        {
                            if let (Some(a), Some(b)) = (ends.source, ends.target) {
                                let next = if a.0 == v {
                                    Some(b.0)
                                } else if b.0 == v {
                                    Some(a.0)
                                } else {
                                    None
                                };
                                if let Some(next) = next
                                    && remaining.remove(&next)
                                {
                                    members.insert(next);
                                    queue.push(next);
                                }
                            }
                        }
                    }
                    components.push(members);
                }
                let mut vertices: Vec<usize> = components
                    .into_iter()
                    .find(|members| {
                        let crossing: BTreeSet<_> = diagram
                            .edges()
                            .filter_map(|(e, ends, _)| match (ends.source, ends.target) {
                                (Some(a), Some(b))
                                    if members.contains(&a.0) != members.contains(&b.0) =>
                                {
                                    Some(e.0)
                                }
                                _ => None,
                            })
                            .collect();
                        !boundary.is_empty() && crossing == boundary
                    })
                    .map(|v| v.into_iter().collect())
                    .unwrap_or_default();
                if s.origin != feynkit_cff::generalized::surface::SurfaceOrigin::Physical
                    || s.numerator_only
                {
                    vertices.clear();
                }
                PyEnergySurface::from_linear(id, s.kind, &definition)
                    .with_vertices(vertices)
                    .with_provenance(s.origin, s.numerator_only)
            })
            .collect();
        let mut orientations = Vec::<CffOrientationData>::new();
        for o in &generated.expression.orientations {
            let directions: BTreeMap<_, _> = graph
                .indices
                .internal
                .iter()
                .map(|(local, physical)| {
                    (
                        *physical,
                        match o.data.orientation[EdgeIndex(*local)] {
                            Orientation::Default => EdgeOrientation::Default,
                            Orientation::Reversed => EdgeOrientation::Reversed,
                            Orientation::Undirected => EdgeOrientation::Undirected,
                        },
                    )
                })
                .collect();
            let position = orientations
                .iter()
                .position(|other| other.directions == directions)
                .unwrap_or_else(|| {
                    let id = orientations.len();
                    orientations.push(CffOrientationData {
                        id,
                        directions,
                        weight: Atom::num(1),
                        terms: Vec::new(),
                        expression: Atom::Zero,
                    });
                    id
                });
            let value = graph.numerator_at(numerator, &o.edge_energy_map);
            let energy_map = graph
                .indices
                .internal
                .iter()
                .map(|(local, physical)| {
                    (
                        *physical,
                        graph
                            .physical_energy(&o.edge_energy_map[*local])
                            .to_atom(&[]),
                    )
                })
                .collect::<BTreeMap<_, _>>();
            for variant in &o.variants {
                if variant.uniform_scale_power != 0 {
                    return Err(error::CffError::new_err(
                        "uniform numerator sampling scales require an explicit scale",
                    ));
                }
                let ids = |list: Vec<HybridSurfaceID>| -> PyResult<Vec<usize>> {
                    list.into_iter()
                        .filter(|s| *s != HybridSurfaceID::Unit)
                        .map(|s| match s {
                            HybridSurfaceID::Linear(id) => Ok(id.0),
                            _ => Err(error::CffError::new_err(
                                "expected affine generated CFF surface",
                            )),
                        })
                        .collect()
                };
                let thermal_weight = graph.thermal_weight_atom(
                    &variant.thermal_weight,
                    &orientations[position].directions,
                )?;
                let weight = CffTerm {
                    path: Vec::new(),
                    coefficient: Atom::num(variant.prefactor.clone()),
                    numerator: value.clone(),
                    thermal_weight: thermal_weight.clone(),
                    energies: variant
                        .half_edges
                        .iter()
                        .map(|e| graph.indices.internal[&e.0])
                        .collect(),
                    numerator_factors: ids(variant.numerator_surfaces.clone())?,
                    energy_map: BTreeMap::new(),
                    origin: None,
                };
                orientations[position].expression +=
                    weight.atom(&surfaces) * variant.denominator.to_atom_inv();
                for leaf in variant.denominator.get_bottom_layer() {
                    let mut node = variant.denominator.get_node(leaf);
                    let mut path = Vec::new();
                    loop {
                        path.push(node.data);
                        let Some(parent) = node.parent else { break };
                        node = variant.denominator.get_node(parent);
                    }
                    if path.contains(&HybridSurfaceID::Infinite) {
                        continue;
                    }
                    path.reverse();
                    orientations[position].terms.push(CffTerm {
                        path: ids(path)?,
                        coefficient: Atom::num(variant.prefactor.clone()),
                        numerator: value.clone(),
                        thermal_weight: thermal_weight.clone(),
                        energies: variant
                            .half_edges
                            .iter()
                            .map(|e| graph.indices.internal[&e.0])
                            .collect(),
                        numerator_factors: ids(variant.numerator_surfaces.clone())?,
                        energy_map: energy_map.clone(),
                        origin: variant.origin.clone(),
                    });
                }
            }
        }
        let report = CffReport {
            candidate_orientations: orientations.len(),
            acyclic_orientations: orientations.len(),
            unfolded_terms: orientations.iter().map(|o| o.terms.len()).sum(),
            interned_surfaces: surfaces.len(),
        };
        Ok((
            Self {
                orientations,
                surfaces,
                report,
            },
            normalization,
            bounds
                .into_iter()
                .map(|(i, d)| (graph.indices.internal[&i], d))
                .collect(),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use feynkit_cff::generalized::{ThermalDistributionCall, ThermalDistributionFactor, symbols};
    use feynkit_graph::FeynmanDiagram;
    use feynkit_model::Model;
    use symbolica::id::Replacement;
    use symbolica::symbol;

    #[test]
    fn polynomial_cff_matches_exact_one_loop_contours() {
        Python::initialize();
        let model = Arc::new(
            Model::from_json(include_str!("../../tests/fixtures/scalars_2p_3p.json")).unwrap(),
        );
        let diagram = FeynmanDiagram::from_dot(model, "digraph triangle { edge [particle=scalar_0]; ext [style=invis]; ext -> a; b -> ext; c -> ext; a -> b; b -> c; c -> a [lmb_id=0]; }").unwrap();
        let graph = EnergyGraph::new(&diagram).unwrap();
        let q = feynkit_cff::symbols::external_energy_atom(EdgeIndex(graph.indices.internal[&0]));
        let t = Atom::var(symbol!("cff_test::t"));
        for degree in 0..=4 {
            let numerator = (q.clone() + Atom::num((2, 3))).pow(degree);
            let (kernel, normalization, _) =
                CffKernel::from_numerator(&diagram, &numerator, MediumMode::Vacuum).unwrap();
            let actual = (normalization * kernel.to_atom()).replace_multiple(
                kernel
                    .surfaces
                    .iter()
                    .map(|s| symbolica::id::Replacement::new(s.atom(false), s.atom(true))),
            );
            let momenta: Vec<_> = graph
                .parsed
                .internal_edges
                .iter()
                .map(|edge| {
                    let sign = edge.signature.loop_signature[0];
                    let shift = edge.signature.external_signature.iter().enumerate().fold(
                        Atom::Zero,
                        |sum, (i, c)| {
                            sum + Atom::num(*c)
                                * feynkit_cff::symbols::external_energy_atom(EdgeIndex(
                                    graph.indices.external[&i],
                                ))
                        },
                    );
                    (sign, shift)
                })
                .collect();
            let routed_numerator = numerator.replace_multiple(graph.indices.internal.iter().map(
                |(local, physical)| {
                    symbolica::id::Replacement::new(
                        feynkit_cff::symbols::external_energy_atom(EdgeIndex(*physical)),
                        Atom::num(momenta[*local].0) * &t + &momenta[*local].1,
                    )
                },
            ));
            let mut expected = Atom::Zero;
            for (local, (sign, shift)) in momenta.iter().enumerate() {
                let energy =
                    feynkit_cff::symbols::on_shell_atom(EdgeIndex(graph.indices.internal[&local]));
                let root = &energy - Atom::num(*sign) * shift;
                let mut term = -routed_numerator
                    .replace_multiple([symbolica::id::Replacement::new(t.clone(), root.clone())])
                    / (Atom::num(2) * energy);
                for (other, (s, p)) in momenta.iter().enumerate() {
                    if other != local {
                        term /= (Atom::num(*s) * &root + p).pow(2)
                            - feynkit_cff::symbols::on_shell_atom(EdgeIndex(
                                graph.indices.internal[&other],
                            ))
                            .pow(2);
                    }
                }
                expected += term;
            }
            assert!((actual - expected).together().is_zero(), "degree {degree}");
        }
    }

    fn scalar_model() -> Arc<Model> {
        Arc::new(Model::from_json(include_str!("../../tests/fixtures/scalars_2p_3p.json")).unwrap())
    }

    fn integrated(dot: &str, medium_mode: MediumMode) -> (CffKernel, Atom) {
        let diagram = FeynmanDiagram::from_dot(scalar_model(), dot).unwrap();
        let (kernel, normalization, _) =
            CffKernel::from_numerator(&diagram, &Atom::num(1), medium_mode).unwrap();
        (kernel, normalization)
    }

    fn expanded((kernel, normalization): &(CffKernel, Atom)) -> Atom {
        (normalization * kernel.to_atom()).replace_multiple(
            kernel
                .surfaces
                .iter()
                .map(|s| Replacement::new(s.atom(false), s.atom(true))),
        )
    }

    /// Replace each order-zero occupation by `(1 + s)/2 + n(e, σ)` with an
    /// independent `n` per edge and pole direction.
    fn independent_occupations(expression: &Atom) -> Atom {
        let n = symbol!("cff_test::n");
        expression.replace_map(|term, _, out| {
            if let Ok(call) = ThermalDistributionCall::try_from(term) {
                assert_eq!(call.derivative_order, 0, "simple poles only");
                **out = (Atom::num(1) + &call.thermal_sign) / Atom::num(2)
                    + n.call((call.edge.0 as i64, call.orientation_sign));
            }
        })
    }

    #[test]
    fn thermal_weights_match_the_matsubara_sum() {
        Python::initialize();
        let n = symbol!("cff_test::n");
        let energy = |edge| symbols::ose_atom_from_index(EdgeIndex(edge));
        // T Σ 1/(ω² + E²) = (1 + n(E - μ) + n(E + μ))/(2E); the clockwise
        // dq0/(2πi) contour gives -1/(2E) in vacuum.
        let tadpole = |edge: usize| {
            -(Atom::num(1) + n.call((edge as i64, 1)) + n.call((edge as i64, -1)))
                / (Atom::num(2) * energy(edge))
        };
        let thermal = |dot| {
            let kernel = integrated(dot, MediumMode::ThermodynamicEquilibrium);
            independent_occupations(&expanded(&kernel))
        };
        let actual = thermal("digraph tadpole { a -> a [particle=scalar_1]; }");
        assert!((actual - tadpole(0)).together().is_zero());
        // Both lines carry the loop frequency, so partial fractions split the
        // bubble into tadpoles, each with its own occupations.
        let actual =
            thermal("digraph bubble { a -> b [particle=scalar_1]; b -> a [particle=scalar_0]; }");
        let expected = (tadpole(0) - tadpole(1)) / (energy(0).pow(2) - energy(1).pow(2));
        assert!((actual - expected).together().is_zero());
    }

    #[test]
    fn thermal_weights_use_physical_edges_and_reach_the_vacuum_limit() {
        Python::initialize();
        let triangle = "digraph triangle { edge [particle=scalar_0]; ext [style=invis]; ext -> a; b -> ext; c -> ext; a -> b; b -> c; c -> a [lmb_id=0]; }";
        let thermal = integrated(triangle, MediumMode::ThermodynamicEquilibrium);
        let indices =
            EnergyGraph::new(&FeynmanDiagram::from_dot(scalar_model(), triangle).unwrap())
                .unwrap()
                .indices;
        let physical = indices.internal.values().copied().collect::<BTreeSet<_>>();
        // Generation numbers internal edges from zero; the diagram also numbers external legs.
        assert_ne!(
            physical,
            indices.internal.keys().copied().collect::<BTreeSet<_>>()
        );
        let mut weighted_edges = BTreeSet::new();
        for term in thermal.0.orientations.iter().flat_map(|o| &o.terms) {
            assert!(!term.thermal_weight.contains_symbol(symbols::sign_symbol()));
            term.thermal_weight.visitor(&mut |call| {
                if let Ok(call) = ThermalDistributionCall::try_from(call) {
                    weighted_edges.insert(call.edge.0);
                }
                true
            });
        }
        assert_eq!(weighted_edges, physical);
        let vacuum_limit = expanded(&thermal).replace_map(|term, _, out| {
            if let Ok(call) = ThermalDistributionCall::try_from(term) {
                **out = ThermalDistributionFactor::vacuum_atom(
                    call.derivative_order,
                    call.thermal_sign,
                );
            }
        });
        let vacuum = expanded(&integrated(triangle, MediumMode::Vacuum));
        assert!((vacuum_limit - vacuum).together().is_zero());
    }
}
