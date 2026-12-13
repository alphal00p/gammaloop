use std::env;
use std::path::PathBuf;

use itertools::Itertools;
use linnet::half_edge::builder::HedgeGraphBuilder;
use linnet::half_edge::involution::{EdgeIndex, Orientation};
use linnet::half_edge::{HedgeGraph, NoData};
use momtrop::assert_approx_eq;
use spenso::algebra::complex::Complex;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::parse_lit;

use crate::momentum::ThreeMomentum;
use crate::settings::runtime::{
    ParameterizationMapping, ParameterizationMode, ParameterizationSettings,
};
use crate::utils::{F, GS, determinant, global_inv_parameterize, global_parameterize};

/// Locate fixtures in the runtime workspace when tests are relocated from a build archive.
pub(crate) fn workspace_root() -> PathBuf {
    env::var_os("GAMMALOOP_WORKSPACE_ROOT")
        .or_else(|| env::var_os("NEXTEST_WORKSPACE_ROOT"))
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            // This module is compiled only into gammalooprs's own test binary.
            env::var_os("CARGO_MANIFEST_DIR")
                .map(PathBuf::from)
                .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")))
                .join("../..")
        })
}

pub fn output_dir() -> PathBuf {
    if let Ok(pytest_output_path) = env::var("PYTEST_OUTPUT_PATH_FOR_RUST") {
        pytest_output_path.into()
    } else {
        workspace_root().join("crates/gammalooprs/src/test_resources")
    }
}

pub(crate) fn dummy_hedge_graph(n_edges: usize) -> HedgeGraph<NoData, NoData, NoData> {
    let mut builder = HedgeGraphBuilder::<NoData, NoData>::new();
    let left = builder.add_node(NoData {});
    let right = builder.add_node(NoData {});
    for _ in 0..n_edges {
        builder.add_edge(left, right, NoData {}, Orientation::Default);
    }
    builder.build()
}

pub(crate) trait ModelFixtureExt {
    /// Override an evaluated fixture's values while retaining its other values.
    /// Runtime domain tests intentionally supply independent conjugate values,
    /// complex masses and nonfinite inputs through the validated model-card API.
    fn set_fixture_values<'a>(
        &mut self,
        values: impl IntoIterator<Item = (&'a str, Complex<F<f64>>)>,
    ) -> eyre::Result<()>;
}

impl ModelFixtureExt for crate::model::Model {
    fn set_fixture_values<'a>(
        &mut self,
        values: impl IntoIterator<Item = (&'a str, Complex<F<f64>>)>,
    ) -> eyre::Result<()> {
        let mut card: feynkit_model::ParameterCard = self
            .parameters()
            .iter()
            .filter_map(|p| p.value.map(|value| (p.name.clone(), value)))
            .collect();
        for (name, value) in values {
            card.insert(
                name.to_owned(),
                feynkit_model::ComplexValue::new(value.re.0, value.im.0),
            );
        }
        let couplings = self
            .couplings()
            .iter()
            .filter_map(|c| c.value.map(|value| (c.name.clone(), value)))
            .collect::<std::collections::BTreeMap<_, _>>();
        self.apply_parameter_card_with(&card, &mut |_| {
            Ok::<_, std::convert::Infallible>(feynkit_model::EvaluatedValues {
                internal_parameters: Default::default(),
                couplings: couplings.clone(),
            })
        })?;
        Ok(())
    }
}

impl crate::graph::Graph {
    /// Construct denominator-only fixtures without asking a physical model to
    /// supply interactions. Every vertex and edge fragment and the projector stay
    /// one: no model rule fills an omitted factor, and explicit ones must be one,
    /// so vertices whose particles match no interaction carry `num=1`.
    pub(crate) fn unit_numerator_fixtures(
        input: &str,
        model: &crate::model::Model,
    ) -> eyre::Result<Vec<Self>> {
        use feynkit_graph::{DotDiagram, ExplicitFactors};
        let unit = |tensor: &idenso::tensor::SymbolicTensor<
            spenso::structure::partial::PartialStructure,
        >| tensor.is_scalar() && tensor.expression().is_one();
        DotDiagram::from_dot_set(std::sync::Arc::new(model.clone()), input)?
            .into_iter()
            .map(|mut dot| {
                let diagram = &dot.diagram;
                eyre::ensure!(
                    unit(diagram.numerator_prefactor())
                        && unit(diagram.projector())
                        && diagram
                            .vertices()
                            .all(|(_, vertex)| unit(&vertex.numerator))
                        && diagram.edges().all(|(_, _, edge)| unit(&edge.numerator)),
                    "unit-numerator fixtures require unit numerators and projector"
                );
                dot.explicit = ExplicitFactors {
                    vertices: diagram.vertices().map(|(vertex, _)| vertex).collect(),
                    edges: diagram.edges().map(|(edge, ..)| edge).collect(),
                    projector: true,
                    ..ExplicitFactors::default()
                };
                let graph = Self::from_dot_diagram(&dot)?;
                graph.validate_full_numerator_tensor_network()?;
                Ok(graph)
            })
            .collect()
    }
}

#[test]
fn normalization() {
    let a = GS.emr_vec(EdgeIndex(1), AIND_SYMBOLS.cind.call_args([0]));
    let b = GS.emr_vec(EdgeIndex(1), AIND_SYMBOLS.cind.call_args([1]));

    assert!(a.is_zero());
    assert!((b - GS.emr_mom(EdgeIndex(1), GS.cind(1))).is_zero());

    let abstract_index = parse_lit!(spenso::mink(4, 1));
    let b = GS.emr_vec(EdgeIndex(1), abstract_index.as_view());
    let AtomView::Fun(indexed) = b.as_view() else {
        panic!("Q3 with an abstract Minkowski index should remain indexed");
    };
    assert_eq!(indexed.get_symbol(), GS.emr_vec);
    assert_eq!(indexed.get(1), abstract_index.as_view());
    for component in 0..4 {
        let actual = b
            .replace(abstract_index.to_pattern())
            .with(GS.cind(component));
        let expected = if component == 0 {
            Atom::Zero
        } else {
            GS.emr_mom(EdgeIndex(1), GS.cind(component))
        };
        assert!((actual - expected).is_zero());
    }

    let c = GS.energy_delta(GS.cind(1));
    assert!(c.is_zero());
    let c = GS.energy_delta(GS.cind(0));
    assert!((c - Atom::one()).is_zero());

    let expr = parse_lit!(f(a + p + r));
    let expected = parse_lit!(f(a) + f(p) + f(r));
    assert!(
        (GS.linearize.call_args([expr]) - expected)
            .expand()
            .is_zero()
    );
}

#[test]
fn spatial_emr_rescaling_covers_abstract_and_concrete_indices() {
    let edge = EdgeIndex(1);
    let abstract_index = parse_lit!(spenso::mink(4, 1));
    let abstract_momentum = GS.emr_vec(edge, abstract_index.as_view());
    let concrete_momentum = GS.emr_vec(edge, GS.cind(1));
    let rescale = |momentum: &symbolica::atom::Atom| {
        momentum
            .replace(GS.emr_vec(edge, crate::utils::W_.x___))
            .with(GS.emr_vec(edge, crate::utils::W_.x___) * GS.rescale)
            .replace(GS.emr_mom(edge, crate::utils::W_.x___))
            .with(GS.emr_mom(edge, crate::utils::W_.x___) * GS.rescale)
    };

    assert_eq!(rescale(&abstract_momentum), abstract_momentum * GS.rescale);
    assert_eq!(rescale(&concrete_momentum), concrete_momentum * GS.rescale);
}

#[test]
fn test_inv_param() {
    let x = [
        F(0.1),
        F(0.2),
        F(0.3),
        F(0.4),
        F(0.5),
        F(0.6),
        F(0.7),
        F(0.8),
        F(0.9),
    ];
    let e_cm = F(42.2);
    let param_settings = ParameterizationSettings::default();

    let (momenta, jac_1) = global_parameterize(&x, e_cm, &param_settings);
    let actual_momenta = momenta
        .iter()
        .map(|p| ThreeMomentum {
            px: p[0],
            py: p[1],
            pz: p[2],
        })
        .collect_vec();

    let (xs, jac_2) = global_inv_parameterize(&actual_momenta, e_cm, &param_settings);

    for i in 0..9 {
        assert_approx_eq(&x[i], &xs[i], &F(1.0e-14));
    }

    let prod = jac_1 * jac_2;
    assert_approx_eq(&prod, &F(1.0), &F(1.0e-14));
}

#[test]
fn test_hyperspherical_jacobian_and_inverse() {
    let cube = [
        0.27, 0.63, 0.41, 0.38, 0.19, 0.72, 0.44, 0.53, 0.26, 0.68, 0.32, 0.57,
    ]
    .map(F);
    let e_cm = F(42.2);
    let step = F(1.0e-6);
    // The existing determinant workspace supports D=12 with higher_loops.
    for dimension in [3, 6, 9, 12]
        .into_iter()
        .filter(|dimension| *dimension <= crate::MAX_LOOP * 3)
    {
        let x = &cube[..dimension];
        for mapping in [
            ParameterizationMapping::Linear,
            ParameterizationMapping::Log,
            ParameterizationMapping::Power,
        ] {
            let settings = ParameterizationSettings {
                mode: ParameterizationMode::HyperSpherical,
                mapping,
                b: 0.3,
                power: 1.7,
                ..Default::default()
            };
            let (momenta, jacobian) = global_parameterize(x, e_cm, &settings);
            // Forward/inverse agreement alone misses a shared Jacobian error.
            // Differentiate the actual Cartesian map independently instead.
            let mut derivatives = vec![Complex::new(F(0.0), F(0.0)); dimension * dimension];
            for column in 0..dimension {
                let mut low = x.to_vec();
                let mut high = x.to_vec();
                low[column] -= step;
                high[column] += step;
                let low = global_parameterize(&low, e_cm, &settings).0;
                let high = global_parameterize(&high, e_cm, &settings).0;
                for (row, (high, low)) in high
                    .into_iter()
                    .flatten()
                    .zip(low.into_iter().flatten())
                    .enumerate()
                {
                    derivatives[row * dimension + column].re = (high - low) / (F(2.0) * step);
                }
            }
            let numeric_jacobian = determinant(&derivatives, dimension).re.abs();
            assert_approx_eq(&(numeric_jacobian / jacobian), &F(1.0), &F(1.0e-8));

            let momenta = momenta
                .into_iter()
                .map(|p| ThreeMomentum::new(p[0], p[1], p[2]))
                .collect_vec();
            let (roundtrip, inverse_jacobian) = global_inv_parameterize(&momenta, e_cm, &settings);
            for (expected, actual) in x.iter().zip(roundtrip.iter()) {
                assert_approx_eq(expected, actual, &F(1.0e-13));
            }
            assert_approx_eq(&(jacobian * inverse_jacobian), &F(1.0), &F(1.0e-12));
        }
    }
}

#[test]
fn test_relative_spherical_inv_param() {
    let x = [F(0.17), F(0.23), F(0.31), F(0.43), F(0.59), F(0.71)];
    let e_cm = F(173.0);
    let param_settings = ParameterizationSettings {
        mode: ParameterizationMode::RelativeSpherical,
        ..Default::default()
    };

    let (momenta, jac_1) = global_parameterize(&x, e_cm, &param_settings);
    let actual_momenta = momenta
        .iter()
        .map(|p| ThreeMomentum {
            px: p[0],
            py: p[1],
            pz: p[2],
        })
        .collect_vec();

    let (xs, jac_2) = global_inv_parameterize(&actual_momenta, e_cm, &param_settings);

    for i in 0..6 {
        assert_approx_eq(&x[i], &xs[i], &F(1.0e-14));
    }

    let prod = jac_1 * jac_2;
    assert_approx_eq(&prod, &F(1.0), &F(1.0e-14));
}

#[test]
fn test_spherical_common_radial_inv_param() {
    let x = [F(0.17), F(0.23), F(0.31), F(0.43), F(0.59), F(0.71)];
    let e_cm = F(173.0);
    let param_settings = ParameterizationSettings {
        mode: ParameterizationMode::SphericalCommonRadial,
        ..Default::default()
    };

    let (momenta, jac_1) = global_parameterize(&x, e_cm, &param_settings);
    let actual_momenta = momenta
        .iter()
        .map(|p| ThreeMomentum {
            px: p[0],
            py: p[1],
            pz: p[2],
        })
        .collect_vec();

    let (xs, jac_2) = global_inv_parameterize(&actual_momenta, e_cm, &param_settings);

    for i in 0..6 {
        assert_approx_eq(&x[i], &xs[i], &F(1.0e-14));
    }

    let prod = jac_1 * jac_2;
    assert_approx_eq(&prod, &F(1.0), &F(1.0e-14));
}

#[test]
fn test_spherical_common_radial_inv_param_general_loop_counts() {
    let e_cm = F(173.0);
    let xs_by_loop_count = [
        vec![F(0.17), F(0.31), F(0.43)],
        vec![F(0.17), F(0.23), F(0.31), F(0.43), F(0.59), F(0.71)],
        vec![
            F(0.17),
            F(0.23),
            F(0.41),
            F(0.31),
            F(0.43),
            F(0.59),
            F(0.71),
            F(0.37),
            F(0.83),
        ],
        vec![
            F(0.17),
            F(0.23),
            F(0.41),
            F(0.29),
            F(0.31),
            F(0.43),
            F(0.59),
            F(0.71),
            F(0.37),
            F(0.83),
            F(0.19),
            F(0.67),
        ],
    ];
    let mappings = [
        ParameterizationMapping::Linear,
        ParameterizationMapping::Log,
        ParameterizationMapping::Power,
    ];

    for x in xs_by_loop_count {
        for mapping in &mappings {
            let param_settings = ParameterizationSettings {
                mode: ParameterizationMode::SphericalCommonRadial,
                mapping: mapping.clone(),
                power: 1.7,
                ..Default::default()
            };

            let (momenta, jac_1) = global_parameterize(&x, e_cm, &param_settings);
            let actual_momenta = momenta
                .iter()
                .map(|p| ThreeMomentum {
                    px: p[0],
                    py: p[1],
                    pz: p[2],
                })
                .collect_vec();

            let (xs, jac_2) = global_inv_parameterize(&actual_momenta, e_cm, &param_settings);

            for (expected, actual) in x.iter().zip(xs.iter()) {
                assert_approx_eq(expected, actual, &F(1.0e-13));
            }

            let prod = jac_1 * jac_2;
            assert_approx_eq(&prod, &F(1.0), &F(1.0e-12));
        }
    }
}

#[test]
fn test_spherical_common_radial_uses_lmb_ordered_stick_breaking() {
    let x = [
        F(0.17),
        F(0.23),
        F(0.41),
        F(0.31),
        F(0.43),
        F(0.59),
        F(0.71),
        F(0.37),
        F(0.83),
    ];
    let e_cm = F(173.0);
    let param_settings = ParameterizationSettings {
        mode: ParameterizationMode::SphericalCommonRadial,
        ..Default::default()
    };

    let (momenta, _) = global_parameterize(&x, e_cm, &param_settings);
    let radii = momenta
        .iter()
        .map(|p| (p[0].square() + p[1].square() + p[2].square()).sqrt())
        .collect_vec();
    let radius = radii.iter().fold(F(0.0), |acc, radius_i| acc + radius_i);

    let actual_first_fraction = radii[0] / radius;
    let actual_second_fraction = radii[1] / radius;
    let actual_third_fraction = radii[2] / radius;
    let expected_first_fraction = x[1];
    let expected_second_fraction = (F(1.0) - x[1]) * x[2];
    let expected_third_fraction = (F(1.0) - x[1]) * (F(1.0) - x[2]);

    assert_approx_eq(
        &actual_first_fraction,
        &expected_first_fraction,
        &F(1.0e-14),
    );
    assert_approx_eq(
        &actual_second_fraction,
        &expected_second_fraction,
        &F(1.0e-14),
    );
    assert_approx_eq(
        &actual_third_fraction,
        &expected_third_fraction,
        &F(1.0e-14),
    );
}
