mod test_utils;

use std::collections::{BTreeSet, HashMap};
use symbolica::atom::{Atom, AtomCore};
use symbolica::domains::float::{Float, Real};
use test_utils::{
    RustRedParityPolicy, TensorPrepass, alphaloop_matad_rustred_lanes,
    analytic_matad_rustred_lanes, compare_evaluations,
};
use vakint::{
    EvaluationMethod, EvaluationOrder, MATADOptions, NumericalEvaluationResult,
    RustRedEvaluationOptions, TensorReductionMethod, Vakint, VakintSettings, params_from_f64,
    vakint_parse,
};

fn rustred_settings(substitute_masters: bool) -> VakintSettings {
    VakintSettings {
        form_exe_path: "/this/path/must/not/be/invoked/by/rustred-scalar".to_owned(),
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: if substitute_masters {
                    vakint::RustRedMasterMode::Numerical
                } else {
                    vakint::RustRedMasterMode::Retain
                },
            },
        )]),
        run_time_decimal_precision: 32,
        use_dot_product_notation: true,
        tensor_reduction_method: TensorReductionMethod::FeynKit,
        ..VakintSettings::default()
    }
}

fn matad_raw_settings() -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder::matad_only(Some(MATADOptions {
            expand_masters: false,
            ..MATADOptions::default()
        })),
        run_time_decimal_precision: 32,
        use_dot_product_notation: true,
        ..VakintSettings::default()
    }
}

fn matad_substituted_settings() -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder::matad_only(None),
        run_time_decimal_precision: 32,
        use_dot_product_notation: true,
        ..VakintSettings::default()
    }
}

fn assert_exactly_equal(left: Atom, right: Atom) {
    let difference = (left - right).together().expand();
    assert!(
        difference.is_zero(),
        "nonzero exact difference: {difference}"
    );
}

#[test]
fn acceptance_lane_policy_separates_exact_basis_from_numerical_parity() {
    for make_lanes in [alphaloop_matad_rustred_lanes, analytic_matad_rustred_lanes] {
        let exact = make_lanes(RustRedParityPolicy::ExactMatadBasis);
        let numerical = make_lanes(RustRedParityPolicy::NumericalOnly);

        assert_eq!(exact[0].rustred_parity(), None);
        assert_eq!(exact[1].rustred_parity(), None);
        assert_eq!(
            exact[2].rustred_parity(),
            Some(RustRedParityPolicy::ExactMatadBasis)
        );
        assert_eq!(
            numerical[2].rustred_parity(),
            Some(RustRedParityPolicy::NumericalOnly)
        );
        assert!(exact[2].forbids_form_after_prepass());
        assert!(numerical[2].forbids_form_after_prepass());
    }
}

#[test]
fn scalar_rustred_reduces_without_a_form_executable() {
    let vakint = Vakint::new().unwrap();
    let result = vakint
        .evaluate_integral(
            &rustred_settings(false),
            vakint_parse!("topo(I1L(muvsq,4))").unwrap().as_view(),
        )
        .unwrap();

    assert!(result.to_canonical_string().contains("RustRedMaster"));

    let settings = rustred_settings(false);
    let scalar_identities = [
        (
            vakint_parse!("dot(k(1),k(1))*topo(I1L(muvsq,2))").unwrap(),
            vakint_parse!("topo(I1L(muvsq,1))+muvsq*topo(I1L(muvsq,2))").unwrap(),
        ),
        (
            vakint_parse!("dot(k(1),k(2))*topo(I2L(muvsq,1,1,1))").unwrap(),
            vakint_parse!(
                "1/2*(\
                    topo(I2L(muvsq,1,1,0))\
                   -topo(I2L(muvsq,0,1,1))\
                   -topo(I2L(muvsq,1,0,1))\
                   -muvsq*topo(I2L(muvsq,1,1,1))\
                )"
            )
            .unwrap(),
        ),
    ];
    for (scalar_numerator, affine_expansion) in scalar_identities {
        let lowered = vakint
            .evaluate_integral(&settings, scalar_numerator.as_view())
            .unwrap();
        let expanded = vakint
            .evaluate_integral(&settings, affine_expansion.as_view())
            .unwrap();
        assert_exactly_equal(lowered, expanded);
    }
}

#[test]
fn scalar_rustred_matches_raw_matad_through_two_loops() {
    let vakint = Vakint::new().unwrap();
    let rustred = rustred_settings(false);
    let matad = matad_raw_settings();
    let mut inputs = (1..=6)
        .map(|power| vakint_parse!(format!("topo(I1L(muvsq,{power}))").as_str()).unwrap())
        .collect::<Vec<_>>();
    inputs.extend([
        vakint_parse!("topo(I2L(muvsq,1,1,1))").unwrap(),
        vakint_parse!("topo(I2L(muvsq,2,1,1))").unwrap(),
        vakint_parse!("topo(I2L(muvsq,1,2,1))").unwrap(),
        vakint_parse!("topo(I2L(muvsq,1,1,2))").unwrap(),
        vakint_parse!("topo(I2L(muvsq,2,2,1))").unwrap(),
        vakint_parse!("topo(I2L(muvsq,3,1,1))").unwrap(),
        vakint_parse!("topo(I2L(muvsq,-1,2,2))").unwrap(),
        vakint_parse!("topo(I2L(muvsq,0,1,1))").unwrap(),
        vakint_parse!("topo(I2L(muvsq,0,2,1))").unwrap(),
        vakint_parse!("topo(I2L(muvsq,2,0,1))").unwrap(),
        vakint_parse!("topo(I2L(muvsq,2,1,0))").unwrap(),
        vakint_parse!("topo(I2L_pinch_3(muvsq,1,1,0))").unwrap(),
        vakint_parse!("topo(I2L_pinch_3(muvsq,2,1,0))").unwrap(),
    ]);

    for input in inputs {
        let rustred_result = vakint.evaluate_integral(&rustred, input.as_view()).unwrap();
        let matad_result = vakint.evaluate_integral(&matad, input.as_view()).unwrap();
        assert_exactly_equal(
            test_utils::retained_masters_in_matad_basis(rustred_result, &rustred),
            matad_result,
        );
    }
}

#[test]
fn scalar_rustred_reuses_matcher_routing_and_preserves_spectators() {
    let vakint = Vakint::new().unwrap();
    let settings = rustred_settings(false);
    let equivalent_inputs = [
        (
            vakint_parse!(
                "7*user_space::c*topo(\
                    prop(77,edge(42,42),k(8),user_space::mass_squared,4)\
                )"
            )
            .unwrap(),
            vakint_parse!("7*user_space::c*topo(I1L(user_space::mass_squared,4))").unwrap(),
        ),
        (
            vakint_parse!(
                "user_space::c*topo(\
                    prop(55,edge(7,10),k(22),user_space::mass_squared,1)*\
                    prop(9,edge(7,10),k(11),user_space::mass_squared,2)*\
                    prop(33,edge(10,7),k(11)+k(22),user_space::mass_squared,1)\
                )"
            )
            .unwrap(),
            vakint_parse!("user_space::c*topo(I2L(user_space::mass_squared,2,1,1))").unwrap(),
        ),
        (
            vakint_parse!(
                "user_space::c*topo(\
                    prop(33,edge(10,10),k(22),user_space::mass_squared,2)*\
                    prop(55,edge(10,10),k(11),user_space::mass_squared,1)\
                )"
            )
            .unwrap(),
            vakint_parse!("user_space::c*topo(I2L_pinch_3(user_space::mass_squared,2,1,0))")
                .unwrap(),
        ),
    ];

    for (graph_input, short_input) in equivalent_inputs {
        let graph_result = vakint
            .evaluate_integral(&settings, graph_input.as_view())
            .unwrap();
        let short_result = vakint
            .evaluate_integral(&settings, short_input.as_view())
            .unwrap();
        assert_exactly_equal(graph_result, short_result);
    }
}

#[test]
fn scalar_rustred_accepts_literal_unit_mass_without_a_mass_symbol() {
    let vakint = Vakint::new().unwrap();
    let settings = rustred_settings(false);
    let cases = [
        (
            vakint_parse!("topo(I1L(1,4))").unwrap(),
            vakint_parse!("topo(I1L(user_space::mass_squared,4))").unwrap(),
        ),
        (
            vakint_parse!("topo(I2L(1,2,1,1))").unwrap(),
            vakint_parse!("topo(I2L(user_space::mass_squared,2,1,1))").unwrap(),
        ),
        (
            vakint_parse!("topo(I2L_pinch_3(1,2,1,0))").unwrap(),
            vakint_parse!("topo(I2L_pinch_3(user_space::mass_squared,2,1,0))").unwrap(),
        ),
    ];

    for (unit_mass, symbolic_mass) in cases {
        let unit_result = vakint
            .evaluate_integral(&settings, unit_mass.as_view())
            .unwrap();
        let symbolic_result = vakint
            .evaluate_integral(&settings, symbolic_mass.as_view())
            .unwrap()
            .replace(
                vakint_parse!("user_space::mass_squared")
                    .unwrap()
                    .to_pattern(),
            )
            .with(Atom::num(1).to_pattern());
        assert_exactly_equal(unit_result, symbolic_result);
    }

    let caller_m_result = vakint
        .evaluate_integral(
            &settings,
            vakint_parse!("topo(I1L(M,4))").unwrap().as_view(),
        )
        .unwrap();
    let reference = vakint
        .evaluate_integral(
            &settings,
            vakint_parse!("topo(I1L(user_space::mass_squared,4))")
                .unwrap()
                .as_view(),
        )
        .unwrap()
        .replace(
            vakint_parse!("user_space::mass_squared")
                .unwrap()
                .to_pattern(),
        )
        .with(vakint_parse!("M").unwrap().to_pattern());
    assert_exactly_equal(caller_m_result, reference);
}

#[test]
fn scalar_rustred_matches_substituted_matad_through_two_loops() {
    let vakint = Vakint::new().unwrap();
    let rustred = rustred_settings(true);
    let matad = matad_substituted_settings();
    let symbolic_matad = VakintSettings {
        evaluation_order: EvaluationOrder::matad_only(Some(MATADOptions {
            direct_numerical_substition: false,
            substitute_hpls: false,
            ..MATADOptions::default()
        })),
        ..matad.clone()
    };
    let parameter_values = HashMap::from([("muvsq".to_owned(), 1.0), ("mursq".to_owned(), 1.0)]);
    let rustred_parameters = vakint.params_from_f64(&rustred, &parameter_values);
    let matad_parameters = vakint.params_from_f64(&matad, &parameter_values);
    // Each input with the poles it must have, known independently of the
    // symbolic oracle: the one-loop tadpole of power one has a simple pole
    // (Gamma(-1+eps)), and the pinched sunrise factorizes into tadpoles of
    // powers two and one, with a double pole (Gamma(eps)*Gamma(-1+eps)). A
    // truncated oracle that loses such a pole fails this control instead of
    // reading the absent monomial as a proven zero.
    let inputs = [
        (vakint_parse!("topo(I1L(muvsq,1))").unwrap(), vec![-1]),
        (vakint_parse!("topo(I1L(muvsq,4))").unwrap(), vec![]),
        (vakint_parse!("topo(I2L(muvsq,2,2,1))").unwrap(), vec![]),
        (
            vakint_parse!("topo(I2L_pinch_3(muvsq,2,1,0))").unwrap(),
            vec![-2, -1],
        ),
    ];
    let epsilon = vakint_parse!(&matad.epsilon_symbol).unwrap();
    let absolute_threshold = Float::with_val(matad.get_binary_precision(), 1.0e-25);

    for (input, required_poles) in inputs {
        let rustred_result = vakint.evaluate_integral(&rustred, input.as_view()).unwrap();
        let matad_result = vakint.evaluate_integral(&matad, input.as_view()).unwrap();
        let (rustred_numerical, _) = Vakint::full_numerical_evaluation(
            &rustred,
            rustred_result.as_view(),
            &rustred_parameters,
            &HashMap::default(),
            None,
        )
        .unwrap();
        let (matad_numerical, _) = Vakint::full_numerical_evaluation(
            &matad,
            matad_result.as_view(),
            &matad_parameters,
            &HashMap::default(),
            None,
        )
        .unwrap();
        // An independent symbolic MATAD expression decides which poles are
        // identically zero and which are required, so that neither a
        // common-mode error nor a missing coefficient passes the comparison.
        let exact_oracle = vakint
            .evaluate_integral(&symbolic_matad, input.as_view())
            .unwrap();
        let exact_coefficients =
            exact_oracle.coefficient_list::<i32>(std::slice::from_ref(&epsilon));
        let exact_pole = |power: i64| {
            let monomial = epsilon.pow(Atom::num(power));
            exact_coefficients
                .iter()
                .find(|(candidate, _)| candidate == &monomial)
                .map(|(_, coefficient)| coefficient.expand().together())
                .unwrap_or(Atom::Zero)
        };
        for &power in &required_poles {
            assert!(
                !exact_pole(power).is_zero(),
                "{input}: the symbolic oracle lacks the required epsilon^{power} pole"
            );
            for (name, result) in [("RustRed", &rustred_numerical), ("MATAD", &matad_numerical)] {
                let value = result.get_epsilon_coefficient(power);
                assert!(
                    value.re.norm() >= absolute_threshold || value.im.norm() >= absolute_threshold,
                    "{input}: {name} lacks the required epsilon^{power} pole"
                );
            }
        }
        // At most two loops: every pole order through epsilon^-3 is examined,
        // whether or not a numerical result lists it.
        let poles = rustred_numerical
            .coefficients()
            .keys()
            .chain(matad_numerical.coefficients().keys())
            .copied()
            .chain(-3..0)
            .filter(|power| *power < 0)
            .collect::<BTreeSet<_>>();
        let mut proved_zero_poles = BTreeSet::new();
        for power in poles {
            if exact_pole(power).is_zero() {
                // Direct numerical MATAD can leave rounding residuals where
                // rational pole terms cancel. The pole is proven zero
                // symbolically; the same 1e-25 threshold applies absolutely.
                for result in [&rustred_numerical, &matad_numerical] {
                    let value = result.get_epsilon_coefficient(power);
                    assert!(
                        value.re.norm() < absolute_threshold
                            && value.im.norm() < absolute_threshold,
                        "{input}: proven-zero epsilon^{power} pole exceeds 1e-25"
                    );
                }
                proved_zero_poles.insert(power);
            } else {
                for (name, result) in [("RustRed", &rustred_numerical), ("MATAD", &matad_numerical)]
                {
                    assert!(
                        result.coefficients().contains_key(&power),
                        "{input}: {name} lacks the nonzero epsilon^{power} pole"
                    );
                }
            }
        }
        // Compare central values away from the poles proven identically zero
        // above; their absolute residuals were checked on the unmodified
        // numerical results.
        let compared_coefficients = |result: &NumericalEvaluationResult| {
            NumericalEvaluationResult::from_values(
                result
                    .get_epsilon_coefficients()
                    .into_iter()
                    .filter(|(power, _)| !proved_zero_poles.contains(power))
                    .collect(),
                result.requested_decimal_precision(),
            )
        };
        let (matches, detail) = compared_coefficients(&rustred_numerical).does_approx_match(
            &compared_coefficients(&matad_numerical),
            None,
            1.0e-25,
            0.0,
        );
        assert!(matches, "{input}: {detail}");
    }
}

#[test]
fn feynkit_tensor_then_rustred_scalar_never_needs_form() {
    let vakint = Vakint::new().unwrap();
    let settings = rustred_settings(false);
    assert_eq!(
        settings.tensor_reduction_method,
        TensorReductionMethod::FeynKit
    );

    let result = vakint
        .evaluate(
            &settings,
            vakint_parse!(
                "(k(1,1)*k(1,2)+k(1,3)*p(1,3))*topo(\
                    prop(1,edge(1,1),k(1),muvsq,1)\
                )"
            )
            .unwrap()
            .as_view(),
        )
        .unwrap();

    let rendered = result.to_canonical_string();
    assert!(
        rendered.contains("RustRedMaster"),
        "unexpected result: {rendered}"
    );
    assert!(!rendered.contains("topo("), "unreduced result: {rendered}");
}

#[test]
fn legacy_repeated_index_power_matches_explicit_dot_through_rustred() {
    let vakint = Vakint::new().unwrap();
    let settings = rustred_settings(false);
    let legacy = vakint_parse!(
        "((k(1,mu)*k(1,mu))^2)*topo(\
            prop(1,edge(1,1),k(1),muvsq,3)\
        )"
    )
    .unwrap();
    let explicit = vakint_parse!(
        "dot(k(1),k(1))^2*topo(\
            prop(1,edge(1,1),k(1),muvsq,3)\
        )"
    )
    .unwrap();

    let legacy_result = vakint.evaluate(&settings, legacy.as_view()).unwrap();
    let explicit_result = vakint.evaluate(&settings, explicit.as_view()).unwrap();
    assert_exactly_equal(legacy_result, explicit_result);
}

#[test]
fn feynkit_tensor_prepass_then_rustred_scalar_matches_matad() {
    let vakint = Vakint::new().unwrap();
    let rustred = rustred_settings(false);
    let matad = matad_raw_settings();
    let inputs = [
        vakint_parse!(
            "(k(1,1)*k(1,2)+k(1,3)*p(1,3))*topo(\
                prop(1,edge(1,1),k(1),muvsq,1)\
            )"
        )
        .unwrap(),
        vakint_parse!(
            "(k(1,11)*p(1,11)*k(1,12)*p(1,12))*topo(\
                prop(1,edge(1,1),k(1),muvsq,2)\
            )"
        )
        .unwrap(),
        vakint_parse!(
            "(user_space::A*k(1,11)*p(1,11)*k(1,12)*p(1,12)+user_space::B)*topo(\
                prop(1,edge(1,1),k(1),muvsq,2)\
            )"
        )
        .unwrap(),
        vakint_parse!(
            "(k(1,1)*p(1,1)*k(1,2)*p(2,2))*topo(\
                prop(1,edge(1,1),k(1),muvsq,1)\
            )"
        )
        .unwrap(),
        vakint_parse!(
            "(\
                k(1,11)*k(2,22)*k(1,11)*k(2,22)\
                +p(1,11)*k(1,11)*k(1,22)*p(1,22)\
                +p(1,11)*p(2,11)*k(2,22)*k(2,22)\
            )*topo(\
                prop(1,edge(1,2),k(1),muvsq,1)*\
                prop(2,edge(1,2),k(2),muvsq,1)*\
                prop(3,edge(2,1),k(1)+k(2),muvsq,1)\
            )"
        )
        .unwrap(),
        vakint_parse!(
            "k(11,mu)*k(22,nu)*topo(\
                prop(33,edge(10,10),k(22),muvsq,1)*\
                prop(55,edge(10,10),k(11),muvsq,1)\
            )"
        )
        .unwrap(),
    ];

    for input in inputs {
        let rustred_result = vakint.evaluate(&rustred, input.as_view()).unwrap();
        let matad_result = vakint.evaluate(&matad, input.as_view()).unwrap();
        assert_exactly_equal(
            test_utils::retained_masters_in_matad_basis(rustred_result, &rustred),
            matad_result,
        );
    }
}

#[derive(Clone, Copy)]
struct ActiveExactAcceptance {
    legacy_test: &'static str,
    rustred_driver: &'static str,
    concrete_inputs: usize,
    feynkit_prepass_inputs: usize,
    policy: RustRedParityPolicy,
}

const PYSECDEC_PEER_DRIVER: &str = "rustred_scalar_evaluation_tests::rustred_covers_applicable_pysecdec_peer_inputs_through_two_loops";

// Exhaustive single-common-mass AlphaLoop/MATAD acceptance inventory below
// K=6. Backend-specific duplicates and non-common-mass PySecDec cases are
// deliberately outside this scalar-reduction matrix.
const ACTIVE_EXACT_ACCEPTANCE: [ActiveExactAcceptance; 21] = [
    ActiveExactAcceptance {
        legacy_test: "integral_alphaloop_vs_matad_tests::test_integrate_1l_no_numerator",
        rustred_driver: "integral_alphaloop_vs_matad_tests::test_integrate_1l_no_numerator",
        concrete_inputs: 6,
        feynkit_prepass_inputs: 0,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_alphaloop_vs_matad_tests::test_integrate_1l_no_numerator_squared_mass",
        rustred_driver: "integral_alphaloop_vs_matad_tests::test_integrate_1l_no_numerator_squared_mass",
        concrete_inputs: 2,
        feynkit_prepass_inputs: 0,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_alphaloop_vs_matad_tests::test_integrate_2l_no_numerator",
        rustred_driver: "integral_alphaloop_vs_matad_tests::test_integrate_2l_no_numerator",
        concrete_inputs: 1,
        feynkit_prepass_inputs: 0,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_evaluation_analytic_tests::test_integrate_1l_a",
        rustred_driver: "integral_evaluation_analytic_tests::test_integrate_1l_a",
        concrete_inputs: 1,
        feynkit_prepass_inputs: 1,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_evaluation_analytic_tests::test_integrate_1l_simple",
        rustred_driver: "integral_evaluation_analytic_tests::test_integrate_1l_simple",
        concrete_inputs: 1,
        feynkit_prepass_inputs: 0,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_evaluation_analytic_tests::test_integrate_1l_simple_squared_mass",
        rustred_driver: "integral_evaluation_analytic_tests::test_integrate_1l_simple_squared_mass",
        concrete_inputs: 1,
        feynkit_prepass_inputs: 0,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_evaluation_analytic_tests::test_integrate_1l_cross_product",
        rustred_driver: "integral_evaluation_analytic_tests::test_integrate_1l_cross_product",
        concrete_inputs: 1,
        feynkit_prepass_inputs: 1,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_evaluation_analytic_tests::test_integrate_1l_cross_product_with_additional_symbols_numerator",
        rustred_driver: "integral_evaluation_analytic_tests::test_integrate_1l_cross_product_with_additional_symbols_numerator",
        concrete_inputs: 1,
        feynkit_prepass_inputs: 1,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_evaluation_analytic_tests::test_integrate_1l_dot_product_external",
        rustred_driver: "integral_evaluation_analytic_tests::test_integrate_1l_dot_product_external",
        concrete_inputs: 1,
        feynkit_prepass_inputs: 1,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_evaluation_analytic_tests::test_integrate_2l",
        rustred_driver: "integral_evaluation_analytic_tests::test_integrate_2l",
        concrete_inputs: 1,
        feynkit_prepass_inputs: 0,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_evaluation_freeform_tests::test_integrate_1l_decorated_indices_alphaloop",
        rustred_driver: "integral_evaluation_freeform_tests::test_integrate_1l_decorated_indices_alphaloop",
        concrete_inputs: 1,
        feynkit_prepass_inputs: 1,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_evaluation_freeform_tests::test_integrate_1l_decorated_indices_matad",
        rustred_driver: "integral_evaluation_freeform_tests::test_integrate_1l_decorated_indices_matad",
        concrete_inputs: 1,
        feynkit_prepass_inputs: 1,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_comparison_vs_pysecdec_tests::test_integrate_1l_pysecdec",
        rustred_driver: PYSECDEC_PEER_DRIVER,
        concrete_inputs: 1,
        feynkit_prepass_inputs: 0,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_comparison_vs_pysecdec_tests::test_integrate_1l_pysecdec_non_unit_mass",
        rustred_driver: PYSECDEC_PEER_DRIVER,
        concrete_inputs: 1,
        feynkit_prepass_inputs: 0,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_comparison_vs_pysecdec_tests::test_integrate_1l_pysecdec_non_unit_scale",
        rustred_driver: PYSECDEC_PEER_DRIVER,
        concrete_inputs: 1,
        feynkit_prepass_inputs: 0,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_comparison_vs_pysecdec_tests::test_integrate_1l_pysecdec_num_rank_two",
        rustred_driver: PYSECDEC_PEER_DRIVER,
        concrete_inputs: 1,
        feynkit_prepass_inputs: 1,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_comparison_vs_pysecdec_tests::test_integrate_1l_pysecdec_dot_product_external",
        rustred_driver: PYSECDEC_PEER_DRIVER,
        concrete_inputs: 1,
        feynkit_prepass_inputs: 1,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_comparison_vs_pysecdec_tests::test_integrate_2l_pysecdec",
        rustred_driver: PYSECDEC_PEER_DRIVER,
        concrete_inputs: 1,
        feynkit_prepass_inputs: 0,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_comparison_vs_pysecdec_tests::test_integrate_2l_pysecdec_pinched",
        rustred_driver: PYSECDEC_PEER_DRIVER,
        concrete_inputs: 1,
        feynkit_prepass_inputs: 0,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_comparison_vs_pysecdec_tests::test_integrate_2l_pysecdec_pinched_other_lmb",
        rustred_driver: PYSECDEC_PEER_DRIVER,
        concrete_inputs: 1,
        feynkit_prepass_inputs: 0,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
    ActiveExactAcceptance {
        legacy_test: "integral_comparison_vs_pysecdec_tests::test_integrate_2l_pysecdec_rank_four_num",
        rustred_driver: PYSECDEC_PEER_DRIVER,
        concrete_inputs: 1,
        feynkit_prepass_inputs: 1,
        policy: RustRedParityPolicy::ExactMatadBasis,
    },
];

fn acceptance_source(qualified_test: &str) -> &'static str {
    let (file, _) = qualified_test
        .split_once("::")
        .expect("acceptance inventory entries use file::function names");
    match file {
        "integral_alphaloop_vs_matad_tests" => {
            include_str!("integral_alphaloop_vs_matad_tests.rs")
        }
        "integral_comparison_vs_pysecdec_tests" => {
            include_str!("integral_comparison_vs_pysecdec_tests.rs")
        }
        "integral_evaluation_analytic_tests" => {
            include_str!("integral_evaluation_analytic_tests.rs")
        }
        "integral_evaluation_freeform_tests" => {
            include_str!("integral_evaluation_freeform_tests.rs")
        }
        "rustred_scalar_evaluation_tests" => include_str!("rustred_scalar_evaluation_tests.rs"),
        _ => panic!("unknown acceptance source {file}"),
    }
}

fn assert_inventory_function_exists(qualified_test: &str) {
    let (_, function) = qualified_test
        .split_once("::")
        .expect("acceptance inventory entries use file::function names");
    assert!(
        acceptance_source(qualified_test).contains(format!("fn {function}()").as_str()),
        "acceptance inventory function {qualified_test} is not executable"
    );
}

#[test]
fn active_exact_acceptance_inventory_is_exhaustive_and_live() {
    assert_eq!(ACTIVE_EXACT_ACCEPTANCE.len(), 21);
    assert_eq!(
        ACTIVE_EXACT_ACCEPTANCE
            .iter()
            .map(|case| case.concrete_inputs)
            .sum::<usize>(),
        27
    );
    assert_eq!(
        ACTIVE_EXACT_ACCEPTANCE
            .iter()
            .map(|case| case.feynkit_prepass_inputs)
            .sum::<usize>(),
        9
    );
    for case in ACTIVE_EXACT_ACCEPTANCE {
        assert!(case.concrete_inputs > 0);
        assert!(case.feynkit_prepass_inputs <= case.concrete_inputs);
        assert_eq!(case.policy, RustRedParityPolicy::ExactMatadBasis);
        assert_inventory_function_exists(case.legacy_test);
        assert_inventory_function_exists(case.rustred_driver);
    }
}

/// Always-run AlphaLoop/MATAD/RustRed coverage for the single-common-mass
/// one- and two-loop inputs whose historical tests use optional PySecDec.
///
/// The PySecDec comparisons remain untouched and optional. This peer matrix
/// ensures those inputs still exercise the strict FORM-free RustRed scalar
/// tail even on builders that do not have PySecDec installed.
#[test]
fn rustred_covers_applicable_pysecdec_peer_inputs_through_two_loops() {
    let cases = [
        (
            "integral_comparison_vs_pysecdec_tests::test_integrate_1l_pysecdec",
            vakint_parse!("topo(prop(1,edge(1,1),k(1),muvsq,1))").unwrap(),
            1.0,
            1.0,
            TensorPrepass::Skip,
        ),
        (
            "integral_comparison_vs_pysecdec_tests::test_integrate_1l_pysecdec_non_unit_mass",
            vakint_parse!("topo(prop(1,edge(1,1),k(1),muvsq,1))").unwrap(),
            2.0,
            1.0,
            TensorPrepass::Skip,
        ),
        (
            "integral_comparison_vs_pysecdec_tests::test_integrate_1l_pysecdec_non_unit_scale",
            vakint_parse!("topo(prop(1,edge(1,1),k(1),muvsq,1))").unwrap(),
            1.0,
            2.0,
            TensorPrepass::Skip,
        ),
        (
            "integral_comparison_vs_pysecdec_tests::test_integrate_1l_pysecdec_num_rank_two",
            vakint_parse!(
                "((k(1,33)*k(1,33))^2+k(1,55)*p(1,55))*\
                 topo(prop(1,edge(1,1),k(1),muvsq,1))"
            )
            .unwrap(),
            1.0,
            2.0,
            TensorPrepass::FeynKit,
        ),
        (
            "integral_comparison_vs_pysecdec_tests::test_integrate_1l_pysecdec_dot_product_external",
            vakint_parse!(
                "(k(1,1)*p(1,1)*k(1,2)*p(2,2))*\
                 topo(prop(1,edge(1,1),k(1),muvsq,1))"
            )
            .unwrap(),
            1.0,
            1.0,
            TensorPrepass::FeynKit,
        ),
        (
            "integral_comparison_vs_pysecdec_tests::test_integrate_2l_pysecdec",
            vakint_parse!(
                "topo(\
                    prop(1,edge(1,2),k(1),muvsq,1)*\
                    prop(2,edge(1,2),k(2),muvsq,1)*\
                    prop(3,edge(2,1),k(1)+k(2),muvsq,1)\
                )"
            )
            .unwrap(),
            1.0,
            2.0,
            TensorPrepass::Skip,
        ),
        (
            "integral_comparison_vs_pysecdec_tests::test_integrate_2l_pysecdec_pinched",
            vakint_parse!(
                "topo(\
                    prop(1,edge(1,1),k(1),muvsq,1)*\
                    prop(2,edge(1,1),k(2),muvsq,1)\
                )"
            )
            .unwrap(),
            1.0,
            1.0,
            TensorPrepass::Skip,
        ),
        (
            "integral_comparison_vs_pysecdec_tests::test_integrate_2l_pysecdec_pinched_other_lmb",
            vakint_parse!(
                "topo(\
                    prop(1,edge(1,1),k(1),muvsq,1)*\
                    prop(3,edge(1,1),k(1)+k(2),muvsq,1)\
                )"
            )
            .unwrap(),
            1.0,
            1.0,
            TensorPrepass::Skip,
        ),
        (
            "integral_comparison_vs_pysecdec_tests::test_integrate_2l_pysecdec_rank_four_num",
            vakint_parse!(
                "(\
                    k(1,11)*k(2,22)*k(1,11)*k(2,22)+\
                    p(1,11)*k(1,11)*k(1,22)*p(1,22)+\
                    p(1,11)*p(2,11)*k(2,22)*k(2,22)\
                )*topo(\
                    prop(1,edge(1,2),k(1),muvsq,1)*\
                    prop(2,edge(1,2),k(2),muvsq,1)*\
                    prop(3,edge(2,1),k(1)+k(2),muvsq,1)\
                )"
            )
            .unwrap(),
            1.0,
            2.0,
            TensorPrepass::FeynKit,
        ),
    ];
    for (legacy_test, input, mass_squared, renormalization_scale, tensor_prepass) in cases {
        let numerical_masses = params_from_f64(
            &[
                ("muvsq".to_owned(), mass_squared),
                ("mursq".to_owned(), renormalization_scale),
            ]
            .into_iter()
            .collect(),
            32,
        );
        let numerical_external_momenta = vakint::externals_from_f64(
            &(1..=2)
                .map(|index| {
                    (
                        index,
                        (
                            17.0 * ((index + 1) as f64),
                            4.0 * ((index + 2) as f64),
                            3.0 * ((index + 3) as f64),
                            12.0 * ((index + 4) as f64),
                        ),
                    )
                })
                .collect(),
            32,
        );
        compare_evaluations(
            VakintSettings {
                run_time_decimal_precision: 32,
                ..VakintSettings::default()
            },
            &alphaloop_matad_rustred_lanes(RustRedParityPolicy::ExactMatadBasis),
            tensor_prepass,
            input.as_view(),
            numerical_masses,
            numerical_external_momenta,
            1.0e-25,
            0.0,
            true,
        );
        eprintln!("covered RustRed peer input from {legacy_test}");
    }
}

#[derive(Clone, Copy)]
enum K6PeerSuite {
    AlphaLoopMatad,
    AnalyticMatad,
}

impl K6PeerSuite {
    fn lanes(self, parity: RustRedParityPolicy) -> [test_utils::EvaluationTestLane; 3] {
        match self {
            Self::AlphaLoopMatad => alphaloop_matad_rustred_lanes(parity),
            Self::AnalyticMatad => analytic_matad_rustred_lanes(parity),
        }
    }
}

#[derive(Clone, Copy)]
struct K6Acceptance {
    oracle_test: &'static str,
    rustred_fixture: &'static str,
    tensor_prepass: TensorPrepass,
    parity: RustRedParityPolicy,
    peer_suite: K6PeerSuite,
}

const K6_CORE_ACCEPTANCE: [K6Acceptance; 11] = [
    K6Acceptance {
        oracle_test: "integral_alphaloop_vs_matad_tests::test_integrate_3l_basketball_a",
        rustred_fixture: "integral_alphaloop_vs_matad_tests::rustred_numerical_parity_3l_basketball_a",
        tensor_prepass: TensorPrepass::FeynKit,
        parity: RustRedParityPolicy::NumericalOnly,
        peer_suite: K6PeerSuite::AlphaLoopMatad,
    },
    K6Acceptance {
        oracle_test: "integral_alphaloop_vs_matad_tests::test_integrate_3l_basketball_b",
        rustred_fixture: "integral_alphaloop_vs_matad_tests::rustred_numerical_parity_3l_basketball_b",
        tensor_prepass: TensorPrepass::FeynKit,
        parity: RustRedParityPolicy::NumericalOnly,
        peer_suite: K6PeerSuite::AlphaLoopMatad,
    },
    K6Acceptance {
        oracle_test: "integral_alphaloop_vs_matad_tests::test_integrate_3l_no_numerator",
        rustred_fixture: "integral_alphaloop_vs_matad_tests::rustred_numerical_parity_3l_no_numerator",
        tensor_prepass: TensorPrepass::Skip,
        parity: RustRedParityPolicy::NumericalOnly,
        peer_suite: K6PeerSuite::AlphaLoopMatad,
    },
    K6Acceptance {
        oracle_test: "integral_alphaloop_vs_matad_tests::test_integrate_3l_rank_4",
        rustred_fixture: "integral_alphaloop_vs_matad_tests::rustred_numerical_parity_3l_rank_4",
        tensor_prepass: TensorPrepass::FeynKit,
        parity: RustRedParityPolicy::NumericalOnly,
        peer_suite: K6PeerSuite::AlphaLoopMatad,
    },
    K6Acceptance {
        oracle_test: "integral_alphaloop_vs_matad_tests::test_integrate_3l_rank_4_different_scales",
        rustred_fixture: "integral_alphaloop_vs_matad_tests::rustred_numerical_parity_3l_rank_4_different_scales",
        tensor_prepass: TensorPrepass::FeynKit,
        parity: RustRedParityPolicy::NumericalOnly,
        peer_suite: K6PeerSuite::AlphaLoopMatad,
    },
    K6Acceptance {
        oracle_test: "integral_evaluation_analytic_tests::test_integrate_3l",
        rustred_fixture: "integral_evaluation_analytic_tests::rustred_numerical_parity_3l",
        tensor_prepass: TensorPrepass::Skip,
        parity: RustRedParityPolicy::NumericalOnly,
        peer_suite: K6PeerSuite::AnalyticMatad,
    },
    K6Acceptance {
        oracle_test: "integral_evaluation_analytic_tests::test_integrate_3l_rank_4",
        rustred_fixture: "integral_evaluation_analytic_tests::rustred_numerical_parity_3l_rank_4",
        tensor_prepass: TensorPrepass::FeynKit,
        parity: RustRedParityPolicy::NumericalOnly,
        peer_suite: K6PeerSuite::AnalyticMatad,
    },
    K6Acceptance {
        oracle_test: "integral_evaluation_analytic_tests::test_integrate_3l_rank_4_additional_symbols_numerator",
        rustred_fixture: "integral_evaluation_analytic_tests::rustred_numerical_parity_3l_rank_4_additional_symbols_numerator",
        tensor_prepass: TensorPrepass::FeynKit,
        parity: RustRedParityPolicy::NumericalOnly,
        peer_suite: K6PeerSuite::AnalyticMatad,
    },
    K6Acceptance {
        oracle_test: "integral_evaluation_analytic_tests::test_integrate_3l_rank_4_matad",
        rustred_fixture: "integral_evaluation_analytic_tests::rustred_numerical_parity_3l_rank_4_matad",
        tensor_prepass: TensorPrepass::FeynKit,
        parity: RustRedParityPolicy::NumericalOnly,
        peer_suite: K6PeerSuite::AnalyticMatad,
    },
    K6Acceptance {
        oracle_test: "integral_evaluation_analytic_tests::test_integrate_3l_rank_4_matad_additional_symbols_numerator",
        rustred_fixture: "integral_evaluation_analytic_tests::rustred_numerical_parity_3l_rank_4_matad_additional_symbols_numerator",
        tensor_prepass: TensorPrepass::FeynKit,
        parity: RustRedParityPolicy::NumericalOnly,
        peer_suite: K6PeerSuite::AnalyticMatad,
    },
    K6Acceptance {
        oracle_test: "integral_evaluation_analytic_tests::test_integrate_3l_matad",
        rustred_fixture: "integral_evaluation_analytic_tests::rustred_numerical_parity_3l_matad",
        tensor_prepass: TensorPrepass::Skip,
        parity: RustRedParityPolicy::NumericalOnly,
        peer_suite: K6PeerSuite::AnalyticMatad,
    },
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SupplementalThreeLoopRole {
    OptionalPySecDec,
    TopologyMatching,
    FrozenExperimentalTensorMode,
    MatadK6Oracle,
}

#[derive(Clone, Copy)]
struct SupplementalThreeLoopTest {
    test: &'static str,
    role: SupplementalThreeLoopRole,
}

// These are useful coverage, but they are not part of the 11-case gating
// AlphaLoop/MATAD numerical-parity matrix above. PySecDec remains non-gating;
// matching and tensor-mode tests exercise different layers; the MATAD records
// are offline closure diagnostics rather than RustRed acceptance.
const SUPPLEMENTAL_THREE_LOOP_TESTS: [SupplementalThreeLoopTest; 9] = [
    SupplementalThreeLoopTest {
        test: "integral_comparison_vs_pysecdec_tests::test_integrate_3l_pysecdec",
        role: SupplementalThreeLoopRole::OptionalPySecDec,
    },
    SupplementalThreeLoopTest {
        test: "integral_comparison_vs_pysecdec_tests::test_integrate_3l_rank_4",
        role: SupplementalThreeLoopRole::OptionalPySecDec,
    },
    SupplementalThreeLoopTest {
        test: "integral_comparison_vs_pysecdec_tests::test_integrate_3l_rank_4_matad",
        role: SupplementalThreeLoopRole::OptionalPySecDec,
    },
    SupplementalThreeLoopTest {
        test: "integral_evaluation_pysecdec_tests::test_integrate_3l_o_eps",
        role: SupplementalThreeLoopRole::OptionalPySecDec,
    },
    SupplementalThreeLoopTest {
        test: "input_matching_tests::test_3l_matching_with_zero_powers_in_short_form",
        role: SupplementalThreeLoopRole::TopologyMatching,
    },
    SupplementalThreeLoopTest {
        test: "tensor_reduction_mode_tests::rustred_projects_an_isp_completed_three_loop_pinch_without_form",
        role: SupplementalThreeLoopRole::FrozenExperimentalTensorMode,
    },
    SupplementalThreeLoopTest {
        test: "k6_matad_oracle_tests::matad_k6_exact_raw_master_records",
        role: SupplementalThreeLoopRole::MatadK6Oracle,
    },
    SupplementalThreeLoopTest {
        test: "k6_matad_oracle_tests::matad_k6_representative_laurent_records",
        role: SupplementalThreeLoopRole::MatadK6Oracle,
    },
    SupplementalThreeLoopTest {
        test: "k6_matad_oracle_tests::matad_k6_artifact_terminal_catalog_records",
        role: SupplementalThreeLoopRole::MatadK6Oracle,
    },
];

/// The five matcher-owned graph classes that one sector-complete K=6 artifact
/// must cover. This is deliberately typed separately from legacy test names so
/// a renamed test cannot silently erase a topology-class obligation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum K6MatcherClass {
    Parent,
    Pinch6,
    Pinch3And6,
    Pinch1And6,
    Pinch1And3And6,
}

impl K6MatcherClass {
    const ALL: [Self; 5] = [
        Self::Parent,
        Self::Pinch6,
        Self::Pinch3And6,
        Self::Pinch1And6,
        Self::Pinch1And3And6,
    ];

    fn short_head(self) -> &'static str {
        match self {
            Self::Parent => "I3L(",
            Self::Pinch6 => "I3L_pinch_6(",
            Self::Pinch3And6 => "I3L_pinch_3_6(",
            Self::Pinch1And6 => "I3L_pinch_1_6(",
            Self::Pinch1And3And6 => "I3L_pinch_1_3_6(",
        }
    }

    fn scalar_fixture(self) -> Atom {
        match self {
            Self::Parent => vakint_parse!("topo(I3L(muvsq,1,1,1,1,1,1))").unwrap(),
            Self::Pinch6 => vakint_parse!("topo(I3L_pinch_6(muvsq,1,1,1,1,1,0))").unwrap(),
            Self::Pinch3And6 => vakint_parse!("topo(I3L_pinch_3_6(muvsq,1,1,0,1,1,0))").unwrap(),
            Self::Pinch1And6 => vakint_parse!("topo(I3L_pinch_1_6(muvsq,0,1,1,1,1,0))").unwrap(),
            Self::Pinch1And3And6 => {
                vakint_parse!("topo(I3L_pinch_1_3_6(muvsq,0,1,0,1,1,0))").unwrap()
            }
        }
    }
}

#[test]
fn k6_fixtures_cover_all_registered_matcher_classes() {
    let vakint = Vakint::new().unwrap();
    let mut heads = BTreeSet::new();
    for matcher_class in K6MatcherClass::ALL {
        assert!(heads.insert(matcher_class.short_head()));
        let canonical = vakint
            .to_canonical(
                &VakintSettings::default(),
                matcher_class.scalar_fixture().as_view(),
                true,
            )
            .unwrap_or_else(|error| {
                panic!(
                    "registered matcher class {:?} rejected its fixture: {error}",
                    matcher_class
                )
            });
        assert!(
            canonical
                .to_canonical_string()
                .contains(matcher_class.short_head()),
            "fixture for {:?} routed to the wrong short class: {canonical}",
            matcher_class
        );
    }
    assert_eq!(heads.len(), 5);
}

fn run_k6_numerical_parity(matcher_class: K6MatcherClass) {
    let raw_masses = [("muvsq".to_owned(), 1.0), ("mursq".to_owned(), 1.0)]
        .into_iter()
        .collect::<ahash::HashMap<_, _>>();
    let numerical_masses = params_from_f64(&raw_masses, 32);
    compare_evaluations(
        VakintSettings {
            number_of_terms_in_epsilon_expansion: 4,
            run_time_decimal_precision: 32,
            ..VakintSettings::default()
        },
        &alphaloop_matad_rustred_lanes(RustRedParityPolicy::NumericalOnly),
        TensorPrepass::Skip,
        matcher_class.scalar_fixture().as_view(),
        numerical_masses,
        ahash::HashMap::default(),
        1.0e-25,
        0.0,
        true,
    );
}

macro_rules! k6_numerical_parity_test {
    ($name:ident, $matcher_class:expr) => {
        #[test]
        fn $name() {
            run_k6_numerical_parity($matcher_class);
        }
    };
}

k6_numerical_parity_test!(k6_numerical_parity_parent, K6MatcherClass::Parent);
k6_numerical_parity_test!(k6_numerical_parity_pinch_6, K6MatcherClass::Pinch6);
k6_numerical_parity_test!(k6_numerical_parity_pinch_3_6, K6MatcherClass::Pinch3And6);
k6_numerical_parity_test!(k6_numerical_parity_pinch_1_6, K6MatcherClass::Pinch1And6);
k6_numerical_parity_test!(
    k6_numerical_parity_pinch_1_3_6,
    K6MatcherClass::Pinch1And3And6
);

#[test]
fn k6_core_acceptance_inventory_is_live() {
    let oracle_names = K6_CORE_ACCEPTANCE
        .iter()
        .map(|case| case.oracle_test)
        .collect::<BTreeSet<_>>();
    let fixture_names = K6_CORE_ACCEPTANCE
        .iter()
        .map(|case| case.rustred_fixture)
        .collect::<BTreeSet<_>>();
    assert_eq!(oracle_names.len(), 11, "K6 oracle cases must remain unique");
    assert_eq!(
        fixture_names.len(),
        11,
        "K6 RustRed fixtures must remain unique"
    );
    assert!(
        K6_CORE_ACCEPTANCE
            .iter()
            .all(|case| case.parity == RustRedParityPolicy::NumericalOnly)
    );
    for case in K6_CORE_ACCEPTANCE {
        let lanes = case.peer_suite.lanes(case.parity);
        assert_eq!(
            lanes[2].rustred_parity(),
            Some(RustRedParityPolicy::NumericalOnly),
            "{} must be promoted as a numerical-only RustRed lane",
            case.rustred_fixture
        );
        assert!(lanes[2].forbids_form_after_prepass());

        assert_inventory_function_exists(case.oracle_test);
        assert_inventory_function_exists(case.rustred_fixture);
    }
    assert_eq!(
        K6_CORE_ACCEPTANCE
            .iter()
            .filter(|case| case.tensor_prepass == TensorPrepass::FeynKit)
            .count(),
        8
    );
    assert_eq!(
        oracle_names
            .iter()
            .filter(|name| name.starts_with("integral_alphaloop_vs_matad_tests::"))
            .count(),
        5
    );
    assert_eq!(
        oracle_names
            .iter()
            .filter(|name| name.starts_with("integral_evaluation_analytic_tests::"))
            .count(),
        6
    );

    let supplemental_names = SUPPLEMENTAL_THREE_LOOP_TESTS
        .iter()
        .map(|case| case.test)
        .collect::<BTreeSet<_>>();
    assert_eq!(supplemental_names.len(), 9);
    for (role, expected) in [
        (SupplementalThreeLoopRole::OptionalPySecDec, 4),
        (SupplementalThreeLoopRole::TopologyMatching, 1),
        (SupplementalThreeLoopRole::FrozenExperimentalTensorMode, 1),
        (SupplementalThreeLoopRole::MatadK6Oracle, 3),
    ] {
        assert_eq!(
            SUPPLEMENTAL_THREE_LOOP_TESTS
                .iter()
                .filter(|case| case.role == role)
                .count(),
            expected
        );
    }

    // This assertion deliberately flips with the shipped K=6 artifact and
    // adapter; the complete numerical peer inventory above is now live.
    let vakint = Vakint::new().unwrap();
    let result = vakint
        .evaluate_integral(
            &rustred_settings(false),
            vakint_parse!("topo(I3L(muvsq,1,1,1,1,1,1))")
                .unwrap()
                .as_view(),
        )
        .expect("the shipped K6 artifact must reduce its matched parent without FORM");
    assert!(
        !result.is_zero(),
        "the massive K6 parent is not a zero integral"
    );
}
