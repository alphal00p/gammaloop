mod test_utils;
use vakint::{
    AlphaLoopOptions, EvaluationMethod, EvaluationOrder, FMFTOptions, LoopNormalizationFactor,
    MATADOptions,
};

use std::vec;

use log::debug;
use std::collections::HashMap;
use symbolica::{
    atom::{Atom, AtomCore},
    domains::rational::Rational,
};
use test_utils::{compare_numerical_output, compare_output, get_vakint};
use vakint::{Vakint, VakintSettings};

use crate::test_utils::{
    RustRedParityPolicy, TensorPrepass, analytic_matad_rustred_lanes,
    compare_vakint_evaluation_vs_reference,
    compare_vakint_evaluation_vs_reference_with_finite_digits,
    compare_vakint_evaluations_vs_reference,
};
use vakint::vakint_parse;

const N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS: u32 = 32;
// FMFT's four-loop PR9d and PR11d epsilon^0 table entries carry 28 and 26 digits
// (fmft_numerics.rs); tracked evaluation certifies 24. The poles of these
// integrals are compared to N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS digits and
// only their epsilon^0 coefficient to the 24 digits the tables support.
const N_DIGITS_FMFT_FOUR_LOOP_TABLES: u32 = 24;

enum ThreeLoopReferenceMode {
    Legacy(EvaluationOrder),
    RustRedNumericalParity,
}

#[allow(clippy::too_many_arguments)]
fn compare_three_loop_reference(
    mode: ThreeLoopReferenceMode,
    settings: VakintSettings,
    rustred_tensor_prepass: TensorPrepass,
    input: symbolica::atom::AtomView,
    numerical_masses: ahash::HashMap<String, symbolica::domains::float::Float>,
    numerical_external_momenta: ahash::HashMap<usize, vakint::Momentum>,
    expected_output: Vec<(i64, (String, String))>,
    precision: u32,
    max_pull: f64,
) {
    match mode {
        ThreeLoopReferenceMode::Legacy(evaluation_order) => {
            // Keep the pre-existing single-backend reference path while using
            // Vakint's explicit native FeynKit tensor prepass.
            compare_vakint_evaluation_vs_reference(
                settings,
                evaluation_order,
                input,
                numerical_masses,
                numerical_external_momenta,
                expected_output,
                precision,
                max_pull,
            );
        }
        ThreeLoopReferenceMode::RustRedNumericalParity => {
            compare_vakint_evaluations_vs_reference(
                settings,
                &analytic_matad_rustred_lanes(RustRedParityPolicy::NumericalOnly),
                rustred_tensor_prepass,
                input,
                numerical_masses,
                numerical_external_momenta,
                expected_output,
                precision,
                max_pull,
            );
        }
    }
}

#[test]
fn test_integrate_1l_a() {
    let mut vakint = get_vakint(VakintSettings {
        allow_unknown_integrals: false,
        use_dot_product_notation: true,
        mu_r_sq_symbol: format!("{}::mursq", vakint::NAMESPACE),
        integral_normalization_factor: vakint::LoopNormalizationFactor::MSbar,
        run_time_decimal_precision: 16,
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::AlphaLoop(AlphaLoopOptions {
            susbstitute_masters: false,
        })]),
        ..VakintSettings::default()
    });

    let mut integral = vakint
        .to_canonical(
            vakint_parse!(
                "(k(1,1)*k(1,2))*topo(\
                prop(1,edge(1,1),k(1),muvsq,1)\
            )"
            )
            .unwrap()
            .as_view(),
            true,
        )
        .unwrap();

    integral = vakint.tensor_reduce(integral.as_view()).unwrap();

    let evaluated_integral_res = vakint.evaluate_integral(integral.as_view());
    let evaluated_integral = evaluated_integral_res.unwrap();

    //let evaluated_integral = evaluated_integral_res.unwrap().expand();

    let mut targets: HashMap<Atom, Atom> = HashMap::default();

    // The common phase is Symbolica's exact imaginary unit, not a namespaced variable.
    let prefactor = Atom::i() * vakint_parse!("muvsq^2*g(1,2)/(64*𝜋^2)").unwrap();
    // For this positive mass-squared and renormalization-scale fixture, retain
    // the dimensionless scale-ratio logarithm in every Laurent coefficient.
    for (eps_term, target) in [
        ("ε^-1", "1"),
        ("1", "3/2-log(muvsq/mursq)"),
        (
            "ε",
            "7/4+𝜋^2/12-3/2*log(muvsq/mursq)+1/2*log(muvsq/mursq)^2",
        ),
        (
            "ε^2",
            "15/8+𝜋^2/8-z3/3-(7/4+𝜋^2/12)*log(muvsq/mursq)+3/4*log(muvsq/mursq)^2-1/6*log(muvsq/mursq)^3",
        ),
    ] {
        targets.insert(
            vakint_parse!(eps_term).unwrap(),
            &prefactor * vakint_parse!(target).unwrap(),
        );
    }
    for (v, c) in evaluated_integral
        .coefficient_list::<i8>(&[vakint_parse!("ε").unwrap()])
        .iter()
    {
        println!("{} -> {}", v, c.to_canonical_string());
        _ = compare_output(Ok(c.expand().as_view()), targets.get(v).unwrap().expand());
    }

    // Now let's re-evaluate but now substituting the masters with their numerical expressions so as to proceed with numerical comparisons.
    vakint.settings.evaluation_order =
        EvaluationOrder(vec![EvaluationMethod::AlphaLoop(AlphaLoopOptions {
            susbstitute_masters: true,
        })]);
    let evaluated_integral_res = vakint.evaluate_integral(integral.as_view());
    let evaluated_integral = evaluated_integral_res.unwrap();

    //debug!("Evaluated integral: {}", evaluated_integral);
    let mut params = HashMap::default();
    params.insert("muvsq".into(), vakint.settings.real_to_prec("1"));
    params.insert("mursq".into(), vakint.settings.real_to_prec("1"));

    //evaluated_integral = evaluated_integral.expand();

    let numerical_partial_eval = Vakint::partial_numerical_evaluation(
        &vakint.settings,
        evaluated_integral.as_view(),
        &params,
        &HashMap::default(),
        None,
    )
    .unwrap();
    // numerical_partial_eval = numerical_partial_eval.expand();

    // This test is too unstable as the printout at fixed precision is not accurate enough
    // let numerical_partial_eval_canonical_str = numerical_partial_eval.to_canonical_string();
    // assert_eq!(
    //     numerical_partial_eval_canonical_str,
    //     "-12.0696723514860*g(1,2)*ε^2*𝑖+-5.36845814123893*g(1,2)*𝑖+2.46740110027234*g(1,2)*ε^-1*𝑖+9.41170424471097*g(1,2)*ε*𝑖"
    // );
    let fractional_precision: Rational = (
        1,
        10_u64.pow((vakint.settings.run_time_decimal_precision - 4) as u32),
    )
        .into();
    // println!(
    //     "TARGET {}",
    //     numerical_partial_eval
    //         .rationalize_coefficients(&Fraction::from(
    //             0.1_f64.powi((vakint.settings.run_time_decimal_precision - 4) as i32)
    //         ))
    //         .to_canonical_string()
    // );
    assert_eq!(
        numerical_partial_eval.rationalize(&fractional_precision),
       vakint_parse!("62865𝑖/15436144*vakint::ε*vakint::g(1,2)+44525𝑖/10385624*vakint::ε^2*vakint::g(1,2)+34571𝑖/21836934*vakint::g(1,2)/vakint::ε+34571𝑖/14557956*vakint::g(1,2)").unwrap()
    );

    let prec: Rational = (
        1,
        10_u64.pow((vakint.settings.run_time_decimal_precision - 4) as u32),
    )
        .into();
    //println!("numerical_partial_eval=\n{}", numerical_partial_eval);
    _ = compare_output(
        Ok(numerical_partial_eval.rationalize(&prec).as_view()),
        vakint_parse!(
            format!(
                "2.374715241617292e-3`{prec}𝑖*g(1,2)\
             +4.072584448553507e-3`{prec}𝑖*ε*g(1,2)\
             +1.583143494411528e-3`{prec}𝑖*ε^-1*g(1,2)\
             +4.287176196638421e-3`{prec}𝑖*ε^2*g(1,2)",
                prec = vakint.settings.run_time_decimal_precision - 1
            )
            .as_str()
        )
        .unwrap()
        .rationalize(&prec),
    );

    params.insert("g(1,2)".into(), vakint.settings.real_to_prec("1"));
    let numerical_full_eval = Vakint::full_numerical_evaluation_without_error(
        &vakint.settings,
        evaluated_integral.as_view(),
        &params,
        &HashMap::default(),
        None,
    );
    let numerical_full_eval_ref = numerical_full_eval.as_ref();
    debug!(
        "Full eval (metric substituted with 1):\n{}",
        numerical_full_eval_ref.unwrap()
    );
    compare_numerical_output(
        numerical_full_eval_ref,
        vec![
            (-1, ("0.0".into(), "1.583143494411528e-3".into())),
            (0, ("0.0".into(), "2.374715241617292e-3".into())),
            (1, ("0.0".into(), "4.072584448553507e-3".into())),
            (2, ("0.0".into(), "4.287176196638421e-3".into())),
        ],
        vakint.settings.run_time_decimal_precision,
    );
}

#[test]
fn test_integrate_1l_simple() {
    #[rustfmt::skip]
    compare_vakint_evaluations_vs_reference(
        VakintSettings{number_of_terms_in_epsilon_expansion: 2, integral_normalization_factor: LoopNormalizationFactor::pySecDec,..VakintSettings::default()},
        &analytic_matad_rustred_lanes(RustRedParityPolicy::ExactMatadBasis),
        TensorPrepass::Skip,
        vakint_parse!(
            "( 1 )*topo(\
                prop(1,edge(1,1),k(1),muvsq,1)\
            )"
        )
        .unwrap()
        .as_view(),
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        HashMap::default(),
        vec![
            (-1, ("1.0".into(), "0.0".into()),),
            (0,  ("4.227843350984671393934879099176e-1".into(),  "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_1l_simple_squared_mass() {
    #[rustfmt::skip]
    compare_vakint_evaluations_vs_reference(
        VakintSettings{number_of_terms_in_epsilon_expansion: 2, integral_normalization_factor: LoopNormalizationFactor::pySecDec,..VakintSettings::default()},
        &analytic_matad_rustred_lanes(RustRedParityPolicy::ExactMatadBasis),
        TensorPrepass::Skip,
        vakint_parse!(
            "(  2*user_space::muv - user_space::muv^2 )*topo(\
                prop(1,edge(1,1),k(1),user_space::muv^2,1)\
            )"
        )
        .unwrap()
        .as_view(),
        test_utils::params_at_reference_point(&[("user_space::muv".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        HashMap::default(),
        vec![
            (-1, ("1.0".into(), "0.0".into()),),
            (0,  ("4.227843350984671393934879099176e-1".into(),  "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_1l_cross_product() {
    #[rustfmt::skip]
    compare_vakint_evaluations_vs_reference(
        VakintSettings{number_of_terms_in_epsilon_expansion: 5, integral_normalization_factor: LoopNormalizationFactor::MSbar,..VakintSettings::default()},
        &analytic_matad_rustred_lanes(RustRedParityPolicy::ExactMatadBasis),
        TensorPrepass::FeynKit,
        vakint_parse!(
            "(k(1,11)*p(1,11)*k(1,12)*p(1,12))*topo(\
                prop(1,edge(1,1),k(1),muvsq,2)\
            )"
        )
        .unwrap()
        .as_view(),
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=1)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-1, ("0.0".into(), "-9.892747067878755034798287150883e-3".into()),),
            (0,  ("0.0".into(),  "-9.892747067878755034798287150883e-3".into()),),
            (1,  ("0.0".into(), "-1.802920540121208908815751124632e-2".into()),),
            (2,  ("0.0".into(),  "-1.406532376649359143630292751833e-2".into()),),
            (3,  ("0.0".into(),  "-2.008809563968960604519605888938e-2".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_1l_cross_product_with_additional_symbols_numerator() {
    #[rustfmt::skip]
    compare_vakint_evaluations_vs_reference(
        VakintSettings{number_of_terms_in_epsilon_expansion: 5, integral_normalization_factor: LoopNormalizationFactor::MSbar,..VakintSettings::default()},
        &analytic_matad_rustred_lanes(RustRedParityPolicy::ExactMatadBasis),
        TensorPrepass::FeynKit,
        vakint_parse!(
            "(user_space::A*k(1,11)*p(1,11)*k(1,12)*p(1,12)+user_space::B)*topo(\
                prop(1,edge(1,1),k(1),muvsq,2)\
            )"
        )
        .unwrap()
        .as_view(),
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0), ("user_space::A".into(), 3.0), ("user_space::B".into(), 4.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=1)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-1, ("0.0".into(), "-4.347945293051822243424995650216e-3".into()),),
            (0,  ("0.0".into(), "-2.967824120363626510439486145265e-2".into()),),
            (1,  ("0.0".into(), "-3.325428287030293393113920040564e-2".into()),),
            (2,  ("0.0".into(), "-5.234545698561186456899262604538e-2".into()),),
            (3,  ("0.0".into(), "-4.484303004236669529365928448084e-2".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_1l_dot_product_external() {
    #[rustfmt::skip]
    compare_vakint_evaluations_vs_reference(
        VakintSettings{integral_normalization_factor: LoopNormalizationFactor::MSbar,..VakintSettings::default()},
        &analytic_matad_rustred_lanes(RustRedParityPolicy::ExactMatadBasis),
        TensorPrepass::FeynKit,
        vakint_parse!(
            "(k(1,1)*p(1,1)*k(1,2)*p(2,2))*topo(\
                prop(1,edge(1,1),k(1),muvsq,1)\
            )"
        )
        .unwrap()
        .as_view(),
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (17.0*((i+1) as f64), 4.0*((i+2) as f64), 3.0*((i+3) as f64), 12.0*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-1, ("0.0".into(), "-4.682938456469298873921803940225".into()),),
            (0,  ("0.0".into(),  "-7.024407684703948310882705910337".into()),),
            (1,  ("0.0".into(), "-12.04670479882127302936315689539".into()),),
            (2,  ("0.0".into(),  "-12.68146718965645007677038182264".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_2l() {
    #[rustfmt::skip]
    compare_vakint_evaluations_vs_reference(
        VakintSettings{integral_normalization_factor: LoopNormalizationFactor::MSbar,..VakintSettings::default()},
        &analytic_matad_rustred_lanes(RustRedParityPolicy::ExactMatadBasis),
        TensorPrepass::Skip,
        vakint_parse!(
            "(1)*topo(\
                prop(1,edge(1,2),k(1),muvsq,1)\
                *prop(2,edge(1,2),k(2),muvsq,1)\
                *prop(3,edge(2,1),k(1)+k(2),muvsq,1)\
            )"
        )
        .unwrap()
        .as_view(),
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=1)
            .map(|i| (i, (17.0*((i+1) as f64), 4.0*((i+2) as f64), 3.0*((i+3) as f64), 12.0*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-2, ("-6.015223977354102649894208945578e-5".into(), "0.0".into()),),
            (-1, ("-1.804567193206230794968262683673e-4".into(),  "0.0".into()),),
            (0,  ("-3.790208765869208760159732351246e-4".into(), "0.0".into()),),
            (1,  ("-9.708141619945564042866174113010e-4".into(),  "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_3l() {
    test_integrate_3l_with_mode(ThreeLoopReferenceMode::Legacy(
        EvaluationOrder::alphaloop_only(),
    ));
}

#[test]
fn rustred_numerical_parity_3l() {
    test_integrate_3l_with_mode(ThreeLoopReferenceMode::RustRedNumericalParity);
}

fn test_integrate_3l_with_mode(mode: ThreeLoopReferenceMode) {
    #[rustfmt::skip]
    compare_three_loop_reference(
        mode,
        VakintSettings{integral_normalization_factor: LoopNormalizationFactor::MSbar,..VakintSettings::default()},
        TensorPrepass::Skip,
        vakint_parse!(
            "(1)*topo(\
                 prop(1,edge(1,2),k(1),muvsq,1)\
                *prop(2,edge(2,3),k(2),muvsq,1)\
                *prop(3,edge(3,1),k(3),muvsq,1)\
                *prop(4,edge(1,4),k(3)-k(1),muvsq,1)\
                *prop(5,edge(2,4),k(1)-k(2),muvsq,1)\
                *prop(6,edge(3,4),k(2)-k(3),muvsq,1)\
            )"
        )
        .unwrap()
        .as_view(),
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=1)
            .map(|i| (i, (17.0*((i+1) as f64), 4.0*((i+2) as f64), 3.0*((i+3) as f64), 12.0*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-1, ("0.0".into(), "-6.105142965702799027412986390958e-7".into()),),
            ( 0, ("0.0".into(),  "2.548415539172476714996527540285e-6".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_3l_rank_4() {
    test_integrate_3l_rank_4_with_mode(ThreeLoopReferenceMode::Legacy(
        EvaluationOrder::alphaloop_only(),
    ));
}

#[test]
fn rustred_numerical_parity_3l_rank_4() {
    test_integrate_3l_rank_4_with_mode(ThreeLoopReferenceMode::RustRedNumericalParity);
}

fn test_integrate_3l_rank_4_with_mode(mode: ThreeLoopReferenceMode) {
    #[rustfmt::skip]
    compare_three_loop_reference(
        mode,
        VakintSettings{integral_normalization_factor: LoopNormalizationFactor::MSbar,..VakintSettings::default()},
        TensorPrepass::FeynKit,
        vakint_parse!(
            "(
                  k(1,11)*k(2,11)*k(1,22)*k(2,22)
                + p(1,11)*k(3,11)*k(3,22)*p(2,22)
                + p(1,11)*p(2,11)*(k(2,22)+k(1,22))*k(2,22)
             )
            *topo(\
                 prop(1,edge(1,2),k(1),muvsq,1)\
                *prop(2,edge(2,3),k(2),muvsq,1)\
                *prop(3,edge(3,1),k(3),muvsq,1)\
                *prop(4,edge(1,4),k(3)-k(1),muvsq,1)\
                *prop(5,edge(2,4),k(1)-k(2),muvsq,1)\
                *prop(6,edge(3,4),k(2)-k(3),muvsq,1)\
            )"
        ).unwrap().as_view(),
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 2.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (17.0*((i+1) as f64), 4.0*((i+2) as f64), 3.0*((i+3) as f64), 12.0*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-3, ("0.0".into(),  "1.314137110381316809259740852289e-3".into()),),
            (-2, ("0.0".into(),  "1.027363035879144648390245670512e-2".into()),),
            (-1, ("0.0".into(),  "4.561360375915191500552582268384e-2".into()),),
            ( 0, ("0.0".into(),  "1.409480043924165037345830826758e-1".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_3l_rank_4_additional_symbols_numerator() {
    test_integrate_3l_rank_4_additional_symbols_numerator_with_mode(
        ThreeLoopReferenceMode::Legacy(EvaluationOrder::alphaloop_only()),
    );
}

#[test]
fn rustred_numerical_parity_3l_rank_4_additional_symbols_numerator() {
    test_integrate_3l_rank_4_additional_symbols_numerator_with_mode(
        ThreeLoopReferenceMode::RustRedNumericalParity,
    );
}

fn test_integrate_3l_rank_4_additional_symbols_numerator_with_mode(mode: ThreeLoopReferenceMode) {
    #[rustfmt::skip]
    compare_three_loop_reference(
        mode,
        VakintSettings{integral_normalization_factor: LoopNormalizationFactor::MSbar,..VakintSettings::default()},
        TensorPrepass::FeynKit,
        vakint_parse!(
            "(
                  user_space::A*k(1,11)*k(2,11)*k(1,22)*k(2,22)
                + user_space::B*p(1,11)*k(3,11)*k(3,22)*p(2,22)
                + user_space::C*p(1,11)*p(2,11)*(k(2,22)+k(1,22))*k(2,22)
             )
            *topo(\
                 prop(1,edge(1,2),k(1),muvsq,1)\
                *prop(2,edge(2,3),k(2),muvsq,1)\
                *prop(3,edge(3,1),k(3),muvsq,1)\
                *prop(4,edge(1,4),k(3)-k(1),muvsq,1)\
                *prop(5,edge(2,4),k(1)-k(2),muvsq,1)\
                *prop(6,edge(3,4),k(2)-k(3),muvsq,1)\
            )"
        ).unwrap().as_view(),
        test_utils::params_at_reference_point(&[
            ("muvsq".into(), 1.0), ("mursq".into(), 2.0),
            ("user_space::A".into(), 5.0), ("user_space::B".into(), 7.0), ("user_space::C".into(), 11.0)
            ].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (17.0*((i+1) as f64), 4.0*((i+2) as f64), 3.0*((i+3) as f64), 12.0*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-3, ("0.0".into(),   "1.370681288615627774073730957852e-2".into()),),
            (-2, ("0.0".into(),   "1.068331591381801491615911929647e-1".into()),),
            (-1, ("0.0".into(),   "4.730917320481948967945496964352e-1".into()),),
            ( 0, ("0.0".into(),   "1.457780409165155417799457987928".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_3l_rank_4_matad() {
    test_integrate_3l_rank_4_matad_with_mode(ThreeLoopReferenceMode::Legacy(
        EvaluationOrder::matad_only(Some(MATADOptions {
            direct_numerical_substition: true,
            ..MATADOptions::default()
        })),
    ));
}

#[test]
fn rustred_numerical_parity_3l_rank_4_matad() {
    test_integrate_3l_rank_4_matad_with_mode(ThreeLoopReferenceMode::RustRedNumericalParity);
}

fn test_integrate_3l_rank_4_matad_with_mode(mode: ThreeLoopReferenceMode) {
    #[rustfmt::skip]
    compare_three_loop_reference(
        mode,
        VakintSettings{integral_normalization_factor: LoopNormalizationFactor::MSbar, number_of_terms_in_epsilon_expansion: 5,..VakintSettings::default()},
        TensorPrepass::FeynKit,
        vakint_parse!(
            "(
                  k(1,11)*k(2,11)*k(1,22)*k(2,22)
                + p(1,11)*k(3,11)*k(3,22)*p(2,22)
                + p(1,11)*p(2,11)*(k(2,22)+k(1,22))*k(2,22)
             )
            *topo(\
                 prop(1,edge(1,2),k(1),muvsq,1)\
                *prop(2,edge(2,3),k(2),muvsq,1)\
                *prop(3,edge(3,1),k(3),muvsq,1)\
                *prop(4,edge(1,4),k(3)-k(1),muvsq,1)\
                *prop(5,edge(2,4),k(1)-k(2),muvsq,1)\
                *prop(6,edge(3,4),k(2)-k(3),muvsq,1)\
            )"
        ).unwrap().as_view(),
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 2.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (17.0*((i+1) as f64), 4.0*((i+2) as f64), 3.0*((i+3) as f64), 12.0*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-3, ("0.0".into(),   "1.314137110381316809259740852289e-3".into()),),
            (-2, ("0.0".into(),   "1.027363035879144648390245670512e-2".into()),),
            (-1, ("0.0".into(),   "4.561360375915191500552582268384e-2".into()),),
            ( 0, ("0.0".into(),   "1.409480043924165037345830826758e-1".into()),),
            ( 1, ("0.0".into(),   "5.102719154490984941123728761288e-1".into()),),
            ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_3l_rank_4_matad_additional_symbols_numerator() {
    test_integrate_3l_rank_4_matad_additional_symbols_numerator_with_mode(
        ThreeLoopReferenceMode::Legacy(EvaluationOrder::matad_only(Some(MATADOptions {
            direct_numerical_substition: true,
            ..MATADOptions::default()
        }))),
    );
}

#[test]
fn rustred_numerical_parity_3l_rank_4_matad_additional_symbols_numerator() {
    test_integrate_3l_rank_4_matad_additional_symbols_numerator_with_mode(
        ThreeLoopReferenceMode::RustRedNumericalParity,
    );
}

fn test_integrate_3l_rank_4_matad_additional_symbols_numerator_with_mode(
    mode: ThreeLoopReferenceMode,
) {
    #[rustfmt::skip]
    compare_three_loop_reference(
        mode,
        VakintSettings{integral_normalization_factor: LoopNormalizationFactor::MSbar, number_of_terms_in_epsilon_expansion: 5,..VakintSettings::default()},
        TensorPrepass::FeynKit,
        vakint_parse!(
            "(
                  user_space::A*k(1,11)*k(2,11)*k(1,22)*k(2,22)
                + user_space::B*p(1,11)*k(3,11)*k(3,22)*p(2,22)
                + user_space::C*p(1,11)*p(2,11)*(k(2,22)+k(1,22))*k(2,22)
             )
            *topo(\
                 prop(1,edge(1,2),k(1),muvsq,1)\
                *prop(2,edge(2,3),k(2),muvsq,1)\
                *prop(3,edge(3,1),k(3),muvsq,1)\
                *prop(4,edge(1,4),k(3)-k(1),muvsq,1)\
                *prop(5,edge(2,4),k(1)-k(2),muvsq,1)\
                *prop(6,edge(3,4),k(2)-k(3),muvsq,1)\
            )"
        ).unwrap().as_view(),
        test_utils::params_at_reference_point(&[
            ("muvsq".into(), 1.0), ("mursq".into(), 2.0),
            ("user_space::A".into(), 5.0), ("user_space::B".into(), 7.0), ("user_space::C".into(), 11.0)
            ].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (17.0*((i+1) as f64), 4.0*((i+2) as f64), 3.0*((i+3) as f64), 12.0*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-3, ("0.0".into(),  "1.370681288615627774073730957852e-2".into()),),
            (-2, ("0.0".into(),  "1.068331591381801491615911929647e-1".into()),),
            (-1, ("0.0".into(),  "4.730917320481948967945496964352e-1".into()),),
            ( 0, ("0.0".into(),  "1.457780409165155417799457987928   ".into()),),
            ( 1, ( "0.0".into(), "5.282245494843259168589935087942   ".into()),),
            ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_3l_matad() {
    test_integrate_3l_matad_with_mode(ThreeLoopReferenceMode::Legacy(EvaluationOrder::matad_only(
        None,
    )));
}

#[test]
fn rustred_numerical_parity_3l_matad() {
    test_integrate_3l_matad_with_mode(ThreeLoopReferenceMode::RustRedNumericalParity);
}

fn test_integrate_3l_matad_with_mode(mode: ThreeLoopReferenceMode) {
    #[rustfmt::skip]
    compare_three_loop_reference(
        mode,
        VakintSettings{integral_normalization_factor: LoopNormalizationFactor::MSbar, number_of_terms_in_epsilon_expansion: 5,..VakintSettings::default()},
        TensorPrepass::Skip,
        vakint_parse!(
            "(1)*topo(\
                 prop(1,edge(1,2),k(1),muvsq,1)\
                *prop(2,edge(2,3),k(2),muvsq,1)\
                *prop(3,edge(3,1),k(3),muvsq,1)\
                *prop(4,edge(1,4),k(3)-k(1),muvsq,1)\
                *prop(5,edge(2,4),k(1)-k(2),muvsq,1)\
                *prop(6,edge(3,4),k(2)-k(3),muvsq,1)\
            )"
        )
        .unwrap()
        .as_view(),
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=1)
            .map(|i| (i, (17.0*((i+1) as f64), 4.0*((i+2) as f64), 3.0*((i+3) as f64), 12.0*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-1, ("0.0".into(),  "-6.105142965702799027412986390958e-7".into()),),
            ( 0, ("0.0".into(),  "2.548415539172476714996527540285e-6".into()),),
            ( 1, ("0.0".into(),  "-1.063440725963320582103097545956e-5".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_4l_h() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference(
        VakintSettings { integral_normalization_factor: LoopNormalizationFactor::MSbar, number_of_terms_in_epsilon_expansion: 5, run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "(1)*topo(\
                 prop(1,edge(5,1),k(1),muvsq,1)\
                *prop(2,edge(2,6),k(2),muvsq,1)\
                *prop(3,edge(6,5),k(3),muvsq,1)\
                *prop(4,edge(3,4),k(4),muvsq,1)\
                *prop(5,edge(4,5),k(1)-k(3),muvsq,1)\
                *prop(6,edge(6,3),k(2)-k(3),muvsq,1)\
                *prop(7,edge(4,1),k(3)-k(1)+k(4),muvsq,1)\
                *prop(8,edge(2,3),k(3)-k(2)+k(4),muvsq,1)\
                *prop(9,edge(1,2),k(3)+k(4),muvsq,1)\
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=1)
            .map(|i| (i, (17.0*((i+1) as f64), 4.0*((i+2) as f64), 3.0*((i+3) as f64), 12.0*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            // This does not have an analytical expression yet (FMFT not implemented yet)
            (0,  ("-2.169283452273432986058475530569e-9".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_4l_h_squared_mass() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference(
        VakintSettings { integral_normalization_factor: LoopNormalizationFactor::MSbar, number_of_terms_in_epsilon_expansion: 5, run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "( 2*user_space::muv - user_space::muv^2 )*topo(\
                 prop(1,edge(5,1),k(1),user_space::muv^2,1)\
                *prop(2,edge(2,6),k(2),user_space::muv^2,1)\
                *prop(3,edge(6,5),k(3),user_space::muv^2,1)\
                *prop(4,edge(3,4),k(4),user_space::muv^2,1)\
                *prop(5,edge(4,5),k(1)-k(3),user_space::muv^2,1)\
                *prop(6,edge(6,3),k(2)-k(3),user_space::muv^2,1)\
                *prop(7,edge(4,1),k(3)-k(1)+k(4),user_space::muv^2,1)\
                *prop(8,edge(2,3),k(3)-k(2)+k(4),user_space::muv^2,1)\
                *prop(9,edge(1,2),k(3)+k(4),user_space::muv^2,1)\
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("user_space::muv".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=1)
            .map(|i| (i, (17.0*((i+1) as f64), 4.0*((i+2) as f64), 3.0*((i+3) as f64), 12.0*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            // This does not have an analytical expression yet (FMFT not implemented yet)
            (0,  ("-2.169283452273432986058475530569e-9".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[test]
fn test_integrate_4l_h_rank_4() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference_with_finite_digits(
        VakintSettings { integral_normalization_factor: LoopNormalizationFactor::MSbar, number_of_terms_in_epsilon_expansion: 5, run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "(
                  k(1,11)*k(2,11)*k(1,22)*k(2,22)
                + p(1,11)*k(3,11)*k(3,22)*p(2,22)
                + p(1,11)*p(2,11)*(k(2,22)+k(1,22))*k(2,22)
             )*topo(\
                 prop(1,edge(5,1),k(1),muvsq,1)\
                *prop(2,edge(2,6),k(2),muvsq,1)\
                *prop(3,edge(6,5),k(3),muvsq,1)\
                *prop(4,edge(3,4),k(4),muvsq,1)\
                *prop(5,edge(4,5),k(1)-k(3),muvsq,1)\
                *prop(6,edge(6,3),k(2)-k(3),muvsq,1)\
                *prop(7,edge(4,1),k(3)-k(1)+k(4),muvsq,1)\
                *prop(8,edge(2,3),k(3)-k(2)+k(4),muvsq,1)\
                *prop(9,edge(1,2),k(3)+k(4),muvsq,1)\
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 3.0), ("mursq".into(), 5.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-4,  ("1.809145974886785501452557650622e-9".into(), "0.0".into()),),
            (-3,  ("1.862208677723707446525921998109e-8".into(), "0.0".into()),),
            (-2,  ("8.865577059648962609058045604434e-8".into(), "0.0".into()),),
            (-1,  ("4.064224364096375531168559391726e-7".into(), "0.0".into()),),
            ( 0,  ("1.849727263972748627996238794917e-6".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, N_DIGITS_FMFT_FOUR_LOOP_TABLES, 1.0
    );
}

#[test]
fn test_integrate_4l_h_rank_4_additional_symbols_numerator() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference_with_finite_digits(
        VakintSettings { integral_normalization_factor: LoopNormalizationFactor::MSbar, number_of_terms_in_epsilon_expansion: 5, run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "(
                  user_space::A*k(1,11)*k(2,11)*k(1,22)*k(2,22)
                + user_space::B*p(1,11)*k(3,11)*k(3,22)*p(2,22)
                + user_space::C*p(1,11)*p(2,11)*(k(2,22)+k(1,22))*k(2,22)
             )*topo(\
                 prop(1,edge(5,1),k(1),muvsq,1)\
                *prop(2,edge(2,6),k(2),muvsq,1)\
                *prop(3,edge(6,5),k(3),muvsq,1)\
                *prop(4,edge(3,4),k(4),muvsq,1)\
                *prop(5,edge(4,5),k(1)-k(3),muvsq,1)\
                *prop(6,edge(6,3),k(2)-k(3),muvsq,1)\
                *prop(7,edge(4,1),k(3)-k(1)+k(4),muvsq,1)\
                *prop(8,edge(2,3),k(3)-k(2)+k(4),muvsq,1)\
                *prop(9,edge(1,2),k(3)+k(4),muvsq,1)\
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 3.0), ("mursq".into(), 5.0), ("user_space::A".into(), 5.0), ("user_space::B".into(), 7.0), ("user_space::C".into(), 11.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-4,  ("9.045729874433927507262788253108e-9".into(), "0.0".into()),),
            (-3,  ("9.311043388618537232629609990544e-8".into(), "0.0".into()),),
            (-2,  ("3.740608759535330337057785114301e-7".into(), "0.0".into()),),
            (-1,  ("2.152059306128503126262830041472e-6".into(), "0.0".into()),),
            ( 0,  ("8.510243333620289320852541623753e-6".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, N_DIGITS_FMFT_FOUR_LOOP_TABLES, 1.0
    );
}

#[allow(non_snake_case)]
#[test]
fn test_integrate_4l_PR9d_from_H() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference_with_finite_digits(
        VakintSettings { integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD, number_of_terms_in_epsilon_expansion: 5,
            run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "( 1 )*topo(\
                 prop(1,edge(5,1),k(1),muvsq,1)\
                *prop(2,edge(2,6),k(2),muvsq,1)\
                *prop(3,edge(6,5),k(3),muvsq,0)\
                *prop(4,edge(3,4),k(4),muvsq,2)\
                *prop(5,edge(4,5),k(1)-k(3),muvsq,1)\
                *prop(6,edge(6,3),k(2)-k(3),muvsq,1)\
                *prop(7,edge(4,1),k(3)-k(1)+k(4),muvsq,1)\
                *prop(8,edge(2,3),k(3)-k(2)+k(4),muvsq,1)\
                *prop(9,edge(1,2),k(3)+k(4),muvsq,0)\
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-4,  ("8.333333333333333333333333333333e-2".into(), "0.0".into()),),
            (-3,  ("3.333333333333333333333333333333e-1".into(), "0.0".into()),),
            (-2,  ("-3.144646082033583725553786166618e-1".into(), "0.0".into()),),
            (-1,  ("5.421352941798334340259377610275".into(), "0.0".into()),),
            ( 0,  ("-28.31064373017674207211847384976".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, N_DIGITS_FMFT_FOUR_LOOP_TABLES, 1.0
    );
}

#[allow(non_snake_case)]
#[test]
fn test_integrate_4l_PR9d_from_X() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference_with_finite_digits(
        VakintSettings { integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD, number_of_terms_in_epsilon_expansion: 5,
            run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "( 1 )*topo(\
                prop(1,edge(5,1),k(1),muvsq,1)\
                *prop(2,edge(2,6),k(2),muvsq,1)\
                *prop(3,edge(6,5),k(3),muvsq,0)\
                *prop(4,edge(4,3),k(4),muvsq,2)\
                *prop(5,edge(3,5),k(1)-k(3),muvsq,1)\
                *prop(6,edge(6,4),k(2)-k(3),muvsq,1)\
                *prop(7,edge(3,2),k(3)-k(1)+k(4),muvsq,1)\
                *prop(8,edge(1,4),k(3)-k(2)+k(4),muvsq,1)\
                *prop(9,edge(2,1),k(3)-k(1)-k(2)+k(4),muvsq,0)\
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-4,  ("8.333333333333333333333333333333e-2".into(), "0.0".into()),),
            (-3,  ("3.333333333333333333333333333333e-1".into(), "0.0".into()),),
            (-2,  ("-3.144646082033583725553786166618e-1".into(), "0.0".into()),),
            (-1,  ("5.421352941798334340259377610275".into(), "0.0".into()),),
            ( 0,  ("-28.31064373017674207211847384976".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, N_DIGITS_FMFT_FOUR_LOOP_TABLES, 1.0
    );
}

#[allow(non_snake_case)]
#[test]
fn test_integrate_4l_PR9d_from_H_pinch() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference_with_finite_digits(
        VakintSettings { integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD, number_of_terms_in_epsilon_expansion: 5,
            run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "( 1 )*topo(\
                 prop(1,edge(5,2),k(1),muvsq,1)\
                *prop(2,edge(2,5),k(2),muvsq,1)\
                *prop(4,edge(3,4),k(3),muvsq,2)\
                *prop(5,edge(4,5),k(4),muvsq,1)\
                *prop(6,edge(5,3),k(4)+k(2)-k(1),muvsq,1)\
                *prop(7,edge(4,2),k(3)-k(4),muvsq,1)\
                *prop(8,edge(2,3),k(1)-k(2)+k(3)-k(4),muvsq,1)\
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-4,  ("8.333333333333333333333333333333e-2".into(), "0.0".into()),),
            (-3,  ("3.333333333333333333333333333333e-1".into(), "0.0".into()),),
            (-2,  ("-3.144646082033583725553786166618e-1".into(), "0.0".into()),),
            (-1,  ("5.421352941798334340259377610275".into(), "0.0".into()),),
            ( 0,  ("-28.31064373017674207211847384976".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, N_DIGITS_FMFT_FOUR_LOOP_TABLES, 1.0
    );
}

#[allow(non_snake_case)]
#[test]
fn test_integrate_4l_PR9d_from_FG() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference_with_finite_digits(
        VakintSettings { integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD, number_of_terms_in_epsilon_expansion: 5,
            run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "( 1 )*topo(\
                 prop(1,edge(5,3),k(1),muvsq,1)\
                *prop(2,edge(3,4),k(2),muvsq,2)\
                *prop(3,edge(4,5),k(3),muvsq,1)\
                *prop(4,edge(2,1),k(1)-k(3),muvsq,0)\
                *prop(5,edge(5,1),k(4),muvsq,1)\
                *prop(6,edge(4,2),k(2)-k(3),muvsq,1)\
                *prop(7,edge(1,5),k(1)-k(3)+k(4),muvsq,1)\
                *prop(8,edge(3,2),k(1)-k(2),muvsq,1)\
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-4,  ("8.333333333333333333333333333333e-2".into(), "0.0".into()),),
            (-3,  ("3.333333333333333333333333333333e-1".into(), "0.0".into()),),
            (-2,  ("-3.144646082033583725553786166618e-1".into(), "0.0".into()),),
            (-1,  ("5.421352941798334340259377610275".into(), "0.0".into()),),
            ( 0,  ("-28.31064373017674207211847384976".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, N_DIGITS_FMFT_FOUR_LOOP_TABLES, 1.0
    );
}

#[allow(non_snake_case)]
#[test]
fn test_integrate_4l_PR9d_from_FG_pinch() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference_with_finite_digits(
        VakintSettings { integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD, number_of_terms_in_epsilon_expansion: 5,
                         run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "( 1 )*topo(\
                 prop(1,edge(5,3),k(1),muvsq,1)\
                *prop(2,edge(3,4),k(2),muvsq,2)\
                *prop(3,edge(4,5),k(3),muvsq,1)\
                *prop(5,edge(5,1),k(4),muvsq,1)\
                *prop(6,edge(4,1),k(2)-k(3),muvsq,1)\
                *prop(7,edge(1,5),k(1)-k(3)+k(4),muvsq,1)\
                *prop(8,edge(3,1),k(1)-k(2),muvsq,1)\
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-4,  ("8.333333333333333333333333333333e-2".into(), "0.0".into()),),
            (-3,  ("3.333333333333333333333333333333e-1".into(), "0.0".into()),),
            (-2,  ("-3.144646082033583725553786166618e-1".into(), "0.0".into()),),
            (-1,  ("5.421352941798334340259377610275".into(), "0.0".into()),),
            ( 0,  ("-28.31064373017674207211847384976".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, N_DIGITS_FMFT_FOUR_LOOP_TABLES, 1.0
    );
}

#[allow(non_snake_case)]
#[test]
fn test_integrate_4l_PR11d() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference_with_finite_digits(
        VakintSettings { number_of_terms_in_epsilon_expansion: 5, run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "( 1 )*topo(\
                 prop(1,edge(1,2),k(1),muvsq,2)\
                *prop(2,edge(2,5),k(2),muvsq,1)\
                *prop(3,edge(3,4),k(3),muvsq,1)\
                *prop(4,edge(4,5),k(4),muvsq,1)\
                *prop(5,edge(2,3),k(1)-k(2),muvsq,1)\
                *prop(6,edge(4,1),k(3)-k(4),muvsq,1)\
                *prop(7,edge(5,3),k(2)+k(3)-k(1),muvsq,1)\
                *prop(8,edge(1,5),k(3)-k(4)-k(1),muvsq,1)\
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (0,  ("-2.906486288643112641819206002127".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, N_DIGITS_FMFT_FOUR_LOOP_TABLES, 1.0
    );
}

#[allow(non_snake_case)]
#[test]
fn test_integrate_4l_clover() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference(
        VakintSettings {
            integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD,
            number_of_terms_in_epsilon_expansion: 5, run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "( 1 )*topo(
                prop(1, edge(1, 1), k(1), muvsq, 1)*\
                prop(2, edge(1, 1), k(2), muvsq, 1)*\
                prop(3, edge(1, 1), k(3), muvsq, 1)*\
                prop(4, edge(1, 1), k(4), muvsq, 1)
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 1.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-4,  ("1.000000000000000000000000000000".into(), "0.0".into()),),
            (-3,  ("4.000000000000000000000000000000".into(), "0.0".into()),),
            (-2,  ("13.28986813369645287294483033329".into(), "0.0".into()),),
            (-1,  ("31.55672999723968577791300378449".into(), "0.0".into()),),
            (0,   ("67.98165058904685502307905531744".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[allow(non_snake_case)]
#[test]
fn test_integrate_4l_clover_with_non_unit_scales() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference(
        VakintSettings { number_of_terms_in_epsilon_expansion: 5, run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "( 1 )*topo(
                prop(1, edge(1, 1), k(1), muvsq, 1)*\
                prop(2, edge(1, 1), k(2), muvsq, 1)*\
                prop(3, edge(1, 1), k(3), muvsq, 1)*\
                prop(4, edge(1, 1), k(4), muvsq, 1)
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 3.0), ("mursq".into(), 7.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-4,  ("81.00000000000000000000000000000".into(), "0.0".into()),),
            (-3,  ("-218.9682569565641868485693739496".into(), "0.0".into()),),
            (-2,  ("724.4490568207455247307151297051".into(), "0.0".into()),),
            (-1,  ("-1446.834846767122729283863130264".into(), "0.0".into()),),
            (0,   ("3106.843653546628093141699453745".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[allow(non_snake_case)]
#[test]
fn test_integrate_4l_dotted_clover() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference(
        VakintSettings { number_of_terms_in_epsilon_expansion: 5, run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "( 1 )*topo(
                prop(1, edge(1, 1), k(1), muvsq, 2)*\
                prop(2, edge(1, 1), k(2), muvsq, 1)*\
                prop(3, edge(1, 1), k(3), muvsq, 1)*\
                prop(4, edge(1, 1), k(4), muvsq, 1)
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 3.0), ("mursq".into(), 1.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-4,  ("27.00000000000000000000000000000".into(), "0.0".into()),),
            (-3,  ("-99.98941898552139561618979131653".into(), "0.0".into()),),
            (-2,  ("314.4724379257699038597615012182".into(), "0.0".into()),),
            (-1,  ("-723.7613011959560846715260866565".into(), "0.0".into()),),
            (0,   ("1517.892833437916940808520861336".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[allow(non_snake_case)]
#[test]
fn test_integrate_4l_clover_with_numerator() {
    #[rustfmt::skip]
    compare_vakint_evaluation_vs_reference(
        VakintSettings {
            number_of_terms_in_epsilon_expansion: 5,
            run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS,
            integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD,
            ..VakintSettings::default() },
        EvaluationOrder(vec![EvaluationMethod::FMFT(FMFTOptions {..FMFTOptions::default()} )]),
        vakint_parse!(
            "(
                  user_space::A * k(1,11)*k(2,11)*k(1,22)*k(2,22)
                + user_space::B * p(1,11)*k(3,11)*k(3,22)*p(2,22)
                + user_space::C * p(1,11)*p(2,11)*(k(2,22)+k(1,22))*k(2,22)
             )*topo(
                prop(1, edge(1, 1), k(1), muvsq, 2)*\
                prop(2, edge(1, 1), k(2), muvsq, 1)*\
                prop(3, edge(1, 1), k(3), muvsq, 1)*\
                prop(4, edge(1, 1), k(4), muvsq, 1)
            )"
        ).unwrap().as_view(),
        // Masses chosen equal on purpose here so as to have a reliable target analytical result
        test_utils::params_at_reference_point(&[("muvsq".into(), 0.3), ("mursq".into(), 0.7), ("user_space::A".into(), 3.0), ("user_space::B".into(), 4.0), ("user_space::C".into(), 5.0)].iter().cloned().collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        test_utils::externals_at_reference_point(
        &(1..=2)
            .map(|i| (i, (0.17*((i+1) as f64), 0.4*((i+2) as f64), 0.3*((i+3) as f64), 0.12*((i+4) as f64))))
            .collect(),
            N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS),
        vec![
            (-4,  ("-1.897149599999999855007182247846e-1".into(), "0.0".into()),),
            (-3,  ("-1.495259819655131009380566817668".into(), "0.0".into()),),
            (-2,  ("-6.805240907875078933713325181389".into(), "0.0".into()),),
            (-1,  ("-22.56027900679456203938234477552".into(), "0.0".into()),),
            (0,   ("-60.49337040949871593265194938449".into(), "0.0".into()),),
        ],
        N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS, 1.0
    );
}

#[allow(dead_code)]
fn run_integral_evaluation_analytic_tests() {
    test_integrate_1l_a();
    test_integrate_1l_simple();
    test_integrate_1l_simple_squared_mass();
    test_integrate_1l_cross_product();
    test_integrate_1l_cross_product_with_additional_symbols_numerator();
    test_integrate_1l_dot_product_external();
    test_integrate_2l();
    test_integrate_3l();
    test_integrate_3l_rank_4();
    test_integrate_3l_rank_4_additional_symbols_numerator();
    test_integrate_3l_rank_4_matad();
    test_integrate_3l_rank_4_matad_additional_symbols_numerator();
    test_integrate_3l_matad();
    test_integrate_4l_h();
    test_integrate_4l_h_squared_mass();
    test_integrate_4l_h_rank_4();
    test_integrate_4l_h_rank_4_additional_symbols_numerator();
    test_integrate_4l_PR9d_from_H();
    test_integrate_4l_PR9d_from_X();
    test_integrate_4l_PR9d_from_H_pinch();
    test_integrate_4l_PR9d_from_FG();
    test_integrate_4l_PR9d_from_FG_pinch();
    test_integrate_4l_PR11d();
    test_integrate_4l_clover();
    test_integrate_4l_clover_with_non_unit_scales();
    test_integrate_4l_dotted_clover();
    test_integrate_4l_clover_with_numerator();
}

// Upstream analytic-backend tests (alphal00p main).

#[test]
fn analytic_backends_preserve_coefficients_and_epsilon_pole_orders() {
    use symbolica::domains::float::{RealLike, SingleFloat};

    for evaluation_order in [
        EvaluationOrder::alphaloop_only(),
        EvaluationOrder::matad_only(None),
    ] {
        let vakint = get_vakint(VakintSettings {
            number_of_terms_in_epsilon_expansion: 2,
            use_dot_product_notation: false,
            integral_normalization_factor: LoopNormalizationFactor::pySecDec,
            evaluation_order,
            ..VakintSettings::default()
        });
        let left = vakint_parse!("(spectator_a+spectator_b)").unwrap();
        let right = vakint_parse!("(spectator_c+spectator_d)").unwrap();
        let integral = &left
            * &right
            * vakint_parse!("dot(p(1),p(1))*ε^-1*topo(prop(1,edge(1,1),k(1),muvsq,1))").unwrap();
        let evaluated = vakint.evaluate_integral(integral.as_view()).unwrap();
        assert!(
            !evaluated
                .get_all_symbols(true)
                .contains(&vakint::symbols::S.dot)
        );
        // Neither spectator binomial may be distributed by the backend or
        // by the epsilon series used after restoring its opaque coefficient.
        for factor in [&left, &right] {
            assert!(
                evaluated
                    .pattern_match(&factor.to_pattern(), None, None)
                    .next()
                    .is_some()
            );
        }
        let parameters = vakint.params_from_f64(&HashMap::from_iter([
            ("spectator_a".into(), 2.0),
            ("spectator_b".into(), 3.0),
            ("spectator_c".into(), 4.0),
            ("spectator_d".into(), 5.0),
            ("muvsq".into(), 1.0),
            ("mursq".into(), 1.0),
        ]));
        let (result, _) = vakint
            .numerical_evaluation(
                evaluated.as_view(),
                &parameters,
                &HashMap::default(),
                Some(&vakint.externals_from_f64(&HashMap::from_iter([(1, (1.0, 0.0, 0.0, 0.0))]))),
            )
            .unwrap();
        // I1 = 1/epsilon + (1-gamma_E) +
        // epsilon*(1-gamma_E+gamma_E^2/2+pi^2/12) in this normalization.
        // The coefficient's pole makes the last term necessary at finite order.
        let gamma = std::f64::consts::EULER_GAMMA;
        let coefficients = [
            1.0,
            1.0 - gamma,
            1.0 - gamma + gamma * gamma / 2.0 + std::f64::consts::PI.powi(2) / 12.0,
        ];
        // The Laurent value may omit or retain exact zero coefficients.
        for (power, value) in result.get_epsilon_coefficients() {
            assert!(
                value.is_zero() || (-2..=0).contains(&power),
                "unexpected coefficient at epsilon^{power}: {value}"
            );
        }
        for (power, coefficient) in (-2..=0).zip(coefficients) {
            let actual = result.get_epsilon_coefficient(power);
            assert!((actual.re.to_f64() - 45.0 * coefficient).abs() < 1e-11);
            assert!(actual.im.to_f64().abs() < 1e-11);
        }
    }
}

#[test]
fn analytic_backends_resolve_dimensional_prefactors_through_double_poles() {
    use symbolica::domains::float::{RealLike, SingleFloat};

    let gamma = std::f64::consts::EULER_GAMMA;
    let finite = 1.0 - gamma;
    let linear = finite + gamma * gamma / 2.0 + std::f64::consts::PI.powi(2) / 12.0;
    for evaluation_order in [
        EvaluationOrder::alphaloop_only(),
        EvaluationOrder::matad_only(None),
    ] {
        let vakint = get_vakint(VakintSettings {
            number_of_terms_in_epsilon_expansion: 2,
            evaluation_order,
            integral_normalization_factor: LoopNormalizationFactor::pySecDec,
            ..VakintSettings::default()
        });
        // These are the scalar remnants of completed d-dimensional traces
        // and projectors. Their epsilon dependence must multiply the integral
        // poles before extracting any requested coefficient.
        for (coefficient, expected) in [
            ("4-2*ε", vec![(-1, 4.0), (0, 4.0 * finite - 2.0)]),
            ("(4-2*ε)^-1", vec![(-1, 0.25), (0, finite / 4.0 + 0.125)]),
            (
                "(4-2*ε)^2/ε",
                vec![
                    (-2, 16.0),
                    (-1, 16.0 * finite - 16.0),
                    (0, 16.0 * linear - 16.0 * finite + 4.0),
                ],
            ),
            ("((4-2*ε)-4)^2/ε", vec![(0, 4.0)]),
        ] {
            let input = vakint_parse!(format!(
                "({coefficient})*topo(prop(1,edge(1,1),k(1),muvsq,1))"
            ))
            .unwrap();
            let evaluated = vakint.evaluate_integral(input.as_view()).unwrap();
            let parameters = vakint.params_from_f64(&HashMap::from_iter([
                ("muvsq".into(), 1.0),
                ("mursq".into(), 1.0),
            ]));
            let (result, _) = vakint
                .numerical_evaluation(evaluated.as_view(), &parameters, &HashMap::default(), None)
                .unwrap();
            // The Laurent value may omit or retain exact zero coefficients.
            for (power, value) in result.get_epsilon_coefficients() {
                assert!(
                    value.is_zero()
                        || expected
                            .iter()
                            .any(|(expected_power, _)| *expected_power == power),
                    "{coefficient}: unexpected coefficient at epsilon^{power}: {value}"
                );
            }
            for (power, expected) in expected {
                let actual = result.get_epsilon_coefficient(power);
                assert!(
                    (actual.re.to_f64() - expected).abs() < 1e-11,
                    "{coefficient}, epsilon^{power}"
                );
                assert!(actual.im.to_f64().abs() < 1e-11);
            }
        }
    }
}

#[test]
fn analytic_backends_account_for_normalization_and_nested_coefficient_poles() {
    use symbolica::domains::float::RealLike;

    for evaluation_order in [
        EvaluationOrder::alphaloop_only(),
        EvaluationOrder::matad_only(None),
    ] {
        for (n_loops, topology, cases) in [
            (
                1,
                "topo(I1L(muvsq,1))",
                vec![
                    ("eps^-1", "1", 1),
                    ("eps^-2", "1", 2),
                    ("eps^-1", "ε^-1", 2),
                    ("1", "ε^-2", 2),
                ],
            ),
            (
                2,
                "topo(I2L(muvsq,1,1,1))",
                vec![("eps^(1-n_loops)", "1", 1)],
            ),
        ] {
            let mut vakint = get_vakint(VakintSettings {
                number_of_terms_in_epsilon_expansion: 4,
                evaluation_order: evaluation_order.clone(),
                integral_normalization_factor: LoopNormalizationFactor::pySecDec,
                ..VakintSettings::default()
            });
            let input = vakint_parse!(topology).unwrap();
            let reference = vakint.evaluate_integral(input.as_view()).unwrap();
            let parameters = vakint.params_from_f64(&HashMap::from_iter([
                ("muvsq".into(), 1.0),
                ("mursq".into(), 1.0),
            ]));
            let (reference, _) = vakint
                .numerical_evaluation(reference.as_view(), &parameters, &HashMap::default(), None)
                .unwrap();
            for (normalization, coefficient, total_poles) in cases {
                vakint.settings.number_of_terms_in_epsilon_expansion = n_loops + 1;
                vakint.settings.integral_normalization_factor =
                    LoopNormalizationFactor::Custom(format!(
                        "({normalization})*({})",
                        LoopNormalizationFactor::pySecDec.to_expression()
                    ));
                let weighted = vakint_parse!(coefficient).unwrap() * &input;
                let evaluated = vakint.evaluate_integral(weighted.as_view()).unwrap();
                let (result, _) = vakint
                    .numerical_evaluation(
                        evaluated.as_view(),
                        &parameters,
                        &HashMap::default(),
                        None,
                    )
                    .unwrap();
                // A normalization pole and an already-integrated nested
                // coefficient pole have independent, additive order costs.
                for power in (-n_loops - total_poles)..=0 {
                    let actual = result.get_epsilon_coefficient(power);
                    let expected = reference.get_epsilon_coefficient(power + total_poles);
                    assert!(
                        (actual.re.to_f64() - expected.re.to_f64()).abs() < 1e-11,
                        "{n_loops} loops, {normalization}, {coefficient}, epsilon^{power}"
                    );
                    assert!((actual.im.to_f64() - expected.im.to_f64()).abs() < 1e-11);
                }
            }
        }
    }
}

#[test]
fn matad_six_term_tadpoles_match_schwinger_gamma_integrals() {
    use symbolica::domains::float::{RealLike, SingleFloat};

    // In the FMFT/MATAD measure, at M^2=mu_R^2=1,
    // T_n=(-1)^n*exp(gamma_E*eps)*Gamma(n-2+eps)/Gamma(n).
    // Write log(exp(gamma_E*eps)*Gamma(1+eps)) independently,
    // using zeta values rather than MATAD's Gamma/PolyGamma tables.
    let gamma = vakint_parse!(
        "exp(𝜋^2*ε^2/12
            -1.202056903159594285399738161511449990765*ε^3/3
            +𝜋^4*ε^4/360
            -1.036927755143369926331365486457034168057*ε^5/5)"
    )
    .unwrap();
    for project_onto_tensor_integrals in [true, false] {
        for (terms, input, loops, first_power, reference) in [
            (
                6,
                "topo(I1L(muvsq,4))",
                1,
                0,
                &gamma * vakint_parse!("(1+ε)/6").unwrap(),
            ),
            (
                6,
                "topo(prop(1,edge(1,1),k(1),muvsq,1)*prop(2,edge(1,1),k(2),muvsq,3))",
                2,
                -1,
                gamma.pow(2) * vakint_parse!("-1/(2*ε*(1-ε))").unwrap(),
            ),
            (
                6,
                "topo(prop(1,edge(1,1),k(1),muvsq,1)*prop(2,edge(1,1),k(2),muvsq,1))",
                2,
                -2,
                gamma.pow(2) * vakint_parse!("1/(ε^2*(1-ε)^2)").unwrap(),
            ),
            (
                6,
                "topo(prop(1,edge(1,1),k(1),muvsq,1)*prop(2,edge(1,1),k(2),muvsq,1)*prop(3,edge(1,1),k(3),muvsq,1))",
                3,
                -3,
                gamma.pow(3) * vakint_parse!("1/(ε^3*(1-ε)^3)").unwrap(),
            ),
            (
                5,
                "ε^-1*topo(I1L(muvsq,4))",
                1,
                -1,
                &gamma * vakint_parse!("(1+ε)/(6*ε)").unwrap(),
            ),
            (
                6,
                "dot(k(1),k(2))^2*topo(prop(1,edge(1,1),k(1),muvsq,2)*prop(2,edge(1,1),k(2),muvsq,2))",
                2,
                -2,
                // Angular averaging contributes 1/D, where D=4-2*eps.
                // Each radial integral is T_1+T_2 at unit squared mass.
                gamma.pow(2) * vakint_parse!("(2-ε)/(2*ε^2*(1-ε)^2)").unwrap(),
            ),
        ] {
            let vakint = get_vakint(VakintSettings {
                number_of_terms_in_epsilon_expansion: terms,
                project_onto_tensor_integrals,
                run_time_decimal_precision: N_DIGITS_ANLYTICAL_EVALUATION_FOR_TESTS,
                integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD,
                evaluation_order: EvaluationOrder::matad_only(None),
                ..VakintSettings::default()
            });
            let input = vakint_parse!(input).unwrap();
            let evaluated = vakint.evaluate(input.as_view()).unwrap();
            let last_power = terms - loops - 1;
            let reference = reference
                .series(
                    vakint::vakint_symbol!("ε"),
                    Atom::Zero,
                    Rational::from(last_power),
                )
                .unwrap()
                .to_atom();
            let parameters = vakint.params_from_f64(&HashMap::from_iter([
                ("muvsq".into(), 1.0),
                ("mursq".into(), 1.0),
            ]));
            let (actual, _) = vakint
                .numerical_evaluation(evaluated.as_view(), &parameters, &HashMap::default(), None)
                .unwrap();
            let (expected, _) = vakint
                .numerical_evaluation(reference.as_view(), &parameters, &HashMap::default(), None)
                .unwrap();
            for (power, value) in actual.get_epsilon_coefficients() {
                assert!(value.is_zero() || (first_power..=last_power).contains(&power));
            }
            for power in first_power..=last_power {
                let actual = actual.get_epsilon_coefficient(power);
                let expected = expected.get_epsilon_coefficient(power);
                assert!(
                    (actual.re.to_f64() - expected.re.to_f64()).abs() < 1e-11
                        && (actual.im.to_f64() - expected.im.to_f64()).abs() < 1e-11,
                    "project={project_onto_tensor_integrals}, epsilon^{power}, {input}: {actual} versus {expected}"
                );
            }
        }
    }
}

#[test]
fn analytic_backends_reject_unavailable_epsilon_depth() {
    for (normalization, coefficient, topology, terms) in [
        ("1", "ε^-5", "topo(I1L(muvsq,1))", 2),
        ("eps^-5", "1", "topo(I1L(muvsq,1))", 2),
        ("eps^(1-n_loops)", "1", "topo(I2L(muvsq,1,1,1))", 5),
        ("1", "1", "topo(I1L(muvsq,4))", 7),
        ("1", "1", "topo(I3L(muvsq,1,1,1,1,1,1))", 6),
    ] {
        let vakint = get_vakint(VakintSettings {
            number_of_terms_in_epsilon_expansion: terms,
            evaluation_order: EvaluationOrder::analytic_only(),
            integral_normalization_factor: LoopNormalizationFactor::Custom(normalization.into()),
            ..VakintSettings::default()
        });
        let input = vakint_parse!(format!("({coefficient})*({topology})")).unwrap();
        assert!(matches!(
            vakint.evaluate_integral(input.as_view()),
            Err(vakint::VakintError::NoEvaluationMethodFound(_, _))
        ));
    }
}

#[test]
fn partly_massless_sunsets_match_independent_gamma_integrals() {
    use symbolica::domains::float::RealLike;

    let vakint = get_vakint(VakintSettings {
        number_of_terms_in_epsilon_expansion: 4,
        integral_normalization_factor: LoopNormalizationFactor::pySecDec,
        evaluation_order: EvaluationOrder::matad_only(None),
        ..VakintSettings::default()
    });
    let tadpole = vakint
        .evaluate(
            vakint_parse!("topo(prop(1,edge(1,1),k(1),muvsq,2))")
                .unwrap()
                .as_view(),
        )
        .unwrap();
    // Independent Schwinger-parameter integration gives, at D=4-2*epsilon,
    // I_MM0(2,2,1)/T_2^2 = -epsilon^2/[x(1-epsilon)(1+2*epsilon)],
    // I_M00(3,1,1)/T_2^2 = -epsilon*Gamma(1-epsilon)*Gamma(1+2*epsilon)
    //                       /[2*x*(1-epsilon)*Gamma(1+epsilon)].
    // Here x=M^2; the common two-loop normalization cancels, and the minus
    // is the Wick factor for five denominators. The second Gamma ratio is
    // 1+pi^2*epsilon^2/3+O(epsilon^3), sufficient through O(epsilon).
    let parameters = vakint.params_from_f64(&HashMap::from_iter([
        ("muvsq".into(), 4.0),
        ("mursq".into(), 3.0),
    ]));
    for (family, powers, ratio, first_power) in [
        ("I2L_MM0", "2,2,1", "-ε^2/(muvsq*(1-ε)*(1+2*ε))", 0),
        ("I2L_M00", "3,1,1", "-ε*(1+𝜋^2*ε^2/3)/(2*muvsq*(1-ε))", -1),
    ] {
        let input = vakint_parse!(format!("topo({family}(muvsq,{powers}))")).unwrap();
        let actual = vakint.evaluate(input.as_view()).unwrap();
        let reference = (tadpole.pow(2) * vakint_parse!(ratio).unwrap())
            .series(vakint::vakint_symbol!("ε"), Atom::Zero, Rational::from(1))
            .unwrap()
            .to_atom();
        let (actual, _) = vakint
            .numerical_evaluation(actual.as_view(), &parameters, &HashMap::default(), None)
            .unwrap();
        let (reference, _) = vakint
            .numerical_evaluation(reference.as_view(), &parameters, &HashMap::default(), None)
            .unwrap();
        for power in -2..=1 {
            let actual = actual.get_epsilon_coefficient(power);
            let expected = reference.get_epsilon_coefficient(power);
            assert!(
                (actual.re.to_f64() - expected.re.to_f64()).abs() < 1e-11,
                "{family} differs at epsilon^{power}: {actual} versus {expected}"
            );
            assert!((actual.im.to_f64() - expected.im.to_f64()).abs() < 1e-11);
            if power < first_power {
                assert!(actual.re.to_f64().abs() < 1e-11 && actual.im.to_f64().abs() < 1e-11);
            }
        }
        let leading = actual.get_epsilon_coefficient(first_power);
        assert!(leading.re.to_f64().abs() + leading.im.to_f64().abs() > 1e-5);
    }
}

#[test]
fn partly_massless_sunset_scalar_products_obey_momentum_conservation() {
    let vakint = get_vakint(VakintSettings {
        number_of_terms_in_epsilon_expansion: 4,
        integral_normalization_factor: LoopNormalizationFactor::pySecDec,
        evaluation_order: EvaluationOrder::matad_only(None),
        ..VakintSettings::default()
    });
    for power in [1, 3] {
        let topology = vakint_parse!(format!(
            "topo(prop(1,edge(1,2),k(1),muvsq,{power})*\
             prop(2,edge(1,2),k(2),0,1)*\
             prop(3,edge(2,1),k(1)+k(2),0,1))"
        ))
        .unwrap();
        let square = vakint
            .evaluate((vakint_parse!("dot(k(1),k(1))").unwrap() * &topology).as_view())
            .unwrap();
        assert!(!square.is_zero(), "the massive-loop square must contribute");
        // Exchanging the two massless lines sends k2 -> -k1-k2.
        // Their products with k1 integrate to -k1^2/2; reversing that
        // orientation gives +k1^2/2. Cancelling a massless square is scaleless.
        for (numerator, sign) in [
            ("dot(k(1),k(2))", 1),
            ("-dot(k(1),k(1))-dot(k(1),k(2))", 1),
            ("dot(k(1),k(2))+dot(k(2),k(2))", 1),
            ("dot(k(1),k(1))+dot(k(1),k(2))", -1),
        ] {
            let actual = vakint
                .evaluate((vakint_parse!(numerator).unwrap() * &topology).as_view())
                .unwrap();
            let difference = &actual + Atom::num(sign) * &square / Atom::num(2);
            assert!(
                difference.expand().is_zero(),
                "M00 power {power}, numerator {numerator}: {difference}"
            );
        }
    }
}

#[test]
fn whole_numerator_and_projected_analytic_backends_have_identical_laurent_coefficients() {
    for evaluation_order in [
        EvaluationOrder::alphaloop_only(),
        EvaluationOrder::matad_only(None),
    ] {
        let mut vakint = get_vakint(VakintSettings {
            number_of_terms_in_epsilon_expansion: 2,
            evaluation_order,
            integral_normalization_factor: LoopNormalizationFactor::Custom(format!(
                "eps^-1*({})",
                LoopNormalizationFactor::pySecDec.to_expression()
            )),
            ..VakintSettings::default()
        });
        for coefficient in [
            "(1+2𝑖)*(user_space::a+user_space::b)*(4-2*ε)^2/ε",
            "-3*(user_space::a+user_space::b)/(4-2*ε)",
            "(4-2*ε-4)^2",
            "log(exp(user_space::z))",
            "log(user_space::z^2)",
            "exp(user_space::z)^user_space::a",
        ] {
            let input = vakint_parse!(format!("({coefficient})*topo(I1L(muvsq,1))")).unwrap();
            vakint.settings.project_onto_tensor_integrals = true;
            let projected = vakint.evaluate_integral(input.as_view()).unwrap();
            vakint.settings.project_onto_tensor_integrals = false;
            let whole = vakint.evaluate_integral(input.as_view()).unwrap();
            // Only the analytic UV numerator is expanded for this exact
            // comparison; no numerical absolute value can conceal a phase.
            assert!(
                (&whole - &projected).expand().is_zero(),
                "{coefficient}; whole={whole}; projected={projected}"
            );
        }
    }
}
