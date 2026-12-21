//! Regression tests of the evaluation boundaries: the numerical (PySecDec)
//! boundary without the external executable, method selection before and
//! after tensor projection, explicit bindings of the numerical evaluators and
//! the temporary symbols that are restored over a result.

use std::path::PathBuf;

use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::domains::float::{Complex, Float, RealLike, SingleFloat};

use crate::symbols::S;
use crate::utils::vakint_macros::{vk_parse, vk_symbol};
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, MATADOptions, Momentum,
    PySecDecOptions, RustRedEvaluationOptions, RustRedMasterMode, TensorReductionMethod, Vakint,
    VakintError, VakintSettings, VakintTerm,
};

type Parameters<T> = std::collections::HashMap<String, T, ahash::RandomState>;

fn complex_parameters(
    settings: &VakintSettings,
    values: &[(&str, f64, f64)],
) -> Parameters<Complex<Float>> {
    crate::params_from_complex_f64(
        &values
            .iter()
            .map(|(name, re, im)| (name.to_string(), Complex::new(*re, *im)))
            .collect(),
        settings.run_time_decimal_precision,
    )
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= tolerance * (1.0 + expected.abs()),
        "{what}: {actual} != {expected}"
    );
}

// ---------------------------------------------------------------------------
// The numerical boundary, with an offline stand-in for the PySecDec run
// ---------------------------------------------------------------------------

/// The raw coefficients of the unit-mass one-loop tadpole in PySecDec's
/// normalization, from `ε^-1`: residue one, finite part `1-γ` and the
/// order-ε term (as in the manual validation in
/// `tests/integral_evaluation_pysecdec_tests.rs`).
fn tadpole() -> [f64; 3] {
    let gamma = std::f64::consts::EULER_GAMMA;
    [
        1.0,
        1.0 - gamma,
        1.0 - gamma + gamma * gamma / 2.0 + std::f64::consts::PI.powi(2) / 12.0,
    ]
}

/// A stand-in for the Python interpreter that runs `run_pySecDec.py`: it
/// records the generated package inputs and returns a prepared output.
struct OfflinePySecDec {
    directory: PathBuf,
}

impl OfflinePySecDec {
    #[cfg(unix)]
    fn new() -> Self {
        use std::os::unix::fs::PermissionsExt;
        let directory = crate::create_unique_tmp_run_dir(None, "vakint_offline_pysecdec").unwrap();
        let script = directory.join("python");
        std::fs::write(
            &script,
            format!(
                "#!/bin/sh\ncp run_pySecDec.py numerator.txt '{0}/'\ncp '{0}/out.prepared' out.txt\n",
                directory.display()
            ),
        )
        .unwrap();
        std::fs::set_permissions(&script, std::fs::Permissions::from_mode(0o755)).unwrap();
        Self { directory }
    }

    /// One-loop tadpole settings: PySecDec only, two requested terms.
    fn settings(&self, normalization: &str, project_onto_tensor_integrals: bool) -> VakintSettings {
        let mut options = PySecDecOptions::default();
        options
            .numerical_parameters
            .insert("user_space::phase".into(), Complex::new(1.0, 2.0));
        VakintSettings {
            project_onto_tensor_integrals,
            number_of_terms_in_epsilon_expansion: 2,
            integral_normalization_factor: LoopNormalizationFactor::Custom(format!(
                "({normalization})*({})",
                LoopNormalizationFactor::pySecDec.to_expression()
            )),
            evaluation_order: EvaluationOrder(vec![EvaluationMethod::PySecDec(options)]),
            python_exe_path: self.directory.join("python").display().to_string(),
            temporary_directory: Some(self.directory.display().to_string()),
            clean_tmp_dir: true,
            ..VakintSettings::default()
        }
    }

    /// The integrator's output for the kernel `coefficient * ε^shift`: the
    /// tadpole series times the kernel, from the pole `-1` through
    /// `max_order`, with zero errors.
    fn prepare(&self, coefficient: Complex<f64>, shift: i64, max_order: i64) {
        let series = tadpole();
        let mut central = Vec::new();
        let mut errors = Vec::new();
        for pole in -1..=max_order {
            let index = pole - shift + 1;
            let value = if (0..3).contains(&index) {
                coefficient * series[index as usize]
            } else {
                Complex::new(0.0, 0.0)
            };
            central.push(format!(
                "ep^({pole})*({:.17}+({:.17})*I)",
                value.re, value.im
            ));
            errors.push(format!("ep^({pole})*(0.0+(0.0)*I)"));
        }
        std::fs::write(
            self.directory.join("out.prepared"),
            format!("{}\n{}", central.join("+"), errors.join("+")),
        )
        .unwrap();
    }

    fn captured(&self, file: &str) -> String {
        std::fs::read_to_string(self.directory.join(file)).unwrap()
    }

    /// Evaluate `numerator * topo(I1L(muvsq,1))` through the method entry.
    fn evaluate(&self, settings: &VakintSettings, numerator: &str) -> Atom {
        self.evaluate_on(settings, numerator, "topo(I1L(muvsq,1))")
            .unwrap()
    }

    /// Evaluate `numerator * topology` through the method entry.
    fn evaluate_on(
        &self,
        settings: &VakintSettings,
        numerator: &str,
        topology: &str,
    ) -> Result<Atom, VakintError> {
        let engine = Vakint::new().unwrap();
        let topology = vk_parse!(topology).unwrap();
        let mut matched = engine
            .match_topologies_for_settings(settings, topology.as_view())
            .unwrap()
            .unwrap();
        matched.apply_replacement_rules().unwrap();
        settings.evaluation_order.0[0].evaluate_integral(
            &engine,
            settings,
            vk_parse!(numerator).unwrap().as_view(),
            &matched,
        )
    }
}

/// The parameters that a generated package declares, as (identifier,
/// default value) in declaration order: the real ones, then the complex ones.
/// The identifier lists and the default lists name the same identifiers.
fn declared_parameters(package: &str) -> Vec<(String, String)> {
    let mut declared = Vec::new();
    for (list, flag) in [
        ("real_parameters", "--real-parameters"),
        ("complex_parameters", "--complex-parameters"),
    ] {
        let names = package
            .lines()
            .find(|line| line.trim_start().starts_with(&format!("{list} = [")))
            .unwrap_or_else(|| panic!("no {list} declaration"))
            .split('\'')
            .skip(1)
            .step_by(2)
            .map(String::from)
            .collect::<Vec<_>>();
        let defaults = package
            .lines()
            .find(|line| line.contains(&format!("'{flag}'")))
            .and_then(|line| line.split("default='").nth(1))
            .and_then(|tail| tail.split('\'').next())
            .unwrap_or_else(|| panic!("no {flag} defaults"));
        let entries = defaults
            .trim_start_matches('[')
            .trim_end_matches(']')
            .split("\\n")
            .map(|entry| entry.trim_start_matches(','))
            .filter(|entry| !entry.is_empty())
            .map(|entry| {
                let (value, name) = entry.split_once(" #").unwrap();
                (name.to_string(), value.to_string())
            })
            .collect::<Vec<_>>();
        assert_eq!(
            names,
            entries
                .iter()
                .map(|(name, _)| name.clone())
                .collect::<Vec<_>>(),
            "{list}"
        );
        declared.extend(entries);
    }
    declared
}

/// The identifiers of a generated numerator other than the regulator `eps`,
/// the imaginary unit `I` and the loop momenta `k<n>`.
fn numerator_identifiers(numerator: &str) -> std::collections::BTreeSet<String> {
    regex::Regex::new(r"[A-Za-z][A-Za-z0-9]*")
        .unwrap()
        .find_iter(numerator)
        .map(|identifier| identifier.as_str().to_string())
        .filter(|identifier| {
            identifier != "eps"
                && identifier != "I"
                && !regex::Regex::new(r"^k[0-9]+$")
                    .unwrap()
                    .is_match(identifier)
        })
        .collect()
}

impl Drop for OfflinePySecDec {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.directory);
    }
}

/// The result's coefficients from `first_power` through the finite term are
/// `coefficient` times the tadpole series, and no other order survives.
fn assert_tadpole_series(
    settings: &VakintSettings,
    result: &Atom,
    coefficient: Complex<f64>,
    first_power: i64,
    what: &str,
) {
    let parameters = complex_parameters(
        settings,
        &[
            ("muvsq", 1.0, 0.0),
            ("mursq", 1.0, 0.0),
            ("user_space::phase", 1.0, 2.0),
        ],
    );
    let (central, _) = Vakint::full_numerical_evaluation(
        settings,
        result.as_view(),
        &Default::default(),
        &parameters,
        None,
    )
    .unwrap();
    for (power, value) in central.get_epsilon_coefficients() {
        assert!(
            value.is_zero() || (first_power..=0).contains(&power),
            "{what}: unexpected coefficient at ε^{power}: {value}"
        );
    }
    for (power, factor) in (first_power..=0).zip(tadpole()) {
        let actual = central.get_epsilon_coefficient(power);
        let expected = coefficient * factor;
        assert_close(
            actual.re.to_f64(),
            expected.re,
            1e-12,
            &format!("{what}: Re ε^{power}"),
        );
        assert_close(
            actual.im.to_f64(),
            expected.im,
            1e-12,
            &format!("{what}: Im ε^{power}"),
        );
    }
}

/// A pole in the numerator coefficient: `phase/ε` with phase `1+2i` and two
/// requested terms. The coefficient's pole is factored out of the integrand,
/// the integral is requested through order one, and the result starts at
/// `ε^-2` with coefficient `1+2i`.
#[cfg(unix)]
#[test]
fn pysecdec_numerator_pole_requests_the_next_order() {
    for project in [false, true] {
        let offline = OfflinePySecDec::new();
        let settings = offline.settings("1", project);
        offline.prepare(Complex::new(1.0, 2.0), 0, 1);
        let result = offline.evaluate(&settings, "user_space::phase/ε");
        let package = offline.captured("run_pySecDec.py");
        assert!(
            package.contains("requested_orders = [1]"),
            "project={project}"
        );
        assert!(
            package.contains("range(-n_loops,1+1,1)"),
            "project={project}"
        );
        let numerator = offline.captured("numerator.txt");
        assert!(!numerator.contains("eps"), "project={project}: {numerator}");
        assert!(
            !numerator.contains("phase"),
            "project={project}: {numerator}"
        );
        if project {
            // pySecDec sees the alias with its underscores spelled out.
            let alias = "vacuum_numerical_coefficient_0".replace('_', crate::PYSECDEC_UNDERSCORE);
            assert!(numerator.contains(&alias), "{numerator}");
            assert!(package.contains(&format!("'{alias}'")), "{package}");
        } else {
            assert!(numerator.contains('I'), "{numerator}");
        }
        assert_tadpole_series(
            &settings,
            &result,
            Complex::new(1.0, 2.0),
            -2,
            &format!("phase/ε, project={project}"),
        );
    }
}

/// A pole in the normalization: the backend sees the regularized
/// normalization through order one, and the pole is divided out afterwards.
/// An evanescent numerator `phase*ε^2` then needs its coefficient order two.
#[cfg(unix)]
#[test]
fn pysecdec_normalization_pole_requests_the_next_order() {
    for project in [false, true] {
        for (numerator, shift, first_power) in [
            ("user_space::phase", 0, -2),
            ("user_space::phase*ε^2", 2, 0),
        ] {
            let offline = OfflinePySecDec::new();
            let settings = offline.settings("eps^-1", project);
            offline.prepare(Complex::new(1.0, 2.0), shift, 1);
            let result = offline.evaluate(&settings, numerator);
            let package = offline.captured("run_pySecDec.py");
            assert!(package.contains("requested_orders = [1]"), "{numerator}");
            assert_tadpole_series(
                &settings,
                &result,
                Complex::new(1.0, 2.0),
                first_power,
                &format!("{numerator} with ε^-1 normalization, project={project}"),
            );
        }
    }
}

/// A parameter that occurs only inside a function is evaluated at the
/// requested point with its coefficient; nothing undeclared reaches the
/// integrator.
#[cfg(unix)]
#[test]
fn pysecdec_coefficient_functions_are_evaluated_at_the_point() {
    let sine = Complex::new(1.0f64.sin() * 2.0f64.cosh(), 1.0f64.cos() * 2.0f64.sinh());
    for project in [false, true] {
        let offline = OfflinePySecDec::new();
        let settings = offline.settings("1", project);
        offline.prepare(sine, 0, 0);
        let result = offline.evaluate(&settings, "sin(user_space::phase)");
        for file in ["numerator.txt", "run_pySecDec.py"] {
            assert!(
                !offline.captured(file).contains("phase"),
                "project={project}: {file} names the parameter"
            );
        }
        assert_tadpole_series(
            &settings,
            &result,
            sine,
            -1,
            &format!("sin, project={project}"),
        );
    }
}

/// A numerator that vanishes at the point gives zero without a run.
#[test]
fn pysecdec_vanishing_coefficients_give_zero() {
    let mut options = PySecDecOptions::default();
    options
        .numerical_parameters
        .insert("user_space::phase".into(), Complex::new(1.0, 2.0));
    let settings = VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::PySecDec(options)]),
        python_exe_path: "/nonexistent/vakint-offline-python".into(),
        ..VakintSettings::default()
    };
    let engine = Vakint::new().unwrap();
    let topology = vk_parse!("topo(I1L(muvsq,1))").unwrap();
    let mut matched = engine
        .match_topologies_for_settings(&settings, topology.as_view())
        .unwrap()
        .unwrap();
    matched.apply_replacement_rules().unwrap();
    let result = settings.evaluation_order.0[0]
        .evaluate_integral(
            &engine,
            &settings,
            vk_parse!("(user_space::phase-1-2𝑖)/ε").unwrap().as_view(),
            &matched,
        )
        .unwrap();
    assert!(result.is_zero());
}

/// A generated alias never takes the PySecDec spelling of a user symbol: with
/// the squared mass `vacuumPSDUnumericalPSDUcoefficientPSDU0` (the encoded
/// spelling of the first alias) set to 3 and the projected numerator 1, the
/// package declares the mass with 3 and a distinct alias with 1, and the
/// numerator names only the alias.
#[cfg(unix)]
#[test]
fn pysecdec_aliases_avoid_the_encoded_spellings_of_user_symbols() {
    let offline = OfflinePySecDec::new();
    let mut settings = offline.settings("1", true);
    let mass = "vacuumPSDUnumericalPSDUcoefficientPSDU0";
    let EvaluationMethod::PySecDec(options) = &mut settings.evaluation_order.0[0] else {
        unreachable!()
    };
    options
        .numerical_parameters
        .insert(mass.into(), Complex::new(3.0, 0.0));
    offline.prepare(Complex::new(1.0, 0.0), 0, 0);
    let result = offline
        .evaluate_on(&settings, "1", &format!("topo(I1L({mass},1))"))
        .unwrap();
    assert!(!result.is_zero());
    let declared = declared_parameters(&offline.captured("run_pySecDec.py"));
    let names = declared
        .iter()
        .map(|(name, _)| name.clone())
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(names.len(), declared.len(), "{declared:?}");
    let value = |name: &str| {
        let text = &declared
            .iter()
            .find(|(declared, _)| declared == name)
            .unwrap()
            .1;
        text.parse::<f64>()
            .unwrap_or_else(|_| panic!("{name}: {text}"))
    };
    assert_eq!(value(mass), 3.0, "{declared:?}");
    let aliases = numerator_identifiers(&offline.captured("numerator.txt"));
    assert_eq!(aliases.len(), 1, "{aliases:?}");
    let alias = aliases.into_iter().next().unwrap();
    assert_ne!(alias, mass);
    assert!(
        alias.starts_with("vacuumPSDUnumericalPSDUcoefficientPSDU"),
        "{alias}"
    );
    assert_eq!(value(&alias), 1.0, "{declared:?}");
}

/// Two identifiers with one PySecDec spelling are refused before a run. The
/// identifiers are spelled as the adapter spells a mass or numerator symbol.
#[test]
fn pysecdec_identifier_collisions_are_refused() {
    Vakint::initialize_vakint_symbols();
    let identifier =
        |symbol| crate::utils::undress_vakint_symbols(&crate::utils::get_full_name(&symbol));
    let (a_b, a_psdu_b) = (
        symbolica::symbol!("user_space::a_b"),
        symbolica::symbol!("user_space::aPSDUb"),
    );
    assert_eq!(
        crate::utils::pysecdec_encode(&identifier(a_b)),
        crate::utils::pysecdec_encode(&identifier(a_psdu_b))
    );
    let options = PySecDecOptions {
        numerical_parameters: [
            (identifier(a_b), Complex::new(2.0, 0.0)),
            (identifier(a_psdu_b), Complex::new(5.0, 0.0)),
        ]
        .into_iter()
        .collect(),
        ..PySecDecOptions::default()
    };
    let masses = std::collections::BTreeMap::from([(
        crate::utils::pysecdec_encode(&identifier(a_b)),
        identifier(a_b),
    )]);
    let error = options
        .integral_parameters(&masses, [a_psdu_b])
        .unwrap_err();
    assert!(
        matches!(&error, VakintError::PySecDecError(message) if message.contains("aPSDUb")),
        "{error}"
    );
    // The same identifier as mass and numerator symbol is declared once.
    let declared = options.integral_parameters(&masses, [a_b]).unwrap();
    assert_eq!(declared.len(), 1);
}

/// The regulator is renamed to PySecDec's `eps` by symbol, not by text: with
/// the regulator `u` and the ordinary mass `muvsq`, every identifier of the
/// projected numerator is a declared parameter and the result is the
/// tadpole series.
#[cfg(unix)]
#[test]
fn pysecdec_regulator_is_renamed_by_symbol() {
    let offline = OfflinePySecDec::new();
    let mut settings = offline.settings("1", true);
    settings.epsilon_symbol = "u".into();
    offline.prepare(Complex::new(1.0, 0.0), 0, 0);
    let result = offline.evaluate(&settings, "1");
    let numerator = offline.captured("numerator.txt");
    let declared = declared_parameters(&offline.captured("run_pySecDec.py"))
        .into_iter()
        .map(|(name, _)| name)
        .collect::<std::collections::BTreeSet<_>>();
    let identifiers = numerator_identifiers(&numerator);
    assert!(!identifiers.is_empty(), "{numerator}");
    assert!(
        identifiers.is_subset(&declared),
        "{identifiers:?} / {declared:?}"
    );
    assert!(
        identifiers
            .contains(&"vacuum_numerical_coefficient_0".replace('_', crate::PYSECDEC_UNDERSCORE)),
        "{numerator}"
    );
    assert_tadpole_series(
        &settings,
        &result,
        Complex::new(1.0, 0.0),
        -1,
        "regulator u",
    );
}

/// A nonzero coefficient component outside the binary64 range is refused,
/// instead of underflowing to an exact zero, with and without projection.
#[cfg(unix)]
#[test]
fn pysecdec_out_of_range_coefficients_are_refused() {
    for project in [false, true] {
        for numerator in ["10^(-400)", "1+10^(-400)*𝑖"] {
            let offline = OfflinePySecDec::new();
            let settings = offline.settings("1", project);
            offline.prepare(Complex::new(1.0, 0.0), 0, 0);
            let result = offline.evaluate_on(&settings, numerator, "topo(I1L(muvsq,1))");
            assert!(
                matches!(&result, Err(VakintError::EvaluationError(message)) if message.contains("binary64")),
                "project={project}: {numerator}: {result:?}"
            );
        }
    }
}

/// A literal squared mass is a typed error of the adapter, not a panic.
#[cfg(unix)]
#[test]
fn pysecdec_literal_masses_are_a_typed_error() {
    let offline = OfflinePySecDec::new();
    let settings = offline.settings("1", true);
    offline.prepare(Complex::new(1.0, 0.0), 0, 0);
    let result = offline.evaluate_on(&settings, "1", "topo(I1L(1,1))");
    assert!(
        matches!(result, Err(VakintError::UnsupportedPySecDecMass(_, _))),
        "{result:?}"
    );
}

/// An output of one stream is a typed error before any stream is logged, also
/// with INFO logging enabled and an unquiet run.
#[cfg(unix)]
#[test]
fn pysecdec_single_stream_output_is_a_typed_error() {
    log::set_max_level(log::LevelFilter::Info);
    let offline = OfflinePySecDec::new();
    let mut settings = offline.settings("1", false);
    let EvaluationMethod::PySecDec(options) = &mut settings.evaluation_order.0[0] else {
        unreachable!()
    };
    options.quiet = false;
    std::fs::write(
        offline.directory.join("out.prepared"),
        "ep^(-1)*(1.0+(0.0)*I)",
    )
    .unwrap();
    let result = offline.evaluate_on(&settings, "1", "topo(I1L(muvsq,1))");
    assert!(
        matches!(&result, Err(VakintError::EvaluationError(message)) if message.contains("returned 1 streams")),
        "{result:?}"
    );
}

// ---------------------------------------------------------------------------
// Method selection and input staging around tensor projection
// ---------------------------------------------------------------------------

fn numerical(settings: &VakintSettings, result: &Atom) -> Vec<(i64, Complex<Float>)> {
    // The open metric of a rank-two result is the same in both values.
    let closed = result.replace_map(|part, _, out| {
        if let AtomView::Fun(function) = part
            && (function.get_symbol() == S.g
                || function.get_symbol() == spenso::network::library::symbolic::ETS.metric)
        {
            **out = Atom::num(1);
        }
    });
    let parameters = complex_parameters(settings, &[("muvsq", 1.0, 0.0), ("mursq", 1.0, 0.0)]);
    Vakint::full_numerical_evaluation_without_error(
        settings,
        closed.as_view(),
        &Default::default(),
        &parameters,
        None,
    )
    .unwrap()
    .get_epsilon_coefficients()
}

/// Equal Laurent coefficients at every order of either value (an absent
/// order is zero).
fn assert_same_value(settings: &VakintSettings, float: &Atom, exact: &Atom, what: &str) {
    let components = |value: &Atom| {
        numerical(settings, value)
            .into_iter()
            .map(|(power, value)| (power, (value.re.to_f64(), value.im.to_f64())))
            .collect::<std::collections::BTreeMap<_, _>>()
    };
    let float = components(float);
    let exact = components(exact);
    assert!(!exact.is_empty(), "{what}: a nonzero reference");
    for power in float.keys().chain(exact.keys()) {
        let value = float.get(power).copied().unwrap_or_default();
        let expected = exact.get(power).copied().unwrap_or_default();
        assert_close(value.0, expected.0, 1e-14, &format!("{what}: Re ε^{power}"));
        assert_close(value.1, expected.1, 1e-14, &format!("{what}: Im ε^{power}"));
    }
}

/// A finite literal multiplying a rank-two tensor with distinct free indices
/// is staged only once its method is known after projection: the staging
/// decision does not inspect the unprojected numerator. Covered: FeynKit
/// reduction with MATAD, mixed float and exact summands, a float in another
/// summand, and a RustRed-first order with an analytic fallback.
#[test]
fn float_literals_stage_after_projection() {
    let engine = Vakint::new().unwrap();
    let rustred = EvaluationMethod::RustRed(RustRedEvaluationOptions {
        master_mode: RustRedMasterMode::Numerical,
    });
    let matad = EvaluationMethod::MATAD(MATADOptions::default());
    for (order, label) in [
        (vec![matad.clone()], "MATAD"),
        (vec![rustred.clone(), matad.clone()], "RustRed then MATAD"),
        (vec![matad, rustred], "MATAD then RustRed"),
    ] {
        let settings = VakintSettings {
            evaluation_order: EvaluationOrder(order),
            tensor_reduction_method: TensorReductionMethod::FeynKit,
            number_of_terms_in_epsilon_expansion: 3,
            ..VakintSettings::default()
        };
        for (float, exact) in [
            (
                "1.25`30*k(1,mu)*k(1,nu)*topo(I1L(muvsq,2))",
                "5/4*k(1,mu)*k(1,nu)*topo(I1L(muvsq,2))",
            ),
            (
                "1.25`30*k(1,mu)*k(1,nu)*topo(I1L(muvsq,2))+3*topo(I1L(muvsq,1))",
                "5/4*k(1,mu)*k(1,nu)*topo(I1L(muvsq,2))+3*topo(I1L(muvsq,1))",
            ),
            (
                "k(1,mu)*k(1,nu)*topo(I1L(muvsq,2))+1.25`30*topo(I1L(muvsq,1))",
                "k(1,mu)*k(1,nu)*topo(I1L(muvsq,2))+5/4*topo(I1L(muvsq,1))",
            ),
        ] {
            let what = format!("{label}: {float}");
            let float_value = engine
                .evaluate(&settings, vk_parse!(float).unwrap().as_view())
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            let exact_value = engine
                .evaluate(&settings, vk_parse!(exact).unwrap().as_view())
                .unwrap_or_else(|error| panic!("{label}: {exact}: {error}"));
            assert_same_value(&settings, &float_value, &exact_value, &what);
        }
    }
    // A symbolic MATAD entry does not stage, numerical RustRed does: the
    // literal stays untracked before projection. A double pole of the
    // coefficient exceeds MATAD's depth at five terms, and RustRed, selected
    // after projection, stages it; at three terms MATAD keeps it.
    let symbolic_matad = EvaluationMethod::MATAD(MATADOptions {
        expand_masters: true,
        susbstitute_masters: true,
        substitute_hpls: false,
        direct_numerical_substition: false,
    });
    for terms in [3, 5] {
        let settings = VakintSettings {
            evaluation_order: EvaluationOrder(vec![
                symbolic_matad.clone(),
                EvaluationMethod::RustRed(RustRedEvaluationOptions {
                    master_mode: RustRedMasterMode::Numerical,
                }),
            ]),
            number_of_terms_in_epsilon_expansion: terms,
            ..VakintSettings::default()
        };
        let what = format!("symbolic MATAD then RustRed, {terms} terms");
        let float_value = engine
            .evaluate(
                &settings,
                vk_parse!("1.25`30*ε^-2*k(1,mu)*k(1,nu)*topo(I1L(muvsq,2))")
                    .unwrap()
                    .as_view(),
            )
            .unwrap_or_else(|error| panic!("{what}: {error}"));
        let exact_value = engine
            .evaluate(
                &settings,
                vk_parse!("5/4*ε^-2*k(1,mu)*k(1,nu)*topo(I1L(muvsq,2))")
                    .unwrap()
                    .as_view(),
            )
            .unwrap_or_else(|error| panic!("{what}: {error}"));
        assert_same_value(&settings, &float_value, &exact_value, &what);
    }
}

/// Numerator identification accepts the validated `NumericalSource(...)`
/// leaves that Vakint stages for a finite literal as opaque scalars of its
/// verification copy: RustRed alone, two terms, verification on and off, the
/// same value as the exact coefficient for a scalar, the rank-two tensor and
/// mixed float and exact sums. A user function, an unmatched loop momentum,
/// an undeclared scalar and a forged source next to a staged literal are
/// still refused.
#[test]
fn staged_literals_pass_numerator_identification() {
    let engine = Vakint::new().unwrap();
    for verify_numerator_identification in [false, true] {
        let settings = VakintSettings {
            evaluation_order: EvaluationOrder::rustred_only(),
            number_of_terms_in_epsilon_expansion: 2,
            verify_numerator_identification,
            ..VakintSettings::default()
        };
        for (float, exact) in [
            ("1.25`30*topo(I1L(muvsq,1))", "5/4*topo(I1L(muvsq,1))"),
            (
                "1.25`30*k(1,mu)*k(1,nu)*topo(I1L(muvsq,2))",
                "5/4*k(1,mu)*k(1,nu)*topo(I1L(muvsq,2))",
            ),
            (
                "1.25`30*topo(I1L(muvsq,1))+3*topo(I1L(muvsq,2))",
                "5/4*topo(I1L(muvsq,1))+3*topo(I1L(muvsq,2))",
            ),
            (
                "1.25`30*k(1,mu)*k(1,nu)*topo(I1L(muvsq,2))+3*topo(I1L(muvsq,1))",
                "5/4*k(1,mu)*k(1,nu)*topo(I1L(muvsq,2))+3*topo(I1L(muvsq,1))",
            ),
        ] {
            let what = format!("verify={verify_numerator_identification}: {float}");
            let float_value = engine
                .evaluate(&settings, vk_parse!(float).unwrap().as_view())
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            let exact_value = engine
                .evaluate(&settings, vk_parse!(exact).unwrap().as_view())
                .unwrap_or_else(|error| panic!("{what}: {exact}: {error}"));
            assert_same_value(&settings, &float_value, &exact_value, &what);
        }
    }
    let settings = VakintSettings {
        evaluation_order: EvaluationOrder::rustred_only(),
        number_of_terms_in_epsilon_expansion: 2,
        verify_numerator_identification: true,
        ..VakintSettings::default()
    };
    let integral = vk_parse!("topo(I1L(muvsq,1))").unwrap();
    let mut matched = engine
        .topologies
        .match_topologies_to_user_input(integral.as_view(), false)
        .unwrap()
        .unwrap();
    matched.apply_replacement_rules().unwrap();
    let staged = |numerator: &str| {
        Vakint::stage_input_coefficients(&settings, vk_parse!(numerator).unwrap().as_view())
            .unwrap()
    };
    let mut accepted = VakintTerm {
        integral: integral.clone(),
        numerator: staged("1.25`30"),
        vectors: Vec::new(),
    };
    assert!(
        accepted.numerator.contains_symbol(S.numerical_source),
        "{}",
        accepted.numerator
    );
    accepted
        .apply_numerator_replacement_rules(&matched, &settings)
        .unwrap();
    for numerator in [
        staged("1.25`30*user_space::f(3)"),
        staged("1.25`30*dot(k(99),k(99))"),
        staged("1.25`30*user_space::undeclared"),
        staged("1.25`30")
            * vk_parse!("NumericalSource(vakint_sources::forged,0,0,5/4,100)").unwrap(),
    ] {
        let mut term = VakintTerm {
            integral: integral.clone(),
            numerator,
            vectors: Vec::new(),
        };
        let original = term.clone();
        let result = term.apply_numerator_replacement_rules(&matched, &settings);
        assert!(
            matches!(result, Err(VakintError::NumeratorNotReplaced(_, _))),
            "{}: {result:?}",
            original.numerator
        );
        assert_eq!(term, original);
    }
}

/// An omitted evaluation order, the default of the Python constructor, keeps
/// the methods whose dependencies are usable with the given executables:
/// without FORM, RustRed alone, which evaluates the one-loop tadpole; with an
/// interpreter that cannot import pySecDec, every method but pySecDec, and
/// RustRed still first. An explicit order is kept as given: empty, or naming
/// a method whose dependency is missing, which then reports it.
#[cfg(unix)]
#[test]
fn omitted_evaluation_order_follows_the_available_dependencies() {
    use std::os::unix::fs::PermissionsExt;
    let names = |order: &EvaluationOrder| {
        order
            .0
            .iter()
            .map(EvaluationMethod::name)
            .collect::<Vec<_>>()
    };
    let engine = Vakint::new().unwrap();
    let tadpole = vk_parse!("topo(I1L(muvsq,1))").unwrap();
    let missing_form = "/missing/form";
    let order = EvaluationOrder::requested_or_available(None, missing_form, "python3");
    assert_eq!(names(&order), vec!["RustRed"]);
    let settings = VakintSettings {
        evaluation_order: order,
        form_exe_path: missing_form.into(),
        ..VakintSettings::default()
    };
    let value = engine.evaluate(&settings, tadpole.as_view()).unwrap();
    let reference = engine
        .evaluate(
            &VakintSettings {
                evaluation_order: EvaluationOrder::rustred_only(),
                ..settings.clone()
            },
            tadpole.as_view(),
        )
        .unwrap();
    assert_eq!(value, reference);

    // An interpreter that runs but cannot import pySecDec.
    let directory =
        crate::create_unique_tmp_run_dir(None, "vakint_python_without_pysecdec").unwrap();
    let python = directory.join("python");
    std::fs::write(&python, "#!/bin/sh\nexit 1\n").unwrap();
    std::fs::set_permissions(&python, std::fs::Permissions::from_mode(0o755)).unwrap();
    let python = python.display().to_string();
    let order = EvaluationOrder::requested_or_available(None, "form", &python);
    let available = names(&order);
    assert_eq!(available.first(), Some(&"RustRed"), "{available:?}");
    assert!(!available.contains(&"pySecDec"), "{available:?}");
    let settings = VakintSettings {
        evaluation_order: order,
        python_exe_path: python.clone(),
        ..VakintSettings::default()
    };
    assert_eq!(
        engine.evaluate(&settings, tadpole.as_view()).unwrap(),
        reference
    );
    let _ = std::fs::remove_dir_all(&directory);

    // Explicit orders are kept as given.
    assert!(
        EvaluationOrder::requested_or_available(
            Some(EvaluationOrder(vec![])),
            missing_form,
            "python3"
        )
        .0
        .is_empty()
    );
    let order = EvaluationOrder::requested_or_available(
        Some(EvaluationOrder::matad_only(None)),
        missing_form,
        "python3",
    );
    assert_eq!(names(&order), vec!["MATAD"]);
    let settings = VakintSettings {
        evaluation_order: order,
        form_exe_path: missing_form.into(),
        ..VakintSettings::default()
    };
    let error = engine
        .evaluate(&settings, tadpole.as_view())
        .unwrap_err()
        .to_string();
    assert!(error.contains("FORM"), "{error}");
}

/// Before projection, only the methods selection can still choose are
/// examined: up to and including the first method whose support does not
/// depend on the Laurent depth.
#[test]
fn selectable_methods_stop_at_the_first_definite_method() {
    let engine = Vakint::new().unwrap();
    let rustred = EvaluationMethod::RustRed(RustRedEvaluationOptions::default());
    let matad = EvaluationMethod::MATAD(MATADOptions::default());
    let topology = vk_parse!("topo(I1L(muvsq,1))").unwrap();
    for (order, expected) in [
        (vec![rustred.clone(), matad.clone()], vec!["RustRed"]),
        (
            vec![matad.clone(), rustred.clone()],
            vec!["MATAD", "RustRed"],
        ),
        (vec![matad.clone()], vec!["MATAD"]),
    ] {
        let settings = VakintSettings {
            evaluation_order: EvaluationOrder(order),
            ..VakintSettings::default()
        };
        let mut matched = engine
            .match_topologies_for_settings(&settings, topology.as_view())
            .unwrap()
            .unwrap();
        matched.apply_replacement_rules().unwrap();
        let names = engine
            .selectable_methods(&settings, &matched.canonical_topology)
            .into_iter()
            .map(EvaluationMethod::name)
            .collect::<Vec<_>>();
        assert_eq!(names, expected);
    }
}

// ---------------------------------------------------------------------------
// Numerical evaluators: index structure and explicit bindings
// ---------------------------------------------------------------------------

/// The ε coefficients of one numerical evaluation, or its error.
type Coefficients = Result<Vec<(i64, Complex<Float>)>, VakintError>;

fn evaluators(
    settings: &VakintSettings,
    input: &Atom,
    parameters: &Parameters<Float>,
    externals: &std::collections::HashMap<usize, Momentum, ahash::RandomState>,
) -> [Coefficients; 3] {
    let partial = Vakint::partial_numerical_evaluation(
        settings,
        input.as_view(),
        parameters,
        &Default::default(),
        Some(externals),
    )
    .and_then(|value| {
        Vakint::full_numerical_evaluation_without_error(
            settings,
            value.as_view(),
            &Default::default(),
            &Default::default(),
            None,
        )
    })
    .map(|value| value.get_epsilon_coefficients());
    let full = Vakint::full_numerical_evaluation(
        settings,
        input.as_view(),
        parameters,
        &Default::default(),
        Some(externals),
    )
    .map(|(value, _)| value.get_epsilon_coefficients());
    let without_error = Vakint::full_numerical_evaluation_without_error(
        settings,
        input.as_view(),
        parameters,
        &Default::default(),
        Some(externals),
    )
    .map(|value| value.get_epsilon_coefficients());
    [partial, full, without_error]
}

/// An index occurring more than twice in a product, also through an even
/// power of an indexed vector, is refused before dot notation pairs it; an
/// explicit binding of a scalar product keeps precedence over the external
/// components in every pass, also when a trace is contracted.
#[test]
fn numerical_evaluators_validate_indices_and_keep_bindings() {
    Vakint::initialize_vakint_symbols();
    let settings = VakintSettings {
        form_exe_path: "/nonexistent/vakint-numerical-binding-form".into(),
        ..VakintSettings::default()
    };
    let component = |value: &str| settings.real_to_prec(value);
    let externals = (1..=4)
        .map(|index| {
            (
                index,
                Momentum::Real((
                    component(if index == 1 { "2" } else { "1" }),
                    component("0"),
                    component("0"),
                    component("0"),
                )),
            )
        })
        .collect();
    for invalid in [
        "p(1,mu)^4",
        "p(1,mu)*p(2,mu)*p(3,mu)*p(4,mu)",
        "p(1,mu)^3*p(2,mu)",
    ] {
        let input = vk_parse!(invalid).unwrap();
        for (route, result) in ["partial", "full", "without error"]
            .into_iter()
            .zip(evaluators(
                &settings,
                &input,
                &Default::default(),
                &externals,
            ))
        {
            assert!(
                matches!(result, Err(VakintError::InvalidNumerator(_))),
                "{route}: {invalid} gave {result:?}"
            );
        }
    }
    let mut bound = Parameters::<Float>::default();
    bound.insert("dot(p(1),p(1))".into(), component("7"));
    for (input, expected) in [
        ("dot(p(1),p(1))", vec![(0, 7.0)]),
        ("dot(p(1),p(1))+g(mu,mu)", vec![(0, 11.0), (1, -2.0)]),
        ("dot(p(2),p(2))+g(mu,mu)", vec![(0, 5.0), (1, -2.0)]),
    ] {
        let atom = vk_parse!(input).unwrap();
        for (route, result) in ["partial", "full", "without error"]
            .into_iter()
            .zip(evaluators(&settings, &atom, &bound, &externals))
        {
            let result = result.unwrap_or_else(|error| panic!("{route}: {input}: {error}"));
            let nonzero = result
                .into_iter()
                .filter(|(_, value)| !value.is_zero())
                .collect::<Vec<_>>();
            assert_eq!(
                nonzero.len(),
                expected.len(),
                "{route}: {input}: {nonzero:?}"
            );
            for ((power, value), (expected_power, expected_value)) in nonzero.iter().zip(&expected)
            {
                assert_eq!(power, expected_power, "{route}: {input}");
                assert_close(
                    value.re.to_f64(),
                    *expected_value,
                    1e-25,
                    &format!("{route}: {input}"),
                );
                assert_close(value.im.to_f64(), 0.0, 1e-25, &format!("{route}: {input}"));
            }
        }
    }
}

/// A binding of a compound subtree keeps its value through expansion, dot
/// notation and metric contraction, and a closed power keeps the original
/// count of its dummy index for the enclosing product: the same in the three
/// numerical evaluators. With `p(1) = (2,0,0,0)` and `p(2) = (1,0,0,0)`:
/// `(dot(p(1),p(1))+1)^2` is 49 with `dot(p(1),p(1))+1` bound to 7 (25 from
/// the components alone), `p(1,mu)^2` bound to 7 is 7, and
/// `(1+p(1,mu)^2)^2*p(2,nu)^2` is 25, while the repeated contraction
/// `(1+p(1,mu)^2)^2*p(2,mu)^2` is refused.
#[test]
fn numerical_evaluators_protect_bound_subtrees_and_closed_powers() {
    Vakint::initialize_vakint_symbols();
    let settings = VakintSettings {
        form_exe_path: "/nonexistent/vakint-numerical-binding-form".into(),
        ..VakintSettings::default()
    };
    let component = |value: &str| settings.real_to_prec(value);
    let externals = (1..=2)
        .map(|index| {
            (
                index,
                Momentum::Real((
                    component(if index == 1 { "2" } else { "1" }),
                    component("0"),
                    component("0"),
                    component("0"),
                )),
            )
        })
        .collect();
    for (input, binding, expected) in [
        ("(dot(p(1),p(1))+1)^2", Some("dot(p(1),p(1))+1"), 49.0),
        ("(dot(p(1),p(1))+1)^2", None, 25.0),
        ("p(1,mu)^2", Some("p(1,mu)^2"), 7.0),
        ("p(1,mu)^2", None, 4.0),
        ("(1+p(1,mu)^2)^2*p(2,nu)^2", None, 25.0),
    ] {
        let mut bound = Parameters::<Float>::default();
        if let Some(binding) = binding {
            bound.insert(binding.into(), component("7"));
        }
        let atom = vk_parse!(input).unwrap();
        for (route, result) in ["partial", "full", "without error"]
            .into_iter()
            .zip(evaluators(&settings, &atom, &bound, &externals))
        {
            let what = format!("{route}: {input} with {binding:?}");
            let result = result.unwrap_or_else(|error| panic!("{what}: {error}"));
            let nonzero = result
                .into_iter()
                .filter(|(_, value)| !value.is_zero())
                .collect::<Vec<_>>();
            assert_eq!(nonzero.len(), 1, "{what}: {nonzero:?}");
            assert_eq!(nonzero[0].0, 0, "{what}");
            assert_close(nonzero[0].1.re.to_f64(), expected, 1e-25, &what);
            assert_close(nonzero[0].1.im.to_f64(), 0.0, 1e-25, &what);
        }
    }
    let invalid = vk_parse!("(1+p(1,mu)^2)^2*p(2,mu)^2").unwrap();
    for (route, result) in ["partial", "full", "without error"]
        .into_iter()
        .zip(evaluators(
            &settings,
            &invalid,
            &Default::default(),
            &externals,
        ))
    {
        assert!(
            matches!(result, Err(VakintError::InvalidNumerator(_))),
            "{route}: {invalid} gave {result:?}"
        );
    }
}

/// The external momenta `p(1) = (2,0,0,0)` and `p(2) = (1,0,0,0)`.
fn external_momenta(
    settings: &VakintSettings,
) -> std::collections::HashMap<usize, Momentum, ahash::RandomState> {
    let component = |value: &str| settings.real_to_prec(value);
    (1..=2)
        .map(|index| {
            (
                index,
                Momentum::Real((
                    component(if index == 1 { "2" } else { "1" }),
                    component("0"),
                    component("0"),
                    component("0"),
                )),
            )
        })
        .collect()
}

/// The single nonzero coefficient of every route is `expected` at order 0.
fn assert_order_zero(routes: [Coefficients; 3], expected: f64, what: &str) {
    for (route, result) in ["partial", "full", "without error"].into_iter().zip(routes) {
        let what = format!("{route}: {what}");
        let result = result.unwrap_or_else(|error| panic!("{what}: {error}"));
        let nonzero = result
            .into_iter()
            .filter(|(_, value)| !value.is_zero())
            .collect::<Vec<_>>();
        assert_eq!(nonzero.len(), 1, "{what}: {nonzero:?}");
        assert_eq!(nonzero[0].0, 0, "{what}: {nonzero:?}");
        assert_close(nonzero[0].1.re.to_f64(), expected, 1e-25, &what);
        assert_close(nonzero[0].1.im.to_f64(), 0.0, 1e-25, &what);
    }
}

/// A bound subtree keeps its binding when it contains a finite literal: with
/// `p(1) = (2,0,0,0)`, `(dot(p(1),p(1))+1.25`30)^2` is 49 with
/// `dot(p(1),p(1))+1.25`30` bound to 7, as with the exact `5/4`, and 27.5625
/// unbound, in the three numerical evaluators.
#[test]
fn bound_subtrees_with_finite_literals_keep_their_binding() {
    Vakint::initialize_vakint_symbols();
    let settings = VakintSettings {
        form_exe_path: "/nonexistent/vakint-numerical-binding-form".into(),
        ..VakintSettings::default()
    };
    let externals = external_momenta(&settings);
    for key in ["dot(p(1),p(1))+1.25`30", "dot(p(1),p(1))+5/4"] {
        let input = vk_parse!(&format!("({key})^2")).unwrap();
        for (binding, expected) in [(Some("7"), 49.0), (None, 27.5625)] {
            let mut bound = Parameters::<Float>::default();
            if let Some(value) = binding {
                bound.insert(key.into(), settings.real_to_prec(value));
            }
            assert_order_zero(
                evaluators(&settings, &input, &bound, &externals),
                expected,
                &format!("{input} with {key} bound to {binding:?}"),
            );
        }
    }
}

/// A configured regulator named like the first private identity of a bound
/// subtree stays the Laurent variable: `dot(p(1),p(1))` bound to 7 is 7 at
/// order 0 under the regulator `vakint_bound_inputs::b0`, as under the
/// ordinary one.
#[test]
fn bound_subtrees_avoid_the_regulator_name() {
    Vakint::initialize_vakint_symbols();
    let ordinary = VakintSettings {
        form_exe_path: "/nonexistent/vakint-numerical-binding-form".into(),
        ..VakintSettings::default()
    };
    let clash = VakintSettings {
        epsilon_symbol: "vakint_bound_inputs::b0".into(),
        ..ordinary.clone()
    };
    let input = vk_parse!("dot(p(1),p(1))").unwrap();
    let mut bound = Parameters::<Float>::default();
    bound.insert("dot(p(1),p(1))".into(), ordinary.real_to_prec("7"));
    for settings in [&ordinary, &clash] {
        assert_order_zero(
            evaluators(settings, &input, &bound, &external_momenta(settings)),
            7.0,
            &format!("{input} with regulator {}", settings.epsilon_symbol),
        );
    }
}

/// A bound subtree inside a symbolic factor that partial evaluation retains
/// returns as the caller's key, as a bound symbol there stays itself: no
/// private identity escapes, and a full evaluation of the partial result
/// with `x = 2` and the same bindings equals the direct one, for 7 and 11.
#[test]
fn partial_evaluation_returns_bound_subtrees_by_their_key() {
    Vakint::initialize_vakint_symbols();
    let settings = VakintSettings {
        form_exe_path: "/nonexistent/vakint-numerical-binding-form".into(),
        ..VakintSettings::default()
    };
    let input = vk_parse!("log(user_space::x+dot(p(1),p(1)))").unwrap();
    let symbol_input = vk_parse!("log(user_space::x+user_space::y)").unwrap();
    for value in [7, 11] {
        let value = settings.real_to_prec(&value.to_string());
        let partial = |input: &Atom, key: &str| {
            let mut bound = Parameters::<Float>::default();
            bound.insert(key.into(), value.clone());
            Vakint::partial_numerical_evaluation(
                &settings,
                input.as_view(),
                &bound,
                &Default::default(),
                None,
            )
            .unwrap()
        };
        let retained = partial(&input, "dot(p(1),p(1))");
        assert!(
            !retained
                .to_canonical_string()
                .contains("vakint_bound_inputs"),
            "{retained}"
        );
        let symbol_retained = partial(&symbol_input, "user_space::y");
        assert_eq!(
            retained,
            symbol_retained
                .replace(vk_parse!("user_space::y").unwrap().to_pattern())
                .with(vk_parse!("dot(p(1),p(1))").unwrap().to_pattern()),
            "the key of a bound subtree is retained like a bound symbol"
        );
        let mut bound = Parameters::<Float>::default();
        bound.insert("user_space::x".into(), settings.real_to_prec("2"));
        bound.insert("dot(p(1),p(1))".into(), value.clone());
        let full = |input: &Atom| {
            Vakint::full_numerical_evaluation_without_error(
                &settings,
                input.as_view(),
                &bound,
                &Default::default(),
                None,
            )
            .unwrap()
            .get_epsilon_coefficients()
        };
        let direct = full(&input);
        let after_partial = full(&retained);
        assert_eq!(direct.len(), 1, "{direct:?}");
        assert_eq!(after_partial.len(), 1, "{after_partial:?}");
        assert_eq!(direct[0].0, 0);
        assert_eq!(after_partial[0].0, 0);
        let expected = (2.0 + value.to_f64()).ln();
        for (what, coefficient) in [("direct", &direct[0].1), ("partial", &after_partial[0].1)] {
            assert_close(coefficient.re.to_f64(), expected, 1e-25, what);
            assert_close(coefficient.im.to_f64(), 0.0, 1e-25, what);
        }
    }
}

/// A precision warning on a low-precision bound subtree names the caller's
/// key, not its private identity, in the two full evaluators.
#[test]
fn precision_warnings_name_bound_subtrees_by_their_key() {
    Vakint::initialize_vakint_symbols();
    let settings = VakintSettings {
        form_exe_path: "/nonexistent/vakint-numerical-binding-form".into(),
        run_time_decimal_precision: 40,
        ..VakintSettings::default()
    };
    let key = vk_parse!("dot(p(1),p(1))").unwrap();
    let input = vk_parse!("dot(p(1),p(1))*user_space::z").unwrap();
    let mut bound = Parameters::<Float>::default();
    bound.insert("dot(p(1),p(1))".into(), Float::with_val(53, 7));
    bound.insert("user_space::z".into(), settings.real_to_prec("3"));
    let full = Vakint::full_numerical_evaluation(
        &settings,
        input.as_view(),
        &bound,
        &Default::default(),
        None,
    )
    .unwrap()
    .0;
    let without_error = Vakint::full_numerical_evaluation_without_error(
        &settings,
        input.as_view(),
        &bound,
        &Default::default(),
        None,
    )
    .unwrap();
    for (route, result) in [("full", full), ("without error", without_error)] {
        let warnings = result.warnings();
        assert!(
            warnings.iter().any(|warning| warning
                .sources
                .iter()
                .any(|source| source.identity == key.to_canonical_string())),
            "{route}: no warning names {key}: {warnings:?}"
        );
        for warning in warnings {
            assert!(
                !format!("{warning:?}").contains("vakint_bound_inputs"),
                "{route}: {warning:?}"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Temporary symbols restored over a result
// ---------------------------------------------------------------------------

fn rename(value: &Atom, from: &str, to: &str) -> Atom {
    value
        .replace(Atom::var(vk_symbol!(from)).to_pattern())
        .with(Atom::var(vk_symbol!(to)).to_pattern())
}

/// A held spectator sum never takes the name of the renormalization scale or
/// of a symbol of another summand: the result is the same as under other
/// names. Numerical MATAD in MSbar through the finite term.
#[test]
fn spectator_sums_avoid_the_scale_and_every_summand() {
    let engine = Vakint::new().unwrap();
    let base = VakintSettings {
        evaluation_order: EvaluationOrder::matad_only(None),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: 2,
        ..VakintSettings::default()
    };
    let clash = "vakint::spectator_sum_0";
    // The scale named like the first held sum.
    let input = vk_parse!("(user_space::a+user_space::b)*topo(I1L(muvsq,1))").unwrap();
    let reference = engine.evaluate(&base, input.as_view()).unwrap();
    let renamed = VakintSettings {
        mu_r_sq_symbol: clash.into(),
        ..base.clone()
    };
    let value = engine.evaluate(&renamed, input.as_view()).unwrap();
    assert!(value.contains_symbol(vk_symbol!(clash)), "{value}");
    assert_eq!(rename(&value, clash, "mursq"), reference);
    // A summand naming the first held sum, in both allocation orders.
    for (first, second) in [
        ("user_space::a+user_space::b", clash),
        (clash, "user_space::a+user_space::b"),
    ] {
        let input = |name: &str| {
            vk_parse!(&format!(
                "({})*topo(I1L(muvsq,1))+({})*topo(I1L(muvsq,2))",
                first.replace(clash, name),
                second.replace(clash, name)
            ))
            .unwrap()
        };
        let reference = engine
            .evaluate(&base, input("user_space::c").as_view())
            .unwrap();
        let value = engine.evaluate(&base, input(clash).as_view()).unwrap();
        assert_eq!(
            rename(&value, clash, "user_space::c"),
            reference,
            "{first} | {second}"
        );
    }
}
