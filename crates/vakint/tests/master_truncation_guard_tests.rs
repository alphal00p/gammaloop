//! The `Oep` truncation guard on real integrals, backend by backend.
//!
//! Every backend substitutes a master integral by its known Laurent
//! coefficients plus an explicit unknown tail `ε^k·Oep(k, master)`. A reduction
//! coefficient with a `1/ε^p` pole moves that tail `p` orders down; here the
//! pole is written into the input as the prefactor `ε^-p`. Each case requests
//!
//! 1. the deepest order its masters support with the pole: this succeeds and,
//!    for exact results, equals `ε^-p` times the pole-free result `p` terms
//!    deeper (the guard changes no correct result);
//! 2. one order more: this must fail with `VakintError::MissingMasterOrders`,
//!    naming the master, its first missing Laurent order (needed exactly one
//!    order too early) and the requested order, instead of silently treating
//!    the unknown coefficient as zero.
//!
//! RustRed knows a master whose exact basis expression is a closed form in
//! Gamma functions (the one-loop tadpole and its products) at every order, so
//! its tadpole cases check that the orders past the declared rows are served,
//! consistent and equal to an independent sympy expansion
//! (`support/tadpole_series.rs`); its guard cases use the two-loop sunset and
//! the Mercedes.

mod test_utils;

#[path = "support/tadpole_series.rs"]
mod tadpole_series;

use std::collections::{BTreeMap, HashMap};

use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::domains::float::{Complex, Float, Real};
use test_utils::rustred_support::rustred_only;
use vakint::{
    EvaluationOrder, LoopNormalizationFactor, RustRedMasterMode, VakintError, VakintSettings,
    vakint_parse, vakint_symbol,
};

/// RustRed never runs FORM; a FORM call would fail on this path.
const NO_FORM: &str = "/vakint-truncation-guard-tests-never-run-form";

const ONE_LOOP_TADPOLE: &str = "topo(prop(1,edge(1,1),k(1),muvsq,1))";
/// Two and three one-loop tadpoles at one vertex.
const TWO_LOOP_TADPOLES: &str = "topo(
      prop(1,edge(1,1),k(1),muvsq,1)
     *prop(2,edge(1,1),k(2),muvsq,1))";
const THREE_LOOP_TADPOLES: &str = "topo(
      prop(1,edge(1,1),k(1),muvsq,1)
     *prop(2,edge(1,1),k(2),muvsq,1)
     *prop(3,edge(1,1),k(3),muvsq,1))";
const TWO_LOOP_SUNSET: &str = "topo(
      prop(1,edge(1,2),k(1),muvsq,1)
     *prop(2,edge(1,2),k(2),muvsq,1)
     *prop(3,edge(2,1),k(1)+k(2),muvsq,1))";
const THREE_LOOP_MERCEDES: &str = "topo(
      prop(1,edge(1,2),k(1),muvsq,1)
     *prop(2,edge(2,3),k(2),muvsq,1)
     *prop(3,edge(3,1),k(3),muvsq,1)
     *prop(4,edge(1,4),k(3)-k(1),muvsq,1)
     *prop(5,edge(2,4),k(1)-k(2),muvsq,1)
     *prop(6,edge(3,4),k(2)-k(3),muvsq,1))";
/// Four one-loop tadpoles at one vertex.
const FOUR_LOOP_CLOVER: &str = "topo(
      prop(1,edge(1,1),k(1),muvsq,1)
     *prop(2,edge(1,1),k(2),muvsq,1)
     *prop(3,edge(1,1),k(3),muvsq,1)
     *prop(4,edge(1,1),k(4),muvsq,1))";

/// One integral, one backend and the depth its masters support.
struct GuardCase {
    name: &'static str,
    settings: VakintSettings,
    loops: i64,
    integral: &'static str,
    /// The order `p` of the prefactor `ε^-p`.
    pole: i64,
    /// The deepest number of Laurent terms (from `ε^-loops`) that succeeds
    /// with the pole; one more term needs one unknown master order.
    deepest_terms: i64,
    /// A fragment of the reported master name.
    master: &'static str,
    /// The first Laurent order of that master that is not available.
    first_missing_order: i64,
    /// Whether the backend's result is exact, so that it can be compared
    /// with the pole-free evaluation.
    exact: bool,
}

impl GuardCase {
    fn evaluate(&self, terms: i64, pole: i64) -> Result<Atom, VakintError> {
        let vakint = test_utils::get_vakint(VakintSettings {
            number_of_terms_in_epsilon_expansion: terms,
            ..self.settings.clone()
        });
        let input = vakint_parse!(format!("ε^(-{pole})*{}", self.integral).as_str())
            .expect("guard-case input parses");
        vakint.evaluate(input.as_view())
    }
}

impl GuardCase {
    /// Evaluates with `terms` Laurent terms and the pole; for exact results,
    /// checks that this equals `ε^-p` times the pole-free result `p` terms
    /// deeper.
    fn evaluate_consistently(&self, terms: i64) -> Atom {
        let result = self
            .evaluate(terms, self.pole)
            .unwrap_or_else(|error| panic!("{}: {terms} terms: {error}", self.name));
        if self.exact {
            let pole_free = self
                .evaluate(terms + self.pole, 0)
                .unwrap_or_else(|error| panic!("{}: pole-free evaluation: {error}", self.name));
            let epsilon = Atom::var(vakint_symbol!("ε"));
            let difference = (&result - epsilon.pow(Atom::num(-self.pole)) * pole_free).expand();
            assert!(
                difference.is_zero(),
                "{}: the guard changed a correct result: {difference}",
                self.name
            );
        }
        result
    }

    /// Checks a result of `ε^-p` times `loops` one-loop tadpoles at one
    /// vertex against the independent sympy coefficients of the tadpole
    /// power, at every order that they determine: exactly for exact results,
    /// and numerically (with `muvsq = 1`) in both modes.
    ///
    /// In the pySecDec normalization of these settings, `L` unit-mass
    /// tadpoles evaluate to `muvsq^L·exp(L·ε·(log(1/muvsq) - γ_E))·T(ε)^L`,
    /// so at `muvsq = 1` the order `ε^k` of the result is
    /// `Σ_j (-L·γ_E)^j/j!·c_(k+p-j)` with the coefficients `c` of `T^L`.
    fn assert_tadpole_power_values(&self, terms: i64, result: &Atom) {
        assert_eq!(
            self.settings.integral_normalization_factor,
            LoopNormalizationFactor::pySecDec
        );
        let loops = self.loops;
        let fixture = [
            tadpole_series::TADPOLE,
            tadpole_series::TADPOLE_SQUARED,
            tadpole_series::TADPOLE_CUBED,
        ][usize::try_from(loops - 1).unwrap()];
        let series: BTreeMap<i64, Atom> = fixture
            .iter()
            .map(|&(power, sympy)| {
                let text = sympy
                    .replace("**", "^")
                    .replace("zeta(", "symbolica::zeta(")
                    .replace("pi", "𝜋");
                (power, vakint_parse!(text.as_str()).unwrap())
            })
            .collect();
        // The result ends at ε^(terms - loops - 1); the fixture determines
        // the orders through ε^(last - p).
        let last = (terms - loops - 1).min(series.keys().last().unwrap() - self.pole);
        let euler_gamma = vakint_parse!("EulerGamma").unwrap();
        let mut expected = BTreeMap::new();
        for power in -loops - self.pole..=last {
            let mut coefficient = Atom::Zero;
            let mut exponential = Atom::num(1);
            for j in 0_i64.. {
                let Some(value) = series.get(&(power + self.pole - j)) else {
                    break;
                };
                coefficient += &exponential * value;
                exponential = exponential * Atom::num(-loops) * &euler_gamma / Atom::num(j + 1);
            }
            expected.insert(power, coefficient.expand());
        }
        let epsilon = Atom::var(vakint_symbol!("ε"));
        let at_unit_mass = result
            .replace(vakint_parse!("muvsq").unwrap().to_pattern())
            .with(Atom::num(1).to_pattern())
            .expand();
        let actual = laurent_coefficients(&at_unit_mass, &epsilon);
        assert!(
            actual.keys().all(|power| *power >= -loops - self.pole)
                && actual.keys().last() == Some(&(terms - loops - 1)),
            "{}, {terms} terms: orders {:?}",
            self.name,
            actual.keys().collect::<Vec<_>>()
        );
        if self.exact {
            for (power, value) in &expected {
                let difference =
                    (actual.get(power).cloned().unwrap_or(Atom::Zero) - value).expand();
                assert!(
                    difference.is_zero(),
                    "{}, {terms} terms, ε^{power}: differs from the sympy value by {difference}",
                    self.name
                );
            }
        }
        let vakint = test_utils::get_vakint(VakintSettings {
            number_of_terms_in_epsilon_expansion: terms,
            ..self.settings.clone()
        });
        let bits = vakint.settings.get_binary_precision();
        let numbers = |expression: &Atom| -> BTreeMap<i64, Complex<Float>> {
            let mut real = HashMap::<String, Float, ahash::RandomState>::default();
            real.insert("muvsq".into(), Float::with_val(bits, 1));
            let complex = HashMap::<String, Complex<Float>, ahash::RandomState>::default();
            let (central, _) = vakint
                .numerical_evaluation(expression.as_view(), &real, &complex, None)
                .unwrap_or_else(|error| panic!("{}: numerical evaluation: {error}", self.name));
            central.get_epsilon_coefficients().into_iter().collect()
        };
        let actual = numbers(result);
        let reference = numbers(&Atom::add_many(
            expected
                .iter()
                .map(|(power, value)| value * epsilon.pow(Atom::num(*power))),
        ));
        let digits = vakint.settings.run_time_decimal_precision.saturating_sub(4);
        let tolerance = Float::parse(&format!("1e-{digits}"), Some(bits)).unwrap();
        for power in expected.keys() {
            let zero = Complex::new(Float::with_val(bits, 0), Float::with_val(bits, 0));
            let value = actual.get(power).unwrap_or(&zero);
            let target = reference.get(power).unwrap_or(&zero);
            let difference = value.clone() - target.clone();
            let error = difference.re.norm() + difference.im.norm();
            let scale = target.re.norm() + target.im.norm() + Float::with_val(bits, 1);
            assert!(
                error < tolerance.clone() * scale,
                "{}, {terms} terms, ε^{power}: {value} differs from the sympy value {target}",
                self.name
            );
        }
        eprintln!(
            "{}, {terms} terms: ε^{}..ε^{last} equal the sympy values",
            self.name,
            -loops - self.pole
        );
    }
}

/// The Laurent coefficients of an expanded expression in `epsilon`.
fn laurent_coefficients(expression: &Atom, epsilon: &Atom) -> BTreeMap<i64, Atom> {
    let mut coefficients = BTreeMap::<i64, Atom>::new();
    for (monomial, coefficient) in expression.coefficient_list::<i32>(std::slice::from_ref(epsilon))
    {
        let power = match monomial.as_view() {
            AtomView::Num(_) => 0,
            AtomView::Var(_) => 1,
            AtomView::Pow(power) => {
                let exponent = power.get_base_exp().1;
                exponent
                    .to_string()
                    .parse()
                    .unwrap_or_else(|_| panic!("a non-integer power of ε: {exponent}"))
            }
            monomial => panic!("not a power of ε: {monomial}"),
        };
        *coefficients.entry(power).or_insert(Atom::Zero) += coefficient;
    }
    coefficients
}

fn check(case: GuardCase) {
    test_utils::run_multi_lane_acceptance(move || {
        if case.loops >= 4 {
            test_utils::ensure_external_data_loaded();
        }
        let _ = case.evaluate_consistently(case.deepest_terms);

        let missing = test_utils::expect_missing_master_orders(
            case.evaluate(case.deepest_terms + 1, case.pole),
        );
        eprintln!("{}:\n{missing}", case.name);
        // terms + 1 Laurent coefficients from ε^-loops end at ε^(terms - loops).
        assert_eq!(
            missing.requested_order,
            Some(case.deepest_terms - case.loops),
            "{}: {missing}",
            case.name
        );
        let master = missing
            .masters
            .iter()
            .find(|master| master.master.contains(case.master))
            .unwrap_or_else(|| panic!("{}: {} not reported: {missing}", case.name, case.master));
        assert_eq!(
            (master.first_missing_order, master.last_needed_order),
            (case.first_missing_order, Some(case.first_missing_order)),
            "{}: {missing}",
            case.name
        );
    });
}

/// RustRed alone, with masters substituted in `mode`.
fn rustred(mode: RustRedMasterMode) -> VakintSettings {
    rustred_only(mode, NO_FORM)
}

/// The last declared Laurent order `k` of the `loops`-loop master `name` in
/// the data of the engine these settings evaluate with (the one-loop tadpole:
/// `ε^4` up to data v0.2.0, `ε^5` from v0.2.1 on). It is read off the manifest
/// of that data (the orders it lists for the master), so a release that
/// extends the master needs no test change; the listed orders must stay
/// contiguous from `ε^-loops` and cover at least `ε^4`, and the engine must
/// declare exactly the listed orders.
fn declared_through(settings: &VakintSettings, loops: usize, name: &str) -> i64 {
    let (vakint, root) = test_utils::get_vakint_with_data_root(settings.clone());
    let vakint = vakint.vakint;
    let manifest: serde_json::Value = serde_json::from_slice(
        &std::fs::read(root.join(format!("{loops}L/manifest.json")))
            .expect("the manifest of the loaded data"),
    )
    .expect("a JSON manifest");
    let entries: Vec<_> = manifest["masters"]
        .as_array()
        .expect("manifest masters")
        .iter()
        .filter(|entry| entry["name"].as_str() == Some(name))
        .collect();
    let [entry] = entries.as_slice() else {
        panic!("one {loops}-loop master {name} in {root:?}");
    };
    let listed: Vec<i64> = serde_json::from_value(entry["available_epsilon_powers"].clone())
        .expect("the master lists its Laurent orders");
    let first = -(loops as i64);
    assert!(
        listed.starts_with(&(first..=4).collect::<Vec<_>>())
            && listed.windows(2).all(|pair| pair[1] == pair[0] + 1),
        "{loops}-loop {name} orders listed in {root:?}: {listed:?}"
    );
    let id = entry["master_id"].as_str().expect("a master id");
    let masters: Vec<_> = vakint
        .master_symbols()
        .expect("the engine has RustRed data")
        .iter()
        .filter_map(|symbol| vakint.get_master(symbol, 16).ok())
        .filter(|master| master.master_id() == id)
        .collect();
    let [master] = masters.as_slice() else {
        panic!("one engine master {id}");
    };
    assert_eq!(
        master.coefficients().keys().copied().collect::<Vec<_>>(),
        listed,
        "the engine's {name} orders against its manifest in {root:?}"
    );
    *listed.last().unwrap()
}

/// A tadpole case past the declared rows: `case.deepest_terms` already needs
/// the first undeclared order, which the tadpole's Gamma closed form supplies;
/// two more terms are served as well, and every result equals the sympy
/// values.
fn check_past_declared_rows(case: GuardCase) {
    test_utils::run_multi_lane_acceptance(move || {
        for terms in case.deepest_terms..=case.deepest_terms + 2 {
            let result = case.evaluate_consistently(terms);
            case.assert_tadpole_power_values(terms, &result);
        }
    });
}

#[test]
fn rustred_one_loop_tadpole_symbolic() {
    // The tadpole is declared through ε^k: with the pole ε^-1, k + 2 terms
    // from ε^-1 (through ε^k) need it through ε^(k+1).
    let settings = rustred(RustRedMasterMode::Symbolic);
    let known_through = declared_through(&settings, 1, "P1");
    check_past_declared_rows(GuardCase {
        name: "RustRed 1L tadpole, symbolic masters",
        settings,
        loops: 1,
        integral: ONE_LOOP_TADPOLE,
        pole: 1,
        deepest_terms: known_through + 2,
        master: "1-loop",
        first_missing_order: known_through + 1,
        exact: true,
    });
}

#[test]
fn rustred_one_loop_tadpole_numerical() {
    // With the pole ε^-2, k + 1 terms from ε^-1 (through ε^(k-1)) need the
    // tadpole through ε^(k+1).
    let settings = rustred(RustRedMasterMode::Numerical);
    let known_through = declared_through(&settings, 1, "P1");
    check_past_declared_rows(GuardCase {
        name: "RustRed 1L tadpole, numerical masters (default engine)",
        settings,
        loops: 1,
        integral: ONE_LOOP_TADPOLE,
        pole: 2,
        deepest_terms: known_through + 1,
        master: "1-loop",
        first_missing_order: known_through + 1,
        exact: false,
    });
}

#[test]
fn rustred_tadpole_products_at_four_loop_forest_depth() {
    // A four-loop counterterm forest asks every vacuum integral for five
    // Laurent terms; counterterm insertions give the lower-loop tadpole
    // products poles that then need the one-loop tadpole through ε^6, two
    // tadpoles through ε^4 and three through ε^3, past their declared rows.
    for mode in [RustRedMasterMode::Symbolic, RustRedMasterMode::Numerical] {
        for (loops, integral, pole) in [
            (1, ONE_LOOP_TADPOLE, 3),
            (2, TWO_LOOP_TADPOLES, 2),
            (3, THREE_LOOP_TADPOLES, 2),
        ] {
            let case = GuardCase {
                name: "RustRed tadpole product at the four-loop forest depth",
                settings: rustred(mode),
                loops,
                integral,
                pole,
                deepest_terms: 5,
                master: "",
                first_missing_order: 0,
                exact: mode == RustRedMasterMode::Symbolic,
            };
            test_utils::run_multi_lane_acceptance(move || {
                let result = case.evaluate_consistently(case.deepest_terms);
                case.assert_tadpole_power_values(case.deepest_terms, &result);
            });
        }
    }
}

#[test]
fn rustred_two_loop_sunset_symbolic() {
    // The sunset is known through ε^k: with the pole ε^-1, k + 2 terms from
    // ε^-2 (through ε^(k-1)) need it through ε^k; one more needs ε^(k+1).
    let settings = rustred(RustRedMasterMode::Symbolic);
    let known_through = declared_through(&settings, 2, "P2");
    check(GuardCase {
        name: "RustRed 2L sunset, symbolic masters",
        settings,
        loops: 2,
        integral: TWO_LOOP_SUNSET,
        pole: 1,
        deepest_terms: known_through + 2,
        master: "2-loop",
        first_missing_order: known_through + 1,
        exact: true,
    });
}

#[test]
fn rustred_two_loop_sunset_numerical() {
    // With the pole ε^-2, k + 1 terms from ε^-2 (through ε^(k-2)) need the
    // sunset through ε^k; one more needs ε^(k+1).
    let settings = rustred(RustRedMasterMode::Numerical);
    let known_through = declared_through(&settings, 2, "P2");
    check(GuardCase {
        name: "RustRed 2L sunset, numerical masters (default engine)",
        settings,
        loops: 2,
        integral: TWO_LOOP_SUNSET,
        pole: 2,
        deepest_terms: known_through + 1,
        master: "2-loop",
        first_missing_order: known_through + 1,
        exact: false,
    });
}

#[test]
fn rustred_three_loop_mercedes() {
    // The vendored Mercedes master is known through ε^2.
    check(GuardCase {
        name: "RustRed 3L Mercedes, symbolic masters",
        settings: rustred(RustRedMasterMode::Symbolic),
        loops: 3,
        integral: THREE_LOOP_MERCEDES,
        pole: 1,
        deepest_terms: 5,
        master: "3-loop",
        first_missing_order: 3,
        exact: true,
    });
}

#[test]
fn rustred_four_loop_clover() {
    // The clover is the four-loop master PR1 (FMFT's tadpole^4), shipped in
    // the external data through ε^2.
    check(GuardCase {
        name: "RustRed 4L clover (master PR1), numerical masters",
        settings: rustred(RustRedMasterMode::Numerical),
        loops: 4,
        integral: FOUR_LOOP_CLOVER,
        pole: 1,
        deepest_terms: 6,
        master: "4-loop",
        first_missing_order: 3,
        exact: false,
    });
}

#[test]
fn alphaloop_one_loop_tadpole() {
    // alphaLoop's `uvid(1,1) = ε·tadpole` ends in `alarmt1m3·ε^4`.
    check(GuardCase {
        name: "alphaLoop 1L tadpole",
        settings: VakintSettings {
            evaluation_order: EvaluationOrder::alphaloop_only(),
            ..VakintSettings::default()
        },
        loops: 1,
        integral: ONE_LOOP_TADPOLE,
        pole: 1,
        deepest_terms: 3,
        master: "uvid(1,1)",
        first_missing_order: 4,
        exact: false,
    });
}

#[test]
fn matad_three_loop_mercedes() {
    // MATAD's `miD6` ends in `ε^3·Oep(3,D6)`.
    check(GuardCase {
        name: "MATAD 3L Mercedes",
        settings: VakintSettings {
            evaluation_order: EvaluationOrder::matad_only(None),
            ..VakintSettings::default()
        },
        loops: 3,
        integral: THREE_LOOP_MERCEDES,
        pole: 2,
        deepest_terms: 4,
        master: "D6",
        first_missing_order: 3,
        exact: false,
    });
}
