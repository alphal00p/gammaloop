//! Laurent orders of masters whose exact basis expression is a closed form in
//! Gamma functions, past the rows their data declares, and the run-time check
//! that such a closed form reproduces the declared rows before it is used.
//!
//! The references are the sympy coefficients of the unit-mass one-loop
//! tadpole `T(ε) = -Gam(1,1)/(ep*(ep-1))` and of `T²`, `T³` in
//! `tests/support/tadpole_series.rs` (with their derivation).

use super::super::data::RustRedData;
use super::*;
use std::collections::HashMap;
use symbolica::domains::float::{Complex, Float, Real};

#[path = "../../tests/support/tadpole_series.rs"]
mod tadpole_series;
use tadpole_series::{TADPOLE, TADPOLE_CUBED, TADPOLE_SQUARED};

/// A sympy coefficient of [`tadpole_series`] in the constants of the master
/// rows.
fn reference(sympy: &str) -> Atom {
    let text = sympy
        .replace("**", "^")
        .replace("zeta(", "symbolica::zeta(")
        .replace("pi", "𝜋");
    crate::hpl::normalize_constants(vk_parse!(&text).unwrap().as_view()).unwrap()
}

fn assert_same(actual: &Atom, expected: &Atom, context: &str) {
    let difference = (actual - expected).expand();
    assert!(
        difference.is_zero(),
        "{context}: {actual} != {expected} (difference {difference})"
    );
}

/// The vendored masters whose exact basis expression is the tadpole, the
/// tadpole product or (sixteen three-loop keys) the tadpole cube; every other
/// vendored master involves another master.
fn is_tadpole_power(loops: usize, name: &str) -> bool {
    const THREE_LOOP: [&str; 16] = [
        "P1", "P2", "P3", "P5", "P6", "P7", "P9", "P11", "P15", "P16", "P17", "P19", "P20", "P25",
        "P27", "P31",
    ];
    (loops < 3 && name == "P1") || (loops == 3 && THREE_LOOP.contains(&name))
}

/// The vendored tadpole powers ([`is_tadpole_power`]), by loop count and name.
fn tadpole_powers(data: &RustRedData) -> BTreeMap<(usize, String), (&Atom, &Master)> {
    data.masters
        .masters
        .iter()
        .map(|(symbol, master)| {
            let name = master.metadata["name"].as_str().unwrap().to_owned();
            ((master.loop_count, name), (symbol, master))
        })
        .filter(|((loops, name), _)| is_tadpole_power(*loops, name))
        .collect()
}

#[test]
fn gamma_closed_forms_reproduce_every_declared_row() {
    crate::Vakint::initialize_vakint_symbols();
    let data = RustRedData::vendored().unwrap();
    let masters = tadpole_powers(&data);
    assert_eq!(masters.len(), 18);
    for master in data.masters.masters.values() {
        let name = master.metadata["name"].as_str().unwrap();
        assert_eq!(
            master.gamma_closed_form().is_some(),
            is_tadpole_power(master.loop_count, name),
            "{}L {name}: {:?}",
            master.loop_count,
            master.basis_expression()
        );
    }
    let mut compared = 0;
    for ((loops, name), (_, master)) in &masters {
        let first = master.leading_power().unwrap();
        let known = master.known_through(first);
        let derived = master
            .gamma_closed_form_orders(first, known + 2)
            .unwrap()
            .unwrap();
        assert_eq!(
            derived.keys().copied().collect::<Vec<_>>(),
            (first..=known + 2).collect::<Vec<_>>()
        );
        for (power, coefficient) in &master.coefficients {
            let row = vk_parse!(coefficient.exact.as_ref().unwrap()).unwrap();
            let row = crate::hpl::normalize_constants(row.as_view()).unwrap();
            assert_same(
                &derived[power],
                &row,
                &format!("{loops}L {name} declared row ε^{power}"),
            );
            compared += 1;
        }
    }
    // 1L ε^-1..ε^5, 2L ε^-2..ε^3, sixteen 3L ε^-3..ε^2.
    assert_eq!(compared, 7 + 6 + 16 * 6);
}

#[test]
fn every_vendored_closed_form_passes_the_run_time_check() {
    // The check `finalize` runs before it derives an order from a closed
    // form: the eighteen tadpole powers reproduce every one of their declared
    // rows (all exact), and no other vendored master is Gamma-only.
    crate::Vakint::initialize_vakint_symbols();
    let data = RustRedData::vendored().unwrap();
    let mut checked = 0;
    for master in data.masters.masters.values() {
        let name = master.metadata["name"].as_str().unwrap();
        let context = format!("{}L {name}", master.loop_count);
        match master.gamma_closed_form_check() {
            GammaClosedForm::Consistent { rows } => {
                assert!(is_tadpole_power(master.loop_count, name), "{context}");
                assert!(
                    master.coefficients.values().all(|row| row.exact.is_some()),
                    "{context}"
                );
                assert_eq!(*rows, master.coefficients.len(), "{context}");
                checked += rows;
            }
            GammaClosedForm::Absent => {
                assert!(!is_tadpole_power(master.loop_count, name), "{context}");
            }
            GammaClosedForm::Rejected(mismatch) => panic!("{context}: {mismatch}"),
        }
    }
    assert_eq!(checked, 7 + 6 + 16 * 6);
}

/// A catalogue with one one-loop master: the vendored tadpole (its exact
/// basis expression and its declared rows), with the exact row `ε^altered`
/// doubled when it is given.
fn tadpole_catalog(altered: Option<i64>) -> (MasterCatalog, Atom) {
    let data = RustRedData::vendored().unwrap();
    let tadpole = tadpole_powers(&data)[&(1, "P1".to_owned())].1;
    let (mut catalog, symbol) = super::tests::catalog(None, 60);
    let master = catalog.masters.get_mut(&symbol).unwrap();
    master.metadata = serde_json::json!({
        "name": "P1",
        "exact_basis_expression": tadpole.metadata["exact_basis_expression"],
    });
    master.coefficients = tadpole
        .coefficients
        .iter()
        .map(|(&power, row)| {
            let exact = row.exact.as_ref().map(|formula| match altered {
                Some(altered) if altered == power => format!("2*({formula})"),
                _ => formula.clone(),
            });
            let row = Coefficient {
                exact,
                numerical: row.numerical.clone(),
                significant_digits: row.significant_digits,
                absolute_error: row.absolute_error.clone(),
                error_is_bounded: row.error_is_bounded,
            };
            (power, row)
        })
        .collect();
    (catalog, symbol)
}

fn tadpole_settings(terms: i64) -> VakintSettings {
    VakintSettings {
        epsilon_symbol: "ep".into(),
        run_time_decimal_precision: 60,
        number_of_terms_in_epsilon_expansion: terms,
        ..Default::default()
    }
}

/// The consistency checks this thread has run so far.
fn checks_run() -> usize {
    GAMMA_CLOSED_FORM_CHECKS.with(std::cell::Cell::get)
}

#[test]
fn a_closed_form_that_contradicts_a_declared_row_is_not_used() {
    crate::Vakint::initialize_vakint_symbols();
    let epsilon = vk_parse!("ep").unwrap();
    let (catalog, symbol) = tadpole_catalog(Some(3));
    let master = &catalog.masters[&symbol];
    let rows = master.known_through(-1);
    assert_eq!(rows, 5);
    let finalize = |pole: i64, terms: i64, mode| {
        let input = epsilon.pow(Atom::num(-pole)) * &symbol;
        catalog.finalize(input, &tadpole_settings(terms), 1, mode)
    };
    let before = checks_run();

    // Within the declared rows nothing needs the closed form: the result is
    // the rows as declared, the doubled ε^3 row included, and nothing is
    // checked.
    let declared = finalize(0, rows + 2, RustRedMasterMode::Symbolic).unwrap();
    let mut expected = Atom::Zero;
    for (power, sympy) in TADPOLE.iter().filter(|(power, _)| *power <= rows) {
        let factor = if *power == 3 { 2 } else { 1 };
        expected += Atom::num(factor) * reference(sympy) * epsilon.pow(Atom::num(*power));
    }
    assert_same(&declared, &expected, "within the rows");
    assert_eq!(checks_run(), before);
    assert!(master.closed_form.get().is_none());

    // Past the rows: the check runs once, finds the ε^3 row, and the master
    // ends at its rows; the guard refuses the bare master and the master
    // behind a pole exactly as for a master without a closed form.
    for (pole, terms, mode) in [
        (0, rows + 3, RustRedMasterMode::Symbolic),
        (1, rows + 2, RustRedMasterMode::Symbolic),
        (3, 5, RustRedMasterMode::Symbolic),
        (3, 5, RustRedMasterMode::Numerical),
        (0, rows + 5, RustRedMasterMode::Numerical),
    ] {
        let missing = crate::truncation_guard::expect_missing_orders(
            finalize(pole, terms, mode).unwrap_err(),
        );
        assert_eq!(
            missing
                .masters
                .iter()
                .map(|missing| missing.first_missing_order)
                .collect::<Vec<_>>(),
            [rows + 1],
            "pole {pole}, {terms} terms, {mode:?}: {missing}"
        );
        assert_eq!(checks_run(), before + 1, "the check runs once");
    }
    let GammaClosedForm::Rejected(mismatch) = master.gamma_closed_form_check() else {
        panic!("not rejected: {:?}", master.closed_form.get());
    };
    assert_eq!(mismatch.basis, "-Gam(1,1)/(ep*(ep-1))");
    assert!(
        mismatch.master.contains("test-master (1-loop P1"),
        "{mismatch}"
    );
    assert_eq!(mismatch.disagreements.len(), 1, "{mismatch}");
    assert!(
        mismatch.disagreements[0].starts_with("ε^3: declared "),
        "{mismatch}"
    );
    assert!(master.gamma_closed_form().is_none());
    assert!(master.gamma_closed_form_orders(6, 6).unwrap().is_none());
    assert_eq!(checks_run(), before + 1);

    // The same catalogue with the rows as declared: the check passes once,
    // and the orders past the rows are served with the reference values.
    let (catalog, symbol) = tadpole_catalog(None);
    let before = checks_run();
    // ε^-3·T with 5 and 6 terms needs T through ε^6 and ε^7 (the fixture's
    // last order).
    for terms in [5, 6] {
        let input = Atom::var(vk_symbol!("ep")).pow(Atom::num(-3)) * &symbol;
        let result = catalog
            .finalize(
                input,
                &tadpole_settings(terms),
                1,
                RustRedMasterMode::Symbolic,
            )
            .unwrap();
        let mut expected = Atom::Zero;
        for (power, sympy) in TADPOLE.iter().filter(|(power, _)| power - 3 < terms - 1) {
            expected += reference(sympy) * epsilon.pow(Atom::num(power - 3));
        }
        assert_same(&result, &expected, &format!("{terms} terms past the rows"));
        assert_eq!(checks_run(), before + 1, "the check runs once");
    }
    assert!(matches!(
        catalog.masters[&symbol].gamma_closed_form_check(),
        GammaClosedForm::Consistent { rows: 7 }
    ));
    assert_eq!(checks_run(), before + 1);
}

#[test]
fn gamma_closed_forms_match_an_independent_expansion() {
    crate::Vakint::initialize_vakint_symbols();
    let data = RustRedData::vendored().unwrap();
    for ((loops, name), (_, master)) in tadpole_powers(&data) {
        let fixture = [TADPOLE, TADPOLE_SQUARED, TADPOLE_CUBED][loops - 1];
        let (first, last) = (fixture[0].0, fixture[fixture.len() - 1].0);
        let derived = master
            .gamma_closed_form_orders(first, last)
            .unwrap()
            .unwrap();
        for (power, sympy) in fixture {
            assert_same(
                &derived[power],
                &reference(sympy),
                &format!("{loops}L {name} ε^{power}"),
            );
        }
        // A request that starts past the rows returns exactly its orders.
        let tail = master
            .gamma_closed_form_orders(last, last)
            .unwrap()
            .unwrap();
        assert_eq!(tail.len(), 1);
        assert_same(&tail[&last], &derived[&last], "single order");
    }
}

/// `ε^-pole` times the `loops`-loop tadpole power of the vendored data,
/// finalized with `terms` Laurent terms in `mode`.
fn finalize_tadpole_power(
    loops: usize,
    pole: i64,
    terms: i64,
    mode: RustRedMasterMode,
) -> (Atom, Arc<RustRedData>) {
    crate::Vakint::initialize_vakint_symbols();
    let data = RustRedData::vendored().unwrap();
    let symbol = tadpole_powers(&data)[&(loops, "P1".to_owned())].0.clone();
    let settings = VakintSettings {
        epsilon_symbol: "ep".into(),
        run_time_decimal_precision: 60,
        number_of_terms_in_epsilon_expansion: terms,
        ..Default::default()
    };
    let input = vk_parse!("ep").unwrap().pow(Atom::num(-pole)) * symbol;
    let result = data
        .masters
        .finalize(input, &settings, loops, mode)
        .unwrap_or_else(|error| panic!("{loops}L tadpole power, pole {pole}: {error}"));
    (result, data)
}

#[test]
fn finalize_extends_gamma_masters_past_their_rows() {
    // The depths a four-loop counterterm forest asks for with five Laurent
    // terms: the tadpole to ε^6, its square to ε^4 and its cube to ε^3, each
    // one or more orders past the vendored rows (ε^5, ε^3, ε^2).
    let epsilon = vk_parse!("ep").unwrap();
    for (loops, pole, fixture) in [
        (1, 3, TADPOLE),
        (2, 2, TADPOLE_SQUARED),
        (3, 2, TADPOLE_CUBED),
    ] {
        let terms = 5;
        let target = terms - loops as i64 - 1;
        let mut expected = Atom::Zero;
        for (power, sympy) in fixture {
            if power - pole <= target {
                expected += reference(sympy) * epsilon.pow(Atom::num(power - pole));
            }
        }
        let (symbolic, data) =
            finalize_tadpole_power(loops, pole, terms, RustRedMasterMode::Symbolic);
        assert_same(&symbolic, &expected, &format!("{loops}L symbolic"));

        let (numerical, _) =
            finalize_tadpole_power(loops, pole, terms, RustRedMasterMode::Numerical);
        let settings = VakintSettings {
            epsilon_symbol: "ep".into(),
            run_time_decimal_precision: 60,
            number_of_terms_in_epsilon_expansion: terms,
            ..Default::default()
        };
        let evaluated = crate::precision::evaluate_series(
            numerical.as_view(),
            vk_symbol!("ep"),
            &HashMap::new(),
            &settings,
            Some(&data.masters),
        )
        .unwrap()
        .to_atom(vk_symbol!("ep"))
        .unwrap();
        let bits = settings.get_binary_precision();
        let values = |expression: &Atom| {
            expression
                .coefficient_list::<i32>(std::slice::from_ref(&epsilon))
                .into_iter()
                .map(|(monomial, coefficient)| {
                    let value = coefficient
                        .evaluate_with_prec(&HashMap::<Atom, Complex<Float>>::new(), bits)
                        .unwrap();
                    (monomial, value)
                })
                .collect::<BTreeMap<_, _>>()
        };
        let (actual, reference) = (values(&evaluated), values(&expected));
        assert_eq!(
            actual.keys().collect::<Vec<_>>(),
            reference.keys().collect::<Vec<_>>(),
            "{loops}L numerical orders"
        );
        for (monomial, expected) in &reference {
            let difference = actual[monomial].clone() - expected.clone();
            let error = difference.re.norm() + difference.im.norm();
            let tolerance = Float::parse("1e-50", Some(bits)).unwrap()
                * (expected.re.norm() + Float::with_val(bits, 1));
            assert!(
                error < tolerance,
                "{loops}L numerical {monomial}: error {error}"
            );
        }
    }
}

#[test]
fn masters_without_a_gamma_closed_form_are_still_refused_past_their_rows() {
    crate::Vakint::initialize_vakint_symbols();
    let data = RustRedData::vendored().unwrap();
    let catalog = &data.masters;
    let mut refused = 0;
    for (symbol, master) in &catalog.masters {
        let loops = master.loop_count;
        if is_tadpole_power(loops, master.metadata["name"].as_str().unwrap()) {
            continue;
        }
        let first = master.leading_power().unwrap();
        let known = master.known_through(first);
        // The bare master one order past its rows, and the same order
        // reached through a pole of its coefficient.
        for (pole, terms) in [(0, known + 2 + loops as i64), (1, known + 1 + loops as i64)] {
            let settings = VakintSettings {
                epsilon_symbol: "ep".into(),
                number_of_terms_in_epsilon_expansion: terms,
                ..Default::default()
            };
            let input = vk_parse!("ep").unwrap().pow(Atom::num(-pole)) * symbol;
            let error = catalog
                .finalize(input, &settings, loops, RustRedMasterMode::Symbolic)
                .unwrap_err();
            let missing = crate::truncation_guard::expect_missing_orders(error);
            assert_eq!(
                missing
                    .masters
                    .iter()
                    .map(|missing| missing.first_missing_order)
                    .collect::<Vec<_>>(),
                [known + 1],
                "{} with pole {pole}: {missing}",
                master.identity
            );
        }
        refused += 1;
    }
    // The two-loop sunset and twenty-two three-loop masters.
    assert_eq!(refused, 23);
}

#[test]
fn only_exact_gamma_only_bases_are_closed_forms() {
    let (catalog, symbol) = super::tests::catalog(Some("2"), 80);
    let template = &catalog.masters[&symbol];
    let with_basis = |basis: Option<&str>| Master {
        identity: template.identity.clone(),
        loop_count: 1,
        coefficients: BTreeMap::new(),
        graph: template.graph.clone(),
        metadata: match basis {
            Some(basis) => serde_json::json!({ "exact_basis_expression": basis }),
            None => serde_json::Value::Null,
        },
        data: None,
        parsed_basis: OnceLock::new(),
        parsed_names: OnceLock::new(),
        closed_form: OnceLock::new(),
    };
    for basis in [
        "-Gam(1,1)/(ep*(ep-1))",
        "(Gam(1,1)/(ep*(ep-1)))^2",
        "Gam(-1,2)*Gam(3,-1)/ep^2+1/3",
        "Gam(2,0)",
    ] {
        let master = with_basis(Some(basis));
        assert!(master.gamma_only_basis().is_some(), "{basis}");
        // Without a declared exact row nothing confirms the expression, so
        // it is not used as the closed form of the master.
        let GammaClosedForm::Rejected(mismatch) = master.gamma_closed_form_check() else {
            panic!("{basis}: {:?}", master.closed_form.get());
        };
        assert_eq!(
            mismatch.disagreements,
            ["no declared exact row to compare it with"],
            "{basis}"
        );
        assert!(master.gamma_closed_form().is_none(), "{basis}");
    }
    for basis in [
        None,
        Some("(-Gam(1,1)/(ep*(ep-1)))*(-miT111)"),
        Some("miD6"),
        Some("Gam(1,1)*Sqrt(3)/ep"),
        Some("Gam(1,1)*0.5/ep"),
        Some("Gam(0,0)/ep"),
        Some("Gam(1/2,1)/ep"),
        Some("Gam(1,1,1)/ep"),
        Some("Gam(1,1)/(ep*(ep-x))"),
    ] {
        let master = with_basis(basis);
        assert!(master.gamma_only_basis().is_none(), "{basis:?}");
        assert!(matches!(
            master.gamma_closed_form_check(),
            GammaClosedForm::Absent
        ));
        assert!(master.gamma_closed_form().is_none(), "{basis:?}");
        assert!(
            master.gamma_closed_form_orders(0, 3).unwrap().is_none(),
            "{basis:?}"
        );
    }
    // By hand, with exp(γ_E z)·Γ(1+z) = 1 + O(z²):
    // Gam(-1,2) = exp(γ_E z)Γ(1+z)/(z(z-1)) = -1/(2ε) - 1 + O(ε) for z = 2ε,
    // Gam(3,-1) = (1-ε)(2-ε)·exp(-γ_E ε)Γ(1-ε) = 2 - 3ε + O(ε²),
    // so Gam(-1,2)·Gam(3,-1)/ε² = -1/ε³ - 1/(2ε²) + O(1/ε).
    let master = with_basis(Some("Gam(-1,2)*Gam(3,-1)/ep^2+1/3"));
    let basis = master.gamma_only_basis().unwrap();
    let orders = master.gamma_basis_orders(basis, -3, -2).unwrap();
    assert_same(&orders[&-3], &Atom::num(-1), "ε^-3");
    assert_same(&orders[&-2], &Atom::num((-1, 2)), "ε^-2");
}
