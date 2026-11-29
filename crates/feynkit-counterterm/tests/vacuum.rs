//! The closed-form vacuum integrals against the report's independent values:
//! eq:logpole and the poles of the power-divergent cases (03_setup,
//! sec:integrals), and the complete massive tadpole of 05c (eq:bl-ml-GS),
//! `int_k 1/(k^2 - m^2) = i/(16 pi^2) m^2 (1/eps + 1 - log(m^2/mu^2)) + O(eps)`.

use feynkit_counterterm::VacuumIntegral;
use symbolica::{
    atom::{Atom, AtomCore, FunctionBuilder, Symbol},
    symbol,
};

fn eps() -> Symbol {
    symbol!("vacuum_test::eps")
}

fn mass_squared() -> Atom {
    Atom::var(symbol!("vacuum_test::M2"))
}

fn scale_squared() -> Atom {
    Atom::var(symbol!("vacuum_test::mu2"))
}

/// The Laurent coefficients of the integral through `eps^depth`, from `eps^-1`.
fn laurent(integral: VacuumIntegral, depth: u32) -> Vec<Atom> {
    let universal =
        VacuumIntegral::universal_series(eps(), &mass_squared(), &scale_squared(), depth + 1);
    let series = (integral.rational_factor(eps(), &mass_squared()) * universal)
        .series(eps(), Atom::Zero, i64::from(depth))
        .unwrap()
        .to_atom();
    let shifted = (series * Atom::var(eps())).expand();
    (0..=depth + 1)
        .map(|power| {
            let mut value = shifted.clone();
            for _ in 0..power {
                value = value.derivative(eps());
            }
            let factorial = (1..=i64::from(power)).product::<i64>();
            (value.replace(Atom::var(eps())).with(Atom::Zero) / Atom::num(factorial)).expand()
        })
        .collect()
}

#[test]
fn logarithmic_poles_are_universal() {
    for a in 0..5 {
        let pole = &laurent(VacuumIntegral::new(a, a + 2).unwrap(), 0)[0];
        assert_eq!(pole, &Atom::num(1), "a = {a}");
    }
}

#[test]
fn power_divergent_poles_match_the_report() {
    let m2 = mass_squared();
    for a in 0..5i64 {
        let au = u32::try_from(a).unwrap();
        let quadratic = &laurent(VacuumIntegral::new(au, au + 1).unwrap(), 0)[0];
        assert_eq!(quadratic, &(Atom::num(a + 1) * &m2).expand(), "a = {a}");
        if a >= 1 {
            let quartic = &laurent(VacuumIntegral::new(au, au).unwrap(), 0)[0];
            assert_eq!(
                quartic,
                &(Atom::num(a * (a + 1)) * m2.pow(Atom::num(2)) / Atom::num(2)).expand(),
                "a = {a}"
            );
        }
    }
}

#[test]
fn massive_tadpole_matches_its_complete_expansion() {
    let coefficients = laurent(VacuumIntegral::new(0, 1).unwrap(), 0);
    let log = FunctionBuilder::new(Symbol::LOG)
        .add_arg(mass_squared() / scale_squared())
        .finish();
    assert_eq!(coefficients[0], mass_squared());
    assert_eq!(
        coefficients[1],
        (mass_squared() * (Atom::num(1) - log)).expand()
    );
}

#[test]
fn convergent_integrals_have_no_pole() {
    let coefficients = laurent(VacuumIntegral::new(0, 3).unwrap(), 0);
    assert_eq!(coefficients[0], Atom::Zero);
    // int 1/(k^2 - M^2)^3 = -i/(16 pi^2) / (2 M^2)
    assert_eq!(
        coefficients[1],
        (Atom::num(-1) / (Atom::num(2) * mass_squared())).expand()
    );
    assert!(VacuumIntegral::new(0, 0).is_err());
}
