//! The regularised classical action of `action.rs`.
//!
//! What the conventions do not cover is refused by name before any action, BRST
//! structure or rule is built: other gauge groups and representations, another
//! chirality, non-renormalisable terms (in the specification and in an action
//! supplied by hand), another gauge fixing, another regularisation. The
//! covariant derivative and the field strength are pinned against hand-typed
//! densities (sign of `D`, `+ g f` in `F`); the full action against the
//! oracle's `S0` (`tests/brst.rs`) and the 174 hand-written rules
//! (`tests/rules.rs`).

mod action_support;
mod engine_support;

use action_support::{equal_in, zero_in};
use engine_support::model;
use feynkit_renorm::{
    action::{
        ActionError, check_renormalisable, classical_action, classical_sectors,
        covariant_derivative, field_strength,
    },
    brst::Brst,
    fields::Space,
    functional::{Density, LocalFunctional, Occurrence, coupling, fresh, heads},
    groups::{GroupError, builders::slot_labels},
    spec::{Model, SpecError},
};
use symbolica::{
    atom::{Atom, AtomCore},
    domains::rational::Rational,
};

fn one_family_text() -> String {
    Model::builtin_text("sm_one_family").unwrap().to_owned()
}

fn replaced(old: &str, new: &str) -> String {
    let text = one_family_text();
    assert!(text.contains(old), "{old}");
    text.replace(old, new)
}

/// Section 9 of the conventions sheet, each refused by its named error (never accepted, never a bare failure).
#[test]
fn what_is_not_covered_is_refused_by_name() {
    // another gauge group
    let so10 = replaced(
        r#"G = { group = "SU(3)", coupling = "g_s" }"#,
        r#"G = { group = "SO(10)", coupling = "g_s" }"#,
    );
    assert!(matches!(
        Model::from_toml(&so10),
        Err(SpecError::Group {
            source: GroupError::UnsupportedGroup(_),
            ..
        })
    ));
    // another representation: the 6 of SU(3)
    let six = replaced(
        r#"U = { chirality = "R", G = "F", B = "2/3" }"#,
        r#"U = { chirality = "R", G = "6", B = "2/3" }"#,
    );
    assert!(matches!(
        Model::from_toml(&six),
        Err(SpecError::Representation {
            source: GroupError::UnsupportedRepresentation { .. },
            ..
        })
    ));
    // another chirality (a Dirac fermion)
    let dirac = replaced(
        r#"E = { chirality = "R", B = "-1" }"#,
        r#"E = { chirality = "D", B = "-1" }"#,
    );
    assert!(matches!(
        Model::from_toml(&dirac),
        Err(SpecError::UnsupportedChirality { .. })
    ));
    // a non-renormalisable term: (H^dag H)^3
    let text = replaced("lambda = {}", "lambda = {}\nc6 = {}");
    let dim6 = format!(
        "{text}\n[[potential]]\ncoupling = \"c6\"\nbilinears = [[\"H\", \"H\"], [\"H\", \"H\"], [\"H\", \"H\"]]\n"
    );
    assert!(matches!(
        Model::from_toml(&dim6),
        Err(SpecError::NonRenormalisable { .. })
    ));
    // another gauge fixing
    let axial = replaced(r#"kind = "linear_covariant""#, r#"kind = "axial""#);
    assert!(matches!(
        Model::from_toml(&axial),
        Err(SpecError::UnsupportedGaugeFixing(_))
    ));
    // another regularisation: NDR, no sterile partners, a full gauge vertex, a four-dimensional kinetic term
    for (old, new) in [
        (r#"scheme = "BMHV""#, r#"scheme = "NDR""#),
        ("sterile_partners = true", "sterile_partners = false"),
        (
            r#"gauge_vertex = "barred_physical""#,
            r#"gauge_vertex = "full""#,
        ),
        (
            r#"fermion_kinetic = "d_dimensional""#,
            r#"fermion_kinetic = "four_dimensional""#,
        ),
        (
            r#"bosonic = "d_dimensional""#,
            r#"bosonic = "four_dimensional""#,
        ),
    ] {
        let other = replaced(old, new);
        assert!(
            matches!(
                Model::from_toml(&other),
                Err(SpecError::UnsupportedRegularisation { .. })
            ),
            "{new}"
        );
    }
    // the unchanged document is accepted and builds the BRST structure
    let m = Model::from_toml(&one_family_text()).unwrap();
    assert!(!Brst::new(&m).action().unwrap().is_zero());
}

/// An action supplied by hand that is not renormalisable, or not an even ghost-number-zero functional, is refused
/// by name ([`ActionError::NonRenormalisable`], [`ActionError::NotAnAction`]); the derived action is accepted.
#[test]
fn an_action_supplied_by_hand_is_checked() {
    let m = model("sm_one_family");
    let f = m.fields();
    let s = classical_action(&m).unwrap();
    check_renormalisable(&m, &s).unwrap();
    assert!(Brst::with_classical(&m, s.clone()).is_ok());
    let labels = slot_labels(f, "H").unwrap();
    let hh = Density::monomial(
        f,
        Atom::num(1),
        vec![
            Occurrence::new("Hdag", labels.clone()),
            Occurrence::new("H", labels),
        ],
    )
    .unwrap();
    let six =
        LocalFunctional::integrate(hh.product(f, &hh).unwrap().product(f, &hh).unwrap()).unwrap();
    assert!(matches!(
        Brst::with_classical(&m, six),
        Err(ActionError::NonRenormalisable { .. })
    ));
    let mu = fresh(&Space::Lorentz);
    let ghost = LocalFunctional::integrate(
        Density::monomial(
            f,
            Atom::num(1),
            vec![
                Occurrence::new("gh_B", vec![]),
                Occurrence::new("B", vec![mu.clone()]).with_derivatives(vec![mu]),
            ],
        )
        .unwrap(),
    )
    .unwrap();
    assert!(matches!(
        check_renormalisable(&m, &ghost),
        Err(ActionError::NotAnAction(_))
    ));
}

/// The conventions, by hand: `D_mu H = d_mu H - i g T^a W^a_mu H - i gp/2 B_mu H`; a flipped sign of `D` is
/// seen. Probed with `int Hdag B_mu (D_mu H)` (no free label).
#[test]
fn the_covariant_derivative_is_the_hand_written_one() {
    let m = model("sm_one_family");
    let f = m.fields();
    let h = heads();
    let mu = fresh(&Space::Lorentz);
    let labels = slot_labels(f, "H").unwrap();
    let mine = covariant_derivative(&m, "H", &mu, &labels).unwrap();
    let (a, j) = (
        fresh(&Space::Adjoint {
            factor: "W".into(),
            dim: 3,
        }),
        fresh(&f.field("H").unwrap().slots[0].space),
    );
    let g = Atom::var(coupling(&m, "W").unwrap());
    let gp = Atom::var(coupling(&m, "B").unwrap());
    let reference = |sign: i64| -> Density {
        let i = Atom::i() * Atom::num(sign);
        &(&Density::monomial(
            f,
            Atom::num(1),
            vec![Occurrence::new("H", labels.clone()).with_derivatives(vec![mu.clone()])],
        )
        .unwrap()
            - &Density::monomial(
                f,
                &i * &g * h.t.call((&a, &labels[0], &j)),
                vec![
                    Occurrence::new("W", vec![mu.clone(), a.clone()]),
                    Occurrence::new("H", vec![j.clone()]),
                ],
            )
            .unwrap())
            - &Density::monomial(
                f,
                &i * &gp * Atom::num(Rational::new(1, 2)),
                vec![
                    Occurrence::new("B", vec![mu.clone()]),
                    Occurrence::new("H", labels.clone()),
                ],
            )
            .unwrap()
    };
    let probe = Density::monomial(
        f,
        Atom::num(1),
        vec![
            Occurrence::new("Hdag", labels.clone()),
            Occurrence::new("B", vec![mu.clone()]),
        ],
    )
    .unwrap();
    let close = |d: &Density| LocalFunctional::integrate(probe.product(f, d).unwrap()).unwrap();
    assert!(zero_in(&m, &close(&(&mine - &reference(1))), &[4, 6, 8]));
    assert!(!zero_in(&m, &close(&(&mine - &reference(-1))), &[4]));
    // on a ghost: (D_mu w)^a = d_mu w^a + g f^{abc} W^b_mu w^c
    let (b, c) = (
        fresh(&Space::Adjoint {
            factor: "W".into(),
            dim: 3,
        }),
        fresh(&Space::Adjoint {
            factor: "W".into(),
            dim: 3,
        }),
    );
    let dw = covariant_derivative(&m, "gh_W", &mu, std::slice::from_ref(&a)).unwrap();
    let reference = &Density::monomial(
        f,
        Atom::num(1),
        vec![Occurrence::new("gh_W", vec![a.clone()]).with_derivatives(vec![mu.clone()])],
    )
    .unwrap()
        + &Density::monomial(
            f,
            &g * h.f.call((&a, &b, &c)),
            vec![
                Occurrence::new("W", vec![mu.clone(), b.clone()]),
                Occurrence::new("gh_W", vec![c.clone()]),
            ],
        )
        .unwrap();
    let probe = Density::monomial(
        f,
        Atom::num(1),
        vec![
            Occurrence::new("agh_W", vec![a.clone()]),
            Occurrence::new("B", vec![mu.clone()]),
        ],
    )
    .unwrap();
    let diff = LocalFunctional::integrate(probe.product(f, &(&dw - &reference)).unwrap()).unwrap();
    assert!(zero_in(&m, &diff, &[4, 6, 8]));
}

/// `F^a_{mu nu} = d_mu A^a_nu - d_nu A^a_mu + g f^{abc} A^b_mu A^c_nu`; `-1/4 F F` of the gluon equals the
/// hand-written kinetic and self-interaction terms.
#[test]
fn the_field_strength_is_the_hand_written_one() {
    let m = model("sm_one_family");
    let f = m.fields();
    let h = heads();
    let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    let adj = Space::Adjoint {
        factor: "G".into(),
        dim: 8,
    };
    let (a, b, c) = (fresh(&adj), fresh(&adj), fresh(&adj));
    let gs = Atom::var(coupling(&m, "G").unwrap());
    let mine = field_strength(&m, "G", &mu, &nu, Some(&a)).unwrap();
    let reference = &(&Density::monomial(
        f,
        Atom::num(1),
        vec![Occurrence::new("G", vec![nu.clone(), a.clone()]).with_derivatives(vec![mu.clone()])],
    )
    .unwrap()
        - &Density::monomial(
            f,
            Atom::num(1),
            vec![
                Occurrence::new("G", vec![mu.clone(), a.clone()])
                    .with_derivatives(vec![nu.clone()]),
            ],
        )
        .unwrap())
        + &Density::monomial(
            f,
            &gs * h.f.call((&a, &b, &c)),
            vec![
                Occurrence::new("G", vec![mu.clone(), b.clone()]),
                Occurrence::new("G", vec![nu.clone(), c.clone()]),
            ],
        )
        .unwrap();
    // close with F^a_{mu nu} itself: -1/4 F F
    let square = |d: &Density| LocalFunctional::integrate(d.product(f, &mine).unwrap()).unwrap();
    assert!(equal_in(
        &m,
        &square(&mine),
        &square(&reference),
        &[4, 6, 8]
    ));
    let wrong = &reference
        - &Density::monomial(
            f,
            Atom::num(2) * &gs * h.f.call((&a, &b, &c)),
            vec![
                Occurrence::new("G", vec![mu.clone(), b.clone()]),
                Occurrence::new("G", vec![nu.clone(), c.clone()]),
            ],
        )
        .unwrap();
    assert!(!equal_in(&m, &square(&mine), &square(&wrong), &[4]));
    // the classical action is the sum of its sectors; the gauge sector of G has its 2-, 3- and 4-point classes
    let total = classical_sectors(&m)
        .unwrap()
        .into_iter()
        .fold(Density::zero(), |acc, (_, x)| &acc + x.density());
    assert_eq!(
        LocalFunctional::integrate(total).unwrap(),
        classical_action(&m).unwrap()
    );
}

/// The three built-in models give a renormalisable, even, ghost-number-zero classical action; their `S_0` is
/// BRST invariant in four dimensions (`ST(S_0)` vanishes in `D = 4`) and broken in `D = 6`.
#[test]
fn every_builtin_model_has_an_invariant_four_dimensional_limit() {
    for name in ["toy_flavour", "sm_one_family"] {
        let m = model(name);
        let brst = Brst::new(&m);
        check_renormalisable(&m, brst.classical().unwrap()).unwrap();
        let st = brst.slavnov_taylor(brst.action().unwrap(), None).unwrap();
        assert!(
            zero_in(&m, &st, &[4]),
            "{name}: ST(S_0) does not vanish in D = 4"
        );
        assert!(!zero_in(&m, &st, &[6]), "{name}: ST(S_0) vanishes in D = 6");
    }
}

/// A model with a REAL scalar (an SU(2) triplet `Phi`, `1/2 (D Phi)^2`) and a numerical gauge parameter `xi = 3` (the
/// the model `toy_real_triplet`).
const REAL_TRIPLET: &str = r#"
name = "toy_real_triplet"
generations = 1
[gauge]
W = { group = "SU(2)", coupling = "g" }
B = { group = "U(1)", coupling = "gp" }
[fermions]
L = { chirality = "L", W = "F", B = "-1/2" }
E = { chirality = "R", B = "-1" }
[scalars]
H = { complex = true, W = "F", B = "1/2" }
Phi = { complex = false, W = "A" }
[parameters]
m2 = {}
mphi = {}
lambda = {}
y_e = { flavour = true }
[[potential]]
coupling = "m2"
bilinears = [["H", "H"]]
[[potential]]
coupling = "mphi"
bilinears = [["Phi", "Phi"]]
[[potential]]
coupling = "lambda"
bilinears = [["H", "H"], ["Phi", "Phi"]]
[[yukawa]]
coupling = "y_e"
fermion_bar = "L"
scalar = "H"
fermion = "E"
[gauge_fixing]
kind = "linear_covariant"
xi = "3"
[regularisation]
scheme = "BMHV"
sterile_partners = true
fermion_kinetic = "d_dimensional"
gauge_vertex = "barred_physical"
bosonic = "d_dimensional"
"#;

/// The real-scalar path and a numerical `xi`: `ST(S_0) = Delta_1` in `D = 4, 6, 8` (zero in `D = 4`, not in `D = 6`),
/// `s^2 Phi = 0`, `ST(S_0^(4)) = 0`; the complete rules (`feynman_rule()`) by hand: `Phi Phi` = `i delta (-p1.p2 -
/// 2 mphi)` (the 1/2 of a real field and the two assignments), `Phi Phi W` = `g f^{a1 a2 a3} (p2 - p1)^{mu3}`; the
/// propagators `<Phi Phi> = i/(k^2 - 2 mphi)` and `<W W> = -i [g - (1 - 3) k k/k^2]/k^2`, `<W b_W> = -k/k^2`.
#[test]
fn a_real_scalar_and_a_numerical_gauge_parameter() {
    let m = Model::from_toml(REAL_TRIPLET).unwrap();
    let f = m.fields();
    let h = heads();
    let brst = Brst::new(&m);
    let s0 = brst.action().unwrap();
    let st = brst.slavnov_taylor(s0, None).unwrap();
    assert!(equal_in(&m, &st, brst.breaking().unwrap(), &[4, 6, 8]));
    assert!(zero_in(&m, &st, &[4]) && !zero_in(&m, &st, &[6]));
    let labels = slot_labels(f, "Phi").unwrap();
    let s2 = brst
        .s()
        .unwrap()
        .apply(f, &brst.variation("Phi", &labels).unwrap())
        .unwrap();
    let src = f.field("Phi").unwrap().source.clone().unwrap();
    assert!(zero_in(
        &m,
        &feynkit_renorm::brst::paired(f, &src, &labels, &s2).unwrap(),
        &[4, 6, 8]
    ));
    let s04 = LocalFunctional::integrate(s0.density().four_dimensional_limit(f).unwrap()).unwrap();
    assert!(zero_in(
        &m,
        &brst.slavnov_taylor(&s04, None).unwrap(),
        &[4, 6, 8]
    ));
    // the complete rules by hand
    let rule_of = |class: &[&str]| {
        feynkit_renorm::rules::vertex_rule(
            &m,
            s0,
            class,
            &[],
            feynkit_renorm::rules::Eliminate::None,
        )
        .unwrap()
    };
    let legs = feynkit_renorm::functional::standard_legs(f, &["Phi", "Phi"]).unwrap();
    let mphi = Atom::var(feynkit_renorm::functional::parameter(&m, "mphi").unwrap());
    let two = Atom::i()
        * h.delta.call((&legs[0].labels[0], &legs[1].labels[0]))
        * (-h.sp.call((1, 2)) - Atom::num(2) * &mphi);
    let legs3 = feynkit_renorm::functional::standard_legs(f, &["Phi", "Phi", "W"]).unwrap();
    let mu = &legs3[2].labels[0];
    let three = Atom::var(coupling(&m, "W").unwrap())
        * h.f.call((
            &legs3[0].labels[0],
            &legs3[1].labels[0],
            &legs3[2].labels[1],
        ))
        * (h.p.call((2, mu)) - h.p.call((1, mu)));
    for (class, hand) in [
        (&["Phi", "Phi"][..], &two),
        (&["Phi", "Phi", "W"][..], &three),
    ] {
        let rule = rule_of(class);
        for d in [4, 6] {
            let fp = feynkit_renorm::fingerprint::Fingerprinter::new(
                &m,
                feynkit_renorm::exact::PrimeField::standard(),
                d,
            )
            .unwrap();
            let smp = fp.samples(class, 4, 2).unwrap();
            let want = fp.evaluate(hand, &smp).unwrap();
            assert!(want.iter().any(|&x| x != 0));
            assert_eq!(
                fp.evaluate(&rule.feynman_rule(), &smp).unwrap(),
                want,
                "{class:?} D = {d}"
            );
        }
    }
    // the propagators, k^2 = kbar^2 + khat^2
    let props = feynkit_renorm::rules::propagators(&m, s0).unwrap();
    let k2 = h.spbar.call((0, 0)) + h.sphat.call((0, 0));
    let same = |a: &Atom, b: &Atom| (a - b).together().expand().is_zero();
    let phi = props
        .iter()
        .find(|p| p.fields == ("Phi".to_owned(), "Phi".to_owned()))
        .unwrap();
    let d_phi = h.delta.call((&phi.labels.0[0], &phi.labels.1[0]));
    assert!(
        same(
            &phi.value,
            &(Atom::i() * &d_phi / (&k2 - Atom::num(2) * &mphi))
        ),
        "<Phi Phi> = {}",
        phi.value
    );
    let w = props
        .iter()
        .find(|p| p.fields == ("W".to_owned(), "W".to_owned()))
        .unwrap();
    let (m1, m2) = (&w.labels.0[0], &w.labels.1[0]);
    let kk = h.p.call((0, m1)) * h.p.call((0, m2)) / &k2;
    let d_w = h.delta.call((&w.labels.0[1], &w.labels.1[1]));
    let want = -Atom::i() * (h.g.call((m1, m2)) - (Atom::num(1) - Atom::num(3)) * &kk) / &k2 * &d_w;
    assert!(same(&w.value, &want), "<W W> = {}", w.value);
    let wb = props
        .iter()
        .find(|p| p.fields == ("W".to_owned(), "b_W".to_owned()))
        .unwrap();
    let d_wb = h.delta.call((&wb.labels.0[1], &wb.labels.1[0]));
    assert!(
        same(&wb.value, &(-h.p.call((0, &wb.labels.0[0])) / &k2 * &d_wb)),
        "<W b_W> = {}",
        wb.value
    );
}
