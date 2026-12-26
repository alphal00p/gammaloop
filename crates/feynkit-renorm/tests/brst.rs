//! The BRST structure of `brst.rs` against the conventions sheet, independent
//! hand computations and the Python oracle (stores in `tests/fixtures/golden`).
//!
//! Comparisons with the oracle are by value (exact fingerprints in `D = 4, 6, 8`,
//! every class), never by text: the oracle stores `Delta1` and the `bd_`
//! coefficients as "full minus barred", this crate produces them in the stored
//! (hatted) form, and the two agree after the explicit split.

mod action_support;
mod engine_support;

use action_support::{equal_in, nonzero_classes, scaled, zero_in};
use engine_support::{model, store_functional};
use feynkit_renorm::{
    brst::{Brst, SourcePair, paired, stored_form, without_loop_factor},
    exact::PrimeField,
    fields::{Chirality, Space},
    fingerprint::Fingerprinter,
    functional::{
        Density, Derivation, FieldImage, LocalFunctional, Occurrence, Side, coupling, fresh, heads,
        is_evanescent, parameter, standard_legs,
    },
    groups::builders::slot_labels,
    spec::Model,
};
use symbolica::{
    atom::{Atom, Symbol},
    domains::rational::Rational,
};

const ALL: [usize; 3] = [4, 6, 8];

#[test]
fn the_tree_action_equals_the_oracle_s0() {
    for name in ["sm_one_family", "sm"] {
        let m = model(name);
        let brst = Brst::new(&m);
        let s0 = brst.action().unwrap();
        let store = if name == "sm" {
            "sm_store"
        } else {
            "sm_one_family_store"
        };
        let oracle = store_functional(store, &m, "S0", 0);
        let mut mine = s0.leg_classes(m.fields()).unwrap();
        let mut theirs = oracle.leg_classes(m.fields()).unwrap();
        mine.sort();
        theirs.sort();
        assert_eq!(mine, theirs, "{name}: classes of S_0");
        let dims: &[usize] = &ALL;
        assert!(
            equal_in(&m, s0, &oracle, dims),
            "{name}: S_0 differs from the oracle"
        );
        println!(
            "{name}: S_0 {} classes equal to the oracle in D = {dims:?}",
            mine.len()
        );
    }
}

#[test]
fn the_pair_signs_are_those_of_the_conventions_sheet() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let pairs = brst.pairs().unwrap();
    // A (+, left), w (+, left), Psi (+, left), Psibar (-, left), H (+, left), Hdag (+, right)
    for p in pairs {
        let kind = m.fields().field(&p.field).unwrap().kind.as_str();
        let want = match kind {
            "gauge" | "ghost" | "fermion" | "scalar" => (1, Side::Left, 1),
            "fermion_bar" => (-1, Side::Left, -1),
            "scalar_conj" => (1, Side::Right, -1),
            other => panic!("unexpected pair of kind {other}"),
        };
        assert_eq!((p.sign, p.side, p.left_sign), want, "{}", p.field);
    }
    assert_eq!(pairs.len(), 18);
}

/// `L_ext - sum_pairs left_sign int X^* (s X)` vanishes, and flipping one sign does not.
#[test]
fn the_source_terms_are_the_signed_variations() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let pairs = brst.pairs().unwrap().to_vec();
    let rebuild = |pairs: &[SourcePair]| {
        let mut total = brst.external().unwrap().density().clone();
        for p in pairs {
            let labels = slot_labels(f, &p.field).unwrap();
            let var = brst.variation(&p.field, &labels).unwrap();
            if var.is_zero() {
                continue;
            }
            let src = Density::monomial(
                f,
                Atom::num(p.left_sign),
                vec![Occurrence::new(&p.source, labels)],
            )
            .unwrap();
            total = &total - &src.product(f, &var).unwrap();
        }
        LocalFunctional::integrate(total).unwrap()
    };
    assert!(zero_in(&m, &rebuild(&pairs), &[4, 6, 8]));
    for flip in ["Q", "Qbar", "Hdag", "gh_G", "G"] {
        let mut wrong = pairs.clone();
        let p = wrong.iter_mut().find(|p| p.field == flip).unwrap();
        p.left_sign = -p.left_sign;
        assert!(
            !zero_in(&m, &rebuild(&wrong), &[4]),
            "flipping {flip} is not seen"
        );
    }
}

#[test]
fn st_of_s0_is_delta1_and_vanishes_in_four_dimensions() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let s0 = brst.action().unwrap();
    let st = brst.slavnov_taylor(s0, None).unwrap();
    let delta = brst.breaking().unwrap();
    for d in ALL {
        assert!(
            equal_in(&m, &st, delta, &[d]),
            "ST(S_0) != Delta_1 in D = {d}"
        );
    }
    assert!(zero_in(&m, &st, &[4]), "ST(S_0) is not zero in D = 4");
    assert!(!zero_in(&m, &st, &[6]), "ST(S_0) vanishes in D = 6");
    // the oracle's Delta1 (full minus barred) by value after the explicit split
    let oracle = store_functional("sm_one_family_store", &m, "Delta1", 0);
    assert!(equal_in(&m, delta, &oracle, &ALL));
}

#[test]
fn delta1_is_stored_hatted() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let delta = brst.breaking().unwrap();
    let h = heads();
    let heads_of = |x: &symbolica::atom::Atom| {
        let mut syms = std::collections::BTreeSet::new();
        collect_heads(x.as_view(), &mut syms);
        syms
    };
    // the heads of every term: a hatted object (gammahat, ghat or sphat), no full gamma, g or sp
    let mut monomials = 0;
    for mono in delta.density().monomials().unwrap() {
        let syms = heads_of(&mono.coefficient);
        assert!(
            [h.gammahat, h.ghat, h.sphat]
                .iter()
                .any(|x| syms.contains(x)),
            "a monomial of Delta_1 without a hatted object: {}",
            mono.coefficient
        );
        assert!(
            ![h.gamma, h.g, h.sp].iter().any(|x| syms.contains(x)),
            "a full object in the stored Delta_1: {}",
            mono.coefficient
        );
        assert!(is_evanescent(mono.coefficient.as_view()));
        monomials += 1;
    }
    assert!(monomials > 0);
    assert!(delta.density().physical(f).unwrap().is_zero());
    // the raw s S_0 is "full minus barred" (as the oracle's Delta1): a full gamma, barred-only monomials; its
    // physical part vanishes by fingerprints in D = 4, 6, 8
    let raw = brst.breaking_raw().unwrap();
    let raw_monomials = raw.density().monomials().unwrap();
    assert!(
        raw_monomials
            .iter()
            .any(|x| heads_of(&x.coefficient).contains(&h.gamma))
    );
    assert!(
        raw_monomials
            .iter()
            .any(|x| !is_evanescent(x.coefficient.as_view()))
    );
    let physical = LocalFunctional::integrate(raw.density().physical(f).unwrap()).unwrap();
    assert!(!physical.is_zero());
    assert!(zero_in(&m, &physical, &ALL));
    // the oracle's frozen Delta1: full gamma, no gammahat; equal to ours by value in D = 6, 8 (and 4), both zero in
    // D = 4; its explicit split equals ours by value too
    let oracle = store_functional("sm_one_family_store", &m, "Delta1", 0);
    let oracle_heads: std::collections::BTreeSet<_> = oracle
        .density()
        .monomials()
        .unwrap()
        .iter()
        .flat_map(|x| heads_of(&x.coefficient))
        .collect();
    assert!(oracle_heads.contains(&h.gamma) && !oracle_heads.contains(&h.gammahat));
    assert_ne!(oracle.density(), delta.density());
    assert!(equal_in(&m, &oracle, delta, &[6, 8]));
    assert!(zero_in(&m, &oracle, &[4]) && zero_in(&m, delta, &[4]));
    assert!(!zero_in(&m, delta, &[6]));
    let split = LocalFunctional::integrate(stored_form(f, oracle.density()).unwrap()).unwrap();
    assert!(equal_in(&m, &split, delta, &ALL));
    let mut cls = delta.leg_classes(f).unwrap();
    cls.sort();
    assert_eq!(cls.len(), 10);
    println!(
        "Delta_1 stored: {} classes, {monomials} monomials: {cls:?}",
        cls.len()
    );
}

#[test]
fn delta1_is_evanescent_on_every_class() {
    let m = model("sm_one_family");
    let f = m.fields();
    let oracle = store_functional("sm_one_family_store", &m, "Delta1", 0);
    let brst = Brst::new(&m);
    let raw = brst.breaking_raw().unwrap();
    let theirs = oracle.leg_classes(f).unwrap();
    let mine = raw.leg_classes(f).unwrap();
    let only_mine: Vec<_> = mine.iter().filter(|c| !theirs.contains(c)).collect();
    let only_theirs: Vec<_> = theirs.iter().filter(|c| !mine.contains(c)).collect();
    println!(
        "Delta_1 classes: raw s S_0 here {}, the oracle's entry read here {}; only here {only_mine:?}; only there {only_theirs:?}",
        mine.len(),
        theirs.len()
    );
    assert_eq!(mine.len(), 77);
    let fp4 = Fingerprinter::new(&m, PrimeField::standard(), 4).unwrap();
    for (what, functional, classes) in [("here", raw, &mine), ("oracle", &oracle, &theirs)] {
        for class in classes {
            let piece = LocalFunctional::integrate(functional.density().restricted(class).unwrap())
                .unwrap();
            assert!(
                fp4.vanishes(&piece, 3, 0).unwrap(),
                "{what}: {class:?} is not evanescent"
            );
        }
    }
    let nonzero = nonzero_classes(&m, raw, &[6, 8]);
    println!("raw classes non-zero in D = 6, 8: {}", nonzero.len());
}

// ---------------------------------------------------------------------------------------------- hand references

fn mono(m: &Model, c: Atom, occ: Vec<Occurrence>) -> Density {
    Density::monomial(m.fields(), c, occ).unwrap()
}

fn integ(d: Density) -> LocalFunctional {
    LocalFunctional::integrate(d).unwrap()
}

fn cpl(m: &Model, factor: &str) -> Atom {
    Atom::var(coupling(m, factor).unwrap())
}

fn q(n: i64, d: i64) -> Atom {
    Atom::num(Rational::new(n, d))
}

/// `density == reference` as densities with the free labels `labels` of the field `name`: the pairing with a
/// partner field whose slots are those of `name` (its source, or `name` itself for a field without source) vanishes
/// in `D = 4, 6`.
fn same_variation(
    m: &Model,
    partner: &str,
    labels: &[Atom],
    density: &Density,
    reference: &Density,
) -> bool {
    let diff = density - reference;
    zero_in(
        m,
        &paired(m.fields(), partner, labels, &diff).unwrap(),
        &[4, 6, 8],
    )
}

/// The transformations, typed by hand: `s A = D w`, `s w = -1/2 g f w w`, `s wbar = b`, `s b = 0`, `s` of a
/// U(1) field and ghost, `s Psi = i w g T P_c Psi` over every factor, `s Psibar = i Psibar P_cbar g T w`, `s
/// H = i w g T H`, `s Hdag = -i Hdag g T w`; sources are invariant. A sign flip of the reference is seen.
#[test]
fn s_on_the_fields_is_the_hand_written_transformation() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let h = heads();
    let (gs, g, gp) = (cpl(&m, "G"), cpl(&m, "W"), cpl(&m, "B"));
    let adj = |r: &str| {
        fresh(&Space::Adjoint {
            factor: r.into(),
            dim: if r == "G" { 8 } else { 3 },
        })
    };
    // W and its ghost
    let (mu, a, b, c) = (fresh(&Space::Lorentz), adj("W"), adj("W"), adj("W"));
    let reference = &mono(
        &m,
        Atom::num(1),
        vec![Occurrence::new("gh_W", vec![a.clone()]).with_derivatives(vec![mu.clone()])],
    ) + &mono(
        &m,
        &g * h.f.call((&a, &b, &c)),
        vec![
            Occurrence::new("W", vec![mu.clone(), b.clone()]),
            Occurrence::new("gh_W", vec![c.clone()]),
        ],
    );
    let labels = vec![mu.clone(), a.clone()];
    assert!(same_variation(
        &m,
        "src_W",
        &labels,
        &brst.variation("W", &labels).unwrap(),
        &reference
    ));
    assert!(!same_variation(
        &m,
        "src_W",
        &labels,
        &brst.variation("W", &labels).unwrap(),
        &-&reference
    ));
    let reference = mono(
        &m,
        -&g * h.f.call((&a, &b, &c)) * q(1, 2),
        vec![
            Occurrence::new("gh_W", vec![b.clone()]),
            Occurrence::new("gh_W", vec![c.clone()]),
        ],
    );
    assert!(same_variation(
        &m,
        "src_gh_W",
        std::slice::from_ref(&a),
        &brst.variation("gh_W", std::slice::from_ref(&a)).unwrap(),
        &reference
    ));
    assert_eq!(
        brst.variation("B", std::slice::from_ref(&mu)).unwrap(),
        mono(
            &m,
            Atom::num(1),
            vec![Occurrence::new("gh_B", vec![]).with_derivatives(vec![mu.clone()])]
        )
    );
    assert!(brst.variation("gh_B", &[]).unwrap().is_zero());
    assert_eq!(
        brst.variation("agh_W", std::slice::from_ref(&a)).unwrap(),
        mono(
            &m,
            Atom::num(1),
            vec![Occurrence::new("b_W", vec![a.clone()])]
        )
    );
    assert!(
        brst.variation("b_W", std::slice::from_ref(&a))
            .unwrap()
            .is_zero()
    );
    for info in f {
        if info.is_source() {
            assert!(
                brst.variation(&info.name, &slot_labels(f, &info.name).unwrap())
                    .unwrap()
                    .is_zero(),
                "{}",
                info.name
            );
        }
    }
    // the quark doublet over G, W, B
    let ql = slot_labels(f, "Q").unwrap();
    let (s1, c1, w1) = (&ql[0], &ql[1], &ql[2]);
    let u = fresh(&Space::Spinor);
    let c2 = fresh(&f.field("Q").unwrap().slots[1].space);
    let w2 = fresh(&f.field("Q").unwrap().slots[2].space);
    let (ag, aw) = (adj("G"), adj("W"));
    let i = Atom::i();
    let reference = &(&mono(
        &m,
        &i * &gs * h.t.call((&ag, c1, &c2)) * h.pl.call((s1, &u)),
        vec![
            Occurrence::new("gh_G", vec![ag.clone()]),
            Occurrence::new("Q", vec![u.clone(), c2.clone(), w1.clone()]),
        ],
    ) + &mono(
        &m,
        &i * &g * h.t.call((&aw, w1, &w2)) * h.pl.call((s1, &u)),
        vec![
            Occurrence::new("gh_W", vec![aw.clone()]),
            Occurrence::new("Q", vec![u.clone(), c1.clone(), w2.clone()]),
        ],
    )) + &mono(
        &m,
        &i * &gp * q(1, 6) * h.pl.call((s1, &u)),
        vec![
            Occurrence::new("gh_B", vec![]),
            Occurrence::new("Q", vec![u.clone(), c1.clone(), w1.clone()]),
        ],
    );
    let var = brst.variation("Q", &ql).unwrap();
    assert!(same_variation(&m, "src_Q", &ql, &var, &reference));
    assert!(!same_variation(&m, "src_Q", &ql, &var, &-&reference));
    // the conjugate right-handed up quark: s Ubar = i Ubar P_L g T w (ghost written to the right)
    let ul = slot_labels(f, "Ubar").unwrap();
    let (s1, c1) = (&ul[0], &ul[1]);
    let reference = &mono(
        &m,
        &i * &gs * h.pl.call((&u, s1)) * h.t.call((&ag, &c2, c1)),
        vec![
            Occurrence::new("Ubar", vec![u.clone(), c2.clone()]),
            Occurrence::new("gh_G", vec![ag.clone()]),
        ],
    ) + &mono(
        &m,
        &i * &gp * q(2, 3) * h.pl.call((&u, s1)),
        vec![
            Occurrence::new("Ubar", vec![u.clone(), c1.clone()]),
            Occurrence::new("gh_B", vec![]),
        ],
    );
    assert!(same_variation(
        &m,
        "src_Ubar",
        &ul,
        &brst.variation("Ubar", &ul).unwrap(),
        &reference
    ));
    // the Higgs doublet and its conjugate
    let hl = slot_labels(f, "H").unwrap();
    let j = fresh(&f.field("H").unwrap().slots[0].space);
    let reference = &mono(
        &m,
        &i * &g * h.t.call((&aw, &hl[0], &j)),
        vec![
            Occurrence::new("gh_W", vec![aw.clone()]),
            Occurrence::new("H", vec![j.clone()]),
        ],
    ) + &mono(
        &m,
        &i * &gp * q(1, 2),
        vec![
            Occurrence::new("gh_B", vec![]),
            Occurrence::new("H", vec![hl[0].clone()]),
        ],
    );
    assert!(same_variation(
        &m,
        "src_H",
        &hl,
        &brst.variation("H", &hl).unwrap(),
        &reference
    ));
    let reference = &mono(
        &m,
        -&i * &g * h.t.call((&aw, &j, &hl[0])),
        vec![
            Occurrence::new("Hdag", vec![j.clone()]),
            Occurrence::new("gh_W", vec![aw.clone()]),
        ],
    ) + &mono(
        &m,
        -&i * &gp * q(1, 2),
        vec![
            Occurrence::new("Hdag", vec![hl[0].clone()]),
            Occurrence::new("gh_B", vec![]),
        ],
    );
    assert!(same_variation(
        &m,
        "src_Hdag",
        &hl,
        &brst.variation("Hdag", &hl).unwrap(),
        &reference
    ));
}

/// `s chi_f = 0`: the image of `P_cbar Psi_f` (and of `Psibar_f P_c`) vanishes; that of the physical chirality does not.
#[test]
fn only_the_physical_chirality_transforms() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let h = heads();
    for fm in &m.spec().fermions {
        let name = fm.name.as_str();
        let bar = f.field(name).unwrap().conjugate.clone();
        let (phys, sterile) = match fm.chirality {
            Chirality::Left => (h.pl, h.pr),
            Chirality::Right => (h.pr, h.pl),
        };
        for (field, is_bar) in [(name, false), (bar.as_str(), true)] {
            let labels = slot_labels(f, field).unwrap();
            let u = fresh(&Space::Spinor);
            let mut inner = labels.clone();
            inner[0] = u.clone();
            let image = brst.variation(field, &inner).unwrap();
            // the field projected on a chirality: P(s, u) X(u) or Xbar(u) P(u, s)
            let project = |head: Symbol| {
                let proj = if is_bar {
                    head.call((&u, &labels[0]))
                } else {
                    head.call((&labels[0], &u))
                };
                image.scale(f, &proj).unwrap()
            };
            let src = f.field(field).unwrap().source.clone().unwrap();
            // Psi: the sterile part is P_cbar Psi; Psibar: Psibar P_c is the sterile part of the conjugate
            let (zero_head, live_head) = if is_bar {
                (phys, sterile)
            } else {
                (sterile, phys)
            };
            assert!(
                zero_in(
                    &m,
                    &paired(f, &src, &labels, &project(zero_head)).unwrap(),
                    &[4, 6, 8]
                ),
                "{field}"
            );
            assert!(
                !zero_in(
                    &m,
                    &paired(f, &src, &labels, &project(live_head)).unwrap(),
                    &[4]
                ),
                "{field}"
            );
        }
    }
}

/// `s^2 = 0` on every field of the one-family model (24 fields), through `int X^* s^2 X` for fields with a source
/// and directly for the others; without the image of the gluon ghost `s^2 Q` does not vanish.
#[test]
fn s_is_nilpotent_on_every_field() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let s = brst.s().unwrap();
    let mut checked = 0;
    for info in f {
        if info.is_source() {
            continue;
        }
        let labels = slot_labels(f, &info.name).unwrap();
        let s2 = s
            .apply(f, &brst.variation(&info.name, &labels).unwrap())
            .unwrap();
        match &info.source {
            None => assert!(s2.is_zero(), "{}", info.name),
            Some(src) => assert!(
                zero_in(&m, &paired(f, src, &labels, &s2).unwrap(), &[4, 6, 8]),
                "s^2 {}",
                info.name
            ),
        }
        checked += 1;
    }
    assert_eq!(checked, 24);
    let mut images = s.images.clone();
    images.remove("gh_G");
    let broken = Derivation {
        parity: true,
        images,
    };
    let labels = slot_labels(f, "Q").unwrap();
    let s2 = broken
        .apply(
            f,
            &broken
                .apply(f, &brst.variation("Q", &labels).unwrap())
                .unwrap(),
        )
        .unwrap();
    assert!(!zero_in(
        &m,
        &paired(f, "src_Q", &labels, &s2).unwrap(),
        &[4]
    ));
}

/// The gauge fixing, by hand: `L_gf = b^a d.A^a + xi/2 b^a b^a - wbar^a d^mu (D_mu w)^a` per factor.
#[test]
fn the_gauge_fixing_is_the_hand_written_one() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let h = heads();
    let xi = Atom::var(parameter(&m, "xi").unwrap());
    let mut reference = Density::zero();
    for r in ["G", "W", "B"] {
        let a: Vec<Atom> = if r == "B" {
            vec![]
        } else {
            vec![fresh(&Space::Adjoint {
                factor: r.into(),
                dim: if r == "G" { 8 } else { 3 },
            })]
        };
        let mu = fresh(&Space::Lorentz);
        let with = |l: &Atom| {
            let mut v = vec![l.clone()];
            v.extend(a.iter().cloned());
            v
        };
        let (gh, agh, bb) = (format!("gh_{r}"), format!("agh_{r}"), format!("b_{r}"));
        reference = &reference
            + &mono(
                &m,
                Atom::num(1),
                vec![
                    Occurrence::new(&bb, a.clone()),
                    Occurrence::new(r, with(&mu)).with_derivatives(vec![mu.clone()]),
                ],
            );
        reference = &reference
            + &mono(
                &m,
                &xi * q(1, 2),
                vec![
                    Occurrence::new(&bb, a.clone()),
                    Occurrence::new(&bb, a.clone()),
                ],
            );
        let nu = fresh(&Space::Lorentz);
        reference = &reference
            - &mono(
                &m,
                Atom::num(1),
                vec![
                    Occurrence::new(&agh, a.clone()),
                    Occurrence::new(&gh, a.clone()).with_derivatives(vec![nu.clone(), nu.clone()]),
                ],
            );
        if r != "B" {
            let sp = Space::Adjoint {
                factor: r.into(),
                dim: if r == "G" { 8 } else { 3 },
            };
            let (b, c) = (fresh(&sp), fresh(&sp));
            // -wbar^a d^nu (g f^{abc} A^b_nu w^c)
            let coeff = cpl(&m, r) * h.f.call((&a[0], &b, &c));
            let x = mono(
                &m,
                coeff,
                vec![
                    Occurrence::new(r, vec![nu.clone(), b]),
                    Occurrence::new(&gh, vec![c]),
                ],
            );
            let dx = x.total_derivative(m.fields(), &nu).unwrap();
            let wbar = mono(&m, Atom::num(1), vec![Occurrence::new(&agh, a.clone())]);
            reference = &reference - &wbar.product(m.fields(), &dx).unwrap();
        }
    }
    let mine = brst.gauge_fixing().unwrap();
    let diff = integ(mine.density() - &reference);
    assert!(
        zero_in(&m, &diff, &[4, 6, 8]),
        "L_gf differs from the hand-written one"
    );
}

/// The breaking of the tree level (report eq:Delta1), by hand: `Delta_1 = sum_f sum_r int w^a [Psibar g T^a
/// gammahat^mu P_cbar d_mu Psi + (d_mu Psibar) gammahat^mu P_c g T^a Psi]`; `Delta_1 + reference` does not vanish;
/// ghost number 1 and dimension 5 on every monomial; `P Delta_1 = 0` up to integration by parts; the vertex rule
/// `V[gh^a(q) Psibar(p') Psi(p)] = -i g T^a gammahat.(p P_cbar - p' P_c)` (p' outgoing) on four couplings.
#[test]
fn delta1_is_the_hand_written_evanescent_kinetic_variation() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let h = heads();
    let delta = brst.breaking().unwrap();
    let mut reference = Density::zero();
    let mut generators: Vec<(String, String, Generator)> = Vec::new();
    for fm in &m.spec().fermions {
        let name = fm.name.clone();
        let info = f.field(&name).unwrap().clone();
        let (pc, pcb) = match fm.chirality {
            Chirality::Left => (h.pl, h.pr),
            Chirality::Right => (h.pr, h.pl),
        };
        let mut factors: Vec<String> = info.slots.iter().filter_map(|s| s.factor.clone()).collect();
        factors.extend(info.charges.keys().cloned());
        for r in factors {
            let info = info.clone();
            let cp = cpl(&m, &r);
            let rr = r.clone();
            // g T^a (bar labels, labels) on the group slots, deltas on the others
            let generator = move |a: Option<&Atom>, bar: &[Atom], lab: &[Atom]| -> Atom {
                let hh = heads();
                let mut out = cp.clone();
                if let Some(q) = info.charges.get(&rr) {
                    out *= Atom::num(q.clone());
                }
                for k in 1..info.slots.len() {
                    if info.slots[k].factor.as_deref() == Some(rr.as_str()) {
                        out *= hh.t.call((a.unwrap(), &bar[k], &lab[k]));
                    } else {
                        out *= hh.delta.call((&bar[k], &lab[k]));
                    }
                }
                out
            };
            let labels = slot_labels(f, &name).unwrap();
            let mut bar_labels: Vec<Atom> = labels.iter().map(|l| fresh(&space_of(l))).collect();
            let s = fresh(&Space::Spinor);
            bar_labels[0] = s.clone();
            let a: Vec<Atom> = if r == "B" {
                vec![]
            } else {
                vec![fresh(&Space::Adjoint {
                    factor: r.clone(),
                    dim: if r == "G" { 8 } else { 3 },
                })]
            };
            let generated = generator(a.first(), &bar_labels, &labels);
            let (mu, u) = (fresh(&Space::Lorentz), fresh(&Space::Spinor));
            let bar = info.conjugate.clone();
            let gh = format!("gh_{r}");
            reference = &reference
                + &mono(
                    &m,
                    &generated * h.gammahat.call((&mu, &s, &u)) * pcb.call((&u, &labels[0])),
                    vec![
                        Occurrence::new(&gh, a.clone()),
                        Occurrence::new(&bar, bar_labels.clone()),
                        Occurrence::new(&name, labels.clone()).with_derivatives(vec![mu.clone()]),
                    ],
                );
            reference = &reference
                + &mono(
                    &m,
                    &generated * h.gammahat.call((&mu, &s, &u)) * pc.call((&u, &labels[0])),
                    vec![
                        Occurrence::new(&gh, a.clone()),
                        Occurrence::new(&bar, bar_labels.clone())
                            .with_derivatives(vec![mu.clone()]),
                        Occurrence::new(&name, labels.clone()),
                    ],
                );
            generators.push((name.clone(), r.clone(), Box::new(generator)));
        }
    }
    let reference = integ(reference);
    assert!(equal_in(&m, delta, &reference, &[4, 6, 8]));
    assert!(!equal_in(
        &m,
        delta,
        &scaled(&m, &reference, &Atom::num(-1)),
        &[6]
    ));
    for mono in delta.density().monomials().unwrap() {
        let mut ghost = 0;
        let mut dim = Rational::from(0);
        for o in &mono.occurrences {
            let info = f.field(&o.field).unwrap();
            ghost += info.ghost_number;
            dim = dim + info.dimension.clone() + Rational::from(o.derivatives.len() as i64);
        }
        assert_eq!((ghost, dim), (1, Rational::from(5)));
    }
    let physical = integ(delta.density().physical(f).unwrap());
    assert!(zero_in(&m, &physical, &[4, 6, 8]));
    // the vertex rule on (gh_r, fbar, f): -i g T (gammahat.p3 P_cbar + gammahat.p2 P_c), leg 2 incoming -p'
    for (fname, r) in [("Q", "G"), ("L", "W"), ("E", "B"), ("U", "B")] {
        let fm = m.spec().fermions.iter().find(|x| x.name == fname).unwrap();
        let (pc, pcb) = match fm.chirality {
            Chirality::Left => (h.pl, h.pr),
            Chirality::Right => (h.pr, h.pl),
        };
        let bar = f.field(fname).unwrap().conjugate.clone();
        let class = [format!("gh_{r}"), bar, fname.to_owned()];
        let legs = standard_legs(f, &class).unwrap();
        let value = delta.vertex_function(f, &legs, false).unwrap();
        let (_, _, make) = generators
            .iter()
            .find(|(n, rr, _)| n == fname && rr == r)
            .unwrap();
        let t = make(legs[0].labels.first(), &legs[1].labels, &legs[2].labels);
        let (u, nu) = (fresh(&Space::Spinor), fresh(&Space::Lorentz));
        let reference = -Atom::i()
            * t
            * h.gammahat.call((&nu, &legs[1].labels[0], &u))
            * (h.p.call((3, &nu)) * pcb.call((&u, &legs[2].labels[0]))
                + h.p.call((2, &nu)) * pc.call((&u, &legs[2].labels[0])));
        for d in [6, 8] {
            let fp = Fingerprinter::new(&m, PrimeField::standard(), d).unwrap();
            let smp = fp.samples(&class, 3, 0).unwrap();
            let want = fp.evaluate(&reference, &smp).unwrap();
            assert!(want.iter().any(|&x| x != 0));
            assert_eq!(
                fp.evaluate(&value, &smp).unwrap(),
                want,
                "{fname} {r} D = {d}"
            );
        }
    }
}

/// `g T^a` of a fermion and a factor on given (bar, unbarred) labels.
type Generator = Box<dyn Fn(Option<&Atom>, &[Atom], &[Atom]) -> Atom>;

/// The space of a label atom (the tests' own reading of the label heads).
fn space_of(label: &Atom) -> Space {
    use feynkit_renorm::functional::{LabelKind, label_factor, label_kind};
    let v = label.as_view();
    match label_kind(v).unwrap() {
        LabelKind::Lorentz => Space::Lorentz,
        LabelKind::Spinor => Space::Spinor,
        LabelKind::Flavour => Space::Flavour { dim: 1 },
        LabelKind::Adjoint => {
            let fac = label_factor(v).unwrap();
            Space::Adjoint {
                dim: if fac == "G" { 8 } else { 3 },
                factor: fac,
            }
        }
        LabelKind::Fundamental => {
            let fac = label_factor(v).unwrap();
            Space::Fundamental {
                dim: if fac == "G" { 3 } else { 2 },
                factor: fac,
            }
        }
    }
}

/// `b_d X = s X` on the fields (derived, not assumed), `b_d X^* = s_X dL S_0/dX` on the sources, with `s_X =
/// -1` exactly for the conjugate fermions and `Hdag` (the hand-typed list of the sheet).
#[test]
fn b_d_acts_as_s_on_fields_and_as_the_equations_of_motion_on_sources() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let s = brst.s().unwrap();
    let bd = brst.b_d().unwrap();
    for (name, img) in &s.images {
        let mine = &bd.images[name];
        let renamed = mine
            .density
            .rename(
                f,
                &mine
                    .labels
                    .iter()
                    .cloned()
                    .zip(img.labels.iter().cloned())
                    .collect::<Vec<_>>(),
            )
            .unwrap();
        assert_eq!(
            renamed.absorbed(f).unwrap(),
            img.density.absorbed(f).unwrap(),
            "{name}"
        );
    }
    for p in brst.pairs().unwrap() {
        let img = &bd.images[&p.source];
        let eom = brst
            .action()
            .unwrap()
            .functional_derivative(f, &p.field, &img.labels, Side::Left)
            .unwrap()
            .scale(f, &Atom::num(p.left_sign))
            .unwrap();
        assert_eq!(img.density, eom, "{}", p.source);
    }
    let negative: Vec<&str> = brst
        .pairs()
        .unwrap()
        .iter()
        .filter(|p| p.left_sign < 0)
        .map(|p| p.source.as_str())
        .collect();
    assert_eq!(
        negative,
        [
            "src_Qbar", "src_Ubar", "src_Dbar", "src_Lbar", "src_Ebar", "src_Hdag"
        ]
    );
}

/// `b^2 = 0` in four dimensions on every field and source; in `d` dimensions `b_d^2` vanishes on the fields and on
/// `rho`, `sigma`, `sigma^dag`, and on the sources of the ghosts and fermions it is `-s_X dL Delta_1/dX`
/// (`Delta_1` depends on `w`, `Psi`, `Psibar` only); `b_d^2 src_Q != 0`.
#[test]
fn b_squared_vanishes_in_four_dimensions() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let b = brst.b().unwrap();
    let bd = brst.b_d().unwrap();
    let delta = brst.breaking().unwrap();
    let mut checked = 0;
    for p in brst.pairs().unwrap() {
        for (target, partner) in [(&p.field, &p.source), (&p.source, &p.field)] {
            let Some(img) = b.images.get(target) else {
                assert!(
                    !bd.images.contains_key(target) && target == "gh_B",
                    "{target}"
                );
                continue;
            };
            let probe =
                paired(f, partner, &img.labels, &b.apply(f, &img.density).unwrap()).unwrap();
            let four = integ(probe.density().four_dimensional_limit(f).unwrap());
            assert!(zero_in(&m, &four, &[4, 6, 8]), "b^2 {target}");
            let image = &bd.images[target];
            let mut dd = bd.apply(f, &image.density).unwrap();
            if target == &p.source {
                let extra = delta
                    .functional_derivative(f, &p.field, &image.labels, Side::Left)
                    .unwrap()
                    .scale(f, &Atom::num(p.left_sign))
                    .unwrap();
                dd = &dd + &extra;
            }
            assert!(
                zero_in(
                    &m,
                    &paired(f, partner, &image.labels, &dd).unwrap(),
                    &[4, 6, 8]
                ),
                "b_d^2 {target}"
            );
            checked += 1;
        }
    }
    assert_eq!(checked, 35);
    let labels = &bd.images["src_Q"].labels;
    let dd = bd.apply(f, &bd.images["src_Q"].density).unwrap();
    assert!(!zero_in(&m, &paired(f, "Q", labels, &dd).unwrap(), &[6]));
}

/// Flipping the sign of `b` on one source gives `b^2 != 0` on that source (in four dimensions).
#[test]
fn b_squared_detects_a_sign_flip() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let b = brst.b().unwrap();
    for source in [
        "src_Hdag", "src_Qbar", "src_L", "src_Q", "src_H", "src_W", "src_gh_G",
    ] {
        let mut images = b.images.clone();
        let img = images[source].clone();
        images.insert(
            source.to_owned(),
            FieldImage {
                labels: img.labels.clone(),
                density: -&img.density,
            },
        );
        let flipped = Derivation {
            parity: true,
            images,
        };
        let partner = f.field(source).unwrap().source_of.clone().unwrap();
        let probe = paired(
            f,
            &partner,
            &img.labels,
            &flipped.apply(f, &flipped.images[source].density).unwrap(),
        )
        .unwrap();
        let four = integ(probe.density().four_dimensional_limit(f).unwrap());
        assert!(!zero_in(&m, &four, &[4]), "{source}");
    }
}

/// The purely four-dimensional action `S_0^(4) = P S_0 at d -> 4` has `ST(S_0^(4)) = 0` in `D = 4`; with the sign
/// of the `Q` pair flipped it does not.
#[test]
fn st_of_the_four_dimensional_action_vanishes_in_four_dimensions() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let s04 = integ(
        brst.action()
            .unwrap()
            .density()
            .four_dimensional_limit(f)
            .unwrap(),
    );
    let st = brst.slavnov_taylor(&s04, None).unwrap();
    assert!(zero_in(&m, &st, &[4, 6, 8]));
    let flipped: Vec<SourcePair> = brst
        .pairs()
        .unwrap()
        .iter()
        .map(|p| {
            let mut p = p.clone();
            if p.field == "Q" {
                p.sign = -p.sign;
                p.left_sign = -p.left_sign;
            }
            p
        })
        .collect();
    assert!(!zero_in(
        &m,
        &brst.slavnov_taylor(&s04, Some(&flipped)).unwrap(),
        &[4]
    ));
    // and the full regularised action does not: ST(S_0) = Delta_1 is evanescent, not zero, in D = 6
    assert!(!zero_in(
        &m,
        &brst.slavnov_taylor(brst.action().unwrap(), None).unwrap(),
        &[6]
    ));
}

/// `ST(S_0) = Delta_1` also in `D = 10`, and the oracle's `Delta1` in `D = 10` (the exported fixtures reach `D = 10`).
#[test]
fn st_of_s0_is_delta1_in_ten_dimensions() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let st = brst.slavnov_taylor(brst.action().unwrap(), None).unwrap();
    let delta = brst.breaking().unwrap();
    assert!(equal_in(&m, &st, delta, &[10]));
    let oracle = store_functional("sm_one_family_store", &m, "Delta1", 0);
    assert!(equal_in(&m, delta, &oracle, &[10]));
}

/// The `b_d` images of the frozen one-loop counterterms in their stored form: no full object (every full metric,
/// gamma and scalar product split into barred plus hatted; the oracle's `bd_` coefficients are "full minus barred"
/// and do contain full ones), the hatted parts hatted, and equal BY VALUE to the oracle's `bd_deltaS1`,
/// `bd_DeltaS1` (`D = 4, 6, 8`), class sets equal after the pruning of vanishing classes.
#[test]
#[ignore = "slow: 43-60 s at 16 threads under load (b_d of the 550-term deltaS1 and its oracle in D = 4, 6, 8); run by the gate"]
fn the_bd_image_of_deltas1_is_stored_hatted_and_equals_the_oracle_by_value() {
    bd_image_against_the_oracle("deltaS1", "bd_deltaS1", -1);
}

/// As [`the_bd_image_of_deltas1_is_stored_hatted_and_equals_the_oracle_by_value`], for `DeltaS1`.
#[test]
fn the_bd_image_of_capital_deltas1_is_stored_hatted_and_equals_the_oracle_by_value() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    bd_image_against_the_oracle("DeltaS1", "bd_DeltaS1", 0);
}

fn bd_image_against_the_oracle(entry: &str, oracle_name: &str, e: i64) {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/brst.rs:bd_image_against_the_oracle",
        || {
            bd_image_against_the_oracle_body(entry, oracle_name, e);
            Ok::<(), std::convert::Infallible>(())
        },
    )
    .unwrap();
}

/// The body of `bd_image_against_the_oracle`, inside its not-carried scope (a non-closing entry).
fn bd_image_against_the_oracle_body(entry: &str, oracle_name: &str, e: i64) {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let h = heads();
    let full = [h.g, h.gamma, h.sp];
    let has_full = |x: &LocalFunctional| {
        x.density().monomials().unwrap().iter().any(|mono| {
            let mut syms = std::collections::BTreeSet::new();
            collect_heads(mono.coefficient.as_view(), &mut syms);
            full.iter().any(|s| syms.contains(s))
        })
    };
    {
        // the stored counterterm carries its loop factor: refused by name, then stripped by the one named function
        let stored = store_functional("sm_one_family_store", &m, entry, e);
        assert!(matches!(
            brst.bd_image(&stored),
            Err(feynkit_renorm::action::ActionError::LoopFactor(_))
        ));
        let c = without_loop_factor(f, &stored, 1).unwrap();
        let mine = brst.bd_image(&c).unwrap();
        let oracle = store_functional("sm_one_family_store", &m, oracle_name, e);
        assert!(
            !has_full(&mine),
            "{oracle_name}: a full object in the stored b_d image"
        );
        assert!(
            has_full(&oracle),
            "{oracle_name}: the oracle's entry was expected in full-minus-barred form"
        );
        let oracle_u = without_loop_factor(f, &oracle, 1).unwrap();
        assert!(
            equal_in(&m, &mine, &oracle_u, &[4, 6, 8]),
            "{oracle_name}: differs from the oracle by value"
        );
        let split = integ(stored_form(f, oracle_u.density()).unwrap());
        assert!(!has_full(&split));
        let mut a = mine.leg_classes(f).unwrap();
        let mut b = oracle.leg_classes(f).unwrap();
        a.sort();
        b.sort();
        assert_eq!(a, b, "{oracle_name}: classes");
        let evanescent = mine
            .density()
            .monomials()
            .unwrap()
            .iter()
            .filter(|x| is_evanescent(x.coefficient.as_view()))
            .count();
        println!(
            "{oracle_name}: {} classes, {} monomials, {evanescent} of them hatted",
            a.len(),
            mine.density().len()
        );
    }
}

fn collect_heads(view: symbolica::atom::AtomView, out: &mut std::collections::BTreeSet<Symbol>) {
    use symbolica::atom::AtomView;
    match view {
        AtomView::Fun(fun) => {
            out.insert(fun.get_symbol());
            for a in fun.iter() {
                collect_heads(a, out);
            }
        }
        AtomView::Mul(x) => x.iter().for_each(|a| collect_heads(a, out)),
        AtomView::Add(x) => x.iter().for_each(|a| collect_heads(a, out)),
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            collect_heads(b, out);
            collect_heads(e, out);
        }
        _ => {}
    }
}

/// Report eq:linear-ids: `dS_0/db = d.A + xi b` and `dS_0/dwbar + d_mu dS_0/drho^mu = 0` for every factor; the ghost
/// equation also holds for `Delta_1` and fails for the gauge fixing alone.
#[test]
fn the_linear_identities() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    for r in ["G", "W", "B"] {
        assert!(
            brst.gauge_condition(brst.action().unwrap(), r)
                .unwrap()
                .is_zero(),
            "{r}"
        );
        assert!(
            brst.ghost_equation(brst.action().unwrap(), r)
                .unwrap()
                .is_zero(),
            "{r}"
        );
        assert!(
            brst.ghost_equation(brst.breaking().unwrap(), r)
                .unwrap()
                .is_zero(),
            "{r}"
        );
        assert!(
            !brst
                .ghost_equation(brst.gauge_fixing().unwrap(), r)
                .unwrap()
                .is_zero(),
            "{r}"
        );
    }
}

/// The three-family model: `ST(S_0) = Delta_1` in `D = 4, 6, 8` (zero in `D = 4`, not in `D = 6`), `Delta_1` stored
/// hatted (10 classes) and equal by value to the oracle's frozen `sm` `Delta1` in `D = 6, 8`.
#[test]
fn the_three_family_delta1() {
    let m = model("sm");
    let brst = Brst::new(&m);
    let st = brst.slavnov_taylor(brst.action().unwrap(), None).unwrap();
    let delta = brst.breaking().unwrap();
    assert!(equal_in(&m, &st, delta, &ALL));
    assert!(zero_in(&m, delta, &[4]) && !zero_in(&m, delta, &[6]));
    let h = heads();
    for mono in delta.density().monomials().unwrap() {
        let mut syms = std::collections::BTreeSet::new();
        collect_heads(mono.coefficient.as_view(), &mut syms);
        assert!(syms.contains(&h.gammahat) && !syms.contains(&h.gamma) && !syms.contains(&h.g));
    }
    assert_eq!(delta.leg_classes(m.fields()).unwrap().len(), 10);
    let oracle = store_functional("sm_store", &m, "Delta1", 0);
    assert!(equal_in(&m, delta, &oracle, &[6, 8]));
}

/// The verified store's `Delta1` (`(0, 0)`, the oracle's entry) has two monomials on each of the ghost-source
/// classes `gh_G gh_G src_G` and `gh_W gh_W src_W`, `-1/2 g f^{abc} (d_mu c^b) c^a K^{mu c}` and
/// `+1/2 g f^{abc} c^b (d_mu c^a) K^{mu c}`; a store written here has no term there. Decided by value: the two are
/// one monomial with opposite signs (exchange of the two ghosts: the antisymmetry of `f` and of the Grassmann
/// order), so their sum is exactly zero, each alone is not; the oracle read here and the raw `s S_0` here vanish on
/// both classes in `D = 4, 6, 8, 10`. Dropping the two classes drops no term. Control: a class of the
/// same entry that is not zero (`gh_B D Dbar`) is found non-zero by the same test.
#[test]
fn the_ghost_source_classes_of_delta1_vanish_by_value() {
    let m = model("sm_one_family");
    let oracle = store_functional("sm_one_family_store", &m, "Delta1", 0);
    let brst = Brst::new(&m);
    let raw = brst.breaking_raw().unwrap();
    let dims = [4, 6, 8, 10];
    for (r, dim) in [("G", 8), ("W", 3)] {
        let (gh, src) = (format!("gh_{r}"), format!("src_{r}"));
        let class = [gh.as_str(), gh.as_str(), src.as_str()];
        let adj = |n: u64| {
            feynkit_renorm::functional::label(
                &Space::Adjoint {
                    factor: r.into(),
                    dim,
                },
                n,
            )
        };
        let mu = feynkit_renorm::functional::label(&Space::Lorentz, 0);
        let f = heads().f.call((&adj(0), &adj(1), &adj(2)));
        let g = cpl(&m, r);
        let first = mono(
            &m,
            q(-1, 2) * &g * &f,
            vec![
                Occurrence::new(&gh, vec![adj(1)]).with_derivatives(vec![mu.clone()]),
                Occurrence::new(&gh, vec![adj(0)]),
                Occurrence::new(&src, vec![mu.clone(), adj(2)]),
            ],
        );
        let second = mono(
            &m,
            q(1, 2) * &g * &f,
            vec![
                Occurrence::new(&gh, vec![adj(1)]),
                Occurrence::new(&gh, vec![adj(0)]).with_derivatives(vec![mu.clone()]),
                Occurrence::new(&src, vec![mu.clone(), adj(2)]),
            ],
        );
        assert!(!first.is_zero() && !second.is_zero());
        assert!(
            !zero_in(&m, &integ(first.clone()), &[4, 6]),
            "{class:?}: one monomial vanishes"
        );
        let pair = &first + &second;
        assert!(
            pair.is_zero(),
            "{class:?}: the pair is not exactly zero: {pair:?}"
        );
        let theirs =
            LocalFunctional::integrate(oracle.density().restricted(&class).unwrap()).unwrap();
        assert!(zero_in(&m, &theirs, &dims), "{class:?}: oracle not zero");
        let mine = LocalFunctional::integrate(raw.density().restricted(&class).unwrap()).unwrap();
        assert!(zero_in(&m, &mine, &dims), "{class:?}: raw s S_0 not zero");
    }
    let control =
        LocalFunctional::integrate(oracle.density().restricted(&["gh_B", "D", "Dbar"]).unwrap())
            .unwrap();
    assert!(!zero_in(&m, &control, &[6, 8]), "the control vanishes");
}
