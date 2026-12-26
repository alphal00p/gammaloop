//! The bilinear `S_q(a, b)` of `brst.rs` and the quadratic pieces `[S_q(C)]^(l)` of `quadratic.rs`
//! (port of the oracle's `tests/test_sq.py`, report 02_method sec:m-vi eq:m-S-exact, eq:m-glue,
//! sec:m-beyond).
//!
//! The independent oracle is the gluing rule of `action_support` (vertex functions
//! only, pair signs read off `L_ext` in the test). Which check fixes which sign:
//! every pair sign with `s X != 0` by `L_ext` itself
//! (`the_pair_signs_read_off_l_ext_are_the_derived_ones`), the U(1) ghost by the
//! gauge fermion; the `(sign, side)` of the bilinear and the order of its
//! arguments by `glue == S_q` class by class (worked example, per-pair cases,
//! the whole action); the grade and Laurent combination at order three by the
//! `t^3` coefficient of the glue of `S_0 + t C^(1)(eps) + t^2 C^(2)(eps)`.
//! Values are compared as exact fingerprints, never as text.

mod action_support;
mod engine_support;

use action_support::{
    GluePair, Pieces, combination, glue, glue_classes, in_field_order, independent_pairs, monomial,
    part, scaled, zero_in,
};
use engine_support::{model, store_functional};
use feynkit_renorm::{
    brst::{Brst, SourcePair},
    exact::PrimeField,
    fields::Space,
    fingerprint::{Fingerprinter, Samples},
    functional::{Density, LocalFunctional, Occurrence, Side, coupling, fresh, heads},
    quadratic::{
        CountertermEntry, Laurent, counterterm_series, laurent_bilinear, quadratic_pieces,
    },
    spec::Model,
};
use symbolica::{
    atom::{Atom, AtomCore},
    domains::rational::Rational,
    symbol,
};

fn q(n: i64, d: i64) -> Atom {
    Atom::num(Rational::new(n, d))
}

fn integrate(d: Density) -> LocalFunctional {
    LocalFunctional::integrate(d).unwrap()
}

fn sum(a: &LocalFunctional, b: &LocalFunctional) -> LocalFunctional {
    integrate(a.density() + b.density())
}

/// A store coefficient without its loop factor `(1/(16 pi^2))^L`.
fn unit(m: &Model, name: &str, e: i64, order: i32) -> LocalFunctional {
    let raw = store_functional("sm_one_family_store", m, name, e);
    feynkit_renorm::brst::without_loop_factor(m.fields(), &raw, order as u32).unwrap()
}

/// `Y_R` (the `Q` part of `L_ext`) and `K = int Qbar i gammabar^mu P_L d_mu Q` (report sec:m-beyond).
fn worked_example_pieces(m: &Model, brst: &Brst) -> (LocalFunctional, LocalFunctional) {
    let y_r = part(m, brst.external().unwrap(), |fs| {
        fs.contains(&"src_Q") || fs.contains(&"src_Qbar")
    });
    let h = heads();
    let lq: Vec<Atom> = m
        .fields()
        .field("Q")
        .unwrap()
        .slots
        .iter()
        .map(|s| fresh(&s.space))
        .collect();
    let (sb, t, u) = (
        fresh(&Space::Spinor),
        fresh(&Space::Spinor),
        fresh(&Space::Spinor),
    );
    let mu = fresh(&Space::Lorentz);
    let mut qbar = vec![sb.clone()];
    qbar.extend(lq[1..].iter().cloned());
    let mut qq = vec![u.clone()];
    qq.extend(lq[1..].iter().cloned());
    let k = monomial(
        m,
        Atom::i() * h.gammabar.call((&mu, &sb, &t)) * h.pl.call((&t, &u)),
        vec![
            Occurrence::new("Qbar", qbar),
            Occurrence::new("Q", qq).with_derivatives(vec![mu]),
        ],
    );
    (y_r, k)
}

/// `coefficient * i g_s T^a delta_{w' w} [gammabar^nu q_nu P_L]` on `(gh_G(q), Qbar(p'), Q(p))`.
fn report_vertex(m: &Model, smp: &Samples, coefficient: &Atom) -> Atom {
    let h = heads();
    let legs = smp.legs();
    let (ga, (sqb, cqb, wqb), (sq, cq, wq)) = (
        &legs[0].labels[0],
        (&legs[1].labels[0], &legs[1].labels[1], &legs[1].labels[2]),
        (&legs[2].labels[0], &legs[2].labels[1], &legs[2].labels[2]),
    );
    let (nu, x) = (fresh(&Space::Lorentz), fresh(&Space::Spinor));
    Atom::i()
        * coefficient
        * Atom::var(coupling(m, "G").unwrap())
        * h.t.call((ga, cqb, cq))
        * h.delta.call((wqb, wq))
        * h.gammabar.call((&nu, sqb, &x))
        * h.p.call((legs[0].momentum as i64, &nu))
        * h.pl.call((&x, sq))
}

fn fp(m: &Model, d: usize, seed: u64) -> Fingerprinter<'_> {
    Fingerprinter::new(m, PrimeField::standard(), d)
        .unwrap()
        .with_seed(seed)
        .unwrap()
}

fn neg(fp: &Fingerprinter, v: &[u64]) -> Vec<u64> {
    let p = fp.field().p();
    v.iter().map(|&x| (p - x) % p).collect()
}

fn class(names: &[&str]) -> Vec<String> {
    names.iter().map(|s| s.to_string()).collect()
}

// ---------------------------------------------------------------------------------------------- signs

/// Every pair sign read off `L_ext` here equals the derived left sign of `Brst::pairs`; with them
/// `L_ext - sum_pairs s_X int X^* s X` vanishes; only the U(1) ghost has `s X = 0`.
#[test]
fn the_pair_signs_read_off_l_ext_are_the_derived_ones() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let pairs = independent_pairs(&m, &brst);
    let derived: Vec<(String, i64)> = brst
        .pairs()
        .unwrap()
        .iter()
        .map(|p| (p.source.clone(), p.left_sign))
        .collect();
    let mine: Vec<(String, i64)> = pairs.iter().map(|p| (p.source.clone(), p.sign)).collect();
    assert_eq!(mine, derived);
    let mut total = brst.external().unwrap().density().clone();
    let mut zero_variation = Vec::new();
    for pr in &pairs {
        let labels: Vec<Atom> = f
            .field(&pr.field)
            .unwrap()
            .slots
            .iter()
            .map(|s| fresh(&s.space))
            .collect();
        let var = brst.variation(&pr.field, &labels).unwrap();
        if var.is_zero() {
            zero_variation.push(pr.field.clone());
            continue;
        }
        let src = Density::monomial(
            f,
            Atom::num(pr.sign),
            vec![Occurrence::new(&pr.source, labels)],
        )
        .unwrap();
        total = &total - &src.product(f, &var).unwrap();
    }
    assert!(zero_in(&m, &integrate(total), &[4, 6, 8]));
    assert_eq!(zero_variation, vec!["gh_B"]);
}

// ---------------------------------------------------------------------------------------------- worked example

/// `[S_q(C)]^(2)` on `(gh_G(q), Qbar(p'), Q(p))` with `C = z Y_R + k K` is `+ i z k g_s T^a slashbar(q) P_L`
/// (report sec:m-beyond), in `D = 4, 6`: equal to the report's vertex, to the glue, to `S_q(C)` and to the second
/// difference of `ST(S_0 + t C)`; `S_q(z Y_R, k K)` alone is the vertex, `S_q(k K, z Y_R)` vanishes.
#[test]
fn the_worked_example_of_the_report() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let (y_r, k) = worked_example_pieces(&m, &brst);
    let (z, kk) = (q(3, 7), q(5, 11));
    let a = scaled(&m, &y_r, &z);
    let b = scaled(&m, &k, &kk);
    let c = sum(&a, &b);
    let pairs = independent_pairs(&m, &brst);
    let pc = Pieces::new(&c);
    let s0 = brst.action().unwrap();
    let st = |f: &LocalFunctional| brst.slavnov_taylor(f, None).unwrap();
    let second = integrate(
        &(st(&sum(s0, &scaled(&m, &c, &Atom::num(2)))).density()
            - &st(&sum(s0, &c))
                .density()
                .scale(m.fields(), &Atom::num(2))
                .unwrap())
            + st(s0).density(),
    );
    let half_second = scaled(&m, &second, &q(1, 2));
    for d in [4, 6, 8] {
        let fp = fp(&m, d, 11);
        let smp = fp.samples(&["gh_G", "Qbar", "Q"], 4, 5).unwrap();
        let formula = fp
            .evaluate(&report_vertex(&m, &smp, &(&z * &kk)), &smp)
            .unwrap();
        assert!(formula.iter().any(|&x| x != 0));
        let bil = fp
            .functional(&brst.quadratic_bilinear(&c, &c, None).unwrap(), &smp)
            .unwrap();
        let qp = fp
            .functional(&brst.quadratic_part(&c, None).unwrap(), &smp)
            .unwrap();
        let gl = fp
            .evaluate(&glue(&m, &pairs, &pc, &pc, smp.legs()), &smp)
            .unwrap();
        let sec = fp.functional(&half_second, &smp).unwrap();
        for (what, v) in [
            ("S_q(C, C)", &bil),
            ("S_q(C)", &qp),
            ("glue", &gl),
            ("second difference", &sec),
        ] {
            assert_eq!(v, &formula, "D = {d}: {what}");
        }
        assert_eq!(
            fp.functional(&brst.quadratic_bilinear(&a, &b, None).unwrap(), &smp)
                .unwrap(),
            formula
        );
        assert!(
            fp.functional(&brst.quadratic_bilinear(&b, &a, None).unwrap(), &smp)
                .unwrap()
                .iter()
                .all(|&x| x == 0)
        );
    }
}

/// Through the store: `deltaS1 = (z_s Y_R + k_s K)/eps`, `DeltaS1 = z_f Y_R`; at order 2 `eps^-2` gives
/// `i z_s k_s g_s T^a slashbar(q) P_L`, `eps^-1` gives `i z_f k_s ...`, no `eps^0` term; order 1 has no piece.
#[test]
fn the_worked_example_through_the_store() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let (y_r, k) = worked_example_pieces(&m, &brst);
    let (zs, ks, zf) = (q(3, 7), q(5, 11), q(-2, 13));
    let entries = vec![
        CountertermEntry::new(
            "deltaS1",
            1,
            "ct_singular",
            [(
                (0, -1),
                combination(&m, &[(zs.clone(), &y_r), (ks.clone(), &k)]),
            )],
        ),
        CountertermEntry::new("DeltaS1", 1, "ct_finite", [((0, 0), scaled(&m, &y_r, &zf))]),
    ];
    assert!(quadratic_pieces(&brst, &entries, 1).unwrap().is_empty());
    let pieces = quadratic_pieces(&brst, &entries, 2).unwrap();
    for d in [4, 6, 8] {
        let fp = fp(&m, d, 11);
        let smp = fp.samples(&["gh_G", "Qbar", "Q"], 4, 6).unwrap();
        for (e, coefficient) in [(-2, &zs * &ks), (-1, &zf * &ks)] {
            let want = fp
                .evaluate(&report_vertex(&m, &smp, &coefficient), &smp)
                .unwrap();
            assert!(want.iter().any(|&x| x != 0));
            assert_eq!(
                fp.functional(&pieces[&e], &smp).unwrap(),
                want,
                "D = {d}, eps^{e}"
            );
        }
        if let Some(zero) = pieces.get(&0) {
            assert!(fp.functional(zero, &smp).unwrap().iter().all(|&x| x == 0));
        }
    }
}

/// Negative controls of the worked example: the factors of the bilinear in the other order (the field derivative
/// on the side where it now stands) give minus the vertex; the `Q` and `Qbar` pairs with flipped signs give another
/// vertex; the reversed bilinear on the cross term gives zero.
#[test]
fn negative_controls_fail_the_worked_example() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let (y_r, k) = worked_example_pieces(&m, &brst);
    let (z, kk) = (q(3, 7), q(5, 11));
    let c = combination(&m, &[(z.clone(), &y_r), (kk.clone(), &k)]);
    let fp = fp(&m, 6, 11);
    let smp = fp.samples(&["gh_G", "Qbar", "Q"], 4, 5).unwrap();
    let formula = fp
        .evaluate(&report_vertex(&m, &smp, &(&z * &kk)), &smp)
        .unwrap();
    let swapped = {
        let mut total = Density::zero();
        for pr in brst.pairs().unwrap() {
            let labels: Vec<Atom> = f
                .field(&pr.field)
                .unwrap()
                .slots
                .iter()
                .map(|s| fresh(&s.space))
                .collect();
            let right = c
                .functional_derivative(f, &pr.field, &labels, Side::Right)
                .unwrap();
            let src = c
                .functional_derivative(f, &pr.source, &labels, pr.side)
                .unwrap();
            total = &total
                + &right
                    .product(f, &src)
                    .unwrap()
                    .scale(f, &Atom::num(pr.sign))
                    .unwrap();
        }
        integrate(total)
    };
    assert_eq!(fp.functional(&swapped, &smp).unwrap(), neg(&fp, &formula));
    let flipped: Vec<SourcePair> = brst
        .pairs()
        .unwrap()
        .iter()
        .map(|p| {
            let mut p = p.clone();
            if p.field == "Q" || p.field == "Qbar" {
                p.sign = -p.sign;
                p.left_sign = -p.left_sign;
            }
            p
        })
        .collect();
    assert_ne!(
        fp.functional(
            &brst.quadratic_bilinear(&c, &c, Some(&flipped)).unwrap(),
            &smp
        )
        .unwrap(),
        formula
    );
    let reversed = brst
        .quadratic_bilinear(&scaled(&m, &k, &kk), &scaled(&m, &y_r, &z), None)
        .unwrap();
    assert!(
        fp.functional(&reversed, &smp)
            .unwrap()
            .iter()
            .all(|&x| x == 0)
    );
}

// ---------------------------------------------------------------------------------------------- every pair, both grades

/// For every pair `X`, `A` = the source terms of `X` (for the U(1) ghost, which has none in `L_ext`, the test term
/// `src_gh_B d_m gh_B d_n gh_B d_m B_n`), `B` = the source-free tree terms of `X` with at most three legs; `C1 = A +
/// 2/3 B`, `C2 = 5/7 A + 3 B`; grade (1,2) = `S_q(C1, C2)`, grade (2,1) = `S_q(C2, C1)`, each equal to the glue on
/// every class it reaches (D = 6), and the glue with the sign of `X` flipped differs on every non-zero class.
#[test]
fn every_source_sign_at_grades_1_2_and_2_1() {
    let m = model("sm_one_family");
    let f = m.fields();
    let brst = Brst::new(&m);
    let s0 = brst.action().unwrap();
    let pairs = independent_pairs(&m, &brst);
    let fp = fp(&m, 6, 13);
    let h = heads();
    let mut report = Vec::new();
    for pr in &pairs {
        let x = pr.field.as_str();
        let src = pr.source.as_str();
        let a = if x == "gh_B" {
            let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
            monomial(
                &m,
                Atom::num(1),
                vec![
                    Occurrence::new(src, vec![]),
                    Occurrence::new("gh_B", vec![]).with_derivatives(vec![mu.clone()]),
                    Occurrence::new("gh_B", vec![]).with_derivatives(vec![nu.clone()]),
                    Occurrence::new("B", vec![nu]).with_derivatives(vec![mu]),
                ],
            )
        } else {
            part(&m, brst.external().unwrap(), |fs| fs.contains(&src))
        };
        let b = part(&m, s0, |fs| {
            fs.contains(&x) && fs.len() <= 3 && !fs.iter().any(|g| f.field(g).unwrap().is_source())
        });
        assert!(!a.is_zero() && !b.is_zero(), "{x}");
        let c1 = combination(&m, &[(Atom::num(1), &a), (q(2, 3), &b)]);
        let c2 = combination(&m, &[(q(5, 7), &a), (Atom::num(3), &b)]);
        let flipped: Vec<GluePair> = pairs
            .iter()
            .map(|p| GluePair {
                sign: if p.field == x { -p.sign } else { p.sign },
                ..p.clone()
            })
            .collect();
        let _ = &h;
        let mut line = format!("{x:6} src={src:12}");
        for (grade, first, second) in [("(1,2)", &c1, &c2), ("(2,1)", &c2, &c1)] {
            let result = brst.quadratic_bilinear(first, second, None).unwrap();
            let (pa, pb) = (Pieces::new(first), Pieces::new(second));
            let classes = glue_classes(&pairs, &pa, &pb);
            let (mut equal, mut nonzero, mut flip_differs) = (0, 0, 0);
            for cls in &classes {
                let cls = in_field_order(&m, cls);
                let smp = fp.samples(&cls, 3, 19).unwrap();
                let want = fp
                    .evaluate(&glue(&m, &pairs, &pa, &pb, smp.legs()), &smp)
                    .unwrap();
                let got = fp.functional(&result, &smp).unwrap();
                assert_eq!(got, want, "{x} {grade} {cls:?}");
                equal += 1;
                if want.iter().any(|&v| v != 0) {
                    nonzero += 1;
                    let flip = fp
                        .evaluate(&glue(&m, &flipped, &pa, &pb, smp.legs()), &smp)
                        .unwrap();
                    if flip != want {
                        flip_differs += 1;
                    }
                }
            }
            assert!(nonzero > 0, "{x} {grade}: no non-zero class");
            assert_eq!(
                flip_differs, nonzero,
                "{x} {grade}: a flipped sign of {x} is not seen on every non-zero class"
            );
            line += &format!(
                "  {grade}: equal {equal}/{}, nonzero {nonzero}, flip differs {flip_differs}",
                classes.len()
            );
        }
        report.push(line);
    }
    for line in &report {
        println!("{line}");
    }
    assert_eq!(report.len(), 18);
}

// ---------------------------------------------------------------------------------------------- the store

/// With `A = deltaS1`, `B = DeltaS1` of the one-family store: `S_q(A + B) = S_q(A) + S_q(B) + S_q(A, B) + S_q(B, A)`;
/// `S_q(A, B) != S_q(B, A)`; on the classes where they differ (up to four legs) each ordering equals its own glue.
#[test]
#[ignore = "slow: 36-45 s at 16 threads under load; run by the gate"]
fn polarisation_and_order_on_the_store() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let a = unit(&m, "deltaS1", -1, 1);
    let b = unit(&m, "DeltaS1", 0, 1);
    let ab = brst.quadratic_bilinear(&a, &b, None).unwrap();
    let ba = brst.quadratic_bilinear(&b, &a, None).unwrap();
    let qp = |x: &LocalFunctional| brst.quadratic_part(x, None).unwrap();
    let rest = integrate(
        &(&(&(qp(&sum(&a, &b)).density() - qp(&a).density()) - qp(&b).density()) - ab.density())
            - ba.density(),
    );
    assert!(zero_in(&m, &rest, &[4, 6, 8]));
    let diff = integrate(ab.density() - ba.density());
    let pairs = independent_pairs(&m, &brst);
    let (pa, pb) = (Pieces::new(&a), Pieces::new(&b));
    let fp = fp(&m, 6, 13);
    let mut differing = 0;
    for cls in diff.leg_classes(m.fields()).unwrap() {
        if cls.len() > 4 {
            continue;
        }
        let smp = fp.samples(&cls, 3, 7).unwrap();
        if fp.functional(&diff, &smp).unwrap().iter().all(|&x| x == 0) {
            continue;
        }
        differing += 1;
        assert_eq!(
            fp.functional(&ab, &smp).unwrap(),
            fp.evaluate(&glue(&m, &pairs, &pa, &pb, smp.legs()), &smp)
                .unwrap(),
            "{cls:?}"
        );
        assert_eq!(
            fp.functional(&ba, &smp).unwrap(),
            fp.evaluate(&glue(&m, &pairs, &pb, &pa, smp.legs()), &smp)
                .unwrap(),
            "{cls:?}"
        );
    }
    println!(
        "S_q(deltaS1, DeltaS1) != S_q(DeltaS1, deltaS1) on {differing} classes of at most four legs"
    );
    assert!(differing > 0);
}

/// (name, role, bookkeeping, vertex, keys, content) of a store entry of the test.
type Shape<'a> = (
    String,
    &'static str,
    &'static str,
    bool,
    Vec<(u32, i64)>,
    &'a LocalFunctional,
);

/// Entries of loop order `order` that are not part of `C` (the oracle's `_not_in_c`): `E`, `hatDelta`, `deltaS_eta`,
/// `Lambda` (bookkeeping B*) and `bd_deltaS`, `bd_DeltaS`, `Sq` (bookkeeping A), with multiples of `even` (ghost
/// number 0) or `odd` (ghost number 1) that would change `[S_q(C)]` if they entered `C`.
fn not_in_c(
    m: &Model,
    order: usize,
    target: usize,
    even: &LocalFunctional,
    odd: &LocalFunctional,
    have: &[CountertermEntry],
) -> Vec<CountertermEntry> {
    let depth = (target - order) as u32;
    let lifted: Vec<(u32, i64)> = (0..=depth).map(|n| (n, 0)).collect();
    let tagged: Vec<(u32, i64)> = (1..=order as i64)
        .flat_map(|k| (1..=(k as u32 + depth)).map(move |r| (r, -k)))
        .collect();
    let mut shapes: Vec<Shape> = vec![
        (
            format!("E{order}"),
            "ct_finite",
            "B",
            true,
            lifted.clone(),
            even,
        ),
        (
            format!("hatDelta{order}"),
            "breaking",
            "B",
            true,
            lifted,
            odd,
        ),
        (
            format!("deltaS{order}_eta"),
            "ct_singular",
            "B",
            false,
            tagged.clone(),
            even,
        ),
        (
            format!("Lambda{order}"),
            "breaking",
            "B",
            false,
            tagged,
            odd,
        ),
        (
            format!("bd_deltaS{order}"),
            "breaking",
            "A",
            true,
            (1..=order as i64).map(|k| (0, -k)).collect(),
            odd,
        ),
        (
            format!("bd_DeltaS{order}"),
            "breaking",
            "A",
            true,
            vec![(0, 0)],
            odd,
        ),
    ];
    if order >= 2 {
        shapes.push((
            format!("Sq{order}"),
            "breaking",
            "A",
            true,
            (0..=order as i64).map(|k| (0, -k)).collect(),
            odd,
        ));
    }
    let mut out = Vec::new();
    for (i, (name, role, bookkeeping, vertex, keys, f)) in shapes.into_iter().enumerate() {
        if have.iter().any(|e| e.name == name) {
            continue;
        }
        let laurent = keys
            .iter()
            .enumerate()
            .map(|(j, key)| (*key, scaled(m, f, &q(j as i64 + 1, i as i64 + 2))));
        let mut entry = CountertermEntry::new(&name, order, role, laurent);
        entry.bookkeeping = bookkeeping.to_owned();
        entry.vertex = vertex;
        out.push(entry);
    }
    out
}

fn same_pieces(m: &Model, a: &Laurent, b: &Laurent) -> bool {
    let keys: std::collections::BTreeSet<i64> = a.keys().chain(b.keys()).copied().collect();
    keys.iter().all(|e| {
        let zero = LocalFunctional::default();
        let d =
            integrate(a.get(e).unwrap_or(&zero).density() - b.get(e).unwrap_or(&zero).density());
        zero_in(m, &d, &[4, 6, 8])
    })
}

/// `C^(L) = deltaS^(L) + DeltaS^(L)`, never a remainder: a store that also holds every other entry of order 1
/// gives the same series and pieces; `E1` folded into `DeltaS1` changes `[S_q(C)]^(2)` at `eps^-1` and `eps^0`;
/// `deltaS1` / `DeltaS1` that are not counterterms of every bookkeeping are refused by name.
#[test]
fn the_counterterms_are_never_the_remainders() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let (y_r, k) = worked_example_pieces(&m, &brst);
    let (zs, ks, zf) = (q(3, 7), q(5, 11), q(-2, 13));
    let plain = vec![
        CountertermEntry::new(
            "deltaS1",
            1,
            "ct_singular",
            [((0, -1), combination(&m, &[(zs, &y_r), (ks, &k)]))],
        ),
        CountertermEntry::new("DeltaS1", 1, "ct_finite", [((0, 0), scaled(&m, &y_r, &zf))]),
    ];
    let even = sum(&y_r, &k);
    let odd = integrate(
        brst.b_d()
            .unwrap()
            .apply(m.fields(), even.density())
            .unwrap(),
    );
    let extra = not_in_c(&m, 1, 2, &even, &odd, &plain);
    let names: Vec<&str> = extra.iter().map(|e| e.name.as_str()).collect();
    assert_eq!(
        names,
        [
            "E1",
            "hatDelta1",
            "deltaS1_eta",
            "Lambda1",
            "bd_deltaS1",
            "bd_DeltaS1"
        ]
    );
    let full: Vec<CountertermEntry> = plain.iter().chain(&extra).cloned().collect();
    assert_eq!(
        counterterm_series(&full, 1).unwrap(),
        counterterm_series(&plain, 1).unwrap()
    );
    let pieces = quadratic_pieces(&brst, &plain, 2).unwrap();
    assert_eq!(quadratic_pieces(&brst, &full, 2).unwrap(), pieces);
    // the control: E1 folded into DeltaS1 changes the result at eps^-1 and eps^0
    let e1 = extra[0].laurent[&(0, 0)].clone();
    let folded = vec![
        plain[0].clone(),
        CountertermEntry::new(
            "DeltaS1",
            1,
            "ct_finite",
            [((0, 0), sum(&plain[1].laurent[&(0, 0)], &e1))],
        ),
    ];
    let with_e1 = quadratic_pieces(&brst, &folded, 2).unwrap();
    let differs: Vec<i64> = [-2, -1, 0]
        .into_iter()
        .filter(|e| {
            let zero = LocalFunctional::default();
            let d = integrate(
                with_e1.get(e).unwrap_or(&zero).density()
                    - pieces.get(e).unwrap_or(&zero).density(),
            );
            !zero_in(&m, &d, &[4, 6, 8])
        })
        .collect();
    assert_eq!(differs, vec![-1, 0]);
    // refusals by name
    for (name, role, bookkeeping, vertex, key, f) in [
        ("deltaS1", "ct_singular", "B", true, (0, -1), &even),
        ("DeltaS1", "ct_finite", "", false, (0, 0), &even),
        ("deltaS1", "breaking", "", true, (0, -1), &odd),
        ("DeltaS1", "ct_singular", "", true, (0, 0), &even),
    ] {
        let mut bad = CountertermEntry::new(name, 1, role, [(key, f.clone())]);
        bad.bookkeeping = bookkeeping.to_owned();
        bad.vertex = vertex;
        let err = counterterm_series(&[bad], 1).unwrap_err().to_string();
        assert!(err.contains("is not a counterterm"), "{err}");
    }
}

/// The one-family store (`deltaS1`, `DeltaS1`) with every other order-1 entry added gives the same `C^(1)` and the
/// same `[S_q(C)]^(2)` as the store alone.
#[test]
#[ignore = "slow: 40-52 s at 16 threads under load; run by the gate"]
fn the_one_family_store_never_takes_a_remainder() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let (y_r, k) = worked_example_pieces(&m, &brst);
    let even = sum(&y_r, &k);
    let odd = integrate(
        brst.b_d()
            .unwrap()
            .apply(m.fields(), even.density())
            .unwrap(),
    );
    // the one-family store with every other order-1 entry
    let store = vec![
        CountertermEntry::new(
            "deltaS1",
            1,
            "ct_singular",
            [((0, -1), unit(&m, "deltaS1", -1, 1))],
        ),
        CountertermEntry::new(
            "DeltaS1",
            1,
            "ct_finite",
            [((0, 0), unit(&m, "DeltaS1", 0, 1))],
        ),
    ];
    let with_rest: Vec<CountertermEntry> = store
        .iter()
        .cloned()
        .chain(not_in_c(&m, 1, 2, &even, &odd, &store))
        .collect();
    assert_eq!(
        counterterm_series(&with_rest, 1).unwrap(),
        counterterm_series(&store, 1).unwrap()
    );
    assert!(same_pieces(
        &m,
        &quadratic_pieces(&brst, &with_rest, 2).unwrap(),
        &quadratic_pieces(&brst, &store, 2).unwrap()
    ));
}

/// `quadratic_pieces` needs every lower order and refuses `eta` keys; `counterterm_series` sums the entries;
/// `laurent_bilinear` multiplies the Laurent series; `S_q` refuses an odd functional.
#[test]
fn quadratic_pieces_input_checks() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let store = vec![
        CountertermEntry::new(
            "deltaS1",
            1,
            "ct_singular",
            [((0, -1), unit(&m, "deltaS1", -1, 1))],
        ),
        CountertermEntry::new(
            "DeltaS1",
            1,
            "ct_finite",
            [((0, 0), unit(&m, "DeltaS1", 0, 1))],
        ),
    ];
    assert!(quadratic_pieces(&brst, &store, 3).is_err());
    let series = counterterm_series(&store, 1).unwrap();
    assert_eq!(series.keys().copied().collect::<Vec<_>>(), vec![-1, 0]);
    let tagged = vec![CountertermEntry::new(
        "deltaS1",
        1,
        "ct_singular",
        [((1, -1), series[&-1].clone())],
    )];
    assert!(counterterm_series(&tagged, 1).is_err());
    let (y_r, k) = worked_example_pieces(&m, &brst);
    let a: Laurent = [(-1, y_r.clone()), (2, y_r.clone())].into_iter().collect();
    let b: Laurent = [(1, k.clone())].into_iter().collect();
    let prod = laurent_bilinear(&brst, &a, &b).unwrap();
    assert_eq!(prod.keys().copied().collect::<Vec<_>>(), vec![0, 3]);
    let direct = brst.quadratic_bilinear(&y_r, &k, None).unwrap();
    assert_eq!(prod[&0], direct);
    assert_eq!(prod[&3], direct);
    let odd = monomial(&m, Atom::num(1), vec![Occurrence::new("gh_B", vec![])]);
    assert!(brst.quadratic_bilinear(&odd, &k, None).is_err());
}

// ---------------------------------------------------------------------------------------------- order three

/// `S_0 + sum_L t^L sum_e eps^e C^(L)_e` with formal `t`, `eps` (entry by entry, not through `counterterm_series`).
fn whole_action(
    m: &Model,
    s0: &LocalFunctional,
    entries: &[CountertermEntry],
    t: &Atom,
    eps: &Atom,
) -> LocalFunctional {
    let mut total = s0.density().clone();
    for entry in entries {
        for (&(r, e), f) in &entry.laurent {
            assert_eq!(r, 0);
            let c = t.pow(Atom::num(entry.loop_order as i64)) * eps.pow(Atom::num(e));
            total = &total + &f.density().scale(m.fields(), &c).unwrap();
        }
    }
    integrate(total)
}

/// `{e: coefficient of t^tp eps^e}` of a polynomial in `t` and Laurent polynomial in `eps`.
fn coefficients(
    expr: &Atom,
    t: &Atom,
    eps: &Atom,
    tp: i64,
    shift: i64,
) -> std::collections::BTreeMap<i64, Atom> {
    let mut out = std::collections::BTreeMap::new();
    let shifted = (expr * eps.pow(Atom::num(shift))).expand();
    for (mt, ct) in shifted.coefficient_list::<u8>(std::slice::from_ref(t)) {
        if mt != t.pow(Atom::num(tp)) {
            continue;
        }
        for (me, ce) in ct.coefficient_list::<u8>(std::slice::from_ref(eps)) {
            let power = (0..4 * shift)
                .find(|&k| me == eps.pow(Atom::num(k)))
                .expect("a power of eps");
            out.insert(power - shift, ce);
        }
    }
    out
}

/// A store with `C^(1)` (keys -1, 0, 1) and `C^(2)` (keys -2, -1, 0, 1), each coefficient a different rational
/// combination of pieces with BRST sources and the fields they pair with (the oracle's `_order3_store`).
fn order3_store(m: &Model, brst: &Brst) -> Vec<CountertermEntry> {
    let (y_r, k) = worked_example_pieces(m, brst);
    let ext = brst.external().unwrap();
    let y_gh = part(m, ext, |fs| fs.contains(&"src_gh_G"));
    let y_a = part(m, ext, |fs| fs.contains(&"src_G"));
    let gqq = |fs: &[&str]| {
        let mut v: Vec<&str> = fs.to_vec();
        v.sort();
        v == ["G", "Q", "Qbar"] || v == ["Q", "Qbar"]
    };
    let v = part(m, brst.classical().unwrap(), gqq);
    let gh = part(m, brst.gauge_fixing().unwrap(), |fs| {
        fs.contains(&"agh_G") && !fs.contains(&"b_G")
    });
    let vb = part(m, brst.classical().unwrap(), |fs| {
        fs.contains(&"Ebar") || (fs.contains(&"B") && fs.len() <= 3)
    });
    let blocks = [&y_r, &y_gh, &y_a, ext, &k, &v, &gh, &vb];
    // a fixed table of small rationals (the oracle draws them from a seeded generator)
    let mut state: u64 = 20_261_130;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as i64
    };
    let mut combo = || {
        let parts: Vec<(Atom, &LocalFunctional)> = blocks
            .iter()
            .map(|b| (q(next() % 19 - 9, next() % 7 + 1), *b))
            .collect();
        combination(m, &parts)
    };
    vec![
        CountertermEntry::new("deltaS1", 1, "ct_singular", [((0, -1), combo())]),
        CountertermEntry::new(
            "DeltaS1",
            1,
            "ct_finite",
            [((0, 0), combo()), ((0, 1), combo())],
        ),
        CountertermEntry::new(
            "deltaS2",
            2,
            "ct_singular",
            [((0, -2), combo()), ((0, -1), combo())],
        ),
        CountertermEntry::new(
            "DeltaS2",
            2,
            "ct_finite",
            [((0, 0), combo()), ((0, 1), combo())],
        ),
    ]
}

/// The source antibrackets of grades (1,2) and (2,1) generated a second way: the `t^3` coefficient of the glue of
/// `S_0 + t C^(1)(eps) + t^2 C^(2)(eps)` (no grade split, no Laurent product, no functional derivative; pair signs
/// from `L_ext`) equals `quadratic_pieces(store, 3)` (with every non-`C` entry of orders 1 and 2 in the store) on every
/// open vertex in `D = 6`, at `eps^-3 .. eps^2`; every one of these powers is non-zero on some class.
#[test]
fn grades_1_2_and_2_1_from_the_whole_action() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let st = order3_store(&m, &brst);
    let (y_r, k) = worked_example_pieces(&m, &brst);
    let even = sum(&y_r, &k);
    let odd = integrate(
        brst.b_d()
            .unwrap()
            .apply(m.fields(), even.density())
            .unwrap(),
    );
    let mut full = st.clone();
    full.extend(not_in_c(&m, 1, 3, &even, &odd, &st));
    full.extend(not_in_c(&m, 2, 3, &even, &odd, &st));
    let pieces = quadratic_pieces(&brst, &full, 3).unwrap();
    let (t, eps) = (
        Atom::var(symbol!("quadratic_test::t")),
        Atom::var(symbol!("quadratic_test::epsilon")),
    );
    let s0 = brst.action().unwrap();
    let action = whole_action(&m, s0, &st, &t, &eps);
    let counterterms = integrate(action.density() - s0.density());
    let pairs = independent_pairs(&m, &brst);
    let pw = Pieces::new(&action);
    let pc = Pieces::new(&counterterms);
    let mut classes = glue_classes(&pairs, &pc, &pc);
    for f in pieces.values() {
        for c in f.leg_classes(m.fields()).unwrap() {
            let mut c = c.clone();
            c.sort();
            classes.insert(c);
        }
    }
    let fp = fp(&m, 6, 17);
    let mut nonzero: std::collections::BTreeMap<i64, usize> = Default::default();
    for cls in &classes {
        let cls = in_field_order(&m, cls);
        let smp = fp.samples(&cls, 3, 19).unwrap();
        let oracle = coefficients(&glue(&m, &pairs, &pw, &pw, smp.legs()), &t, &eps, 3, 4);
        let keys: std::collections::BTreeSet<i64> =
            oracle.keys().chain(pieces.keys()).copied().collect();
        for e in keys {
            let want = match oracle.get(&e) {
                Some(x) => fp.evaluate(x, &smp).unwrap(),
                None => vec![0; smp.n()],
            };
            let got = match pieces.get(&e) {
                Some(f) => fp.functional(f, &smp).unwrap(),
                None => vec![0; smp.n()],
            };
            assert_eq!(got, want, "{cls:?} eps^{e}");
            if want.iter().any(|&x| x != 0) {
                *nonzero.entry(e).or_default() += 1;
            }
        }
    }
    println!(
        "grades (1,2), (2,1): classes {}, non-zero per power of eps {nonzero:?}, pieces {:?}",
        classes.len(),
        pieces.keys().collect::<Vec<_>>()
    );
    assert_eq!(
        nonzero.keys().copied().collect::<Vec<_>>(),
        (-3..=2).collect::<Vec<_>>()
    );
}

/// `[S_q(C)]^(2)` of the one-family store (`C^(1) = deltaS1 + DeltaS1`) against the glue of the store's coefficients
/// on every class, `eps^-2, -1, 0`, `D = 6`: equal everywhere; 70 classes, 41 with a non-zero coefficient (the counts
/// of the oracle's `test_glue_equals_quadratic_pieces_on_the_store`, cited).
#[test]
fn the_glue_equals_the_quadratic_pieces_on_the_store() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let cs = unit(&m, "deltaS1", -1, 1);
    let ds = unit(&m, "DeltaS1", 0, 1);
    let store = vec![
        CountertermEntry::new("deltaS1", 1, "ct_singular", [((0, -1), cs.clone())]),
        CountertermEntry::new("DeltaS1", 1, "ct_finite", [((0, 0), ds.clone())]),
    ];
    let pieces = quadratic_pieces(&brst, &store, 2).unwrap();
    let pairs = independent_pairs(&m, &brst);
    let (pcs, pds) = (Pieces::new(&cs), Pieces::new(&ds));
    let combos: [(i64, Vec<(&Pieces, &Pieces)>); 3] = [
        (-2, vec![(&pcs, &pcs)]),
        (-1, vec![(&pcs, &pds), (&pds, &pcs)]),
        (0, vec![(&pds, &pds)]),
    ];
    let mut classes = std::collections::BTreeSet::new();
    for f in pieces.values() {
        for c in f.leg_classes(m.fields()).unwrap() {
            classes.insert(c);
        }
    }
    let fp = fp(&m, 6, 13);
    let p = fp.field().p();
    let mut nonzero = 0;
    for cls in &classes {
        let smp = fp.samples(cls, 3, 7).unwrap();
        let mut any = false;
        for (e, combo) in &combos {
            let mut want = vec![0u64; smp.n()];
            for (a, b) in combo {
                let v = fp
                    .evaluate(&glue(&m, &pairs, a, b, smp.legs()), &smp)
                    .unwrap();
                for (w, x) in want.iter_mut().zip(v) {
                    *w = (*w + x) % p;
                }
            }
            let got = match pieces.get(e) {
                Some(f) => fp.functional(f, &smp).unwrap(),
                None => vec![0; smp.n()],
            };
            assert_eq!(got, want, "{cls:?} eps^{e}");
            any |= want.iter().any(|&x| x != 0);
        }
        nonzero += usize::from(any);
    }
    println!(
        "[S_q(C)]^(2) of the one-family store: {} classes, {nonzero} non-zero",
        classes.len()
    );
    assert_eq!((classes.len(), nonzero), (70, 41));
}

#[test]
fn the_class_helpers_are_consistent() {
    // a guard of the test support: the glue reaches the worked example's class
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let (y_r, k) = worked_example_pieces(&m, &brst);
    let pairs = independent_pairs(&m, &brst);
    let c = sum(&y_r, &k);
    let pc = Pieces::new(&c);
    assert!(glue_classes(&pairs, &pc, &pc).contains(&class(&["Q", "Qbar", "gh_G"])));
}
