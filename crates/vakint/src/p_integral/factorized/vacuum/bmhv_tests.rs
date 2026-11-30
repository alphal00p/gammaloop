//! The vacuum entry under Idenso's BMHV algebra (`VacuumOptions::algebra`
//! with `GammaScheme::Bmhv`, spectators `Opaque`): hatted and barred loop
//! components written through the embedding tensors `PiHat`, `PiBar`, open
//! split ports, open Dirac words, closed bosonic traces and rank-four
//! averages. Every value is compared EXACTLY (all orders vakint returns) with
//! the conventional evaluation of its `D`-dimensional average, and the poles
//! with independently derived numbers (Euclidean `d^dk / pi^(d/2)`, `dh = -2
//! eta`; vakint's sign conventions through the ratio to `int 1/P^2`).
//! RustRed only, FORM at a path that does not exist.

use idenso::dirac::{BMHV, BmhvSpaces, GammaScheme, GammaSimplifySettings};
use idenso::tensor::AlgebraSettings;
use symbolica::atom::Symbol;

use super::super::FactorizedVertex;
use super::options_tests::{
    BIS, DH, DIM, DOT, EDGE, GAMMA, METRIC, assert_equal, atom, by_vakint, compact, dummy,
    evaluate, line, opaque, port, q, settings, spinor, tadpole,
};
use super::*;
use crate::utils::vakint_macros::vk_symbol;

fn dh() -> Atom {
    atom(DH)
}

fn epsilon() -> Symbol {
    vk_symbol!(&settings().epsilon_symbol)
}

/// The algebra of the BMHV scheme with the full dimension of the values and
/// the hatted dimension `dh`, spectators `Opaque`.
fn bmhv() -> VacuumOptions {
    let spaces = BmhvSpaces::new(
        FactorizedNumerator::default_dimension(),
        symbolica::symbol!(DH),
    )
    .unwrap();
    VacuumOptions {
        algebra: Some(AlgebraSettings {
            gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
            epsilon: false,
            ..Default::default()
        }),
        ..opaque()
    }
}

/// A slot `mink(dh, edge(1, k))` (hatted dummy).
fn hat_dummy(k: usize) -> String {
    dummy(DH, k)
}

/// `PiHat(mink(D, a), mink(dh, y)) Q(e, mink(D, a))`: the hatted component of
/// `Q(e)` with the index `hat`, embedded (full dummy `a`).
fn hat_of(e: usize, a: usize, hat: &str) -> String {
    format!(
        "{}({},{hat})*{}",
        BMHV.hat.get_name(),
        dummy(DIM, a),
        q(e, &dummy(DIM, a))
    )
}

/// `PiBar(mink(D, a), mink(4, x)) Q(e, mink(D, a))`.
fn bar_of(e: usize, a: usize, bar: &str) -> String {
    format!(
        "{}({},{bar})*{}",
        BMHV.bar.get_name(),
        dummy(DIM, a),
        q(e, &dummy(DIM, a))
    )
}

/// `lhat^2` of the loop momentum of edge 1 (full dummies `a`, `a + 1`, hatted `y`).
fn hat_square(e: usize, a: usize, y: usize) -> String {
    format!(
        "{}*{}",
        hat_of(e, a, &hat_dummy(y)),
        hat_of(e, a + 1, &hat_dummy(y))
    )
}

/// The conventional value (default options) of the tadpole with `numerator`.
fn conventional(numerator: &str, power: i64) -> Atom {
    evaluate(
        &tadpole("conventional", power, numerator, &[]),
        &VacuumOptions::default(),
    )
    .unwrap()
    .value
}

/// The value of `factor` on the tadpole of power `power` with open `ports`, under BMHV.
fn by_bmhv(label: &str, power: i64, factor: &str, ports: &[String]) -> Atom {
    evaluate(&tadpole(label, power, factor, ports), &bmhv())
        .unwrap_or_else(|e| panic!("{label}: {e}"))
        .value
}

/// The coefficient of `eps^order` of a Laurent value (`eps` only in integer
/// powers of its own after expansion).
fn coefficient(value: &Atom, order: i64) -> Atom {
    let eps = epsilon();
    let power = |factor: AtomView<'_>| -> i64 {
        match factor {
            AtomView::Var(v) if v.get_symbol() == eps => 1,
            AtomView::Pow(p) => match p.get_base_exp() {
                (AtomView::Var(v), e) if v.get_symbol() == eps => i64::try_from(e).unwrap(),
                _ => 0,
            },
            _ => 0,
        }
    };
    let expanded = value.expand();
    let terms: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        other => vec![other],
    };
    let mut kept = Atom::Zero;
    for term in terms {
        let n = match term {
            AtomView::Mul(m) => m.iter().map(power).sum(),
            other => power(other),
        };
        if n == order {
            kept += term.to_owned();
        }
    }
    (kept * Atom::var(eps).pow(Atom::num(-order))).expand()
}

fn assert_zero(label: &str, value: &Atom) {
    assert!(value.expand().is_zero(), "{label}: {value}");
}

/// The external momentum of the child (edge 20, not a line of the tadpole).
const K: usize = 20;

fn k_square() -> Atom {
    atom(&format!("{DOT}({},{})", compact(K, DIM), compact(K, DIM)))
}

fn khat_square() -> Atom {
    atom(&format!("{DOT}({},{})", compact(K, DH), compact(K, DH)))
}

/// The hatted one-loop child `int (lhat + khat)^2 / ((l^2 + M^2)((l + k)^2 + M^2))`
/// Taylor-expanded to degree 2 in `k`, piece by piece (seven pieces): each
/// equals its `D`-dimensional average exactly, its pole over the pole of
/// `int 1/P^2` is the independently derived ratio, and the child's pole is
/// `(khat^2/3 + eta k^2/6 + eta M^2)/eps` (Euclidean).
#[test]
fn the_hatted_one_loop_child_piece_by_piece() {
    let lhat2 = hat_square(1, 1, 101);
    let lk = format!("{DOT}({},{})", compact(1, DIM), compact(K, DIM));
    let kk = format!("{DOT}({},{})", compact(K, DIM), compact(K, DIM));
    let ll = format!("{DOT}({},{})", compact(1, DIM), compact(1, DIM));
    let lhatkhat = format!(
        "{}*{}",
        hat_of(1, 3, &hat_dummy(102)),
        q(K, &hat_dummy(102))
    );
    let khat2 = format!("{DOT}({},{})", compact(K, DH), compact(K, DH));
    let (dh, m2, d_f, d_h) = (dh(), atom("muvsq"), k_square(), khat_square());
    let calibration = conventional("1", 2);

    // (label, factor, power, exact value, pole ratio to int 1/P^2, weight in the toy)
    let pieces = [
        (
            "lhat^2",
            lhat2.clone(),
            2,
            &dh * conventional(&format!("{ll}/{DIM}"), 2),
            &m2 * &dh / Atom::num(2),
            1,
        ),
        (
            "lhat^2 l.k",
            format!("{lhat2}*{lk}"),
            3,
            Atom::Zero,
            Atom::Zero,
            -2,
        ),
        (
            "lhat^2 k.k",
            format!("{lhat2}*{kk}"),
            3,
            &dh * conventional(&format!("{ll}*{kk}/{DIM}"), 3),
            &d_f * &dh / Atom::num(4),
            -1,
        ),
        (
            "lhat^2 (l.k)^2",
            format!("{lhat2}*({lk})^2"),
            4,
            (&dh * &d_f + Atom::num(2) * &d_h)
                * conventional(&format!("({ll})^2/({DIM}*({DIM}+2))"), 4),
            &d_h / Atom::num(12) + &d_f * &dh / Atom::num(24),
            4,
        ),
        ("lhat.khat", lhatkhat.clone(), 2, Atom::Zero, Atom::Zero, 2),
        (
            "lhat.khat l.k",
            format!("{lhatkhat}*{lk}"),
            3,
            &d_h * conventional(&format!("{ll}/{DIM}"), 3),
            &d_h / Atom::num(4),
            -4,
        ),
        ("khat^2", khat2, 2, &d_h * &calibration, d_h.clone(), 1),
    ];
    let mut toy = Atom::Zero;
    for (label, factor, power, exact, ratio, weight) in pieces {
        let got = by_bmhv(label, power, &factor, &[]);
        if exact.is_zero() {
            assert_zero(label, &got);
        } else {
            assert_equal(label, &got, &exact);
        }
        assert_zero(
            &format!("{label} pole ratio"),
            &(coefficient(&got, -1) - &ratio * coefficient(&calibration, -1)),
        );
        toy += Atom::num(weight) * got;
    }
    // Euclidean (khat^2/3 + eta k^2/6 + eta M^2)/eps is, in vakint's signs
    // relative to int 1/P^2, dH/3 - dh dF/12 + dh M^2/2
    let expected = &d_h / Atom::num(3) - &dh * &d_f / Atom::num(12) + &dh * &m2 / Atom::num(2);
    assert_zero(
        "toy child pole",
        &(coefficient(&toy, -1) - expected * coefficient(&calibration, -1)),
    );
}

/// Open split ports come back untouched: spectator ports of `dh` and 4
/// (as under the defaults), and a hatted component of the loop momentum on an
/// open `dh` port, `int lhat^y l^b = PiHat(b, y) int l^2 / D`.
#[test]
fn open_split_ports_come_back_untouched() {
    let factor = format!(
        "{}*{}*{METRIC}({},{})*{}*{}",
        q(1, &port(DIM, 10)),
        q(1, &port(DIM, 11)),
        port(DH, 12),
        port(DH, 13),
        q(7, &port(DH, 14)),
        q(8, &port("4", 15))
    );
    let ports = [
        port(DIM, 10),
        port(DIM, 11),
        port(DH, 12),
        port(DH, 13),
        port(DH, 14),
        port("4", 15),
    ];
    let got = by_bmhv("open split ports", 3, &factor, &ports);
    let spectators = atom(&format!(
        "{METRIC}({},{})*{}*{}",
        port(DH, 12),
        port(DH, 13),
        q(7, &port(DH, 14)),
        q(8, &port("4", 15))
    ));
    let d_only = evaluate(
        &tadpole(
            "k^a k^b",
            3,
            &format!("{}*{}", q(1, &port(DIM, 10)), q(1, &port(DIM, 11))),
            &[port(DIM, 10), port(DIM, 11)],
        ),
        &VacuumOptions::default(),
    )
    .unwrap();
    assert_equal("open split ports", &got, &(spectators * &d_only.value));

    let factor = format!("{}*{}", hat_of(1, 1, &port(DH, 12)), q(1, &port(DIM, 10)));
    let got = by_bmhv("lhat^y l^b", 3, &factor, &[port(DH, 12), port(DIM, 10)]);
    let ll = format!("{DOT}({},{})", compact(1, DIM), compact(1, DIM));
    let embedding = atom(&format!(
        "{}({},{})",
        BMHV.hat.get_name(),
        port(DIM, 10),
        port(DH, 12)
    ));
    assert_equal(
        "lhat^y l^b",
        &got,
        &(embedding * conventional(&format!("{ll}/{DIM}"), 3)),
    );
}

/// The open word `gamma_mu gamma^mu` (full index) on `int 1/P^2` is
/// `(4 + dh) 1/eps` at the pole under BMHV and `D 1` conventionally.
#[test]
fn the_open_word_gamma_mu_gamma_mu() {
    let m = format!("{BIS}(4,{EDGE}(1,3))");
    let u = dummy(DIM, 1);
    let factor = format!(
        "{GAMMA}({},{m},{u})*{GAMMA}({m},{},{u})",
        spinor(20),
        spinor(21)
    );
    let ports = [spinor(20), spinor(21)];
    let unit = atom(&format!("{METRIC}({},{})", spinor(20), spinor(21)));
    let calibration = conventional("1", 2);

    let got = by_bmhv("gamma_mu gamma^mu", 2, &factor, &ports);
    let expected = (Atom::num(4) + dh()) * &unit * &calibration;
    assert_equal("gamma_mu gamma^mu (BMHV)", &got, &expected);

    let conventional_word = evaluate(&tadpole("gamma_mu gamma^mu", 2, &factor, &ports), &opaque())
        .unwrap()
        .value;
    assert_equal(
        "gamma_mu gamma^mu (conventional)",
        &conventional_word,
        &(&unit * by_vakint("4-2*ε", 2)),
    );
    assert_zero(
        "conventional pole 4/eps",
        &(coefficient(&conventional_word, -1)
            - Atom::num(4) * &unit * coefficient(&calibration, -1)),
    );
}

/// `(kbar^2 - khat^2 + M^2)/P^3` averages to `((4 - dh)/D l^2 + M^2)/P^3`,
/// pole `(1 + eta/2)/eps` (Euclidean); the closed bosonic trace
/// `g_D(a, a) int khat^2 / P^3` stays `D` (not `4 + dh`): `dh int l^2/P^3`,
/// pole `-2 eta/eps`.
#[test]
fn barred_minus_hatted_and_a_closed_bosonic_trace() {
    let ll = format!("{DOT}({},{})", compact(1, DIM), compact(1, DIM));
    let bar2 = format!(
        "{}*{}",
        bar_of(1, 1, &dummy("4", 201)),
        bar_of(1, 2, &dummy("4", 201))
    );
    let hat2 = hat_square(1, 3, 101);
    let calibration = conventional("1", 2);

    let got = by_bmhv(
        "kbar^2 - khat^2 + M^2",
        3,
        &format!("{bar2}-{hat2}+muvsq"),
        &[],
    );
    let expected =
        (Atom::num(4) - dh()) * conventional(&format!("{ll}/{DIM}"), 3) + conventional("muvsq", 3);
    assert_equal("kbar^2 - khat^2 + M^2", &got, &expected);
    assert_zero(
        "pole (1 + eta/2)/eps",
        &(coefficient(&got, -1)
            - (Atom::num(1) - dh() / Atom::num(4)) * coefficient(&calibration, -1)),
    );

    let trace = format!("{METRIC}({},{})", dummy(DIM, 5), dummy(DIM, 5));
    let got = by_bmhv("g(a,a) khat^2", 3, &format!("{trace}*{hat2}"), &[]);
    assert_equal("g(a,a) khat^2", &got, &(dh() * conventional(&ll, 3)));
    assert_zero(
        "pole -2 eta/eps",
        &(coefficient(&got, -1) - dh() * coefficient(&calibration, -1)),
    );
}

/// The two-loop sunrise (lines 1, 2, 3 massive with the one mass) with the
/// vertex numerator `factor`.
fn sunrise(label: &str, factor: &str) -> FactorizedNumerator {
    let mut v = tadpole(label, 1, factor, &[]);
    v.loop_edges = vec![Some(1), Some(2)];
    v.edges = vec![
        line(1, 0, 1, &[1, 0], 1),
        line(2, 0, 1, &[0, 1], 1),
        line(3, 1, 0, &[1, 1], 1),
    ];
    v.vertices.push(FactorizedVertex {
        id: 1,
        rule: "test".into(),
        factor: Atom::num(1),
    });
    v
}

/// Rank four on two loops, `v = k + 2 l` averaged jointly:
/// `(vhat^2)^2 -> dh (dh + 2) (v^2)^2 / (D (D + 2))` and
/// `vbar^2 vhat^2 -> 4 dh (v^2)^2 / (D (D + 2))`.
#[test]
fn rank_four_averages_on_two_loops() {
    // the component of v = Q(1) + 2 Q(2) in a subspace through `embedding`
    let component = |embedding: Symbol, a: usize, slot: &str| {
        format!(
            "{}({},{slot})*({}+2*{})",
            embedding.get_name(),
            dummy(DIM, a),
            q(1, &dummy(DIM, a)),
            q(2, &dummy(DIM, a))
        )
    };
    let hat_pair = |a: usize, y: usize| {
        format!(
            "{}*{}",
            component(BMHV.hat, a, &hat_dummy(y)),
            component(BMHV.hat, a + 1, &hat_dummy(y))
        )
    };
    let bar_pair = |a: usize, x: usize| {
        format!(
            "{}*{}",
            component(BMHV.bar, a, &dummy("4", x)),
            component(BMHV.bar, a + 1, &dummy("4", x))
        )
    };
    let v2 = format!(
        "({DOT}({a},{a})+4*{DOT}({a},{b})+4*{DOT}({b},{b}))",
        a = compact(1, DIM),
        b = compact(2, DIM)
    );
    let vakint = Vakint::new().unwrap();
    let value = |numerator: &str, options: &VacuumOptions| {
        evaluate_factorized_vacuum_with(
            &vakint,
            &settings(),
            &sunrise("v", numerator),
            &Atom::num(1),
            options,
        )
        .unwrap_or_else(|e| panic!("{numerator}: {e}"))
        .value
    };
    let average = value(
        &format!("{v2}^2/({DIM}*({DIM}+2))"),
        &VacuumOptions::default(),
    );
    let got = value(
        &format!("{}*{}", hat_pair(1, 101), hat_pair(3, 102)),
        &bmhv(),
    );
    assert_equal(
        "(vhat^2)^2",
        &got,
        &(dh() * (dh() + Atom::num(2)) * &average),
    );
    let got = value(
        &format!("{}*{}", bar_pair(5, 201), hat_pair(7, 103)),
        &bmhv(),
    );
    assert_equal("vbar^2 vhat^2", &got, &(Atom::num(4) * dh() * &average));
}

/// Two loops: the counterterm of a toy graph,
/// `int_k (k.p) gamma(k) / ((k^2)^2 (k+p)^2)`, `gamma(k) = int_l (lhat + khat)^2 / (l^2 (l+k)^2)`,
/// with every line of mass `M` (the parent's `T^(2)`) and the child's
/// counterterm carrying `M` (`Z = -K T^(2) gamma_M`, the pole of the hatted one-loop child):
/// `K Rbar = K [ int 2 (k.p)^2 qhat^2 / (P_l P_q P_k^4) + int 2 (k.p)^2 Z(k) / P_k^4 ]`
/// (vakint's signs, `q = l + k`). Over the square of the pole of `int 1/P^2`
/// it is the Euclidean `(eta/(72 eps^2) - 17 eta/(432 eps)) p^2 + (1/(36 eps^2) - 1/(108 eps)) phat^2`,
/// free of `log M` and `log mu`.
#[test]
fn the_counterterm_of_a_two_loop_toy_graph() {
    const P: usize = 21;
    let kp = format!("{DOT}({},{})", compact(3, DIM), compact(P, DIM));
    // the parent: l (edge 1) and k (edge 3) from vertex 0 to 1, q = l + k (edge 2) back
    let mut parent = tadpole(
        "toy graph",
        1,
        &format!("2*({kp})^2*{}", hat_square(2, 1, 101)),
        &[],
    );
    parent.loop_edges = vec![Some(1), Some(3)];
    parent.edges = vec![
        line(1, 0, 1, &[1, 0], 1),
        line(2, 1, 0, &[1, 1], 1),
        line(3, 0, 1, &[0, 1], 4),
    ];
    parent.vertices.push(FactorizedVertex {
        id: 1,
        rule: "test".into(),
        factor: Atom::num(1),
    });
    let vakint = Vakint::new().unwrap();
    let graph =
        evaluate_factorized_vacuum_with(&vakint, &settings(), &parent, &Atom::num(1), &bmhv())
            .unwrap()
            .value;

    // the subtraction on the reduced graph (the k line alone, edge 1 here):
    // Z(k) = -(kappa / eps) (khat^2/3 - dh k^2/12 + dh M^2/2), kappa the pole of int 1/P^2
    let kappa = coefficient(&conventional("1", 2), -1);
    let kp = format!("{DOT}({},{})", compact(1, DIM), compact(P, DIM));
    let kk = format!("{DOT}({},{})", compact(1, DIM), compact(1, DIM));
    let reduced = |insertion: &str| {
        by_bmhv(
            "toy graph reduced",
            4,
            &format!("2*({kp})^2*{insertion}"),
            &[],
        )
    };
    let eps = Atom::var(epsilon());
    let subtraction = -(&kappa / &eps)
        * (reduced(&hat_square(1, 1, 101)) / Atom::num(3) - dh() * reduced(&kk) / Atom::num(12)
            + dh() * reduced("muvsq") / Atom::num(2));

    let total = graph + subtraction;
    let (pp, pph) = (
        atom(&format!("{DOT}({},{})", compact(P, DIM), compact(P, DIM))),
        atom(&format!("{DOT}({},{})", compact(P, DH), compact(P, DH))),
    );
    // Euclidean p^2 = -pp, phat^2 = -pph, eta = -dh/2
    let kappa2 = &kappa * &kappa;
    let expected = [
        (-2, &dh() * &pp / Atom::num(144) - &pph / Atom::num(36)),
        (
            -1,
            Atom::num(-17) * dh() * &pp / Atom::num(864) + &pph / Atom::num(108),
        ),
    ];
    for (order, value) in expected {
        let got = coefficient(&total, order);
        assert!(
            !got.to_canonical_string().contains("log"),
            "eps^{order}: {got}"
        );
        assert_zero(&format!("toy graph eps^{order}"), &(got - &kappa2 * value));
    }
}

/// Three loops: the basketball with a hatted line,
/// `int khat_1^2 / (P_1^2 P_2 P_3 P_4)`, equals `dh/D int k_1^2 / (P_1^2 P_2 P_3 P_4)`.
#[test]
fn a_hatted_three_loop_basketball() {
    let basketball = |factor: &str| {
        let mut v = tadpole("basketball", 1, factor, &[]);
        v.loop_edges = vec![Some(1), Some(2), Some(3)];
        v.edges = vec![
            line(1, 0, 1, &[1, 0, 0], 2),
            line(2, 0, 1, &[0, 1, 0], 1),
            line(3, 0, 1, &[0, 0, 1], 1),
            line(4, 1, 0, &[1, 1, 1], 1),
        ];
        v.vertices.push(FactorizedVertex {
            id: 1,
            rule: "test".into(),
            factor: Atom::num(1),
        });
        v
    };
    let vakint = Vakint::new().unwrap();
    let value = |factor: &str, options: &VacuumOptions| {
        evaluate_factorized_vacuum_with(
            &vakint,
            &settings(),
            &basketball(factor),
            &Atom::num(1),
            options,
        )
        .unwrap_or_else(|e| panic!("{factor}: {e}"))
        .value
    };
    let k2 = format!("{DOT}({},{})", compact(1, DIM), compact(1, DIM));
    let got = value(&hat_square(1, 1, 101), &bmhv());
    let expected = dh() * value(&format!("{k2}/{DIM}"), &VacuumOptions::default());
    assert_equal("basketball khat_1^2", &got, &expected);
}
