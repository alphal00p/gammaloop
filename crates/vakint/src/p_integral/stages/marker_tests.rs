//! Analytic line powers in factorised closure records (lane-stages/ep):
//! `gammalooprs::ep(Q(e, mink(D)), m)` markers in vertex factors and insertion
//! factors, lowered on RustRed's ε-shifted families (the marked line at
//! `n + mε`, no bubbles). Every value is compared with the older, independent
//! route — the same patterns with vakint's `ep(q, m)` evaluated by the
//! ordinary path's raised cut, which lifts each marker into G-scheme bubbles
//! and reduces inline ([`crate::p_integral::factorized::raised_cut_reference`])
//! — and the immediate entry with the staged chain. Every test runs under an
//! explicit time limit (the owner's rule after the `qqQ` idx 8729 hang).

use std::sync::LazyLock;
use std::time::Duration;

use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::function;

use super::tests::assert_eq_exact;
use super::*;
use crate::p_integral::factorized::{
    closure_settings, evaluate_factorized_closure, raised_cut_reference, FactorizedKind,
};
use crate::p_integral::FactorizedNumerator;
use crate::{EvaluationOrder, RustRedEvaluationOptions};

static VAKINT: LazyLock<Vakint> = LazyLock::new(|| Vakint::new().unwrap());

/// Run `f` and fail the test if it takes longer than `seconds`.
fn within<T: Send + 'static>(
    seconds: u64,
    what: &str,
    f: impl FnOnce() -> T + Send + 'static,
) -> T {
    let (sender, receiver) = std::sync::mpsc::channel();
    std::thread::Builder::new()
        .stack_size(64 << 20)
        .spawn(move || {
            let _ = sender.send(std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)));
        })
        .unwrap();
    match receiver.recv_timeout(Duration::from_secs(seconds)) {
        Ok(Ok(value)) => value,
        Ok(Err(panic)) => std::panic::resume_unwind(panic),
        Err(_) => panic!("{what}: exceeded the time limit of {seconds} s"),
    }
}

fn settings(mode: RustRedMasterMode) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions { master_mode: mode },
        )]),
        form_exe_path: "/nonexistent/helper-vh/form".into(),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: 3,
        use_dot_product_notation: true,
        n_cores: 1,
        epsilon_symbol: "gammalooprs::ε".into(),
        mu_r_sq_symbol: "gammalooprs::μᵣ²".into(),
        ..Default::default()
    }
}

const ROOT_2: &str = include_str!("fixtures/factorized/q-L2-root2-q_L2_2-id1.record.txt");
const ROOT_Q2: &str = include_str!("fixtures/factorized/Q-L2-root2-Q_L2_16-id1.record.txt");
const CHILD_3: &str = include_str!("fixtures/factorized/q-L3-child2-q_L3_07-id1.record.txt");
const ROOT_3_INSERTION: &str =
    include_str!("fixtures/factorized/q-L3-root2-q_L3_08-id2.record.txt");

fn record(text: &str) -> FactorizedNumerator {
    FactorizedNumerator::from_text(text).unwrap_or_else(|error| panic!("{error}"))
}

/// The record's momentum and index-free slot symbols (from one of its `Q`).
fn marker(value: &FactorizedNumerator, edge: usize, m: i64) -> Atom {
    let mut q = None;
    let mut mink = None;
    let mut visit = |atom: &Atom| {
        atom.visitor(&mut |part| {
            if let AtomView::Fun(f) = part {
                if f.get_symbol().get_name() == crate::p_integral::factorized::names::MOMENTUM {
                    q = Some(f.get_symbol());
                }
                if f.get_symbol().get_name() == crate::p_integral::factorized::names::MINK {
                    mink = Some(f.get_symbol());
                }
            }
            true
        });
    };
    for vertex in &value.vertices {
        visit(&vertex.factor);
    }
    for edge in &value.edges {
        visit(&edge.factor);
    }
    let (q, mink) = (q.expect("a momentum"), mink.expect("a slot"));
    let head = settings_symbol(crate::p_integral::factorized::names::LINE_MARKER);
    function!(
        head,
        function!(
            q,
            Atom::num(edge as i64),
            function!(mink, Atom::var(value.dimension))
        ),
        Atom::num(m)
    )
}

/// The internal massless edges of a record whose momentum carries no
/// external momentum (where a tagged vertex may sit).
fn markable(value: &FactorizedNumerator) -> Vec<usize> {
    let loops = value.loops();
    value
        .edges
        .iter()
        .filter(|e| {
            !e.is_external()
                && e.mass_squared.is_zero()
                && e.momentum[loops..].iter().all(|c| *c == 0)
        })
        .map(|e| e.id)
        .collect()
}

/// `value` with the vertex factor of its first vertex multiplied by `factor`.
fn marked(mut value: FactorizedNumerator, factor: &Atom) -> FactorizedNumerator {
    value.vertices[0].factor = &value.vertices[0].factor * factor;
    value
}

/// The immediate value (vakint notation) and the staged one (capture → d →
/// e), and the raised-cut reference: all three equal (truncated where the
/// entry truncates).
fn check(what: &str, value: FactorizedNumerator, mode: RustRedMasterMode) {
    let what = what.to_owned();
    within(300, &what.clone(), move || {
        let settings = settings(mode);
        let immediate = evaluate_factorized_closure(
            &VAKINT,
            &settings,
            std::slice::from_ref(&value),
            &[value.prefactor.total()],
        )
        .unwrap_or_else(|error| panic!("{what}: immediate: {error}"));
        // The raised cut's Retain value keeps other Γ-tag products (PGamma) of
        // the same value (a two-loop lifted reduction against the one-loop
        // ε-family): compared exactly in Symbolic mode only.
        if mode != RustRedMasterMode::Retain {
            let reference = raised_cut_reference(&VAKINT, &settings, &value)
                .unwrap_or_else(|error| panic!("{what}: reference: {error}"));
            assert!(!reference.is_zero(), "{what}: the reference is zero");
            assert_eq_exact(
                &format!("{what}: immediate = raised cut"),
                &reference,
                &immediate.records[0].vakint_value,
            );
        }
        let prefactors = [value.prefactor.total()];
        let (capture, stats) = lower(
            &VAKINT,
            &settings,
            StageInput::FactorizedClosure {
                records: std::slice::from_ref(&value),
                prefactors: &prefactors,
            },
            &LowerOptions {
                inputs: InputValidity::AllExact,
                ..LowerOptions::default()
            },
        )
        .unwrap_or_else(|error| panic!("{what}: staged: {error}"));
        assert!(
            stats.factorized[0].lifted_patterns > 0,
            "{what}: no marked pattern"
        );
        // the capture through its file (rows in ε-shifted presentations)
        let mut lowered_bytes = Vec::new();
        capture.write(&mut lowered_bytes).unwrap();
        let back = LoweredCapture::read(&VAKINT, &mut lowered_bytes.as_slice())
            .unwrap_or_else(|error| panic!("{what}: lowered file: {error}"));
        assert_eq!(
            back.fingerprint(),
            capture.fingerprint(),
            "{what}: lowered file"
        );
        let capture = back;
        let bound = capture.exact_through_bound().unwrap();
        let (reduced, _) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
        let mut bytes = Vec::new();
        reduced.write(&mut bytes).unwrap();
        let reduced = ReducedCapture::read(&VAKINT, &mut bytes.as_slice()).unwrap();
        let (series, _) =
            finalize(&VAKINT, &settings, &reduced, &FinalizeOptions::new(bound)).unwrap();
        let FactorizedKind::Closure(spec) = &value.kind else {
            unreachable!()
        };
        let (_, pole_order, returned) = closure_settings(&settings, &value, spec).unwrap();
        let staged = if pole_order > 0 && mode != RustRedMasterMode::Retain {
            series
                .truncated(returned - value.loops() as i64 - 1)
                .to_atom()
        } else {
            series.to_atom()
        };
        assert_eq_exact(
            &format!("{what}: staged = immediate"),
            &immediate.records[0].value.expand(),
            &staged,
        );
        eprintln!(
            "MARKER {what}: EQ (raised cut, immediate, staged); {} marked patterns, lift+lower {:.3} s",
            stats.factorized[0].lifted_patterns, stats.factorized[0].lift_seconds
        );
    });
}

#[test]
fn one_marked_line() {
    for (name, text) in [
        ("q L2 root", ROOT_2),
        ("Q L2 root", ROOT_Q2),
        ("q L3 child", CHILD_3),
    ] {
        let value = record(text);
        let edges = markable(&value);
        assert!(!edges.is_empty(), "{name}: no markable edge");
        for &edge in edges.iter().take(2) {
            for m in 1..=2 {
                let factor = marker(&value, edge, m);
                check(
                    &format!("{name} edge {edge} m={m}"),
                    marked(value.clone(), &factor),
                    RustRedMasterMode::Symbolic,
                );
            }
        }
    }
}

#[test]
fn a_sum_of_marker_powers_and_retain() {
    // T × Σ_m c_m ep(q, m), as a tagged vertex carries it
    let value = record(ROOT_2);
    let edge = markable(&value)[0];
    let factor = Atom::num(3) + parse_eps("1/3") * marker(&value, edge, 1)
        - Atom::num(2) * marker(&value, edge, 2);
    check(
        "q L2 root, 3 + ε/3 ep1 − 2 ep2",
        marked(value.clone(), &factor),
        RustRedMasterMode::Symbolic,
    );
    check(
        "q L2 root, ep1 (Retain)",
        marked(value, &factor),
        RustRedMasterMode::Retain,
    );
}

fn parse_eps(coefficient: &str) -> Atom {
    super::tests::parse(&format!("({coefficient})*gammalooprs::ε"))
}

#[test]
fn the_same_line_twice_and_two_lines() {
    let value = record(CHILD_3);
    let edges = markable(&value);
    // the same line twice, in two factors: ε units add
    let mut twice = value.clone();
    twice.vertices[0].factor = &twice.vertices[0].factor * marker(&value, edges[0], 1);
    twice.vertices[1].factor = &twice.vertices[1].factor * marker(&value, edges[0], 1);
    check(
        "q L3 child, one line twice",
        twice,
        RustRedMasterMode::Symbolic,
    );
    if edges.len() >= 2 {
        let factor = marker(&value, edges[0], 1) * marker(&value, edges[1], 1);
        check(
            "q L3 child, two lines",
            marked(value, &factor),
            RustRedMasterMode::Symbolic,
        );
    }
}

#[test]
fn a_marker_inside_a_child_insertion() {
    let mut value = record(ROOT_3_INSERTION);
    assert!(!value.insertions.is_empty());
    let edge = markable(&value)[0];
    let factor = marker(&value, edge, 1);
    value.insertions[0].factor = &value.insertions[0].factor * &factor;
    check(
        "q L3 root, marker in a ct: insertion",
        value,
        RustRedMasterMode::Symbolic,
    );
}

#[test]
fn markers_off_a_routed_propagator_are_refused() {
    within(120, "refusals", || {
        let value = record(ROOT_2);
        let settings = settings(RustRedMasterMode::Symbolic);
        let external = value.edges.iter().find(|e| e.is_external()).unwrap().id;
        // (a line carrying the external momentum is accepted under the Taylor
        // step: moving_markers_follow_the_taylor_step; a p-free closing line:
        // a_marker_on_the_closing_line)
        let cases = vec![
            ("an external leg", marker(&value, external, 1)),
            ("no edge", marker(&value, 999, 1)),
            ("m = 0", marker(&value, markable(&value)[0], 0)),
        ];
        for (what, factor) in cases {
            let result = evaluate_factorized_closure(
                &VAKINT,
                &settings,
                &[marked(value.clone(), &factor)],
                &[value.prefactor.total()],
            );
            assert!(result.is_err(), "{what}: accepted");
            eprintln!("MARKER refusal {what}: {}", result.err().unwrap());
        }
        // the closing line carrying the external momentum (Q L2 root2: edge 2
        // = k1 + p)
        let carrying = record(ROOT_Q2);
        let closing = closing_edge(&carrying);
        assert!(carrying.edge(closing).unwrap().momentum[carrying.loops()..]
            .iter()
            .any(|c| *c != 0));
        let result = evaluate_factorized_closure(
            &VAKINT,
            &settings,
            &[marked(carrying.clone(), &marker(&carrying, closing, 1))],
            &[carrying.prefactor.total()],
        );
        let error = result
            .err()
            .expect("a closing line carrying p: accepted")
            .to_string();
        assert!(error.contains("closing line"), "{error}");
        eprintln!("MARKER refusal the closing line carrying p: {error}");
    });
}

fn closing_edge(value: &FactorizedNumerator) -> usize {
    let FactorizedKind::Closure(spec) = &value.kind else {
        unreachable!()
    };
    spec.edge
}

/// A marker on the CLOSING line (where a tagged vertex's marker lands when
/// its series edges are merged into the closing line, lane-onegraph's
/// request): the closing momentum is the head after the cut, so the marker is
/// the radial weight `ep(head, m)` whether the cut graph has loops (two-loop
/// records: the context's radial shift) or not (one-loop records: the
/// loop-free rule). Compared with the raised cut (vakint's `ep` on the head,
/// its radial shift), immediate and staged; also with a cut-line marker in the
/// same monomial.
#[test]
fn a_marker_on_the_closing_line() {
    // q L3 root2 routes p through its closing line (edge 2 = k1 + p): shifted
    // k1 → k1 − p, the closing line is p-free
    let root3 = rerouted_basis(
        ROOT_3_INSERTION,
        &[(1, 2), (2, 5)],
        &[(2, "1,0,0"), (3, "-1,0,1"), (4, "1,0,-1"), (8, "1,1,-1")],
    );
    for (name, text) in [
        ("q L2 root2 (cut graph with a loop)", ROOT_2.to_owned()),
        ("q L3 child2 (cut graph with a loop)", CHILD_3.to_owned()),
        (
            "q L3 root2 rerouted (cut graph with a loop, insertion)",
            root3,
        ),
        (
            "Q L2 root (one loop, loop-free cut)",
            include_str!("fixtures/factorized/Q-L2-root-Q_L2_17-id2.record.txt").to_owned(),
        ),
    ] {
        let value = record(&text);
        let closing = closing_edge(&value);
        assert!(
            value.edge(closing).unwrap().momentum[value.loops()..]
                .iter()
                .all(|c| *c == 0),
            "{name}"
        );
        let free = (0..value.vertices.len())
            .find(|&i| {
                value
                    .insertions
                    .iter()
                    .all(|ins| ins.vertex != value.vertices[i].id)
            })
            .unwrap();
        let at = |factor: &Atom| {
            let mut v = value.clone();
            v.vertices[free].factor = &v.vertices[free].factor * factor;
            v
        };
        for m in 1..=2 {
            check(
                &format!("{name}: closing m={m}"),
                at(&marker(&value, closing, m)),
                RustRedMasterMode::Symbolic,
            );
        }
        if value.loops() >= 2 {
            let line = markable(&value)[0];
            check(
                &format!("{name}: closing m=1 and line {line} m=1"),
                at(&(marker(&value, closing, 1) * marker(&value, line, 1))),
                RustRedMasterMode::Symbolic,
            );
        }
    }
}

/// One-loop records: after the cut nothing is left to integrate and the marked
/// line's momentum is fixed to the closing momentum (the `ccQ` L2 entry 0
/// failure of the one-graph emitter). The dumped records route the loop
/// momentum through the closing line; the emitter routes the tagged line
/// loop-only (a marked line carries no external momentum), so each record is
/// rerouted first: `(loop edge, [(edge, momentum vector)])`. Compared with the
/// old route's form of the same value — the literal power `(−p²/μ²)^(−mε)`
/// through the ordinary path.
const LOOP_FREE: [(&str, &str, usize, &[(usize, &str)]); 4] = [
    (
        "q L2 root (one loop, one insertion)",
        include_str!("fixtures/factorized/q-L2-root-q_L2_5-id2.record.txt"),
        5,
        &[(5, "1,0"), (3, "-1,1")],
    ),
    (
        "Q L2 root (one loop, one insertion)",
        include_str!("fixtures/factorized/Q-L2-root-Q_L2_17-id2.record.txt"),
        3,
        &[(3, "1,0"), (2, "1,-1")],
    ),
    (
        "q L2 child (one loop, open slots)",
        include_str!("fixtures/factorized/q-L2-child-q_L2_2-id1.record.txt"),
        3,
        &[(3, "1,0,0"), (2, "1,1,0")],
    ),
    (
        "Q L2 ir-hard (one loop)",
        include_str!("fixtures/factorized/Q-L2-ir-hard-Q_L2_17-id3.record.txt"),
        3,
        &[(3, "1,0,0,0"), (2, "1,-1,0,0"), (6, "1,-1,-1,0")],
    ),
];

/// `text` with its loop basis on `loop_edge` and the edges' momentum vectors
/// replaced.
fn rerouted(text: &str, loop_edge: usize, momenta: &[(usize, &str)]) -> String {
    rerouted_basis(text, &[(1, loop_edge)], momenta)
}

/// `text` with the loop basis edges `(loop number, edge)` and the edges'
/// momentum vectors replaced.
fn rerouted_basis(text: &str, basis: &[(usize, usize)], momenta: &[(usize, &str)]) -> String {
    text.lines()
        .map(|line| {
            let fields = line.split('\t').collect::<Vec<_>>();
            if fields.first() == Some(&"loop") && fields.len() >= 3 {
                if let Some((_, edge)) = basis.iter().find(|(l, _)| fields[1] == l.to_string()) {
                    return format!("loop\t{}\tedge={edge}", fields[1]);
                }
            }
            if fields.first() == Some(&"edge") && fields.len() >= 2 {
                if let Some((_, momentum)) =
                    momenta.iter().find(|(e, _)| fields[1] == e.to_string())
                {
                    return fields
                        .iter()
                        .map(|f| {
                            if f.starts_with("momentum=") {
                                format!("momentum={momentum}")
                            } else {
                                f.to_string()
                            }
                        })
                        .collect::<Vec<_>>()
                        .join("\t");
                }
            }
            line.to_owned()
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n"
}

#[test]
fn marked_lines_of_loop_free_cut_graphs() {
    for (name, text, loop_edge, momenta) in LOOP_FREE {
        let value = record(&rerouted(text, loop_edge, momenta));
        assert_eq!(value.loops(), 1, "{name}");
        let edge = loop_edge;
        assert!(
            markable(&value).contains(&edge),
            "{name}: edge {edge} not markable"
        );
        // the rerouted record without markers equals the dumped one
        let settings = settings(RustRedMasterMode::Symbolic);
        let original = record(text);
        let plain = |v: &FactorizedNumerator| {
            evaluate_factorized_closure(
                &VAKINT,
                &settings,
                std::slice::from_ref(v),
                &[v.prefactor.total()],
            )
            .unwrap()
            .records[0]
                .vakint_value
                .clone()
        };
        assert_eq_exact(
            &format!("{name}: rerouting"),
            &plain(&original),
            &plain(&value),
        );
        // vertices without an insertion (an inserted vertex's factor is 1)
        let free = (0..value.vertices.len())
            .filter(|&i| {
                value
                    .insertions
                    .iter()
                    .all(|ins| ins.vertex != value.vertices[i].id)
            })
            .collect::<Vec<_>>();
        assert!(!free.is_empty(), "{name}: no free vertex");
        let at = |mut v: FactorizedNumerator, i: usize, factor: &Atom| {
            v.vertices[i].factor = &v.vertices[i].factor * factor;
            v
        };
        for m in 1..=3 {
            let factor = marker(&value, edge, m);
            check(
                &format!("{name} m={m}"),
                at(value.clone(), free[0], &factor),
                RustRedMasterMode::Symbolic,
            );
        }
        // two markers on the same line (two vertex factors where there are two, else one; units add)
        let twice = at(
            at(value.clone(), free[0], &marker(&value, edge, 1)),
            free[free.len() - 1],
            &marker(&value, edge, 2),
        );
        check(
            &format!("{name} same line 1 + 2"),
            twice,
            RustRedMasterMode::Symbolic,
        );
        // a sum of powers, as a tagged vertex carries it
        let sum =
            Atom::num(2) + parse_eps("1/5") * marker(&value, edge, 1) - marker(&value, edge, 3);
        check(
            &format!("{name} 2 + ε/5 ep1 − ep3"),
            at(value.clone(), free[0], &sum),
            RustRedMasterMode::Symbolic,
        );
        // inside a ct: insertion
        if !value.insertions.is_empty() {
            let mut inserted = value.clone();
            inserted.insertions[0].factor =
                &inserted.insertions[0].factor * marker(&value, edge, 2);
            check(
                &format!("{name} marker in a ct: insertion"),
                inserted,
                RustRedMasterMode::Symbolic,
            );
        }
    }
}

/// A marked line whose routed momentum carries the external momentum (two
/// holes covering both lines of a one-loop skeleton, lane-onegraph's L3
/// request): the Taylor step expands the marker with the line,
/// `ep(q+λp, m) (q+λp)^(−2n) = ep(q, m) Σ (−1)^j (n+mε)_j/(a! b!) (2λ q·p)^a
/// (λ²p²)^b / (q²)^(n+j)`. Each case is a record and the SAME record with the
/// loop momentum shifted (`k → k ± p`), so that the marked line carries `p` in
/// one routing and not in the other: the Taylor-expanded integral does not
/// depend on the routing, and the p-free routing is the established route
/// (compared with the raised cut in the tests above). The moving routing is
/// checked as every marker is (raised cut on the prepared patterns, immediate,
/// staged) and equal to the p-free one.
#[test]
fn moving_markers_follow_the_taylor_step() {
    // (name, text, rerouted basis, rerouted momenta, marked edges); the
    // first routing of each pair is the dump's
    let cases: [(&str, &str, &[(usize, usize)], &[(usize, &str)], &[usize]); 4] = [
        (
            "q L2 root, one loop (dump: edge 5 = −k+p)",
            include_str!("fixtures/factorized/q-L2-root-q_L2_5-id2.record.txt"),
            &[(1, 5)],
            &[(5, "1,0"), (3, "-1,1")],
            &[5],
        ),
        (
            "q L3 root, one loop, two massless lines",
            include_str!("fixtures/factorized/q-L3-root-q_L3_03-id4.record.txt"),
            &[(1, 2)],
            &[(2, "1,0"), (5, "1,-1"), (9, "1,-1")],
            &[5, 9],
        ),
        (
            "q L3 root2, two loops",
            ROOT_3_INSERTION,
            &[(1, 2), (2, 5)],
            &[(2, "1,0,0"), (3, "-1,0,1"), (4, "1,0,-1"), (8, "1,1,-1")],
            &[4, 8],
        ),
        (
            "Q L2 root2, two loops",
            ROOT_Q2,
            &[(1, 2), (2, 5)],
            &[(2, "1,0,0"), (3, "1,0,-1"), (4, "1,0,-1"), (6, "-1,1,1")],
            &[3, 6],
        ),
    ];
    let settings = settings(RustRedMasterMode::Symbolic);
    let value_of = |v: &FactorizedNumerator| {
        evaluate_factorized_closure(
            &VAKINT,
            &settings,
            std::slice::from_ref(v),
            &[v.prefactor.total()],
        )
        .unwrap_or_else(|error| panic!("{}: {error}", v.label))
        .records[0]
            .vakint_value
            .clone()
    };
    for (name, text, basis, momenta, edges) in cases {
        let dump = record(text);
        let other = record(&rerouted_basis(text, basis, momenta));
        let loops = dump.loops();
        let carries = |v: &FactorizedNumerator, e: usize| {
            v.edge(e).unwrap().momentum[loops..].iter().any(|c| *c != 0)
        };
        within(300, name, {
            let (dump, other) = (dump.clone(), other.clone());
            let value_of = move |v: &FactorizedNumerator| {
                let settings = super::marker_tests::settings(RustRedMasterMode::Symbolic);
                evaluate_factorized_closure(
                    &VAKINT,
                    &settings,
                    std::slice::from_ref(v),
                    &[v.prefactor.total()],
                )
                .unwrap()
                .records[0]
                    .vakint_value
                    .clone()
            };
            move || assert_eq_exact("rerouting (no marker)", &value_of(&dump), &value_of(&other))
        });
        for &edge in edges {
            assert_ne!(
                carries(&dump, edge),
                carries(&other, edge),
                "{name}: edge {edge} moves in neither or both"
            );
            let (moving, fixed) = if carries(&dump, edge) {
                (&dump, &other)
            } else {
                (&other, &dump)
            };
            let free = (0..moving.vertices.len())
                .find(|&i| {
                    moving
                        .insertions
                        .iter()
                        .all(|ins| ins.vertex != moving.vertices[i].id)
                })
                .unwrap();
            let at = |v: &FactorizedNumerator, factor: &Atom| {
                let mut v = v.clone();
                v.vertices[free].factor = &v.vertices[free].factor * factor;
                v
            };
            let mut factors = vec![
                ("m=1".to_owned(), marker(moving, edge, 1)),
                ("m=2".to_owned(), marker(moving, edge, 2)),
                // (ep3 on a two-loop record: L + Σm above some shapes of the
                // ε-family library, refused with a named key in both routings)
                (
                    format!("2 + ε/5 ep1 − ep{}", if loops == 1 { 3 } else { 2 }),
                    Atom::num(2) + parse_eps("1/5") * marker(moving, edge, 1)
                        - marker(moving, edge, if loops == 1 { 3 } else { 2 }),
                ),
            ];
            if loops == 1 {
                factors.push(("m=3".to_owned(), marker(moving, edge, 3)));
            }
            for (what, factor) in factors {
                let label = format!("{name}: edge {edge} {what}");
                let moved = at(moving, &factor);
                let established = at(fixed, &factor);
                within(300, &label.clone(), move || {
                    let settings = super::marker_tests::settings(RustRedMasterMode::Symbolic);
                    let value_of = |v: &FactorizedNumerator| {
                        evaluate_factorized_closure(
                            &VAKINT,
                            &settings,
                            std::slice::from_ref(v),
                            &[v.prefactor.total()],
                        )
                        .unwrap_or_else(|error| panic!("{label}: {error}"))
                        .records[0]
                            .vakint_value
                            .clone()
                    };
                    assert_eq_exact(
                        &format!("{label}: moving = p-free routing"),
                        &value_of(&established),
                        &value_of(&moved),
                    );
                });
                check(
                    &format!("{name}: edge {edge} {what} (moving)"),
                    at(moving, &factor),
                    RustRedMasterMode::Symbolic,
                );
            }
            // a moving marker inside a ct: insertion
            if !moving.insertions.is_empty() {
                let put = |v: &FactorizedNumerator| {
                    let mut v = v.clone();
                    v.insertions[0].factor = &v.insertions[0].factor * marker(moving, edge, 2);
                    v
                };
                assert_eq_exact(
                    &format!("{name}: edge {edge} insertion: moving = p-free routing"),
                    &value_of(&put(fixed)),
                    &value_of(&put(moving)),
                );
                check(
                    &format!("{name}: edge {edge} marker in a ct: insertion (moving)"),
                    put(moving),
                    RustRedMasterMode::Symbolic,
                );
            }
        }
    }
}

/// The owner's stronger reading: the marker's derivative set to zero even
/// when the marked line carries the external momentum. Each moving case of
/// [`moving_markers_follow_the_taylor_step`] (one-loop records: both lines of
/// a one-loop skeleton; two-loop records) evaluated with the marker held
/// constant, against the routing-independent value (the same record rerouted
/// so the marked line is p-free). Prints whether they differ and by what.
#[test]
fn a_moving_marker_with_its_derivative_forced_to_zero() {
    let cases: [(&str, &str, &[(usize, usize)], &[(usize, &str)], usize); 3] = [
        (
            "q L2 root, one loop (edge 5 = -k+p)",
            include_str!("fixtures/factorized/q-L2-root-q_L2_5-id2.record.txt"),
            &[(1, 5)],
            &[(5, "1,0"), (3, "-1,1")],
            5,
        ),
        (
            "q L3 root, one loop (edge 5 = k-p)",
            include_str!("fixtures/factorized/q-L3-root-q_L3_03-id4.record.txt"),
            &[(1, 2)],
            &[(2, "1,0"), (5, "1,-1"), (9, "1,-1")],
            5,
        ),
        (
            "q L3 root2, two loops (edge 8 = k1+k2-p)",
            ROOT_3_INSERTION,
            &[(1, 2), (2, 5)],
            &[(2, "1,0,0"), (3, "-1,0,1"), (4, "1,0,-1"), (8, "1,1,-1")],
            8,
        ),
    ];
    for (name, text, basis, momenta, edge) in cases {
        let dump = record(text);
        let other = record(&rerouted_basis(text, basis, momenta));
        let loops = dump.loops();
        let carries = |v: &FactorizedNumerator| {
            v.edge(edge).unwrap().momentum[loops..]
                .iter()
                .any(|c| *c != 0)
        };
        let (moving, fixed) = if carries(&dump) {
            (dump, other)
        } else {
            (other, dump)
        };
        let free = (0..moving.vertices.len())
            .find(|&i| {
                moving
                    .insertions
                    .iter()
                    .all(|ins| ins.vertex != moving.vertices[i].id)
            })
            .unwrap();
        for m in 1..=2 {
            let factor = marker(&moving, edge, m);
            let at = |v: &FactorizedNumerator| {
                let mut v = v.clone();
                v.vertices[free].factor = &v.vertices[free].factor * &factor;
                v
            };
            let (moved, established) = (at(&moving), at(&fixed));
            let label = format!("{name} m={m}");
            within(300, &label.clone(), move || {
                let settings = super::marker_tests::settings(RustRedMasterMode::Symbolic);
                let value_of = |v: &FactorizedNumerator| {
                    evaluate_factorized_closure(
                        &VAKINT,
                        &settings,
                        std::slice::from_ref(v),
                        &[v.prefactor.total()],
                    )
                    .unwrap()
                    .records[0]
                        .vakint_value
                        .expand()
                };
                let truth = value_of(&established);
                let rule = value_of(&moved);
                crate::p_integral::factorized::FORCE_ZERO_DERIVATIVE.with(|f| f.set(true));
                let zero = value_of(&moved);
                crate::p_integral::factorized::FORCE_ZERO_DERIVATIVE.with(|f| f.set(false));
                assert_eq_exact(
                    &format!("{label}: derivative rule = p-free routing"),
                    &truth,
                    &rule,
                );
                let difference = (&truth - &zero).expand();
                eprintln!(
                    "FORCED_ZERO {label}: forced-zero {} the routing-independent value; difference = {}",
                    if difference.is_zero() { "EQUALS" } else { "DIFFERS FROM" },
                    difference
                );
                assert!(
                    !difference.is_zero(),
                    "{label}: forced zero equals the value"
                );
            });
        }
    }
}

/// `q_e · q_e` in the record's notation (a contracted slot pair on a fresh
/// half-edge label), built from a `Q(x, mink(D, hedge(h, 1)))` of the record.
fn line_square(value: &FactorizedNumerator, edge: usize, label: i64) -> Atom {
    let mut found = None;
    for factor in value.vertices.iter().map(|v| &v.factor).chain(value.edges.iter().map(|e| &e.factor)) {
        factor.visitor(&mut |part| {
            if found.is_none()
                && let AtomView::Fun(f) = part
                && f.get_symbol().get_name() == crate::p_integral::factorized::names::MOMENTUM
                && f.get_nargs() == 2
                && let Some(AtomView::Fun(slot)) = f.iter().nth(1)
                && slot.get_nargs() == 2
                && let Some(AtomView::Fun(index)) = slot.iter().nth(1)
                && index.get_nargs() == 2
            {
                found = Some((
                    f.get_symbol(),
                    slot.get_symbol(),
                    slot.iter().next().unwrap().to_owned(),
                    index.get_symbol(),
                ));
            }
            found.is_none()
        });
    }
    let (q, mink, dimension, hedge) = found.expect("an indexed momentum");
    let one = function!(q, Atom::num(edge as i64), function!(mink, dimension, function!(hedge, Atom::num(label), Atom::num(1))));
    &one * &one
}

/// A marked line pinched by the numerator (integer part n − 1 = 0 of the
/// line, the record power n = 1 times `q_e²`) and carrying the external
/// momentum: the line enters the Taylor series at `n + mε` and the routed
/// numerator `q_e²` is expanded in λ with the other factors, so the product is
/// the series of `(q²)^(−mε)` alone. (A record cannot state power 0 on an
/// internal line: n ≤ 0 arises only as such a pinch.) The one-loop record
/// with three lines, against the same record rerouted so edge 5 is p-free,
/// and with the derivative forced to zero.
#[test]
fn a_moving_marker_on_a_pinched_line() {
    let text = include_str!("fixtures/factorized/q-L3-root-q_L3_03-id4.record.txt");
    let fixed = record(text);
    let moving = record(&rerouted_basis(text, &[(1, 2)], &[(2, "1,0"), (5, "1,-1"), (9, "1,-1")]));
    for (what, squares) in [("q5^2", 1), ("q5^4", 2)] {
        for m in 1..=2 {
            let mut factor = marker(&moving, 5, m);
            for i in 0..squares {
                factor = &factor * line_square(&moving, 5, 990 + i);
            }
            let free = (0..fixed.vertices.len())
                .find(|&i| fixed.insertions.iter().all(|ins| ins.vertex != fixed.vertices[i].id))
                .unwrap();
            let at = |v: &FactorizedNumerator| {
                let mut v = v.clone();
                v.vertices[free].factor = &v.vertices[free].factor * &factor;
                v
            };
            let (a, b) = (at(&fixed), at(&moving));
            let label = format!("pinched {what} m={m}");
            within(300, &label.clone(), move || {
                let settings = super::marker_tests::settings(RustRedMasterMode::Symbolic);
                let value_of = |v: &FactorizedNumerator| {
                    evaluate_factorized_closure(&VAKINT, &settings, std::slice::from_ref(v), &[v.prefactor.total()])
                        .unwrap_or_else(|error| panic!("{label}: {error}"))
                        .records[0]
                        .vakint_value
                        .expand()
                };
                let truth = value_of(&a);
                let rule = value_of(&b);
                crate::p_integral::factorized::FORCE_ZERO_DERIVATIVE.with(|f| f.set(true));
                let zero = value_of(&b);
                crate::p_integral::factorized::FORCE_ZERO_DERIVATIVE.with(|f| f.set(false));
                assert_eq_exact(&format!("{label}: moving = p-free routing"), &truth, &rule);
                let difference = (&truth - &zero).expand();
                eprintln!("PINCHED {label}: EQ; forced zero differs by {difference}");
                assert!(!difference.is_zero(), "{label}: forced zero equals the value");
            });
        }
    }
}

/// astra-impl-9 finding 1: the outer record of the reviewer's probe (the q L2
/// root fixture, marker on edge 6, merged into survivor 5) and the inner one
/// (the Q L2 root fixture with edges 4 and 6 exchanged, marker on edge 6,
/// survivor 3).
pub(crate) fn nested_records() -> (FactorizedNumerator, FactorizedNumerator) {
    let outer = record(ROOT_2);
    let m = marker(&outer, 6, 1);
    let outer = marked(outer, &m);
    let inner = record(include_str!(
        "fixtures/factorized/Q-L2-root2-Q_L2_16-id1-swap46.record.txt"
    ));
    let m = marker(&inner, 6, 1);
    (outer, marked(inner, &m))
}

/// astra-impl-9 finding 1 (BLOCKER): a record evaluated inside the coefficient
/// callback of the linear entries, i.e. between the outer record's
/// preparation and its lowering, must not change the outer value. The
/// reviewer's probe gave a double pole of 1/24 instead of 1/12 (the survivor
/// map of merged marked lines was one thread-local slot, overwritten by the
/// inner record). Immediate and staged linear entries; the inner record a
/// DISTINCT record with the same marked edge id and another survivor, and the
/// outer record itself (same survivor); inner evaluations before the first
/// outer call (cold caches) and after it (warm).
#[test]
fn a_nested_marked_record_leaves_the_callers_value_unchanged() {
    within(600, "nested marked record", || {
        let (outer, inner) = nested_records();
        let settings = settings(RustRedMasterMode::Symbolic);
        let prefactor = outer.prefactor.total();
        let validated = crate::p_integral::factorized::ValidatedRecord::new(outer.clone()).unwrap();
        let nested = |what: &FactorizedNumerator| {
            evaluate_factorized_closure(
                &VAKINT,
                &settings,
                std::slice::from_ref(what),
                &[what.prefactor.total()],
            )
            .unwrap_or_else(|error| panic!("nested: {error}"))
            .value
        };
        let immediate = |inner: Option<&FactorizedNumerator>| {
            let mut calls = 0;
            let value = crate::p_integral::factorized::evaluate_validated_closure_linear(
                &VAKINT,
                &settings,
                &validated,
                &prefactor,
                &mut |t, _| {
                    if let Some(inner) = inner {
                        calls += 1;
                        let _ = nested(inner);
                    }
                    Ok(t.clone())
                },
            )
            .unwrap_or_else(|error| panic!("immediate linear: {error}"))
            .value
            .expand();
            assert!(inner.is_none() || calls > 0, "the callback was not called");
            value
        };
        let staged = |inner: Option<&FactorizedNumerator>| {
            let (capture, _) = crate::p_integral::factorized::lower_factorized_closure_staged_linear(
                &VAKINT,
                &settings,
                std::slice::from_ref(&outer),
                std::slice::from_ref(&prefactor),
                &LowerOptions {
                    inputs: InputValidity::AllExact,
                    ..LowerOptions::default()
                },
                None,
                &mut |_, t, _| {
                    if let Some(inner) = inner {
                        let _ = nested(inner);
                    }
                    Ok(t.clone())
                },
            )
            .unwrap_or_else(|error| panic!("staged linear: {error}"));
            capture.fingerprint()
        };
        // cold: the distinct inner record nested before any plain outer call
        let cold_immediate = immediate(Some(&inner));
        let cold_staged = staged(Some(&inner));
        let plain_immediate = immediate(None);
        let plain_staged = staged(None);
        assert!(!plain_immediate.is_zero());
        assert_eq_exact("immediate: nested distinct (cold) = plain", &plain_immediate, &cold_immediate);
        assert_eq!(cold_staged, plain_staged, "staged: nested distinct (cold) = plain");
        // warm, distinct and identical inner records
        for (what, inner) in [("distinct", &inner), ("identical", &outer)] {
            assert_eq_exact(
                &format!("immediate: nested {what} (warm) = plain"),
                &plain_immediate,
                &immediate(Some(inner)),
            );
            assert_eq!(staged(Some(inner)), plain_staged, "staged: nested {what} (warm) = plain");
        }
        // and the plain linear value (identity coefficients) equals the
        // immediate entry's (edge 6 carries the external momentum: a MOVING
        // marker, which the raised-cut reference does not lift)
        let direct = evaluate_factorized_closure(
            &VAKINT,
            &settings,
            std::slice::from_ref(&outer),
            &[prefactor.clone()],
        )
        .unwrap();
        assert_eq_exact("linear (identity) = immediate", &direct.records[0].value.expand(), &plain_immediate);
    });
}

/// Review 12 finding 6: the linear entry hands each external structure to the
/// caller once per ANALYTIC WEIGHT (the total line-marker power of the blocks
/// it multiplies), so a coefficient that reads the block's mass dimension
/// (an IR correction's mass compensation, `(M²)^(a-(L+m)ε)`) can depend on
/// it. A tagged vertex `T · (3 + ep1 − 2 ep2)` on a q L2 root: the record
/// hands weights {0, 1, 2}; with `C(T, w) = (w + 2) T` its immediate value
/// equals `3 lin(P; 2T) + lin(E1; 3T) − 2 lin(E2; 4T)` (P unmarked, E_m with
/// `ep_m` alone, each handing only its own weight), and with `C = T` the
/// ordinary value. Two lines marked once each (q L3 child): weight 2. The
/// staged linear entry hands the same weights and its finalised series
/// equals the immediate one through the capture's bound.
#[test]
fn linear_entry_hands_each_structure_with_its_analytic_weight() {
    use crate::p_integral::factorized::{
        evaluate_validated_closure_linear, lower_factorized_closure_staged_linear, ValidatedRecord,
    };
    within(600, "analytic weights", || {
        let settings = settings(RustRedMasterMode::Symbolic);
        let linear = |value: &FactorizedNumerator, scale: &dyn Fn(u32) -> i64| {
            let validated = ValidatedRecord::new(value.clone()).unwrap();
            let mut weights = std::collections::BTreeSet::new();
            let got = evaluate_validated_closure_linear(
                &VAKINT,
                &settings,
                &validated,
                &value.prefactor.total(),
                &mut |t, w| {
                    weights.insert(w);
                    Ok(Atom::num(scale(w)) * t)
                },
            )
            .unwrap_or_else(|error| panic!("{}: {error}", value.label))
            .value
            .expand();
            (got, weights)
        };
        let value = record(ROOT_2);
        let edge = markable(&value)[0];
        let (ep1, ep2) = (marker(&value, edge, 1), marker(&value, edge, 2));
        let tagged = marked(value.clone(), &(Atom::num(3) + &ep1 - Atom::num(2) * &ep2));
        let weighted = |w: u32| i64::from(w) + 2;
        let (all, weights) = linear(&tagged, &weighted);
        assert_eq!(weights.into_iter().collect::<Vec<_>>(), vec![0, 1, 2], "the tagged record's weights");
        let mut parts = Atom::Zero;
        for (factor, part, m) in [(3, value.clone(), 0_u32), (1, marked(value.clone(), &ep1), 1), (-2, marked(value.clone(), &ep2), 2)] {
            let (got, weights) = linear(&part, &|_| weighted(m));
            assert_eq!(weights.into_iter().collect::<Vec<_>>(), vec![m], "weight of the part ep{m}");
            parts += Atom::num(factor) * got;
        }
        assert_eq_exact("weighted linear value = Σ parts", &parts.expand(), &all);
        // C = T: the ordinary value
        let (identity, _) = linear(&tagged, &|_| 1);
        let ordinary = evaluate_factorized_closure(
            &VAKINT,
            &settings,
            std::slice::from_ref(&tagged),
            &[tagged.prefactor.total()],
        )
        .unwrap();
        assert_eq_exact("identity coefficient = ordinary value", &ordinary.records[0].value.expand(), &identity);
        // two lines marked once each: one weight, 2
        let child = record(CHILD_3);
        let edges = markable(&child);
        if edges.len() >= 2 {
            let two = marked(child.clone(), &(marker(&child, edges[0], 1) * marker(&child, edges[1], 1)));
            let (_, weights) = linear(&two, &|_| 1);
            assert_eq!(weights.into_iter().collect::<Vec<_>>(), vec![2], "two lines marked once: weight 2");
        }
        // staged: the same weights, the same value through the bound (scalar
        // coefficients: the structure's index times the weight factor)
        let mut seen = Vec::<Atom>::new();
        let mut staged_weights = std::collections::BTreeSet::new();
        let index = |seen: &mut Vec<Atom>, t: &Atom| match seen.iter().position(|s| s == t) {
            Some(i) => i,
            None => {
                seen.push(t.clone());
                seen.len() - 1
            }
        };
        let (capture, _) = lower_factorized_closure_staged_linear(
            &VAKINT,
            &settings,
            std::slice::from_ref(&tagged),
            &[tagged.prefactor.total()],
            &LowerOptions {
                inputs: InputValidity::AllExact,
                ..LowerOptions::default()
            },
            None,
            &mut |_, t, w| {
                staged_weights.insert(w);
                Ok(Atom::num((index(&mut seen, t) as i64 + 1) * weighted(w)))
            },
        )
        .unwrap_or_else(|error| panic!("staged: {error}"));
        assert_eq!(staged_weights.into_iter().collect::<Vec<_>>(), vec![0, 1, 2], "staged weights");
        let validated = ValidatedRecord::new(tagged.clone()).unwrap();
        let immediate = evaluate_validated_closure_linear(
            &VAKINT,
            &settings,
            &validated,
            &tagged.prefactor.total(),
            &mut |t, w| Ok(Atom::num((index(&mut seen, t) as i64 + 1) * weighted(w))),
        )
        .unwrap()
        .value
        .expand();
        let bound = capture.exact_through_bound().unwrap();
        let (reduced, _) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
        let (series, _) = finalize(&VAKINT, &settings, &reduced, &FinalizeOptions::new(bound)).unwrap();
        let FactorizedKind::Closure(spec) = &tagged.kind else { unreachable!() };
        let (_, pole_order, returned) = closure_settings(&settings, &tagged, spec).unwrap();
        let staged = if pole_order > 0 {
            series.truncated(returned - tagged.loops() as i64 - 1).to_atom()
        } else {
            series.to_atom()
        };
        assert_eq_exact("staged linear = immediate linear (weighted)", &immediate, &staged);
    });
}
