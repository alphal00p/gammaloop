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
        let loops = value.loops();
        let external = value.edges.iter().find(|e| e.is_external()).unwrap().id;
        let massive = value
            .edges
            .iter()
            .find(|e| !e.mass_squared.is_zero())
            .unwrap()
            .id;
        let carrying = value
            .edges
            .iter()
            .find(|e| !e.is_external() && e.momentum[loops..].iter().any(|c| *c != 0))
            .map(|e| e.id);
        let mut cases = vec![
            ("an external leg", marker(&value, external, 1)),
            ("the massive closing line", marker(&value, massive, 1)),
            ("no edge", marker(&value, 999, 1)),
            ("m = 0", marker(&value, markable(&value)[0], 0)),
        ];
        if let Some(edge) = carrying {
            cases.push((
                "a line carrying the external momentum",
                marker(&value, edge, 1),
            ));
        }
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
    });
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
    text.lines()
        .map(|line| {
            let fields = line.split('\t').collect::<Vec<_>>();
            if fields.first() == Some(&"loop") && fields.len() >= 3 {
                return format!("loop\t{}\tedge={loop_edge}", fields[1]);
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
