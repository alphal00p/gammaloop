//! One-loop remainders through the remainder boundary (lane vsr-b).
//!
//! GammaLoop's `build_boundary` cuts a one-loop vacuum remainder at its
//! massive line: the cut has no loop, so a pattern's topology is the tree
//! factor of the other lines (`1` for the massive line alone, a power of the
//! closing square `dot(p(h),p(h))` for each massless line), the routing maps
//! the one vacuum momentum `k(1)` onto `±p(h)`, the blocks are closed scalars
//! in `dot(k(1),k(1))` and the coefficients carry the spectators (`dot(p(0),
//! p(0))`, ε, couplings, a unit `i`). The expanded path closes the same cut
//! with `MassiveClosure::evaluate_batch` on `numerator(routing).expand() ·
//! tree factor`; the boundary must give that value, as a boundary pattern and
//! not as a decline.

use std::sync::LazyLock;

use symbolica::atom::{Atom, AtomCore};

use super::{BoundaryOptions, BoundaryPattern, RemainderBoundary};
use crate::p_integral::massive::MassiveClosure;
use crate::utils::vakint_macros::{vk_parse, vk_symbol};
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
    RustRedMasterMode, Vakint, VakintSettings,
};

static VAKINT: LazyLock<Vakint> = LazyLock::new(|| Vakint::new().unwrap());

fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap()
}

fn settings(terms: i64, master_mode: RustRedMasterMode) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions { master_mode },
        )]),
        integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD,
        n_cores: 1,
        number_of_terms_in_epsilon_expansion: terms,
        use_dot_product_notation: true,
        ..Default::default()
    }
}

fn strict() -> BoundaryOptions {
    BoundaryOptions { strict: true }
}

/// A one-loop remainder boundary as `build_boundary` assembles it: closing
/// line `p(1)` of mass `mass_squared`, routing `k(1) -> sign·p(1)`.
fn one_loop(
    mass_squared: &str,
    sign: i64,
    blocks: &[Atom],
    patterns: Vec<(&str, i64, Vec<(usize, Atom)>)>,
) -> RemainderBoundary {
    RemainderBoundary::new(
        "graph=one_loop marked_edge=1 integration_id=1 loops=1",
        parse("p(1)"),
        parse(mass_squared),
        vec![(parse("k(1)"), Atom::num(sign) * parse("p(1)"))],
        blocks.to_vec(),
        patterns
            .into_iter()
            .map(|(topology, closure_power, terms)| BoundaryPattern {
                topology: parse(topology),
                closure_power,
                terms,
            })
            .collect(),
    )
    .unwrap()
}

/// The expanded path's value of the same remainder: every pattern's ordinary
/// closure input through `MassiveClosure::evaluate_batch` (what
/// `integrate_single_mass` flushes for a one-loop cut), summed.
fn expanded(boundary: &RemainderBoundary, settings: &VakintSettings) -> Atom {
    Atom::add_many(
        MassiveClosure::evaluate_batch(&VAKINT, settings, &boundary.ordinary())
            .unwrap()
            .iter(),
    )
    .expand()
}

/// The boundary value in strict mode; no pattern may be declined or lowered
/// into a key plan, every pattern is a loop-free one.
fn boundary_value(boundary: &RemainderBoundary, settings: &VakintSettings) -> Atom {
    let (value, stats) = boundary
        .evaluate_with_stats(&VAKINT, settings, strict())
        .unwrap();
    assert!(stats.declined.is_empty(), "{:?}", stats.declined);
    assert_eq!(stats.key_plans, 0);
    assert_eq!(stats.lowered, 0);
    assert_eq!(stats.local, boundary.patterns.len());
    value
}

/// The ε powers present in `value`.
fn epsilon_orders(value: &Atom, settings: &VakintSettings) -> Vec<i64> {
    let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
    let mut orders = value
        .expand()
        .coefficient_list::<i16>(std::slice::from_ref(&epsilon))
        .into_iter()
        .map(|(power, _)| {
            if power.is_one() {
                0
            } else if power == epsilon {
                1
            } else {
                let symbolica::atom::AtomView::Pow(p) = power.as_view() else {
                    panic!("not a power of ε: {power}");
                };
                crate::get_integer_from_atom(p.get_exp()).unwrap()
            }
        })
        .collect::<Vec<_>>();
    orders.sort();
    orders.dedup();
    orders
}

fn assert_same(left: &Atom, right: &Atom) {
    let difference = (left - right).expand();
    assert!(
        difference.is_zero(),
        "left: {left}\nright: {right}\ndifference: {difference}"
    );
}

/// The red/green test of the lane: a one-loop remainder (massive line alone,
/// with one and with two powers of a massless line, raised closing power)
/// is evaluated in strict mode on the boundary route, with the expanded
/// path's value to every ε order, in each master mode.
#[test]
fn a_one_loop_remainder_boundary_equals_the_expanded_path() {
    for mode in [
        RustRedMasterMode::Symbolic,
        RustRedMasterMode::Retain,
        RustRedMasterMode::Numerical,
    ] {
        let settings = settings(4, mode);
        let boundary = one_loop(
            "msq",
            -1,
            &[Atom::num(1)],
            vec![
                ("1", 2, vec![(0, Atom::num(1))]),
                ("dot(p(1),p(1))^-1", 1, vec![(0, parse("-2"))]),
                ("dot(p(1),p(1))^-2", 2, vec![(0, parse("3/7"))]),
            ],
        );
        let value = boundary_value(&boundary, &settings);
        let reference = expanded(&boundary, &settings);
        assert!(!reference.is_zero());
        assert_eq!(value, reference, "{mode:?}");
        assert_same(&value, &reference);
        if mode == RustRedMasterMode::Symbolic {
            // A pole and the orders above it: every order is compared.
            let orders = epsilon_orders(&value, &settings);
            assert!(orders.len() >= 3, "{orders:?}");
            assert_eq!(orders.first(), Some(&-1), "{orders:?}");
        }
    }
}

/// Independently of the expanded path: the massive line alone is the
/// one-loop tadpole of the vacuum backend.
#[test]
fn a_one_loop_tadpole_boundary_matches_the_vacuum_backend() {
    let settings = settings(5, RustRedMasterMode::Symbolic);
    for power in [1, 2, 3] {
        let boundary = one_loop(
            "1",
            1,
            &[Atom::num(1)],
            vec![("1", power, vec![(0, Atom::num(1))])],
        );
        let value = boundary_value(&boundary, &settings);
        let reference = VAKINT
            .evaluate(&settings, parse(&format!("topo(I1L(1,{power}))")).as_view())
            .unwrap();
        assert_same(&value, &reference);
    }
}

/// A numerator of degree two: the block `dot(k(1),k(1))` routed onto
/// `-p(1)`. `q²/(q²-m²)^3 = 1/(q²-m²)^2 + m²/(q²-m²)^3`, and against one
/// power of the massless line `q²/q²` is one.
#[test]
fn a_one_loop_boundary_with_a_degree_two_numerator() {
    let settings = settings(4, RustRedMasterMode::Symbolic);
    let square = parse("dot(k(1),k(1))");
    let one = Atom::num(1);
    let tadpole = |power: i64, block: &Atom, topology: &str| {
        let boundary = one_loop(
            "msq",
            -1,
            std::slice::from_ref(block),
            vec![(topology, power, vec![(0, Atom::num(1))])],
        );
        let value = boundary_value(&boundary, &settings);
        assert_eq!(value, expanded(&boundary, &settings));
        value
    };
    assert_same(
        &tadpole(3, &square, "1"),
        &(tadpole(2, &one, "1") + parse("msq") * tadpole(3, &one, "1")),
    );
    assert_same(
        &tadpole(2, &square, "dot(p(1),p(1))^-1"),
        &tadpole(2, &one, "1"),
    );
    // Blocks shared by two patterns, with the routing sign +1.
    let boundary = one_loop(
        "msq",
        1,
        &[one.clone(), square.clone()],
        vec![
            ("1", 3, vec![(0, parse("msq")), (1, Atom::num(1))]),
            ("dot(p(1),p(1))^-1", 2, vec![(1, Atom::num(1))]),
        ],
    );
    let value = boundary_value(&boundary, &settings);
    assert_eq!(value, expanded(&boundary, &settings));
}

/// Spectators: a symbol, the other external square, the unit `i` of the
/// normalisation and an ε-dependent tensor coefficient, as GammaLoop's
/// coefficients carry them.
#[test]
fn a_one_loop_boundary_with_spectators() {
    let settings = settings(4, RustRedMasterMode::Symbolic);
    let square = parse("dot(k(1),k(1))");
    let spectator = parse("spec*dot(p(0),p(0))^-1") * Atom::i() * Atom::num(-1);
    let plain = one_loop(
        "msq",
        -1,
        std::slice::from_ref(&square),
        vec![("dot(p(1),p(1))^-1", 3, vec![(0, Atom::num(1))])],
    );
    let dressed = one_loop(
        "msq",
        -1,
        std::slice::from_ref(&square),
        vec![("dot(p(1),p(1))^-1", 3, vec![(0, spectator.clone())])],
    );
    let plain_value = boundary_value(&plain, &settings);
    let dressed_value = boundary_value(&dressed, &settings);
    assert_eq!(dressed_value, expanded(&dressed, &settings));
    // An ε-free spectator factors out.
    assert_same(&dressed_value, &(&spectator * &plain_value));
    // An ε-dependent coefficient (a vacuum tensor projector's 1/(d)) mixes
    // the orders: the boundary truncates as the expanded path does.
    let epsilon_dependent = one_loop(
        "msq",
        -1,
        std::slice::from_ref(&square),
        vec![
            ("1", 2, vec![(0, &spectator * parse("(4-2*ε)^-1"))]),
            (
                "dot(p(1),p(1))^-1",
                3,
                vec![(0, parse("spec*(4-2*ε)^-1*ε^-1"))],
            ),
        ],
    );
    let value = boundary_value(&epsilon_dependent, &settings);
    assert_eq!(value, expanded(&epsilon_dependent, &settings));
    assert!(value.contains_symbol(parse("spec").get_symbol().unwrap()));
}

/// The lowering alone has no key plan for a loop-free pattern: strict
/// lowering names it, non-strict lowering lists it, while `evaluate` closes
/// it in both modes without the ordinary path.
#[test]
fn a_one_loop_boundary_has_no_key_plan_but_is_evaluated() {
    let settings = settings(3, RustRedMasterMode::Symbolic);
    let boundary = one_loop(
        "msq",
        -1,
        &[Atom::num(1)],
        vec![("1", 2, vec![(0, Atom::num(1))])],
    );
    let error = boundary.lower(&VAKINT, &settings, strict()).unwrap_err();
    assert!(error.to_string().contains("loop-free cut"), "{error}");
    let (classes, declined) = boundary
        .lower(&VAKINT, &settings, BoundaryOptions::default())
        .unwrap();
    assert!(classes.is_empty());
    assert_eq!(declined, vec![0]);
    let (lenient, stats) = boundary
        .evaluate_with_stats(&VAKINT, &settings, BoundaryOptions::default())
        .unwrap();
    assert!(stats.declined.is_empty());
    assert_eq!(stats.local, 1);
    assert_eq!(lenient, boundary_value(&boundary, &settings));
}

/// Review finding 1: only the tree factor of a one-loop remainder (a nonzero
/// rational times integer powers of the closing square) is a loop-free cut.
/// Anything else without `topo`, `prop` and `k` is a producer error in every
/// mode, on the lowering and on `evaluate` (at the base, too, every one of
/// them was an error; only the message is new).
#[test]
fn a_malformed_loop_free_cut_is_an_error_in_every_mode() {
    let settings = settings(3, RustRedMasterMode::Symbolic);
    for topology in [
        "0",
        "x",
        "edge(1,2)",
        "foo(p(1))",
        "dot(p(2),p(2))^-1",
        "dot(p(1),p(2))^-1",
        "dot(p(1),p(1))^(-1+ε)",
        "dot(p(1),p(1))^(1/2)",
        "x*dot(p(1),p(1))^-1",
    ] {
        let boundary = one_loop(
            "msq",
            -1,
            &[Atom::num(1)],
            vec![(topology, 1, vec![(0, Atom::num(1))])],
        );
        for options in [strict(), BoundaryOptions::default()] {
            let error = boundary
                .evaluate_with_stats(&VAKINT, &settings, options)
                .map(|(value, _)| value.to_string())
                .unwrap_err()
                .to_string();
            assert!(
                error.contains("a loop-free cut must be") && error.contains("pattern 0"),
                "{topology}: {error}"
            );
            let error = boundary
                .lower(&VAKINT, &settings, options)
                .map(|(classes, declined)| (classes.len(), declined))
                .unwrap_err()
                .to_string();
            assert!(
                error.contains("a loop-free cut must be"),
                "{topology}: {error}"
            );
        }
    }
    // A loop momentum the routing leaves in the numerator: the closed form
    // refuses it (strict and not).
    for (routing, block) in [("k(1)", "dot(k(1),k(1))"), ("-p(1)", "dot(k(2),k(2))")] {
        let boundary = RemainderBoundary::new(
            "routing",
            parse("p(1)"),
            parse("msq"),
            vec![(parse("k(1)"), parse(routing))],
            vec![parse(block)],
            vec![BoundaryPattern {
                topology: Atom::num(1),
                closure_power: 2,
                terms: vec![(0, Atom::num(1))],
            }],
        )
        .unwrap();
        for options in [strict(), BoundaryOptions::default()] {
            assert!(
                boundary
                    .evaluate_with_stats(&VAKINT, &settings, options)
                    .is_err(),
                "{routing} {block}"
            );
        }
    }
    // Admitted: rationals and integer powers of the closing square, whatever
    // the sign of the closing momentum.
    for topology in ["1", "-3/2", "dot(p(1),p(1))^2", "-2*dot(p(1),p(1))^-3"] {
        let boundary = RemainderBoundary::new(
            "negative closing momentum",
            parse("-p(1)"),
            parse("msq"),
            vec![(parse("k(1)"), parse("p(1)"))],
            vec![parse("dot(k(1),k(1))")],
            vec![BoundaryPattern {
                topology: parse(topology),
                closure_power: 2,
                terms: vec![(0, Atom::num(1))],
            }],
        )
        .unwrap();
        assert_eq!(
            boundary_value(&boundary, &settings),
            expanded(&boundary, &settings),
            "{topology}"
        );
    }
}

/// Review finding 4: the seconds of a loop-free pattern are part of
/// `analytic_seconds` (GammaLoop's split reads it), not lost from the split.
#[test]
fn the_seconds_of_loop_free_patterns_count_as_analytic() {
    let settings = settings(3, RustRedMasterMode::Symbolic);
    let boundary = one_loop(
        "msq",
        -1,
        &[parse("dot(k(1),k(1))")],
        vec![
            ("1", 2, vec![(0, Atom::num(1))]),
            ("dot(p(1),p(1))^-1", 3, vec![(0, Atom::num(1))]),
        ],
    );
    let (_, stats) = boundary
        .evaluate_with_stats(&VAKINT, &settings, strict())
        .unwrap();
    assert_eq!(stats.local, 2);
    assert!(stats.local_seconds > 0.0, "{stats:?}");
    assert!(stats.analytic_seconds >= stats.local_seconds, "{stats:?}");
    assert!(stats.lower_seconds >= 0.0, "{stats:?}");
}

/// The tadpole value `T(n)` of the closing line alone (checked against the
/// vacuum backend above).
fn tadpole(settings: &VakintSettings, power: i64) -> Atom {
    boundary_value(
        &one_loop(
            "msq",
            -1,
            &[Atom::num(1)],
            vec![("1", power, vec![(0, Atom::num(1))])],
        ),
        settings,
    )
}

/// One pattern `block · topology / (q²-m²)^power`; also equal to the
/// expanded path.
fn single(settings: &VakintSettings, topology: &str, power: i64, block: &str) -> Atom {
    let boundary = one_loop(
        "msq",
        -1,
        &[parse(block)],
        vec![(topology, power, vec![(0, Atom::num(1))])],
    );
    let value = boundary_value(&boundary, settings);
    assert_eq!(
        value,
        expanded(&boundary, settings),
        "{topology} {power} {block}"
    );
    value
}

/// Review finding 6, independently of the expanded path: partial fractions
/// reduce every tree factor (also negative line powers, numbers, a block
/// `k²`) to tadpoles, scaleless `∫(q²)^n` dropped.
#[test]
fn one_loop_tree_factors_reduce_to_tadpoles_by_partial_fractions() {
    for mode in [RustRedMasterMode::Symbolic, RustRedMasterMode::Numerical] {
        let settings = settings(4, mode);
        let m = parse("msq");
        let t1 = tadpole(&settings, 1);
        let t2 = tadpole(&settings, 2);
        // 1/(q²(q²-m²)) = T1/m²
        let value = single(&settings, "dot(p(1),p(1))^-1", 1, "1");
        assert_same(&(&value * &m), &t1);
        // 1/(q²(q²-m²)²) = T2/m² - T1/m⁴
        let value = single(&settings, "dot(p(1),p(1))^-1", 2, "1");
        assert_same(&(&value * &m * &m), &(&t2 * &m - &t1));
        // 1/(q⁴(q²-m²)) = T1/m⁴
        let value = single(&settings, "dot(p(1),p(1))^-2", 1, "1");
        assert_same(&(&value * &m * &m), &t1);
        // q²/(q²-m²)² = T1 + m² T2
        let value = single(&settings, "dot(p(1),p(1))", 2, "1");
        assert_same(&value, &(&t1 + &m * &t2));
        // q⁴/(q²-m²) = m⁴ T1
        let value = single(&settings, "dot(p(1),p(1))^2", 1, "1");
        assert_same(&value, &(&m * &m * &t1));
        // block k² against 1/q⁴: 1/(q²(q²-m²)) = T1/m²
        let value = single(&settings, "dot(p(1),p(1))^-2", 1, "dot(k(1),k(1))");
        assert_same(&(&value * &m), &t1);
        // a number in the tree factor
        let value = single(&settings, "-2*dot(p(1),p(1))^-1", 1, "1");
        assert_same(&(&value * &m), &(Atom::num(-2) * &t1));
    }
}

/// Review finding 6: short and long ε depths, every master mode, with
/// ε-dependent and 1/ε coefficients and a degree-four block: the boundary
/// equals the expanded path, or both fail.
#[test]
fn one_loop_boundaries_at_every_depth_and_mode_equal_the_expanded_path() {
    for terms in [1, 2, 3, 6] {
        for mode in [
            RustRedMasterMode::Symbolic,
            RustRedMasterMode::Retain,
            RustRedMasterMode::Numerical,
        ] {
            let settings = settings(terms, mode);
            let boundary = one_loop(
                "msq",
                1,
                &[parse("dot(k(1),k(1))^2+3*msq*dot(k(1),k(1))"), Atom::num(1)],
                vec![
                    (
                        "dot(p(1),p(1))^-1",
                        3,
                        vec![(0, parse("(4-2*ε)^-1")), (1, parse("ε^-1*spec"))],
                    ),
                    ("dot(p(1),p(1))^-3", 2, vec![(0, Atom::num(1))]),
                ],
            );
            let value = boundary
                .evaluate_with_stats(&VAKINT, &settings, strict())
                .map(|(value, _)| value);
            let reference =
                MassiveClosure::evaluate_batch(&VAKINT, &settings, &boundary.ordinary())
                    .map(|values| Atom::add_many(values.iter()).expand());
            match (value, reference) {
                (Ok(value), Ok(reference)) => {
                    assert_eq!(value, reference, "terms={terms} {mode:?}")
                }
                (Err(_), Err(_)) => {}
                (value, reference) => panic!(
                    "terms={terms} {mode:?}: boundary {:?}, expanded {:?}",
                    value.map(|v| v.to_string()),
                    reference.map(|v| v.to_string())
                ),
            }
        }
    }
}

/// Review finding 6: a Forcer-first evaluation order closes the loop-free
/// cut in the same master mode, with the same value.
#[test]
fn a_one_loop_boundary_with_forcer_first_equals_the_expanded_path() {
    for mode in [RustRedMasterMode::Symbolic, RustRedMasterMode::Numerical] {
        let rustred = settings(4, mode);
        let forcer = VakintSettings {
            evaluation_order: EvaluationOrder(vec![
                EvaluationMethod::Forcer(crate::ForcerOptions { master_mode: mode }),
                EvaluationMethod::RustRed(RustRedEvaluationOptions { master_mode: mode }),
            ]),
            ..rustred.clone()
        };
        let boundary = one_loop(
            "msq",
            -1,
            &[parse("dot(k(1),k(1))")],
            vec![
                ("1", 2, vec![(0, Atom::num(1))]),
                ("dot(p(1),p(1))^-1", 3, vec![(0, parse("(4-2*ε)^-1"))]),
            ],
        );
        let value = boundary_value(&boundary, &forcer);
        assert_eq!(value, expanded(&boundary, &forcer), "{mode:?}");
        assert_eq!(value, boundary_value(&boundary, &rustred), "{mode:?}");
    }
}

/// Review finding 6: a boundary mixing a looped `topo(..)` pattern with a
/// loop-free one (one key plan, one closed form) equals the expanded path.
#[test]
fn a_boundary_mixing_a_looped_and_a_loop_free_pattern() {
    let settings = settings(4, RustRedMasterMode::Symbolic);
    let boundary = RemainderBoundary::new(
        "mixed",
        parse("p(1)"),
        parse("msq"),
        vec![
            (parse("k(1)"), parse("k(1)")),
            (parse("k(2)"), parse("k(1)-p(1)")),
        ],
        vec![Atom::num(1), parse("dot(k(1),k(1))")],
        vec![
            BoundaryPattern {
                topology: parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))"),
                closure_power: 1,
                terms: vec![(1, Atom::num(1))],
            },
            BoundaryPattern {
                topology: parse("dot(p(1),p(1))^-1"),
                closure_power: 2,
                terms: vec![(0, Atom::num(1))],
            },
        ],
    )
    .unwrap();
    let (value, stats) = boundary
        .evaluate_with_stats(&VAKINT, &settings, strict())
        .unwrap();
    assert_eq!((stats.lowered, stats.local, stats.key_plans), (1, 1, 1));
    assert!(stats.declined.is_empty());
    assert_same(&value, &expanded(&boundary, &settings));
}
