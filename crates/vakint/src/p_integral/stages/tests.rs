//! WP1 acceptance: capture 1 on the integer-power paths equals the inline
//! entry points exactly, with exactly-once terminal accounting.
//!
//! Exactness criterion (EQ) for a control value `a` and a staged value `b`:
//! `(a − b).expand().is_zero()` AND equal canonical strings of `a.expand()`
//! and `b.expand()`.

#![allow(clippy::type_complexity)]

use std::collections::BTreeSet;
use std::sync::LazyLock;

use symbolica::atom::{Atom, AtomCore};

use super::*;
use crate::p_integral::{BoundaryPattern, LoweredClosure};
use crate::utils::vakint_macros::vk_parse;
use crate::{EvaluationOrder, RustRedEvaluationOptions};

static VAKINT: LazyLock<Vakint> = LazyLock::new(|| Vakint::new().unwrap());

const BUBBLE: &str = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))";
const KITE: &str = "topo(prop(1,edge(2,4),k(1),0,1)*prop(2,edge(3,4),k(2),0,1)*prop(3,edge(4,1),k(1)+k(2),0,1)*prop(4,edge(3,2),k(1)+p(1),0,1)*prop(5,edge(1,3),k(1)+k(2)+p(1),0,1))";
/// The kite with a numerator line (power −1; lowered after normalisation).
const KITE_NUMERATOR_LINE: &str = "topo(prop(1,edge(2,4),k(1),0,1)*prop(2,edge(3,4),k(2),0,1)*prop(3,edge(4,1),k(1)+k(2),0,-1)*prop(4,edge(3,2),k(1)+p(1),0,1)*prop(5,edge(1,3),k(1)+k(2)+p(1),0,1))";
/// A coefficient the direct reader declines: a COMPLEX number beyond a
/// machine word (it reads real or purely imaginary rationals of any size
/// since R15-2; before, any rational beyond 128 bits was declined here).
const LARGE_COEFFICIENT: &str = "1234567890123456789012345678901234567890123/7*(1+2*𝑖)";
const LARGE_NUMERATOR: &str =
    "1234567890123456789012345678901234567890123/7*(1+2*𝑖)*dot(k(1),p(1))*dot(k(2),k(2))+dot(k(1),k(2))";
const NESTED: &str = "topo(prop(1,edge(0,3),k(1),0,1)*prop(2,edge(0,1),p(1)-k(1),0,1)*prop(3,edge(3,1),k(2),0,1)*prop(4,edge(3,1),k(1)-k(2),0,1))";

pub(super) fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap()
}

fn rustred(terms: i64, normalization: LoopNormalizationFactor) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            },
        )]),
        integral_normalization_factor: normalization,
        n_cores: 1,
        number_of_terms_in_epsilon_expansion: terms,
        use_dot_product_notation: true,
        ..Default::default()
    }
}

fn closure(power: i64, mass_squared: &str) -> MassiveClosure {
    MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse(mass_squared),
        power,
    }
}

/// A direct input in the cut momenta (identity routing of `k(1..loops)` and
/// of the head).
fn direct(topology: &str, numerator: &str, loops: usize) -> DirectClosureInput {
    let mut routing = (1..=loops)
        .map(|i| (parse(&format!("k({i})")), parse(&format!("k({i})"))))
        .collect::<Vec<_>>();
    routing.push((parse("p(1)"), parse("p(1)")));
    DirectClosureInput {
        topology: parse(topology),
        routing,
        numerator: parse(numerator),
    }
}

/// EQ (module documentation).
pub(super) fn assert_eq_exact(what: &str, control: &Atom, staged: &Atom) {
    let control = control.expand();
    let staged = staged.expand();
    let difference = (&control - &staged).expand();
    assert!(
        difference.is_zero(),
        "{what}: the staged value differs\ncontrol: {control}\nstaged:  {staged}\ndifference: {difference}"
    );
    assert_eq!(
        control.to_canonical_string(),
        staged.to_canonical_string(),
        "{what}: equal values with different expanded canonical strings"
    );
}

pub(super) fn sum(values: Vec<Atom>) -> Atom {
    values
        .into_iter()
        .fold(Atom::Zero, |total, value| total + value)
        .expand()
}

/// The structural accounting checks of A6 on one staged call: every leaf
/// once, `leaves = rows + remnant + zero`, a unit is either one whole leaf
/// or split into part / term leaves, `Remnant.dispositions` are the non-Rows
/// leaves, the counts per reason agree, and the stats sizes are the capture's.
fn check_accounting(what: &str, capture: &LoweredCapture, stats: &LowerStats) {
    let accounting = stats.accounting;
    assert_eq!(
        accounting.leaves,
        accounting.rows + accounting.remnant + accounting.zero,
        "{what}: {accounting:?}"
    );
    assert_eq!(stats.dispositions.len(), accounting.leaves, "{what}");
    let mut sorted = stats.dispositions.clone();
    sorted.sort();
    assert_eq!(
        sorted, stats.dispositions,
        "{what}: dispositions not sorted"
    );
    let paths = stats
        .dispositions
        .iter()
        .map(|leaf| leaf.path)
        .collect::<BTreeSet<_>>();
    assert_eq!(paths.len(), accounting.leaves, "{what}: a repeated leaf");
    for input in 0..accounting.inputs as u32 {
        let leaves = stats
            .dispositions
            .iter()
            .filter(|leaf| leaf.path.input == input)
            .collect::<Vec<_>>();
        assert!(!leaves.is_empty(), "{what}: unit {input} has no leaf");
        if leaves.iter().any(|leaf| leaf.path.part.is_none()) {
            assert_eq!(leaves.len(), 1, "{what}: unit {input} is whole and split");
        }
    }
    assert!(
        stats
            .dispositions
            .iter()
            .all(|leaf| (leaf.path.input as usize) < accounting.inputs),
        "{what}: a leaf outside the units"
    );
    let count = |keep: &dyn Fn(&Outcome) -> bool| {
        stats
            .dispositions
            .iter()
            .filter(|leaf| keep(&leaf.outcome))
            .count()
    };
    assert_eq!(
        accounting.rows,
        count(&|outcome| *outcome == Outcome::Rows),
        "{what}"
    );
    assert_eq!(
        accounting.zero,
        count(&|outcome| matches!(outcome, Outcome::Zero(_))),
        "{what}"
    );
    assert_eq!(
        accounting.via_ordinary,
        stats
            .dispositions
            .iter()
            .filter(|leaf| leaf.via_ordinary.is_some())
            .count(),
        "{what}"
    );
    let non_rows = stats
        .dispositions
        .iter()
        .filter(|leaf| leaf.outcome != Outcome::Rows)
        .cloned()
        .collect::<Vec<_>>();
    assert_eq!(capture.remnant().dispositions, non_rows, "{what}");
    for reason in [
        RemnantReason::Local,
        RemnantReason::Forcer,
        RemnantReason::Analytic,
    ] {
        let leaves = count(&|outcome| *outcome == Outcome::Remnant(reason));
        assert_eq!(
            capture.remnant().counts.get(&reason).copied().unwrap_or(0),
            leaves,
            "{what}: {reason:?}"
        );
    }
    assert_eq!(stats.remnant_counts, capture.remnant().counts, "{what}");
    let size = capture.size();
    assert_eq!(
        (stats.contexts, stats.channels, stats.bases, stats.rows),
        (size.contexts, size.channels, size.bases, size.rows),
        "{what}"
    );
    assert_eq!(size.rows, capture.rows().count(), "{what}");
}

/// The staged chain of one input: lower, check the accounting, evaluate.
fn staged_value(
    what: &str,
    settings: &VakintSettings,
    input: StageInput<'_>,
    options: &LowerOptions,
) -> Result<(Atom, LoweredCapture, LowerStats), StageError> {
    let (capture, stats) = lower(&VAKINT, settings, input, options)?;
    check_accounting(what, &capture, &stats);
    let value = evaluate(&VAKINT, settings, &capture)?;
    Ok((value, capture, stats))
}

/// EQ when the control succeeds; the same error text when it fails.
fn assert_same_outcome(
    what: &str,
    control: Result<Atom, VakintError>,
    staged: Result<Atom, StageError>,
) -> bool {
    match (control, staged) {
        (Ok(control), Ok(staged)) => {
            assert_eq_exact(what, &control, &staged);
            true
        }
        (Err(control), Err(staged)) => {
            assert_eq!(
                control.to_string(),
                VakintError::from(staged).to_string(),
                "{what}: different errors"
            );
            false
        }
        (control, staged) => panic!("{what}: control {control:?} but staged {staged:?}"),
    }
}

// ---------------------------------------------------------------- fixtures

/// The V1 direct fixtures (the cases of massive.rs `:2822`, `:2560`,
/// `:2365`/`:2475`, `:2440`, `:2797` as direct closure inputs, a two-loop
/// key plan and a declined input), with their settings and whether the
/// control must succeed.
fn direct_fixtures() -> Vec<(
    String,
    VakintSettings,
    Vec<(MassiveClosure, DirectClosureInput)>,
    bool,
)> {
    let mut fixtures = Vec::new();
    // :2822 folded poles, cancellations and fallback spectators, both ε spellings.
    let cases: &[&[&str]] = &[
        &["T/ε^2+L/(ε*(3-2*ε))"],
        &["T/(3-2*ε)"],
        &["T/(1-ε)", "-T*ε/(1-ε)", "-T"],
        &["T*exp(ε)/(3-2*ε)"],
        &["T/(muvsq-ε)"],
    ];
    for epsilon_symbol in ["ε", "gammalooprs::{}::ε"] {
        let settings = VakintSettings {
            epsilon_symbol: epsilon_symbol.into(),
            ..rustred(6, LoopNormalizationFactor::MSbar)
        };
        let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
        for (case, numerators) in cases.iter().enumerate() {
            let inputs = numerators
                .iter()
                .map(|text| {
                    let numerator = parse(text)
                        .replace(parse("ε").to_pattern())
                        .with(epsilon.to_pattern())
                        .replace(parse("T").to_pattern())
                        .with(parse("beta_projection::transverse").to_pattern())
                        .replace(parse("L").to_pattern())
                        .with(parse("beta_projection::longitudinal").to_pattern());
                    let mut input = direct(BUBBLE, "1", 1);
                    input.numerator = numerator * parse("dot(k(1),p(1))");
                    (closure(2, "1"), input)
                })
                .collect();
            fixtures.push((
                format!("folded poles {epsilon_symbol} case {case}"),
                settings.clone(),
                inputs,
                true,
            ));
        }
    }
    // :2560 mass scaling and radial numerators (powers 2 and 3).
    fixtures.push((
        "mass scaling".into(),
        rustred(4, LoopNormalizationFactor::FMFTandMATAD),
        vec![
            (
                closure(3, "mass_squared"),
                direct(BUBBLE, "dot(p(1),p(1))", 1),
            ),
            (
                closure(3, "mass_squared"),
                direct(BUBBLE, "dot(k(1),p(1))^2", 1),
            ),
            (
                closure(3, "mass_squared"),
                direct(BUBBLE, "dot(k(1),k(1))*dot(k(1),p(1))", 1),
            ),
            (closure(2, "mass_squared"), direct(BUBBLE, "1", 1)),
        ],
        true,
    ));
    // :2365 / :2475 residual terminals resolved before the expansion.
    fixtures.push((
        "residual terminals".into(),
        rustred(3, LoopNormalizationFactor::FMFTandMATAD),
        vec![
            (
                closure(2, "1"),
                direct(
                    BUBBLE,
                    "ε^5*PResidual(T160,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0)",
                    1,
                ),
            ),
            (closure(2, "1"), direct(BUBBLE, "ε^2*zeta(3)/5", 1)),
        ],
        true,
    ));
    // :2440 ε tags of the spectator expanded jointly.
    fixtures.push((
        "epsilon tags".into(),
        rustred(3, LoopNormalizationFactor::FMFTandMATAD),
        vec![
            (closure(2, "1"), direct(BUBBLE, "ε^3*PG(0,0)", 1)),
            (closure(2, "1"), direct(BUBBLE, "ε^2", 1)),
        ],
        true,
    ));
    // :2797 the master depth after the extra loop pole (the control may refuse).
    fixtures.push((
        "master depth".into(),
        rustred(13, LoopNormalizationFactor::FMFTandMATAD),
        vec![(closure(2, "1"), direct(BUBBLE, "PMaster(no)", 1))],
        false,
    ));
    // Two-loop key plans (kite, nested bubbles) and a declined kite.
    fixtures.push((
        "two loops with a decline".into(),
        rustred(5, LoopNormalizationFactor::MSbar),
        vec![
            (
                closure(1, "mUV^2"),
                direct(KITE, "dot(k(1),p(1))*dot(k(2),k(2))", 2),
            ),
            (
                closure(2, "mUV^2"),
                direct(NESTED, "dot(k(1),k(2))*dot(k(1),p(1))+ε*dot(p(1),p(1))", 2),
            ),
            (
                closure(1, "mUV^2"),
                direct(KITE_NUMERATOR_LINE, "dot(k(2),p(1))", 2),
            ),
            (
                closure(1, "mUV^2"),
                direct(KITE, "dot(k(1),k(2))/(3-2*ε)", 2),
            ),
            // Declined by the direct reader (a coefficient beyond its machine
            // range): through the ordinary twin.
            (closure(1, "mUV^2"), direct(KITE, LARGE_NUMERATOR, 2)),
        ],
        true,
    ));
    fixtures
}

/// The V1 ordinary fixtures (the inputs of massive.rs `:2560`, `:2609`,
/// `:2654`, `:2713`, plus a mixed local and p-integral input).
fn batch_fixtures() -> Vec<(String, VakintSettings, Vec<(MassiveClosure, Atom)>)> {
    let mut gscheme = rustred(2, LoopNormalizationFactor::GScheme);
    gscheme.n_cores = 1;
    vec![
        (
            ":2560 mass scaling".into(),
            rustred(4, LoopNormalizationFactor::FMFTandMATAD),
            vec![
                (closure(3, "mass_squared"), parse("dot(p(1),p(1))")),
                (closure(2, "mass_squared"), parse("1")),
                (closure(3, "mass_squared"), parse("1")),
            ],
        ),
        (":2609 analytic".into(), gscheme, analytic_batch()),
        (
            ":2654 tree denominator".into(),
            rustred(3, LoopNormalizationFactor::FMFTandMATAD),
            vec![(closure(1, "1"), parse("1/dot(p(1),p(1))"))],
        ),
        (
            ":2713 bubbles".into(),
            rustred(5, LoopNormalizationFactor::FMFTandMATAD),
            vec![
                (closure(2, "1"), parse(BUBBLE)),
                (closure(2, "1"), parse(BUBBLE) * parse("dot(k(1),p(1))")),
                (closure(2, "1"), parse(BUBBLE) + parse("1")),
                (
                    closure(1, "mUV^2"),
                    parse(KITE) * parse("dot(k(1),k(2))") + parse(BUBBLE) * parse("ε"),
                ),
            ],
        ),
    ]
}

/// massive.rs `:2609`: the analytic radial and internal raising (`evaluate_batch` input).
fn analytic_batch() -> Vec<(MassiveClosure, Atom)> {
    vec![(
        closure(2, "1"),
        parse(
            "topo(prop(1,edge(0,1),k(1),0,1)*prop(2,edge(0,1),p(1)-k(1),0,1))*(-dot(p(1),p(1))/mursq)^(-ε)*(-dot(k(1),k(1))/mursq)^(-ε)/ε^4",
        ),
    )]
}

fn analytic_settings() -> VakintSettings {
    rustred(2, LoopNormalizationFactor::GScheme)
}

/// The boundary fixtures: boundary.rs `:1250` (its own routing, and routed
/// onto `p(1)` so that it evaluates), the `:1583` generator with its fixed
/// seed, `:1675`, the analytic boundaries of massive.rs `:2609` and a
/// boundary with a declined pattern. The flag: the control must succeed.
fn boundary_fixtures() -> Vec<(String, VakintSettings, RemainderBoundary, bool)> {
    let mut fixtures = Vec::new();
    let pattern = |topology: &str, power: i64, terms: Vec<(usize, &str)>| BoundaryPattern {
        topology: parse(topology),
        closure_power: power,
        terms: terms
            .into_iter()
            .map(|(block, coefficient)| (block, parse(coefficient)))
            .collect(),
    };
    let record_blocks = vec![
        parse("dot(k(1),k(2))"),
        parse("(4-2*ep)*dot(k(1),k(1))^2+3/7*dot(k(2),k(2))*dot(k(1),k(2))+dot(k(2),k(2))"),
    ];
    let record_patterns = vec![
        pattern(BUBBLE, 1, vec![(0, "1"), (1, "dot(p(1),p(1))")]),
        pattern(
            "topo(prop(1,edge(1,2),k(1),0,2)*prop(2,edge(2,1),k(1)-p(1),0,1))",
            1,
            vec![(1, "1/(4-2*ep)")],
        ),
    ];
    for (name, routing, must) in [
        (
            ":1250 record routing",
            vec![
                (parse("k(1)"), parse("k(1)")),
                (parse("k(2)"), parse("k(1)-k(2)")),
                (parse("p(1)"), parse("p(1)")),
            ],
            false,
        ),
        (
            ":1250 routed onto p(1)",
            vec![
                (parse("k(1)"), parse("k(1)")),
                (parse("k(2)"), parse("p(1)")),
                (parse("p(1)"), parse("p(1)")),
            ],
            true,
        ),
    ] {
        fixtures.push((
            name.to_owned(),
            rustred(5, LoopNormalizationFactor::FMFTandMATAD),
            RemainderBoundary::new(
                "graph=t\tterm=1",
                parse("p(1)"),
                parse("mUV^2"),
                routing,
                record_blocks.clone(),
                record_patterns.clone(),
            )
            .unwrap(),
            must,
        ));
    }
    // :1583 the generator, with its fixed seed.
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = |bound: u64| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) % bound
    };
    let block_pool = [
        "1",
        "3",
        "dot(k(1),k(1))",
        "dot(k(1),p(1))+2",
        "5/7*dot(p(1),p(1))",
    ];
    let coefficient_pool = ["1", "ε", "2*ε^2", "-1/3", "(4-2*ε)^(-1)"];
    let topology_pool = [
        BUBBLE,
        "topo(prop(1,edge(1,2),k(1),0,2)*prop(2,edge(2,1),k(1)-p(1),0,1))",
        "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,2))",
    ];
    for case in 0..24 {
        let blocks: Vec<Atom> = (0..1 + next(4))
            .map(|_| parse(block_pool[next(5) as usize]))
            .collect();
        let patterns: Vec<BoundaryPattern> = (0..1 + next(4))
            .map(|_| {
                let mut terms: Vec<(usize, Atom)> = (0..1 + next(5))
                    .map(|_| {
                        (
                            next(blocks.len() as u64) as usize,
                            parse(coefficient_pool[next(5) as usize]),
                        )
                    })
                    .collect();
                if next(3) == 0 {
                    terms.push(terms[0].clone());
                }
                BoundaryPattern {
                    topology: parse(topology_pool[next(3) as usize]),
                    closure_power: 1 + next(2) as i64,
                    terms,
                }
            })
            .collect();
        // The writer's choices of the original test (inline mode,
        // compression) draw from the same generator: keep the sequence.
        let _inline_mode = next(3);
        fixtures.push((
            format!(":1583 roundtrip {case}"),
            rustred(4, LoopNormalizationFactor::FMFTandMATAD),
            RemainderBoundary::new(
                format!("roundtrip {case}"),
                parse("p(1)"),
                parse("mUV^2"),
                vec![
                    (parse("k(1)"), parse("k(1)")),
                    (parse("p(1)"), parse("p(1)")),
                ],
                blocks,
                patterns,
            )
            .unwrap(),
            true,
        ));
    }
    // :1675 from_direct (a massless tadpole cut: zero).
    let from_direct = RemainderBoundary::from_direct(
        &closure(2, "mUV^2"),
        &DirectClosureInput {
            topology: parse("topo(prop(1,edge(1,2),k(1),0,1))"),
            routing: vec![(parse("k(1)"), parse("k(1)"))],
            numerator: parse("dot(k(1),p(1))^2"),
        },
    );
    fixtures.push((
        ":1675 from direct".into(),
        rustred(4, LoopNormalizationFactor::FMFTandMATAD),
        from_direct,
        true,
    ));
    // massive.rs :2609: the analytic boundary, both spellings (remnant in WP1).
    let topology = "topo(prop(1,edge(0,1),k(1),0,1)*prop(2,edge(0,1),p(1)-k(1),0,1))";
    for numerator in [
        "(-dot(k(2),k(2))/mursq)^(-ε)*(-dot(k(1),k(1))/mursq)^(-ε)/ε^4",
        "ep(k(2),1)*ep(k(1),1)/ε^4",
    ] {
        let input = DirectClosureInput {
            topology: parse(topology),
            routing: vec![
                (parse("k(2)"), parse("p(1)")),
                (parse("k(1)"), parse("k(1)")),
            ],
            numerator: parse(numerator),
        };
        fixtures.push((
            format!(":2609 analytic boundary {numerator}"),
            analytic_settings(),
            RemainderBoundary::from_direct(&closure(2, "1"), &input),
            true,
        ));
    }
    // Merge of beta/vakint-single-route fix B with the stage API: loop-free
    // patterns (one-loop remainders) close into a `Local` remnant, alone and
    // beside a looped pattern (boundary_one_loop_tests' mixed boundary).
    let loop_free = || BoundaryPattern {
        topology: parse("dot(p(1),p(1))^-1"),
        closure_power: 2,
        terms: vec![(0, Atom::num(1))],
    };
    let routing = || {
        vec![
            (parse("k(1)"), parse("k(1)")),
            (parse("k(2)"), parse("k(1)-p(1)")),
        ]
    };
    let blocks = || vec![Atom::num(1), parse("dot(k(1),k(1))")];
    fixtures.push((
        "loop-free boundary (vsr-b merge)".into(),
        rustred(4, LoopNormalizationFactor::FMFTandMATAD),
        RemainderBoundary::new("loop_free", parse("p(1)"), parse("msq"), routing(), blocks(), vec![loop_free()]).unwrap(),
        true,
    ));
    fixtures.push((
        "loop-free mixed boundary (vsr-b merge)".into(),
        rustred(4, LoopNormalizationFactor::FMFTandMATAD),
        RemainderBoundary::new(
            "mixed",
            parse("p(1)"),
            parse("msq"),
            routing(),
            blocks(),
            vec![
                pattern("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))", 1, vec![(1, "1")]),
                loop_free(),
            ],
        )
        .unwrap(),
        true,
    ));
    // A two-loop boundary with a declined pattern (a numerator line).
    fixtures.push((
        "kite boundary with a decline".into(),
        rustred(5, LoopNormalizationFactor::MSbar),
        RemainderBoundary::new(
            "kite",
            parse("p(1)"),
            parse("mUV^2"),
            vec![
                (parse("k(1)"), parse("k(1)")),
                (parse("k(2)"), parse("k(2)")),
                (parse("p(1)"), parse("p(1)")),
            ],
            vec![parse("dot(k(1),p(1))"), parse("dot(k(2),k(2))+ε")],
            vec![
                pattern(KITE, 1, vec![(0, "1"), (1, "1/(3-2*ε)")]),
                pattern(KITE_NUMERATOR_LINE, 1, vec![(0, "1")]),
                pattern(KITE, 2, vec![(1, "dot(p(1),p(1))")]),
                pattern(KITE, 1, vec![(0, LARGE_COEFFICIENT)]),
            ],
        )
        .unwrap(),
        true,
    ));
    fixtures
}

// ---------------------------------------------------------------- tests

#[test]
fn staged_direct_equals_evaluate_direct_batch() {
    let mut declined = 0;
    for (name, settings, inputs, must) in direct_fixtures() {
        let control = MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &inputs).map(sum);
        let staged = staged_value(
            &name,
            &settings,
            StageInput::Direct(&inputs),
            &LowerOptions::default(),
        );
        if let Ok((_, _, stats)) = &staged {
            declined += stats.accounting.via_ordinary;
            for leaf in &stats.dispositions {
                if leaf.via_ordinary.is_some() {
                    assert!(leaf.path.part.is_some(), "{name}: {leaf:?}");
                }
            }
        }
        let ok = assert_same_outcome(&name, control, staged.map(|(value, _, _)| value));
        assert!(ok || !must, "{name}: the control failed");
        eprintln!(
            "staged_direct {name}: {}",
            if ok { "EQ" } else { "same error" }
        );
    }
    assert!(declined > 0, "no fixture went through the ordinary twin");
}

#[test]
fn staged_batch_equals_evaluate_batch() {
    for (name, settings, inputs) in batch_fixtures() {
        let control = sum(MassiveClosure::evaluate_batch(&VAKINT, &settings, &inputs).unwrap());
        let (staged, capture, _) = staged_value(
            &name,
            &settings,
            StageInput::Closures(&inputs),
            &LowerOptions::default(),
        )
        .unwrap();
        assert_eq_exact(&name, &control, &staged);
        if name.contains("2609") {
            assert_eq!(
                capture.remnant().counts.get(&RemnantReason::Analytic),
                Some(&1),
                "{name}"
            );
            assert!(capture.rows().next().is_none(), "{name}");
        }
    }
}

#[test]
fn staged_boundary_equals_evaluate_with_stats() {
    let mut declines = 0;
    for (name, settings, boundary, must) in boundary_fixtures() {
        let options = BoundaryOptions::default();
        let control = boundary.evaluate_with_stats(&VAKINT, &settings, options);
        let (control, control_stats) = match control {
            Ok((value, stats)) => (Ok(value), Some(stats)),
            Err(error) => (Err(error), None),
        };
        let staged = staged_value(
            &name,
            &settings,
            StageInput::Boundary(&boundary, options),
            &LowerOptions::default(),
        );
        if let (Some(control_stats), Ok((_, capture, stats))) = (&control_stats, &staged) {
            let boundary_stats = stats.boundary.as_ref().expect("boundary statistics");
            assert_eq!(boundary_stats.lowered, control_stats.lowered, "{name}");
            assert_eq!(boundary_stats.declined, control_stats.declined, "{name}");
            for (index, reason) in &control_stats.declined {
                declines += 1;
                let leaves = stats
                    .dispositions
                    .iter()
                    .filter(|leaf| leaf.path.input == *index as u32)
                    .collect::<Vec<_>>();
                assert!(!leaves.is_empty(), "{name}: pattern {index}");
                for leaf in leaves {
                    assert_eq!(
                        leaf.via_ordinary.as_deref(),
                        Some(reason.as_str()),
                        "{name}: {leaf:?}"
                    );
                }
                assert!(
                    !capture.remnant().dispositions.iter().any(|leaf| {
                        leaf.path.input == *index as u32
                            && matches!(leaf.outcome, Outcome::Remnant(_))
                    }),
                    "{name}: declined pattern {index} in the remnant"
                );
            }
            if name.contains("analytic") {
                assert_eq!(
                    capture.remnant().counts.get(&RemnantReason::Analytic),
                    Some(&1),
                    "{name}"
                );
            }
            if name.contains("loop-free") {
                assert_eq!(boundary_stats.local, control_stats.local, "{name}");
                assert_eq!(
                    capture.remnant().counts.get(&RemnantReason::Local),
                    Some(&1),
                    "{name}"
                );
            }
        }
        let ok = assert_same_outcome(&name, control, staged.map(|(value, _, _)| value));
        assert!(ok || !must, "{name}: the control failed");
        eprintln!(
            "staged_boundary {name}: {}",
            if ok { "EQ" } else { "same error" }
        );
    }
    assert!(declines > 0, "no boundary fixture declined a pattern");
}

/// The direct key plans of the fixtures that lower: (settings, closure, input).
fn key_plans() -> Vec<(String, VakintSettings, LoweredClosure)> {
    let mut plans = Vec::new();
    for (name, settings, inputs, _) in direct_fixtures() {
        for (index, (closure, input)) in inputs.iter().enumerate() {
            if let Some(lowered) = closure.lower_direct(&VAKINT, &settings, input).unwrap() {
                plans.push((format!("{name} input {index}"), settings.clone(), lowered));
            }
        }
    }
    plans
}

#[test]
fn into_capture_equals_lowered_closure_evaluate() {
    for (name, settings, lowered) in key_plans() {
        let control = lowered.clone().evaluate(&VAKINT, &settings);
        let capture = lowered.into_capture(&VAKINT, &settings).unwrap();
        let staged = evaluate(&VAKINT, &settings, &capture);
        assert_same_outcome(&name, control, staged);
    }
}

#[test]
fn capture_rows_match_lowered_closure() {
    let mut rows = 0;
    for (name, settings, lowered) in key_plans() {
        let terms = settings.number_of_terms_in_epsilon_expansion;
        let (closing, head, _) = lowered.clone().into_parts();
        let context = TerminalContext::closure(&closing, head);
        let expected = lowered
            .folded()
            .iter()
            .flat_map(|(channel, inputs)| {
                inputs.by_basis.iter().flat_map(move |(basis, keys)| {
                    keys.iter().filter(|(_, value)| !value.is_zero()).map(
                        move |((presentation, powers), value)| {
                            (
                                channel.loops,
                                channel.scale_power,
                                channel.coefficient.clone(),
                                basis.clone(),
                                presentation.0,
                                powers.clone(),
                                value.clone(),
                            )
                        },
                    )
                })
            })
            .collect::<Vec<_>>();
        // rows() follows the canonical order (channels by loops, head, scale
        // power and spectator text, bases by text, then keys), not Atom Ord.
        let mut expected = expected;
        expected.sort_by_cached_key(
            |(loops, scale_power, spectator, basis, presentation, powers, _)| {
                (
                    *loops,
                    *scale_power,
                    spectator.to_canonical_string(),
                    basis.to_canonical_string(),
                    *presentation,
                    powers.clone(),
                )
            },
        );
        let capture = lowered.clone().into_capture(&VAKINT, &settings).unwrap();
        let actual = capture
            .rows()
            .map(|row| {
                assert_eq!(row.context, &context, "{name}");
                assert_eq!(row.epsilon_terms, terms, "{name}");
                assert_ne!(row.family, "?", "{name}");
                (
                    row.loops,
                    row.scale_power,
                    row.spectator.clone(),
                    row.basis.clone(),
                    row.presentation,
                    row.powers.to_vec(),
                    row.value.clone(),
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(actual, expected, "{name}");
        // The capture's rows are LoweredClosure::fingerprint's content: a
        // closure rebuilt from them has the same fingerprint.
        let group = capture.groups().values().next();
        let rebuilt = LoweredClosure::from_parts(
            closing.clone(),
            context.head.clone(),
            group.map(|group| group.folded.clone()).unwrap_or_default(),
        );
        let zero_free = lowered.folded().values().all(|inputs| {
            inputs
                .by_basis
                .values()
                .flatten()
                .all(|(_, value)| !value.is_zero())
        });
        if zero_free {
            assert_eq!(
                rebuilt.fingerprint(),
                lowered.fingerprint(),
                "{name}: fingerprint"
            );
        } else {
            eprintln!(
                "capture_rows {name}: the key plan holds zero values (dropped by the capture)"
            );
        }
        assert_eq!(capture.size().rows, expected.len(), "{name}");
        rows += expected.len();
    }
    assert!(rows > 0);
}

#[test]
fn staged_accounting_is_exact() {
    // The structural checks run inside every staged call of the tests above
    // (check_accounting); here the expected outcomes and paths of a batch
    // with a zero input, a massless vacuum term, a loop-free term, a
    // scaleless bubble and a key plan.
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let c = closure(2, "1");
    let inputs = vec![
        (c.clone(), Atom::Zero),
        (
            c.clone(),
            parse("topo(prop(1,edge(1,2),k(1),0,1))*dot(k(1),k(1))"),
        ),
        (c.clone(), parse("dot(p(1),p(1))")),
        (c.clone(), parse(BUBBLE) * parse("dot(k(1),p(1))")),
        (
            c.clone(),
            parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,0))"),
        ),
        (c.clone(), parse(BUBBLE) + parse("dot(p(1),p(1))^2")),
    ];
    let control = sum(MassiveClosure::evaluate_batch(&VAKINT, &settings, &inputs).unwrap());
    let (staged, capture, stats) = staged_value(
        "accounting batch",
        &settings,
        StageInput::Closures(&inputs),
        &LowerOptions {
            origin: "graph=test".into(),
            ..LowerOptions::default()
        },
    )
    .unwrap();
    assert_eq_exact("accounting batch", &control, &staged);
    let leaves = stats
        .dispositions
        .iter()
        .map(|leaf| (leaf.path, leaf.outcome))
        .collect::<Vec<_>>();
    // Input 5 is split by topology: the loop-free part and the bubble, in
    // coefficient_list order.
    let local5 = leaves
        .iter()
        .find(|(path, outcome)| {
            path.input == 5 && *outcome == Outcome::Remnant(RemnantReason::Local)
        })
        .expect("the loop-free part of input 5")
        .0;
    let rows5 = leaves
        .iter()
        .find(|(path, outcome)| path.input == 5 && *outcome == Outcome::Rows)
        .expect("the bubble of input 5")
        .0;
    assert_eq!(rows5.term, Some(0));
    assert_ne!(local5.part, rows5.part);
    let expected = vec![
        (InputPath::unit(0), Outcome::Zero(ZeroReason::ZeroInput)),
        (
            InputPath::term(1, 0, 0),
            Outcome::Zero(ZeroReason::Scaleless),
        ),
        (
            InputPath::part(2, 0),
            Outcome::Remnant(RemnantReason::Local),
        ),
        (InputPath::term(3, 0, 0), Outcome::Rows),
        (
            InputPath::term(4, 0, 0),
            Outcome::Zero(ZeroReason::Scaleless),
        ),
    ];
    let mut expected = expected;
    let mut five = vec![
        (local5, Outcome::Remnant(RemnantReason::Local)),
        (rows5, Outcome::Rows),
    ];
    five.sort();
    expected.extend(five);
    assert_eq!(leaves, expected);
    assert!(
        stats
            .dispositions
            .iter()
            .all(|leaf| leaf.origin == "graph=test")
    );
    assert_eq!(stats.accounting.inputs, 6);
    assert_eq!(stats.accounting.leaves, 7);
    assert_eq!(
        (
            stats.accounting.rows,
            stats.accounting.remnant,
            stats.accounting.zero
        ),
        (2, 2, 3)
    );
    assert_eq!(
        capture.remnant().counts.get(&RemnantReason::Local),
        Some(&2)
    );
    assert_eq!(capture.remnant().exact_through, Some(4 - 2));
    // Exactly-once holds on the other entry points too (checked in their
    // tests); the ledger refuses a repeated leaf.
    let header = StageHeader::of(&VAKINT, &settings).unwrap();
    let mut builder = CaptureBuilder::new(header.clone(), &LowerOptions::default(), 1);
    builder.expect(0, 2);
    builder
        .record(InputPath::unit(0), Outcome::Rows, None, String::new())
        .unwrap();
    builder
        .record(InputPath::unit(0), Outcome::Rows, None, String::new())
        .unwrap();
    assert!(matches!(builder.finish(), Err(StageError::Invalid(_))));
    // ... a unit without leaf, and a unit with fewer leaves than announced.
    let builder = CaptureBuilder::new(header.clone(), &LowerOptions::default(), 1);
    assert!(matches!(builder.finish(), Err(StageError::Invalid(_))));
    let mut builder = CaptureBuilder::new(header, &LowerOptions::default(), 1);
    builder.expect(0, 2);
    builder
        .record(InputPath::part(0, 0), Outcome::Rows, None, String::new())
        .unwrap();
    assert!(matches!(builder.finish(), Err(StageError::Invalid(_))));
}

fn delta(before: &crate::timing::Snapshot) -> (u64, f64) {
    let now = crate::timing::Snapshot::now();
    (
        now.reduce_calls() - before.reduce_calls(),
        now.finalize_seconds() - before.finalize_seconds(),
    )
}

#[test]
fn capture_only_refuses_before_evaluating() {
    let strict = LowerOptions {
        remnant: RemnantPolicy::capture_only(),
        ..LowerOptions::default()
    };
    // A pure key-plan input: lowering alone enters no reduction or
    // finalisation, and the remnant stays empty.
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let inputs = vec![
        (closure(2, "1"), direct(BUBBLE, "dot(k(1),p(1))^2", 1)),
        (closure(1, "mUV^2"), direct(KITE, "dot(k(1),p(1))", 2)),
    ];
    let before = crate::timing::Snapshot::now();
    let (capture, stats) = lower(&VAKINT, &settings, StageInput::Direct(&inputs), &strict).unwrap();
    assert_eq!(delta(&before), (0, 0.0), "lowering entered a reduction");
    check_accounting("key plans", &capture, &stats);
    assert!(capture.remnant().value.is_zero());
    assert!(capture.remnant().counts.is_empty());
    assert!(capture.remnant().dispositions.is_empty());
    assert_eq!(capture.remnant().exact_through, None);
    assert!(capture.rows().next().is_some());
    // The analytic batch: refused before the raised cut runs.
    let analytic = analytic_batch();
    let before = crate::timing::Snapshot::now();
    let error = lower(
        &VAKINT,
        &analytic_settings(),
        StageInput::Closures(&analytic),
        &strict,
    )
    .unwrap_err();
    assert_eq!(delta(&before), (0, 0.0), "the analytic input was evaluated");
    match error {
        StageError::NotCapturable { disposition } => {
            assert_eq!(disposition.path, InputPath::part(0, 0));
            assert_eq!(
                disposition.outcome,
                Outcome::Remnant(RemnantReason::Analytic)
            );
        }
        other => panic!("analytic batch: {other:?}"),
    }
    // The loop-free term: refused before its finalisation.
    let local_settings = rustred(3, LoopNormalizationFactor::FMFTandMATAD);
    let local = vec![(closure(1, "1"), parse("1/dot(p(1),p(1))"))];
    let before = crate::timing::Snapshot::now();
    let error = lower(
        &VAKINT,
        &local_settings,
        StageInput::Closures(&local),
        &strict,
    )
    .unwrap_err();
    assert_eq!(delta(&before), (0, 0.0), "the local input was evaluated");
    match error {
        StageError::NotCapturable { disposition } => {
            assert_eq!(disposition.path, InputPath::part(0, 0));
            assert_eq!(disposition.outcome, Outcome::Remnant(RemnantReason::Local));
        }
        other => panic!("local batch: {other:?}"),
    }
    // capture_only().allowing(Local): the loop-free batch is captured (EQ the
    // control), the analytic one still refused.
    let allowing = LowerOptions {
        remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
        ..LowerOptions::default()
    };
    let (value, capture, _) = staged_value(
        "allowing local",
        &local_settings,
        StageInput::Closures(&local),
        &allowing,
    )
    .unwrap();
    let control = sum(MassiveClosure::evaluate_batch(&VAKINT, &local_settings, &local).unwrap());
    assert_eq_exact("allowing local", &control, &value);
    assert_eq!(
        capture.remnant().counts.get(&RemnantReason::Local),
        Some(&1)
    );
    assert!(matches!(
        lower(
            &VAKINT,
            &analytic_settings(),
            StageInput::Closures(&analytic),
            &allowing,
        ),
        Err(StageError::NotCapturable { .. })
    ));
    // The policy values.
    assert!(RemnantPolicy::default().allows(RemnantReason::Forcer));
    assert_eq!(RemnantPolicy::default(), RemnantPolicy::evaluate_all());
    assert!(!RemnantPolicy::capture_only().allows(RemnantReason::Local));
}

#[test]
fn lower_stats_are_filled() {
    let settings = rustred(5, LoopNormalizationFactor::FMFTandMATAD);
    let inputs = vec![
        (closure(2, "1"), parse(BUBBLE) * parse("dot(k(1),p(1))^2")),
        (closure(2, "1"), parse(BUBBLE) * parse("ε") + parse("1")),
        (
            closure(1, "mUV^2"),
            parse(KITE) * parse("dot(k(1),k(2))") + parse(BUBBLE),
        ),
    ];
    let (capture, stats) = lower(
        &VAKINT,
        &settings,
        StageInput::Closures(&inputs),
        &LowerOptions::default(),
    )
    .unwrap();
    check_accounting("stats", &capture, &stats);
    let resources = &stats.resources;
    assert!(resources.wall_seconds > 0.0, "{resources:?}");
    if cfg!(target_os = "linux") {
        assert!(resources.thread_cpu_seconds.is_some(), "{resources:?}");
        assert!(resources.process_cpu_seconds.is_some(), "{resources:?}");
        assert!(resources.rss_after_bytes.is_some(), "{resources:?}");
    }
    assert!(
        resources.peak_rss_after_bytes >= resources.peak_rss_before_bytes,
        "{resources:?}"
    );
    let size = capture.size();
    assert_eq!(
        (stats.contexts, stats.channels, stats.rows, stats.bases),
        (size.contexts, size.channels, size.rows, size.bases)
    );
    let jobs = stats
        .dispositions
        .iter()
        .filter(|leaf| leaf.outcome == Outcome::Rows && leaf.path.term.is_some())
        .count();
    assert_eq!(stats.propagator_requests, jobs);
    assert!(jobs > 0);
    assert_eq!(stats.accounting.remnant, 1);
    assert!(stats.boundary.is_none());
    // A boundary call carries its statistics.
    let boundary = &boundary_fixtures()
        .into_iter()
        .find(|(name, ..)| name.contains("kite boundary"))
        .unwrap();
    let (_, boundary_stats) = lower(
        &VAKINT,
        &boundary.1,
        StageInput::Boundary(&boundary.2, BoundaryOptions::default()),
        &LowerOptions::default(),
    )
    .unwrap();
    // serde_json round trips (the values compared as JSON).
    for stats in [&stats, &boundary_stats] {
        let text = serde_json::to_string(stats).unwrap();
        let back: LowerStats = serde_json::from_str(&text).unwrap();
        assert_eq!(
            serde_json::to_value(stats).unwrap(),
            serde_json::to_value(&back).unwrap()
        );
        assert_eq!(back.dispositions, stats.dispositions);
        assert_eq!(back.accounting, stats.accounting);
    }
    assert!(boundary_stats.boundary.is_some());
    eprintln!(
        "lower stats: {}",
        serde_json::to_string(&LowerStats {
            dispositions: Vec::new(),
            ..stats.clone()
        })
        .unwrap()
    );
}

#[test]
fn staged_preconditions_refuse() {
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    assert!(check_staged(&settings, FoldMode::Coefficient, "direct", false).is_ok());
    let refused = |settings: &VakintSettings, fold, lowering: &str, check| {
        matches!(
            check_staged(settings, fold, lowering, check),
            Err(StageError::Precondition(_))
        )
    };
    assert!(refused(&settings, FoldMode::Basis, "direct", false));
    assert!(refused(&settings, FoldMode::Off, "direct", false));
    assert!(refused(&settings, FoldMode::Coefficient, "legacy", false));
    assert!(refused(&settings, FoldMode::Coefficient, "check", false));
    assert!(refused(&settings, FoldMode::Coefficient, "direct", true));
    let forcer_first = VakintSettings {
        evaluation_order: EvaluationOrder(vec![
            EvaluationMethod::Forcer(crate::ForcerOptions {
                master_mode: RustRedMasterMode::Symbolic,
            }),
            EvaluationMethod::RustRed(RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            }),
        ]),
        ..settings.clone()
    };
    assert!(refused(
        &forcer_first,
        FoldMode::Coefficient,
        "direct",
        false
    ));
    let numerical = VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Numerical,
            },
        )]),
        ..settings.clone()
    };
    assert!(refused(&numerical, FoldMode::Coefficient, "direct", false));
    let none = VakintSettings {
        evaluation_order: EvaluationOrder::empty(),
        ..settings.clone()
    };
    assert!(refused(&none, FoldMode::Coefficient, "direct", false));
    let retain = VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Retain,
            },
        )]),
        ..settings.clone()
    };
    assert!(check_staged(&retain, FoldMode::Coefficient, "direct", false).is_ok());
    // A staged entry refuses before lowering.
    let inputs = vec![(closure(2, "1"), parse(BUBBLE))];
    assert!(matches!(
        lower(
            &VAKINT,
            &numerical,
            StageInput::Closures(&inputs),
            &LowerOptions::default()
        ),
        Err(StageError::Precondition(_))
    ));
}

/// Orchestrator ruling 2026-11-30 (owner's universal-bucket rule): the
/// master catalogue is a reduction-side input. Stages d) and e) take a
/// capture whose header names another catalogue (the lowering process's);
/// a merge of two captures still compares the line, and any other field
/// still refuses at d) / e).
#[test]
fn stages_d_and_e_take_a_capture_of_another_master_catalogue() {
    let settings = rustred(4, LoopNormalizationFactor::MSbar);
    let own = StageHeader::of(&VAKINT, &settings).unwrap();
    let mut capture = own.clone();
    capture.finalizer = format!(
        "{} catalogue sha256:{}",
        super::super::massive::MASSIVE_FINALIZER_VERSION,
        "b787f265e70ff4eb82e72d3655ac14c56c83c2849b4736f96df03f3f4065161d"
    );
    assert_ne!(capture.finalizer, own.finalizer);
    capture.check_stage(&own, &settings).unwrap();
    match own.check_compatible(&capture) {
        Err(StageError::Incompatible { field, .. }) => assert_eq!(field, "finalizer"),
        other => panic!("{other:?}"),
    }
    let mut other = capture.clone();
    other.normalization = "GScheme".into();
    match other.check_stage(&own, &settings) {
        Err(StageError::Incompatible { field, .. }) => assert_eq!(field, "normalization"),
        other => panic!("{other:?}"),
    }
    // the digest a stage e) call records is the one in this process's line
    let digest = p_master_catalogue_sha256(&VAKINT);
    match &digest {
        Some(digest) => assert!(own.finalizer.ends_with(&format!("catalogue sha256:{digest}")), "{}", own.finalizer),
        None => assert!(own.finalizer.ends_with("catalogue none"), "{}", own.finalizer),
    }
}

#[test]
fn stage_header_and_capture_helpers() {
    let settings = rustred(4, LoopNormalizationFactor::MSbar);
    let header = StageHeader::of(&VAKINT, &settings).unwrap();
    assert!(!header.library().is_empty());
    header.check_compatible(&header.clone()).unwrap();
    let other = StageHeader::of(
        &VAKINT,
        &VakintSettings {
            integral_normalization_factor: LoopNormalizationFactor::GScheme,
            ..settings.clone()
        },
    )
    .unwrap();
    match header.check_compatible(&other) {
        Err(StageError::Incompatible { field, .. }) => assert_eq!(field, "normalization"),
        other => panic!("{other:?}"),
    }
    // Provenance and origin are never compared.
    let annotated = header.clone().with_options(&LowerOptions {
        origin: "graph=1".into(),
        provenance: [("graph".to_owned(), "1".to_owned())].into(),
        ..LowerOptions::default()
    });
    header.check_compatible(&annotated).unwrap();
    assert_eq!(annotated.provenance().len(), 1);
    // bucket_settings restores ε, μ², normalisation and dot notation.
    for normalization in [
        LoopNormalizationFactor::pySecDec,
        LoopNormalizationFactor::MSbar,
        LoopNormalizationFactor::FMFTandMATAD,
        LoopNormalizationFactor::GScheme,
        LoopNormalizationFactor::Custom("(2*𝜋)^(-4*n_loops)".into()),
    ] {
        let lowered = VakintSettings {
            epsilon_symbol: "gammalooprs::{}::ε".into(),
            integral_normalization_factor: normalization.clone(),
            use_dot_product_notation: false,
            ..settings.clone()
        };
        let header = StageHeader::of(&VAKINT, &lowered).unwrap();
        let rebuilt = header.bucket_settings(&settings).unwrap();
        assert_eq!(rebuilt.integral_normalization_factor, normalization);
        assert!(!rebuilt.use_dot_product_notation);
        assert_eq!(
            symbol_name(&rebuilt.epsilon_symbol),
            symbol_name(&lowered.epsilon_symbol)
        );
        StageHeader::of(&VAKINT, &rebuilt)
            .unwrap()
            .check_compatible(&header)
            .unwrap();
    }
    // The capture helpers on a direct capture.
    let inputs = vec![
        (closure(2, "1"), direct(BUBBLE, "dot(k(1),p(1))^2", 1)),
        (closure(3, "1"), direct(BUBBLE, "dot(k(1),p(1))", 1)),
    ];
    let (capture, _) = lower(
        &VAKINT,
        &settings,
        StageInput::Direct(&inputs),
        &LowerOptions::default(),
    )
    .unwrap();
    assert_eq!(capture.size().contexts, 2, "closing powers stay apart");
    assert_eq!(capture.exact_through_bound(), Some(4 - 1 - 2));
    assert!(!capture.is_empty());
    let (again, _) = lower(
        &VAKINT,
        &settings,
        StageInput::Direct(&inputs),
        &LowerOptions {
            origin: "elsewhere".into(),
            ..LowerOptions::default()
        },
    )
    .unwrap();
    assert_eq!(capture.fingerprint(), again.fingerprint());
    let deeper = rustred(5, LoopNormalizationFactor::MSbar);
    let (deeper, _) = lower(
        &VAKINT,
        &deeper,
        StageInput::Direct(&inputs),
        &LowerOptions::default(),
    )
    .unwrap();
    assert_ne!(capture.fingerprint(), deeper.fingerprint());
    // The context invariants.
    let mut lifted = TerminalContext::closure(&closure(2, "1"), parse("p(1)"));
    lifted.eps_power = 1;
    assert!(lifted.validate().is_err());
    lifted.cut_loops = Some(1);
    assert!(lifted.validate().is_ok());
    let plain = TerminalContext {
        finalizer: Finalizer::Plain,
        head: parse("p(1)"),
        cut_loops: Some(1),
        eps_power: 0,
        radial_shift: 0,
    };
    assert!(plain.validate().is_err());
    assert_eq!(cut_loop_count(parse(KITE).as_view()), 2);
    assert_eq!(cut_loop_count(parse(BUBBLE).as_view()), 1);
    // StageError converts back.
    let error = VakintError::from(StageError::Precondition("x".into()));
    assert!(matches!(error, VakintError::EvaluationError(_)));
    let inner = VakintError::from(StageError::Vakint(VakintError::FormUnavailable));
    assert!(matches!(inner, VakintError::FormUnavailable));
}

// ================================================================ WP2

/// The input of a fixture, owned, with its inline control.
enum FixtureInput {
    Direct(Vec<(MassiveClosure, DirectClosureInput)>),
    Closures(Vec<(MassiveClosure, Atom)>),
    Boundary(RemainderBoundary),
}

impl FixtureInput {
    fn input(&self) -> StageInput<'_> {
        match self {
            FixtureInput::Direct(inputs) => StageInput::Direct(inputs),
            FixtureInput::Closures(inputs) => StageInput::Closures(inputs),
            FixtureInput::Boundary(boundary) => {
                StageInput::Boundary(boundary, BoundaryOptions::default())
            }
        }
    }

    /// The sum of the inline entry point's values.
    fn control(&self, settings: &VakintSettings) -> Result<Atom, VakintError> {
        match self {
            FixtureInput::Direct(inputs) => {
                MassiveClosure::evaluate_direct_batch(&VAKINT, settings, inputs).map(sum)
            }
            FixtureInput::Closures(inputs) => {
                MassiveClosure::evaluate_batch(&VAKINT, settings, inputs).map(sum)
            }
            FixtureInput::Boundary(boundary) => boundary
                .evaluate_with_stats(&VAKINT, settings, BoundaryOptions::default())
                .map(|(value, _)| value),
        }
    }
}

/// Every WP1 fixture (direct, batch, boundary) with its settings.
fn all_fixtures() -> Vec<(String, VakintSettings, FixtureInput)> {
    let mut fixtures = Vec::new();
    for (name, settings, inputs, _) in direct_fixtures() {
        fixtures.push((
            format!("direct {name}"),
            settings,
            FixtureInput::Direct(inputs),
        ));
    }
    for (name, settings, inputs) in batch_fixtures() {
        fixtures.push((
            format!("batch {name}"),
            settings,
            FixtureInput::Closures(inputs),
        ));
    }
    for (name, settings, boundary, _) in boundary_fixtures() {
        fixtures.push((
            format!("boundary {name}"),
            settings,
            FixtureInput::Boundary(boundary),
        ));
    }
    fixtures
}

/// The fixtures that lower, with their captures.
fn lowered_fixtures() -> Vec<(String, VakintSettings, FixtureInput, LoweredCapture)> {
    all_fixtures()
        .into_iter()
        .filter_map(|(name, settings, input)| {
            match lower(&VAKINT, &settings, input.input(), &LowerOptions::default()) {
                Ok((capture, _)) => Some((name, settings, input, capture)),
                Err(error) => {
                    eprintln!("fixture {name} does not lower: {error}");
                    None
                }
            }
        })
        .collect()
}

/// The values of the inline reduction of `folded` (factored), by
/// `(loops, head)`, as `(scale_power, reduced, spectator)`.
type Reduced = BTreeMap<(usize, Atom), Vec<(i64, Atom, Option<Atom>)>>;

fn inline_reduced(
    vakint: &Vakint,
    settings: &VakintSettings,
    folded: &BTreeMap<Channel, FoldedInputs>,
) -> Result<Reduced, VakintError> {
    let handle = vakint.p_library()?;
    let values = rr::reduce_folded_channels(
        vakint,
        settings,
        &handle,
        folded.clone(),
        None,
        rr::fold_mode(),
        true,
    )?;
    Ok(values
        .into_iter()
        .map(|(key, values)| {
            (
                key,
                values
                    .into_iter()
                    .map(|value| (value.scale_power, value.reduced, value.spectator))
                    .collect(),
            )
        })
        .collect())
}

/// The captured reduction of `folded`, rendered and grouped as the inline
/// reduction groups it (zero renderings skipped).
fn captured_reduced(
    vakint: &Vakint,
    settings: &VakintSettings,
    folded: &BTreeMap<Channel, FoldedInputs>,
) -> Result<(Reduced, Vec<(Channel, ReducedChannel)>), VakintError> {
    let handle = vakint.p_library()?;
    let mut stats = Vec::new();
    let channels =
        rr::reduce_folded_channels_captured(vakint, settings, &handle, folded.clone(), &mut stats)?;
    assert_eq!(stats.len(), channels.len());
    let epsilon = settings_symbol(&settings.epsilon_symbol);
    let mut values = Reduced::new();
    for (channel, reduced) in &channels {
        let rendered = rr::render_captured(reduced, &handle.dimension, epsilon)?;
        if rendered.is_zero() {
            continue;
        }
        values
            .entry((channel.loops, channel.head.clone()))
            .or_default()
            .push((
                channel.scale_power,
                rendered,
                Some(channel.coefficient.clone()),
            ));
    }
    Ok((values, channels))
}

/// massive.rs `:2365` with RustRed's own residual terminals: a doubly dotted
/// kite key that the boxed kite library refuses, kept by the Retain policy
/// as `PResidual(KITE, ..)` (p_integral_tests.rs, the retain test), as a
/// folded channel of an engine with that library.
fn retained_residual_fixture() -> (Vakint, VakintSettings, BTreeMap<Channel, FoldedInputs>) {
    let mut engine = Vakint::new().unwrap();
    engine
        .inject_p_library(rustred::propagator::testing::boxed_kite_library().unwrap())
        .unwrap();
    let mut settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    settings.evaluation_order =
        EvaluationOrder(vec![EvaluationMethod::RustRed(RustRedEvaluationOptions {
            master_mode: RustRedMasterMode::Retain,
        })]);
    settings.rustred_p_uncovered = crate::RustRedPUncoveredPolicy::Retain;
    let handle = engine.p_library().unwrap();
    let family = super::super::P_FAMILIES
        .iter()
        .position(|family| family.name == "P2L")
        .unwrap();
    let top = handle.top(family).unwrap();
    assert_eq!(top.arity, 5);
    let mut keys = BTreeMap::new();
    keys.insert((top.presentation, vec![3, 1, 1, 1, 1]), Rational::from(3));
    keys.insert((top.presentation, vec![1, 1, 1, 1, 1]), Rational::from(-2));
    let mut by_basis = BTreeMap::new();
    by_basis.insert(parse("1"), keys.clone());
    by_basis.insert(parse("ε/(3-2*ε)"), keys);
    let mut folded = BTreeMap::new();
    folded.insert(
        Channel {
            loops: 2,
            head: parse("p(1)"),
            scale_power: 0,
            coefficient: parse("zeta(3)"),
        },
        FoldedInputs {
            by_basis,
            integrals: ["P2L(3,1,1,1,1)".to_owned()].into(),
        },
    );
    drop(handle);
    (engine, settings, folded)
}

#[test]
fn captured_render_equals_inline_render() {
    let mut maps = 0;
    let mut channels = 0;
    for (name, settings, _, capture) in lowered_fixtures() {
        for (context, group) in capture.groups() {
            let inline = inline_reduced(&VAKINT, &settings, &group.folded);
            let captured = captured_reduced(&VAKINT, &settings, &group.folded);
            match (inline, captured) {
                (Ok(inline), Ok((captured, reduced))) => {
                    assert_eq!(inline, captured, "{name}: {}", context.canonical());
                    channels += reduced.len();
                }
                (Err(inline), Err(captured)) => {
                    assert_eq!(inline.to_string(), captured.to_string(), "{name}");
                }
                (inline, captured) => panic!("{name}: inline {inline:?} captured {captured:?}"),
            }
            maps += 1;
        }
    }
    assert!(
        maps > 30 && channels > 30,
        "{maps} maps, {channels} channels"
    );
    // RustRed's residual terminals (Retain): the rendered values agree, and
    // every native residual renders as the library handle names it.
    let (engine, settings, folded) = retained_residual_fixture();
    let inline = inline_reduced(&engine, &settings, &folded).unwrap();
    let (captured, reduced) = captured_reduced(&engine, &settings, &folded).unwrap();
    assert_eq!(inline, captured, "retained residuals");
    let handle = engine.p_library().unwrap();
    let names = crate::p_integral::masters::p_master_names().unwrap();
    let mut residuals = 0;
    let mut retained = 0;
    for (channel, channel_reduced) in &reduced {
        let inputs = rr::rustred_channel_inputs(
            handle.library.coefficient_context(),
            folded[channel].by_basis.clone(),
            settings_symbol(&settings.epsilon_symbol),
            &rr::epsilon_at_d(
                handle.library.coefficient_context(),
                &handle,
                settings
                    .rustred_application_options
                    .reduction_limits
                    .exact_algebra,
            )
            .unwrap(),
            settings
                .rustred_application_options
                .reduction_limits
                .exact_algebra,
        )
        .unwrap();
        let (digest, bases) = rr::direct_reduction_digest(
            &engine,
            &settings,
            &handle,
            channel,
            inputs,
            &channel_reduced.integrals,
        )
        .unwrap();
        assert_eq!(digest, channel_reduced.digest);
        assert_eq!(rr::native_terms_digest(&channel_reduced.terms), digest);
        assert_eq!(bases.len(), channel_reduced.terms.len());
        for (basis, term) in bases.iter().zip(&channel_reduced.terms) {
            let native = rr::native_terminal(&handle, basis).unwrap();
            assert_eq!(native, term.terminal);
            let rendered = rr::terminal_atom(&native, &names).unwrap();
            if let rustred::propagator::library::PBasis::Residual(id) = basis {
                residuals += 1;
                assert_eq!(rendered, handle.residual_atom(*id).unwrap(), "{native:?}");
                assert!(
                    matches!(&native, ReducedTerminal::Residual { .. }),
                    "{native:?}"
                );
                if matches!(
                    &native,
                    ReducedTerminal::Residual {
                        retained: Some(_),
                        ..
                    }
                ) {
                    retained += 1;
                }
            }
        }
    }
    assert!(
        residuals > 0,
        "the Retain fixture produced no residual terminal"
    );
    assert!(retained > 0, "the Retain fixture kept no refused key");
    eprintln!("captured render: {maps} folded maps, {channels} channels, {residuals} residuals");
}

#[test]
fn captured_digest_matches_p_output_digest() {
    let mut checked = 0;
    for (name, settings, _, capture) in lowered_fixtures() {
        let Ok((reduced, _)) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default())
        else {
            continue;
        };
        let mut inputs = capture.rustred_inputs(&VAKINT).unwrap();
        // The reduced entries are in the canonical order (entry_order_key).
        inputs.sort_by_cached_key(|channel| {
            (
                channel.context.canonical(),
                channel.loops,
                channel.head.to_canonical_string(),
                channel.scale_power,
                channel.spectator.to_canonical_string(),
            )
        });
        assert_eq!(inputs.len(), reduced.entries().len(), "{name}");
        let handle = VAKINT.p_library().unwrap();
        for (channel, entry) in inputs.into_iter().zip(reduced.entries()) {
            assert_eq!(channel.context, entry.context, "{name}");
            assert_eq!(
                (
                    channel.loops,
                    &channel.head,
                    channel.scale_power,
                    &channel.spectator
                ),
                (
                    entry.loops,
                    &entry.head,
                    entry.scale_power,
                    &entry.spectator
                ),
                "{name}"
            );
            let key = Channel {
                loops: channel.loops,
                head: channel.head.clone(),
                scale_power: channel.scale_power,
                coefficient: channel.spectator.clone(),
            };
            let (digest, bases) = rr::direct_reduction_digest(
                &VAKINT,
                &settings,
                &handle,
                &key,
                channel.inputs,
                &entry.channel.integrals,
            )
            .unwrap();
            assert_eq!(entry.channel.digest, digest, "{name}");
            assert_eq!(
                rr::native_terms_digest(&entry.channel.terms),
                digest,
                "{name}"
            );
            assert_eq!(bases.len(), entry.channel.terms.len(), "{name}");
            checked += 1;
        }
    }
    assert!(checked > 30, "{checked} channels");
    eprintln!("captured digests: {checked} channels");
}

#[test]
fn rustred_inputs_equal_sent_requests() {
    let mut requests = 0;
    let mut pairs = 0;
    for (name, settings, _, capture) in lowered_fixtures() {
        let inputs = capture.rustred_inputs(&VAKINT).unwrap();
        let expected = inputs
            .iter()
            .map(|channel| rr::request_input_digest(&channel.inputs))
            .collect::<Vec<_>>();
        // The inline key plan of every group sends exactly these requests ...
        let (inline, sent) = rr::record_sent_requests(|| {
            capture
                .groups()
                .values()
                .map(|group| inline_reduced(&VAKINT, &settings, &group.folded).map(|_| ()))
                .collect::<Result<Vec<_>, _>>()
        });
        if inline.is_ok() {
            assert_eq!(sent, expected, "{name}: the inline requests");
        } else {
            // A failed reduction stops after the request that failed.
            eprintln!("rustred_inputs {name}: the inline reduction fails");
            assert!(sent.len() <= expected.len(), "{name}");
            assert_eq!(
                sent[..],
                expected[..sent.len()],
                "{name}: the inline requests"
            );
        }
        // ... and so does stage d).
        let (staged, sent) = rr::record_sent_requests(|| {
            reduce(&VAKINT, &settings, &capture, &ReduceOptions::default())
        });
        if staged.is_ok() {
            assert_eq!(sent, expected, "{name}: the staged requests");
        }
        // The flat view's coefficients read back from their expressions in d.
        let handle = VAKINT.p_library().unwrap();
        let context = handle.library.coefficient_context();
        let AtomView::Var(d) = handle.dimension.as_view() else {
            panic!("the dimension is not a symbol: {}", handle.dimension);
        };
        let exact = settings
            .rustred_application_options
            .reduction_limits
            .exact_algebra;
        for channel in &inputs {
            for (_, _, coefficient) in &channel.inputs {
                let back = rr::d_coefficient(
                    context,
                    coefficient.to_expression().as_view(),
                    d.get_symbol(),
                    exact,
                )
                .unwrap();
                assert_eq!(&back, coefficient, "{name}");
            }
            pairs += channel.inputs.len();
        }
        requests += expected.len();
    }
    assert!(requests > 30, "{requests} requests");
    eprintln!("rustred_inputs: {requests} requests, {pairs} pairs");
}

/// The order through which the inline value of a capture is exact,
/// computed from its rows: `epsilon_terms − loops − 2` per channel, and the
/// remnant's order.
fn rows_bound(capture: &LoweredCapture) -> Option<i64> {
    capture
        .rows()
        .map(|row| match row.context.cut_loops {
            Some(cut) => row.epsilon_terms - i64::from(cut) - 2,
            None => row.epsilon_terms - row.loops as i64 - 2,
        })
        .chain(capture.remnant().exact_through)
        .min()
}

#[test]
fn staged_chain_d_e_equals_control() {
    let mut equal = 0;
    for (name, settings, input, capture) in lowered_fixtures() {
        let control = input.control(&settings);
        let bound = capture.exact_through_bound();
        assert_eq!(bound, rows_bound(&capture), "{name}");
        let staged = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).and_then(
            |(reduced, _)| {
                finalize(
                    &VAKINT,
                    &settings,
                    &reduced,
                    &FinalizeOptions::new(bound.unwrap_or(i64::MIN)),
                )
            },
        );
        if let Ok((series, _)) = &staged {
            assert_eq!(series.exact_through, bound.unwrap_or(i64::MAX), "{name}");
            // The series reads back from its Atom, and its digest is stable.
            let back = SeriesCapture::from_atom(
                series.header().clone(),
                &series.to_atom(),
                series.epsilon,
                series.exact_through,
            )
            .unwrap();
            assert_eq!(&back, series, "{name}");
            assert_eq!(back.digest(), series.digest(), "{name}");
            assert!(
                series
                    .coefficients
                    .iter()
                    .all(|coefficient| !coefficient.contains_symbol(series.epsilon)),
                "{name}: a coefficient depends on ε"
            );
        }
        if assert_same_outcome(&name, control, staged.map(|(series, _)| series.to_atom())) {
            equal += 1;
        }
    }
    assert!(equal > 40, "{equal} fixtures EQ");
    eprintln!("staged chain d) e): {equal} fixtures EQ");
}

#[test]
fn finalize_refuses_below_required_order() {
    let (_, settings, inputs, _) = direct_fixtures()
        .into_iter()
        .find(|(name, ..)| name == "mass scaling")
        .unwrap();
    let (capture, _) = lower(
        &VAKINT,
        &settings,
        StageInput::Direct(&inputs),
        &LowerOptions::default(),
    )
    .unwrap();
    let (reduced, _) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
    let exact_through = capture.exact_through_bound().unwrap();
    assert_eq!(
        exact_through,
        settings.number_of_terms_in_epsilon_expansion - 1 - 2
    );
    // Too deep a requirement: refused before any rendering or finalisation.
    let before = crate::timing::Snapshot::now();
    match finalize(
        &VAKINT,
        &settings,
        &reduced,
        &FinalizeOptions::new(exact_through + 1),
    ) {
        Err(StageError::DepthBelowRequired {
            required,
            exact_through: bound,
        }) => assert_eq!((required, bound), (exact_through + 1, exact_through)),
        other => panic!("{other:?}"),
    }
    assert_eq!(delta(&before), (0, 0.0), "the refused call finalised");
    // −1 (a counterterm bucket) and the captured order succeed and agree.
    let control = sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &inputs).unwrap());
    for required in [-1, exact_through] {
        let (series, stats) = finalize(
            &VAKINT,
            &settings,
            &reduced,
            &FinalizeOptions::new(required),
        )
        .unwrap();
        assert_eq_exact("required order", &control, &series.to_atom());
        assert_eq!(stats.required_order, required);
        assert_eq!(stats.exact_through, exact_through);
    }
    // AbsoluteOrder: below the required order or above the capture's bound
    // is invalid; a lower order equals the inline value at that depth.
    let mut below = FinalizeOptions::new(0);
    below.target = EpsilonTarget::AbsoluteOrder(-1);
    assert!(matches!(
        finalize(&VAKINT, &settings, &reduced, &below),
        Err(StageError::Invalid(_))
    ));
    let mut above = FinalizeOptions::new(-1);
    above.target = EpsilonTarget::AbsoluteOrder(exact_through + 1);
    assert!(matches!(
        finalize(&VAKINT, &settings, &reduced, &above),
        Err(StageError::Invalid(_))
    ));
    let mut lower_order = FinalizeOptions::new(-1);
    lower_order.target = EpsilonTarget::AbsoluteOrder(exact_through - 1);
    let (series, stats) = finalize(&VAKINT, &settings, &reduced, &lower_order).unwrap();
    assert_eq!(series.exact_through, exact_through - 1);
    assert_eq!(stats.exact_through, exact_through - 1);
    let shallower = VakintSettings {
        number_of_terms_in_epsilon_expansion: settings.number_of_terms_in_epsilon_expansion - 1,
        ..settings.clone()
    };
    let control = sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &shallower, &inputs).unwrap());
    assert_eq_exact("absolute order", &control, &series.to_atom());
    // The series operations: adding a series doubles it, truncation drops
    // the orders above.
    let mut doubled = series.clone();
    doubled.add(&series).unwrap();
    assert_eq_exact(
        "series add",
        &(series.to_atom() * Atom::num(2)),
        &doubled.to_atom(),
    );
    let truncated = series.truncated(series.valuation);
    assert_eq!(truncated.coefficients.len(), 1);
    assert_eq!(truncated.exact_through, series.valuation);
    // The numerical master mode is refused at e).
    let numerical = VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Numerical,
            },
        )]),
        ..settings.clone()
    };
    assert!(matches!(
        finalize(&VAKINT, &numerical, &reduced, &FinalizeOptions::new(-1)),
        Err(StageError::Precondition(_))
    ));
    // Settings with another normalisation are refused at d) and e).
    let other = VakintSettings {
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        ..settings.clone()
    };
    assert!(matches!(
        finalize(&VAKINT, &other, &reduced, &FinalizeOptions::new(-1)),
        Err(StageError::Incompatible {
            field: "normalization",
            ..
        })
    ));
    assert!(matches!(
        reduce(&VAKINT, &other, &capture, &ReduceOptions::default()),
        Err(StageError::Incompatible { .. })
    ));
}

#[test]
fn lifted_group_finalizes_with_cut_loops() {
    let mut lifted_fixtures = 0;
    for (name, settings, inputs, must) in direct_fixtures() {
        if !must {
            continue;
        }
        let (capture, _) = lower(
            &VAKINT,
            &settings,
            StageInput::Direct(&inputs),
            &LowerOptions::default(),
        )
        .unwrap();
        // One key-plan group whose channels share one loop count L.
        if capture.groups().len() != 1 || !capture.remnant().value.is_zero() {
            continue;
        }
        let (context, group) = capture.groups().iter().next().unwrap();
        let loops = group
            .folded
            .keys()
            .map(|channel| channel.loops)
            .collect::<BTreeSet<_>>();
        if loops.len() != 1 {
            continue;
        }
        let cut = *loops.first().unwrap();
        let control =
            sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &inputs).unwrap());
        let (reduced, _) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
        let mut lifted = context.clone();
        lifted.cut_loops = Some(cut as u32);
        lifted.validate().unwrap();
        let entries = reduced
            .entries()
            .iter()
            .cloned()
            .map(|mut entry| {
                entry.context = lifted.clone();
                entry
            })
            .collect::<Vec<_>>();
        let groups = reduced
            .groups()
            .values()
            .map(|group| (lifted.clone(), group.clone()))
            .collect();
        let relabelled = ReducedCapture::from_parts(
            reduced.header().clone(),
            entries,
            groups,
            reduced.remnant().clone(),
        );
        let (series, _) = finalize(
            &VAKINT,
            &settings,
            &relabelled,
            &FinalizeOptions::new(capture.exact_through_bound().unwrap()),
        )
        .unwrap();
        assert_eq_exact(&format!("lifted {name}"), &control, &series.to_atom());
        lifted_fixtures += 1;
    }
    assert!(lifted_fixtures >= 5, "{lifted_fixtures} fixtures");
}

#[test]
fn stage_stats_are_complete() {
    let mut fixtures = lowered_fixtures()
        .into_iter()
        .filter(|(name, ..)| name.contains("2713") || name.contains("two loops"))
        .collect::<Vec<_>>();
    assert_eq!(fixtures.len(), 2);
    for (name, settings, _, capture) in fixtures.drain(..) {
        let inputs = capture.rustred_inputs(&VAKINT).unwrap();
        let (reduced, stats) =
            reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
        let size = capture.size();
        assert_eq!(stats.contexts, size.contexts, "{name}");
        assert_eq!(stats.channels, size.channels, "{name}");
        assert_eq!(stats.requests, inputs.len(), "{name}: nonempty channels");
        assert_eq!(stats.requests, stats.per_request.len(), "{name}");
        assert_eq!(stats.requests, reduced.entries().len(), "{name}");
        assert_eq!(
            stats.empty_channels,
            stats.channels - stats.requests,
            "{name}"
        );
        assert_eq!(
            stats.input_pairs,
            inputs
                .iter()
                .map(|channel| channel.inputs.len())
                .sum::<usize>(),
            "{name}"
        );
        assert_eq!(
            stats.output_terms,
            reduced
                .entries()
                .iter()
                .map(|entry| entry.channel.terms.len())
                .sum::<usize>(),
            "{name}"
        );
        let contexts = capture.groups().keys().collect::<Vec<_>>();
        for (request, entry) in stats.per_request.iter().zip(reduced.entries()) {
            assert_eq!(request.digest, entry.channel.digest, "{name}");
            assert_eq!(contexts[request.context], &entry.context, "{name}");
            assert_eq!(
                (request.loops, request.scale_power, request.output_terms),
                (entry.loops, entry.scale_power, entry.channel.terms.len()),
                "{name}"
            );
            assert_eq!(
                request.nonzero_conditions,
                entry.channel.nonzero_conditions.len(),
                "{name}"
            );
            assert!(request.seconds > 0.0, "{name}: {request:?}");
        }
        assert_eq!(
            stats.remnant_dispositions,
            capture.remnant().dispositions.len(),
            "{name}"
        );
        assert!(stats.library_seconds > 0.0, "{name}: {stats:?}");
        let required = capture.exact_through_bound().unwrap() - 1;
        let (series, finalized) = finalize(
            &VAKINT,
            &settings,
            &reduced,
            &FinalizeOptions::new(required),
        )
        .unwrap();
        assert_eq!(finalized.contexts, reduced.groups().len(), "{name}");
        assert_eq!(finalized.contexts, capture.size().contexts, "{name}");
        assert_eq!(finalized.entries, reduced.entries().len(), "{name}");
        assert_eq!(finalized.exact_through, series.exact_through, "{name}");
        assert_eq!(finalized.required_order, required, "{name}");
        assert_eq!(
            finalized.remnant_dispositions,
            capture.remnant().dispositions.len(),
            "{name}"
        );
        assert!(finalized.finalize_calls > 0, "{name}");
        assert!(finalized.output_terms > 0, "{name}");
        for resources in [&stats.resources, &finalized.resources] {
            assert!(resources.wall_seconds > 0.0, "{name}: {resources:?}");
            if cfg!(target_os = "linux") {
                assert!(resources.thread_cpu_seconds.is_some(), "{resources:?}");
                assert!(resources.process_cpu_seconds.is_some(), "{resources:?}");
                assert!(resources.peak_rss_before_bytes.is_some(), "{resources:?}");
                assert!(resources.rss_after_bytes.is_some(), "{resources:?}");
            }
            // VmHWM is monotone unless something writes /proc/self/clear_refs:
            // other tests of this process do (refpath.rs, massive.rs), so a
            // lower peak after is accepted only together with the high-water
            // mark still at least the resident set.
            if resources.peak_rss_after_bytes < resources.peak_rss_before_bytes {
                eprintln!("stage stats {name}: VmHWM was reset during the call: {resources:?}");
                assert!(
                    resources.peak_rss_after_bytes >= resources.rss_after_bytes,
                    "{resources:?}"
                );
            }
        }
        // Both round-trip through JSON (compared as JSON values).
        let text = serde_json::to_string(&stats).unwrap();
        let back: ReduceStats = serde_json::from_str(&text).unwrap();
        assert_eq!(
            serde_json::to_value(&stats).unwrap(),
            serde_json::to_value(&back).unwrap()
        );
        let text = serde_json::to_string(&finalized).unwrap();
        let back: FinalizeStats = serde_json::from_str(&text).unwrap();
        assert_eq!(
            serde_json::to_value(&finalized).unwrap(),
            serde_json::to_value(&back).unwrap()
        );
        eprintln!(
            "stage stats {name}: reduce {} finalize {}",
            serde_json::to_string(&ReduceStats {
                per_request: stats.per_request.iter().take(1).cloned().collect(),
                ..stats.clone()
            })
            .unwrap(),
            serde_json::to_string(&finalized).unwrap()
        );
    }
}

// ================================================================ WP3

use super::codec;

/// The rows of a capture without their context, as comparable tuples.
type RowTuple = (usize, i64, Atom, Atom, u32, Vec<i64>, Rational);

fn row_tuples(capture: &LoweredCapture) -> Vec<RowTuple> {
    capture
        .rows()
        .map(|row| {
            (
                row.loops,
                row.scale_power,
                row.spectator.clone(),
                row.basis.clone(),
                row.presentation,
                row.powers.to_vec(),
                row.value.clone(),
            )
        })
        .collect()
}

fn written(capture: &LoweredCapture) -> Vec<u8> {
    let mut bytes = Vec::new();
    capture.write(&mut bytes).unwrap();
    bytes
}

fn read_back(bytes: &[u8]) -> Result<LoweredCapture, StageError> {
    LoweredCapture::read(&VAKINT, &mut &bytes[..])
}

fn lowered(settings: &VakintSettings, input: StageInput<'_>, origin: &str) -> LoweredCapture {
    lower(
        &VAKINT,
        settings,
        input,
        &LowerOptions {
            origin: origin.into(),
            ..LowerOptions::default()
        },
    )
    .unwrap()
    .0
}

/// The accounting batch of `staged_accounting_is_exact` (rows, a loop-free
/// remnant and certified zeros), with its settings.
fn accounting_batch() -> (VakintSettings, Vec<(MassiveClosure, Atom)>) {
    let c = closure(2, "1");
    (
        rustred(4, LoopNormalizationFactor::FMFTandMATAD),
        vec![
            (c.clone(), Atom::Zero),
            (
                c.clone(),
                parse("topo(prop(1,edge(1,2),k(1),0,1))*dot(k(1),k(1))"),
            ),
            (c.clone(), parse("dot(p(1),p(1))")),
            (c.clone(), parse(BUBBLE) * parse("dot(k(1),p(1))")),
            (c.clone(), parse(BUBBLE) + parse("dot(p(1),p(1))^2")),
        ],
    )
}

/// The series of `value`, truncated at `order` (EQ after truncation).
fn truncated_value(header: &StageHeader, value: &Atom, epsilon: Symbol, order: i64) -> Atom {
    SeriesCapture::from_atom(header.clone(), value, epsilon, order)
        .unwrap()
        .truncated(order)
        .to_atom()
}

/// `d) + e)` of a capture at its own bound, as a series.
fn chain(settings: &VakintSettings, capture: &LoweredCapture) -> Result<SeriesCapture, StageError> {
    let (reduced, _) = reduce(&VAKINT, settings, capture, &ReduceOptions::default())?;
    let options = FinalizeOptions::new(capture.exact_through_bound().unwrap_or(i64::MIN));
    Ok(finalize(&VAKINT, settings, &reduced, &options)?.0)
}

#[test]
fn lowered_round_trips_byte_for_byte() {
    let mut fixtures = lowered_fixtures()
        .into_iter()
        .map(|(name, _, _, capture)| (name, capture))
        .collect::<Vec<_>>();
    // A capture with remnant dispositions, an origin and provenance that
    // need escaping.
    let (settings, inputs) = accounting_batch();
    let (annotated, _) = lower(
        &VAKINT,
        &settings,
        StageInput::Closures(&inputs),
        &LowerOptions {
            origin: "graph=7\tterm=1\nnext \\ line".into(),
            provenance: [
                ("key=with\tescapes".to_owned(), "value;a=b\nc".to_owned()),
                ("graph".to_owned(), "7".to_owned()),
            ]
            .into(),
            ..LowerOptions::default()
        },
    )
    .unwrap();
    assert!(!annotated.remnant().dispositions.is_empty());
    fixtures.push(("annotated accounting batch".into(), annotated));
    let (mut rows, mut uncompressed, mut compressed) = (0, 0, 0);
    for (name, capture) in &fixtures {
        let bytes = written(capture);
        let back = read_back(&bytes).unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(back.fingerprint(), capture.fingerprint(), "{name}");
        assert_eq!(back.groups(), capture.groups(), "{name}");
        assert_eq!(back.remnant(), capture.remnant(), "{name}");
        assert_eq!(back.header(), capture.header(), "{name}");
        assert_eq!(written(&back), bytes, "{name}: a second write differs");
        assert_eq!(written(capture), bytes, "{name}: write is not stable");
        // The text twin.
        let text = capture.write_text();
        let twin = LoweredCapture::read_text(&VAKINT, &text)
            .unwrap_or_else(|error| panic!("{name} (text): {error}"));
        assert_eq!(twin.fingerprint(), capture.fingerprint(), "{name} (text)");
        assert_eq!(twin.groups(), capture.groups(), "{name} (text)");
        assert_eq!(twin.remnant(), capture.remnant(), "{name} (text)");
        assert_eq!(twin.header(), capture.header(), "{name} (text)");
        assert_eq!(
            twin.write_text(),
            text,
            "{name} (text): a second write differs"
        );
        // A4: measured bytes per row.
        let (body, deflated) = codec::body_sizes(&bytes);
        let size = capture.size();
        let per_row = |bytes: usize| bytes as f64 / size.rows.max(1) as f64;
        eprintln!(
            "A4 bytes per row {name}: rows {} body {body} B ({:.1} B/row) deflated {deflated} B ({:.1} B/row) file {} B",
            size.rows,
            per_row(body),
            per_row(deflated),
            bytes.len()
        );
        rows += size.rows;
        uncompressed += body;
        compressed += deflated;
    }
    eprintln!(
        "A4 bytes per row, all {} fixtures: rows {rows} body {uncompressed} B ({:.1} B/row) deflated {compressed} B ({:.1} B/row)",
        fixtures.len(),
        uncompressed as f64 / rows as f64,
        compressed as f64 / rows as f64
    );
    assert!(
        fixtures.len() > 40 && rows > 100,
        "{} fixtures, {rows} rows",
        fixtures.len()
    );
}

#[test]
fn reduced_round_trips() {
    let mut checked = 0;
    for (index, (name, settings, _, capture)) in lowered_fixtures().into_iter().enumerate() {
        let Ok((reduced, _)) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default())
        else {
            continue;
        };
        let mut bytes = Vec::new();
        reduced.write(&mut bytes).unwrap();
        let back = ReducedCapture::read(&VAKINT, &mut bytes.as_slice())
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(back.fingerprint(), reduced.fingerprint(), "{name}");
        assert_eq!(
            back.entries(),
            reduced.entries(),
            "{name}: native terminals"
        );
        assert_eq!(back.groups(), reduced.groups(), "{name}");
        assert_eq!(
            back.remnant(),
            reduced.remnant(),
            "{name}: remnant and dispositions"
        );
        assert_eq!(back.header(), reduced.header(), "{name}");
        assert_eq!(back.reduction, reduced.reduction, "{name}");
        let mut again = Vec::new();
        back.write(&mut again).unwrap();
        assert_eq!(again, bytes, "{name}: a second write differs");
        // The read capture finalises to the same series (every fifth fixture).
        if index % 5 == 0 {
            let options = FinalizeOptions::new(capture.exact_through_bound().unwrap_or(i64::MIN));
            let original = finalize(&VAKINT, &settings, &reduced, &options);
            let read = finalize(&VAKINT, &settings, &back, &options);
            match (original, read) {
                (Ok((original, _)), Ok((read, _))) => {
                    assert_eq_exact(&name, &original.to_atom(), &read.to_atom())
                }
                (Err(original), Err(read)) => {
                    assert_eq!(original.to_string(), read.to_string(), "{name}")
                }
                (original, read) => panic!("{name}: {original:?} versus {read:?}"),
            }
        }
        checked += 1;
    }
    assert!(checked > 40, "{checked} reduced captures");
    // RustRed's residual terminals with a retained refusal survive.
    let (engine, settings, folded) = retained_residual_fixture();
    let header = StageHeader::of(&engine, &settings).unwrap();
    let capture = LoweredCapture {
        header,
        groups: [(
            TerminalContext::closure(&closure(2, "1"), parse("p(1)")),
            LoweredGroup {
                epsilon_terms: 4,
                truncate: None,
                witnesses: Witnesses::new(),
                folded,
            },
        )]
        .into(),
        remnant: Remnant::default(),
    };
    let (reduced, _) = reduce(&engine, &settings, &capture, &ReduceOptions::default()).unwrap();
    assert_eq!(reduced.reduction, "uncovered=Retain onto_masters=true");
    let mut bytes = Vec::new();
    reduced.write(&mut bytes).unwrap();
    let back = ReducedCapture::read(&engine, &mut bytes.as_slice()).unwrap();
    assert_eq!(back.entries(), reduced.entries());
    assert!(
        back.entries()
            .iter()
            .any(|entry| entry.channel.terms.iter().any(|term| matches!(
                &term.terminal,
                ReducedTerminal::Residual {
                    retained: Some(_),
                    ..
                }
            )))
    );
    // Another library refuses it.
    assert!(matches!(
        ReducedCapture::read(&VAKINT, &mut bytes.as_slice()),
        Err(StageError::Incompatible {
            field: "library",
            ..
        })
    ));
    eprintln!("reduced round trips: {checked} captures and the retained residuals");
}

/// The lines of `bytes` (split at '\n') that differ from those of `other`.
fn differing_lines<'a>(bytes: &'a [u8], other: &[u8]) -> Vec<&'a [u8]> {
    let lines = bytes.split(|byte| *byte == b'\n').collect::<Vec<_>>();
    let others = other.split(|byte| *byte == b'\n').collect::<Vec<_>>();
    assert_eq!(lines.len(), others.len(), "different line counts");
    lines
        .into_iter()
        .zip(others)
        .filter(|(line, other)| line != other)
        .map(|(line, _)| line)
        .collect()
}

/// The sweep's route (` sweep=<policy>` at the end of the reduction line) is
/// recorded in the written line, not digested: the reduced fingerprint
/// leaves it out, on the first five fixtures that reduce.
#[test]
fn the_reduced_fingerprint_leaves_out_the_sweep_suffix() {
    let mut checked = 0;
    for (name, settings, _, capture) in lowered_fixtures() {
        if checked == 5 {
            break;
        }
        let Ok((reduced, _)) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default())
        else {
            continue;
        };
        let mut off_bytes = Vec::new();
        reduced.write(&mut off_bytes).unwrap();
        for suffix in [" sweep=WhenRefused", " sweep=Always"] {
            let mut on = reduced.clone();
            on.reduction = format!("{}{suffix}", reduced.reduction);
            let mut on_bytes = Vec::new();
            on.write(&mut on_bytes).unwrap();
            // the written capture keeps the line: it and the closing digest
            // differ, nothing else
            let differ = differing_lines(&on_bytes, &off_bytes);
            assert_eq!(differ.len(), 2, "{name}{suffix}");
            assert!(differ[0].starts_with(b"reduction "), "{name}{suffix}");
            assert!(differ[1].starts_with(b"digest blake3 "), "{name}{suffix}");
            let back = ReducedCapture::read(&VAKINT, &mut on_bytes.as_slice())
                .unwrap_or_else(|error| panic!("{name}{suffix}: {error}"));
            assert_eq!(back.reduction, on.reduction, "{name}{suffix}");
            assert!(back.reduction.ends_with(suffix), "{name}{suffix}");
            assert_eq!(on.fingerprint(), reduced.fingerprint(), "{name}{suffix}");
            assert_eq!(back.fingerprint(), reduced.fingerprint(), "{name}{suffix}");
        }
        checked += 1;
    }
    assert_eq!(checked, 5);
}

/// Reduced captures whose lines differ only in the sweep's route merge, in
/// either order, to the line of the stronger policy; another coverage line is
/// still refused.
#[test]
fn reduced_captures_differing_only_in_the_sweep_suffix_merge() {
    let off = lowered_fixtures()
        .into_iter()
        .find_map(|(_, settings, _, capture)| {
            reduce(&VAKINT, &settings, &capture, &ReduceOptions::default())
                .ok()
                .map(|(reduced, _)| reduced)
                .filter(|reduced| reduced.reduction.starts_with("uncovered=Reject"))
        })
        .expect("a fixture that reduces under Reject");
    let with = |suffix: &str| {
        let mut on = off.clone();
        on.reduction = format!("{}{suffix}", off.reduction);
        on
    };
    let (when, always) = (with(" sweep=WhenRefused"), with(" sweep=Always"));
    let merged = |left: &ReducedCapture, right: &ReducedCapture| {
        let mut merged = left.clone();
        merged.absorb(right.clone()).map(|()| merged)
    };
    let bytes = |capture: &ReducedCapture| {
        let mut bytes = Vec::new();
        capture.write(&mut bytes).unwrap();
        bytes
    };
    let off_when = merged(&off, &when).unwrap();
    let when_off = merged(&when, &off).unwrap();
    assert!(
        off_when.reduction.ends_with(" sweep=WhenRefused"),
        "{}",
        off_when.reduction
    );
    assert!(
        when_off.reduction.ends_with(" sweep=WhenRefused"),
        "{}",
        when_off.reduction
    );
    assert_eq!(bytes(&off_when), bytes(&when_off), "the order of the merge");
    let off_off = merged(&off, &off).unwrap();
    assert_eq!(off_when.fingerprint(), off_off.fingerprint());
    assert_eq!(when_off.fingerprint(), off_off.fingerprint());
    let when_always = merged(&when, &always).unwrap();
    let always_when = merged(&always, &when).unwrap();
    assert!(
        when_always.reduction.ends_with(" sweep=Always"),
        "{}",
        when_always.reduction
    );
    assert!(
        always_when.reduction.ends_with(" sweep=Always"),
        "{}",
        always_when.reduction
    );
    let mut retain = off.clone();
    retain.reduction = "uncovered=Retain onto_masters=true sweep=WhenRefused".into();
    assert!(
        off.reduction.starts_with("uncovered=Reject"),
        "{}",
        off.reduction
    );
    for (left, right) in [(&off, &retain), (&retain, &off)] {
        assert!(
            matches!(
                merged(left, right),
                Err(StageError::Incompatible {
                    field: "reduction",
                    ..
                })
            ),
            "{} + {}",
            left.reduction,
            right.reduction
        );
    }
}

/// Where `Off` reduces (under `Reject`), `WhenRefused` gives the same reduced
/// fingerprint, the same entries and the same series: the sweep runs only
/// where the tables refuse (every fifth fixture; every disagreement is listed
/// before the test fails).
#[test]
fn when_refused_and_off_give_the_same_reduced_fingerprint_where_off_reduces() {
    let mut checked = 0;
    let mut problems = Vec::new();
    for (index, (name, settings, _, capture)) in lowered_fixtures().into_iter().enumerate() {
        if index % 5 != 0 {
            continue;
        }
        let Ok((off, _)) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()) else {
            continue;
        };
        if off.reduction.starts_with("uncovered=Retain") {
            continue;
        }
        let mut when_settings = settings.clone();
        when_settings.rustred_p_sweep.policy = crate::RustRedPSweepPolicy::WhenRefused;
        checked += 1;
        let when = match reduce(&VAKINT, &when_settings, &capture, &ReduceOptions::default()) {
            Ok((when, _)) => when,
            Err(error) => {
                problems.push(format!("{name}: WhenRefused does not reduce: {error}"));
                continue;
            }
        };
        if when.reduction != format!("{} sweep=WhenRefused", off.reduction) {
            problems.push(format!(
                "{name}: line {:?} against {:?}",
                when.reduction, off.reduction
            ));
        }
        if when.fingerprint() != off.fingerprint() {
            problems.push(format!("{name}: fingerprints differ"));
        }
        if when.entries() != off.entries() {
            problems.push(format!("{name}: entries differ"));
        }
        let options = FinalizeOptions::new(capture.exact_through_bound().unwrap_or(i64::MIN));
        match (
            finalize(&VAKINT, &settings, &off, &options),
            finalize(&VAKINT, &when_settings, &when, &options),
        ) {
            (Ok((off, _)), Ok((when, _))) => {
                if off.digest() != when.digest() {
                    problems.push(format!("{name}: series digests differ"));
                }
            }
            (Err(off), Err(when)) => {
                if off.to_string() != when.to_string() {
                    problems.push(format!("{name}: finalize errors differ: {off} | {when}"));
                }
            }
            (off, when) => problems.push(format!(
                "{name}: finalize {} (Off) against {} (WhenRefused)",
                if off.is_ok() { "Ok" } else { "Err" },
                if when.is_ok() { "Ok" } else { "Err" }
            )),
        }
    }
    eprintln!(
        "T3D checked {checked} fixtures, {} problem(s)",
        problems.len()
    );
    for problem in &problems {
        eprintln!("T3D {problem}");
    }
    assert!(problems.is_empty(), "{problems:#?}");
    assert!(checked >= 5, "{checked} fixtures checked");
}

#[test]
fn series_round_trips() {
    let mut checked = 0;
    for (name, settings, _, capture) in lowered_fixtures().into_iter().step_by(3) {
        let Ok(series) = chain(&settings, &capture) else {
            continue;
        };
        for series in [
            series.clone(),
            SeriesCapture::from_atom(
                series.header().clone(),
                &series.to_atom(),
                series.epsilon,
                series.exact_through,
            )
            .unwrap(),
        ] {
            let text = series.write_text();
            let back =
                SeriesCapture::read_text(&text).unwrap_or_else(|error| panic!("{name}: {error}"));
            assert_eq!(back, series, "{name}");
            assert_eq!(back.digest(), series.digest(), "{name}");
            assert_eq!(back.required_order, series.required_order, "{name}");
            assert_eq!(back.master_mode, series.master_mode, "{name}");
            assert_eq!(back.write_text(), text, "{name}: a second write differs");
            assert_eq_exact(&name, &series.to_atom(), &back.to_atom());
            // A read series adds to a computed one.
            let mut doubled = back.clone();
            doubled.add(&series).unwrap();
            assert_eq_exact(
                &name,
                &(series.to_atom() * Atom::num(2)),
                &doubled.to_atom(),
            );
        }
        assert!(series.required_order.is_some() && series.master_mode.is_some());
        checked += 1;
    }
    assert!(checked > 10, "{checked} series");
    // A changed coefficient is refused.
    let (_, settings, _, capture) = lowered_fixtures().into_iter().next().unwrap();
    let text = chain(&settings, &capture).unwrap().write_text();
    let line = text
        .lines()
        .find(|line| line.starts_with("coeff "))
        .unwrap();
    let damaged_text = text.replace(line, &format!("{line}+1"));
    assert!(matches!(
        SeriesCapture::read_text(&damaged_text),
        Err(StageError::Damaged { .. })
    ));
}

#[test]
fn merge_is_additive_and_order_independent() {
    let mut merged_fixtures = 0;
    for (name, settings, boundary, _) in boundary_fixtures() {
        if boundary.patterns.len() < 2 {
            continue;
        }
        let half = boundary.patterns.len() / 2;
        let split = |patterns: &[BoundaryPattern]| {
            RemainderBoundary::new(
                boundary.label.clone(),
                boundary.momentum.clone(),
                boundary.mass_squared.clone(),
                boundary.routing.clone(),
                boundary.blocks.clone(),
                patterns.to_vec(),
            )
            .unwrap()
        };
        let (left, right) = (
            split(&boundary.patterns[..half]),
            split(&boundary.patterns[half..]),
        );
        let options = |origin: &str| LowerOptions {
            origin: origin.into(),
            ..LowerOptions::default()
        };
        let lower_one = |boundary: &RemainderBoundary, origin: &str| {
            lower(
                &VAKINT,
                &settings,
                StageInput::Boundary(boundary, BoundaryOptions::default()),
                &options(origin),
            )
            .map(|(capture, _)| capture)
        };
        let (Ok(left), Ok(right), Ok(whole)) = (
            lower_one(&left, "half=left"),
            lower_one(&right, "half=right"),
            lower_one(&boundary, "whole"),
        ) else {
            eprintln!("merge {name}: does not lower");
            continue;
        };
        let mut ab = left.clone();
        let report = ab.absorb(right.clone()).unwrap();
        let mut ba = right.clone();
        let reverse = ba.absorb(left.clone()).unwrap();
        assert_eq!(ab.fingerprint(), ba.fingerprint(), "{name}");
        assert_eq!(
            written(&ab),
            written(&ba),
            "{name}: the bytes depend on the order"
        );
        assert_eq!(
            ab.fingerprint(),
            whole.fingerprint(),
            "{name}: not additive"
        );
        assert_eq!(
            report.rows_in,
            left.size().rows + right.size().rows,
            "{name}"
        );
        assert_eq!(report.rows_out, ab.size().rows, "{name}");
        assert_eq!(
            (
                report.rows_in,
                report.rows_out,
                report.cancelled,
                report.depth_lowered
            ),
            (
                reverse.rows_in,
                reverse.rows_out,
                reverse.cancelled,
                reverse.depth_lowered
            ),
            "{name}"
        );
        assert_eq!(
            report.contexts_only_left, reverse.contexts_only_right,
            "{name}"
        );
        assert_eq!(ab.header().origin, "merged");
        // Absorbing an empty capture changes nothing.
        let empty = LoweredCapture {
            header: ab.header().clone(),
            groups: BTreeMap::new(),
            remnant: Remnant::default(),
        };
        let before = ab.fingerprint();
        ab.absorb(empty).unwrap();
        assert_eq!(ab.fingerprint(), before, "{name}");
        // merge_all agrees.
        let (all, _) = LoweredCapture::merge_all([left.clone(), right.clone()]).unwrap();
        assert_eq!(all.fingerprint(), before, "{name}");
        // The chain through a file: EQ the inline value of the whole.
        let read = read_back(&written(&ab)).unwrap();
        let control = boundary
            .evaluate_with_stats(&VAKINT, &settings, BoundaryOptions::default())
            .map(|(value, _)| value);
        let staged = chain(&settings, &read).map(|series| series.to_atom());
        assert_same_outcome(&name, control, staged);
        merged_fixtures += 1;
    }
    assert!(merged_fixtures > 10, "{merged_fixtures} split fixtures");
    // Incompatible headers are refused.
    let (settings, inputs) = accounting_batch();
    let mut capture = lowered(&settings, StageInput::Closures(&inputs), "a");
    let other = VakintSettings {
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        ..settings.clone()
    };
    let foreign = lowered(&other, StageInput::Closures(&inputs), "b");
    assert!(matches!(
        capture.absorb(foreign),
        Err(StageError::Incompatible {
            field: "normalization",
            ..
        })
    ));
}

#[test]
fn scaled_copies_cancel() {
    let (settings, inputs) = accounting_batch();
    let original = lowered(&settings, StageInput::Closures(&inputs), "graph=1");
    assert!(original.rows().next().is_some() && !original.remnant().value.is_zero());
    let mut x = original.clone();
    let mut half = original.clone();
    half.scale(&Rational::from((-1, 2))).unwrap();
    let first = x.absorb(half.clone()).unwrap();
    assert_eq!(first.cancelled, 0);
    let second = x.absorb(half).unwrap();
    assert_eq!(second.rows_out, 0);
    assert_eq!(
        second.cancelled,
        2 * original.size().rows - original.size().rows
    );
    assert!(x.rows().next().is_none(), "rows left");
    assert!(x.remnant().value.is_zero(), "remnant {}", x.remnant().value);
    assert!(x.is_empty());
    // Each of the three merged captures audits its own leaves (A6: one
    // record per leaf, counts equal to the Remnant records).
    let mut thrice = [
        original.remnant().dispositions.clone(),
        original.remnant().dispositions.clone(),
        original.remnant().dispositions.clone(),
    ]
    .concat();
    thrice.sort();
    assert_eq!(x.remnant().dispositions, thrice);
    for (reason, count) in &original.remnant().counts {
        assert_eq!(x.remnant().counts[reason], 3 * count, "{reason:?}");
    }
    // The empty merge writes and reads back.
    assert_eq!(
        read_back(&written(&x)).unwrap().fingerprint(),
        x.fingerprint()
    );
    // scale(0) empties the values and keeps the audit data.
    let mut zero = original.clone();
    zero.scale(&Rational::zero()).unwrap();
    assert!(zero.rows().next().is_none() && zero.remnant().value.is_zero());
    assert_eq!(zero.remnant().dispositions, original.remnant().dispositions);
    assert_eq!(zero.remnant().counts, original.remnant().counts);
    // scale(3/2) multiplies the value.
    let mut scaled = original.clone();
    scaled.scale(&Rational::from((3, 2))).unwrap();
    let control = sum(MassiveClosure::evaluate_batch(&VAKINT, &settings, &inputs).unwrap());
    assert_eq_exact(
        "scale 3/2",
        &(control * Atom::num(Rational::from((3, 2)))),
        &evaluate(&VAKINT, &settings, &scaled).unwrap(),
    );
}

/// `atom` with `p(1)` renamed to `p(2)`.
fn on_p2(atom: &Atom) -> Atom {
    atom.replace(parse("p(1)").to_pattern())
        .with(parse("p(2)").to_pattern())
}

#[test]
fn heads_renamed_merge() {
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let one = vec![
        (
            closure(3, "mass_squared"),
            direct(BUBBLE, "dot(k(1),p(1))^2", 1),
        ),
        (
            closure(2, "mass_squared"),
            direct(BUBBLE, "dot(p(1),p(1))", 1),
        ),
    ];
    let two = one
        .iter()
        .map(|(closure, input)| {
            (
                MassiveClosure {
                    momentum: on_p2(&closure.momentum),
                    ..closure.clone()
                },
                DirectClosureInput {
                    topology: on_p2(&input.topology),
                    routing: input
                        .routing
                        .iter()
                        .map(|(from, to)| (on_p2(from), on_p2(to)))
                        .collect(),
                    numerator: on_p2(&input.numerator),
                },
            )
        })
        .collect::<Vec<_>>();
    let control_one = sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &one).unwrap());
    let control_two = sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &two).unwrap());
    let expected = (&control_one
        + control_two
            .replace(parse("p(2)").to_pattern())
            .with(parse("p(1)").to_pattern()))
    .expand();
    let first = lowered(&settings, StageInput::Direct(&one), "graph=1");
    let mut second = lowered(&settings, StageInput::Direct(&two), "graph=2");
    assert!(
        second
            .groups()
            .keys()
            .all(|context| context.head == parse("p(2)"))
    );
    second.rename_head(&parse("p(2)"), &parse("p(1)")).unwrap();
    assert!(
        second
            .groups()
            .keys()
            .all(|context| context.head == parse("p(1)"))
    );
    let mut merged = first.clone();
    let report = merged.absorb(second).unwrap();
    assert_eq!(
        merged.size().contexts,
        first.size().contexts,
        "the contexts merge"
    );
    assert_eq!(report.contexts_only_right, 0);
    assert_eq_exact(
        "heads renamed",
        &expected,
        &chain(&settings, &merged).unwrap().to_atom(),
    );
    // Refused when the new head already occurs in a spectator or the remnant.
    let mut spectator = lowered(&settings, StageInput::Direct(&two), "graph=2");
    let (context, group) = spectator.groups.pop_first().unwrap();
    let folded = group
        .folded
        .into_iter()
        .map(|(channel, inputs)| {
            (
                Channel {
                    coefficient: &channel.coefficient * parse("dot(p(1),p(1))"),
                    ..channel
                },
                inputs,
            )
        })
        .collect();
    spectator
        .groups
        .insert(context, LoweredGroup { folded, ..group });
    assert!(matches!(
        spectator.rename_head(&parse("p(2)"), &parse("p(1)")),
        Err(StageError::Invalid(_))
    ));
    let mut remnant = lowered(&settings, StageInput::Direct(&two), "graph=2");
    remnant.remnant.value = parse("zeta(3)*dot(p(1),p(1))");
    assert!(matches!(
        remnant.rename_head(&parse("p(2)"), &parse("p(1)")),
        Err(StageError::Invalid(_))
    ));
}

#[test]
fn depth_min_on_merge() {
    let terms = 4;
    let shallow = rustred(terms, LoopNormalizationFactor::FMFTandMATAD);
    let deep = rustred(terms + 1, LoopNormalizationFactor::FMFTandMATAD);
    let input = vec![(
        closure(3, "mass_squared"),
        direct(BUBBLE, "dot(k(1),p(1))^2", 1),
    )];
    // The same context at two depths: the smaller one.
    let a = lowered(&shallow, StageInput::Direct(&input), "terms");
    let b = lowered(&deep, StageInput::Direct(&input), "terms+1");
    let mut merged = b.clone();
    let report = merged.absorb(a.clone()).unwrap();
    assert_eq!(report.depth_lowered, 1);
    assert_eq!(merged.size().contexts, 1);
    assert!(
        merged
            .groups()
            .values()
            .all(|group| group.epsilon_terms == terms)
    );
    let mut other_order = a.clone();
    assert_eq!(other_order.absorb(b.clone()).unwrap().depth_lowered, 1);
    assert_eq!(other_order.fingerprint(), merged.fingerprint());
    let series = chain(&shallow, &merged).unwrap();
    let bound = merged.exact_through_bound().unwrap();
    assert_eq!(series.exact_through, bound);
    let control = sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &shallow, &input).unwrap());
    assert_eq_exact(
        "depth min",
        &truncated_value(
            merged.header(),
            &(control * Atom::num(2)),
            series.epsilon,
            bound,
        ),
        &series.truncated(bound).to_atom(),
    );
    // Different contexts keep their own depths.
    let other = vec![(
        closure(2, "mass_squared"),
        direct(BUBBLE, "dot(k(1),p(1))^2", 1),
    )];
    let c = lowered(&deep, StageInput::Direct(&other), "other");
    let mut separate = a.clone();
    let report = separate.absorb(c).unwrap();
    assert_eq!(report.depth_lowered, 0);
    assert_eq!(
        separate
            .groups()
            .values()
            .map(|group| group.epsilon_terms)
            .collect::<BTreeSet<_>>(),
        [terms, terms + 1].into()
    );
    let control = (sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &shallow, &input).unwrap())
        + sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &deep, &other).unwrap()))
    .expand();
    assert_eq_exact(
        "own depths",
        &control,
        &evaluate(&VAKINT, &shallow, &separate).unwrap(),
    );
    // A required order above the bound.
    let (reduced, _) = reduce(&VAKINT, &shallow, &separate, &ReduceOptions::default()).unwrap();
    let bound = separate.exact_through_bound().unwrap();
    assert!(matches!(
        finalize(&VAKINT, &shallow, &reduced, &FinalizeOptions::new(bound + 1)),
        Err(StageError::DepthBelowRequired { required, exact_through }) if required == bound + 1 && exact_through == bound
    ));
}

#[test]
fn equal_keys_different_closing_powers_stay_separate() {
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let input = direct(BUBBLE, "dot(k(1),p(1))^2", 1);
    let one = vec![(closure(1, "mass_squared"), input.clone())];
    let two = vec![(closure(2, "mass_squared"), input)];
    let first = lowered(&settings, StageInput::Direct(&one), "power=1");
    let second = lowered(&settings, StageInput::Direct(&two), "power=2");
    assert!(!row_tuples(&first).is_empty());
    assert_eq!(
        row_tuples(&first),
        row_tuples(&second),
        "the rows differ beyond the context"
    );
    assert_ne!(first.groups().keys().next(), second.groups().keys().next());
    let (merged, _) = LoweredCapture::merge_all([first.clone(), second.clone()]).unwrap();
    assert_eq!(merged.size().contexts, 2);
    let channels = first.rustred_inputs(&VAKINT).unwrap().len();
    let (_, stats) = reduce(&VAKINT, &settings, &merged, &ReduceOptions::default()).unwrap();
    assert_eq!(stats.requests, 2 * channels);
    let control = (sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &one).unwrap())
        + sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &two).unwrap()))
    .expand();
    let bucket = reduce_and_finalize_bucket(
        &VAKINT,
        &settings,
        [Ok(first.clone()), Ok(second.clone())],
        &ReduceOptions::default(),
        &FinalizeOptions::new(merged.exact_through_bound().unwrap()),
    )
    .unwrap();
    assert_eq_exact("closing powers apart", &control, &bucket.series.to_atom());
    assert_eq!(bucket.stats.reduce.requests, 2 * channels);
    assert_eq!(bucket.stats.captures, 2);
    // The naive merge across contexts: one map, finalised with power 1.
    let mut naive = first.groups().values().next().unwrap().folded.clone();
    super::super::massive::absorb_folded(
        &mut naive,
        second.groups().values().next().unwrap().folded.clone(),
    );
    let naive = LoweredClosure::from_parts(closure(1, "mass_squared"), parse("p(1)"), naive)
        .evaluate(&VAKINT, &settings)
        .unwrap();
    assert!(
        !(&naive - &control).expand().is_zero(),
        "the naive cross-context merge gives the right value: the test proves nothing"
    );
    eprintln!("closing powers: {channels} channels, naive {naive}, buckets {control}");
}

/// The symbols of `names`.
fn symbols(names: &[&str]) -> Vec<Symbol> {
    names
        .iter()
        .map(|name| match parse(name).as_view() {
            AtomView::Var(var) => var.get_symbol(),
            other => panic!("{other} is no symbol"),
        })
        .collect()
}

/// The summands of the expanded `value` by their monomial in `symbols`.
fn by_monomial(value: &Atom, symbols: &[Symbol]) -> BTreeMap<Vec<i32>, Atom> {
    let value = value.expand();
    let mut parts = BTreeMap::<Vec<i32>, Atom>::new();
    let summands = match value.as_view() {
        AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect(),
        _ if value.is_zero() => Vec::new(),
        _ => vec![value.clone()],
    };
    for summand in summands {
        let (exponents, rest) = split_monomial(&summand, symbols, &[]).unwrap();
        *parts.entry(exponents).or_insert(Atom::Zero) += rest;
    }
    parts
        .into_iter()
        .map(|(key, value)| (key, value.expand()))
        .collect()
}

#[test]
fn partition_spectators_is_exact_for_polynomial_colour() {
    let colour = parse("(C_A+2*n_f*T_F)^2");
    let sigma = symbols(&["C_A", "n_f", "T_F"]);
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let graph_one = vec![
        (
            closure(2, "1"),
            parse(BUBBLE) * parse("dot(k(1),p(1))") * &colour,
        ),
        (
            closure(1, "mUV^2"),
            parse(KITE) * parse("dot(k(1),k(2))") * &colour + parse(BUBBLE) * parse("ε") * &colour,
        ),
        // A loop-free term (remnant) with C_A.
        (closure(2, "1"), parse("C_A^2*dot(p(1),p(1))")),
    ];
    let graph_two = vec![
        (
            closure(3, "1"),
            parse(BUBBLE) * parse("dot(k(1),p(1))^2") * &colour,
        ),
        (closure(2, "1"), parse("n_f^2*T_F^2*dot(p(1),p(1))^2")),
    ];
    let mut merged_parts = BTreeMap::<Vec<i32>, LoweredCapture>::new();
    let mut controls = Atom::Zero;
    for (graph, inputs) in [("one", &graph_one), ("two", &graph_two)] {
        let control = sum(MassiveClosure::evaluate_batch(&VAKINT, &settings, inputs).unwrap());
        let whole = lowered(&settings, StageInput::Closures(inputs), graph);
        assert!(!whole.remnant().value.is_zero(), "{graph}: no remnant");
        let value = evaluate(&VAKINT, &settings, &whole).unwrap();
        assert_eq_exact(&format!("{graph}: whole"), &control, &value);
        let parts = whole.clone().partition_spectators(&sigma).unwrap();
        let exponents = parts
            .iter()
            .map(|part| part.exponents.clone())
            .collect::<Vec<_>>();
        assert_eq!(
            exponents,
            vec![vec![0, 2, 2], vec![1, 1, 1], vec![2, 0, 0]],
            "{graph}: the parts"
        );
        let mut recombined = Atom::Zero;
        for part in &parts {
            for row in part.capture.rows() {
                assert!(
                    sigma
                        .iter()
                        .all(|symbol| !row.spectator.contains_symbol(*symbol)),
                    "{graph}: {}",
                    row.spectator
                );
            }
            assert!(
                sigma
                    .iter()
                    .all(|symbol| !part.capture.remnant().value.contains_symbol(*symbol)),
                "{graph}: remnant"
            );
            assert_eq!(
                part.capture.remnant().dispositions,
                whole.remnant().dispositions
            );
            recombined += &part.monomial * evaluate(&VAKINT, &settings, &part.capture).unwrap();
        }
        assert_eq_exact(&format!("{graph}: Σ monomial · part"), &value, &recombined);
        for part in parts {
            match merged_parts.entry(part.exponents) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(part.capture);
                }
                std::collections::btree_map::Entry::Occupied(mut entry) => {
                    entry.get_mut().absorb(part.capture).unwrap();
                }
            }
        }
        controls += control;
    }
    // Per monomial: the merged parts of both graphs EQ the controls' parts.
    let expected = by_monomial(&controls, &sigma);
    assert_eq!(
        expected.keys().collect::<Vec<_>>(),
        merged_parts.keys().collect::<Vec<_>>()
    );
    for (exponents, capture) in &merged_parts {
        assert_eq_exact(
            &format!("monomial {exponents:?}"),
            &expected[exponents],
            &evaluate(&VAKINT, &settings, capture).unwrap(),
        );
    }
}

#[test]
fn partition_refuses_non_polynomial_symbols() {
    let sigma = symbols(&["C_A", "n_f", "T_F"]);
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let input = vec![(closure(2, "1"), direct(BUBBLE, "dot(k(1),p(1))^2", 1))];
    let capture = lowered(&settings, StageInput::Direct(&input), "x");
    let with_spectator = |factor: &str| {
        let mut capture = capture.clone();
        for group in capture.groups.values_mut() {
            group.folded = std::mem::take(&mut group.folded)
                .into_iter()
                .map(|(channel, inputs)| {
                    (
                        Channel {
                            coefficient: &channel.coefficient * parse(factor),
                            ..channel
                        },
                        inputs,
                    )
                })
                .collect();
        }
        capture
    };
    for factor in [
        "1/C_A",
        "zeta(3)*f(C_A)",
        "1/(C_A+n_f)",
        "C_A^(1/2)",
        "exp(n_f)",
    ] {
        match with_spectator(factor).partition_spectators(&sigma) {
            Err(StageError::Invalid(message)) => {
                assert!(
                    message.contains("C_A") || message.contains("n_f"),
                    "{factor}: {message}"
                );
                eprintln!("partition refuses {factor}: {message}");
            }
            other => panic!("{factor}: {other:?}"),
        }
    }
    // A remnant with a non-polynomial occurrence.
    let mut remnant = capture.clone();
    remnant.remnant.value = parse("log(C_A)*zeta(3)");
    assert!(matches!(
        remnant.partition_spectators(&sigma),
        Err(StageError::Invalid(message)) if message.contains("C_A")
    ));
    // A closing mass with C_A.
    let massive = vec![(
        closure(2, "C_A*mUV^2"),
        direct(BUBBLE, "dot(k(1),p(1))^2", 1),
    )];
    let capture = lowered(&settings, StageInput::Direct(&massive), "mass");
    match capture.partition_spectators(&sigma) {
        Err(StageError::Invalid(message)) => assert!(message.contains("C_A"), "{message}"),
        other => panic!("closing mass: {other:?}"),
    }
    // A polynomial spectator is accepted (control of the refusals above).
    assert!(
        with_spectator("C_A^2*n_f")
            .partition_spectators(&sigma)
            .is_ok()
    );
    // lane-five2 (five-loop B, four-loop holes: d44/N_A): a DECLARED denominator symbol may carry a negative
    // integer exponent, which is part of the part's monomial; undeclared it is still refused (above), and a
    // non-integer power of a declared one is refused too.
    let c_a = sigma[0];
    for (factor, monomial) in [("n_f/C_A", "n_f*C_A^-1"), ("C_A^-2*T_F", "C_A^-2*T_F"), ("C_A^2*n_f", "C_A^2*n_f")] {
        let parts = with_spectator(factor).partition_spectators_with_denominators(&sigma, &[c_a]).unwrap();
        assert_eq!(parts.len(), 1, "{factor}");
        assert_eq!(parts[0].monomial, parse(monomial), "{factor}");
        assert!(parts[0].exponents.iter().zip(&sigma).all(|(e, s)| *e >= 0 || *s == c_a), "{factor}");
    }
    assert!(matches!(
        with_spectator("C_A^(-1/2)").partition_spectators_with_denominators(&sigma, &[c_a]),
        Err(StageError::Invalid(message)) if message.contains("C_A")
    ));
    assert!(matches!(
        with_spectator("1/T_F").partition_spectators_with_denominators(&sigma, &[c_a]),
        Err(StageError::Invalid(message)) if message.contains("T_F")
    ));
}

#[test]
fn damaged_captures_are_refused() {
    let (settings, inputs) = accounting_batch();
    let capture = lowered(&settings, StageInput::Closures(&inputs), "graph=d");
    assert!(capture.remnant().dispositions.len() >= 2);
    let bytes = written(&capture);
    let is_damaged = |result: Result<LoweredCapture, StageError>, what: &str| match result {
        Err(StageError::Damaged { location, detail }) => {
            eprintln!("damaged {what}: {location}: {detail}");
        }
        other => panic!("{what}: {other:?}"),
    };
    // One flipped body byte.
    let (header, body) = codec::split_lowered(&bytes);
    let offset = header.len()
        + bytes[header.len()..]
            .iter()
            .position(|b| *b == b'\n')
            .unwrap()
        + 1;
    let (_, compressed) = codec::body_sizes(&bytes);
    for position in [offset, offset + 1, offset + compressed / 2] {
        let mut flipped = bytes.clone();
        flipped[position] ^= 0x10;
        is_damaged(read_back(&flipped), "flipped body byte");
    }
    // The last compressed byte may end in the padding bits of the final
    // deflate block: a flip there either is refused or decodes to the very
    // same body (the digest covers the uncompressed body).
    for mask in [0x01, 0x10, 0x80] {
        let mut flipped = bytes.clone();
        flipped[offset + compressed - 1] ^= mask;
        match read_back(&flipped) {
            Err(StageError::Damaged { .. }) => {}
            Ok(read) => {
                assert_eq!(read.fingerprint(), capture.fingerprint());
                assert_eq!(written(&read), bytes, "a padding flip changed the data");
            }
            Err(other) => panic!("last byte flip {mask:#x}: {other:?}"),
        }
    }
    // Header lines.
    let replace = |from: &str, to: &str| {
        let text = String::from_utf8_lossy(&bytes[..offset]).into_owned();
        let line = text
            .lines()
            .find(|line| line.starts_with(from))
            .unwrap()
            .to_owned();
        let to = if to.is_empty() {
            String::new()
        } else {
            format!("{to}\n")
        };
        let mut changed = text.replacen(&format!("{line}\n"), &to, 1).into_bytes();
        changed.extend_from_slice(&bytes[offset..]);
        changed
    };
    assert!(matches!(
        read_back(&replace("library ", "library p-library:scope=1-3:other")),
        Err(StageError::Incompatible {
            field: "library",
            ..
        })
    ));
    assert!(matches!(
        read_back(&replace("families ", "families 0000")),
        Err(StageError::Incompatible {
            field: "families",
            ..
        })
    ));
    is_damaged(
        read_back(&replace(
            "semantics ",
            "semantics vakint.p-stages.semantics.0",
        )),
        "semantics",
    );
    is_damaged(
        read_back(&replace("schema ", "schema vakint.p-lowered.v0")),
        "schema",
    );
    is_damaged(read_back(&replace("fold ", "")), "missing key");
    is_damaged(
        read_back(&replace("origin ", "origin changed")),
        "digest over the header",
    );
    // Body sections, resealed with a valid digest.
    let reseal =
        |header: &str, body: &codec::LoweredBody| codec::seal_lowered_for_tests(header, body);
    assert_eq!(
        reseal(&header, &body),
        bytes,
        "the test reseal is not the writer's"
    );
    let changed = |change: &dyn Fn(&mut codec::LoweredBody)| {
        let mut body = body.clone();
        change(&mut body);
        read_back(&reseal(&header, &body))
    };
    is_damaged(
        changed(&|body| body.contexts[0].head = 99_999),
        "atom id out of range",
    );
    is_damaged(
        changed(&|body| body.channels[0].context = 77),
        "context id out of range",
    );
    is_damaged(
        changed(&|body| body.blocks[0].channel = 77),
        "channel id out of range",
    );
    is_damaged(
        changed(&|body| body.presentations[0].1 = (body.presentations[0].1 + 1) % 80),
        "foreign family",
    );
    is_damaged(
        changed(&|body| body.presentations[0].0 += 100_000),
        "foreign presentation",
    );
    is_damaged(
        changed(&|body| {
            body.contexts[0].extra = 1;
            body.contexts[0].cut = -1;
        }),
        "context invariant",
    );
    is_damaged(changed(&|body| body.basis_d[0].1 = "7".into()), "d-form");
    is_damaged(
        changed(&|body| {
            let basis = body.atoms.len() as u64;
            body.atoms.push("vakint::f(vakint::ε)".into());
            body.basis_d.push((basis, "1".into()));
            body.blocks[0].basis = basis;
        }),
        "non-ε basis",
    );
    is_damaged(
        changed(&|body| body.blocks[0].rows[0].1 = Rational::zero()),
        "zero row",
    );
    is_damaged(
        changed(&|body| {
            let block = body.blocks[0].clone();
            body.blocks.push(block);
        }),
        "repeated row",
    );
    is_damaged(
        changed(&|body| body.dispositions[0].outcome = 7),
        "unknown outcome code",
    );
    is_damaged(
        changed(&|body| body.dispositions[0].reason = 9),
        "unknown reason code",
    );
    is_damaged(
        changed(&|body| body.dispositions.swap(0, 1)),
        "unsorted dispositions",
    );
    is_damaged(
        changed(&|body| {
            let leaf = body.dispositions[0].clone();
            body.dispositions.insert(0, leaf);
        }),
        "repeated disposition",
    );
    is_damaged(
        changed(&|body| body.remnant_counts.push((9, 1))),
        "unknown remnant reason",
    );
    is_damaged(
        changed(&|body| body.tensors.push((0, "tensor".into()))),
        "nonempty tensors section",
    );
    // A counts line that disagrees with the body.
    let counted = header.replacen("rows=", "rows=1", 1);
    is_damaged(read_back(&reseal(&counted, &body)), "counts");
    // The text twin.
    let text = capture.write_text();
    let row = text.lines().find(|line| line.starts_with("row\t")).unwrap();
    let mut fields = row.split('\t').map(str::to_owned).collect::<Vec<_>>();
    fields[1] = "42".into();
    let changed_text = text.replacen(row, &fields.join("\t"), 1);
    is_damaged(
        LoweredCapture::read_text(&VAKINT, &changed_text),
        "text: digest",
    );
    // Reduced and series captures.
    let (reduced, _) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
    let mut reduced_bytes = Vec::new();
    reduced.write(&mut reduced_bytes).unwrap();
    let start = reduced_bytes
        .windows(13)
        .position(|window| window == b"body deflate ")
        .unwrap();
    let start = start
        + reduced_bytes[start..]
            .iter()
            .position(|b| *b == b'\n')
            .unwrap()
        + 1;
    let mut flipped = reduced_bytes.clone();
    flipped[start + 3] ^= 0x01;
    assert!(matches!(
        ReducedCapture::read(&VAKINT, &mut flipped.as_slice()),
        Err(StageError::Damaged { .. })
    ));
    // The preconditions of the staged path.
    assert!(matches!(
        check_staged(&settings, FoldMode::Basis, "direct", false),
        Err(StageError::Precondition(_))
    ));
    assert!(matches!(
        check_staged(&settings, FoldMode::Coefficient, "legacy", false),
        Err(StageError::Precondition(_))
    ));
    assert!(matches!(
        check_staged(&settings, FoldMode::Coefficient, "direct", true),
        Err(StageError::Precondition(_))
    ));
}

#[test]
fn bucket_directory_job() {
    let base = rustred(4, LoopNormalizationFactor::MSbar);
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let (_, direct_settings, direct_inputs, _) = direct_fixtures()
        .into_iter()
        .find(|(name, ..)| name == "mass scaling")
        .unwrap();
    assert_eq!(
        direct_settings.integral_normalization_factor,
        settings.integral_normalization_factor
    );
    let (_, boundary_settings, boundary, _) = boundary_fixtures()
        .into_iter()
        .find(|(name, ..)| name.starts_with(":1583"))
        .unwrap();
    assert_eq!(
        boundary_settings.number_of_terms_in_epsilon_expansion,
        settings.number_of_terms_in_epsilon_expansion
    );
    let direct_capture = lowered(&settings, StageInput::Direct(&direct_inputs), "direct");
    let boundary_capture = lowered(
        &settings,
        StageInput::Boundary(&boundary, BoundaryOptions::default()),
        "boundary",
    );
    let control =
        (sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &direct_inputs).unwrap())
            + boundary
                .evaluate_with_stats(&VAKINT, &settings, BoundaryOptions::default())
                .unwrap()
                .0)
            .expand();
    let directory = tempfile::tempdir().unwrap();
    let input = directory.path().join("in");
    let output = directory.path().join("out");
    std::fs::create_dir_all(&input).unwrap();
    for (name, capture) in [
        ("a-direct", &direct_capture),
        ("b-boundary", &boundary_capture),
    ] {
        std::fs::write(input.join(format!("{name}.lowered.vks")), written(capture)).unwrap();
    }
    // Not a capture file: ignored.
    std::fs::write(input.join("notes.txt"), "not a capture").unwrap();
    let (merged, _) =
        LoweredCapture::merge_all([direct_capture.clone(), boundary_capture.clone()]).unwrap();
    let bound = merged.exact_through_bound().unwrap();
    let finalize_options = FinalizeOptions::new(bound);
    let stats = run_bucket_directory(
        &VAKINT,
        &base,
        &input,
        &output,
        "bucket",
        &ReduceOptions::default(),
        &finalize_options,
    )
    .unwrap();
    let series_text = std::fs::read_to_string(output.join("bucket.current/bucket.series.txt")).unwrap();
    let series = SeriesCapture::read_text(&series_text).unwrap();
    assert_eq!(series.exact_through, bound);
    assert_eq_exact(
        "bucket directory",
        &truncated_value(merged.header(), &control, series.epsilon, bound),
        &series.truncated(bound).to_atom(),
    );
    let in_memory = reduce_and_finalize_bucket(
        &VAKINT,
        &settings,
        [Ok(direct_capture.clone()), Ok(boundary_capture.clone())],
        &ReduceOptions::default(),
        &finalize_options,
    )
    .unwrap();
    let reduced = ReducedCapture::read(
        &VAKINT,
        &mut std::fs::File::open(output.join("bucket.current/bucket.reduced.vks")).unwrap(),
    )
    .unwrap();
    assert_eq!(reduced.fingerprint(), in_memory.reduced.fingerprint());
    assert_eq!(stats.reduced_fingerprint, reduced.fingerprint());
    assert_eq!(stats.series_digest, series.digest());
    assert_eq!(in_memory.series.digest(), series.digest());
    let json = std::fs::read_to_string(output.join("bucket.current/bucket.stats.json")).unwrap();
    let parsed: BucketStats = serde_json::from_str(&json).unwrap();
    assert_eq!(parsed.schema, "vakint.p-stage-stats.v1");
    assert_eq!(parsed.captures, 2);
    assert_eq!(parsed.lowered, merged.size());
    assert_eq!(
        parsed.merge.rows_in,
        direct_capture.size().rows + boundary_capture.size().rows
    );
    let value: serde_json::Value = serde_json::from_str(&json).unwrap();
    let keys = value
        .as_object()
        .unwrap()
        .keys()
        .cloned()
        .collect::<BTreeSet<_>>();
    let expected = [
        "schema",
        "captures",
        "merge",
        "merge_resources",
        "lowered",
        "reduce",
        "finalize",
        "resources",
        "reduced_fingerprint",
        "series_digest",
    ]
    .into_iter()
    .map(str::to_owned)
    .collect::<BTreeSet<_>>();
    assert_eq!(keys, expected);
    for (section, fields) in [
        (
            "merge",
            &[
                "rows_in",
                "rows_out",
                "cancelled",
                "depth_lowered",
                "contexts_only_left",
                "contexts_only_right",
            ][..],
        ),
        (
            "resources",
            &[
                "wall_seconds",
                "thread_cpu_seconds",
                "process_cpu_seconds",
                "peak_rss_before_bytes",
                "peak_rss_after_bytes",
                "rss_after_bytes",
            ][..],
        ),
        (
            "reduce",
            &[
                "resources",
                "contexts",
                "channels",
                "empty_channels",
                "requests",
                "input_pairs",
                "output_terms",
                "prepare_seconds",
                "library_seconds",
                "remnant_dispositions",
                "per_request",
            ][..],
        ),
        (
            "finalize",
            &[
                "resources",
                "contexts",
                "entries",
                "finalize_calls",
                "output_terms",
                "remnant_dispositions",
                "exact_through",
                "required_order",
                "render_seconds",
            ][..],
        ),
    ] {
        for field in fields {
            assert!(
                value[section].get(field).is_some(),
                "{section}.{field} missing"
            );
        }
    }
    // One generation and its pointer (external review 3, finding 7).
    let mut files = std::fs::read_dir(output.join("bucket.current"))
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .collect::<Vec<_>>();
    files.sort();
    assert_eq!(
        files,
        [
            "bucket.receipt.json",
            "bucket.reduced.vks",
            "bucket.series.txt",
            "bucket.stats.json"
        ]
    );
    let generation = std::fs::read_link(output.join("bucket.current")).unwrap();
    let mut entries = std::fs::read_dir(&output)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .collect::<Vec<_>>();
    entries.sort();
    assert_eq!(
        entries,
        [
            "bucket.current".to_owned(),
            generation.to_string_lossy().into_owned()
        ]
    );
    // An empty directory, and a required order above the bound: refused,
    // nothing written.
    let empty = directory.path().join("empty");
    std::fs::create_dir_all(&empty).unwrap();
    let nothing = directory.path().join("nothing");
    assert!(matches!(
        run_bucket_directory(&VAKINT, &base, &empty, &nothing, "bucket", &ReduceOptions::default(), &finalize_options),
        Err(StageError::Invalid(message)) if message.contains("empty bucket")
    ));
    assert!(matches!(
        run_bucket_directory(
            &VAKINT,
            &base,
            &input,
            &nothing,
            "bucket",
            &ReduceOptions::default(),
            &FinalizeOptions::new(bound + 1)
        ),
        Err(StageError::DepthBelowRequired { .. })
    ));
    assert!(
        !nothing.exists(),
        "a refused job wrote {}",
        nothing.display()
    );
    assert!(matches!(
        reduce_and_finalize_bucket(&VAKINT, &settings, std::iter::empty(), &ReduceOptions::default(), &finalize_options),
        Err(StageError::Invalid(message)) if message == "invalid stage input: empty bucket" || message == "empty bucket"
    ));
    eprintln!("bucket stats: {json}");
}

// ================================================================ S1 (sink lane)
//
// The three tests of work package S1 of the terminal sink design
// (`lane-sink/SINK-DESIGN.md` §9): the sink renames the root external
// `p(x0)` and then the closing head to reserved labels before it merges the
// captures of different graphs; stage e) of a bucket finalises at an
// absolute order (−1), whatever depth the captures were lowered at; and a
// one-loop tree-cut closure ("K1": no loop left, so vakint finalises it at
// once) travels through the bucket as a `Remnant(Local)`.

/// The sink's reserved labels (`canonical_head()`, `canonical_external()`).
const SINK_HEAD: &str = "p(9001)";
const SINK_EXTERNAL: &str = "p(9002)";

/// `atom` with `from` replaced by `to` (momentum labels).
fn relabel(atom: &Atom, from: &str, to: &str) -> Atom {
    atom.replace(parse(from).to_pattern())
        .with(parse(to).to_pattern())
}

/// A one-loop direct input closed on `head`: the bubble and the identity
/// routing of `k(1)` and of the head, written on `p(1)` and relabelled.
fn direct_on(head: &str, numerator: &str, power: i64) -> (MassiveClosure, DirectClosureInput) {
    let on = |atom: &Atom| relabel(atom, "p(1)", head);
    let (closure, input) = (closure(power, "mass_squared"), direct(BUBBLE, "1", 1));
    (
        MassiveClosure {
            momentum: on(&closure.momentum),
            ..closure
        },
        DirectClosureInput {
            topology: on(&input.topology),
            routing: input
                .routing
                .iter()
                .map(|(from, to)| (on(from), on(to)))
                .collect(),
            numerator: parse(numerator),
        },
    )
}

/// Every `p(·)` of `atom`.
fn momenta(atom: AtomView) -> BTreeSet<Atom> {
    let mut found = BTreeSet::new();
    atom.visitor(&mut |part| {
        if let AtomView::Fun(function) = part
            && function.get_symbol() == S.p
        {
            found.insert(part.to_owned());
            return false;
        }
        true
    });
    found
}

/// Every `p(·)` of the contexts, channel spectators and remnant of `capture`.
fn capture_momenta(capture: &LoweredCapture) -> BTreeSet<Atom> {
    let mut found = momenta(capture.remnant().value.as_view());
    for context in capture.groups().keys() {
        found.extend(context_atoms(context).into_iter().flat_map(|atom| momenta(atom.as_view())));
    }
    for row in capture.rows() {
        found.extend(momenta(row.spectator.as_view()));
    }
    found
}

#[test]
fn rename_head_external_then_head_merges_two_graphs_exactly() {
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    // Graph 1: closed on p(1), its root external p(2) a spectator.
    let one = vec![direct_on("p(1)", "dot(k(1),p(1))^2*dot(p(2),p(2))", 3)];
    // Graph 2: closed on p(3), external p(4). Its first term is graph 1's
    // channel after the renames (rows must add), the second a new channel
    // (another power of the external in the spectator). A spectator that
    // mixes head and external, `dot(p(3),p(4))`, is refused by the inline
    // closure itself ("scalar dependence on the hard momentum").
    let two = vec![direct_on(
        "p(3)",
        "3*dot(k(1),p(3))^2*dot(p(4),p(4))+dot(k(1),p(3))*dot(p(4),p(4))^2",
        3,
    )];
    let canonical = |value: &Atom, head: &str, external: &str| {
        relabel(&relabel(value, external, SINK_EXTERNAL), head, SINK_HEAD).expand()
    };
    let control_one = sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &one).unwrap());
    let control_two = sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &two).unwrap());
    let expected = (canonical(&control_one, "p(1)", "p(2)")
        + canonical(&control_two, "p(3)", "p(4)"))
    .expand();
    let mut first = lowered(&settings, StageInput::Direct(&one), "graph=1");
    let mut second = lowered(&settings, StageInput::Direct(&two), "graph=2");
    assert_eq!(capture_momenta(&first), [parse("p(1)"), parse("p(2)")].into());
    assert_eq!(capture_momenta(&second), [parse("p(3)"), parse("p(4)")].into());
    let rows_before = first.size().rows + second.size().rows;
    // The sink's order: the external first, then the head.
    for (capture, head, external) in [(&mut first, "p(1)", "p(2)"), (&mut second, "p(3)", "p(4)")] {
        capture.rename_head(&parse(external), &parse(SINK_EXTERNAL)).unwrap();
        capture.rename_head(&parse(head), &parse(SINK_HEAD)).unwrap();
        assert_eq!(
            capture_momenta(capture),
            [parse(SINK_HEAD), parse(SINK_EXTERNAL)].into(),
            "a graph label survived the renames"
        );
        assert!(capture.groups().keys().all(|context| context.head == parse(SINK_HEAD)));
    }
    // Each renamed capture alone still equals its graph's value (renamed).
    assert_eq_exact(
        "graph 1 renamed",
        &canonical(&control_one, "p(1)", "p(2)"),
        &evaluate(&VAKINT, &settings, &first).unwrap(),
    );
    assert_eq_exact(
        "graph 2 renamed",
        &canonical(&control_two, "p(3)", "p(4)"),
        &evaluate(&VAKINT, &settings, &second).unwrap(),
    );
    let mut merged = first.clone();
    let report = merged.absorb(second.clone()).unwrap();
    assert_eq!(merged.size().contexts, 1, "the two graphs' contexts merge");
    assert_eq!((report.contexts_only_left, report.contexts_only_right), (0, 0));
    assert_eq!(report.depth_lowered, 0);
    assert!(
        merged.size().rows < rows_before,
        "no row of the two graphs met: the merge test proves nothing ({} of {rows_before})",
        merged.size().rows
    );
    assert_eq_exact("merged graphs", &expected, &chain(&settings, &merged).unwrap().to_atom());
    // The merge is order independent.
    let (other_order, _) = LoweredCapture::merge_all([second.clone(), first.clone()]).unwrap();
    assert_eq!(other_order.fingerprint(), merged.fingerprint());
    // A rename onto a label that already occurs in a spectator is refused
    // (not invertible): here graph 2's head onto its own external.
    let mut clash = lowered(&settings, StageInput::Direct(&two), "graph=2");
    assert!(matches!(
        clash.rename_head(&parse("p(3)"), &parse("p(4)")),
        Err(StageError::Invalid(_))
    ));
}

#[test]
fn absolute_target_ignores_capture_depth() {
    let (shallow_terms, deep_terms) = (4, 6);
    let shallow = rustred(shallow_terms, LoopNormalizationFactor::FMFTandMATAD);
    let deep = rustred(deep_terms, LoopNormalizationFactor::FMFTandMATAD);
    let rows_input = vec![(closure(3, "mass_squared"), direct(BUBBLE, "dot(k(1),p(1))^2", 1))];
    let local_input = vec![(closure(1, "1"), parse("1/dot(p(1),p(1))"))];
    let allowing = LowerOptions {
        remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
        ..LowerOptions::default()
    };
    // One bucket's captures (rows and a loop-free remnant) at one depth.
    let at = |settings: &VakintSettings| {
        let rows = lowered(settings, StageInput::Direct(&rows_input), "rows");
        let (local, _) =
            lower(&VAKINT, settings, StageInput::Closures(&local_input), &allowing).unwrap();
        assert!(local.rows().next().is_none());
        let (merged, _) = LoweredCapture::merge_all([rows, local]).unwrap();
        let (reduced, _) = reduce(&VAKINT, settings, &merged, &ReduceOptions::default()).unwrap();
        (merged, reduced)
    };
    let (shallow_capture, shallow_reduced) = at(&shallow);
    let (deep_capture, deep_reduced) = at(&deep);
    let shallow_bound = shallow_capture.exact_through_bound().unwrap();
    let deep_bound = deep_capture.exact_through_bound().unwrap();
    // Rows: terms − 1 − 2; the loop-free remnant: terms − 2.
    assert_eq!(shallow_bound, shallow_terms - 3);
    assert_eq!(deep_bound, deep_terms - 3);
    let control = (sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &shallow, &rows_input).unwrap())
        + sum(MassiveClosure::evaluate_batch(&VAKINT, &shallow, &local_input).unwrap()))
    .expand();
    // As captured, the two depths give different series (the test
    // discriminates); at every absolute order both are the same series.
    let as_captured = |settings: &VakintSettings, reduced: &ReducedCapture| {
        finalize(&VAKINT, settings, reduced, &FinalizeOptions::new(-1))
            .unwrap()
            .0
    };
    assert_ne!(
        as_captured(&shallow, &shallow_reduced).digest(),
        as_captured(&deep, &deep_reduced).digest()
    );
    for order in -1..=shallow_bound {
        let mut options = FinalizeOptions::new(-1);
        options.target = EpsilonTarget::AbsoluteOrder(order);
        let (from_shallow, shallow_stats) =
            finalize(&VAKINT, &shallow, &shallow_reduced, &options).unwrap();
        let (from_deep, deep_stats) = finalize(&VAKINT, &deep, &deep_reduced, &options).unwrap();
        assert_eq!(from_shallow.exact_through, order);
        assert_eq!(from_deep.exact_through, order);
        assert_eq!((shallow_stats.exact_through, deep_stats.exact_through), (order, order));
        assert_eq!(
            from_shallow.digest(),
            from_deep.digest(),
            "order {order}: the series depends on the capture depth"
        );
        assert_eq_exact(
            &format!("order {order}, depths {shallow_terms} and {deep_terms}"),
            &from_shallow.to_atom(),
            &from_deep.to_atom(),
        );
        assert_eq_exact(
            &format!("order {order} vs inline"),
            &truncated_value(shallow_capture.header(), &control, from_shallow.epsilon, order),
            &from_shallow.to_atom(),
        );
    }
    // Above the shallow capture's bound the deep one still finalises, the
    // shallow one is refused.
    let mut above = FinalizeOptions::new(-1);
    above.target = EpsilonTarget::AbsoluteOrder(shallow_bound + 1);
    assert!(matches!(
        finalize(&VAKINT, &shallow, &shallow_reduced, &above),
        Err(StageError::Invalid(_))
    ));
    assert!(finalize(&VAKINT, &deep, &deep_reduced, &above).is_ok());
}

#[test]
fn local_remnant_partition_scale_merge_finalize_equals_inline() {
    // D = 3; the one-loop tree-cut closure's value is exact through D − 2.
    let terms = 3;
    let settings = rustred(terms, LoopNormalizationFactor::FMFTandMATAD);
    assert!(check_preconditions(&settings).is_ok());
    let forcer_first = VakintSettings {
        evaluation_order: EvaluationOrder(vec![
            EvaluationMethod::Forcer(crate::ForcerOptions {
                master_mode: RustRedMasterMode::Symbolic,
            }),
            EvaluationMethod::RustRed(RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            }),
        ]),
        ..settings.clone()
    };
    assert!(matches!(
        check_preconditions(&forcer_first),
        Err(StageError::Precondition(_))
    ));
    let sigma = symbols(&["C_A", "n_f"]);
    // Two graphs' K1 terms: loop-free closure inputs (no topo), a colour
    // polynomial in each, with the rational weight the bucket applies.
    let graphs = [
        (
            "graph=1",
            (closure(1, "1"), parse("(3/2*C_A+n_f)/dot(p(1),p(1))")),
            Rational::from((3, 2)),
        ),
        (
            "graph=2",
            (closure(3, "mass_squared"), parse("(C_A^2-2*C_A*n_f+5)*dot(p(1),p(1))")),
            Rational::from((-2, 7)),
        ),
    ];
    let k1 = LowerOptions {
        remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
        ..LowerOptions::default()
    };
    let mut control = Atom::Zero;
    let mut buckets = BTreeMap::<Vec<i32>, LoweredCapture>::new();
    for (origin, input, weight) in &graphs {
        let input = vec![input.clone()];
        let inline = sum(MassiveClosure::evaluate_batch(&VAKINT, &settings, &input).unwrap());
        control += inline * Atom::num(weight.clone());
        let (capture, stats) = lower(
            &VAKINT,
            &settings,
            StageInput::Closures(&input),
            &LowerOptions {
                origin: (*origin).into(),
                ..k1.clone()
            },
        )
        .unwrap();
        check_accounting(origin, &capture, &stats);
        // The sink's per-call K1 assertions.
        assert!(capture.rows().next().is_none(), "{origin}: a K1 call produced rows");
        assert_eq!(stats.accounting.via_ordinary, 0, "{origin}");
        assert_eq!(
            capture.remnant().counts.keys().copied().collect::<Vec<_>>(),
            vec![RemnantReason::Local],
            "{origin}"
        );
        assert_eq!(capture.remnant().exact_through, Some(terms - 2), "{origin}");
        assert!(!capture.remnant().value.is_zero(), "{origin}");
        for mut part in capture.partition_spectators(&sigma).unwrap() {
            part.capture.scale(weight).unwrap();
            match buckets.entry(part.exponents) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(part.capture);
                }
                std::collections::btree_map::Entry::Occupied(mut entry) => {
                    entry.get_mut().absorb(part.capture).unwrap();
                }
            }
        }
    }
    let control = control.expand();
    // Both graphs reach the monomials 1, C_A and C_A·n_f: the merge adds
    // remnants of different graphs.
    assert!(buckets.len() >= 4, "{:?}", buckets.keys().collect::<Vec<_>>());
    let mut options = FinalizeOptions::new(-1);
    options.target = EpsilonTarget::AbsoluteOrder(-1);
    let mut epsilon = None;
    let mut total = Atom::Zero;
    let mut finalized = BTreeMap::new();
    for (exponents, bucket) in &buckets {
        // The file round trip: read back byte for byte, same fingerprint.
        let bytes = written(bucket);
        let back = read_back(&bytes).unwrap();
        assert_eq!(written(&back), bytes, "{exponents:?}: round trip");
        assert_eq!(back.fingerprint(), bucket.fingerprint());
        assert_eq!(back.remnant(), bucket.remnant());
        let (reduced, _) = reduce(&VAKINT, &settings, &back, &ReduceOptions::default()).unwrap();
        assert!(reduced.entries().is_empty(), "{exponents:?}: a remnant-only bucket reduced rows");
        let (series, stats) = finalize(&VAKINT, &settings, &reduced, &options).unwrap();
        assert_eq!(series.exact_through, -1);
        assert_eq!(stats.finalize_calls, 0);
        epsilon = Some(series.epsilon);
        let monomial = sigma
            .iter()
            .zip(exponents)
            .fold(Atom::num(1), |product, (symbol, exponent)| {
                product * Atom::var(*symbol).pow(Atom::num(i64::from(*exponent)))
            });
        total += &monomial * series.to_atom();
        finalized.insert(exponents.clone(), series.to_atom());
    }
    let epsilon = epsilon.unwrap();
    let header = buckets.values().next().unwrap().header().clone();
    let expected = truncated_value(&header, &control, epsilon, -1);
    assert_eq_exact("K1 buckets vs inline", &expected, &total.expand());
    // Bucket by bucket: each one is its monomial's coefficient of the inline sum.
    let per_monomial = by_monomial(&expected, &sigma);
    assert_eq!(
        per_monomial.keys().collect::<Vec<_>>(),
        finalized.keys().collect::<Vec<_>>()
    );
    for (exponents, value) in &finalized {
        assert_eq_exact(&format!("bucket {exponents:?}"), &per_monomial[exponents], value);
    }
}

// ------------------------------------------------- review fixes (M1 review)

/// `settings` with the RustRed master mode `mode`.
fn in_mode(settings: VakintSettings, mode: RustRedMasterMode) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions { master_mode: mode },
        )]),
        ..settings
    }
}

/// Review R1: a Retain value keeps unexpanded master factors with poles
/// (`Γ(−1+3ε)`), so splitting off the explicit powers of ε does not give the
/// coefficients of the powers of ε. The series keeps such a value whole,
/// `truncated` keeps every term and `AbsoluteOrder` is refused under Retain.
/// Under Symbolic the series is Laurent and `AbsoluteOrder(bound)` equals the
/// captured series truncated at the bound.
#[test]
fn retain_values_are_kept_whole() {
    let inputs = vec![
        (closure(2, "1"), direct(BUBBLE, "dot(k(1),p(1))^2", 1)),
        (closure(1, "1"), direct(KITE, "dot(k(1),k(2))", 2)),
    ];
    for mode in [RustRedMasterMode::Symbolic, RustRedMasterMode::Retain] {
        let settings = in_mode(rustred(2, LoopNormalizationFactor::FMFTandMATAD), mode);
        let what = format!("{mode:?}");
        let control =
            sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &inputs).unwrap());
        let capture = lowered(&settings, StageInput::Direct(&inputs), "retain review");
        let capture = read_back(&written(&capture)).unwrap();
        let bound = capture.exact_through_bound().unwrap();
        let series = chain(&settings, &capture).unwrap();
        assert_eq_exact(&what, &control, &series.to_atom());
        let (reduced, _) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
        let mut absolute = FinalizeOptions::new(bound);
        absolute.target = EpsilonTarget::AbsoluteOrder(bound);
        let before = crate::timing::Snapshot::now();
        let result = finalize(&VAKINT, &settings, &reduced, &absolute);
        let text = SeriesCapture::read_text(&series.write_text()).unwrap();
        assert_eq!(text, series, "{what}: series text round trip");
        let mut twice = series.clone();
        twice.add(&series).unwrap();
        assert_eq_exact(&what, &(series.to_atom() * Atom::num(2)), &twice.to_atom());
        match mode {
            RustRedMasterMode::Retain => {
                assert!(!series.is_laurent(), "{what}: {:?}", series.coefficients);
                assert_eq!((series.valuation, series.coefficients.len()), (0, 1));
                assert!(
                    matches!(&result, Err(StageError::Invalid(message)) if message.contains("Retain")),
                    "{what}: {result:?}"
                );
                assert_eq!(
                    delta(&before),
                    (0, 0.0),
                    "{what}: the refused call finalised"
                );
                let kept = series.truncated(bound - 1);
                assert_eq_exact(&what, &series.to_atom(), &kept.to_atom());
                assert_eq!(kept.exact_through, bound - 1);
                assert!(!twice.is_laurent());
                eprintln!(
                    "{what}: kept whole (exact through {}), AbsoluteOrder refused: {}",
                    series.exact_through,
                    result.unwrap_err()
                );
            }
            _ => {
                assert!(series.is_laurent());
                let absolute = result.unwrap().0;
                assert_eq_exact(
                    &what,
                    &series.truncated(bound).to_atom(),
                    &absolute.to_atom(),
                );
                assert!(twice.is_laurent());
            }
        }
    }
    // from_atom keeps the explicit-power split for a Laurent value.
    let header = StageHeader::of(&VAKINT, &rustred(2, LoopNormalizationFactor::MSbar)).unwrap();
    let epsilon = settings_symbol("ε");
    let laurent =
        SeriesCapture::from_atom(header.clone(), &parse("2/ε^2+3/ε+5*ε"), epsilon, 1).unwrap();
    assert!(laurent.is_laurent());
    assert_eq!((laurent.valuation, laurent.coefficients.len()), (-2, 4));
    let whole = SeriesCapture::from_atom(header, &parse("gamma(-1+ε)/ε+1"), epsilon, -1).unwrap();
    assert!(!whole.is_laurent());
    assert_eq_exact("whole", &parse("gamma(-1+ε)/ε+1"), &whole.to_atom());
}

/// Review R2: the master mode a remnant was evaluated with is part of the
/// header. A capture with a remnant leaf is refused by d) and e) in another
/// mode and does not merge with a remnant of another mode; a rows-only
/// capture (mode `none`) is accepted in every mode.
#[test]
fn remnant_mode_is_bound() {
    let symbolic = in_mode(
        rustred(4, LoopNormalizationFactor::FMFTandMATAD),
        RustRedMasterMode::Symbolic,
    );
    let retain = in_mode(symbolic.clone(), RustRedMasterMode::Retain);
    let rows_only = vec![(closure(2, "1"), parse(BUBBLE) * parse("dot(k(1),p(1))"))];
    let with_local = vec![(
        closure(2, "1"),
        parse(BUBBLE) * parse("dot(k(1),p(1))") + parse("dot(p(1),p(1))"),
    )];
    // Rows only: mode `none`, finalised in Retain EQ the Retain control.
    let capture = lowered(&symbolic, StageInput::Closures(&rows_only), "rows");
    assert_eq!(capture.header().remnant_mode(), NO_REMNANT_MODE);
    let control = sum(MassiveClosure::evaluate_batch(&VAKINT, &retain, &rows_only).unwrap());
    assert_eq_exact(
        "rows only in Retain",
        &control,
        &evaluate(&VAKINT, &retain, &capture).unwrap(),
    );
    // A Symbolic remnant: refused by d) and e) under Retain, through files too.
    let local = lowered(&symbolic, StageInput::Closures(&with_local), "local");
    assert_eq!(local.header().remnant_mode(), remnant_mode_line(&symbolic));
    assert!(local.header().remnant_mode().starts_with("master=Symbolic"));
    let local = read_back(&written(&local)).unwrap();
    assert_eq!(local.header().remnant_mode(), remnant_mode_line(&symbolic));
    let refused = |result: Result<(), StageError>, what: &str| match result {
        Err(StageError::Incompatible { field, .. }) => assert_eq!(field, "remnant_mode", "{what}"),
        other => panic!("{what}: {other:?}"),
    };
    refused(
        reduce(&VAKINT, &retain, &local, &ReduceOptions::default()).map(|_| ()),
        "reduce",
    );
    let (reduced, _) = reduce(&VAKINT, &symbolic, &local, &ReduceOptions::default()).unwrap();
    let bound = local.exact_through_bound().unwrap();
    refused(
        finalize(&VAKINT, &retain, &reduced, &FinalizeOptions::new(bound)).map(|_| ()),
        "finalize",
    );
    let control = sum(MassiveClosure::evaluate_batch(&VAKINT, &symbolic, &with_local).unwrap());
    assert_eq_exact(
        "Symbolic remnant in Symbolic",
        &control,
        &evaluate(&VAKINT, &symbolic, &local).unwrap(),
    );
    // A Retain analytic remnant: merges with a rows-only Symbolic capture
    // (the result keeps the Retain mode), the bucket is refused under
    // Symbolic and EQ the sum of the Retain controls under Retain; it does
    // not merge with the Symbolic remnant.
    let analytic_retain = in_mode(analytic_settings(), RustRedMasterMode::Retain);
    let analytic = lowered(
        &analytic_retain,
        StageInput::Closures(&analytic_batch()),
        "analytic",
    );
    assert!(
        analytic
            .header()
            .remnant_mode()
            .starts_with("master=Retain")
    );
    let bubble = vec![(closure(2, "1"), parse(BUBBLE) * parse("dot(k(1),p(1))"))];
    let analytic_symbolic = in_mode(analytic_settings(), RustRedMasterMode::Symbolic);
    let rows = lowered(&analytic_symbolic, StageInput::Closures(&bubble), "bubble");
    let (merged, _) = LoweredCapture::merge_all([rows.clone(), analytic.clone()]).unwrap();
    assert_eq!(
        merged.header().remnant_mode(),
        analytic.header().remnant_mode()
    );
    let (other_order, _) = LoweredCapture::merge_all([analytic.clone(), rows]).unwrap();
    assert_eq!(other_order.fingerprint(), merged.fingerprint());
    let bucket = |settings: &VakintSettings| {
        reduce_and_finalize_bucket(
            &VAKINT,
            settings,
            [Ok(merged.clone())],
            &ReduceOptions::default(),
            &FinalizeOptions::new(merged.exact_through_bound().unwrap()),
        )
    };
    refused(bucket(&analytic_symbolic).map(|_| ()), "Symbolic bucket");
    let retain_control =
        sum(MassiveClosure::evaluate_batch(&VAKINT, &analytic_retain, &bubble).unwrap())
            + sum(
                MassiveClosure::evaluate_batch(&VAKINT, &analytic_retain, &analytic_batch())
                    .unwrap(),
            );
    assert_eq_exact(
        "Retain bucket",
        &retain_control,
        &bucket(&analytic_retain).unwrap().series.to_atom(),
    );
    let mut mixed = analytic.clone();
    let symbolic_local = lowered(
        &analytic_symbolic,
        StageInput::Closures(&with_local),
        "local symbolic",
    );
    refused(mixed.absorb(symbolic_local).map(|_| ()), "merge");
}

/// The child half of [`fingerprints_do_not_depend_on_symbol_order`]: with the
/// spectator symbols registered in `order`, write (or read and compare) the
/// capture, its fingerprints, its rewritten bytes and its row order.
fn symbol_order_child(spec: &str) {
    let mut fields = spec.split(' ');
    let (order, mode, directory) = (
        fields.next().unwrap(),
        fields.next().unwrap(),
        std::path::PathBuf::from(fields.next().unwrap()),
    );
    for name in order.chars() {
        let _ = parse(&format!("stage_order::s{name}"));
    }
    let (a, b) = (parse("stage_order::sa"), parse("stage_order::sb"));
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let inputs = vec![
        (closure(2, "1"), parse(BUBBLE) * &a),
        (closure(2, "1"), parse(BUBBLE) * &b),
        (
            closure(3, "1"),
            parse(BUBBLE) * &a * parse("dot(k(1),p(1))"),
        ),
    ];
    let control = sum(MassiveClosure::evaluate_batch(&VAKINT, &settings, &inputs).unwrap());
    let record = |capture: &LoweredCapture| {
        let (reduced, _) = reduce(&VAKINT, &settings, capture, &ReduceOptions::default()).unwrap();
        let mut reduced_bytes = Vec::new();
        reduced.write(&mut reduced_bytes).unwrap();
        let rows = capture
            .rows()
            .map(|row| format!("{} {:?}", row.spectator.to_canonical_string(), row.powers))
            .collect::<Vec<_>>()
            .join(";");
        (
            capture.fingerprint(),
            reduced.fingerprint(),
            blake3::hash(&reduced_bytes).to_hex().to_string(),
            capture.write_text(),
            rows,
        )
    };
    let lowered_file = directory.join("capture.lowered.vks");
    let capture = if mode == "write" {
        let capture = lowered(&settings, StageInput::Closures(&inputs), "order");
        std::fs::write(&lowered_file, written(&capture)).unwrap();
        capture
    } else {
        read_back(&std::fs::read(&lowered_file).unwrap()).unwrap()
    };
    assert_eq_exact(
        &format!("{order} {mode}"),
        &control,
        &evaluate(&VAKINT, &settings, &capture).unwrap(),
    );
    let (fingerprint, reduced, reduced_bytes, text, rows) = record(&capture);
    let bytes = blake3::hash(&written(&capture)).to_hex().to_string();
    let text = blake3::hash(text.as_bytes()).to_hex().to_string();
    // Whether this process's Atom order puts sa before sb (it follows the
    // registration order: the two orders must differ for the test to bite).
    let atom_order = a < b;
    let line = format!("{fingerprint} {reduced} {reduced_bytes} {bytes} {text} {rows}");
    std::fs::write(
        directory.join(format!("{order}-{mode}.out")),
        format!("{atom_order}\n{line}\n"),
    )
    .unwrap();
}

/// Review R3: the fingerprints, the written bytes (binary, text and the
/// reduced file) and the row order do not depend on the process's symbol
/// registration order. Three child processes of this test binary: order
/// `ab` writes, `ba` and `ab` read; all must record the same line, and the
/// two orders must give different Atom orders of the spectators.
#[test]
fn fingerprints_do_not_depend_on_symbol_order() {
    const CHILD: &str = "VAKINT_TEST_STAGE_ORDER_CHILD";
    if let Ok(spec) = std::env::var(CHILD) {
        symbol_order_child(&spec);
        return;
    }
    let directory = tempfile::tempdir().unwrap();
    let executable = std::env::current_exe().unwrap();
    let run = |order: &str, mode: &str| {
        let output = std::process::Command::new(&executable)
            .args([
                "--exact",
                "p_integral::stages::tests::fingerprints_do_not_depend_on_symbol_order",
                "--nocapture",
                "--test-threads",
                "1",
            ])
            .env(
                CHILD,
                format!("{order} {mode} {}", directory.path().display()),
            )
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "child {order} {mode}: {}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        let text = std::fs::read_to_string(directory.path().join(format!("{order}-{mode}.out")))
            .unwrap_or_else(|error| panic!("child {order} {mode} wrote nothing: {error}"));
        let (atom_order, line) = text.trim_end().split_once('\n').unwrap();
        (atom_order == "true", line.to_owned())
    };
    let (ab_order, written_line) = run("ab", "write");
    let (ba_order, read_ba) = run("ba", "read");
    let (_, read_ab) = run("ab", "read");
    eprintln!(
        "Atom order sa<sb: ab {ab_order}, ba {ba_order}\nwritten {written_line}\nread ba {read_ba}"
    );
    assert_ne!(
        ab_order, ba_order,
        "the two registration orders give the same Atom order"
    );
    assert_eq!(
        read_ba, written_line,
        "the order ba changes fingerprints, bytes or rows"
    );
    assert_eq!(read_ab, written_line);
}

/// Review R6 / A6: merged remnants keep one disposition per leaf, so
/// `counts[r]` stays the number of `Remnant(r)` dispositions, through files;
/// a reader refuses a capture whose counts disagree.
#[test]
fn merged_dispositions_keep_one_record_per_leaf() {
    let (settings, batch) = accounting_batch();
    let per_reason = |remnant: &Remnant| {
        let mut seen = BTreeMap::<RemnantReason, usize>::new();
        for leaf in &remnant.dispositions {
            if let Outcome::Remnant(reason) = leaf.outcome {
                *seen.entry(reason).or_default() += 1;
            }
        }
        seen
    };
    let x = lowered(&settings, StageInput::Closures(&batch), "graph=1");
    let mut doubled = x.clone();
    doubled.absorb(x.clone()).unwrap();
    assert_eq!(
        doubled.remnant().dispositions.len(),
        2 * x.remnant().dispositions.len()
    );
    assert_eq!(per_reason(doubled.remnant()), doubled.remnant().counts);
    assert_eq!(
        doubled.remnant().counts[&RemnantReason::Local],
        2 * x.remnant().counts[&RemnantReason::Local]
    );
    let back = read_back(&written(&doubled)).unwrap();
    assert_eq!(back.remnant().dispositions, doubled.remnant().dispositions);
    let text = LoweredCapture::read_text(&VAKINT, &doubled.write_text()).unwrap();
    assert_eq!(text.remnant().counts, doubled.remnant().counts);
    // Two graphs lowered with the default (empty) origin.
    let g1 = vec![(closure(2, "1"), parse("dot(p(1),p(1))"))];
    let g2 = vec![(closure(3, "1"), parse("dot(p(1),p(1))"))];
    let lower_default = |inputs: &Vec<(MassiveClosure, Atom)>| {
        lower(
            &VAKINT,
            &settings,
            StageInput::Closures(inputs),
            &LowerOptions::default(),
        )
        .unwrap()
        .0
    };
    let (merged, _) = LoweredCapture::merge_all([lower_default(&g1), lower_default(&g2)]).unwrap();
    assert_eq!(
        merged.remnant().counts,
        BTreeMap::from([(RemnantReason::Local, 2)])
    );
    assert_eq!(per_reason(merged.remnant()), merged.remnant().counts);
    let control = sum(MassiveClosure::evaluate_batch(&VAKINT, &settings, &g1).unwrap())
        + sum(MassiveClosure::evaluate_batch(&VAKINT, &settings, &g2).unwrap());
    assert_eq_exact(
        "two graphs",
        &control,
        &evaluate(&VAKINT, &settings, &merged).unwrap(),
    );
    let back = read_back(&written(&merged)).unwrap();
    assert_eq!(per_reason(back.remnant()), back.remnant().counts);
    // A reduced merge keeps them too.
    let (reduced, _) = reduce(&VAKINT, &settings, &doubled, &ReduceOptions::default()).unwrap();
    let mut reduced_twice = reduced.clone();
    reduced_twice.absorb(reduced.clone()).unwrap();
    assert_eq!(
        per_reason(reduced_twice.remnant()),
        reduced_twice.remnant().counts
    );
    let mut bytes = Vec::new();
    reduced_twice.write(&mut bytes).unwrap();
    ReducedCapture::read(&VAKINT, &mut bytes.as_slice()).unwrap();
    // Counts that disagree with the dispositions are refused by the readers.
    let mut bad = merged.clone();
    bad.remnant.counts.insert(RemnantReason::Local, 3);
    for result in [
        read_back(&written(&bad)),
        LoweredCapture::read_text(&VAKINT, &bad.write_text()),
    ] {
        assert!(
            matches!(&result, Err(StageError::Damaged { detail, .. }) if detail.contains("counts")),
            "{result:?}"
        );
    }
}

/// Review (V1 direct accounting): a zero numerator and a scaleless cut are
/// certified zeros on the direct path, as on the ordinary twin.
#[test]
fn direct_zero_inputs_are_certified_zeros() {
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let tadpole = "topo(prop(1,edge(1,2),k(1),0,1))";
    for (what, topology, numerator, reason) in [
        ("zero numerator", BUBBLE, "0", ZeroReason::ZeroInput),
        (
            "scaleless cut",
            tadpole,
            "dot(k(1),k(1))",
            ZeroReason::Scaleless,
        ),
    ] {
        let inputs = vec![(closure(2, "1"), direct(topology, numerator, 1))];
        let (value, capture, stats) = staged_value(
            what,
            &settings,
            StageInput::Direct(&inputs),
            &LowerOptions::default(),
        )
        .unwrap();
        let control =
            sum(MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &inputs).unwrap());
        assert_eq_exact(what, &control, &value);
        assert_eq!(
            (stats.accounting.rows, stats.accounting.zero),
            (0, 1),
            "{what}: {:?}",
            stats.dispositions
        );
        assert_eq!(
            stats.dispositions[0].outcome,
            Outcome::Zero(reason),
            "{what}"
        );
        assert_eq!(capture.remnant().dispositions, stats.dispositions, "{what}");
        let ordinary = vec![(inputs[0].0.clone(), inputs[0].1.ordinary())];
        let (_, _, batch) = staged_value(
            what,
            &settings,
            StageInput::Closures(&ordinary),
            &LowerOptions::default(),
        )
        .unwrap();
        assert_eq!(
            batch.accounting.zero, batch.accounting.leaves,
            "{what}: {:?}",
            batch.dispositions
        );
    }
    // A direct input with rows stays a Rows leaf.
    let inputs = vec![(closure(2, "1"), direct(BUBBLE, "dot(k(1),p(1))", 1))];
    let (_, _, stats) = staged_value(
        "rows",
        &settings,
        StageInput::Direct(&inputs),
        &LowerOptions::default(),
    )
    .unwrap();
    assert_eq!(stats.dispositions[0].outcome, Outcome::Rows);
}

/// Review: a bucket whose merged capture cannot meet the required order is
/// refused before any reduction; d) and e) ignore the lowering-only header
/// fields (`zero_prune`, `fold`), which merging still compares.
#[test]
fn bucket_refusals_and_stage_fields() {
    let (settings, batch) = accounting_batch();
    let capture = lowered(&settings, StageInput::Closures(&batch), "graph=1");
    let bound = capture.exact_through_bound().unwrap();
    let before = crate::timing::Snapshot::now();
    match reduce_and_finalize_bucket(
        &VAKINT,
        &settings,
        [Ok(capture.clone())],
        &ReduceOptions::default(),
        &FinalizeOptions::new(bound + 1),
    ) {
        Err(StageError::DepthBelowRequired {
            required,
            exact_through,
        }) => assert_eq!((required, exact_through), (bound + 1, bound)),
        other => panic!("{other:?}"),
    }
    assert_eq!(
        delta(&before),
        (0, 0.0),
        "the refused bucket reduced or finalised"
    );
    let mut elsewhere = capture.clone();
    elsewhere.header.zero_prune = "lowered-elsewhere".to_owned();
    elsewhere.header.fold = "lowered-elsewhere".to_owned();
    let control = sum(MassiveClosure::evaluate_batch(&VAKINT, &settings, &batch).unwrap());
    assert_eq_exact(
        "lowering-only fields",
        &control,
        &evaluate(&VAKINT, &settings, &elsewhere).unwrap(),
    );
    match capture.header().check_compatible(elsewhere.header()) {
        Err(StageError::Incompatible { field, .. }) => assert_eq!(field, "zero_prune"),
        other => panic!("{other:?}"),
    }
    // rustred_inputs_with the settings equals rustred_inputs at the defaults.
    let default = capture.rustred_inputs(&VAKINT).unwrap();
    let with = capture.rustred_inputs_with(&VAKINT, &settings).unwrap();
    assert_eq!(default.len(), with.len());
    for (left, right) in default.iter().zip(&with) {
        assert_eq!(left.inputs.len(), right.inputs.len());
        for (l, r) in left.inputs.iter().zip(&right.inputs) {
            assert_eq!((l.0, &l.1), (r.0, &r.1));
            assert_eq!(l.2.to_expression(), r.2.to_expression());
        }
    }
}

/// Review: series of different master modes do not add, and a series file
/// whose `variable` line names another symbol than the header's ε is refused.
#[test]
fn series_refuse_mixed_modes_and_foreign_variables() {
    let (settings, batch) = accounting_batch();
    let capture = lowered(&settings, StageInput::Closures(&batch), "graph=1");
    let series = chain(&settings, &capture).unwrap();
    let mut retain = series.clone();
    retain.master_mode = Some("Retain".to_owned());
    let mut sum = series.clone();
    match sum.add(&retain) {
        Err(StageError::Incompatible { field, .. }) => assert_eq!(field, "master_mode"),
        other => panic!("{other:?}"),
    }
    let mut unrecorded = series.clone();
    unrecorded.master_mode = None;
    sum.add(&unrecorded).unwrap();
    assert_eq!(sum.master_mode, series.master_mode);
    let text = series.write_text();
    let content = text
        .lines()
        .filter(|line| !line.starts_with("digest blake3 "))
        .map(|line| {
            if line.starts_with("variable ") {
                "variable stage_test::x".to_owned()
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    assert_ne!(content, text, "no variable line");
    let resealed = format!(
        "{content}digest blake3 {}\n",
        blake3::hash(content.as_bytes()).to_hex()
    );
    match SeriesCapture::read_text(&resealed) {
        Err(StageError::Damaged { detail, .. }) => assert!(detail.contains("variable"), "{detail}"),
        other => panic!("{other:?}"),
    }
}

/// lane-sink2 (c L4 145): a context merged at two depths keeps each loop
/// count's own settled witness; a spectator part of the merged capture must
/// keep it too. Before, a part's channel got an empty witness, settled at the
/// merged (smaller) depth, so the deeper loop count's bound fell by the
/// depth difference in every part (stage e then refused the bucket).
#[test]
fn partition_after_a_depth_lowered_merge_keeps_each_loop_count_bound() {
    let sigma = symbols(&["C_A", "n_f"]);
    let deep_settings = rustred(5, LoopNormalizationFactor::FMFTandMATAD);
    let shallow_settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let deep_input = vec![(closure(2, "1"), parse(KITE) * parse("dot(k(1),k(2))*C_A"))];
    let shallow_input = vec![(closure(2, "1"), parse(BUBBLE) * parse("dot(k(1),p(1))*n_f"))];
    let deep = lowered(&deep_settings, StageInput::Closures(&deep_input), "deep");
    let shallow = lowered(&shallow_settings, StageInput::Closures(&shallow_input), "shallow");
    let mut merged = deep.clone();
    let report = merged.absorb(shallow.clone()).unwrap();
    assert_eq!(report.depth_lowered, 1);
    let bound = merged.exact_through_bound().unwrap();
    assert_eq!(
        bound,
        deep.exact_through_bound().unwrap().min(shallow.exact_through_bound().unwrap())
    );
    let parts = merged.clone().partition_spectators(&sigma).unwrap();
    assert_eq!(parts.len(), 2);
    for part in &parts {
        assert_eq!(
            part.capture.exact_through_bound(),
            Some(bound),
            "part {:?}",
            part.exponents
        );
    }
    // and the parts recombine to the merged value
    let whole = evaluate(&VAKINT, &shallow_settings, &merged).unwrap();
    let mut recombined = Atom::Zero;
    for part in &parts {
        recombined += &part.monomial * evaluate(&VAKINT, &shallow_settings, &part.capture).unwrap();
    }
    assert_eq_exact("parts after a depth-lowered merge", &whole, &recombined);
}

/// The settings of a concurrent run: `requests` in flight, one RustRed
/// thread each.
fn concurrent(settings: &VakintSettings, requests: usize) -> VakintSettings {
    VakintSettings {
        n_cores: requests,
        p_request_concurrency: crate::PRequestConcurrency::in_flight(requests),
        ..settings.clone()
    }
}

/// The request statistics of a stage-d call without its clocks and
/// RustRed's work counters (which depend on the order in which requests
/// share the step cache).
fn request_records(stats: &ReduceStats) -> Vec<String> {
    stats
        .per_request
        .iter()
        .map(|request| {
            let mut request = request.clone();
            request.seconds = 0.0;
            request.cache_hits = 0;
            request.rule_applications = 0;
            request.cached_integrals = 0;
            request.cached_coefficient_terms = 0;
            request.cached_coefficient_bytes = 0;
            format!("{request:?}")
        })
        .collect()
}

/// Request-level concurrency ([`crate::PRequestConcurrency`]): with four
/// requests in flight, every lowered fixture's stage d) gives a reduced
/// capture written byte for byte as the sequential one (the request records
/// in the same order, the same counters but RustRed's work counters), its stage e) the same
/// series text, and the inline reduction of its channels the same values in
/// the same order. Exercised only with a Symbolica license (without one the
/// plan is sequential and the comparison is trivial).
#[test]
fn concurrent_requests_equal_the_sequential_run() {
    let licensed = symbolica::license::LicenseManager::max_threads(4) >= 4;
    let mut concurrent_calls = 0;
    for (name, settings, _, capture) in lowered_fixtures() {
        let parallel = concurrent(&settings, 4);
        let requests = capture
            .groups
            .values()
            .map(|group| group.folded.len())
            .sum::<usize>();
        let planned = crate::rustred_evaluation::p_concurrency::plan(&parallel, requests).is_some();
        assert_eq!(planned, licensed && requests >= 2, "{name}");
        concurrent_calls += usize::from(planned);
        let sequential = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default());
        let concurrent = reduce(&VAKINT, &parallel, &capture, &ReduceOptions::default());
        let ((sequential, sequential_stats), (concurrent, concurrent_stats)) =
            match (sequential, concurrent) {
                (Ok(sequential), Ok(concurrent)) => (sequential, concurrent),
                (Err(sequential), Err(concurrent)) => {
                    assert_eq!(sequential.to_string(), concurrent.to_string(), "{name}");
                    continue;
                }
                (sequential, concurrent) => panic!(
                    "{name}: sequential {:?} / concurrent {:?}",
                    sequential.err(),
                    concurrent.err()
                ),
            };
        let bytes = |capture: &ReducedCapture| {
            let mut bytes = Vec::new();
            capture.write(&mut bytes).unwrap();
            bytes
        };
        assert_eq!(bytes(&sequential), bytes(&concurrent), "{name}");
        assert_eq!(sequential.fingerprint(), concurrent.fingerprint(), "{name}");
        assert_eq!(
            request_records(&sequential_stats),
            request_records(&concurrent_stats),
            "{name}"
        );
        assert_eq!(
            (
                sequential_stats.channels,
                sequential_stats.empty_channels,
                sequential_stats.requests,
                sequential_stats.input_pairs,
                sequential_stats.output_terms,
                &sequential_stats.p_route,
            ),
            (
                concurrent_stats.channels,
                concurrent_stats.empty_channels,
                concurrent_stats.requests,
                concurrent_stats.input_pairs,
                concurrent_stats.output_terms,
                &concurrent_stats.p_route,
            ),
            "{name}"
        );
        if let Some(order) = capture.exact_through_bound() {
            let options = FinalizeOptions::new(order);
            let series = |settings: &VakintSettings, reduced: &ReducedCapture| {
                finalize(&VAKINT, settings, reduced, &options)
                    .map(|(series, _)| series.write_text())
                    .map_err(|error| error.to_string())
            };
            assert_eq!(
                series(&settings, &sequential),
                series(&parallel, &concurrent),
                "{name}"
            );
        }
        for folded in capture.groups.values().map(|group| &group.folded) {
            let sequential = inline_reduced(&VAKINT, &settings, folded).map_err(|e| e.to_string());
            let concurrent = inline_reduced(&VAKINT, &parallel, folded).map_err(|e| e.to_string());
            assert_eq!(sequential, concurrent, "{name}: inline");
        }
    }
    if licensed {
        assert!(concurrent_calls > 0, "no fixture has two requests");
    }
}

/// A bucket directory job with four requests in flight (the captures also
/// read on four threads ahead of the merge) publishes the same reduced
/// capture and series bytes, the same merge report and request records as
/// the sequential job (here no capture introduces a new symbol, so the
/// request order is the sequential one).
#[test]
fn concurrent_bucket_job_publishes_the_same_bytes() {
    let base = rustred(4, LoopNormalizationFactor::MSbar);
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let directory = tempfile::tempdir().unwrap();
    let input = directory.path().join("in");
    std::fs::create_dir_all(&input).unwrap();
    let mut captures = Vec::new();
    for (name, inputs) in direct_fixtures()
        .into_iter()
        .filter(|(_, fixture, ..)| {
            fixture.integral_normalization_factor == settings.integral_normalization_factor
                && fixture.number_of_terms_in_epsilon_expansion
                    == settings.number_of_terms_in_epsilon_expansion
        })
        .map(|(name, _, inputs, _)| (name, inputs))
    {
        let Ok((capture, _)) = lower(
            &VAKINT,
            &settings,
            StageInput::Direct(&inputs),
            &LowerOptions::default(),
        ) else {
            continue;
        };
        captures.push((name, capture));
    }
    let (_, _, boundary, _) = boundary_fixtures()
        .into_iter()
        .find(|(name, ..)| name.starts_with(":1583"))
        .unwrap();
    captures.push((
        "boundary".to_owned(),
        lowered(
            &settings,
            StageInput::Boundary(&boundary, BoundaryOptions::default()),
            "boundary",
        ),
    ));
    assert!(captures.len() >= 2);
    for (index, (_, capture)) in captures.iter().enumerate() {
        std::fs::write(
            input.join(format!("c{index:03}.lowered.vks")),
            written(capture),
        )
        .unwrap();
    }
    let (merged, _) =
        LoweredCapture::merge_all(captures.iter().map(|(_, capture)| capture.clone())).unwrap();
    let options = FinalizeOptions::new(merged.exact_through_bound().unwrap());
    let run = |base: &VakintSettings, output: &std::path::Path| {
        let stats = run_bucket_directory(
            &VAKINT,
            base,
            &input,
            output,
            "bucket",
            &ReduceOptions::default(),
            &options,
        )
        .unwrap();
        let read = |file: &str| std::fs::read(output.join("bucket.current").join(file)).unwrap();
        (stats, read("bucket.reduced.vks"), read("bucket.series.txt"))
    };
    let (sequential, sequential_reduced, sequential_series) =
        run(&base, &directory.path().join("sequential"));
    let (concurrent, concurrent_reduced, concurrent_series) =
        run(&concurrent(&base, 4), &directory.path().join("concurrent"));
    assert_eq!(sequential_reduced, concurrent_reduced);
    assert_eq!(sequential_series, concurrent_series);
    assert_eq!(
        sequential.reduced_fingerprint,
        concurrent.reduced_fingerprint
    );
    assert_eq!(sequential.series_digest, concurrent.series_digest);
    assert_eq!(
        serde_json::to_string(&sequential.merge).unwrap(),
        serde_json::to_string(&concurrent.merge).unwrap()
    );
    assert_eq!(sequential.lowered, concurrent.lowered);
    assert_eq!(
        request_records(&sequential.reduce),
        request_records(&concurrent.reduce)
    );
}

/// The lowered captures of the direct fixtures at the depth and
/// normalisation of `settings`, and one boundary capture: the bases of the
/// merge tests.
fn merge_bases(settings: &VakintSettings) -> Vec<LoweredCapture> {
    let mut bases = Vec::new();
    for (_, fixture, inputs, _) in direct_fixtures() {
        if fixture.integral_normalization_factor != settings.integral_normalization_factor
            || fixture.number_of_terms_in_epsilon_expansion
                != settings.number_of_terms_in_epsilon_expansion
        {
            continue;
        }
        if let Ok((capture, _)) = lower(
            &VAKINT,
            settings,
            StageInput::Direct(&inputs),
            &LowerOptions::default(),
        ) {
            bases.push(capture);
        }
    }
    let (_, _, boundary, _) = boundary_fixtures()
        .into_iter()
        .find(|(name, ..)| name.starts_with(":1583"))
        .unwrap();
    bases.push(lowered(
        settings,
        StageInput::Boundary(&boundary, BoundaryOptions::default()),
        "boundary",
    ));
    assert!(bases.len() >= 2);
    bases
}

/// Four rounds of the bases ([`merge_bases`]) scaled by 1, −1, 3/7 and 2
/// in turn (rows that overlap and cancel), with provenance keys that stay
/// equal, diverge late, carry unsorted `;` lists or appear on some captures
/// only.
fn merge_test_captures(settings: &VakintSettings) -> Vec<LoweredCapture> {
    let bases = merge_bases(settings);
    let mut captures = Vec::new();
    for round in 0..4 {
        for (index, base) in bases.iter().enumerate() {
            let mut capture = base.clone();
            let factor = match (round + index) % 4 {
                0 => Rational::from(1i64),
                1 => Rational::from(-1i64),
                2 => Rational::from((3i64, 7i64)),
                _ => Rational::from(2i64),
            };
            capture.scale(&factor).unwrap();
            let provenance = &mut capture.header.provenance;
            provenance.insert("idx".to_owned(), format!("{}", round * 100 + index));
            provenance.insert("level".to_owned(), "5".to_owned());
            provenance.insert(
                "late".to_owned(),
                if round == 3 && index == 1 {
                    "x;b"
                } else {
                    "b;a"
                }
                .to_owned(),
            );
            if index % 2 == 1 {
                provenance.insert("odd".to_owned(), format!("o{round}"));
            }
            captures.push(capture);
        }
    }
    captures
}

/// The deferred bucket merge (used with request-level concurrency on)
/// gives the merged capture, byte for byte, and the report of the
/// step-by-step merge: captures with remnants, overlapping and cancelling
/// rows (scaled copies), provenance keys that stay equal, diverge late, or
/// carry unsorted `;` lists, in two merge orders.
#[test]
fn deferred_merge_equals_the_step_by_step_merge() {
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let captures = merge_test_captures(&settings);
    for order in [captures.clone(), captures.iter().rev().cloned().collect()] {
        let step = merge_stream_with(order.clone().into_iter().map(Ok), false).unwrap();
        for shards in [1, 2, 3, 7] {
            let deferred =
                merge_stream_in(order.clone().into_iter().map(Ok), true, shards).unwrap();
            assert_eq!(written(&step.0), written(&deferred.0), "{shards} shards");
            assert_eq!(step.0.fingerprint(), deferred.0.fingerprint());
            assert_eq!(step.0.groups, deferred.0.groups, "{shards} shards");
            assert_eq!(step.0.remnant, deferred.0.remnant, "{shards} shards");
            assert_eq!(step.0.header.provenance, deferred.0.header.provenance);
            assert_eq!(step.1, deferred.1, "{shards} shards");
            assert_eq!(step.2, deferred.2);
        }
    }
    // One capture: nothing absorbed, nothing combined.
    for shards in [1, 3] {
        let single =
            merge_stream_in(std::iter::once(Ok(captures[1].clone())), true, shards).unwrap();
        assert_eq!(written(&single.0), written(&captures[1]));
    }
    // An error in the stream is returned (here: the second capture).
    for shards in [1, 3] {
        let failed = merge_stream_in(
            [
                Ok(captures[0].clone()),
                Err(StageError::Invalid("test".to_owned())),
            ]
            .into_iter(),
            true,
            shards,
        );
        assert!(matches!(failed, Err(StageError::Invalid(text)) if text == "test"));
    }
}

/// The step-by-step merge as a caller that reads its member captures itself
/// writes it: the first capture becomes the merge, every later one is
/// absorbed ([`LoweredCapture::absorb`]) and its step report summed;
/// `rows_in` sums the rows of every capture. Also the bound after each
/// capture.
fn absorb_loop(captures: &[LoweredCapture]) -> (LoweredCapture, MergeReport, Vec<Option<i64>>) {
    let mut merged: Option<LoweredCapture> = None;
    let mut report = MergeReport::default();
    let mut bounds = Vec::new();
    for capture in captures {
        report.rows_in += capture.size().rows;
        match merged.as_mut() {
            None => merged = Some(capture.clone()),
            Some(acc) => {
                let step = acc.absorb(capture.clone()).unwrap();
                add_step(&mut report, &step);
            }
        }
        bounds.push(merged.as_ref().unwrap().exact_through_bound());
    }
    let merged = merged.unwrap();
    report.rows_out = merged.size().rows;
    (merged, report, bounds)
}

/// Two fold-like carriers of `members` (captures without a value that only
/// lower the bound): one keeps contexts and witnesses (a capture merged with
/// its negation), one has none (scaled by zero); each declares an order
/// below the members' bound.
fn carriers(members: &[LoweredCapture]) -> Vec<LoweredCapture> {
    let bound = absorb_loop(members).0.exact_through_bound().unwrap();
    let mut negated = members[0].clone();
    negated.scale(&Rational::from(-1i64)).unwrap();
    let (mut cancelled, _) = LoweredCapture::merge_all([members[0].clone(), negated]).unwrap();
    cancelled.declare_exact_through(bound - 1);
    let mut zero = members[1].clone();
    zero.scale(&Rational::from(0i64)).unwrap();
    zero.declare_exact_through(bound - 2);
    let carriers = vec![cancelled, zero];
    assert!(carriers.iter().all(LoweredCapture::is_empty));
    carriers
}

/// The public bucket merge ([`BucketMerge`]) equals the step-by-step absorb
/// loop of a caller: merged capture bytes, fingerprint, groups, remnant,
/// provenance and the summed report, and the bound after every push (the
/// state between the phases), for one phase (the members), two phases (the
/// members, then fold carriers that lower the bound) and two phases with an
/// empty second one, in two capture orders, step by step and deferred with
/// 1, 2 and 7 shards, the captures pushed as they are or read from their
/// bytes on 1 and 3 readers ([`read_in_order_with`]).
#[test]
fn bucket_merge_equals_the_step_by_step_absorb() {
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let originals = merge_test_captures(&settings);
    // Read back once: the reference and the pushes start from the same
    // parsed captures as the readers.
    let bytes = originals.iter().map(written).collect::<Vec<_>>();
    let members = bytes
        .iter()
        .map(|bytes| LoweredCapture::read(&VAKINT, &mut bytes.as_slice()).unwrap())
        .collect::<Vec<_>>();
    let carriers = carriers(&members);
    let modes = [
        MergeMode::Step,
        MergeMode::Deferred { shards: 1 },
        MergeMode::Deferred { shards: 2 },
        MergeMode::Deferred { shards: 7 },
    ];
    let mut cases = 0;
    for reversed in [false, true] {
        let mut members = members.clone();
        if reversed {
            members.reverse();
        }
        for second in [None, Some(Vec::new()), Some(carriers.clone())] {
            let mut all = members.clone();
            all.extend(second.clone().unwrap_or_default());
            let (reference, report, bounds) = absorb_loop(&all);
            if second.as_ref().is_some_and(|second| !second.is_empty()) {
                // The carriers lower the bound (the fold rule's case).
                assert!(bounds[all.len() - 1] < bounds[members.len() - 1]);
            }
            let all_bytes = all.iter().map(written).collect::<Vec<_>>();
            for mode in modes {
                for readers in [0, 1, 3] {
                    let mut merge = BucketMerge::with_mode(mode);
                    assert_eq!(merge.exact_through_bound(), None);
                    let mut seen = Vec::new();
                    let mut between = None;
                    if readers == 0 {
                        for capture in all.iter().cloned() {
                            merge.push(capture).unwrap();
                            seen.push(merge.exact_through_bound());
                            if merge.captures() == members.len() {
                                between = Some(merge.exact_through_bound());
                            }
                        }
                    } else {
                        // Phase one: the members through the readers; the
                        // bound read between the phases; phase two: the
                        // carriers, read in turn.
                        let (outcome, timings) = read_in_order_with(
                            readers,
                            members.len(),
                            || (),
                            |_: &mut (), index| {
                                LoweredCapture::read(&VAKINT, &mut all_bytes[index].as_slice())
                            },
                            |items| -> Result<(), StageError> {
                                for capture in items {
                                    merge.push(capture?)?;
                                    seen.push(merge.exact_through_bound());
                                }
                                Ok(())
                            },
                        );
                        outcome.unwrap();
                        assert_eq!(timings.items, members.len());
                        assert!(timings.readers >= 1 && timings.readers <= readers);
                        between = Some(merge.exact_through_bound());
                        for bytes in &all_bytes[members.len()..] {
                            merge
                                .push(LoweredCapture::read(&VAKINT, &mut bytes.as_slice()).unwrap())
                                .unwrap();
                            seen.push(merge.exact_through_bound());
                        }
                    }
                    let label = format!(
                        "reversed {reversed} second {:?} {mode:?} readers {readers}",
                        second.as_ref().map(Vec::len)
                    );
                    assert_eq!(seen, bounds, "{label}");
                    assert_eq!(between, Some(bounds[members.len() - 1]), "{label}");
                    let merged = merge.finish().unwrap();
                    assert_eq!(written(&merged.capture), written(&reference), "{label}");
                    assert_eq!(
                        merged.capture.fingerprint(),
                        reference.fingerprint(),
                        "{label}"
                    );
                    assert_eq!(merged.capture.groups, reference.groups, "{label}");
                    assert_eq!(merged.capture.remnant, reference.remnant, "{label}");
                    assert_eq!(
                        merged.capture.header.provenance, reference.header.provenance,
                        "{label}"
                    );
                    assert_eq!(merged.report, report, "{label}");
                    assert_eq!(merged.timings.captures, all.len());
                    assert_eq!(merged.timings.absorbs, all.len() - 1);
                    assert_eq!(merged.timings.refused, 0);
                    assert_eq!(merged.timings.mode, mode_name(mode));
                    cases += 1;
                }
            }
        }
    }
    assert_eq!(cases, 2 * 3 * 4 * 3);
}

/// [`MergeMode::name`] of a mode as [`BucketMerge::with_mode`] caps it.
fn mode_name(mode: MergeMode) -> &'static str {
    BucketMerge::with_mode(mode).mode().name()
}

/// A refused push (another normalisation: `Incompatible`, checked before
/// anything is taken) in the middle of a phase leaves the merge as it was:
/// the bound and the count are unchanged, later pushes and the result are
/// those of the step-by-step merge without the refused capture. An empty
/// merge finishes with `Invalid("empty bucket")`; a merge dropped in the
/// middle (with shards) stops its threads.
#[test]
fn a_refused_push_leaves_the_bucket_merge_unchanged() {
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let captures = merge_test_captures(&settings);
    let (reference, report, _) = absorb_loop(&captures);
    let mut foreign = captures[2].clone();
    foreign.header.normalization = format!("{}-other", foreign.header.normalization);
    for mode in [
        MergeMode::Step,
        MergeMode::Deferred { shards: 1 },
        MergeMode::Deferred { shards: 3 },
    ] {
        let mut merge = BucketMerge::with_mode(mode);
        for (index, capture) in captures.iter().enumerate() {
            if index == 5 {
                let (bound, count) = (merge.exact_through_bound(), merge.captures());
                let refused = merge.push(foreign.clone());
                assert!(
                    matches!(
                        refused,
                        Err(StageError::Incompatible {
                            field: "normalization",
                            ..
                        })
                    ),
                    "{mode:?}: {refused:?}"
                );
                assert_eq!(
                    (merge.exact_through_bound(), merge.captures()),
                    (bound, count)
                );
            }
            merge.push(capture.clone()).unwrap();
        }
        let merged = merge.finish().unwrap();
        assert_eq!(written(&merged.capture), written(&reference), "{mode:?}");
        assert_eq!(merged.report, report, "{mode:?}");
        assert_eq!(merged.timings.refused, 1);
        assert_eq!(merged.timings.captures, captures.len());

        assert!(matches!(
            BucketMerge::with_mode(mode).finish(),
            Err(StageError::Invalid(text)) if text == "empty bucket"
        ));
        // Cancellation: dropped after a few pushes.
        let mut dropped = BucketMerge::with_mode(mode);
        for capture in captures.iter().take(4) {
            dropped.push(capture.clone()).unwrap();
        }
        drop(dropped);
    }
}

/// The settings choose the mode: request-level concurrency off is the
/// step-by-step merge; on (licensed) the deferred merge on
/// `min(n_cores, 16)` shards.
#[test]
fn the_bucket_merge_mode_follows_the_settings() {
    let base = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    assert_eq!(MergeMode::from_settings(&base), MergeMode::Step);
    assert_eq!(BucketMerge::new(&base).mode(), MergeMode::Step);
    let on = concurrent(&base, 4);
    let licensed = crate::rustred_evaluation::p_concurrency::plan(&on, usize::MAX).is_some();
    if licensed {
        assert_eq!(
            MergeMode::from_settings(&on),
            MergeMode::Deferred {
                shards: on.n_cores.min(16)
            }
        );
    } else {
        assert_eq!(MergeMode::from_settings(&on), MergeMode::Step);
    }
    assert_eq!(MergeMode::Step.name(), "step");
    assert_eq!(MergeMode::Deferred { shards: 1 }.name(), "deferred");
    assert_eq!(MergeMode::Deferred { shards: 4 }.name(), "sharded");
}

/// What a reader thread of [`read_in_order_with`] runs with: the caller's
/// Symbolica resource budgets, vakint request scopes (cancellation) and
/// route-census strict scope are carried, and its route counts reach the
/// consuming thread; the key-dump context (like the other thread-local state
/// the documentation lists as not carried) is the reader's own. `init` runs
/// once per reader, and with one reader on the calling thread.
#[test]
fn reader_threads_carry_the_documented_state() {
    use crate::p_integral::route_census::{self, Site};
    use symbolica::utils::resources::{ResourceBudget, ResourceLimits};
    let caller = std::thread::current().id();
    let read_all = |readers: usize, read: &(dyn Fn(usize) -> bool + Sync)| {
        let (seen, timings) = read_in_order_with(
            readers,
            12,
            || (),
            |_: &mut (), index| read(index),
            |items| items.collect::<Vec<_>>(),
        );
        assert_eq!(seen.len(), 12);
        (seen, timings.readers)
    };
    for readers in [1, 3] {
        // Budgets: an elapsed limit of zero fails every checkpoint.
        let expired = ResourceBudget::new(ResourceLimits {
            max_process_rss_bytes: None,
            max_elapsed: Some(std::time::Duration::ZERO),
        });
        let (seen, _) = expired.run(|| {
            read_all(readers, &|_| {
                symbolica::utils::resources::checkpoint().is_err()
            })
        });
        assert!(
            seen.iter().all(|failed| *failed),
            "budget, {readers} readers"
        );
        let (seen, _) = read_all(readers, &|_| {
            symbolica::utils::resources::checkpoint().is_err()
        });
        assert!(seen.iter().all(|failed| !*failed));
        // Request scopes: vakint's checkpoint sees a cancelled request.
        let cancelled = crate::Cancellation::default();
        cancelled.cancel();
        let (seen, _) = cancelled
            .run_coarse(|| read_all(readers, &|_| crate::execution::checkpoint().is_err()));
        assert!(
            seen.iter().all(|failed| *failed),
            "request, {readers} readers"
        );
        // The strict scope.
        let (seen, _) =
            route_census::in_strict_scope(|| read_all(readers, &|_| route_census::in_scope()));
        assert!(
            seen.iter().all(|strict| *strict),
            "strict, {readers} readers"
        );
        let (seen, _) = read_all(readers, &|_| route_census::in_scope());
        assert!(seen.iter().all(|strict| !*strict));
        // Route counts recorded while reading are the consuming thread's.
        route_census::reset();
        read_all(readers, &|_| {
            route_census::route(Site::RaisedCut);
            true
        });
        assert_eq!(
            route_census::take().get(Site::RaisedCut.key()).copied(),
            Some(12),
            "route counts, {readers} readers"
        );
        // Not carried: the key-dump context.
        let _keys =
            crate::rustred_evaluation::p_integral::key_dump_context_set(Some("caller".to_owned()));
        let (seen, used) = read_all(readers, &|_| {
            crate::rustred_evaluation::p_integral::key_dump_context_now().is_some()
        });
        if used > 1 {
            assert!(
                seen.iter().all(|carried| !*carried),
                "key-dump context carried"
            );
        }
        // `init` once per reader; one reader reads on the calling thread.
        let inits = std::sync::Mutex::new(Vec::new());
        let (_, timings) = read_in_order_with(
            readers,
            12,
            || inits.lock().unwrap().push(std::thread::current().id()),
            |_: &mut (), index| index,
            |items| items.count(),
        );
        let inits = inits.into_inner().unwrap();
        assert!(!inits.is_empty() && inits.len() <= timings.readers);
        if timings.readers == 1 {
            assert_eq!(inits, vec![caller]);
        } else {
            assert!(!inits.contains(&caller));
        }
    }
}

/// A consumer that stops at the first failed item: the items after it are
/// not taken, the readers stop within their window, and the timings count
/// the items taken.
#[test]
fn reading_in_order_stops_at_the_first_failed_item() {
    for readers in [1, 2, 5] {
        let reads = std::sync::atomic::AtomicUsize::new(0);
        let (outcome, timings) = read_in_order_with(
            readers,
            1000,
            || (),
            |_: &mut (), index| {
                reads.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                if index == 7 {
                    Err(format!("item {index}"))
                } else {
                    Ok(index)
                }
            },
            |items| -> Result<usize, String> {
                let mut sum = 0;
                for item in items {
                    sum += item?;
                }
                Ok(sum)
            },
        );
        assert_eq!(outcome, Err("item 7".to_owned()));
        assert_eq!(timings.items, 8);
        let reads = reads.into_inner();
        assert!(
            reads >= 8 && reads <= 8 + 4 * timings.readers + timings.readers,
            "{reads}"
        );
    }
}

/// The variable that makes [`reader_order_child`] run (else it passes at
/// once): `<input directory>\t<readers>\t<output directory>`.
const READER_ORDER_CHILD: &str = "VAKINT_TEST_READER_ORDER_CHILD";

/// The merged, reduced and series bytes and the merge report of a bucket
/// do not depend on the number of readers, also when later captures
/// introduce new symbols, so that parsing on several threads registers them
/// in another order and the channels of a context are ordered differently in
/// memory (the case where the order of the requests inside a context
/// changes). Each run is a fresh process (the symbol table is per process):
/// the files carry spectator symbols no process has seen before, one per
/// file; one reader registers them in file order, four readers (each item
/// delayed so that the last file is parsed first) in the reverse order.
#[test]
fn every_reader_count_writes_the_same_bytes_with_new_symbols() {
    let settings = rustred(4, LoopNormalizationFactor::FMFTandMATAD);
    let bases = merge_bases(&settings);
    let directory = tempfile::tempdir().unwrap();
    let input = directory.path().join("in");
    std::fs::create_dir_all(&input).unwrap();
    for (index, base) in [0, 0, 1 % bases.len(), 0].into_iter().enumerate() {
        // Scaled apart: every file's requests have their own digests.
        let mut capture = bases[base].clone();
        capture.scale(&Rational::from(index as i64 + 1)).unwrap();
        let (header, mut body) = codec::split_lowered(&written(&capture));
        let fresh = format!("vkmergefresh{index}");
        for channel in &mut body.channels {
            let spectator = body.atoms[channel.spectator as usize].clone();
            body.atoms.push(format!("({spectator})*{fresh}"));
            channel.spectator = (body.atoms.len() - 1) as u64;
        }
        std::fs::write(
            input.join(format!("c{index}.lowered.vks")),
            codec::seal_lowered_for_tests(&header, &body),
        )
        .unwrap();
    }
    let run = |readers: usize| {
        let output = directory.path().join(format!("out{readers}"));
        let child = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "p_integral::stages::tests::reader_order_child",
                "--exact",
                "--nocapture",
                "--test-threads",
                "1",
            ])
            .env(
                READER_ORDER_CHILD,
                format!("{}\t{readers}\t{}", input.display(), output.display()),
            )
            .output()
            .unwrap();
        assert!(
            child.status.success() && output.join("series.txt").exists(),
            "child with {readers} readers: {}\n{}",
            String::from_utf8_lossy(&child.stdout),
            String::from_utf8_lossy(&child.stderr)
        );
        output
    };
    let one = run(1);
    let four = run(4);
    for file in [
        "merged.lowered.vks",
        "reduced.vks",
        "series.txt",
        "report.json",
    ] {
        assert_eq!(
            std::fs::read(one.join(file)).unwrap(),
            std::fs::read(four.join(file)).unwrap(),
            "{file}"
        );
    }
    let text =
        |output: &std::path::Path, file: &str| std::fs::read_to_string(output.join(file)).unwrap();
    // The same requests (in another order inside the contexts when the
    // four readers ran on four threads).
    let sorted = |output: &std::path::Path| {
        let mut lines = text(output, "requests.txt")
            .lines()
            .map(str::to_owned)
            .collect::<Vec<_>>();
        lines.sort();
        lines
    };
    assert_eq!(sorted(&one), sorted(&four));
    if text(&four, "readers.txt") != "1" {
        assert_ne!(text(&one, "order.txt"), text(&four, "order.txt"));
    }
}

/// The child of [`every_reader_count_writes_the_same_bytes_with_new_symbols`]
/// (runs only with [`READER_ORDER_CHILD`] set): read the files of the input
/// directory in name order on the given readers (with more than one, item
/// `i` waits `150 ms × (3 − i)` before it is parsed, so the last file
/// registers its symbols first), merge them (step by step with one reader,
/// deferred on three shards otherwise), reduce, finalise, and write the
/// merged capture, the reduced capture, the series, the report, the readers
/// used, the in-memory order of the files' channels and the request digests
/// in request order.
#[test]
fn reader_order_child() {
    let Ok(arguments) = std::env::var(READER_ORDER_CHILD) else {
        return;
    };
    let fields = arguments.split('\t').collect::<Vec<_>>();
    let (input, readers, output) = (
        std::path::Path::new(fields[0]),
        fields[1].parse::<usize>().unwrap(),
        std::path::Path::new(fields[2]),
    );
    let mut files = std::fs::read_dir(input)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .collect::<Vec<_>>();
    files.sort();
    let mode = if readers > 1 {
        MergeMode::Deferred { shards: 3 }
    } else {
        MergeMode::Step
    };
    let mut merge = BucketMerge::with_mode(mode);
    let (outcome, timings) = read_in_order_with(
        readers,
        files.len(),
        || (),
        |_: &mut (), index| {
            if readers > 1 {
                std::thread::sleep(std::time::Duration::from_millis(
                    150 * (files.len() - 1 - index) as u64,
                ));
            }
            let bytes = std::fs::read(&files[index]).unwrap();
            LoweredCapture::read(&VAKINT, &mut bytes.as_slice())
        },
        |items| -> Result<(), StageError> {
            for capture in items {
                merge.push(capture?)?;
            }
            Ok(())
        },
    );
    outcome.unwrap();
    let merged = merge.finish().unwrap();
    let settings = merged
        .capture
        .header()
        .bucket_settings(&rustred(4, LoopNormalizationFactor::MSbar))
        .unwrap();
    let (reduced, stats) = reduce(
        &VAKINT,
        &settings,
        &merged.capture,
        &ReduceOptions::default(),
    )
    .unwrap();
    let options = FinalizeOptions::new(merged.capture.exact_through_bound().unwrap());
    let (series, _) = finalize(&VAKINT, &settings, &reduced, &options).unwrap();
    std::fs::create_dir_all(output).unwrap();
    std::fs::write(output.join("merged.lowered.vks"), written(&merged.capture)).unwrap();
    let mut bytes = Vec::new();
    reduced.write(&mut bytes).unwrap();
    std::fs::write(output.join("reduced.vks"), bytes).unwrap();
    std::fs::write(output.join("series.txt"), series.write_text()).unwrap();
    std::fs::write(
        output.join("report.json"),
        serde_json::to_string(&merged.report).unwrap(),
    )
    .unwrap();
    std::fs::write(output.join("readers.txt"), timings.readers.to_string()).unwrap();
    let order = merged
        .capture
        .groups
        .values()
        .flat_map(|group| group.folded.keys())
        .filter_map(|channel| {
            let text = channel.coefficient.to_canonical_string();
            (0..files.len()).find(|index| text.contains(&format!("vkmergefresh{index}")))
        })
        .map(|index| index.to_string())
        .collect::<Vec<_>>()
        .join(" ");
    std::fs::write(output.join("order.txt"), order).unwrap();
    let requests = stats
        .per_request
        .iter()
        .map(|request| {
            format!(
                "{} {} {}",
                request.loops, request.input_pairs, request.digest
            )
        })
        .collect::<Vec<_>>();
    std::fs::write(output.join("requests.txt"), requests.join("\n")).unwrap();
}
