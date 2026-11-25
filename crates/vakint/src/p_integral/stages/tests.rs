//! WP1 acceptance: capture 1 on the integer-power paths equals the inline
//! entry points exactly, with exactly-once terminal accounting.
//!
//! Exactness criterion (EQ) for a control value `a` and a staged value `b`:
//! `(a − b).expand().is_zero()` AND equal canonical strings of `a.expand()`
//! and `b.expand()`.

use std::collections::BTreeSet;
use std::sync::LazyLock;

use symbolica::atom::{Atom, AtomCore};

use super::*;
use crate::p_integral::BoundaryPattern;
use crate::utils::vakint_macros::vk_parse;
use crate::{EvaluationOrder, RustRedEvaluationOptions};

static VAKINT: LazyLock<Vakint> = LazyLock::new(|| Vakint::new().unwrap());

const BUBBLE: &str = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))";
const KITE: &str = "topo(prop(1,edge(2,4),k(1),0,1)*prop(2,edge(3,4),k(2),0,1)*prop(3,edge(4,1),k(1)+k(2),0,1)*prop(4,edge(3,2),k(1)+p(1),0,1)*prop(5,edge(1,3),k(1)+k(2)+p(1),0,1))";
/// The kite with a numerator line (power −1; lowered after normalisation).
const KITE_NUMERATOR_LINE: &str = "topo(prop(1,edge(2,4),k(1),0,1)*prop(2,edge(3,4),k(2),0,1)*prop(3,edge(4,1),k(1)+k(2),0,-1)*prop(4,edge(3,2),k(1)+p(1),0,1)*prop(5,edge(1,3),k(1)+k(2)+p(1),0,1))";
/// A coefficient beyond the direct reader's machine integers.
const LARGE_COEFFICIENT: &str = "123456789012345678901234567890123/7";
const LARGE_NUMERATOR: &str =
    "123456789012345678901234567890123/7*dot(k(1),p(1))*dot(k(2),k(2))+dot(k(1),k(2))";
const NESTED: &str = "topo(prop(1,edge(0,3),k(1),0,1)*prop(2,edge(0,1),p(1)-k(1),0,1)*prop(3,edge(3,1),k(2),0,1)*prop(4,edge(3,1),k(1)-k(2),0,1))";

fn parse(text: &str) -> Atom {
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
fn assert_eq_exact(what: &str, control: &Atom, staged: &Atom) {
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

fn sum(values: Vec<Atom>) -> Atom {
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
    assert_eq!(sorted, stats.dispositions, "{what}: dispositions not sorted");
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
            (
                closure(1, "mUV^2"),
                direct(KITE, LARGE_NUMERATOR, 2),
            ),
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
        pattern(
            BUBBLE,
            1,
            vec![(0, "1"), (1, "dot(p(1),p(1))")],
        ),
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
        eprintln!("staged_direct {name}: {}", if ok { "EQ" } else { "same error" });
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
        }
        let ok = assert_same_outcome(&name, control, staged.map(|(value, _, _)| value));
        assert!(ok || !must, "{name}: the control failed");
        eprintln!("staged_boundary {name}: {}", if ok { "EQ" } else { "same error" });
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
                    keys.iter()
                        .filter(|(_, value)| !value.is_zero())
                        .map(move |((presentation, powers), value)| {
                            (
                                channel.loops,
                                channel.scale_power,
                                channel.coefficient.clone(),
                                basis.clone(),
                                presentation.0,
                                powers.clone(),
                                value.clone(),
                            )
                        })
                })
            })
            .collect::<Vec<_>>();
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
        let zero_free = lowered
            .folded()
            .values()
            .all(|inputs| inputs.by_basis.values().flatten().all(|(_, value)| !value.is_zero()));
        if zero_free {
            assert_eq!(rebuilt.fingerprint(), lowered.fingerprint(), "{name}: fingerprint");
        } else {
            eprintln!("capture_rows {name}: the key plan holds zero values (dropped by the capture)");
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
        (c.clone(), parse("topo(prop(1,edge(1,2),k(1),0,1))*dot(k(1),k(1))")),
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
        .find(|(path, outcome)| path.input == 5 && *outcome == Outcome::Remnant(RemnantReason::Local))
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
        (InputPath::term(1, 0, 0), Outcome::Zero(ZeroReason::Scaleless)),
        (InputPath::part(2, 0), Outcome::Remnant(RemnantReason::Local)),
        (InputPath::term(3, 0, 0), Outcome::Rows),
        (InputPath::term(4, 0, 0), Outcome::Zero(ZeroReason::Scaleless)),
    ];
    let mut expected = expected;
    let mut five = vec![(local5, Outcome::Remnant(RemnantReason::Local)), (rows5, Outcome::Rows)];
    five.sort();
    expected.extend(five);
    assert_eq!(leaves, expected);
    assert!(stats.dispositions.iter().all(|leaf| leaf.origin == "graph=test"));
    assert_eq!(stats.accounting.inputs, 6);
    assert_eq!(stats.accounting.leaves, 7);
    assert_eq!(
        (stats.accounting.rows, stats.accounting.remnant, stats.accounting.zero),
        (2, 2, 3)
    );
    assert_eq!(capture.remnant().counts.get(&RemnantReason::Local), Some(&2));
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
    let (capture, stats) =
        lower(&VAKINT, &settings, StageInput::Direct(&inputs), &strict).unwrap();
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
            assert_eq!(disposition.outcome, Outcome::Remnant(RemnantReason::Analytic));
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
    assert_eq!(capture.remnant().counts.get(&RemnantReason::Local), Some(&1));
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
    assert!(refused(&forcer_first, FoldMode::Coefficient, "direct", false));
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
