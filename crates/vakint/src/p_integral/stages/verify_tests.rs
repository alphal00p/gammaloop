//! Adversarial verification of the external review 3 fix round (step 2 of
//! the round): depth associativity over random merge trees, validity
//! certificates against the exact (deep) truth, Retain values with ε-tags in
//! sums and products, and analytic markers hidden in blocks, powers and
//! spectators on all three staged entries.

use std::sync::LazyLock;

use symbolica::atom::{Atom, AtomCore};

use super::tests::{assert_eq_exact, parse};
use super::*;
use crate::p_integral::{BoundaryOptions, BoundaryPattern, DirectClosureInput, RemainderBoundary};
use crate::{EvaluationOrder, RustRedEvaluationOptions};

static VAKINT: LazyLock<Vakint> = LazyLock::new(|| Vakint::new().unwrap());

const BUBBLE: &str = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))";

fn settings(terms: i64, normalization: LoopNormalizationFactor, mode: RustRedMasterMode) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions { master_mode: mode },
        )]),
        integral_normalization_factor: normalization,
        n_cores: 1,
        number_of_terms_in_epsilon_expansion: terms,
        use_dot_product_notation: true,
        ..Default::default()
    }
}

fn closure() -> MassiveClosure {
    MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse("1"),
        power: 2,
    }
}

fn lowered(
    settings: &VakintSettings,
    inputs: &[(MassiveClosure, Atom)],
    validity: InputValidity,
) -> LoweredCapture {
    lower(
        &VAKINT,
        settings,
        StageInput::Closures(inputs),
        &LowerOptions {
            inputs: validity,
            ..LowerOptions::default()
        },
    )
    .unwrap()
    .0
}

fn bytes_of(capture: &LoweredCapture) -> Vec<u8> {
    let mut bytes = Vec::new();
    capture.write(&mut bytes).unwrap();
    bytes
}

/// A deterministic xorshift generator (no dependency).
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

/// Merge `captures` along a random binary tree, with a random file round
/// trip (binary or text) at some inner nodes.
fn random_tree(rng: &mut Rng, mut captures: Vec<LoweredCapture>) -> LoweredCapture {
    while captures.len() > 1 {
        let i = rng.below(captures.len());
        let left = captures.swap_remove(i);
        let j = rng.below(captures.len());
        let right = captures.swap_remove(j);
        let mut sum = left;
        sum.absorb(right).unwrap();
        let sum = match rng.below(4) {
            0 => LoweredCapture::read(&VAKINT, &mut bytes_of(&sum).as_slice()).unwrap(),
            1 => LoweredCapture::read_text(&VAKINT, &sum.write_text()).unwrap(),
            _ => sum,
        };
        captures.push(sum);
    }
    captures.pop().unwrap()
}

/// Step 2: over at least 200 random multisets of captures (three row maps,
/// both signs, depths 3 to 6, exact or certified inputs, so that rows cancel
/// to zero in many merges), every random permutation and merge tree with
/// random file round trips gives the bound, fingerprint and written bytes of
/// the canonical merge, and the bucket's pre-reduction required-order
/// decision at `bound` and `bound + 1` does not depend on the input order.
#[test]
fn depth_is_a_function_of_the_multiset_over_random_merge_trees() {
    let rows = [
        "topo(P1L(p(1),3,1))",
        "topo(P1L(p(1),2,2))",
        "topo(P1L(p(1),2,1))*stage_verify::nf",
    ];
    let mut pool = Vec::new();
    for (index, row) in rows.iter().enumerate() {
        for terms in 3..=6 {
            for sign in [1, -1] {
                let settings = settings(
                    terms,
                    LoopNormalizationFactor::FMFTandMATAD,
                    RustRedMasterMode::Symbolic,
                );
                let validity = if (index + terms as usize) % 3 == 0 {
                    InputValidity::PerInput(vec![InputCertificate::ExactThrough(terms - 4)])
                } else {
                    InputValidity::AllExact
                };
                let input = [(closure(), parse(row) * Atom::num(sign))];
                pool.push(lowered(&settings, &input, validity));
            }
        }
    }
    let settings = settings(
        4,
        LoopNormalizationFactor::FMFTandMATAD,
        RustRedMasterMode::Symbolic,
    );
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let (mut cases, mut cancelled, mut refusals) = (0, 0, 0);
    while cases < 220 {
        // A multiset: 2 to 6 members, often a member with its negative.
        let size = 2 + rng.below(5);
        let mut members = Vec::new();
        while members.len() < size {
            let index = rng.below(pool.len());
            members.push(index);
            if rng.below(2) == 0 && members.len() < size {
                members.push(index ^ 1);
            }
        }
        members.sort();
        let canonical = members
            .iter()
            .map(|index| pool[*index].clone())
            .reduce(|mut sum, next| {
                sum.absorb(next).unwrap();
                sum
            })
            .unwrap();
        let expected = (
            canonical.exact_through_bound(),
            canonical.fingerprint(),
            bytes_of(&canonical),
        );
        // The bound is the minimum over the members.
        assert_eq!(
            expected.0,
            members
                .iter()
                .filter_map(|index| pool[*index].exact_through_bound())
                .min(),
            "case {cases}: the bound is not the minimum over the contributions"
        );
        if canonical.rows().next().is_none() {
            cancelled += 1;
        }
        for _ in 0..3 {
            let mut order = members.clone();
            for i in (1..order.len()).rev() {
                order.swap(i, rng.below(i + 1));
            }
            let captures = order.iter().map(|index| pool[*index].clone()).collect();
            let merged = random_tree(&mut rng, captures);
            assert_eq!(merged.exact_through_bound(), expected.0, "case {cases}: bound");
            assert_eq!(merged.fingerprint(), expected.1, "case {cases}: fingerprint");
            if bytes_of(&merged) != expected.2 {
                let (left, right) = (canonical.write_text(), merged.write_text());
                let difference = left
                    .lines()
                    .zip(right.lines())
                    .filter(|(a, b)| a != b)
                    .take(6)
                    .collect::<Vec<_>>();
                panic!(
                    "case {cases}: bytes differ (members {members:?}, order {order:?}); text equal {}; first differing lines {difference:#?}",
                    left == right
                );
            }
            // The bucket's decision above the bound: refused before any
            // reduction, whatever the stream order.
            let bound = expected.0.unwrap();
            let decision = reduce_and_finalize_bucket(
                &VAKINT,
                &settings,
                order.iter().map(|index| Ok(pool[*index].clone())),
                &ReduceOptions::default(),
                &FinalizeOptions::new(bound + 1),
            );
            assert!(
                matches!(
                    &decision,
                    Err(StageError::DepthBelowRequired { exact_through, .. }) if *exact_through == bound
                ),
                "case {cases}: {:?}",
                decision.as_ref().err()
            );
            refusals += 1;
        }
        // Acceptance at the bound, in two stream orders, for some cases.
        if cases % 20 == 0 {
            let bound = expected.0.unwrap();
            let mut digests = Vec::new();
            for reversed in [false, true] {
                let mut order = members.clone();
                if reversed {
                    order.reverse();
                }
                let output = reduce_and_finalize_bucket(
                    &VAKINT,
                    &settings,
                    order.iter().map(|index| Ok(pool[*index].clone())),
                    &ReduceOptions::default(),
                    &FinalizeOptions::new(bound),
                )
                .unwrap();
                assert_eq!(output.series.exact_through, bound);
                digests.push((output.series.digest(), output.reduced.fingerprint()));
            }
            assert_eq!(digests[0], digests[1], "case {cases}: accepted outputs");
        }
        cases += 1;
    }
    eprintln!(
        "random merge trees: {cases} multisets x 3 orders and trees, {cancelled} cancelled to zero rows, {refusals} order-independent refusals"
    );
    assert!(cancelled > 10, "too few cancellations exercised: {cancelled}");
}

/// The staged series of `BUBBLE * supplied` under `validity` at the
/// capture's bound, and that bound.
fn certified_series(
    shallow: &VakintSettings,
    inputs: &[(MassiveClosure, Atom)],
    validity: InputValidity,
) -> (i64, SeriesCapture) {
    let capture = lowered(shallow, inputs, validity);
    let bound = capture.exact_through_bound().unwrap();
    let (reduced, _) = reduce(&VAKINT, shallow, &capture, &ReduceOptions::default()).unwrap();
    let (series, _) = finalize(&VAKINT, shallow, &reduced, &FinalizeOptions::new(bound)).unwrap();
    assert_eq!(series.exact_through, bound);
    (bound, series)
}

/// The deep truth: `BUBBLE * truth` (exact) at many ε terms.
fn deep_truth(truth: &[&str]) -> SeriesCapture {
    let deep = settings(8, LoopNormalizationFactor::MSbar, RustRedMasterMode::Symbolic);
    let inputs = truth
        .iter()
        .map(|coefficient| (closure(), parse(BUBBLE) * parse(coefficient)))
        .collect::<Vec<_>>();
    let capture = lowered(&deep, &inputs, InputValidity::AllExact);
    let bound = capture.exact_through_bound().unwrap();
    let (reduced, _) = reduce(&VAKINT, &deep, &capture, &ReduceOptions::default()).unwrap();
    finalize(&VAKINT, &deep, &reduced, &FinalizeOptions::new(bound))
        .unwrap()
        .0
}

/// Step 2: validity certificates against the exact truth. For each case the
/// caller supplies a truncation of the true coefficient with a certificate;
/// the staged series at the certified bound equals the deep evaluation of
/// the true coefficient truncated there. Cases: a truncated coefficient, a
/// coefficient with poles (exact, and truncated), the product of two
/// truncated factors, an exact pole factor times a truncated hole, an
/// all-zero known prefix (a zero input with a certificate, merged with an
/// exact contribution). A certificate that claims more than the supplied
/// series has is trusted (the stages cannot see the omitted tail): its value
/// differs from the truth, as it must. Captures without certificates are
/// refused by a bucket that requires them, also after a merge with
/// certified ones.
#[test]
fn certificates_reproduce_the_exact_truth() {
    let shallow = settings(3, LoopNormalizationFactor::MSbar, RustRedMasterMode::Symbolic);
    let bubble = parse(BUBBLE);
    let one = |supplied: &str| vec![(closure(), &bubble * parse(supplied))];
    let cases: Vec<(&str, Vec<&str>, Vec<(MassiveClosure, Atom)>, InputValidity, i64)> = vec![
        (
            "truncated 1+O(eps)",
            vec!["1+ε"],
            one("1"),
            InputValidity::PerInput(vec![InputCertificate::ExactThrough(0)]),
            -2,
        ),
        (
            "truncated 1+eps+O(eps^2)",
            vec!["1+ε+ε^2"],
            one("1+ε"),
            InputValidity::PerInput(vec![InputCertificate::ExactThrough(1)]),
            -1,
        ),
        (
            "exact coefficient with a double pole",
            vec!["1/ε^2"],
            one("1/ε^2"),
            InputValidity::AllExact,
            0,
        ),
        (
            "exact coefficient with a pole, as a product certificate",
            vec!["(1+2*ε)/ε"],
            one("(1+2*ε)/ε"),
            InputValidity::PerInput(vec![InputCertificate::Product(vec![
                FactorValidity::exact(-1),
            ])]),
            0,
        ),
        (
            "truncated coefficient with a pole",
            vec!["1/ε+2+3*ε"],
            one("1/ε+2"),
            InputValidity::PerInput(vec![InputCertificate::ExactThrough(0)]),
            -2,
        ),
        (
            "product of two truncated factors",
            vec!["(1+ε)*(1+ε+ε^2)"],
            one("1*(1+ε)"),
            InputValidity::PerInput(vec![InputCertificate::Product(vec![
                FactorValidity::truncated(0, 0),
                FactorValidity::truncated(0, 1),
            ])]),
            -2,
        ),
        (
            "exact pole factor times a truncated hole",
            vec!["(1/ε)*(1+ε+ε^2)"],
            one("1/ε"),
            InputValidity::PerInput(vec![InputCertificate::Product(vec![
                FactorValidity::exact(-1),
                FactorValidity::truncated(0, 0),
            ])]),
            -3,
        ),
    ];
    for (name, truth, supplied, validity, expected_bound) in cases {
        let (bound, series) = certified_series(&shallow, &supplied, validity);
        assert_eq!(bound, expected_bound, "{name}: bound");
        let truth = deep_truth(&truth);
        assert!(truth.exact_through >= bound, "{name}: the deep truth is too shallow");
        assert_eq_exact(
            name,
            &truth.truncated(bound).to_atom(),
            &series.truncated(bound).to_atom(),
        );
        eprintln!("certificate {name}: bound {bound}, equal to the deep truth there");
    }
    // An all-zero known prefix: the coefficient ε^2 supplied as 0, exact
    // through ε^1, in the same bucket as an exact contribution 1. Its
    // integral must be known: the ordinary entry (an Atom 0) refuses it, the
    // direct entry carries its topology.
    let certificate = InputValidity::PerInput(vec![InputCertificate::ExactThrough(1)]);
    let refused = lower(
        &VAKINT,
        &shallow,
        StageInput::Closures(&[(closure(), Atom::Zero)]),
        &LowerOptions {
            inputs: certificate.clone(),
            ..LowerOptions::default()
        },
    );
    assert!(
        matches!(&refused, Err(StageError::Precondition(text)) if text.contains("zero input")),
        "{:?}",
        refused.as_ref().err()
    );
    let direct = [(
        closure(),
        DirectClosureInput {
            topology: bubble.clone(),
            numerator: Atom::Zero,
            routing: vec![
                (parse("k(1)"), parse("k(1)")),
                (parse("p(1)"), parse("p(1)")),
            ],
        },
    )];
    let zero = lower(
        &VAKINT,
        &shallow,
        StageInput::Direct(&direct),
        &LowerOptions {
            inputs: certificate,
            ..LowerOptions::default()
        },
    )
    .unwrap()
    .0;
    let exact = lowered(&shallow, &one("1"), InputValidity::AllExact);
    for (left, right) in [(&zero, &exact), (&exact, &zero)] {
        let mut sum = left.clone();
        sum.absorb(right.clone()).unwrap();
        let bound = sum.exact_through_bound().unwrap();
        assert_eq!(bound, -1, "all-zero prefix: the zero input's certificate is lost");
        let (reduced, _) = reduce(&VAKINT, &shallow, &sum, &ReduceOptions::default()).unwrap();
        let (series, _) =
            finalize(&VAKINT, &shallow, &reduced, &FinalizeOptions::new(bound)).unwrap();
        let truth = deep_truth(&["ε^2", "1"]);
        assert_eq_exact(
            "all-zero prefix",
            &truth.truncated(bound).to_atom(),
            &series.truncated(bound).to_atom(),
        );
        let back = LoweredCapture::read(&VAKINT, &mut bytes_of(&sum).as_slice()).unwrap();
        assert_eq!(back.exact_through_bound(), Some(-1));
    }
    // A certificate that claims more than the supplied series has: trusted.
    let (bound, series) = certified_series(
        &shallow,
        &one("1"),
        InputValidity::PerInput(vec![InputCertificate::ExactThrough(3)]),
    );
    assert_eq!(bound, 0);
    let truth = deep_truth(&["1+ε"]);
    assert!(
        !(truth.truncated(bound).to_atom() - series.truncated(bound).to_atom())
            .expand()
            .is_zero(),
        "an over-claiming certificate cannot give the truth"
    );
    // Captures without certificates in a bucket that requires them.
    let unstated = lowered(&shallow, &one("1"), InputValidity::Unstated);
    let certified = lowered(
        &shallow,
        &one("1"),
        InputValidity::PerInput(vec![InputCertificate::ExactThrough(0)]),
    );
    for stream in [
        vec![unstated.clone()],
        vec![certified.clone(), unstated.clone()],
        vec![unstated.clone(), certified.clone()],
    ] {
        let result = reduce_and_finalize_bucket(
            &VAKINT,
            &shallow,
            stream.into_iter().map(Ok),
            &ReduceOptions::default(),
            &FinalizeOptions::new(-2).requiring_stated_inputs(),
        );
        assert!(
            matches!(&result, Err(StageError::Precondition(text)) if text.contains("unstated")),
            "{:?}",
            result.as_ref().err()
        );
    }
    reduce_and_finalize_bucket(
        &VAKINT,
        &shallow,
        [Ok(certified)],
        &ReduceOptions::default(),
        &FinalizeOptions::new(-2).requiring_stated_inputs(),
    )
    .unwrap();
}

/// Step 2: Retain values with `PG`, `PGamma`, `PMaster`, `PResidual` in sums
/// and products are kept whole by construction, addition, text round trip
/// and truncation; the full Retain chain of an input with two ε-tags equals
/// the inline control untruncated, and truncation keeps it whole.
#[test]
fn retain_tags_in_sums_and_products_are_kept_whole() {
    let symbolic = settings(4, LoopNormalizationFactor::FMFTandMATAD, RustRedMasterMode::Symbolic);
    let header = StageHeader::of(&VAKINT, &symbolic).unwrap();
    let epsilon = settings_symbol("ε");
    let values = [
        "PG(0,0)*PGamma(-1)",
        "ε*PMaster(no)*PG(0,0)+1/ε",
        "(1+ε)*PResidual(KITE,1,1,1,3,1)",
        "PGamma(1)^2*ε^3+PG(0,0)^2*ε^2",
        "PMaster(no)/PG(0,0)",
    ];
    for text in values {
        let value = parse(text);
        let series = SeriesCapture::from_atom(header.clone(), &value, epsilon, 0).unwrap();
        assert!(!series.is_laurent(), "{text}");
        for order in -3..=2 {
            assert_eq_exact(text, &value, &series.truncated(order).to_atom());
        }
        let back = SeriesCapture::read_text(&series.write_text()).unwrap();
        assert_eq_exact(text, &value, &back.truncated(-2).to_atom());
        for other in values {
            let mut sum = series.clone();
            sum.add(&SeriesCapture::from_atom(header.clone(), &parse(other), epsilon, 0).unwrap())
                .unwrap();
            assert!(!sum.is_laurent(), "{text} + {other}");
            assert_eq_exact(
                &format!("{text} + {other}"),
                &(parse(text) + parse(other)),
                &sum.truncated(-1).to_atom(),
            );
        }
    }
    let retain = settings(4, LoopNormalizationFactor::FMFTandMATAD, RustRedMasterMode::Retain);
    let inputs = [(closure(), parse(BUBBLE) * parse("ε*PG(0,0)*PGamma(1)"))];
    let capture = lowered(&retain, &inputs, InputValidity::AllExact);
    let (reduced, _) = reduce(&VAKINT, &retain, &capture, &ReduceOptions::default()).unwrap();
    let (series, _) = finalize(&VAKINT, &retain, &reduced, &FinalizeOptions::new(-1)).unwrap();
    assert!(!series.is_laurent());
    let control = MassiveClosure::evaluate_batch(&VAKINT, &retain, &inputs)
        .unwrap()
        .pop()
        .unwrap();
    assert_eq_exact("retain chain", &control, &series.to_atom());
    assert_eq_exact("retain chain truncated", &control, &series.truncated(-1).to_atom());
}

const PINCHED: &str = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(1,2),p(1)-k(1),0,0))";

fn routing() -> Vec<(Atom, Atom)> {
    vec![
        (parse("k(1)"), parse("k(1)")),
        (parse("p(1)"), parse("p(1)")),
    ]
}

/// Step 2: analytic markers (and a non-polynomial loop factor) hidden in a
/// power, a spectator product and a boundary block on a pinched cut: no
/// staged entry records zero. Under `capture_only` an analytic case is
/// refused (or fails as the control does); with remnants allowed every
/// entry equals the ordinary control or fails as it does.
#[test]
fn hidden_markers_are_never_zero_on_any_entry() {
    let settings = settings(3, LoopNormalizationFactor::FMFTandMATAD, RustRedMasterMode::Symbolic);
    let closure = MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse("M2"),
        power: 2,
    };
    let block = |blocks: &[&str], terms: &[(usize, &str)]| RemainderBoundary {
        label: String::new(),
        momentum: closure.momentum.clone(),
        mass_squared: closure.mass_squared.clone(),
        routing: routing(),
        blocks: blocks.iter().map(|block| parse(block)).collect(),
        patterns: vec![BoundaryPattern {
            topology: parse(PINCHED),
            closure_power: closure.power,
            terms: terms
                .iter()
                .map(|(index, coefficient)| (*index, parse(coefficient)))
                .collect(),
        }],
    };
    let cases = [
        ("power", block(&["(1+ep(p(1)-k(1),1))^2"], &[(0, "1")]), true),
        (
            "spectator",
            block(&["stage_verify::nf*ep(p(1)-k(1),1)*dot(p(1),p(1))"], &[(0, "1")]),
            true,
        ),
        (
            "second block",
            block(
                &["dot(p(1),k(1))", "ep(p(1)-k(1),1)"],
                &[(0, "1"), (1, "stage_verify::nf")],
            ),
            true,
        ),
        (
            "reciprocal",
            block(&["1/dot(p(1)-k(1),p(1)-k(1))"], &[(0, "1")]),
            false,
        ),
    ];
    for (name, boundary, analytic) in cases {
        let input = boundary.direct_input(&boundary.patterns[0]);
        let pair = [(closure.clone(), input.clone())];
        let ordinary = [(closure.clone(), input.ordinary())];
        let control = MassiveClosure::evaluate_batch(&VAKINT, &settings, &ordinary)
            .map(|values| values.into_iter().fold(Atom::Zero, |sum, value| sum + value));
        eprintln!("hidden marker {name}: control {control:?}");
        for policy in [RemnantPolicy::capture_only(), RemnantPolicy::evaluate_all()] {
            let options = LowerOptions {
                remnant: policy.clone(),
                ..LowerOptions::default()
            };
            for (entry, staged_input) in [
                ("direct", StageInput::Direct(&pair)),
                (
                    "boundary",
                    StageInput::Boundary(&boundary, BoundaryOptions { strict: false }),
                ),
                ("ordinary", StageInput::Closures(&ordinary)),
            ] {
                let what = format!("{name} / {policy:?} / {entry}");
                let lowered = lower(&VAKINT, &settings, staged_input, &options);
                match (&control, lowered) {
                    (_, Err(StageError::NotCapturable { disposition }))
                        if policy == RemnantPolicy::capture_only() =>
                    {
                        if analytic {
                            assert_eq!(
                                disposition.outcome,
                                Outcome::Remnant(RemnantReason::Analytic),
                                "{what}"
                            );
                        }
                    }
                    (Ok(control), Ok((capture, stats))) => {
                        assert!(
                            !(analytic && policy == RemnantPolicy::capture_only()),
                            "{what}: an analytic input was captured under capture_only"
                        );
                        assert!(
                            stats
                                .dispositions
                                .iter()
                                .all(|leaf| !matches!(leaf.outcome, Outcome::Zero(_)))
                                || control.expand().is_zero(),
                            "{what}: a zero recorded for a nonzero control"
                        );
                        assert_eq_exact(
                            &what,
                            control,
                            &evaluate(&VAKINT, &settings, &capture).unwrap(),
                        );
                    }
                    (Err(_), Err(_)) => {}
                    (control, lowered) => panic!(
                        "{what}: control {control:?} but staged {:?}",
                        lowered.map(|(capture, _)| capture.size())
                    ),
                }
            }
        }
    }
}

/// Production check (step 4 i): contributions of different loop counts at
/// different depths in one context. A one-loop contribution at 3 terms
/// (exact through 0) and a two-loop one at 5 terms (exact through 1): the
/// merged context is exact through the minimum, 0 (before: the smaller depth
/// applied to both loop counts gave −1), and its series at 0 equals the deep
/// evaluation truncated there, in either merge order and through a file.
#[test]
fn merged_depth_is_the_minimum_over_contributions_of_different_loop_counts() {
    let one = lowered(
        &settings(3, LoopNormalizationFactor::FMFTandMATAD, RustRedMasterMode::Symbolic),
        &[(closure(), parse("topo(P1L(p(1),2,1))"))],
        InputValidity::AllExact,
    );
    let two = lowered(
        &settings(5, LoopNormalizationFactor::FMFTandMATAD, RustRedMasterMode::Symbolic),
        &[(closure(), parse("topo(P2L(p(1),2,1,1,1,1))"))],
        InputValidity::AllExact,
    );
    assert_eq!(one.exact_through_bound(), Some(0));
    assert_eq!(two.exact_through_bound(), Some(1));
    let deep = settings(8, LoopNormalizationFactor::FMFTandMATAD, RustRedMasterMode::Symbolic);
    let truth = evaluate(
        &VAKINT,
        &deep,
        &lowered(
            &deep,
            &[
                (closure(), parse("topo(P1L(p(1),2,1))")),
                (closure(), parse("topo(P2L(p(1),2,1,1,1,1))")),
            ],
            InputValidity::AllExact,
        ),
    )
    .unwrap();
    let header = one.header().clone();
    let truth = SeriesCapture::from_atom(header, &truth, settings_symbol("ε"), 0)
        .unwrap()
        .truncated(0)
        .to_atom();
    for (left, right) in [(&one, &two), (&two, &one)] {
        let mut sum = left.clone();
        sum.absorb(right.clone()).unwrap();
        let sum = LoweredCapture::read(&VAKINT, &mut bytes_of(&sum).as_slice()).unwrap();
        assert_eq!(sum.exact_through_bound(), Some(0));
        let shallow = settings(3, LoopNormalizationFactor::FMFTandMATAD, RustRedMasterMode::Symbolic);
        let (reduced, _) = reduce(&VAKINT, &shallow, &sum, &ReduceOptions::default()).unwrap();
        let reduced = ReducedCapture::read(&VAKINT, &mut {
            let mut bytes = Vec::new();
            reduced.write(&mut bytes).unwrap();
            bytes
        }
        .as_slice())
        .unwrap();
        let (series, _) = finalize(&VAKINT, &shallow, &reduced, &FinalizeOptions::new(0)).unwrap();
        assert_eq!(series.exact_through, 0);
        assert_eq_exact("merged depths", &truth, &series.truncated(0).to_atom());
    }
}
