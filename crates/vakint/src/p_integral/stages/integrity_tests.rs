//! External review 3 (astra-impl-3), findings 2, 4, 5, 6, 7 and 9: inputs
//! that can change the scaleless sector are never recorded as zero; a key
//! plan and a capture are bound to the library they were made with; a
//! retained uncovered terminal honours the caller's coverage policy; a
//! reduced file is validated for internal consistency; a bucket refuses a
//! missing, duplicate or unreadable named input and publishes atomically; the
//! finalizer identity of a master catalogue is the same in every process.

use std::sync::{Arc, LazyLock};

use symbolica::atom::{Atom, AtomCore};

use super::tests::{assert_eq_exact, parse};
use super::*;
use crate::p_integral::{BoundaryOptions, DirectClosureInput, RemainderBoundary};
use crate::{EvaluationOrder, RustRedEvaluationOptions};

static VAKINT: LazyLock<Vakint> = LazyLock::new(|| Vakint::new().unwrap());

fn settings(terms: i64, mode: RustRedMasterMode) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions { master_mode: mode },
        )]),
        integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD,
        n_cores: 1,
        number_of_terms_in_epsilon_expansion: terms,
        use_dot_product_notation: true,
        ..Default::default()
    }
}

fn retain_uncovered(terms: i64) -> VakintSettings {
    VakintSettings {
        rustred_p_uncovered: crate::RustRedPUncoveredPolicy::Retain,
        ..settings(terms, RustRedMasterMode::Retain)
    }
}

fn closure(mass_squared: &str) -> MassiveClosure {
    MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse(mass_squared),
        power: 2,
    }
}

fn one_loop_routing() -> Vec<(Atom, Atom)> {
    vec![
        (parse("k(1)"), parse("k(1)")),
        (parse("p(1)"), parse("p(1)")),
    ]
}

/// The review's pinched cut: `(k,1)` and `(p−k,0)` between the same vertices.
const PINCHED: &str =
    "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(1,2),p(1)-k(1),0,0))";

fn outcomes(stats: &LowerStats) -> Vec<Outcome> {
    stats
        .dispositions
        .iter()
        .map(|disposition| disposition.outcome)
        .collect()
}

/// Finding 2 (review `pinched/check.rs`): an analytic factor on a pinched
/// (scaleless) cut gives the cut a scale (reciprocal loop factors:
/// [`reciprocal_line_squares_on_scaleless_cuts_on_every_entry`]). No staged entry records such an input as zero: under
/// `capture_only` every entry refuses it before any work
/// (`NotCapturable(Remnant(Analytic))`); with remnants allowed every entry
/// equals the ordinary control. A polynomial numerator on the same cut is a
/// certified zero on every entry (`Zero(Scaleless)`, the boundary included,
/// never a `Rows` leaf without rows).
#[test]
fn analytic_and_pinched_inputs_are_never_zero() {
    let settings = settings(3, RustRedMasterMode::Symbolic);
    let closure = closure("M2");
    let cases = [
        ("marker ep", "ep(p(1)-k(1),1)", true),
        (
            "analytic power",
            "(-dot(p(1)-k(1),p(1)-k(1))/mursq)^(-ε)",
            true,
        ),
        ("polynomial control", "dot(p(1),k(1))", false),
    ];
    for (name, numerator, analytic) in cases {
        let input = DirectClosureInput {
            topology: parse(PINCHED),
            numerator: parse(numerator),
            routing: one_loop_routing(),
        };
        let boundary = RemainderBoundary::from_direct(&closure, &input);
        let pair = [(closure.clone(), input.clone())];
        let ordinary = [(closure.clone(), input.ordinary())];
        let control = MassiveClosure::evaluate_batch(&VAKINT, &settings, &ordinary)
            .map(|values| values.into_iter().fold(Atom::Zero, |sum, value| sum + value));
        for (policy_name, policy) in [
            ("capture_only", RemnantPolicy::capture_only()),
            ("evaluate_all", RemnantPolicy::evaluate_all()),
        ] {
            let options = LowerOptions {
                remnant: policy.clone(),
                ..LowerOptions::default()
            };
            for (entry, input) in [
                ("direct", StageInput::Direct(&pair)),
                (
                    "strict boundary",
                    StageInput::Boundary(&boundary, BoundaryOptions { strict: true }),
                ),
                (
                    "boundary",
                    StageInput::Boundary(&boundary, BoundaryOptions { strict: false }),
                ),
                ("ordinary", StageInput::Closures(&ordinary)),
            ] {
                let what = format!("{name} / {policy_name} / {entry}");
                let lowered = lower(&VAKINT, &settings, input, &options);
                if !analytic {
                    let (capture, stats) = lowered.unwrap_or_else(|error| panic!("{what}: {error}"));
                    assert!(
                        evaluate(&VAKINT, &settings, &capture).unwrap().expand().is_zero(),
                        "{what}"
                    );
                    if entry != "ordinary" {
                        assert_eq!(
                            outcomes(&stats),
                            vec![Outcome::Zero(ZeroReason::Scaleless)],
                            "{what}"
                        );
                    }
                    continue;
                }
                if policy == RemnantPolicy::capture_only() {
                    assert!(
                        matches!(
                            &lowered,
                            Err(StageError::NotCapturable { disposition })
                                if disposition.outcome == Outcome::Remnant(RemnantReason::Analytic)
                        ),
                        "{what}: {:?}",
                        lowered.as_ref().map(|(_, stats)| outcomes(stats))
                    );
                    continue;
                }
                match (&control, lowered) {
                    (Ok(control), Ok((capture, stats))) => {
                        assert!(
                            outcomes(&stats)
                                .iter()
                                .all(|outcome| !matches!(outcome, Outcome::Zero(_))),
                            "{what}: {:?}",
                            outcomes(&stats)
                        );
                        assert!(!control.expand().is_zero(), "{what}: the control is zero");
                        assert_eq_exact(
                            &what,
                            control,
                            &evaluate(&VAKINT, &settings, &capture).unwrap(),
                        );
                    }
                    (Err(_), Err(_)) => {}
                    (control, lowered) => panic!(
                        "{what}: control {control:?} but staged {:?}",
                        lowered.map(|(_, stats)| outcomes(&stats))
                    ),
                }
            }
        }
    }
}

/// Finding 2, the inline control: the direct reader declines a numerator
/// that can change the scaleless sector before it matches the cut, so
/// `evaluate_direct_batch` equals `evaluate_batch` on the pinched cut.
#[test]
fn the_direct_control_does_not_call_a_marked_pinched_cut_zero() {
    let settings = settings(3, RustRedMasterMode::Symbolic);
    let closure = closure("M2");
    let input = DirectClosureInput {
        topology: parse(PINCHED),
        numerator: parse("ep(p(1)-k(1),1)"),
        routing: one_loop_routing(),
    };
    let direct =
        MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &[(closure.clone(), input.clone())])
            .unwrap()
            .pop()
            .unwrap();
    let ordinary =
        MassiveClosure::evaluate_batch(&VAKINT, &settings, &[(closure, input.ordinary())])
            .unwrap()
            .pop()
            .unwrap();
    assert!(!ordinary.expand().is_zero());
    assert_eq_exact("direct control", &ordinary, &direct);
}

/// Finding 2 together with the reciprocal line squares (main F4): only an
/// analytic weight is declined before the cut is matched; a reciprocal loop
/// factor is decided by the scaleless-cut source certificate. On every staged
/// entry and remnant policy:
/// - a reciprocal line square that lifts the pinched cut (the bubble over
///   `p²`, nonzero) is never a zero: refused, or equal to the ordinary
///   control without a `Zero` disposition;
/// - a reciprocal of the massless tadpole's own line square (the tadpole
///   squared, scaleless) is an exact zero, as on the ordinary control.
#[test]
fn reciprocal_line_squares_on_scaleless_cuts_on_every_entry() {
    let settings = settings(3, RustRedMasterMode::Symbolic);
    let closure = closure("M2");
    let tadpole = "topo(prop(1,edge(1,1),k(1),0,1)*prop(2,edge(1,2),p(1),0,1))";
    let cases = [
        ("lifting reciprocal", PINCHED, "x/dot(p(1)-k(1),p(1)-k(1))", false),
        ("tadpole squared", tadpole, "x/dot(k(1),k(1))", true),
    ];
    for (name, topology, numerator, zero) in cases {
        let input = DirectClosureInput {
            topology: parse(topology),
            numerator: parse(numerator),
            routing: one_loop_routing(),
        };
        let boundary = RemainderBoundary::from_direct(&closure, &input);
        let pair = [(closure.clone(), input.clone())];
        let ordinary = [(closure.clone(), input.ordinary())];
        let control = MassiveClosure::evaluate_batch(&VAKINT, &settings, &ordinary)
            .unwrap_or_else(|error| panic!("{name}: ordinary control: {error}"))
            .into_iter()
            .fold(Atom::Zero, |sum, value| sum + value);
        assert_eq!(control.expand().is_zero(), zero, "{name}: control {control}");
        for (policy_name, policy) in [
            ("capture_only", RemnantPolicy::capture_only()),
            ("evaluate_all", RemnantPolicy::evaluate_all()),
        ] {
            let options = LowerOptions {
                remnant: policy,
                ..LowerOptions::default()
            };
            for (entry, input) in [
                ("direct", StageInput::Direct(&pair)),
                (
                    "strict boundary",
                    StageInput::Boundary(&boundary, BoundaryOptions { strict: true }),
                ),
                (
                    "boundary",
                    StageInput::Boundary(&boundary, BoundaryOptions { strict: false }),
                ),
                ("ordinary", StageInput::Closures(&ordinary)),
            ] {
                let what = format!("{name} / {policy_name} / {entry}");
                match lower(&VAKINT, &settings, input, &options) {
                    Ok((capture, stats)) => {
                        if !zero {
                            assert!(
                                outcomes(&stats)
                                    .iter()
                                    .all(|outcome| !matches!(outcome, Outcome::Zero(_))),
                                "{what}: {:?}",
                                outcomes(&stats)
                            );
                        }
                        assert_eq_exact(
                            &what,
                            &control,
                            &evaluate(&VAKINT, &settings, &capture).unwrap(),
                        );
                    }
                    Err(error) => assert!(!zero, "{what}: the scaleless zero was refused: {error}"),
                }
            }
        }
    }
}

fn boxed_kite_engine() -> Vakint {
    let mut vakint = Vakint::new().unwrap();
    vakint
        .inject_p_library(rustred::propagator::testing::boxed_kite_library().unwrap())
        .unwrap();
    vakint
}

const KITE_DIRECT: &str = "topo(P2L(p(1),3,1,1,1,1))";

fn kite_input() -> DirectClosureInput {
    DirectClosureInput {
        topology: parse(KITE_DIRECT),
        numerator: Atom::num(1),
        routing: vec![
            (parse("k(1)"), parse("k(1)")),
            (parse("k(2)"), parse("k(2)")),
            (parse("p(1)"), parse("p(1)")),
        ],
    }
}

/// Finding 4 (review `pinched/check.rs` second part, `masters/identity.rs`):
/// a key plan converted or merged with another engine's library, and
/// captures of two libraries with the same nominal identity but different
/// tables, are refused at every entry (conversion, merge, reduce, read).
#[test]
fn key_plans_and_captures_are_bound_to_their_library() {
    let settings = retain_uncovered(4);
    let kite = boxed_kite_engine();
    let closure = closure("1");
    let plan = closure
        .lower_direct(&kite, &settings, &kite_input())
        .unwrap()
        .expect("the boxed kite is directly lowerable");
    assert!(plan.clone().into_capture(&kite, &settings).is_ok());
    let foreign = plan.clone().into_capture(&VAKINT, &settings);
    assert!(
        matches!(&foreign, Err(StageError::Incompatible { .. })),
        "a key plan of the boxed-kite library converted with the stock engine: {:?}",
        foreign.as_ref().map(|capture| capture.header().library().to_owned())
    );
    // Pre-conversion merge: plans of two libraries do not absorb each other.
    let stock_plan = closure
        .lower_direct(&VAKINT, &settings, &kite_input())
        .unwrap()
        .expect("the kite is directly lowerable with the stock library");
    let mut merged = plan.clone();
    assert!(
        merged.absorb(stock_plan).is_err(),
        "key plans of two libraries merged"
    );
    // Same nominal identity, different reduction table.
    let table = rustred::propagator::testing::boxed_kite_table().replace("2*d-7", "0");
    let changed = table.replace("(d-4)/(d-3)", "2*(d-4)/(d-3)");
    assert_ne!(table, changed, "the fixture's table edit did not apply");
    let library =
        rustred::propagator::testing::boxed_kite_library_with_recipes(&table, None, None).unwrap();
    let other =
        rustred::propagator::testing::boxed_kite_library_with_recipes(&changed, None, None)
            .unwrap();
    assert_eq!(library.identity(), other.identity());
    let (mut a, mut b) = (Vakint::new().unwrap(), Vakint::new().unwrap());
    a.inject_p_library(library).unwrap();
    b.inject_p_library(other).unwrap();
    let inputs = vec![(closure.clone(), parse("topo(P2L(p(1),2,1,1,1,1))"))];
    let kite_inputs = vec![(closure.clone(), parse(KITE_DIRECT))];
    let lowered_with = |engine: &Vakint, inputs: &[(MassiveClosure, Atom)]| {
        lower(
            engine,
            &settings,
            StageInput::Closures(inputs),
            &LowerOptions::default(),
        )
        .unwrap()
        .0
    };
    let lowered = |engine: &Vakint| lowered_with(engine, &inputs);
    let (ca, cb) = (lowered(&a), lowered(&b));
    assert!(
        ca.header().check_compatible(cb.header()).is_err(),
        "captures of two different tables are compatible"
    );
    assert!(
        reduce(&b, &settings, &ca, &ReduceOptions::default()).is_err(),
        "a capture of table a reduced with table b"
    );
    let mut bytes = Vec::new();
    ca.write(&mut bytes).unwrap();
    assert!(LoweredCapture::read(&b, &mut bytes.as_slice()).is_err());
    assert!(LoweredCapture::read(&a, &mut bytes.as_slice()).is_ok());
    let (ra, rb) = (
        reduce(&a, &settings, &ca, &ReduceOptions::default()).unwrap().0,
        reduce(&b, &settings, &cb, &ReduceOptions::default()).unwrap().0,
    );
    let mut sum = ra.clone();
    assert!(sum.absorb(rb).is_err(), "reduced captures of two tables merged");
    assert!(finalize(&b, &settings, &ra, &FinalizeOptions::new(0)).is_err());
    // Positive control: one library injected into two engines with a source
    // identity the caller vouches for, and two stock engines.
    let shared = rustred::propagator::testing::boxed_kite_library().unwrap();
    let (mut c, mut d) = (Vakint::new().unwrap(), Vakint::new().unwrap());
    c.inject_p_library_with_source(Arc::clone(&shared), "test:boxed-kite")
        .unwrap();
    d.inject_p_library_with_source(shared, "test:boxed-kite").unwrap();
    let (cc, cd) = (lowered_with(&c, &kite_inputs), lowered_with(&d, &kite_inputs));
    cc.header().check_compatible(cd.header()).unwrap();
    reduce(&d, &settings, &cc, &ReduceOptions::default()).unwrap();
    let stock = Vakint::new().unwrap();
    let plain = lowered(&VAKINT);
    reduce(&stock, &settings, &plain, &ReduceOptions::default()).unwrap();
}

/// Finding 5 (review `masters/chain.rs`): a capture reduced under
/// `uncovered = Retain` holds a retained `PResidual`; finalising it with
/// settings that reject uncovered integrals is refused (the inline control
/// returns `OutsideBox`). Under the recorded policy it is finalised and
/// equals the inline control; a covered capture finalises under either.
#[test]
fn retained_uncovered_terminals_honour_the_callers_policy() {
    let kite = boxed_kite_engine();
    let retain = retain_uncovered(4);
    let reject = settings(4, RustRedMasterMode::Retain);
    let inputs = vec![(closure("1"), parse("topo(P2L(p(1),3,1,1,1,1))"))];
    let capture = lower(
        &kite,
        &retain,
        StageInput::Closures(&inputs),
        &LowerOptions::default(),
    )
    .unwrap()
    .0;
    let (reduced, _) = reduce(&kite, &retain, &capture, &ReduceOptions::default()).unwrap();
    assert!(
        reduced.entries().iter().any(|entry| entry.channel.terms.iter().any(|term| matches!(
            &term.terminal,
            ReducedTerminal::Residual { retained: Some(_), .. }
        ))),
        "the fixture has no retained residual"
    );
    assert!(MassiveClosure::evaluate_batch(&kite, &reject, &inputs).is_err());
    let refused = finalize(&kite, &reject, &reduced, &FinalizeOptions::new(0));
    assert!(
        refused.is_err(),
        "a retained uncovered terminal finalised under Reject: {:?}",
        refused.map(|(series, _)| series.to_atom())
    );
    let control = MassiveClosure::evaluate_batch(&kite, &retain, &inputs)
        .unwrap()
        .pop()
        .unwrap();
    let (series, _) = finalize(&kite, &retain, &reduced, &FinalizeOptions::new(0)).unwrap();
    assert_eq_exact("recorded policy", &control, &series.to_atom());
    // A covered capture (the box corner, a boxed terminal inside the box)
    // finalises under either policy.
    let covered = vec![(closure("1"), parse("topo(P2L(p(1),1,1,1,1,1))"))];
    let capture = lower(
        &kite,
        &retain,
        StageInput::Closures(&covered),
        &LowerOptions::default(),
    )
    .unwrap()
    .0;
    let (reduced, _) = reduce(&kite, &retain, &capture, &ReduceOptions::default()).unwrap();
    let left = finalize(&kite, &reject, &reduced, &FinalizeOptions::new(0))
        .unwrap()
        .0;
    let right = finalize(&kite, &retain, &reduced, &FinalizeOptions::new(0))
        .unwrap()
        .0;
    assert_eq_exact("covered", &left.to_atom(), &right.to_atom());
}

/// Finding 6 (review `codec/probe.py`): a correctly sealed reduced file whose
/// decoded metadata is inconsistent is refused: an entry loop count outside
/// the p-integral loop counts (the group and its entries moved to zero
/// loops), an entry head different from its context head; a series file
/// whose required order exceeds the order it is exact through.
#[test]
fn inconsistent_reduced_files_are_refused() {
    let settings = settings(4, RustRedMasterMode::Symbolic);
    let inputs = vec![
        (closure("1"), parse("topo(P1L(p(1),1,1))")),
        (closure("1"), parse("topo(P1L(p(1),2,1))*dot(p(1),p(1))")),
        (closure("1"), parse("topo(P1L(p(1),3,1))*dot(p(1),p(1))^2")),
    ];
    let capture = lower(
        &VAKINT,
        &settings,
        StageInput::Closures(&inputs),
        &LowerOptions::default(),
    )
    .unwrap()
    .0;
    let (reduced, _) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
    let mut bytes = Vec::new();
    reduced.write(&mut bytes).unwrap();
    let healthy = ReducedCapture::read(&VAKINT, &mut bytes.as_slice()).unwrap();
    assert!(healthy.entries().iter().all(|entry| entry.loops == 1));
    assert!(matches!(
        finalize(&VAKINT, &settings, &healthy, &FinalizeOptions::new(2)),
        Err(StageError::DepthBelowRequired { .. })
    ));
    // Every one-loop group witness and entry moved to zero loops.
    let zero_loops = codec::reseal_for_tests(&bytes, |header, body| {
        let body = body
            .lines()
            .map(|line| {
                let mut fields = line.split('\t').map(str::to_owned).collect::<Vec<_>>();
                match fields[0].as_str() {
                    "group" => fields[12] = fields[12].replace("1:", "0:"),
                    "entry" => fields[2] = "0".to_owned(),
                    _ => {}
                }
                fields.join("\t") + "\n"
            })
            .collect::<String>();
        (header.to_owned(), body)
    });
    let read = ReducedCapture::read(&VAKINT, &mut zero_loops.as_slice());
    assert!(
        matches!(&read, Err(StageError::Damaged { .. })),
        "a reduced file at zero loops was read: {:?}",
        read.as_ref().map(|capture| capture.exact_through_bound())
    );
    // One entry head moved to another momentum.
    let head = codec::reseal_for_tests(&bytes, |header, body| {
        let mut done = false;
        let body = body
            .lines()
            .map(|line| {
                let mut fields = line.split('\t').map(str::to_owned).collect::<Vec<_>>();
                if fields[0] == "entry" && !done {
                    fields[3] = fields[3].replace("p(1)", "p(2)");
                    done = true;
                }
                fields.join("\t") + "\n"
            })
            .collect::<String>();
        (header.to_owned(), body)
    });
    assert!(matches!(
        ReducedCapture::read(&VAKINT, &mut head.as_slice()),
        Err(StageError::Damaged { .. })
    ));
    // A series file stating a required order above its exact order.
    let (series, _) = finalize(&VAKINT, &settings, &healthy, &FinalizeOptions::new(0)).unwrap();
    let text = series.write_text();
    let exact = series.exact_through;
    let forged = text
        .lines()
        .take_while(|line| !line.starts_with("digest "))
        .map(|line| {
            if line.starts_with("series ") {
                format!("series {} {exact} {}\n", series.valuation, exact + 1)
            } else {
                format!("{line}\n")
            }
        })
        .collect::<String>();
    let forged = format!(
        "{forged}digest blake3 {}\n",
        blake3::hash(forged.as_bytes()).to_hex()
    );
    assert!(matches!(
        SeriesCapture::read_text(&forged),
        Err(StageError::Damaged { .. })
    ));
}

fn bubble_capture(coefficient: &str) -> LoweredCapture {
    let settings = settings(4, RustRedMasterMode::Symbolic);
    let inputs = vec![(
        closure("1"),
        parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))")
            * parse(coefficient),
    )];
    lower(
        &VAKINT,
        &settings,
        StageInput::Closures(&inputs),
        &LowerOptions::default(),
    )
    .unwrap()
    .0
}

fn write_capture(path: &std::path::Path, capture: &LoweredCapture) -> String {
    let mut bytes = Vec::new();
    capture.write(&mut bytes).unwrap();
    std::fs::write(path, &bytes).unwrap();
    blake3::hash(&bytes).to_hex().to_string()
}

fn listing(directory: &std::path::Path) -> Vec<String> {
    let mut names = std::fs::read_dir(directory)
        .map(|entries| {
            entries
                .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
                .collect::<Vec<_>>()
        })
        .unwrap_or_default();
    names.sort();
    names
}

/// Finding 7 (review `missing/`, `publication/`): a named bucket input that
/// cannot be read (a dangling symlink) is refused by name before anything is
/// published; a manifest binds the inputs (names and digests: a missing,
/// duplicate, unlisted or changed input is refused); a publication is a
/// complete generation behind one atomic pointer, and a failed attempt
/// leaves the preceding generation usable and no temporary files.
#[test]
fn bucket_inputs_are_named_and_published_atomically() {
    let base = settings(4, RustRedMasterMode::Symbolic);
    let directory = tempfile::tempdir().unwrap();
    let input = directory.path().join("in");
    let output = directory.path().join("out");
    std::fs::create_dir(&input).unwrap();
    let a = write_capture(&input.join("a.lowered.vks"), &bubble_capture("1"));
    std::os::unix::fs::symlink(input.join("absent"), input.join("b.lowered.vks")).unwrap();
    let run = |output: &std::path::Path| {
        run_bucket_directory(
            &VAKINT,
            &base,
            &input,
            output,
            "bucket",
            &ReduceOptions::default(),
            &FinalizeOptions::new(-1),
        )
    };
    let refused = run(&output);
    assert!(
        matches!(&refused, Err(error) if error.to_string().contains("b.lowered.vks")),
        "{refused:?}"
    );
    assert!(listing(&output).is_empty(), "{:?}", listing(&output));
    // The second input restored: a complete generation behind the pointer.
    let b = write_capture(&input.join("b.target"), &bubble_capture("2"));
    std::fs::remove_file(input.join("b.lowered.vks")).unwrap();
    std::os::unix::fs::symlink(input.join("b.target"), input.join("b.lowered.vks")).unwrap();
    let first = run(&output).unwrap();
    assert_eq!(first.captures, 2);
    let current = output.join("bucket.current");
    let published = |name: &str| std::fs::read(current.join(name)).unwrap();
    let series = SeriesCapture::read_text(
        &String::from_utf8(published("bucket.series.txt")).unwrap(),
    )
    .unwrap();
    assert_eq!(series.digest(), first.series_digest);
    let receipt: serde_json::Value =
        serde_json::from_slice(&published("bucket.receipt.json")).unwrap();
    for name in ["bucket.reduced.vks", "bucket.series.txt", "bucket.stats.json"] {
        assert_eq!(
            receipt["outputs"][name].as_str(),
            Some(blake3::hash(&published(name)).to_hex().as_str()),
            "{name}"
        );
    }
    assert_eq!(receipt["inputs"]["a.lowered.vks"].as_str(), Some(a.as_str()));
    assert_eq!(receipt["inputs"]["b.lowered.vks"].as_str(), Some(b.as_str()));
    let generation = std::fs::read_link(&current).unwrap();
    // A failed second attempt (the output directory is read-only) leaves the
    // first generation in place and nothing else.
    let before = listing(&output);
    let mut permissions = std::fs::metadata(&output).unwrap().permissions();
    std::os::unix::fs::PermissionsExt::set_mode(&mut permissions, 0o555);
    std::fs::set_permissions(&output, permissions.clone()).unwrap();
    let failed = run(&output);
    std::os::unix::fs::PermissionsExt::set_mode(&mut permissions, 0o755);
    std::fs::set_permissions(&output, permissions).unwrap();
    assert!(failed.is_err());
    assert_eq!(listing(&output), before);
    assert_eq!(std::fs::read_link(&current).unwrap(), generation);
    assert_eq!(published("bucket.series.txt"), series.write_text().into_bytes());
    // A manifest binds names and digests.
    let manifest = |lines: &[(&str, &str)]| {
        let path = input.join("bucket.manifest");
        let text = std::iter::once("vakint.p-bucket-manifest.v1".to_owned())
            .chain(lines.iter().map(|(name, digest)| format!("{name}\t{digest}")))
            .collect::<Vec<_>>()
            .join("\n")
            + "\n";
        std::fs::write(&path, text).unwrap();
        run_bucket_manifest(
            &VAKINT,
            &base,
            &path,
            &output,
            "bucket",
            &ReduceOptions::default(),
            &FinalizeOptions::new(-1),
        )
    };
    let complete = manifest(&[("a.lowered.vks", &a), ("b.lowered.vks", &b)]).unwrap();
    assert_eq!(complete.series_digest, first.series_digest);
    for (case, lines) in [
        ("omitted", vec![("a.lowered.vks", a.as_str())]),
        (
            "duplicate",
            vec![
                ("a.lowered.vks", a.as_str()),
                ("a.lowered.vks", a.as_str()),
                ("b.lowered.vks", b.as_str()),
            ],
        ),
        (
            "changed",
            vec![("a.lowered.vks", b.as_str()), ("b.lowered.vks", b.as_str())],
        ),
        (
            "missing",
            vec![
                ("a.lowered.vks", a.as_str()),
                ("b.lowered.vks", b.as_str()),
                ("c.lowered.vks", a.as_str()),
            ],
        ),
    ] {
        let result = manifest(&lines);
        assert!(result.is_err(), "{case}: {result:?}");
    }
}

/// The catalogue of the review's `codec/cat2.rs`: a terminal mapped to a sum
/// of two masters.
const CATALOGUE: &str = r#"{"schema":"vakint.p-master-catalogue.v1","version":1,"data_version":"probe","normalisation":"g-scheme","masters":[{"id":"a","symbol":"stage_cat_aa","loops":1,"graph":"foo","leading_order":0,"coefficients":{"0":{"exact":"1"}}},{"id":"b","symbol":"stage_cat_bb","loops":1,"graph":"bar","leading_order":0,"coefficients":{"0":{"exact":"2"}}}],"terminals":[{"node":"T900","key":[1,1,0],"status":"mapped","combination":[{"master":"a","coefficient":"1"},{"master":"b","coefficient":"1"}]}]}"#;

/// The child of [`catalogue_identity_is_the_same_in_every_process`]: register
/// the master symbols in `order`, load the catalogue (with master `b`'s value
/// changed when `changed`), and write the header's finalizer line and a
/// one-coefficient series.
fn catalogue_child(spec: &str) {
    let mut fields = spec.split(' ');
    let (order, changed, directory) = (
        fields.next().unwrap(),
        fields.next().unwrap() == "changed",
        std::path::PathBuf::from(fields.next().unwrap()),
    );
    for name in order.chars() {
        let _ = parse(&format!("stage_cat_{name}{name}"));
    }
    let json = if changed {
        CATALOGUE.replace(r#"{"exact":"2"}"#, r#"{"exact":"3"}"#)
    } else {
        CATALOGUE.to_owned()
    };
    let mut vakint = Vakint::new().unwrap();
    vakint.set_p_master_catalogue(
        crate::p_integral::PMasterCatalogue::from_json("same-json", &json).unwrap(),
    );
    let settings = settings(4, RustRedMasterMode::Symbolic);
    let header = StageHeader::of(&vakint, &settings).unwrap();
    let series =
        SeriesCapture::from_atom(header.clone(), &Atom::num(1), settings_symbol("ε"), 0).unwrap();
    std::fs::write(
        directory.join(format!("{order}-{changed}.out")),
        format!("{}\n{}", header.finalizer, series.write_text()),
    )
    .unwrap();
}

/// Finding 9 (review `codec/cat2.rs`): two processes that load the same
/// catalogue after registering its master symbols in opposite orders write
/// the same finalizer identity, and their series add; a changed master value
/// changes it (negative control).
#[test]
fn catalogue_identity_is_the_same_in_every_process() {
    const CHILD: &str = "VAKINT_TEST_STAGE_CATALOGUE_CHILD";
    if let Ok(spec) = std::env::var(CHILD) {
        catalogue_child(&spec);
        return;
    }
    let directory = tempfile::tempdir().unwrap();
    let executable = std::env::current_exe().unwrap();
    let run = |order: &str, changed: bool| {
        let output = std::process::Command::new(&executable)
            .args([
                "--exact",
                "p_integral::stages::integrity_tests::catalogue_identity_is_the_same_in_every_process",
                "--nocapture",
                "--test-threads",
                "1",
            ])
            .env(
                CHILD,
                format!(
                    "{order} {} {}",
                    if changed { "changed" } else { "same" },
                    directory.path().display()
                ),
            )
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "child {order}: {}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        let text =
            std::fs::read_to_string(directory.path().join(format!("{order}-{changed}.out")))
                .unwrap();
        let (finalizer, series) = text.split_once('\n').unwrap();
        (finalizer.to_owned(), series.to_owned())
    };
    let (ab, ab_series) = run("ab", false);
    let (ba, ba_series) = run("ba", false);
    let (changed, _) = run("ab", true);
    eprintln!("finalizer ab {ab}\nfinalizer ba {ba}\nchanged {changed}");
    assert_eq!(ab, ba, "the registration order changes the finalizer identity");
    assert_ne!(ab, changed, "a changed master value keeps the finalizer identity");
    let mut left = SeriesCapture::read_text(&ab_series).unwrap();
    let right = SeriesCapture::read_text(&ba_series).unwrap();
    left.add(&right).unwrap();
}

/// External review 5, finding 6 (probe `astra-impl-5-probes/merge/probe.rs`,
/// case "pinched analytic"): the same pinched marked cut on all four APIs —
/// the immediate direct batch, the staged direct lowering, the immediate
/// boundary and the staged boundary, each boundary strict and not — against
/// the ordinary control. Under an allowing policy every API gives the
/// control's value with its simple pole `−M²/(6ε)` (never a certified zero);
/// under `capture_only` both staged entries refuse with
/// `NotCapturable(Remnant(Analytic))` (the refusal is recorded before the
/// analytic value is evaluated: the weight is classified before any
/// topology-only decision). This branch has no route census (strict scope /
/// counting mode come from `beta/vakint-single-route`): the merged branch
/// must run this test in both modes (MERGE-NOTE-r3.md).
#[test]
fn review5_finding6_pinched_marked_cut_on_all_four_apis() {
    let settings = settings(3, RustRedMasterMode::Symbolic);
    let closure = closure("M2");
    let input = DirectClosureInput {
        topology: parse(PINCHED),
        numerator: parse("ep(p(1)-k(1),1)"),
        routing: one_loop_routing(),
    };
    let boundary = RemainderBoundary::from_direct(&closure, &input);
    let pair = [(closure.clone(), input.clone())];
    let control = MassiveClosure::evaluate_batch(&VAKINT, &settings, &[(closure.clone(), input.ordinary())])
        .unwrap()
        .pop()
        .unwrap();
    // The simple pole of the control: −M²/(6ε) in this normalisation.
    let pole = SeriesCapture::from_atom(
        StageHeader::of(&VAKINT, &settings).unwrap(),
        &control,
        settings_symbol("ε"),
        0,
    )
    .unwrap();
    assert_eq!(pole.valuation, -1, "{control}");
    assert_eq_exact("simple pole", &parse("-M2/6"), &pole.coefficients[0]);
    let immediate_direct = MassiveClosure::evaluate_direct_batch(&VAKINT, &settings, &pair)
        .unwrap()
        .pop()
        .unwrap();
    assert_eq_exact("immediate direct", &control, &immediate_direct);
    for strict in [true, false] {
        let options = BoundaryOptions { strict };
        let immediate = boundary.evaluate(&VAKINT, &settings, options).unwrap();
        assert_eq_exact(&format!("immediate boundary strict={strict}"), &control, &immediate);
        let allowing = LowerOptions {
            remnant: RemnantPolicy::evaluate_all(),
            ..LowerOptions::default()
        };
        let refusing = LowerOptions {
            remnant: RemnantPolicy::capture_only(),
            ..LowerOptions::default()
        };
        for (entry, staged_input) in [
            ("staged direct", StageInput::Direct(&pair)),
            ("staged boundary", StageInput::Boundary(&boundary, options)),
        ] {
            let what = format!("{entry} strict={strict}");
            let (capture, stats) = lower(&VAKINT, &settings, staged_input, &allowing).unwrap();
            assert_eq!(
                outcomes(&stats),
                vec![Outcome::Remnant(RemnantReason::Analytic)],
                "{what}"
            );
            assert_eq_exact(&what, &control, &evaluate(&VAKINT, &settings, &capture).unwrap());
            let staged_input = if entry == "staged direct" {
                StageInput::Direct(&pair)
            } else {
                StageInput::Boundary(&boundary, options)
            };
            let refused = lower(&VAKINT, &settings, staged_input, &refusing);
            assert!(
                matches!(
                    &refused,
                    Err(StageError::NotCapturable { disposition })
                        if disposition.outcome == Outcome::Remnant(RemnantReason::Analytic)
                ),
                "{what} under capture_only: {:?}",
                refused.as_ref().map(|(_, stats)| outcomes(stats))
            );
            eprintln!("review 5 F6 {what}: allowing = control (pole -M2/(6 eps)); capture_only refused (Analytic)");
        }
    }
}
