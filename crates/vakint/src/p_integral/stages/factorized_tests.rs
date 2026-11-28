//! The staged factorised closure entry ([`StageInput::FactorizedClosure`],
//! merge note r3 §5/§6): stages a) contraction and b) tensor reduction run in
//! vakint, c) is captured; capture → d) → e) → the tensor table substituted
//! equals [`crate::p_integral::evaluate_factorized_closure`] exactly.
//!
//! Fixtures (`stages/fixtures/factorized/`): records dumped from a main-head ladder run (GammaLoop
//! `3b570fcd20` + beta `5e2f1c4c`, binary `8b06c835…`, `skeleton-probe` with
//! the main profile and `GAMMALOOP_UNCONTRACTED_DUMP`; lane-stages/fc):
//! roots, children and IR hard parts at two and three loops, with and
//! without insertions, with momentum-carrying projectors and with open slots.
//! `VAKINT_TEST_STAGE_FACTORIZED_DUMPS=<dir>:<dir>` runs the same comparison
//! on every `*.record.txt` below those directories (acceptance and timing).

use std::collections::BTreeMap;
use std::sync::LazyLock;

use symbolica::atom::{Atom, AtomCore};

use super::tests::assert_eq_exact;
use super::*;
use crate::p_integral::FactorizedNumerator;
use crate::p_integral::factorized::evaluate_factorized_closure;
use crate::p_integral::factorized::{FactorizedKind, closure_settings};
use crate::{EvaluationOrder, RustRedEvaluationOptions};

static VAKINT: LazyLock<Vakint> = LazyLock::new(|| Vakint::new().unwrap());

/// The settings of the closure fixtures (`rstar_site_settings` of the
/// closure tests): RustRed Symbolic, MS-bar, 3 terms, the caller's ε and μ².
fn site_settings(mode: RustRedMasterMode) -> VakintSettings {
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

const FIXTURES: [(&str, &str); 16] = [
    (
        "Q-L2-root-Q_L2_17-id2",
        include_str!("fixtures/factorized/Q-L2-root-Q_L2_17-id2.record.txt"),
    ),
    (
        "q-L2-root-q_L2_5-id2",
        include_str!("fixtures/factorized/q-L2-root-q_L2_5-id2.record.txt"),
    ),
    (
        "q-L2-child-q_L2_2-id1",
        include_str!("fixtures/factorized/q-L2-child-q_L2_2-id1.record.txt"),
    ),
    (
        "Q-L2-ir-hard-Q_L2_17-id3",
        include_str!("fixtures/factorized/Q-L2-ir-hard-Q_L2_17-id3.record.txt"),
    ),
    (
        "q-L3-root-q_L3_03-id4",
        include_str!("fixtures/factorized/q-L3-root-q_L3_03-id4.record.txt"),
    ),
    (
        "q-L3-ir-hard-q_L3_06-id5",
        include_str!("fixtures/factorized/q-L3-ir-hard-q_L3_06-id5.record.txt"),
    ),
    (
        "q-L3-child-q_L3_08-id2",
        include_str!("fixtures/factorized/q-L3-child-q_L3_08-id2.record.txt"),
    ),
    (
        "q-L2-root2-q_L2_2-id1",
        include_str!("fixtures/factorized/q-L2-root2-q_L2_2-id1.record.txt"),
    ),
    (
        "Q-L2-root2-Q_L2_16-id1",
        include_str!("fixtures/factorized/Q-L2-root2-Q_L2_16-id1.record.txt"),
    ),
    (
        "q-L3-child2-q_L3_07-id1",
        include_str!("fixtures/factorized/q-L3-child2-q_L3_07-id1.record.txt"),
    ),
    (
        "q-L3-child2-q_L3_03-id1",
        include_str!("fixtures/factorized/q-L3-child2-q_L3_03-id1.record.txt"),
    ),
    (
        "q-L3-ir-hard2-q_L3_03-id5",
        include_str!("fixtures/factorized/q-L3-ir-hard2-q_L3_03-id5.record.txt"),
    ),
    (
        "q-L3-root2-q_L3_00-id3",
        include_str!("fixtures/factorized/q-L3-root2-q_L3_00-id3.record.txt"),
    ),
    (
        "q-L3-root3-q_L3_07-id1",
        include_str!("fixtures/factorized/q-L3-root3-q_L3_07-id1.record.txt"),
    ),
    (
        "qqQ-L2-root2-qqQ_L2_22-id1",
        include_str!("fixtures/factorized/qqQ-L2-root2-qqQ_L2_22-id1.record.txt"),
    ),
    (
        "q-L3-root2-q_L3_08-id2",
        include_str!("fixtures/factorized/q-L3-root2-q_L3_08-id2.record.txt"),
    ),
];

fn fixture(name: &str) -> FactorizedNumerator {
    record(
        FIXTURES
            .iter()
            .find(|(fixture, _)| *fixture == name)
            .unwrap_or_else(|| panic!("no fixture {name}"))
            .1,
    )
}

fn record(text: &str) -> FactorizedNumerator {
    FactorizedNumerator::from_text(text).unwrap_or_else(|error| panic!("{error}"))
}

fn exact() -> LowerOptions {
    LowerOptions {
        inputs: InputValidity::AllExact,
        ..LowerOptions::default()
    }
}

/// The absolute order the immediate entry truncates a record's value at
/// (the insertions' pole order raises the depth and the product is truncated
/// back), or `None` when it returns the value untruncated.
fn immediate_truncation(settings: &VakintSettings, value: &FactorizedNumerator) -> Option<i64> {
    let FactorizedKind::Closure(spec) = &value.kind else {
        panic!("not a closure record");
    };
    let (_, pole_order, returned) = closure_settings(settings, value, spec).unwrap();
    (pole_order > 0 && master_mode(settings) != RustRedMasterMode::Retain)
        .then(|| returned - value.loops() as i64 - 1)
}

/// `value` truncated after `ε^order` (inclusive) in the settings' ε.
fn truncate(settings: &VakintSettings, value: &Atom, order: i64) -> Atom {
    let header = StageHeader::of(&VAKINT, settings).unwrap();
    SeriesCapture::from_atom(
        header,
        value,
        settings_symbol(&settings.epsilon_symbol),
        order,
    )
    .unwrap()
    .truncated(order)
    .to_atom()
}

/// One staged lowering of `records`, then d) and e) at the capture's own
/// bound (the series with its tensors substituted).
fn staged(
    settings: &VakintSettings,
    records: &[FactorizedNumerator],
    options: &LowerOptions,
) -> Result<(LoweredCapture, LowerStats, SeriesCapture), StageError> {
    let prefactors = records
        .iter()
        .map(|record| record.prefactor.total())
        .collect::<Vec<_>>();
    let (capture, stats) = lower(
        &VAKINT,
        settings,
        StageInput::FactorizedClosure {
            records,
            prefactors: &prefactors,
        },
        options,
    )?;
    let bound = capture.exact_through_bound().unwrap_or(i64::MIN);
    let (reduced, _) = reduce(&VAKINT, settings, &capture, &ReduceOptions::default())?;
    let (series, _) = finalize(&VAKINT, settings, &reduced, &FinalizeOptions::new(bound))?;
    Ok((capture, stats, series))
}

/// The immediate value of one record (caller's notation).
fn immediate(settings: &VakintSettings, value: &FactorizedNumerator) -> Atom {
    evaluate_factorized_closure(
        &VAKINT,
        settings,
        std::slice::from_ref(value),
        &[value.prefactor.total()],
    )
    .unwrap_or_else(|error| panic!("{}: {error}", value.label))
    .value
    .expand()
}

/// The staged value of one record compared with the immediate one, exactly:
/// truncated where the immediate entry truncates, else whole.
fn compare_one(settings: &VakintSettings, name: &str, value: &FactorizedNumerator) -> LowerStats {
    let expected = immediate(settings, value);
    let (capture, stats, series) = staged(settings, std::slice::from_ref(value), &exact())
        .unwrap_or_else(|error| panic!("{name}: {error}"));
    let got = match immediate_truncation(settings, value) {
        Some(order) => {
            // An exactly zero record (no pattern survives) gives an empty
            // capture without a bound.
            assert!(
                capture
                    .exact_through_bound()
                    .is_none_or(|bound| bound >= order),
                "{name}: the capture's bound {:?} is below the immediate truncation {order}",
                capture.exact_through_bound()
            );
            assert!(
                capture.exact_through_bound().is_some() || capture.is_empty(),
                "{name}"
            );
            series.truncated(order).to_atom()
        }
        None => series.to_atom(),
    };
    assert_eq_exact(name, &expected, &got);
    stats
}

/// Every committed fixture: the staged chain equals the immediate entry
/// exactly (Symbolic), and through a capture file; the per-stage timing is
/// recorded per record.
#[test]
fn staged_factorised_records_equal_the_immediate_entry() {
    let settings = site_settings(RustRedMasterMode::Symbolic);
    for (name, text) in FIXTURES {
        let value = record(text);
        let stats = compare_one(&settings, name, &value);
        let timing = &stats.factorized[0];
        eprintln!(
            "STAGED_FC {name}: a) contract {:.3} s, split {:.3} s, b) tensor reduce {:.3} s, c) lower {:.3} s; \
             {} patterns, {} tensors, pole order {}, lowered at {} terms; {} rows",
            timing.contract_seconds,
            timing.split_seconds,
            timing.tensor_reduce_seconds,
            timing.lower_seconds,
            timing.patterns,
            timing.tensors,
            timing.insertion_pole_order,
            timing.lowering_terms,
            stats.rows
        );
    }
}

/// The Retain master mode: the immediate value is the exact product (no
/// truncation); the staged value equals it untruncated.
#[test]
fn staged_factorised_records_equal_the_immediate_entry_under_retain() {
    let settings = site_settings(RustRedMasterMode::Retain);
    for (name, text) in FIXTURES.iter().take(4) {
        compare_one(&settings, name, &record(text));
    }
}

/// Captures of records of different graphs merge (the tensor tables unite)
/// and the merged value is the sum of the immediate values, in either merge
/// order and through a capture file.
#[test]
fn merged_factorised_captures_equal_the_sum() {
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let pairs = [
        (0, 4),
        (1, 2),
        (3, 5),
        (6, 0),
        (7, 8),
        (9, 12),
        (13, 14),
        (10, 11),
    ];
    for (left, right) in pairs {
        let (a, b) = (record(FIXTURES[left].1), record(FIXTURES[right].1));
        let what = format!("{} + {}", FIXTURES[left].0, FIXTURES[right].0);
        let order = [&a, &b]
            .iter()
            .map(|value| {
                let capture = staged(&settings, std::slice::from_ref(value), &exact())
                    .unwrap()
                    .0;
                let bound = capture.exact_through_bound().unwrap_or(i64::MAX);
                immediate_truncation(&settings, value).map_or(bound, |t| t.min(bound))
            })
            .min()
            .unwrap();
        let expected = truncate(
            &settings,
            &(immediate(&settings, &a) + immediate(&settings, &b)),
            order,
        );
        let lowered = |value: &FactorizedNumerator| {
            lower(
                &VAKINT,
                &settings,
                StageInput::FactorizedClosure {
                    records: std::slice::from_ref(value),
                    prefactors: &[value.prefactor.total()],
                },
                &exact(),
            )
            .unwrap()
            .0
        };
        let (ca, cb) = (lowered(&a), lowered(&b));
        for (first, second) in [(&ca, &cb), (&cb, &ca)] {
            let mut sum = first.clone();
            sum.absorb(second.clone()).unwrap();
            let mut bytes = Vec::new();
            sum.write(&mut bytes).unwrap();
            let back = LoweredCapture::read(&VAKINT, &mut bytes.as_slice()).unwrap();
            assert_eq!(
                back.fingerprint(),
                sum.fingerprint(),
                "{what}: file round trip"
            );
            assert_eq!(
                back.header().tensors(),
                sum.header().tensors(),
                "{what}: tensor table"
            );
            let (reduced, _) =
                reduce(&VAKINT, &settings, &back, &ReduceOptions::default()).unwrap();
            let (series, _) =
                finalize(&VAKINT, &settings, &reduced, &FinalizeOptions::new(order)).unwrap();
            assert_eq_exact(&what, &expected, &series.truncated(order).to_atom());
        }
        // One call with both records gives the same capture value.
        let (both, _, series) = staged(&settings, &[a.clone(), b.clone()], &exact()).unwrap();
        assert!(
            both.exact_through_bound()
                .is_none_or(|bound| bound >= order)
        );
        assert_eq_exact(
            &format!("{what} (one call)"),
            &expected,
            &series.truncated(order).to_atom(),
        );
    }
}

/// The remnant policy and the certificates: under `capture_only` without a
/// validity statement a record whose coefficient depends on ε (an insertion)
/// is refused before any work; with certificates it is captured; a stated
/// certificate below what the bucket requires is refused before the
/// reduction (`DepthBelowRequired`); a certificate list of the wrong length
/// is refused.
#[test]
fn factorised_captures_honour_policy_and_certificates() {
    let settings = site_settings(RustRedMasterMode::Symbolic);
    // A root with two insertions (pole order 2) whose cut is loop-free: its
    // value is a Local remnant, allowed as the sink's K1 policy allows it.
    let value = fixture("q-L3-root-q_L3_03-id4");
    assert!(!value.insertions.is_empty());
    let prefactors = [value.prefactor.total()];
    let input = || StageInput::FactorizedClosure {
        records: std::slice::from_ref(&value),
        prefactors: &prefactors,
    };
    let capture_only = |inputs: InputValidity| LowerOptions {
        remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
        inputs,
        ..LowerOptions::default()
    };
    let refused = lower(
        &VAKINT,
        &settings,
        input(),
        &capture_only(InputValidity::Unstated),
    );
    assert!(
        matches!(&refused, Err(StageError::Precondition(text)) if text.contains("validity")),
        "{:?}",
        refused.as_ref().err()
    );
    let order = immediate_truncation(&settings, &value).unwrap();
    let (exact_capture, _) = lower(
        &VAKINT,
        &settings,
        input(),
        &capture_only(InputValidity::AllExact),
    )
    .unwrap();
    assert!(exact_capture.exact_through_bound().unwrap() >= order);
    // The record's coefficient stated exact only through ε^−3: the capture's
    // bound drops below what the bucket requires.
    let shallow = lower(
        &VAKINT,
        &settings,
        input(),
        &capture_only(InputValidity::PerInput(vec![
            InputCertificate::ExactThrough(-3),
        ])),
    )
    .unwrap()
    .0;
    let shallow_bound = shallow.exact_through_bound().unwrap();
    assert!(
        shallow_bound < order,
        "certificate ignored: bound {shallow_bound}"
    );
    let decision = reduce_and_finalize_bucket(
        &VAKINT,
        &settings,
        [Ok(shallow)],
        &ReduceOptions::default(),
        &FinalizeOptions::new(order).requiring_stated_inputs(),
    );
    assert!(
        matches!(
            &decision,
            Err(StageError::DepthBelowRequired { required, exact_through })
                if *required == order && *exact_through == shallow_bound
        ),
        "{:?}",
        decision.as_ref().err()
    );
    let wrong = lower(
        &VAKINT,
        &settings,
        input(),
        &capture_only(InputValidity::PerInput(vec![])),
    );
    assert!(matches!(wrong, Err(StageError::Invalid(_))));
}

/// The tensor table: a placeholder name standing for two different tensors
/// is refused on merge; a capture without factorised records has an empty
/// table and no tensor lines.
#[test]
fn tensor_tables_refuse_conflicts() {
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let value = fixture("q-L2-child-q_L2_2-id1");
    let (capture, _, _) = staged(&settings, std::slice::from_ref(&value), &exact()).unwrap();
    let (name, tensor) = capture
        .header()
        .tensors()
        .iter()
        .next()
        .map(|(name, tensor)| (name.clone(), tensor.clone()))
        .expect("the fixture has an external tensor");
    let mut forged = capture.clone();
    forged
        .header
        .tensors
        .insert(name.clone(), tensor * Atom::num(2));
    let mut sum = capture.clone();
    assert!(matches!(
        sum.absorb(forged),
        Err(StageError::Incompatible {
            field: "tensors",
            ..
        })
    ));
    let plain = StageHeader::of(&VAKINT, &settings).unwrap();
    assert!(plain.tensors().is_empty());
    assert!(!super::codec::header_text_for_tests(&plain).contains("\ntensor "));
}

/// The producer's opaque scalars (lane-rows2, the static insertion form): a
/// table entry survives the codec, a value with an ε pole or a nested scalar
/// is refused, and one name standing for two entries is refused on merge.
#[test]
fn opaque_scalar_tables_round_trip_and_refuse_conflicts() {
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let value = fixture("q-L2-child-q_L2_2-id1");
    let (mut capture, _, _) = staged(&settings, std::slice::from_ref(&value), &exact()).unwrap();
    let eps = Atom::var(settings_symbol(&settings.epsilon_symbol));
    let name = "gammalooprs::rsigma_tablestest".to_owned();
    let entry = OpaqueScalar { value: Atom::num(1) + Atom::num(2) * &eps, exact_through: 3 };
    capture.add_opaque_scalars(BTreeMap::from([(name.clone(), entry.clone())])).unwrap();
    assert!(super::codec::header_text_for_tests(capture.header()).contains("\nscalar "));
    let read = LoweredCapture::read_text(&VAKINT, &capture.write_text()).unwrap();
    assert_eq!(read.header().scalars().get(&name), Some(&entry));
    let mut poles = capture.clone();
    assert!(matches!(
        poles.add_opaque_scalars(BTreeMap::from([("gammalooprs::rsigma_pole".to_owned(), OpaqueScalar { value: Atom::num(1) / &eps, exact_through: 3 })])),
        Err(StageError::Invalid(_))
    ));
    let mut nested = capture.clone();
    assert!(matches!(
        nested.add_opaque_scalars(BTreeMap::from([("gammalooprs::rsigma_nested".to_owned(), OpaqueScalar { value: Atom::var(settings_symbol(&name)), exact_through: 3 })])),
        Err(StageError::Invalid(_))
    ));
    let mut forged = capture.clone();
    forged.header.scalars.insert(name.clone(), OpaqueScalar { value: Atom::num(2), exact_through: 3 });
    let mut sum = capture.clone();
    assert!(matches!(sum.absorb(forged), Err(StageError::Incompatible { field: "scalars", .. })));
    let plain = StageHeader::of(&VAKINT, &settings).unwrap();
    assert!(plain.scalars().is_empty());
}

/// Acceptance and timing on dumped records (`VAKINT_TEST_STAGE_FACTORIZED_DUMPS`,
/// colon-separated directories searched recursively for `*.record.txt`):
/// every record staged = immediate (or both refuse with the same reason
/// class), and per graph the merged capture = the sum of the immediate values.
#[test]
fn staged_factorised_dumps_equal_the_immediate_entry() {
    let Some(directories) = std::env::var_os("VAKINT_TEST_STAGE_FACTORIZED_DUMPS") else {
        eprintln!("VAKINT_TEST_STAGE_FACTORIZED_DUMPS unset: skipped");
        return;
    };
    fn walk(directory: &std::path::Path, out: &mut Vec<std::path::PathBuf>) {
        for entry in std::fs::read_dir(directory).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                walk(&path, out);
            } else if path.to_string_lossy().ends_with(".record.txt") {
                out.push(path);
            }
        }
    }
    let mut files = Vec::new();
    for directory in std::env::split_paths(&directories) {
        walk(&directory, &mut files);
    }
    files.sort();
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let (mut equal, mut both_refused) = (0, 0);
    let mut by_graph = BTreeMap::<String, Vec<FactorizedNumerator>>::new();
    let mut totals = [0.0f64; 4];
    for path in &files {
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        let value = record(&std::fs::read_to_string(path).unwrap());
        let immediate_value = evaluate_factorized_closure(
            &VAKINT,
            &settings,
            std::slice::from_ref(&value),
            &[value.prefactor.total()],
        );
        let staged_value = staged(&settings, std::slice::from_ref(&value), &exact());
        match (immediate_value, staged_value) {
            (Ok(expected), Ok((capture, stats, series))) => {
                let got = match immediate_truncation(&settings, &value) {
                    Some(order) => {
                        assert!(
                            capture.exact_through_bound().is_none_or(|b| b >= order),
                            "{name}"
                        );
                        series.truncated(order).to_atom()
                    }
                    None => series.to_atom(),
                };
                assert_eq_exact(&name, &expected.value.expand(), &got);
                equal += 1;
                let t = &stats.factorized[0];
                totals[0] += t.contract_seconds;
                totals[1] += t.split_seconds;
                totals[2] += t.tensor_reduce_seconds;
                totals[3] += t.lower_seconds;
                eprintln!(
                    "STAGED_FC_DUMP {name}: EQ; a) {:.3} s split {:.3} s b) {:.3} s c) {:.3} s; peak {:?} B; {} rows, {} tensors",
                    t.contract_seconds,
                    t.split_seconds,
                    t.tensor_reduce_seconds,
                    t.lower_seconds,
                    t.peak_rss_bytes,
                    stats.rows,
                    t.tensors
                );
                let graph = value
                    .label
                    .split_whitespace()
                    .find_map(|token| token.strip_prefix("graph="))
                    .unwrap_or("unlabelled")
                    .to_owned();
                by_graph.entry(graph).or_default().push(value);
            }
            (Err(immediate_error), Err(staged_error)) => {
                eprintln!("STAGED_FC_DUMP {name}: both refuse: {immediate_error} | {staged_error}");
                both_refused += 1;
            }
            (immediate_value, staged_value) => panic!(
                "{name}: immediate {:?} but staged {:?}",
                immediate_value.map(|v| v.value),
                staged_value.map(|(_, _, series)| series.to_atom())
            ),
        }
    }
    // Per graph: one staged call over all its records = the sum.
    let mut graphs = 0;
    for (graph, records) in &by_graph {
        if records.len() < 2 {
            continue;
        }
        let (capture, _, series) = staged(&settings, records, &exact()).unwrap();
        let order = records
            .iter()
            .filter_map(|value| immediate_truncation(&settings, value))
            .chain(capture.exact_through_bound())
            .min();
        let sum = records
            .iter()
            .fold(Atom::Zero, |sum, value| sum + immediate(&settings, value));
        match order {
            Some(order) => assert_eq_exact(
                &format!("graph {graph}"),
                &truncate(&settings, &sum, order),
                &series.truncated(order).to_atom(),
            ),
            // every record exactly zero, none truncated
            None => assert_eq_exact(&format!("graph {graph}"), &sum.expand(), &series.to_atom()),
        }
        graphs += 1;
    }
    eprintln!(
        "STAGED_FC_DUMPS: {} records: {equal} EQ, {both_refused} refused by both; {graphs} graphs merged EQ; \
         seconds a) {:.2} split {:.2} b) {:.2} c) {:.2}",
        files.len(),
        totals[0],
        totals[1],
        totals[2],
        totals[3]
    );
    assert_eq!(equal + both_refused, files.len());
    assert!(equal > 0);
}

/// THE LINEAR FORM (lane irlin): each external structure `T_j` of a record
/// gets a caller coefficient `C_j`; the value is `Σ_j C_j S_j`.
/// (1) `C_j = T_j` gives the ordinary immediate value exactly; (2) two (or
/// more) blocks given DIFFERENT scalar coefficients equal the hand-assembled
/// sum of the blocks `S_j` (each read with the indicator coefficient of its
/// structure); (3) the staged linear entry (C_j substituted before the
/// lowering) through d) and e) equals the immediate linear value through the
/// order both are exact at (the immediate truncation lowered by the pole
/// order 1 of the coefficients).
#[test]
fn linear_closure_entry_equals_the_hand_assembled_sum() {
    use crate::p_integral::factorized::{
        ValidatedRecord, evaluate_validated_closure_linear, lower_factorized_closure_staged_linear,
    };
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let epsilon = Atom::var(settings_symbol(&settings.epsilon_symbol));
    let coefficient = |j: usize| Atom::num(j as i64 + 2) + Atom::num(j as i64 + 1) / &epsilon;
    let mut multi = 0;
    for name in [
        "Q-L2-ir-hard-Q_L2_17-id3",
        "q-L3-ir-hard-q_L3_06-id5",
        "q-L3-ir-hard2-q_L3_03-id5",
        "q-L2-child-q_L2_2-id1",
    ] {
        let value = fixture(name);
        let validated = ValidatedRecord::new(value.clone()).unwrap();
        let prefactor = value.prefactor.total();
        let linear = |c: &mut dyn FnMut(&Atom, u32) -> Result<Atom, String>| {
            evaluate_validated_closure_linear(&VAKINT, &settings, &validated, &prefactor, c)
                .unwrap_or_else(|error| panic!("{name}: {error}"))
                .value
                .expand()
        };
        // (1) identity
        let mut structures = Vec::new();
        let identity = linear(&mut |t, _| {
            structures.push(t.clone());
            Ok(t.clone())
        });
        assert_eq_exact(name, &immediate(&settings, &value), &identity);
        let distinct = structures
            .iter()
            .collect::<std::collections::BTreeSet<_>>()
            .len();
        assert_eq!(distinct, structures.len(), "{name}: structures repeat");
        if structures.len() >= 2 {
            multi += 1;
        }
        let index = |t: &Atom| structures.iter().position(|s| s == t).unwrap();
        // (2) blocks and the hand-assembled sum
        let mut hand = Atom::Zero;
        for j in 0..structures.len() {
            let block = linear(&mut |t, _| Ok(Atom::num(i64::from(index(t) == j))));
            hand += coefficient(j) * block;
        }
        let got = linear(&mut |t, _| Ok(coefficient(index(t))));
        assert_eq_exact(name, &hand.expand(), &got);
        // (3) staged
        let (capture, _) = lower_factorized_closure_staged_linear(
            &VAKINT,
            &settings,
            std::slice::from_ref(&value),
            std::slice::from_ref(&prefactor),
            &exact(),
            None,
            &mut |r, t, _| {
                assert_eq!(r, 0);
                Ok(coefficient(index(t)))
            },
        )
        .unwrap_or_else(|error| panic!("{name}: {error}"));
        let bound = capture.exact_through_bound().unwrap_or(i64::MIN);
        let (reduced, _) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
        let (series, _) = finalize(&VAKINT, &settings, &reduced, &FinalizeOptions::new(bound)).unwrap();
        // the immediate value is complete through ε^order (its truncation, else
        // the record's depth): the products with a simple pole through ε^(order-1)
        let order = immediate_truncation(&settings, &value).unwrap_or_else(|| {
            let FactorizedKind::Closure(spec) = &value.kind else {
                panic!("not a closure record");
            };
            closure_settings(&settings, &value, spec).unwrap().2 - value.loops() as i64 - 1
        });
        assert!(bound >= order, "{name}: capture bound {bound} below {order}");
        assert_eq_exact(
            name,
            &truncate(&settings, &got, order - 1),
            &series.truncated(order - 1).to_atom(),
        );
        eprintln!("LINEAR_FC {name}: {} structures", structures.len());
    }
    assert!(multi > 0, "no fixture with two blocks");
}

/// The staged linear entry refuses a coefficient that is not a scalar.
#[test]
fn linear_staged_entry_refuses_a_tensor_coefficient() {
    use crate::p_integral::factorized::lower_factorized_closure_staged_linear;
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let value = fixture("Q-L2-ir-hard-Q_L2_17-id3");
    let error = lower_factorized_closure_staged_linear(
        &VAKINT,
        &settings,
        std::slice::from_ref(&value),
        &[value.prefactor.total()],
        &exact(),
        None,
        &mut |_, t, _| Ok(t.clone() + Atom::num(1)),
    )
    .map(|_| ())
    .unwrap_err();
    assert!(error.to_string().contains("not a scalar") || error.to_string().contains("coefficient"), "{error}");
}

// ------------------------------------------------- zero-loop records (lane-stages/cr item 1)

/// Zero-loop IR hard records (closure/tree.rs) dumped from main `010db7ae3b`
/// (gate binary `d61ed50e…`, `skeleton-probe` Q L2, main profile +
/// `GAMMALOOP_UNCONTRACTED_DUMP`; lane-stages/cr): the eight distinct ones of
/// the sixteen of Q L2 — the `ct:` vertex alone with its insertion (a simple
/// pole), Taylor degree 0 with the Dirac vertex projector and degree 1
/// without projector.
const ZERO_LOOP_FIXTURES: [(&str, &str); 8] = [
    (
        "Q-L2-ir-hard0-Q_L2_01-id4",
        include_str!("fixtures/factorized/Q-L2-ir-hard0-Q_L2_01-id4.record.txt"),
    ),
    (
        "Q-L2-ir-hard0-Q_L2_02-id4",
        include_str!("fixtures/factorized/Q-L2-ir-hard0-Q_L2_02-id4.record.txt"),
    ),
    (
        "Q-L2-ir-hard0-Q_L2_08-id4",
        include_str!("fixtures/factorized/Q-L2-ir-hard0-Q_L2_08-id4.record.txt"),
    ),
    (
        "Q-L2-ir-hard0-Q_L2_09-id4",
        include_str!("fixtures/factorized/Q-L2-ir-hard0-Q_L2_09-id4.record.txt"),
    ),
    (
        "Q-L2-ir-hard0-Q_L2_10-id4",
        include_str!("fixtures/factorized/Q-L2-ir-hard0-Q_L2_10-id4.record.txt"),
    ),
    (
        "Q-L2-ir-hard0-Q_L2_11-id4",
        include_str!("fixtures/factorized/Q-L2-ir-hard0-Q_L2_11-id4.record.txt"),
    ),
    (
        "Q-L2-ir-hard0-Q_L2_17-id4",
        include_str!("fixtures/factorized/Q-L2-ir-hard0-Q_L2_17-id4.record.txt"),
    ),
    (
        "Q-L2-ir-hard0-Q_L2_20-id4",
        include_str!("fixtures/factorized/Q-L2-ir-hard0-Q_L2_20-id4.record.txt"),
    ),
];

/// The capture of one zero-loop record is rows-free: one `Local` remnant
/// leaf stating what it is, no reduction input.
fn assert_remnant_only(name: &str, capture: &LoweredCapture, stats: &LowerStats) {
    assert_eq!(capture.size().rows, 0, "{name}: rows");
    assert_eq!(capture.size().contexts, 0, "{name}: contexts");
    assert_eq!(
        capture.remnant().counts,
        BTreeMap::from([(RemnantReason::Local, 1)]),
        "{name}: remnant counts"
    );
    assert_eq!(capture.remnant().dispositions.len(), 1, "{name}");
    assert_eq!(
        capture.remnant().dispositions[0].detail,
        crate::p_integral::factorized::ZERO_LOOP_REMNANT,
        "{name}: the leaf's statement"
    );
    assert_eq!(stats.accounting.inputs, 1, "{name}");
    assert_eq!(stats.accounting.remnant, 1, "{name}");
    assert_eq!(stats.accounting.rows, 0, "{name}");
}

/// ITEM 1 (lane-stages/cr): a zero-loop record is captured, not refused:
/// capture → d) → e) (the tensor table substituted) equals the immediate
/// entry exactly, truncated where it truncates; the capture has no rows, one
/// `Local` remnant leaf, a tensor table when the record has non-numeric
/// structures; written and read back it keeps its fingerprint and value;
/// its bound is the input certificate's order (exact inputs: unbounded).
#[test]
fn zero_loop_records_are_captured_as_remnants() {
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let mut nonzero = 0;
    let mut with_table = 0;
    for (name, text) in ZERO_LOOP_FIXTURES {
        let value = record(text);
        assert_eq!(value.loops(), 0, "{name}");
        if !immediate(&settings, &value).is_zero() {
            nonzero += 1;
        }
        let stats = compare_one(&settings, name, &value);
        let (capture, stats_again, series) =
            staged(&settings, std::slice::from_ref(&value), &exact()).unwrap();
        assert_eq!(stats.rows, stats_again.rows);
        assert_remnant_only(name, &capture, &stats_again);
        let FactorizedKind::Closure(spec) = &value.kind else {
            panic!("not a closure record");
        };
        let depth_order = closure_settings(&settings, &value, spec).unwrap().2 - 1;
        assert_eq!(
            capture.exact_through_bound(),
            Some(depth_order),
            "{name}: exact inputs: the depth"
        );
        if !capture.header().tensors().is_empty() {
            with_table += 1;
        }
        // through a capture file
        let mut bytes = Vec::new();
        capture.write(&mut bytes).unwrap();
        let back = LoweredCapture::read(&VAKINT, &mut bytes.as_slice()).unwrap();
        assert_eq!(back.fingerprint(), capture.fingerprint(), "{name}: file round trip");
        let text_back = LoweredCapture::read_text(&VAKINT, &capture.write_text()).unwrap();
        assert_eq!(text_back.fingerprint(), capture.fingerprint(), "{name}: text round trip");
        let (reduced, _) = reduce(&VAKINT, &settings, &back, &ReduceOptions::default()).unwrap();
        let (again, _) =
            finalize(&VAKINT, &settings, &reduced, &FinalizeOptions::new(-1)).unwrap();
        assert_eq_exact(name, &series.to_atom(), &again.to_atom());
        // a stated certificate bounds the capture
        let (shallow, _) = lower(
            &VAKINT,
            &settings,
            StageInput::FactorizedClosure {
                records: std::slice::from_ref(&value),
                prefactors: &[value.prefactor.total()],
            },
            &LowerOptions {
                remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
                inputs: InputValidity::PerInput(vec![InputCertificate::ExactThrough(0)]),
                ..LowerOptions::default()
            },
        )
        .unwrap();
        assert_eq!(shallow.exact_through_bound(), Some(depth_order.min(0)), "{name}: certificate");
    }
    assert!(with_table > 0, "no zero-loop fixture with a tensor table");
    assert!(nonzero >= 6, "only {nonzero} zero-loop fixtures have a nonzero value");
}

/// ITEM 1, the linear entry: `Σ_j C_j S_j` of a zero-loop record staged then
/// finalised equals the immediate linear value exactly (an ε-free C_j: at
/// the immediate truncation; a C_j with a simple pole: one order lower, as
/// the immediate value is complete only there), with no tensor table.
#[test]
fn zero_loop_records_in_the_linear_entry_equal_the_immediate_linear_value() {
    use crate::p_integral::factorized::{
        ValidatedRecord, evaluate_validated_closure_linear, lower_factorized_closure_staged_linear,
    };
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let epsilon = Atom::var(settings_symbol(&settings.epsilon_symbol));
    for (name, text) in ZERO_LOOP_FIXTURES {
        let value = record(text);
        let validated = ValidatedRecord::new(value.clone()).unwrap();
        let prefactor = value.prefactor.total();
        let FactorizedKind::Closure(spec) = &value.kind else {
            panic!("not a closure record");
        };
        let complete = immediate_truncation(&settings, &value)
            .unwrap_or_else(|| closure_settings(&settings, &value, spec).unwrap().2 - 1);
        for (pole, shift) in [(false, 0), (true, 1)] {
            let mut structures = Vec::<Atom>::new();
            let mut c = |t: &Atom| {
                let j = match structures.iter().position(|s| s == t) {
                    Some(j) => j,
                    None => {
                        structures.push(t.clone());
                        structures.len() - 1
                    }
                } as i64;
                if pole {
                    Atom::num(j + 2) + Atom::num(j + 1) / &epsilon
                } else {
                    Atom::num(j + 3) + Atom::num(2 * j + 1) * &epsilon
                }
            };
            let expected = evaluate_validated_closure_linear(
                &VAKINT,
                &settings,
                &validated,
                &prefactor,
                &mut |t, _| Ok(c(t)),
            )
            .unwrap_or_else(|error| panic!("{name}: {error}"))
            .value
            .expand();
            let (capture, stats) = lower_factorized_closure_staged_linear(
                &VAKINT,
                &settings,
                std::slice::from_ref(&value),
                std::slice::from_ref(&prefactor),
                &exact(),
                None,
                &mut |_, t, _| Ok(c(t)),
            )
            .unwrap_or_else(|error| panic!("{name}: {error}"));
            assert_remnant_only(name, &capture, &stats);
            assert!(capture.header().tensors().is_empty(), "{name}: linear: no table");
            let (reduced, _) =
                reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
            let bound = capture.exact_through_bound().unwrap();
            let (series, _) =
                finalize(&VAKINT, &settings, &reduced, &FinalizeOptions::new(bound.min(64)))
                    .unwrap();
            let order = complete - shift;
            assert_eq_exact(
                &format!("{name} (linear, pole {pole})"),
                &truncate(&settings, &expected, order),
                &series.truncated(order).to_atom(),
            );
        }
    }
}

/// ITEM 1, merging and the policy: a zero-loop record and a looped record
/// in one staged call, and their captures merged in a bucket, equal the sum
/// of the immediate values; a policy that does not allow `Local` refuses the
/// zero-loop record (`NotCapturable`, before anything is captured), and an
/// unstated ε-dependent block under a capture policy is refused.
#[test]
fn zero_loop_captures_merge_and_follow_the_policy() {
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let tree = record(ZERO_LOOP_FIXTURES[0].1);
    let looped = fixture("Q-L2-ir-hard-Q_L2_17-id3");
    let order = [&tree, &looped]
        .iter()
        .filter_map(|value| immediate_truncation(&settings, value))
        .min()
        .unwrap_or(-1)
        .min(0);
    let expected = truncate(
        &settings,
        &(immediate(&settings, &tree) + immediate(&settings, &looped)),
        order,
    );
    let (_, _, series) = staged(&settings, &[tree.clone(), looped.clone()], &exact()).unwrap();
    assert_eq_exact("one call", &expected, &series.truncated(order).to_atom());
    let single = |value: &FactorizedNumerator| {
        Ok(staged(&settings, std::slice::from_ref(value), &exact())?.0)
    };
    let bucket = reduce_and_finalize_bucket(
        &VAKINT,
        &settings,
        [single(&looped), single(&tree)],
        &ReduceOptions::default(),
        &FinalizeOptions::new(order),
    )
    .unwrap();
    assert_eq_exact("bucket", &expected, &bucket.series.truncated(order).to_atom());
    let input = StageInput::FactorizedClosure {
        records: std::slice::from_ref(&tree),
        prefactors: &[tree.prefactor.total()],
    };
    let refused = lower(
        &VAKINT,
        &settings,
        input,
        &LowerOptions {
            remnant: RemnantPolicy::capture_only(),
            inputs: InputValidity::AllExact,
            ..LowerOptions::default()
        },
    );
    assert!(
        matches!(
            &refused,
            Err(StageError::NotCapturable { disposition })
                if disposition.outcome == Outcome::Remnant(RemnantReason::Local)
        ),
        "{:?}",
        refused.as_ref().err()
    );
    let unstated = lower(
        &VAKINT,
        &settings,
        StageInput::FactorizedClosure {
            records: std::slice::from_ref(&tree),
            prefactors: &[tree.prefactor.total()],
        },
        &LowerOptions {
            remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
            ..LowerOptions::default()
        },
    );
    assert!(
        matches!(&unstated, Err(StageError::Precondition(text)) if text.contains("validity")),
        "{:?}",
        unstated.as_ref().err()
    );
}

// ------------------------------- kinematic invariants in linear coefficients (lane-stages/cr item 2)

/// `Q(e, mink(D))` of a record (the caller's index-free scalar-product slot).
fn caller_momentum(value: &FactorizedNumerator, edge: usize) -> Atom {
    use crate::p_integral::factorized::names;
    symbolica::function!(
        symbolica::symbol!(names::MOMENTUM),
        Atom::num(edge as i64),
        symbolica::function!(symbolica::symbol!(names::MINK), Atom::var(value.dimension))
    )
}

/// `spenso::dot(Q(a, mink(D)), Q(b, mink(D)))` of a record.
fn caller_dot(value: &FactorizedNumerator, a: usize, b: usize) -> Atom {
    use crate::p_integral::factorized::names;
    symbolica::function!(
        symbolica::symbol!(names::DOT),
        caller_momentum(value, a),
        caller_momentum(value, b)
    )
}

fn external_edges(value: &FactorizedNumerator) -> Vec<usize> {
    value.edges.iter().filter(|e| e.is_external()).map(|e| e.id).collect()
}

/// ITEM 2 (lane-stages/cr): a soft-side coefficient `C_j` carrying
/// kinematic invariants of the record's EXTERNAL momenta (the root
/// external's square `dot(Q(a),Q(a))`, a mixed `dot(Q(a),Q(b))`, also in a
/// denominator) is admitted by the staged linear entry: the invariants ride
/// as table symbols through c), d) and e) and the value equals the
/// immediate linear value exactly (through the order both are complete at:
/// one below the immediate truncation, `C_j` having a simple pole); the
/// table holds exactly the invariants; two captures with the same invariant
/// merge.
#[test]
fn linear_staged_entry_carries_kinematic_invariants_of_the_externals() {
    use crate::p_integral::factorized::{
        ValidatedRecord, evaluate_validated_closure_linear, lower_factorized_closure_staged_linear,
    };
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let epsilon = Atom::var(settings_symbol(&settings.epsilon_symbol));
    let mut captures = Vec::new();
    let names = [
        "Q-L2-ir-hard-Q_L2_17-id3",
        "q-L3-ir-hard-q_L3_06-id5",
        "q-L3-ir-hard2-q_L3_03-id5",
    ];
    let records = names
        .iter()
        .map(|name| (name.to_string(), fixture(name)))
        .chain(ZERO_LOOP_FIXTURES[..4].iter().map(|(name, text)| (name.to_string(), record(text))))
        .collect::<Vec<_>>();
    for (name, value) in &records {
        let externals = external_edges(value);
        let (a, b) = (externals[0], externals[1]);
        let square = caller_dot(value, a, a);
        let mixed = caller_dot(value, a, b);
        let validated = ValidatedRecord::new(value.clone()).unwrap();
        let prefactor = value.prefactor.total();
        let mut structures = Vec::<Atom>::new();
        let mut c = |t: &Atom| {
            let j = match structures.iter().position(|s| s == t) {
                Some(j) => j,
                None => {
                    structures.push(t.clone());
                    structures.len() - 1
                }
            } as i64;
            Atom::num(j + 2)
                + Atom::num(j + 1) * &square / &epsilon
                + Atom::num(3) * &mixed / &square
        };
        let expected = evaluate_validated_closure_linear(
            &VAKINT,
            &settings,
            &validated,
            &prefactor,
            &mut |t, _| Ok(c(t)),
        )
        .unwrap_or_else(|error| panic!("{name}: {error}"))
        .value
        .expand();
        assert!(!expected.is_zero(), "{name}");
        let (capture, _) = lower_factorized_closure_staged_linear(
            &VAKINT,
            &settings,
            std::slice::from_ref(value),
            std::slice::from_ref(&prefactor),
            &exact(),
            None,
            &mut |_, t, _| Ok(c(t)),
        )
        .unwrap_or_else(|error| panic!("{name}: {error}"));
        let table = capture.header().tensors();
        let mut values = table.values().cloned().collect::<Vec<_>>();
        values.sort();
        let mut wanted = vec![square.clone(), mixed.clone()];
        wanted.sort();
        assert_eq!(values, wanted, "{name}: the table holds exactly the invariants");
        let (reduced, _) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
        let bound = capture.exact_through_bound().unwrap().min(64);
        let (series, _) = finalize(&VAKINT, &settings, &reduced, &FinalizeOptions::new(bound)).unwrap();
        let FactorizedKind::Closure(spec) = &value.kind else {
            panic!("not a closure record");
        };
        let order = immediate_truncation(&settings, value).unwrap_or_else(|| {
            closure_settings(&settings, value, spec).unwrap().2 - value.loops() as i64 - 1
        }) - 1;
        assert_eq_exact(
            name,
            &truncate(&settings, &expected, order),
            &series.truncated(order).to_atom(),
        );
        eprintln!("INVARIANT_FC {name}: {} structures, order {order}", structures.len());
        captures.push(capture);
    }
    // the same invariant in two captures: the tables unite
    let mut sum = captures[0].clone();
    sum.absorb(captures[1].clone()).unwrap();
    assert!(sum.header().tensors().len() >= captures[0].header().tensors().len());
}

/// ITEM 2, what stays refused, each with its reason named: an open index, the
/// momentum of a loop or internal line, a momentum of an edge the record does
/// not have, a vector (a tensor without index), any other function of
/// non-numeric arguments; the refusal happens before anything is captured.
#[test]
fn linear_staged_entry_refuses_non_scalar_coefficients_by_reason() {
    use crate::p_integral::factorized::{lower_factorized_closure_staged_linear, names};
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let value = fixture("Q-L2-ir-hard-Q_L2_17-id3");
    let a = external_edges(&value)[0];
    let internal = value.edges.iter().find(|e| !e.is_external()).unwrap().id;
    let indexed = symbolica::function!(
        symbolica::symbol!(names::MOMENTUM),
        Atom::num(a as i64),
        symbolica::function!(
            symbolica::symbol!(names::MINK),
            Atom::var(value.dimension),
            symbolica::function!(symbolica::symbol!(names::HEDGE), Atom::num(9), Atom::num(1))
        )
    );
    let cases = [
        ("open index", &indexed * &indexed, "an open index"),
        (
            "internal line",
            caller_dot(&value, internal, internal),
            "the momentum of the loop or internal line",
        ),
        ("absent edge", caller_dot(&value, 99, 99), "names no edge of the record"),
        ("vector", caller_momentum(&value, a), "a tensor"),
        (
            "function",
            symbolica::function!(
                symbolica::symbol!("gammalooprs::cr_test_function"),
                Atom::var(value.dimension)
            ),
            "a tensor",
        ),
    ];
    for (what, offence, reason) in cases {
        let error = lower_factorized_closure_staged_linear(
            &VAKINT,
            &settings,
            std::slice::from_ref(&value),
            &[value.prefactor.total()],
            &exact(),
            None,
            &mut |_, _, _| Ok(Atom::num(2) + &offence),
        )
        .map(|_| ())
        .unwrap_err()
        .to_string();
        assert!(
            error.contains("is not a scalar") && error.contains(reason),
            "{what}: {error}"
        );
    }
}

/// The certificate of the staged linear entry (lane-stages/cr): the C_j
/// multiply every coefficient of the record, so a truncated certificate is
/// lowered by their smallest ε power — a C_j with a simple pole gives a
/// bound one order below the same record with an ε-free C_j; an exact
/// certificate stays unbounded by them.
#[test]
fn linear_staged_certificate_counts_the_pole_of_the_coefficients() {
    use crate::p_integral::factorized::lower_factorized_closure_staged_linear;
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let epsilon = Atom::var(settings_symbol(&settings.epsilon_symbol));
    for value in [fixture("Q-L2-ir-hard-Q_L2_17-id3"), record(ZERO_LOOP_FIXTURES[0].1)] {
        let bound = |pole: bool, inputs: InputValidity| {
            let options = LowerOptions {
                remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
                inputs,
                ..LowerOptions::default()
            };
            let mut structures = Vec::<Atom>::new();
            lower_factorized_closure_staged_linear(
                &VAKINT,
                &settings,
                std::slice::from_ref(&value),
                &[value.prefactor.total()],
                &options,
                Some(u32::from(pole)),
                &mut |_, t, _| {
                    let j = match structures.iter().position(|s| s == t) {
                        Some(j) => j,
                        None => {
                            structures.push(t.clone());
                            structures.len() - 1
                        }
                    } as i64;
                    Ok(if pole {
                        Atom::num(j + 1) / &epsilon + Atom::num(j + 2)
                    } else {
                        Atom::num(j + 3)
                    })
                },
            )
            .map(|(capture, _)| {
                eprintln!(
                    "CERT_FC {} pole={pole}: size {:?} remnant {:?} bound {:?}",
                    value.label,
                    capture.size(),
                    capture.remnant().exact_through,
                    capture.exact_through_bound()
                );
                capture.exact_through_bound()
            })
            .unwrap_or_else(|error| panic!("{}: {error}", value.label))
        };
        let truncated = || InputValidity::PerInput(vec![InputCertificate::ExactThrough(-3)]);
        let product = || {
            InputValidity::PerInput(vec![InputCertificate::Product(vec![
                FactorValidity::truncated(-3, -3),
            ])])
        };
        assert_eq!(
            bound(true, truncated()).unwrap(),
            bound(false, truncated()).unwrap() - 1,
            "{}: ExactThrough",
            value.label
        );
        assert_eq!(
            bound(true, product()).unwrap(),
            bound(false, product()).unwrap() - 1,
            "{}: Product",
            value.label
        );
        assert_eq!(
            bound(true, InputValidity::AllExact),
            bound(false, InputValidity::AllExact),
            "{}: exact",
            value.label
        );
    }
}

// ------------------------------------- review of 6ce9a8fd3b (lane-stages/cr item 3)

/// ITEM 3 (lane-stages/cr), the review of `6ce9a8fd3b` (the staged linear
/// entry drops terms whose C_j expands to exactly 0): (a) every C_j zero
/// with a TRUNCATED certificate (the case that was refused before) gives an
/// EMPTY capture that states its inputs certified; a bucket of it alone
/// finalises (requiring stated inputs) to an exact zero, and beside another
/// capture changes nothing (same series) — an exact zero, not a missing
/// record; (b) some C_j zero: staged = immediate linear exactly; (c) the
/// zero test is made after `D -> 4 - 2ε`: a C_j = D − 4 (zero only at
/// D = 4) is NOT dropped and gives the immediate value with D = 4 − 2ε.
#[test]
fn linear_entry_drops_exactly_zero_coefficients_only() {
    use crate::p_integral::factorized::{
        ValidatedRecord, evaluate_validated_closure_linear, lower_factorized_closure_staged_linear,
    };
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let epsilon = Atom::var(settings_symbol(&settings.epsilon_symbol));
    let truncated = || LowerOptions {
        remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
        inputs: InputValidity::PerInput(vec![InputCertificate::ExactThrough(1)]),
        ..LowerOptions::default()
    };
    let bucket = |captures: Vec<LoweredCapture>| {
        reduce_and_finalize_bucket(
            &VAKINT,
            &settings,
            captures.into_iter().map(Ok),
            &ReduceOptions::default(),
            &FinalizeOptions::new(-1).requiring_stated_inputs(),
        )
        .unwrap()
        .series
    };
    for value in [fixture("Q-L2-ir-hard-Q_L2_17-id3"), record(ZERO_LOOP_FIXTURES[0].1)] {
        let name = value.label.clone();
        let prefactor = value.prefactor.total();
        let staged_with = |c: &mut dyn FnMut(usize, &Atom) -> Atom, options: &LowerOptions| {
            lower_factorized_closure_staged_linear(
                &VAKINT,
                &settings,
                std::slice::from_ref(&value),
                std::slice::from_ref(&prefactor),
                options,
                Some(0),
                &mut |_, t, _| Ok(c(0, t)),
            )
            .unwrap_or_else(|error| panic!("{name}: {error}"))
        };
        // (a) every C_j zero: every pattern is dropped and counted once
        crate::p_integral::route_census::reset();
        let (empty, stats) = staged_with(&mut |_, _| Atom::Zero, &truncated());
        let dropped = crate::p_integral::route_census::take()
            .get("route:vakint_staged_zero_coefficient_pattern")
            .copied()
            .unwrap_or(0);
        assert!(empty.is_empty(), "{name}: an all-zero record captures nothing");
        // the record's declared bound a - L (owners' static rule): its
        // certificate, not which coefficients happen to vanish
        assert_eq!(empty.exact_through_bound(), Some(1 - value.loops() as i64), "{name}");
        assert_eq!(empty.header().input_validity(), INPUTS_CERTIFIED, "{name}");
        assert_eq!(stats.factorized.len(), 1, "{name}: the record is accounted");
        assert_eq!(stats.factorized[0].patterns, 0, "{name}");
        assert_eq!(stats.accounting.inputs, 0, "{name}: nothing was lowered");
        let alone = bucket(vec![empty.clone()]);
        assert!(alone.to_atom().is_zero(), "{name}: the bucket of the empty capture is zero");
        let mut seen = Vec::<Atom>::new();
        let (other, other_stats) = staged_with(
            &mut |_, t| {
                let j = seen.iter().position(|s| s == t).unwrap_or_else(|| {
                    seen.push(t.clone());
                    seen.len() - 1
                });
                Atom::num(j as i64 + 3)
            },
            &truncated(),
        );
        assert!(!other.is_empty(), "{name}");
        let patterns = other_stats.factorized[0].patterns as u64;
        assert_eq!(dropped, patterns, "{name}: each dropped pattern is counted once (the patterns a nonzero C_j keeps)");
        assert_eq_exact(
            &format!("{name}: beside another capture"),
            &bucket(vec![other.clone()]).to_atom(),
            &bucket(vec![other, empty]).to_atom(),
        );
        // (b) and (c) against the immediate linear value
        let validated = ValidatedRecord::new(value.clone()).unwrap();
        let FactorizedKind::Closure(spec) = &value.kind else {
            panic!("not a closure record");
        };
        let complete = immediate_truncation(&settings, &value).unwrap_or_else(|| {
            closure_settings(&settings, &value, spec).unwrap().2 - value.loops() as i64 - 1
        });
        let dimension = Atom::var(value.dimension);
        let in_epsilon = Atom::num(4) - Atom::num(2) * &epsilon;
        let cases: [(&str, Box<dyn Fn(usize) -> Atom>); 2] = [
            (
                "some zero",
                Box::new(|j: usize| if j % 2 == 0 { Atom::Zero } else { Atom::num(j as i64 + 1) }),
            ),
            ("D - 4", Box::new(|j: usize| (&dimension - Atom::num(4)) * Atom::num(j as i64 + 1))),
        ];
        for (what, coefficient) in cases {
            let mut structures = Vec::<Atom>::new();
            let mut index = |t: &Atom| match structures.iter().position(|s| s == t) {
                Some(j) => j,
                None => {
                    structures.push(t.clone());
                    structures.len() - 1
                }
            };
            let expected = evaluate_validated_closure_linear(
                &VAKINT,
                &settings,
                &validated,
                &prefactor,
                &mut |t, _| Ok(coefficient(index(t))),
            )
            .unwrap()
            .value
            .replace(dimension.clone())
            .with(in_epsilon.clone())
            .expand();
            let (capture, _) = staged_with(&mut |_, t| coefficient(index(t)), &exact());
            if what == "D - 4" {
                assert!(!capture.is_empty(), "{name}: D - 4 was dropped");
            }
            let (reduced, _) =
                reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
            let bound = capture.exact_through_bound().map_or(64, |b| b.min(64));
            let (series, _) =
                finalize(&VAKINT, &settings, &reduced, &FinalizeOptions::new(bound)).unwrap();
            assert_eq_exact(
                &format!("{name}: {what}"),
                &truncate(&settings, &expected, complete),
                &series.truncated(complete).to_atom(),
            );
        }
    }
}

/// REGRESSION of e72400043f (capture lane, q and qqQ L3): an exact C_j that
/// is RATIONAL in ε (`…/(ε(4−2ε))`, the dimension in a denominator) with a
/// truncated certificate was refused ("not a Laurent polynomial"). Its
/// valuation is read on the rational function: the root IR records of a
/// quark entry and a zero-loop record are captured, the truncated bound is
/// that of the same record with an ε-free C_j minus 1 (valuation −1), and
/// with exact inputs staged = immediate linear exactly (one order below the
/// immediate truncation, C_j having a simple pole).
#[test]
fn linear_staged_entry_takes_coefficients_rational_in_epsilon() {
    use crate::p_integral::factorized::{
        ValidatedRecord, evaluate_validated_closure_linear, lower_factorized_closure_staged_linear,
    };
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let epsilon = Atom::var(settings_symbol(&settings.epsilon_symbol));
    let records = [
        fixture("q-L3-ir-hard-q_L3_06-id5"),
        fixture("q-L3-ir-hard2-q_L3_03-id5"),
        record(ZERO_LOOP_FIXTURES[0].1),
        record(ZERO_LOOP_FIXTURES[4].1),
    ];
    for value in records {
        let name = value.label.clone();
        let prefactor = value.prefactor.total();
        let dimension = Atom::var(value.dimension);
        // C_j in the caller's notation: the dimension symbol D, read 4 − 2ε
        let rational = |j: i64| {
            Atom::num(j + 1) / (&epsilon * &dimension) + Atom::num(j + 2) / (&dimension - Atom::num(1))
        };
        let constant = |j: i64| Atom::num(j + 3);
        let run = |c: &dyn Fn(i64) -> Atom, inputs: InputValidity| {
            // the soft pole bound the caller states: a simple pole for the rational C_j
            let pole = u32::from(c(0).contains_symbol(settings_symbol(&settings.epsilon_symbol)));
            let mut structures = Vec::<Atom>::new();
            lower_factorized_closure_staged_linear(
                &VAKINT,
                &settings,
                std::slice::from_ref(&value),
                std::slice::from_ref(&prefactor),
                &LowerOptions {
                    remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
                    inputs,
                    ..LowerOptions::default()
                },
                Some(pole),
                &mut |_, t, _| {
                    let j = structures.iter().position(|s| s == t).unwrap_or_else(|| {
                        structures.push(t.clone());
                        structures.len() - 1
                    });
                    Ok(c(j as i64))
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error}"))
            .0
        };
        let truncated = || InputValidity::PerInput(vec![InputCertificate::ExactThrough(-3)]);
        let product = || {
            InputValidity::PerInput(vec![InputCertificate::Product(vec![
                FactorValidity::truncated(-3, -3),
            ])])
        };
        for (what, inputs) in [("ExactThrough", truncated as fn() -> InputValidity), ("Product", product)] {
            assert_eq!(
                run(&rational, inputs()).exact_through_bound().unwrap(),
                run(&constant, inputs()).exact_through_bound().unwrap() - 1,
                "{name}: {what}"
            );
        }
        // exact inputs: staged = immediate linear (D read 4 − 2ε on both sides)
        let validated = ValidatedRecord::new(value.clone()).unwrap();
        let mut structures = Vec::<Atom>::new();
        let expected = evaluate_validated_closure_linear(
            &VAKINT,
            &settings,
            &validated,
            &prefactor,
            &mut |t, _| {
                let j = structures.iter().position(|s| s == t).unwrap_or_else(|| {
                    structures.push(t.clone());
                    structures.len() - 1
                });
                Ok(rational(j as i64))
            },
        )
        .unwrap()
        .value
        .replace(dimension.clone())
        .with(Atom::num(4) - Atom::num(2) * &epsilon)
        .expand();
        let capture = run(&rational, InputValidity::AllExact);
        let (reduced, _) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
        let bound = capture.exact_through_bound().unwrap().min(64);
        let (series, _) = finalize(&VAKINT, &settings, &reduced, &FinalizeOptions::new(bound)).unwrap();
        let FactorizedKind::Closure(spec) = &value.kind else {
            panic!("not a closure record");
        };
        let order = immediate_truncation(&settings, &value).unwrap_or_else(|| {
            closure_settings(&settings, &value, spec).unwrap().2 - value.loops() as i64 - 1
        }) - 1;
        // the immediate value keeps 1/(4 − 2ε): Laurent-expanded here
        let expected = expected
            .series(
                settings_symbol(&settings.epsilon_symbol),
                Atom::Zero.as_view(),
                symbolica::domains::rational::Rational::from(order),
            )
            .unwrap()
            .to_atom()
            .expand();
        assert_eq_exact(
            &name,
            &truncate(&settings, &expected, order),
            &series.truncated(order).to_atom(),
        );
    }
}

/// The ROOT's external invariant (capture lane, Q and B L2/L3: C_j carries
/// `dot(Q(0),Q(0))`, the root graph's external leg 0, which is no edge of the
/// hard part's record): with the root's externals LISTED by the caller
/// (`lower_factorized_closure_staged_linear_with_root_externals`) it is
/// admitted and staged = immediate linear exactly; without the list it is
/// refused ("no listed external of the root"); a listed edge that is a line
/// of the record, and an edge neither in the record nor listed, stay refused
/// with their reasons.
#[test]
fn linear_staged_entry_admits_listed_root_external_invariants() {
    use crate::p_integral::factorized::{
        ValidatedRecord, evaluate_validated_closure_linear, lower_factorized_closure_staged_linear,
        lower_factorized_closure_staged_linear_with_root_externals,
    };
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let epsilon = Atom::var(settings_symbol(&settings.epsilon_symbol));
    for value in [fixture("Q-L2-ir-hard-Q_L2_17-id3"), record(ZERO_LOOP_FIXTURES[1].1)] {
        let name = value.label.clone();
        assert!(value.edge(0).is_none(), "{name}: edge 0 must be foreign to the record");
        let prefactor = value.prefactor.total();
        let a = external_edges(&value)[0];
        let root = caller_dot(&value, 0, 0);
        let mixed = caller_dot(&value, 0, a);
        let c = |j: i64| {
            Atom::num(j + 2) + Atom::num(j + 1) * &root / &epsilon + Atom::num(3) * &mixed / &root
        };
        let index = |structures: &mut Vec<Atom>, t: &Atom| {
            structures.iter().position(|s| s == t).unwrap_or_else(|| {
                structures.push(t.clone());
                structures.len() - 1
            }) as i64
        };
        let staged = |list: &[usize], c: &dyn Fn(i64) -> Atom| {
            let mut structures = Vec::new();
            lower_factorized_closure_staged_linear_with_root_externals(
                &VAKINT,
                &settings,
                std::slice::from_ref(&value),
                std::slice::from_ref(&prefactor),
                &exact(),
                list,
                None,
                &mut |_, t, _| Ok(c(index(&mut structures, t))),
            )
        };
        let capture = staged(&[0, 99], &c).unwrap_or_else(|error| panic!("{name}: {error}")).0;
        let mut values = capture.header().tensors().values().cloned().collect::<Vec<_>>();
        values.sort();
        let mut wanted = vec![root.clone(), mixed.clone()];
        wanted.sort();
        assert_eq!(values, wanted, "{name}: table");
        let mut structures = Vec::new();
        let expected = evaluate_validated_closure_linear(
            &VAKINT,
            &settings,
            &ValidatedRecord::new(value.clone()).unwrap(),
            &prefactor,
            &mut |t, _| Ok(c(index(&mut structures, t))),
        )
        .unwrap()
        .value
        .expand();
        let (reduced, _) = reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap();
        let bound = capture.exact_through_bound().unwrap().min(64);
        let (series, _) = finalize(&VAKINT, &settings, &reduced, &FinalizeOptions::new(bound)).unwrap();
        let FactorizedKind::Closure(spec) = &value.kind else {
            panic!("not a closure record");
        };
        let order = immediate_truncation(&settings, &value).unwrap_or_else(|| {
            closure_settings(&settings, &value, spec).unwrap().2 - value.loops() as i64 - 1
        }) - 1;
        assert_eq_exact(
            &name,
            &truncate(&settings, &expected, order),
            &series.truncated(order).to_atom(),
        );
        // refusals
        let refusal = |result: Result<(LoweredCapture, LowerStats), StageError>| {
            result.map(|_| ()).unwrap_err().to_string()
        };
        let mut structures = Vec::new();
        let unlisted = refusal(lower_factorized_closure_staged_linear(
            &VAKINT,
            &settings,
            std::slice::from_ref(&value),
            std::slice::from_ref(&prefactor),
            &exact(),
            None,
            &mut |_, t, _| Ok(c(index(&mut structures, t))),
        ));
        assert!(unlisted.contains("no listed external of the root"), "{name}: {unlisted}");
        let other = caller_dot(&value, 7, 7);
        let neither = refusal(staged(&[0], &|j| Atom::num(j + 1) + &other));
        assert!(neither.contains("no listed external of the root"), "{name}: {neither}");
        if let Some(line) = value.edges.iter().find(|e| !e.is_external()) {
            let listed_line = refusal(staged(&[0, line.id], &c));
            assert!(
                listed_line.contains("is listed as an external of the root but is a line of the record"),
                "{name}: {listed_line}"
            );
        }
    }
}

/// F21 (lane-stages/cr): qqQ L3 idx 417 / 420 (`qqQ_skeleton_L3_92/95_zero_leg`,
/// one-graph route, main 462f8fd2a5), root record id 2: one loop-free
/// pattern whose input is exactly zero (the skeleton hole A(ε)·(q q − q² g)
/// contracted on the cut). With the sink's certificate (ct exact, the hole
/// truncated through ε^1) the staged entry refused it as a zero with an
/// unknown tail; the record is multiplicative, so the zero is exact: the
/// capture is empty and equals the immediate value (zero) exactly.
#[test]
fn an_exact_zero_pattern_of_a_multiplicative_record_is_captured() {
    let settings = site_settings(RustRedMasterMode::Symbolic);
    for text in [
        include_str!("fixtures/factorized/qqQ-L3-417-root-id2.record.txt"),
        include_str!("fixtures/factorized/qqQ-L3-420-root-id2.record.txt"),
    ] {
        let value = record(text);
        let name = value.label.clone();
        let options = LowerOptions {
            remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
            inputs: InputValidity::PerInput(vec![InputCertificate::Product(vec![
                FactorValidity::exact(-1),
                FactorValidity::truncated(-1, 1),
            ])]),
            ..LowerOptions::default()
        };
        let (capture, _, series) = staged(&settings, std::slice::from_ref(&value), &options)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        let expected = immediate(&settings, &value);
        let order = immediate_truncation(&settings, &value).unwrap_or(0);
        assert_eq_exact(
            &name,
            &truncate(&settings, &expected, order),
            &series.truncated(order).to_atom(),
        );
        assert!(capture.is_empty(), "{name}: the exact zero pattern is dropped");
    }
}

/// astra-impl-9 finding 3, the boundary half (the reviewer's replay of review
/// 8 finding 1): a zero input known only through ε^0 (its true tail ε times a
/// one-loop bubble) keeps its precision witness on the direct entry AND on
/// the boundary made from it (before: the boundary lost it, merged with an
/// exact capture claimed +1 and passed a stated-input finalisation at ε^−1,
/// off by 1/(512π⁴ε)). The same zero stated EXACT keeps no witness: the
/// exact capture alone, its value accepted.
#[test]
fn a_zero_prefix_keeps_its_witness_on_the_direct_and_boundary_entries() {
    LazyLock::force(&VAKINT);
    let parse = |s: &str| crate::utils::vakint_macros::vk_parse!(s).unwrap();
    let settings = VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(RustRedEvaluationOptions {
            master_mode: RustRedMasterMode::Symbolic,
        })]),
        n_cores: 1,
        number_of_terms_in_epsilon_expansion: 4,
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        ..Default::default()
    };
    let closure = crate::p_integral::MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse("1"),
        power: 2,
    };
    let topology = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))";
    let input = crate::p_integral::DirectClosureInput {
        topology: parse(topology),
        numerator: Atom::Zero,
        routing: vec![(parse("k(1)"), parse("k(1)")), (parse("p(1)"), parse("p(1)"))],
    };
    let boundary = crate::p_integral::RemainderBoundary::from_direct(&closure, &input);
    let certified = |certificate: InputCertificate| LowerOptions {
        inputs: InputValidity::PerInput(vec![certificate]),
        ..LowerOptions::default()
    };
    let lower_both = |certificate: InputCertificate| {
        let options = certified(certificate);
        let direct = lower(&VAKINT, &settings, StageInput::Direct(&[(closure.clone(), input.clone())]), &options)
            .unwrap()
            .0;
        let from_boundary = lower(&VAKINT, &settings, StageInput::Boundary(&boundary, Default::default()), &options)
            .unwrap()
            .0;
        (direct, from_boundary)
    };
    let exact_capture = lower(
        &VAKINT,
        &settings,
        StageInput::Closures(&[(closure.clone(), parse(topology))]),
        &exact(),
    )
    .unwrap()
    .0;
    let bucket = |capture: LoweredCapture, order: i64| {
        reduce_and_finalize_bucket(
            &VAKINT,
            &settings,
            [Ok(capture)],
            &ReduceOptions::default(),
            &FinalizeOptions::new(order).requiring_stated_inputs(),
        )
        .map(|out| out.series)
    };
    // a zero known through ε^0: both entries carry the same witness, the
    // merge keeps it, and a finalisation one order beyond it is refused
    let (direct, from_boundary) = lower_both(InputCertificate::ExactThrough(0));
    let witness = direct.exact_through_bound();
    assert_eq!(witness, Some(-2), "direct entry");
    assert_eq!(from_boundary.exact_through_bound(), witness, "boundary entry");
    for (what, mut capture) in [("direct", direct), ("boundary", from_boundary)] {
        capture.absorb(exact_capture.clone()).unwrap();
        assert_eq!(capture.exact_through_bound(), Some(-2), "{what} + exact");
        assert!(bucket(capture.clone(), -2).is_ok(), "{what} + exact at ε^-2");
        assert!(bucket(capture, -1).is_err(), "{what} + exact admitted at ε^-1");
    }
    // the same zero stated exact: no witness, the exact capture's value
    let (direct, from_boundary) = lower_both(InputCertificate::Exact);
    let alone = bucket(exact_capture.clone(), -1).unwrap().to_atom();
    for (what, mut capture) in [("direct", direct), ("boundary", from_boundary)] {
        capture.absorb(exact_capture.clone()).unwrap();
        assert_eq!(capture.exact_through_bound(), exact_capture.exact_through_bound(), "{what}: exact zero");
        assert_eq_exact(&format!("{what}: exact zero + exact"), &alone, &bucket(capture, -1).unwrap().to_atom());
    }
}

/// astra-impl-9 finding 3, the factorised half (the reviewer's retained-path
/// probe): the q L2 root record at depth 7 with a prefactor known zero only
/// through ε^0. Before: no row, no disposition, no bound (also without any
/// certificate); merged with the ordinary record the capture had the exact
/// control's fingerprint, claimed ε^4 and passed a stated-input finalisation
/// at ε^−1 off by gs_minus² gs_i² transverse/(2048π⁴ε). Now: the missing
/// certificate is refused before pruning; the zero prefix keeps a witness
/// (its vanished patterns are lowered as zero inputs), the merge keeps it and
/// the finalisation beyond it is refused. The same zero prefactor stated
/// EXACT is an exact zero: the merged capture equals the ordinary one.
#[test]
fn a_zero_prefix_record_keeps_its_witness_on_the_factorised_entry() {
    let text = include_str!("fixtures/factorized/q-L2-root2-q_L2_2-id1.record.txt");
    assert!(text.contains("depth\t2\n"), "the fixture's depth line");
    let value = record(&text.replace("depth\t2\n", "depth\t7\n"));
    let settings = VakintSettings {
        number_of_terms_in_epsilon_expansion: 7,
        ..site_settings(RustRedMasterMode::Symbolic)
    };
    let normal = value.prefactor.total();
    let options = |certificates: Vec<InputCertificate>| LowerOptions {
        inputs: InputValidity::PerInput(certificates),
        remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
        ..LowerOptions::default()
    };
    let low = |prefactor: Atom, certificates: Vec<InputCertificate>| {
        lower(
            &VAKINT,
            &settings,
            StageInput::FactorizedClosure {
                records: std::slice::from_ref(&value),
                prefactors: &[prefactor],
            },
            &options(certificates),
        )
    };
    // a missing certificate: refused before the zero record is pruned
    assert!(
        matches!(low(Atom::Zero, vec![]), Err(StageError::Invalid(_))),
        "a zero record without its certificate was accepted"
    );
    let ordinary = low(normal.clone(), vec![InputCertificate::Exact]).unwrap().0;
    let bucket = |capture: LoweredCapture, order: i64| {
        reduce_and_finalize_bucket(
            &VAKINT,
            &settings,
            [Ok(capture)],
            &ReduceOptions::default(),
            &FinalizeOptions::new(order).requiring_stated_inputs(),
        )
        .map(|out| out.series)
    };
    // zero through ε^0 only: a witness
    let (mut prefix, stats) = low(Atom::Zero, vec![InputCertificate::ExactThrough(0)]).unwrap();
    let witness = prefix.exact_through_bound();
    eprintln!("ZERO_PREFIX bound={witness:?} dispositions={:?}", stats.dispositions.len());
    let bound = witness.expect("the zero prefix has no bound");
    assert!(bound < -1, "the zero prefix claims exactness through ε^{bound}");
    prefix.absorb(ordinary.clone()).unwrap();
    assert_eq!(prefix.exact_through_bound(), Some(bound), "merged with the ordinary record");
    assert_ne!(prefix.fingerprint(), ordinary.fingerprint(), "the witness is lost in the merge");
    assert!(bucket(prefix.clone(), bound).is_ok(), "merged capture at its bound");
    assert!(bucket(prefix, bound + 1).is_err(), "merged capture admitted beyond its bound");
    // the same zero stated exact: an exact zero, nothing is added
    let (mut zero, _) = low(Atom::Zero, vec![InputCertificate::Exact]).unwrap();
    assert_eq!(zero.exact_through_bound(), None, "an exact zero has a bound");
    zero.absorb(ordinary.clone()).unwrap();
    assert_eq!(zero.fingerprint(), ordinary.fingerprint(), "an exact zero changed the capture");
}

/// Class P2 of the four-loop capture pre-flight (lane-buckets
/// preflight-g24: 40 dressed entries, 39 one-loop ir-hard records of the
/// linear entry and the root record of B 3777; lane-sink2 af856e99 still
/// saw B 3329, B 3777, qqQ 7105, 7121 after the F21 fix): a ONE-loop record
/// whose loop-free pattern is zero under a truncated certificate without
/// being structurally zero went to the ordinary Atom entry, which refused
/// it ("a zero input with a truncated validity certificate … the integral
/// its omitted tail multiplies is unknown here"). Now the record declares
/// its static bound `a − L` (a = 0 from the certificate, L = 1 loop) and
/// the zero pattern is dropped, in both the closure and the linear staged
/// entry; the merge with the ordinary record and a file round trip keep the
/// bound and a bucket one order beyond is refused. Here
/// the non-structural zero is the qqQ L3 417 root record with a zero
/// prefactor under the sink's certificate (ct exact(−1), hole
/// truncated(−1, 1): a = 0); the same zero stated exact adds nothing.
#[test]
fn a_truncated_zero_of_a_loop_free_pattern_keeps_its_witness() {
    use crate::p_integral::factorized::lower_factorized_closure_staged_linear;
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let value = record(include_str!("fixtures/factorized/qqQ-L3-417-root-id2.record.txt"));
    assert_eq!(value.loops(), 1, "a one-loop record");
    let sink_certificate = || {
        InputCertificate::Product(vec![FactorValidity::exact(-1), FactorValidity::truncated(-1, 1)])
    };
    let a = sink_certificate().exact_through().unwrap().unwrap();
    assert_eq!(a, 0);
    let options = |certificate: InputCertificate| LowerOptions {
        remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
        inputs: InputValidity::PerInput(vec![certificate]),
        ..LowerOptions::default()
    };
    let closure_entry = |prefactor: Atom, certificate: InputCertificate| {
        lower(
            &VAKINT,
            &settings,
            StageInput::FactorizedClosure {
                records: std::slice::from_ref(&value),
                prefactors: &[prefactor],
            },
            &options(certificate),
        )
    };
    let linear_entry = |prefactor: Atom, certificate: InputCertificate| {
        lower_factorized_closure_staged_linear(
            &VAKINT,
            &settings,
            std::slice::from_ref(&value),
            &[prefactor],
            &options(certificate),
            Some(0),
            &mut |_, _, _| Ok(Atom::num(1)),
        )
    };
    let bucket = |capture: LoweredCapture, order: i64| {
        reduce_and_finalize_bucket(
            &VAKINT,
            &settings,
            [Ok(capture)],
            &ReduceOptions::default(),
            &FinalizeOptions::new(order).requiring_stated_inputs(),
        )
        .map(|out| out.series)
    };
    let normal = value.prefactor.total();
    for (entry, low) in [
        ("closure", &closure_entry as &dyn Fn(Atom, InputCertificate) -> Result<(LoweredCapture, LowerStats), StageError>),
        ("linear", &linear_entry),
    ] {
        let (ordinary, _) = low(normal.clone(), InputCertificate::Exact)
            .unwrap_or_else(|error| panic!("{entry}: ordinary record: {error}"));
        let (mut zero, _) = low(Atom::Zero, sink_certificate())
            .unwrap_or_else(|error| panic!("{entry}: the truncated zero was refused: {error}"));
        assert_eq!(zero.exact_through_bound(), Some(a - 1), "{entry}: the declared bound a - L");
        // the fixture's own pattern is an exact zero (F21): the ordinary
        // capture adds no bound, so the merge must keep exactly the witness
        assert_eq!(ordinary.exact_through_bound(), None, "{entry}: the ordinary record of the fixture");
        zero.absorb(ordinary.clone()).unwrap();
        assert_eq!(zero.exact_through_bound(), Some(a - 1), "{entry}: merged with the ordinary record");
        let file = LoweredCapture::read(&VAKINT, &mut {
            let mut bytes = Vec::new();
            zero.write(&mut bytes).unwrap();
            bytes
        }
        .as_slice())
        .unwrap();
        assert_eq!(file.exact_through_bound(), Some(a - 1), "{entry}: after a file round trip");
        assert!(bucket(zero.clone(), a - 1).is_ok(), "{entry}: merged capture at its bound");
        assert!(bucket(zero, a).is_err(), "{entry}: merged capture admitted beyond its bound");
        // the same zero stated exact: an exact zero adds nothing
        let (mut exact_zero, _) = low(Atom::Zero, InputCertificate::Exact).unwrap();
        assert_eq!(exact_zero.exact_through_bound(), None, "{entry}: an exact zero has a bound");
        exact_zero.absorb(ordinary.clone()).unwrap();
        assert_eq!(exact_zero.fingerprint(), ordinary.fingerprint(), "{entry}: an exact zero changed the capture");
    }
}

/// R12-3 on the factorised entry (the ladder's path), property form: the
/// bound of a merged capture is the minimum of its records' bounds — each
/// record's bound is static (declared from its certificate and loop count) —
/// whatever the merge order, parenthesisation and file round trips, and
/// whichever patterns vanished (zero prefixes, zero loop-free patterns).
#[test]
fn factorised_bounds_are_a_function_of_the_multiset_on_random_merge_trees() {
    use crate::p_integral::factorized::lower_factorized_closure_staged_linear;
    let settings = site_settings(RustRedMasterMode::Symbolic);
    let q = record(include_str!("fixtures/factorized/q-L2-root2-q_L2_2-id1.record.txt"));
    let qqq = record(include_str!("fixtures/factorized/qqQ-L3-417-root-id2.record.txt"));
    let ir = fixture("Q-L2-ir-hard-Q_L2_17-id3");
    let options = |certificate: InputCertificate| LowerOptions {
        remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
        inputs: InputValidity::PerInput(vec![certificate]),
        ..LowerOptions::default()
    };
    let closure = |value: &FactorizedNumerator, prefactor: Atom, certificate: InputCertificate| {
        lower(
            &VAKINT,
            &settings,
            StageInput::FactorizedClosure {
                records: std::slice::from_ref(value),
                prefactors: &[prefactor],
            },
            &options(certificate),
        )
        .unwrap_or_else(|error| panic!("{}: {error}", value.label))
        .0
    };
    let linear = |value: &FactorizedNumerator, certificate: InputCertificate| {
        lower_factorized_closure_staged_linear(
            &VAKINT,
            &settings,
            std::slice::from_ref(value),
            &[value.prefactor.total()],
            &options(certificate),
            Some(0),
            &mut |_, _, _| Ok(Atom::num(1)),
        )
        .unwrap_or_else(|error| panic!("{}: {error}", value.label))
        .0
    };
    let sink = || InputCertificate::Product(vec![FactorValidity::exact(-1), FactorValidity::truncated(-1, 1)]);
    let pool: Vec<(&str, LoweredCapture)> = vec![
        ("q exact", closure(&q, q.prefactor.total(), InputCertificate::Exact)),
        ("q zero prefix through e^0", closure(&q, Atom::Zero, InputCertificate::ExactThrough(0))),
        ("q through e^1", closure(&q, q.prefactor.total(), InputCertificate::ExactThrough(1))),
        ("-q exact", closure(&q, -q.prefactor.total(), InputCertificate::Exact)),
        ("qqQ zero, sink certificate", closure(&qqq, Atom::Zero, sink())),
        ("qqQ exact", closure(&qqq, qqq.prefactor.total(), InputCertificate::Exact)),
        ("qqQ zero exact", closure(&qqq, Atom::Zero, InputCertificate::Exact)),
        ("ir-hard linear through e^2", linear(&ir, InputCertificate::ExactThrough(2))),
    ];
    let own = pool.iter().map(|(_, c)| c.exact_through_bound()).collect::<Vec<_>>();
    eprintln!("R12-3 factorised pool bounds: {:?}", pool.iter().map(|(n, _)| *n).zip(&own).collect::<Vec<_>>());
    assert_eq!(own[1], Some(-2), "the zero prefix of a two-loop record: 0 - 2");
    assert_eq!(own[4], Some(-1), "the P2 shape: 0 - 1");
    assert_eq!(own[6], None, "an exact zero");
    let bytes_of = |capture: &LoweredCapture| {
        let mut bytes = Vec::new();
        capture.write(&mut bytes).unwrap();
        bytes
    };
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = move |bound: usize| -> usize {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        (state.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 33) as usize % bound
    };
    fn tree(parts: &[LoweredCapture], next: &mut dyn FnMut(usize) -> usize, trips: &mut usize) -> LoweredCapture {
        let capture = if parts.len() == 1 {
            parts[0].clone()
        } else {
            let split = 1 + next(parts.len() - 1);
            let mut left = tree(&parts[..split], next, trips);
            left.absorb(tree(&parts[split..], next, trips)).unwrap();
            left
        };
        if next(2) == 0 {
            *trips += 1;
            let mut bytes = Vec::new();
            capture.write(&mut bytes).unwrap();
            LoweredCapture::read(&VAKINT, &mut bytes.as_slice()).expect("reads back")
        } else {
            capture
        }
    }
    let bucket = |captures: Vec<LoweredCapture>, order: i64| {
        reduce_and_finalize_bucket(
            &VAKINT,
            &settings,
            captures.into_iter().map(Ok),
            &ReduceOptions::default(),
            &FinalizeOptions::new(order).requiring_stated_inputs(),
        )
        .map(|output| output.series.digest())
        .map_err(|error| error.to_string())
    };
    let (mut trees, mut trips) = (0, 0);
    for _ in 0..10 {
        let members = (0..2 + next(4)).map(|_| next(pool.len())).collect::<Vec<_>>();
        let names = members.iter().map(|&m| pool[m].0).collect::<Vec<_>>();
        let expected = members.iter().filter_map(|&m| own[m]).min();
        let mut first: Option<(String, Vec<u8>)> = None;
        for _ in 0..3 {
            let mut order = members.clone();
            for i in (1..order.len()).rev() {
                order.swap(i, next(i + 1));
            }
            let parts = order.iter().map(|&m| pool[m].1.clone()).collect::<Vec<_>>();
            let merged = tree(&parts, &mut next, &mut trips);
            assert_eq!(merged.exact_through_bound(), expected, "{names:?} in the order {order:?}");
            let seen = (merged.fingerprint(), bytes_of(&merged));
            match &first {
                None => first = Some(seen),
                Some(first) => {
                    assert_eq!(seen.0, first.0, "{names:?} in the order {order:?}: fingerprint");
                    assert!(seen.1 == first.1, "{names:?} in the order {order:?}: written bytes");
                }
            }
            trees += 1;
        }
        if let Some(bound) = expected {
            let parts = members.iter().map(|&m| pool[m].1.clone()).collect::<Vec<_>>();
            assert!(bucket(parts.clone(), bound).is_ok(), "{names:?}: refused at its bound {bound}");
            assert!(bucket(parts, bound + 1).is_err(), "{names:?}: admitted beyond its bound {bound}");
        }
    }
    eprintln!("R12-3 factorised property: 10 multisets, {trees} merge trees, {trips} file round trips");
}

/// astra-impl-10 finding 1 (R13-1), the reviewer's probe as tests: the
/// one-loop IR hard record of q L3 06 at depth 7 in the staged LINEAR entry,
/// with the exact soft coefficient C = 1/ε. (1) An INSERTION coefficient
/// zero through ε^0: preparation prunes the record before the callback, so
/// the declared bound must come from the caller's soft pole bound (1):
/// a − 1 − L = −2, and the strict bucket at ε^−1 is refused (before: bound
/// −1 and 0 admitted, while the completion ε has the pole
/// −39 gs_i²/(7π²ε)); without a bound the record is refused. (2) The
/// PREFACTOR-zero control: the same bound −2, refused at ε^−1. (3) The
/// no-soft-pole control: a regular C (bound 0) leaves a − L = −1, and the
/// admitted zero equals the completion through ε^−1. A C_j deeper than the
/// stated bound is refused as a false declaration.
#[test]
fn a_truncated_zero_takes_the_callers_soft_pole_bound() {
    use crate::p_integral::factorized::lower_factorized_closure_staged_linear;
    let text = include_str!("fixtures/factorized/q-L3-ir-hard-q_L3_06-id5.record.txt");
    let value = record(&text.replace("depth\t2\n", "depth\t7\n"));
    assert_eq!(value.loops(), 1);
    let settings = VakintSettings {
        number_of_terms_in_epsilon_expansion: 7,
        ..site_settings(RustRedMasterMode::Symbolic)
    };
    let epsilon = Atom::var(settings_symbol(&settings.epsilon_symbol));
    let normal = value.prefactor.total();
    let low = |insertion: Option<Atom>,
               prefactor: Atom,
               certificate: InputCertificate,
               soft_pole: Option<u32>,
               c: Atom| {
        let mut value = value.clone();
        if let Some(insertion) = insertion {
            value.insertions[0].coefficient = insertion;
        }
        let options = LowerOptions {
            inputs: InputValidity::PerInput(vec![certificate]),
            remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
            ..LowerOptions::default()
        };
        lower_factorized_closure_staged_linear(
            &VAKINT,
            &settings,
            std::slice::from_ref(&value),
            &[prefactor],
            &options,
            soft_pole,
            &mut |_, _, _| Ok(c.clone()),
        )
        .map(|(capture, _)| capture)
    };
    let bucket = |capture: LoweredCapture, order: i64| {
        reduce_and_finalize_bucket(
            &VAKINT,
            &settings,
            [Ok(capture)],
            &ReduceOptions::default(),
            &FinalizeOptions::new(order).requiring_stated_inputs(),
        )
        .map(|out| out.series.truncated(order).to_atom())
    };
    let pole = Atom::num(1) / &epsilon;
    let through0 = InputCertificate::ExactThrough(0);
    // (1) the insertion zero
    let unbounded = low(Some(Atom::Zero), normal.clone(), through0.clone(), None, pole.clone());
    assert!(
        matches!(&unbounded, Err(StageError::Precondition(text)) if text.contains("soft pole bound")),
        "a truncated record without a soft pole bound: {unbounded:?}"
    );
    let prefix = low(Some(Atom::Zero), normal.clone(), through0.clone(), Some(1), pole.clone()).unwrap();
    assert_eq!(prefix.exact_through_bound(), Some(-2), "insertion zero: a - 1 - L");
    assert!(
        matches!(bucket(prefix.clone(), -1), Err(StageError::DepthBelowRequired { required: -1, exact_through: -2 })),
        "the insertion zero was admitted at ε^-1"
    );
    let completion = low(Some(epsilon.clone()), normal.clone(), InputCertificate::Exact, Some(1), pole.clone()).unwrap();
    let completed = bucket(completion, -1).unwrap();
    assert!(!completed.is_zero(), "the completion has a simple pole: {completed}");
    assert!(bucket(prefix, -2).is_ok(), "the insertion zero at its bound");
    // a C_j deeper than the stated bound: a false declaration
    let deeper = low(None, normal.clone(), through0.clone(), Some(0), pole.clone());
    assert!(matches!(&deeper, Err(StageError::Invalid(text)) if text.contains("above the caller's soft pole bound")), "{deeper:?}");
    // (2) the prefactor-zero control
    let prefactor_zero = low(None, Atom::Zero, through0.clone(), Some(1), pole.clone()).unwrap();
    assert_eq!(prefactor_zero.exact_through_bound(), Some(-2), "prefactor zero");
    assert!(bucket(prefactor_zero, -1).is_err(), "the prefactor zero was admitted at ε^-1");
    // (3) the no-soft-pole control: a regular C
    let regular = Atom::num(3);
    let prefix = low(Some(Atom::Zero), normal.clone(), through0, Some(0), regular.clone()).unwrap();
    assert_eq!(prefix.exact_through_bound(), Some(-1), "no soft pole: a - L");
    let completion = low(Some(epsilon), normal, InputCertificate::Exact, Some(0), regular).unwrap();
    assert_eq_exact(
        "no soft pole: the admitted zero equals the completion through ε^-1",
        &bucket(completion, -1).unwrap(),
        &bucket(prefix, -1).unwrap(),
    );
}

/// R14-0 (astra-impl-11, rule D audit P/rule-d): the R13-1 zero prefix must
/// be REFUSED through the FULL bucket round trip — capture, merge with its
/// completion in both orders, binary file, spectator partition, strict
/// finalisation at ε^−1 — also inside a root-sized sum with a depth-lowered
/// pair of ordinary members in the same terminal context (the event rule D
/// admits); and the reviewer's honest controls stay green: members with
/// bounds 0 and +1 (one colour cancelling) merge to 0 in every order and in
/// both colour parts after a round trip, and an additional −2 member lowers
/// the whole and both parts to −2.
#[test]
fn the_bucket_round_trip_refuses_the_soft_pole_zero_and_keeps_honest_bounds() {
    use crate::p_integral::factorized::lower_factorized_closure_staged_linear;
    let parse = |s: &str| crate::utils::vakint_macros::vk_parse!(s).unwrap();
    let round_trip = |capture: &LoweredCapture| {
        let mut bytes = Vec::new();
        capture.write(&mut bytes).unwrap();
        LoweredCapture::read(&VAKINT, &mut bytes.as_slice()).unwrap()
    };
    // (1) the R13-1 case through the bucket
    let text = include_str!("fixtures/factorized/q-L3-ir-hard-q_L3_06-id5.record.txt");
    let value = record(&text.replace("depth\t2\n", "depth\t7\n"));
    let settings = VakintSettings {
        number_of_terms_in_epsilon_expansion: 7,
        ..site_settings(RustRedMasterMode::Symbolic)
    };
    let epsilon = Atom::var(settings_symbol(&settings.epsilon_symbol));
    let options = |certificate: InputCertificate| LowerOptions {
        inputs: InputValidity::PerInput(vec![certificate]),
        remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
        ..LowerOptions::default()
    };
    let low = |insertion: Atom, certificate: InputCertificate| {
        let mut value = value.clone();
        value.insertions[0].coefficient = insertion;
        lower_factorized_closure_staged_linear(
            &VAKINT,
            &settings,
            std::slice::from_ref(&value),
            &[value.prefactor.total()],
            &options(certificate),
            Some(1),
            &mut |_, _, _| Ok(Atom::num(1) / &epsilon),
        )
        .unwrap()
        .0
    };
    let prefix = low(Atom::Zero, InputCertificate::ExactThrough(0));
    let truth = low(epsilon.clone(), InputCertificate::Exact);
    let strict = |capture: LoweredCapture| {
        reduce_and_finalize_bucket(
            &VAKINT,
            &settings,
            [Ok(capture)],
            &ReduceOptions::default(),
            &FinalizeOptions::new(-1).requiring_stated_inputs(),
        )
        .map(|out| out.series.truncated(-1).to_atom())
    };
    for swap in [false, true] {
        let (mut joined, other) = if swap {
            (truth.clone(), prefix.clone())
        } else {
            (prefix.clone(), truth.clone())
        };
        joined.absorb(other).unwrap();
        let part = round_trip(&joined).partition_spectators(&[]).unwrap().remove(0).capture;
        assert_eq!(part.exact_through_bound(), Some(-2), "order {swap}: the bound after file and partition");
        assert!(
            matches!(strict(part), Err(StageError::DepthBelowRequired { required: -1, exact_through: -2 })),
            "order {swap}: the zero prefix was admitted through the bucket"
        );
    }
    let ordinary = |numerator: &str, terms: i64| {
        let mut local = settings.clone();
        local.number_of_terms_in_epsilon_expansion = terms;
        let closure = crate::p_integral::MassiveClosure {
            momentum: parse("p(1)"),
            mass_squared: parse("M2"),
            power: 2,
        };
        let mut lower = options(InputCertificate::Exact);
        lower.inputs = InputValidity::AllExact;
        super::lower(&VAKINT, &local, StageInput::Closures(&[(closure, parse(numerator))]), &lower).unwrap().0
    };
    let mut pair = ordinary("topo(P1L(p(1),2,1))", 3);
    pair.absorb(ordinary("topo(P2L(p(1),2,1,1,1,1))", 5)).unwrap();
    let mut all = pair.clone();
    all.absorb(prefix.clone()).unwrap();
    let part = round_trip(&all).partition_spectators(&[]).unwrap().remove(0).capture;
    assert!(strict(part).is_err(), "rule D: the zero prefix in a depth-lowered root sum was admitted");
    // (2) the reviewer's honest controls (default settings, spectator z)
    let low_plain = |numerator: &str, terms: i64| {
        let settings = VakintSettings {
            evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            })]),
            n_cores: 1,
            number_of_terms_in_epsilon_expansion: terms,
            integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD,
            ..Default::default()
        };
        let closure = crate::p_integral::MassiveClosure {
            momentum: parse("p(1)"),
            mass_squared: parse("1"),
            power: 2,
        };
        super::lower(&VAKINT, &settings, StageInput::Closures(&[(closure, parse(numerator))]), &exact()).unwrap().0
    };
    let z = settings_symbol("z");
    let a = low_plain("z*topo(P1L(p(1),2,1))", 3);
    let b = low_plain("topo(P2L(p(1),2,1,1,1,1))", 5);
    let minus = low_plain("-z*topo(P1L(p(1),2,1))", 3);
    let shallow = low_plain("z*topo(P2L(p(1),2,1,1,1,1))", 2);
    assert_eq!(
        [a.exact_through_bound(), b.exact_through_bound(), minus.exact_through_bound(), shallow.exact_through_bound()],
        [Some(0), Some(1), Some(0), Some(-2)]
    );
    for order in [[0, 1, 2], [2, 0, 1], [1, 2, 0]] {
        let members = [a.clone(), b.clone(), minus.clone()];
        let mut merged = members[order[0]].clone();
        merged.absorb(members[order[1]].clone()).unwrap();
        merged.absorb(members[order[2]].clone()).unwrap();
        let merged = round_trip(&merged);
        for (short, expected) in [(false, Some(0)), (true, Some(-2))] {
            let mut capture = merged.clone();
            if short {
                capture.absorb(shallow.clone()).unwrap();
            }
            assert_eq!(capture.exact_through_bound(), expected, "{order:?} short={short}");
            let parts = capture.partition_spectators(&[z]).unwrap();
            assert_eq!(parts.len(), 2, "{order:?} short={short}: both colour parts");
            for part in &parts {
                assert_eq!(part.capture.exact_through_bound(), expected, "{order:?} short={short}: part {:?}", part.exponents);
            }
        }
    }
}
