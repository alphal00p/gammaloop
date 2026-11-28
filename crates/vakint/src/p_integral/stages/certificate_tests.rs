//! External review 3 (astra-impl-3), findings 1, 3, 8 and 10 and the merge
//! performance note: the depth of a capture is a certificate (associative,
//! conservative, a function of the multiset of contributions), retained
//! masters with implicit poles are opaque, input validity is stated by the
//! caller, and the canonical order and fingerprints cover everything written.

#![allow(clippy::type_complexity)]

use std::sync::LazyLock;

use symbolica::atom::Atom;

use super::tests::{assert_eq_exact, parse};
use super::*;
use crate::{EvaluationOrder, RustRedEvaluationOptions};

static VAKINT: LazyLock<Vakint> = LazyLock::new(|| Vakint::new().unwrap());

/// The massless one-loop bubble of the review's finding 8 control.
const BUBBLE: &str = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))";

fn settings(
    terms: i64,
    normalization: LoopNormalizationFactor,
    mode: RustRedMasterMode,
) -> VakintSettings {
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

fn symbolic(terms: i64) -> VakintSettings {
    settings(
        terms,
        LoopNormalizationFactor::FMFTandMATAD,
        RustRedMasterMode::Symbolic,
    )
}

fn closure() -> MassiveClosure {
    MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse("1"),
        power: 2,
    }
}

fn lower_closures(
    settings: &VakintSettings,
    inputs: &[(MassiveClosure, Atom)],
    options: &LowerOptions,
) -> Result<LoweredCapture, StageError> {
    Ok(lower(&VAKINT, settings, StageInput::Closures(inputs), options)?.0)
}

fn bytes_of(capture: &LoweredCapture) -> Vec<u8> {
    let mut bytes = Vec::new();
    capture.write(&mut bytes).unwrap();
    bytes
}

fn reduced_bytes(capture: &ReducedCapture) -> Vec<u8> {
    let mut bytes = Vec::new();
    capture.write(&mut bytes).unwrap();
    bytes
}

/// What finding 1's closure compares for one merge: the bound, the
/// fingerprint, the written bytes, the series at the bound, and the bucket
/// decision at `threshold` (`Ok(exact_through)` or the refusal's text).
#[derive(Debug, PartialEq)]
struct MergeView {
    bound: Option<i64>,
    fingerprint: String,
    bytes: Vec<u8>,
    series: String,
    decision: Result<i64, String>,
}

fn view(settings: &VakintSettings, capture: &LoweredCapture, threshold: i64) -> MergeView {
    let (reduced, _) = reduce(&VAKINT, settings, capture, &ReduceOptions::default()).unwrap();
    let bound = capture.exact_through_bound();
    let series = finalize(
        &VAKINT,
        settings,
        &reduced,
        &FinalizeOptions::new(bound.unwrap_or(i64::MIN)),
    )
    .unwrap()
    .0;
    let decision = reduce_and_finalize_bucket(
        &VAKINT,
        settings,
        [Ok(capture.clone())],
        &ReduceOptions::default(),
        &FinalizeOptions::new(threshold),
    )
    .map(|output| output.series.exact_through)
    .map_err(|error| error.to_string());
    MergeView {
        bound,
        fingerprint: capture.fingerprint(),
        bytes: bytes_of(capture),
        series: series.digest(),
        decision,
    }
}

fn merged(left: &LoweredCapture, right: &LoweredCapture) -> LoweredCapture {
    let mut sum = left.clone();
    sum.absorb(right.clone()).unwrap();
    sum
}

/// Finding 1 (review: `real-ABC` / `real-BCA`, `codec/depths.rs`): the same
/// one-loop row map at two depths, `A = +x` at two ε terms, `B = −x` and
/// `C = +x` at four. Every permutation, both merge trees, an intermediate
/// file round trip and the bucket stream give the same bound, fingerprint,
/// bytes, series and decision at the threshold 0 between the two depths
/// (bounds −1 and +1): the bound is the minimum over the contributions,
/// −1, whichever rows cancel on the way.
#[test]
fn depth_is_a_function_of_the_multiset_of_contributions() {
    let shallow = symbolic(2);
    let deep = symbolic(4);
    let x = parse("topo(P1L(p(1),2,2))");
    let options = LowerOptions::default();
    let a = lower_closures(&shallow, &[(closure(), x.clone())], &options).unwrap();
    let b = lower_closures(&deep, &[(closure(), -x.clone())], &options).unwrap();
    let c = lower_closures(&deep, &[(closure(), x.clone())], &options).unwrap();
    assert_eq!(a.exact_through_bound(), Some(-1));
    assert_eq!(c.exact_through_bound(), Some(1));
    let captures = [("A", &a), ("B", &b), ("C", &c)];
    let threshold = 0;
    let mut views = Vec::new();
    let orders = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
    for order in orders {
        let [x, y, z] = order.map(|index| captures[index]);
        let name = format!("{}{}{}", x.0, y.0, z.0);
        // ((x + y) + z), (x + (y + z)), and (x + y) through a file, + z.
        let left = merged(&merged(x.1, y.1), z.1);
        let right = merged(x.1, &merged(y.1, z.1));
        let file = LoweredCapture::read(&VAKINT, &mut bytes_of(&merged(x.1, y.1)).as_slice())
            .expect("the intermediate file reads back");
        let through_file = merged(&file, z.1);
        let stream = reduce_and_finalize_bucket(
            &VAKINT,
            &deep,
            [x.1, y.1, z.1].map(|capture| Ok(capture.clone())),
            &ReduceOptions::default(),
            &FinalizeOptions::new(threshold),
        )
        .map(|output| output.series.exact_through)
        .map_err(|error| error.to_string());
        for (tree, capture) in [
            ("left", &left),
            ("right", &right),
            ("file", &through_file),
        ] {
            let view = view(&deep, capture, threshold);
            assert_eq!(view.decision, stream, "{name} {tree}: bucket stream");
            views.push((format!("{name} {tree}"), view));
        }
    }
    let (first_name, first) = &views[0];
    for (name, view) in &views[1..] {
        assert_eq!(view.bound, first.bound, "{name} versus {first_name}: bound");
        assert_eq!(
            view.fingerprint, first.fingerprint,
            "{name} versus {first_name}: fingerprint"
        );
        assert!(
            view.bytes == first.bytes,
            "{name} versus {first_name}: written bytes"
        );
        assert_eq!(view.series, first.series, "{name} versus {first_name}: series");
        assert_eq!(
            view.decision, first.decision,
            "{name} versus {first_name}: decision at {threshold}"
        );
    }
    // The minimum over the contributions, and a refusal at the threshold.
    assert_eq!(first.bound, Some(-1));
    assert!(
        matches!(&first.decision, Err(text) if text.contains("-1")),
        "{:?}",
        first.decision
    );
    eprintln!(
        "finding 1: {} merges, bound {:?}, decision at {threshold}: {:?}",
        views.len(),
        first.bound,
        first.decision
    );
}

/// Finding 3 (review `masters/chain.rs`): in vakint's G scheme
/// `ε·PG(0,0) = 1`. A coefficient with an ε-dependent tag (`PG`, `PGamma`,
/// `PMaster`, `PResidual`) is not a Laurent coefficient: the series keeps
/// such a value whole, and truncation keeps its finite part.
#[test]
fn implicit_poles_are_not_truncated() {
    let symbolic = symbolic(4);
    let header = StageHeader::of(&VAKINT, &symbolic).unwrap();
    let epsilon = settings_symbol("ε");
    for text in [
        "ε*PG(0,0)",
        "ε*PGamma(-1)^2*PMaster(no)",
        "ε^2*PResidual(KITE,1,1,1,3,1)",
        "ε*PG(0,0)+3*ε^2",
    ] {
        let value = parse(text);
        let series = SeriesCapture::from_atom(header.clone(), &value, epsilon, 0).unwrap();
        assert!(!series.is_laurent(), "{text}: {:?}", series.coefficients);
        assert_eq_exact(text, &value, &series.truncated(0).to_atom());
        assert_eq_exact(text, &value, &series.truncated(-1).to_atom());
        let back = SeriesCapture::read_text(&series.write_text()).unwrap();
        assert!(!back.is_laurent(), "{text}: text round trip");
        assert_eq_exact(text, &value, &back.truncated(0).to_atom());
        let mut sum = SeriesCapture::from_atom(header.clone(), &parse("1/ε+2"), epsilon, 0).unwrap();
        assert!(sum.is_laurent());
        sum.add(&series).unwrap();
        assert!(!sum.is_laurent(), "{text}: addition");
        assert_eq_exact(
            text,
            &(parse("1/ε+2") + &value),
            &sum.truncated(0).to_atom(),
        );
    }
    // The full staged Retain chain of the review: the finite value 1.
    let retain = settings(
        4,
        LoopNormalizationFactor::FMFTandMATAD,
        RustRedMasterMode::Retain,
    );
    let base = MassiveClosure::evaluate_batch(&VAKINT, &retain, &[(closure(), Atom::num(1))])
        .unwrap()
        .pop()
        .unwrap();
    let input = parse("ε*PG(0,0)") / &base;
    let capture =
        lower_closures(&retain, &[(closure(), input)], &LowerOptions::default()).unwrap();
    let (reduced, _) = reduce(&VAKINT, &retain, &capture, &ReduceOptions::default()).unwrap();
    let (series, _) = finalize(&VAKINT, &retain, &reduced, &FinalizeOptions::new(0)).unwrap();
    assert!(!series.is_laurent(), "{:?}", series.coefficients);
    assert_eq_exact("chain", &parse("ε*PG(0,0)"), &series.to_atom());
    assert_eq_exact("chain truncated", &parse("ε*PG(0,0)"), &series.truncated(0).to_atom());
}

/// Finding 8 (review: `depth/tailout-const`, `depth/tailout-linear`): an
/// input whose coefficient is a series in ε, lowered for a capture job
/// (`capture_only`) without any statement of its validity, is refused before
/// any work: `1` and `1 + ε` would otherwise give the same certificate.
#[test]
fn unstated_series_coefficients_are_refused_for_capture_jobs() {
    let settings = settings(
        2,
        LoopNormalizationFactor::MSbar,
        RustRedMasterMode::Symbolic,
    );
    let options = LowerOptions {
        remnant: RemnantPolicy::capture_only(),
        ..LowerOptions::default()
    };
    let constant = lower_closures(&settings, &[(closure(), parse(BUBBLE))], &options);
    assert!(constant.is_ok(), "{constant:?}");
    let linear = lower_closures(
        &settings,
        &[(closure(), parse(BUBBLE) * parse("1+ε"))],
        &options,
    );
    assert!(
        matches!(&linear, Err(StageError::Precondition(text)) if text.contains("validity")),
        "{linear:?}"
    );
}

/// Finding 10 (review `codec/depths.rs`, `merge/out-*`, `codec/variable.rs`):
/// reduced entries with equal terms digests and different audit fields are
/// written in the same order for every merge order; the producer versions of
/// merged captures do not depend on the merge order; the reduced fingerprint
/// distinguishes headers with different value semantics (normalisation);
/// `SeriesCapture::from_atom` refuses a variable that is not the header's ε.
#[test]
fn canonical_order_and_fingerprints_cover_what_is_written() {
    let shallow = symbolic(4);
    let deep = symbolic(6);
    let options = LowerOptions::default();
    let one = lower_closures(&deep, &[(closure(), parse("topo(P1L(p(1),3,1))"))], &options).unwrap();
    let k = lower_closures(&shallow, &[(closure(), parse("topo(P1L(p(1),2,2))"))], &options)
        .unwrap();
    let nk = lower_closures(&shallow, &[(closure(), parse("-topo(P1L(p(1),2,2))"))], &options)
        .unwrap();
    let mut two = one.clone();
    two.absorb(k).unwrap();
    two.absorb(nk).unwrap();
    let reduce_one =
        |capture: &LoweredCapture| reduce(&VAKINT, &deep, capture, &ReduceOptions::default()).unwrap().0;
    let x = reduce_one(&one);
    let y = reduce_one(&two);
    let mut f = x.clone();
    f.absorb(y.clone()).unwrap();
    let mut g = y.clone();
    g.absorb(x.clone()).unwrap();
    assert_eq!(f.fingerprint(), g.fingerprint());
    assert!(
        reduced_bytes(&f) == reduced_bytes(&g),
        "reduced merges in opposite orders write different bytes"
    );
    assert_eq!(f.entries(), g.entries());
    // Producer versions: order-independent.
    let mut old = one.clone();
    old.header.vakint = "0.0.1".to_owned();
    let mut new = one.clone();
    new.header.vakint = "0.0.2".to_owned();
    let left = merged(&old, &new);
    let right = merged(&new, &old);
    assert!(
        bytes_of(&left) == bytes_of(&right),
        "producer versions follow the merge order"
    );
    // The reduced fingerprint carries the normalisation of its header.
    let msbar = settings(4, LoopNormalizationFactor::MSbar, RustRedMasterMode::Symbolic);
    let fmft = symbolic(4);
    let input = [(closure(), parse("topo(P1L(p(1),1,1))"))];
    let fingerprint = |settings: &VakintSettings| {
        let capture = lower_closures(settings, &input, &options).unwrap();
        reduce(&VAKINT, settings, &capture, &ReduceOptions::default())
            .unwrap()
            .0
            .fingerprint()
    };
    assert_ne!(
        fingerprint(&msbar),
        fingerprint(&fmft),
        "equal reduced fingerprints under MS-bar and FMFTandMATAD"
    );
    // from_atom checks its variable.
    let header = StageHeader::of(&VAKINT, &fmft).unwrap();
    let foreign = settings_symbol("stage_test::x");
    let result = SeriesCapture::from_atom(header, &parse("1/stage_test::x"), foreign, 0);
    assert!(
        matches!(&result, Err(StageError::Invalid(text)) if text.contains("variable")),
        "{result:?}"
    );
}

/// The merge performance note of the review's production gates: zero
/// removal on merge must touch only the keys just added. Merges
/// `VAKINT_STAGE_MERGE_N` (default 100000) single-key captures of one basis
/// and prints the time; `--ignored`, a measurement.
#[test]
#[ignore = "measurement: run with --ignored --nocapture"]
fn time_merge_of_single_key_captures() {
    let count = std::env::var("VAKINT_STAGE_MERGE_N")
        .ok()
        .and_then(|text| text.parse::<usize>().ok())
        .unwrap_or(100_000);
    let settings = symbolic(4);
    let template = lower_closures(
        &settings,
        &[(closure(), parse("topo(P1L(p(1),3,1))"))],
        &LowerOptions::default(),
    )
    .unwrap();
    let (context, group) = template.groups.iter().next().unwrap();
    let (channel, inputs) = group.folded.iter().next().unwrap();
    let (basis, keys) = inputs.by_basis.iter().next().unwrap();
    let ((presentation, powers), _) = keys.iter().next().unwrap();
    let single = |index: usize| {
        let mut powers = powers.clone();
        powers[0] = index as i64 + 1;
        let folded = BTreeMap::from([(
            channel.clone(),
            FoldedInputs {
                by_basis: BTreeMap::from([(
                    basis.clone(),
                    BTreeMap::from([((*presentation, powers), Rational::one())]),
                )]),
                integrals: BTreeSet::new(),
            },
        )]);
        LoweredCapture {
            header: template.header.clone(),
            groups: BTreeMap::from([(
                context.clone(),
                LoweredGroup {
                    folded,
                    ..group.clone()
                },
            )]),
            remnant: Remnant::default(),
        }
    };
    // VmRSS and VmHWM of the process, in kB.
    let memory = || {
        let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
        let field = |name: &str| {
            status
                .lines()
                .find_map(|line| line.strip_prefix(name))
                .and_then(|rest| rest.split_whitespace().next())
                .and_then(|value| value.parse::<u64>().ok())
                .unwrap_or(0)
        };
        (field("VmRSS:"), field("VmHWM:"))
    };
    let start = memory();
    let captures = (0..count).map(single).collect::<Vec<_>>();
    let built = memory();
    let clock = Instant::now();
    let (merged, report) = LoweredCapture::merge_all(captures).unwrap();
    let seconds = clock.elapsed().as_secs_f64();
    let after = memory();
    assert_eq!(merged.size().rows, count);
    assert_eq!(report.rows_out, count);
    eprintln!(
        "MERGE_TIMING n={count} seconds={seconds:.3} rss_kB start={} built={} after={} hwm_kB start={} built={} after={}",
        start.0, built.0, after.0, start.1, built.1, after.1
    );
}

fn with_inputs(inputs: InputValidity) -> LowerOptions {
    LowerOptions {
        inputs,
        ..LowerOptions::default()
    }
}

/// The bucket decision at `required` for one capture.
fn decision(settings: &VakintSettings, capture: &LoweredCapture, options: FinalizeOptions) -> Result<i64, String> {
    reduce_and_finalize_bucket(
        &VAKINT,
        settings,
        [Ok(capture.clone())],
        &ReduceOptions::default(),
        &options,
    )
    .map(|output| output.series.exact_through)
    .map_err(|error| error.to_string())
}

/// Finding 8, the closure list: the stated validity of each input (whole
/// coefficient or product of factors, an all-zero known part included)
/// enters the bound with the product rule `a − P`, per contribution, through
/// merges, cancellations, partitions and file round trips; the header
/// records whether the inputs were stated and a bucket can refuse captures
/// without a statement.
#[test]
fn input_certificates_bound_the_depth() {
    let settings = settings(2, LoopNormalizationFactor::MSbar, RustRedMasterMode::Symbolic);
    let bubble = parse(BUBBLE);
    let one = [(closure(), bubble.clone())];
    // The integral's own bound: 2 terms, one loop, closing line: −1.
    let exact = lower_closures(&settings, &one, &with_inputs(InputValidity::AllExact)).unwrap();
    assert_eq!(exact.exact_through_bound(), Some(-1));
    assert_eq!(exact.header().input_validity(), "exact");
    // "1" as the known part of 1 + O(ε): exact through ε^0, pole ε^−2.
    let truncated = |order: i64| {
        lower_closures(
            &settings,
            &one,
            &with_inputs(InputValidity::PerInput(vec![InputCertificate::ExactThrough(
                order,
            )])),
        )
        .unwrap()
    };
    let shallow = truncated(0);
    assert_eq!(shallow.exact_through_bound(), Some(-2));
    assert_eq!(shallow.header().input_validity(), "certified");
    assert_eq!(truncated(1).exact_through_bound(), Some(-1));
    assert_eq!(truncated(5).exact_through_bound(), Some(-1));
    assert!(
        matches!(decision(&settings, &shallow, FinalizeOptions::new(-1)), Err(text) if text.contains("-2")),
    );
    assert_eq!(decision(&settings, &exact, FinalizeOptions::new(-1)), Ok(-1));
    // The product rule: a truncated hole coefficient (valuation 0, exact
    // through ε^0) times an exact nested pole polynomial (leading ε^−1):
    // exact through ε^−1, bound −1 − 2 = −3.
    let product = |factors: Vec<FactorValidity>| {
        lower_closures(
            &settings,
            &one,
            &with_inputs(InputValidity::PerInput(vec![InputCertificate::Product(factors)])),
        )
        .map(|capture| capture.exact_through_bound())
    };
    assert_eq!(
        product(vec![FactorValidity::truncated(0, 0), FactorValidity::exact(-1)]).unwrap(),
        Some(-3)
    );
    // Two truncated holes: min(a1 + v2, a2 + v1).
    assert_eq!(
        product(vec![FactorValidity::truncated(-1, 1), FactorValidity::truncated(0, 0)]).unwrap(),
        Some(-1 - 2)
    );
    // A known part that is all zero (valuation exact_through + 1) times ε^−2.
    assert_eq!(
        product(vec![FactorValidity::truncated(1, 0), FactorValidity::exact(-2)]).unwrap(),
        Some(-2 - 2)
    );
    // Only exact factors: exact.
    assert_eq!(product(vec![FactorValidity::exact(-2)]).unwrap(), Some(-1));
    // A valuation above exact_through + 1 is no certificate; a list of the
    // wrong length neither.
    assert!(matches!(
        product(vec![FactorValidity::truncated(3, 0)]),
        Err(StageError::Invalid(_))
    ));
    assert!(matches!(
        lower_closures(&settings, &one, &with_inputs(InputValidity::PerInput(vec![]))),
        Err(StageError::Invalid(_))
    ));
    // Per contribution, through merges, cancellation and file round trips.
    let negative = lower_closures(
        &settings,
        &[(closure(), -bubble.clone())],
        &with_inputs(InputValidity::AllExact),
    )
    .unwrap();
    let cancelled = merged(&shallow, &negative);
    assert!(cancelled.rows().next().is_none());
    assert_eq!(cancelled.exact_through_bound(), Some(-2));
    assert_eq!(merged(&negative, &shallow).fingerprint(), cancelled.fingerprint());
    let back = LoweredCapture::read(&VAKINT, &mut bytes_of(&cancelled).as_slice()).unwrap();
    assert_eq!(back.exact_through_bound(), Some(-2));
    assert_eq!(back.fingerprint(), cancelled.fingerprint());
    let text = LoweredCapture::read_text(&VAKINT, &cancelled.write_text()).unwrap();
    assert_eq!(text.exact_through_bound(), Some(-2));
    let three = merged(&merged(&shallow, &negative), &exact);
    assert_eq!(three.exact_through_bound(), Some(-2));
    assert_eq!(merged(&exact, &merged(&negative, &shallow)).fingerprint(), three.fingerprint());
    let (reduced, _) = reduce(&VAKINT, &settings, &three, &ReduceOptions::default()).unwrap();
    let reduced = ReducedCapture::read(&VAKINT, &mut reduced_bytes(&reduced).as_slice()).unwrap();
    assert_eq!(reduced.exact_through_bound(), Some(-2));
    assert!(matches!(
        finalize(&VAKINT, &settings, &reduced, &FinalizeOptions::new(-1)),
        Err(StageError::DepthBelowRequired { required: -1, exact_through: -2 })
    ));
    // Partition parts keep the record.
    for part in three.clone().partition_spectators(&[settings_symbol("stage_test::nf")]).unwrap() {
        assert_eq!(part.capture.exact_through_bound(), Some(-2));
    }
    // A remnant (a loop-free input, pole ε^−1): min(terms − 2, a − 1).
    let local = [(closure(), parse("dot(p(1),p(1))"))];
    let local_exact = lower_closures(&settings, &local, &with_inputs(InputValidity::AllExact)).unwrap();
    let local_bound = local_exact.remnant().exact_through.unwrap();
    let local_cut = lower_closures(
        &settings,
        &local,
        &with_inputs(InputValidity::PerInput(vec![InputCertificate::ExactThrough(-2)])),
    )
    .unwrap();
    assert_eq!(local_cut.remnant().exact_through, Some(local_bound.min(-3)));
    // The header records the statement; merges keep the weakest; a bucket
    // may require stated inputs.
    let unstated = lower_closures(&settings, &one, &LowerOptions::default()).unwrap();
    assert_eq!(unstated.header().input_validity(), "unstated");
    assert_eq!(merged(&exact, &shallow).header().input_validity(), "certified");
    assert_eq!(merged(&shallow, &unstated).header().input_validity(), "unstated");
    assert_eq!(
        LoweredCapture::read(&VAKINT, &mut bytes_of(&unstated).as_slice())
            .unwrap()
            .header()
            .input_validity(),
        "unstated"
    );
    let strict = FinalizeOptions::new(-1).requiring_stated_inputs();
    assert!(matches!(
        decision(&settings, &unstated, strict.clone()),
        Err(text) if text.contains("unstated")
    ));
    assert_eq!(decision(&settings, &exact, strict.clone()), Ok(-1));
    let (reduced, _) = reduce(&VAKINT, &settings, &unstated, &ReduceOptions::default()).unwrap();
    assert!(matches!(
        finalize(&VAKINT, &settings, &reduced, &strict),
        Err(StageError::Precondition(_))
    ));
    // Capture jobs: a series coefficient needs a statement (both entries).
    let capture_only = |inputs: InputValidity| LowerOptions {
        remnant: RemnantPolicy::capture_only(),
        inputs,
        ..LowerOptions::default()
    };
    let linear = [(closure(), bubble.clone() * parse("1+ε"))];
    assert!(matches!(
        lower_closures(&settings, &linear, &capture_only(InputValidity::Unstated)),
        Err(StageError::Precondition(_))
    ));
    assert!(lower_closures(&settings, &linear, &capture_only(InputValidity::AllExact)).is_ok());
    let tagged = [(closure(), bubble.clone() * parse("ε*PG(0,0)"))];
    assert!(matches!(
        lower_closures(&settings, &tagged, &capture_only(InputValidity::Unstated)),
        Err(StageError::Precondition(_))
    ));
    let direct = [(
        closure(),
        DirectClosureInput {
            topology: parse(BUBBLE),
            routing: vec![
                (parse("k(1)"), parse("k(1)")),
                (parse("p(1)"), parse("p(1)")),
            ],
            numerator: parse("1+ε"),
        },
    )];
    assert!(matches!(
        lower(&VAKINT, &settings, StageInput::Direct(&direct), &capture_only(InputValidity::Unstated)),
        Err(StageError::Precondition(_))
    ));
    let certified = lower(
        &VAKINT,
        &settings,
        StageInput::Direct(&direct),
        &capture_only(InputValidity::PerInput(vec![InputCertificate::ExactThrough(0)])),
    )
    .unwrap()
    .0;
    assert_eq!(certified.exact_through_bound(), Some(-2));
    // Without a capture job the M1 behaviour stays (taken as exact, recorded).
    let inline = lower_closures(&settings, &linear, &LowerOptions::default()).unwrap();
    assert_eq!(inline.exact_through_bound(), Some(-1));
    assert_eq!(inline.header().input_validity(), "unstated");
}

/// astra-impl-9 finding 3 (R12-3), property form: the bound of a merged
/// capture is a function of the MULTISET of its contributions only — the
/// minimum of their own bounds — never of merge order, parenthesisation,
/// file round trips, or rows that cancel or were pruned. The pool mixes
/// exact contributions at two depths (whose rows cancel: `+x`, `−x`), a
/// truncated non-zero input, zero prefixes known only through an order
/// (direct entry, the reviewer's zero-prefix case: no row, only a witness),
/// and an exact zero (adds nothing). The general stage API (callers with
/// arbitrary truncated series per input); the ladder's factorised path:
/// `factorised_bounds_are_a_function_of_the_multiset_on_random_merge_trees`. For seeded random multisets, every
/// random merge tree (random permutation, random split, each node written
/// and read back with probability 1/2) and the bucket stream give the same
/// bound, fingerprint and bytes, the bound is the minimum of the
/// contributions' bounds, and a bucket is admitted at the bound and refused
/// one order beyond it.
#[test]
fn merged_bounds_are_a_function_of_the_multiset_on_random_merge_trees() {
    let shallow = symbolic(2);
    let deep = symbolic(4);
    let x = parse("topo(P1L(p(1),2,2))");
    let certified = |certificate: InputCertificate| LowerOptions {
        inputs: InputValidity::PerInput(vec![certificate]),
        remnant: RemnantPolicy::capture_only().allowing(RemnantReason::Local),
        ..LowerOptions::default()
    };
    let zero_direct = |certificate: InputCertificate| {
        let input = crate::p_integral::DirectClosureInput {
            topology: parse(BUBBLE),
            numerator: Atom::Zero,
            routing: vec![(parse("k(1)"), parse("k(1)")), (parse("p(1)"), parse("p(1)"))],
        };
        lower(&VAKINT, &deep, StageInput::Direct(&[(closure(), input)]), &certified(certificate))
            .unwrap()
            .0
    };
    let pool: Vec<(&str, LoweredCapture)> = vec![
        ("x@2", lower_closures(&shallow, &[(closure(), x.clone())], &certified(InputCertificate::Exact)).unwrap()),
        ("-x@4", lower_closures(&deep, &[(closure(), -x.clone())], &certified(InputCertificate::Exact)).unwrap()),
        ("x@4", lower_closures(&deep, &[(closure(), x.clone())], &certified(InputCertificate::Exact)).unwrap()),
        (
            "x@4 through e^1",
            lower_closures(&deep, &[(closure(), x.clone())], &certified(InputCertificate::ExactThrough(1))).unwrap(),
        ),
        ("zero prefix through e^0", zero_direct(InputCertificate::ExactThrough(0))),
        ("zero prefix through e^2", zero_direct(InputCertificate::ExactThrough(2))),
        ("exact zero", zero_direct(InputCertificate::Exact)),
    ];
    let own = pool.iter().map(|(_, c)| c.exact_through_bound()).collect::<Vec<_>>();
    eprintln!("R12-3 pool bounds: {:?}", pool.iter().map(|(n, _)| *n).zip(&own).collect::<Vec<_>>());
    assert_eq!(own[0], Some(-1), "x at two terms");
    assert_eq!(own[2], Some(1), "x at four terms");
    assert_eq!(own[4], Some(-2), "the zero prefix keeps its witness alone");
    assert_eq!(own[6], None, "an exact zero has no bound");
    // a small deterministic generator (xorshift64*)
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = move |bound: usize| -> usize {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        (state.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 33) as usize % bound
    };
    fn tree(
        parts: &[LoweredCapture],
        next: &mut dyn FnMut(usize) -> usize,
        round_trips: &mut usize,
    ) -> LoweredCapture {
        let capture = if parts.len() == 1 {
            parts[0].clone()
        } else {
            let split = 1 + next(parts.len() - 1);
            let mut left = tree(&parts[..split], next, round_trips);
            left.absorb(tree(&parts[split..], next, round_trips)).unwrap();
            left
        };
        if next(2) == 0 {
            *round_trips += 1;
            LoweredCapture::read(&VAKINT, &mut bytes_of(&capture).as_slice()).expect("reads back")
        } else {
            capture
        }
    }
    let bucket = |captures: Vec<LoweredCapture>, order: i64| {
        reduce_and_finalize_bucket(
            &VAKINT,
            &deep,
            captures.into_iter().map(Ok),
            &ReduceOptions::default(),
            &FinalizeOptions::new(order).requiring_stated_inputs(),
        )
        .map(|output| output.series.digest())
        .map_err(|error| error.to_string())
    };
    let (mut multisets, mut trees, mut round_trips) = (0, 0, 0);
    for _ in 0..12 {
        let size = 2 + next(4);
        let members = (0..size).map(|_| next(pool.len())).collect::<Vec<_>>();
        let names = members.iter().map(|&m| pool[m].0).collect::<Vec<_>>();
        let expected = members.iter().filter_map(|&m| own[m]).min();
        let mut first: Option<(Option<i64>, String, Vec<u8>)> = None;
        for _ in 0..3 {
            let mut order = members.clone();
            for i in (1..order.len()).rev() {
                order.swap(i, next(i + 1));
            }
            let parts = order.iter().map(|&m| pool[m].1.clone()).collect::<Vec<_>>();
            let merged = tree(&parts, &mut next, &mut round_trips);
            let seen = (merged.exact_through_bound(), merged.fingerprint(), bytes_of(&merged));
            assert_eq!(seen.0, expected, "{names:?} in the order {order:?}: the bound is not the minimum");
            match &first {
                None => first = Some(seen),
                Some(first) => {
                    assert_eq!(seen.1, first.1, "{names:?} in the order {order:?}: fingerprint");
                    assert!(seen.2 == first.2, "{names:?} in the order {order:?}: written bytes");
                }
            }
            trees += 1;
        }
        if let Some(bound) = expected {
            let parts = members.iter().map(|&m| pool[m].1.clone()).collect::<Vec<_>>();
            let mut whole = parts[0].clone();
            for part in &parts[1..] {
                whole.absorb(part.clone()).unwrap();
            }
            let at = bucket(vec![whole.clone()], bound);
            assert!(at.is_ok(), "{names:?}: refused at its bound {bound}: {at:?}");
            assert_eq!(bucket(parts.clone(), bound), at, "{names:?}: the bucket stream");
            assert!(bucket(vec![whole], bound + 1).is_err(), "{names:?}: admitted beyond its bound {bound}");
            assert!(bucket(parts, bound + 1).is_err(), "{names:?}: the stream admitted beyond {bound}");
        }
        multisets += 1;
    }
    eprintln!("R12-3 property: {multisets} multisets, {trees} merge trees, {round_trips} file round trips");
}

/// astra-impl-10 finding 7 (R13-7): the binary body spells an absent order
/// as `i64::MIN`, so a capture whose bound IS `i64::MIN` (a two-loop record
/// certified through `i64::MIN + 2`) would read back unbounded and then admit
/// any order after a merge. Such a capture is refused before it is written;
/// the order one above round-trips unchanged.
#[test]
fn the_reserved_order_is_refused_before_a_capture_is_written() {
    let settings = symbolic(4);
    let x = parse("topo(P1L(p(1),2,2))");
    let base = lower_closures(&settings, &[(closure(), x)], &LowerOptions::default()).unwrap();
    let mut reserved = base.clone();
    reserved.declare_exact_through(i64::MIN);
    assert_eq!(reserved.exact_through_bound(), Some(i64::MIN));
    let mut bytes = Vec::new();
    let refused = reserved.write(&mut bytes);
    assert!(
        matches!(&refused, Err(StageError::Invalid(text)) if text.contains("reserved")),
        "{refused:?}"
    );
    let mut lowest = base;
    lowest.declare_exact_through(i64::MIN + 1);
    let back = LoweredCapture::read(&VAKINT, &mut bytes_of(&lowest).as_slice()).unwrap();
    assert_eq!(back.exact_through_bound(), Some(i64::MIN + 1));
    assert_eq!(back.fingerprint(), lowest.fingerprint());
}

/// astra-impl-12 finding 10 (R15-10): the product certificate's arithmetic
/// neither wraps nor panics: the reviewer's factors (valuations 1, i64::MIN,
/// −1; the first truncated through 0) have the bound −2^63 − 1, which is not
/// an i64: refused as an overflow; an ordinary product keeps its value; a
/// bound of exactly i64::MIN is representable and returned.
#[test]
fn the_product_certificate_neither_wraps_nor_panics() {
    let product = |valuations: [i64; 3]| {
        InputCertificate::Product(vec![
            FactorValidity::truncated(valuations[0], 0),
            FactorValidity::exact(valuations[1]),
            FactorValidity::exact(valuations[2]),
        ])
        .exact_through()
    };
    assert_eq!(product([1, 10, -1]).unwrap(), Some(9));
    assert!(
        matches!(product([1, i64::MIN, -1]), Err(StageError::Invalid(text)) if text.contains("overflow")),
        "the unrepresentable bound wrapped"
    );
    assert_eq!(product([1, i64::MIN, 0]).unwrap(), Some(i64::MIN));
    // an intermediate sum beyond i64 whose final bound is representable
    assert_eq!(product([1, i64::MAX, i64::MIN]).unwrap(), Some(-1));
}

/// astra-impl-12 finding 2 (R15-2): RustRed's exact algebra grows native
/// coefficients beyond 128 bits; the reduced codec and every import of a
/// native coefficient are lossless. (a) The reviewer's four records scaled by
/// i128::MAX (the bubble's terminal acquires −2·i128::MAX): reduced, written,
/// read back, written again with the same bytes, finalised equal to
/// i128::MAX × the unit result. (b) A numerator dot(k,p)/(2^127 − 1): family
/// substitution doubles its denominator beyond 128 bits; reduced and
/// finalised it equals the unscaled numerator's capture scaled by
/// 1/(2^127 − 1).
#[test]
fn native_coefficients_beyond_128_bits_round_trip() {
    let retain = settings(4, LoopNormalizationFactor::FMFTandMATAD, RustRedMasterMode::Retain);
    let max = Rational::from(i128::MAX);
    for text in [
        "topo(P1L(p(1),1,1))",
        "topo(P1L(p(1),2,1))",
        "topo(P1L(p(1),3,1))",
        "topo(P2L(p(1),2,1,1,1,1))",
    ] {
        let unit = lower_closures(&retain, &[(closure(), parse(text))], &with_inputs(InputValidity::AllExact)).unwrap();
        let mut scaled = unit.clone();
        scaled.scale(&max).unwrap();
        let (reduced, _) = reduce(&VAKINT, &retain, &scaled, &ReduceOptions::default()).unwrap();
        let bytes = reduced_bytes(&reduced);
        let back = ReducedCapture::read(&VAKINT, &mut bytes.as_slice())
            .unwrap_or_else(|error| panic!("{text}: the reduced file of i128::MAX × the record: {error}"));
        assert!(reduced_bytes(&back) == bytes, "{text}: the reduced file is not reproduced");
        let finalised = |reduced: &ReducedCapture| {
            finalize(&VAKINT, &retain, reduced, &FinalizeOptions::new(0)).unwrap().0.to_atom()
        };
        let (unit_reduced, _) = reduce(&VAKINT, &retain, &unit, &ReduceOptions::default()).unwrap();
        assert_eq_exact(
            text,
            &(Atom::num(max.clone()) * finalised(&unit_reduced)).expand(),
            &finalised(&back).expand(),
        );
    }
    // (b) growth under family substitution
    let deep = symbolic(4);
    let input = |numerator: &str| crate::p_integral::DirectClosureInput {
        topology: parse(BUBBLE),
        numerator: parse(numerator),
        routing: vec![(parse("k(1)"), parse("k(1)")), (parse("p(1)"), parse("p(1)"))],
    };
    let direct = |numerator: &str| {
        lower(&VAKINT, &deep, StageInput::Direct(&[(closure(), input(numerator))]), &with_inputs(InputValidity::AllExact))
            .unwrap()
            .0
    };
    let small = Rational::from(i128::MAX).inv();
    let big = direct("dot(k(1),p(1))/170141183460469231731687303715884105727");
    let mut reference = direct("dot(k(1),p(1))");
    reference.scale(&small).unwrap();
    let value = |capture: &LoweredCapture| {
        let (reduced, _) = reduce(&VAKINT, &deep, capture, &ReduceOptions::default())
            .unwrap_or_else(|error| panic!("the 1/(2^127-1) numerator: {error}"));
        let back = ReducedCapture::read(&VAKINT, &mut reduced_bytes(&reduced).as_slice()).unwrap();
        finalize(&VAKINT, &deep, &back, &FinalizeOptions::new(0)).unwrap().0.to_atom()
    };
    assert_eq_exact("1/(2^127-1) numerator", &value(&reference).expand(), &value(&big).expand());
}

/// R15-2, the rest of the reviewer's close condition: MERGING and several
/// Horner rounds. Two lowered captures of one record scaled by i128::MAX and
/// by i128::MAX² (77 digits) are merged (coefficients (i128::MAX +
/// i128::MAX²) × the unit ones), written and read back as a LOWERED file
/// (the same bytes), reduced and read back as a reduced file; and the two
/// reduced captures merged, written and read back (the same bytes). Both
/// finalise to (i128::MAX + i128::MAX²) × the unit result.
#[test]
fn native_coefficients_beyond_128_bits_survive_merging_and_lowered_files() {
    let retain = settings(4, LoopNormalizationFactor::FMFTandMATAD, RustRedMasterMode::Retain);
    let max = Rational::from(i128::MAX);
    let square = &max * &max;
    let total = &max + &square;
    let finalised =
        |reduced: &ReducedCapture| finalize(&VAKINT, &retain, reduced, &FinalizeOptions::new(0)).unwrap().0.to_atom();
    let reduced_of = |capture: &LoweredCapture| reduce(&VAKINT, &retain, capture, &ReduceOptions::default()).unwrap().0;
    for text in ["topo(P1L(p(1),2,1))", "topo(P2L(p(1),2,1,1,1,1))"] {
        let unit = lower_closures(&retain, &[(closure(), parse(text))], &with_inputs(InputValidity::AllExact)).unwrap();
        let expected = (Atom::num(total.clone()) * finalised(&reduced_of(&unit))).expand();
        let (mut a, mut b) = (unit.clone(), unit.clone());
        a.scale(&max).unwrap();
        b.scale(&square).unwrap();
        // lowered merge -> lowered file -> reduced file
        let bytes = bytes_of(&merged(&a, &b));
        let back = LoweredCapture::read(&VAKINT, &mut bytes.as_slice())
            .unwrap_or_else(|error| panic!("{text}: the lowered file of the merged capture: {error}"));
        assert!(bytes_of(&back) == bytes, "{text}: the lowered file is not reproduced");
        let reduced = ReducedCapture::read(&VAKINT, &mut reduced_bytes(&reduced_of(&back)).as_slice())
            .unwrap_or_else(|error| panic!("{text}: the reduced file of the merged capture: {error}"));
        assert_eq_exact(text, &expected, &finalised(&reduced).expand());
        // reduced merge -> reduced file
        let mut sum = reduced_of(&a);
        sum.absorb(reduced_of(&b)).unwrap();
        let bytes = reduced_bytes(&sum);
        let back = ReducedCapture::read(&VAKINT, &mut bytes.as_slice())
            .unwrap_or_else(|error| panic!("{text}: the reduced file of the reduced merge: {error}"));
        assert!(reduced_bytes(&back) == bytes, "{text}: the merged reduced file is not reproduced");
        assert_eq_exact(text, &expected, &finalised(&back).expand());
    }
}

/// R15-2, stage c: the direct reader takes numerator literals beyond 128 bits
/// (it declined them while the bridge was limited to 128 bits). A numerator
/// dot(k,p) / 2^130 and one 41-digit integer × dot(k,p), lowered directly,
/// reduced through a reduced file and finalised, equal the plain
/// numerator's capture scaled by 1/2^130 and by that integer.
#[test]
fn the_direct_reader_takes_literals_beyond_128_bits() {
    let deep = symbolic(4);
    let input = |numerator: &str| crate::p_integral::DirectClosureInput {
        topology: parse(BUBBLE),
        numerator: parse(numerator),
        routing: vec![(parse("k(1)"), parse("k(1)")), (parse("p(1)"), parse("p(1)"))],
    };
    let direct = |numerator: &str| {
        lower(&VAKINT, &deep, StageInput::Direct(&[(closure(), input(numerator))]), &with_inputs(InputValidity::AllExact))
            .unwrap_or_else(|error| panic!("{numerator}: {error}"))
            .0
    };
    let value = |capture: &LoweredCapture| {
        let (reduced, _) = reduce(&VAKINT, &deep, capture, &ReduceOptions::default()).unwrap();
        let back = ReducedCapture::read(&VAKINT, &mut reduced_bytes(&reduced).as_slice()).unwrap();
        finalize(&VAKINT, &deep, &back, &FinalizeOptions::new(0)).unwrap().0.to_atom()
    };
    let plain = value(&direct("dot(k(1),p(1))"));
    let two_130 = "1361129467683753853853498429727072845824";
    let big = "12345678901234567890123456789012345678901";
    for (numerator, factor) in [
        (format!("dot(k(1),p(1))/{two_130}"), format!("1/{two_130}")),
        (format!("{big}*dot(k(1),p(1))"), big.to_owned()),
    ] {
        assert_eq_exact(&numerator, &(parse(&factor) * &plain).expand(), &value(&direct(&numerator)).expand());
    }
}
