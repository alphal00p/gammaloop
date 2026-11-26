//! External review 3 (astra-impl-3), findings 1, 3, 8 and 10 and the merge
//! performance note: the depth of a capture is a certificate (associative,
//! conservative, a function of the multiset of contributions), retained
//! masters with implicit poles are opaque, input validity is stated by the
//! caller, and the canonical order and fingerprints cover everything written.

#![allow(clippy::type_complexity)]

use std::sync::LazyLock;

use symbolica::atom::{Atom, AtomCore};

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
    let captures = (0..count).map(single).collect::<Vec<_>>();
    let clock = Instant::now();
    let (merged, report) = LoweredCapture::merge_all(captures).unwrap();
    let seconds = clock.elapsed().as_secs_f64();
    assert_eq!(merged.size().rows, count);
    assert_eq!(report.rows_out, count);
    eprintln!("MERGE_TIMING n={count} seconds={seconds:.3}");
}
