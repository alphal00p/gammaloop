//! Observable statistics of evaluations accepted above `f64` precision, accumulated from their
//! native events and through their reported `f64` evaluation.

use serde_json::json;
use spenso::algebra::complex::Complex;

use crate::integrands::evaluation::{
    EvaluationMetaData, EvaluationResult, GenericEvaluationResult, PreciseEvaluationResult,
};
use crate::momentum::{Energy, FourMomentum, ThreeMomentum};
use crate::observables::{
    CutInfo, EventProcessingRuntime, GenericEvent, GenericEventGroup, GenericEventGroupList,
    HistogramBinSnapshot, ObservableAccumulationError, ObservableError, ObservableSnapshotBundle,
};
use crate::settings::RuntimeSettings;
use crate::utils::{ArbPrec, F, FloatLike, f128};

const TOP_PDG: isize = 6;

/// Sharp top-quark hemispheres about the electron beam, `B = [-1, 0)` and `F = [0, 1]`, next to
/// the integral `F + B` filled from the same events and the backward events passing a cut.
fn settings() -> RuntimeSettings {
    RuntimeSettings {
        quantities: serde_json::from_value(json!({
        "cos_theta": {"type": "particle", "pdgs": [TOP_PDG], "quantity": "CosTheta",
            "beam_pdg": 11},
        "integral": {"type": "integral"}
    }))
    .unwrap(),
        selectors: serde_json::from_value(json!({
        "is_backward": {"quantity": "cos_theta", "selector": "value_range", "max": 0.0,
            "active": false}
    }))
    .unwrap(),
        observables: serde_json::from_value(json!({
        "hemispheres": {"quantity": "cos_theta", "x_min": -1.0, "x_max": 1.0, "n_bins": 2,
            "include_upper_edge": true},
        "integral": {"quantity": "integral", "domain": {"type": "single_bin"}},
        "imaginary": {"quantity": "integral", "phase": "imag", "domain": {"type": "single_bin"}},
        "backward": {"quantity": "integral", "selections": ["is_backward"],
            "domain": {"type": "single_bin"}}
    }))
    .unwrap(),
        ..RuntimeSettings::default()
    }
}

fn runtime() -> EventProcessingRuntime {
    EventProcessingRuntime::from_settings(&settings()).unwrap()
}

fn snapshot(observables: &EventProcessingRuntime) -> ObservableSnapshotBundle {
    observables.snapshot_bundle().unwrap()
}

#[derive(Clone, Copy, Debug)]
enum Hemisphere {
    Forward,
    Backward,
}

/// One accepted top quark. The electron moves along `+z`, so a forward top has `pz > 0`.
/// All kinematic inputs are exact binary64 values.
fn event<T: FloatLike>(hemisphere: Hemisphere, weight: Complex<F<T>>) -> GenericEvent<T> {
    let momentum = |energy, px, pz| FourMomentum {
        temporal: Energy {
            value: F::<T>::from_f64(energy),
        },
        spatial: ThreeMomentum {
            px: F::<T>::from_f64(px),
            py: F::<T>::from_f64(0.0),
            pz: F::<T>::from_f64(pz),
        },
    };
    let pz = match hemisphere {
        Hemisphere::Forward => 0.75,
        Hemisphere::Backward => -0.75,
    };
    GenericEvent {
        kinematic_configuration: (
            [momentum(1.0, 0.0, -1.0), momentum(1.0, 0.0, 1.0)]
                .into_iter()
                .collect(),
            [momentum(2.0, 0.25, pz)].into_iter().collect(),
        ),
        cut_info: CutInfo {
            particle_pdgs: (
                [-11, 11].into_iter().collect(),
                [TOP_PDG].into_iter().collect(),
            ),
            ..CutInfo::default()
        },
        weight,
        ..GenericEvent::default()
    }
}

/// Two event groups whose hemisphere nets `F = 1` and `B = -3` survive only in weights with more
/// than `f64` precision: each weight is `±big` plus a net of order one.
fn cancelling_groups<T: FloatLike>(big: f64) -> GenericEventGroupList<T> {
    let big = F::<T>::from_f64(big);
    let shifted = |net: f64| Complex::new(&big + &F::<T>::from_f64(net), big.zero());
    let negated = || Complex::new(-big.clone(), big.zero());
    GenericEventGroupList(vec![
        GenericEventGroup(vec![
            event(Hemisphere::Forward, shifted(1.0)),
            event(Hemisphere::Backward, shifted(-3.0)),
        ]),
        GenericEventGroup(vec![
            event(Hemisphere::Backward, negated()),
            event(Hemisphere::Forward, negated()),
        ]),
    ])
}

/// An accepted native evaluation carrying `event_groups`, before its `f64` report.
fn evaluation<T: FloatLike>(event_groups: GenericEventGroupList<T>) -> GenericEvaluationResult<T> {
    GenericEvaluationResult {
        reference_moments: None,
        integrand_result: Complex::new_re(F::<T>::from_f64(1.0)),
        absolute_integrand_result: None,
        parameterization_jacobian: None,
        integrator_weight: F::<T>::from_f64(1.0),
        event_groups,
        evaluation_metadata: EvaluationMetaData::new_empty(),
    }
}

type Wrap<T> = fn(GenericEvaluationResult<T>) -> PreciseEvaluationResult;

/// The ordinary `f64` result of an integrand with observables that accepted `event_groups`.
fn report<T: FloatLike>(
    event_groups: GenericEventGroupList<T>,
    precision: Wrap<T>,
) -> EvaluationResult {
    precision(evaluation(event_groups))
        .try_into_f64_for_observables()
        .unwrap()
}

fn assert_bin(bin: &HistogramBinSnapshot, sum: f64, sum_squared: f64, entries: f64) {
    assert_eq!(
        (bin.sum_weights, bin.sum_weights_squared, bin.entry_count),
        (sum, sum_squared, entries),
        "bin {:?}",
        bin.bin_id
    );
}

fn assert_cancelling_groups_keep_their_nets<T: FloatLike>(big: f64, precision: Wrap<T>) {
    let mut native = runtime();
    let mut reported = runtime();
    let mut rounded = runtime();
    for coefficient in [1.0, -0.5, 0.0] {
        let groups = cancelling_groups::<T>(big);
        native
            .accumulate_sample(&groups, &F::<T>::from_f64(coefficient))
            .unwrap();
        let report = report(groups, precision);
        report
            .accumulate_observables(&mut reported, &F(coefficient))
            .unwrap();
        rounded
            .accumulate_sample(&report.event_groups, &F(coefficient))
            .unwrap();
    }
    let reported_snapshot = snapshot(&reported);
    assert_eq!(reported_snapshot, snapshot(&native));

    // Samples (F, B) = (1, -3) and (-1/2, 3/2), and a zero-weight miss.
    let hemispheres = &reported_snapshot.histograms["hemispheres"];
    assert_eq!(hemispheres.sample_count, 3);
    let [backward, forward] = [&hemispheres.bins[0], &hemispheres.bins[1]];
    assert_bin(backward, -1.5, 9.0 + 2.25, 4.0);
    assert_bin(forward, 0.5, 1.0 + 0.25, 4.0);
    assert_eq!(forward.sum_weights + backward.sum_weights, -1.0);
    assert_eq!(forward.sum_weights - backward.sum_weights, 2.0);
    assert_bin(
        &reported_snapshot.histograms["integral"].bins[0],
        -1.0,
        4.0 + 1.0,
        8.0,
    );
    assert_bin(
        &reported_snapshot.histograms["backward"].bins[0],
        -1.5,
        11.25,
        4.0,
    );
    assert_bin(
        &reported_snapshot.histograms["imaginary"].bins[0],
        0.0,
        0.0,
        8.0,
    );

    // The reported f64 events cannot represent these nets, however they are summed.
    let rounded_snapshot = snapshot(&rounded);
    let rounded = &rounded_snapshot.histograms["hemispheres"];
    assert_eq!(
        [rounded.bins[0].sum_weights, rounded.bins[1].sum_weights],
        [0.0, 0.0]
    );
}

#[test]
fn quad_evaluations_keep_hemisphere_nets_beyond_f64_precision() {
    assert_cancelling_groups_keep_their_nets::<f128>(
        2.0_f64.powi(70),
        PreciseEvaluationResult::Quad,
    );
}

#[test]
fn arb_evaluations_keep_hemisphere_nets_beyond_f64_precision() {
    assert_cancelling_groups_keep_their_nets::<ArbPrec>(
        2.0_f64.powi(400),
        PreciseEvaluationResult::Arb,
    );
}

#[test]
fn double_evaluations_accumulate_their_reported_events() {
    // The compensated f64 sum of these fills differs from their recursive sum.
    let groups = GenericEventGroupList(vec![GenericEventGroup(
        [
            61240.047233308156,
            -30608.709132364937,
            -30608.709132364937,
            -22.6,
            0.1,
        ]
        .map(|weight| event(Hemisphere::Forward, Complex::new_re(F(weight))))
        .into_iter()
        .collect(),
    )]);
    let mut expected = runtime();
    expected.accumulate_sample(&groups, &F(0.3)).unwrap();
    let mut report = report(groups, PreciseEvaluationResult::Double);
    assert!(report.native_event_groups.is_none());
    let mut actual = runtime();
    report.accumulate_observables(&mut actual, &F(0.3)).unwrap();
    assert_eq!(snapshot(&actual), snapshot(&expected));

    // These events are the accepted ones, so a caller may still reweight them.
    report.event_groups[0][0].weight.re = F(1.0);
    report.accumulate_observables(&mut actual, &F(1.0)).unwrap();
}

#[test]
fn native_events_stay_out_of_serialized_results() {
    let groups = || cancelling_groups::<ArbPrec>(2.0_f64.powi(400));
    let retained = report(groups(), PreciseEvaluationResult::Arb);
    let plain = PreciseEvaluationResult::Arb(evaluation(groups()))
        .try_into_f64()
        .unwrap();
    assert!(retained.native_event_groups.is_some());
    assert!(plain.native_event_groups.is_none());
    assert_eq!(
        serde_json::to_value(&retained).unwrap(),
        serde_json::to_value(&plain).unwrap()
    );

    let mut direct = runtime();
    retained
        .accumulate_observables(&mut direct, &F(1.0))
        .unwrap();
    let mut cleared = retained.clone();
    let (retained, plain) = (retained.into_sample(true), plain.into_sample(true));
    assert_eq!(
        serde_json::to_value(&retained).unwrap(),
        serde_json::to_value(&plain).unwrap()
    );
    let mut sample = runtime();
    retained
        .accumulate_observables(&mut sample, &F(1.0))
        .unwrap();
    assert_eq!(snapshot(&sample), snapshot(&direct));

    // Dropping the payload drops the native events with it.
    cleared.clear_events();
    assert!(cleared.native_event_groups.is_none());
    let mut empty = runtime();
    cleared.accumulate_observables(&mut empty, &F(1.0)).unwrap();
    assert_eq!(snapshot(&empty).histograms["integral"].sample_count, 1);
}

#[test]
fn modified_reports_of_native_events_are_rejected_without_counting_a_sample() {
    let original = report(
        cancelling_groups::<f128>(2.0_f64.powi(70)),
        PreciseEvaluationResult::Quad,
    );
    let modifications: [fn(&mut EvaluationResult); 6] = [
        |report| report.event_groups.clear(),
        |report| report.event_groups[0].truncate(1),
        |report| report.event_groups[0][1].weight.im = F(1.0),
        |report| report.event_groups[0].swap(0, 1),
        |report| {
            report.event_groups[1][0].kinematic_configuration.1[0]
                .spatial
                .pz = F(0.75)
        },
        |report| report.event_groups[0][0].cut_info.graph_id = 1,
    ];
    let mut observables = runtime();
    for modify in modifications {
        let mut modified = original.clone();
        modify(&mut modified);
        assert!(matches!(
            modified.accumulate_observables(&mut observables, &F(1.0)),
            Err(ObservableAccumulationError::Processing {
                source: ObservableError::InvalidContribution(_)
            })
        ));
        // Invalid coefficients fail before the reported events are compared.
        for coefficient in [f64::INFINITY, f64::NAN] {
            assert!(matches!(
                modified.accumulate_observables(&mut observables, &F(coefficient)),
                Err(ObservableAccumulationError::NonFiniteCoefficient)
            ));
        }
        assert!(matches!(
            modified
                .into_sample(false)
                .prepare_observable_sample(&mut observables, &F(1.0)),
            Err(ObservableAccumulationError::Processing {
                source: ObservableError::InvalidContribution(_)
            })
        ));
    }
    assert!(matches!(
        original.accumulate_observables(&mut observables, &F(f64::INFINITY)),
        Err(ObservableAccumulationError::NonFiniteCoefficient)
    ));
    assert_eq!(snapshot(&observables), snapshot(&runtime()));
}

#[test]
fn native_fills_above_f64_range_cancel_and_uncancelled_overflow_is_rejected() {
    // Cancelling ±1e310 (finite in Arb) + 2e10 recovers the exact finite net 2e10, while a
    // native NaN is skipped and counted in nan_value_count.
    let cancelling = GenericEventGroupList(vec![GenericEventGroup(
        [f64::NAN, 1.0e300, -1.0e300, 2.0]
            .map(|weight| {
                event(
                    Hemisphere::Forward,
                    Complex::new_re(F::<ArbPrec>::from_f64(weight)),
                )
            })
            .into_iter()
            .collect(),
    )]);
    let mut observables = runtime();
    report(cancelling, PreciseEvaluationResult::Arb)
        .accumulate_observables(&mut observables, &F(1.0e10))
        .unwrap();
    let integral = &snapshot(&observables).histograms["integral"];
    assert_eq!(integral.statistics.nan_value_count, 1);
    assert_bin(&integral.bins[0], 2.0e10, 4.0e20, 3.0);

    // An uncancelled native sum exceeding f64::MAX fails closed at the binary64 transport boundary.
    let uncancelled = GenericEventGroupList(vec![GenericEventGroup(vec![event(
        Hemisphere::Forward,
        Complex::new_re(F::<ArbPrec>::from_f64(1.0e300)),
    )])]);
    let mut observables = runtime();
    assert!(matches!(
        report(uncancelled, PreciseEvaluationResult::Arb)
            .accumulate_observables(&mut observables, &F(1.0e10)),
        Err(ObservableAccumulationError::Processing { .. })
    ));
}

#[test]
fn non_dyadic_outer_coefficient_uses_exact_binary64_promotion() {
    // In IEEE-754 binary64, `0.1_f64 * 3.0_f64` equals 0.3000000000000000444... (not decimal 0.3).
    // Scaling a huge cancelling pair + 1 by this coefficient must use its exact binary64 value.
    let coefficient = 0.1_f64 * 3.0_f64;
    let big = 2.0_f64.powi(100);
    let groups = GenericEventGroupList(vec![GenericEventGroup(vec![
        event(
            Hemisphere::Forward,
            Complex::new_re(F::<ArbPrec>::from_f64(big)),
        ),
        event(
            Hemisphere::Forward,
            Complex::new_re(F::<ArbPrec>::from_f64(1.0)),
        ),
        event(
            Hemisphere::Forward,
            Complex::new_re(F::<ArbPrec>::from_f64(-big)),
        ),
    ])]);
    let mut observables = runtime();
    report(groups, PreciseEvaluationResult::Arb)
        .accumulate_observables(&mut observables, &F(coefficient))
        .unwrap();
    let actual = snapshot(&observables).histograms["integral"].bins[0].sum_weights;
    assert_eq!(actual.to_bits(), coefficient.to_bits());
}

/// Legendre moments of a top at `cos θ = ±4/5`, whose weights and modifiers fill the native
/// precision. The nets `F = 1` and `B = -3` lie below the native spacing at `big`, so they need
/// both native fills and compensation, with the exact binary64 outer coefficient.
fn assert_moments_compensate_native_fills<T: FloatLike>(big: f64, precision: Wrap<T>) {
    let mut settings = settings();
    settings.quantities.insert(
        "legendre".into(),
        serde_json::from_value(json!({"type": "particle", "pdgs": [TOP_PDG],
            "computation": "moments", "quantity": "CosTheta", "beam_pdg": 11,
            "moments": {"basis": "legendre", "degree": 2}}))
        .unwrap(),
    );
    settings.observables.insert(
        "legendre".into(),
        serde_json::from_value(
            json!({"quantity": "legendre", "domain": {"type": "moments"},
            "covariance": {"type": "full"}}),
        )
        .unwrap(),
    );
    let mut observables = EventProcessingRuntime::from_settings(&settings).unwrap();

    let native = |value: f64| F(T::from_f64_exact_binary(value));
    let top = |hemisphere, weight: f64| {
        let mut event = event(hemisphere, Complex::new_re(native(weight)));
        let momentum = &mut event.kinematic_configuration.1[0].spatial;
        momentum.px = native(3.0);
        momentum.pz = match hemisphere {
            Hemisphere::Forward => native(4.0),
            Hemisphere::Backward => native(-4.0),
        };
        event
    };
    let groups = GenericEventGroupList(
        [[big, big], [1.0, -3.0], [-big, -big]]
            .map(|[forward, backward]| {
                GenericEventGroup(vec![
                    top(Hemisphere::Forward, forward),
                    top(Hemisphere::Backward, backward),
                ])
            })
            .into_iter()
            .collect(),
    );

    // Classification returns the modifiers that accumulation multiplies, at native precision.
    let coefficient = 0.1_f64 * 3.0_f64;
    let mut recursive = [native(0.0), native(0.0), native(0.0)];
    for event in groups.iter().flat_map(|group| group.iter()) {
        let event = event.to_observable_event().unwrap();
        let mut classifier = observables.event_classifier(&event);
        let hemisphere = classifier.classify_with_margin("hemispheres").unwrap();
        assert_eq!(hemisphere.entries.unwrap().len(), 1);
        assert!((hemisphere.margin.unwrap().into_ff64().0 - 0.8).abs() < 1e-15);
        let moments = classifier.classify_with_margin("legendre").unwrap();
        // Moment bins are categories, not ranges of cos θ.
        assert_eq!(moments.margin, None);
        assert!(moments.boundary_distances.is_empty());
        let entries = moments.entries.unwrap();
        assert_eq!(entries.len(), 3);
        for (sum, entry) in recursive.iter_mut().zip(entries) {
            *sum += native(coefficient) * &event.weight().re * &entry.weight_modifier.re;
        }
    }

    let expected = [-2.0, 3.2, -0.92].map(|moment| moment * coefficient);
    for (recursive, expected) in recursive[1..].iter().zip(&expected[1..]) {
        assert!((recursive.into_ff64().0 - expected).abs() > 0.1);
    }
    let sample = report(groups, precision)
        .into_sample(true)
        .prepare_observable_sample(&mut observables, &F(coefficient))
        .unwrap();
    observables.accumulate_contribution(&sample).unwrap();
    let snapshot = snapshot(&observables);
    let legendre = &snapshot.histograms["legendre"];
    for (bin, expected) in legendre.bins.iter().zip(expected) {
        assert_eq!(bin.entry_count, 6.0);
        assert!(
            (bin.sum_weights - expected).abs() < 1e-14,
            "moment {:?} is {} instead of {expected}",
            bin.bin_id,
            bin.sum_weights
        );
    }
    // The outer coefficient is its stored binary64 value, not the decimal 0.3.
    assert_eq!(legendre.bins[0].sum_weights, -2.0 * coefficient);
    let hemispheres = &snapshot.histograms["hemispheres"];
    assert_eq!(hemispheres.bins[0].sum_weights, -3.0 * coefficient);
    assert_eq!(hemispheres.bins[1].sum_weights, coefficient);
}

#[test]
fn quad_moments_compensate_fills_beyond_native_precision() {
    assert_moments_compensate_native_fills::<f128>(
        2.0_f64.powi(120),
        PreciseEvaluationResult::Quad,
    );
}

#[test]
fn arb_moments_compensate_fills_beyond_native_precision() {
    assert_moments_compensate_native_fills::<ArbPrec>(
        2.0_f64.powi(1010),
        PreciseEvaluationResult::Arb,
    );
}
