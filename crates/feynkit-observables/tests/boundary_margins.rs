//! Normalized distances to the sharp boundaries of bins and selectors, which vanish linearly
//! where a classification switches and ignore thresholds that no attainable value crosses.

use feynkit_kinematics::FourMomentum;
use feynkit_observables::HistogramBinPosition::{InRange, Overflow};
use feynkit_observables::{
    BoundaryDistanceDescriptor, BoundaryQuantity, Event, EventMetadata, EventProcessingRuntime,
    EventProcessingSettings, FilterQuantity, HistogramBinPosition, ObservableScalar,
};
use numerica::domains::float::{DoubleFloat, Float, FloatLike, Real, RealLike};
use numerica::domains::rational::Rational;
use serde_json::{Value, json};
use spenso::algebra::complex::Complex;

const TOP: isize = 6;

fn compile(settings: Value) -> EventProcessingRuntime {
    let settings: EventProcessingSettings = serde_json::from_value(settings).unwrap();
    EventProcessingRuntime::from_settings(&settings).unwrap()
}

fn lift<Scalar: ObservableScalar>(reference: &Scalar, value: f64) -> Scalar {
    reference.from_rational(&Rational::try_from(value).unwrap())
}

/// One top quark with spatial momentum `(px, 0, pz)`. The electron moves along `+z`, unless
/// `flip_beams` exchanges the identities of the two incoming leptons.
fn top_event<Scalar: ObservableScalar>(px: Scalar, pz: Scalar, flip_beams: bool) -> Event<Scalar> {
    let one = px.one();
    let zero = px.zero();
    let beam = |pz: Scalar| FourMomentum::from_args(one.clone(), zero.clone(), zero.clone(), pz);
    let pdgs = if flip_beams {
        vec![11, -11]
    } else {
        vec![-11, 11]
    };
    Event::new(
        vec![beam(-one.clone()), beam(one.clone())],
        vec![FourMomentum::from_args(
            one.from_usize(1000),
            px,
            zero.clone(),
            pz,
        )],
        pdgs,
        vec![TOP],
        Complex::new(one, zero),
        EventMetadata::default(),
    )
    .unwrap()
}

/// A top quark at `cos θ` about the electron beam.
fn at_cos_theta(cos_theta: f64, flip_beams: bool) -> Event<f64> {
    top_event((1.0 - cos_theta * cos_theta).sqrt(), cos_theta, flip_beams)
}

/// A top quark with transverse momentum `pt` and no longitudinal momentum.
fn at_pt(pt: f64) -> Event<f64> {
    top_event(pt, 0.0, false)
}

fn cos_theta_settings(n_bins: usize) -> Value {
    json!({
        "quantities": {
            "cos": {"type": "particle", "pdgs": [TOP], "quantity": "CosTheta", "beam_pdg": 11},
            "pt": {"type": "particle", "pdgs": [TOP], "quantity": "PT"},
            "integral": {"type": "integral"}
        },
        "observables": {
            "cos": {"quantity": "cos", "x_min": -1.0, "x_max": 1.0, "n_bins": n_bins,
                "include_upper_edge": true},
            "pt": {"quantity": "pt", "x_min": 10.0, "x_max": 100.0, "n_bins": 9},
            "pt_from_zero": {"quantity": "pt", "x_min": 0.0, "x_max": 100.0, "n_bins": 10},
            "integral": {"quantity": "integral", "domain": {"type": "single_bin"}}
        }
    })
}

/// The single classified position and the margin of `event` in observable `name`.
fn classify<Scalar: ObservableScalar>(
    runtime: &EventProcessingRuntime,
    event: &Event<Scalar>,
    name: &str,
) -> (HistogramBinPosition, Option<Scalar>) {
    let mut classifier = runtime.event_classifier(event);
    let classified = classifier.classify_with_margin(name).unwrap();
    let entries = classified.entries.unwrap();
    assert_eq!(Some(entries.clone()), classifier.classify(name).unwrap());
    assert_eq!(entries.len(), 1);
    (entries[0].position, classified.margin)
}

fn assert_margin(actual: Option<f64>, expected: f64) {
    let actual = actual.expect("a sharp boundary applies");
    assert!(
        (actual - expected).abs() <= 1e-12,
        "margin {actual} differs from {expected}"
    );
}

#[test]
fn two_bin_cos_theta_margins_vanish_only_at_the_interior_edge() {
    let runtime = compile(cos_theta_settings(2));
    let backward = HistogramBinPosition::InRange(0);
    let forward = HistogramBinPosition::InRange(1);

    // The interior edge belongs to the forward bin.
    assert_eq!(
        classify(&runtime, &at_cos_theta(0.0, false), "cos"),
        (forward, Some(0.0))
    );
    // The closed domain [-1, 1] makes the outer edges unreachable, so the beam directions
    // are as far from a bin switch as possible.
    assert_eq!(
        classify(&runtime, &at_cos_theta(1.0, false), "cos"),
        (forward, Some(1.0))
    );
    assert_eq!(
        classify(&runtime, &at_cos_theta(-1.0, false), "cos"),
        (backward, Some(1.0))
    );
    for (cos_theta, position) in [(0.03, forward), (-0.03, backward)] {
        let (actual, margin) = classify(&runtime, &at_cos_theta(cos_theta, false), "cos");
        assert_eq!(actual, position);
        assert_margin(margin, 0.03);
    }

    // Exchanging the beams reflects cos θ, so every event off the interior edge changes
    // hemisphere and keeps its margin.
    for cos_theta in [-1.0, -0.6, -0.03, 0.03, 0.4, 1.0] {
        let (position, margin) = classify(&runtime, &at_cos_theta(cos_theta, false), "cos");
        let (flipped, flipped_margin) = classify(&runtime, &at_cos_theta(cos_theta, true), "cos");
        assert_ne!(position, flipped, "cos θ = {cos_theta}");
        assert_margin(flipped_margin, margin.unwrap());
    }
}

#[test]
fn multi_bin_margins_vanish_linearly_at_every_reachable_edge() {
    let runtime = compile(cos_theta_settings(4));
    // Bins of width 1/2 with sharp interior edges -1/2, 0 and 1/2.
    for (cos_theta, bin, margin) in [
        (-1.0, 0, 1.0),
        (-0.75, 0, 0.5),
        (-0.4, 1, 0.2),
        (-0.01, 1, 0.02),
        (0.0, 2, 0.0),
        (0.2, 2, 0.4),
        (0.9, 3, 0.8),
        (1.0, 3, 1.0),
    ] {
        let (position, actual) = classify(&runtime, &at_cos_theta(cos_theta, false), "cos");
        assert_eq!(
            position,
            HistogramBinPosition::InRange(bin),
            "cos θ = {cos_theta}"
        );
        assert_margin(actual, margin);
    }
    for (edge, upper_bin) in [(-0.5, 1), (0.0, 2), (0.5, 3)] {
        for offset in [1e-3, 1e-6] {
            for (cos_theta, bin) in [(edge - offset, upper_bin - 1), (edge + offset, upper_bin)] {
                let (position, margin) = classify(&runtime, &at_cos_theta(cos_theta, false), "cos");
                assert_eq!(
                    position,
                    HistogramBinPosition::InRange(bin),
                    "cos θ = {cos_theta}"
                );
                assert_margin(margin, offset / 0.5);
            }
        }
    }

    // Both ends of [10, 100] separate attainable momenta from the flow bins. The upper edge
    // is open, so 100 itself overflows.
    for (pt, position, margin) in [
        (5.0, HistogramBinPosition::Underflow, 0.5),
        (10.0, HistogramBinPosition::InRange(0), 0.0),
        (13.0, HistogramBinPosition::InRange(0), 0.3),
        (55.0, HistogramBinPosition::InRange(4), 0.5),
        (99.0, HistogramBinPosition::InRange(8), 0.1),
        (100.0, HistogramBinPosition::Overflow, 0.0),
        (120.0, HistogramBinPosition::Overflow, 2.0),
    ] {
        let (actual, actual_margin) = classify(&runtime, &at_pt(pt), "pt");
        assert_eq!(actual, position, "pT = {pt}");
        assert_margin(actual_margin, margin);
    }

    // Transverse momenta are never negative, so the edge at zero is not a boundary.
    for (pt, margin) in [(0.0, 1.0), (2.0, 0.8), (10.0, 0.0), (14.0, 0.4)] {
        assert_margin(classify(&runtime, &at_pt(pt), "pt_from_zero").1, margin);
    }

    // A categorical coordinate has no continuous boundary.
    assert_eq!(
        classify(&runtime, &at_pt(5.0), "integral"),
        (HistogramBinPosition::InRange(0), None)
    );
    // One bin covering the whole attainable domain has no sharp edge either.
    let whole = compile(json!({
        "quantities": {"cos": {"type": "particle", "pdgs": [TOP], "quantity": "CosTheta",
            "beam_pdg": 11}},
        "observables": {"cos": {"quantity": "cos", "x_min": -1.0, "x_max": 1.0, "n_bins": 1,
            "include_upper_edge": true}}
    }));
    assert_eq!(
        classify(&whole, &at_cos_theta(0.3, false), "cos"),
        (HistogramBinPosition::InRange(0), None)
    );
}

#[test]
fn range_selector_margins_cover_passing_and_failing_events() {
    let runtime = compile(json!({
        "quantities": {
            "cos": {"type": "particle", "pdgs": [TOP], "quantity": "CosTheta", "beam_pdg": 11},
            "pt": {"type": "particle", "pdgs": [TOP], "quantity": "PT"}
        },
        "selectors": {
            "hard": {"quantity": "pt", "selector": "value_range", "min": 10.0},
            "backward": {"quantity": "cos", "selector": "value_range", "max": 0.0,
                "active": false},
            "central": {"quantity": "cos", "selector": "value_range", "min": -0.5, "max": 0.5,
                "active": false},
            "anything": {"quantity": "cos", "selector": "value_range", "min": -1.0, "max": 1.0,
                "active": false}
        },
        "observables": {
            "backward": {"quantity": "cos", "selections": ["backward"], "x_min": -1.0,
                "x_max": 1.0, "n_bins": 2, "include_upper_edge": true},
            "central": {"quantity": "cos", "selections": ["central"], "x_min": -1.0,
                "x_max": 1.0, "n_bins": 1, "include_upper_edge": true},
            "anything": {"quantity": "cos", "selections": ["anything"], "x_min": -1.0,
                "x_max": 1.0, "n_bins": 1, "include_upper_edge": true}
        }
    }));
    // The one-sided cut pT >= 10 is normalized by its bound, whether it passes or not.
    for (pt, passes, margin) in [(12.0, true, 0.2), (9.0, false, 0.1), (50.0, true, 4.0)] {
        let event = top_event(pt, 0.0, false);
        let mut classifier = runtime.event_classifier(&event);
        assert_eq!(classifier.passes_global_selectors(), passes);
        assert_margin(classifier.selector_boundary_margin(), margin);
        let classified = classifier.classify_with_margin("anything").unwrap();
        // The bounds of `anything` and its single bin are unattainable by cos θ, so only the
        // global cut contributes.
        assert_eq!(classified.entries.is_some(), passes);
        assert_margin(classified.margin, margin);
    }

    // Far above the global cut, the local selectors dominate. `cos <= 0` is normalized by
    // the attainable extent 1 below it; [-1/2, 1/2] by its width 1.
    let margins = |cos_theta: f64, name: &str| {
        let pt = (1.0 - cos_theta * cos_theta).sqrt();
        let event = top_event(100.0 * pt, 100.0 * cos_theta, false);
        let classified = runtime
            .event_classifier(&event)
            .classify_with_margin(name)
            .unwrap();
        (
            classified.entries.map(|entries| entries.len()),
            classified.margin,
        )
    };
    let (selected, margin) = margins(-0.25, "backward");
    assert_eq!(selected, Some(1));
    // The cut at 0 and the hemisphere edge at 0 are equally far away.
    assert_margin(margin, 0.25);
    let (selected, margin) = margins(0.1, "backward");
    assert_eq!(selected, None);
    assert_margin(margin, 0.1);
    let (selected, margin) = margins(0.25, "central");
    assert_eq!(selected, Some(1));
    assert_margin(margin, 0.25);
    let (selected, margin) = margins(-0.9, "central");
    assert_eq!(selected, None);
    assert_margin(margin, 0.4);
}

#[test]
fn margins_keep_the_precision_of_the_event() {
    let runtime = compile(cos_theta_settings(2));
    let one = Float::with_val(192, 1);
    let tiny = one.from_usize(2).pow(80).inv();

    // 10 + 2^-80 rounds to the edge 10 in binary64, so it is binned like the edge itself,
    // while its margin keeps the native offset in units of the bin width 10.
    let event = top_event(lift(&one, 10.0) + &tiny, one.zero(), false);
    let (position, margin) = classify(&runtime, &event, "pt");
    assert_eq!(position, HistogramBinPosition::InRange(0));
    let expected = tiny.clone() / lift(&one, 10.0);
    let margin = margin.unwrap();
    // The offset cancels about 80 of the 192 bits, as the arbitrary-precision type tracks;
    // the remaining relative accuracy is still far beyond binary64.
    assert!(margin.get_precision() > 100);
    assert!((margin - &expected).norm() < expected.clone() * lift(&one, 1e-30));

    // cos θ = 2^-80 is forward by a margin that binary64 arithmetic would still resolve,
    // and the arbitrary-precision result agrees with it.
    let event = top_event(one.clone(), tiny.clone(), false);
    let (position, margin) = classify(&runtime, &event, "cos");
    assert_eq!(position, HistogramBinPosition::InRange(1));
    let margin = margin.unwrap();
    assert!((margin.clone() - &tiny).norm() < tiny.clone() * lift(&one, 1e-30));
    let binary64 = top_event(1.0, margin.to_f64(), false);
    assert_eq!(
        classify(&runtime, &binary64, "cos").1,
        Some(margin.to_f64())
    );
}

#[test]
fn boundary_distances_retain_all_edges_deduplicate_global_selectors_and_avoid_wide_bound_overflow()
{
    let runtime = compile(json!({
        "quantities": {
            "cos": {"type": "particle", "pdgs": [TOP], "quantity": "CosTheta", "beam_pdg": 11},
            "px": {"type": "particle", "pdgs": [TOP], "quantity": "Px"}
        },
        "selectors": {
            "central": {"quantity": "cos", "selector": "value_range", "min": -0.5, "max": 0.5, "active": true},
            "wide": {"quantity": "px", "selector": "value_range", "min": -1e308, "max": 1e308, "active": false}
        },
        "observables": {
            // Lists the already-active global selector `central` locally as well.
            "cos4": {"quantity": "cos", "selections": ["central"], "x_min": -1.0, "x_max": 1.0, "n_bins": 4, "include_upper_edge": true},
            "wide_obs": {"quantity": "px", "selections": ["wide"], "x_min": -10.0, "x_max": 10.0, "n_bins": 2}
        }
    }));
    // cos θ = 0.25 sits equidistant (0.5) from both edges 0.0 and 0.5 of bin 2 (width 0.5),
    // and at distances 0.75 and 0.25 from the global selector bounds -0.5 and 0.5.
    let event = at_cos_theta(0.25, false);
    let mut classifier = runtime.event_classifier(&event);
    assert_eq!(classifier.selector_boundary_distances().len(), 2);
    let classified = classifier.classify_with_margin("cos4").unwrap();
    // 2 global selector bounds (not duplicated!) + 2 sharp bin edges = 4 individual distances.
    assert_eq!(classified.boundary_distances.len(), 4);
    assert_margin(classified.margin, 0.25);

    // Wide bounds [-1e308, 1e308] overflow `max - min` in f64, yet px = 0 must have distance 0.5
    // to both wide bounds (plus 0.5 to the global `central` upper bound at cos θ = 1.0).
    let zero_px = top_event(0.0, 1.0, false);
    let mut classifier = runtime.event_classifier(&zero_px);
    let classified = classifier.classify_with_margin("wide_obs").unwrap();
    let wide_distances: Vec<f64> = classified
        .boundary_distances
        .iter()
        .copied()
        .filter(|&d| (d - 0.5).abs() < 1e-12)
        .collect();
    assert_eq!(wide_distances.len(), 3);
}

/// A far one-sided selector bound and the edge of a flow bin far from the value overflow the
/// lifted difference of binary64 and double-double scalars, which return infinity and NaN.
fn assert_far_boundaries_avoid_overflow<Scalar: ObservableScalar>(one: Scalar) {
    let runtime = compile(json!({
        "quantities": {
            "px": {"type": "particle", "pdgs": [TOP], "quantity": "Px"},
            "integral": {"type": "integral"}
        },
        "selectors": {
            "far": {"quantity": "px", "selector": "value_range", "min": -1e308, "active": false}
        },
        "observables": {
            "far": {"quantity": "integral", "selections": ["far"], "domain": {"type": "single_bin"}},
            "flow": {"quantity": "px", "x_min": -1.5e308, "x_max": -1e308, "n_bins": 1}
        }
    }));
    let event = top_event(lift(&one, 1e308), one.zero(), false);
    // The scale |min| = 1e308 is finite, but 1e308 - (-1e308) overflows, while the
    // normalized distance is 2.
    let classified = runtime
        .event_classifier(&event)
        .classify_with_margin("far")
        .unwrap();
    assert_eq!(classified.entries.map(|entries| entries.len()), Some(1));
    assert_eq!(classified.boundary_distances.len(), 1);
    assert_margin(classified.margin.map(|margin| margin.to_f64()), 2.0);

    // The overflow bin's edge -1e308 lies 2e308 below the value, four widths of 0.5e308.
    let (position, margin) = classify(&runtime, &event, "flow");
    assert_eq!(position, HistogramBinPosition::Overflow);
    assert_margin(margin.map(|margin| margin.to_f64()), 4.0);
}

#[test]
fn far_boundaries_avoid_overflow_of_the_value_difference() {
    assert_far_boundaries_avoid_overflow(1.0);
    assert_far_boundaries_avoid_overflow(DoubleFloat::from(1.0));
}

/// Narrow binary64 ranges have exact bin widths whose lifted value rounds to zero, such as
/// `2^-1075`, or has a reciprocal beyond the binary64 range, such as `2^-1024`, which
/// double-double division computes first. Distances are still finite where representable.
fn assert_narrow_bins_have_representable_distances<Scalar: ObservableScalar>(one: Scalar) {
    let min_positive = f64::MIN_POSITIVE;
    let smallest = f64::from_bits(1);
    let runtime = compile(json!({
        "quantities": {"px": {"type": "particle", "pdgs": [TOP], "quantity": "Px"}},
        "observables": {
            "quarters": {"quantity": "px", "x_min": 0.0, "x_max": min_positive, "n_bins": 4},
            "closed_quarters": {"quantity": "px", "x_min": 0.0, "x_max": min_positive,
                "n_bins": 4, "include_upper_edge": true},
            "halves": {"quantity": "px", "x_min": 0.0, "x_max": smallest, "n_bins": 2},
            "closed_halves": {"quantity": "px", "x_min": 0.0, "x_max": smallest, "n_bins": 2,
                "include_upper_edge": true}
        }
    }));
    let classify = |name: &str, px: f64| {
        let event = top_event(lift(&one, px), one.zero(), false);
        let classified = runtime
            .event_classifier(&event)
            .classify_with_margin(name)
            .unwrap();
        let entries = classified.entries.unwrap();
        assert_eq!(entries.len(), 1);
        let distances: Vec<f64> = classified
            .boundary_distances
            .iter()
            .map(RealLike::to_f64)
            .collect();
        (entries[0].position, distances)
    };
    for (name, px, expected) in [
        // Bin widths of 2^-1024.
        ("quarters", 0.0, (InRange(0), vec![0.0, 1.0])),
        ("quarters", min_positive / 8.0, (InRange(0), vec![0.5, 0.5])),
        ("quarters", min_positive, (Overflow, vec![0.0])),
        (
            "closed_quarters",
            min_positive,
            (InRange(3), vec![1.0, 0.0]),
        ),
        // Bin widths of 2^-1075, where the binary64 edge between the halves rounds to zero.
        ("halves", 0.0, (InRange(1), vec![0.0, 2.0])),
        ("halves", smallest, (Overflow, vec![0.0])),
        ("closed_halves", smallest, (InRange(1), vec![2.0, 0.0])),
        // The distance (1 - 2^-1074) * 2^1075 lies beyond the binary64 range.
        ("halves", 1.0, (Overflow, vec![f64::INFINITY])),
    ] {
        assert_eq!(classify(name, px), expected, "{name} at {px:e}");
    }
}

#[test]
fn narrow_bins_have_representable_distances() {
    assert_narrow_bins_have_representable_distances(1.0);
    assert_narrow_bins_have_representable_distances(DoubleFloat::from(1.0));
    assert_narrow_bins_have_representable_distances(Float::with_val(192, 1));
}

/// The margin of `px` in the single bin `[0, 2^width_exponent)`, which lies at its lower edge.
fn wide_bin_margin<Scalar: ObservableScalar>(width_exponent: i32, px: &Scalar) -> Scalar {
    let runtime = compile(json!({
        "quantities": {"px": {"type": "particle", "pdgs": [TOP], "quantity": "Px"}},
        "observables": {
            "wide": {"quantity": "px", "x_min": 0.0, "x_max": 2.0_f64.powi(width_exponent),
                "n_bins": 1}
        }
    }));
    let event = top_event(px.clone(), px.zero(), false);
    let (position, margin) = classify(&runtime, &event, "wide");
    assert_eq!(position, InRange(0));
    margin.expect("the bin edges are sharp")
}

/// The scale of a wide bin is brought into range by a power of two after the division, so
/// distances near `2^-1074` round once into the subnormal range instead of to zero.
/// `five_eighths_of_smallest` is `5 * 2^-1077` at the precision of `Scalar`.
fn assert_wide_bins_keep_the_smallest_distance<Scalar: ObservableScalar>(
    one: Scalar,
    five_eighths_of_smallest: &Rational,
) {
    let five_eighths_of_smallest = one.from_rational(five_eighths_of_smallest);
    // 2^-51 / 2^1023 = 2^-1074 exactly.
    assert_eq!(
        wide_bin_margin(1023, &lift(&one, 2.0_f64.powi(-51))),
        lift(&one, f64::from_bits(1))
    );
    // 5 * 2^-54 / 2^1023 = 5 * 2^-1077 rounds to 2^-1074 in binary64. Shifting the difference
    // down to the scale 2 first rounds 5 * 2^-1076 to 2^-1074, whose half then ties to zero.
    assert_eq!(
        wide_bin_margin(1023, &lift(&one, 5.0 * 2.0_f64.powi(-54))),
        five_eighths_of_smallest
    );
    // The scale 2^514 is shifted by 2^-513 in steps of 2^-1 and 2^-512, so the step just above
    // 2^512 is exact and 5 * 2^-563 / 2^514 = 5 * 2^-1077 again rounds only once.
    assert_eq!(
        wide_bin_margin(514, &lift(&one, 5.0 * 2.0_f64.powi(-563))),
        five_eighths_of_smallest
    );
}

#[test]
fn wide_bins_keep_the_smallest_distance() {
    let rounded = Rational::try_from(f64::from_bits(1)).unwrap();
    assert_wide_bins_keep_the_smallest_distance(1.0, &rounded);
    assert_wide_bins_keep_the_smallest_distance(DoubleFloat::from(1.0), &rounded);
    let exact = Rational::from(5) / &Rational::from(2).pow(1077);
    assert_wide_bins_keep_the_smallest_distance(Float::with_val(192, 1), &exact);
}

#[test]
fn repeated_local_selectors_record_their_distances_once() {
    let runtime = compile(json!({
        "quantities": {
            "pt": {"type": "particle", "pdgs": [TOP], "quantity": "PT"},
            "integral": {"type": "integral"}
        },
        "selectors": {
            "hard": {"quantity": "pt", "selector": "value_range", "min": 10.0, "active": false}
        },
        "observables": {
            "once": {"quantity": "integral", "selections": ["hard"], "domain": {"type": "single_bin"}},
            "twice": {"quantity": "integral", "selections": ["hard", "hard"],
                "domain": {"type": "single_bin"}}
        }
    }));
    for (pt, selected) in [(12.0, true), (9.0, false)] {
        let event = at_pt(pt);
        let mut classifier = runtime.event_classifier(&event);
        let once = classifier.classify_with_margin("once").unwrap();
        let twice = classifier.classify_with_margin("twice").unwrap();
        assert_eq!(once.entries.is_some(), selected);
        assert_eq!(twice.boundary_distances.len(), 1);
        assert_eq!(twice, once);
    }
}

#[test]
fn moments_have_selector_margins_but_no_bin_edges() {
    let runtime = compile(json!({
        "quantities": {
            "cos": {"type": "particle", "pdgs": [TOP], "quantity": "CosTheta", "beam_pdg": 11},
            "moments": {"type": "particle", "pdgs": [TOP], "computation": "moments",
                "quantity": "CosTheta", "beam_pdg": 11,
                "moments": {"basis": "monomial", "degree": 2}}
        },
        "selectors": {
            "backward": {"quantity": "cos", "selector": "value_range", "max": 0.0,
                "active": false}
        },
        "observables": {
            "inclusive": {"quantity": "moments", "domain": {"type": "moments"}},
            "backward": {"quantity": "moments", "domain": {"type": "moments"},
                "selections": ["backward"]}
        }
    }));
    let event = at_cos_theta(-0.25, false);
    let mut classifier = runtime.event_classifier(&event);
    let inclusive = classifier.classify_with_margin("inclusive").unwrap();
    assert_eq!(
        (inclusive.margin, inclusive.boundary_distances.len()),
        (None, 0)
    );
    let backward = classifier.classify_with_margin("backward").unwrap();
    assert_margin(backward.margin, 0.25);
    assert_eq!(backward.entries, inclusive.entries);
    let entries = backward.entries.unwrap();
    assert_eq!(entries.len(), 3);
    for (index, entry) in entries.iter().enumerate() {
        assert_eq!(entry.position, HistogramBinPosition::InRange(index));
    }
    // The modifiers are (1, cos θ, cos² θ) at the event's own cos θ.
    let cos_theta = entries[1].weight_modifier.re;
    assert_margin(Some(cos_theta.abs()), 0.25);
    assert_eq!(entries[0].weight_modifier.re, 1.0);
    assert_eq!(entries[2].weight_modifier.re, cos_theta * cos_theta);
}

/// Two observables applying one local selector on `cos`, which is no global selector.
fn shared_selector_runtime() -> EventProcessingRuntime {
    compile(json!({
        "quantities": {
            "cos": {"type": "particle", "pdgs": [TOP], "quantity": "CosTheta", "beam_pdg": 11},
            "px": {"type": "particle", "pdgs": [TOP], "quantity": "Px"},
            "pz": {"type": "particle", "pdgs": [TOP], "quantity": "Pz"}
        },
        "selectors": {
            "forward": {"quantity": "cos", "selector": "value_range", "min": 0.0, "active": false}
        },
        "observables": {
            "px": {"quantity": "px", "selections": ["forward"], "x_min": 0.0, "x_max": 1.0,
                "n_bins": 2},
            "pz": {"quantity": "pz", "selections": ["forward"], "x_min": 0.0, "x_max": 1.0,
                "n_bins": 1}
        }
    }))
}

#[test]
fn partition_boundaries_count_a_shared_local_selector_once() {
    let runtime = shared_selector_runtime();
    let event = top_event(0.6, 0.8, false);
    let mut classifier = runtime.event_classifier(&event);
    // Each observable alone has the selector bound and the two edges of its bin.
    for name in ["px", "pz"] {
        let alone = classifier.classify_with_margin(name).unwrap();
        assert_eq!(alone.boundary_distances.len(), 3);
    }
    let partition = classifier
        .classify_partition_with_margin(&["px", "pz"])
        .unwrap();
    assert!(partition.passes_global_selectors && !partition.has_nonfinite_coordinate);
    assert_eq!(partition.entries.len(), 2);
    assert_eq!(partition.boundary_distances.len(), 5);
    assert_eq!(partition.boundaries.len(), 5);
    let on_cos = |boundary: &&BoundaryDistanceDescriptor| {
        matches!(
            &boundary.quantity,
            BoundaryQuantity::Object {
                quantity: FilterQuantity::CosThetaP,
                ..
            }
        )
    };
    let selectors: Vec<_> = partition.boundaries.iter().filter(on_cos).collect();
    assert_eq!(selectors.len(), 1, "the shared selector is one boundary");

    // Every descriptor reproduces its distance from the momenta of the event.
    for (distance, boundary) in partition
        .boundary_distances
        .iter()
        .zip(&partition.boundaries)
    {
        let BoundaryQuantity::Object {
            quantity,
            constituents,
            beam,
        } = &boundary.quantity
        else {
            panic!("no observable is a pair quantity");
        };
        assert_eq!(constituents, &[0]);
        let value = match quantity {
            FilterQuantity::CosThetaP => {
                assert_eq!(
                    *beam,
                    Some(1),
                    "the electron is the second incoming particle"
                );
                0.8
            }
            FilterQuantity::Px => 0.6,
            FilterQuantity::Pz => 0.8,
            other => panic!("unexpected boundary quantity {other:?}"),
        };
        let expected =
            f64::from(boundary.sign) * (value - boundary.bound.to_f64()) / boundary.scale.to_f64();
        assert!((distance - expected).abs() < 1e-12, "{boundary:?}");
    }

    // Naming an observable twice adds no boundary.
    let repeated = classifier
        .classify_partition_with_margin(&["px", "pz", "px"])
        .unwrap();
    assert_eq!(repeated.boundary_distances, partition.boundary_distances);
    assert_eq!(repeated.entries.len(), 3);
}

#[test]
fn nonfinite_coordinates_flag_the_partition() {
    let runtime = shared_selector_runtime();
    // The direction of a top at rest, and with it cos theta, is undefined.
    for event in [top_event(f64::NAN, 0.8, false), top_event(0.0, 0.0, false)] {
        let partition = runtime
            .event_classifier(&event)
            .classify_partition_with_margin(&["px", "pz"])
            .unwrap();
        assert!(partition.has_nonfinite_coordinate, "{event:?}");
    }
}
