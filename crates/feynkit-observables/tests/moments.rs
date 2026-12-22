//! Weighted polynomial moments of a per-object scalar in one discrete histogram.

use bincode::config;
use bincode::serde as bincode_serde;
use feynkit_kinematics::FourMomentum;
use feynkit_observables::{
    DiscreteBinDomainSettings, Event, EventGroup, EventMetadata, EventProcessingRuntime,
    EventProcessingSettings, FilterQuantity, HistogramBinPosition, HistogramSnapshot,
    MomentBasisSettings, ObservableBinEntry, ObservableBundleDefinition, ObservableCoordinate,
    ObservableError, ObservableSnapshotBundle, ParticleQuantitySettings, QuantityComputation,
    QuantityComputationSettings, QuantityEvaluator, QuantitySettings,
};
use schemars::schema_for;
use serde_json::{Value, json};
use spenso::algebra::complex::Complex;
use std::collections::BTreeMap;
use std::slice;

/// One outgoing top per spatial momentum, with the electron beam along `+z`.
fn event(tops: &[[f64; 3]], weight: f64) -> Event<f64> {
    Event::new(
        vec![
            FourMomentum::from_args(1.0, 0.0, 0.0, -1.0),
            FourMomentum::from_args(1.0, 0.0, 0.0, 1.0),
        ],
        tops.iter()
            .map(|&[px, py, pz]| FourMomentum::from_args(2.0, px, py, pz))
            .collect(),
        vec![-11, 11],
        vec![6; tops.len()],
        Complex::new(weight, 0.0),
        EventMetadata::default(),
    )
    .unwrap()
}

/// A top whose `Pz`, the scalar of the dyadic-grid tests, equals `value`.
fn top_with_pz(value: f64, weight: f64) -> Event<f64> {
    event(&[[0.25, 0.0, value]], weight)
}

/// Directions whose computed polar cosine about `+z` equals the binary64 literal.
fn direction(cos_theta: f64) -> [f64; 3] {
    match cos_theta {
        1.0 => [0.0, 0.0, 1.0],
        -1.0 => [0.0, 0.0, -1.0],
        0.0 => [1.0, 0.0, 0.0],
        0.8 => [3.0, 0.0, 4.0],
        -0.8 => [3.0, 0.0, -4.0],
        0.6 => [4.0, 0.0, 3.0],
        -0.6 => [4.0, 0.0, -3.0],
        _ => panic!("no exact direction for cos(theta) = {cos_theta}"),
    }
}

/// A `moments` quantity of tops and its histogram with one bin per moment.
fn settings(quantity: Value, basis: Value) -> EventProcessingSettings {
    let mut definition = json!({"type": "particle", "pdgs": [6], "computation": "moments",
        "moments": basis});
    definition
        .as_object_mut()
        .unwrap()
        .extend(quantity.as_object().unwrap().clone());
    serde_json::from_value(json!({
        "quantities": {"top": definition},
        "observables": {"top": {"quantity": "top", "domain": {"type": "moments"},
            "covariance": {"type": "full"}}}
    }))
    .unwrap()
}

fn cos_theta_settings(basis: Value) -> EventProcessingSettings {
    settings(json!({"quantity": "CosTheta", "beam_pdg": 11}), basis)
}

fn pz_settings(basis: Value) -> EventProcessingSettings {
    settings(json!({"quantity": "Pz"}), basis)
}

fn afb() -> Value {
    json!({"basis": "polynomials", "coefficients": [[0.0, 1.5]]})
}

/// Real weight modifiers of an evaluated quantity, checked to be in bins `0, 1, ...`
/// for each object in turn.
fn modifiers(settings: &EventProcessingSettings, event: &Event<f64>) -> Vec<f64> {
    let quantity = QuantityEvaluator::new(&settings.quantities["top"], None).unwrap();
    let entries = quantity.evaluate(event);
    let moments = settings.quantities["top"].clone();
    let QuantitySettings::Particle(moments) = moments else {
        panic!("tops are particles");
    };
    let count = moments.computation.moments.unwrap().moment_count();
    entries
        .iter()
        .enumerate()
        .map(|(index, entry)| {
            assert_eq!(
                entry.coordinate,
                ObservableCoordinate::Discrete((index % count) as isize)
            );
            assert_eq!(entry.weight_modifier.im, 0.0);
            entry.weight_modifier.re
        })
        .collect()
}

/// Classification of one event, which must agree with [`modifiers`] in sorted bin order.
fn classified(
    settings: &EventProcessingSettings,
    event: &Event<f64>,
) -> Vec<ObservableBinEntry<f64>> {
    let runtime = EventProcessingRuntime::from_settings(settings).unwrap();
    runtime
        .event_classifier(event)
        .classify("top")
        .unwrap()
        .unwrap()
}

/// Classification, weighted by the event weight and summed per bin, must equal the
/// accumulated sum of a draw holding only this event.
fn assert_classification_matches_accumulation(
    settings: &EventProcessingSettings,
    event: &Event<f64>,
) {
    let entries = classified(settings, event);
    let mut expected = BTreeMap::<HistogramBinPosition, (f64, f64)>::new();
    for entry in &entries {
        let bin = expected.entry(entry.position).or_default();
        bin.0 += event.weight().re * entry.weight_modifier.re;
        bin.1 += 1.0;
    }
    let mut runtime = EventProcessingRuntime::from_settings(settings).unwrap();
    runtime
        .accumulate_sample(&[vec![event.clone()]], &1.0)
        .unwrap();
    let histogram = &runtime.snapshot_bundle().unwrap().histograms["top"];
    for (index, bin) in histogram.bins.iter().enumerate() {
        let (sum, count) = expected
            .get(&HistogramBinPosition::InRange(index))
            .copied()
            .unwrap_or_default();
        assert_eq!((bin.sum_weights, bin.entry_count), (sum, count));
    }
}

fn bin_sums(histogram: &HistogramSnapshot) -> Vec<f64> {
    histogram.bins.iter().map(|bin| bin.sum_weights).collect()
}

#[test]
fn smooth_forward_backward_weight_is_one_and_a_half_cos_theta() {
    let settings = cos_theta_settings(afb());
    for (cos_theta, expected) in [(-1.0, -1.5), (0.0, 0.0), (1.0, 1.5)] {
        let event = event(&[direction(cos_theta)], 1.0);
        assert_eq!(modifiers(&settings, &event), [expected]);
        assert_eq!(
            classified(&settings, &event),
            [ObservableBinEntry {
                position: HistogramBinPosition::InRange(0),
                weight_modifier: Complex::new(expected, 0.0),
            }]
        );
        assert_classification_matches_accumulation(&settings, &event);
    }
    // The opposite beam reverses the moment.
    let opposite = settings_with_beam(-11);
    assert_eq!(
        modifiers(&opposite, &event(&[direction(0.8)], 1.0)),
        [-1.5 * 0.8]
    );

    // Symmetric flat and 1 + c^2 samples have no forward-backward moment.
    let cosines = [-1.0, -0.8, -0.6, 0.0, 0.6, 0.8, 1.0];
    let shapes: [fn(f64) -> f64; 2] = [|_| 1.0, |c| 1.0 + c * c];
    for shape in shapes {
        let groups = cosines
            .iter()
            .map(|&c| vec![event(&[direction(c)], shape(c))])
            .collect::<Vec<EventGroup<f64>>>();
        let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
        runtime.accumulate_sample(&groups, &1.0).unwrap();
        let histogram = &runtime.snapshot_bundle().unwrap().histograms["top"];
        assert_eq!(histogram.bins.len(), 1);
        assert_eq!(histogram.bins[0].sum_weights, 0.0);
        assert_eq!(histogram.bins[0].entry_count, cosines.len() as f64);
    }
}

fn settings_with_beam(beam_pdg: isize) -> EventProcessingSettings {
    settings(json!({"quantity": "CosTheta", "beam_pdg": beam_pdg}), afb())
}

#[test]
fn angular_and_legendre_moments_are_exact_on_a_dyadic_grid() {
    let monomials = pz_settings(json!({"basis": "monomial", "degree": 2}));
    let legendre = pz_settings(json!({"basis": "legendre", "degree": 4}));
    let explicit = pz_settings(json!({"basis": "polynomials",
        "coefficients": [[1.0], [0.0, 1.0], [-0.5, 0.0, 1.5]]}));
    for c in [-1.0, -0.5, 0.0, 0.5, 1.0] {
        let event = top_with_pz(c, 3.0);
        assert_eq!(modifiers(&monomials, &event), [1.0, c, c * c]);
        let p2 = (3.0 * c * c - 1.0) / 2.0;
        let p3 = (5.0 * c * c * c - 3.0 * c) / 2.0;
        let p4 = (35.0 * c * c * c * c - 30.0 * c * c + 3.0) / 8.0;
        assert_eq!(modifiers(&legendre, &event), [1.0, c, p2, p3, p4]);
        assert_eq!(modifiers(&explicit, &event), [1.0, c, p2]);
        for settings in [&monomials, &legendre, &explicit] {
            let entries = classified(settings, &event);
            assert_eq!(
                entries
                    .iter()
                    .map(|entry| (entry.position, entry.weight_modifier))
                    .collect::<Vec<_>>(),
                modifiers(settings, &event)
                    .into_iter()
                    .enumerate()
                    .map(|(index, modifier)| (
                        HistogramBinPosition::InRange(index),
                        Complex::new(modifier, 0.0)
                    ))
                    .collect::<Vec<_>>()
            );
            assert_classification_matches_accumulation(settings, &event);
        }
    }
    // Several objects keep their quantity order within each bin.
    let two_tops = event(&[[0.25, 0.0, 0.5], [0.25, 0.0, -1.0]], 1.0);
    assert_eq!(
        modifiers(&monomials, &two_tops),
        [1.0, 0.5, 0.25, 1.0, -1.0, 1.0]
    );
    let entries = classified(&monomials, &two_tops);
    assert_eq!(
        entries
            .iter()
            .map(|entry| (entry.position, entry.weight_modifier.re))
            .collect::<Vec<_>>(),
        [
            (HistogramBinPosition::InRange(0), 1.0),
            (HistogramBinPosition::InRange(0), 1.0),
            (HistogramBinPosition::InRange(1), 0.5),
            (HistogramBinPosition::InRange(1), -1.0),
            (HistogramBinPosition::InRange(2), 0.25),
            (HistogramBinPosition::InRange(2), 1.0),
        ]
    );
    assert_classification_matches_accumulation(&monomials, &two_tops);
}

#[test]
fn cos_theta_legendre_moments_match_their_closed_forms() {
    let legendre = cos_theta_settings(json!({"basis": "legendre", "degree": 2}));
    for c in [-1.0, -0.6, 0.0, 0.8, 1.0] {
        let event = event(&[direction(c)], 1.0);
        let expected = [1.0, c, (3.0 * c * c - 1.0) / 2.0];
        let actual = modifiers(&legendre, &event);
        for (actual, expected) in actual.iter().zip(expected) {
            assert!(
                (actual - expected).abs() <= f64::EPSILON,
                "{actual} != {expected}"
            );
        }
        assert_classification_matches_accumulation(&legendre, &event);
    }
}

/// Boole's rule integrates polynomials up to degree five exactly. With the
/// weights `(7, 32, 12, 32, 7) / 45` on the nodes `-1, -1/2, 0, 1/2, 1`, the
/// fills of one draw are exactly `45` times the moments `M_i` of
/// `(3/8)(1 + c^2) sigma_T + (3/4)(1 - c^2) sigma_L + (3/4) c sigma_A`.
#[test]
fn helicity_cross_sections_are_recovered_exactly_from_monomial_and_legendre_moments() {
    let monomials = pz_settings(json!({"basis": "monomial", "degree": 2}));
    let legendre = pz_settings(json!({"basis": "legendre", "degree": 2}));
    let nodes = [
        (-1.0, 7.0),
        (-0.5, 32.0),
        (0.0, 12.0),
        (0.5, 32.0),
        (1.0, 7.0),
    ];
    for (sigma_t, sigma_l, sigma_a) in [(16.0, 4.0, 8.0), (8.0, 8.0, -4.0), (0.0, 4.0, 0.0)] {
        let density = |c: f64| {
            0.375 * (1.0 + c * c) * sigma_t + 0.75 * (1.0 - c * c) * sigma_l + 0.75 * c * sigma_a
        };
        let groups = nodes
            .iter()
            .map(|&(c, weight)| vec![top_with_pz(c, weight * density(c))])
            .collect::<Vec<EventGroup<f64>>>();
        let sums = |settings: &EventProcessingSettings| {
            let mut runtime = EventProcessingRuntime::from_settings(settings).unwrap();
            runtime.accumulate_sample(&groups, &1.0).unwrap();
            bin_sums(&runtime.snapshot_bundle().unwrap().histograms["top"])
        };
        let [m0, m1, m2] = sums(&monomials)[..] else {
            panic!("three monomial moments");
        };
        assert_eq!(5.0 * m2 - m0, 45.0 * sigma_t);
        assert_eq!(2.0 * m0 - 5.0 * m2, 45.0 * sigma_l);
        assert_eq!(2.0 * m1, 45.0 * sigma_a);
        let [l0, l1, l2] = sums(&legendre)[..] else {
            panic!("three Legendre moments");
        };
        assert_eq!([l0, l1, l2], [m0, m1, (3.0 * m2 - m0) / 2.0]);
        // sigma_T = (2/3) L_0 + (10/3) L_2, sigma_L = (1/3) L_0 - (10/3) L_2 and
        // sigma_A = 2 L_1, with the exact dyadic numerators divided last.
        assert_eq!((2.0 * l0 + 10.0 * l2) / 3.0, 45.0 * sigma_t);
        assert_eq!((l0 - 10.0 * l2) / 3.0, 45.0 * sigma_l);
        assert_eq!(2.0 * l1, 45.0 * sigma_a);
    }
}

/// Per-draw moment vectors of [`covariance_draws`], `sum_k w_k (1, c_k, c_k^2)`.
fn draw_moments(draw: &[Vec<(f64, f64)>]) -> [f64; 3] {
    let mut moments = [0.0; 3];
    for &(c, weight) in draw.iter().flatten() {
        moments[0] += weight;
        moments[1] += weight * c;
        moments[2] += weight * c * c;
    }
    moments
}

/// Draws as event groups of `(Pz, weight)` tops, with cancelling and empty draws.
fn covariance_draws() -> Vec<Vec<Vec<(f64, f64)>>> {
    vec![
        vec![vec![(0.5, 2.0), (-1.0, -1.0)], vec![(0.25, 4.0)]],
        vec![vec![(-0.5, 3.0)]],
        vec![],
        vec![
            vec![(1.0, 1.0), (1.0, -0.5)],
            vec![(-0.25, 2.0), (0.0, 1.0)],
        ],
        vec![vec![(0.75, -2.0)]],
    ]
}

fn groups(draw: &[Vec<(f64, f64)>]) -> Vec<EventGroup<f64>> {
    draw.iter()
        .map(|group| {
            group
                .iter()
                .map(|&(c, weight)| top_with_pz(c, weight))
                .collect()
        })
        .collect()
}

#[test]
fn one_histogram_records_the_exact_draw_covariance_of_all_moments() {
    let settings = pz_settings(json!({"basis": "monomial", "degree": 2}));
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    let draws = covariance_draws();
    let expected = draws
        .iter()
        .map(|draw| draw_moments(draw))
        .collect::<Vec<_>>();
    let samples = expected.len() as f64;
    let sum = |i: usize| expected.iter().map(|moments| moments[i]).sum::<f64>();
    let mean = |i: usize| sum(i) / samples;
    let covariance = |i: usize, j: usize| {
        expected
            .iter()
            .map(|moments| (moments[i] - mean(i)) * (moments[j] - mean(j)))
            .sum::<f64>()
            / (samples * (samples - 1.0))
    };

    let mut direct = definition.worker();
    let mut combined = definition.worker();
    for draw in &draws {
        direct.accumulate_sample(&groups(draw), &1.0).unwrap();
        // Distributed workers deliver disjoint complete groups of the same draw.
        let mut part = definition.worker();
        let parts = draw
            .iter()
            .map(|group| {
                part.prepare_sample(&groups(slice::from_ref(group)), &1.0)
                    .unwrap()
            })
            .collect::<Vec<_>>();
        combined
            .accumulate_contribution(&definition.combine_same_draw(&parts).unwrap())
            .unwrap();
    }
    let direct = direct.snapshot_bundle().unwrap();
    let combined = combined.snapshot_bundle().unwrap();
    for snapshot in [&direct, &combined] {
        let histogram = &snapshot.histograms["top"];
        assert_eq!(histogram.sample_count, draws.len());
        for i in 0..3 {
            assert_eq!(histogram.bins[i].sum_weights, sum(i));
            for j in 0..3 {
                let actual = histogram.covariance(i, j).unwrap();
                let expected = covariance(i, j);
                assert!(
                    (actual - expected).abs()
                        <= 1e-14 * (covariance(i, i) * covariance(j, j)).sqrt(),
                    "Cov(M_{i}, M_{j}) = {actual} != {expected}"
                );
            }
        }
    }
    assert_eq!(
        direct.histograms["top"].bins,
        combined.histograms["top"].bins
    );
}

#[test]
fn nonfinite_moments_are_omitted_by_classification_and_counted_by_accumulation() {
    let settings = cos_theta_settings(json!({"basis": "legendre", "degree": 2}));
    // A zero momentum has no direction.
    let event = event(&[[0.0; 3], direction(1.0)], 1.0);
    assert_eq!(
        classified(&settings, &event)
            .iter()
            .map(|entry| entry.position)
            .collect::<Vec<_>>(),
        [0, 1, 2].map(HistogramBinPosition::InRange)
    );
    let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
    runtime.accumulate_sample(&[vec![event]], &1.0).unwrap();
    let histogram = &runtime.snapshot_bundle().unwrap().histograms["top"];
    assert_eq!(histogram.statistics.nan_value_count, 3);
    assert_eq!(bin_sums(histogram), [1.0, 1.0, 1.0]);
}

#[test]
fn invalid_moment_definitions_are_rejected() {
    let quantity =
        |definition: Value| -> QuantitySettings { serde_json::from_value(definition).unwrap() };
    for invalid in [
        json!({"type": "particle", "pdgs": [6], "computation": "moments"}),
        json!({"type": "particle", "pdgs": [6], "quantity": "PT", "moments": afb()}),
        json!({"type": "particle", "pdgs": [6], "computation": "count", "moments": afb()}),
        json!({"type": "particle", "pdgs": [6], "computation": "moments", "quantity": "PT",
            "beam_pdg": 11, "moments": afb()}),
        json!({"type": "particle", "pdgs": [6], "computation": "moments",
            "moments": {"basis": "polynomials", "coefficients": []}}),
        json!({"type": "particle", "pdgs": [6], "computation": "moments",
            "moments": {"basis": "polynomials", "coefficients": [[1.0], []]}}),
        json!({"type": "particle", "pdgs": [6], "computation": "moments",
            "moments": {"basis": "monomial", "degree": usize::MAX}}),
        json!({"type": "particle", "pdgs": [6], "computation": "moments",
            "moments": {"basis": "monomial", "degree": isize::MAX}}),
        json!({"type": "particle", "pdgs": [6], "computation": "moments",
            "moments": {"basis": "legendre", "degree": isize::MAX}}),
        json!({"type": "particle", "pdgs": [6], "computation": "moments",
            "moments": {"basis": "legendre", "degree": isize::MAX / 8}}),
    ] {
        let invalid = quantity(invalid);
        assert!(
            QuantityEvaluator::new(&invalid, None).is_err(),
            "{invalid:?}"
        );
        assert!(invalid.try_normalized().is_err(), "{invalid:?}");
    }
    assert!(
        serde_json::from_value::<QuantitySettings>(json!({"type": "particle", "pdgs": [6],
            "computation": "moments", "moments": {"basis": "legendre", "order": 2}}))
        .is_err()
    );
    for (domain, valid) in [
        (json!({"type": "moments"}), true),
        (json!({"type": "moments", "degree": 2}), false),
        (json!({"type": "explicit_range", "min": 0, "max": 2}), true),
        (
            json!({"type": "explicit_range", "min": 0, "max": 2, "step": 1}),
            false,
        ),
        (json!({"type": "single_bin"}), true),
        (json!({"type": "single_bin", "min": 0}), false),
        (json!({"type": "graph_ids", "min": 0}), false),
        (json!({"type": "graph_group_ids", "min": 0}), false),
        (json!({"type": "orientation_ids", "min": 0}), false),
        (json!({"type": "sampling_channel_ids", "min": 0}), false),
    ] {
        let parsed = serde_json::from_value::<DiscreteBinDomainSettings>(domain.clone());
        assert_eq!(parsed.is_ok(), valid, "{domain}");
        if let Ok(parsed) = parsed {
            assert_eq!(serde_json::to_value(parsed).unwrap(), domain);
        }
    }

    let definition = |patch: Value| {
        let mut settings = serde_json::to_value(cos_theta_settings(afb())).unwrap();
        json_patch(&mut settings, patch);
        ObservableBundleDefinition::new(&serde_json::from_value(settings).unwrap())
    };
    assert!(definition(json!({})).is_ok());
    for invalid in [
        json!({"observables": {"top": {"entry_selection": "leading_only"}}}),
        json!({"selectors": {"forward": {"quantity": "top", "selector": "count_range",
            "min_count": 1}}}),
        json!({"observables": {"pt": {"quantity": "pt", "domain": {"type": "moments"}}},
            "quantities": {"pt": {"type": "particle", "pdgs": [6], "computation": "count"}}}),
    ] {
        assert!(definition(invalid.clone()).is_err(), "{invalid}");
    }
    let mut continuous = cos_theta_settings(afb());
    continuous.observables = serde_json::from_value(json!({
        "top": {"quantity": "top", "x_min": -1.0, "x_max": 1.0, "n_bins": 2}
    }))
    .unwrap();
    assert!(ObservableBundleDefinition::new(&continuous).is_err());
}

/// Recursively merge `patch` objects into `target`, replacing other values.
fn json_patch(target: &mut Value, patch: Value) {
    match (target, patch) {
        (Value::Object(target), Value::Object(patch)) => {
            for (key, value) in patch {
                json_patch(target.entry(key).or_insert(Value::Null), value);
            }
        }
        (target, patch) => *target = patch,
    }
}

#[test]
fn moment_settings_and_snapshots_round_trip() {
    let toml = r#"
[quantities.top]
type = "particle"
pdgs = [6]
computation = "moments"
quantity = "CosTheta"
beam_pdg = 11
moments = { basis = "legendre", degree = 2 }

[quantities.afb]
type = "particle"
pdgs = [6]
computation = "moments"
quantity = "CosTheta"
beam_pdg = 11
moments = { basis = "polynomials", coefficients = [[0.0, 1.5]] }

[observables.top]
quantity = "top"
domain = { type = "moments" }
covariance = { type = "full" }

[observables.afb]
quantity = "afb"
domain = { type = "moments" }
"#;
    let settings: EventProcessingSettings = toml::from_str(toml).unwrap();
    assert_eq!(
        settings.quantities["top"],
        QuantitySettings::Particle(ParticleQuantitySettings {
            pdgs: vec![6],
            computation: QuantityComputationSettings {
                beam_pdg: Some(11),
                ..QuantityComputationSettings::moments(
                    FilterQuantity::CosThetaP,
                    MomentBasisSettings::Legendre { degree: 2 },
                )
            },
        })
    );
    let reparsed: EventProcessingSettings =
        toml::from_str(&toml::to_string(&settings).unwrap()).unwrap();
    assert_eq!(reparsed, settings);
    let json = serde_json::to_value(&settings).unwrap();
    assert_eq!(json["quantities"]["afb"]["computation"], "moments");
    assert_eq!(
        json["quantities"]["afb"]["moments"],
        json!({"basis": "polynomials", "coefficients": [[0.0, 1.5]]})
    );
    assert_eq!(
        serde_json::from_value::<EventProcessingSettings>(json).unwrap(),
        settings
    );
    for quantity in settings.quantities.values() {
        let bytes = bincode::encode_to_vec(quantity, config::standard()).unwrap();
        let (decoded, consumed): (QuantitySettings, usize) =
            bincode::decode_from_slice(&bytes, config::standard()).unwrap();
        assert_eq!((decoded, consumed), (quantity.clone(), bytes.len()));
        let QuantitySettings::Particle(normalized) = quantity.try_normalized().unwrap() else {
            panic!("tops are particles");
        };
        assert_eq!(
            normalized.computation.computation,
            QuantityComputation::Moments
        );
        assert_eq!(normalized.computation.beam_pdg, Some(11));
        assert!(normalized.computation.moments.is_some());
        assert!(normalized.computation.ordering.is_some());
    }
    let schema = serde_json::to_string(&schema_for!(EventProcessingSettings)).unwrap();
    for name in ["moments", "monomial", "legendre", "polynomials"] {
        assert!(schema.contains(name), "schema lacks {name}");
    }

    let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
    for draw in [
        vec![(0.8, 2.0), (-1.0, -1.0)],
        vec![(0.6, 3.0)],
        vec![],
        vec![(1.0, 1.0), (0.0, 1.0)],
    ] {
        let group = draw
            .iter()
            .map(|&(c, weight)| event(&[direction(c)], weight))
            .collect();
        runtime.accumulate_sample(&[group], &1.0).unwrap();
    }
    let snapshot = runtime.snapshot_bundle().unwrap();
    assert_eq!(snapshot.histograms["top"].bins.len(), 3);
    assert_eq!(snapshot.histograms["afb"].bins.len(), 1);
    let json: ObservableSnapshotBundle =
        serde_json::from_str(&serde_json::to_string(&snapshot).unwrap()).unwrap();
    assert_eq!(json, snapshot);
    for histogram in snapshot.histograms.values() {
        let bytes = bincode_serde::encode_to_vec(histogram, config::standard()).unwrap();
        let (binary, consumed): (HistogramSnapshot, usize) =
            bincode_serde::decode_from_slice(&bytes, config::standard()).unwrap();
        assert_eq!((&binary, consumed), (histogram, bytes.len()));
    }
    let mut restored = EventProcessingRuntime::from_settings(&settings).unwrap();
    restored.restore_snapshot_bundle(&snapshot).unwrap();
    assert_eq!(restored.snapshot_bundle().unwrap(), snapshot);
}

#[test]
fn moments_domain_memory_estimate_takes_the_moment_count_of_its_quantity() {
    let observable = &cos_theta_settings(afb()).observables["top"];
    let ObservableError::InvalidDefinition(message) = observable.estimate_memory(None).unwrap_err()
    else {
        panic!("expected an invalid definition");
    };
    assert!(message.contains("moments domain"), "{message}");
    assert!(message.contains("moment count"), "{message}");
    assert!(!message.contains("process-dependent"), "{message}");
    assert_eq!(observable.estimate_memory(Some(3)).unwrap().bin_count, 3);
}
