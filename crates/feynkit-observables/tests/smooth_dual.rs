//! Smooth descriptions of histogram observables for differentiating producers.

use feynkit_observables::{
    BeamReference, EventProcessingSettings, FilterQuantity, HistogramBinPosition, MomentBasis,
    ObservableBundleDefinition, ParticleMomentsSpec, SmoothDualError, SmoothDualSpec,
};
use serde_json::{Value, json};

fn definition(settings: Value) -> ObservableBundleDefinition {
    let settings: EventProcessingSettings = serde_json::from_value(settings).unwrap();
    ObservableBundleDefinition::with_context(&settings, Some(&[1, 5]), None).unwrap()
}

fn moments(quantity: &str, extra: Value) -> Value {
    let mut quantity = json!({
        "type": "particle", "pdgs": [5, -5], "quantity": quantity,
        "computation": "moments", "moments": {"basis": "legendre", "degree": 2}
    });
    for (key, value) in extra.as_object().unwrap() {
        quantity[key] = value.clone();
    }
    quantity
}

#[test]
fn every_particle_quantity_has_moments_with_its_beam_and_positions() {
    for (name, quantity) in [
        ("E", FilterQuantity::Energy),
        ("CosTheta", FilterQuantity::CosThetaP),
        ("PT", FilterQuantity::PT),
        ("y", FilterQuantity::Rapidity),
        ("eta", FilterQuantity::PseudoRapidity),
        ("Px", FilterQuantity::Px),
        ("Py", FilterQuantity::Py),
        ("Pz", FilterQuantity::Pz),
        ("Mass", FilterQuantity::Mass),
    ] {
        let extra = if quantity == FilterQuantity::CosThetaP {
            json!({"beam_pdg": 11})
        } else {
            json!({})
        };
        let definition = definition(json!({
            "quantities": {"q": moments(name, extra)},
            "observables": {"q": {"quantity": "q", "domain": {"type": "moments"}}}
        }));
        assert_eq!(
            definition.smooth_dual_spec("q").unwrap(),
            SmoothDualSpec::ParticleMoments(ParticleMomentsSpec {
                pdgs: vec![5, -5],
                quantity,
                beam: (quantity == FilterQuantity::CosThetaP).then_some(BeamReference::Pdg(11)),
                basis: MomentBasis::Legendre { count: 3 },
                positions: (0..3).map(HistogramBinPosition::InRange).collect(),
            }),
            "{name}"
        );
    }
}

/// Moments outside a narrower explicit range fall into the flow bins.
#[test]
fn moments_outside_the_range_fill_the_flow_bins() {
    let definition = definition(json!({
        "quantities": {"q": moments("E", json!({}))},
        "observables": {"q": {"quantity": "q",
            "domain": {"type": "explicit_range", "min": 1, "max": 1}}}
    }));
    let Ok(SmoothDualSpec::ParticleMoments(spec)) = definition.smooth_dual_spec("q") else {
        panic!("energy moments are smooth");
    };
    assert_eq!(
        spec.positions,
        [
            HistogramBinPosition::Underflow,
            HistogramBinPosition::InRange(0),
            HistogramBinPosition::Overflow,
        ]
    );
}

#[test]
fn integrals_metadata_and_particle_counts_are_constant() {
    let definition = definition(json!({
        "quantities": {
            "integral": {"type": "integral"},
            "graph": {"type": "graph_id"},
            "count": {"type": "particle", "pdgs": [5], "computation": "count"}
        },
        "observables": {
            "integral": {"quantity": "integral", "domain": {"type": "single_bin"}},
            "graph": {"quantity": "graph", "domain": {"type": "explicit_range", "min": 0, "max": 3}},
            "count": {"quantity": "count", "domain": {"type": "explicit_range", "min": 0, "max": 3}}
        }
    }));
    for name in ["integral", "graph", "count"] {
        assert_eq!(
            definition.smooth_dual_spec(name),
            Ok(SmoothDualSpec::Constant),
            "{name}"
        );
    }
}

#[test]
fn non_smooth_observables_are_rejected_with_their_reason() {
    let definition = definition(json!({
        "quantities": {
            "jet_moments": {"type": "jet", "dR": 0.4, "quantity": "E",
                "computation": "moments", "moments": {"basis": "monomial", "degree": 1}},
            "jet_count": {"type": "jet", "dR": 0.4, "computation": "count"},
            "pt": {"type": "particle", "pdgs": [5], "quantity": "PT"},
            "b_count": {"type": "particle", "pdgs": [5], "computation": "count"},
            "energy": moments("E", json!({}))
        },
        "selectors": {"two_b": {"quantity": "b_count", "active": false,
            "selector": "discrete_range", "min": 2, "max": 2}},
        "observables": {
            "jet_moments": {"quantity": "jet_moments", "domain": {"type": "moments"}},
            "jet_count": {"quantity": "jet_count",
                "domain": {"type": "explicit_range", "min": 0, "max": 3}},
            "pt": {"quantity": "pt", "x_min": 0.0, "x_max": 1.0, "n_bins": 2},
            "selected": {"quantity": "energy", "domain": {"type": "moments"},
                "selections": ["two_b"]}
        }
    }));
    assert_eq!(
        definition.smooth_dual_spec("jet_moments"),
        Err(SmoothDualError::JetSource("jet_moments".into()))
    );
    assert_eq!(
        definition.smooth_dual_spec("jet_count"),
        Err(SmoothDualError::JetSource("jet_count".into()))
    );
    assert_eq!(
        definition.smooth_dual_spec("pt"),
        Err(SmoothDualError::ValueDependentBins("pt".into()))
    );
    assert_eq!(
        definition.smooth_dual_spec("selected"),
        Err(SmoothDualError::Selections("selected".into()))
    );
    assert_eq!(
        definition.smooth_dual_spec("missing"),
        Err(SmoothDualError::UnknownObservable("missing".into()))
    );
}
