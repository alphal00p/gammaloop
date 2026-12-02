//! `Model::fingerprint` of the models the counterterm-cache pins of
//! gammalooprs use, in a process of feynkit-model alone, as a build of
//! feynkit-model outside the GammaLoop workspace computes them.
//!
//! A persisted counterterm store keys on the model fingerprint. gammalooprs
//! pins it in its own test process (`uv::counterterm_cache::pin_tests::
//! model_fingerprints_are_pinned`). A program that links feynkit-model
//! without gammalooprs computes other fingerprints for three of the five
//! models (`sm`, `Model::qcd`, `Model::standard_model`): gammalooprs
//! registers `UFO::complex` and `UFO::complexconjugate` with normalisation
//! functions, so `complex(0,1)` and `complexconjugate(..)` are exported
//! differently there. The values below are those of feynkit-model alone.
//!
//! They also depend on serde_json's float parser: the pins are the values
//! with `serde_json/float_roundtrip`. Such a build has the feature when
//! linnest is in its dependency graph (feature unification); so does the
//! workspace (`--workspace`, or `-p feynkit-model -p linnest --features
//! feynkit-model/native`). A scratch crate outside the workspace (an empty
//! `[workspace]` table) with feynkit-model (no default features) and
//! linnest by path, serde_json 1.0.154, symbolica 3.0.1 with the features
//! integer-gmp, float-mpfr and serde, and the workspace's `[patch.crates-io]`
//! revision of symbolica, numerica and graphica, prints the same values;
//! its `cargo tree -e features -i serde_json` shows float_roundtrip. A build
//! without the feature (`-p feynkit-model --features native`) reads some
//! parameter values one unit in the last place off: the test then fails and
//! names the missing feature.

use feynkit_model::Model;

const PINNED: [(&str, &str); 5] = [
    (
        "scalars (assets/models/json)",
        "00251b7c87aa6f58d0bca3bb92cad1e7b146a044991edad8151d6bf7f331dedf",
    ),
    (
        "sm (assets/models/json)",
        "a08463f4cbb7a27eb727799159726968c2d89e927210c7de2b5fcd628e4270e1",
    ),
    (
        "background_qcd (uv/rstar/testdata)",
        "485356212baf5a51e02e76a025b4c6c0d8a95911005e8adfe70d65de2c4b2e7b",
    ),
    (
        "built-in Model::qcd",
        "50bff968eb9f429bc64f8d387f5c6c1281ebfb686216007f0f6140dd6ab89d77",
    ),
    (
        "built-in Model::standard_model",
        "33cb0837f1306b7d0e109a340c0e53c5e651ab76ca47c1df6242978dbc3b4fc6",
    ),
];

/// Whether serde_json reads floats as the standard library does:
/// `0.9936661458150063`, a parameter value of `sm.json`, is read one unit in
/// the last place off by its default parser.
fn float_roundtrip() -> bool {
    const PROBE: &str = "0.9936661458150063";
    let parsed: f64 = serde_json::from_str(PROBE).unwrap();
    parsed.to_bits() == PROBE.parse::<f64>().unwrap().to_bits()
}

fn computed() -> Vec<(&'static str, String)> {
    let from_json = |label, text: &str| {
        let model = Model::from_json(text).unwrap_or_else(|error| panic!("{label}: {error}"));
        (label, model.fingerprint().to_string())
    };
    vec![
        from_json(
            "scalars (assets/models/json)",
            include_str!("../../../assets/models/json/scalars/scalars.json"),
        ),
        from_json(
            "sm (assets/models/json)",
            include_str!("../../../assets/models/json/sm/sm.json"),
        ),
        from_json(
            "background_qcd (uv/rstar/testdata)",
            include_str!("../../gammalooprs/src/uv/rstar/testdata/background_qcd.json"),
        ),
        (
            "built-in Model::qcd",
            Model::qcd().fingerprint().to_string(),
        ),
        (
            "built-in Model::standard_model",
            Model::standard_model().fingerprint().to_string(),
        ),
    ]
}

#[test]
fn cache_model_fingerprints_are_pinned_for_feynkit_model_alone() {
    let computed = computed();
    let labels = |pairs: &[(&'static str, String)]| {
        pairs.iter().map(|(label, _)| *label).collect::<Vec<_>>()
    };
    assert_eq!(labels(&computed), PINNED.map(|(label, _)| label));
    let moved = computed
        .iter()
        .zip(PINNED)
        .filter(|((_, value), (_, pinned))| value != pinned)
        .map(|((label, value), (_, pinned))| format!("{label}: {pinned} -> {value}"))
        .collect::<Vec<_>>();
    assert!(
        float_roundtrip(),
        "serde_json/float_roundtrip is off in this build: these pins hold only with it (build \
         with linnest in the dependency graph, e.g. --workspace or -p feynkit-model -p linnest \
         --features feynkit-model/native); fingerprints that differ here:\n{}",
        moved.join("\n")
    );
    assert!(
        moved.is_empty(),
        "pinned fingerprints changed:\n{}",
        moved.join("\n")
    );
}
