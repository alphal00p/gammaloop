//! Pins of the bytes the counterterm cache keys on today.
//!
//! A cached counterterm is found again only if its key is reproduced exactly:
//! in memory by the settings text and the certificate, in a persisted store by
//! the portable certificate bytes, the model fingerprint and `key_sha`. These
//! tests fix those inputs for default and production-shaped settings, for the
//! two portable certificates (`for_insertion`, used by the insertion kinds,
//! and `for_graph_key`, used by R* child Δs under `GAMMALOOP_DELTA_KEY=graph`)
//! of a scalar bubble and of two Standard Model quark graphs, for the
//! certificate each key kind takes, and for the fingerprints of the test
//! models, of the QCD model of the R* tests and of the built-in QCD and
//! Standard Model. A change of the cache that is meant to leave existing keys
//! alone must leave every pin unchanged. Process-local digests (`key_digest`,
//! the legacy canonical order) are deliberately not pinned.

use std::collections::BTreeMap;

use eyre::{Result, eyre};
use idenso::{dirac::AGS, representations::Bispinor};
use linnet::half_edge::{
    NodeIndex,
    involution::{EdgeIndex, Flow, Hedge, HedgePair},
};
use sha2::{Digest, Sha256};
use spenso::{
    network::library::symbolic::ETS,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{atom::Atom, function};

use super::{CountertermCache, Key, KeyKind};
use crate::{
    finalized_runtime_dot,
    graph::{Autogen, Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    numerator::aind::Aind,
    utils::{GS, load_generic_model, serde_utils::ShowDefaultsGuard},
    uv::{
        ApproximationType, RenormalizationPrescriptionSettings, UVgenerationSettings,
        counterterm_identity::{
            CountertermIdentity,
            tests::{bubble, decorate, support},
        },
        delta_key::{self, DeltaKeyMode},
        delta_store,
        settings::{CTIdentifier, CTRenormalizationRule, MATADSettings, VakintSettings},
    },
};

/// A fixed context sha: `key_sha` is pinned independently of the process
/// environment and of the context parts a run sets.
const FIXED_CONTEXT: [u8; 32] = [7; 32];

/// The four key kinds of the cache.
const KINDS: [KeyKind; 4] = [
    KeyKind::Standard,
    KeyKind::RstarChildDelta,
    KeyKind::BareInsertion,
    KeyKind::RenormalizedInsertion,
];

fn sha(bytes: impl AsRef<[u8]>) -> String {
    delta_store::hex(&Sha256::digest(bytes.as_ref()))
}

/// The worker budget defaults to the host's parallelism: the `Debug` texts
/// are pinned with that one host-dependent value written `<default>`.
fn host_independent(debug: String) -> String {
    debug.replace(
        &format!("n_cores: {},", vakint::default_n_cores()),
        "n_cores: <default>,",
    )
}

/// The settings of a pole-part counterterm lookup as R* builds them, with a
/// prescription override and non-default Vakint options.
fn production_shaped() -> UVgenerationSettings {
    UVgenerationSettings {
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            overrides: vec![CTRenormalizationRule::new(
                CTIdentifier::new([21, 21].into_iter().collect(), None),
                ApproximationType::PolePart,
            )],
        },
        vakint: VakintSettings {
            evaluation_methods: vec!["rustred".into(), "forcer".into()],
            normalization: "FMFTandMATAD".into(),
            additional_normalization: "1".into(),
            matad: MATADSettings {
                direct_numerical_substition: false,
                substitute_hpls: false,
                ..Default::default()
            },
            ..Default::default()
        },
        ..Default::default()
    }
}

#[track_caller]
fn assert_pins(pins: &[(&str, String, &str)]) {
    let wrong = pins
        .iter()
        .filter(|(_, actual, expected)| actual != expected)
        .map(|(name, actual, expected)| format!("{name}:\n  pinned {expected}\n  actual {actual}"))
        .collect::<Vec<_>>();
    assert!(wrong.is_empty(), "changed pins:\n{}", wrong.join("\n"));
}

/// `pins` (name, actual) against `pinned` (name, expected), names in order.
#[track_caller]
fn assert_named_pins(pins: &[(String, String)], pinned: &[(&str, &str)]) {
    assert_eq!(
        pins.iter()
            .map(|(name, _)| name.as_str())
            .collect::<Vec<_>>(),
        pinned.iter().map(|(name, _)| *name).collect::<Vec<_>>()
    );
    assert_pins(
        &pins
            .iter()
            .zip(pinned)
            .map(|((name, actual), (_, expected))| (name.as_str(), actual.clone(), *expected))
            .collect::<Vec<_>>(),
    );
}

/// (source half-edge, sink half-edge) of every edge; `None` for the missing
/// end of an external edge.
fn ends(graph: &Graph) -> BTreeMap<usize, (Option<usize>, Option<usize>)> {
    graph
        .iter_edges()
        .map(|(pair, edge, _)| {
            let ends = match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    (Some(source.0), Some(sink.0))
                }
                HedgePair::Unpaired { hedge, .. } => {
                    if graph.underlying.flow(hedge) == Flow::Source {
                        (Some(hedge.0), None)
                    } else {
                        (None, Some(hedge.0))
                    }
                }
            };
            (usize::from(edge), ends)
        })
        .collect()
}

fn vertex_of(graph: &Graph, hedge: usize) -> NodeIndex {
    graph.underlying.node_id(Hedge(hedge))
}

fn mink(index: Aind) -> Atom {
    Minkowski {}
        .new_rep(GS.dim)
        .to_symbolic([Atom::from(index)])
}

fn bis(index: Aind) -> Atom {
    Bispinor {}.new_rep(4).to_symbolic([Atom::from(index)])
}

fn hedge(h: usize) -> Aind {
    Aind::Hedge(h as u16, 1)
}

/// The quark-gluon rules of the graph-certificate tests of
/// `counterterm_graph_key.rs` (written out here, that module's tests being
/// private): vertex `gamma(bis(in), bis(out), mink(gluon))`, quark propagator
/// `gamma(bis(source), bis(sink), mink(e)) Q(e, mink(e))`, gluon propagator
/// `g(mink(source), mink(sink))`.
fn dress(graph: &mut Graph, quarks: &[usize]) {
    let ends = ends(graph);
    let mut vertex_in = BTreeMap::new();
    let mut vertex_out = BTreeMap::new();
    let mut vertex_gluon = BTreeMap::new();
    for (edge, (source, sink)) in &ends {
        for (h, is_source) in [(source, true), (sink, false)] {
            let Some(h) = h else { continue };
            let vertex = vertex_of(graph, *h);
            if !quarks.contains(edge) {
                vertex_gluon.insert(vertex, *h);
            } else if is_source {
                vertex_out.insert(vertex, *h);
            } else {
                vertex_in.insert(vertex, *h);
            }
        }
    }
    for (vertex, gluon) in &vertex_gluon {
        let rule = function!(
            AGS.gamma,
            bis(hedge(vertex_in[vertex])),
            bis(hedge(vertex_out[vertex])),
            mink(hedge(*gluon))
        );
        graph.underlying[*vertex].num = Autogen::explicit(rule);
    }
    for (edge, (source, sink)) in &ends {
        let (Some(source), Some(sink)) = (source, sink) else {
            continue;
        };
        let index = mink(Aind::Edge(*edge as u16, 1));
        let rule = if quarks.contains(edge) {
            function!(AGS.gamma, bis(hedge(*source)), bis(hedge(*sink)), &index)
                * function!(GS.emr_mom, *edge as i64, &index)
        } else {
            function!(ETS.metric, mink(hedge(*source)), mink(hedge(*sink)))
        };
        graph.underlying[EdgeIndex::from(*edge)].num = Autogen::explicit(rule);
    }
}

/// The graphs whose certificates are pinned: the scalar bubble of the
/// identity tests, plain and with two Lorentz ports, and the closed quark
/// triangle and the quark self-energy of the graph-certificate tests, with
/// their quark-gluon rules.
fn samples() -> Result<Vec<(&'static str, Graph, Model)>> {
    let scalars = load_generic_model("scalars");
    let sm = load_generic_model("sm");
    let plain = bubble(&scalars, false)?;
    let mut ported = bubble(&scalars, true)?;
    decorate(&mut ported, [0, 1], 900);
    let mut triangle: Graph = finalized_runtime_dot!(
        digraph G {
            graph [projector=1]; node [num=1]; edge [particle="g" num=1];
            ext [style=invis];
            ext -> A [id=0 sink="{ufo_order:2}"];
            ext -> B [id=1 sink="{ufo_order:2}"];
            C -> ext [id=2 source="{ufo_order:2}"];
            A -> B [id=3 particle="d" lmb_id=0 source="{ufo_order:0}" sink="{ufo_order:1}"];
            B -> C [id=4 particle="d" source="{ufo_order:0}" sink="{ufo_order:1}"];
            C -> A [id=5 particle="d" source="{ufo_order:0}" sink="{ufo_order:1}"];
        }, "sm"
    )?;
    dress(&mut triangle, &[3, 4, 5]);
    let mut self_energy: Graph = finalized_runtime_dot!(
        digraph G {
            graph [projector=1]; node [num=1]; edge [particle="d" num=1];
            ext [style=invis];
            ext -> A [id=0 sink="{ufo_order:1}"];
            B -> ext [id=1 source="{ufo_order:0}"];
            A -> B [id=2 lmb_id=0 source="{ufo_order:0}" sink="{ufo_order:1}"];
            A -> B [id=3 particle="g" source="{ufo_order:2}" sink="{ufo_order:2}"];
        }, "sm"
    )?;
    dress(&mut self_energy, &[0, 1, 2]);
    Ok(vec![
        ("bubble", plain, scalars.clone()),
        ("ported bubble", ported, scalars),
        ("sm quark triangle", triangle, sm.clone()),
        ("sm quark self-energy", self_energy, sm),
    ])
}

fn graph_certificate(graph: &Graph, model: &Model) -> Result<CountertermIdentity> {
    CountertermIdentity::for_graph_key(graph, &support(graph), model)?
        .map_err(|fallback| eyre!("the graph certificate fell back: {fallback:?}"))
}

/// The model part, the sha256 of the portable bytes and `key_sha` under each
/// store kind in `kinds`, for the certificate `certificate` of every sample.
fn certificate_pins(
    certificate: &str,
    kinds: &[KeyKind],
    identity: impl Fn(&Graph, &Model) -> Result<CountertermIdentity>,
) -> Result<Vec<(String, String)>> {
    let mut pins = Vec::new();
    for (name, graph, model) in samples()? {
        let (model_fp, bytes) = identity(&graph, &model)?
            .key
            .portable_bytes()
            .ok_or_else(|| eyre!("{name}: {certificate} has no portable bytes"))?;
        pins.push((
            format!("{name} {certificate} model"),
            delta_store::hex(&model_fp),
        ));
        pins.push((format!("{name} {certificate} bytes sha256"), sha(&bytes)));
        for kind in kinds {
            let (key_sha, graph_sha, key_bytes) =
                delta_store::key_sha(kind.store_kind(), &model_fp, &FIXED_CONTEXT, &bytes);
            assert_eq!(graph_sha, <[u8; 32]>::from(Sha256::digest(&bytes)));
            assert_eq!(key_sha, <[u8; 32]>::from(Sha256::digest(&key_bytes)));
            pins.push((
                format!(
                    "{name} {certificate} {kind:?} key_sha ({})",
                    kind.store_kind()
                ),
                delta_store::hex(&key_sha),
            ));
        }
    }
    Ok(pins)
}

#[test]
fn settings_json_and_debug_texts_are_pinned() {
    let _guard = ShowDefaultsGuard::new(false);
    let default = UVgenerationSettings::default();
    let production = production_shaped();
    assert_pins(&[
        (
            "default json",
            serde_json::to_string(&default).unwrap(),
            "{}",
        ),
        (
            "default debug",
            host_independent(format!("{default:?}")),
            "UVgenerationSettings { softct: true, generate_integrated: true, subtract_uv: true, final_integrand: ThreeD, add_marker: false, keep_marker: true, inner_products: true, orchestrator: HedgePoset, renormalization_prescription: RenormalizationPrescriptionSettings { log_divergent: MUV, massive_power_divergent: MUV, massless_power_divergent: MUV, overrides: [] }, vakint: VakintSettings { form_exe_path: \"form\", forcer_cache: true, python_exe_path: \"python3\", n_cores: <default>, evaluation_methods: [\"alphaloop\", \"matad\", \"fmft\"], tensor_reduction_method: FeynKit, matad: MATADSettings { expand_masters: true, susbstitute_masters: true, substitute_hpls: true, direct_numerical_substition: true }, alphaloop: AlphaLoopSettings { susbstitute_masters: true }, fmft: FMFTSettings { expand_masters: true, susbstitute_masters: true }, pysecdec: PySecDecSettings { quiet: true, relative_precision: 1e-7, min_n_evals: 10000, max_n_evals: 1000000000000, reuse_existing_output: None }, run_time_decimal_precision: 100, clean_tmp_dir: true, temporary_directory: None, normalization: \"MSbar\", additional_normalization: \"-1\", p_master_basis: Original } }",
        ),
        (
            "default pretty debug sha256",
            sha(host_independent(format!("{default:#?}"))),
            "0ac26c9e76a35fd9b58bd1b841a5277aaea15d0ce6d87b5f586fb518abe6b7da",
        ),
        (
            "production json",
            serde_json::to_string(&production).unwrap(),
            "{\"renormalization_prescription\":{\"log_divergent\":\"PolePart\",\"massive_power_divergent\":\"PolePart\",\"massless_power_divergent\":\"PolePart\",\"overrides\":[{\"ct_identifier\":{\"external_pdg_set\":[21]},\"prescription\":\"PolePart\"}]},\"vakint\":{\"evaluation_methods\":[\"rustred\",\"forcer\"],\"matad\":{\"substitute_hpls\":false,\"direct_numerical_substition\":false},\"run_time_decimal_precision\":100,\"normalization\":\"FMFTandMATAD\",\"additional_normalization\":\"1\"}}",
        ),
        (
            "production debug",
            host_independent(format!("{production:?}")),
            "UVgenerationSettings { softct: true, generate_integrated: true, subtract_uv: true, final_integrand: ThreeD, add_marker: false, keep_marker: true, inner_products: true, orchestrator: HedgePoset, renormalization_prescription: RenormalizationPrescriptionSettings { log_divergent: PolePart, massive_power_divergent: PolePart, massless_power_divergent: PolePart, overrides: [CTRenormalizationRule { ct_identifier: CTIdentifier { external_pdg_set: {21}, internal_pdg_set: None }, prescription: PolePart }] }, vakint: VakintSettings { form_exe_path: \"form\", forcer_cache: true, python_exe_path: \"python3\", n_cores: <default>, evaluation_methods: [\"rustred\", \"forcer\"], tensor_reduction_method: FeynKit, matad: MATADSettings { expand_masters: true, susbstitute_masters: true, substitute_hpls: false, direct_numerical_substition: false }, alphaloop: AlphaLoopSettings { susbstitute_masters: true }, fmft: FMFTSettings { expand_masters: true, susbstitute_masters: true }, pysecdec: PySecDecSettings { quiet: true, relative_precision: 1e-7, min_n_evals: 10000, max_n_evals: 1000000000000, reuse_existing_output: None }, run_time_decimal_precision: 100, clean_tmp_dir: true, temporary_directory: None, normalization: \"FMFTandMATAD\", additional_normalization: \"1\", p_master_basis: Original } }",
        ),
        (
            "production pretty debug sha256",
            sha(host_independent(format!("{production:#?}"))),
            "f48ef0b44e2d0c4ce77ba7421b1ed4924408622112d8304ac510508546c4eea2",
        ),
    ]);
}

/// The insertion certificate (`for_insertion`), the one the two insertion
/// kinds key on, under every store kind.
#[test]
fn insertion_certificate_bytes_and_store_keys_are_pinned() -> Result<()> {
    test_initialise()?;
    let pins = certificate_pins("for_insertion", &KINDS, |graph, model| {
        CountertermIdentity::for_insertion(graph, &support(graph), model)
    })?;
    assert_named_pins(&pins, &PINNED_INSERTION);
    Ok(())
}

/// The graph certificate (`for_graph_key`), the one an R* child Δ keys on
/// under `GAMMALOOP_DELTA_KEY=graph`, under its store kind.
#[test]
fn graph_certificate_bytes_and_store_keys_are_pinned() -> Result<()> {
    test_initialise()?;
    let pins = certificate_pins(
        "for_graph_key",
        &[KeyKind::RstarChildDelta],
        graph_certificate,
    )?;
    assert_named_pins(&pins, &PINNED_GRAPH_KEY);
    Ok(())
}

/// The certificate, key variant and graph-certificate flag of each key kind
/// in this process's `GAMMALOOP_DELTA_KEY` mode; a line `KEY_KINDS mode=..`
/// on stdout says which mode was checked.
#[test]
fn key_kinds_take_their_certificates_in_this_process() -> Result<()> {
    test_initialise()?;
    let mode = delta_key::mode();
    for (name, graph, model) in samples()? {
        let support = support(&graph);
        let legacy = CountertermIdentity::new(&graph, &support, &model)?;
        let insertion = CountertermIdentity::for_insertion(&graph, &support, &model)?;
        let graph_key = graph_certificate(&graph, &model)?;
        for kind in KINDS {
            let (identity, key, uses_graph_key) = CountertermCache::identity_and_key(
                &graph,
                &support,
                &model,
                "settings".to_owned(),
                kind,
            )?;
            let (expected, legacy_variant, expected_flag) = match kind {
                KeyKind::RstarChildDelta if mode == DeltaKeyMode::Graph => {
                    (&graph_key, false, true)
                }
                KeyKind::Standard | KeyKind::RstarChildDelta => (&legacy, true, false),
                KeyKind::BareInsertion | KeyKind::RenormalizedInsertion => {
                    (&insertion, false, false)
                }
                KeyKind::BmhvChildDelta(_) => unreachable!("not one of the existing kinds"),
            };
            let (key_graph, settings, is_legacy) = match &key {
                Key::Legacy { graph, settings } => (graph, settings, true),
                Key::Graph { graph, settings } => (graph, settings, false),
            };
            let what = format!("{name} {kind:?} in {mode:?} mode");
            assert_eq!(is_legacy, legacy_variant, "{what}: key variant");
            assert_eq!(uses_graph_key, expected_flag, "{what}: graph-key flag");
            assert_eq!(settings, "settings", "{what}: settings text");
            assert!(identity.key == expected.key, "{what}: certificate");
            assert!(*key_graph == expected.key, "{what}: key certificate");
            assert_eq!(
                key_graph.portable_bytes(),
                expected.key.portable_bytes(),
                "{what}: portable bytes"
            );
        }
    }
    println!("KEY_KINDS mode={mode:?}");
    Ok(())
}

/// [`key_kinds_take_their_certificates_in_this_process`] in a process of each
/// `GAMMALOOP_DELTA_KEY` mode.
#[test]
fn key_kinds_take_their_certificates_in_both_key_modes() -> Result<()> {
    for (value, mode) in [("legacy", "Legacy"), ("graph", "Graph")] {
        let output = std::process::Command::new(std::env::current_exe()?)
            .env("GAMMALOOP_DELTA_KEY", value)
            .args([
                "--exact",
                "uv::counterterm_cache::pin_tests::key_kinds_take_their_certificates_in_this_process",
                "--nocapture",
            ])
            .output()?;
        let stdout = String::from_utf8_lossy(&output.stdout);
        assert!(
            output.status.success(),
            "GAMMALOOP_DELTA_KEY={value}:\n{stdout}\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(
            stdout
                .lines()
                .any(|line| line == format!("KEY_KINDS mode={mode}")),
            "GAMMALOOP_DELTA_KEY={value}: the check did not run:\n{stdout}"
        );
    }
    Ok(())
}

#[test]
fn model_fingerprints_are_pinned() -> Result<()> {
    test_initialise()?;
    let qcd = Model::from_json(include_str!("rstar/testdata/background_qcd.json"))
        .map_err(|error| eyre!("{error}"))?;
    assert_pins(&[
        (
            "scalars (assets/models/json)",
            load_generic_model("scalars").fingerprint().to_string(),
            "00251b7c87aa6f58d0bca3bb92cad1e7b146a044991edad8151d6bf7f331dedf",
        ),
        (
            "sm (assets/models/json)",
            load_generic_model("sm").fingerprint().to_string(),
            "e204916461b534266ce0c4bd3d0f677dce243f7d5e5b9a6080413ba8655f1064",
        ),
        (
            "background_qcd (uv/rstar/testdata)",
            qcd.fingerprint().to_string(),
            "485356212baf5a51e02e76a025b4c6c0d8a95911005e8adfe70d65de2c4b2e7b",
        ),
        (
            "built-in Model::qcd",
            Model::qcd().fingerprint().to_string(),
            "1b0c8ca6724548663218628f38ad8870d47d677e8880bd15c5a37606931e8f7b",
        ),
        (
            "built-in Model::standard_model",
            Model::standard_model().fingerprint().to_string(),
            "31622bd4a08bc2e246b63bc2f46c8d662a6205abeb731c235659e8e34bb964a1",
        ),
    ]);
    Ok(())
}

const PINNED_INSERTION: [(&str, &str); 24] = [
    (
        "bubble for_insertion model",
        "00251b7c87aa6f58d0bca3bb92cad1e7b146a044991edad8151d6bf7f331dedf",
    ),
    (
        "bubble for_insertion bytes sha256",
        "2cedbd0b33ac23c857fc0183a4ee951a1a3fb51967e57f503846e97d41f8b73c",
    ),
    (
        "bubble for_insertion Standard key_sha (rstar-child-delta)",
        "b587489e3dd96505a153c39a61ecbc27b927119b67ff54281d8a0b152c86c97f",
    ),
    (
        "bubble for_insertion RstarChildDelta key_sha (rstar-child-delta)",
        "b587489e3dd96505a153c39a61ecbc27b927119b67ff54281d8a0b152c86c97f",
    ),
    (
        "bubble for_insertion BareInsertion key_sha (bare-sigma)",
        "486e03e6a66e8c74ff3faa78c832d8fa1681640384b9ded2d4fe34fbdf818061",
    ),
    (
        "bubble for_insertion RenormalizedInsertion key_sha (renormalized-sigma)",
        "df8645e322ef881237801f8148b1e9dfb430b122791ea429a3b956f768da889f",
    ),
    (
        "ported bubble for_insertion model",
        "00251b7c87aa6f58d0bca3bb92cad1e7b146a044991edad8151d6bf7f331dedf",
    ),
    (
        "ported bubble for_insertion bytes sha256",
        "022c5c56c202b82989962ea1e19106755f0e2a3860f2791e13027e4b6873c6a5",
    ),
    (
        "ported bubble for_insertion Standard key_sha (rstar-child-delta)",
        "7f9e200a372ecb24e6c70def55f415c67294938effd88c4ba16f925abadbfa2c",
    ),
    (
        "ported bubble for_insertion RstarChildDelta key_sha (rstar-child-delta)",
        "7f9e200a372ecb24e6c70def55f415c67294938effd88c4ba16f925abadbfa2c",
    ),
    (
        "ported bubble for_insertion BareInsertion key_sha (bare-sigma)",
        "24d05781c4e9e607374fbbcf34f6165ae87622b5919afdde65e6533ff76802e3",
    ),
    (
        "ported bubble for_insertion RenormalizedInsertion key_sha (renormalized-sigma)",
        "e4eab297ec137215c0f3ed9f2cc2b079e06fc7b1fea204c379587911d6297f7b",
    ),
    (
        "sm quark triangle for_insertion model",
        "e204916461b534266ce0c4bd3d0f677dce243f7d5e5b9a6080413ba8655f1064",
    ),
    (
        "sm quark triangle for_insertion bytes sha256",
        "c5139d8cac77ca1989f783dc87936d71060e8d65b51e05b707b6925c9929eb3f",
    ),
    (
        "sm quark triangle for_insertion Standard key_sha (rstar-child-delta)",
        "888fda5fec475756181b6a73d800250110dd78faf9423aab4b4ce51ec294a344",
    ),
    (
        "sm quark triangle for_insertion RstarChildDelta key_sha (rstar-child-delta)",
        "888fda5fec475756181b6a73d800250110dd78faf9423aab4b4ce51ec294a344",
    ),
    (
        "sm quark triangle for_insertion BareInsertion key_sha (bare-sigma)",
        "71ff7c5645e80e69b030ed6c5e80d623e98edf0a921ebb4cd00c25e9cfabc44f",
    ),
    (
        "sm quark triangle for_insertion RenormalizedInsertion key_sha (renormalized-sigma)",
        "07f815f238eeb1cf9cd8185c43c0c5cec1b1526e0c1f1c4f1f0df3477a7b7df4",
    ),
    (
        "sm quark self-energy for_insertion model",
        "e204916461b534266ce0c4bd3d0f677dce243f7d5e5b9a6080413ba8655f1064",
    ),
    (
        "sm quark self-energy for_insertion bytes sha256",
        "d47904125f2248402bee44f4f21a264ad00ad20e36268823d97d137d332560b2",
    ),
    (
        "sm quark self-energy for_insertion Standard key_sha (rstar-child-delta)",
        "91a3081cda0e20d4165fea2a59f56b018c7e0204ba5c9016a050b1e02643e14d",
    ),
    (
        "sm quark self-energy for_insertion RstarChildDelta key_sha (rstar-child-delta)",
        "91a3081cda0e20d4165fea2a59f56b018c7e0204ba5c9016a050b1e02643e14d",
    ),
    (
        "sm quark self-energy for_insertion BareInsertion key_sha (bare-sigma)",
        "8ac7bb3050b5ea758a27aa6157822b50ef07e1ce300955e1612c828432a55f63",
    ),
    (
        "sm quark self-energy for_insertion RenormalizedInsertion key_sha (renormalized-sigma)",
        "9dcb4c896f7c0724d7c15421607994d245aab56420cf1cb627e7fe981d4fe423",
    ),
];

const PINNED_GRAPH_KEY: [(&str, &str); 12] = [
    (
        "bubble for_graph_key model",
        "00251b7c87aa6f58d0bca3bb92cad1e7b146a044991edad8151d6bf7f331dedf",
    ),
    (
        "bubble for_graph_key bytes sha256",
        "4cc231505263751ecedf295ebceff76ff2598f1a113791520cd7d7c3788f0640",
    ),
    (
        "bubble for_graph_key RstarChildDelta key_sha (rstar-child-delta)",
        "0004f7210e39e99af2fda97f6b1e91f44ff3ba936e871917f5efe8d9e798dc5e",
    ),
    (
        "ported bubble for_graph_key model",
        "00251b7c87aa6f58d0bca3bb92cad1e7b146a044991edad8151d6bf7f331dedf",
    ),
    (
        "ported bubble for_graph_key bytes sha256",
        "f7d631c2ed21c6dcb7a09e3506c9ae8e1c6bdd4eca3690e714c42857b189c39f",
    ),
    (
        "ported bubble for_graph_key RstarChildDelta key_sha (rstar-child-delta)",
        "137fcedfa7a8fd490a936b8edfc6dc1436e97fc2ed1c0d70e1ff6d8e014e6f25",
    ),
    (
        "sm quark triangle for_graph_key model",
        "e204916461b534266ce0c4bd3d0f677dce243f7d5e5b9a6080413ba8655f1064",
    ),
    (
        "sm quark triangle for_graph_key bytes sha256",
        "11480bfc4640a737f1ac8c613ca66a226498752faa9b6ea18a94ce4452e2d561",
    ),
    (
        "sm quark triangle for_graph_key RstarChildDelta key_sha (rstar-child-delta)",
        "d7fb1c8c5dc81635dbfcb249d44b2db90e6f2523d8bc4722544d110dc105311c",
    ),
    (
        "sm quark self-energy for_graph_key model",
        "e204916461b534266ce0c4bd3d0f677dce243f7d5e5b9a6080413ba8655f1064",
    ),
    (
        "sm quark self-energy for_graph_key bytes sha256",
        "278192c9cbd9ddb867dd2620bd097198651b47e061bf690ac88515da362aad35",
    ),
    (
        "sm quark self-energy for_graph_key RstarChildDelta key_sha (rstar-child-delta)",
        "e5b0858b7ac5fdc70d29a24b2a6e7bf74dd449887a044fa362c248785aa55445",
    ),
];
