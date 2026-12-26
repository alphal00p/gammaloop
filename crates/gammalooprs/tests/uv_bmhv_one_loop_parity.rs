//! One-loop parity of GammaLoop's UV forest under the BMHV scheme with the
//! one-loop extraction (`feynkit-counterterm`), for the cases whose reference
//! needs no wheel: the chiral-free Dirac words of full gamma matrices (class
//! (a) of the tag rule), which rule alpha evaluates in `4 + dh` and so tags at
//! ghost number 0.
//!
//! The parity of every one-loop graph of the one-family model with a fixture of
//! `extract_counterterm` needs the host wheel built on this line; it is not
//! part of this file.
//!
//! Each graph is a logarithmically divergent scalar triangle whose vertex
//! `v3` carries a closed word of full gammas with the loop momentum
//! (`tests/resources/uv_bmhv/one_loop_parity/`, with the values and their
//! provenance in `word_values.json`): `tr(kslash g^s kslash g_s)` and
//! `tr(kslash kslash)`. The keys are `-c` times the Minkowski pole in units
//! `i/(16 pi^2)` (`c` the per-loop factor of `uv_bmhv_toy.rs`), and the ratio
//! of the `eta/eps` key to the `1/eps` key equals the ratio `N1/N0` of the
//! extraction.

use std::collections::BTreeMap;

use gammalooprs::{
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::GS,
    uv::{
        ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings,
        UVgenerationSettings, UvLorentzScheme,
        evaluation::{ForestRequest, evaluate_forest},
        settings::VakintSettings,
    },
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView},
    symbol,
};

const MODEL: &str = include_str!("resources/uv_bmhv/one_loop_parity/word_model.json");
const VALUES: &str = include_str!("resources/uv_bmhv/one_loop_parity/word_values.json");
const WORD_A: &str = include_str!("resources/uv_bmhv/one_loop_parity/word_trace_a.dot");
const WORD_B: &str = include_str!("resources/uv_bmhv/one_loop_parity/word_trace_b.dot");

fn rustred() -> VakintSettings {
    VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        ..Default::default()
    }
}

fn bmhv() -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        vakint: rustred(),
        ..Default::default()
    }
}

/// The per-loop factor `c` of GammaLoop's vacuum integrals (as in
/// `uv_bmhv_toy.rs`).
fn per_loop_factor() -> Atom {
    let settings = rustred();
    let parse = |text: &str| Atom::parse(text, "vakint", Default::default()).unwrap();
    let bind = |atom: Atom| {
        atom.replace(parse("n_loops"))
            .with(Atom::num(1))
            .replace(parse("log_mu_sq"))
            .with(Atom::Zero)
    };
    let msbar = bind(parse(
        &vakint::LoopNormalizationFactor::MSbar.to_expression(),
    ));
    let reference = bind(parse(
        &vakint::LoopNormalizationFactor::FMFTandMATAD.to_expression(),
    ));
    let eps = parse("eps");
    let AtomView::Var(eps) = eps.as_view() else {
        unreachable!("eps is a symbol")
    };
    let series = (msbar / reference)
        .series(eps.get_symbol(), Atom::Zero, 2)
        .expect("the normalisation ratio has a series");
    let mut leading = Atom::Zero;
    for (power, coefficient) in series.terms() {
        if power == 0 {
            leading = coefficient.clone();
        }
    }
    (leading * parse(&settings.additional_normalization)).expand()
}

/// The keys of `dot`, with the vertex rule restored on every vertex (the
/// model has one rule; GammaLoop's DOT reader drops `int_id` when a vertex
/// has `num`).
fn keys(dot: &str) -> BTreeMap<(u32, u32), Atom> {
    let model = Model::from_json(MODEL).expect("the word model loads");
    let mut graphs: Vec<Graph> = dot
        .into_finalized_runtime_graph(&model)
        .expect("the triangle parses");
    let mut graph = graphs.remove(0);
    let rule = model.vertex_rule_id("V_SSS").expect("the cubic rule");
    for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
        vertex.vertex_rule = Some(rule);
    }
    evaluate_forest(&mut graph, &model, &bmhv(), &ForestRequest::default())
        .unwrap_or_else(|error| panic!("evaluate_forest: {error:?}"))
        .keys
}

fn fixture(path: &[&str]) -> Atom {
    let values: serde_json::Value = serde_json::from_str(VALUES).unwrap();
    let text = path
        .iter()
        .fold(&values, |node, key| &node[*key])
        .as_str()
        .unwrap_or_else(|| panic!("fixture value {path:?}"));
    Atom::parse(text, "uv_bmhv_fixture", Default::default())
        .unwrap()
        .replace(Atom::var(symbol!("uv_bmhv_fixture::eta")))
        .with(Atom::var(symbol!("UFO::eta")))
        .replace(Atom::var(symbol!("uv_bmhv_fixture::eps")))
        .with(Atom::var(GS.dim_epsilon))
        .expand()
}

fn check_word(name: &str, dot: &str) {
    let keys = keys(dot);
    let eta = Atom::var(symbol!("UFO::eta"));
    let mut value = Atom::Zero;
    for ((r, k), coefficient) in &keys {
        value += coefficient * eta.pow(*r as i64) / Atom::var(GS.dim_epsilon).pow(*k as i64);
    }
    let value = (value / -per_loop_factor()).expand();
    let expected = fixture(&[name]);
    let difference = (&value - &expected).expand();
    assert!(
        difference.is_zero(),
        "{name}: got {value}, expected {expected} (keys {keys:?})"
    );
    // The extraction's N1/N0: the eta/eps key over the 1/eps key.
    let ratio = (&keys[&(1, 1)] / &keys[&(0, 1)]).expand();
    let expected_ratio = fixture(&["extract_counterterm_n1_over_n0", name]);
    assert!(
        (&ratio - &expected_ratio).expand().is_zero(),
        "{name}: N1/N0 = {ratio}, the extraction's {expected_ratio}"
    );
}

/// `tr(kslash g^s kslash g_s)` with every matrix full: `-(2 + dh)(4 + dh)/eps`,
/// `N1/N0 = -3/2` (the old contraction in `d` gave no tag).
#[test]
fn bmhv_pure_full_word_with_a_contracted_pair() {
    test_initialise().unwrap();
    check_word("word_trace_a", WORD_A);
}

/// `tr(kslash kslash)`: `(4 + dh)/eps`, `N1/N0 = -1/2`.
#[test]
fn bmhv_pure_full_word_of_two_slashes() {
    test_initialise().unwrap();
    check_word("word_trace_b", WORD_B);
}
