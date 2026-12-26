//! The weighted Taylor degree of a child: GammaLoop's Taylor step scales the
//! loop momenta and the vacuum mass and expands the whole integrand to order
//! zero, leaving the external momenta already in the numerator soft. A
//! logarithmically divergent one-loop bubble multiplied by the square of its
//! external momentum `k` (`k^2 x bubble`, loop degree 0, weighted degree 2)
//! inside a two-loop graph keeps its pole `k^2/eps` in the child's element
//! record.
//!
//! The graph is the toy's graph (a) with the breaking vertex's hatted square
//! replaced by the full square of the momentum of edge 3, which enters the
//! bubble (`tests/resources/uv_bmhv/records/p_squared_bubble.dot`). The
//! expected value is expanded by hand in the test: the square times the
//! calibration bubble of `toy_values.json` (`1/eps`, unit residue). Units: the
//! child's value is `c x oracle(-k_M^2)` (`uv_bmhv_records.rs`, `to_oracle`).

#[path = "helpers/by_value.rs"]
mod by_value;

use gammalooprs::{
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::GS,
    uv::{
        ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings,
        UVgenerationSettings, UvLorentzScheme,
        evaluation::{ForestRequest, RecordLevel, evaluate_forest},
        settings::VakintSettings,
    },
};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView},
    function, symbol,
};

const MODEL: &str = include_str!("resources/uv_bmhv/toy_two_loop/toy_model.json");
const VALUES: &str = include_str!("resources/uv_bmhv/toy_two_loop/toy_values.json");
const P_SQUARED_BUBBLE: &str = include_str!("resources/uv_bmhv/records/p_squared_bubble.dot");

fn rustred() -> VakintSettings {
    VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        ..Default::default()
    }
}

/// The per-loop factor `c` of `uv_bmhv_toy.rs`.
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
    let eps_atom = parse("eps");
    let AtomView::Var(eps) = eps_atom.as_view() else {
        unreachable!()
    };
    let series = (msbar / reference)
        .series(eps.get_symbol(), Atom::Zero, 2)
        .unwrap();
    let mut leading = Atom::Zero;
    for (power, coefficient) in series.terms() {
        if power == 0 {
            leading = coefficient.clone();
        }
    }
    (leading
        * Atom::parse(
            &settings.additional_normalization,
            "vakint",
            Default::default(),
        )
        .unwrap())
    .expand()
}

fn graph(dot: &str, model: &Model) -> Graph {
    let mut graphs: Vec<Graph> = dot.into_finalized_runtime_graph(model).unwrap();
    let mut graph = graphs.remove(0);
    let mut rules = std::collections::HashMap::new();
    for line in dot.lines() {
        let line = line.trim();
        let (Some(open), Some(start)) = (line.find(" ["), line.find("int_id=\"")) else {
            continue;
        };
        if line[..open].contains("->") {
            continue;
        }
        let rest = &line[start + 8..];
        rules.insert(
            line[..open].trim().to_owned(),
            rest[..rest.find('"').unwrap()].to_owned(),
        );
    }
    for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
        if let Some(rule) = rules.get(&vertex.name.value) {
            vertex.vertex_rule = Some(model.vertex_rule_id(rule).unwrap());
        }
    }
    graph
}

#[test]
fn a_squared_external_momentum_keeps_its_pole_in_the_child() {
    test_initialise().unwrap();
    let model = Model::from_json(MODEL).unwrap();
    let mut graph = graph(P_SQUARED_BUBBLE, &model);
    let settings = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        vakint: rustred(),
        ..Default::default()
    };
    let request = ForestRequest {
        records: RecordLevel::Elements,
    };
    let evaluation = evaluate_forest(&mut graph, &model, &settings, &request).unwrap();
    let child = evaluation
        .elements
        .iter()
        .find(|element| element.support == [4, 5])
        .expect("the bubble is an element");
    assert_eq!(child.dod, 0, "loop degree of the bubble");
    let keys = child.value.as_ref().expect("the bubble is subtracted");
    let k = function!(GS.emr_mom, 3, Minkowski {}.to_symbolic([Atom::var(GS.dim)]));
    let k2 = Atom::var(symbol!("uv_taylor_degree::k2"));
    // Euclidean: k_M^2 = -k_E^2.
    let values: serde_json::Value = serde_json::from_str(VALUES).unwrap();
    let bubble = Atom::parse(
        values["calibration_bubble"].as_str().unwrap(),
        "uv_taylor_degree",
        Default::default(),
    )
    .unwrap()
    .replace(Atom::var(symbol!("uv_taylor_degree::eps")))
    .with(Atom::var(GS.dim_epsilon));
    let expected = (&k2 * bubble).expand();
    // BY VALUE through the engine's functions: the hand expansion in
    // GammaLoop's units (times the per-loop factor, the Euclidean `k2` as
    // minus the Minkowski square of the parent's momentum), brought into the
    // engine's key form by the engine (the record writes the square in
    // building blocks).
    let in_gammaloop_units = (per_loop_factor()
        * expected
            .replace(k2.clone())
            .with(-function!(SPENSO_TAG.dot, &k, &k)))
    .expand();
    by_value::assert_keys(
        &settings,
        &model,
        keys,
        &by_value::keys_of(&in_gammaloop_units, symbol!("UFO::eta")),
        "k^2 x bubble in place against the hand expansion",
    );
}
