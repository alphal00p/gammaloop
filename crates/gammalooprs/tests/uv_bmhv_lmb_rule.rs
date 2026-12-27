//! The loop-momentum rule of the BMHV forest
//! (`BmhvSchemeSettings::loop_momentum_rule`, `uv::bmhv_routing`).
//!
//! The values of a forest do not depend on the loop-momentum basis of the
//! graph, only its cost does. Every graph here is evaluated in two hand
//! assignments (its DOT as committed and the same DOT with the loop momenta on
//! other lines) and with the rule, and the keys are compared as canonical
//! values (`canonical(a - b) = 0` key by key): the toy graphs (a) (the
//! external momentum through the child in the second assignment), the `eta^2`
//! graph and the hatted sunset, and the chiral-QED graph `G_SE2` (closed
//! fermion loop with `gamma5` and the hatted Delta vertex). The rule's choice
//! on the chiral-QED graphs of `uv_bmhv_chiral_qed` is pinned by its chord
//! ids, and the conventional scheme and the BMHV default keep the graph's
//! basis.
//!

use std::collections::BTreeSet;

#[path = "helpers/barred_lines.rs"]
mod barred_lines;

use barred_lines::with_barred_lines;
use gammalooprs::{
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::GS,
    uv::{
        ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings,
        UVgenerationSettings, UvLorentzScheme,
        bmhv_routing::{routing_costs, rule_basis_of},
        evaluation::{ForestRequest, LaurentKeys, RecordLevel, evaluate_forest},
        settings::VakintSettings,
    },
};
use idenso::{
    CookMode, CookSettings,
    dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings},
    tensor::{AlgebraSettings, SymbolicTensor},
};
use symbolica::{
    atom::{Atom, AtomCore},
    symbol,
};

const TOY_MODEL: &str = include_str!("resources/uv_bmhv/toy_two_loop/toy_model.json");
const GRAPH_A: &str = include_str!("resources/uv_bmhv/toy_two_loop/graph_a.dot");
const GRAPH_C_PRIME: &str = include_str!("resources/uv_bmhv/toy_two_loop/graph_c_prime.dot");
const ETA_SQUARED: &str = include_str!("resources/uv_bmhv/toy_two_loop/eta_squared.dot");
const KHAT_SUNSET: &str = include_str!("resources/uv_bmhv/records/khat_sunset.dot");
const CQED_MODEL: &str =
    include_str!("resources/uv_bmhv/chiral_qed/chiral_qed_model.json");
const G_SE1: &str = include_str!("resources/uv_bmhv/chiral_qed/g_se1.dot");
const G_SE2: &str = include_str!("resources/uv_bmhv/chiral_qed/g_se2.dot");
const F4: &str = include_str!("resources/uv_bmhv/chiral_qed/f4.dot");
const F5: &str = include_str!("resources/uv_bmhv/chiral_qed/f5.dot");

fn graph(dot: &str, model: &Model) -> Graph {
    let mut graphs: Vec<Graph> = dot
        .into_finalized_runtime_graph(model)
        .expect("the graph parses");
    assert_eq!(graphs.len(), 1);
    let mut graph = graphs.remove(0);
    attach_vertex_rules(&mut graph, dot, model);
    graph
}

/// The vertex rules named by the DOT's `int_id` (the finalized DOT does not
/// carry them).
fn attach_vertex_rules(graph: &mut Graph, dot: &str, model: &Model) {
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
        let end = rest.find('"').expect("a closed int_id");
        rules.insert(line[..open].trim().to_owned(), rest[..end].to_owned());
    }
    for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
        if let Some(rule) = rules.get(&vertex.name.value) {
            vertex.vertex_rule = Some(model.vertex_rule_id(rule).expect("a rule of the model"));
        }
    }
}

/// `dot` with its loop momenta on the edges `chords` (edge ids, in loop
/// order): every `lmb_id` attribute is removed and `lmb_id="k"` written on
/// the k-th chord.
fn with_loop_edges(dot: &str, chords: &[usize]) -> String {
    let mut lines = Vec::new();
    for line in dot.lines() {
        let mut line = line.to_owned();
        if line.contains("->") {
            for quoted in [true, false] {
                while let Some(start) = line.find(" lmb_id=") {
                    let rest = &line[start + 8..];
                    let end = if quoted && rest.starts_with('"') {
                        1 + rest[1..].find('"').expect("a closed lmb_id") + 1
                    } else {
                        rest.find(|c: char| !c.is_ascii_digit())
                            .unwrap_or(rest.len())
                    };
                    line.replace_range(start..start + 8 + end, "");
                }
            }
            for (k, chord) in chords.iter().enumerate() {
                let tag = format!("[id={chord} ");
                if let Some(at) = line.find(&tag) {
                    line.insert_str(at + tag.len(), &format!("lmb_id=\"{k}\" "));
                }
            }
        }
        lines.push(line);
    }
    let rewritten = lines.join("\n");
    assert_eq!(
        rewritten.matches("lmb_id=").count(),
        chords.len(),
        "every chord {chords:?} is an edge of the graph"
    );
    rewritten
}

fn rustred() -> VakintSettings {
    VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        ..Default::default()
    }
}

fn pole_part() -> RenormalizationPrescriptionSettings {
    RenormalizationPrescriptionSettings {
        log_divergent: ApproximationType::PolePart,
        massive_power_divergent: ApproximationType::PolePart,
        massless_power_divergent: ApproximationType::PolePart,
        ..Default::default()
    }
}

/// Bookkeeping B* (the toy's and chiral QED's settings) with the default
/// split guard; `rule` switches the loop-momentum rule on.
fn bmhv(rule: bool) -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings {
            loop_momentum_rule: rule,
            ..Default::default()
        }),
        renormalization_prescription: pole_part(),
        vakint: rustred(),
        ..Default::default()
    }
}

fn conventional() -> UVgenerationSettings {
    UVgenerationSettings {
        renormalization_prescription: pole_part(),
        vakint: rustred(),
        ..Default::default()
    }
}

fn keys(dot: &str, model: &Model, settings: &UVgenerationSettings) -> LaurentKeys {
    let mut graph = graph(dot, model);
    evaluate_forest(
        &mut graph,
        model,
        settings,
        &ForestRequest {
            records: RecordLevel::None,
        },
    )
    .unwrap_or_else(|error| panic!("evaluate_forest: {error:?}"))
    .keys
}

/// The canonical form of a value (the slice harness's `canonical`): indices cooked,
/// Idenso's algebra with the BMHV scheme, dot products, canonical dummies.
fn canonical(value: &Atom) -> Atom {
    let spaces = BmhvSpaces::new(GS.dim, symbol!("UFO::dh")).unwrap();
    let algebra = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
        epsilon: true,
        ..Default::default()
    };
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let simplified =
        SymbolicTensor::infer_indexed(cooking.try_cook(value.expand().as_view()).unwrap())
            .unwrap()
            .simplify_algebra(&algebra)
            .unwrap()
            .to_dots()
            .unwrap()
            .canonize()
            .unwrap();
    cooking.uncook(simplified.expression().as_view()).expand()
}

/// The keys of `a` and `b` are equal as values: for every key of either,
/// the canonical form of the difference is zero.
fn assert_same_values(a: &LaurentKeys, b: &LaurentKeys, what: &str) {
    assert!(!a.is_empty(), "{what}: no key");
    let all: BTreeSet<_> = a.keys().chain(b.keys()).copied().collect();
    for key in all {
        let left = a.get(&key).cloned().unwrap_or(Atom::Zero);
        let right = b.get(&key).cloned().unwrap_or(Atom::Zero);
        let difference = (&left - &right).expand();
        if difference.is_zero() {
            continue;
        }
        let canonical_difference = canonical(&difference);
        assert!(
            canonical_difference.is_zero(),
            "{what}: key {key:?} differs\n  first  {left}\n  second {right}\n  canonical difference {canonical_difference}"
        );
    }
}

/// The loop edges the rule gives the graph (`None`: the graph's own basis).
fn rule_chords(dot: &str, model: &Model, settings: &UVgenerationSettings) -> Option<Vec<usize>> {
    let graph = graph(dot, model);
    rule_basis_of(&graph, model, settings).unwrap().map(|lmb| {
        let mut chords: Vec<usize> = lmb
            .loop_edges
            .iter()
            .map(|&edge| usize::from(edge))
            .collect();
        chords.sort_unstable();
        chords
    })
}

/// One graph, two hand assignments and the rule: equal keys.
fn check_graph(
    dot: &str,
    model: &Model,
    scheme: fn(bool) -> UVgenerationSettings,
    other: &[usize],
    what: &str,
) {
    let given = keys(dot, model, &scheme(false));
    let moved = keys(&with_loop_edges(dot, other), model, &scheme(false));
    assert_same_values(
        &given,
        &moved,
        &format!("{what}: loop momenta on {other:?}"),
    );
    let rule = keys(dot, model, &scheme(true));
    assert_same_values(&given, &rule, &format!("{what}: the rule"));
}

/// Toy graph (a): the committed basis keeps the external momentum on the
/// line `vB -> vA`; on the chords `{2, 4}` it flows through the degree-2
/// child (lines 5 and 6). The contact graph (c') with its loop momentum on the
/// line that carries the external momentum, the `eta^2` graph on the chords
/// `{4, 8}` (the most expensive basis by the rule's cost) and the hatted
/// sunset on `{2, 5}`. Graph (a) and (c') are the graphs of the toy's
/// reference values (`1/72`, `-5/432`; under the Taylor step's mutation the mutated
/// values): equal keys here carry those values over to the rule.
#[test]
fn loop_momentum_assignments_give_equal_toy_values() {
    test_initialise().unwrap();
    let model = Model::from_json(TOY_MODEL).unwrap();
    check_graph(GRAPH_A, &model, bmhv, &[2, 4], "toy graph (a)");
    check_graph(GRAPH_C_PRIME, &model, bmhv, &[2], "toy graph (c')");
    check_graph(ETA_SQUARED, &model, bmhv, &[4, 8], "eta^2 graph");
    check_graph(KHAT_SUNSET, &model, bmhv, &[2, 5], "hatted sunset");
}

/// Negative control of the comparison: the keys of graph (a) against the
/// same keys with one key changed by a term that only the canonical form can
/// tell from zero (an `eta` times the `(1, 2)` key) and against the keys of
/// another graph; [`assert_same_values`] fails on both.
#[test]
fn the_comparison_sees_changed_keys() {
    test_initialise().unwrap();
    let model = Model::from_json(TOY_MODEL).unwrap();
    let given = keys(GRAPH_A, &model, &bmhv(false));
    let mut changed = given.clone();
    let key = *given.keys().next_back().unwrap();
    let eta = Atom::var(symbol!("UFO::eta"));
    let value = changed[&key].clone();
    changed.insert(key, (&value + &eta * &value).expand());
    let other = keys(GRAPH_C_PRIME, &model, &bmhv(false));
    for (what, keys) in [("changed key", &changed), ("other graph", &other)] {
        let caught = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            assert_same_values(&given, keys, what)
        }))
        .is_err();
        assert!(caught, "{what}: the comparison must fail");
    }
}

/// Chiral QED `G_SE2` (the chiral-QED tests' routing with the external momentum on the
/// line next to the Delta vertex, and the basis with both loop momenta on
/// fermion lines of the self-energy) and the rule's basis. The graph has its
/// open photon index in dimension 4.
#[test]
fn loop_momentum_assignments_give_equal_chiral_qed_values() {
    test_initialise().unwrap();
    let model = Model::from_json(CQED_MODEL).unwrap();
    check_graph(
        G_SE2,
        &model,
        |rule| with_barred_lines(bmhv(rule)),
        &[2, 3],
        "chiral QED G_SE2",
    );
}

/// The rule's choice on the chiral-QED graphs whose routing was changed
/// by hand (the two slow ones as they were first written, and as committed),
/// and on the toy graph (a); the costs of every basis are printed.
#[test]
fn loop_momentum_rule_choices() {
    test_initialise().unwrap();
    let cqed = Model::from_json(CQED_MODEL).unwrap();
    let toy = Model::from_json(TOY_MODEL).unwrap();
    let rule = bmhv(true);
    for (name, dot, model) in [
        (
            "G_SE2 first routing",
            with_loop_edges(G_SE2, &[5, 3]),
            &cqed,
        ),
        ("G_SE2", G_SE2.to_owned(), &cqed),
        ("G_SE1", G_SE1.to_owned(), &cqed),
        ("F4 photons", with_loop_edges(F4, &[7, 8]), &cqed),
        ("F4", F4.to_owned(), &cqed),
        ("F5 photons", with_loop_edges(F5, &[7, 8]), &cqed),
        ("F5", F5.to_owned(), &cqed),
        ("toy graph (a)", GRAPH_A.to_owned(), &toy),
    ] {
        let graph = graph(&dot, model);
        let roles = BTreeSet::from(["breaking".to_string()]);
        for (chords, cost) in routing_costs(&graph, model, &rule, &roles).unwrap() {
            println!("{name}: {chords:?} {cost:?}");
        }
        println!("{name}: rule {:?}", rule_chords(&dot, model, &rule));
    }
}

/// The conventional scheme and the BMHV default keep the graph's basis.
#[test]
fn loop_momentum_rule_is_off_by_default_and_bmhv_only() {
    test_initialise().unwrap();
    let model = Model::from_json(CQED_MODEL).unwrap();
    let slow = with_loop_edges(G_SE2, &[5, 3]);
    assert_eq!(rule_chords(&slow, &model, &conventional()), None);
    assert_eq!(rule_chords(&slow, &model, &bmhv(false)), None);
    assert!(rule_chords(&slow, &model, &bmhv(true)).is_some());
    let json = serde_json::to_string(&bmhv(false)).unwrap();
    assert!(!json.contains("loop_momentum_rule"), "{json}");
    let json = serde_json::to_string(&bmhv(true)).unwrap();
    assert!(json.contains("\"loop_momentum_rule\":true"), "{json}");
}

/// A run switches the rule on from its settings: the UV settings written
/// out, `"loop_momentum_rule": true` added to the BMHV scheme's entry, read
/// back; the rule then moves G_SE2's slow routing, and without the entry it
/// does not.
#[test]
fn loop_momentum_rule_is_switched_on_from_the_settings_text() {
    test_initialise().unwrap();
    let model = Model::from_json(CQED_MODEL).unwrap();
    let slow = with_loop_edges(G_SE2, &[5, 3]);
    let mut text = serde_json::to_value(bmhv(false)).unwrap();
    let off: UVgenerationSettings = serde_json::from_value(text.clone()).unwrap();
    assert_eq!(rule_chords(&slow, &model, &off), None);
    text["lorentz_scheme"]["loop_momentum_rule"] = serde_json::json!(true);
    let on: UVgenerationSettings = serde_json::from_value(text).unwrap();
    let UvLorentzScheme::Bmhv(scheme) = &on.lorentz_scheme else {
        panic!("the BMHV scheme");
    };
    assert!(scheme.loop_momentum_rule);
    assert!(rule_chords(&slow, &model, &on).is_some());
}

