//! The records of `gammalooprs::uv::evaluation::evaluate_forest` on the
//! report's two-loop toy and its variants (BMHV scheme, bookkeeping B*):
//! element records against the graph keys, ghost numbers, the numerator
//! record at tag zero, the reference-free child checks D2A (the root expanded
//! two orders beyond its degree) and CMC (the child's mass structure), the
//! depth convergence, open child slots, and the degree of every element.
//!
//! The toy's graphs are the DOT files of `tests/resources/uv_bmhv/toy_two_loop/`
//! (expected values and their provenance in `toy_values.json` there); the
//! variants of this file are in `tests/resources/uv_bmhv/records/` (expected
//! values and provenance in `records_values.json` there).
//!
//! Units and sign as in `uv_bmhv_toy.rs`: GammaLoop returns
//! `Z(G) = -K_f T Rbar_eta G`; the per-loop factor `c` is computed from Vakint's
//! normalisation strings; every square of an external momentum is read as the
//! Minkowski square.
//!
//! Negative controls are for a copy of the program with a planted fault:
//! `cmm` (the child's `mUV` counted soft), `massfree` (the child's
//! auxiliary-mass term dropped, its physical mass kept), `wform` (every
//! child written on the four-dimensional kinematics, `k^2 -> kbar^2 +
//! khat^2`, before insertion) or `wchild` (every ordinary proper child written
//! on these kinematics through full Dirac matrices). With `GL_RECORDS_EXPECT`
//! set to the name of the fault the tests expect the values of the faulty
//! program; without it they expect the correct ones and must fail on the
//! faulty program. The faulty copies are not part of this repository.

use std::collections::{BTreeMap, BTreeSet};

#[path = "helpers/by_value.rs"]
mod by_value;

use gammalooprs::{
    graph::{Graph, LMBext, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::{GS, W_},
    uv::{
        ApproximationType, BmhvSchemeSettings, CTRenormalizationRule,
        RenormalizationPrescriptionSettings, UVgenerationSettings, UltravioletGraph,
        UvLorentzScheme,
        evaluation::{
            ElementRecord, ForestEvaluation, ForestRequest, RecordLevel, evaluate_forest,
            evaluate_forest_with_depth,
        },
        records::ForestChecks,
        settings::{CTIdentifier, VakintSettings},
    },
};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function, symbol,
};

const MODEL: &str = include_str!("resources/uv_bmhv/toy_two_loop/toy_model.json");
const GRAPH_A: &str = include_str!("resources/uv_bmhv/toy_two_loop/graph_a.dot");
const GRAPH_C_PRIME: &str = include_str!("resources/uv_bmhv/toy_two_loop/graph_c_prime.dot");
const VALUES: &str = include_str!("resources/uv_bmhv/toy_two_loop/toy_values.json");
const MASSIVE_CHILD: &str = include_str!("resources/uv_bmhv/records/graph_a_massive_child.dot");
const TWO_MASS_CHILD: &str = include_str!("resources/uv_bmhv/records/graph_a_two_mass_child.dot");
const DISJOINT_PAIR: &str = include_str!("resources/uv_bmhv/records/disjoint_pair.dot");
const DISJOINT_PAIR_HATTED_CHILD: &str =
    include_str!("resources/uv_bmhv/records/disjoint_pair_hatted_child.dot");
const KHAT_SUNSET: &str = include_str!("resources/uv_bmhv/records/khat_sunset.dot");
const PLAIN_SUNSET: &str = include_str!("resources/uv_bmhv/records/plain_sunset.dot");
const NESTED_KHAT_THREE_LOOP: &str =
    include_str!("resources/uv_bmhv/records/nested_khat_three_loop.dot");
const P_SQUARED_ORDINARY_CHILD: &str =
    include_str!("resources/uv_bmhv/records/p_squared_bubble_ordinary_child.dot");
const RECORDS_VALUES: &str = include_str!("resources/uv_bmhv/records/records_values.json");

/// The negative control whose values the tests expect (`GL_RECORDS_EXPECT`).
fn mutation() -> Option<String> {
    std::env::var("GL_RECORDS_EXPECT").ok()
}

fn model() -> Model {
    Model::from_json(MODEL).expect("the toy model loads")
}

/// The toy model with a second massive scalar `N` (mass `MN`), so that the
/// two lines of a child carry different masses.
fn two_mass_model() -> Model {
    let mut json: serde_json::Value = serde_json::from_str(MODEL).expect("the toy model");
    let mut parameter = json["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .find(|parameter| parameter["name"] == "MM")
        .expect("the mass MM")
        .clone();
    parameter["name"] = "MN".into();
    parameter["lhacode"] = serde_json::json!([9107]);
    let mut particle = json["particles"]
        .as_array()
        .unwrap()
        .iter()
        .find(|particle| particle["name"] == "M")
        .expect("the particle M")
        .clone();
    for (key, value) in [
        ("pdg_code", serde_json::json!(9107)),
        ("name", "N".into()),
        ("antiname", "N".into()),
        ("mass", "MN".into()),
        ("texname", "N".into()),
        ("antitexname", "N".into()),
    ] {
        particle[key] = value;
    }
    let mut propagator = json["propagators"]
        .as_array()
        .unwrap()
        .iter()
        .find(|propagator| propagator["particle"] == "M")
        .expect("the propagator of M")
        .clone();
    propagator["name"] = "N_prop".into();
    propagator["particle"] = "N".into();
    propagator["denominator"] = "(P(idx(1,1)))^2-MN^2".into();
    json["parameters"].as_array_mut().unwrap().push(parameter);
    json["particles"].as_array_mut().unwrap().push(particle);
    json["propagators"].as_array_mut().unwrap().push(propagator);
    Model::from_json(&json.to_string()).expect("the two-mass toy model loads")
}

fn graph(dot: &str, model: &Model) -> Graph {
    let mut graphs: Vec<Graph> = dot
        .into_finalized_runtime_graph(model)
        .expect("the toy graph parses");
    assert_eq!(graphs.len(), 1);
    let mut graph = graphs.remove(0);
    attach_vertex_rules(&mut graph, dot, model);
    graph
}

/// GammaLoop's DOT reader drops a vertex's `int_id` when the vertex has a
/// `num` (`graph/vertex.rs`); the rule is restored as `Graph::from_feynkit`
/// sets it.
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
            vertex.vertex_rule = Some(model.vertex_rule_id(rule).expect("a rule of the toy model"));
        }
    }
}

fn ufo(name: &str) -> Symbol {
    symbol!(format!("UFO::{name}"))
}

fn eta() -> Atom {
    Atom::var(ufo("eta"))
}

fn epsilon() -> Atom {
    Atom::var(GS.dim_epsilon)
}

fn rustred() -> VakintSettings {
    VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        ..Default::default()
    }
}

/// Bookkeeping B*: BMHV with the toy model's symbols, the pole part
/// everywhere, RustRed only.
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

fn with_extra_order(order: u32) -> UVgenerationSettings {
    UVgenerationSettings {
        root_extra_taylor_order: order,
        ..bmhv()
    }
}

/// The per-loop factor `c` (see `uv_bmhv_toy.rs`): Vakint's `MSbar`
/// normalisation over its `FMFTandMATAD` normalisation at one loop and
/// `mu = 1`, `epsilon^0` coefficient, times the additional normalisation.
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
    let eps = eps.get_symbol();
    let series = (msbar / reference)
        .series(eps, Atom::Zero, 2)
        .expect("the normalisation ratio has a series");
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

/// The invariants of the toy's external momentum: full, hatted, barred squares.
fn pd2() -> Atom {
    Atom::var(symbol!("uv_bmhv_records::pd2"))
}
fn ph2() -> Atom {
    Atom::var(symbol!("uv_bmhv_records::ph2"))
}
fn pb2() -> Atom {
    Atom::var(symbol!("uv_bmhv_records::pb2"))
}

/// The value `sum eta^r eps^-k c[r,k]` of keys.
fn value_of(keys: &BTreeMap<(u32, u32), Atom>) -> Atom {
    let mut value = Atom::Zero;
    for ((r, k), coefficient) in keys {
        value += coefficient * eta().pow(*r as i64) / epsilon().pow(*k as i64);
    }
    value.expand()
}

/// A square of a momentum `head(id, mink(D))` named by its dimension.
fn square(head: Symbol, id: i64, dimension: Atom) -> Atom {
    let p = function!(head, id, Minkowski {}.to_symbolic([dimension]));
    function!(SPENSO_TAG.dot, &p, &p)
}

/// `value` with the squares of the toy's external momentum (`P(0)`, or the
/// external edge momenta `Q(0)`, `Q(1)` of an element value) replaced by
/// `pd2`, `ph2`, `pb2`.
fn with_invariants(value: &Atom) -> Atom {
    let mut value = value.clone();
    for (head, id) in [(GS.external_mom, 0), (GS.emr_mom, 0), (GS.emr_mom, 1)] {
        value = value
            .replace(square(head, id, Atom::var(GS.dim)))
            .with(pd2())
            .replace(square(head, id, Atom::var(ufo("dh"))))
            .with(ph2())
            .replace(square(head, id, Atom::num(4)))
            .with(pb2());
    }
    value.expand()
}

/// External momenta in `4 + dh` (the oracle's convention).
fn in_four_plus_dh(value: &Atom) -> Atom {
    value.replace(pd2()).with(pb2() + ph2()).expand()
}

fn k2() -> Atom {
    Atom::var(symbol!("uv_bmhv_records::k2"))
}
fn kh2() -> Atom {
    Atom::var(symbol!("uv_bmhv_records::kh2"))
}

/// A value of an `loops`-loop forest in GammaLoop's units, with its squares
/// named by [`with_invariants`] (and `k2`, `kh2`), in the oracle's units:
/// Euclidean (every Minkowski square is minus the Euclidean one), the
/// positive pole `K_f T Rbar G` of the integral with measure
/// `exp(gamma_E eps) d^dk/pi^(d/2)`. GammaLoop's value is
/// `c^loops x oracle(-p_M^2)` (the toy's quadratic keys read as Minkowski
/// squares are `-(c^loops) x oracle`, `uv_bmhv_toy.rs`); the masses keep their
/// sign.
fn to_oracle(value: &Atom, loops: i64) -> Atom {
    let c = per_loop_factor();
    let mut value = in_four_plus_dh(value);
    for square in [pb2(), ph2(), k2(), kh2()] {
        value = value.replace(square.clone()).with(-square);
    }
    (value / c.pow(loops))
        .replace(Atom::var(ufo("GC_HATDELTA1")))
        .with(c)
        .expand()
}

/// `phat -> 0`.
fn physical(value: &Atom) -> Atom {
    value.replace(ph2()).with(Atom::Zero).expand()
}

fn values_fixture(text: &str) -> serde_json::Value {
    serde_json::from_str(text).expect("a JSON fixture")
}

/// A fixture expression with the oracle's symbols bound to this file's.
fn bind(text: &str) -> Atom {
    let mut value = Atom::parse(text, "uv_records_fixture", Default::default()).unwrap();
    for (name, atom) in [
        ("eta", eta()),
        ("eps", epsilon()),
        ("pb2", pb2()),
        ("ph2", ph2()),
        ("pd2", pd2()),
        ("M2", Atom::var(GS.m_uv_vacuum).pow(2)),
        ("Me2", Atom::var(GS.m_uv_expansion).pow(2)),
        ("m2", Atom::var(ufo("MM")).pow(2)),
    ] {
        value = value
            .replace(Atom::var(symbol!(format!("uv_records_fixture::{name}"))))
            .with(atom);
    }
    value.expand()
}

fn toy_fixture(path: &[&str]) -> Atom {
    let values = values_fixture(VALUES);
    let text = path
        .iter()
        .fold(&values, |node, key| &node[*key])
        .as_str()
        .unwrap_or_else(|| panic!("toy fixture {path:?}"));
    bind(text)
}

fn records_fixture(path: &[&str]) -> Atom {
    let values = values_fixture(RECORDS_VALUES);
    let text = path
        .iter()
        .fold(&values, |node, key| &node[*key])
        .as_str()
        .unwrap_or_else(|| panic!("records fixture {path:?}"));
    bind(text)
}

fn assert_equal(actual: &Atom, expected: &Atom, what: &str) {
    let difference = (actual - expected).expand();
    assert!(
        difference.is_zero(),
        "{what}:\n  actual   {actual}\n  expected {expected}\n  difference {difference}"
    );
}

fn evaluate(
    dot: &str,
    settings: &UVgenerationSettings,
    request: ForestRequest,
) -> ForestEvaluation {
    let model = model();
    let mut graph = graph(dot, &model);
    evaluate_forest(&mut graph, &model, settings, &request)
        .unwrap_or_else(|error| panic!("evaluate_forest: {error:?}"))
}

fn elements() -> ForestRequest {
    ForestRequest {
        records: RecordLevel::Elements,
    }
}

/// The internal edge ids of a DOT graph.
fn internal_edges(dot: &str) -> Vec<usize> {
    let model = model();
    let graph = graph(dot, &model);
    let mut edges: Vec<usize> = graph
        .underlying
        .iter_edges()
        .filter(|(pair, _, _)| pair.is_paired())
        .map(|(_, edge, _)| usize::from(edge))
        .collect();
    edges.sort_unstable();
    edges
}

fn root_of(evaluation: &ForestEvaluation, internal: &[usize]) -> ElementRecord {
    evaluation
        .elements
        .iter()
        .find(|element| element.support == internal)
        .cloned()
        .unwrap_or_else(|| panic!("no root element in {:?}", evaluation.elements))
}

fn element(evaluation: &ForestEvaluation, support: &[usize]) -> ElementRecord {
    evaluation
        .elements
        .iter()
        .find(|element| element.support == support)
        .cloned()
        .unwrap_or_else(|| panic!("no element {support:?} in {:?}", evaluation.elements))
}

/// The vertex names of a support's ends in a DOT graph.
fn vertices_of(dot: &str, support: &[usize]) -> BTreeSet<String> {
    let mut vertices = BTreeSet::new();
    for line in dot.lines() {
        let line = line.trim();
        let Some(arrow) = line.find(" -> ") else {
            continue;
        };
        let Some(id_at) = line.find("[id=") else {
            continue;
        };
        let id: usize = line[id_at + 4..]
            .split(|c: char| !c.is_ascii_digit())
            .next()
            .unwrap()
            .parse()
            .unwrap();
        if support.contains(&id) {
            let target = line[arrow + 4..id_at].trim();
            vertices.insert(line[..arrow].trim().to_owned());
            vertices.insert(target.to_owned());
        }
    }
    vertices
}

/// The ghost number of a support of the toy: one iff it touches a vertex of
/// the breaking role (`V_C`, `V_HATDELTA1`), counted from the DOT text.
fn expected_ghost_number(dot: &str, support: &[usize]) -> u8 {
    let breaking: BTreeSet<String> = dot
        .lines()
        .filter(|line| {
            !line.contains("->")
                && (line.contains("int_id=\"V_C\"") || line.contains("int_id=\"V_HATDELTA1\""))
        })
        .map(|line| line.trim().split(' ').next().unwrap().to_owned())
        .collect();
    u8::from(!vertices_of(dot, support).is_disjoint(&breaking))
}

/// (i) Graph (a) and (c'): the whole graph's element value with the graph's
/// factors (all `1` in the DOT files) reproduces the graph keys, before and
/// after the mass identification; the toy's child in place equals the
/// oracle's child at `M_exp = M_vac`; every element has the ghost number of
/// its vertices.
#[test]
fn records_toy_elements_reproduce_the_graph_keys() {
    test_initialise().unwrap();
    for (name, dot) in [("graph (a)", GRAPH_A), ("graph (c')", GRAPH_C_PRIME)] {
        let model = model();
        let mut toy = graph(dot, &model);
        let evaluation = evaluate_forest(&mut toy, &model, &bmhv(), &elements())
            .unwrap_or_else(|error| panic!("evaluate_forest: {error:?}"));
        let internal = internal_edges(dot);
        let root = root_of(&evaluation, &internal);
        // The graph's projector, numerator prefactor and overall factor (all
        // `1` in the DOT files), and the forest assembly's replacement of the
        // edge momenta by the external and loop momenta.
        let factor =
            &toy.global_prefactor.projector * &toy.global_prefactor.num * &toy.overall_factor;
        assert_eq!(factor.expand(), Atom::one(), "{name}: the toy's factors");
        let replacements = toy.integrand_replacement(
            &toy.full_filter(),
            &toy.loop_momentum_basis,
            &[Atom::var(W_.x___)],
        );
        let assembled = |value: &Atom| {
            with_invariants(&(value * &factor).replace_multiple(&replacements).expand())
        };
        let root_value = root.value.as_ref().expect("the root is subtracted");
        assert_equal(
            &assembled(&value_of(root_value)),
            &with_invariants(&value_of(&evaluation.keys)),
            &format!("{name}: the whole graph's element value with its factors and the keys"),
        );
        let before = evaluation
            .keys_before_mass_identification
            .as_ref()
            .expect("keys before the mass identification");
        assert_equal(
            &with_invariants(&value_of(before)),
            &assembled(&value_of(
                root.value_before_mass_identification.as_ref().unwrap(),
            )),
            &format!("{name}: keys before the identification"),
        );
        for element in &evaluation.elements {
            assert_eq!(
                element.ghost_number,
                expected_ghost_number(dot, &element.support),
                "{name}: ghost number of {element:?}"
            );
            if let Some(value) = &element.value {
                assert!(
                    ForestChecks::of_keys(value).is_clean() || element.loops > 1,
                    "{name}: one-loop element not local: {element:?}"
                );
            }
        }
        eprintln!(
            "{name}: {} elements, ghost numbers {:?}, stats {:?}",
            evaluation.elements.len(),
            evaluation
                .elements
                .iter()
                .map(|e| (e.support.clone(), e.ghost_number, e.dod, e.value.is_some()))
                .collect::<Vec<_>>(),
            evaluation.stats
        );
    }
    // The child of graph (a) in place (edges 4, 5; its external momentum is
    // the parent's loop momentum on edge 3): -c (khat^2/3 + eta k^2/6)/eps at
    // M_exp = M_vac, and its mass term eta (M_vac^2 - M_exp^2) before.
    let evaluation = evaluate(GRAPH_A, &bmhv(), elements());
    let child = element(&evaluation, &[4, 5]);
    assert_eq!(child.ghost_number, 1);
    let k = |dimension: Atom| square(GS.emr_mom, 3, dimension);
    let in_place = |value: &Atom| {
        value
            .replace(k(Atom::var(GS.dim)))
            .with(k2())
            .replace(k(Atom::var(ufo("dh"))))
            .with(kh2())
            .expand()
    };
    let child_value = to_oracle(&in_place(&value_of(child.value.as_ref().unwrap())), 1);
    let child_before = to_oracle(
        &in_place(&value_of(
            child.value_before_mass_identification.as_ref().unwrap(),
        )),
        1,
    );
    eprintln!("child value (oracle units) {child_value}\n  before identification {child_before}");
    if mutation().is_none() {
        let expected = toy_fixture(&["child"])
            .replace(Atom::var(symbol!("uv_records_fixture::k2")))
            .with(k2())
            .replace(Atom::var(symbol!("uv_records_fixture::kh2")))
            .with(kh2())
            .expand();
        let mass_term = (eta()
            * (Atom::var(GS.m_uv_vacuum).pow(2) - Atom::var(GS.m_uv_expansion).pow(2))
            / epsilon())
        .expand();
        // BY VALUE through the engine's functions: the expected value in
        // GammaLoop's units (the inverse of `to_oracle` at one loop: times
        // `c`, the Euclidean squares `k2`, `kh2` as minus the Minkowski
        // squares of the parent's momentum `Q(3)`; the masses keep their
        // sign), brought into the engine's key form by the engine.
        let c = per_loop_factor();
        let in_gammaloop_units = |oracle: &Atom| -> BTreeMap<(u32, u32), Atom> {
            let value = (&c
                * oracle
                    .replace(k2())
                    .with(-k(Atom::var(GS.dim)))
                    .replace(kh2())
                    .with(-k(Atom::var(ufo("dh")))))
            .expand();
            by_value::keys_of(&value, ufo("eta"))
        };
        let model = model();
        by_value::assert_keys(
            &bmhv(),
            &model,
            child.value.as_ref().unwrap(),
            &in_gammaloop_units(&expected),
            "the toy's child in place",
        );
        by_value::assert_keys(
            &bmhv(),
            &model,
            child.value_before_mass_identification.as_ref().unwrap(),
            &in_gammaloop_units(&(&expected + mass_term)),
            "the toy's child before the mass identification",
        );
    }
}

/// (i) A disjoint pair under the role rule of bookkeeping A (three loops:
/// a hatted breaking bubble X on one line of an outer loop and a plain bubble
/// Y on the other): X and the union X u Y are skipped (no value, ghost number
/// one), Y is subtracted (ghost number zero), the root is formed (ghost
/// number one).
#[test]
fn records_disjoint_pair_under_the_role_rule() {
    test_initialise().unwrap();
    let settings = UVgenerationSettings {
        renormalization_prescription: RenormalizationPrescriptionSettings {
            overrides: vec![CTRenormalizationRule::new(
                CTIdentifier::with_vertex_roles(["breaking"]),
                ApproximationType::Unsubtracted,
            )],
            ..bmhv().renormalization_prescription
        },
        ..bmhv()
    };
    let evaluation = evaluate(DISJOINT_PAIR, &settings, elements());
    eprintln!(
        "disjoint pair: {:?}",
        evaluation
            .elements
            .iter()
            .map(|e| (
                e.support.clone(),
                e.ghost_number,
                e.dod,
                e.prescription,
                e.value.is_some()
            ))
            .collect::<Vec<_>>()
    );
    let x = element(&evaluation, &[3, 4]);
    let y = element(&evaluation, &[7, 8]);
    let union = element(&evaluation, &[3, 4, 7, 8]);
    let root = root_of(&evaluation, &internal_edges(DISJOINT_PAIR));
    for (name, record, ghost, subtracted) in [
        ("X", &x, 1, false),
        ("Y", &y, 0, true),
        ("X u Y", &union, 1, false),
        ("root", &root, 1, true),
    ] {
        assert_eq!(record.ghost_number, ghost, "{name}: ghost number");
        assert_eq!(
            record.value.is_some(),
            subtracted,
            "{name}: value {record:?}"
        );
        if !subtracted {
            assert_eq!(
                record.prescription,
                Some(ApproximationType::Unsubtracted),
                "{name}: skipped by the rule"
            );
        }
    }
    assert!(!evaluation.keys.is_empty(), "the root is formed");
}

/// (ii) The numerator record at tag zero on the toy: every ghost-number-one
/// numerator (graph (a), its child, graph (c')) vanishes after the BMHV
/// algebra, at `eta = 0` without its hatted terms; the contact graph with the
/// remainder written "full minus barred" (`q^2 - qbar^2` for `qhat^2`) gives the
/// product of its rules as written.
///
/// That bracket sums an index of its own. Two vertices of a hand-written graph
/// must not sum one name over one space. The graph's file sums edge(3,1) over
/// `d` at `vA` and over `dh` at `vX`, which is right; `q^2 - qbar^2` with that
/// name sums it over `d` twice and is refused by name. FeynKit puts the vertex
/// into every numbered index that a vertex rule sums, so it writes no such graph
/// for two vertices, unless a model has an index without a number, which is
/// passed on as it stands. Two sums with one index inside one rule, and a vertex
/// and a line that both sum an index of the leg between them, are not excluded
/// by this.
#[test]
fn records_numerator_probe() {
    test_initialise().unwrap();
    let request = ForestRequest {
        records: RecordLevel::ElementsAndNumerators,
    };
    for (name, dot) in [("graph (a)", GRAPH_A), ("graph (c')", GRAPH_C_PRIME)] {
        let evaluation = evaluate(dot, &bmhv(), request.clone());
        assert!(!evaluation.numerators_at_tag_zero.is_empty());
        assert_eq!(evaluation.numerators_at_tag_zero[0].0, internal_edges(dot));
        for (support, numerator) in &evaluation.numerators_at_tag_zero {
            assert!(
                numerator.is_zero(),
                "{name}: the ghost-1 numerator of {support:?} at tag zero: {numerator}"
            );
        }
        if dot == GRAPH_A {
            assert!(
                evaluation
                    .numerators_at_tag_zero
                    .iter()
                    .any(|(support, _)| support == &[4, 5]),
                "the child's record"
            );
        }
    }
    let pair = |space: &str, name: &str| {
        let q = format!("Q(3,spenso::mink({space},{name}))");
        format!("{q}*{q}")
    };
    let hatted = pair("UFO::dh", "edge(3,1)");
    assert_eq!(GRAPH_C_PRIME.matches(&hatted).count(), 1);
    let full_minus_barred = |name: &str| {
        let bracket = format!("({}-{})", pair("UFO::d", name), pair("4", name));
        GRAPH_C_PRIME.replace(&hatted, &bracket)
    };
    let evaluation = evaluate(&full_minus_barred("edge(4,1)"), &bmhv(), request.clone());
    let (support, numerator) = &evaluation.numerators_at_tag_zero[0];
    eprintln!("full minus barred record: {numerator}");
    assert_eq!(support, &internal_edges(GRAPH_C_PRIME));
    let product = |a: i64, b: i64, dimension: Atom| {
        let slot = Minkowski {}.to_symbolic([dimension]);
        let (a, b) = (
            function!(GS.emr_mom, a, &slot),
            function!(GS.emr_mom, b, &slot),
        );
        function!(SPENSO_TAG.dot, &a, &b)
    };
    let full = || Atom::var(GS.dim);
    let expected = Atom::var(ufo("gX"))
        * product(1, 3, full())
        * (product(3, 3, full()) - product(3, 3, Atom::num(4)))
        / Atom::num(6);
    assert_equal(
        numerator,
        &expected,
        "the remainder written full minus barred",
    );

    let model = model();
    let mut shared = graph(&full_minus_barred("edge(3,1)"), &model);
    let refusal = match evaluate_forest(&mut shared, &model, &bmhv(), &request) {
        Ok(_) => panic!("one name for the sums of two vertices gave a value"),
        Err(error) => format!("{error:#}"),
    };
    assert!(
        refusal.contains("index name (split_product_inside): graph toy_c_prime,"),
        "not the refusal of one name for two sums: {refusal}"
    );
}

/// D2A: the keys of the root expanded two orders beyond its degree minus the
/// keys at its degree, after and before the mass identification. Both are
/// graph keys: the keys before the identification carry the assembly's
/// replacement of the edge momenta (the root's raw element value holds
/// `Q(0).Q(1)`, which the invariants `pd2`, `ph2`, `pb2` do not name).
fn d2a(dot: &str) -> (Atom, Atom) {
    let base = evaluate(dot, &with_extra_order(0), elements());
    let extra = evaluate(dot, &with_extra_order(2), elements());
    let before = |evaluation: &ForestEvaluation| {
        value_of(
            evaluation
                .keys_before_mass_identification
                .as_ref()
                .expect("keys before the mass identification"),
        )
    };
    (
        with_invariants(&(value_of(&extra.keys) - value_of(&base.keys))),
        with_invariants(&(before(&extra) - before(&base))),
    )
}

/// (iii-a) D2A on the toy: exactly zero for graph (a), (c') and their sum,
/// before and after `M_exp = M_vac`; under the mutations the values of
/// `records_values.json` (in oracle units: divided by `-(c^2)`, externals in
/// `4 + dh`).
#[test]
fn records_toy_d2a() {
    test_initialise().unwrap();
    let (a_after, a_before) = d2a(GRAPH_A);
    let (c_after, c_before) = d2a(GRAPH_C_PRIME);
    let oracle = |value: &Atom| to_oracle(value, 2);
    let a_after = oracle(&a_after);
    let a_before = oracle(&a_before);
    let sum_after = (&a_after + oracle(&c_after)).expand();
    let sum_before = (&a_before + oracle(&c_before)).expand();
    eprintln!(
        "D2A graph (a): after {a_after}\n  before {a_before}\nD2A (c'): after {}\nD2A sum after {sum_after}",
        oracle(&c_after)
    );
    match mutation().as_deref() {
        None => {
            for (name, value) in [
                ("graph (a) after", &a_after),
                ("graph (a) before", &a_before),
                ("(c') after", &oracle(&c_after)),
                ("(c') before", &oracle(&c_before)),
                ("sum after", &sum_after),
                ("sum before", &sum_before),
            ] {
                assert!(
                    value.is_zero(),
                    "D2A {name}: every key exactly zero, got {value}"
                );
            }
        }
        Some("cmm") => {
            assert_equal(
                &a_before,
                &records_fixture(&["d2a", "cmm_before_identification"]),
                "D2A under the cmm mutation, before the identification",
            );
            assert_equal(
                &a_after,
                &records_fixture(&["d2a", "cmm_after_identification"]),
                "D2A under the cmm mutation, after the identification",
            );
        }
        Some("massfree") => {
            assert_equal(
                &a_after,
                &records_fixture(&["d2a", "massfree_after_identification"]),
                "D2A with the mass-free child, after the identification",
            );
            assert_equal(
                &a_before,
                &records_fixture(&["d2a", "massfree_before_identification"]),
                "D2A with the mass-free child, before the identification",
            );
        }
        Some(_) => {}
    }
}

/// The child mass check (CMC) of one element value before the mass
/// identification: with every line of the element carrying the physical mass
/// `m` (`UFO::MM`), the value depends on the masses only through
/// `m^2 + M_vac^2 - M_exp^2`. Returns the part that does not: the value with
/// `m^2 -> u - M_vac^2 + M_exp^2`, minus itself at `M_vac = M_exp = 0`.
fn cmc_residual(value: &Atom) -> Atom {
    let u = Atom::var(symbol!("uv_bmhv_records::u"));
    let m = Atom::var(ufo("MM"));
    let mvac = Atom::var(GS.m_uv_vacuum);
    let mexp = Atom::var(GS.m_uv_expansion);
    let substituted = value
        .replace(m.pow(2))
        .with(&u - mvac.pow(2) + mexp.pow(2))
        .expand();
    assert!(
        !substituted.contains_symbol(ufo("MM")),
        "the physical mass enters only as m^2: {value}"
    );
    let at_zero = substituted
        .replace(mvac.clone())
        .with(Atom::Zero)
        .replace(mexp.clone())
        .with(Atom::Zero)
        .expand();
    (substituted - at_zero).expand()
}

/// (iii-b) CMC on graph (a) with a physical mass on both lines of the child:
/// the child's value before the identification depends on the masses only
/// through `m^2 + M_vac^2 - M_exp^2`; with the mass-free child the residual is
/// minus the dropped term, `-eta (M_vac^2 - M_exp^2)/eps` in the oracle's units
/// (`c` times that in GammaLoop's), and the graph's pole keys stay local.
#[test]
fn records_child_mass_check() {
    test_initialise().unwrap();
    let c = per_loop_factor();
    let evaluation = evaluate(MASSIVE_CHILD, &bmhv(), elements());
    let child = element(&evaluation, &[4, 5]);
    let before = value_of(child.value_before_mass_identification.as_ref().unwrap());
    assert!(
        before.contains_symbol(ufo("MM")),
        "the child carries the physical mass: {before}"
    );
    let residual = cmc_residual(&before);
    eprintln!("CMC child before identification {before}\n  residual {residual}");
    match mutation().as_deref() {
        Some("massfree") => {
            let expected = (-&c
                * eta()
                * (Atom::var(GS.m_uv_vacuum).pow(2) - Atom::var(GS.m_uv_expansion).pow(2))
                / epsilon())
            .expand();
            assert_equal(&residual, &expected, "CMC residual of the mass-free child");
        }
        _ => {
            assert!(residual.is_zero(), "CMC: residual {residual}");
            assert!(
                evaluation.checks.is_clean(),
                "C1 on the massive variant: {:?}",
                evaluation.checks
            );
        }
    }
}

/// (iii-b) CMC per line (the child mass check): the child of graph (a) with a
/// different physical mass on each line (`m_4 = MM`, `m_5 = MN`). Before the
/// identification its value depends on the masses only through
/// `m_e^2 + M_vac^2 - M_exp^2` line by line, so
/// `d/dM_vac^2 = -d/dM_exp^2 = sum_e d/dm_e^2`, and it depends on each line's
/// mass. Under the `massfree` mutation (the child's `M_exp` identified with
/// `M_vac` before its integration) the child loses its auxiliary-mass term
/// and keeps its line masses, so `d/dM_vac^2 = sum_e d/dm_e^2` fails.
#[test]
fn records_child_mass_check_per_line() {
    test_initialise().unwrap();
    let expect = mutation();
    if expect.as_deref().is_some_and(|name| name != "massfree") {
        return;
    }
    let model = two_mass_model();
    let mut graph = graph(TWO_MASS_CHILD, &model);
    let evaluation = evaluate_forest(&mut graph, &model, &bmhv(), &elements())
        .unwrap_or_else(|error| panic!("evaluate_forest: {error:?}"));
    let child = element(&evaluation, &[4, 5]);
    let before = value_of(child.value_before_mass_identification.as_ref().unwrap());
    let square = |name: &str| symbol!(format!("uv_bmhv_records::{name}"));
    let masses = [
        (ufo("MM"), square("x_m4")),
        (ufo("MN"), square("x_m5")),
        (GS.m_uv_vacuum, square("x_vac")),
        (GS.m_uv_expansion, square("x_exp")),
    ];
    let mut value = before.clone();
    for (mass, variable) in &masses {
        value = value
            .replace(Atom::var(*mass).pow(2))
            .with(Atom::var(*variable))
            .expand();
    }
    for (mass, _) in &masses {
        assert!(
            !value.contains_symbol(*mass),
            "every mass enters as its square: {before}"
        );
    }
    let derivative = |index: usize| value.derivative(masses[index].1).expand();
    let (d_m4, d_m5, d_vac, d_exp) = (derivative(0), derivative(1), derivative(2), derivative(3));
    eprintln!(
        "CMC per line: child before identification {before}\n  d/dm4^2 {d_m4}\n  d/dm5^2 {d_m5}\n  d/dMvac^2 {d_vac}\n  d/dMexp^2 {d_exp}"
    );
    let vacuum_against_expansion = (&d_vac + &d_exp).expand();
    let vacuum_against_lines = (&d_vac - &d_m4 - &d_m5).expand();
    if expect.as_deref() == Some("massfree") {
        // The patch drops the child's auxiliary-mass term and keeps its line
        // masses: the child no longer depends on M_vac or M_exp (so
        // d/dM_vac^2 = -d/dM_exp^2 = 0 holds trivially) but still on m_e^2,
        // and the per-line identity d/dM_vac^2 = sum_e d/dm_e^2 is broken.
        assert!(
            !d_m4.is_zero() && !d_m5.is_zero(),
            "the mass-free child keeps both line masses: {before}"
        );
        assert!(
            !vacuum_against_lines.is_zero(),
            "the mass-free child breaks d/dM_vac^2 = sum_e d/dm_e^2"
        );
        return;
    }
    assert!(
        !d_m4.is_zero() && !d_m5.is_zero(),
        "both line masses enter: {before}"
    );
    assert!(
        vacuum_against_expansion.is_zero(),
        "CMC: d/dM_vac^2 + d/dM_exp^2 = {vacuum_against_expansion}"
    );
    assert!(
        vacuum_against_lines.is_zero(),
        "CMC: d/dM_vac^2 - sum_e d/dm_e^2 = {vacuum_against_lines}"
    );
}

/// (iii-c) C1: no auxiliary mass, logarithm, master constant or float in a
/// pole key of graph (a), (c') and the massive variant.
#[test]
fn records_c1_on_the_toy() {
    test_initialise().unwrap();
    if mutation().is_some() {
        return;
    }
    for (name, dot) in [
        ("graph (a)", GRAPH_A),
        ("graph (c')", GRAPH_C_PRIME),
        ("massive child", MASSIVE_CHILD),
    ] {
        let evaluation = evaluate(dot, &bmhv(), ForestRequest::default());
        assert!(
            evaluation.checks.is_clean(),
            "{name}: C1 flags {:?} on {:?}",
            evaluation.checks,
            evaluation.keys
        );
    }
}

/// (iii-d) The `khat^2`-dressed massive two-loop sunset at zero external
/// momentum (`int (khat_1 + khat_2)^2 / [(k_1^2+m^2)((k_1+k_2)^2+m^2)(k_2^2+m^2)^2]`,
/// the external legs on one vertex): D2A is exactly zero and every element
/// with a mass on every line passes CMC; under the `cmm` mutation D2A is not
/// zero. The values are printed for the report (the independent computation's
/// `11 eta m^2/(24 eps) - 3 eta m^2/(4 eps^2)` and `+eta M_vac^2/eps` under the
/// mutation, in its units, are recorded, not asserted).
#[test]
fn records_khat_sunset() {
    test_initialise().unwrap();
    let c = per_loop_factor();
    let (after, before) = d2a(KHAT_SUNSET);
    let evaluation = evaluate(KHAT_SUNSET, &bmhv(), elements());
    eprintln!(
        "khat sunset keys (oracle units, / c^2): {}\n  before identification {}\n  D2A after {after}\n  D2A before {before}",
        (value_of(&evaluation.keys) / (&c * &c)).expand(),
        evaluation
            .keys_before_mass_identification
            .as_ref()
            .map(|keys| (value_of(keys) / (&c * &c)).expand().to_string())
            .unwrap_or_default()
    );
    match mutation().as_deref() {
        Some("cmm") => {
            assert!(
                !(after.is_zero() && before.is_zero()),
                "D2A is blind to the cmm mutation on the khat sunset"
            );
        }
        Some(_) => {}
        None => {
            assert!(
                after.is_zero() && before.is_zero(),
                "D2A {after} / {before}"
            );
            for element in &evaluation.elements {
                if let Some(value) = &element.value_before_mass_identification {
                    let residual = cmc_residual(&value_of(value));
                    assert!(
                        residual.is_zero(),
                        "CMC of {:?}: residual {residual}",
                        element.support
                    );
                }
            }
            assert!(evaluation.checks.is_clean(), "C1: {:?}", evaluation.checks);
        }
    }
}

/// (iii-e) Secondary checks, recorded: C9a (the physical-mass value at zero
/// momentum, free of the auxiliary masses) and C9b (the keys before the mass
/// identification through `m^2 + M_vac^2 - M_exp^2`) on the massive plain
/// sunset and the `khat^2` sunset; printed for the report, asserted only
/// without a mutation.
#[test]
fn records_secondary_checks() {
    test_initialise().unwrap();
    let c = per_loop_factor();
    for (name, dot) in [("plain sunset", PLAIN_SUNSET), ("khat sunset", KHAT_SUNSET)] {
        let evaluation = evaluate(dot, &bmhv(), elements());
        let at_zero = with_invariants(&value_of(&evaluation.keys))
            .replace(pd2())
            .with(Atom::Zero)
            .replace(ph2())
            .with(Atom::Zero)
            .replace(pb2())
            .with(Atom::Zero)
            .expand();
        let c9b = evaluation
            .keys_before_mass_identification
            .as_ref()
            .map(|keys| cmc_residual(&with_invariants(&value_of(keys))));
        eprintln!(
            "{name} [{}]: C9a value at zero momentum (/ c^2): {}\n  C9b residual: {}",
            mutation().unwrap_or_default(),
            (&at_zero / (&c * &c)).expand(),
            c9b.as_ref()
                .map(|r| r.to_string())
                .unwrap_or("not available".into())
        );
        if mutation().is_none() {
            assert!(
                !at_zero.contains_symbol(GS.m_uv_vacuum)
                    && !at_zero.contains_symbol(GS.m_uv_expansion),
                "{name}: C9a value free of the auxiliary masses"
            );
            if let Some(residual) = c9b {
                assert!(residual.is_zero(), "{name}: C9b residual {residual}");
            }
        }
    }
}

/// (iv) Depth convergence on the toy: `depth_margin = 1` gives the same pole
/// keys as `depth_margin = 0` for graph (a) and (c').
#[test]
fn records_toy_depth_convergence() {
    test_initialise().unwrap();
    if mutation().is_some() {
        return;
    }
    for (name, dot) in [("graph (a)", GRAPH_A), ("graph (c')", GRAPH_C_PRIME)] {
        let at_margin = |margin: u32| {
            let model = model();
            let mut toy = graph(dot, &model);
            evaluate_forest_with_depth(&mut toy, &model, &bmhv(), &ForestRequest::default(), margin)
                .unwrap_or_else(|error| panic!("evaluate_forest_with_depth: {error:?}"))
        };
        let zero = at_margin(0);
        let one = at_margin(1);
        let poles = |evaluation: &ForestEvaluation| {
            evaluation
                .keys
                .iter()
                .filter(|((_, k), _)| *k >= 1)
                .map(|(key, value)| (*key, value.clone()))
                .collect::<BTreeMap<_, _>>()
        };
        assert_equal(
            &value_of(&poles(&zero)),
            &value_of(&poles(&one)),
            &format!("{name}: pole keys at depth margins 0 and 1"),
        );
        eprintln!(
            "{name}: depth margin 0 {:.1} s, margin 1 {:.1} s",
            zero.stats.wall_seconds, one.stats.wall_seconds
        );
    }
}

/// (ix) Every child value keeps its open full slots: the toy's child in place
/// holds the parent's loop momentum in `mink(d)` (its `eta k^2/6`), and the
/// graph's keys are local. Under the `wform` mutation (the child written on
/// the four-dimensional kinematics, `k^2 -> kbar^2 + khat^2`, before
/// insertion) graph (a) gains a logarithm of the vacuum mass at
/// `eta^2/eps` whose coefficient at `pbar^2` is that of the independent
/// reference computation of `records_values.json`.
#[test]
fn records_children_keep_their_open_slots() {
    test_initialise().unwrap();
    let c = per_loop_factor();
    let evaluation = evaluate(GRAPH_A, &bmhv(), elements());
    let child = element(&evaluation, &[4, 5]);
    let value = value_of(child.value.as_ref().unwrap());
    let full_square = square(GS.emr_mom, 3, Atom::var(GS.dim));
    if mutation().as_deref() == Some("wform") {
        let value = to_oracle(&with_invariants(&value_of(&evaluation.keys)), 2);
        let mass = Atom::var(GS.m_uv_vacuum);
        // The coefficient of log(M^2): (M/2) d/dM, at eta^2/eps and pbar^2.
        let log_coefficient = (value.derivative(GS.m_uv_vacuum) * &mass / Atom::num(2)).expand();
        let at = (physical(&log_coefficient) * epsilon() / eta().pow(2))
            .expand()
            .replace(pb2())
            .with(Atom::one());
        let series = at
            .series(GS.dim_epsilon, Atom::Zero, 0)
            .expect("a series in epsilon");
        let mut coefficient = Atom::Zero;
        for (power, term) in series.terms() {
            if power == 0 {
                coefficient = term.replace(eta()).with(Atom::Zero).expand();
            }
        }
        let expected = records_fixture(&["wform", "log_mass_squared_at_eta2_over_eps"]);
        eprintln!(
            "wform: log(M^2) coefficient at eta^2/eps, pbar^2: {coefficient} (probe: {expected} at log p^2)"
        );
        assert!(
            !coefficient.is_zero(),
            "the child written on W leaves no logarithm"
        );
        // One sign: the logarithm comes from the one forest term in which the
        // child's pole (written on W) multiplies the parent's one-loop
        // integral, `(X)^(-eps)` with `X = p^2` in the probe's exact
        // integrals and `X = M^2` in the UV-expanded vacuum integral; every
        // other factor of that term is the same in both, so the coefficients
        // of `log p^2` and `log M^2` are equal, sign included.
        assert!(
            (&coefficient - &expected).expand().is_zero(),
            "the logarithm of the child written on W: {coefficient} against the probe {expected}"
        );
        return;
    }
    // BY VALUE (the record writes the square in building blocks): the
    // child's `eta/eps` key is `-c/6` times the full square of the parent's
    // momentum `Q(3)` in `mink(d)` (the toy's `eta k^2/6`), compared through
    // the engine's functions; a child whose record lost the hatted half of
    // the square, or wrote only its barred part, differs.
    let _ = value;
    let zero = Atom::Zero;
    by_value::assert_value(
        &bmhv(),
        &model(),
        child.value.as_ref().unwrap().get(&(1, 1)).unwrap_or(&zero),
        &(-&c / Atom::num(6) * &full_square).expand(),
        "the child holds the full square of the parent's momentum at eta/eps",
    );
    assert!(evaluation.checks.is_clean(), "{:?}", evaluation.checks);
}

/// (x) The degree of every element of the toy: the classifier's degree (with
/// the barred and hatted slots kept) equals the loop-momentum power count of
/// the support, computed here from the DOT text (four per loop, minus two per
/// line, plus each numerator momentum of a line of the support). The
/// package's degree (the generator's `dod` attributes, which also count the
/// external momenta in a vertex) is printed beside it.
#[test]
fn records_toy_degrees() {
    test_initialise().unwrap();
    if mutation().is_some() {
        return;
    }
    for (name, dot) in [
        ("graph (a)", GRAPH_A),
        ("graph (c')", GRAPH_C_PRIME),
        ("disjoint pair", DISJOINT_PAIR),
    ] {
        let model = model();
        let graph = graph(dot, &model);
        let evaluation = evaluate(dot, &bmhv(), elements());
        for element in &evaluation.elements {
            let expected = loop_power_count(dot, &element.support, element.loops);
            let mut filter = graph
                .underlying
                .empty_subgraph::<linnet::half_edge::subgraph::SuBitGraph>();
            for (pair, edge, _) in graph.underlying.iter_edges() {
                if element.support.contains(&usize::from(edge)) {
                    use linnet::half_edge::subgraph::ModifySubSet;
                    filter.add(pair);
                }
            }
            let package = graph.local_dod(&filter);
            eprintln!(
                "{name} {:?}: classifier {} / loop count {expected} / package {package}",
                element.support, element.dod
            );
            assert_eq!(
                element.dod, expected,
                "{name}: degree of {:?}",
                element.support
            );
        }
    }
}

/// Four per loop, minus two per line, plus every numerator momentum `Q(e, ..)`
/// of a vertex of the support whose edge `e` is a line of the support.
fn loop_power_count(dot: &str, support: &[usize], loops: usize) -> i32 {
    let vertices = vertices_of(dot, support);
    let mut count = 4 * loops as i32 - 2 * support.len() as i32;
    for line in dot.lines() {
        let line = line.trim();
        if line.contains("->") {
            continue;
        }
        let name = line.split(' ').next().unwrap_or_default();
        if !vertices.contains(name) {
            continue;
        }
        let Some(num) = line.find(" num=\"") else {
            continue;
        };
        let numerator = &line[num + 6..];
        let numerator = &numerator[..numerator.find('"').unwrap()];
        for (at, _) in numerator.match_indices("Q(") {
            let id: usize = numerator[at + 2..]
                .split(|c: char| !c.is_ascii_digit())
                .next()
                .unwrap()
                .parse()
                .unwrap();
            if support.contains(&id) {
                count += 1;
            }
        }
    }
    count
}

/// (viii) One timing row for the cost table (graph (a), BMHV, records at
/// every level): wall seconds of `evaluate_forest` and forest nodes.
#[test]
fn records_toy_timing_row() {
    test_initialise().unwrap();
    if mutation().is_some() {
        return;
    }
    for (label, records) in [
        ("keys", RecordLevel::None),
        ("elements", RecordLevel::Elements),
        (
            "elements and numerators",
            RecordLevel::ElementsAndNumerators,
        ),
    ] {
        let evaluation = evaluate(GRAPH_A, &bmhv(), ForestRequest { records });
        eprintln!(
            "TIMING toy graph (a) BMHV records={label}: {:.2} s (checks {:.3} s), {} forest nodes, {} elements",
            evaluation.stats.wall_seconds,
            evaluation.stats.checks_seconds,
            evaluation.stats.forest_nodes,
            evaluation.stats.elements
        );
    }
}

/// The witness C12 (no tag and no hatted object in an ordinary sector), a record and
/// never a refusal (`ForestEvaluation::c12`). The `khat^2` sunset is ordinary
/// and tagged (its keys carry `eta`): its whole graph is listed; the plain
/// sunset lists nothing; on the toy's graphs (a) and (c') every listed
/// support is ordinary and no hatted child is the whole graph (printed for
/// the report).
#[test]
fn records_c12_witness() {
    test_initialise().unwrap();
    for (name, dot) in [
        ("khat sunset", KHAT_SUNSET),
        ("plain sunset", PLAIN_SUNSET),
        ("graph (a)", GRAPH_A),
        ("graph (c')", GRAPH_C_PRIME),
    ] {
        let evaluation = evaluate(dot, &bmhv(), elements());
        let witness = &evaluation.c12;
        eprintln!(
            "C12 {name}: {witness:?}; wall {:.1} s, of which checks {:.3} s",
            evaluation.stats.wall_seconds, evaluation.stats.checks_seconds
        );
        for support in witness
            .tagged_ordinary
            .iter()
            .chain(&witness.hatted_ordinary_children)
        {
            let record = element(&evaluation, support);
            assert_eq!(record.ghost_number, 0, "{name}: {support:?} listed");
        }
        let internal = internal_edges(dot);
        for support in &witness.hatted_ordinary_children {
            assert_ne!(support, &internal, "{name}: the whole graph is not a child");
        }
        match name {
            "khat sunset" => assert!(
                witness.tagged_ordinary.contains(&internal),
                "{name}: {witness:?}"
            ),
            "plain sunset" => assert!(witness.is_clean(), "{name}: {witness:?}"),
            _ => {}
        }
    }
}

/// C12 (ii) (no hatted object in an ordinary child) in a ghost-number-one
/// parent: the disjoint pair with a `khat^2` vertex on its ordinary bubble
/// `[7, 8]` (`disjoint_pair_hatted_child.dot`; the ghost-one bubble `[3, 4]`
/// is unchanged). The ordinary child's pole atom carries a hatted object, so
/// it is listed; on the plain disjoint pair (scalar ordinary bubble) nothing
/// is listed. Every listed support is ordinary and proper.
#[test]
fn records_c12_hatted_child_in_a_ghost_one_parent() {
    test_initialise().unwrap();
    for (name, dot, expected) in [
        ("disjoint pair", DISJOINT_PAIR, Vec::<Vec<usize>>::new()),
        (
            "disjoint pair, hatted ordinary child",
            DISJOINT_PAIR_HATTED_CHILD,
            vec![vec![7, 8]],
        ),
    ] {
        let evaluation = evaluate(dot, &bmhv(), elements());
        let root = root_of(&evaluation, &internal_edges(dot));
        assert_eq!(root.ghost_number, 1, "{name}: the parent is ghost one");
        let child = element(&evaluation, &[7, 8]);
        assert_eq!(child.ghost_number, 0, "{name}: [7, 8] is ordinary");
        assert!(child.value.is_some(), "{name}: [7, 8] is subtracted");
        let hatted = &evaluation.c12.hatted_ordinary_children;
        eprintln!(
            "C12 {name}: {:?}; child [7, 8] {:?}; wall {:.1} s, of which checks {:.3} s",
            evaluation.c12,
            child.value,
            evaluation.stats.wall_seconds,
            evaluation.stats.checks_seconds
        );
        assert_eq!(hatted, &expected, "{name}");
        for support in hatted {
            let record = element(&evaluation, support);
            assert_eq!(record.ghost_number, 0, "{name}: {support:?}");
            assert_ne!(
                record.support, root.support,
                "{name}: the root is not a child"
            );
        }
    }
}

/// C12 (ii) with its negative control, a child re-written on `W`
/// (a detector that only sees hatted slots would miss it). Graph: the `p^2`
/// bubble with the breaking vertex moved off the child
/// (`p_squared_bubble_ordinary_child.dot`): a ghost-one parent whose ordinary
/// child `[4, 5]` has the pole `Q3.Q3 x (bubble)` with a full square of the
/// parent's loop momentum. In place (in `V`) the child holds no hatted
/// object and the witness is clean. With the planted fault `wchild` the
/// record of every ordinary proper child is written on `W` through full
/// Dirac matrices (`Q3.Q3 -> tr(Q3slash Q3slash)/4 = Q3bar^2 + Q3hat^2`: no
/// hatted slot and no `dh` is written), and the projecting detector lists
/// `[4, 5]` (`GL_RECORDS_EXPECT=wchild`).
#[test]
fn records_c12_child_in_place_and_on_w() {
    test_initialise().unwrap();
    let evaluation = evaluate(P_SQUARED_ORDINARY_CHILD, &bmhv(), elements());
    let root = root_of(&evaluation, &internal_edges(P_SQUARED_ORDINARY_CHILD));
    assert_eq!(root.ghost_number, 1, "the parent is ghost one");
    let child = element(&evaluation, &[4, 5]);
    assert_eq!(child.ghost_number, 0, "[4, 5] is ordinary");
    let value = child.value.as_ref().expect("[4, 5] is subtracted");
    eprintln!(
        "C12 p^2 bubble, ordinary child [4, 5]: {value:?}; witness {:?}",
        evaluation.c12
    );
    if mutation().as_deref() == Some("wchild") {
        assert_eq!(
            evaluation.c12.hatted_ordinary_children,
            vec![vec![4, 5]],
            "the child written on W is listed"
        );
        return;
    }
    assert!(evaluation.c12.is_clean(), "in place: {:?}", evaluation.c12);
    // Not vacuous, BY VALUE: the record writes the child's full square
    // `Q3.Q3` in building blocks, `Q3bar^2 + Q3hat^2`, so the written child
    // differs from its four-dimensional projection (it holds a hatted
    // building block, the clean case that a witness reading the written form
    // would list); the witness reads the child before the split and is clean.
    let model = model();
    let pole = value_of(value);
    let projected = by_value::four_dimensional(&bmhv(), &model, &pole, ufo("dh"));
    assert_eq!(
        by_value::verdict(&bmhv(), &model, &pole, &projected),
        by_value::Verdict::Different,
        "the child's pole holds a full square with a hatted part: {value:?}"
    );
}

/// The pole keys (`k >= 1`) of an evaluation as one value.
fn poles_of(evaluation: &ForestEvaluation) -> Atom {
    value_of(
        &evaluation
            .keys
            .iter()
            .filter(|((_, k), _)| *k >= 1)
            .map(|(key, value)| (*key, value.clone()))
            .collect(),
    )
}

/// (iv) and (iii-a) at three loops under B*: the `khat^2` sunset with a
/// one-loop bubble inserted on its line 2 (`nested_khat_three_loop.dot`; nested
/// children of one and two loops). The per-node BMHV depth gives the same pole
/// keys at depth margins 0, 1 and 2, C1 is clean at every margin, and D2A is
/// exactly zero before and after `M_exp = M_vac`. A depth one order lower on
/// every node with children fails here.
#[test]
fn records_three_loop_nested_khat_depth_and_d2a() {
    test_initialise().unwrap();
    let model = model();
    let c = per_loop_factor();
    let mut results = Vec::new();
    for margin in [0u32, 1, 2] {
        let mut graph = graph(NESTED_KHAT_THREE_LOOP, &model);
        let started = std::time::Instant::now();
        let evaluation =
            evaluate_forest_with_depth(&mut graph, &model, &bmhv(), &elements(), margin)
                .unwrap_or_else(|error| panic!("evaluate_forest_with_depth: {error:?}"));
        eprintln!(
            "three-loop nested khat, depth margin {margin} ({:.1} s, {} elements): poles / c^3 = {}",
            started.elapsed().as_secs_f64(),
            evaluation.elements.len(),
            (poles_of(&evaluation) / c.pow(3)).expand()
        );
        assert!(
            evaluation.checks.is_clean(),
            "C1 at margin {margin}: {:?}",
            evaluation.checks
        );
        results.push(evaluation);
    }
    assert!(!poles_of(&results[0]).is_zero(), "the graph has poles");
    for (margin, evaluation) in results.iter().enumerate().skip(1) {
        assert_equal(
            &poles_of(evaluation),
            &poles_of(&results[0]),
            &format!("three-loop nested khat: margin {margin} against margin 0"),
        );
    }
    let (after, before) = d2a(NESTED_KHAT_THREE_LOOP);
    eprintln!("three-loop nested khat D2A: after {after}; before {before}");
    assert!(after.is_zero(), "D2A after the identification: {after}");
    assert!(before.is_zero(), "D2A before the identification: {before}");
}

/// A primitive massless tadpole has no external scale. Its hatted numerator
/// leaves an evanescent pole before the two auxiliary masses are equated.
/// C12 (i) must retain it even though the identified graph keys are clean.
/// This exercises the raw-root handoff in evaluate_forest, including the
/// failure path that a check of the identified graph alone would miss.
#[test]
fn records_c12_mass_apart_root() {
    use gammalooprs::uv::records::C12Check;

    test_initialise().unwrap();
    let tagged = r#"digraph mass_apart_root {
  num = "1";
  overall_factor = "1";
  overall_factor_evaluated = "1";
  projector = "1";
  vA [int_id="V_D" dod="2" num="Q(1,spenso::mink(UFO::dh,edge(1,1)))*Q(1,spenso::mink(UFO::dh,edge(1,1)))"];
  ext0 [style=invis];
  ext0 -> vA [id=0 dir=none sink="{ufo_order:0}" dod="-2" num="1" particle="F"];
  vA -> vA [id=1 dir=none source="{ufo_order:1}" sink="{ufo_order:2}" dod="-2" lmb_id="0" num="1" particle="H"];
}"#;
    let plain = tagged.replace(
        r#"dod="2" num="Q(1,spenso::mink(UFO::dh,edge(1,1)))*Q(1,spenso::mink(UFO::dh,edge(1,1)))""#,
        r#"dod="0" num="1""#,
    );
    assert_ne!(plain, tagged);
    for (dot, has_tag) in [(plain.as_str(), false), (tagged, true)] {
        let evaluation = evaluate(dot, &bmhv(), elements());
        let internal = internal_edges(dot);
        assert_eq!(internal.len(), 1);
        let root = root_of(&evaluation, &internal);
        assert_eq!(root.ghost_number, 0);
        let witness = &evaluation.c12;
        assert!(witness.computed && witness.graph_ordinary);
        assert_eq!(witness.ordinary_children_examined, 0);
        assert!(witness.hatted_ordinary_children.is_empty());
        assert_eq!(evaluation.stats.canonical_fallbacks, 0);
        for keys in [
            root.value_before_mass_identification.as_ref().unwrap(),
            evaluation.keys_before_mass_identification.as_ref().unwrap(),
        ] {
            let tags = keys
                .iter()
                .filter(|((r, _), value)| *r > 0 && !value.is_zero())
                .map(|(key, _)| *key)
                .collect::<Vec<_>>();
            eprintln!("C12 mass-apart root, hatted={has_tag}, tags={tags:?}");
            if has_tag {
                assert_eq!(tags, [(1, 1)]);
                let coefficient = &keys[&(1, 1)];
                assert!(coefficient.contains_symbol(GS.m_uv_vacuum));
                assert!(coefficient.contains_symbol(GS.m_uv_expansion));
                assert!(
                    coefficient
                        .replace(Atom::var(GS.m_uv_expansion))
                        .with(Atom::var(GS.m_uv_vacuum))
                        .expand()
                        .is_zero()
                );
            } else {
                assert!(tags.is_empty());
                assert!(keys.get(&(0, 1)).is_some_and(|value| !value.is_zero()));
            }
        }
        for keys in [root.value.as_ref().unwrap(), &evaluation.keys] {
            assert!(
                keys.iter()
                    .all(|((r, _), value)| *r == 0 || value.is_zero())
            );
        }
        eprintln!("C12 mass-apart witness, hatted={has_tag}, {witness:?}");
        if has_tag {
            assert!(!witness.is_clean());
            assert_eq!(
                witness.tagged_ordinary.as_slice(),
                std::slice::from_ref(&internal)
            );
            assert_eq!(witness.failures.len(), 1);
            let failure = &witness.failures[0];
            assert_eq!(failure.check, C12Check::GraphTagged);
            assert_eq!(failure.support, internal);
            assert_eq!(failure.key, Some((1, 1)));
        } else {
            assert!(witness.is_clean());
            assert!(witness.failures.is_empty());
        }
    }
}
