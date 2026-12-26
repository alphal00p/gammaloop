//! The Grassmann signs of ghost-vector vertices with a declared leg order,
//! through GammaLoop's UV forest, on the gauge part of the frozen one-family
//! Standard Model (`tests/resources/uv_bmhv/ghost_signs/`: the rules of the
//! gluon, the SU(2) vectors and their ghosts copied verbatim from the frozen
//! insertion model by `make_fixture.py`, provenance in `provenance.json`).
//!
//! The model writes its ghost-vector rules with `grassmann_order` (ghost
//! before antighost) and colour `f(1,3,2)`; FeynKit reads an undeclared ghost
//! rule antighost first. A slip in either sign flips every graph whose closed
//! ghost loops hold an odd number of ghost-vector vertices: the ghost
//! triangles of the three-vector vertex at one loop, the ghost-triangle kites
//! of the two-loop self-energy. Nothing else tests that sign: the one-loop
//! three-gluon class sum stays proportional to the tree when it is wrong
//! (`7/12` instead of `2/3`), so only its value decides.
//!
//! Loop normalisation (asserted by `keys_loop_normalisation` in
//! `uv_bmhv_chiral_qed.rs`): a key is `(-1)^(L+1) K Rbar G` of the Minkowski
//! amplitude, so `key = K G` at one loop and `key = -K Rbar G` at two. With
//! the counterterm `(Z - 1) x` the tree rule cancelling the pole:
//! - three-vector vertex at one loop: `key = -(Z_1 - 1) V_3`, where `V_3` is
//!   the model's own tree rule; Feynman gauge `Z_1 - 1 = (2/3) C_A a/eps`,
//!   `a = g^2 / (16 pi^2)` (Peskin-Schroeder 16.74; with `C_A = 2` for the
//!   SU(2) vectors: `4/3`);
//! - gluon self-energy, `K Rbar G = i dZ_3 (p^2 g - p p) delta^{AB}`; pure
//!   Yang-Mills in Feynman gauge `dZ_3 = (5/3) C_A a/eps + C_A^2 a^2 (z22/eps^2
//!   + z21/eps)` with `z22 = (z11^2 - beta0 z11 + xi z11 d_xi z11)/2 = -25/12`
//!   (finiteness of the anomalous dimension, `z11 = 13/6 - xi/2`,
//!   `beta0 = 11/3`) and `z21 = -gamma_3^(2)/2 = 23/8`
//!   (`gamma_3^(2) = (-59/8 + 11/8 xi + xi^2/4) C_A^2`, Larin-Vermaseren,
//!   hep-ph/9302208), so the two-loop keys are `-25/12` at `eps^-2` and
//!   `23/8` at `eps^-1`, times `-i a^2 C_A^2 (p^2 g - p p)`.
//!
//! None of these numbers is fitted to a run.

use std::{collections::BTreeMap, sync::Arc};

#[path = "helpers/by_value.rs"]
mod by_value;

use feynkit_generator::{
    GenerationFilter, GenerationOptions, GrassmannSignMode, LorentzSpaces, NumeratorGrouping,
    Process, VertexSelector,
};
use gammalooprs::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    graph::Graph,
    initialisation::test_initialise,
    model::Model,
    utils::{GS, W_},
    uv::{
        ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings,
        UVgenerationSettings, UvLorentzScheme,
        evaluation::{ForestRequest, LaurentKeys, evaluate_forest},
        settings::VakintSettings,
    },
};
use idenso::{
    CookMode, CookSettings,
    dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings},
    tensor::{AlgebraSettings, SymbolicTensor},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function, symbol,
};

const MODEL: &str = include_str!("resources/uv_bmhv/ghost_signs/gauge_ghost_model.json");

const GLUON_RULES: [&str; 3] = ["S0_G_G_G", "S0_G_G_G_G", "S0_G_gh_G_gh_Gbar"];
const SU2_RULES: [&str; 10] = [
    "S0_W1_W2_W3",
    "S0_W1_W1_W2_W2",
    "S0_W1_W1_W3_W3",
    "S0_W2_W2_W3_W3",
    "S0_W1_gh_W2_gh_W3bar",
    "S0_W1_gh_W3_gh_W2bar",
    "S0_W2_gh_W1_gh_W3bar",
    "S0_W2_gh_W3_gh_W1bar",
    "S0_W3_gh_W1_gh_W2bar",
    "S0_W3_gh_W2_gh_W1bar",
];

/// The fixture, with the couplings of the rules in `flipped` negated (the
/// negative controls).
fn model(flipped: &[&str]) -> (Model, serde_json::Value) {
    let mut data: serde_json::Value = serde_json::from_str(MODEL).expect("the fixture is JSON");
    let negated: BTreeMap<String, String> = [("GC_1", "GC_2"), ("GC_2", "GC_1")]
        .into_iter()
        .chain([("GC_9", "GC_10"), ("GC_10", "GC_9")])
        .map(|(a, b)| (a.to_owned(), b.to_owned()))
        .collect();
    let mut found = 0;
    for rule in data["vertex_rules"].as_array_mut().unwrap() {
        if !flipped.contains(&rule["name"].as_str().unwrap()) {
            continue;
        }
        found += 1;
        for row in rule["couplings"].as_array_mut().unwrap() {
            for coupling in row.as_array_mut().unwrap() {
                let name = coupling.as_str().unwrap().to_owned();
                *coupling = serde_json::json!(negated[&name]);
            }
        }
    }
    assert_eq!(found, flipped.len(), "every flipped rule exists");
    let model = Model::from_json(&data.to_string()).expect("the fixture loads");
    (model, data)
}

fn pdg(data: &serde_json::Value, name: &str) -> i64 {
    data["particles"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == name)
        .unwrap()["pdg_code"]
        .as_i64()
        .unwrap()
}

/// One-particle-irreducible graphs of the process (all legs incoming unless
/// `outgoing`), the listed rules only, Wick signs, split spaces.
fn graphs(
    model: &Model,
    data: &serde_json::Value,
    incoming: &[&str],
    outgoing: &[&str],
    rules: &[&str],
    loops: usize,
) -> Vec<Graph> {
    let options = GenerationOptions::default()
        .with_loop_count(loops, loops)
        .unwrap()
        .allow_self_loops(true)
        .projector(Atom::num(1))
        .numerator_grouping(NumeratorGrouping::None)
        .lorentz_spaces(LorentzSpaces::Split)
        .grassmann_signs(GrassmannSignMode::Wick)
        .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
        .with_graph_filter(GenerationFilter::VertexAllow(
            rules
                .iter()
                .map(|name| VertexSelector::Name((*name).into()))
                .collect(),
        ))
        .threads(1);
    Process::new(
        incoming.iter().map(|name| pdg(data, name)),
        outgoing.iter().map(|name| pdg(data, name)),
    )
    .generate_diagrams(Arc::new(model.clone()), &options)
    .expect("generation")
    .diagrams
    .into_iter()
    .map(|diagram| diagram.to_gamma_loop_graph(None, true).expect("a graph"))
    .collect()
}

fn settings(bmhv: bool) -> UVgenerationSettings {
    let prescription = RenormalizationPrescriptionSettings {
        log_divergent: ApproximationType::PolePart,
        massive_power_divergent: ApproximationType::PolePart,
        massless_power_divergent: ApproximationType::PolePart,
        ..Default::default()
    };
    let vakint = VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        ..Default::default()
    };
    UVgenerationSettings {
        lorentz_scheme: if bmhv {
            UvLorentzScheme::Bmhv(BmhvSchemeSettings::default())
        } else {
            UvLorentzScheme::default()
        },
        renormalization_prescription: prescription,
        vakint,
        ..Default::default()
    }
}

fn keys(graph: &Graph, model: &Model, bmhv: bool) -> LaurentKeys {
    let mut graph = graph.clone();
    let evaluation = evaluate_forest(
        &mut graph,
        model,
        &settings(bmhv),
        &ForestRequest::default(),
    )
    .unwrap_or_else(|error| panic!("the forest refused a graph: {error:?}"));
    for (key, value) in &evaluation.keys {
        assert!(
            key.0 == 0 || canonical(value).is_zero(),
            "a tagged key {key:?} on a pure-gauge graph"
        );
    }
    evaluation.keys
}

fn ufo(name: &str) -> Symbol {
    symbol!(format!("UFO::{name}"))
}

/// Idenso's canonical form (as in the gluon and slice tests).
fn canonical(value: &Atom) -> Atom {
    let spaces = BmhvSpaces::new(GS.dim, ufo("dh")).unwrap();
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

/// Generator factor heads by their values, couplings by their expressions.
fn with_values(value: &Atom, data: &serde_json::Value) -> Atom {
    let mut value = value.clone();
    for head in [
        "AutG",
        "ExternalFermionOrderingSign",
        "InternalFermionLoopSign",
        "GrassmannSign",
    ] {
        value = value
            .replace(function!(
                symbol!(format!("feynkit_generator_factor::{head}")),
                W_.x_
            ))
            .with(W_.x_);
    }
    for coupling in data["couplings"].as_array().unwrap() {
        let expression = Atom::parse(
            coupling["expression"].as_str().unwrap(),
            "UFO",
            Default::default(),
        )
        .unwrap();
        value = value
            .replace(Atom::var(ufo(coupling["name"].as_str().unwrap())))
            .with(expression);
    }
    value.expand()
}

/// A factor of a tensor structure, by external leg labels.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
enum Item {
    /// External momentum `P(n)` with the Lorentz index of leg `j`.
    Momentum(i64, i64),
    /// `P(n)^2`.
    Square(i64),
    /// Lorentz metric between legs.
    Metric(i64, i64),
    /// Colour delta between legs.
    Delta(i64, i64),
    /// Structure constant over legs, sorted (the sign goes to the coefficient).
    F(i64, i64, i64),
}

fn number(view: AtomView<'_>) -> i64 {
    view.to_owned()
        .to_string()
        .parse()
        .expect("an integer label")
}

/// The leg of `mink(d, hedge(j, 1))` or `coad(8, hedge(j, 1))`, with the
/// representation's name; `None` for a summed dummy.
fn leg(view: AtomView<'_>) -> Option<(String, i64)> {
    let AtomView::Fun(rep) = view else {
        panic!("not a slot: {view}")
    };
    let index = rep.iter().nth(1).unwrap();
    match index {
        AtomView::Fun(hedge) if hedge.get_symbol().get_stripped_name() == "hedge" => Some((
            rep.get_symbol().get_stripped_name().to_string(),
            number(hedge.iter().next().unwrap()),
        )),
        _ => None,
    }
}

fn is_coefficient(view: AtomView<'_>) -> bool {
    match view {
        AtomView::Num(_) | AtomView::Var(_) => true,
        AtomView::Pow(power) => is_coefficient(power.get_base()),
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            matches!(symbol.get_stripped_name(), "cas" | "coad")
        }
        AtomView::Mul(product) => product.iter().all(is_coefficient),
        AtomView::Add(sum) => sum.iter().all(is_coefficient),
    }
}

/// Structure factor -> items and a sign.
fn items(view: AtomView<'_>, out: &mut Vec<Item>) -> i64 {
    if let AtomView::Pow(power) = view {
        let (base, exponent) = power.get_base_exp();
        assert_eq!(number(exponent), 2, "a power in a structure: {view}");
        let AtomView::Fun(momentum) = base else {
            panic!("{view}")
        };
        out.push(Item::Square(number(momentum.iter().next().unwrap())));
        return 1;
    }
    let AtomView::Fun(function) = view else {
        panic!("a structure factor that is not a function: {view}")
    };
    let arguments: Vec<AtomView<'_>> = function.iter().collect();
    let symbol = function.get_symbol();
    match symbol.get_stripped_name() {
        "P" => {
            let (_, j) = leg(arguments[1]).expect("an external index");
            out.push(Item::Momentum(number(arguments[0]), j));
            1
        }
        "g" => {
            let (rep, a) = leg(arguments[0]).expect("an external index");
            let (_, b) = leg(arguments[1]).expect("an external index");
            let (a, b) = (a.min(b), a.max(b));
            out.push(if rep == "mink" {
                Item::Metric(a, b)
            } else {
                Item::Delta(a, b)
            });
            1
        }
        "f" => {
            let legs: Vec<i64> = arguments.iter().map(|a| leg(*a).unwrap().1).collect();
            let mut sorted = legs.clone();
            sorted.sort_unstable();
            let inversions = (0..3)
                .flat_map(|i| (i + 1..3).map(move |j| (i, j)))
                .filter(|(i, j)| legs[*i] > legs[*j])
                .count();
            out.push(Item::F(sorted[0], sorted[1], sorted[2]));
            if inversions % 2 == 0 { 1 } else { -1 }
        }
        other => panic!("an unexpected structure {other} in {view}"),
    }
}

/// A canonical, valued key as structure -> coefficient.
fn structures(value: &Atom) -> BTreeMap<Vec<Item>, Atom> {
    let mut out: BTreeMap<Vec<Item>, Atom> = BTreeMap::new();
    let terms: Vec<Atom> = match value.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect(),
        _ if value.is_zero() => vec![],
        _ => vec![value.clone()],
    };
    for term in terms {
        let factors: Vec<Atom> = match term.as_view() {
            AtomView::Mul(product) => product.iter().map(|f| f.to_owned()).collect(),
            _ => vec![term.clone()],
        };
        let mut coefficient = Atom::num(1);
        let mut structure = Vec::new();
        for factor in factors {
            if is_coefficient(factor.as_view()) {
                coefficient *= factor;
            } else {
                coefficient *= Atom::num(items(factor.as_view(), &mut structure));
            }
        }
        structure.sort();
        let entry = out.entry(structure).or_insert(Atom::Zero);
        *entry = (&*entry + coefficient).expand();
    }
    out.retain(|_, c| !c.is_zero());
    out
}

/// The three-vector bracket `VVV1` with all momenta incoming, `P(2) = -P(0)
/// - P(1)`, legs 0, 1, 2, times `f(0,1,2)` when `colour`.
fn bracket(colour: bool) -> BTreeMap<Vec<Item>, i64> {
    let q = |leg: i64| -> Vec<(i64, i64)> {
        match leg {
            0 => vec![(0, 1)],
            1 => vec![(1, 1)],
            _ => vec![(0, -1), (1, -1)],
        }
    };
    let mut out: BTreeMap<Vec<Item>, i64> = BTreeMap::new();
    for (a, b, c) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
        // g^{ab} (q_a - q_b)^c
        for (sign, leg) in [(1, a), (-1, b)] {
            for (n, coefficient) in q(leg) {
                let mut items = vec![Item::Momentum(n, c), Item::Metric(a.min(b), a.max(b))];
                if colour {
                    items.push(Item::F(0, 1, 2));
                }
                items.sort();
                *out.entry(items).or_insert(0) += sign * coefficient;
            }
        }
    }
    out.retain(|_, c| *c != 0);
    out
}

/// `a = coupling^2 / (16 pi^2)`.
fn loop_unit(coupling: &Atom) -> Atom {
    coupling.pow(Atom::num(2)) / (Atom::num(16) * Atom::var(GS.pi).pow(Atom::num(2)))
}

fn casimir() -> Atom {
    function!(
        symbol!("spenso::cas"),
        2,
        function!(symbol!("spenso::coad"), 8)
    )
}

/// The sum over graphs of the valued, canonical keys at `(0, poles)`.
fn class_sum(all: &[LaurentKeys], poles: u32, data: &serde_json::Value) -> Atom {
    let mut sum = Atom::Zero;
    for keys in all {
        if let Some(value) = keys.get(&(0, poles)) {
            sum += with_values(&canonical(value), data);
        }
    }
    canonical(&sum)
}

/// `Z_1 - 1` of a one-loop three-vector class, in units of `coupling^2 / (16
/// pi^2)`: `key = -(Z_1 - 1) kappa x bracket`; panics unless the sum is
/// proportional to the tree.
fn z1(all: &[LaurentKeys], data: &serde_json::Value, kappa: &Atom, colour: bool) -> Atom {
    let sum = structures(&class_sum(all, 1, data));
    let tree = bracket(colour);
    let mut ratio: Option<Atom> = None;
    for structure in sum.keys().chain(tree.keys()) {
        let coefficient = sum.get(structure).cloned().unwrap_or(Atom::Zero);
        let tree_coefficient = tree.get(structure).copied().unwrap_or(0);
        assert!(
            tree_coefficient != 0,
            "a structure outside the tree: {structure:?}"
        );
        let r = (-coefficient / (kappa * Atom::num(tree_coefficient)) / loop_unit(kappa)).expand();
        if let Some(previous) = &ratio {
            assert!(
                (&r - previous).expand().is_zero(),
                "the class sum is not proportional to the tree: {r} against {previous}; sum {sum:?}"
            );
        } else {
            ratio = Some(r);
        }
    }
    ratio.expect("a non-zero class sum")
}

fn assert_zero(value: &Atom, what: &str) {
    assert!(value.expand().is_zero(), "{what}: {}", value.expand());
}

/// The BMHV keys of a graph against its conventional keys BY VALUE through
/// the engine's functions (`helpers/by_value.rs`: the conventional value in
/// the engine's key form, the difference zero in its canonical form), key by
/// key, after the generator heads and couplings are given their values.
fn assert_scheme_equals_reference(
    scheme: &LaurentKeys,
    reference: &LaurentKeys,
    model: &Model,
    data: &serde_json::Value,
    what: &str,
) {
    let valued = |keys: &LaurentKeys| -> LaurentKeys {
        keys.iter()
            .map(|(key, value)| (*key, with_values(value, data)))
            .collect()
    };
    by_value::assert_keys(
        &settings(true),
        model,
        &valued(scheme),
        &valued(reference),
        what,
    );
}

/// `Z_1 - 1` of a one-loop three-vector class (see [`z1`]) BY VALUE: read on
/// the conventional keys (full external objects, which [`structures`]
/// parses), after every BMHV key equals its conventional key by value
/// ([`assert_scheme_equals_reference`]), so that it is the BMHV class's
/// value whatever the written form of the BMHV keys.
fn z1_by_value(
    graphs: &[Graph],
    model: &Model,
    data: &serde_json::Value,
    kappa: &Atom,
    colour: bool,
) -> Atom {
    let mut reference = Vec::new();
    for (index, graph) in graphs.iter().enumerate() {
        let (scheme, conventional) = (keys(graph, model, true), keys(graph, model, false));
        assert_scheme_equals_reference(
            &scheme,
            &conventional,
            model,
            data,
            &format!("graph {index}: BMHV against conventional"),
        );
        reference.push(conventional);
    }
    z1(&reference, data, kappa, colour)
}

fn one_loop_g_g_g(flipped: &[&str], bmhv: bool) -> Atom {
    let (model, data) = model(flipped);
    let graphs = graphs(&model, &data, &["G", "G", "G"], &[], &GLUON_RULES, 1);
    assert_eq!(
        graphs.len(),
        6,
        "gluon triangle, two ghost triangles, three bubbles"
    );
    // S0_G_G_G = f(1,3,2) [g_s (L1+L2+L3) - g_s (L4+L5+L6)] = -g_s f(1,2,3) VVV1
    if bmhv {
        return z1_by_value(&graphs, &model, &data, &(-Atom::var(ufo("g_s"))), true);
    }
    let all: Vec<LaurentKeys> = graphs.iter().map(|g| keys(g, &model, false)).collect();
    z1(&all, &data, &(-Atom::var(ufo("g_s"))), true)
}

fn one_loop_w1_w2_w3(flipped: &[&str]) -> Atom {
    let (model, data) = model(flipped);
    let graphs = graphs(&model, &data, &["W1", "W2", "W3"], &[], &SU2_RULES, 1);
    // S0_W1_W2_W3 = g [L1+L2+L3] - g [L4+L5+L6] = +g VVV1 (colour 1)
    z1_by_value(&graphs, &model, &data, &Atom::var(ufo("g")), false)
}

/// The one-loop `G G G` class of the pure-gauge rules under BMHV: `Z_1 - 1 =
/// (2/3) C_A`, every key equal to the conventional one graph by graph.
#[test]
fn one_loop_three_gluon_class_gives_z1_of_feynman_gauge() {
    test_initialise().unwrap();
    let value = one_loop_g_g_g(&[], true);
    assert_zero(
        &(&value - Atom::num((2, 3)) * casimir()),
        "Z_1 - 1 of G G G",
    );
    // Every key equal to the conventional one graph by graph: inside
    // `one_loop_g_g_g` (`z1_by_value`).
}

/// The one-loop `W1 W2 W3` class of the SU(2) gauge and ghost rules:
/// `Z_1 - 1 = (2/3) C_A = 4/3`.
#[test]
fn one_loop_three_w_class_gives_z1_of_feynman_gauge() {
    test_initialise().unwrap();
    assert_zero(
        &(one_loop_w1_w2_w3(&[]) - Atom::num((4, 3))),
        "Z_1 - 1 of W1 W2 W3",
    );
}

/// Negative controls: the ghost-vector rules with their sign flipped (the
/// gluon's one rule; all six SU(2) rules, a consistent convention slip) move
/// both classes off the Slavnov-Taylor value: the two ghost triangles change
/// sign, `Z_1 - 1` becomes `7/12 C_A` (and `7/6` for SU(2)). One SU(2) rule
/// alone breaks even the proportionality to the tree.
#[test]
fn a_flipped_ghost_vector_rule_is_seen() {
    test_initialise().unwrap();
    let gluon = one_loop_g_g_g(&["S0_G_gh_G_gh_Gbar"], true);
    assert_zero(
        &(&gluon - Atom::num((7, 12)) * casimir()),
        "flipped gluon ghost",
    );
    let su2 = one_loop_w1_w2_w3(&SU2_RULES[4..]);
    assert_zero(&(su2 - Atom::num((7, 6))), "flipped SU(2) ghosts");
}

/// The two-loop gluon self-energies of the pure-gauge rules (gluon and ghost
/// loops, 16 graphs) under BMHV: no tagged key, every key equal to the
/// conventional one graph by graph, and the class sum transverse with the
/// Feynman-gauge `Z_3` poles: `-i a^2 C_A^2 (p^2 g - p p) delta` times `-25/12`
/// at `eps^-2` and `23/8` at `eps^-1` (keys are `-K Rbar G` at two loops).
#[test]
#[ignore = "slow: 16 two-loop gluon forests in two schemes"]
fn two_loop_gluon_self_energy_is_transverse_with_the_feynman_gauge_poles() {
    test_initialise().unwrap();
    let (model, data) = model(&[]);
    let graphs = graphs(&model, &data, &["G"], &["G"], &GLUON_RULES, 2);
    assert_eq!(graphs.len(), 16);
    // Every BMHV key equal to the conventional one BY VALUE graph by graph;
    // the class sum is then read on the conventional keys (full external
    // objects, which `structures` parses), so it is the BMHV class's value
    // whatever the written form of the BMHV keys.
    let mut all = Vec::new();
    for (index, graph) in graphs.iter().enumerate() {
        let (scheme, reference) = (keys(graph, &model, true), keys(graph, &model, false));
        assert!(
            scheme.keys().all(|(r, _)| *r == 0),
            "graph {index}: a tagged key {:?}",
            scheme.keys().collect::<Vec<_>>()
        );
        assert_scheme_equals_reference(
            &scheme,
            &reference,
            &model,
            &data,
            &format!("graph {index}: BMHV against conventional"),
        );
        all.push(reference);
    }
    let g_s = Atom::var(ufo("g_s"));
    let unit = -Atom::i() * loop_unit(&g_s).pow(Atom::num(2)) * casimir().pow(Atom::num(2));
    for (poles, expected) in [(2, Atom::num((-25, 12))), (1, Atom::num((23, 8)))] {
        let sum = structures(&class_sum(&all, poles, &data));
        let transverse = vec![Item::Square(0), Item::Metric(0, 1), Item::Delta(0, 1)];
        let longitudinal = vec![
            Item::Momentum(0, 0),
            Item::Momentum(0, 1),
            Item::Delta(0, 1),
        ];
        assert_eq!(sum.len(), 2, "eps^-{poles}: structures {:?}", sum.keys());
        assert_zero(
            &(&sum[&transverse] - &expected * &unit),
            &format!("eps^-{poles}: p^2 g coefficient"),
        );
        assert_zero(
            &(&sum[&longitudinal] + &expected * &unit),
            &format!("eps^-{poles}: p p coefficient"),
        );
    }
}
