//! The report's two-loop toy (sec:m-beyond) through GammaLoop's own UV forest
//! with the BMHV scheme (`gammalooprs::uv::evaluation::evaluate_forest`).
//!
//! The toy's graphs are DOT files with explicit numerators over a format-2
//! model of the toy (`tests/resources/uv_bmhv/toy_two_loop/`): graph (a) (two
//! loops, the breaking insertion `Delta_1` on the hatted bubble), the contact
//! graph (c') (one loop, the order-1 remainder `hatDelta1 = gX khat^2/6`),
//! the bubble's one-loop calibration and the child alone. Expected values
//! are read from `toy_values.json`, whose `provenance` key names the oracle,
//! who computed and who verified each value.
//!
//! Units and sign. GammaLoop returns `Z(G) = -K_f T Rbar_eta G` for the
//! integrand written with Minkowski squares and the propagators `1/q^2`.
//! The per-loop factor `c` is computed from Vakint's normalisation strings:
//! `MSbar` relative to `FMFTandMATAD` (the oracle's measure
//! `exp(gamma_E eps) d^dk/pi^(d/2)`), at `mu = 1`, times GammaLoop's
//! `additional_normalization`. For every toy graph the integrand's Wick
//! rotation gives `(-1)^(numerator squares + propagators)` and each key is
//! quadratic (or constant) in the external momentum, whose Minkowski square
//! is minus the Euclidean one; the product of the two signs is `+1` for
//! every graph here, so `keys = -(c^L) x oracle` with every square read as
//! the Minkowski square. The remainder's coupling `GC_HATDELTA1` carries the
//! order-1 loop factor, so it is set to `c` after the forest (couplings stay
//! symbols in the forest, as in production).
//!
//! That `c`, with the vertex's `1/6` written into the DOT graph and every graph
//! read at the order's factor, is this test's own convention. Do NOT copy it
//! into a consumer of per-graph records: there the rule for inserted couplings
//! of the records contract holds. An inserted vertex of loop order `l` carries
//! `i (16 pi^2)^-l` times its coefficient in its coupling, and every record is
//! divided by its OWN `N_L = -i^(1-L) c^L` and multiplied by `(16 pi^2)^l`;
//! mixing the two conventions gives `-29/432` for the physical sum instead of
//! `-5/432`. The rule is written in the gammaloop documentation
//! (`docs/products/gammaloop/content/dot-input.typ`, "UV counterterm records of
//! imported graphs") and pinned through the binary by
//! `records_carry_the_loop_normalisation_and_the_inserted_coupling_rule`
//! (`crates/gammaloop-api/tests/renormalize_records.rs`).
//!
//! The negative control of the gate (`mutation.diff`, the child's `mUV`
//! counted soft) runs these tests in a mutated scratch copy with
//! `GL_BMHV_EXPECT_MUTATED=1`; the tests then expect the fixture's
//! `mutated` values.

use std::collections::BTreeMap;

use gammalooprs::{
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::GS,
    uv::{
        ApproximationType, BmhvSchemeSettings, CTRenormalizationRule,
        RenormalizationPrescriptionSettings, UVgenerationSettings, UvLorentzScheme,
        evaluation::{
            ElementRecord, ForestEvaluation, ForestRequest, RecordLevel, evaluate_forest,
        },
        settings::{CTIdentifier, VakintSettings},
    },
};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    symbol,
};

#[path = "helpers/by_value.rs"]
mod by_value;

const MODEL: &str = include_str!("resources/uv_bmhv/toy_two_loop/toy_model.json");
const GRAPH_A: &str = include_str!("resources/uv_bmhv/toy_two_loop/graph_a.dot");
const GRAPH_C_PRIME: &str = include_str!("resources/uv_bmhv/toy_two_loop/graph_c_prime.dot");
const BUBBLE: &str = include_str!("resources/uv_bmhv/toy_two_loop/bubble_cal.dot");
const CHILD: &str = include_str!("resources/uv_bmhv/toy_two_loop/child.dot");
const ETA_SQUARED: &str = include_str!("resources/uv_bmhv/toy_two_loop/eta_squared.dot");
const NESTED: &str = include_str!("resources/uv_bmhv/toy_two_loop/nested_child.dot");
const VALUES: &str = include_str!("resources/uv_bmhv/toy_two_loop/toy_values.json");

fn expect_mutated() -> bool {
    std::env::var_os("GL_BMHV_EXPECT_MUTATED").is_some()
}

fn model() -> Model {
    Model::from_json(MODEL).expect("the toy model loads")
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

/// GammaLoop's DOT reader keeps a vertex's explicit `num` and then drops its
/// `int_id` (`graph/vertex.rs`); FeynKit's diagrams, the production route of
/// the package (`Graph::from_feynkit`), carry both. The toy's graphs are DOT
/// files with explicit numerators, so the vertex rule named by each vertex's
/// `int_id` is restored here, as `Graph::from_feynkit` would set it.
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

/// Bookkeeping B*: the BMHV scheme with the symbols of the toy model's
/// `regularization` block, the pole part everywhere, RustRed only.
fn bmhv() -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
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

/// The per-loop factor `c`: Vakint's `MSbar` normalisation divided by its
/// `FMFTandMATAD` normalisation (the oracle's measure) at one loop and
/// `mu = 1`, its `epsilon^0` coefficient (the ratio is `i/(16 pi^2)` exactly), times
/// GammaLoop's additional normalisation.
fn per_loop_factor(settings: &VakintSettings) -> Atom {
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
    let epsilon = parse("eps");
    let AtomView::Var(epsilon) = epsilon.as_view() else {
        unreachable!()
    };
    let epsilon = epsilon.get_symbol();
    let series = (msbar / reference)
        .series(epsilon, Atom::Zero, 2)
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

/// The invariants of the external momentum: full, hatted and barred squares.
struct Invariants {
    full: Atom,
    hat: Atom,
    bar: Atom,
}

fn invariants() -> Invariants {
    Invariants {
        full: Atom::var(symbol!("uv_bmhv_toy::pd2")),
        hat: Atom::var(symbol!("uv_bmhv_toy::ph2")),
        bar: Atom::var(symbol!("uv_bmhv_toy::pb2")),
    }
}

/// `Z(G)` from the keys, with the squares of the external momentum `P(0)`
/// (Minkowski) replaced by the symbols of [`invariants`].
fn assemble(keys: &BTreeMap<(u32, u32), Atom>) -> Atom {
    let epsilon = Atom::var(GS.dim_epsilon);
    let mut value = Atom::Zero;
    for ((r, k), coefficient) in keys {
        value += coefficient * eta().pow(*r as i64) / epsilon.pow(*k as i64);
    }
    let square = |dimension: Atom| {
        let p = symbolica::function!(GS.external_mom, 0, Minkowski {}.to_symbolic([dimension]));
        symbolica::function!(SPENSO_TAG.dot, &p, &p)
    };
    let names = invariants();
    value
        .replace(square(Atom::var(GS.dim)))
        .with(names.full)
        .replace(square(Atom::var(ufo("dh"))))
        .with(names.hat)
        .replace(square(Atom::num(4)))
        .with(names.bar)
        .expand()
}

/// A fixture value with its symbols bound.
fn fixture(path: &[&str]) -> Atom {
    let values: serde_json::Value = serde_json::from_str(VALUES).unwrap();
    let text = path
        .iter()
        .fold(&values, |node, key| &node[*key])
        .as_str()
        .unwrap_or_else(|| panic!("fixture value {path:?}"));
    let names = invariants();
    let mut value = Atom::parse(text, "uv_bmhv_fixture", Default::default()).unwrap();
    for (name, atom) in [
        ("eta", eta()),
        ("eps", Atom::var(GS.dim_epsilon)),
        ("pb2", names.bar.clone()),
        ("ph2", names.hat.clone()),
        ("k2", names.full.clone()),
        ("kh2", names.hat.clone()),
    ] {
        value = value
            .replace(Atom::var(symbol!(format!("uv_bmhv_fixture::{name}"))))
            .with(atom);
    }
    value.expand()
}

/// External momenta in `4 + dh` (the oracle's convention): `p^2 = pbar^2 + phat^2`.
fn in_four_plus_dh(value: &Atom) -> Atom {
    let names = invariants();
    value
        .replace(names.full)
        .with(&names.bar + &names.hat)
        .expand()
}

/// A value in the symbols of [`invariants`] written back as squares of the
/// external momentum `P(0)` (the inverse of [`assemble`]'s naming), so that
/// the engine can bring it into its key form.
fn in_momenta(value: &Atom) -> Atom {
    let square = |dimension: Atom| {
        let p = symbolica::function!(GS.external_mom, 0, Minkowski {}.to_symbolic([dimension]));
        symbolica::function!(SPENSO_TAG.dot, &p, &p)
    };
    let names = invariants();
    value
        .replace(names.full)
        .with(square(Atom::var(GS.dim)))
        .replace(names.hat)
        .with(square(Atom::var(ufo("dh"))))
        .replace(names.bar)
        .with(square(Atom::num(4)))
        .expand()
}

/// The keys of an evaluation against an expected value written in the
/// symbols of [`invariants`] (couplings as `UFO::GC_*` symbols allowed),
/// compared BY VALUE through the engine's functions (`helpers/by_value.rs`).
fn assert_keys_value(
    settings: &UVgenerationSettings,
    keys: &BTreeMap<(u32, u32), Atom>,
    expected: &Atom,
    what: &str,
) {
    by_value::assert_keys(
        settings,
        &model(),
        keys,
        &by_value::keys_of(&in_momenta(expected), ufo("eta")),
        what,
    );
}

/// The physical projection of an assembled value: `phat -> 0`.
fn physical(value: &Atom) -> Atom {
    value.replace(invariants().hat).with(Atom::Zero).expand()
}

fn assert_equal(actual: &Atom, expected: &Atom, what: &str) {
    let difference = (actual - expected).expand();
    assert!(
        difference.is_zero(),
        "{what}:\n  actual   {actual}\n  expected {expected}\n  difference {difference}"
    );
}

fn evaluate(dot: &str, settings: &UVgenerationSettings, records: RecordLevel) -> ForestEvaluation {
    let model = model();
    let mut graph = graph(dot, &model);
    evaluate_forest(&mut graph, &model, settings, &ForestRequest { records })
        .unwrap_or_else(|error| panic!("evaluate_forest: {error:?}"))
}

/// No auxiliary mass, logarithm or master constant in a key, and no
/// bookkeeping head of the graph generator (`AutG`, `GrassmannSign`, ...:
/// namespaces `feynkit_generator` and `feynkit_generator_factor`).
fn assert_local(keys: &BTreeMap<(u32, u32), Atom>) {
    for value in keys.values() {
        for symbol in [GS.m_uv_vacuum, GS.m_uv_expansion] {
            assert!(!value.contains_symbol(symbol), "auxiliary mass in {value}");
        }
        let text = value.to_canonical_string();
        for word in ["log", "zeta", "EulerGamma", "RustRed", "feynkit_generator"] {
            assert!(!text.contains(word), "{word} in {text}");
        }
    }
}

/// (cal) The eta-free one-loop bubble equals `-c` times its oracle value; the
/// toy's child equals `-c` times its oracle (a boundary test).
#[test]
fn bmhv_toy_calibration_and_child() {
    test_initialise().unwrap();
    let c = per_loop_factor(&rustred());
    let bubble = evaluate(BUBBLE, &bmhv(), RecordLevel::None);
    assert_local(&bubble.keys);
    assert_keys_value(
        &bmhv(),
        &bubble.keys,
        &(-&c * fixture(&["calibration_bubble"])),
        "calibration bubble",
    );
    let child = evaluate(CHILD, &bmhv(), RecordLevel::None);
    assert_local(&child.keys);
    // By value: the oracle's full square `pd2` is the engine's `pbar^2 + phat^2`.
    assert_keys_value(
        &bmhv(),
        &child.keys,
        &(-&c * fixture(&["child"])).expand(),
        "the toy's child",
    );
}

/// The truncation guard end to end: a scalar hatted dimension `dh` on a tree
/// vertex of the calibration bubble (a closed hatted cycle) never reaches the
/// series as `dh`: the scheme's integration step writes it as `-2 eta`
/// first, so the forest gives `-2 eta` times the bubble and no
/// `DimensionAtTruncation`. The guard itself, on a value that still holds a
/// scalar `dh` at the series, is `uv::lorentz_bmhv_tests::
/// bmhv_truncation_guard_refuses_a_scalar_hatted_dimension`.
#[test]
fn bmhv_scalar_hatted_dimension_reaches_the_series_as_the_tag() {
    test_initialise().unwrap();
    let c = per_loop_factor(&rustred());
    let dot = bubble_with("V_D", "UFO::dh");
    let evaluation = evaluate(&dot, &bmhv(), RecordLevel::None);
    assert_local(&evaluation.keys);
    assert_equal(
        &assemble(&evaluation.keys),
        &(-&c * Atom::num(-2) * eta() * fixture(&["calibration_bubble"])).expand(),
        "dh times the calibration bubble",
    );
}

/// The keys of graph (a) and (c') in the oracle's variables: divided by
/// `-(c^2)`, the remainder's coupling set to `c`, externals in `4 + dh`.
fn toy_graphs() -> (Atom, Atom) {
    let c = per_loop_factor(&rustred());
    let scale = -(&c * &c);
    let a = evaluate(GRAPH_A, &bmhv(), RecordLevel::None);
    assert_local(&a.keys);
    let c_prime = evaluate(GRAPH_C_PRIME, &bmhv(), RecordLevel::None);
    // The remainder's coupling set to `c` by value: the engine writes the
    // coupling in the model's input parameters, so the keys are divided by
    // the coupling as the engine writes it.
    let coupling = gammalooprs::uv::blocks::couplings_written_in_parameters(
        &model(),
        &Atom::var(ufo("GC_HATDELTA1")),
    )
    .unwrap();
    let c_prime_value = (assemble(&c_prime.keys) / coupling * &c).expand();
    assert_local(&c_prime.keys);
    (
        in_four_plus_dh(&(assemble(&a.keys) / &scale)),
        in_four_plus_dh(&(c_prime_value / &scale)),
    )
}

fn pole_coefficient(value: &Atom, r: i64, k: i64) -> Atom {
    let names = invariants();
    let series = value
        .replace(eta())
        .with(eta() * Atom::var(symbol!("uv_bmhv_toy::lambda")))
        .series(GS.dim_epsilon, Atom::Zero, 0)
        .unwrap();
    let mut coefficient = Atom::Zero;
    for (power, term) in series.terms() {
        if power == -k {
            coefficient = term.clone();
        }
    }
    let by_tag = coefficient
        .series(symbol!("uv_bmhv_toy::lambda"), Atom::Zero, r)
        .unwrap();
    let mut result = Atom::Zero;
    for (power, term) in by_tag.terms() {
        if power == r {
            result = term.clone();
        }
    }
    (result / eta().pow(r))
        .replace(names.bar)
        .with(Atom::one())
        .expand()
}

/// (i), (ii), (iii): graph (a), the contact graph (c') and their sum,
/// absolute and as normalisation-free ratios; under the gate's mutation the
/// exact mutated values.
#[test]
fn bmhv_toy_two_loop_keys() {
    test_initialise().unwrap();
    let (a, c_prime) = toy_graphs();
    let sum = physical(&(&a + &c_prime));
    if expect_mutated() {
        assert_equal(&a, &fixture(&["mutated", "graph_a"]), "mutated graph (a)");
        assert_equal(&sum, &fixture(&["mutated", "sum_physical"]), "mutated sum");
        return;
    }
    assert_equal(&a, &fixture(&["graph_a"]), "graph (a)");
    assert_equal(&c_prime, &fixture(&["graph_c_prime"]), "graph (c')");
    // The same two graphs as keys, against the fixtures brought into the
    // engine's form by the engine (externals in `4 + dh`, units `-(c^2)`, the
    // remainder's coupling `GC_HATDELTA1` as a symbol on the expected side).
    let c = per_loop_factor(&rustred());
    let scale = -(&c * &c);
    assert_keys_value(
        &bmhv(),
        &evaluate(GRAPH_A, &bmhv(), RecordLevel::None).keys,
        &(&scale * fixture(&["graph_a"])),
        "graph (a) by value",
    );
    assert_keys_value(
        &bmhv(),
        &evaluate(GRAPH_C_PRIME, &bmhv(), RecordLevel::None).keys,
        &(&scale * fixture(&["graph_c_prime"]) * Atom::var(ufo("GC_HATDELTA1")) / &c),
        "graph (c') by value",
    );
    assert_equal(&sum, &fixture(&["sum_physical"]), "P_phys K_f S_B");
    // No eta^0 key after the physical projection.
    assert!(pole_coefficient(&sum, 0, 1).is_zero() && pole_coefficient(&sum, 0, 2).is_zero());
    // Normalisation-free ratios (at pbar^2).
    let a_phys = physical(&a);
    let c_phys = physical(&c_prime);
    let ratio = |x: Atom, y: Atom| (x / y).expand();
    assert_equal(
        &ratio(
            pole_coefficient(&a_phys, 1, 1),
            pole_coefficient(&a_phys, 1, 2),
        ),
        &fixture(&["ratios", "graph_a_eta1_k1_over_eta1_k2"]),
        "graph (a) c[1,1]/c[1,2]",
    );
    assert_equal(
        &ratio(pole_coefficient(&sum, 1, 1), pole_coefficient(&sum, 1, 2)),
        &fixture(&["ratios", "sum_eta1_k1_over_eta1_k2"]),
        "(a)+(c') c[1,1]/c[1,2]",
    );
    assert_equal(
        &ratio(
            pole_coefficient(&c_phys, 1, 1),
            pole_coefficient(&a_phys, 1, 2),
        ),
        &fixture(&["ratios", "c_prime_eta1_k1_over_graph_a_eta1_k2"]),
        "(c')c[1,1]/(a)c[1,2]",
    );
}

/// (ix) An `eta^2` key: `G_{eta^2,log} = int khat_2^2 (khat_1 + khat_2)^2 /
/// [k_1^2 (k_1+k_2)^2 (k_2^2)^4]`, the same degree-2 child as graph (a)
/// (`k_1` its loop) inside a logarithmic parent whose four `k_2` lines meet
/// three external legs (the root's Taylor step sets their momenta to zero).
/// Two Minkowski squares and six propagators: `keys = -(c^2) x oracle`. Under
/// the gate's mutation the exact mutated value (shift `-eta^2/6` at `1/eps`).
#[test]
fn bmhv_toy_eta_squared_key() {
    test_initialise().unwrap();
    let c = per_loop_factor(&rustred());
    let evaluation = evaluate(ETA_SQUARED, &bmhv(), RecordLevel::None);
    assert_local(&evaluation.keys);
    assert!(
        evaluation.keys.keys().any(|(r, _)| *r == 2),
        "no eta^2 key: {:?}",
        evaluation.keys.keys().collect::<Vec<_>>()
    );
    let value = (assemble(&evaluation.keys) / (-(&c * &c))).expand();
    let expected = if expect_mutated() {
        fixture(&["mutated", "eta_squared_log"])
    } else {
        fixture(&["eta_squared_log"])
    };
    assert_equal(&value, &expected, "G_{eta^2,log}");
}

/// (iv) Graphs of the toy model with no hatted object give the same keys
/// under the conventional and the BMHV scheme, and no eta.
#[test]
fn bmhv_toy_eta_free_control() {
    test_initialise().unwrap();
    // Graph (a) with the breaking vertex's hatted square replaced by the
    // full product (k - l).k: no hatted object anywhere.
    let full = GRAPH_A.replace(
        "Q(5,spenso::mink(UFO::dh,edge(5,1)))*Q(5,spenso::mink(UFO::dh,edge(5,1)))",
        "Q(5,spenso::mink(UFO::d,edge(5,1)))*Q(3,spenso::mink(UFO::d,edge(5,1)))",
    );
    assert_ne!(full, GRAPH_A);
    for dot in [BUBBLE, full.as_str()] {
        let with = evaluate(dot, &bmhv(), RecordLevel::None);
        let without = evaluate(dot, &conventional(), RecordLevel::None);
        assert!(!with.keys.is_empty());
        assert_eq!(
            with.keys.keys().collect::<Vec<_>>(),
            without.keys.keys().collect::<Vec<_>>()
        );
        for (key, value) in &with.keys {
            assert_eq!(key.0, 0, "an eta key without a hatted object");
            // By value: the conventional keys hold the full square, the
            // BMHV keys its building blocks.
            by_value::assert_value(
                &bmhv(),
                &model(),
                value,
                &without.keys[key],
                "eta-free control",
            );
        }
    }
}

/// (v) The role rule of bookkeeping A on graph (a) alone: the root's own
/// `K_f T_G` is still formed, the child (a breaking insertion) is skipped and
/// recorded without a value, and the `log M^2` coefficient at `eta/eps` is
/// exactly `1/36` (times the units).
#[test]
fn bmhv_toy_role_rule() {
    test_initialise().unwrap();
    let settings = UVgenerationSettings {
        renormalization_prescription: RenormalizationPrescriptionSettings {
            overrides: vec![CTRenormalizationRule::new(
                CTIdentifier::with_vertex_roles(["breaking"]),
                ApproximationType::Unsubtracted,
            )],
            ..pole_part()
        },
        ..bmhv()
    };
    let evaluation = evaluate(GRAPH_A, &settings, RecordLevel::Elements);
    assert!(!evaluation.keys.is_empty(), "the root is formed");
    let skipped: Vec<&ElementRecord> = evaluation
        .elements
        .iter()
        .filter(|element| element.loops == 1 && element.dod >= 0)
        .collect();
    assert!(
        skipped.iter().any(|element| element.ghost_number == 1
            && element.prescription == Some(ApproximationType::Unsubtracted)
            && element.value.is_none()),
        "the breaking child is skipped and recorded without a value: {:?}",
        evaluation.elements
    );
    for element in &evaluation.elements {
        assert_eq!(
            element.prescription.is_none(),
            element.dod < 0,
            "a convergent support has no prescription: {element:?}"
        );
    }
    let root = evaluation
        .elements
        .iter()
        .find(|element| element.loops == 2)
        .expect("the root element");
    assert!(root.value.is_some(), "the root keeps its counterterm");

    let c = per_loop_factor(&rustred());
    let mass = Atom::var(GS.m_uv_vacuum);
    let value = in_four_plus_dh(&(assemble(&evaluation.keys) / (-(&c * &c))));
    // The coefficient of log(M^2): (M/2) d/dM.
    let log_coefficient = (value.derivative(GS.m_uv_vacuum) * &mass / Atom::num(2)).expand();
    let at = pole_coefficient(&physical(&log_coefficient), 1, 1);
    let expected = fixture(&["role_rule_graph_a_log_mass_squared_at_eta_over_eps"])
        .replace(invariants().bar)
        .with(Atom::one())
        .expand();
    assert_equal(&at, &expected, "log M^2 coefficient at eta/eps");
}

/// (v) Nested in a skipped child: graph (a) with an `H` self-energy (one loop,
/// two `V_D` vertices) on the child's second `H` line. The breaking child is
/// then a two-loop support that holds the self-energy. Under the role rule the
/// child is skipped (recorded `Unsubtracted`, no value) and the self-energy
/// nested in it keeps its counterterm, the same as without the rule; a rule on
/// the child's particle content alone (no roles) is overruled by the role rule
/// on the same support whatever their order in the list (the role pass first,
/// on proper subgraphs), and decides alone. Supports of negative degree (the
/// three-loop root among them) are recorded as convergent: no prescription, no
/// value.
#[test]
fn bmhv_toy_role_rule_keeps_what_is_nested_in_the_skipped_child() {
    test_initialise().unwrap();
    let with_rules = |overrides: Vec<CTRenormalizationRule>| UVgenerationSettings {
        renormalization_prescription: RenormalizationPrescriptionSettings {
            overrides,
            ..pole_part()
        },
        ..bmhv()
    };
    let role_rule = || {
        CTRenormalizationRule::new(
            CTIdentifier::with_vertex_roles(["breaking"]),
            ApproximationType::Unsubtracted,
        )
    };
    let find = |evaluation: &ForestEvaluation, loops: usize, ghost: u8| -> ElementRecord {
        let found = evaluation
            .elements
            .iter()
            .filter(|element| {
                element.loops == loops && element.ghost_number == ghost && element.dod >= 0
            })
            .cloned()
            .collect::<Vec<_>>();
        assert_eq!(
            found.len(),
            1,
            "{loops} loops, ghost {ghost}: {:?}",
            evaluation.elements
        );
        found[0].clone()
    };
    // Equal values (compared as values, not as texts).
    let same_keys = |a: &ElementRecord, b: &ElementRecord, what: &str| {
        let (Some(a), Some(b)) = (&a.value, &b.value) else {
            panic!("{what}: no value");
        };
        assert_eq!(
            a.keys().collect::<Vec<_>>(),
            b.keys().collect::<Vec<_>>(),
            "{what}"
        );
        for (key, value) in a {
            assert_equal(value, &b[key], what);
        }
    };
    let plain = evaluate(NESTED, &with_rules(vec![]), RecordLevel::Elements);
    let child = find(&plain, 2, 1);
    let nested = find(&plain, 1, 0);
    assert_eq!(child.prescription, Some(ApproximationType::PolePart));
    assert!(child.value.is_some() && nested.value.is_some());
    assert!(
        nested
            .support
            .iter()
            .all(|edge| child.support.contains(edge)),
        "the self-energy is nested in the child"
    );
    for element in &plain.elements {
        assert_eq!(
            element.prescription.is_none(),
            element.dod < 0,
            "{element:?}"
        );
        if element.loops == 3 {
            assert!(
                element.dod < 0 && element.value.is_none(),
                "the root: {element:?}"
            );
        }
    }
    let content = CTRenormalizationRule::new(
        CTIdentifier {
            vertex_roles: None,
            ..child.ct_identifier.clone()
        },
        ApproximationType::PolePart,
    );
    for overrides in [
        vec![role_rule()],
        vec![content.clone(), role_rule()],
        vec![role_rule(), content.clone()],
    ] {
        let evaluation = evaluate(
            NESTED,
            &with_rules(overrides.clone()),
            RecordLevel::Elements,
        );
        let skipped = find(&evaluation, 2, 1);
        assert_eq!(
            skipped.prescription,
            Some(ApproximationType::Unsubtracted),
            "{overrides:?}"
        );
        assert!(skipped.value.is_none(), "{overrides:?}");
        let kept = find(&evaluation, 1, 0);
        assert_eq!(
            kept.prescription,
            Some(ApproximationType::PolePart),
            "{overrides:?}"
        );
        same_keys(
            &kept,
            &nested,
            &format!("{overrides:?}: the nested self-energy"),
        );
    }
    // The content rule alone decides on the same support.
    let content_only = CTRenormalizationRule::new(
        content.ct_identifier.clone(),
        ApproximationType::Unsubtracted,
    );
    let evaluation = evaluate(
        NESTED,
        &with_rules(vec![content_only]),
        RecordLevel::Elements,
    );
    let skipped = find(&evaluation, 2, 1);
    assert_eq!(skipped.prescription, Some(ApproximationType::Unsubtracted));
    same_keys(&find(&evaluation, 1, 0), &nested, "the nested self-energy");
}

/// (viii) A closed full metric `g_d(a, a)` (on the tree vertex `vB`) gives `d`
/// (not `4 + dh`): graph (a) times `4 - 2 eps`.
#[test]
fn bmhv_toy_closed_metric_trace() {
    test_initialise().unwrap();
    if expect_mutated() {
        return;
    }
    // On the tree vertex vB, outside the child: the trace multiplies the
    // whole graph (a scalar `d` in the breaking vertex is refused; inside the
    // child it would multiply the child before its own pole part).
    let trace = "spenso::g(spenso::mink(UFO::d,edge(2,7)),spenso::mink(UFO::d,edge(2,7)))";
    let dot = GRAPH_A.replacen(
        "vB [int_id=\"V_B\" dod=\"0\" num=\"1\"]",
        &format!("vB [int_id=\"V_B\" dod=\"0\" num=\"{trace}\"]"),
        1,
    );
    assert_ne!(dot, GRAPH_A);
    let c = per_loop_factor(&rustred());
    let evaluation = evaluate(&dot, &bmhv(), RecordLevel::None);
    let value = physical(&in_four_plus_dh(
        &(assemble(&evaluation.keys) / (-(&c * &c))),
    ));
    assert_equal(
        &value,
        &fixture(&["metric_trace_graph_a_physical"]),
        "g_d(a,a) times graph (a)",
    );
}

// ---------------------------------------------------------------------------
// (vi) Refusals of the BMHV admission, each by name.
// ---------------------------------------------------------------------------

fn refusal(
    dot: &str,
    model: &Model,
    settings: &UVgenerationSettings,
) -> gammalooprs::uv::LorentzError {
    let mut graph = graph(dot, model);
    match evaluate_forest(&mut graph, model, settings, &ForestRequest::default()) {
        Ok(_) => panic!("admitted:\n{dot}"),
        Err(error) => error
            .downcast_ref::<gammalooprs::uv::LorentzError>()
            .unwrap_or_else(|| panic!("not a LorentzError: {error:?}"))
            .clone(),
    }
}

/// The contact graph with its insertion vertex replaced by `rule` with
/// numerator `num`.
fn contact_with(rule: &str, num: &str) -> String {
    let dot = GRAPH_C_PRIME.replace("int_id=\"V_HATDELTA1\"", &format!("int_id=\"{rule}\""));
    let start = dot.find("vX [").unwrap();
    let num_start = start + dot[start..].find("num=\"").unwrap() + 5;
    let num_end = num_start + dot[num_start..].find('"').unwrap();
    format!("{}{}{}", &dot[..num_start], num, &dot[num_end..])
}

/// The calibration bubble with its first vertex replaced by `rule` with
/// numerator `num`.
fn bubble_with(rule: &str, num: &str) -> String {
    let old = "vD1 [int_id=\"V_D\" dod=\"0\" num=\"1\"];";
    assert!(BUBBLE.contains(old));
    BUBBLE.replace(
        old,
        &format!("vD1 [int_id=\"{rule}\" dod=\"0\" num=\"{num}\"];"),
    )
}

#[test]
fn bmhv_refuses_couplings_with_epsilon() {
    use gammalooprs::uv::LorentzError;
    test_initialise().unwrap();
    let model = model();
    let role_rule = UVgenerationSettings {
        renormalization_prescription: RenormalizationPrescriptionSettings {
            overrides: vec![CTRenormalizationRule::new(
                CTIdentifier::with_vertex_roles(["breaking"]),
                ApproximationType::Unsubtracted,
            )],
            ..pole_part()
        },
        ..bmhv()
    };
    let unsubtracted = UVgenerationSettings {
        subtract_uv: false,
        ..bmhv()
    };
    for rule in ["V_D_POLE", "V_D_EPS"] {
        for settings in [bmhv(), role_rule.clone(), unsubtracted.clone()] {
            let error = refusal(&bubble_with(rule, "1"), &model, &settings);
            assert!(
                matches!(&error, LorentzError::CouplingWithEpsilon { vertex, .. } if vertex == rule),
                "{rule}: {error}"
            );
        }
    }
    // The same vertex with an epsilon-free coupling is admitted.
    let mut graph = graph(&bubble_with("V_D_CTSING", "1"), &model);
    evaluate_forest(&mut graph, &model, &bmhv(), &ForestRequest::default()).unwrap();
    // The admission reads the regulator in the coupling's expression: the
    // model loader refuses a `laurent` block that disagrees with it (here a
    // positive power of `eps` under an `eps`-free expression), so a power of
    // either sign cannot hide in the block.
    let mut value: serde_json::Value = serde_json::from_str(MODEL).unwrap();
    let couplings = value["couplings"].as_array_mut().unwrap();
    let coupling = couplings
        .iter_mut()
        .find(|coupling| coupling["name"] == "GC_CTSING_EPS")
        .unwrap();
    coupling["expression"] = "gX".into();
    let error = Model::from_json(&value.to_string()).unwrap_err();
    assert!(
        format!("{error:?}").to_lowercase().contains("laurent"),
        "{error:?}"
    );
}

/// The pole part is the only prescription of the BMHV scheme (besides
/// `unsubtracted` in a rule): a divergence bucket or an override with another
/// prescription is refused by name.
#[test]
fn bmhv_refuses_prescriptions_other_than_the_pole_part() {
    use gammalooprs::uv::LorentzError;
    test_initialise().unwrap();
    let model = model();
    let bucket = UVgenerationSettings {
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::MUV,
            ..pole_part()
        },
        ..bmhv()
    };
    let rule = UVgenerationSettings {
        renormalization_prescription: RenormalizationPrescriptionSettings {
            overrides: vec![CTRenormalizationRule::new(
                CTIdentifier::with_vertex_roles(["breaking"]),
                ApproximationType::MUV,
            )],
            ..pole_part()
        },
        ..bmhv()
    };
    for (what, settings) in [("bucket", bucket), ("override", rule)] {
        let error = refusal(BUBBLE, &model, &settings);
        assert!(
            matches!(&error, LorentzError::NotPolePart { .. }),
            "{what}: {error}"
        );
    }
}

#[test]
fn bmhv_refuses_inexact_methods_missing_symbols_and_unsupported_routes() {
    use gammalooprs::{
        processes::Amplitude,
        uv::{LorentzError, UVOrchestrator},
    };
    test_initialise().unwrap();
    let model = model();
    let matad = UVgenerationSettings {
        vakint: VakintSettings {
            evaluation_methods: vec!["matad".into()],
            ..Default::default()
        },
        ..bmhv()
    };
    assert!(matches!(
        refusal(BUBBLE, &model, &matad),
        LorentzError::InexactVakintMethod(_)
    ));
    // A model without a regularization block.
    let mut value: serde_json::Value = serde_json::from_str(MODEL).unwrap();
    value.as_object_mut().unwrap().remove("regularization");
    let without = Model::from_json(&value.to_string())
        .expect("the toy model without its regularization block");
    assert!(matches!(
        refusal(BUBBLE, &without, &bmhv()),
        LorentzError::MissingRegularization(_)
    ));
    // The legacy orchestrator through the amplitude route.
    let mut amplitude = Amplitude::from_graph_list("toy", vec![graph(BUBBLE, &model)]).unwrap();
    let legacy = UVgenerationSettings {
        orchestrator: UVOrchestrator::LegacyDagForest,
        ..bmhv()
    };
    let error = amplitude.graphs[0]
        .renormalization_part(&model, &legacy)
        .unwrap_err();
    assert!(
        matches!(
            error.downcast_ref::<LorentzError>(),
            Some(LorentzError::UnsupportedOrchestrator(_))
        ),
        "{error:?}"
    );
}

#[test]
fn bmhv_refuses_insertions_and_vertices_without_rule() {
    use gammalooprs::uv::LorentzError;
    test_initialise().unwrap();
    let model = model();
    // Two breaking vertices.
    let two = r#"digraph two_insertions {
  num = "1";
  overall_factor = "1";
  overall_factor_evaluated = "1";
  projector = "1";
  vC1 [int_id="V_C" dod="0" num="1"];
  vC2 [int_id="V_C" dod="0" num="1"];
  ext0 [style=invis];
  ext1 [style=invis];
  ext0 -> vC1 [id=0 dir=none sink="{ufo_order:0}" dod="-2" num="1" particle="G"];
  ext1 -> vC2 [id=1 dir=none sink="{ufo_order:0}" dod="-2" num="1" particle="G"];
  vC1 -> vC2 [id=2 dir=none source="{ufo_order:1}" sink="{ufo_order:1}" dod="-2" lmb_id="0" num="1" particle="H"];
  vC1 -> vC2 [id=3 dir=none source="{ufo_order:2}" sink="{ufo_order:2}" dod="-2" num="1" particle="H"];
}"#;
    assert!(matches!(
        refusal(two, &model, &bmhv()),
        LorentzError::SeveralInsertions { count: 2 }
    ));
    // A scalar d (or dh) in a breaking, a finite and a singular counterterm vertex.
    for (rule, dot) in [
        (
            "V_HATDELTA1",
            contact_with("V_HATDELTA1", "UFO::d*UFO::GC_HATDELTA1"),
        ),
        ("V_D_CTFIN", bubble_with("V_D_CTFIN", "UFO::d")),
        ("V_D_CTSING", bubble_with("V_D_CTSING", "UFO::dh")),
        ("V_D_CTSING", bubble_with("V_D_CTSING", "UFO::eps")),
    ] {
        let error = refusal(&dot, &model, &bmhv());
        assert!(
            matches!(&error, LorentzError::DimensionInInsertion { vertex } if vertex == rule),
            "{rule}: {error}"
        );
    }
    // A vertex without a vertex rule.
    let without = BUBBLE.replacen("int_id=\"V_D\" ", "", 1);
    assert_ne!(without, BUBBLE);
    assert!(matches!(
        refusal(&without, &model, &bmhv()),
        LorentzError::VertexWithoutRule { .. }
    ));
}

#[test]
fn bmhv_refuses_dimensions_and_tensors_in_prefactors_and_foreign_epsilons() {
    use gammalooprs::uv::LorentzError;
    test_initialise().unwrap();
    let model = model();
    let with_projector = |projector: &str| {
        BUBBLE.replace("projector = \"1\"", &format!("projector = \"{projector}\""))
    };
    let with_num = |num: &str| BUBBLE.replacen("num = \"1\"", &format!("num = \"{num}\""), 1);
    // Each refusal with its class. A tensor (an open hatted metric, a closed
    // hatted Dirac trace `Tr(ghat_a ghat^a) = 4 dh`, a Dirac matrix) is
    // refused as a tensor before `normalise_weight` could contract a closed
    // trace with every slot in `d` (`4 d`). A closed hatted metric written in
    // the DOT file is contracted to its own dimension `dh` by the graph
    // loader already and is refused as that scalar. A scalar `d` is read as
    // `4 - 2 eps` (not free of `eps`), like the regulator itself; a scalar
    // `dh` is a symbol a weight cannot hold.
    let hatted_trace = "spenso::gamma(spenso::bis(4,uv_toy::i),spenso::bis(4,uv_toy::j),spenso::mink(UFO::dh,uv_toy::a))*spenso::gamma(spenso::bis(4,uv_toy::j),spenso::bis(4,uv_toy::i),spenso::mink(UFO::dh,uv_toy::a))";
    for (dot, weight, class) in [
        (
            with_projector(
                "spenso::g(spenso::mink(UFO::dh,uv_toy::a),spenso::mink(UFO::dh,uv_toy::b))",
            ),
            "projector",
            "tensor",
        ),
        (with_projector(hatted_trace), "projector", "tensor"),
        (
            with_projector(
                "spenso::gamma(spenso::bis(4,uv_toy::i),spenso::bis(4,uv_toy::j),spenso::mink(4,uv_toy::a))",
            ),
            "projector",
            "tensor",
        ),
        (
            with_projector(
                "spenso::g(spenso::mink(UFO::dh,uv_toy::a),spenso::mink(UFO::dh,uv_toy::a))",
            ),
            "projector",
            "unknown_symbol",
        ),
        (with_num("UFO::d"), "numerator_prefactor", "epsilon"),
        (with_num("UFO::eps"), "numerator_prefactor", "epsilon"),
        (with_num("UFO::dh"), "numerator_prefactor", "unknown_symbol"),
    ] {
        let error = refusal(&dot, &model, &bmhv());
        assert!(
            matches!(&error, LorentzError::DimensionInPrefactor { weight: w, class: c } if w == weight && c == class),
            "{weight} ({class}): {error}\n{dot}"
        );
    }
    // An imaginary unit is an exact scalar.
    let mut graph = graph(&with_num("1𝑖"), &model);
    evaluate_forest(&mut graph, &model, &bmhv(), &ForestRequest::default()).unwrap();
    // Levi-Civita tensors outside mink(4).
    for dimension in ["UFO::d", "UFO::dh"] {
        let num = format!(
            "spenso::epsilon(spenso::mink({dimension},uv_toy::a),spenso::mink(4,uv_toy::b),spenso::mink(4,uv_toy::c),spenso::mink(4,uv_toy::e))"
        );
        let dot = BUBBLE.replacen("num=\"1\"];", &format!("num=\"{num}\"];"), 1);
        assert_ne!(dot, BUBBLE);
        assert!(matches!(
            refusal(&dot, &model, &bmhv()),
            LorentzError::ForeignEpsilon { .. }
        ));
    }
    // A Lorentz slot of a dimension other than d, 4 and dh, on a vertex and
    // on a propagator (a product of the two loop lines' momenta, which no
    // contraction turns into a scalar).
    for dimension in ["UFO::D", "7"] {
        let product = format!(
            "Q(2,spenso::mink({dimension},uv_toy::a))*Q(3,spenso::mink({dimension},uv_toy::a))"
        );
        let on_vertex = BUBBLE.replacen("num=\"1\"];", &format!("num=\"{product}\"];"), 1);
        let on_edge = BUBBLE.replacen(
            "lmb_id=\"0\" num=\"1\"",
            &format!("lmb_id=\"0\" num=\"{product}\""),
            1,
        );
        for dot in [on_vertex, on_edge] {
            assert_ne!(dot, BUBBLE);
            let error = refusal(&dot, &model, &bmhv());
            assert!(
                matches!(&error, LorentzError::ForeignDimension { .. }),
                "{dimension}: {error}"
            );
        }
    }
}

/// (vi) A toy graph generated by FeynKit from the toy model with its real
/// `overall_factor`: graph (a)'s topology (one vertex each of `V_A`, `V_B`,
/// `V_C`, `V_D`) from `G -> E` at two loops with split Lorentz spaces (full
/// slots in `d`, barred in 4, hatted in `dh`), converted with
/// `to_gamma_loop_graph`.
///
/// Its stored factor is `GrassmannSign(1)/AutG(2)` (FeynKit's Wick sign of
/// the ghost line that ends on the breaking vertex, and the symmetry factor);
/// the admission takes it with the generator's heads evaluated, and the root
/// multiplies that same number: no generator head is left in a key
/// ([`assert_local`]). The keys are the DOT graph (a)'s (whose values the
/// oracle fixes) times the fixture's ratio, the product of the four
/// couplings: the Wick sign `+1`, the symmetry factor `1/2` and the factor
/// `2` of `USS_HAT_23 = phat_2^2 + phat_3^2` against the DOT vertex's single
/// `phat^2` (the two `H` lines of the bubble give equal integrals).
#[test]
fn bmhv_admits_a_feynkit_generated_toy_graph() {
    use feynkit_generator::{
        GenerationFilter, GenerationOptions, LorentzSpaces, NumeratorGrouping, Process,
        VertexSelector,
    };
    use gammalooprs::feyngen::feynkit::FeynmanDiagramGammaLoopExt;
    use std::sync::Arc;
    test_initialise().unwrap();
    let model = model();
    let rules = ["V_A", "V_B", "V_C", "V_D"];
    let options = GenerationOptions::default()
        .with_loop_count(2, 2)
        .unwrap()
        .max_vertices(4)
        .allow_self_loops(false)
        .projector(Atom::one())
        .lorentz_spaces(LorentzSpaces::Split)
        .numerator_grouping(NumeratorGrouping::None)
        .with_graph_filter(GenerationFilter::VertexAllow(
            rules
                .iter()
                .map(|rule| VertexSelector::Name((*rule).into()))
                .collect(),
        ))
        .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
        .threads(1);
    let generated = Process::new([9105_i64], [9101_i64])
        .generate_diagrams(Arc::new(model.clone()), &options)
        .expect("FeynKit generates the toy's two-loop G -> E diagrams");
    let grassmann_sign = symbol!("feynkit_generator_factor::GrassmannSign");
    let dot = evaluate(GRAPH_A, &bmhv(), RecordLevel::None);
    let values: serde_json::Value = serde_json::from_str(VALUES).unwrap();
    let ratio = Atom::parse(
        values["feynkit_graph_a_over_dot_graph_a"]
            .as_str()
            .expect("the fixture's ratio"),
        "UFO",
        Default::default(),
    )
    .unwrap();
    let mut admitted = 0;
    for diagram in generated.diagrams {
        let mut graph = diagram.to_gamma_loop_graph(None, true).unwrap();
        let mut names = graph
            .underlying
            .iter_nodes()
            .map(|(_, _, vertex)| {
                let id = vertex.vertex_rule.expect("FeynKit sets every vertex rule");
                model.vertex_rule_by_id(id).unwrap().name.clone()
            })
            .collect::<Vec<_>>();
        names.sort();
        if names != rules {
            continue;
        }
        assert!(
            graph.overall_factor.contains_symbol(grassmann_sign),
            "the case needs FeynKit's Wick sign: {}",
            graph.overall_factor
        );
        let evaluation = evaluate_forest(&mut graph, &model, &bmhv(), &ForestRequest::default())
            .unwrap_or_else(|error| {
                panic!(
                    "not admitted (overall_factor {}): {error:?}",
                    graph.overall_factor
                )
            });
        assert_local(&evaluation.keys);
        assert_eq!(
            evaluation.keys.keys().collect::<Vec<_>>(),
            dot.keys.keys().collect::<Vec<_>>(),
            "the generated graph's keys"
        );
        // By value: the fixture's ratio is a product of `UFO::GC_*` symbols,
        // which the engine writes in the model's input parameters.
        by_value::assert_keys(
            &bmhv(),
            &model,
            &evaluation.keys,
            &dot.keys
                .iter()
                .map(|(key, value)| (*key, (&ratio * value).expand()))
                .collect(),
            "the generated graph (a) against the coupling product times the DOT graph (a)",
        );
        admitted += 1;
    }
    assert_eq!(
        admitted, 1,
        "FeynKit generates graph (a)'s vertices in one diagram"
    );
}

/// A coupling whose expression in the input parameters (internal parameters
/// expanded) holds the evanescent tag, the hatted dimension, the full dimension
/// or the regulator is refused by name before the forest
/// (`LorentzError::CouplingWithForestSymbol`, naming the coupling and the
/// symbol), until its treatment is defined (fail closed): written into the
/// numerator, its `eta` would be counted in the key index `r`, which counts
/// closed hatted cycles, and a regulator hidden in an internal parameter
/// escapes the admission's literal check (`CouplingWithEpsilon`). Cases: the
/// toy's `GC_HATDELTA1` as `gX (1 + eta)`, `gX dh`, `gX d`, and `gX p` with an
/// internal parameter `p = 1 + eps` or `p = eta`. Control: the same graph with
/// the tag-free coupling `gX (1 + gX)` is admitted.
#[test]
fn bmhv_refuses_a_coupling_with_the_tag_by_name() {
    test_initialise().unwrap();
    let with_expression = |expression: &str, internal: Option<&str>| -> Model {
        let mut value: serde_json::Value = serde_json::from_str(MODEL).unwrap();
        let coupling = value["couplings"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|coupling| coupling["name"] == "GC_HATDELTA1")
            .unwrap();
        coupling["expression"] = expression.into();
        if let Some(definition) = internal {
            value["parameters"]
                .as_array_mut()
                .unwrap()
                .push(serde_json::json!({
                    "name": "pHidden", "lhablock": null, "lhacode": null, "nature": "internal",
                    "parameter_type": "real", "value": [1.0, 0.0], "expression": definition
                }));
        }
        Model::from_json(&value.to_string()).unwrap()
    };
    for (expression, internal, symbol) in [
        ("gX*(1+eta)", None, "eta"),
        ("gX*dh", None, "dh"),
        ("gX*d", None, "d"),
        ("gX*pHidden", Some("1+eps"), "eps"),
        ("gX*pHidden", Some("eta"), "eta"),
    ] {
        let tagged = with_expression(expression, internal);
        let mut graph_tagged = graph(GRAPH_C_PRIME, &tagged);
        let error = evaluate_forest(
            &mut graph_tagged,
            &tagged,
            &bmhv(),
            &ForestRequest::default(),
        )
        .expect_err("a coupling with a forest symbol is refused");
        assert!(
            matches!(
                error.downcast_ref::<gammalooprs::uv::LorentzError>(),
                Some(gammalooprs::uv::LorentzError::CouplingWithForestSymbol { coupling, symbol: s, .. })
                    if coupling == "GC_HATDELTA1" && s == symbol
            ),
            "{expression} ({internal:?}): the refusal names the coupling and '{symbol}': {error:?}"
        );
    }
    let control = with_expression("gX*(1+gX)", None);
    let mut graph_control = graph(GRAPH_C_PRIME, &control);
    evaluate_forest(
        &mut graph_control,
        &control,
        &bmhv(),
        &ForestRequest::default(),
    )
    .expect("the same graph with a tag-free coupling is admitted");
}

/// The second refusal of a coupling with a pole (behind the admission's
/// `CouplingWithEpsilon`): `couplings_in_parameters`, called on its own,
/// refuses a coupling whose Laurent block holds the regulator, by name, and
/// the conversion of written keys (`blocks::couplings_written_in_parameters`)
/// leaves such a coupling as its symbol while it writes an `eps`-free one in
/// the input parameters. (It fails when every coupling is taken
/// as one without the regulator.)
#[test]
fn bmhv_regulated_couplings_are_never_written_in_parameters() {
    test_initialise().unwrap();
    let model = model();
    for (rule, coupling) in [("V_D_POLE", "GC_CTSING"), ("V_D_EPS", "GC_CTSING_EPS")] {
        let mut graph = graph(&bubble_with(rule, &format!("UFO::{coupling}")), &model);
        let error = gammalooprs::uv::evaluation::couplings_in_parameters(&mut graph, &model)
            .expect_err("a coupling with a pole or with eps is not written in parameters");
        assert!(
            format!("{error}").contains(coupling)
                && format!("{error}").contains("has a Laurent block in the regulator"),
            "{rule}: {error}"
        );
    }
    let regulated = Atom::var(ufo("GC_CTSING_EPS"));
    assert_eq!(
        gammalooprs::uv::blocks::couplings_written_in_parameters(&model, &regulated).unwrap(),
        regulated,
        "a regulated coupling stays a symbol"
    );
    let plain = Atom::var(ufo("GC_HATDELTA1"));
    assert_eq!(
        gammalooprs::uv::blocks::couplings_written_in_parameters(&model, &plain).unwrap(),
        Atom::var(ufo("gX")),
        "an eps-free coupling is written in the input parameters"
    );
}
