//! Test 4 of the direct (coloured-vertex) method in the BMHV scheme: option C (the
//! coefficient orders at ghost-number-one roots) against option A (the complete
//! product), through GammaLoop's public forest entry, on the report's two-loop
//! toy (`tests/resources/uv_bmhv/toy_two_loop/`) and fixtures derived from it.
//! Helpers as in `uv_bmhv_direct.rs`.

use std::collections::BTreeMap;

use gammalooprs::{
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::GS,
    uv::{
        ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings,
        UVgenerationSettings, UvLorentzScheme,
        evaluation::{
            ConstantCertificate, ForestEvaluation, ForestRequest, KeyForm, RecordLevel,
            clear_scalar_integral_memo, evaluate_forest, set_integral_request_census,
        },
        lorentz::{BmhvDirectSettings, DirectOption},
        settings::VakintSettings,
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
const CHILD: &str = include_str!("resources/uv_bmhv/toy_two_loop/child.dot");
const NESTED: &str = include_str!("resources/uv_bmhv/toy_two_loop/nested_child.dot");
const ETA_SQUARED: &str = include_str!("resources/uv_bmhv/toy_two_loop/eta_squared.dot");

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

/// The vertex rule named by each vertex's `int_id` (GammaLoop's DOT reader
/// drops it; `uv_bmhv_toy.rs` restores it the same way).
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

/// The direct method, option A, with the B\* fields `bmhv`.
fn direct_with(bmhv: BmhvSchemeSettings) -> UVgenerationSettings {
    direct_option_with(DirectOption::A, bmhv)
}

/// The direct method with the sub-option `option` and the B\* fields `bmhv`.
fn direct_option_with(option: DirectOption, bmhv: BmhvSchemeSettings) -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::BmhvDirect(BmhvDirectSettings {
            direct_option: option,
            bmhv,
            publication_manifest_sha256: None,
        }),
        renormalization_prescription: pole_part(),
        vakint: rustred(),
        ..Default::default()
    }
}

fn direct() -> UVgenerationSettings {
    direct_with(BmhvSchemeSettings::default())
}

/// The process-wide test switch of the routes, the route counters and the
/// scalar memo are shared by every test of this binary: an evaluation that sets
/// the switch, reads the counters or clears the memo holds this lock (the tests
/// run in one process under `cargo test`).
static PROCESS_STATE: std::sync::Mutex<()> = std::sync::Mutex::new(());

fn process_state() -> std::sync::MutexGuard<'static, ()> {
    PROCESS_STATE
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
}

/// Every route that changes the evaluation, as the B\* fields: both prefactor
/// routes (`open_slot_threshold` 0: every prefactor contracted first, the
/// fallback `reduce_prefactor`; the default 5: the open-slot
/// `regulate_reduced`) x one call or one call per term (`Some(0)`): 4 routes.
/// (`alias_loop_coefficients` is not read by the BMHV pipeline, so it is not
/// varied here. The integration route is a pure decision,
/// `IntegrationRoute::choose`, unit-tested there; the non-memoised routes of a
/// root are compared by value in the crate test
/// `direct_c_against_a_on_the_non_memoised_paths` and on the three paths of the
/// late-contraction and Dirac-algebra tests.)
fn route_fields() -> Vec<(String, BmhvSchemeSettings)> {
    let mut routes = Vec::new();
    for open_slot_threshold in [0, 5] {
        for separate_term_calls_above_bytes in [None, Some(0)] {
            routes.push((
                format!(
                    "open_slot_threshold {open_slot_threshold}, separate_term_calls_above_bytes \
                     {separate_term_calls_above_bytes:?}"
                ),
                BmhvSchemeSettings {
                    open_slot_threshold,
                    separate_term_calls_above_bytes,
                    ..Default::default()
                },
            ));
        }
    }
    routes
}

/// The per-loop factor `c` (see the module): Vakint's `MSbar` over
/// `FMFTandMATAD` at one loop and `mu = 1`, its `epsilon^0` coefficient,
/// times GammaLoop's additional normalisation.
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
        .series(epsilon, Atom::Zero, 3)
        .expect("the normalisation ratio has a series");
    let mut leading = Atom::Zero;
    for (power, coefficient) in series.terms() {
        if power == 0 {
            leading = coefficient.clone();
        } else {
            // the conversion of the constant needs a per-loop factor without
            // an O(eps) part (H-g): checked, not assumed (`log(e^x) = x`, as the
            // series writes the ratio of the two exponentials of EulerGamma)
            let x = symbol!("uv_bmhv_direct::x_");
            let simplified = coefficient
                .replace(symbolica::function!(
                    Symbol::LOG,
                    Atom::var(Symbol::E).pow(Atom::var(x))
                ))
                .with(Atom::var(x))
                .expand();
            assert!(
                simplified.is_zero(),
                "the per-loop factor has an eps^{power} term {coefficient}"
            );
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

/// The squares of the external momentum `P(0)` (Minkowski) in `dimension`.
fn square(dimension: Atom) -> Atom {
    let p = symbolica::function!(GS.external_mom, 0, Minkowski {}.to_symbolic([dimension]));
    symbolica::function!(SPENSO_TAG.dot, &p, &p)
}

/// `pbar^2`, `phat^2` and `p^2` of the external momentum as the engine writes
/// them.
fn pb2() -> Atom {
    square(Atom::num(4))
}

fn ph2() -> Atom {
    square(Atom::var(ufo("dh")))
}

fn eps() -> Atom {
    Atom::var(GS.dim_epsilon)
}

fn evaluate(dot: &str, settings: &UVgenerationSettings, records: RecordLevel) -> ForestEvaluation {
    let model = model();
    let mut graph = graph(dot, &model);
    evaluate_forest(&mut graph, &model, settings, &ForestRequest { records })
        .unwrap_or_else(|error| panic!("evaluate_forest: {error:?}"))
}

/// The keys of an evaluation against `expected` (a value in `1/eps` with the
/// external squares of [`pb2`], [`ph2`]), BY VALUE through the engine's
/// functions; every key `(0, k)`.
fn assert_keys_value(
    settings: &UVgenerationSettings,
    keys: &BTreeMap<(u32, u32), Atom>,
    expected: &Atom,
    what: &str,
) {
    assert!(
        keys.keys().all(|(r, _)| *r == 0),
        "{what}: a key with r > 0 in the direct method: {keys:?}"
    );
    by_value::assert_keys(
        settings,
        &model(),
        keys,
        &by_value::keys_of(expected, ufo("eta")),
        what,
    );
}

/// No auxiliary mass, logarithm, master constant, tag or generator head in a
/// key.
fn assert_local(keys: &BTreeMap<(u32, u32), Atom>) {
    for value in keys.values() {
        for symbol in [GS.m_uv_vacuum, GS.m_uv_expansion] {
            assert!(!value.contains_symbol(symbol), "auxiliary mass in {value}");
        }
        let text = value.to_canonical_string();
        for word in [
            "log",
            "zeta",
            "EulerGamma",
            "RustRed",
            "feynkit_generator",
            "eta",
        ] {
            assert!(!text.contains(word), "{word} in {text}");
        }
    }
}

/// The evaluation of `dot` under the direct method with `option` and the B\*
/// fields `fields` (under the process lock: the scalar memo is process state).
fn evaluate_option(dot: &str, option: DirectOption, fields: &BmhvSchemeSettings) -> ForestEvaluation {
    let settings = direct_option_with(option, fields.clone());
    let _state = process_state();
    evaluate(dot, &settings, RecordLevel::None)
}

/// [`evaluate_option`] from an empty scalar memo, cleared under the same hold
/// of the process lock as the evaluation (a clear and an evaluation under two
/// holds let another test refill the memo between them).
fn evaluate_option_fresh(
    dot: &str,
    option: DirectOption,
    fields: &BmhvSchemeSettings,
) -> ForestEvaluation {
    let settings = direct_option_with(option, fields.clone());
    let _state = process_state();
    clear_scalar_integral_memo();
    evaluate(dot, &settings, RecordLevel::None)
}

/// What one comparison of C against A found (for the evidence lines).
struct Compared {
    /// C's counts by channel at the root on the first route.
    root: gammalooprs::uv::evaluation::RootChannels,
    /// Matched scalar problems at the root's pairs: (C's order, A's order).
    root_orders: Vec<(String, i64, i64)>,
    /// C's keys on the first route.
    keys: BTreeMap<(u32, u32), Atom>,
}

/// C against A on `dot`, on every route: the open poles and the projected
/// constant EXACTLY equal by value (every key), both certified complete
/// (`certificate`), every route equal to the first, C's fallbacks equal to
/// `fallbacks` on every route, every
/// scalar problem C requests at the root's
/// pairs requested by A too and never deeper (A keeps the complete product).
fn c_against_a(
    name: &str,
    dot: &str,
    certificate: ConstantCertificate,
    fallbacks: u64,
) -> Compared {
    test_initialise().unwrap();
    set_integral_request_census(true);
    let model = model();
    let mut first: Option<BTreeMap<(u32, u32), Atom>> = None;
    let mut root_orders = Vec::new();
    let mut first_root = None;
    for (route, fields) in route_fields() {
        let a = evaluate_option(dot, DirectOption::A, &fields);
        let c = evaluate_option(dot, DirectOption::C, &fields);
        let settings = direct_option_with(DirectOption::C, fields.clone());
        eprintln!("EVIDENCE {name} ({route}): A keys {:?}", a.keys);
        eprintln!("EVIDENCE {name} ({route}): C keys {:?}", c.keys);
        assert_local(&c.keys);
        assert_eq!(c.key_form, KeyForm::BMHV_DIRECT, "{name} ({route})");
        let readout_a = a.direct.expect("A's direct readout");
        let readout_c = c.direct.expect("C's direct readout");
        assert_eq!(readout_a.option, DirectOption::A);
        assert_eq!(readout_c.option, DirectOption::C);
        assert_eq!(
            readout_a.constant, certificate,
            "{name} ({route}): A's certificate"
        );
        assert_eq!(
            readout_c.constant, certificate,
            "{name} ({route}): C's certificate"
        );
        assert!(readout_a.option_c.is_none());
        let counts = readout_c.option_c.expect("C's counts");
        eprintln!("EVIDENCE {name} ({route}): C counts {counts:?}");
        assert_eq!(
            counts.fallbacks, fallbacks,
            "{name} ({route}): C's fallbacks"
        );
        assert_eq!(counts.root.fallbacks, counts.fallbacks);
        first_root.get_or_insert(counts.root);
        // the open poles and the projected constant, exactly
        let constant =
            |keys: &BTreeMap<(u32, u32), Atom>| keys.get(&(0, 0)).cloned().unwrap_or(Atom::Zero);
        by_value::assert_value(
            &settings,
            &model,
            &constant(&c.keys),
            &constant(&a.keys),
            &format!("{name} ({route}): C's projected constant against A's"),
        );
        by_value::assert_keys(
            &settings,
            &model,
            &c.keys,
            &a.keys,
            &format!("{name} ({route}): C's open poles and constant against A's"),
        );
        match &first {
            None => first = Some(c.keys.clone()),
            Some(keys) => by_value::assert_keys(
                &settings,
                &model,
                &c.keys,
                keys,
                &format!("{name} ({route}): against the first route"),
            ),
        }
        // the requested orders at the root's pairs: C never deeper than A
        let requests_a = a.integral_requests.expect("A's census (asked for)");
        let requests_c = c.integral_requests.expect("C's census");
        for (problem, order_c) in &requests_c.root_scalar {
            let order_a = requests_a.root_scalar.get(problem).copied();
            let Some(order_a) = order_a else {
                panic!("{name} ({route}): C requests a root problem A does not: {problem}");
            };
            assert!(
                *order_c <= order_a,
                "{name} ({route}): C requests {problem} through {order_c}, deeper than A's {order_a}"
            );
            if root_orders.len() < 64
                && route.starts_with("open_slot_threshold 5, separate_term_calls_above_bytes None")
            {
                root_orders.push((problem.clone(), *order_c, order_a));
            }
        }
    }
    set_integral_request_census(false);
    eprintln!("EVIDENCE {name}: root orders (C, A) {root_orders:?}");
    Compared {
        root: first_root.unwrap(),
        root_orders,
        keys: first.unwrap(),
    }
}

/// The primitive closed-trace fixture (the toy's child alone: a one-loop
/// ghost-one root whose source numerator `khat^2` gives a closed hatted trace
/// after the tensor reduction, and an external hatted square): C equals A on
/// every route and both equal the one-loop calibration (open pole
/// `kh2/(3 eps)`, constant `kbar2/6` in oracle units); C requests the root's
/// integrals through `1/eps` only, A through `eps^0`.
#[test]
fn c_against_a_primitive_closed_trace() {
    let compared = c_against_a("primitive", CHILD, ConstantCertificate::Complete, 0);
    let c = per_loop_factor(&rustred());
    let expected = (-&c * (ph2() / (Atom::num(3) * eps()) + pb2() / Atom::num(6))).expand();
    assert_keys_value(
        &direct(),
        &compared.keys,
        &expected,
        "primitive: the calibration",
    );
    assert!(
        compared.root_orders.iter().any(|(_, c, a)| c < a),
        "C requests a shallower window than A somewhere: {:?}",
        compared.root_orders
    );
}

/// The one-coloured-child convolution (graph (a) of the toy): C equals A on
/// every route, both equal the specification's open pole and projected
/// constant `-5/432 pb2` (oracle units).
#[test]
fn c_against_a_one_coloured_child() {
    let compared = c_against_a("graph (a)", GRAPH_A, ConstantCertificate::Complete, 0);
    let c = per_loop_factor(&rustred());
    let oracle = pb2() / (Atom::num(72) * eps())
        + ph2()
            * (Atom::num(1) / (Atom::num(36) * eps().pow(2))
                - Atom::num(5) / (Atom::num(216) * eps()))
        - Atom::num((5, 432)) * pb2();
    assert_keys_value(
        &direct(),
        &compared.keys,
        &(-(&c * &c) * oracle).expand(),
        "graph (a): open pole and -5/432",
    );
}

/// The source numerator of a toy graph replaced (vertex `vC`, the breaking
/// vertex), as text.
fn with_source(dot: &str, old: &str, new: &str) -> String {
    let replaced = dot.replace(old, new);
    assert_ne!(replaced, dot, "the fixture was rewritten");
    replaced
}

/// Explicit-power sources `eps^n x physical` (the source numerator times the
/// model's regulator to the power `n`, the physical part a barred square):
/// `n = 1` on the child (one loop) and on graph (a) (two loops), `n = 2` on
/// graph (a) (its only constant comes from the double pole of the two-loop
/// integral, a term `e^2 J`). C equals A on every route.
#[test]
fn c_against_a_explicit_powers() {
    let child_source = "vC [int_id=\"V_C\" dod=\"2\" num=\"Q(3,spenso::mink(UFO::dh,edge(3,1)))*Q(3,spenso::mink(UFO::dh,edge(3,1)))\"];";
    let a_source = "vC [int_id=\"V_C\" dod=\"2\" num=\"Q(5,spenso::mink(UFO::dh,edge(5,1)))*Q(5,spenso::mink(UFO::dh,edge(5,1)))\"];";
    let barred = |edge: u32, power: u32| {
        format!(
            "vC [int_id=\"V_C\" dod=\"2\" num=\"UFO::eps^{power}*Q({edge},spenso::mink(4,edge({edge},1)))*Q({edge},spenso::mink(4,edge({edge},1)))\"];"
        )
    };
    // one loop: eps x kbar.qbar (the child's external momentum, edge 0)
    let child1 = with_source(
        CHILD,
        child_source,
        "vC [int_id=\"V_C\" dod=\"2\" num=\"UFO::eps*Q(3,spenso::mink(4,edge(3,1)))*Q(0,spenso::mink(4,edge(3,1)))\"];",
    );
    let a1 = with_source(GRAPH_A, a_source, &barred(5, 1));
    // n = 2: eps^2 x qbar(5).qbar(4) (the two lines of the child: a non-zero subdivergence, so that the
    // two-loop integral has a double pole)
    let a2 = with_source(
        GRAPH_A,
        a_source,
        "vC [int_id=\"V_C\" dod=\"2\" num=\"UFO::eps^2*Q(5,spenso::mink(4,edge(5,1)))*Q(4,spenso::mink(4,edge(5,1)))\"];",
    );
    let one = c_against_a(
        "explicit power n=1, one loop",
        &child1,
        ConstantCertificate::Complete,
        0,
    );
    assert!(
        !one.keys.is_empty(),
        "eps x physical at one loop has a constant"
    );
    let two_one = c_against_a(
        "explicit power n=1, graph (a)",
        &a1,
        ConstantCertificate::Complete,
        0,
    );
    assert!(two_one.keys.contains_key(&(0, 0)));
    let two_two = c_against_a(
        "explicit power n=2, graph (a)",
        &a2,
        ConstantCertificate::Complete,
        0,
    );
    assert!(
        two_two.keys.contains_key(&(0, 0)),
        "eps^2 x physical at two loops has a constant (the double pole of the integral)"
    );
}

/// Mixed children: root coefficients that mix hatted and physical parts because of a coloured child
/// (its hatted open pole and its barred constant in one coefficient; graph (a)), and graph (a) with a
/// second hatted trace in the cograph (the toy's `eta_squared` graph: the coloured child times a
/// hatted square at a vertex outside it). C equals A on every route; at least one fixture has a mixed
/// coefficient (its projection at a higher power of `eps` than the whole), where the split saves an
/// order. The nested graph (three loops, an uncoloured child inside a coloured one) has a convergent
/// top with a divergent child: refused by both options (the direct method reads only a full root; it
/// was certified `zero_convergent_root` beside a non-zero key before).
#[test]
fn c_against_a_mixed_children() {
    let a = c_against_a(
        "graph (a) (mixed)",
        GRAPH_A,
        ConstantCertificate::Complete,
        0,
    );
    let e = c_against_a(
        "eta_squared (child and cograph trace)",
        ETA_SQUARED,
        ConstantCertificate::Complete,
        0,
    );
    assert!(
        a.root.mixed + e.root.mixed > 0,
        "a mixed hatted/physical root coefficient: {:?} {:?}",
        a.root,
        e.root
    );
    for option in [DirectOption::A, DirectOption::C] {
        let refusal = refused(NESTED, option);
        eprintln!(
            "EVIDENCE nested under {option:?}: {}",
            refusal.lines().take(3).collect::<Vec<_>>().join(" / ")
        );
        assert!(
            refusal.contains("the direct method reads only a full root"),
            "nested under {option:?}: {refusal}"
        );
    }
}

/// Graph (a) with a vector port across the coloured child's boundary (the fixture of the sewing
/// test): C equals A on every route.
#[test]
fn c_against_a_vector_port() {
    let ported = GRAPH_A
        .replace(
            "vA [int_id=\"V_A\" dod=\"2\" num=\"Q(3,spenso::mink(UFO::d,edge(3,1)))*Q(1,spenso::mink(UFO::d,edge(3,1)))\"];",
            "vA [int_id=\"V_A\" dod=\"2\" num=\"Q(1,spenso::mink(UFO::d,edge(2,1)))\"];",
        )
        .replace(
            "vD [int_id=\"V_D\" dod=\"0\" num=\"1\"];",
            "vD [int_id=\"V_D\" dod=\"0\" num=\"Q(4,spenso::mink(UFO::d,edge(2,1)))\"];",
        );
    assert_ne!(ported, GRAPH_A);
    c_against_a("vector port", &ported, ConstantCertificate::Complete, 0);
}

/// The error text of the evaluation of `dot` under `option`, which must be
/// refused.
fn refused(dot: &str, option: DirectOption) -> String {
    test_initialise().unwrap();
    let model = model();
    let mut graph = graph(dot, &model);
    let settings = direct_option_with(option, BmhvSchemeSettings::default());
    match evaluate_forest(&mut graph, &model, &settings, &ForestRequest::default()) {
        Ok(evaluation) => panic!("admitted under {option:?}: {:?}", evaluation.keys),
        Err(error) => format!("{error:?}"),
    }
}

/// A contraction the scheme's algebra cannot do, before OR after the
/// integration (the evidence for the late-contraction path; the planner's
/// fallback itself is tested in the crate: `direct_c_root_plan_...` and the
/// arithmetic of the late algebra): the source contracts the loop momentum
/// with an opaque hatted vector of the model's namespace, or two loop momenta
/// with an opaque hatted rank-2 tensor (its trace after the reduction). Both
/// are refused by BOTH options (the sites recorded: A's root projection, `P`
/// needs every hatted index contracted; under C the key writer's vocabulary,
/// the opaque head in the pole key, or the same projection). Such a
/// coefficient never reaches a readout, so C's planning on it cannot change a
/// value.
#[test]
fn uncontracted_structures_are_refused_by_both_options() {
    let child_source = "vC [int_id=\"V_C\" dod=\"2\" num=\"Q(3,spenso::mink(UFO::dh,edge(3,1)))*Q(3,spenso::mink(UFO::dh,edge(3,1)))\"];";
    let vector = with_source(
        CHILD,
        child_source,
        "vC [int_id=\"V_C\" dod=\"2\" num=\"Q(3,spenso::mink(UFO::dh,edge(3,1)))*Q(3,spenso::mink(UFO::dh,edge(3,1)))+Q(3,spenso::mink(UFO::dh,edge(3,2)))*UFO::{spenso::tensor}::optc_vector(spenso::mink(UFO::dh,edge(3,2)))\"];",
    );
    let trace = with_source(
        CHILD,
        child_source,
        "vC [int_id=\"V_C\" dod=\"2\" num=\"Q(3,spenso::mink(UFO::dh,edge(3,1)))*Q(3,spenso::mink(UFO::dh,edge(3,1)))+Q(3,spenso::mink(UFO::dh,edge(3,2)))*Q(3,spenso::mink(UFO::dh,edge(3,3)))*UFO::{spenso::tensor}::optc_late(spenso::mink(UFO::dh,edge(3,2)),spenso::mink(UFO::dh,edge(3,3)))\"];",
    );
    // both options refuse (`refused` panics on an admitted evaluation); the
    // sites are recorded: A's root projection, C's split certifies `P c = 0`
    // where a hatted external vector stands in the term, so C meets the key
    // writer's vocabulary or the projection at its terminal
    for (name, dot) in [("opaque vector", &vector), ("opaque trace", &trace)] {
        let a = refused(dot, DirectOption::A);
        let c = refused(dot, DirectOption::C);
        let first = |text: &str| text.lines().take(3).collect::<Vec<_>>().join(" / ");
        eprintln!("EVIDENCE {name}: A refused: {}", first(&a));
        eprintln!("EVIDENCE {name}: C refused: {}", first(&c));
    }
}

/// The integral orders of C against MATCHED tagged requests: B\* (the tagged
/// method, same B\* fields, same binary) on the same graphs, both prefactor
/// routes. Per scalar problem requested at the root's pairs by both methods
/// (matched: the same integral and loop monomial), C's order and B\*'s; the
/// problems requested by one method only are listed apart (unmatched). On
/// these fixtures (no fallback) every matched root request of C is at or
/// below B\*'s; the largest master order required is printed for both.
#[test]
fn c_orders_against_matched_tagged_requests() {
    test_initialise().unwrap();
    set_integral_request_census(true);
    let fixtures = [
        ("primitive", CHILD),
        ("graph (a)", GRAPH_A),
        ("eta_squared", ETA_SQUARED),
    ];
    for (name, dot) in fixtures {
        for open_slot_threshold in [0, 5] {
            let fields = BmhvSchemeSettings {
                open_slot_threshold,
                ..Default::default()
            };
            let tagged = UVgenerationSettings {
                lorentz_scheme: UvLorentzScheme::Bmhv(fields.clone()),
                renormalization_prescription: pole_part(),
                vakint: rustred(),
                ..Default::default()
            };
            // each method from an empty scalar memo: its master orders are its
            // own (the clears and the evaluations under the process lock)
            let b = {
                let _state = process_state();
                clear_scalar_integral_memo();
                evaluate(dot, &tagged, RecordLevel::None)
            };
            let c = evaluate_option_fresh(dot, DirectOption::C, &fields);
            let a = evaluate_option_fresh(dot, DirectOption::A, &fields);
            let rb = b.integral_requests.expect("B*'s census (asked for)");
            let rc = c.integral_requests.expect("C's census");
            let ra = a.integral_requests.expect("A's census (asked for)");
            assert_eq!(c.direct.unwrap().option_c.unwrap().fallbacks, 0);
            let mut matched = Vec::new();
            let mut only_c = Vec::new();
            for (problem, order_c) in &rc.root_scalar {
                match rb.root_scalar.get(problem) {
                    Some(order_b) => matched.push((problem.clone(), *order_c, *order_b)),
                    None => only_c.push((problem.clone(), *order_c)),
                }
            }
            let only_b: Vec<_> = rb
                .root_scalar
                .iter()
                .filter(|(problem, _)| !rc.root_scalar.contains_key(*problem))
                .collect();
            eprintln!(
                "ORDERS {name} (open_slot_threshold {open_slot_threshold}): root max C {:?} A {:?} B* {:?}; \
                 forest max C {:?} A {:?} B* {:?}; master (order, depth) C {:?} A {:?} B* {:?}; \
                 matched {} (C < B* on {}, C = B* on {}), unmatched C-only {} B*-only {}",
                rc.root_scalar_order_max(),
                ra.root_scalar_order_max(),
                rb.root_scalar_order_max(),
                rc.scalar_order_max(),
                ra.scalar_order_max(),
                rb.scalar_order_max(),
                rc.master_order_max,
                ra.master_order_max,
                rb.master_order_max,
                matched.len(),
                matched.iter().filter(|(_, c, b)| c < b).count(),
                matched.iter().filter(|(_, c, b)| c == b).count(),
                only_c.len(),
                only_b.len(),
            );
            for (problem, order_c, order_b) in &matched {
                eprintln!(
                    "ORDERS {name} {open_slot_threshold} matched C {order_c} B* {order_b} {problem}"
                );
                assert!(
                    order_c <= order_b,
                    "{name}: C requests {problem} through {order_c}, B* through {order_b}"
                );
            }
            for (problem, order_c) in &only_c {
                eprintln!(
                    "ORDERS {name} {open_slot_threshold} unmatched C-only {order_c} {problem}"
                );
            }
            for (problem, order_b) in &only_b {
                eprintln!(
                    "ORDERS {name} {open_slot_threshold} unmatched B*-only {order_b} {problem}"
                );
            }
        }
    }
    set_integral_request_census(false);
}
