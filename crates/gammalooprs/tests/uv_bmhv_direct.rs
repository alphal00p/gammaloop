//! Test 1 of the direct (coloured-vertex) method in the BMHV scheme, option A
//! (`UvLorentzScheme::BmhvDirect`), through GammaLoop's public forest entry
//! (`gammalooprs::uv::evaluation::evaluate_forest`), on the report's two-loop
//! toy (`tests/resources/uv_bmhv/toy_two_loop/`, the fixture of
//! `uv_bmhv_toy.rs`).
//!
//! Expected values (oracle units: Euclidean, `mu = 1`, `d = 4 - 2 eps`, measure
//! `exp(gamma_E eps) d^dk/pi^(d/2)` per loop; squares of the external momentum
//! `p^2 = pbar^2 + phat^2`), from the specification of the direct method and
//! `toy_values.json`:
//! - the child alone (`child.dot`, a ghost-one one-loop root): the child's
//!   tagged value `(kh2/3 + eta k2/6)/eps` at `eta = eps` is
//!   `kh2/(3 eps) + (kbar2 + kh2)/6`: the open pole `kh2/(3 eps)` and the
//!   projected constant `kbar2/6` (the one-loop calibration T1 = `1/6`);
//! - graph (a) alone: the tagged graph (a) plus the tagged-method-only contact
//!   graph (c') of `toy_values.json` at `eta = eps` (the direct method
//!   subtracts at the coloured child `-K F - P [F]_0`, which is B\*'s child
//!   subtraction minus the share that B\* returns through (c')): the open pole
//!   `pb2/(72 eps) + ph2 (1/(36 eps^2) - 5/(216 eps))` and the projected
//!   constant `-5/432 pb2` (computed independently; the child's constant
//!   inserted unprojected, `q^2` for `qbar^2`, gives B\*'s graph (a) value
//!   `-17/432` instead).
//!
//! Units and sign, exactly as `uv_bmhv_toy.rs` derives them: GammaLoop
//! returns `Z(G) = -K T Rbar G` (and, in the direct method, at a ghost-one
//! root the constant `-P [Rbar G]_0` with the same sign) for the integrand
//! written with Minkowski squares and propagators `1/q^2`; the per-loop
//! factor `c` is Vakint's `MSbar` normalisation over its `FMFTandMATAD`
//! normalisation at one loop and `mu = 1` (the ratio `i/(16 pi^2)`, exact, no
//! `O(eps)` term), times GammaLoop's additional normalisation; for every toy
//! graph the Wick rotation's sign times the sign of the Minkowski square of
//! the external momentum is `+1`, so `keys = -(c^L) x oracle` with every
//! square read as the Minkowski square, for the poles AND the constant (`c`
//! has no `O(eps)` part, so the constant converts with the same factor).
//!
//! Every comparison is BY VALUE through the engine's own functions
//! (`helpers/by_value.rs`).

use std::collections::BTreeMap;

use gammalooprs::{
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    processes::Amplitude,
    utils::GS,
    uv::{
        ApproximationType, BmhvSchemeSettings, CTRenormalizationRule, LorentzError,
        RenormalizationPrescriptionSettings, UVgenerationSettings, UvLorentzScheme,
        evaluation::{
            ConstantCertificate, ForestEvaluation, ForestRequest, KeyForm, RecordLevel,
            evaluate_forest,
        },
        lorentz::{BmhvDirectSettings, DirectOption},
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
const BUBBLE: &str = include_str!("resources/uv_bmhv/toy_two_loop/bubble_cal.dot");
const CHILD: &str = include_str!("resources/uv_bmhv/toy_two_loop/child.dot");
const GRAPH_C_PRIME: &str = include_str!("resources/uv_bmhv/toy_two_loop/graph_c_prime.dot");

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
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::BmhvDirect(BmhvDirectSettings {
            direct_option: DirectOption::A,
            publication_manifest_sha256: None,
            bmhv,
        }),
        renormalization_prescription: pole_part(),
        vakint: rustred(),
        ..Default::default()
    }
}

fn direct() -> UVgenerationSettings {
    direct_with(BmhvSchemeSettings::default())
}

/// Every route: both prefactor routes (`open_slot_threshold`
/// 0: every prefactor contracted first, the fallback `reduce_prefactor`; the
/// default 5: the open-slot `regulate_reduced`), `alias_loop_coefficients`
/// on and off, one call or one call per term (`Some(0)`).
fn routes() -> Vec<(String, UVgenerationSettings)> {
    let mut routes = Vec::new();
    for open_slot_threshold in [0, 5] {
        for alias_loop_coefficients in [false, true] {
            for separate_term_calls_above_bytes in [None, Some(0)] {
                routes.push((
                    format!(
                        "open_slot_threshold {open_slot_threshold}, alias_loop_coefficients \
                         {alias_loop_coefficients}, separate_term_calls_above_bytes \
                         {separate_term_calls_above_bytes:?}"
                    ),
                    direct_with(BmhvSchemeSettings {
                        open_slot_threshold,
                        alias_loop_coefficients,
                        separate_term_calls_above_bytes,
                        ..Default::default()
                    }),
                ));
            }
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

/// The one-loop calibration (T1 = 1/6) and the eta-free bubble: the child
/// alone, a ghost-one one-loop root, gives the open pole `kh2/(3 eps)` and
/// the projected constant `kbar2/6` in oracle units, certified complete; the
/// bubble (no source) gives its pole only, the constant not requested. On
/// every route. (The root-depth mutant, option A's extra root order removed,
/// loses the child's constant: its own closed hatted trace times the pole of
/// its integral.)
#[test]
fn direct_toy_one_loop_calibration() {
    test_initialise().unwrap();
    let c = per_loop_factor(&rustred());
    for (route, settings) in routes() {
        let child = evaluate(CHILD, &settings, RecordLevel::None);
        eprintln!(
            "EVIDENCE child ({route}): keys {:?} per-loop factor c = {c}",
            child.keys
        );
        assert_local(&child.keys);
        assert_eq!(child.key_form, KeyForm::BMHV_DIRECT, "{route}");
        let readout = child.direct.expect("the direct readout");
        assert_eq!(readout.option, DirectOption::A);
        assert_eq!(readout.constant, ConstantCertificate::Complete, "{route}");
        // oracle (kh2/(3 eps) + kbar2/6), keys = -c x oracle
        let expected = (-&c * (ph2() / (Atom::num(3) * eps()) + pb2() / Atom::num(6))).expand();
        assert_keys_value(
            &settings,
            &child.keys,
            &expected,
            &format!("the child alone ({route})"),
        );
        assert!(
            child.keys.contains_key(&(0, 0)),
            "the child's projected constant is present ({route})"
        );

        let bubble = evaluate(BUBBLE, &settings, RecordLevel::None);
        assert_local(&bubble.keys);
        assert_eq!(
            bubble.direct.expect("the direct readout").constant,
            ConstantCertificate::NotRequested,
            "{route}"
        );
        // oracle 1/eps, keys = -c x oracle: poles only
        assert_keys_value(
            &settings,
            &bubble.keys,
            &(-&c / eps()).expand(),
            &format!("the calibration bubble ({route})"),
        );
    }
}

/// Graph (a) ALONE in the direct method, option A: the open pole
/// `pb2/(72 eps) + ph2 (1/(36 eps^2) - 5/(216 eps))` and the projected
/// constant `-5/432 pb2` in oracle units (keys `-(c^2)` times them), on every
/// route, with identical keys on every route. The projection mutant (the
/// child's constant inserted unprojected) gives `-17/432` at `pb2` and fails
/// the constant key; the root-depth mutant loses the constant; the
/// child-order mutant (the child's constant taken one order off) changes it.
#[test]
fn direct_toy_graph_a() {
    test_initialise().unwrap();
    let c = per_loop_factor(&rustred());
    let scale = -(&c * &c);
    let oracle = pb2() / (Atom::num(72) * eps())
        + ph2()
            * (Atom::num(1) / (Atom::num(36) * eps().pow(2))
                - Atom::num(5) / (Atom::num(216) * eps()))
        - Atom::num((5, 432)) * pb2();
    let expected = (&scale * oracle).expand();
    let mut first: Option<(String, BTreeMap<(u32, u32), Atom>)> = None;
    for (route, settings) in routes() {
        let a = evaluate(GRAPH_A, &settings, RecordLevel::None);
        eprintln!(
            "EVIDENCE graph (a) ({route}): keys {:?} per-loop factor c = {c}",
            a.keys
        );
        assert_local(&a.keys);
        assert_eq!(a.key_form, KeyForm::BMHV_DIRECT, "{route}");
        assert_eq!(
            a.direct.expect("the direct readout").constant,
            ConstantCertificate::Complete,
            "{route}"
        );
        // the constant alone first: its own assertion for the mutants
        let constant = a.keys.get(&(0, 0)).cloned().unwrap_or(Atom::Zero);
        by_value::assert_value(
            &settings,
            &model(),
            &constant,
            &(&scale * Atom::num((-5, 432)) * pb2()).expand(),
            &format!("graph (a): the projected constant -5/432 pb2 ({route})"),
        );
        assert_keys_value(
            &settings,
            &a.keys,
            &expected,
            &format!("graph (a): open pole and projected constant ({route})"),
        );
        match &first {
            None => first = Some((route.clone(), a.keys.clone())),
            Some((first_route, keys)) => {
                by_value::assert_keys(
                    &settings,
                    &model(),
                    &a.keys,
                    keys,
                    &format!("graph (a): {route} against {first_route}"),
                );
            }
        }
    }
}

/// The element records of graph (a) in the direct method: the coloured child
/// is a `ColouredPolePart` element whose value carries its subtracted
/// projected constant (key `(0, 0)`: `-c x kbar2/6` with the child's external
/// momentum the parent's loop momentum) beside its pole; the top is a
/// `ColouredPolePart` element whose value is the graph's readout.
#[test]
fn direct_toy_graph_a_records() {
    test_initialise().unwrap();
    let a = evaluate(GRAPH_A, &direct(), RecordLevel::Elements);
    let coloured: Vec<_> = a
        .elements
        .iter()
        .filter(|element| element.prescription == Some(ApproximationType::ColouredPolePart))
        .collect();
    assert_eq!(coloured.len(), 2, "the child and the top are coloured");
    for element in &coloured {
        assert_eq!(element.ghost_number, 1);
        let value = element
            .value
            .as_ref()
            .expect("a coloured element has a value");
        assert!(value.keys().all(|(r, _)| *r == 0));
        assert!(
            value.contains_key(&(0, 0)),
            "a coloured element's value carries its projected constant: {value:?}"
        );
    }
    assert!(
        a.elements.iter().all(
            |element| element.prescription != Some(ApproximationType::PolePart)
                || element.ghost_number == 0
        ),
        "no ghost-one element is subtracted by the pole part alone"
    );
}

/// The sewing check end to end, BY VALUE: graph
/// (a) with a vector port across the coloured child's boundary: `vA`'s
/// `Q(3).Q(1)` split into `Q(3)^mu` at the child's vertex `vD` (edge 3 enters
/// the child there: the child's external momentum `k`) and `Q(1)_mu` at `vA`,
/// so the integrand is graph (a)'s and the child's projected constant has an
/// open barred index port. Oracle: the child's pole `-K[k^mu F] = -k^mu K[F]`
/// is graph (a)'s; its constant `-PiBar P[k^mu F]_0 = -kbar^mu P[F]_0` differs
/// from graph (a)'s `-k^mu P[F]_0` by `khat^mu P[F]_0`, whose contraction with
/// `p_mu` and integration give `phat^2` terms only, and the root's constant is
/// projected (no `phat`). So the constant `(0, 0)` is graph (a)'s `-5/432
/// pbar^2` and, with `phat^2` set to zero, every key is graph (a)'s
/// `pbar^2/(72 eps) - 5/432 pbar^2` (times `-c^2`). With the re-embedding the
/// constant is complete; the mutant without it is refused by the sewing check
/// (`UnembeddedBarredPort`); a wrong factor on the sewn constant changes the
/// value. Before: no value assertion (a doubled sewn constant passed).
#[test]
fn direct_toy_vector_port_is_re_embedded() {
    test_initialise().unwrap();
    let ported = GRAPH_A
        .replace(
            "vA [int_id=\"V_A\" dod=\"2\" num=\"Q(3,spenso::mink(UFO::d,edge(3,1)))*Q(1,spenso::mink(UFO::d,edge(3,1)))\"];",
            "vA [int_id=\"V_A\" dod=\"2\" num=\"Q(1,spenso::mink(UFO::d,edge(2,1)))\"];",
        )
        .replace(
            "vD [int_id=\"V_D\" dod=\"0\" num=\"1\"];",
            "vD [int_id=\"V_D\" dod=\"0\" num=\"Q(3,spenso::mink(UFO::d,edge(2,1)))\"];",
        );
    assert_ne!(ported, GRAPH_A, "the fixture was rewritten");
    let model = model();
    let mut graph = graph(&ported, &model);
    let evaluation = evaluate_forest(
        &mut graph,
        &model,
        &direct(),
        &ForestRequest {
            records: RecordLevel::None,
        },
    );
    let evaluation = match evaluation {
        Ok(evaluation) => evaluation,
        Err(error) => {
            let refused = error
                .chain()
                .find_map(|cause| cause.downcast_ref::<LorentzError>())
                .cloned();
            panic!("the ported graph (a) is refused: {refused:?} / {error:?}");
        }
    };
    assert_eq!(
        evaluation.direct.expect("the direct readout").constant,
        ConstantCertificate::Complete
    );
    assert_local(&evaluation.keys);
    eprintln!("EVIDENCE vector port: keys {:?}", evaluation.keys);
    let settings = direct();
    let c = per_loop_factor(&rustred());
    let scale = -(&c * &c);
    let constant = evaluation.keys.get(&(0, 0)).cloned().unwrap_or(Atom::Zero);
    by_value::assert_value(
        &settings,
        &model,
        &constant,
        &(&scale * Atom::num((-5, 432)) * pb2()).expand(),
        "the vector port: the projected constant -5/432 pb2",
    );
    let without_hatted: BTreeMap<(u32, u32), Atom> = evaluation
        .keys
        .iter()
        .map(|(key, value)| (*key, value.replace(ph2()).with(Atom::Zero).expand()))
        .filter(|(_, value)| !value.is_zero())
        .collect();
    let barred = (&scale * (pb2() / (Atom::num(72) * eps()) - Atom::num((5, 432)) * pb2())).expand();
    assert_keys_value(&settings, &without_hatted, &barred, "the vector port: the pbar^2 parts of graph (a)");
}

/// The settings of the direct method: the nested spelling, the option required, the option
/// recorded; option C admitted, a role rule refused (the direct method writes its own colour).
#[test]
fn direct_settings_and_refusals() {
    test_initialise().unwrap();
    let parsed: UvLorentzScheme = serde_json::from_str(
        r#"{"scheme": "bmhv_direct", "direct_option": "A", "bmhv": {"open_slot_threshold": 0}}"#,
    )
    .unwrap();
    let UvLorentzScheme::BmhvDirect(settings) = &parsed else {
        panic!("not the direct method: {parsed:?}");
    };
    assert_eq!(settings.direct_option, DirectOption::A);
    assert_eq!(settings.bmhv.open_slot_threshold, 0);
    assert!(
        serde_json::from_str::<UvLorentzScheme>(r#"{"scheme": "bmhv_direct"}"#).is_err(),
        "the option is required"
    );
    assert!(
        serde_json::from_str::<UvLorentzScheme>(
            r#"{"scheme": "bmhv_direct", "direct_option": "A", "open_slot_threshold": 0}"#
        )
        .is_err(),
        "an unknown field is refused"
    );
    let text = serde_json::to_string(&parsed).unwrap();
    assert!(text.contains("\"bmhv_direct\"") && text.contains("\"direct_option\":\"A\""));

    let model = model();
    let refused = |settings: &UVgenerationSettings| -> LorentzError {
        let mut graph = graph(GRAPH_A, &model);
        match evaluate_forest(&mut graph, &model, settings, &ForestRequest::default()) {
            Ok(_) => panic!("admitted"),
            Err(error) => error
                .chain()
                .find_map(|cause| cause.downcast_ref::<LorentzError>())
                .cloned()
                .unwrap_or_else(|| panic!("not a LorentzError: {error:?}")),
        }
    };
    let mut option_c = direct();
    let UvLorentzScheme::BmhvDirect(settings) = &mut option_c.lorentz_scheme else {
        unreachable!()
    };
    settings.direct_option = DirectOption::C;
    // option C is admitted; its values against option A are the tests of `uv_bmhv_direct_c.rs`
    let mut graph = graph(GRAPH_A, &model);
    let evaluated = evaluate_forest(&mut graph, &model, &option_c, &ForestRequest::default())
        .expect("option C is admitted");
    assert_eq!(
        evaluated.direct.expect("the direct readout").option,
        DirectOption::C
    );
    let mut role_rule = direct();
    role_rule.renormalization_prescription.overrides = vec![CTRenormalizationRule {
        ct_identifier: CTIdentifier {
            vertex_roles: Some(["breaking".to_string()].into()),
            ..Default::default()
        },
        prescription: ApproximationType::Unsubtracted,
    }];
    assert!(
        matches!(refused(&role_rule), LorentzError::DirectPrescription { .. }),
        "a role rule is refused in the direct method"
    );
}

/// The coupling guard of the direct method sits in its one graph admission
/// (`UvLorentzScheme::admit_graph`): a coupling whose expression in the input
/// parameters holds a forest symbol is refused by name
/// (`LorentzError::CouplingWithForestSymbol`) where the graph writes it in a
/// vertex numerator (the fixture of `uv_bmhv_toy.rs`,
/// `bmhv_refuses_a_coupling_with_the_tag_by_name`: graph (c') with the toy's
/// `GC_HATDELTA1` as `gX (1 + eta)`, `gX dh`, `gX d`, and `gX p` with an
/// internal parameter `p = 1 + eps` or `p = eta`). A coupling in the projector
/// or the overall factor (`GC_CTFIN` as `gX (1 + eta)`, written there only) is
/// refused by name in both BMHV methods by the weight check, which runs first
/// (a graph weight holds numbers, the regulator, pi and e only:
/// `DimensionInPrefactor`, `unknown_symbol`); the guard's own scan of the two
/// weights (the direct method's) is defence in depth, tested on the graph
/// directly in `uv::evaluation`'s unit tests. The public Rust entry
/// `AmplitudeGraph::renormalization_part`, which skips the records path,
/// refuses the direct method by name (`LorentzError::DirectAtLibraryEntry`),
/// the tag-free control included. Control: graph (c') with the tag-free
/// coupling `gX (1 + gX)` is computed by the forest evaluation. The guard's own
/// test is on the graph admission itself, with the original couplings
/// (`uv::evaluation`'s unit test
/// `the_direct_graph_admission_refuses_a_coupling_with_the_tag`): through the
/// evaluation, its scan after the admission would refuse the same coupling.
#[test]
fn direct_coupling_guard_and_the_public_entry() {
    test_initialise().unwrap();
    let with_coupling = |name: &str, expression: &str, internal: Option<&str>| -> Model {
        let mut value: serde_json::Value = serde_json::from_str(MODEL).unwrap();
        let coupling = value["couplings"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|coupling| coupling["name"] == name)
            .unwrap();
        coupling["expression"] = expression.into();
        if let Some(definition) = internal {
            value["parameters"].as_array_mut().unwrap().push(serde_json::json!({
                "name": "pHidden", "lhablock": null, "lhacode": null, "nature": "internal",
                "parameter_type": "real", "value": [1.0, 0.0], "expression": definition
            }));
        }
        Model::from_json(&value.to_string()).unwrap()
    };
    let refusal_of = |dot: &str, model: &Model, settings: &UVgenerationSettings| -> Option<LorentzError> {
        let mut graph = graph(dot, model);
        evaluate_forest(&mut graph, model, settings, &ForestRequest::default())
            .err()
            .and_then(|error| error.chain().find_map(|cause| cause.downcast_ref::<LorentzError>()).cloned())
    };
    let guarded = |found: &Option<LorentzError>, coupling: &str, symbol: &str| {
        matches!(found, Some(LorentzError::CouplingWithForestSymbol { coupling: c, symbol: s, .. })
            if c == coupling && s == symbol)
    };
    for (expression, internal, symbol) in [
        ("gX*(1+eta)", None, "eta"),
        ("gX*dh", None, "dh"),
        ("gX*d", None, "d"),
        ("gX*pHidden", Some("1+eps"), "eps"),
        ("gX*pHidden", Some("eta"), "eta"),
    ] {
        let found = refusal_of(GRAPH_C_PRIME, &with_coupling("GC_HATDELTA1", expression, internal), &direct());
        assert!(
            guarded(&found, "GC_HATDELTA1", symbol),
            "{expression} ({internal:?}): the refusal names the coupling and '{symbol}': {found:?}"
        );
    }
    let tagged = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
        renormalization_prescription: pole_part(),
        vakint: rustred(),
        ..Default::default()
    };
    let in_projector = GRAPH_C_PRIME.replace("  projector = \"1\";", "  projector = \"UFO::GC_CTFIN\";");
    let in_overall_factor = GRAPH_C_PRIME.replace("  overall_factor = \"1\";", "  overall_factor = \"UFO::GC_CTFIN\";");
    let weight_tagged = with_coupling("GC_CTFIN", "gX*(1+eta)", None);
    for (what, dot) in [("the projector", &in_projector), ("the overall factor", &in_overall_factor)] {
        assert_ne!(dot, GRAPH_C_PRIME, "{what}: the fixture was rewritten");
        for (scheme, settings) in [("direct", &direct()), ("tagged", &tagged)] {
            let found = refusal_of(dot, &weight_tagged, settings);
            assert!(
                matches!(&found, Some(LorentzError::DimensionInPrefactor { class, .. }) if class == "unknown_symbol"),
                "{what} ({scheme}): the weight check refuses the coupling by name before the guard: {found:?}"
            );
        }
    }
    for model in [with_coupling("GC_HATDELTA1", "gX*(1+gX)", None), with_coupling("GC_HATDELTA1", "gX*(1+eta)", None)] {
        let mut amplitude = Amplitude::from_graph_list("c_prime", vec![graph(GRAPH_C_PRIME, &model)]).unwrap();
        let error = amplitude.graphs[0]
            .renormalization_part(&model, &direct())
            .expect_err("the public Rust entry refuses the direct method");
        assert!(
            matches!(
                error.chain().find_map(|cause| cause.downcast_ref::<LorentzError>()),
                Some(LorentzError::DirectAtLibraryEntry { .. })
            ),
            "the public Rust entry's refusal by name: {error:?}"
        );
    }
    let control = with_coupling("GC_HATDELTA1", "gX*(1+gX)", None);
    let mut graph_control = graph(GRAPH_C_PRIME, &control);
    evaluate_forest(&mut graph_control, &control, &direct(), &ForestRequest::default())
        .expect("graph (c') with a tag-free coupling is computed in the direct method");
}

/// A ghost-one graph whose top is convergent (a triangle of three `H` lines
/// with the source vertex `V_C` and numerator 1: degree `4 - 6 = -2`): not a
/// forest element, no root counterterm; the direct readout certifies its
/// (empty) keys as `zero_convergent_root`, and the tagged method has no keys
/// either.
#[test]
fn direct_convergent_ghost_one_root() {
    test_initialise().unwrap();
    let triangle = r#"digraph toy_triangle {
  num = "1";
  overall_factor = "1";
  overall_factor_evaluated = "1";
  projector = "1";
  vD1 [int_id="V_D" dod="0" num="1"];
  vD2 [int_id="V_D" dod="0" num="1"];
  vC [int_id="V_C" dod="0" num="1"];
  ext0 [style=invis];
  ext1 [style=invis];
  ext2 [style=invis];
  ext0 -> vD1 [id=0 dir=none sink="{ufo_order:0}" dod="-2" num="1" particle="F"];
  ext1 -> vD2 [id=1 dir=none sink="{ufo_order:0}" dod="-2" num="1" particle="F"];
  ext2 -> vC [id=2 dir=none sink="{ufo_order:0}" dod="-2" num="1" particle="G"];
  vD1 -> vD2 [id=3 dir=none source="{ufo_order:1}" sink="{ufo_order:1}" dod="-2" lmb_id="0" num="1" particle="H"];
  vD2 -> vC [id=4 dir=none source="{ufo_order:2}" sink="{ufo_order:1}" dod="-2" num="1" particle="H"];
  vC -> vD1 [id=5 dir=none source="{ufo_order:2}" sink="{ufo_order:2}" dod="-2" num="1" particle="H"];
}
"#;
    let evaluation = evaluate(triangle, &direct(), RecordLevel::Elements);
    assert_eq!(
        evaluation.direct.expect("the direct readout").constant,
        ConstantCertificate::ZeroConvergentRoot
    );
    assert!(evaluation.keys.is_empty(), "keys {:?}", evaluation.keys);
    let tagged = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
        ..direct()
    };
    let tagged = evaluate(triangle, &tagged, RecordLevel::None);
    assert!(tagged.keys.is_empty(), "tagged keys {:?}", tagged.keys);
    assert!(tagged.direct.is_none());
}

/// The child with an open EXTERNAL Lorentz index (the open slot of every vector
/// leg of the Standard Model): `child.dot` with the external momentum `Q(0)^mu`
/// of its leg `F` in the numerator of `vD`, the index `mu` open. Its value is
/// `p^mu` times the child's: the open pole `p^mu kh2/(3 eps)` (full `p^mu`) and
/// the projected constant `P[p^mu (kbar2 + kh2)/6] = pbar^mu kbar2/6` (oracle
/// units; keys `-c` times them). The constant is re-embedded (`E = PiBar P`) so
/// that its open slot is the full slot of the pole: before the fix the root's
/// sum of the pole (`mink(d, mu)`) and the unembedded constant (`mink(4, mu)`)
/// was refused by the tensor inference ("tensor summands do not have compatible
/// tensor interfaces"). The element record of the top carries the same value.
#[test]
fn direct_child_with_an_open_external_index() {
    test_initialise().unwrap();
    let c = per_loop_factor(&rustred());
    let vector = CHILD.replace(
        "vD [int_id=\"V_D\" dod=\"0\" num=\"1\"];",
        "vD [int_id=\"V_D\" dod=\"1\" num=\"Q(0,spenso::mink(UFO::d,hedge(0,9)))\"];",
    );
    assert_ne!(vector, CHILD, "the fixture was rewritten");
    // an external slot's label as the engine writes it (`hedge(<integer>, <integer>)`, the
    // form the key guard admits), parsed as GammaLoop's DOT reader parses it
    let mu = || Atom::parse("hedge(0,9)", "gammalooprs", Default::default()).unwrap();
    let full = Minkowski {}.to_symbolic([Atom::var(GS.dim), mu()]);
    let x = || Atom::var(symbol!("uv_bmhv_direct::x"));
    let barred_dummy = Minkowski {}.to_symbolic([Atom::num(4), x()]);
    let p_full = symbolica::function!(GS.external_mom, 0, &full);
    // pbar^mu = PiBar(mink(d, mu), mink(4, x)) P(0, mink(4, x))
    let p_bar = symbolica::function!(idenso::dirac::BMHV.bar, &full, &barred_dummy)
        * symbolica::function!(GS.external_mom, 0, &barred_dummy);
    for (route, settings) in routes() {
        let model = model();
        let mut graph = graph(&vector, &model);
        let evaluation = evaluate_forest(
            &mut graph,
            &model,
            &settings,
            &ForestRequest {
                records: RecordLevel::Elements,
            },
        )
        .unwrap_or_else(|error| panic!("the child with an open index ({route}): {error:?}"));
        eprintln!(
            "EVIDENCE vector child ({route}): keys {:?}",
            evaluation.keys
        );
        assert_eq!(
            evaluation.direct.expect("the direct readout").constant,
            ConstantCertificate::Complete,
            "{route}"
        );
        let constant = evaluation.keys.get(&(0, 0)).cloned().unwrap_or(Atom::Zero);
        by_value::assert_value(
            &settings,
            &model,
            &constant,
            &(-&c * &p_bar * pb2() / Atom::num(6)).expand(),
            &format!("the vector child: the projected constant pbar^mu kbar2/6 ({route})"),
        );
        let expected =
            (-&c * (&p_full * ph2() / (Atom::num(3) * eps()) + &p_bar * pb2() / Atom::num(6)))
                .expand();
        assert_keys_value(
            &settings,
            &evaluation.keys,
            &expected,
            &format!("the vector child: open pole and projected constant ({route})"),
        );
        // the top's element value: the same value written in the edge momentum
        // `Q(0)` of the external leg (element values use the graph's edge momenta:
        // `qbar`, `qhat`), in the building blocks
        let top = evaluation
            .elements
            .iter()
            .find(|element| element.loops == 1)
            .and_then(|element| element.value.clone())
            .expect("the top's element value");
        let q_full = symbolica::function!(GS.emr_mom, 0, &full);
        let q_bar = symbolica::function!(idenso::dirac::BMHV.bar, &full, &barred_dummy)
            * symbolica::function!(GS.emr_mom, 0, &barred_dummy);
        let q_square = |dimension: Atom| {
            let q = symbolica::function!(GS.emr_mom, 0, Minkowski {}.to_symbolic([dimension]));
            symbolica::function!(SPENSO_TAG.dot, &q, &q)
        };
        let element_expected = (-&c
            * (&q_full * q_square(Atom::var(ufo("dh"))) / (Atom::num(3) * eps())
                + &q_bar * q_square(Atom::num(4)) / Atom::num(6)))
            .expand();
        assert_keys_value(
            &settings,
            &top,
            &element_expected,
            &format!("the vector child: the top's element value ({route})"),
        );
    }
}

/// A two-loop ghost-one graph whose top is CONVERGENT but which holds the
/// divergent coloured child: graph (a) with two more `V_A` vertices on the
/// outer loop (seven propagators, degree `8 - 14 + 2 = -4`), the child `vD =>
/// vC` (degree 2) unchanged. The top is not a forest element, so the forest's
/// only terminal is the child; the tagged method's readout writes the child's
/// own integrated pole as the graph's keys. The direct method reads only a full
/// root and refuses the graph by name; before the fix it certified
/// `zero_convergent_root` beside non-empty keys (the child's pole) and a
/// constant cut at `kmax = -1`.
#[test]
fn direct_convergent_top_with_a_divergent_child_is_refused() {
    test_initialise().unwrap();
    let convergent = r#"digraph toy_convergent_top {
  num = "1";
  overall_factor = "1";
  overall_factor_evaluated = "1";
  projector = "1";
  vA1 [int_id="V_A" dod="0" num="1"];
  vA2 [int_id="V_A" dod="0" num="1"];
  vA3 [int_id="V_A" dod="0" num="1"];
  vB [int_id="V_B" dod="0" num="1"];
  vC [int_id="V_C" dod="2" num="Q(9,spenso::mink(UFO::dh,edge(9,1)))*Q(9,spenso::mink(UFO::dh,edge(9,1)))"];
  vD [int_id="V_D" dod="0" num="1"];
  ext0 [style=invis];
  ext1 [style=invis];
  ext2 [style=invis];
  ext3 [style=invis];
  ext0 -> vB [id=0 dir=none sink="{ufo_order:0}" dod="-2" num="1" particle="G"];
  vA1 -> ext1 [id=1 dir=none source="{ufo_order:0}" dod="-2" num="1" particle="E"];
  vA2 -> ext2 [id=2 dir=none source="{ufo_order:0}" dod="-2" num="1" particle="E"];
  vA3 -> ext3 [id=3 dir=none source="{ufo_order:0}" dod="-2" num="1" particle="E"];
  vB -> vA1 [id=4 dir=none source="{ufo_order:2}" sink="{ufo_order:2}" dod="-2" num="1" particle="S"];
  vA1 -> vA2 [id=5 dir=none source="{ufo_order:1}" sink="{ufo_order:1}" dod="-2" num="1" particle="F"];
  vA2 -> vA3 [id=6 dir=none source="{ufo_order:2}" sink="{ufo_order:2}" dod="-2" num="1" particle="S"];
  vA3 -> vD [id=7 dir=none source="{ufo_order:1}" sink="{ufo_order:0}" dod="-2" lmb_id="0" num="1" particle="F"];
  vD -> vC [id=8 dir=none source="{ufo_order:1}" sink="{ufo_order:1}" dod="-2" lmb_id="1" num="1" particle="H"];
  vD -> vC [id=9 dir=none source="{ufo_order:2}" sink="{ufo_order:2}" dod="-2" num="1" particle="H"];
  vB -> vC [id=10 dir=none source="{ufo_order:1}" sink="{ufo_order:0}" dod="-2" num="1" particle="G"];
}
"#;
    let model = model();
    // the tagged method on the same graph (its readout is not asserted: no accepted record is such
    // a graph)
    let tagged = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
        ..direct()
    };
    let mut tagged_graph = graph(convergent, &model);
    let tagged = evaluate_forest(
        &mut tagged_graph,
        &model,
        &tagged,
        &ForestRequest {
            records: RecordLevel::Elements,
        },
    );
    match &tagged {
        Ok(evaluation) => eprintln!(
            "EVIDENCE convergent top, tagged method: keys {:?}; elements {:?}",
            evaluation.keys,
            evaluation
                .elements
                .iter()
                .map(|element| (element.loops, element.dod, element.prescription))
                .collect::<Vec<_>>()
        ),
        Err(error) => eprintln!("EVIDENCE convergent top, tagged method: refused {error:?}"),
    }
    let mut direct_graph = graph(convergent, &model);
    match evaluate_forest(
        &mut direct_graph,
        &model,
        &direct(),
        &ForestRequest {
            records: RecordLevel::Elements,
        },
    ) {
        Ok(evaluation) => panic!(
            "the convergent top with a divergent child is admitted: certificate {:?}, keys {:?}",
            evaluation.direct, evaluation.keys
        ),
        Err(error) => {
            let refusal = error
                .chain()
                .find_map(|cause| cause.downcast_ref::<LorentzError>())
                .cloned();
            // by the variant's name (the test also compiles against the engine
            // before the fix, for the failing-before run)
            assert!(
                format!("{refusal:?}").starts_with("Some(ConvergentRootWithDivergentChild"),
                "refused, but not by name: {error:?}"
            );
        }
    }
}

/// A forest that is not integrated (`generate_integrated = false`) or not
/// subtracted (`subtract_uv = false`) never gives a certified constant: the
/// child alone, whose calibrated constant is non-zero, is refused by name under
/// either setting. Before the fix it returned empty keys with the certificate
/// `complete`.
#[test]
fn direct_skipped_integration_or_subtraction_is_refused() {
    test_initialise().unwrap();
    let model = model();
    for (what, settings) in [
        (
            "generate_integrated = false",
            UVgenerationSettings {
                generate_integrated: false,
                ..direct()
            },
        ),
        (
            "subtract_uv = false",
            UVgenerationSettings {
                subtract_uv: false,
                ..direct()
            },
        ),
    ] {
        let mut child = graph(CHILD, &model);
        match evaluate_forest(
            &mut child,
            &model,
            &settings,
            &ForestRequest {
                records: RecordLevel::None,
            },
        ) {
            Ok(evaluation) => panic!(
                "{what}: admitted with certificate {:?} and keys {:?}",
                evaluation.direct, evaluation.keys
            ),
            Err(error) => {
                let refusal = error
                    .chain()
                    .find_map(|cause| cause.downcast_ref::<LorentzError>())
                    .cloned();
                assert!(
                    format!("{refusal:?}").starts_with("Some(DirectSkipsForest"),
                    "{what}: refused, but not by name: {error:?}"
                );
            }
        }
    }
}

/// The admission of the direct method's numerators: a source numerator that is
/// not a polynomial in the regulator with non-negative integer powers (`1/eps`,
/// `log(eps)`), the evanescent tag in a vertex or edge numerator or in a weight
/// of the graph (its numerator prefactor, projector, overall factor) are
/// refused by name; a symbols override is refused, and under a model that
/// declares other names (tag `rho`, regulator `rho2`) the tag and `1/rho2` are
/// refused by those names; before the fixes all were admitted (the tag only met
/// the key guard after the integration, and not at all when it cancelled).
#[test]
fn direct_numerators_admission() {
    test_initialise().unwrap();
    let source = "vC [int_id=\"V_C\" dod=\"2\" num=\"Q(3,spenso::mink(UFO::dh,edge(3,1)))*Q(3,spenso::mink(UFO::dh,edge(3,1)))\"];";
    let with_source = |numerator: &str| {
        CHILD.replace(
            source,
            &format!("vC [int_id=\"V_C\" dod=\"2\" num=\"{numerator}\"];"),
        )
    };
    let hatted = "Q(3,spenso::mink(UFO::dh,edge(3,1)))*Q(3,spenso::mink(UFO::dh,edge(3,1)))";
    let model = model();
    let refusal = |dot: &str, settings: &UVgenerationSettings| -> String {
        assert_ne!(dot, CHILD, "the fixture was rewritten");
        let mut graph = graph(dot, &model);
        match evaluate_forest(&mut graph, &model, settings, &ForestRequest::default()) {
            Ok(evaluation) => format!("admitted with keys {:?}", evaluation.keys),
            Err(error) => {
                let refusal = error
                    .chain()
                    .find_map(|cause| cause.downcast_ref::<LorentzError>())
                    .cloned();
                format!("{refusal:?}")
            }
        }
    };
    for (what, dot) in [
        ("1/eps in the source", with_source(&format!("UFO::eps^-1*{hatted}"))),
        ("log(eps) in the source", with_source(&format!("log(UFO::eps)*{hatted}"))),
        ("the tag in the source", with_source(&format!("UFO::eta*{hatted}"))),
        (
            "the tag in a vertex",
            CHILD.replace(
                "vD [int_id=\"V_D\" dod=\"0\" num=\"1\"];",
                "vD [int_id=\"V_D\" dod=\"0\" num=\"1+UFO::eta\"];",
            ),
        ),
        (
            "the tag in an edge",
            CHILD.replace(
                "vD -> vC [id=3 dir=none source=\"{ufo_order:2}\" sink=\"{ufo_order:2}\" dod=\"-2\" num=\"1\"",
                "vD -> vC [id=3 dir=none source=\"{ufo_order:2}\" sink=\"{ufo_order:2}\" dod=\"-2\" num=\"UFO::eta\"",
            ),
        ),
        // The graph's three weights through the same check
        ("the tag in the numerator prefactor", CHILD.replace("  num = \"1\";", "  num = \"UFO::eta\";")),
        ("the tag in the projector", CHILD.replace("  projector = \"1\";", "  projector = \"UFO::eta\";")),
        (
            "the tag in the overall factor",
            CHILD
                .replace("  overall_factor = \"1\";", "  overall_factor = \"UFO::eta\";")
                .replace("  overall_factor_evaluated = \"1\";", "  overall_factor_evaluated = \"UFO::eta\";"),
        ),
    ] {
        let found = refusal(&dot, &direct());
        assert!(
            found.starts_with("Some(DirectNumerator"),
            "{what}: not refused by name: {found}"
        );
    }
    // The direct method takes its four symbols from the model's `regularization` block only. A symbols override is
    // refused by name, even one that repeats the model's names (before: an override contradicting the model was
    // refused, one agreeing with it admitted).
    let overridden = direct_with(BmhvSchemeSettings {
        symbols: Some(gammalooprs::uv::BmhvSymbols {
            epsilon: "eps".into(),
            dimension: "d".into(),
            hat_dimension: "dh".into(),
            evanescent_tag: "eta".into(),
        }),
        ..Default::default()
    });
    let found = refusal(&with_source(&format!("(1+UFO::eps)*{hatted}")), &overridden);
    assert!(
        found.starts_with("Some(DirectSymbolOverrideRefused"),
        "a symbols override in the direct method: {found}"
    );
    // The model's own names are the ones the scheme maps and guards (tested on a model that declares them): with the
    // tag declared `rho` and the regulator `rho2`, the tag `rho` and `1/rho2` in the source are refused by name, as
    // `eta` and `1/eps` are under the toy model's own block.
    let renamed = {
        let mut value: serde_json::Value = serde_json::from_str(MODEL).unwrap();
        value["regularization"]["evanescent_tag"] = "rho".into();
        value["regularization"]["epsilon"] = "rho2".into();
        // the model's Laurent couplings are in its regulator (the model's validation)
        for coupling in value["couplings"].as_array_mut().unwrap() {
            if coupling.get("laurent").is_some() {
                coupling["laurent"]["variable"] = "rho2".into();
                let expression = coupling["expression"].as_str().unwrap().replace("eps", "rho2");
                coupling["expression"] = expression.into();
            }
        }
        Model::from_json(&value.to_string()).unwrap()
    };
    for (what, dot) in [
        ("the model's tag rho in the source", with_source(&format!("UFO::rho*{hatted}"))),
        ("1/rho2, the model's regulator, in the source", with_source(&format!("UFO::rho2^-1*{hatted}"))),
    ] {
        let mut graph = graph(&dot, &renamed);
        let found = match evaluate_forest(&mut graph, &renamed, &direct(), &ForestRequest::default()) {
            Ok(evaluation) => format!("admitted with keys {:?}", evaluation.keys),
            Err(error) => format!(
                "{:?}",
                error.chain().find_map(|cause| cause.downcast_ref::<LorentzError>()).cloned()
            ),
        };
        assert!(found.starts_with("Some(DirectNumerator"), "{what}: not refused by name: {found}");
    }
}

/// An explicit power of the regulator in a source numerator is admitted and
/// kept through the window: with the source numerator `X = Qbar(3).Qbar(1)`
/// (barred, so `P` keeps it whole) the child's pole is `K/eps`; with `eps X`
/// the pole is gone and the projected constant is `P[K] = K`, by value against
/// the engine's own key of `X`. (`X` itself is not a valid source: `P X != 0`
/// at `eps^0`, so its constant holds `K log(mu^2/mUV^2)`; `eps X` is one, and
/// its keys are local.)
#[test]
fn direct_explicit_eps_in_a_source_numerator_is_kept() {
    test_initialise().unwrap();
    let source = "vC [int_id=\"V_C\" dod=\"2\" num=\"Q(3,spenso::mink(UFO::dh,edge(3,1)))*Q(3,spenso::mink(UFO::dh,edge(3,1)))\"];";
    let barred = "Q(3,spenso::mink(4,edge(3,1)))*Q(1,spenso::mink(4,edge(3,1)))";
    let x = CHILD.replace(
        source,
        &format!("vC [int_id=\"V_C\" dod=\"2\" num=\"{barred}\"];"),
    );
    let eps_x = CHILD.replace(
        source,
        &format!("vC [int_id=\"V_C\" dod=\"2\" num=\"UFO::eps*{barred}\"];"),
    );
    assert_ne!(x, CHILD);
    let settings = direct();
    let plain = evaluate(&x, &settings, RecordLevel::None);
    let scaled = evaluate(&eps_x, &settings, RecordLevel::None);
    eprintln!(
        "EVIDENCE explicit eps: X keys {:?}; eps X keys {:?}",
        plain.keys, scaled.keys
    );
    for evaluation in [&plain, &scaled] {
        assert_eq!(
            evaluation.direct.expect("the direct readout").constant,
            ConstantCertificate::Complete
        );
    }
    // `eps X` is a valid source (`P[eps X] = 0` at `eps^0`, N1): its keys are local.
    // `X` alone is not (its barred pole survives `P`), so its own constant carries
    // the IR rearrangement's `log(mu^2/mUV^2)` times the pole: not asserted local.
    assert_local(&scaled.keys);
    assert_local(&BTreeMap::from([(
        (0, 1),
        plain.keys.get(&(0, 1)).cloned().unwrap_or(Atom::Zero),
    )]));
    let pole = plain.keys.get(&(0, 1)).cloned().expect("X has a simple pole");
    assert!(!pole.is_zero());
    assert!(
        scaled.keys.keys().all(|(_, k)| *k == 0),
        "eps X has no pole: {:?}",
        scaled.keys
    );
    by_value::assert_value(
        &settings,
        &model(),
        scaled.keys.get(&(0, 0)).unwrap_or(&Atom::Zero),
        &pole,
        "the constant of eps X is the (barred) pole of X",
    );
}

/// The support-level checks of the coloured elements (C1 on each coloured
/// element's projected constant, before and after the mass identification):
/// graph (a) (an evanescent source) has every coloured element clean in both
/// states; with the child's source replaced by a BARRED numerator
/// `Qbar(5).Qbar(4)` (not a valid source: its pole is four- dimensional, so the
/// child's constant keeps the IR rearrangement's `log(mu^2/mUV^2)`, a known
/// defect) the child's element is flagged
/// (logarithm) after AND before the identification, which the graph's own
/// checks do not read. Before the fix no element-level check existed.
#[test]
fn direct_coloured_elements_carry_their_checks() {
    test_initialise().unwrap();
    let settings = direct();
    let clean = evaluate(GRAPH_A, &settings, RecordLevel::Elements);
    assert_eq!(clean.direct_element_checks.len(), 2, "the child and the top");
    for checks in &clean.direct_element_checks {
        assert!(checks.is_clean(), "graph (a): {checks:?}");
    }
    let defect = GRAPH_A.replace(
        "vC [int_id=\"V_C\" dod=\"2\" num=\"Q(5,spenso::mink(UFO::dh,edge(5,1)))*Q(5,spenso::mink(UFO::dh,edge(5,1)))\"];",
        "vC [int_id=\"V_C\" dod=\"2\" num=\"Q(5,spenso::mink(4,edge(5,1)))*Q(4,spenso::mink(4,edge(5,1)))\"];",
    );
    assert_ne!(defect, GRAPH_A, "the fixture was rewritten");
    let flagged = evaluate(&defect, &settings, RecordLevel::Elements);
    let child = flagged
        .direct_element_checks
        .iter()
        .find(|checks| checks.support.len() == 2)
        .expect("the one-loop coloured child");
    eprintln!("EVIDENCE barred source: child checks {child:?}");
    assert!(child.checks.logarithm, "after the identification: {child:?}");
    assert!(
        child.checks_before_mass_identification.logarithm,
        "before the identification: {child:?}"
    );
    assert!(!child.checks_before_mass_identification.auxiliary_mass, "auxiliary masses are expected before");
}

