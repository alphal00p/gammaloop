//! Test 3 of the direct (coloured-vertex) method in the BMHV scheme, option A, on the toy
//! model of `tests/resources/uv_bmhv/toy_two_loop/`, through GammaLoop's
//! public forest entry (`gammalooprs::uv::evaluation::evaluate_forest`), on
//! both prefactor routes (`open_slot_threshold` 0 and 5):
//!
//! - (a) products: the disjoint pair (`records/disjoint_pair.dot`, three loops: a coloured bubble X
//!   `[3, 4]` and an ordinary bubble Y `[7, 8]` on the two lines of an outer loop): the union element
//!   `X u Y` carries the product `Z(X) Z(Y)` with the cross term `PiBar P [F_X]_0 K F_Y`, compared BY
//!   VALUE with the product of the two elements' own values, before and after the mass
//!   identification; the root is local (no auxiliary mass, logarithm or master constant in a pole or
//!   in the constant) and complete.
//! - (b) the two auxiliary masses tested independently before the identification: the coloured child
//!   of graph (a) with a physical mass on its lines (`records/graph_a_massive_child.dot`: `m4 = m5 =
//!   MM`; `records/graph_a_two_mass_child.dot`: `m4 = MM`, `m5 = MN`). Its projected constant before
//!   the identification, by an independent one-loop computation (the signed open child `-(pHp)/(3
//!   eps) - pbar^2/6 - (A + B)/2`, `A = m4^2 + M_vac^2 - M_exp^2`, `B = m5^2 + M_vac^2 - M_exp^2`,
//!   its two auxiliary derivatives `-1` and `+1`), and after the identification. In GammaLoop's units
//!   (as `uv_bmhv_records.rs` converts the same child: times `c`, the Euclidean squares as minus the
//!   Minkowski squares of the parent's momentum `Q(3)`, the masses keep their sign): `(0, 1) = -c
//!   khat^2/3`, `(0, 0) = c (-kbar^2/6 + (m4^2 + m5^2)/2 + mUV^2 - mUVexp^2)` before, `c (-kbar^2/6 +
//!   (m4^2 + m5^2)/2)` after. Each derivative is asserted on its own (`d/dmUV^2 = c`, `d/dmUVexp^2 =
//!   -c`, `d/dm_e^2 = c/2`).
//! - (d) the two-projector toy (the child `(kPk) int_l ((l+k)P(l+k))/[l^2 (l+k)^2]`, both hatted
//!   projectors at the source vertex, in the parent `int_k (k.p)/[(k^2)^3 (k+p)^2]`), encoded as
//!   `toy_two_loop/two_projectors.dot` (graph (a) with the factor `khat^2` of the child's external
//!   line at the source vertex `vC` and one more `k` propagator through a vertex `vE` with an
//!   external leg `S` whose momentum `q` is set to zero in the keys: `q` is GammaLoop's external
//!   momentum of that leg, `P(1)`, read from the loop-momentum basis). The encoding is checked on the
//!   tagged method against independently computed tagged keys (pbar part: `c[1,2] = c[2,2] = -1/144`,
//!   `c[1,1] = 1/1728`, `c[2,1] = 19/1728`), then the direct method gives the open pole `-1/144
//!   pbar^2/eps` (barred part) and the projected constant `37/1728 pbar^2`; the tagged method's
//!   diagonal is `-11/1728` (the mutant value: the child's constant subtracted unprojected).
//!   `toy_two_loop/eta_squared.dot` is NOT this integral (its `khat_2^2` sits at a vertex outside the
//!   child, and its parent has four `k` lines and no external momentum): its direct value has no
//!   independent source and is only recorded (`direct_eta_squared_recorded`).
//!
//! Units as `uv_bmhv_direct.rs` (test 1) derives them: keys `= -(c^L) x
//! oracle` with every square read as the Minkowski square (the Wick sign of
//! each graph here times the sign of its external square is `+1`; for the
//! two-projector graph: six propagators and three Minkowski scalar products in
//! the numerator, the result quadratic in `p`).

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
            ConstantCertificate, ElementRecord, ForestEvaluation, ForestRequest, KeyForm,
            RecordLevel, evaluate_forest,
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
    function, symbol,
};

#[path = "helpers/by_value.rs"]
mod by_value;

type Keys = BTreeMap<(u32, u32), Atom>;

const MODEL: &str = include_str!("resources/uv_bmhv/toy_two_loop/toy_model.json");
const DISJOINT_PAIR: &str = include_str!("resources/uv_bmhv/records/disjoint_pair.dot");
const MASSIVE_CHILD: &str = include_str!("resources/uv_bmhv/records/graph_a_massive_child.dot");
const TWO_MASS_CHILD: &str = include_str!("resources/uv_bmhv/records/graph_a_two_mass_child.dot");
const TWO_PROJECTORS: &str = include_str!("resources/uv_bmhv/toy_two_loop/two_projectors.dot");
const ETA_SQUARED: &str = include_str!("resources/uv_bmhv/toy_two_loop/eta_squared.dot");

fn model() -> Model {
    Model::from_json(MODEL).expect("the toy model loads")
}

/// The toy model with a second massive particle `N` (mass `MN`), as
/// `uv_bmhv_records.rs` builds it.
fn two_mass_model() -> Model {
    let mut json: serde_json::Value = serde_json::from_str(MODEL).expect("the toy model");
    let find = |json: &serde_json::Value, list: &str, key: &str, name: &str| {
        json[list]
            .as_array()
            .unwrap()
            .iter()
            .find(|entry| entry[key] == name)
            .unwrap_or_else(|| panic!("{list}: {name}"))
            .clone()
    };
    let mut parameter = find(&json, "parameters", "name", "MM");
    parameter["name"] = "MN".into();
    parameter["lhacode"] = serde_json::json!([9107]);
    let mut particle = find(&json, "particles", "name", "M");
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
    let mut propagator = find(&json, "propagators", "particle", "M");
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

/// The vertex rule named by each vertex's `int_id` (as `uv_bmhv_toy.rs`).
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

fn with_scheme(lorentz_scheme: UvLorentzScheme) -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme,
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

fn direct(open_slot_threshold: usize) -> UVgenerationSettings {
    with_scheme(UvLorentzScheme::BmhvDirect(BmhvDirectSettings {
        direct_option: DirectOption::A,
        publication_manifest_sha256: None,
        bmhv: BmhvSchemeSettings {
            open_slot_threshold,
            ..Default::default()
        },
    }))
}

fn tagged(open_slot_threshold: usize) -> UVgenerationSettings {
    with_scheme(UvLorentzScheme::Bmhv(BmhvSchemeSettings {
        open_slot_threshold,
        ..Default::default()
    }))
}

/// Both prefactor routes.
const ROUTES: [usize; 2] = [0, 5];

fn evaluate_in(
    dot: &str,
    model: &Model,
    settings: &UVgenerationSettings,
    records: RecordLevel,
) -> ForestEvaluation {
    let mut graph = graph(dot, model);
    evaluate_forest(&mut graph, model, settings, &ForestRequest { records }).unwrap_or_else(
        |error| {
            panic!(
                "evaluate_forest: {}",
                error
                    .chain()
                    .map(|cause| cause.to_string())
                    .collect::<Vec<_>>()
                    .join(" / ")
            )
        },
    )
}

/// The per-loop factor `c` (as test 1: Vakint's `MSbar` over `FMFTandMATAD`
/// at one loop and `mu = 1`, its `eps^0` coefficient, times GammaLoop's
/// additional normalisation; the `O(eps)` part checked to vanish there).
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
    let epsilon = parse("eps");
    let AtomView::Var(epsilon) = epsilon.as_view() else {
        unreachable!()
    };
    let series = (msbar / reference)
        .series(epsilon.get_symbol(), Atom::Zero, 2)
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

fn eps() -> Atom {
    Atom::var(GS.dim_epsilon)
}

fn square(head: Symbol, id: i64, dimension: Atom) -> Atom {
    let p = function!(head, id, Minkowski {}.to_symbolic([dimension]));
    function!(SPENSO_TAG.dot, &p, &p)
}

/// `pbar^2` of the external momentum `P(0)` (Minkowski).
fn pb2() -> Atom {
    square(GS.external_mom, 0, Atom::num(4))
}

/// No auxiliary mass, logarithm, master constant, tag or generator head.
fn assert_local(keys: &Keys, what: &str) {
    for value in keys.values() {
        for symbol in [GS.m_uv_vacuum, GS.m_uv_expansion] {
            assert!(
                !value.contains_symbol(symbol),
                "{what}: auxiliary mass in {value}"
            );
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
            assert!(!text.contains(word), "{what}: {word} in {text}");
        }
    }
}

fn element<'a>(evaluation: &'a ForestEvaluation, support: &[usize]) -> &'a ElementRecord {
    evaluation
        .elements
        .iter()
        .find(|element| element.support == support)
        .unwrap_or_else(|| {
            panic!(
                "no element {support:?} in {:?}",
                evaluation
                    .elements
                    .iter()
                    .map(|e| e.support.clone())
                    .collect::<Vec<_>>()
            )
        })
}

/// `sum_k c[0, k] eps^-k` of direct keys.
fn laurent(keys: &Keys) -> Atom {
    let mut value = Atom::Zero;
    for ((r, k), coefficient) in keys {
        assert_eq!(*r, 0, "a direct key with r > 0");
        value += coefficient / eps().pow(*k as i64);
    }
    value.expand()
}

// --- (a) products ------------------------------------------------------------

/// (a) The disjoint pair in direct A: the union element `X u Y` carries the
/// product of the coloured `Z(X) = -K F_X - P[F_X]_0` (pole and constant) and
/// the ordinary `Z(Y) = -K F_Y`, cross term included, by value; the root is
/// local and complete. Before and after the identification; both routes.
#[test]
fn direct_disjoint_pair_product() {
    test_initialise().unwrap();
    let model = model();
    for route in ROUTES {
        let settings = direct(route);
        let evaluation = evaluate_in(DISJOINT_PAIR, &model, &settings, RecordLevel::Elements);
        let x = element(&evaluation, &[3, 4]);
        let y = element(&evaluation, &[7, 8]);
        let union = element(&evaluation, &[3, 4, 7, 8]);
        eprintln!(
            "EVIDENCE disjoint pair (route {route}): X {:?} {:?}\n  Y {:?} {:?}\n  X u Y {:?} {:?}\n  root keys {:?}",
            x.prescription, x.value, y.prescription, y.value, union.prescription, union.value, evaluation.keys
        );
        assert_eq!(x.ghost_number, 1, "X is coloured");
        assert_eq!(x.prescription, Some(ApproximationType::ColouredPolePart));
        assert_eq!(y.ghost_number, 0, "Y is ordinary");
        assert_eq!(y.prescription, Some(ApproximationType::PolePart));
        assert_eq!(union.ghost_number, 1, "X u Y is coloured");
        let x_value = x.value.as_ref().expect("X has a value");
        assert!(
            x_value.contains_key(&(0, 0)),
            "the coloured X carries its projected constant: {x_value:?}"
        );
        for (label, pick) in [
            ("after the identification", 0usize),
            ("before the identification", 1usize),
        ] {
            let value = |record: &ElementRecord| -> Keys {
                match pick {
                    0 => record.value.clone(),
                    _ => record.value_before_mass_identification.clone(),
                }
                .unwrap_or_else(|| panic!("{:?}: no value {label}", record.support))
            };
            let product = (laurent(&value(x)) * laurent(&value(y))).expand();
            let expected = by_value::keys_of(&product, ufo("eta"));
            assert!(
                expected.keys().any(|(_, k)| *k == 1),
                "the product has a simple pole (the cross term P[F_X]_0 K F_Y): {expected:?}"
            );
            by_value::assert_keys(
                &settings,
                &model,
                &value(union),
                &expected,
                &format!("route {route}: X u Y = Z(X) Z(Y) {label}"),
            );
        }
        assert_eq!(evaluation.key_form, KeyForm::BMHV_DIRECT);
        assert_eq!(
            evaluation
                .direct
                .as_ref()
                .expect("the direct readout")
                .constant,
            ConstantCertificate::Complete,
            "route {route}"
        );
        assert_local(&evaluation.keys, &format!("disjoint pair root (route {route})"));
        assert!(
            evaluation.checks.is_clean(),
            "route {route}: C1 {:?}",
            evaluation.checks
        );
    }
}

// --- (b) auxiliary masses ----------------------------------------------------

/// The child of graph (a) in place (edges 4, 5; its external momentum is the
/// parent's loop momentum on edge 3), direct A, against the independent
/// one-loop values of the module (b), before and after the identification,
/// with each mass derivative asserted on its own.
fn check_massive_child(dot: &str, model: &Model, masses: &[(Symbol, i64)], what: &str) {
    let c = per_loop_factor();
    let k = |dimension: Atom| square(GS.emr_mom, 3, dimension);
    let mvac2 = Atom::var(GS.m_uv_vacuum).pow(2);
    let mexp2 = Atom::var(GS.m_uv_expansion).pow(2);
    let physical: Atom = masses
        .iter()
        .map(|(mass, lines)| Atom::num(*lines) * Atom::var(*mass).pow(2) / Atom::num(2))
        .fold(Atom::Zero, |sum, term| sum + term);
    // GammaLoop's units: c x oracle, Euclidean squares as minus Minkowski ones
    let pole = (&c * (-k(Atom::var(ufo("dh")))) / Atom::num(3)).expand();
    let after = (&c * (-k(Atom::num(4)) / Atom::num(6) + &physical)).expand();
    let before = (&c * (-k(Atom::num(4)) / Atom::num(6) + &physical + &mvac2 - &mexp2)).expand();
    for route in ROUTES {
        let settings = direct(route);
        let evaluation = evaluate_in(dot, model, &settings, RecordLevel::Elements);
        let child = element(&evaluation, &[4, 5]);
        eprintln!(
            "EVIDENCE {what} child (route {route}): {:?}\n  before the identification {:?}",
            child.value, child.value_before_mass_identification
        );
        assert_eq!(child.ghost_number, 1);
        assert_eq!(child.prescription, Some(ApproximationType::ColouredPolePart));
        let value_after = child.value.as_ref().expect("a coloured value");
        let value_before = child
            .value_before_mass_identification
            .as_ref()
            .expect("a coloured value before the identification");
        let zero = Atom::Zero;
        // each mass on its own, before the identification
        let constant_before = value_before.get(&(0, 0)).unwrap_or(&zero);
        let variable = |name: &str| symbol!(format!("uv_bmhv_direct_toys::{name}"));
        let mut squares: Vec<(Symbol, Symbol, Atom)> = vec![
            (GS.m_uv_vacuum, variable("x_vac"), c.clone()),
            (GS.m_uv_expansion, variable("x_exp"), -c.clone()),
        ];
        for (index, (mass, lines)) in masses.iter().enumerate() {
            squares.push((
                *mass,
                variable(&format!("x_m{index}")),
                (&c * Atom::num(*lines) / Atom::num(2)).expand(),
            ));
        }
        let mut in_variables = by_value::in_engine_form(&settings, model, constant_before);
        for (mass, x, _) in &squares {
            in_variables = in_variables
                .replace(Atom::var(*mass).pow(2))
                .with(Atom::var(*x))
                .expand();
        }
        for (mass, x, expected) in &squares {
            assert!(
                !in_variables.contains_symbol(*mass),
                "{what} route {route}: {mass:?} enters only as its square: {constant_before}"
            );
            let derivative = in_variables.derivative(*x).expand();
            by_value::assert_value(
                &settings,
                model,
                &derivative,
                expected,
                &format!("{what} route {route}: d(0,0)/d{mass:?}^2 before the identification"),
            );
        }
        by_value::assert_keys(
            &settings,
            model,
            value_before,
            &Keys::from([((0, 1), pole.clone()), ((0, 0), before.clone())]),
            &format!("{what} route {route}: the child before the identification"),
        );
        by_value::assert_keys(
            &settings,
            model,
            value_after,
            &Keys::from([((0, 1), pole.clone()), ((0, 0), after.clone())]),
            &format!("{what} route {route}: the child after the identification"),
        );
        assert_eq!(
            evaluation
                .direct
                .as_ref()
                .expect("the direct readout")
                .constant,
            ConstantCertificate::Complete
        );
        assert_local(&evaluation.keys, &format!("{what} root (route {route})"));
    }
}

/// (b) One mass `MM` on both lines of the child.
#[test]
fn direct_child_auxiliary_masses_one_mass() {
    test_initialise().unwrap();
    check_massive_child(MASSIVE_CHILD, &model(), &[(ufo("MM"), 2)], "massive child");
}

/// (b) A different mass on each line (`MM` on edge 4, `MN` on edge 5).
#[test]
fn direct_child_auxiliary_masses_two_masses() {
    test_initialise().unwrap();
    check_massive_child(
        TWO_MASS_CHILD,
        &two_mass_model(),
        &[(ufo("MM"), 1), (ufo("MN"), 1)],
        "two-mass child",
    );
}

// --- (d) the two-projector toy -----------------------------------------------

/// The index `i` of the external momentum `P(i)` of the external edge `edge`
/// (GammaLoop numbers external momenta by the loop-momentum basis's list of
/// external edges, not by edge id: in `two_projectors.dot` the leg `S` of
/// edge 2 is `P(1)`).
fn external_index(dot: &str, model: &Model, edge: usize) -> usize {
    let graph = graph(dot, model);
    graph
        .loop_momentum_basis
        .ext_edges
        .iter()
        .position(|candidate| usize::from(*candidate) == edge)
        .unwrap_or_else(|| panic!("edge {edge} is not an external edge"))
}

/// `value` at `q = 0`: the momentum `P(q_index)` of the leg `S` set to zero in
/// every external-momentum head and building block (`P`, `pbar`, `phat`);
/// asserted: no external momentum other than `P(q_index)` and `P(0)` (the
/// momentum `p` of the leg `G` of edge 0) occurs, so the result is exact.
fn at_zero_q(value: &Atom, q_index: usize) -> Atom {
    let heads = [
        GS.external_mom,
        gammalooprs::uv::blocks::pbar_symbol(),
        gammalooprs::uv::blocks::phat_symbol(),
    ];
    let q = Atom::num(q_index as i64);
    value
        .replace_map(|view, _, out| {
            let AtomView::Fun(f) = view else {
                return;
            };
            if !heads.contains(&f.get_symbol()) {
                return;
            }
            let first = f.iter().next().map(|a| a.to_owned());
            match first {
                Some(index) if index == q => **out = Atom::Zero,
                Some(index) => assert!(
                    index == Atom::num(0),
                    "an external momentum other than p = P(0) and q = P({q_index}): {}",
                    view
                ),
                None => {}
            }
        })
        .expand()
}

fn keys_at_zero_q(keys: &Keys, q_index: usize) -> Keys {
    let mut out: Keys = keys
        .iter()
        .map(|(key, value)| (*key, at_zero_q(value, q_index)))
        .collect();
    out.retain(|_, value| !value.is_zero());
    out
}

/// (d) The two-projector toy: the encoding checked on the tagged method (the
/// script's tagged keys at `phat = 0`), then the direct open pole (barred
/// part) `-1/144` and projected constant `37/1728` at `pbar^2`, oracle units,
/// keys `-(c^2)` times them; on both routes.
#[test]
fn direct_two_projector_toy() {
    test_initialise().unwrap();
    let model = model();
    let c = per_loop_factor();
    let scale = (-(&c * &c)).expand();
    let at = |rational: (i64, i64)| (&scale * Atom::num(rational) * pb2()).expand();
    assert_eq!(external_index(TWO_PROJECTORS, &model, 0), 0, "p is P(0)");
    let q_index = external_index(TWO_PROJECTORS, &model, 2);
    assert_ne!(q_index, 0);
    for route in ROUTES {
        // the encoding: the tagged keys, projected, at q = 0
        let tagged_settings = tagged(route);
        let tagged_eval = evaluate_in(TWO_PROJECTORS, &model, &tagged_settings, RecordLevel::None);
        eprintln!(
            "EVIDENCE two projectors tagged raw keys (route {route}): {:?}",
            tagged_eval.keys
        );
        let tagged_keys = keys_at_zero_q(&tagged_eval.keys, q_index);
        eprintln!("EVIDENCE two projectors tagged (route {route}): {tagged_keys:?}");
        // the direct evaluation first, so that its keys are recorded whatever fails
        let settings = direct(route);
        let evaluation = evaluate_in(TWO_PROJECTORS, &model, &settings, RecordLevel::None);
        eprintln!(
            "EVIDENCE two projectors direct raw keys (route {route}): {:?}",
            evaluation.keys
        );
        let keys = keys_at_zero_q(&evaluation.keys, q_index);
        eprintln!("EVIDENCE two projectors direct (route {route}): {keys:?}");
        for ((r, k), expected) in [
            ((1u32, 2u32), (-1i64, 144i64)),
            ((2, 2), (-1, 144)),
            ((1, 1), (1, 1728)),
            ((2, 1), (19, 1728)),
            ((0, 1), (0, 1)),
            ((0, 2), (0, 1)),
        ] {
            let zero = Atom::Zero;
            let value = tagged_keys.get(&(r, k)).unwrap_or(&zero);
            by_value::assert_value(
                &tagged_settings,
                &model,
                &by_value::four_dimensional(&tagged_settings, &model, value, ufo("dh")),
                &at(expected),
                &format!("route {route}: the encoding, tagged P c[{r},{k}] (two_projectors.py)"),
            );
        }
        // the direct method
        assert_eq!(evaluation.key_form, KeyForm::BMHV_DIRECT);
        assert_eq!(
            evaluation
                .direct
                .as_ref()
                .expect("the direct readout")
                .constant,
            ConstantCertificate::Complete
        );
        let zero = Atom::Zero;
        // the constant first (its own assertion for the projection mutant), then locality
        by_value::assert_value(
            &settings,
            &model,
            keys.get(&(0, 0)).unwrap_or(&zero),
            &at((37, 1728)),
            &format!("route {route}: the projected constant 37/1728 pbar^2 (mutant -11/1728)"),
        );
        assert_local(&keys, &format!("two projectors (route {route})"));
        by_value::assert_value(
            &settings,
            &model,
            &by_value::four_dimensional(
                &settings,
                &model,
                keys.get(&(0, 1)).unwrap_or(&zero),
                ufo("dh"),
            ),
            &at((-1, 144)),
            &format!("route {route}: the barred part of the open pole -1/144 pbar^2/eps"),
        );
        by_value::assert_value(
            &settings,
            &model,
            &by_value::four_dimensional(
                &settings,
                &model,
                keys.get(&(0, 2)).unwrap_or(&zero),
                ufo("dh"),
            ),
            &Atom::Zero,
            &format!("route {route}: no barred double pole"),
        );
    }
}

/// The barred and the hatted square of a loop momentum, written by two embeddings with full second slots,
/// `PiHat(a, x) q(a) PiHat(b, x) q(b)` with `x` in `d`, give the keys that they give as scalar products and with `x` in the
/// space of the embedding. Reduced, such a square is `PiHat(a, b)^2 = dh`, and an engine that leaves it so cuts the poles
/// of a child without that factor. Both squares stand on one line of a one-loop triangle (`(kbar^2 - khat^2 + m^2) / (k^2 +
/// m^2)^3`, whose pole is one unit) and on a line of the child of a two-loop graph, with and without the values of the
/// elements in the record (the writer of those looks at the child too).
#[test]
fn direct_embeddings_with_full_second_slots() {
    test_initialise().unwrap();
    let model = model();
    let scalar = |line: usize, dimension: &str| {
        format!(
            "spenso::dot(Q({line},spenso::mink({dimension})),Q({line},spenso::mink({dimension})))"
        )
    };
    let embedded = |line: usize, head: &str, dimension: &str| {
        [4, 5]
            .map(|index| {
                format!(
                    "spenso::{head}(spenso::mink(UFO::d,edge({line},{index})),spenso::mink({dimension},edge({line},6)))*Q({line},spenso::mink(UFO::d,edge({line},{index})))"
                )
            })
            .join("*")
    };
    // the barred and the hatted square: as scalar products, and with the second slots in their own spaces and in `d`
    let writings = |line: usize| {
        [
            [scalar(line, "4"), scalar(line, "UFO::dh")],
            [
                embedded(line, "PiBar", "4"),
                embedded(line, "PiHat", "UFO::dh"),
            ],
            [
                embedded(line, "PiBar", "UFO::d"),
                embedded(line, "PiHat", "UFO::d"),
            ],
        ]
    };
    let triangle = |numerator: &str| {
        format!(
            r#"digraph full_second_slots {{
  num = "1";
  overall_factor = "1";
  overall_factor_evaluated = "1";
  projector = "1";
  vA [int_id="V_MMM" dod="0" num="1"];
  vB [int_id="V_MMM" dod="0" num="1"];
  vC [int_id="V_MMM" dod="0" num="1"];
  ext0 [style=invis];
  ext1 [style=invis];
  ext2 [style=invis];
  ext0 -> vA [id=0 dir=none sink="{{ufo_order:0}}" dod="-2" num="1" particle="M"];
  ext1 -> vB [id=1 dir=none sink="{{ufo_order:0}}" dod="-2" num="1" particle="M"];
  vC -> ext2 [id=2 dir=none source="{{ufo_order:0}}" dod="-2" num="1" particle="M"];
  vA -> vB [id=3 dir=none source="{{ufo_order:1}}" sink="{{ufo_order:1}}" dod="0" lmb_id="0" num="{numerator}" particle="M"];
  vB -> vC [id=4 dir=none source="{{ufo_order:2}}" sink="{{ufo_order:1}}" dod="-2" num="1" particle="M"];
  vC -> vA [id=5 dir=none source="{{ufo_order:2}}" sink="{{ufo_order:2}}" dod="-2" num="1" particle="M"];
}}"#
        )
    };
    let square = "Q(5,spenso::mink(UFO::dh,edge(5,1)))*Q(5,spenso::mink(UFO::dh,edge(5,1)))";
    assert!(MASSIVE_CHILD.contains(square));
    let child = |numerator: &str| MASSIVE_CHILD.replace(square, numerator);
    let graphs: [(&str, [String; 3]); 3] = [
        (
            "one loop, both squares",
            writings(3).map(|[barred, hatted]| triangle(&format!("-{barred}+{hatted}+UFO::MM^2"))),
        ),
        (
            "the hatted square in a child",
            writings(5).map(|[_, hatted]| child(&hatted)),
        ),
        (
            "the barred square in a child",
            writings(5).map(|[barred, _]| child(&barred)),
        ),
    ];
    for route in ROUTES {
        let settings = direct(route);
        for (name, writings) in &graphs {
            let [reference, own, full] = writings.each_ref().map(|dot| {
                [RecordLevel::None, RecordLevel::Elements]
                    .map(|records| evaluate_in(dot, &model, &settings, records).keys)
            });
            assert!(!reference[0].is_empty(), "{name} (route {route}): no key");
            for (level, expected) in reference.iter().enumerate() {
                for (writing, keys) in [("their own spaces", &own), ("d", &full)] {
                    by_value::assert_keys(
                        &settings,
                        &model,
                        &keys[level],
                        expected,
                        &format!(
                            "{name} (route {route}, record level {level}): second slots in {writing}"
                        ),
                    );
                }
            }
            if name.starts_with("one loop") {
                let zero = Atom::Zero;
                by_value::assert_value(
                    &settings,
                    &model,
                    full[0].get(&(0, 1)).unwrap_or(&zero),
                    &per_loop_factor(),
                    &format!("{name} (route {route}): the pole"),
                );
            }
        }
    }
}

/// `toy_two_loop/eta_squared.dot` in direct A: recorded, not asserted (no
/// independent direct value; see the module). Locality and completeness are
/// asserted.
#[test]
fn direct_eta_squared_recorded() {
    test_initialise().unwrap();
    let model = model();
    for route in ROUTES {
        let settings = direct(route);
        let evaluation = evaluate_in(ETA_SQUARED, &model, &settings, RecordLevel::None);
        eprintln!("EVIDENCE eta_squared direct (route {route}): {:?}", evaluation.keys);
        assert_eq!(
            evaluation
                .direct
                .as_ref()
                .expect("the direct readout")
                .constant,
            ConstantCertificate::Complete
        );
        assert_local(&evaluation.keys, &format!("eta_squared (route {route})"));
    }
}
