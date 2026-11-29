//! Grassmann signs, external-only particles and the automatic vertex bound.
//!
//! The reference values are those of the generation scout
//! (`SCRATCHPAD/automation/scout_generation`): the global Wick sign of the
//! report's convention `eq:m-Gamma` equals FeynKit's chain signs on standard
//! processes (part A of `e4_wick_vs_hepkit.py`), and reproduces the hand Wick
//! signs of the classes with ghosts, BRST sources and the breaking insertion
//! (part B; the hand engines are `classes/g1_cFFV/check_wick_signs.py`,
//! `classes/g0_ghost_sources/loops_result.json` and
//! `classes/g1_ccRF/check_ccRF_dirac.py`).

use std::collections::BTreeMap;
use std::time::{Duration, Instant};

use feynkit_generator::{
    GenerationError, GenerationFilter, GenerationOptions, GenerationResult, GrassmannSignMode,
    Process,
};
use feynkit_graph::FeynmanDiagram;
use feynkit_graph::expressions::evaluate_overall_factor;
use feynkit_graph::symbols;
use feynkit_model::Model;
use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore};
use symbolica::{function, symbol};

const SIGN_HEADS: [&str; 3] = [
    "InternalFermionLoopSign",
    "ExternalFermionOrderingSign",
    "GrassmannSign",
];

fn standard_model() -> Model {
    Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap()
}

fn native_definition() -> Value {
    serde_json::from_str(include_str!("fixtures/bmhv_native_v2.json")).unwrap()
}

/// The one-family BMHV model with anticommuting ghosts and the report's
/// statistics (R and zeta commuting), in format version 2.
fn native_model() -> Model {
    Model::from_json(include_str!("fixtures/bmhv_native_v2.json")).unwrap()
}

fn orders(entries: &[(&str, usize)]) -> GenerationFilter {
    GenerationFilter::CouplingOrders(
        entries
            .iter()
            .map(|(name, value)| ((*name).to_owned(), (*value, Some(*value))))
            .collect::<BTreeMap<_, _>>(),
    )
}

fn options(loops: usize) -> GenerationOptions {
    let options = GenerationOptions::default()
        .with_loop_count(loops, loops)
        .unwrap()
        .threads(4);
    if loops > 0 {
        options.with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
    } else {
        options
    }
}

fn generate(
    model: &Model,
    incoming: &[&str],
    outgoing: &[&str],
    options: &GenerationOptions,
) -> Result<GenerationResult, GenerationError> {
    Process::new(incoming.iter().copied(), outgoing.iter().copied())
        .generate_diagrams(model.clone(), options)
}

/// The Grassmann sign of a diagram, whichever heads carry it.
fn grassmann_sign(diagram: &FeynmanDiagram) -> i64 {
    let factor = diagram.overall_factor();
    let mut unsigned = factor.clone();
    for head in SIGN_HEADS {
        let pattern = function!(
            symbol!(&format!("feynkit_generator_factor::{head}")),
            Atom::var(symbol!("x_"))
        );
        unsigned = unsigned
            .replace(pattern.to_pattern())
            .with(Atom::one().to_pattern());
    }
    let ratio =
        evaluate_overall_factor(factor.as_view()) / evaluate_overall_factor(unsigned.as_view());
    if ratio == Atom::num(1) {
        1
    } else if ratio == Atom::num(-1) {
        -1
    } else {
        panic!("{factor} is not a signed bookkeeping factor")
    }
}

fn uses_head(diagram: &FeynmanDiagram, head: &str) -> bool {
    diagram
        .overall_factor()
        .to_canonical_string()
        .contains(head)
}

struct Case {
    incoming: &'static [&'static str],
    outgoing: &'static [&'static str],
    options: GenerationOptions,
}

fn case(
    incoming: &'static [&'static str],
    outgoing: &'static [&'static str],
    options: GenerationOptions,
) -> Case {
    Case {
        incoming,
        outgoing,
        options,
    }
}

/// T1: the Wick sign equals the chain signs wherever they are defined, and
/// the default mode keeps the chain factors (the version-1 output).
fn assert_wick_equals_chain(model: &Model, cases: Vec<Case>) {
    for case in cases {
        let label = format!("{:?} -> {:?}", case.incoming, case.outgoing);
        let chain = generate(
            model,
            case.incoming,
            case.outgoing,
            &case
                .options
                .clone()
                .grassmann_signs(GrassmannSignMode::Chain),
        )
        .unwrap();
        let wick = generate(
            model,
            case.incoming,
            case.outgoing,
            &case
                .options
                .clone()
                .grassmann_signs(GrassmannSignMode::Wick),
        )
        .unwrap();
        let auto = generate(model, case.incoming, case.outgoing, &case.options).unwrap();
        assert!(!chain.diagrams.is_empty(), "{label}: no diagrams");
        assert_eq!(chain.diagrams.len(), wick.diagrams.len(), "{label}");
        assert_eq!(chain.diagrams.len(), auto.diagrams.len(), "{label}");
        for ((chain, wick), auto) in chain
            .diagrams
            .iter()
            .zip(&wick.diagrams)
            .zip(&auto.diagrams)
        {
            assert_eq!(chain.name(), wick.name(), "{label}");
            assert_eq!(
                evaluate_overall_factor(chain.overall_factor().as_view()),
                evaluate_overall_factor(wick.overall_factor().as_view()),
                "{label} {}: chain {} versus Wick {}",
                chain.name(),
                chain.overall_factor(),
                wick.overall_factor(),
            );
            assert!(uses_head(wick, "GrassmannSign"), "{label}");
            assert_eq!(chain.overall_factor(), auto.overall_factor(), "{label}");
            assert_eq!(chain.numerator(), auto.numerator(), "{label}");
        }
    }
}

#[test]
fn wick_sign_equals_the_chain_signs_on_standard_model_processes() {
    let qcd = || orders(&[("QED", 0)]);
    assert_wick_equals_chain(
        &standard_model(),
        vec![
            case(&["e-", "e+"], &["mu-", "mu+"], options(0)),
            case(&["e-", "mu-"], &["e-", "mu-"], options(0)),
            case(&["e-", "e-"], &["e-", "e-"], options(0)),
            case(&["e-", "e+"], &["e-", "e+"], options(0)),
            case(&["u", "u~"], &["g", "g"], options(0)),
            case(
                &["u", "d"],
                &["u", "d"],
                options(0).with_graph_filter(qcd()),
            ),
            case(&["g"], &["g"], options(1).with_graph_filter(qcd())),
            case(&["u"], &["u"], options(1).with_graph_filter(qcd())),
            case(&["ghG", "g"], &["ghG"], options(1).with_graph_filter(qcd())),
            case(
                &["ghG", "ghG"],
                &["ghG", "ghG"],
                options(1).max_vertices(4).with_graph_filter(qcd()),
            ),
            case(
                &["u", "ghG"],
                &["u", "ghG"],
                options(1).max_vertices(4).with_graph_filter(qcd()),
            ),
            case(
                &["g", "g"],
                &["g", "g"],
                options(1).max_vertices(4).with_graph_filter(qcd()),
            ),
        ],
    );
}

/// The fourteen processes of the scout's part A on the native-ghost model.
#[test]
fn wick_sign_equals_the_chain_signs_on_the_native_ghost_model() {
    let qcd = || orders(&[("GW", 0), ("GY", 0), ("YUK", 0)]);
    assert_wick_equals_chain(
        &native_model(),
        vec![
            case(&["G"], &["G"], options(1)),
            case(&["Q1"], &["Q1"], options(1)),
            case(&["ghG", "G"], &["ghG"], options(1).max_vertices(3)),
            case(&["ghG"], &["ghG"], options(1)),
            case(&["Q1", "L1"], &["Q1", "L1"], options(0)),
            case(&["L1", "Q1"], &["Q1", "L1"], options(0)),
            case(&["Q1", "Q1"], &["Q1", "Q1"], options(0)),
            case(&["Q1", "Q1~"], &["Q1", "Q1~"], options(0)),
            case(&["Q1", "Q1~"], &["L1", "L1~"], options(0)),
            case(
                &["Q1", "Q1"],
                &["Q1", "Q1"],
                options(1).max_vertices(4).with_graph_filter(orders(&[
                    ("QCD", 4),
                    ("GW", 0),
                    ("GY", 0),
                    ("YUK", 0),
                ])),
            ),
            case(
                &["G", "G"],
                &["G", "G"],
                options(1)
                    .max_vertices(4)
                    .with_graph_filter(orders(&[("GW", 0), ("GY", 0)])),
            ),
            case(&["ghG", "G"], &["ghG", "G"], options(1).max_vertices(4)),
            case(&["ghG", "ghG"], &["ghG", "ghG"], options(1).max_vertices(4)),
            case(
                &["Q1", "ghG"],
                &["Q1", "ghG"],
                options(1).max_vertices(4).with_graph_filter(qcd()),
            ),
        ],
    );
}

/// A class: label, incoming and outgoing legs, report leg order, options and
/// the sorted Wick signs of its diagrams.
type HandClass = (
    &'static str,
    &'static [&'static str],
    &'static [&'static str],
    Vec<usize>,
    GenerationOptions,
    Vec<i64>,
);

/// T2: the Wick signs of the classes with ghosts, sources and Delta, with
/// the legs in the report's order, generated without any vertex bound.
#[test]
fn wick_signs_reproduce_the_hand_results_for_ghost_and_source_classes() {
    let model = native_model();
    let delta = |value| orders(&[("DELTA", value)]);
    let source = |delta| orders(&[("SRC", 1), ("DELTA", delta)]);
    #[rustfmt::skip] // one class per row: label, legs, leg order, options, signs
    let classes: Vec<HandClass> = vec![
        ("omega_G Psibar_Q Psi_Q", &["ghG", "Q1"], &["Q1"], vec![0, 2, 1], options(1).with_graph_filter(delta(1)), vec![1; 9]),
        ("omega_B Psibar_Q Psi_Q", &["ghB", "Q1"], &["Q1"], vec![0, 2, 1], options(1).with_graph_filter(delta(1)), vec![1; 7]),
        ("omega_G G", &["ghG"], &["G"], vec![0, 1], options(1).with_graph_filter(delta(1)), vec![-1; 4]),
        ("omega_G G G", &["ghG", "G"], &["G"], vec![0, 1, 2], options(1).with_graph_filter(delta(1)), vec![-1; 8]),
        ("rho_G omega_G (tree)", &["rhoG", "ghG"], &[], vec![0, 1], options(0).with_graph_filter(orders(&[("SRC", 1)])), vec![1]),
        ("rho_G omega_G", &["rhoG", "ghG"], &[], vec![0, 1], options(1).with_graph_filter(source(0)), vec![1]),
        ("omega_G rho_G", &["ghG", "rhoG"], &[], vec![0, 1], options(1).with_graph_filter(source(0)), vec![-1]),
        ("rho_G omega_G G", &["rhoG", "ghG", "G"], &[], vec![0, 1, 2], options(1).with_graph_filter(source(0)), vec![1, 1]),
        ("zeta_G omega_G omega_G", &["zetaG", "ghG", "ghG"], &[], vec![0, 1, 2], options(1).with_graph_filter(source(0)), vec![-1]),
        ("Rbar_Q omega_G Psi_Q (tree)", &["ghG", "Q1"], &["RQ1"], vec![2, 0, 1], options(0).with_graph_filter(orders(&[("SRC", 1)])), vec![1]),
        ("Rbar_Q omega_G Psi_Q", &["ghG", "Q1"], &["RQ1"], vec![2, 0, 1], options(1).with_graph_filter(source(0)), vec![1]),
        ("omega_G Psibar_Q R_Q (tree)", &["ghG", "RQ1"], &["Q1"], vec![0, 2, 1], options(0).with_graph_filter(orders(&[("SRC", 1)])), vec![1]),
        ("omega_G Psibar_Q R_Q", &["ghG", "RQ1"], &["Q1"], vec![0, 2, 1], options(1).with_graph_filter(source(0)), vec![1]),
        ("omega_G omega_G Rbar_Q Psi_Q", &["ghG", "ghG", "Q1"], &["RQ1"], vec![0, 1, 3, 2], options(1).with_graph_filter(source(1)), vec![-1, -1, 1, 1]),
    ];
    for (label, incoming, outgoing, leg_order, options, expected) in classes {
        let start = Instant::now();
        let generated = generate(
            &model,
            incoming,
            outgoing,
            &options.grassmann_leg_order(leg_order),
        )
        .unwrap_or_else(|error| panic!("{label}: {error}"));
        let elapsed = start.elapsed();
        let mut signs = generated
            .diagrams
            .iter()
            .map(grassmann_sign)
            .collect::<Vec<_>>();
        signs.sort_unstable();
        assert_eq!(signs, expected, "{label}");
        assert!(
            generated
                .diagrams
                .iter()
                .all(|diagram| uses_head(diagram, "GrassmannSign")),
            "{label}"
        );
        assert!(
            elapsed < Duration::from_secs(10),
            "{label} took {elapsed:?}"
        );
    }
}

/// Without a declared Grassmann order the `Psibar omega R` vertex would be
/// read in its particle-list order `(Psibar, omega)`, which gives the wrong
/// sign; the declared order `(omega, Psibar)` of the fixture gives +1.
#[test]
fn declared_grassmann_order_fixes_the_psibar_omega_r_sign() {
    let mut definition = native_definition();
    for rule in definition["vertex_rules"].as_array_mut().unwrap() {
        rule.as_object_mut().unwrap().remove("grassmann_order");
    }
    let undeclared = Model::from_json(&definition.to_string()).unwrap();
    for (model, expected) in [(native_model(), 1), (undeclared, -1)] {
        let generated = generate(
            &model,
            &["ghG", "RQ1"],
            &["Q1"],
            &options(0)
                .with_graph_filter(orders(&[("SRC", 1)]))
                .grassmann_leg_order([0, 2, 1]),
        )
        .unwrap();
        assert_eq!(generated.diagrams.len(), 1);
        assert_eq!(grassmann_sign(&generated.diagrams[0]), expected);
    }
}

/// Without an explicit sign mode, diagrams whose chain sign is undefined
/// (the three-odd-leg Delta vertex) get the Wick sign; the chain mode keeps
/// rejecting them with a typed error.
#[test]
fn automatic_mode_falls_back_to_the_wick_sign_where_chains_are_undefined() {
    let model = native_model();
    let options = options(1).with_graph_filter(orders(&[("DELTA", 1)]));
    let automatic = generate(&model, &["ghG", "Q1"], &["Q1"], &options).unwrap();
    assert_eq!(automatic.diagrams.len(), 9);
    assert!(
        automatic
            .diagrams
            .iter()
            .all(|diagram| uses_head(diagram, "GrassmannSign"))
    );
    let chain = generate(
        &model,
        &["ghG", "Q1"],
        &["Q1"],
        &options.grassmann_signs(GrassmannSignMode::Chain),
    );
    assert!(matches!(
        chain,
        Err(GenerationError::GrassmannChainBranching { degree: 3, .. })
    ));
}

#[test]
fn grassmann_leg_orders_must_be_permutations_of_the_legs() {
    let error = generate(
        &native_model(),
        &["ghG", "Q1"],
        &["Q1"],
        &options(0).grassmann_leg_order([0, 1]),
    )
    .unwrap_err();
    assert!(matches!(
        error,
        GenerationError::InvalidGrassmannLegOrder { legs: 3, .. }
    ));
}

/// T4: BRST sources never appear on internal lines (bug B2: <omega_B omega_B>
/// with two source vertices used to produce 18 diagrams with internal R).
#[test]
fn external_only_sources_never_appear_on_internal_lines() {
    let model = native_model();
    let generated = generate(
        &model,
        &["ghB", "ghB"],
        &[],
        &options(1)
            .with_graph_filter(orders(&[("SRC", 2), ("DELTA", 0)]))
            .max_vertices(2),
    )
    .unwrap();
    assert!(generated.diagrams.is_empty());

    let generated = generate(
        &model,
        &["ghG", "ghG", "Q1"],
        &["RQ1"],
        &options(1).with_graph_filter(orders(&[("DELTA", 1)])),
    )
    .unwrap();
    assert_eq!(generated.diagrams.len(), 4);
    for diagram in &generated.diagrams {
        for (_, _, edge) in diagram.edges() {
            if edge.external.is_none() {
                assert!(
                    !model
                        .particle_by_id(edge.particle)
                        .unwrap()
                        .is_external_only()
                );
            }
        }
    }
}

/// External-only legs keep their open vertex slot: no spinor or polarisation
/// wavefunction is attached to them.
#[test]
fn external_only_legs_have_no_wavefunction() {
    let generated = generate(
        &native_model(),
        &["ghG", "Q1"],
        &["RQ1"],
        &options(0).with_graph_filter(orders(&[("SRC", 1)])),
    )
    .unwrap();
    assert_eq!(generated.diagrams.len(), 1);
    let projector = generated.diagrams[0].projector().expression();
    // The incoming quark has u; the outgoing source R would have had ubar.
    assert!(projector.contains_symbol(symbols::u()), "{projector}");
    assert!(!projector.contains_symbol(symbols::ubar()), "{projector}");
}

/// T5: the cases the scout measured at 29 s and above 60 s.
#[test]
fn source_classes_are_fast_without_a_vertex_bound() {
    let model = native_model();
    for (incoming, outgoing, expected) in [
        (&["ghG", "ghG", "Q1"][..], &["RQ1"][..], 4),
        (&["ghW1", "ghW2", "rhoW3", "W1"][..], &[][..], 0),
    ] {
        let start = Instant::now();
        let generated = generate(
            &model,
            incoming,
            outgoing,
            &options(1).with_graph_filter(orders(&[("DELTA", 1), ("SRC", 1)])),
        )
        .unwrap();
        let elapsed = start.elapsed();
        assert_eq!(generated.diagrams.len(), expected, "{incoming:?}");
        assert!(
            elapsed < Duration::from_secs(5),
            "{incoming:?} took {elapsed:?}"
        );
    }
}

/// The native model with two-point counterterm vertices of order `CT` (the
/// scout's `sm_unbroken_bmhv_with_ct2.json` construction).
fn counterterm_model() -> Model {
    let mut definition = native_definition();
    definition["orders"]
        .as_array_mut()
        .unwrap()
        .push(json!({"name": "CT", "expansion_order": 99, "hierarchy": 8}));
    definition["lorentz_structures"]
        .as_array_mut()
        .unwrap()
        .extend([
            json!({"name": "CT_FF", "spins": [2, 2], "structure": "UFO::{}::PSlash(UFO::{}::idx(1,1),UFO::{}::idx(1,2),2)"}),
            json!({"name": "CT_VV", "spins": [3, 3], "structure": "UFO::{}::Metric(UFO::{}::idx(1,1),UFO::{}::idx(1,2))"}),
            json!({"name": "CT_UU", "spins": [-1, -1], "structure": "1"}),
        ]);
    definition["couplings"].as_array_mut().unwrap().push(
        json!({"name": "GC_CT", "expression": "UFO::{}::dZ", "orders": [["CT", 1]], "value": null}),
    );
    definition["parameters"]
        .as_array_mut()
        .unwrap()
        .push(json!({
            "name": "dZ", "lhablock": "CT", "lhacode": [1], "nature": "external",
            "parameter_type": "real", "value": [1.0, 0.0], "expression": null
        }));
    let rules = definition["vertex_rules"].as_array_mut().unwrap();
    for (name, particles, colour, lorentz) in [
        ("CT_Q1Q1", ["Q1~", "Q1"], "Identity(1,2)", "CT_FF"),
        ("CT_UU", ["U~", "U"], "Identity(1,2)", "CT_FF"),
        ("CT_GG", ["G", "G"], "Identity(1,2)", "CT_VV"),
        ("CT_BB", ["B", "B"], "1", "CT_VV"),
        ("CT_ghGghG", ["ghG~", "ghG"], "Identity(1,2)", "CT_UU"),
    ] {
        rules.push(json!({
            "name": name, "particles": particles, "color_structures": [colour],
            "lorentz_structures": [lorentz], "couplings": [["GC_CT"]]
        }));
    }
    Model::from_json(&definition.to_string()).unwrap()
}

/// T5 and bug B9: two-point counterterm vertices without an explicit vertex
/// bound used to recurse without end (a segmentation fault). The automatic
/// Euler bound gives exactly the diagrams of the explicit bound E + CT.
#[test]
fn two_point_counterterms_are_bounded_automatically() {
    let model = counterterm_model();
    for (incoming, outgoing, loops, counterterms) in [
        (&["G"][..], &["G"][..], 1, 1),
        (&["Q1"][..], &["Q1"][..], 1, 1),
        (&["G"][..], &["G"][..], 0, 1),
        (&["G"][..], &["G"][..], 1, 2),
        (&["G", "G"][..], &["G"][..], 1, 1),
    ] {
        let options = options(loops).with_graph_filter(orders(&[("CT", counterterms)]));
        let start = Instant::now();
        let automatic = generate(&model, incoming, outgoing, &options).unwrap();
        let elapsed = start.elapsed();
        let bound = 2 * loops + incoming.len() + outgoing.len() + counterterms - 2;
        let explicit = generate(
            &model,
            incoming,
            outgoing,
            &options.clone().max_vertices(bound),
        )
        .unwrap();
        let label = format!("{incoming:?} -> {outgoing:?}, L = {loops}, CT = {counterterms}");
        assert!(!automatic.diagrams.is_empty(), "{label}");
        assert_eq!(
            automatic
                .diagrams
                .iter()
                .map(FeynmanDiagram::name)
                .collect::<Vec<_>>(),
            explicit
                .diagrams
                .iter()
                .map(FeynmanDiagram::name)
                .collect::<Vec<_>>(),
            "{label}"
        );
        for (automatic, explicit) in automatic.diagrams.iter().zip(&explicit.diagrams) {
            assert_eq!(automatic.id(), explicit.id(), "{label}");
        }
        assert!(
            elapsed < Duration::from_secs(10),
            "{label} took {elapsed:?}"
        );
    }
}

/// Without any budget the two-point counterterms chain without bound on a
/// line, so the topology search cannot end: generation fails with a clean
/// error instead of overflowing its stack (the crash B9).
#[test]
fn unbounded_two_point_chains_are_an_error() {
    let model = counterterm_model();
    for loops in [0, 1] {
        let error = generate(&model, &["G"], &["G"], &options(loops)).unwrap_err();
        assert!(
            matches!(
                error,
                GenerationError::UnboundedLowValentVertices { points: 2, .. }
            ),
            "{error}"
        );
    }
}

/// The reversed-propagator fallback (an antiparticle without a propagator of
/// its own) negates the edge momentum in version-2 models, so leaving out
/// either fermion propagator changes no numerator. Version-1 models keep the
/// historical swap-only reading, which flips the slash term.
#[test]
fn version_two_reversed_propagators_negate_the_edge_momentum() {
    let source: Value =
        serde_json::from_str(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
    let options = options(0)
        .max_vertices(2)
        .with_graph_filter(GenerationFilter::VertexAllow(vec!["V_98".into()]));
    for version_two in [true, false] {
        let mut definition = source.clone();
        if version_two {
            definition["schema_version"] = json!(2);
        }
        let without = |particle: &str| {
            let mut definition = definition.clone();
            definition["propagators"]
                .as_array_mut()
                .unwrap()
                .retain(|propagator| propagator["particle"] != particle);
            Model::from_json(&definition.to_string()).unwrap()
        };
        let complete = Model::from_json(&definition.to_string()).unwrap();
        let reference = generate(&complete, &["e-", "e+"], &["a", "a"], &options).unwrap();
        assert_eq!(reference.diagrams.len(), 2);
        let mut all_equal = true;
        for model in [without("e+"), without("e-")] {
            let generated = generate(&model, &["e-", "e+"], &["a", "a"], &options).unwrap();
            for (actual, expected) in generated.diagrams.iter().zip(&reference.diagrams) {
                all_equal &= actual.numerator() == expected.numerator();
            }
        }
        assert_eq!(all_equal, version_two);
    }
}
