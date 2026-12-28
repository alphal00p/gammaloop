//! The default (`Conventional`) Lorentz scheme must leave every output of the
//! UV forest, and every cache key made from the UV settings, unchanged.
//!
//! The pinned cases are run through the public amplitude route
//! ([`AmplitudeGraph::renormalization_part`], i.e. `UVOrchestrator::renormalization_part`
//! and the hedge-poset forest) and, where R\* applies, through
//! [`RStarPlan::counterterm`]. Every Vakint call uses RustRed with symbolic
//! masters, so no case needs FORM.
//!
//! The expected values are the outputs of these same test bodies on the base
//! commit of the refactor, stored with their provenance in
//! `tests/resources/uv_lorentz_default/`. Set `GAMMALOOP_LORENTZ_PINS_EMIT=1`
//! (and optionally `GAMMALOOP_LORENTZ_PINS_PROVENANCE`) to write the fixtures
//! instead of comparing with them; the switch is read by the tests only.
//! Run on this tree, that command re-pins from the scheme itself. To emit on
//! a base without the scheme, copy the `pinned_*` tests with their helpers
//! into the base as this module (a `#[cfg(test)] mod` line in `uv/mod.rs`),
//! make `local_4d::contract_to_dots`, `integrated::simplify` and
//! `Integrated::reduce_integrated_numerator` `pub(crate)`, add a
//! `#[cfg(test)]` accessor `settings_key` to `PropagatorInsertionEvaluator`,
//! and call the three site functions as the base defines them (there the
//! algebra is fixed inside each function; after the reduction, the scalar `d`
//! check of `Integrated::run` follows) instead of through a [`LorentzCtx`].
//!
//! Atom values are compared as the canonical string of their canonical tensor
//! form (contracted indices relabelled, colour simplified, dot products); if
//! the strings differ, the stored string is parsed back and the difference
//! must canonicalize to zero. The pins therefore compare values, not the
//! written form: a conventional arm that changes only the form of its output
//! passes them, and [`conventional_arms_are_the_base_expressions`] pins the
//! arms' settings themselves. Text values (settings serialisations and
//! `Debug` texts) are compared byte for byte.

use std::{collections::BTreeMap, path::PathBuf, sync::Arc};

use eyre::{Result, eyre};
use feynkit_generator::{
    GenerationFilter, GenerationOptions, NumeratorGrouping, Process, VertexSelector,
};
use idenso::{
    CookMode, CookSettings,
    color::ColorSimplifySettings,
    dirac::GammaSimplifySettings,
    representations::Bispinor,
    tensor::{AlgebraContraction, AlgebraSettings, SymbolicTensor},
};
use linnet::half_edge::subgraph::{SuBitGraph, SubSetOps};
use linnet::half_edge::{
    NodeIndex,
    involution::{EdgeIndex, HedgePair},
};
use spenso::structure::representation::{Minkowski, RepName};
use symbolica::{
    atom::{Atom, AtomCore},
    function, parse,
};
use vakint::Vakint;

use crate::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    finalized_runtime_dot,
    graph::{Graph, feynman_graph::FeynmanGraph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    numerator::aind::Aind,
    processes::AmplitudeGraph,
    settings::global::OrientationPattern,
    utils::{GS, load_generic_model},
    uv::{
        ApproximationType, BmhvSchemeSettings, LorentzError, RenormalizationPrescriptionSettings,
        UVOrchestrator, UVgenerationSettings, UvLorentzScheme,
        approx::{
            CutStructure, OrientationProjection,
            integrated::{
                Integrated, scalar_dimension, scalar_dimension_in, simplify as integrated_simplify,
            },
            local_4d::contract_to_dots,
        },
        delta_store,
        lorentz::{LorentzCtx, SpectatorAliases},
        rstar::{CountertermCache, PropagatorInsertionEvaluator, RStarPlan},
        settings::VakintSettings,
        uv_graph::UVE,
    },
};

const EMIT: &str = "GAMMALOOP_LORENTZ_PINS_EMIT";
const PROVENANCE: &str = "GAMMALOOP_LORENTZ_PINS_PROVENANCE";

fn fixture_path(case: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/resources/uv_lorentz_default")
        .join(format!("{case}.json"))
}

fn emitting() -> bool {
    std::env::var_os(EMIT).is_some_and(|value| !value.is_empty() && value != "0")
}

/// Contracted indices relabelled, colour simplified, dot products, expanded.
fn canonical_tensor(expression: &Atom) -> Result<Atom> {
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let tensor = SymbolicTensor::infer_indexed(cooking.try_cook(expression.as_view())?)?
        .undo_trace()?
        .undo_chain()?
        .simplify_algebra(&AlgebraSettings {
            color: Some(ColorSimplifySettings::default()),
            ..Default::default()
        })?
        .to_dots()?;
    Ok(cooking.uncook(tensor.expression().as_view()).expand())
}

fn canonical_string(expression: &Atom) -> Result<String> {
    Ok(canonical_tensor(expression)?.to_canonical_string())
}

/// Text values (settings serialisations) are compared byte for byte; atoms
/// through [`canonical_string`].
enum Pinned {
    Atom(Atom),
    Text(String),
}

fn check_or_emit(case: &str, outputs: Vec<(&str, Pinned)>) -> Result<()> {
    let path = fixture_path(case);
    let mut values = BTreeMap::new();
    for (name, value) in &outputs {
        let text = match value {
            Pinned::Atom(atom) => canonical_string(atom)?,
            Pinned::Text(text) => text.clone(),
        };
        values.insert(name.to_string(), text);
    }
    if emitting() {
        let provenance = std::env::var(PROVENANCE).unwrap_or_else(|_| "unspecified".into());
        let document = serde_json::json!({
            "case": case,
            "provenance": provenance,
            "producer": format!(
                "{EMIT}=1 cargo nextest run -p gammalooprs --lib --run-ignored all -E 'test(/uv::lorentz_default_tests::pinned_/)'"
            ),
            "values": values,
        });
        std::fs::create_dir_all(path.parent().unwrap())?;
        std::fs::write(&path, serde_json::to_string_pretty(&document)? + "\n")?;
        return Ok(());
    }
    let document: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&path)?)?;
    let expected = document["values"]
        .as_object()
        .ok_or_else(|| eyre!("{}: no `values` object", path.display()))?;
    assert_eq!(
        expected.keys().collect::<Vec<_>>(),
        values.keys().collect::<Vec<_>>(),
        "{case}: the pinned value names differ from the fixture"
    );
    for (name, value) in &outputs {
        let stored = expected[*name]
            .as_str()
            .ok_or_else(|| eyre!("{case}/{name}: the fixture value is not a string"))?;
        let actual = &values[*name];
        if stored == actual {
            continue;
        }
        match value {
            Pinned::Text(_) => panic!("{case}/{name}: expected {stored}, got {actual}"),
            Pinned::Atom(atom) => {
                let stored_atom = parse!(stored);
                let difference = canonical_tensor(&(atom - &stored_atom))?;
                assert!(
                    difference.together().is_zero(),
                    "{case}/{name}: expected {stored}, got {actual}, difference {difference}"
                );
            }
        }
    }
    Ok(())
}

/// Pole-part subtraction everywhere, RustRed with symbolic masters (no FORM).
fn pole_part_rustred() -> UVgenerationSettings {
    UVgenerationSettings {
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        vakint: VakintSettings {
            evaluation_methods: vec!["rustred".into()],
            normalization: "FMFTandMATAD".into(),
            additional_normalization: "1".into(),
            ..Default::default()
        },
        ..Default::default()
    }
}

/// The default settings (MUV, `MSbar`, `-1` per loop) with RustRed only.
fn default_rustred() -> UVgenerationSettings {
    UVgenerationSettings {
        vakint: VakintSettings {
            evaluation_methods: vec!["rustred".into()],
            ..Default::default()
        },
        ..Default::default()
    }
}

fn renormalization_part(
    graph: &Graph,
    model: &Model,
    settings: &UVgenerationSettings,
) -> Result<Atom> {
    let mut amplitude = AmplitudeGraph::new(graph.clone());
    Ok(amplitude.renormalization_part(model, settings)?.expression)
}

/// The amplitude route under both prescriptions.
fn forest_values(graph: &Graph, model: &Model) -> Result<Vec<(&'static str, Pinned)>> {
    Ok(vec![
        (
            "renormalization_part_pole_part",
            Pinned::Atom(renormalization_part(graph, model, &pole_part_rustred())?),
        ),
        (
            "renormalization_part_default",
            Pinned::Atom(renormalization_part(graph, model, &default_rustred())?),
        ),
    ])
}

fn rstar_counterterm(plan: &RStarPlan, graph: &Graph, model: &Model) -> Result<Atom> {
    let vakint = Vakint::new()?;
    plan.counterterm(graph, model, &vakint, &pole_part_rustred())
}

fn external_vertices(graph: &Graph) -> Vec<NodeIndex> {
    graph
        .iter_edges()
        .filter_map(|(pair, _, _)| match pair {
            HedgePair::Unpaired { hedge, .. } => Some(graph.node_id(hedge)),
            _ => None,
        })
        .collect()
}

/// The first two-point graph (distinct external vertices) generated with one
/// vertex rule only, accepted by `accept`.
fn self_energy(
    model: &Model,
    particle: impl Into<feynkit_generator::ParticleSelector> + Clone,
    loops: usize,
    rule: &str,
    accept: impl Fn(&Graph) -> bool,
) -> Result<Graph> {
    let options = GenerationOptions::default()
        .with_loop_count(loops, loops)?
        .max_vertices(2 * loops)
        .allow_self_loops(false)
        .projector(Atom::one())
        .numerator_grouping(NumeratorGrouping::None)
        .with_graph_filter(GenerationFilter::VertexAllow(vec![VertexSelector::Name(
            rule.into(),
        )]))
        .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
        .threads(1);
    let generated = Process::new([particle.clone()], [particle])
        .generate_diagrams(Arc::new(model.clone()), &options)?;
    for diagram in generated.diagrams {
        let graph = diagram.to_gamma_loop_graph(None, true)?;
        let external = external_vertices(&graph);
        if external.len() == 2 && external[0] != external[1] && accept(&graph) {
            return Ok(graph);
        }
    }
    Err(eyre!("no {loops}-loop self-energy with vertex {rule}"))
}

/// A ghost line through `2L` vertices with `L` nested gluon chords (the
/// selection of `rstar::matter_tests`, repeated here because that module is
/// private to `rstar`).
fn is_nested_ghost_ladder(graph: &Graph, model: &Model) -> bool {
    let mut external = Vec::new();
    let mut ghost_neighbors = BTreeMap::<NodeIndex, Vec<NodeIndex>>::new();
    let mut gluons = BTreeMap::new();
    let mut ghost_edges = 0;
    let key = |a: NodeIndex, b: NodeIndex| (a.min(b), a.max(b));
    for (pair, edge, data) in graph.iter_edges() {
        let Some(pdg) = data.data.particle_pdg_code(model).map(isize::abs) else {
            return false;
        };
        match pair {
            HedgePair::Unpaired { hedge, .. } if pdg == 9_000_005 => {
                external.push(graph.node_id(hedge));
            }
            HedgePair::Paired { source, sink } => {
                let a = graph.node_id(source);
                let b = graph.node_id(sink);
                match pdg {
                    9_000_005 => {
                        ghost_edges += 1;
                        ghost_neighbors.entry(a).or_default().push(b);
                        ghost_neighbors.entry(b).or_default().push(a);
                    }
                    21 if gluons.insert(key(a, b), edge).is_none() => {}
                    _ => return false,
                }
            }
            _ => return false,
        }
    }
    let loops = gluons.len();
    let vertices = 2 * loops;
    if external.len() != 2 || loops == 0 || ghost_edges + 1 != vertices {
        return false;
    }
    let mut line = vec![external[0]];
    while line.len() < vertices {
        let current = *line.last().unwrap();
        let Some(neighbors) = ghost_neighbors.get(&current) else {
            return false;
        };
        let next = neighbors
            .iter()
            .filter(|next| !line.contains(next))
            .copied()
            .collect::<Vec<_>>();
        if next.len() != 1 {
            return false;
        }
        line.push(next[0]);
    }
    line[vertices - 1] == external[1]
        && (0..loops)
            .all(|index| gluons.contains_key(&key(line[index], line[vertices - 1 - index])))
}

fn override_masses(graph: &mut Graph, mass: &Atom) {
    let edges = graph
        .iter_edges()
        .map(|(_, edge, _)| edge)
        .collect::<Vec<_>>();
    for edge in edges {
        let data = &mut graph.underlying[edge];
        data.particle = data.particle.clone().override_mass(Some(mass.clone()));
    }
}

/// Two-loop massless scalar sunrise: amplitude route and R\* (marked edge 0;
/// its R\* value is `1/4*dot(Q(3),Q(3))/ε` on the base).
#[test]
fn pinned_two_loop_scalar_sunrise() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let mut graph: Graph = finalized_runtime_dot!(
        digraph sunrise {
            graph [projector=1];
            node [num=1];
            edge [particle="scalar_1" num=1];
            e [style=invis];
            e -> A:0 [id=3 sink="{ufo_order:0}"];
            B:1 -> e [id=4 source="{ufo_order:0}"];
            A -> B [id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> B [id=1 lmb_id=0 source="{ufo_order:2}" sink="{ufo_order:2}"];
            A -> B [id=2 lmb_id=1 source="{ufo_order:3}" sink="{ufo_order:3}"];
        }, &model
    )?;
    override_masses(&mut graph, &Atom::Zero);
    let mut values = forest_values(&graph, &model)?;
    let plan = RStarPlan::new(&graph, &model, EdgeIndex(0), &pole_part_rustred())?;
    values.push((
        "rstar_counterterm",
        Pinned::Atom(rstar_counterterm(&plan, &graph, &model)?),
    ));
    check_or_emit("two_loop_scalar_sunrise", values)
}

/// Three-loop QCD ghost self-energy (nested gluon ladder, vertex `V_35`):
/// pole-part amplitude route and R\* with the automatic mark.
#[test]
fn pinned_three_loop_qcd_ghost() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let graph = self_energy(&model, "ghG", 3, "V_35", |graph| {
        is_nested_ghost_ladder(graph, &model)
    })?;
    let plan = RStarPlan::with_automatic_edge(&graph, &model, &pole_part_rustred())?;
    let values = vec![
        (
            "renormalization_part_pole_part",
            Pinned::Atom(renormalization_part(&graph, &model, &pole_part_rustred())?),
        ),
        (
            "rstar_counterterm",
            Pinned::Atom(rstar_counterterm(&plan, &graph, &model)?),
        ),
    ];
    check_or_emit("three_loop_qcd_ghost", values)
}

/// One-loop Higgs bubble of the Standard Model (the graph of
/// `scalars_integrated_cts_compare_legacy_and_hedge_poset`).
#[test]
fn pinned_one_loop_higgs_bubble() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let graph: Graph = finalized_runtime_dot!(
        digraph bub {
            graph [projector=1]
            edge [particle=H num=1]
            node [num=1]
            e        [style=invis]
            e -> A:0 [id=3 sink="{ufo_order:0}"]
            B:1 -> e [id=2 source="{ufo_order:0}"]
            A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"]
            A -> B [id=0 source="{ufo_order:2}" sink="{ufo_order:2}"]
        }, &model
    )?;
    check_or_emit("one_loop_higgs_bubble", forest_values(&graph, &model)?)
}

/// One-loop open quark line with a gluon (`V_135`).
#[test]
fn pinned_one_loop_quark_factorized_growth() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let graph = self_energy(&model, 2_i64, 1, "V_135", |_| true)?;
    check_or_emit(
        "one_loop_quark_factorized_growth",
        forest_values(&graph, &model)?,
    )
}

/// Two-loop gluon self-energy with a nested one-loop child (`V_36`). About 140
/// s with 16 test threads on a loaded host: run explicitly with `--run-ignored
/// only`.
#[test]
#[ignore = "slow: two-loop gluon forest under two prescriptions (about 140 s)"]
fn pinned_two_loop_gluon_factorized_growth() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let graph = self_energy(&model, 21_i64, 2, "V_36", |graph| {
        let mut endpoints = BTreeMap::new();
        graph.iter_edges().any(|(pair, edge, _)| {
            let HedgePair::Paired { source, sink } = pair else {
                return false;
            };
            let a = graph.node_id(source);
            let b = graph.node_id(sink);
            endpoints.insert((a.min(b), a.max(b)), edge).is_some()
        })
    })?;
    check_or_emit(
        "two_loop_gluon_factorized_growth",
        forest_values(&graph, &model)?,
    )
}

/// Three-loop massive banana (four equal-mass lines between two vertices;
/// the standalone graph of `embedded_massive_banana_counterterm_matches_standalone_polynomial`),
/// through the plain hedge-poset forest of its R\* plan, as in that test (the
/// amplitude route cannot route this graph's momenta on the base: "could not
/// solve momentum system for Vakint integrand").
#[test]
fn pinned_three_loop_massive_banana() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let mut graph: Graph = finalized_runtime_dot!(
        digraph G {
            graph [projector=0];
            node [num=1];
            edge [particle="scalar_1" num=1];
            e [style=invis];
            e -> A:0 [id=4 sink="{ufo_order:4}"];
            B:1 -> e [id=5 source="{ufo_order:4}"];
            A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:0}"];
            A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> B [id=2 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:2}"];
            A -> B [id=3 lmb_id=2 source="{ufo_order:3}" sink="{ufo_order:3}"];
        }, &model
    )?;
    let mass = Atom::var(symbolica::symbol!("lorentz_pin_banana_mass"; Scalar));
    override_masses(&mut graph, &mass);
    let settings = pole_part_rustred();
    let vakint = Vakint::new()?;
    let plan = RStarPlan::new(&graph, &model, EdgeIndex(0), &settings)?;
    let mut forest = plan.uv_forest(&graph, &settings);
    forest.integrate(&graph, &model, &vakint, &settings)?;
    let counterterm = forest.counterterm_for_support(&plan.support)?;
    check_or_emit(
        "three_loop_massive_banana",
        vec![("forest_counterterm_pole_part", Pinned::Atom(counterterm))],
    )
}

/// The settings serialisation is part of every counterterm-cache key: the
/// default (and a non-default `Conventional`) object must serialise to the
/// same JSON text as on the base.
#[test]
fn pinned_settings_serialisation() -> Result<()> {
    test_initialise()?;
    check_or_emit(
        "settings_serialisation",
        vec![
            (
                "default",
                Pinned::Text(serde_json::to_string(&UVgenerationSettings::default())?),
            ),
            (
                "pole_part_rustred",
                Pinned::Text(serde_json::to_string(&pole_part_rustred())?),
            ),
        ],
    )
}

/// The `Debug` text of settings with the host's default Vakint core count
/// (`vakint::default_n_cores`, which depends on the available parallelism
/// and the licence) written as `<default>`, so that the pinned text is the
/// same on every host.
fn host_independent_debug(settings: &UVgenerationSettings, alternate: bool) -> String {
    let text = if alternate {
        format!("{settings:#?}")
    } else {
        format!("{settings:?}")
    };
    host_independent(&text)
}

fn host_independent(text: &str) -> String {
    let cores = vakint::default_n_cores();
    text.replace(&format!("n_cores: {cores},"), "n_cores: <default>,")
}

/// The `Debug` text of the UV settings is a cache key: R\*'s
/// `PropagatorInsertionEvaluator` keys its bare and renormalised insertion
/// values on it, and through them the context hash of the Δ store. Its text
/// for the default settings (plain and alternate) and for the pole-part
/// settings of these pins must be what the base gives (up to the host's
/// default core count, [`host_independent_debug`]).
#[test]
fn pinned_settings_debug_text() -> Result<()> {
    test_initialise()?;
    check_or_emit(
        "settings_debug_text",
        vec![
            (
                "default",
                Pinned::Text(host_independent_debug(
                    &UVgenerationSettings::default(),
                    false,
                )),
            ),
            (
                "default_alternate",
                Pinned::Text(host_independent_debug(
                    &UVgenerationSettings::default(),
                    true,
                )),
            ),
            (
                "pole_part_rustred",
                Pinned::Text(host_independent_debug(&pole_part_rustred(), false)),
            ),
        ],
    )
}

/// The key R\* derives from the default settings: the settings key of
/// [`PropagatorInsertionEvaluator`], pinned with the host's default core
/// count written as `<default>` ([`host_independent_debug`]), and the Δ
/// store's context, which carries that key verbatim as its `settings`. The
/// rest of the context (key format, semantics, value format, vocabulary and
/// the process's `env` lines) does not depend on the settings, so with the
/// key unchanged the context hash is the base's. The context is
/// process-global: this test needs a process of its own (`cargo nextest`).
#[test]
fn pinned_rstar_settings_keys() -> Result<()> {
    test_initialise()?;
    let evaluator = PropagatorInsertionEvaluator::new(UVgenerationSettings::default());
    let key = evaluator.settings_key().to_owned();
    delta_store::set_context_part("uv_settings_key_pin", serde_json::json!("default settings"))
        .map_err(|error| eyre!("{error}: run this test in a process of its own"))?;
    let context = delta_store::context(&key)?;
    let json: serde_json::Value = serde_json::from_str(&context.json)?;
    assert_eq!(json["settings"].as_str(), Some(key.as_str()));
    check_or_emit(
        "rstar_settings_keys",
        vec![(
            "insertion_settings_key",
            Pinned::Text(host_independent(&key)),
        )],
    )
}

// ---------------------------------------------------------------------------
// Refusals of a non-conventional scheme and the scheme's settings surface.
// ---------------------------------------------------------------------------

fn bmhv_settings() -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
        ..pole_part_rustred()
    }
}

fn scalar_sunrise(model: &Model) -> Result<Graph> {
    let mut graph: Graph = finalized_runtime_dot!(
        digraph sunrise {
            graph [projector=1];
            node [num=1];
            edge [particle="scalar_1" num=1];
            e [style=invis];
            e -> A:0 [id=3 sink="{ufo_order:0}"];
            B:1 -> e [id=4 source="{ufo_order:0}"];
            A -> B [id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> B [id=1 lmb_id=0 source="{ufo_order:2}" sink="{ufo_order:2}"];
            A -> B [id=2 lmb_id=1 source="{ufo_order:3}" sink="{ufo_order:3}"];
        }, model
    )?;
    override_masses(&mut graph, &Atom::Zero);
    Ok(graph)
}

fn lorentz_error<T>(result: Result<T>) -> LorentzError {
    let Err(error) = result else {
        panic!("a non-conventional Lorentz scheme must be refused");
    };
    error
        .downcast_ref::<LorentzError>()
        .unwrap_or_else(|| panic!("not a LorentzError: {error:?}"))
        .clone()
}

#[test]
fn bmhv_is_refused_by_renormalization_part() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let graph = scalar_sunrise(&model)?;
    // The scalars model has no regularization block: the BMHV scheme has no
    // symbols there.
    assert!(matches!(
        lorentz_error(renormalization_part(&graph, &model, &bmhv_settings())),
        LorentzError::MissingRegularization(_)
    ));
    for orchestrator in [UVOrchestrator::LegacyDagForest, UVOrchestrator::Compare] {
        let settings = UVgenerationSettings {
            orchestrator,
            ..bmhv_settings()
        };
        assert!(matches!(
            lorentz_error(renormalization_part(&graph, &model, &settings)),
            LorentzError::UnsupportedOrchestrator(_)
        ));
    }
    Ok(())
}

#[test]
fn bmhv_is_refused_by_parametric_integrands() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let mut graph = scalar_sunrise(&model)?;
    let pattern = OrientationPattern::default();
    for orchestrator in [
        UVOrchestrator::HedgePoset,
        UVOrchestrator::LegacyDagForest,
        UVOrchestrator::Compare,
    ] {
        let cuts = CutStructure::empty(&graph);
        let result = orchestrator.parametric_integrands(
            &mut graph,
            &model,
            cuts,
            crate::utils::vakint()?,
            OrientationProjection::new(&[], &pattern),
            &bmhv_settings(),
        );
        assert!(matches!(
            lorentz_error(result),
            LorentzError::UnsupportedOrchestrator(_)
        ));
    }
    Ok(())
}

#[test]
fn bmhv_is_refused_by_rstar() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let graph = scalar_sunrise(&model)?;
    assert_eq!(
        lorentz_error(RStarPlan::with_automatic_edge(
            &graph,
            &model,
            &bmhv_settings()
        )),
        LorentzError::RstarNeedsConventional
    );
    assert_eq!(
        lorentz_error(RStarPlan::new(
            &graph,
            &model,
            EdgeIndex(0),
            &bmhv_settings()
        )),
        LorentzError::RstarNeedsConventional
    );
    // The conventional scheme is admitted.
    RStarPlan::with_automatic_edge(&graph, &model, &pole_part_rustred())?;
    Ok(())
}

#[test]
fn bmhv_is_refused_by_the_counterterm_cache() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let graph = scalar_sunrise(&model)?;
    let support = graph
        .no_dummy()
        .subtract(&graph.external_filter::<SuBitGraph>());
    let vakint = Vakint::new()?;
    let cache = CountertermCache::default();
    assert_eq!(
        lorentz_error(cache.counterterm(&graph, &support, &model, &vakint, &bmhv_settings())),
        LorentzError::CacheNeedsConventional
    );
    assert_eq!(cache.stats().misses, 0, "the refusal precedes every lookup");
    Ok(())
}

#[test]
fn bmhv_needs_the_regularization_symbols() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    assert!(matches!(
        LorentzCtx::new(&bmhv_settings(), &model).unwrap_err(),
        LorentzError::MissingRegularization(_)
    ));
    let conventional = LorentzCtx::new(&pole_part_rustred(), &model)?;
    assert_eq!(conventional.scalar_dimensions(), vec![GS.dim]);
    Ok(())
}

/// The truncation guard takes the scheme's scalar dimension symbols: a scalar
/// hatted dimension passes the conventional guard (it is an `epsilon`-free
/// constant there) and is found by a guard that lists it; a Lorentz slot
/// `mink(d, i)` is never a scalar occurrence.
#[test]
fn truncation_guard_takes_the_scheme_dimensions() -> Result<()> {
    test_initialise()?;
    let hat = symbolica::symbol!("lorentz_pin_hat_dimension");
    let slot = Minkowski {}.new_rep(GS.dim).to_symbolic([Atom::num(1)]);
    let lorentz_only = function!(symbolica::symbol!("lorentz_pin_vector"), &slot);
    let scalar_hat = Atom::var(hat) * &lorentz_only / Atom::var(GS.dim_epsilon);
    assert_eq!(scalar_dimension(&lorentz_only), None);
    assert_eq!(scalar_dimension_in(&lorentz_only, &[GS.dim, hat]), None);
    assert_eq!(scalar_dimension(&scalar_hat), None);
    assert!(scalar_dimension_in(&scalar_hat, &[GS.dim, hat]).is_some());
    let scalar_d = Atom::var(GS.dim) / Atom::var(GS.dim_epsilon);
    assert_eq!(
        scalar_dimension(&scalar_d),
        scalar_dimension_in(&scalar_d, &[GS.dim])
    );
    Ok(())
}

/// The `Debug` text omits the scheme at its default (an explicit
/// `Conventional {}` gives the default text) and names any other scheme, so
/// the cache keys made from it tell the schemes apart.
#[test]
fn debug_text_names_a_non_default_scheme() -> Result<()> {
    test_initialise()?;
    let conventional = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Conventional {},
        ..pole_part_rustred()
    };
    assert_eq!(
        format!("{conventional:?}"),
        format!("{:?}", pole_part_rustred())
    );
    assert_eq!(
        format!("{conventional:#?}"),
        format!("{:#?}", pole_part_rustred())
    );
    let bmhv = format!("{:?}", bmhv_settings());
    let plain = format!("{:?}", pole_part_rustred());
    assert_ne!(bmhv, plain);
    assert_eq!(
        bmhv,
        format!(
            "{}, lorentz_scheme: {:?} }}",
            plain.strip_suffix(" }").unwrap(),
            bmhv_settings().lorentz_scheme
        )
    );
    assert_ne!(
        PropagatorInsertionEvaluator::new(bmhv_settings()).settings_key(),
        PropagatorInsertionEvaluator::new(pole_part_rustred()).settings_key()
    );
    Ok(())
}

/// How the settings of a scheme are written and read again. What a setting does is not asked here: the test passes too if
/// nobody reads `barred_line_indices`.
#[test]
fn lorentz_scheme_serialisation() -> Result<()> {
    test_initialise()?;
    // Default: omitted, and an absent key deserialises to it.
    let default = UVgenerationSettings::default();
    assert!(!serde_json::to_string(&default)?.contains("lorentz_scheme"));
    let parsed: UVgenerationSettings = serde_json::from_str("{}")?;
    assert_eq!(parsed.lorentz_scheme, UvLorentzScheme::Conventional {});
    // BMHV: tagged, defaults filled in, round trip, unknown fields refused.
    let parsed: UVgenerationSettings =
        serde_json::from_str(r#"{"lorentz_scheme": {"scheme": "bmhv", "max_split_gammas": 8}}"#)?;
    let UvLorentzScheme::Bmhv(bmhv) = &parsed.lorentz_scheme else {
        panic!("expected the BMHV scheme, got {:?}", parsed.lorentz_scheme);
    };
    assert_eq!(bmhv.max_split_gammas, 8);
    assert_eq!(
        bmhv.insertion_roles,
        BmhvSchemeSettings::default().insertion_roles
    );
    let text = serde_json::to_string(&parsed)?;
    assert!(
        text.contains(r#""lorentz_scheme":{"scheme":"bmhv""#),
        "{text}"
    );
    // The admission of barred lines: written only when it is set.
    assert!(!bmhv.barred_line_indices);
    assert!(!text.contains("barred_line_indices"), "{text}");
    let barred: UvLorentzScheme =
        serde_json::from_str(r#"{"scheme": "bmhv", "barred_line_indices": true}"#)?;
    let barred_text = serde_json::to_string(&barred)?;
    assert!(
        barred_text.contains(r#""barred_line_indices":true"#),
        "{barred_text}"
    );
    assert_eq!(
        serde_json::from_str::<UvLorentzScheme>(&barred_text)?,
        barred
    );
    let again: UVgenerationSettings = serde_json::from_str(&text)?;
    assert_eq!(again.lorentz_scheme, parsed.lorentz_scheme);
    assert!(
        serde_json::from_str::<UvLorentzScheme>(r#"{"scheme": "bmhv", "unknown": 1}"#).is_err()
    );
    assert!(serde_json::from_str::<UvLorentzScheme>(r#"{"scheme": "ndr"}"#).is_err());
    // A non-default scheme changes the settings text, hence every cache key.
    assert_ne!(
        serde_json::to_string(&bmhv_settings())?,
        serde_json::to_string(&pole_part_rustred())?
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// BEGIN ALGEBRA SITES (the base form of this section emits its fixture)
//
// The algebra of the three kernel sites on inputs that tell the settings apart:
// a repeated gamma pair and a closed trace (gamma algebra on or off), two
// orders of an open Dirac word (canonical against repeated-pair chain ordering)
// and contracted Levi-Civita pairs (epsilon contraction on or off). The graph
// pins above do not see these settings (no graph in them separates them after
// the integration). The expected values are the outputs of the site functions
// as they stood before these settings existed (`contract_to_dots`, `simplify`
// and `reduce_integrated_numerator`) on the same inputs;
// `algebra_site_inputs_separate_the_settings` shows that each input set is
// sensitive to the setting it is there for.
// ---------------------------------------------------------------------------

fn algebra_site_inputs() -> Vec<(&'static str, Atom)> {
    let mink_d = Minkowski {}.new_rep(GS.dim);
    let mink_4 = Minkowski {}.new_rep(4);
    let spin = Bispinor {}.new_rep(4);
    let index = |n: u16| Atom::from(Aind::Hedge(n, 1));
    let port = |n: u16| spin.to_symbolic([index(n)]);
    let gamma = |left: u16, right: u16, slot: &Atom| {
        function!(idenso::dirac::AGS.gamma, port(left), port(right), slot)
    };
    let momentum = |edge: usize, slot: &Atom| function!(GS.emr_mom, edge, slot);
    let epsilon = |slots: [&Atom; 4]| idenso::epsilon::epsilon(slots);
    let d = |n: u16| mink_d.to_symbolic([index(n)]);
    let four = |n: u16| mink_4.to_symbolic([index(n)]);

    // gamma^mu Q7-slash gamma_mu between open ports 1 and 2.
    let sandwich =
        gamma(1, 11, &d(20)) * gamma(11, 12, &d(21)) * gamma(12, 2, &d(20)) * momentum(7, &d(21));
    // Tr(Q1-slash Q2-slash Q3-slash Q4-slash).
    let trace = gamma(13, 14, &d(22))
        * gamma(14, 15, &d(23))
        * gamma(15, 16, &d(24))
        * gamma(16, 13, &d(25))
        * momentum(1, &d(22))
        * momentum(2, &d(23))
        * momentum(3, &d(24))
        * momentum(4, &d(25));
    // Open words Q1-slash Q2-slash and Q2-slash Q1-slash, and a word of three.
    let word_12 =
        gamma(1, 17, &d(26)) * gamma(17, 2, &d(27)) * momentum(1, &d(26)) * momentum(2, &d(27));
    let word_21 =
        gamma(1, 18, &d(28)) * gamma(18, 2, &d(29)) * momentum(2, &d(28)) * momentum(1, &d(29));
    let word_312 = gamma(1, 19, &d(30))
        * gamma(19, 31, &d(32))
        * gamma(31, 2, &d(33))
        * momentum(3, &d(30))
        * momentum(1, &d(32))
        * momentum(2, &d(33));
    // eps(mu, nu, rho, sigma) eps(mu, nu, rho, tau) Q1^sigma Q2^tau, four-dimensional slots.
    let epsilon_pair = epsilon([&four(40), &four(41), &four(42), &four(43)])
        * epsilon([&four(40), &four(41), &four(42), &four(44)])
        * momentum(1, &four(43))
        * momentum(2, &four(44));
    // eps(Q1, Q2, Q3, mu) eps(Q1, Q2, Q4, mu), four-dimensional slots.
    let epsilon_vectors = epsilon([&four(45), &four(46), &four(47), &four(48)])
        * epsilon([&four(49), &four(50), &four(51), &four(48)])
        * momentum(1, &four(45))
        * momentum(2, &four(46))
        * momentum(3, &four(47))
        * momentum(1, &four(49))
        * momentum(2, &four(50))
        * momentum(4, &four(51));
    vec![
        ("dirac_sandwich", sandwich),
        ("dirac_trace", trace),
        ("dirac_word_12", word_12),
        ("dirac_word_21", word_21),
        ("dirac_word_312", word_312),
        ("epsilon_pair", epsilon_pair),
        ("epsilon_vectors", epsilon_vectors),
    ]
}

fn conventional_ctx() -> Result<LorentzCtx> {
    let model = load_generic_model("scalars");
    Ok(LorentzCtx::new(&UVgenerationSettings::default(), &model)?)
}

/// The local Taylor step's contraction (`contract_to_dots`, also the algebra of `t`).
fn local_site(expression: &Atom) -> Result<Atom> {
    contract_to_dots(expression, &conventional_ctx()?.local_algebra())
}

/// The algebra before the vacuum integration (`simplify` in `Integrated::run`).
fn pre_integration_site(expression: &Atom) -> Result<Atom> {
    integrated_simplify(expression, &conventional_ctx()?.pre_integration_algebra())
}

/// The algebra after the vacuum integration.
fn after_integration_site(expression: &Atom) -> Result<Atom> {
    conventional_ctx()?.after_integration(expression.clone())
}

fn algebra_site_outputs() -> Result<Vec<(String, Atom)>> {
    let mut outputs = Vec::new();
    for (name, input) in algebra_site_inputs() {
        outputs.push((format!("local/{name}"), local_site(&input)?));
        outputs.push((
            format!("pre_integration/{name}"),
            pre_integration_site(&input)?,
        ));
        outputs.push((
            format!("after_integration/{name}"),
            after_integration_site(&input)?,
        ));
    }
    Ok(outputs)
}

#[test]
fn pinned_algebra_sites() -> Result<()> {
    test_initialise()?;
    let outputs = algebra_site_outputs()?;
    check_or_emit(
        "algebra_sites",
        outputs
            .iter()
            .map(|(name, atom)| (name.as_str(), Pinned::Atom(atom.clone())))
            .collect(),
    )
}

// END ALGEBRA SITES

/// The gamma and Levi-Civita settings of the conventional arms are visible
/// on the inputs of `pinned_algebra_sites`: replacing either by its
/// alternative changes at least one canonical output of the site it belongs
/// to, so such a change of the conventional local or integration algebra
/// cannot pass that pin. The pin compares canonical values; a setting that
/// changes only the written form (such as the contraction mode) is pinned by
/// [`conventional_arms_are_the_base_expressions`].
#[test]
fn algebra_site_inputs_separate_the_settings() -> Result<()> {
    test_initialise()?;
    let ctx = conventional_ctx()?;
    let inputs = algebra_site_inputs();
    let local = ctx.local_algebra();
    let integration = ctx.pre_integration_algebra();
    type Site = fn(&Atom, &AlgebraSettings) -> Result<Atom>;
    let local_site: Site = |x, algebra| contract_to_dots(x, algebra);
    let pre_site: Site = |x, algebra| integrated_simplify(x, algebra);
    let after_site: Site = |x, algebra| Integrated::reduce_integrated_numerator_with(x, algebra);
    let alternatives: Vec<(&str, Site, &AlgebraSettings, AlgebraSettings)> = vec![
        (
            "local, gamma: None",
            local_site,
            &local,
            AlgebraSettings {
                gamma: None,
                ..local.clone()
            },
        ),
        (
            "local, epsilon: false",
            local_site,
            &local,
            AlgebraSettings {
                epsilon: false,
                ..local.clone()
            },
        ),
        (
            "local, gamma: canonical",
            local_site,
            &local,
            AlgebraSettings {
                gamma: Some(GammaSimplifySettings::canonical()),
                ..local.clone()
            },
        ),
    ];
    let mut alternatives = alternatives;
    for (site_name, site) in [
        ("pre-integration", pre_site),
        ("after-integration", after_site),
    ] {
        for (what, alternative) in [
            (
                "gamma: default",
                AlgebraSettings {
                    gamma: Some(GammaSimplifySettings::default()),
                    ..integration.clone()
                },
            ),
            (
                "gamma: None",
                AlgebraSettings {
                    gamma: None,
                    ..integration.clone()
                },
            ),
            (
                "epsilon: false",
                AlgebraSettings {
                    epsilon: false,
                    ..integration.clone()
                },
            ),
        ] {
            let label: &'static str = Box::leak(format!("{site_name}, {what}").into_boxed_str());
            alternatives.push((label, site, &integration, alternative));
        }
    }
    let mut blind = Vec::new();
    for (label, site, conventional, alternative) in &alternatives {
        let mut separating = Vec::new();
        for (name, input) in &inputs {
            let expected = canonical_string(&site(input, conventional)?)?;
            // An output the canonical form cannot read (for instance an
            // uncontracted Levi-Civita pair) differs too.
            let changed = match site(input, alternative).and_then(|value| canonical_string(&value))
            {
                Ok(text) => text,
                Err(error) => format!("error: {error}"),
            };
            if expected != changed {
                separating.push(*name);
            }
        }
        println!("{label}: separated by {separating:?}");
        if separating.is_empty() {
            blind.push(*label);
        }
    }
    assert!(
        blind.is_empty(),
        "no input separates these alternatives from the conventional algebra: {blind:?}"
    );
    Ok(())
}

/// The conventional arms of [`LorentzCtx`] are the expressions the forest
/// used before the scheme existed: field by field, the algebra literals of
/// `contract_to_dots` and `t` (local Taylor step) and of `simplify` and
/// `reduce_integrated_numerator` (around the integration); every Lorentz slot
/// of the node numerator mapped to `d` (`to_d_dim` in `grow`); `d` as the only
/// scalar dimension; the numerator handed to Vakint unchanged. The pins
/// compare values, so an arm that changes only the written form of its
/// output (for instance the contraction mode) is caught here, not there.
#[test]
fn conventional_arms_are_the_base_expressions() -> Result<()> {
    test_initialise()?;
    let ctx = conventional_ctx()?;
    assert_eq!(
        ctx.local_algebra(),
        AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default()),
            epsilon: true,
            contract: AlgebraContraction::Dots,
            ..Default::default()
        }
    );
    assert_eq!(
        ctx.pre_integration_algebra(),
        AlgebraSettings {
            gamma: Some(GammaSimplifySettings::canonical()),
            epsilon: true,
            ..Default::default()
        }
    );
    let mink_d = Minkowski {}.new_rep(GS.dim);
    let mink_4 = Minkowski {}.new_rep(4);
    let index = |n: u16| Atom::from(Aind::Hedge(n, 1));
    let momentum = |edge: usize, slot: &Atom| function!(GS.emr_mom, edge, slot);
    let pair = |slot: &Atom| momentum(1, slot) * momentum(2, slot);
    let numerator = pair(&mink_4.to_symbolic([index(1)])) + pair(&mink_d.to_symbolic([index(2)]));
    let expected = pair(&mink_d.to_symbolic([index(1)])) + pair(&mink_d.to_symbolic([index(2)]));
    let mapped = ctx.numerator_dimensions(numerator.clone());
    assert!(
        (&mapped - &expected).expand().is_zero(),
        "numerator dimensions: {mapped} != {expected}"
    );
    assert_eq!(ctx.scalar_dimensions(), vec![GS.dim]);
    assert_eq!(
        ctx.before_canonicalize(numerator.clone(), &mut SpectatorAliases::default())?,
        numerator
    );
    Ok(())
}

/// The truncation guard of the forest's final epsilon series takes the
/// scheme's dimension symbols: under the conventional scheme a scalar `d` is
/// rewritten as `4 - 2 epsilon` before the expansion, so no `d` is left in
/// any coefficient.
#[test]
fn epsilon_series_guards_the_scheme_dimensions() -> Result<()> {
    test_initialise()?;
    let ctx = conventional_ctx()?;
    let epsilon = Atom::var(GS.dim_epsilon);
    let value = Atom::var(GS.dim) / &epsilon + Atom::var(GS.dim).pow(2);
    let laurent = |value: &Atom| -> Result<Atom> {
        let mut sum = Atom::Zero;
        for (power, coefficient) in ctx.epsilon_series(value, 2)?.terms() {
            sum += coefficient * Atom::var(GS.dim_epsilon).pow(power);
        }
        Ok(sum.expand())
    };
    let expanded = laurent(&value)?;
    assert!(
        !expanded.contains_symbol(GS.dim),
        "a scalar d reached the coefficients: {expanded}"
    );
    let expected = (Atom::num(4) - Atom::num(2) * &epsilon) / &epsilon
        + (Atom::num(4) - Atom::num(2) * &epsilon).pow(2);
    let expected = laurent(&expected)?;
    assert!(
        (&expanded - &expected).expand().is_zero(),
        "{expanded} != {expected}"
    );
    Ok(())
}
