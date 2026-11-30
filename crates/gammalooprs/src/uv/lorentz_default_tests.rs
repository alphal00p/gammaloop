//! Gate G0 of the Lorentz-scheme refactor: the default (`Conventional`)
//! scheme must leave every output of the UV forest unchanged.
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
//!
//! A value is compared as the canonical string of its canonical tensor form
//! (contracted indices relabelled, colour simplified, dot products); if the
//! strings differ, the stored string is parsed back and the difference must
//! canonicalize to zero.

use std::{collections::BTreeMap, path::PathBuf, sync::Arc};

use eyre::{Result, eyre};
use feynkit_generator::{
    GenerationFilter, GenerationOptions, NumeratorGrouping, Process, VertexSelector,
};
use idenso::{
    CookMode, CookSettings,
    color::ColorSimplifySettings,
    tensor::{AlgebraSettings, SymbolicTensor},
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
    processes::AmplitudeGraph,
    settings::global::OrientationPattern,
    utils::{GS, load_generic_model},
    uv::{
        ApproximationType, BmhvSchemeSettings, LorentzError, RenormalizationPrescriptionSettings,
        UVOrchestrator, UVgenerationSettings, UvLorentzScheme,
        approx::{
            CutStructure, OrientationProjection,
            integrated::{scalar_dimension, scalar_dimension_in},
        },
        lorentz::LorentzCtx,
        rstar::{CountertermCache, RStarPlan},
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
                "{EMIT}=1 cargo nextest run -p gammalooprs --lib -E 'test(/uv::lorentz_default_tests::/)'"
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

/// One-loop open quark line with a gluon (`V_135`, the quark case of
/// `local_4d`'s `factorized_growth` tests).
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

/// Two-loop gluon self-energy with a nested one-loop child (`V_36`, the
/// nested gluon case of `local_4d`'s `factorized_growth` tests). About 140 s
/// with 16 test threads on a loaded host: run explicitly by gate G0.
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
    assert_eq!(
        lorentz_error(renormalization_part(&graph, &model, &bmhv_settings())),
        LorentzError::NotImplemented("bmhv")
    );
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
fn bmhv_has_no_kernel_yet() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    assert_eq!(
        LorentzCtx::new(&bmhv_settings(), &model).unwrap_err(),
        LorentzError::NotImplemented("bmhv")
    );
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
