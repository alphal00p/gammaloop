//! Proper UV children computed recursively by R* (`GAMMALOOP_UV_CHILDREN=rstar`)
//! must equal the massive R operation's `Delta(S)` exactly.
//!
//! The inputs are production background-field QCD diagrams (the prepared
//! two- to four-loop inputs of the beta-function project and its five-loop
//! diagram 41295), loaded with the project's model. Both results are routed
//! in the parent graph's loop-momentum basis, which imposes momentum
//! conservation on the child's boundary momenta, before tensor canonization.
//!
//! Child comparisons use colour-factored diagrams, as production does (beta's
//! `color::factor_color` keeps one colour row of every local rule and moves
//! the closed colour network into a coefficient outside R*): the open-index
//! colour simplifier has no unique basis for children with several open
//! adjoint indices, so full-colour children are compared only where it has.
//!
//! The tests run with the production stream piece limit: they compare the two
//! routes, not the streamed maps. (With the test limit of one byte, the
//! streamed outer simplification of a child root with open Dirac chains is a
//! different spelling of the whole map's result; `report_check` compares that
//! stage by value since F39, see `streamed::VALUE_STAGES`.)

use std::{
    collections::BTreeSet,
    sync::Arc,
    time::{Duration, Instant},
};

use eyre::{Result, WrapErr, ensure, eyre};
use feynkit_graph::FeynmanDiagram;
use idenso::{
    CookMode, CookSettings,
    representations::{ColorAdjoint, ColorFundamental, ColorSextet},
    tensor::SymbolicTensor,
};
use linnet::half_edge::{
    involution::EdgeIndex,
    subgraph::{Inclusion, ModifySubSet, SuBitGraph, SubSetLike},
};
use spenso::shadowing::TensorCollectFilter;
use symbolica::atom::{Atom, AtomCore};
use vakint::Vakint;

use crate::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    graph::{Graph, LMBext},
    initialisation::test_initialise,
    model::Model,
    utils::{GS, W_},
    uv::{
        ApproximationType, RenormalizationPrescriptionSettings, UVgenerationSettings,
        approx::streamed::{with_piece_limit, with_production_piece_limit},
        settings::VakintSettings as GammaVakintSettings,
        uv_graph::UVE,
    },
};

use super::{
    ChildMass, CountertermCache, MassiveRoutes, RStarPlan, UvChildClosure, UvChildrenRoute,
    tests::canonical_tensor,
};

const MODEL: &str = include_str!("testdata/background_qcd.json");
const RSTAR: UvChildrenRoute = UvChildrenRoute::Rstar { min_loops: 1 };

pub(super) fn load(dot: &str) -> Result<FeynmanDiagram> {
    let model = Model::from_json(MODEL).map_err(|error| eyre!("{error}"))?;
    FeynmanDiagram::from_dot(model, dot).map_err(|error| eyre!("{error}"))
}

/// One colour channel of the diagram with its colour factored out: every
/// vertex and propagator rule keeps the residual of its first colour row, as
/// in a branch of beta's `color::factor_color` (which also weights rows of
/// multi-row rules; the R* operations are linear in each local rule).
pub(super) fn colour_factored(diagram: &FeynmanDiagram) -> Result<FeynmanDiagram> {
    let filter = || {
        TensorCollectFilter::Reps([
            ColorAdjoint {}.into(),
            ColorFundamental {}.into(),
            ColorSextet {}.into(),
        ])
    };
    let mut vertices = Vec::new();
    for (id, vertex) in diagram.vertices() {
        let rows = vertex.numerator.coefficient_list(filter())?;
        if let Some((_, residual)) = rows.into_iter().next() {
            vertices.push((id, residual));
        }
    }
    let mut edges = Vec::new();
    for (id, _, edge) in diagram.edges() {
        let rows = edge.numerator.coefficient_list(filter())?;
        if let Some((_, residual)) = rows.into_iter().next() {
            edges.push((id, residual));
        }
    }
    diagram
        .clone()
        .with_numerator_fragments(vertices, edges)
        .map_err(|error| eyre!("{error}"))
}

/// The beta engine's UV settings (MS-bar, RustRed before Forcer).
pub(super) fn settings() -> UVgenerationSettings {
    UVgenerationSettings {
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        vakint: GammaVakintSettings {
            evaluation_methods: vec!["rustred".into(), "forcer".into()],
            normalization: "MSbar".into(),
            additional_normalization: "1".into(),
            ..Default::default()
        },
        ..Default::default()
    }
}

/// The settings of the massive route's child requests (`uv_family_requests`).
fn massive_settings(settings: &UVgenerationSettings) -> UVgenerationSettings {
    UVgenerationSettings {
        generate_integrated: true,
        add_marker: false,
        subtract_uv: true,
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            overrides: Vec::new(),
        },
        ..settings.clone()
    }
}

/// Route every edge momentum in the parent's basis: boundary momenta of a
/// child are then independent variables, whichever subset each route used.
fn parent_frame(graph: &Graph, expression: &Atom) -> Atom {
    let all: SuBitGraph = graph.underlying.full_filter();
    let rules =
        graph.normal_emr_replacement(&all, &graph.loop_momentum_basis, &[W_.x___], |_| true);
    expression.replace_multiple(&rules).expand()
}

fn assert_same_delta(graph: &Graph, label: &str, actual: &Atom, expected: &Atom) -> Result<()> {
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let canonical = |value: &Atom| -> Result<Atom> {
        let simplified = canonical_tensor(&parent_frame(graph, value))?;
        let tensor =
            SymbolicTensor::infer_indexed(cooking.try_cook(simplified.as_view())?)?.canonize()?;
        Ok(cooking.uncook(tensor.expression().as_view()).expand())
    };
    let actual = canonical(actual)?;
    let expected = canonical(expected)?;
    if (&actual - &expected).together().is_zero() {
        return Ok(());
    }
    // Different canonical spellings of one tensor: reduce the difference.
    let difference = canonical_tensor(&(&actual - &expected))?;
    ensure!(
        difference.together().is_zero(),
        "{label}: recursive R*: {actual}\nmassive R: {expected}\ndifference: {difference}"
    );
    Ok(())
}

#[derive(Default, Debug)]
struct Coverage {
    children: usize,
    nonzero: usize,
    quark: usize,
    ghost: usize,
    degrees: BTreeSet<i32>,
    loops: BTreeSet<usize>,
    nested: usize,
    marked: usize,
    rstar_time: Duration,
    massive_time: Duration,
}

fn species(graph: &Graph, model: &Model, support: &SuBitGraph) -> (bool, bool) {
    let mut quark = false;
    let mut ghost = false;
    for (_, _, data) in graph.iter_edges_of(support) {
        match data.data.particle_pdg_code(model).map(isize::abs) {
            Some(1) => quark = true,
            Some(9000005) => ghost = true,
            _ => {}
        }
    }
    (quark, ghost)
}

/// Compare every proper UV child of the diagram's automatic R* plan, computed
/// on the massless graph by recursive R* and by the massive R operation.
fn compare_children(
    name: &str,
    dot: &str,
    vakint: &Vakint,
    max_loops: usize,
    full_colour: bool,
    coverage: &mut Coverage,
) -> Result<()> {
    compare_children_with(
        name,
        dot,
        vakint,
        max_loops,
        full_colour,
        UvChildClosure::Off,
        coverage,
    )
}

fn compare_children_with(
    name: &str,
    dot: &str,
    vakint: &Vakint,
    max_loops: usize,
    full_colour: bool,
    closure: UvChildClosure,
    coverage: &mut Coverage,
) -> Result<()> {
    let diagram = if full_colour {
        load(dot)?
    } else {
        colour_factored(&load(dot)?)?
    };
    let graph = diagram.to_gamma_loop_graph(None, true)?;
    let model = diagram.model();
    let settings = settings();
    let massive = massive_settings(&settings);
    let plan = RStarPlan::with_automatic_edge(&graph, model, &settings)?;
    let massive_cache = CountertermCache::default();
    let rstar_cache = Arc::new(CountertermCache::default());
    let marked = graph[&plan.marked_edge].1;
    for call in &plan.counterterms {
        let support = &call.argument.support;
        if call.argument.loops > max_loops {
            continue;
        }
        let started = Instant::now();
        let expected = massive_cache
            .counterterm(&graph, support, model, vakint, &massive)?
            .replace(GS.m_uv_expansion)
            .with(GS.m_uv_vacuum);
        coverage.massive_time += started.elapsed();
        let started = Instant::now();
        let actual = RStarPlan::rstar_child_counterterm(
            &rstar_cache,
            &graph,
            support,
            model,
            vakint,
            &settings,
            RSTAR,
            closure,
        )
        .wrap_err_with(|| format!("{name}: R* child {}", support.string_label()))?;
        coverage.rstar_time += started.elapsed();
        ensure!(
            !actual.contains_symbol(GS.m_uv_vacuum)
                && !actual.contains_symbol(GS.m_uv_expansion)
                && !actual.contains_symbol(*super::REFERENCE_MASS_SQUARED),
            "{name}: an R* child retains an auxiliary or reference mass: {actual}"
        );
        let label = format!(
            "{name}{} child {} ({} loops, degree {})",
            if full_colour { " full colour" } else { "" },
            support.string_label(),
            call.argument.loops,
            call.taylor_order
        );
        assert_same_delta(&graph, &label, &actual, &expected)?;
        let (quark, ghost) = species(&graph, model, support);
        coverage.children += 1;
        coverage.nonzero += usize::from(!expected.expand().is_zero());
        coverage.quark += usize::from(quark);
        coverage.ghost += usize::from(ghost);
        coverage.degrees.insert(call.taylor_order);
        coverage.loops.insert(call.argument.loops);
        coverage.nested += usize::from(
            plan.counterterms
                .iter()
                .any(|other| other != call && support.includes(&other.argument.support)),
        );
        coverage.marked += usize::from(support.includes(&marked));
        eprintln!("RECURSIVE_CHILD_EQUAL {label} quark={quark} ghost={ghost}");
    }
    Ok(())
}

#[test]
fn background_two_and_three_loop_children_match_massive_r() -> Result<()> {
    with_production_piece_limit(background_two_and_three_loop_children_match_massive_r_body)
}

fn background_two_and_three_loop_children_match_massive_r_body() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let mut coverage = Coverage::default();
    for (name, dot) in [
        ("L2/0", include_str!("testdata/l2-d0.dot")),
        ("L2/6", include_str!("testdata/l2-d6.dot")),
        ("L2/7", include_str!("testdata/l2-d7.dot")),
        ("L2/8", include_str!("testdata/l2-d8.dot")),
        ("L2/12", include_str!("testdata/l2-d12.dot")),
        ("L3/166", include_str!("testdata/l3-d166.dot")),
        ("L3/185", include_str!("testdata/l3-d185.dot")),
        ("L3/241", include_str!("testdata/l3-d241.dot")),
    ] {
        compare_children(name, dot, &vakint, usize::MAX, false, &mut coverage)?;
    }
    eprintln!("RECURSIVE_COVERAGE two/three loops: {coverage:?}");
    // Full colour, where every child has a unique open colour invariant.
    let mut full = Coverage::default();
    for (name, dot) in [
        ("L2/6", include_str!("testdata/l2-d6.dot")),
        ("L2/7", include_str!("testdata/l2-d7.dot")),
        ("L2/8", include_str!("testdata/l2-d8.dot")),
        ("L2/12", include_str!("testdata/l2-d12.dot")),
    ] {
        compare_children(name, dot, &vakint, usize::MAX, true, &mut full)?;
    }
    eprintln!("RECURSIVE_COVERAGE full colour: {full:?}");
    ensure!(coverage.quark > 0 && coverage.ghost > 0, "{coverage:?}");
    ensure!(
        coverage.loops.contains(&2) && coverage.nested > 0,
        "{coverage:?}"
    );
    ensure!(
        coverage.degrees.is_superset(&BTreeSet::from([0, 1, 2])),
        "{coverage:?}"
    );
    ensure!(coverage.nonzero > 0, "{coverage:?}");
    Ok(())
}

/// Four-loop graphs whose three-loop children are quark self-energies (the
/// one-loop-lower analogue of the four-loop insertion of diagram 41295), with
/// a gluon bubble or a ghost loop inside, and all of their nested children.
#[test]
fn background_four_loop_children_match_massive_r() -> Result<()> {
    with_production_piece_limit(background_four_loop_children_match_massive_r_body)
}

fn background_four_loop_children_match_massive_r_body() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let mut coverage = Coverage::default();
    for (name, dot) in [
        ("L4/2774", include_str!("testdata/l4-d2774.dot")),
        ("L4/4613", include_str!("testdata/l4-d4613.dot")),
    ] {
        compare_children(name, dot, &vakint, 3, false, &mut coverage)?;
    }
    eprintln!("RECURSIVE_COVERAGE four loops: {coverage:?}");
    ensure!(coverage.loops.contains(&3), "{coverage:?}");
    ensure!(coverage.quark > 0 && coverage.ghost > 0, "{coverage:?}");
    Ok(())
}

/// The plan-level switch: children of either route, the root counterterm
/// built from them, and the extraction path's massless children.
#[test]
fn rstar_route_reproduces_plan_children_and_root_counterterms() -> Result<()> {
    with_production_piece_limit(rstar_route_reproduces_plan_children_and_root_counterterms_body)
}

fn rstar_route_reproduces_plan_children_and_root_counterterms_body() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let settings = settings();
    let mass = Atom::var(*super::REFERENCE_MASS_SQUARED).sqrt();
    let mut fallbacks = 0;
    for (name, dot) in [
        ("L2/8", include_str!("testdata/l2-d8.dot")),
        ("L3/185", include_str!("testdata/l3-d185.dot")),
        ("L3/241", include_str!("testdata/l3-d241.dot")),
    ] {
        let diagram = load(dot)?;
        let graph = diagram.to_gamma_loop_graph(None, true)?;
        let model = diagram.model();
        let massive_plan = RStarPlan::with_automatic_edge(&graph, model, &settings)?
            .with_uv_children(UvChildrenRoute::Massive);
        let rstar_plan =
            RStarPlan::with_automatic_edge(&graph, model, &settings)?.with_uv_children(RSTAR);
        assert_eq!(massive_plan.marked_edge, rstar_plan.marked_edge);
        let marked = graph[&rstar_plan.marked_edge].1;
        let massive =
            massive_plan.evaluate_uv_children(&graph, model, &mass, &vakint, &settings)?;
        let rstar = rstar_plan.evaluate_uv_children(&graph, model, &mass, &vakint, &settings)?;
        let massless = rstar_plan.evaluate_uv_children_for(
            &graph,
            model,
            &mass,
            &vakint,
            &settings,
            ChildMass::Zero,
        )?;
        ensure!(massive.len() == rstar.len() && massive.len() == massless.len());
        for call in &rstar_plan.counterterms {
            let support = &call.argument.support;
            let label = format!("{name} plan child {}", support.string_label());
            if support.includes(&marked) && call.taylor_order >= 2 {
                fallbacks += 1;
            }
            assert_same_delta(&graph, &label, &rstar[support], &massive[support])?;
            let at_zero = massive[support]
                .replace(*super::REFERENCE_MASS_SQUARED)
                .with(Atom::Zero);
            assert_same_delta(&graph, &label, &massless[support], &at_zero)?;
        }
        let expected = massive_plan.counterterm(&graph, model, &vakint, &settings)?;
        let actual = rstar_plan.counterterm(&graph, model, &vakint, &settings)?;
        ensure!(
            !expected.expand().is_zero(),
            "{name}: zero root counterterm"
        );
        assert_same_delta(&graph, &format!("{name} root"), &actual, &expected)?;
        // Extraction mode: bare poles plus the original forest, whose children
        // are consumed only at zero reference mass.
        let bare = massive_plan.pole_part(&graph, model, &vakint, &settings)?;
        let recovered =
            rstar_plan.counterterm_from_pole_part(&graph, model, &vakint, &settings, &bare)?;
        assert_same_delta(&graph, &format!("{name} from poles"), &recovered, &expected)?;
        eprintln!("RECURSIVE_ROOT_EQUAL {name}");
    }
    eprintln!("RECURSIVE_PLAN mass-dependent children kept massive: {fallbacks}");
    Ok(())
}

/// A marked line inside a quadratically divergent child: that child depends
/// on the reference mass, keeps the massive route for the full-graph root and
/// is computed by R* for the massless consumers. Both roots stay exact.
#[test]
fn mass_dependent_children_keep_the_massive_route_only_when_needed() -> Result<()> {
    with_production_piece_limit(
        mass_dependent_children_keep_the_massive_route_only_when_needed_body,
    )
}

fn mass_dependent_children_keep_the_massive_route_only_when_needed_body() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let settings = settings();
    let mass = Atom::var(*super::REFERENCE_MASS_SQUARED).sqrt();
    let mut fallbacks = 0;
    for (name, dot) in [
        ("L2/6", include_str!("testdata/l2-d6.dot")),
        ("L2/7", include_str!("testdata/l2-d7.dot")),
        ("L3/166", include_str!("testdata/l3-d166.dot")),
    ] {
        let diagram = colour_factored(&load(dot)?)?;
        let graph = diagram.to_gamma_loop_graph(None, true)?;
        let model = diagram.model();
        let automatic = RStarPlan::with_automatic_edge(&graph, model, &settings)?;
        let Some(quadratic) = automatic
            .counterterms
            .iter()
            .filter(|call| call.taylor_order >= 2)
            .max_by_key(|call| call.argument.loops)
        else {
            continue;
        };
        let marked = graph
            .iter_edges_of(&quadratic.argument.support)
            .find_map(|(pair, edge, _)| pair.is_paired().then_some(edge))
            .unwrap();
        let massive_plan = RStarPlan::new(&graph, model, marked, &settings)?
            .with_uv_children(UvChildrenRoute::Massive);
        let rstar_plan = RStarPlan::new(&graph, model, marked, &settings)?.with_uv_children(RSTAR);
        let massive =
            massive_plan.evaluate_uv_children(&graph, model, &mass, &vakint, &settings)?;
        let rstar = rstar_plan.evaluate_uv_children(&graph, model, &mass, &vakint, &settings)?;
        let massless = rstar_plan.evaluate_uv_children_for(
            &graph,
            model,
            &mass,
            &vakint,
            &settings,
            ChildMass::Zero,
        )?;
        let dependent = &massive[&quadratic.argument.support];
        ensure!(
            dependent.contains_symbol(*super::REFERENCE_MASS_SQUARED),
            "{name}: the marked quadratic child has no reference-mass term: {dependent}"
        );
        fallbacks += 1;
        for call in &rstar_plan.counterterms {
            let support = &call.argument.support;
            let label = format!("{name} marked-inside child {}", support.string_label());
            assert_same_delta(&graph, &label, &rstar[support], &massive[support])?;
            let at_zero = massive[support]
                .replace(*super::REFERENCE_MASS_SQUARED)
                .with(Atom::Zero);
            assert_same_delta(&graph, &label, &massless[support], &at_zero)?;
        }
        let expected = massive_plan.counterterm(&graph, model, &vakint, &settings)?;
        let actual = rstar_plan.counterterm(&graph, model, &vakint, &settings)?;
        assert_same_delta(
            &graph,
            &format!("{name} marked-inside root"),
            &actual,
            &expected,
        )?;
        eprintln!(
            "RECURSIVE_MASS_DEPENDENT {name} marked={} child_loops={}",
            usize::from(marked),
            quadratic.argument.loops
        );
    }
    ensure!(
        fallbacks >= 2,
        "only {fallbacks} mass-dependent children exercised"
    );
    Ok(())
}

/// `GAMMALOOP_MASSIVE_ROUTES=p-only` (mark-child-route): a marked line inside
/// a quadratically divergent child (L2/6, L2/7, the forced marks of
/// `mass_dependent_children_keep_the_massive_route_only_when_needed`). The
/// child asked with the reference mass is given its massless R* value, and
/// the root counterterm (whose IR correction with that child as hard part
/// consumes it in its 0-loop term) and the pole part (the physical
/// preparation) equal the all-massive ones. The guard refuses a massive
/// route under p-only and names it.
#[test]
fn p_only_mark_children_go_through_rstar_and_keep_the_root() -> Result<()> {
    with_production_piece_limit(p_only_mark_children_go_through_rstar_and_keep_the_root_body)
}

fn p_only_mark_children_go_through_rstar_and_keep_the_root_body() -> Result<()> {
    test_initialise()?;
    assert_eq!(MassiveRoutes::parse("")?, MassiveRoutes::Allow);
    assert_eq!(MassiveRoutes::parse("allow")?, MassiveRoutes::Allow);
    assert_eq!(MassiveRoutes::parse("p-only")?, MassiveRoutes::POnly);
    assert_eq!(MassiveRoutes::parse("check")?, MassiveRoutes::Check);
    assert!(MassiveRoutes::parse("massive").is_err());
    let refused = MassiveRoutes::POnly
        .guard("massive_structure", "here", || "graph=g child_edges=1,2".into())
        .unwrap_err();
    ensure!(
        format!("{refused}").contains("rule=massive_structure at=here graph=g child_edges=1,2"),
        "{refused}"
    );
    MassiveRoutes::Check.guard("massive", "here", String::new)?;
    let vakint = Vakint::new()?;
    let settings = settings();
    let mass = Atom::var(*super::REFERENCE_MASS_SQUARED).sqrt();
    let mut exercised = 0;
    for (name, dot) in [
        ("L2/6", include_str!("testdata/l2-d6.dot")),
        ("L2/7", include_str!("testdata/l2-d7.dot")),
    ] {
        let diagram = colour_factored(&load(dot)?)?;
        let graph = diagram.to_gamma_loop_graph(None, true)?;
        let model = diagram.model();
        let automatic = RStarPlan::with_automatic_edge(&graph, model, &settings)?;
        let quadratic = automatic
            .counterterms
            .iter()
            .filter(|call| call.taylor_order >= 2)
            .max_by_key(|call| call.argument.loops)
            .ok_or_else(|| eyre!("{name}: no quadratic child"))?
            .clone();
        let marked = graph
            .iter_edges_of(&quadratic.argument.support)
            .find_map(|(pair, edge, _)| pair.is_paired().then_some(edge))
            .unwrap();
        let massive_plan = RStarPlan::new(&graph, model, marked, &settings)?
            .with_uv_children(UvChildrenRoute::Massive)
            .with_massive_routes(MassiveRoutes::Allow);
        let p_only = RStarPlan::new(&graph, model, marked, &settings)?
            .with_uv_children(RSTAR)
            .with_massive_routes(MassiveRoutes::POnly);
        // The plan has an IR correction whose hard part is the marked child.
        ensure!(
            p_only
                .ir
                .iter()
                .any(|correction| correction.hard == quadratic.argument.support),
            "{name}: no IR correction with the marked child as hard part"
        );
        let children = p_only.evaluate_uv_children(&graph, model, &mass, &vakint, &settings)?;
        let massless = p_only.evaluate_uv_children_for(
            &graph,
            model,
            &mass,
            &vakint,
            &settings,
            ChildMass::Zero,
        )?;
        let massive =
            massive_plan.evaluate_uv_children(&graph, model, &mass, &vakint, &settings)?;
        let support = &quadratic.argument.support;
        ensure!(
            massive[support].contains_symbol(*super::REFERENCE_MASS_SQUARED)
                && !children[support].contains_symbol(*super::REFERENCE_MASS_SQUARED),
            "{name}: p-only must give the marked child its massless value: {}",
            children[support]
        );
        assert_same_delta(&graph, name, &children[support], &massless[support])?;
        let expected = massive_plan.counterterm(&graph, model, &vakint, &settings)?;
        let actual = p_only.counterterm(&graph, model, &vakint, &settings)?;
        ensure!(!expected.expand().is_zero(), "{name}: zero root counterterm");
        assert_same_delta(&graph, &format!("{name} p-only root"), &actual, &expected)?;
        let expected = massive_plan.pole_part(&graph, model, &vakint, &settings)?;
        let actual = p_only.pole_part(&graph, model, &vakint, &settings)?;
        assert_same_delta(&graph, &format!("{name} p-only pole part"), &actual, &expected)?;
        exercised += 1;
        eprintln!("P_ONLY_MARK_CHILD {name} marked={}", usize::from(marked));
    }
    ensure!(exercised == 2);
    Ok(())
}

#[test]
fn uv_children_route_parses_the_environment_syntax() -> Result<()> {
    assert_eq!(UvChildrenRoute::parse("")?, UvChildrenRoute::Massive);
    assert_eq!(UvChildrenRoute::parse("massive")?, UvChildrenRoute::Massive);
    assert_eq!(UvChildrenRoute::parse("rstar")?, RSTAR);
    assert_eq!(
        UvChildrenRoute::parse("rstar:3")?,
        UvChildrenRoute::Rstar { min_loops: 3 }
    );
    assert!(UvChildrenRoute::parse("rstar:x").is_err());
    assert!(UvChildrenRoute::parse("recursive").is_err());
    assert_eq!(RSTAR.to_string(), "rstar:1");
    Ok(())
}

fn edges(graph: &Graph, selected: &[usize]) -> SuBitGraph {
    let mut support = graph.empty_subgraph::<SuBitGraph>();
    for edge in selected {
        support.add(graph[&EdgeIndex::from(*edge)].1);
    }
    support
}

/// The four-loop quark self-energy insertion of the five-loop diagram 41295
/// (edges 5-15 of its saved DOT), whose massive-R child took most of that
/// diagram's 26,250 s in production. Recursive R* needs at most three-loop
/// p-integrals. Its value must not depend on the marked line: the automatic
/// line is compared with a second, explicitly marked quark line.
/// Heavy: `cargo test ... -- --ignored four_loop_quark_self_energy`.
#[test]
#[ignore = "computes a four-loop UV child of a five-loop diagram twice (minutes)"]
fn four_loop_quark_self_energy_of_41295_is_independent_of_the_marked_line() -> Result<()> {
    // Its outer Taylor polynomial exceeds the production piece limit: the
    // streamed simplification of an open Dirac chain is a different spelling
    // than the whole map's; the test-only `report_check` compares it by value
    // (F39), through an expansion of this size. Use
    // whole maps here; the streamed path is checked end to end by the zb of
    // diagram 41295 (IMPLEMENTATION.md).
    with_piece_limit(usize::MAX, four_loop_quark_self_energy_of_41295_body)
}

fn four_loop_quark_self_energy_of_41295_body() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let settings = settings();
    let diagram = colour_factored(&load(include_str!("testdata/l5-d41295.dot"))?)?;
    let graph = diagram.to_gamma_loop_graph(None, true)?;
    let model = diagram.model();
    let plan = RStarPlan::with_automatic_edge(&graph, model, &settings)?;
    let insertion = edges(&graph, &[5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]);
    let call = plan
        .counterterms
        .iter()
        .find(|call| call.argument.support == insertion)
        .ok_or_else(|| eyre!("41295 has no four-loop quark self-energy child"))?;
    ensure!(call.argument.loops == 4 && call.taylor_order == 1);
    let cache = Arc::new(CountertermCache::default());
    let started = Instant::now();
    let automatic = RStarPlan::rstar_child_counterterm(
        &cache,
        &graph,
        &insertion,
        model,
        &vakint,
        &settings,
        RSTAR,
        UvChildClosure::Off,
    )?;
    let automatic_seconds = started.elapsed().as_secs_f64();
    ensure!(!automatic.expand().is_zero(), "zero four-loop child");
    let child = RStarPlan::for_support(&graph, model, &insertion, &settings)?;
    let alternative = [5_usize, 6, 8, 9, 11]
        .map(EdgeIndex::from)
        .into_iter()
        .find(|edge| *edge != child.marked_edge)
        .unwrap();
    let started = Instant::now();
    let explicit =
        RStarPlan::for_support_with_edge(&graph, model, &insertion, Some(alternative), &settings)?
            .with_uv_children(RSTAR)
            .with_counterterm_cache(Arc::clone(&cache))
            .counterterm(&graph, model, &vakint, &settings)?;
    eprintln!(
        "RECURSIVE_41295 automatic_mark={} seconds={automatic_seconds:.1} alternative_mark={} seconds={:.1} cache={:?}",
        usize::from(child.marked_edge),
        usize::from(alternative),
        started.elapsed().as_secs_f64(),
        cache.stats()
    );
    assert_same_delta(&graph, "41295 four-loop child", &explicit, &automatic)
}

/// The isotropic child closure (opt-in) on the same children: every child
/// still equals massive R exactly, and the closure is actually taken.
#[test]
fn isotropic_child_closure_matches_massive_r() -> Result<()> {
    with_production_piece_limit(isotropic_child_closure_matches_massive_r_body)
}

fn isotropic_child_closure_matches_massive_r_body() -> Result<()> {
    use std::sync::atomic::Ordering;
    test_initialise()?;
    let vakint = Vakint::new()?;
    let closure = UvChildClosure::Isotropic { min_loops: 1 };
    let before = super::plan::ISOTROPIC_CHILDREN.load(Ordering::Relaxed);
    let mut coverage = Coverage::default();
    for (name, dot, max_loops) in [
        ("L2/0", include_str!("testdata/l2-d0.dot"), usize::MAX),
        ("L3/166", include_str!("testdata/l3-d166.dot"), usize::MAX),
        ("L4/2774", include_str!("testdata/l4-d2774.dot"), 3),
    ] {
        compare_children_with(name, dot, &vakint, max_loops, false, closure, &mut coverage)?;
    }
    let closed = super::plan::ISOTROPIC_CHILDREN.load(Ordering::Relaxed) - before;
    eprintln!("ISOTROPIC_COVERAGE closed={closed} {coverage:?}");
    ensure!(
        closed > 0,
        "the isotropic closure was never taken: {coverage:?}"
    );
    ensure!(
        coverage.loops.is_superset(&BTreeSet::from([1, 2, 3])),
        "{coverage:?}"
    );
    Ok(())
}

#[test]
fn uv_child_closure_parses_the_environment_syntax() -> Result<()> {
    assert_eq!(UvChildClosure::parse("")?, UvChildClosure::Off);
    assert_eq!(UvChildClosure::parse("off")?, UvChildClosure::Off);
    assert_eq!(
        UvChildClosure::parse("isotropic")?,
        UvChildClosure::Isotropic { min_loops: 1 }
    );
    assert_eq!(
        UvChildClosure::parse(" isotropic:4 ")?,
        UvChildClosure::Isotropic { min_loops: 4 }
    );
    for invalid in ["on", "true", "isotropic:x", "rstar"] {
        ensure!(
            UvChildClosure::parse(invalid).is_err(),
            "accepted `{invalid}`"
        );
    }
    Ok(())
}

#[test]
fn uv_child_closure_parses_the_dirac_comma_list() -> Result<()> {
    use super::DiracClosure;
    let dirac = |min_loops, check| DiracClosure { min_loops, check };
    let cases = [
        (
            "dirac",
            UvChildClosure::Dirac {
                isotropic: None,
                dirac: dirac(1, false),
            },
        ),
        (
            "dirac:3",
            UvChildClosure::Dirac {
                isotropic: None,
                dirac: dirac(3, false),
            },
        ),
        (
            "dirac-check",
            UvChildClosure::Dirac {
                isotropic: None,
                dirac: dirac(1, true),
            },
        ),
        (
            " dirac-check:2 ",
            UvChildClosure::Dirac {
                isotropic: None,
                dirac: dirac(2, true),
            },
        ),
        (
            "isotropic,dirac",
            UvChildClosure::Dirac {
                isotropic: Some(1),
                dirac: dirac(1, false),
            },
        ),
        (
            "dirac-check:2, isotropic:4",
            UvChildClosure::Dirac {
                isotropic: Some(4),
                dirac: dirac(2, true),
            },
        ),
        ("isotropic:0", UvChildClosure::Isotropic { min_loops: 1 }),
    ];
    for (value, expected) in cases {
        let parsed = UvChildClosure::parse(value)?;
        assert_eq!(parsed, expected, "`{value}`");
        // Display is the cache-key spelling and parses back to the same mode.
        assert_eq!(
            UvChildClosure::parse(&parsed.to_string())?,
            parsed,
            "`{parsed}`"
        );
    }
    // The existing spellings, hence the existing cache keys, are unchanged.
    assert_eq!(UvChildClosure::Off.to_string(), "off");
    assert_eq!(
        UvChildClosure::Isotropic { min_loops: 4 }.to_string(),
        "isotropic:4"
    );
    assert_eq!(
        UvChildClosure::parse("isotropic:2,dirac")?.to_string(),
        "isotropic:2,dirac:1"
    );
    assert_eq!(
        UvChildClosure::parse("dirac-check")?.to_string(),
        "dirac-check:1"
    );
    for invalid in [
        "dirac,dirac-check",
        "dirac,dirac",
        "isotropic,isotropic:2",
        "dirac:x",
        "dirac,",
        ",",
        "dirac;isotropic",
        "trace",
        "isotropic,off",
    ] {
        ensure!(
            UvChildClosure::parse(invalid).is_err(),
            "accepted `{invalid}`"
        );
    }
    // The settings key: off unchanged, the Dirac mode spelled out.
    let key = |closure| RStarPlan::rstar_child_key("{}".into(), RSTAR, closure, None);
    assert_eq!(key(UvChildClosure::Off), "{}#uv-children=rstar:1");
    assert_eq!(
        key(UvChildClosure::parse("dirac")?),
        "{}#uv-children=rstar:1#child-closure=dirac:1"
    );
    assert_ne!(
        key(UvChildClosure::parse("dirac")?),
        key(UvChildClosure::parse("dirac-check")?)
    );
    Ok(())
}

/// The open slots of the numerator over `support`: bispinor, Minkowski and
/// other slots.
fn open_slot_shape(graph: &Graph, support: &SuBitGraph) -> Result<(usize, usize, usize)> {
    use crate::uv::uv_graph::UltravioletGraph;
    use spenso::structure::{partial::PartialStructureExt, slot::IsAbstractSlot};
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let numerator = graph
        .numerator(support, &graph.empty_subgraph())
        .to_d_dim(GS.dim)
        .get_single_atom()?;
    let tensor = SymbolicTensor::infer(cooking.try_cook(numerator.as_view())?)?;
    let bispinor: spenso::structure::representation::LibraryRep =
        idenso::representations::Bispinor {}.into();
    let minkowski: spenso::structure::representation::LibraryRep =
        spenso::structure::representation::Minkowski {}.into();
    let mut shape = (0, 0, 0);
    for slot in tensor.structure().logical_slots() {
        let rep = slot.rep().rep;
        if rep == bispinor {
            shape.0 += 1;
        } else if rep == minkowski {
            shape.1 += 1;
        } else {
            shape.2 += 1;
        }
    }
    Ok(shape)
}

/// The Dirac closure (opt-in) takes exactly the open-Dirac-line shapes with
/// a proven basis (degree-0 vertex `{gamma^mu}`, degree-1 self-energy
/// `{gamma^nu}`) and declines every other child: gluon and ghost children,
/// four-point children, either quark shape at the other Taylor degree, and
/// any child with open colour slots.
#[test]
fn dirac_boundary_takes_only_the_proven_shapes() -> Result<()> {
    use super::expression::{DiracKind, RStarIntegrand};
    test_initialise()?;
    let settings = settings();
    let (mut vertices, mut self_energies, mut declined, mut coloured) = (0, 0, 0, 0);
    for (name, dot) in [
        ("L2/7", include_str!("testdata/l2-d7.dot")),
        ("L3/166", include_str!("testdata/l3-d166.dot")),
        ("L3/185", include_str!("testdata/l3-d185.dot")),
        ("L3/241", include_str!("testdata/l3-d241.dot")),
        ("L4/2774", include_str!("testdata/l4-d2774.dot")),
        ("L4/4613", include_str!("testdata/l4-d4613.dot")),
    ] {
        for full_colour in [false, true] {
            let diagram = if full_colour {
                load(dot)?
            } else {
                colour_factored(&load(dot)?)?
            };
            let graph = diagram.to_gamma_loop_graph(None, true)?;
            let model = diagram.model();
            let plan = RStarPlan::with_automatic_edge(&graph, model, &settings)?;
            for call in &plan.counterterms {
                let support = &call.argument.support;
                let shape = open_slot_shape(&graph, support)?;
                let expected = match (shape, call.taylor_order) {
                    ((2, 1, 0), 0) => Some(DiracKind::Vertex),
                    ((2, 0, 0), 1) => Some(DiracKind::SelfEnergy),
                    _ => None,
                };
                let label = format!(
                    "{name}{} child {} shape={shape:?} degree={}",
                    if full_colour { " full colour" } else { "" },
                    support.string_label(),
                    call.taylor_order
                );
                let boundary = RStarIntegrand::dirac_boundary(&graph, support, call.taylor_order)?;
                ensure!(
                    boundary.as_ref().map(|boundary| boundary.kind) == expected,
                    "{label}: dirac_boundary {:?}, expected {expected:?}",
                    boundary.as_ref().map(|boundary| boundary.kind)
                );
                // The quark shapes at any other degree are declined.
                if expected.is_some() {
                    for degree in [-1, 0, 1, 2]
                        .into_iter()
                        .filter(|degree| *degree != call.taylor_order)
                    {
                        ensure!(
                            RStarIntegrand::dirac_boundary(&graph, support, degree)?.is_none(),
                            "{label}: taken at degree {degree}"
                        );
                    }
                }
                match expected {
                    Some(DiracKind::Vertex) => vertices += 1,
                    Some(DiracKind::SelfEnergy) => self_energies += 1,
                    None => declined += 1,
                }
                coloured += usize::from(full_colour && shape.0 == 2 && shape.2 > 0);
            }
        }
    }
    eprintln!(
        "DIRAC_BOUNDARY vertices={vertices} self_energies={self_energies} declined={declined} coloured_quark_children={coloured}"
    );
    ensure!(vertices > 0 && self_energies > 0 && declined > 0 && coloured > 0);
    Ok(())
}

/// The Dirac closure on the two- to four-loop children: every child computed
/// with the closure equals massive R exactly. (lane quotient3: the check mode
/// against the open tensor is no longer taken here: the open child's nested IR
/// corrections would need a GammaLoop-side contraction of a Dirac-closed
/// quotient's `V_nu gamma^nu`, which the soft side refuses since the tensor
/// path's removal; massive R is the exact reference.)
#[test]
fn dirac_child_closure_matches_massive_r() -> Result<()> {
    with_production_piece_limit(dirac_child_closure_matches_massive_r_body)
}

fn dirac_child_closure_matches_massive_r_body() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let closure = UvChildClosure::parse("isotropic,dirac")?;
    // This thread's counts (super::plan::DIRAC_LOCAL): robust under
    // cargo test's parallel threads.
    let before = super::plan::DIRAC_LOCAL.with(std::cell::Cell::get);
    let mut coverage = Coverage::default();
    for (name, dot, max_loops) in [
        ("L2/7", include_str!("testdata/l2-d7.dot"), usize::MAX),
        ("L3/166", include_str!("testdata/l3-d166.dot"), usize::MAX),
        ("L3/185", include_str!("testdata/l3-d185.dot"), usize::MAX),
        ("L3/241", include_str!("testdata/l3-d241.dot"), usize::MAX),
        ("L4/2774", include_str!("testdata/l4-d2774.dot"), 3),
        ("L4/4613", include_str!("testdata/l4-d4613.dot"), 3),
    ] {
        compare_children_with(name, dot, &vakint, max_loops, false, closure, &mut coverage)?;
    }
    let after = super::plan::DIRAC_LOCAL.with(std::cell::Cell::get);
    let [closed, checked, identical, equal] = [0, 1, 2, 3].map(|k| after[k] - before[k]);
    eprintln!(
        "DIRAC_COVERAGE closed={closed} checked={checked} identical={identical} equal={equal} {coverage:?}"
    );
    ensure!(closed > 0 && checked == 0, "{coverage:?}");
    let _ = (identical, equal);
    ensure!(
        coverage.loops.is_superset(&BTreeSet::from([1, 2, 3])),
        "{coverage:?}"
    );
    Ok(())
}

/// The IR Dirac closure (`GAMMALOOP_IR_DIRAC_CLOSURE=check`) on the UV children
/// of L3/166, whose IR corrections have a hard part with one open quark line
/// (omega 0, one Lorentz slot: the vertex shape). In check mode every closed
/// hard part's reassembled moments must equal the open ones (an error
/// otherwise), and each child, computed with the closed hard parts, must still
/// equal massive R (`compare_children_with`). Requires at least one closed
/// IR hard part, all checked and equal.
#[test]
fn ir_dirac_closure_matches_the_open_hard_part_and_massive_r() -> Result<()> {
    with_production_piece_limit(|| {
        super::ir_dirac::with_ir_dirac_mode(super::ir_dirac::IrDiracMode::Check, || {
            test_initialise()?;
            let vakint = Vakint::new()?;
            let _ = super::ir_dirac::take_counts();
            let mut coverage = Coverage::default();
            compare_children_with(
                "L3/166",
                include_str!("testdata/l3-d166.dot"),
                &vakint,
                usize::MAX,
                false,
                UvChildClosure::parse("dirac")?,
                &mut coverage,
            )?;
            let counts = super::ir_dirac::take_counts();
            eprintln!("IR_DIRAC_COVERAGE {counts:?} {coverage:?}");
            let get = |key: &str| counts.get(key).copied().unwrap_or(0);
            let closed =
                get("today:vertex:closed") + get("child:vertex:closed") + get("child:slash:closed");
            ensure!(closed > 0, "no IR hard part was Dirac-closed: {counts:?}");
            ensure!(
                get("check") == closed && get("check_equal") == closed,
                "every closed IR hard part must be checked and equal: {counts:?}"
            );
            Ok(())
        })
    })
}

/// The check over production diagram sets, every Dirac-shaped UV child of
/// each diagram's plan (and their nested children) with a cache shared
/// across diagrams. Heavy, so ignored; configured by environment:
/// `GAMMALOOP_DIRAC_CHECK_DIRS` (colon-separated directories of
/// `diagram-*.dot`), `GAMMALOOP_DIRAC_CHECK_MAX_LOOPS` (default 3),
/// `GAMMALOOP_DIRAC_CHECK_THREADS` (default 4), `GAMMALOOP_DIRAC_CHECK_LIMIT`
/// (diagrams per directory, default all). One `DIRAC_CLOSURE_CHECK` line per
/// distinct child, `DIRAC_CHILD` per request, `DIRAC_DECLINED` per declined
/// child with an open Dirac line. Resumable: with
/// `GAMMALOOP_DIRAC_CHECK_PROGRESS` (a file), every diagram that completed
/// without error is appended to it and skipped on a later run.
#[test]
#[ignore = "checks every Dirac-shaped child of a diagram set (long)"]
fn dirac_child_closure_check_over_diagram_sets() -> Result<()> {
    use super::expression::RStarIntegrand;
    use std::sync::{
        Mutex,
        atomic::{AtomicUsize, Ordering},
    };
    test_initialise()?;
    let variable = |name: &str| std::env::var(name).ok().filter(|value| !value.is_empty());
    let directories = variable("GAMMALOOP_DIRAC_CHECK_DIRS")
        .ok_or_else(|| eyre!("set GAMMALOOP_DIRAC_CHECK_DIRS"))?;
    let max_loops: usize =
        variable("GAMMALOOP_DIRAC_CHECK_MAX_LOOPS").map_or(Ok(3), |v| v.parse())?;
    let threads: usize = variable("GAMMALOOP_DIRAC_CHECK_THREADS").map_or(Ok(4), |v| v.parse())?;
    let limit: usize =
        variable("GAMMALOOP_DIRAC_CHECK_LIMIT").map_or(Ok(usize::MAX), |v| v.parse())?;
    let mut files = Vec::new();
    for directory in directories.split(':') {
        let mut entries = std::fs::read_dir(directory)?
            .map(|entry| entry.map(|entry| entry.path()))
            .collect::<std::io::Result<Vec<_>>>()?
            .into_iter()
            .filter(|path| {
                path.file_name()
                    .and_then(|name| name.to_str())
                    .is_some_and(|name| name.starts_with("diagram-") && name.ends_with(".dot"))
            })
            .collect::<Vec<_>>();
        entries.sort();
        entries.truncate(limit);
        files.extend(entries);
    }
    let progress = variable("GAMMALOOP_DIRAC_CHECK_PROGRESS");
    let done: BTreeSet<String> = progress
        .as_ref()
        .and_then(|path| std::fs::read_to_string(path).ok())
        .map(|text| text.lines().map(str::to_owned).collect())
        .unwrap_or_default();
    let total = files.len();
    files.retain(|path| !done.contains(&path.display().to_string()));
    eprintln!(
        "DIRAC_CHECK_RESUME diagrams={total} done={} remaining={}",
        total - files.len(),
        files.len()
    );
    let progress = progress.map(|path| {
        Mutex::new(
            std::fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(path),
        )
    });
    let closure = UvChildClosure::parse("dirac-check")?;
    let settings = settings();
    let cache = Arc::new(CountertermCache::default());
    let next = AtomicUsize::new(0);
    let requests = AtomicUsize::new(0);
    let declined = AtomicUsize::new(0);
    let failures = Mutex::new(Vec::new());
    let started = Instant::now();
    std::thread::scope(|scope| {
        for _ in 0..threads.max(1) {
            scope.spawn(|| {
                with_production_piece_limit(|| {
                    let vakint = match Vakint::new() {
                        Ok(vakint) => vakint,
                        Err(error) => {
                            failures.lock().unwrap().push(format!("vakint: {error:#}"));
                            return;
                        }
                    };
                    loop {
                        let index = next.fetch_add(1, Ordering::Relaxed);
                        let Some(path) = files.get(index) else { break };
                        let name = path.display().to_string();
                        let outcome = (|| -> Result<()> {
                            let dot = std::fs::read_to_string(path)?;
                            let diagram = colour_factored(&load(&dot)?)?;
                            let graph = diagram.to_gamma_loop_graph(None, true)?;
                            let model = diagram.model();
                            let plan = RStarPlan::with_automatic_edge(&graph, model, &settings)?;
                            for call in &plan.counterterms {
                                let support = &call.argument.support;
                                if call.argument.loops > max_loops {
                                    continue;
                                }
                                let boundary =
                                    RStarIntegrand::dirac_boundary(&graph, support, call.taylor_order)?;
                                let Some(boundary) = boundary else {
                                    let shape = open_slot_shape(&graph, support)?;
                                    if shape.0 > 0 {
                                        declined.fetch_add(1, Ordering::Relaxed);
                                        eprintln!(
                                            "DIRAC_DECLINED diagram={name} support={} loops={} degree={} shape={shape:?}",
                                            support.string_label(),
                                            call.argument.loops,
                                            call.taylor_order
                                        );
                                    }
                                    continue;
                                };
                                let child_started = Instant::now();
                                let delta = RStarPlan::rstar_child_counterterm(
                                    &cache, &graph, support, model, &vakint, &settings, RSTAR, closure,
                                )
                                .wrap_err_with(|| format!("{name}: child {}", support.string_label()))?;
                                requests.fetch_add(1, Ordering::Relaxed);
                                eprintln!(
                                    "DIRAC_CHILD diagram={name} support={} loops={} degree={} kind={:?} zero={} seconds={:.3}",
                                    support.string_label(),
                                    call.argument.loops,
                                    call.taylor_order,
                                    boundary.kind,
                                    delta.is_zero(),
                                    child_started.elapsed().as_secs_f64()
                                );
                            }
                            Ok(())
                        })();
                        if let Err(error) = outcome {
                            eprintln!("DIRAC_FAILURE diagram={name}: {error:#}");
                            failures.lock().unwrap().push(format!("{name}: {error:#}"));
                        } else if let Some(Ok(file)) = progress.as_ref().map(|file| file.lock()) {
                            use std::io::Write;
                            if let Ok(file) = file.as_ref() {
                                let mut file: &std::fs::File = file;
                                let _ = writeln!(file, "{name}");
                            }
                        }
                    }
                })
            });
        }
    });
    let [checked, identical, equal] = super::plan::DIRAC_CHECKS
        .each_ref()
        .map(|count| count.load(Ordering::Relaxed));
    let failures = failures.into_inner().unwrap();
    eprintln!(
        "DIRAC_CHECK_SUMMARY diagrams={} requests={} distinct_checked={checked} identical={identical} equal={equal} declined_dirac_line={} failures={} seconds={:.1} cache={:?}",
        files.len(),
        requests.load(Ordering::Relaxed),
        declined.load(Ordering::Relaxed),
        failures.len(),
        started.elapsed().as_secs_f64(),
        cache.stats()
    );
    ensure!(
        failures.is_empty(),
        "{} failures, first: {}",
        failures.len(),
        failures[0]
    );
    ensure!(
        equal == checked,
        "{} of {checked} children differ",
        checked - equal
    );
    Ok(())
}
