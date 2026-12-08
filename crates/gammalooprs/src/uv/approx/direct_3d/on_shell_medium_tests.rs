//! Direct-3D on-shell (OS) counterterm checks in thermal and zero-temperature media.

use std::collections::BTreeSet;

use color_eyre::Result;
use idenso::shorthands::UndoShorthands;
use linnet::half_edge::involution::EdgeIndex;
use linnet::half_edge::subgraph::{InternalSubGraph, SubSetOps};
use rayon::ThreadPoolBuilder;
use spenso::algebra::complex::Complex;
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::{function, symbol};
use three_dimensional_reps::thermal::OCCUPATION_FORM;
use three_dimensional_reps::{MediumMode, RepresentationMode, ThermalDistributionCall};
use vakint::VakintSettings;

use crate::cff::CutCFFIndex;
use crate::cff::expression::OrientationID;
use crate::graph::cuts::CutSet;
use crate::graph::{Graph, LMBext};
use crate::initialisation::test_initialise;
use crate::integrands::process::fermi_surface::FermiSurfaceSector;
use crate::integrands::process::param_builder::ParamBuilderGraph;
use crate::integrands::process::{MomentumSpaceEvaluationInput, ProcessIntegrand};
use crate::model::{InputParamCard, Model, ModelGammaLoopExt};
use crate::momentum::ThreeMomentum;
use crate::numerator::aind::Aind;
use crate::numerator::symbolica_ext::NumeratorAtomExt;
use crate::processes::Amplitude;
use crate::settings::global::{GenerationSettings, OrientationPattern};
use crate::settings::runtime::HFunction;
use crate::settings::{GlobalSettings, RuntimeSettings};
use crate::utils::{F, GS, W_, load_generic_model, test_utils, vakint};
use crate::uv::approx::final_integrand::FinalIntegrandBuilder;
use crate::uv::approx::integrated::{Integrated, IntegratedCts};
use crate::uv::approx::local_3d::Localizer;
use crate::uv::approx::local_4d::on_shell_forest_tests::{
    disjoint_quark_fixture, nested_gluon_fixture, nested_quark_fixture, three_loop_quark_fixture,
};
use crate::uv::approx::local_4d::on_shell_tests::fixture;
use crate::uv::approx::local_4d::{Full4dCts, Local4dCts, uv_limit};
use crate::uv::approx::{ForestNodeLike, OrientationProjection, Rooted, UVCtx};
use crate::uv::hedge_poset::OwnedForestNode;
use crate::uv::overlap_numerators::NumeratorJetCache;
use crate::uv::settings::RenormalizationPrescriptionSettings;
use crate::uv::spinney::Spinney;
use crate::uv::uv_graph::UVE;
use crate::uv::{ApproximationType, Integrands, UVgenerationSettings};

use super::{Direct3dApproximation, Direct3dCts, DirectResidueBranches};

type EvalValue = Complex<F<f64>>;

fn sm_thermal_model(top_mass: f64, baryon_mu: f64) -> Result<Model> {
    let mut model = load_generic_model("sm");
    let mut card = InputParamCard::from_file(
        test_utils::workspace_root().join("assets/models/json/sm/restrict_thermal.json"),
    )?;
    model.simplify(&mut card)?;
    card.insert("MT".into(), Complex::new_re(F(top_mass)));
    card.insert("WT".into(), Complex::new_re(F(0.0)));
    card.insert("muB".into(), Complex::new_re(F(baryon_mu)));
    model.apply_param_card(&card)?;
    Ok(model)
}

fn collect_thermal_edges_in_atom(atom: &Atom, edges: &mut BTreeSet<EdgeIndex>) -> Result<()> {
    let mut error = None;
    atom.visitor(&mut |view| {
        if error.is_some() {
            return false;
        }
        if let AtomView::Fun(function) = view
            && function.get_symbol() == GS.thermal_distribution
        {
            match ThermalDistributionCall::try_from(view) {
                Ok(call) => {
                    edges.insert(call.edge);
                }
                Err(parse_error) => {
                    error = Some(parse_error);
                }
            }
            return false;
        }
        true
    });
    match error {
        Some(err) => Err(err.into()),
        None => Ok(()),
    }
}

fn collect_thermal_edges_in_integrands(
    integrands: &Integrands,
) -> Result<(BTreeSet<EdgeIndex>, BTreeSet<EdgeIndex>)> {
    let mut scalar_edges = BTreeSet::new();
    let mut numerator_edges = BTreeSet::new();
    for (_, atom) in integrands.iter() {
        collect_thermal_edges_in_atom(atom, &mut scalar_edges)?;
    }
    for entry in integrands.scalar_definitions() {
        collect_thermal_edges_in_atom(&entry.rhs, &mut scalar_edges)?;
    }
    for entry in integrands.numerators() {
        collect_thermal_edges_in_atom(entry.rhs.expression(), &mut numerator_edges)?;
    }
    Ok((scalar_edges, numerator_edges))
}

fn collect_thermal_edges_in_branches(
    branches: &DirectResidueBranches,
) -> Result<(BTreeSet<EdgeIndex>, BTreeSet<EdgeIndex>)> {
    let mut scalar_edges = BTreeSet::new();
    let mut numerator_edges = BTreeSet::new();
    for (_, integrands) in branches.iter_keys() {
        let (scalars, numerators) = collect_thermal_edges_in_integrands(integrands)?;
        scalar_edges.extend(scalars);
        numerator_edges.extend(numerators);
    }
    Ok((scalar_edges, numerator_edges))
}

fn select_orientations(
    integrands: Integrands,
    explicit: bool,
    orientation_count: usize,
) -> Integrands {
    integrands.map(|value| {
        if explicit {
            value.clone()
        } else {
            (0..orientation_count)
                .map(|selected| OrientationID(selected).select(value))
                .sum()
        }
    })
}

fn lower_for_canonical_check(graph: &Graph, atom: &Atom) -> Atom {
    let ose_reps = graph.get_ose_replacements(&graph.model);
    let spatial_reps = graph.uv_spatial_wrapped_replacement(
        &graph.full_filter(),
        &graph.loop_momentum_basis,
        &[W_.x___],
    );
    let tree_reps =
        graph.uv_wrapped_replacement(&graph.tree_edges, &graph.loop_momentum_basis, &[W_.x___]);
    let ext_reps = graph.normal_emr_replacement(
        &graph.full_filter(),
        &graph.loop_momentum_basis,
        &[W_.x___],
        |pair| !pair.is_paired(),
    );
    let lowered = atom
        .replace(function!(GS.tree_denom_wrapper, W_.x_))
        .with(W_.x_)
        .replace(GS.den(W_.a_, W_.mom_, W_.mass_, W_.prop_))
        .with_map(|matched| {
            let momentum = matched.get(W_.mom_).unwrap().to_atom();
            let mass_squared = matched.get(W_.mass_).unwrap().to_atom();
            GS.indexed_momentum(&momentum, &[GS.cind(0)]).pow(2)
                - GS.indexed_momentum(&momentum, &[GS.cind(1)]).pow(2)
                - GS.indexed_momentum(&momentum, &[GS.cind(2)]).pow(2)
                - GS.indexed_momentum(&momentum, &[GS.cind(3)]).pow(2)
                - mass_squared
        })
        .replace_multiple(&ose_reps)
        .replace_multiple(&spatial_reps)
        .replace_multiple(&tree_reps)
        .replace_multiple(&ext_reps)
        .replace(function!(GS.on_shell_energy, W_.a_, W_.prop_))
        .with_map(|matched| matched.get(W_.prop_).unwrap().to_atom().sqrt());
    GS.lower_esurfaces(&lowered)
}

fn canonicalize_lowered(graph: &Graph, atom: &Atom) -> Result<Atom> {
    let lowered = lower_for_canonical_check(graph, atom);
    let certificate = NumeratorJetCache::default().canonicalize(&lowered.undo_dots::<Aind>()?)?;
    if certificate.is_zero {
        return Ok(Atom::Zero);
    }
    let body = match certificate.key.as_view() {
        AtomView::Fun(tensor)
            if tensor.get_symbol() == symbol!("gammalooprs::uv::overlap_numerator_tensor")
                && tensor.get_nargs() == 2 =>
        {
            match (tensor.get(0), tensor.get(1)) {
                (AtomView::Fun(slots), AtomView::Fun(entry))
                    if slots.get_symbol() == symbol!("gammalooprs::uv::overlap_slots")
                        && slots.get_nargs() == 0
                        && entry.get_symbol() == symbol!("gammalooprs::uv::overlap_entry")
                        && entry.get_nargs() == 2 =>
                {
                    entry.get(1).to_owned()
                }
                _ => certificate.key,
            }
        }
        _ => certificate.key,
    };
    Ok(certificate.scalar_prefactor * body)
}

fn assert_tensor_zero(graph: &Graph, difference: &Atom, context: &str) -> Result<()> {
    let canonical = canonicalize_lowered(graph, difference)?;
    assert!(
        canonical.is_zero(),
        "{context}: non-zero residual {canonical}"
    );
    Ok(())
}

#[derive(Clone, Copy)]
struct KinematicPoint<'a> {
    mass: i64,
    m_uv: i64,
    ext: [i64; 4],
    loops: &'a [[i64; 3]],
}

fn evaluate_canonical_at_point(graph: &Graph, canonical: &Atom, point: KinematicPoint<'_>) -> Atom {
    let mut replacements = vec![
        (Atom::var(GS.m_uv_vacuum), Atom::num(point.m_uv)),
        (Atom::var(GS.pi), Atom::num(1)),
    ];
    for (_, edge, _) in graph.iter_edges_of(&graph.full_filter()) {
        let edge_mass = graph[edge].mass_atom(&graph.model);
        if !edge_mass.is_zero() {
            replacements.push((edge_mass, Atom::num(point.mass)));
        }
    }
    for &ext_edge in &graph.loop_momentum_basis.ext_edges {
        for (component, &value) in point.ext.iter().enumerate() {
            replacements.push((GS.emr_mom(ext_edge, GS.cind(component)), Atom::num(value)));
        }
    }
    for (&loop_edge, coords) in graph.loop_momentum_basis.loop_edges.iter().zip(point.loops) {
        for (index, &coord) in coords.iter().enumerate() {
            replacements.push((GS.emr_mom(loop_edge, GS.cind(index + 1)), Atom::num(coord)));
        }
    }
    let mut value = canonical.clone();
    for (from, to) in replacements {
        value = value.replace(from.to_pattern()).with(to.to_pattern());
    }
    value.expand()
}

fn assert_canonical_equal_at_points(
    graph: &Graph,
    lhs: &Atom,
    rhs: &Atom,
    points: &[KinematicPoint<'_>],
    context: &str,
) -> Result<()> {
    if lhs == rhs {
        return Ok(());
    }
    for (index, &point) in points.iter().enumerate() {
        let lhs_val = evaluate_canonical_at_point(graph, lhs, point);
        let rhs_val = evaluate_canonical_at_point(graph, rhs, point);
        assert!(
            !rhs_val.is_zero(),
            "{context}: reference value vanished at test point {index}"
        );
        let residual = (lhs_val - rhs_val).expand();
        assert!(
            residual.is_zero(),
            "{context} at test point {index}: non-zero residual {residual}"
        );
    }
    Ok(())
}

fn uncut_atom(integrands: &Integrands) -> &Atom {
    integrands
        .iter()
        .find_map(|(cut, atom)| (*cut == CutCFFIndex::new_all_none()).then_some(atom))
        .expect("uncut direct OS expression must be present")
}

fn integrate_one_loop_os(
    graph: &Graph,
    component: &OwnedForestNode,
    root: &OwnedForestNode,
    settings: &UVgenerationSettings,
) -> Result<IntegratedCts> {
    let ctx = UVCtx::new(graph, &graph.model, settings);
    let local = uv_limit(
        &Full4dCts::from_factorized_local(&Local4dCts::root()),
        &ctx,
        component,
        root,
        component,
        root,
    )?;
    let vakint_settings = VakintSettings {
        number_of_terms_in_epsilon_expansion: 4,
        ..settings.vakint.true_settings()
    };
    let integrated = Integrated::new(vakint()?, &vakint_settings)
        .run(&local, &ctx, component, root, component, root)?;
    assert!(
        !integrated
            .physical_finite_counterterm()?
            .expression()
            .is_zero(),
        "integrated OS component must provide a nonzero finite counterterm"
    );
    Ok(integrated)
}

fn build_amplitude(
    name: &str,
    dot_source: &str,
    model: &Model,
    global: &GlobalSettings,
    runtime: &RuntimeSettings,
) -> Result<ProcessIntegrand> {
    let graphs = Graph::from_dot(dot_source, model)?;
    let mut amplitude = Amplitude::from_graph_list(name, graphs)?;
    let pool = ThreadPoolBuilder::new()
        .num_threads(1)
        .stack_size(256 * 1024 * 1024)
        .build()?;
    amplitude.preprocess(model, &global.generation, &runtime.into(), &pool)?;
    amplitude.build_integrand(model, name, global, runtime.into(), &pool)?;
    Ok(amplitude
        .integrand
        .take()
        .expect("built amplitude integrand must be present"))
}

fn os_uv_settings() -> UVgenerationSettings {
    UVgenerationSettings {
        generate_integrated: false,
        add_marker: false,
        renormalization_prescription: RenormalizationPrescriptionSettings {
            massive_power_divergent: ApproximationType::OS,
            ..Default::default()
        },
        ..Default::default()
    }
}

fn reconstruct_fermi_sectors(graph: &Graph, expression: &Atom) -> Result<(usize, Atom)> {
    let (bulk, sectors) = FermiSurfaceSector::extract(graph, expression)?;
    assert!(
        !FermiSurfaceSector::is_present(&bulk)?,
        "extracted bulk expression must not retain zero-temperature derivatives"
    );
    let sector_count = sectors.len();
    let reconstructed = sectors.into_iter().fold(bulk, |sum, sector| {
        sum + sector
            .product
            .factors()
            .iter()
            .zip(&sector.orientations)
            .fold(sector.coefficient, |coefficient, (factor, orientation)| {
                coefficient
                    * ThermalDistributionCall::atom(
                        factor.edge_id.0 as i64,
                        factor.derivative_order as i64,
                        0,
                        factor.sign,
                        *orientation,
                    )
            })
    });
    Ok((sector_count, reconstructed))
}

#[test]
fn complete_domain_direct_os_is_vacuum_and_temperature_independent() -> Result<()> {
    test_initialise()?;
    let (base_graph, current, root) = fixture(false)?;
    let uv_settings = os_uv_settings();
    let pattern = OrientationPattern::default();
    let cutset = CutSet::empty(base_graph.n_hedges());

    let compute_resolved = |medium: MediumMode,
                            vacuum_subtraction: bool,
                            explicit: bool|
     -> Result<(Atom, BTreeSet<EdgeIndex>)> {
        let mut graph = base_graph.clone();
        let mut gen_settings = GenerationSettings::default();
        gen_settings.medium.mode = medium;
        gen_settings.medium.vacuum_subtraction = vacuum_subtraction;
        gen_settings.explicit_orientation_sum_only = explicit;
        gen_settings.uv = uv_settings.clone();
        let options =
            graph.production_3d_expression_options(&gen_settings, RepresentationMode::Cff)?;
        let production = graph.generate_3d_expression_for_integrand(&[], &None, &options, None)?;
        let orientation =
            OrientationProjection::exact_expression(&production, &options, &pattern, explicit)
                .with_vacuum_subtraction(vacuum_subtraction);
        let localizer = Localizer::new(&cutset, orientation);
        let source = Direct3dCts::root(&graph, localizer)?;
        let direct = Direct3dApproximation::new(localizer, &mut graph, &uv_settings)
            .run_local(&source, &current, &root, &current, &root)?;
        let (scalar_edges, numerator_edges) =
            collect_thermal_edges_in_branches(&direct.branches()?)?;
        assert!(
            numerator_edges.is_empty(),
            "complete-domain OS numerators must not carry thermal distributions: {numerator_edges:?}"
        );
        let completed = FinalIntegrandBuilder::new(localizer, &uv_settings).build_direct(
            &mut graph,
            &current,
            &direct,
            &IntegratedCts::root(),
        )?;
        let selected = select_orientations(
            completed.into_integrands(),
            explicit,
            production.expression.orientations.len(),
        );
        let resolved = selected.resolved()?;
        Ok((uncut_atom(&resolved).clone(), scalar_edges))
    };

    for explicit in [false, true] {
        let (vacuum_atom, vacuum_edges) = compute_resolved(MediumMode::Vacuum, false, explicit)?;
        assert!(vacuum_edges.is_empty());
        assert!(!vacuum_atom.is_zero());
        for medium in [
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            let (raw_atom, raw_edges) = compute_resolved(medium, false, explicit)?;
            assert!(
                raw_edges.is_empty(),
                "complete-domain OS counterterm in {medium:?} (explicit={explicit}) retained thermal edges {raw_edges:?}"
            );
            let diff = raw_atom.unwrap_function(GS.thermal_weight_wrapper) - &vacuum_atom;
            assert_tensor_zero(
                &base_graph,
                &diff,
                &format!(
                    "complete-domain OS counterterm in {medium:?} (explicit={explicit}) disagreed with vacuum"
                ),
            )?;

            let (vac_sub_atom, vac_sub_edges) = compute_resolved(medium, true, explicit)?;
            assert!(vac_sub_edges.is_empty());
            assert!(
                vac_sub_atom.is_zero(),
                "vacuum-subtracted complete-domain OS counterterm in {medium:?} (explicit={explicit}) must vanish: {vac_sub_atom}"
            );
        }
    }

    // End-to-end production Amplitude check: the local OS counterterm for the
    // full one-loop top self-energy must be temperature-independent and equal to
    // the vacuum local counterterm.
    let model = sm_thermal_model(173.0, 3.0)?;
    let dot_source =
        include_str!("../../../../../../tests/resources/graphs/local_os_top_self_energy.dot");
    let mut global: GlobalSettings = toml::from_str(
        r#"
[generation]
explicit_orientation_sum_only = false
[generation.uv]
generate_integrated = false
add_marker = false
inner_products = true
orchestrator = "hedge_poset"
[generation.uv.renormalization_prescription]
massive_power_divergent = "OS"
[generation.threshold_subtraction]
enable_thresholds = false
[generation.tropical_subgraph_table]
disable_tropical_generation = true
[generation.evaluator]
compile = false
summed = false
summed_function_map = false
iterative_orientation_optimization = false
"#,
    )?;
    let runtime: RuntimeSettings = toml::from_str(
        r#"
[general]
evaluator_method = "SingleParametric"
[kinematics]
e_cm = 173.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[173.0, 0.0, 0.0, 0.0], "dependent"]
helicities = [1, 1]
[sampling]
graphs = "summed"
orientations = "summed"
sampling_multichanneling = false
"#,
    )?;

    let input = MomentumSpaceEvaluationInput {
        loop_momenta: vec![ThreeMomentum::new(F(19.0), F(-29.0), F(37.0))],
        integrator_weight: F(1.0),
        graph_id: Some(0),
        group_id: None,
        orientation: None,
        channel_id: None,
    };

    let mut eval_ct = |medium: MediumMode, betas: &[f64]| -> Result<Vec<EvalValue>> {
        global.generation.medium.mode = medium;
        global.generation.medium.vacuum_subtraction = false;
        global.generation.uv.subtract_uv = false;
        let mut bare = build_amplitude("os_top_bare", dot_source, &model, &global, &runtime)?;
        global.generation.uv.subtract_uv = true;
        let mut renormalized =
            build_amplitude("os_top_renorm", dot_source, &model, &global, &runtime)?;
        let mut results = Vec::with_capacity(betas.len());
        for &beta in betas {
            bare.get_mut_settings().general.inverse_temperature = beta;
            renormalized.get_mut_settings().general.inverse_temperature = beta;
            bare.warm_up(&model)?;
            renormalized.warm_up(&model)?;
            let bare_value = bare
                .evaluate_momentum_configuration(&model, &input, false)?
                .integrand_result;
            let renorm_value = renormalized
                .evaluate_momentum_configuration(&model, &input, false)?
                .integrand_result;
            results.push(renorm_value - bare_value);
        }
        Ok(results)
    };

    let vacuum_ct = eval_ct(MediumMode::Vacuum, &[1.0])?[0];
    let thermal_cts = eval_ct(MediumMode::ThermodynamicEquilibrium, &[1.0, 0.01])?;
    let scale = (vacuum_ct.re.0.powi(2) + vacuum_ct.im.0.powi(2)).sqrt();
    assert!(
        scale > 1.0e-12,
        "local OS top self-energy counterterm must be nonzero: {vacuum_ct:?}"
    );
    let tolerance = 1.0e-12 * scale;
    for (beta, thermal_ct) in [1.0, 0.01].into_iter().zip(thermal_cts) {
        assert!(
            (thermal_ct.re.0 - vacuum_ct.re.0).abs() <= tolerance
                && (thermal_ct.im.0 - vacuum_ct.im.0).abs() <= tolerance,
            "beta={beta}: thermal direct OS counterterm {thermal_ct:?} diverged from vacuum {vacuum_ct:?}"
        );
    }
    Ok(())
}

#[test]
fn proper_direct_os_component_keeps_medium_only_on_outer_cograph() -> Result<()> {
    test_initialise()?;
    let (base_graph, _parent, child, root) = nested_gluon_fixture()?;
    let uv_settings = os_uv_settings();
    let pattern = OrientationPattern::default();
    let cutset = CutSet::empty(base_graph.n_hedges());
    let inner_edges: BTreeSet<EdgeIndex> = base_graph
        .paired_edges(child.subgraph())
        .into_iter()
        .collect();
    let outer_edges: BTreeSet<EdgeIndex> = base_graph
        .paired_edges(&base_graph.full_filter().subtract(child.subgraph()))
        .into_iter()
        .collect();
    let n_edges = base_graph.underlying.n_edges();

    let compute_child = |medium: MediumMode,
                         vacuum_subtraction: bool,
                         explicit: bool|
     -> Result<(Integrands, BTreeSet<EdgeIndex>)> {
        let mut graph = base_graph.clone();
        let mut gen_settings = GenerationSettings::default();
        gen_settings.medium.mode = medium;
        gen_settings.medium.vacuum_subtraction = vacuum_subtraction;
        gen_settings.explicit_orientation_sum_only = explicit;
        gen_settings.uv = uv_settings.clone();
        let options =
            graph.production_3d_expression_options(&gen_settings, RepresentationMode::Cff)?;
        let production = graph.generate_3d_expression_for_integrand(&[], &None, &options, None)?;
        let orientation =
            OrientationProjection::exact_expression(&production, &options, &pattern, explicit)
                .with_vacuum_subtraction(vacuum_subtraction);
        let localizer = Localizer::new(&cutset, orientation);
        let source = Direct3dCts::root(&graph, localizer)?;
        let child_direct = Direct3dApproximation::new(localizer, &mut graph, &uv_settings)
            .run_local(&source, &child, &root, &child, &root)?;
        let (scalar_edges, numerator_edges) =
            collect_thermal_edges_in_branches(&child_direct.branches()?)?;
        assert!(
            numerator_edges.is_empty(),
            "proper OS inner numerators in {medium:?} must stay vacuum: {numerator_edges:?}"
        );
        let completed = FinalIntegrandBuilder::new(localizer, &uv_settings).build_direct(
            &mut graph,
            &child,
            &child_direct,
            &IntegratedCts::root(),
        )?;
        let selected = select_orientations(
            completed.into_integrands(),
            explicit,
            production.expression.orientations.len(),
        );
        Ok((selected, scalar_edges))
    };

    let pythagorean_points = [
        // E2 = sqrt(4+25+36+16) = 9, E6 = sqrt(4+49+100+16) = 13, E3 = sqrt(4+9+36+576) = 25
        KinematicPoint {
            mass: 4,
            m_uv: 24,
            ext: [17, 4, -12, 16],
            loops: &[[2, -5, 6], [2, -3, 6]],
        },
        // E2 = sqrt(4+1+100+16) = 11, E6 = sqrt(4+25+36+16) = 9, E3 = sqrt(1+16+64+144) = 15
        KinematicPoint {
            mass: 4,
            m_uv: 12,
            ext: [5, -4, 6, 4],
            loops: &[[-2, 1, 10], [1, -4, 8]],
        },
    ];

    for explicit in [false, true] {
        let (vacuum_integrands, vacuum_edges) = compute_child(MediumMode::Vacuum, false, explicit)?;
        assert!(vacuum_edges.is_empty());
        let vacuum_resolved = vacuum_integrands.resolved()?;
        let vacuum_atom = uncut_atom(&vacuum_resolved);
        let vacuum_canonical = if explicit {
            let canonical = canonicalize_lowered(&base_graph, vacuum_atom)?;
            assert!(!canonical.is_zero());
            Some(canonical)
        } else {
            None
        };

        for medium in [
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            let (raw_integrands, raw_edges) = compute_child(medium, false, explicit)?;
            let (vac_sub_integrands, vac_sub_edges) = compute_child(medium, true, explicit)?;
            for (label, edges) in [("raw", &raw_edges), ("vac_sub", &vac_sub_edges)] {
                assert!(
                    !edges.is_empty(),
                    "proper OS child ({label}, {medium:?}, explicit={explicit}) must retain outer cograph thermal weights"
                );
                assert!(
                    edges.iter().all(|edge| usize::from(*edge) < n_edges),
                    "proper OS child ({label}, {medium:?}) leaked synthetic edge IDs: {edges:?}"
                );
                assert!(
                    edges.is_disjoint(&inner_edges),
                    "proper OS child ({label}, {medium:?}) leaked inner UV edges {inner_edges:?} in {edges:?}"
                );
                assert!(
                    edges.is_subset(&outer_edges),
                    "proper OS child ({label}, {medium:?}) had unexpected thermal edges {edges:?} outside {outer_edges:?}"
                );
            }

            if medium == MediumMode::ZeroTemperatureEquilibrium && explicit {
                for (label, integrands) in
                    [("raw", &raw_integrands), ("vac_sub", &vac_sub_integrands)]
                {
                    let expr = uncut_atom(integrands);
                    let (sector_count, reconstructed) =
                        reconstruct_fermi_sectors(&base_graph, expr)?;
                    assert!(
                        sector_count > 0,
                        "proper OS child ({label}) in zero-temperature mode must expose outer Fermi-surface sectors"
                    );
                    let diff =
                        (reconstructed - expr.unwrap_function(GS.thermal_weight_wrapper)).expand();
                    assert!(
                        diff.is_zero(),
                        "Fermi-surface sector reconstruction failed for proper OS child ({label}): {diff}"
                    );
                }
            }

            // Taking the vacuum limit on the surviving outer cograph recovers
            // the vacuum OS counterterm, and early vacuum subtraction commutes.
            if let Some(vacuum_canonical) = &vacuum_canonical {
                let raw_resolved = raw_integrands.resolved()?;
                let raw_atom = uncut_atom(&raw_resolved);
                let raw_vacuum = base_graph.make_thermal_distributions_explicit(
                    &base_graph.model,
                    raw_atom,
                    MediumMode::Vacuum,
                    outer_edges.iter().copied(),
                )?;
                let mut residual_edges = BTreeSet::new();
                collect_thermal_edges_in_atom(&raw_vacuum, &mut residual_edges)?;
                assert!(
                    residual_edges.is_empty(),
                    "projecting outer edges to vacuum must eliminate all thermal distributions: {residual_edges:?}"
                );
                let raw_vacuum_canonical = canonicalize_lowered(
                    &base_graph,
                    &raw_vacuum.unwrap_function(GS.thermal_weight_wrapper),
                )?;
                assert_canonical_equal_at_points(
                    &base_graph,
                    &raw_vacuum_canonical,
                    vacuum_canonical,
                    &pythagorean_points,
                    &format!(
                        "vacuum limit of proper OS child in {medium:?} disagreed with vacuum route"
                    ),
                )?;

                let vac_sub_resolved = vac_sub_integrands.resolved()?;
                let vac_sub_atom = uncut_atom(&vac_sub_resolved);
                let raw_canonical = canonicalize_lowered(
                    &base_graph,
                    &raw_atom
                        .unwrap_function(GS.thermal_weight_wrapper)
                        .replace_multiple(&*OCCUPATION_FORM),
                )?;
                let vac_sub_canonical = canonicalize_lowered(
                    &base_graph,
                    &vac_sub_atom
                        .unwrap_function(GS.thermal_weight_wrapper)
                        .replace_multiple(&*OCCUPATION_FORM),
                )?;
                assert_canonical_equal_at_points(
                    &base_graph,
                    &vac_sub_canonical,
                    &(raw_canonical - &raw_vacuum_canonical),
                    &pythagorean_points,
                    &format!(
                        "vacuum subtraction did not commute with proper direct OS child in {medium:?}"
                    ),
                )?;
            }
        }
    }
    Ok(())
}

#[test]
fn production_amplitude_proper_os_medium_and_fermi_surface() -> Result<()> {
    test_initialise()?;
    // End-to-end production Amplitude check on Appendix B.1 with massive top quark
    // in finite-temperature and zero-temperature dense media (mu_t = 5 > MT = 2,
    // k_F = sqrt(21) ~ 4.58). Leaving the outer gluon self-energy and box
    // unsubtracted isolates the proper 1-loop OS top self-energy counterterm and
    // verifies both vacuum-subtraction commutation and nonzero localized
    // Fermi-surface evaluation of the OS counterterm.
    let model = sm_thermal_model(2.0, 15.0)?;
    let dot_source = include_str!(
        "../../../../../../tests/resources/graphs/paper_appendix_b1_nested_gluon_self_energy.dot"
    );
    let mut global: GlobalSettings = toml::from_str(
        r#"
[generation]
explicit_orientation_sum_only = true
[generation.uv]
generate_integrated = false
add_marker = false
inner_products = true
orchestrator = "hedge_poset"
[generation.uv.renormalization_prescription]
massive_power_divergent = "OS"
massless_power_divergent = "Unsubtracted"
log_divergent = "Unsubtracted"
[generation.threshold_subtraction]
enable_thresholds = false
[generation.tropical_subgraph_table]
disable_tropical_generation = true
[generation.evaluator]
compile = false
summed = false
summed_function_map = false
iterative_orientation_optimization = false
"#,
    )?;
    let runtime: RuntimeSettings = toml::from_str(
        r#"
[general]
m_uv = 3.0
mu_r = 3.0
inverse_temperature = 0.5
evaluator_method = "SingleParametric"
[kinematics]
e_cm = 1.5
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[1.5, 0.0, 0.0, 0.0], "dependent"]
helicities = [1, -1]
[sampling]
graphs = "summed"
orientations = "summed"
sampling_multichanneling = false
"#,
    )?;

    // Finite temperature: vacuum_subtraction counterterm equals raw - vacuum.
    let thermal_input = MomentumSpaceEvaluationInput {
        loop_momenta: vec![
            ThreeMomentum::new(F(1.3), F(-0.7), F(0.9)),
            ThreeMomentum::new(F(-2.1), F(1.5), F(-1.1)),
        ],
        integrator_weight: F(1.0),
        graph_id: Some(0),
        group_id: None,
        orientation: None,
        channel_id: None,
    };
    let mut eval_point = |medium: MediumMode,
                          vacuum_subtraction: bool,
                          input: &MomentumSpaceEvaluationInput|
     -> Result<(EvalValue, EvalValue)> {
        global.generation.medium.mode = medium;
        global.generation.medium.vacuum_subtraction = vacuum_subtraction;
        global.generation.uv.subtract_uv = false;
        let mut bare = build_amplitude("b1_bare", dot_source, &model, &global, &runtime)?;
        global.generation.uv.subtract_uv = true;
        let mut renorm = build_amplitude("b1_renorm", dot_source, &model, &global, &runtime)?;
        for integrand in [&mut bare, &mut renorm] {
            let settings = integrand.get_mut_settings();
            settings.lu_h_function.function = HFunction::Exponential;
            settings.lu_h_function.sigma = 0.8;
            integrand.warm_up(&model)?;
        }
        let bare_val = bare
            .evaluate_momentum_configuration(&model, input, false)?
            .integrand_result;
        let renorm_val = renorm
            .evaluate_momentum_configuration(&model, input, false)?
            .integrand_result;
        Ok((bare_val, renorm_val))
    };

    let (vac_bare, vac_renorm) = eval_point(MediumMode::Vacuum, false, &thermal_input)?;
    let (raw_bare, raw_renorm) =
        eval_point(MediumMode::ThermodynamicEquilibrium, false, &thermal_input)?;
    let (sub_bare, sub_renorm) =
        eval_point(MediumMode::ThermodynamicEquilibrium, true, &thermal_input)?;
    let expected_sub_renorm = raw_renorm - vac_renorm;
    let scale = (expected_sub_renorm.re.0.powi(2) + expected_sub_renorm.im.0.powi(2)).sqrt();
    assert!(
        scale > 1.0e-15,
        "renormalized thermal result must be nonzero"
    );
    let tol = 1.0e-10 * scale;
    assert!(
        (sub_renorm.re.0 - expected_sub_renorm.re.0).abs() <= tol
            && (sub_renorm.im.0 - expected_sub_renorm.im.0).abs() <= tol,
        "thermal Appendix B.1 vacuum-subtracted OS renorm {sub_renorm:?} != raw - vacuum {expected_sub_renorm:?}"
    );
    let sub_ct = sub_renorm - sub_bare;
    let raw_ct = raw_renorm - raw_bare;
    let vac_ct = vac_renorm - vac_bare;
    assert!(
        (sub_ct.re.0 - (raw_ct.re.0 - vac_ct.re.0)).abs() <= tol
            && (sub_ct.im.0 - (raw_ct.im.0 - vac_ct.im.0)).abs() <= tol,
        "thermal Appendix B.1 OS counterterm {sub_ct:?} != raw_ct - vac_ct ({raw_ct:?} - {vac_ct:?})"
    );

    // Zero temperature: |k_outer| = 7.0 and |k_inner| ~ 6.61 are both outside
    // k_F = sqrt(21) ~ 4.58, so bulk terms vanish under vacuum subtraction and
    // only the localized Fermi-surface delta sector on the outer top loop contributes.
    let dense_input = MomentumSpaceEvaluationInput {
        loop_momenta: vec![
            ThreeMomentum::new(F(7.0), F(0.0), F(0.0)),
            ThreeMomentum::new(F(6.1), F(-2.3), F(1.1)),
        ],
        integrator_weight: F(1.0),
        graph_id: Some(0),
        group_id: None,
        orientation: None,
        channel_id: None,
    };
    let (dense_bare, dense_renorm) =
        eval_point(MediumMode::ZeroTemperatureEquilibrium, true, &dense_input)?;
    let dense_ct = dense_renorm - dense_bare;
    let dense_ct_norm = (dense_ct.re.0.powi(2) + dense_ct.im.0.powi(2)).sqrt();
    assert!(
        dense_ct_norm.is_finite() && dense_ct_norm > 1.0e-15,
        "zero-temperature localized OS counterterm outside the Fermi sea must be finite and nonzero: {dense_ct:?}"
    );
    Ok(())
}

#[test]
fn proper_two_loop_direct_os_replay_keeps_medium_only_on_spectator_cograph() -> Result<()> {
    test_initialise()?;
    let (base_graph, parent, child, root) = three_loop_quark_fixture()?;
    let uv_settings = os_uv_settings();
    let pattern = OrientationPattern::default();
    let cutset = CutSet::empty(base_graph.n_hedges());
    let parent_edges: BTreeSet<EdgeIndex> = base_graph
        .paired_edges(parent.subgraph())
        .into_iter()
        .collect();
    let spectator_edges: BTreeSet<EdgeIndex> = base_graph
        .paired_edges(&base_graph.full_filter().subtract(parent.subgraph()))
        .into_iter()
        .collect();
    let n_edges = base_graph.underlying.n_edges();
    let child_integrated = integrate_one_loop_os(&base_graph, &child, &root, &uv_settings)?;
    let child_finite = child_integrated.physical_finite_counterterm()?;

    for medium in [
        MediumMode::ThermodynamicEquilibrium,
        MediumMode::ZeroTemperatureEquilibrium,
    ] {
        for vacuum_subtraction in [false, true] {
            let mut graph = base_graph.clone();
            let mut gen_settings = GenerationSettings::default();
            gen_settings.medium.mode = medium;
            gen_settings.medium.vacuum_subtraction = vacuum_subtraction;
            gen_settings.explicit_orientation_sum_only = true;
            gen_settings.uv = uv_settings.clone();
            let options =
                graph.production_3d_expression_options(&gen_settings, RepresentationMode::Cff)?;
            let production =
                graph.generate_3d_expression_for_integrand(&[], &None, &options, None)?;
            let orientation =
                OrientationProjection::exact_expression(&production, &options, &pattern, true)
                    .with_vacuum_subtraction(vacuum_subtraction);
            let localizer = Localizer::new(&cutset, orientation);
            let source = Direct3dCts::root(&graph, localizer)?;
            let child_direct = Direct3dApproximation::new(localizer, &mut graph, &uv_settings)
                .run_local(&source, &child, &root, &child, &root)?;

            // Exercise all three proper two-loop OS replay paths that enter
            // `source_in_frame` inside a proper component frame:
            // 1. bare proper two-loop OS (`proper_on_shell_source`, prior=None)
            // 2. nested proper two-loop OS (`nested_on_shell_source`, prior=Some(child))
            // 3. nested finite-prefix proper two-loop OS (`nested_finite_on_shell_source`)
            let bare_parent = Direct3dApproximation::new(localizer, &mut graph, &uv_settings)
                .run_local(&source, &parent, &root, &parent, &root)?;
            let nested_parent = Direct3dApproximation::new(localizer, &mut graph, &uv_settings)
                .run_local(&child_direct, &parent, &child, &parent, &child)?;
            let finite_parent = Direct3dApproximation::new(localizer, &mut graph, &uv_settings)
                .run_integrated(
                    &[(&child_finite, &child)],
                    &child,
                    &parent,
                    &child,
                    &parent,
                    &child,
                )?;

            for (label, cts) in [
                ("bare proper 2L OS", &bare_parent),
                ("nested proper 2L OS", &nested_parent),
                ("nested finite proper 2L OS", &finite_parent),
            ] {
                let branches = cts.branches()?;
                let (scalar_edges, numerator_edges) = collect_thermal_edges_in_branches(&branches)?;
                assert!(
                    numerator_edges.is_empty(),
                    "{label} ({medium:?}, vac_sub={vacuum_subtraction}) leaked thermal weights into inner numerators: {numerator_edges:?}"
                );
                assert!(
                    !scalar_edges.is_empty(),
                    "{label} ({medium:?}, vac_sub={vacuum_subtraction}) lost spectator cograph thermal weights"
                );
                assert!(
                    scalar_edges.iter().all(|edge| usize::from(*edge) < n_edges),
                    "{label} ({medium:?}, vac_sub={vacuum_subtraction}) leaked synthetic edge IDs: {scalar_edges:?}"
                );
                assert!(
                    scalar_edges.is_disjoint(&parent_edges),
                    "{label} ({medium:?}, vac_sub={vacuum_subtraction}) leaked parent UV edges {parent_edges:?} in {scalar_edges:?}"
                );
                assert!(
                    scalar_edges.is_subset(&spectator_edges),
                    "{label} ({medium:?}, vac_sub={vacuum_subtraction}) had unexpected edges {scalar_edges:?} outside {spectator_edges:?}"
                );

                if medium == MediumMode::ZeroTemperatureEquilibrium {
                    let materialized = branches.resolved_scalars()?.materialize(false)?;
                    let expr = uncut_atom(&materialized);
                    let (sector_count, _) = reconstruct_fermi_sectors(&base_graph, expr)?;
                    assert!(
                        sector_count > 0,
                        "{label} (vac_sub={vacuum_subtraction}) must expose spectator Fermi-surface sectors"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn disjoint_and_nested_complete_direct_os_stay_vacuum_in_medium_modes() -> Result<()> {
    test_initialise()?;
    let uv_settings = os_uv_settings();
    let pattern = OrientationPattern::default();

    // 1. Disjoint 1-loop OS components spanning both loops with a tree bridge:
    // exercises `disjoint_on_shell_source` and `run_integrated` disjoint OS.
    {
        let (base_graph, left, right, root) = disjoint_quark_fixture()?;
        let cutset = CutSet::empty(base_graph.n_hedges());
        let union = OwnedForestNode {
            spinney: Spinney::with_scheme(
                InternalSubGraph::try_new(
                    left.subgraph().union(right.subgraph()),
                    base_graph.as_ref(),
                )
                .expect("disjoint self energies form an internal subgraph"),
                &base_graph,
                &base_graph.loop_momentum_basis,
                ApproximationType::MUV,
                left.dod() + right.dod(),
            )?
            .expect("the disjoint factors are divergent"),
            topo_order: 2,
        };
        let left_integrated = integrate_one_loop_os(&base_graph, &left, &root, &uv_settings)?;
        let left_finite = left_integrated.physical_finite_counterterm()?;

        let run_disjoint = |medium: MediumMode, vacuum_subtraction: bool| -> Result<(Atom, Atom)> {
            let mut graph = base_graph.clone();
            let mut gen_settings = GenerationSettings::default();
            gen_settings.medium.mode = medium;
            gen_settings.medium.vacuum_subtraction = vacuum_subtraction;
            gen_settings.explicit_orientation_sum_only = true;
            gen_settings.uv = uv_settings.clone();
            let options =
                graph.production_3d_expression_options(&gen_settings, RepresentationMode::Cff)?;
            let contract_edges =
                graph.paired_edges(&graph.tree_edges.subtract(&graph.initial_state_cut));
            let production = graph.generate_3d_expression_for_integrand(
                &contract_edges,
                &None,
                &options,
                None,
            )?;
            let orientation =
                OrientationProjection::exact_expression(&production, &options, &pattern, true)
                    .with_vacuum_subtraction(vacuum_subtraction);
            let localizer = Localizer::new(&cutset, orientation);
            let source = Direct3dCts::root(&graph, localizer)?;
            let left_direct = Direct3dApproximation::new(localizer, &mut graph, &uv_settings)
                .run_local(&source, &left, &root, &left, &root)?;
            let local_both = Direct3dApproximation::new(localizer, &mut graph, &uv_settings)
                .run_local(&left_direct, &right, &root, &right, &root)?;
            let finite_both = Direct3dApproximation::new(localizer, &mut graph, &uv_settings)
                .run_integrated(
                    &[(&left_finite, &left)],
                    &left,
                    &right,
                    &root,
                    &right,
                    &root,
                )?;

            let mut outputs = Vec::with_capacity(2);
            for (label, cts) in [
                ("disjoint local", &local_both),
                ("disjoint finite", &finite_both),
            ] {
                let branches = cts.branches()?;
                let (scalar_edges, numerator_edges) = collect_thermal_edges_in_branches(&branches)?;
                assert!(
                    scalar_edges.is_empty() && numerator_edges.is_empty(),
                    "{label} ({medium:?}, vac_sub={vacuum_subtraction}) retained thermal edges: scalar={scalar_edges:?}, num={numerator_edges:?}"
                );
                let completed = FinalIntegrandBuilder::new(localizer, &uv_settings).build_direct(
                    &mut graph,
                    &union,
                    cts,
                    &IntegratedCts::root(),
                )?;
                outputs.push(uncut_atom(&completed.into_integrands().resolved()?).clone());
            }
            Ok((outputs.remove(0), outputs.remove(0)))
        };

        let (vac_local, vac_finite) = run_disjoint(MediumMode::Vacuum, false)?;
        assert!(!vac_local.is_zero() && !vac_finite.is_zero());

        let vac_local_canonical = canonicalize_lowered(&base_graph, &vac_local)?;
        let vac_finite_canonical = canonicalize_lowered(&base_graph, &vac_finite)?;
        assert!(
            !vac_local_canonical.is_zero(),
            "canonicalized disjoint vacuum local OS must be nonzero"
        );
        assert!(
            !vac_finite_canonical.is_zero(),
            "canonicalized disjoint vacuum finite OS must be nonzero"
        );

        let disjoint_points = [KinematicPoint {
            mass: 2,
            m_uv: 3,
            ext: [5, 1, -2, 3],
            loops: &[[2, -3, 5], [-7, 11, -13]],
        }];
        for medium in [
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            let (raw_local, raw_finite) = run_disjoint(medium, false)?;
            let raw_local_canonical = canonicalize_lowered(
                &base_graph,
                &raw_local.unwrap_function(GS.thermal_weight_wrapper),
            )?;
            let raw_finite_canonical = canonicalize_lowered(
                &base_graph,
                &raw_finite.unwrap_function(GS.thermal_weight_wrapper),
            )?;
            assert_canonical_equal_at_points(
                &base_graph,
                &raw_local_canonical,
                &vac_local_canonical,
                &disjoint_points,
                &format!("disjoint local OS in {medium:?} disagreed with vacuum"),
            )?;
            assert_canonical_equal_at_points(
                &base_graph,
                &raw_finite_canonical,
                &vac_finite_canonical,
                &disjoint_points,
                &format!("disjoint finite OS in {medium:?} disagreed with vacuum"),
            )?;

            let (sub_local, sub_finite) = run_disjoint(medium, true)?;
            assert!(
                sub_local.is_zero(),
                "vacuum-subtracted disjoint local OS in {medium:?} must vanish"
            );
            assert!(
                sub_finite.is_zero(),
                "vacuum-subtracted disjoint finite OS in {medium:?} must vanish"
            );
        }
    }

    // 2. Nested 2-loop complete-domain OS parent over 1-loop OS child:
    // exercises `on_shell_source` complete-domain path in both `run_local` and `run_integrated`.
    {
        let (base_graph, parent, child, root) = nested_quark_fixture(false)?;
        let cutset = CutSet::empty(base_graph.n_hedges());
        let child_integrated = integrate_one_loop_os(&base_graph, &child, &root, &uv_settings)?;
        let child_finite = child_integrated.physical_finite_counterterm()?;

        for medium in [
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            for vacuum_subtraction in [false, true] {
                let mut graph = base_graph.clone();
                let mut gen_settings = GenerationSettings::default();
                gen_settings.medium.mode = medium;
                gen_settings.medium.vacuum_subtraction = vacuum_subtraction;
                gen_settings.explicit_orientation_sum_only = true;
                gen_settings.uv = uv_settings.clone();
                let options = graph
                    .production_3d_expression_options(&gen_settings, RepresentationMode::Cff)?;
                let production =
                    graph.generate_3d_expression_for_integrand(&[], &None, &options, None)?;
                let orientation =
                    OrientationProjection::exact_expression(&production, &options, &pattern, true)
                        .with_vacuum_subtraction(vacuum_subtraction);
                let localizer = Localizer::new(&cutset, orientation);
                let source = Direct3dCts::root(&graph, localizer)?;
                let child_direct = Direct3dApproximation::new(localizer, &mut graph, &uv_settings)
                    .run_local(&source, &child, &root, &child, &root)?;
                let nested_local = Direct3dApproximation::new(localizer, &mut graph, &uv_settings)
                    .run_local(&child_direct, &parent, &child, &parent, &child)?;
                let nested_finite = Direct3dApproximation::new(localizer, &mut graph, &uv_settings)
                    .run_integrated(
                        &[(&child_finite, &child)],
                        &child,
                        &parent,
                        &child,
                        &parent,
                        &child,
                    )?;

                for (label, cts) in [
                    ("nested complete local", &nested_local),
                    ("nested complete finite", &nested_finite),
                ] {
                    let branches = cts.branches()?;
                    let (scalar_edges, numerator_edges) =
                        collect_thermal_edges_in_branches(&branches)?;
                    assert!(
                        scalar_edges.is_empty() && numerator_edges.is_empty(),
                        "{label} ({medium:?}, vac_sub={vacuum_subtraction}) retained thermal edges: scalar={scalar_edges:?}, num={numerator_edges:?}"
                    );
                    if vacuum_subtraction {
                        let materialized = branches.materialize(false)?;
                        assert!(
                            uncut_atom(&materialized).is_zero(),
                            "vacuum-subtracted {label} ({medium:?}) must vanish"
                        );
                    }
                }
            }
        }
    }
    Ok(())
}
