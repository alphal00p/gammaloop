use crate::processes::GraphGenerationStats;
use crate::uv::approx::projected_4d::Local4dProjectionContext;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use std::time::Instant;

use color_eyre::Result;
use eyre::{WrapErr, eyre};
use idenso::tensor::SymbolicTensor;
use idenso::{CookMode, CookSettings, IndexTooling};
use itertools::Itertools;
use linnet::half_edge::involution::{EdgeIndex, SignOrZero};
use linnet::half_edge::subgraph::{Inclusion, InternalSubGraph, SuBitGraph, SubSetLike, SubSetOps};
use spenso::structure::IndexedStructure;
use spenso::structure::partial::PartialStructure;
use spenso::structure::slot::IsAbstractSlot;
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::symbol;
use three_dimensional_reps::RepresentationMode;
use vakint::Vakint;

use crate::graph::Graph;
use crate::graph::cuts::CutSet;
use crate::graph::edge::EdgeMass;
use crate::graph::feynman_graph::FeynmanGraph;
use crate::integrands::process::param_builder::NumeratorDefinition;
use crate::model::Model;
use crate::momentum::sample::LoopIndex;
use crate::numerator::aind::Aind;
use crate::settings::global::{GenerationSettings, MediumSettings};
use crate::uv::approx::local_3d::Localizer;
use crate::uv::approx::{CutStructure, OrientationProjection};
use crate::uv::forest::ParametricIntegrands;
use crate::uv::hedge_poset::Wood as HedgePosetWood;
use crate::uv::marker::UvMarker;
use crate::uv::settings::FinalIntegrandDimension;
use crate::uv::wood::CutWoods;
use crate::uv::{
    ApproximationType, Integrands, RenormalizationPart, Spinney, UVOrchestrator,
    UVgenerationSettings, UltravioletGraph,
};

impl Graph {
    pub(crate) fn parametric_integrands(
        &mut self,
        model: &Model,
        cut_structure: CutStructure,
        vakint: &Vakint,
        orientations: &[OrientationProjection<'_>],
        settings: &GenerationSettings,
        stats: &mut GraphGenerationStats,
    ) -> Result<BTreeMap<RepresentationMode, Vec<ParametricIntegrands>>> {
        // UV construction reads `model` and `graph.model` interchangeably.
        self.ensure_bound_to(model)?;
        let graph = self;
        if !matches!(settings.uv.final_integrand, FinalIntegrandDimension::ThreeD) {
            return Err(eyre!(
                "4D parametric UV integrands are not supported yet; this mode is planned for a future implementation"
            ));
        }
        let has_massive_on_shell_component = validate_local_counterterm_schemes(
            graph,
            &cut_structure,
            &settings.uv,
            &settings.medium,
        )?;
        let fixed_on_shell_spatial_velocity =
            if has_massive_on_shell_component && !settings.uv.has_rest_frame_on_shell_velocity()? {
                Some(std::array::from_fn(|index| {
                    settings.uv.on_shell_subtraction_velocity[index + 1].clone()
                }))
            } else {
                None
            };

        settings.validate_medium_uv_compatibility()?;

        let result = match settings.uv.orchestrator {
            UVOrchestrator::LegacyDagForest => legacy_parametric_integrands(
                graph,
                model,
                cut_structure,
                vakint,
                orientations,
                settings,
                stats,
            ),
            UVOrchestrator::HedgePoset => hedge_poset_parametric_integrands(
                graph,
                model,
                cut_structure,
                vakint,
                orientations,
                settings,
                stats,
            ),
            UVOrchestrator::Compare => compare_parametric_integrands(
                graph,
                model,
                cut_structure,
                vakint,
                orientations,
                settings,
                stats,
            ),
        }?;
        let marker = UvMarker::new(&settings.uv);
        let result: BTreeMap<_, Vec<_>> = result
            .into_iter()
            .map(|(representation, integrands)| {
                let started = Instant::now();
                let integrands = integrands
                    .into_iter()
                    .map(|mut integrands| {
                        integrands.fixed_on_shell_spatial_velocity =
                            fixed_on_shell_spatial_velocity.clone();
                        integrands.map_expressions(|atom| Ok(marker.finish(atom)))
                    })
                    .collect::<Result<_>>()?;
                stats.representation_mut(representation).total_time += started.elapsed();
                Ok((representation, integrands))
            })
            .collect::<Result<_>>()?;
        graph.ensure_thermal_distribution_calls(
            result
                .values()
                .flatten()
                .flat_map(|program| program.integrands.expressions()),
        )?;
        Ok(result)
    }
}

impl UVOrchestrator {
    pub(crate) fn renormalization_part(
        self,
        graph: &mut Graph,
        model: &Model,
        orientation: OrientationProjection<'_>,
        settings: &UVgenerationSettings,
    ) -> Result<RenormalizationPart> {
        // UV construction reads `model` and `graph.model` interchangeably.
        graph.ensure_bound_to(model)?;
        let settings = UVgenerationSettings {
            final_integrand: FinalIntegrandDimension::FourD,
            ..settings.clone()
        };
        validate_local_counterterm_schemes(
            graph,
            &CutStructure::empty(graph),
            &settings,
            &MediumSettings::default(),
        )?;
        let mut result = match self {
            Self::LegacyDagForest => {
                legacy_renormalization_part(graph, model, orientation, &settings)
            }
            Self::HedgePoset => hedge_poset_renormalization_part(graph, model, &settings),
            Self::Compare => compare_renormalization_part(graph, model, orientation, &settings),
        }?;
        result.expression = UvMarker::new(&settings).finish(&result.expression);
        Ok(result)
    }
}

fn is_massive_on_shell_component(graph: &Graph, spinney: &Spinney, model: &Model) -> bool {
    spinney.n_components() == 1
        && spinney.renormalization_scheme == ApproximationType::OS
        && graph.has_massive_boundary_external(spinney.filter(), model)
}

/// Identify massive loop edges of the master LMB that carry an on-shell
/// soft-gluon/photon singularity at `q_e = 0` under rest-frame OS subtraction.
///
/// When a connected OS self-energy component has a massive boundary external
/// and rest-frame subtraction velocity (`v = [1, 0, 0, 0]`, so `p_OS` has zero
/// spatial momentum), every massless internal edge whose OS momentum depends on
/// a massive sub-LMB edge `e` develops a `1/|q_e|^2` soft singularity at
/// `q_e = 0`.
pub(crate) fn on_shell_soft_carrier_edges(
    graph: &Graph,
    subgraph: &SuBitGraph,
    model: &Model,
    uv_settings: &UVgenerationSettings,
) -> Result<BTreeSet<EdgeIndex>> {
    if !uv_settings.subtract_uv || !uv_settings.has_rest_frame_on_shell_velocity()? {
        return Ok(BTreeSet::new());
    }
    let spinneys =
        graph.classified_spinneys(subgraph, model, uv_settings, &graph.loop_momentum_basis)?;
    let mut carriers = BTreeSet::new();
    for spinney in spinneys {
        if !is_massive_on_shell_component(graph, &spinney, model) {
            continue;
        }
        let massless_edges = graph
            .underlying
            .iter_edges_of(spinney.filter())
            .filter_map(|(pair, edge_id, edge)| {
                (pair.is_paired() && matches!(edge.data.mass, EdgeMass::Zero)).then_some(edge_id)
            })
            .collect_vec();
        if massless_edges.is_empty() {
            continue;
        }
        for (slot, &loop_edge) in spinney.lmb.loop_edges.iter().enumerate() {
            if matches!(graph.underlying[loop_edge].mass, EdgeMass::Zero) {
                continue;
            }
            let loop_index = LoopIndex::from(slot);
            let drives_massless_edge = massless_edges.iter().any(|&massless_edge| {
                spinney.lmb.edge_signatures[massless_edge].internal[loop_index] != SignOrZero::Zero
            });
            if drives_massless_edge {
                carriers.insert(loop_edge);
            }
        }
    }
    Ok(carriers)
}

/// Validate the classified woods and report whether any massive OS component
/// contributes a fixed subtraction reference to the generated graph.
pub(crate) fn validate_local_counterterm_schemes(
    graph: &Graph,
    cuts: &CutStructure,
    settings: &UVgenerationSettings,
    medium: &MediumSettings,
) -> Result<bool> {
    if !settings.subtract_uv {
        return Ok(false);
    }
    let _ = settings.on_shell_velocity()?;
    let direct_three_d = matches!(settings.final_integrand, FinalIntegrandDimension::ThreeD)
        && !settings.local_uv_cts_from_expanded_4d_integrands;

    let mut has_massive_on_shell_component = false;
    // A frozen soft branch makes the enclosing U the local subtraction of
    // the soft component's reduced cograph.
    let freezes_soft_branches = settings.freezes_thermal_soft_branches(medium);
    for (cut_index, spinneys) in graph
        .classified_cut_spinneys(cuts, &graph.model, settings, medium)
        .enumerate()
    {
        let spinneys = spinneys?;
        // Only the zero-mode operation of the direct local-3D hedge-poset
        // route subtracts a thermal soft component, with and without
        // integrated counterterms. Elsewhere the host policy leaves the
        // classification unchanged, and vacuum subtraction only omits the
        // full observable, whose U vanishes on completed thermal weights.
        if medium.mode.is_finite_temperature()
            && !freezes_soft_branches
            && let Some(soft) = spinneys.iter().find(|spinney| {
                spinney.renormalization_scheme == ApproximationType::IR && spinney.dod > 0
            })
        {
            return Err(eyre!(
                "graph '{}' cut {cut_index}: thermal soft counterterm component {} (d={}) needs frozen thermal soft branches; set uv.orchestrator=hedge_poset and uv.final_integrand=3D",
                graph.name,
                soft.filter().string_label(),
                soft.dod,
            ));
        }
        // Where soft branches freeze, only zero-mode hosts keep `IR`, and a
        // union host is disconnected.
        let ir_components = spinneys.iter().filter(|spinney| {
            spinney.renormalization_scheme == ApproximationType::IR
                && (spinney.n_components() == 1 || spinney.thermal_zero_mode().is_some())
        });
        let os_components = spinneys.iter().filter(|spinney| {
            spinney.n_components() == 1 && spinney.renormalization_scheme == ApproximationType::OS
        });
        // The subtraction point is set by the boundary fermion mass. A
        // massive internal bubble cannot give a massless OS parent a frame:
        // its two points both vanish and the projectors sum to the identity.
        has_massive_on_shell_component |= spinneys
            .iter()
            .any(|component| is_massive_on_shell_component(graph, component, &graph.model));
        let pole_components = spinneys.iter().filter(|spinney| {
            spinney.n_components() == 1
                && spinney.renormalization_scheme == ApproximationType::PolePart
        });
        if let Some((child, parent)) = ir_components.clone().find_map(|child| {
            (!freezes_soft_branches && child.dod > 0).then(|| {
                spinneys
                    .iter()
                    .find(|parent| {
                        parent.n_components() == 1
                            && parent.dod > 0
                            && parent.renormalization_scheme == ApproximationType::MUV
                            && parent.filter().includes(child.filter())
                            && parent.filter() != child.filter()
                    })
                    .map(|parent| (child, parent))
            })?
        }) {
            return Err(eyre!(
                "graph '{}' cut {cut_index}: positive-degree MUV component {} (d={}) cannot contain local soft/IR component {} (d={}) in phase 1; its reduced-cograph subtraction is not local without the containing soft branch, so assign IR to the containing component or wait for the deferred finite scheme-change/integrated policy",
                graph.name,
                parent.filter().string_label(),
                parent.dod,
                child.filter().string_label(),
                child.dod,
            ));
        }
        let ir_pole_wood = ir_components.clone().find_map(|ir| {
            pole_components.clone().find_map(|pole| {
                let nested =
                    ir.filter().includes(pole.filter()) || pole.filter().includes(ir.filter());
                let disjoint_union = !ir.filter().intersects(pole.filter())
                    && spinneys.iter().any(|candidate| {
                        candidate.n_components() > 1
                            && candidate.filter() == &ir.filter().union(pole.filter())
                    });
                if nested {
                    Some((ir, pole, "nested"))
                } else if disjoint_union {
                    Some((ir, pole, "disconnected"))
                } else {
                    None
                }
            })
        });
        if let Some((ir, pole, relationship)) = ir_pole_wood {
            return Err(eyre!(
                "graph '{}' cut {cut_index}: local soft/IR and PolePart counterterms cannot be combined in one UV wood before the scheme-specific integrated policy is implemented; component {} and component {} form a {relationship} wood",
                graph.name,
                ir.filter().string_label(),
                pole.filter().string_label(),
            ));
        }
        if direct_three_d
            && os_components.clone().nth(2).is_some()
            && let Some(union) = spinneys.iter().find(|spinney| {
                spinney.n_components() > 2
                    && graph
                        .underlying
                        .connected_components(spinney.filter())
                        .into_iter()
                        .map(|component| {
                            InternalSubGraph::cleaned_filter_optimist(component, graph.as_ref())
                        })
                        .filter(|component| {
                            os_components
                                .clone()
                                .any(|os| os.filter() == &component.filter)
                        })
                        .take(3)
                        .count()
                        > 2
            })
        {
            return Err(eyre!(
                "graph '{}' cut {cut_index}: direct 3D on-shell/OS replay supports at most two disjoint OS components; union {} requires the projected-4D route",
                graph.name,
                union.filter().string_label(),
            ));
        }
        for component in os_components {
            if component.dod != 1 {
                return Err(eyre!(
                    "graph '{}' cut {cut_index}: on-shell/OS component {} requires a degree-one massive-fermion self-energy",
                    graph.name,
                    component.filter().string_label(),
                ));
            }
            let related = spinneys.iter().find(|other| {
                let other = *other;
                if other.n_components() != 1 || other.filter() == component.filter() {
                    return false;
                }
                let nested = component.filter().includes(other.filter())
                    || other.filter().includes(component.filter());
                let disjoint = !component.filter().intersects(other.filter())
                    && spinneys.iter().any(|candidate| {
                        candidate.n_components() > 1
                            && candidate.filter() == &component.filter().union(other.filter())
                    });
                if nested {
                    let (parent, child) = if component.filter().includes(other.filter()) {
                        (component, other)
                    } else {
                        (other, component)
                    };
                    let supported =
                        match (parent.renormalization_scheme, child.renormalization_scheme) {
                            (
                                crate::uv::ApproximationType::OS,
                                crate::uv::ApproximationType::OS,
                            )
                            | (
                                crate::uv::ApproximationType::OS,
                                crate::uv::ApproximationType::IR,
                            ) => true,
                            (
                                crate::uv::ApproximationType::IR,
                                crate::uv::ApproximationType::OS,
                            ) => {
                                parent.dod == 2
                                    && graph.has_qcd_self_energy_insertion_ward_identity(
                                        &graph.model,
                                        parent.filter(),
                                        child.filter(),
                                    )
                            }
                            _ => false,
                        };
                    !supported
                } else {
                    disjoint && other.renormalization_scheme != crate::uv::ApproximationType::OS
                }
            });
            if let Some(other) = related {
                return Err(eyre!(
                    "graph '{}' cut {cut_index}: on-shell/OS component {} and component {} require an unsupported nested or disconnected scheme policy; IR-over-OS requires the canonical-QCD self-energy-insertion Ward certificate",
                    graph.name,
                    component.filter().string_label(),
                    other.filter().string_label(),
                ));
            }
            let loops = graph.n_loops(component.filter());
            // A proper multiloop source can replay its contained prefix, but
            // disjoint replay currently reconstructs only two primitive
            // operations. Admitting the nested source does not certify its
            // product with an independent component.
            if direct_three_d
                && loops > 1
                && let Some(other) = spinneys.iter().find(|other| {
                    other.n_components() == 1
                        && other.renormalization_scheme == crate::uv::ApproximationType::OS
                        && !component.filter().intersects(other.filter())
                        && spinneys.iter().any(|union| {
                            union.n_components() > 1
                                && union.filter() == &component.filter().union(other.filter())
                        })
                })
            {
                return Err(eyre!(
                    "graph '{}' cut {cut_index}: direct 3D disjoint on-shell/OS replay requires primitive one-loop components; component {} has {loops} loops and is disjoint from component {}, so use the projected-4D route",
                    graph.name,
                    component.filter().string_label(),
                    other.filter().string_label(),
                ));
            }
            let mut proper_descendants = spinneys.iter().filter(|child| {
                child.n_components() == 1
                    && child.filter() != component.filter()
                    && component.filter().includes(child.filter())
            });
            // A proper source replays its original contour and complete
            // primitive OS prefix before attaching the live cograph. This
            // pure OS history needs no gluon Ward completion; all other
            // mixed-prescription checks above still apply independently.
            let certified_proper_history = loops == 2
                && proper_descendants.next().is_some_and(|child| {
                    child.renormalization_scheme == crate::uv::ApproximationType::OS
                        && child.dod == 1
                        && graph.n_loops(child.filter()) == 1
                })
                && proper_descendants.next().is_none();
            if direct_three_d
                && (loops == 0
                    || (loops > 1
                        && graph.paired_edges(component.filter())
                            != graph.paired_edges(&graph.full_filter())
                        && !certified_proper_history))
            {
                return Err(eyre!(
                    "graph '{}' cut {cut_index}: direct 3D on-shell/OS component {} requires a primitive one-loop component, the complete paired graph domain, or a proper two-loop component with one primitive OS child; other proper histories require the projected-4D route",
                    graph.name,
                    component.filter().string_label(),
                ));
            }
        }
    }

    Ok(has_massive_on_shell_component)
}

fn legacy_parametric_integrands(
    graph: &mut Graph,
    model: &Model,
    cut_structure: CutStructure,
    vakint: &Vakint,
    orientations: &[OrientationProjection<'_>],
    settings: &GenerationSettings,
    stats: &mut GraphGenerationStats,
) -> Result<BTreeMap<RepresentationMode, Vec<ParametricIntegrands>>> {
    let cut_woods = CutWoods::new(cut_structure, graph, model, settings)?;
    let mut cut_forests = cut_woods.unfold(graph);
    let mut projection_context = Local4dProjectionContext::default();
    orientations
        .iter()
        .enumerate()
        .map(|(index, &orientation)| {
            let started = Instant::now();
            let shared = cut_forests.compute(
                graph,
                vakint,
                orientation,
                &settings.uv,
                index == 0,
                &mut projection_context,
            )?;
            let integrands = cut_forests.orientation_parametric_exprs(graph, &settings.uv)?;
            let representation = orientation.cff_options()?.representation;
            stats.representation_mut(representation).total_time +=
                started.elapsed().saturating_sub(shared);
            Ok((representation, integrands))
        })
        .collect()
}

fn hedge_poset_parametric_integrands(
    graph: &mut Graph,
    model: &Model,
    cut_structure: CutStructure,
    vakint: &Vakint,
    orientations: &[OrientationProjection<'_>],
    settings: &GenerationSettings,
    stats: &mut GraphGenerationStats,
) -> Result<BTreeMap<RepresentationMode, Vec<ParametricIntegrands>>> {
    let wood = HedgePosetWood::new(cut_structure, graph, model, settings)?;
    graph.zero_mode_subtracted = wood.hosts_zero_mode();
    let mut forests = wood.unfold();
    let mut projection_context = Local4dProjectionContext::default();
    orientations
        .iter()
        .enumerate()
        .map(|(index, &orientation)| {
            let started = Instant::now();
            let shared_before = projection_context.shared_preparation_time;
            if index == 0 {
                forests.prepare_four_d(
                    graph,
                    model,
                    vakint,
                    &settings.uv,
                    orientation.vacuum_subtraction,
                    &mut projection_context,
                )?;
            }
            forests.compute(graph, orientation, &settings.uv, &mut projection_context)?;
            let shared = projection_context.shared_preparation_time - shared_before;
            let integrands = forests.orientation_parametric_exprs(graph, &settings.uv)?;
            let representation = orientation.cff_options()?.representation;
            stats.representation_mut(representation).total_time +=
                started.elapsed().saturating_sub(shared);
            Ok((representation, integrands))
        })
        .collect()
}

fn compare_parametric_integrands(
    graph: &mut Graph,
    model: &Model,
    cut_structure: CutStructure,
    vakint: &Vakint,
    orientations: &[OrientationProjection<'_>],
    settings: &GenerationSettings,
    stats: &mut GraphGenerationStats,
) -> Result<BTreeMap<RepresentationMode, Vec<ParametricIntegrands>>> {
    let mut hedge_graph = graph.clone();
    let legacy = legacy_parametric_integrands(
        graph,
        model,
        cut_structure.clone(),
        vakint,
        orientations,
        settings,
        stats,
    )?;
    let hedge = hedge_poset_parametric_integrands(
        &mut hedge_graph,
        model,
        cut_structure,
        vakint,
        orientations,
        settings,
        stats,
    )?;

    for (representation, legacy) in &legacy {
        let started = Instant::now();
        ParametricIntegrandsComparison {
            legacy,
            hedge: &hedge[representation],
        }
        .compare()?;
        stats.representation_mut(*representation).total_time += started.elapsed();
    }
    Ok(legacy)
}

fn legacy_renormalization_part(
    graph: &mut Graph,
    model: &Model,
    orientation: OrientationProjection<'_>,
    settings: &UVgenerationSettings,
) -> Result<RenormalizationPart> {
    let mut vk_settings = settings.vakint.true_settings();
    vk_settings.project_onto_tensor_integrals =
        settings.project_integrated_uv_cts_onto_tensor_integrals;
    let wood = graph
        .wood_with_settings(
            &graph.no_dummy(),
            model,
            settings,
            &graph.loop_momentum_basis,
        )
        .wrap_err_with(|| {
            format!(
                "graph '{}': failed to classify uncut UV counterterm components",
                graph.name
            )
        })?;
    // MUV renormalization extracts the finite term, so retain one term beyond
    // the maximal pole order, as in the other forest integration paths.
    vk_settings.number_of_terms_in_epsilon_expansion = wood.max_loops as i64 + 1;

    let mut forest = wood.unfold(graph, &graph.loop_momentum_basis);
    let vk = (crate::utils::vakint()?, &vk_settings);
    let cuts = CutSet::empty(graph.n_hedges());
    forest.compute(
        graph,
        vk,
        Localizer::new(&cuts, orientation),
        settings,
        &mut super::approx::projected_4d::Local4dProjectionContext::default(),
        true,
    )?;

    forest.renormalization_part_of_ends(graph, settings)
}

fn hedge_poset_renormalization_part(
    graph: &mut Graph,
    model: &Model,
    settings: &UVgenerationSettings,
) -> Result<RenormalizationPart> {
    let cuts = CutStructure::empty(graph);
    let generation_settings = GenerationSettings {
        uv: settings.clone(),
        ..GenerationSettings::default()
    };
    let wood = HedgePosetWood::new(cuts, graph, model, &generation_settings)?;
    let mut forest = wood.unfold();
    forest.integrate(
        graph,
        model,
        crate::utils::vakint()?,
        settings,
        generation_settings.medium.vacuum_subtraction,
    )?;
    forest.renormalization_part_of_ends(graph, settings)
}

fn compare_renormalization_part(
    graph: &mut Graph,
    model: &Model,
    orientation: OrientationProjection<'_>,
    settings: &UVgenerationSettings,
) -> Result<RenormalizationPart> {
    let mut hedge_graph = graph.clone();
    let legacy = legacy_renormalization_part(graph, model, orientation, settings)?;
    let hedge = hedge_poset_renormalization_part(&mut hedge_graph, model, settings)?;

    RenormalizationComparison {
        legacy: &legacy,
        hedge: &hedge,
    }
    .compare()?;
    Ok(legacy)
}

struct ParametricIntegrandsComparison<'a> {
    legacy: &'a [ParametricIntegrands],
    hedge: &'a [ParametricIntegrands],
}

impl ParametricIntegrandsComparison<'_> {
    fn compare(&self) -> Result<()> {
        if self.legacy.len() != self.hedge.len() {
            return Err(eyre!(
                "UV orchestrator compare mismatch: legacy produced {} cut integrands, hedge-poset produced {}",
                self.legacy.len(),
                self.hedge.len()
            ));
        }

        for (cut_index, (legacy, hedge)) in self.legacy.iter().zip(self.hedge.iter()).enumerate() {
            if legacy.cuts != hedge.cuts {
                return Err(eyre!(
                    "UV orchestrator compare mismatch at cut {}: cut structures differ",
                    cut_index
                ));
            }
            IntegrandMapComparison {
                cut_index,
                legacy: &legacy.integrands,
                hedge: &hedge.integrands,
            }
            .compare()?;
        }

        Ok(())
    }
}

struct IntegrandMapComparison<'a> {
    cut_index: usize,
    legacy: &'a Integrands,
    hedge: &'a Integrands,
}

impl IntegrandMapComparison<'_> {
    fn compare(&self) -> Result<()> {
        let legacy = self.legacy.resolved_scalars()?;
        let hedge = self.hedge.resolved_scalars()?;
        let mut legacy_cache = BTreeMap::new();
        let mut hedge_cache = BTreeMap::new();
        legacy
            .checked_zip(&hedge, |key, legacy_expr, hedge_expr| {
                let legacy_tensor = ComparableExpr::materialize(
                    legacy_expr.as_view(),
                    legacy.numerators(),
                    &mut legacy_cache,
                )?;
                let hedge_tensor = ComparableExpr::materialize(
                    hedge_expr.as_view(),
                    hedge.numerators(),
                    &mut hedge_cache,
                )?;
                if !ComparableExpr::new(&legacy_tensor)
                    .equivalent_to(&ComparableExpr::new(&hedge_tensor))?
                {
                    crate::debug_tags!(#uv, #compare, #mismatch;
                        cut_index = self.cut_index,
                        residue = ?key,
                        file.legacy = legacy_expr.to_canonical_string(),
                        file.hedge = hedge_expr.to_canonical_string(),
                        "UV orchestrator expressions differ at the shared residue boundary"
                    );
                    return Err(eyre!(
                        "UV orchestrator compare mismatch at cut {} residue {:?}",
                        self.cut_index,
                        key
                    ));
                }
                Ok(Atom::Zero)
            })
            .wrap_err_with(|| {
                format!(
                    "while comparing UV orchestrator residue structure at cut {}",
                    self.cut_index
                )
            })?;

        Ok(())
    }
}

struct RenormalizationComparison<'a> {
    legacy: &'a RenormalizationPart,
    hedge: &'a RenormalizationPart,
}

impl RenormalizationComparison<'_> {
    fn compare(&self) -> Result<()> {
        if !ComparableExpr::new(&self.legacy.cooked_tensor()?)
            .equivalent_to(&ComparableExpr::new(&self.hedge.cooked_tensor()?))?
        {
            return Err(eyre!(
                "UV orchestrator compare mismatch in integrated renormalization part"
            ));
        }
        Ok(())
    }
}

struct ComparableExpr<'a> {
    tensor: &'a SymbolicTensor<IndexedStructure>,
}

impl<'a> ComparableExpr<'a> {
    fn new(tensor: &'a SymbolicTensor<IndexedStructure>) -> Self {
        Self { tensor }
    }

    /// Compose retained families through the raw residue shell. Only syntax
    /// without a retained owner is admitted; expanded numerator bodies keep
    /// their established interfaces and never pass through root inference.
    fn materialize(
        atom: AtomView<'_>,
        numerators: &[Arc<NumeratorDefinition>],
        cache: &mut BTreeMap<Atom, SymbolicTensor<IndexedStructure>>,
    ) -> Result<SymbolicTensor<IndexedStructure>> {
        let original = atom.to_owned();
        if let Some(value) = cache.get(&original) {
            return Ok(value.clone());
        }
        let family = symbol!("gammalooprs::uv::numerator_family");
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let value = if !atom.contains_symbol(family) {
            // This is the first typed boundary for the raw residue shell or
            // an actual argument supplied to a retained function.
            SymbolicTensor::infer_indexed(cooking.try_cook(atom)?)?
        } else {
            match atom {
                AtomView::Add(sum) => {
                    let mut terms = sum.iter();
                    let mut result = Self::materialize(
                        terms.next().expect("nonempty symbolic sum"),
                        numerators,
                        cache,
                    )?;
                    for term in terms {
                        result = result.try_add(&Self::materialize(term, numerators, cache)?)?;
                    }
                    result
                }
                AtomView::Mul(product) => {
                    let mut factors = product.iter();
                    let mut result = Self::materialize(
                        factors.next().expect("nonempty symbolic product"),
                        numerators,
                        cache,
                    )?;
                    for factor in factors {
                        result = result.multiply(Self::materialize(factor, numerators, cache)?)?;
                    }
                    result
                }
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    Self::materialize(base, numerators, cache)?
                        .pow(&Self::materialize(exponent, numerators, cache)?)?
                }
                AtomView::Fun(call) if call.get_symbol() == family => {
                    let mut entries = numerators.iter().filter(|entry| {
                        entry.tags.len() + entry.args.len() == call.get_nargs()
                            && call
                                .iter()
                                .zip(&entry.tags)
                                .all(|(arg, tag)| arg == tag.as_view())
                    });
                    let entry = entries
                        .next()
                        .ok_or_else(|| eyre!("unresolved retained numerator call {atom}"))?;
                    if entries.next().is_some() {
                        return Err(eyre!("ambiguous retained numerator call {atom}"));
                    }
                    let mut scalar_binding = true;
                    for argument in call.iter().skip(entry.tags.len()) {
                        let argument = Self::materialize(argument, numerators, cache)?;
                        let argument: SymbolicTensor<PartialStructure> = argument.into();
                        scalar_binding &=
                            argument.is_scalar() && argument.explicit_indices()?.next().is_none();
                    }
                    let preserves_ports =
                        entry.rhs.structure().logical_slots().iter().all(|slot| {
                            let slot = cooking.uncook(slot.to_atom().as_view());
                            atom.replace_multiple([entry.with_rhs(slot.clone()).replacement()])
                                == slot
                        });
                    let expression =
                        cooking.try_cook(atom.replace_multiple([entry.replacement()]).as_view())?;
                    if expression.contains_symbol(family) {
                        return Err(eyre!("unresolved or cyclic retained numerator family call"));
                    }
                    if scalar_binding && preserves_ports {
                        entry.rhs.with_materialized_expression(
                            "retained numerator binding",
                            expression,
                        )?
                    } else {
                        // Arbitrary actual arguments or index-valued formals
                        // are a user substitution boundary, not a built-in
                        // scalar binding with an established interface.
                        SymbolicTensor::infer_indexed(expression)?
                    }
                }
                _ => {
                    return Err(eyre!(
                        "retained numerator call occurs outside tensor arithmetic: {atom}"
                    ));
                }
            }
        };
        cache.insert(original, value.clone());
        Ok(value)
    }

    fn equivalent_to(&self, other: &Self) -> Result<bool> {
        let left = self.normalized()?;
        let right = other.normalized()?;

        // Separately scoped producers may label contracted indices differently.
        if left.collect_factors() == right.collect_factors() {
            return Ok(true);
        }

        Ok(left.canonize(Aind::Dummy)?.collect_factors()
            == right.canonize(Aind::Dummy)?.collect_factors())
    }

    fn normalized(&self) -> Result<Atom> {
        let tensor = self.tensor.map_representation_dimensions(|_, dimension| {
            dimension.replace(crate::utils::GS.dim).with(4)
        })?;
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let normalized = tensor
            .with_produced_expression(tensor.expression().replace(crate::utils::GS.dim).with(4))?
            .simplify_algebra(&idenso::tensor::AlgebraSettings {
                color: Some(Default::default()),
                ..Default::default()
            })?
            .contract(idenso::tensor::ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })?
            .to_dots()?;
        Ok(cooking.uncook(normalized.expression().as_view()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dot;
    use crate::graph::parse::IntoGraph;
    use crate::initialisation::test_initialise;
    use crate::utils::load_generic_model;
    use crate::uv::thermal_zero_mode::assign_zero_mode_hosts;
    use crate::uv::{
        ApproximationType, CTRenormalizationRule, RenormalizationPrescriptionSettings,
    };
    use idenso::{bis, gamma};
    use linnet::half_edge::involution::EdgeIndex;
    use linnet::half_edge::subgraph::SubSetLike;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::{chain, mink};
    use std::collections::BTreeSet;
    use symbolica::evaluate::InliningPolicy;
    use symbolica::{function, symbol};
    use three_dimensional_reps::MediumMode;

    use crate::integrands::process::param_builder::FnMapEntry;

    #[test]
    fn compare_canonicalizes_contracted_uv_indices() {
        crate::initialisation::test_initialise().unwrap();
        let spectator = symbolica::parse!("2*(compare_a+compare_b)*(compare_c+compare_d)");
        let expression = |topology| {
            let scope = symbol!(&format!("orchestrator_test::topology_{topology}"));
            let contracted = mink!(
                4,
                function!(
                    AbstractIndex::scope_symbol(),
                    Atom::var(scope),
                    Atom::from(Aind::Dummy(2))
                )
            );
            let fixed = mink!(4, Atom::from(Aind::Edge(2, 1)));
            let start = bis!(4, Atom::from(Aind::Hedge(0, 0)));
            let end = bis!(4, Atom::from(Aind::Hedge(1, 0)));
            let common = &spectator * Atom::var(symbol!("compare_common_factor"));
            let term = |index: Atom| {
                common.clone()
                    * chain!(start.clone(), end.clone(), gamma!(index.clone()))
                    * crate::utils::GS.emr_vec(EdgeIndex::from(0), index)
            };
            term(contracted) + term(fixed)
        };
        let legacy = expression(1);
        let hedge = expression(0);
        assert_ne!(legacy, hedge, "the source dummy-index charts must differ");
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let legacy =
            SymbolicTensor::infer_indexed(cooking.try_cook(legacy.as_view()).unwrap()).unwrap();
        let hedge =
            SymbolicTensor::infer_indexed(cooking.try_cook(hedge.as_view()).unwrap()).unwrap();
        let legacy = ComparableExpr::new(&legacy);
        let hedge = ComparableExpr::new(&hedge);

        // Shared tensor reduction now contracts these indices during normalization.
        assert_eq!(legacy.normalized().unwrap(), hedge.normalized().unwrap());
        for expression in [&legacy, &hedge] {
            let normalized = expression.normalized().unwrap();
            for factor in [
                symbolica::parse!("compare_a+compare_b"),
                symbolica::parse!("compare_c+compare_d"),
            ] {
                assert!(normalized.contains(&factor), "lost scalar factor {factor}");
            }
        }
        assert!(
            legacy
                .equivalent_to(&hedge)
                .expect("test expressions should canonicalize")
        );
    }

    #[test]
    fn compare_retains_family_and_renormalization_open_ports() -> Result<()> {
        test_initialise()?;
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let start = bis!(4, Atom::from(Aind::Hedge(0, 0)));
        let end = bis!(4, Atom::from(Aind::Hedge(1, 0)));
        // An integration's private contraction, owned by its producer scope.
        let index = mink!(
            4,
            function!(
                AbstractIndex::scope_symbol(),
                Atom::var(symbol!("orchestrator_test::retained_family_scope")),
                Atom::from(Aind::Dummy(2))
            )
        );
        let raw = chain!(start, end, gamma!(index.clone()))
            * crate::utils::GS.emr_vec(EdgeIndex::from(0), index);
        let parameter = symbol!("compare_retained_parameter");
        let source = SymbolicTensor::infer_indexed(
            cooking.try_cook((raw * Atom::var(parameter)).as_view())?,
        )?;
        let family = symbol!("gammalooprs::uv::numerator_family");
        let call = family.call_args([Atom::num(17), Atom::num(3)]);
        for source in [source.clone(), source.with_produced_expression(Atom::Zero)?] {
            let definition = Arc::new(FnMapEntry {
                lhs: family.call_args([Atom::num(17), Atom::var(parameter)]),
                rhs: source,
                tags: vec![Atom::num(17)],
                args: vec![parameter.into()],
                inlining: InliningPolicy::Always,
                is_alias: false,
            });
            let root = &call * symbolica::parse!("(compare_e+compare_f)*(compare_g+compare_h)");
            let value = ComparableExpr::materialize(
                root.as_view(),
                &[Arc::clone(&definition)],
                &mut BTreeMap::new(),
            )?;
            assert_eq!(value.structure(), definition.rhs.structure());
            assert_eq!(value.rank(), 2);
            let part = RenormalizationPart::legacy(
                cooking.uncook(value.expression().as_view()),
                value.structure().clone(),
            );
            let recovered = part.cooked_tensor()?;
            assert_eq!(recovered.structure(), value.structure());
            assert!(ComparableExpr::new(&recovered).equivalent_to(&ComparableExpr::new(&value))?);
        }
        Ok(())
    }

    #[test]
    fn integrated_soft_scheme_is_allowed_before_forest_generation() {
        test_initialise().unwrap();
        let model = load_generic_model("scalars");
        let graph: Graph = Graph::from_dot(
            include_str!("../../../../tests/resources/graphs/scalar/dod2_bubble.dot"),
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1, "one fixture graph expected");
            graphs.remove(0)
        })
        .unwrap();
        let settings = UVgenerationSettings {
            generate_integrated: true,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::IR,
                massive_power_divergent: ApproximationType::IR,
                massless_power_divergent: ApproximationType::IR,
                ..Default::default()
            },
            ..Default::default()
        };

        validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &MediumSettings::default(),
        )
        .expect("the shared integration path supports soft counterterms");
    }

    #[test]
    fn incompatible_selected_spinney_route_is_reported_with_context() {
        test_initialise().unwrap();
        let model = load_generic_model("scalars");
        let mut graph: Graph = Graph::from_dot(
            include_str!("../../../../tests/resources/graphs/scalar/dod2_bubble.dot"),
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1, "one fixture graph expected");
            graphs.remove(0)
        })
        .unwrap();
        let settings = UVgenerationSettings {
            generate_integrated: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::IR,
                massive_power_divergent: ApproximationType::IR,
                massless_power_divergent: ApproximationType::IR,
                ..Default::default()
            },
            ..Default::default()
        };
        let cuts = CutStructure::empty(&graph);
        let mut uncut = graph.full_filter();
        uncut.subtract_with(&graph.initial_state_cut.left);
        let component = graph
            .spinneys(&uncut)
            .into_iter()
            .find(|spinney| {
                !spinney.is_empty()
                    && graph.compute_dod(&spinney.filter) >= 0
                    && graph.underlying.connected_components(spinney).len() == 1
            })
            .expect("the DOD-2 bubble must contain a divergent connected component");
        let component_label = component.string_label();
        let dod = graph.compute_dod(&component.filter);
        assert_eq!(
            graph.approximation_scheme(&component.filter, &graph.model, &settings, dod),
            ApproximationType::IR
        );

        graph.loop_momentum_basis.loop_edges.clear();
        let error = validate_local_counterterm_schemes(
            &graph,
            &cuts,
            &settings,
            &MediumSettings::default(),
        )
        .expect_err("an incompatible selected component route must fail closed");
        let message = format!("{error:#}");
        assert!(
            message.contains(&format!("graph '{}'", graph.name)),
            "{message}"
        );
        assert!(message.contains("cut 0"), "{message}");
        assert!(message.contains(&component_label), "{message}");
        assert!(message.contains("scheme IR"), "{message}");
        assert!(message.contains(&format!("DOD {dod}")), "{message}");
        assert!(
            message.contains("no loop-momentum basis compatible with the parent basis"),
            "{message}"
        );
    }

    #[test]
    fn on_shell_scheme_rejects_nonfermionic_degree_before_forest_generation() {
        test_initialise().unwrap();
        let model = load_generic_model("scalars");
        let graph: Graph = Graph::from_dot(
            include_str!("../../../../tests/resources/graphs/scalar/dod2_bubble.dot"),
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1, "one fixture graph expected");
            graphs.remove(0)
        })
        .unwrap();
        let settings = UVgenerationSettings {
            generate_integrated: true,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::OS,
                massive_power_divergent: ApproximationType::OS,
                massless_power_divergent: ApproximationType::OS,
                ..Default::default()
            },
            ..Default::default()
        };

        let error = validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &MediumSettings::default(),
        )
        .expect_err("a quadratic scalar component cannot use the fermionic OS operator");
        let message = error.to_string();
        assert!(message.contains("on-shell/OS component"));
        assert!(message.contains("degree-one massive-fermion self-energy"));
    }

    #[test]
    fn on_shell_forest_dispatch_requires_certified_mixed_prescriptions() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        for source in [
            include_str!(
                "../../../../tests/resources/graphs/paper_appendix_b1_nested_gluon_self_energy.dot"
            ),
            include_str!(
                "../../../../tests/resources/graphs/local_nested_soft_top_self_energy.dot"
            ),
            include_str!(
                "../../../../tests/resources/graphs/local_soft_gluon_in_top_self_energy.dot"
            ),
            include_str!(
                "../../../../tests/resources/graphs/local_disjoint_os_top_self_energies.dot"
            ),
        ] {
            let graph: Graph = Graph::from_dot(source, &model).unwrap().remove(0);
            let baseline = UVgenerationSettings::default();
            let components = graph
                .classified_spinneys(
                    &graph.full_filter(),
                    &graph.model,
                    &baseline,
                    &graph.loop_momentum_basis,
                )
                .unwrap();
            let overrides = components
                .iter()
                .filter(|component| component.n_components() == 1 && component.dod > 0)
                .map(|component| {
                    CTRenormalizationRule::new(
                        graph.ct_identifier(component.filter(), &graph.model),
                        if component.dod == 1 {
                            ApproximationType::OS
                        } else {
                            ApproximationType::IR
                        },
                    )
                })
                .collect();
            let mut settings = UVgenerationSettings {
                generate_integrated: true,
                final_integrand: FinalIntegrandDimension::ThreeD,
                local_uv_cts_from_expanded_4d_integrands: true,
                renormalization_prescription: RenormalizationPrescriptionSettings {
                    overrides,
                    ..Default::default()
                },
                ..baseline
            };
            let selected = graph
                .classified_spinneys(
                    &graph.full_filter(),
                    &graph.model,
                    &settings,
                    &graph.loop_momentum_basis,
                )
                .unwrap();
            assert!(
                selected
                    .iter()
                    .any(|component| component.renormalization_scheme == ApproximationType::OS)
            );
            for projected in [true, false] {
                settings.local_uv_cts_from_expanded_4d_integrands = projected;
                validate_local_counterterm_schemes(
                    &graph,
                    &CutStructure::empty(&graph),
                    &settings,
                    &MediumSettings::default(),
                )
                .unwrap_or_else(|error| panic!("{}, projected={projected}: {error:#}", graph.name));
            }
        }
    }

    #[test]
    fn direct_on_shell_dispatch_limits_disjoint_os_history_only() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        let graph: Graph = Graph::from_dot(r#"digraph three_disjoint_os_components {
            num = "1/3*spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(0))),spenso::cof(3,gammalooprs::hedge(1)))"
            ext [style=invis]
            ext -> left_in:0 [id=0 particle=t]
            right_out:1 -> ext [id=1 particle=t]
            left_in:2 -> left_out:3 [id=2 particle=t lmb_id=0]
            left_in:4 -> left_out:5 [id=3 particle=g]
            left_out:6 -> middle_in:7 [id=4 particle=t]
            middle_in:8 -> middle_out:9 [id=5 particle=t lmb_id=1]
            middle_in:10 -> middle_out:11 [id=6 particle=g]
            middle_out:12 -> right_in:13 [id=7 particle=t]
            right_in:14 -> right_out:15 [id=8 particle=t lmb_id=2]
            right_in:16 -> right_out:17 [id=9 particle=g]
        }"#, &model).unwrap().remove(0);
        let mut settings = UVgenerationSettings {
            final_integrand: FinalIntegrandDimension::ThreeD,
            local_uv_cts_from_expanded_4d_integrands: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                overrides: vec![CTRenormalizationRule::new(
                    crate::uv::CTIdentifier::new(
                        [-6, 6].into_iter().collect(),
                        Some([6, 21].into_iter().collect()),
                    ),
                    ApproximationType::OS,
                )],
                ..Default::default()
            },
            ..Default::default()
        };
        let cuts = CutStructure::empty(&graph);
        let error = validate_local_counterterm_schemes(
            &graph,
            &cuts,
            &settings,
            &MediumSettings::default(),
        )
        .expect_err("three disjoint OS factors exceed the certified direct replay history");
        assert!(
            error
                .to_string()
                .contains("at most two disjoint OS components")
        );

        settings.local_uv_cts_from_expanded_4d_integrands = true;
        validate_local_counterterm_schemes(&graph, &cuts, &settings, &MediumSettings::default())
            .expect("the direct replay bound must not change projected dispatch");
        settings.local_uv_cts_from_expanded_4d_integrands = false;
        settings.renormalization_prescription.overrides.clear();
        validate_local_counterterm_schemes(&graph, &cuts, &settings, &MediumSettings::default())
            .expect("non-OS woods must retain their existing disjoint support");
    }

    #[test]
    fn fixed_frame_metadata_requires_a_generated_massive_os_component() -> Result<()> {
        test_initialise()?;
        let (graph, _, _) = crate::uv::approx::local_4d::on_shell_tests::fixture(false)?;
        let mut settings = UVgenerationSettings {
            on_shell_subtraction_velocity: ["5/4", "1/4", "1/2", "1/2"].map(str::to_owned),
            ..Default::default()
        };
        assert!(!validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &MediumSettings::default()
        )?);
        settings
            .renormalization_prescription
            .massive_power_divergent = ApproximationType::OS;
        assert!(validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &MediumSettings::default()
        )?);
        settings.subtract_uv = false;
        assert!(!validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &MediumSettings::default()
        )?);
        settings.subtract_uv = true;
        settings
            .renormalization_prescription
            .massless_power_divergent = ApproximationType::OS;
        let (massless, _, _) = crate::uv::approx::local_4d::on_shell_tests::fixture(true)?;
        assert!(!validate_local_counterterm_schemes(
            &massless,
            &CutStructure::empty(&massless),
            &settings,
            &MediumSettings::default()
        )?);
        Ok(())
    }

    #[test]
    fn fixed_frame_metadata_requires_massive_boundary_even_with_massive_internal_bubble()
    -> Result<()> {
        use crate::{
            model::{InputParamCard, ModelGammaLoopExt},
            uv::uv_graph::UVE,
        };

        test_initialise()?;
        let mut model = load_generic_model("sm");
        let mut parameters = InputParamCard::from_str(
            include_str!("../../../../assets/models/json/sm/restrict_light_quarks_massless.json")
                .to_owned(),
            "json",
        )?;
        model.simplify(&mut parameters)?;
        assert!(model.particle("d")?.is_massless(&model));
        let source = include_str!(
            "../../../../tests/resources/graphs/local_soft_gluon_in_top_self_energy.dot"
        );
        for (particle, expected_frame) in [("d", false), ("t", true)] {
            // Keep the closed top loop massive. Only the external quark and
            // the quark segment of its parent self-energy change flavor.
            let mut source = source.to_owned();
            for edge in [0, 1, 6] {
                let original = format!("[id={edge} particle=t]");
                assert_eq!(source.matches(&original).count(), 1);
                source = source.replace(&original, &format!("[id={edge} particle={particle}]"));
            }
            let mut graphs = Graph::from_dot(&source, &model)?;
            assert_eq!(graphs.len(), 1);
            let graph = graphs.remove(0);
            for edge in [3, 4] {
                assert!(
                    !graph[EdgeIndex(edge)].mass_atom(&graph.model).is_zero(),
                    "the internal top bubble remains massive"
                );
            }
            for edge in [0, 1, 6] {
                assert_eq!(
                    !graph[EdgeIndex(edge)].mass_atom(&graph.model).is_zero(),
                    expected_frame,
                    "only the parent's quark mass determines its fixed point"
                );
            }
            let baseline = UVgenerationSettings::default();
            let components = graph.classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &baseline,
                &graph.loop_momentum_basis,
            )?;
            let overrides = components
                .iter()
                .filter(|component| component.n_components() == 1 && component.dod > 0)
                .map(|component| {
                    CTRenormalizationRule::new(
                        graph.ct_identifier(component.filter(), &graph.model),
                        if component.dod == 1 {
                            ApproximationType::OS
                        } else {
                            ApproximationType::IR
                        },
                    )
                })
                .collect();
            let mut settings = UVgenerationSettings {
                on_shell_subtraction_velocity: ["5/4", "1/4", "1/2", "1/2"].map(str::to_owned),
                generate_integrated: true,
                final_integrand: FinalIntegrandDimension::ThreeD,
                renormalization_prescription: RenormalizationPrescriptionSettings {
                    overrides,
                    ..Default::default()
                },
                ..baseline
            };
            let selected = graph.classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )?;
            let parent = selected
                .iter()
                .find(|component| component.renormalization_scheme == ApproximationType::OS)
                .expect("the external quark self-energy is assigned OS");
            let child = selected
                .iter()
                .find(|component| component.renormalization_scheme == ApproximationType::IR)
                .expect("the massive quark-loop gluon self-energy is assigned IR");
            assert!(parent.filter().includes(child.filter()));
            assert_ne!(parent.filter(), child.filter());
            assert_eq!(
                graph.has_massive_boundary_external(parent.filter(), &graph.model),
                expected_frame
            );
            for projected in [false, true] {
                settings.local_uv_cts_from_expanded_4d_integrands = projected;
                assert_eq!(
                    validate_local_counterterm_schemes(
                        &graph,
                        &CutStructure::empty(&graph),
                        &settings,
                        &MediumSettings::default(),
                    )?,
                    expected_frame,
                    "particle={particle}, projected={projected}: internal masses do not define the OS frame"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn integrated_on_shell_self_energy_accepts_all_three_d_routes() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        let mut graphs = Graph::from_dot(
            include_str!("../../../../tests/resources/graphs/local_os_top_self_energy.dot"),
            &model,
        )
        .unwrap();
        assert_eq!(graphs.len(), 1);
        let graph = graphs.remove(0);
        let mut settings = UVgenerationSettings {
            generate_integrated: true,
            final_integrand: FinalIntegrandDimension::ThreeD,
            local_uv_cts_from_expanded_4d_integrands: true,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                massive_power_divergent: ApproximationType::OS,
                ..Default::default()
            },
            ..Default::default()
        };
        let components = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        assert!(components.iter().any(|component| {
            component.renormalization_scheme == ApproximationType::OS
                && component.n_components() == 1
        }));
        validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &MediumSettings::default(),
        )
        .expect("the primitive OS self-energy has an explicit vacuum integration policy");
        settings.local_uv_cts_from_expanded_4d_integrands = false;
        validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &MediumSettings::default(),
        )
        .expect("the complete primitive OS component has validated direct 3D operators");
        settings.final_integrand = FinalIntegrandDimension::FourD;
        validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &MediumSettings::default(),
        )
        .expect("symbolic 4D construction does not require a 3D projection route");
    }

    #[test]
    fn direct_on_shell_dispatch_rejects_disjoint_multiloop_component() {
        test_initialise().unwrap();
        // Insert a primitive quark self-energy into the left bubble of the
        // existing disjoint pair. Each component is supported separately,
        // but their product exceeds the primitive disjoint replay history.
        let graph: Graph = Graph::from_dot(r#"digraph disjoint_nested_os_components {
            num = "1/3*spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(0))),spenso::cof(3,gammalooprs::hedge(1)))"
            ext [style=invis]
            ext -> left_in:0 [id=0 particle=t]
            right_out:1 -> ext [id=1 particle=t]
            left_in:2 -> child_in:3 [id=2 particle=t lmb_id=0]
            child_in:4 -> child_out:5 [id=3 particle=t lmb_id=1]
            child_in:6 -> child_out:7 [id=4 particle=g]
            child_out:8 -> left_out:9 [id=5 particle=t]
            left_in:10 -> left_out:11 [id=6 particle=g]
            left_out:12 -> right_in:13 [id=7 particle=t]
            right_in:14 -> right_out:15 [id=8 particle=t lmb_id=2]
            right_in:16 -> right_out:17 [id=9 particle=g]
        }"#, &load_generic_model("sm")).unwrap().remove(0);
        let mut settings = UVgenerationSettings {
            generate_integrated: true,
            final_integrand: FinalIntegrandDimension::ThreeD,
            local_uv_cts_from_expanded_4d_integrands: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                massive_power_divergent: ApproximationType::OS,
                ..Default::default()
            },
            ..Default::default()
        };
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        let parent = classified
            .iter()
            .find(|node| node.n_components() == 1 && graph.n_loops(node.filter()) == 2)
            .expect("the left bubble is a proper two-loop component");
        let children = classified
            .iter()
            .filter(|node| {
                node.n_components() == 1
                    && node.filter() != parent.filter()
                    && parent.filter().includes(node.filter())
            })
            .collect::<Vec<_>>();
        assert_eq!(children.len(), 1);
        assert_eq!(graph.n_loops(children[0].filter()), 1);
        assert_eq!(children[0].renormalization_scheme, ApproximationType::OS);
        let sibling = classified
            .iter()
            .find(|node| node.n_components() == 1 && !parent.filter().intersects(node.filter()))
            .expect("the right bubble is independent of the nested left component");
        assert_eq!(graph.n_loops(sibling.filter()), 1);
        assert_eq!(parent.renormalization_scheme, ApproximationType::OS);
        assert_eq!(sibling.renormalization_scheme, ApproximationType::OS);
        assert!(classified.iter().any(|node| {
            node.n_components() == 2 && node.filter() == &parent.filter().union(sibling.filter())
        }));
        let cuts = CutStructure::empty(&graph);
        let error = validate_local_counterterm_schemes(
            &graph,
            &cuts,
            &settings,
            &MediumSettings::default(),
        )
        .expect_err("a disjoint multiloop OS factor needs its own replay certificate");
        assert!(
            error
                .to_string()
                .contains("disjoint on-shell/OS replay requires primitive one-loop components")
        );
        settings.local_uv_cts_from_expanded_4d_integrands = true;
        validate_local_counterterm_schemes(&graph, &cuts, &settings, &MediumSettings::default())
            .expect("the direct replay restriction must not change projected dispatch");
    }

    #[test]
    fn direct_on_shell_dispatch_accepts_only_certified_proper_two_loop_history() {
        test_initialise().unwrap();
        let (graph, _, _, _) =
            crate::uv::approx::local_4d::on_shell_forest_tests::three_loop_quark_fixture().unwrap();
        let baseline = UVgenerationSettings {
            generate_integrated: true,
            final_integrand: FinalIntegrandDimension::ThreeD,
            local_uv_cts_from_expanded_4d_integrands: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                massive_power_divergent: ApproximationType::OS,
                ..Default::default()
            },
            ..Default::default()
        };
        let cuts = CutStructure::empty(&graph);
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &baseline,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        let parent = classified
            .iter()
            .find(|node| node.n_components() == 1 && graph.n_loops(node.filter()) == 2)
            .expect("the real three-loop graph has a proper two-loop component");
        let children = classified
            .iter()
            .filter(|node| {
                node.n_components() == 1
                    && node.filter() != parent.filter()
                    && parent.filter().includes(node.filter())
            })
            .collect::<Vec<_>>();
        assert_eq!(children.len(), 1);
        assert_eq!(graph.n_loops(children[0].filter()), 1);
        assert_eq!(children[0].renormalization_scheme, ApproximationType::OS);
        validate_local_counterterm_schemes(&graph, &cuts, &baseline, &MediumSettings::default())
            .expect(
                "bare, completed and finite proper OS sources are certified in both direct routes",
            );

        // CT identifiers contain particle sets, not multiplicities. Give the
        // actual innermost loop a photon so its prescription can be selected
        // independently while the two quark parents still contain gluons.
        let negative_source = include_str!(
            "../../../../tests/resources/graphs/local_os_three_loop_top_self_energy.dot"
        )
        .replace("[id=5 particle=g]", "[id=5 particle=a]");
        let graph: Graph = Graph::from_dot(&negative_source, &load_generic_model("sm"))
            .unwrap()
            .remove(0);
        let cuts = CutStructure::empty(&graph);
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &baseline,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        let child = classified
            .iter()
            .find(|node| node.n_components() == 1 && graph.n_loops(node.filter()) == 1)
            .expect("the photon child is independently classifiable");
        let parent = classified
            .iter()
            .find(|node| node.n_components() == 1 && graph.n_loops(node.filter()) == 2)
            .expect("the proper parent still has two loops");
        assert_ne!(
            graph.ct_identifier(child.filter(), &graph.model),
            graph.ct_identifier(parent.filter(), &graph.model)
        );
        let mut settings = baseline.clone();
        settings.renormalization_prescription.overrides = vec![CTRenormalizationRule::new(
            graph.ct_identifier(child.filter(), &graph.model),
            ApproximationType::IR,
        )];
        let selected = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        assert!(selected.iter().any(|node| node.filter() == child.filter()
            && node.renormalization_scheme == ApproximationType::IR));
        assert!(selected.iter().any(|node| node.filter() == parent.filter()
            && node.renormalization_scheme == ApproximationType::OS));
        let error = validate_local_counterterm_schemes(
            &graph,
            &cuts,
            &settings,
            &MediumSettings::default(),
        )
        .expect_err("a proper IR prefix is outside the certified direct history");
        assert!(error.to_string().contains("one primitive OS child"));
        settings.local_uv_cts_from_expanded_4d_integrands = true;
        validate_local_counterterm_schemes(&graph, &cuts, &settings, &MediumSettings::default())
            .expect("the direct history limit does not restrict the projected route");
        settings.local_uv_cts_from_expanded_4d_integrands = false;
        settings.renormalization_prescription.overrides = vec![CTRenormalizationRule::new(
            graph.ct_identifier(child.filter(), &graph.model),
            ApproximationType::MUV,
        )];
        let error = validate_local_counterterm_schemes(
            &graph,
            &cuts,
            &settings,
            &MediumSettings::default(),
        )
        .expect_err("the existing mixed MUV/OS scheme guard must still run first");
        assert!(
            error
                .to_string()
                .contains("unsupported nested or disconnected scheme policy")
        );
    }

    #[test]
    fn direct_on_shell_dispatch_rejects_multiple_proper_os_descendants() {
        test_initialise().unwrap();
        let graph: Graph = Graph::from_dot(r#"digraph uncertified_proper_os_history {
            num = "1/3*spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(0))),spenso::cof(3,gammalooprs::hedge(1)))"
            ext [style=invis]
            ext -> v1:0 [id=0 particle=t]
            v8:1 -> ext [id=1 particle=t]
            v1:2 -> v2:3 [id=2 particle=t lmb_id=0]
            v2:4 -> v3:5 [id=3 particle=t lmb_id=1]
            v3:6 -> v4:7 [id=4 particle=t lmb_id=2]
            v4:8 -> v5:9 [id=5 particle=t lmb_id=3]
            v4:10 -> v5:11 [id=6 particle=g]
            v5:12 -> v6:13 [id=7 particle=t]
            v3:14 -> v6:15 [id=8 particle=g]
            v6:16 -> v7:17 [id=9 particle=t]
            v2:18 -> v7:19 [id=10 particle=g]
            v7:20 -> v8:21 [id=11 particle=t]
            v1:22 -> v8:23 [id=12 particle=g]
        }"#, &load_generic_model("sm")).unwrap().remove(0);
        let mut settings = UVgenerationSettings {
            generate_integrated: false,
            final_integrand: FinalIntegrandDimension::ThreeD,
            local_uv_cts_from_expanded_4d_integrands: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                massive_power_divergent: ApproximationType::OS,
                ..Default::default()
            },
            ..Default::default()
        };
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        let parent = classified
            .iter()
            .find(|node| node.n_components() == 1 && graph.n_loops(node.filter()) == 3)
            .expect("the graph has a proper component with two nested descendants");
        assert_eq!(
            classified
                .iter()
                .filter(|node| {
                    node.n_components() == 1
                        && node.filter() != parent.filter()
                        && parent.filter().includes(node.filter())
                })
                .count(),
            2
        );
        let cuts = CutStructure::empty(&graph);
        let error = validate_local_counterterm_schemes(
            &graph,
            &cuts,
            &settings,
            &MediumSettings::default(),
        )
        .expect_err("multiple proper prefix steps need their own direct source certificate");
        assert!(error.to_string().contains("one primitive OS child"));
        settings.local_uv_cts_from_expanded_4d_integrands = true;
        validate_local_counterterm_schemes(&graph, &cuts, &settings, &MediumSettings::default())
            .expect("the projected route retains its existing forest support");
    }

    #[test]
    fn vacuum_subtraction_restricts_full_observable_in_scheme_validation() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        let graph: Graph =
            include_str!("../../../../tests/resources/graphs/sunrise_qcd_vacuum.dot")
                .into_graph(&model)
                .unwrap();
        let child = graph
            .get_edge_subgraph(EdgeIndex(0))
            .union(&graph.get_edge_subgraph(EdgeIndex(1)));
        let settings = UVgenerationSettings {
            generate_integrated: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                overrides: vec![CTRenormalizationRule::new(
                    graph.ct_identifier(&child, &graph.model),
                    ApproximationType::IR,
                )],
                ..Default::default()
            },
            ..Default::default()
        };
        let spinneys = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        assert!(
            spinneys.iter().any(|spinney| {
                spinney.filter() == &child
                    && spinney.dod > 0
                    && spinney.renormalization_scheme == ApproximationType::IR
            }),
            "the quark bubble must select a positive-degree IR gluon self-energy"
        );
        assert!(
            spinneys.iter().any(|spinney| {
                spinney.filter() == &graph.full_filter()
                    && spinney.dod > 0
                    && spinney.renormalization_scheme == ApproximationType::MUV
            }),
            "the unsubtracted full observable must retain its MUV prescription"
        );
        let cuts = CutStructure::empty(&graph);
        let mut medium = MediumSettings {
            mode: MediumMode::ZeroTemperatureEquilibrium,
            vacuum_subtraction: false,
            ..Default::default()
        };
        let error = validate_local_counterterm_schemes(&graph, &cuts, &settings, &medium)
            .expect_err("the retained full-graph MUV parent must reject its IR child");
        assert!(error.to_string().contains("positive-degree MUV component"));

        medium.vacuum_subtraction = true;
        validate_local_counterterm_schemes(&graph, &cuts, &settings, &medium)
            .expect("the omitted full-observable counterterm must not constrain its IR child");

        // At finite temperature the quark bubble hosts no zero-mode region:
        // its soft gluon has the static degree +1. It becomes a plain U, which
        // the finite-temperature full-graph U may contain.
        medium = MediumSettings {
            mode: MediumMode::ThermodynamicEquilibrium,
            vacuum_subtraction: false,
            ..Default::default()
        };
        validate_local_counterterm_schemes(&graph, &cuts, &settings, &medium)
            .expect("a finite-temperature U parent must accept the demoted quark bubble");
        medium.vacuum_subtraction = true;
        validate_local_counterterm_schemes(&graph, &cuts, &settings, &medium)
            .expect("vacuum subtraction must accept the demoted quark bubble");
        let restricted = |mut spinneys: Vec<Spinney>, settings: &UVgenerationSettings| {
            assign_zero_mode_hosts(
                &graph,
                &graph.full_filter(),
                &mut spinneys,
                settings,
                &medium,
                &cuts,
            )
            .unwrap();
            graph
                .restrict_full_observable_spinney(&mut spinneys, &medium)
                .unwrap();
            spinneys
        };
        let retained = restricted(spinneys.clone(), &settings);
        assert!(
            retained
                .iter()
                .all(|spinney| spinney.thermal_zero_mode().is_none())
        );
        assert!(
            retained.iter().any(|spinney| {
                spinney.filter() == &child
                    && spinney.renormalization_scheme == ApproximationType::MUV
            }),
            "the quark bubble without a zero-mode region must become a plain U"
        );
        assert!(
            retained
                .iter()
                .all(|spinney| spinney.filter() != &graph.full_filter()),
            "without a zero-mode host, vacuum subtraction must omit the full-graph U"
        );

        // A full graph classified IR has no soft set, so it is demoted as well,
        // and omitted without a host.
        let full_ir_settings = UVgenerationSettings {
            renormalization_prescription: RenormalizationPrescriptionSettings {
                overrides: vec![
                    CTRenormalizationRule::new(
                        graph.ct_identifier(&child, &graph.model),
                        ApproximationType::IR,
                    ),
                    CTRenormalizationRule::new(
                        graph.ct_identifier(&graph.full_filter(), &graph.model),
                        ApproximationType::IR,
                    ),
                ],
                ..Default::default()
            },
            ..settings.clone()
        };
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &full_ir_settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        assert!(classified.iter().any(|spinney| {
            spinney.filter() == &graph.full_filter()
                && spinney.renormalization_scheme == ApproximationType::IR
        }));
        let retained = restricted(classified, &full_ir_settings);
        assert!(retained.iter().all(|spinney| spinney.renormalization_scheme
            == ApproximationType::MUV
            && spinney.filter() != &graph.full_filter()));

        // Without a soft component, or on a route that does not freeze soft
        // branches, the full-graph counterterm is omitted as before.
        let ordinary_settings = UVgenerationSettings {
            generate_integrated: false,
            ..Default::default()
        };
        let mut retained = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &ordinary_settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        graph
            .restrict_full_observable_spinney(&mut retained, &medium)
            .unwrap();
        assert!(
            retained
                .iter()
                .all(|spinney| spinney.filter() != &graph.full_filter())
        );
        let legacy_settings = UVgenerationSettings {
            orchestrator: UVOrchestrator::LegacyDagForest,
            ..settings.clone()
        };
        let mut retained = spinneys;
        graph
            .restrict_full_observable_spinney(&mut retained, &medium)
            .unwrap();
        assert!(
            retained
                .iter()
                .all(|spinney| spinney.filter() != &graph.full_filter())
        );
        // Only the direct local-3D hedge-poset route has frozen soft branches.
        medium.vacuum_subtraction = false;
        let error = validate_local_counterterm_schemes(&graph, &cuts, &legacy_settings, &medium)
            .expect_err("the legacy forest has no frozen soft branch");
        let message = error.to_string();
        assert!(
            message.contains("thermal soft counterterm component"),
            "{message}"
        );
        assert!(message.contains("uv.orchestrator=hedge_poset"), "{message}");

        // With integrated counterterms the route freezes soft branches too, so
        // the host policy demotes the quark bubble to a plain U.
        let integrated_settings = UVgenerationSettings {
            generate_integrated: true,
            ..settings
        };
        validate_local_counterterm_schemes(&graph, &cuts, &integrated_settings, &medium)
            .expect("integrated counterterms must accept the demoted quark bubble");
        let mut demoted = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &integrated_settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        assign_zero_mode_hosts(
            &graph,
            &graph.full_filter(),
            &mut demoted,
            &integrated_settings,
            &medium,
            &cuts,
        )
        .unwrap();
        assert!(
            demoted.iter().any(|spinney| {
                spinney.filter() == &child
                    && spinney.renormalization_scheme == ApproximationType::MUV
            }),
            "integrated counterterms must demote the quark bubble without a zero-mode region"
        );
    }

    #[test]
    fn soft_child_rejects_retained_positive_degree_muv_parent() {
        test_initialise().unwrap();
        let graph: Graph = dot!(digraph nested_positive_degree_hu { graph [projector=1]
                edge [particle=scalar_1 num=1]
                node [num=1]
                ext [style=invis]
                ext -> v1:0 [id=0]
                v4:1 -> ext [id=1]
                v1 -> v2 [id=2 lmb_id=1 num="Q(2,spenso::cind(0))^2"]
                v2 -> v3 [id=3 particle=scalar_2 lmb_id=0 num="Q(3,spenso::cind(0))"]
                v2 -> v3 [id=4 particle=scalar_2]
                v3 -> v4 [id=5]
                v1 -> v4 [id=6]
                v4 -> v5 [id=7]
                v5 -> v5 [id=8 lmb_id=2]
            }, "scalars")
        .unwrap();
        let baseline = UVgenerationSettings {
            generate_integrated: false,
            ..Default::default()
        };
        let spinneys = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &baseline,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        let (child, parent) = spinneys
            .iter()
            .find_map(|child| {
                if child.n_components() == 1 && child.dod > 0 {
                    spinneys
                        .iter()
                        .find(|parent| {
                            parent.n_components() == 1
                                && parent.dod > 0
                                && parent.filter() != child.filter()
                                && parent.filter().includes(child.filter())
                        })
                        .map(|parent| (child, parent))
                } else {
                    None
                }
            })
            .expect("the fixture must contain a positive-degree child and parent");
        assert_ne!(
            graph.ct_identifier(child.filter(), &graph.model),
            graph.ct_identifier(parent.filter(), &graph.model),
            "the fixture must allow the child and parent schemes to be selected independently"
        );
        let settings = UVgenerationSettings {
            generate_integrated: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                overrides: vec![CTRenormalizationRule::new(
                    graph.ct_identifier(child.filter(), &graph.model),
                    ApproximationType::IR,
                )],
                ..Default::default()
            },
            ..Default::default()
        };
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        assert!(classified.iter().any(|spinney| {
            spinney.filter() == child.filter()
                && spinney.renormalization_scheme == ApproximationType::IR
        }));
        assert!(classified.iter().any(|spinney| {
            spinney.filter() == parent.filter()
                && spinney.renormalization_scheme == ApproximationType::MUV
        }));
        // Appendix B.15--B.16 needs the parent's S-US branch to cancel the
        // reduced-cograph limit of the finite child refinement. A positive-
        // degree ordinary parent has no such branch in the local-only phase.
        let error = validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &MediumSettings::default(),
        )
        .expect_err("a positive-degree U parent over an H child must be rejected");
        let message = error.to_string();
        assert!(
            message.contains("positive-degree MUV component"),
            "{message}"
        );
        assert!(
            message.contains("deferred finite scheme-change/integrated policy"),
            "{message}"
        );

        // The bridged spectator loop makes this parent a proper component of
        // the full observable, so vacuum subtraction must preserve its guard.
        let mut medium = MediumSettings {
            mode: MediumMode::ZeroTemperatureEquilibrium,
            vacuum_subtraction: true,
            ..Default::default()
        };
        let mut retained = classified;
        graph
            .restrict_full_observable_spinney(&mut retained, &medium)
            .unwrap();
        assert!(
            retained
                .iter()
                .any(|spinney| spinney.filter() == parent.filter())
        );
        let error = validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &medium,
        )
        .expect_err("a retained positive-degree MUV parent must still reject its IR child");
        assert!(error.to_string().contains("positive-degree MUV component"));

        // At finite temperature the child hosts no zero-mode region, since its
        // soft lines are massive, and becomes a plain U inside the parent.
        medium.mode = MediumMode::ThermodynamicEquilibrium;
        validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &medium,
        )
        .expect("a finite-temperature U parent must accept its demoted child");
    }

    #[test]
    fn soft_and_pole_part_components_cannot_share_a_wood() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        let graph: Graph = Graph::from_dot(
            include_str!("../../../../tests/resources/graphs/dgse.dot"),
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1, "one fixture graph expected");
            graphs.remove(0)
        })
        .unwrap();
        let identifiers = graph
            .spinneys(&graph.full_filter())
            .into_iter()
            .filter(|spinney| {
                graph.compute_dod(&spinney.filter) >= 0
                    && graph.underlying.connected_components(spinney).len() == 1
            })
            .map(|spinney| graph.ct_identifier(&spinney.filter, &graph.model))
            .collect::<BTreeSet<_>>();
        assert!(
            identifiers.len() >= 2,
            "DGSE must expose two distinct connected counterterm identifiers"
        );
        let mut identifiers = identifiers.into_iter();
        let soft = identifiers.next().unwrap();
        let pole = identifiers.next().unwrap();
        let settings = UVgenerationSettings {
            generate_integrated: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::Unsubtracted,
                massive_power_divergent: ApproximationType::Unsubtracted,
                massless_power_divergent: ApproximationType::Unsubtracted,
                overrides: vec![
                    CTRenormalizationRule::new(soft, ApproximationType::IR),
                    CTRenormalizationRule::new(pole, ApproximationType::PolePart),
                ],
            },
            ..Default::default()
        };

        let error = validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &MediumSettings::default(),
        )
        .expect_err("soft and pole-part components must not share a phase-1 wood");
        assert!(error.to_string().contains("cannot be combined"));
    }

    #[test]
    fn disjoint_soft_and_pole_part_components_cannot_share_a_wood() {
        test_initialise().unwrap();
        let graph: Graph = Graph::from_dot(
            stringify!(digraph asymmetric_scalar_spectacles {
                num = "-1𝑖/2"
                node [num = "1"]
                edge [particle = scalar_1]

                ext [style = invis]
                ext -> a:0 [id = 5]
                d:1 -> ext [id = 6]
                a -> b [
                    id = 0
                    num = "Q(0,spenso::cind(1))^2+Q(0,spenso::cind(2))^2+Q(0,spenso::cind(3))^2"
                ]
                a -> b [id = 1]
                b -> c [id = 2 particle = scalar_0]
                c -> d [
                    id = 3
                    particle = scalar_2
                    num = "Q(3,spenso::cind(1))^2+Q(3,spenso::cind(2))^2+Q(3,spenso::cind(3))^2"
                ]
                c -> d [id = 4 particle = scalar_2]
            }),
            &crate::utils::load_generic_model("scalars"),
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1, "one fixture graph expected");
            graphs.remove(0)
        })
        .unwrap();
        let edge_ids = |filter: &linnet::half_edge::subgraph::SuBitGraph| {
            filter
                .included_iter()
                .map(|hedge| graph.underlying[&hedge].0)
                .collect::<BTreeSet<_>>()
        };
        let union = graph
            .spinneys(&graph.full_filter())
            .into_iter()
            .find(|spinney| graph.underlying.connected_components(spinney).len() == 2)
            .expect("the asymmetric spectacles fixture must contain one disconnected spinney");
        assert_eq!(edge_ids(&union.filter), BTreeSet::from([0, 1, 3, 4]));

        let mut components = graph
            .underlying
            .connected_components(&union)
            .into_iter()
            .map(|component| (edge_ids(&component), component))
            .collect::<Vec<_>>();
        components.sort_by_key(|(edges, _)| edges.clone());
        assert_eq!(components.len(), 2);
        assert_eq!(components[0].0, BTreeSet::from([0, 1]));
        assert_eq!(components[1].0, BTreeSet::from([3, 4]));
        let left = &components[0].1;
        let right = &components[1].1;
        assert!(
            !left.intersects(right),
            "the selected components must exercise the disjoint-union validator branch"
        );
        assert_eq!(union.filter, left.union(right));

        let left_identifier = graph.ct_identifier(left, &graph.model);
        let right_identifier = graph.ct_identifier(right, &graph.model);
        assert_ne!(
            left_identifier, right_identifier,
            "different internal scalar species must make the two component rules independent"
        );
        let settings = UVgenerationSettings {
            generate_integrated: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::Unsubtracted,
                massive_power_divergent: ApproximationType::Unsubtracted,
                massless_power_divergent: ApproximationType::Unsubtracted,
                overrides: vec![
                    CTRenormalizationRule::new(left_identifier, ApproximationType::IR),
                    CTRenormalizationRule::new(right_identifier, ApproximationType::PolePart),
                ],
            },
            ..Default::default()
        };
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        assert_eq!(
            classified.len(),
            3,
            "both connected factors and their retained disconnected union must be classified"
        );
        let selected_left = classified
            .iter()
            .find(|spinney| spinney.filter() == left)
            .expect("the left spectacles component must remain selected");
        let selected_right = classified
            .iter()
            .find(|spinney| spinney.filter() == right)
            .expect("the right spectacles component must remain selected");
        let selected_union = classified
            .iter()
            .find(|spinney| spinney.filter() == &union.filter)
            .expect("the disconnected union must remain selected when both factors are selected");
        assert_eq!(selected_left.renormalization_scheme, ApproximationType::IR);
        assert_eq!(
            selected_right.renormalization_scheme,
            ApproximationType::PolePart
        );
        assert_eq!(
            selected_union.renormalization_scheme,
            ApproximationType::MUV,
            "the disconnected union must retain only its neutral aggregate scheme"
        );

        let error = validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings,
            &MediumSettings::default(),
        )
        .expect_err("disjoint soft and pole-part factors must not share a phase-1 wood");
        let message = format!("{error:#}");
        assert!(
            message.contains("local soft/IR and PolePart counterterms")
                && message.contains("cannot be combined in one UV wood")
                && message.contains("scheme-specific integrated policy"),
            "the disjoint-union rejection lacks scheme-policy context: {message}"
        );
    }
}
