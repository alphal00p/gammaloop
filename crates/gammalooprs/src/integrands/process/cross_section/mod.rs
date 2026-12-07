use crate::{
    DependentMomentaConstructor, GammaLoopContext, GammaLoopContextContainer,
    cff::{
        CutCFFIndex,
        esurface::{Esurface, EsurfaceRay},
        expression::OrientationID,
        hsurface::HsurfaceID,
        orientations::GraphOrientation,
        surface::HybridSurfaceID,
    },
    graph::{
        ExternalConnection, FeynmanGraph, FinalizedCut, Graph, GraphGroup, GroupId, LmbIndex,
        LoopMomentumBasis, parse::complete_group_parsing,
    },
    integrands::{
        HasIntegrand,
        evaluation::{EvaluationMetaData, EvaluationResult, GraphEvaluationResult},
        process::{
            GraphTermEvaluationContext, ParamBuilder, SamplingChannelBridge,
            SamplingChannelCompileContext, SamplingChannelId, SamplingCutSide,
            SharedEnergyJointMap,
            evaluators::{
                ActiveF64Backend, EvaluatorMethod, EvaluatorStack, GenericEvaluator, InputParams,
                SingleOrAllOrientations, evaluate_evaluator_single,
            },
            graph_to_group_id_for_group_structure,
            param_builder::LUParams,
            prepare_buffered_event,
            sampling::context::{SamplingLUHostPlan, SamplingMapContext},
            sampling::maps::{
                ImplicitSurfaceRadialMap, SamplingEvaluationError, SamplingMapAffine,
                SamplingMapComposition, SamplingMapEmbedding,
            },
            sampling::selection::{CompiledSamplingMap, SamplingCatalogueEntry},
            threshold_multiplier::{
                ThresholdMultiplierEvaluatorCollection, ThresholdMultiplierExpression,
                ThresholdMultiplierLayout,
            },
        },
    },
    model::{Model, ParticleIdGammaLoopExt},
    momentum::{
        FourMomentum, Rotatable, Rotation, RotationMethod, ThreeMomentum,
        sample::{
            ExternalFourMomenta, ExternalIndex, LoopIndex, LoopMomenta, MomentumSample, Subspace,
            SubspaceData,
        },
    },
    observables::{
        AdditionalWeightKey, EventProcessingRuntime, GenericEvent, GenericEventGroup,
        GenericThresholdCountertermEventInfo, ObservablePartitionKey,
    },
    processes::{
        self, CrossSectionGraph, CutGroupData, CutGroupId, CutId,
        CutThresholdCountertermAssociations, GraphGenerationStats, GraphGroupSelectionPlan,
        IteratedCtCollection, LUCounterTermData, LUThresholdHelperOutputs,
        ThresholdCountertermMetadataRegistry, ThresholdCountertermVariantId,
        ThresholdCountertermVariantStatus, TopologicalThresholdId,
    },
    settings::{
        GlobalSettings, RuntimeSettings,
        global::{CompilationOptionsSnapshot, FrozenCompilationMode, RepresentationMode},
        runtime::{IntegralUnit, ObservableSectorLocalization, ParameterizationSettings},
    },
    subtraction::{
        generate_rstar_t_dependence_evaluator,
        lu_counterterm::{
            LUCTKinematicPoint, LUCounterTerm, LUCounterTermEvaluators, LUCountertermEvaluation,
            LUSharedOverlaps, LUThresholdHelperEvaluators, LUVariantSubspaces,
            ThresholdCountertermWeights, dual_or_not_real_to_complex, multiply_dual_or_not_complex,
        },
        observable_sector::{
            CutGroupThresholds, CutMask, EsurfaceValues, FamilyCutId, ObservableSectorGraph,
            ObservableSectorRuntime, ObservableSectorSetupError, ProjectedSectorWeights,
            ResidueSector, SampleSectorWeights,
        },
    },
    utils::{
        ArbPrec, F, FloatLike, RuntimeCache, h, h_dual,
        hyperdual_utils::{
            DualOrNot, extract_t_derivatives, extract_t_derivatives_complex,
            shape_from_cut_cff_index, simple_n_deriv_shape,
        },
        newton_solver::{NewtonIterationResult, RadialRootDiagnostics, RadialRootIdentity},
        serde_utils::SmartSerde,
    },
};
use bincode::Encode;
use bincode_trait_derive::Decode;
use color_eyre::{Result, owo_colors::OwoColorize};
use eyre::Context;
use eyre::eyre;
use std::{
    collections::{BTreeMap, BTreeSet, HashSet},
    sync::Arc,
    time::Instant,
};

use itertools::Itertools;
use linnet::half_edge::{
    involution::{EdgeIndex, EdgeVec, Flow, HedgePair, Orientation},
    subgraph::{ModifySubSet, SubSetLike, subset::SubSet},
};
use rayon::{
    ThreadPool,
    iter::{IntoParallelRefMutIterator, ParallelIterator},
};
use spenso::algebra::complex::Complex;
use std::{
    fs::{self},
    path::Path,
    vec,
};
use symbolica::{
    domains::{dual::HyperDual, float::SingleFloat},
    numerical_integration::{Grid, Sample},
};
use tracing::{debug, warn};
use typed_index_collections::{TiSlice, TiVec, ti_vec};

use super::{
    GraphTerm, LmbMultiChannelingSetup, ProcessIntegrandImpl, create_grid, evaluate_sample,
    filtered_orientation_count, format_orientation_label, format_sampling_channel_label,
    histogram_process_info_for_integrand, resolve_visible_orientation_id,
    validate_group_orientation_catalogs, validate_process_runtime_settings,
};

pub mod export;
pub mod load;
#[cfg(test)]
mod observable_sector_tests;
#[cfg(test)]
mod sampling_state_tests;

#[allow(clippy::excessive_precision)]
const PICOBARN_CONVERSION: F<f64> = F(3.89379372171859372125651613062e8);

pub(super) fn barn_conversion_factor<T: FloatLike>(unit: IntegralUnit, one: F<T>) -> F<T> {
    let Some(relative_to_picobarn) = unit.relative_to_picobarn_factor(&one) else {
        return one.one();
    };

    F::from_ff64(PICOBARN_CONVERSION) * relative_to_picobarn
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct CrossSectionIntegrand {
    pub settings: RuntimeSettings,
    pub data: CrossSectionIntegrandData,
    pub(crate) event_processing_runtime: RuntimeCache<EventProcessingRuntime>,
    pub(crate) active_f64_backend: RuntimeCache<ActiveF64Backend>,
}
#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct CrossSectionIntegrandData {
    pub three_d_representations: Vec<RepresentationMode>,
    pub name: String,
    pub compilation: FrozenCompilationMode,
    pub loop_cache_id: usize,
    pub external_cache_id: usize,
    /// Cache ID for the base (unrotated) external momentum configuration
    pub base_external_cache_id: usize,
    // pub polarizations: Vec<Polarizations>,
    pub rotations: Option<Vec<Rotation>>,
    pub graph_terms: Vec<CrossSectionGraphTerm>,
    /// Stored supergraph index of each compact runtime term.
    pub source_graph_ids: Vec<usize>,
    pub n_incoming: usize,
    pub external_connections: Vec<ExternalConnection>,
    pub graph_group_structure: TiVec<GroupId, GraphGroup>,
    pub graph_to_group_id: Vec<usize>,
    pub explicit_orientation_sum_only: bool,
    /// Frozen CP optimization choice; its validity after model updates is user supplied.
    pub symmetrize_left_right_states: bool,
    // pub builder_cache: ParamBuilder<f64>,
}

impl CrossSectionIntegrand {
    pub(crate) fn clone_with_graph_group_selection(
        &self,
        plan: &GraphGroupSelectionPlan,
    ) -> Result<Self> {
        let mut old_graph_to_new_group = vec![None; self.data.graph_terms.len()];
        let mut old_graph_is_master = vec![false; self.data.graph_terms.len()];
        for &old_group_id in plan.retained_group_ids() {
            let new_group_id = plan.new_group_id_for_old(old_group_id).ok_or_else(|| {
                eyre!(
                    "Graph-group selection is missing a compact id for cross-section group {}.",
                    old_group_id.0
                )
            })?;
            let group = self
                .data
                .graph_group_structure
                .get(old_group_id)
                .ok_or_else(|| {
                    eyre!(
                        "Graph-group selection refers to missing cross-section group {}.",
                        old_group_id.0
                    )
                })?;
            for old_graph_id in group {
                if old_graph_id >= old_graph_to_new_group.len() {
                    return Err(eyre!(
                        "Cross-section graph group {} refers to missing graph id {}.",
                        old_group_id.0,
                        old_graph_id
                    ));
                }
                old_graph_to_new_group[old_graph_id] = Some(new_group_id);
            }
            old_graph_is_master[group.master()] = true;
        }

        let mut graph_terms = self
            .data
            .graph_terms
            .iter()
            .enumerate()
            .filter_map(|(old_graph_id, source_graph_term)| {
                let new_group_id = old_graph_to_new_group[old_graph_id]?;
                let mut graph_term = source_graph_term.clone();
                graph_term.graph.group_id = Some(new_group_id);
                graph_term.graph.is_group_master = old_graph_is_master[old_graph_id];
                graph_term.multi_channeling_setup.graph.group_id = Some(new_group_id);
                graph_term.multi_channeling_setup.graph.is_group_master =
                    old_graph_is_master[old_graph_id];
                Some(graph_term)
            })
            .collect::<Vec<_>>();

        let mut parsed_graphs = graph_terms
            .iter()
            .map(|graph_term| graph_term.graph.clone())
            .collect::<Vec<_>>();
        let graph_group_structure = complete_group_parsing(&mut parsed_graphs)?;
        for (graph_term, parsed_graph) in graph_terms.iter_mut().zip(parsed_graphs) {
            graph_term.graph.group_id = parsed_graph.group_id;
            graph_term.graph.is_group_master = parsed_graph.is_group_master;
            graph_term.multi_channeling_setup.graph.group_id = parsed_graph.group_id;
            graph_term.multi_channeling_setup.graph.is_group_master = parsed_graph.is_group_master;
        }
        let graph_to_group_id = graph_to_group_id_for_group_structure(&graph_group_structure);

        Ok(Self {
            settings: self.settings.clone(),
            data: CrossSectionIntegrandData {
                three_d_representations: self.data.three_d_representations.clone(),
                name: self.data.name.clone(),
                compilation: self.data.compilation.clone(),
                loop_cache_id: self.data.loop_cache_id,
                external_cache_id: self.data.external_cache_id,
                base_external_cache_id: self.data.base_external_cache_id,
                rotations: self.data.rotations.clone(),
                graph_terms,
                source_graph_ids: old_graph_to_new_group
                    .iter()
                    .zip(&self.data.source_graph_ids)
                    .filter_map(|(selected, source_id)| selected.map(|_| *source_id))
                    .collect(),
                n_incoming: self.data.n_incoming,
                external_connections: self.data.external_connections.clone(),
                graph_group_structure,
                graph_to_group_id,
                explicit_orientation_sum_only: self.data.explicit_orientation_sum_only,
                symmetrize_left_right_states: self.data.symmetrize_left_right_states,
            },
            event_processing_runtime: RuntimeCache::default(),
            active_f64_backend: self.active_f64_backend.clone(),
        })
    }

    pub(crate) fn frozen_compilation(&self) -> &FrozenCompilationMode {
        &self.data.compilation
    }

    pub(crate) fn active_f64_backend(&self) -> ActiveF64Backend {
        self.active_f64_backend
            .as_ref()
            .copied()
            .unwrap_or(ActiveF64Backend::Eager)
    }

    fn for_each_generic_evaluator_mut(
        &mut self,
        mut f: impl FnMut(&mut crate::integrands::process::GenericEvaluator) -> Result<()>,
    ) -> Result<()> {
        for graph_term in &mut self.data.graph_terms {
            graph_term.for_each_generic_evaluator_mut(|_, evaluator| f(evaluator))?;
        }
        Ok(())
    }

    fn has_complete_external_artifacts(&mut self) -> Result<bool> {
        let mut has_all = true;
        self.for_each_generic_evaluator_mut(|evaluator| {
            has_all &= evaluator.has_external_compiled_artifact();
            Ok(())
        })?;
        Ok(has_all)
    }

    pub(crate) fn prepare_runtime_backends_after_generation_with_compile_times(
        &mut self,
    ) -> Result<Vec<GraphGenerationStats>> {
        if crate::is_interrupted() {
            return Err(eyre!("Generation interrupted by user"));
        }
        match &self.data.compilation {
            FrozenCompilationMode::Symjit(options) => {
                let mut compile_times = Vec::with_capacity(self.data.graph_terms.len());
                for graph_term in &mut self.data.graph_terms {
                    if crate::is_interrupted() {
                        return Err(eyre!("Generation interrupted by user"));
                    }
                    let compile_started = Instant::now();
                    let mut stats = GraphGenerationStats::default();
                    graph_term.for_each_generic_evaluator_mut(|representation, evaluator| {
                        let evaluator_started = Instant::now();
                        evaluator.activate_symjit(options)?;
                        if let Some(representation) = representation {
                            let elapsed = evaluator_started.elapsed();
                            let mode_stats = stats.representation_mut(representation);
                            mode_stats.total_time += elapsed;
                            mode_stats.evaluator_compile_time += elapsed;
                        }
                        Ok(())
                    })?;
                    if crate::is_interrupted() {
                        return Err(eyre!("Generation interrupted by user"));
                    }
                    stats.timings.total_time = compile_started.elapsed();
                    stats.timings.evaluator_compile_time = stats.timings.total_time;
                    compile_times.push(stats);
                }
                self.active_f64_backend.set(ActiveF64Backend::Symjit);
                Ok(compile_times)
            }
            FrozenCompilationMode::Eager
            | FrozenCompilationMode::Cpp(_)
            | FrozenCompilationMode::Assembly(_) => {
                self.for_each_generic_evaluator_mut(|evaluator| {
                    evaluator.activate_eager();
                    Ok(())
                })?;
                self.active_f64_backend.set(ActiveF64Backend::Eager);
                Ok(vec![
                    GraphGenerationStats::default();
                    self.data.graph_terms.len()
                ])
            }
        }
    }

    pub(crate) fn prepare_runtime_backends_after_generation(&mut self) -> Result<()> {
        let _ = self.prepare_runtime_backends_after_generation_with_compile_times()?;
        Ok(())
    }

    pub(crate) fn activate_runtime_backends_after_load(
        &mut self,
        allow_symjit_fallback: bool,
    ) -> Result<Option<String>> {
        match self.data.compilation.clone() {
            FrozenCompilationMode::Eager => {
                self.prepare_runtime_backends_after_generation()?;
                Ok(None)
            }
            FrozenCompilationMode::Symjit(options) => {
                self.for_each_generic_evaluator_mut(|evaluator| {
                    evaluator.activate_symjit(&options)
                })?;
                self.active_f64_backend.set(ActiveF64Backend::Symjit);
                Ok(None)
            }
            FrozenCompilationMode::Cpp(options) => self.activate_external_after_load(
                ActiveF64Backend::Cpp,
                &options,
                allow_symjit_fallback,
            ),
            FrozenCompilationMode::Assembly(options) => self.activate_external_after_load(
                ActiveF64Backend::Assembly,
                &options,
                allow_symjit_fallback,
            ),
        }
    }

    fn activate_external_after_load(
        &mut self,
        backend: ActiveF64Backend,
        options: &CompilationOptionsSnapshot,
        allow_symjit_fallback: bool,
    ) -> Result<Option<String>> {
        if !self.has_complete_external_artifacts()? {
            self.prepare_runtime_backends_after_generation()?;
            return Ok(None);
        }

        match self.for_each_generic_evaluator_mut(|evaluator| {
            evaluator.activate_external_from_artifact(backend)
        }) {
            Ok(()) => {
                self.active_f64_backend.set(backend);
                Ok(None)
            }
            Err(err) if allow_symjit_fallback => {
                let error_message = err.to_string();
                self.for_each_generic_evaluator_mut(|evaluator| {
                    evaluator.activate_symjit(options)
                })?;
                self.active_f64_backend.set(ActiveF64Backend::Symjit);
                Ok(Some(error_message))
            }
            Err(err) => Err(err),
        }
    }

    pub(crate) fn save(&self, path: impl AsRef<Path>, override_existing: bool) -> Result<()> {
        let binary = bincode::encode_to_vec(&self.data, bincode::config::standard())?;
        fs::write(path.as_ref().join("integrand.bin"), binary)?;

        self.settings
            .to_file(path.as_ref().join("settings.toml"), override_existing)
            .with_context(|| "Error saving settings.toml file for cross-section integrand")?;
        Ok(())
    }

    pub(crate) fn load(path: impl AsRef<Path>, context: GammaLoopContextContainer) -> Result<Self> {
        let binary = fs::read(path.as_ref().join("integrand.bin"))?;
        let (data, _): (CrossSectionIntegrandData, _) =
            bincode::decode_from_slice_with_context(&binary, bincode::config::standard(), context)?;

        let settings = SmartSerde::from_file(
            path.as_ref().join("settings.toml"),
            "runtime settings for cross-section integrand",
        )?;

        Ok(CrossSectionIntegrand {
            settings,
            data,
            event_processing_runtime: RuntimeCache::default(),
            active_f64_backend: RuntimeCache::default(),
        })
    }

    pub(crate) fn compile(
        &mut self,
        path: impl AsRef<Path> + Sync,
        override_existing: bool,
        thread_pool: &ThreadPool,
    ) -> Result<Vec<(String, GraphGenerationStats)>> {
        let frozen_mode = self.data.compilation.clone();
        let compile_times = thread_pool.install(|| {
            self.data
                .graph_terms
                .par_iter_mut()
                .map(|term| {
                    term.compile(path.as_ref(), override_existing, &frozen_mode)
                        .map(|stats| (term.graph.name.clone(), stats))
                })
                .collect::<Result<Vec<_>>>()
        })?;

        self.active_f64_backend
            .set(ActiveF64Backend::from_frozen_mode(&self.data.compilation));
        Ok(compile_times)
    }

    pub(crate) fn invalidate_runtime_caches(&mut self) {
        self.event_processing_runtime.invalidate();
        for term in &mut self.data.graph_terms {
            term.multi_channeling_setup.invalidate_sampling();
        }
    }
}

impl ProcessIntegrandImpl for CrossSectionIntegrand {
    type G = CrossSectionGraphTerm;

    fn external_cache_id(&self) -> usize {
        self.data.external_cache_id
    }

    fn increment_external_cache_id(&mut self, val: usize) {
        self.data.external_cache_id += val
    }

    fn signal_external_momenta_changed(&mut self) {
        self.increment_external_cache_id(1);
        // Update base cache ID when the fundamental configuration changes
        self.data.base_external_cache_id = self.data.external_cache_id;
    }

    fn get_current_external_cache_id(&self) -> usize {
        self.external_cache_id()
    }

    /// Revert to the base external cache ID for the current configuration
    fn revert_to_base_external_cache_id(&mut self) {
        self.data.external_cache_id = self.data.base_external_cache_id;
    }

    fn get_base_external_cache_id(&self) -> usize {
        self.data.base_external_cache_id
    }

    fn increment_loop_cache_id(&mut self, val: usize) {
        self.data.loop_cache_id += val
    }

    fn loop_cache_id(&self) -> usize {
        self.data.loop_cache_id
    }
    fn get_rotations(&self) -> impl Iterator<Item = &Rotation> {
        self.data.rotations.as_ref().expect("forgot warmup").iter()
    }

    fn get_group_structure(&self) -> &TiVec<GroupId, GraphGroup> {
        &self.data.graph_group_structure
    }

    fn warm_up(&mut self, model: &Model) -> Result<()> {
        self.invalidate_runtime_caches();
        if self.data.symmetrize_left_right_states {
            warn!(
                "This integrand was generated with symmetrize_left_right_states=true, which assumes CP symmetry. Complex couplings or model updates can invalidate that assumption; verifying it at the current parameter point is the user's responsibility"
            );
        }
        validate_process_runtime_settings(
            &self.settings,
            self.data.explicit_orientation_sum_only,
            &self.data.three_d_representations,
            &self
                .data
                .graph_terms
                .iter()
                .filter_map(|term| term.fixed_on_shell_spatial_velocity.as_ref())
                .collect::<Vec<_>>(),
        )?;

        self.data.rotations = Some(
            Some(Rotation::new(RotationMethod::Identity))
                .into_iter()
                .chain(
                    self.settings
                        .stability
                        .rotation_axis
                        .iter()
                        .map(|axis| Rotation::new(axis.rotation_method())),
                )
                .collect(),
        );

        for a in self.data.graph_terms.iter_mut() {
            a.warm_up(&self.settings, model)?;
        }
        validate_group_orientation_catalogs(
            &self.settings,
            &self.data.graph_terms,
            &self.data.graph_group_structure,
        )?;
        self.event_processing_runtime.set(
            EventProcessingRuntime::from_settings_with_model_and_process_info(
                &self.settings,
                model,
                &histogram_process_info_for_integrand(self)?,
            )?,
        );
        self.warm_up_sampling()
    }

    fn generated_representations(&self) -> &[RepresentationMode] {
        &self.data.three_d_representations
    }

    fn uses_explicit_orientation_sum_only(&self) -> bool {
        self.data.explicit_orientation_sum_only
    }

    fn get_terms_mut(&mut self) -> impl Iterator<Item = &mut Self::G> {
        self.data.graph_terms.iter_mut()
    }

    fn graph_count(&self) -> usize {
        self.data.graph_terms.len()
    }

    fn get_group_masters(&self) -> impl Iterator<Item = &Self::G> {
        self.data
            .graph_group_structure
            .iter()
            .map(|group| &self.data.graph_terms[group.master()])
    }

    fn get_settings(&self) -> &RuntimeSettings {
        &self.settings
    }

    fn get_graph_mut(&mut self, graph_id: usize) -> &mut Self::G {
        &mut self.data.graph_terms[graph_id]
    }

    fn graph_group_id_for_graph(&self, graph_id: usize) -> Option<usize> {
        self.data.graph_to_group_id.get(graph_id).copied()
    }

    fn get_graph(&self, graph_id: usize) -> &Self::G {
        &self.data.graph_terms[graph_id]
    }

    fn get_master_graph(&self, group_id: GroupId) -> &Self::G {
        let group_master = self.data.graph_group_structure[group_id].master();

        &self.data.graph_terms[group_master]
    }

    fn get_group(&self, group_id: GroupId) -> &crate::graph::GraphGroup {
        &self.data.graph_group_structure[group_id]
    }

    fn get_dependent_momenta_constructor(&self) -> DependentMomentaConstructor<'_> {
        DependentMomentaConstructor::CrossSection
    }

    fn take_event_processing_runtime(&mut self) -> Option<EventProcessingRuntime> {
        self.event_processing_runtime.take()
    }

    fn restore_event_processing_runtime(&mut self, runtime: Option<EventProcessingRuntime>) {
        if let Some(runtime) = runtime {
            self.event_processing_runtime.set(runtime);
        }
    }

    fn event_processing_runtime(&self) -> Option<&EventProcessingRuntime> {
        self.event_processing_runtime.as_ref()
    }

    fn event_processing_runtime_mut(&mut self) -> Option<&mut EventProcessingRuntime> {
        self.event_processing_runtime.as_mut()
    }

    // fn get_builder_cache(&self) -> &ParamBuilder<f64> {
    //     &self.data.builder_cache
    // }
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct CrossSectionGraphTerm {
    pub(crate) fixed_on_shell_spatial_velocity: Option<[String; 3]>,
    pub integrand:
        BTreeMap<RepresentationMode, TiVec<CutGroupId, BTreeMap<CutCFFIndex, EvaluatorStack>>>,
    pub graph: Graph,
    pub cut_esurface: TiVec<CutId, Esurface>,
    pub cuts: TiVec<CutId, FinalizedCut>,
    pub covariant_cut_representatives: BTreeMap<isize, isize>,
    pub topological_threshold_esurfaces: TiVec<TopologicalThresholdId, Esurface>,
    pub cut_threshold_associations: TiVec<CutId, CutThresholdCountertermAssociations>,
    pub multi_channeling_setup: LmbMultiChannelingSetup,
    pub lmbs: TiVec<LmbIndex, LoopMomentumBasis>,
    pub estimated_scale: Option<F<f64>>,
    pub real_mass_vec: Option<EdgeVec<Option<F<f64>>>>,
    pub param_builder: ParamBuilder<f64>,
    pub orientations: TiVec<OrientationID, EdgeVec<Orientation>>,
    production_orientation_keys: Vec<String>,
    /// Actual source denominators, kept separate for runtime representation selection.
    denominator_hsurfaces: Vec<(RepresentationMode, Vec<HsurfaceID>)>,
    pub orientation_filter: SubSet<OrientationID>,
    pub explicit_orientation_sum_only: bool,
    #[allow(private_interfaces)]
    pub counterterm: LUCounterTerm,
    pub cut_group_data: CutGroupData,
    /// Observable-sector data, rebuilt at warm-up when the runtime settings enable it.
    pub(crate) observable_sectors: RuntimeCache<ObservableSectorRuntime>,
}

struct CutEventGenerationContext<'a> {
    model: &'a Model,
    channel_id: Option<SamplingChannelId>,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum SectorPartitionKey {
    Selected,
    Observable(ObservablePartitionKey),
}

struct DeferredFamilyPassOne<T: FloatLike> {
    family: usize,
    order_index: usize,
    pass_one: DualOrNot<Complex<F<T>>>,
    esurface_derivatives: DualOrNot<F<T>>,
}

struct DeferredCutEvaluation<T: FloatLike> {
    cut_group_id: CutGroupId,
    kinematic_point: LUCTKinematicPoint<T>,
    bare_cut_total: Complex<F<T>>,
    threshold_counterterm_weights: Vec<Complex<F<T>>>,
    accepted_event: Option<GenericEvent<T>>,
    /// The partition cell of this cut group under observable sectors.
    partition_key: Option<SectorPartitionKey>,
    /// Unweighted pass-one jets per `(family, order_index)`, empty without observable sectors.
    family_pass_one: Vec<DeferredFamilyPassOne<T>>,
    /// Number of LU pole orders for this cut group.
    max_occurrence: usize,
}

fn dual_or_not_is_finite<T: FloatLike>(value: &DualOrNot<F<T>>) -> bool {
    match value {
        DualOrNot::NonDual(scalar) => scalar.is_finite(),
        DualOrNot::Dual(dual) => dual.values.iter().all(|component| component.is_finite()),
    }
}

/// Extract an LU cut residue from a pass-one jet and the cut E-surface derivatives (pass two).
fn evaluate_lu_pass_two<T: FloatLike>(
    pass_two_evaluator: &mut GenericEvaluator,
    result: DualOrNot<Complex<F<T>>>,
    esurface_derivatives: DualOrNot<F<T>>,
    evaluation_metadata: &mut EvaluationMetaData,
) -> Complex<F<T>> {
    debug!("pass 1 result {}", result);

    let mut params_for_pass_two = vec![];
    match result {
        DualOrNot::Dual(dual_result) => {
            params_for_pass_two.extend_from_slice(&extract_t_derivatives_complex(dual_result));
        }
        DualOrNot::NonDual(non_dual_result) => {
            params_for_pass_two.push(non_dual_result);
        }
    }

    match esurface_derivatives {
        DualOrNot::Dual(dual_e_surface) => {
            extract_t_derivatives(dual_e_surface)[1..]
                .iter()
                .for_each(|v| {
                    params_for_pass_two.push(Complex::new_re(v.clone()));
                });
        }
        DualOrNot::NonDual(non_dual_e_surface) => {
            params_for_pass_two.push(Complex::new_re(non_dual_e_surface));
        }
    }

    let pass_two_result = evaluate_evaluator_single(
        pass_two_evaluator,
        &params_for_pass_two,
        evaluation_metadata,
    );

    debug!("pass_two_result: {:+16e}", pass_two_result);
    pass_two_result
}

/// One LU cut residue: the integrand evaluator (pass one) at the rescaled momenta, followed by
/// the residue extraction from the cut E-surface derivatives (pass two).
#[allow(clippy::too_many_arguments)]
fn evaluate_lu_cut_residue<'a, T: FloatLike>(
    evaluator: &'a mut EvaluatorStack,
    pass_two_evaluator: &mut GenericEvaluator,
    params: InputParams<'a, T>,
    orientations: SingleOrAllOrientations<'a, OrientationID>,
    esurface_derivatives: DualOrNot<F<T>>,
    settings: &RuntimeSettings,
    evaluation_metadata: &mut EvaluationMetaData,
) -> Result<Complex<F<T>>> {
    let result = evaluator
        .evaluate(params, orientations, settings, evaluation_metadata)?
        .pop()
        .ok_or_else(|| eyre!("Evaluator returned no cut result"))?;
    Ok(evaluate_lu_pass_two(
        pass_two_evaluator,
        result,
        esurface_derivatives,
        evaluation_metadata,
    ))
}

impl CrossSectionGraphTerm {
    pub fn threshold_counterterm_metadata(&self) -> Option<&ThresholdCountertermMetadataRegistry> {
        self.counterterm.metadata_registry.as_ref()
    }

    // Binding and physical alignment resolve the same original equation. A
    // direct target need not be present in the active threshold CT catalogue.
    fn sampling_target_surface(
        &self,
        cut_id: CutId,
        side: Option<SamplingCutSide>,
        edges: &[usize],
    ) -> Result<&Esurface> {
        let associations = match side {
            Some(SamplingCutSide::Left) => Some(&self.cut_threshold_associations[cut_id].left),
            Some(SamplingCutSide::Right) => Some(&self.cut_threshold_associations[cut_id].right),
            None => None,
        };
        let candidates = self
            .topological_threshold_esurfaces
            .iter_enumerated()
            .filter(|(id, surface)| {
                surface
                    .energies
                    .iter()
                    .map(|edge| edge.0)
                    .sorted()
                    .eq(edges.iter().copied())
                    && associations.is_none_or(|associations| {
                        associations
                            .iter()
                            .any(|entry| entry.topological_threshold_id == *id)
                    })
            })
            .collect_vec();
        let (_, surface) = candidates.first().ok_or_else(|| {
            eyre!(
                "graph '{}' has no {:?} target {:?} on host cut {}; topological candidates {:?}",
                self.graph.name,
                side,
                edges,
                cut_id.0,
                self.topological_threshold_esurfaces
                    .iter_enumerated()
                    .map(|(id, surface)| (id, &surface.energies, &surface.external_shift))
                    .collect_vec()
            )
        })?;
        if candidates.iter().any(|(_, candidate)| {
            candidate.external_shift.iter().sorted().collect_vec()
                != surface.external_shift.iter().sorted().collect_vec()
        }) {
            return Err(eyre!(
                "graph '{}' target {:?} is ambiguous across topological equations {:?}",
                self.graph.name,
                edges,
                candidates
            ));
        }
        Ok(surface)
    }

    fn build_threshold_multiplier_collection(
        graph: &CrossSectionGraph,
        cut_group_id: CutGroupId,
        counterterm_data: &LUCounterTermData,
        settings: &GlobalSettings,
    ) -> Result<Option<ThresholdMultiplierEvaluatorCollection>> {
        let resolved = graph
            .derived_data
            .resolved_threshold_counterterms
            .as_ref()
            .ok_or_else(|| {
                eyre!(
                    "graph '{}' has LU counterterms but no resolved threshold-counterterm variants",
                    graph.graph.name,
                )
            })?;
        let variant_ids = counterterm_data
            .left_variant_ids
            .iter()
            .chain(counterterm_data.right_variant_ids.iter())
            .copied()
            .collect::<Vec<_>>();
        if variant_ids
            .iter()
            .all(|variant_id| resolved.variants[*variant_id].multiplier.is_none())
        {
            return Ok(None);
        }

        let cut_group = &graph.derived_data.cut_group_data.cut_groups[cut_group_id];
        let mut esurface_ids = cut_group
            .cuts
            .iter()
            .map(|cut_id| graph.cut_esurface_id_map[*cut_id])
            .chain(
                cut_group
                    .related_esurface_group
                    .esurface_ids
                    .iter()
                    .copied(),
            )
            .collect::<BTreeSet<_>>();
        for variant_id in variant_ids {
            let variant = &resolved.variants[variant_id];
            esurface_ids.extend(variant.threshold_esurface_ids.iter().copied());
            esurface_ids.extend(variant.raised_esurface_group.esurface_ids.iter().copied());
            esurface_ids.extend(
                variant
                    .associations
                    .iter()
                    .map(|association| association.esurface_id),
            );
        }
        let layout = ThresholdMultiplierLayout::from_graph_esurfaces(&graph.graph, esurface_ids)
            .with_context(|| {
                format!(
                    "Failed to construct threshold-multiplier inputs for graph '{}' cut group {}",
                    graph.graph.name, cut_group_id.0,
                )
            })?;

        let parse_variant = |variant_id: ThresholdCountertermVariantId| -> Result<(
            ThresholdCountertermVariantId,
            Option<ThresholdMultiplierExpression>,
        )> {
            let variant = &resolved.variants[variant_id];
            let expression = variant
                .multiplier
                .as_ref()
                .map(|multiplier| {
                    if multiplier.symmetrize {
                        unimplemented!(
                            "symmetrized threshold-counterterm multipliers are not implemented"
                        );
                    }
                    layout
                        .parse_expression(&multiplier.expression, &multiplier.function_map)
                        .with_context(|| {
                            format!(
                                "Invalid threshold multiplier for graph '{}' cut group {} variant '{}' ({})",
                                graph.graph.name,
                                cut_group_id.0,
                                variant.name,
                                variant_id.0,
                            )
                        })
                })
                .transpose()?;
            Ok((variant_id, expression))
        };
        let left = counterterm_data
            .left_variant_ids
            .iter()
            .copied()
            .map(&parse_variant)
            .collect::<Result<Vec<_>>>()?;
        let right = counterterm_data
            .right_variant_ids
            .iter()
            .copied()
            .map(&parse_variant)
            .collect::<Result<Vec<_>>>()?;

        ThresholdMultiplierEvaluatorCollection::build(
            layout,
            left,
            right,
            &settings.generation.evaluator,
        )
        .with_context(|| {
            format!(
                "Failed to build threshold multipliers for graph '{}' cut group {}",
                graph.graph.name, cut_group_id.0,
            )
        })
    }

    pub fn from_cross_section_graph(
        graph: &CrossSectionGraph,
        settings: &GlobalSettings,
    ) -> Result<(Self, GraphGenerationStats)> {
        if crate::is_interrupted() {
            return Err(eyre!("Generation interrupted by user"));
        }
        let mut stats = GraphGenerationStats::default();
        for &representation in &settings.generation.three_dimensional_representations {
            stats.representation_mut(representation);
        }
        let primary_expression = &graph.derived_data.expressions
            [&settings.generation.three_dimensional_representations[0]]
            .expression;
        let production_orientation_ids = primary_expression
            .orientations
            .iter_enumerated()
            .filter_map(|(orientation_id, orientation)| {
                (settings.generation.requires_complete_orientation_sum()
                    || settings.generation.orientation_pattern.filter(orientation))
                .then_some(orientation_id)
            })
            .collect_vec();
        let selected_generation_orientations = production_orientation_ids
            .iter()
            .map(|orientation_id| &primary_expression.orientations[*orientation_id])
            .collect_vec();
        // Every generalized residue map is a separate runtime channel. Its
        // physical directions are metadata and therefore must not deduplicate
        // maps that differ only by numerator/M sampling data.
        let orientations: TiVec<OrientationID, EdgeVec<Orientation>> =
            selected_generation_orientations
                .iter()
                .map(|orientation| orientation.orientation().clone())
                .collect();
        let production_orientation_keys = selected_generation_orientations
            .iter()
            .map(|orientation| orientation.residue_map_key())
            .collect_vec();
        let denominator_hsurfaces = settings
            .generation
            .three_dimensional_representations
            .iter()
            .map(|representation| {
                let expression = &graph.derived_data.expressions[representation].expression;
                let surfaces = expression
                    .orientations
                    .iter()
                    .filter(|orientation| {
                        settings.generation.requires_complete_orientation_sum()
                            || settings.generation.orientation_pattern.filter(*orientation)
                    })
                    .flat_map(|orientation| orientation.iter_denominator_nodes())
                    .filter_map(|node| match node.data {
                        HybridSurfaceID::Hsurface(id) => Some(id),
                        _ => None,
                    })
                    .sorted()
                    .dedup()
                    .collect_vec();
                (*representation, surfaces)
            })
            .collect();
        if orientations.is_empty() {
            let pattern = settings
                .generation
                .orientation_pattern
                .pat
                .as_ref()
                .map(ToString::to_string)
                .unwrap_or_else(|| "<empty>".to_string());
            return Err(eyre!(
                "Generation orientation pattern {pattern} matched no orientations for graph {}",
                graph.graph.name
            ));
        }

        let surface_orientations = if settings.generation.requires_complete_orientation_sum() {
            graph
                .derived_data
                .expressions
                .values()
                .flat_map(|generated| generated.expression.orientations.iter())
                .collect_vec()
        } else {
            selected_generation_orientations
        };
        let selected_generation_esurfaces = surface_orientations
            .iter()
            .flat_map(|orientation| {
                orientation
                    .iter_denominator_nodes()
                    .filter_map(|tree_node| {
                        if let HybridSurfaceID::Esurface(esurface_id) = tree_node.data {
                            Some(esurface_id)
                        } else {
                            None
                        }
                    })
            })
            .collect::<HashSet<_>>();

        let active_cut_groups: TiVec<CutGroupId, bool> = graph
            .derived_data
            .cut_group_data
            .cut_groups
            .iter()
            .map(|cut_group| {
                cut_group
                    .related_esurface_group
                    .esurface_ids
                    .iter()
                    .any(|esurface_id| selected_generation_esurfaces.contains(esurface_id))
            })
            .collect();

        let masked_cut_parametric_integrands: BTreeMap<_, TiVec<CutGroupId, _>> = graph
            .derived_data
            .cut_parametric_integrands
            .iter()
            .map(|(&representation, cuts)| {
                (
                    representation,
                    cuts.iter_enumerated()
                        .map(|(cut_group_id, integrands)| {
                            if active_cut_groups[cut_group_id] {
                                integrands.clone()
                            } else {
                                integrands.zero_like()
                            }
                        })
                        .collect(),
                )
            })
            .collect();

        let mut active_left_thresholds: TiVec<_, TiVec<_, bool>> = TiVec::new();
        let mut active_right_thresholds: TiVec<_, TiVec<_, bool>> = TiVec::new();
        let mut active_iterated_thresholds: TiVec<_, _> = TiVec::new();
        let mut masked_threshold_counterterms: TiVec<CutGroupId, _> = TiVec::new();
        for (cut_group_id, counterterm_data) in
            graph.derived_data.threshold_counterterms.iter_enumerated()
        {
            let left_active: TiVec<_, bool> = counterterm_data
                .left_thresholds
                .iter()
                .map(|raised_group| {
                    active_cut_groups[cut_group_id]
                        && (settings.generation.requires_complete_orientation_sum()
                            || raised_group.esurface_ids.iter().any(|esurface_id| {
                                selected_generation_esurfaces.contains(esurface_id)
                            }))
                })
                .collect();
            let right_active: TiVec<_, bool> = counterterm_data
                .right_thresholds
                .iter()
                .map(|raised_group| {
                    active_cut_groups[cut_group_id]
                        && (settings.generation.requires_complete_orientation_sum()
                            || raised_group.esurface_ids.iter().any(|esurface_id| {
                                selected_generation_esurfaces.contains(esurface_id)
                            }))
                })
                .collect();
            let mut iterated_active = IteratedCtCollection::new(
                vec![false; left_active.len() * right_active.len()],
                left_active.len(),
                right_active.len(),
            );
            for (left_id, _) in counterterm_data.left_thresholds.iter_enumerated() {
                for (right_id, _) in counterterm_data.right_thresholds.iter_enumerated() {
                    iterated_active[(left_id, right_id)] =
                        left_active[left_id] && right_active[right_id];
                }
            }

            let mut masked_counterterm_data = counterterm_data.clone();
            for integrands_for_representation in masked_counterterm_data.integrands.values_mut() {
                for (left_id, integrands) in integrands_for_representation
                    .left_atoms
                    .iter_mut_enumerated()
                {
                    if !left_active[left_id] {
                        *integrands = integrands.zero_like();
                    }
                }
                for (right_id, integrands) in integrands_for_representation
                    .right_atoms
                    .iter_mut_enumerated()
                {
                    if !right_active[right_id] {
                        *integrands = integrands.zero_like();
                    }
                }
                for (integrands, is_active) in integrands_for_representation
                    .iterated
                    .iter_mut()
                    .zip(iterated_active.iter())
                {
                    if !*is_active {
                        *integrands = integrands.zero_like();
                    }
                }
            }

            active_left_thresholds.push(left_active);
            active_right_thresholds.push(right_active);
            active_iterated_thresholds.push(iterated_active);
            masked_threshold_counterterms.push(masked_counterterm_data);
        }

        let mut integrand = BTreeMap::new();
        let mut family_cache =
            crate::integrands::process::evaluators::PreparedNumeratorFamilyCache::default();
        for (&representation, cuts) in &masked_cut_parametric_integrands {
            let representation_started = std::time::Instant::now();
            let mut integrands_for_representation = TiVec::new();
            for (cut_group_id, integrand_for_cut_group) in cuts.iter_enumerated() {
                if crate::is_interrupted() {
                    return Err(eyre!("Generation interrupted by user"));
                }
                let mut cut_group_integrands = BTreeMap::new();
                for (cut_cff_index, atom) in integrand_for_cut_group.integrands.iter() {
                    if crate::is_interrupted() {
                        return Err(eyre!("Generation interrupted by user"));
                    }
                    let dual_shape = shape_from_cut_cff_index(cut_cff_index);

                    let (evaluator_stack, evaluator_timings) =
                        EvaluatorStack::from_integrand_with_timings_and_cache(
                            atom,
                            &graph.graph.param_builder,
                            integrand_for_cut_group.integrands.numerators(),
                            representation,
                            (!settings.generation.requires_complete_orientation_sum())
                                .then_some((&orientations.raw, &production_orientation_ids)),
                            dual_shape,
                            &settings.generation.evaluator,
                            Some(&mut family_cache),
                        )
                        .with_context(|| {
                            format!(
                                "Failed to create evaluator for graph{}",
                                graph.graph.debug_dot()
                            )
                        })?;
                    if crate::is_interrupted() {
                        return Err(eyre!("Generation interrupted by user"));
                    }
                    stats.timings.add_evaluator_build_timings(evaluator_timings);
                    stats.timings.evaluator_count += evaluator_stack.generic_evaluator_count();
                    let timing = stats.representation_mut(representation);
                    timing.add_evaluator_build_timings(evaluator_timings);
                    timing.evaluator_count += evaluator_stack.generic_evaluator_count();
                    cut_group_integrands.insert(*cut_cff_index, evaluator_stack);
                }
                integrands_for_representation.push(cut_group_integrands);
                processes::cut_finished(
                    "",
                    &graph.graph.name,
                    graph.derived_data.cut_group_data.cut_groups[cut_group_id]
                        .cuts
                        .len(),
                );
            }

            integrand.insert(representation, integrands_for_representation);
            stats.representation_mut(representation).total_time += representation_started.elapsed();
        }

        let mut ct_evaluators = TiVec::<CutGroupId, LUCounterTermEvaluators>::new();
        let include_threshold_metadata = graph
            .derived_data
            .resolved_threshold_counterterms
            .as_ref()
            .is_some_and(|resolved| {
                !resolved.legacy_equivalent
                    || (!graph.graph.threshold_counterterms.autogenerated
                        && !graph.graph.threshold_counterterms.cuts.is_empty())
            });
        let threshold_helper_outputs =
            match graph.derived_data.resolved_threshold_counterterms.as_ref() {
                Some(resolved) if !resolved.legacy_equivalent => LUThresholdHelperOutputs::Pieces,
                Some(_) if include_threshold_metadata => LUThresholdHelperOutputs::LegacyAndPieces,
                _ => LUThresholdHelperOutputs::Legacy,
            };
        for (cut_group_id, ct_data) in masked_threshold_counterterms.iter_enumerated() {
            if crate::is_interrupted() {
                return Err(eyre!("Generation interrupted by user"));
            }

            let include_integrated = !settings
                .generation
                .threshold_subtraction
                .disable_integrated_ct;
            let optimization_settings = settings.generation.evaluator.optimization_settings();
            let helpers_started = std::time::Instant::now();

            let build_single_helpers = |indices: BTreeSet<CutCFFIndex>,
                                        is_on_right: bool,
                                        loop_count: usize| {
                indices.iter().map(|cut_cff_index| {
                        let lu_order = cut_cff_index.lu_cut_order.ok_or_else(|| {
                            eyre!("LU threshold counterterm helper index is missing lu_cut_order")
                        })?;
                        let threshold_order = if is_on_right {
                            cut_cff_index.right_threshold_order.ok_or_else(|| {
                                eyre!(
                                    "Right LU threshold helper index is missing right_threshold_order"
                                )
                            })?
                        } else {
                            cut_cff_index.left_threshold_order.ok_or_else(|| {
                                eyre!(
                                    "Left LU threshold helper index is missing left_threshold_order"
                                )
                            })?
                        };

                        let dual_shape = if lu_order > 1 {
                            Some(simple_n_deriv_shape(lu_order - 1))
                        } else {
                            None
                        };

                        let evaluator = graph.single_th_helper(
                            threshold_order as u8,
                            loop_count,
                            is_on_right,
                            include_integrated,
                            threshold_helper_outputs,
                            dual_shape,
                            optimization_settings.clone(),
                            &settings.generation.evaluator,
                        )?;
                        Ok((*cut_cff_index, evaluator))
                    })
                    .collect::<Result<BTreeMap<_, _>>>()
            };

            let build_iterated_helpers =
                |indices: BTreeSet<CutCFFIndex>,
                 left_loop_count: usize,
                 right_loop_count: usize| {
                    indices.iter().map(|cut_cff_index| {
                        let lu_order = cut_cff_index.lu_cut_order.ok_or_else(|| {
                            eyre!(
                                "Iterated LU threshold counterterm helper index is missing lu_cut_order"
                            )
                        })?;
                        let left_threshold_order =
                            cut_cff_index.left_threshold_order.ok_or_else(|| {
                                eyre!(
                                    "Iterated LU threshold helper index is missing left_threshold_order"
                                )
                            })?;
                        let right_threshold_order =
                            cut_cff_index.right_threshold_order.ok_or_else(|| {
                                eyre!(
                                    "Iterated LU threshold helper index is missing right_threshold_order"
                                )
                            })?;


                        let dual_shape = if lu_order > 1 {
                            Some(simple_n_deriv_shape(lu_order - 1))
                        } else {
                            None
                        };
                        let evaluator = graph.iterated_th_helper(
                            left_threshold_order as u8,
                            right_threshold_order as u8,
                            left_loop_count,
                            right_loop_count,
                            include_integrated,
                            threshold_helper_outputs,
                            dual_shape,
                            optimization_settings.clone(),
                            &settings.generation.evaluator,
                        )
                        .with_context(|| {
                            format!(
                                "Failed to build iterated threshold helper for graph '{}' cut group {} with index {:?} (left loops {}, right loops {})",
                                graph.graph.name,
                                cut_group_id.0,
                                cut_cff_index,
                                left_loop_count,
                                right_loop_count,
                            )
                        })?;
                        Ok((*cut_cff_index, evaluator))
                    })
                    .collect::<Result<BTreeMap<_, _>>>()
                };

            let left_thresholds = ct_data
                .left_subspaces
                .iter_enumerated()
                .map(|(id, subspace)| {
                    let indices = ct_data
                        .integrands
                        .values()
                        .flat_map(|payload| {
                            payload.left_atoms[id]
                                .integrands
                                .iter()
                                .map(|(index, _)| *index)
                        })
                        .collect();
                    build_single_helpers(indices, false, subspace.loopcount())
                })
                .collect::<Result<TiVec<_, _>>>()?;
            let right_thresholds = ct_data
                .right_subspaces
                .iter_enumerated()
                .map(|(id, subspace)| {
                    let indices = ct_data
                        .integrands
                        .values()
                        .flat_map(|payload| {
                            payload.right_atoms[id]
                                .integrands
                                .iter()
                                .map(|(index, _)| *index)
                        })
                        .collect();
                    build_single_helpers(indices, true, subspace.loopcount())
                })
                .collect::<Result<TiVec<_, _>>>()?;
            let mut iterated_helpers = Vec::new();
            for (left_id, left_subspace) in ct_data.left_subspaces.iter_enumerated() {
                for (right_id, right_subspace) in ct_data.right_subspaces.iter_enumerated() {
                    let indices = ct_data
                        .integrands
                        .values()
                        .flat_map(|payload| {
                            payload.iterated[(left_id, right_id)]
                                .integrands
                                .iter()
                                .map(|(index, _)| *index)
                        })
                        .collect();
                    iterated_helpers.push(build_iterated_helpers(
                        indices,
                        left_subspace.loopcount(),
                        right_subspace.loopcount(),
                    )?);
                }
            }
            let iterated = IteratedCtCollection::new(
                iterated_helpers,
                left_thresholds.len(),
                right_thresholds.len(),
            );
            let threshold_helpers = LUThresholdHelperEvaluators {
                left_thresholds,
                right_thresholds,
                iterated,
            };
            stats.timings.evaluator_symbolica_time += helpers_started.elapsed();
            let threshold_multipliers = Self::build_threshold_multiplier_collection(
                graph,
                cut_group_id,
                ct_data,
                settings,
            )?;

            let (evaluators, evaluator_stats) = LUCounterTermEvaluators::from_atoms(
                ct_data,
                graph.derived_data.cut_group_data.cut_groups[cut_group_id]
                    .related_esurface_group
                    .max_occurence,
                threshold_helpers,
                threshold_multipliers,
                &graph.graph.param_builder,
                settings,
                &orientations,
                &production_orientation_ids,
            );
            if crate::is_interrupted() {
                return Err(eyre!("Generation interrupted by user"));
            }
            stats.merge_in_place(&evaluator_stats);
            ct_evaluators.push(evaluators);
        }

        let expression_esurfaces = &primary_expression.surfaces.esurface_cache;
        let mut thresholds = TiVec::new();
        for ct_data in &graph.derived_data.threshold_counterterms {
            if crate::is_interrupted() {
                return Err(eyre!("Generation interrupted by user"));
            }
            thresholds.push((
                ct_data
                    .left_thresholds
                    .iter()
                    .map(|raised_group| expression_esurfaces[raised_group.esurface_ids[0]].clone())
                    .collect(),
                ct_data
                    .right_thresholds
                    .iter()
                    .map(|raised_group| expression_esurfaces[raised_group.esurface_ids[0]].clone())
                    .collect(),
            ));
        }

        let soft_pinch_edges = graph
            .derived_data
            .threshold_counterterms
            .iter()
            .map(|ct_data| {
                (
                    ct_data.left_soft_pinch_edges.clone(),
                    ct_data.right_soft_pinch_edges.clone(),
                )
            })
            .collect();

        let rstar_dependence_calculator = graph
            .derived_data
            .cut_group_data
            .cut_groups
            .iter()
            .map(|cut_group| {
                generate_rstar_t_dependence_evaluator(
                    cut_group
                        .related_esurface_group
                        .max_occurence
                        .saturating_sub(1),
                )
            })
            .collect::<Result<TiVec<CutGroupId, _>>>()?;

        let (variant_subspaces, metadata_registry) = if let Some(resolved) =
            graph.derived_data.resolved_threshold_counterterms.as_ref()
        {
            let variant_subspaces = if resolved.legacy_equivalent {
                None
            } else {
                Some(
                    graph
                        .derived_data
                        .threshold_counterterms
                        .iter()
                        .map(|counterterm_data| LUVariantSubspaces {
                            left_variant_ids: counterterm_data.left_variant_ids.clone(),
                            right_variant_ids: counterterm_data.right_variant_ids.clone(),
                            left: counterterm_data.left_subspaces.clone(),
                            right: counterterm_data.right_subspaces.clone(),
                        })
                        .collect::<TiVec<CutGroupId, _>>(),
                )
            };

            let metadata_registry = if include_threshold_metadata {
                let mut variant_statuses = resolved
                    .variants
                    .iter()
                    .map(|variant| ThresholdCountertermVariantStatus {
                        generated: variant
                            .associations
                            .iter()
                            .any(|association| association.eligible),
                        active: false,
                    })
                    .collect::<Vec<_>>();
                for (cut_group_id, counterterm_data) in
                    graph.derived_data.threshold_counterterms.iter_enumerated()
                {
                    for (&variant_id, &active) in counterterm_data
                        .left_variant_ids
                        .iter()
                        .zip(&active_left_thresholds[cut_group_id])
                        .chain(
                            counterterm_data
                                .right_variant_ids
                                .iter()
                                .zip(&active_right_thresholds[cut_group_id]),
                        )
                    {
                        variant_statuses[variant_id.0].active |= active;
                    }
                }
                let evaluator_registrations = ct_evaluators
                    .iter_enumerated()
                    .flat_map(|(cut_group_id, evaluators)| {
                        evaluators
                            .threshold_multipliers
                            .as_ref()
                            .into_iter()
                            .flat_map(move |collection| {
                                collection.metadata_registrations(Some(cut_group_id.0))
                            })
                    })
                    .collect();
                Some(ThresholdCountertermMetadataRegistry::build(
                    graph.graph.name.clone(),
                    resolved,
                    graph.derived_data.lmbs.as_ref().ok_or_else(|| {
                        eyre!(
                            "graph '{}' has threshold metadata but no loop-momentum bases",
                            graph.graph.name,
                        )
                    })?,
                    &variant_statuses,
                    evaluator_registrations,
                )?)
            } else {
                None
            };
            (variant_subspaces, metadata_registry)
        } else {
            if !graph.derived_data.threshold_counterterms.is_empty()
                || !ct_evaluators.is_empty()
                || !thresholds.is_empty()
            {
                return Err(eyre!(
                    "graph '{}' has LU counterterms but no resolved threshold-counterterm variants",
                    graph.graph.name,
                ));
            }
            // Threshold generation may be disabled entirely. This is the pre-existing empty LU
            // representation and must not allocate generalized subspace or metadata state.
            (None, None)
        };

        let counterterm = LUCounterTerm {
            evaluators: ct_evaluators,
            thresholds,
            soft_pinch_edges,
            subspaces: graph.derived_data.subspace_data.clone(),
            variant_subspaces,
            metadata_registry,
            rstar_dependence_calculator,
            active_cut_groups,
            active_left_thresholds,
            active_right_thresholds,
            active_iterated_thresholds,
        };

        Ok((
            Self {
                integrand,
                fixed_on_shell_spatial_velocity: graph
                    .derived_data
                    .cut_parametric_integrands
                    .values()
                    .flat_map(|cuts| cuts.iter())
                    .find_map(|cut| cut.fixed_on_shell_spatial_velocity.clone()),
                graph: graph.graph.clone(),
                cut_esurface: graph.cut_esurface.clone(),
                cuts: graph.cuts.clone(),
                covariant_cut_representatives: graph
                    .derived_data
                    .covariant_cut_representatives
                    .clone(),
                topological_threshold_esurfaces: graph
                    .derived_data
                    .topological_threshold_esurfaces
                    .clone(),
                cut_threshold_associations: graph.derived_data.cut_threshold_associations.clone(),
                multi_channeling_setup: LmbMultiChannelingSetup {
                    master_edge_masses: Default::default(),
                    sampling_bridge: Default::default(),
                    sampling_bridge_quad: Default::default(),
                    sampling_bridge_fixed256: Default::default(),
                    sampling_bridge_arb: Default::default(),
                    sampling_source: Default::default(),
                    sampling_catalogue: Default::default(),
                    sampling_programs: Default::default(),
                    lmb_basis_ids: TiVec::new(),
                    graph: graph.graph.clone(), // will be overwritten later,
                    all_bases: TiVec::new(),
                },
                lmbs: graph.derived_data.lmbs.as_ref().unwrap().clone(),
                estimated_scale: None,
                real_mass_vec: None,
                param_builder: graph.graph.param_builder.clone(),
                orientation_filter: SubSet::full(orientations.len()),
                orientations,
                production_orientation_keys,
                denominator_hsurfaces,
                explicit_orientation_sum_only: settings
                    .generation
                    .requires_complete_orientation_sum(),
                counterterm,
                cut_group_data: graph.derived_data.cut_group_data.clone(),
                observable_sectors: RuntimeCache::default(),
            },
            stats,
        ))
    }

    pub fn compile(
        &mut self,
        path: impl AsRef<Path>,
        _override_existing: bool,
        frozen_mode: &FrozenCompilationMode,
    ) -> Result<GraphGenerationStats> {
        let compile_started = Instant::now();
        let mut stats = GraphGenerationStats::default();
        let graph_path = path.as_ref().join(&self.graph.name);

        fs::create_dir_all(&graph_path).with_context(|| {
            format!(
                "Failed to create directory for cross section graph {} at {}",
                self.graph.name,
                graph_path.display()
            )
        })?;

        for (representation, cuts) in &mut self.integrand {
            let mode_started = Instant::now();
            for (cut_group_id, integrands) in cuts.iter_mut().enumerate() {
                for (cut_cff_index, integrand) in integrands.iter_mut() {
                    let n_derivatives = cut_cff_index.lu_cut_order.unwrap_or(0);
                    integrand.compile(
                        format!(
                            "integrand_{representation}_zen_cut_group_{}_deriv_{}",
                            cut_group_id, n_derivatives
                        ),
                        graph_path.clone(),
                        frozen_mode,
                    )?;
                }
            }
            let elapsed = mode_started.elapsed();
            let mode_stats = stats.representation_mut(*representation);
            mode_stats.total_time += elapsed;
            mode_stats.evaluator_compile_time += elapsed;
        }

        stats.merge_in_place(&self.counterterm.compile(&graph_path, frozen_mode)?);

        for (index, evaluator) in self
            .cut_group_data
            .pass_two_evaluators
            .iter_mut()
            .enumerate()
        {
            evaluator.compile_external(
                graph_path
                    .join(format!("pass_two_{index}"))
                    .with_extension("cpp"),
                format!("pass_two_{index}"),
                graph_path
                    .join(format!("pass_two_{index}"))
                    .with_extension("so"),
                frozen_mode,
            )?;
        }

        stats.timings.total_time = compile_started.elapsed();
        stats.timings.evaluator_compile_time = stats.timings.total_time;
        Ok(stats)
    }

    pub(crate) fn for_each_generic_evaluator_mut(
        &mut self,
        mut f: impl FnMut(
            Option<RepresentationMode>,
            &mut crate::integrands::process::GenericEvaluator,
        ) -> Result<()>,
    ) -> Result<()> {
        for (representation, cuts) in &mut self.integrand {
            for cut_group_integrands in cuts.iter_mut() {
                for evaluator_stack in cut_group_integrands.values_mut() {
                    evaluator_stack.for_each_generic_evaluator_mut(|evaluator| {
                        f(Some(*representation), evaluator)
                    })?;
                }
            }
        }

        self.counterterm.for_each_generic_evaluator_mut(&mut f)?;

        for evaluator in self.cut_group_data.pass_two_evaluators.iter_mut() {
            f(None, evaluator)?;
        }

        Ok(())
    }

    fn cut_event_builder(&self) -> CutEventBuilder<'_> {
        CutEventBuilder {
            graph: &self.graph,
            multi_channeling_setup: &self.multi_channeling_setup,
            covariant_cut_representatives: &self.covariant_cut_representatives,
            explicit_orientation_sum_only: self.explicit_orientation_sum_only,
            masses: CutEventMasses::Model(&self.param_builder),
        }
    }

    fn generate_event_for_cut<T: FloatLike>(
        &self,
        event_context: CutEventGenerationContext<'_>,
        t_scaling_solution: &NewtonIterationResult<T>,
        momentum_sample: &MomentumSample<T>,
        cut_id: CutId,
        cut: &FinalizedCut,
    ) -> Result<GenericEvent<T>> {
        self.cut_event_builder().build(
            event_context,
            t_scaling_solution,
            momentum_sample,
            cut_id,
            cut,
        )
    }
}

/// Classifies the sector of one cut family at an arbitrary point: each cut group's representative
/// cut is solved on its own LU root there and its event is classified against either the active
/// selectors or the configured `partition_observable`, without filling any histogram.
struct SectorClassifier<'a, T: FloatLike> {
    events: CutEventBuilder<'a>,
    cuts: &'a TiSlice<CutId, FinalizedCut>,
    cut_esurfaces: &'a TiSlice<CutId, Esurface>,
    family_cuts: &'a TiSlice<FamilyCutId, CutId>,
    masses: &'a EdgeVec<F<T>>,
    e_cm: F<T>,
    model: &'a Model,
    channel_id: Option<SamplingChannelId>,
    rotation: &'a Rotation,
    partition_observable: Option<&'a str>,
    target_key: &'a SectorPartitionKey,
}

impl<T: FloatLike> SectorClassifier<'_, T> {
    /// The family's sector at `point` for `self.target_key`, or `None` when an LU root cannot be
    /// solved there.
    fn classify(
        &self,
        point: &MomentumSample<T>,
        mut runtime: Option<&mut EventProcessingRuntime>,
    ) -> Result<Option<CutMask>> {
        let mut passes = Vec::with_capacity(self.family_cuts.len());
        for &cut in self.family_cuts {
            let identity = RadialRootIdentity::new(format!(
                "observable-sector classification of graph '{}' cut {} rotation {}",
                self.events.graph.name, cut.0, self.rotation.method,
            ));
            let Ok((_, solution)) = self.cut_esurfaces[cut].solve_lu_cut(
                point.loop_moms(),
                point.external_moms(),
                self.masses,
                &self.events.graph.loop_momentum_basis,
                &self.e_cm,
                &mut RadialRootDiagnostics::default(),
                &identity,
            ) else {
                return Ok(None);
            };
            let mut event = self.events.build(
                CutEventGenerationContext {
                    model: self.model,
                    channel_id: self.channel_id,
                },
                &solution,
                point,
                cut,
                &self.cuts[cut],
            )?;
            event.inverse_rotate(self.rotation);
            let key = if let Some(observable_name) = self.partition_observable {
                let runtime = runtime.as_deref_mut().ok_or_else(|| {
                    eyre!(
                        "observable_sectors.partition_observable '{}' requires an active EventProcessingRuntime",
                        observable_name
                    )
                })?;
                runtime
                    .classify_event_for_partition(&mut event, observable_name)?
                    .map(SectorPartitionKey::Observable)
            } else {
                let passes_selectors = runtime
                    .as_deref_mut()
                    .is_none_or(|selectors| selectors.process_event_for_selectors(&mut event));
                passes_selectors.then_some(SectorPartitionKey::Selected)
            };
            passes.push(key.as_ref() == Some(self.target_key));
        }
        Ok(Some(CutMask::from_flags(passes)))
    }
}

/// The graph data that the event of an LU cut is built from.
struct CutEventBuilder<'a> {
    graph: &'a Graph,
    multi_channeling_setup: &'a LmbMultiChannelingSetup,
    covariant_cut_representatives: &'a BTreeMap<isize, isize>,
    explicit_orientation_sum_only: bool,
    masses: CutEventMasses<'a>,
}

/// Where the masses of cut particles are read from.
#[derive(Clone, Copy)]
enum CutEventMasses<'a> {
    /// The model values bound in a parameter builder, which must be real.
    Model(&'a ParamBuilder<f64>),
    /// Real parts bound at warm-up, for classifying events while the parameter builder is
    /// borrowed by an evaluation.
    Real(&'a EdgeVec<Option<F<f64>>>),
}

impl CutEventBuilder<'_> {
    fn build<T: FloatLike>(
        &self,
        event_context: CutEventGenerationContext<'_>,
        t_scaling_solution: &NewtonIterationResult<T>,
        momentum_sample: &MomentumSample<T>,
        cut_id: CutId,
        cut: &FinalizedCut,
    ) -> Result<GenericEvent<T>> {
        let rescaled_momenta =
            momentum_sample.rescaled_loop_momenta(&t_scaling_solution.solution, Subspace::None);

        let mut new_event = GenericEvent::<T>::default();
        new_event.cut_info.cut_id = cut_id.0;
        new_event.cut_info.orientation_id = if self.explicit_orientation_sum_only {
            Some(0)
        } else {
            momentum_sample.sample.orientation
        };
        new_event.cut_info.sampling_channel_id = event_context.channel_id.map(usize::from);
        new_event.cut_info.sampling_channel_edge_ids = event_context
            .channel_id
            .map(|channel_id| {
                let catalogue = self
                    .multi_channeling_setup
                    .sampling_catalogue
                    .as_ref()
                    .ok_or_else(|| {
                        eyre!(
                            "sampling event metadata for graph '{}' requires warm_up",
                            self.graph.name
                        )
                    })?;
                match catalogue.entries.get(channel_id.index()) {
                    Some(super::SamplingCatalogueEntry::Lmb { edges, .. }) => {
                        Ok(Some(edges.iter().copied().collect()))
                    }
                    Some(_) => Ok(None),
                    None => Err(eyre!(
                        "sampling event channel {} is absent from graph '{}'",
                        channel_id.index(),
                        self.graph.name
                    )),
                }
            })
            .transpose()?
            .flatten();
        // Set initial momenta and PDGs for the event
        new_event
            .kinematic_configuration
            .0
            .extend(rescaled_momenta.external_moms().clone());

        let mut incoming_pdgs = self
            .graph
            .underlying
            .iter_edges_of(&self.graph.initial_state_cut)
            .map(|(_, edge_index, edge_data)| {
                edge_data
                    .data
                    .particle()
                    .map(|particle| {
                        let pdg = particle
                            .resolve(event_context.model)
                            .pdg_code
                            .try_into()
                            .expect("PDG code must fit in an isize");
                        (edge_index, pdg)
                    })
                    .ok_or_else(|| {
                        eyre!(
                            "Initial-state cut edge {edge_index:?} in graph {} has no particle specifier",
                            self.graph.name
                        )
                    })
            })
            .collect::<Result<Vec<_>>>()?;
        incoming_pdgs.sort_by_key(|(edge_index, _)| edge_index.0);
        new_event
            .cut_info
            .particle_pdgs
            .0
            .extend(incoming_pdgs.into_iter().map(|(_, pdg)| pdg));

        let initial_state_cut_edges = self.graph.get_edges_in_initial_state_cut();

        for (p, eid, d) in self.graph.iter_edges_of(&cut.cut) {
            if initial_state_cut_edges.contains(&eid) {
                continue;
            }

            let cut_flow = match p {
                HedgePair::Split {
                    source: _,
                    sink: _,
                    split,
                } => split,
                HedgePair::Unpaired { hedge: _, flow } => flow,
                HedgePair::Paired { .. } => {
                    return Err(eyre!(
                        "Found paired edge {eid:?} while building an event for cut {:?} in graph {}",
                        cut.cut,
                        self.graph.name
                    ));
                }
            };

            let mut edge_spatial_momentum = self.graph.loop_momentum_basis.edge_signatures[eid]
                .compute_three_momentum_from_four(
                    rescaled_momenta.loop_moms(),
                    momentum_sample.external_moms(),
                );

            let particle = d.data.particle().ok_or_else(|| {
                eyre!("Cut legs in Local Unitarity must have a particle specifier.")
            })?;
            let edge_pdg: isize = particle
                .resolve(event_context.model)
                .pdg_code
                .try_into()
                .expect("PDG code must fit in an isize");

            let cut_pdg = match cut_flow {
                Flow::Source => edge_pdg,
                Flow::Sink => {
                    edge_spatial_momentum = -edge_spatial_momentum;
                    particle
                        .antiparticle(event_context.model)
                        .resolve(event_context.model)
                        .pdg_code
                        .try_into()
                        .expect("PDG code must fit in an isize")
                }
            };

            let mass_value = match self.masses {
                CutEventMasses::Model(param_builder) => {
                    if let Some(mass) = d.data.mass.value(event_context.model, param_builder) {
                        if !mass.im.is_zero() {
                            return Err(eyre!(
                                "Cut particles should have real-valued masses ({})",
                                edge_pdg
                            ));
                        }
                        Some(mass.re)
                    } else {
                        None
                    }
                }
                CutEventMasses::Real(masses) => masses[eid].map(F::from_ff64),
            };

            let cut_four_momentum = edge_spatial_momentum.into_on_shell_four_momentum(mass_value);

            debug!(
                "event cut leg: edge={eid:?} name={} pair={} graph_orientation={:?} cut_flow={:?} pdg={} p={}",
                d.data.name, p, d.orientation, cut_flow, cut_pdg, cut_four_momentum,
            );

            new_event.kinematic_configuration.1.push(cut_four_momentum);
            new_event.cut_info.particle_pdgs.1.push(
                self.covariant_cut_representatives
                    .get(&cut_pdg)
                    .copied()
                    .unwrap_or(cut_pdg),
            );
        }

        Ok(new_event)
    }
}

impl GraphTerm for CrossSectionGraphTerm {
    fn sampling_setup(&self) -> &LmbMultiChannelingSetup {
        &self.multi_channeling_setup
    }

    fn sampling_setup_mut(&mut self) -> &mut LmbMultiChannelingSetup {
        &mut self.multi_channeling_setup
    }

    fn get_mut_param_builder(&mut self) -> &mut ParamBuilder<f64> {
        &mut self.param_builder
    }

    fn selected_lmb_basis_id(
        &self,
        parameterization_settings: &ParameterizationSettings,
    ) -> Result<LmbIndex> {
        self.multi_channeling_setup.selected_lmb_basis_id(
            &self.multi_channeling_setup.graph.name,
            parameterization_settings,
        )
    }

    fn bind_sampling_bridge<T: FloatLike>(
        &self,
        catalogue: &super::SamplingChannelCatalogue,
        programs: &[super::sampling::selection::SamplingChannelPrograms],
        parameterization_settings: &ParameterizationSettings,
        settings: &RuntimeSettings,
        external_momenta: &[[T; 4]],
        orientation: Option<usize>,
    ) -> Result<SamplingChannelBridge<T>> {
        let e_cm = settings.kinematics.e_cm;
        let parent_lmb = self
            .multi_channeling_setup
            .graph
            .loop_momentum_basis
            .loop_edges
            .iter()
            .map(|edge| edge.0)
            .collect();
        let zero = F::<T>::default().zero();
        let mut context = SamplingChannelCompileContext::new(
            self.multi_channeling_setup.graph.name.clone(),
            parent_lmb,
            parameterization_settings.clone(),
            e_cm,
            self.graph.get_loop_number(),
        );
        context.orientation = orientation;
        if catalogue.named_entries().any(|channel| {
            channel
                .blocks
                .iter()
                .any(|block| !block.target.energy_edge_sets().is_empty())
        }) {
            if self.graph.loop_momentum_basis
                != self.multi_channeling_setup.graph.loop_momentum_basis
            {
                return Err(eyre!(
                    "cross-section surface sampling for graph '{}' requires the master's complete loop/external routing; graph parent {:?}, master '{}' parent {:?}",
                    self.graph.name,
                    self.graph.loop_momentum_basis.loop_edges,
                    self.multi_channeling_setup.graph.name,
                    self.multi_channeling_setup
                        .graph
                        .loop_momentum_basis
                        .loop_edges,
                ));
            }
            if external_momenta.len() != self.graph.loop_momentum_basis.ext_edges.len()
                || external_momenta
                    .iter()
                    .flatten()
                    .any(|value| !value.is_finite())
            {
                return Err(eyre!(
                    "cross-section surface sampling for graph '{}' needs {} finite external four-momenta, received {:?}",
                    self.graph.name,
                    self.graph.loop_momentum_basis.ext_edges.len(),
                    external_momenta
                ));
            }
            let cached_masses = self.real_mass_vec.as_ref().ok_or_else(|| {
                eyre!(
                    "physical-cut sampling for graph '{}' requires warmup mass data",
                    self.graph.name
                )
            })?;
            let masses = self.graph.new_edgevec(|_, edge, _| {
                cached_masses[edge]
                    .map(F::<T>::from_ff64)
                    .unwrap_or_else(|| zero.clone())
            });
            let externals =
                ExternalFourMomenta::from_iter(external_momenta.iter().map(|momentum| {
                    FourMomentum::from_args(
                        F(momentum[0].clone()),
                        F(momentum[1].clone()),
                        F(momentum[2].clone()),
                        F(momentum[3].clone()),
                    )
                }));
            for (cut_group_id, cut_group) in self.cut_group_data.cut_groups.iter_enumerated() {
                if !self.counterterm.cut_group_is_active(cut_group_id) {
                    continue;
                }
                for cut_id in &cut_group.cuts {
                    let surface = &self.cut_esurface[*cut_id];
                    let edges = surface
                        .energies
                        .iter()
                        .map(|edge| edge.0)
                        .sorted()
                        .collect_vec();
                    let selected = catalogue.named_entries().any(|channel| {
                        channel
                            .blocks
                            .iter()
                            .any(|block| block.target.host_cut() == Some(edges.as_slice()))
                    });
                    let cut_ids = context.physical_cut_ids.entry(edges.clone()).or_default();
                    if selected && let Some(previous_id) = cut_ids.first() {
                        let previous = &self.cut_esurface[CutId(*previous_id)];
                        if previous.external_shift.iter().sorted().collect_vec()
                            != surface.external_shift.iter().sorted().collect_vec()
                        {
                            return Err(eyre!(
                                "physical-cut sampling for graph '{}' is ambiguous: cut IDs {} and {} have the same energy edges {:?} but incompatible external shifts {:?} and {:?}",
                                self.graph.name,
                                previous_id,
                                cut_id.0,
                                edges,
                                previous.external_shift,
                                surface.external_shift,
                            ));
                        }
                    }
                    cut_ids.push(cut_id.0);
                    // Equivalent geometries can belong to several raised groups.
                    // Keep their largest derivative packet before deduplicating
                    // the root evaluator; a named profile inherits this bound.
                    context
                        .physical_cut_max_occurrences
                        .entry(edges)
                        .and_modify(|order| {
                            *order = (*order).max(cut_group.related_esurface_group.max_occurence)
                        })
                        .or_insert(cut_group.related_esurface_group.max_occurence);
                }
            }
            let mut host_plans: BTreeMap<CutGroupId, Arc<SamplingLUHostPlan>> = BTreeMap::new();
            for (channel, joint_program) in
                catalogue
                    .entries
                    .iter()
                    .zip(programs)
                    .filter_map(|(entry, programs)| {
                        if let SamplingCatalogueEntry::Named(channel) = entry {
                            Some((channel, &programs.2))
                        } else {
                            None
                        }
                    })
            {
                let parent = &channel.definition.parent_lmb;
                let lmbs = TiVec::from(vec![
                    self.multi_channeling_setup.sampling_parent_lmb(parent)?,
                ]);
                let basis_id = LmbIndex::from(0);
                let lmb = &lmbs[basis_id];
                let frame = self
                    .multi_channeling_setup
                    .lmb_frame_map(lmb, external_momenta)?;
                // LU fixes generation K=0. In an affine native frame L=A K+BQ,
                // its fixed point is BQ; scaling L itself would change the cut.
                let origin = frame
                    .inverse(&vec![zero.0.clone(); 3 * parent.len()], &[])?
                    .coordinates;
                let origin_loops =
                    LoopMomenta::from_iter(origin.as_chunks::<3>().0.iter().map(|v| {
                        ThreeMomentum::new(F(v[0].clone()), F(v[1].clone()), F(v[2].clone()))
                    }));
                for block in &channel.blocks {
                    let energy_sets = block.target.energy_edge_sets();
                    if energy_sets.is_empty() {
                        continue;
                    }
                    // Joint proposals share the canonical source and the
                    // original-equation accuracy gate at physical adoption.
                    if energy_sets.len() > 2 {
                        return Err(eyre!("hosted joint sampling requires exactly two surfaces"));
                    }
                    if context
                        .geometry_maps
                        .contains_key(&block.geometry_key(parent))
                    {
                        continue;
                    }
                    let host_edges = block.target.host_cut().ok_or_else(|| eyre!(
                        "cross-section surface channel '{}' needs at_cut(cut(...), ...) or a preceding phase_space(cut(...)) host for target {:?}",
                        channel.name, block.target))?;
                    let matching_cuts = context
                        .physical_cut_ids
                        .get(host_edges)
                        .into_iter()
                        .flatten()
                        .filter(|id| {
                            channel.definition.on_cut.is_empty()
                                || channel.definition.on_cut.contains(id)
                        })
                        .copied()
                        .map(CutId)
                        .collect_vec();
                    let matching_groups = self
                        .cut_group_data
                        .cut_groups
                        .iter_enumerated()
                        .filter(|(group_id, group)| {
                            self.counterterm.cut_group_is_active(*group_id)
                                && group.cuts.iter().any(|id| matching_cuts.contains(id))
                        })
                        .collect_vec();
                    let [(host_group_id, host_group)] = matching_groups.as_slice() else {
                        return Err(eyre!(
                            "sampling channel '{}' host {:?} must identify one active cut group; matched {:?}, on_cut {:?}",
                            channel.name,
                            host_edges,
                            matching_groups.iter().map(|(id, _)| id).collect_vec(),
                            channel.definition.on_cut
                        ));
                    };
                    let cut_id = *host_group
                        .cuts
                        .iter()
                        .find(|id| matching_cuts.contains(id))
                        .expect("resolved host group contains a matching cut");
                    let host = &self.cut_esurface[cut_id];
                    let active = block
                        .active_lmb
                        .iter()
                        .map(|edge| {
                            LoopIndex(
                                parent
                                    .iter()
                                    .position(|candidate| candidate == edge)
                                    .expect("resolved active parent edge"),
                            )
                        })
                        .collect_vec();
                    let preceding = block
                        .preceding_lmb
                        .iter()
                        .map(|edge| {
                            LoopIndex(
                                parent
                                    .iter()
                                    .position(|candidate| candidate == edge)
                                    .expect("resolved prior parent edge"),
                            )
                        })
                        .collect_vec();
                    let remaining = block
                        .remaining_lmb
                        .iter()
                        .map(|edge| {
                            LoopIndex(
                                parent
                                    .iter()
                                    .position(|candidate| candidate == edge)
                                    .expect("resolved remaining parent edge"),
                            )
                        })
                        .collect_vec();
                    let certify_independent = |surface: &Esurface,
                                               omitted: &[LoopIndex],
                                               role: &str|
                     -> Result<()> {
                        let dependencies = surface
                            .energies
                            .iter()
                            .flat_map(|edge| {
                                let row = lmb.edge_signatures[*edge].internal.to_momtrop_format();
                                omitted.iter().filter_map(move |index| {
                                    (row[index.0] != 0).then_some((
                                        edge.0,
                                        parent[index.0],
                                        row[index.0],
                                    ))
                                })
                            })
                            .collect_vec();
                        if !dependencies.is_empty() {
                            return Err(eyre!(
                                "sampling channel '{}' target {:?}, parent {:?}: {} depends on omitted/active coordinates (energy edge, LMB edge, signed coefficient) {:?}; host {:?}, active {:?}, preceding {:?}, remaining {:?}",
                                channel.name,
                                block.target,
                                parent,
                                role,
                                dependencies,
                                host_edges,
                                block.active_lmb,
                                block.preceding_lmb,
                                block.remaining_lmb
                            ));
                        }
                        Ok(())
                    };
                    let map = if block.target.is_phase_space() {
                        let outside = preceding.iter().chain(&remaining).copied().collect_vec();
                        certify_independent(host, &outside, "phase-space cut")?;
                        // This ray is centered at the actual LU fixed point, not
                        // a generic SOCP center. Only then does t*=R(direction)/r.
                        // Use LU's prepared routing before radial scaling: large
                        // host-null master components must cancel in the fixed
                        // velocity, rather than in each rounded scaled point.
                        let zero_velocity =
                            LoopMomenta::from_iter((0..parent.len()).map(|_| {
                                ThreeMomentum::new(zero.clone(), zero.clone(), zero.clone())
                            }));
                        let value = host
                            .compute_self_and_r_derivative(
                                &zero,
                                &zero_velocity,
                                &origin_loops,
                                &externals,
                                &masses,
                                lmb,
                            )
                            .0;
                        if !value.0.is_finite()
                            || value >= -F::<T>::from_f64(e_cm) * zero.epsilon() * zero.from_i64(64)
                        {
                            return Err(SamplingEvaluationError::UncertainGeometry { detail: format!(
                                "phase-space channel '{}' host {:?} is not certified strictly interior at its LU fixed point BQ={:?}: eta={}; a shifted geometric center cannot retain the LU R/r profile",
                                channel.name, host_edges, origin, value) }.into());
                        }
                        let surface = host.clone();
                        let lmb = lmb.clone();
                        let masses = masses.clone();
                        let externals = externals.clone();
                        let origin_loops = origin_loops.clone();
                        let active = active.clone();
                        let dimension = 3 * active.len();
                        let evaluator = Arc::new(move |direction: &[T], radius: T| {
                            let radius = F(radius);
                            let mut velocity =
                                LoopMomenta::from_iter((0..lmb.loop_edges.len()).map(|_| {
                                    ThreeMomentum::new(radius.zero(), radius.zero(), radius.zero())
                                }));
                            for (&index, v) in
                                active.iter().zip(direction.as_chunks::<3>().0.iter())
                            {
                                velocity[index] = ThreeMomentum::new(
                                    F(v[0].clone()),
                                    F(v[1].clone()),
                                    F(v[2].clone()),
                                );
                            }
                            let (value, derivative) = surface
                                .routed_ray(&velocity, &origin_loops, &externals, &masses, &lmb)
                                .evaluate(&radius);
                            Ok((value.0, derivative.0))
                        });
                        let map =
                            CompiledSamplingMap::ImplicitSurface(ImplicitSurfaceRadialMap::new(
                                dimension,
                                vec![zero.0.clone(); dimension],
                                e_cm * parameterization_settings.b,
                                parameterization_settings.power,
                                evaluator,
                            )?);
                        let translation = block
                            .active_lmb
                            .iter()
                            .flat_map(|edge| {
                                let index = parent
                                    .iter()
                                    .position(|candidate| candidate == edge)
                                    .unwrap();
                                origin[3 * index..3 * index + 3].iter().cloned()
                            })
                            .collect_vec();
                        let matrix = (0..dimension)
                            .map(|i| {
                                (0..dimension)
                                    .map(|j| if i == j { zero.one().0 } else { zero.0.clone() })
                                    .collect()
                            })
                            .collect();
                        CompiledSamplingMap::Affine {
                            map: Box::new(map),
                            frame: SamplingMapAffine::new(matrix, translation)?,
                        }
                    } else {
                        // The physical group owns its representative equation,
                        // including repeated energy occurrences of raised cuts.
                        let representative_cut_id = host_group.cuts[0];
                        let host = &self.cut_esurface[representative_cut_id];
                        certify_independent(
                            host,
                            &active.iter().chain(&remaining).copied().collect_vec(),
                            "host cut",
                        )?;
                        // The full-graph equation includes fixed other-side cut
                        // energies. Resolving only runtime CTs would wrongly omit
                        // direct sampling targets whose subtraction is inactive.
                        let surfaces = energy_sets
                            .iter()
                            .map(|edges| {
                                let surface = self
                                    .sampling_target_surface(cut_id, block.target.cut_side(), edges)
                                    .wrap_err_with(|| {
                                        format!(
                                            "sampling channel '{}' target {:?}",
                                            channel.name, block.target
                                        )
                                    })?;
                                certify_independent(surface, &remaining, "threshold target")?;
                                Ok(surface)
                            })
                            .collect::<Result<Vec<_>>>()?;
                        let subspace = SubspaceData::new_from_parent_basis_edges(
                            &block
                                .active_lmb
                                .iter()
                                .copied()
                                .map(EdgeIndex)
                                .collect_vec(),
                            &self.graph.full_filter(),
                            basis_id,
                            &self.graph,
                            &lmbs,
                        )?;
                        let complement = (0..parent.len())
                            .map(LoopIndex)
                            .filter(|index| !active.contains(index))
                            .collect_vec();
                        let beta = e_cm * parameterization_settings.b;
                        let (fiber, common) = if let [left, right] = surfaces.as_slice() {
                            let (geometry, common) = left.sampling_joint_geometry_in_subspace(
                                right,
                                &subspace,
                                &lmbs,
                                &self.graph,
                                &masses,
                                &externals,
                                &complement,
                            )?;
                            let joint = SharedEnergyJointMap::new(
                                geometry, 3 * complement.len(), F::<T>::from_f64(beta).0,
                                zero.one().0, beta,
                                joint_program.as_ref().ok_or_else(|| eyre!(
                                    "hosted joint channel '{}' has no cached compiled program", channel.name))?.clone(),
                            )?;
                            (CompiledSamplingMap::Joint(joint), Some(common))
                        } else {
                            (
                                CompiledSamplingMap::ImplicitSurface(
                                    surfaces[0].sampling_radial_map_in_subspace(
                                        &subspace,
                                        &lmbs,
                                        &self.graph,
                                        &masses,
                                        &externals,
                                        &complement,
                                        settings,
                                        beta,
                                        parameterization_settings.power,
                                    )?,
                                ),
                                None,
                            )
                        };
                        let required = (0..parent.len())
                            .map(LoopIndex)
                            .filter(|index| {
                                host.energies.iter().any(|edge| {
                                    lmb.edge_signatures[*edge].internal.to_momtrop_format()[index.0]
                                        != 0
                                })
                            })
                            .collect_vec();
                        // Every required column is preceding, and every omitted
                        // column was proved exactly zero before numerical routing.
                        let plan = Arc::new(SamplingLUHostPlan {
                            graph_name: self.graph.name.clone(),
                            cut_group_id: *host_group_id,
                            representative_cut_id,
                            parent_lmb: parent.clone(),
                            required_prior_lmb: required
                                .iter()
                                .map(|index| parent[index.0])
                                .collect(),
                        });
                        let plan = match host_plans.entry(*host_group_id) {
                            std::collections::btree_map::Entry::Occupied(entry) => {
                                if entry.get().as_ref() != plan.as_ref() {
                                    return Err(eyre!(
                                        "sampling host group {} of graph '{}' has incompatible ordered parent/prerequisite plans {:?} and {:?}",
                                        host_group_id.0,
                                        self.graph.name,
                                        entry.get(),
                                        plan
                                    ));
                                }
                                Arc::clone(entry.get())
                            }
                            std::collections::btree_map::Entry::Vacant(entry) => {
                                Arc::clone(entry.insert(plan))
                            }
                        };
                        let host = host.clone();
                        let lmb = lmb.clone();
                        let masses = masses.clone();
                        let externals = externals.clone();
                        let origin = origin.clone();
                        let origin_loops = origin_loops.clone();
                        let spatial = externals
                            .iter()
                            .map(|p| p.spatial.clone())
                            .collect::<crate::momentum::sample::ExternalThreeMomenta<F<T>>>(
                        );
                        let active_dimension = 3 * active.len();
                        let active = active.clone();
                        let preceding = preceding.clone();
                        let transform = Arc::new(move |context: &mut SamplingMapContext<'_, T>| {
                            let raw_prior = context.previous;
                            if raw_prior.len() != 3 * preceding.len() {
                                return Err(eyre!(
                                    "sampling host requires {} declared prior components, received {}",
                                    3 * preceding.len(),
                                    raw_prior.len()
                                ));
                            }
                            // Only signature-certified null directions remain
                            // unspecified here. Their BQ representative cannot
                            // affect either the host root or the target equation.
                            let mut native = origin.clone();
                            for (&index, values) in
                                preceding.iter().zip(raw_prior.as_chunks::<3>().0.iter())
                            {
                                native[3 * index.0..3 * index.0 + 3].clone_from_slice(values);
                            }
                            let prior = required
                                .iter()
                                .flat_map(|index| {
                                    native[3 * index.0..3 * index.0 + 3].iter().cloned()
                                })
                                .collect_vec();
                            let zero = F(native[0].clone()).zero();
                            let prepared = context.prepare_lu_host(
                                &plan,
                                prior,
                                |diagnostics, identity| {
                                    let mut velocity = LoopMomenta::from_iter(
                                        (0..lmb.loop_edges.len()).map(|_| {
                                            ThreeMomentum::new(
                                                zero.clone(),
                                                zero.clone(),
                                                zero.clone(),
                                            )
                                        }),
                                    );
                                    for &index in &required {
                                        let offset = 3 * index.0;
                                        velocity[index] = ThreeMomentum::new(
                                            F(native[offset].clone()) - F(origin[offset].clone()),
                                            F(native[offset + 1].clone())
                                                - F(origin[offset + 1].clone()),
                                            F(native[offset + 2].clone())
                                                - F(origin[offset + 2].clone()),
                                        );
                                    }
                                    // Route the native quotient directly. A fabricated
                                    // complete master point could lose the exact null
                                    // dependence through affine cancellation.
                                    let ray = host.routed_ray(
                                        &velocity,
                                        &origin_loops,
                                        &externals,
                                        &masses,
                                        &lmb,
                                    );
                                    let solution = ray
                                        .solve_lu_cut(&F::from_f64(e_cm), diagnostics, identity)
                                        .map_err(|error| {
                                            SamplingEvaluationError::UncertifiedRoot {
                                                detail: format!("{identity}: {error:?}"),
                                            }
                                        })?;
                                    Ok((ray, solution))
                                },
                            )?;
                            let tau = prepared.solution.solution.clone();
                            let physical_prior = complement
                                .iter()
                                .flat_map(|index| {
                                    native[3 * index.0..3 * index.0 + 3]
                                        .iter()
                                        .zip(&origin[3 * index.0..3 * index.0 + 3])
                                        .map(|(value, origin)| {
                                            let origin = F(origin.clone());
                                            (&origin + &tau * (F(value.clone()) - &origin)).0
                                        })
                                })
                                .collect_vec();
                            let inverse_tau = tau.one() / &tau;
                            let dimension = 3 * active.len();
                            let matrix = (0..dimension)
                                .map(|i| {
                                    (0..dimension)
                                        .map(|j| {
                                            if i == j {
                                                inverse_tau.0.clone()
                                            } else {
                                                zero.0.clone()
                                            }
                                        })
                                        .collect()
                                })
                                .collect();
                            let mut translation = active
                                .iter()
                                .flat_map(|index| {
                                    origin[3 * index.0..3 * index.0 + 3].iter().map(|value| {
                                        ((tau.one() - &inverse_tau) * F(value.clone())).0
                                    })
                                })
                                .collect_vec();
                            if let Some(common) = &common {
                                // The joint kernel emits x=L_active+c0, in the
                                // physical host frame. Compose its -c0 with the
                                // same I/tau pullback; no extra map/host solve.
                                let mut physical_loops =
                                    LoopMomenta::from_iter((0..lmb.loop_edges.len()).map(|_| {
                                        ThreeMomentum::new(zero.clone(), zero.clone(), zero.clone())
                                    }));
                                for (&index, p) in complement
                                    .iter()
                                    .zip(physical_prior.as_chunks::<3>().0.iter())
                                {
                                    physical_loops[index] = ThreeMomentum::new(
                                        F(p[0].clone()),
                                        F(p[1].clone()),
                                        F(p[2].clone()),
                                    );
                                }
                                let offset: ThreeMomentum<F<T>> =
                                    common.compute_momentum(&physical_loops, &spatial);
                                for (value, offset) in translation
                                    .iter_mut()
                                    .zip([offset.px, offset.py, offset.pz])
                                {
                                    *value = (F(value.clone()) - &inverse_tau * offset).0;
                                }
                            }
                            if physical_prior
                                .iter()
                                .chain(&translation)
                                .any(|value| !value.is_finite())
                            {
                                return Err(SamplingEvaluationError::Unrepresentable { operation: "conditional LU frame", detail: format!("nonfinite prepared context or affine translation at t={tau}") }.into());
                            }
                            // This matrix is exactly I/t for a validated positive
                            // root: a constructor failure, including determinant
                            // underflow/overflow, requires native precision rescue.
                            let affine = SamplingMapAffine::new(matrix, translation).map_err(
                                |error| SamplingEvaluationError::Unrepresentable {
                                    operation: "conditional LU Jacobian",
                                    detail: format!(
                                        "could not represent t^(-{dimension}) at t={tau}: {error}"
                                    ),
                                },
                            )?;
                            Ok((physical_prior, affine))
                        });
                        CompiledSamplingMap::Embedded(
                            SamplingMapEmbedding::from_composition(
                                SamplingMapComposition::then(vec![Box::new(fiber)])?,
                                (0..active_dimension).collect(),
                            )?
                            .with_context_transform(transform),
                        )
                    };
                    context.insert_geometry_map(
                        block.target.clone(),
                        parent.clone(),
                        block.active_lmb.clone(),
                        block.preceding_lmb.clone(),
                        map,
                    )?;
                }
            }
        }
        self.multi_channeling_setup
            .compile_sampling_channel_bridge_with_external(
                catalogue,
                programs,
                &context,
                external_momenta,
            )
    }

    fn sampling_channel_is_lmb(
        &self,
        channel_id: SamplingChannelId,
        parameterization_settings: &ParameterizationSettings,
    ) -> Result<bool> {
        self.multi_channeling_setup.sampling_channel_is_lmb(
            channel_id,
            &self.multi_channeling_setup.graph.name,
            parameterization_settings,
        )
    }

    fn sampling_channel_ids(
        &self,
        parameterization_settings: &ParameterizationSettings,
    ) -> Result<Vec<SamplingChannelId>> {
        self.multi_channeling_setup.sampling_channel_ids(
            &self.multi_channeling_setup.graph.name,
            parameterization_settings,
        )
    }

    fn orientation_label(&self, orientation_id: usize) -> Option<String> {
        if self.explicit_orientation_sum_only {
            return (orientation_id == 0).then(|| {
                let n_edges = self
                    .orientations
                    .first()
                    .map(|orientation| orientation.iter().count())
                    .unwrap_or(0);
                "x".repeat(n_edges)
            });
        }

        self.orientations
            .get(resolve_visible_orientation_id(
                &self.orientation_filter,
                orientation_id,
            )?)
            .map(format_orientation_label)
    }

    fn sampling_channel_label(
        &self,
        channel_id: SamplingChannelId,
        parameterization_settings: &ParameterizationSettings,
    ) -> Result<Option<String>> {
        if self.multi_channeling_setup.sampling_channel_is_lmb(
            channel_id,
            &self.multi_channeling_setup.graph.name,
            parameterization_settings,
        )? {
            Ok(Some(format_sampling_channel_label(
                &self.multi_channeling_setup.sampling_channel_edge_ids(
                    channel_id,
                    &self.multi_channeling_setup.graph.name,
                    parameterization_settings,
                )?,
            )))
        } else {
            Ok(Some(self.multi_channeling_setup.sampling_channel_label(
                channel_id,
                &self.multi_channeling_setup.graph.name,
                parameterization_settings,
            )?))
        }
    }

    fn warm_up(&mut self, settings: &RuntimeSettings, model: &Model) -> Result<()> {
        eyre::ensure!(
            self.graph.param_builder.medium_mode == three_dimensional_reps::MediumMode::Vacuum
                || !self.integrand.contains_key(&RepresentationMode::Ltd),
            "LTD supports only vacuum calculations; regenerate this medium integrand with CFF"
        );
        self.multi_channeling_setup.master_edge_masses.invalidate();
        self.multi_channeling_setup.invalidate_sampling();
        self.graph.validate_real_masses(model)?;
        self.estimated_scale = Some(
            self.graph
                .expected_scale(F(settings.kinematics.e_cm), model),
        );

        if self.explicit_orientation_sum_only {
            self.orientation_filter = SubSet::full(self.orientations.len());
        } else {
            self.orientation_filter = SubSet::empty(self.orientations.len());
            for (i, or) in self.orientations.iter_enumerated() {
                if settings.general.orientation_pat.filter(or) {
                    self.orientation_filter.add(i);
                }
            }
            if self.orientation_filter.included_iter().next().is_none() {
                let pattern = settings
                    .general
                    .orientation_pat
                    .pat
                    .as_ref()
                    .map(ToString::to_string)
                    .unwrap_or_else(|| "<empty>".to_string());
                return Err(eyre!(
                    "Runtime orientation pattern {pattern} matched no orientations for graph {}",
                    self.graph.name
                ));
            }
        }

        let externals = settings
            .kinematics
            .externals
            .get_dependent_externals(DependentMomentaConstructor::CrossSection)
            .with_context(|| {
                format!(
                    "Failed to get dependent external momenta for graph {}",
                    self.graph.name
                )
            })?;

        if externals.len() != self.graph.loop_momentum_basis.ext_edges.len() {
            return Err(eyre!(
                "Number Externals supplied in the settings {} do not match number of externals {} in graph {}",
                externals.len(),
                self.graph.loop_momentum_basis.ext_edges.len(),
                self.graph.name
            ));
        }
        self.graph
            .param_builder
            .add_external_four_mom_all_derivatives(&externals);

        let pols = self.graph.param_builder.pairs.polarizations_values(
            &self.graph,
            &externals,
            &[],
            settings.kinematics.externals.get_helicities(),
        )?;
        self.graph.param_builder.pairs.warn_zero_polarizations(
            &self.graph,
            &externals,
            settings.kinematics.externals.get_helicities(),
        )?;

        for (value_index, values) in self.graph.param_builder.values.iter_mut().enumerate() {
            let multiplicative_offset = value_index + 1;
            let mut pol_start = self
                .graph
                .param_builder
                .pairs
                .polarizations
                .value_range
                .start
                * multiplicative_offset;

            for pol in &pols {
                values[pol_start] = *pol;
                pol_start += multiplicative_offset;
            }
        }

        self.graph
            .param_builder
            .m_uv_value(Complex::new_re(F(settings.general.m_uv)));
        self.graph
            .param_builder
            .renormalization_localization_scale_value(Complex::new_re(F(settings
                .general
                .renormalization_localization_scale)));
        self.graph
            .param_builder
            .mu_r_sq_value(Complex::new_re(F(settings.general.mu_r_sq())));
        self.graph
            .param_builder
            .inverse_temperature_value(Complex::new_re(F(settings.general.inverse_temperature)));
        self.graph
            .param_builder
            .numerator_sampling_scale_value(Complex::new_re(F(settings
                .general
                .numerator_sampling_scale)));
        self.graph.param_builder.update_model_values(model)?;
        self.graph
            .validate_medium_parameters(model, settings.general.inverse_temperature)?;
        let generated_representations = self
            .denominator_hsurfaces
            .iter()
            .map(|(representation, _)| *representation)
            .collect_vec();
        let selected_representations = settings
            .stability
            .levels
            .iter()
            .map(|level| level.resolved_representation(&generated_representations))
            .collect::<Result<HashSet<_>>>()?;
        for (representation, surfaces) in &self.denominator_hsurfaces {
            if selected_representations.contains(representation) {
                self.graph
                    .validate_denominator_hsurfaces(model, &externals, surfaces)?;
            }
        }

        self.param_builder = self.graph.param_builder.clone();
        self.multi_channeling_setup
            .warm_up_masses(settings, model)?;
        self.real_mass_vec = Some(self.graph.new_edgevec(|edge, _, _| {
            edge.mass_value(model, &self.param_builder)
                .map(|mass| mass.re)
        }));

        self.observable_sectors.invalidate();
        let sector_settings = &settings.subtraction.observable_sectors;
        if sector_settings.enabled && !settings.subtraction.disable_threshold_subtraction {
            if let Some(name) = &sector_settings.partition_observable
                && !settings.observables.contains_key(name)
            {
                return Err(ObservableSectorSetupError::UnknownPartitionObservable {
                    name: name.clone(),
                })
                .wrap_err_with(|| {
                    format!(
                        "graph '{}' cannot use observable-sectored threshold subtraction",
                        self.graph.name
                    )
                });
            }
            let thresholds = self
                .counterterm
                .thresholds
                .iter_enumerated()
                .map(|(cut_group_id, (left, right))| CutGroupThresholds {
                    left: &left.raw,
                    right: &right.raw,
                    default_subspaces: &self.counterterm.subspaces[cut_group_id],
                    variant_subspaces: self
                        .counterterm
                        .variant_subspaces
                        .as_ref()
                        .map(|variants| &variants[cut_group_id]),
                })
                .collect();
            let runtime = ObservableSectorRuntime::try_new(
                ObservableSectorGraph {
                    graph: &self.graph,
                    all_lmbs: &self.lmbs,
                    cuts: &self.cuts,
                    cut_esurfaces: &self.cut_esurface,
                    cut_groups: &self.cut_group_data.cut_groups,
                    active_cut_groups: &self.counterterm.active_cut_groups,
                    thresholds,
                    metadata_registry: self.counterterm.metadata_registry.as_ref(),
                    orientations: &self.orientations,
                    orientation_filter: &self.orientation_filter,
                    selects_orientations: !self.explicit_orientation_sum_only
                        && matches!(
                            settings.general.evaluator_method,
                            EvaluatorMethod::SingleParametric
                        ),
                },
                sector_settings
                    .multichannel_scale
                    .unwrap_or(settings.kinematics.e_cm),
            )
            .wrap_err_with(|| {
                format!(
                    "graph '{}' cannot use observable-sectored threshold subtraction",
                    self.graph.name
                )
            })?;
            self.observable_sectors.set(runtime);
        }

        Ok(())
    }

    fn prepare_physical_overlaps(
        &mut self,
        sample: &MomentumSample<ArbPrec>,
        mut context: GraphTermEvaluationContext<'_, '_, ArbPrec>,
    ) -> Result<Option<TiVec<CutGroupId, Option<LUSharedOverlaps<ArbPrec>>>>> {
        if context.settings.subtraction.observable_sectors.enabled
            && self
                .observable_sectors
                .as_ref()
                .is_some_and(|sectors| !sectors.has_any_active_threshold())
        {
            return Ok(None);
        }
        let masses = self.graph.get_real_mass_vector(context.model);
        let e_cm = F::from_f64(context.settings.kinematics.e_cm);
        let mut representatives = Vec::new();
        for (cut_group_id, group) in self.cut_group_data.cut_groups.iter_enumerated() {
            if !self.counterterm.cut_group_is_active(cut_group_id) {
                continue;
            }
            let cut_id = group.cuts[0];
            // The center prescription uses the complete physical equation in
            // the generation parent for every channel, including bare raw input.
            // Native evaluation keeps its existing host adoption and root owner.
            let identity = RadialRootIdentity::new(format!(
                "canonical physical overlap graph '{}' cut group {}",
                self.graph.name, cut_group_id.0,
            ));
            let (_, solution) = self.cut_esurface[cut_id]
                .solve_lu_cut(
                    sample.loop_moms(),
                    sample.external_moms(),
                    &masses,
                    &self.graph.loop_momentum_basis,
                    &e_cm,
                    &mut context.evaluation_metadata.radial_root_diagnostics,
                    &identity,
                )
                .map_err(|error| SamplingEvaluationError::UncertifiedRoot {
                    detail: format!("{identity}: {error:?}"),
                })?;
            if let Some(runtime) = context.event_processing_runtime.as_deref_mut()
                && runtime.has_selectors()
            {
                let mut event = self.generate_event_for_cut(
                    CutEventGenerationContext {
                        model: context.model,
                        channel_id: context.sampling_channel,
                    },
                    &solution,
                    sample,
                    cut_id,
                    &self.cuts[cut_id],
                )?;
                if !runtime.process_event_for_selectors(&mut event) {
                    continue;
                }
            }
            representatives.push((
                cut_group_id,
                sample.rescaled_loop_momenta(&solution.solution, Subspace::None),
            ));
        }
        self.counterterm
            .prepare_shared_overlaps(
                &representatives
                    .iter()
                    .map(|(cut, sample)| (*cut, sample))
                    .collect_vec(),
                &self.graph,
                &masses,
                &self.lmbs,
                context.settings,
                context.rotation,
                None,
            )
            .map(Some)
    }

    fn evaluate<T: FloatLike>(
        &mut self,
        momentum_sample: &MomentumSample<T>,
        mut context: GraphTermEvaluationContext<'_, '_, T>,
    ) -> Result<GraphEvaluationResult<T>> {
        let orientations =
            momentum_sample.orientations(&self.orientation_filter, &self.orientations);

        // let mut all_cut_result = Complex::new_re(momentum_sample.zero());
        let masses = self.graph.get_real_mass_vector(context.model);
        let hel = context.settings.kinematics.externals.get_helicities();
        let mut cut_results: TiVec<CutGroupId, Vec<Complex<F<T>>>> =
            ti_vec![Vec::new(); self.cut_group_data.cut_groups.len()];
        let mut cut_threshold_counterterms = ti_vec![
            Complex::new_re(momentum_sample.zero());
            self.cut_group_data.cut_groups.len()
        ];
        let mut deferred_cut_evaluations = Vec::new();
        let mut differential_result = GraphEvaluationResult::zero(momentum_sample.zero());
        let mut accepted_event_group = GenericEventGroup::default();

        crate::debug_tags!(#integration, #sample, #inspect;
            "loop moms: {}",
            momentum_sample.loop_moms()
        );

        // Host authentication, rotation and directed reconciliation are sampling
        // overhead even though adoption happens at the physical boundary. Charge
        // the entire interval on success and error; ordinary LU solves stay here.
        let adoption_start = Instant::now();
        let adopted_hosts = (|| {
            let mut adopted = BTreeMap::new();
            for host in context.prepared_lu_hosts {
                let plan = &host.plan;
                if host.source.graph_id != context.graph_id
                    || plan.graph_name != self.graph.name
                    || Some(host.source.generating_channel) != context.sampling_channel
                    || Some(host.source.target_channel) != context.sampling_channel
                {
                    return Err(eyre!(
                        "LU host source {:?} / plan {:?} does not belong to graph {} '{}' selected channel {:?}",
                        host.source,
                        plan,
                        context.graph_id,
                        self.graph.name,
                        context.sampling_channel
                    ));
                }
                let group = self
                    .cut_group_data
                    .cut_groups
                    .get(plan.cut_group_id)
                    .ok_or_else(|| eyre!("LU host claims unknown cut group {:?}", plan))?;
                if !self.counterterm.cut_group_is_active(plan.cut_group_id)
                    || group.cuts.first() != Some(&plan.representative_cut_id)
                {
                    return Err(eyre!(
                        "LU host claims incompatible active representative {:?}",
                        plan
                    ));
                }
                let Some(SamplingCatalogueEntry::Named(channel)) = self
                    .multi_channeling_setup
                    .sampling_catalogue
                    .as_ref()
                    .and_then(|catalogue| {
                        catalogue
                            .entries
                            .get(host.source.generating_channel.index())
                    })
                else {
                    return Err(eyre!(
                        "LU host {:?} has no selected named channel definition",
                        plan
                    ));
                };
                if channel.definition.parent_lmb != plan.parent_lmb {
                    return Err(eyre!(
                        "LU host parent {:?} does not match selected channel definition '{}' parent {:?}",
                        plan.parent_lmb,
                        channel.name,
                        channel.definition.parent_lmb
                    ));
                }
                let surface = &self.cut_esurface[plan.representative_cut_id];
                let native_lmb = self
                    .multi_channeling_setup
                    .sampling_parent_lmb(&plan.parent_lmb)?;
                let required = plan
                    .parent_lmb
                    .iter()
                    .enumerate()
                    .filter(|(index, _)| {
                        surface.energies.iter().any(|edge| {
                            native_lmb.edge_signatures[*edge]
                                .internal
                                .to_momtrop_format()[*index]
                                != 0
                        })
                    })
                    .map(|(_, edge)| *edge)
                    .collect_vec();
                if plan.required_prior_lmb != required || host.prior.len() != 3 * required.len() {
                    return Err(eyre!(
                        "LU host has incompatible canonical prerequisites {:?}; actual {:?}",
                        plan,
                        required
                    ));
                }
                // The context retains the compiled child path as provenance.
                // Here authenticate the physical consumer against the existing
                // resolved catalogue, without inventing a second wrapper traversal.
                let declared_host = channel.blocks.iter().any(|block| {
                    !block.target.is_phase_space()
                        && required
                            .iter()
                            .all(|edge| block.preceding_lmb.contains(edge))
                        && block.target.host_cut().is_some_and(|edges| {
                            group.cuts.iter().any(|id| {
                                (channel.definition.on_cut.is_empty()
                                    || channel.definition.on_cut.contains(&id.0))
                                    && self.cut_esurface[*id]
                                        .energies
                                        .iter()
                                        .map(|edge| edge.0)
                                        .sorted()
                                        .eq(edges.iter().copied())
                            })
                        })
                });
                if !declared_host {
                    return Err(eyre!(
                        "LU host {:?} is not a declared consumer of selected channel definition '{}'",
                        plan,
                        channel.name
                    ));
                }
                if host.prior.iter().any(|value| !value.is_finite()) {
                    return Err(SamplingEvaluationError::Unrepresentable {
                        operation: "LU host adoption",
                        detail: format!("nonfinite retained prerequisites for {plan:?}"),
                    }
                    .into());
                }
                let canonical = context
                    .canonical_sample
                    .ok_or_else(|| eyre!("LU host adoption requires its retained canonical row"))?;
                if canonical.graph_id != context.graph_id
                    || canonical.channel_id != context.sampling_channel
                    || canonical
                        .prepared_lu_hosts
                        .iter()
                        .filter(|original| {
                            original.plan == host.plan && original.source == host.source
                        })
                        .count()
                        != 1
                {
                    return Err(eyre!(
                        "LU host {:?} has no unique matching authority in its canonical graph/channel row",
                        host.source
                    ));
                }
                // Payload remains in the original source frame through all
                // sample rotations. Rotate its affine coefficients exactly once.
                let ray = host.ray.rotate(context.rotation);
                let zero = momentum_sample.zero();
                let center = LoopMomenta::from_iter(
                    (0..momentum_sample.loop_moms().0.len())
                        .map(|_| ThreeMomentum::new(zero.clone(), zero.clone(), zero.clone())),
                );
                let completed = surface.routed_ray(
                    momentum_sample.loop_moms(),
                    &center,
                    momentum_sample.external_moms(),
                    &masses,
                    &self.graph.loop_momentum_basis,
                );
                // Physical attempts materialize the canonical draw; a native
                // sampling bridge is not needed merely to recover its budget.
                let budget = F::<T>::from_f64(context.sampling_accuracy_budget);
                // This worst-case exponent covers every host-null pulled-back
                // block. It does not certify complete threshold/joint density.
                let dimension_bound = 3 * (plan.parent_lmb.len() - required.len());
                ray.verify_lu_candidate(&completed, &host.solution, dimension_bound, &budget)
                    .wrap_err_with(|| {
                        format!(
                            "graph '{}' host {:?}, source {:?}, rotation {}",
                            self.graph.name, plan, host.source, context.rotation.method
                        )
                    })?;
                for block in &channel.blocks {
                    let energy_sets = block.target.energy_edge_sets();
                    let [left, right] = energy_sets.as_slice() else {
                        continue;
                    };
                    let Some(host_edges) = block.target.host_cut() else {
                        continue;
                    };
                    let Some(cut_id) = group.cuts.iter().find(|id| {
                        (channel.definition.on_cut.is_empty()
                            || channel.definition.on_cut.contains(&id.0))
                            && self.cut_esurface[**id]
                                .energies
                                .iter()
                                .map(|edge| edge.0)
                                .sorted()
                                .eq(host_edges.iter().copied())
                    }) else {
                        continue;
                    };
                    let targets = [
                        self.sampling_target_surface(*cut_id, block.target.cut_side(), left)?,
                        self.sampling_target_surface(*cut_id, block.target.cut_side(), right)?,
                    ];
                    let original_host = canonical
                        .prepared_lu_hosts
                        .iter()
                        .find(|original| {
                            original.plan == host.plan && original.source == host.source
                        })
                        .expect("unique canonical host authenticated above");
                    // Use the same rounded scalar rescaling as physical LU.
                    // Enclosing mathematical tau*K would miss that rounding.
                    // The canonical source is never remapped in a native attempt.
                    let canonical_point = canonical.sample.rotate(context.rotation, 0, 0);
                    let canonical_loops = canonical_point
                        .loop_moms()
                        .rescale(&original_host.solution.solution, Subspace::None);
                    let native_loops = momentum_sample
                        .loop_moms()
                        .rescale(&host.solution.solution, Subspace::None);
                    let cached_masses = self
                        .real_mass_vec
                        .as_ref()
                        .ok_or_else(|| eyre!("joint host alignment requires warmup mass data"))?;
                    let canonical_masses = self.graph.new_edgevec(|_, edge, _| {
                        cached_masses[edge]
                            .map(F::<ArbPrec>::from_ff64)
                            .unwrap_or_else(|| F::<ArbPrec>::default().zero())
                    });
                    let original = |target: &Esurface| {
                        target.evaluate_routed_enclosed(
                            &canonical_point.one(),
                            &canonical_loops,
                            canonical_point.external_moms(),
                            &canonical_masses,
                            &self.graph.loop_momentum_basis,
                        )
                    };
                    let materialized = |target: &Esurface| {
                        target.evaluate_routed_enclosed(
                            &momentum_sample.one(),
                            &native_loops,
                            momentum_sample.external_moms(),
                            &masses,
                            &self.graph.loop_momentum_basis,
                        )
                    };
                    // Original h/z are preserved at finite host residual. The
                    // second half-budget is a generic on-cut requirement, not
                    // a replacement of either equation by a cut identity or a
                    // bound on arbitrary CT multipliers/raised derivative jets.
                    EsurfaceRay::<T>::verify_normal_alignment(
                        [original(targets[0])?, original(targets[1])?],
                        [materialized(targets[0])?, materialized(targets[1])?],
                        materialized(surface)?,
                        context.sampling_accuracy_budget,
                    )
                    .wrap_err_with(|| {
                        format!(
                            "graph '{}' channel '{}' target {:?}, host {:?}, rotation {}",
                            self.graph.name,
                            channel.name,
                            block.target,
                            plan,
                            context.rotation.method,
                        )
                    })?;
                }
                if adopted
                    .insert(plan.cut_group_id, (ray, host.solution.clone()))
                    .is_some()
                {
                    return Err(eyre!(
                        "multiple authoritative LU hosts for cut group {:?}",
                        plan
                    ));
                }
            }
            Ok::<_, eyre::Report>(adopted)
        })();
        if !context.prepared_lu_hosts.is_empty() {
            context.evaluation_metadata.parameterization_time += adoption_start.elapsed();
        }
        let mut adopted_hosts = adopted_hosts?;

        // Record every active cut root at each precision, even if another cut fails. A
        // later cut then retains its own lower-precision baseline for roundoff rescue.
        let mut lu_solutions = BTreeMap::new();
        let mut lu_root_errors = Vec::new();
        for (cut_group_id, cut_group) in self.cut_group_data.cut_groups.iter_enumerated() {
            if !self.counterterm.cut_group_is_active(cut_group_id) {
                continue;
            }
            let representative_esurface = &self.cut_esurface[cut_group.cuts[0]];

            crate::debug_tags!(#integration, #cut, #inspect;
                "representative esurface: {:#?}",
                representative_esurface
            );

            // A physical LU cut needs an isolated positive root with a finite, positive
            // Jacobian. Validate the bracket and root before constructing any cut kinematics.
            let identity = RadialRootIdentity::new(format!(
                "LU cut graph '{}' cut group {} probe rotation {}",
                self.graph.name, cut_group_id.0, context.rotation.method,
            ));
            let prepared_cut = if let Some(prepared) = adopted_hosts.remove(&cut_group_id) {
                prepared
            } else {
                match representative_esurface.solve_lu_cut(
                    momentum_sample.loop_moms(),
                    momentum_sample.external_moms(),
                    &masses,
                    &self.graph.loop_momentum_basis,
                    &F::from_f64(context.settings.kinematics.e_cm),
                    &mut context.evaluation_metadata.radial_root_diagnostics,
                    &identity,
                ) {
                    Ok(solution) => solution,
                    Err(error) => {
                        crate::debug_tags!(#integration, #cut, #solver;
                            graph = %self.graph.name,
                            cut_group_id = cut_group_id.0,
                            edges = ?representative_esurface.energies,
                            error = ?error,
                            "LU radial root requires precision escalation"
                        );
                        // Use the existing residue-failure path so a recoverable numerical
                        // failure is retried at higher precision and remains marked NaN at the
                        // final level, without exposing invalid cut kinematics to the evaluator.
                        lu_root_errors.push(format!(
                            "Could not solve LU cut group {} of graph '{}', edges {:?}: {:?}",
                            cut_group_id.0,
                            self.graph.name,
                            representative_esurface.energies,
                            error,
                        ));
                        continue;
                    }
                }
            };

            crate::debug_tags!(#integration, #cut, #solver;
                "solution: {:?}",
                prepared_cut
            );

            lu_solutions.insert(cut_group_id, prepared_cut);
        }
        if !lu_root_errors.is_empty() {
            context
                .evaluation_metadata
                .record_threshold_counterterm_error(lu_root_errors.join("\n"));
            differential_result.integrand_result = Complex::new_re(F::from_f64(f64::NAN));
            return Ok(differential_result);
        }

        let observable_sectors = self.observable_sectors.as_ref();
        let partition_observable = context
            .settings
            .subtraction
            .observable_sectors
            .partition_observable
            .as_deref();
        let mut sector_keys: BTreeMap<CutGroupId, Option<SectorPartitionKey>> = BTreeMap::new();
        for (cut_group_id, cut_group) in self.cut_group_data.cut_groups.iter_enumerated() {
            let max_occurrence = cut_group.related_esurface_group.max_occurence;
            let sector_families = observable_sectors.and_then(|sectors| {
                sectors
                    .group_cut(cut_group_id)
                    .map(|_| sectors.family_orientations(cut_group_id, orientations))
            });
            let mut family_pass_one = Vec::new();
            if !self.counterterm.cut_group_is_active(cut_group_id) {
                let zero = Complex::new_re(momentum_sample.zero());
                for _ in 1..=max_occurrence {
                    cut_results[cut_group_id].push(zero.clone());
                }
                cut_threshold_counterterms[cut_group_id] = zero;
                continue;
            }
            crate::debug_tags!(#integration, #cut;
                "\n =====START EVALUATION FOR CUT GROUP {}=====",
                cut_group_id.0
            );
            let (ray, solution) = lu_solutions
                .remove(&cut_group_id)
                .expect("all active LU cut roots were validated before evaluation");

            let prepared_event = prepare_buffered_event(
                context.settings,
                context.rotation,
                context.event_processing_runtime.as_deref_mut(),
                || {
                    let mut generated = self.generate_event_for_cut::<T>(
                        CutEventGenerationContext {
                            model: context.model,
                            // Mapped sampling channels have already been mapped into the
                            // parent frame; preserve their canonical id in event
                            // metadata without routing the momenta through the
                            // default-sampling LMB reinterpretation path.
                            channel_id: context.sampling_channel,
                        },
                        &solution,
                        momentum_sample,
                        self.cut_group_data.cut_groups[cut_group_id].cuts[0],
                        &self.cuts[self.cut_group_data.cut_groups[cut_group_id].cuts[0]],
                    )?;
                    generated.inverse_rotate(context.rotation);
                    Ok(generated)
                },
            )?;
            differential_result.generated_event_count += prepared_event.generated_event_count;
            differential_result.accepted_event_count += prepared_event.accepted_event_count;
            differential_result.event_processing_time += prepared_event.event_processing_time;

            let partition_key = if !prepared_event.selectors_pass {
                None
            } else if observable_sectors.is_some()
                && let Some(name) = partition_observable
            {
                let runtime = context.event_processing_runtime.as_deref().ok_or_else(|| {
                    eyre!(
                        "observable_sectors.partition_observable '{}' requires an active EventProcessingRuntime",
                        name
                    )
                })?;
                if !runtime.has_observable(name) {
                    return Err(eyre!(
                        "observable_sectors.partition_observable '{}' is not configured under [observables]",
                        name
                    ));
                }
                prepared_event
                    .partition_key
                    .map(SectorPartitionKey::Observable)
            } else {
                Some(SectorPartitionKey::Selected)
            };

            if let Some(sectors) = observable_sectors
                && sectors.group_cut(cut_group_id).is_some()
            {
                // The selector or partition-observable decision of this cut group defines its
                // membership in Eq. (1).
                sector_keys.insert(cut_group_id, partition_key.clone());
            }

            if partition_key.is_none() {
                let zero = Complex::new_re(momentum_sample.zero());
                for _ in 1..=max_occurrence {
                    cut_results[cut_group_id].push(zero.clone());
                }
                cut_threshold_counterterms[cut_group_id] = zero;
                continue;
            }

            let accepted_event = prepared_event.buffered_event;
            let mut bare_cut_total = Complex::new_re(momentum_sample.zero());
            let threshold_counterterm_weights = Vec::with_capacity(max_occurrence);
            let mut kinematic_point = LUCTKinematicPoint::new(momentum_sample.clone());
            // The sampling partition multiplies the fully subtracted graph
            // outside this LU calculation, after raised-residue derivatives.
            // It is distinct from overlap-group multichanneling internal to
            // threshold subtraction and is common to every cut at this point.
            for num_esurfaces in 1..=max_occurrence {
                let dual_shape = if num_esurfaces > 1 {
                    Some(HyperDual::<F<T>>::new(
                        self.cut_group_data.dual_shapes[num_esurfaces - 2].clone(),
                    ))
                } else {
                    None
                };

                let (tstar, h_function, esurface_derivatives, rescaled_momenta) =
                    if let Some(dual_shape) = dual_shape {
                        let dual_t_for_integrand =
                            dual_shape.variable(0, solution.solution.clone());
                        let dual_h_function = h_dual(
                            &dual_t_for_integrand,
                            None,
                            None,
                            &context.settings.lu_h_function,
                        );
                        let dual_momenta_for_integrand = momentum_sample
                            .loop_moms()
                            .rescale_with_hyper_dual(&dual_t_for_integrand, None);

                        let dual_shape_for_esurface =
                            HyperDual::<F<T>>::new(simple_n_deriv_shape(num_esurfaces));

                        let dual_t_for_esurface =
                            dual_shape_for_esurface.variable(0, solution.solution.clone());
                        // Reuse the exact represented equation whose root was
                        // accepted above. Integrand momentum jets remain on their
                        // existing independent shape and kinematic owner.
                        let dual_e_surface = ray.evaluate_dual(&dual_t_for_esurface);

                        let mut momentum_sample_with_duals = momentum_sample.clone();
                        momentum_sample_with_duals.sample.dual_loop_moms =
                            Some(dual_momenta_for_integrand);

                        (
                            DualOrNot::Dual(dual_t_for_integrand),
                            DualOrNot::Dual(dual_h_function),
                            DualOrNot::Dual(dual_e_surface),
                            momentum_sample_with_duals,
                        )
                    } else {
                        let h_function = h(
                            &solution.solution,
                            None,
                            None,
                            &context.settings.lu_h_function,
                        );
                        let rescaled_momenta = momentum_sample
                            .rescaled_loop_momenta(&solution.solution, Subspace::None);

                        (
                            DualOrNot::NonDual(solution.solution.clone()),
                            DualOrNot::NonDual(h_function),
                            DualOrNot::NonDual(solution.derivative_at_solution.clone()),
                            rescaled_momenta,
                        )
                    };

                debug!("tstar: {}", tstar);
                debug!("h(tstar): {}", h_function);
                debug!("esurface derivative at tstar: {}", esurface_derivatives);

                let lu_params = LUParams { h_function, tstar };

                if !context.settings.subtraction.disable_threshold_subtraction
                    || observable_sectors.is_some()
                {
                    kinematic_point
                        .dualized_momentum_sample_cache
                        .push(rescaled_momenta.clone());
                    kinematic_point
                        .lu_cut_parameter_cache
                        .push(lu_params.clone());
                    kinematic_point
                        .lu_cut_esurface_values
                        .push(esurface_derivatives.clone());
                }

                let params = T::get_parameters(
                    &mut self.param_builder,
                    (
                        context.settings.general.enable_cache,
                        context.settings.general.debug_cache,
                    ),
                    &self.graph,
                    &rescaled_momenta,
                    hel,
                    &context.settings.additional_params(),
                    None,
                    None,
                    Some(&lu_params),
                );
                let cut_index = CutCFFIndex {
                    lu_cut_order: Some(num_esurfaces),
                    left_threshold_order: None,
                    right_threshold_order: None,
                };

                let Some(evaluator) = self
                    .integrand
                    .get_mut(&context.representation)
                    .expect("validated generated representation")[cut_group_id]
                    .get_mut(&cut_index)
                else {
                    // Another representation or a localized threshold term
                    // can require this shared LU derivative packet. Keep its
                    // geometry above, while the absent primary residue is zero.
                    cut_results[cut_group_id].push(Complex::new_re(momentum_sample.zero()));
                    continue;
                };
                let pass_two_evaluator =
                    &mut self.cut_group_data.pass_two_evaluators[num_esurfaces - 1];
                let bare_contribution = if let Some(families) = &sector_families {
                    // Each family's orientations carry their own Eq. (5) weights (which are
                    // `HyperDual` jets in `t` for raised LU poles) known only once every cut
                    // group is classified; defer pass two so the weights multiply pass one before
                    // taking the residue derivatives.
                    drop(params);
                    for (family, family_orientations) in families {
                        let params = T::get_parameters(
                            &mut self.param_builder,
                            (
                                context.settings.general.enable_cache,
                                context.settings.general.debug_cache,
                            ),
                            &self.graph,
                            &rescaled_momenta,
                            hel,
                            &context.settings.additional_params(),
                            None,
                            None,
                            Some(&lu_params),
                        );
                        let pass_one = evaluator
                            .evaluate(
                                params,
                                *family_orientations,
                                context.settings,
                                context.evaluation_metadata,
                            )?
                            .pop()
                            .ok_or_else(|| eyre!("Evaluator returned no cut result"))?;
                        family_pass_one.push(DeferredFamilyPassOne {
                            family: *family,
                            order_index: num_esurfaces - 1,
                            pass_one,
                            esurface_derivatives: esurface_derivatives.clone(),
                        });
                    }
                    Complex::new_re(momentum_sample.zero())
                } else {
                    evaluate_lu_cut_residue(
                        evaluator,
                        pass_two_evaluator,
                        params,
                        orientations,
                        esurface_derivatives,
                        context.settings,
                        context.evaluation_metadata,
                    )?
                };
                bare_cut_total += bare_contribution.clone();
                cut_results[cut_group_id].push(bare_contribution);
            }

            deferred_cut_evaluations.push(DeferredCutEvaluation {
                cut_group_id,
                kinematic_point,
                bare_cut_total,
                threshold_counterterm_weights,
                accepted_event,
                partition_key,
                family_pass_one,
                max_occurrence,
            });
        }

        // Observable sectors: weight each family's pass-one jet and run pass two now that every
        // cut group's partition cell, and hence the sector of every family, is known.
        let mut sector_masks_by_key: BTreeMap<SectorPartitionKey, Vec<CutMask>> = BTreeMap::new();
        if let Some(sectors) = observable_sectors {
            for deferred in &deferred_cut_evaluations {
                if let Some(key) = deferred.partition_key.as_ref() {
                    sector_masks_by_key
                        .entry(key.clone())
                        .or_insert_with(|| sectors.sectors_for_key(&sector_keys, key));
                }
            }
        }
        let sector_masses =
            observable_sectors.map(|_| self.graph.get_real_mass_vector(context.model));
        let sector_surfaces = sector_masses.as_ref().map(|masses| EsurfaceValues {
            cut_esurfaces: &self.cut_esurface,
            lmb: &self.graph.loop_momentum_basis,
            masses,
        });
        if let (Some(sectors), Some(sector_surfaces)) = (observable_sectors, &sector_surfaces) {
            for deferred in &mut deferred_cut_evaluations {
                let target_key = deferred
                    .partition_key
                    .as_ref()
                    .expect("deferred cut evaluation always has an active partition key");
                let masks = &sector_masks_by_key[target_key];
                let mut bare_by_order =
                    vec![Complex::new_re(momentum_sample.zero()); deferred.max_occurrence];
                for entry in deferred.family_pass_one.drain(..) {
                    let weight = ResidueSector::new(
                        sectors,
                        entry.family,
                        deferred.cut_group_id,
                        masks[entry.family],
                    )
                    .residue_weight(
                        deferred.kinematic_point.sample_for_order(entry.order_index),
                        sector_surfaces,
                    )?;
                    if !dual_or_not_is_finite(&weight) {
                        context
                            .evaluation_metadata
                            .record_threshold_counterterm_error(format!(
                                "graph '{}' cut group {} has a non-finite observable-sector residue weight",
                                self.graph.name, deferred.cut_group_id.0,
                            ));
                        differential_result.integrand_result =
                            Complex::new_re(F::from_f64(f64::NAN));
                        return Ok(differential_result);
                    }
                    let weighted_pass_one = multiply_dual_or_not_complex(
                        entry.pass_one,
                        &dual_or_not_real_to_complex(&weight),
                    );
                    let residue = evaluate_lu_pass_two(
                        &mut self.cut_group_data.pass_two_evaluators[entry.order_index],
                        weighted_pass_one,
                        entry.esurface_derivatives,
                        context.evaluation_metadata,
                    );
                    bare_by_order[entry.order_index] += residue;
                }
                let bare_total = bare_by_order
                    .iter()
                    .fold(Complex::new_re(momentum_sample.zero()), |total, value| {
                        total + value
                    });
                deferred.bare_cut_total = bare_total;
                cut_results[deferred.cut_group_id] = bare_by_order;
            }
        }

        let needs_any_thresholds = if context.settings.subtraction.disable_threshold_subtraction {
            false
        } else if let Some(sectors) = observable_sectors {
            match context
                .settings
                .subtraction
                .observable_sectors
                .counterterm_sector
            {
                ObservableSectorLocalization::Sample => deferred_cut_evaluations.iter().any(|d| {
                    let key = d
                        .partition_key
                        .as_ref()
                        .expect("deferred cut evaluation always has an active partition key");
                    let masks = &sector_masks_by_key[key];
                    sectors
                        .family_orientations(d.cut_group_id, orientations)
                        .into_iter()
                        .any(|(family, _)| {
                            ResidueSector::new(sectors, family, d.cut_group_id, masks[family])
                                .has_any_subtracted_threshold()
                        })
                }),
                ObservableSectorLocalization::Counterterm => deferred_cut_evaluations
                    .iter()
                    .any(|d| sectors.cut_group_has_active_threshold(d.cut_group_id)),
            }
        } else {
            true
        };
        let shared_overlaps = if !needs_any_thresholds {
            ti_vec![None; self.cut_group_data.cut_groups.len()]
        } else {
            let deferred_points = deferred_cut_evaluations
                .iter()
                .map(|deferred| {
                    (
                        deferred.cut_group_id,
                        deferred.kinematic_point.representative_sample(),
                    )
                })
                .collect_vec();
            self.counterterm.prepare_shared_overlaps(
                &deferred_points,
                &self.graph,
                &self.graph.get_real_mass_vector(context.model),
                &self.lmbs,
                context.settings,
                context.rotation,
                Some(context.canonical_sample
                    .filter(|row| row.graph_id == context.graph_id)
                    .and_then(|row| row.physical_overlaps.as_deref())
                    .ok_or_else(|| eyre!("physical graph '{}' requires its original-source overlap authority", self.graph.name))?),
            )?
        };

        for deferred in deferred_cut_evaluations {
            let cut_group_id = deferred.cut_group_id;
            let record_threshold_decomposition = deferred.accepted_event.is_some()
                && context.settings.general.store_additional_weights_in_event
                && self.counterterm.metadata_registry.is_some();
            let counterterm_evaluation = if !needs_any_thresholds {
                LUCountertermEvaluation {
                    total: Complex::new_re(momentum_sample.zero()),
                    components: record_threshold_decomposition.then(Vec::new),
                }
            } else if let (Some(sectors), Some(sector_surfaces)) =
                (observable_sectors, &sector_surfaces)
            {
                let target_key = deferred
                    .partition_key
                    .as_ref()
                    .expect("deferred cut evaluation always has an active partition key");
                let masks = &sector_masks_by_key[target_key];
                let mut evaluation = LUCountertermEvaluation {
                    total: Complex::new_re(momentum_sample.zero()),
                    components: record_threshold_decomposition.then(Vec::new),
                };
                for (family, family_orientations) in
                    sectors.family_orientations(cut_group_id, orientations)
                {
                    let mut sample_weights;
                    let mut projected_weights;
                    let weights: &mut dyn ThresholdCountertermWeights<T> = match context
                        .settings
                        .subtraction
                        .observable_sectors
                        .counterterm_sector
                    {
                        ObservableSectorLocalization::Sample => {
                            let residue =
                                ResidueSector::new(sectors, family, cut_group_id, masks[family]);
                            if !residue.has_any_subtracted_threshold() {
                                continue;
                            }
                            sample_weights = SampleSectorWeights {
                                residue,
                                surfaces: sector_surfaces,
                            };
                            &mut sample_weights
                        }
                        ObservableSectorLocalization::Counterterm => {
                            if !sectors.cut_group_has_active_threshold(cut_group_id) {
                                continue;
                            }
                            let classifier = SectorClassifier {
                                events: CutEventBuilder {
                                    graph: &self.graph,
                                    multi_channeling_setup: &self.multi_channeling_setup,
                                    covariant_cut_representatives: &self
                                        .covariant_cut_representatives,
                                    explicit_orientation_sum_only: self
                                        .explicit_orientation_sum_only,
                                    masses: CutEventMasses::Real(
                                        self.real_mass_vec.as_ref().ok_or_else(|| {
                                            eyre!("observable sectors require warm-up masses")
                                        })?,
                                    ),
                                },
                                cuts: &self.cuts,
                                cut_esurfaces: &self.cut_esurface,
                                family_cuts: sectors.family_cuts(family),
                                masses: sector_surfaces.masses,
                                e_cm: F::from_f64(context.settings.kinematics.e_cm),
                                model: context.model,
                                channel_id: context.sampling_channel,
                                rotation: context.rotation,
                                partition_observable,
                                target_key,
                            };
                            let event_runtime = &mut context.event_processing_runtime;
                            projected_weights = ProjectedSectorWeights {
                                runtime: sectors,
                                family,
                                cut_group: cut_group_id,
                                surfaces: sector_surfaces,
                                classify: move |star: &MomentumSample<T>| {
                                    classifier.classify(star, event_runtime.as_deref_mut())
                                },
                            };
                            &mut projected_weights
                        }
                    };
                    let family_evaluation = self.counterterm.evaluate(
                        &deferred.kinematic_point,
                        cut_group_id,
                        &self.lmbs,
                        &self.graph,
                        sector_surfaces.masses,
                        context.rotation,
                        context.settings,
                        context.representation,
                        &mut self.param_builder,
                        family_orientations,
                        context.evaluation_metadata,
                        record_threshold_decomposition,
                        shared_overlaps[cut_group_id].as_ref(),
                        Some(weights),
                    )?;
                    evaluation.total += family_evaluation.total;
                    if let (Some(components), Some(family_components)) =
                        (evaluation.components.as_mut(), family_evaluation.components)
                    {
                        components.extend(family_components);
                    }
                }
                evaluation
            } else {
                self.counterterm.evaluate(
                    &deferred.kinematic_point,
                    cut_group_id,
                    &self.lmbs,
                    &self.graph,
                    &self.graph.get_real_mass_vector(context.model),
                    context.rotation,
                    context.settings,
                    context.representation,
                    &mut self.param_builder,
                    orientations,
                    context.evaluation_metadata,
                    record_threshold_decomposition,
                    shared_overlaps[cut_group_id].as_ref(),
                    None,
                )?
            };
            let threshold_decomposition = counterterm_evaluation.components.map(|components| {
                let mut decomposition = GenericThresholdCountertermEventInfo {
                    original: Complex::new_re(momentum_sample.zero()),
                    components,
                };
                decomposition.original = deferred.bare_cut_total.clone();
                decomposition
            });
            let ct_result = if let Some(decomposition) = &threshold_decomposition {
                decomposition.components.iter().fold(
                    Complex::new_re(momentum_sample.zero()),
                    |total, component| total + &component.weighted,
                )
            } else {
                counterterm_evaluation.total
            };

            let mut threshold_counterterm_weights = deferred.threshold_counterterm_weights;
            threshold_counterterm_weights.push(ct_result.clone());
            cut_threshold_counterterms[cut_group_id] = ct_result;

            if let Some(mut event) = deferred.accepted_event {
                let threshold_counterterm_total = threshold_counterterm_weights
                    .iter()
                    .fold(Complex::new_re(momentum_sample.zero()), |acc, value| {
                        acc + value.clone()
                    });
                event.weight = deferred.bare_cut_total.clone() + threshold_counterterm_total;

                if context.settings.general.store_additional_weights_in_event {
                    event
                        .additional_weights
                        .weights
                        .insert(AdditionalWeightKey::Original, deferred.bare_cut_total);
                    for (subset_index, threshold_counterterm) in
                        threshold_counterterm_weights.into_iter().enumerate()
                    {
                        event.additional_weights.weights.insert(
                            AdditionalWeightKey::ThresholdCounterterm { subset_index },
                            threshold_counterterm,
                        );
                    }
                    if let Some(decomposition) = threshold_decomposition {
                        event.weight = decomposition.total();
                        event.additional_weights.threshold_counterterms = Some(decomposition);
                    }
                }

                accepted_event_group.push(event);
            }
        }

        let mut all_cut_result = Complex::new_re(momentum_sample.zero());
        for ((cut_id, result), ct_result) in cut_results
            .iter_enumerated()
            .zip(cut_threshold_counterterms.iter())
        {
            let mut total_bare_contribution = Complex::new_re(momentum_sample.zero());
            for (i, bare_contribution) in result.iter().enumerate() {
                debug!(
                    "cut {} contribution with {} esurfaces: {:+16e}",
                    cut_id.0,
                    i + 1,
                    bare_contribution
                );

                total_bare_contribution += bare_contribution;
            }
            debug!(
                "total bare contribution for cut {}: {:+16e}",
                cut_id.0, total_bare_contribution
            );

            all_cut_result += total_bare_contribution;

            debug!(
                "threshold counterterm for cut {}: {:+16e}",
                cut_id.0, ct_result
            );
            all_cut_result += ct_result;
        }

        let resolved_integral_unit = context
            .settings
            .general
            .integral_unit
            .resolve_for_cross_section(
                self.graph.initial_state_cut.iter_edges(&self.graph).count(),
            );
        let flux_factor = if context.settings.general.disable_flux_factor {
            momentum_sample.one()
        } else {
            match momentum_sample.external_moms().len() {
                1 => {
                    let energy = momentum_sample.external_moms()[ExternalIndex::from(0)]
                        .temporal
                        .value
                        .clone();
                    let flux = feynkit_kinematics::InitialStateFlux::Decay { energy }
                        .denominator(|value| value.sqrt());
                    momentum_sample.one() / flux
                }
                2 => {
                    let mom_1 = &(momentum_sample.external_moms()[ExternalIndex::from(0)]);
                    let mom_2 = &(momentum_sample.external_moms()[ExternalIndex::from(1)]);
                    let mass_factor = self
                        .graph
                        .initial_state_cut
                        .iter_edges(&self.graph)
                        .map(|(_, e)| match &e.data.mass {
                            crate::graph::edge::EdgeMass::Zero => {
                                Complex::new_re(momentum_sample.zero())
                            }
                            mass => mass
                                .value(context.model, &self.param_builder)
                                .expect("initial-state mass has a validated model value"),
                        })
                        .fold(Complex::new_re(momentum_sample.one()), |acc, mass| {
                            acc * &mass * &mass
                        })
                        .re;

                    let f = feynkit_kinematics::InitialStateFlux::Scattering {
                        momentum_dot: mom_1.dot(mom_2),
                        mass_squared_product: mass_factor,
                    }
                    .denominator(|value| value.sqrt());

                    momentum_sample.one() / f
                        * barn_conversion_factor(resolved_integral_unit, momentum_sample.one())
                }
                _ => unimplemented!(
                    "Flux factor for more than 3 or more incoming particles not implemented yet"
                ),
            }
        };

        let final_result = all_cut_result * flux_factor.clone();

        if context.settings.should_buffer_generated_events() {
            let flux_factor = Complex::new_re(flux_factor);
            for event in accepted_event_group.iter_mut() {
                event.apply_multiplicative_factor(&flux_factor);
                if !event.additional_weights.weights.is_empty() {
                    event.additional_weights.weights.insert(
                        AdditionalWeightKey::FullMultiplicativeFactor,
                        flux_factor.clone(),
                    );
                }
            }

            if !accepted_event_group.is_empty() {
                differential_result.event_groups.push(accepted_event_group);
            }
        }

        debug!(
            "{}",
            format!(
                "final result for graph: {}, {:+16e}",
                self.graph.name, final_result
            )
            .red()
        );

        differential_result.integrand_result = final_result;
        Ok(differential_result)
    }
    fn name(&self) -> String {
        self.graph.name.clone()
    }

    fn get_graph(&self) -> &Graph {
        &self.graph
    }

    fn get_num_orientations(&self) -> usize {
        if self.explicit_orientation_sum_only {
            return 1;
        }

        filtered_orientation_count(&self.orientation_filter, &self.orientations)
    }

    fn production_orientation_keys(&self) -> &[String] {
        &self.production_orientation_keys
    }

    fn selected_production_orientation_keys(&self) -> Vec<&str> {
        if self.orientation_filter.is_full() {
            self.production_orientation_keys
                .iter()
                .map(String::as_str)
                .collect()
        } else {
            self.orientation_filter
                .included_iter()
                .map(|id| self.production_orientation_keys[id.0].as_str())
                .collect()
        }
    }

    fn get_tropical_sampler(&self) -> &momtrop::SampleGenerator<3> {
        unimplemented!(
            "Don't know how to generate subgraph table for forward scattering graphs yet"
        )
    }

    fn get_real_mass_vector(&self) -> Result<EdgeVec<Option<F<f64>>>> {
        self.real_mass_vec
            .as_ref()
            .cloned()
            .ok_or_else(|| eyre!("real mass vector is not initialized; call warm_up first"))
    }
}

impl HasIntegrand for CrossSectionIntegrand {
    fn create_grid(&self) -> Grid<F<f64>> {
        create_grid(self)
    }

    fn name(&self) -> String {
        self.data.name.clone()
    }

    fn evaluate_sample(
        &mut self,
        sample: &Sample<F<f64>>,
        model: &Model,
        wgt: F<f64>,
        _iter: usize,
        use_f128: bool,
        max_eval: Complex<F<f64>>,
    ) -> Result<EvaluationResult> {
        let result = evaluate_sample(self, model, sample, wgt, _iter, use_f128, max_eval);

        debug!(result = ?result,"Evaluating");

        result
    }

    fn get_n_dim(&self) -> usize {
        assert!(
            self.settings
                .sampling
                .get_parameterization_settings()
                .is_some(),
            "Tropical smapling not implemented for cross sections yet"
        );

        assert!(
            self.data
                .graph_terms
                .iter()
                .map(|term| term.graph.get_loop_number())
                .all_equal()
        );

        self.data.graph_terms[0].graph.get_loop_number() * 3
    }
}
