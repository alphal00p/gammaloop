use crate::integrands::process::EvaluationTarget;
use crate::utils::test_utils::ModelFixtureExt;
use feynkit_generator::GenerationType;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::Cursor;
use std::path::PathBuf;
use std::sync::Arc;
use std::time::{SystemTime, UNIX_EPOCH};

use crate::cff::{CutCFFIndex, Esurface};
use crate::graph::Graph;
use crate::graph::autogen::Autogen;
use crate::graph::feynman_graph::FeynmanGraph;
use crate::graph::threshold_counterterms::{
    THRESHOLD_COUNTERTERM_SCHEMA_VERSION, ThresholdCountertermCut, ThresholdCountertermMultiplier,
    ThresholdCountertermSpec, ThresholdCountertermThreshold, ThresholdCountertermVariant,
};
use crate::initialisation::test_initialise;
use crate::integrands::evaluation::{EvaluationResult, StabilityStatus};
use crate::integrands::process::cross_section::CrossSectionGraphTerm;
use crate::integrands::process::evaluators::lane_batch;
use crate::integrands::process::sampling::maps::SamplingEvaluationError;
use crate::integrands::process::{ProcessIntegrand, ProcessIntegrandImpl};
use crate::model::Model;
use crate::momentum::ThreeMomentum;
use crate::momentum::sample::LoopMomenta;
use crate::observables::{
    QuantitySettings, SelectorSettings, ThresholdCountertermComponentOccurrence,
};
use crate::processes::threshold_counterterms::{
    ThresholdCountertermComponentKind, ThresholdCountertermMetadataRegistry,
    ThresholdCountertermSide, ThresholdCountertermVariantId,
};
use crate::processes::{CrossSection, CutGroupId, CutId, ProcessDefinition};
use crate::settings::global::{CompilationMode, GenerationSettings};
use crate::settings::runtime::{Precision, RotationSetting, StabilityLevelSetting};
use crate::settings::{GlobalSettings, RuntimeSettings};
use crate::subtraction::lu_counterterm::CanonicalPrecision;
use crate::utils::newton_solver::{
    NewtonIterationResult, RadialRootDiagnostics, RadialRootIdentity, SafeguardedNewtonError,
};
use crate::utils::{ArbPrec, F, FloatLike, SamplingFloat};
use crate::{DependentMomentaConstructor, GammaLoopContextContainer};
use linnet::half_edge::involution::EdgeIndex;
use spenso::algebra::complex::Complex;
use symbolica::numerical_integration::Sample;
use symbolica::state::State;

const TRIPLE_DOTTED_BUBBLE: &str =
    include_str!("../../../../tests/resources/graphs/ir_safe_thresholds/triple_dotted_bubble.dot");
const SCALARS_2P_3P_MODEL: &str =
    include_str!("../../../../assets/models/json/scalars/scalars_2p_3p.json");
const RAISED_VARIANT_NAME: &str = "raised_order_two";
const FIVE_MASSLESS_LINES: &str = r#"digraph five_massless_lines {
    final_state="scalar_0,scalar_0,scalar_0,scalar_0,scalar_0";
    projector=1;
    node [num=1];
    edge [particle="scalar_0", num=1];
    ext [style=invis];
    ext -> left [id=5 is_cut=0 particle="scalar_1"];
    right -> ext [id=6 is_cut=0 particle="scalar_1"];
    left -> right [id=0 lmb_id=0];
    left -> right [id=1 lmb_id=1];
    left -> right [id=2 lmb_id=2];
    left -> right [id=3 lmb_id=3];
    left -> right [id=4];
}"#;

struct TemporaryDirectory(PathBuf);

impl TemporaryDirectory {
    fn new(prefix: &str) -> Self {
        let unique = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = std::env::temp_dir().join(format!(
            "gammalooprs-{prefix}-{}-{unique}",
            std::process::id()
        ));
        fs::create_dir_all(&path).unwrap();
        Self(path)
    }
}

impl Drop for TemporaryDirectory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn runtime_settings() -> RuntimeSettings {
    let mut runtime: RuntimeSettings = toml::from_str(
        r#"
[kinematics]
e_cm = 5.0

[kinematics.externals]
type = "constant"

[kinematics.externals.data]
momenta = [[5.0, 0.0, 0.0, 0.0]]
helicities = ["summed_averaged"]
"#,
    )
    .unwrap();
    runtime.general.generate_events = true;
    runtime.general.store_additional_weights_in_event = true;
    runtime
}

fn generation_settings() -> GenerationSettings {
    let mut settings = GenerationSettings::default();
    settings.uv.softct = false;
    settings.uv.subtract_uv = false;
    settings.threshold_subtraction.enable_thresholds = true;
    settings.threshold_subtraction.check_esurface_at_generation = false;
    settings.threshold_subtraction.skip_thresholds_that_are_cuts = false;
    settings
        .threshold_subtraction
        .assume_positive_external_energies = false;
    settings
}

fn generation_pool() -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .stack_size(256 * 1024 * 1024)
        .build()
        .unwrap()
}

fn preprocess_graph(
    graph: Graph,
    model: &Model,
    generation: &GenerationSettings,
    runtime: &RuntimeSettings,
) -> CrossSection {
    let definition = ProcessDefinition::from_graph_list(
        std::slice::from_ref(&graph),
        GenerationType::CrossSection,
        model,
    )
    .unwrap();
    let mut cross_section =
        CrossSection::from_graph_list("raised_cross_section".to_string(), vec![graph]).unwrap();
    cross_section
        .preprocess(
            model,
            &definition,
            generation,
            runtime.into(),
            &generation_pool(),
        )
        .unwrap();
    cross_section
}

#[test]
fn ltd_cross_section_rejects_runtime_coincident_poles_after_reload() -> eyre::Result<()> {
    use crate::{
        integrands::process::MomentumSpaceEvaluationInput, momentum::ThreeMomentum,
        settings::runtime::StabilityLevelSetting,
    };
    use three_dimensional_reps::RepresentationMode::{Cff, Ltd};

    test_initialise()?;
    for representations in [vec![Ltd, Cff], vec![Cff, Ltd]] {
        for shared_mass_parameter in [false, true] {
            let mut model = Model::from_json(SCALARS_2P_3P_MODEL)?;
            model.set_fixture_values([("mass_scalar_1", Complex::new_re(F(1.0)))])?;
            model.set_fixture_values([("mass_scalar_2", Complex::new_re(F(2.0)))])?;
            let mut graph_text =
                include_str!("../../../../tests/resources/graphs/bubble_dot_1t1b_compact.dot")
                    .to_owned();
            if !shared_mass_parameter {
                graph_text =
                    graph_text.replace("v2 -> v4 [id=2]", "v2 -> v4 [id=2, particle=scalar_2]");
            }
            let mut graphs = Graph::from_dot(&graph_text, &model)?;
            assert_eq!(graphs.len(), 1);
            let graph = graphs.remove(0);
            let mut generation = generation_settings();
            generation.three_dimensional_representations = representations.clone();
            generation.uv.local_uv_cts_from_expanded_4d_integrands = true;
            generation.uv.generate_integrated = false;
            generation.evaluator.compile = false;
            generation.threshold_subtraction.enable_thresholds = false;
            let mut runtime = runtime_settings();
            runtime.subtraction.disable_threshold_subtraction = true;
            runtime.stability.rotation_axis.clear();
            runtime.stability.levels = vec![StabilityLevelSetting::default_double()];
            let mut cross_section = preprocess_graph(graph, &model, &generation, &runtime);
            let definition =
                ProcessDefinition::from_cross_section_graphs(&cross_section.supergraphs, &model)?;
            cross_section.build_integrand(
                &model,
                &definition,
                &GlobalSettings {
                    generation,
                    ..Default::default()
                },
                (&runtime).into(),
                &generation_pool(),
            )?;
            let input = MomentumSpaceEvaluationInput {
                loop_momenta: vec![ThreeMomentum::new(F(0.35), F(0.27), F(0.63))],
                integrator_weight: F(1.0),
                graph_id: Some(0),
                group_id: None,
                orientation: None,
                channel_id: None,
            };
            let integrand = cross_section.integrand.as_mut().unwrap();
            integrand.warm_up(&model)?;
            let initial = integrand.evaluate_momentum_configuration(&model, &input, false)?;
            assert!(!initial.evaluation_metadata.is_nan);
            assert!(initial.integrand_result.re.0.is_finite());
            assert!(initial.integrand_result.im.0.is_finite());
            assert!(
                initial.integrand_result.re.0.abs() + initial.integrand_result.im.0.abs() > 0.0
            );

            let save_root = TemporaryDirectory::new("ltd-runtime-coincident-poles");
            cross_section.save(&save_root.0, true)?;
            let mut state_bytes = Vec::new();
            State::export(&mut state_bytes)?;
            let state_map = State::import(&mut Cursor::new(state_bytes), None)?;
            let context = GammaLoopContextContainer {
                model: &Arc::new(model.clone()),
                state_map: &state_map,
            };
            // Without raised poles the state keeps the original, untagged layout.
            assert!(
                !save_root
                    .0
                    .join("raised_cross_section/integrand/format.toml")
                    .exists()
            );
            let mut loaded = CrossSection::load(save_root.0.join("raised_cross_section"), context)?;
            for integrand in [
                cross_section.integrand.as_mut().unwrap(),
                loaded.integrand.as_mut().unwrap(),
            ] {
                // The stored generated medium mode is authoritative, including
                // after reload and when numerical temperature parameters vanish.
                for mode in [
                    three_dimensional_reps::MediumMode::ThermodynamicEquilibrium,
                    three_dimensional_reps::MediumMode::ZeroTemperatureEquilibrium,
                ] {
                    let mut incompatible = integrand.clone();
                    let ProcessIntegrand::CrossSection(payload) = &mut incompatible else {
                        unreachable!()
                    };
                    payload.settings.general.inverse_temperature = 0.0;
                    for term in &mut payload.data.graph_terms {
                        term.graph.param_builder.medium_mode = mode;
                    }
                    let error = incompatible.warm_up(&model).unwrap_err();
                    assert!(error.to_string().contains("LTD supports only vacuum"));
                }
                for mass in [1.0, -1.0] {
                    model.set_fixture_values([("mass_scalar_2", Complex::new_re(F(mass)))])?;
                    for selection in [None, Some(Cff), Some(Ltd)] {
                        integrand.get_mut_settings().stability.levels =
                            vec![StabilityLevelSetting {
                                three_dimensional_representation: selection,
                                ..StabilityLevelSetting::default_double()
                            }];
                        let warm_up = integrand.warm_up(&model);
                        if !shared_mass_parameter && selection.unwrap_or(representations[0]) == Ltd
                        {
                            assert!(
                                warm_up
                                    .unwrap_err()
                                    .to_string()
                                    .contains("vanishes for every loop momentum")
                            );
                        } else {
                            // Selecting CFF alone must not validate unused LTD denominators.
                            // Coinciding CFF cut groups are a separate existing limitation.
                            warm_up?;
                            if shared_mass_parameter {
                                let result = integrand
                                    .evaluate_momentum_configuration(&model, &input, false)?;
                                assert!(!result.evaluation_metadata.is_nan);
                                for (actual, expected) in [
                                    (result.integrand_result.re.0, initial.integrand_result.re.0),
                                    (result.integrand_result.im.0, initial.integrand_result.im.0),
                                ] {
                                    assert!(
                                        (actual - expected).abs()
                                            <= 1e-12 * actual.abs().max(expected.abs())
                                    );
                                }
                            }
                        }
                    }
                    integrand.get_mut_settings().stability.levels = [Cff, Ltd]
                        .into_iter()
                        .map(|representation| StabilityLevelSetting {
                            three_dimensional_representation: Some(representation),
                            ..StabilityLevelSetting::default_double()
                        })
                        .collect();
                    if shared_mass_parameter {
                        integrand.warm_up(&model)?;
                    } else {
                        assert!(
                            integrand
                                .warm_up(&model)
                                .unwrap_err()
                                .to_string()
                                .contains("vanishes for every loop momentum")
                        );
                    }
                }
                model.set_fixture_values([("mass_scalar_2", Complex::new_re(F(2.0)))])?;
                integrand.warm_up(&model)?;
            }
        }
    }
    Ok(())
}

fn assert_every_discovered_cut_is_grouped(cross_section: &CrossSection) {
    let graph = &cross_section.supergraphs[0];
    let grouped_cut_ids = graph
        .derived_data
        .cut_group_data
        .cut_groups
        .iter()
        .flat_map(|group| group.cuts.iter().map(|cut_id| cut_id.0))
        .collect::<BTreeSet<_>>();
    assert_eq!(
        grouped_cut_ids,
        (0..graph.cuts.len()).collect::<BTreeSet<_>>(),
        "every discovered process-valid cut must remain in the numerical LU evaluation",
    );
}

/// Materialize a constant-multiplier directive for every physical association belonging to the
/// one raised threshold on each side of the middle cut group. Deriving these identities from the
/// legacy preprocessing keeps this synthetic regression independent of incidental edge ordering.
fn target_directives_from_legacy(cross_section: &CrossSection) -> ThresholdCountertermSpec {
    let graph = &cross_section.supergraphs[0];
    let resolved = graph
        .derived_data
        .resolved_threshold_counterterms
        .as_ref()
        .unwrap();
    assert!(resolved.legacy_equivalent);
    let target_groups = resolved
        .cross_section_cut_groups
        .iter()
        .filter(|group| !group.left.is_empty() && !group.right.is_empty())
        .collect::<Vec<_>>();
    assert_eq!(
        target_groups.len(),
        1,
        "the synthetic serial topology must have one cut group with CTs on both sides",
    );
    let target_group = target_groups[0];
    assert_eq!(target_group.left.len(), 1);
    assert_eq!(target_group.right.len(), 1);

    let mut cuts = BTreeMap::<Vec<EdgeIndex>, BTreeMap<Vec<EdgeIndex>, Vec<EdgeIndex>>>::new();
    for variant_id in target_group.left.iter().chain(&target_group.right) {
        let variant = &resolved.variants[*variant_id];
        assert_eq!(variant.raised_esurface_group.max_occurence, 2);
        assert_eq!(variant.subspace_loop_count, 1);
        assert!(
            variant
                .associations
                .iter()
                .all(|association| association.eligible)
        );
        for association in &variant.associations {
            cuts.entry(association.cut_edges.clone())
                .or_default()
                .insert(
                    association.threshold_edges.clone(),
                    association
                        .subspace
                        .get_lmb(graph.derived_data.lmbs.as_ref().unwrap())
                        .loop_edges
                        .raw
                        .clone(),
                );
        }
    }

    let counterterm = |parent_lmb| ThresholdCountertermVariant {
        name: Some(RAISED_VARIANT_NAME.to_string()),
        subspace: None,
        parent_lmb: Some(parent_lmb),
        group_id: None,
        disable: false,
        multiplier: Some(ThresholdCountertermMultiplier {
            expression: "2".to_string(),
            function_map: Default::default(),
            symmetrize: false,
            opaque_derivatives: true,
        }),
    };
    ThresholdCountertermSpec {
        schema_version: THRESHOLD_COUNTERTERM_SCHEMA_VERSION,
        function_map: Default::default(),
        cuts: cuts
            .into_iter()
            .map(|(edges, thresholds)| ThresholdCountertermCut {
                edges,
                thresholds: thresholds
                    .into_iter()
                    .map(|(edges, parent_lmb)| ThresholdCountertermThreshold {
                        edges,
                        counterterms: vec![counterterm(parent_lmb)],
                    })
                    .collect(),
            })
            .collect(),
    }
}

fn target_variants(
    cross_section: &CrossSection,
) -> (
    CutGroupId,
    ThresholdCountertermVariantId,
    ThresholdCountertermVariantId,
) {
    let resolved = cross_section.supergraphs[0]
        .derived_data
        .resolved_threshold_counterterms
        .as_ref()
        .unwrap();
    let targets =
        resolved
            .cross_section_cut_groups
            .iter_enumerated()
            .filter_map(|(cut_group_id, group)| {
                let left =
                    group.left.iter().copied().find(|variant_id| {
                        resolved.variants[*variant_id].name == RAISED_VARIANT_NAME
                    });
                let right =
                    group.right.iter().copied().find(|variant_id| {
                        resolved.variants[*variant_id].name == RAISED_VARIANT_NAME
                    });
                left.zip(right)
                    .map(|(left, right)| (cut_group_id, left, right))
            })
            .collect::<Vec<_>>();
    assert_eq!(targets.len(), 1);
    targets[0]
}

fn single_indices(side: ThresholdCountertermSide) -> BTreeSet<CutCFFIndex> {
    [1, 2]
        .into_iter()
        .flat_map(|threshold_order| {
            [1, 2].into_iter().map(move |lu_cut_order| CutCFFIndex {
                left_threshold_order: (side == ThresholdCountertermSide::Left)
                    .then_some(threshold_order),
                right_threshold_order: (side == ThresholdCountertermSide::Right)
                    .then_some(threshold_order),
                lu_cut_order: Some(lu_cut_order),
            })
        })
        .collect()
}

fn iterated_indices() -> BTreeSet<CutCFFIndex> {
    [1, 2]
        .into_iter()
        .flat_map(|left_threshold_order| {
            [1, 2].into_iter().flat_map(move |right_threshold_order| {
                [1, 2].into_iter().map(move |lu_cut_order| CutCFFIndex {
                    left_threshold_order: Some(left_threshold_order),
                    right_threshold_order: Some(right_threshold_order),
                    lu_cut_order: Some(lu_cut_order),
                })
            })
        })
        .collect()
}

fn component_ids_for_target(
    metadata: &ThresholdCountertermMetadataRegistry,
    cut_group_id: CutGroupId,
    left_variant_id: ThresholdCountertermVariantId,
    right_variant_id: ThresholdCountertermVariantId,
) -> BTreeSet<usize> {
    metadata
        .components
        .iter()
        .filter(|component| component.cut_group_id == Some(cut_group_id.0))
        .filter(|component| match component.variant_ids.as_slice() {
            [variant_id] => *variant_id == left_variant_id.0 || *variant_id == right_variant_id.0,
            [left, right] => *left == left_variant_id.0 && *right == right_variant_id.0,
            _ => false,
        })
        .map(|component| component.component_id)
        .collect()
}

fn assert_runtime_decomposition(
    results: &[EvaluationResult],
    metadata: &ThresholdCountertermMetadataRegistry,
    target_component_ids: &BTreeSet<usize>,
) -> BTreeMap<usize, BTreeSet<CutCFFIndex>> {
    let mut event_count = 0;
    let mut observed_target_components = BTreeSet::new();
    let mut observed_target_occurrences = BTreeMap::<usize, BTreeSet<CutCFFIndex>>::new();
    for result in results {
        assert!(!result.evaluation_metadata.is_nan);
        assert!(result.integrand_result.re.0.is_finite());
        assert!(result.integrand_result.im.0.is_finite());
        for event in result
            .event_groups
            .iter()
            .flat_map(|event_group| event_group.iter())
        {
            event_count += 1;
            let decomposition = event
                .additional_weights
                .threshold_counterterms
                .as_ref()
                .expect("the generalized path must record threshold components");
            assert_eq!(event.weight, decomposition.total());
            for component in &decomposition.components {
                let component_metadata = &metadata.components[component.component_id];
                assert_eq!(component_metadata.component_id, component.component_id);
                assert_eq!(
                    component_metadata.variant_ids.len(),
                    component.multiplier_values.len(),
                );
                assert!(component.weighted.re.0.is_finite());
                assert!(component.weighted.im.0.is_finite());
                if !target_component_ids.contains(&component.component_id) {
                    continue;
                }

                observed_target_components.insert(component.component_id);
                assert!(!component.evaluation_skipped);
                let bare = component.bare.as_ref().unwrap();
                assert!(bare.re.0.is_finite() && bare.im.0.is_finite());
                assert!(
                    component
                        .multiplier_values
                        .iter()
                        .all(|value| *value == F(2.0))
                );
                assert_eq!(
                    component.effective_multiplier,
                    F(if component_metadata.kind.variant_count() == 1 {
                        2.0
                    } else {
                        4.0
                    }),
                );
                let ThresholdCountertermComponentOccurrence::LocalUnitarity {
                    left_threshold_order,
                    right_threshold_order,
                    lu_cut_order,
                    ..
                } = component.occurrence
                else {
                    panic!("cross-section threshold components must have LU provenance")
                };
                observed_target_occurrences
                    .entry(component.component_id)
                    .or_default()
                    .insert(CutCFFIndex {
                        left_threshold_order,
                        right_threshold_order,
                        lu_cut_order,
                    });
            }
        }
    }
    assert!(event_count > 0, "the fixed samples must generate events");
    assert_eq!(&observed_target_components, target_component_ids);
    observed_target_occurrences
}

#[test]
fn raised_cross_section_rejects_different_groups_for_one_merged_variant() {
    std::thread::Builder::new()
        .name("raised-cross-section-group-conflict".to_string())
        .stack_size(64 * 1024 * 1024)
        .spawn(|| {
            test_initialise().unwrap();
            let model = Model::from_json(SCALARS_2P_3P_MODEL).unwrap();
            let mut graph: Graph = crate::graph::Graph::from_dot(TRIPLE_DOTTED_BUBBLE, &model)
                .map(|mut graphs| {
                    assert_eq!(graphs.len(), 1);
                    graphs.remove(0)
                })
                .unwrap();
            let generation = generation_settings();
            let runtime = runtime_settings();
            let baseline = preprocess_graph(graph.clone(), &model, &generation, &runtime);
            let resolved = baseline.supergraphs[0]
                .derived_data
                .resolved_threshold_counterterms
                .as_ref()
                .unwrap();
            let group = resolved
                .cross_section_cut_groups
                .iter()
                .find(|group| !group.left.is_empty() && !group.right.is_empty())
                .expect("the raised fixture must contain a middle cut group");
            let variant = &resolved.variants[group.left[0]];
            assert!(variant.associations.len() > 1);
            assert!(variant.raised_esurface_group.max_occurence > 1);
            let mut directives = target_directives_from_legacy(&baseline);
            for (index, association) in variant.associations.iter().enumerate() {
                let cut = directives
                    .cuts
                    .iter_mut()
                    .find(|cut| cut.edges == association.cut_edges)
                    .unwrap();
                let threshold = cut
                    .thresholds
                    .iter_mut()
                    .find(|threshold| threshold.edges == association.threshold_edges)
                    .unwrap();
                threshold.counterterms[0].group_id = Some(usize::from(index == 0));
            }
            graph.threshold_counterterms = Autogen::explicit(directives);
            let definition = ProcessDefinition::from_graph_list(
                std::slice::from_ref(&graph),
                GenerationType::CrossSection,
                &model,
            )
            .unwrap();
            let mut cross_section =
                CrossSection::from_graph_list("raised_group_conflict".to_string(), vec![graph])
                    .unwrap();
            let error = cross_section
                .preprocess(
                    &model,
                    &definition,
                    &generation,
                    (&runtime).into(),
                    &generation_pool(),
                )
                .expect_err("a merged raised variant cannot use different solve groups");
            let diagnostic = format!("{error:#}");
            for expected in [
                "one merged raised residue",
                "group_id=Some(0)",
                "group_id=Some(1)",
                "parent=",
                "signed_cycles=",
                "cut_edges=",
            ] {
                assert!(
                    diagnostic.contains(expected),
                    "missing {expected}: {diagnostic}"
                );
            }
        })
        .unwrap()
        .join()
        .unwrap();
}

#[test]
fn generalized_raised_cross_section_covers_derivative_components_and_roundtrips() {
    std::thread::Builder::new()
        .name("raised-cross-section-directives".to_string())
        .stack_size(64 * 1024 * 1024)
        .spawn(|| {
            test_initialise().unwrap();
            let model = Model::from_json(SCALARS_2P_3P_MODEL).unwrap();
            let graph: Graph = crate::graph::Graph::from_dot(TRIPLE_DOTTED_BUBBLE, &model)
                .map(|mut graphs| {
                    assert_eq!(graphs.len(), 1);
                    graphs.remove(0)
                })
                .unwrap();
            let generation = generation_settings();
            assert!(
                generation.force_cuts.is_empty(),
                "the raised-order regression must retain every process-valid cut",
            );
            let runtime = runtime_settings();

            let baseline = preprocess_graph(graph.clone(), &model, &generation, &runtime);
            assert_every_discovered_cut_is_grouped(&baseline);
            assert_eq!(baseline.supergraphs[0].cuts.len(), 6);
            assert!(
                baseline.supergraphs[0]
                    .derived_data
                    .cut_group_data
                    .cut_groups
                    .iter()
                    .all(|group| group.related_esurface_group.max_occurence == 2)
            );
            let directives = target_directives_from_legacy(&baseline);

            let mut graph = graph;
            graph.threshold_counterterms = Autogen::explicit(directives);
            let mut cross_section = preprocess_graph(graph, &model, &generation, &runtime);
            assert_every_discovered_cut_is_grouped(&cross_section);
            let resolved = cross_section.supergraphs[0]
                .derived_data
                .resolved_threshold_counterterms
                .as_ref()
                .unwrap();
            assert!(!resolved.legacy_equivalent);
            let (cut_group_id, left_variant_id, right_variant_id) = target_variants(&cross_section);
            let left_variant = &resolved.variants[left_variant_id];
            let right_variant = &resolved.variants[right_variant_id];
            assert_eq!(left_variant.side, ThresholdCountertermSide::Left);
            assert_eq!(right_variant.side, ThresholdCountertermSide::Right);
            for variant in [left_variant, right_variant] {
                assert_eq!(variant.subspace_loop_count, 1);
                assert_eq!(variant.raised_esurface_group.max_occurence, 2);
                assert_eq!(variant.multiplier.as_ref().unwrap().expression, "2");
            }

            let generated = &cross_section.supergraphs[0]
                .derived_data
                .threshold_counterterms[cut_group_id];
            assert_eq!(
                generated
                    .left_variant_ids
                    .iter()
                    .copied()
                    .collect::<Vec<_>>(),
                [left_variant_id],
            );
            assert_eq!(
                generated
                    .right_variant_ids
                    .iter()
                    .copied()
                    .collect::<Vec<_>>(),
                [right_variant_id],
            );
            assert_eq!(generated.left_thresholds.first().unwrap().max_occurence, 2);
            assert_eq!(generated.right_thresholds.first().unwrap().max_occurence, 2);
            assert_eq!(
                generated.integrands[&three_dimensional_reps::generation::RepresentationMode::Cff]
                    .left_atoms
                    .first()
                    .unwrap()
                    .integrands
                    .iter()
                    .map(|(index, _)| *index)
                    .collect::<BTreeSet<_>>(),
                single_indices(ThresholdCountertermSide::Left),
            );
            assert_eq!(
                generated.integrands[&three_dimensional_reps::generation::RepresentationMode::Cff]
                    .right_atoms
                    .first()
                    .unwrap()
                    .integrands
                    .iter()
                    .map(|(index, _)| *index)
                    .collect::<BTreeSet<_>>(),
                single_indices(ThresholdCountertermSide::Right),
            );
            assert_eq!(
                generated.integrands[&three_dimensional_reps::generation::RepresentationMode::Cff]
                    .iterated
                    .iter()
                    .count(),
                1
            );
            assert_eq!(
                generated.integrands[&three_dimensional_reps::generation::RepresentationMode::Cff]
                    .iterated
                    .iter()
                    .next()
                    .unwrap()
                    .integrands
                    .iter()
                    .map(|(index, _)| *index)
                    .collect::<BTreeSet<_>>(),
                iterated_indices(),
            );

            cross_section
                .build_integrand(
                    &model,
                    &ProcessDefinition::from_cross_section_graphs(
                        &cross_section.supergraphs,
                        &model,
                    )
                    .unwrap(),
                    &GlobalSettings {
                        generation: generation.clone(),
                        ..Default::default()
                    },
                    (&runtime).into(),
                    &generation_pool(),
                )
                .unwrap();
            let n_dim = cross_section.supergraphs[0].graph.get_loop_number() * 3;
            let samples = (0..2)
                .map(|sample_index| {
                    Sample::Continuous(
                        F(1.0),
                        (0..n_dim)
                            .map(|axis| {
                                F(0.12 + ((axis * 7 + sample_index * 5) % 17) as f64 * 0.043)
                            })
                            .collect(),
                    )
                })
                .collect::<Vec<_>>();

            let (metadata, before_save) = {
                let integrand = cross_section.integrand.as_mut().unwrap();
                let ProcessIntegrand::CrossSection(cross_section_integrand) = &*integrand else {
                    unreachable!("the synthetic topology is a cross section")
                };
                let term = &cross_section_integrand.data.graph_terms[0];
                let evaluators = &term.counterterm.evaluators[cut_group_id];
                let multipliers = evaluators.threshold_multipliers.as_ref().unwrap();
                assert_eq!(multipliers.evaluators().len(), 1);
                assert_eq!(multipliers.left_variants().len(), 1);
                assert_eq!(multipliers.right_variants().len(), 1);
                assert_eq!(
                    evaluators.integrands
                        [&three_dimensional_reps::generation::RepresentationMode::Cff]
                        .left_thresholds_evaluator
                        .first()
                        .unwrap()
                        .keys()
                        .copied()
                        .collect::<BTreeSet<_>>(),
                    single_indices(ThresholdCountertermSide::Left),
                );
                assert_eq!(
                    evaluators.integrands
                        [&three_dimensional_reps::generation::RepresentationMode::Cff]
                        .right_thresholds_evaluator
                        .first()
                        .unwrap()
                        .keys()
                        .copied()
                        .collect::<BTreeSet<_>>(),
                    single_indices(ThresholdCountertermSide::Right),
                );
                assert_eq!(
                    evaluators.integrands
                        [&three_dimensional_reps::generation::RepresentationMode::Cff]
                        .iterated_evaluator
                        .iter()
                        .next()
                        .unwrap()
                        .keys()
                        .copied()
                        .collect::<BTreeSet<_>>(),
                    iterated_indices(),
                );
                let metadata = term
                    .threshold_counterterm_metadata()
                    .expect("the generalized path must allocate metadata")
                    .clone();
                integrand.warm_up(&model).unwrap();
                let results = integrand
                    .evaluate_samples_raw(
                        EvaluationTarget::Physical(&model),
                        &samples,
                        0,
                        false,
                        false,
                        Complex::new(F(0.0), F(0.0)),
                    )
                    .unwrap()
                    .samples;
                (metadata, results)
            };
            let target_component_ids = component_ids_for_target(
                &metadata,
                cut_group_id,
                left_variant_id,
                right_variant_id,
            );
            assert_eq!(target_component_ids.len(), 8);
            assert_eq!(
                target_component_ids
                    .iter()
                    .map(|component_id| metadata.components[*component_id].kind)
                    .collect::<BTreeSet<_>>(),
                BTreeSet::from([
                    ThresholdCountertermComponentKind::Local,
                    ThresholdCountertermComponentKind::Integrated,
                    ThresholdCountertermComponentKind::LocalLocal,
                    ThresholdCountertermComponentKind::LocalIntegrated,
                    ThresholdCountertermComponentKind::IntegratedLocal,
                    ThresholdCountertermComponentKind::IntegratedIntegrated,
                ]),
            );
            let before_occurrences =
                assert_runtime_decomposition(&before_save, &metadata, &target_component_ids);
            // Sampling is a proposal for the complete raised-cut/CT sum. Its
            // Jacobian must multiply the result and every event only after
            // residue differentiation, independently of the chosen profile.
            {
                use crate::integrands::process::{MomentumSpaceEvaluationInput, SamplingChannelId};
                use crate::momentum::ThreeMomentum;
                use crate::settings::runtime::{
                    MultiChannelingSettings, SamplingChannelDefinition, SamplingRadialProfile,
                    SamplingSettings, StabilityLevelSetting,
                };
                let mut matched = cross_section.integrand.as_ref().unwrap().clone();
                let ProcessIntegrand::CrossSection(prepared) = &matched else {
                    unreachable!()
                };
                let term = &prepared.data.graph_terms[0];
                let graph_name = term.graph.name.clone();
                let parent_lmb = term
                    .graph
                    .loop_momentum_basis
                    .loop_edges
                    .iter()
                    .map(|edge| edge.0)
                    .collect::<Vec<_>>();
                let cut = term.cut_esurface.iter().next().unwrap();
                let edges = cut
                    .energies
                    .iter()
                    .map(|edge| edge.0.to_string())
                    .collect::<Vec<_>>()
                    .join(",");
                for scale in [None, Some(1.8)] {
                    let mut parameterization =
                        crate::settings::runtime::ParameterizationSettings::default();
                    parameterization.sampling_channels.default_channel_selection =
                        vec!["raised_cut".to_owned()];
                    parameterization
                        .sampling_channels
                        .channel_definitions
                        .entry(graph_name.clone())
                        .or_default()
                        .insert(
                            "raised_cut".to_owned(),
                            SamplingChannelDefinition {
                                channel_weight: None,
                                around: format!("phase_space(cut({edges}))"),
                                parent_lmb: parent_lmb.clone(),
                                subspace_lmb: parent_lmb.clone(),
                                radial_profile: Some(SamplingRadialProfile {
                                    scale,
                                    ..Default::default()
                                }),
                                ..Default::default()
                            },
                        );
                    let settings = matched.get_mut_settings();
                    settings.sampling =
                        SamplingSettings::MultiChanneling(MultiChannelingSettings {
                            parameterization_settings: parameterization,
                        });
                    settings.stability.rotation_axis.clear();
                    settings.stability.levels = vec![StabilityLevelSetting::default_double()];
                    matched.warm_up(&model).unwrap();
                    let ProcessIntegrand::CrossSection(prepared) = &matched else {
                        unreachable!()
                    };
                    let bridge = prepared.data.graph_terms[0]
                        .multi_channeling_setup
                        .sampling_bridge::<f64>()
                        .unwrap()
                        .clone();
                    for sample in &samples {
                        let Sample::Continuous(_, coordinates) = sample else {
                            unreachable!()
                        };
                        let point = bridge
                            .forward(
                                SamplingChannelId(0),
                                &coordinates.iter().map(|x| x.0).collect::<Vec<_>>(),
                            )
                            .unwrap();
                        assert!(
                            point
                                .map
                                .diagnostics
                                .iter()
                                .any(|message| message.contains("max_occurrence=2")),
                            "{:?}",
                            point.map.diagnostics
                        );
                        let raw = matched
                            .evaluate_momentum_configuration(
                                &model,
                                &MomentumSpaceEvaluationInput {
                                    loop_momenta: point
                                        .raw_coordinates
                                        .as_chunks::<3>()
                                        .0
                                        .iter()
                                        .map(|k| ThreeMomentum::new(F(k[0]), F(k[1]), F(k[2])))
                                        .collect(),
                                    integrator_weight: F(1.0),
                                    graph_id: Some(0),
                                    group_id: None,
                                    orientation: None,
                                    channel_id: None,
                                },
                                false,
                            )
                            .unwrap();
                        let mapped = matched
                            .evaluate_samples_raw(
                                EvaluationTarget::Physical(&model),
                                std::slice::from_ref(sample),
                                0,
                                false,
                                false,
                                Complex::new(F(0.0), F(0.0)),
                            )
                            .unwrap()
                            .samples
                            .remove(0);
                        let factor = point.selected_factor().unwrap();
                        assert_eq!(mapped.parameterization_jacobian, Some(F(1.0)));
                        for (left, right) in [
                            (
                                mapped.integrand_result.re.0,
                                raw.integrand_result.re.0 * factor,
                            ),
                            (
                                mapped.integrand_result.im.0,
                                raw.integrand_result.im.0 * factor,
                            ),
                        ] {
                            assert!(
                                (left - right).abs() <= 1.0e-8 * left.abs().max(right.abs()),
                                "{left} != {right}"
                            );
                        }
                        let raw_events = raw
                            .event_groups
                            .iter()
                            .flat_map(|group| group.iter())
                            .collect::<Vec<_>>();
                        let mapped_events = mapped
                            .event_groups
                            .iter()
                            .flat_map(|group| group.iter())
                            .collect::<Vec<_>>();
                        assert!(!raw_events.is_empty());
                        assert_eq!(raw_events.len(), mapped_events.len());
                        for (raw, mapped) in raw_events.iter().zip(mapped_events) {
                            for (left, right) in [
                                (mapped.weight.re.0, raw.weight.re.0 * factor),
                                (mapped.weight.im.0, raw.weight.im.0 * factor),
                            ] {
                                assert!(
                                    (left - right).abs() <= 1.0e-8 * left.abs().max(right.abs()),
                                    "event {left} != {right}"
                                );
                            }
                        }
                    }
                }
            }

            for component_id in &target_component_ids {
                let component = &metadata.components[*component_id];
                let expected = match component.kind {
                    ThresholdCountertermComponentKind::Local
                    | ThresholdCountertermComponentKind::Integrated => {
                        if component.variant_ids == [left_variant_id.0] {
                            single_indices(ThresholdCountertermSide::Left)
                        } else {
                            assert_eq!(component.variant_ids, [right_variant_id.0]);
                            single_indices(ThresholdCountertermSide::Right)
                        }
                    }
                    ThresholdCountertermComponentKind::LocalLocal
                    | ThresholdCountertermComponentKind::LocalIntegrated
                    | ThresholdCountertermComponentKind::IntegratedLocal
                    | ThresholdCountertermComponentKind::IntegratedIntegrated => iterated_indices(),
                };
                assert_eq!(before_occurrences[component_id], expected);
            }

            // A nonempty wire sentinel exercises both cross-section reference
            // records without adding an OS operation to this scalar fixture.
            // Install it only after the physical checks above, and remove it
            // after the roundtrip before the unchanged physical checks below.
            let fixed_reference = ["1/4", "1/2", "1/2"].map(str::to_owned);
            let mut retained_cut_references = 0;
            for graph in &mut cross_section.supergraphs {
                for cut in graph
                    .derived_data
                    .cut_parametric_integrands
                    .values_mut()
                    .flat_map(|cuts| cuts.iter_mut())
                {
                    assert!(cut.fixed_on_shell_spatial_velocity.is_none());
                    cut.fixed_on_shell_spatial_velocity = Some(fixed_reference.clone());
                    retained_cut_references += 1;
                }
            }
            assert!(retained_cut_references > 0);
            let ProcessIntegrand::CrossSection(runtime) = cross_section.integrand.as_mut().unwrap()
            else {
                unreachable!("the generated scalar fixture is a cross section")
            };
            assert!(!runtime.data.graph_terms.is_empty());
            for term in &mut runtime.data.graph_terms {
                assert!(term.fixed_on_shell_spatial_velocity.is_none());
                term.fixed_on_shell_spatial_velocity = Some(fixed_reference.clone());
            }

            let save_root = TemporaryDirectory::new("raised-cross-section");
            cross_section.save(&save_root.0, true).unwrap();
            let mut state_bytes = Vec::new();
            State::export(&mut state_bytes).unwrap();
            let state_map = State::import(&mut Cursor::new(state_bytes), None).unwrap();
            let context = GammaLoopContextContainer {
                model: &Arc::new(model.clone()),
                state_map: &state_map,
            };
            let saved_path = save_root.0.join("raised_cross_section");
            // The helpers with raised poles append their damper inputs, so the state records
            // this layout; untagged states take the original one.
            let format_path = saved_path.join("integrand").join("format.toml");
            let format = fs::read_to_string(&format_path).unwrap();
            assert_eq!(
                format.trim(),
                r#"lu_threshold_helper_layout = "appended_raised_dampers""#
            );
            let mut loaded = CrossSection::load(&saved_path, context).unwrap();
            // Without the tag, as in a state from before it, the appended helpers read more
            // parameters than the original layout has, so loading rejects them.
            fs::remove_file(&format_path).unwrap();
            let untagged_error = CrossSection::load(&saved_path, context)
                .err()
                .expect("the original layout rejects helpers with appended damper inputs");
            assert!(
                format!("{untagged_error:?}").contains("helper layout has"),
                "{untagged_error:?}"
            );
            fs::write(&format_path, format).unwrap();
            let mut restored_cut_references = 0;
            for graph in &mut loaded.supergraphs {
                for cut in graph
                    .derived_data
                    .cut_parametric_integrands
                    .values_mut()
                    .flat_map(|cuts| cuts.iter_mut())
                {
                    assert_eq!(
                        cut.fixed_on_shell_spatial_velocity.as_ref(),
                        Some(&fixed_reference)
                    );
                    cut.fixed_on_shell_spatial_velocity = None;
                    restored_cut_references += 1;
                }
            }
            assert_eq!(restored_cut_references, retained_cut_references);
            let loaded_integrand = loaded.integrand.as_mut().unwrap();
            let ProcessIntegrand::CrossSection(loaded_cross_section) = &*loaded_integrand else {
                unreachable!("the saved synthetic topology is a cross section")
            };
            assert_eq!(
                loaded_cross_section.data.graph_terms[0]
                    .threshold_counterterm_metadata()
                    .unwrap(),
                &metadata,
            );
            assert!(loaded_cross_section.data.graph_terms.iter().all(|term| {
                term.fixed_on_shell_spatial_velocity.as_ref() == Some(&fixed_reference)
            }));
            // Cloning/loading must not turn a generated frame into a runtime
            // choice. Only this disposable clone uses an incompatible rotation.
            let mut incompatible_probe = loaded_integrand.clone();
            incompatible_probe
                .get_mut_settings()
                .stability
                .rotation_axis = vec![crate::settings::runtime::RotationSetting::Pi2X {}];
            let error = incompatible_probe
                .warm_up(&model)
                .expect_err("the loaded cross-section reference must survive cloning");
            assert!(
                error
                    .to_string()
                    .contains("fixed on-shell subtraction velocity")
            );
            let ProcessIntegrand::CrossSection(runtime) = &mut *loaded_integrand else {
                unreachable!("the loaded scalar fixture is a cross section")
            };
            for term in &mut runtime.data.graph_terms {
                term.fixed_on_shell_spatial_velocity = None;
            }
            loaded_integrand.warm_up(&model).unwrap();
            let after_load = loaded_integrand
                .evaluate_samples_raw(
                    EvaluationTarget::Physical(&model),
                    &samples,
                    0,
                    false,
                    false,
                    Complex::new(F(0.0), F(0.0)),
                )
                .unwrap()
                .samples;
            assert_eq!(before_save.len(), after_load.len());
            for (before, after) in before_save.iter().zip(&after_load) {
                assert_eq!(before.integrand_result, after.integrand_result);
            }
            assert_eq!(
                assert_runtime_decomposition(&after_load, &metadata, &target_component_ids),
                before_occurrences,
            );
        })
        .unwrap()
        .join()
        .unwrap();
}

#[test]
fn standalone_cut_sampling_compiles_from_production_cut_and_mass_data() {
    std::thread::Builder::new()
        .name("physical-cut-sampling".to_owned())
        .stack_size(64 * 1024 * 1024)
        .spawn(|| {
            use crate::integrands::process::{GraphTerm, SamplingChannelBridgeAcceptanceReport};
            use crate::settings::runtime::{ParameterizationSettings, SamplingChannelDefinition};

            test_initialise().unwrap();
            let model = Model::from_json(SCALARS_2P_3P_MODEL).unwrap();
            for (pdg, mass) in [(1001, 1.0), (1000, 0.0)] {
                let graph: Graph = crate::graph::Graph::from_dot(
                    r#"digraph cut_sampling_bubble {
                num=1; final_state="SCALAR,SCALAR"; edge [pdg=PDG]; node [num=1];
                ext [style=invis, is_cut=0];
                ext -> a [id=0];
                a -> b [id=1, lmb_id=0];
                a -> b [id=2];
                b -> ext [id=3];
            }"#
                    .replace("PDG", &pdg.to_string())
                    .replace("SCALAR", &format!("scalar_{}", pdg - 1000))
                    .as_str(),
                    &model,
                )
                .map(|mut graphs| {
                    assert_eq!(graphs.len(), 1);
                    graphs.remove(0)
                })
                .unwrap();
                let generation = generation_settings();
                let runtime = runtime_settings();
                let mut cross_section = preprocess_graph(graph, &model, &generation, &runtime);
                let definition = ProcessDefinition::from_cross_section_graphs(
                    &cross_section.supergraphs,
                    &model,
                )
                .unwrap();
                cross_section
                    .build_integrand(
                        &model,
                        &definition,
                        &GlobalSettings {
                            generation,
                            ..Default::default()
                        },
                        (&runtime).into(),
                        &generation_pool(),
                    )
                    .unwrap();
                let integrand = cross_section.integrand.as_mut().unwrap();
                integrand.warm_up(&model).unwrap();
                let ProcessIntegrand::CrossSection(integrand) = integrand else {
                    unreachable!()
                };
                let term = &integrand.data.graph_terms[0];
                let parent_lmb = term
                    .graph
                    .loop_momentum_basis
                    .loop_edges
                    .iter()
                    .map(|edge| edge.0)
                    .collect::<Vec<_>>();
                let (cut_id, cut_surface) = term.cut_esurface.iter_enumerated().next().unwrap();
                let cut_edges = cut_surface
                    .energies
                    .iter()
                    .map(|edge| edge.0.to_string())
                    .collect::<Vec<_>>()
                    .join(",");
                let mut parameterization = ParameterizationSettings::default();
                parameterization.sampling_channels.default_channel_selection =
                    vec!["physical_cut".into()];
                parameterization
                    .sampling_channels
                    .channel_definitions
                    .entry(term.graph.name.clone())
                    .or_default()
                    .insert(
                        "physical_cut".into(),
                        SamplingChannelDefinition {
                            channel_weight: None,
                            around: format!("phase_space(cut({cut_edges}))"),
                            subspace_lmb: parent_lmb.clone(),
                            parent_lmb,
                            on_cut: vec![cut_id.0],
                            ..Default::default()
                        },
                    );
                let externals = runtime
                    .kinematics
                    .externals
                    .get_dependent_externals::<f64>(
                        crate::DependentMomentaConstructor::CrossSection,
                    )
                    .unwrap()
                    .iter()
                    .map(|momentum| {
                        [
                            momentum.temporal.value.0,
                            momentum.spatial.px.0,
                            momentum.spatial.py.0,
                            momentum.spatial.pz.0,
                        ]
                    })
                    .collect::<Vec<_>>();
                let bridge = term
                    .compile_sampling_bridge(&parameterization, &runtime, &externals, None)
                    .unwrap();
                assert_eq!(bridge.channels().len(), 1);
                assert_eq!(bridge.channels()[0].name, "physical_cut");
                // At the analytic two-particle threshold the LU scale is one.
                // This checks the graph's actual masses and cut equation, which
                // Gaussian normalization alone cannot distinguish from a chart
                // accidentally centered on some other radial shell.
                let masses = term.graph.get_real_mass_vector::<f64>(&model);
                assert!(
                    cut_surface
                        .energies
                        .iter()
                        .all(|edge| masses[*edge] == F(mass))
                );
                let threshold_radius = ((runtime.kinematics.e_cm / 2.0).powi(2)
                    - masses[cut_surface.energies[0]].0.powi(2))
                .sqrt();
                let shell_coordinate = threshold_radius
                    / (threshold_radius + runtime.kinematics.e_cm * parameterization.b);
                let shell = bridge
                    .forward(
                        crate::integrands::process::SamplingChannelId::from(0),
                        &[shell_coordinate, 0.31, 0.47],
                    )
                    .unwrap();
                let shell_loops = crate::momentum::sample::LoopMomenta::from_iter([
                    crate::momentum::ThreeMomentum::new(
                        F(shell.raw_coordinates[0]),
                        F(shell.raw_coordinates[1]),
                        F(shell.raw_coordinates[2]),
                    ),
                ]);
                let center = crate::momentum::sample::LoopMomenta::from_iter([
                    crate::momentum::ThreeMomentum::new(F(0.0), F(0.0), F(0.0)),
                ]);
                let prepared_externals = runtime
                    .kinematics
                    .externals
                    .get_dependent_externals::<f64>(
                        crate::DependentMomentaConstructor::CrossSection,
                    )
                    .unwrap();
                let (shell_value, derivative) = cut_surface.compute_self_and_r_derivative(
                    &F(1.0),
                    &shell_loops,
                    &center,
                    &prepared_externals,
                    &masses,
                    &term.graph.loop_momentum_basis,
                );
                assert!(shell_value.0.abs() < 1.0e-8, "{shell_value}");
                assert!(derivative.0 > 0.0);
                let report = SamplingChannelBridgeAcceptanceReport::normalized_gaussian(
                    &bridge,
                    4096,
                    1.0,
                    &vec![0.0; bridge.dimensions()],
                )
                .unwrap();
                assert!((report.normalization - 1.0).abs() < 0.02, "{report:?}");
                assert!(report.round_trip_residual_max < 1.0e-8, "{report:?}");

                // The source-law fixture uses this same generated cut, including
                // physical settings and native bindings, without rebuilding it.
                let mut fixed_source = ProcessIntegrand::CrossSection(integrand.clone());
                fixed_source.get_mut_settings().sampling =
                    crate::settings::runtime::SamplingSettings::MultiChanneling(
                        crate::settings::runtime::MultiChannelingSettings {
                            parameterization_settings: parameterization.clone(),
                        },
                    );
                crate::integrands::process::tests::check_fixed_quad_source_transport(
                    &mut fixed_source,
                    &model,
                    &Sample::Continuous(F(1.0), [0.23, 0.31, 0.47].into_iter().map(F).collect()),
                )
                .unwrap();

                // At fixed angular shape, simple-cut LU physics carries h(t),
                // whereas this proposal carries p(t|R). Their ratio is not
                // constant; multiplying the complete estimator by p/h must be.
                // The independent analytic density also checks that warmup uses
                // the actual runtime h family, width and every supported power.
                if mass == 1.0 {
                    use crate::settings::runtime::{
                        HFunction, HFunctionSettings, MultiChannelingSettings,
                        SamplingRadialProfile, SamplingSettings, StabilityLevelSetting,
                    };
                    for function in [
                        HFunction::Exponential,
                        HFunction::PolyExponential,
                        HFunction::PolyLeftRightExponential,
                    ] {
                        for power in [
                            None,
                            Some(0),
                            Some(1),
                            Some(3),
                            Some(4),
                            Some(6),
                            Some(7),
                            Some(9),
                            Some(10),
                            Some(12),
                            Some(13),
                            Some(15),
                            Some(16),
                        ] {
                            if function == HFunction::Exponential && power.is_some() {
                                continue;
                            }
                            for sigma in [0.6, 1.4] {
                                let h_settings = HFunctionSettings {
                                    function: function.clone(),
                                    sigma,
                                    power,
                                    ..Default::default()
                                };
                                let mut matched = ProcessIntegrand::CrossSection(integrand.clone());
                                let mut parameterization = parameterization.clone();
                                let profile = SamplingRadialProfile::default();
                                parameterization
                                    .sampling_channels
                                    .channel_definitions
                                    .get_mut(&term.graph.name)
                                    .unwrap()
                                    .get_mut("physical_cut")
                                    .unwrap()
                                    .radial_profile = Some(profile.clone());
                                let settings = matched.get_mut_settings();
                                settings.lu_h_function = h_settings.clone();
                                settings.sampling =
                                    SamplingSettings::MultiChanneling(MultiChannelingSettings {
                                        parameterization_settings: parameterization.clone(),
                                    });
                                settings.stability.rotation_axis.clear();
                                settings.stability.levels =
                                    vec![StabilityLevelSetting::default_double()];
                                matched.warm_up(&model).unwrap();
                                let ProcessIntegrand::CrossSection(prepared) = &matched else {
                                    unreachable!()
                                };
                                let bridge = prepared.data.graph_terms[0]
                                    .multi_channeling_setup
                                    .sampling_bridge::<f64>()
                                    .unwrap()
                                    .clone();
                                let (scale, shape) = if function == HFunction::Exponential {
                                    (sigma / 2.0, 1.0)
                                } else {
                                    let exponent = if function == HFunction::PolyExponential {
                                        2.0
                                    } else {
                                        1.0
                                    };
                                    let shift =
                                        (1.0 - power.unwrap_or(0) as f64) / (2.0 * exponent);
                                    (
                                        sigma * (shift.asinh() / exponent).exp(),
                                        2.0 * exponent * (1.0 + shift * shift).powf(0.25),
                                    )
                                };
                                let mut ratios = Vec::new();
                                for u in [0.23, 0.47, 0.71] {
                                    let coordinates = [u, 0.31, 0.47];
                                    let point = bridge
                                        .forward(
                                            crate::integrands::process::SamplingChannelId(0),
                                            &coordinates,
                                        )
                                        .unwrap();
                                    let radius = point
                                        .raw_coordinates
                                        .iter()
                                        .map(|value| value * value)
                                        .sum::<f64>()
                                        .sqrt();
                                    let t = threshold_radius / radius;
                                    let z = t / scale;
                                    let a = threshold_radius
                                        / (runtime.kinematics.e_cm * parameterization.b);
                                    let density = (1.0 - profile.broad_fraction) * shape / scale
                                        * z.powf(shape - 1.0)
                                        / (1.0 + z.powf(shape)).powi(2)
                                        + profile.broad_fraction * a / (a + t).powi(2);
                                    let value = matched
                                        .evaluate_samples_raw(
                                            EvaluationTarget::Physical(&model),
                                            &[Sample::Continuous(
                                                F(1.0),
                                                coordinates.into_iter().map(F).collect(),
                                            )],
                                            0,
                                            false,
                                            false,
                                            Complex::new(F(0.0), F(0.0)),
                                        )
                                        .unwrap()
                                        .samples
                                        .remove(0);
                                    assert_eq!(value.parameterization_jacobian, Some(F(1.0)));
                                    let h = crate::utils::h(&F(t), None, None, &h_settings).0;
                                    ratios.push([
                                        value.integrand_result.re.0 * density / h,
                                        value.integrand_result.im.0 * density / h,
                                    ]);
                                }
                                let norm = ratios[0][0].hypot(ratios[0][1]);
                                assert!(
                                    norm > 0.0 && norm.is_finite(),
                                    "{h_settings:?}: {ratios:?}"
                                );
                                for ratio in &ratios[1..] {
                                    assert!(
                                        (ratio[0] - ratios[0][0]).hypot(ratio[1] - ratios[0][1])
                                            < 2.0e-7 * norm,
                                        "{h_settings:?}: {ratios:?}"
                                    );
                                }
                            }
                        }
                    }
                }

                // The same actual cut chart is used by the complete physical
                // source/stability route. The binary64 draw is mapped once in Arb,
                // so a collapsed Double map radius no longer requires a Quad
                // physical body. Compare the retained draw with Double-only
                // evaluation, including the complete physical event weights.
                {
                    use crate::integrands::evaluation::{PreciseEvaluationResult, StabilityStatus};
                    use crate::settings::runtime::{
                        MultiChannelingSettings, SamplingSettings, StabilityLevelSetting,
                    };
                    let mut runtime = ProcessIntegrand::CrossSection(integrand.clone());
                    let mut focused = parameterization.clone();
                    focused.power = 2.0;
                    let settings = runtime.get_mut_settings();
                    settings.sampling =
                        SamplingSettings::MultiChanneling(MultiChannelingSettings {
                            parameterization_settings: focused,
                        });
                    settings.stability.rotation_axis.clear();
                    settings.stability.levels = vec![
                        StabilityLevelSetting::default_double(),
                        StabilityLevelSetting::default_quad(),
                    ];
                    runtime.warm_up(&model).unwrap();
                    let source = Sample::Continuous(
                        F(1.0),
                        vec![F(shell_coordinate + 1.0e-10), F(0.31), F(0.47)],
                    );
                    let evaluated = runtime
                        .evaluate_sample_precise(
                            &source,
                            &model,
                            F(1.0),
                            false,
                            Complex::new_zero(),
                        )
                        .unwrap();
                    let PreciseEvaluationResult::Double(evaluated) = evaluated else {
                        panic!("the canonical cut draw must allow its regular Double physical body")
                    };
                    assert_eq!(evaluated.evaluation_metadata.stability_results.len(), 1);
                    assert!(!evaluated.evaluation_metadata.is_nan);
                    assert!(matches!(
                        evaluated.evaluation_metadata.stability_results[0].status,
                        StabilityStatus::Unknown
                    ));
                    assert!(
                        evaluated.integrand_result.re.0.is_finite()
                            && evaluated.integrand_result.im.0.is_finite()
                    );
                    assert_ne!(
                        evaluated.integrand_result,
                        Complex::new_re(evaluated.integrand_result.re.zero())
                    );
                    assert!(
                        evaluated
                            .parameterization_jacobian
                            .as_ref()
                            .is_some_and(|jacobian| jacobian == &jacobian.one())
                    );
                    runtime.get_mut_settings().stability.levels =
                        vec![StabilityLevelSetting::default_double()];
                    runtime.warm_up(&model).unwrap();
                    let direct = runtime
                        .evaluate_sample_precise(
                            &source,
                            &model,
                            F(1.0),
                            false,
                            Complex::new_zero(),
                        )
                        .unwrap();
                    let PreciseEvaluationResult::Double(direct) = direct else {
                        unreachable!()
                    };
                    assert!(!direct.evaluation_metadata.is_nan);
                    assert_eq!(evaluated.integrand_result, direct.integrand_result);
                    let evaluated_events = evaluated
                        .event_groups
                        .iter()
                        .flat_map(|group| group.iter())
                        .collect::<Vec<_>>();
                    let direct_events = direct
                        .event_groups
                        .iter()
                        .flat_map(|group| group.iter())
                        .collect::<Vec<_>>();
                    assert!(!evaluated_events.is_empty());
                    assert_eq!(evaluated_events.len(), direct_events.len());
                    for (evaluated, direct) in evaluated_events.iter().zip(direct_events) {
                        assert_eq!(evaluated.cut_info.sampling_channel_id, Some(0));
                        assert_eq!(evaluated.cut_info.sampling_channel_edge_ids, None);
                        assert_eq!(evaluated.weight, direct.weight);
                        assert_eq!(
                            evaluated.additional_weights.weights,
                            direct.additional_weights.weights
                        );
                    }
                }

                // User cut selectors are validated against the production CutId,
                // even though there is only one canonical channel in this test.
                parameterization
                    .sampling_channels
                    .channel_definitions
                    .get_mut(&term.graph.name)
                    .unwrap()
                    .get_mut("physical_cut")
                    .unwrap()
                    .on_cut = vec![usize::MAX];
                assert!(
                    term.compile_sampling_bridge(&parameterization, &runtime, &externals, None,)
                        .unwrap_err()
                        .to_string()
                        .contains("on_cut")
                );
            }
        })
        .unwrap()
        .join()
        .unwrap();
}

#[test]
fn lu_h_sampling_preserves_normalization_and_raised_derivative_integrals() {
    use crate::settings::runtime::{HFunction, HFunctionSettings};
    use crate::utils::hyperdual_utils::{extract_t_derivatives, simple_n_deriv_shape};
    use crate::utils::{h, h_dual};
    use symbolica::domains::dual::HyperDual;

    test_initialise().unwrap();
    let shape = HyperDual::<F<f64>>::new(simple_n_deriv_shape(4));
    for function in [
        HFunction::Exponential,
        HFunction::PolyExponential,
        HFunction::PolyLeftRightExponential,
    ] {
        for power in [
            None,
            Some(0),
            Some(1),
            Some(3),
            Some(4),
            Some(6),
            Some(7),
            Some(9),
            Some(10),
            Some(12),
            Some(13),
            Some(15),
            Some(16),
        ] {
            if function == HFunction::Exponential && power.is_some() {
                continue;
            }
            for sigma in [0.4, 1.7] {
                let settings = HFunctionSettings {
                    function: function.clone(),
                    sigma,
                    power,
                    ..Default::default()
                };
                // Integrate in log(t/sigma), independently of the sampling map.
                // The exponential family has nonzero density at t=0 and needs
                // a longer lower tail; both polynomial families suppress it.
                let lower = if function == HFunction::Exponential {
                    -30.0
                } else {
                    -8.0
                };
                let steps = 8192;
                let step = (8.0 - lower) / steps as f64;
                let mut integrals = [0.0; 5];
                for index in 0..=steps {
                    let t = F(sigma * (lower + index as f64 * step).exp());
                    let derivatives =
                        extract_t_derivatives(h_dual(&shape.variable(0, t), None, None, &settings));
                    assert!(
                        (derivatives[0].0 - h(&t, None, None, &settings).0).abs() < 1.0e-12 / sigma
                    );
                    let quadrature = if index == 0 || index == steps {
                        1.0
                    } else if index % 2 == 0 {
                        2.0
                    } else {
                        4.0
                    };
                    for (order, derivative) in derivatives.iter().enumerate() {
                        integrals[order] +=
                            quadrature * t.0.powi(order as i32 + 1) * derivative.0 * step / 3.0;
                    }
                }
                // Existing h tables contain rounded binary64 normalizations;
                // their agreement with one is independent of the IBP identity.
                assert!(
                    (integrals[0] - 1.0).abs() < 2.0e-8,
                    "{settings:?}: {integrals:?}"
                );
                let mut factorial = 1.0;
                for order in 1..=4 {
                    factorial *= -(order as f64);
                    assert!(
                        (integrals[order] / factorial - integrals[0]).abs() < 2.0e-8,
                        "{settings:?}, derivative {order}: {integrals:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn conditional_cut_sampling_preserves_both_sides_and_raised_sum() {
    std::thread::Builder::new()
        .name("conditional-cut-sampling".into())
        .stack_size(128 * 1024 * 1024)
        .spawn(|| {
            use crate::DependentMomentaConstructor;
            use crate::graph::{GroupId, LmbIndex};
            use crate::integrands::process::{GaussianReferenceFunction, GraphTerm, MomentumSpaceEvaluationInput, SamplingChannelBridge, SamplingChannelBridgeAcceptanceReport, SamplingChannelId};
            use crate::integrands::process::sampling::maps::{SamplingEvaluationError, SamplingMapAffine};
            use crate::momentum::ThreeMomentum;
            use crate::momentum::sample::{LoopMomenta, SubspaceData};
            use crate::settings::runtime::{DiscreteGraphSamplingSettings, DiscreteGraphSamplingType, MultiChannelingSettings, ParameterizationSettings, SamplingChannelDefinition, SamplingRadialProfile, SamplingSettings, StabilityLevelSetting};
            use crate::utils::ArbPrec;
            use crate::utils::newton_solver::{RadialRootDiagnostics, RadialRootIdentity};
            use crate::integrands::evaluation::StabilityStatus;
            use crate::observables::AdditionalWeightKey;
            use itertools::Itertools;
            use symbolica::prelude::SingleFloat;
            use typed_index_collections::TiVec;

            test_initialise().unwrap();
            let model = Model::from_json(SCALARS_2P_3P_MODEL).unwrap();
            let graph = crate::graph::Graph::from_dot(TRIPLE_DOTTED_BUBBLE, &model).map(|mut graphs| { assert_eq!(graphs.len(),1); graphs.remove(0) }).unwrap();
            let generation = generation_settings();
            let runtime = runtime_settings();
            let mut cross_section = preprocess_graph(graph, &model, &generation, &runtime);
            let definition = ProcessDefinition::from_cross_section_graphs(&cross_section.supergraphs, &model)
            .unwrap();
            cross_section
                .build_integrand(
                    &model,
                    &definition,
                    &GlobalSettings {
                        generation,
                        ..Default::default()
                    },
                    (&runtime).into(),
                    &generation_pool(),
                )
                .unwrap();
            let mut integrand = cross_section.integrand.take().unwrap();
            integrand.warm_up(&model).unwrap();

            for (parent, boost) in [(vec![1, 4, 7], 0.0), (vec![3, 6, 9], 1.0)] {
                // The second parent has L=Q-k, so BQ is nonzero in a boosted
                // frame. It catches a mistaken L_phys=t*L_raw rescaling.
                let mut runtime = runtime.clone();
                runtime.kinematics.externals = toml::from_str(&format!(
                    "type='constant'\n[data]\nmomenta=[[5.0,{boost},0.0,0.0]]\nhelicities=['summed_averaged']"
                )).unwrap();
                let externals = runtime
                    .kinematics
                    .externals
                    .get_dependent_externals::<f64>(DependentMomentaConstructor::CrossSection)
                    .unwrap();
                let external_arrays = externals
                    .iter()
                    .map(|p| {
                        [
                            p.temporal.value.0,
                            p.spatial.px.0,
                            p.spatial.py.0,
                            p.spatial.pz.0,
                        ]
                    })
                    .collect_vec();
                let ProcessIntegrand::CrossSection(prepared) = &integrand else {
                    unreachable!()
                };
                let term = &prepared.data.graph_terms[0];
                let (host_id, host) = term
                    .cut_esurface
                    .iter_enumerated()
                    .find(|(_, surface)| {
                        surface
                            .energies
                            .iter()
                            .map(|edge| edge.0)
                            .sorted()
                            .eq([4, 6])
                    })
                    .unwrap();
                assert!(term.cut_group_data.cut_groups.iter().any(|group| {
                    group.cuts.contains(&host_id) && group.related_esurface_group.max_occurence == 2
                }));
                let associations = &term.cut_threshold_associations[host_id];
                let left =
                    &term.topological_threshold_esurfaces[associations.left[0].topological_threshold_id];
                let right =
                    &term.topological_threshold_esurfaces[associations.right[0].topological_threshold_id];
                let edge_string = |surface: &crate::cff::esurface::Esurface| {
                    surface
                        .energies
                        .iter()
                        .map(|edge| edge.0)
                        .sorted()
                        .join(",")
                };
                let cut_edges = edge_string(host);
                let left_edges = edge_string(left);
                let right_edges = edge_string(right);
                let graph_name = term.graph.name.clone();
                let lmbs = TiVec::from(vec![
                    term.multi_channeling_setup
                        .sampling_parent_lmb(&parent)
                        .unwrap(),
                ]);
                let basis_id = LmbIndex::from(0);
                let lmb = &lmbs[basis_id];
                let frame = term
                    .multi_channeling_setup
                    .lmb_frame_map(lmb, &external_arrays)
                    .unwrap();
                let native_origin = frame.inverse(&[0.0; 9], &[]).unwrap().coordinates;
                assert_eq!(
                    native_origin,
                    vec![boost, 0.0, 0.0, boost, 0.0, 0.0, boost, 0.0, 0.0]
                );
                let masses = term.graph.get_real_mass_vector::<f64>(&model);
                let zero_loops =
                    LoopMomenta::from_iter((0..3).map(|_| ThreeMomentum::new(F(0.0), F(0.0), F(0.0))));
                let to_loops = |point: &[f64]| {
                    LoopMomenta::from_iter(
                        point
                            .as_chunks::<3>().0.iter()
                            .map(|v| ThreeMomentum::new(F(v[0]), F(v[1]), F(v[2]))),
                    )
                };
                let lu = |point: &[f64]| {
                    let loops = to_loops(point);
                    let (guess, _) =
                        host.get_radius_guess(&loops, &externals, &term.graph.loop_momentum_basis);
                    RadialRootDiagnostics::default()
                        .solve(
                            &RadialRootIdentity::new("conditional fixture host".into()),
                            &F(0.0),
                            &guess,
                            |t| {
                                host.compute_self_and_r_derivative(
                                    t,
                                    &loops,
                                    &zero_loops,
                                    &externals,
                                    &masses,
                                    &term.graph.loop_momentum_basis,
                                )
                            },
                            &F(1.0),
                            2000,
                            64,
                            &F(5.0),
                        )
                        .unwrap()
                        .solution
                        .0
                };

                let mut parameterization = ParameterizationSettings::default();
                parameterization.sampling_channels.default_channel_selection =
                    vec!["left_only".into(), "both".into()];
                parameterization.sampling_channels.channel_definitions.insert(graph_name.clone(), BTreeMap::from([
                    ("left_only".into(), SamplingChannelDefinition {
                        channel_weight: None,
                        around: format!("then(block(lmb({}),phase_space(cut({cut_edges}))),block(lmb({}),left(surface({left_edges}))),lmb({}))", parent[1], parent[0], parent[2]),
                        parent_lmb: parent.clone(), on_cut: vec![host_id.0], ..Default::default()
                    }),
                    ("both".into(), SamplingChannelDefinition {
                        channel_weight: None,
                        around: format!("then(block(lmb({}),phase_space(cut({cut_edges}))),block(lmb({}),left(surface({left_edges}))),block(lmb({}),right(surface({right_edges}))))", parent[1], parent[0], parent[2]),
                        parent_lmb: parent.clone(), on_cut: vec![host_id.0], ..Default::default()
                    }),
                ]));
                let bridge = term
                    .compile_sampling_bridge(&parameterization, &runtime, &external_arrays, None)
                    .unwrap();
                // An explicitly hosted graph surface remains a sampling
                // target without any host-side CT association. A side-qualified
                // spelling still enforces that side's physical identity.
                let mut direct_term = term.clone();
                direct_term.cut_threshold_associations[host_id].left.clear();
                let mut direct_settings = parameterization.clone();
                direct_settings.sampling_channels.default_channel_selection = vec!["direct".into()];
                direct_settings.sampling_channels.channel_definitions.get_mut(&graph_name).unwrap().insert("direct".into(), SamplingChannelDefinition {
                    channel_weight: None,
                    around: format!("then(block(lmb({}),phase_space(cut({cut_edges}))),block(lmb({}),surface({left_edges})),lmb({}))", parent[1], parent[0], parent[2]),
                    parent_lmb: parent.clone(), on_cut: vec![host_id.0], ..Default::default()
                });
                direct_term
                    .compile_sampling_bridge(&direct_settings, &runtime, &external_arrays, None)
                    .unwrap();
                let error = direct_term
                    .compile_sampling_bridge(&parameterization, &runtime, &external_arrays, None)
                    .unwrap_err();
                let diagnostic = format!("{error:#}");
                assert!(
                    diagnostic.contains("target") && diagnostic.contains("host cut"),
                    "{error:?}"
                );
                let mut invalid = direct_settings.clone();
                invalid
                    .sampling_channels
                    .channel_definitions
                    .get_mut(&graph_name)
                    .unwrap()
                    .get_mut("direct")
                    .unwrap()
                    .around = format!(
                    "then(block(lmb({}),phase_space(cut({cut_edges}))),block(lmb({}),surface({left_edges})),lmb({}))",
                    parent[0], parent[1], parent[2]
                );
                let error = term
                    .compile_sampling_bridge(&invalid, &runtime, &external_arrays, None)
                    .unwrap_err();
                assert!(
                    error
                        .to_string()
                        .contains("phase-space cut depends on omitted/active coordinates"),
                    "{error:?}"
                );
                assert_eq!(bridge.dimensions(), 9);
                assert_eq!(bridge.channels().len(), 2);
                let coordinates = [0.31, 0.27, 0.61, 0.42, 0.33, 0.73, 0.57, 0.23, 0.67];
                let channel = SamplingChannelId(1);
                let mapped = bridge.forward(channel, &coordinates).unwrap();
                // Both side consumers share the same literal host-dependent
                // prior, even though the second sees additional host-null input.
                assert_eq!(mapped.prepared_lu_hosts.len(), 1);
                let retained = &mapped.prepared_lu_hosts[0];
                assert_eq!(retained.plan.parent_lmb, parent);
                assert_eq!(retained.plan.required_prior_lmb, vec![parent[1]]);
                assert_eq!(retained.source.generating_channel, channel);
                assert_eq!(retained.source.target_channel, channel);
                let mut changed_null = coordinates;
                changed_null[3] = 0.36;
                changed_null[7] = 0.41;
                let changed = bridge.forward(channel, &changed_null).unwrap();
                assert_eq!(changed.prepared_lu_hosts.len(), 1);
                assert_eq!(retained.prior, changed.prepared_lu_hosts[0].prior);
                assert_eq!(retained.solution.solution, changed.prepared_lu_hosts[0].solution.solution);
                for t in [F(0.7), F(1.0), F(1.3)] {
                    assert_eq!(retained.ray.evaluate(&t), changed.prepared_lu_hosts[0].ray.evaluate(&t));
                }
                let recovered_host = bridge.inverse(channel, &mapped.raw_coordinates).unwrap().unwrap();
                assert_eq!(recovered_host.prepared_lu_hosts.len(), 1);
                let inverse_native = frame.inverse(&mapped.raw_coordinates, &[]).unwrap().coordinates;
                assert_eq!(recovered_host.prepared_lu_hosts[0].prior, inverse_native[3..6]);
                // Inverse work never overwrites the initial forward source.
                assert_eq!(mapped.prepared_lu_hosts[0].prior, retained.prior);
                if boost != 0.0 {
                    // An ordinary raw prefix does not first add BQ. Its small
                    // native component therefore exposes actual subtraction
                    // roundoff through native -> master -> native, unlike a
                    // cut prefix already rounded by the same BQ translation.
                    let mut ordinary_prefix = parameterization.clone();
                    ordinary_prefix.sampling_channels.default_channel_selection = vec!["ordinary_host".into()];
                    ordinary_prefix.sampling_channels.channel_definitions.get_mut(&graph_name).unwrap().insert(
                        "ordinary_host".into(), SamplingChannelDefinition {
                            channel_weight: None,
                            around: format!("then(lmb({}),block(lmb({}),at_cut(cut({cut_edges}),left(surface({left_edges})))),lmb({}))",
                                parent[1], parent[0], parent[2]),
                            parent_lmb: parent.clone(), on_cut: vec![host_id.0], ..Default::default()
                        });
                    let ordinary_bridge = term.compile_sampling_bridge(
                        &ordinary_prefix, &runtime, &external_arrays, None).unwrap();
                    let witness = (1..=8).map(|index| {
                        let mut cube = coordinates;
                        cube[0] = 0.025 * index as f64;
                        let forward = ordinary_bridge.forward(SamplingChannelId(0), &cube).unwrap();
                        let inverse = ordinary_bridge.inverse(SamplingChannelId(0), &forward.raw_coordinates)
                            .unwrap().unwrap();
                        (forward, inverse)
                    }).find(|(forward, inverse)|
                        forward.prepared_lu_hosts[0].prior != inverse.prepared_lu_hosts[0].prior)
                        .expect("boosted ordinary prefix must exhibit an actual native affine roundoff");
                    let (forward, inverse) = witness;
                    assert_eq!(forward.prepared_lu_hosts.len(), 1);
                    assert_eq!(inverse.prepared_lu_hosts.len(), 1);
                    let expected_prior = frame.inverse(&forward.raw_coordinates, &[]).unwrap().coordinates;
                    assert_eq!(inverse.prepared_lu_hosts[0].prior, expected_prior[3..6]);
                    assert_ne!(forward.prepared_lu_hosts[0].prior, inverse.prepared_lu_hosts[0].prior);
                    // Partition-time own inversion and a fresh direct inversion
                    // both evaluate q at the actual supplied point/context.
                    let inverse_log_density = inverse.map.inverse_jacobian.ln();
                    assert!((forward.partition.log_scores[0].unwrap() - inverse_log_density).abs() < 1.0e-12);
                }
                let tau = lu(&mapped.raw_coordinates);
                let physical_master = mapped.raw_coordinates.iter().map(|k| k * tau).collect_vec();
                let physical_native = frame.inverse(&physical_master, &[]).unwrap().coordinates;
                let master_loops = to_loops(&physical_master);
                let native_loops = to_loops(&physical_native);
                let host_value = host
                    .compute_self_and_r_derivative(
                        &F(1.0),
                        &master_loops,
                        &zero_loops,
                        &externals,
                        &masses,
                        &term.graph.loop_momentum_basis,
                    )
                    .0
                    .0;
                assert!(host_value.abs() < 2.0e-10, "{host_value}");
                for (surface, active_edge) in [(left, parent[0]), (right, parent[2])] {
                    let subspace = SubspaceData::new_from_parent_basis_edges(
                        &[EdgeIndex(active_edge)],
                        &term.graph.full_filter(),
                        basis_id,
                        &term.graph,
                        &lmbs,
                    )
                    .unwrap();
                    let global = surface
                        .compute_self_and_r_derivative(
                            &F(1.0),
                            &master_loops,
                            &zero_loops,
                            &externals,
                            &masses,
                            &term.graph.loop_momentum_basis,
                        )
                        .0
                        .0;
                    let native_global = surface
                        .compute_self_and_r_derivative(
                            &F(1.0),
                            &native_loops,
                            &zero_loops,
                            &externals,
                            &masses,
                            lmb,
                        )
                        .0
                        .0;
                    let subspace_value = surface
                        .compute_self_and_r_derivative_subspace(
                            &F(1.0),
                            &native_loops,
                            &zero_loops,
                            &externals,
                            &masses,
                            &subspace,
                            &lmbs,
                            &term.graph,
                        )
                        .0
                        .0;
                    let spatial: TiVec<crate::momentum::sample::ExternalIndex, _> =
                        externals.iter().map(|p| p.spatial).collect();
                    let energy_sum = |surface: &crate::cff::esurface::Esurface| {
                        surface
                            .energies
                            .iter()
                            .map(|edge| {
                                let p =
                                    lmb.edge_signatures[*edge].compute_momentum(&native_loops, &spatial);
                                (p.norm_squared().0 + masses[*edge].0.powi(2)).sqrt()
                            })
                            .sum::<f64>()
                    };
                    let boundary = energy_sum(surface) - energy_sum(host)
                        + surface.compute_shift_part_from_momenta(&externals, lmb).0
                        - host.compute_shift_part_from_momenta(&externals, lmb).0;
                    let index = parent.iter().position(|edge| *edge == active_edge).unwrap();
                    let p = &native_loops.0[index];
                    let q_minus_p = &externals[crate::momentum::sample::ExternalIndex(0)].spatial - p;
                    let analytic =
                        (p.norm_squared().0 + 1.0).sqrt() + (q_minus_p.norm_squared().0 + 1.0).sqrt() - 5.0;
                    assert!((global - analytic).abs() < 1.0e-9);
                    assert!((global - native_global).abs() < 1.0e-9);
                    assert!((global - subspace_value).abs() < 1.0e-9);
                    assert!((global - boundary).abs() < 1.0e-9);
                }
                let mut changed = coordinates;
                changed[3] += 0.07;
                changed[6] -= 0.09;
                let other = bridge.forward(channel, &changed).unwrap();
                assert!((lu(&other.raw_coordinates) - tau).abs() < 1.0e-10);
                assert_eq!(&mapped.raw_coordinates[3..6], &other.raw_coordinates[3..6]);

                // Full 9D finite differences include cut-to-side off-diagonal
                // derivatives; multiplying only independent radial Jacobians
                // would miss the two physical-to-raw t^(-3) factors.
                let check_jacobian = |bridge: &SamplingChannelBridge| {
                    let mapped = bridge.forward(channel, &coordinates).unwrap();
                    let step = 2.0e-6;
                    let mut jacobian = vec![vec![0.0; 9]; 9];
                    for axis in 0..9 {
                        let mut plus = coordinates;
                        let mut minus = coordinates;
                        plus[axis] += step;
                        minus[axis] -= step;
                        let plus = bridge.forward(channel, &plus).unwrap();
                        let minus = bridge.forward(channel, &minus).unwrap();
                        for (row, values) in jacobian.iter_mut().enumerate() {
                            values[axis] =
                                (plus.raw_coordinates[row] - minus.raw_coordinates[row]) / (2.0 * step);
                        }
                    }
                    assert!(jacobian[0][0].abs() > 1.0e-3);
                    let finite_difference = SamplingMapAffine::new(jacobian, vec![0.0; 9])
                        .unwrap()
                        .determinant();
                    assert!(
                        (finite_difference / mapped.map.jacobian - 1.0).abs() < 3.0e-5,
                        "{finite_difference} vs {}",
                        mapped.map.jacobian
                    );
                };
                check_jacobian(&bridge);
                // Attach the actual runtime LU h profile to the reduced cut
                // block, then retain both prepared side maps. Profile-free and
                // matched variants coexist without overwriting shared geometry.
                let mut matched = parameterization.clone();
                matched
                    .sampling_channels
                    .channel_definitions
                    .get_mut(&graph_name)
                    .unwrap()
                    .get_mut("both")
                    .unwrap()
                    .radial_profile = Some(SamplingRadialProfile::default());
                let matched_bridge = term
                    .compile_sampling_bridge(&matched, &runtime, &external_arrays, None)
                    .unwrap();
                let matched_point = matched_bridge.forward(channel, &coordinates).unwrap();
                assert!(
                    matched_point
                        .map
                        .diagnostics
                        .iter()
                        .any(|value| value.contains("max_occurrence=2")),
                    "{:?}",
                    matched_point.map.diagnostics
                );
                assert_ne!(matched_point.raw_coordinates, mapped.raw_coordinates);
                check_jacobian(&matched_bridge);
                for id in [SamplingChannelId(0), SamplingChannelId(1)] {
                    let inverse = matched_bridge
                        .inverse(id, &matched_point.raw_coordinates)
                        .unwrap().expect("full-support map must contain the supplied point");
                    let recovered = matched_bridge
                        .forward(id, &inverse.map.coordinates)
                        .unwrap();
                    assert!(
                        recovered
                            .raw_coordinates
                            .iter()
                            .zip(&matched_point.raw_coordinates)
                            .all(|(a, b)| (a - b).abs() < 1.0e-7)
                    );
                }
                for id in [SamplingChannelId(0), SamplingChannelId(1)] {
                    let inverse = bridge.inverse(id, &mapped.raw_coordinates).unwrap().expect("full-support map must contain the supplied point");
                    let recovered = bridge.forward(id, &inverse.map.coordinates).unwrap();
                    assert!(
                        recovered
                            .raw_coordinates
                            .iter()
                            .zip(&mapped.raw_coordinates)
                            .all(|(a, b)| (a - b).abs() < 1.0e-7)
                    );
                }
                let report = SamplingChannelBridgeAcceptanceReport::normalized_gaussian(
                    &bridge,
                    8192,
                    1.5,
                    &[0.2, -0.1, 0.3, 0.1, 0.2, -0.1, -0.2, 0.1, 0.2],
                )
                .unwrap();
                assert!((report.normalization - 1.0).abs() < 0.06, "{report:?}");
                assert!(
                    (report.second_moment / report.expected_second_moment - 1.0).abs() < 0.08,
                    "{report:?}"
                );

                if boost == 0.0 {
                    // Finite I/t entries can still have an unrepresentable
                    // determinant. This must request precision rescue, never
                    // declare an absent surface or accept zero proposal support.
                    let tiny = [0.3, 0.2, 0.1, 1.0, -0.5, 0.2, 0.7, 0.1, -0.3].map(|v| v * 1.0e-110);
                    let error = bridge.inverse(channel, &tiny).unwrap_err();
                    assert!(
                        matches!(
                            error.downcast_ref::<SamplingEvaluationError>(),
                            Some(SamplingEvaluationError::Unrepresentable { .. })
                        ),
                        "{error:?}"
                    );
                    let native_externals = external_arrays
                        .iter()
                        .map(|p| p.map(|v| F::<ArbPrec>::from_f64(v).0))
                        .collect_vec();
                    let native_bridge = term
                        .compile_sampling_bridge(&parameterization, &runtime, &native_externals, None)
                        .unwrap();
                    let native_tiny = tiny.map(|v| F::<ArbPrec>::from_f64(v).0);
                    let recovered = native_bridge.inverse(channel, &native_tiny).unwrap().expect("full-support map must contain the supplied point");
                    assert!(
                        recovered.map.jacobian.is_finite() && recovered.map.inverse_jacobian.is_finite()
                    );
                    assert!(recovered.map.jacobian > F::<ArbPrec>::default().zero().0);
                }

                // The same complete physical raised-cut/CT estimator is used
                // by summed channels, explicit channel MC, and direct momenta.
                runtime.sampling = SamplingSettings::MultiChanneling(MultiChannelingSettings {
                    parameterization_settings: parameterization.clone(),
                });
                runtime.stability.rotation_axis.clear();
                runtime.stability.levels = vec![StabilityLevelSetting::default_double()];
                *integrand.get_mut_settings() = runtime.clone();
                integrand.warm_up(&model).unwrap();
                let sample = Sample::Continuous(F(1.0), coordinates.iter().copied().map(F).collect());
                let reference = GaussianReferenceFunction::new(1.5, vec![0.2; 9]).unwrap();
                let summed_reference = integrand
                    .evaluate_reference_sample_detailed(&sample, &reference)
                    .unwrap();
                assert_eq!(summed_reference.evaluation.evaluation_metadata.canonical_physical_preparation_time, std::time::Duration::ZERO);
                let summed = integrand
                    .evaluate_samples_raw(
                        EvaluationTarget::Physical(&model),
                        std::slice::from_ref(&sample),
                        0,
                        false,
                        false,
                        Complex::new(F(0.0), F(0.0)),
                    )
                    .unwrap()
                    .samples
                    .remove(0);
                assert!(summed.evaluation_metadata.canonical_physical_preparation_time > std::time::Duration::ZERO);
                assert!(summed.evaluation_metadata.integrand_evaluation_time >= summed.evaluation_metadata.canonical_physical_preparation_time);
                assert!(
                    !summed.evaluation_metadata.is_nan,
                    "{}",
                    summed.evaluation_metadata
                );
                assert!(summed.integrand_result.re.0.abs() + summed.integrand_result.im.0.abs() > 0.0);
                assert!(!summed.event_groups.is_empty());
                let mut direct_sum = Complex::new(F(0.0), F(0.0));
                let mut direct_absolute = Complex::new(F(0.0), F(0.0));
                let mut direct_results = Vec::new();
                for id in [SamplingChannelId(0), SamplingChannelId(1)] {
                    let point = bridge.forward(id, &coordinates).unwrap();
                    let direct = integrand
                        .evaluate_momentum_configuration(
                            &model,
                            &MomentumSpaceEvaluationInput {
                                loop_momenta: to_loops(&point.raw_coordinates).0,
                                integrator_weight: F(1.0),
                                graph_id: Some(0),
                                group_id: None,
                                orientation: None,
                                channel_id: None,
                            },
                            false,
                        )
                        .unwrap();
                    assert!(
                        !direct.evaluation_metadata.is_nan,
                        "{}",
                        direct.evaluation_metadata
                    );
                    assert!(!direct.event_groups.is_empty());
                    let factor = point.selected_factor().unwrap();
                    direct_sum += direct.integrand_result * F(factor);
                    direct_absolute += Complex::new(direct.integrand_result.re.abs(), direct.integrand_result.im.abs()) * F(factor);
                    direct_results.push((direct, factor));
                }
                for (a, b) in [
                    (summed.integrand_result.re.0, direct_sum.re.0),
                    (summed.integrand_result.im.0, direct_sum.im.0),
                ] {
                    assert!(
                        (a - b).abs() <= 1.0e-8 * a.abs().max(b.abs()).max(1.0e-25),
                        "{a} != {b}"
                    );
                }
                let SamplingSettings::MultiChanneling(multichanneling) = runtime.sampling.clone() else {
                    unreachable!()
                };
                integrand.get_mut_settings().sampling =
                    SamplingSettings::DiscreteGraphs(DiscreteGraphSamplingSettings {
                        sample_orientations: false,
                        sampling_type: DiscreteGraphSamplingType::SamplingMultiChanneling(multichanneling),
                        ..Default::default()
                    });
                integrand.warm_up(&model).unwrap();
                let absolute = summed.absolute_integrand_result.unwrap();
                for (a, b) in [(absolute.re.0, direct_absolute.re.0), (absolute.im.0, direct_absolute.im.0)] {
                    assert!((a-b).abs() <= 1.0e-8 * a.abs().max(b.abs()).max(1.0e-25));
                }
                let mut explicit_sum = Complex::new(F(0.0), F(0.0));
                let mut explicit_absolute = Complex::new(F(0.0), F(0.0));
                let mut reference_sum = 0.0;
                let mut moment_sum = 0.0;
                for (id, (direct, factor)) in direct_results.iter().enumerate() {
                    let discrete = Sample::Discrete(
                        F(1.0),
                        0,
                        Some(Box::new(Sample::Discrete(
                            F(1.0),
                            id,
                            Some(Box::new(sample.clone())),
                        ))),
                    );
                    if id == 1 {
                        let ProcessIntegrand::CrossSection(inner) = &mut integrand else { unreachable!() };
                        crate::integrands::process::tests::check_host_source_transport(
                            inner, &model, &discrete, 0, SamplingChannelId(id),
                        ).unwrap();
                    }
                    let reference = integrand
                        .evaluate_reference_sample_detailed(&discrete, &reference)
                        .unwrap();
                    reference_sum += reference.evaluation.integrand_result.re.0;
                    moment_sum += reference.moments.second_moment.0;
                    let selected = integrand
                        .evaluate_samples_raw(
                            EvaluationTarget::Physical(&model),
                            &[discrete],
                            0,
                            false,
                            false,
                            Complex::new(F(0.0), F(0.0)),
                        )
                        .unwrap()
                        .samples
                        .remove(0);
                    assert!(
                        !selected.evaluation_metadata.is_nan,
                        "{}",
                        selected.evaluation_metadata
                    );
                    let direct_events = direct
                        .event_groups
                        .iter()
                        .flat_map(|group| group.iter())
                        .collect_vec();
                    let selected_events = selected
                        .event_groups
                        .iter()
                        .flat_map(|group| group.iter())
                        .collect_vec();
                    assert!(!selected_events.is_empty());
                    assert_eq!(selected_events.len(), direct_events.len());
                    assert_eq!(selected.event_groups.len(), direct.event_groups.len());
                    for (selected, direct) in selected_events.iter().zip(direct_events) {
                        assert_eq!(selected.cut_info.cut_id, direct.cut_info.cut_id);
                        for (a, b) in [
                            (selected.weight.re.0, direct.weight.re.0 * factor),
                            (selected.weight.im.0, direct.weight.im.0 * factor),
                        ] {
                            assert!(
                                (a - b).abs() < 1.0e-8 * a.abs().max(b.abs()).max(1.0e-25),
                                "event {a} != {b}"
                            );
                        }
                    }
                    explicit_sum += selected.integrand_result;
                    explicit_absolute += selected.absolute_integrand_result.unwrap();
                }
                assert!(
                    (reference_sum - summed_reference.evaluation.integrand_result.re.0).abs() < 1.0e-11
                );
                assert!((moment_sum - summed_reference.moments.second_moment.0).abs() < 1.0e-10);
                for (a, b) in [(absolute.re.0, explicit_absolute.re.0), (absolute.im.0, explicit_absolute.im.0)] {
                    assert!((a-b).abs() <= 1.0e-8 * a.abs().max(b.abs()).max(1.0e-25));
                }
                assert!(
                    (explicit_sum.re.0 - summed.integrand_result.re.0).abs()
                        < 1.0e-8 * summed.integrand_result.re.0.abs().max(1.0e-25)
                );
                assert!(
                    (explicit_sum.im.0 - summed.integrand_result.im.0).abs()
                        < 1.0e-8 * summed.integrand_result.im.0.abs().max(1.0e-25)
                );

                // Explicit channel selectors retain the source metadata in the
                // canonical prepass. Bare raw input has no artificial channel;
                // its empty accepted set must agree in every physical probe.
                let mut channel_filtered = integrand.clone();
                channel_filtered.get_mut_settings().quantities.insert(
                    "source_channel".into(), crate::observables::QuantitySettings::SamplingChannelId {},
                );
                channel_filtered.get_mut_settings().selectors.insert(
                    "source_channel".into(), serde_json::from_value(serde_json::json!({
                        "quantity": "source_channel", "active": true,
                        "selector": "discrete_range", "min": channel.0, "max": channel.0,
                    })).unwrap(),
                );
                channel_filtered.warm_up(&model).unwrap();
                let rejected = channel_filtered.evaluate_momentum_configuration(
                    &model, &MomentumSpaceEvaluationInput {
                        loop_momenta: to_loops(&mapped.raw_coordinates).0,
                        integrator_weight: F(1.0), graph_id: None, group_id: Some(GroupId(0)),
                        orientation: None, channel_id: None,
                    }, false,
                ).unwrap();
                assert!(!rejected.evaluation_metadata.is_nan);
                assert_eq!(rejected.integrand_result, Complex::new(F(0.0), F(0.0)));
                assert_eq!(rejected.evaluation_metadata.accepted_event_count, 0);
                let accepted = channel_filtered.evaluate_samples_raw(
                    EvaluationTarget::Physical(&model),
                    &[Sample::Discrete(F(1.0), 0, Some(Box::new(Sample::Discrete(
                        F(1.0), channel.0, Some(Box::new(sample.clone())),
                    ))))], 0, false, false, Complex::new(F(0.0), F(0.0)),
                ).unwrap().samples.remove(0);
                assert!(!accepted.evaluation_metadata.is_nan, "{}", accepted.evaluation_metadata);
                assert!(accepted.integrand_result.re.0.abs() + accepted.integrand_result.im.0.abs() > 0.0);
                assert!(accepted.evaluation_metadata.accepted_event_count > 0);

                // CT-off never fills the overlap sample cache. Its actual
                // raised-cut result must still equal the retained original
                // cut weights, with the same direct/selected sampling factors.
                let mut ct_off = integrand.clone();
                ct_off.get_mut_settings().subtraction.disable_threshold_subtraction = true;
                ct_off.warm_up(&model).unwrap();
                let bare = ct_off.evaluate_momentum_configuration(
                    &model,
                    &MomentumSpaceEvaluationInput {
                        loop_momenta: to_loops(&mapped.raw_coordinates).0,
                        integrator_weight: F(1.0), graph_id: Some(0), group_id: None,
                        orientation: None, channel_id: None,
                    },
                    false,
                ).unwrap();
                // Without an active threshold the subtracted integrand needs no
                // canonical geometry and is the bare one, bit for bit.
                let mut inactive = integrand.clone();
                let settings = inactive.get_settings().clone();
                let momenta = to_loops(&mapped.raw_coordinates).0;
                let ProcessIntegrand::CrossSection(cross_section) = &mut inactive else {
                    unreachable!("the fixture is a cross section")
                };
                let term = &mut cross_section.data.graph_terms[0];
                assert!(term.counterterm.has_active_thresholds());
                assert!(term.needs_physical_overlaps(&momenta, &model, &settings).unwrap());
                for active in term.counterterm.active_left_thresholds.iter_mut().flatten()
                    .chain(term.counterterm.active_right_thresholds.iter_mut().flatten())
                {
                    *active = false;
                }
                assert!(!term.counterterm.has_active_thresholds());
                assert!(!term.needs_physical_overlaps(&momenta, &model, &settings).unwrap());
                let unsubtracted = inactive.evaluate_momentum_configuration(
                    &model,
                    &MomentumSpaceEvaluationInput {
                        loop_momenta: momenta,
                        integrator_weight: F(1.0), graph_id: Some(0), group_id: None,
                        orientation: None, channel_id: None,
                    },
                    false,
                ).unwrap();
                assert_eq!(unsubtracted.integrand_result, bare.integrand_result);
                let selected = ct_off.evaluate_samples_raw(
                    EvaluationTarget::Physical(&model),
                    &[Sample::Discrete(F(1.0), 0, Some(Box::new(Sample::Discrete(
                        F(1.0), channel.0, Some(Box::new(sample.clone())),
                    ))))],
                    0, false, false, Complex::new(F(0.0), F(0.0)),
                ).unwrap().samples.remove(0);
                for result in [&bare, &selected] {
                    assert_eq!(result.evaluation_metadata.canonical_physical_preparation_time, std::time::Duration::ZERO);
                    assert!(!result.evaluation_metadata.is_nan);
                    assert!(result.integrand_result.re.0.is_finite() && result.integrand_result.im.0.is_finite());
                    assert!(result.integrand_result.re.0.abs() + result.integrand_result.im.0.abs() > 0.0);
                    assert!(!matches!(result.evaluation_metadata.stability_results.last().unwrap().status, StabilityStatus::Unstable(_)));
                }
                let original_events = direct_results[channel.0].0.event_groups.iter().flat_map(|group| group.iter()).collect_vec();
                let bare_events = bare.event_groups.iter().flat_map(|group| group.iter()).collect_vec();
                assert_eq!(bare_events.len(), original_events.len());
                assert!(!bare_events.is_empty());
                let mut original_sum = Complex::new(F(0.0), F(0.0));
                for (event, original) in bare_events.iter().zip(original_events) {
                    assert_eq!(event.cut_info.cut_id, original.cut_info.cut_id);
                    let weights = &original.additional_weights.weights;
                    let expected = weights[&AdditionalWeightKey::Original]
                        * weights[&AdditionalWeightKey::FullMultiplicativeFactor];
                    original_sum += expected;
                    for (actual, expected) in [(event.weight.re.0, expected.re.0), (event.weight.im.0, expected.im.0)] {
                        assert!((actual - expected).abs() <= 1.0e-8 * actual.abs().max(expected.abs()).max(1.0e-25), "cut {}: {actual} != {expected}", event.cut_info.cut_id);
                    }
                }
                let factor = direct_results[channel.0].1;
                for (actual, expected) in [
                    (bare.integrand_result.re.0, original_sum.re.0),
                    (bare.integrand_result.im.0, original_sum.im.0),
                    (selected.integrand_result.re.0, bare.integrand_result.re.0 * factor),
                    (selected.integrand_result.im.0, bare.integrand_result.im.0 * factor),
                ] {
                    assert!((actual - expected).abs() <= 1.0e-8 * actual.abs().max(expected.abs()).max(1.0e-25), "{actual} != {expected}");
                }
            }
        }).unwrap().join().unwrap();
}

#[test]
fn hosted_joint_kite_preserves_original_equations_and_physical_sum() {
    std::thread::Builder::new()
        .name("hosted-joint-kite".into())
        .stack_size(128 * 1024 * 1024)
        .spawn(|| -> eyre::Result<()> {
            use crate::DependentMomentaConstructor;
            use crate::cff::esurface::{Esurface, EsurfaceRay};
            use crate::graph::LmbIndex;
            use crate::integrands::process::{GaussianReferenceFunction, GraphTerm, ProcessIntegrandImpl, SamplingChannelId, SamplingExpressionEvaluator, SamplingMapComponent, SharedEnergyJointMap};
            use crate::integrands::process::sampling::context::SamplingMapContext;
            use crate::momentum::ThreeMomentum;
            use crate::momentum::sample::{ExternalThreeMomenta, LoopMomenta, Subspace, SubspaceData};
            use crate::settings::runtime::{SamplingChannelDefinition, SamplingChannelWeight, SamplingSettingsParser};
            use crate::utils::{ArbPrec, FloatLike, QuadFloat, SamplingFloat};
            use crate::utils::newton_solver::{RadialRootDiagnostics, RadialRootIdentity};
            use itertools::Itertools;
            use typed_index_collections::TiVec;

            test_initialise()?;
            let mut model = Model::from_json(SCALARS_2P_3P_MODEL)?;
            crate::utils::test_utils::ModelFixtureExt::set_fixture_values(&mut model, [("mass_scalar_2", Complex::new(F(3.0), F(0.0)))])?;
            // Reuse the existing kite as a forward graph. Heavy fixed cut lines
            // permit two light varying energies on each side of their threshold.
            let mut graph_text = include_str!("../../../../tests/resources/graphs/massive_kite.dot")
                .replace("massive_kite {", "hosted_joint_kite { final_state=\"scalar_1,scalar_1|scalar_2,scalar_2|scalar_1,scalar_1,scalar_2\";")
                .replace("    ext_out [style=invis];\n", "")
                .replace("ext_out", "ext_in")
                .replace("ext_in [style=invis]", "ext_in [style=invis, is_cut=0]")
                .replace("id=3, particle=scalar_1", "id=3, particle=scalar_2")
                .replace("id=4, particle=scalar_1", "id=4, particle=scalar_2");
            // Sewing external ports permutes EdgeIndex. Explicit names preserve
            // the logical energy roles; resolve them only after generation.
            for original in 2..=6 {
                graph_text = graph_text.replace(
                    &format!("id={original},"),
                    &format!("id={original}, name=original_{original},"),
                );
            }
            let graph = crate::graph::Graph::from_dot(graph_text.as_str(), &model).map(|mut graphs| { assert_eq!(graphs.len(),1); graphs.remove(0) })?;
            let mut generation = generation_settings();
            generation.override_lmb_heuristics = true;
            let mut runtime = runtime_settings();
            runtime.kinematics.e_cm = 40.0_f64.sqrt();
            runtime.kinematics.externals = toml::from_str(&format!(
                "type='constant'\n[data]\nmomenta=[[{},0.0,0.0,1.0]]\nhelicities=['summed_averaged']",
                41.0_f64.sqrt()
            ))?;
            let mut cross_section = preprocess_graph(graph, &model, &generation, &runtime);
            assert_every_discovered_cut_is_grouped(&cross_section);
            let definition = ProcessDefinition::from_cross_section_graphs(&cross_section.supergraphs, &model)?;
            cross_section.build_integrand(
                &model,
                &definition,
                &GlobalSettings {
                    generation,
                    ..Default::default()
                },
                (&runtime).into(),
                &generation_pool(),
            )?;
            let mut integrand = cross_section.integrand.take().unwrap();
            integrand.warm_up(&model)?;
            let ProcessIntegrand::CrossSection(inner) = &integrand else {
                unreachable!()
            };
            let term = &inner.data.graph_terms[0];
            let [e2, e3, e4, e5, e6] = [2, 3, 4, 5, 6].map(|original| {
                term.graph
                    .edge_name_to_index(&format!("original_{original}"))
                    .expect("explicit original energy name survives sewing")
                    .0
            });
            let mut host_edges = [e3, e4];
            host_edges.sort_unstable();
            let target_edges = [vec![e2, e4, e6], vec![e3, e5, e6]].map(|mut edges| {
                edges.sort_unstable();
                edges
            });
            let (host_id, host) = term
                .cut_esurface
                .iter_enumerated()
                .find(|(_, surface)| {
                    surface
                        .energies
                        .iter()
                        .map(|edge| edge.0)
                        .sorted()
                        .eq(host_edges.iter().copied())
                })
                .expect("generated heavy two-particle host");
            let select = |edges: &[usize]| -> &Esurface {
                term.topological_threshold_esurfaces
                            .iter()
                            .find(|surface| {
                                surface
                                    .energies
                                    .iter()
                                    .map(|edge| edge.0)
                                    .sorted()
                                    .eq(edges.iter().copied())
                            })
                            .unwrap_or_else(|| panic!(
                                "missing original target {edges:?}; topological={:?}; physical cuts={:?}; CFF cache={:?}; parent={:?}",
                                term.topological_threshold_esurfaces,
                                term.cut_esurface,
                                term.graph.surface_cache.esurface_cache,
                                term.graph.loop_momentum_basis,
                            ))
            };
            let targets = [select(&target_edges[0]), select(&target_edges[1])];
            let original_keys = term.production_orientation_keys().to_vec();
            assert!(!original_keys.is_empty());
            let original_cuts = term.cut_esurface.len();
            let original_groups = term.cut_group_data.cut_groups.len();

            let parser = SamplingSettingsParser {
                sampling_multichanneling: true,
                sampling_channel_weight: SamplingChannelWeight::MapDensity,
                default_channel_selection: vec!["joint".into(), "ordinary".into()],
                channel_definitions: BTreeMap::from([(
                    term.graph.name.clone(),
                    BTreeMap::from([
                        (
                            "joint".into(),
                            SamplingChannelDefinition {
                                channel_weight: None,
                                around: format!(
                                    "then(complement({e4}),block(lmb({e5}),at_cut(cut({}),intersect(surface({}),surface({})))))",
                                    host_edges.iter().join(","),
                                    target_edges[0].iter().join(","),
                                    target_edges[1].iter().join(",")
                                ),
                                parent_lmb: vec![e4, e5],
                                on_cut: vec![host_id.0],
                                ..Default::default()
                            },
                        ),
                        (
                            "ordinary".into(),
                            SamplingChannelDefinition {
                                channel_weight: None,
                                around: format!("lmb({e4},{e6})"),
                                parent_lmb: vec![e4, e6],
                                ..Default::default()
                            },
                        ),
                    ]),
                )]),
                ..Default::default()
            };
            runtime.sampling = toml::from_str(&toml::to_string(&parser)?)?;
            let parameterization = runtime.sampling.get_parameterization_settings().unwrap();

            fn check_native<T: FloatLike>(
                term: &crate::integrands::process::cross_section::CrossSectionGraphTerm,
                model: &Model,
                host: &Esurface,
                targets: [&Esurface; 2],
                runtime: &RuntimeSettings,
                parameterization: &crate::settings::runtime::ParameterizationSettings,
                program: SamplingExpressionEvaluator,
            ) -> eyre::Result<Vec<T>> {
                let parent =
                    &parameterization.sampling_channels.channel_definitions[&term.graph.name]["joint"]
                        .parent_lmb;
                let one = F::<T>::default().one();
                let zero = one.zero();
                let externals = runtime
                    .kinematics
                    .externals
                    .get_dependent_externals::<T>(DependentMomentaConstructor::CrossSection)?;
                let external_arrays = externals
                    .iter()
                    .map(|p| {
                        [
                            p.temporal.value.0.clone(),
                            p.spatial.px.0.clone(),
                            p.spatial.py.0.clone(),
                            p.spatial.pz.0.clone(),
                        ]
                    })
                    .collect_vec();
                let spatial: ExternalThreeMomenta<F<T>> =
                    externals.iter().map(|p| p.spatial.clone()).collect();
                let masses = term.graph.get_real_mass_vector::<T>(model);
                let lmbs = TiVec::from(vec![
                    term.multi_channeling_setup.sampling_parent_lmb(parent)?,
                ]);
                let id = LmbIndex::from(0);
                let lmb = &lmbs[id];
                let frame = term
                    .multi_channeling_setup
                    .lmb_frame_map(lmb, &external_arrays)?;
                assert_ne!(term.graph.loop_momentum_basis.loop_edges, lmb.loop_edges);
                assert!(
                    frame
                        .inverse(&vec![zero.0.clone(); 6], &[])?
                        .coordinates
                        .iter()
                        .all(|v| *v == zero.0)
                );
                let subspace = SubspaceData::new_from_parent_basis_edges(
                    &[EdgeIndex(parent[1])],
                    &term.graph.full_filter(),
                    id,
                    &term.graph,
                    &lmbs,
                )?;
                let active = subspace.iter_lmb_indices().next().unwrap();
                let prior = lmb
                    .loop_edges
                    .iter_enumerated()
                    .find_map(|(i, edge)| (*edge == EdgeIndex(parent[0])).then_some(i))
                    .unwrap();
                assert!(
                    host.energies
                        .iter()
                        .all(|edge| lmb.edge_signatures[*edge].internal.to_momtrop_format()[active.0] == 0)
                );
                let (prepare, common) = targets[0].sampling_joint_geometry_in_subspace(
                    targets[1],
                    &subspace,
                    &lmbs,
                    &term.graph,
                    &masses,
                    &externals,
                    &[prior],
                )?;
                let raw_prior = [
                    one.from_usize(3) / one.from_usize(5),
                    one.from_usize(4) / one.from_usize(5),
                    -(&one / one.from_usize(2)),
                ];
                let mut loops = LoopMomenta::from_iter(
                    (0..2).map(|_| ThreeMomentum::new(zero.clone(), zero.clone(), zero.clone())),
                );
                loops[prior] = ThreeMomentum::new(
                    raw_prior[0].clone(),
                    raw_prior[1].clone(),
                    raw_prior[2].clone(),
                );
                let (_, root) = host
                    .solve_lu_cut(
                        &loops,
                        &externals,
                        &masses,
                        lmb,
                        &F::<T>::from_f64(runtime.kinematics.e_cm),
                        &mut RadialRootDiagnostics::default(),
                        &RadialRootIdentity::new("hosted joint fixture".into()),
                    )
                    .map_err(|error| eyre::eyre!("{error:?}"))?;
                // Off-root preparation must preserve both original equations.
                // In particular, Q-E_fixed is not replaced by a cut identity.
                for tau in [one.clone(), one.from_usize(101) / one.from_usize(100)] {
                    let context = raw_prior.each_ref().map(|v| (v * &tau).0);
                    let geometry = prepare(&context)?;
                    loops[prior] = ThreeMomentum::new(
                        F(context[0].clone()),
                        F(context[1].clone()),
                        F(context[2].clone()),
                    );
                    loops[active] = ThreeMomentum::new(
                        &one / one.from_usize(4),
                        -(&one / one.from_usize(3)),
                        &one / one.from_usize(5),
                    );
                    let x: ThreeMomentum<F<T>> = common.compute_momentum(&loops, &spatial);
                    let e0 = (x.norm_squared() + F(geometry.masses[0].clone()).square()).sqrt();
                    for (index, target) in targets.into_iter().enumerate() {
                        let s = &geometry.shifts[index];
                        let partner =
                            &x + &ThreeMomentum::new(F(s[0].clone()), F(s[1].clone()), F(s[2].clone()));
                        let matched = &e0
                            + (partner.norm_squared() + F(geometry.masses[index + 1].clone()).square())
                                .sqrt()
                            - F(geometry.energy_sums[index].clone());
                        let original = target.compute_from_momenta(lmb, &masses, &loops, &externals);
                        assert!((matched - original).abs() < one.epsilon().sqrt() * one.from_usize(100));
                    }
                    if tau > one {
                        assert!(
                            host.compute_from_momenta(lmb, &masses, &loops, &externals)
                                .abs()
                                > &one / one.from_usize(1000)
                        );
                    }
                }
                let context = raw_prior.each_ref().map(|v| (v * &root.solution).0);
                let beta = runtime.kinematics.e_cm * parameterization.b;
                loops[prior] = ThreeMomentum::new(
                    F(context[0].clone()),
                    F(context[1].clone()),
                    F(context[2].clone()),
                );
                loops[active] = ThreeMomentum::new(zero.clone(), zero.clone(), zero.clone());
                let common_offset: ThreeMomentum<F<T>> = common.compute_momentum(&loops, &spatial);
                assert!(common_offset.norm_squared() > one.from_usize(1));
                assert_eq!(common_offset, -&loops[prior]);
                let kernel = SharedEnergyJointMap::new(
                    prepare,
                    3,
                    F::<T>::from_f64(beta).0,
                    one.0.clone(),
                    beta,
                    program,
                )?;
                let active_cube = [19, 31, 67].map(|v| (one.from_usize(v) / one.from_usize(100)).0);
                let mapped = kernel.forward(&active_cube, &mut SamplingMapContext::detached(&context))?;
                assert!(
                    mapped
                        .diagnostics
                        .iter()
                        .any(|d| d.contains("certified normal disk"))
                );
                let raw_native = raw_prior
                    .into_iter()
                    .map(|v| v.0)
                    .chain(
                        mapped
                            .point
                            .into_iter()
                            .zip([common_offset.px, common_offset.py, common_offset.pz])
                            .map(|(v, c)| ((F(v) - c) / &root.solution).0),
                    )
                    .collect_vec();
                let raw = frame
                    .forward(&raw_native, &mut SamplingMapContext::detached(&[]))?
                    .point;
                let bridge =
                    term.compile_sampling_bridge(parameterization, runtime, &external_arrays, None)?;
                assert_eq!(bridge.channels().len(), 2);
                assert_eq!(bridge.dimensions(), 6);
                let inverse = bridge
                    .inverse(SamplingChannelId(0), &raw)?
                    .expect("regular hosted compact point");
                let forward = bridge.forward(SamplingChannelId(0), &inverse.map.coordinates)?;
                assert_eq!(forward.prepared_lu_hosts.len(), 1);
                assert!(
                    (F(forward.map.jacobian) * F(inverse.map.inverse_jacobian) - &one).abs()
                        < one.epsilon().sqrt() * one.from_usize(1000)
                );
                assert!(
                    bridge
                        .inverse(SamplingChannelId(1), &forward.raw_coordinates)?
                        .is_some()
                );
                Ok(inverse.map.coordinates)
            }
            // The actual cut residue retains the original spectator equations.
            let generated = &cross_section.supergraphs[0];
            let production = &generated
                .derived_data
                .expressions[&three_dimensional_reps::generation::RepresentationMode::Cff]
                .expression;
            let group = generated
                .derived_data
                .cut_group_data
                .cut_groups
                .iter()
                .find(|group| group.cuts.contains(&host_id))
                .unwrap();
            let residues = production
                .clone()
                .select_esurface_residue(
                    &group.related_esurface_group,
                    three_dimensional_reps::RepresentationMode::Cff,
                );
            for target in targets {
                let id = production
                    .surfaces
                    .esurface_cache
                    .iter_enumerated()
                    .find_map(|(id, candidate)| (candidate == target).then_some(id))
                    .expect("original generated target ID");
                assert!(
                    residues
                        .iter()
                        .any(|residue| !residue.get_orientations_with_esurface(id).is_empty())
                );
                assert!(
                    residues
                        .iter()
                        .all(|residue| &residue.surfaces.esurface_cache[id] == target)
                );
            }
            let program = SharedEnergyJointMap::<f64>::compile_program()?;
            let cube = check_native::<f64>(
                term,
                &model,
                host,
                targets,
                &runtime,
                &parameterization,
                program.clone(),
            )?;
            check_native::<QuadFloat>(
                term,
                &model,
                host,
                targets,
                &runtime,
                &parameterization,
                program.clone(),
            )?;
            check_native::<SamplingFloat>(
                term,
                &model,
                host,
                targets,
                &runtime,
                &parameterization,
                program.clone(),
            )?;
            let original_host = host.clone();
            let original_targets = targets.map(Clone::clone);
            check_native::<ArbPrec>(
                term,
                &model,
                host,
                targets,
                &runtime,
                &parameterization,
                program,
            )?;
            // Both complete-frame and fixed-prior determinants use the actual
            // registered map. The alternate parent makes c0=-q4 nonzero.
            let externals = runtime
                .kinematics
                .externals
                .get_dependent_externals::<f64>(DependentMomentaConstructor::CrossSection)?;
            let external_arrays = externals
                .iter()
                .map(|p| {
                    [
                        p.temporal.value.0,
                        p.spatial.px.0,
                        p.spatial.py.0,
                        p.spatial.pz.0,
                    ]
                })
                .collect_vec();
            let bridge =
                term.compile_sampling_bridge(&parameterization, &runtime, &external_arrays, None)?;
            let parent = term.multi_channeling_setup.sampling_parent_lmb(&[e4, e5])?;
            let frame = term
                .multi_channeling_setup
                .lmb_frame_map(&parent, &external_arrays)?;
            let mapped = bridge.forward(SamplingChannelId(0), &cube)?;
            let step = 2e-6;
            let mut full_j = vec![vec![0.0; 6]; 6];
            let mut active_j = vec![vec![0.0; 3]; 3];
            for axis in 0..6 {
                let mut plus = cube.clone();
                let mut minus = cube.clone();
                plus[axis] += step;
                minus[axis] -= step;
                let plus = bridge.forward(SamplingChannelId(0), &plus)?;
                let minus = bridge.forward(SamplingChannelId(0), &minus)?;
                for (row, values) in full_j.iter_mut().enumerate() {
                    values[axis] = (plus.raw_coordinates[row] - minus.raw_coordinates[row]) / (2.0 * step);
                }
                if axis >= 3 {
                    let plus = frame.inverse(&plus.raw_coordinates, &[])?.coordinates;
                    let minus = frame.inverse(&minus.raw_coordinates, &[])?.coordinates;
                    for (row, values) in active_j.iter_mut().enumerate() {
                        values[axis - 3] = (plus[row + 3] - minus[row + 3]) / (2.0 * step);
                    }
                }
            }
            let full_det =
                crate::integrands::process::sampling::maps::SamplingMapAffine::new(full_j, vec![0.0; 6])?
                    .determinant();
            assert!((full_det / mapped.map.jacobian - 1.0).abs() < 3e-5);
            let native = frame.inverse(&mapped.raw_coordinates, &[])?.coordinates;
            let tau = mapped.prepared_lu_hosts[0].solution.solution.0;
            let lmbs = TiVec::from(vec![parent.clone()]);
            let subspace = SubspaceData::new_from_parent_basis_edges(
                &[EdgeIndex(e5)],
                &term.graph.full_filter(),
                LmbIndex::from(0),
                &term.graph,
                &lmbs,
            )?;
            let masses = term.graph.get_real_mass_vector::<f64>(&model);
            let (geometry, _) = targets[0].sampling_joint_geometry_in_subspace(
                targets[1],
                &subspace,
                &lmbs,
                &term.graph,
                &masses,
                &externals,
                &[crate::momentum::sample::LoopIndex(0)],
            )?;
            let physical_prior = native[..3].iter().map(|v| tau * v).collect_vec();
            let beta = runtime.kinematics.e_cm * parameterization.b;
            let kernel = SharedEnergyJointMap::new(
                geometry,
                3,
                beta,
                1.0,
                beta,
                SharedEnergyJointMap::<f64>::compile_program()?,
            )?;
            let inner = kernel.forward(
                &cube[3..],
                &mut SamplingMapContext::detached(&physical_prior),
            )?;
            let active_det =
                crate::integrands::process::sampling::maps::SamplingMapAffine::new(active_j, vec![0.0; 3])?
                    .determinant();
            assert!((active_det / (inner.jacobian / tau.powi(3)) - 1.0).abs() < 3e-5);
            for i in 0..3 {
                assert!((native[3 + i] - (inner.point[i] + physical_prior[i]) / tau).abs() < 1e-10);
            }
            // The signed full-circle inverse includes both branches.
            for phi in [0.17, 0.67] {
                let mut branch = cube.clone();
                branch[5] = phi;
                let point = bridge.forward(SamplingChannelId(0), &branch)?;
                let back = bridge
                    .inverse(SamplingChannelId(0), &point.raw_coordinates)?
                    .unwrap();
                assert!((back.map.coordinates[5] - phi).abs() < 1e-8);
            }

            runtime.stability.rotation_axis.clear();
            runtime.stability.levels = vec![
                crate::settings::runtime::StabilityLevelSetting::default_double(),
                crate::settings::runtime::StabilityLevelSetting::default_quad(),
            ];
            *integrand.get_mut_settings() = runtime.clone();
            integrand.warm_up(&model)?;
            let ProcessIntegrand::CrossSection(inner) = &integrand else {
                unreachable!()
            };
            assert_eq!(
                inner.data.graph_terms[0].production_orientation_keys(),
                original_keys
            );
            assert_eq!(inner.data.graph_terms[0].cut_esurface.len(), original_cuts);
            assert_eq!(
                inner.data.graph_terms[0].cut_group_data.cut_groups.len(),
                original_groups
            );
            let reference = GaussianReferenceFunction::new(1.2, vec![0.4, -0.3, 0.2, -0.2, 0.1, 0.35])?;
            // This bounded probe measures cost and checks valid mapped moments;
            // it is not the subsequent 8192-point normalization acceptance gate.
            let probes = (0..8)
                .map(|i| {
                    let mut point = cube.clone();
                    point[3] = 0.13 + 0.08 * i as f64;
                    point
                })
                .collect_vec();
            let started = std::time::Instant::now();
            let report = integrand.evaluate_reference_coordinates(&probes, &reference)?;
            assert_eq!(report.sample_count, 8);
            assert_eq!(report.finite_sample_count, 8);
            assert!(report.normalization > 0.0 && report.second_moment > 0.0);
            eprintln!(
                "hosted joint production reference: 8 draws {:?}; {report:?}",
                started.elapsed()
            );

            use crate::settings::runtime::{DiscreteGraphSamplingSettings, DiscreteGraphSamplingType, SamplingSettings};
            let SamplingSettings::MultiChanneling(channels) = runtime.sampling.clone() else {
                unreachable!()
            };
            integrand.get_mut_settings().sampling =
                SamplingSettings::DiscreteGraphs(DiscreteGraphSamplingSettings {
                    sample_orientations: false,
                    sampling_type: DiscreteGraphSamplingType::SamplingMultiChanneling(channels),
                    ..Default::default()
                });
            integrand.warm_up(&model)?;
            let selected = Sample::Discrete(
                F(1.0),
                0,
                Some(Box::new(Sample::Discrete(
                    F(1.0),
                    0,
                    Some(Box::new(Sample::Continuous(
                        F(1.0),
                        cube.iter().copied().map(F).collect(),
                    ))),
                ))),
            );
            let ProcessIntegrand::CrossSection(inner) = &mut integrand else {
                unreachable!()
            };
            crate::integrands::process::tests::check_host_source_transport(
                inner,
                &model,
                &selected,
                0,
                SamplingChannelId(0),
            )?;
            let mut metadata = crate::integrands::evaluation::EvaluationMetaData::new_empty();
            metadata.sampling_proposal_policies.begin_collection();
            let anchor = crate::integrands::process::gammaloop_sample::parameterize::<SamplingFloat, _>(
                &selected,
                inner,
                &mut metadata,
            )?.into_canonical(
                &inner.get_settings().kinematics.externals,
                DependentMomentaConstructor::CrossSection,
            )?;
            metadata.sampling_proposal_policies.seal();
            let canonical_bridge = inner.data.graph_terms[0]
                .multi_channeling_setup
                .sampling_bridge::<ArbPrec>()?
                .clone();
            // The joint block is linear in its radial cube coordinate. Its
            // prefix is one three-dimensional complement, so index 3 controls
            // R=rho*u; the global parameterization power does not wrap it.
            for radial_coordinate in [1e-40, 1e-100] {
                let mut deep_cube = cube.clone();
                deep_cube[3] = radial_coordinate;
                let deep_sample = Sample::Discrete(
                    F(1.0), 0, Some(Box::new(Sample::Discrete(
                        F(1.0), 0, Some(Box::new(Sample::Continuous(
                            F(1.0), deep_cube.into_iter().map(F).collect(),
                        ))),
                    ))),
                );
                let mut deep_metadata = crate::integrands::evaluation::EvaluationMetaData::new_empty();
                deep_metadata.sampling_proposal_policies.begin_collection();
                let generated = crate::integrands::process::gammaloop_sample::parameterize::<SamplingFloat, _>(
                    &deep_sample, inner, &mut deep_metadata,
                );
                deep_metadata.sampling_proposal_policies.seal();
                if radial_coordinate == 1e-100 {
                    // Below fixed256 coordinate resolution, the density owner
                    // must reject this original draw, never redraw or return a
                    // weight for the rounded point under a different radial law.
                    assert!(generated.is_err(), "unresolved fixed256 joint tail silently accepted");
                    continue;
                }
                let deep = generated?.into_canonical(
                    &inner.get_settings().kinematics.externals,
                    DependentMomentaConstructor::CrossSection,
                )?;
                let row = &deep.groups[0].1[0];
                assert_eq!(row.prepared_lu_hosts.len(), 1);
                let term = &inner.data.graph_terms[0];
                let point = &row.sample;
                let masses = term.graph.get_real_mass_vector::<ArbPrec>(&model);
                let (_, independent_root) = original_host.solve_lu_cut(
                    point.loop_moms(), point.external_moms(), &masses,
                    &term.graph.loop_momentum_basis,
                    &F::<ArbPrec>::from_f64(runtime.kinematics.e_cm),
                    &mut RadialRootDiagnostics::default(),
                    &RadialRootIdentity::new("independent deep fixed256 host".into()),
                ).map_err(|error| eyre::eyre!("{error:?}"))?;
                let retained_loops = point.loop_moms().rescale(
                    &row.prepared_lu_hosts[0].solution.solution, Subspace::None,
                );
                let independent_loops = point.loop_moms().rescale(
                    &independent_root.solution, Subspace::None,
                );
                let original = |surface: &Esurface, loops: &LoopMomenta<F<ArbPrec>>| {
                    surface.evaluate_routed_enclosed(
                        &point.one(), loops, point.external_moms(), &masses,
                        &term.graph.loop_momentum_basis,
                    )
                };
                // This uses original graph equations at exactly the retained
                // source point, with a budget relative to the actual H/Z radius
                // rather than to the hard energy scale or root magnitude.
                EsurfaceRay::<ArbPrec>::verify_normal_alignment(
                    [original(&original_targets[0], &independent_loops)?,
                     original(&original_targets[1], &independent_loops)?],
                    [original(&original_targets[0], &retained_loops)?,
                     original(&original_targets[1], &retained_loops)?],
                    original(&original_host, &retained_loops)?,
                    1e-13,
                )?;
            }
            let native=anchor.materialize::<f64>(crate::integrands::process::gammaloop_sample::GammaLoopSample::<f64>::relative_accuracy_budget(&runtime))?;
            let row = &native.groups[0].1[0];
            let factor = row.sample.jacobian().0;
            let mut raw = crate::integrands::process::MomentumSpaceEvaluationInput {
                loop_momenta: row.sample.loop_moms().0.clone(),
                integrator_weight: F(1.0),
                graph_id: Some(0),
                group_id: None,
                orientation: None,
                channel_id: None,
            };
            let bare = integrand.evaluate_momentum_configuration(&model, &raw, false)?;
            let value = integrand
                .evaluate_samples_raw(
                    EvaluationTarget::Physical(&model),
                    std::slice::from_ref(&selected),
                    0,
                    false,
                    false,
                    Complex::new_zero(),
                )?
                .samples
                .remove(0);
            raw.graph_id = None;
            raw.group_id = Some(0.into());
            raw.channel_id = Some(SamplingChannelId(0));
            let partitioned = integrand.evaluate_momentum_configuration(&model, &raw, false)?;
            let raw_values = raw
                .loop_momenta
                .iter()
                .flat_map(|p| [p.px.0, p.py.0, p.pz.0])
                .collect_vec();
            let raw_canonical = raw_values
                .iter()
                .map(|value| ArbPrec::from_f64_exact_binary(*value))
                .collect_vec();
            let partition = canonical_bridge
                .inverse(SamplingChannelId(0), &raw_canonical)?
                .unwrap()
                .partition
                .weight(0)
                .unwrap();
            let partition = F::<f64>::from_arb(&partition)?.0;
            // These comparisons share the same represented Double point. A
            // higher lane of the X source would instead use its original Arb
            // anchor, while the raw API starts at the supplied binary64 point.
            for result in [&bare, &value, &partitioned] {
                assert_eq!(
                    result.evaluation_metadata.final_precision(),
                    Some(crate::settings::runtime::Precision::Double)
                );
            }
            for (result, expected_factor) in [(&value, factor), (&partitioned, partition)] {
                assert!(!result.evaluation_metadata.is_nan);
                assert!(!bare.evaluation_metadata.is_nan);
                assert!(bare.integrand_result.re.0.abs() + bare.integrand_result.im.0.abs() > 0.0);
                for (actual, expected) in [
                    (
                        result.integrand_result.re.0,
                        bare.integrand_result.re.0 * expected_factor,
                    ),
                    (
                        result.integrand_result.im.0,
                        bare.integrand_result.im.0 * expected_factor,
                    ),
                ] {
                    assert!(
                        (actual - expected).abs() <= 1e-8 * actual.abs().max(expected.abs()).max(1e-25),
                        "{actual} != {expected}"
                    );
                }
                let events = result
                    .event_groups
                    .iter()
                    .flat_map(|g| g.iter())
                    .collect_vec();
                let bare_events = bare
                    .event_groups
                    .iter()
                    .flat_map(|g| g.iter())
                    .collect_vec();
                assert!(!events.is_empty());
                assert_eq!(events.len(), bare_events.len());
                for (event, bare) in events.iter().zip(bare_events) {
                    assert_eq!(event.cut_info.cut_id, bare.cut_info.cut_id);
                    assert_eq!(event.cut_info.sampling_channel_id, Some(0));
                    for (actual, expected) in [
                        (event.weight.re.0, bare.weight.re.0 * expected_factor),
                        (event.weight.im.0, bare.weight.im.0 * expected_factor),
                    ] {
                        assert!(
                            (actual - expected).abs() <= 1e-8 * actual.abs().max(expected.abs()).max(1e-25)
                        );
                    }
                }
            }
            assert_eq!(value.parameterization_jacobian, Some(F(1.0)));
            assert_eq!(partitioned.parameterization_jacobian, None);

            // Near the joint normal origin, the completed Double point cannot
            // meet the normal/host budget. Physical retry keeps the canonical
            // point and proposal factor, materializing them directly in Quad.
            let mut sharp = cube;
            sharp[3] = 1e-12;
            let sharp = Sample::Discrete(
                F(1.0),
                0,
                Some(Box::new(Sample::Discrete(
                    F(1.0),
                    0,
                    Some(Box::new(Sample::Continuous(
                        F(1.0),
                        sharp.into_iter().map(F).collect(),
                    ))),
                ))),
            );
            let rescued =
                integrand.evaluate_sample_precise(&sharp, &model, F(1.0), false, Complex::new_zero())?;
            let crate::integrands::evaluation::PreciseEvaluationResult::Quad(rescued) = rescued else {
                panic!("hosted normal alignment must request Quad");
            };
            assert!(!rescued.evaluation_metadata.is_nan);
            assert_eq!(rescued.evaluation_metadata.stability_results.len(), 2);
            assert!(matches!(
                rescued.evaluation_metadata.stability_results[0].status,
                crate::integrands::evaluation::StabilityStatus::Unstable(0)
            ));
            integrand.get_mut_settings().stability.levels =
                vec![crate::settings::runtime::StabilityLevelSetting::default_quad()];
            integrand.warm_up(&model)?;
            let direct =
                integrand.evaluate_sample_precise(&sharp, &model, F(1.0), false, Complex::new_zero())?;
            let crate::integrands::evaluation::PreciseEvaluationResult::Quad(direct) = direct else {
                unreachable!()
            };
            assert!(!direct.evaluation_metadata.is_nan);
            assert_eq!(rescued.integrand_result, direct.integrand_result);

            // Restore the full summed-channel law after the bounded physical
            // checks. Each draw sums joint and ordinary J*w contributions before
            // accumulating moments; no discrete selection probability is needed.
            *integrand.get_mut_settings() = runtime;
            integrand.warm_up(&model)?;
            // Halton dispersion is diagnostic, not a randomized confidence
            // interval. Keep the normalization and raw-moment acceptance limits.
            let coordinates = (1..=8192)
                .map(|sample| {
                    [2, 3, 5, 7, 11, 13]
                        .map(|base| {
                            let (mut index, mut fraction, mut value) = (sample, 1.0, 0.0);
                            while index > 0 {
                                fraction /= base as f64;
                                value += (index % base) as f64 * fraction;
                                index /= base;
                            }
                            value
                        })
                        .to_vec()
                })
                .collect_vec();
            let started = std::time::Instant::now();
            let report = integrand.evaluate_reference_coordinates(&coordinates, &reference)?;
            eprintln!(
                "hosted joint production reference: 8192 summed draws {:?}; {report:?}",
                started.elapsed()
            );
            assert_eq!(report.sample_count, coordinates.len());
            assert_eq!(report.finite_sample_count, coordinates.len());
            assert!((report.normalization - 1.0).abs() < 0.06, "{report:?}");
            assert!(
                (report.second_moment / report.expected_second_moment - 1.0).abs() < 0.08,
                "{report:?}"
            );
            Ok(())
        })
        .unwrap()
        .join()
        .unwrap()
        .unwrap();
}

/// Solve one physical cut with the production root solver at an exact binary64 point.
fn solve_cut<T: FloatLike>(
    term: &CrossSectionGraphTerm,
    surface: &Esurface,
    model: &Model,
    settings: &RuntimeSettings,
    momenta: &[ThreeMomentum<F<f64>>],
) -> Result<NewtonIterationResult<T>, SafeguardedNewtonError<T>> {
    let loop_momenta = momenta
        .iter()
        .map(|p| p.map_ref(&|x| F(T::from_f64_exact_binary(x.0))))
        .collect::<LoopMomenta<_>>();
    let externals = settings
        .kinematics
        .externals
        .get_dependent_externals::<T>(DependentMomentaConstructor::CrossSection)
        .unwrap();
    surface
        .solve_lu_cut(
            &loop_momenta,
            &externals,
            &term.graph.get_real_mass_vector(model),
            &term.graph.loop_momentum_basis,
            &F::from_f64(settings.kinematics.e_cm),
            &mut RadialRootDiagnostics::default(),
            &RadialRootIdentity::new("five massless lines".into()),
        )
        .map(|(_, solution)| solution)
}

/// Four collinear loop momenta `(1, delta, -1, -delta)` route exactly zero through the fifth
/// massless line of a five-particle cut. At canonical precision its derivative is `0/0` at every
/// radius, so the cut has no acceptable root. At 256 bits `1 + delta` rounds to `1`, which leaves
/// a spurious magnitude `delta` on that line and a finite root.
#[test]
fn guarded_geometry_rejects_a_massless_cancellation_below_its_precision() {
    std::thread::Builder::new()
        .name("guarded-massless-cancellation".to_string())
        .stack_size(64 * 1024 * 1024)
        .spawn(|| {
            test_initialise().unwrap();
            let model = Model::from_json(SCALARS_2P_3P_MODEL).unwrap();
            let mut graphs = Graph::from_dot(FIVE_MASSLESS_LINES, &model).unwrap();
            assert_eq!(graphs.len(), 1);
            let mut generation = generation_settings();
            generation.evaluator.compile = false;
            let mut runtime = runtime_settings();
            runtime.kinematics.e_cm = 2.0;
            runtime.kinematics.externals =
                toml::from_str("type = \"constant\"\n[data]\nmomenta = [[2.0, 0.0, 0.0, 0.0]]\nhelicities = [\"summed_averaged\"]").unwrap();
            let mut cross_section =
                preprocess_graph(graphs.remove(0), &model, &generation, &runtime);
            let definition =
                ProcessDefinition::from_cross_section_graphs(&cross_section.supergraphs, &model)
                    .unwrap();
            cross_section
                .build_integrand(
                    &model,
                    &definition,
                    &GlobalSettings {
                        generation,
                        ..Default::default()
                    },
                    (&runtime).into(),
                    &generation_pool(),
                )
                .unwrap();
            let Some(ProcessIntegrand::CrossSection(integrand)) = cross_section.integrand.as_mut()
            else {
                unreachable!("the fixture is a cross section")
            };
            integrand.warm_up(&model).unwrap();
            let settings = integrand.settings.clone();
            let term = &mut integrand.data.graph_terms[0];
            assert_eq!(term.cut_esurface.len(), 1);
            let surface = term.cut_esurface[CutId(0)].clone();
            assert_eq!(surface.energies.len(), 5);
            let collinear = |momenta: [f64; 4]| {
                momenta.map(|px| ThreeMomentum::new(F(px), F(0.0), F(0.0)))
            };

            let delta = 2.0_f64.powi(-300);
            let cancelling = collinear([1.0, delta, -1.0, -delta]);
            // The root solver alone accepts the spurious 256-bit root and rejects the cut at
            // canonical precision.
            let spurious = solve_cut::<SamplingFloat>(term, &surface, &model, &settings, &cancelling)
                .expect("the folded velocity hides the vanishing energy");
            let one = spurious.solution.one();
            assert!((&spurious.solution - &one).abs() < one.from_i64(2).powi(-200));
            assert!(spurious.derivative_at_solution > one);
            assert!(matches!(
                solve_cut::<ArbPrec>(term, &surface, &model, &settings, &cancelling),
                Err(SafeguardedNewtonError::InvalidDerivative { .. })
            ));
            let is_uncertified_root = |error: &eyre::Report| {
                matches!(
                    error.downcast_ref::<SamplingEvaluationError>(),
                    Some(SamplingEvaluationError::UncertifiedRoot { .. })
                )
            };
            let shadow = term
                .shadow_canonical_geometry(&cancelling, &model, &settings)
                .unwrap();
            assert_eq!(shadow.guarded, None);
            assert!(is_uncertified_root(&shadow.full.unwrap_err()));
            // A guarded request therefore reports the canonical failure.
            assert!(is_uncertified_root(
                &term
                    .precision_of_guarded_request(&cancelling, &model, &settings)
                    .unwrap_err()
            ));

            // Both precisions resolve these cuts. A line below the certified softness still leaves
            // the decision to the full pass.
            for (softest, precision) in [
                (0.25, CanonicalPrecision::Guarded),
                (2.0_f64.powi(-40), CanonicalPrecision::Guarded),
                (2.0_f64.powi(-70), CanonicalPrecision::Full),
            ] {
                let momenta = collinear([1.0, softest, -1.0, 0.5]);
                let shadow = term
                    .shadow_canonical_geometry(&momenta, &model, &settings)
                    .unwrap();
                let full = shadow.full.unwrap();
                match precision {
                    CanonicalPrecision::Guarded => assert_eq!(shadow.guarded, Some(full)),
                    CanonicalPrecision::Full => assert_eq!(shadow.guarded, None),
                }
                assert_eq!(
                    term.precision_of_guarded_request(&momenta, &model, &settings)
                        .unwrap(),
                    precision
                );
            }
        })
        .unwrap()
        .join()
        .unwrap();
}

/// The triple dotted bubble, whose graph each stability rotation meets twice,
/// with leaf programs compiled to take four points per call where supported,
/// warmed up under `runtime`.
fn lane_batched_triple_dotted_bubble(
    runtime: &RuntimeSettings,
    directory: &TemporaryDirectory,
) -> (Model, CrossSection) {
    let model = Model::from_json(SCALARS_2P_3P_MODEL).unwrap();
    let graph = Graph::from_dot(TRIPLE_DOTTED_BUBBLE, &model)
        .unwrap()
        .remove(0);
    let mut generation = generation_settings();
    // As in production, the leaf programs sum the orientations explicitly,
    // which leaves them without branches and so with four-point entry points.
    generation.explicit_orientation_sum_only = true;
    generation.evaluator.summed = false;
    generation.evaluator.summed_function_map = false;
    generation.evaluator.iterative_orientation_optimization = false;
    generation.evaluator.compile = true;
    generation.compile.compilation_mode = CompilationMode::Assembly;
    let mut cross_section = preprocess_graph(graph, &model, &generation, runtime);
    assert!(
        cross_section.supergraphs[0]
            .derived_data
            .cut_group_data
            .cut_groups
            .iter()
            .all(|group| group.related_esurface_group.max_occurence == 2)
    );
    let definition =
        ProcessDefinition::from_cross_section_graphs(&cross_section.supergraphs, &model).unwrap();
    cross_section
        .build_integrand(
            &model,
            &definition,
            &GlobalSettings {
                generation,
                ..Default::default()
            },
            runtime.into(),
            &generation_pool(),
        )
        .unwrap();
    cross_section
        .compile(&directory.0, true, &generation_pool())
        .unwrap();
    let integrand = cross_section.integrand.as_mut().unwrap();
    integrand.warm_up(&model).unwrap();
    let ProcessIntegrand::CrossSection(payload) = &*integrand else {
        unreachable!("the synthetic topology is a cross section")
    };
    assert_eq!(payload.has_batch_kernel(), lane_batch::is_supported());
    (model, cross_section)
}

/// A copy of `integrand` which evaluates its leaf programs one point per call.
fn without_batch_kernels(integrand: &ProcessIntegrand) -> ProcessIntegrand {
    let mut unbatched = integrand.clone();
    let ProcessIntegrand::CrossSection(payload) = &mut unbatched else {
        unreachable!("the synthetic topology is a cross section")
    };
    payload.batch_kernels.set(false);
    assert!(!payload.has_batch_kernel());
    unbatched
}

/// `count` deterministic unit-hypercube samples of the triple dotted bubble.
fn triple_dotted_bubble_samples(cross_section: &CrossSection, count: usize) -> Vec<Sample<F<f64>>> {
    let n_dim = cross_section.supergraphs[0].graph.get_loop_number() * 3;
    (0..count)
        .map(|sample_index| {
            Sample::Continuous(
                F(1.0),
                (0..n_dim)
                    .map(|axis| F(0.12 + ((axis * 7 + sample_index * 5) % 17) as f64 * 0.043))
                    .collect(),
            )
        })
        .collect()
}

/// The two-stage rotation check of `stability.fast_accept_tolerance`, with
/// three rotations besides the unrotated point:
/// - a draw whose first rotation agrees with the unrotated point within the
///   tolerance keeps exactly their average from two evaluations;
/// - any other draw evaluates every rotation and keeps exactly the result and
///   stability of a single-stage check;
/// - draws of both kinds, in any order, evaluate the same with leaf programs
///   taking four points per call, which also continue the point caches of
///   either kind of draw;
/// - a level whose requirement the first stage cannot meet escalates as
///   without the first stage.
#[test]
fn two_stage_rotation_check_accepts_agreeing_pairs_and_falls_back_to_all_rotations() {
    std::thread::Builder::new()
        .name("two-stage-rotation-check".to_string())
        .stack_size(64 * 1024 * 1024)
        .spawn(|| {
            test_initialise().unwrap();
            let euler = |alpha, beta, gamma| RotationSetting::EulerAngles { alpha, beta, gamma };
            let mut runtime = runtime_settings();
            runtime.stability.rotation_axis = vec![
                euler(0.1, 0.2, 0.3),
                euler(1.1, 0.7, 2.3),
                euler(2.5, 1.9, 0.4),
            ];
            let directory = TemporaryDirectory::new("two-stage-rotations");
            let (model, mut cross_section) =
                lane_batched_triple_dotted_bubble(&runtime, &directory);
            let samples = triple_dotted_bubble_samples(&cross_section, 12);
            let batched = cross_section.integrand.take().unwrap();
            let configured =
                |batch: bool,
                 rotation_axis: usize,
                 fast_accept_tolerance: f64,
                 levels: Option<&Vec<StabilityLevelSetting>>| {
                    let mut integrand = if batch {
                        batched.clone()
                    } else {
                        without_batch_kernels(&batched)
                    };
                    let stability = &mut integrand.get_mut_settings().stability;
                    stability.rotation_axis.truncate(rotation_axis);
                    stability.fast_accept_tolerance = fast_accept_tolerance;
                    if let Some(levels) = levels {
                        stability.levels = levels.clone();
                        stability.loop_momenta_norm_escalation_factor = -1.0;
                    }
                    integrand.warm_up(&model).unwrap();
                    integrand
                };
            let evaluate = |integrand: &mut ProcessIntegrand| {
                let before = lane_batch::batches_in_tests();
                let results = integrand
                    .evaluate_samples_raw(
                        EvaluationTarget::Physical(&model),
                        &samples,
                        0,
                        false,
                        false,
                        Complex::new(F(0.0), F(0.0)),
                    )
                    .unwrap()
                    .samples;
                (results, lane_batch::batches_in_tests() - before)
            };
            let first_level =
                |result: &EvaluationResult| result.evaluation_metadata.stability_results[0].clone();

            let (all_rotations, _) = evaluate(&mut configured(false, 3, 0.0, None));
            let (first_pair, _) = evaluate(&mut configured(false, 1, 0.0, None));
            for result in &all_rotations {
                assert_eq!(first_level(result).status, StabilityStatus::Stable(4));
            }
            // Accept the pairs which agree better than the median one.
            let mut spreads = first_pair
                .iter()
                .map(|result| first_level(result).estimated_relative_accuracy.unwrap().0)
                .collect::<Vec<_>>();
            spreads.sort_by(f64::total_cmp);
            let (below, above) = (spreads[spreads.len() / 2 - 1], spreads[spreads.len() / 2]);
            assert!(
                0.0 < below && below < above && above < 1.0e-5,
                "{spreads:?}"
            );
            let tolerance = (below * above).sqrt();

            let (two_stage, alone) = evaluate(&mut configured(false, 3, tolerance, None));
            assert_eq!(alone, 0);
            for ((result, pair), all) in two_stage.iter().zip(&first_pair).zip(&all_rotations) {
                let spread = first_level(pair).estimated_relative_accuracy.unwrap().0;
                let expected = if spread <= tolerance { pair } else { all };
                assert_eq!(result.integrand_result, expected.integrand_result);
                assert_eq!(
                    result.absolute_integrand_result,
                    expected.absolute_integrand_result
                );
                let (level, expected_level) = (first_level(result), first_level(expected));
                assert_eq!(level.status, expected_level.status, "spread {spread:e}");
                assert_eq!(
                    level.estimated_relative_accuracy,
                    expected_level.estimated_relative_accuracy
                );
            }
            let accepted = two_stage
                .iter()
                .filter(|result| first_level(result).status == StabilityStatus::Stable(2))
                .count();
            assert_eq!(accepted, samples.len() / 2);

            // Twice, so that the second draws continue the caches of both kinds.
            let mut batched_two_stage = configured(true, 3, tolerance, None);
            for _ in 0..2 {
                let (actual, batches) = evaluate(&mut batched_two_stage);
                assert_eq!(batches > 0, lane_batch::is_supported());
                for (actual, expected) in actual.iter().zip(&two_stage) {
                    let (actual_value, expected_value) =
                        (actual.integrand_result, expected.integrand_result);
                    let scale = expected_value.re.0.hypot(expected_value.im.0);
                    assert!(scale > 0.0);
                    let difference = (actual_value.re.0 - expected_value.re.0)
                        .hypot(actual_value.im.0 - expected_value.im.0);
                    assert!(
                        difference <= 1e-12 * scale,
                        "{actual_value} != {expected_value}"
                    );
                    assert_eq!(first_level(actual).status, first_level(expected).status);
                }
            }

            // Few double results are this precise: most samples escalate after
            // the second stage of double precision, unless their first pair
            // already agrees this well.
            let escalating = vec![
                StabilityLevelSetting {
                    required_precision_for_re: 1.0e-15,
                    required_precision_for_im: 1.0e-15,
                    ..StabilityLevelSetting::default_double()
                },
                StabilityLevelSetting::default_quad(),
            ];
            let (single_stage, _) = evaluate(&mut configured(false, 3, 0.0, Some(&escalating)));
            let (two_stage, _) = evaluate(&mut configured(false, 3, 1.0e-10, Some(&escalating)));
            let precisions = |result: &EvaluationResult| {
                result
                    .evaluation_metadata
                    .stability_results
                    .iter()
                    .map(|level| level.precision)
                    .collect::<Vec<_>>()
            };
            assert!(
                single_stage
                    .iter()
                    .any(|result| precisions(result).len() == 2)
            );
            let mut escalated = 0;
            for (result, expected) in two_stage.iter().zip(&single_stage) {
                let level = first_level(result);
                if level.status == StabilityStatus::Stable(2) {
                    // A first pair which already meets the requirement of the
                    // level is kept without escalation.
                    assert_eq!(precisions(result), [Precision::Double]);
                    assert!(level.estimated_relative_accuracy.unwrap().0 <= 1.0e-15);
                } else {
                    assert_eq!(precisions(result), precisions(expected));
                    assert_eq!(level.status, first_level(expected).status);
                    // Draws without a certified threshold geometry retry at the
                    // next precision before any rotation, whatever the check.
                    if precisions(result).len() == 2 && level.status != StabilityStatus::Unstable(0)
                    {
                        assert_eq!(level.status, StabilityStatus::Unstable(4));
                        escalated += 1;
                    }
                }
                let (value, expected_value) = (result.integrand_result, expected.integrand_result);
                let scale = expected_value.re.0.hypot(expected_value.im.0);
                let difference =
                    (value.re.0 - expected_value.re.0).hypot(value.im.0 - expected_value.im.0);
                assert!(difference <= 1e-9 * scale, "{value} != {expected_value}");
            }
            assert!(escalated > 0);

            // Every rotation list below is configured on an integrand
            // evaluating one point per call.
            let staged = |rotation_axis: Vec<RotationSetting>,
                          fast_accept_tolerance: f64,
                          levels: Option<&Vec<StabilityLevelSetting>>,
                          selected: bool| {
                let mut integrand = without_batch_kernels(&batched);
                let settings = integrand.get_mut_settings();
                settings.stability.rotation_axis = rotation_axis;
                settings.stability.fast_accept_tolerance = fast_accept_tolerance;
                if let Some(levels) = levels {
                    settings.stability.levels = levels.clone();
                    settings.stability.loop_momenta_norm_escalation_factor = -1.0;
                }
                if selected {
                    settings.general.generate_events = true;
                    settings
                        .quantities
                        .insert("graph".into(), QuantitySettings::GraphId {});
                    let selector: SelectorSettings = serde_json::from_value(serde_json::json!({
                        "quantity": "graph", "active": true,
                        "selector": "discrete_range", "min": 0, "max": 0,
                    }))
                    .unwrap();
                    settings.selectors.insert("graph".into(), selector);
                }
                integrand.warm_up(&model).unwrap();
                integrand
            };
            let genuine = || vec![euler(1.1, 0.7, 2.3), euler(2.5, 1.9, 0.4)];

            // A first rotation which acts as the identity would compare each
            // point with itself. Every level checks all rotations instead,
            // exactly as a single stage does, however loose the tolerance.
            for identity in [
                RotationSetting::None {},
                RotationSetting::AxisAngle {
                    axis: [0.3, -0.4, 1.2],
                    cos_theta: 1.0,
                },
                euler(0.0, 0.0, 0.0),
            ] {
                let rotation_axis = [vec![identity], genuine()].concat();
                let (two_stage, _) = evaluate(&mut staged(rotation_axis.clone(), 1.0, None, false));
                let (single_stage, _) = evaluate(&mut staged(rotation_axis, 0.0, None, false));
                for (result, expected) in two_stage.iter().zip(&single_stage) {
                    let (level, expected_level) = (first_level(result), first_level(expected));
                    assert!(
                        matches!(
                            level.status,
                            StabilityStatus::Stable(4) | StabilityStatus::Unstable(4)
                        ),
                        "{:?}",
                        level.status
                    );
                    assert_eq!(level.status, expected_level.status);
                    assert_eq!(
                        level.estimated_relative_accuracy,
                        expected_level.estimated_relative_accuracy
                    );
                    assert_eq!(result.integrand_result, expected.integrand_result);
                }
            }

            // With an event selector and buffered events, which histograms
            // accumulate, and a quadruple-precision level which no draw meets,
            // draws escalate to arbitrary precision as in a single stage. The
            // first stage accepts them there and keeps the events of the
            // unrotated point.
            let to_arb = vec![
                StabilityLevelSetting {
                    required_precision_for_re: 1.0e-15,
                    required_precision_for_im: 1.0e-15,
                    ..StabilityLevelSetting::default_double()
                },
                StabilityLevelSetting {
                    required_precision_for_re: 1.0e-40,
                    required_precision_for_im: 1.0e-40,
                    ..StabilityLevelSetting::default_quad()
                },
                StabilityLevelSetting::default_arb(),
            ];
            let arb_samples = &samples[..4];
            let evaluate_arb = |integrand: &mut ProcessIntegrand| {
                integrand
                    .evaluate_samples_raw(
                        EvaluationTarget::Physical(&model),
                        arb_samples,
                        0,
                        false,
                        false,
                        Complex::new(F(0.0), F(0.0)),
                    )
                    .unwrap()
                    .samples
            };
            let rotation_axis = [vec![euler(0.1, 0.2, 0.3)], genuine()].concat();
            let two_stage = evaluate_arb(&mut staged(
                rotation_axis.clone(),
                1.0e-10,
                Some(&to_arb),
                true,
            ));
            let single_stage = evaluate_arb(&mut staged(rotation_axis, 0.0, Some(&to_arb), true));
            let events = |result: &EvaluationResult| {
                result
                    .event_groups
                    .iter()
                    .flat_map(|group| group.iter())
                    .map(|event| (event.cut_info.cut_id, event.weight))
                    .collect::<Vec<_>>()
            };
            let close = |left: Complex<F<f64>>, right: Complex<F<f64>>| {
                let scale = right.re.0.hypot(right.im.0);
                (left.re.0 - right.re.0).hypot(left.im.0 - right.im.0) <= 1.0e-12 * scale
            };
            let mut reached_arb = 0;
            for (result, expected) in two_stage.iter().zip(&single_stage) {
                if first_level(result).status == StabilityStatus::Stable(2) {
                    // A first pair already meeting the double-precision
                    // requirement stops there.
                    assert_eq!(precisions(result), [Precision::Double]);
                    continue;
                }
                assert_eq!(precisions(result), precisions(expected));
                let levels = &result.evaluation_metadata.stability_results;
                let expected_levels = &expected.evaluation_metadata.stability_results;
                let (last, expected_last) = (levels.len() - 1, expected_levels.len() - 1);
                for (level, expected_level) in levels[..last].iter().zip(expected_levels) {
                    assert_eq!(level.status, expected_level.status);
                }
                if levels[last].precision == Precision::Arb
                    && expected_levels[expected_last].status == StabilityStatus::Stable(4)
                {
                    assert_eq!(levels[last].status, StabilityStatus::Stable(2));
                    reached_arb += 1;
                } else {
                    assert_eq!(levels[last].status, expected_levels[expected_last].status);
                }
                assert!(
                    close(result.integrand_result, expected.integrand_result),
                    "{} != {}",
                    result.integrand_result,
                    expected.integrand_result
                );
                let (actual_events, expected_events) = (events(result), events(expected));
                assert!(!expected_events.is_empty());
                assert_eq!(actual_events.len(), expected_events.len());
                for ((cut, weight), (expected_cut, expected_weight)) in
                    actual_events.into_iter().zip(expected_events)
                {
                    assert_eq!(cut, expected_cut);
                    assert!(
                        close(weight, expected_weight),
                        "{weight} != {expected_weight}"
                    );
                }
            }
            assert!(reached_arb > 0);
        })
        .unwrap()
        .join()
        .unwrap();
}

/// Raised-order threshold counterterms of a cross section evaluate the same
/// when their leaf programs take four points per call. Stability rotations meet
/// every graph twice, so the recording pass runs; its helper programs, such as
/// the derivatives of threshold solutions, keep their values. Escalation to
/// quadruple precision and event selectors, which turn batching off, give the
/// same results as well.
#[test]
fn lane_batched_raised_cross_section_matches_one_point_per_call() {
    std::thread::Builder::new()
        .name("lane-batched-raised-cross-section".to_string())
        .stack_size(64 * 1024 * 1024)
        .spawn(|| {
            test_initialise().unwrap();
            let runtime = runtime_settings();
            assert_eq!(runtime.stability.rotation_axis.len(), 1);
            let directory = TemporaryDirectory::new("lane-batched-raised");
            let (model, mut cross_section) =
                lane_batched_triple_dotted_bubble(&runtime, &directory);
            let samples = triple_dotted_bubble_samples(&cross_section, 3);
            let mut unbatched = without_batch_kernels(cross_section.integrand.as_ref().unwrap());
            // Few double results are this precise, so samples escalate.
            let escalating = vec![
                StabilityLevelSetting {
                    required_precision_for_re: 1.0e-15,
                    required_precision_for_im: 1.0e-15,
                    ..StabilityLevelSetting::default_double()
                },
                StabilityLevelSetting::default_quad(),
            ];
            let selector: SelectorSettings = serde_json::from_value(serde_json::json!({
                "quantity": "graph", "active": true,
                "selector": "discrete_range", "min": 0, "max": 0,
            }))
            .unwrap();
            let batched = cross_section.integrand.as_mut().unwrap();
            for (label, levels, selected) in [
                ("double", None, false),
                ("escalated", Some(escalating), false),
                ("selected", None, true),
            ] {
                for integrand in [&mut *batched, &mut unbatched] {
                    let settings = integrand.get_mut_settings();
                    if let Some(levels) = &levels {
                        settings.stability.levels = levels.clone();
                        // Start every sample in double precision, whatever its loop momenta.
                        settings.stability.loop_momenta_norm_escalation_factor = -1.0;
                    }
                    if selected {
                        settings
                            .quantities
                            .insert("graph".into(), QuantitySettings::GraphId {});
                        settings.selectors.insert("graph".into(), selector.clone());
                    }
                    integrand.warm_up(&model).unwrap();
                }
                let evaluate = |integrand: &mut ProcessIntegrand| {
                    let before = lane_batch::batches_in_tests();
                    let results = integrand
                        .evaluate_samples_raw(
                            EvaluationTarget::Physical(&model),
                            &samples,
                            0,
                            false,
                            false,
                            Complex::new(F(0.0), F(0.0)),
                        )
                        .unwrap()
                        .samples;
                    (results, lane_batch::batches_in_tests() - before)
                };
                // Twice, so that the polarization cache of the second draws
                // continues the one which the recording pass left behind.
                for _ in 0..2 {
                    let (expected, alone) = evaluate(&mut unbatched);
                    let (actual, batches) = evaluate(&mut *batched);
                    assert_eq!(alone, 0, "{label}");
                    assert_eq!(
                        batches > 0,
                        lane_batch::is_supported() && !selected,
                        "{label}: {batches} four-point calls"
                    );
                    assert_eq!(actual.len(), expected.len(), "{label}");
                    for (actual, expected) in actual.iter().zip(&expected) {
                        let (actual, expected) =
                            (actual.integrand_result, expected.integrand_result);
                        let scale = expected.re.0.hypot(expected.im.0);
                        assert!(scale > 0.0, "{label}: the samples meet the integrand");
                        let difference =
                            (actual.re.0 - expected.re.0).hypot(actual.im.0 - expected.im.0);
                        assert!(
                            difference <= 1e-12 * scale,
                            "{label}: {actual} instead of {expected}"
                        );
                    }
                    let precisions = |results: &[EvaluationResult]| {
                        results
                            .iter()
                            .map(|result| {
                                result
                                    .evaluation_metadata
                                    .stability_results
                                    .iter()
                                    .map(|stability| stability.precision)
                                    .collect::<Vec<_>>()
                            })
                            .collect::<Vec<_>>()
                    };
                    assert_eq!(precisions(&actual), precisions(&expected), "{label}");
                    if label == "escalated" {
                        assert!(precisions(&actual).iter().any(|levels| levels.len() == 2));
                    }
                }
            }
        })
        .unwrap()
        .join()
        .unwrap();
}
