//! Save-time adapter from generated programs to data-only descriptions.

use super::{
    GenerationConstraint, GroupMetadata, IntegrandMetadata, ModelReference, ObservableMetadata,
    OriginalGroupIndex, OutputCapabilities, OutputComponent, ProcessKind, ProcessMetadata,
    StateMetadata, METADATA_SCHEMA_VERSION,
};
use crate::state::{IntegrandGenerationSummaryKey, State};
use eyre::{eyre, Result};
use gammalooprs::graph::FeynmanGraph;
use gammalooprs::integrands::process;
use gammalooprs::integrands::process::{GraphTerm, ProcessIntegrand, ProcessIntegrandImpl};
use gammalooprs::model::Model;
use gammalooprs::observables;
use gammalooprs::observables::{EventProcessingSettings, ObservableBundleDefinition};
use gammalooprs::processes::ProcessCollection;
use gammalooprs::utils::serde_utils::ShowDefaultsGuard;
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::env::consts::{ARCH, OS};

struct ProgramDescription {
    groups: Vec<GroupMetadata>,
    observables: ObservableMetadata,
    baseline_loop_momenta: usize,
    explicit_orientation_sum_only: bool,
}

impl StateMetadata {
    pub(crate) fn capture(state: &mut State, state_format_version: u32) -> Result<Self> {
        let _defaults = ShowDefaultsGuard::new(true);
        let mut external_artifacts = BTreeMap::new();
        for process in &mut state.process_list.processes {
            let names = process
                .get_integrand_names()
                .into_iter()
                .map(str::to_owned)
                .collect::<Vec<_>>();
            for name in names {
                if process
                    .get_integrand(&name)?
                    .integrand
                    .is_some_and(|integrand| {
                        integrand
                            .frozen_compilation()
                            .requires_external_compilation()
                    })
                {
                    let mut paths = process
                        .get_integrand_mut(&name)?
                        .external_artifact_paths()?;
                    paths.sort();
                    paths.dedup();
                    external_artifacts.insert((process.definition.process_id, name), paths);
                }
            }
        }
        let mut processes = Vec::new();
        for process in &state.process_list.processes {
            let (kind, directory, record) = match process.collection {
                ProcessCollection::Amplitudes(_) => {
                    (ProcessKind::Amplitude, "amplitudes", "amp.bin")
                }
                ProcessCollection::CrossSections(_) => {
                    (ProcessKind::CrossSection, "cross_sections", "cs.bin")
                }
            };
            let mut integrands = Vec::new();
            for name in process.get_integrand_names() {
                let resolved = process.get_integrand(name)?;
                let mut metadata = IntegrandMetadata {
                    name: name.into(),
                    integrand_id: String::new(),
                    physics_id: String::new(),
                    program_file: format!(
                        "processes/{directory}/{}/{name}/{record}",
                        process.definition.folder_name
                    ),
                    generated: resolved.integrand.is_some(),
                    baseline_loop_momenta: 0,
                    settings: Value::Null,
                    groups: Vec::new(),
                    observables: None,
                    output: OutputCapabilities {
                        components: vec![
                            OutputComponent::Real,
                            OutputComponent::Imag,
                            OutputComponent::AbsoluteReal,
                            OutputComponent::AbsoluteImag,
                        ],
                        supports_observable_accumulation: true,
                        has_observables_configured: false,
                        supports_details: true,
                        supports_diagnostics: true,
                        numeric_weighting: "map Jacobian included for x-space calls; outer sampling weight excluded".into(),
                        observable_weighting:
                            "complete outer sampling weight included; one count per draw".into(),
                    },
                    representations: Vec::new(),
                    compilation: Value::Null,
                    external_artifact_paths: Vec::new(),
                    external_compilation_required: false,
                    explicit_orientation_sum_only: false,
                    generation_constraint: None,
                    physical_context: Value::Null,
                    preparation_requirements: Vec::new(),
                };
                if let Some(integrand) = resolved.integrand {
                    if let Err(error) = state.ensure_generation_point_kept_for_integrand(
                        process.definition.process_id,
                        name,
                    ) {
                        metadata.preparation_requirements.push(format!(
                            "saved integrand violates a generation-point constraint: {error:#}"
                        ));
                    }
                    metadata.program_file = format!(
                        "processes/{directory}/{}/{name}/integrand/integrand.bin",
                        process.definition.folder_name
                    );
                    let model =
                        state.resolve_model_for_integrand(process.definition.process_id, name)?;
                    metadata.settings = serde_json::to_value(integrand.get_settings())?;
                    metadata.output.has_observables_configured =
                        !integrand.get_settings().observables.is_empty();
                    metadata.compilation = serde_json::to_value(integrand.frozen_compilation())?;
                    let paths = external_artifacts
                        .remove(&(process.definition.process_id, name.to_string()))
                        .unwrap_or_default();
                    metadata.external_compilation_required = integrand
                        .frozen_compilation()
                        .requires_external_compilation()
                        && paths
                            .iter()
                            .any(|path| path.as_ref().is_none_or(|path| !path.is_file()));
                    metadata.external_artifact_paths = paths
                        .into_iter()
                        .map(|path| path.map(|path| path.to_string_lossy().into_owned()))
                        .collect();
                    metadata.representations = integrand.generated_representations().to_vec();
                    let key = IntegrandGenerationSummaryKey {
                        process_id: process.definition.process_id,
                        integrand_name: name.into(),
                    };
                    if let Some(point) = state
                        .generation_summaries
                        .get(&key)
                        .and_then(|summary| summary.generation_point.as_ref())
                    {
                        metadata.generation_constraint = Some(GenerationConstraint {
                            depends_on_model_values: point.depends_on_model_values,
                            recorded_point: serde_json::to_value(point)?,
                        });
                    }
                    metadata.physical_context = json!({
                        "model_name": model.name(), "model_parameters_file": "model_parameters.json",
                        "model_overlay": metadata.settings.get("model"),
                        "kinematics": metadata.settings.get("kinematics"),
                        "general": metadata.settings.get("general"),
                        "subtraction": metadata.settings.get("subtraction"),
                    });
                    let description = match integrand {
                        ProcessIntegrand::Amplitude(integrand) => {
                            ProgramDescription::capture(integrand, &model)
                        }
                        ProcessIntegrand::CrossSection(integrand) => {
                            ProgramDescription::capture(integrand, &model)
                        }
                    };
                    match description {
                        Ok(description) => {
                            metadata.groups = description.groups;
                            metadata.observables = Some(description.observables);
                            metadata.baseline_loop_momenta = description.baseline_loop_momenta;
                            metadata.explicit_orientation_sum_only =
                                description.explicit_orientation_sum_only;
                        }
                        Err(error) => metadata.preparation_requirements.push(format!(
                            "saved configuration cannot be described: {error:#}"
                        )),
                    }
                } else {
                    metadata
                        .preparation_requirements
                        .push("integrand generation is required".into());
                }
                integrands.push(metadata);
            }
            processes.push(ProcessMetadata {
                id: process.definition.process_id,
                name: process.definition.folder_name.clone(),
                kind,
                integrands,
            });
        }
        Ok(Self {
            schema_version: METADATA_SCHEMA_VERSION,
            state_format_version,
            revision: String::new(),
            model: ModelReference {
                name: state.model.name().into(),
                definition: "model.json".into(),
                parameters: "model_parameters.json".into(),
                structure_id: state.model.structure_fingerprint().to_string(),
            },
            processes,
            artifacts: BTreeMap::new(),
            external_artifacts: BTreeMap::new(),
            producer_os: OS.into(),
            producer_arch: ARCH.into(),
        })
    }
}

impl ProgramDescription {
    fn capture<Integrand: ProcessIntegrandImpl>(
        integrand: &Integrand,
        model: &Model,
    ) -> Result<Self> {
        if integrand.graph_count() == 0 {
            return Err(eyre!("generated integrand contains no graphs"));
        }
        let context = process::histogram_process_info_for_integrand(integrand)?;
        let groups = integrand
            .get_group_structure()
            .iter_enumerated()
            .map(|(group_id, group)| {
                let master = integrand.get_master_graph(group_id);
                GroupMetadata {
                    original_id: OriginalGroupIndex(usize::from(group_id)),
                    master_name: master.name(),
                    graph_ids: group.into_iter().collect(),
                    graph_names: group
                        .into_iter()
                        .map(|index| integrand.get_graph(index).name())
                        .collect(),
                    loop_momenta: master.get_graph().get_loop_number(),
                    loop_edges: master.get_graph().iter_loop_edges().count(),
                    tropical_available: master.has_tropical_sampler(),
                    orientation_labels: context.orientation_labels_by_group[usize::from(group_id)]
                        .clone(),
                    orientation_sampling_supported: group.into_iter().all(|index| {
                        integrand
                            .get_graph(index)
                            .selected_production_orientation_keys()
                            == master.selected_production_orientation_keys()
                    }),
                    channels: master.sampling_setup().sampling_catalogue_inputs(),
                }
            })
            .collect();
        let runtime = integrand.get_settings();
        let settings = EventProcessingSettings {
            quantities: runtime.quantities.clone(),
            selectors: runtime.selectors.clone(),
            observables: runtime.observables.clone(),
        };
        let definition = ObservableBundleDefinition::with_context(
            &settings,
            Some(&observables::default_clustered_pdgs(model)?),
            Some(&context),
        )?;
        let observable_metadata = ObservableMetadata::from_definition(&definition);
        Ok(Self {
            groups,
            observables: observable_metadata,
            baseline_loop_momenta: integrand.get_graph(0).get_graph().get_loop_number(),
            explicit_orientation_sum_only: integrand.uses_explicit_orientation_sum_only(),
        })
    }
}
