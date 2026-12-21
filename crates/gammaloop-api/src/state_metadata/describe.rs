//! Pure selection, domain resolution, and compatibility identities.

use super::storage;
use super::{
    CoordinateSpace, DescribeRequest, DomainBranch, EvaluationGroupIndex, GroupMetadata,
    IntegrandDescription, IntegrandMetadata, LocalGroupIndex, MetadataError, ObservableMetadata,
    ProcessMetadata, SamplingAxis, SamplingDomain, StateMetadataReader,
};
use gammalooprs::graph::GroupId;
use gammalooprs::integrands::process::sampling;
use gammalooprs::integrands::process::sampling::{
    SamplingCatalogueEntry, SamplingChannelCatalogue,
};
use gammalooprs::observables::{
    EventProcessingSettings, HistogramProcessInfo, ObservableBundleDefinition, QuantitiesSettings,
};
use gammalooprs::processes::GraphGroupSelectionSpec;
use gammalooprs::settings::global::RepresentationMode;
use gammalooprs::settings::runtime::{
    DiscreteGraphSamplingType, IntegratorSettings, Precision, SamplingSettings,
    SamplingSettingsParser, StabilitySettings,
};
use gammalooprs::utils;
use gammalooprs::utils::serde_utils::ShowDefaultsGuard;
use serde::Deserialize;
use serde_json::{json, Value};
use std::collections::BTreeSet;
use std::path::Path;

impl StateMetadataReader {
    /// Describe one saved integrand using only metadata and data-only resolvers.
    /// Overrides recursively replace runtime fields; arrays replace rather than append.
    /// Model, kinematic, general physics, subtraction, and arbitrary command changes require
    /// full preparation. No symbolic state or shared library is loaded.
    ///
    /// ```no_run
    /// use gammaloop_api::state_metadata::{DescribeRequest, MetadataError, StateMetadataReader};
    /// let reader = StateMetadataReader::open("saved_state")?;
    /// let request = DescribeRequest { integrand_name: Some("default".into()), ..Default::default() };
    /// let description = reader.describe_integrand(&request)?;
    /// # Ok::<(), MetadataError>(())
    /// ```
    /// # Errors
    /// Rejects ambiguous selections, invalid overrides, and descriptions requiring preparation.
    pub fn describe_integrand(
        &self,
        request: &DescribeRequest,
    ) -> Result<IntegrandDescription, MetadataError> {
        self.ensure_current()?;
        if !request.preprocessing_commands.is_empty() {
            return Err(MetadataError::RequiresPreparation {
                reasons: vec![
                    "preprocessing commands can change generated state; run full preparation first"
                        .into(),
                ],
            });
        }
        let (process, integrand) = self.resolve_integrand(request)?;
        if !integrand.preparation_requirements.is_empty() {
            return Err(MetadataError::RequiresPreparation {
                reasons: integrand.preparation_requirements.clone(),
            });
        }
        let mut settings = integrand.settings.clone();
        if !settings.is_object() {
            return Err(MetadataError::Configuration(
                "saved runtime settings must be an object".into(),
            ));
        }
        request.apply_overrides(&mut settings)?;
        integrand.validate_effective_settings(&mut settings)?;
        let sampling = SamplingSettings::deserialize(&settings["sampling"])?;
        let _defaults = ShowDefaultsGuard::new(true);
        settings["sampling"] = serde_json::to_value(&sampling)?;
        let parser = sampling.as_parser();
        if matches!(&sampling, SamplingSettings::DiscreteGraphs(discrete) if discrete.sample_orientations)
            && settings["general"]["evaluator_method"] != "SingleParametric"
        {
            return Err(MetadataError::Configuration(
                "orientation sampling requires general.evaluator_method=SingleParametric".into(),
            ));
        }
        let named = integrand.selected_groups(&parser.graph_names)?;
        let evaluation_indices = match &request.graph_groups {
            Some(indices) => {
                if !matches!(sampling, SamplingSettings::DiscreteGraphs(_)) {
                    return Err(MetadataError::Selection(
                        "graph_groups requires discrete graph sampling".into(),
                    ));
                }
                let mut seen = BTreeSet::new();
                indices
                    .iter()
                    .map(|index| {
                        if !seen.insert(index) {
                            return Err(MetadataError::Selection(format!(
                                "duplicate graph-group index {index}"
                            )));
                        }
                        named.get(*index).map(|_| *index).ok_or_else(|| {
                            MetadataError::Selection(format!(
                                "graph-group index {index} is out of range after named selection"
                            ))
                        })
                    })
                    .collect::<Result<Vec<_>, _>>()?
            }
            None => (0..named.len()).collect(),
        };
        let groups = evaluation_indices
            .iter()
            .map(|index| named[*index])
            .collect::<Vec<_>>();
        if groups.is_empty() {
            return Err(MetadataError::Selection(
                "selection contains no graph groups".into(),
            ));
        }
        let parameterization = sampling.get_parameterization_settings().unwrap_or_default();
        let named_catalogues = named
            .iter()
            .map(|group| {
                let resolved = sampling::resolve_sampling_channel_selection(
                    &group.master_name,
                    &parameterization.sampling_channels,
                )?;
                Ok(group.channels.resolve(&resolved, &parameterization, &[])?)
            })
            .collect::<Result<Vec<_>, MetadataError>>()?;
        let catalogues = evaluation_indices
            .iter()
            .map(|index| &named_catalogues[*index])
            .collect::<Vec<_>>();
        let first_loops = if parser.graph_names.is_empty() {
            integrand.baseline_loop_momenta
        } else {
            named
                .iter()
                .min_by_key(|group| group.graph_ids.iter().min())
                .expect("validated nonempty named selection")
                .loop_momenta
        };
        let domain = integrand.domain(
            &sampling,
            request.coordinate_space,
            &groups,
            &catalogues,
            &evaluation_indices,
            first_loops,
        )?;
        let observables = integrand.observable_definition(&settings, &named, &named_catalogues)?;
        let mut output = integrand.output.clone();
        output.has_observables_configured = observables
            .as_ref()
            .is_some_and(|value| !value.histograms.is_empty());
        let mut selected_ids = groups
            .iter()
            .map(|group| group.original_id)
            .collect::<Vec<_>>();
        let configuration_id = storage::identity(&(
            &integrand.integrand_id,
            &settings,
            &selected_ids,
            request.coordinate_space,
        ))?;
        let sampling_channels = catalogues.iter().map(|catalogue| {
            let inspection = catalogue.inspection();
            json!({ "graph_name": inspection.graph_name, "selectors": inspection.selectors, "entries": inspection.entries, "labels": catalogue.entries.iter().map(SamplingCatalogueEntry::label).collect::<Vec<_>>() })
        }).collect::<Vec<_>>();
        let orientations = groups
            .iter()
            .map(|group| &group.orientation_labels)
            .collect::<Vec<_>>();
        let domain_id = storage::identity(&(
            &domain,
            &sampling,
            &selected_ids,
            &orientations,
            &sampling_channels,
        ))?;
        selected_ids.sort_unstable();
        let physics_id = storage::identity(&(
            &integrand.physics_id,
            &selected_ids,
            settings.get("selectors"),
            settings.get("quantities"),
        ))?;
        let parent = Path::new(&integrand.program_file)
            .ancestors()
            .nth(if integrand.generated { 2 } else { 1 })
            .ok_or_else(|| MetadataError::ArtifactPath(integrand.program_file.clone()))?;
        let process_definition = parent
            .parent()
            .ok_or_else(|| MetadataError::ArtifactPath(integrand.program_file.clone()))?
            .join("def.bin");
        let artifacts = self
            .metadata
            .artifacts
            .keys()
            .filter(|path| {
                Path::new(path).starts_with(parent) || Path::new(path) == process_definition
            })
            .collect::<Vec<_>>();
        let requirements = json!({
            "generated": integrand.generated,
            "representations": integrand.representations,
            "compilation": integrand.compilation,
            "requires_generation": !integrand.generated,
            "requires_external_compilation": integrand.external_compilation_required,
            "recorded_external_artifact_paths": integrand.external_artifact_paths,
            "external_artifact_fingerprints": self.metadata.external_artifacts,
            "external_paths_may_require_recompilation_after_relocation": integrand.external_artifact_paths.iter().any(Option::is_some),
            "relative_external_paths_are_relative_to": "evaluator process working directory",
            "artifact_availability_checked_at": "save",
            "precisions": [Precision::Double, Precision::Quad, Precision::Arb],
            "precision_ladder": settings.get("stability").and_then(|value| value.get("levels")),
            "artifacts": artifacts,
            "shared_artifacts": ["state_manifest.toml", "symbolica_state.bin", self.metadata.model.definition.as_str(), self.metadata.model.parameters.as_str()],
            "state_format_version": self.metadata.state_format_version,
            "external_abi_version": null,
            "external_abi_contract": "Symbolica compiled evaluator ABI is not independently versioned; actual loading must verify compatibility",
            "producer_os": self.metadata.producer_os,
            "producer_arch": self.metadata.producer_arch,
            "host_loading_verified": false,
            "runtime_preparation": ["activate selected backend", "validate effective model and frozen generation point", "warm evaluators and sampling maps"],
        });
        let mut physical_context = integrand.physical_context.clone();
        let context_fields = physical_context.as_object_mut().ok_or_else(|| {
            MetadataError::Configuration("saved physical context must be an object".into())
        })?;
        for key in ["kinematics", "general", "subtraction"] {
            if let Some(value) = settings.get(key) {
                context_fields.insert(key.into(), value.clone());
            }
        }
        Ok(IntegrandDescription {
            saved_revision: self.metadata.revision.clone(),
            process_id: process.id,
            process_name: process.name.clone(),
            integrand_name: integrand.name.clone(),
            kind: process.kind,
            integrand_id: integrand.integrand_id.clone(),
            physics_id,
            domain_id,
            configuration_id,
            domain,
            groups: groups.into_iter().cloned().collect(),
            sampling_channels,
            effective_settings: settings,
            observables,
            output,
            requirements,
            physical_context,
            generation_constraint: integrand.generation_constraint.clone(),
        })
    }

    fn resolve_integrand(
        &self,
        request: &DescribeRequest,
    ) -> Result<(&ProcessMetadata, &IntegrandMetadata), MetadataError> {
        let matches = self
            .metadata
            .processes
            .iter()
            .filter(|process| {
                request.process_id.is_none_or(|id| process.id == id)
                    && request
                        .process_name
                        .as_ref()
                        .is_none_or(|name| &process.name == name)
            })
            .flat_map(|process| {
                process
                    .integrands
                    .iter()
                    .filter(|integrand| {
                        request
                            .integrand_name
                            .as_ref()
                            .is_none_or(|name| &integrand.name == name)
                    })
                    .map(move |integrand| (process, integrand))
            })
            .collect::<Vec<_>>();
        match matches.as_slice() {
            [selected] => Ok(*selected),
            [] => Err(MetadataError::Selection(
                "no integrand matches the requested process and name".into(),
            )),
            _ => Err(MetadataError::Selection(
                "ambiguous selection; specify a process and integrand".into(),
            )),
        }
    }
}

impl DescribeRequest {
    fn apply_overrides(&self, settings: &mut Value) -> Result<(), MetadataError> {
        if self.overrides.is_null() {
            return Ok(());
        }
        let mut normalized = self.overrides.clone();
        if let Some(sampling) = normalized
            .get_mut("sampling")
            .and_then(Value::as_object_mut)
        {
            for (alias, canonical) in SamplingSettingsParser::FIELD_ALIASES {
                if let Some(value) = sampling.remove(alias) {
                    if sampling.insert(canonical.into(), value).is_some() {
                        return Err(MetadataError::Configuration(format!(
                            "both sampling.{alias} and sampling.{canonical} were supplied"
                        )));
                    }
                }
            }
        }
        let overrides = normalized
            .as_object()
            .ok_or_else(|| MetadataError::Configuration("overrides must be an object".into()))?;
        for (key, value) in overrides {
            if !matches!(
                key.as_str(),
                "sampling"
                    | "quantities"
                    | "observables"
                    | "selectors"
                    | "stability"
                    | "integrator"
                    | "general"
            ) && settings.get(key) != Some(value)
            {
                return Err(MetadataError::RequiresPreparation { reasons: vec![format!("override '{key}' requires full preparation, including generation-point validation")] });
            }
            if key == "general" {
                let fields = value.as_object().ok_or_else(|| {
                    MetadataError::Configuration("general must be an object".into())
                })?;
                for (field, value) in fields {
                    if settings[key].get(field) != Some(value)
                        && !matches!(field.as_str(), "enable_cache" | "generate_events")
                        && !(field == "evaluator_method" && value == "SingleParametric")
                    {
                        return Err(MetadataError::RequiresPreparation {
                            reasons: vec![format!("general.{field} requires full preparation")],
                        });
                    }
                    if matches!(field.as_str(), "enable_cache" | "generate_events")
                        && !value.is_boolean()
                    {
                        return Err(MetadataError::Configuration(format!(
                            "general.{field} requires a boolean"
                        )));
                    }
                }
            }
            if key == "stability" {
                if let Some(rotations) = value.get("rotation_axis") {
                    if settings[key].get("rotation_axis") != Some(rotations) {
                        return Err(MetadataError::RequiresPreparation { reasons: vec!["rotation changes require validation against generated fixed on-shell velocities".into()] });
                    }
                }
            }
        }
        Self::merge(settings, normalized);
        Ok(())
    }

    fn merge(target: &mut Value, patch: Value) {
        match (target, patch) {
            (Value::Object(target), Value::Object(patch)) => {
                for (key, value) in patch {
                    Self::merge(target.entry(key).or_insert(Value::Null), value);
                }
            }
            (target, patch) => *target = patch,
        }
    }
}

impl IntegrandMetadata {
    fn validate_effective_settings(&self, settings: &mut Value) -> Result<(), MetadataError> {
        let _defaults = ShowDefaultsGuard::new(true);
        let stability: StabilitySettings = serde_json::from_value(
            settings
                .get("stability")
                .cloned()
                .unwrap_or_else(|| json!({})),
        )?;
        if stability.levels.is_empty() {
            return Err(MetadataError::Configuration(
                "stability.levels cannot be empty".into(),
            ));
        }
        for level in &stability.levels {
            level
                .resolved_representation(&self.representations)
                .map_err(|error| MetadataError::ConfigurationResolution(error.into()))?;
            if (level.ecm_relative_tolerance_for_re > 0.0
                || level.ecm_relative_tolerance_for_im > 0.0)
                && settings["kinematics"]["e_cm"]
                    .as_f64()
                    .is_none_or(|energy| !energy.is_finite() || energy <= 0.0)
            {
                return Err(MetadataError::Configuration(
                    "E_cm-relative stability requires finite positive kinematics.e_cm".into(),
                ));
            }
        }
        settings["stability"] = serde_json::to_value(stability)?;
        let integrator: IntegratorSettings = serde_json::from_value(
            settings
                .get("integrator")
                .cloned()
                .unwrap_or_else(|| json!({})),
        )?;
        settings["integrator"] = serde_json::to_value(integrator)?;
        let quantities = QuantitiesSettings::deserialize(&settings["quantities"])?;
        let quantities = quantities
            .into_iter()
            .map(|(name, quantity)| quantity.try_normalized().map(|quantity| (name, quantity)))
            .collect::<Result<QuantitiesSettings, _>>()
            .map_err(|error| MetadataError::ConfigurationResolution(Box::new(error)))?;
        settings["quantities"] = serde_json::to_value(quantities)?;
        Ok(())
    }

    fn selected_groups(&self, names: &[String]) -> Result<Vec<&GroupMetadata>, MetadataError> {
        if names.is_empty() {
            return Ok(self.groups.iter().collect());
        }
        let selected = names
            .iter()
            .map(|name| {
                GraphGroupSelectionSpec::resolve_master_name(
                    name,
                    self.groups.iter().map(|group| {
                        (
                            GroupId(group.original_id.0),
                            group.master_name.as_str(),
                            group.graph_names.as_slice(),
                        )
                    }),
                )
                .map(usize::from)
                .map_err(|error| MetadataError::SelectionResolution(error.into()))
            })
            .collect::<Result<BTreeSet<_>, _>>()?;
        Ok(self
            .groups
            .iter()
            .filter(|group| selected.contains(&group.original_id.0))
            .collect())
    }

    fn domain(
        &self,
        sampling: &SamplingSettings,
        space: CoordinateSpace,
        groups: &[&GroupMetadata],
        catalogues: &[&SamplingChannelCatalogue],
        evaluation_indices: &[usize],
        first_loops: usize,
    ) -> Result<SamplingDomain, MetadataError> {
        let mut axes = Vec::new();
        let (discrete, orientations, channels, tropical) = match sampling {
            SamplingSettings::DiscreteGraphs(settings) => (
                true,
                settings.sample_orientations,
                matches!(
                    settings.sampling_type,
                    DiscreteGraphSamplingType::SamplingMultiChanneling(_)
                ),
                matches!(
                    settings.sampling_type,
                    DiscreteGraphSamplingType::TropicalSampling(_)
                ),
            ),
            _ => (false, false, false, false),
        };
        if discrete {
            axes.push(SamplingAxis::GraphGroup);
        }
        if orientations {
            axes.push(SamplingAxis::Orientation);
        }
        if channels {
            axes.push(SamplingAxis::Channel);
        }
        if orientations
            && (self.explicit_orientation_sum_only
                || self.representations.contains(&RepresentationMode::Ltd)
                || groups
                    .iter()
                    .any(|group| !group.orientation_sampling_supported))
        {
            return Err(MetadataError::Configuration(
                "selected integrand/groups require complete orientation sums".into(),
            ));
        }
        if tropical
            && space == CoordinateSpace::XSpace
            && groups.iter().any(|group| !group.tropical_available)
        {
            return Err(MetadataError::RequiresPreparation {
                reasons: vec![
                    "tropical sampling tables are not available for every selected group".into(),
                ],
            });
        }
        let branches = groups
            .iter()
            .zip(catalogues)
            .enumerate()
            .take(if discrete { groups.len() } else { 1 })
            .map(|(index, (group, catalogue))| {
                if orientations && group.orientation_labels.is_empty()
                    || channels && catalogue.entries.is_empty()
                {
                    return Err(MetadataError::Configuration(format!(
                        "empty discrete axis for group '{}'",
                        group.master_name
                    )));
                }
                let dimensions = match space {
                    CoordinateSpace::MomentumSpace => 3 * group.loop_momenta,
                    CoordinateSpace::XSpace => utils::get_n_dim_for_n_loop_momenta(
                        sampling,
                        if tropical {
                            group.loop_momenta
                        } else {
                            first_loops
                        },
                        tropical.then_some(group.loop_edges),
                    ),
                };
                Ok(DomainBranch {
                    local_group: discrete.then_some(LocalGroupIndex(index)),
                    evaluation_group: discrete
                        .then_some(EvaluationGroupIndex(evaluation_indices[index])),
                    original_group: discrete.then_some(group.original_id),
                    continuous_dimensions: dimensions,
                    orientation_count: orientations.then_some(group.orientation_labels.len()),
                    channel_count: channels.then_some(catalogue.entries.len()),
                })
            })
            .collect::<Result<Vec<_>, MetadataError>>()?;
        SamplingDomain::new(
            space,
            axes,
            branches,
            match space {
                CoordinateSpace::XSpace => {
                    "(0,1); finite exterior points return zero; nonfinite inputs error"
                }
                CoordinateSpace::MomentumSpace => "finite real numbers",
            }
            .into(),
            match space {
                CoordinateSpace::XSpace => "coordinates of the effective sampling parameterization",
                CoordinateSpace::MomentumSpace => {
                    "loop-major [px, py, pz] in the parent loop-momentum basis"
                }
            }
            .into(),
        )
    }

    fn observable_definition(
        &self,
        settings: &Value,
        groups: &[&GroupMetadata],
        catalogues: &[SamplingChannelCatalogue],
    ) -> Result<Option<ObservableMetadata>, MetadataError> {
        let Some(saved) = &self.observables else {
            return Ok(None);
        };
        let settings = EventProcessingSettings {
            quantities: Deserialize::deserialize(&settings["quantities"])?,
            selectors: Deserialize::deserialize(&settings["selectors"])?,
            observables: Deserialize::deserialize(&settings["observables"])?,
        };
        let mut context = HistogramProcessInfo::default();
        let mut graphs = Vec::new();
        for (local, (group, catalogue)) in groups.iter().zip(catalogues).enumerate() {
            context
                .graph_group_master_names
                .push(group.master_name.clone());
            context
                .orientation_labels_by_group
                .push(group.orientation_labels.clone());
            context.sampling_channel_labels_by_group.push(
                catalogue
                    .entries
                    .iter()
                    .map(SamplingCatalogueEntry::label)
                    .collect(),
            );
            graphs.extend(
                group
                    .graph_ids
                    .iter()
                    .zip(&group.graph_names)
                    .map(|(id, name)| (*id, local, name)),
            );
        }
        graphs.sort_by_key(|(id, _, _)| *id);
        for (_, local, name) in graphs {
            context.graph_names.push(name.clone());
            context.graph_to_group_id.push(local);
        }
        let definition = saved
            .definition
            .rebuild(&settings, Some(&context))
            .map_err(|error| MetadataError::ConfigurationResolution(Box::new(error)))?;
        Ok(Some(ObservableMetadata::from_definition(&definition)))
    }
}

impl ObservableMetadata {
    pub(super) fn from_definition(definition: &ObservableBundleDefinition) -> Self {
        Self {
            definition: definition.clone(),
            definition_id: definition.id(),
            histograms: definition
                .histograms()
                .map(|(name, histogram)| (name.to_string(), histogram.clone()))
                .collect(),
        }
    }
}

impl SamplingDomain {
    /// Return the continuous dimension for a complete discrete selection.
    /// For a summed domain pass `&[]`; otherwise follow [`Self::axes`] exactly.
    /// # Errors
    /// Rejects wrong depth or out-of-range graph, orientation, and channel indices.
    pub fn dimension(&self, discrete: &[usize]) -> Result<usize, MetadataError> {
        if discrete.len() != self.axes().len() {
            return Err(MetadataError::Selection(format!(
                "expected {} discrete indices, got {}",
                self.axes().len(),
                discrete.len()
            )));
        }
        let branch = self
            .branches()
            .get(discrete.first().copied().unwrap_or(0))
            .ok_or_else(|| MetadataError::Selection("graph-group index out of range".into()))?;
        for (axis, index) in self.axes().iter().zip(discrete).skip(1) {
            let count = match axis {
                SamplingAxis::Orientation => branch.orientation_count,
                SamplingAxis::Channel => branch.channel_count,
                SamplingAxis::GraphGroup => None,
            };
            if count.is_none_or(|count| *index >= count) {
                return Err(MetadataError::Selection(format!(
                    "{axis:?} index {index} out of range"
                )));
            }
        }
        Ok(branch.continuous_dimensions)
    }
}
