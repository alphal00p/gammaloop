use super::*;
use gammalooprs::integrands::process;
use gammalooprs::integrands::process::sampling::SamplingCatalogueInputs;
use gammalooprs::observables::{
    CovarianceMode, EventProcessingSettings, HistogramEstimator, ObservableBundleDefinition,
};
use gammalooprs::settings::global::RepresentationMode;
use gammalooprs::settings::runtime::SamplingSettings;
use gammalooprs::utils;
use gammalooprs::utils::serde_utils::ShowDefaultsGuard;
use serde_json::json;
use std::collections::BTreeMap;
use std::fs;
#[cfg(unix)]
use std::fs::Permissions;
use std::fs::{File, OpenOptions};
#[cfg(unix)]
use std::os::unix::fs as unix_fs;
#[cfg(unix)]
use std::os::unix::fs::PermissionsExt;
use std::path::Path;
use std::thread;
use tempfile::{self, TempDir};

fn fixture_metadata() -> StateMetadata {
    let groups = (0..2)
        .map(|index| GroupMetadata {
            original_id: OriginalGroupIndex(index),
            master_name: format!("graph_{index}"),
            graph_ids: vec![index],
            graph_names: vec![format!("graph_{index}")],
            loop_momenta: index + 1,
            loop_edges: index + 2,
            tropical_available: true,
            orientation_sampling_supported: true,
            orientation_labels: (0..index + 2)
                .map(|orientation| format!("orientation_{orientation}"))
                .collect(),
            channels: SamplingCatalogueInputs {
                graph_name: format!("graph_{index}"),
                all_lmbs: vec![(0, vec![0]), (1, vec![1])],
                optimized_lmbs: vec![0, 1],
                parent_lmb: vec![0],
                massless_edges: Vec::new(),
            },
        })
        .collect();
    let definition = ObservableBundleDefinition::default();
    StateMetadata {
        schema_version: METADATA_SCHEMA_VERSION,
        state_format_version: 25,
        revision: String::new(),
        producer_os: "fixture".into(),
        producer_arch: "fixture".into(),
        model: ModelReference {
            name: "fixture".into(),
            definition: "model.json".into(),
            parameters: "model_parameters.json".into(),
            structure_id: "model-v1".into(),
        },
        processes: vec![ProcessMetadata {
            id: 7,
            name: "fixture".into(),
            kind: ProcessKind::Amplitude,
            integrands: vec![IntegrandMetadata {
                name: "default".into(),
                integrand_id: String::new(),
                physics_id: String::new(),
                program_file: "processes/amplitudes/fixture/default/integrand/integrand.bin".into(),
                generated: true,
                baseline_loop_momenta: 1,
                settings: json!({ "sampling": { "graphs": "monte_carlo", "orientations": "monte_carlo", "sampling_multichanneling": true, "sampling_channels": "monte_carlo" }, "general": { "evaluator_method": "SingleParametric" }, "quantities": {}, "observables": {}, "selectors": {} }),
                groups,
                observables: Some(ObservableMetadata::from_definition(&definition)),
                output: OutputCapabilities {
                    components: vec![OutputComponent::Real, OutputComponent::Imag],
                    supports_observable_accumulation: true,
                    has_observables_configured: false,
                    supports_details: true,
                    supports_diagnostics: true,
                    numeric_weighting: "unweighted".into(),
                    observable_weighting: "weighted".into(),
                },
                representations: vec![RepresentationMode::Cff],
                compilation: json!("Eager"),
                external_artifact_paths: Vec::new(),
                external_compilation_required: false,
                explicit_orientation_sum_only: false,
                generation_constraint: Some(GenerationConstraint {
                    depends_on_model_values: true,
                    recorded_point: json!({ "frozen": true }),
                }),
                physical_context: json!({"parameters": {"mass": 1.0}}),
                preparation_requirements: Vec::new(),
            }],
        }],
        artifacts: BTreeMap::new(),
        external_artifacts: BTreeMap::new(),
    }
}

fn save_fixture(root: &Path, metadata: StateMetadata) {
    let mut publication = StateWriteGuard::acquire(root).unwrap();
    publication.start_mutation().unwrap();
    write_fixture_artifacts(root, &metadata);
    publication.publish(metadata).unwrap();
}

fn write_fixture_artifacts(root: &Path, metadata: &StateMetadata) {
    let program = root.join(&metadata.processes[0].integrands[0].program_file);
    fs::create_dir_all(program.parent().unwrap()).unwrap();
    fs::write(program, b"not a decodable evaluator").unwrap();
    fs::write(root.join("state_manifest.toml"), "version = 25").unwrap();
    fs::write(root.join("symbolica_state.bin"), b"not a symbolic archive").unwrap();
    fs::write(root.join("model.json"), r#"{"name":"fixture"}"#).unwrap();
    fs::write(root.join("model_parameters.json"), "{}").unwrap();
}

fn reader() -> (TempDir, StateMetadataReader) {
    let folder = tempfile::tempdir().unwrap();
    save_fixture(folder.path(), fixture_metadata());
    let reader = StateMetadataReader::open(folder.path()).unwrap();
    (folder, reader)
}

#[test]
fn metadata_does_not_decode_programs_archives_or_models() {
    let (folder, reader) = reader();
    let before = fs::read_dir(folder.path()).unwrap().count();
    let description = reader
        .describe_integrand(&DescribeRequest::default())
        .unwrap();
    assert_eq!(description.process_id, 7);
    assert_eq!(
        description.domain.axes(),
        [
            SamplingAxis::GraphGroup,
            SamplingAxis::Orientation,
            SamplingAxis::Channel
        ]
    );
    assert_eq!(
        reader.read_json_artifact("model.json").unwrap()["name"],
        "fixture"
    );
    assert_eq!(fs::read_dir(folder.path()).unwrap().count(), before);
    reader.verify_integrity().unwrap();
    fs::remove_file(folder.path().join("symbolica_state.bin")).unwrap();
    assert!(reader
        .describe_integrand(&DescribeRequest::default())
        .is_ok());
    assert!(reader.verify_integrity().is_err());
}

#[test]
fn domain_matches_shared_discrete_validation_and_dimension_rules() {
    let (_folder, reader) = reader();
    for overrides in [
        json!({}),
        json!({"sampling":{"coordinate_system":"hyperspherical_flat"}}),
        json!({"sampling":{"coordinate_system":"tropical", "sampling_multichanneling":false, "sampling_channels":"summed", "default_channel_selection":[]}}),
        json!({"sampling":{"graphs":"summed", "orientations":"summed", "sampling_channels":"summed"}}),
    ] {
        let description = reader
            .describe_integrand(&DescribeRequest {
                overrides,
                ..Default::default()
            })
            .unwrap();
        let sampling: SamplingSettings =
            serde_json::from_value(description.effective_settings["sampling"].clone()).unwrap();
        for (index, branch) in description.domain.branches().iter().enumerate() {
            let group = &description.groups[index];
            let mut discrete = Vec::new();
            if branch.local_group.is_some() {
                discrete.push(index);
            }
            if branch.orientation_count.is_some() {
                discrete.push(0);
            }
            if branch.channel_count.is_some() {
                discrete.push(0);
            }
            process::resolve_discrete_selection_for_sampling(
                &sampling,
                &discrete,
                description.groups.len(),
                |group_id| {
                    Some(
                        description.groups[usize::from(group_id)]
                            .orientation_labels
                            .len(),
                    )
                },
                |_| Ok(Some(2)),
            )
            .unwrap();
            let tropical = sampling.get_parameterization_settings().is_none();
            let expected = utils::get_n_dim_for_n_loop_momenta(
                &sampling,
                if tropical { group.loop_momenta } else { 1 },
                tropical.then_some(group.loop_edges),
            );
            assert_eq!(description.domain.dimension(&discrete).unwrap(), expected);
            discrete.push(0);
            assert!(description.domain.dimension(&discrete).is_err());
        }
    }
    let domain = reader
        .describe_integrand(&DescribeRequest::default())
        .unwrap()
        .domain;
    for invalid in [vec![2, 0, 0], vec![0, 2, 0], vec![0, 0, 2], vec![]] {
        assert!(domain.dimension(&invalid).is_err());
    }
}

#[test]
fn selections_preserve_saved_ids_and_reject_ambiguity() {
    let (_folder, reader) = reader();
    let selected = reader
        .describe_integrand(&DescribeRequest {
            graph_groups: Some(vec![1, 0]),
            coordinate_space: CoordinateSpace::MomentumSpace,
            ..Default::default()
        })
        .unwrap();
    assert_eq!(
        selected.domain.branches()[0].original_group,
        Some(OriginalGroupIndex(1))
    );
    assert_eq!(selected.domain.dimension(&[0, 0, 0]).unwrap(), 6);
    assert_eq!(selected.domain.dimension(&[1, 0, 0]).unwrap(), 3);
    let named = reader
        .describe_integrand(&DescribeRequest {
            overrides: json!({"sampling":{"graph_names":["graph_1"]}}),
            ..Default::default()
        })
        .unwrap();
    assert_eq!(named.groups.len(), 1);
    assert_eq!(named.groups[0].original_id, OriginalGroupIndex(1));
    for request in [
        DescribeRequest {
            process_id: Some(0),
            ..Default::default()
        },
        DescribeRequest {
            graph_groups: Some(vec![0, 0]),
            ..Default::default()
        },
        DescribeRequest {
            graph_groups: Some(vec![]),
            ..Default::default()
        },
        DescribeRequest {
            overrides: json!({"sampling":{"graph_names":["missing"]}}),
            ..Default::default()
        },
    ] {
        assert!(matches!(
            reader.describe_integrand(&request),
            Err(MetadataError::Selection(_) | MetadataError::SelectionResolution(_))
        ));
    }
    let folder = tempfile::tempdir().unwrap();
    let mut metadata = fixture_metadata();
    let mut second = metadata.processes[0].clone();
    second.id = 9;
    metadata.processes.push(second);
    save_fixture(folder.path(), metadata);
    let reader = StateMetadataReader::open(folder.path()).unwrap();
    assert!(reader
        .describe_integrand(&DescribeRequest::default())
        .is_err());
    assert!(reader
        .describe_integrand(&DescribeRequest {
            process_id: Some(9),
            ..Default::default()
        })
        .is_ok());
}

#[test]
fn overrides_require_preparation_for_commands_and_frozen_physics() {
    let (_folder, reader) = reader();
    for request in [
        DescribeRequest {
            preprocessing_commands: vec!["set model mass 2".into()],
            ..Default::default()
        },
        DescribeRequest {
            overrides: json!({"model":{"mass":2.0}}),
            ..Default::default()
        },
        DescribeRequest {
            overrides: json!({"kinematics":{"e_cm":100.0}}),
            ..Default::default()
        },
    ] {
        assert!(matches!(
            reader.describe_integrand(&request),
            Err(MetadataError::RequiresPreparation { .. })
        ));
    }
    let changed = reader.describe_integrand(&DescribeRequest {
        overrides: json!({"sampling":{"lmb_basis_ids":{"graph_0":[25]}}}),
        ..Default::default()
    });
    assert!(matches!(changed, Err(MetadataError::Sampling(_))));
}

#[test]
fn observable_definitions_preserve_keys_titles_and_user_covariance() {
    let (_folder, reader) = reader();
    let description = reader.describe_integrand(&DescribeRequest {
        overrides: json!({
            "quantities":{"total":{"type":"integral"}},
            "observables": {
                "first":{"quantity":"total", "title":"same", "domain":{"type":"single_bin"}, "covariance":{"type":"full"}},
                "second":{"quantity":"total", "title":"same", "domain":{"type":"single_bin"}}
            }
        }), ..Default::default()
    }).unwrap();
    assert!(description.output.supports_observable_accumulation);
    assert!(description.output.has_observables_configured);
    let observables = description.observables.unwrap();
    assert_eq!(observables.histograms.len(), 2);
    assert_eq!(observables.histograms["first"].title, "same");
    assert_eq!(observables.histograms["second"].title, "same");
    assert_eq!(
        observables.histograms["first"].covariance,
        CovarianceMode::Full
    );
    assert_eq!(
        observables.histograms["second"].covariance,
        CovarianceMode::None
    );
    let compiled = observables.definition;
    assert_eq!(compiled.id(), observables.definition_id);
    assert!(!serde_json::to_string(&observables.histograms)
        .unwrap()
        .contains("sum_weights"));
}

#[test]
fn metadata_observable_overrides_use_distance_only_and_reject_retired_keys() {
    let (_folder, reader) = reader();
    let overrides = json!({
        "quantities": {"x": {"type":"particle", "pdgs":[1], "quantity":"Px"}},
        "observables": {"x": {"quantity":"x", "x_min":0.0, "x_max":2.0, "n_bins":2,
            "misbinning_max_normalized_distance":0.5}}
    });
    let description = reader
        .describe_integrand(&DescribeRequest {
            overrides: overrides.clone(),
            ..Default::default()
        })
        .unwrap();
    assert_eq!(
        description.observables.unwrap().histograms["x"].estimator,
        HistogramEstimator::ClusterMisbinning {
            max_normalized_distance: 0.5
        }
    );
    for (key, value) in [
        ("misbinning_mode", json!("legacy")),
        ("misbinning_mode", json!("cluster")),
        ("misbinning_mode", json!(null)),
        ("local_smoothing", json!(null)),
    ] {
        let mut invalid = overrides.clone();
        invalid["observables"]["x"][key] = value;
        let error = reader
            .describe_integrand(&DescribeRequest {
                overrides: invalid,
                ..Default::default()
            })
            .unwrap_err();
        assert!(error
            .to_string()
            .contains(&format!("unknown field `{key}`")));
    }
}

#[test]
fn publication_revisions_fail_closed_and_survive_relocation() {
    let (folder, reader) = reader();
    let relocated = tempfile::tempdir().unwrap();
    save_fixture(relocated.path(), fixture_metadata());
    let copy = StateMetadataReader::open(relocated.path()).unwrap();
    assert_eq!(copy.metadata().revision, reader.metadata().revision);
    assert_eq!(
        copy.describe_integrand(&DescribeRequest::default())
            .unwrap()
            .domain_id,
        reader
            .describe_integrand(&DescribeRequest::default())
            .unwrap()
            .domain_id
    );
    {
        let _aborted_save = StateWriteGuard::begin_if_published(folder.path()).unwrap();
    }
    assert!(matches!(
        StateMetadataReader::open(folder.path()),
        Err(MetadataError::IncompleteSave)
    ));
    let mut changed = fixture_metadata();
    changed.processes[0].integrands[0].physical_context = json!({"parameters":{"mass":2.0}});
    save_fixture(folder.path(), changed);
    assert!(matches!(
        reader.ensure_current(),
        Err(MetadataError::RevisionMismatch)
    ));
    let updated = StateMetadataReader::open(folder.path()).unwrap();
    assert_ne!(
        updated.metadata().processes[0].integrands[0].physics_id,
        copy.metadata().processes[0].integrands[0].physics_id
    );
}

#[test]
fn missing_metadata_is_read_only_and_does_not_repair() {
    let folder = tempfile::tempdir().unwrap();
    assert!(matches!(
        StateMetadataReader::open(folder.path()),
        Err(MetadataError::Missing)
    ));
    assert_eq!(fs::read_dir(folder.path()).unwrap().count(), 0);
}

#[test]
fn managed_read_lease_blocks_writers_without_modifying_lock_file() {
    let (folder, _reader) = reader();
    let lease = StateReadGuard::acquire(folder.path()).unwrap();
    let writer = OpenOptions::new()
        .read(true)
        .write(true)
        .open(folder.path().join("state_metadata.lock"))
        .unwrap();
    assert!(writer.try_lock().is_err());
    drop(lease);
    assert!(writer.try_lock().is_ok());
}

#[test]
fn metadata_corruption_and_schema_mismatches_are_explicit() {
    let (folder, _reader) = reader();
    let path = folder.path().join("state_metadata.json");
    let mut metadata: StateMetadata = serde_json::from_reader(File::open(&path).unwrap()).unwrap();
    metadata.processes[0].name = "tampered".into();
    fs::write(&path, serde_json::to_vec(&metadata).unwrap()).unwrap();
    assert!(matches!(
        StateMetadataReader::open(folder.path()),
        Err(MetadataError::RevisionMismatch)
    ));
    metadata.schema_version += 1;
    save_fixture(folder.path(), metadata);
    assert!(matches!(
        StateMetadataReader::open(folder.path()),
        Err(MetadataError::UnsupportedSchema(_))
    ));
    fs::write(
        &path,
        serde_json::to_vec(&json!({"schema_version": METADATA_SCHEMA_VERSION + 1})).unwrap(),
    )
    .unwrap();
    assert!(matches!(
        StateMetadataReader::open(folder.path()),
        Err(MetadataError::UnsupportedSchema(_))
    ));
    for previous in 1..METADATA_SCHEMA_VERSION {
        fs::write(
            &path,
            serde_json::to_vec(
                &json!({"schema_version": previous, "processes":"obsolete observable definitions"}),
            )
            .unwrap(),
        )
        .unwrap();
        assert!(matches!(
            StateMetadataReader::open(folder.path()),
            Err(MetadataError::UnsupportedSchema(version)) if version == previous
        ));
    }
}

#[test]
fn overwrite_prunes_only_obsolete_managed_records() {
    let (folder, _reader) = reader();
    let stale_process = folder.path().join("processes/amplitudes/obsolete");
    let stale_integrand = folder.path().join("processes/amplitudes/fixture/obsolete");
    for directory in [&stale_process, &stale_integrand] {
        fs::create_dir_all(directory).unwrap();
    }
    fs::write(stale_process.join("def.bin"), b"obsolete").unwrap();
    fs::write(stale_integrand.join("amp.bin"), b"obsolete").unwrap();
    fs::write(
        folder.path().join("processes/amplitudes/fixture/def.bin"),
        b"definition",
    )
    .unwrap();
    fs::write(folder.path().join("notes.txt"), "unrelated").unwrap();
    save_fixture(folder.path(), fixture_metadata());
    assert!(!stale_process.exists());
    assert!(!stale_integrand.exists());
    assert_eq!(
        fs::read_to_string(folder.path().join("notes.txt")).unwrap(),
        "unrelated"
    );
}

#[test]
fn compilation_invalidates_metadata_but_leaves_full_loading_available() {
    let (folder, _reader) = reader();
    StateWriteGuard::begin_if_published(folder.path())
        .unwrap()
        .invalidate()
        .unwrap();
    assert!(matches!(
        StateMetadataReader::open(folder.path()),
        Err(MetadataError::Missing)
    ));
    assert!(StateReadGuard::acquire(folder.path()).is_ok());
}

#[test]
fn compiling_an_unpublished_root_holds_the_lease_without_starting_a_mutation() {
    let folder = tempfile::tempdir().unwrap();
    let compile = StateWriteGuard::begin_if_published(folder.path()).unwrap();
    assert!(!folder.path().join("state_metadata.pending").exists());
    #[cfg(unix)]
    assert!(File::open(folder.path()).unwrap().try_lock().is_err());
    compile.invalidate().unwrap();
    #[cfg(unix)]
    assert!(File::open(folder.path()).unwrap().try_lock().is_ok());
}

#[test]
fn compilation_checks_publication_only_after_a_concurrent_first_save() {
    let folder = tempfile::tempdir().unwrap();
    let mut first_save = StateWriteGuard::acquire(folder.path()).unwrap();
    first_save.start_mutation().unwrap();
    let root = folder.path().to_path_buf();
    let compile = thread::spawn(move || StateWriteGuard::begin_if_published(&root).unwrap());
    write_fixture_artifacts(folder.path(), &fixture_metadata());
    first_save.publish(fixture_metadata()).unwrap();
    let compile = compile.join().unwrap();
    assert!(folder.path().join("state_metadata.pending").exists());
    compile.invalidate().unwrap();
    assert!(matches!(
        StateMetadataReader::open(folder.path()),
        Err(MetadataError::Missing)
    ));
}

#[test]
fn external_libraries_are_fingerprinted_without_loading_them() {
    let folder = tempfile::tempdir().unwrap();
    let library_folder = tempfile::tempdir().unwrap();
    let library = library_folder.path().join("not_a_real_library.so");
    fs::write(&library, b"opaque library content").unwrap();
    let mut metadata = fixture_metadata();
    metadata.processes[0].integrands[0].external_artifact_paths =
        vec![Some(library.to_string_lossy().into_owned())];
    save_fixture(folder.path(), metadata);
    let reader = StateMetadataReader::open(folder.path()).unwrap();
    assert_eq!(reader.metadata().external_artifacts.len(), 1);
    assert!(reader
        .describe_integrand(&DescribeRequest::default())
        .is_ok());
    reader.verify_integrity().unwrap();
    fs::write(library, b"modified library content").unwrap();
    assert!(matches!(
        reader.verify_integrity(),
        Err(MetadataError::ArtifactChanged(_))
    ));
}

#[test]
fn identities_distinguish_coordinate_maps_but_normalize_aliases() {
    let (_folder, reader) = reader();
    let base = reader
        .describe_integrand(&DescribeRequest::default())
        .unwrap();
    let cartesian = reader
        .describe_integrand(&DescribeRequest {
            overrides: json!({"sampling":{"coordinate_system":"cartesian"}}),
            ..Default::default()
        })
        .unwrap();
    assert_eq!(base.domain.branches(), cartesian.domain.branches());
    assert_ne!(base.domain_id, cartesian.domain_id);
    assert_eq!(base.physics_id, cartesian.physics_id);
    let reordered = reader
        .describe_integrand(&DescribeRequest {
            graph_groups: Some(vec![1, 0]),
            ..Default::default()
        })
        .unwrap();
    assert_ne!(base.domain_id, reordered.domain_id);
    assert_ne!(base.configuration_id, reordered.configuration_id);
    assert_eq!(base.physics_id, reordered.physics_id);
    let restricted = reader
        .describe_integrand(&DescribeRequest {
            graph_groups: Some(vec![1]),
            ..Default::default()
        })
        .unwrap();
    assert_ne!(base.physics_id, restricted.physics_id);
    let legacy = reader
        .describe_integrand(&DescribeRequest {
            overrides: json!({"sampling":{"lmb_channels":"summed"}}),
            ..Default::default()
        })
        .unwrap();
    let canonical = reader
        .describe_integrand(&DescribeRequest {
            overrides: json!({"sampling":{"sampling_channels":"summed"}}),
            ..Default::default()
        })
        .unwrap();
    assert_eq!(legacy.configuration_id, canonical.configuration_id);
    assert!(reader
        .describe_integrand(&DescribeRequest {
            overrides: json!({"sampling":{"sampling_channels":"summed", "lmb_channels":"summed"}}),
            ..Default::default()
        })
        .is_err());
}

#[test]
fn sampling_domains_reject_malformed_axes_and_branch_invariants() {
    let (_folder, reader) = reader();
    let domain = reader
        .describe_integrand(&DescribeRequest::default())
        .unwrap()
        .domain;
    let source = serde_json::to_value(&domain).unwrap();
    assert_eq!(
        serde_json::from_value::<SamplingDomain>(source.clone()).unwrap(),
        domain
    );
    for malformed in [
        json!(["orientation", "graph_group", "channel"]),
        json!(["graph_group", "channel", "channel"]),
        json!(["orientation"]),
        json!([]),
    ] {
        let mut invalid = source.clone();
        invalid["axes"] = malformed;
        assert!(serde_json::from_value::<SamplingDomain>(invalid).is_err());
    }
    for (key, value) in [
        ("local_group", json!(1)),
        ("orientation_count", json!(0)),
        ("channel_count", json!(null)),
        ("evaluation_group", json!(null)),
        ("original_group", json!(null)),
    ] {
        let mut invalid = source.clone();
        invalid["branches"][0][key] = value;
        assert!(serde_json::from_value::<SamplingDomain>(invalid).is_err());
    }
}

#[test]
fn physical_context_reports_effective_runtime_general_flags() {
    let (_folder, reader) = reader();
    let description = reader
        .describe_integrand(&DescribeRequest {
            overrides: json!({"general":{"enable_cache": false, "generate_events": false}}),
            ..Default::default()
        })
        .unwrap();
    assert_eq!(
        description.physical_context["general"],
        description.effective_settings["general"]
    );
    assert_eq!(
        description.physical_context["general"]["generate_events"],
        false
    );
    assert_eq!(
        description.physical_context["general"]["enable_cache"],
        false
    );
    assert_eq!(
        description.physical_context["parameters"],
        json!({"mass":1.0})
    );
}

#[test]
fn metadata_revision_survives_observable_default_serialization_policy_changes() {
    let folder = tempfile::tempdir().unwrap();
    let mut metadata = fixture_metadata();
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities":{"total":{"type":"integral"}},
        "observables":{"total":{"quantity":"total", "domain":{"type":"single_bin"}}}
    }))
    .unwrap();
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    metadata.processes[0].integrands[0].observables =
        Some(ObservableMetadata::from_definition(&definition));
    {
        let _defaults = ShowDefaultsGuard::new(true);
        save_fixture(folder.path(), metadata);
    }
    let _defaults = ShowDefaultsGuard::new(false);
    let reader = StateMetadataReader::open(folder.path()).unwrap();
    reader.ensure_current().unwrap();
    assert_eq!(
        reader.metadata().processes[0].integrands[0]
            .observables
            .as_ref()
            .unwrap()
            .definition_id,
        definition.id()
    );
}

#[test]
fn preparation_requirements_are_scoped_to_the_selected_integrand() {
    let folder = tempfile::tempdir().unwrap();
    let mut metadata = fixture_metadata();
    let mut broken = metadata.processes[0].integrands[0].clone();
    broken.name = "broken".into();
    broken
        .preparation_requirements
        .push("generation-point constraint violated".into());
    metadata.processes[0].integrands.push(broken);
    save_fixture(folder.path(), metadata);
    let reader = StateMetadataReader::open(folder.path()).unwrap();
    assert!(reader
        .describe_integrand(&DescribeRequest {
            integrand_name: Some("default".into()),
            ..Default::default()
        })
        .is_ok());
    assert!(matches!(
        reader.describe_integrand(&DescribeRequest {
            integrand_name: Some("broken".into()),
            ..Default::default()
        }),
        Err(MetadataError::RequiresPreparation { .. })
    ));
}

#[test]
fn mutable_integration_outputs_are_not_saved_state_inputs() {
    let (folder, reader) = reader();
    let workspace = folder.path().join("integration_workspace");
    fs::create_dir(&workspace).unwrap();
    fs::write(workspace.join("state.bin"), b"iteration 1").unwrap();
    reader.verify_integrity().unwrap();
    save_fixture(folder.path(), fixture_metadata());
    reader.ensure_current().unwrap();
    fs::write(workspace.join("state.bin"), b"iteration 2").unwrap();
    reader.verify_integrity().unwrap();
}

#[test]
fn failed_preflight_does_not_invalidate_the_previous_revision() {
    let (folder, reader) = reader();
    let preflight = StateWriteGuard::acquire(folder.path()).unwrap();
    drop(preflight);
    reader.ensure_current().unwrap();
    reader.verify_integrity().unwrap();
}

#[test]
fn metadata_without_a_lease_file_has_explicit_platform_semantics() {
    let (folder, _reader) = reader();
    let lock = folder.path().join("state_metadata.lock");
    fs::remove_file(&lock).unwrap();
    #[cfg(unix)]
    {
        let permissions = fs::metadata(folder.path()).unwrap().permissions();
        fs::set_permissions(folder.path(), Permissions::from_mode(0o555)).unwrap();
        StateMetadataReader::open(folder.path())
            .unwrap()
            .verify_integrity()
            .unwrap();
        let lease = StateReadGuard::acquire(folder.path()).unwrap();
        let directory = File::open(folder.path()).unwrap();
        assert!(directory.try_lock().is_err());
        drop(lease);
        assert!(directory.try_lock().is_ok());
        fs::set_permissions(folder.path(), permissions).unwrap();
    }
    #[cfg(not(unix))]
    assert!(matches!(
        StateMetadataReader::open(folder.path()),
        Err(MetadataError::ReadLeaseUnavailable)
    ));
    assert!(!lock.exists());
}

#[cfg(unix)]
#[test]
fn publication_rejects_symlink_ancestors_and_controls_before_writing() {
    for name in [
        "processes",
        "processes/amplitudes",
        "processes/cross_sections",
        "state_metadata.lock",
        "state_metadata.pending",
        "state_manifest.toml",
        "model.json",
    ] {
        let folder = tempfile::tempdir().unwrap();
        let outside = tempfile::tempdir().unwrap();
        let protected = outside.path().join("protected");
        fs::write(&protected, b"untouched").unwrap();
        let link = folder.path().join(name);
        fs::create_dir_all(link.parent().unwrap()).unwrap();
        unix_fs::symlink(outside.path(), &link).unwrap();
        assert!(
            matches!(
                StateWriteGuard::begin_if_published(folder.path()),
                Err(MetadataError::ArtifactPath(_))
            ),
            "{name}"
        );
        assert_eq!(fs::read(&protected).unwrap(), b"untouched");
        assert!(!outside.path().join("state_metadata.lock").exists());
        assert!(!outside.path().join("state_metadata.pending").exists());
        if name != "state_metadata.lock" {
            assert!(!folder.path().join("state_metadata.lock").exists());
        }
    }

    let folder = tempfile::tempdir().unwrap();
    let outside = tempfile::tempdir().unwrap();
    let link = folder.path().join("redirect");
    unix_fs::symlink(outside.path(), &link).unwrap();
    assert!(matches!(
        StateWriteGuard::validate_paths(&link),
        Err(MetadataError::ArtifactPath(_))
    ));
    assert!(!outside.path().join("state_metadata.lock").exists());
}

#[cfg(unix)]
#[test]
fn parent_directory_aliases_are_resolved_and_read_root_aliases_are_allowed() {
    let parent = tempfile::tempdir().unwrap();
    let aliases = tempfile::tempdir().unwrap();
    let root = parent.path().join("saved_state");
    fs::create_dir(&root).unwrap();
    let parent_alias = aliases.path().join("parent_alias");
    unix_fs::symlink(parent.path(), &parent_alias).unwrap();
    save_fixture(&parent_alias.join("saved_state"), fixture_metadata());
    let original = StateMetadataReader::open(&root).unwrap();
    let root_alias = aliases.path().join("root_alias");
    unix_fs::symlink(&root, &root_alias).unwrap();
    let aliased = StateMetadataReader::open(&root_alias).unwrap();
    assert_eq!(original.metadata().revision, aliased.metadata().revision);
    aliased.verify_integrity().unwrap();
    assert!(matches!(
        StateWriteGuard::begin_if_published(&root_alias),
        Err(MetadataError::ArtifactPath(_))
    ));
    original.verify_integrity().unwrap();
}

#[cfg(unix)]
#[test]
fn publication_rechecks_symlinks_before_pruning_obsolete_processes() {
    let (folder, _) = reader();
    let outside = tempfile::tempdir().unwrap();
    let publication = StateWriteGuard::begin_if_published(folder.path()).unwrap();
    fs::rename(
        folder.path().join("processes"),
        outside.path().join("processes"),
    )
    .unwrap();
    let process = outside.path().join("processes/amplitudes/fixture");
    fs::write(process.join("def.bin"), b"process definition").unwrap();
    unix_fs::symlink(
        outside.path().join("processes"),
        folder.path().join("processes"),
    )
    .unwrap();
    let mut metadata = fixture_metadata();
    metadata.processes.clear();
    assert!(matches!(
        publication.publish(metadata),
        Err(MetadataError::ArtifactPath(_))
    ));
    assert_eq!(
        fs::read(process.join("def.bin")).unwrap(),
        b"process definition"
    );
}

#[cfg(unix)]
#[test]
fn metadata_reader_rejects_symlinked_control_files() {
    for name in [
        "state_metadata.lock",
        "state_metadata.pending",
        "state_metadata.json",
        "state_manifest.toml",
    ] {
        let (folder, _) = reader();
        let outside = tempfile::tempdir().unwrap();
        let target = outside.path().join("control");
        fs::write(&target, b"unchanged").unwrap();
        let path = folder.path().join(name);
        if path.exists() {
            fs::remove_file(&path).unwrap();
        }
        unix_fs::symlink(&target, &path).unwrap();
        assert!(matches!(
            StateMetadataReader::open(folder.path()),
            Err(MetadataError::ArtifactPath(_))
        ));
        assert_eq!(fs::read(&target).unwrap(), b"unchanged");
    }
}
