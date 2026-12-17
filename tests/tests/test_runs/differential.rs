use super::utils::*;
use super::*;
use gammaloop_api::StateLoadOption;
use gammaloop_api::state::{CommandHistory, State};
use gammaloop_integration_tests::CLIState;
use gammalooprs::integrands::evaluation::EvaluationResult;
use gammalooprs::observables::ObservableSnapshotBundle;
use std::env;
use std::fs;
use std::process::Command;

use toml::Value as TomlValue;

pub(super) fn configure_differential_leading_jet_observable(
    cli: &mut gammaloop_integration_tests::CLIState,
) -> Result<()> {
    run_commands(
        cli,
        &[
            r#"set process string '
[quantities.leading_jet_pt]
type = "jet"
quantity = "PT"
dR = 0.4
'"#,
            r#"set process string '
[observables.leading_jet_pt_hist]
quantity = "leading_jet_pt"
entry_selection = "leading_only"
x_min = 0.0
x_max = 1000.0
n_bins = 8
'"#,
        ],
    )
}

fn configure_differential_leading_jet_selector(
    cli: &mut gammaloop_integration_tests::CLIState,
) -> Result<()> {
    cli.run_command(
        r#"set process string '
[selectors.leading_jet_pt_cut]
quantity = "leading_jet_pt"
selector = "value_range"
entry_selection = "leading_only"
min = 0.0
'"#,
    )
}

#[test]
fn lu_differential_observables_without_selectors_still_fill_histograms() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli(
        "lu_differential_observables_without_selectors_still_fill_histograms",
    )?;
    configure_differential_leading_jet_observable(&mut cli)?;
    cli.run_command(
        "set process kv general.generate_events=false integrator.n_start=12 integrator.min_samples_for_update=12 integrator.n_max=12 integrator.n_increase=0 integrator.observables_output.format=[\"json\"]",
    )?;

    let workspace = cli.cli_settings.state.folder.join("no_selector_workspace");
    Integrate {
        process: vec![],
        integrand_name: vec!["default".to_string()],
        workspace_path: Some(workspace.clone()),
        target: vec![],
        n_cores: Some(1),
        restart: true,
        ..Default::default()
    }
    .run(&mut cli.state, &cli.cli_settings)?;

    let slot_workspace = selected_slot_workspace(&cli, &workspace, None, Some("default"))?;
    let final_file = slot_workspace.join("observables_final.json");
    let final_bundle =
        gammalooprs::observables::ObservableSnapshotBundle::from_json_file(&final_file)?;
    let histogram = final_bundle
        .histograms
        .get("leading_jet_pt_hist")
        .expect("missing leading-jet histogram");
    assert!(histogram.sample_count > 0);

    Ok(())
}

#[test]
fn lu_differential_integration_cli_flag_writes_iteration_observables() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli(
        "lu_differential_integration_cli_flag_writes_iteration_observables",
    )?;
    configure_differential_leading_jet_observable(&mut cli)?;
    configure_differential_leading_jet_selector(&mut cli)?;
    cli.run_command(
        "set process kv general.generate_events=false integrator.n_start=12 integrator.min_samples_for_update=12 integrator.n_max=12 integrator.n_increase=0 integrator.observables_output.format=[\"json\"]",
    )?;

    let workspace = cli.cli_settings.state.folder.join("cli_flag_workspace");
    Integrate {
        process: vec![],
        integrand_name: vec!["default".to_string()],
        workspace_path: Some(workspace.clone()),
        target: vec![],
        n_cores: Some(1),
        restart: true,
        write_results_for_each_iteration: true,
        ..Default::default()
    }
    .run(&mut cli.state, &cli.cli_settings)?;

    let slot_workspace = selected_slot_workspace(&cli, &workspace, None, Some("default"))?;
    assert!(workspace.join("integration_result.json").exists());
    assert!(
        workspace
            .join("results/integration_result_iter_0001.json")
            .exists()
    );
    assert!(
        slot_workspace
            .join("observables_final_iter_0001.json")
            .exists()
    );
    assert!(slot_workspace.join("observables_final.json").exists());

    Ok(())
}

#[test]
fn lu_differential_integration_hwu_output_is_optional_and_single_file() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli(
        "lu_differential_integration_hwu_output_is_optional_and_single_file",
    )?;
    cli.run_command(
        "set process kv integrator.n_start=12 integrator.min_samples_for_update=12 integrator.n_max=12 integrator.n_increase=0 integrator.observables_output.format=[\"hwu\"]",
    )?;

    let workspace_without_observables = cli.cli_settings.state.folder.join("without_observables");
    Integrate {
        process: vec![],
        integrand_name: vec!["default".to_string()],
        workspace_path: Some(workspace_without_observables.clone()),
        target: vec![],
        n_cores: Some(1),
        restart: true,
        ..Default::default()
    }
    .run(&mut cli.state, &cli.cli_settings)?;
    assert!(
        workspace_without_observables
            .join("integration_result.json")
            .exists()
    );
    assert!(
        !selected_slot_workspace(&cli, &workspace_without_observables, None, Some("default"))?
            .join("observables_final.hwu")
            .exists()
    );

    configure_differential_leading_jet_observable(&mut cli)?;
    configure_differential_leading_jet_selector(&mut cli)?;
    let workspace_with_observables = cli.cli_settings.state.folder.join("with_observables");
    Integrate {
        process: vec![],
        integrand_name: vec!["default".to_string()],
        workspace_path: Some(workspace_with_observables.clone()),
        target: vec![],
        n_cores: Some(1),
        restart: true,
        ..Default::default()
    }
    .run(&mut cli.state, &cli.cli_settings)?;
    assert!(
        workspace_with_observables
            .join("integration_result.json")
            .exists()
    );

    let slot_workspace =
        selected_slot_workspace(&cli, &workspace_with_observables, None, Some("default"))?;
    let hwu_file = slot_workspace.join("observables_final.hwu");
    assert!(hwu_file.exists());
    let hwu_contents = std::fs::read_to_string(hwu_file)?;
    assert!(hwu_contents.contains("<histogram>"));
    assert!(hwu_contents.contains("leading_jet_pt_hist"));
    assert!(
        !slot_workspace
            .join("observables_final_iter_0001.hwu")
            .exists()
    );
    assert!(!slot_workspace.join("observables_final.json").exists());
    assert!(
        !slot_workspace
            .join("observables_final_iter_0001.json")
            .exists()
    );

    Ok(())
}

#[test]
fn lu_save_dot_silently_overwrites_existing_files() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli("lu_save_dot_overwrite")?;
    cli.run_command("save dot")?;
    cli.run_command("save dot")?;
    Ok(())
}

mod failing {
    use super::*;

    #[test]
    fn lu_differential_integration_writes_json_observables() -> Result<()> {
        let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
        let mut cli =
            setup_sm_differential_lu_cli("lu_differential_integration_writes_json_observables")?;
        configure_differential_leading_jet_observable(&mut cli)?;
        configure_differential_leading_jet_selector(&mut cli)?;
        cli.run_command(
            "set process kv general.generate_events=false integrator.n_start=12 integrator.min_samples_for_update=12 integrator.n_max=12 integrator.n_increase=0 integrator.observables_output.format=[\"json\"]",
        )?;

        let workspace = cli.cli_settings.state.folder.join("workspace");
        let integration_result = Integrate {
            process: vec![],
            integrand_name: vec!["default".to_string()],
            workspace_path: Some(workspace.clone()),
            target: vec![],
            n_cores: Some(1),
            restart: true,
            ..Default::default()
        }
        .run(&mut cli.state, &cli.cli_settings)?;

        assert!(single_slot_integral(&integration_result).neval > 0);
        assert!(workspace.join("integration_result.json").exists());
        let slot_workspace = selected_slot_workspace(&cli, &workspace, None, Some("default"))?;
        let final_file = slot_workspace.join("observables_final.json");
        assert!(final_file.exists());
        assert!(
            !slot_workspace
                .join("observables_final_iter_0001.json")
                .exists()
        );

        let final_bundle =
            gammalooprs::observables::ObservableSnapshotBundle::from_json_file(&final_file)?;
        assert!(final_bundle.histograms.contains_key("leading_jet_pt_hist"));

        Ok(())
    }
}

#[test]
fn lu_differential_json_observables_resume_from_workspace() -> Result<()> {
    const RESUME_CHILD_STATE: &str = "GAMMALOOP_DIFFERENTIAL_RESUME_CHILD_STATE";
    const TEST_NAME: &str = "differential::lu_differential_json_observables_resume_from_workspace";
    if let Some(state_path) = env::var_os(RESUME_CHILD_STATE) {
        let state_path = PathBuf::from(state_path);
        let mut loaded = StateLoadOption {
            state_folder: Some(state_path.clone()),
            ..Default::default()
        }
        .load()?;
        assert!(
            loaded.state_load_summary.is_some(),
            "child must load the saved state"
        );
        // Use the same startup and parsed command session as the CLI. A fresh
        // process must pass the workspace guard without regenerating integrands.
        let command = CommandHistory::from_raw_string(&format!(
            "integrate -i default -c 1 -w '{}'",
            state_path.join("resume_workspace").display(),
        ))?;
        loaded.cli_session().execute_command(command)?;
        return Ok(());
    }
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli =
        setup_sm_differential_lu_cli("lu_differential_json_observables_resume_from_workspace")?;
    // Carry nonzero weights through the full-state and workspace round trips.
    cli.run_command(
        r#"set process kv kinematics.externals='{"type":"constant","data":{"momenta":[[32.0,0.0,0.0,32.0],[32.0,0.0,0.0,-32.0]],"helicities":[1,-1]}}'"#,
    )?;
    configure_differential_leading_jet_observable(&mut cli)?;
    configure_differential_leading_jet_selector(&mut cli)?;
    cli.run_command(
        "set process kv general.generate_events=false integrator.n_start=12 integrator.min_samples_for_update=12 integrator.n_max=12 integrator.n_increase=0 integrator.observables_output.format=[\"json\"]",
    )?;

    let workspace = cli.cli_settings.state.folder.join("resume_workspace");
    Integrate {
        process: vec![],
        integrand_name: vec!["default".to_string()],
        workspace_path: Some(workspace.clone()),
        target: vec![],
        n_cores: Some(1),
        restart: true,
        ..Default::default()
    }
    .run(&mut cli.state, &cli.cli_settings)?;

    let slot_workspace = selected_slot_workspace(&cli, &workspace, None, Some("default"))?;
    let (process_id, resolved_integrand_name) = cli
        .state
        .find_integrand_ref(None, Some(&"default".to_string()))?;
    let slot_meta = gammalooprs::integrate::SlotMeta {
        process_name: cli.state.process_list.processes[process_id]
            .definition
            .folder_name
            .clone(),
        integrand_name: resolved_integrand_name,
    };
    let final_file = slot_workspace.join("observables_final.json");
    let checkpoint_file =
        gammalooprs::integrate::latest_observable_resume_state_path(&workspace, &slot_meta);
    assert!(checkpoint_file.exists());
    let result_snapshot_path = workspace.join("integration_result.json");
    let result_before_resume = std::fs::read_to_string(&result_snapshot_path)?;
    let state_before_resume =
        std::fs::read(gammalooprs::integrate::workspace_state_path(&workspace))?;
    let before_resume =
        gammalooprs::observables::ObservableSnapshotBundle::from_json_file(&final_file)?;
    assert!(before_resume.histograms.values().any(|histogram| {
        histogram
            .bins
            .iter()
            .chain([&histogram.underflow_bin, &histogram.overflow_bin])
            .any(|bin| bin.sum_weights_squared > 0.0)
    }));

    let integrand_fingerprint = |state: &State| {
        state
            .process_list
            .get_integrand(process_id, &slot_meta.integrand_name)?
            .require_generated()?
            .resume_fingerprint()
    };
    let fingerprint_before_save = integrand_fingerprint(&cli.state)?;

    // Resume the completed workspace through a real current-format full-state round
    // trip, preserving the existing event/statistics and checkpoint assertions.
    cli.state
        .save(&cli.cli_settings.state.folder, true, false)?;
    assert_eq!(integrand_fingerprint(&cli.state)?, fingerprint_before_save);
    let manifest: TomlValue = toml::from_str(&fs::read_to_string(
        cli.cli_settings.state.folder.join("state_manifest.toml"),
    )?)?;
    assert_eq!(manifest["version"].as_integer(), Some(28));
    cli.state = State::load(cli.cli_settings.state.folder.clone(), None, None)?;
    assert_eq!(integrand_fingerprint(&cli.state)?, fingerprint_before_save);
    cli.state.activate_loaded_integrand_backends(false)?;
    assert_eq!(integrand_fingerprint(&cli.state)?, fingerprint_before_save);

    Integrate {
        process: vec![],
        integrand_name: vec!["default".to_string()],
        workspace_path: Some(workspace.clone()),
        target: vec![],
        n_cores: Some(1),
        restart: false,
        ..Default::default()
    }
    .run(&mut cli.state, &cli.cli_settings)?;

    let output = Command::new(env::current_exe()?)
        .args(["--exact", TEST_NAME, "--nocapture"])
        .env(RESUME_CHILD_STATE, &cli.cli_settings.state.folder)
        .output()?;
    assert!(
        output.status.success(),
        "fresh-process workspace resume failed: {}\nstdout:\n{}\nstderr:\n{}",
        output.status,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr),
    );

    let after_resume =
        gammalooprs::observables::ObservableSnapshotBundle::from_json_file(&final_file)?;
    assert_eq!(before_resume, after_resume);
    assert_eq!(
        result_before_resume,
        std::fs::read_to_string(result_snapshot_path)?
    );
    assert_eq!(
        state_before_resume,
        std::fs::read(gammalooprs::integrate::workspace_state_path(&workspace))?
    );

    Ok(())
}

#[test]
fn lu_differential_fresh_multicore_integration_ignores_source_observable_draws() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli(
        "lu_differential_fresh_multicore_integration_ignores_source_observable_draws",
    )?;
    cli.run_command(
        r#"set process kv kinematics.externals='{"type":"constant","data":{"momenta":[[32.0,0.0,0.0,32.0],[32.0,0.0,0.0,-32.0]],"helicities":[1,-1]}}'"#,
    )?;
    configure_differential_leading_jet_observable(&mut cli)?;
    cli.run_command(
        "set process kv general.generate_events=false integrator.n_start=12 integrator.min_samples_for_update=12 integrator.n_max=12 integrator.n_increase=0 integrator.observables_output.format=[\"json\"]",
    )?;
    let integrate = |cli: &mut CLIState, name: &str| -> Result<ObservableSnapshotBundle> {
        let workspace = cli.cli_settings.state.folder.join(name);
        Integrate {
            integrand_name: vec!["default".to_string()],
            workspace_path: Some(workspace.clone()),
            n_cores: Some(3),
            restart: true,
            ..Default::default()
        }
        .run(&mut cli.state, &cli.cli_settings)?;
        let slot_workspace = selected_slot_workspace(cli, &workspace, None, Some("default"))?;
        Ok(ObservableSnapshotBundle::from_json_file(
            slot_workspace.join("observables_final.json"),
        )?)
    };

    let reference = integrate(&mut cli, "reference_workspace")?;
    assert!(
        reference
            .histograms
            .values()
            .all(|histogram| histogram.sample_count == 12)
    );

    // Leave committed and pending draws on the state's own integrand, as earlier
    // evaluation through the API would. Every core clones the selected integrand.
    let (process_id, integrand_name) = cli
        .state
        .find_integrand_ref(None, Some(&"default".to_string()))?;
    let model = cli
        .state
        .resolve_model_for_integrand(process_id, &integrand_name)?;
    let source = cli
        .state
        .process_list
        .get_integrand_mut(process_id, &integrand_name)?;
    source.warm_up(&model)?;
    source.restore_observable_snapshot_bundle(&reference)?;
    source.process_evaluation_result(&EvaluationResult::zero())?;
    assert_eq!(source.pending_observable_sample_count(), 1);

    assert_eq!(integrate(&mut cli, "fresh_workspace")?, reference);
    Ok(())
}

#[test]
fn lu_differential_hwu_observables_resume_from_workspace() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli =
        setup_sm_differential_lu_cli("lu_differential_hwu_observables_resume_from_workspace")?;
    configure_differential_leading_jet_observable(&mut cli)?;
    configure_differential_leading_jet_selector(&mut cli)?;
    cli.run_command(
        "set process kv general.generate_events=false integrator.n_start=12 integrator.min_samples_for_update=12 integrator.n_max=12 integrator.n_increase=0 integrator.observables_output.format=[\"hwu\"]",
    )?;

    let workspace = cli.cli_settings.state.folder.join("resume_workspace");
    Integrate {
        process: vec![],
        integrand_name: vec!["default".to_string()],
        workspace_path: Some(workspace.clone()),
        target: vec![],
        n_cores: Some(1),
        restart: true,
        ..Default::default()
    }
    .run(&mut cli.state, &cli.cli_settings)?;

    let slot_workspace = selected_slot_workspace(&cli, &workspace, None, Some("default"))?;
    let final_file = slot_workspace.join("observables_final.hwu");
    let before_resume = std::fs::read_to_string(&final_file)?;
    let (process_id, resolved_integrand_name) = cli
        .state
        .find_integrand_ref(None, Some(&"default".to_string()))?;
    let slot_meta = gammalooprs::integrate::SlotMeta {
        process_name: cli.state.process_list.processes[process_id]
            .definition
            .folder_name
            .clone(),
        integrand_name: resolved_integrand_name,
    };
    let checkpoint_file =
        gammalooprs::integrate::latest_observable_resume_state_path(&workspace, &slot_meta);
    assert!(checkpoint_file.exists());
    let result_snapshot_path = workspace.join("integration_result.json");
    let result_before_resume = std::fs::read_to_string(&result_snapshot_path)?;
    let state_before_resume =
        std::fs::read(gammalooprs::integrate::workspace_state_path(&workspace))?;

    Integrate {
        process: vec![],
        integrand_name: vec!["default".to_string()],
        workspace_path: Some(workspace.clone()),
        target: vec![],
        n_cores: Some(1),
        restart: false,
        ..Default::default()
    }
    .run(&mut cli.state, &cli.cli_settings)?;

    let after_resume = std::fs::read_to_string(final_file)?;
    assert_eq!(before_resume, after_resume);
    assert_eq!(
        result_before_resume,
        std::fs::read_to_string(result_snapshot_path)?
    );
    assert_eq!(
        state_before_resume,
        std::fs::read(gammalooprs::integrate::workspace_state_path(&workspace))?
    );

    Ok(())
}
