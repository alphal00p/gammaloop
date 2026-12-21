//! Dedicated crate for integration tests that depend on `gammaloop-api`.
#![allow(dead_code)]
#![allow(unused_variables)]

pub mod evaluation_comparison;
pub mod thermal_rings;

use color_eyre::Result;

use gammaloop_api::commands::CommandExecution;
use gammaloop_api::commands::save::SaveState;
use gammaloop_api::session::{CliSession, CliSessionState};
use gammaloop_api::state::{CommandHistory, RunHistory, State, SyncSettings};
use gammaloop_api::{CLISettings, LoadedState};

use gammalooprs::initialisation::initialise;
use gammalooprs::integrands::HasIntegrand;
use gammalooprs::processes::{GenerationTimings, ProcessCollection};
use gammalooprs::utils::load_generic_model;
use std::env;
use std::ffi::OsString;
use std::fs;
use std::ops::{ControlFlow, Deref, DerefMut};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Once, OnceLock};
use tempfile::Builder as TempDirBuilder;
use tracing::{debug, warn};

/// Serialize tests within one harness, retaining nested locking and panic recovery.
/// Process isolation and nextest test groups coordinate separate harnesses.
pub static SERIAL_TEST_LOCK: parking_lot::ReentrantMutex<()> =
    parking_lot::const_reentrant_mutex(());

static SET_WORKSPACE_CWD: Once = Once::new();
static WORKSPACE_ROOT: OnceLock<PathBuf> = OnceLock::new();

fn is_workspace_root(path: &Path) -> bool {
    path.join("Cargo.toml").is_file()
        && path.join("tests/resources").is_dir()
        && path.join("examples/cli").is_dir()
}

fn find_workspace_root_from(start: &Path) -> Option<PathBuf> {
    start
        .ancestors()
        .find(|candidate| is_workspace_root(candidate))
        .map(Path::to_path_buf)
}

pub fn workspace_root() -> PathBuf {
    WORKSPACE_ROOT
        .get_or_init(|| {
            if let Some(root) = env::var_os("GAMMALOOP_WORKSPACE_ROOT")
                .or_else(|| env::var_os("NEXTEST_WORKSPACE_ROOT"))
            {
                return PathBuf::from(root);
            }

            let mut candidates = Vec::new();
            if let Ok(current_dir) = env::current_dir() {
                candidates.push(current_dir);
            }
            if let Ok(current_exe) = env::current_exe() {
                candidates.push(current_exe);
            }
            candidates.push(PathBuf::from(env!("CARGO_MANIFEST_DIR")));

            candidates
                .into_iter()
                .find_map(|candidate| find_workspace_root_from(&candidate))
                .unwrap_or_else(|| {
                    panic!(
                        "Failed to locate workspace root from current dir '{:?}', current exe '{:?}', or manifest dir '{}'",
                        env::current_dir().ok(),
                        env::current_exe().ok(),
                        env!("CARGO_MANIFEST_DIR")
                    )
                })
        })
        .clone()
}

fn ensure_workspace_cwd() {
    SET_WORKSPACE_CWD.call_once(|| {
        let workspace_root = workspace_root();
        std::env::set_current_dir(&workspace_root).unwrap_or_else(|e| {
            panic!(
                "Failed to set working directory to workspace root '{}': {e}",
                workspace_root.display()
            )
        });
    });
}

pub fn run_card(resource_path: impl AsRef<Path>) -> Result<RunHistory> {
    ensure_workspace_cwd();
    initialise()?;

    RunHistory::load(PathBuf::from("./tests/resources/run_cards").join(resource_path))
}

pub fn example_run_card(run_card_path: impl AsRef<Path>) -> Result<RunHistory> {
    ensure_workspace_cwd();
    initialise()?;

    let run_card_path = run_card_path.as_ref();
    let resolved_path = if run_card_path.is_absolute() {
        run_card_path.to_path_buf()
    } else {
        workspace_root().join("examples/cli").join(run_card_path)
    };
    RunHistory::load(resolved_path)
}

pub const TESTS_ARTIFACTS: &str = "tests/artifacts";

#[derive(Clone)]
pub struct CLIState {
    pub state: State,
    pub cli_settings: CLISettings,
    pub default_runtime_settings: gammalooprs::settings::RuntimeSettings,
    pub run_history: RunHistory,
    pub session_state: CliSessionState,
    workspace: Option<Arc<TestWorkspaceDir>>,
}

impl From<LoadedState> for CLIState {
    fn from(loaded: LoadedState) -> Self {
        Self {
            state: loaded.state,
            cli_settings: loaded.cli_settings,
            default_runtime_settings: loaded.default_runtime_settings,
            run_history: loaded.run_history,
            session_state: loaded.session_state,
            workspace: None,
        }
    }
}

impl Deref for CLIState {
    type Target = State;

    fn deref(&self) -> &Self::Target {
        &self.state
    }
}

impl DerefMut for CLIState {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.state
    }
}

impl CLIState {
    fn with_session<T>(&mut self, f: impl FnOnce(&mut CliSession<'_>) -> Result<T>) -> Result<T> {
        let mut session = CliSession::new(
            &mut self.state,
            &mut self.run_history,
            &mut self.cli_settings,
            &mut self.default_runtime_settings,
            &mut self.session_state,
        );
        f(&mut session)
    }

    pub fn run_command_flow(&mut self, command: &str) -> Result<CommandExecution> {
        let command_history = gammaloop_api::state::CommandHistory::from_raw_string(command)?;
        self.with_session(|session| session.execute_command(command_history))
    }

    pub fn run_command(&mut self, command: &str) -> Result<()> {
        self.run_command_flow(command).map(|_| ())
    }

    pub fn apply_boot_run_history(
        &mut self,
        run_history: &RunHistory,
    ) -> Result<ControlFlow<SaveState>> {
        self.with_session(|session| session.apply_boot_run_history(run_history, run_history, false))
    }

    pub fn apply_boot_run_history_with_conflict_resolution(
        &mut self,
        run_history: &RunHistory,
        accept_conflicts: bool,
    ) -> Result<ControlFlow<SaveState>> {
        self.with_session(|session| {
            session.apply_boot_run_history_with_conflict_resolver(
                run_history,
                run_history,
                false,
                |_| Ok(accept_conflicts),
            )
        })
    }

    pub fn dismiss_pending_commands_block(&mut self, trigger: &str) -> bool {
        self.with_session(|session| Ok(session.dismiss_pending_commands_block(trigger)))
            .unwrap_or(false)
    }

    pub fn save_state(&mut self) -> Result<()> {
        SaveState {
            override_state: Some(true),
            ..Default::default()
        }
        .save(
            &mut self.state,
            &self.run_history,
            &self.default_runtime_settings,
            &self.cli_settings,
        )
    }

    /// Numeric generation evidence for amplitude route comparisons. Expression
    /// sizes count stored roots and function definitions without unfolding them.
    pub fn generation_performance_report(
        &self,
        process_id: usize,
        integrand_name: &str,
    ) -> Result<serde_json::Value> {
        let summary = self
            .state
            .generation_summary(process_id, integrand_name)
            .ok_or_else(|| eyre::eyre!("missing generation summary for {integrand_name}"))?;
        let process = self
            .state
            .process_list
            .processes
            .get(process_id)
            .ok_or_else(|| eyre::eyre!("missing process {process_id}"))?;
        let ProcessCollection::Amplitudes(amplitudes) = &process.collection else {
            return Err(eyre::eyre!("route expression sizes require an amplitude"));
        };
        let amplitude = amplitudes
            .get(integrand_name)
            .ok_or_else(|| eyre::eyre!("missing amplitude {integrand_name}"))?;
        let expressions = amplitude
            .graphs
            .iter()
            .map(|graph| {
                let mut root_bytes = 0;
                let mut definition_bytes = 0;
                let mut definition_count = 0usize;
                for data in graph.derived_data.representations.values() {
                    let integrand = &data.all_mighty_integrand;
                    root_bytes += integrand
                        .iter()
                        .map(|(_, root)| root.as_view().get_byte_size())
                        .sum::<usize>();
                    for (call, body) in integrand.definitions() {
                        definition_bytes +=
                            call.as_view().get_byte_size() + body.as_view().get_byte_size();
                        definition_count += 1;
                    }
                }
                serde_json::json!({
                    "graph_name": graph.graph.name,
                    "root_bytes": root_bytes,
                    "definition_bytes": definition_bytes,
                    "definition_count": definition_count,
                    "total_bytes": root_bytes + definition_bytes,
                })
            })
            .collect::<Vec<_>>();
        let mut timings = GenerationTimings::default();
        for report in &summary.reports {
            timings.merge_in_place(&report.stats.timings);
        }
        #[cfg(target_os = "linux")]
        let process_lifetime_peak_rss_bytes = std::fs::read_to_string("/proc/self/status")
            .ok()
            .and_then(|status| {
                let mut fields = status
                    .lines()
                    .find_map(|line| line.strip_prefix("VmHWM:"))?
                    .split_ascii_whitespace();
                let kibibytes = fields.next()?.parse::<u64>().ok()?;
                if fields.next()? != "kB" || fields.next().is_some() {
                    return None;
                }
                kibibytes.checked_mul(1024)
            });
        #[cfg(not(target_os = "linux"))]
        let process_lifetime_peak_rss_bytes: Option<u64> = None;
        Ok(serde_json::json!({
            "schema_version": 1,
            "process_id": process_id,
            "integrand_name": integrand_name,
            // Correlate numeric evidence with the test process that generated it.
            "measurement_process_id": std::process::id(),
            "generation_peak_ram_bytes": summary.peak_ram_bytes,
            "process_lifetime_peak_rss_bytes": process_lifetime_peak_rss_bytes,
            "process_lifetime_peak_rss_scope": "process_start_through_report_capture_including_model_import",
            "generation_native_seconds": timings.total_time.as_secs_f64(),
            "generation_expression_seconds": timings.expression_build_time().as_secs_f64(),
            "evaluator_build_seconds": timings.evaluator_build_time().as_secs_f64(),
            "evaluator_spenso_seconds": timings.evaluator_spenso_time.as_secs_f64(),
            "evaluator_symbolica_seconds": timings.evaluator_symbolica_time.as_secs_f64(),
            "evaluator_compile_seconds": timings.evaluator_compile_time.as_secs_f64(),
            "evaluator_count": timings.evaluator_count,
            "expression_representation": "factorized_pre_evaluator_roots_and_function_definitions",
            "expression_sizes": expressions,
        }))
    }
}

/// Yields a cli state for testing.
/// If a run card path is provided, the commands in the run card are executed first.
/// If clean is true, the state path is deleted before creating the cli state.
/// The resulting state will be saved in the state path specified
pub fn get_test_cli(
    run_card_path: Option<PathBuf>,
    state_path: impl AsRef<Path>,
    log_file_name: Option<String>,
    clean: bool,
) -> Result<CLIState> {
    ensure_workspace_cwd();
    let run_history = if let Some(rc_path) = run_card_path {
        run_card(rc_path)?
    } else {
        RunHistory::default()
    };
    build_cli_for_run_history(run_history, state_path.as_ref(), log_file_name, clean)
}

pub fn get_example_cli(
    run_card_path: impl AsRef<Path>,
    selected_block_names: &[&str],
    state_path_override: Option<PathBuf>,
    log_file_name: Option<String>,
    clean: bool,
) -> Result<CLIState> {
    ensure_workspace_cwd();
    let mut run_history = example_run_card(run_card_path)?;
    if !selected_block_names.is_empty() {
        let run_selected_blocks = format!("run {}", selected_block_names.join(" "));
        run_history
            .commands
            .push(CommandHistory::from_raw_string(&run_selected_blocks)?);
    }
    let state_path =
        state_path_override.unwrap_or_else(|| run_history.cli_settings.state.folder.clone());
    build_cli_for_run_history(run_history, &state_path, log_file_name, clean)
}

fn build_cli_for_run_history(
    mut run_history: RunHistory,
    state_path: &Path,
    log_file_name: Option<String>,
    clean: bool,
) -> Result<CLIState> {
    if clean && state_path.exists() {
        clean_test(state_path);
    }
    let mut state = new_cli_for_test(state_path, log_file_name);

    let mut global_settings = run_history.cli_settings.clone();
    global_settings.state.folder = state_path.to_path_buf();
    global_settings.sync_settings()?;
    let mut default_runtime_settings = run_history.default_runtime_settings.clone();
    // As in the CLI, the card's commands act on the session's own settings, so its
    // `set global` and `set default-runtime` commands reach the test's commands.
    if !run_history.commands.is_empty() {
        _ = run_history.run(
            &mut state,
            &mut global_settings,
            &mut default_runtime_settings,
        )?;
    }
    SaveState {
        override_state: Some(true),
        ..Default::default()
    }
    .save(
        &mut state,
        &run_history,
        &default_runtime_settings,
        &global_settings,
    )?;

    Ok(CLIState {
        state,
        cli_settings: global_settings,
        default_runtime_settings,
        run_history,
        session_state: CliSessionState::default(),
        workspace: None,
    })
}

pub fn new_cli_for_test(state_path: impl AsRef<Path>, log_file_name: Option<String>) -> State {
    debug!(
        "Using gammaloop state path: {}",
        state_path.as_ref().display()
    );
    let mut state = State::new(state_path.as_ref(), log_file_name);
    state.model = load_generic_model("sm");

    state
}

pub fn clean_test(save_path: impl AsRef<Path>) {
    if env::var("GAMMALOOP_TESTS_NO_CLEAN_STATE").is_err() {
        match std::fs::remove_dir_all(save_path.as_ref()) {
            Ok(()) => debug!(
                "Gammaloop state folder '{}' deleted successfully",
                save_path.as_ref().display()
            ),
            Err(e) => debug!(
                "Error deleting Gammaloop state folder '{}'. Error: {}",
                save_path.as_ref().display(),
                e
            ),
        }
    } else {
        warn!(
            "Environment variable 'GAMMALOOP_TESTS_NO_CLEAN_STATE' is set so that the gammaloop state test folder '{}' is not cleaned.",
            save_path.as_ref().display()
        );
    }
}

pub fn get_tests_workspace_path() -> PathBuf {
    if let Ok(user_specified_state_path) = env::var("TESTS_GAMMALOOP_STATE_PATH") {
        if user_specified_state_path.eq_ignore_ascii_case("AUTO") {
            env::temp_dir().join("gammaloop_test_artifacts")
        } else {
            std::path::PathBuf::from(user_specified_state_path)
        }
    } else {
        workspace_root().join(TESTS_ARTIFACTS)
    }
}

/// Owns a directory created by [`unique_test_workspace`].
pub struct TestWorkspaceDir {
    path: PathBuf,
}

impl TestWorkspaceDir {
    /// Returns the directory path for state and other test outputs.
    /// See [`unique_test_workspace`] for an example.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Opens a test session whose lifetime owns this workspace, including any
    /// clones of the session.
    ///
    /// ```no_run
    /// use gammaloop_integration_tests::unique_test_workspace;
    ///
    /// # fn main() -> color_eyre::Result<()> {
    /// let cli = unique_test_workspace("example")?.into_cli(None, None)?;
    /// assert!(cli.cli_settings.state.folder.is_dir());
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    ///
    /// Returns an error if the run card fails to load or the session fails to
    /// initialize or save.
    pub fn into_cli(
        self,
        run_card_path: Option<PathBuf>,
        log_file_name: Option<String>,
    ) -> Result<CLIState> {
        let mut cli = get_test_cli(run_card_path, self.path(), log_file_name, false)?;
        cli.workspace = Some(Arc::new(self));
        Ok(cli)
    }
}

impl Drop for TestWorkspaceDir {
    fn drop(&mut self) {
        if !std::thread::panicking() {
            clean_test(&self.path);
        }
    }
}

/// Creates an isolated directory under the test artifacts root. Dropping the
/// directory removes its contents unless `GAMMALOOP_TESTS_NO_CLEAN_STATE` is set.
///
/// ```
/// use gammaloop_integration_tests::unique_test_workspace;
///
/// # fn main() -> color_eyre::Result<()> {
/// let workspace = unique_test_workspace("example")?;
/// std::fs::write(workspace.path().join("result.txt"), "test output")?;
/// # Ok(())
/// # }
/// ```
///
/// # Errors
///
/// Returns an error if the artifacts root or the temporary directory cannot
/// be created.
pub fn unique_test_workspace(prefix: &str) -> Result<TestWorkspaceDir> {
    let base = workspace_root().join(get_tests_workspace_path());
    fs::create_dir_all(&base)?;
    let base = base.canonicalize()?;
    let path = TempDirBuilder::new()
        .prefix(&format!("{prefix}-"))
        .tempdir_in(base)?
        .keep();
    Ok(TestWorkspaceDir { path })
}

pub struct EnvVarGuard {
    key: &'static str,
    previous: Option<OsString>,
}

impl EnvVarGuard {
    pub fn set(key: &'static str, value: &str) -> Self {
        let previous = env::var_os(key);
        unsafe {
            env::set_var(key, value);
        }
        Self { key, previous }
    }
}

impl Drop for EnvVarGuard {
    fn drop(&mut self) {
        match &self.previous {
            Some(value) => unsafe {
                env::set_var(self.key, value);
            },
            None => unsafe {
                env::remove_var(self.key);
            },
        }
    }
}

pub fn new_test_artifact_dir(name: &str) -> Result<PathBuf> {
    let path = get_tests_workspace_path().join(name);
    if path.exists() {
        clean_test(&path);
    }
    std::fs::create_dir_all(&path)?;
    Ok(path)
}

pub fn run_commands(cli: &mut CLIState, commands: &[&str]) -> Result<()> {
    for command in commands {
        cli.run_command(command)?;
    }
    Ok(())
}

pub fn setup_sm_differential_lu_cli(test_name: &str) -> Result<CLIState> {
    let mut cli = get_test_cli(
        None,
        get_tests_workspace_path().join(test_name),
        Some(test_name.to_string()),
        true,
    )?;
    run_commands(
        &mut cli,
        &[
            "import model sm-default",
            r#"set default-runtime kv kinematics.externals='{"type":"constant","data":{"momenta":[[32.0,0.0,0.0,32.0],[32.0,0.0,0.0,-32.0]],"helicities":[1,1]}}'"#,
            "set default-runtime kv subtraction.disable_threshold_subtraction=true",
            "generate xs e+ e- > d d~ g | e- a d g QED^2==4 [{{2}} QCD=0] --numerator-grouping group_identical_graphs_up_to_sign --clear-existing-processes --only-diagrams --filter-selfenergies true --filter-snails true --filter-tadpoles true --n-cut-blobs 1 1 --n-cut-spectators 0 0",
            "generate",
        ],
    )?;
    Ok(cli)
}

pub fn default_xspace_point(cli: &CLIState) -> Result<Vec<f64>> {
    let (process_id, integrand_name) = cli.state.find_integrand_ref(None, None)?;
    let integrand = cli
        .state
        .process_list
        .get_integrand(process_id, &integrand_name)?
        .require_generated()?;
    let n_dim = integrand.get_n_dim();
    let seed = [0.17, 0.31, 0.53, 0.23, 0.41, 0.67];
    Ok((0..n_dim).map(|index| seed[index % seed.len()]).collect())
}

pub fn default_momentum_space_point(cli: &CLIState) -> Result<Vec<f64>> {
    let (process_id, integrand_name) = cli.state.find_integrand_ref(None, None)?;
    let integrand = cli
        .state
        .process_list
        .get_integrand(process_id, &integrand_name)?
        .require_generated()?;
    let n_dim = integrand.get_n_dim();
    let seed = [0.11, -0.07, 0.19, -0.13, 0.05, 0.29];
    Ok((0..n_dim).map(|index| seed[index % seed.len()]).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn run_card_set_commands_reach_the_test_session() -> Result<()> {
        let mut run_history = RunHistory::default();
        run_history.cli_settings.global.n_cores.feyngen = 10;
        for raw in [
            "set global kv global.n_cores.feyngen=1",
            "set default-runtime kv subtraction.disable_threshold_subtraction=true",
        ] {
            run_history
                .commands
                .push(CommandHistory::from_raw_string(raw)?);
        }
        let state_path =
            get_tests_workspace_path().join("run_card_set_commands_reach_the_test_session");

        let cli = build_cli_for_run_history(run_history, &state_path, None, true)?;

        // As when the CLI boots a card, its commands override its settings tables.
        assert_eq!(cli.cli_settings.global.n_cores.feyngen, 1);
        assert!(
            cli.default_runtime_settings
                .subtraction
                .disable_threshold_subtraction
        );
        clean_test(&state_path);
        Ok(())
    }
}
