//! The integral-request census of the BMHV scheme: per graph, the largest order of `epsilon` through which a scalar
//! vacuum integral was requested over the forest and at the root's pairs, and the largest master order the reduction
//! required with its depth beyond the master's leading power, for the comparison of the requested orders of B\*, A
//! and C.
//!
//! A COST datum: it never writes a record and never enters a value or a gate. `renormalize` has no census option (its
//! record writer writes records and their journal, nothing else). The census evaluates the graphs IN-PROCESS through
//! the library with the settings of the same `renormalize` options ([`Renormalize::uv_settings`]), the scalar memo
//! emptied before each graph so that the master orders are the graph's own, and writes its own file, created new
//! (`create_new`: an existing path, a link to one or a records file included, is refused). The conventional scheme
//! is refused (the census counts the BMHV pipeline's requests). The census request of the thread is set behind a
//! drop guard ([`CensusRequest`]): it is off again on every return, an error or a panic included.

use std::fs::OpenOptions;
use std::io::Write as _;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::Path;

use color_eyre::Result;
use eyre::{eyre, WrapErr};
use gammalooprs::graph::Graph;
use gammalooprs::model::Model;
use gammalooprs::uv::evaluation::{
    clear_scalar_integral_memo, evaluate_forest_with_depth, set_integral_request_census, ForestEvaluation,
    ForestRequest, RecordLevel,
};
use gammalooprs::uv::UVgenerationSettings;
use serde_json::{json, Value};

use crate::commands::renormalize::Renormalize;
use crate::state::{CommandHistory, ProcessListExt};
use crate::{LoadedState, StateLoadOption};

/// The census request of this thread (`set_integral_request_census(true)`) for the life of the value: its drop turns
/// it off again, on every return of the census, an error or a panic included.
pub struct CensusRequest(());

impl CensusRequest {
    /// Ask for the integral-request census of every forest evaluation of this thread until the value is dropped.
    pub fn on() -> Self {
        set_integral_request_census(true);
        Self(())
    }
}

impl Drop for CensusRequest {
    fn drop(&mut self) {
        set_integral_request_census(false);
    }
}

/// What a census wrote: the rows (one per graph evaluated) and the graphs without a row (id, the error's message).
#[derive(Debug, Default)]
pub struct CensusSummary {
    pub rows: usize,
    pub failed: Vec<(String, String)>,
}

/// One row of the census: the graph, its scheme, the largest order of `epsilon` through which a scalar integral was
/// requested over the forest and at the root's pairs, and the largest master order required with its depth beyond
/// the master's leading power (`null`: none requested; the scalar memo was emptied before the graph, so these are
/// the graph's own). The row of the deleted `renormalize --census-file`, unchanged.
pub fn census_line(id: &str, settings: &UVgenerationSettings, evaluation: &ForestEvaluation) -> Value {
    let scheme = match settings.lorentz_scheme.direct_option() {
        Some(option) => format!("bmhv_direct {option:?}"),
        None => "bmhv".to_owned(),
    };
    let requests = evaluation.integral_requests.as_ref();
    let master = requests.and_then(|requests| requests.master_order_max);
    json!({
        "id": id,
        "scheme": scheme,
        "census": requests.is_some(),
        "scalar_order_max": requests.and_then(|requests| requests.scalar_order_max()),
        "root_scalar_order_max": requests.and_then(|requests| requests.root_scalar_order_max()),
        "master_order_max": master.map(|(order, _)| order),
        "master_depth_max": master.map(|(_, depth)| depth),
        "scalar_memo": "emptied before the graph",
    })
}

/// Refuse an output path that exists in any form (a file, a directory, a link, a dangling link): `OutputExists`.
pub fn refuse_existing_output(out: &Path) -> Result<()> {
    if std::fs::symlink_metadata(out).is_ok() {
        return Err(eyre!(
            "OutputExists: '{}' exists: the census writes a new file only (never a records file or another output)",
            out.display()
        ));
    }
    Ok(())
}

/// The refusal of the conventional scheme by name (`ConventionalRefused`).
fn conventional_refused() -> eyre::Report {
    eyre!(
        "ConventionalRefused: the census counts the requests of the BMHV pipeline; the settings select the \
         conventional scheme"
    )
}

/// The census of `graphs` under `settings` (the BMHV scheme; the conventional scheme is refused, `ConventionalRefused`)
/// into the NEW file `out` (`create_new`; `OutputExists` when it exists), one row per graph whose evaluation succeeded;
/// a graph whose evaluation fails or panics has no row and is named in the summary.
pub fn write_census(
    out: &Path,
    model: &Model,
    graphs: &[&Graph],
    settings: &UVgenerationSettings,
    depth_margin: u32,
) -> Result<CensusSummary> {
    if settings.lorentz_scheme.is_conventional() {
        return Err(conventional_refused());
    }
    refuse_existing_output(out)?;
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out)
        .wrap_err_with(|| format!("OutputExists: could not create '{}' as a new file", out.display()))?;
    // the request of `renormalize`'s default record level (`elements`)
    let request = ForestRequest {
        records: RecordLevel::Elements,
    };
    let _census = CensusRequest::on();
    let mut summary = CensusSummary::default();
    for graph in graphs {
        let id = graph.name.to_string();
        // the graph's own master orders: no integral served by an earlier graph's memo
        clear_scalar_integral_memo();
        let mut work = (*graph).clone();
        let outcome = catch_unwind(AssertUnwindSafe(|| {
            evaluate_forest_with_depth(&mut work, model, settings, &request, depth_margin)
        }));
        match outcome {
            Ok(Ok(evaluation)) => {
                let line = serde_json::to_string(&census_line(&id, settings, &evaluation))?;
                writeln!(file, "{line}").wrap_err_with(|| format!("could not write '{}'", out.display()))?;
                summary.rows += 1;
            }
            Ok(Err(report)) => summary.failed.push((id, format!("{report:#}"))),
            Err(_) => summary.failed.push((id, "the evaluation panicked".to_owned())),
        }
    }
    file.flush()?;
    Ok(summary)
}

/// A clean state in `state` with the `;`-separated `setup` commands applied (as `gammaloop run -c` reads them: set
/// the settings file, import the model and the graphs). Nothing is saved.
pub fn load_setup(state: &Path, setup: &str) -> Result<LoadedState> {
    let mut loaded = StateLoadOption {
        clean_state: true,
        state_folder: Some(state.to_path_buf()),
        ..Default::default()
    }
    .load()?;
    let commands = crate::command_parser::split_command_list(setup)
        .map_err(|error| eyre!("the setup commands: {error:?}"))?;
    {
        let mut session = loaded.cli_session();
        for command in commands.iter().map(|command| command.trim()).filter(|command| !command.is_empty()) {
            let history =
                CommandHistory::from_raw_string(command).map_err(|error| eyre!("the setup command '{command}': {error}"))?;
            let execution = session
                .execute_command(history)
                .wrap_err_with(|| format!("the setup command '{command}'"))?;
            if execution.flow.is_break() {
                return Err(eyre!("the setup command '{command}' ends the session: not a setup command"));
            }
        }
    }
    Ok(loaded)
}

/// The census of the amplitude graphs of `options`' process and integrand in `loaded`, with the UV settings of the
/// same `renormalize` options, into the new file `out`.
pub fn run_census(loaded: &mut LoadedState, options: &Renormalize, out: &Path) -> Result<CensusSummary> {
    // the conventional scheme refused by its name BEFORE the options are applied: `uv_settings` refuses a BMHV option
    // on the conventional scheme under another name (the first build)
    if loaded.cli_settings.global.generation.uv.lorentz_scheme.is_conventional() {
        return Err(conventional_refused());
    }
    let settings = options.uv_settings(&loaded.cli_settings)?;
    let amplitude = loaded
        .state
        .process_list
        .get_amplitude_mut_ref(options.process.as_ref(), options.integrand_name.as_ref())?;
    let graphs: Vec<&Graph> = amplitude.graphs.iter().map(|term| &term.graph).collect();
    write_census(out, &loaded.state.model, &graphs, &settings, options.depth_margin.unwrap_or(0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use gammalooprs::uv::evaluation::integral_request_census_asked;

    /// The census request is off again after its guard, also when the census ends by a panic.
    #[test]
    fn the_census_request_is_off_after_its_guard() {
        assert!(!integral_request_census_asked());
        let ended = catch_unwind(|| {
            let _census = CensusRequest::on();
            assert!(integral_request_census_asked());
            panic!("an early end of the census");
        });
        assert!(ended.is_err());
        assert!(!integral_request_census_asked(), "the guard turned the request off");
    }

    /// An existing output path in any form is refused before anything is evaluated.
    #[test]
    fn an_existing_output_is_refused() {
        let directory = tempfile::tempdir().unwrap();
        let records = directory.path().join("records.jsonl");
        std::fs::write(&records, "{\"id\":\"g\"}\n").unwrap();
        let refused = refuse_existing_output(&records).unwrap_err();
        assert!(format!("{refused}").starts_with("OutputExists"), "{refused}");
        let dangling = directory.path().join("dangling");
        std::os::unix::fs::symlink(directory.path().join("missing"), &dangling).unwrap();
        assert!(refuse_existing_output(&dangling).is_err(), "a dangling link is refused");
        assert!(refuse_existing_output(&directory.path().join("new.jsonl")).is_ok());
        assert_eq!(std::fs::read_to_string(&records).unwrap(), "{\"id\":\"g\"}\n");
    }
}
