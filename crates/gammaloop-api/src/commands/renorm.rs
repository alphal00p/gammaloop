//! `gammaloop renorm <plan|drive|worker|merge|report|admission|gate|share|packed> ...`: the order loop of a
//! renormalisation run (crate `gammaloop-renorm`), on one or more nodes.
//!
//! Back-ends: `synthetic` and `forest` (`[backend] name = ...` of the run's
//! configuration).
//!
//! The command passes its arguments to `gammaloop_renorm::cli`; it neither
//! reads nor changes the session's state. The workers that `drive` starts
//! are this binary again (`gammaloop -n renorm worker ...`) unless the run
//! configuration names another worker command.

use clap::Args;
use color_eyre::Report;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

/// Arguments of `renorm`: a subcommand of the order loop and its options.
#[derive(Debug, Args, Serialize, Deserialize, Clone, JsonSchema, PartialEq, Default)]
pub struct Renorm {
    /// Subcommand (`plan`, `drive`, `worker`, `merge`, `report`, `admission`, `gate`, `share`, `packed`) and its options, for example `drive --run RUN --node 0`.
    #[arg(
        value_name = "ARGS",
        num_args = 0..,
        trailing_var_arg = true,
        allow_hyphen_values = true
    )]
    pub args: Vec<String>,
}

impl Renorm {
    /// Runs the subcommand. Outside the interactive session (stdin not a
    /// terminal) the process exits with the subcommand's status: 0
    /// complete, 2 `merge` found damage or differences, 3 stopped by the stop
    /// rule, 4 stopped by name, 1 an error. In the interactive session a
    /// non-zero status is an error naming it.
    ///
    /// `GAMMALOOP_SCHEMA_PATH`, if unset, is set to `<run>/schemas` (for this
    /// process and the workers), so that nothing the command starts writes
    /// outside its run directory.
    pub fn run(&self) -> Result<(), Report> {
        if std::env::var_os("GAMMALOOP_SCHEMA_PATH").is_none() {
            if let Some(run) = self.run_dir() {
                std::env::set_var("GAMMALOOP_SCHEMA_PATH", run.join("schemas"));
            }
        }
        let registry = registry();
        let prefix = ["-n".to_owned(), "renorm".to_owned(), "worker".to_owned()];
        let result = gammaloop_renorm::cli::main_with_prefix(&registry, &prefix, &self.args);
        let interactive = std::io::IsTerminal::is_terminal(&std::io::stdin());
        let (code, msg) = match result {
            Ok(0) => return Ok(()),
            Ok(code) => (
                code,
                format!(
                    "renorm {} ended with status {code}",
                    self.args.first().map(String::as_str).unwrap_or("")
                ),
            ),
            Err(e) => (1, format!("{e:#}")),
        };
        if interactive {
            return Err(Report::msg(msg));
        }
        // renorm reads and writes no session state: exiting here skips
        // nothing of the session's (it is run with -n)
        eprintln!("{msg}");
        std::process::exit(code);
    }

    fn run_dir(&self) -> Option<std::path::PathBuf> {
        let i = self.args.iter().position(|a| a == "--run")?;
        self.args.get(i + 1).map(std::path::PathBuf::from)
    }
}

/// The back-ends `gammaloop renorm` offers: the synthetic one (tests of the
/// machinery) and the forest (`[backend] name = "forest"`, crate
/// `gammaloop-renorm-forest`).
fn registry() -> gammaloop_renorm::backend::Registry {
    let mut r = gammaloop_renorm::backend::Registry::with_builtin();
    r.add(Box::new(gammaloop_renorm_forest::backend::ForestFactory));
    r
}

#[cfg(test)]
mod tests {
    use super::Renorm;
    use crate::commands::Commands;

    #[test]
    fn renorm_passes_its_arguments_through() {
        let c: Commands = "renorm drive --run /tmp/x --node 1".parse().unwrap();
        match c {
            Commands::Renorm(Renorm { args }) => {
                assert_eq!(args, vec!["drive", "--run", "/tmp/x", "--node", "1"])
            }
            other => panic!("expected renorm, got {other:?}"),
        }
    }

    #[test]
    fn renorm_offers_the_synthetic_and_the_forest_back_ends() {
        assert_eq!(super::registry().names(), vec!["synthetic", "forest"]);
    }

    #[test]
    fn renorm_finds_its_run_directory() {
        let r = Renorm {
            args: vec!["drive".into(), "--run".into(), "/x/y".into()],
        };
        assert_eq!(r.run_dir(), Some(std::path::PathBuf::from("/x/y")));
    }
}
