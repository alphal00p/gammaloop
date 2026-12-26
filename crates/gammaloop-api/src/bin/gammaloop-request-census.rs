//! `gammaloop-request-census`: the integral-request census of the BMHV scheme, a COST datum
//! (`gammaloop_api::commands::request_census`).
//!
//! ```text
//! gammaloop-request-census --state DIR --setup "set global file S; import model M; import graphs D -p P -i I"
//!     -p P -i I [--loop-momentum-rule on|off] [--max-split-gammas N] [--separate-term-calls-above-bytes N]
//!     [--alias-loop-coefficients on|off] [--open-slot-threshold N] [--depth-margin N] --out census.jsonl
//! ```
//!
//! The graphs are evaluated in this process through the library, with the UV settings of the same `renormalize`
//! options; one row per graph (the row of the deleted `renormalize --census-file`), the scalar memo emptied before
//! each graph. It never writes a record. `--out` is created new: an existing path in any form (a records file, a
//! link) is refused before anything is loaded. The conventional scheme is refused.
//!
//! Exit 0: one row per graph; 1: a graph without a row (named on stderr); 2: an error (`OutputExists`,
//! `ConventionalRefused`, a setup command that failed, an unknown process): nothing or not every graph evaluated.

use std::path::PathBuf;

use clap::Parser;
use gammaloop_api::commands::renormalize::Renormalize;
use gammaloop_api::commands::request_census::{load_setup, refuse_existing_output, run_census};
use gammaloop_api::state::ProcessRef;

fn on_off(text: &str) -> Result<bool, String> {
    match text {
        "on" => Ok(true),
        "off" => Ok(false),
        _ => Err(format!("'{text}' is neither on nor off")),
    }
}

#[derive(Parser)]
#[command(
    name = "gammaloop-request-census",
    about = "The integral-request census of the BMHV scheme (a cost datum; never a record)"
)]
struct Cli {
    /// The state folder (cleaned; nothing is saved).
    #[arg(long)]
    state: PathBuf,
    /// The `;`-separated commands that set the settings file and import the model and the graphs.
    #[arg(long)]
    setup: String,
    /// The process, as `renormalize -p`.
    #[arg(short = 'p', long = "process")]
    process: Option<ProcessRef>,
    /// The integrand, as `renormalize -i`.
    #[arg(short = 'i', long = "integrand-name")]
    integrand_name: Option<String>,
    #[arg(long = "loop-momentum-rule", value_parser = on_off)]
    loop_momentum_rule: Option<bool>,
    #[arg(long = "max-split-gammas")]
    max_split_gammas: Option<usize>,
    #[arg(long = "separate-term-calls-above-bytes")]
    separate_term_calls_above_bytes: Option<usize>,
    #[arg(long = "alias-loop-coefficients", value_parser = on_off)]
    alias_loop_coefficients: Option<bool>,
    #[arg(long = "open-slot-threshold")]
    open_slot_threshold: Option<usize>,
    #[arg(long = "depth-margin")]
    depth_margin: Option<u32>,
    /// The census file, created new (an existing path is refused).
    #[arg(long)]
    out: PathBuf,
}

fn main() {
    let cli = Cli::parse();
    // before anything is loaded or evaluated: an existing output (a records file included) is refused
    if let Err(error) = refuse_existing_output(&cli.out) {
        eprintln!("gammaloop-request-census: {error:#}");
        std::process::exit(2);
    }
    let options = Renormalize {
        process: cli.process,
        integrand_name: cli.integrand_name,
        loop_momentum_rule: cli.loop_momentum_rule,
        max_split_gammas: cli.max_split_gammas,
        separate_term_calls_above_bytes: cli.separate_term_calls_above_bytes,
        alias_loop_coefficients: cli.alias_loop_coefficients,
        open_slot_threshold: cli.open_slot_threshold,
        depth_margin: cli.depth_margin,
        ..Default::default()
    };
    let summary = load_setup(&cli.state, &cli.setup).and_then(|mut loaded| run_census(&mut loaded, &options, &cli.out));
    match summary {
        Ok(summary) => {
            println!("gammaloop-request-census: {} rows written to {}", summary.rows, cli.out.display());
            for (id, error) in &summary.failed {
                eprintln!("gammaloop-request-census: graph {id}: no row: {error}");
            }
            std::process::exit(if summary.failed.is_empty() { 0 } else { 1 });
        }
        Err(error) => {
            eprintln!("gammaloop-request-census: {error:#}");
            std::process::exit(2);
        }
    }
}
