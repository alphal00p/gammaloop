use std::fs::File;
use std::{fs, path::PathBuf};
use symbolica::printer::RenderExt;

use crate::completion::CompletionArgExt;
use crate::state::{ProcessListExt, ProcessRef, State};
use crate::CLISettings;
use clap::Args;
use color_eyre::Result;
use colored::Colorize;
use gammalooprs::model::ModelGammaLoopExt;
use gammalooprs::uv::ApproximationType;
use idenso::{
    coad, cof,
    color::{ColorSimplifySettings, CS},
    color_cas, color_idx, CookMode, CookSettings,
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
use std::io::Write as _;
use symbolica::atom::{Atom, AtomCore, Symbol};
use symbolica::parse;
use tracing::info;

#[cfg_attr(
    feature = "python",
    pyo3::pyclass(from_py_object, unsendable, name = "RenormalizeSettings")
)]
#[derive(Debug, Args, Serialize, Deserialize, Clone, JsonSchema, PartialEq, Default)]
pub struct Renormalize {
    /// Process reference: `#<id>`, `name:<name>`, or `<id>/<name>`
    #[arg(
        short = 'p',
        long = "process",
        value_name = "PROCESS",
        completion_process_selector(crate::completion::SelectorKind::Amplitude)
    )]
    pub process: Option<ProcessRef>,

    /// Rewrite the result into the normalization and symbol conventions used by RQFT comparisons.
    #[arg(short = 'a', long = "align-to-rqft", default_value_t = false)]
    pub align_to_rqft: bool,

    /// Preserve fully qualified Symbolica namespaces in printed expressions.
    #[arg(short = 'f', long = "print-namespaces", default_value_t = false)]
    pub print_namespaces: bool,

    /// The name of the process to inspect
    /// The amplitude name to renormalize
    #[arg(
        short = 'i',
        long = "integrand-name",
        value_name = "NAME",
        completion_integrand_selector(crate::completion::SelectorKind::Amplitude)
    )]
    pub integrand_name: Option<String>,

    /// The directory to store per-graph results in
    #[arg(short = 'o', long, value_hint = clap::ValueHint::FilePath)]
    pub result_path: Option<PathBuf>,
}

/// At most `limit` bytes of a printed result, cut between two characters, and
/// whether something was cut.
fn clip(mut text: String, limit: usize) -> (String, bool) {
    if text.len() <= limit {
        return (text, false);
    }
    text.truncate(text.floor_char_boundary(limit));
    text.push_str("...");
    (text, true)
}

impl Renormalize {
    pub fn run(&self, state: &mut State, global_cli_settings: &CLISettings) -> Result<Vec<Atom>> {
        if let Some(path) = &self.result_path {
            global_cli_settings
                .ensure_write_target_outside_active_state(path, "write renormalization results")?;
        }
        let (process_id, _) =
            state.find_integrand_ref(self.process.as_ref(), self.integrand_name.as_ref())?;
        let amplitude = state
            .process_list
            .get_amplitude_mut_ref(self.process.as_ref(), self.integrand_name.as_ref())?;

        let mut settings = global_cli_settings.global.generation.uv.clone();

        settings.generate_integrated = true;
        let prescription = &mut settings.renormalization_prescription;
        for scheme in [
            &mut prescription.log_divergent,
            &mut prescription.massive_power_divergent,
            &mut prescription.massless_power_divergent,
        ] {
            if *scheme == ApproximationType::MUV {
                *scheme = ApproximationType::PolePart;
            }
        }
        for rule in &mut prescription.overrides {
            if rule.prescription == ApproximationType::MUV {
                rule.prescription = ApproximationType::PolePart;
            }
        }

        let mut renormalization_part: Vec<Atom> = Vec::new();
        let output_dir = if let Some(path) = self.result_path.clone() {
            fs::create_dir_all(&path)?;
            Some(path)
        } else {
            None
        };

        const MAX_PRINT_BYTES: usize = 4000;
        let clip_expr = |expr: &Atom, print_namespaces: bool| -> (String, bool) {
            let expr_str = if print_namespaces {
                format!("{:#}", expr)
            } else {
                format!("{}", expr)
            };
            clip(expr_str, MAX_PRINT_BYTES)
        };

        for (index, graph_term) in amplitude.graphs.iter_mut().enumerate() {
            let part = graph_term.renormalization_part(&state.model, &settings)?;

            let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
            let simplified = part
                .cooked_tensor()?
                .simplify_algebra(&idenso::tensor::AlgebraSettings {
                    color: Some(ColorSimplifySettings::default()),
                    ..Default::default()
                })?
                .contract(idenso::tensor::ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })?
                .to_dots()?;
            let simplified = cooking.uncook(simplified.expression().as_view());
            let mut part = state
                .model
                .apply_parameter_replacement_rules(&state.model.expand_couplings(&simplified))
                .collect_factors();

            if self.align_to_rqft {
                part = (part
                    .replace(color_idx!(2, cof!(3)))
                    .with(Atom::num((1, 2)))
                    .replace(CS.nc)
                    .with(color_cas!(2, coad!(8)))
                    .replace(parse!("UFO::aS"))
                    .with(parse!("gs").pow(2) / (Atom::var(Symbol::PI) * 4))
                    / 8)
                .expand_num()
            }

            let (expr_to_print, clipped) = clip_expr(&part, self.print_namespaces);
            if clipped {
                info!(
                    "Renormalization part for graph '{}' (clipped):\n{}",
                    graph_term.graph.name, expr_to_print
                );
            } else {
                info!(
                    "Renormalization part for graph '{}':\n{}",
                    graph_term.graph.name, expr_to_print
                );
            }
            if let Some(dir) = &output_dir {
                let sanitized_name = graph_term
                    .graph
                    .name
                    .chars()
                    .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
                    .collect::<String>();
                let file_name = format!("{:03}_{}.txt", index + 1, sanitized_name);
                let typst_name = format!("{:03}_{}.typ", index + 1, sanitized_name);
                let mut path = File::create(dir.join(file_name))?;
                write!(path, "{}", part.render().file())?;
                let mut path = File::create(dir.join(typst_name))?;
                write!(
                    path,
                    "$ {} $",
                    part.render().with(&SpensoPrintSettings::typst_options())
                )?;
            }
            renormalization_part.push(part);
        }

        if let Some(dir) = &output_dir {
            info!(
                "Saved renormalization part per graph for process {} in directory: {}",
                state.process_list.processes[process_id]
                    .definition
                    .folder_name
                    .green(),
                dir.display()
            );
        }

        Ok(renormalization_part)
    }
}

#[cfg(test)]
mod tests {
    use super::clip;

    #[test]
    fn clip_cuts_between_characters() {
        // The imaginary unit of a printed result has four bytes.
        for (text, limit, shown, cut) in [
            ("", 0, "", false),
            ("𝑖", 1, "...", true),
            ("2𝑖", 1, "2...", true),
            ("2𝑖", 4, "2...", true),
            ("2𝑖", 5, "2𝑖", false),
        ] {
            assert_eq!(
                clip(text.to_owned(), limit),
                (shown.to_owned(), cut),
                "{text} at {limit}"
            );
        }
    }
}
