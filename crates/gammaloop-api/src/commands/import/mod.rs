use std::{
    env, fs,
    path::{Path, PathBuf},
    sync::Arc,
};

use clap::Subcommand;
use feynkit_graph::FeynmanDiagram;
use gammalooprs::feyngen::feynkit::FeynmanDiagramGammaLoopExt;
use gammalooprs::graph::{Graph, GraphFileDigest};
use model::ImportModel;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use tracing::info;

use crate::{
    completion::CompletionArgExt,
    state::{ProcessRef, State},
    CLISettings,
};
use color_eyre::Result;
use eyre::{eyre, Context};

#[derive(Subcommand, Debug, Serialize, Deserialize, Clone, JsonSchema, PartialEq)]
pub enum Import {
    /// Load a UFO model and make it the active model for subsequent generation.
    Model(ImportModel),
    /// Load serialized graph data into a new or existing process.
    Graphs {
        // #[arg(short = 'p')]
        /// Graph file to load, resolved against the active state root and current directory.
        #[arg(value_hint = clap::ValueHint::FilePath)]
        path: PathBuf,

        /// Process reference: `#<id>`, `name:<name>`, or `<id>/<name>`
        #[arg(
            short = 'p',
            long = "process",
            value_name = "PROCESS",
            completion_process_selector(crate::completion::SelectorKind::Any)
        )]
        process: Option<ProcessRef>,

        /// Name assigned to the imported integrand.
        #[arg(short = 'i', completion_disable_special_value())]
        integrand_name: Option<String>,

        /// Replace an existing process or integrand with the same target name.
        #[arg(short = 'o', default_value_t = false, conflicts_with = "append")]
        overwrite: bool,

        /// Append imported graphs to the selected target instead of replacing it.
        #[arg(short = 'a', default_value_t = false, conflicts_with = "overwrite")]
        append: bool,
    },
}

pub mod model;

impl Import {
    pub fn run(self, state: &mut State, cli_settings: &CLISettings) -> Result<()> {
        match self {
            Import::Graphs {
                path,
                process,
                integrand_name,
                overwrite,
                append,
            } => {
                let resolved_path =
                    Self::resolve_graph_import_path(&path, &cli_settings.state.folder)?;
                let default_process_name = resolved_path
                    .file_stem()
                    .ok_or_else(|| {
                        eyre!(
                            "Could not derive a process name from graph path '{}'",
                            resolved_path.display()
                        )
                    })?
                    .to_string_lossy()
                    .into_owned();
                let (process_name, process_id) = match process {
                    Some(ProcessRef::Id(id)) => (None, Some(id)),
                    Some(ProcessRef::Name(name)) => (Some(name), None),
                    Some(ProcessRef::Unqualified(value)) => {
                        let name_match = state
                            .process_list
                            .processes
                            .iter()
                            .position(|p| p.definition.folder_name == value);
                        if let Ok(id) = value.parse::<usize>() {
                            if name_match.is_some() {
                                return Err(eyre!(
                                    "Ambiguous process reference '{}'. Use '#{}' or 'name:{}' to disambiguate.",
                                    value,
                                    id,
                                    value
                                ));
                            }
                            (None, Some(id))
                        } else {
                            (Some(value), None)
                        }
                    }
                    None => (Some(default_process_name), None),
                };

                info!(
                    "Loading graphs from '{}'",
                    Self::display_graph_import_path(&resolved_path).display()
                );
                let graphs = Self::load_graphs(&resolved_path, &state.model)?;
                state.import_graphs(
                    graphs,
                    process_name,
                    process_id,
                    integrand_name,
                    overwrite,
                    append,
                )
            }
            Import::Model(im) => im.run(state),
        }
    }

    /// The graphs of a graph file, or of every `.dot` file of a directory in sorted file-name order: FeynKit
    /// DOT sets (a file that names a `model_fingerprint`) through `FeynmanDiagram::from_dot_set` and
    /// `to_gamma_loop_graph`, finalized runtime DOT otherwise. This is the reader of `import graphs`.
    ///
    /// ```no_run
    /// use gammaloop_api::commands::import::Import;
    ///
    /// let model = gammalooprs::model::Model::from_json(&std::fs::read_to_string("model.json")?)?;
    /// let graphs = Import::load_graphs(std::path::Path::new("dots/"), &model)?;
    /// println!("{} graphs", graphs.len());
    /// # Ok::<(), color_eyre::Report>(())
    /// ```
    pub fn load_graphs(path: &Path, model: &gammalooprs::model::Model) -> Result<Vec<Graph>> {
        if path.is_dir() {
            let mut files = fs::read_dir(path)
                .with_context(|| format!("Could not read graph directory '{}'.", path.display()))?
                .filter_map(|entry| entry.ok().map(|entry| entry.path()))
                .filter(|path| path.extension().is_some_and(|extension| extension == "dot"))
                .collect::<Vec<_>>();
            files.sort();
            if files.is_empty() {
                return Err(eyre!(
                    "No .dot files found in directory: {}",
                    path.display()
                ));
            }
            let shared_model = Arc::new(model.clone());
            return files
                .iter()
                .map(|path| Self::load_graph_file(path, model, Some(&shared_model)))
                .collect::<Result<Vec<_>>>()
                .map(|sets| sets.into_iter().flatten().collect());
        }
        Self::load_graph_file(path, model, None)
    }

    fn load_graph_file(
        path: &Path,
        model: &gammalooprs::model::Model,
        shared_model: Option<&Arc<gammalooprs::model::Model>>,
    ) -> Result<Vec<Graph>> {
        let input = fs::read_to_string(path)
            .with_context(|| format!("Could not read graph file '{}'.", path.display()))?;
        let mut graphs = Self::graphs_of_text(&input, path, model, shared_model)?;
        // The digest of the bytes that were parsed here: the file can change after this.
        let digest = GraphFileDigest::of(input.as_bytes());
        for graph in &mut graphs {
            graph.file_digest = digest.clone();
        }
        Ok(graphs)
    }

    /// The graphs of the text `input`; `path` is for the messages only.
    fn graphs_of_text(
        input: &str,
        path: &Path,
        model: &gammalooprs::model::Model,
        shared_model: Option<&Arc<gammalooprs::model::Model>>,
    ) -> Result<Vec<Graph>> {
        if !input.contains("model_fingerprint") {
            return Graph::from_finalized_runtime_string(input, model).with_context(|| {
                format!(
                    "Could not import finalized runtime graphs from '{}'.",
                    path.display()
                )
            });
        }

        let model_arc = shared_model
            .cloned()
            .unwrap_or_else(|| Arc::new(model.clone()));
        let diagrams = FeynmanDiagram::from_dot_set(model_arc, input).with_context(|| {
            format!(
                "Could not import canonical FeynKit diagrams from '{}'.",
                path.display()
            )
        })?;
        if diagrams.is_empty() {
            return Err(eyre!(
                "No canonical FeynKit diagrams found in '{}'.",
                path.display()
            ));
        }
        diagrams
            .iter()
            .map(|diagram| diagram.to_gamma_loop_graph(None, true).map_err(Into::into))
            .collect()
    }

    fn resolve_graph_import_path(path: &Path, state_folder: &Path) -> Result<PathBuf> {
        let cwd = env::current_dir().wrap_err(
            "Failed to query the current working directory while resolving graph import path",
        )?;

        if path.is_absolute() {
            let normalized = Self::normalize_path_lexically(path);
            return normalized
                .exists()
                .then_some(normalized)
                .ok_or_else(|| eyre!("Graph file '{}' does not exist.", path.display()));
        }

        let state_root = state_folder.parent().unwrap_or(state_folder);
        let state_root_candidate;
        let absolute_state_root = Self::normalize_path_lexically(if state_root.is_absolute() {
            state_root
        } else {
            state_root_candidate = cwd.join(state_root);
            &state_root_candidate
        });
        let state_candidate = Self::normalize_path_lexically(&absolute_state_root.join(path));
        if state_candidate.exists() {
            return Ok(state_candidate);
        }

        let cwd_candidate = Self::normalize_path_lexically(&cwd.join(path));
        if cwd_candidate.exists() {
            return Ok(cwd_candidate);
        }

        Err(eyre!(
            "Could not find graph file '{}'. Tried '{}' (active state root) and '{}' (current working directory).",
            path.display(),
            state_candidate.display(),
            cwd_candidate.display()
        ))
    }

    fn display_graph_import_path(path: &Path) -> PathBuf {
        path.canonicalize()
            .unwrap_or_else(|_| Self::normalize_path_lexically(path))
    }

    fn normalize_path_lexically(path: &Path) -> PathBuf {
        use std::path::Component;

        let mut normalized = PathBuf::new();
        for component in path.components() {
            match component {
                Component::CurDir => {}
                Component::ParentDir => {
                    if normalized.components().next_back().is_some_and(|last| {
                        !matches!(last, Component::RootDir | Component::Prefix(_))
                    }) {
                        normalized.pop();
                    } else if !path.is_absolute() {
                        normalized.push(component.as_os_str());
                    }
                }
                Component::Normal(part) => normalized.push(part),
                Component::RootDir | Component::Prefix(_) => {
                    normalized.push(component.as_os_str());
                }
            }
        }
        normalized
    }
}

#[cfg(test)]
mod tests {
    use feynkit_generator::{GenerationOptions, Process};

    use super::*;

    #[test]
    fn imports_canonical_feynkit_dot_sets_with_typed_cuts() -> Result<()> {
        let model = gammalooprs::model::Model::from_json(include_str!(
            "../../../../../assets/models/json/scalars/scalars_2p_3p.json"
        ))?;
        let generated = Process::new(["scalar_1"], ["scalar_1", "scalar_1"])
            .generate_cross_section(
                Arc::new(model.clone()),
                &GenerationOptions::default()
                    .with_loop_count(1, 1)?
                    .threads(1)
                    .max_vertices(4),
            )?;
        assert!(!generated.diagrams.is_empty());
        let dot = generated
            .diagrams
            .iter()
            .map(FeynmanDiagram::to_dot)
            .collect::<Result<Vec<_>, _>>()?
            .join("\n");
        let directory = tempfile::tempdir()?;
        let path = directory.path().join("canonical.dot");
        fs::write(&path, dot)?;

        let imported = Import::load_graph_file(&path, &model, None)?;

        assert_eq!(imported.len(), generated.diagrams.len());
        assert!(imported
            .iter()
            .all(|graph| !graph.finalized_cuts.is_empty()));
        Ok(())
    }
}
