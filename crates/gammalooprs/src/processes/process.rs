use ahash::HashSet;
use linnet::half_edge::involution::Flow;
use linnet::half_edge::involution::HedgePair;
use linnet::half_edge::involution::Orientation;
use rayon::ThreadPool;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use tracing::warn;
// use bincode::{Decode, Encode};
use bincode_trait_derive::{Decode, Encode};
use color_eyre::{Help, Result};
use itertools::Itertools;
use serde::{Deserialize, Serialize};
use std::fmt;
use tracing::debug;

use crate::graph::edge::PossibleParticle;
use crate::processes::DotExportSettings;

use crate::integrands::process::ProcessIntegrand;
use crate::processes::StandaloneExportSettings;
use crate::settings::runtime::LockedRuntimeSettings;
use crate::settings::{GlobalSettings, RuntimeSettings};
use crate::uv::export::{UVForestExportSettings, sanitize_file_component};
use crate::{GammaLoopContext, GammaLoopContextContainer};
use eyre::{Context, eyre};
use feynkit_generator::{
    GenerationType, Grouping, Loops, Naming, NumeratorOptions, Process as GenerationProcess,
    Request, Selection,
};

use crate::graph::Graph;
use crate::model::Model;
use crate::settings::global::GenerationSettings;

use super::{
    Amplitude, CrossSection, GeneratedGraphReport, GenerationProcessKind, GenerationProgressPhase,
    NamedGraphGenerationReport, generation_progress,
};

const SETTINGS_HISTORY_TOML: &str = "settings_history.toml";

pub struct ResolvedIntegrandRef<'a> {
    pub canonical_name: String,
    pub integrand: Option<&'a ProcessIntegrand>,
}

impl<'a> ResolvedIntegrandRef<'a> {
    pub fn get_settings(&self) -> Option<&'a RuntimeSettings> {
        self.integrand.map(ProcessIntegrand::get_settings)
    }

    pub fn require_generated(&self) -> Result<&'a ProcessIntegrand> {
        self.integrand.ok_or_else(|| {
            eyre!(
                "Integrand {} has not yet been generated, but exists",
                self.canonical_name
            )
        })
    }
}

fn create_overwriting_file(path: &Path, file_kind: &str) -> Result<File> {
    if path.exists() {
        if path.is_dir() {
            fs::remove_dir_all(path).with_context(|| {
                format!(
                    "Trying to remove existing directory before exporting {file_kind} {}",
                    path.display()
                )
            })?;
        } else {
            fs::remove_file(path).with_context(|| {
                format!(
                    "Trying to remove existing file before exporting {file_kind} {}",
                    path.display()
                )
            })?;
        }
    }

    File::create(path).with_context(|| {
        format!(
            "Trying to create file to export {file_kind} {}",
            path.display()
        )
    })
}

pub(crate) fn saved_child_dirs(
    root: &Path,
    expected_binary: &str,
    kind: &str,
) -> Result<Vec<PathBuf>> {
    let mut saved_dirs = Vec::new();

    for entry in fs::read_dir(root).with_context(|| format!("Error reading {}", root.display()))? {
        let Ok(entry) = entry else {
            debug!("Error reading entry");
            continue;
        };
        if !entry.file_type()?.is_dir() {
            continue;
        }

        let path = entry.path();
        if !path.join(expected_binary).is_file() {
            debug!(
                "Skipping helper directory {} while loading {}s because '{}' is missing",
                path.display(),
                kind,
                expected_binary
            );
            continue;
        }

        saved_dirs.push(path);
    }

    saved_dirs.sort();
    Ok(saved_dirs)
}

// Version 4 removes the execution-only class policy from the persisted Request.
// Version 5 adds amplitude left/right symmetrization to the persisted Request.
const PROCESS_DEFINITION_MAGIC: &[u8] = b"GLPROC\x05\0";

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize, bincode::Encode, bincode::Decode)]
pub struct ProcessDefinition {
    pub request: Request,
    pub numerators: NumeratorOptions,
    pub selection: Selection,
    pub grouping: Grouping,
    pub folder_name: String,
    pub process_id: usize,
}

impl fmt::Display for ProcessDefinition {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "Process #{}: '{}'\nGeneration type: {}\nInitial: {:?}\nFinal: {:?}\nLoops: {:?}\nRestrictions: {:?}\nOrders: {:?}\nTopology: {:?}\nCuts: {:?}\nSymmetrization: {:?}\nNumerators: {:?}\nSelection: {:?}\nGrouping: {:?}",
            self.process_id,
            self.folder_name,
            self.request.kind(),
            self.request.process().incoming(),
            self.request.process().outgoing_alternatives(),
            self.request.loops(),
            self.request.restrictions(),
            self.request.orders(),
            self.request.topology(),
            self.request.cuts(),
            self.request.symmetrization(),
            self.numerators,
            self.selection,
            self.grouping
        )
    }
}

impl ProcessDefinition {
    /// Persisted phase settings for an explicit physical request. Runtime controls stay separate.
    pub fn new(request: Request) -> Self {
        Self {
            request,
            numerators: NumeratorOptions::default().with_naming(Naming::named()),
            selection: Selection::default(),
            grouping: Grouping::None,
            folder_name: "undefined_process".into(),
            process_id: 0,
        }
    }

    fn load(path: &Path, context: GammaLoopContextContainer) -> Result<Self> {
        let binary = fs::read(path.join("def.bin"))
            .with_context(|| format!("Error reading def.bin in {}", path.display()))?;
        let payload = binary.strip_prefix(PROCESS_DEFINITION_MAGIC).ok_or_else(|| eyre!(
            "The process saved in {} uses an unsupported generation definition; regenerate it",
            path.display()))?;
        let (definition, consumed): (Self, _) =
            bincode::decode_from_slice_with_context(payload, bincode::config::standard(), context)
                .context("Error decoding process definition")?;
        if consumed != payload.len() {
            return Err(eyre!("Trailing data in saved process definition"));
        }
        definition
            .request
            .validate_in(context.model)
            .with_context(|| {
                format!(
                    "The process saved in {} has invalid generation settings; regenerate it",
                    path.display()
                )
            })?;
        Ok(definition)
    }

    fn save(&self, path: &Path) -> Result<()> {
        let mut binary = PROCESS_DEFINITION_MAGIC.to_vec();
        binary.extend(bincode::encode_to_vec(self, bincode::config::standard())?);
        fs::write(path.join("def.bin"), binary)?;
        Ok(())
    }

    pub(crate) fn covariant_cut_states(&self, model: &Model) -> Result<Vec<Vec<i64>>> {
        self.request.validate_in(model)?;
        Ok(self
            .request
            .process()
            .covariant_cut_states(model, self.request.kind())?)
    }

    pub(crate) fn covariant_cut_representatives(&self, model: &Model) -> BTreeMap<isize, isize> {
        self.request
            .process()
            .covariant_cut_representatives(model, self.request.kind())
            .expect("process selectors were validated against the graph model")
            .into_iter()
            .map(|(member, physical)| (member as isize, physical as isize))
            .collect()
    }

    pub fn may_filter_covariant_partners(&self, model: &Model) -> bool {
        !self.covariant_cut_representatives(model).is_empty()
            && (self.request.may_filter_covariant_partners()
                || self.selection != Selection::default())
    }

    // Best attempt at creating what process definition matches the given graphs
    pub fn from_graph_list(
        graphs: &[Graph],
        generation_type: GenerationType,
        model: &Model,
    ) -> Result<Self> {
        Self::infer_graph_process(
            graphs
                .iter()
                .map(|graph| (graph, graph.finalized_cuts.as_slice())),
            generation_type,
            model,
        )
    }

    /// Infer from the runtime cut owner after finalized inventories are consumed.
    #[cfg(test)]
    pub(crate) fn from_cross_section_graphs(
        graphs: &[super::CrossSectionGraph],
        model: &Model,
    ) -> Result<Self> {
        Self::infer_graph_process(
            graphs
                .iter()
                .map(|graph| (&graph.graph, graph.cuts.raw.as_slice())),
            GenerationType::CrossSection,
            model,
        )
    }

    fn infer_graph_process<'a>(
        graphs: impl IntoIterator<Item = (&'a Graph, &'a [crate::graph::FinalizedCut])>,
        generation_type: GenerationType,
        model: &Model,
    ) -> Result<Self> {
        let graphs = graphs.into_iter().collect::<Vec<_>>();
        let mut initial_pdgs = HashSet::default();

        for &(g, _) in &graphs {
            let mut initial_pdgs_of_graph = vec![];
            match generation_type {
                GenerationType::Amplitude => {
                    for (pair, _, edge) in g.iter_edges() {
                        if matches!(
                            pair,
                            HedgePair::Unpaired {
                                hedge: _,
                                flow: Flow::Sink
                            }
                        ) {
                            if let PossibleParticle::Particle(particle) = &edge.data.particle {
                                initial_pdgs_of_graph
                                    .push(model.particle_by_id(*particle)?.pdg_code);
                            } else {
                                debug!("Edge without particle data in initial state");
                            }
                        }
                    }
                }
                GenerationType::CrossSection => {
                    for (_, _, edge) in g.iter_edges_of(&g.initial_state_cut) {
                        if let PossibleParticle::Particle(particle) = &edge.data.particle {
                            initial_pdgs_of_graph.push(model.particle_by_id(*particle)?.pdg_code);
                        } else {
                            debug!("Edge without particle data in initial state");
                        }
                    }
                }
            }

            initial_pdgs_of_graph.sort();
            initial_pdgs.insert(initial_pdgs_of_graph);
        }

        if initial_pdgs.len() > 1 {
            return Err(eyre!(
                "Cannot infer a process from graphs with different initial states. Supply --process-spec when importing these graphs."
            ));
        }
        let initial_pdgs = initial_pdgs.into_iter().next().unwrap_or_default();

        let mut final_states = HashSet::default();
        match generation_type {
            GenerationType::Amplitude => {
                for &(g, _) in &graphs {
                    let mut final_pdgs_of_graph = vec![];
                    for (pair, _, edge) in g.iter_edges() {
                        if matches!(
                            pair,
                            HedgePair::Unpaired {
                                hedge: _,
                                flow: Flow::Source
                            }
                        ) {
                            if let PossibleParticle::Particle(particle) = &edge.data.particle {
                                final_pdgs_of_graph.push(model.particle_by_id(*particle)?.pdg_code);
                            } else {
                                debug!("Edge without particle data in final state");
                            }
                        }
                    }
                    final_pdgs_of_graph.sort();
                    final_states.insert(final_pdgs_of_graph);
                }
            }
            GenerationType::CrossSection => {
                for &(g, cuts) in &graphs {
                    for finalized in cuts {
                        let mut final_pdgs_of_cut = vec![];
                        for (orientaion, edge) in finalized.cut.iter_edges(&g.underlying) {
                            if let PossibleParticle::Particle(particle) = &edge.data.particle {
                                if orientaion == Orientation::Reversed {
                                    final_pdgs_of_cut.push(
                                        model
                                            .particle_by_id(
                                                model.particle_by_id(*particle)?.antiparticle,
                                            )?
                                            .pdg_code,
                                    );
                                } else {
                                    final_pdgs_of_cut
                                        .push(model.particle_by_id(*particle)?.pdg_code);
                                }
                            } else {
                                debug!("Edge without particle data in final state");
                            }
                        }
                        final_pdgs_of_cut.sort();
                        final_states.insert(final_pdgs_of_cut);
                    }
                }
            }
        }

        let final_pdgs_lists = final_states.into_iter().sorted().collect_vec();
        let mut min_loop_count = if graphs.is_empty() { 0 } else { usize::MAX };
        let mut max_loop_count = 0usize;

        for &(g, _) in &graphs {
            // don't know how the looop count is really intended, for now it doesn't matter I think
            let lc = g.underlying.cyclotomatic_number(&g.full_filter());
            if lc < min_loop_count {
                min_loop_count = lc;
            }
            if lc > max_loop_count {
                max_loop_count = lc;
            }
        }

        if generation_type == GenerationType::Amplitude && final_pdgs_lists.len() > 1 {
            return Err(feynkit_generator::ProcessError::MultipleAmplitudeFinalStates.into());
        }
        let first_final = final_pdgs_lists.first().cloned().unwrap_or_default();
        let process = match generation_type {
            GenerationType::Amplitude => GenerationProcess::new(initial_pdgs, first_final),
            GenerationType::CrossSection => GenerationProcess::new(initial_pdgs, first_final)
                .with_final_state_alternatives(final_pdgs_lists)
                .map_err(|error| eyre!(error))?,
        };

        let request = match generation_type {
            GenerationType::Amplitude => {
                Request::amplitude(process, Loops::total(min_loop_count..=max_loop_count))
            }
            GenerationType::CrossSection => {
                Request::cross_section(process, Loops::forward(min_loop_count..=max_loop_count))
            }
        };
        Ok(Self::new(request))
    }
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct Process {
    pub definition: ProcessDefinition,
    pub settings_history: Option<GlobalSettings>,
    pub collection: ProcessCollection,
}

impl Process {
    pub fn warm_up(&mut self, model: &Model) -> Result<()> {
        self.collection.warm_up(model)
    }

    /// Whether a generated integrand of this process may depend on the
    /// numeric model values used at generation, so that changing them
    /// requires regeneration. Generation with
    /// `generation.threshold_subtraction.check_esurface_at_generation`
    /// classifies threshold existence with the model masses and omits the
    /// counterterms proven absent, which warm-up cannot restore. A generated
    /// process without recorded generation settings is treated as dependent.
    pub fn generation_depends_on_model_values(&self) -> bool {
        let generated = match &self.collection {
            ProcessCollection::Amplitudes(amplitudes) => amplitudes
                .values()
                .any(|amplitude| amplitude.integrand.is_some()),
            ProcessCollection::CrossSections(cross_sections) => cross_sections
                .values()
                .any(|cross_section| cross_section.integrand.is_some()),
        };
        generated
            && self.settings_history.as_ref().is_none_or(|settings| {
                settings
                    .generation
                    .threshold_subtraction
                    .check_esurface_at_generation
            })
    }
    pub fn preprocess(
        &mut self,
        model: &Model,
        settings: &GlobalSettings,
        locked_runtime_settings: &LockedRuntimeSettings,
        thread_pool: &ThreadPool,
    ) -> Result<Vec<GeneratedGraphReport>> {
        settings
            .generation
            .validate_for_process(self.definition.request.kind())?;
        settings
            .generation
            .validate_for_grouping(&self.definition.grouping)?;
        let reports = self.collection.preprocess(
            model,
            &self.definition,
            &settings.generation,
            locked_runtime_settings,
            thread_pool,
        )?;
        self.settings_history = Some(settings.clone());
        Ok(self.attach_process_id(reports))
    }

    fn attach_process_id(
        &self,
        reports: Vec<NamedGraphGenerationReport>,
    ) -> Vec<GeneratedGraphReport> {
        reports
            .into_iter()
            .map(|report| GeneratedGraphReport {
                process_id: self.definition.process_id,
                integrand_name: report.integrand_name,
                graph_name: report.graph_name,
                stats: report.stats,
            })
            .collect()
    }
}

impl Process {
    fn load_settings_history(path: &Path) -> Result<Option<GlobalSettings>> {
        let path = path.join(SETTINGS_HISTORY_TOML);
        let source = match fs::read_to_string(&path) {
            Ok(source) => source,
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(error) => {
                return Err(error).with_context(|| {
                    format!("Error reading process settings history {}", path.display())
                });
            }
        };
        toml::from_str(&source)
            .map(Some)
            .with_context(|| format!("Error parsing process settings history {}", path.display()))
    }

    pub(crate) fn load_amplitude(
        path: impl AsRef<Path>,
        context: GammaLoopContextContainer,
        selected_integrands: Option<&BTreeSet<String>>,
    ) -> Result<Self> {
        let definition = ProcessDefinition::load(path.as_ref(), context)?;
        let mut collection = ProcessCollection::new_amplitude();
        for path in saved_child_dirs(path.as_ref(), "amp.bin", "amplitude")? {
            if selected_integrands.is_some_and(|selected| {
                path.file_name()
                    .and_then(|name| name.to_str())
                    .is_none_or(|name| !selected.contains(name))
            }) {
                continue;
            }
            debug!("loading amplitude at {}", path.display());
            let amp = Amplitude::load(path, context).context("Error loading amplitude")?;

            collection.add_amplitude(amp);
        }

        Ok(Self {
            definition,
            collection,
            settings_history: Self::load_settings_history(path.as_ref())?,
        })
    }

    pub(crate) fn load_cross_section(
        path: impl AsRef<Path>,
        context: GammaLoopContextContainer,
        selected_integrands: Option<&BTreeSet<String>>,
    ) -> Result<Self> {
        let definition = ProcessDefinition::load(path.as_ref(), context)?;
        let mut collection = ProcessCollection::new_cross_section();
        for path in saved_child_dirs(path.as_ref(), "cs.bin", "cross section")? {
            if selected_integrands.is_some_and(|selected| {
                path.file_name()
                    .and_then(|name| name.to_str())
                    .is_none_or(|name| !selected.contains(name))
            }) {
                continue;
            }
            debug!("loading cross section at {}", path.display());
            let cs = CrossSection::load(path, context).context("Error loading cross section")?;

            collection.add_cross_section(cs);
        }

        Ok(Self {
            definition,
            collection,
            settings_history: Self::load_settings_history(path.as_ref())?,
        })
    }

    pub fn save(&mut self, path: impl AsRef<Path>, override_existing: bool) -> Result<()> {
        match &mut self.collection {
            ProcessCollection::Amplitudes(a) => {
                let p = path.as_ref().join("amplitudes");
                fs::create_dir_all(&p)?;
                let p = p.join(PathBuf::from(self.definition.folder_name.clone()));

                let r = fs::create_dir_all(&p).with_context(|| {
                    format!(
                        "Trying to create directory to export amplitude dot {}",
                        p.display()
                    )
                });
                if override_existing {
                    r?;
                }

                self.definition.save(&p)?;

                if let Some(settings) = &self.settings_history {
                    fs::write(
                        p.join(SETTINGS_HISTORY_TOML),
                        toml::to_string_pretty(settings)?,
                    )?;
                }

                for amp in a.values_mut() {
                    amp.save(&p, override_existing)?;
                }
            }
            ProcessCollection::CrossSections(cs) => {
                let p = path.as_ref().join("cross_sections");
                fs::create_dir_all(&p)?;
                let p = p.join(PathBuf::from(self.definition.folder_name.clone()));

                let r = fs::create_dir_all(&p).with_context(|| {
                    format!(
                        "Trying to create directory to save cross section dot {}",
                        p.display()
                    )
                });

                if override_existing {
                    r?;
                }

                self.definition.save(&p)?;

                if let Some(settings) = &self.settings_history {
                    fs::write(
                        p.join(SETTINGS_HISTORY_TOML),
                        toml::to_string_pretty(settings)?,
                    )?;
                }

                for cs in cs.values_mut() {
                    cs.save(&p, override_existing)?;
                }
            }
        }

        Ok(())
    }

    pub fn compile(
        &mut self,
        path: impl AsRef<Path>,
        override_existing: bool,
        integrand_name: Option<String>,
        thread_pool: &ThreadPool,
    ) -> Result<Vec<GeneratedGraphReport>> {
        match &mut self.collection {
            ProcessCollection::Amplitudes(a) => {
                let p = path.as_ref().join("amplitudes");
                fs::create_dir_all(&p)?;
                let p = p.join(PathBuf::from(self.definition.folder_name.clone()));

                let r = fs::create_dir_all(&p).with_context(|| {
                    format!(
                        "Trying to create directory to export amplitude dot {}",
                        p.display()
                    )
                });
                if override_existing {
                    r?;
                }

                let mut reports = Vec::new();
                for amp in a.values_mut() {
                    if let Some(int_name) = integrand_name.clone()
                        && amp.name != int_name
                    {
                        continue;
                    }

                    reports.extend(amp.compile(&p, override_existing, thread_pool)?);
                }
                Ok(self.attach_process_id(reports))
            }
            ProcessCollection::CrossSections(cs) => {
                let p = path.as_ref().join("cross_sections");
                fs::create_dir_all(&p)?;
                let p = p.join(PathBuf::from(self.definition.folder_name.clone()));

                let r = fs::create_dir_all(&p).with_context(|| {
                    format!(
                        "Trying to create directory to export cross section dot {}",
                        p.display()
                    )
                });
                if override_existing {
                    r?;
                }

                let mut reports = Vec::new();
                for cs in cs.values_mut() {
                    if let Some(int_name) = integrand_name.clone()
                        && cs.name != int_name
                    {
                        continue;
                    }

                    reports.extend(cs.compile(&p, override_existing, thread_pool)?);
                }
                Ok(self.attach_process_id(reports))
            }
        }
    }

    pub fn activate_loaded_integrand_backends(
        &mut self,
        allow_symjit_fallback: bool,
    ) -> Result<()> {
        match &mut self.collection {
            ProcessCollection::Amplitudes(amplitudes) => {
                for (integrand_name, amplitude) in amplitudes.iter_mut() {
                    if let Some(integrand) = amplitude.integrand.as_mut()
                        && let Some(reason) =
                            integrand.activate_runtime_backends_after_load(allow_symjit_fallback)?
                    {
                        warn!(
                            "Falling back to symjit for integrand '{}' in process #{} ({}) after external compiled evaluator loading failed: {}",
                            integrand_name,
                            self.definition.process_id,
                            self.definition.folder_name,
                            reason
                        );
                    }
                }
            }
            ProcessCollection::CrossSections(cross_sections) => {
                for (integrand_name, cross_section) in cross_sections.iter_mut() {
                    if let Some(integrand) = cross_section.integrand.as_mut()
                        && let Some(reason) =
                            integrand.activate_runtime_backends_after_load(allow_symjit_fallback)?
                    {
                        warn!(
                            "Falling back to symjit for integrand '{}' in process #{} ({}) after external compiled evaluator loading failed: {}",
                            integrand_name,
                            self.definition.process_id,
                            self.definition.folder_name,
                            reason
                        );
                    }
                }
            }
        }

        Ok(())
    }

    pub fn get_integrand(
        &self,
        integrand_name: impl AsRef<str>,
    ) -> Result<ResolvedIntegrandRef<'_>> {
        self.collection.get_integrand(integrand_name)
    }

    pub fn get_integrand_names(&self) -> Vec<&str> {
        self.collection.get_integrand_names()
    }

    pub fn get_integrand_mut(
        &mut self,
        integrand_name: impl AsRef<str>,
    ) -> Result<&mut ProcessIntegrand> {
        self.collection.get_integrand_mut(integrand_name)
    }

    pub(crate) fn export_standalone(
        &self,
        path: impl AsRef<Path>,
        settings: &StandaloneExportSettings,
    ) -> Result<()> {
        match &self.collection {
            ProcessCollection::Amplitudes(a) => {
                let p = path.as_ref().join("amplitudes");
                let path = p.join(PathBuf::from(self.definition.folder_name.clone()));
                fs::create_dir_all(&path)?;
                for amp in a.values() {
                    // Create a folder for each amplitude
                    let amp_path = path.join(&amp.name);
                    fs::create_dir_all(&amp_path).with_context(|| {
                        format!(
                            "Trying to create directory for amplitude {}",
                            amp_path.display()
                        )
                    })?;

                    amp.export_standalone(&amp_path, settings)?;
                }
            }
            ProcessCollection::CrossSections(cs) => {
                let p = path.as_ref().join("cross_sections");
                let path = p.join(PathBuf::from(self.definition.folder_name.clone()));
                fs::create_dir_all(&path)?;
                for cs in cs.values() {
                    // Create a folder for each cross section
                    let cs_path = path.join(&cs.name);
                    fs::create_dir_all(&cs_path).with_context(|| {
                        format!(
                            "Trying to create directory for cross section {}",
                            cs_path.display()
                        )
                    })?;

                    cs.export_standalone(&cs_path, settings)?;
                }
            }
        }
        Ok(())
    }

    pub(crate) fn export_dot(
        &self,
        path: impl AsRef<Path>,
        settings: &DotExportSettings,
    ) -> Result<()> {
        use std::io::{BufWriter, Write};

        let mut export_cache = crate::graph::parse::GraphDotExportCache::default();
        match &self.collection {
            ProcessCollection::Amplitudes(a) => {
                let p = path.as_ref().join("amplitudes");
                let path = p.join(PathBuf::from(self.definition.folder_name.clone()));
                fs::create_dir_all(&path)?;
                for (amp_name, amp) in a {
                    // Create a folder for each amplitude
                    let amp_path = path.join(&amp.name);
                    fs::create_dir_all(&amp_path).with_context(|| {
                        format!(
                            "Trying to create directory for amplitude {}",
                            amp_path.display()
                        )
                    })?;

                    if settings.combine_diagrams {
                        // Save all graphs combined in one file
                        let output_path = amp_path.join(format!("{}_graphs.dot", amp_name.clone()));
                        let mut dot = BufWriter::new(create_overwriting_file(
                            &output_path,
                            "amplitude graph",
                        )?);
                        for graph in amp.graphs.iter() {
                            graph.graph.dot_serialize_io_with_cache(
                                &mut dot,
                                settings,
                                &mut export_cache,
                            )?;
                        }
                        dot.flush()?;
                    } else {
                        // Save each graph in its own file
                        for graph in amp.graphs.iter() {
                            let output_path = amp_path.join(format!("{}.dot", graph.graph.name));
                            let mut dot = BufWriter::new(create_overwriting_file(
                                &output_path,
                                "amplitude graph",
                            )?);
                            graph.graph.dot_serialize_io_with_cache(
                                &mut dot,
                                settings,
                                &mut export_cache,
                            )?;
                            dot.flush()?;
                        }
                    }
                }
            }
            ProcessCollection::CrossSections(cs) => {
                let p = path.as_ref().join("cross_sections");
                let path = p.join(PathBuf::from(self.definition.folder_name.clone()));
                fs::create_dir_all(&path)?;
                for (xs_name, cs) in cs {
                    // Create a folder for each cross section
                    let cs_path = path.join(&cs.name);
                    fs::create_dir_all(&cs_path).with_context(|| {
                        format!(
                            "Trying to create directory for cross section {}",
                            cs_path.display()
                        )
                    })?;

                    if settings.combine_diagrams {
                        // Save all graphs combined in one file
                        let output_path = cs_path.join(format!("{}_graphs.dot", xs_name.clone()));
                        let mut dot = BufWriter::new(create_overwriting_file(
                            &output_path,
                            "cross section graph",
                        )?);
                        for graph in cs.supergraphs.iter() {
                            graph.write_dot_with_cache(&mut dot, settings, &mut export_cache)?;
                        }
                        dot.flush()?;
                    } else {
                        // Save each supergraph in its own file
                        for graph in cs.supergraphs.iter() {
                            let output_path = cs_path.join(format!("{}.dot", graph.graph.name));
                            let mut dot = BufWriter::new(create_overwriting_file(
                                &output_path,
                                "cross section graph",
                            )?);
                            graph.write_dot_with_cache(&mut dot, settings, &mut export_cache)?;
                            dot.flush()?;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    pub(crate) fn export_uv_forests(
        &self,
        model: &Model,
        path: impl AsRef<Path>,
        integrand_name: &str,
        graph_ids: &[usize],
        settings: &UVForestExportSettings,
    ) -> Result<()> {
        let resolved = self.get_integrand(integrand_name)?;
        resolved.require_generated()?;
        let integrand_path = match &self.collection {
            ProcessCollection::Amplitudes(_) => path
                .as_ref()
                .join("amplitudes")
                .join(PathBuf::from(self.definition.folder_name.clone()))
                .join(&resolved.canonical_name),
            ProcessCollection::CrossSections(_) => path
                .as_ref()
                .join("cross_sections")
                .join(PathBuf::from(self.definition.folder_name.clone()))
                .join(&resolved.canonical_name),
        };
        fs::create_dir_all(&integrand_path).with_context(|| {
            format!(
                "Trying to create directory for UV forest export {}",
                integrand_path.display()
            )
        })?;

        for &graph_id in graph_ids {
            let export = self.export_uv_forest_graph(model, integrand_name, graph_id, settings)?;
            let graph_name = sanitize_file_component(&export.graph_name);
            let forest_path = integrand_path.join(format!("{graph_name}.forest.dot"));
            let mut forest_file = create_overwriting_file(&forest_path, "UV forest")?;
            forest_file.write_all(export.forest_dot.as_bytes())?;

            for term in export.node_terms {
                let node_dir = integrand_path
                    .join(format!("{graph_name}_nodes"))
                    .join(format!("forest_{:03}", term.forest_index));
                fs::create_dir_all(&node_dir).with_context(|| {
                    format!(
                        "Trying to create directory for UV forest node graph {}",
                        node_dir.display()
                    )
                })?;
                let mut dot = create_overwriting_file(
                    &node_dir.join(term.file_name()),
                    "UV forest node graph",
                )?;
                dot.write_all(term.dot.as_bytes())?;
            }
        }

        Ok(())
    }

    pub fn from_graph_list(
        process_name: String,
        integrand_name: String,
        graphs: Vec<Graph>,
        generation_type: GenerationType,
        definition: Option<ProcessDefinition>,
        sub_classes: Option<Vec<Vec<String>>>,
        model: &Model,
    ) -> Result<Self> {
        let mut proc_definition = match definition {
            Some(definition) => definition,
            None => ProcessDefinition::from_graph_list(&graphs, generation_type, model)?,
        };
        if proc_definition.request.kind() != generation_type {
            return Err(eyre!(
                "The process request and graph collection have different generation kinds"
            ));
        }
        proc_definition.folder_name = process_name;
        match generation_type {
            GenerationType::Amplitude => {
                let mut collection: ProcessCollection = ProcessCollection::new_amplitude();

                if let Some(_sub_classes) = sub_classes {
                    todo!("implement seperation of processes into user defined sub classes");
                } else {
                    collection.add_amplitude(Amplitude::from_graph_list(integrand_name, graphs)?);

                    Ok(Self {
                        settings_history: None,
                        definition: proc_definition,
                        collection,
                    })
                }
            }
            GenerationType::CrossSection => {
                let mut collection: ProcessCollection = ProcessCollection::new_cross_section();

                if let Some(_sub_classes) = sub_classes {
                    todo!("implement seperation of processes into user defined sub classes");
                } else {
                    collection
                        .add_cross_section(CrossSection::from_graph_list(integrand_name, graphs)?);
                    Ok(Self {
                        settings_history: None,
                        definition: proc_definition,
                        collection,
                    })
                }
            }
        }
    }

    pub fn generate_integrands(
        &mut self,
        model: &Model,
        global_settings: &GlobalSettings,
        runtime_default: LockedRuntimeSettings,
        thread_pool: &ThreadPool,
    ) -> Result<Vec<GeneratedGraphReport>> {
        global_settings
            .generation
            .validate_for_process(self.definition.request.kind())?;
        global_settings
            .generation
            .validate_for_grouping(&self.definition.grouping)?;
        let reports = self.collection.generate_integrands(
            model,
            &self.definition,
            global_settings,
            runtime_default,
            thread_pool,
        )?;
        Ok(self.attach_process_id(reports))
    }
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub enum ProcessCollection {
    Amplitudes(BTreeMap<String, Amplitude>),
    CrossSections(BTreeMap<String, CrossSection>),
}

impl ProcessCollection {
    fn new_amplitude() -> Self {
        Self::Amplitudes(BTreeMap::new())
    }

    pub fn get_integrand_names(&self) -> Vec<&str> {
        match self {
            Self::Amplitudes(amplitudes) => amplitudes.keys().map(|a| a.as_str()).collect(),
            Self::CrossSections(cross_sections) => {
                cross_sections.keys().map(|a| a.as_str()).collect()
            }
        }
    }

    fn get_integrand(&self, name: impl AsRef<str>) -> Result<ResolvedIntegrandRef<'_>> {
        let canonical_name = self.find_integrand(Some(name.as_ref().to_string()))?;
        let integrand = match self {
            Self::Amplitudes(amplitudes) => amplitudes
                .get(&canonical_name)
                .expect("resolved amplitude name must exist")
                .integrand
                .as_ref(),
            Self::CrossSections(cross_sections) => cross_sections
                .get(&canonical_name)
                .expect("resolved cross section name must exist")
                .integrand
                .as_ref(),
        };

        Ok(ResolvedIntegrandRef {
            canonical_name,
            integrand,
        })
    }

    pub fn find_integrand(&self, name: Option<String>) -> Result<String> {
        let all_integrand_names = self.get_integrand_names();

        let integrand_name = if let Some(name) = name {
            if !all_integrand_names.contains(&name.as_str()) {
                return Err(color_eyre::eyre::eyre!(
                    "No integrand named '{}' in process, Available integrands: {:?}",
                    name,
                    all_integrand_names
                ));
            }
            name
        } else {
            if all_integrand_names.len() != 1 {
                return Err(color_eyre::eyre::eyre!(
                    "Multiple integrands in process,Please specify one of: {:?}",
                    all_integrand_names
                ));
            }
            all_integrand_names[0].to_string()
        };

        Ok(integrand_name)
    }

    fn get_integrand_mut(&mut self, name: impl AsRef<str>) -> Result<&mut ProcessIntegrand> {
        let res = match self {
            Self::Amplitudes(amplitudes) => {
                if amplitudes.contains_key(name.as_ref()) {
                    Ok(amplitudes
                        .get_mut(name.as_ref())
                        .unwrap()
                        .integrand
                        .as_mut())
                } else {
                    let names = amplitudes.keys().map(|a| a.as_str()).collect::<Vec<_>>();

                    Err(eyre!("Integrand {} does not exist", name.as_ref()))
                        .suggestion(format!("Available amplitude names: {}", names.join(", ")))
                }
            }
            Self::CrossSections(cross_sections) => {
                if cross_sections.contains_key(name.as_ref()) {
                    Ok(cross_sections
                        .get_mut(name.as_ref())
                        .unwrap()
                        .integrand
                        .as_mut())
                } else {
                    let names = cross_sections
                        .keys()
                        .map(|a| a.as_str())
                        .collect::<Vec<_>>();

                    Err(eyre!("Integrand {} does not exist", name.as_ref())).suggestion(format!(
                        "Available cross section names: {}",
                        names.join(", ")
                    ))
                }
            }
        }?;

        match res {
            Some(integrand) => Ok(integrand),
            None => Err(eyre!(
                "Integrand {} has not yet been generated, but exists",
                name.as_ref()
            )),
        }
    }

    fn new_cross_section() -> Self {
        Self::CrossSections(BTreeMap::new())
    }
    pub fn remove_integrand(&mut self, integrand_name: &str) -> Result<()> {
        match self {
            Self::Amplitudes(amplitudes) => {
                amplitudes
                    .remove(integrand_name)
                    .ok_or(eyre!("No amplitude named {}", integrand_name))?;
            }
            Self::CrossSections(cross_sections) => {
                cross_sections
                    .remove(integrand_name)
                    .ok_or(eyre!("No cross section named {}", integrand_name))?;
            }
        }
        Ok(())
    }

    pub fn add_amplitude(&mut self, amplitude: Amplitude) {
        match self {
            Self::Amplitudes(amplitudes) => amplitudes.insert(amplitude.name.clone(), amplitude),
            _ => panic!("Cannot add amplitude to a cross section collection"),
        };
    }

    pub fn add_cross_section(&mut self, cross_section: CrossSection) {
        match self {
            Self::CrossSections(cross_sections) => {
                cross_sections.insert(cross_section.name.clone(), cross_section);
            }
            _ => panic!("Cannot add cross section to an amplitude collection"),
        }
    }

    fn preprocess(
        &mut self,
        model: &Model,
        process_definition: &ProcessDefinition,
        settings: &GenerationSettings,
        locked_runtime_settings: &LockedRuntimeSettings,
        thread_pool: &ThreadPool,
    ) -> Result<Vec<NamedGraphGenerationReport>> {
        match self {
            Self::Amplitudes(amplitudes) => {
                let mut reports = Vec::new();
                for amplitude in amplitudes.values_mut() {
                    generation_progress::begin_phase(
                        GenerationProgressPhase::GraphPreprocessing,
                        GenerationProcessKind::Amplitude,
                        &process_definition.folder_name,
                        &amplitude.name,
                        amplitude.graphs.len(),
                        None,
                    );
                    reports.extend(amplitude.preprocess(
                        model,
                        settings,
                        locked_runtime_settings,
                        thread_pool,
                    )?);
                }
                Ok(reports)
            }
            Self::CrossSections(cross_sections) => {
                let mut reports = Vec::new();
                for cross_section in cross_sections.values_mut() {
                    reports.extend(cross_section.preprocess(
                        model,
                        process_definition,
                        settings,
                        *locked_runtime_settings,
                        thread_pool,
                    )?);
                }
                Ok(reports)
            }
        }
    }

    pub fn warm_up(&mut self, model: &Model) -> Result<()> {
        match self {
            Self::Amplitudes(amplitudes) => {
                for amplitude in amplitudes.values_mut() {
                    amplitude.warm_up(model)?;
                }
            }
            Self::CrossSections(cross_sections) => {
                for cross_section in cross_sections.values_mut() {
                    cross_section.warm_up(model)?;
                }
            }
        }
        Ok(())
    }

    fn generate_integrands(
        &mut self,
        model: &Model,
        process_definition: &ProcessDefinition,
        global_settings: &GlobalSettings,
        runtime_default: LockedRuntimeSettings,
        thread_pool: &ThreadPool,
    ) -> Result<Vec<NamedGraphGenerationReport>> {
        match self {
            Self::Amplitudes(amplitudes) => {
                let mut reports = Vec::new();
                for amplitude in amplitudes.values_mut() {
                    reports.extend(amplitude.build_integrand(
                        model,
                        &process_definition.folder_name,
                        global_settings,
                        runtime_default,
                        thread_pool,
                    )?);
                }
                Ok(reports)
            }
            Self::CrossSections(cross_sections) => {
                let mut reports = Vec::new();
                for cross_section in cross_sections.values_mut() {
                    reports.extend(cross_section.build_integrand(
                        model,
                        process_definition,
                        global_settings,
                        runtime_default,
                        thread_pool,
                    )?);
                }
                Ok(reports)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::path::PathBuf;
    use std::sync::Arc;
    use std::time::{SystemTime, UNIX_EPOCH};

    use super::ProcessDefinition;
    use crate::GammaLoopContextContainer;
    use crate::graph::Graph;
    use crate::graph::edge::PossibleParticle;
    use crate::initialisation;
    use crate::model::Model;
    use crate::utils::load_generic_model;
    use color_eyre::Result;
    use feynkit_generator::{GenerationType, ParticleSelector};
    use symbolica::atom::{Atom, AtomCore};

    fn fresh_temp_dir(name: &str) -> PathBuf {
        let unique = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = std::env::temp_dir().join(format!(
            "gammalooprs-{name}-{}-{unique}",
            std::process::id()
        ));
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn saved_child_dirs_skip_cross_section_compile_artifact_folders() {
        let temp = fresh_temp_dir("saved-child-dirs");
        let saved_dir = temp.join("NLO");
        let compiled_dir = temp.join("cs_NLO");

        fs::create_dir_all(&saved_dir).unwrap();
        fs::write(saved_dir.join("cs.bin"), []).unwrap();
        fs::create_dir_all(compiled_dir.join("integrand").join("GL08")).unwrap();

        let dirs = super::saved_child_dirs(&temp, "cs.bin", "cross section").unwrap();

        assert_eq!(dirs, vec![saved_dir]);
        fs::remove_dir_all(temp).unwrap();
    }

    /// Cross sections saved with final-state symmetrization divided identical-beam graphs by the
    /// beam permutations, and generation now rejects the option: loading them must fail too.
    #[test]
    fn saved_cross_sections_with_final_state_symmetrization_are_rejected() {
        use super::{Process, ProcessDefinition};
        use feynkit_generator::{Loops, Process as GenerationProcess, Request, Symmetrize};

        crate::initialisation::test_initialise().unwrap();
        let model = Arc::new(load_generic_model("sm"));
        let mut symbols = Vec::new();
        symbolica::state::State::export(&mut symbols).unwrap();
        let state_map =
            symbolica::state::State::import(&mut std::io::Cursor::new(symbols), None).unwrap();
        let context = GammaLoopContextContainer {
            model: &model,
            state_map: &state_map,
        };
        let temp = fresh_temp_dir("final-state-symmetrized-definition");
        let save = |generation_type| {
            let process = GenerationProcess::new(Vec::<i64>::new(), Vec::<i64>::new());
            let request = match generation_type {
                GenerationType::Amplitude => Request::amplitude(process, Loops::total(0..=0)),
                GenerationType::CrossSection => {
                    Request::cross_section(process, Loops::forward(0..=0))
                }
            }
            .with_symmetrize(Symmetrize::FINAL);
            ProcessDefinition::new(request).save(&temp).unwrap();
        };
        save(GenerationType::Amplitude);
        assert!(Process::load_amplitude(&temp, context, None).is_ok());
        save(GenerationType::CrossSection);
        let Err(error) = Process::load_cross_section(&temp, context, None) else {
            panic!("a final-state symmetrized cross section loaded");
        };
        let error = format!("{error:?}");
        assert!(error.contains("regenerate it"), "{error}");
        assert!(
            error.contains("symmetrize_final does not apply to cross sections"),
            "{error}"
        );
        // Legacy positional definitions and the v2 to v4 Request layouts must not reach
        // bincode/model decoding. Keep the invalid payload intact on rejection.
        for bytes in [
            vec![0_u8; 128],
            [b"GLPROC\x02\0".as_slice(), &[0xff; 128]].concat(),
            [b"GLPROC\x03\0".as_slice(), &[0xff; 128]].concat(),
            [b"GLPROC\x04\0".as_slice(), &[0xff; 128]].concat(),
        ] {
            fs::write(temp.join("def.bin"), &bytes).unwrap();
            let error = format!("{:?}", ProcessDefinition::load(&temp, context).unwrap_err());
            assert!(
                error.contains("unsupported generation definition"),
                "{error}"
            );
            assert!(error.contains("regenerate it"), "{error}");
            assert_eq!(fs::read(temp.join("def.bin")).unwrap(), bytes);
        }
        fs::remove_dir_all(temp).unwrap();
    }

    #[test]
    fn graph_process_inference_rejects_different_initial_states() -> Result<()> {
        initialisation::test_initialise()?;
        let model = Model::from_json(include_str!(
            "../../../../assets/models/json/scalars/scalars_2p_3p.json"
        ))?;
        let mut graphs = Graph::from_dot(
            include_str!("../../../../tests/resources/graphs/mass_approach_scalar_self_energy.dot"),
            &model,
        )?;
        let definition =
            ProcessDefinition::from_graph_list(&graphs, GenerationType::CrossSection, &model)?;
        assert_eq!(
            definition.request.process().incoming(),
            &[ParticleSelector::Pdg(1001)]
        );

        let graph = &mut graphs[1];
        let (_, incoming, _) = graph
            .iter_edges_of(&graph.initial_state_cut)
            .next()
            .unwrap();
        let replacement = model.particle_id_by_pdg(1002)?;
        assert_ne!(graph.underlying[incoming].particle(), replacement);
        graph.underlying[incoming].particle = PossibleParticle::Particle(replacement);
        let error =
            ProcessDefinition::from_graph_list(&graphs, GenerationType::CrossSection, &model)
                .unwrap_err();
        assert!(error.to_string().contains("different initial states"));
        assert!(error.to_string().contains("--process-spec"));
        Ok(())
    }

    #[test]
    fn computed_uv_forest_process_export_uses_stored_sources_in_all_routes()
    -> color_eyre::Result<()> {
        use crate::graph::{Graph, GroupId};
        use crate::initialisation::test_initialise;
        use crate::model::Model;
        use crate::processes::{
            GraphGroupSelectionSpec, Process, ProcessCollection, ProcessDefinition, ProcessList,
        };
        use crate::settings::{GlobalSettings, RuntimeSettings};
        use crate::uv::UVOrchestrator;
        use crate::uv::export::UVForestExportSettings;
        use crate::uv::settings::FinalIntegrandDimension;
        use std::collections::{BTreeMap, BTreeSet};

        test_initialise()?;
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
        let runtime = RuntimeSettings::default();
        let directory = fresh_temp_dir("computed-uv-process-export");
        for (kind, folder, source, model) in [
            (
                GenerationType::Amplitude,
                "amplitudes",
                include_str!(concat!(
                    env!("CARGO_MANIFEST_DIR"),
                    "/../../tests/resources/graphs/scalar_bubble.dot"
                )),
                load_generic_model("scalars"),
            ),
            (
                GenerationType::CrossSection,
                "cross_sections",
                include_str!(concat!(
                    env!("CARGO_MANIFEST_DIR"),
                    "/../../tests/resources/graphs/mass_approach_scalar_self_energy.dot"
                )),
                Model::from_json(include_str!(
                    "../../../../assets/models/json/scalars/scalars_2p_3p.json"
                ))?,
            ),
        ] {
            for orchestrator in [UVOrchestrator::LegacyDagForest, UVOrchestrator::HedgePoset] {
                for (mode, explicit_sum, projected) in [
                    ("direct_keyed", false, false),
                    ("direct_summed", true, false),
                    ("projected_summed", true, true),
                ] {
                    // Keep the fixture's physical graph and all default subtraction
                    // terms; only the three requested CFF/UV routes differ.
                    let mut graphs = Graph::from_dot(source, &model)?;
                    let exercise_selection = kind == GenerationType::CrossSection
                        && orchestrator == UVOrchestrator::HedgePoset
                        && mode == "direct_keyed";
                    if !exercise_selection {
                        graphs.truncate(1);
                    }
                    let mut graph_name = graphs[0].name.clone();
                    let definition = ProcessDefinition::from_graph_list(&graphs, kind, &model)?;
                    let process = Process::from_graph_list(
                        "export_fixture".into(),
                        "default".into(),
                        graphs,
                        kind,
                        Some(definition),
                        None,
                        &model,
                    )?;
                    let mut processes = ProcessList {
                        processes: vec![process],
                    };
                    let mut settings = GlobalSettings::default();
                    settings.generation.uv.orchestrator = orchestrator;
                    settings.generation.explicit_orientation_sum_only = explicit_sum;
                    settings
                        .generation
                        .uv
                        .local_uv_cts_from_expanded_4d_integrands = projected;
                    assert_eq!(
                        settings.generation.uv.final_integrand,
                        FinalIntegrandDimension::ThreeD
                    );
                    assert!(settings.generation.uv.subtract_uv);
                    assert!(settings.generation.uv.generate_integrated);
                    assert!(settings.generation.uv.softct);
                    assert!(settings.generation.threshold_subtraction.enable_thresholds);
                    assert!(!settings.generation.evaluator.store_atom);
                    processes.preprocess(&model, &settings, &(&runtime).into(), &pool)?;
                    processes.generate_integrands(&model, &settings, (&runtime).into(), &pool)?;
                    // Record both physical cut inventories before selection, so
                    // removal/reindexing cannot silently redefine the expected output.
                    let expected_by_graph: Vec<Vec<BTreeSet<String>>> = match processes.processes[0]
                        .get_integrand("default")?
                        .require_generated()?
                    {
                        crate::integrands::process::ProcessIntegrand::Amplitude(_) => {
                            vec![vec![["all_none".to_string()].into_iter().collect()]]
                        }
                        crate::integrands::process::ProcessIntegrand::CrossSection(integrand) => {
                            integrand
                                .data
                                .graph_terms
                                .iter()
                                .map(|term| {
                                    term.cut_group_data
                                        .cut_groups
                                        .iter()
                                        .map(|cuts| {
                                            crate::graph::cuts::ResidueSelector {
                                                lu: Some(
                                                    cuts.lu_cut_selection(&term.graph, &term.cuts),
                                                ),
                                                left_th_cut: None,
                                                right_th_cut: None,
                                            }
                                            .generate_allowed_keys()
                                            .into_iter()
                                            .map(|key| {
                                                format!("lu_cut_{}", key.lu_cut_order.unwrap())
                                            })
                                            .collect()
                                        })
                                        .collect()
                                })
                                .collect()
                        }
                    };
                    assert!(!expected_by_graph.is_empty());
                    let case_dir = directory.join(format!("{folder}-{orchestrator}-{mode}"));
                    let source_expression =
                        |graph: &Graph,
                         source: &three_dimensional_reps::GeneratedThreeDExpression<
                            crate::cff::esurface::Esurface,
                            crate::cff::hsurface::Hsurface,
                        >|
                         -> eyre::Result<Atom> {
                            let expressions = graph
                                .cff_from_production_expression(
                                    source,
                                    &crate::graph::cuts::CutSet::empty(graph.n_hedges()),
                                    &crate::settings::global::OrientationPattern::default(),
                                )?
                                .expression_with_selectors();
                            Ok(expressions
                                .iter()
                                .fold(Atom::Zero, |sum, (_, atom)| sum + atom))
                        };
                    let mut production_expression: Option<Atom> = None;
                    let mut expected_exported_expressions: Option<BTreeMap<(usize, String), Atom>> =
                        None;
                    for phase in ["generated", "loaded", "selected"] {
                        if phase == "selected" {
                            if !exercise_selection {
                                continue;
                            }
                            // Exercise the same persistent selection owner as the CLI,
                            // after save/load, removing graph 0 and compacting graph 1.
                            let ProcessCollection::CrossSections(cross_sections) =
                                &mut processes.processes[0].collection
                            else {
                                unreachable!();
                            };
                            let cross_section = cross_sections.get_mut("default").unwrap();
                            let retained = &cross_section.supergraphs[1];
                            let removed_name = graph_name.clone();
                            graph_name = retained.graph.name.clone();
                            assert_ne!(graph_name, removed_name);
                            let expected_cuts = retained
                                .cuts
                                .iter()
                                .map(|cut| cut.cut.clone())
                                .collect::<BTreeSet<_>>();
                            let expected_numerator = retained
                                .graph
                                .production_numerator_atom_for_full_3d_expression();
                            expected_exported_expressions = None;
                            production_expression = Some(source_expression(
                                &retained.graph,
                                &retained.derived_data.expressions
                                    [&three_dimensional_reps::generation::RepresentationMode::Cff],
                            )?);
                            let plan = cross_section.plan_graph_group_selection(
                                &GraphGroupSelectionSpec::from_master_graph_names(vec![
                                    graph_name.clone(),
                                ]),
                                &model,
                            )?;
                            assert_eq!(plan.retained_group_ids(), &[GroupId(1)]);
                            assert_eq!(plan.new_group_id_for_old(GroupId(1)), Some(GroupId(0)));
                            assert_eq!(plan.report().removed_graphs, vec![removed_name.clone()]);
                            cross_section.apply_graph_group_selection(&plan)?;
                            let retained = &cross_section.supergraphs[0];
                            assert!(
                                (retained
                                    .graph
                                    .production_numerator_atom_for_full_3d_expression()
                                    - expected_numerator)
                                    .collect_factors()
                                    .is_zero(),
                                "persistent selection changed the retained physical numerator"
                            );
                            assert!(
                                processes.processes[0]
                                    .get_integrand("default")?
                                    .require_generated()
                                    .is_err()
                            );
                            // Match normal regeneration: preprocess the retained source
                            // and then rebuild the runtime integrand with identical settings.
                            processes.preprocess(&model, &settings, &(&runtime).into(), &pool)?;
                            processes.generate_integrands(
                                &model,
                                &settings,
                                (&runtime).into(),
                                &pool,
                            )?;
                            assert_eq!(
                                processes.processes[0]
                                    .get_integrand("default")?
                                    .require_generated()?
                                    .graph_name_by_id(1),
                                None,
                            );
                            let crate::integrands::process::ProcessIntegrand::CrossSection(
                                integrand,
                            ) = processes.processes[0]
                                .get_integrand("default")?
                                .require_generated()?
                            else {
                                unreachable!();
                            };
                            let term = &integrand.data.graph_terms[0];
                            assert_eq!(
                                term.cuts
                                    .iter()
                                    .map(|cut| cut.cut.clone())
                                    .collect::<BTreeSet<_>>(),
                                expected_cuts,
                                "selection/regeneration changed the retained physical cuts"
                            );
                        }
                        let expected_residues =
                            &expected_by_graph[usize::from(phase == "selected")];
                        assert!(!expected_residues.is_empty());
                        let process = &processes.processes[0];
                        let (source_graph, production) = match &process.collection {
                            ProcessCollection::Amplitudes(amplitudes) => {
                                let graph = &amplitudes["default"].graphs[0];
                                (
                                    &graph.graph,
                                    &graph.derived_data.representations[&three_dimensional_reps::generation::RepresentationMode::Cff].expression,
                                )
                            }
                            ProcessCollection::CrossSections(cross_sections) => {
                                let graph = &cross_sections["default"].supergraphs[0];
                                (
                                    &graph.graph,
                                    &graph.derived_data.expressions[&three_dimensional_reps::generation::RepresentationMode::Cff],
                                )
                            }
                        };
                        assert_eq!(source_graph.name, graph_name);
                        assert_eq!(
                            process
                                .get_integrand("default")?
                                .require_generated()?
                                .graph_name_by_id(0),
                            Some(graph_name.as_str())
                        );
                        assert!(!production.expression.orientations.is_empty());
                        // Persistence retains the complete consumed expression, including
                        // surface references, energy factors, and convention prefactors;
                        // transient degree reports and internal cache/tree layout do not
                        // affect this contract.
                        // Selection/regeneration must also retain the old graph 1 source.
                        let expression = source_expression(source_graph, production)?;
                        if let Some(expected) = &production_expression {
                            assert!(
                                (&expression - expected).expand().together().is_zero(),
                                "stored production CFF changed after {phase}"
                            );
                        } else {
                            production_expression = Some(expression);
                        }
                        let export_dir = case_dir.join(phase);
                        processes.export_uv_forests(
                            &model,
                            &export_dir,
                            0,
                            "default",
                            &[0],
                            &UVForestExportSettings { computed: true },
                        )?;
                        let graph_dir = export_dir
                            .join("processes")
                            .join(folder)
                            .join("export_fixture/default");
                        assert!(graph_dir.join(format!("{graph_name}.forest.dot")).is_file());
                        assert_eq!(
                            fs::read_dir(&graph_dir)?
                                .map(|entry| entry
                                    .map(|entry| entry.file_name().to_string_lossy().into_owned()))
                                .collect::<std::io::Result<Vec<_>>>()?
                                .into_iter()
                                .filter(|name| name.ends_with(".forest.dot"))
                                .collect::<BTreeSet<_>>(),
                            BTreeSet::from([format!("{graph_name}.forest.dot")]),
                            "computed export retained a removed graph",
                        );
                        let mut exported_expressions = BTreeMap::<(usize, String), Atom>::new();
                        let mut forest_indices = BTreeSet::new();
                        for forest in fs::read_dir(graph_dir.join(format!("{graph_name}_nodes")))? {
                            let forest = forest?;
                            let forest_index = forest
                                .file_name()
                                .to_string_lossy()
                                .strip_prefix("forest_")
                                .unwrap()
                                .parse::<usize>()?;
                            assert!(forest_indices.insert(forest_index));
                            let expected = &expected_residues[forest_index];
                            let mut actual = BTreeSet::new();
                            for node in fs::read_dir(forest.path())? {
                                let node = node?;
                                let file = node.file_name();
                                let file = file.to_string_lossy();
                                let residue = expected
                                    .iter()
                                    .find(|residue| file.ends_with(&format!("_{residue}.dot")))
                                    .expect(
                                        "exported residue must belong to this complete physical cut",
                                    );
                                actual.insert(residue.clone());
                                let node_dot = fs::read_to_string(node.path())?;
                                assert!(node_dot.contains("forest_residue_index"));
                                for exported in Graph::from_dot(&node_dot, &model)? {
                                    *exported_expressions
                                        .entry((forest_index, residue.clone()))
                                        .or_insert(Atom::Zero) +=
                                        feynkit_graph::NumeratorInterface::export(
                                            &exported.global_prefactor.num,
                                        )
                                        .0;
                                }
                            }
                            assert_eq!(&actual, expected, "a physical cut lost a residue order");
                        }
                        assert_eq!(
                            forest_indices,
                            (0..expected_residues.len()).collect::<BTreeSet<_>>()
                        );
                        assert!(
                            exported_expressions
                                .values()
                                .any(|expression| !expression.is_zero()),
                            "{folder}/{orchestrator}/{mode}: the computed export has no nonzero value"
                        );
                        // Persistence preserves complete exported values for every
                        // physical cut and residue, independently of how terms are
                        // grouped into nodes or numbered in the forest traversal.
                        if let Some(expected) = &expected_exported_expressions {
                            assert_eq!(
                                exported_expressions.keys().collect::<BTreeSet<_>>(),
                                expected.keys().collect::<BTreeSet<_>>()
                            );
                            for (key, expression) in &exported_expressions {
                                assert!(
                                    (expression.collect_factors()
                                        - expected[key].collect_factors())
                                    .collect_factors()
                                    .is_zero(),
                                    "{folder}/{orchestrator}/{mode}: exported residue {key:?} changed after {phase}"
                                );
                            }
                        } else {
                            expected_exported_expressions = Some(exported_expressions);
                        }
                        if phase == "generated" {
                            let saved = case_dir.join("saved");
                            processes.processes[0].save(&saved, true)?;
                            let mut symbols = Vec::new();
                            symbolica::state::State::export(&mut symbols)?;
                            let state_map = symbolica::state::State::import(
                                &mut std::io::Cursor::new(symbols),
                                None,
                            )?;
                            let context = GammaLoopContextContainer {
                                model: &Arc::new(model.clone()),
                                state_map: &state_map,
                            };
                            let path = saved.join(folder).join("export_fixture");
                            processes.processes[0] = match kind {
                                GenerationType::Amplitude => {
                                    Process::load_amplitude(path, context, None)?
                                }
                                GenerationType::CrossSection => {
                                    Process::load_cross_section(path, context, None)?
                                }
                            };
                        }
                    }
                    // The public lookup must reject an ID/source mismatch rather
                    // than pairing a runtime graph with a different stored CFF.
                    let source_graph = match &mut processes.processes[0].collection {
                        ProcessCollection::Amplitudes(amplitudes) => {
                            &mut amplitudes.get_mut("default").unwrap().graphs[0].graph
                        }
                        ProcessCollection::CrossSections(cross_sections) => {
                            &mut cross_sections.get_mut("default").unwrap().supergraphs[0].graph
                        }
                    };
                    source_graph.name.push_str("_mismatch");
                    let error = processes
                        .export_uv_forests(
                            &model,
                            case_dir.join("mismatch"),
                            0,
                            "default",
                            &[0],
                            &UVForestExportSettings { computed: true },
                        )
                        .unwrap_err();
                    assert!(format!("{error:#}").contains("Source/runtime graph mismatch"));
                    match &mut processes.processes[0].collection {
                        ProcessCollection::Amplitudes(amplitudes) => {
                            let graph = &mut amplitudes.get_mut("default").unwrap().graphs[0];
                            graph.graph.name = graph_name.clone();
                            graph.derived_data.representations.clear();
                        }
                        ProcessCollection::CrossSections(cross_sections) => {
                            let graph =
                                &mut cross_sections.get_mut("default").unwrap().supergraphs[0];
                            graph.graph.name = graph_name.clone();
                            graph.derived_data.expressions.clear();
                        }
                    };
                    let topology_dir = case_dir.join("topology_without_source");
                    processes.export_uv_forests(
                        &model,
                        &topology_dir,
                        0,
                        "default",
                        &[0],
                        &UVForestExportSettings { computed: false },
                    )?;
                    let topology_graph_dir = topology_dir
                        .join("processes")
                        .join(folder)
                        .join("export_fixture/default");
                    assert!(
                        topology_graph_dir
                            .join(format!("{graph_name}.forest.dot"))
                            .is_file()
                    );
                    assert!(
                        !topology_graph_dir
                            .join(format!("{graph_name}_nodes"))
                            .exists()
                    );
                    let error = processes
                        .export_uv_forests(
                            &model,
                            case_dir.join("missing_source"),
                            0,
                            "default",
                            &[0],
                            &UVForestExportSettings { computed: true },
                        )
                        .unwrap_err();
                    assert!(format!("{error:#}").contains("has no stored production cff"));
                }
            }
        }
        fs::remove_dir_all(directory)?;
        Ok(())
    }

    #[test]
    fn test_proc_definition_encode() {
        let def = crate::processes::ProcessDefinition::new(feynkit_generator::Request::amplitude(
            feynkit_generator::Process::new(Vec::<i64>::new(), Vec::<i64>::new()),
            feynkit_generator::Loops::total(1..=1),
        ));
        let encoded = bincode::encode_to_vec(&def, bincode::config::standard()).unwrap();
        let model_sm = load_generic_model("sm");

        let mut symbols = Vec::new();
        symbolica::state::State::export(&mut symbols).unwrap();
        let state_map =
            symbolica::state::State::import(&mut std::io::Cursor::new(symbols), None).unwrap();

        let context = GammaLoopContextContainer {
            model: &Arc::new(model_sm.clone()),
            state_map: &state_map,
        };

        let (decoded, _): (crate::processes::ProcessDefinition, _) =
            bincode::decode_from_slice_with_context(&encoded, bincode::config::standard(), context)
                .unwrap();
        assert_eq!(def, decoded);
    }
}
