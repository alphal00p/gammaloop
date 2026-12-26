use std::collections::{BTreeMap, HashMap, HashSet};
use std::ffi::OsStr;
use std::fs::{self, File};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::time::Duration;

use blake3::Hasher;
use clap::{ArgAction, Parser, ValueEnum};
use clinnet::{
    TypstAngleUnit, TypstConfig, TypstLengthUnit, TypstRenderRequest, TypstRenderer, TypstValue,
};
use eyre::{Context, Result, bail, eyre};
use indicatif::{ProgressBar, ProgressStyle};
use pathdiff::diff_paths;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use serde_json::{self, Map as JsonMap, Value as JsonValue};
use walkdir::WalkDir;

const DEFAULT_TEMPLATE_SUBDIR: &str = ".clinnet/templates";

fn main() {
    if let Err(err) = run() {
        eprintln!("error: {err}");
        for cause in err.chain().skip(1) {
            eprintln!("  caused by: {cause}");
        }
        std::process::exit(1);
    }
}

#[derive(Parser, Debug)]
#[command(
    name = "linnet",
    about = "Incrementally render Typst figures for every .dot file and assemble them into a grid PDF."
)]
struct Cli {
    #[command(subcommand)]
    command: Option<Commands>,

    /// Base directory that stores build artifacts.
    #[arg(long, value_name = "DIR", default_value = "build")]
    build_dir: PathBuf,
    /// Disable parallel processing (process figures sequentially).
    #[arg(long, action = ArgAction::SetTrue)]
    no_parallel: bool,
    /// Number of parallel jobs (0 = use all available cores).
    #[arg(long, short = 'j', value_name = "N", default_value_t = 0)]
    jobs: usize,
}

#[derive(Parser, Debug)]
enum Commands {
    /// Draw all figures and grid (default behavior)
    Draw(DrawArgs),
    /// Redraw a single figure using cached metadata
    RedrawFigure(RedrawFigureArgs),
    /// Redraw only the grid PDF using cached metadata
    RedrawGrid(RedrawGridArgs),
}

#[derive(Parser, Debug)]
struct DrawArgs {
    /// Directory to scan for .dot files.
    #[arg(value_name = "ROOT")]
    root: PathBuf,
    /// Shared Typst template used for every individual figure.
    #[arg(long, value_name = "FILE")]
    figure_template: Option<PathBuf>,
    /// Typst template used for the grid document.
    #[arg(long, value_name = "FILE")]
    grid_template: Option<PathBuf>,
    /// Directory for the generated figure PDFs (defaults to <build_dir>/figs).
    #[arg(long, value_name = "DIR")]
    figs_dir: Option<PathBuf>,
    /// Cache file storing hashes (defaults to <build_dir>/.cache/figures.json).
    #[arg(long, value_name = "FILE")]
    cache_file: Option<PathBuf>,
    /// Path for the generated fig-index.typ (defaults to the directory of grid_template).
    #[arg(long, value_name = "FILE")]
    fig_index: Option<PathBuf>,
    /// Extra files whose contents influence incremental rebuilds (e.g., style snippets).
    #[arg(long, value_name = "FILE", action = ArgAction::Append)]
    style: Vec<PathBuf>,
    /// Extra directories scanned recursively for `.typ`/`.wasm` cache dependencies.
    #[arg(long, value_name = "DIR", action = ArgAction::Append)]
    style_dir: Vec<PathBuf>,
    /// Output bundle format (`pdf` grid document or self-contained interactive `html` gallery).
    /// Defaults to `html` when `-o` ends in `.html`/`.htm`, otherwise `pdf`.
    #[arg(long, value_enum)]
    format: Option<OutputFormat>,
    #[command(flatten)]
    output_args: OutputArgs,
    #[command(flatten)]
    input_args: InputArgs,
}

#[derive(Parser, Debug)]
struct OutputArgs {
    /// Destination PDF for the final grid (defaults to <build_dir>/grid.pdf).
    #[arg(long, short = 'o', value_name = "FILE")]
    output_path: Option<PathBuf>,
}

#[derive(Parser, Debug)]
struct InputArgs {
    /// Override one typed field in the generated render configuration.
    #[arg(long, value_name = "key=value", action = ArgAction::Append, value_parser = parse_input_pair)]
    input: Vec<(String, String)>,
}

#[derive(Parser, Debug)]
struct RedrawFigureArgs {
    /// Path to the .dot file to rebuild
    #[arg(value_name = "DOT")]
    target: PathBuf,
    #[command(flatten)]
    input_args: InputArgs,
}

#[derive(Parser, Debug)]
struct RedrawGridArgs {
    #[command(flatten)]
    output_args: OutputArgs,
    #[command(flatten)]
    input_args: InputArgs,
}

#[derive(Clone, Serialize, Deserialize)]
struct FigurePlan {
    data_path: PathBuf,
    relative: PathBuf,
    output_path: PathBuf,
}

#[derive(Clone, Serialize, Deserialize)]
struct FigureRecord {
    output_path: PathBuf,
    relative: PathBuf,
}

#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, ValueEnum, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
enum OutputFormat {
    #[default]
    Pdf,
    Html,
}

impl OutputFormat {
    fn resolve(explicit: Option<Self>, output_path: Option<&Path>) -> Self {
        if let Some(format) = explicit {
            return format;
        }
        if output_path
            .and_then(|path| path.extension())
            .and_then(OsStr::to_str)
            .is_some_and(|ext| ext.eq_ignore_ascii_case("html") || ext.eq_ignore_ascii_case("htm"))
        {
            return Self::Html;
        }
        Self::Pdf
    }

    fn figure_extension(self) -> &'static str {
        match self {
            Self::Pdf => "pdf",
            Self::Html => "svg",
        }
    }

    fn default_output_name(self) -> &'static str {
        match self {
            Self::Pdf => "grid.pdf",
            Self::Html => "drawings.html",
        }
    }

    fn default_cache_name(self) -> &'static str {
        match self {
            Self::Pdf => "figures.json",
            Self::Html => "figures-html.json",
        }
    }
}

#[derive(Clone, Serialize, Deserialize)]
struct RunMetadata {
    root: PathBuf,
    cwd: PathBuf,
    build_dir: PathBuf,
    figs_dir: PathBuf,
    figure_template: PathBuf,
    grid_template: PathBuf,
    grid_output: PathBuf,
    fig_index_path: PathBuf,
    cache_file: PathBuf,
    #[serde(default)]
    format: OutputFormat,

    style_files: Vec<PathBuf>,
    input: Vec<(String, String)>,
    plans: Vec<FigurePlan>,
    records: Vec<FigureRecord>,
}

#[derive(Default)]
struct FolderNode {
    figures: Vec<FigureEntry>,
    children: BTreeMap<String, FolderNode>,
}

struct FigureEntry {
    path: String,
    relative: String,
    name: String,
}

/// Entry point for the `linnet` CLI: orchestrates full builds and targeted rebuilds.
fn run() -> Result<()> {
    let cli = Cli::parse();

    // Check typst availability and version early
    let cwd = std::env::current_dir().context("failed to resolve working directory")?;
    let build_dir = absolutize(&cwd, &cli.build_dir);
    let renderer = TypstRenderer::new(&build_dir);
    println!("Using {}", renderer.check_version()?);

    // Configure rayon thread pool
    if let Some(threads) = if cli.jobs > 0 { Some(cli.jobs) } else { None } {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build_global()
            .context("failed to configure thread pool")?;
    }

    let metadata_path = metadata_path(&build_dir);

    match &cli.command {
        Some(Commands::RedrawFigure(args)) => {
            let metadata = load_run_metadata(&metadata_path)?;
            let target_abs = absolutize(&cwd, &args.target);
            return rebuild_single_figure(
                &target_abs,
                &metadata,
                &args.input_args.input,
                &renderer,
            );
        }
        Some(Commands::RedrawGrid(args)) => {
            let metadata = load_run_metadata(&metadata_path)?;
            return rebuild_grid_with_overrides(&metadata, args, &cwd, &renderer);
        }
        Some(Commands::Draw(_)) => {
            // Continue with draw logic using args
        }
        None => {
            bail!("Use subcommands: 'draw <ROOT>', 'redraw-figure <DOT>', or 'redraw-grid'");
        }
    }

    // Extract draw args for draw command only
    let draw_args = match &cli.command {
        Some(Commands::Draw(args)) => args,
        _ => unreachable!(), // We handle all cases above
    };

    let root = canonicalize_existing(&draw_args.root)
        .with_context(|| format!("failed to read root directory {}", draw_args.root.display()))?;
    let format = OutputFormat::resolve(
        draw_args.format,
        draw_args.output_args.output_path.as_deref(),
    );
    let figs_dir = draw_args
        .figs_dir
        .as_ref()
        .map(|path| absolutize(&cwd, path))
        .unwrap_or_else(|| build_dir.join("figs"));
    let cache_file = draw_args
        .cache_file
        .as_ref()
        .map(|path| absolutize(&cwd, path))
        .unwrap_or_else(|| build_dir.join(".cache").join(format.default_cache_name()));
    let grid_output = draw_args
        .output_args
        .output_path
        .as_ref()
        .map(|path| absolutize(&cwd, path))
        .unwrap_or_else(|| build_dir.join(format.default_output_name()));
    let requested_figure_template = draw_args
        .figure_template
        .as_ref()
        .map(|path| absolutize(&cwd, path))
        .unwrap_or_else(|| build_dir.join(DEFAULT_TEMPLATE_SUBDIR).join("figure.typ"));
    let requested_grid_template = draw_args
        .grid_template
        .as_ref()
        .map(|path| absolutize(&cwd, path))
        .unwrap_or_else(|| build_dir.join(DEFAULT_TEMPLATE_SUBDIR).join("grid.typ"));

    fs::create_dir_all(&build_dir)
        .with_context(|| format!("failed to create build directory {}", build_dir.display()))?;
    fs::create_dir_all(&figs_dir)
        .with_context(|| format!("failed to create figures directory {}", figs_dir.display()))?;
    if let Some(parent) = cache_file.parent() {
        fs::create_dir_all(parent)
            .with_context(|| format!("failed to create cache directory {}", parent.display()))?;
    }

    renderer.stage_default_assets()?;
    let figure_template = renderer.resolve_figure_template(&requested_figure_template)?;
    let grid_template = renderer.resolve_grid_template(&requested_grid_template)?;
    let fig_index_path = draw_args
        .fig_index
        .as_ref()
        .map(|path| absolutize(&cwd, path))
        .unwrap_or_else(|| {
            grid_template
                .parent()
                .unwrap_or(Path::new("."))
                .join("fig-index.typ")
        });

    let mut style_files = Vec::new();
    for style in &draw_args.style {
        let canonical = canonicalize_existing(style)
            .with_context(|| format!("failed to read style file {}", style.display()))?;
        style_files.push(canonical);
    }
    for dir in &draw_args.style_dir {
        style_files.extend(collect_style_dir_files(dir)?);
    }
    style_files.extend(collect_template_dependency_files(
        &figure_template,
        &[
            grid_template.clone(),
            grid_template.with_file_name("grid-entrypoint.typ"),
            fig_index_path.clone(),
        ],
    )?);
    style_files.sort();
    style_files.dedup();

    let dot_files = collect_dot_files(&root)?;
    if dot_files.is_empty() {
        println!("No .dot files found under {}", root.display());
        return Ok(());
    }

    let mut plans = Vec::new();
    for data_path in dot_files {
        let relative = diff_paths(&data_path, &root).ok_or_else(|| {
            eyre!(
                "failed to compute relative path for {}",
                data_path.display()
            )
        })?;
        let mut output_path = figs_dir.join(&relative);
        output_path.set_extension(format.figure_extension());
        if let Some(parent) = output_path.parent() {
            fs::create_dir_all(parent).with_context(|| {
                format!(
                    "failed to create output directory {} for {}",
                    parent.display(),
                    relative.display()
                )
            })?;
        }
        plans.push(FigurePlan {
            data_path,
            relative,
            output_path,
        });
    }

    plans.sort_by(|a, b| a.relative.cmp(&b.relative));

    let metadata = RunMetadata {
        root: root.clone(),
        cwd: cwd.clone(),
        build_dir: build_dir.clone(),
        figs_dir: figs_dir.clone(),
        figure_template: figure_template.clone(),
        grid_template: grid_template.clone(),
        grid_output: grid_output.clone(),
        fig_index_path: fig_index_path.clone(),
        cache_file: cache_file.clone(),
        format,

        style_files: style_files.clone(),
        input: draw_args.input_args.input.clone(),
        plans: plans.clone(),
        records: plans
            .iter()
            .map(|plan| FigureRecord {
                output_path: plan.output_path.clone(),
                relative: plan.relative.clone(),
            })
            .collect(),
    };
    save_run_metadata(&metadata_path, &metadata)?;

    let previous_cache = load_cache(&cache_file)?;
    let progress = ProgressBar::new(plans.len() as u64);
    progress.set_style(
        ProgressStyle::with_template(
            "{spinner:.green} [{elapsed_precise}] {wide_bar:.cyan/blue} {pos}/{len} {msg}",
        )
        .unwrap()
        .progress_chars("#>-"),
    );
    progress.enable_steady_tick(Duration::from_millis(120));
    progress.set_message("Preparing figures...");

    let process = |plan: &FigurePlan| -> Result<_> {
        let key = path_key(&plan.relative);
        let hash = compute_hash(
            &plan.data_path,
            &figure_template,
            &style_files,
            &draw_args.input_args.input,
            format,
        )?;
        let needs_rebuild = !previous_cache
            .get(&key)
            .map(|old| old == &hash)
            .unwrap_or(false);

        if needs_rebuild {
            progress.set_message(format!("building {}", plan.relative.display()));
            build_figure(
                plan,
                &figure_template,
                &draw_args.input_args.input,
                &renderer,
            )?;
        } else {
            progress.set_message(format!("cached {}", plan.relative.display()));
        }

        progress.inc(1);
        Ok((key, hash, needs_rebuild))
    };

    // Publish the complete cache only after every figure succeeds.
    let results: Vec<_> = if cli.no_parallel {
        plans.iter().map(process).collect::<Result<_>>()
    } else {
        plans.par_iter().map(process).collect::<Result<_>>()
    }?;

    progress.finish_with_message("figures ready");

    let rebuilt = results.iter().filter(|(_, _, rebuilt)| *rebuilt).count();
    let reused = results.len() - rebuilt;
    let final_cache = results
        .into_iter()
        .map(|(key, hash, _)| (key, hash))
        .collect();

    save_cache(&cache_file, &final_cache)?;
    let removed = remove_stale_outputs(&previous_cache, &final_cache, &figs_dir, format)?;
    save_run_metadata(&metadata_path, &metadata)?;

    let spinner = ProgressBar::new_spinner();
    spinner.set_style(
        ProgressStyle::with_template("{spinner:.green} {msg}")
            .unwrap()
            .tick_chars("⠋⠙⠹⠸⠼⠴⠦⠧⠇⠏"),
    );
    spinner.enable_steady_tick(Duration::from_millis(80));
    spinner.set_message("Writing fig-index & compiling grid...");
    run_grid_from_metadata(&metadata, &renderer)?;
    spinner.finish_with_message(format!("Grid ready -> {}", grid_output.display()));

    println!(
        "figures: {} built, {} reused{}",
        rebuilt,
        reused,
        if removed.is_empty() {
            String::new()
        } else {
            format!(", {} removed", removed.len())
        }
    );
    println!("grid: {}", grid_output.display());

    Ok(())
}

/// Recursively gather every `.dot` file beneath `root`, sorted for deterministic runs.
fn collect_dot_files(root: &Path) -> Result<Vec<PathBuf>> {
    let mut files = Vec::new();
    for entry in WalkDir::new(root).into_iter() {
        let entry = entry?;
        if entry.file_type().is_file()
            && entry
                .path()
                .extension()
                .and_then(OsStr::to_str)
                .map(|ext| ext.eq_ignore_ascii_case("dot"))
                .unwrap_or(false)
        {
            files.push(entry.into_path());
        }
    }
    files.sort();
    Ok(files)
}

/// Redraw a single figure using cached metadata from the previous full draw.
fn rebuild_single_figure(
    target: &Path,
    metadata: &RunMetadata,
    current_inputs: &[(String, String)],
    renderer: &TypstRenderer,
) -> Result<()> {
    let canonical = canonicalize_existing(target)
        .with_context(|| format!("failed to read figure source {}", target.display()))?;
    let plan = metadata
        .plans
        .iter()
        .find(|plan| plan.data_path == canonical)
        .ok_or_else(|| eyre!("{} is not part of the cached plan", target.display()))?;

    println!("Redrawing figure: {}", plan.relative.display());
    println!("  Input: {}", plan.data_path.display());
    println!("  Output: {}", plan.output_path.display());
    let inputs = merge_inputs(&metadata.input, current_inputs);
    if !inputs.is_empty() {
        println!(
            "  Using {} cached/overridden input argument(s)",
            inputs.len()
        );
    }

    build_figure(plan, &metadata.figure_template, &inputs, renderer)?;
    let existing = load_cache(&metadata.cache_file)?;
    let mut cache: BTreeMap<String, String> = existing.into_iter().collect();
    let hash = compute_hash(
        &plan.data_path,
        &metadata.figure_template,
        &metadata.style_files,
        &inputs,
        metadata.format,
    )?;
    cache.insert(path_key(&plan.relative), hash);
    save_cache(&metadata.cache_file, &cache)?;

    println!(
        "Figure redrawn successfully: {}",
        plan.output_path.display()
    );
    Ok(())
}

fn merge_inputs(
    cached: &[(String, String)],
    overrides: &[(String, String)],
) -> Vec<(String, String)> {
    let mut merged = BTreeMap::new();
    for (key, value) in cached.iter().chain(overrides) {
        merged.insert(key.clone(), value.clone());
    }
    merged.into_iter().collect()
}

/// Redraw grid with CLI overrides for output path and inputs.
fn rebuild_grid_with_overrides(
    metadata: &RunMetadata,
    args: &RedrawGridArgs,
    cwd: &Path,
    renderer: &TypstRenderer,
) -> Result<()> {
    // Create modified metadata with CLI overrides
    let mut modified_metadata = metadata.clone();

    // Override output path if specified
    if let Some(output_path) = args.output_args.output_path.as_ref() {
        modified_metadata.grid_output = absolutize(cwd, output_path);
    }

    // Override inputs if specified
    if !args.input_args.input.is_empty() {
        modified_metadata.input = args.input_args.input.clone();
    }

    println!("Redrawing grid with overrides...");
    println!("  Output: {}", modified_metadata.grid_output.display());
    println!(
        "  Using {} cached figure(s)",
        modified_metadata.records.len()
    );
    if !modified_metadata.input.is_empty() {
        println!("  Input arguments:");
        for (key, value) in &modified_metadata.input {
            println!("    {}={}", key, value);
        }
    }

    run_grid_from_metadata(&modified_metadata, renderer)?;

    println!(
        "Grid redrawn successfully: {}",
        modified_metadata.grid_output.display()
    );
    Ok(())
}

/// Write `fig-index.typ` and run Typst for the grid (or emit an interactive HTML gallery).
fn run_grid_from_metadata(metadata: &RunMetadata, renderer: &TypstRenderer) -> Result<()> {
    if metadata.format == OutputFormat::Html {
        return write_html_gallery(metadata);
    }
    let grid_dir = metadata
        .grid_template
        .parent()
        .map(Path::to_path_buf)
        .unwrap_or_else(|| PathBuf::from("."));
    write_fig_index(&metadata.records, &metadata.fig_index_path, &grid_dir)?;
    let mut dependencies = vec![metadata.fig_index_path.as_path()];
    dependencies.extend(
        metadata
            .records
            .iter()
            .map(|record| record.output_path.as_path()),
    );
    let entrypoint = grid_dir.join("grid-entrypoint.typ");
    let template_path = diff_paths(&metadata.grid_template, &grid_dir)
        .unwrap_or_else(|| metadata.grid_template.clone())
        .to_string_lossy()
        .replace('\\', "/");
    let config = grid_render_config(&metadata.input)?;
    fs::write(
        &entrypoint,
        format!(
            "#import {} as template\n#template.render({config})\n",
            typst_string_literal(&template_path),
        ),
    )
    .with_context(|| format!("failed to write grid entrypoint {}", entrypoint.display()))?;
    dependencies.push(entrypoint.as_path());
    dependencies.push(metadata.grid_template.as_path());
    renderer.compile_template(&entrypoint, &metadata.grid_output, &dependencies)
}

/// Compute the metadata file path under the build directory.
fn metadata_path(build_dir: &Path) -> PathBuf {
    build_dir.join(".cache").join("run-metadata.json")
}

/// Persist the latest run metadata for future incremental rebuilds.
fn save_run_metadata(path: &Path, metadata: &RunMetadata) -> Result<()> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent)
            .with_context(|| format!("failed to create metadata directory {}", parent.display()))?;
    }
    let serialized = serde_json::to_vec_pretty(metadata).context("failed to serialize metadata")?;
    fs::write(path, serialized)
        .with_context(|| format!("failed to write metadata {}", path.display()))?;
    Ok(())
}

/// Read run metadata, guiding incremental rebuilds.
fn load_run_metadata(path: &Path) -> Result<RunMetadata> {
    let data = match fs::read(path) {
        Ok(bytes) => bytes,
        Err(err) if err.kind() == std::io::ErrorKind::NotFound => {
            bail!(
                "run metadata missing at {} – run `linnet <root>` first",
                path.display()
            );
        }
        Err(err) => {
            return Err(err).with_context(|| format!("failed to read metadata {}", path.display()));
        }
    };
    let metadata = serde_json::from_slice(&data)
        .with_context(|| format!("failed to parse metadata {}", path.display()))?;
    Ok(metadata)
}

/// Canonicalize a path, returning an error if it does not exist.
fn canonicalize_existing(path: &Path) -> Result<PathBuf> {
    Ok(fs::canonicalize(path)?)
}

/// Join `path` onto `base` unless `path` is already absolute.
fn absolutize(base: &Path, path: &Path) -> PathBuf {
    if path.is_absolute() {
        path.to_path_buf()
    } else {
        base.join(path)
    }
}

/// Derive a human-readable title from a relative DOT path.
fn derive_title(relative: &Path) -> String {
    let mut parts = Vec::new();
    for component in relative.components() {
        let part = component.as_os_str().to_string_lossy();
        parts.push(part);
    }
    let title = parts.join(" / ");
    if let Some(stripped) = title.strip_suffix(".dot") {
        stripped.to_owned()
    } else {
        title
    }
}

/// Hash the DOT data, figure template, and all style/layout files.
fn compute_hash(
    data: &Path,
    template: &Path,
    styles: &[PathBuf],
    inputs: &[(String, String)],
    format: OutputFormat,
) -> Result<String> {
    let mut hasher = Hasher::new();
    hasher.update(format.figure_extension().as_bytes());
    hasher.update(b"\n");
    feed_file(&mut hasher, data)?;
    feed_file(&mut hasher, template)?;
    for style in styles {
        feed_file(&mut hasher, style)?;
    }
    // Include input variables in the hash to invalidate cache when they change
    // Sort inputs for consistent hashing regardless of command line order
    let mut sorted_inputs = inputs.to_vec();
    sorted_inputs.sort_by(|a, b| a.0.cmp(&b.0));
    for (key, value) in sorted_inputs {
        hasher.update(key.as_bytes());
        hasher.update(b"=");
        hasher.update(value.as_bytes());
        hasher.update(b"\n");
    }
    Ok(hasher.finalize().to_hex().to_string())
}

/// Feed an entire file into the running hash.
fn feed_file(hasher: &mut Hasher, path: &Path) -> Result<()> {
    let mut file = File::open(path)
        .with_context(|| format!("failed to open {} for hashing", path.display()))?;
    let mut buffer = [0u8; 8192];
    loop {
        let read = file
            .read(&mut buffer)
            .with_context(|| format!("failed to read {} while hashing", path.display()))?;
        if read == 0 {
            break;
        }
        hasher.update(&buffer[..read]);
    }
    Ok(())
}

fn build_figure(
    plan: &FigurePlan,
    template: &Path,
    input_args: &[(String, String)],
    renderer: &TypstRenderer,
) -> Result<()> {
    let dot = fs::read_to_string(&plan.data_path)
        .with_context(|| format!("failed to read DOT input {}", plan.data_path.display()))?;
    let config = figure_render_config(plan, input_args)?;
    let request = TypstRenderRequest::new(dot, config).template(template);
    renderer.render(&request, &plan.output_path)
}

fn escape_typst_string(value: &str) -> String {
    value
        .replace('\\', "\\\\")
        .replace('"', "\\\"")
        .replace('\n', "\\n")
}

fn input_map(inputs: &[(String, String)]) -> BTreeMap<&str, &str> {
    inputs
        .iter()
        .map(|(key, value)| (key.as_str(), value.as_str()))
        .collect()
}

fn bool_input(key: &str, value: &str) -> Result<bool> {
    match value.to_ascii_lowercase().as_str() {
        "true" | "on" | "yes" | "1" => Ok(true),
        "false" | "off" | "no" | "0" => Ok(false),
        _ => {
            bail!("{key} must be true or false, found {value:?}");
        }
    }
}

fn integer_input(key: &str, value: &str) -> Result<i64> {
    value
        .parse()
        .with_context(|| format!("{key} must be an integer, found {value:?}"))
}

fn typst_native_scalar(value: &str) -> String {
    if matches!(value, "auto" | "none")
        || matches!(
            value,
            "black"
                | "white"
                | "red"
                | "green"
                | "blue"
                | "aqua"
                | "gray"
                | "lime"
                | "maroon"
                | "navy"
                | "olive"
                | "orange"
                | "purple"
                | "silver"
                | "teal"
                | "yellow"
        )
        || value.parse::<i64>().is_ok()
        || value.parse::<f64>().is_ok()
    {
        return value.to_owned();
    }
    let split = value
        .find(|character: char| !character.is_ascii_digit() && !matches!(character, '.' | '-'))
        .unwrap_or(value.len());
    let (number, unit) = value.split_at(split);
    if number.parse::<f64>().is_ok()
        && matches!(
            unit,
            "pt" | "mm" | "cm" | "in" | "em" | "fr" | "%" | "deg" | "rad"
        )
    {
        value.to_owned()
    } else {
        typst_string_literal(value)
    }
}

fn typst_native_value(value: &str) -> TypstValue {
    if value == "auto" {
        return TypstValue::Auto;
    }
    if value == "none" {
        return TypstValue::None;
    }
    match value.to_ascii_lowercase().as_str() {
        "true" | "on" | "yes" => return TypstValue::Bool(true),
        "false" | "off" | "no" => return TypstValue::Bool(false),
        _ => {}
    }
    if matches!(
        value,
        "black"
            | "white"
            | "red"
            | "green"
            | "blue"
            | "aqua"
            | "gray"
            | "lime"
            | "maroon"
            | "navy"
            | "olive"
            | "orange"
            | "purple"
            | "silver"
            | "teal"
            | "yellow"
    ) {
        return TypstValue::NamedColor(value.to_owned());
    }
    if value.strip_prefix('#').is_some_and(|hex| {
        matches!(hex.len(), 3 | 4 | 6 | 8) && hex.bytes().all(|byte| byte.is_ascii_hexdigit())
    }) {
        return TypstValue::HexColor(value.to_owned());
    }
    if let Ok(value) = value.parse::<i64>() {
        return TypstValue::Integer(value);
    }
    if let Ok(value) = value.parse::<f64>() {
        return TypstValue::Float(value);
    }
    let split = value
        .find(|character: char| !character.is_ascii_digit() && !matches!(character, '.' | '-'))
        .unwrap_or(value.len());
    let (number, unit) = value.split_at(split);
    let Ok(number) = number.parse::<f64>() else {
        return TypstValue::String(value.to_owned());
    };
    match unit {
        "pt" => TypstValue::Length(number, TypstLengthUnit::Pt),
        "mm" => TypstValue::Length(number, TypstLengthUnit::Mm),
        "cm" => TypstValue::Length(number, TypstLengthUnit::Cm),
        "in" => TypstValue::Length(number, TypstLengthUnit::In),
        "em" => TypstValue::Length(number, TypstLengthUnit::Em),
        "fr" => TypstValue::Fraction(number),
        "%" => TypstValue::Ratio(number),
        "deg" => TypstValue::Angle(number, TypstAngleUnit::Deg),
        "rad" => TypstValue::Angle(number, TypstAngleUnit::Rad),
        _ => TypstValue::String(value.to_owned()),
    }
}

fn typed_dictionary(
    fields: impl IntoIterator<Item = (impl Into<String>, TypstValue)>,
) -> TypstValue {
    TypstValue::Dictionary(
        fields
            .into_iter()
            .map(|(key, value)| (key.into(), value))
            .collect(),
    )
}

fn dictionary_source(fields: impl IntoIterator<Item = (impl AsRef<str>, String)>) -> String {
    let fields = fields
        .into_iter()
        .map(|(key, value)| format!("{}: {value}", typst_string_literal(key.as_ref())))
        .collect::<Vec<_>>();
    if fields.is_empty() {
        "(:)".to_owned()
    } else {
        format!("({},)", fields.join(", "))
    }
}

fn figure_render_config(plan: &FigurePlan, inputs: &[(String, String)]) -> Result<TypstConfig> {
    let mut inputs = input_map(inputs);
    if inputs.contains_key("typst-fields") {
        bail!("typst-fields is not supported by the V1 renderer; fields are always plain data");
    }
    let mut layout = Vec::new();
    for key in [
        "steps",
        "epochs",
        "seed",
        "impred-steps",
        "impred-step-scale",
        "impred-external-max-points",
    ] {
        if let Some(value) = inputs.remove(key) {
            layout.push((key, TypstValue::Integer(integer_input(key, value)?)));
        }
    }

    for key in [
        "internal-label-length-scale",
        "external-label-length-scale",
        "external-pull",
        "spring-length-scale",
        "k-spring",
        "initial-repulsion",
        "repulsion-growth",
        "impred-spacing",
        "impred-repulsion",
        "impred-attraction",
        "impred-parallel-balance",
        "impred-external-length",
        "impred-pull",
        "impred-pull-balance",
        "impred-pull-attachment",
        "impred-split-length-ratio",
        "impred-contract-chord-ratio",
        "impred-edge-clearance",
        "impred-node-edge-strength",
        "impred-edge-repulsion",
    ] {
        if let Some(value) = inputs.remove(key) {
            let value = typst_native_value(value);
            if !matches!(value, TypstValue::Float(_) | TypstValue::Integer(_)) {
                bail!("{key} must be a number");
            }
            layout.push((key, value));
        }
    }

    if let Some(value) = inputs.remove("impred-level") {
        let value = typst_native_value(value);
        if !matches!(value, TypstValue::Bool(_)) {
            bail!("impred-level must be a boolean");
        }
        layout.push(("impred-level", value));
    }

    if let Some(algorithm) = inputs.remove("layout-algo") {
        layout.push(("layout-algo", TypstValue::String(algorithm.to_owned())));
    }

    // Consumed layout fields cannot leak into the physics style's options.
    let options = inputs
        .into_iter()
        .map(|(key, value)| (key, typst_native_value(value)));

    let TypstValue::Dictionary(fields) = typed_dictionary([
        ("title", TypstValue::String(derive_title(&plan.relative))),
        ("layouts", TypstValue::Array(vec![typed_dictionary(layout)])),
        (
            "style",
            typed_dictionary(Vec::<(String, TypstValue)>::new()),
        ),
        ("draw", typed_dictionary(Vec::<(String, TypstValue)>::new())),
        ("options", typed_dictionary(options)),
        (
            "elements",
            typed_dictionary([
                ("graph", TypstValue::None),
                ("nodes", TypstValue::Array(Vec::new())),
                ("edges", TypstValue::Array(Vec::new())),
                ("hedges", TypstValue::Array(Vec::new())),
            ]),
        ),
    ]) else {
        unreachable!("typed_dictionary always returns a dictionary")
    };
    TypstConfig::new(fields)
}

fn grid_render_config(inputs: &[(String, String)]) -> Result<String> {
    let inputs = input_map(inputs);
    let mut fields = Vec::new();
    for key in ["columns", "rows"] {
        if let Some(value) = inputs.get(key) {
            fields.push((key, integer_input(key, value)?.to_string()));
        }
    }
    for key in [
        "row_height",
        "top_margin",
        "bottom_margin",
        "left_margin",
        "right_margin",
        "graph_label_size",
    ] {
        if let Some(value) = inputs.get(key) {
            fields.push((key, typst_native_scalar(value)));
        }
    }
    for key in ["page_format", "align", "graph_label_position"] {
        if let Some(value) = inputs.get(key) {
            fields.push((key, typst_string_literal(value)));
        }
    }
    if let Some(value) = inputs.get("page_numbers") {
        fields.push((
            "page_numbers",
            bool_input("page_numbers", value)?.to_string(),
        ));
    }
    Ok(dictionary_source(fields))
}

fn path_key(path: &Path) -> String {
    path.to_string_lossy().replace('\\', "/")
}

/// Load the per-figure hash cache from disk.
fn load_cache(path: &Path) -> Result<HashMap<String, String>> {
    if !path.exists() {
        return Ok(HashMap::new());
    }
    let data = fs::read_to_string(path)
        .with_context(|| format!("failed to read cache file {}", path.display()))?;
    if data.trim().is_empty() {
        return Ok(HashMap::new());
    }

    let parsed: JsonValue = serde_json::from_str(&data)
        .with_context(|| format!("failed to parse cache file {}", path.display()))?;
    let mut map = HashMap::new();
    if let Some(figs) = parsed.get("figures").and_then(JsonValue::as_object) {
        for (key, value) in figs {
            if let Some(hash) = value.as_str() {
                map.insert(key.clone(), hash.to_owned());
            }
        }
    }
    Ok(map)
}

/// Persist the updated per-figure hash cache.
fn save_cache(path: &Path, cache: &BTreeMap<String, String>) -> Result<()> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent)
            .with_context(|| format!("failed to create cache parent {}", parent.display()))?;
    }
    let mut figures = JsonMap::new();
    for (key, value) in cache {
        figures.insert(key.clone(), JsonValue::String(value.clone()));
    }
    let mut root = JsonMap::new();
    root.insert("figures".into(), JsonValue::Object(figures));
    let json = JsonValue::Object(root);
    let mut file = File::create(path)
        .with_context(|| format!("failed to open cache file {} for writing", path.display()))?;
    let serialized = serde_json::to_string_pretty(&json)?;
    file.write_all(serialized.as_bytes())
        .with_context(|| format!("failed to write cache file {}", path.display()))?;
    Ok(())
}

/// Delete figure outputs that have no matching source entry anymore.
fn remove_stale_outputs(
    previous: &HashMap<String, String>,
    current: &BTreeMap<String, String>,
    figs_dir: &Path,
    format: OutputFormat,
) -> Result<Vec<PathBuf>> {
    let mut removed = Vec::new();
    for key in previous.keys() {
        if current.contains_key(key) {
            continue;
        }
        let relative = Path::new(key);
        let mut out_path = figs_dir.join(relative);
        out_path.set_extension(format.figure_extension());
        match fs::remove_file(&out_path) {
            Ok(()) => removed.push(out_path),
            Err(err) if err.kind() == std::io::ErrorKind::NotFound => {}
            Err(err) => {
                return Err(err).with_context(|| {
                    format!("failed to delete stale figure {}", relative.display())
                });
            }
        }
    }
    Ok(removed)
}

/// Generate `fig-index.typ`, describing the figure tree for the grid template.
fn write_fig_index(records: &[FigureRecord], index_path: &Path, grid_dir: &Path) -> Result<()> {
    ensure_parent_dir(index_path)?;
    let mut file = File::create(index_path)
        .with_context(|| format!("failed to create {}", index_path.display()))?;
    writeln!(file, "// Auto-generated by linnet. Do not edit manually.")?;

    let mut entries = Vec::new();
    for record in records {
        let rel_path =
            diff_paths(&record.output_path, grid_dir).unwrap_or_else(|| record.output_path.clone());
        let rel_display = record.relative.to_string_lossy().replace('\\', "/");
        let file_stem = record
            .relative
            .file_stem()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default();
        let folder_parts = folder_components(&record.relative);
        let entry = FigureEntry {
            path: rel_path.to_string_lossy().replace('\\', "/"),
            relative: rel_display,
            name: file_stem,
        };
        entries.push((folder_parts, entry));
    }

    let mut root = FolderNode::default();
    for (folders, entry) in entries {
        insert_entry(&mut root, &folders, entry);
    }

    write!(file, "#let tree = ")?;
    write_folder_node(&mut file, &root, 0, false)?;
    writeln!(file)?;
    Ok(())
}

/// Gather the selected figure template tree, excluding the grid and generated grid files.
fn collect_template_dependency_files(
    figure_template: &Path,
    excluded_paths: &[PathBuf],
) -> Result<Vec<PathBuf>> {
    let mut files = Vec::new();
    let mut seen = HashSet::new();

    if should_hash_template_dependency(figure_template) && figure_template.exists() {
        push_dependency_file(&mut files, &mut seen, figure_template)?;
    }

    let mut excluded = HashSet::new();
    for path in excluded_paths {
        if path.exists() {
            excluded.insert(canonicalize_existing(path)?);
        }
    }

    if let Some(template_dir) = figure_template.parent() {
        for entry in WalkDir::new(template_dir).into_iter() {
            let entry = entry?;
            if entry.file_type().is_file() && should_hash_template_dependency(entry.path()) {
                let canonical = canonicalize_existing(entry.path()).with_context(|| {
                    format!(
                        "failed to resolve template dependency {}",
                        entry.path().display()
                    )
                })?;
                if !excluded.contains(&canonical) && seen.insert(canonical.clone()) {
                    files.push(canonical);
                }
            }
        }
    }

    Ok(files)
}

fn should_hash_template_dependency(path: &Path) -> bool {
    matches!(
        path.extension().and_then(OsStr::to_str),
        Some("typ" | "wasm")
    )
}

/// Recursively collect `.typ` and `.wasm` cache dependencies from an explicit `--style-dir`.
fn collect_style_dir_files(dir: &Path) -> Result<Vec<PathBuf>> {
    let canonical_dir = canonicalize_existing(dir)
        .with_context(|| format!("failed to read style directory {}", dir.display()))?;
    if !canonical_dir.is_dir() {
        bail!("--style-dir {} is not a directory", dir.display());
    }
    let mut files = Vec::new();
    let mut seen = HashSet::new();
    for entry in WalkDir::new(&canonical_dir).into_iter() {
        let entry = entry?;
        if entry.file_type().is_file() && should_hash_template_dependency(entry.path()) {
            push_dependency_file(&mut files, &mut seen, entry.path())?;
        }
    }
    files.sort();
    Ok(files)
}

fn escape_html(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for ch in text.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            _ => out.push(ch),
        }
    }
    out
}

fn strip_xml_prolog(svg: &str) -> &str {
    let trimmed = svg.trim();
    if let Some(rest) = trimmed.strip_prefix("<?xml")
        && let Some(end) = rest.find("?>")
    {
        return rest[end + 2..].trim_start();
    }
    trimmed
}

/// Assemble rendered figure SVGs into a self-contained interactive HTML5 gallery.
fn write_html_gallery(metadata: &RunMetadata) -> Result<()> {
    ensure_parent_dir(&metadata.grid_output)?;
    let inputs = input_map(&metadata.input);
    let cols = inputs
        .get("columns")
        .and_then(|v| v.parse::<usize>().ok())
        .unwrap_or(2)
        .clamp(1, 4);
    let title = metadata
        .root
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "Linnet Diagrams".to_owned());

    let mut sections: Vec<String> = Vec::new();
    let mut seen_sections = HashSet::new();
    let mut items = Vec::with_capacity(metadata.records.len());
    for record in &metadata.records {
        let svg = fs::read_to_string(&record.output_path).with_context(|| {
            format!(
                "failed to read rendered SVG figure {}",
                record.output_path.display()
            )
        })?;
        let folders = folder_components(&record.relative);
        let section = folders.join(" / ");
        if !section.is_empty() && seen_sections.insert(section.clone()) {
            sections.push(section.clone());
        }
        let name = record
            .relative
            .file_stem()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default();
        let rel = record.relative.to_string_lossy().replace('\\', "/");
        items.push((name, section, rel, strip_xml_prolog(&svg).to_owned()));
    }

    let mut out = String::with_capacity(16_384 + items.len() * 4096);
    out.push_str("<!doctype html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n");
    out.push_str("<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n");
    out.push_str(&format!(
        "<title>{} — Diagrams</title>\n<style>\n",
        escape_html(&title)
    ));
    out.push_str(CLINNET_GALLERY_CSS);
    out.push_str("\n</style>\n</head>\n<body>\n");
    out.push_str("<header class=\"topbar\">\n<div class=\"topbar-main\">\n<div class=\"brand\">\n");
    out.push_str(&format!("<h1>{}</h1>\n", escape_html(&title)));
    out.push_str(&format!(
        "<p class=\"brand-sub\">{} diagram(s) · interactive SVG gallery</p>\n",
        items.len()
    ));
    out.push_str("</div>\n<div class=\"controls\">\n");
    out.push_str("<input id=\"linnet-search\" class=\"search\" type=\"search\" placeholder=\"Filter diagrams or folders...\" aria-label=\"Filter diagrams\">\n");
    out.push_str("<div class=\"btn-group\" role=\"group\" aria-label=\"Grid columns\">\n");
    for c in 1..=3 {
        let active = if c == cols { " is-active" } else { "" };
        out.push_str(&format!(
            "<button type=\"button\" class=\"btn col-btn{active}\" data-cols=\"{c}\">{c} col</button>\n"
        ));
    }
    out.push_str("</div>\n<button type=\"button\" id=\"linnet-theme\" class=\"btn\">Theme</button>\n</div>\n</div>\n");
    if sections.len() > 1 {
        out.push_str("<nav class=\"section-bar\" aria-label=\"Folders\">\n");
        out.push_str(&format!(
            "<button type=\"button\" class=\"pill is-active\" data-section=\"\">All ({})</button>\n",
            items.len()
        ));
        for sec in &sections {
            let count = items.iter().filter(|(_, s, _, _)| s == sec).count();
            out.push_str(&format!(
                "<button type=\"button\" class=\"pill\" data-section=\"{}\">{} ({count})</button>\n",
                escape_html(sec),
                escape_html(sec)
            ));
        }
        out.push_str("</nav>\n");
    }
    out.push_str("</header>\n");
    out.push_str(&format!(
        "<main class=\"grid\" id=\"linnet-grid\" style=\"--cols:{cols}\">\n"
    ));
    for (idx, (name, section, rel, svg)) in items.iter().enumerate() {
        let search_blob = format!("{name} {section} {rel}").to_lowercase();
        let card_id = format!("fig-{idx}");
        out.push_str(&format!(
            "<article class=\"card\" data-card-id=\"{}\" data-section=\"{}\" data-search=\"{}\">\n",
            escape_html(&card_id),
            escape_html(section),
            escape_html(&search_blob)
        ));
        out.push_str("<div class=\"card-head\">\n<div class=\"card-titles\">\n<div class=\"card-title-row\">\n");
        if !section.is_empty() {
            out.push_str(&format!(
                "<span class=\"sec-badge\">{}</span>\n",
                escape_html(section)
            ));
        }
        out.push_str(&format!(
            "<h2>{}</h2>\n<span class=\"card-idx\">#{}</span>\n</div>\n<div class=\"card-sub\">{}</div>\n</div>\n",
            escape_html(name),
            idx + 1,
            escape_html(rel)
        ));
        out.push_str("<div class=\"card-actions\"><button type=\"button\" class=\"btn copy-svg-btn\">Copy</button><button type=\"button\" class=\"btn dl-svg-btn\">SVG</button><button type=\"button\" class=\"btn expand-btn\">Expand</button></div>\n</div>\n");
        out.push_str("<div class=\"stage-slot\"><div class=\"stage\">");
        out.push_str(svg);
        out.push_str("</div></div>\n");
        out.push_str("<div class=\"inspector\" aria-live=\"polite\">Hover or click any edge, half-edge, or vertex to inspect metadata.</div>\n");
        out.push_str("</article>\n");
    }
    out.push_str("</main>\n");
    out.push_str(
        "<dialog id=\"linnet-modal\" class=\"modal\">\n\
         <div class=\"modal-bar\">\n\
           <div class=\"modal-left\">\n\
             <div class=\"btn-group\"><button type=\"button\" id=\"linnet-modal-prev\" class=\"btn\">←</button><button type=\"button\" id=\"linnet-modal-next\" class=\"btn\">→</button></div>\n\
             <span id=\"linnet-modal-counter\" class=\"card-idx\"></span>\n\
             <span id=\"linnet-modal-title\" class=\"modal-title\"></span>\n\
           </div>\n\
           <div class=\"modal-right\">\n\
             <div class=\"btn-group\"><button type=\"button\" id=\"linnet-zoom-out\" class=\"btn\">−</button><button type=\"button\" id=\"linnet-zoom-fit\" class=\"btn\">100%</button><button type=\"button\" id=\"linnet-zoom-in\" class=\"btn\">+</button></div>\n\
             <button type=\"button\" id=\"linnet-modal-close\" class=\"btn\">Close (Esc)</button>\n\
           </div>\n\
         </div>\n\
         <div id=\"linnet-modal-host\" class=\"modal-host\"></div>\n\
         <div id=\"linnet-modal-inspector\" class=\"inspector\">Scroll to zoom, drag to pan, ←/→ to browse. Hover or click any element to inspect.</div>\n\
         </dialog>\n<script>\n",
    );
    out.push_str(CLINNET_GALLERY_JS);
    out.push_str("\n</script>\n</body>\n</html>\n");
    fs::write(&metadata.grid_output, out).with_context(|| {
        format!(
            "failed to write HTML gallery {}",
            metadata.grid_output.display()
        )
    })
}

const CLINNET_GALLERY_CSS: &str = r#":root {
  --bg: #f8fafc; --fg: #0f172a; --muted: #64748b; --card: #ffffff;
  --border: #e2e8f0; --accent: #2563eb; --accent-soft: #eff6ff; --radius: 10px;
  --font-sans: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
  --font-mono: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
}
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) {
    --bg: #0b1120; --fg: #f1f5f9; --muted: #94a3b8; --card: #111827;
    --border: #273244; --accent: #60a5fa; --accent-soft: #1e293b;
  }
}
:root[data-theme="dark"] {
  --bg: #0b1120; --fg: #f1f5f9; --muted: #94a3b8; --card: #111827;
  --border: #273244; --accent: #60a5fa; --accent-soft: #1e293b;
}
* { box-sizing: border-box; }
body { margin: 0; background: var(--bg); color: var(--fg); font-family: var(--font-sans); line-height: 1.45; }
.topbar { position: sticky; top: 0; z-index: 20; background: color-mix(in srgb, var(--card) 92%, transparent); backdrop-filter: blur(8px); border-bottom: 1px solid var(--border); padding: 12px 20px; }
.topbar-main { display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 12px; max-width: 1600px; margin: 0 auto; }
.brand h1 { margin: 0; font-size: 16px; font-weight: 650; }
.brand-sub { margin: 2px 0 0; font-size: 12px; color: var(--muted); }
.controls { display: flex; flex-wrap: wrap; align-items: center; gap: 8px; }
.search { min-width: 220px; padding: 6px 10px; border-radius: 7px; border: 1px solid var(--border); background: var(--bg); color: var(--fg); font-size: 12.5px; }
.btn-group { display: inline-flex; border: 1px solid var(--border); border-radius: 7px; overflow: hidden; }
.btn-group .btn { border: none; border-radius: 0; border-right: 1px solid var(--border); }
.btn-group .btn:last-child { border-right: none; }
.btn { appearance: none; background: var(--card); color: var(--fg); border: 1px solid var(--border); border-radius: 7px; padding: 5px 10px; font-size: 12px; font-weight: 500; cursor: pointer; }
.btn:hover { background: var(--accent-soft); }
.btn.is-active { background: var(--accent); color: #ffffff; border-color: var(--accent); }
.section-bar { display: flex; flex-wrap: wrap; gap: 6px; max-width: 1600px; margin: 10px auto 0; }
.pill { appearance: none; border: 1px solid var(--border); background: var(--bg); color: var(--muted); border-radius: 999px; padding: 3px 10px; font-size: 11.5px; cursor: pointer; }
.pill.is-active { background: var(--accent-soft); color: var(--accent); border-color: var(--accent); font-weight: 600; }
.grid { display: grid; grid-template-columns: repeat(var(--cols, 2), minmax(0, 1fr)); gap: 16px; max-width: 1600px; margin: 18px auto 32px; padding: 0 20px; }
@media (max-width: 820px) { .grid { grid-template-columns: 1fr !important; } }
.card { background: var(--card); border: 1px solid var(--border); border-radius: var(--radius); padding: 14px; display: flex; flex-direction: column; gap: 10px; }
.card[hidden] { display: none; }
.card-head { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: flex-start; gap: 8px; }
.card-title-row { display: flex; align-items: center; gap: 7px; flex-wrap: wrap; }
.card-titles h2 { margin: 0; font-size: 14px; font-weight: 600; }
.card-idx { font-size: 11px; color: var(--muted); font-family: var(--font-mono); }
.sec-badge { font-size: 10.5px; font-weight: 600; padding: 1px 7px; border-radius: 999px; background: var(--accent-soft); color: var(--accent); }
.card-sub { margin-top: 2px; font-size: 11.5px; color: var(--muted); font-family: var(--font-mono); }
.card-actions { display: flex; gap: 5px; }
.stage { background: #ffffff; color: #0f172a; border: 1px solid var(--border); border-radius: calc(var(--radius) - 2px); padding: 10px; min-height: 220px; display: flex; align-items: center; justify-content: center; overflow: hidden; }
.stage svg { max-width: 100%; max-height: 420px; width: auto; height: auto; display: block; }
.inspector { font-family: var(--font-mono); font-size: 11px; color: var(--muted); background: var(--bg); border: 1px solid var(--border); border-radius: 6px; padding: 6px 9px; min-height: 28px; overflow-x: auto; white-space: nowrap; }
.modal { width: min(94vw, 1320px); max-height: 860px; padding: 14px; border-radius: 12px; border: 1px solid var(--border); background: var(--card); color: var(--fg); }
.modal::backdrop { background: rgba(15, 23, 42, 0.55); backdrop-filter: blur(3px); }
.modal-bar { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 8px; margin-bottom: 10px; }
.modal-left, .modal-right { display: flex; align-items: center; gap: 7px; }
.modal-title { font-weight: 650; font-size: 14px; }
.modal-host { margin-bottom: 10px; }
.modal-host .stage { min-height: 460px; max-height: 640px; cursor: grab; }
.modal-host .stage.is-panning { cursor: grabbing; }
.modal-host .stage svg { max-height: 600px; width: 100%; height: 100%; }
"#;

const CLINNET_GALLERY_JS: &str = r##"(function () {
  const root = document.documentElement;
  const grid = document.getElementById("linnet-grid");
  const search = document.getElementById("linnet-search");
  const themeBtn = document.getElementById("linnet-theme");
  const modal = document.getElementById("linnet-modal");
  const modalTitle = document.getElementById("linnet-modal-title");
  const modalCounter = document.getElementById("linnet-modal-counter");
  const modalHost = document.getElementById("linnet-modal-host");
  const modalInspector = document.getElementById("linnet-modal-inspector");
  const modalPrev = document.getElementById("linnet-modal-prev");
  const modalNext = document.getElementById("linnet-modal-next");
  const modalClose = document.getElementById("linnet-modal-close");
  const zoomInBtn = document.getElementById("linnet-zoom-in");
  const zoomOutBtn = document.getElementById("linnet-zoom-out");
  const zoomFitBtn = document.getElementById("linnet-zoom-fit");
  let activeSection = "";
  let modalState = null;

  try {
    const saved = localStorage.getItem("linnest-theme");
    if (!root.dataset.theme && (saved === "dark" || saved === "light")) root.dataset.theme = saved;
  } catch (_) {}

  function visibleCards() {
    return Array.from(document.querySelectorAll(".card")).filter((c) => !c.hidden);
  }
  function applyFilters() {
    const q = search ? search.value.trim().toLowerCase() : "";
    document.querySelectorAll(".card").forEach((card) => {
      const sec = card.dataset.section || "";
      const hay = card.dataset.search || "";
      card.hidden = !((!activeSection || sec === activeSection) && (!q || hay.includes(q)));
    });
  }
  if (search) search.addEventListener("input", applyFilters);
  document.querySelectorAll(".pill[data-section]").forEach((pill) => {
    pill.addEventListener("click", () => {
      activeSection = pill.dataset.section || "";
      document.querySelectorAll(".pill[data-section]").forEach((p) => p.classList.toggle("is-active", p === pill));
      applyFilters();
    });
  });
  document.querySelectorAll(".col-btn[data-cols]").forEach((btn) => {
    btn.addEventListener("click", () => {
      if (grid) grid.style.setProperty("--cols", btn.dataset.cols);
      document.querySelectorAll(".col-btn").forEach((b) => b.classList.toggle("is-active", b === btn));
    });
  });
  function toggleTheme() {
    const dark = root.dataset.theme === "dark" || (!root.dataset.theme && window.matchMedia("(prefers-color-scheme: dark)").matches);
    const next = dark ? "light" : "dark";
    root.dataset.theme = next;
    try { localStorage.setItem("linnest-theme", next); } catch (_) {}
  }
  if (themeBtn) themeBtn.addEventListener("click", toggleTheme);

  function parseAnchor(el) {
    const a = el && el.closest("a[href], a[*|href]");
    if (!a) return null;
    const href = a.getAttribute("href") || a.getAttributeNS("http://www.w3.org/1999/xlink", "href") || "";
    if (!href.startsWith("#linnet-")) return null;
    const rest = href.slice("#linnet-".length);
    const q = rest.indexOf("?");
    const idPart = q >= 0 ? rest.slice(0, q) : rest;
    const dash = idPart.indexOf("-");
    if (dash < 0) return null;
    const kind = idPart.slice(0, dash);
    const id = idPart.slice(dash + 1);
    let extra = "";
    if (q >= 0) {
      try {
        const obj = JSON.parse(decodeURIComponent(rest.slice(q + 1)));
        const parts = Object.entries(obj)
          .filter(([k, v]) => v !== null && v !== undefined && k !== "source-hedge" && k !== "sink-hedge")
          .map(([k, v]) => k + "=" + (typeof v === "object" ? JSON.stringify(v) : v));
        if (parts.length) extra = " · " + parts.join(" · ");
      } catch (_) {}
    }
    return kind + " #" + id + extra;
  }
  function bindInspector(stage, getOut) {
    let pinned = false;
    stage.addEventListener("mouseover", (ev) => {
      if (pinned) return;
      const text = parseAnchor(ev.target);
      if (text) getOut().textContent = text;
    });
    stage.addEventListener("click", (ev) => {
      const text = parseAnchor(ev.target);
      if (text) {
        ev.preventDefault();
        pinned = true;
        getOut().textContent = "[pinned] " + text;
      } else if (pinned) {
        pinned = false;
        getOut().textContent = "Hover or click any edge, half-edge, or vertex to inspect metadata.";
      }
    });
  }

  function ensureBaseViewBox(svg) {
    if (!svg.dataset.origVb) {
      const vb = svg.getAttribute("viewBox");
      if (vb) svg.dataset.origVb = vb;
      else { const b = svg.getBBox(); svg.dataset.origVb = `${b.x} ${b.y} ${Math.max(b.width, 1)} ${Math.max(b.height, 1)}`; }
    }
    return svg.dataset.origVb.split(/[\s,]+/).map(Number);
  }
  function resetZoom() {
    if (!modalState) return;
    modalState.zoom = 1.0;
    const svg = modalState.stage.querySelector("svg");
    if (svg) {
      const [x, y, w, h] = ensureBaseViewBox(svg);
      svg.setAttribute("viewBox", `${x} ${y} ${w} ${h}`);
    }
    if (zoomFitBtn) zoomFitBtn.textContent = "100%";
  }
  function zoomModal(factor, cx, cy) {
    if (!modalState) return;
    const svg = modalState.stage.querySelector("svg");
    if (!svg) return;
    ensureBaseViewBox(svg);
    const next = Math.min(8, Math.max(0.4, modalState.zoom * factor));
    const ratio = modalState.zoom / next;
    modalState.zoom = next;
    const [vx, vy, vw, vh] = svg.getAttribute("viewBox").split(/[\s,]+/).map(Number);
    const r = svg.getBoundingClientRect();
    const fx = cx !== undefined && r.width > 0 ? (cx - r.left) / r.width : 0.5;
    const fy = cy !== undefined && r.height > 0 ? (cy - r.top) / r.height : 0.5;
    const nw = vw * ratio, nh = vh * ratio;
    svg.setAttribute("viewBox", `${(vx + (vw - nw) * fx).toFixed(3)} ${(vy + (vh - nh) * fy).toFixed(3)} ${nw.toFixed(3)} ${nh.toFixed(3)}`);
    if (zoomFitBtn) zoomFitBtn.textContent = Math.round(next * 100) + "%";
  }
  function restoreModal() {
    if (!modalState) return;
    resetZoom();
    if (modalState.cleanup) modalState.cleanup();
    modalState.slot.appendChild(modalState.stage);
    modalState = null;
  }
  function openModal(card) {
    restoreModal();
    const slot = card.querySelector(".stage-slot");
    const stage = card.querySelector(".stage");
    if (!slot || !stage) return;
    modalHost.innerHTML = "";
    modalHost.appendChild(stage);
    let dragging = false, lx = 0, ly = 0;
    const onWheel = (ev) => { ev.preventDefault(); zoomModal(ev.deltaY < 0 ? 1.15 : 1 / 1.15, ev.clientX, ev.clientY); };
    const onDown = (ev) => { if (ev.button !== 0 || ev.target.closest("a")) return; dragging = true; lx = ev.clientX; ly = ev.clientY; stage.classList.add("is-panning"); };
    const onMove = (ev) => {
      if (!dragging) return;
      const svg = stage.querySelector("svg");
      if (!svg) return;
      const dx = ev.clientX - lx, dy = ev.clientY - ly; lx = ev.clientX; ly = ev.clientY;
      const [vx, vy, vw, vh] = svg.getAttribute("viewBox").split(/[\s,]+/).map(Number);
      const r = svg.getBoundingClientRect();
      if (r.width > 0 && r.height > 0) svg.setAttribute("viewBox", `${(vx - dx * vw / r.width).toFixed(3)} ${(vy - dy * vh / r.height).toFixed(3)} ${vw} ${vh}`);
    };
    const onUp = () => { dragging = false; stage.classList.remove("is-panning"); };
    const onDbl = () => resetZoom();
    stage.addEventListener("wheel", onWheel, { passive: false });
    stage.addEventListener("pointerdown", onDown);
    window.addEventListener("pointermove", onMove);
    window.addEventListener("pointerup", onUp);
    stage.addEventListener("dblclick", onDbl);
    modalState = { card, slot, stage, zoom: 1.0, cleanup: () => { stage.removeEventListener("wheel", onWheel); stage.removeEventListener("pointerdown", onDown); window.removeEventListener("pointermove", onMove); window.removeEventListener("pointerup", onUp); stage.removeEventListener("dblclick", onDbl); } };
    const vis = visibleCards();
    modalTitle.textContent = card.querySelector("h2")?.textContent || "Diagram";
    modalCounter.textContent = `${vis.indexOf(card) + 1} / ${vis.length}`;
    resetZoom();
    if (!modal.open) modal.showModal();
  }
  function stepModal(delta) {
    if (!modalState) return;
    const vis = visibleCards();
    if (vis.length <= 1) return;
    openModal(vis[(vis.indexOf(modalState.card) + delta + vis.length) % vis.length]);
  }
  document.querySelectorAll(".card").forEach((card) => {
    const stage = card.querySelector(".stage");
    const inspector = card.querySelector(".inspector");
    bindInspector(stage, () => (modalState && modalState.card === card ? modalInspector : inspector));
    card.querySelector(".expand-btn")?.addEventListener("click", () => openModal(card));
    card.querySelector(".copy-svg-btn")?.addEventListener("click", async (ev) => {
      const svg = (modalState && modalState.card === card ? modalState.stage : stage).querySelector("svg");
      if (!svg) return;
      try { await navigator.clipboard.writeText(svg.outerHTML); const b = ev.currentTarget; b.textContent = "Copied"; setTimeout(() => { b.textContent = "Copy"; }, 1000); } catch (_) {}
    });
    card.querySelector(".dl-svg-btn")?.addEventListener("click", () => {
      const svg = (modalState && modalState.card === card ? modalState.stage : stage).querySelector("svg");
      if (!svg) return;
      const url = URL.createObjectURL(new Blob([svg.outerHTML], { type: "image/svg+xml;charset=utf-8" }));
      const a = document.createElement("a"); a.href = url; a.download = (card.querySelector("h2")?.textContent || "diagram") + ".svg"; a.click();
      setTimeout(() => URL.revokeObjectURL(url), 1000);
    });
  });
  modalPrev?.addEventListener("click", () => stepModal(-1));
  modalNext?.addEventListener("click", () => stepModal(1));
  zoomInBtn?.addEventListener("click", () => zoomModal(1.2));
  zoomOutBtn?.addEventListener("click", () => zoomModal(1 / 1.2));
  zoomFitBtn?.addEventListener("click", resetZoom);
  modalClose?.addEventListener("click", () => modal.close());
  modal?.addEventListener("close", restoreModal);
  modal?.addEventListener("click", (ev) => { if (ev.target === modal) modal.close(); });
  document.addEventListener("keydown", (ev) => {
    if (ev.target && /^(INPUT|TEXTAREA)$/.test(ev.target.tagName)) return;
    if (ev.key === "/" && search) { ev.preventDefault(); search.focus(); }
    else if (ev.key === "t" || ev.key === "T") toggleTheme();
    else if (modal?.open) {
      if (ev.key === "ArrowRight") { ev.preventDefault(); stepModal(1); }
      else if (ev.key === "ArrowLeft") { ev.preventDefault(); stepModal(-1); }
      else if (ev.key === "0") { ev.preventDefault(); resetZoom(); }
      else if (ev.key === "+" || ev.key === "=") { ev.preventDefault(); zoomModal(1.2); }
      else if (ev.key === "-") { ev.preventDefault(); zoomModal(1 / 1.2); }
    }
  });
})();
"##;

fn push_dependency_file(
    files: &mut Vec<PathBuf>,
    seen: &mut HashSet<PathBuf>,
    path: &Path,
) -> Result<()> {
    let canonical = canonicalize_existing(path)
        .with_context(|| format!("failed to resolve template dependency {}", path.display()))?;
    if seen.insert(canonical.clone()) {
        files.push(canonical);
    }
    Ok(())
}

fn folder_components(path: &Path) -> Vec<String> {
    path.parent()
        .map(|parent| {
            parent
                .components()
                .map(|component| component.as_os_str().to_string_lossy().into_owned())
                .collect()
        })
        .unwrap_or_default()
}

fn typst_string_literal(value: &str) -> String {
    format!("\"{}\"", escape_typst_string(value))
}

fn format_typst_array(items: &[String]) -> String {
    if items.is_empty() {
        "()".to_string()
    } else {
        let body = items
            .iter()
            .map(|item| typst_string_literal(item))
            .collect::<Vec<_>>()
            .join(", ");
        format!("({body},)")
    }
}

fn ensure_parent_dir(path: &Path) -> Result<()> {
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)
            .with_context(|| format!("failed to create directory {}", parent.display()))?;
    }
    Ok(())
}

fn insert_entry(node: &mut FolderNode, folders: &[String], entry: FigureEntry) {
    if folders.is_empty() {
        node.figures.push(entry);
    } else {
        let (head, tail) = folders.split_first().unwrap();
        let child = node.children.entry(head.clone()).or_default();
        insert_entry(child, tail, entry);
    }
}

fn write_folder_node(
    file: &mut File,
    node: &FolderNode,
    indent: usize,
    trailing_comma: bool,
) -> Result<()> {
    let indent_str = indent_spaces(indent);
    writeln!(file, "{indent_str}(")?;
    let field_indent = indent + 2;
    let field_str = indent_spaces(field_indent);
    write_figures_field(file, &node.figures, field_indent)?;
    let child_names: Vec<String> = node.children.keys().cloned().collect();
    writeln!(
        file,
        "{field_str}order: {},",
        format_typst_array(&child_names)
    )?;
    if child_names.is_empty() {
        writeln!(file, "{field_str}folders: (:),")?;
    } else {
        writeln!(file, "{field_str}folders: (")?;
        let key_indent = indent_spaces(field_indent + 2);
        for (child_name, child_node) in &node.children {
            write!(file, "{key_indent}{}: ", typst_string_literal(child_name))?;
            write_folder_node(file, child_node, field_indent + 4, true)?;
        }
        writeln!(file, "{field_str}),")?;
    }
    writeln!(
        file,
        "{indent_str}){}",
        if trailing_comma { "," } else { "" }
    )?;
    Ok(())
}

fn write_figures_field(file: &mut File, figures: &[FigureEntry], indent: usize) -> Result<()> {
    let indent_str = indent_spaces(indent);
    if figures.is_empty() {
        writeln!(file, "{indent_str}figures: (),")?
    } else {
        writeln!(file, "{indent_str}figures: (")?;
        let entry_indent = indent + 2;
        let entry_str = indent_spaces(entry_indent);
        for figure in figures {
            writeln!(
                file,
                "{entry_str}(path: {}, relative: {}, name: {},),",
                typst_string_literal(&figure.path),
                typst_string_literal(&figure.relative),
                typst_string_literal(&figure.name)
            )?;
        }
        writeln!(file, "{indent_str}),")?;
    }
    Ok(())
}

fn indent_spaces(indent: usize) -> String {
    " ".repeat(indent)
}

/// Parses key/value pairs split by the first equal sign.
///
/// This function will return an error if the argument contains no equals sign
/// or the key (before the equals sign) is empty.
fn parse_input_pair(raw: &str) -> Result<(String, String), String> {
    let (key, val) = raw
        .split_once('=')
        .ok_or("input must be a key and a value separated by an equal sign")?;
    let key = key.trim().to_owned();
    if key.is_empty() {
        return Err("the key was missing or empty".to_owned());
    }
    if key == "typst-fields" {
        return Err(
            "typst-fields is not supported by the V1 renderer; fields are always plain data"
                .to_owned(),
        );
    }
    let val = val.trim().to_owned();
    Ok((key, val))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn redraw_inputs_keep_cached_values_and_apply_overrides() {
        let cached = vec![
            ("theme".to_string(), "dark".to_string()),
            ("scale".to_string(), "1".to_string()),
        ];
        let overrides = vec![("scale".to_string(), "2".to_string())];

        assert_eq!(
            merge_inputs(&cached, &overrides),
            vec![
                ("scale".to_string(), "2".to_string()),
                ("theme".to_string(), "dark".to_string()),
            ]
        );
    }

    #[test]
    fn figure_named_grid_is_still_a_hash_dependency() {
        assert!(should_hash_template_dependency(Path::new("grid.typ")));
        assert!(should_hash_template_dependency(Path::new("fig-index.typ")));
        assert!(!should_hash_template_dependency(Path::new("figure.pdf")));
    }

    #[test]
    fn selected_template_tree_invalidates_figures_without_hashing_generated_outputs() -> Result<()>
    {
        let temp = tempfile::tempdir()?;
        let templates = temp.path().join("drawings/templates");
        let nested = templates.join("crates/linnest/typst/src/impl/draw.typ");
        fs::create_dir_all(nested.parent().unwrap())?;
        let figure = templates.join("figure.typ");
        let grid = templates.join("grid.typ");
        let index = templates.join("fig-index.typ");
        let wasm = templates.join("crates/linnest/typst/linnest.wasm");
        let pdf = templates.join("figure.pdf");
        let data = temp.path().join("graph.dot");
        for path in [&figure, &grid, &index, &nested, &wasm, &pdf, &data] {
            fs::write(path, "original")?;
        }
        let excluded = [grid.clone(), index.clone()];
        let mut dependencies = collect_template_dependency_files(&figure, &excluded)?;
        dependencies.sort();
        let mut expected = [&figure, &nested, &wasm]
            .into_iter()
            .map(|path| canonicalize_existing(path))
            .collect::<Result<Vec<_>>>()?;
        expected.sort();
        assert_eq!(dependencies, expected);
        let original = compute_hash(&data, &figure, &dependencies, &[], OutputFormat::Pdf)?;

        for path in [&grid, &index, &pdf] {
            fs::write(path, "regenerated")?;
        }
        assert_eq!(
            original,
            compute_hash(&data, &figure, &dependencies, &[], OutputFormat::Pdf)?
        );

        fs::write(&nested, "changed rendering implementation")?;
        let changed_source = compute_hash(&data, &figure, &dependencies, &[], OutputFormat::Pdf)?;
        assert_ne!(original, changed_source);
        fs::write(&wasm, "changed native implementation")?;
        assert_ne!(
            changed_source,
            compute_hash(&data, &figure, &dependencies, &[], OutputFormat::Pdf)?
        );
        Ok(())
    }

    #[test]
    fn palette_color_inputs_preserve_native_types() {
        for color in ["#abc", "#abcd", "#3d2645", "#3d264580"] {
            assert_eq!(
                typst_native_value(color),
                TypstValue::HexColor(color.to_owned())
            );
        }
        assert_eq!(
            typst_native_value("#graph-name"),
            TypstValue::String("#graph-name".to_owned())
        );
    }

    #[test]
    fn impred_inputs_are_typed_layout_fields_not_physics_options() -> Result<()> {
        let plan = FigurePlan {
            data_path: PathBuf::from("example.dot"),
            relative: PathBuf::from("processes/amplitudes/example.dot"),
            output_path: PathBuf::from("example.pdf"),
        };
        let mut inputs = vec![
            ("layout-algo".to_owned(), "impred".to_owned()),
            ("impred-steps".to_owned(), "1500".to_owned()),
            ("impred-step-scale".to_owned(), "1".to_owned()),
            ("impred-level".to_owned(), "false".to_owned()),
            ("impred-external-max-points".to_owned(), "2".to_owned()),
            ("momentum-arrows".to_owned(), "true".to_owned()),
        ];
        let mut expected_layout = vec![
            ("layout-algo", TypstValue::String("impred".into())),
            ("impred-steps", TypstValue::Integer(1500)),
            ("impred-step-scale", TypstValue::Integer(1)),
            ("impred-level", TypstValue::Bool(false)),
            ("impred-external-max-points", TypstValue::Integer(2)),
        ];
        for (key, value) in [
            ("impred-spacing", 2.4),
            ("impred-repulsion", 2.5),
            ("impred-attraction", 2.5),
            ("impred-parallel-balance", 1.25),
            ("impred-pull", 0.3),
            ("impred-pull-balance", 0.25),
            ("impred-pull-attachment", 4.5),
            ("impred-split-length-ratio", 1.5),
            ("impred-contract-chord-ratio", 1.25),
            ("impred-edge-clearance", 0.4),
            ("impred-node-edge-strength", 4.5),
            ("impred-edge-repulsion", 1.75),
        ] {
            inputs.push((key.to_owned(), value.to_string()));
            expected_layout.push((key, TypstValue::Float(value)));
        }
        let TypstValue::Dictionary(fields) = typed_dictionary([
            ("title", TypstValue::String(derive_title(&plan.relative))),
            (
                "layouts",
                TypstValue::Array(vec![typed_dictionary(expected_layout)]),
            ),
            (
                "style",
                typed_dictionary(Vec::<(String, TypstValue)>::new()),
            ),
            ("draw", typed_dictionary(Vec::<(String, TypstValue)>::new())),
            (
                "options",
                typed_dictionary([("momentum-arrows", TypstValue::Bool(true))]),
            ),
            (
                "elements",
                typed_dictionary([
                    ("graph", TypstValue::None),
                    ("nodes", TypstValue::Array(Vec::new())),
                    ("edges", TypstValue::Array(Vec::new())),
                    ("hedges", TypstValue::Array(Vec::new())),
                ]),
            ),
        ]) else {
            unreachable!()
        };
        assert_eq!(
            figure_render_config(&plan, &inputs)?,
            TypstConfig::new(fields)?
        );
        for (key, value) in [
            ("impred-steps", "1.5"),
            ("impred-step-scale", "1.5"),
            ("impred-level", "1.5"),
            ("impred-external-max-points", "2.5"),
            ("impred-pull", "blue"),
        ] {
            assert!(figure_render_config(&plan, &[(key.into(), value.into())]).is_err());
        }
        Ok(())
    }

    #[test]
    fn v1_config_rejects_typst_field_evaluation() {
        assert!(parse_input_pair("typst-fields=eval").is_err());
        let plan = FigurePlan {
            data_path: PathBuf::from("example.dot"),
            relative: PathBuf::from("processes/amplitudes/example.dot"),
            output_path: PathBuf::from("example.pdf"),
        };
        let error = figure_render_config(&plan, &[("typst-fields".to_owned(), "eval".to_owned())])
            .unwrap_err();

        assert!(
            error
                .to_string()
                .contains("not supported by the V1 renderer")
        );
    }

    #[test]
    fn output_format_resolves_from_extension_and_flag() {
        assert_eq!(OutputFormat::resolve(None, None), OutputFormat::Pdf);
        assert_eq!(
            OutputFormat::resolve(None, Some(Path::new("drawings.html"))),
            OutputFormat::Html
        );
        assert_eq!(
            OutputFormat::resolve(Some(OutputFormat::Pdf), Some(Path::new("drawings.html"))),
            OutputFormat::Pdf
        );
        assert_eq!(
            OutputFormat::resolve(Some(OutputFormat::Html), Some(Path::new("drawings.pdf"))),
            OutputFormat::Html
        );
    }

    #[test]
    fn style_dir_and_html_gallery_work_without_typst() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let styles = dir.path().join("styles/nested");
        fs::create_dir_all(&styles)?;
        fs::write(styles.join("a.typ"), "// style")?;
        fs::write(styles.join("b.wasm"), b"wasm")?;
        fs::write(styles.join("ignored.txt"), "skip")?;
        let found = collect_style_dir_files(&dir.path().join("styles"))?;
        assert_eq!(found.len(), 2);

        let svg_path = dir.path().join("figs/xs/g0.svg");
        fs::create_dir_all(svg_path.parent().unwrap())?;
        fs::write(
            &svg_path,
            r##"<?xml version="1.0"?><svg viewBox="0 0 10 10"><a href="#linnet-edge-0?%7B%22particle%22%3A%22g%22%7D"><rect width="5" height="5"/></a></svg>"##,
        )?;
        let out_html = dir.path().join("drawings.html");
        let meta = RunMetadata {
            root: dir.path().to_path_buf(),
            cwd: dir.path().to_path_buf(),
            build_dir: dir.path().to_path_buf(),
            figs_dir: dir.path().join("figs"),
            figure_template: dir.path().join("figure.typ"),
            grid_template: dir.path().join("grid.typ"),
            grid_output: out_html.clone(),
            fig_index_path: dir.path().join("fig-index.typ"),
            cache_file: dir.path().join("cache.json"),
            format: OutputFormat::Html,
            style_files: found,
            input: vec![("columns".into(), "3".into())],
            plans: Vec::new(),
            records: vec![FigureRecord {
                output_path: svg_path,
                relative: PathBuf::from("xs/g0.dot"),
            }],
        };
        write_html_gallery(&meta)?;
        let html = fs::read_to_string(&out_html)?;
        assert!(html.contains("<!doctype html>"));
        assert!(html.contains("style=\"--cols:3\""));
        assert!(html.contains("xs/g0.dot"));
        assert!(html.contains("#linnet-edge-0"));
        assert!(!html.contains("<?xml"));
        Ok(())
    }
}
