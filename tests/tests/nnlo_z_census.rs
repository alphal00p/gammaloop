//! Census of every NNLO e+ e- > Z*/gamma* > t t~ master graph with a Z current
//! under the NDR-Larin Lorentz scheme, up to its projected-4D CFF integrand: UV
//! forest admission, Lorentz lowering, Vakint integration and CFF construction,
//! without evaluators or threshold counterterms.
//!
//! Symbol registration serializes threads on Symbolica's global state, so the
//! masters are split over separate test processes, one shard each. Each master
//! is preprocessed alone, so one failure does not hide another. Each shard
//! writes its rows to its own `nnlo_z_census_report/<kind>.shard_<shard>.jsonl`
//! in the test artifacts, next to the DOT form of each master. After its
//! workers join, a shard merges the shard files present into
//! `<kind>.jsonl`, replaced atomically, so the last shard to finish leaves the
//! full census there.
//!
//! `GL_CENSUS_GRAPHS=GL253,...` restricts a shard to the named masters, and
//! `GL_CENSUS_LOG=<directive>` sets the display directive before generation.
//! The masters in [`UNFINISHED`] are only preprocessed when named there.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::Write;
use std::path::Path;
use std::time::Instant;

use color_eyre::Result;
use color_eyre::eyre::eyre;
use gammaloop_integration_tests::{get_test_cli, get_tests_workspace_path};
use gammalooprs::processes::{CrossSection, DotExportSettings, ProcessCollection};
use parking_lot::Mutex;
use rayon::iter::{IntoParallelIterator, ParallelIterator};
use serde_json::json;
use tempfile::NamedTempFile;

const SHARDS: usize = 6;
const THREADS: usize = 4;

/// Masters whose preprocessing does not finish: the projected-4D canonical
/// projection of the interference master `GL253` runs for hours.
const UNFINISHED: [&str; 1] = ["GL253"];

/// The production stage that rejected a graph, from its error chain.
fn stage(error: &str) -> &'static str {
    if error.contains("NDR-Larin Lorentz scheme") {
        "lorentz-admission"
    } else if error.contains("scheme policy") || error.contains("on-shell/OS component") {
        "uv-admission"
    } else if error.contains("denominator certificate")
        || error.contains("point-binding certificate")
        || error.contains("to CFF")
    {
        "projected-cff"
    } else if error.contains("while integrating") || error.to_lowercase().contains("vakint") {
        "vakint"
    } else {
        "other"
    }
}

/// The quark-loop placement of the beam currents, read from the DOT form: each
/// photon or Z leaving a beam vertex lands on a fermion cycle; both on one cycle
/// is a non-singlet current, on two cycles a singlet (closed-loop) current.
fn current_class(dot: &str) -> String {
    let field = |line: &str, key: &str| {
        line.split_once(&format!("{key}=\""))
            .and_then(|(_, rest)| rest.split_once('"'))
            .map(|(value, _)| value.to_owned())
    };
    let mut beam = BTreeSet::new();
    let mut edges = Vec::new();
    for line in dot.lines().map(str::trim) {
        if let Some((node, rest)) = line.split_once('[')
            && !node.contains("->")
            && (rest.contains("interaction=\"V_98\"") || rest.contains("interaction=\"V_107\""))
        {
            beam.insert(node.trim().to_owned());
        }
        if let Some((ends, attributes)) = line.split_once('[')
            && let Some((from, to)) = ends.split_once("->")
            && let Some(particle) = field(attributes, "particle")
        {
            let node = |end: &str| end.trim().split(':').next().unwrap_or_default().to_owned();
            edges.push((node(from), node(to), particle));
        }
    }
    let quark =
        |particle: &str| ["u", "d", "s", "c", "b", "t"].contains(&particle.trim_end_matches('~'));
    let mut parent = BTreeMap::<String, String>::new();
    fn find(parent: &BTreeMap<String, String>, node: &str) -> String {
        let mut node = node.to_owned();
        while let Some(next) = parent.get(&node)
            && *next != node
        {
            node = next.clone();
        }
        node
    }
    for (from, to, _) in edges.iter().filter(|(_, _, particle)| quark(particle)) {
        let (a, b) = (find(&parent, from), find(&parent, to));
        parent.entry(a.clone()).or_insert_with(|| a.clone());
        parent.entry(b.clone()).or_insert_with(|| b.clone());
        if a != b {
            parent.insert(a, b);
        }
    }
    let mut cycle_flavours = BTreeMap::<String, BTreeSet<String>>::new();
    for (from, _, particle) in edges.iter().filter(|(_, _, particle)| quark(particle)) {
        cycle_flavours
            .entry(find(&parent, from))
            .or_default()
            .insert(particle.trim_end_matches('~').to_owned());
    }
    let currents = edges
        .iter()
        .filter(|(_, _, particle)| particle == "a" || particle == "Z")
        .filter_map(|(from, to, particle)| {
            let target = match (beam.contains(from), beam.contains(to)) {
                (true, false) => to,
                (false, true) => from,
                _ => return None,
            };
            let cycle = find(&parent, target);
            Some((particle.clone(), cycle))
        })
        .collect::<Vec<_>>();
    let describe = |cycle: &String| {
        cycle_flavours
            .get(cycle)
            .map(|flavours| flavours.iter().cloned().collect::<Vec<_>>().join(""))
            .unwrap_or_else(|| "?".to_owned())
    };
    match currents.as_slice() {
        [(a, first), (b, second)] if first == second => {
            format!("non-singlet[{a}{b}@{}]", describe(first))
        }
        [(a, first), (b, second)] => {
            let mut parts = [
                format!("{a}@{}", describe(first)),
                format!("{b}@{}", describe(second)),
            ];
            parts.sort();
            format!("singlet[{}|{}]", parts[0], parts[1])
        }
        _ => format!("unclassified({} currents)", currents.len()),
    }
}

fn census(kind: &str, shard: usize) -> Result<()> {
    let state = get_tests_workspace_path().join(format!("nnlo_z_census_{kind}_{shard}"));
    let output = get_tests_workspace_path().join("nnlo_z_census_report");
    fs::create_dir_all(&output)?;
    let rows_path = output.join(format!("{kind}.shard_{shard}.jsonl"));

    let mut cli = get_test_cli(
        Some("epem_ttx_nnlo_z_census.toml".into()),
        &state,
        None,
        true,
    )?;
    if let Ok(directive) = std::env::var("GL_CENSUS_LOG") {
        cli.run_command(&format!(
            "set global kv global.display_directive={directive}"
        ))?;
    }
    let started = Instant::now();
    cli.run_command(&format!("run {kind}"))?;
    let generation_seconds = started.elapsed().as_secs_f64();

    let process = &cli.state.process_list.processes[0];
    let ProcessCollection::CrossSections(cross_sections) = &process.collection else {
        return Err(eyre!("expected a cross section"));
    };
    let [(_, cross_section)] = cross_sections.iter().collect::<Vec<_>>()[..] else {
        return Err(eyre!("expected one integrand"));
    };
    let masters = cross_section
        .supergraphs
        .iter()
        .filter(|supergraph| supergraph.graph.is_group_master)
        .collect::<Vec<_>>();
    let dot_settings = DotExportSettings {
        combine_diagrams: false,
        with_uv: false,
        output_full_numerator: false,
        split_xs_by_initial_states: false,
        do_gamma_algebra: false,
        do_color_algebra: false,
        include_autogenerated_fields: true,
    };
    // A grouped master carries its members' overall factor; alone, it keeps
    // its finalized cuts and threshold candidates and forms its own group.
    let pending = masters
        .iter()
        .enumerate()
        .filter(
            |(index, supergraph)| match std::env::var("GL_CENSUS_GRAPHS") {
                Ok(names) => names.split(',').any(|name| name == supergraph.graph.name),
                Err(_) => {
                    index % SHARDS == shard && !UNFINISHED.contains(&supergraph.graph.name.as_str())
                }
            },
        )
        .map(|(_, supergraph)| {
            let mut graph = supergraph.graph.clone();
            graph.finalized_cuts = supergraph.finalized_cuts.clone();
            graph.finalized_topology_threshold_candidates =
                supergraph.topology_threshold_candidates.clone();
            graph.group_id = None;
            graph.is_group_master = false;
            graph
        })
        .collect::<Vec<_>>();
    println!(
        "{kind}: generated {} graphs, {} masters, in {generation_seconds:.1} s; shard {shard} has {}",
        cross_section.supergraphs.len(),
        masters.len(),
        pending.len(),
    );

    let model = &cli.state.model;
    let definition = &process.definition;
    let generation = &cli.cli_settings.global.generation;
    let runtime = &cli.default_runtime_settings;
    // Only this shard writes its file, one whole row per locked write.
    let rows_file = Mutex::new(File::create(&rows_path)?);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(THREADS)
        .stack_size(256 * 1024 * 1024)
        .build()?;
    pool.install(|| {
        pending.into_par_iter().try_for_each(|graph| -> Result<()> {
            let name = graph.name.clone();
            let dot = graph.dot_serialize(&dot_settings);
            let class = current_class(&dot);
            fs::write(output.join(format!("{kind}_{name}.dot")), &dot)?;
            let started = Instant::now();
            let result =
                CrossSection::from_graph_list(name.clone(), vec![graph]).and_then(|mut single| {
                    single.preprocess(model, definition, generation, runtime.into(), &pool)
                });
            let seconds = started.elapsed().as_secs_f64();
            let (stage, error) = match result {
                Ok(reports) if reports.is_empty() => ("no-selected-cut", None),
                Ok(_) => ("ok", None),
                Err(error) => {
                    let error = format!("{error:?}");
                    (stage(&error), Some(error))
                }
            };
            println!("{kind} {name}: {class} {stage} in {seconds:.1} s");
            let row = json!({
                "kind": kind,
                "graph": name,
                "class": class,
                "stage": stage,
                "seconds": seconds,
                "error": error,
            });
            rows_file.lock().write_all(format!("{row}\n").as_bytes())?;
            Ok(())
        })
    })?;
    rows_file.into_inner().sync_all()?;
    merge_shards(&output, kind)
}

/// Concatenates the shard files of `kind` in shard order into
/// `<kind>.jsonl`, replacing it atomically.
fn merge_shards(output: &Path, kind: &str) -> Result<()> {
    let mut merged = NamedTempFile::new_in(output)?;
    for shard in 0..SHARDS {
        let path = output.join(format!("{kind}.shard_{shard}.jsonl"));
        if path.exists() {
            merged.write_all(&fs::read(path)?)?;
        }
    }
    merged.persist(output.join(format!("{kind}.jsonl")))?;
    Ok(())
}

macro_rules! census_shards {
    ($($name:ident = ($kind:literal, $shard:literal)),* $(,)?) => {$(
        #[test]
        #[ignore = "NNLO Z census: generates the three-loop forward graphs and preprocesses a shard of the masters"]
        fn $name() -> Result<()> {
            census($kind, $shard)
        }
    )*};
}

census_shards!(
    zz_shard_0 = ("zz", 0),
    zz_shard_1 = ("zz", 1),
    zz_shard_2 = ("zz", 2),
    zz_shard_3 = ("zz", 3),
    zz_shard_4 = ("zz", 4),
    zz_shard_5 = ("zz", 5),
    gamma_z_shard_0 = ("gamma_z", 0),
    gamma_z_shard_1 = ("gamma_z", 1),
    gamma_z_shard_2 = ("gamma_z", 2),
    gamma_z_shard_3 = ("gamma_z", 3),
    gamma_z_shard_4 = ("gamma_z", 4),
    gamma_z_shard_5 = ("gamma_z", 5),
);
