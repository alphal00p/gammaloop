//! The command line: `plan`, `drive`, `worker`, `merge`, `report`, `admission`, `gate`, `share`, `packed`. The same
//! text runs as `gammaloop-renorm <subcommand>` (this crate's binary, which
//! knows the synthetic back-end) and as `gammaloop renorm <subcommand>` (the
//! GammaLoop binary, which adds the back-ends that need the forest).

use std::path::PathBuf;

use clap::{Parser, Subcommand};
use eyre::{Result, eyre};

use crate::backend::Registry;
use crate::config::{Layout, RunConfig};
use crate::driver::{DriveEnd, DriveOptions, drive, plan_manifest};
use crate::worker::{WorkerOptions, run_worker};

/// The order loop of a renormalisation run on one or more nodes.
#[derive(Debug, Parser)]
#[command(name = "renorm", no_binary_name = true)]
pub struct RenormCli {
    #[command(subcommand)]
    pub cmd: RenormCmd,
}

/// Subcommands.
#[derive(Debug, Subcommand)]
pub enum RenormCmd {
    /// Plan the phases whose inputs exist (the first order) and copy a given configuration into the run directory
    /// LAST, when everything succeeded; prints chunks and units per phase.
    Plan {
        #[arg(long)]
        config: Option<PathBuf>,
        #[arg(long)]
        run: PathBuf,
    },
    /// Run the driver of one node until every phase is done or the stop
    /// rule fires (exit 0 complete, 3 stopped, 4 failed barrier, 5 units without a result, 6 paused by a stop flag).
    Drive {
        #[arg(long)]
        run: PathBuf,
        #[arg(long, default_value_t = 0)]
        node: usize,
        #[arg(long)]
        workers: Option<usize>,
        /// The worker command (argv, comma-separated); default: the
        /// configuration's, else this binary's `worker`.
        #[arg(long, value_delimiter = ',')]
        worker_cmd: Option<Vec<String>>,
    },
    /// A worker process (started by `drive`).
    Worker {
        #[arg(long)]
        run: PathBuf,
        #[arg(long)]
        node: usize,
        #[arg(long)]
        worker: usize,
    },
    /// Verify the results of a run (checksums, input hashes, coverage), or
    /// compare two runs by value (`--compare`).
    Merge {
        #[arg(long)]
        run: PathBuf,
        #[arg(long)]
        compare: Option<PathBuf>,
        /// Restrict the comparison to these unit ids (a file, one per line).
        #[arg(long)]
        units: Option<PathBuf>,
    },
    /// Write RUN/report.json and RUN/report.md.
    Report {
        #[arg(long)]
        run: PathBuf,
    },
    /// What memory admission does on a planned run, by the driver's own rules and nothing run: one round with every
    /// worker slot idle BEFORE the pilots (no stratum measured) and AFTER them (each stratum at its --peak), per
    /// worker count. JSON on stdout.
    Admission {
        #[arg(long)]
        run: PathBuf,
        /// Worker counts (repeatable; default the configuration's per_node).
        #[arg(long)]
        workers: Vec<usize>,
        /// A stratum's measured peak, `STRATUM=MB` (repeatable).
        #[arg(long)]
        peak: Vec<String>,
        /// The node's memory instead of the configuration's `node_mem_mb`.
        #[arg(long)]
        node_mem_mb: Option<f64>,
    },
    /// Judge a packed run from its packs alone, with the cuts that close its open graphs and the answers of its
    /// independent checkers: every pack read whole and checked, the classes against the seal (exit 0 accepted, 2 not).
    /// Writes the new folder OUT.
    Gate {
        #[arg(long)]
        run: PathBuf,
        /// A run over a cut of the run's root (repeatable).
        #[arg(long)]
        with: Vec<PathBuf>,
        /// A checker the run asks for, the sha256 of the program whose answers count and that of the table of accepted
        /// runs it had to read: NAME=PROGRAM_SHA256,TABLE_SHA256 (`none` for a checker without a table).
        #[arg(long)]
        checker: Vec<String>,
        /// The sha256 of the source of the second decider whose verdicts count, RUN/checks/second_decider/<class>.jsonl.
        /// Without it no graph passes that has a logarithm or the auxiliary mass in its constant.
        #[arg(long)]
        second_decider: Option<String>,
        /// The sha256 of the source of the program whose proofs by momentum conservation count,
        /// RUN/checks/conservation/<class>.jsonl (the command `conserve` of a `zside`; the `zside` of this repository has
        /// only `decide`, so another program has to write that file). With it a
        /// graph with retained groups at elements only passes if that program or the second decider and also the checker,
        /// in RUN/checks/element_groups/<class>.jsonl, say zero of each of them; without it none does.
        #[arg(long)]
        conservation: Option<String>,
        /// The verdict of the check of the sealed graphs, whose roster lies beside it ([`crate::packed::roster`]), and its
        /// sha256. Without it the verdict is one on a trial.
        #[arg(long, requires = "vertex_check_sha256")]
        vertex_check: Option<PathBuf>,
        #[arg(long, requires = "vertex_check")]
        vertex_check_sha256: Option<String>,
        /// The list of the graphs that a cut may close ([`crate::packed::supplement`]) and its sha256. Without it no
        /// cut closes a graph.
        #[arg(long, requires = "supplement_sha256")]
        supplement: Option<PathBuf>,
        #[arg(long, requires = "supplement")]
        supplement_sha256: Option<String>,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value_t = 16)]
        threads: usize,
    },
    /// Compute the units of a sealed list's tasks that have no pack in the store yet: one job of a packed run on a machine
    /// that nobody watches ([`crate::packed::share`]). Can be called again at any time. Exit 0 every unit has a pack, 5 some
    /// are open (named in the job's account), 6 stopped, 4 the machine or a setting failed by name, 1 refused before the
    /// start.
    Share {
        /// The job's own copy of the kit (config.toml, SEALED and what it names).
        #[arg(long)]
        run: PathBuf,
        /// The sha256 of the kit's file SEALED.
        #[arg(long)]
        sealed_sha256: String,
        /// The folder in common, absolute: SEALED, packs/, jobs/, class_stops/, STOP.
        #[arg(long)]
        store: PathBuf,
        /// The list of the units, relative to the kit: `task TAB unit`.
        #[arg(long)]
        units: PathBuf,
        /// This job's tasks: N or A-B.
        #[arg(long)]
        tasks: String,
        /// The name of the job's account, STORE/jobs/JOB.jsonl.
        #[arg(long)]
        job: String,
        #[arg(long)]
        workers: usize,
        /// The memory for the workers and their engines, MB.
        #[arg(long)]
        mem_mb: f64,
        /// The wall limit of a graph, s, in place of the kit's.
        #[arg(long)]
        wall: Option<f64>,
        /// The wall limit of a graph that was cut and runs again alone, s.
        #[arg(long)]
        second_wall: Option<f64>,
        /// The memory at which an engine process is ended, MB.
        #[arg(long)]
        guard_mb: Option<f64>,
        /// No unit is started later than this many seconds after the start.
        #[arg(long)]
        last_start: Option<f64>,
        /// Check everything, say which units are open, start and write nothing.
        #[arg(long)]
        look: bool,
        #[arg(long, value_delimiter = ',')]
        worker_cmd: Option<Vec<String>>,
    },
    /// The files of a packed run: make its inputs, look into its packs.
    #[command(subcommand)]
    Packed(crate::packed::cli::PackedCmd),
}

/// Runs a subcommand given its arguments (without the program name);
/// returns the process exit code.
pub fn main_with<I, S>(registry: &Registry, args: I) -> Result<i32>
where
    I: IntoIterator<Item = S>,
    S: Into<std::ffi::OsString> + Clone,
{
    main_with_prefix(registry, &["worker".to_owned()], args)
}

/// As [`main_with`]; `worker_prefix` is what follows this binary's path in
/// the default worker command (`["worker"]` here; the GammaLoop binary passes
/// its own, ending in `renorm worker`).
pub fn main_with_prefix<I, S>(registry: &Registry, worker_prefix: &[String], args: I) -> Result<i32>
where
    I: IntoIterator<Item = S>,
    S: Into<std::ffi::OsString> + Clone,
{
    let cli = RenormCli::try_parse_from(args).map_err(|e| eyre!("{e}"))?;
    run(registry, worker_prefix, cli.cmd)
}

/// This program's own worker command.
fn own_worker(prefix: &[String]) -> Result<Vec<String>> {
    let own = std::env::current_exe()?.to_string_lossy().into_owned();
    Ok(std::iter::once(own).chain(prefix.iter().cloned()).collect())
}

/// Runs a parsed subcommand.
pub fn run(registry: &Registry, worker_prefix: &[String], cmd: RenormCmd) -> Result<i32> {
    crate::numa::no_core_dumps();
    match cmd {
        RenormCmd::Packed(cmd) => crate::packed::cli::run(cmd),
        RenormCmd::Gate { run, with, checker, second_decider, conservation, vertex_check, vertex_check_sha256, supplement, supplement_sha256, out, threads } => {
            let cuts = with.iter().map(|c| crate::fsutil::run_root(c)).collect::<Result<Vec<_>>>()?;
            let mut checkers = std::collections::BTreeMap::new();
            for c in &checker {
                let (name, of) = c.split_once('=').ok_or_else(|| eyre!("--checker {c:?} has no NAME="))?;
                if checkers.insert(name.to_owned(), of.parse()?).is_some() {
                    return Err(eyre!("--checker {name} twice"));
                }
            }
            let check = vertex_check.zip(vertex_check_sha256);
            let sealed_graphs = check.map(|(path, sha256)| crate::packed::roster::SealedGraphs::read(&path, &sha256)).transpose()?;
            let listed = supplement.zip(supplement_sha256);
            let supplement = listed.map(|(path, sha256)| crate::packed::supplement::Supplement::read(&path, &sha256)).transpose()?;
            let judges = crate::packed::closing::Judges { checkers, second_decider, conservation, sealed_graphs, supplement };
            let v = crate::packed::gate::gate(registry, &crate::fsutil::run_root(&run)?, &cuts, &judges, &out, threads)?;
            println!("{}", serde_json::to_string_pretty(&v)?);
            Ok(if v.accepted { 0 } else { 2 })
        }
        RenormCmd::Share {
            run,
            sealed_sha256,
            store,
            units,
            tasks,
            job,
            workers,
            mem_mb,
            wall,
            second_wall,
            guard_mb,
            last_start,
            look,
            worker_cmd,
        } => {
            let task = |t: &str| t.parse::<u32>().map_err(|_| eyre!("--tasks {tasks:?}: N or A-B"));
            let tasks = match tasks.split_once('-') {
                Some((a, b)) => (task(a)?, task(b)?),
                None => (task(&tasks)?, task(&tasks)?),
            };
            let (code, end) = crate::packed::share::share(
                registry,
                &crate::packed::share::ShareOptions {
                    kit: crate::fsutil::run_root(&run)?,
                    sealed_sha256,
                    store,
                    units,
                    tasks,
                    job,
                    workers,
                    mem_mb,
                    wall_s: wall,
                    second_wall_s: second_wall,
                    guard_mb,
                    last_start_s: last_start,
                    look,
                    worker_cmd: Some(worker_cmd.map_or_else(|| own_worker(worker_prefix), Ok)?),
                },
            )?;
            println!("{end}");
            Ok(code)
        }
        RenormCmd::Plan { config, run } => {
            std::fs::create_dir_all(&run)?;
            let layout = Layout::new(&run);
            let text = config.map(std::fs::read_to_string).transpose()?;
            let cfg = text.as_deref().map_or_else(|| RunConfig::load(&run), RunConfig::parse)?;
            let backend = registry.create(&cfg.backend, &run)?;
            let phases = backend.phases()?;
            // one projection for every phase planned here
            let science = cfg.projection(backend.as_ref())?;
            for p in &phases {
                // a phase is planned here when its order's model exists (or none is made: order 1, or no phase of a lower
                // order) and its deps have passed their barriers
                let ready = p
                    .deps
                    .iter()
                    .all(|d| layout.merged_dir(d).join("barrier.json").exists())
                    && (p.order < 2 || layout.model(p.order).exists() || !phases.iter().any(|q| q.order < p.order));
                if !ready {
                    println!("{}: waits for {:?}", p.id, p.deps);
                    continue;
                }
                let inputs = crate::merge::phase_inputs(&layout, &cfg, &p.id, p.order, &phases)?;
                let (build, _) = crate::driver::run_build(backend.as_ref(), &cfg, &science)?;
                let m = plan_manifest(backend.as_ref(), &cfg, &layout, p, &inputs, &build, &science, 0)?;
                println!(
                    "{}: {} chunks, {} units, plan {}",
                    p.id,
                    m.header.chunks,
                    m.header.units,
                    &m.header.plan_hash[..16]
                );
            }
            if let Some(t) = text {
                crate::fsutil::write_atomic(&layout.config(), t.as_bytes())?;
            }
            Ok(0)
        }
        RenormCmd::Drive {
            run,
            node,
            workers,
            worker_cmd,
        } => {
            // the run's root in its one spelling, refused by name before anything is opened
            let run = crate::fsutil::run_root(&run)?;
            let cfg = RunConfig::load(&run)?;
            let worker_cmd = match worker_cmd {
                Some(c) => Some(c),
                None if cfg.workers.command.is_empty() => Some(own_worker(worker_prefix)?),
                None => None,
            };
            let end = drive(
                registry,
                &DriveOptions {
                    run_dir: run.clone(),
                    node,
                    workers,
                    worker_cmd,
                },
            )?;
            println!("{}", serde_json::to_string(&end)?);
            Ok(match end {
                DriveEnd::Complete => 0,
                DriveEnd::Stopped { .. } => 3,
                DriveEnd::Failed { .. } => 4,
                DriveEnd::Unfinished { .. } => 5,
                DriveEnd::Paused { .. } => 6,
            })
        }
        RenormCmd::Worker { run, node, worker } => {
            let run = crate::fsutil::run_root(&run)?;
            run_worker(
                registry,
                &WorkerOptions {
                    run_dir: run,
                    node,
                    worker,
                },
            )?;
            Ok(0)
        }
        RenormCmd::Merge {
            run,
            compare,
            units,
        } => match compare {
            None => {
                let checks = crate::merge::verify_run(registry, &run)?;
                println!("{}", serde_json::to_string_pretty(&checks)?);
                let bad = checks
                    .iter()
                    .any(|c| !c.corrupt_files.is_empty() || !c.complete);
                Ok(if bad { 2 } else { 0 })
            }
            Some(other) => {
                let set: Option<Vec<String>> = match units {
                    Some(p) => Some(
                        std::fs::read_to_string(p)?
                            .lines()
                            .map(str::to_owned)
                            .filter(|l| !l.is_empty())
                            .collect(),
                    ),
                    None => None,
                };
                let cmp = crate::merge::compare_runs(registry, &run, &other, set.as_deref())?;
                println!("{}", serde_json::to_string_pretty(&cmp)?);
                Ok(if cmp.differences.is_empty() && cmp.only_in_one == 0 {
                    0
                } else {
                    2
                })
            }
        },
        RenormCmd::Report { run } => {
            crate::report::write_report(registry, &run)?;
            println!("{}", run.join("report.md").display());
            Ok(0)
        }
        RenormCmd::Admission {
            run,
            workers,
            peak,
            node_mem_mb,
        } => {
            let mut peaks = std::collections::BTreeMap::new();
            for p in peak {
                let (s, mb) = p
                    .rsplit_once('=')
                    .ok_or_else(|| eyre!("--peak {p:?}: STRATUM=MB"))?;
                let mb: f64 = mb.parse().map_err(|e| eyre!("--peak {p:?}: {e}"))?;
                if !mb.is_finite() || mb <= 0.0 {
                    return Err(eyre!("--peak {p:?}: a peak must be positive and finite"));
                }
                peaks.insert(s.to_owned(), mb);
            }
            if node_mem_mb.is_some_and(|m| !m.is_finite()) {
                return Err(eyre!("--node-mem-mb: not a finite number"));
            }
            let workers = if workers.is_empty() {
                vec![RunConfig::load(&run)?.workers.per_node]
            } else {
                workers
            };
            let doc = crate::driver::admission_report(&run, &workers, &peaks, node_mem_mb)?;
            println!("{}", serde_json::to_string_pretty(&doc)?);
            Ok(0)
        }
    }
}
