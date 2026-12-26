//! The gate of a packed run: every pack of the plan read whole and judged from its bytes, units side by side, then the
//! classes against the seal, with the cuts that close open graphs and the answers of the independent checkers.
//!
//! It takes nothing from the run's result files, claims or marks, which only save the drives repeated scans. The plan is
//! made again from the index and the configuration and compared with the run's; each unit's pack is read whole (every
//! digest) and judged by the back-end's own checks ([`UnitEvaluator::checks`]) for exactly the unit of the new plan; the
//! records a control unit compared are compared once more here ([`UnitEvaluator::compare_again`]);
//! the verdicts go through the accounting of the classes into the back-end's barrier, which writes its files into the
//! gate's folder. If the run has closed its phase, its account must say the same. Every cut is a run of its own and is
//! judged in the same way, and by the same programs, checkers and settings ([`crate::backend::Backend::judged_by`]). What
//! passes then is decided class by class in [`super::closing`]. What the gate takes over unchecked, the back-end names
//! ([`crate::backend::Backend::taken_over`]) and the verdict repeats.
//!
//! The folder of a gate, which gets its name when all is written: `verdict.json` ([`Verdict`]), which names every other
//! file there with its sha256, so that it stands for all of them; `not_passed.tsv` (class and reason, a line for each
//! reason); `held_graphs.tsv` (the graphs with retained groups); `held_groups.tsv` (each of these groups,
//! [`super::closing::held_groups`]); `second_values.tsv` (the graphs that need a second value, with the runs that say so,
//! where the value is and whether it was compared); `supplement_graphs.tsv` (the graphs that a cut closes, with the reason confirmed for
//! each, their failed runs, the two runs of their value and the switches, [`super::supplement`]);
//! `passed_packs.tsv` (every main pack of the classes that pass, in the run and in the cuts, with what its values are:
//! only these may be summed; of a trial it is `passed_packs_of_a_trial.tsv`, and nothing may be);
//! and for each run a folder `run<n>` with `units.tsv` (every unit with what was found and the digest of its graphs),
//! `control_pairs.tsv` (the two runs of every control comparison, [`super::closing::control_pairs`]) and the barrier's
//! files.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};

use super::account::Account;
use super::closing::{Checker, ClosingRun, ClosingUnit, HELD_GROUPS, Judges, close_classes, control_pairs, held_groups, second_values_table};
use super::flags::State;
use super::roster::SealedGraphsNamed;
use super::second::withdrawn;
use super::source::Index;
use super::supplement::{SupplementNamed, table as supplement_table};
use super::unit::{Again, EVERY_COMPARISON, EVERY_GRAPH, EVERY_REPEAT, FOR_CLOSING, ForClosing, INDEX_INPUT, Kind, PART_INPUT, PackedPayload};
use crate::backend::{Backend, BarrierContext, NamedFile, Registry, UnitEvaluator, UnitOutcome, UnitSpec, WorkerContext};
use crate::chunkfile::UnitResult;
use crate::config::{Layout, RunConfig};
use crate::fsutil::{sha256_file, sha256_hex, utc_stamp, write_atomic};
use crate::phase::{Gathered, class_sums};

pub const GATE_SCHEMA: &str = "gammaloop-renorm.gate/7";

/// What the gate found of a unit.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
pub enum Found {
    /// The pack is the unit's and every check holds.
    Good,
    /// The pack is the unit's and some checks do not hold (graphs without a result, for the most part).
    Open,
    /// The pack is damaged, not the unit's, or refused by the back-end.
    Refused,
    /// No pack.
    Absent,
}

/// What the gate found of one run by itself.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct RunVerdict {
    pub run: PathBuf,
    pub phase: String,
    pub plan_hash: String,
    /// The files directly in the run's folder with their sha256: its configuration and what the back-end froze in it.
    pub files: BTreeMap<String, String>,
    /// The run's inputs by name, with the sha256 of each file.
    pub inputs: BTreeMap<String, String>,
    /// What judges its values, the same for every run here ([`crate::backend::Backend::judged_by`]).
    pub judged_by: BTreeMap<String, String>,
    pub seal_sha256: String,
    pub chunk_table_sha256: String,
    /// Of a cut: the seal and the chunk table its graphs were taken from.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cut_from: Option<[String; 2]>,
    /// The units of the plan by what was found; every kind is there.
    pub units: BTreeMap<Found, usize>,
    /// Packs in the run's folder that belong to no unit of the plan, and those set aside by a worker.
    pub foreign_packs: Vec<String>,
    pub set_aside: usize,
    /// The number of control comparisons that stand between two runs on one node, by class: only of values computed here.
    pub same_host: BTreeMap<String, usize>,
    pub checks: BTreeMap<String, bool>,
    pub notes: BTreeMap<String, String>,
}

/// The verdict on a run and the cuts given with it.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Verdict {
    pub schema: String,
    pub utc: String,
    /// sha256 of the program that judged.
    pub program_sha256: String,
    /// What the values of the packs are, and so what a sum of them is ([`crate::backend::Backend::values_of`]).
    pub values_of: BTreeMap<String, String>,
    /// Why the verdict is one on a trial: its graphs are a cut or a sample, no class is whole, and nothing is accepted.
    #[serde(deserialize_with = "Option::deserialize")]
    pub trial: Option<String>,
    /// The run, then its cuts.
    pub runs: Vec<RunVerdict>,
    /// The checkers asked for, each with the program whose answers count and the table it had to read.
    pub checkers: BTreeMap<String, Checker>,
    /// The source of the second decider whose verdicts count, and how many graphs of a class have retained groups, by
    /// their state, whether the class passes or not (`held_graphs.tsv` names them).
    #[serde(deserialize_with = "Option::deserialize")]
    pub second_decider: Option<String>,
    /// The source of `zside conserve` whose proofs count at the elements of a graph ([`super::element`]); without one no
    /// graph passes that has retained groups at elements only.
    #[serde(deserialize_with = "Option::deserialize")]
    pub conservation: Option<String>,
    /// The check of the sealed graphs with which the packs' graphs were compared; without one the verdict is on a trial.
    #[serde(deserialize_with = "Option::deserialize")]
    pub sealed_graphs: Option<SealedGraphsNamed>,
    /// The list of graphs that a cut may close; without one no cut closes any.
    #[serde(deserialize_with = "Option::deserialize")]
    pub supplement: Option<SupplementNamed>,
    pub held: BTreeMap<String, BTreeMap<State, usize>>,
    /// How many graphs of each of these classes, in the run and its cuts, have a value and a clean record: every coloured
    /// element clean in both mass states, no flag and no retained group ([`super::flags::Flags::clean`]). With the held
    /// ones they are the graphs that the seal has of the class, unless a graph is open or has a flag that no group explains.
    pub clean: BTreeMap<String, usize>,
    /// The classes of the run's stages that pass, those the seal has as empty, and the others with their number of
    /// reasons (`not_passed.tsv` names them).
    pub passed: usize,
    pub empty: usize,
    pub not_passed: BTreeMap<String, usize>,
    pub taken_over_unchecked: Vec<String>,
    /// Every other file of the gate's folder with its sha256. `passed_packs.tsv` gives the sha256 of every pack.
    pub files: BTreeMap<String, String>,
    /// Every class of the seal's stages that ran passes, every check of every run holds, and it is no trial.
    pub accepted: bool,
}

struct Judged {
    found: Found,
    sha256: String,
    why: String,
    outcome: Option<UnitOutcome>,
    /// Of a control unit whose pack is the unit's: the gate's own comparisons, or why there are none.
    compared: Result<BTreeMap<String, Again>, String>,
}

impl Judged {
    /// The unit as the closing sees it: a failed check is a fault, unless it only says that single graphs are open or not
    /// equal to another run of them, which the closing names.
    fn for_closing(&self, unit: &UnitSpec) -> Result<ClosingUnit> {
        let p = PackedPayload::of(unit)?;
        let (mut fault, mut closing) = (Some(self.why.clone()), ForClosing::default());
        if let Some(outcome) = &self.outcome {
            let failed: Vec<&str> =
                outcome.failed_checks().into_iter().filter(|c| ![EVERY_GRAPH, EVERY_COMPARISON, EVERY_REPEAT].contains(c)).collect();
            fault = (!failed.is_empty()).then(|| format!("failed: {}", failed.join(", ")));
            let UnitOutcome::Values { record, .. } = outcome;
            closing = serde_json::from_value(record[FOR_CLOSING].clone()).wrap_err_with(|| format!("unit {}: {FOR_CLOSING}", unit.id))?;
        }
        let pack = p.pack_path();
        let compared = self.compared.clone();
        Ok(ClosingUnit { unit: unit.id.clone(), kind: p.kind, chunk: p.chunk, pack, sha256: self.sha256.clone(), fault, closing, compared })
    }
}

/// `work`: a folder that does not exist, for the comparisons.
fn judge(eval: &dyn UnitEvaluator, run_dir: &Path, unit: &UnitSpec, work: &Path) -> Result<Judged> {
    let p = PackedPayload::of(unit)?;
    let path = p.pack_path();
    let none = || Ok(BTreeMap::new());
    let file = match std::fs::read(run_dir.join(&path)) {
        Ok(b) => NamedFile { sha256: sha256_hex(&b), len: b.len() as u64, path },
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            return Ok(Judged { found: Found::Absent, sha256: String::new(), why: "no pack".into(), outcome: None, compared: none() });
        }
        Err(e) => return Err(e).wrap_err(path),
    };
    let sha256 = file.sha256.clone();
    let refused = |why: String| Judged { found: Found::Refused, sha256: sha256.clone(), why, outcome: None, compared: none() };
    Ok(match eval.checks(unit, "", &[file]) {
        Ok(Ok(outcome)) => {
            let why = outcome.failed_checks().join(", ");
            let found = if why.is_empty() { Found::Good } else { Found::Open };
            let compared = if p.kind == Kind::Control { eval.compare_again(unit, work).map_err(|e| format!("{e:#}")) } else { none() };
            if work.exists() {
                std::fs::remove_dir_all(work).wrap_err_with(|| format!("removing {}", work.display()))?;
            }
            Judged { found, sha256, why, outcome: Some(outcome), compared }
        }
        Ok(Err(failure)) => refused(failure.to_string()),
        Err(fault) => refused(fault.to_string()),
    })
}

/// The packs in `RUN/packs` that are none of `planned`, and the number of those set aside.
fn other_packs(run_dir: &Path, planned: &BTreeSet<String>) -> Result<(Vec<String>, usize)> {
    let dir = run_dir.join("packs");
    let (mut foreign, mut aside) = (Vec::new(), 0);
    if !dir.is_dir() {
        return Ok((foreign, aside));
    }
    for f in crate::driver::files_below(&dir)? {
        let rel = f.strip_prefix(run_dir)?.to_string_lossy().into_owned();
        if rel.contains(".aside.") {
            aside += 1;
        } else if !planned.contains(&rel) {
            foreign.push(rel);
        }
    }
    foreign.sort();
    Ok((foreign, aside))
}

/// Judges the run in `run_dir` by itself with `threads` threads and writes the new folder `out`. Beside the verdict the
/// units for the closing, the account the gate made, and the back-end.
fn judge_run(registry: &Registry, run_dir: &Path, out: &Path, threads: usize) -> Result<(RunVerdict, ClosingRun, Account, Box<dyn Backend>)> {
    std::fs::create_dir(out).wrap_err_with(|| format!("the new folder {}", out.display()))?;
    let cfg = RunConfig::load(run_dir)?;
    let layout = Layout::new(run_dir);
    let backend = registry.create(&cfg.backend, run_dir)?;
    let science = cfg.projection(backend.as_ref())?;
    let phases = backend.phases()?;
    let [phase] = &phases[..] else { return Err(eyre!("the gate judges a run of one phase, not of {}", phases.len())) };
    let inputs = crate::merge::phase_inputs(&layout, &cfg, &phase.id, phase.order, &phases)?;
    if inputs.contains_key(PART_INPUT) {
        return Err(eyre!("REFUSED [PartOfTheUnits] the run is over some of the units ({PART_INPUT}): it has no control units and no account; graphs that are to be judged are cut out into a root of their own"));
    }
    let (build, _) = crate::driver::recorded_build(&layout, backend.as_ref(), &cfg, &science)?;
    let plan_hash = crate::driver::plan_hash_of(backend.as_ref(), &science, &layout, phase, &inputs, &build)?;
    let plan = crate::driver::make_plan(backend.as_ref(), &cfg, &layout, phase, &inputs, &plan_hash)?.manifest;
    // compared as text: a number read from a file need not be the one written, to the last bit
    let of_the_run = std::fs::read_to_string(layout.manifest(&phase.id)).unwrap_or_default();
    let mut checks = BTreeMap::from([("the_plan_made_again_is_the_run_s".to_owned(), plan.to_text()? == of_the_run)]);

    let units: Vec<&UnitSpec> = plan.chunks.iter().flat_map(|c| &c.units).collect();
    let (next, judged) = (AtomicUsize::new(0), Mutex::new(Vec::with_capacity(units.len())));
    // an evaluator is one thread's
    let work = || -> Result<()> {
        let backend = registry.create(&cfg.backend, run_dir)?;
        let eval = backend.open_worker(&WorkerContext {
            run_dir,
            node: 0,
            worker: 0,
            order: phase.order,
            model: None,
            inputs: &inputs,
            engine_wall_limit_s: cfg.limits.engine_wall_limit_s,
            engine_second_wall_limit_s: cfg.limits.engine_second_wall_limit_s,
            engine_rss_guard_mb: cfg.limits.engine_rss_guard_mb,
        })?;
        loop {
            let n = next.fetch_add(1, Ordering::Relaxed);
            let Some(unit) = units.get(n) else { break };
            let j = judge(eval.as_ref(), run_dir, unit, &out.join(format!("compare{n}"))).wrap_err_with(|| format!("unit {}", unit.id))?;
            judged.lock().expect("no panic holds the lock").push((unit.id.clone(), j));
        }
        Ok(())
    };
    std::thread::scope(|s| -> Result<()> {
        let all: Vec<_> = (0..threads.clamp(1, units.len().max(1))).map(|_| s.spawn(work)).collect();
        all.into_iter().try_for_each(|t| t.join().map_err(|_| eyre!("a thread of the gate died"))?)
    })?;
    let judged: BTreeMap<String, Judged> = judged.into_inner().expect("the threads ended").into_iter().collect();
    if judged.len() != units.len() {
        return Err(eyre!("{} of {} units judged", judged.len(), units.len()));
    }

    let mut found: BTreeMap<Found, usize> =
        [Found::Good, Found::Open, Found::Refused, Found::Absent].into_iter().map(|f| (f, 0)).collect();
    let mut table = "unit\tfound\tpack_sha256\tdots_sha256\twhy\n".to_owned();
    let mut gathered = Gathered::default();
    let index = inputs.get(INDEX_INPUT).ok_or_else(|| eyre!("the run has no input {INDEX_INPUT}"))?;
    let mut closing = ClosingRun { dir: run_dir.to_path_buf(), index: Index::read(index)?, units: BTreeMap::new() };
    for u in &units {
        let j = &judged[&u.id];
        *found.entry(j.found).or_default() += 1;
        let (name, why) = (serde_json::to_value(j.found)?, one_line(&j.why));
        let of = j.for_closing(u)?;
        table.push_str(&format!("{}\t{}\t{}\t{}\t{why}\n", u.id, name.as_str().unwrap_or_default(), j.sha256, of.closing.dots_sha256));
        closing.units.entry(u.class.clone()).or_default().push(of);
        if let Some(outcome) = &j.outcome {
            let r = UnitResult {
                unit: u.id.clone(),
                stratum: u.stratum.clone(),
                loops: u.loops,
                outcome: outcome.clone(),
                store: Vec::new(),
                content_sha: None,
            };
            gathered.add(&u.id, &r)?;
        }
    }
    write_atomic(&out.join("units.tsv"), table.as_bytes())?;
    let (pairs, same_host) = control_pairs(&closing);
    write_atomic(&out.join("control_pairs.tsv"), pairs.as_bytes())?;
    let sums = class_sums(backend.as_ref(), &plan, &gathered, &BTreeMap::new())?;
    let barrier = backend.barrier(&BarrierContext {
        run_dir,
        phase,
        sums: &sums,
        out_dir: out,
        inputs: &inputs,
        store: &out.join("store.jsonl"),
        result_files: &[],
        engine_wall_limit_s: cfg.limits.engine_wall_limit_s,
        barrier_memory_max_mb: cfg.limits.barrier_memory_max_mb,
    })?;
    checks.extend(barrier.checks);
    let read = |path: &Path| -> Result<Account> {
        serde_json::from_slice(&std::fs::read(path)?).wrap_err_with(|| format!("{}", path.display()))
    };
    let mine = read(barrier.outputs.get("account").ok_or_else(|| eyre!("the back-end's barrier makes no account"))?)?;
    let mut notes = barrier.notes;
    let closed = layout.merged_dir(&phase.id).join("outputs").join("account.json");
    if closed.exists() {
        // the reasons of open classes may be worded otherwise: a drive knows of marks, the gate only of packs
        let without = |a: Account| Account { open: a.open.into_keys().map(|c| (c, Vec::new())).collect(), ..a };
        checks.insert("the_run_s_account_is_the_gate_s".to_owned(), without(read(&closed)?) == without(mine.clone()));
    } else {
        notes.insert("run_s_account".to_owned(), "none: the run has not closed its phase".to_owned());
    }
    let planned = units.iter().map(|u| Ok(PackedPayload::of(u)?.pack_path())).collect::<Result<BTreeSet<String>>>()?;
    let (foreign_packs, set_aside) = other_packs(run_dir, &planned)?;
    checks.insert("no_foreign_pack".to_owned(), foreign_packs.is_empty());
    let verdict = RunVerdict {
        run: run_dir.to_path_buf(),
        phase: phase.id.clone(),
        plan_hash,
        files: sha256_of_files(run_dir, false)?,
        judged_by: backend.judged_by(&inputs)?,
        inputs: inputs
            .iter()
            .map(|(name, path)| Ok((name.clone(), sha256_file(path).wrap_err_with(|| format!("the input {name}, {}", path.display()))?)))
            .collect::<Result<_>>()?,
        seal_sha256: closing.index.seal_sha256.clone(),
        chunk_table_sha256: closing.index.chunk_table_sha256.clone(),
        cut_from: closing.index.cut_from.clone(),
        units: found,
        foreign_packs,
        set_aside,
        same_host,
        checks,
        notes,
    };
    Ok((verdict, closing, mine, backend))
}

/// The sha256 of the files in `dir` by their relative paths, with those in its folders or without.
fn sha256_of_files(dir: &Path, below: bool) -> Result<BTreeMap<String, String>> {
    let mut out = BTreeMap::new();
    for e in std::fs::read_dir(dir)? {
        let path = e?.path();
        let name = path.file_name().unwrap_or_default().to_string_lossy().into_owned();
        if path.is_file() {
            out.insert(name, sha256_file(&path)?);
        } else if below && path.is_dir() {
            out.extend(sha256_of_files(&path, true)?.into_iter().map(|(f, s)| (format!("{name}/{f}"), s)));
        }
    }
    Ok(out)
}

/// `text` as it stands in a table of the gate.
pub fn one_line(text: &str) -> String {
    text.replace(['\t', '\n'], " ")
}

/// What judges the values of the run in `run_dir` ([`Backend::judged_by`]) and what they are ([`Backend::values_of`]): the
/// same for a run and what closes its graphs, so that no sample does.
fn judged_by(registry: &Registry, run_dir: &Path) -> Result<BTreeMap<String, String>> {
    let cfg = RunConfig::load(run_dir)?;
    let backend = registry.create(&cfg.backend, run_dir)?;
    let phases = backend.phases()?;
    let [phase] = &phases[..] else { return Err(eyre!("the gate judges a run of one phase, not of {}", phases.len())) };
    let mut by = backend.judged_by(&crate::merge::phase_inputs(&Layout::new(run_dir), &cfg, &phase.id, phase.order, &phases)?)?;
    by.extend(backend.values_of().into_iter().map(|(what, is)| (format!("values_of {what}"), is)));
    Ok(by)
}

/// Judges the run `run_dir` together with the runs over cuts of its root `cuts`, with `threads` threads, and writes the
/// new folder `out`, which is `<out>.part` until everything is in it. `judges`: whose answers count, for every checker the
/// run asks for.
///
/// # Errors
///
/// `out` or its `.part` exists; a checker the run asks for that is not given, or one it does not ask for; a second decider
/// that was withdrawn; a run of more than one phase; a cut of something else, or one with other checkers, another comparing
/// program, another plan, other settings of its records or other values; a check of the sealed graphs that is of another
/// seal or of other values; a supplement to another run; an input or a pack that cannot be read. A bad pack, a missing or a
/// negative answer is no error: it is found, and the verdict is negative.
pub fn gate(registry: &Registry, run_dir: &Path, cuts: &[PathBuf], judges: &Judges, out: &Path, threads: usize) -> Result<Verdict> {
    let asked: BTreeSet<String> = registry.create(&RunConfig::load(run_dir)?.backend, run_dir)?.checkers().into_iter().collect();
    if asked != judges.checkers.keys().cloned().collect() {
        let given: Vec<&String> = judges.checkers.keys().collect();
        return Err(eyre!("REFUSED [Checkers] the run asks for the checkers {asked:?}, given are {given:?}"));
    }
    if let Some((decider, why)) = judges.second_decider.as_deref().and_then(|d| Some((d, withdrawn(d)?))) {
        return Err(eyre!("REFUSED [Withdrawn] the second decider {decider}: {why}"));
    }
    let by = judged_by(registry, run_dir)?;
    for cut in cuts {
        let theirs = judged_by(registry, cut)?;
        let differ: BTreeSet<&String> = by.keys().chain(theirs.keys()).filter(|k| by.get(*k) != theirs.get(*k)).collect();
        if !differ.is_empty() {
            return Err(eyre!("REFUSED [JudgedOtherwise] {}: another {differ:?} than the run's", cut.display()));
        }
    }
    let named = out;
    let mut part = named.as_os_str().to_owned();
    part.push(".part");
    let out = Path::new(&part);
    if named.exists() {
        return Err(eyre!("{} exists", named.display()));
    }
    std::fs::create_dir(out).wrap_err_with(|| format!("the new folder {} (one that is there is of a gate that runs or did not end)", out.display()))?;
    let (first, base, account, backend) = judge_run(registry, run_dir, &out.join("run0"), threads)?;
    let (mut verdicts, mut runs) = (vec![first], vec![base]);
    for (n, cut) in cuts.iter().enumerate() {
        let (v, r, _, _) = judge_run(registry, cut, &out.join(format!("run{}", n + 1)), threads)?;
        verdicts.push(v);
        runs.push(r);
    }
    let values_of = backend.values_of();
    if let Some(sealed) = &judges.sealed_graphs {
        sealed.is_of(&runs[0].index.origin(), &values_of)?;
    }
    if let Some(s) = &judges.supplement {
        s.is_of(&runs[0].index, &verdicts[0].inputs)?;
    }
    let closed = close_classes(&runs, judges)?;
    write_atomic(&out.join("second_values.tsv"), second_values_table(&closed.second_values).as_bytes())?;
    write_atomic(&out.join("supplement_graphs.tsv"), supplement_table(&closed.from_cuts).as_bytes())?;
    let mut lacks = closed.lacks;
    // the classes of the run's stages that have no unit in it: left out when it was planned
    for (class, reasons) in &account.open {
        lacks.entry(class.clone()).or_insert_with(|| reasons.clone());
    }
    for class in &account.not_indexed {
        lacks.entry(class.clone()).or_insert_with(|| vec!["left out when the index was built".to_owned()]);
    }
    // a run that is not in order lets no class pass
    let of_the_runs: Vec<String> = verdicts
        .iter()
        .flat_map(|v| v.checks.iter().filter(|(_, holds)| !**holds).map(|(c, _)| format!("{}: the check {c} does not hold", v.run.display())))
        .collect();
    lacks.values_mut().for_each(|why| why.extend(of_the_runs.iter().cloned()));
    let trial = match (&verdicts[0].cut_from, values_of.get("sample")) {
        (_, Some(sample)) => Some(format!("a sample: {sample}")),
        (Some([seal, _]), None) => Some(format!("the graphs are cut out of the seal {seal}")),
        (None, None) if judges.sealed_graphs.is_none() => Some("the gate was given no check of the sealed graphs".to_owned()),
        (None, None) => None,
    };
    let of = values_of.iter().map(|(k, v)| format!("{k}={v}")).collect::<Vec<_>>().join("; ");
    let (mut reasons, mut packs) = ("class\treason\n".to_owned(), "class\trun\tunit\tpack\tsha256\tvalues_of\n".to_owned());
    for (class, why) in &lacks {
        for w in why {
            reasons.push_str(&format!("{class}\t{}\n", one_line(w)));
        }
        for r in runs.iter().filter(|_| why.is_empty()) {
            for u in r.units.get(class).into_iter().flatten().filter(|u| u.kind == Kind::Main) {
                packs.push_str(&format!("{class}\t{}\t{}\t{}\t{}\t{}\n", r.dir.display(), u.unit, u.pack, u.sha256, one_line(&of)));
            }
        }
    }
    write_atomic(&out.join("not_passed.tsv"), reasons.as_bytes())?;
    write_atomic(&out.join(if trial.is_some() { "passed_packs_of_a_trial.tsv" } else { "passed_packs.tsv" }), packs.as_bytes())?;
    let (mut held, mut table) = (BTreeMap::<String, BTreeMap<State, usize>>::new(), "class\tstate\tgroups\trun\tgraph\trecord_sha256\n".to_owned());
    for (r, class) in runs.iter().flat_map(|r| lacks.keys().map(move |c| (r, c))) {
        let units = r.units.get(class).into_iter().flatten().filter(|u| u.kind == Kind::Main);
        for (graph, h) in units.flat_map(|u| &u.closing.held) {
            let state = h.state();
            *held.entry(class.clone()).or_default().entry(state).or_default() += 1;
            let name = serde_json::to_value(state)?;
            let (name, groups, dir) = (name.as_str().unwrap_or_default(), h.groups.len(), r.dir.display());
            table.push_str(&format!("{class}\t{name}\t{groups}\t{dir}\t{graph}\t{}\n", h.record_sha256));
        }
    }
    write_atomic(&out.join("held_graphs.tsv"), table.as_bytes())?;
    let mut table = HELD_GROUPS.to_owned();
    for (r, class) in runs.iter().flat_map(|r| lacks.keys().map(move |c| (r, c))) {
        table.push_str(&held_groups(r, class, judges)?);
    }
    write_atomic(&out.join("held_groups.tsv"), table.as_bytes())?;
    let main = |class: &str| runs.iter().flat_map(|r| r.units.get(class)).flatten().filter(|u| u.kind == Kind::Main).map(|u| u.closing.clean).sum();
    let clean: BTreeMap<String, usize> = lacks.keys().map(|c| (c.clone(), main(c))).collect();
    let passed = lacks.values().filter(|w| w.is_empty()).count();
    let not_passed: BTreeMap<String, usize> = lacks.into_iter().filter(|(_, w)| !w.is_empty()).map(|(c, w)| (c, w.len())).collect();
    let verdict = Verdict {
        schema: GATE_SCHEMA.to_owned(),
        utc: utc_stamp(),
        program_sha256: sha256_file(Path::new("/proc/self/exe"))?,
        accepted: passed > 0 && not_passed.is_empty() && of_the_runs.is_empty() && trial.is_none(),
        values_of,
        trial,
        runs: verdicts,
        checkers: judges.checkers.clone(),
        second_decider: judges.second_decider.clone(),
        conservation: judges.conservation.clone(),
        sealed_graphs: judges.sealed_graphs.as_ref().map(super::roster::SealedGraphs::named),
        supplement: judges.supplement.as_ref().map(|s| s.named(&closed.from_cuts)),
        held,
        clean,
        passed,
        empty: account.empty.len(),
        not_passed,
        taken_over_unchecked: backend.taken_over(),
        files: sha256_of_files(out, true)?,
    };
    write_atomic(&out.join("verdict.json"), (serde_json::to_string_pretty(&verdict)? + "\n").as_bytes())?;
    std::fs::rename(out, named).wrap_err_with(|| format!("naming {}", named.display()))?;
    Ok(verdict)
}
