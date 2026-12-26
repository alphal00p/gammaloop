//! The cost tracker, the stop rule and the status file of a
//! node (every `status_interval_s`, 10 minutes by default).

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;
use std::time::Instant;

use eyre::{Result, WrapErr};
use serde::{Deserialize, Serialize};

use crate::config::{Layout, StopRuleSection};
use crate::fsutil::{now_s, read_checked_lines, utc_stamp, utc_stamp_of, write_json_atomic};
use crate::manifest::Manifest;
use crate::phase::Lane;

/// One finished unit, as the driver records it (`records/<phase>/node<k>.jsonl`).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct UnitRecord {
    pub phase: String,
    pub item: String,
    pub chunk: String,
    pub unit: String,
    pub class: String,
    pub stratum: String,
    pub node: usize,
    pub worker: usize,
    pub lane: Lane,
    pub wall_s: f64,
    pub cpu_s: f64,
    /// MB; `None`: unmeasured (a worker that ended before its slot's first memory sample: never zero).
    #[serde(default)]
    pub peak_rss_mb: Option<f64>,
    /// What the driver observed: `values` (a result), `failed` (the evaluation returned a failure:
    /// [`crate::backend::UnitFailure`]) or `killed` (the worker died or was killed while it ran the unit).
    pub kind: String,
    pub checks_pass: bool,
    /// Taken from the spill of an earlier attempt (not evaluated again).
    pub resumed: bool,
    pub t_end: f64,
    /// For `failed` and `killed`: the cause as observed (the failure's stage and text, the guard that killed, the
    /// worker's exit status or signal; `unknown` where nothing more is known). Never inferred from `kind`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cause: Option<String>,
}

/// A directory's entries; `None` only when it does not exist (an operating-system error is no absence).
fn read_dir_or_none(dir: &std::path::Path) -> Result<Option<std::fs::ReadDir>> {
    match std::fs::read_dir(dir) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        r => r.map(Some).wrap_err_with(|| format!("the records {}", dir.display())),
    }
}

/// Reads all records of a phase (every node).
pub fn read_records(layout: &Layout, phase: &str) -> Result<Vec<UnitRecord>> {
    let mut out = Vec::new();
    let dir = layout.records_dir(phase);
    if let Some(rd) = read_dir_or_none(&dir)? {
        let mut paths: Vec<PathBuf> = rd.flatten().map(|e| e.path()).collect();
        paths.sort();
        for p in paths {
            let (lines, _) = read_checked_lines(&p)?;
            for l in lines {
                out.push(serde_json::from_str(&l)?);
            }
        }
    }
    Ok(out)
}

/// The valid checked lines of `path` from byte `from` up to its last line end, and the byte after that end. A line
/// still being written is left for the next call.
fn new_lines(path: &std::path::Path, from: u64) -> Result<(Vec<String>, u64)> {
    use std::io::{Read, Seek, SeekFrom};
    let what = || format!("the records {}", path.display());
    let mut f = std::fs::File::open(path).wrap_err_with(what)?;
    let len = f.metadata().wrap_err_with(what)?.len();
    if len < from {
        return Err(eyre::eyre!("{}: {len} bytes, {from} were read before", what()));
    }
    f.seek(SeekFrom::Start(from)).wrap_err_with(what)?;
    let mut bytes = Vec::new();
    f.read_to_end(&mut bytes).wrap_err_with(what)?;
    let end = bytes.iter().rposition(|b| *b == b'\n').map_or(0, |i| i + 1);
    let (lines, _) = crate::fsutil::checked_lines_in(&bytes[..end]);
    Ok((lines, from + end as u64))
}

/// A decision of the stop rule.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct StopDecision {
    pub phase: String,
    pub stratum: String,
    pub planned: usize,
    pub done: usize,
    pub mean_s: f64,
    pub projection_s: f64,
    pub budget_s: f64,
    pub tolerance: f64,
    pub utc: String,
}

#[derive(Debug, Clone, Default, Serialize)]
struct StratumStats {
    planned: usize,
    model_mean_s: f64,
    done: usize,
    mean_s: f64,
    p50_s: f64,
    p99_s: f64,
    max_s: f64,
    core_s: f64,
    peak_rss_mb_max: f64,
    projection_s: f64,
    /// Time of attempts killed by the watchdog or the RSS guard, or ended
    /// by a crash (charged to the stratum).
    killed_s: f64,
    killed: usize,
}

/// Per-stratum measured times of a phase, from every node's records.
pub struct Tracker {
    layout: Layout,
    phase: String,
    planned: BTreeMap<String, (usize, f64)>,
    /// unit -> (stratum, wall_s, peak RSS, kind, checks_pass)
    units: BTreeMap<String, (String, f64, f64, String, bool)>,
    /// stratum -> (killed attempts, their seconds, their peak RSS)
    killed: BTreeMap<String, (usize, f64, f64)>,
    /// stratum -> (finished units, the sum of their peaks, the largest)
    peaks: BTreeMap<String, (usize, f64, f64)>,
    /// The bytes of each records file read so far.
    offsets: BTreeMap<PathBuf, u64>,
    max_rss_seen_mb: f64,
    /// The largest sum of the workers' resident memory sampled on this node.
    pub max_node_rss_mb: f64,
}

impl Tracker {
    pub fn new(layout: &Layout, phase: &str, manifest: &Manifest) -> Tracker {
        let mut planned: BTreeMap<String, (usize, f64)> = BTreeMap::new();
        for c in &manifest.chunks {
            let e = planned.entry(c.stratum.clone()).or_default();
            e.0 += c.units.len();
            e.1 += c.predicted_s;
        }
        Tracker {
            layout: layout.clone(),
            phase: phase.to_owned(),
            planned,
            units: BTreeMap::new(),
            killed: BTreeMap::new(),
            peaks: BTreeMap::new(),
            offsets: BTreeMap::new(),
            max_rss_seen_mb: 0.0,
            max_node_rss_mb: 0.0,
        }
    }

    /// Reads the new records of every node: of each file only the bytes after the last whole line read before.
    pub fn refresh(&mut self) -> Result<()> {
        let Some(rd) = read_dir_or_none(&self.layout.records_dir(&self.phase))? else {
            return Ok(());
        };
        for e in rd.flatten() {
            let p = e.path();
            let from = self.offsets.get(&p).copied().unwrap_or(0);
            let (lines, to) = new_lines(&p, from)?;
            for l in &lines {
                let r: UnitRecord = serde_json::from_str(l)?;
                if r.resumed {
                    continue;
                }
                if r.kind == "killed" || r.kind == "failed" {
                    let e = self.killed.entry(r.stratum.clone()).or_default();
                    e.0 += 1;
                    e.1 += r.wall_s;
                    e.2 = e.2.max(r.peak_rss_mb.unwrap_or(0.0));
                    continue;
                }
                let peak = r.peak_rss_mb.unwrap_or(0.0);
                let e = self.peaks.entry(r.stratum.clone()).or_default();
                *e = (e.0 + 1, e.1 + peak, e.2.max(peak));
                self.units.insert(r.unit.clone(), (r.stratum, r.wall_s, peak, r.kind, r.checks_pass));
            }
            self.offsets.insert(p, to);
        }
        Ok(())
    }

    /// An RSS sample of a worker.
    pub fn observe_rss(&mut self, mb: f64) {
        self.max_rss_seen_mb = self.max_rss_seen_mb.max(mb);
    }

    /// The largest RSS measured for a FINISHED unit of a stratum, any node; `None` before the first. A killed or
    /// failed record never gives a stratum its peak.
    pub fn stratum_peak_mb(&self, stratum: &str) -> Option<f64> {
        self.peaks.get(stratum).map(|p| p.2)
    }

    /// The mean of the peaks of the finished units of a stratum, any node; `None` before the first.
    pub fn stratum_mean_mb(&self, stratum: &str) -> Option<f64> {
        self.peaks.get(stratum).map(|p| p.1 / p.0 as f64)
    }

    fn stats(&self) -> BTreeMap<String, StratumStats> {
        let mut out: BTreeMap<String, StratumStats> = BTreeMap::new();
        let mut times: BTreeMap<String, Vec<f64>> = BTreeMap::new();
        for (s, (n, pred)) in &self.planned {
            let e = out.entry(s.clone()).or_default();
            e.planned = *n;
            e.model_mean_s = if *n > 0 { pred / *n as f64 } else { 0.0 };
        }
        for (s, w, rss, _, _) in self.units.values() {
            times.entry(s.clone()).or_default().push(*w);
            let e = out.entry(s.clone()).or_default();
            e.peak_rss_mb_max = e.peak_rss_mb_max.max(*rss);
        }
        for (s, mut t) in times {
            t.sort_by(f64::total_cmp);
            let e = out.entry(s).or_default();
            e.done = t.len();
            e.core_s = t.iter().sum();
            e.mean_s = e.core_s / t.len() as f64;
            let q = |f: f64| t[((t.len() as f64 - 1.0) * f).round() as usize];
            e.p50_s = q(0.5);
            e.p99_s = q(0.99);
            e.max_s = *t.last().unwrap_or(&0.0);
        }
        for (s, (n, secs, rss)) in &self.killed {
            let e = out.entry(s.clone()).or_default();
            e.killed = *n;
            e.killed_s = *secs;
            e.core_s += secs;
            e.peak_rss_mb_max = e.peak_rss_mb_max.max(*rss);
        }
        for e in out.values_mut() {
            // every second spent on the stratum, killed attempts included,
            // per finished unit
            e.projection_s = e.core_s / e.done.max(1) as f64 * e.planned as f64;
        }
        out
    }

    /// The strata whose projection exceeds their budget share by more than
    /// the tolerance after at least `min_fraction` of their units.
    pub fn check_stop_rule(&self, rule: &StopRuleSection) -> Vec<StopDecision> {
        let mut out = Vec::new();
        for (s, st) in self.stats() {
            let Some(budget) = rule.budget_s.get(&s) else {
                continue;
            };
            let need = (rule.min_fraction * st.planned as f64).ceil().max(1.0) as usize;
            if st.done + st.killed >= need && st.projection_s > (1.0 + rule.tolerance) * budget {
                out.push(StopDecision {
                    phase: self.phase.clone(),
                    stratum: s.clone(),
                    planned: st.planned,
                    done: st.done,
                    mean_s: st.mean_s,
                    projection_s: st.projection_s,
                    budget_s: *budget,
                    tolerance: rule.tolerance,
                    utc: utc_stamp(),
                });
            }
        }
        out
    }

    fn failures(&self) -> BTreeMap<String, usize> {
        let mut f = BTreeMap::new();
        for (_, _, _, kind, pass) in self.units.values() {
            if kind != "values" {
                *f.entry(kind.clone()).or_default() += 1;
            } else if !pass {
                *f.entry("check_failed".to_owned()).or_default() += 1;
            }
        }
        f
    }
}

/// Writes `status/node<k>.json`.
pub struct StatusWriter {
    node: usize,
    interval_s: f64,
    workers: usize,
    start: Instant,
    last: Option<Instant>,
    seq: u64,
    busy_s: f64,
    phase: String,
    heavy: usize,
    quarantined: usize,
    stopped: BTreeSet<String>,
    budget_core_h: f64,
    /// The reason the stop rule is off, if it is.
    pub stop_rule_off: Option<String>,
    /// Why the drive starts nothing now, if it does not.
    pub hold: Option<String>,
}

impl StatusWriter {
    pub fn new(_layout: &Layout, node: usize, interval_s: f64, workers: usize) -> StatusWriter {
        StatusWriter {
            node,
            interval_s,
            workers,
            start: Instant::now(),
            last: None,
            seq: 0,
            busy_s: 0.0,
            phase: String::new(),
            heavy: 0,
            quarantined: 0,
            stopped: BTreeSet::new(),
            budget_core_h: 0.0,
            stop_rule_off: None,
            hold: None,
        }
    }

    pub fn set_budget(&mut self, core_h: f64) {
        self.budget_core_h = core_h;
    }

    pub fn set_phase(&mut self, phase: &str, _m: &Manifest) {
        self.phase = phase.to_owned();
    }

    /// Seconds a worker spent on an item.
    pub fn busy(&mut self, s: f64) {
        self.busy_s += s;
    }

    pub fn update_from_scan(
        &mut self,
        heavy: usize,
        quarantined: usize,
        stopped: &BTreeSet<String>,
    ) {
        self.heavy = heavy;
        self.quarantined = quarantined;
        self.stopped = stopped.clone();
    }

    /// Writes when the interval has passed since the last write.
    pub fn maybe_write(&mut self, layout: &Layout, t: &Tracker) -> Result<()> {
        if self
            .last
            .is_none_or(|l| l.elapsed().as_secs_f64() >= self.interval_s)
        {
            self.write_now(layout, Some(t))?;
        }
        Ok(())
    }

    /// Writes now.
    pub fn write_now(&mut self, layout: &Layout, t: Option<&Tracker>) -> Result<()> {
        self.seq += 1;
        self.last = Some(Instant::now());
        let wall = self.start.elapsed().as_secs_f64();
        let (strata, failures, max_rss) = match t {
            Some(t) => (
                serde_json::to_value(t.stats())?,
                serde_json::to_value(t.failures())?,
                t.max_rss_seen_mb,
            ),
            None => (serde_json::json!({}), serde_json::json!({}), 0.0),
        };
        // projected finish of the phase on this node's workers
        let mut remaining_s = 0.0;
        if let Some(t) = t {
            for st in t.stats().values() {
                let mean = if st.done > 0 {
                    st.mean_s
                } else {
                    st.model_mean_s
                };
                remaining_s += mean * (st.planned.saturating_sub(st.done)) as f64;
            }
        }
        let nodes = 1.0_f64.max(1.0);
        let finish = now_s() + remaining_s / (self.workers as f64 * nodes);
        let v = serde_json::json!({
            "schema": "gammaloop-renorm.status/1",
            "node": self.node,
            "seq": self.seq,
            "utc": utc_stamp(),
            "phase": self.phase,
            "workers": self.workers,
            "wall_s": wall,
            "allocated_core_h": wall * self.workers as f64 / 3600.0,
            "busy_core_h": self.busy_s / 3600.0,
            "budget_core_h": self.budget_core_h,
            "strata": strata,
            "heavy_lane": self.heavy,
            "quarantined": self.quarantined,
            "failures_by_kind": failures,
            "max_worker_rss_mb": max_rss,
            "max_node_rss_mb": t.map(|t| t.max_node_rss_mb).unwrap_or(0.0),
            "stop_rule_off": self.stop_rule_off,
            "hold": self.hold,
            "stopped_strata": self.stopped,
            "projected_finish_utc": utc_stamp_of(finish),
        });
        write_json_atomic(&layout.status(self.node), &v)
    }
}
