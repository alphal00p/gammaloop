//! `report`: the run report (`RUN/report.json`) from the files of the run: manifests, records,
//! events, markers, barriers, status files.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

use eyre::Result;
use serde_json::{Value, json};

use crate::backend::Registry;
use crate::config::{Layout, RunConfig};
use crate::fsutil::{read_checked_lines, read_json, utc_stamp, write_atomic, write_json_atomic};
use crate::manifest::Manifest;
use crate::status::read_records;

/// planned, predicted s, times, peak RSS, failures by kind
type StratumAcc = (usize, f64, Vec<f64>, f64, BTreeMap<String, usize>);

fn quantile(t: &[f64], f: f64) -> f64 {
    if t.is_empty() {
        return 0.0;
    }
    t[((t.len() as f64 - 1.0) * f).round() as usize]
}

fn list_json(dir: &Path) -> Vec<Value> {
    let mut v = Vec::new();
    if let Ok(rd) = std::fs::read_dir(dir) {
        let mut ps: Vec<_> = rd.flatten().map(|e| e.path()).collect();
        ps.sort();
        for p in ps {
            if let Ok(x) = read_json::<Value>(&p) {
                v.push(x);
            }
        }
    }
    v
}

/// Writes the report and returns its JSON.
pub fn write_report(registry: &Registry, run_dir: &Path) -> Result<Value> {
    let cfg = RunConfig::load(run_dir)?;
    let backend = registry.create(&cfg.backend, run_dir)?;
    let layout = Layout::new(run_dir);
    let mut phases = Vec::new();
    let mut busy_s = 0.0;
    for phase in backend.phases()? {
        let manifest = Manifest::read(&layout.manifest(&phase.id)).ok();
        let records = read_records(&layout, &phase.id)?;
        let mut per: BTreeMap<String, StratumAcc> = BTreeMap::new();
        if let Some(m) = &manifest {
            for c in &m.chunks {
                let e = per.entry(c.stratum.clone()).or_default();
                e.0 += c.units.len();
                e.1 += c.predicted_s;
            }
        }
        let mut seen = std::collections::BTreeSet::new();
        for r in records.iter().filter(|r| !r.resumed) {
            busy_s += r.wall_s;
            let e = per.entry(r.stratum.clone()).or_default();
            if seen.insert(r.unit.clone()) {
                e.2.push(r.wall_s);
            }
            e.3 = e.3.max(r.peak_rss_mb.unwrap_or(0.0));
            let k = if r.kind != "values" {
                r.kind.clone()
            } else if !r.checks_pass {
                "check_failed".into()
            } else {
                continue;
            };
            *e.4.entry(k).or_default() += 1;
        }
        let mut strata = serde_json::Map::new();
        for (s, (planned, pred, mut t, rss, fails)) in per {
            t.sort_by(f64::total_cmp);
            let done = t.len();
            let core: f64 = t.iter().sum();
            strata.insert(
                s,
                json!({
                    "planned": planned, "done": done,
                    "model_mean_s": if planned > 0 { pred / planned as f64 } else { 0.0 },
                    "mean_s": if done > 0 { core / done as f64 } else { 0.0 },
                    "p50_s": quantile(&t, 0.5), "p99_s": quantile(&t, 0.99), "max_s": t.last().copied().unwrap_or(0.0),
                    "core_s": core, "peak_rss_mb_max": rss, "failures": fails,
                }),
            );
        }
        let barrier: Option<Value> =
            read_json(&layout.merged_dir(&phase.id).join("barrier.json")).ok();
        phases.push(json!({
            "phase": phase.id, "order": phase.order,
            "chunks": manifest.as_ref().map(|m| m.header.chunks),
            "units": manifest.as_ref().map(|m| m.header.units),
            "strata": strata,
            "barrier": barrier,
            "heavy_lane": list_json(&layout.marks_dir(&phase.id, "heavy")),
            "quarantine": list_json(&layout.marks_dir(&phase.id, "quarantine")),
            "bisections": list_json(&layout.marks_dir(&phase.id, "split")),
            "diagnoses": list_json(&layout.marks_dir(&phase.id, "diagnosis")),
            "stops": list_json(&layout.stops_dir(&phase.id)),
        }));
    }
    let mut events: BTreeMap<String, usize> = BTreeMap::new();
    if let Ok(rd) = std::fs::read_dir(layout.events_dir()) {
        for e in rd.flatten() {
            let (lines, _) = read_checked_lines(&e.path())?;
            for l in lines {
                if let Ok(v) = serde_json::from_str::<Value>(&l)
                    && let Some(k) = v.get("kind").and_then(|k| k.as_str())
                {
                    *events.entry(k.to_owned()).or_default() += 1;
                }
            }
        }
    }
    let status = list_json(&layout.root.join("status"));
    let allocated: f64 = status
        .iter()
        .filter_map(|s| s.get("allocated_core_h").and_then(|x| x.as_f64()))
        .sum();
    let report = json!({
        "schema": "gammaloop-renorm.report/1",
        "run": cfg.run.name, "utc": utc_stamp(), "backend": backend.name(), "build": backend.build_id(),
        "busy_core_h": busy_s / 3600.0, "allocated_core_h_last_status": allocated, "budget_core_h": cfg.run.budget_core_h,
        "events": events, "phases": phases, "status": status,
    });
    write_json_atomic(&run_dir.join("report.json"), &report)?;
    write_atomic(&run_dir.join("report.md"), markdown(&report).as_bytes())?;
    Ok(report)
}

fn markdown(r: &Value) -> String {
    let mut s = String::new();
    let _ = writeln!(s, "# Run report: {}\n", r["run"].as_str().unwrap_or(""));
    let _ = writeln!(
        s,
        "Written {} (UTC). Back-end `{}`, build `{}`. Busy {:.3} core-h; allocated (last status files) {:.3} core-h; budget {} core-h.\n",
        r["utc"].as_str().unwrap_or(""),
        r["backend"].as_str().unwrap_or(""),
        r["build"].as_str().unwrap_or(""),
        r["busy_core_h"].as_f64().unwrap_or(0.0),
        r["allocated_core_h_last_status"].as_f64().unwrap_or(0.0),
        r["budget_core_h"]
    );
    let _ = writeln!(s, "## Events\n");
    if let Some(ev) = r["events"].as_object() {
        for (k, v) in ev {
            let _ = writeln!(s, "- {k}: {v}");
        }
    }
    for p in r["phases"].as_array().into_iter().flatten() {
        let _ = writeln!(
            s,
            "\n## Phase {} (order {})\n",
            p["phase"].as_str().unwrap_or(""),
            p["order"]
        );
        let _ = writeln!(s, "{} chunks, {} units.", p["chunks"], p["units"]);
        let _ = writeln!(
            s,
            "\n| stratum | planned | done | model mean s | mean s | p50 s | p99 s | max s | core s | peak RSS MB | failures |\n|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|"
        );
        if let Some(st) = p["strata"].as_object() {
            for (k, v) in st {
                let _ = writeln!(
                    s,
                    "| {k} | {} | {} | {:.3} | {:.3} | {:.3} | {:.3} | {:.3} | {:.1} | {:.0} | {} |",
                    v["planned"],
                    v["done"],
                    v["model_mean_s"].as_f64().unwrap_or(0.0),
                    v["mean_s"].as_f64().unwrap_or(0.0),
                    v["p50_s"].as_f64().unwrap_or(0.0),
                    v["p99_s"].as_f64().unwrap_or(0.0),
                    v["max_s"].as_f64().unwrap_or(0.0),
                    v["core_s"].as_f64().unwrap_or(0.0),
                    v["peak_rss_mb_max"].as_f64().unwrap_or(0.0),
                    v["failures"]
                );
            }
        }
        match p["barrier"].as_object() {
            Some(b) => {
                let _ = writeln!(
                    s,
                    "\nBarrier passed: state `{}`, checks {}, store {}.",
                    b["state_hash"]
                        .as_str()
                        .unwrap_or("")
                        .get(..16)
                        .unwrap_or(""),
                    b.get("checks").cloned().unwrap_or_default(),
                    b.get("store").cloned().unwrap_or_default()
                );
                if let Some(inc) = b["incomplete"].as_object()
                    && !inc.is_empty()
                {
                    let _ = writeln!(s, "\nClasses without a sum:");
                    for (c, why) in inc {
                        let _ = writeln!(s, "- {c}: {why}");
                    }
                }
            }
            None => {
                let _ = writeln!(s, "\nBarrier not passed.");
            }
        }
        for (title, key) in [
            ("Heavy lane", "heavy_lane"),
            ("Quarantine", "quarantine"),
            ("Bisections", "bisections"),
            ("Diagnoses", "diagnoses"),
            ("Stop rule", "stops"),
        ] {
            let v = p[key].as_array().cloned().unwrap_or_default();
            if !v.is_empty() {
                let _ = writeln!(s, "\n{title}:");
                for x in v {
                    let _ = writeln!(s, "- `{x}`");
                }
            }
        }
    }
    s
}
