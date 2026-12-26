//! `merge`: verification of a run directory's results outside a drive, and
//! the comparison of two runs by value (a build is swapped only after it
//! reproduces the old build's results on a gate set of chunks).

use std::collections::BTreeMap;
use std::path::Path;

use eyre::{Result, eyre};
use serde::{Deserialize, Serialize};

use crate::backend::{Backend, Registry, UnitOutcome};
use crate::config::{Layout, RunConfig};
use crate::manifest::{Manifest, input_shas};
use crate::phase::{Gathered, PhaseCtx, VerifyCache, scan};

/// The state of one phase of a run.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct PhaseCheck {
    pub phase: String,
    pub chunks: usize,
    pub units: usize,
    pub units_with_result: usize,
    pub remaining_items: usize,
    pub complete: bool,
    pub corrupt_files: Vec<String>,
    pub quarantined: usize,
}

/// Verifies every phase that has a manifest: checksums, input hashes,
/// coverage. A corrupted file is reported (and removed, so the next drive
/// recomputes it).
pub fn verify_run(registry: &Registry, run_dir: &Path) -> Result<Vec<PhaseCheck>> {
    let cfg = RunConfig::load(run_dir)?;
    let backend = registry.create(&cfg.backend, run_dir)?;
    let layout = Layout::new(run_dir);
    // one projection for the whole check
    let science = cfg.projection(backend.as_ref())?;
    let mut out = Vec::new();
    for phase in backend.phases()? {
        let Ok(manifest) = Manifest::read(&layout.manifest(&phase.id)) else {
            continue;
        };
        let inputs = phase_inputs(&layout, &cfg, &phase.id, phase.order, &backend.phases()?)?;
        let shas = input_shas(&inputs)?;
        let (build, proof) = crate::driver::recorded_build(&layout, backend.as_ref(), &cfg, &science)?;
        let text = science.text.clone();
        let ctx = PhaseCtx {
            layout: &layout,
            phase: &phase.id,
            manifest: &manifest,
            build: &build,
            science_text: &text,
            shas: &shas,
            rss_guard_mb: f64::INFINITY,
            proof: &proof,
            delete_corrupt: false,
        };
        let mut g = Gathered::default();
        let s = scan(&ctx, &mut VerifyCache::default(), Some(&mut g))?;
        out.push(PhaseCheck {
            phase: phase.id.clone(),
            chunks: manifest.header.chunks,
            units: manifest.header.units,
            units_with_result: g.units.len(),
            remaining_items: s.items.len(),
            complete: s.complete,
            corrupt_files: s.corrupt.iter().map(|p| p.display().to_string()).collect(),
            quarantined: s.quarantined.len(),
        });
    }
    Ok(out)
}

/// The inputs a phase saw: configured inputs, the outputs recorded by the
/// barriers of the phases before it, and the model of its order.
pub fn phase_inputs(
    layout: &Layout,
    cfg: &RunConfig,
    phase: &str,
    order: u32,
    phases: &[crate::backend::PhaseSpec],
) -> Result<BTreeMap<String, std::path::PathBuf>> {
    let mut inputs = cfg.resolved_inputs(&layout.root);
    for p in phases {
        if p.id == phase {
            break;
        }
        if let Ok(Some(rec)) =
            crate::driver::read_barrier_record(&layout.merged_dir(&p.id).join("barrier.json"))
        {
            for (n, (path, _)) in rec.outputs {
                inputs.insert(n, layout.root.join(path));
            }
            inputs.insert(
                format!("{}.store", p.id),
                layout.merged_dir(&p.id).join("store.jsonl"),
            );
        }
    }
    if order >= 2 && layout.model(order).exists() {
        inputs.insert("model".into(), layout.model(order));
    }
    Ok(inputs)
}

/// All unit outcomes of a phase, by unit id.
pub fn gather_phase(
    backend: &dyn Backend,
    cfg: &RunConfig,
    layout: &Layout,
    phase: &crate::backend::PhaseSpec,
    phases: &[crate::backend::PhaseSpec],
    science: &crate::config::Projection,
) -> Result<BTreeMap<String, UnitOutcome>> {
    let manifest = Manifest::read(&layout.manifest(&phase.id))?;
    let inputs = phase_inputs(layout, cfg, &phase.id, phase.order, phases)?;
    let shas = input_shas(&inputs)?;
    let (build, proof) = crate::driver::recorded_build(layout, backend, cfg, science)?;
    let text = science.text.clone();
    let ctx = PhaseCtx {
        layout,
        phase: &phase.id,
        manifest: &manifest,
        build: &build,
        science_text: &text,
        shas: &shas,
        rss_guard_mb: f64::INFINITY,
        proof: &proof,
        delete_corrupt: false,
    };
    let mut g = Gathered::default();
    scan(&ctx, &mut VerifyCache::default(), Some(&mut g))?;
    Ok(g.units
        .into_iter()
        .map(|(k, (_, r))| (k, r.outcome))
        .collect())
}

/// A difference between two runs.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Difference {
    pub phase: String,
    pub unit: String,
    pub what: String,
}

/// The comparison of two runs by value.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Comparison {
    pub units_compared: usize,
    pub only_in_one: usize,
    pub differences: Vec<Difference>,
}

fn rows_equal(backend: &dyn Backend, a: &UnitOutcome, b: &UnitOutcome) -> Result<Option<String>> {
    match (a, b) {
        (
            UnitOutcome::Values {
                rows: ra,
                checks: ca,
                ..
            },
            UnitOutcome::Values {
                rows: rb,
                checks: cb,
                ..
            },
        ) => {
            if ca != cb {
                return Ok(Some(format!("checks differ: {ca:?} vs {cb:?}")));
            }
            let key = |r: &crate::backend::Row| {
                (
                    r.key,
                    r.loops,
                    r.channel.clone(),
                    r.invariant.clone(),
                    r.coupling.clone(),
                )
            };
            let ma: BTreeMap<_, _> = ra.iter().map(|r| (key(r), r.value.clone())).collect();
            let mb: BTreeMap<_, _> = rb.iter().map(|r| (key(r), r.value.clone())).collect();
            if ma.keys().ne(mb.keys()) {
                return Ok(Some("different row keys".into()));
            }
            for (k, va) in &ma {
                if !backend.values_equal(va, &mb[k])? {
                    return Ok(Some(format!("value of {k:?}: {va} vs {}", mb[k])));
                }
            }
            Ok(None)
        }
    }
}

/// Compares the unit results of two runs by value, in this process, with the
/// back-end of the first run. `units`: restrict to these unit ids (a gate set).
pub fn compare_runs(
    registry: &Registry,
    a: &Path,
    b: &Path,
    units: Option<&[String]>,
) -> Result<Comparison> {
    let cfg_a = RunConfig::load(a)?;
    let cfg_b = RunConfig::load(b)?;
    let ba = registry.create(&cfg_a.backend, a)?;
    let bb = registry.create(&cfg_b.backend, b)?;
    // one projection per run for the whole comparison
    let (sa, sb) = (cfg_a.projection(ba.as_ref())?, cfg_b.projection(bb.as_ref())?);
    let phases = ba.phases()?;
    let mut cmp = Comparison {
        units_compared: 0,
        only_in_one: 0,
        differences: Vec::new(),
    };
    for p in &phases {
        let in_a = Layout::new(a).manifest(&p.id).exists();
        let in_b = Layout::new(b).manifest(&p.id).exists();
        if in_a != in_b {
            // a whole phase in one run only is a difference, never a pass
            cmp.differences.push(Difference {
                phase: p.id.clone(),
                unit: String::new(),
                what: format!(
                    "phase {} only in {}",
                    p.id,
                    if in_a { a.display() } else { b.display() }
                ),
            });
            continue;
        }
        if !in_a {
            continue;
        }
        let ga = gather_phase(ba.as_ref(), &cfg_a, &Layout::new(a), p, &phases, &sa)?;
        let gb = gather_phase(bb.as_ref(), &cfg_b, &Layout::new(b), p, &bb.phases()?, &sb)?;
        for (u, oa) in &ga {
            if let Some(set) = units
                && !set.contains(u)
            {
                continue;
            }
            match gb.get(u) {
                None => cmp.only_in_one += 1,
                Some(ob) => {
                    cmp.units_compared += 1;
                    if let Some(what) = rows_equal(ba.as_ref(), oa, ob)? {
                        cmp.differences.push(Difference {
                            phase: p.id.clone(),
                            unit: u.clone(),
                            what,
                        });
                    }
                }
            }
        }
        cmp.only_in_one += gb.keys().filter(|u| !ga.contains_key(*u)).count();
    }
    if cmp.units_compared == 0 {
        return Err(eyre!(
            "no unit in common between {} and {}",
            a.display(),
            b.display()
        ));
    }
    Ok(cmp)
}
