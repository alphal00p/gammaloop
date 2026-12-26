//! Run time and memory of every unit from measurements (`[predictions]`).
//!
//! A back-end's own predictions are either exact (the synthetic back-end's
//! configured costs) or **assumed** (`UnitSpec::assumed`: the forest's one
//! number for every graph). Before chunking, the driver replaces them from
//! the measurements the configuration states itself, in this order:
//!
//! 1. a measured peak of its class (and loop count) from another source
//!    (`[[predictions.peak]]`, with that source named), e.g. the two-loop
//!    heavy graphs of `B gh_B` at 40 to 43 GiB;
//! 2. none: an assumed prediction is never used for memory. The unit runs
//!    **alone** (its own chunk) and is admitted with the ceiling
//!    `unknown_rss_mb`, which is also its memory guard; its measured peak is
//!    recorded like every unit's (a later run states it in its own science).
//!    Without a ceiling such a unit is refused when the phase is planned.
//!
//! No record file of an earlier run is read here: a non-empty `records` is
//! refused by name; importing earlier runs' unit records into a run's sealed
//! science belongs to `run create`.
//!
//! A measured peak enters with the margin `rss_margin`, as the admission
//! value and as the unit's guard (a guard below the unit's measured need
//! would kill it every time).
//!
//! This section is the PLAN's estimates: sealed copies in the science of the
//! run, read by the plan only. They change no value, but they choose chunk
//! boundaries, so they enter the plan hash and, with the whole science
//! (`config::RunConfig::science_text`), every input hash; a unit's own
//! predicted numbers are left out of its input hash (`manifest::input_hash`).
//! The driver's admission and guards read the admission's estimates of the same
//! names (`config::AdmissionSection`, operations), which enter nothing.

use std::path::PathBuf;

use eyre::{Result, eyre};
use serde::{Deserialize, Serialize};

use crate::backend::UnitSpec;

/// The `[predictions]` section of the run configuration.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct PredictionSection {
    /// Unit records of earlier runs: REFUSED when not empty; their import belongs to `run create`.
    pub records: Vec<PathBuf>,
    /// Measured peaks from other sources.
    pub peak: Vec<PeakEntry>,
    /// Factor on a measured peak (admission and guard).
    pub rss_margin: f64,
    /// The memory ceiling (MB) of a unit without a measurement (0: none, and
    /// such a unit is refused).
    pub unknown_rss_mb: f64,
}

impl Default for PredictionSection {
    fn default() -> Self {
        PredictionSection {
            records: Vec::new(),
            peak: Vec::new(),
            rss_margin: 1.25,
            unknown_rss_mb: 0.0,
        }
    }
}

/// A measured peak of a class from another source.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PeakEntry {
    /// The class (fields separated by spaces, as the back-end names it).
    pub class: String,
    /// Only units of this loop count (all if absent).
    #[serde(default)]
    pub loops: Option<u32>,
    pub peak_rss_mb: f64,
    /// Measured wall time per unit, if known.
    #[serde(default)]
    pub wall_s: Option<f64>,
    /// Where the number was measured (required).
    pub source: String,
}

impl PredictionSection {
    /// Checks the section (named refusals).
    pub fn validate(&self) -> Result<()> {
        if !self.records.is_empty() {
            return Err(eyre!(
                "[predictions] records = {:?}: this runner reads no record file of an earlier run; importing \
                 earlier runs' unit records into a run's sealed science belongs to `run create` \
                 (refused; state measured peaks in [[predictions.peak]])",
                self.records
            ));
        }
        if self.rss_margin.is_nan() || self.rss_margin < 1.0 {
            return Err(eyre!(
                "[predictions] rss_margin = {} must be at least 1",
                self.rss_margin
            ));
        }
        if self.unknown_rss_mb.is_nan() || self.unknown_rss_mb < 0.0 {
            return Err(eyre!(
                "[predictions] unknown_rss_mb = {} must be positive (or 0: none)",
                self.unknown_rss_mb
            ));
        }
        for p in &self.peak {
            if p.peak_rss_mb.is_nan() || p.peak_rss_mb <= 0.0 {
                return Err(eyre!(
                    "[[predictions.peak]] {:?}: peak_rss_mb must be positive",
                    p.class
                ));
            }
            if p.source.trim().is_empty() {
                return Err(eyre!(
                    "[[predictions.peak]] {:?}: the source of the measurement is required",
                    p.class
                ));
            }
        }
        Ok(())
    }
}

/// Where each unit's prediction came from, counted.
#[derive(Debug, Clone, Default, Serialize, PartialEq)]
pub struct PredictionStats {
    pub table: usize,
    pub backend: usize,
    /// Units without a measurement, run alone under the ceiling.
    pub alone: usize,
}

/// Sets every unit's prediction from the measurements (module documentation).
pub fn apply(phase: &str, units: &mut [UnitSpec], s: &PredictionSection) -> Result<PredictionStats> {
    let mut st = PredictionStats::default();
    let mut refused: Vec<String> = Vec::new();
    for u in units.iter_mut() {
        let found = if let Some(p) = s
            .peak
            .iter()
            .find(|p| p.class == u.class && p.loops.is_none_or(|l| l == u.loops))
        {
            st.table += 1;
            Some((
                p.wall_s.unwrap_or(u.predicted_s),
                p.peak_rss_mb * s.rss_margin,
            ))
        } else {
            None
        };
        match found {
            Some((wall, rss)) => {
                u.predicted_s = wall.max(1e-3);
                u.predicted_rss_mb = rss;
                u.rss_ceiling_mb = Some(rss);
                u.assumed = false;
                u.alone = false;
            }
            None if u.assumed => {
                if s.unknown_rss_mb > 0.0 {
                    st.alone += 1;
                    u.predicted_rss_mb = s.unknown_rss_mb;
                    u.rss_ceiling_mb = Some(s.unknown_rss_mb);
                    u.alone = true;
                } else {
                    refused.push(u.id.clone());
                }
            }
            None => st.backend += 1,
        }
    }
    if !refused.is_empty() {
        return Err(eyre!(
            "phase {phase}: {} units have no measured memory and only an assumed one ({}{}); set [predictions] \
             measured peaks ([[predictions.peak]]) or unknown_rss_mb (they then run alone under that ceiling)",
            refused.len(),
            refused
                .iter()
                .take(5)
                .cloned()
                .collect::<Vec<_>>()
                .join(", "),
            if refused.len() > 5 { ", ..." } else { "" }
        ));
    }
    Ok(st)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit(id: &str, class: &str, assumed: bool) -> UnitSpec {
        UnitSpec {
            id: id.into(),
            class: class.into(),
            stratum: "s".into(),
            loops: 2,
            sort_key: id.into(),
            predicted_s: 0.85,
            predicted_rss_mb: 500.0,
            sample: false,
            last: false,
            inputs: vec![],
            payload: serde_json::Value::Null,
            assumed,
            alone: false,
            rss_ceiling_mb: None,
            schedule: None,
            after: Vec::new(),
            start_check: None,
        }
    }

    #[test]
    fn an_assumed_prediction_is_replaced_or_the_unit_runs_alone() {
        let mut s = PredictionSection::default();
        // assumed and nothing measured, no ceiling: refused by name
        let mut u = vec![unit("A#0", "A", true)];
        let e = apply("o2", &mut u, &s).unwrap_err().to_string();
        assert!(e.contains("A#0") && e.contains("assumed"), "{e}");
        // with a ceiling: alone, admitted and guarded at the ceiling
        s.unknown_rss_mb = 64_000.0;
        let st = apply("o2", &mut u, &s).unwrap();
        assert_eq!(st.alone, 1);
        assert!(u[0].alone);
        assert_eq!(u[0].predicted_rss_mb, 64_000.0);
        assert_eq!(u[0].rss_ceiling_mb, Some(64_000.0));
        // a measured peak of the class from another source: margin on it
        s.peak.push(PeakEntry {
            class: "B gh_B".into(),
            loops: Some(2),
            peak_rss_mb: 44_000.0,
            wall_s: Some(900.0),
            source: "a measurement".into(),
        });
        let mut u = vec![unit("B#0", "B gh_B", true), unit("C#0", "C", false)];
        let st = apply("o2", &mut u, &s).unwrap();
        assert_eq!((st.table, st.backend), (1, 1));
        assert_eq!(u[0].predicted_rss_mb, 55_000.0);
        assert_eq!(u[0].predicted_s, 900.0);
        assert!(!u[0].alone && !u[0].assumed);
        // an exact back-end prediction stays
        assert_eq!(u[1].predicted_rss_mb, 500.0);
        assert_eq!(u[1].rss_ceiling_mb, None);
    }

    /// A non-empty records selection is refused by name (the import belongs to `run create`); none is the
    /// default and is accepted.
    #[test]
    fn a_records_selection_is_refused_by_name() {
        assert!(PredictionSection::default().validate().is_ok());
        let s = PredictionSection {
            records: vec![PathBuf::from("../node0.jsonl")],
            ..Default::default()
        };
        let e = format!("{:#}", s.validate().unwrap_err());
        assert!(e.contains("[predictions] records") && e.contains("run create"), "{e}");
    }
}
