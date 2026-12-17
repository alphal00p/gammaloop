//! Deterministic merge microbenchmark, excluding event evaluation and setup.
//! Build with `just build feynkit-observables --example merge_benchmark`, then
//! run the example binary. Times are medians of seven repeated measurements.

use feynkit_observables::{
    BinContribution, CovarianceMode, EventProcessingSettings, HistogramSample,
    HistogramStatisticsSnapshot, ObservableBatchDelta, ObservableBundleDefinition,
    ObservableSample,
};
use serde_json::json;
use std::error::Error;
use std::hint;
use std::time::{Duration, Instant};

fn median_ns(mut operation: impl FnMut(), iterations: usize) -> f64 {
    operation();
    let mut timings = Vec::new();
    for _ in 0..7 {
        let start = Instant::now();
        for _ in 0..iterations {
            operation();
        }
        timings.push(start.elapsed());
    }
    timings.sort();
    timings[3].as_secs_f64() * 1e9 / iterations as f64
}

fn main() -> Result<(), Box<dyn Error>> {
    println!(
        "mode,bins,occupied,moments,bytes,receiver_ns,preflight_receiver_ns,reducer_ns,snapshot_ns,encode_ns,decode_ns,drain_ns,validate_ns,worker_validate_ns,snapshot_roundtrip_ns"
    );
    for (mode_name, mode, bin_count) in [
        ("none", CovarianceMode::None, 64),
        ("none", CovarianceMode::None, 4096),
        (
            "band4",
            CovarianceMode::Banded {
                max_bin_distance: 4,
            },
            4096,
        ),
        ("dyadic", CovarianceMode::Dyadic, 4096),
        ("full", CovarianceMode::Full, 256),
    ] {
        for percent in [1, 10, 50, 100] {
            let occupied = (bin_count * percent / 100).max(1);
            let settings: EventProcessingSettings = serde_json::from_value(json!({
                "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
                "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": bin_count as f64,
                    "n_bins": bin_count, "covariance": mode}}
            }))?;
            let definition = ObservableBundleDefinition::new(&settings)?;
            let mut worker = definition.worker();
            let sample = ObservableSample::new(
                &definition,
                vec![HistogramSample {
                    observable_index: 0,
                    bins: (0..occupied)
                        .map(|index| BinContribution {
                            index,
                            weight: if index % 2 == 0 { 1.0 } else { -0.5 },
                            entry_count: 1,
                            mitigated_fill_count: 0,
                            weighted_count: 1.0,
                        })
                        .collect(),
                    statistics: HistogramStatisticsSnapshot {
                        in_range_entry_count: occupied,
                        ..HistogramStatisticsSnapshot::default()
                    },
                }],
            )?;
            worker.accumulate_contribution(&sample)?;
            let delta = worker.take_delta();
            let histogram = &delta.histograms()[0];
            let moments = histogram.bins.len()
                + histogram.cross_moments.len()
                + histogram.dyadic_moments.len();
            let iterations = (100_000 / moments).clamp(10, 2000);
            let bytes = delta.to_bytes()?;
            let validate_ns = median_ns(
                || delta.validate(hint::black_box(&definition)).unwrap(),
                iterations,
            );
            let worker_validate_ns = median_ns(
                || {
                    definition
                        .worker()
                        .merge_delta(hint::black_box(&delta))
                        .unwrap()
                },
                iterations,
            );
            let mut receiver = definition.accumulator();
            receiver.merge_delta(&delta)?;
            let snapshot = receiver.snapshot_bundle();
            let mut destination = definition.accumulator().snapshot_bundle();
            let receiver_ns = median_ns(
                || receiver.merge_delta(hint::black_box(&delta)).unwrap(),
                iterations,
            );
            let preflight_receiver_ns = median_ns(
                || {
                    receiver.validate_delta(hint::black_box(&delta)).unwrap();
                    receiver.merge_delta(hint::black_box(&delta)).unwrap();
                },
                iterations,
            );
            let reducer_ns = median_ns(
                || worker.merge_delta(hint::black_box(&delta)).unwrap(),
                iterations,
            );
            let snapshot_ns = median_ns(
                || {
                    destination
                        .merge_in_place(hint::black_box(&snapshot))
                        .unwrap()
                },
                iterations,
            );
            let snapshot_roundtrip_ns = median_ns(
                || {
                    let mut restored = destination.clone().into_accumulator_bundle().unwrap();
                    restored.merge_delta(hint::black_box(&delta)).unwrap();
                    destination = restored.snapshot_bundle();
                },
                iterations,
            );
            let encode_ns = median_ns(
                || {
                    hint::black_box(delta.to_bytes().unwrap());
                },
                iterations,
            );
            let decode_ns = median_ns(
                || {
                    hint::black_box(
                        ObservableBatchDelta::from_bytes(hint::black_box(&bytes)).unwrap(),
                    );
                },
                iterations,
            );
            let mut drain_times = Vec::new();
            for _ in 0..7 {
                let mut elapsed = Duration::ZERO;
                for _ in 0..iterations {
                    worker.merge_delta(&delta)?;
                    let start = Instant::now();
                    hint::black_box(worker.take_delta());
                    elapsed += start.elapsed();
                }
                drain_times.push(elapsed);
            }
            drain_times.sort();
            let drain_ns = drain_times[3].as_secs_f64() * 1e9 / iterations as f64;
            println!(
                "{mode_name},{bin_count},{occupied},{moments},{},{receiver_ns:.0},{preflight_receiver_ns:.0},{reducer_ns:.0},{snapshot_ns:.0},{encode_ns:.0},{decode_ns:.0},{drain_ns:.0},{validate_ns:.0},{worker_validate_ns:.0},{snapshot_roundtrip_ns:.0}",
                bytes.len()
            );
        }
    }
    Ok(())
}
