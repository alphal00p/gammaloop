//! Stage-separated observable costs, without evaluator, application conversion,
//! compression, database or HTTP work. Run the built example after
//! `just build feynkit-observables --example pipeline_benchmark`.

use feynkit_observables::{
    BinContribution, CovarianceMode, EventProcessingSettings, HistogramSample,
    HistogramStatisticsSnapshot, IndependentEstimateLayout, ObservableBundleDefinition,
    ObservableSample,
};
use serde_json::json;
use std::error::Error;
use std::hint;
use std::io;
use std::time::Instant;

fn median_ns(mut operation: impl FnMut(), iterations: usize) -> f64 {
    operation();
    let mut timings = (0..5)
        .map(|_| {
            let start = Instant::now();
            for _ in 0..iterations {
                operation();
            }
            start.elapsed().as_secs_f64() * 1e9 / iterations as f64
        })
        .collect::<Vec<_>>();
    timings.sort_by(f64::total_cmp);
    timings[2]
}

fn main() -> Result<(), Box<dyn Error>> {
    println!("mode,bins,filled,stage,ns");
    for (name, mode, bins) in [
        ("none", CovarianceMode::None, 4096),
        (
            "band4",
            CovarianceMode::Banded {
                max_bin_distance: 4,
            },
            4096,
        ),
        ("dyadic", CovarianceMode::Dyadic, 4096),
        ("full", CovarianceMode::Full, 128),
    ] {
        for occupied in [0, bins / 100, bins / 2, bins] {
            let settings: EventProcessingSettings = serde_json::from_value(json!({
                "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
                "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": bins as f64,
                    "n_bins": bins, "covariance": mode}}
            }))?;
            let definition = ObservableBundleDefinition::new(&settings)?;
            let entries = || {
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
                }]
            };
            let sample = ObservableSample::new(&definition, entries())?;
            let report =
                |stage: &str, time: f64| println!("{name},{bins},{occupied},{stage},{time:.1}");
            let iterations = if name == "full" { 8 } else { 40 };
            report(
                "construct_typed",
                median_ns(
                    || {
                        hint::black_box(ObservableSample::new(&definition, entries()).unwrap());
                    },
                    iterations,
                ),
            );
            report(
                "construct_via_binary",
                median_ns(
                    || {
                        let sample = ObservableSample::new(&definition, entries()).unwrap();
                        hint::black_box(
                            ObservableSample::from_bytes(&sample.to_bytes().unwrap()).unwrap(),
                        );
                    },
                    iterations,
                ),
            );
            report(
                "validate_sample",
                median_ns(
                    || sample.validate(hint::black_box(&definition)).unwrap(),
                    iterations,
                ),
            );
            report(
                "validate_via_combination",
                median_ns(
                    || {
                        hint::black_box(definition.combine_same_draw([&sample]).unwrap());
                    },
                    iterations,
                ),
            );
            let mut worker = definition.worker();
            report(
                "accumulate_sample",
                median_ns(
                    || worker.accumulate_contribution(&sample).unwrap(),
                    iterations,
                ),
            );
            let delta = worker.take_delta();
            report(
                "validate_delta",
                median_ns(|| delta.validate(&definition).unwrap(), iterations),
            );
            let mut receiver = definition.accumulator();
            report(
                "merge_delta",
                median_ns(|| receiver.merge_delta(&delta).unwrap(), iterations),
            );
            report(
                "owned_json_sink",
                median_ns(
                    || serde_json::to_writer(io::sink(), &receiver.snapshot_bundle()).unwrap(),
                    iterations,
                ),
            );
            report(
                "borrowed_json_sink",
                median_ns(
                    || serde_json::to_writer(io::sink(), &receiver.snapshot_view()).unwrap(),
                    iterations,
                ),
            );
            let snapshot = receiver.snapshot_bundle();
            let layout = IndependentEstimateLayout::from_snapshots([&snapshot])?;
            report(
                "normalize_child",
                median_ns(
                    || {
                        hint::black_box(layout.contribution(&snapshot, 1.0).unwrap());
                    },
                    iterations,
                ),
            );
            let contribution = layout.contribution(&snapshot, 1.0)?;
            let mut aggregate = layout.into_accumulator()?;
            report(
                "independent_add_remove",
                median_ns(
                    || {
                        aggregate.add_contribution(&contribution).unwrap();
                        aggregate.remove_contribution(&contribution).unwrap();
                    },
                    iterations,
                ),
            );
            let mut buffer = Vec::new();
            report(
                "encode_reused",
                median_ns(
                    || {
                        buffer.clear();
                        delta.write_to(&mut buffer).unwrap();
                    },
                    iterations,
                ),
            );
            let empty = ObservableSample::new(&definition, Vec::new())?;
            let mut varied_entries = entries();
            for bin in &mut varied_entries[0].bins {
                bin.weight *= -0.25 * (bin.index % 5 + 1) as f64;
            }
            let varied = ObservableSample::new(&definition, varied_entries)?;
            let draws = [&sample, &empty, &varied];
            let mut draw_index = 0;
            let mut varied_worker = definition.worker();
            report(
                "accumulate_varied",
                median_ns(
                    || {
                        varied_worker
                            .accumulate_contribution(draws[draw_index])
                            .unwrap();
                        draw_index = (draw_index + 1) % draws.len();
                    },
                    iterations,
                ),
            );
            let mut varied_receiver = definition.accumulator();
            varied_receiver.merge_delta(&varied_worker.take_delta())?;
            let varied_snapshot = varied_receiver.snapshot_bundle();
            report(
                "normalize_varied",
                median_ns(
                    || {
                        hint::black_box(
                            aggregate
                                .layout()
                                .contribution(&varied_snapshot, -2.0)
                                .unwrap(),
                        );
                    },
                    iterations,
                ),
            );
        }
    }
    Ok(())
}
