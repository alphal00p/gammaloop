//! Compare reconstructed clone/snapshot merging and repeated publication with
//! direct receiving and borrowed publication. The reconstructed merge excludes
//! the historical donor-reset allocations; both paths use current numerical code.
//! Excludes physics, filesystem and UI costs.
//! Build with `just build feynkit-observables --example internal_pipeline_benchmark`.

use feynkit_observables::{
    BinContribution, ContinuousHistogramConfig, CovarianceMode, EventProcessingSettings,
    HistogramAccumulatorState, HistogramSample, HistogramStatisticsSnapshot,
    ObservableAccumulatorBundle, ObservableBundleDefinition, ObservablePhase, ObservableSample,
    ObservableValueTransform,
};
use serde_json::json;
use std::error::Error;
use std::io;
use std::time::Instant;

fn median_ns(mut operation: impl FnMut(), iterations: usize) -> f64 {
    operation();
    let mut elapsed = (0..5)
        .map(|_| {
            let start = Instant::now();
            for _ in 0..iterations {
                operation();
            }
            start.elapsed().as_secs_f64() * 1e9 / iterations as f64
        })
        .collect::<Vec<_>>();
    elapsed.sort_by(f64::total_cmp);
    elapsed[2]
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut source = ObservableAccumulatorBundle::default();
    for (name, maximum, bins) in [
        ("Double", 17.0, 72),
        ("Quad", 34.0, 140),
        ("ArbPrec", 1000.0, 100),
    ] {
        let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
            title: name.into(),
            type_description: "accuracy".into(),
            phase: ObservablePhase::Real,
            value_transform: ObservableValueTransform::Identity,
            x_min: -1.0,
            x_max: maximum,
            include_upper_edge: false,
            log_x_axis: false,
            log_y_axis: false,
            n_bins: bins,
        })?;
        histogram.fill_continuous_sample(&[(4.0, 1.0)])?;
        histogram.fill_continuous_sample(&[(maximum + 1.0, 1.0)])?;
        source.histograms.insert(name.into(), histogram);
    }
    let mut previous = source.clone();
    let mut direct = source.clone();
    let old_merge = median_ns(
        || {
            let mut merged = previous.clone();
            for (name, histogram) in &mut merged.histograms {
                let incoming = source.histograms[name].clone();
                let mut snapshot = histogram.snapshot();
                snapshot.merge_in_place(&incoming.snapshot()).unwrap();
                *histogram = snapshot.into_accumulator_state().unwrap();
            }
            previous = merged;
        },
        200,
    );
    let direct_merge = median_ns(
        || direct.prepare_merge_accumulator(&source).unwrap().commit(),
        200,
    );
    assert_eq!(previous.snapshot_bundle(), direct.snapshot_bundle());
    println!("case,previous_ns,optimized_ns");
    println!("diagnostic_merge,{old_merge:.1},{direct_merge:.1}");

    for (name, covariance, bins) in [
        ("none", CovarianceMode::None, 4096),
        ("full", CovarianceMode::Full, 256),
    ] {
        let settings: EventProcessingSettings = serde_json::from_value(json!({
            "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
            "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": bins as f64,
                "n_bins": bins, "covariance": covariance}}
        }))?;
        let definition = ObservableBundleDefinition::new(&settings)?;
        let mut runtime = definition.worker();
        let sample = ObservableSample::new(
            &definition,
            vec![HistogramSample {
                observable_index: 0,
                bins: (0..bins)
                    .map(|index| BinContribution {
                        index,
                        weight: if index % 2 == 0 { 1.0 } else { -0.5 },
                        entry_count: 1,
                        mitigated_fill_count: 0,
                        weighted_count: 1.0,
                    })
                    .collect(),
                statistics: HistogramStatisticsSnapshot {
                    in_range_entry_count: bins,
                    ..HistogramStatisticsSnapshot::default()
                },
            }],
        )?;
        runtime.accumulate_contribution(&sample)?;
        runtime.accumulate_contribution(&ObservableSample::new(&definition, vec![])?)?;
        runtime.update_results()?;
        let committed = runtime.accumulator_view()?;
        let previous_publication = median_ns(
            || {
                let checkpoint = committed.as_ref().clone().snapshot_bundle();
                for _ in 0..2 {
                    serde_json::to_writer_pretty(io::sink(), &checkpoint).unwrap();
                }
                for _ in 0..2 {
                    serde_json::to_writer_pretty(
                        io::sink(),
                        &committed.as_ref().clone().snapshot_bundle(),
                    )
                    .unwrap();
                }
            },
            20,
        );
        let borrowed_publication = median_ns(
            || {
                serde_json::to_writer_pretty(
                    io::sink(),
                    &runtime.accumulator_view().unwrap().snapshot_view(),
                )
                .unwrap();
            },
            20,
        );
        println!("{name}_json_publication,{previous_publication:.1},{borrowed_publication:.1}");
    }
    Ok(())
}
