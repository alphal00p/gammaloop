//! Three cuts in one complete event group with a distance-only observable card.

use feynkit_kinematics::FourMomentum;
use feynkit_observables::{Event, EventMetadata, EventProcessingRuntime, EventProcessingSettings};
use std::error::Error;

fn main() -> Result<(), Box<dyn Error>> {
    let settings: EventProcessingSettings = toml::from_str(
        r#"
        [quantities.x]
        type = "particle"
        pdgs = [1]
        quantity = "Px"

        [observables.x]
        quantity = "x"
        x_min = 0
        x_max = 2
        n_bins = 2
        misbinning_max_normalized_distance = 0.5
    "#,
    )?;
    let mut runtime = EventProcessingRuntime::from_settings(&settings)?;
    let cuts = [(0.75, 10.0_f64), (0.875, 10.0), (1.125, -17.0)]
        .into_iter()
        .map(|(px, weight)| {
            Event::new(
                Vec::new(),
                vec![FourMomentum::from_args(4.0, px, 0.0, 0.0)],
                Vec::new(),
                vec![1],
                weight.into(),
                EventMetadata::default(),
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    runtime.accumulate_sample(&[cuts], &1.0)?;
    let snapshot = runtime.snapshot_bundle()?;
    let histogram = &snapshot.histograms["x"];
    let weights: Vec<_> = histogram.bins.iter().map(|bin| bin.sum_weights).collect();
    assert_eq!(weights, [2.0, 1.0]);
    assert_eq!(histogram.statistics.mitigated_cluster_count, 1);
    println!("{weights:?}");
    Ok(())
}
