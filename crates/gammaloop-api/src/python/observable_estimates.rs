//! Keep the existing Python presentation shape at the binding boundary.

use gammalooprs::observables::{
    HistogramSnapshotKind, IndependentEstimate, IndependentEstimateLayout, ObservableError,
    ObservableSnapshotBundle,
};
use serde::Serialize;
use std::collections::BTreeMap;

#[derive(Serialize)]
pub(super) struct HistogramEstimates {
    sample_counts: Vec<usize>,
    bins: Vec<IndependentEstimate>,
    underflow: IndependentEstimate,
    overflow: IndependentEstimate,
}

pub(super) fn sum(
    snapshots: &[ObservableSnapshotBundle],
) -> Result<BTreeMap<String, HistogramEstimates>, ObservableError> {
    let Some(first) = snapshots.first() else {
        return Ok(BTreeMap::new());
    };
    if snapshots
        .iter()
        .any(|snapshot| snapshot.histograms.keys().ne(first.histograms.keys()))
    {
        return Err(ObservableError::IncompatibleState(
            "independent estimates have different observable names".into(),
        ));
    }
    let mut aggregate = IndependentEstimateLayout::from_snapshots(snapshots)?.into_accumulator()?;
    for snapshot in snapshots {
        let contribution = aggregate.layout().contribution(snapshot, 1.0)?;
        aggregate.add_contribution(&contribution)?;
    }
    first
        .histograms
        .iter()
        .map(|(name, snapshot)| {
            let histogram = &aggregate.histograms()[name];
            let bins = snapshot
                .bins
                .iter()
                .enumerate()
                .map(|(index, bin)| {
                    let canonical = if snapshot.kind == HistogramSnapshotKind::Discrete {
                        histogram
                            .layout()
                            .bins()
                            .binary_search_by_key(&bin.bin_id, |bin| bin.bin_id)
                            .map_err(|_| ObservableError::IncompatibleDefinition)?
                    } else {
                        index
                    };
                    histogram.bin(canonical)
                })
                .collect::<Result<_, _>>()?;
            Ok((
                name.clone(),
                HistogramEstimates {
                    sample_counts: snapshots
                        .iter()
                        .map(|snapshot| snapshot.histograms[name].sample_count)
                        .collect(),
                    bins,
                    underflow: histogram.bin(snapshot.bins.len())?,
                    overflow: histogram.bin(snapshot.bins.len() + 1)?,
                },
            ))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use gammalooprs::observables::{
        CovarianceMode, HistogramAccumulatorState, ObservablePhase, ObservableValueTransform,
    };
    use serde_json::json;

    #[test]
    fn observable_python_presentation_keeps_counts_and_binwise_shape() {
        let snapshots = [vec![2.0, 4.0], vec![-3.0; 3]].map(|weights| {
            let mut histogram = HistogramAccumulatorState::continuous(
                "x".into(),
                "AL".into(),
                ObservablePhase::Real,
                ObservableValueTransform::Identity,
                0.0,
                1.0,
                false,
                false,
                1,
            );
            histogram
                .configure_statistics(CovarianceMode::Full, None)
                .unwrap();
            for weight in weights {
                histogram.fill_continuous_sample(&[(0.5, weight)]).unwrap();
            }
            ObservableSnapshotBundle {
                definition: None,
                histograms: BTreeMap::from([("x".into(), histogram.snapshot())]),
            }
        });
        let output = serde_json::to_value(sum(&snapshots).unwrap()).unwrap();
        assert_eq!(output["x"]["sample_counts"], json!([2, 3]));
        assert_eq!(output["x"]["bins"][0]["mean"], 0.0);
        assert_eq!(output["x"]["bins"][0]["error"], 1.0);
        assert!(output["x"].get("underflow").is_some());
        assert!(output["x"].get("overflow").is_some());
    }
}
