//! Presentation of a single estimated mean and its Monte Carlo uncertainty.

use serde::{Deserialize, Serialize};

/// An estimated mean and standard error, without a fictitious pooled sample count.
/// Unknown values remain absent. See [`crate::IndependentHistogram::bin`] and
/// [`crate::HistogramSnapshot::integral`] for examples.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct IndependentEstimate {
    pub mean: Option<f64>,
    pub error: Option<f64>,
}
