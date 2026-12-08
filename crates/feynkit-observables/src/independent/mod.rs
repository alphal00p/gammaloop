//! Independent normalized estimates, not a pool of Monte Carlo draws.

mod accumulator;
mod layout;
mod legacy;
mod numbers;

pub use accumulator::{
    IndependentEstimateAccumulator, IndependentHistogram, PreparedEstimateUpdate,
};
pub use layout::{
    EstimateBin, EstimateHistogramLayout, EstimateStatistic, IndependentEstimateContribution,
    IndependentEstimateLayout, NormalizedHistogram,
};
pub use numbers::{EstimateAvailability, EstimateValue};

#[cfg(test)]
mod tests;
