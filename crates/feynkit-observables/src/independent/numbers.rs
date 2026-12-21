use crate::{ObservableError, Result};
use serde::{Deserialize, Serialize};

/// Coverage of a normalized statistic; absence is never a measured zero.
/// See [`super::IndependentEstimateAccumulator`] for a complete example.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct EstimateAvailability {
    pub contributors: usize,
    /// Exact for stored components; a conservative lower bound for derived sums
    /// when unavailable inputs may belong to different contributor subsets.
    pub known_contributors: usize,
}

/// A compensated estimate and conservative arithmetic roundoff bound, excluding
/// input uncertainty and input rounding. A missing value is statistically unknown.
/// See [`super::IndependentHistogram::bin`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct EstimateValue {
    pub value: Option<f64>,
    pub absolute_roundoff: f64,
    pub availability: EstimateAvailability,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub(super) struct Sum {
    total: f64,
    correction: f64,
    roundoff: f64,
    known: usize,
}

impl Sum {
    pub(super) fn value(self, contributors: usize, nonnegative: bool) -> EstimateValue {
        let value = self.total + self.correction;
        EstimateValue {
            value: (contributors > 0 && self.known == contributors).then_some(if nonnegative {
                value.max(0.0)
            } else {
                value
            }),
            absolute_roundoff: self.roundoff,
            availability: EstimateAvailability {
                contributors,
                known_contributors: self.known,
            },
        }
    }

    pub(super) fn validate(self, contributors: usize, nonnegative: bool) -> Result<()> {
        let value = self.total + self.correction;
        if self.known > contributors
            || (self.known == 0 && (self.total != 0.0 || self.correction != 0.0))
            || !value.is_finite()
            || !self.total.is_finite()
            || !self.correction.is_finite()
            || !self.roundoff.is_finite()
            || self.roundoff < 0.0
        {
            return Err(ObservableError::InvalidMoments);
        }
        if nonnegative && value < -self.roundoff {
            return Err(ObservableError::RebuildRequired);
        }
        Ok(())
    }

    fn add(&mut self, value: f64) -> Result<()> {
        let total = self.total + value;
        let residual = if self.total.abs() >= value.abs() {
            (self.total - total) + value
        } else {
            (value - total) + self.total
        };
        self.correction += residual;
        self.roundoff +=
            8.0 * f64::EPSILON * self.total.abs().max(value.abs()).max(self.correction.abs());
        self.total = total;
        if !total.is_finite() || !self.correction.is_finite() || !self.roundoff.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        Ok(())
    }

    pub(super) fn updated(
        mut self,
        remove: Option<f64>,
        add: Option<f64>,
        contributors: usize,
        nonnegative: bool,
    ) -> Result<Self> {
        if let Some(value) = remove {
            self.known = self
                .known
                .checked_sub(1)
                .ok_or(ObservableError::InvalidCount)?;
            self.add(-value)?;
        }
        if let Some(value) = add {
            self.known = self
                .known
                .checked_add(1)
                .ok_or(ObservableError::InvalidCount)?;
            self.add(value)?;
        }
        if self.known == 0 {
            if (self.total + self.correction).abs() > self.roundoff {
                return Err(ObservableError::RebuildRequired);
            }
            self = Self::default();
        }
        self.validate(contributors, nonnegative)?;
        Ok(self)
    }

    pub(super) fn combined(
        values: impl IntoIterator<Item = (Self, f64)>,
        contributors: usize,
        nonnegative: bool,
    ) -> Result<Self> {
        let mut result = Self {
            known: contributors,
            ..Self::default()
        };
        for (value, factor) in values {
            if value.known != contributors {
                result.known = 0;
            }
            result.add(value.total * factor)?;
            result.add(value.correction * factor)?;
            result.roundoff += value.roundoff * factor.abs();
        }
        if result.known != contributors {
            return Ok(Self::default());
        }
        result.validate(contributors, nonnegative)?;
        Ok(result)
    }
}
