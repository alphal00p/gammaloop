//! Typed failures for observable definitions and persisted statistics.

use bincode::error::{DecodeError, EncodeError};
use serde_json::Error as JsonError;
use std::fmt::{self, Display, Formatter};
use std::hint::black_box;
use std::io::Error as IoError;
use thiserror::Error;

/// Invalid definitions, incompatible statistics, or failed snapshot transport.
///
/// Variants are matched rather than compared; see [`EventClassifier::classify`] for an
/// example that matches [`Self::UnknownObservable`].
///
/// Moments that are finite but disagree with their centered state are reported as
/// [`Self::InconsistentMoments`], which names the histogram entry and the numbers.
/// Histogram checks tolerate discrepancies below 1e-100 times the root sum of squares of
/// the histogram's per-draw totals, which cannot matter next to them. Moments must be
/// accumulated and validated with gradual underflow: flush-to-zero or denormals-are-zero
/// drops subnormal products, which is reported unless it lies below that floor.
///
/// [`EventClassifier::classify`]: crate::EventClassifier::classify
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum ObservableError {
    #[error("unknown observable '{0}'")]
    UnknownObservable(String),
    #[error("invalid observable event: {0}")]
    InvalidEvent(String),
    #[error("observable encoding: {0}")]
    Encoding(#[from] EncodeError),
    #[error("observable decoding: {0}")]
    Decoding(#[from] DecodeError),
    #[error("observable contribution belongs to a different or uninitialized bundle definition")]
    IncompatibleDefinition,
    #[error("invalid observable contribution: {0}")]
    InvalidContribution(String),
    #[error("covariance between bins {left} and {right} was not recorded")]
    MissingCovariance { left: usize, right: usize },
    #[error("moments needed to merge bin range [{start}, {end}) were not recorded")]
    UnsupportedRebinning { start: usize, end: usize },
    #[error("at least two independent samples are needed, got {samples}")]
    InsufficientSamples { samples: usize },
    /// Structurally invalid moments: non-finite or negative values, or malformed counters.
    #[error("non-finite or inconsistent histogram moments")]
    InvalidMoments,
    /// Finite moments that fail a consistency check; see [`MomentMismatch`].
    #[error("inconsistent histogram moments: {0}")]
    InconsistentMoments(Box<MomentMismatch>),
    #[error("observable counter underflow or overflow")]
    InvalidCount,
    #[error("numerical cancellation requires rebuilding the observable aggregate")]
    RebuildRequired,
    #[error("rebinned results cannot be resumed as accumulators")]
    DerivedObservable,
    #[error("{0}")]
    InvalidDefinition(String),
    #[error("{0}")]
    IncompatibleState(String),
    #[error("observable snapshot I/O: {0}")]
    Io(#[from] IoError),
    #[error("observable snapshot JSON: {0}")]
    Json(#[from] JsonError),
}

impl ObservableError {
    /// Record where an [`Self::InconsistentMoments`] failure is stored, keeping an
    /// already recorded location. Other variants pass through unchanged.
    pub(crate) fn at(mut self, location: MomentLocation) -> Self {
        if let Self::InconsistentMoments(mismatch) = &mut self
            && mismatch.location == MomentLocation::Unknown
        {
            mismatch.location = location;
        }
        self
    }

    /// Record the histogram entries of an [`Self::InconsistentMoments`] failure, keeping
    /// already recorded entries. Other variants pass through unchanged.
    pub(crate) fn with_entries(mut self, entries: f64) -> Self {
        if let Self::InconsistentMoments(mismatch) = &mut self {
            mismatch.entries.get_or_insert(entries);
        }
        self
    }

    /// Record the histogram of an [`Self::InconsistentMoments`] failure, keeping an
    /// already recorded name. Other variants pass through unchanged.
    pub(crate) fn in_histogram(mut self, name: &str) -> Self {
        if let Self::InconsistentMoments(mismatch) = &mut self
            && mismatch.histogram.is_none()
        {
            mismatch.histogram = Some(name.to_owned());
        }
        self
    }
}

/// Where in a histogram an inconsistent moment is stored. Bin indices are canonical:
/// in-range bins first, then the underflow and overflow bins.
/// See [`ObservableError::InconsistentMoments`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MomentLocation {
    Unknown,
    Bin(usize),
    Underflow,
    Overflow,
    InRangeTotal,
    IncludingFlowsTotal,
    /// A recorded aggregate of the in-range bins `start..end`.
    Aggregate {
        start: usize,
        end: usize,
    },
    DyadicNode(usize),
    /// A recorded cross moment of two canonical bin indices, `left < right`.
    BinPair {
        left: usize,
        right: usize,
    },
}

impl MomentLocation {
    /// Locate a canonical bin index of a histogram with `bins` in-range bins.
    pub(crate) fn canonical_bin(index: usize, bins: usize) -> Self {
        match index.cmp(&bins) {
            std::cmp::Ordering::Less => Self::Bin(index),
            std::cmp::Ordering::Equal => Self::Underflow,
            std::cmp::Ordering::Greater => Self::Overflow,
        }
    }
}

impl Display for MomentLocation {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unknown => write!(formatter, "unknown entry"),
            Self::Bin(index) => write!(formatter, "bin {index}"),
            Self::Underflow => write!(formatter, "underflow bin"),
            Self::Overflow => write!(formatter, "overflow bin"),
            Self::InRangeTotal => write!(formatter, "in-range total"),
            Self::IncludingFlowsTotal => write!(formatter, "total including flows"),
            Self::Aggregate { start, end } => write!(formatter, "aggregate of bins {start}..{end}"),
            Self::DyadicNode(node) => write!(formatter, "dyadic node {node}"),
            Self::BinPair { left, right } => write!(formatter, "bin pair ({left}, {right})"),
        }
    }
}

/// Which consistency check failed. For the bound checks, [`MomentMismatch::expected`]
/// is the violated bound. See [`ObservableError::InconsistentMoments`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MomentCheck {
    /// Raw sum against the centered mean times the sample count.
    Sum,
    /// Raw sum of squares against the centered spread plus the squared mean.
    Square,
    /// Raw cross-product sum against the centered pair.
    Product,
    /// Mean of a recorded pair against its marginal.
    MarginalMean,
    /// Centered co-moment of a pair against the marginal spreads.
    MarginalBound,
    /// Mean of a total against the sum of its parts.
    PartMean,
    /// Spread of a total against the triangle bounds of its parts.
    PartSpread,
    /// Spread of a total against its recorded covariance matrix.
    CovarianceSum,
}

impl MomentCheck {
    fn quantities(self) -> (&'static str, &'static str) {
        match self {
            Self::Sum => ("raw sum", "centered state implies"),
            Self::Square => ("raw sum of squares", "centered state implies"),
            Self::Product => ("raw product sum", "centered pair implies"),
            Self::MarginalMean => ("pair mean", "marginal mean is"),
            Self::MarginalBound => ("pair co-moment", "marginal bound is"),
            Self::PartMean => ("total mean", "sum of part means is"),
            Self::PartSpread => ("total spread", "violated part bound is"),
            Self::CovarianceSum => ("total co-moment", "covariance matrix implies"),
        }
    }
}

/// A finite moment that disagrees with the state it must match, with the numbers
/// the comparison used. See [`ObservableError::InconsistentMoments`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct MomentMismatch {
    /// Name of the histogram, when the failing operation knows it.
    pub histogram: Option<String>,
    pub location: MomentLocation,
    pub check: MomentCheck,
    /// Draws in the validated population, including draws without an entry.
    pub samples: usize,
    /// Entry share sum of the failing bin, when known; see
    /// [`crate::HistogramBinSnapshot::entry_count`].
    pub entries: Option<f64>,
    /// Mean of the centered state over all samples.
    pub mean: f64,
    pub co_moment: f64,
    /// The checked value, usually the raw reporting sum.
    pub actual: f64,
    /// The value implied by the centered state, or the violated bound.
    pub expected: f64,
    /// Largest accepted difference, including any absolute floor.
    pub tolerance: f64,
    /// Environment of the thread that ran the check.
    pub float_environment: FloatEnvironment,
}

impl Display for MomentMismatch {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> fmt::Result {
        if let Some(histogram) = &self.histogram {
            write!(formatter, "histogram '{histogram}' ")?;
        }
        write!(formatter, "{} (", self.location)?;
        if let Some(entries) = self.entries {
            write!(formatter, "{entries} entries in ")?;
        }
        let (actual, expected) = self.check.quantities();
        write!(
            formatter,
            "{} samples, mean {:e}, co-moment {:e}): {actual} {:e}, {expected} {:e} \
             (difference {:e}, tolerance {:e}); validating thread: {}",
            self.samples,
            self.mean,
            self.co_moment,
            self.actual,
            self.expected,
            (self.actual - self.expected).abs(),
            self.tolerance,
            self.float_environment,
        )
    }
}

/// Subnormal handling of the current thread, probed without `unsafe`.
///
/// Statistics assume gradual underflow. A loaded library can switch a thread to
/// flush-to-zero (x86 MXCSR.FTZ, AArch64 FPCR.FZ) or denormals-are-zero (x86
/// MXCSR.DAZ); threads spawned afterwards inherit the setting.
///
/// ```
/// use feynkit_observables::FloatEnvironment;
/// let environment = FloatEnvironment::current();
/// assert_eq!(environment.has_gradual_underflow(), environment == FloatEnvironment::default());
/// ```
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct FloatEnvironment {
    /// Results below `f64::MIN_POSITIVE` are flushed to zero.
    pub flushes_subnormal_results: bool,
    /// Subnormal operands are read as zero.
    pub reads_subnormals_as_zero: bool,
}

impl FloatEnvironment {
    /// Probe the calling thread. See the type example.
    pub fn current() -> Self {
        // The bit tests stay on the integer side: a floating-point comparison with
        // zero would itself read a subnormal as zero under denormals-are-zero.
        let halved = black_box(black_box(f64::MIN_POSITIVE) * black_box(0.5));
        let scaled = black_box(black_box(f64::from_bits(1)) * black_box(2f64.powi(100)));
        Self {
            flushes_subnormal_results: halved.to_bits() << 1 == 0,
            reads_subnormals_as_zero: scaled.to_bits() << 1 == 0,
        }
    }

    /// Whether subnormal results and operands are kept, as statistics require.
    pub fn has_gradual_underflow(self) -> bool {
        !self.flushes_subnormal_results && !self.reads_subnormals_as_zero
    }
}

impl Display for FloatEnvironment {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> fmt::Result {
        formatter.write_str(
            match (
                self.flushes_subnormal_results,
                self.reads_subnormals_as_zero,
            ) {
                (false, false) => "gradual underflow",
                (true, false) => "flush-to-zero",
                (false, true) => "denormals-are-zero",
                (true, true) => "flush-to-zero and denormals-are-zero",
            },
        )
    }
}
