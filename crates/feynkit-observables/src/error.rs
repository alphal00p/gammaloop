//! Typed failures for observable definitions and persisted statistics.

use bincode::error::{DecodeError, EncodeError};
use serde_json::Error as JsonError;
use std::io::Error as IoError;
use thiserror::Error;

/// Invalid definitions, incompatible statistics, or failed snapshot transport.
///
/// Variants are matched rather than compared; see [`EventClassifier::classify`] for an
/// example that matches [`Self::UnknownObservable`].
///
/// [`EventClassifier::classify`]: crate::EventClassifier::classify
#[derive(Debug, Error)]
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
    #[error("non-finite or inconsistent histogram moments")]
    InvalidMoments,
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
