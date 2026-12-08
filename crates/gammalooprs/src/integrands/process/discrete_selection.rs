//! Typed results and errors for the shared discrete sampling resolver.

use super::SamplingChannelId;
use crate::graph::GroupId;
use std::error::Error as StdError;
use thiserror::Error;

/// A validated selection in the integrand's current graph-group catalogue.
/// See [`super::resolve_discrete_selection_for_sampling`] for construction.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ResolvedDiscreteSelection {
    pub group_id: Option<GroupId>,
    pub orientation_id: Option<usize>,
    pub channel_id: Option<SamplingChannelId>,
}

/// Invalid discrete coordinates or an unavailable sampling catalogue.
/// See [`super::resolve_discrete_selection_for_sampling`] for validation.
#[derive(Debug, Error)]
pub enum DiscreteSelectionError {
    #[error(
        "This integrand does not use discrete graph sampling; expected no discrete dimensions, got {actual}."
    )]
    UnexpectedDimensions { actual: usize },
    #[error(
        "This integrand uses discrete graph sampling (sample_orientations = {sample_orientations}, sampling_type = {sampling_type}), so x-space evaluation requires {expected} discrete dimensions [{axes}], but got {actual}."
    )]
    InvalidDepth {
        expected: usize,
        actual: usize,
        sample_orientations: bool,
        sampling_type: &'static str,
        axes: String,
    },
    #[error(
        "Discrete graph group index {group} is out of range; the integrand has {count} groups."
    )]
    GroupOutOfRange { group: usize, count: usize },
    #[error("Could not determine {axis} count for group {group}.")]
    MissingCardinality { group: usize, axis: &'static str },
    #[error(
        "Orientation {orientation} is out of range for graph group {group}; the group has {count} orientations."
    )]
    OrientationOutOfRange {
        group: usize,
        orientation: usize,
        count: usize,
    },
    #[error(
        "Channel {channel} is out of range for graph group {group}; the group has {count} channels."
    )]
    ChannelOutOfRange {
        group: usize,
        channel: usize,
        count: usize,
    },
    #[error("Could not resolve the channel catalogue for graph group {group}: {source}")]
    Catalogue {
        group: usize,
        #[source]
        source: Box<dyn StdError + Send + Sync>,
    },
}
