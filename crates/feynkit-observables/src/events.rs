//! Producer-neutral event data. Detailed generator diagnostics belong to callers.

use feynkit_kinematics::{ClusteringResult, FourMomentum};
use serde::{Deserialize, Serialize};
use spenso::algebra::complex::Complex;
use std::ops::Deref;

/// Optional categorical coordinates supplied by the event producer.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct EventMetadata {
    pub graph_id: Option<isize>,
    pub graph_group_id: Option<isize>,
    pub orientation_id: Option<isize>,
    pub sampling_channel_id: Option<isize>,
}

/// A weighted event before multiplication by the outer sampling coefficient.
///
/// Clustering is prepared by each evaluator, not serialized with the event.
/// Consequently an event can safely be reused with unrelated definitions.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Event<Scalar> {
    pub incoming: Vec<FourMomentum<Scalar>>,
    pub outgoing: Vec<FourMomentum<Scalar>>,
    pub incoming_pdgs: Vec<isize>,
    pub outgoing_pdgs: Vec<isize>,
    pub weight: Complex<Scalar>,
    #[serde(default)]
    pub metadata: EventMetadata,
}

/// Correlated contributions within which misbinning mitigation may pair entries.
pub type EventGroup<Scalar> = Vec<Event<Scalar>>;
/// All groups belonging to one independent statistical sample.
pub type EventGroupList<Scalar> = Vec<EventGroup<Scalar>>;

pub(crate) struct PreparedEvent<'event, Scalar> {
    event: &'event Event<Scalar>,
    pub(crate) clustered_jets: Vec<Option<ClusteringResult<Scalar>>>,
}

impl<'event, Scalar> PreparedEvent<'event, Scalar> {
    pub(crate) fn new(event: &'event Event<Scalar>, slots: usize) -> Self {
        Self {
            event,
            clustered_jets: (0..slots).map(|_| None).collect(),
        }
    }

    pub(crate) fn cached_clustering(&self, handle: usize) -> Option<&ClusteringResult<Scalar>> {
        self.clustered_jets.get(handle).and_then(Option::as_ref)
    }
}

impl<Scalar> Deref for PreparedEvent<'_, Scalar> {
    type Target = Event<Scalar>;

    fn deref(&self) -> &Self::Target {
        self.event
    }
}

pub(crate) type PreparedEventGroup<'event, Scalar> = Vec<PreparedEvent<'event, Scalar>>;
pub(crate) type PreparedEventGroupList<'event, Scalar> = Vec<PreparedEventGroup<'event, Scalar>>;
