//! Producer-neutral event data. Detailed generator diagnostics belong to callers.

use crate::{ObservableError, Result};
use feynkit_kinematics::{ClusteringResult, FourMomentum};
use serde::de::Error as DeserializeError;
use serde::{Deserialize, Deserializer, Serialize};
use spenso::algebra::complex::Complex;
use std::ops::Deref;
use std::result::Result as StdResult;

/// Optional categorical coordinates supplied by the event producer.
/// See [`Event::new`] for constructing an event with default metadata.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize, PartialEq, Eq, Hash)]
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
/// See [`Self::new`] for validated construction.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Event<Scalar> {
    incoming: Vec<FourMomentum<Scalar>>,
    outgoing: Vec<FourMomentum<Scalar>>,
    incoming_pdgs: Vec<isize>,
    outgoing_pdgs: Vec<isize>,
    weight: Complex<Scalar>,
    metadata: EventMetadata,
}

#[derive(Deserialize)]
struct EventWire<Scalar> {
    incoming: Vec<FourMomentum<Scalar>>,
    outgoing: Vec<FourMomentum<Scalar>>,
    incoming_pdgs: Vec<isize>,
    outgoing_pdgs: Vec<isize>,
    weight: Complex<Scalar>,
    #[serde(default)]
    metadata: EventMetadata,
}

impl<'de, Scalar: Deserialize<'de>> Deserialize<'de> for Event<Scalar> {
    fn deserialize<Decoder: Deserializer<'de>>(
        decoder: Decoder,
    ) -> StdResult<Self, Decoder::Error> {
        let wire = EventWire::deserialize(decoder)?;
        Self::new(
            wire.incoming,
            wire.outgoing,
            wire.incoming_pdgs,
            wire.outgoing_pdgs,
            wire.weight,
            wire.metadata,
        )
        .map_err(Decoder::Error::custom)
    }
}

impl<Scalar> Event<Scalar> {
    /// Construct an event with one PDG identifier for each incoming/outgoing momentum.
    ///
    /// ```
    /// use feynkit_observables::{Event, EventMetadata};
    /// use spenso::algebra::complex::Complex;
    /// let event = Event::new(vec![], vec![], vec![], vec![],
    ///     Complex::new(1.0_f64, 0.0), EventMetadata::default())?;
    /// assert!(event.outgoing().is_empty());
    /// assert_eq!(event.weight().re, 1.0);
    /// # Ok::<(), feynkit_observables::ObservableError>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`ObservableError::InvalidEvent`] if momenta and PDG counts differ.
    pub fn new(
        incoming: Vec<FourMomentum<Scalar>>,
        outgoing: Vec<FourMomentum<Scalar>>,
        incoming_pdgs: Vec<isize>,
        outgoing_pdgs: Vec<isize>,
        weight: Complex<Scalar>,
        metadata: EventMetadata,
    ) -> Result<Self> {
        for (direction, momenta, pdgs) in [
            ("incoming", incoming.len(), incoming_pdgs.len()),
            ("outgoing", outgoing.len(), outgoing_pdgs.len()),
        ] {
            if momenta != pdgs {
                return Err(ObservableError::InvalidEvent(format!(
                    "{direction} momenta count {momenta} differs from PDG count {pdgs}"
                )));
            }
        }
        Ok(Self {
            incoming,
            outgoing,
            incoming_pdgs,
            outgoing_pdgs,
            weight,
            metadata,
        })
    }

    /// Incoming momenta, in the same order as [`Self::incoming_pdgs`]. See [`Self::new`].
    pub fn incoming(&self) -> &[FourMomentum<Scalar>] {
        &self.incoming
    }

    /// Outgoing momenta, in the same order as [`Self::outgoing_pdgs`]. See [`Self::new`].
    pub fn outgoing(&self) -> &[FourMomentum<Scalar>] {
        &self.outgoing
    }

    /// Incoming particle identifiers paired with [`Self::incoming`]. See [`Self::new`].
    pub fn incoming_pdgs(&self) -> &[isize] {
        &self.incoming_pdgs
    }

    /// Outgoing particle identifiers paired with [`Self::outgoing`]. See [`Self::new`].
    pub fn outgoing_pdgs(&self) -> &[isize] {
        &self.outgoing_pdgs
    }

    /// Weight before the outer sampling coefficient. See [`Self::new`].
    pub fn weight(&self) -> &Complex<Scalar> {
        &self.weight
    }

    /// Producer-supplied categorical coordinates. See [`Self::new`].
    pub fn metadata(&self) -> &EventMetadata {
        &self.metadata
    }
}

/// Correlated contributions within which misbinning mitigation may combine entries.
/// See [`crate::EventProcessingRuntime::prepare_sample`] for processing grouped events.
pub type EventGroup<Scalar> = Vec<Event<Scalar>>;
/// All groups belonging to one independent statistical sample.
/// See [`crate::EventProcessingRuntime::prepare_sample`] for processing grouped events.
pub type EventGroupList<Scalar> = Vec<EventGroup<Scalar>>;

#[derive(Debug)]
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
