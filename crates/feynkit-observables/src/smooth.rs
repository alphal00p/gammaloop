//! Smoothness descriptions of histogram observables for producers that differentiate them.
//!
//! A producer that needs Taylor coefficients of an observable along a path in phase
//! space cannot evaluate the precision-generic quantities, which require ordered
//! scalars. [`SmoothDualSpec`] instead describes the observable as a smooth function of
//! the outgoing momenta, so the producer can evaluate it in its own jet arithmetic.

use crate::{BeamReference, FilterQuantity, HistogramBinPosition, MomentBasis};
use thiserror::Error;

/// A histogram observable described as a smooth function of the outgoing momenta.
/// See [`crate::ObservableBundleDefinition::smooth_dual_spec`] for an example.
#[derive(Debug, Clone, PartialEq)]
pub enum SmoothDualSpec {
    /// Every entry and modifier is constant for a fixed set of outgoing particle
    /// identities: integrals, metadata and particle counts. All derivatives vanish.
    Constant,
    /// Moments of a particle quantity, summed over every matching outgoing particle.
    ParticleMoments(ParticleMomentsSpec),
}

/// The moments `p_i(x)` of the quantity `x` of every outgoing particle with one of
/// `pdgs`. Moment `i` fills the canonical histogram position `positions[i]`. Each
/// quantity is smooth wherever it is finite; see [`FilterQuantity`] for their
/// conventions. See [`crate::ObservableBundleDefinition::smooth_dual_spec`] for an
/// example.
#[derive(Debug, Clone, PartialEq)]
pub struct ParticleMomentsSpec {
    /// Outgoing particle identities whose quantities fill the moments.
    pub pdgs: Vec<isize>,
    /// The projected quantity of each particle.
    pub quantity: FilterQuantity,
    /// The incoming particle that `CosTheta` is measured against, present exactly
    /// for `CosTheta`.
    pub beam: Option<BeamReference>,
    /// The polynomials evaluated at each projected quantity.
    pub basis: MomentBasis,
    /// Canonical histogram position of each moment, in basis order.
    pub positions: Vec<HistogramBinPosition>,
}

/// Why an observable has no smooth description. See
/// [`crate::ObservableBundleDefinition::smooth_dual_spec`] for an example.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[non_exhaustive]
pub enum SmoothDualError {
    #[error("unknown observable '{0}'")]
    UnknownObservable(String),
    #[error("observable '{0}' applies histogram selections, which are not smooth")]
    Selections(String),
    #[error("observable '{0}' reads clustered jets, whose clustering is not smooth")]
    JetSource(String),
    #[error("observable '{0}' fills value-dependent bins of a continuous quantity")]
    ValueDependentBins(String),
    #[error("observable '{0}' selects entries by their order, which is not smooth")]
    EntrySelection(String),
}
