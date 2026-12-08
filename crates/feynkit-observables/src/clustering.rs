//! Event-level particle filtering around the canonical generalized-kt kernel.

use crate::events::Event;
use feynkit_kinematics::{
    ClusteringResult, FourMomentum, Jet, JetAlgorithm, JetDefinition, KinematicScalar,
};
use numerica::domains::integer::Integer;
use numerica::domains::rational::Rational;
use std::cmp::Ordering;

/// A jet definition plus the allowed constituent PDGs.
///
/// Invalid radii or clustering failures retain the existing unrecombined-input
/// behavior. This policy is distinct from the strict kinematics kernel.
/// See [`Self::new`] for a constituent-filtering example.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct JetClustering {
    algorithm: JetAlgorithm,
    clustered_pdgs: Vec<isize>,
    radius: f64,
    minimum_pt: f64,
}

impl JetClustering {
    /// Configure clustering; constituent identifiers are sorted and deduplicated.
    ///
    /// ```
    /// use feynkit_observables::{Event, EventMetadata, JetClustering};
    /// use feynkit_kinematics::{FourMomentum, JetAlgorithm};
    /// use spenso::algebra::complex::Complex;
    /// let clustering = JetClustering::new(JetAlgorithm::AntiKt, 0.4, 0.0, vec![21, 1, 21]);
    /// let event = Event::new(vec![], vec![
    ///     FourMomentum::from_args(5.0, 3.0, 4.0, 0.0),
    ///     FourMomentum::from_args(5.0, -3.0, -4.0, 0.0),
    /// ], vec![], vec![1, 11], Complex::new(1.0, 0.0), EventMetadata::default())?;
    /// let jets = clustering.process_event(&event);
    /// assert_eq!(jets.jets.len(), 1);
    /// assert_eq!(clustering.cluster_momenta(event.outgoing()).jets.len(), 2);
    /// # Ok::<(), feynkit_observables::ObservableError>(())
    /// ```
    pub fn new(
        algorithm: JetAlgorithm,
        radius: f64,
        minimum_pt: f64,
        mut clustered_pdgs: Vec<isize>,
    ) -> Self {
        clustered_pdgs.sort_unstable();
        clustered_pdgs.dedup();
        Self {
            algorithm,
            clustered_pdgs,
            radius,
            minimum_pt,
        }
    }

    /// Cluster only allowed outgoing constituents of a validated event. See [`Self::new`].
    pub fn process_event<Scalar: KinematicScalar>(
        &self,
        event: &Event<Scalar>,
    ) -> ClusteringResult<Scalar> {
        let candidates = event
            .outgoing_pdgs()
            .iter()
            .zip(event.outgoing())
            .enumerate()
            .filter(|(_, (pdg, _))| self.clustered_pdgs.binary_search(pdg).is_ok())
            .map(|(index, (_, momentum))| (index, momentum.clone()))
            .collect();
        self.cluster_candidates(candidates)
    }

    /// Cluster all supplied momenta without PDG filtering. See [`Self::new`].
    pub fn cluster_momenta<Scalar: KinematicScalar>(
        &self,
        momenta: &[FourMomentum<Scalar>],
    ) -> ClusteringResult<Scalar> {
        self.cluster_candidates(momenta.iter().cloned().enumerate().collect())
    }

    fn cluster_candidates<Scalar: KinematicScalar>(
        &self,
        candidates: Vec<(usize, FourMomentum<Scalar>)>,
    ) -> ClusteringResult<Scalar> {
        let Some((_, first)) = candidates.first() else {
            return ClusteringResult { jets: Vec::new() };
        };
        let minimum_pt = setting_value(&first.temporal.value, self.minimum_pt);
        if self.radius > 0.0 && self.radius.is_finite() {
            let definition = JetDefinition::new(
                self.algorithm,
                setting_value(&first.temporal.value, self.radius),
            )
            .with_minimum_pt(minimum_pt.clone());
            if let Ok(result) = definition.cluster_indexed(candidates.iter().cloned()) {
                return result;
            }
        }
        let mut jets = candidates
            .into_iter()
            .filter(|(_, momentum)| momentum.pt() >= minimum_pt)
            .map(|(index, momentum)| Jet::from_momentum(index, momentum))
            .collect::<Vec<_>>();
        jets.sort_unstable_by(|left, right| {
            right
                .pt()
                .partial_cmp(&left.pt())
                .unwrap_or(Ordering::Equal)
                .then_with(|| {
                    left.rapidity()
                        .partial_cmp(&right.rapidity())
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| {
                    left.phi()
                        .partial_cmp(&right.phi())
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| left.constituent_indices().cmp(right.constituent_indices()))
        });
        ClusteringResult { jets }
    }
}

fn setting_value<Scalar: KinematicScalar>(reference: &Scalar, value: f64) -> Scalar {
    if !value.is_finite() {
        return if value.is_nan() {
            reference.zero() / reference.zero()
        } else if value.is_sign_positive() {
            reference.one() / reference.zero()
        } else {
            -reference.one() / reference.zero()
        };
    }
    let decimal = value.to_string();
    let (mantissa, exponent) = decimal
        .split_once(['e', 'E'])
        .map_or((decimal.as_str(), 0), |(mantissa, exponent)| {
            (mantissa, exponent.parse::<i32>().expect("float exponent"))
        });
    let fractional_digits = mantissa
        .split_once('.')
        .map_or(0, |(_, fraction)| fraction.len()) as i32;
    let numerator = mantissa
        .replace('.', "")
        .parse::<Integer>()
        .expect("float mantissa");
    let scale = fractional_digits - exponent;
    let ten = Integer::from(10);
    let rational = if scale >= 0 {
        Rational::from((numerator, ten.pow(scale as u64)))
    } else {
        Rational::from(numerator * ten.pow((-scale) as u64))
    };
    reference.from_rational(&rational)
}
