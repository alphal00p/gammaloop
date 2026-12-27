//! Counterterm rules in a request.
//!
//! A model may have a coupling order that counts the loops of its counterterms (see
//! [`Model::loop_counterterm_order`]). It is the only way to ask for them: a request that does not
//! name this order gets the power 0 of it (see [`super::enumeration::CouplingBounds`]), and thus no
//! counterterm rule.

use std::fmt::{Display, Formatter, Result as FmtResult};

use feynkit_model::Model;
use serde::{Deserialize, Serialize};

use super::GenerationError;
use super::enumeration::VertexSignatures;
use crate::Request;

/// Counterterm rules that a request leaves out, because it does not name the coupling order that
/// counts their loops. A rule that a restriction or another bound excludes by itself is not among
/// them, whether it bounds a whole graph, each side of a cut or the sum of two amplitudes; whether
/// a diagram of the request has room for a rule is not checked.
///
/// ```
/// use feynkit_generator::OmittedCounterterms;
/// let omitted = OmittedCounterterms { order: "CT".into(), rules: vec!["MASS_CT".into()] };
/// assert_eq!(
///     omitted.to_string(),
///     "the request does not bound the coupling order 'CT', which counts the loops of \
///      counterterms, and leaves out 1 counterterm rule: 'MASS_CT'. Ask for a power of 'CT' to \
///      include such rules, or set it to 0"
/// );
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct OmittedCounterterms {
    /// The coupling order that counts the loops of counterterms.
    pub order: String,
    /// The names of the rules in the order of the model.
    pub rules: Vec<String>,
}

impl OmittedCounterterms {
    /// Most rules that the text names.
    const NAMED: usize = 5;
}

impl Display for OmittedCounterterms {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        let Self { order, rules } = self;
        let count = rules.len();
        let plural = if count == 1 { "" } else { "s" };
        write!(
            formatter,
            "the request does not bound the coupling order '{order}', which counts the loops of \
             counterterms, and leaves out {count} counterterm rule{plural}: "
        )?;
        for (index, rule) in rules.iter().take(Self::NAMED).enumerate() {
            let separator = if index == 0 { "" } else { ", " };
            write!(formatter, "{separator}'{rule}'")?;
        }
        if let Some(more) = count.checked_sub(Self::NAMED).filter(|more| *more > 0) {
            write!(formatter, " and {more} more")?;
        }
        write!(
            formatter,
            ". Ask for a power of '{order}' to include such rules, or set it to 0"
        )
    }
}

impl Request {
    /// Refuse a request that asks for counterterm rules and leaves them out by not naming the
    /// order that counts their loops. Like [`Self::validate_cross_section_states`], generation
    /// checks this, not request validation, so such a request can still be parsed, named and
    /// stored.
    pub(crate) fn validate_counterterms(
        &self,
        model: &Model,
        signatures: &VertexSignatures,
    ) -> Result<(), GenerationError> {
        let Some(omitted) = signatures.omitted.clone() else {
            return Ok(());
        };
        if !self.restrictions.vertex_allow.is_empty() {
            return Err(GenerationError::SelectedCountertermsLeftOut { omitted });
        }
        let ranges = [
            &self.orders.plain,
            &self.orders.squared,
            &self.cuts.amplitude.orders.plain,
        ];
        let powers = (self.orders.perturbative.iter()).filter(|(_, power)| **power != 0);
        let names = ranges.iter().flat_map(|table| table.keys());
        for name in names.chain(powers.map(|(name, _)| name)) {
            // The maximum 0 in one table asks for no rule, whatever the others say.
            let maxima = (ranges.iter()).filter_map(|table| table.get(name)?.bounds().1);
            if maxima.min() == Some(0) {
                continue;
            }
            let carriers: Vec<_> = (model.vertex_rules().iter())
                .map(|rule| (&rule.name, rule.coupling_orders(model)))
                .filter(|(_, orders)| orders.get(name).is_some_and(|power| *power != 0))
                .collect();
            let bounds = &signatures.bounds;
            if !(carriers.iter()).all(|(_, orders)| bounds.needs_default(orders)) {
                continue;
            }
            // Naming the order that counts loops brings back no rule that the request excludes by
            // itself.
            let rules: Vec<_> = (carriers.into_iter())
                .filter(|(rule, _)| omitted.rules.contains(rule))
                .map(|(rule, _)| rule.clone())
                .collect();
            if !rules.is_empty() {
                let order = omitted.order;
                return Err(GenerationError::OrderOfOmittedCounterterms {
                    name: name.clone(),
                    omitted: OmittedCounterterms { order, rules },
                });
            }
        }
        Ok(())
    }
}
