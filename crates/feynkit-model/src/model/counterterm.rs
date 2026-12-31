//! Counterterm rules: the role of a vertex rule and the coupling order that counts their loops.

use std::fmt::{Display, Formatter, Result as FmtResult};
use std::ops::RangeInclusive;

use serde::{Deserialize, Serialize};

use super::{Model, Order, VertexRule};
use crate::{ModelError, ModelValidationError};

/// What a coupling order counts.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OrderKind {
    /// Powers of a coupling constant.
    #[default]
    Coupling,
    /// The loop order of the counterterm rules: every coupling of a rule has
    /// [`VertexRule::loop_order`] as its power of this order. A model has at most one such order,
    /// and no other order whose name differs from it only in case.
    LoopCounterterm,
}

impl OrderKind {
    /// The word for this kind in a model file.
    ///
    /// ```
    /// use feynkit_model::OrderKind;
    /// assert_eq!(OrderKind::default().as_str(), "coupling");
    /// assert_eq!(OrderKind::LoopCounterterm.as_str(), "loop_counterterm");
    /// ```
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Coupling => "coupling",
            Self::LoopCounterterm => "loop_counterterm",
        }
    }
}

impl Display for OrderKind {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        formatter.write_str(self.as_str())
    }
}

/// What a vertex rule is a part of.
///
/// A counterterm states its loop order twice: as [`VertexRule::loop_order`], and as the power of
/// the order of kind [`OrderKind::LoopCounterterm`] in each of its couplings. The two are compared
/// when the model is read. Generation selects counterterm rules by that order alone.
///
/// ```
/// use feynkit_model::{Model, ModelError, VertexRole};
/// use serde_json::{Value, json};
/// let mut file: Value = serde_json::from_str(&Model::phi4().to_json()?)?;
/// file["schema_version"] = json!(2);
/// let order = json!({
///     "name": "CT", "expansion_order": 99, "hierarchy": 1, "kind": "loop_counterterm"
/// });
/// let mut coupling = file["couplings"][0].clone();
/// coupling["name"] = json!("CT_COUPLING");
/// coupling["expression"] = json!("-1𝑖*lam^2");
/// coupling["orders"] = json!([["SCALAR", 2], ["CT", 1]]);
/// let mut rule = file["vertex_rules"][0].clone();
/// rule["name"] = json!("V_CT");
/// rule["couplings"] = json!([["CT_COUPLING"]]);
/// rule["role"] = json!("ct_finite");
/// rule["loop_order"] = json!(1);
/// for (list, entry) in [("orders", order), ("couplings", coupling), ("vertex_rules", rule)] {
///     file[list].as_array_mut().expect("a list").push(entry);
/// }
/// let model = Model::from_json(&file.to_string())?;
/// assert_eq!(model.vertex_rule("V_CT")?.role, VertexRole::CtFinite);
/// assert_eq!(model.vertex_rule("V_SCALAR")?.role, VertexRole::Tree);
/// assert_eq!(model.loop_counterterm_order(), Some(model.order("CT")?));
/// # Ok::<(), ModelError>(())
/// ```
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum VertexRole {
    /// The Lagrangian without counterterms.
    #[default]
    Tree,
    /// A finite counterterm: its couplings have no power of the regulator but 0. Its value belongs
    /// to one computation of the loop diagrams that it is added to. Of this, the file can state the
    /// treatment of γ5 and of the indices, as the scheme of its
    /// [`Regularization`](super::Regularization), but not how the divergences are subtracted.
    CtFinite,
    /// The poles of a counterterm: every coupling has negative powers of the regulator alone, and
    /// none below minus the loop order. The finite part of the counterterm is a rule of its own.
    CtSingular,
}

impl VertexRole {
    /// The word for this role in a model file.
    ///
    /// ```
    /// use feynkit_model::VertexRole;
    /// assert_eq!(VertexRole::default().as_str(), "tree");
    /// assert_eq!(VertexRole::CtFinite.as_str(), "ct_finite");
    /// assert_eq!(VertexRole::CtSingular.as_str(), "ct_singular");
    /// ```
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Tree => "tree",
            Self::CtFinite => "ct_finite",
            Self::CtSingular => "ct_singular",
        }
    }

    /// The powers of the regulator that the couplings of a rule can have.
    fn regulator_powers(self, loop_order: usize) -> RangeInclusive<i32> {
        match self {
            Self::Tree | Self::CtFinite => 0..=0,
            Self::CtSingular => -i32::try_from(loop_order).unwrap_or(i32::MAX)..=-1,
        }
    }
}

impl Display for VertexRole {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        formatter.write_str(self.as_str())
    }
}

impl Model {
    /// The coupling order of kind [`OrderKind::LoopCounterterm`], if the model declares one.
    ///
    /// Its power in a graph is the sum of the loop orders of the counterterm rules in it.
    ///
    /// ```
    /// use feynkit_model::Model;
    /// assert!(Model::standard_model().loop_counterterm_order().is_none());
    /// ```
    #[must_use]
    pub fn loop_counterterm_order(&self) -> Option<&Order> {
        self.loop_counterterm_orders().next()
    }

    fn loop_counterterm_orders(&self) -> impl Iterator<Item = &Order> {
        (self.orders().iter()).filter(|order| order.kind == OrderKind::LoopCounterterm)
    }

    /// Check the roles and the loop orders of the vertex rules against each other, against the
    /// powers of the order that counts loops of counterterms, and against those of the regulator.
    pub(super) fn validate_counterterms(&self) -> Result<(), ModelError> {
        let mut orders = self.loop_counterterm_orders();
        let order = orders.next();
        if let (Some(first), Some(second)) = (order, orders.next()) {
            return Err(ModelValidationError::SeveralLoopCountertermOrders {
                first: first.name.clone(),
                second: second.name.clone(),
            }
            .into());
        }
        // The text of a request finds an order without regard to case. It would take one for the
        // other: a counterterm for the tree diagrams, or none at all.
        let same = |name: &str| {
            (self.orders().iter())
                .find(|other| other.name != name && other.name.eq_ignore_ascii_case(name))
        };
        if let Some(order) = order
            && let Some(other) = same(&order.name)
        {
            return Err(ModelValidationError::CountertermOrderCase {
                counterterms: order.name.clone(),
                other: other.name.clone(),
            }
            .into());
        }
        for rule in self.vertex_rules() {
            self.validate_loop_order(rule, order)?;
        }
        Ok(())
    }

    fn validate_loop_order(
        &self,
        rule: &VertexRule,
        order: Option<&Order>,
    ) -> Result<(), ModelError> {
        let (role, loop_order) = (rule.role, rule.loop_order);
        if (role == VertexRole::Tree) != (loop_order == 0) {
            return Err(ModelValidationError::LoopOrderOfRole {
                rule: rule.name.clone(),
                role,
                loop_order,
            }
            .into());
        }
        let accepted = role.regulator_powers(loop_order);
        for &id in rule.couplings.iter().flatten().flatten() {
            let coupling = self.coupling_by_id(id)?;
            let powers = (coupling.laurent.as_ref())
                .map_or(vec![0], |terms| terms.keys().copied().collect());
            if let Some(power) = powers.into_iter().find(|power| !accepted.contains(power)) {
                return Err(ModelValidationError::RegulatorPower {
                    rule: rule.name.clone(),
                    role,
                    loop_order,
                    coupling: coupling.name.clone(),
                    power,
                    accepted,
                }
                .into());
            }
        }
        let order = match order {
            Some(order) => order,
            None if role == VertexRole::Tree => return Ok(()),
            None => {
                return Err(ModelValidationError::NoLoopCountertermOrder {
                    rule: rule.name.clone(),
                    loop_order,
                }
                .into());
            }
        };
        let mut couplings = rule.couplings.iter().flatten().flatten().peekable();
        if role != VertexRole::Tree && couplings.peek().is_none() {
            return Err(ModelValidationError::CountertermWithoutCoupling {
                rule: rule.name.clone(),
                role,
            }
            .into());
        }
        for &id in couplings {
            let coupling = self.coupling_by_id(id)?;
            let power = coupling.orders.get(&order.name).copied().unwrap_or(0);
            if power != loop_order {
                return Err(ModelValidationError::CountertermPower {
                    rule: rule.name.clone(),
                    coupling: coupling.name.clone(),
                    order: order.name.clone(),
                    loop_order,
                    power,
                }
                .into());
            }
        }
        Ok(())
    }
}
