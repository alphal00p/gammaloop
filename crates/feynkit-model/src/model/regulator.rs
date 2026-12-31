//! The regulator of a model file: what the file states about the regularization that its
//! counterterms belong to, and the Laurent coefficients of a coupling with a pole.

use std::collections::BTreeMap;
use std::fmt::{Formatter, Result as FmtResult};

use serde::de::{Error, MapAccess, Visitor};
use serde::{Deserialize, Deserializer, Serialize};
use symbolica::atom::{Atom, AtomCore, Symbol};
use symbolica::symbol;

use super::{Coupling, Model, names};
use crate::{ModelError, ModelValidationError};

/// The treatment of γ5 and of the Lorentz indices that the counterterms of a model belong to. It
/// does not say which finite counterterms were chosen.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum RegularizationScheme {
    /// The scheme of Breitenlohner, Maison, 't Hooft and Veltman.
    #[serde(rename = "BMHV")]
    Bmhv,
}

impl RegularizationScheme {
    /// The word for this scheme in a model file.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Bmhv => "BMHV",
        }
    }
}

/// Dimensional regularization with d = 4 - 2ε, as the counterterms of a model file have it.
///
/// ```
/// use feynkit_model::{Model, ModelError, RegularizationScheme};
/// let file = Model::phi4().to_json()?.replacen('{', r#"{"schema_version":2,"#, 1);
/// let end = r#","regularization":{"scheme":"BMHV","epsilon":"eps"}}"#;
/// let model = Model::from_json(&format!("{}{end}", file.strip_suffix('}').expect("an object")))?;
/// let regularization = model.regularization().expect("the file has it");
/// assert_eq!(regularization.scheme, Some(RegularizationScheme::Bmhv));
/// assert_eq!(regularization.symbol(), symbolica::symbol!("UFO::eps"));
/// # Ok::<(), ModelError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Regularization {
    /// The treatment of γ5 and of the indices that the counterterms belong to. A file need not state
    /// it. How the divergences are subtracted, for example in MS or in MS-bar, is stated nowhere.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scheme: Option<RegularizationScheme>,
    /// The name of ε in the expressions of the couplings. No parameter, coupling, function or form
    /// factor has this name, and no argument of a function.
    pub epsilon: String,
}

impl Regularization {
    /// The Symbolica symbol `UFO::<epsilon>`.
    ///
    /// # Panics
    ///
    /// Panics if Symbolica cannot have a symbol of this name. A model checks the name.
    #[must_use]
    pub fn symbol(&self) -> Symbol {
        symbol!(&format!("UFO::{}", self.epsilon))
    }

    /// Check the name of ε, and declare its symbol before an expression of the file does. With an
    /// attribute, the symbol would not keep its powers apart in the terms.
    pub(super) fn validate_name(&self) -> Result<(), ModelError> {
        if !names::is_symbol_name(&self.epsilon) {
            self.refused(
                "is built in, such as `gamma`, or not plain, such as `a::b` and `x_`: choose another one",
            )
        } else if self.symbol().has_attributes() {
            self.refused("has attributes in this process: choose another one")
        } else if names::is_indexed(&self.epsilon) {
            self.refused("is that of a tensor or an index: choose another one")
        } else {
            Ok(())
        }
    }

    fn refused(&self, reason: &'static str) -> Result<(), ModelError> {
        let name = self.epsilon.clone();
        Err(ModelValidationError::RegulatorName { name, reason }.into())
    }
}

/// `laurent` of a coupling.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct LaurentDefinition {
    pub variable: String,
    #[serde(deserialize_with = "distinct_powers")]
    pub terms: BTreeMap<i32, String>,
}

/// Read `terms`. A derived reader keeps the last one of two terms with the same power.
fn distinct_powers<'de, D>(deserializer: D) -> Result<BTreeMap<i32, String>, D::Error>
where
    D: Deserializer<'de>,
{
    struct Terms;
    impl<'de> Visitor<'de> for Terms {
        type Value = BTreeMap<i32, String>;

        fn expecting(&self, formatter: &mut Formatter<'_>) -> FmtResult {
            formatter.write_str("an object with a coefficient for each power")
        }

        fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Self::Value, A::Error> {
            let mut terms = BTreeMap::new();
            while let Some((power, term)) = map.next_entry()? {
                if terms.insert(power, term).is_some() {
                    let text = format_args!("`terms` has the power {power} twice");
                    return Err(A::Error::custom(text));
                }
            }
            Ok(terms)
        }
    }
    deserializer.deserialize_map(Terms)
}

impl LaurentDefinition {
    /// The coefficients of the coupling of this name, read with `parse`.
    pub(super) fn read(
        &self,
        coupling: &str,
        regularization: Option<&Regularization>,
        parse: impl Fn(&str) -> Result<Atom, ModelError>,
    ) -> Result<BTreeMap<i32, Atom>, ModelError> {
        let variable = &self.variable;
        let reason = match regularization {
            None => "needs `regularization` of the model, which names the regulator".to_owned(),
            Some(stated) if stated.epsilon != *variable => format!(
                "has the `variable` '{variable}', but `regularization` names the regulator '{}'",
                stated.epsilon
            ),
            Some(_) => {
                let terms = self.terms.iter();
                return terms
                    .map(|(&power, term)| Ok((power, parse(term)?)))
                    .collect();
            }
        };
        Err(invalid(coupling, reason))
    }
}

fn invalid(coupling: &str, reason: String) -> ModelError {
    ModelValidationError::Laurent {
        coupling: coupling.to_owned(),
        reason,
    }
    .into()
}

impl Coupling {
    /// Whether the coupling has a power of the regulator other than 0. Such a coupling has no
    /// number: [`Self::value`] is `None`, whatever is evaluated.
    #[must_use]
    pub fn depends_on_regulator(&self) -> bool {
        (self.laurent.iter()).any(|terms| terms.keys().any(|&power| power != 0))
    }

    /// Check the Laurent coefficients against the expression. A term is zero if it expands to zero
    /// with the parameters as independent symbols. One that vanishes by their values is accepted,
    /// because a restriction can make a parameter zero.
    fn validate_laurent(&self, epsilon: Option<Symbol>) -> Result<(), ModelError> {
        let invalid = |reason: String| Err(invalid(&self.name, reason));
        let Some(epsilon) = epsilon else {
            return Ok(());
        };
        let name = epsilon.get_stripped_name();
        let has_regulator = self.expression.contains_symbol(epsilon);
        let Some(terms) = &self.laurent else {
            return if has_regulator {
                invalid(format!(
                    "is missing, but `expression` has the regulator '{name}'"
                ))
            } else {
                Ok(())
            };
        };
        if terms.is_empty() {
            return invalid("has no `terms`".to_owned());
        }
        let mut rest = self.expression.clone();
        for (&power, term) in terms {
            if term.expand().is_zero() {
                return invalid(format!("has the term 0 at the power {power}: leave it out"));
            }
            if term.contains_symbol(epsilon) {
                return invalid(format!(
                    "has the regulator '{name}' in the term at the power {power}"
                ));
            }
            rest -= term * Atom::var(epsilon).pow(power);
        }
        let rest = rest.expand();
        if !rest.is_zero() {
            return invalid(format!(
                "does not add up to `expression`: without the terms, {rest} is left"
            ));
        }
        if self.depends_on_regulator() && self.value.is_some() {
            return invalid(format!(
                "has a power of '{name}' other than 0, so that the coupling has no number, but `value` states one"
            ));
        }
        // Its number would need a value of the regulator, which no evaluation has.
        if !self.depends_on_regulator() && has_regulator {
            return invalid(format!(
                "has the power 0 alone, but `expression` has the regulator '{name}': write it without"
            ));
        }
        Ok(())
    }
}

impl Model {
    /// The regularization that the counterterms of this model belong to, if the file states one.
    #[must_use]
    pub fn regularization(&self) -> Option<&Regularization> {
        self.regularization.as_ref()
    }

    /// Check that no parameter, coupling, function or form factor has the name of the regulator, and
    /// check the couplings whose expression has it.
    pub(super) fn validate_regulator(&self) -> Result<(), ModelError> {
        let regularization = self.regularization();
        if let Some(stated) = regularization
            && (self.scalar_names()).any(|(_, name)| names::bare(name) == stated.epsilon)
        {
            return stated.refused(
                "is also the name of a parameter, a coupling, a function or a form factor",
            );
        }
        let epsilon = regularization.map(Regularization::symbol);
        (self.couplings().iter()).try_for_each(|coupling| coupling.validate_laurent(epsilon))
    }
}
