//! Laurent series of counterterm couplings in the regulator.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use thiserror::Error;

use super::{export_expression, parse_expression};
use crate::{EntityKind, ModelError, ModelValidationError};

/// Serialised Laurent block of a coupling: the regulator and the coefficient
/// of each of its powers.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct LaurentDefinition {
    pub variable: String,
    pub terms: BTreeMap<i32, String>,
}

/// Why a Laurent series could not be built.
///
/// # Examples
///
/// ```
/// use std::collections::BTreeMap;
///
/// use feynkit_model::{LaurentError, LaurentSeries};
/// use symbolica::{atom::Atom, symbol};
///
/// let eps = symbol!("UFO::eps");
/// let error = LaurentSeries::try_new(eps, BTreeMap::from([(-1, Atom::var(eps))])).unwrap_err();
/// assert_eq!(error, LaurentError::CoefficientDependsOnVariable { power: -1 });
/// ```
#[derive(Clone, Debug, Error, PartialEq, Eq)]
pub enum LaurentError {
    /// A coefficient still contains the expansion variable.
    #[error("the coefficient of power {power} depends on the expansion variable")]
    CoefficientDependsOnVariable {
        /// Power of the offending coefficient.
        power: i32,
    },
}

/// A finite Laurent series `sum_k c_k x^k` in one variable `x`, with
/// coefficients `c_k` that do not depend on `x`.
///
/// Counterterm couplings of loop order `l` have poles up to `x^-l` in the
/// regulator. Coefficients may contain other symbols, such as the
/// evanescent tag, polynomially or otherwise. Zero coefficients are not
/// stored, so the representation is canonical.
///
/// # Examples
///
/// ```
/// use std::collections::BTreeMap;
///
/// use feynkit_model::LaurentSeries;
/// use symbolica::{atom::{Atom, AtomCore}, parse, symbol};
///
/// let eps = symbol!("UFO::eps");
/// let series = LaurentSeries::try_new(
///     eps,
///     BTreeMap::from([(-1, parse!("UFO::g^2")), (0, parse!("2*UFO::g^2")), (1, Atom::Zero)]),
/// )?;
/// assert_eq!(series.pole_order(), 1);
/// assert!(series.coefficient(1).is_none());
/// assert!(series.agrees_with(&parse!("UFO::g^2/UFO::eps + 2*UFO::g^2")));
/// # Ok::<(), feynkit_model::LaurentError>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct LaurentSeries {
    variable: Symbol,
    terms: BTreeMap<i32, Atom>,
}

impl LaurentSeries {
    /// Build a series from its coefficients, dropping zero coefficients.
    ///
    /// # Errors
    ///
    /// Returns [`LaurentError::CoefficientDependsOnVariable`] if a
    /// coefficient contains `variable`.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::collections::BTreeMap;
    ///
    /// use feynkit_model::LaurentSeries;
    /// use symbolica::{parse, symbol};
    ///
    /// let series = LaurentSeries::try_new(symbol!("UFO::eps"), BTreeMap::from([(-2, parse!("3"))]))?;
    /// assert_eq!(series.terms().len(), 1);
    /// # Ok::<(), feynkit_model::LaurentError>(())
    /// ```
    pub fn try_new(variable: Symbol, terms: BTreeMap<i32, Atom>) -> Result<Self, LaurentError> {
        let mut kept = BTreeMap::new();
        for (power, coefficient) in terms {
            if coefficient.contains_symbol(variable) {
                return Err(LaurentError::CoefficientDependsOnVariable { power });
            }
            if !coefficient.is_zero() {
                kept.insert(power, coefficient);
            }
        }
        Ok(Self {
            variable,
            terms: kept,
        })
    }

    /// The expansion variable.
    ///
    /// # Examples
    ///
    /// See [`LaurentSeries::try_new`]:
    ///
    /// ```
    /// use std::collections::BTreeMap;
    ///
    /// use feynkit_model::LaurentSeries;
    /// use symbolica::symbol;
    ///
    /// let eps = symbol!("UFO::eps");
    /// assert_eq!(LaurentSeries::try_new(eps, BTreeMap::new())?.variable(), eps);
    /// # Ok::<(), feynkit_model::LaurentError>(())
    /// ```
    pub fn variable(&self) -> Symbol {
        self.variable
    }

    /// The non-zero coefficients, keyed by power and ordered by increasing power.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::collections::BTreeMap;
    ///
    /// use feynkit_model::LaurentSeries;
    /// use symbolica::{parse, symbol};
    ///
    /// let series = LaurentSeries::try_new(
    ///     symbol!("UFO::eps"),
    ///     BTreeMap::from([(0, parse!("1")), (-1, parse!("2"))]),
    /// )?;
    /// assert_eq!(series.terms().keys().copied().collect::<Vec<_>>(), [-1, 0]);
    /// # Ok::<(), feynkit_model::LaurentError>(())
    /// ```
    pub fn terms(&self) -> &BTreeMap<i32, Atom> {
        &self.terms
    }

    /// The coefficient of `variable^power`, or `None` if it vanishes.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::collections::BTreeMap;
    ///
    /// use feynkit_model::LaurentSeries;
    /// use symbolica::{parse, symbol};
    ///
    /// let series = LaurentSeries::try_new(symbol!("UFO::eps"), BTreeMap::from([(-1, parse!("5"))]))?;
    /// assert_eq!(series.coefficient(-1), Some(&parse!("5")));
    /// assert_eq!(series.coefficient(0), None);
    /// # Ok::<(), feynkit_model::LaurentError>(())
    /// ```
    pub fn coefficient(&self, power: i32) -> Option<&Atom> {
        self.terms.get(&power)
    }

    /// The highest pole power: `max(0, -lowest power)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::collections::BTreeMap;
    ///
    /// use feynkit_model::LaurentSeries;
    /// use symbolica::{parse, symbol};
    ///
    /// let finite = LaurentSeries::try_new(symbol!("UFO::eps"), BTreeMap::from([(0, parse!("1"))]))?;
    /// assert_eq!(finite.pole_order(), 0);
    /// # Ok::<(), feynkit_model::LaurentError>(())
    /// ```
    pub fn pole_order(&self) -> u32 {
        self.terms
            .keys()
            .next()
            .map_or(0, |lowest| (*lowest).min(0).unsigned_abs())
    }

    /// The series as one expression, `sum_k c_k x^k`.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::collections::BTreeMap;
    ///
    /// use feynkit_model::LaurentSeries;
    /// use symbolica::{atom::AtomCore, parse, symbol};
    ///
    /// let series = LaurentSeries::try_new(symbol!("UFO::eps"), BTreeMap::from([(-1, parse!("2"))]))?;
    /// assert_eq!(series.to_expression(), parse!("2/UFO::eps"));
    /// # Ok::<(), feynkit_model::LaurentError>(())
    /// ```
    pub fn to_expression(&self) -> Atom {
        let variable = Atom::var(self.variable);
        self.terms
            .iter()
            .fold(Atom::Zero, |sum, (power, coefficient)| {
                sum + coefficient * variable.pow(Atom::num(*power))
            })
    }

    /// Whether `expression` equals the series identically, after expansion.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::collections::BTreeMap;
    ///
    /// use feynkit_model::LaurentSeries;
    /// use symbolica::{parse, symbol};
    ///
    /// let series = LaurentSeries::try_new(symbol!("UFO::eps"), BTreeMap::from([(-1, parse!("UFO::a+UFO::b"))]))?;
    /// assert!(series.agrees_with(&parse!("UFO::a/UFO::eps + UFO::b/UFO::eps")));
    /// assert!(!series.agrees_with(&parse!("UFO::a/UFO::eps")));
    /// # Ok::<(), feynkit_model::LaurentError>(())
    /// ```
    pub fn agrees_with(&self, expression: &Atom) -> bool {
        (expression - self.to_expression()).expand().is_zero()
    }

    pub(crate) fn from_definition(
        coupling: &str,
        definition: &LaurentDefinition,
    ) -> Result<Self, ModelError> {
        let variable = parse_expression(
            EntityKind::Coupling,
            coupling,
            "laurent.variable",
            &definition.variable,
        )?;
        let AtomView::Var(variable) = variable.as_view() else {
            return Err(ModelError::Validation(
                ModelValidationError::LaurentVariable {
                    coupling: coupling.to_owned(),
                    variable: definition.variable.clone(),
                },
            ));
        };
        let variable = variable.get_symbol();
        let terms = definition
            .terms
            .iter()
            .map(|(power, coefficient)| {
                parse_expression(EntityKind::Coupling, coupling, "laurent.terms", coefficient)
                    .map(|coefficient| (*power, coefficient))
            })
            .collect::<Result<BTreeMap<_, _>, _>>()?;
        Self::try_new(variable, terms).map_err(|source| {
            ModelError::Validation(ModelValidationError::LaurentCoefficient {
                coupling: coupling.to_owned(),
                source,
            })
        })
    }

    pub(crate) fn definition(&self) -> LaurentDefinition {
        LaurentDefinition {
            variable: export_expression(&Atom::var(self.variable)),
            terms: self
                .terms
                .iter()
                .map(|(power, coefficient)| (*power, export_expression(coefficient)))
                .collect(),
        }
    }
}
