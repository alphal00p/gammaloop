use std::collections::BTreeMap;
use std::{fmt, ops::Deref};

use color_eyre::Result;
use idenso::tensor::SymbolicTensor;
use idenso::{CookMode, CookSettings};
use spenso::structure::IndexedStructure;
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::coefficient::CoefficientView;
use thiserror::Error;
use vakint::NumericalEvaluationResult;

use crate::utils::GS;
use crate::uv::approx::integrated::Integrated;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RenormalizationStats {
    pub forest_node_count: usize,
}

/// Why a counterterm cannot be given in the requested form.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum RenormalizationPartError {
    /// ε stands in a denominator with other terms, in a non-integer power or inside a
    /// function, or the value contains a rational polynomial that is stored as one number.
    #[error("the value is no Laurent polynomial in ε")]
    NotLaurent,
    /// The value contains an infinity or an indeterminate such as `0/0`. Such a
    /// number can absorb a power of ε beside it.
    #[error("the value contains an infinite or undefined number")]
    NotFinite,
}

/// The integrated counterterm of a graph.
///
/// With [`PolePart`](crate::uv::ApproximationType::PolePart) the value is `-K Rbar`: minus
/// the pole part (`K` keeps the negative powers of ε) after the subtraction of the
/// subdivergences. This is the counterterm as it is inserted into the rest of the graph.
///
/// With `MUV`, which is the default of the settings (the command `renormalize` uses
/// `PolePart` instead), and with `IR` and `OS`, it is only the integrated finite part
/// that is added back: minus the powers of ε from 0 on of the integrated subtraction
/// term. The local term that belongs to it is not in the value, and the two auxiliary
/// masses of the expansion are set equal, so this is not what one puts back into a larger
/// graph. With `OS` it is only the vacuum part; the on-shell mass term stays in the local
/// term.
#[derive(Clone, Debug)]
pub struct RenormalizationPart {
    pub(crate) expression: Atom,
    pub stats: RenormalizationStats,
    // The public expression uses uncooked labels; its producer retains the
    // corresponding cooked interface for subsequent tensor operations.
    structure: IndexedStructure,
}

impl RenormalizationPart {
    pub fn expression(&self) -> &Atom {
        &self.expression
    }

    pub fn into_expression(self) -> Atom {
        self.expression
    }

    /// The coefficients by their power of ε, lowest first.
    ///
    /// The powers run without a gap from the leading pole to the highest one, and 0 is
    /// always among them. A coefficient counts as zero if its terms cancel in an expansion;
    /// one that is zero only by another identity, such as ζ(2) = π²/6, stays. Outside an
    /// index slot, as after closing two ports with a metric, d is replaced by 4 - 2ε and dh
    /// by -2ε.
    ///
    /// This splits the stored expression, which can be incomplete: the forest cuts off
    /// positive powers, and a pole in a factor of the graph moves this cut to the constant
    /// term or lower. Traces and pairs of gamma matrices that the projector closes are not
    /// evaluated and can still give a d.
    ///
    /// # Errors
    ///
    /// Fails if ε stands in a denominator with other terms, also if it would cancel. So
    /// a projector with 1/(d - 1) is refused, and a factor 1/ε is not. Fails too for a
    /// non-integer power of ε, for ε in a function, for a rational polynomial that is
    /// stored as one number, and for an infinite or undefined number.
    pub fn laurent_coefficients(&self) -> Result<BTreeMap<i64, Atom>, RenormalizationPartError> {
        laurent_coefficients(&self.expression)
    }

    pub(crate) fn new(
        expression: Atom,
        structure: IndexedStructure,
        forest_node_count: usize,
    ) -> Self {
        Self {
            expression,
            stats: RenormalizationStats { forest_node_count },
            structure,
        }
    }

    /// Recover the producer's tensor boundary without inferring the assembled sum.
    pub fn cooked_tensor(&self) -> Result<SymbolicTensor<IndexedStructure>> {
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        Ok(SymbolicTensor::from_produced_indexed_parts(
            cooking.try_cook(self.expression.as_view())?,
            self.structure.clone(),
        )?)
    }
}

/// See [`RenormalizationPart::laurent_coefficients`].
pub(crate) fn laurent_coefficients(
    expression: &Atom,
) -> Result<BTreeMap<i64, Atom>, RenormalizationPartError> {
    if !is_finite(expression) {
        return Err(RenormalizationPartError::NotFinite);
    }
    if has_packed_polynomial(expression) {
        return Err(RenormalizationPartError::NotLaurent);
    }
    // This can make a factor zero, and so remove an infinity or make a new one.
    let expression = Integrated::dimensionally_regularized(expression);
    if !is_finite(&expression) {
        return Err(RenormalizationPartError::NotFinite);
    }
    let split =
        NumericalEvaluationResult::epsilon_coefficients(expression.as_view(), GS.dim_epsilon)
            .map_err(|_| RenormalizationPartError::NotLaurent)?;
    let mut coefficients = BTreeMap::from([(0, Atom::Zero)]);
    for (power, coefficient) in split {
        // Terms that cancel must not survive as an unexpanded sum. This can make a
        // denominator zero too.
        let coefficient = coefficient.expand();
        if !is_finite(&coefficient) {
            return Err(RenormalizationPartError::NotFinite);
        }
        if !coefficient.is_zero() {
            coefficients.insert(power, coefficient);
        }
    }
    let powers = coefficients.keys().copied();
    for power in powers.clone().fold(0, i64::min)..=powers.fold(0, i64::max) {
        coefficients.entry(power).or_insert(Atom::Zero);
    }
    Ok(coefficients)
}

/// True if a rational polynomial is stored as one number in the expression. A replacement
/// or a split does not look into it, so an ε, d or dh in it would be overlooked.
fn has_packed_polynomial(expression: &Atom) -> bool {
    let mut packed = false;
    expression.visitor(&mut |view| {
        if let AtomView::Num(number) = view {
            let number = number.get_coeff_view();
            packed |= matches!(number, CoefficientView::RationalPolynomial(_));
        }
        !packed
    });
    packed
}

/// False if the expression contains an infinite or undefined number, exact or decimal.
fn is_finite(expression: &Atom) -> bool {
    let mut finite = true;
    expression.visitor(&mut |view| {
        if let AtomView::Num(number) = view {
            finite &= match number.get_coeff_view() {
                CoefficientView::Infinity(_) | CoefficientView::Indeterminate => false,
                CoefficientView::Float(real, imaginary) => {
                    real.is_finite() && imaginary.is_finite()
                }
                _ => true,
            };
        }
        finite
    });
    finite
}

impl Deref for RenormalizationPart {
    type Target = Atom;

    fn deref(&self) -> &Self::Target {
        &self.expression
    }
}

impl fmt::Display for RenormalizationPart {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.expression.fmt(f)
    }
}

impl PartialEq for RenormalizationPart {
    fn eq(&self, other: &Self) -> bool {
        self.expression == other.expression && self.structure == other.structure
    }
}

impl Eq for RenormalizationPart {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::initialisation;
    use crate::numerator::aind::Aind;
    use idenso::{bis, gamma};
    use linnet::half_edge::involution::EdgeIndex;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::{chain, mink};
    use symbolica::atom::Symbol;
    use symbolica::coefficient::Coefficient;
    use symbolica::domains::float::Float;
    use symbolica::{function, symbol};

    #[test]
    fn laurent_coefficients_are_complete_or_refused() -> Result<()> {
        initialisation::test_initialise()?;
        let epsilon = Atom::var(GS.dim_epsilon);
        let a = Atom::var(symbol!("renormalization_test::a"));
        let port = function!(GS.loop_mom, 0, mink!(GS.dim, 1));
        // The terms in 1/ε^2 cancel only after the expansion.
        let value = (&a + &epsilon).pow(2) / epsilon.pow(3) * &port
            - Atom::num(2) * &a * &port / epsilon.pow(2);
        let expected = [
            (-3, (a.pow(2) * &port).expand()),
            (-2, Atom::Zero),
            (-1, port.clone()),
            (0, Atom::Zero),
        ];
        assert_eq!(laurent_coefficients(&value)?, BTreeMap::from(expected));
        assert_eq!(
            laurent_coefficients(&Atom::Zero)?,
            BTreeMap::from([(0, Atom::Zero)])
        );

        for value in [
            &a / (Atom::one() + &epsilon) / &epsilon,
            epsilon.pow(Atom::num((-1, 2))),
            function!(Symbol::LOG, &epsilon) / epsilon.pow(2),
            // Each is one number for Symbolica, a rational polynomial.
            epsilon.set_coefficient_ring(GS.dim_epsilon),
            Atom::var(GS.dim).set_coefficient_ring(GS.dim) / &epsilon,
            Atom::var(GS.dim_hat).set_coefficient_ring(GS.dim_hat) / &epsilon,
        ] {
            let refused = Err(RenormalizationPartError::NotLaurent);
            assert_eq!(laurent_coefficients(&value), refused);
        }
        for undefined in [
            Atom::num(Coefficient::Indeterminate),
            Atom::num(Coefficient::Infinity(None)),
            Atom::num(Float::with_val(53, f64::INFINITY)),
            Atom::num(Float::with_val(53, f64::NAN)),
        ] {
            let refused = Err(RenormalizationPartError::NotFinite);
            assert_eq!(laurent_coefficients(&(&a / &epsilon + undefined)), refused);
        }
        // With d = 4 - 2ε this factor becomes zero, and the infinity in the function with it.
        let zero = Atom::var(GS.dim) - Atom::num(4) + Atom::num(2) * &epsilon;
        let infinity = Atom::num(Coefficient::Infinity(None));
        let hidden = &zero * function!(symbol!("renormalization_test::f"), infinity, 2);
        let refused = Err(RenormalizationPartError::NotFinite);
        assert_eq!(laurent_coefficients(&hidden), refused);
        // Both denominators become zero with d = 4 - 2ε, the second one only after the
        // expansion of its coefficient.
        let four = Atom::var(GS.dim) - Atom::var(GS.dim_hat);
        for vanishing in [
            zero,
            (&a + Atom::one()) * four - Atom::num(4) * &a - Atom::num(4),
        ] {
            assert_eq!(
                laurent_coefficients(&(vanishing.pow(-1) + &a / &epsilon)),
                Err(RenormalizationPartError::NotFinite)
            );
        }
        // The first entry is the leading pole, also if a lower power cancels.
        let cancelling = (&a + Atom::one()).pow(2) - &a * (&a + Atom::num(2)) - Atom::one();
        assert_eq!(
            laurent_coefficients(&(cancelling / epsilon.pow(2) + &a / &epsilon))?,
            BTreeMap::from([(-1, a.clone()), (0, Atom::Zero)])
        );

        // d = 4 - 2ε and dh = -2ε outside an index slot; the slot keeps its d.
        let finite = Atom::num(-2) * &port;
        assert_eq!(
            laurent_coefficients(&(Atom::var(GS.dim) * &port / &epsilon))?,
            BTreeMap::from([(-1, Atom::num(4) * &port), (0, finite.clone())])
        );
        assert_eq!(
            laurent_coefficients(&(Atom::var(GS.dim_hat) * &port / &epsilon))?,
            BTreeMap::from([(0, finite)])
        );
        Ok(())
    }

    #[test]
    fn cooked_tensor_recovers_the_producer_open_ports() -> Result<()> {
        initialisation::test_initialise()?;
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let start = bis!(4, Atom::from(Aind::Hedge(0, 0)));
        let end = bis!(4, Atom::from(Aind::Hedge(1, 0)));
        // An integration's private contraction, owned by its producer scope.
        let index = mink!(
            4,
            function!(
                AbstractIndex::scope_symbol(),
                Atom::var(symbol!("renormalization_test::retained_scope")),
                Atom::from(Aind::Dummy(2))
            )
        );
        let raw = chain!(start, end, gamma!(index.clone())) * GS.emr_vec(EdgeIndex::from(0), index);
        let source = SymbolicTensor::infer_indexed(cooking.try_cook(raw.as_view())?)?;
        // A vanishing part cannot reveal its ports through its expression.
        for value in [source.clone(), source.with_produced_expression(Atom::Zero)?] {
            let part = RenormalizationPart::new(
                cooking.uncook(value.expression().as_view()),
                value.structure().clone(),
                1,
            );
            let recovered = part.cooked_tensor()?;
            assert_eq!(recovered.structure(), value.structure());
            assert_eq!(recovered.expression(), value.expression());
        }
        Ok(())
    }
}
