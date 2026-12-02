use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::coefficient::CoefficientView;
use symbolica::domains::rational::Rational;

use super::network;
use super::{CS, ColorCasimirSettings};

pub(super) fn color_casimir_basis_impl(
    expression: AtomView<'_>,
    fundamental_rep: AtomView<'_>,
    adjoint_rep: AtomView<'_>,
    settings: ColorCasimirSettings,
) -> Atom {
    let Some(rewriter) = ColorCasimirRewriter::new(fundamental_rep, adjoint_rep, settings) else {
        return expression.to_owned();
    };
    rewriter.run(expression)
}

struct ColorCasimirRewriter {
    settings: ColorCasimirSettings,
    fundamental_rep: Atom,
    adjoint_rep: Atom,
    fundamental_dimension: Atom,
    adjoint_dimension: Atom,
}

impl ColorCasimirRewriter {
    fn new(
        fundamental_rep: AtomView<'_>,
        adjoint_rep: AtomView<'_>,
        settings: ColorCasimirSettings,
    ) -> Option<Self> {
        let fundamental_dimension =
            Self::representation_dimension(fundamental_rep, CS.fundamental_rep)?;
        let adjoint_dimension = Self::representation_dimension(adjoint_rep, CS.adjoint_rep)?;
        Some(Self {
            settings,
            fundamental_rep: fundamental_rep.to_owned(),
            adjoint_rep: adjoint_rep.to_owned(),
            fundamental_dimension,
            adjoint_dimension,
        })
    }

    fn run(&self, expression: AtomView<'_>) -> Atom {
        expression.to_owned().replace_map(|arg, _context, out| {
            if let Some(replacement) = self.rewrite_node(arg) {
                **out = replacement;
                return;
            }
            // Function arguments may carry tensor-interface or occurrence metadata.
            // Treat the function as an atomic coefficient and only rewrite an exact
            // invariant function matched above.
            if matches!(arg, AtomView::Fun(_)) {
                **out = arg.to_owned();
            }
        })
    }

    fn rewrite_node(&self, arg: AtomView<'_>) -> Option<Atom> {
        if self.settings.substitute_fundamental_index && arg == self.fundamental_index().as_view() {
            return Some(Atom::num(1) / Atom::num(2));
        }

        if Self::is_symbolic_dimension(&self.adjoint_dimension)
            && arg == self.adjoint_dimension.as_view()
        {
            return Some(self.adjoint_dimension_in_casimirs());
        }
        if self.settings.rewrite_fundamental_dimension
            && Self::is_symbolic_dimension(&self.fundamental_dimension)
            && arg == self.fundamental_dimension.as_view()
        {
            return Some(self.adjoint_casimir());
        }

        let AtomView::Pow(power) = arg else {
            return None;
        };
        let (base, exponent) = power.get_base_exp();
        let exponent = Self::integer_exponent(exponent)?;
        if Self::is_symbolic_dimension(&self.adjoint_dimension)
            && base == self.adjoint_dimension.as_view()
        {
            return Some(Self::atom_integral_power(
                self.adjoint_dimension_in_casimirs(),
                exponent,
            ));
        }
        if self.settings.rewrite_fundamental_dimension
            && Self::is_symbolic_dimension(&self.fundamental_dimension)
            && base == self.fundamental_dimension.as_view()
        {
            return Some(Self::atom_integral_power(self.adjoint_casimir(), exponent));
        }
        None
    }

    /// Uses `d_A T_F = d_F C_F`, with the optional SU(N) conventions
    /// applied while constructing the replacement so the pass is idempotent.
    fn adjoint_dimension_in_casimirs(&self) -> Atom {
        let fundamental_dimension = if self.settings.rewrite_fundamental_dimension
            && Self::is_symbolic_dimension(&self.fundamental_dimension)
        {
            self.adjoint_casimir()
        } else {
            self.fundamental_dimension.clone()
        };
        fundamental_dimension * self.fundamental_casimir() / self.normalized_fundamental_index()
    }

    fn fundamental_casimir(&self) -> Atom {
        CS.cas(Atom::num(2), self.fundamental_rep.clone())
    }

    fn adjoint_casimir(&self) -> Atom {
        CS.cas(Atom::num(2), self.adjoint_rep.clone())
    }

    fn fundamental_index(&self) -> Atom {
        CS.idx(Atom::num(2), self.fundamental_rep.clone())
    }

    fn normalized_fundamental_index(&self) -> Atom {
        if self.settings.substitute_fundamental_index {
            Atom::num(1) / Atom::num(2)
        } else {
            self.fundamental_index()
        }
    }

    fn representation_dimension(rep: AtomView<'_>, symbol: Symbol) -> Option<Atom> {
        let AtomView::Fun(function) = rep else {
            return None;
        };
        if function.get_symbol() != symbol || function.get_nargs() != 1 {
            return None;
        }
        function.iter().next().map(|dimension| dimension.to_owned())
    }

    fn is_symbolic_dimension(dimension: &Atom) -> bool {
        !matches!(dimension.as_view(), AtomView::Num(_))
    }

    fn atom_integral_power(base: Atom, exponent: i64) -> Atom {
        match exponent {
            0 => Atom::num(1),
            1 => base,
            _ => base.pow(Atom::num(exponent)),
        }
    }

    fn integer_exponent(expr: AtomView<'_>) -> Option<i64> {
        let AtomView::Num(number) = expr else {
            return None;
        };
        let CoefficientView::Natural(value, 1, 0, 1) = number.get_coeff_view() else {
            return None;
        };
        Some(value)
    }
}

pub struct CofDimensionInvariantRewriter;

impl CofDimensionInvariantRewriter {
    pub(crate) fn run(&self, expression: AtomView<'_>) -> Atom {
        expression.to_owned().replace_map(|arg, _context, out| {
            if let Some(replacement) = self.rewrite_node(arg) {
                **out = replacement;
            }
        })
    }

    fn rewrite_node(&self, arg: AtomView<'_>) -> Option<Atom> {
        let AtomView::Fun(f) = arg else {
            return None;
        };

        if f.get_symbol() == CS.idx && f.get_nargs() == 2 {
            let args = f.iter().collect::<Vec<_>>();
            return self.rewrite_index(args[0], args[1]);
        }

        if f.get_symbol() == CS.cas && f.get_nargs() == 2 {
            let args = f.iter().collect::<Vec<_>>();
            return self.rewrite_casimir(args[0], args[1]);
        }

        if f.get_symbol() == CS.gram && f.get_nargs() == 3 {
            let args = f.iter().collect::<Vec<_>>();
            return self.rewrite_gram(args[0], args[1], args[2]);
        }

        if let Some(name) = network::invariant_name(f.get_symbol()) {
            let args = f.iter().collect::<Vec<_>>();
            return self.rewrite_named(name, &args);
        }

        None
    }

    /// A named invariant of the closed-network reducer, or a Gram invariant
    /// of degree five or six, from its SU(N) table.
    fn rewrite_named(&self, name: &str, args: &[AtomView<'_>]) -> Option<Atom> {
        let mut n: Option<Atom> = None;
        let mut adjoint = Vec::with_capacity(args.len());
        for arg in args {
            let candidate = if let Some(dimension) = Self::fundamental_dimension(*arg) {
                adjoint.push(false);
                dimension
            } else {
                let dimension = Self::adjoint_dimension(*arg)?;
                adjoint.push(true);
                Self::fundamental_dimension_from_adjoint_dimension(dimension.as_view())?
            };
            match &n {
                Some(existing) if *existing != candidate => return None,
                Some(_) => {}
                None => n = Some(candidate),
            }
        }
        let n = n?;
        let terms = network::su_n_terms(name, &adjoint)?;
        Some(Atom::add_many(terms.iter().map(|&(power, num, den)| {
            Atom::num(Rational::new(num, den)) * n.clone().pow(Atom::num(power as i64))
        })))
    }

    fn rewrite_index(&self, degree: AtomView<'_>, rep: AtomView<'_>) -> Option<Atom> {
        if Self::positive_integer(degree)? != 2 {
            return None;
        }

        Self::fundamental_dimension(rep).map(|_| Atom::num(1) / Atom::num(2))
    }

    fn rewrite_casimir(&self, degree: AtomView<'_>, rep: AtomView<'_>) -> Option<Atom> {
        if Self::positive_integer(degree)? != 2 {
            return None;
        }

        if let Some(dimension) = Self::fundamental_dimension(rep) {
            return Some(Self::fundamental_quadratic_casimir(dimension));
        }

        let dimension = Self::adjoint_dimension(rep)?;
        Self::fundamental_dimension_from_adjoint_dimension(dimension.as_view())
    }

    fn rewrite_gram(
        &self,
        degree: AtomView<'_>,
        left_rep: AtomView<'_>,
        right_rep: AtomView<'_>,
    ) -> Option<Atom> {
        let degree = Self::positive_integer(degree)?;
        if let Some(name) = match degree {
            5 => Some("d55"),
            6 => Some("d66"),
            7 => Some("d77"),
            8 => Some("d88"),
            _ => None,
        } {
            // Adjoint first, as the closed-network reducer writes them.
            let (left, right) = if Self::adjoint_dimension(right_rep).is_some()
                && Self::fundamental_dimension(left_rep).is_some()
            {
                (right_rep, left_rep)
            } else {
                (left_rep, right_rep)
            };
            return self.rewrite_named(name, &[left, right]);
        }
        if let (Some(left), Some(right)) = (
            Self::fundamental_dimension(left_rep),
            Self::fundamental_dimension(right_rep),
        ) {
            if left != right {
                return None;
            }
            return match degree {
                3 => Some(Self::fundamental_gram_three(left)),
                4 => Some(Self::fundamental_gram_four(left)),
                _ => None,
            };
        }

        if degree != 4 {
            return None;
        }
        // Mixed contraction d_A^{abcd} d_F^{abcd} of normalized symmetric
        // traces, as in color.h's d44(A,F): N (N^2-1)(N^2+6)/48.
        for (adjoint, fundamental) in [(left_rep, right_rep), (right_rep, left_rep)] {
            if let (Some(adjoint), Some(n)) = (
                Self::adjoint_dimension(adjoint),
                Self::fundamental_dimension(fundamental),
            ) {
                if Self::fundamental_dimension_from_adjoint_dimension(adjoint.as_view())? != n {
                    return None;
                }
                let n_squared = n.clone().pow(Atom::num(2));
                return Some(
                    n * (n_squared.clone() - Atom::one()) * (n_squared + Atom::num(6))
                        / Atom::num(48),
                );
            }
        }
        let left = Self::adjoint_dimension(left_rep)?;
        if Self::adjoint_dimension(right_rep)? != left {
            return None;
        }
        let n = Self::fundamental_dimension_from_adjoint_dimension(left.as_view())?;
        let n_squared = n.pow(Atom::num(2));
        // Full contraction of normalized symmetric adjoint traces, as in
        // color.h's d44(A,A); this invariant is not divided by d_A.
        Some(
            n_squared.clone() * (n_squared.clone() - Atom::one()) * (n_squared + Atom::num(36))
                / Atom::num(24),
        )
    }

    fn fundamental_quadratic_casimir(n: Atom) -> Atom {
        (n.clone().pow(Atom::num(2)) - Atom::num(1)) / (Atom::num(2) * n)
    }

    fn fundamental_gram_three(n: Atom) -> Atom {
        let n_squared = n.clone().pow(Atom::num(2));
        (n_squared.clone() - Atom::num(1)) * (n_squared - Atom::num(4)) / (Atom::num(16) * n)
    }

    fn fundamental_gram_four(n: Atom) -> Atom {
        let n_squared = n.clone().pow(Atom::num(2));
        let n_fourth = n_squared.clone().pow(Atom::num(2));
        (n_squared.clone() - Atom::num(1)) * (n_fourth - Atom::num(6) * n_squared + Atom::num(18))
            / (Atom::num(96) * n.pow(Atom::num(2)))
    }

    fn fundamental_dimension(rep: AtomView<'_>) -> Option<Atom> {
        Self::representation_dimension(rep, CS.fundamental_rep)
    }

    fn adjoint_dimension(rep: AtomView<'_>) -> Option<Atom> {
        Self::representation_dimension(rep, CS.adjoint_rep)
    }

    fn representation_dimension(rep: AtomView<'_>, symbol: Symbol) -> Option<Atom> {
        let AtomView::Fun(f) = rep else {
            return None;
        };
        if f.get_symbol() != symbol || f.get_nargs() != 1 {
            return None;
        }

        f.iter().next().map(|dimension| {
            if let AtomView::Var(symbol) = dimension
                && let Some(payload) = crate::CookSettings::dimension_payload(symbol.get_symbol())
            {
                return payload;
            }
            dimension.to_owned()
        })
    }

    fn fundamental_dimension_from_adjoint_dimension(dimension: AtomView<'_>) -> Option<Atom> {
        let default_adjoint_dimension = Atom::var(CS.nc).pow(Atom::num(2)) - Atom::num(1);
        if dimension == default_adjoint_dimension.as_view() {
            return Some(Atom::var(CS.nc));
        }

        let dimension_plus_one = dimension.to_owned() + Atom::num(1);
        if let Some(root) = Self::square_root_of_square(dimension_plus_one.as_view()) {
            return Some(root);
        }

        Self::integer_square_root_of_plus_one(dimension)
    }

    fn square_root_of_square(expr: AtomView<'_>) -> Option<Atom> {
        let AtomView::Pow(pow) = expr else {
            return None;
        };
        let (base, exponent) = pow.get_base_exp();
        (Self::positive_integer(exponent)? == 2).then(|| base.to_owned())
    }

    fn integer_square_root_of_plus_one(expr: AtomView<'_>) -> Option<Atom> {
        let natural = Self::natural_number(expr)?;
        let root = integer_sqrt(natural + 1)?;
        (root * root == natural + 1).then(|| Atom::num(root))
    }

    fn positive_integer(expr: AtomView<'_>) -> Option<i64> {
        let value = Self::natural_number(expr)?;
        (value > 0).then_some(value)
    }

    fn natural_number(expr: AtomView<'_>) -> Option<i64> {
        let AtomView::Num(number) = expr else {
            return None;
        };
        let CoefficientView::Natural(value, 1, 0, 1) = number.get_coeff_view() else {
            return None;
        };
        Some(value)
    }
}

fn integer_sqrt(value: i64) -> Option<i64> {
    if value < 0 {
        return None;
    }
    let mut root = (value as f64).sqrt() as i64;
    while root
        .saturating_add(1)
        .saturating_mul(root.saturating_add(1))
        <= value
    {
        root += 1;
    }
    while root.saturating_mul(root) > value {
        root -= 1;
    }
    Some(root)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::color::ColorSimplifier;
    use crate::representations::{ColorAdjoint, ColorFundamental};
    use spenso::structure::representation::RepName;
    use symbolica::{function, symbol};

    #[test]
    fn adjoint_quartic_gram_uses_explicit_su_n_conventions() {
        crate::test_support::test_initialize();
        for (dimension, expected) in [(3, 20), (8, 135), (15, 520)] {
            let rep = ColorAdjoint {}.to_symbolic([Atom::num(dimension)]);
            let invariant = CS.gram(Atom::num(4), rep.clone(), rep);
            assert_eq!(invariant.to_cof_dimension_invariants(), Atom::num(expected));
        }

        let n = Atom::var(symbol!("adjoint_quartic_n"));
        let n_squared = n.pow(2);
        let dimension = n_squared.clone() - Atom::one();
        let rep = ColorAdjoint {}.to_symbolic([dimension.clone()]);
        let invariant = CS.gram(Atom::num(4), rep.clone(), rep);
        let expected = n_squared.clone() * dimension * (n_squared + Atom::num(36)) / Atom::num(24);
        let spectator = (Atom::var(symbol!("adjoint_quartic_x"))
            + Atom::var(symbol!("adjoint_quartic_y")))
        .pow(10);
        let result = (&invariant * &spectator).to_cof_dimension_invariants();
        assert_eq!(result, expected * spectator);
        assert_eq!(result.to_cof_dimension_invariants(), result);
    }

    /// d_A^{abcd} d_F^{abcd} = N (N^2-1)(N^2+6)/48, as color.h's d44(A,F).
    #[test]
    fn mixed_quartic_gram_uses_explicit_su_n_conventions() {
        crate::test_support::test_initialize();
        for (n, expected) in [
            (2, Atom::num(5) / Atom::num(4)),
            (3, Atom::num(15) / Atom::num(2)),
        ] {
            let adjoint = ColorAdjoint {}.to_symbolic([Atom::num(n * n - 1)]);
            let fundamental = ColorFundamental {}.to_symbolic([Atom::num(n)]);
            for invariant in [
                CS.gram(Atom::num(4), adjoint.clone(), fundamental.clone()),
                CS.gram(Atom::num(4), fundamental.clone(), adjoint.clone()),
            ] {
                assert_eq!(invariant.to_cof_dimension_invariants(), expected);
            }
        }
    }

    #[test]
    fn adjoint_quartic_gram_retains_unrecognized_or_mismatched_spaces() {
        crate::test_support::test_initialize();
        let adjoint = |dimension| ColorAdjoint {}.to_symbolic([dimension]);
        let a8 = adjoint(Atom::num(8));
        for invariant in [
            CS.gram(Atom::num(4), a8.clone(), adjoint(Atom::num(3))),
            CS.gram(
                Atom::num(4),
                a8.clone(),
                ColorFundamental {}.to_symbolic([Atom::num(4)]),
            ),
            CS.gram(Atom::num(3), a8.clone(), a8),
            {
                let unknown = adjoint(Atom::var(symbol!("adjoint_quartic_dA")));
                CS.gram(Atom::num(4), unknown.clone(), unknown)
            },
            {
                let unknown = adjoint(Atom::num(7));
                CS.gram(Atom::num(4), unknown.clone(), unknown)
            },
        ] {
            assert_eq!(invariant.to_cof_dimension_invariants(), invariant);
        }
    }

    #[test]
    fn casimir_substitution_preserves_factored_tensor_spectators() {
        crate::test_support::test_initialize();
        let df = Atom::var(symbol!("casimir_factored_df"));
        let da = Atom::var(symbol!("casimir_factored_da"));
        let fundamental = ColorFundamental {}.to_symbolic([df.clone()]);
        let adjoint = ColorAdjoint {}.to_symbolic([da.clone()]);
        let port = spenso::mink!(4, 97531);
        let a = function!(spenso::tensor_symbol!("casimir_factored_a"), port.clone());
        let b = function!(spenso::tensor_symbol!("casimir_factored_b"), port);
        let x = Atom::var(symbol!("casimir_factored_x"));
        let y = Atom::var(symbol!("casimir_factored_y"));
        // A tensor-bearing sum and a scalar power both remain factored. The
        // dimension inside opaque metadata is deliberately not substituted.
        let metadata = function!(symbol!("casimir_factored_metadata"), df);
        let spectator = (a + b) * (x + y).pow(8) * metadata;
        let source = &da * &spectator;
        let result = source.to_color_casimir(fundamental.as_view(), adjoint.as_view());
        let expected_coefficient = da.to_color_casimir(fundamental.as_view(), adjoint.as_view());
        assert_eq!(result, expected_coefficient * spectator);
        assert_eq!(
            result.to_color_casimir(fundamental.as_view(), adjoint.as_view()),
            result
        );
    }
}
