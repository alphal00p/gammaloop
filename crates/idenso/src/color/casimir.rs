use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    coefficient::CoefficientView,
};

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
    // Exact rational terms of a symbolic adjoint dimension with at least two
    // terms, for its multiples. A single-term dimension such as `dA` or `2*n`
    // is matched exactly where it occurs, also inside products. `None` as well
    // when a kept fundamental dimension is, or contains, a multiple of the
    // adjoint one.
    adjoint_dimension_terms: Option<Vec<RationalTerm>>,
}

/// An additive term split into its exact rational coefficient and its
/// unexpanded non-numeric part, which is `1` for a number.
struct RationalTerm {
    coefficient: Atom,
    body: Atom,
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
        // A kept fundamental dimension proportional to the adjoint dimension
        // would read as an adjoint multiple, and so would the sum it exposes
        // once `dA` is replaced by a product containing it, adding a factor on
        // every pass. The same holds for any multiple a later pass visits
        // inside it, such as `S` in `x*S` or `S^2` for `dA = 3*S`. Such an
        // adjoint dimension is only matched exactly.
        let adjoint_dimension_terms = Self::rational_terms(adjoint_dimension.as_view())
            .filter(|terms| terms.len() >= 2)
            .filter(|terms| {
                settings.rewrite_fundamental_dimension
                    || !Self::contains_terms_multiple(terms, fundamental_dimension.as_view())
            });
        Some(Self {
            settings,
            fundamental_rep: fundamental_rep.to_owned(),
            adjoint_rep: adjoint_rep.to_owned(),
            fundamental_dimension,
            adjoint_dimension,
            adjoint_dimension_terms,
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
        // An exact fundamental dimension takes precedence over reading it as
        // an adjoint multiple, as for `dF = 2*S` and `dA = 3*S`.
        if self.settings.rewrite_fundamental_dimension
            && Self::is_symbolic_dimension(&self.fundamental_dimension)
            && arg == self.fundamental_dimension.as_view()
        {
            return Some(self.adjoint_casimir());
        }
        if let Some(factor) = self.adjoint_dimension_multiple(arg) {
            return Some(factor * self.adjoint_dimension_in_casimirs());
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
        if let Some(factor) = self.adjoint_dimension_multiple(base) {
            return Some(Self::atom_integral_power(
                factor * self.adjoint_dimension_in_casimirs(),
                exponent,
            ));
        }
        None
    }

    /// The exact rational factor `c`, whose real and imaginary parts are
    /// rational, when `arg` is `c` times a symbolic adjoint dimension, such as
    /// `1/4*Nc^2 - 1/4` for `Nc^2 - 1` or `1/4*(n+1)^2 - 1/4` for
    /// `(n+1)^2 - 1`. A native composite dimension can absorb such a coefficient
    /// into its terms.
    ///
    /// No multiples are matched when a kept fundamental dimension is or
    /// contains one: its replacement contains it again, so every pass would
    /// add a factor.
    fn adjoint_dimension_multiple(&self, arg: AtomView<'_>) -> Option<Atom> {
        Self::terms_multiple(self.adjoint_dimension_terms.as_deref()?, arg)
    }

    /// Whether `value`, or a subexpression of it that [`Self::run`] visits, is
    /// a multiple of the sum of the `expected` terms. Like [`Self::run`], this
    /// does not descend into function arguments.
    fn contains_terms_multiple(expected: &[RationalTerm], value: AtomView<'_>) -> bool {
        let mut found = false;
        value.visitor(&mut |node| {
            if found || matches!(node, AtomView::Fun(_)) {
                return false;
            }
            found = Self::terms_multiple(expected, node).is_some();
            !found
        });
        found
    }

    /// The exact rational factor `c` when `arg` is `c` times the sum of the
    /// `expected` terms. Terms are paired by their non-numeric parts and must
    /// share one coefficient ratio; nothing is expanded.
    fn terms_multiple(expected: &[RationalTerm], arg: AtomView<'_>) -> Option<Atom> {
        let terms = Self::rational_terms(arg)?;
        if terms.len() != expected.len() {
            return None;
        }
        let mut factor: Option<Atom> = None;
        for term in terms {
            // Canonical sums contain each non-numeric part at most once.
            let partner = expected.iter().find(|partner| partner.body == term.body)?;
            let ratio = &term.coefficient / &partner.coefficient;
            match &factor {
                Some(factor) if *factor != ratio => return None,
                Some(_) => {}
                None => factor = Some(ratio),
            }
        }
        factor
    }

    /// The additive terms of `value`, or `None` when `value` is zero or a
    /// numerical coefficient is not an exact rational, such as a float.
    /// Gaussian rationals such as `i/4` are exact: Dirac traces contribute them
    /// to color coefficients. An exact coefficient of a single sum, as in
    /// `(n^2 - 4)/4` or `-(1 - Nc^2)`, multiplies the coefficient of each of
    /// its terms; the terms themselves are not expanded.
    fn rational_terms(value: AtomView<'_>) -> Option<Vec<RationalTerm>> {
        if value.is_zero() {
            return None;
        }
        if let AtomView::Mul(product) = value
            && product.get_nargs() == 2
            && let Some(scale) = product.get_coefficient()
            && Self::is_exact_rational(scale)
            && let Some(AtomView::Add(sum)) = product.iter().find(|factor| *factor != scale)
        {
            return sum
                .iter()
                .map(|term| {
                    let RationalTerm { coefficient, body } = Self::rational_term(term)?;
                    Some(RationalTerm {
                        coefficient: coefficient * scale.to_owned(),
                        body,
                    })
                })
                .collect();
        }
        match value {
            AtomView::Add(sum) => sum.iter().map(Self::rational_term).collect(),
            _ => Self::rational_term(value).map(|term| vec![term]),
        }
    }

    /// One non-zero additive term split by its exact rational coefficient.
    fn rational_term(term: AtomView<'_>) -> Option<RationalTerm> {
        let coefficient = match term {
            AtomView::Num(_) if term.is_zero() => return None,
            AtomView::Num(_) => {
                return Self::is_exact_rational(term).then(|| RationalTerm {
                    coefficient: term.to_owned(),
                    body: Atom::one(),
                });
            }
            AtomView::Mul(product) => product.get_coefficient(),
            _ => None,
        };
        let Some(coefficient) = coefficient else {
            return Some(RationalTerm {
                coefficient: Atom::one(),
                body: term.to_owned(),
            });
        };
        Self::is_exact_rational(coefficient).then(|| RationalTerm {
            coefficient: coefficient.to_owned(),
            body: term.to_owned() / coefficient.to_owned(),
        })
    }

    fn is_exact_rational(number: AtomView<'_>) -> bool {
        let AtomView::Num(number) = number else {
            return false;
        };
        matches!(
            number.get_coeff_view(),
            CoefficientView::Natural(..) | CoefficientView::Large(..)
        )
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

    /// Whether [`Self::run`] rewrites an invariant of `expression`.
    pub(crate) fn rewrites_any(&self, expression: AtomView<'_>) -> bool {
        let mut found = false;
        expression.visitor(&mut |node| {
            found |= self.rewrite_node(node).is_some();
            !found
        });
        found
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

        None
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

        f.iter().next().map(|dimension| dimension.to_owned())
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
    use crate::test_support;
    use spenso::structure::representation::RepName;
    use symbolica::{function, symbol};

    #[test]
    fn adjoint_quartic_gram_uses_explicit_su_n_conventions() {
        test_support::test_initialize();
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
        test_support::test_initialize();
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
        test_support::test_initialize();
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
    fn casimir_substitution_recognizes_multiples_of_native_composite_adjoint_dimensions() {
        test_support::test_initialize();
        let nc = Atom::var(CS.nc);
        let dimension = nc.clone().pow(2) - Atom::one();
        let fundamental = ColorFundamental {}.to_symbolic([nc.clone()]);
        let adjoint = ColorAdjoint {}.to_symbolic([dimension.clone()]);
        let settings = ColorCasimirSettings::default().without_fundamental_dimension_rewrite();
        let rewrite = |value: &Atom| {
            value.to_color_casimir_with(fundamental.as_view(), adjoint.as_view(), settings)
        };
        let casimirs = rewrite(&dimension);
        assert!(casimirs.contains_symbol(CS.cas));
        // A rational coefficient absorbed into the composite sum still reads as d_A.
        let quarter = (Atom::num(1) / Atom::num(4) * &dimension).expand();
        assert!(matches!(quarter.as_view(), AtomView::Add(_)));
        let tf = Atom::var(symbol!("casimir_native_tf"));
        for (value, expected) in [
            (&tf * &quarter / &nc, &tf * &casimirs / Atom::num(4) / &nc),
            (
                quarter.pow(Atom::num(2)),
                (&casimirs / Atom::num(4)).pow(Atom::num(2)),
            ),
        ] {
            let result = rewrite(&value);
            assert!((&result - &expected).expand().is_zero(), "{result}");
            assert_eq!(rewrite(&result), result);
        }
        // Other sums are not adjoint dimensions.
        let other = nc.clone().pow(2) + Atom::one();
        assert_eq!(rewrite(&other), other);
        // Exact rational multiples, including the imaginary ones Dirac traces
        // produce, are dimensions; inexact float multiples keep their terms.
        let imaginary = (-Atom::i() / Atom::num(4) * &dimension).expand();
        assert!(matches!(imaginary.as_view(), AtomView::Add(_)));
        assert_eq!(rewrite(&imaginary), -Atom::i() / Atom::num(4) * &casimirs);
        let float = (Atom::num(0.25) * &dimension).expand();
        assert!(matches!(float.as_view(), AtomView::Add(_)));
        assert_eq!(rewrite(&float), float);
    }

    #[test]
    fn casimir_substitution_recognizes_factored_multiples_without_expanding_terms() {
        test_support::test_initialize();
        let n = Atom::var(symbol!("casimir_factored_multiple_n"));
        let df = &n + Atom::one();
        let fundamental = ColorFundamental {}.to_symbolic([df.clone()]);
        let settings = ColorCasimirSettings::default().without_fundamental_dimension_rewrite();
        for exponent in [2, 40] {
            // `(n + 1)^k - 1` stays factored: its terms are a power and a number.
            let dimension = df.clone().pow(Atom::num(exponent)) - Atom::one();
            let adjoint = ColorAdjoint {}.to_symbolic([dimension.clone()]);
            let rewrite = |value: &Atom| {
                value.to_color_casimir_with(fundamental.as_view(), adjoint.as_view(), settings)
            };
            let casimirs = rewrite(&dimension);
            assert!(casimirs.contains_symbol(CS.cas));
            let quarter =
                df.clone().pow(Atom::num(exponent)) / Atom::num(4) - Atom::num(1) / Atom::num(4);
            assert!(matches!(quarter.as_view(), AtomView::Add(_)));
            let result = rewrite(&quarter);
            assert_eq!(result, &casimirs / Atom::num(4), "{result}");
            assert_eq!(rewrite(&result), result);
            // The same term bodies with different ratios are not a multiple.
            let skewed = df.clone().pow(Atom::num(exponent)) / Atom::num(4) - Atom::num(1);
            assert_eq!(rewrite(&skewed), skewed);
        }
    }

    #[test]
    fn casimir_substitution_recognizes_dimensions_declared_with_an_overall_coefficient() {
        test_support::test_initialize();
        let n = Atom::var(symbol!("casimir_scaled_declared_n"));
        let nc = Atom::var(CS.nc);
        for (df, declared, multiple, factor) in [
            (
                n.clone(),
                (n.pow(2) - Atom::num(4)) / Atom::num(4),
                n.pow(2) - Atom::num(4),
                Atom::num(4),
            ),
            (
                nc.clone(),
                -(Atom::one() - nc.pow(2)),
                nc.pow(2) - Atom::one(),
                Atom::one(),
            ),
        ] {
            // The declared dimension is a coefficient times one sum.
            assert!(matches!(declared.as_view(), AtomView::Mul(_)), "{declared}");
            assert!(matches!(multiple.as_view(), AtomView::Add(_)), "{multiple}");
            let fundamental = ColorFundamental {}.to_symbolic([df]);
            let adjoint = ColorAdjoint {}.to_symbolic([declared.clone()]);
            for settings in [
                ColorCasimirSettings::default(),
                ColorCasimirSettings::default().without_fundamental_dimension_rewrite(),
            ] {
                let rewrite = |value: &Atom| {
                    value.to_color_casimir_with(fundamental.as_view(), adjoint.as_view(), settings)
                };
                let casimirs = rewrite(&declared);
                assert!(casimirs.contains_symbol(CS.cas));
                let result = rewrite(&multiple);
                assert!(
                    (&result - &factor * &casimirs).expand().is_zero(),
                    "{result}"
                );
                assert_eq!(rewrite(&result), result);
            }
        }
    }

    #[test]
    fn casimir_substitution_is_idempotent_for_proportional_dimensions() {
        test_support::test_initialize();
        let n = Atom::var(symbol!("casimir_proportional_n"));
        let x = Atom::var(symbol!("casimir_proportional_x"));
        let composite = n.pow(2) - Atom::one();
        let settings = ColorCasimirSettings::default().without_fundamental_dimension_rewrite();
        for (df, da) in [
            (n.clone(), Atom::num(2) * &n),
            (composite.clone(), Atom::num(2) * &composite),
        ] {
            let fundamental = ColorFundamental {}.to_symbolic([df.clone()]);
            let adjoint = ColorAdjoint {}.to_symbolic([da.clone()]);
            let rewrite = |value: &Atom| {
                value.to_color_casimir_with(fundamental.as_view(), adjoint.as_view(), settings)
            };
            // A kept fundamental dimension, or its power, is not an adjoint multiple.
            for kept in [df.clone(), df.pow(2), &x * &df] {
                assert_eq!(rewrite(&kept), kept);
            }
            assert!(rewrite(&da).contains_symbol(CS.cas));
            for value in [da.clone(), da.pow(2), &x * &da + &df] {
                let once = rewrite(&value);
                let mut repeated = once.clone();
                for _ in 0..3 {
                    repeated = rewrite(&repeated);
                }
                assert_eq!(repeated, once);
            }
        }
    }

    #[test]
    fn casimir_substitution_is_idempotent_for_scaled_proportional_dimensions() {
        test_support::test_initialize();
        let n = Atom::var(symbol!("casimir_scaled_proportional_n"));
        let x = Atom::var(symbol!("casimir_scaled_proportional_x"));
        let sum = n.pow(2) - Atom::one();
        let df = Atom::num(2) * &sum;
        let da = Atom::num(3) * &sum;
        let fundamental = ColorFundamental {}.to_symbolic([df.clone()]);
        let adjoint = ColorAdjoint {}.to_symbolic([da.clone()]);
        let settings = ColorCasimirSettings::default().without_fundamental_dimension_rewrite();
        let rewrite = |value: &Atom| {
            value.to_color_casimir_with(fundamental.as_view(), adjoint.as_view(), settings)
        };
        // Neither the kept fundamental dimension nor the sum it shares with
        // the adjoint dimension is read as an adjoint multiple.
        for kept in [df.clone(), sum.clone(), df.pow(2)] {
            assert_eq!(rewrite(&kept), kept);
        }
        assert!(rewrite(&da).contains_symbol(CS.cas));
        for value in [da.clone(), da.pow(2), &x * &da + &df] {
            let once = rewrite(&value);
            let mut repeated = once.clone();
            for _ in 0..3 {
                repeated = rewrite(&repeated);
            }
            assert_eq!(repeated, once, "{value}");
        }
    }

    #[test]
    fn casimir_substitution_is_idempotent_for_adjoint_multiples_nested_in_kept_dimension() {
        test_support::test_initialize();
        let n = Atom::var(symbol!("casimir_nested_multiple_n"));
        let x = Atom::var(symbol!("casimir_nested_multiple_x"));
        let sum = n.pow(2) - Atom::one();
        let da = Atom::num(3) * &sum;
        let settings = ColorCasimirSettings::default().without_fundamental_dimension_rewrite();
        // `x*S` is no rational multiple of `3*S`, but a later pass visits `S`
        // inside the `x*S*CF/TF` that replaces `dA`; the same holds for `S^2`.
        for df in [&x * &sum, sum.pow(2)] {
            let fundamental = ColorFundamental {}.to_symbolic([df.clone()]);
            let adjoint = ColorAdjoint {}.to_symbolic([da.clone()]);
            let rewrite = |value: &Atom| {
                value.to_color_casimir_with(fundamental.as_view(), adjoint.as_view(), settings)
            };
            for kept in [df.clone(), sum.clone(), df.pow(2)] {
                assert_eq!(rewrite(&kept), kept, "{df}");
            }
            assert!(rewrite(&da).contains_symbol(CS.cas));
            for value in [da.clone(), da.pow(2), &x * &da + &df] {
                let once = rewrite(&value);
                let mut repeated = once.clone();
                for _ in 0..3 {
                    repeated = rewrite(&repeated);
                }
                assert_eq!(repeated, once, "{df}: {value}");
            }
        }
    }

    #[test]
    fn casimir_substitution_prefers_exact_fundamental_dimension_over_adjoint_multiple() {
        test_support::test_initialize();
        let n = Atom::var(symbol!("casimir_exact_fundamental_n"));
        let sum = n.pow(2) - Atom::one();
        let da = Atom::num(3) * &sum;
        // `(2*S)^2` is canonically `4*S^2`, without a `dF` base, so the power
        // of an exact fundamental dimension is checked for `dF = S`.
        for (df, powers) in [(Atom::num(2) * &sum, vec![]), (sum.clone(), vec![2, 3])] {
            let fundamental = ColorFundamental {}.to_symbolic([df.clone()]);
            let adjoint = ColorAdjoint {}.to_symbolic([da.clone()]);
            let rewrite =
                |value: &Atom| value.to_color_casimir(fundamental.as_view(), adjoint.as_view());
            let ca = CS.cas(Atom::num(2), adjoint.clone());
            let cf = CS.cas(Atom::num(2), fundamental.clone());
            let tf = CS.idx(Atom::num(2), fundamental.clone());
            let da_in_casimirs = &ca * &cf / &tf;
            let mut cases = vec![
                (df.clone(), ca.clone()),
                (da.clone(), da_in_casimirs.clone()),
                (Atom::num(6) * &sum, Atom::num(2) * &da_in_casimirs),
            ];
            for power in powers {
                let value = df.pow(power);
                assert!(matches!(value.as_view(), AtomView::Pow(_)), "{value}");
                cases.push((value, ca.pow(power)));
            }
            for (value, expected) in cases {
                let result = rewrite(&value);
                assert_eq!(result, expected, "{df}: {value}");
                assert_eq!(rewrite(&result), result);
            }
        }
    }

    #[test]
    fn casimir_substitution_preserves_factored_tensor_spectators() {
        test_support::test_initialize();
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
