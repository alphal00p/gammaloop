use spenso::{
    network::{
        library::symbolic::ETS,
        parsing::{AtomStructureExt, StrictTensorFilter},
    },
    structure::{
        abstract_index::AbstractIndex,
        dimension::Dimension,
        representation::{LibraryRep, RepName, Representation},
        slot::{Slot, SlotMatch, SlotMatcher},
    },
    tensor_symbol,
};
use symbolica::{
    atom::{Atom, AtomCore, AtomOrView, AtomView, FunctionBuilder, Symbol},
    coefficient::CoefficientView,
    domains::integer::Integer,
};

#[cfg(test)]
use crate::shorthands::schoonschip::{SchoonschipSettings, SchoonschipWithSettings};

spenso::symbolica_init_lazy_static! {
    /// Symbolica-level Levi-Civita symbol. The `Antisymmetric` attribute lets
    /// Symbolica canonicalize argument order and annihilate repeated arguments.
    ///
    /// In four Minkowski dimensions its normalization is fixed by the identities
    /// that produce it: the axial trace `Tr[γ5 γ^μ γ^ν γ^ρ γ^σ] = 4 ε^{μνρσ}`,
    /// the three-gamma expansion with `-ε^{μνρσ} γ_σ γ5`, and the pair rule
    /// `ε(a…) ε(b…) = det g(a_i, b_j)`. With the metric `(+,−,−,−)` and
    /// `γ5 = i γ^0 γ^1 γ^2 γ^3` (`γ5² = 1`, `diag(−1,−1,1,1)` in the Weyl basis),
    /// they require `ε^{0123} = −i`: the tensor is `−i` times the real
    /// Levi-Civita symbol with `ε^{0123} = +1`. [`contract_epsilon4`] evaluates
    /// it on explicit components.
    pub static EPSILON_SYMBOL, EPSILON_SYMBOL_INNER: Symbol =
        || tensor_symbol!("spenso::epsilon"; Antisymmetric);
}

/// Builds an antisymmetric epsilon tensor with arbitrary rank.
pub fn epsilon<'a, F>(factors: impl IntoIterator<Item = F>) -> Atom
where
    F: Into<AtomOrView<'a>>,
{
    factors
        .into_iter()
        .fold(FunctionBuilder::new(*EPSILON_SYMBOL), |builder, factor| {
            builder.add_arg(factor)
        })
        .finish()
}

/// Builds an antisymmetric epsilon tensor with arbitrary rank.
///
/// Arguments are converted through `spenso::shadowing::IntoAtom`, so tests
/// and rewrite code can pass slots, atoms, atom views, symbols, and integers
/// without spelling out the conversion.
#[macro_export]
macro_rules! epsilon {
    (; $factors:expr $(,)?) => {
        $crate::epsilon::epsilon(($factors).into_iter())
    };
    ($($arg:expr),* $(,)?) => {{
        let builder = symbolica::atom::FunctionBuilder::new(*$crate::epsilon::EPSILON_SYMBOL);
        $(
            let builder = builder.add_arg(spenso::shadowing::IntoAtom::into_atom($arg));
        )*
        builder.finish()
    }};
}

/// Builds a four-dimensional Levi-Civita tensor.
pub fn epsilon4<'a, 'b, 'c, 'd>(
    mu: impl Into<AtomOrView<'a>>,
    nu: impl Into<AtomOrView<'b>>,
    rho: impl Into<AtomOrView<'c>>,
    sigma: impl Into<AtomOrView<'d>>,
) -> Atom {
    FunctionBuilder::new(*EPSILON_SYMBOL)
        .add_arg(mu)
        .add_arg(nu)
        .add_arg(rho)
        .add_arg(sigma)
        .finish()
}

/// Contracts the four-dimensional Minkowski epsilon with four covectors given
/// by components, `ε^{ν1ν2ν3ν4} r1[ν1] r2[ν2] r3[ν3] r4[ν4] = ε^{0123} det(r)`
/// with `ε^{0123} = −i` (see [`EPSILON_SYMBOL`]).
///
/// A row holds the covariant components `a_ν = g_νμ a^μ` of a contracted
/// vector, or a unit row `δ_ν^μ` that keeps the contravariant index `μ`. For
/// four vectors with contravariant components, `ε(a,b,c,d) = i det[a;b;c;d]`.
pub fn contract_epsilon4(rows: &[[Atom; 4]; 4]) -> Atom {
    -Atom::i() * EpsilonSimplifierPass::determinant(4, |i, j| rows[i][j].clone())
}

/// Simplifies epsilon-metric contractions and epsilon-pair contractions.
#[cfg(test)]
pub(crate) trait EpsilonSimplifier {
    fn simplify_epsilon(&self) -> Atom;
}

#[cfg(test)]
impl EpsilonSimplifier for Atom {
    fn simplify_epsilon(&self) -> Atom {
        self.as_view().simplify_epsilon()
    }
}

#[cfg(test)]
impl EpsilonSimplifier for AtomView<'_> {
    fn simplify_epsilon(&self) -> Atom {
        EpsilonSimplifierPass::run(*self)
    }
}

pub(crate) struct EpsilonSimplifierPass;

impl EpsilonSimplifierPass {
    /// Apply epsilon identities once. The shared tensor scheduler contracts
    /// emitted metrics at the replacement boundary.
    pub(crate) fn step(expr: AtomView<'_>) -> Atom {
        #[cfg(feature = "reference-cases")]
        let _phase = crate::reference_cases::timing::scope(
            crate::reference_cases::timing::Phase::EpsilonKernel,
        );
        let _ = *EPSILON_SYMBOL;
        expr.replace_map(|term, _context, out| {
            let rewritten = match term {
                AtomView::Pow(_) => Self::simplify_power(term),
                AtomView::Mul(_) => Self::simplify_pair_product(term),
                _ => None,
            };
            if let Some(rewritten) = rewritten {
                **out = rewritten;
            }
        })
    }

    /// Runs the epsilon identities to a fixed point, then lets metric
    /// simplification consume any determinants that collapsed to traces.
    #[cfg(test)]
    fn run(expr: AtomView<'_>) -> Atom {
        // Force Symbolica to register epsilon as antisymmetric before any
        // builders below create new epsilon nodes.
        let _ = *EPSILON_SYMBOL;
        if !Self::contains_epsilon(expr) {
            return expr.to_owned();
        }

        let settings = SchoonschipSettings::default();
        let reducer = SchoonschipWithSettings {
            settings: &settings,
        };
        let mut current = reducer.run(expr);

        loop {
            let next = Self::step(current.as_view());
            if next == current {
                return next;
            }

            // Epsilon identities introduce determinants whose metrics may now
            // contract. Unchanged visits need no further tensor normalization.
            let next = reducer.run(next.as_view());
            if next == current {
                return next;
            }

            current = next;
        }
    }

    #[cfg(test)]
    fn contains_epsilon(expr: AtomView<'_>) -> bool {
        match expr {
            AtomView::Fun(f) => {
                f.get_symbol() == *EPSILON_SYMBOL || f.iter().any(Self::contains_epsilon)
            }
            AtomView::Add(add) => add.iter().any(Self::contains_epsilon),
            AtomView::Mul(mul) => mul.iter().any(Self::contains_epsilon),
            AtomView::Pow(pow) => pow.iter().any(Self::contains_epsilon),
            AtomView::Num(_) | AtomView::Var(_) => false,
        }
    }

    /// Applies the repeated-epsilon identity to powers:
    /// `epsilon(a_1,...,a_n)^k -> det(g(a_i,a_j)) epsilon(a_1,...,a_n)^(k-2)`.
    ///
    /// This handles the common canonical form where Symbolica has already
    /// merged an epsilon product into a positive integer power.
    fn simplify_power(expr: AtomView<'_>) -> Option<Atom> {
        let AtomView::Pow(pow) = expr else {
            return None;
        };
        let (base, exponent) = pow.get_base_exp();
        let exponent = Self::positive_integer(exponent)?;
        if exponent < 2 {
            return None;
        }
        let (epsilon_args, representation) = Self::epsilon_args(base)?;
        if !representation.rep.is_self_dual() {
            return None;
        }

        // For exponent 2 both copies are consumed and their common slots are
        // dummies of the pair. For higher exponents the remaining copies still carry
        // the same slots, so they are not free to be summed here.
        let determinant = if exponent == 2 {
            Self::reduced_pair(&epsilon_args, &epsilon_args, &representation, &[])
        } else {
            None
        }
        .unwrap_or_else(|| Self::metric_determinant(&epsilon_args, &epsilon_args));
        Some(determinant * Self::power(base, exponent - 2))
    }

    /// Applies the epsilon-pair contraction:
    /// `epsilon(a_1,...,a_n) epsilon(b_1,...,b_n) -> det(g(a_i,b_j))`.
    ///
    /// Extra multiplicative factors are preserved around the determinant.
    fn simplify_pair_product(expr: AtomView<'_>) -> Option<Atom> {
        let AtomView::Mul(product) = expr else {
            return None;
        };
        let mut epsilons = product
            .iter()
            .enumerate()
            .filter(|(_, factor)| {
                matches!(factor, AtomView::Fun(fun) if fun.get_symbol() == *EPSILON_SYMBOL)
            })
            .peekable();

        while let Some((left_index, left)) = epsilons.next() {
            // A lone epsilon needs no representation parsing or owned arguments.
            epsilons.peek()?;
            let Some((left_args, left_rep)) = Self::epsilon_args(left) else {
                continue;
            };

            for (right_index, right) in epsilons.clone() {
                let Some((right_args, right_rep)) = Self::epsilon_args(right) else {
                    continue;
                };
                // A determinant pairs a representation with its dual. In
                // particular, two SU(3) triplet epsilons cannot contract.
                if left_args.len() != right_args.len() || left_rep.dual() != right_rep {
                    continue;
                }

                let others: Vec<AtomView<'_>> = product
                    .iter()
                    .enumerate()
                    .filter_map(|(index, factor)| {
                        (index != left_index && index != right_index).then_some(factor)
                    })
                    .collect();
                let determinant = Self::reduced_pair(&left_args, &right_args, &left_rep, &others)
                    .unwrap_or_else(|| Self::metric_determinant(&left_args, &right_args));
                let spectators = Atom::mul_many(others);
                return Some(spectators * determinant);
            }
        }

        None
    }

    fn positive_integer(expr: AtomView<'_>) -> Option<i64> {
        let AtomView::Num(number) = expr else {
            return None;
        };
        let CoefficientView::Natural(value, 1, 0, 1) = number.get_coeff_view() else {
            return None;
        };

        (value > 0).then_some(value)
    }

    fn power(base: AtomView<'_>, exponent: i64) -> Atom {
        match exponent {
            0 => Atom::num(1),
            1 => base.to_owned(),
            _ => base.to_owned().pow(Atom::num(exponent)),
        }
    }

    /// Emits the determinant `det(g(left_i,right_j))`.
    fn metric_determinant(left: &[Atom], right: &[Atom]) -> Atom {
        Self::determinant(right.len(), |i, j| ETS.metric_literal(&left[i], &right[j]))
    }

    /// Contracts the slots shared by two epsilons in closed form instead of
    /// expanding the full `n x n` metric determinant.
    ///
    /// For a self-dual representation of concrete dimension `n` (the number of
    /// epsilon arguments), let `k` explicit abstract slots appear exactly once
    /// in `left`, exactly once in `right` and nowhere in `others`. Moving these
    /// slots to the front of both argument lists (in the same order) costs the
    /// permutation signs `σ_L` and `σ_R`, and summing them over the `n` basis
    /// directions gives
    ///
    /// `ε(left) ε(right) = σ_L σ_R k! det_{n-k} g(left', right')`,
    ///
    /// where `left'` and `right'` are the remaining `n - k` arguments in their
    /// original relative order. This is exactly what the full determinant
    /// reduces to after the metric contractions `g(μ,μ) = n` and
    /// `g(μ,ν) g(ν,ρ) = g(μ,ρ)`, but it emits `(n-k)!` terms instead of `n!`
    /// (for `n = 4`: 6, 2, 1 and 1 terms for `k = 1, 2, 3, 4`).
    ///
    /// Returns `None` whenever the shortcut does not apply, in which case the
    /// caller falls back to the full determinant.
    fn reduced_pair(
        left: &[Atom],
        right: &[Atom],
        representation: &Representation<LibraryRep>,
        others: &[AtomView<'_>],
    ) -> Option<Atom> {
        let n = left.len();
        if right.len() != n
            || !representation.rep.is_self_dual()
            || representation.dim != Dimension::Concrete(n)
        {
            return None;
        }
        // Only abstract index labels are summed over the `n` basis directions.
        // Concrete component markers (`cind`/`find`) and compact vectors are
        // fixed arguments and stay in the determinant.
        let mut matcher = SlotMatcher::default();
        let mut is_abstract_slot = |argument: &Atom| {
            matches!(
                matcher.classify(argument.as_view()),
                SlotMatch::Explicit(slot) if !slot.is_concrete_index()
            ) && Slot::<LibraryRep, AbstractIndex>::try_from(argument.as_view()).is_ok()
        };
        let shared: Vec<usize> = (0..n)
            .filter(|&i| right.contains(&left[i]) && is_abstract_slot(&left[i]))
            .collect();
        if shared.is_empty() {
            return None;
        }
        // A shared slot must be a dummy of exactly this pair.
        for &i in &shared {
            let label = left[i].as_view();
            if left.iter().filter(|a| a.as_view() == label).count() != 1
                || right.iter().filter(|a| a.as_view() == label).count() != 1
                || others.iter().any(|other| Self::occurs(*other, label))
            {
                return None;
            }
        }

        let left_rest: Vec<usize> = (0..n).filter(|i| !shared.contains(i)).collect();
        let right_at: Vec<usize> = shared
            .iter()
            .map(|&i| right.iter().position(|a| *a == left[i]))
            .collect::<Option<_>>()?;
        let right_rest: Vec<usize> = (0..n).filter(|j| !right_at.contains(j)).collect();
        let order_left: Vec<usize> = shared.iter().chain(&left_rest).copied().collect();
        let order_right: Vec<usize> = right_at.iter().chain(&right_rest).copied().collect();
        let sign = Self::parity(&order_left) * Self::parity(&order_right);

        // Arbitrary-precision factorial: `k!` overflows `i64` from `k = 21` on.
        let mut factor = Integer::one();
        for k in 2..=(shared.len() as u64) {
            factor *= Integer::from(k);
        }
        if sign < 0 {
            factor = -factor;
        }

        let left_rest: Vec<Atom> = left_rest.iter().map(|&i| left[i].clone()).collect();
        let right_rest: Vec<Atom> = right_rest.iter().map(|&j| right[j].clone()).collect();
        Some(Atom::num(factor) * Self::metric_determinant(&left_rest, &right_rest))
    }

    /// Sign of the permutation `order`, as `(-1)^inversions`.
    fn parity(order: &[usize]) -> i64 {
        let mut inversions = 0usize;
        for i in 0..order.len() {
            for j in i + 1..order.len() {
                if order[i] > order[j] {
                    inversions += 1;
                }
            }
        }
        if inversions % 2 == 0 { 1 } else { -1 }
    }

    fn occurs(view: AtomView<'_>, needle: AtomView<'_>) -> bool {
        let mut found = false;
        view.visitor(&mut |node| {
            found |= node == needle;
            !found
        });
        found
    }

    /// Sums `sign(π) Π_i entry(i, π(i))` over all permutations `π`.
    fn determinant(size: usize, entry: impl Fn(usize, usize) -> Atom) -> Atom {
        let mut permutation = (0..size).collect::<Vec<_>>();
        let mut sum = Atom::Zero;
        Self::determinant_terms(&entry, 0, &mut permutation, 1, &mut sum);
        sum
    }

    fn determinant_terms(
        entry: &impl Fn(usize, usize) -> Atom,
        position: usize,
        permutation: &mut [usize],
        sign: i64,
        sum: &mut Atom,
    ) {
        if position == permutation.len() {
            let term = (0..permutation.len()).fold(Atom::num(sign), |product, i| {
                product * entry(i, permutation[i])
            });
            *sum += term;
            return;
        }

        for i in position..permutation.len() {
            permutation.swap(position, i);
            let next_sign = if i == position { sign } else { -sign };
            Self::determinant_terms(entry, position + 1, permutation, next_sign, sum);
            permutation.swap(position, i);
        }
    }

    fn epsilon_args(epsilon: AtomView<'_>) -> Option<(Vec<Atom>, Representation<LibraryRep>)> {
        let AtomView::Fun(f) = epsilon else {
            return None;
        };
        if f.get_symbol() != *EPSILON_SYMBOL {
            return None;
        }

        let mut representation = None;
        let mut args = Vec::with_capacity(f.get_nargs());
        for arg in f.iter() {
            let rep = Representation::<LibraryRep>::try_from(arg)
                .ok()
                .or_else(|| {
                    // Compact vectors can have ordinary Symbolica heads and
                    // scalar labels, but expose exactly one bare representation.
                    let AtomView::Fun(vector) = arg else {
                        return None;
                    };
                    if vector.get_symbol().is_scalar() {
                        return None;
                    }
                    let mut reps = vector.iter().filter_map(|argument| {
                        Representation::<LibraryRep>::try_from(argument)
                            .ok()
                            .map(|rep| (argument, rep))
                    });
                    let (rep_arg, rep) = reps.next()?;
                    if reps.next().is_some()
                        || Slot::<LibraryRep, AbstractIndex>::try_from(rep_arg).is_ok()
                        || vector.iter().any(|argument| {
                            argument != rep_arg
                                && (argument.is_tensorial(StrictTensorFilter::Tagged)
                                    || argument.is_tensorial(StrictTensorFilter::ContainsReps))
                        })
                    {
                        return None;
                    }
                    Some(rep)
                })?;
            if representation.is_some_and(|previous| previous != rep) {
                return None;
            }
            representation = Some(rep);
            args.push(arg.to_owned());
        }
        let representation = representation?;
        if !representation.rep.is_self_dual()
            && representation.dim != Dimension::Concrete(args.len())
        {
            return None;
        }
        Some((args, representation))
    }
}

#[cfg(test)]
mod test {
    use insta::assert_snapshot;
    use spenso::{
        g, mink,
        network::{library::symbolic::ETS, parsing::AtomStructureExt, tags::SPENSO_TAG},
        p, q,
        structure::partial::PartialStructure,
        trace,
    };
    use symbolica::{
        atom::{Atom, AtomCore, AtomView, FunctionBuilder},
        parse, symbol,
    };
    use symbolica_utils::AtomPrintExt;

    use crate::{
        epsilon as eps, gamma, gamma5,
        tensor::{AlgebraSettings, SymbolicTensor},
        test_support::test_initialize,
    };

    use spenso::structure::representation::{LibraryRep, Minkowski, RepName};

    use super::{
        EPSILON_SYMBOL, EpsilonSimplifier, EpsilonSimplifierPass, contract_epsilon4, epsilon4,
    };

    #[test]
    fn color_epsilon_dual_pair_contracts_to_positive_norm() {
        test_initialize();
        let epsilon = parse!(
            "epsilon(cof(3,i),cof(3,j),cof(3,k))",
            default_namespace = "spenso"
        );
        for (barred, expected) in [
            ("epsilon(dind(cof(3,i)),dind(cof(3,j)),dind(cof(3,k)))", "6"),
            (
                "epsilon(dind(cof(3,i)),dind(cof(3,j)),dind(cof(3,l)))",
                "2*g(cof(3,k),dind(cof(3,l)))",
            ),
            (
                "epsilon(dind(cof(3,i)),dind(cof(3,l)),dind(cof(3,m)))",
                "g(cof(3,j),dind(cof(3,l)))*g(cof(3,k),dind(cof(3,m)))-g(cof(3,j),dind(cof(3,m)))*g(cof(3,k),dind(cof(3,l)))",
            ),
        ] {
            let product = &epsilon * parse!(barred, default_namespace = "spenso");
            assert_eq!(
                product.simplify_epsilon().expand(),
                parse!(expected, default_namespace = "spenso").expand()
            );
        }
    }

    #[test]
    fn epsilon_pairs_require_dual_homogeneous_spaces() {
        test_initialize();
        for source in [
            "epsilon(cof(3,i),cof(3,j),cof(3,k))^2",
            "epsilon(dind(cof(3,i)),dind(cof(3,j)),dind(cof(3,k)))^2",
            "epsilon(cof(3,i),cof(3,j),cof(3,k))*epsilon(cof(3,l),cof(3,m),cof(3,n))",
            "epsilon(cof(3,i),cof(3,j),cof(3,k))*epsilon(mink(3,l),mink(3,m),mink(3,n))",
            "epsilon(mink(3,i),mink(3,j))*epsilon(mink(4,l),mink(4,m))",
            "epsilon(mink(D,i),mink(D,j))*epsilon(mink(E,l),mink(E,m))",
            "epsilon(cof(3,i),cof(3,j),cof(3,k))*epsilon(dind(cof(4,l)),dind(cof(4,m)),dind(cof(4,n)))",
            "epsilon(cof(4,i),cof(4,j),cof(4,k))*epsilon(dind(cof(4,l)),dind(cof(4,m)),dind(cof(4,n)))",
            "epsilon(mink(4,i),cof(3,j))*epsilon(mink(4,l),dind(cof(3,m)))",
            "epsilon(mink(4,i),A(mink(4,j),mink(4,k)))*epsilon(mink(4,l),B(mink(4,m),mink(4,n)))",
            "epsilon(mink(4,i),A(mink(4),mink(4)))*epsilon(mink(4,l),B(mink(4),mink(4)))",
        ] {
            let expression = parse!(source, default_namespace = "spenso");
            assert_eq!(expression.simplify_epsilon(), expression, "{source}");
        }
    }

    #[test]
    fn epsilon_pair_with_contracted_vectors_retains_lorentz_identity() {
        test_initialize();
        let p = p!(mink!(4));
        let q = q!(mink!(4));
        let expression = eps!(mink!(4, i), &p) * eps!(mink!(4, i), &q);
        let expected = 3 * g!(p, q);
        assert_eq!(expression.simplify_epsilon(), expected);
        for (source, expected) in [
            (
                "epsilon(mink(4,i),plain_p(mink(4)))*epsilon(mink(4,i),plain_q(mink(4)))",
                "3*g(plain_p(mink(4)),plain_q(mink(4)))",
            ),
            (
                "epsilon(mink(4,i),P(label,mink(4)))*epsilon(mink(4,i),Q(other_label,mink(4)))",
                "3*g(P(label,mink(4)),Q(other_label,mink(4)))",
            ),
        ] {
            let expression = parse!(source, default_namespace = "spenso");
            assert_eq!(
                expression.simplify_epsilon(),
                parse!(expected, default_namespace = "spenso")
            );
        }
    }

    #[test]
    fn contracted_epsilon4_reproduces_the_axial_trace() {
        // With unit vectors e_μ, e̸_0 = γ^0 and e̸_k = -γ^k, so
        // γ5 = i γ^0 γ^1 γ^2 γ^3 = -i e̸_0 e̸_1 e̸_2 e̸_3. Both traces are
        // simplified by Idenso and evaluated on contravariant components.
        let r = test_initialize();
        let spin = r.bis4.to_symbolic([]);
        let components: [[i64; 4]; 8] = [
            [1, 0, 0, 0],
            [0, 1, 0, 0],
            [0, 0, 1, 0],
            [0, 0, 0, 1],
            [3, 1, -2, 5],
            [2, -1, 4, 1],
            [7, 3, 1, -2],
            [1, 5, -3, 2],
        ];
        let vectors: Vec<_> = (0..components.len())
            .map(|i| {
                let name = format!("idenso::epsilon_components::v{i}");
                FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol(&name))
                    .add_arg(r.mink4.to_symbolic([]))
                    .finish()
            })
            .collect();
        let lowered = |argument: AtomView| -> [Atom; 4] {
            let vector = vectors
                .iter()
                .position(|v| v.as_view() == argument)
                .unwrap();
            std::array::from_fn(|mu| {
                let sign = if mu == 0 { 1 } else { -1 };
                Atom::num(sign * components[vector][mu])
            })
        };
        let evaluate = |factors: Vec<Atom>| {
            SymbolicTensor::<PartialStructure>::infer(trace!(&spin; factors))
                .unwrap()
                .simplify_algebra(&AlgebraSettings::hep())
                .unwrap()
                .into_expression()
                .replace_map(|part, _, out| {
                    let AtomView::Fun(f) = part else {
                        return;
                    };
                    let arguments: Vec<_> = f.iter().collect();
                    if f.get_symbol() == *EPSILON_SYMBOL {
                        **out = contract_epsilon4(&std::array::from_fn(|i| lowered(arguments[i])));
                    } else if f.get_symbol() == ETS.metric {
                        let vector = vectors.iter().position(|v| v.as_view() == arguments[1]);
                        **out = lowered(arguments[0])
                            .into_iter()
                            .zip(components[vector.unwrap()])
                            .fold(Atom::Zero, |sum, (a, b)| sum + a * Atom::num(b));
                    }
                })
                .expand()
        };
        let slashed = |range: std::ops::Range<usize>| range.map(|i| gamma!(&vectors[i]));
        let axial = evaluate(std::iter::once(gamma5!()).chain(slashed(4..8)).collect());
        let explicit = evaluate(slashed(0..8).collect());
        assert!(!axial.is_zero());
        assert_eq!(axial, -Atom::i() * explicit);
        // ε(a,b,c,d) = i det[a;b;c;d] for contravariant components.
        assert_eq!(
            contract_epsilon4(&std::array::from_fn(|i| lowered(vectors[i].as_view()))),
            Atom::i()
        );
    }

    #[test]
    fn epsilon_symbol_is_antisymmetric() {
        let _ = test_initialize();
        let mu = mink!(4, mu);
        let nu = mink!(4, nu);
        let rho = mink!(4, rho);
        let sigma = mink!(4, sigma);

        assert_snapshot!(epsilon4(&nu, &mu, &rho, &sigma).to_bare_ordered_string(), @"-1*epsilon(mink(4,mu),mink(4,nu),mink(4,rho),mink(4,sigma))");
        assert!(epsilon4(&mu, &mu, &rho, &sigma).is_zero());
    }

    #[test]
    fn epsilon_macro_builds_arbitrary_rank() {
        let _ = test_initialize();
        let expr = eps!(mink!(4, a), mink!(4, b), mink!(4, c));

        assert_snapshot!(
            expr.to_bare_ordered_string(),
            @"epsilon(mink(4,a),mink(4,b),mink(4,c))"
        );
    }

    #[test]
    fn epsilon_metric_contraction_replaces_one_slot() {
        let _ = test_initialize();
        let mu = mink!(4, mu);
        let nu = mink!(4, nu);
        let rho = mink!(4, rho);
        let sigma = mink!(4, sigma);
        let p = p!(mink!(4));
        let expr = g!(&mu, &p) * epsilon4(&mu, &nu, &rho, &sigma);

        assert_snapshot!(expr.simplify_epsilon().to_bare_ordered_string(), @"-1*epsilon(mink(4,nu),mink(4,rho),mink(4,sigma),p(mink(4)))");
    }

    #[test]
    fn epsilon_pair_expands_to_metric_determinant() {
        let _ = test_initialize();
        let a = mink!(4, a);
        let b = mink!(4, b);
        let c = mink!(4, c);
        let d = mink!(4, d);
        let expr = epsilon4(&a, &b, &c, &d) * epsilon4(&a, &b, &c, &d);

        assert_snapshot!(&expr.simplify_epsilon().to_bare_ordered_string(), @"24");
    }

    #[test]
    fn epsilon_pair_with_two_indices_is_metric_determinant() {
        let a = mink!(4, a);
        let b = mink!(4, b);
        let c = mink!(4, c);
        let d = mink!(4, d);
        let left = eps!(a, b);
        let right = eps!(c, d);

        assert_snapshot!((left * right).simplify_epsilon().to_bare_ordered_string(), @"-1*g(mink(4,a),mink(4,d))*g(mink(4,b),mink(4,c))+g(mink(4,a),mink(4,c))*g(mink(4,b),mink(4,d))");
    }

    #[test]
    fn epsilon_powers_reach_a_fixed_point() {
        test_initialize();
        let epsilon = eps!(mink!(4, a), mink!(4, b), mink!(4, c), mink!(4, d));
        for exponent in [2, 3, 4, 5] {
            let expression = epsilon.clone().pow(Atom::num(exponent));
            let expected = Atom::num(24_i64.pow((exponent / 2) as u32))
                * epsilon.clone().pow(Atom::num(exponent % 2));
            let result = expression.simplify_epsilon();
            assert_eq!(result, expected);
            assert_eq!(result.simplify_epsilon(), result);
        }
        for exponent in ["-1", "1/2", "n"] {
            let expression = epsilon.clone().pow(parse!(exponent));
            assert_eq!(expression.simplify_epsilon(), expression);
        }
    }

    #[test]
    fn epsilon_cleanup_preserves_lone_epsilon_and_compact_spectator_normalization() {
        test_initialize();
        let tags = &spenso::network::tags::SPENSO_TAG;
        tags.rank_one_tensor_symbol("spenso::epsilon_cleanup_p");
        tags.rank_one_tensor_symbol("spenso::epsilon_cleanup_q");
        for (source, expected) in [
            (
                "g(mink(4,a),mink(4,x))*g(mink(4,x),mink(4,y))*epsilon(mink(4,a),mink(4,b),mink(4,c),mink(4,d))",
                "epsilon(mink(4,y),mink(4,b),mink(4,c),mink(4,d))",
            ),
            (
                "g(mink(4,a),epsilon_cleanup_p(mink(4)))*epsilon(mink(4,b),mink(4,c),mink(4,d),mink(4,e))",
                "epsilon_cleanup_p(mink(4,a))*epsilon(mink(4,b),mink(4,c),mink(4,d),mink(4,e))",
            ),
            (
                "epsilon_cleanup_p(epsilon_cleanup_q(mink(4)))*epsilon(mink(4,b),mink(4,c),mink(4,d),mink(4,e))",
                "g(epsilon_cleanup_p(mink(4)),epsilon_cleanup_q(mink(4)))*epsilon(mink(4,b),mink(4,c),mink(4,d),mink(4,e))",
            ),
            (
                "g(mink(4,a),mink(4,x))*epsilon(mink(4,a),mink(4,b))*epsilon(mink(4,x),mink(4,c))",
                "3*g(mink(4,b),mink(4,c))",
            ),
        ] {
            let input = parse!(source, default_namespace = "spenso");
            let expected = parse!(expected, default_namespace = "spenso");
            let result = input.simplify_epsilon();
            assert_eq!(result, expected, "{source}");
            assert_eq!(result.simplify_epsilon(), result, "{source}");
        }
    }

    #[test]
    fn distinct_epsilon_pairs_simplify_without_expanding_surrounding_factors() {
        test_initialize();
        let pair = parse!(
            "epsilon(mink(4,a),mink(4,b))*epsilon(mink(4,c),mink(4,d))",
            default_namespace = "spenso"
        );
        assert!(!pair.has_repeated_explicit_indices());
        // Preserve the determinant's own extracted antisymmetry sign rather
        // than distributing it through a surrounding factorized expression.
        let determinant = pair.simplify_epsilon();
        assert_ne!(determinant, pair);
        let spectator = parse!(
            "epsilon(cof(3,i),cof(3,j),cof(3,k))*(x+y)^5",
            default_namespace = "spenso"
        );
        let input = &spectator * &pair;
        assert_eq!(input.simplify_epsilon(), &spectator * &determinant);

        let scalar = parse!("z", default_namespace = "spenso");
        let input = (scalar.clone() + pair).pow(Atom::num(2));
        let expected = (scalar + determinant).pow(Atom::num(2));
        assert_eq!(input.simplify_epsilon(), expected);
        assert_eq!(expected.simplify_epsilon(), expected);
    }

    fn parse_slots(slots: &[&str]) -> Vec<Atom> {
        slots
            .iter()
            .map(|slot| parse!(slot, default_namespace = "spenso"))
            .collect()
    }

    fn simplify_metrics(atom: Atom) -> Atom {
        SymbolicTensor::<PartialStructure>::infer(atom)
            .unwrap()
            .simplify_algebra(&AlgebraSettings::hep())
            .unwrap()
            .into_expression()
            .expand()
    }

    #[test]
    fn reduced_pair_matches_full_determinant_for_one_to_four_shared_slots() {
        test_initialize();
        let rep = LibraryRep::from(Minkowski {}).new_rep(4);
        let cases = [
            // One shared slot at different positions (odd relative permutation).
            (
                ["mink(4,x)", "mink(4,a)", "mink(4,b)", "mink(4,c)"],
                ["mink(4,d)", "mink(4,x)", "mink(4,e)", "mink(4,f)"],
                6,
            ),
            // Two shared slots in swapped order.
            (
                ["mink(4,x)", "mink(4,y)", "mink(4,a)", "mink(4,b)"],
                ["mink(4,y)", "mink(4,c)", "mink(4,x)", "mink(4,d)"],
                2,
            ),
            // Three shared slots, cyclically permuted.
            (
                ["mink(4,x)", "mink(4,y)", "mink(4,z)", "mink(4,a)"],
                ["mink(4,z)", "mink(4,x)", "mink(4,b)", "mink(4,y)"],
                1,
            ),
            // Full contraction with an odd permutation: -4! = -24.
            (
                ["mink(4,w)", "mink(4,x)", "mink(4,y)", "mink(4,z)"],
                ["mink(4,x)", "mink(4,w)", "mink(4,z)", "mink(4,y)"],
                1,
            ),
        ];
        for (left, right, terms) in cases {
            let left = parse_slots(&left);
            let right = parse_slots(&right);
            let reduced = EpsilonSimplifierPass::reduced_pair(&left, &right, &rep, &[])
                .expect("shared abstract slots must take the reduced path");
            let reduced_terms = match reduced.expand().as_view() {
                AtomView::Add(sum) => sum.get_nargs(),
                _ => 1,
            };
            assert_eq!(reduced_terms, terms, "{left:?} vs {right:?}");
            let full = EpsilonSimplifierPass::metric_determinant(&left, &right);
            assert_eq!(
                simplify_metrics(reduced),
                simplify_metrics(full),
                "{left:?} vs {right:?}"
            );
        }
    }

    #[test]
    fn reduced_pair_signs_and_factorials_are_exact() {
        test_initialize();
        let rep4 = LibraryRep::from(Minkowski {}).new_rep(4);
        let slots = parse_slots(&["mink(4,w)", "mink(4,x)", "mink(4,y)", "mink(4,z)"]);
        let swapped = parse_slots(&["mink(4,x)", "mink(4,w)", "mink(4,y)", "mink(4,z)"]);
        assert_eq!(
            EpsilonSimplifierPass::reduced_pair(&slots, &slots, &rep4, &[]),
            Some(Atom::num(24))
        );
        assert_eq!(
            EpsilonSimplifierPass::reduced_pair(&slots, &swapped, &rep4, &[]),
            Some(Atom::num(-24))
        );

        // 21! = 51090942171709440000 exceeds i64::MAX and must stay exact.
        let rep21 = LibraryRep::from(Minkowski {}).new_rep(21);
        let slots21: Vec<Atom> = (0..21)
            .map(|i| parse!(&format!("mink(21,idx_{i})"), default_namespace = "spenso"))
            .collect();
        let mut reversed21 = slots21.clone();
        reversed21.reverse();
        assert_eq!(
            EpsilonSimplifierPass::reduced_pair(&slots21, &slots21, &rep21, &[]),
            Some(parse!("51090942171709440000"))
        );
        // Reversing 21 entries is a permutation with 210 inversions (even).
        assert_eq!(
            EpsilonSimplifierPass::reduced_pair(&slots21, &reversed21, &rep21, &[]),
            Some(parse!("51090942171709440000"))
        );
    }

    #[test]
    fn reduced_pair_declines_when_shared_slots_are_not_pair_dummies() {
        test_initialize();
        let rep4 = LibraryRep::from(Minkowski {}).new_rep(4);
        let rest = ["mink(4,a)", "mink(4,b)", "mink(4,c)"];
        let other = ["mink(4,d)", "mink(4,e)", "mink(4,f)"];
        let with = |first: &str, rest: &[&str; 3]| {
            let mut slots = vec![first];
            slots.extend(rest);
            parse_slots(&slots)
        };

        // Concrete component markers are fixed components, not dummies.
        let left = with("mink(4,cind(0))", &rest);
        let right = with("mink(4,cind(0))", &other);
        assert!(EpsilonSimplifierPass::reduced_pair(&left, &right, &rep4, &[]).is_none());

        // Compact vectors shared by both epsilons are not summed.
        let left = with("p(mink(4))", &rest);
        let right = with("p(mink(4))", &other);
        assert!(EpsilonSimplifierPass::reduced_pair(&left, &right, &rep4, &[]).is_none());

        // A shared slot that also occurs in a spectator is not a pair dummy.
        let left = with("mink(4,x)", &rest);
        let right = with("mink(4,x)", &other);
        let spectator = parse!("q(mink(4,x))", default_namespace = "spenso");
        assert!(
            EpsilonSimplifierPass::reduced_pair(&left, &right, &rep4, &[spectator.as_view()])
                .is_none()
        );
        let unrelated = parse!("q(mink(4,a))", default_namespace = "spenso");
        assert!(
            EpsilonSimplifierPass::reduced_pair(&left, &right, &rep4, &[unrelated.as_view()])
                .is_some()
        );

        // The closed form needs the dimension to equal the epsilon rank.
        let rep_d = LibraryRep::from(Minkowski {}).new_rep(symbol!("spenso::D"));
        let left = parse_slots(&["mink(D,x)", "mink(D,a)", "mink(D,b)", "mink(D,c)"]);
        let right = parse_slots(&["mink(D,x)", "mink(D,d)", "mink(D,e)", "mink(D,f)"]);
        assert!(EpsilonSimplifierPass::reduced_pair(&left, &right, &rep_d, &[]).is_none());
        let rep5 = LibraryRep::from(Minkowski {}).new_rep(5);
        let left = parse_slots(&["mink(5,x)", "mink(5,a)", "mink(5,b)", "mink(5,c)"]);
        let right = parse_slots(&["mink(5,x)", "mink(5,d)", "mink(5,e)", "mink(5,f)"]);
        assert!(EpsilonSimplifierPass::reduced_pair(&left, &right, &rep5, &[]).is_none());
    }

    #[test]
    fn contracted_epsilon_pairs_match_the_full_determinant_end_to_end() {
        test_initialize();
        let scalar =
            |name: &str| Atom::var(symbol!(&format!("idenso::epsilon_reduced_{name}"); Scalar));
        let (u, v, w) = (scalar("u"), scalar("v"), scalar("w"));
        for (left, right, spectator) in [
            (
                ["mink(4,x)", "mink(4,a)", "mink(4,b)", "mink(4,c)"],
                ["mink(4,d)", "mink(4,x)", "mink(4,e)", "mink(4,f)"],
                Atom::num(1),
            ),
            (
                ["mink(4,x)", "mink(4,y)", "mink(4,a)", "mink(4,b)"],
                ["mink(4,y)", "mink(4,c)", "mink(4,x)", "mink(4,d)"],
                parse!("g(mink(4,a),mink(4,c))", default_namespace = "spenso"),
            ),
            // Identical epsilons merge into a square and take the power path.
            (
                ["mink(4,x)", "mink(4,a)", "mink(4,b)", "mink(4,c)"],
                ["mink(4,x)", "mink(4,a)", "mink(4,b)", "mink(4,c)"],
                w.clone(),
            ),
        ] {
            let left = parse_slots(&left);
            let right = parse_slots(&right);
            let epsilon = |slots: &[Atom]| {
                FunctionBuilder::new(*EPSILON_SYMBOL)
                    .add_args(slots)
                    .finish()
            };
            let input = &spectator * epsilon(&left) * epsilon(&right);
            let full = &spectator * EpsilonSimplifierPass::metric_determinant(&left, &right);
            assert_eq!(
                simplify_metrics(input.simplify_epsilon()),
                simplify_metrics(full),
                "{input}"
            );
        }

        // Three shared slots around compact vectors: reordering the right
        // epsilon to `(x, y, z, q)` is an odd permutation, so the pair is
        // `-3! g(p, q)`, with the scalar spectator kept as a factor.
        let p = p!(mink!(4));
        let q = q!(mink!(4));
        let spectator = (&u + &v).pow(Atom::num(3));
        let input = &spectator
            * eps!(mink!(4, x), mink!(4, y), mink!(4, z), &p)
            * eps!(mink!(4, z), mink!(4, x), &q, mink!(4, y));
        assert_eq!(
            input.simplify_epsilon().expand(),
            (Atom::num(-6) * &spectator * g!(p, q)).expand()
        );
    }
}
