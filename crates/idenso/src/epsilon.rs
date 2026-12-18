use std::collections::HashSet;

use spenso::network::tags::SPENSO_TAG;
use spenso::{
    network::{
        library::symbolic::ETS,
        parsing::{AtomStructureExt, StrictTensorFilter},
    },
    structure::{
        abstract_index::AbstractIndex,
        dimension::Dimension,
        representation::{LibraryRep, Minkowski, RepName, Representation},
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

/// Normalization convention for the four-dimensional Minkowski Levi-Civita
/// tensor `spenso::epsilon`.
///
/// In metric signature `(+,−,−,−)` with `γ5 = i γ^0 γ^1 γ^2 γ^3` (`γ5² = 1`),
/// the four standard conventions are fixed by the contravariant component
/// `ε^{0123}`:
///
/// - [`ImaginaryMinus`](Self::ImaginaryMinus) (default, FORM): `ε^{0123} = −i`,
///   `Tr[γ5 γ^μ γ^ν γ^ρ γ^σ] = +4 ε^{μνρσ}`, Minkowski `ε ε = +det g`.
/// - [`ImaginaryPlus`](Self::ImaginaryPlus): `ε^{0123} = +i`,
///   `Tr[γ5 γ^μ γ^ν γ^ρ γ^σ] = −4 ε^{μνρσ}`, Minkowski `ε ε = +det g`.
/// - [`RealPlus`](Self::RealPlus) (Peskin–Schroeder / FeynCalc):
///   `ε^{0123} = +1`, `Tr[γ5 γ^μ γ^ν γ^ρ γ^σ] = −4i ε^{μνρσ}`,
///   Minkowski `ε ε = −det g`.
/// - [`RealMinus`](Self::RealMinus) (Bjorken–Drell / Itzykson–Zuber / UFO):
///   `ε^{0123} = −1` (`ε_{0123} = +1`),
///   `Tr[γ5 γ^μ γ^ν γ^ρ γ^σ] = +4i ε^{μνρσ}`, Minkowski `ε ε = −det g`.
///
/// Euclidean and color Levi-Civita tensors always contract with `+det g`.
///
/// The convention fixes a component along the time axis. A Minkowski slice
/// that contains this axis follows it, so `mink(slice(d,0,4))` behaves as
/// `mink(4)`. On a purely spacelike slice the tensor is real, and contracts
/// with the sign of the determinant of that slice's metric: `+det g` in four
/// dimensions and `−det g` in three.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum EpsilonConvention {
    /// FORM convention: `ε^{0123} = −i`, `Tr[γ5 γ^μ γ^ν γ^ρ γ^σ] = +4 ε^{μνρσ}`,
    /// Minkowski `ε ε = +det g`.
    #[default]
    ImaginaryMinus,
    /// Sign-flipped FORM convention: `ε^{0123} = +i`,
    /// `Tr[γ5 γ^μ γ^ν γ^ρ γ^σ] = −4 ε^{μνρσ}`, Minkowski `ε ε = +det g`.
    ImaginaryPlus,
    /// Real Peskin–Schroeder / FeynCalc convention: `ε^{0123} = +1`,
    /// `Tr[γ5 γ^μ γ^ν γ^ρ γ^σ] = −4i ε^{μνρσ}`, Minkowski `ε ε = −det g`.
    RealPlus,
    /// Real Bjorken–Drell / Itzykson–Zuber / UFO convention: `ε^{0123} = −1`,
    /// `Tr[γ5 γ^μ γ^ν γ^ρ γ^σ] = +4i ε^{μνρσ}`, Minkowski `ε ε = −det g`.
    RealMinus,
}

impl EpsilonConvention {
    /// The contravariant component `ε^{0123}` in this convention.
    pub fn component_0123(self) -> Atom {
        match self {
            Self::ImaginaryMinus => -Atom::i(),
            Self::ImaginaryPlus => Atom::i(),
            Self::RealPlus => Atom::one(),
            Self::RealMinus => Atom::num(-1),
        }
    }

    /// Factor `−i / ε^{0123}` relating Idenso's default FORM epsilon to this
    /// convention (`ε_default = factor * ε_convention`) in identities linear
    /// in `ε` (axial traces, three-gamma expansion, Larin insertions).
    pub fn minkowski_linear_factor(self) -> Atom {
        match self {
            Self::ImaginaryMinus => Atom::one(),
            Self::ImaginaryPlus => Atom::num(-1),
            Self::RealPlus => -Atom::i(),
            Self::RealMinus => Atom::i(),
        }
    }

    /// Sign multiplying `det g(a_i, b_j)` for a Minkowski epsilon pair:
    /// `+1` for imaginary conventions (`ε^{0123} = ±i`) and `−1` for real
    /// conventions (`ε^{0123} = ±1`).
    pub fn minkowski_pair_sign(self) -> i64 {
        match self {
            Self::ImaginaryMinus | Self::ImaginaryPlus => 1,
            Self::RealPlus | Self::RealMinus => -1,
        }
    }

    /// Pair-contraction sign for `representation`: Minkowski spaces with a time
    /// axis use [`Self::minkowski_pair_sign`], and their purely spacelike slices
    /// the sign of their metric determinant. Euclidean and color representations
    /// always use `+1`. `None` if the metric signs of a slice are not known.
    pub(crate) fn pair_sign_for(self, representation: Representation<LibraryRep>) -> Option<i64> {
        if representation.rep != LibraryRep::from(Minkowski {}) {
            return Some(1);
        }
        if representation.dim.offset() == Dimension::Concrete(0) {
            return Some(self.minkowski_pair_sign());
        }
        let signs = representation.negative().ok()?;
        Some(if signs.contains(&false) {
            self.minkowski_pair_sign()
        } else if signs.len().is_multiple_of(2) {
            1
        } else {
            -1
        })
    }
}

/// Contracts the four-dimensional Minkowski epsilon with four covectors given
/// by components, `ε^{ν1ν2ν3ν4} r1[ν1] r2[ν2] r3[ν3] r4[ν4] = ε^{0123} det(r)`
/// using the supplied [`EpsilonConvention`].
///
/// A row holds the covariant components `a_ν = g_νμ a^μ` of a contracted
/// vector, or a unit row `δ_ν^μ` that keeps the contravariant index `μ`.
pub fn contract_epsilon4_with_convention(
    rows: &[[Atom; 4]; 4],
    convention: EpsilonConvention,
) -> Atom {
    convention.component_0123() * EpsilonSimplifierPass::determinant(4, |i, j| rows[i][j].clone())
}

/// Contracts the four-dimensional Minkowski epsilon with four covectors given
/// by components, `ε^{ν1ν2ν3ν4} r1[ν1] r2[ν2] r3[ν3] r4[ν4] = ε^{0123} det(r)`
/// with Idenso's default `ε^{0123} = −i` (see [`EPSILON_SYMBOL`] and
/// [`contract_epsilon4_with_convention`]).
///
/// A row holds the covariant components `a_ν = g_νμ a^μ` of a contracted
/// vector, or a unit row `δ_ν^μ` that keeps the contravariant index `μ`. For
/// four vectors with contravariant components, `ε(a,b,c,d) = i det[a;b;c;d]`.
pub fn contract_epsilon4(rows: &[[Atom; 4]; 4]) -> Atom {
    contract_epsilon4_with_convention(rows, EpsilonConvention::default())
}

/// Simplifies epsilon-metric contractions and epsilon-pair contractions.
#[cfg(test)]
pub(crate) trait EpsilonSimplifier {
    fn simplify_epsilon(&self) -> Atom;
    fn simplify_epsilon_with_convention(&self, convention: EpsilonConvention) -> Atom;
}

#[cfg(test)]
impl EpsilonSimplifier for Atom {
    fn simplify_epsilon(&self) -> Atom {
        self.as_view().simplify_epsilon()
    }

    fn simplify_epsilon_with_convention(&self, convention: EpsilonConvention) -> Atom {
        self.as_view().simplify_epsilon_with_convention(convention)
    }
}

#[cfg(test)]
impl EpsilonSimplifier for AtomView<'_> {
    fn simplify_epsilon(&self) -> Atom {
        self.simplify_epsilon_with_convention(EpsilonConvention::default())
    }

    fn simplify_epsilon_with_convention(&self, convention: EpsilonConvention) -> Atom {
        EpsilonSimplifierPass::run(*self, convention)
    }
}

pub(crate) struct EpsilonSimplifierPass;

impl EpsilonSimplifierPass {
    /// An inverse square has a defined value when its norm is known to be
    /// nonzero. For an antisymmetric rank-r symbol with r distinct summed
    /// labels in a self-dual space of dimension D ≥ r, the norm is
    /// `sign * D(D−1)⋯(D−r+1)`, where `sign` is [`EpsilonConvention::pair_sign_for`].
    pub(crate) fn inverse_squared_norm(
        base: AtomView<'_>,
        exponent: AtomView<'_>,
        convention: EpsilonConvention,
    ) -> Option<Atom> {
        let epsilon = match i64::try_from(exponent).ok()? {
            -2 => base,
            // Typed inversion represents the scalar denominator as bracket(ε²).
            -1 => {
                let AtomView::Fun(bracket) = base else {
                    return None;
                };
                if bracket.get_symbol() != SPENSO_TAG.bracket || bracket.get_nargs() != 1 {
                    return None;
                }
                let AtomView::Pow(square) = bracket.iter().next()? else {
                    return None;
                };
                let (epsilon, exponent) = square.get_base_exp();
                if i64::try_from(exponent).ok()? != 2 {
                    return None;
                }
                epsilon
            }
            _ => return None,
        };
        let (arguments, representation) = Self::epsilon_args(epsilon)?;
        let dimension = usize::try_from(representation.dim).ok()?;
        if !representation.rep.is_self_dual() || arguments.len() > dimension {
            return None;
        }
        let mut indices = HashSet::new();
        for argument in &arguments {
            let slot = Slot::<LibraryRep, AbstractIndex>::try_from(argument.as_view()).ok()?;
            if !indices.insert(slot.aind) {
                return None;
            }
        }
        let sign = convention.pair_sign_for(representation)?;
        let norm =
            (0..arguments.len()).fold(Atom::num(sign), |norm, n| norm * Atom::num(dimension - n));
        Some(norm.pow(-1))
    }

    /// Apply epsilon identities once. The shared tensor scheduler contracts
    /// emitted metrics at the replacement boundary.
    pub(crate) fn step(expr: AtomView<'_>, convention: EpsilonConvention) -> Atom {
        #[cfg(feature = "reference-cases")]
        let _phase = crate::reference_cases::timing::scope(
            crate::reference_cases::timing::Phase::EpsilonKernel,
        );
        let _ = *EPSILON_SYMBOL;
        expr.replace_map(|term, _context, out| {
            let rewritten = match term {
                AtomView::Pow(_) => Self::simplify_power(term, convention),
                AtomView::Mul(_) => Self::simplify_pair_product(term, convention),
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
    fn run(expr: AtomView<'_>, convention: EpsilonConvention) -> Atom {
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
            let next = Self::step(current.as_view(), convention);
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
    /// `epsilon(a_1,...,a_n)^k -> sign * det(g(a_i,a_j)) epsilon(a_1,...,a_n)^(k-2)`.
    ///
    /// This handles the common canonical form where Symbolica has already
    /// merged an epsilon product into a positive integer power.
    fn simplify_power(expr: AtomView<'_>, convention: EpsilonConvention) -> Option<Atom> {
        let AtomView::Pow(pow) = expr else {
            return None;
        };
        let (base, exponent) = pow.get_base_exp();
        if let Some(value) = Self::inverse_squared_norm(base, exponent, convention) {
            return Some(value);
        }
        let exponent = Self::positive_integer(exponent)?;
        if exponent < 2 {
            return None;
        }
        let (epsilon_args, representation) = Self::epsilon_args(base)?;
        if !representation.rep.is_self_dual() {
            return None;
        }
        let sign = convention.pair_sign_for(representation)?;

        // For exponent 2 both copies are consumed and their common slots are
        // dummies of the pair. For higher exponents the remaining copies still
        // carry the same slots, so they are not free to be summed here.
        let determinant = if exponent == 2 {
            Self::reduced_pair(&epsilon_args, &epsilon_args, &representation, &[])
        } else {
            None
        }
        .unwrap_or_else(|| Self::metric_determinant(&epsilon_args, &epsilon_args));

        Some(Atom::num(sign) * determinant * Self::power(base, exponent - 2))
    }

    /// Applies the epsilon-pair contraction:
    /// `epsilon(a_1,...,a_n) epsilon(b_1,...,b_n) -> sign * det(g(a_i,b_j))`.
    ///
    /// Extra multiplicative factors are preserved around the determinant.
    fn simplify_pair_product(expr: AtomView<'_>, convention: EpsilonConvention) -> Option<Atom> {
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

                let Some(sign) = convention.pair_sign_for(left_rep) else {
                    continue;
                };
                let others: Vec<AtomView<'_>> = product
                    .iter()
                    .enumerate()
                    .filter_map(|(index, factor)| {
                        (index != left_index && index != right_index).then_some(factor)
                    })
                    .collect();
                let determinant = Atom::num(sign)
                    * Self::reduced_pair(&left_args, &right_args, &left_rep, &others)
                        .unwrap_or_else(|| Self::metric_determinant(&left_args, &right_args));
                let spectators = Atom::product(others);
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

    /// Contracts the dummy slots shared by two dual epsilons in closed form
    /// instead of expanding the full `n x n` metric determinant.
    ///
    /// For two rank-`n` epsilons in dual representations whose space has
    /// cardinality `D = representation.dim.size()`, let `k` explicit abstract
    /// slots appear once in `left`, once (in the dual representation) in
    /// `right`, and nowhere in `others`. Moving them to the front of both
    /// argument lists in the same order costs permutation signs `σ_L` and
    /// `σ_R`, and summing over the `D`-dimensional metric gives
    ///
    /// `det_n g(left, right) = σ_L σ_R · ∏_{m=0}^{k-1} (D - n + 1 + m) · det_{n-k} g(left', right')`,
    ///
    /// where `left'` and `right'` are the remaining `n - k` arguments in their
    /// original relative order. For `D = n` the rising factorial simplifies to
    /// `k!`, and for symbolic `D` (such as Larin's `D`-dimensional epsilons) or
    /// coordinate slices (`slice(d, 0, 4)`) it emits `(n - k)!` terms directly
    /// instead of `n!`.
    ///
    /// Returns `None` whenever the shortcut does not apply, so the caller falls
    /// back to [`Self::metric_determinant`].
    fn reduced_pair(
        left: &[Atom],
        right: &[Atom],
        representation: &Representation<LibraryRep>,
        others: &[AtomView<'_>],
    ) -> Option<Atom> {
        let n = left.len();
        if right.len() != n {
            return None;
        }
        // Only abstract index labels are summed over the space. Concrete
        // component markers (`cind`/`find`), occurrence-local open ports
        // (including scoped forms), and compact vectors stay in the
        // determinant.
        let mut matcher = SlotMatcher::default();
        let mut abstract_index = |argument: &Atom| {
            matches!(
                matcher.classify(argument.as_view()),
                SlotMatch::Explicit(slot) if !slot.is_concrete_index()
            )
            .then(|| Slot::<LibraryRep, AbstractIndex>::try_from(argument.as_view()).ok())
            .flatten()
            .map(|slot| slot.aind)
            .filter(|&index| !Self::is_open_index(index))
        };
        let left_indices: Vec<Option<AbstractIndex>> =
            left.iter().map(&mut abstract_index).collect();
        let right_indices: Vec<Option<AbstractIndex>> =
            right.iter().map(&mut abstract_index).collect();

        let mut shared_left = Vec::new();
        let mut shared_right = Vec::new();
        for (i, index) in left_indices.iter().enumerate() {
            let Some(index) = *index else {
                continue;
            };
            let mut right_matches = right_indices
                .iter()
                .enumerate()
                .filter_map(|(j, other)| (*other == Some(index)).then_some(j));
            let Some(j) = right_matches.next() else {
                continue;
            };
            // A shared slot must be a dummy of exactly this pair.
            let left_count = left_indices
                .iter()
                .filter(|other| **other == Some(index))
                .count();
            if left_count != 1 || right_matches.next().is_some() {
                return None;
            }
            let left_view = left[i].as_view();
            let right_view = right[j].as_view();
            if others.iter().any(|other| {
                Self::occurs(*other, left_view)
                    || (right_view != left_view && Self::occurs(*other, right_view))
            }) {
                return None;
            }
            shared_left.push(i);
            shared_right.push(j);
        }
        let k = shared_left.len();
        if k == 0 {
            return None;
        }

        let left_rest_pos: Vec<usize> = (0..n).filter(|i| !shared_left.contains(i)).collect();
        let right_rest_pos: Vec<usize> = (0..n).filter(|j| !shared_right.contains(j)).collect();
        let order_left: Vec<usize> = shared_left.iter().chain(&left_rest_pos).copied().collect();
        let order_right: Vec<usize> = shared_right
            .iter()
            .chain(&right_rest_pos)
            .copied()
            .collect();
        let parity = Self::parity(&order_left) * Self::parity(&order_right);

        // Rising factorial ∏_{m=0}^{k-1} (D - n + 1 + m), using arbitrary
        // precision for concrete sizes so `k >= 21` does not overflow `i64`.
        let factor = match representation.dim.size() {
            Dimension::Concrete(dim) => {
                let mut value = Integer::from(parity);
                let base = Integer::from(dim) - Integer::from(n) + Integer::one();
                for m in 0..k {
                    value *= &base + Integer::from(m);
                }
                Atom::num(value)
            }
            dim => {
                let base = dim.to_symbolic() - Atom::num(n as i64 - 1);
                (0..k).fold(Atom::num(parity), |product, m| {
                    product * (&base + Atom::num(m as i64))
                })
            }
        };

        if left_rest_pos.is_empty() {
            return Some(factor);
        }
        Some(
            factor
                * Self::determinant(left_rest_pos.len(), |i, j| {
                    ETS.metric_literal(&left[left_rest_pos[i]], &right[right_rest_pos[j]])
                }),
        )
    }

    fn is_open_index(mut label: AbstractIndex) -> bool {
        while let AbstractIndex::Scoped(scope) = label {
            label = scope.index();
        }
        matches!(label, AbstractIndex::Open { .. })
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
        if inversions.is_multiple_of(2) { 1 } else { -1 }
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
            && representation.dim.size() != Dimension::Concrete(args.len())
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
        shadowing::IntoAtom,
        structure::{
            partial::PartialStructure,
            representation::{LibraryRep, Minkowski, RepName, Representation},
        },
        trace,
    };
    use symbolica::{
        atom::{Atom, AtomCore, AtomView, FunctionBuilder},
        parse, symbol,
    };
    use symbolica_utils::AtomPrintExt;

    use crate::{
        dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings, KksTrace, Larin},
        epsilon as eps, gamma, gamma5,
        tensor::{AlgebraSettings, SymbolicTensor},
        test_support::{SlicedReps, test_initialize},
    };

    use super::{
        EPSILON_SYMBOL, EpsilonConvention, EpsilonSimplifier, EpsilonSimplifierPass,
        contract_epsilon4, contract_epsilon4_with_convention, epsilon4,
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
        assert_eq!(epsilon.pow(-2).simplify_epsilon(), Atom::num(24).pow(-1));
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

    /// Four distinct slots `prefix0..prefix3` of one space.
    fn four_slots(space: Representation<Minkowski>, prefix: &str) -> [Atom; 4] {
        std::array::from_fn(|i| {
            space.to_symbolic([Atom::var(symbol!(&format!("sliced_epsilon::{prefix}{i}")))])
        })
    }

    #[test]
    fn epsilon_on_a_slice_contracts_with_its_own_determinant() {
        let r = SlicedReps::new();
        let four = test_initialize().mink4;
        for convention in [
            EpsilonConvention::ImaginaryMinus,
            EpsilonConvention::ImaginaryPlus,
            EpsilonConvention::RealPlus,
            EpsilonConvention::RealMinus,
        ] {
            // The slice with signature (+,-,-,-) has the determinant of
            // mink(4), so it follows the convention; (-,-,-,-) has +1.
            for (space, sign) in [
                (four, convention.minkowski_pair_sign()),
                (r.physical, convention.minkowski_pair_sign()),
                (r.extra4, 1),
            ] {
                let [a, b, c, d] = &four_slots(space, "a");
                let [e, f, ..] = &four_slots(space, "e");
                let simplify =
                    |value: Atom| value.simplify_epsilon_with_convention(convention).expand();
                assert_eq!(
                    simplify(epsilon4(a, b, c, d).pow(2)),
                    Atom::num(24 * sign),
                    "{space} {convention:?}"
                );
                assert_eq!(
                    simplify(epsilon4(a, b, c, d).pow(-2)),
                    Atom::num(24 * sign).pow(-1)
                );
                assert_eq!(
                    simplify(epsilon4(a, b, c, d) * epsilon4(a, b, e, f)),
                    (Atom::num(2 * sign) * (g!(c, e) * g!(d, f) - g!(c, f) * g!(d, e))).expand(),
                    "{space} {convention:?}"
                );
            }
            // Three spacelike coordinates have determinant -1.
            let space = four.slice(1, 3).unwrap();
            let [a, b, c, _] = &four_slots(space, "a");
            assert_eq!(
                eps!(a, b, c)
                    .pow(2)
                    .simplify_epsilon_with_convention(convention),
                Atom::num(-6)
            );
        }
    }

    #[test]
    fn epsilons_on_different_or_undecided_slices_do_not_contract() {
        let r = SlicedReps::new();
        let [a, b, c, d] = &four_slots(r.physical, "a");
        let [e, f, h, i] = &four_slots(r.extra4, "a");
        let distinct = epsilon4(a, b, c, d) * epsilon4(e, f, h, i);
        assert_eq!(distinct.simplify_epsilon(), distinct);
        // The metric signs of a slice at an unknown offset are unknown.
        let offset = symbol!("sliced_epsilon::n");
        let [a, b, c, d] = &four_slots(r.full.slice(offset, 4).unwrap(), "a");
        let undecided = epsilon4(a, b, c, d).pow(2);
        assert_eq!(undecided.simplify_epsilon(), undecided);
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

    #[test]
    fn epsilon_conventions_scale_minkowski_identities_consistently() {
        let r = test_initialize();
        let spin = r.bis4.to_symbolic([]);
        let all = [
            EpsilonConvention::ImaginaryMinus,
            EpsilonConvention::ImaginaryPlus,
            EpsilonConvention::RealPlus,
            EpsilonConvention::RealMinus,
        ];

        // 1. Minkowski epsilon^2 and epsilon^(-2) flip sign between imaginary and real,
        // while Euclidean and color epsilons always contract with +det g.
        let mink_eps = eps!(mink!(4, a), mink!(4, b), mink!(4, c), mink!(4, d));
        let euc_eps = parse!(
            "epsilon(euc(3,i),euc(3,j),euc(3,k))",
            default_namespace = "spenso"
        );
        let color_pair = parse!(
            "epsilon(cof(3,i),cof(3,j),cof(3,k))*epsilon(dind(cof(3,i)),dind(cof(3,j)),dind(cof(3,k)))",
            default_namespace = "spenso"
        );
        for convention in all {
            let sign = convention.minkowski_pair_sign();
            assert_eq!(
                mink_eps
                    .clone()
                    .pow(Atom::num(2))
                    .simplify_epsilon_with_convention(convention),
                Atom::num(24 * sign)
            );
            assert_eq!(
                mink_eps
                    .clone()
                    .pow(Atom::num(-2))
                    .simplify_epsilon_with_convention(convention),
                Atom::num(24 * sign).pow(-1)
            );
            assert_eq!(
                euc_eps
                    .clone()
                    .pow(Atom::num(2))
                    .simplify_epsilon_with_convention(convention),
                Atom::num(6)
            );
            assert_eq!(
                color_pair.simplify_epsilon_with_convention(convention),
                Atom::num(6)
            );
        }

        // 2. Axial traces (short 4-gamma, factored 10-gamma, and 3-gamma chain expansion)
        // scale by minkowski_linear_factor(), while contracted trace products are invariant.
        let slots4 = [mink!(4, mu), mink!(4, nu), mink!(4, rho), mink!(4, sigma)];
        let trace4 =
            trace!(&spin; std::iter::once(gamma5!()).chain(slots4.iter().map(|s| gamma!(s))));
        let trace4_base = epsilon4(&slots4[0], &slots4[1], &slots4[2], &slots4[3]);

        let trace4_sq = trace4.clone()
            * trace!(&spin; std::iter::once(gamma5!()).chain(slots4.iter().map(|s| gamma!(s))));
        let slots10: Vec<_> = (0..10)
            .map(|i| {
                r.mink4
                    .to_symbolic([Atom::var(symbolica::symbol!(&format!("eps_conv_10_{i}")))])
            })
            .collect();
        let trace10 =
            trace!(&spin; std::iter::once(gamma5!()).chain(slots10.iter().map(|s| gamma!(s))));
        let default_trace10 = SymbolicTensor::<PartialStructure>::infer(trace10.clone())
            .unwrap()
            .simplify_algebra(&AlgebraSettings {
                gamma: Some(GammaSimplifySettings::default()),
                ..Default::default()
            })
            .unwrap()
            .into_expression();

        let chain3 = spenso::chain!(
            crate::bis!(4, i),
            crate::bis!(4, j);
            [gamma!(&slots4[0]), gamma!(&slots4[1]), gamma!(&slots4[2])]
        );
        let default_chain3 = SymbolicTensor::<PartialStructure>::infer(chain3.clone())
            .unwrap()
            .simplify_algebra(&AlgebraSettings {
                gamma: Some(GammaSimplifySettings::default().with_gamma5_epsilon_expansion()),
                ..Default::default()
            })
            .unwrap()
            .into_expression();

        // 3. Component evaluation of Tr[gamma5 v4 v5 v6 v7] is invariant across conventions.
        let components: [[i64; 4]; 4] =
            [[3, 1, -2, 5], [2, -1, 4, 1], [7, 3, 1, -2], [1, 5, -3, 2]];
        let vectors: Vec<_> = (0..4)
            .map(|i| {
                let name = format!("idenso::eps_conv_comp::v{i}");
                FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol(&name))
                    .add_arg(r.mink4.to_symbolic([]))
                    .finish()
            })
            .collect();
        let lowered = |argument: AtomView| -> [Atom; 4] {
            let idx = vectors
                .iter()
                .position(|v| v.as_view() == argument)
                .unwrap();
            std::array::from_fn(|mu| {
                let sign = if mu == 0 { 1 } else { -1 };
                Atom::num(sign * components[idx][mu])
            })
        };
        let trace_vec =
            trace!(&spin; std::iter::once(gamma5!()).chain(vectors.iter().map(|v| gamma!(v))));
        let mut numerical_values = Vec::new();

        // 4. Larin quadratic norms and BMHV inverse-square / axial traces.
        let d_sym = symbolica::symbol!("eps_conv::D");
        let d = Atom::var(d_sym);
        let falling = &d * (&d - 1) * (&d - 2) * (&d - 3);
        let larin_pseudo = Larin::pseudoscalar(d_sym.into()).unwrap();
        let pseudo_left = larin_pseudo
            .materialize_interface_ports(&std::collections::HashMap::from([
                (
                    0,
                    spenso::structure::abstract_index::AbstractIndex::from(symbolica::symbol!(
                        "eps_conv::i"
                    )),
                ),
                (
                    1,
                    spenso::structure::abstract_index::AbstractIndex::from(symbolica::symbol!(
                        "eps_conv::j"
                    )),
                ),
            ]))
            .unwrap();
        let pseudo_right = larin_pseudo
            .materialize_interface_ports(&std::collections::HashMap::from([
                (
                    0,
                    spenso::structure::abstract_index::AbstractIndex::from(symbolica::symbol!(
                        "eps_conv::j"
                    )),
                ),
                (
                    1,
                    spenso::structure::abstract_index::AbstractIndex::from(symbolica::symbol!(
                        "eps_conv::i"
                    )),
                ),
            ]))
            .unwrap();
        let larin_pair = pseudo_left * pseudo_right;
        let bmhv_spaces = BmhvSpaces::new(
            symbolica::symbol!("eps_conv::bmhv_d"),
            symbolica::symbol!("eps_conv::bmhv_dh"),
        )
        .unwrap();

        let kks_word: Vec<_> = std::iter::once(gamma5!())
            .chain(slots4.iter().map(|s| gamma!(s)))
            .collect();

        for convention in all {
            let linear = convention.minkowski_linear_factor();
            let gamma_settings = AlgebraSettings {
                gamma: Some(GammaSimplifySettings::default()),
                epsilon: true,
                epsilon_convention: convention,
                ..Default::default()
            };

            let reduced4 = SymbolicTensor::<PartialStructure>::infer(trace4.clone())
                .unwrap()
                .simplify_algebra(&gamma_settings)
                .unwrap()
                .into_expression();
            assert_eq!(reduced4, Atom::num(4) * &linear * &trace4_base);

            let reduced4_sq = SymbolicTensor::<PartialStructure>::infer(trace4_sq.clone())
                .unwrap()
                .simplify_algebra(&gamma_settings)
                .unwrap()
                .into_expression();
            assert_eq!(reduced4_sq, Atom::num(384));

            let reduced10 = SymbolicTensor::<PartialStructure>::infer(trace10.clone())
                .unwrap()
                .simplify_algebra(&AlgebraSettings {
                    gamma: Some(GammaSimplifySettings::default()),
                    epsilon_convention: convention,
                    ..Default::default()
                })
                .unwrap()
                .into_expression();
            assert_eq!(
                (reduced10 - &linear * &default_trace10).expand(),
                Atom::Zero
            );

            let expanded3 = SymbolicTensor::<PartialStructure>::infer(chain3.clone())
                .unwrap()
                .simplify_algebra(&AlgebraSettings {
                    gamma: Some(GammaSimplifySettings::default().with_gamma5_epsilon_expansion()),
                    epsilon_convention: convention,
                    ..Default::default()
                })
                .unwrap();
            if convention == EpsilonConvention::ImaginaryMinus {
                let default_canon =
                    SymbolicTensor::<PartialStructure>::infer(default_chain3.clone())
                        .unwrap()
                        .canonize()
                        .unwrap()
                        .into_expression();
                assert_eq!(
                    expanded3.canonize().unwrap().into_expression(),
                    default_canon
                );
            }
            // Closing the expanded three-gamma chain with gamma(sigma) gamma5 tests
            // the three-gamma epsilon term directly (not the trace kernel shortcut).
            let closed3 = SymbolicTensor::<PartialStructure>::infer(
                expanded3.into_expression()
                    * gamma!(crate::bis!(4, j), crate::bis!(4, k), &slots4[3])
                    * gamma5!(crate::bis!(4, k), crate::bis!(4, i)),
            )
            .unwrap()
            .simplify_algebra(&AlgebraSettings {
                gamma: Some(GammaSimplifySettings::default()),
                epsilon_convention: convention,
                ..Default::default()
            })
            .unwrap()
            .into_expression();
            assert_eq!(closed3, Atom::num(4) * &linear * &trace4_base);

            // Component evaluation invariance.
            let num_val = SymbolicTensor::<PartialStructure>::infer(trace_vec.clone())
                .unwrap()
                .simplify_algebra(&gamma_settings)
                .unwrap()
                .into_expression()
                .replace_map(|part, _, out| {
                    if let AtomView::Fun(f) = part
                        && f.get_symbol() == *EPSILON_SYMBOL
                    {
                        let args: Vec<_> = f.iter().collect();
                        **out = contract_epsilon4_with_convention(
                            &std::array::from_fn(|i| lowered(args[i])),
                            convention,
                        );
                    }
                })
                .expand();
            assert!(!num_val.is_zero());
            numerical_values.push(num_val);

            // Larin pseudoscalar quadratic norm is convention-invariant.
            let larin_val = SymbolicTensor::<PartialStructure>::infer(larin_pair.clone())
                .unwrap()
                .simplify_algebra(&AlgebraSettings {
                    gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Larin)),
                    epsilon: true,
                    epsilon_convention: convention,
                    ..Default::default()
                })
                .unwrap()
                .into_expression();
            assert_eq!((larin_val - &falling / 6).expand(), Atom::Zero);

            // KKS 4D axial trace follows the requested convention.
            let kks_val = KksTrace::evaluate_with_epsilon_convention(
                spin.as_view(),
                &kks_word,
                0,
                convention,
            )
            .unwrap();
            assert_eq!(kks_val, Atom::num(4) * &linear * &trace4_base);

            // BMHV respects epsilon_convention for inverse-squared epsilon norms.
            let bmhv_inv = SymbolicTensor::<PartialStructure>::infer(mink_eps.clone().pow(-2))
                .unwrap()
                .simplify_algebra(&AlgebraSettings {
                    gamma: Some(
                        GammaSimplifySettings::default()
                            .with_scheme(GammaScheme::Bmhv(bmhv_spaces)),
                    ),
                    epsilon: true,
                    epsilon_convention: convention,
                    ..Default::default()
                })
                .unwrap()
                .into_expression();
            assert_eq!(
                bmhv_inv,
                Atom::num(24 * convention.minkowski_pair_sign()).pow(-1)
            );
        }

        for value in &numerical_values[1..] {
            assert_eq!(value, &numerical_values[0]);
        }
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
    fn reduced_pair_handles_symbolic_dimensions_slices_and_dual_color_reps() {
        test_initialize();
        let lib_mink = LibraryRep::from(Minkowski {});

        // Symbolic D (Larin's D-dimensional epsilons): rising factorial
        // (D - 3), (D - 3)(D - 2), (D - 3)(D - 2)(D - 1), (D - 3)(D - 2)(D - 1) D.
        let rep_d = lib_mink.new_rep(symbol!("spenso::D"));
        for (left, right) in [
            (
                ["mink(D,x)", "mink(D,a)", "mink(D,b)", "mink(D,c)"],
                ["mink(D,d)", "mink(D,x)", "mink(D,e)", "mink(D,f)"],
            ),
            (
                ["mink(D,x)", "mink(D,y)", "mink(D,a)", "mink(D,b)"],
                ["mink(D,y)", "mink(D,c)", "mink(D,x)", "mink(D,d)"],
            ),
            (
                ["mink(D,x)", "mink(D,y)", "mink(D,z)", "mink(D,a)"],
                ["mink(D,z)", "mink(D,x)", "mink(D,b)", "mink(D,y)"],
            ),
            (
                ["mink(D,w)", "mink(D,x)", "mink(D,y)", "mink(D,z)"],
                ["mink(D,w)", "mink(D,x)", "mink(D,y)", "mink(D,z)"],
            ),
        ] {
            let left = parse_slots(&left);
            let right = parse_slots(&right);
            let reduced = EpsilonSimplifierPass::reduced_pair(&left, &right, &rep_d, &[])
                .expect("symbolic D must take the rising-factorial reduced path");
            let full = EpsilonSimplifierPass::metric_determinant(&left, &right);
            assert_eq!(simplify_metrics(reduced), simplify_metrics(full));
        }

        // Concrete dim != rank (dim = 5, rank = 4).
        let rep5 = lib_mink.new_rep(5);
        let left5 = parse_slots(&["mink(5,x)", "mink(5,a)", "mink(5,b)", "mink(5,c)"]);
        let right5 = parse_slots(&["mink(5,x)", "mink(5,d)", "mink(5,e)", "mink(5,f)"]);
        let reduced5 = EpsilonSimplifierPass::reduced_pair(&left5, &right5, &rep5, &[])
            .expect("dim != rank must take the rising-factorial reduced path");
        assert_eq!(
            simplify_metrics(reduced5),
            simplify_metrics(EpsilonSimplifierPass::metric_determinant(&left5, &right5))
        );

        // Coordinate slice mink(slice(d, 0, 4)) has size 4.
        let slices = SlicedReps::new();
        let physical = lib_mink.new_rep(slices.physical.dim);
        let bar_slot = |name: &str| {
            slices
                .physical
                .slot::<super::AbstractIndex, _>(symbol!(&format!("eps_slice::{name}")))
                .into_atom()
        };
        let left_bar = ["w", "x", "y", "z"].map(bar_slot);
        let right_bar = ["x", "w", "y", "z"].map(bar_slot);
        assert_eq!(
            EpsilonSimplifierPass::reduced_pair(&left_bar, &right_bar, &physical, &[]),
            Some(Atom::num(-24))
        );

        // Dual color representation SU(3) fundamental: cof(3) paired with dind(cof(3)).
        let cof = parse_slots(&["cof(3,i)", "cof(3,j)", "cof(3,k)"]);
        let dind_cof = parse_slots(&["dind(cof(3,i))", "dind(cof(3,j))", "dind(cof(3,l))"]);
        let rep_cof = Representation::<LibraryRep>::try_from(cof[0].as_view()).unwrap();
        let reduced_color = EpsilonSimplifierPass::reduced_pair(&cof, &dind_cof, &rep_cof, &[])
            .expect("dual color slots must take the reduced path");
        assert_eq!(
            reduced_color.expand(),
            parse!("2*g(cof(3,k),dind(cof(3,l)))", default_namespace = "spenso").expand()
        );
    }

    #[test]
    fn reduced_pair_signs_and_factorials_are_exact() {
        test_initialize();
        let lib_mink = LibraryRep::from(Minkowski {});
        let rep4 = lib_mink.new_rep(4);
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
        let rep21 = lib_mink.new_rep(21);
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
        let rep4 = spenso::structure::representation::LibraryRep::from(Minkowski {}).new_rep(4);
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

        // Occurrence-local open ports (bare and scoped) are not summed dummies.
        let open_index = super::AbstractIndex::Open { owner: 0, axis: 0 };
        let open_bare = rep4.slot::<super::AbstractIndex, _>(open_index).into_atom();
        let open_scoped = rep4
            .slot::<super::AbstractIndex, _>(open_index.scoped(symbol!("eps_open_scope::copy")))
            .into_atom();
        for open in [open_bare, open_scoped] {
            let mut left = vec![open.clone()];
            left.extend(parse_slots(&rest));
            let mut right = vec![open];
            right.extend(parse_slots(&other));
            assert!(EpsilonSimplifierPass::reduced_pair(&left, &right, &rep4, &[]).is_none());
        }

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
            for convention in [
                EpsilonConvention::ImaginaryMinus,
                EpsilonConvention::RealPlus,
            ] {
                let sign = Atom::num(convention.minkowski_pair_sign());
                let full =
                    &spectator * &sign * EpsilonSimplifierPass::metric_determinant(&left, &right);
                assert_eq!(
                    simplify_metrics(input.simplify_epsilon_with_convention(convention)),
                    simplify_metrics(full),
                    "{input} ({convention:?})"
                );
            }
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
