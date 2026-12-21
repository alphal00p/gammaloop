//! Bare Larin insertions, scaled by [`EpsilonConvention::minkowski_linear_factor`].

use super::{DiracFactor, DiracWord};
use crate::dirac::simplify;
use crate::dirac::{self, AGS};
use crate::epsilon::{self, EpsilonConvention};
use crate::representations::Bispinor;
use crate::tensor::SymbolicTensor;
use crate::tensor::inference::TensorInferenceError;
use spenso::network::library::symbolic::{ETS, ExplicitKey};
use spenso::network::parsing::ParseState;
use spenso::network::tags::{self, SPENSO_TAG};
use spenso::structure::Canonicalized;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::dimension::Dimension;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::{Minkowski, RepName};
use spenso::structure::slot::ParseableAind;
use spenso::{symbolica_init_lazy_static, tensor_symbol};
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomView, Symbol};
use symbolica::function;

/// Lorentz-dimension contribution of a non-chiral spectator factor.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SpectatorDimension {
    /// Dimension-neutral identity matrix (`g(in, out)`).
    Neutral,
    /// Matrix carrying a unique Lorentz dimension.
    Dimension(Dimension),
}

struct LarinInsertion<'a> {
    position: usize,
    projector_sign: Option<i64>,
    external: Option<AtomView<'a>>,
}

/// Bare axial operators in [Larin's prescription, Eqs. 2–4](https://arxiv.org/abs/hep-ph/9302240).
/// Their epsilon tensors contract by Idenso's positive metric determinant,
/// with internal Lorentz indices continued to the supplied dimension.
/// Constructors return typed matrix leaves. Applying [`GammaScheme::Larin`](crate::dirac::GammaScheme::Larin)
/// supplies each insertion with private dummy indices after composition, so
/// the same operator can be used repeatedly in a chain or trace.
/// Singlet and non-singlet renormalized currents require their respective
/// finite renormalizations. For three or more epsilon tensors, pairings can
/// differ by evanescent terms. Such calculations need an explicit pairing
/// prescription before enabling epsilon contraction.
///
/// # Examples
///
/// ```
/// use idenso::dirac::Larin;
/// use symbolica::symbol;
/// let d = symbol!("larin_docs::d").into();
/// assert_eq!(Larin::pseudoscalar(d)?.rank(), 2);
/// assert_eq!(Larin::axial_current(d)?.rank(), 3);
/// # Ok::<(), idenso::tensor::inference::TensorInferenceError>(())
/// ```
pub struct Larin {
    axial: Symbol,
    pseudo: Symbol,
}

symbolica_init_lazy_static! {
    static LARIN, LARIN_INNER: Larin = || Larin {
        axial: tensor_symbol!("spenso::larin_axial_current", print = tags::tensor_print),
        pseudo: tensor_symbol!("spenso::larin_pseudoscalar", print = tags::tensor_print),
    };
}

impl Larin {
    pub(crate) fn initialize() {
        LARIN.force_in_initializer();
    }

    pub(crate) fn matrix_heads() -> [Symbol; 2] {
        [LARIN.axial, LARIN.pseudo]
    }

    pub(crate) fn axial_symbol() -> Symbol {
        LARIN.axial
    }

    pub(crate) fn pseudoscalar_symbol() -> Symbol {
        LARIN.pseudo
    }

    pub(crate) fn axial_structure(
        dimension: Dimension,
    ) -> Canonicalized<ExplicitKey<AbstractIndex>> {
        dirac::gamma_matrix_structure(LARIN.axial, dimension)
    }

    pub(crate) fn pseudoscalar_structure(
        dimension: Dimension,
    ) -> Canonicalized<ExplicitKey<AbstractIndex>> {
        ExplicitKey::from_iter(
            [Bispinor {}.new_rep(4); 2],
            LARIN.pseudo,
            Some(vec![dimension.to_symbolic()]),
        )
    }

    /// Build the symmetrized axial current `[γμ,γ5]/2` as `c * ε(μ,a,b,c) γa γb γc / 6`,
    /// where `c` is [`EpsilonConvention::minkowski_linear_factor`] (`1` for the default
    /// `ImaginaryMinus` convention, `-1` for `ImaginaryPlus`, `∓i` for real conventions).
    /// Its unresolved axes are the spinor row, spinor column and Lorentz index.
    /// This constructor identifies the current before a cyclic trace loses
    /// information about which ordinary gamma belonged to the axial vertex.
    ///
    /// # Errors
    /// Propagates a failure to construct the gamma signature or its tensor interface.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::Larin;
    /// use symbolica::symbol;
    /// let current = Larin::axial_current(symbol!("larin_current_docs::d").into())?;
    /// assert_eq!(current.rank(), 3);
    /// # Ok::<(), idenso::tensor::inference::TensorInferenceError>(())
    /// ```
    pub fn axial_current(
        dimension: Dimension,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        SymbolicTensor::from_signature(&Self::axial_structure(dimension))
    }

    /// Build a pseudoscalar γ5 as `c * ε(a,b,c,d) γa γb γc γd / 24`, with two
    /// unresolved four-component spinor axes, where `c` is
    /// [`EpsilonConvention::minkowski_linear_factor`] (`1` for the default
    /// `ImaginaryMinus` convention, `-1` for `ImaginaryPlus`, `∓i` for real
    /// conventions).
    ///
    /// # Errors
    /// Propagates a failure to construct the spinor signature or its tensor interface.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::Larin;
    /// use symbolica::symbol;
    /// let insertion = Larin::pseudoscalar(symbol!("larin_pseudo_docs::d").into())?;
    /// assert_eq!(insertion.rank(), 2);
    /// # Ok::<(), idenso::tensor::inference::TensorInferenceError>(())
    /// ```
    pub fn pseudoscalar(
        dimension: Dimension,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        SymbolicTensor::from_signature(&Self::pseudoscalar_structure(dimension))
    }

    fn marker<'a>(matrix: FunView<'a>) -> Option<(DiracWord<'a>, Dimension, Option<AtomView<'a>>)> {
        if matrix.get_nargs() != 3 {
            return None;
        }
        if matrix.get_symbol() == LARIN.axial {
            let index = matrix.get(2);
            Some((
                DiracWord::Chain(matrix.get(0), matrix.get(1)),
                Dimension::try_from(simplify::mink_slot_dimension(index)?).ok()?,
                Some(index),
            ))
        } else if matrix.get_symbol() == LARIN.pseudo {
            Some((
                DiracWord::Chain(matrix.get(1), matrix.get(2)),
                Dimension::try_from(matrix.get(0)).ok()?,
                None,
            ))
        } else {
            None
        }
    }

    pub(super) fn is_forward_marker(factor: AtomView<'_>) -> bool {
        matches!(factor, AtomView::Fun(matrix)
            if matches!(Self::marker(matrix), Some((DiracWord::Chain(start, end), _, _))
                if simplify::has_forward_chain_endpoints(start, end)))
    }

    /// Rewrites a reversed Larin marker (`out, in`) in a trace into its forward
    /// (`in, out`) orientation.
    pub(super) fn forward_from_transposed(factor: AtomView<'_>) -> Option<Atom> {
        let AtomView::Fun(matrix) = factor else {
            return None;
        };
        let (DiracWord::Chain(start, end), dimension, external) = Self::marker(matrix)? else {
            return None;
        };
        if !simplify::has_forward_chain_endpoints(end, start) {
            return None;
        }
        Some(if let Some(index) = external {
            function!(
                LARIN.axial,
                SPENSO_TAG.chain_in,
                SPENSO_TAG.chain_out,
                index
            )
        } else {
            function!(
                LARIN.pseudo,
                dimension.to_symbolic(),
                SPENSO_TAG.chain_in,
                SPENSO_TAG.chain_out
            )
        })
    }

    /// A leaf written with actual spinor ports can reduce without joining
    /// another matrix. Placeholders belong to their enclosing word.
    pub(super) fn lower_leaf(
        matrix: FunView<'_>,
        dummies: &ParseState<AbstractIndex>,
        epsilon_convention: EpsilonConvention,
    ) -> Option<Atom> {
        let (word, dimension, external) = Self::marker(matrix)?;
        if !word.has_four_dim_spinor() || !Self::continues_physical_space(dimension) {
            return None;
        }
        let (weight, factors) = Self::insertion(dimension, external, dummies, epsilon_convention);
        Some(weight * word.build(factors))
    }

    /// The epsilon of an insertion continues the physical four-space: its
    /// offset must include the time coordinate (`0`) and any concrete size
    /// must be at least four.
    fn continues_physical_space(dimension: Dimension) -> bool {
        dimension.offset() == Dimension::Concrete(0)
            && !matches!(dimension.size(), Dimension::Concrete(size) if size < 4)
    }

    fn merge_dimension(current: &mut Option<Dimension>, next: Dimension) -> bool {
        !current
            .replace(next)
            .is_some_and(|previous| previous != next)
    }

    /// Extract the unique Lorentz dimension of a non-chiral spectator factor
    /// (including weighted sums of slashes) without distributing it.
    fn spectator_dimension(factor: AtomView<'_>) -> Option<SpectatorDimension> {
        if let AtomView::Fun(fun) = factor
            && fun.get_symbol() == ETS.metric
            && fun.get_nargs() == 2
            && simplify::has_forward_chain_endpoints(fun.get(0), fun.get(1))
        {
            return Some(SpectatorDimension::Neutral);
        }
        if let DiracFactor::Gamma { dimension, .. } = DiracFactor::parse(factor) {
            return Some(SpectatorDimension::Dimension(
                Dimension::try_from(dimension?).ok()?,
            ));
        }
        match factor {
            AtomView::Add(sum) => {
                let mut dim = None;
                for term in sum.iter() {
                    if let SpectatorDimension::Dimension(next) = Self::spectator_dimension(term)?
                        && !Self::merge_dimension(&mut dim, next)
                    {
                        return None;
                    }
                }
                Some(dim.map_or(SpectatorDimension::Neutral, SpectatorDimension::Dimension))
            }
            AtomView::Mul(product) => {
                let mut matrices = product
                    .iter()
                    .filter(|part| !super::DiracSimplifier::exact_scalar_expression(*part));
                let matrix = matrices.next()?;
                if matrices.next().is_some() {
                    return None;
                }
                Self::spectator_dimension(matrix)
            }
            _ => None,
        }
    }

    fn insertion(
        dimension: Dimension,
        axial_index: Option<AtomView<'_>>,
        dummies: &ParseState<AbstractIndex>,
        epsilon_convention: EpsilonConvention,
    ) -> (Atom, Vec<Atom>) {
        let (rank, factorial) = if axial_index.is_some() {
            (3, 6)
        } else {
            (4, 24)
        };
        let representation = Minkowski {}.new_rep(dimension);
        let slots: Vec<_> = (0..rank)
            .map(|_| representation.to_symbolic([dummies.fresh_index().to_atom()]))
            .collect();
        let weight = epsilon_convention.minkowski_linear_factor()
            * epsilon::epsilon(
                axial_index
                    .into_iter()
                    .chain(slots.iter().map(Atom::as_view)),
            )
            / factorial;
        (
            weight,
            slots.into_iter().map(simplify::gamma_factor).collect(),
        )
    }

    pub(super) fn chiral_word(factors: &[AtomView<'_>]) -> bool {
        factors.iter().copied().any(Self::chiral_factor)
    }

    fn chiral_factor(factor: AtomView<'_>) -> bool {
        match factor {
            AtomView::Fun(f) => [AGS.gamma5, AGS.projp, AGS.projm, LARIN.axial, LARIN.pseudo]
                .contains(&f.get_symbol()),
            AtomView::Add(sum) => sum.iter().any(Self::chiral_factor),
            AtomView::Mul(product) => product.iter().any(Self::chiral_factor),
            _ => false,
        }
    }

    /// Expand one unmarked pseudoscalar or projector. A raw ordered product
    /// γμ γ5 denotes that product; only the explicit current constructor denotes
    /// the symmetrized axial vertex. Preserve a word whose dimension is unknown.
    pub(super) fn lower_word(
        word: DiracWord<'_>,
        factors: &[AtomView<'_>],
        dummies: &ParseState<AbstractIndex>,
        epsilon_convention: EpsilonConvention,
    ) -> Option<Atom> {
        if !word.has_four_dim_spinor() {
            return None;
        }
        // Only distribute a matrix sum that itself contains a chiral insertion;
        // spectator sums (e.g. p_slash + q_slash) stay factored.
        if let Some(distributed) = word.distribute_first_sum(factors, Self::chiral_factor) {
            return Some(distributed);
        }
        let mut dimension = None;
        let mut temporal = false;
        let mut insertion = None;
        for (position, &factor) in factors.iter().enumerate() {
            if let AtomView::Fun(matrix) = factor
                && let Some((DiracWord::Chain(start, end), next, external)) = Self::marker(matrix)
            {
                if !simplify::has_forward_chain_endpoints(start, end)
                    || !Self::merge_dimension(&mut dimension, next)
                {
                    return None;
                }
                insertion.get_or_insert(LarinInsertion {
                    position,
                    projector_sign: None,
                    external,
                });
                continue;
            }
            match DiracFactor::parse(factor) {
                DiracFactor::Gamma0(_) => {
                    temporal = true;
                }
                DiracFactor::Gamma5(_) => {
                    insertion.get_or_insert(LarinInsertion {
                        position,
                        projector_sign: None,
                        external: None,
                    });
                }
                DiracFactor::ProjectorPlus(_) => {
                    insertion.get_or_insert(LarinInsertion {
                        position,
                        projector_sign: Some(1),
                        external: None,
                    });
                }
                DiracFactor::ProjectorMinus(_) => {
                    insertion.get_or_insert(LarinInsertion {
                        position,
                        projector_sign: Some(-1),
                        external: None,
                    });
                }
                _ => {
                    let next = Self::spectator_dimension(factor)?;
                    if let SpectatorDimension::Dimension(next) = next
                        && !Self::merge_dimension(&mut dimension, next)
                    {
                        return None;
                    }
                }
            }
        }
        let insertion = insertion?;
        // `gamma0` is the time component of whichever physical four-space the
        // other factors share, and of the native one if it stands alone.
        let dimension = if temporal {
            dimension
                .or(Some(Dimension::Concrete(4)))
                .filter(|dimension| dimension.size() == Dimension::Concrete(4))
        } else {
            dimension
        }
        .filter(|&dimension| Self::continues_physical_space(dimension))?;
        let (weight, grades) =
            Self::insertion(dimension, insertion.external, dummies, epsilon_convention);
        let before = &factors[..insertion.position];
        let after = &factors[insertion.position + 1..];
        let axial = weight
            * word.build(
                before
                    .iter()
                    .map(AtomView::to_owned)
                    .chain(grades)
                    .chain(after.iter().map(AtomView::to_owned))
                    .collect(),
            );
        Some(if let Some(sign) = insertion.projector_sign {
            let ordinary = word.build(before.iter().chain(after).map(AtomView::to_owned).collect());
            (ordinary + Atom::num(sign) * axial) / 2
        } else {
            axial
        })
    }
}

#[cfg(test)]
mod tests;
