//! Bare Larin insertions, in the normalization tr(γ5 γa γb γc γd) = 4 εabcd.

use super::{DiracFactor, DiracWord};
use crate::CookSettings;
use crate::dirac::simplify;
use crate::dirac::{self, AGS};
use crate::epsilon;
use crate::representations::Bispinor;
use crate::tensor::inference::TensorInferenceError;
use crate::tensor::{SymbolicTensor, TensorProofs};
use spenso::network::library::symbolic::ExplicitKey;
use spenso::network::parsing::ParseState;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::dimension::Dimension;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::{LibraryRep, Minkowski, RepName};
use spenso::structure::slot::{IsAbstractSlot, ParseableAind, SlotMatcher};
use spenso::{symbolica_init_lazy_static, tensor_symbol};
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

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
        axial: tensor_symbol!("spenso::larin_axial_current"),
        pseudo: tensor_symbol!("spenso::larin_pseudoscalar"),
    };
}

impl Larin {
    pub(crate) fn initialize() {
        LARIN.force_in_initializer();
    }

    pub(crate) fn matrix_heads() -> [Symbol; 2] {
        [LARIN.axial, LARIN.pseudo]
    }

    /// Whether an axial current in `expression` has an unresolved Lorentz
    /// axis. Lowering moves that axis into a new epsilon factor, and an
    /// unresolved axis is identified only by its position among the free ports.
    pub(crate) fn has_unresolved_axis(expression: AtomView<'_>) -> bool {
        let mut slots = SlotMatcher::default();
        let mut found = false;
        expression.visitor(&mut |node| {
            if let AtomView::Fun(matrix) = node
                && matrix.get_symbol() == LARIN.axial
                && matrix.get_nargs() == 3
            {
                found |= slots
                    .parse::<LibraryRep, AbstractIndex>(matrix.get(2))
                    .map_or(true, |slot| {
                        CookSettings::index_has_open_port(slot.aind()).unwrap_or(true)
                    });
                return false;
            }
            !found
        });
        found
    }

    /// Publish the written ports of each insertion leaf in `expression` that
    /// has no retained fact: its spinor endpoints and, for the axial current,
    /// its Lorentz index. The pseudoscalar's dimension argument is metadata,
    /// so admitted parsing cannot read these ports from the arguments alone.
    pub(crate) fn retain_insertion_ports(
        facts: &TensorProofs,
        expression: AtomView<'_>,
    ) -> Result<(), TensorInferenceError> {
        let mut result = Ok(());
        expression.visitor(&mut |node| {
            if result.is_err() {
                return false;
            }
            let AtomView::Fun(matrix) = node else {
                return true;
            };
            let metadata = if matrix.get_symbol() == LARIN.pseudo {
                1
            } else if matrix.get_symbol() == LARIN.axial {
                0
            } else {
                return true;
            };
            if matrix.get_nargs() == 3 && facts.leaf_interfaces.fact(node).is_none() {
                let ports = matrix
                    .iter()
                    .skip(metadata)
                    .map(|port| port.to_owned())
                    .collect();
                result = facts.retain_leaf_ports(node, ports);
            }
            false
        });
        result
    }

    /// Build the symmetrized axial current `[γμ,γ5]/2` as `ε(μ,a,b,c) γa γb γc / 6`.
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
        SymbolicTensor::from_signature(&dirac::gamma_matrix_structure(LARIN.axial, dimension))
    }

    /// Build a pseudoscalar γ5 as ε(a,b,c,d) γa γb γc γd / 24, with two
    /// unresolved four-component spinor axes. No additional factor of i is included.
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
        SymbolicTensor::from_signature(&ExplicitKey::from_iter(
            [Bispinor {}.new_rep(4); 2],
            LARIN.pseudo,
            Some(vec![dimension.to_symbolic()]),
        ))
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

    /// A leaf written with actual spinor ports can reduce without joining
    /// another matrix. Placeholders belong to their enclosing word.
    pub(super) fn lower_leaf(
        matrix: FunView<'_>,
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<Atom> {
        let (word, dimension, external) = Self::marker(matrix)?;
        if !word.is_four_dimensional() {
            return None;
        }
        let (weight, factors) = Self::insertion(dimension, external, dummies);
        Some(weight * word.build(factors))
    }

    fn insertion(
        dimension: Dimension,
        axial_index: Option<AtomView<'_>>,
        dummies: &ParseState<AbstractIndex>,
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
        let weight = epsilon::epsilon(
            axial_index
                .into_iter()
                .chain(slots.iter().map(Atom::as_view)),
        ) / factorial;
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
    ) -> Option<Atom> {
        if !word.is_four_dimensional() {
            return None;
        }
        // Matrix words are multilinear. Resolve a sum in one matrix slot
        // before reading its Lorentz dimension or identifying its insertion.
        // Spectator scalar expressions outside that slot stay factored.
        if let Some((position, sum)) =
            factors
                .iter()
                .enumerate()
                .find_map(|(i, factor)| match factor {
                    AtomView::Add(sum) => Some((i, *sum)),
                    _ => None,
                })
        {
            return Some(Atom::add_many(sum.iter().map(|term| {
                let letters = factors.iter().enumerate().map(|(i, factor)| {
                    if i == position {
                        term.to_owned()
                    } else {
                        factor.to_owned()
                    }
                });
                word.build(letters.collect())
            })));
        }
        let mut dimension = None;
        let mut insertion = None;
        for (position, &factor) in factors.iter().enumerate() {
            if let AtomView::Fun(matrix) = factor
                && let Some((DiracWord::Chain(start, end), next, external)) = Self::marker(matrix)
            {
                if !simplify::has_forward_chain_endpoints(start, end)
                    || dimension
                        .replace(next)
                        .is_some_and(|previous| previous != next)
                {
                    return None;
                }
                insertion.get_or_insert((position, None, external));
                continue;
            }
            let next = match DiracFactor::parse(factor) {
                DiracFactor::Gamma { dimension, .. } => Dimension::try_from(dimension?).ok()?,
                DiracFactor::Gamma0(_) => Dimension::Concrete(4),
                DiracFactor::Gamma5(_) => {
                    insertion.get_or_insert((position, None, None));
                    continue;
                }
                DiracFactor::ProjectorPlus(_) => {
                    insertion.get_or_insert((position, Some(1), None));
                    continue;
                }
                DiracFactor::ProjectorMinus(_) => {
                    insertion.get_or_insert((position, Some(-1), None));
                    continue;
                }
                _ => return None,
            };
            if dimension
                .replace(next)
                .is_some_and(|previous| previous != next)
            {
                return None;
            }
        }
        let (position, projector_sign, external) = insertion?;
        let (weight, grades) = Self::insertion(dimension?, external, dummies);
        let before = &factors[..position];
        let after = &factors[position + 1..];
        let axial = weight
            * word.build(
                before
                    .iter()
                    .map(AtomView::to_owned)
                    .chain(grades)
                    .chain(after.iter().map(AtomView::to_owned))
                    .collect(),
            );
        Some(if let Some(sign) = projector_sign {
            let ordinary = word.build(before.iter().chain(after).map(AtomView::to_owned).collect());
            (ordinary + Atom::num(sign) * axial) / 2
        } else {
            axial
        })
    }
}

#[cfg(test)]
mod tests;
