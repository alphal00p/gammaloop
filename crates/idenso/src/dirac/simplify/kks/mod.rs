//! The ordered trace functional of Körner, Kreimer and Schilcher.

use super::trace_kernel::{self, TraceOutput};
use super::{self as simplify, DiracFactor};
use crate::epsilon::EpsilonConvention;
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::structure::dimension::Dimension;
use spenso::structure::representation::{Minkowski, RepName};
use spenso::structure::slot::{SlotMatch, SlotMatcher};
use std::array;
use symbolica::atom::{Atom, AtomView, FunctionBuilder};
use thiserror::Error;

/// A malformed ordered fermion word passed to [`KksTrace::evaluate`].
#[derive(Debug, Error)]
pub enum KksTraceError {
    /// The argument must be the compact four-component spin representation.
    #[error("KKS requires the compact bis(4) representation")]
    SpinRepresentation,
    /// The first matrix must belong to this word (zero for an empty word).
    #[error("KKS reading point {point} is outside a word of length {length}")]
    ReadingPoint { point: usize, length: usize },
    /// The ordered evaluator accepts gamma matrices, gamma five, and chiral projectors.
    #[error("unsupported KKS matrix or Lorentz argument at factor {0}")]
    Matrix(usize),
    /// The physical axes embed into one common dimension.
    #[error("KKS requires four physical axes and at most one additional Lorentz dimension")]
    Dimension,
    /// A repeated abstract Lorentz index must occur exactly twice.
    #[error("KKS word repeats a Lorentz slot more than twice at factor {0}")]
    Multiplicity(usize),
}

/// An explicitly read closed fermion line, before cyclic trace construction.
/// See [`Self::evaluate`] for a worked example.
pub struct KksTrace;

impl KksTrace {
    /// Evaluate a word starting at the zero-based `reading_point`, following
    /// the supplied orientation. The empty word uses reading point zero.
    /// Supply forward chain-local gamma, gamma-zero, gamma-five and projector
    /// factors; a gamma can carry an abstract Minkowski slot, a compact vector,
    /// or a fixed basis vector. The spin representation is `bis(4)`.
    ///
    /// The graph caller supplies an admissible cut outside the appropriate
    /// UV subgraphs and combines readings when its prescription requires an
    /// average. This primitive computes one such reading. Kreimer's appendix A,
    /// eqs. (14–18), defines the surviving axial trace by its physical four-form.
    /// <https://arxiv.org/abs/hep-ph/9401354>
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::{KksTrace, KksTraceError};
    /// use idenso::{bis, gamma, gamma5};
    /// use spenso::structure::representation::{Minkowski, RepName};
    /// use symbolica::atom::Atom;
    /// use symbolica::symbol;
    ///
    /// let d = symbol!("kks_doc::d");
    /// let mu = Minkowski {}.new_rep(d).to_symbolic([Atom::var(symbol!("kks_doc::mu"))]);
    /// let word = [gamma5!(), gamma!(&mu), gamma5!(), gamma!(&mu)];
    /// let result = KksTrace::evaluate(bis!(4).as_view(), &word, 0)?;
    /// assert_eq!(result, -4 * Atom::var(d));
    /// # Ok::<(), KksTraceError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Reports an invalid reading point, spin space, matrix, Lorentz dimension
    /// or repeated index.
    pub fn evaluate(
        spin: AtomView<'_>,
        factors: &[Atom],
        reading_point: usize,
    ) -> Result<Atom, KksTraceError> {
        Self::evaluate_with_epsilon_convention(
            spin,
            factors,
            reading_point,
            EpsilonConvention::default(),
        )
    }

    /// Evaluate an ordered closed fermion line at `reading_point` using an
    /// explicit Minkowski [`EpsilonConvention`] for four-dimensional axial
    /// traces. Dimensionally continued axial traces project directly onto the
    /// four physical basis axes and are independent of the epsilon convention.
    ///
    /// # Errors
    ///
    /// Reports an invalid reading point, spin space, matrix, Lorentz dimension
    /// or repeated index.
    pub fn evaluate_with_epsilon_convention(
        spin: AtomView<'_>,
        factors: &[Atom],
        reading_point: usize,
        epsilon_convention: EpsilonConvention,
    ) -> Result<Atom, KksTraceError> {
        if !matches!(spin, AtomView::Fun(f) if f.get_nargs() == 1)
            || !simplify::has_four_dimensional_trace_rep(spin)
        {
            return Err(KksTraceError::SpinRepresentation);
        }
        if reading_point >= factors.len().max(1) {
            return Err(KksTraceError::ReadingPoint {
                point: reading_point,
                length: factors.len(),
            });
        }

        // The physical axes share the spelling of the physical factors, for
        // example `slice(d,0,4)`.
        let four = Atom::num(4);
        let physical = factors
            .iter()
            .filter_map(|factor| DiracFactor::parse(factor.as_view()).gamma_dimension())
            .find(|&dimension| simplify::is_physical_dimension(dimension))
            .unwrap_or(four.as_view());
        let time = PhysicalAxes::basis(physical, 0);
        let mut arguments = Vec::with_capacity(factors.len());
        let mut full = None;
        // The scalar and axial coefficients of this ordered word with all
        // gamma fives on its left. This also evaluates projector products
        // without branching into a separate trace for every projector.
        let (mut even, mut odd) = (Atom::one(), Atom::Zero);
        for (i, atom) in factors
            .iter()
            .enumerate()
            .skip(reading_point)
            .chain(factors.iter().enumerate().take(reading_point))
        {
            let factor = DiracFactor::parse(atom.as_view());
            let sign = if arguments.len().is_multiple_of(2) {
                1
            } else {
                -1
            };
            match factor {
                DiracFactor::Gamma { mink_index, .. } => {
                    let dimension =
                        Self::argument_dimension(mink_index).ok_or(KksTraceError::Matrix(i))?;
                    if dimension != physical {
                        if full.is_some_and(|existing| existing != dimension)
                            || simplify::is_physical_dimension(dimension)
                            || !Self::contains_physical_axes(dimension, physical)
                        {
                            return Err(KksTraceError::Dimension);
                        }
                        full = Some(dimension);
                    }
                    if simplify::is_minkowski_slot(mink_index)
                        && arguments
                            .iter()
                            .filter(|&&index| index == mink_index)
                            .count()
                            >= 2
                    {
                        return Err(KksTraceError::Multiplicity(i));
                    }
                    arguments.push(mink_index);
                }
                DiracFactor::Gamma0(_) => arguments.push(time.as_view()),
                DiracFactor::Gamma5(_) => (even, odd) = (odd * sign, even * sign),
                DiracFactor::ProjectorPlus(_) | DiracFactor::ProjectorMinus(_) => {
                    let sign = if matches!(factor, DiracFactor::ProjectorPlus(_)) {
                        sign
                    } else {
                        -sign
                    };
                    let projected = (even + odd * sign) / 2;
                    odd = &projected * sign;
                    even = projected;
                }
                _ => return Err(KksTraceError::Matrix(i)),
            }
        }
        if !arguments.len().is_multiple_of(2) {
            return Ok(Atom::Zero);
        }
        let axes = PhysicalAxes::new(physical, full.unwrap_or(physical));
        let ordinary = if even.is_zero() {
            even
        } else {
            even * axes.trace(&arguments)
        };
        if odd.is_zero() || arguments.len() < 4 {
            return Ok(ordinary);
        }
        let mut slots = SlotMatcher::default();
        let axial = if full.is_none()
            && arguments
                .iter()
                .all(|&arg| slots.fixed_basis_vector(arg).is_none())
            && let Some(result) =
                trace_kernel::evaluate(&arguments, true, TraceOutput::Factored, epsilon_convention)
        {
            // Keep ordinary four-dimensional epsilon tensors compact.
            result
        } else {
            // gamma5 = -i slash(e0) slash(e1) slash(e2) slash(e3) in +---.
            // Only here, after the anticommutations at the chosen reading
            // point, is the remaining projection an ordinary cyclic trace.
            let projected = axes
                .full
                .iter()
                .map(Atom::as_view)
                .chain(arguments.iter().copied())
                .collect::<Vec<_>>();
            -Atom::i() * axes.trace(&projected)
        };
        Ok(ordinary + odd * axial)
    }

    /// Whether the first four coordinates of `full` can be the physical axes.
    /// A physical slice must belong to `full`'s root; the literal dimension
    /// four embeds in every space with a time direction and no fewer than four
    /// coordinates. A symbolic dimension is assumed to be large enough.
    fn contains_physical_axes(full: AtomView<'_>, physical: AtomView<'_>) -> bool {
        let (Ok(full), Ok(physical)) = (Dimension::try_from(full), Dimension::try_from(physical))
        else {
            return false;
        };
        full.offset() == Dimension::Concrete(0)
            && !matches!(full.size(), Dimension::Concrete(size) if size < 4)
            && (!matches!(physical, Dimension::Slice(_)) || full.root() == physical.root())
    }

    fn argument_dimension(argument: AtomView<'_>) -> Option<AtomView<'_>> {
        let mut slots = SlotMatcher::default();
        let representation = match slots.classify(argument) {
            SlotMatch::Explicit(slot) if !slot.is_concrete_index() => slot.representation(),
            SlotMatch::Other => {
                if let Some((_, rep)) = slots.fixed_basis_vector(argument) {
                    rep
                } else {
                    let AtomView::Fun(vector) = argument else {
                        return None;
                    };
                    if vector.get_symbol() == ETS.delta
                        || !vector.get_symbol().has_tag(&SPENSO_TAG.rank1)
                    {
                        return None;
                    }
                    let port = slots.vector_argument(vector)?;
                    slots.compact_representation(port)?
                }
            }
            _ => return None,
        };
        (representation.head() == *simplify::MINKOWSKI_SYMBOL && representation.wrapper().is_none())
            .then(|| representation.dimension())
    }
}

struct PhysicalAxes {
    bar: [Atom; 4],
    full: [Atom; 4],
}

impl PhysicalAxes {
    fn new(physical: AtomView<'_>, full: AtomView<'_>) -> Self {
        Self {
            bar: array::from_fn(|i| Self::basis(physical, i)),
            full: array::from_fn(|i| Self::basis(full, i)),
        }
    }

    fn basis(dimension: AtomView<'_>, index: usize) -> Atom {
        let component = FunctionBuilder::new(AIND_SYMBOLS.cind)
            .add_arg(Atom::num(index))
            .finish();
        FunctionBuilder::new(ETS.delta)
            .add_arg(component)
            .add_arg(Minkowski {}.to_symbolic([dimension]))
            .finish()
    }

    fn metric(&self, left: AtomView<'_>, right: AtomView<'_>) -> Option<Atom> {
        let left_dimension = KksTrace::argument_dimension(left)?;
        let right_dimension = KksTrace::argument_dimension(right)?;
        if left_dimension == right_dimension {
            return Some(ETS.metric_literal(left, right));
        }
        let (physical, full) = if simplify::is_physical_dimension(left_dimension) {
            (left, right)
        } else {
            (right, left)
        };
        let mut matcher = SlotMatcher::default();
        if let Some((i, _)) = matcher.fixed_basis_vector(full) {
            return Some(
                self.bar
                    .get(i)
                    .map_or(Atom::Zero, |axis| ETS.metric_literal(physical, axis)),
            );
        }
        if let Some((i, _)) = matcher.fixed_basis_vector(physical) {
            return Some(ETS.metric_literal(full, &self.full[i]));
        }
        Some(Atom::add_many((0..4).map(|i| {
            let signature = if i == 0 { 1 } else { -1 };
            ETS.metric_literal(physical, &self.bar[i])
                * ETS.metric_literal(full, &self.full[i])
                * signature
        })))
    }

    fn trace(&self, word: &[AtomView<'_>]) -> Atom {
        // A summed barred slot cannot use a D-dimensional sandwich identity
        // across a full gamma. Resolve just that pair in the four physical
        // coordinates; summed full slots use the existing trace recurrence.
        if word.iter().any(|&arg| {
            !KksTrace::argument_dimension(arg).is_some_and(simplify::is_physical_dimension)
        }) && let Some((first, second)) = word
            .iter()
            .enumerate()
            .filter(|(_, arg)| {
                simplify::is_minkowski_slot(**arg)
                    && KksTrace::argument_dimension(**arg)
                        .is_some_and(simplify::is_physical_dimension)
            })
            .find_map(|(i, arg)| {
                word[i + 1..]
                    .iter()
                    .position(|other| arg == other)
                    .map(|j| (i, i + 1 + j))
            })
        {
            let mut reduced = word.to_vec();
            return Atom::add_many((0..4).map(|i| {
                reduced[first] = self.full[i].as_view();
                reduced[second] = self.full[i].as_view();
                self.trace(&reduced) * if i == 0 { 1 } else { -1 }
            }));
        }
        trace_kernel::evaluate_generic_with_metrics(
            word,
            Atom::num(4).as_view(),
            true,
            TraceOutput::Factored,
            None,
            |a, b| self.metric(a, b),
        )
        .expect("validated Minkowski arguments determine every KKS pairing")
    }
}

#[cfg(test)]
mod tests;
