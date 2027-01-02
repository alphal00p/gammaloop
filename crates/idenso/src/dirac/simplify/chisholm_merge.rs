//! Four-dimensional traces merge with the word they share a summed index with.
//!
//! In four dimensions an even trace `Tr(gamma^mu S)` of ordinary gammas only
//! sees the vector component of the odd word `S`, and so does
//! `S + S^rev`, where `S^rev` reverses `S`:
//! `Tr(gamma^mu S) gamma_mu = 2 (S + S^rev)`. Every other matrix multiplying
//! `gamma_mu` is a spectator, so
//!
//! - `Tr(gamma^mu S) Tr(gamma_mu T) = 2 Tr(S T) + 2 Tr(S^rev T)`, and
//! - `Tr(gamma^mu S) chain(L gamma_mu R) = 2 chain(L S R) + 2 chain(L S^rev R)`
//!   for any spinor matrices `L` and `R`.
//!
//! A palindromic `S`, such as a single gamma, gives one word with factor 4.
//! With one `gamma5`, `Tr(gamma5 gamma^mu S) gamma_mu = 2 (S - S^rev) gamma5`,
//! and the two anticommuting `gamma5` of a product of axial traces cancel:
//! `Tr(gamma5 gamma^mu S) Tr(gamma5 gamma_mu T) = 2 Tr(S^rev T) - 2 Tr(S T)`.
//!
//! Evaluating two coupled words separately multiplies their pairing
//! polynomials before contracting the shared indices. A merged word keeps
//! every other shared index as a summed pair, which the trace recurrence or
//! the open-chain kernel eliminates while reducing that one word.
//!
//! Merging preserves the four-dimensional value of a product, and the expanded
//! polynomial of a closed one while at most eight gammas remain. Ten vectors
//! in four dimensions satisfy polynomial relations between their scalar
//! products (Schouten identities), so a trace of ten gammas has several
//! equivalent polynomials. For ten distinct slashed vectors, a merged trace
//! expands to the complete 945-term pairing polynomial, as for that trace on
//! its own (whereas a merged ten-gamma trace retaining a free explicit Lorentz
//! index still takes the four-dimensional trace kernel). The separate
//! evaluation contracts the 693-term polynomial of the four-dimensional trace
//! kernel, which depends on where the kernel starts reading the cyclic word.

#[cfg(test)]
use std::cell::Cell;
use std::cmp::Reverse;
use std::collections::{BTreeMap, HashMap};

use itertools::Either;
use spenso::network::tags::SPENSO_TAG as T;
use spenso::shadowing;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::representation::LibraryRep;
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatch, SlotMatcher, SlotView};
use spenso::{chain, trace};
use symbolica::atom::{Atom, AtomCore, AtomView};

use crate::CookSettings;
use crate::dirac::simplify::{
    self, BISPINOR_SYMBOL, DiracFactor, DiracSimplifier, FOUR_DIM_CHISHOLM, MINKOWSKI_SYMBOL,
};

/// The most gammas a merged trace keeps once its shared pairs contract. Its
/// evaluation expands a pairing polynomial of that length, while the separate
/// evaluation contracts two shorter ones; beyond ten gammas the merge is the
/// slower of the two.
const MAX_MERGED_TRACE_LENGTH: usize = 10;

#[cfg(test)]
thread_local! {
    /// Pairs of words checked for admission on this thread, so tests can
    /// certify that words sharing no summed index are never paired.
    pub(super) static PAIR_CHECKS: Cell<usize> = const { Cell::new(0) };
    /// Whole-product occurrence checks performed for candidate shared indices
    /// on this thread, so tests can certify chain-only shared indices do not
    /// trigger product scans.
    pub(super) static SUMMED_CHECKS: Cell<usize> = const { Cell::new(0) };
}

/// The traces a merge may absorb into a coupled word.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(super) enum MergedTraces {
    /// Traces of ordinary gammas, merged with another such trace or with an
    /// open chain.
    Ordinary,
    /// Also traces holding one `gamma5`, merged with another such trace.
    OrdinaryAndAxial,
}

/// The words merged from two coupled words of a product, and its other
/// factors.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Merged {
    /// An integer combination of merged words, or zero.
    pub(super) words: Atom,
    pub(super) spectators: Atom,
}

/// Merge one pair of coupled words of `product`, keeping its other factors.
///
/// Only the top-level factors of a product are words: an unordered trace on
/// four-dimensional bispinors whose gammas share one physical Lorentz
/// dimension, with at most one `gamma5` when `traces` admits axial traces, or
/// an open chain between four-dimensional bispinors of such gammas, `gamma5`,
/// `gamma0` and chiral projectors. The Lorentz argument of every gamma of a
/// word [names one axis](names_one_axis). The merged index is an abstract
/// Lorentz slot carried by a gamma of each word. It occurs nowhere else in
/// the product in any spelling of its slot, and `bound_outside` rejects
/// indices that the enclosing tensor observes.
///
/// A product that holds an [external spinor](is_external_spinor) does not
/// merge. Contraction absorbs the spinors into the endpoints of their chain,
/// and no gamma rule reads the line between two of them, so the next pass is
/// the last to reduce it. That pass completes the chain only once every trace
/// is evaluated, which a merge leaves undone for the other traces.
///
/// A trace and a chain merge when they share at least two such indices or the
/// trace has two gammas: through one shared index, longer words would only
/// grow. A merged trace keeps at most [`MAX_MERGED_TRACE_LENGTH`] gammas
/// besides its shared pairs. Two axial traces then merge when they share at
/// least two indices, since separately they expand into products of
/// epsilons. Two ordinary traces merge only if the merged trace is no longer
/// than the longer of them: the separate trace polynomials contract faster
/// than a merged trace that grows, which a pair of six-gamma traces sharing
/// two indices already shows.
///
/// Only words that share a summed index form a pair. An index summed over two
/// words occurs in no other, so each shared index adds at most one pair, which
/// two traces check in both orders, and words that share none cost one pass
/// over their gammas.
///
/// Among admitted pairs, a merge giving fewer words comes first, then more
/// shared indices, a shorter merged word and the earlier product factors.
pub(super) fn merge(
    product: AtomView<'_>,
    traces: MergedTraces,
    bound_outside: impl Fn(&SummedSlot<'_>) -> bool,
) -> Option<Merged> {
    let AtomView::Mul(factors) = product else {
        return None;
    };
    let factors = factors.iter().collect::<Vec<_>>();
    // Every merge absorbs an admitted trace. Parse traces first so products
    // without an admitted trace neither parse chains nor enumerate pairs.
    let mut words = Vec::new();
    for (position, &factor) in factors.iter().enumerate() {
        if matches!(factor, AtomView::Fun(function) if function.get_symbol() == T.trace)
            && let Some(word) = Word::parse(factor, traces)
        {
            words.push((position, word));
        }
    }
    if words.is_empty() {
        return None;
    }
    let mut slots = SlotMatcher::default();
    if factors
        .iter()
        .any(|&factor| is_external_spinor(&mut slots, factor))
    {
        return None;
    }
    for (position, &factor) in factors.iter().enumerate() {
        if matches!(factor, AtomView::Fun(function) if function.get_symbol() == T.chain)
            && let Some(word) = Word::parse(factor, traces)
        {
            words.push((position, word));
        }
    }
    let summed = |index: AtomView<'_>| {
        #[cfg(test)]
        SUMMED_CHECKS.set(SUMMED_CHECKS.get() + 1);
        is_summed_slot(index)
            && SummedSlot::parse(index)
                .is_some_and(|slot| slot.occurrences(product) == 2 && !bound_outside(&slot))
    };
    let best = Word::coupled_pairs(&words, summed)
        .into_iter()
        .filter_map(|([trace, word], shared)| {
            let (trace_position, Word::Trace(trace)) = &words[trace] else {
                unreachable!("only traces merge into another word");
            };
            let (word_position, word) = &words[word];
            Merge::admit(trace, word, [*trace_position, *word_position], &shared)
        })
        .min_by_key(Merge::priority)?;
    Some(Merged {
        words: Atom::sum(
            best.terms()
                .into_iter()
                .map(|(coefficient, word)| Atom::num(coefficient) * word),
        ),
        spectators: Atom::product(
            factors
                .iter()
                .enumerate()
                .filter(|(position, _)| !best.factors.contains(position))
                .map(|(_, factor)| *factor),
        ),
    })
}

/// An abstract Lorentz slot that can be summed: an explicit index that is
/// neither a fixed component nor an encoded unresolved port.
fn is_summed_slot(index: AtomView<'_>) -> bool {
    simplify::is_minkowski_slot(index)
        && matches!(SlotMatcher::default().classify(index),
            SlotMatch::Explicit(slot) if !slot.is_concrete_index() && has_resolved_label(slot))
}

/// Whether `factor` is a rank-one tensor on an explicit bispinor slot.
fn is_external_spinor(slots: &mut SlotMatcher, factor: AtomView<'_>) -> bool {
    let AtomView::Fun(vector) = factor else {
        return false;
    };
    vector.get_symbol().has_tag(&T.rank1)
        && slots.vector_argument(vector).is_some_and(|port| {
            matches!(slots.classify(port), SlotMatch::Explicit(slot)
                if slot.representation().head() == *BISPINOR_SYMBOL)
        })
}

/// Whether the abstract label of `slot` is resolved: it parses, and is not a
/// bare, scoped, or reversibly cooked [`AbstractIndex::Open`] port. A label
/// whose cooked payload fails inspection is not resolved.
fn has_resolved_label(slot: SlotView<'_>) -> bool {
    AbstractIndex::try_from(slot.index())
        .is_ok_and(|label| matches!(CookSettings::index_has_open_port(label), Ok(false)))
}

/// Whether a gamma's Lorentz argument names one axis wherever its atom
/// recurs, so that equal letters of a word are equal matrices: an explicit
/// slot with a fixed component or a resolved label, a fixed basis vector, or
/// a vector slashing the gamma through its only slot, a compact Minkowski
/// representation. A bare representation such as `mink(4)`, and an encoded
/// unresolved port, are positional axes: equal atoms of them are independent.
fn names_one_axis(slots: &mut SlotMatcher, argument: AtomView<'_>) -> bool {
    match slots.classify(argument) {
        SlotMatch::Explicit(slot) => slot.is_concrete_index() || has_resolved_label(slot),
        SlotMatch::Opaque => false,
        SlotMatch::Other => {
            slots.fixed_basis_vector(argument).is_some()
                || matches!(argument, AtomView::Fun(vector)
                    if vector.get_symbol().has_tag(&T.rank1)
                        && slots
                            .vector_argument(vector)
                            .and_then(|port| slots.compact_representation(port))
                            .is_some_and(|representation| {
                                representation.head() == *MINKOWSKI_SYMBOL
                                    && representation.is_base()
                            })
                        && vector
                            .iter()
                            .take(vector.get_nargs() - 1)
                            .all(|metadata| !contains_slot(slots, metadata)))
        }
    }
}

/// Whether `expression` holds a representation, with or without an index,
/// at any depth.
fn contains_slot(slots: &mut SlotMatcher, expression: AtomView<'_>) -> bool {
    let mut found = false;
    expression.visitor(&mut |node| {
        found |= !matches!(slots.classify(node), SlotMatch::Other);
        !found
    });
    found
}

/// A candidate merged index with its parsed slot identity. Spenso reads
/// distinct atoms such as `h(7)` and `h(7, 0)` as one abstract index, so the
/// guards against other occurrences of the index compare slot identities.
#[derive(Debug, Clone)]
pub(super) struct SummedSlot<'a> {
    atom: AtomView<'a>,
    slot: Slot<LibraryRep, AbstractIndex>,
}

impl<'a> SummedSlot<'a> {
    /// The identity of an explicit slot, or `None` when `index` is not one.
    fn parse(index: AtomView<'a>) -> Option<Self> {
        let slot = SlotMatcher::default()
            .parse::<LibraryRep, AbstractIndex>(index)
            .ok()?;
        Some(Self { atom: index, slot })
    }

    pub(super) fn slot(&self) -> &Slot<LibraryRep, AbstractIndex> {
        &self.slot
    }

    /// Occurrences of this slot anywhere in `expression`: its own atom, or an
    /// explicit slot of the same abstract index on a matching representation.
    pub(super) fn occurrences(&self, expression: AtomView<'_>) -> usize {
        let mut slots = SlotMatcher::default();
        let mut count = 0;
        expression.visitor(&mut |node| {
            let occurs = node == self.atom
                || matches!(slots.classify(node), SlotMatch::Explicit(_))
                    && slots
                        .parse::<LibraryRep, AbstractIndex>(node)
                        .is_ok_and(|slot| {
                            slot.aind == self.slot.aind && slot.rep().matches(&self.slot.rep())
                        });
            count += usize::from(occurs);
            !occurs
        });
        count
    }
}

/// A factor of the product that can take part in a merge.
#[derive(Debug, Clone)]
enum Word<'a> {
    Trace(Trace<'a>),
    Chain(Chain<'a>),
}

/// A four-dimensional unordered trace of ordinary gammas, preceded by at
/// most one `gamma5`.
#[derive(Debug, Clone)]
struct Trace<'a> {
    representation: AtomView<'a>,
    /// The gammas in cyclic order, starting after the `gamma5` of an axial
    /// trace.
    gammas: Vec<AtomView<'a>>,
    /// The Lorentz argument of each gamma.
    indices: Vec<AtomView<'a>>,
    axial: bool,
}

/// An open chain between four-dimensional bispinors of gammas on one
/// physical four-space and the spinor matrices `gamma5`, `gamma0` and the
/// chiral projectors.
#[derive(Debug, Clone)]
struct Chain<'a> {
    start: AtomView<'a>,
    end: AtomView<'a>,
    factors: Vec<AtomView<'a>>,
    /// The Lorentz argument of each gamma, and none for another matrix.
    indices: Vec<Option<AtomView<'a>>>,
}

impl<'a> Word<'a> {
    /// Parse a word whose every gamma is a forward gamma on the physical
    /// four-space with a Lorentz argument that [names one axis](names_one_axis).
    fn parse(factor: AtomView<'a>, traces: MergedTraces) -> Option<Self> {
        let AtomView::Fun(function) = factor else {
            return None;
        };
        let mut slots = SlotMatcher::default();
        if function.get_symbol() == T.chain {
            let mut arguments = function.iter();
            let (start, end) = (arguments.next()?, arguments.next()?);
            let factors = arguments.collect::<Vec<_>>();
            if factors.is_empty() || !simplify::has_four_dimensional_spin_endpoints(start, end) {
                return None;
            }
            // The merged gamma carries an index of the trace, so the gammas of
            // the chain share the trace's four-space when they share one. The
            // other spinor matrices are spectators. The charge conjugation,
            // transposed gammas and opaque factors keep the chain identities.
            let mut dimension = None;
            let indices = factors
                .iter()
                .map(|&factor| match DiracFactor::parse(factor) {
                    gamma @ DiracFactor::Gamma { .. } => gamma
                        .gamma_mink_index(FOUR_DIM_CHISHOLM)
                        .filter(|&index| {
                            FOUR_DIM_CHISHOLM.merge_known_gamma_dimension(
                                &mut dimension,
                                gamma.gamma_dimension(),
                            ) && names_one_axis(&mut slots, index)
                        })
                        .map(Some),
                    DiracFactor::Gamma5(_)
                    | DiracFactor::Gamma0(_)
                    | DiracFactor::ProjectorPlus(_)
                    | DiracFactor::ProjectorMinus(_) => Some(None),
                    DiracFactor::ChargeConjugation(_) | DiracFactor::Other(_) => None,
                })
                .collect::<Option<Vec<_>>>()?;
            return Some(Self::Chain(Chain {
                start,
                end,
                factors,
                indices,
            }));
        }
        // An ordered trace keeps its reading point, which no other word has.
        if shadowing::is_ordered_trace(function) {
            return None;
        }
        let (representation, factors) = shadowing::trace_parts(function)?;
        if !simplify::has_four_dimensional_trace_rep(representation) {
            return None;
        }
        let mut factors = factors
            .into_iter()
            .map(DiracFactor::parse)
            .collect::<Vec<_>>();
        let axial = match factors.iter().position(|factor| factor.is_gamma5()) {
            Some(position) if traces == MergedTraces::OrdinaryAndAxial => {
                // Cyclicity moves the gamma5 to the front without a sign.
                factors = DiracSimplifier::cyclic_without_position(&factors, position);
                true
            }
            Some(_) => return None,
            None => false,
        };
        // Rejects a second gamma5 and every other non-gamma factor.
        let indices = DiracSimplifier::gamma_mink_index_sequence_for(FOUR_DIM_CHISHOLM, &factors)?;
        // Odd traces, and axial traces of fewer than four gammas, vanish.
        if indices.len() % 2 == 1 || indices.len() < if axial { 4 } else { 2 } {
            return None;
        }
        if !indices
            .iter()
            .all(|&index| names_one_axis(&mut slots, index))
        {
            return None;
        }
        Some(Self::Trace(Trace {
            representation,
            gammas: factors.into_iter().map(DiracFactor::as_view).collect(),
            indices,
            axial,
        }))
    }

    /// The Lorentz argument of each gamma, with the position of the gamma.
    fn indices(&self) -> impl Iterator<Item = (usize, AtomView<'a>)> {
        match self {
            Self::Trace(trace) => Either::Left(trace.indices.iter().copied().enumerate()),
            Self::Chain(chain) => Either::Right(
                chain
                    .indices
                    .iter()
                    .enumerate()
                    .filter_map(|(position, &index)| Some((position, index?))),
            ),
        }
    }

    /// Each trace and word of `words` that share `summed` indices carried by
    /// one gamma of each, as positions in `words`. The values are the
    /// positions of those gammas in the trace and the word, in trace order.
    /// Two traces pair in both orders.
    fn coupled_pairs(
        words: &[(usize, Self)],
        summed: impl Fn(AtomView<'_>) -> bool,
    ) -> BTreeMap<[usize; 2], Vec<[usize; 2]>> {
        let mut carriers = HashMap::<AtomView<'_>, Vec<[usize; 2]>>::new();
        for (word_index, (_, word)) in words.iter().enumerate() {
            for (position, index) in word.indices() {
                carriers
                    .entry(index)
                    .or_default()
                    .push([word_index, position]);
            }
        }
        // `summed` scans the whole product, so find the index in two distinct
        // words — at least one of which is a trace — first.
        carriers.retain(|&index, gammas| {
            matches!(
                gammas[..],
                [[first, _], [second, _]]
                    if first != second
                        && (matches!(words[first].1, Self::Trace(_))
                            || matches!(words[second].1, Self::Trace(_)))
            ) && summed(index)
        });
        let mut pairs = BTreeMap::<_, Vec<_>>::new();
        for (trace_index, (_, trace)) in words.iter().enumerate() {
            if !matches!(trace, Self::Trace(_)) {
                continue;
            }
            for (position, index) in trace.indices() {
                let partner = carriers
                    .get(&index)
                    .and_then(|gammas| gammas.iter().find(|[word, _]| *word != trace_index));
                if let Some(&[word_index, word_position]) = partner {
                    pairs
                        .entry([trace_index, word_index])
                        .or_default()
                        .push([position, word_position]);
                }
            }
        }
        pairs
    }
}

impl<'a> Trace<'a> {
    /// The odd word `S` and sign `s` with `self = s Tr([gamma5] gamma^mu S)`,
    /// where `gamma^mu` is the gamma at `position`.
    fn word_after(&self, position: usize) -> (Vec<AtomView<'a>>, i64) {
        let word = self.gammas[position + 1..]
            .iter()
            .chain(&self.gammas[..position])
            .copied()
            .collect();
        // Tr(gamma5 Y gamma^mu Z) = Tr(gamma^mu Z gamma5 Y): moving gamma5
        // through the gammas of Y gives (-1)^|Y| Tr(gamma5 gamma^mu Z Y).
        let sign = if self.axial && position % 2 == 1 {
            -1
        } else {
            1
        };
        (word, sign)
    }
}

/// A merge of a trace into another word through one shared index.
#[derive(Debug, Clone)]
struct Merge<'w, 'a> {
    trace: &'w Trace<'a>,
    word: &'w Word<'a>,
    /// Product positions of the trace and the word.
    factors: [usize; 2],
    /// Positions of the gammas carrying the merged index in the trace and
    /// the word.
    gammas: [usize; 2],
    /// Indices the trace and the word share.
    shared: usize,
}

impl<'w, 'a> Merge<'w, 'a> {
    /// The admitted merge of `trace` into `word` giving the fewest words,
    /// through the first such of the `shared` indices, each given by the
    /// positions of its gammas in the trace and the word.
    fn admit(
        trace: &'w Trace<'a>,
        word: &'w Word<'a>,
        factors: [usize; 2],
        shared: &[[usize; 2]],
    ) -> Option<Self> {
        #[cfg(test)]
        PAIR_CHECKS.set(PAIR_CHECKS.get() + 1);
        // Gammas of a merged trace once its other shared pairs contract.
        let merged_length =
            |other: &Trace<'_>| trace.gammas.len() + other.gammas.len() - 2 * shared.len();
        let admitted = match word {
            Word::Trace(other)
                if trace.representation != other.representation
                    || merged_length(other) > MAX_MERGED_TRACE_LENGTH =>
            {
                false
            }
            Word::Trace(other) if trace.axial && other.axial => shared.len() >= 2,
            Word::Trace(other) if !trace.axial && !other.axial => {
                merged_length(other) <= trace.gammas.len().max(other.gammas.len())
            }
            Word::Chain(_) if !trace.axial => shared.len() >= 2 || trace.gammas.len() == 2,
            Word::Trace(_) | Word::Chain(_) => false,
        };
        if !admitted {
            return None;
        }
        shared
            .iter()
            .map(|&gammas| Self {
                trace,
                word,
                factors,
                gammas,
                shared: shared.len(),
            })
            .min_by_key(Self::words)
    }

    /// The number of merged words: two, one for a palindromic word of the
    /// trace, or none when an axial pair cancels.
    fn words(&self) -> usize {
        let (word, _) = self.trace.word_after(self.gammas[0]);
        if !word.iter().eq(word.iter().rev()) {
            2
        } else if self.trace.axial {
            0
        } else {
            1
        }
    }

    /// The length of each merged word.
    fn length(&self) -> usize {
        self.trace.gammas.len() - 1
            + match self.word {
                Word::Trace(other) => other.gammas.len() - 1,
                Word::Chain(chain) => chain.factors.len() - 1,
            }
    }

    /// Fewer merged words first, then more shared indices, a shorter merged
    /// word and the earlier product factors.
    fn priority(&self) -> (usize, Reverse<usize>, usize, [usize; 2]) {
        (
            self.words(),
            Reverse(self.shared),
            self.length(),
            self.factors,
        )
    }

    /// The merged words with their integer coefficients.
    fn terms(&self) -> Vec<(i64, Atom)> {
        let [position, word_position] = self.gammas;
        let (s, sign) = self.trace.word_after(position);
        let reversed = s.iter().rev().copied().collect::<Vec<_>>();
        // Ordinary: 2 (S + S^rev). An axial pair gives 2 (S^rev - S) times
        // the signs moving each gamma5 next to its gamma_mu.
        let (forward, backward) = match self.word {
            Word::Trace(other) if other.axial => {
                let (_, other_sign) = other.word_after(word_position);
                (-2 * sign * other_sign, 2 * sign * other_sign)
            }
            Word::Trace(_) | Word::Chain(_) => (2, 2),
        };
        let build = |middle: &[AtomView<'_>]| match self.word {
            Word::Trace(other) => {
                let (t, _) = other.word_after(word_position);
                trace!(self.trace.representation; middle.iter().chain(&t).copied())
            }
            Word::Chain(chain) => chain!(chain.start, chain.end; chain.factors[..word_position]
                .iter()
                .chain(middle)
                .chain(&chain.factors[word_position + 1..])
                .copied()),
        };
        if s != reversed {
            vec![(forward, build(&s)), (backward, build(&reversed))]
        } else if forward + backward == 0 {
            Vec::new()
        } else {
            vec![(forward + backward, build(&s))]
        }
    }
}
