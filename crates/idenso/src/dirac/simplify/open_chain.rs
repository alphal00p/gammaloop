//! Pure-gamma open chains reduce all their repeated letters in one pass.
//!
//! The stepwise chain rules apply one identity per scheduler pass: an adjacent
//! contraction, a four-dimensional Chisholm identity, or one Clifford swap.
//! Every pass rebuilds the chain atom, contracts the selected domain and
//! re-enters the scheduler. This kernel replays the same rules, in the same
//! order and with the same pair choices, on words of integer letters. Distinct
//! subwords are memoized up to [`REDUCED_WORD_LIMIT`] entries per chain, and
//! equal surviving words combine their dimension polynomials before any atom
//! is built. Each chain thus reduces independently to its own single-chain
//! stepwise fixed point.
//!
//! A product of chains coupled by summed indices need not reach the stepwise
//! fixed point of the product. Lockstep passes can contract a metric generated
//! in one chain into another before that chain finishes, and so change its next
//! repeated pair. Under [`GammaChainOrdering::RepeatedPairs`] the two routes can
//! then order the surviving letters differently, in any dimension. Both results
//! are Clifford-equivalent, and either one can have fewer terms.
//!
//! Letters are compared only for equality and, in canonical ordering, by the
//! atom order of their Lorentz arguments. No atom or dummy index outlives the
//! chain that supplied it.

use std::collections::HashMap;
use std::rc::Rc;

use spenso::chain;
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG as T;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::slot::{SlotMatch, SlotMatcher};
use symbolica::atom::{Atom, AtomCore, AtomView};

use crate::CookSettings;
use crate::dirac::simplify::{self, DiracFactor, GammaChainOrdering, MINKOWSKI_SYMBOL};

/// Reduced subwords retained per chain. Longer reductions still complete
/// within the work budget; they only stop sharing further subwords.
const REDUCED_WORD_LIMIT: usize = 4096;

/// Longest admitted word. Realistic Dirac chains are far shorter; longer
/// words, such as long runs of one repeated slash, stay stepwise.
const MAX_WORD_LENGTH: usize = 64;

/// Deepest chain of identities followed from the admitted word. Each identity
/// recurses once, so this bounds the stack the reduction uses.
const MAX_REDUCTION_DEPTH: usize = 256;

/// Distinct words reduced per chain. Words whose identities branch beyond
/// this, such as long reverse-ordered canonical chains, stay stepwise.
const MAX_REDUCTION_STEPS: usize = 8192;

/// Surviving terms of one reduced word.
const MAX_SUM_TERMS: usize = 4096;

/// Outcome of offering an open chain to the kernel.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) enum ChainReduction {
    /// The chain holds a factor or letter outside the kernel's domain; the
    /// stepwise rules own it.
    Unsupported,
    /// No chain identity applies to the word.
    Irreducible,
    /// The complete reduction of the chain.
    Reduced(Atom),
}

/// Reduce every repeated letter of an open chain of ordinary gammas.
///
/// Admitted chains contain only forward gammas sharing one visible Lorentz
/// dimension. Their arguments are resolved abstract Minkowski slots, occurring
/// once (free) or twice (summed), or callback-free compact rank-one vectors, which
/// may repeat. Every other chain is [`ChainReduction::Unsupported`], including
/// one whose integer coefficients would overflow or whose reduction exceeds
/// the kernel's length, depth, work or term bounds.
pub(super) fn reduce(
    start: AtomView<'_>,
    end: AtomView<'_>,
    factors: &[DiracFactor<'_>],
    ordering: GammaChainOrdering,
) -> ChainReduction {
    let Some(chain) = OpenChain::admit(start, end, factors) else {
        return ChainReduction::Unsupported;
    };
    let Some(mut reducer) = WordReducer::new(&chain, ordering) else {
        return ChainReduction::Unsupported;
    };
    if reducer.successors(&chain.word).is_none() {
        return ChainReduction::Irreducible;
    }
    match reducer.reduce(&chain.word, 0) {
        Ok(sum) => ChainReduction::Reduced(chain.build(&sum, reducer.dimension.as_ref())),
        Err(OutOfBounds) => ChainReduction::Unsupported,
    }
}

/// A distinct Lorentz argument of the chain.
#[derive(Debug, Clone, Copy)]
struct Letter<'a> {
    /// The first gamma factor carrying this argument, reused verbatim.
    factor: AtomView<'a>,
    /// The Lorentz argument: an abstract slot or a compact vector.
    index: AtomView<'a>,
    /// An abstract slot occurring twice: an Einstein-summed dummy.
    summed: bool,
}

/// An admitted chain as a word of integer letters.
#[derive(Debug, Clone)]
struct OpenChain<'a> {
    start: AtomView<'a>,
    end: AtomView<'a>,
    letters: Vec<Letter<'a>>,
    word: Vec<u8>,
    /// The visible Lorentz dimension shared by every gamma.
    dimension: AtomView<'a>,
}

impl<'a> OpenChain<'a> {
    fn admit(start: AtomView<'a>, end: AtomView<'a>, factors: &[DiracFactor<'a>]) -> Option<Self> {
        if factors.len() > MAX_WORD_LENGTH {
            return None;
        }
        let mut dimension = None;
        let mut letters: Vec<Letter<'a>> = Vec::new();
        let mut occurrences: Vec<usize> = Vec::new();
        let mut word = Vec::with_capacity(factors.len());
        for &factor in factors {
            let DiracFactor::Gamma {
                factor,
                mink_index,
                dimension: Some(factor_dimension),
            } = factor
            else {
                return None;
            };
            if *dimension.get_or_insert(factor_dimension) != factor_dimension {
                return None;
            }
            let letter = match letters.iter().position(|letter| letter.index == mink_index) {
                Some(letter) => letter,
                None => {
                    letters.push(Letter {
                        factor,
                        index: mink_index,
                        summed: false,
                    });
                    occurrences.push(0);
                    letters.len() - 1
                }
            };
            occurrences[letter] += 1;
            word.push(u8::try_from(letter).ok()?);
        }
        let mut slots = SlotMatcher::default();
        for (letter, occurrences) in letters.iter_mut().zip(occurrences) {
            if simplify::is_minkowski_slot(letter.index) {
                // Unresolved ports are occurrence-local axes, not summed labels.
                let abstract_slot = matches!(slots.classify(letter.index),
                    SlotMatch::Explicit(slot) if !slot.is_concrete_index()
                        && !Self::is_open_index(slot.index()));
                // More than two occurrences do not define an Einstein sum.
                if !abstract_slot || occurrences > 2 {
                    return None;
                }
                letter.summed = occurrences == 2;
            } else if !Self::admits_vector(&mut slots, letter.index) {
                return None;
            }
        }
        Some(Self {
            start,
            end,
            letters,
            word,
            dimension: dimension?,
        })
    }

    /// Whether `index` is a bare, scoped, or reversibly cooked
    /// [`AbstractIndex::Open`] port, or fails cooked-payload inspection.
    fn is_open_index(index: AtomView<'_>) -> bool {
        let Ok(label) = AbstractIndex::try_from(index) else {
            return false;
        };
        !matches!(CookSettings::index_has_open_port(label), Ok(false))
    }

    /// Compact vectors repeat and enter metrics as opaque arguments; the
    /// stepwise rules treat them identically. Callback symbols could observe
    /// the intermediate words those rules publish, so they stay stepwise.
    fn admits_vector(slots: &mut SlotMatcher, index: AtomView<'_>) -> bool {
        let AtomView::Fun(vector) = index else {
            return false;
        };
        let symbol = vector.get_symbol();
        symbol.has_tag(&T.rank1)
            && symbol.get_normalization_function().is_none()
            && symbol.get_evaluation_info().is_none()
            && slots
                .vector_argument(vector)
                .and_then(|argument| slots.compact_representation(argument))
                .is_some_and(|representation| {
                    representation.head() == *MINKOWSKI_SYMBOL && representation.is_base()
                })
    }

    /// Build the reduced sum with expanded dimension polynomials, in the form
    /// of the stepwise fixed point. An empty word is the spinor identity.
    fn build(&self, sum: &WordSum, dimension: Option<&Atom>) -> Atom {
        Atom::sum(sum.iter().flat_map(|(term, polynomial)| {
            let word = if term.word.is_empty() {
                ETS.metric_literal(self.start, self.end)
            } else {
                chain!(self.start, self.end; term.word.iter().map(|&letter| {
                    self.letters[usize::from(letter)].factor.to_owned()
                }))
            };
            let tensor = Atom::product(term.metrics.iter().map(|&[left, right]| {
                ETS.metric_literal(
                    self.letters[usize::from(left)].index,
                    self.letters[usize::from(right)].index,
                )
            })) * word;
            polynomial
                .0
                .iter()
                .enumerate()
                .filter(|&(_, &coefficient)| coefficient != 0)
                .map(move |(power, &coefficient)| {
                    let scalar = match (power, dimension) {
                        (0, _) => Atom::num(coefficient),
                        (power, Some(dimension)) => {
                            Atom::num(coefficient)
                                * dimension.pow(Atom::num(
                                    i64::try_from(power).expect("powers are bounded by the word"),
                                ))
                        }
                        (_, None) => unreachable!("only summed letters introduce the dimension"),
                    };
                    scalar * &tensor
                })
                .collect::<Vec<_>>()
        }))
    }
}

/// The reduction left the kernel's bounds: an integer coefficient left the
/// 128-bit range, or the reduction exceeded its depth, work or term budget.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct OutOfBounds;

/// Integer polynomial in the summed Lorentz dimension, lowest power first,
/// without trailing zeros. A numeric dimension folds into the constant.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct DimensionPolynomial(Vec<i128>);

impl DimensionPolynomial {
    fn one() -> Self {
        Self(vec![1])
    }

    fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    /// Add `coefficient * D^power * other`.
    fn add_scaled(
        &mut self,
        other: &Self,
        coefficient: i128,
        power: u32,
        numeric_dimension: Option<i128>,
    ) -> Result<(), OutOfBounds> {
        let (coefficient, power) = match numeric_dimension {
            Some(dimension) => (
                dimension
                    .checked_pow(power)
                    .and_then(|scale| coefficient.checked_mul(scale))
                    .ok_or(OutOfBounds)?,
                0,
            ),
            None => (coefficient, power as usize),
        };
        if self.0.len() < other.0.len() + power {
            self.0.resize(other.0.len() + power, 0);
        }
        for (target, &value) in self.0[power..].iter_mut().zip(&other.0) {
            *target = value
                .checked_mul(coefficient)
                .and_then(|value| target.checked_add(value))
                .ok_or(OutOfBounds)?;
        }
        while self.0.last() == Some(&0) {
            self.0.pop();
        }
        Ok(())
    }
}

/// A surviving word with its scalar metrics between unsummed letters.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct ReducedTerm {
    word: Vec<u8>,
    /// Sorted letter pairs, each sorted.
    metrics: Vec<[u8; 2]>,
}

type WordSum = HashMap<ReducedTerm, DimensionPolynomial>;

/// One term produced by a single chain identity.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Successor {
    word: Vec<u8>,
    coefficient: i128,
    dimension_power: u32,
    /// A metric between unsummed letters left outside the word.
    metric: Option<[u8; 2]>,
}

/// The stepwise rules on integer words, memoized per chain.
#[derive(Debug, Clone)]
struct WordReducer {
    summed: Vec<bool>,
    /// Atom order of the letters' Lorentz arguments, for canonical ordering.
    ranks: Vec<usize>,
    ordering: GammaChainOrdering,
    four_dimensional: bool,
    /// The trace of a summed metric, when the chain has summed letters.
    dimension: Option<Atom>,
    numeric_dimension: Option<i128>,
    reduced: HashMap<Vec<u8>, Rc<WordSum>>,
    /// Words reduced so far, bounded by [`MAX_REDUCTION_STEPS`].
    steps: usize,
}

impl WordReducer {
    fn new(chain: &OpenChain<'_>, ordering: GammaChainOrdering) -> Option<Self> {
        // The stepwise contraction emits the metric trace of each summed
        // slot. Every slot shares the chain's dimension, so one trace serves
        // all of them; a trace that is not one shared value stays stepwise.
        let mut dimension = None;
        for letter in chain.letters.iter().filter(|letter| letter.summed) {
            let trace = ETS.metric_literal(letter.index, letter.index);
            if *dimension.get_or_insert_with(|| trace.clone()) != trace {
                return None;
            }
        }
        let numeric_dimension = dimension
            .as_ref()
            .and_then(|dimension| i64::try_from(dimension.as_view()).ok())
            .map(i128::from);
        let four_dimensional = simplify::is_physical_dimension(chain.dimension);
        if four_dimensional && dimension.is_some() && numeric_dimension != Some(4) {
            return None;
        }
        let ranks = match ordering {
            GammaChainOrdering::RepeatedPairs => Vec::new(),
            GammaChainOrdering::Canonical => {
                let mut order: Vec<_> = (0..chain.letters.len()).collect();
                order.sort_by_key(|&letter| chain.letters[letter].index);
                let mut ranks = vec![0; order.len()];
                for (rank, letter) in order.into_iter().enumerate() {
                    ranks[letter] = rank;
                }
                ranks
            }
        };
        Some(Self {
            summed: chain.letters.iter().map(|letter| letter.summed).collect(),
            ranks,
            ordering,
            four_dimensional,
            dimension,
            numeric_dimension,
            reduced: HashMap::new(),
            steps: 0,
        })
    }

    /// Reduce `word`, reached through `depth` identities from the chain.
    fn reduce(&mut self, word: &[u8], depth: usize) -> Result<Rc<WordSum>, OutOfBounds> {
        if let Some(sum) = self.reduced.get(word) {
            return Ok(Rc::clone(sum));
        }
        self.steps += 1;
        if depth > MAX_REDUCTION_DEPTH || self.steps > MAX_REDUCTION_STEPS {
            return Err(OutOfBounds);
        }
        let mut sum = WordSum::new();
        match self.successors(word) {
            None => {
                sum.insert(
                    ReducedTerm {
                        word: word.to_vec(),
                        metrics: Vec::new(),
                    },
                    DimensionPolynomial::one(),
                );
            }
            Some(successors) => {
                for successor in successors {
                    let reduced = self.reduce(&successor.word, depth + 1)?;
                    for (term, polynomial) in reduced.iter() {
                        let mut term = term.clone();
                        if let Some(metric) = successor.metric {
                            let position = term.metrics.partition_point(|known| *known < metric);
                            term.metrics.insert(position, metric);
                        }
                        let target = sum.entry(term).or_default();
                        target.add_scaled(
                            polynomial,
                            successor.coefficient,
                            successor.dimension_power,
                            self.numeric_dimension,
                        )?;
                    }
                }
                sum.retain(|_, polynomial| !polynomial.is_zero());
                if sum.len() > MAX_SUM_TERMS {
                    return Err(OutOfBounds);
                }
            }
        }
        let sum = Rc::new(sum);
        if self.reduced.len() < REDUCED_WORD_LIMIT {
            self.reduced.insert(word.to_vec(), Rc::clone(&sum));
        }
        Ok(sum)
    }

    /// The terms of the identity the stepwise rules apply to `word`, in their
    /// order: an adjacent repeated letter, a four-dimensional Chisholm
    /// identity, then the configured gamma ordering.
    fn successors(&self, word: &[u8]) -> Option<Vec<Successor>> {
        if let Some(left) = word.windows(2).position(|pair| pair[0] == pair[1]) {
            let letter = word[left];
            let rest = Self::splice(word, left, left + 1, []);
            // gamma(mu) gamma(mu) -> D for a summed slot, p/ p/ -> p.p.
            return Some(vec![if self.summed[usize::from(letter)] {
                Successor {
                    word: rest,
                    coefficient: 1,
                    dimension_power: 1,
                    metric: None,
                }
            } else {
                Successor {
                    word: rest,
                    coefficient: 1,
                    dimension_power: 0,
                    metric: Some([letter, letter]),
                }
            }]);
        }
        if self.four_dimensional
            && let Some((left, right)) =
                Self::shortest_pair(word, |letter| self.summed[usize::from(letter)])
        {
            return Some(self.chisholm(word, left, right));
        }
        match self.ordering {
            GammaChainOrdering::RepeatedPairs => {
                // Move the right letter of the closest repeated pair one step
                // towards its mate.
                let (_, right) = Self::shortest_pair(word, |_| true)?;
                Some(self.anticommute(word, right - 1))
            }
            GammaChainOrdering::Canonical => {
                let swap = word.windows(2).position(|pair| {
                    self.ranks[usize::from(pair[0])] > self.ranks[usize::from(pair[1])]
                })?;
                Some(self.anticommute(word, swap))
            }
        }
    }

    /// The first pair of equal admitted letters with the fewest letters
    /// between them.
    fn shortest_pair(word: &[u8], admit: impl Fn(u8) -> bool) -> Option<(usize, usize)> {
        let mut best: Option<(usize, usize)> = None;
        for (left, &letter) in word.iter().enumerate() {
            if !admit(letter) {
                continue;
            }
            // Later mates of this letter are farther away.
            let Some(offset) = word[left + 1..].iter().position(|&mate| mate == letter) else {
                continue;
            };
            let right = left + 1 + offset;
            if best.is_none_or(|(best_left, best_right)| right - left < best_right - best_left) {
                best = Some((left, right));
            }
        }
        best
    }

    /// The four-dimensional Chisholm identities for `gamma(mu) S gamma(mu)`,
    /// where `S` has length `m >= 1`: `4 g(a,b)` for `m = 2`, `-2 S^rev` for
    /// odd `m`, and `2 (S'^rev s + s S')` for even `m >= 4` with `S = S' s`.
    fn chisholm(&self, word: &[u8], left: usize, right: usize) -> Vec<Successor> {
        let interior = &word[left + 1..right];
        let term = |middle: Vec<u8>, coefficient| Successor {
            word: Self::splice(word, left, right, middle),
            coefficient,
            dimension_power: 0,
            metric: None,
        };
        match interior.len() {
            2 => {
                let mut rest = Self::splice(word, left, right, []);
                let metric = self.absorb_metric([interior[0], interior[1]], &mut rest);
                vec![Successor {
                    word: rest,
                    coefficient: 4,
                    dimension_power: 0,
                    metric,
                }]
            }
            length if length % 2 == 1 => vec![term(interior.iter().rev().copied().collect(), -2)],
            _ => {
                let (&last, rest) = interior
                    .split_last()
                    .expect("adjacent pairs contract before a Chisholm identity");
                vec![
                    term(rest.iter().rev().copied().chain([last]).collect(), 2),
                    term([last].into_iter().chain(rest.iter().copied()).collect(), 2),
                ]
            }
        }
    }

    /// `gamma(a) gamma(b) -> 2 g(a,b) - gamma(b) gamma(a)` at `position`.
    fn anticommute(&self, word: &[u8], position: usize) -> Vec<Successor> {
        let mut rest = Self::splice(word, position, position + 1, []);
        let metric = self.absorb_metric([word[position], word[position + 1]], &mut rest);
        let mut swapped = word.to_vec();
        swapped.swap(position, position + 1);
        vec![
            Successor {
                word: rest,
                coefficient: 2,
                dimension_power: 0,
                metric,
            },
            Successor {
                word: swapped,
                coefficient: -1,
                dimension_power: 0,
                metric: None,
            },
        ]
    }

    /// Contract a generated metric into the remaining word, as the stepwise
    /// rules do before their next identity: a summed letter's surviving mate
    /// takes the other argument. Only metrics between unsummed letters remain.
    fn absorb_metric(&self, [first, second]: [u8; 2], word: &mut [u8]) -> Option<[u8; 2]> {
        for (contracted, other) in [(first, second), (second, first)] {
            if self.summed[usize::from(contracted)]
                && let Some(mate) = word.iter_mut().find(|letter| **letter == contracted)
            {
                *mate = other;
                return None;
            }
        }
        Some([first.min(second), first.max(second)])
    }

    /// Replace `word[left..=right]` by `middle`.
    fn splice(
        word: &[u8],
        left: usize,
        right: usize,
        middle: impl IntoIterator<Item = u8>,
    ) -> Vec<u8> {
        let mut spliced = Vec::with_capacity(word.len());
        spliced.extend_from_slice(&word[..left]);
        spliced.extend(middle);
        spliced.extend_from_slice(&word[right + 1..]);
        spliced
    }
}
