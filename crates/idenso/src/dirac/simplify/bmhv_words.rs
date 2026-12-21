//! Canonical words of the BMHV scheme.
//!
//! A word that needs the scheme is split, ordered and (for a trace)
//! factorised in the order documented in `crate::dirac::bmhv`; the
//! existing kernels then reduce the barred and hatted blocks, which no rule of
//! one space ever crosses.

use spenso::{
    network::{library::symbolic::ETS, parsing::ParseState, tags::SPENSO_TAG},
    shadowing,
    structure::abstract_index::{AIND_SYMBOLS, AbstractIndex},
};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder};

use super::chirality::Chirality;
use super::{
    DiracFactor, DiracWord, endpoint_factor, gamma_factor, has_four_dimensional_spin_endpoints,
    has_four_dimensional_trace_rep, is_minkowski_slot,
};
use crate::dirac::{AGS, BmhvSpaces, LorentzSpace, SplitLabels};

/// One matrix of a word.
#[derive(Debug, Clone, PartialEq)]
enum Letter {
    /// A gamma matrix: a Minkowski slot or a slashed rank-one vector of `space`.
    Gamma {
        space: LorentzSpace,
        argument: Atom,
    },
    /// The fixed-frame matrix `gamma0`, a barred matrix.
    Temporal,
    Chiral(Chirality),
}

impl Letter {
    fn space(&self) -> Option<LorentzSpace> {
        match self {
            Self::Gamma { space, .. } => Some(*space),
            Self::Temporal => Some(LorentzSpace::Bar),
            Self::Chiral(_) => None,
        }
    }

    fn is_chiral(&self) -> bool {
        matches!(self, Self::Chiral(_))
    }

    /// The Minkowski slot of a gamma matrix with an explicit index.
    fn slot(&self) -> Option<&Atom> {
        match self {
            Self::Gamma { argument, .. } if is_minkowski_slot(argument.as_view()) => Some(argument),
            _ => None,
        }
    }

    fn atom(&self) -> Atom {
        match self {
            Self::Gamma { argument, .. } => gamma_factor(argument.clone()),
            Self::Temporal => endpoint_factor(AGS.gamma0),
            Self::Chiral(chirality) => chirality.atom(),
        }
    }
}

/// Letter counts of a (partially split) BMHV trace word used to decide whether
/// any leaf of the barred-hatted split can survive [`BmhvSpaces::build`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct TraceCounts {
    bars: usize,
    hats: usize,
    free: usize,
    pairs: usize,
}

impl TraceCounts {
    fn of(letters: &[Letter]) -> Self {
        let mut counts = Self {
            bars: 0,
            hats: 0,
            free: 0,
            pairs: 0,
        };
        let mut paired = vec![false; letters.len()];
        for (position, letter) in letters.iter().enumerate() {
            match letter.space() {
                Some(LorentzSpace::Bar) => counts.bars += 1,
                Some(LorentzSpace::Hat) => counts.hats += 1,
                Some(LorentzSpace::Full) if !paired[position] => {
                    // The partner rule of `split_full`: another letter with
                    // the same full slot moves into the same subspace together.
                    let partner = letter.slot().and_then(|slot| {
                        letters
                            .iter()
                            .enumerate()
                            .position(|(other, l)| other != position && l.slot() == Some(slot))
                    });
                    if let Some(partner) = partner {
                        paired[partner] = true;
                        counts.pairs += 1;
                    } else {
                        counts.free += 1;
                    }
                }
                Some(LorentzSpace::Full) | None => {}
            }
        }
        counts
    }

    /// Updates the counts when one free full letter (`paired == false`) or one
    /// contracted full pair (`paired == true`) is placed into `space`.
    fn choose(mut self, space: LorentzSpace, paired: bool) -> Self {
        let delta = if paired {
            self.pairs -= 1;
            2
        } else {
            self.free -= 1;
            1
        };
        match space {
            LorentzSpace::Bar => self.bars += delta,
            LorentzSpace::Hat => self.hats += delta,
            LorentzSpace::Full => unreachable!("full letters split into Bar or Hat"),
        }
        self
    }

    /// Whether some leaf of the remaining split can survive
    /// [`BmhvSpaces::build`] as a trace: an even number of hatted letters, an
    /// even number of barred gammas and, for an axial trace, at least four
    /// barred gammas. `false` guarantees every leaf vanishes.
    fn feasible(self, axial: bool) -> bool {
        // Some `h <= free` free letters become hatted, with `hats + h` and
        // `bars + free - h` both even.
        if (self.bars + self.hats + self.free) % 2 == 1 || (self.free == 0 && self.hats % 2 == 1) {
            return false;
        }
        // The smallest such `h` leaves the most barred gammas.
        let fewest_hatted = self.hats % 2;
        !axial || self.bars + (self.free - fewest_hatted) + 2 * self.pairs >= 4
    }
}

/// `coefficient * tensors * word(letters)`.
#[derive(Debug, Clone)]
struct Term {
    coefficient: Atom,
    tensors: Atom,
    letters: Vec<Letter>,
}

impl BmhvSpaces {
    /// Every Dirac matrix in `4 + dh`, ahead of the algebra: a chain or trace node with a full
    /// matrix, in its canonical BMHV form (split, ordered, factorised), or
    /// `None` for any other node. The tensor-level pass of the scheme applies it
    /// before every scheduler round, because the scheduler's direct trace
    /// kernels evaluate a word of one space in that space's own dimension
    /// without reaching `normalize_word`, which for full matrices would
    /// be `d`. Splitting the open chains too means that no trace the scheduler
    /// closes from chains can carry a full matrix.
    pub(crate) fn split_full_word(
        &self,
        node: AtomView<'_>,
        labels: &SplitLabels<'_>,
        evaluate_traces: bool,
    ) -> Option<Atom> {
        let AtomView::Fun(function) = node else {
            return None;
        };
        let symbol = function.get_symbol();
        let (word, factors) = if symbol == SPENSO_TAG.chain {
            let mut arguments = function.iter();
            let (start, end) = (arguments.next()?, arguments.next()?);
            (DiracWord::Chain(start, end), arguments.collect::<Vec<_>>())
        } else if symbol == SPENSO_TAG.trace {
            if !evaluate_traces {
                return None;
            }
            let (rep, factors) = shadowing::trace_parts(function)?;
            let word = if shadowing::is_ordered_trace(function) {
                DiracWord::OrderedTrace(rep)
            } else {
                DiracWord::Trace(rep)
            };
            (word, factors)
        } else {
            return None;
        };
        let parsed: Vec<_> = factors
            .iter()
            .map(|factor| self.parse_factor(*factor))
            .collect();
        let full = parsed.iter().flatten().any(|letters| {
            letters
                .iter()
                .any(|(_, letter)| letter.space() == Some(LorentzSpace::Full))
        });
        if !full {
            return None;
        }
        if let DiracWord::Trace(rep) | DiracWord::OrderedTrace(rep) = word
            && has_four_dimensional_trace_rep(rep)
        {
            // A trace of full matrices alone (no weighted slash, no other
            // letter): the kernel in `4 + dh`, without the `2^n` split.
            let arguments: Option<Vec<_>> = parsed
                .iter()
                .map(|letters| match letters.as_deref()? {
                    [(coefficient, Letter::Gamma { space, argument })]
                        if *space == LorentzSpace::Full && coefficient.is_one() =>
                    {
                        Some(argument.as_view())
                    }
                    _ => None,
                })
                .collect();
            if let Some(arguments) = arguments
                && let Some(trace) = self.full_trace(&arguments, labels)
            {
                return Some(trace);
            }
        }
        self.canonical_word(word, &factors, labels)
    }

    /// Every Dirac matrix in `4 + dh`, for a gamma matrix outside a word: a full matrix with
    /// four-dimensional spinor slots, `gamma^mu = Π(mu, x) gammabar^x +
    /// Π(mu, y) gammahat^y` or `kslash = kbar-slash + khat-slash`, or `None`
    /// for any other factor. Separate matrices that the scheduler would join
    /// into a word (a trace written with explicit spinor indices) are split
    /// before it does, so the joined word carries no full matrix either. A
    /// closed cycle of separate full matrices alone never reaches this split:
    /// [`Self::full_cycles`] evaluates it first.
    pub(crate) fn split_full_gamma(
        &self,
        factor: AtomView<'_>,
        labels: &SplitLabels<'_>,
    ) -> Option<Atom> {
        let (start, end, argument) = self.full_gamma_parts(factor)?;
        let slot = self.slot_parts(argument).is_some();
        let gamma = |argument: Atom| {
            FunctionBuilder::new(AGS.gamma)
                .add_arg(start)
                .add_arg(end)
                .add_arg(argument)
                .finish()
        };
        let parts = [LorentzSpace::Bar, LorentzSpace::Hat].map(|space| {
            if slot {
                let sub = self.slot(space, labels.part(space, argument));
                Self::embedding(argument.to_owned(), sub.clone()) * gamma(sub)
            } else {
                self.vector_part(argument, space, || self.slot(space, labels.fresh()))
                    .map_or(Atom::Zero, |(projection, part)| projection * gamma(part))
            }
        });
        let [bar, hat] = parts;
        Some(bar + hat)
    }

    /// The spinor slots and the argument of a separate full gamma matrix with
    /// four-dimensional spinor slots and an abstract full index or a full
    /// slashed vector, or `None` for any other factor. A concrete component
    /// (`cind`/`find`) has no barred-hatted split here.
    fn full_gamma_parts<'a>(
        &self,
        factor: AtomView<'a>,
    ) -> Option<(AtomView<'a>, AtomView<'a>, AtomView<'a>)> {
        let AtomView::Fun(function) = factor else {
            return None;
        };
        if function.get_symbol() != AGS.gamma || function.get_nargs() != 3 {
            return None;
        }
        let mut arguments = function.iter();
        let (start, end, argument) = (arguments.next()?, arguments.next()?, arguments.next()?);
        if !has_four_dimensional_spin_endpoints(start, end) {
            return None;
        }
        let full = match self.slot_parts(argument) {
            Some((Some(LorentzSpace::Full), index)) => !matches!(index, AtomView::Fun(function)
                if [AIND_SYMBOLS.cind, AIND_SYMBOLS.find].contains(&function.get_symbol())),
            Some(_) => false,
            None => self.vector_space(argument) == Some(LorentzSpace::Full),
        };
        full.then_some((start, end, argument))
    }

    /// Every Dirac matrix in `4 + dh`, for the closed cycles of separate full matrices in one
    /// product (a fermion loop of full vertices and propagators written with
    /// explicit spinor indices): each cycle is replaced by its trace from
    /// [`Self::full_trace`], or `None` if the product has no such cycle. A
    /// cycle is a sequence of full matrices whose spinor slots join end to
    /// start and close, each spinor index occurring exactly twice in the
    /// product; any other matrix in the cycle (barred, hatted, `gamma5`, a
    /// projector) leaves it to the split.
    pub(crate) fn full_cycles(
        &self,
        factors: &[AtomView<'_>],
        labels: &SplitLabels<'_>,
    ) -> Option<Atom> {
        let gammas: Vec<_> = factors
            .iter()
            .enumerate()
            .filter_map(|(position, factor)| {
                self.full_gamma_parts(*factor)
                    .map(|(start, end, argument)| (position, start, end, argument))
            })
            .collect();
        if gammas.is_empty() {
            return None;
        }
        let occurrences = |needle: AtomView<'_>| {
            let mut count = 0;
            for factor in factors {
                factor.visitor(&mut |node| {
                    if node == needle {
                        count += 1;
                        false
                    } else {
                        true
                    }
                });
            }
            count
        };
        let mut used = vec![false; gammas.len()];
        let mut replaced = Vec::new();
        let mut traces = Atom::one();
        for first in 0..gammas.len() {
            if used[first] {
                continue;
            }
            let mut cycle = vec![first];
            let mut current = first;
            let closed = loop {
                let end = gammas[current].2;
                if occurrences(end) != 2 {
                    break false;
                }
                if end == gammas[first].1 {
                    break true;
                }
                let Some(next) = gammas
                    .iter()
                    .position(|gamma| gamma.1 == end)
                    .filter(|next| !cycle.contains(next) && !used[*next])
                else {
                    break false;
                };
                cycle.push(next);
                current = next;
            };
            if !closed {
                continue;
            }
            let arguments: Vec<_> = cycle.iter().map(|&at| gammas[at].3).collect();
            let Some(trace) = self.full_trace(&arguments, labels) else {
                continue;
            };
            for &at in &cycle {
                used[at] = true;
                replaced.push(gammas[at].0);
            }
            traces *= trace;
        }
        (!replaced.is_empty()).then(|| {
            factors
                .iter()
                .enumerate()
                .filter(|(position, _)| !replaced.contains(position))
                .fold(traces, |product, (_, factor)| product * *factor)
        })
    }

    /// Every Dirac matrix in `4 + dh`, for a trace of full matrices alone, given by their
    /// arguments (abstract full slots and full slashed vectors), without the
    /// `2^n` split: the dimension-generic trace kernel in the Dirac dimension
    /// `4 + dh`. A summed pair gives `4 + dh`; the pairing of two arguments is
    /// the metric of the Dirac space, `gbar + ghat`, written through the
    /// embeddings for a free full index (`Π(mu, x) Π(nu, x) +
    /// Π(mu, y) Π(nu, y)`) and as `kbar.pbar + khat.phat` for slashed
    /// vectors, which is what the split word gives term by term. `None` if a
    /// slot occurs more than twice.
    fn full_trace(&self, arguments: &[AtomView<'_>], labels: &SplitLabels<'_>) -> Option<Atom> {
        if arguments.iter().any(|argument| {
            arguments.iter().filter(|other| *other == argument).count() > 2
                && self.slot_parts(*argument).is_some()
        }) {
            return None;
        }
        let dirac_dimension = Atom::num(4) + Atom::var(self.hat());
        let unit = Atom::num(4);
        let part = |space: LorentzSpace, argument: AtomView<'_>, sub: &Atom| {
            if self.slot_parts(argument).is_some() {
                Some((
                    Self::embedding(argument.to_owned(), sub.clone()),
                    sub.clone(),
                ))
            } else {
                self.vector_part(argument, space, || sub.clone())
            }
        };
        let metric = |left: AtomView<'_>, right: AtomView<'_>| {
            if left == right && self.slot_parts(left).is_some() {
                return Some(dirac_dimension.clone());
            }
            Some(Atom::sum([LorentzSpace::Bar, LorentzSpace::Hat].map(
                |space| {
                    let slots = [left, right]
                        .into_iter()
                        .filter(|argument| self.slot_parts(*argument).is_some())
                        .collect::<Vec<_>>();
                    let sub = self.slot(space, labels.joining(space, &slots));
                    let (Some((left_embedding, left)), Some((right_embedding, right))) =
                        (part(space, left, &sub), part(space, right, &sub))
                    else {
                        return Atom::Zero;
                    };
                    if self.slot_parts(left.as_view()).is_some()
                        && self.slot_parts(right.as_view()).is_some()
                    {
                        // Two free full indices, or unresolved coordinates,
                        // meet through the subspace slot.
                        left_embedding * right_embedding
                    } else {
                        left_embedding * right_embedding * ETS.metric_literal(&left, &right)
                    }
                },
            )))
        };
        super::trace_kernel::evaluate_generic_with_metrics(
            arguments,
            unit.as_view(),
            true,
            super::trace_kernel::TraceOutput::Factored,
            None,
            metric,
        )
    }

    /// Rewrite a word into its canonical BMHV form, or `None` if the word does
    /// not need the scheme, contains a factor the scheme does not know (charge
    /// conjugation, transposed matrices, matrices of an unrelated dimension),
    /// or is already canonical. Every split takes a private label: the
    /// scheduler's word carries no free interface of its own.
    pub(super) fn normalize_word(
        &self,
        word: DiracWord<'_>,
        factors: &[AtomView<'_>],
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<Atom> {
        self.canonical_word(word, factors, &SplitLabels::private(dummies))
    }

    /// [`Self::normalize_word`] with the split labels of the enclosing scope.
    fn canonical_word(
        &self,
        word: DiracWord<'_>,
        factors: &[AtomView<'_>],
        labels: &SplitLabels<'_>,
    ) -> Option<Atom> {
        let four_dimensional_spin = match word {
            DiracWord::Chain(start, end) => has_four_dimensional_spin_endpoints(start, end),
            DiracWord::Trace(rep) | DiracWord::OrderedTrace(rep) => {
                has_four_dimensional_trace_rep(rep)
            }
        };
        if !four_dimensional_spin {
            return None;
        }
        let alternatives = factors
            .iter()
            .map(|factor| self.parse_factor(*factor))
            .collect::<Option<Vec<_>>>()?;
        let letters = alternatives.iter().flatten().map(|(_, letter)| letter);
        let mut spaces = Vec::new();
        let mut chiral = false;
        for letter in letters {
            match letter.space() {
                Some(space) if !spaces.contains(&space) => spaces.push(space),
                Some(_) => {}
                None => chiral = true,
            }
        }
        // Every Dirac matrix lives in the space of dimension
        // `4 + dh`, so a word with a full matrix is split even without a
        // chiral letter; words of barred or of hatted matrices alone keep the
        // algebra of their space (with a chiral letter, hatted ones need it).
        let needs_scheme = spaces.contains(&LorentzSpace::Full)
            || spaces.len() > 1
            || (chiral && spaces.contains(&LorentzSpace::Hat));
        if !needs_scheme {
            return None;
        }
        let distributed = alternatives.iter().any(|alternative| alternative.len() > 1);
        let mut terms = vec![Term {
            coefficient: Atom::one(),
            tensors: Atom::one(),
            letters: Vec::with_capacity(factors.len()),
        }];
        for alternative in &alternatives {
            terms = terms
                .into_iter()
                .flat_map(|term| {
                    alternative.iter().map(move |(coefficient, letter)| {
                        let mut letters = term.letters.clone();
                        letters.push(letter.clone());
                        Term {
                            coefficient: &term.coefficient * coefficient,
                            tensors: term.tensors.clone(),
                            letters,
                        }
                    })
                })
                .collect();
        }
        if terms
            .iter()
            .any(|term| !Self::has_valid_indices(&term.letters))
        {
            return None;
        }
        let trace = matches!(word, DiracWord::Trace(_) | DiracWord::OrderedTrace(_));
        let mut changed = distributed;
        let mut result = Atom::Zero;
        for term in terms {
            // A trace term whose split has no leaf that survives `build` is
            // dropped before the `2^n` barred-hatted split is materialised.
            let prune = trace.then(|| {
                (
                    TraceCounts::of(&term.letters),
                    Self::is_axial(&term.letters),
                )
            });
            if let Some((counts, axial)) = prune
                && !counts.feasible(axial)
            {
                changed = true;
                continue;
            }
            for split in self.split_full(term, labels, &mut changed, prune) {
                let Some(ordered) = Self::order(split, &mut changed) else {
                    changed = true;
                    continue;
                };
                result += Self::build(word, ordered);
            }
        }
        (changed || trace).then_some(result)
    }

    /// The letters of one factor, with coefficients when the factor is a sum of
    /// matrices (a weighted slash), or `None` for an unknown factor.
    fn parse_factor(&self, factor: AtomView<'_>) -> Option<Vec<(Atom, Letter)>> {
        let letter = match DiracFactor::parse(factor) {
            DiracFactor::Gamma {
                mink_index,
                dimension,
                ..
            } => {
                let space = self.space(dimension?)?;
                if is_minkowski_slot(mink_index) {
                    let (_, index) = self.slot_parts(mink_index)?;
                    let concrete = matches!(index, AtomView::Fun(function)
                        if [AIND_SYMBOLS.cind, AIND_SYMBOLS.find].contains(&function.get_symbol()));
                    if concrete && space != LorentzSpace::Bar {
                        return None;
                    }
                } else if self.vector_space(mink_index) != Some(space) {
                    return None;
                }
                Letter::Gamma {
                    space,
                    argument: mink_index.to_owned(),
                }
            }
            DiracFactor::Gamma5(_) => Letter::Chiral(Chirality::Gamma5),
            DiracFactor::ProjectorPlus(_) => Letter::Chiral(Chirality::Plus),
            DiracFactor::ProjectorMinus(_) => Letter::Chiral(Chirality::Minus),
            DiracFactor::Gamma0(_) => Letter::Temporal,
            DiracFactor::ChargeConjugation(_) => return None,
            DiracFactor::Other(view) => {
                return match view {
                    AtomView::Add(sum) => sum
                        .iter()
                        .map(|term| {
                            let mut letters = self.parse_factor(term)?;
                            (letters.len() == 1).then(|| letters.pop().unwrap())
                        })
                        .collect(),
                    AtomView::Mul(product) => {
                        let mut coefficient = Atom::one();
                        let mut letter = None;
                        for part in product {
                            if Self::is_scalar(part) {
                                coefficient *= part;
                            } else if letter.is_none() {
                                let mut letters = self.parse_factor(part)?;
                                if letters.len() != 1 {
                                    return None;
                                }
                                let (inner, parsed) = letters.pop().unwrap();
                                coefficient *= inner;
                                letter = Some(parsed);
                            } else {
                                return None;
                            }
                        }
                        Some(vec![(coefficient, letter?)])
                    }
                    _ => None,
                };
            }
        };
        Some(vec![(Atom::one(), letter)])
    }

    fn is_scalar(part: AtomView<'_>) -> bool {
        let mut scalar = true;
        part.visitor(&mut |node| {
            if let AtomView::Fun(function) = node
                && function.get_symbol().has_tag(&SPENSO_TAG.tensor)
            {
                scalar = false;
            }
            scalar
        });
        scalar
    }

    /// Each explicit slot occurs at most twice in a word.
    fn has_valid_indices(letters: &[Letter]) -> bool {
        letters.iter().filter_map(Letter::slot).all(|slot| {
            letters
                .iter()
                .filter(|letter| letter.slot() == Some(slot))
                .count()
                <= 2
        })
    }

    /// Whether the chiral letters of a word multiply to `gamma5` after
    /// [`Self::order`]: an odd number of `gamma5` and no projector (a
    /// projector never multiplies to `gamma5`). This is the axial trace of
    /// [`Self::build`].
    fn is_axial(letters: &[Letter]) -> bool {
        let mut count = 0usize;
        for letter in letters {
            match letter {
                Letter::Chiral(Chirality::Gamma5) => count += 1,
                Letter::Chiral(_) => return false,
                _ => {}
            }
        }
        count % 2 == 1
    }

    /// Step 1: split every full letter into its barred and hatted parts.
    /// With `prune` (a trace, `Some((counts, axial))`), any branch without a
    /// surviving leaf in [`Self::build`] is dropped before it is allocated or
    /// split further.
    fn split_full(
        &self,
        term: Term,
        labels: &SplitLabels<'_>,
        changed: &mut bool,
        prune: Option<(TraceCounts, bool)>,
    ) -> Vec<Term> {
        let Some(position) = term
            .letters
            .iter()
            .position(|letter| letter.space() == Some(LorentzSpace::Full))
        else {
            return vec![term];
        };
        *changed = true;
        let Letter::Gamma { argument, .. } = &term.letters[position] else {
            unreachable!("only gamma matrices are full");
        };
        let argument = argument.clone();
        let is_slot = self.slot_parts(argument.as_view()).is_some();
        let partner = is_slot
            .then(|| {
                term.letters.iter().enumerate().position(|(other, letter)| {
                    other != position && letter.slot() == Some(&argument)
                })
            })
            .flatten();
        let parts = [LorentzSpace::Bar, LorentzSpace::Hat].map(|space| {
            let next_prune =
                prune.map(|(counts, axial)| (counts.choose(space, partner.is_some()), axial));
            if let Some((counts, axial)) = next_prune
                && !counts.feasible(axial)
            {
                return None;
            }
            let fresh_slot = || self.slot(space, labels.fresh());
            let mut letters = term.letters.clone();
            let mut tensors = term.tensors.clone();
            if is_slot {
                if let Some(partner) = partner {
                    // Both ends move into the same subspace. Their former
                    // label may already bind an independent subspace pair.
                    let sub = fresh_slot();
                    for at in [position, partner] {
                        letters[at] = Letter::Gamma {
                            space,
                            argument: sub.clone(),
                        };
                    }
                } else {
                    // An index open in the word: through the embedding
                    // tensor, with the shared label of a free index.
                    let sub = self.slot(space, labels.part(space, argument.as_view()));
                    tensors *= Self::embedding(argument.clone(), sub.clone());
                    letters[position] = Letter::Gamma {
                        space,
                        argument: sub,
                    };
                }
            } else {
                let (projection, argument) =
                    self.vector_part(argument.as_view(), space, fresh_slot)?;
                tensors *= projection;
                letters[position] = Letter::Gamma { space, argument };
            }
            Some((
                Term {
                    coefficient: term.coefficient.clone(),
                    tensors,
                    letters,
                },
                next_prune,
            ))
        });
        parts
            .into_iter()
            .flatten()
            .flat_map(|(part, next_prune)| self.split_full(part, labels, changed, next_prune))
            .collect()
    }

    /// Step 2: barred letters, then hatted letters, then at most one chiral
    /// letter; `None` if the chiral letters multiply to zero.
    fn order(term: Term, changed: &mut bool) -> Option<Term> {
        let mut sign = 1;
        let mut barred_after = term
            .letters
            .iter()
            .filter(|letter| letter.space() == Some(LorentzSpace::Bar))
            .count();
        let mut product: Option<Chirality> = None;
        let mut bars = Vec::new();
        let mut hats = Vec::new();
        for letter in &term.letters {
            match letter {
                Letter::Chiral(chirality) => {
                    let mut moved = *chirality;
                    for _ in 0..barred_after {
                        let (factor, next) = moved.past_anticommuting_gamma();
                        sign *= factor;
                        moved = next;
                    }
                    product = match product {
                        None => Some(moved),
                        Some(left) => {
                            let (factor, next) = left.times(moved)?;
                            sign *= factor;
                            next
                        }
                    };
                }
                _ if letter.space() == Some(LorentzSpace::Bar) => {
                    barred_after -= 1;
                    // Each hatted letter already placed is crossed.
                    if hats.len() % 2 == 1 {
                        sign = -sign;
                    }
                    bars.push(letter.clone());
                }
                _ => hats.push(letter.clone()),
            }
        }
        let mut letters = bars;
        letters.extend(hats);
        letters.extend(product.map(Letter::Chiral));
        if sign != 1 || letters != term.letters {
            *changed = true;
        }
        Some(Term {
            coefficient: Atom::num(sign) * term.coefficient,
            tensors: term.tensors,
            letters,
        })
    }

    /// Step 3: rebuild the word; a trace factorises into a barred trace (with
    /// the chiral letter) and a hatted trace, `tr(B H) = tr(B) tr(H) / 4`.
    fn build(word: DiracWord<'_>, term: Term) -> Atom {
        let prefactor = term.coefficient * term.tensors;
        let (DiracWord::Trace(_) | DiracWord::OrderedTrace(_)) = word else {
            return prefactor * word.build(term.letters.iter().map(Letter::atom).collect());
        };
        let (hats, barred): (Vec<_>, Vec<_>) = term
            .letters
            .iter()
            .partition(|letter| letter.space() == Some(LorentzSpace::Hat));
        let gammas = barred.iter().filter(|letter| !letter.is_chiral()).count();
        let axial = barred.contains(&&Letter::Chiral(Chirality::Gamma5));
        // Odd blocks vanish, and so does tr(B gamma5) with fewer than four
        // barred gammas: the hatted trace need not be evaluated then.
        if hats.len() % 2 == 1 || gammas % 2 == 1 || (axial && gammas < 4) {
            return Atom::Zero;
        }
        if hats.is_empty() || barred.is_empty() {
            return prefactor * word.build(term.letters.iter().map(Letter::atom).collect());
        }
        prefactor
            * word.build(barred.into_iter().map(Letter::atom).collect())
            * word.build(hats.into_iter().map(Letter::atom).collect())
            / Atom::num(4)
    }
}

#[cfg(test)]
mod tests {
    use spenso::{
        network::tags::SPENSO_TAG,
        structure::representation::{LibraryRep, Minkowski, RepName},
    };
    use symbolica::{atom::Atom, symbol};

    use super::*;
    use crate::{representations::Bispinor, test_support::test_initialize};

    #[derive(Debug, Clone, Copy)]
    enum Kind {
        /// A full gamma matrix with a free index; with `pair`, the first two
        /// of these share their index (a contracted pair).
        FullSlot,
        FullSlash,
        Bar,
        Hat,
        Temporal,
        Chiral(Chirality),
    }

    const KINDS: [Kind; 8] = [
        Kind::FullSlot,
        Kind::FullSlash,
        Kind::Bar,
        Kind::Hat,
        Kind::Temporal,
        Kind::Chiral(Chirality::Gamma5),
        Kind::Chiral(Chirality::Plus),
        Kind::Chiral(Chirality::Minus),
    ];

    fn spaces() -> BmhvSpaces {
        BmhvSpaces::new(
            symbol!("bmhv_words_test::d"),
            symbol!("bmhv_words_test::dh"),
        )
        .unwrap()
    }

    fn letters(spaces: &BmhvSpaces, kinds: &[Kind], pair: bool) -> Vec<Letter> {
        let mut full_slots = 0;
        kinds
            .iter()
            .enumerate()
            .map(|(position, kind)| {
                let index = |name: &str| Atom::var(symbol!(&format!("bmhv_words_test::{name}")));
                let gamma = |space: LorentzSpace, name: String| Letter::Gamma {
                    space,
                    argument: spaces.slot(space, index(&name)),
                };
                match kind {
                    Kind::FullSlot => {
                        full_slots += 1;
                        if pair && full_slots <= 2 {
                            gamma(LorentzSpace::Full, "c".into())
                        } else {
                            gamma(LorentzSpace::Full, format!("m{position}"))
                        }
                    }
                    Kind::FullSlash => {
                        let vector = FunctionBuilder::new(
                            SPENSO_TAG
                                .rank_one_tensor_symbol(&format!("bmhv_words_test::p{position}")),
                        )
                        .add_arg(
                            LibraryRep::from(Minkowski {})
                                .to_symbolic([spaces.dimension(LorentzSpace::Full)]),
                        )
                        .finish();
                        Letter::Gamma {
                            space: LorentzSpace::Full,
                            argument: vector,
                        }
                    }
                    Kind::Bar => gamma(LorentzSpace::Bar, format!("b{position}")),
                    Kind::Hat => gamma(LorentzSpace::Hat, format!("h{position}")),
                    Kind::Temporal => Letter::Temporal,
                    Kind::Chiral(chirality) => Letter::Chiral(*chirality),
                }
            })
            .collect()
    }

    /// The traces of the leaves that `build` keeps, and whether a leaf was
    /// dropped by `order` (a vanishing product of projectors).
    fn surviving(
        spaces: &BmhvSpaces,
        letters: &[Letter],
        prune: Option<(TraceCounts, bool)>,
    ) -> (Vec<Atom>, bool) {
        let rep = Bispinor {}.new_rep(4).to_symbolic([]);
        let word = DiracWord::Trace(rep.as_view());
        let term = Term {
            coefficient: Atom::one(),
            tensors: Atom::one(),
            letters: letters.to_vec(),
        };
        let dummies = ParseState::<AbstractIndex>::default();
        let labels = SplitLabels::private(&dummies);
        let mut changed = false;
        let mut dropped = false;
        let mut kept = Vec::new();
        for leaf in spaces.split_full(term, &labels, &mut changed, prune) {
            match BmhvSpaces::order(leaf, &mut changed) {
                Some(ordered) => {
                    let value = BmhvSpaces::build(word, ordered);
                    if !value.is_zero() {
                        kept.push(value);
                    }
                }
                None => dropped = true,
            }
        }
        (kept, dropped)
    }

    fn check(spaces: &BmhvSpaces, kinds: &[Kind]) {
        for pair in [false, true] {
            if pair && kinds.iter().filter(|k| matches!(k, Kind::FullSlot)).count() < 2 {
                continue;
            }
            let letters = letters(spaces, kinds, pair);
            let counts = TraceCounts::of(&letters);
            let axial = BmhvSpaces::is_axial(&letters);
            let feasible = counts.feasible(axial);
            let (all, dropped) = surviving(spaces, &letters, None);
            // Sound: an infeasible word has no surviving leaf.
            assert!(
                feasible || all.is_empty(),
                "{kinds:?} (pair {pair}) pruned with {} surviving leaves",
                all.len()
            );
            // Exact unless a projector product vanishes inside `order`.
            if !dropped {
                assert_eq!(
                    feasible,
                    !all.is_empty(),
                    "{kinds:?} (pair {pair}): feasibility"
                );
            }
            // Pruning inside the split keeps every surviving leaf.
            let (pruned, _) = surviving(spaces, &letters, Some((counts, axial)));
            assert_eq!(pruned.len(), all.len(), "{kinds:?} (pair {pair})");
        }
    }

    /// The parity rule of `TraceCounts::feasible` against the leaves of the
    /// full barred-hatted split: every word of at most four letters, and a
    /// deterministic sample of longer words without projectors.
    #[test]
    fn trace_pruning_matches_the_surviving_leaves_of_the_split() {
        test_initialize();
        let spaces = spaces();
        let mut words: Vec<Vec<Kind>> = vec![vec![]];
        for _ in 0..4 {
            words = words
                .iter()
                .flat_map(|word| {
                    KINDS.iter().map(move |kind| {
                        let mut word = word.clone();
                        word.push(*kind);
                        word
                    })
                })
                .collect();
            for word in &words {
                check(&spaces, word);
            }
        }
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        for length in 5..=7 {
            for _ in 0..150 {
                let word: Vec<_> = (0..length)
                    .map(|_| {
                        seed ^= seed << 13;
                        seed ^= seed >> 7;
                        seed ^= seed << 17;
                        KINDS[(seed % 6) as usize]
                    })
                    .collect();
                check(&spaces, &word);
            }
        }
    }

    /// An axial trace with too few barred gammas in every leaf, and an odd
    /// trace, are dropped before the split; a feasible one is kept.
    #[test]
    fn infeasible_axial_traces_are_dropped_before_the_split() {
        test_initialize();
        let spaces = spaces();
        let g5 = Kind::Chiral(Chirality::Gamma5);
        for (kinds, expected) in [
            (
                vec![g5, Kind::FullSlot, Kind::FullSlot, Kind::Hat, Kind::Hat],
                false,
            ),
            (
                vec![g5, Kind::FullSlot, Kind::FullSlot, Kind::FullSlot],
                false,
            ),
            (
                vec![g5, Kind::Bar, Kind::Bar, Kind::FullSlot, Kind::FullSlash],
                true,
            ),
            (vec![Kind::FullSlot, Kind::Hat], true),
            (vec![Kind::FullSlot, Kind::Hat, Kind::Hat], false),
        ] {
            let letters = letters(&spaces, &kinds, false);
            let axial = BmhvSpaces::is_axial(&letters);
            assert_eq!(
                TraceCounts::of(&letters).feasible(axial),
                expected,
                "{kinds:?}"
            );
        }
        // A contracted full pair moves into one subspace together.
        let paired = letters(
            &spaces,
            &[g5, Kind::Bar, Kind::Bar, Kind::FullSlot, Kind::FullSlot],
            true,
        );
        assert!(TraceCounts::of(&paired).feasible(true));
        let paired = letters(
            &spaces,
            &[
                g5,
                Kind::Bar,
                Kind::FullSlot,
                Kind::FullSlot,
                Kind::FullSlash,
            ],
            true,
        );
        assert!(TraceCounts::of(&paired).feasible(true));
        let paired = letters(
            &spaces,
            &[
                g5,
                Kind::Hat,
                Kind::FullSlot,
                Kind::FullSlot,
                Kind::FullSlash,
            ],
            true,
        );
        assert!(!TraceCounts::of(&paired).feasible(true));
    }

    #[test]
    fn split_full_word_preserves_ordered_trace_wrapper() {
        test_initialize();
        let spaces = spaces();
        let rep = Bispinor {}.new_rep(4).to_symbolic([]);
        let full_mu = spaces.slot(LorentzSpace::Full, Atom::var(symbol!("bmhv_ord::mu")));
        let bar_nu = spaces.slot(LorentzSpace::Bar, Atom::var(symbol!("bmhv_ord::nu")));
        let ordered = shadowing::trace_ordered(rep, [gamma_factor(full_mu), gamma_factor(bar_nu)]);
        let dummies = ParseState::<AbstractIndex>::default();
        let labels = SplitLabels::private(&dummies);
        let split = spaces
            .split_full_word(ordered.as_view(), &labels, true)
            .expect("mixed full/bar ordered trace must split");
        let mut saw_ordered = false;
        let mut saw_cyclic = false;
        split.as_view().visitor(&mut |node| {
            if let AtomView::Fun(fun) = node
                && fun.get_symbol() == SPENSO_TAG.trace
            {
                if shadowing::is_ordered_trace(fun) {
                    saw_ordered = true;
                } else {
                    saw_cyclic = true;
                }
            }
            true
        });
        assert!(saw_ordered && !saw_cyclic, "split={split}");
    }
}
