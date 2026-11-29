//! Canonical words of the BMHV scheme.
//!
//! A word that needs the scheme is contracted, split, ordered and (for a
//! trace) factorised in the order documented in `crate::dirac::bmhv`; the
//! existing kernels then reduce the barred and hatted blocks, which no rule of
//! one space ever crosses.

use spenso::{
    network::{parsing::ParseState, tags::SPENSO_TAG},
    structure::{
        abstract_index::{AIND_SYMBOLS, AbstractIndex},
        slot::ParseableAind,
    },
};
use symbolica::atom::{Atom, AtomCore, AtomView};

use super::{
    DiracFactor, DiracWord, endpoint_factor, gamma_factor, has_four_dimensional_spin_endpoints,
    has_four_dimensional_trace_rep, is_minkowski_slot,
};
use crate::dirac::{AGS, BmhvSpaces, LorentzSpace};

/// `gamma5` and the chiral projectors, the letters moved to the right end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Chirality {
    Gamma5,
    Plus,
    Minus,
}

impl Chirality {
    /// The letter after moving it to the right of a barred matrix.
    fn past_barred(self) -> (i64, Self) {
        match self {
            Self::Gamma5 => (-1, Self::Gamma5),
            Self::Plus => (1, Self::Minus),
            Self::Minus => (1, Self::Plus),
        }
    }

    /// `self * other`, or `None` for `P± P∓ = 0`.
    fn times(self, other: Self) -> Option<(i64, Option<Self>)> {
        Some(match (self, other) {
            (Self::Gamma5, Self::Gamma5) => (1, None),
            (Self::Gamma5, Self::Plus) | (Self::Plus, Self::Gamma5) => (1, Some(Self::Plus)),
            (Self::Gamma5, Self::Minus) | (Self::Minus, Self::Gamma5) => (-1, Some(Self::Minus)),
            (Self::Plus, Self::Plus) => (1, Some(Self::Plus)),
            (Self::Minus, Self::Minus) => (1, Some(Self::Minus)),
            (Self::Plus, Self::Minus) | (Self::Minus, Self::Plus) => return None,
        })
    }

    fn atom(self) -> Atom {
        endpoint_factor(match self {
            Self::Gamma5 => AGS.gamma5,
            Self::Plus => AGS.projp,
            Self::Minus => AGS.projm,
        })
    }
}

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

/// A full pair to contract in `d`: its positions in `letters`, which are
/// rotated (for a trace) so that the chiral-free arc lies between them.
struct FullPairContraction {
    letters: Vec<Letter>,
    first: usize,
    second: usize,
}

/// `coefficient * tensors * word(letters)`.
#[derive(Debug, Clone)]
struct Term {
    coefficient: Atom,
    tensors: Atom,
    letters: Vec<Letter>,
}

impl BmhvSpaces {
    /// Rewrite a word into its canonical BMHV form, or `None` if the word does
    /// not need the scheme, contains a factor the scheme does not know (charge
    /// conjugation, transposed matrices, matrices of an unrelated dimension),
    /// or is already canonical.
    pub(super) fn normalize_word(
        &self,
        word: DiracWord<'_>,
        factors: &[AtomView<'_>],
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<Atom> {
        let four_dimensional_spin = match word {
            DiracWord::Chain(start, end) => has_four_dimensional_spin_endpoints(start, end),
            DiracWord::Trace(rep) => has_four_dimensional_trace_rep(rep),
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
        let needs_scheme =
            spaces.len() > 1 || (chiral && spaces.iter().any(|space| *space != LorentzSpace::Bar));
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
        let trace = matches!(word, DiracWord::Trace(_));
        let mut changed = distributed;
        let mut result = Atom::Zero;
        for term in terms {
            for contracted in self.contract_full_pairs(term, trace, &mut changed) {
                for split in self.split_full(contracted, dummies, &mut changed) {
                    let Some(ordered) = Self::order(split, &mut changed) else {
                        changed = true;
                        continue;
                    };
                    result += Self::build(word, ordered);
                }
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

    /// Step 0: gather the chiral letters of every segment between two full
    /// letters (cyclically for a trace) at the segment's right end and multiply
    /// them. Moving a chiral letter past a barred matrix gives the sign of
    /// eq:g5comm (`P±` becomes `P∓`), past a hatted one nothing: the rewrite is
    /// an identity, and it makes the chirality of every arc of a full pair a
    /// property of the word rather than of its writing (`gamma5 gbar gamma5` is
    /// `-gbar`, `P+ gbar P-` is `gbar P-`). A word without full letters is
    /// returned unchanged. `None` if a product vanishes (`P± P∓ = 0`).
    fn gather_chiral(term: Term, trace: bool) -> Option<Term> {
        let Some(first_full) = term
            .letters
            .iter()
            .position(|letter| letter.space() == Some(LorentzSpace::Full))
        else {
            return Some(term);
        };
        // A trace is rotated to end on a full letter, so that no segment wraps.
        let letters = if trace {
            let mut rotated = term.letters[first_full + 1..].to_vec();
            rotated.extend_from_slice(&term.letters[..=first_full]);
            rotated
        } else {
            term.letters
        };
        let mut sign = 1;
        let mut gathered = Vec::with_capacity(letters.len());
        let mut pending: Option<Chirality> = None;
        for letter in letters {
            match letter {
                Letter::Chiral(chirality) => {
                    pending = match pending {
                        None => Some(chirality),
                        Some(left) => {
                            let (factor, product) = left.times(chirality)?;
                            sign *= factor;
                            product
                        }
                    };
                }
                _ if letter.space() == Some(LorentzSpace::Full) => {
                    gathered.extend(pending.take().map(Letter::Chiral));
                    gathered.push(letter);
                }
                _ => {
                    if let Some(chirality) = pending
                        && letter.space() == Some(LorentzSpace::Bar)
                    {
                        let (factor, moved) = chirality.past_barred();
                        sign *= factor;
                        pending = Some(moved);
                    }
                    gathered.push(letter);
                }
            }
        }
        gathered.extend(pending.map(Letter::Chiral));
        Some(Term {
            coefficient: Atom::num(sign) * term.coefficient,
            tensors: term.tensors,
            letters: gathered,
        })
    }

    /// Step 1: contract in `d` every full pair that has an arc without a chiral
    /// letter (either arc of a trace), after gathering the chiral letters
    /// (step 0, repeated after each contraction, which merges segments). A
    /// projector counts as a chiral letter: it is not expanded into
    /// `(1 ± gamma5)/2`, so a pair whose arcs all carry a projector is split
    /// and the projectors annihilate its hatted part exactly.
    fn contract_full_pairs(&self, term: Term, trace: bool, changed: &mut bool) -> Vec<Term> {
        let mut done = Vec::new();
        let mut work = Vec::new();
        let original = term.letters.clone();
        match Self::gather_chiral(term, trace) {
            Some(gathered) => {
                if gathered.letters != original || gathered.coefficient != Atom::one() {
                    *changed = true;
                }
                work.push(gathered);
            }
            None => *changed = true,
        }
        while let Some(term) = work.pop() {
            let Some(FullPairContraction {
                letters,
                first,
                second,
            }) = Self::next_full_pair(&term.letters, trace)
            else {
                done.push(term);
                continue;
            };
            *changed = true;
            for (coefficient, interior) in self.d_contraction(&letters[first + 1..second]) {
                let mut word = letters[..first].to_vec();
                word.extend(interior);
                word.extend_from_slice(&letters[second + 1..]);
                work.extend(Self::gather_chiral(
                    Term {
                        coefficient: &term.coefficient * coefficient,
                        tensors: term.tensors.clone(),
                        letters: word,
                    },
                    trace,
                ));
            }
        }
        done
    }

    /// The first full pair with a chiral-free arc: its interior, or (for a
    /// trace) the outer arc, with the letters rotated so that this arc lies
    /// between the returned positions.
    fn next_full_pair(letters: &[Letter], trace: bool) -> Option<FullPairContraction> {
        for (first, letter) in letters.iter().enumerate() {
            let (Some(LorentzSpace::Full), Some(slot)) = (letter.space(), letter.slot()) else {
                continue;
            };
            let Some(offset) = letters[first + 1..]
                .iter()
                .position(|other| other.slot() == Some(slot))
            else {
                continue;
            };
            let second = first + 1 + offset;
            if Self::chiral_free(&letters[first + 1..second]) {
                return Some(FullPairContraction {
                    letters: letters.to_vec(),
                    first,
                    second,
                });
            }
            if trace
                && Self::chiral_free(&letters[second + 1..])
                && Self::chiral_free(&letters[..first])
            {
                let mut rotated = letters[second..].to_vec();
                rotated.extend_from_slice(&letters[..second]);
                return Some(FullPairContraction {
                    letters: rotated,
                    first: 0,
                    second: letters.len() - second + first,
                });
            }
        }
        None
    }

    fn chiral_free(letters: &[Letter]) -> bool {
        letters.iter().all(|letter| !letter.is_chiral())
    }

    /// `gamma^a S gamma_a` for a full index `a` and chiral-free `S`, every matrix
    /// of `S` keeping its space: `C() = d`, `C(S s) = -C(S) s + 2 s S`.
    fn d_contraction(&self, interior: &[Letter]) -> Vec<(Atom, Vec<Letter>)> {
        let mut terms = vec![(Atom::var(self.full()), Vec::new())];
        for (position, letter) in interior.iter().enumerate() {
            let mut next = terms
                .into_iter()
                .map(|(coefficient, mut word): (Atom, Vec<Letter>)| {
                    word.push(letter.clone());
                    (-coefficient, word)
                })
                .collect::<Vec<_>>();
            let mut moved = vec![letter.clone()];
            moved.extend_from_slice(&interior[..position]);
            next.push((Atom::num(2), moved));
            terms = next;
        }
        terms
    }

    /// Step 2: split every remaining full letter into its barred and hatted parts.
    fn split_full(
        &self,
        term: Term,
        dummies: &ParseState<AbstractIndex>,
        changed: &mut bool,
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
        let parts = [LorentzSpace::Bar, LorentzSpace::Hat].map(|space| {
            let mut letters = term.letters.clone();
            let mut tensors = term.tensors.clone();
            if let Some((_, index)) = self.slot_parts(argument.as_view()) {
                let partner = letters.iter().enumerate().position(|(other, letter)| {
                    other != position && letter.slot() == Some(&argument)
                });
                if let Some(partner) = partner {
                    // A pair separated by a chiral letter: both occurrences
                    // move into the subspace (the mixed terms vanish).
                    let slot = self.slot(space, index.to_owned());
                    for at in [position, partner] {
                        letters[at] = Letter::Gamma {
                            space,
                            argument: slot.clone(),
                        };
                    }
                } else {
                    // A free index: through the embedding tensor.
                    let sub = self.slot(space, dummies.fresh_index().to_atom());
                    tensors *= Self::embedding(space, argument.clone(), sub.clone());
                    letters[position] = Letter::Gamma {
                        space,
                        argument: sub,
                    };
                }
            } else {
                letters[position] = Letter::Gamma {
                    space,
                    argument: self.compact_vector_in(argument.as_view(), space),
                };
            }
            Term {
                coefficient: term.coefficient.clone(),
                tensors,
                letters,
            }
        });
        parts
            .into_iter()
            .flat_map(|part| self.split_full(part, dummies, changed))
            .collect()
    }

    /// Step 3: barred letters, then hatted letters, then at most one chiral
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
                        let (factor, next) = moved.past_barred();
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

    /// Step 4: rebuild the word; a trace factorises into a barred trace (with
    /// the chiral letter) and a hatted trace, `tr(B H) = tr(B) tr(H) / 4`.
    fn build(word: DiracWord<'_>, term: Term) -> Atom {
        let prefactor = term.coefficient * term.tensors;
        let DiracWord::Trace(_) = word else {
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
