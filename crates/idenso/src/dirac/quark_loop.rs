//! Long quark loops evaluated as a whole, together with their Lorentz
//! environment.
//!
//! The ordinary gamma pass selects the gamma matrices of a product only: the
//! vectors, metrics and vertex sums that close the loop's Lorentz ports are
//! spectators of its collection. A loop whose ports carry sums is therefore
//! evaluated as an OPEN trace on those ports, the expansion of that trace is
//! distributed, and the structural contraction then closes it with the sums:
//! intermediate expressions thousands of times larger than the result for a
//! loop of fourteen to twenty gamma matrices.
//!
//! This step runs first in the gamma arm, on the product as it was admitted.
//! For a term whose gamma matrices, at least [`MIN_LETTERS`], form closed cycles
//! that hang together (one loop, or several joined by gluons or photons), and
//! whose Lorentz environment (the factors reached from the loops' ports
//! through shared slots) consists of metrics, rank-one vectors, and sums and
//! products of those with integer weights and powers of plain variables, it
//!
//! 1. distributes the environment (a vertex sum has three terms; a sum of
//!    vectors on one slot stays ONE vector), at most [`MAX_TERMS`] terms;
//! 2. closes the words with every term: a port becomes a summed index (a
//!    metric chain to another port), a slash (a chain to a vector) or a free
//!    index (a chain to a slot left open);
//! 3. evaluates every closed word as a Clifford product in the exterior
//!    basis of the vectors it contains ([`exterior`]), with coefficients
//!    collected in their scalar products; several loops are read one after
//!    the other, the indices between them closed letter by letter, so that no
//!    open trace is expanded and multiplied with another;
//! 4. writes the sum as the ordinary pass collects it: for every binding of
//!    the free slots (vectors and metrics on them), one expanded polynomial
//!    in the scalar products, the dimension and the weights.
//!
//! Every step is an identity of the Clifford algebra in the dimension of the
//! slots; the value equals the ordinary pass's. The tag ceilings of
//! [`crate::grade_limit`] are applied to the coefficients as they grow.
//!
//! A term of any other shape is left to the ordinary pass, untouched: a loop
//! of fewer letters; cycles without a connection, an open chain, `gamma5` or a
//! non-gamma spinor factor in the term; anything on a port but metrics and
//! vectors (another tensor, a slot of another representation, a concrete or
//! unresolved index, a power of a tensor); a rational or non-polynomial
//! weight in the environment; more than [`MAX_TERMS`] terms, more than
//! thirty vectors in a term or more than sixty-four independent vectors; a
//! coefficient that outgrows a 128-bit integer. So is every term under gamma
//! settings other than trace evaluation in the generic Clifford algebra
//! (BMHV, the three-gamma epsilon expansion, chain output), and under a
//! contraction policy below the full one.

mod exterior;

use ahash::AHashMap;
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::LibraryRep;
use spenso::structure::slot::{SlotMatch, SlotMatcher};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder};
use symbolica::coefficient::CoefficientView;
use symbolica::domains::rational::Rational;

use self::exterior::{
    Bound, Combination, Kernel, Letter, MAX_DOT_POWER, MAX_GENERATORS, MAX_WIDE_POWER, Polynomial,
    Variables,
};
use super::closing::{Slots, Symbols, cycle_letters, free_slots, stripped_slot, symbols};
use crate::tensor::inference::TensorInferenceError;
use crate::tensor::simplification::observation::DomainObservations;
use crate::tensor::{AlgebraContraction, AlgebraSettings, SymbolicTensor};

/// A term of fewer gamma matrices stays with the ordinary gamma pass.
pub(crate) const MIN_LETTERS: usize = 10;

/// The largest number of terms of a distributed environment.
const MAX_TERMS: usize = 4096;

/// The largest power of a scalar weight in one factor.
const MAX_POWER: u8 = 8;

/// Whether the request lets a quark loop be evaluated here: full structural
/// contraction, collected coefficients, and gamma settings that evaluate
/// traces with the generic Clifford algebra of the slots' dimension.
pub(crate) fn applies(settings: &AlgebraSettings) -> bool {
    #[cfg(test)]
    if tests::DISABLED.with(std::cell::Cell::get) {
        return false;
    }
    matches!(
        settings.contract,
        AlgebraContraction::Fully | AlgebraContraction::Dots
    ) && settings.collect_coefficients
        && settings.gamma.is_some_and(|gamma| {
            gamma.evaluate_traces
                && !gamma.expand_three_gamma_epsilon
                && !gamma.conjugate
                && !gamma.gamma0
                && gamma.output == super::GammaOutput::Reduced
                && gamma.scheme == super::GammaScheme::FourDimensional
        })
}

fn budget_checkpoint() {
    if let Err(error) = symbolica::utils::resources::checkpoint() {
        panic!("resource budget exhausted while evaluating a quark loop: {error}");
    }
}

/// An integer times powers of scalar variables (sorted by variable).
#[derive(Clone, Debug, PartialEq)]
struct Weight {
    number: i128,
    powers: Vec<(usize, u8)>,
}

impl Weight {
    fn one() -> Self {
        Self {
            number: 1,
            powers: Vec::new(),
        }
    }

    fn times(&self, other: &Self) -> Option<Self> {
        let mut powers = self.powers.clone();
        for &(scalar, power) in &other.powers {
            match powers.iter_mut().find(|(known, _)| *known == scalar) {
                Some((_, known)) => *known = known.checked_add(power)?,
                None => powers.push((scalar, power)),
            }
        }
        powers.sort_unstable();
        Some(Self {
            number: self.number.checked_mul(other.number)?,
            powers,
        })
    }
}

/// A sum of weighted basis vectors on one slot.
type RawCombination = Vec<(usize, Vec<Weight>)>;

/// One term of a distributed factor: a weight, vectors on slots, metrics.
#[derive(Clone, Debug)]
struct RawTerm {
    weight: Weight,
    vectors: Vec<(usize, RawCombination)>,
    metrics: Vec<(usize, usize)>,
}

impl RawTerm {
    fn scalar(weight: Weight) -> Self {
        Self {
            weight,
            vectors: Vec::new(),
            metrics: Vec::new(),
        }
    }

    fn times(&self, other: &Self) -> Option<Self> {
        let mut out = self.clone();
        out.weight = self.weight.times(&other.weight)?;
        out.vectors.extend(other.vectors.iter().cloned());
        out.metrics.extend(other.metrics.iter().copied());
        Some(out)
    }
}

/// The names met while reading one term of the expression.
struct Reader<'s> {
    symbols: &'s Symbols,
    matcher: SlotMatcher,
    /// `rep(dim)` of every slot of the loop and its environment.
    representation: Option<Atom>,
    slots: Vec<Atom>,
    /// Compact vectors `v(.., rep(dim))`.
    basis: Vec<Atom>,
    scalars: Vec<Atom>,
    largest_power: u8,
}

impl Reader<'_> {
    /// An integer weight. The coefficients of the loop are integers; a
    /// rational weight leaves the term to the ordinary pass.
    fn integer(value: AtomView<'_>) -> Option<i128> {
        matches!(value, AtomView::Num(_))
            .then(|| i64::try_from(value).ok().map(i128::from))
            .flatten()
    }

    fn exact_leaf(value: AtomView<'_>) -> bool {
        match value {
            AtomView::Var(_) => true,
            AtomView::Num(number) => matches!(
                number.get_coeff_view(),
                CoefficientView::Natural(..) | CoefficientView::Large(..)
            ),
            _ => false,
        }
    }

    /// The position of an explicit Lorentz slot of the common representation
    /// with a summable label; `None` for any other atom.
    fn slot(&mut self, value: AtomView<'_>) -> Option<usize> {
        let SlotMatch::Explicit(slot) = self.matcher.classify(value) else {
            return None;
        };
        if slot.representation().head() != self.symbols.minkowski || slot.is_concrete_index() {
            return None;
        }
        let owned = value.to_owned();
        if let Some(position) = self.slots.iter().position(|known| *known == owned) {
            return Some(position);
        }
        // an encoded unresolved port is an occurrence-local axis, not a label
        let port = self
            .matcher
            .parse::<LibraryRep, AbstractIndex>(value)
            .ok()?;
        let mut label = port.aind;
        while let AbstractIndex::Scoped(scope) = label {
            label = scope.index();
        }
        if matches!(label, AbstractIndex::Open { .. }) {
            return None;
        }
        let representation = stripped_slot(&owned)?;
        match &self.representation {
            Some(known) if *known != representation => return None,
            Some(_) => {}
            None => self.representation = Some(representation),
        }
        self.slots.push(owned);
        Some(self.slots.len() - 1)
    }

    fn scalar(&mut self, value: AtomView<'_>) -> usize {
        let owned = value.to_owned();
        match self.scalars.iter().position(|known| *known == owned) {
            Some(position) => position,
            None => {
                self.scalars.push(owned);
                self.scalars.len() - 1
            }
        }
    }

    /// A rank-one vector without callbacks whose leading arguments are exact
    /// leaves: its last argument, and its position in the basis.
    fn vector<'a>(&mut self, value: AtomView<'a>) -> Option<(AtomView<'a>, usize)> {
        let AtomView::Fun(function) = value else {
            return None;
        };
        let symbol = function.get_symbol();
        if !symbol.has_tag(&SPENSO_TAG.rank1)
            || symbol.get_normalization_function().is_some()
            || symbol.get_evaluation_info().is_some()
            || function.get_nargs() == 0
        {
            return None;
        }
        let count = function.get_nargs();
        let mut builder = FunctionBuilder::new(symbol);
        let mut last = None;
        for (position, argument) in function.iter().enumerate() {
            if position + 1 == count {
                last = Some(argument);
            } else {
                if !Self::exact_leaf(argument) {
                    return None;
                }
                builder = builder.add_arg(argument);
            }
        }
        let last = last?;
        let representation = match self.matcher.classify(last) {
            SlotMatch::Explicit(_) => stripped_slot(&last.to_owned())?,
            _ => last.to_owned(),
        };
        // a compact vector carries the bare representation of the slots
        if !matches!(representation.as_view(), AtomView::Fun(r)
            if r.get_symbol() == self.symbols.minkowski && r.get_nargs() == 1)
        {
            return None;
        }
        match &self.representation {
            Some(known) if *known != representation => return None,
            Some(_) => {}
            None => self.representation = Some(representation.clone()),
        }
        let compact = builder.add_arg(&representation).finish();
        let position = match self.basis.iter().position(|known| *known == compact) {
            Some(position) => position,
            None => {
                self.basis.push(compact);
                self.basis.len() - 1
            }
        };
        Some((last, position))
    }

    /// The terms of one environment factor, sums distributed; `None` for
    /// anything but metrics, vectors on slots and exact scalar weights.
    fn terms(&mut self, value: AtomView<'_>) -> Option<Vec<RawTerm>> {
        match value {
            AtomView::Num(_) => Some(vec![RawTerm::scalar(Weight {
                number: Self::integer(value)?,
                powers: Vec::new(),
            })]),
            AtomView::Var(_) => {
                let scalar = self.scalar(value);
                self.largest_power = self.largest_power.max(1);
                Some(vec![RawTerm::scalar(Weight {
                    number: 1,
                    powers: vec![(scalar, 1)],
                })])
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                if !matches!(base, AtomView::Var(_)) {
                    return None;
                }
                let exponent = u8::try_from(i64::try_from(exponent).ok()?).ok()?;
                if exponent == 0 || exponent > MAX_POWER {
                    return None;
                }
                let scalar = self.scalar(base);
                self.largest_power = self.largest_power.max(exponent);
                Some(vec![RawTerm::scalar(Weight {
                    number: 1,
                    powers: vec![(scalar, exponent)],
                })])
            }
            AtomView::Fun(function) if function.get_symbol() == ETS.metric => {
                if function.get_nargs() != 2 {
                    return None;
                }
                let mut arguments = function.iter();
                let left = self.slot(arguments.next()?)?;
                let right = self.slot(arguments.next()?)?;
                Some(vec![RawTerm {
                    weight: Weight::one(),
                    vectors: Vec::new(),
                    metrics: vec![(left, right)],
                }])
            }
            AtomView::Fun(_) => {
                let (last, basis) = self.vector(value)?;
                let slot = self.slot(last)?;
                Some(vec![RawTerm {
                    weight: Weight::one(),
                    vectors: vec![(slot, vec![(basis, vec![Weight::one()])])],
                    metrics: Vec::new(),
                }])
            }
            AtomView::Mul(product) => {
                let mut terms = vec![RawTerm::scalar(Weight::one())];
                for factor in product.iter() {
                    let factor = self.terms(factor)?;
                    if terms.len().checked_mul(factor.len())? > MAX_TERMS {
                        return None;
                    }
                    let mut next = Vec::with_capacity(terms.len() * factor.len());
                    for left in &terms {
                        for right in &factor {
                            next.push(left.times(right)?);
                        }
                    }
                    terms = next;
                }
                Some(terms)
            }
            AtomView::Add(sum) => {
                let mut terms = Vec::new();
                for summand in sum.iter() {
                    terms.extend(self.terms(summand)?);
                    if terms.len() > MAX_TERMS {
                        return None;
                    }
                }
                // weighted vectors on ONE slot are one vector, not alternatives
                let slot = match terms.first()?.vectors.as_slice() {
                    [(slot, _)] => *slot,
                    _ => return Some(terms),
                };
                if !terms.iter().all(|term| {
                    term.metrics.is_empty()
                        && matches!(term.vectors.as_slice(), [(other, _)] if *other == slot)
                }) {
                    return Some(terms);
                }
                let mut combination: RawCombination = Vec::new();
                for term in &terms {
                    for (basis, weights) in &term.vectors[0].1 {
                        let position =
                            match combination.iter().position(|(known, _)| known == basis) {
                                Some(position) => position,
                                None => {
                                    combination.push((*basis, Vec::new()));
                                    combination.len() - 1
                                }
                            };
                        for weight in weights {
                            combination[position].1.push(term.weight.times(weight)?);
                        }
                    }
                }
                combination.sort_by_key(|(basis, _)| *basis);
                Some(vec![RawTerm {
                    weight: Weight::one(),
                    vectors: vec![(slot, combination)],
                    metrics: Vec::new(),
                }])
            }
        }
    }
}

/// One end of a chain of metrics.
#[derive(Clone, Copy)]
enum End {
    /// A position of the word.
    Word(usize),
    /// A vector of the term.
    Vector(usize),
}

/// The evaluated loop of one term: for every binding of the free slots (by
/// slot position), the collected coefficient.
type Value = AHashMap<Vec<(u8, Bound)>, Polynomial>;

struct Loop<'k, 'v> {
    kernel: Kernel<'k>,
    variables: &'v Variables,
    /// Slot positions of the free indices, by index.
    free: Vec<usize>,
    value: Value,
}

impl Loop<'_, '_> {
    fn polynomial(&self, weights: &[Weight]) -> Polynomial {
        let mut sum = self.variables.zero();
        for weight in weights {
            let powers: Vec<(usize, u8)> = weight
                .powers
                .iter()
                .map(|&(scalar, power)| (self.variables.scalar(scalar), power))
                .collect();
            sum = self
                .kernel
                .sum(&sum, &self.variables.monomial(weight.number, &powers));
        }
        sum
    }

    fn accumulate(
        kernel: &Kernel<'_>,
        value: &mut Value,
        bound: Vec<(u8, Bound)>,
        term: Polynomial,
    ) {
        if term.is_zero() {
            return;
        }
        match value.entry(bound) {
            std::collections::hash_map::Entry::Occupied(mut entry) => {
                let sum = kernel.sum(entry.get(), &term);
                *entry.get_mut() = sum;
            }
            std::collections::hash_map::Entry::Vacant(entry) => {
                entry.insert(term);
            }
        }
    }

    fn free_index(&mut self, slot: usize) -> Option<u8> {
        if let Some(position) = self.free.iter().position(|known| *known == slot) {
            return Some(position as u8);
        }
        self.free.push(slot);
        (self.free.len() <= MAX_GENERATORS).then_some((self.free.len() - 1) as u8)
    }

    /// Close the word with one term of the environment and add its trace.
    /// `word`: the slot position of every explicit letter, or its vector, the
    /// cycles one after the other; `lengths`: the letters of every cycle.
    fn close(
        &mut self,
        word: &[Result<usize, u16>],
        lengths: &[usize],
        term: &RawTerm,
        slot_count: usize,
    ) -> Option<()> {
        // a scalar product takes two vectors: its exponent stays in its bits
        let compact = word.iter().filter(|letter| letter.is_err()).count();
        if compact + term.vectors.len() > 2 * MAX_DOT_POWER {
            return None;
        }
        let vectors: Vec<u16> = term
            .vectors
            .iter()
            .map(|(_, combination)| {
                let combination: Combination = combination
                    .iter()
                    .map(|(basis, weights)| {
                        (*basis, self.kernel.truncated(self.polynomial(weights)))
                    })
                    .filter(|(_, weight)| !weight.is_zero())
                    .collect();
                self.kernel.vector(combination)
            })
            .collect();
        // every slot joins at most two of: word letters, vectors, metric ends
        let mut uses = vec![0u8; slot_count];
        let mut ends: Vec<Vec<End>> = vec![Vec::new(); slot_count];
        for (position, letter) in word.iter().enumerate() {
            if let Ok(slot) = letter {
                uses[*slot] += 1;
                ends[*slot].push(End::Word(position));
            }
        }
        for (position, (slot, _)) in term.vectors.iter().enumerate() {
            uses[*slot] += 1;
            ends[*slot].push(End::Vector(position));
        }
        for &(left, right) in &term.metrics {
            uses[left] += 1;
            uses[right] += 1;
        }
        if uses.iter().any(|&count| count > 2) {
            return None;
        }
        // chains of metrics: classes of slots
        let mut class: Vec<usize> = (0..slot_count).collect();
        fn find(class: &mut [usize], mut slot: usize) -> usize {
            while class[slot] != slot {
                class[slot] = class[class[slot]];
                slot = class[slot];
            }
            slot
        }
        let mut loops = 0usize;
        for &(left, right) in &term.metrics {
            let (left, right) = (find(&mut class, left), find(&mut class, right));
            if left == right {
                // a closed chain of metrics: the dimension
                loops += 1;
            } else {
                class[left] = right;
            }
        }
        let mut chain_ends: Vec<Vec<End>> = vec![Vec::new(); slot_count];
        let mut open: Vec<Vec<usize>> = vec![Vec::new(); slot_count];
        for slot in 0..slot_count {
            if uses[slot] == 0 {
                continue;
            }
            let root = find(&mut class, slot);
            chain_ends[root].extend(ends[slot].iter().copied());
            if uses[slot] == 1 {
                open[root].push(slot);
            }
        }
        let mut letters: Vec<Option<Letter>> = word
            .iter()
            .map(|letter| letter.err().map(Letter::Vector))
            .collect();
        let mut coefficient = self
            .kernel
            .truncated(self.polynomial(std::slice::from_ref(&term.weight)));
        let mut outside: Vec<(u8, Bound)> = Vec::new();
        let mut summed = MAX_GENERATORS;
        for root in 0..slot_count {
            match (chain_ends[root].as_slice(), open[root].as_slice()) {
                ([], []) => {}
                ([End::Word(left), End::Word(right)], []) => {
                    summed -= 1;
                    letters[*left] = Some(Letter::Index(summed as u8));
                    letters[*right] = Some(Letter::Index(summed as u8));
                }
                ([End::Word(position), End::Vector(vector)], [])
                | ([End::Vector(vector), End::Word(position)], []) => {
                    letters[*position] = Some(Letter::Vector(vectors[*vector]));
                }
                ([End::Word(position)], [slot]) => {
                    letters[*position] = Some(Letter::Index(self.free_index(*slot)?));
                }
                ([End::Vector(left), End::Vector(right)], []) => {
                    let dot = self.kernel.vector_dot(vectors[*left], vectors[*right]);
                    coefficient = self.kernel.product(&coefficient, &dot);
                }
                ([End::Vector(vector)], [slot]) => {
                    outside.push((self.free_index(*slot)?, Bound::Vector(vectors[*vector])));
                }
                ([], [left, right]) => {
                    let (left, right) = (self.free_index(*left)?, self.free_index(*right)?);
                    outside.push((left, Bound::Pair(right)));
                    outside.push((right, Bound::Pair(left)));
                }
                _ => return None,
            }
        }
        for _ in 0..loops {
            let dimension = self.kernel.dimension_minus(0);
            coefficient = self.kernel.product(&coefficient, &dimension);
        }
        if coefficient.is_zero() {
            return Some(());
        }
        let letters: Vec<Letter> = letters.into_iter().collect::<Option<_>>()?;
        // summed indices count down from the top, free indices up from zero
        if self.free.len() > summed {
            return None;
        }
        let mut checkpoint = budget_checkpoint;
        let mut rest = letters.as_slice();
        let words: Vec<&[Letter]> = lengths
            .iter()
            .map(|&length| {
                let (word, later) = rest.split_at(length);
                rest = later;
                word
            })
            .collect();
        for (mut bound, value) in self.kernel.traces(&words, &mut checkpoint) {
            bound.extend(outside.iter().copied());
            bound.sort_unstable();
            let value = self.kernel.product(&value, &coefficient);
            Self::accumulate(&self.kernel, &mut self.value, bound, value);
        }
        Some(())
    }

    /// The value with every free slot bound to a basis vector or paired.
    fn spelled(&mut self) -> Value {
        let mut pending: Vec<(Vec<(u8, Bound)>, Polynomial)> = self.value.drain().collect();
        let mut out = Value::new();
        while let Some((bound, value)) = pending.pop() {
            let sum = bound.iter().position(|(_, to)| {
                matches!(to, Bound::Vector(vector)
                    if self.kernel.combination(*vector).len() != 1
                        || usize::from(*vector) != self.kernel.combination(*vector)[0].0)
            });
            let Some(position) = sum else {
                Self::accumulate(&self.kernel, &mut out, bound, value);
                continue;
            };
            let Bound::Vector(vector) = bound[position].1 else {
                unreachable!()
            };
            for (basis, weight) in self.kernel.combination(vector).clone() {
                let mut bound = bound.clone();
                bound[position].1 = Bound::Vector(basis as u16);
                pending.push((bound, self.kernel.product(&value, &weight)));
            }
        }
        out.retain(|_, value| !value.is_zero());
        out
    }
}

/// Whether the cycles hang together through shared slots and the Lorentz
/// factors between them.
fn connected(cycles: &[Vec<Atom>], slots: &[Slots]) -> bool {
    let mut groups: Vec<Vec<&Atom>> = cycles.iter().map(|word| word.iter().collect()).collect();
    groups.extend(
        slots
            .iter()
            .filter(|factor| !factor.bispinor)
            .map(|factor| factor.minkowski.iter().collect()),
    );
    let mut joined = vec![false; groups.len()];
    joined[0] = true;
    let mut reached = groups[0].clone();
    while let Some(next) = (0..groups.len())
        .find(|&group| !joined[group] && groups[group].iter().any(|slot| reached.contains(slot)))
    {
        joined[next] = true;
        reached.append(&mut groups[next]);
    }
    joined[..cycles.len()].iter().all(|joined| *joined)
}

/// The loops of one product, evaluated: the factors left untouched times the
/// value that replaces the gamma matrices and their environment, and whether
/// the untouched factors are plain scalars.
fn evaluate_term(
    factors: &[AtomView<'_>],
    symbols: &Symbols,
    matcher: &mut SlotMatcher,
) -> Option<(Atom, bool)> {
    let slots: Vec<Slots> = factors
        .iter()
        .map(|factor| free_slots(*factor, matcher, symbols))
        .collect();
    let dirac = slots.iter().filter(|slots| slots.bispinor).count();
    if dirac < MIN_LETTERS || dirac % 2 == 1 {
        return None;
    }
    let no_slash = vec![false; factors.len()];
    let (spin, cycles) = cycle_letters(factors, &slots, &no_slash, symbols)?;
    let lengths: Vec<usize> = cycles.iter().map(Vec::len).collect();
    if !connected(&cycles, &slots) {
        return None;
    }
    let word_atoms: Vec<Atom> = cycles.into_iter().flatten().collect();
    let mut reader = Reader {
        symbols,
        matcher: SlotMatcher::default(),
        representation: None,
        slots: Vec::new(),
        basis: Vec::new(),
        scalars: Vec::new(),
        largest_power: 0,
    };
    // the word: an explicit slot or a compact vector per letter
    let mut word: Vec<Result<usize, usize>> = Vec::with_capacity(word_atoms.len());
    for letter in &word_atoms {
        match reader.slot(letter.as_view()) {
            Some(slot) => word.push(Ok(slot)),
            None => {
                let (last, basis) = reader.vector(letter.as_view())?;
                if matches!(reader.matcher.classify(last), SlotMatch::Explicit(_))
                    || reader.representation.as_ref()?.as_view() != last
                {
                    return None;
                }
                word.push(Err(basis));
            }
        }
    }
    // the environment: the other factors reached from the word's slots
    let mut reached: Vec<&Atom> = slots
        .iter()
        .filter(|slots| slots.bispinor)
        .flat_map(|slots| slots.minkowski.iter())
        .collect();
    let mut environment = vec![false; factors.len()];
    let mut grown = true;
    while grown {
        grown = false;
        for (position, factor) in slots.iter().enumerate() {
            if factor.bispinor
                || environment[position]
                || !factor.minkowski.iter().any(|slot| reached.contains(&slot))
            {
                continue;
            }
            environment[position] = true;
            reached.extend(factor.minkowski.iter());
            grown = true;
        }
    }
    let mut terms = vec![RawTerm::scalar(Weight::one())];
    for position in 0..factors.len() {
        if !environment[position] {
            continue;
        }
        if slots[position].other {
            return None;
        }
        let factor = reader.terms(factors[position])?;
        if terms.len().checked_mul(factor.len())? > MAX_TERMS {
            return None;
        }
        let mut next = Vec::with_capacity(terms.len() * factor.len());
        for left in &terms {
            for right in &factor {
                next.push(left.times(right)?);
            }
        }
        terms = next;
    }
    let representation = reader.representation.clone()?;
    let AtomView::Fun(dimension) = representation.as_view() else {
        return None;
    };
    let dimension = dimension.iter().next()?.to_owned();
    let AtomView::Fun(spin_view) = spin.as_view() else {
        return None;
    };
    // the trace of the unit matrix, once per cycle
    let unit = spin_view.iter().next()?.pow(lengths.len() as i64);
    if reader.basis.len() > MAX_GENERATORS
        // the exponent of the dimension (a closed pair or chain of metrics
        // each) and of a scalar weight (a power per factor) stay in their bits
        || reader.slots.len() > MAX_WIDE_POWER
        || usize::from(reader.largest_power) * (word.len() + reader.slots.len() + 1)
            > MAX_WIDE_POWER
    {
        return None;
    }
    let variables = Variables::new(reader.scalars.len(), reader.basis.len());
    let limits = crate::grade_limit::current()
        .unwrap_or_default()
        .into_iter()
        .filter_map(|(tag, ceiling)| {
            let scalar = reader.scalars.iter().position(|known| *known == tag)?;
            Some((
                variables.scalar(scalar),
                u8::try_from(ceiling).unwrap_or(u8::MAX),
            ))
        })
        .collect();
    let mut evaluation = Loop {
        kernel: Kernel::new(&variables, reader.basis.len(), limits),
        variables: &variables,
        free: Vec::new(),
        value: Value::new(),
    };
    let word: Vec<Result<usize, u16>> = word
        .into_iter()
        .map(|letter| letter.map_err(|basis| basis as u16))
        .collect();
    for term in &terms {
        budget_checkpoint();
        evaluation.close(&word, &lengths, term, reader.slots.len())?;
    }
    let value = evaluation.spelled();
    if evaluation.kernel.overflow.get() {
        // a coefficient outgrew its integer: the ordinary pass evaluates the loop
        return None;
    }
    #[cfg(test)]
    tests::EVALUATED.with(|count| count.set(count.get() + 1));

    // one expanded polynomial: number x variables x vectors and metrics on the free slots
    let unit_number = Reader::integer(unit.as_view());
    let number_atom = |number: i128| match i64::try_from(number) {
        Ok(small) => Atom::num(small),
        Err(_) => Atom::num(Rational::from(number)),
    };
    let mut variable_atoms: Vec<Option<Atom>> = vec![None; variables.count()];
    let mut variable_atom = |variable: usize| -> Atom {
        if let Some(known) = &variable_atoms[variable] {
            return known.clone();
        }
        let atom = if variable == Variables::DIMENSION {
            dimension.clone()
        } else if let Some((i, j)) = variables.dot_of(variable) {
            ETS.metric_literal(&reader.basis[i], &reader.basis[j])
        } else {
            reader.scalars[variable - 1].clone()
        };
        variable_atoms[variable] = Some(atom.clone());
        atom
    };
    #[cfg(feature = "reference-cases")]
    let _phase = crate::reference_cases::timing::scope(
        crate::reference_cases::timing::Phase::OutputNormalization,
    );
    // one summand per binding of the free slots: its expanded coefficient
    // times its vectors and metrics, as the ordinary pass collects it
    let mut summands: Vec<Atom> = Vec::new();
    for (bound, polynomial) in &value {
        let mut tensors: Vec<Atom> = Vec::new();
        for &(index, to) in bound {
            let slot = &reader.slots[evaluation.free[usize::from(index)]];
            match to {
                Bound::Vector(basis) => {
                    tensors.push(ETS.metric_literal(&reader.basis[usize::from(basis)], slot))
                }
                Bound::Pair(other) if other > index => tensors.push(
                    ETS.metric_literal(slot, &reader.slots[evaluation.free[usize::from(other)]]),
                ),
                Bound::Pair(_) => {}
            }
        }
        let count = variables.count();
        // sums of at most CHUNK monomials, added at the end: the monomials of
        // a large coefficient are not all held as separate atoms
        const CHUNK: usize = 4096;
        let mut chunks: Vec<Atom> = Vec::new();
        let mut monomials: Vec<Atom> = Vec::with_capacity(polynomial.nterms().min(CHUNK));
        for term in 0..polynomial.nterms() {
            if monomials.len() == CHUNK {
                chunks.push(Atom::add_many(std::mem::take(&mut monomials)));
            }
            let coefficient = polynomial.coefficient(term);
            let mut product: Vec<Atom> = vec![match unit_number {
                Some(unit) => match coefficient.checked_mul(unit) {
                    Some(number) => number_atom(number),
                    None => Atom::num(&Rational::from(coefficient) * &Rational::from(unit)),
                },
                None => number_atom(coefficient),
            }];
            let monomial = polynomial.monomial(term);
            for variable in 0..count {
                match variables.exponent(monomial, variable) {
                    0 => {}
                    1 => product.push(variable_atom(variable)),
                    power => product.push(variable_atom(variable).pow(i64::from(power))),
                }
            }
            monomials.push(Atom::mul_many(product));
        }
        chunks.push(Atom::add_many(monomials));
        let coefficient = if chunks.len() == 1 {
            chunks.pop().unwrap()
        } else {
            Atom::add_many(chunks)
        };
        summands.push(if tensors.is_empty() {
            coefficient
        } else {
            Atom::mul_many(tensors.into_iter().chain(std::iter::once(coefficient)))
        });
    }
    let mut result = Atom::add_many(summands);
    if unit_number.is_none() {
        result = unit * result;
    }
    let untouched: Vec<usize> = (0..factors.len())
        .filter(|position| !slots[*position].bispinor && !environment[*position])
        .collect();
    // Numbers and powers of plain variables next to the value, and vectors
    // and metrics on slots that nothing else carries, leave the term a
    // polynomial times vectors and metrics on its free slots.
    let mut beside: Vec<&Atom> = Vec::new();
    let plain = untouched.iter().all(|&position| match factors[position] {
        AtomView::Num(_) | AtomView::Var(_) => true,
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            matches!(base, AtomView::Var(_)) && matches!(exponent, AtomView::Num(_))
        }
        AtomView::Fun(function) => {
            let own = &slots[position];
            let count = function.get_nargs();
            let shape = if function.get_symbol() == ETS.metric {
                count == 2 && own.minkowski.len() == 2
            } else {
                function.get_symbol().has_tag(&SPENSO_TAG.rank1)
                    && own.minkowski.len() == 1
                    && function.iter().last().map(|last| last.to_owned()).as_ref()
                        == own.minkowski.first()
                    && function.iter().take(count - 1).all(Reader::exact_leaf)
            };
            let fresh = own.minkowski.iter().all(|slot| !beside.contains(&slot));
            beside.extend(own.minkowski.iter());
            shape && fresh && !own.other
        }
        _ => false,
    });
    Some((
        Atom::mul_many(
            untouched
                .iter()
                .map(|&position| factors[position].to_owned())
                .chain(std::iter::once(result)),
        ),
        plain,
    ))
}

/// Evaluate the long quark loops of the tensor's terms; `None` when no term
/// has one (the ordinary gamma pass then sees the tensor unchanged).
pub(crate) fn evaluate(
    tensor: &SymbolicTensor<PartialStructure>,
) -> Result<Option<SymbolicTensor<PartialStructure>>, TensorInferenceError> {
    #[cfg(feature = "reference-cases")]
    let _phase =
        crate::reference_cases::timing::scope(crate::reference_cases::timing::Phase::GammaKernel);
    let symbols = symbols();
    let mut matcher = SlotMatcher::default();
    let expression = tensor.expression.as_view();
    let terms: Vec<AtomView<'_>> = match expression {
        AtomView::Add(add) => add.iter().collect(),
        _ => vec![expression],
    };
    let mut changed = false;
    // every term a polynomial on the tensor's free slots
    let mut terminal = true;
    let mut out: Vec<Atom> = Vec::with_capacity(terms.len());
    for term in terms {
        let gamma = super::AGS.gamma;
        let evaluated = match term {
            // a cheap look before any slot is read: enough gamma factors
            AtomView::Mul(product)
                if product.get_nargs() >= MIN_LETTERS
                    && product
                        .iter()
                        .filter(
                            |factor| matches!(factor, AtomView::Fun(f) if f.get_symbol() == gamma),
                        )
                        .count()
                        >= MIN_LETTERS =>
            {
                budget_checkpoint();
                let factors: Vec<AtomView<'_>> = product.iter().collect();
                evaluate_term(&factors, &symbols, &mut matcher)
            }
            _ => None,
        };
        match evaluated {
            Some((value, plain)) => {
                changed = true;
                terminal &= plain;
                out.push(value);
            }
            None => {
                terminal = false;
                out.push(term.to_owned());
            }
        }
    }
    if !changed {
        return Ok(None);
    }
    #[cfg(feature = "reference-cases")]
    crate::reference_cases::timing::outcome("quark_loop", crate::tensor::ReductionStatus::Complete);
    // The value is a polynomial in scalar products (metric notation) times
    // vectors and metrics on exactly the free slots: no internal connection
    // and no identity candidate is left when nothing else stands beside it.
    let observations =
        terminal.then(|| DomainObservations::terminal_polynomial(&tensor.structure, true));
    tensor
        .with_identity_result(Atom::add_many(out), observations)
        .map(Some)
}

#[cfg(test)]
mod tests;
