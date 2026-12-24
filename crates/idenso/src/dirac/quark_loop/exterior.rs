//! The trace of a Dirac word as a Clifford product in the exterior basis.
//!
//! The letters of the word are vectors, each a linear combination of a few
//! basis vectors `k_1 .. k_m`, and indices: an index that occurs twice is
//! summed, one that occurs once is free. The partial products of the word are
//! kept as elements of the Clifford algebra in the basis of antisymmetrised
//! products `G(S)` of the generators in a set `S` (basis vectors, and the
//! unit vectors `e_mu` of the indices whose partner has not come yet), with
//! polynomial coefficients in the scalar products `k_i.k_j`, the dimension
//! and the scalar weights of the letters. Only identities of the Clifford
//! algebra are used, with `v_1 .. v_r` the generators of `S` in their order:
//!
//! ```text
//! G(v_1..v_r) w/   = G(v_1..v_r, w) + sum_j (-1)^(r-j) (v_j.w) G(v_1..no v_j..v_r)
//! G(v_1..v_r, e_mu) gamma^mu = (D - r) G(v_1..v_r)          (mu summed)
//! gamma^mu G(v_1..v_r) gamma_mu = (-1)^r (D - 2r) G(v_1..v_r)   (mu summed)
//! Tr G(S) = 0 unless S is empty
//! ```
//!
//! A scalar product with a unit vector binds the index instead of giving a
//! number: `k.e_mu = k^mu` (the index is bound to a vector) and
//! `e_mu.e_nu = g^{mu nu}` (two indices are paired). When the second
//! occurrence of a bound index comes, `k^mu gamma_mu = k/` and
//! `g^{mu nu} gamma_mu = gamma^nu` are multiplied in its place. The bindings
//! of the free indices are what is left at the end, next to an empty `S`.
//!
//! A product of traces is read one word after the other. At the end of a word
//! only the elements with an empty `S` are left: polynomials times bindings of
//! the indices the word shares with the later ones. The next word starts from
//! ALL of them, and each shared index it meets is closed as above, so that the
//! bindings it distinguished are summed at that letter. The traces are never
//! expanded separately and multiplied.
//!
//! The number of elements carried is bounded by the subsets of the basis
//! vectors and by the indices open at one time, not by the number of pairings
//! of the letters: linear relations between the vectors of the letters are
//! used from the first product on, and nothing is expanded that the next
//! letter contracts away.

use std::cell::Cell;

use ahash::AHashMap;

/// Basis vectors and indices are bits of a `u64` each.
pub(super) const MAX_GENERATORS: usize = 64;

/// The largest exponent of a scalar product: half the vectors of a word.
pub(super) const MAX_DOT_POWER: usize = 15;
/// The largest exponent of the dimension and of a scalar weight.
pub(super) const MAX_WIDE_POWER: usize = 255;

const DOT_BITS: u32 = 4;
const WIDE_BITS: u32 = 8;

/// A product with a factor of at most this many terms is one merge.
const MERGED_STREAMS: usize = 8;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) enum Letter {
    /// An index; its second occurrence in the word closes the sum.
    Index(u8),
    /// A vector of the table.
    Vector(u16),
}

/// What an index outside `S` is bound to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(super) enum Bound {
    /// `v^mu`, with `v` a vector of the table.
    Vector(u16),
    /// `g^{mu nu}`, with `nu` the other index.
    Pair(u8),
}

/// One element of the partial product: the generators in `S`, and the
/// bindings of the open indices that are not in `S` (sorted by index).
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
struct Key {
    vectors: u64,
    indices: u64,
    bound: Vec<(u8, Bound)>,
}

impl Key {
    fn size(&self) -> u32 {
        self.vectors.count_ones() + self.indices.count_ones()
    }

    /// Generators of `S` after basis vector `i`: the later basis vectors and
    /// every index.
    fn after_vector(&self, i: usize) -> u32 {
        let later = if i + 1 >= 64 {
            0
        } else {
            self.vectors >> (i + 1)
        };
        later.count_ones() + self.indices.count_ones()
    }

    fn after_index(&self, index: u8) -> u32 {
        let later = if usize::from(index) + 1 >= 64 {
            0
        } else {
            self.indices >> (index + 1)
        };
        later.count_ones()
    }

    fn bind(&mut self, index: u8, to: Bound) {
        let position = self.bound.partition_point(|(other, _)| *other < index);
        self.bound.insert(position, (index, to));
    }

    fn unbind(&mut self, index: u8) -> Option<Bound> {
        let position = self.bound.iter().position(|(other, _)| *other == index)?;
        Some(self.bound.remove(position).1)
    }
}

/// A sparse polynomial with integer coefficients. A monomial is `width`
/// words holding one bit field per variable (its exponent), so that the
/// product of two monomials is the sum of their words; the terms are kept in
/// ascending order of their words, without zero coefficients.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Polynomial {
    width: usize,
    monomials: Vec<u64>,
    coefficients: Vec<i128>,
}

impl Polynomial {
    fn with_capacity(width: usize, terms: usize) -> Self {
        Self {
            width,
            monomials: Vec::with_capacity(terms * width),
            coefficients: Vec::with_capacity(terms),
        }
    }

    pub(super) fn nterms(&self) -> usize {
        self.coefficients.len()
    }

    pub(super) fn is_zero(&self) -> bool {
        self.coefficients.is_empty()
    }

    fn is_one(&self) -> bool {
        self.coefficients == [1] && self.monomials.iter().all(|word| *word == 0)
    }

    pub(super) fn monomial(&self, term: usize) -> &[u64] {
        &self.monomials[term * self.width..(term + 1) * self.width]
    }

    pub(super) fn coefficient(&self, term: usize) -> i128 {
        self.coefficients[term]
    }

    fn push(&mut self, monomial: &[u64], coefficient: i128) {
        if coefficient != 0 {
            self.monomials.extend_from_slice(monomial);
            self.coefficients.push(coefficient);
        }
    }

    fn negate(&mut self) {
        // a coefficient is never i128::MIN: an overflow is flagged before
        for coefficient in &mut self.coefficients {
            *coefficient = coefficient.wrapping_neg();
        }
    }

    /// `self + other` (`self - other` when `negative`).
    fn merged(&self, other: &Self, negative: bool, overflow: &Cell<bool>) -> Self {
        let mut out = Self::with_capacity(self.width, self.nterms() + other.nterms());
        let (mut left, mut right) = (0, 0);
        let signed = |coefficient: i128| {
            if negative {
                coefficient.wrapping_neg()
            } else {
                coefficient
            }
        };
        while left < self.nterms() && right < other.nterms() {
            match self.monomial(left).cmp(other.monomial(right)) {
                std::cmp::Ordering::Less => {
                    out.push(self.monomial(left), self.coefficients[left]);
                    left += 1;
                }
                std::cmp::Ordering::Greater => {
                    out.push(other.monomial(right), signed(other.coefficients[right]));
                    right += 1;
                }
                std::cmp::Ordering::Equal => {
                    let sum = self.coefficients[left]
                        .checked_add(signed(other.coefficients[right]))
                        .unwrap_or_else(|| {
                            overflow.set(true);
                            0
                        });
                    out.push(self.monomial(left), sum);
                    left += 1;
                    right += 1;
                }
            }
        }
        while left < self.nterms() {
            out.push(self.monomial(left), self.coefficients[left]);
            left += 1;
        }
        while right < other.nterms() {
            out.push(other.monomial(right), signed(other.coefficients[right]));
            right += 1;
        }
        out
    }

    /// `self * coefficient * monomial`: the order of the terms is kept.
    fn shifted(&self, monomial: &[u64], coefficient: i128, overflow: &Cell<bool>) -> Self {
        let mut out = Self::with_capacity(self.width, self.nterms());
        for term in 0..self.nterms() {
            for (word, shift) in self.monomial(term).iter().zip(monomial) {
                // no field outgrows its bits (the caller's bounds), so no carry crosses a field
                out.monomials.push(word.wrapping_add(*shift));
            }
            out.coefficients.push(
                self.coefficients[term]
                    .checked_mul(coefficient)
                    .unwrap_or_else(|| {
                        overflow.set(true);
                        1
                    }),
            );
        }
        out
    }

    fn times(&self, other: &Self, overflow: &Cell<bool>) -> Self {
        let (large, small) = if self.nterms() >= other.nterms() {
            (self, other)
        } else {
            (other, self)
        };
        match small.nterms() {
            0 => Self::with_capacity(self.width, 0),
            1 => large.shifted(small.monomial(0), small.coefficients[0], overflow),
            streams if streams <= MERGED_STREAMS => large.times_few(small, overflow),
            _ => {
                let mut out = Self::with_capacity(self.width, 0);
                for term in 0..small.nterms() {
                    let part =
                        large.shifted(small.monomial(term), small.coefficients[term], overflow);
                    out = if out.is_zero() {
                        part
                    } else {
                        out.merged(&part, false, overflow)
                    };
                }
                out
            }
        }
    }

    /// `self * few` for a factor of at most [`MERGED_STREAMS`] terms: the
    /// shifted copies of `self` (one per term of `few`, each in ascending
    /// order) are merged in one pass.
    fn times_few(&self, few: &Self, overflow: &Cell<bool>) -> Self {
        let (width, streams, terms) = (self.width, few.nterms(), self.nterms());
        let mut out = Self::with_capacity(width, terms * streams);
        // the next term of every stream, and its monomial
        let mut cursors = [0usize; MERGED_STREAMS];
        let mut heads = vec![0u64; streams * width];
        let head = |heads: &mut [u64], stream: usize, cursor: usize| {
            for word in 0..width {
                heads[stream * width + word] = self.monomials[cursor * width + word]
                    .wrapping_add(few.monomials[stream * width + word]);
            }
        };
        for stream in 0..streams {
            if terms > 0 {
                head(&mut heads, stream, 0);
            }
        }
        let mut least = vec![0u64; width];
        loop {
            let mut first = None;
            for stream in 0..streams {
                if cursors[stream] < terms
                    && first.is_none_or(|known: usize| {
                        heads[stream * width..(stream + 1) * width]
                            < heads[known * width..(known + 1) * width]
                    })
                {
                    first = Some(stream);
                }
            }
            let Some(first) = first else {
                break;
            };
            least.copy_from_slice(&heads[first * width..(first + 1) * width]);
            let mut sum = 0i128;
            for stream in first..streams {
                if cursors[stream] < terms
                    && heads[stream * width..(stream + 1) * width] == least[..]
                {
                    let product = self.coefficients[cursors[stream]]
                        .checked_mul(few.coefficients[stream])
                        .and_then(|product| sum.checked_add(product));
                    sum = product.unwrap_or_else(|| {
                        overflow.set(true);
                        0
                    });
                    cursors[stream] += 1;
                    if cursors[stream] < terms {
                        head(&mut heads, stream, cursors[stream]);
                    }
                }
            }
            out.push(&least, sum);
        }
        out
    }
}

/// The variables of the coefficients: the dimension, the scalar weights, and
/// the scalar products of the basis vectors, with their bit fields.
pub(super) struct Variables {
    scalars: usize,
    basis: usize,
    width: usize,
    /// (word, shift, bits) of every variable.
    fields: Vec<(usize, u32, u32)>,
}

impl Variables {
    pub(super) const DIMENSION: usize = 0;

    pub(super) fn new(scalars: usize, basis: usize) -> Self {
        let count = 1 + scalars + basis * (basis + 1) / 2;
        let mut fields = Vec::with_capacity(count);
        let (mut word, mut used) = (0usize, 0u32);
        for variable in 0..count {
            let bits = if variable <= scalars {
                WIDE_BITS
            } else {
                DOT_BITS
            };
            if used + bits > 64 {
                word += 1;
                used = 0;
            }
            fields.push((word, used, bits));
            used += bits;
        }
        Self {
            scalars,
            basis,
            width: word + 1,
            fields,
        }
    }

    pub(super) fn count(&self) -> usize {
        self.fields.len()
    }

    pub(super) fn scalar(&self, scalar: usize) -> usize {
        debug_assert!(scalar < self.scalars);
        1 + scalar
    }

    pub(super) fn dot(&self, i: usize, j: usize) -> usize {
        let (i, j) = (i.min(j), i.max(j));
        debug_assert!(j < self.basis);
        // row i of the upper triangle starts after the rows 0..i
        1 + self.scalars + i * self.basis - i * (i + 1) / 2 + j
    }

    /// The basis vectors of a scalar-product variable.
    pub(super) fn dot_of(&self, variable: usize) -> Option<(usize, usize)> {
        let mut position = variable.checked_sub(1 + self.scalars)?;
        for i in 0..self.basis {
            let row = self.basis - i;
            if position < row {
                return Some((i, i + position));
            }
            position -= row;
        }
        None
    }

    pub(super) fn exponent(&self, monomial: &[u64], variable: usize) -> u8 {
        let (word, shift, bits) = self.fields[variable];
        ((monomial[word] >> shift) & ((1u64 << bits) - 1)) as u8
    }

    pub(super) fn zero(&self) -> Polynomial {
        Polynomial::with_capacity(self.width, 0)
    }

    /// `number * product of variable^power`.
    pub(super) fn monomial(&self, number: i128, powers: &[(usize, u8)]) -> Polynomial {
        let mut out = Polynomial::with_capacity(self.width, 1);
        let mut words = vec![0u64; self.width];
        for &(variable, power) in powers {
            let (word, shift, bits) = self.fields[variable];
            debug_assert!(u64::from(power) < (1u64 << bits));
            words[word] += u64::from(power) << shift;
        }
        out.push(&words, number);
        out
    }

    pub(super) fn constant(&self, number: i128) -> Polynomial {
        self.monomial(number, &[])
    }

    pub(super) fn variable(&self, variable: usize, power: u8) -> Polynomial {
        self.monomial(1, &[(variable, power)])
    }
}

/// A vector of the table: basis vectors with their weights (polynomials in
/// the scalar variables).
pub(super) type Combination = Vec<(usize, Polynomial)>;

pub(super) struct Kernel<'a> {
    variables: &'a Variables,
    /// The first `basis` entries are the basis vectors themselves.
    vectors: Vec<Combination>,
    /// `k_j . v` for basis vector `j` and table vector `v`, filled on demand.
    dots: AHashMap<(usize, u16), Polynomial>,
    /// (variable, ceiling): monomials above a ceiling are dropped as they appear.
    limits: Vec<(usize, u8)>,
    /// `D - r`.
    dimension_minus: Vec<Polynomial>,
    one: Polynomial,
    /// The letters left after the one being multiplied.
    left: u32,
    /// Set when a coefficient outgrew its integer: every result since is void.
    pub(super) overflow: Cell<bool>,
    /// The largest number of elements carried at one time, over all words.
    pub(super) widest: usize,
}

/// The bindings of the free indices, and the coefficient.
pub(super) type Terms = Vec<(Vec<(u8, Bound)>, Polynomial)>;

/// The contributions to the elements of the next partial product.
type Pending = AHashMap<Key, Vec<Polynomial>>;

impl<'a> Kernel<'a> {
    pub(super) fn new(variables: &'a Variables, basis: usize, limits: Vec<(usize, u8)>) -> Self {
        let one = variables.constant(1);
        let vectors = (0..basis).map(|i| vec![(i, one.clone())]).collect();
        Self {
            variables,
            vectors,
            dots: AHashMap::new(),
            limits,
            dimension_minus: Vec::new(),
            one,
            left: 0,
            overflow: Cell::new(false),
            widest: 0,
        }
    }

    /// The table position of a linear combination (basis vectors in
    /// ascending order, no zero weight).
    pub(super) fn vector(&mut self, combination: Combination) -> u16 {
        if let [(i, weight)] = combination.as_slice()
            && weight.is_one()
        {
            return *i as u16;
        }
        if let Some(position) = self.vectors.iter().position(|known| *known == combination) {
            return position as u16;
        }
        self.vectors.push(combination);
        (self.vectors.len() - 1) as u16
    }

    pub(super) fn combination(&self, vector: u16) -> &Combination {
        &self.vectors[usize::from(vector)]
    }

    pub(super) fn truncated(&self, value: Polynomial) -> Polynomial {
        if self.limits.is_empty() {
            return value;
        }
        let above = |monomial: &[u64]| {
            self.limits
                .iter()
                .any(|&(variable, ceiling)| self.variables.exponent(monomial, variable) > ceiling)
        };
        if !(0..value.nterms()).any(|term| above(value.monomial(term))) {
            return value;
        }
        let mut kept = Polynomial::with_capacity(value.width, value.nterms());
        for term in 0..value.nterms() {
            if !above(value.monomial(term)) {
                kept.push(value.monomial(term), value.coefficients[term]);
            }
        }
        kept
    }

    /// `left * right`, with the monomials above a ceiling dropped.
    pub(super) fn product(&self, left: &Polynomial, right: &Polynomial) -> Polynomial {
        if right.is_one() {
            return left.clone();
        }
        if left.is_one() {
            return right.clone();
        }
        self.truncated(left.times(right, &self.overflow))
    }

    pub(super) fn sum(&self, left: &Polynomial, right: &Polynomial) -> Polynomial {
        left.merged(right, false, &self.overflow)
    }

    /// `k_j . v`.
    fn dot(&mut self, j: usize, vector: u16) -> Polynomial {
        if let Some(known) = self.dots.get(&(j, vector)) {
            return known.clone();
        }
        let mut value = self.variables.zero();
        for (i, weight) in &self.vectors[usize::from(vector)] {
            let dot = self.variables.variable(self.variables.dot(*i, j), 1);
            value = self.sum(&value, &self.product(weight, &dot));
        }
        self.dots.insert((j, vector), value.clone());
        value
    }

    /// The scalar product of two table vectors.
    pub(super) fn vector_dot(&mut self, left: u16, right: u16) -> Polynomial {
        let mut value = self.variables.zero();
        for (j, weight) in self.vectors[usize::from(left)].clone() {
            let dot = self.dot(j, right);
            value = self.sum(&value, &self.product(&weight, &dot));
        }
        value
    }

    pub(super) fn dimension_minus(&mut self, r: usize) -> Polynomial {
        while self.dimension_minus.len() <= r {
            let r = self.dimension_minus.len() as i128;
            let dimension = self.variables.variable(Variables::DIMENSION, 1);
            self.dimension_minus.push(dimension.merged(
                &self.variables.constant(r),
                true,
                &self.overflow,
            ));
        }
        self.dimension_minus[r].clone()
    }

    /// Add a contribution to an element of the next partial product. The
    /// contributions of one element are merged in a balanced way: a new one is
    /// merged with the one before it only when it is at least half as long.
    fn add(&self, next: &mut Pending, key: Key, mut value: Polynomial, negative: bool) {
        if value.is_zero() || key.size() > self.left {
            return;
        }
        if negative {
            value.negate();
        }
        let stack = next.entry(key).or_default();
        stack.push(value);
        while let [.., before, last] = stack.as_slice()
            && 2 * last.nterms() >= before.nterms()
        {
            let merged = before.merged(last, false, &self.overflow);
            stack.truncate(stack.len() - 2);
            if !merged.is_zero() {
                stack.push(merged);
            }
        }
    }

    /// The elements of the next partial product, every contribution merged.
    fn settled(&self, next: Pending) -> AHashMap<Key, Polynomial> {
        next.into_iter()
            .filter_map(|(key, mut stack)| {
                let mut value = stack.pop()?;
                while let Some(before) = stack.pop() {
                    value = before.merged(&value, false, &self.overflow);
                }
                (!value.is_zero()).then_some((key, value))
            })
            .collect()
    }

    /// `G(S) v/` for a table vector `v`.
    fn times_vector(&mut self, key: &Key, value: &Polynomial, vector: u16, next: &mut Pending) {
        // the product G(S, k_i) for every basis vector of v outside S, unless
        // the later letters could not empty the larger S
        let grows = key.size() < self.left;
        for position in 0..self.vectors[usize::from(vector)].len() {
            let (i, weight) = &self.vectors[usize::from(vector)][position];
            let i = *i;
            if !grows || key.vectors & (1 << i) != 0 {
                continue;
            }
            let product = self.product(value, weight);
            let mut target = key.clone();
            target.vectors |= 1 << i;
            self.add(next, target, product, key.after_vector(i) % 2 == 1);
        }
        // the scalar products with the basis vectors of S
        let mut remaining = key.vectors;
        while remaining != 0 {
            let j = remaining.trailing_zeros() as usize;
            remaining &= remaining - 1;
            let dot = self.dot(j, vector);
            if dot.is_zero() {
                continue;
            }
            let product = self.product(value, &dot);
            let mut target = key.clone();
            target.vectors &= !(1 << j);
            self.add(next, target, product, key.after_vector(j) % 2 == 1);
        }
        // an index of S is bound to v
        let mut remaining = key.indices;
        while remaining != 0 {
            let index = remaining.trailing_zeros() as u8;
            remaining &= remaining - 1;
            let mut target = key.clone();
            target.indices &= !(1 << index);
            target.bind(index, Bound::Vector(vector));
            self.add(next, target, value.clone(), key.after_index(index) % 2 == 1);
        }
    }

    /// `G(S) gamma^mu` for an index `mu` that is neither in `S` nor bound.
    fn times_index(&self, key: &Key, value: &Polynomial, index: u8, next: &mut Pending) {
        let mut target = key.clone();
        target.indices |= 1 << index;
        self.add(next, target, value.clone(), key.after_index(index) % 2 == 1);
        let mut remaining = key.vectors;
        while remaining != 0 {
            let j = remaining.trailing_zeros() as usize;
            remaining &= remaining - 1;
            let mut target = key.clone();
            target.vectors &= !(1 << j);
            target.bind(index, Bound::Vector(j as u16));
            self.add(next, target, value.clone(), key.after_vector(j) % 2 == 1);
        }
        let mut remaining = key.indices;
        while remaining != 0 {
            let other = remaining.trailing_zeros() as u8;
            remaining &= remaining - 1;
            let mut target = key.clone();
            target.indices &= !(1 << other);
            target.bind(index, Bound::Pair(other));
            target.bind(other, Bound::Pair(index));
            self.add(next, target, value.clone(), key.after_index(other) % 2 == 1);
        }
    }

    /// `G(S) gamma_mu` for the second occurrence of a summed index.
    fn close_index(&mut self, key: &Key, value: &Polynomial, index: u8, next: &mut Pending) {
        if key.indices & (1 << index) != 0 {
            let mut target = key.clone();
            target.indices &= !(1 << index);
            let factor = self.dimension_minus(target.size() as usize);
            let product = self.product(value, &factor);
            self.add(next, target, product, key.after_index(index) % 2 == 1);
            return;
        }
        let mut target = key.clone();
        match target.unbind(index) {
            Some(Bound::Vector(vector)) => self.times_vector(&target, value, vector, next),
            Some(Bound::Pair(other)) => {
                target.unbind(other);
                self.times_index(&target, value, other, next);
            }
            None => unreachable!("a summed index is in S or bound after its first occurrence"),
        }
    }

    /// Where the cyclic word is read from, and the summed index (if any) whose
    /// first occurrence stands just before that position: its pair is closed
    /// as `gamma^mu X gamma_mu = (-1)^r (D - 2r) X` on the product `X` of the
    /// letters between, element by element (`r` generators in `S`), so that it
    /// is never open. The choice with the fewest other indices open at one
    /// time, then the least sum of open indices over the positions. The indices
    /// in `bound` were met in an earlier word: open from the start, closed here.
    fn plan(letters: &[Letter], bound: u64) -> (usize, Option<u8>) {
        let count = letters.len();
        let mut occurrences = [0u8; MAX_GENERATORS];
        for letter in letters {
            if let Letter::Index(index) = letter {
                occurrences[usize::from(*index)] += 1;
            }
        }
        let shared = (0..MAX_GENERATORS)
            .filter(|index| occurrences[*index] == 1 && bound & (1 << index) != 0)
            .count();
        let plain = (0..count).map(|start| (start, None));
        let closed = letters
            .iter()
            .enumerate()
            .filter_map(|(position, letter)| match letter {
                Letter::Index(index) if occurrences[usize::from(*index)] == 2 => {
                    Some(((position + 1) % count, Some(*index)))
                }
                _ => None,
            });
        let mut best = (usize::MAX, usize::MAX, 0, None);
        for (start, sandwich) in plain.chain(closed) {
            let mut seen = bound;
            let mut open = shared;
            let mut widest = 0usize;
            let mut area = 0usize;
            for offset in 0..count - usize::from(sandwich.is_some()) {
                if let Letter::Index(index) = letters[(start + offset) % count]
                    && Some(index) != sandwich
                {
                    if seen & (1 << index) != 0 {
                        open -= 1;
                    } else {
                        seen |= 1 << index;
                        open += 1;
                    }
                }
                widest = widest.max(open);
                area += open;
            }
            if (widest, area) < (best.0, best.1) {
                best = (widest, area, start, sandwich);
            }
        }
        (best.2, best.3)
    }

    /// The order in which the words of a product are read: next is the word
    /// that shares the most indices with those already read, then the one that
    /// leaves the fewest indices open.
    fn reading_order(words: &[&[Letter]]) -> Vec<usize> {
        let once = |word: &[Letter]| {
            word.iter().fold(0u64, |indices, letter| match letter {
                Letter::Index(index) => indices ^ (1 << index),
                Letter::Vector(_) => indices,
            })
        };
        let ports: Vec<u64> = words.iter().map(|word| once(word)).collect();
        let mut left: Vec<usize> = (0..words.len()).collect();
        let mut open = 0u64;
        let mut order = Vec::with_capacity(words.len());
        while let Some(position) = (0..left.len()).min_by_key(|&position| {
            let own = ports[left[position]];
            (
                std::cmp::Reverse((own & open).count_ones()),
                (own ^ open).count_ones(),
                left[position],
            )
        }) {
            let word = left.remove(position);
            open ^= ports[word];
            order.push(word);
        }
        order
    }

    /// The product of the traces of the words, without the traces of the unit
    /// matrix: the bindings of the free indices with their coefficients. An
    /// index that occurs twice, in one word or in two, is summed. `checkpoint`
    /// is called once per letter.
    pub(super) fn traces(&mut self, words: &[&[Letter]], checkpoint: &mut dyn FnMut()) -> Terms {
        if words.iter().any(|word| word.len() % 2 == 1) {
            return Vec::new();
        }
        let mut states: AHashMap<Key, Polynomial> = AHashMap::new();
        states.insert(Key::default(), self.one.clone());
        let mut seen = 0u64;
        for word in Self::reading_order(words) {
            states = self.read(words[word], states, &mut seen, checkpoint);
        }
        states
            .into_iter()
            .map(|(key, value)| {
                debug_assert_eq!(key.size(), 0);
                (key.bound, value)
            })
            .collect()
    }

    /// The trace of one word.
    #[cfg(test)]
    pub(super) fn trace(&mut self, letters: &[Letter], checkpoint: &mut dyn FnMut()) -> Terms {
        self.traces(&[letters], checkpoint)
    }

    /// Multiply the elements (empty `S`, the indices in `seen` bound) by the
    /// trace of a word: elements with an empty `S` again.
    fn read(
        &mut self,
        letters: &[Letter],
        mut states: AHashMap<Key, Polynomial>,
        seen: &mut u64,
        checkpoint: &mut dyn FnMut(),
    ) -> AHashMap<Key, Polynomial> {
        let (start, sandwich) = Self::plan(letters, *seen);
        // the last letter of the reading is the first occurrence of the sandwich index
        let count = letters.len() - usize::from(sandwich.is_some());
        for offset in 0..count {
            checkpoint();
            let letter = letters[(start + offset) % letters.len()];
            // every later letter removes at most one generator from S: an
            // element with more generators than letters left is not carried
            self.left = (count - offset - 1) as u32;
            let mut next: Pending = AHashMap::with_capacity(states.len());
            // each element is dropped as soon as its products are added
            for (key, value) in std::mem::take(&mut states) {
                match letter {
                    Letter::Index(index) if Some(index) == sandwich => {
                        let r = key.size() as usize;
                        let factor = self.dimension_minus(2 * r);
                        let product = self.product(&value, &factor);
                        self.add(&mut next, key, product, r % 2 == 1);
                    }
                    Letter::Vector(vector) => self.times_vector(&key, &value, vector, &mut next),
                    Letter::Index(index) if *seen & (1 << index) == 0 => {
                        self.times_index(&key, &value, index, &mut next)
                    }
                    Letter::Index(index) => self.close_index(&key, &value, index, &mut next),
                }
            }
            if let Letter::Index(index) = letter {
                *seen |= 1 << index;
            }
            states = self.settled(next);
            self.widest = self.widest.max(states.len());
        }
        states
    }
}
