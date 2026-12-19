//! Tests of the BMHV scheme against an independent oracle: the Euclidean
//! Clifford algebra in `D = 6, 8, 10` dimensions with `gamma5 = e0 e1 e2 e3`.
//! Axes `0..4` are barred and anticommute with `gamma5`, axes `4..D` are hatted
//! and commute with it, so the oracle is exact BMHV with `dh = D - 4`. The
//! trace is `4` times the scalar part (`tr 1 = 4`), Idenso's Levi-Civita
//! tensor evaluates to the determinant of the barred components (its
//! normalisation `tr(gamma5 a b c e) = 4 epsilon(a, b, c, e)`), and every metric
//! is the Euclidean product of the projected components. No identity of the
//! implementation is used by the oracle.

mod word_powers;

mod planner;
mod settled_summands;

use std::collections::BTreeMap;

use itertools::Itertools;
use spenso::{
    chain,
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::representation::{Minkowski, RepName},
    trace,
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    symbol,
};

use super::*;
use crate::{
    bis,
    dirac::{GammaOutput, GammaScheme, GammaSimplifySettings},
    epsilon::EPSILON_SYMBOL,
    gamma, gamma0, gamma5,
    representations::Bispinor,
    tensor::{AlgebraSettings, SymbolicTensor},
    test_support::test_initialize,
};

use LorentzSpace::{Bar, Full, Hat};

fn spaces() -> BmhvSpaces {
    BmhvSpaces::new(symbol!("bmhv_test::d"), symbol!("bmhv_test::dh")).unwrap()
}

fn bmhv_settings() -> AlgebraSettings {
    AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces()))),
        epsilon: true,
        ..Default::default()
    }
}

fn default_settings() -> AlgebraSettings {
    AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default()),
        epsilon: true,
        ..Default::default()
    }
}

fn simplify_with(expression: &Atom, settings: &AlgebraSettings) -> Atom {
    SymbolicTensor::infer(expression.clone())
        .unwrap()
        .simplify_algebra(settings)
        .unwrap()
        .into_expression()
}

fn simplify(expression: &Atom) -> Atom {
    simplify_with(expression, &bmhv_settings())
}

fn index(name: &str) -> Atom {
    Atom::var(symbol!(&format!("bmhv_test::{name}")))
}

fn slot(space: LorentzSpace, name: &str) -> Atom {
    spaces().slot(space, index(name))
}

fn vector_symbol(name: &str) -> Symbol {
    SPENSO_TAG.rank_one_tensor_symbol(&format!("bmhv_test::{name}"))
}

fn vector(name: &str, space: LorentzSpace) -> Atom {
    FunctionBuilder::new(vector_symbol(name))
        .add_arg(LibraryRep::from(Minkowski {}).to_symbolic([spaces().dimension(space)]))
        .finish()
}

fn projector(plus: bool) -> Atom {
    FunctionBuilder::new(if plus { AGS.projp } else { AGS.projm })
        .add_arg(Atom::var(SPENSO_TAG.chain_in))
        .add_arg(Atom::var(SPENSO_TAG.chain_out))
        .finish()
}

fn open(factors: Vec<Atom>) -> Atom {
    chain!(bis!(4, symbol!("bmhv_test::i")), bis!(4, symbol!("bmhv_test::j")); factors)
}

fn closed(factors: Vec<Atom>) -> Atom {
    trace!(bis!(4); factors)
}

fn metric(space: LorentzSpace, left: &str, right: &str) -> Atom {
    ETS.metric_literal(slot(space, left), slot(space, right))
}

fn embedding(space: LorentzSpace, full: &str, sub: &str) -> Atom {
    BmhvSpaces::embedding(slot(Full, full), slot(space, sub))
}

/// A barred expression with its spaces replaced by the native `mink(4)`, the
/// target of the physical projection.
fn native(expression: &Atom) -> Atom {
    expression
        .replace(spaces().dimension(Bar).to_pattern())
        .with(Atom::num(4).to_pattern())
}

/// Canonical dummy labels, for comparisons with generated dummies.
fn canonical(expression: &Atom) -> Atom {
    SymbolicTensor::infer(expression.expand())
        .unwrap()
        .canonize()
        .unwrap()
        .into_expression()
}

/// Exact equality after expansion, with a readable failure.
#[track_caller]
fn assert_same(actual: &Atom, expected: &Atom) {
    assert_eq!(
        (actual - expected).expand(),
        Atom::Zero,
        "\nactual:   {actual}\nexpected: {expected}"
    );
}

// ------------------------------------------------------------------ oracle

/// An element of the Euclidean Clifford algebra with integer coefficients,
/// keyed by basis blade.
#[derive(Debug, Clone, Default, PartialEq)]
struct Multivector(BTreeMap<u32, i64>);

impl Multivector {
    fn one() -> Self {
        Self(BTreeMap::from([(0, 1)]))
    }

    /// `self * v` for the vector with components `v`.
    fn times_vector(&self, components: &[i64]) -> Self {
        let mut next = BTreeMap::new();
        for (&mask, &coefficient) in &self.0 {
            for (axis, &component) in components.iter().enumerate() {
                if component == 0 {
                    continue;
                }
                let sign = if (mask >> (axis + 1)).count_ones() % 2 == 0 {
                    1
                } else {
                    -1
                };
                *next.entry(mask ^ (1 << axis)).or_insert(0) += sign * coefficient * component;
            }
        }
        next.retain(|_, coefficient| *coefficient != 0);
        Self(next)
    }

    fn times_gamma5(&self, dimension: usize) -> Self {
        (0..4).fold(self.clone(), |product, axis| {
            product.times_vector(&unit(dimension, axis))
        })
    }

    fn add(&self, other: &Self, factor: i64) -> Self {
        let mut sum = self.0.clone();
        for (&mask, &coefficient) in &other.0 {
            *sum.entry(mask).or_insert(0) += factor * coefficient;
        }
        sum.retain(|_, coefficient| *coefficient != 0);
        Self(sum)
    }

    fn trace(&self) -> i64 {
        4 * self.0.get(&0).copied().unwrap_or(0)
    }
}

fn unit(dimension: usize, axis: usize) -> Vec<i64> {
    (0..dimension).map(|i| i64::from(i == axis)).collect()
}

fn axes(space: LorentzSpace, dimension: usize) -> std::ops::Range<usize> {
    match space {
        Bar => 0..4,
        Hat => 4..dimension,
        Full => 0..dimension,
    }
}

fn project(components: &[i64], space: LorentzSpace) -> Vec<i64> {
    let range = axes(space, components.len());
    components
        .iter()
        .enumerate()
        .map(|(axis, &component)| if range.contains(&axis) { component } else { 0 })
        .collect()
}

fn determinant(rows: [[i64; 4]; 4]) -> i64 {
    (0..4)
        .permutations(4)
        .map(|p| {
            let inversions = (0..4)
                .map(|i| (i + 1..4).filter(|&j| p[i] > p[j]).count())
                .sum::<usize>();
            let sign = if inversions % 2 == 0 { 1 } else { -1 };
            sign * (0..4).map(|i| rows[i][p[i]]).product::<i64>()
        })
        .sum()
}

/// One matrix of a test word.
#[derive(Debug, Clone, Copy)]
enum Spec {
    /// The slash of vector `p{n}` in a space.
    Slash(LorentzSpace, usize),
    /// A gamma matrix with the summed index `a{n}` in a space (it occurs twice).
    Summed(LorentzSpace, usize),
    /// A full index `m{n}` shared with another word.
    Shared(usize),
    Gamma5,
    Projector(bool),
}

impl Spec {
    fn same_label(&self, other: &Spec) -> bool {
        match (self, other) {
            (Spec::Summed(a, n), Spec::Summed(b, m)) => a == b && n == m,
            (Spec::Shared(n), Spec::Shared(m)) => n == m,
            _ => false,
        }
    }
}

/// Integer kinematics of the oracle: the components of `p0, p1, ...`.
struct Kinematics {
    dimension: usize,
    vectors: Vec<Vec<i64>>,
}

impl Kinematics {
    fn new(dimension: usize, count: usize, seed: &mut u64) -> Self {
        let vectors = (0..count)
            .map(|_| (0..dimension).map(|_| next(seed, 5) as i64 - 2).collect())
            .collect();
        Self { dimension, vectors }
    }

    fn atom(spec: Spec) -> Atom {
        match spec {
            Spec::Slash(space, n) => gamma!(vector(&format!("p{n}"), space)),
            Spec::Summed(space, n) => gamma!(slot(space, &format!("a{n}"))),
            Spec::Shared(n) => gamma!(slot(Full, &format!("m{n}"))),
            Spec::Gamma5 => gamma5!(),
            Spec::Projector(plus) => projector(plus),
        }
    }

    /// The labels of the summed and shared indices of `words`, with their axes.
    fn labels(&self, words: &[Vec<Spec>]) -> Vec<(Spec, std::ops::Range<usize>)> {
        let mut labels: Vec<(Spec, std::ops::Range<usize>)> = Vec::new();
        for spec in words.iter().flatten() {
            let range = match spec {
                Spec::Summed(space, _) => axes(*space, self.dimension),
                Spec::Shared(_) => 0..self.dimension,
                _ => continue,
            };
            if !labels.iter().any(|(label, _)| label.same_label(spec)) {
                labels.push((*spec, range));
            }
        }
        labels
    }

    /// Every assignment of axes to the labels.
    fn assignments(labels: &[(Spec, std::ops::Range<usize>)]) -> Vec<Vec<usize>> {
        labels.iter().fold(vec![Vec::new()], |partial, (_, range)| {
            partial
                .into_iter()
                .flat_map(|prefix| {
                    range.clone().map(move |axis| {
                        let mut next = prefix.clone();
                        next.push(axis);
                        next
                    })
                })
                .collect()
        })
    }

    /// The matrix of one word at one assignment, times `2^projectors`.
    fn word_value(
        &self,
        word: &[Spec],
        labels: &[(Spec, std::ops::Range<usize>)],
        assignment: &[usize],
    ) -> Multivector {
        word.iter()
            .fold(Multivector::one(), |product, spec| match spec {
                Spec::Slash(space, n) => product.times_vector(&project(&self.vectors[*n], *space)),
                Spec::Summed(..) | Spec::Shared(_) => {
                    let at = labels
                        .iter()
                        .position(|(label, _)| label.same_label(spec))
                        .unwrap();
                    product.times_vector(&unit(self.dimension, assignment[at]))
                }
                Spec::Gamma5 => product.times_gamma5(self.dimension),
                Spec::Projector(plus) => {
                    let five = product.times_gamma5(self.dimension);
                    product.add(&five, if *plus { 1 } else { -1 })
                }
            })
    }

    /// The oracle open chain, summed over its indices, times `2^projectors`.
    fn oracle_chain(&self, word: &[Spec]) -> Multivector {
        let labels = self.labels(&[word.to_vec()]);
        Self::assignments(&labels)
            .iter()
            .fold(Multivector::default(), |sum, assignment| {
                sum.add(&self.word_value(word, &labels, assignment), 1)
            })
    }

    /// `sum over indices of prod_w tr(word_w)`, times `2^projectors`.
    fn oracle_trace_product(&self, words: &[Vec<Spec>]) -> i64 {
        let labels = self.labels(words);
        Self::assignments(&labels)
            .iter()
            .map(|assignment| {
                words
                    .iter()
                    .map(|word| self.word_value(word, &labels, assignment).trace())
                    .product::<i64>()
            })
            .sum()
    }

    /// The value of a simplified scalar: metrics and Levi-Civita tensors of
    /// compact vectors, `d` and `dh`.
    fn scalar(&self, expression: AtomView<'_>) -> Atom {
        let value = self.evaluate(expression, true);
        assert!(
            matches!(value.as_view(), AtomView::Num(_)),
            "not a number after evaluation: {value}\nfrom {expression}"
        );
        value
    }

    /// Metrics and Levi-Civita tensors of compact vectors replaced by their
    /// values, and `d`, `dh` by `D`, `D - 4` when `dimensions` is set.
    fn evaluate(&self, expression: AtomView<'_>, dimensions: bool) -> Atom {
        let spaces = spaces();
        let d = self.dimension as i64;
        let components = |vector: AtomView<'_>| -> Vec<i64> {
            let AtomView::Fun(function) = vector else {
                panic!("not a vector: {vector}");
            };
            let symbol = function.get_symbol();
            let n: usize = symbol
                .get_stripped_name()
                .strip_prefix('p')
                .unwrap()
                .parse()
                .unwrap();
            let space = spaces
                .vector_space(vector)
                .unwrap_or_else(|| panic!("not a compact vector: {vector}"));
            project(&self.vectors[n], space)
        };
        let value = expression.replace_map(|node, _, out| match node {
            AtomView::Var(variable) if dimensions && variable.get_symbol() == spaces.full() => {
                **out = Atom::num(d);
            }
            AtomView::Var(variable) if dimensions && variable.get_symbol() == spaces.hat() => {
                **out = Atom::num(d - 4);
            }
            AtomView::Fun(function)
                if function.get_symbol() == ETS.metric
                    || function.get_symbol() == SPENSO_TAG.dot =>
            {
                let mut arguments = function.iter();
                let (left, right) = (arguments.next().unwrap(), arguments.next().unwrap());
                let (left, right) = (components(left), components(right));
                **out = Atom::num(left.iter().zip(&right).map(|(a, b)| a * b).sum::<i64>());
            }
            AtomView::Fun(function) if function.get_symbol() == *EPSILON_SYMBOL => {
                let rows: Vec<Vec<i64>> = function.iter().map(components).collect();
                **out = Atom::num(determinant(std::array::from_fn(|i| {
                    std::array::from_fn(|j| rows[i][j])
                })));
            }
            _ => {}
        });
        value.expand()
    }

    /// The value of a simplified open chain: `sum c_k chain_k` as a multivector
    /// with symbolic (rational) coefficients per blade.
    fn chain_value(&self, expression: &Atom) -> BTreeMap<u32, Atom> {
        let expanded = expression.expand();
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            view => vec![view],
        };
        let mut value = BTreeMap::<u32, Atom>::new();
        if expanded.is_zero() {
            return value;
        }
        for term in terms {
            let factors: Vec<AtomView<'_>> = match term {
                AtomView::Mul(product) => product.iter().collect(),
                view => vec![view],
            };
            let mut scalar = Atom::one();
            let mut matrix = None;
            for factor in factors {
                match factor {
                    // The identity of spinor space: an empty chain.
                    AtomView::Fun(function)
                        if function.get_symbol() == ETS.metric
                            && function.iter().all(|argument| {
                                matches!(argument, AtomView::Fun(rep)
                                    if rep.get_symbol() == LibraryRep::from(Bispinor {}).symbol())
                            }) =>
                    {
                        assert!(matrix.is_none(), "two chains in one term: {term}");
                        matrix = Some(Multivector::one());
                    }
                    AtomView::Fun(function) if function.get_symbol() == SPENSO_TAG.chain => {
                        assert!(matrix.is_none(), "two chains in one term: {term}");
                        let (value, projectors) = self.chain_matrix(function.as_view());
                        scalar /= Atom::num(1i64 << projectors);
                        matrix = Some(value);
                    }
                    _ => scalar *= self.scalar(factor),
                }
            }
            let matrix = matrix.unwrap_or_else(|| panic!("no chain in term {term}"));
            for (mask, coefficient) in matrix.0 {
                let entry = value.entry(mask).or_default();
                *entry = (&*entry + &scalar * Atom::num(coefficient)).expand();
            }
        }
        value.retain(|_, coefficient| !coefficient.is_zero());
        value
    }

    /// The matrix of a simplified chain, times `2^projectors`, and that power.
    fn chain_matrix(&self, chain: AtomView<'_>) -> (Multivector, u32) {
        let AtomView::Fun(function) = chain else {
            unreachable!()
        };
        let spaces = spaces();
        let mut product = Multivector::one();
        let mut projectors = 0;
        for factor in function.iter().skip(2) {
            let AtomView::Fun(matrix) = factor else {
                panic!("unexpected chain factor {factor}");
            };
            product = if matrix.get_symbol() == AGS.gamma {
                let argument = matrix.iter().nth(2).unwrap();
                let space = spaces.vector_space(argument).unwrap_or_else(|| {
                    panic!("open chain keeps an explicit index: {chain}");
                });
                let AtomView::Fun(vector) = argument else {
                    unreachable!()
                };
                let symbol = vector.get_symbol();
                let n: usize = symbol
                    .get_stripped_name()
                    .strip_prefix('p')
                    .unwrap()
                    .parse()
                    .unwrap();
                product.times_vector(&project(&self.vectors[n], space))
            } else if matrix.get_symbol() == AGS.gamma5 {
                product.times_gamma5(self.dimension)
            } else if matrix.get_symbol() == AGS.projp || matrix.get_symbol() == AGS.projm {
                projectors += 1;
                let five = product.times_gamma5(self.dimension);
                let sign = if matrix.get_symbol() == AGS.projp {
                    1
                } else {
                    -1
                };
                product.add(&five, sign)
            } else {
                panic!("unexpected chain factor {factor}");
            };
        }
        (product, projectors)
    }
}

fn next(seed: &mut u64, modulus: u64) -> u64 {
    *seed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (*seed >> 33) % modulus
}

/// A random word of `length` matrices with up to two summed pairs, the given
/// number of gamma5 and projectors.
fn random_word(
    seed: &mut u64,
    length: usize,
    gamma5s: usize,
    projectors: usize,
    first_label: usize,
) -> Vec<Spec> {
    let spaces = [Bar, Hat, Full];
    let mut word: Vec<Spec> = Vec::new();
    let mut pairs = first_label;
    while word.len() < length {
        if pairs < first_label + 2 && word.len() + 2 <= length && next(seed, 4) == 0 {
            let space = spaces[next(seed, 3) as usize];
            word.push(Spec::Summed(space, pairs));
            word.push(Spec::Summed(space, pairs));
            pairs += 1;
        } else {
            word.push(Spec::Slash(
                spaces[next(seed, 3) as usize],
                next(seed, 4) as usize,
            ));
        }
    }
    // Shuffle the gammas, then insert the chiral letters.
    for i in (1..word.len()).rev() {
        let j = next(seed, i as u64 + 1) as usize;
        word.swap(i, j);
    }
    for _ in 0..gamma5s {
        let at = next(seed, word.len() as u64 + 1) as usize;
        word.insert(at, Spec::Gamma5);
    }
    for _ in 0..projectors {
        let at = next(seed, word.len() as u64 + 1) as usize;
        word.insert(at, Spec::Projector(next(seed, 2) == 0));
    }
    word
}

fn projector_count(words: &[Vec<Spec>]) -> u32 {
    words
        .iter()
        .flatten()
        .filter(|spec| matches!(spec, Spec::Projector(_)))
        .count() as u32
}

fn assert_trace_matches(kinematics: &Kinematics, words: &[Vec<Spec>]) {
    let expression = words
        .iter()
        .map(|word| closed(word.iter().map(|spec| Kinematics::atom(*spec)).collect()))
        .fold(Atom::one(), |product, trace| product * trace);
    let result = simplify(&expression);
    let mut remaining = false;
    result.visitor(&mut |node| {
        remaining |= matches!(node, AtomView::Fun(f)
            if f.get_symbol() == SPENSO_TAG.trace || f.get_symbol() == ETS.proj);
        !remaining
    });
    assert!(
        !remaining,
        "unevaluated structure in {result}\nfrom {expression}"
    );
    let actual = kinematics.scalar(result.as_view());
    let expected = Atom::num(kinematics.oracle_trace_product(words))
        / Atom::num(1i64 << projector_count(words));
    assert_same(&actual, &expected);
    // Idempotence: the canonical form is a fixed point.
    assert_eq!(simplify(&result), result, "not idempotent: {expression}");
}

fn assert_chain_matches(kinematics: &Kinematics, word: &[Spec]) {
    let expression = open(word.iter().map(|spec| Kinematics::atom(*spec)).collect());
    let result = simplify(&expression);
    let actual = kinematics.chain_value(&result);
    let expected = kinematics.oracle_chain(word);
    let scale = Atom::num(1i64 << projector_count(&[word.to_vec()]));
    let expected: BTreeMap<u32, Atom> = expected
        .0
        .into_iter()
        .map(|(mask, coefficient)| (mask, (Atom::num(coefficient) / &scale).expand()))
        .collect();
    assert_eq!(actual, expected, "\nword {word:?}\nresult {result}");
    assert_eq!(simplify(&result), result, "not idempotent: {expression}");
}

#[test]
fn random_traces_match_the_clifford_oracle() {
    test_initialize();
    let mut seed = 0x5eed_0001;
    for dimension in [6, 8, 10] {
        let kinematics = Kinematics::new(dimension, 4, &mut seed);
        for (gamma5s, projectors) in [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (0, 2)] {
            for length in [2, 4, 4, 5, 6, 6, 8] {
                let word = random_word(&mut seed, length, gamma5s, projectors, 0);
                assert_trace_matches(&kinematics, &[word]);
            }
        }
    }
}

#[test]
fn random_open_chains_match_the_clifford_oracle() {
    test_initialize();
    let mut seed = 0x5eed_0002;
    for dimension in [6, 8, 10] {
        let kinematics = Kinematics::new(dimension, 4, &mut seed);
        for (gamma5s, projectors) in [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (0, 2)] {
            for length in [1, 3, 4, 4, 5, 6] {
                let word = random_word(&mut seed, length, gamma5s, projectors, 0);
                assert_chain_matches(&kinematics, &word);
            }
        }
    }
}

#[test]
fn free_full_indices_through_embeddings_match_the_clifford_oracle() {
    test_initialize();
    let mut seed = 0x5eed_0003;
    for dimension in [6, 8] {
        let kinematics = Kinematics::new(dimension, 4, &mut seed);
        for (gamma5s, projectors) in [(1, 0), (0, 1), (2, 0), (1, 1)] {
            let mut first = random_word(&mut seed, 3, gamma5s, projectors, 0);
            first.insert(
                next(&mut seed, first.len() as u64 + 1) as usize,
                Spec::Shared(0),
            );
            let mut second = random_word(&mut seed, 3, 0, 0, 2);
            second.insert(
                next(&mut seed, second.len() as u64 + 1) as usize,
                Spec::Shared(0),
            );
            assert_trace_matches(&kinematics, &[first, second]);
        }
    }
}

// --------------------------------------------------- identities of the scheme

fn identity_matrix() -> Atom {
    ETS.metric_literal(
        bis!(4, symbol!("bmhv_test::i")),
        bis!(4, symbol!("bmhv_test::j")),
    )
}

fn full_vector_component(name: &str, index_name: &str) -> Atom {
    FunctionBuilder::new(vector_symbol(name))
        .add_arg(slot(Full, index_name))
        .finish()
}

#[test]
fn metric_identities_through_embeddings() {
    test_initialize();
    // gbar gbar = gbar, ghat ghat = ghat, gbar ghat = 0.
    assert_same(
        &simplify(&(embedding(Bar, "a", "x") * embedding(Bar, "a", "y"))),
        &metric(Bar, "x", "y"),
    );
    assert_same(
        &simplify(&(embedding(Hat, "a", "x") * embedding(Hat, "a", "y"))),
        &metric(Hat, "x", "y"),
    );
    assert_same(
        &simplify(&(embedding(Bar, "a", "x") * embedding(Hat, "a", "y"))),
        &Atom::Zero,
    );
    // Traces 4, dh, d; the closed hatted trace is the evanescent tag dh.
    assert_same(&simplify(&metric(Bar, "a", "a")), &Atom::num(4));
    assert_same(
        &simplify(&metric(Hat, "a", "a")),
        &Atom::var(spaces().hat()),
    );
    assert_same(
        &simplify(&metric(Full, "a", "a")),
        &Atom::var(spaces().full()),
    );
    // k^2 = kbar^2 + khat^2 with g split into its barred and hatted parts.
    let split_metric = embedding(Bar, "a", "x") * embedding(Bar, "b", "x")
        + embedding(Hat, "a", "y") * embedding(Hat, "b", "y");
    let k = |name| full_vector_component("k", name);
    assert_same(
        &simplify(&(k("a") * split_metric * k("b"))),
        &(ETS.metric_literal(vector("k", Bar), vector("k", Bar))
            + ETS.metric_literal(vector("k", Hat), vector("k", Hat))),
    );
    // A full metric absorbs an embedding: g^{a b} Π(b, x) = Π(a, x).
    assert_same(
        &simplify(&(metric(Full, "a", "b") * embedding(Bar, "b", "x") * k("a"))),
        &FunctionBuilder::new(vector_symbol("k"))
            .add_arg(slot(Bar, "x"))
            .finish(),
    );
}

#[test]
fn clifford_and_gamma5_identities() {
    test_initialize();
    let q = |space| gamma!(vector("q", space));
    let g = |space, name| gamma!(slot(space, name));
    // {gbar, ghat} = 0.
    assert_same(
        &simplify(
            &(open(vec![g(Bar, "mu"), g(Hat, "nu")]) + open(vec![g(Hat, "nu"), g(Bar, "mu")])),
        ),
        &Atom::Zero,
    );
    // gamma5^2 = 1.
    assert_same(
        &simplify(&open(vec![gamma5!(), gamma5!()])),
        &identity_matrix(),
    );
    // {gbar, gamma5} = 0, [ghat, gamma5] = 0, {gamma, gamma5} = 2 ghat gamma5.
    assert_same(
        &simplify(&(open(vec![q(Bar), gamma5!()]) + open(vec![gamma5!(), q(Bar)]))),
        &Atom::Zero,
    );
    assert_same(
        &simplify(&(open(vec![q(Hat), gamma5!()]) - open(vec![gamma5!(), q(Hat)]))),
        &Atom::Zero,
    );
    assert_same(
        &simplify(&(open(vec![q(Full), gamma5!()]) + open(vec![gamma5!(), q(Full)]))),
        &(Atom::num(2) * open(vec![q(Hat), gamma5!()])),
    );
    // The same with a free full index, through the embedding tensors.
    let free =
        simplify(&(open(vec![g(Full, "mu"), gamma5!()]) + open(vec![gamma5!(), g(Full, "mu")])));
    let contracted = simplify(&(free * full_vector_component("q", "mu")));
    assert_same(&contracted, &(Atom::num(2) * open(vec![q(Hat), gamma5!()])));
}

#[test]
fn projector_identities() {
    test_initialize();
    let q = |space| gamma!(vector("q", space));
    let (right, left) = (projector(true), projector(false));
    // P^2 = P, PL PR = 0.
    assert_same(
        &simplify(&open(vec![left.clone(), left.clone()])),
        &open(vec![left.clone()]),
    );
    assert_same(
        &simplify(&open(vec![left.clone(), right.clone()])),
        &Atom::Zero,
    );
    // gbar PL = PR gbar, ghat PL = PL ghat.
    assert_same(
        &simplify(&(open(vec![q(Bar), left.clone()]) - open(vec![right.clone(), q(Bar)]))),
        &Atom::Zero,
    );
    assert_same(
        &simplify(&(open(vec![q(Hat), left.clone()]) - open(vec![left.clone(), q(Hat)]))),
        &Atom::Zero,
    );
    // PR gamma PL = gbar PL, PL gamma PL = ghat PL and L <-> R.
    for (outer, inner) in [(right.clone(), left.clone()), (left.clone(), right.clone())] {
        assert_same(
            &simplify(&open(vec![outer.clone(), q(Full), inner.clone()])),
            &open(vec![q(Bar), inner.clone()]),
        );
        assert_same(
            &simplify(&open(vec![inner.clone(), q(Full), inner.clone()])),
            &open(vec![q(Hat), inner.clone()]),
        );
    }
}

#[test]
fn contraction_identities_and_the_order_of_operations() {
    test_initialize();
    let dh = Atom::var(spaces().hat());
    let g = |space, name| gamma!(slot(space, name));
    // gamma^a gamma_a; a full pair is split (every Dirac matrix is in
    // 4 + dh dimensions), so it gives 4 + dh, never d.
    for (space, value) in [
        (Full, &dh + Atom::num(4)),
        (Bar, Atom::num(4)),
        (Hat, dh.clone()),
    ] {
        assert_same(
            &simplify(&open(vec![g(space, "a"), g(space, "a")])),
            &(value * identity_matrix()),
        );
    }
    // gamma^a gamma^b gamma_a, every combination of spaces.
    let cases = [
        (Full, Full, -(&dh + Atom::num(2))),
        (Bar, Bar, Atom::num(-2)),
        (Bar, Hat, Atom::num(-4)),
        (Hat, Bar, -dh.clone()),
        (Hat, Hat, -(&dh - Atom::num(2))),
        // A full pair is split (g = gbar + ghat): gbar^a gbar^nu gbar_a +
        // ghat^a gbar^nu ghat_a, never d.
        (Full, Bar, -(&dh + Atom::num(2))),
        (Full, Hat, -(&dh + Atom::num(2))),
    ];
    // A free full index (inner Full) is itself split, through the embeddings.
    for (outer, inner, value) in cases {
        assert_same(
            &canonical(&simplify(&open(vec![
                g(outer, "a"),
                g(inner, "nu"),
                g(outer, "a"),
            ]))),
            &canonical(&simplify(&(value * open(vec![g(inner, "nu")])))),
        );
    }
    // A full pair across gamma5 is split (step 2): (-4 + dh) gamma5.
    assert_same(
        &simplify(&open(vec![g(Full, "a"), gamma5!(), g(Full, "a")])),
        &((&dh - Atom::num(4)) * open(vec![gamma5!()])),
    );
    // In a trace as well, whichever arc is chiral-free: (dh - 4) tr(gamma5 X).
    let q = |space| gamma!(vector("q", space));
    let traced = simplify(&closed(vec![
        g(Full, "a"),
        gamma5!(),
        g(Full, "a"),
        q(Bar),
        q(Bar),
    ]));
    let reference = simplify(&closed(vec![gamma5!(), q(Bar), q(Bar)]));
    assert_same(&traced, &((&dh - Atom::num(4)) * reference));
}

#[test]
fn traces_with_gamma5_and_factorisation() {
    test_initialize();
    let g = |space, name| gamma!(slot(space, name));
    let names = ["mu", "nu", "rho", "sigma"];
    // In Idenso's normalisation: tr(g g g g gamma5) = 4 epsilon (bar).
    let epsilon = FunctionBuilder::new(*EPSILON_SYMBOL)
        .add_args(names.map(|name| slot(Bar, name)))
        .finish();
    let mut word: Vec<_> = names.iter().map(|name| g(Bar, name)).collect();
    word.push(gamma5!());
    assert_same(&simplify(&closed(word)), &(Atom::num(4) * epsilon.clone()));
    // With full slashes only the barred parts contribute.
    let mut word: Vec<_> = (0..4)
        .map(|n| gamma!(vector(&format!("p{n}"), Full)))
        .collect();
    word.push(gamma5!());
    let expected = Atom::num(4)
        * FunctionBuilder::new(*EPSILON_SYMBOL)
            .add_args(
                (0..4)
                    .map(|n| vector(&format!("p{n}"), Bar))
                    .collect::<Vec<_>>(),
            )
            .finish();
    assert_same(&simplify(&closed(word)), &expected);
    // Odd traces vanish; tr(gamma5) = tr(g g gamma5) = 0.
    assert_same(
        &simplify(&closed(vec![g(Bar, "mu"), g(Hat, "nu"), g(Full, "rho")])),
        &Atom::Zero,
    );
    assert_same(
        &simplify(&closed(vec![g(Hat, "mu"), g(Hat, "nu"), gamma5!()])),
        &Atom::Zero,
    );
    // tr(B H) = tr(B) tr(H) / 4.
    assert_same(
        &simplify(&closed(vec![
            g(Bar, "mu"),
            g(Hat, "rho"),
            g(Bar, "nu"),
            g(Hat, "sigma"),
        ])),
        &(Atom::num(-4) * metric(Bar, "mu", "nu") * metric(Hat, "rho", "sigma")),
    );
}

#[test]
fn two_gamma5_traces_use_the_bmhv_exchange_signs() {
    test_initialize();
    let g = |space, name| gamma!(slot(space, name));
    // tr(gamma5 ghat gamma5 ghat) = +4 ghat (the default scheme gives -4).
    assert_same(
        &simplify(&closed(vec![
            gamma5!(),
            g(Hat, "mu"),
            gamma5!(),
            g(Hat, "nu"),
        ])),
        &(Atom::num(4) * metric(Hat, "mu", "nu")),
    );
    // tr(gamma5 g^mu gamma5 g^nu) = 4 (-gbar + ghat), here in embedding form.
    let full = simplify(&closed(vec![
        gamma5!(),
        g(Full, "mu"),
        gamma5!(),
        g(Full, "nu"),
    ]));
    let contracted =
        simplify(&(full * full_vector_component("p", "mu") * full_vector_component("q", "nu")));
    assert_same(
        &contracted,
        &(Atom::num(-4) * ETS.metric_literal(vector("p", Bar), vector("q", Bar))
            + Atom::num(4) * ETS.metric_literal(vector("p", Hat), vector("q", Hat))),
    );
}

#[test]
fn levi_civita_lives_on_the_barred_subspace() {
    test_initialize();
    let names = ["a", "b", "c", "e"];
    let epsilon = |space| {
        FunctionBuilder::new(*EPSILON_SYMBOL)
            .add_args(names.map(|name| slot(space, name)))
            .finish()
    };
    // In Idenso units: epsilon epsilon = +det gbar; 24 when closed.
    // With full slots the default scheme gives d(d-1)(d-2)(d-3).
    assert_same(&simplify(&(epsilon(Full) * epsilon(Full))), &Atom::num(24));
    assert_same(&simplify(&(epsilon(Bar) * epsilon(Bar))), &Atom::num(24));
    // A hatted index cannot reach it (Idenso admits no mixed ports): a hatted
    // embedding or a hatted vector annihilates it.
    assert_same(
        &simplify(&(epsilon(Full) * embedding(Hat, "a", "x") * embedding(Hat, "b", "y"))),
        &Atom::Zero,
    );
    let with_vectors = |space| {
        FunctionBuilder::new(*EPSILON_SYMBOL)
            .add_args(["p", "q", "r", "s"].map(|name| vector(name, space)))
            .finish()
    };
    assert_same(&simplify(&with_vectors(Hat)), &Atom::Zero);
    assert_same(&simplify(&with_vectors(Full)), &with_vectors(Bar));
    // A full slot contracted with a gamma matrix makes it barred.
    let contracted = simplify(
        &(epsilon(Full)
            * open(vec![gamma!(slot(Full, "a"))])
            * full_vector_component("p", "b")
            * full_vector_component("q", "c")
            * full_vector_component("r", "e")),
    );
    let bar_component = |name: &str, index_name: &str| {
        FunctionBuilder::new(vector_symbol(name))
            .add_arg(slot(Bar, index_name))
            .finish()
    };
    let expected = epsilon(Bar)
        * open(vec![gamma!(slot(Bar, "a"))])
        * bar_component("p", "b")
        * bar_component("q", "c")
        * bar_component("r", "e");
    assert_same(
        &canonical(
            &spaces()
                .physical_projection(&SymbolicTensor::infer(contracted).unwrap())
                .unwrap()
                .into_expression(),
        ),
        &canonical(&native(&simplify(&expected))),
    );
}

#[test]
fn physical_projection_keeps_four_dimensional_structures_and_the_tag() {
    test_initialize();
    let spaces = spaces();
    let project = |expression: Atom| {
        spaces
            .physical_projection(&SymbolicTensor::infer(expression).unwrap())
            .map(|tensor| tensor.into_expression())
    };
    let dh = Atom::var(spaces.hat());
    // P g = gbar, P ghat = 0, the scalar dh survives.
    assert_same(
        &project(metric(Full, "mu", "nu")).unwrap(),
        &native(&metric(Bar, "mu", "nu")),
    );
    assert_same(&project(metric(Hat, "mu", "nu")).unwrap(), &Atom::Zero);
    assert_same(
        &project(&dh * metric(Full, "mu", "nu")).unwrap(),
        &(&dh * native(&metric(Bar, "mu", "nu"))),
    );
    // A free full index through the barred Π becomes barred, the hatted one vanishes.
    let g = |space, name| gamma!(slot(space, name));
    let split = simplify(&open(vec![g(Full, "mu"), gamma5!()]));
    assert_same(
        &project(split).unwrap(),
        &native(&open(vec![g(Bar, "mu"), gamma5!()])),
    );
    // Hatted external momenta vanish, barred ones stay.
    let q = |space| gamma!(vector("q", space));
    assert_same(&project(open(vec![q(Full), q(Hat)])).unwrap(), &Atom::Zero);
    assert_same(
        &project(open(vec![q(Full), q(Bar)])).unwrap(),
        &native(&open(vec![q(Bar), q(Bar)])),
    );
    // An unevaluated hatted or full contraction is refused.
    for space in [Hat, Full] {
        let error = project(open(vec![g(space, "a"), g(space, "a")])).unwrap_err();
        assert!(matches!(error, BmhvError::OpenDummy(_)), "{error}");
    }
    // A barred contraction commutes with the projection.
    assert_same(
        &project(open(vec![g(Bar, "a"), g(Bar, "a")])).unwrap(),
        &native(&open(vec![g(Bar, "a"), g(Bar, "a")])),
    );
}

#[test]
fn four_dimensional_vectors_have_no_hatted_part() {
    test_initialize();
    let spaces = spaces();
    let p = vector_symbol("p");
    let declare = |expression: Atom| {
        let declared = spaces
            .declare_four_dimensional(&SymbolicTensor::infer(expression).unwrap(), [p])
            .unwrap();
        declared
            .simplify_algebra(&bmhv_settings())
            .unwrap()
            .into_expression()
    };
    // The slash of a declared vector is barred, with or without gamma5.
    assert_same(
        &declare(open(vec![gamma!(vector("p", Full)), gamma5!()])),
        &open(vec![gamma!(vector("p", Bar)), gamma5!()]),
    );
    // p.q = pbar.qbar, phat = 0.
    let dot = ETS.metric_literal(vector("p", Full), vector("q", Full));
    assert_same(
        &declare(dot),
        &ETS.metric_literal(vector("p", Bar), vector("q", Bar)),
    );
    assert_same(
        &declare(ETS.metric_literal(vector("p", Hat), vector("q", Hat))),
        &Atom::Zero,
    );
    // A full component contracted into a word: gamma^mu p_mu gamma5 = pbar-slash gamma5.
    assert_same(
        &declare(
            open(vec![gamma!(slot(Full, "mu")), gamma5!()]) * full_vector_component("p", "mu"),
        ),
        &open(vec![gamma!(vector("p", Bar)), gamma5!()]),
    );
}

#[test]
fn default_scheme_is_unchanged_on_mixed_words() {
    test_initialize();
    // The default scheme keeps mixed words inert, as documented.
    let g = |space, name| gamma!(slot(space, name));
    let word = closed(vec![g(Bar, "mu"), g(Hat, "nu")]);
    assert_eq!(simplify_with(&word, &default_settings()), word);
}

#[test]
fn embeddings_meet_their_partners_across_sums() {
    test_initialize();
    let g = |space, name| gamma!(slot(space, name));
    let q = |space| gamma!(vector("q", space));
    // A free full index of a split word meets a pure full word in another
    // factor; minimal contraction keeps sums factored, so the embeddings must
    // reach their partner themselves.
    let input = simplify(&open(vec![g(Full, "mu"), gamma5!()]))
        * closed(vec![g(Full, "mu"), q(Full), g(Full, "nu"), q(Full)]);
    let minimal = AlgebraSettings {
        contract: crate::tensor::AlgebraContraction::Minimal,
        ..bmhv_settings()
    };
    let result = simplify_with(&input, &minimal);
    let mut embedded = false;
    result.visitor(&mut |node| {
        embedded |= spaces()
            .embedding_parts(node)
            .is_some_and(|(_, full, _)| full != slot(Full, "nu").as_view());
        true
    });
    assert!(!embedded, "an embedding missed its partner: {result}");
    let full = simplify_with(&input, &bmhv_settings());
    assert_same(&canonical(&result.expand()), &canonical(&full.expand()));
}

#[test]
fn projection_reads_a_barred_vector_with_a_full_index_as_its_component() {
    test_initialize();
    let embedded = BmhvSpaces::embedding(slot(Full, "mu"), vector("p", Bar));
    let projected = spaces()
        .physical_projection(&SymbolicTensor::infer(embedded).unwrap())
        .unwrap()
        .into_expression();
    let component = FunctionBuilder::new(vector_symbol("p"))
        .add_arg(slot(Bar, "mu"))
        .finish();
    assert_same(&projected, &native(&component));
}

#[test]
fn reduced_tensor_integrals_project_through_the_embeddings() {
    test_initialize();
    let dh = Atom::var(spaces().hat());
    // What TensorReducer(d) returns for kbar/khat components written through the
    // embeddings (with the full metric), projected by the scheme
    // into the split form: khat khat -> ghat, khat^2 -> dh, kbar khat -> 0.
    assert_same(
        &simplify(&(metric(Full, "a", "b") * embedding(Hat, "a", "y") * embedding(Hat, "b", "y"))),
        &dh,
    );
    assert_same(
        &simplify(&(metric(Full, "a", "b") * embedding(Bar, "a", "x") * embedding(Bar, "b", "x"))),
        &Atom::num(4),
    );
    assert_same(
        &simplify(&(metric(Full, "a", "b") * embedding(Bar, "a", "x") * embedding(Hat, "b", "y"))),
        &Atom::Zero,
    );
    // Rank four: one pairing survives each projection pattern.
    let rank_four = (metric(Full, "a", "b") * metric(Full, "c", "e")
        + metric(Full, "a", "c") * metric(Full, "b", "e")
        + metric(Full, "a", "e") * metric(Full, "b", "c"))
        * embedding(Bar, "a", "x")
        * embedding(Bar, "b", "z")
        * embedding(Hat, "c", "y")
        * embedding(Hat, "e", "w");
    assert_same(
        &simplify(&rank_four),
        &(metric(Bar, "x", "z") * metric(Hat, "y", "w")),
    );
}

#[test]
fn embedding_in_the_full_space_is_undone_by_the_scheme() {
    test_initialize();
    let k = vector_symbol("k");
    let full_k = vector("k", Full);
    let kbar = vector("k", Bar);
    let khat = vector("k", Hat);
    let p = vector("p", Bar);
    let component = |space, name: &str| FunctionBuilder::new(k).add_arg(slot(space, name)).finish();
    let cases = [
        // a barred slash in a chiral chain and a hatted scalar product
        open(vec![
            gamma!(kbar.clone()),
            projector(false),
            gamma!(p.clone()),
        ]) * ETS.metric_literal(&khat, &khat),
        // free barred and hatted components, a barred embedding argument
        component(Bar, "x") * component(Hat, "y") * metric(Bar, "x", "z") * metric(Hat, "y", "w"),
        BmhvSpaces::embedding(slot(Full, "mu"), kbar.clone()) * ETS.metric_literal(&kbar, &p),
        // the Levi-Civita tensor with a barred loop momentum
        FunctionBuilder::new(*EPSILON_SYMBOL)
            .add_arg(slot(Bar, "a"))
            .add_arg(slot(Bar, "b"))
            .add_arg(kbar.clone())
            .add_arg(p.clone())
            .finish()
            * component(Bar, "a"),
        // a full slash in a word of one space, and a repeated hatted factor
        open(vec![gamma!(full_k.clone()), gamma!(slot(Full, "nu"))])
            * ETS.metric_literal(&khat, p_hat()).pow(Atom::num(2)),
    ];
    for case in cases {
        let tensor = SymbolicTensor::infer(case.clone()).unwrap();
        let embedded = spaces()
            .embed_in_full_space(&tensor, [full_k.clone()])
            .unwrap();
        // Only full components and full scalar products of k remain.
        let mut subspace = false;
        embedded.expression().visitor(&mut |node| {
            if let AtomView::Fun(function) = node
                && function.get_symbol() == k
            {
                let last = function.iter().last().unwrap();
                subspace |= !matches!(spaces().slot_parts(last), Some((Some(Full), _)))
                    && spaces().vector_space(node) != Some(Full);
                return false;
            }
            true
        });
        assert!(!subspace, "{}", embedded.expression());
        assert_same(
            &canonical(&simplify(embedded.expression())),
            &canonical(&simplify(&case)),
        );
    }
}

fn p_hat() -> Atom {
    vector("p", Hat)
}

#[test]
fn worked_cases_in_idenso_units() {
    test_initialize();
    let dh = Atom::var(spaces().hat());
    let g = |space, name| gamma!(slot(space, name));
    // Idenso units: Idenso's epsilon is -i times the textbook one.
    // ghat^mu gbar^nu ghat_mu = -dh gbar^nu.
    assert_same(
        &simplify(&open(vec![g(Hat, "mu"), g(Bar, "nu"), g(Hat, "mu")])),
        &(-&dh * open(vec![g(Bar, "nu")])),
    );
    // tr(g^a gb^mu gb^nu gb^rho gb^sigma g_a gamma5) = -4 i (d - 8) eps(mu,nu,rho,sigma)
    // (textbook epsilon) when the full pair is contracted in d along its
    // chiral-free interior; the scheme splits it (4 (dh - 4) eps in Idenso
    // units): the same value at d = 4 + dh, the tag of the split algebra.
    let names = ["mu", "nu", "rho", "sigma"];
    let mut word = vec![g(Full, "a")];
    word.extend(names.iter().map(|name| g(Bar, name)));
    word.extend([g(Full, "a"), gamma5!()]);
    let epsilon = FunctionBuilder::new(*EPSILON_SYMBOL)
        .add_args(names.map(|name| slot(Bar, name)))
        .finish();
    assert_same(
        &simplify(&closed(word)),
        &(Atom::num(4) * (&dh - Atom::num(4)) * epsilon),
    );
    // gamma^a gamma5 gamma_a = (dh - 4) gamma5.
    assert_same(
        &simplify(&open(vec![g(Full, "a"), gamma5!(), g(Full, "a")])),
        &((&dh - Atom::num(4)) * open(vec![gamma5!()])),
    );
    // PR kslash PL = kbar-slash PL.
    let k = |space| gamma!(vector("k", space));
    assert_same(
        &simplify(&open(vec![projector(true), k(Full), projector(false)])),
        &open(vec![k(Bar), projector(false)]),
    );
}

#[test]
fn projectors_on_every_arc_split_a_full_pair() {
    test_initialize();
    let dh = Atom::var(spaces().hat());
    let g = |space, name| gamma!(slot(space, name));
    let (right, left) = (projector(true), projector(false));
    // A projector is a chiral letter (it is not expanded into (1 - gamma5)/2):
    // gamma^a PL gamma_a = gbar^a PL gbar_a + ghat^a PL ghat_a = 4 PR + dh PL.
    assert_same(
        &simplify(&open(vec![g(Full, "a"), left.clone(), g(Full, "a")])),
        &(Atom::num(4) * open(vec![right.clone()]) + &dh * open(vec![left.clone()])),
    );
    // Between opposite projectors the hatted part vanishes exactly, so the
    // reduced Yukawa loop tr(PR g^a PL g_a) and its barred form agree, untagged.
    let yukawa = |space| {
        closed(vec![
            right.clone(),
            g(space, "a"),
            left.clone(),
            g(space, "a"),
        ])
    };
    assert_same(&simplify(&yukawa(Full)), &Atom::num(8));
    assert_same(&simplify(&yukawa(Bar)), &Atom::num(8));
    // The same for the reduced chiral vacuum polarisation, gbar^m PL g^a gbar_m PL g_a.
    let loop_word = |space| {
        closed(vec![
            g(Bar, "m"),
            left.clone(),
            g(space, "a"),
            g(Bar, "m"),
            left.clone(),
            g(space, "a"),
        ])
    };
    assert_same(&simplify(&loop_word(Full)), &simplify(&loop_word(Bar)));
}

#[test]
fn split_words_do_not_depend_on_their_writing() {
    test_initialize();
    let dh = Atom::var(spaces().hat());
    let g = |space, name| gamma!(slot(space, name));
    let q = |space| gamma!(vector("q", space));
    // gamma5 gbar^n gamma5 = -gbar^n inside a full pair: split either way.
    assert_same(
        &simplify(&open(vec![
            g(Full, "a"),
            gamma5!(),
            g(Bar, "n"),
            gamma5!(),
            g(Full, "a"),
        ])),
        &((&dh + Atom::num(2)) * open(vec![g(Bar, "n")])),
    );
    // gamma5 moved past a full matrix,
    // gamma5 gamma^a = -gamma^a gamma5 + 2 gammahat^a gamma5 (as embeddings).
    let tail = || vec![q(Bar), g(Full, "a"), q(Hat), q(Full)];
    let mut written = vec![gamma5!(), g(Full, "a")];
    written.extend(tail());
    let mut moved = vec![g(Full, "a"), gamma5!()];
    moved.extend(tail());
    let mut hat_term = vec![g(Hat, "y"), gamma5!()];
    hat_term.extend(tail());
    let rewritten = -closed(moved) + Atom::num(2) * embedding(Hat, "a", "y") * closed(hat_term);
    assert_same(&simplify(&closed(written)), &simplify(&rewritten));
    // A full matrix written as gbar + ghat through the embeddings.
    let whole = closed(vec![g(Full, "a"), g(Bar, "s"), g(Full, "a"), g(Bar, "s")]);
    let parts = closed(vec![g(Full, "a"), g(Bar, "s"), g(Bar, "x"), g(Bar, "s")])
        * embedding(Bar, "a", "x")
        + closed(vec![g(Full, "a"), g(Bar, "s"), g(Hat, "y"), g(Bar, "s")])
            * embedding(Hat, "a", "y");
    assert_same(&simplify(&whole), &simplify(&parts));
    // A hatted slash written as full minus barred, as split vertex rules do.
    let delta = |middle: Atom| {
        closed(vec![
            g(Bar, "m"),
            projector(false),
            q(Full),
            middle,
            projector(true),
            q(Full),
        ])
    };
    let difference = delta(q(Full)) - delta(q(Bar));
    assert_same(&simplify(&delta(q(Hat))), &simplify(&difference));
    // A projector written as (1 + gamma5)/2.
    let with = |chiral: Option<Atom>| {
        let mut word = vec![g(Full, "a")];
        word.extend(chiral);
        word.extend([g(Bar, "s"), g(Full, "a"), q(Hat), q(Hat)]);
        closed(word)
    };
    let expanded = (with(None) + with(Some(gamma5!()))) / Atom::num(2);
    assert_same(
        &simplify(&with(Some(projector(true)))),
        &simplify(&expanded),
    );
}

/// A random trace with one or two full pairs, slashes of every space and the
/// given chiral letters.
fn random_full_pair_word(seed: &mut u64, gammas: usize, chiral: &[Spec]) -> Vec<Spec> {
    let spaces = [Bar, Hat, Full];
    let mut word = vec![Spec::Summed(Full, 0), Spec::Summed(Full, 0)];
    if next(seed, 2) == 0 {
        let space = spaces[next(seed, 3) as usize];
        word.extend([Spec::Summed(space, 1), Spec::Summed(space, 1)]);
    }
    while word.len() < gammas {
        word.push(Spec::Slash(
            spaces[next(seed, 3) as usize],
            next(seed, 3) as usize,
        ));
    }
    for i in (1..word.len()).rev() {
        let j = next(seed, i as u64 + 1) as usize;
        word.swap(i, j);
    }
    for spec in chiral {
        let at = next(seed, word.len() as u64 + 1) as usize;
        word.insert(at, *spec);
    }
    word
}

/// The tag is a property of the integrand, not of its writing: every rotation
/// of a trace and every renaming of its summed indices gives the same
/// polynomial in `d` and `dh` (not only the same value at `dh = d - 4`), and the
/// value agrees with the Clifford oracle.
#[test]
fn full_pair_results_do_not_depend_on_rotation_or_dummy_names() {
    test_initialize();
    let mut seed = 0x7a6_0001;
    let kinematics = Kinematics::new(6, 3, &mut seed);
    let patterns: [&[Spec]; 6] = [
        &[],
        &[Spec::Gamma5],
        &[Spec::Projector(false)],
        &[Spec::Projector(true), Spec::Projector(false)],
        &[Spec::Gamma5, Spec::Gamma5],
        &[Spec::Gamma5, Spec::Projector(true)],
    ];
    let rename = |spec: &Spec| match spec {
        Spec::Summed(space, n) => Spec::Summed(*space, 1 - n),
        other => *other,
    };
    for chiral in patterns {
        for gammas in [4, 5, 6] {
            let word = random_full_pair_word(&mut seed, gammas, chiral);
            assert_trace_matches(&kinematics, std::slice::from_ref(&word));
            let reference = canonical(&simplify(&closed(
                word.iter().map(|spec| Kinematics::atom(*spec)).collect(),
            )));
            for rotation in 0..word.len() {
                for renamed in [false, true] {
                    let mut form = word.clone();
                    form.rotate_left(rotation);
                    if renamed {
                        form = form.iter().map(rename).collect();
                    }
                    let result = canonical(&simplify(&closed(
                        form.iter().map(|spec| Kinematics::atom(*spec)).collect(),
                    )));
                    assert_eq!(
                        (&result - &reference).expand(),
                        Atom::Zero,
                        "\nword {word:?}\nform {form:?}\nresult    {result}\nreference {reference}"
                    );
                }
            }
        }
    }
}

// -------------------------------------------------- every Dirac matrix in 4 + dh

// The rule of the evanescent tag: every Dirac
// matrix lives in the space of dimension `4 + dh`, also in a word made only of
// full matrices without gamma5, so no Dirac word leaves the full dimension `d`
// and the value of a word is a polynomial in `dh` alone. The oracle gives that
// polynomial: the Clifford algebra in `D` dimensions is exact BMHV with
// `dh = D - 4`, and a word of `n` matrices has degree at most `n / 2` in `dh`,
// so the interpolation through `D = 4, ..., 9` is exact for `n <= 10`.

/// The oracle dimensions of the polynomials in `dh`.
const DH_DIMENSIONS: [usize; 6] = [4, 5, 6, 7, 8, 9];

/// Oracle kinematics in each of `dimensions` whose vectors share their
/// components on the common axes, so that a barred scalar product or
/// Levi-Civita tensor has one value in all of them.
fn shared_kinematics(dimensions: &[usize], count: usize, seed: &mut u64) -> Vec<Kinematics> {
    let largest = *dimensions.iter().max().unwrap();
    let common = Kinematics::new(largest, count, seed);
    dimensions
        .iter()
        .map(|&dimension| Kinematics {
            dimension,
            vectors: common
                .vectors
                .iter()
                .map(|components| components[..dimension].to_vec())
                .collect(),
        })
        .collect()
}

/// The value of the product of the traces of `words` in `4 + dh`, from
/// the oracle alone: the polynomial in `dh` through its values in the
/// dimensions of `family`. Only barred slashes may occur in `words`.
fn oracle_polynomial(family: &[Kinematics], words: &[Vec<Spec>]) -> Atom {
    assert!(
        words
            .iter()
            .flatten()
            .all(|spec| !matches!(spec, Spec::Slash(Hat | Full, _) | Spec::Shared(_))),
        "only barred slashes have a value independent of D: {words:?}"
    );
    let dh = Atom::var(spaces().hat());
    let scale = Atom::num(1i64 << projector_count(words));
    let points: Vec<(i64, Atom)> = family
        .iter()
        .map(|kinematics| {
            (
                kinematics.dimension as i64 - 4,
                Atom::num(kinematics.oracle_trace_product(words)) / &scale,
            )
        })
        .collect();
    points
        .iter()
        .enumerate()
        .fold(Atom::Zero, |sum, (i, (at, value))| {
            let basis = points
                .iter()
                .enumerate()
                .filter(|(j, _)| *j != i)
                .fold(Atom::one(), |product, (_, (node, _))| {
                    product * (&dh - Atom::num(*node)) / Atom::num(at - node)
                });
            sum + value * basis
        })
        .expand()
}

/// `expression` (a product of traces equal to that of `words`) simplifies to
/// the oracle polynomial in `dh`, without `d`; returns the simplified form.
#[track_caller]
fn assert_dh_polynomial(family: &[Kinematics], expression: &Atom, words: &[Vec<Spec>]) -> Atom {
    let result = simplify(expression);
    assert!(
        !leaves_full_dimension(&result),
        "a Dirac word left the full dimension: {result}\nfrom {expression}"
    );
    let expected = oracle_polynomial(family, words);
    assert_same(&family[0].evaluate(result.as_view(), false), &expected);
    result
}

/// Whether `expression` mentions the full dimension `d` outside the full port
/// of an embedding tensor (the only place the scheme leaves it in a Dirac
/// result: a free full index of the word) and the names of its subspaces.
fn leaves_full_dimension(expression: &Atom) -> bool {
    let spaces = spaces();
    let mut found = false;
    expression.visitor(&mut |node| {
        if found
            || spaces.embedding_parts(node).is_some()
            || matches!(spaces.space(node), Some(Bar | Hat))
        {
            return false;
        }
        found |= matches!(node, AtomView::Var(variable) if variable.get_symbol() == spaces.full());
        true
    });
    found
}

fn trace_of(word: &[Spec]) -> Atom {
    closed(word.iter().map(|spec| Kinematics::atom(*spec)).collect())
}

/// A word of full matrices without gamma5 is in
/// `4 + dh` dimensions, `tr(g^a g^c g_a g_c) = -4 (2 + dh) (4 + dh)`, not the
/// `d`-dimensional `-4 (d - 2) d` (the same value at `dh = d - 4`, another tag).
#[test]
fn four_plus_dh_pure_full_trace_is_a_polynomial_in_dh() {
    test_initialize();
    let family = shared_kinematics(&DH_DIMENSIONS, 0, &mut 1);
    let word = vec![
        Spec::Summed(Full, 0),
        Spec::Summed(Full, 1),
        Spec::Summed(Full, 0),
        Spec::Summed(Full, 1),
    ];
    let result = assert_dh_polynomial(&family, &trace_of(&word), &[word]);
    // The oracle polynomial is the Clifford algebra of dimension D = 4 + dh:
    // g^a g^c g_a = -(D - 2) g^c and g^c g_c = D.
    let dh = Atom::var(spaces().hat());
    assert_same(
        &result,
        &(Atom::num(-4) * (&dh + Atom::num(2)) * (&dh + Atom::num(4))),
    );
}

/// Context independence: the chain
/// `g^a g^c g_a` simplified alone and then closed with `gbar_c P_L` gives the
/// trace simplified at once, `-8 (2 + dh)`. A chain alone in `d` and the
/// trace in `4 + dh` would give a subgraph evaluated first another tag than
/// inside the whole graph.
#[test]
fn four_plus_dh_a_chain_has_the_same_tag_alone_and_inside_a_chiral_trace() {
    test_initialize();
    let family = shared_kinematics(&DH_DIMENSIONS, 0, &mut 1);
    let g = |space, name| gamma!(slot(space, name));
    let alone = simplify(&open(vec![g(Full, "a"), g(Full, "c"), g(Full, "a")]));
    assert!(
        !leaves_full_dimension(&alone),
        "the chain alone left the full dimension: {alone}"
    );
    // The rest of the trace runs from the chain's end back to its start; the
    // full index c meets the barred gamma through the embedding.
    let rest = chain!(
        bis!(4, symbol!("bmhv_test::j")),
        bis!(4, symbol!("bmhv_test::i"));
        vec![g(Bar, "x"), projector(false)]
    ) * embedding(Bar, "c", "x");
    let inserted = simplify(&(alone * rest));
    let at_once = closed(vec![
        g(Full, "a"),
        g(Full, "c"),
        g(Full, "a"),
        g(Bar, "x"),
        projector(false),
    ]) * embedding(Bar, "c", "x");
    // g^c Π(c, x) gbar^x is gbar^c gbar_c.
    let words = [vec![
        Spec::Summed(Full, 0),
        Spec::Summed(Bar, 1),
        Spec::Summed(Full, 0),
        Spec::Summed(Bar, 1),
        Spec::Projector(false),
    ]];
    let at_once = assert_dh_polynomial(&family, &at_once, &words);
    assert_same(&inserted, &at_once);
}

/// Seven sample words W1-W7 (full, barred and hatted matrices, chiral letters):
/// each simplifies to the oracle polynomial in `dh`. W6 is a hatted pair
/// written as full minus barred (as split vertex rules do), compared with the
/// oracle of the hatted pair; W7 is the pure-full chain inside a chiral trace.
#[test]
fn four_plus_dh_sample_words_are_the_oracle_polynomials() {
    test_initialize();
    let mut seed = 0x5eed_00a1;
    let family = shared_kinematics(&DH_DIMENSIONS, 4, &mut seed);
    let g = |space, name| gamma!(slot(space, name));
    let (right, left) = (projector(true), projector(false));
    let from_specs = |word: Vec<Spec>| (trace_of(&word), word);
    let cases: Vec<(&str, Atom, Vec<Spec>)> = vec![
        {
            let (expression, word) = from_specs(vec![
                Spec::Projector(true),
                Spec::Summed(Full, 0),
                Spec::Projector(false),
                Spec::Summed(Full, 0),
            ]);
            ("W1 tr(PR g^a PL g_a)", expression, word)
        },
        {
            let (expression, word) = from_specs(vec![
                Spec::Summed(Full, 0),
                Spec::Summed(Bar, 1),
                Spec::Summed(Full, 0),
                Spec::Summed(Bar, 1),
            ]);
            ("W2 tr(g^a gb^m g_a gb_m)", expression, word)
        },
        {
            let (expression, word) = from_specs(vec![
                Spec::Summed(Full, 0),
                Spec::Summed(Full, 1),
                Spec::Summed(Full, 0),
                Spec::Summed(Full, 1),
            ]);
            ("W3 tr(g^a g^c g_a g_c)", expression, word)
        },
        {
            let (expression, word) = from_specs(vec![
                Spec::Summed(Full, 0),
                Spec::Slash(Bar, 0),
                Spec::Slash(Bar, 1),
                Spec::Summed(Full, 0),
                Spec::Slash(Bar, 2),
                Spec::Slash(Bar, 3),
                Spec::Gamma5,
            ]);
            ("W4 tr(g^a pb0 pb1 g_a pb2 pb3 g5)", expression, word)
        },
        {
            let (expression, word) = from_specs(vec![
                Spec::Summed(Full, 0),
                Spec::Projector(false),
                Spec::Summed(Full, 0),
                Spec::Slash(Bar, 0),
                Spec::Slash(Bar, 1),
            ]);
            ("W5 tr(g^a PL g_a pb0 pb1)", expression, word)
        },
        (
            "W6 tr((g^a - gb^a) g_a PL gb^m PR gb_m)",
            closed(vec![
                g(Full, "a"),
                g(Full, "a"),
                left.clone(),
                g(Bar, "m"),
                right.clone(),
                g(Bar, "m"),
            ]) - closed(vec![
                g(Bar, "x"),
                g(Full, "a"),
                left.clone(),
                g(Bar, "m"),
                right.clone(),
                g(Bar, "m"),
            ]) * embedding(Bar, "a", "x"),
            vec![
                Spec::Summed(Hat, 0),
                Spec::Summed(Hat, 0),
                Spec::Projector(false),
                Spec::Summed(Bar, 1),
                Spec::Projector(true),
                Spec::Summed(Bar, 1),
            ],
        ),
        (
            "W7 tr(g^a g^c g_a gb_c PL)",
            closed(vec![
                g(Full, "a"),
                g(Full, "c"),
                g(Full, "a"),
                g(Bar, "x"),
                left.clone(),
            ]) * embedding(Bar, "c", "x"),
            vec![
                Spec::Summed(Full, 0),
                Spec::Summed(Bar, 1),
                Spec::Summed(Full, 0),
                Spec::Summed(Bar, 1),
                Spec::Projector(false),
            ],
        ),
    ];
    for (label, expression, word) in cases {
        let result = simplify(&expression);
        assert!(
            !leaves_full_dimension(&result),
            "{label}: left the full dimension: {result}"
        );
        assert_same(
            &family[0].evaluate(result.as_view(), false),
            &oracle_polynomial(&family, &[word]),
        );
    }
}

/// No Dirac word leaves the full dimension `d`, with or without gamma5: random
/// traces and open chains (words of every space, pure full words included)
/// are free of `d` and agree with the oracle.
#[test]
fn four_plus_dh_no_dirac_word_leaves_the_full_dimension() {
    test_initialize();
    let mut seed = 0x5eed_00a2;
    for dimension in [6, 8] {
        let kinematics = Kinematics::new(dimension, 4, &mut seed);
        for (gamma5s, projectors) in [(0, 0), (0, 0), (1, 0), (0, 1), (2, 0)] {
            for length in [1, 2, 3, 4, 5, 6] {
                let word = random_word(&mut seed, length, gamma5s, projectors, 0);
                let atoms = || word.iter().map(|spec| Kinematics::atom(*spec)).collect();
                for result in [simplify(&closed(atoms())), simplify(&open(atoms()))] {
                    assert!(
                        !leaves_full_dimension(&result),
                        "word {word:?} left the full dimension: {result}"
                    );
                }
                assert_trace_matches(&kinematics, std::slice::from_ref(&word));
                assert_chain_matches(&kinematics, &word);
            }
        }
    }
}

/// Two open chains of full matrices that close into one trace: the closed
/// word is split like a trace written at once, `-4 (2 + dh) (4 + dh)`, so a
/// trace formed by the contraction of chains never reaches a kernel in `d`.
#[test]
fn four_plus_dh_chains_closing_into_a_pure_full_trace_are_split() {
    test_initialize();
    let family = shared_kinematics(&DH_DIMENSIONS, 0, &mut 1);
    let g = |space, name| gamma!(slot(space, name));
    let (i, j) = (
        bis!(4, symbol!("bmhv_test::i")),
        bis!(4, symbol!("bmhv_test::j")),
    );
    let closing = chain!(i.clone(), j.clone(); vec![g(Full, "a"), g(Full, "c")])
        * chain!(j, i; vec![g(Full, "a"), g(Full, "c")]);
    let word = vec![
        Spec::Summed(Full, 0),
        Spec::Summed(Full, 1),
        Spec::Summed(Full, 0),
        Spec::Summed(Full, 1),
    ];
    let at_once = assert_dh_polynomial(&family, &trace_of(&word), std::slice::from_ref(&word));
    let closed_from_chains = assert_dh_polynomial(&family, &closing, &[word]);
    assert_same(&closed_from_chains, &at_once);
}

/// The same pure-full trace written as separate matrices with explicit spinor
/// indices, as a vertex-and-propagator numerator is: the algebra joins them
/// into a trace only after each full matrix is split.
#[test]
fn four_plus_dh_separate_full_matrices_joined_into_a_trace_are_split() {
    test_initialize();
    let family = shared_kinematics(&DH_DIMENSIONS, 0, &mut 1);
    let spin = |n: usize| bis!(4, symbol!(&format!("bmhv_test::s{}", n % 4)));
    let labels = ["a", "c", "a", "c"];
    let separate = labels
        .iter()
        .enumerate()
        .fold(Atom::one(), |product, (n, label)| {
            product
                * FunctionBuilder::new(AGS.gamma)
                    .add_arg(spin(n))
                    .add_arg(spin(n + 1))
                    .add_arg(slot(Full, label))
                    .finish()
        });
    let word = vec![
        Spec::Summed(Full, 0),
        Spec::Summed(Full, 1),
        Spec::Summed(Full, 0),
        Spec::Summed(Full, 1),
    ];
    let at_once = assert_dh_polynomial(&family, &trace_of(&word), std::slice::from_ref(&word));
    let joined = assert_dh_polynomial(&family, &separate, &[word]);
    assert_same(&joined, &at_once);
}

/// The physical projection of an even trace of full matrices with free
/// indices is the four-dimensional trace: the split word's hatted part leaves with its hatted ports.
#[test]
fn four_plus_dh_projection_of_an_even_full_trace_is_the_barred_trace() {
    test_initialize();
    let g = |space, name| gamma!(slot(space, name));
    let names = ["mu", "nu", "rho", "sigma"];
    let full = simplify(&closed(names.iter().map(|name| g(Full, name)).collect()));
    let projected = spaces()
        .physical_projection(&SymbolicTensor::infer(full).unwrap())
        .unwrap()
        .into_expression();
    let barred = simplify_with(
        &native(&closed(names.iter().map(|name| g(Bar, name)).collect())),
        &default_settings(),
    );
    assert_same(&canonical(&projected), &canonical(&barred));
}

/// `words` written as separate gamma matrices with explicit spinor indices
/// (word `w` runs over the spinor indices `s{w}_0, s{w}_1, ...`), as a
/// numerator of vertices and propagators is.
fn separate(words: &[Vec<Spec>]) -> Atom {
    let mut product = Atom::one();
    for (w, word) in words.iter().enumerate() {
        let spin = |n: usize| bis!(4, symbol!(&format!("bmhv_test::s{w}_{}", n % word.len())));
        for (n, spec) in word.iter().enumerate() {
            let argument = match spec {
                Spec::Slash(space, k) => vector(&format!("p{k}"), *space),
                Spec::Summed(space, k) => slot(*space, &format!("a{k}")),
                Spec::Shared(k) => slot(Full, &format!("m{k}")),
                Spec::Gamma5 | Spec::Projector(_) => {
                    panic!("only gamma matrices are written separately")
                }
            };
            product *= FunctionBuilder::new(AGS.gamma)
                .add_arg(spin(n))
                .add_arg(spin(n + 1))
                .add_arg(argument)
                .finish();
        }
    }
    product
}

/// `words` written as separate matrices simplify to the oracle value and to
/// the canonical form of the traces written at once.
#[track_caller]
fn assert_separate_matches(kinematics: &Kinematics, words: &[Vec<Spec>]) {
    assert_trace_matches(kinematics, words);
    let at_once = words
        .iter()
        .fold(Atom::one(), |product, word| product * trace_of(word));
    let at_once = simplify(&at_once);
    let joined = simplify(&separate(words));
    assert!(
        !leaves_full_dimension(&joined),
        "a joined word left the full dimension: {joined}"
    );
    let expected = Atom::num(kinematics.oracle_trace_product(words));
    assert_same(&kinematics.scalar(joined.as_view()), &expected);
    assert_same(&canonical(&joined), &canonical(&at_once));
}

/// Full slashes written as separate matrices in a word that also has barred or
/// hatted matrices: each full slash is split, `kslash = kbar-slash +
/// khat-slash`, before the algebra joins the word. Dropping the hatted part
/// of the slash changes the value (`gbar_a khat-slash gbar^a = -4 khat-slash`).
#[test]
fn four_plus_dh_separate_full_slashes_in_a_mixed_word_are_split() {
    test_initialize();
    let mut seed = 0x5eed_00a3;
    for dimension in [6, 8] {
        let kinematics = Kinematics::new(dimension, 3, &mut seed);
        for space in [Bar, Hat] {
            assert_separate_matches(
                &kinematics,
                &[vec![
                    Spec::Slash(Full, 0),
                    Spec::Summed(space, 0),
                    Spec::Slash(Full, 1),
                    Spec::Summed(space, 0),
                ]],
            );
            assert_separate_matches(
                &kinematics,
                &[vec![
                    Spec::Slash(Full, 0),
                    Spec::Slash(space, 2),
                    Spec::Summed(Full, 0),
                    Spec::Slash(Full, 1),
                    Spec::Summed(Full, 0),
                    Spec::Slash(space, 1),
                ]],
            );
        }
    }
}

/// A trace of full matrices alone, written at once or as separate matrices
/// (the reviewer's case `tr(kslash g^a pslash g_a)` among them), is evaluated
/// by the kernel in `4 + dh` without the `2^n` split; random words with full
/// slashes, summed pairs and free full indices shared between two traces
/// agree with the oracle and with each other.
#[test]
fn four_plus_dh_pure_full_traces_use_the_kernel_in_four_plus_dh() {
    test_initialize();
    let mut seed = 0x5eed_00a4;
    for dimension in [6, 8] {
        let kinematics = Kinematics::new(dimension, 4, &mut seed);
        assert_separate_matches(
            &kinematics,
            &[vec![
                Spec::Slash(Full, 0),
                Spec::Summed(Full, 0),
                Spec::Slash(Full, 1),
                Spec::Summed(Full, 0),
            ]],
        );
        for length in [2, 3, 4, 5, 6, 8] {
            let mut word = random_word(&mut seed, length, 0, 0, 0);
            for spec in &mut word {
                match spec {
                    Spec::Slash(space, _) | Spec::Summed(space, _) => *space = Full,
                    _ => {}
                }
            }
            assert_separate_matches(&kinematics, std::slice::from_ref(&word));
        }
        use Spec::{Shared, Slash, Summed};
        let pairs = [
            (
                vec![
                    Slash(Full, 0),
                    Shared(0),
                    Summed(Full, 0),
                    Slash(Full, 1),
                    Summed(Full, 0),
                    Slash(Full, 2),
                ],
                vec![Shared(0), Slash(Full, 3), Slash(Full, 1), Slash(Full, 0)],
            ),
            (
                vec![
                    Shared(0),
                    Slash(Full, 0),
                    Summed(Full, 0),
                    Shared(1),
                    Summed(Full, 0),
                    Slash(Full, 1),
                ],
                vec![Shared(1), Slash(Full, 2), Shared(0), Slash(Full, 3)],
            ),
        ];
        for (first, second) in pairs {
            assert_separate_matches(&kinematics, &[first, second]);
        }
    }
}

/// A long vector-like fermion loop: twelve full matrices (eight slashes, two
/// summed pairs), written at once and as separate matrices. The kernel avoids
/// the `2^12` split (about a minute in a debug build, against a few seconds
/// with the kernel); the value is the oracle's in `D = 6`.
#[test]
fn four_plus_dh_long_pure_full_trace_is_evaluated_without_the_split() {
    test_initialize();
    let mut seed = 0x5eed_00a5;
    let kinematics = Kinematics::new(6, 4, &mut seed);
    let word = vec![
        Spec::Slash(Full, 0),
        Spec::Summed(Full, 0),
        Spec::Slash(Full, 1),
        Spec::Slash(Full, 2),
        Spec::Summed(Full, 1),
        Spec::Slash(Full, 3),
        Spec::Summed(Full, 0),
        Spec::Slash(Full, 0),
        Spec::Slash(Full, 2),
        Spec::Summed(Full, 1),
        Spec::Slash(Full, 1),
        Spec::Slash(Full, 3),
    ];
    assert_separate_matches(&kinematics, &[word]);
}

/// The pure-full kernel is the path taken, not the split: a trace node of full
/// matrices alone and a closed cycle of separate full matrices are replaced by
/// a scalar in one step, with no gamma matrix and no trace left (the split
/// would leave `2^n` barred and hatted words for the scheduler). A cycle with
/// a barred matrix is not taken by the kernel.
#[test]
fn four_plus_dh_pure_full_kernel_replaces_the_word_in_one_step() {
    test_initialize();
    let spaces = spaces();
    let has_gamma = |atom: &Atom| {
        let mut found = false;
        atom.visitor(&mut |node| {
            found |= matches!(node, AtomView::Fun(f)
                if f.get_symbol() == AGS.gamma || f.get_symbol() == SPENSO_TAG.trace);
            !found
        });
        found
    };
    let word = vec![
        Spec::Slash(Full, 0),
        Spec::Summed(Full, 0),
        Spec::Shared(0),
        Spec::Slash(Full, 1),
        Spec::Summed(Full, 0),
        Spec::Shared(1),
    ];
    let trace = trace_of(&word);
    let tensor = SymbolicTensor::infer(trace.clone()).unwrap();
    let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([&tensor]);
    let labels = SplitLabels::private(&dummies);
    let evaluated = spaces
        .split_full_word(trace.as_view(), &labels, true)
        .expect("a pure-full trace is rewritten");
    assert!(!has_gamma(&evaluated), "not evaluated: {evaluated}");
    let product = separate(std::slice::from_ref(&word));
    let AtomView::Mul(factors) = product.as_view() else {
        panic!("a product of matrices");
    };
    let factors: Vec<_> = factors.iter().collect();
    let evaluated = spaces
        .full_cycles(&factors, &labels)
        .expect("a closed cycle of full matrices is evaluated");
    assert!(!has_gamma(&evaluated), "not evaluated: {evaluated}");
    let mixed = separate(&[vec![
        Spec::Slash(Full, 0),
        Spec::Summed(Bar, 0),
        Spec::Slash(Full, 1),
        Spec::Summed(Bar, 0),
    ]]);
    let AtomView::Mul(factors) = mixed.as_view() else {
        panic!("a product of matrices");
    };
    let factors: Vec<_> = factors.iter().collect();
    assert_eq!(spaces.full_cycles(&factors, &labels), None);
}

/// A Dirac word and a bosonic metric trace in one product: the open full pair
/// `gamma^a gamma_a` and the closed full trace `tr(gamma^a gamma_a)` give
/// `4 + dh`, while the closed full metric `g^b_b` beside them, outside any
/// Dirac word, stays `d`.
#[test]
fn four_plus_dh_dirac_words_beside_a_bosonic_metric_trace() {
    test_initialize();
    let (d, dh) = (Atom::var(spaces().full()), Atom::var(spaces().hat()));
    let g = |name| gamma!(slot(Full, name));
    let bosonic = metric(Full, "b", "b");
    assert_same(
        &simplify(&(open(vec![g("a"), g("a")]) * &bosonic)),
        &((&dh + Atom::num(4)) * &d * identity_matrix()),
    );
    assert_same(
        &simplify(&(closed(vec![g("a"), g("a")]) * &bosonic)),
        &(Atom::num(4) * (&dh + Atom::num(4)) * &d),
    );
}

/// A two-`gamma5` trace over an unrelated Lorentz dimension stays unevaluated
/// under the BMHV scheme, while `gamma0` still anticommutes with `gamma5`.
#[test]
fn unrelated_dimension_two_gamma5_trace_stays_inert_in_bmhv() {
    test_initialize();
    let other = Atom::var(symbol!("bmhv_test::D_other"));
    let other_slot =
        |name: &str| LibraryRep::from(Minkowski {}).to_symbolic([other.clone(), index(name)]);
    let word = closed(vec![
        gamma5!(),
        gamma!(other_slot("mu")),
        gamma5!(),
        gamma!(other_slot("nu")),
    ]);
    assert_eq!(simplify(&word), word);
    let g0_trace = trace!(
        Bispinor {}.new_rep(4).to_symbolic([]),
        gamma5!(),
        gamma0!(),
        gamma5!(),
        gamma0!()
    );
    assert_same(&simplify(&g0_trace), &Atom::num(-4));
}

/// Uniformly transposed full traces normalize to forward orientation before
/// BMHV dispatch (giving `4 * (4 + dh)` rather than `4 * d`), and reversed
/// open-chain full pairs never contract in `d` behind BMHV's back.
#[test]
fn transposed_full_trace_and_reversed_open_chain_keep_four_plus_dh() {
    test_initialize();
    let dh = Atom::var(spaces().hat());
    let rev_gamma = |name: &str| {
        FunctionBuilder::new(AGS.gamma)
            .add_arg(Atom::var(SPENSO_TAG.chain_out))
            .add_arg(Atom::var(SPENSO_TAG.chain_in))
            .add_arg(slot(Full, name))
            .finish()
    };
    let rev_trace = trace!(
        Bispinor {}.new_rep(4).to_symbolic([]),
        rev_gamma("mu"),
        rev_gamma("mu")
    );
    let fwd_trace = trace!(
        Bispinor {}.new_rep(4).to_symbolic([]),
        gamma!(slot(Full, "mu")),
        gamma!(slot(Full, "mu"))
    );
    let expected = Atom::num(4) * (&dh + Atom::num(4));
    assert_same(&simplify(&rev_trace), &expected);
    assert_same(&simplify(&fwd_trace), &expected);

    let rev_open = chain!(
        bis!(4, bmhv_rev_i),
        bis!(4, bmhv_rev_j),
        rev_gamma("mu"),
        rev_gamma("mu")
    );
    let reduced_open = simplify(&rev_open);
    assert_eq!(reduced_open, rev_open);

    // Mixed orientation with a forward full pair: `normalize_word` declines
    // because of the reversed factor, and the generic Clifford pass must leave
    // the word opaque instead of bubbling/contracting the full pair in `d`.
    let rev_bar = FunctionBuilder::new(AGS.gamma)
        .add_arg(Atom::var(SPENSO_TAG.chain_out))
        .add_arg(Atom::var(SPENSO_TAG.chain_in))
        .add_arg(slot(Bar, "nu"))
        .finish();
    let mixed_open = chain!(
        bis!(4, bmhv_rev_i),
        bis!(4, bmhv_rev_j),
        gamma!(slot(Full, "mu")),
        gamma!(slot(Full, "mu")),
        rev_bar
    );
    let no_traces = AlgebraSettings {
        gamma: Some(
            GammaSimplifySettings::default()
                .with_scheme(GammaScheme::Bmhv(spaces()))
                .without_trace_evaluation(),
        ),
        epsilon: true,
        max_passes: Some(16),
        ..Default::default()
    };
    let reduced_mixed = SymbolicTensor::infer(mixed_open.clone())
        .unwrap()
        .simplify_algebra(&no_traces)
        .unwrap();
    assert_eq!(
        reduced_mixed.reduction_status(),
        crate::tensor::ReductionStatus::Complete
    );
    assert_eq!(reduced_mixed.into_expression(), mixed_open);
}

/// BMHV respects `evaluate_traces = false` and `GammaOutput::Chains` for both
/// pre-collected traces and explicit-index fermion cycles.
#[test]
fn bmhv_respects_evaluate_traces_false_and_chains_output() {
    test_initialize();
    let g_mu = gamma!(slot(Full, "mu"));
    let collected_trace = trace!(
        Bispinor {}.new_rep(4).to_symbolic([]),
        g_mu.clone(),
        g_mu.clone()
    );
    let explicit_cycle = closed(vec![g_mu.clone(), g_mu]);

    let no_traces = AlgebraSettings {
        gamma: Some(
            GammaSimplifySettings::default()
                .with_scheme(GammaScheme::Bmhv(spaces()))
                .without_trace_evaluation(),
        ),
        epsilon: true,
        ..Default::default()
    };
    let chains_only = AlgebraSettings {
        gamma: Some(GammaSimplifySettings {
            output: GammaOutput::Chains,
            ..GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces()))
        }),
        epsilon: true,
        ..Default::default()
    };

    for (label, settings) in [("no_traces", no_traces), ("chains_only", chains_only)] {
        assert_eq!(
            simplify_with(&collected_trace, &settings),
            collected_trace,
            "{label} (collected) should preserve the exact trace node"
        );
        let reduced_cycle = simplify_with(&explicit_cycle, &settings);
        let mut has_trace = false;
        reduced_cycle.as_view().visitor(&mut |node| {
            has_trace |= matches!(node, AtomView::Fun(f) if f.get_symbol() == SPENSO_TAG.trace);
            !has_trace
        });
        assert!(
            has_trace,
            "{label} (explicit_cycle) unexpectedly evaluated the trace: {reduced_cycle}"
        );
    }
}

/// `physical_projection` counts explicit slot multiplicities through positive
/// integral powers so hatted and full `V(mink(D, a))^2` fail with
/// `OpenDummy`, while products of distinct free hatted slots still project to 0.
#[test]
fn physical_projection_rejects_summed_indices_in_powers() {
    test_initialize();
    let v_hat_sym = spenso::vector_symbol!("bmhv_pow::v_hat");
    let w_hat_sym = spenso::vector_symbol!("bmhv_pow::w_hat");
    let v_full_sym = spenso::vector_symbol!("bmhv_pow::v_full");
    let v_hat = FunctionBuilder::new(v_hat_sym)
        .add_arg(slot(Hat, "a"))
        .finish();
    let w_hat = FunctionBuilder::new(w_hat_sym)
        .add_arg(slot(Hat, "b"))
        .finish();
    let v_full = FunctionBuilder::new(v_full_sym)
        .add_arg(slot(Full, "a"))
        .finish();

    let hat_sq = SymbolicTensor::infer(v_hat.clone() * &v_hat).unwrap();
    assert!(matches!(
        spaces().physical_projection(&hat_sq),
        Err(BmhvError::OpenDummy(_))
    ));
    let full_sq = SymbolicTensor::infer(v_full.clone() * &v_full).unwrap();
    assert!(matches!(
        spaces().physical_projection(&full_sq),
        Err(BmhvError::OpenDummy(_))
    ));
    let distinct = SymbolicTensor::infer(&v_hat * &w_hat).unwrap();
    assert_eq!(
        spaces()
            .physical_projection(&distinct)
            .unwrap()
            .into_expression(),
        Atom::Zero
    );
}

/// A trace already in `trace(...)` notation (both standalone and multiplied by
/// a bosonic tensor) must not bypass BMHV's `4 + dh` rule through the terminal
/// trace fast-path.
#[test]
fn precollected_pure_full_trace_uses_four_plus_dh_in_bmhv() {
    test_initialize();
    let dh = Atom::var(spaces().hat());
    let g_mu = gamma!(slot(Full, "mu"));
    let precollected = spenso::trace!(Bispinor {}.new_rep(4).to_symbolic([]), g_mu.clone(), g_mu);
    assert_same(
        &simplify(&precollected),
        &(Atom::num(4) * (&dh + Atom::num(4))),
    );
    let spectator = metric(Full, "a", "b");
    assert_same(
        &simplify(&(&precollected * &spectator)),
        &(Atom::num(4) * (&dh + Atom::num(4)) * &spectator),
    );
}

/// Each word splits a free full index with its own labels. Summands that
/// reduce to one structure must still merge, and words that differ only in a
/// contracted label must cancel, without a later physical projection.
#[test]
fn free_full_index_splits_merge_across_words_and_summands() {
    test_initialize();
    let word = |summed: &str, middle: Atom| {
        open(vec![
            gamma!(slot(Full, "mu")),
            gamma!(slot(Full, summed)),
            middle,
            gamma!(slot(Full, summed)),
        ])
    };
    let middles = [
        gamma!(slot(Full, "nu")),
        gamma5!(),
        gamma!(vector("p", Full)) + gamma5!(),
    ];
    for middle in middles {
        let difference = word("a", middle.clone()) - word("b", middle.clone());
        assert_eq!(simplify(&difference), Atom::Zero, "{middle}");
    }
    // gamma^mu (-(2 + dh) gamma^nu): one summand per pair of subspaces of mu
    // and nu, barred matrices ahead of hatted ones.
    let reduced = simplify(&word("a", gamma!(slot(Full, "nu"))));
    assert!(
        matches!(reduced.as_view(), AtomView::Add(sum) if sum.get_nargs() == 4),
        "{reduced}"
    );
    let part =
        |space, full: &str, sub: &str| (embedding(space, full, sub), gamma!(slot(space, sub)));
    let ((mu_bar, gamma_m_bar), (mu_hat, gamma_m_hat)) =
        (part(Bar, "mu", "m"), part(Hat, "mu", "mh"));
    let ((nu_bar, gamma_n_bar), (nu_hat, gamma_n_hat)) =
        (part(Bar, "nu", "n"), part(Hat, "nu", "nh"));
    let product = &mu_bar * &nu_bar * open(vec![gamma_m_bar.clone(), gamma_n_bar.clone()])
        - &mu_hat * &nu_bar * open(vec![gamma_n_bar, gamma_m_hat.clone()])
        + &mu_bar * &nu_hat * open(vec![gamma_m_bar, gamma_n_hat.clone()])
        + &mu_hat * &nu_hat * open(vec![gamma_m_hat, gamma_n_hat]);
    let expected = -(Atom::num(2) + index("dh")) * product;
    assert_same(&canonical(&reduced), &canonical(&expected));
}

/// The barred component `name(mink(slice(d, 0, 4), label))`.
fn bar_component(name: &str, label: &str) -> Atom {
    FunctionBuilder::new(vector_symbol(name))
        .add_arg(slot(Bar, label))
        .finish()
}

/// `tr(gamma^mu kslash)` for full `mu` and `k`: the trace splits the free
/// index `mu` into both subspaces.
fn free_index_trace() -> Atom {
    closed(vec![gamma!(slot(Full, "mu")), gamma!(vector("k", Full))])
}

/// Simplifying `rest + split` simplifies each summand on its own, and the
/// split introduces embeddings of the free index `mu`.
#[track_caller]
fn assert_split_beside(rest: &Atom, split: &Atom) {
    let alone = simplify(split);
    assert!(alone.contains_symbol(ETS.proj), "{alone}");
    let combined = simplify(&(rest + split));
    assert_same(&canonical(&combined), &canonical(&(simplify(rest) + alone)));
}

/// A free full index splits with labels of its own. Barred labels that the
/// input already carries keep their roles: `Π(mu, x) V(y) - Π(mu, y) V(x)`
/// keeps both free ports and does not cancel.
#[test]
fn free_full_index_splits_keep_free_subspace_ports() {
    test_initialize();
    let ports = embedding(Bar, "mu", "x") * bar_component("V", "y")
        - embedding(Bar, "mu", "y") * bar_component("V", "x");
    assert_same(&simplify(&ports), &ports);
    // The free index mu splits in the same pass.
    let split = free_index_trace() * bar_component("V", "x") * bar_component("W", "y");
    assert_split_beside(&ports, &split);
}

/// Summed barred labels that the input already carries stay independent of
/// the split labels: `Π(mu, x) A(x) B(y) C(y) + Π(mu, y) A(y) B(x) C(x)`
/// keeps two contractions per summand.
#[test]
fn free_full_index_splits_keep_summed_subspace_labels() {
    test_initialize();
    let summed = |first: &str, second: &str| {
        embedding(Bar, "mu", first)
            * bar_component("A", first)
            * bar_component("B", second)
            * bar_component("C", second)
    };
    let pairs = summed("x", "y") + summed("y", "x");
    assert_same(&canonical(&simplify(&pairs)), &canonical(&pairs));
    assert_split_beside(&pairs, &free_index_trace());
}

mod embedding_scope;

mod projection;

mod closed_traces;

mod word_memo;
