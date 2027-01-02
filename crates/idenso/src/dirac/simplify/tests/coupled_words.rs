use super::open_chain_kernel;
use super::*;
use crate::CookSettings;
use crate::dirac::simplify;
use crate::dirac::simplify::chisholm_merge::{PAIR_CHECKS, SUMMED_CHECKS};
use crate::epsilon::EpsilonConvention;
use crate::tensor::AlgebraSettings;
use crate::test_support;
use spenso::network::parsing::AtomStructureExt;
use spenso::structure::representation::Representation;
use std::array;
use std::mem;
use std::sync::{Arc, Mutex};
use symbolica::symbol;

/// A letter of a test word.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Letter {
    /// A gamma carrying the abstract Lorentz slot `mu{k}`.
    Index(usize),
    /// A gamma slashed by the momentum `p{k}`.
    Slash(usize),
    Gamma5,
    Plus,
    Minus,
}

use Letter::{Gamma5, Index, Minus, Plus, Slash};

/// Momentum labels of a test word stay below this bound.
const MOMENTA: usize = 32;

/// Momentum samples at which the Clifford oracle checks each product.
const SAMPLES: usize = 3;

/// Words of one Lorentz representation on four-dimensional bispinors.
struct Words {
    mink: Representation<Minkowski>,
    spin: Representation<Bispinor>,
}

impl Words {
    fn four() -> Self {
        let r = test_support::test_initialize();
        Self {
            mink: r.mink4,
            spin: r.bis4,
        }
    }

    fn generic() -> Self {
        let r = test_support::test_initialize();
        Self {
            mink: r.mink_d,
            spin: r.bis4,
        }
    }

    fn index(&self, label: usize) -> Atom {
        self.mink
            .slot::<AbstractIndex, _>(symbol!(format!("idenso::coupled_word_test::mu{label}")))
            .to_atom()
    }

    fn momentum(&self, label: usize) -> Atom {
        FunctionBuilder::new(
            T.rank_one_tensor_symbol(&format!("idenso::coupled_word_test::p{label}")),
        )
        .add_arg(self.mink.to_symbolic([]))
        .finish()
    }

    fn factor(&self, letter: Letter) -> Atom {
        match letter {
            Index(label) => gamma!(self.index(label)),
            Slash(label) => gamma!(self.momentum(label)),
            Gamma5 => gamma5!(),
            Plus => simplify::endpoint_factor(AGS.projp),
            Minus => simplify::endpoint_factor(AGS.projm),
        }
    }

    fn trace(&self, word: &[Letter]) -> Atom {
        trace!(self.spin.to_symbolic([]); word.iter().map(|&letter| self.factor(letter)))
    }

    fn endpoints(&self) -> [Atom; 2] {
        ["i", "j"].map(|name| {
            self.spin
                .slot::<AbstractIndex, _>(symbol!(format!("idenso::coupled_word_test::{name}")))
                .to_atom()
        })
    }

    fn chain(&self, word: &[Letter]) -> Atom {
        let [start, end] = self.endpoints();
        chain!(start, end; word.iter().map(|&letter| self.factor(letter)))
    }
}

/// A product of test traces and at most one open chain.
#[derive(Clone, Debug, Default)]
struct Product {
    traces: Vec<Vec<Letter>>,
    chain: Option<Vec<Letter>>,
}

impl Product {
    fn traces<const N: usize>(traces: [&[Letter]; N]) -> Self {
        Self {
            traces: traces.iter().map(|word| word.to_vec()).collect(),
            chain: None,
        }
    }

    fn with_chain(mut self, chain: &[Letter]) -> Self {
        self.chain = Some(chain.to_vec());
        self
    }

    fn atom(&self, words: &Words) -> Atom {
        Atom::product(
            self.traces
                .iter()
                .map(|word| words.trace(word))
                .chain(self.chain.iter().map(|word| words.chain(word))),
        )
    }

    /// The value of the product as a Clifford element: every summed index
    /// runs over the Euclidean basis, without any Dirac identity.
    fn clifford(&self, sample: usize) -> Multivector {
        let mut labels = self
            .traces
            .iter()
            .chain(&self.chain)
            .flatten()
            .filter_map(|letter| match letter {
                Index(label) => Some(*label),
                _ => None,
            })
            .collect::<Vec<_>>();
        labels.sort_unstable();
        labels.dedup();
        let mut total = Multivector::scalar(0);
        for assignment in 0..4_usize.pow(labels.len() as u32) {
            let axis = |label: usize| {
                let position = labels.iter().position(|&known| known == label).unwrap();
                assignment / 4_usize.pow(position as u32) % 4
            };
            let word = |letters: &[Letter]| {
                letters
                    .iter()
                    .map(|&letter| match letter {
                        Index(label) => Multivector::basis(axis(label)),
                        _ => Multivector::letter(letter, sample),
                    })
                    .fold(Multivector::scalar(1), |product, letter| {
                        product.product(&letter)
                    })
            };
            let value = self
                .traces
                .iter()
                .map(|letters| word(letters).trace())
                .chain(self.chain.iter().map(|letters| word(letters)))
                .fold(Multivector::scalar(1), |product, factor| {
                    product.product(&factor)
                });
            total = total.sum(&value);
        }
        total
    }
}

/// Euclidean components of a test momentum: small signed integers from a
/// SplitMix64 hash of the label, sample and axis. Unlike a residue of a
/// polynomial in the label, the hash has no period, so every sample gives the
/// labels below [`MOMENTA`] pairwise independent momenta, as
/// `oracle_momenta_are_pairwise_independent` checks.
fn components(label: usize, sample: usize) -> [i64; 4] {
    array::from_fn(|axis| {
        let seed = u64::try_from((label * SAMPLES + sample) * 4 + axis).unwrap();
        let mut hash = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
        hash = (hash ^ (hash >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        hash = (hash ^ (hash >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        hash ^= hash >> 31;
        i64::try_from(hash % 13).unwrap() - 6
    })
}

/// An element of the four-dimensional Euclidean Clifford algebra: integer
/// coefficients of the sixteen basis blades, over `2^halves`. The algebraic
/// Dirac identities hold for any nondegenerate metric, and `gamma5` is the
/// unit volume blade, which squares to one and anticommutes with every
/// vector. Integer Euclidean vectors therefore give an exact oracle that is
/// independent of the trace recurrences and of every rewrite of the crate.
#[derive(Clone, Copy, Debug)]
struct Multivector {
    blades: [i128; 16],
    halves: u32,
}

impl Multivector {
    fn scalar(value: i128) -> Self {
        let mut blades = [0; 16];
        blades[0] = value;
        Self { blades, halves: 0 }
    }

    fn basis(axis: usize) -> Self {
        let mut blades = [0; 16];
        blades[1 << axis] = 1;
        Self { blades, halves: 0 }
    }

    fn letter(letter: Letter, sample: usize) -> Self {
        let mut blades = [0; 16];
        let halves = match letter {
            Index(_) => panic!("summed indices run over the basis"),
            Slash(label) => {
                for (axis, component) in components(label, sample).into_iter().enumerate() {
                    blades[1 << axis] = i128::from(component);
                }
                0
            }
            Gamma5 => {
                blades[15] = 1;
                0
            }
            // P± = (1 ± gamma5) / 2.
            Plus | Minus => {
                blades[0] = 1;
                blades[15] = if letter == Plus { 1 } else { -1 };
                1
            }
        };
        Self { blades, halves }
    }

    /// The sign of reordering the product of blades `left` and `right`.
    fn reordering_sign(left: usize, right: usize) -> i128 {
        let mut swaps = 0;
        let mut left = left >> 1;
        while left != 0 {
            swaps += (left & right).count_ones();
            left >>= 1;
        }
        if swaps % 2 == 0 { 1 } else { -1 }
    }

    fn product(&self, other: &Self) -> Self {
        let mut blades = [0; 16];
        for (left, &a) in self.blades.iter().enumerate().filter(|(_, a)| **a != 0) {
            for (right, &b) in other.blades.iter().enumerate().filter(|(_, b)| **b != 0) {
                blades[left ^ right] += Self::reordering_sign(left, right) * a * b;
            }
        }
        Self {
            blades,
            halves: self.halves + other.halves,
        }
    }

    fn with_halves(&self, halves: u32) -> [i128; 16] {
        self.blades
            .map(|coefficient| coefficient << (halves - self.halves))
    }

    fn sum(&self, other: &Self) -> Self {
        let halves = self.halves.max(other.halves);
        let [left, right] = [self, other].map(|value| value.with_halves(halves));
        Self {
            blades: array::from_fn(|blade| left[blade] + right[blade]),
            halves,
        }
    }

    /// The spinor trace, `4` times the scalar blade.
    fn trace(&self) -> Self {
        Self {
            blades: Self::scalar(4 * self.blades[0]).blades,
            halves: self.halves,
        }
    }

    fn is_zero(&self) -> bool {
        self.blades.iter().all(|&coefficient| coefficient == 0)
    }

    fn equals(&self, other: &Self) -> bool {
        let halves = self.halves.max(other.halves);
        self.with_halves(halves) == other.with_halves(halves)
    }

    /// Evaluate a simplified result: a polynomial in momentum dot products,
    /// chains and spinor identities of `words`, with dyadic coefficients.
    fn of_result(result: &Atom, words: &Words, sample: usize) -> Self {
        let expanded = result.expand();
        let terms = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            term => vec![term],
        };
        terms
            .into_iter()
            .map(|term| match term {
                AtomView::Mul(product) => product
                    .iter()
                    .map(|factor| Self::of_factor(factor, words, sample))
                    .fold(Self::scalar(1), |product, factor| product.product(&factor)),
                factor => Self::of_factor(factor, words, sample),
            })
            .fold(Self::scalar(0), |total, term| total.sum(&term))
    }

    fn of_factor(factor: AtomView<'_>, words: &Words, sample: usize) -> Self {
        let momentum = |vector: AtomView<'_>| {
            (0..MOMENTA).find(|&label| words.momentum(label).as_view() == vector)
        };
        let letter = |matrix: AtomView<'_>| {
            [Gamma5, Plus, Minus]
                .into_iter()
                .chain((0..MOMENTA).map(Slash))
                .find(|&letter| words.factor(letter).as_view() == matrix)
                .map(|letter| Self::letter(letter, sample))
                .unwrap_or_else(|| panic!("unexpected matrix {matrix}"))
        };
        match factor {
            AtomView::Num(_) => {
                let doubled = (factor.to_owned() * Atom::num(1 << 16)).expand();
                let numerator = i64::try_from(doubled.as_view())
                    .unwrap_or_else(|_| panic!("{factor} is not dyadic"));
                Self {
                    blades: Self::scalar(i128::from(numerator)).blades,
                    halves: 16,
                }
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let exponent = i64::try_from(exponent).expect("a natural exponent");
                let base = Self::of_factor(base, words, sample);
                (0..exponent).fold(Self::scalar(1), |product, _| product.product(&base))
            }
            AtomView::Fun(function) if function.get_symbol() == ETS.metric => {
                let [left, right] = [function.get(0), function.get(1)];
                match [momentum(left), momentum(right)] {
                    [Some(left), Some(right)] => Self::scalar(
                        components(left, sample)
                            .iter()
                            .zip(components(right, sample))
                            .map(|(a, b)| i128::from(a * b))
                            .sum(),
                    ),
                    _ if words.endpoints().iter().any(|slot| slot.as_view() == left)
                        && words.endpoints().iter().any(|slot| slot.as_view() == right) =>
                    {
                        Self::scalar(1)
                    }
                    _ => panic!("unexpected metric {factor}"),
                }
            }
            AtomView::Fun(function) if function.get_symbol() == T.chain => function
                .iter()
                .skip(2)
                .map(letter)
                .fold(Self::scalar(1), |product, matrix| product.product(&matrix)),
            AtomView::Fun(function) if function.get_symbol() == T.trace => {
                let (_, factors) = shadowing::trace_parts(function).unwrap();
                factors
                    .into_iter()
                    .map(letter)
                    .fold(Self::scalar(1), |product, matrix| product.product(&matrix))
                    .trace()
            }
            _ => panic!("unexpected factor {factor}"),
        }
    }
}

fn merged(product: &Atom, traces: MergedTraces) -> Option<Atom> {
    chisholm_merge::merge(product.as_view(), traces, |_| false)
        .map(|merged| merged.words * merged.spectators)
}

/// Check that `product` merges, and that both the merged and the stepwise
/// simplification match the Clifford oracle on several samples.
#[track_caller]
fn assert_merged_value(product: &Product, settings: &AlgebraSettings) {
    let words = Words::four();
    let input = product.atom(&words);
    assert!(
        merged(&input, MergedTraces::OrdinaryAndAxial).is_some(),
        "{product:?} must merge"
    );
    let results = [
        open_chain_kernel::simplify_algebra(&input, settings),
        open_chain_kernel::stepwise_algebra(&input, settings),
    ];
    let mut nonzero = false;
    for sample in 0..SAMPLES {
        let expected = product.clifford(sample);
        nonzero |= !expected.is_zero();
        for (result, schedule) in results.iter().zip(["merged", "stepwise"]) {
            assert!(
                Multivector::of_result(result, &words, sample).equals(&expected),
                "{schedule} {product:?}, sample {sample}: {result}"
            );
        }
    }
    assert!(nonzero, "{product:?} must be nontrivial");
}

/// The order in which a word carries the shared indices.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Order {
    Forward,
    Reversed,
}

/// A word of `length` gammas with `shared` indices spread evenly over it in
/// `order`, and distinct slashes from `first_momentum` on in between.
fn sharing(length: usize, shared: usize, first_momentum: usize, order: Order) -> Vec<Letter> {
    let mut word = (first_momentum..first_momentum + length)
        .map(Slash)
        .collect::<Vec<_>>();
    for k in 0..shared {
        word[k * length / shared] = Index(match order {
            Order::Forward => k,
            Order::Reversed => shared - 1 - k,
        });
    }
    word
}

#[test]
fn oracle_momenta_are_pairwise_independent() {
    for sample in 0..SAMPLES {
        let momenta = (0..MOMENTA)
            .map(|label| components(label, sample))
            .collect::<Vec<_>>();
        for (first, p) in momenta.iter().enumerate() {
            for (second, q) in momenta.iter().enumerate().skip(first + 1) {
                // Two vectors are independent when a 2x2 minor is nonzero.
                assert!(
                    (0..4).any(|i| (i + 1..4).any(|j| p[i] * q[j] != p[j] * q[i])),
                    "p{first} = {p:?} and p{second} = {q:?} are collinear in sample {sample}"
                );
            }
        }
    }
}

#[test]
fn ordinary_trace_products_match_the_clifford_oracle() {
    let mut products = vec![
        Product::traces([
            &[Index(0), Slash(0)],
            &[Index(0), Slash(1), Slash(2), Slash(3)],
        ]),
        Product::traces([
            &[Index(0), Slash(0)],
            &[Slash(1), Slash(2), Index(0), Slash(3), Slash(4), Slash(5)],
        ]),
        Product::traces([
            &[Index(0), Index(1)],
            &[Index(1), Slash(0), Index(0), Slash(1)],
        ]),
        Product::traces([&[Index(0), Slash(0)], &[Index(0), Slash(1)]]),
    ];
    for (length, shared) in [(4, 2), (4, 4), (6, 3), (6, 4), (6, 6), (8, 4), (8, 6)] {
        products.push(Product::traces([
            &sharing(length, shared, 0, Order::Forward),
            &sharing(length, shared, 10, Order::Reversed),
        ]));
    }
    // Unequal lengths, up to ten merged gammas, and a repeated slash across
    // the traces.
    products.push(Product::traces([
        &sharing(4, 2, 0, Order::Forward),
        &sharing(8, 2, 10, Order::Reversed),
    ]));
    products.push(Product::traces([
        &sharing(6, 3, 0, Order::Forward),
        &sharing(10, 3, 10, Order::Reversed),
    ]));
    products.push(Product::traces([
        &[Index(0), Slash(0), Index(1), Slash(1)],
        &[Index(1), Slash(0), Index(0), Slash(1)],
    ]));
    for product in &products {
        assert_merged_value(
            product,
            &open_chain_kernel::algebra(GammaSimplifySettings::default()),
        );
    }
}

#[test]
fn trace_chain_products_match_the_clifford_oracle() {
    let products = [
        Product::traces([&[Index(0), Slash(0)]]).with_chain(&[Slash(1), Index(0), Slash(2)]),
        Product::traces([&[Index(0), Index(1)]]).with_chain(&[Index(1), Slash(0), Index(0)]),
        Product::traces([&sharing(4, 2, 0, Order::Forward)]).with_chain(&sharing(
            3,
            2,
            10,
            Order::Reversed,
        )),
        Product::traces([&sharing(6, 2, 0, Order::Forward)]).with_chain(&sharing(
            4,
            2,
            10,
            Order::Reversed,
        )),
        Product::traces([&sharing(6, 3, 0, Order::Forward)]).with_chain(&sharing(
            5,
            3,
            10,
            Order::Reversed,
        )),
        Product::traces([&sharing(6, 4, 0, Order::Forward)]).with_chain(&sharing(
            5,
            4,
            10,
            Order::Reversed,
        )),
        Product::traces([&sharing(8, 4, 0, Order::Forward)]).with_chain(&sharing(
            6,
            4,
            10,
            Order::Reversed,
        )),
        // Spinor matrices around the merged gamma are spectators.
        Product::traces([&sharing(4, 2, 0, Order::Forward)]).with_chain(&[
            Gamma5,
            Index(1),
            Slash(10),
            Index(0),
            Plus,
        ]),
        Product::traces([&sharing(6, 2, 0, Order::Forward)]).with_chain(&[
            Minus,
            Index(1),
            Slash(10),
            Gamma5,
            Index(0),
            Slash(11),
        ]),
        Product::traces([&[Index(0), Slash(0)]]).with_chain(&[Plus, Slash(1), Index(0), Gamma5]),
    ];
    for settings in [
        GammaSimplifySettings::repeated_pairs(),
        GammaSimplifySettings::canonical(),
    ] {
        for product in &products {
            assert_merged_value(product, &open_chain_kernel::algebra(settings));
        }
    }
}

#[test]
fn axial_trace_products_match_the_clifford_oracle_in_every_convention() {
    let mut products = Vec::new();
    for (length, shared) in [(4, 2), (4, 4), (6, 2), (6, 4), (8, 3), (8, 4), (8, 6)] {
        // Every gamma5 position changes the sign of moving it to its gamma_mu.
        for position in [0, 1, length / 2 + 1] {
            let mut first = sharing(length, shared, 0, Order::Forward);
            first.insert(position, Gamma5);
            let mut second = sharing(length, shared, 10, Order::Reversed);
            second.insert(length - position, Gamma5);
            products.push((length, Product::traces([&first, &second])));
        }
    }
    for convention in [
        EpsilonConvention::ImaginaryMinus,
        EpsilonConvention::ImaginaryPlus,
        EpsilonConvention::RealPlus,
        EpsilonConvention::RealMinus,
    ] {
        let settings = open_chain_kernel::algebra(GammaSimplifySettings::default())
            .with_epsilon_convention(convention);
        // Merged axial pairs leave no epsilon. The slowest checks, of the
        // longest traces, run in the default convention only.
        for (_, product) in products
            .iter()
            .filter(|(length, _)| *length <= 6 || convention == EpsilonConvention::default())
        {
            assert_merged_value(product, &settings);
        }
    }
    // Every scheme with the physical gamma5 merges axial pairs.
    for scheme in [GammaScheme::AnticommutingGamma5Pairs, GammaScheme::Ndr] {
        assert_merged_value(
            &products[1].1,
            &open_chain_kernel::algebra(GammaSimplifySettings::default().with_scheme(scheme)),
        );
    }
}

#[test]
fn products_of_several_words_merge_pair_by_pair() {
    let products =
        [
            // A two-gamma trace first collapses into one of the others.
            Product::traces([
                &[Index(0), Index(1)],
                &[Index(1), Slash(0), Index(2), Slash(1)],
                &[Index(2), Slash(2), Index(0), Slash(3)],
            ]),
            Product::traces([
                &sharing(4, 2, 0, Order::Forward),
                &[Index(1), Slash(10), Index(0), Index(2), Slash(11), Index(3)],
            ])
            .with_chain(&[Index(3), Slash(20), Index(2)]),
            Product::traces([&sharing(4, 2, 0, Order::Forward), &[Index(2), Slash(10)]])
                .with_chain(&[Index(1), Index(2), Slash(20), Index(0)]),
        ];
    for settings in [
        GammaSimplifySettings::repeated_pairs(),
        GammaSimplifySettings::canonical(),
    ] {
        for product in &products {
            assert_merged_value(product, &open_chain_kernel::algebra(settings));
        }
    }
}

#[test]
fn merges_follow_the_four_dimensional_closed_forms() {
    let words = Words::four();
    let chain = |letters: &[Letter]| words.chain(letters);
    let trace = |letters: &[Letter]| words.trace(letters);
    // Tr(gamma^mu S) chain(L gamma_mu R) = 2 chain(L S R) + 2 chain(L S^rev R).
    let input = trace(&[Index(0), Slash(0), Index(1), Slash(1)])
        * chain(&[Slash(2), Index(1), Slash(3), Index(0), Slash(4)]);
    let expected = Atom::num(2)
        * chain(&[
            Slash(2),
            Index(1),
            Slash(3),
            Slash(0),
            Index(1),
            Slash(1),
            Slash(4),
        ])
        + Atom::num(2)
            * chain(&[
                Slash(2),
                Index(1),
                Slash(3),
                Slash(1),
                Index(1),
                Slash(0),
                Slash(4),
            ]);
    assert_eq!(
        merged(&input, MergedTraces::Ordinary),
        Some(expected.clone())
    );
    // A palindromic word gives one term, and spectators stay factored.
    let spectator = Atom::var(symbol!("idenso::coupled_word_test::x"));
    let input = &spectator * trace(&[Index(0), Slash(0)]) * chain(&[Slash(1), Index(0)]);
    assert_eq!(
        merged(&input, MergedTraces::Ordinary),
        Some(Atom::num(4) * &spectator * chain(&[Slash(1), Slash(0)]))
    );
    let input = trace(&[Index(0), Slash(0)]) * trace(&[Index(0), Slash(1), Slash(2), Slash(3)]);
    assert_eq!(
        merged(&input, MergedTraces::Ordinary),
        Some(Atom::num(4) * trace(&[Slash(0), Slash(1), Slash(2), Slash(3)]))
    );
    // A palindromic axial word cancels: Tr(gamma5 gamma^mu a gamma^nu a) = 0.
    let input = trace(&[Gamma5, Index(0), Slash(0), Index(1), Slash(0)])
        * trace(&[Gamma5, Index(1), Slash(1), Index(0), Slash(2)]);
    assert_eq!(
        merged(&input, MergedTraces::OrdinaryAndAxial),
        Some(Atom::Zero)
    );

    // The two-gamma collapse is the stepwise result, in every ordering.
    for settings in [
        GammaSimplifySettings::repeated_pairs(),
        GammaSimplifySettings::canonical(),
    ] {
        let input = trace(&[Index(0), Slash(0)]) * chain(&[Slash(1), Index(0), Slash(2)]);
        let result = open_chain_kernel::simplify(&input, settings);
        assert_eq!(result, open_chain_kernel::stepwise(&input, settings));
        assert_eq!(
            result,
            open_chain_kernel::simplify(
                &(Atom::num(4) * chain(&[Slash(1), Slash(0), Slash(2)])),
                settings
            )
        );
        // gamma^nu x gamma_nu = -2 x in four dimensions.
        let input = trace(&[Index(0), Index(1)]) * chain(&[Index(0), Slash(0), Index(1)]);
        assert_eq!(
            open_chain_kernel::simplify(&input, settings),
            Atom::num(-8) * chain(&[Slash(0)])
        );
    }
    // Merging publishes the reduced Clifford words; the stepwise schedule
    // reaches an equivalent form through the evaluated trace.
    let input =
        trace(&[Index(0), Slash(0), Index(1), Slash(1)]) * chain(&[Index(1), Slash(10), Index(0)]);
    let settings = GammaSimplifySettings::repeated_pairs();
    let p = |label| words.momentum(label);
    assert_eq!(
        open_chain_kernel::simplify(&input, settings),
        Atom::num(8) * ETS.metric_literal(p(1), p(10)) * chain(&[Slash(0)])
            + Atom::num(8) * ETS.metric_literal(p(0), p(10)) * chain(&[Slash(1)])
    );
    assert_ne!(
        open_chain_kernel::simplify(&input, settings),
        open_chain_kernel::stepwise(&input, settings)
    );
}

#[test]
fn long_words_sharing_few_indices_stay_apart() {
    let words = Words::four();
    for product in [
        // Merged ordinary traces would outgrow the longer trace.
        Product::traces([
            &sharing(6, 2, 0, Order::Forward),
            &sharing(6, 2, 10, Order::Reversed),
        ]),
        Product::traces([
            &sharing(6, 2, 0, Order::Forward),
            &sharing(8, 2, 10, Order::Reversed),
        ]),
        Product::traces([
            &sharing(8, 3, 0, Order::Forward),
            &sharing(8, 3, 10, Order::Reversed),
        ]),
        // Merged traces would keep more than ten gammas.
        Product::traces([
            &sharing(8, 2, 0, Order::Forward),
            &sharing(8, 2, 10, Order::Reversed),
        ]),
        Product::traces([
            &sharing(4, 2, 0, Order::Forward),
            &sharing(12, 2, 10, Order::Reversed),
        ]),
        Product::traces([&[Index(0), Slash(0)], &sharing(12, 1, 10, Order::Reversed)]),
        Product::traces([
            &[
                Gamma5,
                Index(0),
                Slash(0),
                Slash(1),
                Slash(2),
                Index(1),
                Slash(3),
                Slash(4),
                Slash(5),
            ],
            &[
                Gamma5,
                Index(1),
                Slash(6),
                Slash(7),
                Slash(8),
                Index(0),
                Slash(9),
                Slash(10),
                Slash(11),
            ],
        ]),
        Product::traces([
            &sharing(4, 1, 0, Order::Forward),
            &sharing(4, 1, 10, Order::Reversed),
        ]),
        Product::traces([
            &sharing(6, 1, 0, Order::Forward),
            &sharing(6, 1, 10, Order::Reversed),
        ]),
        Product::traces([&sharing(4, 1, 0, Order::Forward)]).with_chain(&sharing(
            3,
            1,
            10,
            Order::Reversed,
        )),
        // An axial pair needs two shared indices, even with four gammas.
        Product::traces([
            &[Gamma5, Index(0), Slash(0), Slash(1), Slash(2)],
            &[Gamma5, Index(0), Slash(3), Slash(4), Slash(5)],
        ]),
        // An axial trace never merges into an ordinary word.
        Product::traces([
            &[Gamma5, Index(0), Slash(0), Index(1), Slash(1)],
            &[Index(1), Slash(2), Index(0), Slash(3)],
        ]),
        Product::traces([&[Gamma5, Index(0), Slash(0), Index(1), Slash(1)]]).with_chain(&[
            Index(1),
            Slash(2),
            Index(0),
        ]),
        // Chains alone have no trace to absorb.
        Product::default().with_chain(&[Index(0), Slash(0)]),
    ] {
        assert_eq!(
            merged(&product.atom(&words), MergedTraces::OrdinaryAndAxial),
            None,
            "{product:?}"
        );
    }
}

#[test]
fn dimension_generic_and_mixed_words_never_merge() {
    let four = Words::four();
    let generic = Words::generic();
    let r = test_support::test_initialize();
    let generic_spin = Words {
        mink: r.mink4,
        spin: r.bis_d,
    };
    let coupled = Product::traces([
        &sharing(4, 2, 0, Order::Forward),
        &sharing(4, 2, 10, Order::Reversed),
    ]);
    let traced_chain = Product::traces([&sharing(4, 2, 0, Order::Forward)]).with_chain(&[
        Index(1),
        Slash(10),
        Index(0),
    ]);
    for (input, label) in [
        (coupled.atom(&generic), "D-dimensional traces"),
        (
            traced_chain.atom(&generic),
            "a D-dimensional trace and chain",
        ),
        (
            coupled.atom(&generic_spin),
            "traces on D-dimensional spinors",
        ),
        (
            traced_chain.atom(&generic_spin),
            "a trace and chain on D-dimensional spinors",
        ),
        (
            four.trace(&sharing(4, 2, 0, Order::Forward))
                * generic.trace(&sharing(4, 2, 10, Order::Reversed)),
            "a four-dimensional and a D-dimensional trace",
        ),
        (
            four.trace(&sharing(4, 2, 0, Order::Forward))
                * generic.chain(&[Index(1), Slash(10), Index(0)]),
            "a four-dimensional trace and a D-dimensional chain",
        ),
        (
            generic.trace(&sharing(4, 2, 0, Order::Forward))
                * four.chain(&[Index(1), Slash(10), Index(0)]),
            "a D-dimensional trace and a four-dimensional chain",
        ),
        (
            trace!(
                r.bis4.to_symbolic([]),
                gamma!(four.index(0)),
                gamma!(generic.momentum(0)),
                gamma!(four.index(1)),
                gamma!(four.momentum(1))
            ) * four.trace(&sharing(4, 2, 10, Order::Reversed)),
            "a trace of mixed dimensions",
        ),
        (
            four.trace(&[Index(0), Slash(0)])
                * chain!(
                    four.endpoints()[0].clone(),
                    four.endpoints()[1].clone(),
                    gamma!(generic.momentum(1)),
                    gamma!(four.index(0))
                ),
            "a D-dimensional spectator gamma in a four-dimensional chain",
        ),
    ] {
        assert_eq!(
            merged(&input, MergedTraces::OrdinaryAndAxial),
            None,
            "{label}"
        );
        let settings = GammaSimplifySettings::default();
        assert_eq!(
            open_chain_kernel::simplify(&input, settings),
            open_chain_kernel::stepwise(&input, settings),
            "{label}"
        );
    }
}

#[test]
fn merged_indices_are_abstract_summed_slots_of_plain_words() {
    let words = Words::four();
    let r = test_support::test_initialize();
    let mu = words.index(0);
    let nu = words.index(1);
    let concrete = r.mink4.to_symbolic([function!(AIND_SYMBOLS.cind, 1)]);
    let transposed = |argument: &Atom| {
        FunctionBuilder::new(AGS.gamma)
            .add_arg(Atom::var(T.chain_out))
            .add_arg(Atom::var(T.chain_in))
            .add_arg(argument)
            .finish()
    };
    let [start, end] = words.endpoints();
    let spin = r.bis4.to_symbolic([]);
    let partner = words.trace(&[Index(0), Slash(1), Slash(2), Slash(3)]);
    let vector = function!(
        T.rank_one_tensor_symbol("idenso::coupled_word_test::v"),
        &mu
    );
    for (input, label) in [
        (
            trace!(&spin, gamma!(&concrete), gamma!(words.momentum(0)))
                * trace!(&spin, gamma!(&concrete), gamma!(words.momentum(1))),
            "a fixed component",
        ),
        (
            trace!(&spin, transposed(&mu), gamma!(words.momentum(0))) * &partner,
            "a transposed gamma",
        ),
        (
            trace!(&spin, gamma!(&mu), gamma!(&mu)) * &partner,
            "an index repeated inside the trace",
        ),
        (
            words.trace(&[Index(0), Slash(0)]) * &partner * &vector,
            "a third occurrence",
        ),
        (
            shadowing::trace_ordered(&spin, [gamma!(&mu), gamma!(words.momentum(0))]) * &partner,
            "an ordered trace",
        ),
        (
            trace!(&spin, gamma!(&mu), gamma!(&nu), gamma5!()) * &partner,
            "an odd axial trace",
        ),
        (
            function!(
                symbol!("idenso::coupled_word_test::f"),
                words.trace(&[Index(0), Slash(0)]) * &partner
            ),
            "a product inside a function",
        ),
        (
            (words.trace(&[Index(0), Slash(0)]) * &partner).pow(Atom::num(2)),
            "a raised product",
        ),
        (
            words.trace(&[Index(0), Slash(0)]) * chain!(&start, &end, transposed(&mu)),
            "a transposed gamma in the chain",
        ),
        (
            words.trace(&[Index(0), Slash(0)])
                * chain!(&start, &end, transposed(&words.momentum(1)), gamma!(&mu)),
            "a transposed spectator gamma in the chain",
        ),
        (
            words.trace(&[Index(0), Slash(0)])
                * chain!(
                    &start,
                    &end,
                    simplify::endpoint_factor(AGS.charge_conjugation),
                    gamma!(&mu)
                ),
            "a charge conjugation in the chain",
        ),
    ] {
        assert_eq!(
            merged(&input, MergedTraces::OrdinaryAndAxial),
            None,
            "{label}"
        );
    }
    // The enclosing tensor may observe an index; another one can merge.
    let input = words.trace(&[Index(0), Slash(0)]) * &partner;
    assert!(
        chisholm_merge::merge(input.as_view(), MergedTraces::Ordinary, |index| index
            .occurrences(mu.as_view())
            > 0)
        .is_none()
    );
    let input =
        words.trace(&[Index(0), Index(1)]) * words.trace(&[Index(1), Slash(0), Index(0), Slash(1)]);
    assert!(
        chisholm_merge::merge(input.as_view(), MergedTraces::Ordinary, |index| index
            .occurrences(mu.as_view())
            > 0)
        .is_some()
    );
    // Axial traces need a scheme that merges them.
    let input = words.trace(&[Gamma5, Index(0), Slash(0), Index(1), Slash(1)])
        * words.trace(&[Gamma5, Index(1), Slash(2), Index(0), Slash(3)]);
    assert_eq!(merged(&input, MergedTraces::Ordinary), None);
    assert!(merged(&input, MergedTraces::OrdinaryAndAxial).is_some());
}

#[test]
fn words_with_positional_lorentz_axes_never_merge() {
    let words = Words::four();
    let r = test_support::test_initialize();
    let [mu, nu] = [0, 1].map(|label| words.index(label));
    let [start, end] = words.endpoints();
    let spin = r.bis4.to_symbolic([]);
    let open = AbstractIndex::Open {
        owner: AbstractIndex::fresh_open_owner(),
        axis: 1,
    };
    let scope = symbol!("idenso::coupled_word_test::copy");
    let cooking = CookSettings::reversible().preserve_tags();
    let cook = |index: AbstractIndex| {
        let encoded = cooking.try_cook(index.to_atom().as_view()).unwrap();
        let cooked = AbstractIndex::try_from(encoded.as_view()).unwrap();
        assert!(matches!(cooked, AbstractIndex::Symbol(_)));
        cooked
    };
    let port = |index: AbstractIndex| r.mink4.slot::<AbstractIndex, _>(index).to_atom();
    // The partner of Tr(gamma5 gamma^mu U gamma^nu U), whose word after
    // gamma^mu reads the same reversed. Two positional axes U are independent
    // all the same: distinct coordinates give a nonzero epsilon contraction.
    let partner = words.trace(&[Gamma5, Index(0), Slash(0), Index(1), Slash(1)]);
    for (axis, label) in [
        (r.mink4.to_symbolic([]), "a bare representation"),
        (port(open), "an open port"),
        (port(open.scoped(scope)), "a scoped open port"),
        (port(cook(open)), "a cooked open port"),
        (
            port(cook(open.scoped(scope))),
            "a cooked and scoped open port",
        ),
        (port(cook(open).scoped(scope)), "a scoped cooked open port"),
    ] {
        let axial = trace!(
            &spin,
            gamma5!(),
            gamma!(&mu),
            gamma!(&axis),
            gamma!(&nu),
            gamma!(&axis)
        );
        assert_eq!(
            merged(&(axial * &partner), MergedTraces::OrdinaryAndAxial),
            None,
            "{label}"
        );
        let traced_chain = words.trace(&[Index(0), Slash(0)])
            * chain!(&start, &end, gamma!(&axis), gamma!(&mu), gamma!(&axis));
        assert_eq!(
            merged(&traced_chain, MergedTraces::OrdinaryAndAxial),
            None,
            "{label} in a chain"
        );
        // Nor is an unresolved port itself a summed index.
        let shared = trace!(&spin, gamma!(&axis), gamma!(words.momentum(0)))
            * chain!(&start, &end, gamma!(words.momentum(1)), gamma!(&axis));
        assert_eq!(
            merged(&shared, MergedTraces::OrdinaryAndAxial),
            None,
            "{label} shared by two words"
        );
    }
    // A cooked label without an open port stays a resolved summed index.
    let resolved = port(cook(
        AbstractIndex::from(symbol!("idenso::coupled_word_test::cooked")).scoped(scope),
    ));
    let input = trace!(&spin, gamma!(&resolved), gamma!(words.momentum(0)))
        * chain!(&start, &end, gamma!(words.momentum(1)), gamma!(&resolved));
    assert_eq!(
        merged(&input, MergedTraces::Ordinary),
        Some(Atom::num(4) * words.chain(&[Slash(1), Slash(0)]))
    );
    // A fixed component names one axis, so that palindromic word cancels.
    let fixed = r.mink4.to_symbolic([function!(AIND_SYMBOLS.cind, 1)]);
    let input = trace!(
        &spin,
        gamma5!(),
        gamma!(&mu),
        gamma!(&fixed),
        gamma!(&nu),
        gamma!(&fixed)
    ) * &partner;
    assert_eq!(
        merged(&input, MergedTraces::OrdinaryAndAxial),
        Some(Atom::Zero)
    );
}

#[test]
fn enclosing_product_factors_observe_merged_indices() {
    let words = Words::four();
    let settings = GammaSimplifySettings::repeated_pairs();
    // Collection detaches a factor without Dirac matrices from the rows of
    // the product, but its third occurrence of mu0 still keeps the words
    // apart. Merged, the second product would publish a reduced word that
    // differs from the stepwise one.
    let metadata = function!(
        symbol!("idenso::coupled_word_test::metadata"; Scalar),
        words.index(0)
    );
    for input in [
        words.trace(&[Index(0), Slash(0)]) * words.chain(&[Index(0)]),
        words.trace(&[Index(0), Slash(0), Index(1), Slash(1)])
            * words.chain(&[Index(1), Slash(10), Index(0)]),
    ] {
        let input = &metadata * input;
        assert_eq!(
            open_chain_kernel::simplify(&input, settings),
            open_chain_kernel::stepwise(&input, settings),
            "{input}"
        );
    }
    // Spenso reads `h(7)` and `h(7, 0)` as one abstract index, so the long
    // spelling of a detached factor, or of a third factor of the product,
    // observes the index the gammas spell short.
    let head = symbol!("idenso::coupled_word_test::h", tags = [T.index.clone()]);
    let short = words
        .mink
        .slot::<AbstractIndex, _>(AbstractIndex::Named(head.into(), 7, 0))
        .to_atom();
    let long = words.mink.to_symbolic([function!(head, 7, 0)]);
    assert_ne!(short, long);
    let [start, end] = words.endpoints();
    let input = trace!(words.spin.to_symbolic([]); [
        gamma!(short.clone()),
        words.factor(Slash(0)),
        words.factor(Index(1)),
        words.factor(Slash(1)),
    ]) * chain!(start, end; [
        words.factor(Index(1)),
        words.factor(Slash(10)),
        gamma!(short.clone()),
    ]);
    assert!(merged(&input, MergedTraces::Ordinary).is_some());
    assert_ne!(
        open_chain_kernel::simplify(&input, settings),
        open_chain_kernel::stepwise(&input, settings)
    );
    let observer = function!(
        symbol!("idenso::coupled_word_test::alias_observer"),
        long.clone()
    ) * &input;
    assert_eq!(merged(&observer, MergedTraces::Ordinary), None);
    let detached = function!(symbol!("idenso::coupled_word_test::metadata"; Scalar), long) * &input;
    assert_eq!(
        open_chain_kernel::simplify(&detached, settings),
        open_chain_kernel::stepwise(&detached, settings),
        "{detached}"
    );
    // Each term of a sum closes its own summed indices, so both terms merge.
    let term = |[first, second, third]: [usize; 3]| {
        words.trace(&[Index(0), Slash(first), Index(1), Slash(second)])
            * words.chain(&[Index(1), Slash(third), Index(0)])
    };
    let input = term([0, 1, 10]) + term([2, 3, 11]);
    let p = |label| words.momentum(label);
    let merged_term = |[first, second, third]: [usize; 3]| {
        Atom::num(8) * ETS.metric_literal(p(second), p(third)) * words.chain(&[Slash(first)])
            + Atom::num(8) * ETS.metric_literal(p(first), p(third)) * words.chain(&[Slash(second)])
    };
    let simplified = open_chain_kernel::simplify(&input, settings);
    assert_eq!(
        simplified,
        merged_term([0, 1, 10]) + merged_term([2, 3, 11])
    );
    assert_ne!(simplified, open_chain_kernel::stepwise(&input, settings));
}

#[test]
fn merging_keeps_the_scheme_and_expansion_gates() {
    let spaces = BmhvSpaces::new(
        symbol!("idenso::coupled_word_test::d"),
        symbol!("idenso::coupled_word_test::dh"),
    )
    .unwrap();
    let axial = Some(MergedTraces::OrdinaryAndAxial);
    for (settings, expected) in [
        (GammaSimplifySettings::repeated_pairs(), axial),
        (GammaSimplifySettings::canonical(), axial),
        (
            GammaSimplifySettings::default().with_scheme(GammaScheme::AnticommutingGamma5Pairs),
            axial,
        ),
        (
            GammaSimplifySettings::default().with_scheme(GammaScheme::Ndr),
            axial,
        ),
        (
            GammaSimplifySettings::default().with_scheme(GammaScheme::Kks),
            Some(MergedTraces::Ordinary),
        ),
        (
            GammaSimplifySettings::default().with_scheme(GammaScheme::Larin),
            None,
        ),
        (
            GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces)),
            None,
        ),
        (
            GammaSimplifySettings::default().with_gamma5_epsilon_expansion(),
            None,
        ),
        (
            GammaSimplifySettings::default().without_trace_evaluation(),
            None,
        ),
    ] {
        assert_eq!(
            DiracSimplifier::new(&settings).mergeable_traces(),
            expected,
            "{settings:?}"
        );
    }
    let settings = GammaSimplifySettings::default();
    let _stepwise = chain_schedule_test_switch::force_stepwise();
    assert_eq!(DiracSimplifier::new(&settings).mergeable_traces(), None);
}

#[test]
fn observed_and_budgeted_selections_keep_their_words() {
    let words = Words::four();
    let input = Product::traces([&sharing(4, 2, 0, Order::Forward)])
        .with_chain(&sharing(3, 2, 10, Order::Reversed))
        .atom(&words);
    for (settings, label) in [
        (
            AlgebraSettings {
                max_passes: Some(1),
                ..open_chain_kernel::algebra(GammaSimplifySettings::default())
            },
            "a pass budget",
        ),
        (
            AlgebraSettings {
                collect_coefficients: false,
                ..open_chain_kernel::algebra(GammaSimplifySettings::default())
            },
            "uncollected coefficients",
        ),
        (
            open_chain_kernel::algebra(GammaSimplifySettings::default().without_trace_evaluation()),
            "inert traces",
        ),
        (
            open_chain_kernel::algebra(
                GammaSimplifySettings::default().with_scheme(GammaScheme::Larin),
            ),
            "Larin",
        ),
    ] {
        assert_eq!(
            open_chain_kernel::simplify_algebra(&input, &settings),
            open_chain_kernel::stepwise_algebra(&input, &settings),
            "{label}"
        );
    }
    let inert = open_chain_kernel::simplify_algebra(
        &input,
        &open_chain_kernel::algebra(GammaSimplifySettings::default().without_trace_evaluation()),
    );
    assert!(inert.contains_symbol(T.trace), "inert traces stay: {inert}");

    // A broadcast normalizer of the product only sees stepwise words.
    let wrapper = symbol!(
        "idenso::coupled_word_test::broadcast",
        tag = T.broadcast,
        norm = |_, _| {}
    );
    let wrapped = function!(wrapper, &input);
    let settings = GammaSimplifySettings::default();
    assert_eq!(
        open_chain_kernel::simplify(&wrapped, settings),
        open_chain_kernel::stepwise(&wrapped, settings)
    );

    // A scalar callback in the selection observes the same words as the
    // stepwise schedule.
    let calls = Arc::new(Mutex::new(Vec::new()));
    let recorded = Arc::clone(&calls);
    let callback = symbol!("idenso::coupled_word_test::observer"; Scalar;
        norm = move |node, _| recorded.lock().unwrap().push(node.to_owned())
    );
    let observed = function!(callback, words.trace(&[Index(5), Index(5)])) * &input;
    // Building the input already normalized the unevaluated trace once.
    calls.lock().unwrap().clear();
    let merged_result = open_chain_kernel::simplify(&observed, settings);
    let merged_calls = mem::take(&mut *calls.lock().unwrap());
    let stepwise_result = open_chain_kernel::stepwise(&observed, settings);
    assert_eq!(merged_result, stepwise_result);
    assert_eq!(merged_calls, *calls.lock().unwrap());
}

/// Admission lowers a raised base to copies that keep their bound indices
/// apart. Words then merge within each copy, and through a slot that the base
/// exports also across copies, without mixing the summed indices of either.
#[test]
fn raised_products_merge_without_mixing_their_copies() {
    let words = Words::four();
    // A summand of the base: coupled traces summing `bound`, which export the
    // slot `exported` when they carry it in place of a slash.
    let summand = |first: usize, bound: [usize; 2], exported: Option<usize>| {
        let [mu, nu] = bound.map(Index);
        let open = exported.map_or(Slash(first), Index);
        [
            vec![mu, open, nu, Slash(first + 1)],
            vec![nu, Slash(first + 2), mu, Slash(first + 3)],
        ]
    };
    let momenta = [0, 10];
    for settings in [
        GammaSimplifySettings::repeated_pairs(),
        GammaSimplifySettings::canonical(),
    ] {
        for exported in [None, Some(4)] {
            // Both summands spell their summed indices alike.
            let base = Atom::sum(momenta.map(|first| {
                Product {
                    traces: summand(first, [0, 1], exported).to_vec(),
                    chain: None,
                }
                .atom(&words)
            }));
            let square = base.pow(2);
            assert!(matches!(square.as_view(), AtomView::Pow(_)), "{square}");
            let results = [
                open_chain_kernel::simplify(&square, settings),
                open_chain_kernel::stepwise(&square, settings),
            ];
            for sample in 0..SAMPLES {
                let mut expected = Multivector::scalar(0);
                for left in momenta {
                    for right in momenta {
                        let traces = summand(left, [0, 1], exported)
                            .into_iter()
                            .chain(summand(right, [2, 3], exported))
                            .collect();
                        let product = Product {
                            traces,
                            chain: None,
                        };
                        expected = expected.sum(&product.clifford(sample));
                    }
                }
                assert!(!expected.is_zero(), "sample {sample} must be nontrivial");
                for (result, schedule) in results.iter().zip(["merged", "stepwise"]) {
                    assert!(
                        Multivector::of_result(result, &words, sample).equals(&expected),
                        "{schedule} {square}, sample {sample}: {result}"
                    );
                }
            }
        }
    }
}

/// Contraction closes a chain between external spinors into a line that no
/// gamma rule reads, so the chain must be complete one pass after its traces
/// are evaluated. Merging one pair would leave the traces of the others.
#[test]
fn lines_between_external_spinors_keep_the_stepwise_words() {
    let words = Words::four();
    let port = |name: &str| {
        words
            .spin
            .slot::<AbstractIndex, _>(symbol!(format!("idenso::coupled_word_test::{name}")))
            .to_atom()
    };
    let spinor = |name: &str, port: &Atom| {
        FunctionBuilder::new(
            T.rank_one_tensor_symbol(&format!("idenso::coupled_word_test::{name}")),
        )
        .add_arg(port)
        .finish()
    };
    // ubar chain u times a trace, each line with indices and spinor ports of
    // its own.
    let line = |ports: [&str; 2], [mu, nu]: [usize; 2], first: usize, lead: &[Letter]| {
        let [start, end] = ports.map(port);
        let word = lead
            .iter()
            .copied()
            .chain([Index(nu), Slash(first + 2), Index(mu)]);
        words.trace(&[Index(mu), Slash(first), Index(nu), Slash(first + 1)])
            * chain!(&start, &end; word.map(|letter| words.factor(letter)))
            * spinor("ubar", &start)
            * spinor("u", &end)
    };
    let single = line(["i", "j"], [0, 1], 0, &[]);
    let inputs = [
        single.clone(),
        &single * line(["k", "l"], [2, 3], 10, &[]),
        (&single + line(["i", "j"], [0, 1], 10, &[])).pow(2),
    ];
    let chiral = line(["i", "j"], [0, 1], 0, &[Plus]);
    for settings in [
        GammaSimplifySettings::repeated_pairs(),
        GammaSimplifySettings::canonical(),
    ] {
        for input in &inputs {
            assert_eq!(merged(input, MergedTraces::OrdinaryAndAxial), None);
            let result = open_chain_kernel::simplify(input, settings);
            assert_eq!(
                result,
                open_chain_kernel::stepwise(input, settings),
                "{input}"
            );
            // Every pair of a line of ordinary gammas is contracted.
            assert!(!result.contains_symbol(T.trace), "{input}: {result}");
            assert!(!result.has_repeated_explicit_indices(), "{input}: {result}");
        }
        assert_eq!(merged(&chiral, MergedTraces::OrdinaryAndAxial), None);
        assert_eq!(
            open_chain_kernel::simplify(&chiral, settings),
            open_chain_kernel::stepwise(&chiral, settings),
            "{chiral}"
        );
    }
    // Without its spinors the same pair merges.
    let free = words.trace(&[Index(0), Slash(0), Index(1), Slash(1)])
        * words.chain(&[Index(1), Slash(2), Index(0)]);
    assert!(merged(&free, MergedTraces::Ordinary).is_some());
}

/// Ten distinct slashes remain of `Tr(mu a) Tr(mu b1 ... b9)`. Separately, the
/// second trace takes the four-dimensional kernel; merged, the slashed trace
/// takes the complete pairing recurrence. The two polynomials differ by
/// Schouten identities, which hold for every four-dimensional momentum.
#[test]
fn ten_gamma_merges_equal_the_separate_traces_modulo_schouten_identities() {
    let words = Words::four();
    let settings = GammaSimplifySettings::default();
    let terms = |polynomial: &Atom| match polynomial.as_view() {
        AtomView::Add(sum) => sum.get_nargs(),
        _ => 1,
    };
    for (slashes, [merged_terms, separate_terms]) in [(7, [105, 105]), (9, [945, 693])] {
        let second = (10..10 + slashes).map(Slash).collect::<Vec<_>>();
        let product =
            Product::traces([&[Index(0), Slash(0)], &[&[Index(0)][..], &second].concat()]);
        assert_merged_value(&product, &open_chain_kernel::algebra(settings));
        let input = product.atom(&words);
        let result = open_chain_kernel::simplify(&input, settings).expand();
        let separate = open_chain_kernel::stepwise(&input, settings).expand();
        assert_eq!(terms(&result), merged_terms, "{slashes} slashes");
        assert_eq!(terms(&separate), separate_terms, "{slashes} slashes");
        assert_eq!(result == separate, slashes == 7, "{slashes} slashes");
        // The merged polynomial is that of the slashed trace on its own.
        let slashed = Atom::num(4) * words.trace(&[&[Slash(0)][..], &second].concat());
        assert_eq!(
            result,
            open_chain_kernel::simplify(&slashed, settings).expand(),
            "{slashes} slashes"
        );
    }
}

/// Pair checks of every merge that `run` attempts on this thread.
fn pair_checks<R>(run: impl FnOnce() -> R) -> (R, usize) {
    PAIR_CHECKS.set(0);
    let result = run();
    (result, PAIR_CHECKS.get())
}

#[test]
fn chain_only_shared_indices_trigger_no_summed_scans() {
    const SHARED: usize = 64;
    let words = Words::four();
    let shared_word: Vec<_> = (0..SHARED).map(Index).collect();
    let first_chain = words.chain(&shared_word);
    let [start_b, end_b] = ["k", "l"].map(|name| {
        words
            .spin
            .slot::<AbstractIndex, _>(symbol!(format!("idenso::coupled_word_test::{name}")))
            .to_atom()
    });
    let second_chain =
        chain!(start_b, end_b; shared_word.iter().map(|&letter| words.factor(letter)));
    let unrelated_trace = words.trace(&[Slash(0), Slash(1)]);
    let product = unrelated_trace * &first_chain * &second_chain;

    SUMMED_CHECKS.set(0);
    let (result, checks) = pair_checks(|| merged(&product, MergedTraces::OrdinaryAndAxial));
    assert_eq!(result, None);
    assert_eq!(checks, 0);
    assert_eq!(
        SUMMED_CHECKS.get(),
        0,
        "indices shared only between open chains must not trigger product scans"
    );

    // Sharing one index between a trace and a chain triggers one summed scan
    // and one pair check, leaving the chain-only indices untouched.
    let coupled_trace = words.trace(&[Index(SHARED), Slash(0)]);
    let coupled_word: Vec<_> = shared_word.iter().copied().chain([Index(SHARED)]).collect();
    let coupled_product = coupled_trace * words.chain(&coupled_word) * second_chain;
    SUMMED_CHECKS.set(0);
    let (result, checks) = pair_checks(|| merged(&coupled_product, MergedTraces::OrdinaryAndAxial));
    assert!(result.is_some());
    assert_eq!(checks, 1);
    assert_eq!(SUMMED_CHECKS.get(), 1);
}

#[test]
fn wide_products_of_disjoint_traces_check_no_pair() {
    const WIDTH: usize = 256;
    let words = Words::four();
    let settings = GammaSimplifySettings::default();
    let dot = |first, second| ETS.metric_literal(words.momentum(first), words.momentum(second));
    // Slashed momenta are no summed index, even when every trace has one.
    for (slashes, label) in [
        (array::from_fn(|k| [2 * k, 2 * k + 1]), "distinct slashes"),
        (array::from_fn(|k| [0, k + 1]), "one common slash"),
    ] {
        let slashes: [[usize; 2]; WIDTH] = slashes;
        let disjoint = Atom::product(slashes.map(|pair| words.trace(&pair.map(Slash))));
        assert!(
            matches!(disjoint.as_view(), AtomView::Mul(product) if product.get_nargs() == WIDTH),
            "{label}"
        );
        let (result, checks) = pair_checks(|| merged(&disjoint, MergedTraces::OrdinaryAndAxial));
        assert_eq!((result, checks), (None, 0), "{label}");
        let (result, checks) = pair_checks(|| open_chain_kernel::simplify(&disjoint, settings));
        assert_eq!(checks, 0, "{label}");
        assert_eq!(
            result,
            Atom::product(slashes.map(|[first, second]| Atom::num(4) * dot(first, second))),
            "{label}"
        );
        // Two traces sharing an index are the only pair among them, checked
        // once in each order.
        let [first, second, last] = [0, 1, 2].map(|k| Slash(2 * WIDTH + k));
        let coupled =
            words.trace(&[Index(0), first]) * words.trace(&[Index(0), second, last, last]);
        let (result, checks) =
            pair_checks(|| merged(&(&disjoint * coupled), MergedTraces::Ordinary));
        assert_eq!(checks, 2, "{label}");
        assert_eq!(
            result,
            Some(Atom::num(4) * &disjoint * words.trace(&[first, second, last, last])),
            "{label}"
        );
    }
}

#[test]
fn equally_good_merges_follow_the_order_of_the_product() {
    let words = Words::four();
    // Both pairs collapse a two-gamma trace into a word of the same length.
    let pairs = [0, 1].map(|index| {
        let first = 10 * index;
        [
            words.trace(&[Index(index), Slash(first)]),
            words.trace(&[
                Index(index),
                Slash(first + 1),
                Slash(first + 2),
                Slash(first + 3),
            ]),
        ]
    });
    let input = Atom::product(pairs.iter().flatten());
    let AtomView::Mul(factors) = input.as_view() else {
        panic!("the input must be a product");
    };
    let earliest = factors
        .iter()
        .find_map(|factor| {
            pairs
                .iter()
                .position(|[short, _]| short.as_view() == factor)
        })
        .unwrap();
    let first = 10 * earliest;
    let expected = Atom::num(4)
        * words.trace(&[
            Slash(first),
            Slash(first + 1),
            Slash(first + 2),
            Slash(first + 3),
        ])
        * Atom::product(&pairs[1 - earliest]);
    // Every attempt hashes the indices with another seed.
    for _ in 0..16 {
        assert_eq!(
            merged(&input, MergedTraces::Ordinary),
            Some(expected.clone())
        );
    }
}
