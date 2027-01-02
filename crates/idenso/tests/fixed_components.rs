//! A fixed component such as `mink(4,cind(0))` is no index. A tensor with one is refused, and the
//! error names two notations for it: `p(cind(i))` is the upper component of a vector, and the basis
//! vector `δ(cind(i),mink(4,mu))` gives the lower Minkowski component, for a space component with
//! the opposite sign. Products of vectors, metrics and gamma matrices in these notations are
//! compared with explicit sums over components.

use idenso::bis;
use idenso::cook::{CookMode, CookSettings};
use idenso::dirac::AGS;
use idenso::tensor::{AlgebraSettings, ContractSettings, SymbolicTensor};
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::structure::representation::{BaseRepName, Minkowski, RepName};
use spenso::vector_symbol;
use std::array;
use symbolica::atom::{Atom, AtomView, Symbol};
use symbolica::{function, symbol};

const SIGNS: [i64; 4] = [1, -1, -1, -1];
/// The slots of the products: the components 0 and 1, and two summed indices.
const SLOTS: usize = 4;

#[derive(Clone, Copy, PartialEq)]
enum Notation {
    Slot,
    Basis,
    Component,
}

#[derive(Clone, Copy)]
enum Factor {
    Vector(usize, usize),
    Metric(usize, usize),
}

impl Factor {
    fn slots(self) -> Vec<usize> {
        match self {
            Self::Vector(_, slot) => vec![slot],
            Self::Metric(left, right) => vec![left, right],
        }
    }
}

struct Vectors {
    heads: [Symbol; 2],
    upper: [[i64; 4]; 2],
}

impl Vectors {
    fn new() -> Self {
        idenso::representations::initialize();
        Self {
            heads: [
                vector_symbol!("fixed_components::p"),
                vector_symbol!("fixed_components::q"),
            ],
            upper: [[2, 3, 5, 7], [11, 13, 17, 19]],
        }
    }

    /// The slot and, for the component `slot` as a basis vector on a new index, this vector.
    fn slot(notation: Notation, slot: usize, next: &mut i64) -> (Atom, Atom) {
        let mink = |index: Atom| Minkowski {}.new_rep(4).to_symbolic([index]);
        let component = function!(AIND_SYMBOLS.cind, slot);
        match notation {
            _ if slot > 1 => (mink(Atom::num(slot as i64)), Atom::one()),
            Notation::Slot => (mink(component), Atom::one()),
            Notation::Basis | Notation::Component => {
                *next += 1;
                let port = mink(Atom::num(*next));
                (port.clone(), function!(ETS.delta, component, port))
            }
        }
    }

    fn product(&self, factors: &[Factor], notation: Notation) -> Atom {
        let mut next = 10;
        factors.iter().fold(Atom::one(), |product, factor| {
            product
                * match *factor {
                    Factor::Vector(vector, slot) if notation == Notation::Component && slot < 2 => {
                        function!(self.heads[vector], function!(AIND_SYMBOLS.cind, slot))
                    }
                    Factor::Vector(vector, slot) => {
                        let (slot, basis) = Self::slot(notation, slot, &mut next);
                        function!(self.heads[vector], slot) * basis
                    }
                    Factor::Metric(left, right) => {
                        let (left, first) = Self::slot(notation, left, &mut next);
                        let (right, second) = Self::slot(notation, right, &mut next);
                        ETS.metric(left, right) * first * second
                    }
                }
        })
    }

    /// The sum of `term` over the values of the slots: an index runs over all components and a
    /// fixed one has its own value.
    fn sum(term: impl Fn([usize; SLOTS]) -> i64) -> i64 {
        (0..16)
            .map(|index| {
                let [mu, nu] = [index % 4, index / 4];
                SIGNS[mu] * SIGNS[nu] * term([0, 1, mu, nu])
            })
            .sum()
    }

    fn metric(left: usize, right: usize) -> i64 {
        if left == right { SIGNS[left] } else { 0 }
    }

    /// The value of a product with upper components; an index that does not occur gives its
    /// trace -2 of the signs, which is divided out.
    fn upper_value(&self, factors: &[Factor]) -> i64 {
        let value = Self::sum(|values| {
            factors
                .iter()
                .map(|factor| match *factor {
                    Factor::Vector(vector, slot) => self.upper[vector][values[slot]],
                    Factor::Metric(left, right) => Self::metric(values[left], values[right]),
                })
                .product()
        });
        let occurs = |slot| factors.iter().any(|factor| factor.slots().contains(&slot));
        value
            / [2, 3]
                .map(|slot| if occurs(slot) { 1 } else { -2 })
                .iter()
                .product::<i64>()
    }

    fn component(&self, vector: AtomView<'_>, component: usize) -> i64 {
        let AtomView::Fun(function) = vector else {
            panic!("not a vector: {vector}");
        };
        if function.get_symbol() == ETS.delta {
            return i64::from(function.get(0) == function!(AIND_SYMBOLS.cind, component).as_view());
        }
        let vector = self
            .heads
            .iter()
            .position(|head| *head == function.get_symbol());
        self.upper[vector.unwrap()][component]
    }

    /// The value of a result without indices.
    fn value(&self, result: AtomView<'_>) -> i64 {
        match result {
            AtomView::Num(_) => i64::try_from(result).unwrap(),
            AtomView::Add(sum) => sum.iter().map(|term| self.value(term)).sum(),
            AtomView::Mul(product) => product.iter().map(|factor| self.value(factor)).product(),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                self.value(base)
                    .pow(u32::try_from(i64::try_from(exponent).unwrap()).unwrap())
            }
            AtomView::Fun(function)
                if function.get_nargs() == 2
                    && [SPENSO_TAG.dot, ETS.metric].contains(&function.get_symbol()) =>
            {
                (0..4)
                    .map(|component| {
                        SIGNS[component]
                            * self.component(function.get(0), component)
                            * self.component(function.get(1), component)
                    })
                    .sum()
            }
            AtomView::Fun(function) if self.heads.contains(&function.get_symbol()) => (0..4)
                .find(|component| {
                    function.get(0) == function!(AIND_SYMBOLS.cind, *component).as_view()
                })
                .map(|component| self.component(result, component))
                .unwrap_or_else(|| panic!("not a component: {result}")),
            _ => panic!("not a number: {result}"),
        }
    }

    /// Both forms of an input with a fixed component in a slot are refused with the same words.
    fn assert_refused(input: &Atom) {
        let encoded = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .try_cook(input.as_view())
            .unwrap();
        for input in [input, &encoded] {
            let error = SymbolicTensor::infer(input.clone())
                .unwrap_err()
                .to_string();
            assert!(
                error.contains("is a fixed component, not an index"),
                "{input}: {error}"
            );
        }
    }
}

/// The first reason of an error stays, and the fixed component is named after it.
#[test]
fn an_error_at_a_fixed_component_keeps_its_reason() {
    let vectors = Vectors::new();
    let fixed = Minkowski {}
        .new_rep(4)
        .to_symbolic([function!(AIND_SYMBOLS.cind, 0)]);
    for (input, reason) in [
        (
            function!(ETS.metric, &fixed),
            "requires two compatible representation ports",
        ),
        (
            function!(vectors.heads[0], &fixed),
            "requires exactly one final structural port",
        ),
    ] {
        let error = SymbolicTensor::infer(input.clone()).unwrap_err();
        let error = error.to_string();
        let advice = error.find("is a fixed component, not an index");
        assert!(
            error.contains(reason) && error.find(reason) < advice,
            "{input}: {error}"
        );
    }
}

/// A fixed component elsewhere than at the place of the error is not named.
#[test]
fn other_errors_beside_a_fixed_component_stay() {
    let vectors = Vectors::new();
    let mink = |index: Atom| Minkowski {}.new_rep(4).to_symbolic([index]);
    let fixed = mink(function!(AIND_SYMBOLS.cind, 0));
    let vector = |argument: Atom| function!(vectors.heads[0], argument);
    let compact = function!(Minkowski::selfless_symbol(), 4);
    for (input, reason) in [
        (
            vector(function!(symbol!("fixed_components::M"; Scalar), &fixed)),
            "requires exactly one final structural port",
        ),
        (
            function!(SPENSO_TAG.pure_scalar, &fixed) * function!(SPENSO_TAG.dot, vector(compact)),
            "dot requires exactly two operands",
        ),
        (
            vector(mink(function!(symbol!("fixed_components::foo"), &fixed))),
            "requires exactly one final structural port",
        ),
        (
            function!(symbol!("fixed_components::foo"), &fixed, mink(Atom::num(1)))
                * vector(mink(Atom::num(1))),
            "is not tagged as a tensor",
        ),
    ] {
        let error = SymbolicTensor::infer(input.clone())
            .unwrap_err()
            .to_string();
        assert!(
            error.contains(reason) && !error.contains("is a fixed component, not an index"),
            "{input}: {error}"
        );
    }
}

#[test]
fn products_with_a_fixed_component_are_refused_or_have_its_value() {
    let vectors = Vectors::new();
    let mut all = (0..8)
        .map(|index| Factor::Vector(index / SLOTS, index % SLOTS))
        .collect::<Vec<_>>();
    for left in 0..SLOTS {
        all.extend((left..SLOTS).map(|right| Factor::Metric(left, right)));
    }
    // Every product of up to four factors, each one once.
    let mut products = vec![(0, Vec::new())];
    let mut tested = 0;
    while let Some((first, factors)) = products.pop() {
        if factors.len() < 4 {
            products.extend((first..all.len()).map(|next| {
                (
                    next,
                    factors
                        .iter()
                        .copied()
                        .chain([all[next]])
                        .collect::<Vec<_>>(),
                )
            }));
        }
        let mut counts = [0; SLOTS];
        for slot in factors.iter().flat_map(|factor| factor.slots()) {
            counts[slot] += 1;
        }
        if counts[0] + counts[1] == 0
            || [counts[2], counts[3]]
                .iter()
                .any(|count| ![0, 2].contains(count))
        {
            continue;
        }
        tested += 1;
        Vectors::assert_refused(&vectors.product(&factors, Notation::Slot));
        let upper = vectors.upper_value(&factors);
        for notation in [Notation::Basis, Notation::Component] {
            let input = vectors.product(&factors, notation);
            let result = SymbolicTensor::infer(input.clone())
                .unwrap()
                .contract(ContractSettings::default())
                .unwrap()
                .to_dots()
                .unwrap();
            // Each basis vector lowers its component.
            let lowered = factors
                .iter()
                .filter(|factor| {
                    notation == Notation::Basis || matches!(factor, Factor::Metric(..))
                })
                .flat_map(|factor| factor.slots())
                .filter(|slot| *slot == 1)
                .count();
            let expected = if lowered.is_multiple_of(2) {
                upper
            } else {
                -upper
            };
            assert_eq!(
                vectors.value(result.expression().as_view()),
                expected,
                "{input}"
            );
        }
    }
    println!("{tested} products");
    assert!(tested > 1000);
}

#[test]
fn traces_with_a_fixed_component_are_refused_or_have_its_value() {
    let vectors = Vectors::new();
    let mut tested = 0;
    for length in [2, 4] {
        for word in 0..SLOTS.pow(length) {
            let word = (0..length)
                .map(|place| word / SLOTS.pow(place) % SLOTS)
                .collect::<Vec<_>>();
            let counts: [usize; SLOTS] =
                array::from_fn(|slot| word.iter().filter(|other| **other == slot).count());
            if counts[0] + counts[1] == 0 || counts[2].max(counts[3]) > 2 {
                continue;
            }
            tested += 1;
            // An index that occurs once is closed by a vector.
            let closing = (2..SLOTS)
                .filter(|slot| counts[*slot] == 1)
                .map(|slot| Factor::Vector(slot - 2, slot))
                .collect::<Vec<_>>();
            let input = |notation| {
                let mut next = 10;
                word.iter().enumerate().fold(
                    vectors.product(&closing, notation),
                    |product, (place, slot)| {
                        let (slot, basis) = Vectors::slot(notation, *slot, &mut next);
                        let ends = [place, (place + 1) % word.len()].map(|end| bis!(4, end + 30));
                        product * function!(AGS.gamma, &ends[0], &ends[1], slot) * basis
                    },
                )
            };
            Vectors::assert_refused(&input(Notation::Slot));
            let result = SymbolicTensor::infer(input(Notation::Basis))
                .unwrap()
                .simplify_algebra(&AlgebraSettings::hep())
                .unwrap()
                .to_dots()
                .unwrap();
            let expected = Vectors::sum(|values| {
                let metric = |left: usize, right: usize| {
                    Vectors::metric(values[word[left]], values[word[right]])
                };
                let trace = if length == 2 {
                    4 * metric(0, 1)
                } else {
                    4 * (metric(0, 1) * metric(2, 3) - metric(0, 2) * metric(1, 3)
                        + metric(0, 3) * metric(1, 2))
                };
                closing.iter().fold(trace, |product, factor| match *factor {
                    Factor::Vector(vector, slot) => product * vectors.upper[vector][values[slot]],
                    Factor::Metric(..) => unreachable!(),
                })
            }) / (2..SLOTS)
                .map(|slot| if counts[slot] == 0 { -2 } else { 1 })
                .product::<i64>();
            let expected = if counts[1].is_multiple_of(2) {
                expected
            } else {
                -expected
            };
            assert_eq!(
                vectors.value(result.expression().as_view()),
                expected,
                "{word:?}"
            );
        }
    }
    println!("{tested} traces");
    assert!(tested > 100);
}
