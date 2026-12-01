use std::cell::Cell;

use spenso::g;
use spenso::network::tags::SPENSO_TAG as T;
use spenso::structure::representation::{Minkowski, Representation};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder};

use super::exterior::{Bound, Kernel, Letter, Variables};
use crate::dirac::GammaSimplifySettings;
use crate::tensor::{AlgebraSettings, SymbolicTensor};
use crate::test_support::{TestReps, test_initialize};

thread_local! {
    /// Loops evaluated as a whole on this thread.
    pub(super) static EVALUATED: Cell<u64> = const { Cell::new(0) };
    /// Leave every loop to the ordinary gamma pass on this thread.
    pub(super) static DISABLED: Cell<bool> = const { Cell::new(false) };
}

fn vector(name: &str, slot: &Atom) -> Atom {
    FunctionBuilder::new(T.rank_one_tensor_symbol(&format!("idenso::quark_loop_test::{name}")))
        .add_arg(slot)
        .finish()
}

/// `gamma(b0,b1,l0) gamma(b1,b2,l1) .. gamma(b_n,b0,l_n)`
fn cycle(r: &TestReps, letters: &[&Atom]) -> Atom {
    let spin = |position: usize| {
        r.bis4
            .pattern(Atom::num((300 + position % letters.len()) as i64))
    };
    letters
        .iter()
        .enumerate()
        .fold(Atom::num(1), |product, (position, letter)| {
            product
                * FunctionBuilder::new(crate::dirac::AGS.gamma)
                    .add_arg(spin(position))
                    .add_arg(spin(position + 1))
                    .add_arg(*letter)
                    .finish()
        })
}

/// A three-gluon-like vertex: `g(a,b)(k1-k2)(c)` and its two rotations.
fn vertex(a: &Atom, b: &Atom, c: &Atom) -> Atom {
    g!(a, b) * (vector("k1", c) - vector("k2", c))
        + g!(b, c) * (vector("k2", a) - 2 * vector("k3", a))
        + g!(c, a) * (vector("k3", b) - vector("k1", b))
}

fn slots(rep: &Representation<Minkowski>, count: usize) -> Vec<Atom> {
    (0..count)
        .map(|index| rep.pattern(Atom::num(100 + index as i64)))
        .collect()
}

/// The expanded value in dot notation and the two certificates.
fn simplified(input: &Atom, whole: bool) -> (Atom, bool, bool, u64) {
    DISABLED.with(|flag| flag.set(!whole));
    EVALUATED.with(|count| count.set(0));
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical()),
        epsilon: true,
        ..Default::default()
    };
    let tensor = SymbolicTensor::infer(input.clone())
        .unwrap()
        .simplify_algebra(&settings)
        .unwrap();
    DISABLED.with(|flag| flag.set(false));
    let certificates = (
        tensor.is_certified_closed_scalar(),
        tensor.is_certified_terminal_polynomial(),
    );
    let value = tensor.to_dots().unwrap().into_expression().expand();
    (
        value,
        certificates.0,
        certificates.1,
        EVALUATED.with(Cell::get),
    )
}

/// The loop evaluated as a whole equals the ordinary pass: value and certificates.
fn assert_same(input: &Atom) {
    let (ordinary, ordinary_scalar, ordinary_terminal, none) = simplified(input, false);
    let (whole, scalar, terminal, evaluated) = simplified(input, true);
    assert_eq!(none, 0, "the switch leaves the loop to the ordinary pass");
    assert_eq!(
        evaluated, 1,
        "the loop was not evaluated as a whole: {input}"
    );
    assert_eq!((&whole - &ordinary).expand(), Atom::Zero, "input {input}");
    assert!(!whole.is_zero(), "a vanishing value tests nothing: {input}");
    assert_eq!(
        (scalar, terminal),
        (ordinary_scalar, ordinary_terminal),
        "certificates, input {input}"
    );
}

/// Ten gamma matrices: two crossed gluons, a pair of adjacent ports, single
/// slashes and slashes of weighted sums.
fn crossed(rep: &Representation<Minkowski>, r: &TestReps) -> Atom {
    let s = slots(rep, 12);
    let x = Atom::var(symbolica::symbol!("idenso::quark_loop_test::x"));
    let letters: Vec<&Atom> = s[..10].iter().collect();
    cycle(r, &letters)
        * g!(&s[0], &s[4])
        * g!(&s[2], &s[6])
        * vector("p1", &s[1])
        * (vector("p2", &s[3]) + 2 * vector("p3", &s[3]))
        * vector("p1", &s[5])
        * (vector("p2", &s[7]) - &x * vector("p4", &s[7]))
        * g!(&s[8], &s[10])
        * g!(&s[10], &s[11])
        * g!(&s[11], &s[9])
}

#[test]
fn a_loop_with_crossed_gluons_and_weighted_slashes_equals_the_ordinary_pass() {
    let r = test_initialize();
    assert_same(&crossed(&r.mink_d, r));
    assert_same(&crossed(&r.mink4, r));
}

#[test]
fn vertex_sums_on_the_ports_equal_the_ordinary_pass() {
    let r = test_initialize();
    let s = slots(&r.mink_d, 14);
    let letters: Vec<&Atom> = s[..10].iter().collect();
    let slashes = vector("p1", &s[1])
        * (vector("p2", &s[3]) - vector("p1", &s[3]))
        * vector("p3", &s[5])
        * vector("p2", &s[7])
        * (vector("p1", &s[9]) + vector("p4", &s[9]));
    // one vertex on three ports, the two other ports paired
    assert_same(&(cycle(r, &letters) * &slashes * vertex(&s[0], &s[2], &s[4]) * g!(&s[6], &s[8])));
    // two vertices joined by a metric between their third legs
    assert_same(
        &(cycle(r, &letters)
            * &slashes
            * vertex(&s[0], &s[2], &s[10])
            * vertex(&s[4], &s[11], &s[12])
            * g!(&s[10], &s[11])
            * g!(&s[12], &s[13])
            * vertex(&s[6], &s[8], &s[13])),
    );
}

#[test]
fn free_slots_on_the_loop_and_on_a_vertex_equal_the_ordinary_pass() {
    let r = test_initialize();
    let s = slots(&r.mink_d, 12);
    let letters: Vec<&Atom> = s[..10].iter().collect();
    // s0 stays open on the loop, s10 on the vertex; s11 on a vector outside
    let input = cycle(r, &letters)
        * vector("p1", &s[1])
        * vector("p2", &s[3])
        * (vector("p3", &s[5]) + vector("p1", &s[5]))
        * vector("p2", &s[7])
        * vector("p4", &s[9])
        * vertex(&s[2], &s[4], &s[10])
        * g!(&s[6], &s[8])
        * vector("p3", &s[11]);
    assert_same(&input);
}

#[test]
fn a_sum_of_loops_is_evaluated_term_by_term() {
    let r = test_initialize();
    let s = slots(&r.mink_d, 12);
    let x = Atom::var(symbolica::symbol!("idenso::quark_loop_test::x"));
    let letters: Vec<&Atom> = s[..10].iter().collect();
    let closed = |first: &str| {
        cycle(r, &letters)
            * vector(first, &s[0])
            * vector("p2", &s[1])
            * g!(&s[2], &s[5])
            * g!(&s[3], &s[4])
            * vector("p3", &s[6])
            * vector("p1", &s[7])
            * g!(&s[8], &s[9])
    };
    let input = closed("p1") + &x * closed("p4");
    let (ordinary, ..) = simplified(&input, false);
    let (whole, _, _, evaluated) = simplified(&input, true);
    assert_eq!(evaluated, 2);
    assert_eq!((&whole - &ordinary).expand(), Atom::Zero);
}

#[test]
fn other_shapes_stay_with_the_ordinary_pass() {
    let r = test_initialize();
    let s = slots(&r.mink_d, 12);
    let ten: Vec<&Atom> = s[..10].iter().collect();
    let eight: Vec<&Atom> = s[..8].iter().collect();
    let closed = |letters: &[&Atom]| {
        letters.chunks(2).fold(cycle(r, letters), |product, pair| {
            product * g!(pair[0], pair[1])
        })
    };
    let colour = r.coad_da.pattern(Atom::num(7));
    let coloured = FunctionBuilder::new(T.tensor_symbol("idenso::quark_loop_test::t"))
        .add_arg(&s[0])
        .add_arg(&colour)
        .finish();
    for input in [
        // a loop of fewer letters
        closed(&eight),
        // a tensor of another kind on a port
        cycle(r, &ten)
            * &coloured
            * &coloured.replace(s[0].clone()).with(s[1].clone())
            * ten[2..]
                .chunks(2)
                .fold(Atom::num(1), |product, pair| product * g!(pair[0], pair[1])),
    ] {
        let (ordinary, ..) = simplified(&input, false);
        let (whole, _, _, evaluated) = simplified(&input, true);
        assert_eq!(evaluated, 0, "input {input}");
        assert_eq!(whole, ordinary, "input {input}");
    }
}

#[test]
fn tag_ceilings_drop_only_what_the_caller_drops() {
    let r = test_initialize();
    let s = slots(&r.mink_d, 10);
    let tag_symbol = symbolica::symbol!("idenso::quark_loop_test::tau");
    let tag = Atom::var(tag_symbol);
    let letters: Vec<&Atom> = s[..10].iter().collect();
    let input = cycle(r, &letters)
        * (vector("p1", &s[0]) + &tag * vector("p2", &s[0]))
        * (vector("p3", &s[1]) - &tag * vector("p1", &s[1]))
        * g!(&s[2], &s[5])
        * g!(&s[3], &s[4])
        * (vector("p2", &s[6]) + &tag * vector("p4", &s[6]))
        * vector("p1", &s[7])
        * (vector("p3", &s[8]) + &tag * vector("p2", &s[8]))
        * vector("p4", &s[9]);
    let (full, ..) = simplified(&input, true);
    let below = |value: &Atom, ceiling: i64| {
        let mut kept = Atom::Zero;
        let terms: Vec<AtomView<'_>> = match value.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            other => vec![other],
        };
        for term in terms {
            let power = |factor: AtomView<'_>| match factor {
                f if f == tag.as_view() => 1,
                AtomView::Pow(p) if p.get_base_exp().0 == tag.as_view() => {
                    i64::try_from(p.get_base_exp().1).unwrap()
                }
                _ => 0,
            };
            let total: i64 = match term {
                AtomView::Mul(product) => product.iter().map(power).sum(),
                other => power(other),
            };
            if total <= ceiling {
                kept += term.to_owned();
            }
        }
        kept
    };
    assert!(!(&full - &below(&full, 1)).expand().is_zero());
    let guard = crate::grade_limit::install(&[(tag_symbol, 1)]);
    let (limited, _, _, evaluated) = simplified(&input, true);
    drop(guard);
    assert_eq!(evaluated, 1);
    assert_eq!(
        (&below(&limited, 1) - &below(&full, 1)).expand(),
        Atom::Zero
    );
    // nothing above the ceiling is carried
    assert_eq!((&limited - &below(&limited, 1)).expand(), Atom::Zero);
}

/// The kernel on words whose traces are known in closed form.
#[test]
fn exterior_products_give_the_known_traces() {
    let variables = Variables::new(0, 2);
    let d = Variables::DIMENSION;
    let (aa, ab, bb) = (
        variables.dot(0, 0),
        variables.dot(0, 1),
        variables.dot(1, 1),
    );
    let reference = Kernel::new(&variables, 2, Vec::new());
    // a sum of `number * product of variable^power`
    let polynomial = |terms: &[(i128, &[(usize, u8)])]| {
        terms
            .iter()
            .fold(variables.zero(), |sum, (number, powers)| {
                reference.sum(&sum, &variables.monomial(*number, powers))
            })
    };
    let mut kernel = Kernel::new(&variables, 2, Vec::new());
    let (a, b) = (Letter::Vector(0), Letter::Vector(1));
    let (mu, nu, rho) = (Letter::Index(63), Letter::Index(62), Letter::Index(61));
    let mut scalar = |letters: &[Letter]| {
        let terms = kernel.trace(letters, &mut || {});
        match terms.as_slice() {
            [] => variables.zero(),
            [(bound, value)] if bound.is_empty() => value.clone(),
            other => panic!("not a scalar: {} terms", other.len()),
        }
    };
    // tr(a/ b/) = a.b, tr(a/ a/) = a.a (the trace of the unit matrix is left out)
    assert_eq!(scalar(&[a, b]), polynomial(&[(1, &[(ab, 1)])]));
    assert_eq!(scalar(&[a, a]), polynomial(&[(1, &[(aa, 1)])]));
    // tr(gamma^mu gamma_mu) = D
    assert_eq!(scalar(&[mu, mu]), polynomial(&[(1, &[(d, 1)])]));
    // tr(gamma^mu a/ gamma_mu b/) = (2 - D) a.b
    assert_eq!(
        scalar(&[mu, a, mu, b]),
        polynomial(&[(2, &[(ab, 1)]), (-1, &[(d, 1), (ab, 1)])])
    );
    // tr(gamma^mu gamma^nu gamma_mu gamma_nu) = D (2 - D)
    assert_eq!(
        scalar(&[mu, nu, mu, nu]),
        polynomial(&[(2, &[(d, 1)]), (-1, &[(d, 2)])])
    );
    // tr(gamma^mu gamma^nu gamma_nu gamma_mu) = D^2
    assert_eq!(scalar(&[mu, nu, nu, mu]), polynomial(&[(1, &[(d, 2)])]));
    // three mutually crossed pairs: gamma^mu gamma^nu gamma^rho gamma_mu
    // = 4 g^{nu rho} + (D - 4) gamma^nu gamma^rho, closed with gamma_nu gamma_rho:
    // 4 D + (D - 4)(2 - D) D = -4 D + 6 D^2 - D^3 (16 at D = 4)
    assert_eq!(
        scalar(&[mu, nu, rho, mu, nu, rho]),
        polynomial(&[(-4, &[(d, 1)]), (6, &[(d, 2)]), (-1, &[(d, 3)])])
    );
    // tr(a/ b/ a/ b/) = 2 (a.b)^2 - a.a b.b
    assert_eq!(
        scalar(&[a, b, a, b]),
        polynomial(&[(2, &[(ab, 2)]), (-1, &[(aa, 1), (bb, 1)])])
    );
    // tr(gamma^mu a/ gamma^nu b/ gamma_mu a/ gamma_nu b/): the pairs cross and
    // each encloses three letters, in every reading of the cyclic word
    let crossed = scalar(&[mu, a, nu, b, mu, a, nu, b]);
    assert_eq!(crossed, scalar(&[a, nu, b, mu, a, nu, b, mu]));
    assert_eq!(crossed, scalar(&[nu, b, mu, a, nu, b, mu, a]));
    // a free index: tr(gamma^mu a/) = a^mu
    let terms = kernel.trace(&[Letter::Index(0), a], &mut || {});
    assert_eq!(terms.len(), 1);
    assert_eq!(terms[0].0, vec![(0, Bound::Vector(0))]);
    assert_eq!(terms[0].1, polynomial(&[(1, &[])]));
    // odd words vanish
    assert!(kernel.trace(&[a, b, a], &mut || {}).is_empty());
    assert!(!kernel.overflow.get());
}

/// Gaussian integers, 4 x 4 matrices of them and the Dirac matrices in the
/// Dirac representation (metric +,-,-,-): an independent numerical oracle in
/// four dimensions.
mod explicit {
    pub(super) type Complex = (i128, i128);
    pub(super) type Matrix = [[Complex; 4]; 4];

    fn times(a: Complex, b: Complex) -> Complex {
        (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
    }

    pub(super) fn unit() -> Matrix {
        let mut out = [[(0, 0); 4]; 4];
        for (i, row) in out.iter_mut().enumerate() {
            row[i] = (1, 0);
        }
        out
    }

    pub(super) fn product(a: &Matrix, b: &Matrix) -> Matrix {
        let mut out = [[(0, 0); 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                for (k, right) in b.iter().enumerate() {
                    let term = times(a[i][k], right[j]);
                    out[i][j] = (out[i][j].0 + term.0, out[i][j].1 + term.1);
                }
            }
        }
        out
    }

    pub(super) fn trace(a: &Matrix) -> Complex {
        (0..4).fold((0, 0), |sum, i| (sum.0 + a[i][i].0, sum.1 + a[i][i].1))
    }

    /// `gamma^mu` with an upper index.
    pub(super) fn gamma(mu: usize) -> Matrix {
        let o = (0, 0);
        let p = (1, 0);
        let m = (-1, 0);
        let i = (0, 1);
        let n = (0, -1);
        match mu {
            0 => [[p, o, o, o], [o, p, o, o], [o, o, m, o], [o, o, o, m]],
            1 => [[o, o, o, p], [o, o, p, o], [o, m, o, o], [m, o, o, o]],
            2 => [[o, o, o, n], [o, o, i, o], [o, i, o, o], [n, o, o, o]],
            _ => [[o, o, p, o], [o, o, o, m], [m, o, o, o], [o, p, o, o]],
        }
    }

    pub(super) const SIGNATURE: [i128; 4] = [1, -1, -1, -1];

    /// `v/ = v^mu gamma_mu`.
    pub(super) fn slash(v: &[i128; 4]) -> Matrix {
        let mut out = [[(0, 0); 4]; 4];
        for mu in 0..4 {
            let g = gamma(mu);
            for i in 0..4 {
                for j in 0..4 {
                    out[i][j].0 += SIGNATURE[mu] * v[mu] * g[i][j].0;
                    out[i][j].1 += SIGNATURE[mu] * v[mu] * g[i][j].1;
                }
            }
        }
        out
    }

    pub(super) fn dot(a: &[i128; 4], b: &[i128; 4]) -> i128 {
        (0..4).map(|mu| SIGNATURE[mu] * a[mu] * b[mu]).sum()
    }
}

/// The trace of a word with summed indices, by explicit matrices: the sum
/// over the values of every summed index of the trace of the product.
fn explicit_trace(letters: &[Letter], vectors: &[[i128; 4]]) -> i128 {
    let mut indices: Vec<u8> = letters
        .iter()
        .filter_map(|letter| match letter {
            Letter::Index(index) => Some(*index),
            Letter::Vector(_) => None,
        })
        .collect();
    indices.sort_unstable();
    indices.dedup();
    let mut total = 0i128;
    for assignment in 0..4usize.pow(indices.len() as u32) {
        let value = |index: u8| {
            let position = indices.iter().position(|known| *known == index).unwrap();
            (assignment >> (2 * position)) & 3
        };
        // one factor of the metric per summed pair: gamma^mu .. gamma_mu
        let mut sign = 1i128;
        for &index in &indices {
            sign *= explicit::SIGNATURE[value(index)];
        }
        let mut product = explicit::unit();
        for letter in letters {
            let matrix = match letter {
                Letter::Index(index) => explicit::gamma(value(*index)),
                Letter::Vector(vector) => explicit::slash(&vectors[usize::from(*vector)]),
            };
            product = explicit::product(&product, &matrix);
        }
        let (real, imaginary) = explicit::trace(&product);
        assert_eq!(imaginary, 0);
        total += sign * real;
    }
    total
}

/// The kernel against explicit Dirac matrices in four dimensions, on words
/// with nested, crossed and fully crossed pairs and slashes of weighted sums
/// of linearly dependent vectors.
#[test]
fn exterior_products_equal_explicit_matrices_in_four_dimensions() {
    // a small deterministic generator of integers in -3..=3
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % 7) as i128 - 3
    };
    let basis = 5usize;
    let momenta: Vec<[i128; 4]> = (0..basis)
        .map(|_| [next(), next(), next(), next()])
        .collect();
    let variables = Variables::new(0, basis);
    let (mu, nu, rho, sigma, tau) = (
        Letter::Index(63),
        Letter::Index(62),
        Letter::Index(61),
        Letter::Index(60),
        Letter::Index(59),
    );
    for round in 0..6 {
        let mut kernel = Kernel::new(&variables, basis, Vec::new());
        // weighted sums of two or three basis vectors, and their components
        let mut numeric: Vec<[i128; 4]> = momenta.clone();
        let mut table: Vec<Letter> = (0..basis as u16).map(Letter::Vector).collect();
        for sum in 0..5 {
            let members = [sum % basis, (sum + 1 + round) % basis, (sum + 3) % basis];
            let mut combination = Vec::new();
            let mut components = [0i128; 4];
            let mut picked: Vec<usize> = members.to_vec();
            picked.sort_unstable();
            picked.dedup();
            for member in picked {
                let weight = match next() {
                    0 => 2,
                    other => other,
                };
                combination.push((member, variables.constant(weight)));
                for (component, value) in components.iter_mut().zip(momenta[member]) {
                    *component += weight * value;
                }
            }
            let vector = kernel.vector(combination);
            while numeric.len() <= usize::from(vector) {
                numeric.push([0; 4]);
            }
            numeric[usize::from(vector)] = components;
            table.push(Letter::Vector(vector));
        }
        let v = |position: usize| table[(position + round) % table.len()];
        let words: Vec<Vec<Letter>> = vec![
            // nested and adjacent pairs
            vec![mu, v(0), nu, v(5), nu, v(6), mu, v(1)],
            vec![mu, mu, v(5), nu, v(2), v(7), nu, v(6)],
            // two crossed pairs with slashes between every letter
            vec![mu, v(5), nu, v(6), mu, v(7), nu, v(8)],
            // three mutually crossed pairs
            vec![mu, v(5), nu, v(0), rho, v(6), mu, v(7), nu, v(1), rho, v(8)],
            // five mutually crossed pairs, ten slashes
            vec![
                mu,
                v(5),
                nu,
                v(6),
                rho,
                v(0),
                sigma,
                v(7),
                tau,
                v(1),
                mu,
                v(8),
                nu,
                v(2),
                rho,
                v(9),
                sigma,
                v(3),
                tau,
                v(4),
            ],
            // a pair inside a pair that crosses a third, repeated vectors
            vec![mu, nu, v(5), v(5), nu, rho, v(6), mu, v(0), rho, v(6), v(7)],
        ];
        for word in &words {
            let terms = kernel.trace(word, &mut || {});
            assert!(!kernel.overflow.get());
            let mut value = 0i128;
            for (bound, polynomial) in &terms {
                assert!(bound.is_empty());
                for term in 0..polynomial.nterms() {
                    let monomial = polynomial.monomial(term);
                    let mut product = polynomial.coefficient(term);
                    for variable in 0..variables.count() {
                        let power = u32::from(variables.exponent(monomial, variable));
                        let base = match variables.dot_of(variable) {
                            Some((i, j)) => explicit::dot(&momenta[i], &momenta[j]),
                            None => 4,
                        };
                        product *= base.pow(power);
                    }
                    value += product;
                }
            }
            assert_eq!(
                4 * value,
                explicit_trace(word, &numeric),
                "round {round}, word {word:?}"
            );
        }
    }
}
