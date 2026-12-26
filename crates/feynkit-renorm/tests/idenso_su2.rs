//! SU(2) through `idenso::color` against the explicit 2x2 matrices of the group
//! module, on random closed colour networks.
//!
//! The networks are products of closed fundamental traces of generators and of
//! structure constants, every adjoint index summed. They are evaluated twice:
//! explicitly, with the generators `T^a = sigma^a/2` and `f^{abc} =
//! epsilon^{abc}` of [`SpecialUnitary`] over `GF(p)`; and symbolically, written
//! in Idenso's colour vocabulary (`cof(2)`, `coad(3)`) and reduced by
//! `simplify_algebra`, after which the remaining SU(N) invariants are given
//! their SU(2) values (`T_F = 1/2`, `C_F = 3/4`, `C_A = 2`). The vocabulary map
//! is the one of the port's harness: the package's `T(a, i, j)` is
//! `t(a, j, dind(i))`, its `f(a, b, c)` is `f(a, c, b)`.

mod support;

use feynkit_renorm::{exact::PrimeField, groups::SpecialUnitary};
use idenso::{
    color::{CS, ColorSimplifySettings},
    representations::{ColorAdjoint, ColorFundamental},
    tensor::{AlgebraSettings, SymbolicTensor},
};
use spenso::structure::representation::RepName;
use support::Words;
use symbolica::{
    atom::{Atom, AtomCore},
    domains::{float::Complex, rational::Rational},
    parse, symbol,
};

/// A closed network: fundamental traces (lists of adjoint labels) and structure
/// constants (triples of adjoint labels); every label occurs exactly twice.
#[derive(Debug)]
struct Network {
    traces: Vec<Vec<usize>>,
    structure: Vec<[usize; 3]>,
    labels: usize,
}

impl Network {
    fn random(words: &mut Words) -> Self {
        loop {
            let n_traces = 1 + words.below(2) as usize;
            let mut lengths: Vec<usize> =
                (0..n_traces).map(|_| 2 + words.below(3) as usize).collect();
            let n_f = words.below(3) as usize;
            let mut legs = lengths.iter().sum::<usize>() + 3 * n_f;
            if legs % 2 == 1 {
                lengths[0] += 1;
                legs += 1;
            }
            if legs > 10 {
                continue;
            }
            // a random perfect matching of the adjoint legs
            let mut slots: Vec<usize> = (0..legs).collect();
            for k in (1..slots.len()).rev() {
                slots.swap(k, words.below(k as u64 + 1) as usize);
            }
            let mut label = vec![0; legs];
            for (pair, chunk) in slots.chunks(2).enumerate() {
                label[chunk[0]] = pair;
                label[chunk[1]] = pair;
            }
            let mut next = label.into_iter();
            let traces = lengths
                .iter()
                .map(|&l| next.by_ref().take(l).collect())
                .collect();
            let structure = (0..n_f)
                .map(|_| {
                    [
                        next.next().unwrap(),
                        next.next().unwrap(),
                        next.next().unwrap(),
                    ]
                })
                .collect();
            return Self {
                traces,
                structure,
                labels: legs / 2,
            };
        }
    }

    /// The value with the explicit SU(2) tables.
    fn explicit(&self, f: &PrimeField) -> u64 {
        let su2 = SpecialUnitary::new(2);
        let (t, fabc) = (
            su2.generators(f).unwrap(),
            su2.structure_constants(f).unwrap(),
        );
        let mut total = 0;
        for assignment in 0..3usize.pow(self.labels as u32) {
            let value = |label: usize| (assignment / 3usize.pow(label as u32)) % 3;
            let mut term = 1;
            for s in &self.structure {
                term = f.mul(term, fabc.get(&[value(s[0]), value(s[1]), value(s[2])]));
            }
            for trace in &self.traces {
                // Tr(T^{a_1} ... T^{a_k}) by 2x2 matrix products
                let mut m = [[1u64, 0], [0, 1]];
                for &label in trace {
                    let a = value(label);
                    let mut next = [[0u64; 2]; 2];
                    for (i, row) in next.iter_mut().enumerate() {
                        for (k, entry) in row.iter_mut().enumerate() {
                            *entry = (0..2)
                                .fold(0, |acc, j| f.add(acc, f.mul(m[i][j], t.get(&[a, j, k]))));
                        }
                    }
                    m = next;
                }
                term = f.mul(term, f.add(m[0][0], m[1][1]));
            }
            total = f.add(total, term);
        }
        total
    }

    /// The network in Idenso's colour vocabulary.
    fn idenso(&self) -> Atom {
        let adj = |label: usize| {
            ColorAdjoint {}
                .new_rep(3)
                .to_symbolic([parse!(&format!("su2a{label}"))])
        };
        let fund = |k: usize, j: usize| {
            ColorFundamental {}
                .new_rep(2)
                .to_symbolic([parse!(&format!("su2i{k}x{j}"))])
        };
        let dind = |x: Atom| symbol!("spenso::dind").call((x,));
        let mut out = Atom::num(1);
        for (k, trace) in self.traces.iter().enumerate() {
            let n = trace.len();
            for (j, &label) in trace.iter().enumerate() {
                // T(a, i, j) -> t(a, j, dind(i)): the chain i_j -> i_{j+1}
                out *=
                    CS.t.call((adj(label), fund(k, (j + 1) % n), dind(fund(k, j))));
            }
        }
        for s in &self.structure {
            // package f(a, b, c) -> f(a, c, b)
            out *= CS.f.call((adj(s[0]), adj(s[2]), adj(s[1])));
        }
        out
    }
}

/// The SU(2) values of the invariants Idenso leaves: `T_F`, `C_F`, `C_A`.
fn su2_invariants(expression: &Atom) -> Atom {
    let rules = [
        ("spenso::idx(2,spenso::cof(2))", Atom::num((1, 2))),
        ("spenso::cas(2,spenso::cof(2))", Atom::num((3, 4))),
        ("spenso::cas(2,spenso::coad(3))", Atom::num(2)),
        ("spenso::idx(2,spenso::coad(3))", Atom::num(2)),
    ];
    let mut out = expression.clone();
    for (pattern, value) in rules {
        out = out
            .replace(parse!(pattern).to_pattern())
            .with(value.clone());
    }
    out.expand()
}

fn simplify(expression: &Atom) -> Atom {
    SymbolicTensor::infer(expression.clone())
        .expect("a colour network")
        .simplify_algebra(&AlgebraSettings {
            color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
            ..Default::default()
        })
        .expect("Idenso simplifies the network")
        .into_expression()
}

fn image(f: &PrimeField, number: &Atom) -> Option<u64> {
    let z = Complex::<Rational>::try_from(number).ok()?;
    let (re, im) = (f.rational(&z.re).ok()?, f.rational(&z.im).ok()?);
    Some(f.add(re, f.mul(im, f.i().ok()?)))
}

#[test]
fn su2_through_idenso_equals_explicit_matrices_on_random_networks() {
    let f = PrimeField::standard();
    let mut words = Words::new(2026);
    let mut served = 0;
    let mut nonzero = 0;
    let mut tried = 0;
    while served < 20 {
        tried += 1;
        assert!(
            tried <= 60,
            "Idenso reduced only {served} of {tried} SU(2) networks to numbers"
        );
        let network = Network::random(&mut words);
        let expected = network.explicit(&f);
        let reduced = su2_invariants(&simplify(&network.idenso()));
        match image(&f, &reduced) {
            Some(value) => {
                assert_eq!(value, expected, "{network:?}: Idenso gives {reduced}");
                served += 1;
                nonzero += (expected != 0) as usize;
            }
            None => println!("not reduced to a number: {network:?} -> {reduced}"),
        }
    }
    println!("SU(2) networks: {served} compared ({nonzero} non-zero), {tried} drawn");
    assert!(nonzero >= 10, "{nonzero}");
}
