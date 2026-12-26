//! Shared support of the tests: `sm_ng` at the sampling minimum of an order step, flavour words,
//! functionals, one-generation forms, independent ranks, comparisons by value on prime fields after the
//! reconstruction's, and the contexts and data of the joint fits.
#![allow(dead_code)]

use feynkit_renorm::{
    bases::{Reducer, attach, candidates, hermitian_pair},
    classes::step_sampling_minimum,
    exact::{PrimeField, ZeroFields},
    fields::Space,
    fingerprint::Fingerprinter,
    flavour::{Letter, Structure},
    functional::{Density, LocalFunctional, Monomial, Occurrence, heads},
    matching::{Basis, OrderContext},
    orders::KeyData,
    spec::{Model, SamplingSize},
};
use std::collections::BTreeMap;
use symbolica::atom::{Atom, AtomCore, AtomView};

// ------------------------------------------------------------------------------ helpers

/// `sm_ng` sampled at the sampling minimum of an order step at loop order `l` (margin 0).
pub fn sm_ng(l: u32) -> Model {
    let probe = Model::builtin_sampled(
        "sm_ng",
        SamplingSize {
            minimum: 2,
            margin: 0,
        },
    )
    .unwrap();
    let minimum = step_sampling_minimum(&probe, l).unwrap().minimum;
    Model::builtin_sampled("sm_ng", SamplingSize { minimum, margin: 0 }).unwrap()
}

pub fn class(fields: &[&str]) -> Vec<String> {
    fields.iter().map(|f| (*f).to_owned()).collect()
}

pub fn word(letters: &[(&str, bool)]) -> Vec<Letter> {
    letters
        .iter()
        .map(|(n, d)| Letter {
            name: (*n).to_owned(),
            dagger: *d,
        })
        .collect()
}

/// One open chain from the first start label to the first end label.
pub fn chain(w: Vec<Letter>) -> Structure {
    Structure {
        chains: vec![(0, w, 0)],
        traces: Vec::new(),
    }
}

pub fn scale(model: &Model, f: &LocalFunctional, c: &Atom) -> LocalFunctional {
    LocalFunctional::integrate(f.density().scale(model.fields(), c).unwrap()).unwrap()
}

pub fn sum(parts: &[&LocalFunctional]) -> LocalFunctional {
    let mut d = Density::zero();
    for p in parts {
        d = &d + p.density();
    }
    LocalFunctional::integrate(d).unwrap()
}

/// True if the atom holds a flavour label `flav(..)`.
pub fn has_flavour_label(view: AtomView) -> bool {
    match view {
        AtomView::Fun(f) => f.get_symbol() == heads().flav || f.iter().any(has_flavour_label),
        AtomView::Mul(m) => m.iter().any(has_flavour_label),
        AtomView::Add(a) => a.iter().any(has_flavour_label),
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            has_flavour_label(b) || has_flavour_label(e)
        }
        _ => false,
    }
}

/// The coefficient without its flavour factors (every factor holding a flavour label: the letters
/// `y(a, b)`, `conj(y(b, a))` and the identity chains `delta(a, b)`), term by term.
pub fn without_flavour_factors(c: AtomView) -> Atom {
    match c {
        AtomView::Add(a) => {
            let mut out = Atom::num(0);
            for t in a.iter() {
                out += without_flavour_factors(t);
            }
            out
        }
        AtomView::Mul(m) => {
            let mut out = Atom::num(1);
            for f in m.iter() {
                if !has_flavour_label(f) {
                    out *= f.to_owned();
                }
            }
            out
        }
        v if has_flavour_label(v) => Atom::num(1),
        v => v.to_owned(),
    }
}

/// The one-generation form of a flavoured functional of ONE chain letter at most per line and no trace:
/// at one generation every letter is the scalar coupling, which the one-family basis elements do not
/// carry, so its flavour factors are set to one and the flavour slot is dropped from every occurrence.
pub fn to_one_generation(ng: &Model, free: &Model, f: &LocalFunctional) -> LocalFunctional {
    let monos: Vec<Monomial> = f
        .density()
        .monomials()
        .unwrap()
        .into_iter()
        .map(|m| {
            let coefficient = without_flavour_factors(m.coefficient.as_view());
            assert!(
                !has_flavour_label(coefficient.as_view()),
                "a flavour label left in {coefficient}"
            );
            Monomial {
                coefficient,
                occurrences: m
                    .occurrences
                    .into_iter()
                    .map(|o| {
                        let flavoured = ng.fields().get(&o.field).is_some_and(|fi| {
                            matches!(
                                fi.slots.last().map(|s| &s.space),
                                Some(Space::Flavour { .. })
                            )
                        });
                        let mut slots = o.slots;
                        if flavoured {
                            slots.pop();
                        }
                        Occurrence::new(&o.field, slots).with_derivatives(o.derivatives)
                    })
                    .collect(),
            }
        })
        .collect();
    LocalFunctional::integrate(Density::from_monomials(free.fields(), monos).unwrap()).unwrap()
}

/// The fingerprint matrix rank of `fs` on `rows` samples per class, in `D = 8, 10` jointly, on the
/// SECOND prime with a salt of this test (an independent confirmation).
pub fn rank_on(
    model: &Model,
    fs: &[LocalFunctional],
    classes: &[Vec<String>],
    rows: usize,
) -> usize {
    let fp8 = Fingerprinter::new(model, PrimeField::second(), 8).unwrap();
    let fp10 = Fingerprinter::new(model, PrimeField::second(), 10).unwrap();
    let blocks: Vec<(Vec<String>, usize)> = classes.iter().map(|c| (c.clone(), rows)).collect();
    let mut red = Reducer::multi(&[&fp8, &fp10], &blocks, 0x4e47_f175).unwrap();
    fs.iter().map(|f| usize::from(red.offer(f).unwrap())).sum()
}

/// The fingerprint columns of `fs` in `D = dim` on the field `p` (samples of `classes`).
pub fn columns(
    model: &Model,
    p: &PrimeField,
    dim: usize,
    fs: &[LocalFunctional],
    classes: &[Vec<String>],
    rows: usize,
) -> Vec<Vec<u64>> {
    let fp = Fingerprinter::new(model, p.clone(), dim).unwrap();
    let mut cols = vec![Vec::new(); fs.len()];
    for c in classes {
        let s = fp.samples(c, rows, 0x4e47_0002).unwrap();
        for (k, f) in fs.iter().enumerate() {
            cols[k].extend(fp.functional(f, &s).unwrap());
        }
    }
    cols
}

/// `a == b` by value: equal fingerprints in `D = 4, 6, 8` on two primes AFTER the reconstruction's
/// (never the fields that produced a fitted value).
pub fn equal_by_value(
    model: &Model,
    a: &LocalFunctional,
    b: &LocalFunctional,
    classes: &[Vec<String>],
) -> bool {
    let fields = ZeroFields::after_reconstruction(8);
    fields.fields().iter().all(|p| {
        [4, 6, 8].into_iter().all(|d| {
            columns(model, p, d, std::slice::from_ref(a), classes, 6)
                == columns(model, p, d, std::slice::from_ref(b), classes, 6)
        })
    })
}

/// The first degree-0 candidate of `legs` that is self-adjoint with the identity word (its minus
/// piece is zero: the "self-adjoint zero-minus" case) and has a non-zero plus piece.
pub fn self_adjoint_candidate(model: &Model, legs: &[String]) -> Monomial {
    let identity = chain(Vec::new());
    let mut found = None;
    candidates(model, legs, 0, &[], &mut |mono| {
        let m = attach(model, true, &mono, &identity)?;
        let f = LocalFunctional::integrate(Density::from_monomials(model.fields(), [m])?)?;
        if f.is_zero() {
            return Ok(true);
        }
        let pair = hermitian_pair(model, &f)?;
        if pair[1].1.is_zero() && !pair[0].1.is_zero() {
            found = Some(mono);
            return Ok(false);
        }
        Ok(true)
    })
    .unwrap();
    found.expect("a self-adjoint candidate")
}

/// `i (J (x) AB - J (x) BA) / 2` and `(J (x) AB + J (x) BA) / 2` on a self-adjoint `J` of `legs`, with
/// `A = y_u y_u^dag`, `B = y_d y_d^dag`.
pub fn commutator_directions(model: &Model, legs: &[String]) -> (LocalFunctional, LocalFunctional) {
    let m = self_adjoint_candidate(model, legs);
    let ab = chain(word(&[
        ("y_u", false),
        ("y_u", true),
        ("y_d", false),
        ("y_d", true),
    ]));
    let ba = chain(word(&[
        ("y_d", false),
        ("y_d", true),
        ("y_u", false),
        ("y_u", true),
    ]));
    let on = |w: &Structure| {
        let x = attach(model, true, &m, w).unwrap();
        LocalFunctional::integrate(Density::from_monomials(model.fields(), [x]).unwrap()).unwrap()
    };
    let (fab, fba) = (on(&ab), on(&ba));
    let minus_ba = scale(model, &fba, &Atom::num(-1));
    let i_half = Atom::i() / Atom::num(2);
    let h = scale(model, &sum(&[&fab, &minus_ba]), &i_half);
    let s = scale(model, &sum(&[&fab, &fba]), &(Atom::num(1) / Atom::num(2)));
    (h, s)
}

// ------------------------------------------------------------------------------ fits

pub fn context(model: &Model, order: u32) -> OrderContext<'_> {
    OrderContext::new(model, order, Basis::default(), None, None).unwrap()
}

/// Per-key data `c[0, 1]` (amplitudes of order `order`).
pub fn pole_data(model: &Model, order: u32, v: &LocalFunctional) -> KeyData {
    let mut c = Atom::num(1);
    for _ in 1..order {
        c *= Atom::num(-1) * Atom::i();
    }
    let amp = scale(model, v, &c.expand());
    KeyData::new(
        order,
        [((0, 1), amp)].into(),
        BTreeMap::new(),
        true,
        BTreeMap::new(),
    )
    .unwrap()
}

/// The first support monomial of the element `name` with the given power of `N_g`, as an atom.
pub fn monomial(ctx: &OrderContext, f: &LocalFunctional, ng_power: i64) -> Atom {
    let (m, _) = ctx.space.multiplicity_axis().unwrap();
    let e = ctx
        .support(f)
        .unwrap()
        .into_iter()
        .find(|e| e[m] == ng_power)
        .expect("a monomial with that power of N_g");
    ctx.space
        .expression(&[(e, feynkit_renorm::params::GaussianRational::real(1.into()))].into())
}
