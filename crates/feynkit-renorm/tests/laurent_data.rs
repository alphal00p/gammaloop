//! Class data of a loop back-end through the readouts (`laurent_data`).
//!
//! The same local functionals (the oracle's frozen order data `C` and `X_1`
//! of the flavoured toy) are served twice: as `FunctionalData` and as Laurent
//! data of a back-end (`c[0, 1] = -V_C` on ghost-number-0 classes, `-V_{b_d
//! C}` on the others, `c[1, 1] = V_X`), read by the fits only through
//! `Readout::apply(lau.in_order(order), class rule)`. The fits
//! must be identical; a transcendental channel the order does not admit is
//! refused by name on the path of a fit; a relaxed normalisation is flagged;
//! off-grading data and complex scalar parameters are refused by name.

mod matching_support;

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::{
    brst::Brst,
    exact::PrimeField,
    fingerprint::{Fingerprinter, Samples},
    functional::LocalFunctional,
    laurent_data::{LaurentData, LaurentSource, ParametricLaurent, unported_parameters},
    matching::{
        Basis, ClassData, FunctionalData, MatchingError, OrderContext, ghost_number, match_singular,
    },
    params::{ParameterSpace, parametric_rows},
    readout::{Key, Laurent, Readout, ReadoutError},
    spec::Model,
    st_solve::{
        ClassCondition, Mode, Normalisation, StError, solve_restoring, standard_normalisation,
    },
};
use matching_support::*;

const TOY: &str = "golden/toy_flavour_order_data.json.gz";

fn toy() -> (Model, Basis) {
    let model = Model::builtin("toy_flavour").unwrap();
    let q = oracle_basis(&model, "bases/toy_flavour_counterterm_Q.json.gz");
    (model, q)
}

/// A back-end that serves local functionals as Laurent data (one loop):
/// `c[0, 1] = -V_pole`, `c[1, 1] = V_X`, plus optional extra channels
/// `(class, monomial, key)` with the value 1 on every sample.
struct LocalBackend<'a> {
    model: &'a Model,
    space: &'a ParameterSpace<'a>,
    pole0: Option<LocalFunctional>,
    pole1: Option<LocalFunctional>,
    breaking: Option<LocalFunctional>,
    extra: Vec<(Vec<String>, String, Key)>,
}

impl LocalBackend<'_> {
    fn rows(
        &self,
        f: &LocalFunctional,
        fp: &Fingerprinter,
        samples: &Samples,
    ) -> BTreeMap<Vec<i64>, Vec<u64>> {
        let m = parametric_rows(
            fp,
            self.space,
            std::slice::from_ref(f),
            std::slice::from_ref(samples),
        )
        .unwrap();
        m.terms().clone()
    }
}

impl LaurentSource for LocalBackend<'_> {
    fn has_key_text(&self) -> bool {
        false
    }

    fn classes(&self) -> Vec<Vec<String>> {
        let mut out = BTreeSet::new();
        for f in [&self.pole0, &self.pole1, &self.breaking]
            .into_iter()
            .flatten()
        {
            for mut c in f.leg_classes(self.model.fields()).unwrap() {
                c.sort();
                out.insert(c);
            }
        }
        out.into_iter().collect()
    }

    fn laurent(
        &self,
        class: &[String],
        fp: &Fingerprinter,
        names: &[String],
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        assert_eq!(names, self.space.names());
        let f = fp.field();
        let n = samples.n();
        let mut out = ParametricLaurent::zero(1, f.clone(), n);
        let g = ghost_number(self.model, class)?;
        let pole = if g == 0 { &self.pole0 } else { &self.pole1 };
        let mut add = |e: Vec<i64>, key: Key, v: Vec<u64>| {
            let lau = Laurent::new(1, f.clone(), n, BTreeMap::from([(key, v)]), false).unwrap();
            out.add_term(e, lau).unwrap();
        };
        if let Some(p) = pole {
            for (e, v) in self.rows(p, fp, samples) {
                add(e, (0, 1), v.iter().map(|x| f.neg(*x)).collect());
            }
        }
        if let Some(x) = &self.breaking {
            for (e, v) in self.rows(x, fp, samples) {
                add(e, (1, 1), v);
            }
        }
        let mut sorted = class.to_vec();
        sorted.sort();
        for (c, name, key) in &self.extra {
            if *c == sorted {
                let lau = Laurent::with_transcendental(
                    1,
                    f.clone(),
                    n,
                    BTreeMap::new(),
                    BTreeMap::from([(name.clone(), BTreeMap::from([(*key, vec![1; n])]))]),
                    false,
                )
                .unwrap();
                out.add_term(Vec::new(), lau).unwrap();
            }
        }
        Ok(out)
    }
}

fn backend<'a>(
    model: &'a Model,
    space: &'a ParameterSpace<'a>,
    c: Option<&LocalFunctional>,
    x: Option<&LocalFunctional>,
) -> LocalBackend<'a> {
    LocalBackend {
        model,
        space,
        pole0: c.cloned(),
        pole1: c.map(|c| bd(model, c)),
        breaking: x.cloned(),
        extra: Vec::new(),
    }
}

/// The singular fit and the restoring solve from Laurent
/// data through the readouts equal those from `FunctionalData` (coefficients,
/// constants, evanescent coefficients and closedness, closure rank; `r_alpha`,
/// conditions, existence conditions). A sign or a key of the pole readout
/// changed in `Readout::apply` changes the fit (the mutation of the pole sign
/// is caught here).
#[test]
#[ignore = "slow: over 60 s in a debug build (110 s, 71 s, 60 s timed out under load)"]
fn laurent_data_and_functional_data_give_identical_fits() {
    let (model, q) = toy();
    let s = crate_singular(&model, &q);
    let ctx = OrderContext::new(&model, 1, q, None, Some(s)).unwrap();
    let (c, x) = order_data(&model, TOY);
    let brst = Brst::new(&model);
    let fd = FunctionalData::one_loop(&brst, Some(c.clone()), Some(x.clone())).unwrap();
    let src = backend(&model, &ctx.space, Some(&c), Some(&x));
    let ld = LaurentData::new(&src, 1, &ctx.space).unwrap();
    assert_eq!(ld.order(), Some(1));

    // the readouts agree class by class on parametric rows and on values
    let field = PrimeField::standard();
    let fp = ctx
        .fingerprinter(&field, 6, feynkit_renorm::fingerprint::ISign::Plus)
        .unwrap();
    let mut seen = 0;
    for g in [0, 1] {
        for cls in ctx.classes(g).unwrap() {
            let smp = fp.samples(&cls, 3, 5).unwrap();
            for ro in [Readout::pole(1).unwrap(), Readout::finite()] {
                let a = fd.parametric(&ro, &cls, &fp, &ctx.space, &smp).unwrap();
                let b = ld.parametric(&ro, &cls, &fp, &ctx.space, &smp).unwrap();
                let pt = ctx.space.random_points(&field, 1, 9).remove(0);
                assert_eq!(a.at(&pt), b.at(&pt), "{ro} on {cls:?}");
                assert_eq!(
                    fd.values(&ro, &cls, &fp, &smp).unwrap(),
                    ld.values(&ro, &cls, &fp, &smp).unwrap(),
                    "{ro} values on {cls:?}"
                );
                if b.at(&pt).iter().any(|r| r[0] != 0) {
                    seen += 1;
                }
            }
        }
    }
    assert!(seen > 0, "no non-zero readout compared");

    let a = match_singular(&ctx, &fd, &[6], &[8, 10], 6).unwrap();
    let b = match_singular(&ctx, &ld, &[6], &[8, 10], 6).unwrap();
    assert!(a.coefficients.values().any(|p| !p.is_empty()));
    assert_eq!(a.coefficients, b.coefficients);
    assert_eq!(a.matrices(), b.matrices());
    assert_eq!(a.evanescent, b.evanescent);
    assert_eq!(a.closure_rank, b.closure_rank);
    assert_eq!(a.fit_rows, b.fit_rows);

    let ra = solve_restoring(&ctx, &fd, None, None, 6).unwrap();
    let rb = solve_restoring(&ctx, &ld, None, None, 6).unwrap();
    assert!(ra.coefficients.values().any(|p| !p.is_empty()));
    assert_eq!(ra.coefficients, rb.coefficients);
    assert_eq!(ra.conditions, rb.conditions);
    assert_eq!(ra.existence, rb.existence);
    assert!(ra.relaxed.is_empty() && rb.relaxed.is_empty());
    assert_eq!(rb.flag(), None);
}

/// Laurent data with the opposite sign of the pole (a back-end that carries
/// its own sign) give the opposite singular counterterm: the comparison of
/// the test above sees a sign.
#[test]
#[ignore = "slow: over 60 s in a debug build (110 s, 71 s, 60 s timed out under load)"]
fn a_sign_of_the_pole_data_changes_the_fit() {
    let (model, q) = toy();
    let s = crate_singular(&model, &q);
    let ctx = OrderContext::new(&model, 1, q, None, Some(s)).unwrap();
    let (c, _) = order_data(&model, TOY);
    let brst = Brst::new(&model);
    let fd = FunctionalData::one_loop(&brst, Some(c.clone()), None).unwrap();
    let neg = LocalFunctional::integrate(
        c.density()
            .scale(model.fields(), &symbolica::atom::Atom::num(-1))
            .unwrap(),
    )
    .unwrap();
    let src = backend(&model, &ctx.space, Some(&neg), None);
    let ld = LaurentData::new(&src, 1, &ctx.space).unwrap();
    let a = match_singular(&ctx, &fd, &[6], &[8, 10], 6).unwrap();
    let b = match_singular(&ctx, &ld, &[6], &[8, 10], 6).unwrap();
    assert_ne!(a.coefficients, b.coefficients);
}

fn assert_non_local(err: &MatchingError, monomial: &str, class: &[String]) {
    match err {
        MatchingError::Readout {
            source: ReadoutError::NonLocal { monomial: m, .. },
            classes,
            ..
        } => {
            assert_eq!(m, monomial, "{err}");
            assert!(classes.iter().any(|c| c == class), "{err}");
        }
        other => panic!("expected a refusal of {monomial} by name, got: {other}"),
    }
}

/// A transcendental channel that order 1 does not admit (`zeta3` in the pole,
/// `logM` in the breaking) is refused by name, with its class, on the path of
/// the fits (`match_singular`, `solve_restoring`); the same channel on a key
/// that the readout does not sum is not read (control).
#[test]
fn a_non_admitted_channel_is_refused_by_name_on_the_path_of_a_fit() {
    let (model, q) = toy();
    let s = crate_singular(&model, &q);
    let ctx = OrderContext::new(&model, 1, q, None, Some(s)).unwrap();
    let (c, x) = order_data(&model, TOY);
    let c0 = ctx.classes(0).unwrap()[0].clone();
    let mut c0s = c0.clone();
    c0s.sort();
    let c1 = ctx.classes(1).unwrap()[0].clone();
    let mut c1s = c1.clone();
    c1s.sort();

    // zeta3 on the pole key of a ghost-number-0 class: refused by the singular fit
    let mut src = backend(&model, &ctx.space, Some(&c), Some(&x));
    src.extra = vec![(c0s.clone(), "zeta3".into(), (0, 1))];
    let ld = LaurentData::new(&src, 1, &ctx.space).unwrap();
    let err = match_singular(&ctx, &ld, &[6], &[8, 10], 6).unwrap_err();
    assert_non_local(&err, "zeta3", &c0);

    // logM on the breaking key of a ghost-number-1 class: refused by the restoring solve
    let mut src = backend(&model, &ctx.space, Some(&c), Some(&x));
    src.extra = vec![(c1s.clone(), "logM".into(), (1, 1))];
    let ld = LaurentData::new(&src, 1, &ctx.space).unwrap();
    let err = match solve_restoring(&ctx, &ld, None, None, 6).unwrap_err() {
        StError::Matching(e) => e,
        other => panic!("expected a refusal by name, got: {other}"),
    };
    assert_non_local(&err, "logM", &c1);

    // control: the same channels on keys the readouts do not sum are not read
    let mut src = backend(&model, &ctx.space, Some(&c), Some(&x));
    src.extra = vec![
        (c0s.clone(), "zeta3".into(), (0, 2)),
        (c1s.clone(), "logM".into(), (2, 1)),
    ];
    let ld = LaurentData::new(&src, 1, &ctx.space).unwrap();
    let field = PrimeField::standard();
    for (cls, d) in [(&c0, 6), (&c1, 4)] {
        let fp = ctx
            .fingerprinter(&field, d, feynkit_renorm::fingerprint::ISign::Plus)
            .unwrap();
        let smp = fp.samples(cls, 2, 3).unwrap();
        for ro in [Readout::pole(1).unwrap(), Readout::finite()] {
            ld.values(&ro, cls, &fp, &smp).unwrap();
            ld.parametric(&ro, cls, &fp, &ctx.space, &smp).unwrap();
        }
    }
    // and order 3 admits zeta3 at the ghost-number-0 key (0, 1) (the provider does not refuse what THE class rule
    // admits)
    let mut src = backend(&model, &ctx.space, Some(&c), Some(&x));
    src.extra = vec![(c0s, "zeta3".into(), (0, 1))];
    let ld3 = LaurentData::new(&src, 3, &ctx.space).unwrap();
    let fp = ctx
        .fingerprinter(&field, 6, feynkit_renorm::fingerprint::ISign::Plus)
        .unwrap();
    let smp = fp.samples(&c0, 2, 3).unwrap();
    ld3.values(&Readout::pole(1).unwrap(), &c0, &fp, &smp)
        .unwrap();
    assert!(
        ld3.values(&Readout::pole(1).unwrap().on("zeta3"), &c0, &fp, &smp)
            .unwrap()
            .iter()
            .any(|v| *v != 0)
    );
}

/// Class sums with support outside the fitted classes
/// are refused by name; sums on the fitted classes pass.
#[test]
fn class_sums_outside_the_fitted_classes_are_refused() {
    let (model, q) = toy();
    let ctx = OrderContext::new(&model, 1, q, None, None).unwrap();
    let (c, x) = order_data(&model, TOY);
    let src = backend(&model, &ctx.space, Some(&c), Some(&x));
    let ld = LaurentData::new(&src, 1, &ctx.space).unwrap();
    ld.check_support(&ctx, 2).unwrap();

    // a back-end with data in a ghost-number-2 class (outside the fit layout)
    let mut fitted = BTreeSet::new();
    for g in [0, 1] {
        for mut k in ctx.classes(g).unwrap() {
            k.sort();
            fitted.insert(k);
        }
    }
    let outside: Vec<String> = ctx
        .classes(2)
        .unwrap()
        .into_iter()
        .map(|mut k| {
            k.sort();
            k
        })
        .find(|k| !fitted.contains(k) && k.first() != k.last())
        .expect("a ghost-number-2 class of two different fields");
    // the source's own leg order is not the sorted one, and like a forest run it refuses a class
    // asked in another order: check_support asks in the source's order (it asked
    // in sorted order and a forest class in the model's order was refused)
    let mut own = outside.clone();
    own.reverse();
    struct Outside<'a> {
        inner: LocalBackend<'a>,
        class: Vec<String>,
    }
    impl LaurentSource for Outside<'_> {
        fn has_key_text(&self) -> bool {
            false
        }

        fn classes(&self) -> Vec<Vec<String>> {
            let mut v = self.inner.classes();
            v.push(self.class.clone());
            v
        }
        fn laurent(
            &self,
            class: &[String],
            fp: &Fingerprinter,
            names: &[String],
            samples: &Samples,
        ) -> Result<ParametricLaurent, MatchingError> {
            let (mut s, mut mine) = (class.to_vec(), self.class.clone());
            s.sort();
            mine.sort();
            if s == mine && class != self.class.as_slice() {
                return Err(MatchingError::Layer(format!(
                    "class {class:?} asked in another leg order than the source's {:?}",
                    self.class
                )));
            }
            if class == self.class.as_slice() {
                let f = fp.field();
                let lau = Laurent::new(
                    1,
                    f.clone(),
                    samples.n(),
                    BTreeMap::from([((0, 1), vec![1; samples.n()])]),
                    false,
                )
                .unwrap();
                return Ok(
                    ParametricLaurent::new(1, f.clone(), samples.n(), [(Vec::new(), lau)]).unwrap(),
                );
            }
            self.inner.laurent(class, fp, names, samples)
        }
    }
    let o = Outside {
        inner: backend(&model, &ctx.space, Some(&c), Some(&x)),
        class: own.clone(),
    };
    let ld = LaurentData::new(&o, 1, &ctx.space).unwrap();
    let err = ld.check_support(&ctx, 2).unwrap_err();
    assert!(
        matches!(&err, MatchingError::Orphan { classes, .. } if classes == &vec![own.clone()]),
        "{err}"
    );
}

/// Parametric Laurent data interpolated from values at evaluation points equal
/// the data given by their terms; data off the support are refused.
#[test]
fn laurent_data_interpolated_from_evaluation_points() {
    let (model, q) = toy();
    let ctx = OrderContext::new(&model, 1, q, None, None).unwrap();
    let (c, x) = order_data(&model, TOY);
    let src = backend(&model, &ctx.space, Some(&c), Some(&x));
    let field = PrimeField::standard();
    let fp = ctx
        .fingerprinter(&field, 6, feynkit_renorm::fingerprint::ISign::Plus)
        .unwrap();
    let cls = ctx.classes(0).unwrap()[0].clone();
    let smp = fp.samples(&cls, 3, 1).unwrap();
    let names = ctx.space.names().to_vec();
    let direct = src.laurent(&cls, &fp, &names, &smp).unwrap();
    assert!(!direct.is_zero());
    let support: Vec<Vec<i64>> = direct
        .terms()
        .keys()
        .map(|e| {
            let mut e = e.clone();
            e.resize(ctx.space.len(), 0);
            e
        })
        .collect();
    let interpolated =
        ParametricLaurent::interpolate(|pt| direct.at(pt), &support, &ctx.space, &field, 17, 2)
            .unwrap();
    for pt in ctx.space.random_points(&field, 3, 99) {
        assert_eq!(interpolated.at(&pt).unwrap(), direct.at(&pt).unwrap());
    }
    // a support without one monomial of the data: refused, naming the channel and key
    let short: Vec<Vec<i64>> = support[1..].to_vec();
    let err = ParametricLaurent::interpolate(|pt| direct.at(pt), &short, &ctx.space, &field, 17, 2)
        .unwrap_err();
    assert!(err.to_string().contains("not polynomials"), "{err}");
}

fn all_classes_zero() -> ClassCondition {
    ClassCondition {
        name: "N0".into(),
        description: "no part in any class (inconsistent with a non-zero breaking)".into(),
        predicate: Box::new(|_, _| true),
    }
}

/// A normalisation condition that admits no solution (no
/// part of `DeltaS` in any class, with a non-zero breaking) is refused by name
/// without the fallback (`StError::NoSolution`) and relaxed with it: the
/// result is flagged (`relaxed`, `flag()`), the relaxed condition keeps the
/// equations that stay solvable and drops the others, the solution is
/// verified. The condition comes last, after (N1)-(N4) have fixed every closed
/// direction (placed first, its pivot equations would fix them and relax
/// (N2) and (N4) in turn).
#[test]
fn an_inconsistent_normalisation_is_refused_or_relaxed_and_flagged() {
    let (model, q) = toy();
    let ctx = OrderContext::new(&model, 1, q, None, None).unwrap();
    let (_, x) = order_data(&model, TOY);
    let brst = Brst::new(&model);
    let data = FunctionalData::one_loop(&brst, None, Some(x)).unwrap();
    let with = |fallback: bool| {
        let mut norm = standard_normalisation(&model, Mode::Full, fallback).unwrap();
        // last: every closed direction is fixed by (N1)-(N4) before it
        norm.conditions.push(Box::new(all_classes_zero()));
        Normalisation {
            conditions: norm.conditions,
            mode: Mode::Full,
            fallback,
        }
    };
    let err = solve_restoring(&ctx, &data, Some(&with(false)), None, 6).unwrap_err();
    assert!(
        matches!(&err, StError::NoSolution(e) if e.failing == "N0" && !e.test.exists()),
        "{err}"
    );

    let res = solve_restoring(&ctx, &data, Some(&with(true)), None, 6).unwrap();
    assert_eq!(res.relaxed, vec!["N0".to_owned()]);
    let n0 = res.conditions.last().unwrap();
    assert_eq!(n0.name, "N0");
    assert!(n0.relaxed && !n0.dropped.is_empty());
    assert_eq!(n0.applied.len() + n0.dropped.len(), n0.rows);
    assert_eq!(n0.fixed, 0);
    assert!(
        res.conditions
            .iter()
            .filter(|c| c.name != "N0")
            .all(|c| !c.relaxed)
    );
    let flag = res.flag().expect("a relaxed normalisation is flagged");
    assert!(flag.contains("RELAXED") && flag.contains("N0"), "{flag}");
    // the standard normalisation alone is not relaxed
    let std = solve_restoring(&ctx, &data, None, None, 6).unwrap();
    assert!(std.relaxed.is_empty() && std.flag().is_none());
}

/// Data off the loop grading (an evanescent operator
/// added to `C` without a coupling) are refused naming the element and its
/// class, not an output index.
#[test]
fn off_grading_data_are_refused_naming_the_element() {
    use symbolica::atom::Atom;
    let (model, q) = toy();
    let s = crate_singular(&model, &q);
    let extra = s.elements.iter().find(|e| e.evanescent).unwrap().clone();
    let ctx = OrderContext::new(&model, 1, q, None, Some(s)).unwrap();
    let (c, _) = order_data(&model, TOY);
    let d = Atom::var(feynkit_renorm::functional::heads().d);
    let hidden = extra
        .functional
        .density()
        .scale(model.fields(), &(d - Atom::num(4)))
        .unwrap();
    let c2 = LocalFunctional::integrate(c.density() + &hidden).unwrap();
    let brst = Brst::new(&model);
    let data = FunctionalData::one_loop(&brst, Some(c2), None).unwrap();
    let err = match_singular(&ctx, &data, &[6], &[8, 10], 6).unwrap_err();
    match &err {
        MatchingError::Grading {
            elements, classes, ..
        } => {
            assert!(!elements.iter().any(|e| e.starts_with("output ")), "{err}");
            assert!(classes.contains(&extra.classes[0]), "{err}");
        }
        other => panic!("expected a named grading refusal, got: {other}"),
    }
}

/// A complex scalar parameter in the potential is refused
/// by name before an order context is built.
#[test]
fn a_complex_scalar_parameter_is_refused_by_name() {
    let text = Model::builtin_text("sm_one_family")
        .unwrap()
        .replace("m2 = {}", "m2 = { real = false }");
    assert_ne!(text, Model::builtin_text("sm_one_family").unwrap());
    let m = Model::from_toml(&text).unwrap();
    let err = unported_parameters(&m).unwrap_err();
    assert!(
        matches!(&err, MatchingError::NotPorted(t) if t.contains("m2")),
        "{err}"
    );
    unported_parameters(&Model::builtin("sm_one_family").unwrap()).unwrap();
    unported_parameters(&Model::builtin("sm").unwrap()).unwrap();
}

/// Counts the back-end's evaluations (the cost of the fits on forest data: 96 % of the per-key fits
/// of the order-1 forest run went into evaluating the key text).
struct Counting<'a> {
    inner: &'a dyn LaurentSource,
    calls: std::cell::Cell<usize>,
}

impl LaurentSource for Counting<'_> {
    fn has_key_text(&self) -> bool {
        false
    }

    fn classes(&self) -> Vec<Vec<String>> {
        self.inner.classes()
    }

    fn laurent(
        &self,
        class: &[String],
        fp: &Fingerprinter,
        names: &[String],
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        self.calls.set(self.calls.get() + 1);
        self.inner.laurent(class, fp, names, samples)
    }
}

/// The class data of one class at one fingerprinter and one set of samples are evaluated by the
/// back-end ONCE, whatever readout asks for them (the per-key fits of one ghost number and their
/// verifications ask for the same data with keys (0, 1), (1, 1), (2, 1)). Any input that
/// changes the values (dimension, sign of i, field, seed, a constant, the samples) is evaluated
/// anew, and the values served from evaluated data equal a fresh evaluation. Time limit: 30 s
/// (`.config/nextest.toml`).
#[test]
fn class_data_are_evaluated_once_per_input_whatever_the_readout() {
    use feynkit_renorm::fingerprint::ISign;
    let (model, q) = toy();
    let ctx = OrderContext::new(&model, 1, q, None, None).unwrap();
    let (c, x) = order_data(&model, TOY);
    let inner = backend(&model, &ctx.space, Some(&c), Some(&x));
    let src = Counting {
        inner: &inner,
        calls: std::cell::Cell::new(0),
    };
    let data = LaurentData::new(&src, 1, &ctx.space).unwrap();
    let field = PrimeField::standard();
    let fp = ctx.fingerprinter(&field, 6, ISign::Plus).unwrap();
    let cls = ctx.classes(0).unwrap()[0].clone();
    let smp = fp.samples(&cls, 3, 1).unwrap();
    let readouts = [
        Readout::kf(0, 1).unwrap(),
        Readout::kf(1, 1).unwrap(),
        Readout::kf(2, 1).unwrap(),
        Readout::pole(1).unwrap(),
    ];
    let first: Vec<_> = readouts
        .iter()
        .map(|r| data.parametric(r, &cls, &fp, &ctx.space, &smp).unwrap())
        .collect();
    for r in &readouts {
        data.values(r, &cls, &fp, &smp).unwrap();
    }
    assert_eq!(src.calls.get(), 1, "one evaluation for 8 requests");
    assert_eq!(data.evaluation_counts(), (1, 7));
    // served values equal a fresh evaluation (a second LaurentData, nothing evaluated yet)
    let fresh = LaurentData::new(&inner, 1, &ctx.space).unwrap();
    for (r, m) in readouts.iter().zip(&first) {
        let again = data.parametric(r, &cls, &fp, &ctx.space, &smp).unwrap();
        let new = fresh.parametric(r, &cls, &fp, &ctx.space, &smp).unwrap();
        assert_eq!(again.terms(), new.terms(), "{r}");
        assert_eq!(m.terms(), new.terms(), "{r}");
    }
    assert_eq!(src.calls.get(), 1);
    // every input that changes the values is evaluated anew
    let other_samples = fp.samples(&cls, 3, 2).unwrap();
    let changed = [
        (*ctx.fingerprinter(&field, 8, ISign::Plus).unwrap())
            .with_seed(fp.seed())
            .unwrap(),
        (*ctx.fingerprinter(&field, 6, ISign::Minus).unwrap())
            .with_seed(fp.seed())
            .unwrap(),
        (*ctx
            .fingerprinter(&PrimeField::second(), 6, ISign::Plus)
            .unwrap())
        .with_seed(fp.seed())
        .unwrap(),
        fp.with_seed(fp.seed() + 1).unwrap(),
        fp.with_seed(fp.seed())
            .unwrap()
            .with_constant(symbolica::atom::Symbol::PI, 13),
    ];
    // a fingerprinter built anew with the same identity is served (no new evaluation)
    let rebuilt = fp.with_seed(fp.seed()).unwrap();
    data.parametric(&readouts[0], &cls, &rebuilt, &ctx.space, &smp)
        .unwrap();
    assert_eq!(src.calls.get(), 1, "same identity, another object");
    let mut expected = 1;
    for f in &changed {
        let s = f.samples(&cls, 3, 1).unwrap();
        data.parametric(&readouts[0], &cls, f, &ctx.space, &s)
            .unwrap();
        expected += 1;
        assert_eq!(src.calls.get(), expected, "{f:?}");
    }
    data.parametric(&readouts[0], &cls, &fp, &ctx.space, &other_samples)
        .unwrap();
    assert_eq!(src.calls.get(), expected + 1, "other samples");
    // another class at the same fingerprinter
    let cls2 = ctx.classes(0).unwrap()[1].clone();
    let s2 = fp.samples(&cls2, 3, 1).unwrap();
    data.parametric(&readouts[0], &cls2, &fp, &ctx.space, &s2)
        .unwrap();
    assert_eq!(src.calls.get(), expected + 2, "another class");
}
