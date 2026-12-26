//! Steps 6 to 10 on chiral QED at order 1 (the fixture of `tests/direct_closer.rs`, here so that the `#[cfg(test)]`
//! double of the certified prune can let the tree side through): from a ghost-zero element `F` with a non-zero, purely
//! evanescent `b_d` image and a b-exact `X = -b(c Q_k)`, with the tree side `T` of `deltaS^(1) = -F`, the DIRECT data
//! `c[0, 1] = F - [T]_(eps^-1)` and `c1[0, 0] = X - [T]_0` close: `deltaS^(1) = -F`, C2 holds per class, `X_1 = X`
//! (four-dimensional), D-4 holds per class. Every decision is the module's, certified, and released by the gate.
//! Plants: each refusal of steps 6 to 10 by name.

use std::collections::BTreeMap;
use std::io::Read as _;

use serde_json::Value;
use symbolica::atom::{Atom, AtomCore as _};
use symbolica::domains::rational::Rational;

use super::{
    Fits, c2, d4, fit_basis, fits, four_dim, hatted_part, pole_keys, rational_on, readouts, restoring_input_from,
    tree_side,
};
use crate::direct_closing::DirectClosingError as E;
use crate::tree_side::FunctionalChannels;
use crate::certificate::{self, ScopeGuard};
use crate::direct::{DirectCertificate, DataForm, DirectOptionLabel, ExternalSpace};
use crate::direct_closing::decide::{Decider, operand_digest, test_double};
use crate::functional::LocalFunctional;
use crate::matching::{Basis, OrderContext};
use crate::orders::{ClassSelection, FitOptions, KeyData};
use crate::params::GaussianRational;
use crate::spec::Model;
use crate::store::OrderStore;

pub(crate) fn chiral_qed() -> Model {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/orders/matching_chiral_qed.json.gz"),
    )
    .expect("fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice()).read_to_string(&mut text).expect("gzip");
    let doc: Value = serde_json::from_str(&text).expect("json");
    Model::from_toml(doc["model_toml"].as_str().expect("toml")).expect("chiral QED")
}

pub(crate) fn q_of(model: &Model, order: u32) -> Basis {
    let fp = crate::fingerprint::Fingerprinter::new(model, crate::exact::PrimeField::standard(), 4).unwrap();
    Basis::from_operator_basis(&crate::bases::counterterm_basis(model, &fp, order).unwrap())
}

pub(crate) fn ctx_of(model: &Model, order: u32) -> OrderContext<'_> {
    let fp = crate::fingerprint::Fingerprinter::new(model, crate::exact::PrimeField::standard(), 4).unwrap();
    let n = Basis::from_operator_basis(&crate::bases::breaking_basis(model, &fp, order).unwrap());
    OrderContext::new(model, order, q_of(model, order), Some(n), None).unwrap()
}

pub(crate) fn scale(model: &Model, f: &LocalFunctional, c: &Atom) -> LocalFunctional {
    LocalFunctional::integrate(f.density().scale(model.fields(), c).unwrap()).unwrap()
}

pub(crate) fn sum(parts: &[&LocalFunctional]) -> LocalFunctional {
    let mut d = crate::functional::Density::zero();
    for p in parts {
        d = &d + p.density();
    }
    LocalFunctional::integrate(d).unwrap()
}

pub(crate) fn neg(model: &Model, f: &LocalFunctional) -> LocalFunctional {
    scale(model, f, &Atom::num(-1))
}

pub(crate) fn equal_value(model: &Model, a: &LocalFunctional, b: &LocalFunctional) -> bool {
    let d = sum(&[a, &neg(model, b)]);
    d.is_zero() || crate::baction::certified_zero(model, &d).unwrap().agreed().expect("decided exactly")
}

pub(crate) fn unit(ctx: &OrderContext, f: &LocalFunctional, c: i64) -> LocalFunctional {
    let mono = ctx.support(f).unwrap()[0].clone();
    let k = ctx.space.expression(&[(mono, GaussianRational::real(Rational::from(c)))].into());
    scale(ctx.model, f, &k)
}

/// A unit-test FIXTURE is a non-closing entry: it runs in the not-carried scope, with the unit tests' producers'
/// fields bound to it (the fixture's inputs; a binary's `main` declares its own), so that its `bd_image` calls are
/// made and not carried.
pub(crate) fn fixture<R>(site: &'static str, f: impl FnOnce() -> R) -> R {
    let _bound = certificate::bind_producers(&[998_244_353, 1_000_000_007]);
    certificate::bd_prunes_not_carried(site, || -> Result<R, ()> { Ok(f()) }).expect("a fixture returns Ok")
}

/// A ghost-zero all-order element (times its first coupling monomial) whose `b_d` image is non-zero and purely
/// evanescent.
pub(crate) fn graded_ghost0(ctx: &OrderContext) -> LocalFunctional {
    let basis = crate::orders::all_order(ctx, 0).unwrap();
    basis
        .elements
        .iter()
        .find_map(|e| {
            ctx.support(&e.functional).unwrap().first()?;
            let f = unit(ctx, &e.functional, 1);
            let img = fixture("direct_closing/close/tests.rs:graded_ghost0", || ctx.brst.bd_image(&f)).unwrap();
            let four = LocalFunctional::integrate(img.density().four_dimensional_limit(ctx.model.fields()).unwrap()).unwrap();
            (!img.is_zero() && four.is_zero()).then_some(f)
        })
        .expect("a ghost-0 element with a purely evanescent b_d image")
}

/// `X = -c b(Q_k)`: the first counterterm element with a non-zero image (b-exact).
pub(crate) fn restorable(ctx: &OrderContext) -> LocalFunctional {
    let q = q_of(ctx.model, ctx.order);
    let (qe, img) = q
        .elements
        .iter()
        .filter(|qe| !ctx.support(&qe.functional).unwrap().is_empty())
        .map(|qe| (qe, ctx.image("b", &qe.name, &qe.functional).unwrap()))
        .find(|(_, img)| !img.is_zero())
        .expect("a counterterm element with a b image");
    let mono = ctx.support(&qe.functional).unwrap()[0].clone();
    let c = ctx.space.expression(&[(mono, GaussianRational::real(Rational::from(-1i64)))].into());
    scale(ctx.model, &img, &c)
}

pub(crate) fn direct() -> DataForm {
    DataForm::Direct {
        option: DirectOptionLabel::A,
        constant: DirectCertificate::Complete,
        space: Some(ExternalSpace::DDimensional),
    }
}

/// The stamp of ghost-number-zero direct data, `not_requested` (no constant), as the engine writes a ghost-zero record.
/// This binds the class rule a readout consults to the certificate's ghost number, so ghost-zero data stamped
/// `complete` are refused (`DetachedAdmission`) before any channel is read.
pub(crate) fn direct_ghost0() -> DataForm {
    DataForm::Direct {
        option: DirectOptionLabel::A,
        constant: DirectCertificate::NotRequested,
        space: Some(ExternalSpace::DDimensional),
    }
}

/// The fixture: the model, `F`, `X`, `[T]_(eps^-1)`, `[T]_0`.
pub(crate) struct Case {
    pub(crate) model: Model,
}

impl Case {
    pub(crate) fn new() -> Self {
        Self { model: chiral_qed() }
    }

    pub(crate) fn pieces(&self) -> (LocalFunctional, LocalFunctional, LocalFunctional, LocalFunctional) {
        let m = &self.model;
        let c1 = ctx_of(m, 1);
        let f = graded_ghost0(&c1);
        let empty = OrderStore::new(m.name(), 1).unwrap();
        let sing = BTreeMap::from([(1u32, neg(m, &f))]);
        let tree = fixture("direct_closing/close/tests.rs:Case::pieces", || {
            crate::tree_side::tree_series(m, &c1.brst, 1, &empty, Some(&sing), None, 0)
        })
        .unwrap();
        (f, restorable(&c1), tree.get(-1).unwrap(), tree.get(0).unwrap())
    }

    pub(crate) fn data(&self, keys: Vec<((i32, i32), LocalFunctional)>, named: Vec<((i32, i32), LocalFunctional)>) -> KeyData {
        Self::stamped(keys, named, direct())
    }

    /// [`Case::data`] stamped as ghost-zero data ([`direct_ghost0`]): pole keys only (no constant under
    /// `not_requested`).
    pub(crate) fn data_ghost0(
        &self,
        keys: Vec<((i32, i32), LocalFunctional)>,
        named: Vec<((i32, i32), LocalFunctional)>,
    ) -> KeyData {
        Self::stamped(keys, named, direct_ghost0())
    }

    fn stamped(
        keys: Vec<((i32, i32), LocalFunctional)>,
        named: Vec<((i32, i32), LocalFunctional)>,
        form: DataForm,
    ) -> KeyData {
        let mut transcendental = BTreeMap::new();
        if !named.is_empty() {
            transcendental.insert("zeta3".to_owned(), named.into_iter().collect());
        }
        KeyData::new_stamped(1, keys.into_iter().collect(), transcendental, false, BTreeMap::new(), form).unwrap()
    }
}

pub(crate) fn hold() -> (std::sync::MutexGuard<'static, ()>, ScopeGuard) {
    let lock = crate::direct_closing::serial();
    certificate::take();
    certificate::set_producer_fields(&[998_244_353, 1_000_000_007]);
    (lock, ScopeGuard::hold())
}

/// Step 6: the module's basis-taking fit on the all-order elements IS `fit_keys` (the same columns and coefficients,
/// per key and ghost number); `fit_basis` takes the barred selection only on physical-only ghost-one data.
#[test]
fn the_fit_on_the_all_order_columns_is_fit_keys_and_the_barred_selection_is_ghost_one_physical_only() {
    let case = Case::new();
    let m = &case.model;
    let ctx = ctx_of(m, 1);
    let (f, x, tm1, t0) = case.pieces();
    let d = case.data(vec![((0, 1), sum(&[&f, &neg(m, &tm1)])), ((0, 0), sum(&[&x, &neg(m, &t0)]))], vec![]);
    let all = ClassSelection::Enumeration;
    let opts = FitOptions::default();
    for (g, keys) in [(0, vec![(0u32, 1u32)]), (1, vec![(0, 1), (0, 0)])] {
        let a = crate::tree_side::fit_keys(&ctx, &d, g, &keys, &all, &opts).unwrap();
        let els = crate::orders::elements(&crate::orders::all_order(&ctx, g).unwrap());
        let b = crate::tree_side::fit_keys_with_basis(&ctx, &d, g, &keys, &all, els, &opts).unwrap();
        assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>());
        for (k, ma) in &a {
            let mb = &b[k];
            let names = |m: &crate::orders::LocalMatch| m.elements.iter().map(|e| e.name.clone()).collect::<Vec<_>>();
            assert_eq!(names(ma), names(mb), "ghost {g}, key {k:?}: the columns");
            // typed (no comparison of `Debug` text)
            assert_eq!(ma.channels, mb.channels, "ghost {g}, key {k:?}");
        }
    }
    let full = |g| crate::orders::elements(&crate::orders::all_order(&ctx, g).unwrap()).len();
    assert_eq!(fit_basis(&ctx, 0, ExternalSpace::FourDimensional).unwrap().len(), full(0), "ghost zero in full");
    assert_eq!(fit_basis(&ctx, 1, ExternalSpace::DDimensional).unwrap().len(), full(1));
    let barred = fit_basis(&ctx, 1, ExternalSpace::FourDimensional).unwrap();
    assert!(barred.iter().all(|e| !e.evanescent), "no hatted column on physical-only ghost-one data");
    assert!(barred.len() < full(1), "the ghost-one basis has hatted columns to leave out");
}

/// The closing fixture on four-dimensional external legs (the hatted part of the ghost-one data projected away): the
/// ghost-one fits with the hatted elements NOT BUILT are the fits on the full basis with its hatted elements dropped, in
/// every field of the match (the closing before this change), and so is the restoring input; the report says which forms
/// were built and, for the hatted ones, that they were not, why, and how many they are. A column left out on which the
/// data have a component, and a hatted component in the data, are refused by the fit, never read as zero.
#[test]
fn on_four_dimensional_legs_the_hatted_elements_are_not_built_and_the_fits_are_the_same() {
    let _d = test_double::guard();
    let case = Case::new();
    let m = &case.model;
    let ctx = ctx_of(m, 1);
    let (f, x, tm1, t0) = case.pieces();
    let four = |g: &LocalFunctional| four_dim(&ctx, g, "the fixture on four-dimensional legs").unwrap();
    let form = DataForm::Direct {
        option: DirectOptionLabel::A,
        constant: DirectCertificate::Complete,
        space: Some(ExternalSpace::FourDimensional),
    };
    let (pole, constant) = (sum(&[&f, &neg(m, &four(&tm1))]), sum(&[&x, &neg(m, &four(&t0))]));
    let d = Case::stamped(vec![((0, 1), pole.clone()), ((0, 0), constant.clone())], vec![], form);
    let (all, opts, space) = (ClassSelection::Enumeration, FitOptions::default(), ExternalSpace::FourDimensional);
    let (_lock, _scope) = hold();
    let full = crate::orders::all_order(&ctx, 1).unwrap();
    let mut old_columns = crate::orders::elements(&full);
    old_columns.retain(|e| !e.evanescent);
    let keys = super::ghost_one_keys(1);
    let old = crate::tree_side::fit_keys_with_basis(&ctx, &d, 1, &keys, &all, old_columns.clone(), &opts).unwrap();
    let new = fits(&ctx, &d, space, &opts).unwrap();
    assert_eq!(old.keys().collect::<Vec<_>>(), new.g1.keys().collect::<Vec<_>>());
    let element = |e: &crate::matching::Element| {
        let text = e.functional.density().expression().to_canonical_string();
        (e.name.clone(), text, e.classes.clone(), e.degree, e.evanescent, e.flavour.clone())
    };
    for (k, a) in &old {
        // exhaustive: a field added to the match and not named here does not compile
        let crate::orders::LocalMatch { readouts, elements, channels, classes, dimensions, subset } = a;
        let b = &new.g1[k];
        assert_eq!((readouts, channels, classes), (&b.readouts, &b.channels, &b.classes), "key {k:?}");
        assert_eq!((dimensions, subset), (&b.dimensions, &b.subset), "key {k:?}");
        assert!(elements.iter().map(element).eq(b.elements.iter().map(element)), "key {k:?}: the columns");
    }
    // the restoring input of both
    let mut before = Fits { g0: new.g0.clone(), g1: old, report: Value::Null, selections: [all.clone(), all.clone()] };
    let input = |fitted: &Fits| {
        let ro = readouts(&ctx, fitted, form).unwrap();
        let mut dec = Decider::new(m, "direct_closing/step/test");
        let lower = OrderStore::new(m.name(), 1).unwrap();
        let tree = tree_side(&ctx, &mut dec, &lower, &ro.singular, None, 0, "the tree side").unwrap();
        assert_eq!(c2(&ctx, &mut dec, &ro.c1, &tree, space).unwrap()["check"], "C2 direct (P_ext form)");
        restoring_input_from(&ctx, &ro.c1, &tree).unwrap().report().to_string()
    };
    let (a, b) = (input(&before), input(&new));
    assert_eq!(a, b, "the restoring input's record");
    // the report: the old one, and the forms
    let hatted = full.elements.iter().filter(|e| e.form == 'e').count();
    assert!(hatted > 0);
    let forms = new.report["ghost1"]["forms"].clone();
    assert_eq!(forms["barred"], serde_json::json!({"status": "built", "elements": old_columns.len()}));
    assert_eq!((&forms["hatted"]["status"], &forms["hatted"]["elements_by_count"]), (&Value::from("not built"), &Value::from(hatted)));
    let reason = forms["hatted"]["reason"].as_str().unwrap();
    assert!(reason.contains("four-dimensional") && reason.contains("no statement that one vanishes"), "{reason}");
    assert_eq!(new.report["ghost0"]["forms"]["hatted"]["status"], "built");
    assert_eq!(new.report["ghost1"]["columns"], old_columns.len());
    // a basis with an element left out does not reach a fit
    let mut short = crate::orders::all_order_forms(&ctx, 1, crate::bases::BasisForms::Barred).unwrap();
    super::forms_record(&short).unwrap();
    short.elements.pop();
    let e = super::forms_record(&short).unwrap_err().to_string();
    assert!(e.contains("exact count of structures"), "{e}");
    // nor does the fit read a component on a missing column as zero
    let carried = before.g1.remove(&(0, 0)).unwrap();
    let name = carried.coefficients().iter().find(|(_, c)| c.values().any(|v| !v.is_zero())).expect("X is not zero").0.clone();
    let mut without = old_columns.clone();
    without.retain(|e| e.name != name);
    assert_eq!(without.len() + 1, old_columns.len());
    let refused = |r: Result<BTreeMap<crate::remainders::ClassKey, crate::orders::LocalMatch>, _>, what: &str| match r {
        Ok(_) => panic!("{what}: the fit read it as zero"),
        Err(e) => eprintln!("{what}: {e}"),
    };
    refused(
        crate::tree_side::fit_keys_with_basis(&ctx, &d, 1, &[(0, 0)], &all, without, &opts),
        "a barred column with a component left out",
    );
    let hat = full.elements.iter().find(|e| e.form == 'e' && !ctx.support(&e.functional).unwrap().is_empty()).unwrap();
    let hat = unit(&ctx, &hat.functional, 1);
    let planted = Case::stamped(vec![((0, 1), pole), ((0, 0), sum(&[&constant, &hat]))], vec![], form);
    refused(
        crate::tree_side::fit_keys_with_basis(&ctx, &planted, 1, &[(0, 0)], &all, old_columns, &opts),
        "a hatted component in the data",
    );
    certificate::take();
}

/// Steps 6 to 10 pass on the closing fixture: every decision is the module's (C2, D-4, the hatted part), certified,
/// and the records verify against the obligations as invariants; `X_1 = X`, built once, with its digests.
#[test]
fn steps_6_to_10_close_the_fixture_with_certified_decisions() {
    let _d = test_double::guard();
    let case = Case::new();
    let m = &case.model;
    let (f, x, tm1, t0) = case.pieces();
    let d = case.data(vec![((0, 1), sum(&[&f, &neg(m, &tm1)])), ((0, 0), sum(&[&x, &neg(m, &t0)]))], vec![]);
    let (_lock, _scope) = hold();
    let ctx = ctx_of(m, 1);
    let fitted = fits(&ctx, &d, ExternalSpace::DDimensional, &FitOptions::default()).expect("step 6");
    let ro = readouts(&ctx, &fitted, direct()).expect("step 7");
    assert!(equal_value(m, &ro.singular[&1], &neg(m, &f)), "deltaS^(1) = -F");
    let lower = OrderStore::new(m.name(), 1).unwrap();
    let mut dec = Decider::new(m, "direct_closing/step/test");
    let tree = tree_side(&ctx, &mut dec, &lower, &ro.singular, None, 0, "the test's tree side").expect("step 8");
    // Step 8's certified prunes, by value, in the step's ONE list, bound "fields" to the declared producers
    assert!(!dec.prunes.entries().is_empty(), "step 8's certified prunes");
    assert!(dec.prunes.evidence().iter().all(|e| e.invocation.producer_fields == [998_244_353, 1_000_000_007]));
    let r2 = c2(&ctx, &mut dec, &ro.c1, &tree, ExternalSpace::DDimensional).expect("C2");
    assert_eq!(r2["check"], "C2 direct");
    let input = restoring_input_from(&ctx, &ro.c1, &tree).expect("step 9");
    assert!(equal_value(m, &input.x, &x), "X_1 = X");
    assert_eq!(input.digest, operand_digest(&input.x));
    assert!(!input.per_class.is_empty());
    hatted_part(&ctx, &mut dec, &input.calx).expect("no hatted part");
    let r4 = d4(&ctx, &mut dec, &input).expect("D-4");
    assert_eq!(r4["check"], "D-4");
    let stages: Vec<&str> = dec.ledger.obligations().iter().map(|o| o.stage.as_str()).collect();
    assert!(stages.contains(&"C2"), "{stages:?}");
    // the gate: no Prune record in the sink (the prunes came by value), every record verifies as an invariant
    let rest = crate::direct_closing::gate::drain().expect("drained");
    let replay = |c: &certificate::Certificate| dec.ledger.operand(&c.identity).cloned();
    let r = certificate::verify(dec.ledger.obligations(), &[], &rest, &[998_244_353, 1_000_000_007], &replay, true).expect("released");
    assert_eq!(r.obligations, dec.ledger.obligations().len());
}

/// The refusals of steps 6 to 10 by name.
#[test]
fn steps_6_to_10_refuse_by_name() {
    let _d = test_double::guard();
    let case = Case::new();
    let m = &case.model;
    let (f, x, tm1, t0) = case.pieces();
    let pole = sum(&[&f, &neg(m, &tm1)]);
    let loop_part = sum(&[&x, &neg(m, &t0)]);
    let (_lock, _scope) = hold();
    let ctx = ctx_of(m, 1);
    let opts = FitOptions::default();
    let good = case.data(vec![((0, 1), pole.clone()), ((0, 0), loop_part.clone())], vec![]);
    let fitted = fits(&ctx, &good, ExternalSpace::DDimensional, &opts).unwrap();
    // step 7: a pole key or the constant without a fit
    let without = |g: usize, k: (u32, u32)| {
        let mut f2 = Fits { g0: fitted.g0.clone(), g1: fitted.g1.clone(), report: Value::Null, selections: [crate::orders::ClassSelection::Enumeration, crate::orders::ClassSelection::Enumeration] };
        if g == 0 { f2.g0.remove(&k) } else { f2.g1.remove(&k) };
        readouts(&ctx, &f2, direct()).err().expect("refused").name()
    };
    assert_eq!(without(0, (0, 1)), "MissingPoleFit");
    assert_eq!(without(1, (0, 1)), "MissingPoleFit");
    assert_eq!(without(1, (0, 0)), "ConstantNotFitted");
    // step 6 below order 3: a named constant (zeta3) in the data is refused by the fit itself (the data's admitted
    // constants at orders 1 and 2 are none), before any readout. The data are those of the ghost-zero fit that
    // reads them first, stamped `not_requested` as the engine stamps a ghost-zero record (data stamped `complete`
    // are now refused there as `DetachedAdmission`, before their channels are read)
    let named = case.data_ghost0(vec![((0, 1), pole.clone())], vec![((0, 1), f.clone())]);
    let e = fits(&ctx, &named, ExternalSpace::DDimensional, &opts).err().expect("refused by the fit");
    assert!(e.to_string().contains("zeta3"), "{e}");
    // step 7: a named channel (zeta3) planted in the fitted channels of a pole key or the constant: below order 3 the
    // glue (`tree_side::channels`) itself refuses it, naming the channel (the channels admitted at orders 1 and 2 are
    // the rational one only), before the readout
    let named = |g: usize, k: (u32, u32)| {
        let mut f2 = Fits { g0: fitted.g0.clone(), g1: fitted.g1.clone(), report: Value::Null, selections: [crate::orders::ClassSelection::Enumeration, crate::orders::ClassSelection::Enumeration] };
        let m = if g == 0 { f2.g0.get_mut(&k) } else { f2.g1.get_mut(&k) }.expect("a fitted key");
        let rational = m.channels["1"].clone();
        m.channels.insert("zeta3".to_owned(), rational);
        readouts(&ctx, &f2, direct()).err().expect("refused")
    };
    for (g, k) in [(0, (0, 1)), (1, (0, 1)), (1, (0, 0))] {
        let e = named(g, k);
        assert_eq!(e.name(), "Layer", "{g} {k:?}: {e}");
        assert!(e.to_string().contains("\"zeta3\" is not admitted at order 1"), "{g} {k:?}: {e}");
    }
    // From order 3 on the glue admits zeta3 and step 7's own mapping decides it under THE class rule; step 0 refuses
    // order >= 3 on this tree, so the mapping is driven with step 7's arguments. Order 3, direct: an ADMITTED channel
    // (ghost 0 at (0, 1), ghost 1 at (0, 0)) is `ConstantChannelClosingOwed`; ghost 1 at (0, 1) and ghost 0 at (0, 2)
    // are `NamedConstantInPole`; order 2, any: `NamedConstantInPole` / `NamedConstantInConstant` (a zero named channel
    // is no constant: the rational channel is read)
    let chans = |k: (u32, u32), named: &LocalFunctional| -> FunctionalChannels {
        let mut c = FunctionalChannels::new();
        c.entry("1".to_owned()).or_default().insert(k, f.clone());
        c.entry("zeta3".to_owned()).or_default().insert(k, named.clone());
        c
    };
    let adm = |order: u32, ghost: crate::constants::Ghost| crate::constants::ClassAdmission {
        order,
        scheme: crate::constants::Scheme::Direct,
        ghost,
    };
    let (g0, g1) = (crate::constants::Ghost::Zero, crate::constants::Ghost::One);
    let e = rational_on(&chans((0, 1), &f), &pole_keys(3), "order 3, ghost 0, a pole key", &adm(3, g0), E::NamedConstantInPole)
        .unwrap_err();
    assert_eq!(e.name(), "ConstantChannelClosingOwed", "{e}");
    assert!(e.to_string().contains("(0, 1)") && e.to_string().contains("is not built"), "{e}");
    let e = rational_on(&chans((0, 0), &f), &[(0, 0)], "order 3, the constant", &adm(3, g1), E::NamedConstantInConstant)
        .unwrap_err();
    assert_eq!(e.name(), "ConstantChannelClosingOwed", "{e}");
    for (k, g) in [((0, 1), g1), ((0, 2), g0)] {
        let e = rational_on(&chans(k, &f), &pole_keys(3), "order 3, a pole key", &adm(3, g), E::NamedConstantInPole)
            .unwrap_err();
        assert_eq!(e.name(), "NamedConstantInPole", "{k:?} {g}: {e}");
    }
    for g in [g0, g1] {
        let e = rational_on(&chans((0, 1), &f), &pole_keys(2), "order 2, a pole key", &adm(2, g), E::NamedConstantInPole)
            .unwrap_err();
        assert_eq!(e.name(), "NamedConstantInPole", "{g}: {e}");
        let e = rational_on(&chans((0, 0), &f), &[(0, 0)], "order 2, the constant", &adm(2, g), E::NamedConstantInConstant)
            .unwrap_err();
        assert_eq!(e.name(), "NamedConstantInConstant", "{g}: {e}");
    }
    let zero = LocalFunctional::default();
    let read =
        rational_on(&chans((0, 0), &zero), &[(0, 0)], "order 3, the constant", &adm(3, g1), E::NamedConstantInConstant)
            .expect("a zero named channel");
    assert_eq!(read.len(), 1);
    // step 8: the tree side reaches Brst::bd_image; outside every collector and not-carried scope the fail-closed
    // bd_image refuses BdPrunesNotCollected (asserted through the Display and constant); the step's own tree side runs
    // inside its collector
    let ro = readouts(&ctx, &fitted, direct()).unwrap();
    let lower = OrderStore::new(m.name(), 1).unwrap();
    let e = crate::tree_side::tree_series(ctx.model, &ctx.brst, ctx.order, &lower, Some(&ro.singular), None, 0)
        .err()
        .expect("no scope on this thread");
    assert!(e.to_string().contains(crate::certificate::BD_PRUNES_NOT_COLLECTED), "{e}");
    let mut d8 = Decider::new(m, "direct_closing/step/test");
    let tree = tree_side(&ctx, &mut d8, &lower, &ro.singular, None, 0, "the tree side").unwrap();
    // step 8: a ghost-one residual in the pole key (x itself) fails C2 at j = 1
    let planted = case.data(vec![((0, 1), sum(&[&pole, &x])), ((0, 0), loop_part.clone())], vec![]);
    let rp = readouts(&ctx, &fits(&ctx, &planted, ExternalSpace::DDimensional, &opts).unwrap(), direct()).unwrap();
    let mut dec = Decider::new(m, "direct_closing/step/test");
    let e = c2(&ctx, &mut dec, &rp.c1, &tree, ExternalSpace::DDimensional).unwrap_err();
    assert_eq!(e.name(), "PoleIdentityFails");
    assert!(e.to_string().contains("j = 1"), "{e}");
    // step 9: no constant
    let mut c1 = ro.c1.clone();
    c1.remove(&(0, 0));
    assert_eq!(restoring_input_from(&ctx, &c1, &tree).unwrap_err().name(), "ConstantNotFitted");
    // step 9: a hatted part in calX (an evanescent ghost-one column added to the constant)
    let hat = crate::orders::elements(&crate::orders::all_order(&ctx, 1).unwrap())
        .into_iter()
        .find(|e| e.evanescent && !ctx.support(&e.functional).unwrap().is_empty())
        .expect("an evanescent ghost-one element");
    let hat = unit(&ctx, &hat.functional, 1);
    let e = hatted_part(&ctx, &mut dec, &sum(&[&ro.c1[&(0, 0)], &hat])).unwrap_err();
    assert_eq!(e.name(), "HattedPartInConstant");
    // step 10: a four-dimensional ghost-one breaking that is not b-closed
    let open = crate::orders::elements(&crate::orders::all_order(&ctx, 1).unwrap())
        .into_iter()
        .filter(|e| !e.evanescent && !ctx.support(&e.functional).unwrap().is_empty())
        .map(|e| unit(&ctx, &e.functional, 1))
        .find(|g| {
            let img = crate::order_loop::wess_zumino_image(&ctx, g).unwrap();
            !img.is_zero() && !crate::baction::certified_zero(m, &img).unwrap().agreed().expect("decided")
        })
        .expect("a ghost-one element that is not b-closed");
    let mut c1 = ro.c1.clone();
    c1.insert((0, 0), sum(&[&ro.c1[&(0, 0)], &open]));
    let input = restoring_input_from(&ctx, &c1, &tree).unwrap();
    let e = d4(&ctx, &mut dec, &input).unwrap_err();
    assert_eq!(e.name(), "D4Fails");
    certificate::take();
}
