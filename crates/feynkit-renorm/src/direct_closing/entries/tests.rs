//! C5 and C10 (c) on every entry, on chiral QED at order 1: an all-order ghost-zero element with a gauge-source leg (it
//! carries its antighost images by construction) stored as `deltaS1` and as `a1` passes C10 (c) with the verdict of
//! `antighost::RemainderImages::check_ordinary`; its antighost part removed, C10 (c) refuses `CountertermAghClass`
//! (`deltaS1`) and `SourceAghClass` (`a1`), again with `check_ordinary`'s verdict. A `zeta3` at order 1 is refused by
//! the store itself and by C5's unit channels; at order 3 it is admitted and named.

use symbolica::atom::Atom;

use super::{c10c, c5};
use crate::antighost::RemainderImages;
use crate::direct_closing::close::tests::{chiral_qed, ctx_of, hold, scale, unit};
use crate::direct_closing::decide::Decider;
use crate::functional::LocalFunctional;
use crate::store::{OrderStore, Role, StoreEntry};

/// An all-order ghost-zero element (times its first coupling monomial) with a gauge-source leg and an antighost class.
fn with_images(ctx: &crate::matching::OrderContext) -> LocalFunctional {
    let m = ctx.model;
    let sources = crate::antighost::gauge_sources(m);
    let fields = m.fields();
    crate::orders::elements(&crate::orders::all_order(ctx, 0).unwrap())
        .into_iter()
        .filter(|e| !ctx.support(&e.functional).unwrap().is_empty())
        .filter(|e| e.classes.iter().any(|c| c.iter().any(|x| sources.contains(x))))
        .map(|e| unit(ctx, &e.functional, 1))
        .find(|f| {
            f.leg_classes(fields).unwrap().iter().any(|c| {
                let v: Vec<&str> = c.iter().map(String::as_str).collect();
                crate::antighost::excluded(fields, &v)
            })
        })
        .expect("a ghost-zero element with a gauge-source leg and its antighost image")
}

fn store_of(m: &crate::spec::Model, name: &str, role: Role, key: (u32, i32), f: &LocalFunctional) -> OrderStore {
    let stored = crate::tree_side::with_loop_factor(m, f, 1).unwrap();
    let mut s = OrderStore::new(m.name(), 2).unwrap();
    s.add(StoreEntry::new(name, 1, role, [(key, stored)], "entries unit fixture").unwrap()).unwrap();
    s
}

fn ordinary(m: &crate::spec::Model, s: &OrderStore) -> bool {
    RemainderImages::default().check_ordinary(m, &s.entries()[0]).is_ok()
}

#[test]
fn c10c_is_the_image_rule_with_check_ordinarys_verdict_on_every_entry() {
    let m = chiral_qed();
    let (_lock, _scope) = hold();
    let ctx = ctx_of(&m, 1);
    let f = with_images(&ctx);
    let fields = m.fields();
    let without = crate::antighost::restrict(fields, &f, |c| !crate::antighost::excluded(fields, c)).unwrap();
    assert_ne!(f, without, "the fixture has an antighost part");
    for (name, role, key, refusal) in [
        ("deltaS1", Role::CtSingular, (0u32, -1i32), "CountertermAghClass"),
        ("a1", Role::Breaking, (0, 0), "SourceAghClass"),
    ] {
        let good = store_of(&m, name, role, key, &f);
        let mut dec = Decider::new(&m, "direct_closing/step/test");
        let r = c10c(&m, &mut dec, &good).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(r["slots_touching_agh_auxiliary_or_gauge_source"], 1, "{r}");
        assert!(ordinary(&m, &good), "{name}: check_ordinary agrees");
        assert!(dec.ledger.obligations().iter().all(|o| o.stage == "agh_image"));
        let bad = store_of(&m, name, role, key, &without);
        let e = c10c(&m, &mut dec, &bad).unwrap_err();
        assert_eq!(e.name(), refusal, "{e}");
        assert!(e.to_string().contains(name), "{e}");
        assert!(!ordinary(&m, &bad), "{name}: check_ordinary refuses too");
    }
    crate::certificate::take();
}

#[test]
fn c5_refuses_a_named_constant_not_admitted_at_the_order() {
    let m = chiral_qed();
    let (_lock, _scope) = hold();
    let ctx = ctx_of(&m, 1);
    let f = with_images(&ctx);
    let zeta = symbolica::symbol!("feynkit_renorm::zeta3");
    let with_zeta = scale(&m, &f, &(Atom::num(1) + Atom::var(zeta)));
    let ok = store_of(&m, "DeltaS1", Role::CtFinite, (0, 0), &f);
    let r = c5(&m, &ok).expect("C5 on a store without a named constant");
    assert_eq!(r["entries"]["DeltaS1"]["slots"], 1, "{r}");
    // The store refuses zeta3 below loop order 3 on construction, so no checked store carries it to C5; C5's own
    // refusal (by identity) is read on the unit channels of the same slot
    let stored1 = crate::tree_side::with_loop_factor(&m, &with_zeta, 1).unwrap();
    let e = StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), stored1.clone())], "entries unit fixture")
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("DeltaS1") && e.contains("the constant zeta3 (odd_zeta) is admitted from loop order 3; the data are of order 1"),
        "{e}"
    );
    let slot = (Role::CtFinite, crate::store::Bookkeeping::Common, (0, 0));
    let e = crate::tree_side::unit_channels_typed(&m, &stored1, 1, slot, "C5: DeltaS1 at (0, 0)").unwrap_err();
    assert!(matches!(&e, crate::tree_side::UnitChannelsRefusal::NotAdmitted(b) if b.to_string().contains("DeltaS1")), "{e:?}");
    // at order 3 zeta3 is admitted, and named
    let stored = crate::tree_side::with_loop_factor(&m, &with_zeta, 3).unwrap();
    let mut s3 = OrderStore::new(m.name(), 3).unwrap();
    s3.add(StoreEntry::new("DeltaS3", 3, Role::CtFinite, [((0, 0), stored)], "entries unit fixture").unwrap()).unwrap();
    let r = c5(&m, &s3).expect("zeta3 at order 3");
    assert_eq!(r["entries"]["DeltaS3"]["named_constants"], serde_json::json!(["zeta3"]), "{r}");
    // The layer's own refusal stays `Layer`, never `NonAdmittedConstant` (once every refusal of
    // unit_channels was NonAdmittedConstant): a slot stored WITHOUT its loop factor leaves a power of pi when
    // the factor is stripped
    let mut raw = OrderStore::new(m.name(), 2).unwrap();
    raw.add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f.clone())], "entries unit fixture").unwrap()).unwrap();
    let e = c5(&m, &raw).unwrap_err();
    assert_eq!(e.name(), "Layer", "{e}");
    assert!(e.to_string().contains("C5: DeltaS1") && e.to_string().contains("pi"), "{e}");
    crate::certificate::take();
}

#[test]
fn c10c_refuses_a_foreign_agh_term_and_an_auxiliary_leg_class() {
    // An antighost part that is NOT the image of the slot's other classes, and a class with an auxiliary leg, are
    // refused by C10 (c) (and by check_ordinary)
    let m = chiral_qed();
    let (_lock, _scope) = hold();
    let ctx = ctx_of(&m, 1);
    let fields = m.fields();
    let f = with_images(&ctx);
    // a foreign agh term: the slot's agh part twice (its image once, a foreign copy beside it)
    let agh = crate::antighost::restrict(fields, &f, |c| {
        c.iter().any(|x| fields.get(x).is_some_and(|i| i.kind == crate::fields::FieldKind::Antighost))
    })
    .unwrap();
    assert!(!agh.is_zero(), "the fixture has an antighost part");
    let foreign = LocalFunctional::integrate(f.density() + agh.density()).unwrap();
    for (name, role, key, refusal) in [
        ("DeltaS1", Role::CtFinite, (0u32, 0i32), "CountertermAghClass"),
        ("a1", Role::Breaking, (0, 0), "SourceAghClass"),
    ] {
        let bad = store_of(&m, name, role, key, &foreign);
        let mut dec = Decider::new(&m, "direct_closing/step/test");
        let e = c10c(&m, &mut dec, &bad).unwrap_err();
        assert_eq!(e.name(), refusal, "{name}: {e}");
        assert!(!ordinary(&m, &bad), "{name}: check_ordinary refuses too");
    }
    // an auxiliary-leg class (b_X): the part of chiral QED's gauge fixing `L_gf = s(gauge fermion)` on its
    // auxiliary-leg classes (`b d.A + xi/2 b b`), alone in a slot (no all-order element of ghost number 0 or 1 has an
    // auxiliary leg)
    let brst = crate::brst::Brst::new(&m);
    let gf = brst.gauge_fixing().unwrap();
    let aux = crate::antighost::restrict(fields, gf, |c| {
        c.iter().any(|x| fields.get(x).is_some_and(|i| i.kind == crate::fields::FieldKind::Auxiliary))
    })
    .unwrap();
    assert!(!aux.is_zero(), "chiral QED's gauge fixing has an auxiliary-leg (b_A) part");
    let bad = store_of(&m, "deltaS1", Role::CtSingular, (0, -1), &aux);
    let mut dec = Decider::new(&m, "direct_closing/step/test");
    let e = c10c(&m, &mut dec, &bad).unwrap_err();
    assert_eq!(e.name(), "CountertermAghClass", "{e}");
    crate::certificate::take();
}
