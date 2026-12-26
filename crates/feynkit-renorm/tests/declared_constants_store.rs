//! The declared constants in a STORE. Construction (`StoreEntry::new`), `OrderStore::add` and load
//! (`OrderStore::from_json`) each run, per Laurent key, the native check (`constants::check_native`: no float, no
//! foreign constant, no unknown store scalar), the linear check at the loop order (`constants::check_stored`) and THE
//! STORE rule (`constants::STORE_ADMISSIONS`: `zeta3` only in `ct_singular (0, -1)` and `ct_finite (0, 0)` of loop
//! order 3, bookkeeping common). The header lists the constants only when an entry carries one, so the order-1 and
//! order-2 stores are unchanged. C5's unit channels read the constants by identity (`tree_side`).
//!
//! The declared constants in the store, in C5 and in the pinned stores.

mod store_support;

use feynkit_renorm::{
    constants,
    functional::LocalFunctional,
    spec::Model,
    store::{Bookkeeping, LaurentKey, OrderStore, Role, StoreEntry},
    tree_side::{UnitChannelsRefusal, unit_channels_typed, with_loop_factor},
};
use store_support::{frozen_store, model, order_two_store, text};
use symbolica::atom::{Atom, AtomCore};

/// The spelling of THE STORE rule's refusal.
const STORE_RULE: &str = "(feynkit_renorm::constants::STORE_ADMISSIONS; refused)";

/// A one-leg functional of `sm_one_family`.
fn w(m: &Model) -> LocalFunctional {
    LocalFunctional::from_oracle(m.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)").unwrap()
}

fn scaled(m: &Model, f: &LocalFunctional, a: &Atom) -> LocalFunctional {
    LocalFunctional::integrate(f.density().scale(m.fields(), a).unwrap()).unwrap()
}

fn zeta3() -> Atom {
    Atom::var(constants::by_name("zeta3").unwrap().store_symbol())
}

/// A store of target 3 holding `e` alone, written in the oracle's dialect.
fn one_entry_text(m: &Model, e: StoreEntry) -> String {
    let mut s = OrderStore::new(m.name(), 3).unwrap();
    s.add(e).unwrap();
    s.to_json().unwrap()
}

/// `text` with its only entry's Laurent value at `key` replaced by `f(value)`, and the key renamed `to`.
fn edited(text: &str, key: &str, to: &str, f: impl Fn(&str) -> String) -> String {
    let mut doc: serde_json::Value = serde_json::from_str(text).unwrap();
    let laurent = doc["entries"][0]["laurent"].as_object_mut().unwrap();
    let value = laurent.remove(key).unwrap();
    let value = f(value.as_str().unwrap());
    laurent.insert(to.to_owned(), serde_json::Value::String(value));
    doc.to_string()
}

/// THE STORE rule on construction, `add` and load; the header member; the finite store loaded with its `(0, 0)`
/// coefficient compared exactly (zeta3 term included) and the rule confirmed on it; the order and linearity checks.
#[test]
fn the_store_rule_on_construction_add_and_load() {
    let m = model("sm_one_family");
    let zf = scaled(&m, &w(&m), &(Atom::num(1) + zeta3()));
    // admitted: ct_singular (0, -1) and ct_finite (0, 0), loop order 3, bookkeeping common
    let singular = StoreEntry::new("deltaS3", 3, Role::CtSingular, [((0, -1), zf.clone())], "test").unwrap();
    let finite = StoreEntry::new("DeltaS3", 3, Role::CtFinite, [((0, 0), zf.clone())], "test").unwrap();
    let text = one_entry_text(&m, singular.clone());
    let back = OrderStore::from_json(&m, &text).unwrap();
    assert_eq!(back.constants().iter().map(|d| d.name).collect::<Vec<_>>(), vec!["zeta3"]);
    let doc: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(
        doc["header"]["constants"],
        serde_json::json!([{"name": "zeta3", "kind": "odd_zeta", "first_order": 3}])
    );
    let mut without = doc.clone();
    without["header"].as_object_mut().unwrap().remove("constants");
    let err = OrderStore::from_json(&m, &without.to_string()).unwrap_err().to_string();
    assert!(err.contains("the header's constants"), "{err}");
    // the FINITE store, loaded: the complete coefficient at ct_finite (0, 0) compared exactly, its zeta3 term included
    let finite_text = one_entry_text(&m, finite.clone());
    let loaded = OrderStore::from_json(&m, &finite_text).unwrap();
    assert_eq!(loaded.constants().iter().map(|d| d.name).collect::<Vec<_>>(), vec!["zeta3"]);
    let finite_doc: serde_json::Value = serde_json::from_str(&finite_text).unwrap();
    assert_eq!(
        finite_doc["header"]["constants"],
        serde_json::json!([{"name": "zeta3", "kind": "odd_zeta", "first_order": 3}])
    );
    let entry = loaded.entry("DeltaS3").unwrap();
    assert_eq!((entry.loop_order, entry.role, entry.bookkeeping), (3, Role::CtFinite, Bookkeeping::Common));
    assert_eq!(entry.keys(), vec![(0, 0)]);
    let value = &entry.laurent[&(0, 0)];
    assert_eq!(value, &zf, "the loaded ct_finite (0, 0) coefficient is (1 + zeta3) w, exactly");
    assert_ne!(value, &w(&m), "the zeta3 term is kept");
    assert_ne!(value, &scaled(&m, &w(&m), &zeta3()), "the rational term is kept");
    // THE STORE rule on the loaded value through the supported entries: the entry's own check, a fresh store's `add`,
    // construction in the same slot, and C5's unit channels in the admitted slot (the rational and the zeta3 channel)
    entry.check().unwrap();
    OrderStore::new(m.name(), 3).unwrap().add(entry.clone()).unwrap();
    let rebuilt = StoreEntry::new("DeltaS3", 3, Role::CtFinite, [((0, 0), value.clone())], "test").unwrap();
    assert_eq!(rebuilt.laurent, entry.laurent);
    let stored = with_loop_factor(&m, value, 3).unwrap();
    let ch = unit_channels_typed(&m, &stored, 3, (Role::CtFinite, Bookkeeping::Common, (0, 0)), "C5: N4").unwrap();
    assert_eq!(ch.keys().map(String::as_str).collect::<Vec<_>>(), vec![constants::RATIONAL, "zeta3"]);
    // ... and refused in a slot the rule does not admit: the loaded value as a breaking entry of loop order 3
    let err = StoreEntry::new("a3", 3, Role::Breaking, [((0, 0), value.clone())], "test")
        .unwrap_err()
        .to_string();
    assert!(err.contains("role breaking") && err.contains(STORE_RULE), "{err}");
    // the singular keys (0, -2) and (0, -3): construction, add, load
    for (key, spelled) in [((0, -2), "-2"), ((0, -3), "-3")] {
        let key: LaurentKey = key;
        let named = format!("at the store key {key:?} {STORE_RULE}");
        let err = StoreEntry::new("deltaS3", 3, Role::CtSingular, [(key, zf.clone())], "test")
            .unwrap_err()
            .to_string();
        assert!(err.contains(&named) && err.contains("role ct_singular"), "{err}");
        let mut e = singular.clone();
        e.laurent.insert(key, zf.clone());
        let err = OrderStore::new(m.name(), 3).unwrap().add(e).unwrap_err().to_string();
        assert!(err.contains(&named), "{err}");
        let err = OrderStore::from_json(&m, &edited(&text, "-1", spelled, str::to_owned))
            .unwrap_err()
            .to_string();
        assert!(err.contains(&named), "{err}");
    }
    // ct_finite (0, 0) of loop order 2: below the constant's first order
    let err = StoreEntry::new("DeltaS2", 2, Role::CtFinite, [((0, 0), zf.clone())], "test")
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("the constant zeta3 (odd_zeta) is admitted from loop order 3; the data are of order 2"),
        "{err}"
    );
    // a breaking entry: `a2` below the first order; `a3` by THE STORE rule (breaking is never admitted)
    let err = StoreEntry::new("a2", 2, Role::Breaking, [((0, 0), zf.clone())], "test")
        .unwrap_err()
        .to_string();
    assert!(err.contains("a2") && err.contains("is admitted from loop order 3"), "{err}");
    let err = StoreEntry::new("a3", 3, Role::Breaking, [((0, 0), zf.clone())], "test")
        .unwrap_err()
        .to_string();
    assert!(err.contains("role breaking") && err.contains(STORE_RULE), "{err}");
    // an admitted key under bookkeeping A: THE STORE rule reads the bookkeeping
    let mut e = finite;
    e.bookkeeping = Bookkeeping::A;
    let err = OrderStore::new(m.name(), 3).unwrap().add(e).unwrap_err().to_string();
    assert!(err.contains(STORE_RULE), "{err}");
    // a power of the constant
    let sq = scaled(&m, &w(&m), &zeta3().pow(Atom::num(2)));
    let err = StoreEntry::new("deltaS3", 3, Role::CtSingular, [((0, -1), sq)], "test")
        .unwrap_err()
        .to_string();
    assert!(err.contains("not linear in the declared constants"), "{err}");
    // a store without a constant writes no such header member
    let plain = one_entry_text(
        &m,
        StoreEntry::new("deltaS3", 3, Role::CtSingular, [((0, -1), w(&m))], "test").unwrap(),
    );
    let doc: serde_json::Value = serde_json::from_str(&plain).unwrap();
    assert!(doc["header"].get("constants").is_none(), "{doc}");
}

/// The functional scaled by a float, by `vakint::EulerGamma` and by `1.5 zeta3`, at loop orders 1, 2 and 3:
/// refused by name on construction, `add` and load, and in C5's unit channels. (The translated key's part is
/// tested elsewhere.)
#[test]
fn inexact_and_foreign_coefficients_are_refused_everywhere() {
    let m = model("sm_one_family");
    let f = w(&m);
    let inexact = "an inexact (floating-point) coefficient (refused)";
    let foreign = "a foreign constant in a stored or translated value (refused)";
    let scalings = [
        ("a float", Atom::num(0.5), inexact),
        ("vakint::EulerGamma", Atom::var(symbolica::symbol!("vakint::EulerGamma")), foreign),
        ("1.5 zeta3", Atom::num(1.5) * zeta3(), inexact),
    ];
    let key: LaurentKey = (0, -1);
    for (what, a, refusal) in &scalings {
        let bad = scaled(&m, &f, a);
        for order in 1..=3u32 {
            let at = format!("{what}, loop order {order}");
            let err = StoreEntry::new("deltaS", order, Role::CtSingular, [(key, bad.clone())], "test")
                .unwrap_err()
                .to_string();
            assert!(err.contains(refusal), "{at}: {err}");
            let clean = StoreEntry::new("deltaS", order, Role::CtSingular, [(key, f.clone())], "test").unwrap();
            let mut e = clean.clone();
            e.laurent.insert(key, bad.clone());
            let err = OrderStore::new(m.name(), 3).unwrap().add(e).unwrap_err().to_string();
            assert!(err.contains(refusal), "{at}: {err}");
            let text = one_entry_text(&m, clean);
            let factor = a.to_canonical_string();
            let err = OrderStore::from_json(&m, &edited(&text, "-1", "-1", |v| format!("({factor})*({v})")))
                .unwrap_err()
                .to_string();
            assert!(err.contains(refusal), "{at}: {err}");
            // C5: the unit channels of the slot stored with its loop factor
            let stored = with_loop_factor(&m, &bad, order).unwrap();
            let slot = (Role::CtSingular, Bookkeeping::Common, key);
            let err = unit_channels_typed(&m, &stored, order, slot, "C5: deltaS at (0, -1)").unwrap_err();
            assert!(
                matches!(&err, UnitChannelsRefusal::NotAdmitted(b) if b.to_string().contains(refusal)),
                "{at}: {err:?}"
            );
        }
    }
}

/// Symbolica's built-in Euler constant `euler_gamma` (Vakint converts its `EulerGamma` to it) is a foreign constant
/// like `vakint::EulerGamma`. Both spellings, alone, times an admitted `zeta3` and in a mixed term, at loop order 3 in
/// `ct_singular (0, -1)` (where `zeta3` is admitted): refused by name on construction, `add`, load and in C5's unit
/// channels. A model parameter named `euler_gamma` stays legal. In an earlier version the built-in symbol escaped the
/// native check (`in_store` empty: the rational path).
#[test]
fn both_euler_gamma_spellings_are_foreign_in_the_store_and_c5() {
    let m = model("sm_one_family");
    let f = w(&m);
    let foreign = "a foreign constant in a stored or translated value (refused)";
    let key: LaurentKey = (0, -1);
    let order = 3u32;
    let spellings = [
        ("vakint::EulerGamma", Atom::var(symbolica::symbol!("vakint::EulerGamma"))),
        ("Symbolica's euler_gamma", Atom::var(symbolica::transcendental::euler_gamma())),
    ];
    for (name, g) in &spellings {
        let scalings = [("alone", g.clone()), ("times zeta3", g * zeta3()), ("a mixed term", Atom::num(1) + g * zeta3())];
        for (term, a) in &scalings {
            let at = format!("{name}, {term}");
            let bad = scaled(&m, &f, a);
            let err = StoreEntry::new("deltaS", order, Role::CtSingular, [(key, bad.clone())], "test")
                .unwrap_err()
                .to_string();
            assert!(err.contains(foreign), "{at}, construction: {err}");
            let clean = StoreEntry::new("deltaS", order, Role::CtSingular, [(key, f.clone())], "test").unwrap();
            let mut e = clean.clone();
            e.laurent.insert(key, bad.clone());
            let err = OrderStore::new(m.name(), 3).unwrap().add(e).unwrap_err().to_string();
            assert!(err.contains(foreign), "{at}, add: {err}");
            let text = one_entry_text(&m, clean);
            let factor = a.to_canonical_string();
            let err = OrderStore::from_json(&m, &edited(&text, "-1", "-1", |v| format!("({factor})*({v})")))
                .unwrap_err()
                .to_string();
            assert!(err.contains(foreign), "{at}, load: {err}");
            let stored = with_loop_factor(&m, &bad, order).unwrap();
            let slot = (Role::CtSingular, Bookkeeping::Common, key);
            let err = unit_channels_typed(&m, &stored, order, slot, "C5: deltaS at (0, -1)").unwrap_err();
            assert!(
                matches!(&err, UnitChannelsRefusal::NotAdmitted(b) if b.to_string().contains(foreign)),
                "{at}, C5: {err:?}"
            );
        }
    }
    let x = Atom::var(symbolica::symbol!("feynkit_renorm_test::x"));
    let param = Atom::var(symbolica::symbol!("UFO::euler_gamma"));
    assert_eq!(constants::check_native(&(&x * &param), "v"), Ok(()), "a model parameter named euler_gamma");
}

/// the pinned order-1 and order-2 stores and the target-3 fixture load unchanged under the native check and THE
/// STORE rule; none carries a constant, so none writes the header member.
#[test]
fn the_pinned_stores_load_unchanged() {
    let one = model("sm_one_family");
    let sm = model("sm");
    let toy = Model::from_toml(&text("antighost/agh_toy.toml")).unwrap();
    let stores = [
        ("golden/sm_one_family_store", frozen_store(&one)),
        ("golden/sm_store", frozen_store(&sm)),
        ("orders/writer_order2 (target 3)", order_two_store(&one)),
        (
            "multiplet/sm_one_family_store_T2_verified",
            OrderStore::from_json(&one, &text("multiplet/sm_one_family_store_T2_verified.json.gz")).unwrap(),
        ),
        (
            "order_loop/sm_loop_store_T2",
            // the fixture is of the oracle's format (store/1): read by the cross-validation reader, as ng_compare.rs
            OrderStore::from_json(&one, &text("order_loop/sm_loop_store_T2.json.gz")).unwrap(),
        ),
        (
            "antighost/order3_toy_store",
            OrderStore::from_json(&toy, &text("antighost/order3_toy_store.json.gz")).unwrap(),
        ),
    ];
    for (name, s) in &stores {
        assert!(s.constants().is_empty(), "{name}");
        assert!(s.header().to_serde().get("constants").is_none(), "{name}");
    }
}

/// C5's unit channels read the constants by identity and THE STORE rule by slot: `vakint::EulerGamma` (no `zeta`
/// prefix) is refused by name; a model parameter named `zeta_x` is a parameter, never a channel; `zeta3` is a channel
/// in an admitted slot and refused in every other slot (key, role, bookkeeping, loop order).
#[test]
fn c5_reads_the_constants_by_identity_and_the_store_rule_by_slot() {
    let m = model("sm_one_family");
    let f = w(&m);
    let common = |role: Role, key: LaurentKey| (role, Bookkeeping::Common, key);
    let admitted = common(Role::CtSingular, (0, -1));
    // EulerGamma: no prefix, refused by identity
    let eg = Atom::var(symbolica::symbol!("vakint::EulerGamma"));
    let stored = with_loop_factor(&m, &scaled(&m, &f, &eg), 3).unwrap();
    let err = unit_channels_typed(&m, &stored, 3, admitted, "C5: N11").unwrap_err();
    assert!(
        matches!(&err, UnitChannelsRefusal::NotAdmitted(b) if b.to_string().contains("a foreign constant")),
        "{err:?}"
    );
    // a model parameter named zeta_x: a parameter; the one channel is the rational one
    let zx = Atom::var(symbolica::symbol!("UFO::zeta_x"));
    let stored = with_loop_factor(&m, &scaled(&m, &f, &zx), 3).unwrap();
    let ch = unit_channels_typed(&m, &stored, 3, admitted, "C5: N11").unwrap();
    assert_eq!(ch.keys().map(String::as_str).collect::<Vec<_>>(), vec![constants::RATIONAL]);
    // zeta3: a channel in the admitted slot ...
    let z = Atom::num(1) + zeta3();
    let stored = with_loop_factor(&m, &scaled(&m, &f, &z), 3).unwrap();
    let ch = unit_channels_typed(&m, &stored, 3, admitted, "C5: N11").unwrap();
    assert_eq!(ch.keys().map(String::as_str).collect::<Vec<_>>(), vec![constants::RATIONAL, "zeta3"]);
    // ... and refused in every other slot
    for (slot, order) in [
        (common(Role::CtSingular, (0, -2)), 3),
        (common(Role::Breaking, (0, 0)), 3),
        ((Role::CtSingular, Bookkeeping::A, (0, -1)), 3),
        (admitted, 2),
    ] {
        let stored = with_loop_factor(&m, &scaled(&m, &f, &z), order).unwrap();
        let err = unit_channels_typed(&m, &stored, order, slot, "C5: N11").unwrap_err();
        assert!(
            matches!(&err, UnitChannelsRefusal::NotAdmitted(b) if b.to_string().contains("STORE_ADMISSIONS")),
            "{slot:?} at loop order {order}: {err:?}"
        );
    }
}
