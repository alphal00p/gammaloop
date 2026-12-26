//! `ng-check` at loop order 1: `multiplet_check::n_g_at_one_within` compares the rules of loop order 1 of an `N_g`
//! model with those of a one-family model as SUMS per (operator, legs) at `N_g = 1`, by value in the fields, and
//! REFUSES a one-family model with rules outside its scope when the scope is not stated (before: 275 rules of loop
//! order 1 ignored, PASS).
//!
//! The one-family side is written INDEPENDENTLY of the `N_g` writer: the fixture's `sm_ng` coefficient mapped to one
//! family by the map built here (flavour split; every letter `y`, `y^dag` -> the real scalar `y`; `N_g -> 1`), then the
//! one-family writer. Plant D1: a sign on one `DeltaS1` piece of the `sm_ng` store (the `N_g` model's writer and store
//! agree with each other; only the external one-family anchor sees it).

mod ng_fits_support;
mod support;

use std::io::Read;

use feynkit_renorm::{
    bases::all_order_basis_on,
    classes::canonical,
    flavour_split::flavour_split,
    functional::{Density, LocalFunctional, parameter},
    multiplet_check::{NG_CHECK_MAX_LOOP_ORDER, NG_CHECK_SCOPE, n_g_at_one, n_g_at_one_within, ng_n1_yukawas},
    spec::Model,
    store::{OrderStore, Role, StoreEntry, json::Json},
    writer::{
        flavour_rows::{one_family_density, write_loops_upto},
        generations,
        index_rules::{RowForm, finish, layout_options},
        insertion_model,
    },
};
use ng_fits_support::*;
use serde_json::Value;
use symbolica::atom::Atom;

fn gz(name: &str) -> String {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet")
            .join(name),
    )
    .expect("fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    text
}

fn val(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(Some(1), false)).unwrap()
}

fn t2(one: &Model) -> OrderStore {
    OrderStore::from_json(one, &gz("sm_one_family_store_T2_verified.json.gz")).expect("the store")
}

fn base(one: &Model) -> Value {
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    let w = generations::write(one, &t2(one), &layout_options(one, "multiplet").unwrap(), Some(0))
        .expect("the N_g model");
    val(&w.document)
}

/// The fixture coefficient of `DeltaS1` on `sm_ng` (`sign` on its trace piece).
fn coefficient(ng: &Model, sign: i64) -> LocalFunctional {
    let lead = canonical(ng, &class(&["B", "B"]));
    let q = canonical(ng, &class(&["Qbar", "Q", "B"]));
    let basis = all_order_basis_on(ng, 0, 1, Some(&[lead, q])).unwrap();
    let ctx = context(ng, 1);
    let pick = |w: &str, s: i64| {
        let e = basis
            .elements
            .iter()
            .find(|e| e.flavour.as_ref().is_some_and(|x| x.to_string() == w))
            .unwrap_or_else(|| panic!("an element {w}"));
        scale(ng, &e.functional, &(monomial(&ctx, &e.functional, 0) * Atom::num(s)))
    };
    let plain = basis
        .elements
        .iter()
        .find(|e| e.leg_class.len() == 3 && e.flavour.as_ref().is_some_and(|s| s.degree() == 0))
        .unwrap();
    let with_n_g = scale(ng, &plain.functional, &monomial(&ctx, &plain.functional, 1));
    sum(&[&pick("Tr(y_u y_u^dag)", sign), &pick("[y_d y_d^dag]_(0,0)", 1), &with_n_g])
}

fn ng_store(ng: &Model, sign: i64) -> OrderStore {
    let mut s = OrderStore::for_model(ng, 2).unwrap();
    s.add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), coefficient(ng, sign))], "fixture").unwrap())
        .unwrap();
    s
}

/// The map of an `sm_ng` functional, built here: per flavour factor, the flavour-free piece on one family times the
/// product of the one-family scalars of its letters (`N_g -> 1`).
fn d20(one: &Model, ng: &Model, f: &LocalFunctional) -> LocalFunctional {
    let split = flavour_split(ng, f.density()).unwrap();
    let mut out = Density::zero();
    for (factor, d) in split.pieces() {
        let mut c = Atom::num(1);
        for l in factor.letters() {
            c *= Atom::var(parameter(one, &l.name).unwrap());
        }
        let d1 = one_family_density(one, ng, d).unwrap();
        out = &out + &d1.scale(one.fields(), &c).unwrap();
    }
    LocalFunctional::integrate(out).unwrap()
}

/// The one-family model written from T2's tree entries and the image of the fixture's `DeltaS1`.
fn one_family_doc(one: &Model, ng: &Model) -> Value {
    let t = t2(one);
    let mut s = OrderStore::for_model(one, 2).unwrap();
    for n in ["S0", "Delta1"] {
        s.add(t.entry(n).unwrap().clone()).unwrap();
    }
    let image = d20(one, ng, &coefficient(ng, 1));
    s.add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), image)], "fixture image").unwrap())
        .unwrap();
    let o = layout_options(one, "multiplet").unwrap();
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    let w = insertion_model(one, &s, &o).unwrap();
    val(&finish(one, &w.document, w.index.as_ref().unwrap(), RowForm::ExactRank).unwrap().document)
}

#[test]
fn an_unstated_scope_with_rules_of_loop_order_one_is_refused() {
    // probe 1: the loop-order-0 N_g model against the accepted one-family model (275 rules of loop order 1)
    let one = Model::builtin("sm_one_family").unwrap();
    let accepted: Value = serde_json::from_str(&gz("sm1f_multiplet_exact_rank.json.gz")).unwrap();
    let b = base(&one);
    let r = n_g_at_one(&b, &accepted, &ng_n1_yukawas()).unwrap();
    println!("{:?}", r.failures);
    assert_eq!(r.failures.len(), 1);
    assert!(r.failures[0].starts_with(&format!("scope [{NG_CHECK_SCOPE}]")), "{:?}", r.failures);
    assert!(r.failures[0].contains("loop order 1: 275 rules"), "{:?}", r.failures);
    // a scope above the check's maximum (loop orders 0 to 2)
    assert_eq!(NG_CHECK_MAX_LOOP_ORDER, 2);
    let r = n_g_at_one_within(&b, &accepted, &ng_n1_yukawas(), Some(NG_CHECK_MAX_LOOP_ORDER + 1)).unwrap();
    assert_eq!(r.failures.len(), 1);
    assert!(r.failures[0].starts_with(&format!("scope [{NG_CHECK_SCOPE}]")), "{:?}", r.failures);
    assert!(r.failures[0].contains("the check compares loop orders 0 to 2"), "{:?}", r.failures);
    // the stated scope 0 (compared up to loop order 0, the 275 rules listed): tests/ng_model_checks.rs
}

#[test]
fn the_rules_of_loop_order_one_equal_the_one_family_rules_at_one_generation() {
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = sm_ng(1);
    let o = layout_options(&one, "multiplet").unwrap();
    let anchor = one_family_doc(&one, &ng);
    let clean = write_loops_upto(&one, &ng, &ng_store(&ng, 1), &o, &base(&one), 1).unwrap_or_else(|e| panic!("{e}"));
    let r = n_g_at_one(&clean.document, &anchor, &ng_n1_yukawas()).unwrap();
    println!("clean: groups {} values {} failures {:?}", r.groups, r.group_values, r.failures);
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert_eq!(r.scope, 1);
    assert!(r.groups >= 2 && r.group_values > 0);
}

#[test]
fn plant_d1_a_sign_on_one_piece_of_the_store_is_refused_at_one_generation() {
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = sm_ng(1);
    let o = layout_options(&one, "multiplet").unwrap();
    let anchor = one_family_doc(&one, &ng);
    // A sign on the trace piece of DeltaS1 in the sm_ng store
    let planted = write_loops_upto(&one, &ng, &ng_store(&ng, -1), &o, &base(&one), 1).unwrap_or_else(|e| panic!("{e}"));
    let r = n_g_at_one(&planted.document, &anchor, &ng_n1_yukawas()).unwrap();
    println!("D1: {:?}", r.failures);
    assert_eq!(r.failures.len(), 1, "{:?}", r.failures);
    assert!(
        r.failures[0].starts_with("group DeltaS1 [\"B\", \"B\"]") && r.failures[0].contains("differ by value"),
        "{:?}",
        r.failures
    );
}

/// `write_loops` declares each written loop-order-1 operator's window from its UNSPLIT entry. The fixture `DeltaS1`
/// holds an explicit zero at a power of its own (`(0, -1)`), which no piece carries: `write_loops_upto` declares the
/// powers `[0]`, `write_loops` declares the store's `[-1, 0]` in both modes. No key has `r > 0`, so no `laurent_keys`
/// is declared. DIRECT writes the store as given (its rules those of `write_loops_upto` on it); TAGGED composes it by
/// `full_store` first, which adds `S0`, `Delta1` (loop order 0) and also `bd_deltaS1`, `bd_DeltaS1` at loop order 1,
/// so its rules are those of `write_loops_upto` on that composition. `full_store` refuses a store without
/// `deltaS<l>`, so the fixture holds a `deltaS1`, the explicit zero at `(0, -1)`. The maximal loop order is the
/// mode's (DIRECT: the provenance order 2 minus 1; TAGGED: the highest `deltaS<l>`, 1), any other refused
/// `ng_rules_loop_order`.
#[test]
fn write_loops_declares_the_unsplit_window_in_both_modes() {
    use feynkit_renorm::writer::flavour_rows::{LOOP_ORDER, LoopsMode, write_loops};
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = sm_ng(1);
    let o = layout_options(&one, "multiplet").unwrap();
    let b = base(&one);
    let mut s = OrderStore::for_model(&ng, 2).unwrap();
    // DIRECT: a composition of order 2 (its maximal loop order 1); the tagged composition does not read it
    s.set_provenance(serde_json::json!({"producer": "direct_closing::composition", "order": 2}));
    s.add(
        StoreEntry::new(
            "DeltaS1",
            1,
            Role::CtFinite,
            [((0, 0), coefficient(&ng, 1)), ((0, -1), LocalFunctional::default())],
            "fixture with an explicit zero",
        )
        .unwrap(),
    )
    .unwrap();
    // The deltaS1 the tagged composition needs (bd_images_with, writer.rs:1020-1021)
    s.add(
        StoreEntry::new(
            "deltaS1",
            1,
            Role::CtSingular,
            [((0, -1), LocalFunctional::default())],
            "fixture: an explicit zero",
        )
        .unwrap(),
    )
    .unwrap();
    let window = |doc: &Value| doc["extensions"]["hepkit_renorm"]["operators"]["DeltaS1"].clone();
    let plain = write_loops_upto(&one, &ng, &s, &o, &b, 1).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(window(&plain.document)["laurent_powers"], serde_json::json!([0]), "the pieces' union");
    // equal by construction: write_loops is write_loops_upto on its composition, and declared_windows writes only
    // laurent_powers/laurent_keys
    let tagged_store = feynkit_renorm::writer::full_store(&ng, &s).unwrap_or_else(|e| panic!("{e}"));
    let tagged = write_loops_upto(&one, &ng, &tagged_store, &o, &b, 1).unwrap_or_else(|e| panic!("{e}"));
    for (mode, expected) in [(LoopsMode::Direct, &plain), (LoopsMode::Tagged, &tagged)] {
        let w = write_loops(&one, &ng, &s, mode, 1, &o, &b).unwrap_or_else(|e| panic!("{mode:?}: {e}"));
        assert_eq!(window(&w.document)["laurent_powers"], serde_json::json!([-1, 0]), "{mode:?}");
        assert!(window(&w.document).get("laurent_keys").is_none(), "{mode:?}");
        assert_eq!(w.rules, expected.rules, "{mode:?}: the rules of loop order 1");
        // A maximum other than the mode's is refused by name, never written
        for max in [0, 2] {
            let e = write_loops(&one, &ng, &s, mode, max, &o, &b).unwrap_err();
            assert_eq!(e.name, LOOP_ORDER, "{mode:?} max {max}: {e}");
        }
    }
    // a direct store whose provenance states no order: its maximum is not known (refused, not guessed)
    let mut bare = s.clone();
    bare.set_provenance(serde_json::json!({"producer": "direct_closing::composition"}));
    let e = write_loops(&one, &ng, &bare, LoopsMode::Direct, 1, &o, &b).unwrap_err();
    assert_eq!(e.name, LOOP_ORDER, "{e}");
    // the writer itself: maximum 0 refused; a vertex entry above the maximum refused by name, never skipped
    let e = write_loops_upto(&one, &ng, &s, &o, &b, 0).unwrap_err();
    assert_eq!(e.name, LOOP_ORDER, "{e}");
    let mut above = s.clone();
    let two = StoreEntry::new("DeltaS2", 2, Role::CtFinite, [((0, 0), coefficient(&ng, 1))], "fixture: loop order 2");
    above.add(two.unwrap()).unwrap();
    let e = write_loops_upto(&one, &ng, &above, &o, &b, 1).unwrap_err();
    assert_eq!(e.name, LOOP_ORDER, "{e}");
    assert!(e.detail.contains("DeltaS2 is a vertex entry of loop order 2"), "{e}");
}

/// `check_row_form`'s rule (gammaloop-renorm-forest/src/multiplet.rs:375-395), restated: every line's `rows.<form>` is
/// the rows the document's index-model block gives its rule, and every rule of the block has a line. The first rule
/// that differs, by name.
fn row_form(doc: &Value, table: &Value, form: &str) -> Result<(), String> {
    let rules = doc["extensions"]["hepkit_renorm"]["index_model"]["rules"].as_object().ok_or("no block rules")?;
    let lines = table["layouts"]["multiplet"]["rules"].as_array().ok_or("no layouts.multiplet.rules")?;
    let mut seen = std::collections::BTreeSet::new();
    for l in lines {
        let name = l["rule"].as_str().unwrap_or("?");
        seen.insert(name.to_owned());
        let have = rules.get(name).and_then(|r| r["rows"].as_array()).map(|a| a.len() as u64);
        if l["rows"][form].as_u64().is_none() || have != l["rows"][form].as_u64() {
            return Err(format!("{name}: model {have:?} rows, table {form} {}", l["rows"][form]));
        }
    }
    match rules.keys().find(|n| !seen.contains(*n)) {
        Some(n) => Err(format!("{n}: in the model, not in the rank table")),
        None => Ok(()),
    }
}

/// The run's rank table of `write_loops`' document (`flavour_rows::rank_table`): the base document's table
/// (`generations::rank_table`) kept line for line, one line per inserted loop-order-1 entry, so that the run's row-form
/// check passes in the exact-rank form; a base table with one line dropped is refused by name, and so is the written
/// table with one appended line dropped, by the restated check.
#[test]
fn the_rank_table_of_write_loops_passes_the_row_form_check_and_a_dropped_line_is_refused() {
    use feynkit_renorm::writer::flavour_rows::{LoopsMode, RANK_TABLE, rank_table, write_loops};
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = sm_ng(1);
    let o = layout_options(&one, "multiplet").unwrap();
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    let w0 = generations::write(&one, &t2(&one), &o, Some(0)).expect("the N_g model");
    let b = val(&w0.document);
    let base_table = generations::rank_table(&w0).expect("the base table");
    let base_lines = base_table["layouts"]["multiplet"]["rules"].as_array().unwrap().len();
    let mut s = ng_store(&ng, 1);
    s.add(StoreEntry::new("deltaS1", 1, Role::CtSingular, [((0, -1), LocalFunctional::default())], "fixture: an explicit zero").unwrap())
        .unwrap();
    // DIRECT: a composition of order 2, its maximal loop order 1
    s.set_provenance(serde_json::json!({"producer": "direct_closing::composition", "order": 2}));
    let w = write_loops(&one, &ng, &s, LoopsMode::Direct, 1, &o, &b).unwrap_or_else(|e| panic!("{e}"));
    let t = rank_table(&base_table, &w).unwrap_or_else(|e| panic!("{e}"));
    let lines = t["layouts"]["multiplet"]["rules"].as_array().unwrap();
    let appended = t["layouts"]["multiplet"]["entries_made_by_flavour_rows"].as_array().unwrap();
    assert!(!appended.is_empty(), "write_loops inserted no block entry: the test would compare nothing new");
    assert_eq!(lines.len(), base_lines + appended.len());
    assert_eq!(&lines[..base_lines], &base_table["layouts"]["multiplet"]["rules"].as_array().unwrap()[..], "the base lines kept");
    assert_eq!(t["model"], w.document["name"]);
    assert_eq!(t["format"], base_table["format"]);
    row_form(&w.document, &t, "exact_rank").unwrap_or_else(|e| panic!("{e}"));
    // the written table with one appended line dropped: refused by the restated check, naming that rule
    let mut dropped = t.clone();
    let gone = dropped["layouts"]["multiplet"]["rules"].as_array_mut().unwrap().pop().unwrap();
    let e = row_form(&w.document, &dropped, "exact_rank").unwrap_err();
    assert_eq!(e, format!("{}: in the model, not in the rank table", gone["rule"].as_str().unwrap()));
    // the base table with one line dropped: refused by name
    let mut short = base_table.clone();
    let lost = short["layouts"]["multiplet"]["rules"].as_array_mut().unwrap().remove(0);
    let r = rank_table(&short, &w).unwrap_err();
    assert_eq!(r.name, RANK_TABLE, "{r:?}");
    assert!(r.detail.contains(lost["rule"].as_str().unwrap()), "{r:?}");
}
