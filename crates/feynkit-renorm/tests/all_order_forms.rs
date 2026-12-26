//! The all-order basis with the hatted form left out (`bases::BasisForms::Barred`, what the direct closing builds for
//! ghost number one on four-dimensional external legs):
//!
//! 1. its elements are the barred elements of the full basis, field by field, on parts of `sm_one_family` and `sm_ng`
//!    at order one (the whole of ghost number one: the ignored test);
//! 2. the context's store never hands a basis with a form left out to a request for all forms, nor the reverse;
//! 3. a basis with an element left out, a name twice or an element of a form that was not built is refused against the
//!    exact count of structures, and the count of the form that was not built is stated;
//! 4. `feynkit-bases compare-elements` finds a missing, a changed and a doubled element.

use std::{cell::Cell, path::Path, process::Command};

use feynkit_renorm::{
    bases::{
        AllOrderBasis, AllOrderElement, BasisError, BasisForms, all_order_basis_forms,
        all_order_basis_on,
    },
    classes::step_sampling_minimum,
    matching::{Basis, OrderContext},
    orders::all_order_forms,
    spec::{Model, SamplingSize},
};
use serde_json::{Value, json};
use symbolica::atom::AtomCore;

fn class(fields: &str) -> Vec<String> {
    fields.split_whitespace().map(str::to_owned).collect()
}

/// `sm_ng` sampled at the sampling minimum of an order step at loop order `l`.
fn sm_ng(l: u32) -> Model {
    let at = |minimum| Model::builtin_sampled("sm_ng", SamplingSize { minimum, margin: 0 }).unwrap();
    at(step_sampling_minimum(&at(2), l).unwrap().minimum)
}

/// An element in every field, as text.
fn text(e: &AllOrderElement) -> Value {
    // exhaustive: a field added to the element and not named here does not compile
    let AllOrderElement {
        name,
        digest,
        functional,
        leg_class,
        classes,
        sterile,
        form,
        degree,
        kind,
        hermiticity,
        flavour_legs,
        flavour,
    } = e;
    json!([
        name,
        digest,
        functional.density().expression().to_canonical_string(),
        leg_class,
        classes,
        sterile,
        form.to_string(),
        degree,
        kind,
        hermiticity,
        flavour_legs,
        flavour.as_ref().map(ToString::to_string)
    ])
}

/// The barred basis against the barred elements of the full one; returns the numbers (barred, hatted).
fn compare(model: &Model, order: u32, only: Option<&[Vec<String>]>) -> (usize, usize) {
    let full = all_order_basis_on(model, 1, order, only).unwrap();
    let barred = all_order_basis_forms(model, 1, order, only, BasisForms::Barred).unwrap();
    full.check_complete().unwrap();
    barred.check_complete().unwrap();
    let want: Vec<Value> = full.elements.iter().filter(|e| e.form == 'b').map(text).collect();
    let got: Vec<Value> = barred.elements.iter().map(text).collect();
    assert_eq!(got.len(), want.len(), "{}: the number of barred elements", model.name());
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g, w, "{}: an element", model.name());
    }
    let hatted = full.elements.len() - want.len();
    // the hatted form: not built, its number by the count of structures that of the full basis
    assert_eq!((barred.forms, barred.counted('e')), (BasisForms::Barred, hatted));
    assert_eq!((full.forms, full.counted('b'), full.counted('e')), (BasisForms::All, want.len(), hatted));
    assert_eq!(barred.targets, full.targets);
    (want.len(), hatted)
}

/// Ghost-one classes with gauge fields, a sterile leg, a scalar pair and a source.
fn some_classes() -> Vec<Vec<String>> {
    ["gh_G G", "gh_G Qbar Q", "gh_B H Hdag", "gh_B B", "gh_W W W"].map(class).to_vec()
}

#[test]
fn the_barred_basis_is_the_full_one_without_its_hatted_elements_on_parts_of_both_models() {
    let one = Model::builtin("sm_one_family").unwrap();
    for m in [&one, &sm_ng(1)] {
        let (b, e) = compare(m, 1, Some(&some_classes()));
        assert!(b > 0 && e > 0, "{}: {b} barred, {e} hatted: both forms occur", m.name());
        eprintln!("{}: {b} barred elements equal, {e} hatted not built", m.name());
    }
}

#[test]
#[ignore = "over 60 s: the whole ghost-number-1 bases of order 1, sm_one_family and sm_ng"]
fn the_barred_basis_is_the_full_one_without_its_hatted_elements_on_the_whole_of_order_one() {
    let one = Model::builtin("sm_one_family").unwrap();
    for m in [&one, &sm_ng(1)] {
        let (b, e) = compare(m, 1, None);
        assert!(b > 0 && e > 0);
        eprintln!("{}: {b} barred elements equal, {e} hatted not built", m.name());
    }
}

#[test]
fn the_context_keeps_the_two_kinds_of_basis_apart() {
    let m = sm_ng(1);
    let part = [class("gh_G G")];
    let built = Cell::new(0);
    for order in [[BasisForms::Barred, BasisForms::All], [BasisForms::All, BasisForms::Barred]] {
        let ctx = OrderContext::new(&m, 1, Basis::default(), None, None).unwrap();
        for (i, forms) in order.into_iter().enumerate() {
            let ask = || {
                ctx.all_order_cached(1, forms, || {
                    built.set(built.get() + 1);
                    all_order_basis_forms(&m, 1, 1, Some(&part), forms)
                })
                .unwrap()
            };
            let before = built.get();
            let b = ask();
            assert_eq!(built.get(), before + 1, "request {i} for {forms:?} builds its own");
            assert_eq!(b.forms, forms);
            assert_eq!(b.elements.iter().any(|e| e.form == 'e'), forms == BasisForms::All);
            ask();
            assert_eq!(built.get(), before + 1, "a second request for {forms:?} is served from the store");
            // the public request goes through the same store
            assert_eq!(all_order_forms(&ctx, 1, forms).unwrap().len(), b.len());
        }
    }
}

#[test]
fn a_basis_that_is_not_the_counted_one_is_refused() {
    let m = Model::builtin("sm_one_family").unwrap();
    let part = [class("gh_G Qbar Q")];
    let full = all_order_basis_forms(&m, 1, 1, Some(&part), BasisForms::All).unwrap();
    let good = all_order_basis_forms(&m, 1, 1, Some(&part), BasisForms::Barred).unwrap();
    good.check_complete().unwrap();
    let refused = |b: &AllOrderBasis| b.check_complete().expect_err("refused");
    // one element left out, each in turn
    for i in 0..good.elements.len() {
        let mut b = good.clone();
        let gone = b.elements.remove(i);
        match refused(&b) {
            BasisError::NotTheCount { form, degree, found, target, .. } => {
                assert_eq!((form, degree, found + 1), ('b', gone.degree, target), "{}", gone.name);
            }
            e => panic!("{}: {e}", gone.name),
        }
    }
    // an element of a form that was not built
    let mut b = good.clone();
    b.elements.push(full.elements.iter().find(|e| e.form == 'e').expect("a hatted element").clone());
    assert!(matches!(refused(&b), BasisError::NotTheCount { form: 'e', target: 0, .. }));
    // the full basis said to be barred only, and the barred one said to be full
    let mut b = full.clone();
    b.forms = BasisForms::Barred;
    assert!(matches!(refused(&b), BasisError::NotTheCount { form: 'e', .. }));
    let mut b = good.clone();
    b.forms = BasisForms::All;
    assert!(matches!(refused(&b), BasisError::NotTheCount { form: 'e', found: 0, .. }));
    // one element in the place of another
    let mut b = good.clone();
    let first = b.elements[0].clone();
    *b.elements.last_mut().unwrap() = first;
    assert!(matches!(refused(&b), BasisError::NameTwice(_)));
    // a basis without its counts
    let mut b = good.clone();
    b.targets.clear();
    assert!(matches!(refused(&b), BasisError::NotTheCount { target: 0, .. }));
}

/// One element of an `all-order` file.
fn entry(name: &str, form: &str, density: &str) -> Value {
    json!({"name": name, "digest": "0123456789ab", "class": ["gh_G", "G"], "classes": [["gh_G", "G"]], "sterile": [],
        "form": form, "degree": 3, "kind": "monomial", "hermiticity": "complex", "flavour_legs": [], "density": density})
}

fn file(dir: &Path, name: &str, ghost: i32, elements: &[Value]) -> String {
    let p = dir.join(name);
    std::fs::write(&p, json!({"model": "m", "ghost_number": ghost, "order": 3, "elements": elements}).to_string()).unwrap();
    p.display().to_string()
}

/// Exit code and document of `compare-elements`.
fn run(args: &[&str]) -> (i32, Value, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_feynkit-bases")).arg("compare-elements").args(args).output().unwrap();
    let doc = serde_json::from_slice(&o.stdout).unwrap_or(Value::Null);
    (o.status.code().unwrap(), doc, String::from_utf8_lossy(&o.stderr).into_owned())
}

#[test]
fn compare_elements_finds_a_missing_a_changed_and_a_doubled_element() {
    let dir = std::env::temp_dir().join(format!("compare_elements_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let d = dir.as_path();
    let (a, b, h) = (entry("G_b1", "b", "x"), entry("G_b2", "b", "y"), entry("G_e1", "e", "z"));
    let whole = file(d, "whole.json", 1, &[a.clone(), b.clone(), h.clone()]);
    let barred = file(d, "barred.json", 1, &[b.clone(), a.clone()]);
    let (p1, p2) = (file(d, "p1.json", 1, &[a.clone()]), file(d, "p2.json", 1, &[b.clone(), h.clone()]));
    // equal: parts against the whole, whatever the order
    let (rc, doc, _) = run(&["--one", &whole, "--other", &p1, "--other", &p2]);
    assert_eq!((rc, &doc["verdict"], &doc["equal"]), (0, &json!("equal"), &json!(3)), "{doc:#}");
    // one form only: the other is counted, not compared
    let (rc, doc, _) = run(&["--one", &barred, "--other", &whole, "--form", "b"]);
    assert_eq!((rc, &doc["equal"], &doc["not_compared"]["other"]), (0, &json!(2), &json!(1)), "{doc:#}");
    // without that restriction the missing form is a difference
    let (rc, doc, _) = run(&["--one", &barred, "--other", &whole]);
    assert_eq!((rc, &doc["only_in_other"]["first"]), (1, &json!(["G_e1"])), "{doc:#}");
    // one part missing
    let (rc, doc, _) = run(&["--one", &whole, "--other", &p2]);
    assert_eq!((rc, &doc["only_in_one"]["first"]), (1, &json!(["G_b1"])), "{doc:#}");
    // one density changed
    let changed = file(d, "changed.json", 1, &[a.clone(), entry("G_b2", "b", "-y"), h]);
    let (rc, doc, _) = run(&["--one", &whole, "--other", &changed]);
    assert_eq!((rc, &doc["differing"]["first"]), (1, &json!([{"name": "G_b2", "fields": ["density"]}])), "{doc:#}");
    // refusals: a name twice, another ghost number, nothing to compare
    let (rc, _, err) = run(&["--one", &whole, "--one", &p1, "--other", &whole]);
    assert!(rc == 2 && err.contains("the name G_b1 twice"), "{rc} {err}");
    let other = file(d, "g0.json", 0, &[a]);
    let (rc, _, err) = run(&["--one", &p1, "--other", &other]);
    assert!(rc == 2 && err.contains("refused"), "{rc} {err}");
    let (rc, _, err) = run(&["--one", &p1, "--other", &p1, "--form", "e"]);
    assert!(rc == 2 && err.contains("no element to compare"), "{rc} {err}");
    std::fs::remove_dir_all(&dir).unwrap();
}
