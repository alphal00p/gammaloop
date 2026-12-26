//! The writer's Dirac normalisation (the oracle's readable form, `readable_form`)
//! changes no value: every vertex rule of the frozen stores (one family, three
//! families, the synthetic order-2 store), every entry, class and key, before
//! and after the normalisation, equal through the fingerprint evaluator in `D = 4, 6, 8`
//! on two independent sample sets (two seeds and salts). A negative control (a
//! projector moved without its partner) is caught.

mod store_support;

use feynkit_renorm::{
    exact::PrimeField,
    fingerprint::Fingerprinter,
    functional::heads,
    rules::{Eliminate, is_vertex_class, vertex_rule},
    spec::Model,
    store::{OrderStore, Role},
    writer::readable_form,
};
use store_support::{frozen_store, model, order_two_store};
use symbolica::atom::{Atom, Symbol};

/// `(rules compared, rules changed in form)`.
fn check(m: &Model, store: &OrderStore) -> (usize, usize) {
    let fields = m.fields();
    let fps: Vec<Fingerprinter> = [4usize, 6, 8]
        .iter()
        .flat_map(|&d| {
            let fp = Fingerprinter::new(m, PrimeField::standard(), d)
                .unwrap()
                .with_constant(Symbol::PI, 101);
            let other = fp.with_seed(77).unwrap().with_constant(Symbol::PI, 101);
            [fp, other]
        })
        .collect();
    let (mut compared, mut changed) = (0, 0);
    for e in store.entries() {
        let mut classes = e.leg_classes(fields).unwrap();
        if e.role == Role::Tree {
            classes.retain(|c| is_vertex_class(fields, c));
        }
        for cls in classes {
            for (k, f) in &e.laurent {
                let rule = vertex_rule(m, f, &cls, &[], Eliminate::None).unwrap();
                let keep: Vec<Atom> = rule
                    .legs
                    .iter()
                    .flat_map(|l| l.labels.iter().cloned())
                    .collect();
                let after = readable_form(m, &rule.value, &keep).unwrap();
                changed += usize::from(after != rule.value);
                for (n, fp) in fps.iter().enumerate() {
                    let smp = fp.samples(&cls, 3, n as u64).unwrap();
                    let a = fp.evaluate(&rule.value, &smp).unwrap();
                    let b = fp.evaluate(&after, &smp).unwrap();
                    assert_eq!(a, b, "{} {cls:?} {k:?} D = {}", e.name, fp.dimension());
                }
                compared += 1;
            }
        }
    }
    (compared, changed)
}

#[test]
#[ignore = "over 60 s: every vertex rule of three stores"]
fn the_dirac_normalisation_changes_no_value() {
    let one = model("sm_one_family");
    let (n1, c1) = check(&one, &frozen_store(&one));
    let (n2, c2) = check(&one, &order_two_store(&one));
    let three = model("sm");
    let (n3, c3) = check(&three, &frozen_store(&three));
    println!(
        "rules compared: one family {n1} ({c1} changed in form), order 2 {n2} ({c2}), three families {n3} ({c3})"
    );
    assert!(
        n1 >= 290 && n2 >= 140 && n3 >= 290 && c1 > 200 && c3 > 200,
        "{n1} {c1} {n2} {n3} {c3}"
    );
}

#[test]
fn a_wrong_projector_rule_is_caught_by_the_evaluator() {
    // negative control of the comparison: PL gamma -> gammabar PL (a wrong move) changes the value
    let m = model("sm_one_family");
    let h = heads();
    let legs = feynkit_renorm::functional::standard_legs(m.fields(), &["Ebar", "E", "B"]).unwrap();
    let (s, t, mu) = (
        legs[0].labels[0].clone(),
        legs[1].labels[0].clone(),
        legs[2].labels[0].clone(),
    );
    let mid = feynkit_renorm::functional::label(&feynkit_renorm::fields::Space::Spinor, 4242);
    let right = h.pl.call((&s, &mid)) * h.gamma.call((&mu, &mid, &t));
    let keep: Vec<Atom> = legs.iter().flat_map(|l| l.labels.iter().cloned()).collect();
    let normalised = readable_form(&m, &right, &keep).unwrap();
    let wrong = h.gammabar.call((&mu, &s, &mid)) * h.pl.call((&mid, &t));
    let fp = Fingerprinter::new(&m, PrimeField::standard(), 6).unwrap();
    let smp = fp.samples(&["Ebar", "E", "B"], 3, 0).unwrap();
    let (a, b, c) = (
        fp.evaluate(&right, &smp).unwrap(),
        fp.evaluate(&normalised, &smp).unwrap(),
        fp.evaluate(&wrong, &smp).unwrap(),
    );
    assert_eq!(a, b);
    assert_ne!(a, c);
    assert_ne!(normalised, right, "the normalisation moved the projector");
}
