//! The joint fits on the flavoured model `sm_ng`: the refusal of the numeric multiplicity kept for `sm`, the
//! `N_g` support bound and `OutOfSupport`, `NonHermitianFit` (planted: a Yukawa vertex without its adjoint
//! half; anti-hermitian data) and the commutator direction `i(AB - BA)` of a Q current (accepted and
//! recovered exactly), the zero fields of a symbolic context after its reconstructions.

mod ng_fits_support;
mod support;

use std::collections::BTreeSet;

use feynkit_renorm::{
    bases::{all_order_basis_on, attach, candidates},
    classes::canonical,
    exact::{PrimeSequence, ZeroFields},
    functional::{Density, LocalFunctional},
    matching::combine,
    orders::{ClassSelection, FitOptions, OrderError, all_order, elements, match_local},
    readout::Readout,
    spec::Model,
};
use ng_fits_support::*;
use symbolica::atom::Atom;

/// `sm` keeps its refusal (numeric multiplicity 3: Cayley-Hamilton), with a message that says so; `sm_ng`
/// is admitted; the zero fields of a symbolic context come after its reconstructions' window
/// (`orders::step_zero_fields`), the numeric route keeps the standard pair.
#[test]
fn the_all_order_refusal_is_lifted_for_the_symbolic_model_only() {
    let sm = Model::builtin("sm").unwrap();
    let ctx = context(&sm, 2);
    let e = all_order(&ctx, 0).unwrap_err().to_string();
    assert!(
        e.contains("numeric multiplicity 3") && e.contains("Cayley-Hamilton"),
        "{e}"
    );
    let one = Model::builtin("sm_one_family").unwrap();
    assert_eq!(
        context(&one, 2).zero_fields().primes(),
        ZeroFields::standard().primes()
    );
    let ng = sm_ng(1);
    let c = context(&ng, 1);
    // the step's zero fields of a symbolic model: after the reconstructions' window (positions 8, 9)
    assert_eq!(
        c.zero_fields().primes(),
        ZeroFields::after_reconstruction(8).primes()
    );
    let p8 = PrimeSequence::standard().nth(8).unwrap().p();
    assert_eq!(c.zero_fields().primes()[0], p8);
    assert_eq!(c.space.multiplicity_axis().map(|(_, l)| l), Some(Some(1)));
}

/// A Yukawa vertex `y_u` (class `Qbar U Hdag`) without its adjoint half is refused
/// `NonHermitianFit` on the hermitian columns of the order-1 flavoured basis; the vertex WITH its
/// adjoint half is accepted, with real coefficients, and recovered by value.
#[test]
fn a_yukawa_vertex_without_its_adjoint_half_is_refused_non_hermitian() {
    let ng = sm_ng(1);
    let ctx = context(&ng, 1);
    let lead = canonical(&ng, &class(&["Qbar", "U", "Hdag"]));
    let basis = all_order_basis_on(&ng, 0, 1, Some(std::slice::from_ref(&lead))).unwrap();
    let els = elements(&basis);
    let unit: Vec<Vec<String>> = {
        let s: BTreeSet<Vec<String>> = els.iter().flat_map(|e| e.classes.clone()).collect();
        s.into_iter().collect()
    };
    assert_eq!(unit.len(), 2, "the class and its conjugate");
    let mut vertex = None;
    candidates(&ng, &lead, 0, &[], &mut |mono| {
        let m = attach(&ng, true, &mono, &chain(word(&[("y_u", false)])))?;
        let f = LocalFunctional::integrate(Density::from_monomials(ng.fields(), [m])?)?;
        if f.is_zero() {
            return Ok(true);
        }
        vertex = Some(f);
        Ok(false)
    })
    .unwrap();
    let vertex = vertex.unwrap();
    let c = monomial(&ctx, &vertex, 0);
    let half = scale(&ng, &vertex, &c);
    let adjoint =
        LocalFunctional::integrate(half.density().conjugate(ng.fields()).unwrap()).unwrap();
    let whole = sum(&[&half, &adjoint]);
    let sel = ClassSelection::subset(&unit, "the planted Yukawa unit");
    let ro = [Readout::kf(0, 1).unwrap()];
    let opts = FitOptions::default();
    let refused = match_local(&ctx, &pole_data(&ng, 1, &half), &ro, &els, &sel, &opts);
    match refused {
        Err(OrderError::NonHermitianFit(c)) => {
            eprintln!("refused: {} {}", c.element, c.word);
        }
        other => panic!("expected NonHermitianFit, got {other:?}"),
    }
    let ok = match_local(&ctx, &pole_data(&ng, 1, &whole), &ro, &els, &sel, &opts).unwrap();
    let coeffs = ok.coefficients();
    assert!(
        coeffs
            .values()
            .flat_map(|p| p.values())
            .all(|c| c.im.is_zero())
    );
    let fitted = combine(&ctx, &els, coeffs).unwrap();
    assert!(
        equal_by_value(&ng, &fitted, &whole, &unit),
        "the vertex and its adjoint recovered"
    );
}

/// The hermitian commutator direction `i(AB - BA)` of the Q current `Qbar Q B` with a real coupling
/// monomial is ACCEPTED (real coefficients, the imaginary-pair column) and recovered exactly by value;
/// the same data times `i` (anti-hermitian) is refused `NonHermitianFit`.
#[test]
fn the_commutator_direction_of_a_q_current_is_accepted_and_recovered_at_order_two() {
    let ng = sm_ng(2);
    let ctx = context(&ng, 2);
    let lead = canonical(&ng, &class(&["Qbar", "Q", "B"]));
    let basis = all_order_basis_on(&ng, 0, 2, Some(std::slice::from_ref(&lead))).unwrap();
    let els = elements(&basis);
    let (h, _) = commutator_directions(&ng, &lead);
    let c = monomial(&ctx, &h, 0);
    let data = scale(&ng, &h, &c);
    let sel = ClassSelection::subset(std::slice::from_ref(&lead), "the planted Q current");
    let ro = [Readout::kf(0, 1).unwrap()];
    let opts = FitOptions::default();
    let ok = match_local(&ctx, &pole_data(&ng, 2, &data), &ro, &els, &sel, &opts).unwrap();
    let coeffs = ok.coefficients();
    let used: Vec<&String> = coeffs
        .iter()
        .filter(|(_, p)| !p.is_empty())
        .map(|(n, _)| n)
        .collect();
    assert!(!used.is_empty());
    let fitted = combine(&ctx, &els, coeffs).unwrap();
    assert!(
        equal_by_value(&ng, &fitted, &data, std::slice::from_ref(&lead)),
        "i(AB - BA) recovered"
    );
    let minus_used = els
        .iter()
        .zip(&basis.elements)
        .any(|(e, b)| b.kind == "hermitian-" && coeffs.get(&e.name).is_some_and(|p| !p.is_empty()));
    assert!(
        minus_used,
        "the imaginary-pair column carries the commutator"
    );
    let anti = scale(&ng, &data, &Atom::i());
    match match_local(&ctx, &pole_data(&ng, 2, &anti), &ro, &els, &sel, &opts) {
        Err(OrderError::NonHermitianFit(_)) => {}
        other => panic!("expected NonHermitianFit, got {other:?}"),
    }
}

/// The `N_g` axis per element: at order 1 the element `B B Tr(y_u y_u^dag)` (one trace) takes `N_g^0`
/// only: data `N_g x` it are refused `OutOfSupport`; `N_g x B B` (no trace) is accepted and
/// recovered.
#[test]
fn n_g_beyond_l_minus_the_traces_is_refused_out_of_support() {
    let ng = sm_ng(1);
    let ctx = context(&ng, 1);
    let lead = canonical(&ng, &class(&["B", "B"]));
    let basis = all_order_basis_on(&ng, 0, 1, Some(std::slice::from_ref(&lead))).unwrap();
    let els = elements(&basis);
    let traced = basis
        .elements
        .iter()
        .find(|e| {
            e.flavour
                .as_ref()
                .is_some_and(|s| s.to_string() == "Tr(y_u y_u^dag)")
        })
        .expect("B B Tr(y_u y_u^dag)");
    let plain = basis
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().is_some_and(|s| s.degree() == 0) && e.form == 'b')
        .expect("B B");
    let sel = ClassSelection::subset(std::slice::from_ref(&lead), "the planted B B unit");
    let ro = [Readout::kf(0, 1).unwrap()];
    let opts = FitOptions::default();
    let bad = scale(
        &ng,
        &traced.functional,
        &monomial(&ctx, &traced.functional, 1),
    );
    match match_local(&ctx, &pole_data(&ng, 1, &bad), &ro, &els, &sel, &opts) {
        Err(OrderError::OutOfSupport { elements, .. }) => eprintln!("refused: {elements:?}"),
        other => panic!("expected OutOfSupport, got {other:?}"),
    }
    let good = scale(
        &ng,
        &plain.functional,
        &monomial(&ctx, &plain.functional, 1),
    );
    let ok = match_local(&ctx, &pole_data(&ng, 1, &good), &ro, &els, &sel, &opts).unwrap();
    let fitted = combine(&ctx, &els, ok.coefficients()).unwrap();
    assert!(
        equal_by_value(&ng, &fitted, &good, &[lead]),
        "N_g B B recovered"
    );
}

