//! The native flavoured all-order basis of `sm_ng` per loop order and its classes against the one-family
//! classes per ghost sector.

mod ng_fits_support;
mod support;

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::{
    bases::{
        AllOrderBasis, BasisForms, MARGIN, all_order_basis, all_order_basis_at,
        all_order_basis_on, one_generation, shift_gauge_sources,
    },
    classes::{all_order_classes, canonical, leg_classes},
    exact::PrimeField,
    fields::FieldKind,
    flavour::independent_columns,
    functional::LocalFunctional,
    orders::{ClassSelection, model_fit_classes, run_classes_of_model},
    spec::Model,
};
use ng_fits_support::*;
use symbolica::atom::AtomCore;

// ------------------------------------------------------------------------------ the basis

/// The one-family numeric route is unchanged: `all_order_basis_at` of `sm_one_family` at loop order 2
/// is `all_order_basis` (the order has no effect without flavour): the golden manifest hash.
#[test]
fn the_one_family_all_order_basis_is_unchanged_by_the_order_argument() {
    use sha2::{Digest, Sha256};
    let model = Model::builtin("sm_one_family").unwrap();
    let mut basis = all_order_basis_at(&model, 0, 2).unwrap();
    assert!(basis.elements.iter().all(|e| e.flavour.is_none()));
    let doc = support::json("bases/sm_one_family_all_order_g0.json.gz");
    let oracle: Vec<(String, String, LocalFunctional)> = doc["elements"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| {
            (
                e["name"].as_str().unwrap().to_owned(),
                e["digest"].as_str().unwrap().to_owned(),
                LocalFunctional::from_oracle(model.fields(), e["density"].as_str().unwrap())
                    .unwrap(),
            )
        })
        .collect();
    basis.pin(&model, &oracle).unwrap();
    let golden = support::json("golden/all_order_manifest_sm_one_family.json");
    let hash: String = Sha256::digest(basis.manifest_text().as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    assert_eq!(hash, golden["ghost_0"]["hash"].as_str().unwrap());
}

/// The order-1 basis of ghost number `g`: the elements whose structure is the lowest of their unit
/// without a trace (the identity chains; the one letter of a Yukawa class) ARE the one-family basis:
/// mapped to one generation they pin element by element to the one-family fixtures (exact values, the
/// golden names, the golden manifest hash once the flavour fields are cleared); no column twice (full
/// rank on the second prime); every gauge-source column shifted ONCE (its part without antighost,
/// shifted, is the element), with at least one element that carries the derivative-antighost term.
fn one_generation_part(g: i32) {
    use sha2::{Digest, Sha256};
    let ng = sm_ng(1);
    let free = one_generation(&ng).unwrap();
    let basis = all_order_basis_at(&ng, g, 1).unwrap();
    assert!(basis.elements.iter().all(|e| e.flavour.is_some()));
    // no duplicate column: independent on the second prime (per unit: the units live on disjoint classes)
    let mut units: BTreeMap<Vec<Vec<String>>, Vec<LocalFunctional>> = BTreeMap::new();
    for e in &basis.elements {
        units
            .entry(e.classes.clone())
            .or_default()
            .push(e.functional.clone());
    }
    let fs: Vec<LocalFunctional> = basis
        .elements
        .iter()
        .map(|e| e.functional.clone())
        .collect();
    let mut texts = BTreeSet::new();
    for f in &fs {
        assert!(!f.is_zero());
        assert!(
            texts.insert(f.density().expression().to_canonical_string()),
            "a repeated column"
        );
        assert!(
            !texts.contains(&(-f.density().expression()).to_canonical_string()),
            "a column and its negative"
        );
    }
    // the single shift of the gauge sources
    let antighost = |c: &Vec<String>| {
        c.iter().any(|n| {
            ng.fields()
                .get(n)
                .is_some_and(|i| i.kind == FieldKind::Antighost)
        })
    };
    let mut shifted = 0;
    for e in &basis.elements {
        let parts = e.functional.by_class().unwrap();
        if !parts.keys().any(antighost) {
            continue;
        }
        shifted += 1;
        let bare: Vec<&LocalFunctional> = parts
            .iter()
            .filter(|(c, _)| !antighost(c))
            .map(|(_, f)| f)
            .collect();
        let again = shift_gauge_sources(&ng, &sum(&bare)).unwrap();
        let cls = e.functional.leg_classes(ng.fields()).unwrap();
        assert!(
            equal_by_value(&ng, &again, &e.functional, &cls),
            "{}: not shifted once",
            e.name
        );
    }
    if g == 0 {
        assert!(
            shifted > 0,
            "no gauge-source column with its antighost term"
        );
    }
    // the one-generation part: per unit the words of the LOWEST degree without a trace (the identity
    // chains, or the one letter a Yukawa class needs), letters set to one at one generation
    let mut lowest: BTreeMap<Vec<Vec<String>>, usize> = BTreeMap::new();
    for e in &basis.elements {
        let st = e.flavour.as_ref().unwrap();
        if st.traces.is_empty() {
            let d = lowest.entry(e.classes.clone()).or_insert(usize::MAX);
            *d = (*d).min(st.degree());
        }
    }
    let mut part = AllOrderBasis {
        ghost_number: g,
        hermitian: g == 0,
        elements: Vec::new(),
        pinned: false,
        forms: BasisForms::All,
        targets: BTreeMap::new(),
    };
    for e in &basis.elements {
        let st = e.flavour.as_ref().unwrap();
        if !st.traces.is_empty() || st.degree() != lowest[&e.classes] {
            continue;
        }
        assert!(st.chains.iter().all(|c| c.1.len() <= 1), "{}: {st}", e.name);
        let mut e = e.clone();
        e.functional = to_one_generation(&ng, &free, &e.functional);
        e.flavour = None;
        e.flavour_legs.clear();
        part.elements.push(e);
    }
    let doc = support::json(&format!("bases/sm_one_family_all_order_g{g}.json.gz"));
    let oracle: Vec<(String, String, LocalFunctional)> = doc["elements"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| {
            (
                e["name"].as_str().unwrap().to_owned(),
                e["digest"].as_str().unwrap().to_owned(),
                LocalFunctional::from_oracle(free.fields(), e["density"].as_str().unwrap())
                    .unwrap(),
            )
        })
        .collect();
    let golden = support::json("golden/all_order_manifest_sm_one_family.json");
    let manifest = &golden[format!("ghost_{g}")];
    let want: Vec<String> = manifest["elements"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p[0].as_str().unwrap().to_owned())
        .collect();
    assert_eq!(part.len(), want.len(), "ghost {g}: the one-generation part");
    part.pin(&free, &oracle).unwrap();
    assert_eq!(part.names(), want, "ghost {g}: names");
    let hash: String = Sha256::digest(part.manifest_text().as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    assert_eq!(
        hash,
        manifest["hash"].as_str().unwrap(),
        "ghost {g}: manifest hash"
    );
    for (unit, us) in &units {
        assert_eq!(
            rank_on(&ng, us, unit, us.len() + MARGIN),
            us.len(),
            "ghost {g}: a dependent column in {unit:?}"
        );
    }
    eprintln!(
        "ghost {g}: {} flavoured elements, {} in the one-generation part, {shifted} shifted",
        basis.len(),
        part.len()
    );
}

#[test]
fn the_one_generation_part_of_the_order_one_basis_is_the_one_family_basis_g0() {
    one_generation_part(0);
}

#[test]
#[ignore = "over 60 s: the flavoured ghost-number-1 basis of order 1"]
fn the_one_generation_part_of_the_order_one_basis_is_the_one_family_basis_g1() {
    one_generation_part(1);
}


/// The basis at order 2 on the Q current `Qbar Q B` (`sm_ng` at the order-2 sampling minimum): both
/// real directions of a commutator, `i(AB - BA)` and `AB + BA` (`A = y_u y_u^dag`, `B = y_d y_d^dag`),
/// lie in the span of the flavoured basis; the commutator is NOT in the span of the `hermitian+`
/// columns (it needs the imaginary-pair column); no column twice; the self-adjoint identity word has a
/// zero minus piece (never offered).
#[test]
fn the_order_two_basis_of_a_q_current_carries_both_real_directions_of_a_commutator() {
    let ng = sm_ng(2);
    let lead = canonical(&ng, &class(&["Qbar", "Q", "B"]));
    let basis = all_order_basis_on(&ng, 0, 2, Some(std::slice::from_ref(&lead))).unwrap();
    assert!(!basis.is_empty());
    let classes: Vec<Vec<String>> = {
        let s: BTreeSet<Vec<String>> = basis
            .elements
            .iter()
            .flat_map(|e| e.classes.clone())
            .collect();
        s.into_iter().collect()
    };
    assert_eq!(classes, vec![lead.clone()], "a self-conjugate unit");
    let barred: Vec<LocalFunctional> = basis
        .elements
        .iter()
        .filter(|e| e.form == 'b')
        .map(|e| e.functional.clone())
        .collect();
    let plus: Vec<LocalFunctional> = basis
        .elements
        .iter()
        .filter(|e| e.form == 'b' && e.kind == "hermitian+")
        .map(|e| e.functional.clone())
        .collect();
    let (h, s) = commutator_directions(&ng, &lead);
    let rows = barred.len() + MARGIN;
    let p = PrimeField::second();
    let rank = |fs: &[LocalFunctional]| {
        independent_columns(&p, &columns(&ng, &p, 4, fs, &classes, rows)).len()
    };
    let r = rank(&barred);
    assert_eq!(r, barred.len(), "the barred columns are independent");
    let with = |x: &LocalFunctional, base: &[LocalFunctional]| {
        let mut v = base.to_vec();
        v.push(x.clone());
        rank(&v)
    };
    assert_eq!(with(&h, &barred), r, "i(AB - BA) is in the span");
    assert_eq!(with(&s, &barred), r, "AB + BA is in the span");
    assert_eq!(
        with(&h, &plus),
        rank(&plus) + 1,
        "i(AB - BA) needs a hermitian- column"
    );
    // hermitian: H^dag = H by value
    let hdag = LocalFunctional::integrate(h.density().conjugate(ng.fields()).unwrap()).unwrap();
    assert!(
        equal_by_value(&ng, &h, &hdag, &classes),
        "i(AB - BA) is hermitian"
    );
    // no column twice; the whole unit independent in D = 8, 10
    let fs: Vec<LocalFunctional> = basis
        .elements
        .iter()
        .map(|e| e.functional.clone())
        .collect();
    assert_eq!(
        rank_on(&ng, &fs, &classes, fs.len() + MARGIN),
        fs.len(),
        "a dependent column"
    );
    let words: BTreeSet<String> = basis
        .elements
        .iter()
        .map(|e| e.flavour.as_ref().unwrap().to_string())
        .collect();
    // the self-conjugate class takes ONE of {s, s^dag} (its hermitian pieces span both): BA, the first
    let (ab, ba) = (
        "[y_u y_u^dag y_d y_d^dag]_(0,0)",
        "[y_d y_d^dag y_u y_u^dag]_(0,0)",
    );
    assert!(words.contains(ba) && !words.contains(ab), "{words:?}");
    eprintln!(
        "Qbar Q B at order 2: {} elements, {} barred, words {}",
        basis.len(),
        barred.len(),
        words.len()
    );
}

// ------------------------------------------------------------------------------ the classes

/// The class enumeration of `sm_ng` (through the Yukawa letters, at the sampling sizes of loop orders
/// 1 and 2) equals the one-family enumeration per ghost sector, as SETS OF FIELD MULTISETS (not
/// totals): the fit classes (256 = 85 + 171 at ghost numbers 0 and 1), the ghost-2 classes of the
/// Wess-Zumino image, the leg classes and the all-order classes with their sterile variants; the
/// run's class guard accepts the one-family list for `sm_ng`.
#[test]
fn the_classes_of_sm_ng_are_the_one_family_classes_per_ghost_sector() {
    let one = Model::builtin("sm_one_family").unwrap();
    let multisets = |m: &Model, cs: Vec<Vec<String>>| -> BTreeSet<Vec<String>> {
        cs.into_iter()
            .map(|c| {
                let mut c = canonical(m, &c);
                c.sort();
                c
            })
            .collect()
    };
    let mut totals = BTreeMap::new();
    for l in [1, 2] {
        let ng = sm_ng(l);
        for g in [0, 1, 2] {
            let a = model_fit_classes(&ng, g).unwrap();
            let b = model_fit_classes(&one, g).unwrap();
            assert_eq!(
                a.len(),
                multisets(&ng, a.clone()).len(),
                "ghost {g}: a class twice"
            );
            assert_eq!(
                multisets(&ng, a.clone()),
                multisets(&one, b.clone()),
                "l = {l}, ghost {g}: fit classes"
            );
            let la: Vec<Vec<String>> = leg_classes(&ng, g, None, false, None)
                .unwrap()
                .into_iter()
                .map(|c| c.fields)
                .collect();
            let lb: Vec<Vec<String>> = leg_classes(&one, g, None, false, None)
                .unwrap()
                .into_iter()
                .map(|c| c.fields)
                .collect();
            assert_eq!(
                multisets(&ng, la),
                multisets(&one, lb),
                "l = {l}, ghost {g}: leg classes"
            );
            let variants = |m: &Model| -> BTreeSet<(Vec<String>, Vec<String>)> {
                all_order_classes(m, g)
                    .unwrap()
                    .into_iter()
                    .map(|(c, v)| {
                        let (mut c, mut v) = (c, v);
                        c.sort();
                        v.sort();
                        (c, v)
                    })
                    .collect()
            };
            assert_eq!(
                variants(&ng),
                variants(&one),
                "l = {l}, ghost {g}: all-order classes and sterile variants"
            );
            assert_eq!(
                run_classes_of_model(&ng, g, Some(&b)).unwrap(),
                ClassSelection::Enumeration,
                "l = {l}, ghost {g}: the one-family list handed to an sm_ng run"
            );
            totals.insert((l, g), a.len());
        }
    }
    for l in [1, 2] {
        assert_eq!(
            totals[&(l, 0)] + totals[&(l, 1)],
            256,
            "l = {l}: {totals:?}"
        );
    }
    eprintln!("class counts (l, ghost) -> n: {totals:?}");
}


/// The old one-generation `all_order_basis` of a sampled `sm_ng` stays the one-generation form while
/// `all_order_basis_at` is flavoured.
#[test]
fn all_order_basis_keeps_the_one_generation_form() {
    let ng = sm_ng(1);
    let lead = class(&["B", "B"]);
    let flavoured = all_order_basis_on(&ng, 0, 1, Some(&[lead])).unwrap();
    assert!(
        flavoured
            .elements
            .iter()
            .any(|e| e.flavour.as_ref().is_some_and(|s| s.degree() > 0))
    );
    let one = all_order_basis(&ng, 0).unwrap();
    assert!(one.elements.iter().all(|e| e.flavour.is_none()));
}

