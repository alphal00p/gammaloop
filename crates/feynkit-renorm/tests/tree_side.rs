//! The tree side of the order-`l` identities, `T_L`, the remainders formed
//! from functionals and the checks C6, C10 (b), C11 on a store of
//! functionals, each with a planted violation that must fail.

mod action_support;

use std::collections::BTreeMap;

use action_support::{monomial, scaled};
use feynkit_renorm::{
    brst::Brst,
    fields::Space,
    functional::{LocalFunctional, Occurrence, fresh, heads},
    remainders::{BstarError, ClassKey},
    spec::Model,
    store::OrderStore,
    tree_side::{
        FunctionalChannels, TREE_SIDE_RULE, TreeSeries, check_prefix, check_stored_identities,
        check_tree_parts, chiral_component, eps_coefficients, formation_keys, ghost0_entries,
        ghost1_entries, tree_classes, tree_classes_counted, tree_series,
    },
};
use symbolica::{atom::Atom, domains::rational::Rational};

fn model() -> Model {
    Model::builtin("sm_one_family").unwrap()
}

fn q(n: i64, d: i64) -> Atom {
    Atom::num(Rational::new(n, d))
}

/// `Qbar c gamma^mu d_mu Q` with the Lorentz head `head` (barred, hatted).
fn kinetic(m: &Model, head: symbolica::atom::Symbol, c: Atom) -> LocalFunctional {
    let lq: Vec<Atom> = m
        .fields()
        .field("Q")
        .unwrap()
        .slots
        .iter()
        .map(|s| fresh(&s.space))
        .collect();
    let (sb, u) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    let mu = fresh(&Space::Lorentz);
    let mut qbar = vec![sb.clone()];
    qbar.extend(lq[1..].iter().cloned());
    let mut qq = vec![u.clone()];
    qq.extend(lq[1..].iter().cloned());
    monomial(
        m,
        c * Atom::i() * head.call((&mu, &sb, &u)),
        vec![
            Occurrence::new("Qbar", qbar),
            Occurrence::new("Q", qq).with_derivatives(vec![mu]),
        ],
    )
}

fn add(a: &LocalFunctional, b: &LocalFunctional) -> LocalFunctional {
    LocalFunctional::integrate(a.density() + b.density()).unwrap()
}

fn rational(keys: impl IntoIterator<Item = (ClassKey, LocalFunctional)>) -> FunctionalChannels {
    BTreeMap::from([("1".to_owned(), keys.into_iter().collect())])
}

/// The hatted kinetic term and its `b_d` image (ghost number 1, hatted).
fn pieces(m: &Model, brst: &Brst) -> (LocalFunctional, LocalFunctional) {
    feynkit_renorm::certificate::bd_prunes_not_carried("tests/tree_side.rs:pieces", || {
        Ok::<_, std::convert::Infallible>(pieces_body(m, brst))
    })
    .unwrap()
}

/// The body of `pieces`, inside its not-carried scope (a non-closing entry).
fn pieces_body(m: &Model, brst: &Brst) -> (LocalFunctional, LocalFunctional) {
    let khat = kinetic(m, heads().gammahat, Atom::num(1));
    let img = brst.bd_image(&khat).unwrap();
    assert!(!img.is_zero());
    (khat, img)
}

#[test]
fn the_tree_side_expands_d_against_the_poles_and_t_l_lists_its_classes() {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/tree_side.rs:the_tree_side_expands_d_against_the_poles_and_t_l_lists_its_classes",
        || {
            the_tree_side_expands_d_against_the_poles_and_t_l_lists_its_classes_body();
            Ok::<(), std::convert::Infallible>(())
        },
    )
    .unwrap();
}

/// The body of `the_tree_side_expands_d_against_the_poles_and_t_l_lists_its_classes`, inside its not-carried scope
/// (a non-closing entry).
fn the_tree_side_expands_d_against_the_poles_and_t_l_lists_its_classes_body() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model();
    let brst = Brst::new(&m);
    let (khat, img) = pieces(&m, &brst);
    let store = OrderStore::new("sm_one_family", 3).unwrap();
    // (d - 4) Khat / eps: no pole; -2 b_d Khat at eps^0
    let c1 = scaled(&m, &khat, &(Atom::var(heads().d) - Atom::num(4)));
    let series = tree_series(
        &m,
        &brst,
        1,
        &store,
        Some(&BTreeMap::from([(1, c1)])),
        None,
        2,
    )
    .unwrap();
    assert_eq!(series.terms.keys().copied().collect::<Vec<_>>(), vec![0]);
    let want = scaled(&m, &img, &Atom::num(-2));
    let diff = LocalFunctional::integrate(series.terms[&0].density() - want.density()).unwrap();
    assert_eq!(
        feynkit_renorm::orders::certified_zero(&m, &diff)
            .unwrap()
            .agreed(),
        Some(true)
    );
    // d = 4 in the coefficient: nothing
    let c4 = scaled(&m, &khat, &Atom::num(0));
    let plain = tree_series(
        &m,
        &brst,
        1,
        &store,
        Some(&BTreeMap::from([(1, c4)])),
        None,
        2,
    )
    .unwrap();
    assert!(plain.terms.is_empty());
    // without d: the pole of b_d Khat stays at eps^-1
    let pole = tree_series(
        &m,
        &brst,
        1,
        &store,
        Some(&BTreeMap::from([(1, khat.clone())])),
        None,
        2,
    )
    .unwrap();
    assert!(pole.terms.contains_key(&-1));
    // T_L: ghost-number-1 classes only, and the class of b_d Khat
    let t1 = tree_classes(&m, &series, 1, 3).unwrap();
    assert!(!t1.is_empty());
    // the tree side's own zero decisions are counted in the run record, apart
    // from the fits' (`tree side: <rule>`): one per non-trivial zero test
    let mut counts = feynkit_renorm::dirac_basis::ZeroDecisionCounts::default();
    assert_eq!(
        tree_classes_counted(&m, &series, 1, 3, &mut counts).unwrap(),
        t1
    );
    let tree_side: usize = counts
        .by_rule
        .iter()
        .filter(|(k, _)| k.starts_with(TREE_SIDE_RULE))
        .map(|(_, n)| *n)
        .sum();
    assert!(tree_side >= t1.len(), "{counts:?}");
    assert_eq!(
        tree_side,
        counts.by_rule.values().sum::<usize>(),
        "{counts:?}"
    );
    let fields = m.fields();
    for c in &t1 {
        let g: i32 = c
            .iter()
            .map(|x| fields.field(x).unwrap().ghost_number)
            .sum();
        assert_eq!(g, 1, "{c:?}");
    }
    let mut want_classes = img.leg_classes(fields).unwrap();
    want_classes.iter_mut().for_each(|c| c.sort());
    let mut got: Vec<Vec<String>> = t1
        .iter()
        .map(|c| {
            let mut c = c.clone();
            c.sort();
            c
        })
        .collect();
    got.sort();
    want_classes.sort();
    assert_eq!(got, want_classes);
    // a tree shallower than T - L is refused; an empty tree has no class
    let shallow = TreeSeries {
        upto: 1,
        ..series.clone()
    };
    assert!(
        matches!(tree_classes(&m, &shallow, 1, 3), Err(BstarError::Input(e)) if e.contains("eps^1 only"))
    );
    assert!(
        tree_classes(
            &m,
            &TreeSeries {
                terms: BTreeMap::new(),
                upto: 2
            },
            1,
            3
        )
        .unwrap()
        .is_empty()
    );
    // the four-dimensional part at eps^0 does not count: b_d of the barred kinetic term
    let kbar = kinetic(&m, heads().gammabar, Atom::num(1));
    let four = TreeSeries {
        terms: BTreeMap::from([(0, brst.bd_image(&kbar).unwrap())]),
        upto: 2,
    };
    assert!(!four.terms[&0].is_zero());
    assert!(tree_classes(&m, &four, 1, 3).unwrap().is_empty());
    // ... but at eps^1 it does
    let deep = TreeSeries {
        terms: BTreeMap::from([(1, brst.bd_image(&kbar).unwrap())]),
        upto: 2,
    };
    assert!(!tree_classes(&m, &deep, 1, 3).unwrap().is_empty());
    // a non-polynomial d is refused
    let bad = scaled(
        &m,
        &khat,
        &(Atom::num(1) / (Atom::var(heads().d) - Atom::num(2))),
    );
    assert!(eps_coefficients(&m, &bad, 0).is_err());
}

/// Order 1, target 3: the ghost-1 entries from functionals; C10 (b) passes on
/// them and fails on a planted wrong tree coefficient and a planted wrong
/// `hatDelta1` key; a failing pole identity and `P D_0 != 0` are refused.
#[test]
fn ghost_one_remainders_from_functionals_and_c10_b() {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/tree_side.rs:ghost_one_remainders_from_functionals_and_c10_b",
        || {
            ghost_one_remainders_from_functionals_and_c10_b_body();
            Ok::<(), std::convert::Infallible>(())
        },
    )
    .unwrap();
}

/// The body of `ghost_one_remainders_from_functionals_and_c10_b`, inside its not-carried scope (a non-closing entry).
fn ghost_one_remainders_from_functionals_and_c10_b_body() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model();
    let brst = Brst::new(&m);
    let (khat, img) = pieces(&m, &brst);
    let fields = m.fields();
    let empty = OrderStore::new("sm_one_family", 3).unwrap();
    let tree = tree_series(
        &m,
        &brst,
        1,
        &empty,
        Some(&BTreeMap::from([(1, khat.clone())])),
        None,
        2,
    )
    .unwrap();
    let pole = tree.terms[&-1].clone();
    let three = scaled(&m, &img, &Atom::num(3));
    let keys = rational([
        ((0, 1), scaled(&m, &pole, &Atom::num(-1))),
        ((1, 1), three.clone()),
        ((2, 1), scaled(&m, &img, &q(1, 7))),
    ]);
    let entries = ghost1_entries(&m, &keys, &tree, 1, 3).unwrap();
    let names: Vec<&str> = entries.iter().map(|e| e.name.as_str()).collect();
    assert_eq!(names, ["hatDelta1", "Lambda1"]);
    let mut store = OrderStore::new("sm_one_family", 3).unwrap();
    for e in entries.clone() {
        store.add(e).unwrap();
    }
    let classes = img.leg_classes(fields).unwrap();
    store.record_classes("hatDelta1", &classes, fields).unwrap();
    let trees = BTreeMap::from([(1, tree.clone())]);
    check_tree_parts(&m, &store, &trees).unwrap();
    check_stored_identities(&m, &store).unwrap();
    // planted: the tree coefficient at eps^1 changed
    let mut wrong = tree.clone();
    wrong.terms.insert(1, scaled(&m, &img, &q(1, 5)));
    let err = check_tree_parts(&m, &store, &BTreeMap::from([(1, wrong)])).unwrap_err();
    assert!(
        matches!(&err, BstarError::Coverage(e) if e.contains("key (1, 0)") && e.contains("C10 (b)")),
        "{err}"
    );
    // planted: hatDelta1[(2, 0)] shifted (the deepest key)
    let mut bad = OrderStore::new("sm_one_family", 3).unwrap();
    for mut e in entries.clone() {
        if e.name == "hatDelta1" {
            let v = e.coefficient((2, 0));
            let shift =
                feynkit_renorm::tree_side::with_loop_factor(&m, &scaled(&m, &img, &q(1, 5)), 1)
                    .unwrap();
            e.laurent.insert((2, 0), add(&v, &shift));
        }
        bad.add(e).unwrap();
    }
    bad.record_classes("hatDelta1", &classes, fields).unwrap();
    let err = check_tree_parts(&m, &bad, &trees).unwrap_err();
    assert!(
        matches!(&err, BstarError::Coverage(e) if e.contains("key (2, 0)")),
        "{err}"
    );
    // a missing or shallow tree side is refused, never skipped
    assert!(check_tree_parts(&m, &store, &BTreeMap::new()).is_err());
    let shallow = TreeSeries {
        upto: 1,
        ..tree.clone()
    };
    assert!(check_tree_parts(&m, &store, &BTreeMap::from([(1, shallow.clone())])).is_err());
    assert!(ghost1_entries(&m, &keys, &shallow, 1, 3).is_err());
    // the pole identity: a wrong pole key fails it
    let mut wrong_keys = keys.clone();
    wrong_keys
        .get_mut("1")
        .unwrap()
        .insert((0, 1), scaled(&m, &pole, &Atom::num(-2)));
    assert!(
        matches!(ghost1_entries(&m, &wrong_keys, &tree, 1, 3), Err(BstarError::Identity(e)) if e.contains("eps^-1"))
    );
    // P D_0: a four-dimensional loop part at (1, 1) is refused
    let kbar = kinetic(&m, heads().gammabar, Atom::num(1));
    let mut phys = keys.clone();
    phys.get_mut("1")
        .unwrap()
        .insert((1, 1), brst.bd_image(&kbar).unwrap());
    assert!(
        matches!(ghost1_entries(&m, &phys, &tree, 1, 3), Err(BstarError::Identity(e)) if e.contains("P D_0"))
    );
}

fn ghost0_store(m: &Model, keys: &FunctionalChannels, target: u32) -> OrderStore {
    let mut s = OrderStore::new("sm_one_family", target).unwrap();
    for e in ghost0_entries(m, keys, 1, target).unwrap() {
        s.add(e).unwrap();
    }
    s
}

/// C6 and C11 on stores of functionals: the formed stores pass; a planted
/// shifted `E1` fails C6 and a planted changed key fails C11.
#[test]
fn c6_and_c11_on_functional_stores() {
    let m = model();
    let y = kinetic(&m, heads().gammabar, Atom::num(1));
    let z = kinetic(&m, heads().gammahat, q(2, 3));
    let w = kinetic(&m, heads().gammabar, q(-5, 11));
    let keys = rational([
        ((0, 1), y.clone()),
        ((1, 1), z.clone()),
        ((2, 1), w.clone()),
    ]);
    let s2 = ghost0_store(&m, &keys, 2);
    let s3 = ghost0_store(&m, &keys, 3);
    check_stored_identities(&m, &s2).unwrap();
    check_stored_identities(&m, &s3).unwrap();
    check_prefix(&m, &s2, &s3).unwrap();
    check_prefix(&m, &s2, &s2).unwrap();
    assert!(check_prefix(&m, &s3, &s2).is_err());
    // planted C6: E1[(1, 0)] doubled
    let mut bad = OrderStore::new("sm_one_family", 3).unwrap();
    for mut e in s3.entries().to_vec() {
        if e.name == "E1" {
            let v = e.coefficient((1, 0));
            e.laurent.insert((1, 0), add(&v, &v));
        }
        bad.add(e).unwrap();
    }
    let err = check_stored_identities(&m, &bad).unwrap_err();
    assert!(
        matches!(&err, BstarError::Insertability(e) if e.contains("'E1', key (1, 0)") && e.contains("C6")),
        "{err}"
    );
    // planted C11: the key (2, 1) changed in the rebuilt store
    let other = rational([
        ((0, 1), y),
        ((1, 1), z),
        ((2, 1), scaled(&m, &w, &Atom::num(2))),
    ]);
    let s3b = ghost0_store(&m, &other, 3);
    let err = check_prefix(&m, &s2, &s3b).unwrap_err();
    assert!(
        matches!(&err, BstarError::Insertability(e) if e.contains("C11") && e.contains("'E1'")),
        "{err}"
    );
    // E1 without deltaS1_eta
    let mut lone = OrderStore::new("sm_one_family", 3).unwrap();
    lone.add(s3.entry("E1").unwrap().clone()).unwrap();
    assert!(check_stored_identities(&m, &lone).is_err());
    // no entry is written for T <= L
    assert!(ghost0_entries(&m, &keys, 1, 1).is_err());
}

fn oracle_store(m: &Model) -> OrderStore {
    let raw = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/antighost/sm_t2_store.json.gz"
    ))
    .unwrap();
    let mut text = String::new();
    std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(&raw[..]), &mut text).unwrap();
    OrderStore::from_json(m, &text).unwrap()
}

/// The oracle's one-family store at target 2 (its driver, fitted in D = 6):
/// C6 and C11 pass on it; the tree side computed here (`b_d` of its
/// `deltaS1` with `d = 4 - 2 eps` and of its `DeltaS1`) equals the tree part
/// of its `hatDelta1` at `eps^0` on all 170 recorded classes (C10 (b) with the
/// tree's `eps^1` coefficient left out: the store predates the window
/// `0 <= n <= T - L` and holds no `(1, 0)` key); the full tree side has an
/// `eps^1` coefficient there, which C10 (b) at `(1, 0)` reports; a tree side
/// with its `eps^0` coefficient doubled fails at `(0, 0)`.
#[test]
#[ignore = "over 60 s in the debug profile (117 s): the 170 recorded classes of the oracle's store"]
fn the_oracles_target_2_store_passes_c6_c11_and_c10_b_at_eps0() {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/tree_side.rs:the_oracles_target_2_store_passes_c6_c11_and_c10_b_at_eps0",
        || {
            the_oracles_target_2_store_passes_c6_c11_and_c10_b_at_eps0_body();
            Ok::<(), std::convert::Infallible>(())
        },
    )
    .unwrap();
}

/// The body of `the_oracles_target_2_store_passes_c6_c11_and_c10_b_at_eps0`, inside its not-carried scope (a
/// non-closing entry).
fn the_oracles_target_2_store_passes_c6_c11_and_c10_b_at_eps0_body() {
    let m = model();
    let brst = Brst::new(&m);
    let store = oracle_store(&m);
    assert_eq!(store.target(), 2);
    assert_eq!(store.remainder_classes()["hatDelta1"].len(), 170);
    check_stored_identities(&m, &store).unwrap();
    check_prefix(&m, &store, &store).unwrap();
    let ds = feynkit_renorm::brst::without_loop_factor(
        m.fields(),
        &store.entry("DeltaS1").unwrap().coefficient((0, 0)),
        1,
    )
    .unwrap();
    let full = tree_series(&m, &brst, 1, &store, None, Some(&ds), 1).unwrap();
    assert!(full.terms.contains_key(&-1) && full.terms.contains_key(&0));
    eprintln!(
        "tree side: powers of eps {:?}",
        full.terms.keys().collect::<Vec<_>>()
    );
    let mut at0 = full.clone();
    at0.terms.remove(&1);
    check_tree_parts(&m, &store, &BTreeMap::from([(1, at0.clone())])).unwrap();
    if full.terms.contains_key(&1) {
        let err = check_tree_parts(&m, &store, &BTreeMap::from([(1, full.clone())])).unwrap_err();
        assert!(
            matches!(&err, BstarError::Coverage(e) if e.contains("key (1, 0)")),
            "{err}"
        );
    }
    let mut doubled = at0.clone();
    let t0 = doubled.terms[&0].clone();
    doubled.terms.insert(0, add(&t0, &t0));
    let err = check_tree_parts(&m, &store, &BTreeMap::from([(1, doubled)])).unwrap_err();
    assert!(
        matches!(&err, BstarError::Coverage(e) if e.contains("key (0, 0)")),
        "{err}"
    );
    // T_1 of this tree side: inside the recorded classes of hatDelta1
    let t1 = tree_classes(&m, &full, 1, 2).unwrap();
    let rec: std::collections::BTreeSet<Vec<String>> = store.remainder_classes()["hatDelta1"]
        .iter()
        .map(|c| {
            let mut c = c.clone();
            c.sort();
            c
        })
        .collect();
    let missing: Vec<&Vec<String>> = t1
        .iter()
        .filter(|c| {
            let mut c = (*c).clone();
            c.sort();
            !rec.contains(&c)
        })
        .collect();
    assert!(
        missing.is_empty(),
        "T_1 classes without a recorded hatDelta1 class: {missing:?}"
    );
}

/// C10 (b) names the chiral component that differs (physical / sterile per
/// fermion leg, as the oracle's `_component`): the barred kinetic term lives
/// on the physical components, the hatted one only where a leg is sterile; a
/// planted wrong tree coefficient on the class `(gh_B, Qbar, Q)` is reported
/// with its component. A store with `hatDelta1` and no recorded class is
/// refused (C10 (b) would have nothing to run on). The formation reads the
/// auxiliary window and refuses `T <= L`.
#[test]
fn c10_b_names_the_chiral_component_and_refuses_a_store_without_classes() {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/tree_side.rs:c10_b_names_the_chiral_component_and_refuses_a_store_without_classes",
        || {
            c10_b_names_the_chiral_component_and_refuses_a_store_without_classes_body();
            Ok::<(), std::convert::Infallible>(())
        },
    )
    .unwrap();
}

/// The body of `c10_b_names_the_chiral_component_and_refuses_a_store_without_classes`, inside its not-carried scope
/// (a non-closing entry).
fn c10_b_names_the_chiral_component_and_refuses_a_store_without_classes_body() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model();
    let brst = Brst::new(&m);
    let fields = m.fields();
    let (khat, img) = pieces(&m, &brst);
    let kbar = kinetic(&m, heads().gammabar, Atom::num(1));
    let cl = kbar.leg_classes(fields).unwrap();
    assert_eq!(cl.len(), 1);
    let a = chiral_component(&m, &kbar, &cl[0]);
    assert!(a.contains("physical") && !a.contains("sterile"), "{a}");
    let b = chiral_component(&m, &khat, &cl[0]);
    assert!(b.contains("sterile"), "{b}");
    let none = chiral_component(&m, &LocalFunctional::default(), &cl[0]);
    assert!(none.contains("do not separate"), "{none}");
    // the store of the formation test, a wrong tree coefficient at eps^1
    let empty = OrderStore::new("sm_one_family", 3).unwrap();
    let tree = tree_series(
        &m,
        &brst,
        1,
        &empty,
        Some(&BTreeMap::from([(1, khat.clone())])),
        None,
        2,
    )
    .unwrap();
    let pole = tree.terms[&-1].clone();
    let keys = rational([
        ((0, 1), scaled(&m, &pole, &Atom::num(-1))),
        ((1, 1), scaled(&m, &img, &Atom::num(3))),
        ((2, 1), scaled(&m, &img, &q(1, 7))),
    ]);
    let entries = ghost1_entries(&m, &keys, &tree, 1, 3).unwrap();
    let mut store = OrderStore::new("sm_one_family", 3).unwrap();
    for e in entries {
        store.add(e).unwrap();
    }
    let trees = BTreeMap::from([(1, tree.clone())]);
    let err = check_tree_parts(&m, &store, &trees).unwrap_err();
    assert!(
        matches!(&err, BstarError::Coverage(e) if e.contains("records no class of hatDelta1")),
        "{err}"
    );
    let classes = img.leg_classes(fields).unwrap();
    store.record_classes("hatDelta1", &classes, fields).unwrap();
    check_tree_parts(&m, &store, &trees).unwrap();
    let mut wrong = tree.clone();
    wrong.terms.insert(1, scaled(&m, &img, &q(1, 5)));
    let err = check_tree_parts(&m, &store, &BTreeMap::from([(1, wrong)])).unwrap_err();
    let text = err.to_string();
    eprintln!("{text}");
    assert!(
        text.contains("key (1, 0)")
            && text.contains("component ")
            && (text.contains(": physical") || text.contains(": sterile")),
        "{text}"
    );
    assert_eq!(formation_keys(1, 2).unwrap(), vec![(0, 1), (1, 1), (2, 1)]);
    assert!(formation_keys(1, 1).is_err());
}

/// A check of the tree side never runs on a zero test the dimensions took
/// alone: C6 on a store with a planted shifted `E1` (a non-zero difference)
/// under a state limit of 1 (the exact decision refuses) is refused by name,
/// not failed or passed on the dimensions' answer.
#[test]
fn a_check_refuses_a_zero_test_the_exact_decision_refused() {
    use feynkit_renorm::dirac_basis::with_state_limit;
    let m = model();
    let y = kinetic(&m, heads().gammabar, Atom::num(1));
    let z = kinetic(&m, heads().gammahat, q(2, 3));
    let w = kinetic(&m, heads().gammabar, q(-5, 11));
    let keys = rational([((0, 1), y), ((1, 1), z), ((2, 1), w)]);
    let s3 = ghost0_store(&m, &keys, 3);
    let mut bad = OrderStore::new("sm_one_family", 3).unwrap();
    for mut e in s3.entries().to_vec() {
        if e.name == "E1" {
            let v = e.coefficient((1, 0));
            e.laurent.insert((1, 0), add(&v, &v));
        }
        bad.add(e).unwrap();
    }
    // freely: C6 fails by the exact decision
    assert!(check_stored_identities(&m, &bad).is_err());
    let err = with_state_limit(1, || check_stored_identities(&m, &bad))
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("zero test: refused") && err.contains("the exact decision refused"),
        "{err}"
    );
}
