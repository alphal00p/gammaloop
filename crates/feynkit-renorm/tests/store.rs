//! The order store against the frozen stores of the oracle: the one-loop
//! stores of one and three families and the synthetic order-2 store of the
//! oracle's `test_output_orders.py` (target 3, every kind of entry: singular
//! and finite counterterms, the B\* remainders `E2`, `hatDelta2`, `Sq2`, the
//! auxiliary `Lambda2`). Read, written in the oracle's format plus the header,
//! read back with the same canonical values; the key windows; the refusals.

mod store_support;

use feynkit_renorm::{
    functional::LocalFunctional,
    store::{
        BasisRecord, Bookkeeping, OrderStore, Role, StoreEntry, StoreError, key_text, parse_key,
    },
};
use store_support::{fixtures, frozen_store, json, model, order_two_store};

/// `(name, loop order, role, bookkeeping, vertex, keys)` of an entry.
type Layout = (String, u32, Role, Bookkeeping, bool, Vec<(u32, i32)>);

/// The layout of every entry.
fn layout(store: &OrderStore) -> Vec<Layout> {
    store
        .entries()
        .iter()
        .map(|e| {
            (
                e.name.clone(),
                e.loop_order,
                e.role,
                e.bookkeeping,
                e.vertex,
                e.keys(),
            )
        })
        .collect()
}

#[test]
fn the_frozen_one_loop_stores_read_with_their_entries() {
    for name in ["sm_one_family", "sm"] {
        let m = model(name);
        let store = frozen_store(&m);
        assert_eq!(store.target(), 1);
        let expected = vec![
            (
                "S0".to_owned(),
                0,
                Role::Tree,
                Bookkeeping::Common,
                true,
                vec![(0, 0)],
            ),
            (
                "Delta1".to_owned(),
                0,
                Role::Breaking,
                Bookkeeping::Common,
                true,
                vec![(0, 0)],
            ),
            (
                "deltaS1".to_owned(),
                1,
                Role::CtSingular,
                Bookkeeping::Common,
                true,
                vec![(0, -1)],
            ),
            (
                "DeltaS1".to_owned(),
                1,
                Role::CtFinite,
                Bookkeeping::Common,
                true,
                vec![(0, 0)],
            ),
            (
                "bd_deltaS1".to_owned(),
                1,
                Role::Breaking,
                Bookkeeping::A,
                true,
                vec![(0, -1)],
            ),
            (
                "bd_DeltaS1".to_owned(),
                1,
                Role::Breaking,
                Bookkeeping::A,
                true,
                vec![(0, 0)],
            ),
        ];
        assert_eq!(layout(&store), expected, "{name}");
        // every coefficient is a non-zero functional over the model's fields
        for e in store.entries() {
            for f in e.laurent.values() {
                assert!(!f.is_zero(), "{name} {}", e.name);
            }
        }
        // the tree action is the sum of the tree entries: here S0 alone
        let tree = store.tree_action().expect("tree action");
        assert_eq!(tree, store.entry("S0").unwrap().coefficient((0, 0)));
        assert!(!tree.is_zero());
    }
}

#[test]
fn a_written_store_reads_back_with_the_same_values() {
    let one = model("sm_one_family");
    let three = model("sm");
    for (m, store) in [
        (&one, frozen_store(&one)),
        (&three, frozen_store(&three)),
        (&one, order_two_store(&one)),
    ] {
        let text = store.to_json().expect("written");
        let again = OrderStore::from_json(m, &text).expect("read back");
        assert!(
            store.same_values(&again),
            "{} target {}",
            m.name(),
            store.target()
        );
        // the text depends on the values only: writing the read-back store gives the same bytes
        assert_eq!(again.to_json().expect("written again"), text);
        // the gate's cross-check: the oracle reads these files (`FEYNKIT_RENORM_WRITER_OUT`, a directory)
        if let Ok(dir) = std::env::var("FEYNKIT_RENORM_WRITER_OUT") {
            let path = std::path::Path::new(&dir).join(format!(
                "store_{}_T{}.json",
                m.name(),
                store.target()
            ));
            std::fs::write(&path, &text).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        }
    }
}

#[test]
fn the_written_store_keeps_the_oracle_layout() {
    let m = model("sm_one_family");
    let store = order_two_store(&m);
    let doc: serde_json::Value = serde_json::from_str(&store.to_json().unwrap()).unwrap();
    let oracle = json("orders/writer_order2.json.gz")["store"].clone();
    // the oracle's keys, in the oracle's spelling; the header is the only addition
    let keys: Vec<&String> = doc.as_object().unwrap().keys().collect();
    assert_eq!(keys, ["entries", "header", "target"]);
    assert_eq!(doc["target"], 3);
    for (ours, theirs) in doc["entries"]
        .as_array()
        .unwrap()
        .iter()
        .zip(oracle["entries"].as_array().unwrap())
    {
        let mut a: Vec<&String> = ours.as_object().unwrap().keys().collect();
        let mut b: Vec<&String> = theirs.as_object().unwrap().keys().collect();
        a.sort();
        b.sort();
        assert_eq!(a, b, "{}", ours["name"]);
        let ka: Vec<&String> = ours["laurent"].as_object().unwrap().keys().collect();
        let kb: Vec<&String> = theirs["laurent"].as_object().unwrap().keys().collect();
        assert_eq!(ka, kb, "{}", ours["name"]);
        for (_, text) in ours["laurent"].as_object().unwrap() {
            let text = text.as_str().unwrap();
            // written in the oracle's namespaces, readable by the oracle
            assert!(
                text.contains("hepkit_renorm::") && !text.contains("feynkit_renorm"),
                "{text}"
            );
        }
    }
    // a one-loop store writes no target
    let one = frozen_store(&m);
    let doc: serde_json::Value = serde_json::from_str(&one.to_json().unwrap()).unwrap();
    assert!(doc.get("target").is_none() && doc["header"]["target"] == 1);
}

#[test]
fn the_header_records_every_key_window() {
    let m = model("sm_one_family");
    let store = order_two_store(&m);
    assert_eq!(store.target(), 3);
    let expected = vec![
        (
            "S0".to_owned(),
            Role::Tree,
            Bookkeeping::Common,
            true,
            vec![(0, 0)],
        ),
        (
            "Delta1".to_owned(),
            Role::Breaking,
            Bookkeeping::Common,
            true,
            vec![(0, 0)],
        ),
        (
            "deltaS2".to_owned(),
            Role::CtSingular,
            Bookkeeping::Common,
            true,
            vec![(0, -2), (0, -1)],
        ),
        (
            "DeltaS2".to_owned(),
            Role::CtFinite,
            Bookkeeping::Common,
            true,
            vec![(0, 0)],
        ),
        (
            "E2".to_owned(),
            Role::CtFinite,
            Bookkeeping::B,
            true,
            vec![(0, 0), (1, 0)],
        ),
        (
            "hatDelta2".to_owned(),
            Role::Breaking,
            Bookkeeping::B,
            true,
            vec![(0, 0), (1, 0)],
        ),
        (
            "Sq2".to_owned(),
            Role::Breaking,
            Bookkeeping::A,
            true,
            vec![(0, -1), (0, 0)],
        ),
        (
            "Lambda2".to_owned(),
            Role::Breaking,
            Bookkeeping::B,
            false,
            vec![(1, -1), (2, -1)],
        ),
    ];
    let got: Vec<_> = layout(&store)
        .into_iter()
        .map(|(n, _, r, b, v, k)| (n, r, b, v, k))
        .collect();
    assert_eq!(got, expected);
    let header = store.header().to_serde();
    assert_eq!(header["format"], "feynkit-renorm-store/1");
    assert_eq!(
        (header["model"].as_str(), header["target"].as_u64()),
        (Some("sm_one_family"), Some(3))
    );
    let w = &header["windows"];
    assert_eq!(
        w["E2"],
        serde_json::json!({"loop_order": 2, "r_max": 1, "e_min": 0, "e_max": 0, "depth": 1})
    );
    assert_eq!(
        w["Lambda2"],
        serde_json::json!({"loop_order": 2, "r_max": 2, "e_min": -1, "e_max": -1, "depth": 1})
    );
    assert_eq!(
        w["deltaS2"],
        serde_json::json!({"loop_order": 2, "r_max": 0, "e_min": -2, "e_max": -1})
    );
    assert_eq!(
        w["S0"],
        serde_json::json!({"loop_order": 0, "r_max": 0, "e_min": 0, "e_max": 0})
    );
    // every window recomputed from the oracle's own store document (keys and loop orders), not typed in
    let oracle = json("orders/writer_order2.json.gz")["store"].clone();
    let target = oracle["target"].as_i64().unwrap();
    for e in oracle["entries"].as_array().unwrap() {
        let keys: Vec<(i64, i64)> = e["laurent"]
            .as_object()
            .unwrap()
            .keys()
            .map(|k| {
                let (r, x) = parse_key(k).unwrap();
                (i64::from(r), i64::from(x))
            })
            .collect();
        let l = e["loop_order"].as_i64().unwrap();
        let mut want = serde_json::json!({
            "loop_order": l,
            "r_max": keys.iter().map(|k| k.0).max().unwrap(),
            "e_min": keys.iter().map(|k| k.1).min().unwrap(),
            "e_max": keys.iter().map(|k| k.1).max().unwrap(),
        });
        if e.get("bookkeeping").and_then(|b| b.as_str()) == Some("B") {
            want["depth"] = serde_json::json!(target - l);
        }
        assert_eq!(w[e["name"].as_str().unwrap()], want, "{}", e["name"]);
    }
}

#[test]
fn a_header_that_disagrees_with_the_store_is_refused() {
    let m = model("sm_one_family");
    let store = order_two_store(&m);
    let text = store.to_json().unwrap();
    let mut doc: serde_json::Value = serde_json::from_str(&text).unwrap();
    doc["header"]["windows"]["E2"]["depth"] = serde_json::json!(2);
    let err = OrderStore::from_value(&m, &doc).unwrap_err();
    assert!(err.to_string().contains("windows"), "{err}");
    let mut doc: serde_json::Value = serde_json::from_str(&text).unwrap();
    doc["header"]["target"] = serde_json::json!(4);
    assert!(OrderStore::from_value(&m, &doc).is_err());
    let mut doc: serde_json::Value = serde_json::from_str(&text).unwrap();
    doc["header"]["format"] = serde_json::json!("other/1");
    assert!(OrderStore::from_value(&m, &doc).is_err());
}

#[test]
fn keys_outside_the_window_of_the_target_are_refused() {
    let m = model("sm_one_family");
    let store = order_two_store(&m);
    let e2 = store.entry("E2").unwrap().clone();
    let f = e2.coefficient((0, 0));
    // a remainder (n, 0) with n = 2 > T - L = 1
    let mut deep = e2.clone();
    deep.laurent.insert((2, 0), f.clone());
    assert!(
        deep.check_window(3)
            .unwrap_err()
            .to_string()
            .contains("outside the window")
    );
    // a remainder with an eps power
    let mut pole = e2.clone();
    pole.laurent.insert((0, -1), f.clone());
    assert!(pole.check_window(3).is_err());
    // a B* entry of loop order L exists only for T > L
    assert!(
        e2.check_window(2)
            .unwrap_err()
            .to_string()
            .contains("T > 2")
    );
    // auxiliary: (r, -k), 1 <= k <= L, r - k <= T - L
    let lambda = store.entry("Lambda2").unwrap().clone();
    let mut aux = lambda.clone();
    aux.laurent.insert((3, -1), lambda.coefficient((1, -1)));
    assert!(aux.check_window(3).is_err());
    let mut aux = lambda.clone();
    aux.laurent.insert((0, -3), lambda.coefficient((1, -1)));
    assert!(aux.check_window(3).is_err());
    // the store refuses to add or to write such an entry
    let mut other = OrderStore::new("sm_one_family", 3).unwrap();
    assert!(other.add(deep).is_err());
    let mut low = OrderStore::new("sm_one_family", 2).unwrap();
    assert!(low.add(e2).is_err());
}

#[test]
fn entries_keep_the_oracle_invariants() {
    let m = model("sm_one_family");
    let fields = m.fields();
    let store = frozen_store(&m);
    let f = store.entry("DeltaS1").unwrap().coefficient((0, 0));
    // a counterterm of loop order 0, a tree entry with a pole, an empty entry
    assert!(StoreEntry::new("X", 0, Role::CtFinite, [((0, 0), f.clone())], "").is_err());
    assert!(StoreEntry::new("X", 0, Role::Tree, [((0, -1), f.clone())], "").is_err());
    assert!(StoreEntry::new("X", 1, Role::CtFinite, [], "").is_err());
    // a coefficient that contains the tag
    let tagged = LocalFunctional::from_oracle(
        fields,
        "hepkit_renorm::{real}::eta*hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)*hepkit_renorm::{}::occ(1,hepkit_renorm_field::{}::src_gh_B)",
    )
    .unwrap();
    let err = StoreEntry::new("X", 1, Role::CtFinite, [((0, 0), tagged)], "").unwrap_err();
    assert!(
        matches!(err, StoreError::Entry { .. }) && err.to_string().contains("eta"),
        "{err}"
    );
    // a decomposition on an order-1 entry, or with other keys than the coefficients
    let mut e = StoreEntry::new("X", 1, Role::CtFinite, [((0, 0), f.clone())], "").unwrap();
    e.coefficients = Some([((0, 0), [("G_G_b1".to_owned(), "1/3".to_owned())].into())].into());
    assert!(e.check().is_err());
    e.loop_order = 2;
    assert!(e.check().is_ok());
    e.coefficients = Some([((0, -1), [("G_G_b1".to_owned(), "1/3".to_owned())].into())].into());
    assert!(e.check().is_err());
    e.coefficients = Some([((0, 0), [("G_G_b1".to_owned(), "x".to_owned())].into())].into());
    assert!(e.check().is_err());
    // duplicate names
    let mut s = OrderStore::new("sm_one_family", 1).unwrap();
    s.add(StoreEntry::new("X", 1, Role::CtFinite, [((0, 0), f.clone())], "").unwrap())
        .unwrap();
    assert!(
        s.add(StoreEntry::new("X", 1, Role::CtFinite, [((0, 0), f)], "").unwrap())
            .is_err()
    );
    assert!(OrderStore::new("sm_one_family", 0).is_err());
}

#[test]
fn keys_have_one_spelling() {
    for (k, t) in [
        ((0, 0), "0"),
        ((0, -2), "-2"),
        ((1, 0), "1,0"),
        ((2, -1), "2,-1"),
        ((0, 3), "3"),
    ] {
        assert_eq!(key_text(k), t);
        assert_eq!(parse_key(t).unwrap(), k);
    }
    for bad in [
        "", "-0", "01", "0,0", "0,-1", "1,01", "+1", "1, 0", "a", "1,-0",
    ] {
        assert!(parse_key(bad).is_err(), "{bad}");
    }
}

#[test]
fn remainder_classes_are_canonical_and_checked() {
    let m = model("sm_one_family");
    let fields = m.fields();
    let mut store = order_two_store(&m);
    let s = |c: &[&str]| c.iter().map(|x| (*x).to_owned()).collect::<Vec<_>>();
    store
        .record_classes(
            "hatDelta2",
            &[s(&["Qbar", "Q", "gh_G"]), s(&["gh_B", "B", "B"])],
            fields,
        )
        .unwrap();
    let recorded = &store.remainder_classes()["hatDelta2"];
    assert_eq!(recorded.len(), 2);
    for c in recorded {
        let order: Vec<usize> = c.iter().map(|x| fields.order(x).unwrap()).collect();
        assert!(order.windows(2).all(|w| w[0] <= w[1]), "{c:?}");
    }
    // the store round-trips its classes
    let again = OrderStore::from_json(&m, &store.to_json().unwrap()).unwrap();
    assert_eq!(again.remainder_classes(), store.remainder_classes());
    // refusals: one leg, wrong ghost number, an antighost leg, twice, not a remainder
    assert!(
        store
            .record_classes("hatDelta2", &[s(&["gh_B"])], fields)
            .is_err()
    );
    assert!(
        store
            .record_classes("hatDelta2", &[s(&["B", "B"])], fields)
            .is_err()
    );
    assert!(
        store
            .record_classes("E2", &[s(&["B", "B", "gh_B"])], fields)
            .is_err()
    );
    assert!(
        store
            .record_classes("E2", &[s(&["B", "B"]), s(&["B", "B"])], fields)
            .is_err()
    );
    assert!(
        store
            .record_classes("E2", &[s(&["B", "agh_B"])], fields)
            .is_err()
    );
    assert!(
        store
            .record_classes("DeltaS2", &[s(&["B", "B"])], fields)
            .is_err()
    );
    assert!(
        store
            .record_classes("Lambda2", &[s(&["B", "gh_B"])], fields)
            .is_err()
    );
}

#[test]
fn basis_records_are_checked_against_their_definition() {
    let m = model("sm_one_family");
    let fields = m.fields();
    let doc = json("bases/sm_one_family_all_order_g1.json.gz");
    let elements = doc["elements"].as_array().unwrap();
    let mut store = OrderStore::new("sm_one_family", 3).unwrap();
    let mut n = 0;
    for e in elements
        .iter()
        .filter(|e| e["flavour_legs"].as_array().unwrap().is_empty())
        .take(40)
    {
        let sterile = e["sterile"]
            .as_array()
            .unwrap()
            .first()
            .and_then(|x| x.as_str());
        let r = BasisRecord::new(
            e["name"].as_str().unwrap(),
            e["density"].as_str().unwrap(),
            1,
            e["form"].as_str().unwrap(),
            "complex",
            sterile,
            &[],
        )
        .unwrap();
        store.add_basis(r, fields).unwrap();
        n += 1;
    }
    assert_eq!(store.basis().len(), n);
    let first = store.basis()[0].clone();
    // the same record again is accepted, another content under the name is not
    store.add_basis(first.clone(), fields).unwrap();
    let mut other = first.clone();
    other.form = if first.form == "b" {
        "e".into()
    } else {
        "b".into()
    };
    assert!(store.add_basis(other, fields).is_err());
    // a wrong ghost number, a 'self' record at ghost number 1, a wrong form
    let wrong =
        BasisRecord::new("Y", &first.definition, 0, &first.form, "self", None, &[]).unwrap();
    assert!(wrong.check_fields(fields).is_err());
    assert!(BasisRecord::new("Y", &first.definition, 1, &first.form, "self", None, &[]).is_err());
    assert!(
        BasisRecord::new(
            "a__b",
            &first.definition,
            1,
            &first.form,
            "complex",
            None,
            &[]
        )
        .is_err()
    );
    // the basis round-trips with its digests
    let again = OrderStore::from_json(&m, &store.to_json().unwrap()).unwrap();
    assert_eq!(again.basis(), store.basis());
    let text = store.to_json().unwrap();
    let tampered = text.replacen(&first.digest(), "000000000000", 1);
    assert!(OrderStore::from_json(&m, &tampered).is_err());
    let _ = fixtures();
}

// ------------------------------------------------------------------------------------------ part 2

use feynkit_renorm::store::{
    AdmissionRecord, AdmissionRow, DECOMPOSITION_DIMENSIONS, StructuralZero, TagWitness,
    shift_gauge_sources,
};

/// A record of an element of the oracle's all-order basis (`bases/*`).
fn element(ghost: i32, name: &str) -> BasisRecord {
    let doc = json(&format!("bases/sm_one_family_all_order_g{ghost}.json.gz"));
    let e = doc["elements"]
        .as_array()
        .unwrap()
        .iter()
        .find(|e| e["name"] == name)
        .expect(name);
    let sterile = e["sterile"]
        .as_array()
        .unwrap()
        .first()
        .and_then(|x| x.as_str());
    BasisRecord::new(
        name,
        e["density"].as_str().unwrap(),
        ghost,
        e["form"].as_str().unwrap(),
        if ghost == 0 {
            e["hermiticity"].as_str().unwrap()
        } else {
            "complex"
        },
        sterile,
        &[],
    )
    .unwrap()
}

/// `(16 pi^2)^-2 sum c Q`: an order-2 entry with coordinates `c` (loop-factor units).
fn functional_of(
    m: &feynkit_renorm::spec::Model,
    records: &[(&BasisRecord, &str)],
) -> LocalFunctional {
    let fields = m.fields();
    let mut total = feynkit_renorm::functional::Density::zero();
    for (r, c) in records {
        let q = feynkit_renorm::store::parse_oracle_atom(c).unwrap();
        total = &total
            + &r.functional(fields)
                .unwrap()
                .density()
                .scale(fields, &q)
                .unwrap();
    }
    // an order-2 entry carries the loop factor (16 pi^2)^-2; its coordinates are in loop-factor units
    use symbolica::atom::AtomCore;
    let pi = symbolica::atom::Atom::var(symbolica::atom::Symbol::PI);
    let units = (symbolica::atom::Atom::num(16) * pi.pow(symbolica::atom::Atom::num(2)))
        .pow(symbolica::atom::Atom::num(-2));
    LocalFunctional::integrate(total.scale(fields, &units).unwrap()).unwrap()
}

/// The monomials of `f` without an antighost leg (as the order loop stores a remainder).
fn without_antighost(m: &feynkit_renorm::spec::Model, f: &LocalFunctional) -> LocalFunctional {
    let fields = m.fields();
    let keep: Vec<_> = f
        .density()
        .monomials()
        .unwrap()
        .into_iter()
        .filter(|x| !x.occurrences.iter().any(|o| o.field.starts_with("agh_")))
        .collect();
    LocalFunctional::integrate(
        feynkit_renorm::functional::Density::from_monomials(fields, keep).unwrap(),
    )
    .unwrap()
}

#[test]
fn a_stored_decomposition_is_checked_and_a_wrong_one_refused() {
    let m = model("sm_one_family");
    let fields = m.fields();
    let (q1, q2) = (element(0, "G_G_b1"), element(0, "G_G_e1"));
    let f = functional_of(&m, &[(&q1, "3/7"), (&q2, "-2")]);
    let mut e = StoreEntry::new("DeltaS2", 2, Role::CtFinite, [((0, 0), f)], "").unwrap();
    e.coefficients = Some(
        [(
            (0, 0),
            [
                ("G_G_b1".to_owned(), "3/7".to_owned()),
                ("G_G_e1".to_owned(), "-2".to_owned()),
            ]
            .into(),
        )]
        .into(),
    );
    let basis = vec![q1.clone(), q2.clone()];
    e.check_decomposition(&m, &basis, &DECOMPOSITION_DIMENSIONS)
        .unwrap();
    let mut wrong = e.clone();
    wrong.coefficients = Some(
        [(
            (0, 0),
            [
                ("G_G_b1".to_owned(), "3/8".to_owned()),
                ("G_G_e1".to_owned(), "-2".to_owned()),
            ]
            .into(),
        )]
        .into(),
    );
    let err = wrong
        .check_decomposition(&m, &basis, &DECOMPOSITION_DIMENSIONS)
        .unwrap_err();
    assert!(
        err.to_string().contains("differs from its decomposition"),
        "{err}"
    );
    // a missing element and too low dimensions are refused
    assert!(
        e.check_decomposition(&m, &basis[..1], &DECOMPOSITION_DIMENSIONS)
            .is_err()
    );
    assert!(e.check_decomposition(&m, &basis, &[4, 6]).is_err());
    // the store checks every entry with a decomposition on its basis
    let mut store = OrderStore::new("sm_one_family", 3).unwrap();
    store.add_basis(q1, fields).unwrap();
    store.add_basis(q2, fields).unwrap();
    store.add(e).unwrap();
    store
        .check_decompositions(&m, &DECOMPOSITION_DIMENSIONS)
        .unwrap();
}

/// `(d - 6)(d - 8)(d - 10) Ebar gammahat^mu E B_mu`: zero in `D = 6, 8, 10` (the dimensions of a
/// decomposition check), non-zero as text (its exact coordinate is a non-zero polynomial in `d`).
fn planted_hatted(m: &feynkit_renorm::spec::Model) -> LocalFunctional {
    use feynkit_renorm::{
        fields::Space,
        functional::{Density, Occurrence, fresh, heads},
    };
    use symbolica::atom::Atom;
    let h = heads();
    let (s0, s1, mu) = (
        fresh(&Space::Spinor),
        fresh(&Space::Spinor),
        fresh(&Space::Lorentz),
    );
    let d = Atom::var(h.d);
    let c = (&d - Atom::num(6))
        * (&d - Atom::num(8))
        * (&d - Atom::num(10))
        * (&d - Atom::num(12))
        * (&d - Atom::num(14))
        * h.gammahat.call((&mu, &s0, &s1));
    LocalFunctional::integrate(
        Density::monomial(
            m.fields(),
            c,
            vec![
                Occurrence::new("Ebar", vec![s0]),
                Occurrence::new("E", vec![s1]),
                Occurrence::new("B", vec![mu]),
            ],
        )
        .unwrap(),
    )
    .unwrap()
}

/// A decomposition is decided by the one zero decision (`decide_zero`), not by the fingerprint alone: an
/// entry whose Laurent coefficient differs from its decomposition by a planted `(d - 6)(d - 8)(d - 10)(d -
/// 12)(d - 14)` hatted term reads as zero in every dimension up to the maximum `D = 14`; rule 1 needs `D =
/// 16` for it, and the check refuses by name. The correct entry passes.
#[test]
fn a_decomposition_is_decided_by_the_one_zero_decision() {
    let m = model("sm_one_family");
    let (q1, q2) = (element(0, "G_G_b1"), element(0, "G_G_e1"));
    let f = functional_of(&m, &[(&q1, "3/7"), (&q2, "-2")]);
    let planted = LocalFunctional::integrate(f.density() + planted_hatted(&m).density()).unwrap();
    let coefficients = Some(
        [(
            (0, 0),
            [
                ("G_G_b1".to_owned(), "3/7".to_owned()),
                ("G_G_e1".to_owned(), "-2".to_owned()),
            ]
            .into(),
        )]
        .into(),
    );
    let basis = vec![q1, q2];
    let mut e = StoreEntry::new("DeltaS2", 2, Role::CtFinite, [((0, 0), f)], "").unwrap();
    e.coefficients.clone_from(&coefficients);
    e.check_decomposition(&m, &basis, &DECOMPOSITION_DIMENSIONS)
        .expect("the correct decomposition");
    let mut wrong = StoreEntry::new("DeltaS2", 2, Role::CtFinite, [((0, 0), planted)], "").unwrap();
    wrong.coefficients = coefficients;
    let err = wrong
        .check_decomposition(&m, &basis, &DECOMPOSITION_DIMENSIONS)
        .expect_err("a planted hatted term the dimensions 6, 8, 10 call zero is refused");
    let err = err.to_string();
    // 6d: rule 1 counts the five d-factors (t = 5): it needs D = 16, above the maximum D = 14, the
    // term is zero in every dimension up to it: refused by name (with the fixed 6, 8, 10 alone: zero)
    assert!(err.contains("rule 1") && err.contains("D = 16"), "{err}");
}

/// 6d (N4 for the decomposition check): the zero test takes the dimensions of rule 1 of the
/// difference, not only the fixed `6, 8, 10`: a planted term with three hatted traces (zero in
/// `6, 8, 10`, non-zero in `12`) needs `D = 12` by rule 1, which the check takes: the term is found
/// (with the fixed set alone the dimensions said zero). With five traces (zero up to `D = 14`)
/// rule 1 needs `D = 16`, above the maximum: refused by name.
#[test]
fn the_decomposition_check_takes_the_dimensions_of_rule_1() {
    let m = model("sm_one_family");
    let (q1, q2) = (element(0, "G_G_b1"), element(0, "G_G_e1"));
    let f = functional_of(&m, &[(&q1, "3/7"), (&q2, "-2")]);
    let planted = LocalFunctional::integrate(
        f.density() + store_support::planted_traces(&m, ("B", false), &[2, 4, 6]).density(),
    )
    .unwrap();
    let mut wrong = StoreEntry::new("DeltaS2", 2, Role::CtFinite, [((0, 0), planted)], "").unwrap();
    wrong.coefficients = Some(
        [(
            (0, 0),
            [
                ("G_G_b1".to_owned(), "3/7".to_owned()),
                ("G_G_e1".to_owned(), "-2".to_owned()),
            ]
            .into(),
        )]
        .into(),
    );
    let err = wrong
        .check_decomposition(&m, &[q1.clone(), q2.clone()], &DECOMPOSITION_DIMENSIONS)
        .expect_err("a planted term is found")
        .to_string();
    // rule 1 counts the three traces (t = 3): D = 12 is needed and taken (maximum D = 14): the
    // planted term is found non-zero, never a refusal and never zero (the fixed 6, 8, 10 alone: zero)
    assert!(
        !err.contains("rule 1") && !err.contains("says zero") && !err.contains("disagree"),
        "{err}"
    );
    eprintln!("three traces: {err}");
    // five traces (t = 5): D = 16 needed, zero in every dimension up to 14: refused by name
    let five = LocalFunctional::integrate(
        f.density() + store_support::planted_traces(&m, ("B", false), &[2, 4, 6, 8, 10]).density(),
    )
    .unwrap();
    let mut wrong5 = StoreEntry::new("DeltaS2", 2, Role::CtFinite, [((0, 0), five)], "").unwrap();
    wrong5.coefficients = wrong.coefficients.clone();
    let err = wrong5
        .check_decomposition(&m, &[q1, q2], &DECOMPOSITION_DIMENSIONS)
        .expect_err("refused")
        .to_string();
    assert!(err.contains("rule 1") && err.contains("D = 16"), "{err}");
}

#[test]
fn a_remainder_with_a_source_coordinate_is_compared_in_the_shifted_source() {
    // an element of a src_A class carries its antighost image; the remainder is stored
    // without antighost classes; compared after src_A -> src_A + d agh it passes, compared directly it would fail
    let m = model("sm_one_family");
    let q = element(1, "gh_G_gh_G_src_G_e1");
    let full = functional_of(&m, &[(&q, "5/3")]);
    let stored = without_antighost(&m, &full);
    assert_ne!(stored, full, "the element carries its antighost image");
    let coeffs = || {
        Some(
            [(
                (0, 0),
                [("gh_G_gh_G_src_G_e1".to_owned(), "5/3".to_owned())].into(),
            )]
            .into(),
        )
    };
    let mut e = StoreEntry::new(
        "hatDelta2",
        2,
        Role::Breaking,
        [((0, 0), stored.clone())],
        "",
    )
    .unwrap();
    e.bookkeeping = Bookkeeping::B;
    e.coefficients = coeffs();
    let basis = vec![q.clone()];
    e.check_decomposition(&m, &basis, &DECOMPOSITION_DIMENSIONS)
        .unwrap();
    // the shift reproduces the element's antighost image
    let shifted = shift_gauge_sources(&m, &stored).unwrap();
    assert_eq!(without_antighost(&m, &shifted), stored);
    // the same entry outside bookkeeping B (no shift) is refused: the direct comparison misses the agh part
    let mut direct = e.clone();
    direct.bookkeeping = Bookkeeping::A;
    assert!(
        direct
            .check_decomposition(&m, &basis, &DECOMPOSITION_DIMENSIONS)
            .is_err()
    );
    // an entry that holds its antighost class: accepted when it is the image, refused otherwise
    let mut holds = e.clone();
    holds.laurent.insert((0, 0), full.clone());
    holds
        .check_decomposition(&m, &basis, &DECOMPOSITION_DIMENSIONS)
        .unwrap();
    let agh_only = LocalFunctional::integrate(full.density() - stored.density()).unwrap();
    let bad =
        LocalFunctional::integrate(&(stored.density() + agh_only.density()) + agh_only.density())
            .unwrap();
    holds.laurent.insert((0, 0), bad);
    assert!(
        holds
            .check_decomposition(&m, &basis, &DECOMPOSITION_DIMENSIONS)
            .is_err()
    );
}

fn admission(passed: bool) -> AdmissionRecord {
    let row = |r: &str, required: bool, ok: bool| AdmissionRow {
        condition: r.into(),
        required,
        rules: 151,
        summands: 900,
        legs: 400,
        failures: if ok {
            vec![]
        } else {
            vec!["a planted failure".into()]
        },
    };
    AdmissionRecord::new(
        "sha256:abc".into(),
        vec!["S0".into(), "DeltaS2".into()],
        vec![
            row("O1", true, passed),
            row("O2", true, true),
            row("O3", true, true),
            row("O4", false, true),
        ],
        [("Q".into(), "L".into()), ("U".into(), "R".into())].into(),
        "test".into(),
    )
}

fn witness() -> TagWitness {
    TagWitness {
        graphs: 290,
        children: 12,
        violations: vec![],
        orders: vec![1, 2],
    }
}

/// One record type for the store and the checks: the store keeps the full
/// admission record AND the C12 witness, refuses an invalid record, a legacy
/// boolean, a non-remainder order and a second record of an order, and reads
/// back exactly what it wrote (unknown or missing fields refused).
#[test]
fn a_structural_zero_carries_its_admission_record() {
    let m = model("sm_one_family");
    let mut store = order_two_store(&m);
    let s = |c: &[&str]| c.iter().map(|x| (*x).to_owned()).collect::<Vec<_>>();
    let zero = StructuralZero::new(
        2,
        vec![s(&["B", "B"])],
        Some(admission(true)),
        Some(witness()),
    );
    // refused, each by its reason
    let refused = |z: StructuralZero, why: &str| {
        let mut st = order_two_store(&m);
        let err = st.record_structural_zero(z).unwrap_err().to_string();
        assert!(err.contains(why), "{why}: {err}");
    };
    refused(
        StructuralZero::new(
            2,
            vec![s(&["B", "B"])],
            Some(admission(false)),
            Some(witness()),
        ),
        "the admission check did not pass",
    );
    refused(
        StructuralZero::new(
            2,
            vec![s(&["B", "B"])],
            Some(AdmissionRecord::legacy(true)),
            Some(witness()),
        ),
        "bare boolean",
    );
    refused(
        StructuralZero::new(2, vec![s(&["B", "B"])], Some(admission(true)), None),
        "no C12 witness",
    );
    let mut w1 = witness();
    w1.orders = vec![2];
    refused(
        StructuralZero::new(2, vec![s(&["B", "B"])], Some(admission(true)), Some(w1)),
        "no graph of the orders [1]",
    );
    refused(
        StructuralZero::new(2, vec![s(&["B"])], Some(admission(true)), Some(witness())),
        "fewer than two legs",
    );
    refused(
        StructuralZero::new(
            5,
            vec![s(&["B", "B"])],
            Some(admission(true)),
            Some(TagWitness {
                orders: vec![1, 2, 3, 4, 5],
                ..witness()
            }),
        ),
        "no such entry",
    );
    store.record_structural_zero(zero.clone()).unwrap();
    assert!(
        store
            .record_structural_zero(zero.clone())
            .unwrap_err()
            .to_string()
            .contains("a second record")
    );
    // the fingerprint is compared with the model in use
    store.check_structural_zeros("sha256:abc").unwrap();
    assert!(store.check_structural_zeros("sha256:other").is_err());
    // it round-trips with the whole record, witness included
    let text = store.to_json().unwrap();
    let again = OrderStore::from_json(&m, &text).unwrap();
    assert_eq!(again.structural_zeros(), store.structural_zeros());
    assert!(text.contains("\"chirality\"") && text.contains("\"witness\""));
    // a misspelt, missing or extra field of the record is refused on reading
    let doc: serde_json::Value = serde_json::from_str(&text).unwrap();
    for (what, edit) in [
        (
            "extra field",
            Box::new(|d: &mut serde_json::Value| {
                d["structural_zeros"][0]["c12_graphs"] = 290.into();
            }) as Box<dyn Fn(&mut serde_json::Value)>,
        ),
        (
            "no witness",
            Box::new(|d: &mut serde_json::Value| {
                d["structural_zeros"][0]
                    .as_object_mut()
                    .unwrap()
                    .remove("witness");
            }),
        ),
        (
            "row marked recommended",
            Box::new(|d: &mut serde_json::Value| {
                d["structural_zeros"][0]["admission"]["rows"][0]["required"] = false.into();
            }),
        ),
        (
            "passed disagrees",
            Box::new(|d: &mut serde_json::Value| {
                d["structural_zeros"][0]["admission"]["rows"][3]["passed"] = false.into();
            }),
        ),
        (
            "boolean admission",
            Box::new(|d: &mut serde_json::Value| {
                d["structural_zeros"][0]["admission"] = true.into();
            }),
        ),
    ] {
        let mut d = doc.clone();
        edit(&mut d);
        assert!(
            OrderStore::from_json(&m, &serde_json::to_string(&d).unwrap()).is_err(),
            "{what}"
        );
    }
}

#[test]
fn a_one_leg_part_of_a_remainder_is_recorded_in_the_header_and_not_inserted() {
    let m = model("sm_one_family");
    let fields = m.fields();
    let mut store = order_two_store(&m);
    // hatDelta2 plus a part on the one-leg class (gh_B,)
    let one_leg = LocalFunctional::from_oracle(
        fields,
        "7*hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)",
    )
    .unwrap();
    let mut entries: Vec<StoreEntry> = store.entries().to_vec();
    let h = entries.iter_mut().find(|e| e.name == "hatDelta2").unwrap();
    let f = h.coefficient((0, 0));
    h.laurent.insert(
        (0, 0),
        LocalFunctional::integrate(f.density() + one_leg.density()).unwrap(),
    );
    let mut rebuilt = OrderStore::new("sm_one_family", 3).unwrap();
    for e in entries {
        rebuilt.add(e).unwrap();
    }
    store = rebuilt;
    let header = store.header().to_serde();
    let rec = &header["not_insertable_one_leg"]["hatDelta2"]["0"];
    assert!(
        rec.as_str().unwrap().contains("gh_B") && rec.as_str().unwrap().starts_with('7'),
        "{rec}"
    );
    assert!(header["not_insertable_one_leg"].get("E2").is_none());
    // the header round-trips and is checked
    let again = OrderStore::from_json(&m, &store.to_json().unwrap()).unwrap();
    assert!(again.same_values(&store));
}

// ------------------------------------------------------------------------------------- class records and normalisation

use feynkit_renorm::{
    fields::FieldKind,
    spec::Model,
    store::{ClassRecord, ClassStatus, Normalisation},
};

fn strings(c: &[&str]) -> Vec<String> {
    c.iter().map(|x| (*x).to_owned()).collect()
}

/// The classes of an entry a class list must cover (two legs or more, no
/// antighost or auxiliary leg).
fn own_classes(m: &Model, store: &OrderStore, entry: &str) -> Vec<Vec<String>> {
    let fields = m.fields();
    store
        .entry(entry)
        .unwrap()
        .leg_classes(fields)
        .unwrap()
        .into_iter()
        .filter(|c| {
            c.len() >= 2
                && !c.iter().any(|x| {
                    matches!(
                        fields.get(x).map(|i| i.kind),
                        Some(FieldKind::Antighost | FieldKind::Auxiliary)
                    )
                })
        })
        .collect()
}

/// An exact class with its rule-1 record (decided, status exact).
fn exact() -> ClassRecord {
    ClassRecord {
        status: ClassStatus::Exact,
        rule1: Some(
            serde_json::json!({"what": "E2 exact", "decided": true, "status": ClassStatus::Exact.as_str()}),
        ),
        ..verified()
    }
}

fn verified() -> ClassRecord {
    ClassRecord {
        fit_dimensions: vec![6, 8],
        verification_dimension: Some(10),
        status: ClassStatus::Verified,
        rule1: Some(rule1()),
    }
}

/// A rule-1 record as `DimensionRecord::to_json()` writes it.
fn rule1() -> serde_json::Value {
    serde_json::json!({
        "what": "E2 fit", "fit": [6, 8], "verification": [6, 8, 10], "h": 1, "t": 0,
        "decided": true, "status": "verified", "skip_reason": null, "check_samples": 2,
        "bound_origin": "derived from the functionals"
    })
}

/// The order-2 store with every record an insertion needs: the class lists of
/// `E2` and `hatDelta2`, a verified record for each class, the strict
/// normalisation of `DeltaS2`.
fn insertable_store(m: &Model) -> OrderStore {
    let mut store = order_two_store(m);
    for e in ["E2", "hatDelta2"] {
        let classes = own_classes(m, &store, e);
        assert!(!classes.is_empty(), "{e}");
        store.record_classes(e, &classes, m.fields()).unwrap();
        for c in store.remainder_classes()[e].clone() {
            store.set_class_record(e, &c, &verified()).unwrap();
        }
    }
    store
        .set_restoring_normalisation("DeltaS2", Normalisation::Strict)
        .unwrap();
    store.check_insertable_records(false).unwrap();
    store
}

#[test]
fn class_records_decide_what_may_be_inserted() {
    let m = model("sm_one_family");
    let fields = m.fields();
    let full = insertable_store(&m);
    let mut store = order_two_store(&m);
    store
        .set_restoring_normalisation("DeltaS2", Normalisation::Strict)
        .unwrap();
    // a class list must cover the entry's own classes
    let err = store
        .record_classes("hatDelta2", &[], fields)
        .unwrap_err()
        .to_string();
    assert!(err.contains("missing from the list"), "{err}");
    // no class list: refused
    let err = store
        .check_insertable_records(false)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("E2: no class list") && err.contains("hatDelta2: no class list"),
        "{err}"
    );
    let e2 = full.remainder_classes()["E2"].clone();
    let hd = full.remainder_classes()["hatDelta2"].clone();
    store.record_classes("E2", &e2, fields).unwrap();
    store.record_classes("hatDelta2", &hd, fields).unwrap();
    // nothing recorded: refused, naming entry and class
    let err = store
        .check_insertable_records(false)
        .unwrap_err()
        .to_string();
    let c0 = e2[0].clone();
    assert!(
        err.contains(&format!("E2 {}: not recorded", OrderStore::class_name(&c0)))
            && err.contains("hatDelta2"),
        "{err}"
    );
    for c in &e2 {
        store.set_class_record("E2", c, &verified()).unwrap();
    }
    for c in &hd {
        store
            .set_class_record(
                "hatDelta2",
                c,
                &ClassRecord {
                    status: ClassStatus::Unverified,
                    verification_dimension: None,
                    rule1: Some({
                        let mut r = rule1();
                        r["status"] = "fitted, not verified".into();
                        r
                    }),
                    ..verified()
                },
            )
            .unwrap();
    }
    // refused for the status itself (its rule-1 record is consistent)
    let err = store
        .check_insertable_records(false)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains(&format!(
            "hatDelta2 {}: fitted, not verified",
            OrderStore::class_name(&hd[0])
        )) && !err.contains("rule 1"),
        "{err}"
    );
    for c in &hd {
        store.set_class_record("hatDelta2", c, &exact()).unwrap();
    }
    store.check_insertable_records(false).unwrap();
    // an exact class carries its rule-1 record too, and keeps it
    let h0 = hd[0].clone();
    assert_eq!(
        store.class_record("hatDelta2", &h0).unwrap().unwrap().rule1,
        exact().rule1
    );
    store
        .set_class_record(
            "hatDelta2",
            &h0,
            &ClassRecord {
                status: ClassStatus::Exact,
                rule1: None,
                ..verified()
            },
        )
        .unwrap();
    let err = store
        .check_insertable_records(false)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains(&format!(
            "hatDelta2 {}: no rule-1 record",
            OrderStore::class_name(&h0)
        )),
        "{err}"
    );
    store
        .set_class_record(
            "hatDelta2",
            &h0,
            &ClassRecord {
                status: ClassStatus::Exact,
                ..verified()
            },
        )
        .unwrap();
    // an exact class whose rule-1 record says another status is refused
    let err = store
        .check_insertable_records(false)
        .unwrap_err()
        .to_string();
    assert!(err.contains("rule 1: status"), "{err}");
    store
        .set_class_record(
            "hatDelta2",
            &h0,
            &ClassRecord {
                rule1: Some(serde_json::json!({"status": "exact", "decided": false})),
                ..exact()
            },
        )
        .unwrap();
    let err = store
        .check_insertable_records(false)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("rule 1: the verification dimensions do not decide"),
        "{err}"
    );
    store
        .set_class_record("hatDelta2", &h0, &ClassRecord { ..exact() })
        .unwrap();
    store.check_insertable_records(false).unwrap();
    // a verification dimension that is a fit dimension is refused
    assert!(
        store
            .set_class_record(
                "E2",
                &c0,
                &ClassRecord {
                    verification_dimension: Some(8),
                    ..verified()
                }
            )
            .is_err()
    );
    // the Python layout: driver_record.fits.<entry>.<class joined by spaces>
    let doc: serde_json::Value = serde_json::from_str(&store.to_json().unwrap()).unwrap();
    let name = OrderStore::class_name(&c0);
    assert_eq!(
        doc["driver_record"]["fits"]["E2"][&name]["status"],
        "verified"
    );
    assert_eq!(
        doc["driver_record"]["fits"]["E2"][&name]["verification_dimension"],
        10
    );
    let again = OrderStore::from_json(&m, &store.to_json().unwrap()).unwrap();
    assert!(again.same_values(&store));
    assert_eq!(again.class_record("E2", &c0).unwrap(), Some(verified()));
}

#[test]
fn a_relaxed_normalisation_is_carried_and_reported() {
    let m = model("sm_one_family");
    let mut store = insertable_store(&m);
    store
        .set_restoring_normalisation("DeltaS2", Normalisation::Relaxed(vec!["Z[B] fixed".into()]))
        .unwrap();
    assert!(
        store
            .set_restoring_normalisation("nothing", Normalisation::Strict)
            .is_err()
    );
    let header = store.header().to_serde();
    assert_eq!(
        header["restoring_normalisation"]["DeltaS2"]["mode"],
        "relaxed"
    );
    let again = OrderStore::from_json(&m, &store.to_json().unwrap()).unwrap();
    assert_eq!(
        again.restoring_normalisation("DeltaS2"),
        Some(&Normalisation::Relaxed(vec!["Z[B] fixed".into()]))
    );
    let err = again
        .check_insertable_records(false)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("DeltaS2: relaxed normalisation (Z[B] fixed)"),
        "{err}"
    );
    again.check_insertable_records(true).unwrap();
}

// ------------------------------------------------------------------------------------- records, provenance and digests

/// The refusal of an edited store document: on read, or by the insertability
/// check (panics if the store is accepted and insertable).
fn refusal(m: &Model, doc: &serde_json::Value) -> String {
    match OrderStore::from_value(m, doc) {
        Err(e) => format!("read: {e}"),
        Ok(st) => match st.check_insertable_records(false) {
            Err(e) => format!("insertable: {e}"),
            Ok(()) => panic!("accepted and insertable: {doc:#}"),
        },
    }
}

fn first_class_record(doc: &mut serde_json::Value) -> &mut serde_json::Value {
    let fits = doc["driver_record"]["fits"]["E2"].as_object_mut().unwrap();
    let k = fits.keys().next().unwrap().clone();
    &mut fits[&k]
}

#[test]
fn every_missing_or_malformed_record_is_refused() {
    let m = model("sm_one_family");
    let mut store = insertable_store(&m);
    store
        .record_structural_zero(StructuralZero::new(
            2,
            vec![strings(&["B", "B"])],
            Some(admission(true)),
            Some(witness()),
        ))
        .unwrap();
    let base: serde_json::Value = serde_json::from_str(&store.to_json().unwrap()).unwrap();
    // the unchanged document is read and insertable
    OrderStore::from_value(&m, &base)
        .unwrap()
        .check_insertable_records(false)
        .unwrap();
    type Edit = fn(&mut serde_json::Value);
    let cases: Vec<(&str, Edit, &str)> = vec![
        (
            "header removed",
            |d| {
                d.as_object_mut().unwrap().remove("header");
            },
            "DeltaS2: no restoring normalisation recorded",
        ),
        (
            "normalisation record removed",
            |d| {
                d["header"]
                    .as_object_mut()
                    .unwrap()
                    .remove("restoring_normalisation");
            },
            "DeltaS2: no restoring normalisation recorded",
        ),
        (
            "normalisation key misspelt",
            |d| {
                let h = d["header"].as_object_mut().unwrap();
                let v = h.remove("restoring_normalisation").unwrap();
                h.insert("restoring_normalisaton".into(), v);
            },
            "unknown header key \"restoring_normalisaton\"",
        ),
        (
            "normalisation mode misspelt",
            |d| {
                d["header"]["restoring_normalisation"]["DeltaS2"]["mode"] = "strikt".into();
            },
            "restoring normalisation",
        ),
        (
            "strict with names",
            |d| {
                d["header"]["restoring_normalisation"]["DeltaS2"]["relaxed"] =
                    serde_json::json!(["x"]);
            },
            "the header's restoring_normalisation",
        ),
        (
            "normalisation of no entry",
            |d| {
                d["header"]["restoring_normalisation"]["NoSuchEntry"] =
                    serde_json::json!({"mode": "strict", "relaxed": []});
            },
            "no such entry",
        ),
        (
            "unknown header key",
            |d| {
                d["header"]["insertion_form"] = "W".into();
            },
            "unknown header key",
        ),
        (
            "one-leg record planted",
            |d| {
                d["header"]["not_insertable_one_leg"] = serde_json::json!({"E2": {"0": "1"}});
            },
            "not_insertable_one_leg",
        ),
        (
            "remainder shorter than its window",
            |d| {
                for e in d["entries"].as_array_mut().unwrap() {
                    if e["name"] == "E2" {
                        e["laurent"].as_object_mut().unwrap().remove("1,0");
                    }
                }
                let w = &mut d["header"]["windows"]["E2"];
                w["r_max"] = 0.into();
            },
            "E2: a remainder holds every key (n, 0) with 0 <= n <= T - L = 1; missing [(1, 0)]",
        ),
        (
            "class list removed",
            |d| {
                d["remainder_classes"].as_object_mut().unwrap().remove("E2");
            },
            "E2: no class list",
        ),
        (
            "class lists and driver record removed",
            |d| {
                let o = d.as_object_mut().unwrap();
                o.remove("remainder_classes");
                o.remove("driver_record");
            },
            "no class list",
        ),
        (
            "driver record removed",
            |d| {
                d.as_object_mut().unwrap().remove("driver_record");
            },
            "not recorded",
        ),
        (
            "verified without a verification dimension",
            |d| {
                first_class_record(d)
                    .as_object_mut()
                    .unwrap()
                    .remove("verification_dimension");
            },
            "verified without a verification dimension",
        ),
        (
            "verification dimension null",
            |d| {
                first_class_record(d)["verification_dimension"] = serde_json::Value::Null;
            },
            "verified without a verification dimension",
        ),
        (
            "verification dimension a string",
            |d| {
                first_class_record(d)["verification_dimension"] = "8".into();
            },
            "not an integer",
        ),
        (
            "verification dimension a float",
            |d| {
                first_class_record(d)["verification_dimension"] = serde_json::json!(10.0);
            },
            "not an integer",
        ),
        (
            "fit dimensions strings",
            |d| {
                first_class_record(d)["fit_dimensions"] = serde_json::json!(["6", "8"]);
            },
            "a fit dimension is not an integer",
        ),
        (
            "fit dimensions missing",
            |d| {
                first_class_record(d)
                    .as_object_mut()
                    .unwrap()
                    .remove("fit_dimensions");
            },
            "no fit dimensions",
        ),
        (
            "one fit dimension",
            |d| {
                first_class_record(d)["fit_dimensions"] = serde_json::json!([6]);
            },
            "fewer than two fit dimensions",
        ),
        (
            "verified in a fit dimension",
            |d| {
                first_class_record(d)["verification_dimension"] = serde_json::json!(8);
            },
            "verified in a fit dimension",
        ),
        (
            "rule-1 record removed",
            |d| {
                first_class_record(d)
                    .as_object_mut()
                    .unwrap()
                    .remove("rule1");
            },
            "no rule-1 record",
        ),
        (
            "rule-1 record not an object",
            |d| {
                first_class_record(d)["rule1"] = serde_json::json!([6, 8]);
            },
            "the rule-1 record is not an object",
        ),
        (
            "rule 1 not decided",
            |d| {
                first_class_record(d)["rule1"]["decided"] = false.into();
            },
            "do not decide every term",
        ),
        (
            "rule 1 decision missing",
            |d| {
                first_class_record(d)["rule1"]
                    .as_object_mut()
                    .unwrap()
                    .remove("decided");
            },
            "rule 1: no decision recorded",
        ),
        (
            "rule 1 with other fit dimensions",
            |d| {
                first_class_record(d)["rule1"]["fit"] = serde_json::json!([4, 6]);
            },
            "rule 1: fit dimensions [4, 6]",
        ),
        (
            "rule 1 without the verification dimension",
            |d| {
                first_class_record(d)["rule1"]["verification"] = serde_json::json!([6, 8]);
            },
            "the verification dimension 10 is not among [6, 8]",
        ),
        (
            "rule 1 with another status",
            |d| {
                first_class_record(d)["rule1"]["status"] = "fitted, not verified".into();
            },
            "rule 1: status",
        ),
        (
            "status misspelt",
            |d| {
                first_class_record(d)["status"] = "verifed".into();
            },
            "status",
        ),
        (
            "failed checks recorded",
            |d| {
                d["driver_record"]["failed_checks"] = serde_json::json!({"2": ["O3"]});
            },
            "failed checks at order 2: O3",
        ),
        (
            "structural zero: O1 not required",
            |d| {
                d["structural_zeros"][0]["admission"]["rows"][0]["required"] = false.into();
            },
            "O1: required = false",
        ),
        (
            "structural zero: a failed recommended row",
            |d| {
                d["structural_zeros"][0]["admission"]["rows"][3]["passed"] = false.into();
            },
            "O4: passed = false disagrees",
        ),
        (
            "structural zero: unknown field",
            |d| {
                d["structural_zeros"][0]["klass"] = serde_json::json!(["B", "B"]);
            },
            "unknown fields [\"klass\"]",
        ),
        (
            "structural zero: witness missing",
            |d| {
                d["structural_zeros"][0]
                    .as_object_mut()
                    .unwrap()
                    .remove("witness");
            },
            "witness",
        ),
        (
            "structural zero: chirality a number",
            |d| {
                d["structural_zeros"][0]["admission"]["chirality"]["Q"] = 1.into();
            },
            "the chirality of Q is a string",
        ),
        (
            "structural zero: one-leg class",
            |d| {
                d["structural_zeros"][0]["classes"] = serde_json::json!([["B"]]);
            },
            "one-leg class",
        ),
        (
            "structural zero: twice",
            |d| {
                let z = d["structural_zeros"][0].clone();
                d["structural_zeros"].as_array_mut().unwrap().push(z);
            },
            "a second record of the same order",
        ),
        (
            "structural zero: an order without its E<L>",
            |d| {
                d["structural_zeros"][0]["order"] = 3.into();
                d["structural_zeros"][0]["witness"]["orders"] = serde_json::json!([1, 2, 3]);
            },
            "no such entry",
        ),
    ];
    let mut report = Vec::new();
    for (what, edit, expected) in cases {
        let mut doc = base.clone();
        edit(&mut doc);
        let r = refusal(&m, &doc);
        assert!(
            r.contains(expected),
            "{what}: refused as {r:?}, expected {expected:?}"
        );
        report.push(format!("{what}: {r}"));
    }
    println!("{}", report.join("\n"));
}

#[test]
fn a_wrong_stored_decomposition_is_refused_before_writing() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    // the writer (coupling form too) checks every stored decomposition first (mi3)
    let m = model("sm_one_family");
    let fields = m.fields();
    let (q1, q2) = (element(0, "G_G_b1"), element(0, "G_G_e1"));
    let f = functional_of(&m, &[(&q1, "3/7"), (&q2, "-2")]);
    let with = |b1: &str| {
        let mut e =
            StoreEntry::new("DeltaS2", 2, Role::CtFinite, [((0, 0), f.clone())], "").unwrap();
        e.coefficients = Some(
            [(
                (0, 0),
                [
                    ("G_G_b1".to_owned(), b1.to_owned()),
                    ("G_G_e1".to_owned(), "-2".to_owned()),
                ]
                .into(),
            )]
            .into(),
        );
        let mut store = OrderStore::new("sm_one_family", 3).unwrap();
        store.add_basis(q1.clone(), fields).unwrap();
        store.add_basis(q2.clone(), fields).unwrap();
        // the tree's two-point part (the propagators) and the decomposed entry
        let tree = store_support::restricted_store(&m, &order_two_store(&m), &[]);
        store.add(tree.entry("S0").unwrap().clone()).unwrap();
        store.add(e).unwrap();
        store
    };
    let mut o = feynkit_renorm::writer::WriterOptions::couplings(&m);
    o.split_full_objects = true;
    feynkit_renorm::writer::write_model(&m, &with("3/7"), &o).expect("the right decomposition");
    let err = feynkit_renorm::writer::write_model(&m, &with("3/8"), &o)
        .unwrap_err()
        .to_string();
    assert!(err.contains("differs from its decomposition"), "{err}");
}
