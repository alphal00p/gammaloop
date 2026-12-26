//! The B\* remainders written to and read from the order store (its header
//! records the key window of every entry): plain entries formed from the
//! oracle's toy slice are written as functionals, added to a store of their
//! target (keys outside the window refused), read back from its JSON with the
//! same values and windows, and checked in the inserted form (C4 on the `(0,
//! 0)` key of `hatDelta<L>`, names and key windows).

mod store_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    checks::{check_bstar_keys, check_store_form},
    functional::LocalFunctional,
    remainders::{
        Channels, Coords, PlainEntry, RATIONAL, coords_from_json, ghost0_remainders,
        ghost1_remainders, key_skeleton, parse_class_key, plain_bstar_entries, to_store_entries,
    },
    store::OrderStore,
};
use serde_json::Value;
use store_support::{json, model, order_two_store};

/// The plain entries of one family-target case of the oracle's toy slice.
fn slice_entries(case: &str) -> (u32, Vec<PlainEntry>) {
    let doc = json("bstar/chain.json");
    let mut out = Vec::new();
    let mut target = 0;
    for r in doc["cases"][case].as_array().unwrap() {
        let order = r["order"].as_u64().unwrap() as u32;
        target = r["target"].as_u64().unwrap() as u32;
        let per: BTreeMap<(u32, u32), Coords> = r["keys"]
            .as_object()
            .unwrap()
            .iter()
            .map(|(k, v)| (parse_class_key(k).unwrap(), coords_from_json(v).unwrap()))
            .collect();
        let keys: Channels = [(RATIONAL.to_owned(), per)].into_iter().collect();
        if r["ghost_number"] == 0 {
            let g0 = ghost0_remainders(&keys, order, target).unwrap();
            out.extend(plain_bstar_entries(Some(&g0), None, |m| m == "qhat2").unwrap());
        } else {
            let mut tree: BTreeMap<i32, feynkit_renorm::remainders::Coords> = r
                .get("tree")
                .and_then(Value::as_object)
                .into_iter()
                .flatten()
                .map(|(e, v)| (e.parse().unwrap(), coords_from_json(v).unwrap()))
                .collect();
            let upto = r["tree_upto"].as_i64().expect("tree depth") as i32;
            // the oracle drops zero tree coefficients; its depth is stated: zeros explicit
            for n in 0..=upto {
                tree.entry(n).or_default();
            }
            let g1 = ghost1_remainders(&keys, &tree, order, target, upto).unwrap();
            out.extend(plain_bstar_entries(None, Some(&g1), |m| m == "qhat2").unwrap());
        }
    }
    (target, out)
}

/// Functionals for the toy's two coordinates, per ghost number, taken from the
/// synthetic order-2 store (ghost 0: two terms of `E2`; ghost 1: a barred term
/// of `Lambda2` and the hatted `hatDelta2[(0, 0)]`).
fn elements(store: &OrderStore) -> [BTreeMap<String, LocalFunctional>; 2] {
    let e2 = store.entry("E2").unwrap();
    let h2 = store.entry("hatDelta2").unwrap();
    let l2 = store.entry("Lambda2").unwrap();
    [
        BTreeMap::from([
            ("qbar2".to_owned(), e2.coefficient((0, 0))),
            ("qhat2".to_owned(), e2.coefficient((1, 0))),
        ]),
        BTreeMap::from([
            ("qbar2".to_owned(), l2.coefficient((1, -1))),
            ("qhat2".to_owned(), h2.coefficient((0, 0))),
        ]),
    ]
}

#[test]
fn remainders_are_written_to_and_read_from_the_store() {
    let m = model("sm_one_family");
    let synthetic = order_two_store(&m);
    check_store_form(&synthetic).unwrap();
    let [g0, g1] = elements(&synthetic);
    for case in ["GF@3", "GF@4", "M2@3", "GFsq@3"] {
        let (target, plain) = slice_entries(case);
        let mut store = OrderStore::new(m.name(), target).unwrap();
        for e in &plain {
            let els = if e.name.starts_with('E') || e.name.starts_with("deltaS") {
                &g0
            } else {
                &g1
            };
            let written = to_store_entries(std::slice::from_ref(e), els, m.fields()).unwrap();
            store.add(written[0].clone()).unwrap();
        }
        // the header's windows are those of the plain entries
        let windows: BTreeMap<_, _> = store.windows().into_iter().collect();
        for e in &plain {
            assert_eq!(windows[&e.name], e.window(target), "{case} {}", e.name);
        }
        let again = OrderStore::from_json(&m, &store.to_json().unwrap()).unwrap();
        assert!(again.same_values(&store), "{case}: JSON round trip");
        check_store_form(&again).unwrap();
        check_bstar_keys(&key_skeleton(&again), false).unwrap();
        // one key too deep is refused by the store itself
        let mut deep = plain.iter().find(|e| e.name == "E1").unwrap().clone();
        deep.laurent.insert((target, 0), deep.coefficient((0, 0)));
        let written = to_store_entries(&[deep], &g0, m.fields()).unwrap();
        let mut fresh = OrderStore::new(m.name(), target).unwrap();
        assert!(
            fresh.add(written[0].clone()).is_err(),
            "{case}: a key below the window of the target"
        );
    }
}

/// C4 on the inserted form: a `hatDelta<L>[(0, 0)]` with a barred term is
/// refused naming the entry and the key.
#[test]
fn a_four_dimensional_hat00_in_the_store_is_refused() {
    let m = model("sm_one_family");
    let synthetic = order_two_store(&m);
    let mut store = OrderStore::new(m.name(), synthetic.target()).unwrap();
    for e in synthetic.entries() {
        let mut e = e.clone();
        if e.name == "hatDelta2" {
            let barred = synthetic.entry("Lambda2").unwrap().coefficient((1, -1));
            let both =
                LocalFunctional::integrate(e.coefficient((0, 0)).density() + barred.density())
                    .unwrap();
            e.laurent.insert((0, 0), both);
        }
        store.add(e).unwrap();
    }
    let err = check_store_form(&store).unwrap_err();
    assert!(
        err.to_string().contains("entry 'hatDelta2', key (0, 0)"),
        "{err}"
    );
}

/// The power of `pi` in every term of a functional (`None`: a term without it).
fn pi_powers(f: &LocalFunctional) -> std::collections::BTreeSet<Option<i64>> {
    use symbolica::atom::{AtomCore, AtomView, Symbol};
    let e = f.density().expression().expand();
    let terms: Vec<AtomView> = match e.as_view() {
        AtomView::Add(a) => a.iter().collect(),
        v => vec![v],
    };
    terms
        .iter()
        .map(|t| {
            let mut p = None;
            t.visitor(&mut |a| {
                if let AtomView::Pow(pw) = a {
                    let (b, x) = pw.get_base_exp();
                    if matches!(b, AtomView::Var(v) if v.get_symbol() == Symbol::PI) {
                        p = x.to_owned().to_canonical_string().parse().ok();
                    }
                }
                true
            });
            p
        })
        .collect()
}

/// The written coefficients carry the loop factor `(1/(16 pi^2))^L` of their
/// entry (on top of what the element functional carries).
#[test]
fn written_remainders_carry_the_loop_factor() {
    let m = model("sm_one_family");
    let synthetic = order_two_store(&m);
    let [g0, _] = elements(&synthetic);
    let base = pi_powers(&g0["qbar2"]);
    assert_eq!(base.len(), 1, "{base:?}");
    let b = base.into_iter().next().unwrap().unwrap_or(0);
    let (_, plain) = slice_entries("GF@3");
    for e in plain.iter().filter(|e| e.name.starts_with('E')) {
        let written = to_store_entries(std::slice::from_ref(e), &g0, m.fields()).unwrap();
        for (k, f) in &written[0].laurent {
            if f.is_zero() {
                continue;
            }
            let want = Some(b - 2 * i64::from(e.loop_order));
            assert_eq!(
                pi_powers(f),
                [want]
                    .into_iter()
                    .collect::<std::collections::BTreeSet<_>>(),
                "{} {k:?}",
                e.name
            );
        }
    }
}
