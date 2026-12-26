//! The B\* remainders on plain data against the oracle: the exact toy reference
//! per family, class and `(n, 0)` key at targets 3 and 4, the oracle's
//! formation on the toy slice, its windows, and its refusals (C5, the pole
//! identity, the tree depth, `P D_0`). Every expected value is read from a
//! fixture (`tests/fixtures/bstar`, provenance in `provenance.json`); none is
//! typed here.

mod bstar_support;

use std::collections::BTreeMap;

use bstar_support::*;
use feynkit_renorm::remainders::{
    BstarError, Channels, Coords, GhostOne, GhostZero, PlainEntry, PlainStore, RATIONAL,
    auxiliary_window, coords_from_json, ghost0_remainders, ghost1_remainders, insertion_window,
    is_zero, neg, parse_class_key, plain_bstar_entries, rational, remainder_keys, sub,
};
use serde_json::Value;

/// `{"mono r,k": "p/q"}` -> channel "1": `(r, k)` -> `{mono: p/q}`.
fn reference_keys(v: &Value) -> Channels {
    let mut per: BTreeMap<(u32, u32), Coords> = BTreeMap::new();
    for (k, c) in v.as_object().expect("keys") {
        let (mono, rk) = k.split_once(' ').expect("'mono r,k'");
        let rk = parse_class_key(rk).expect("key");
        let slot = per.entry(rk).or_default();
        let x = rational(c.as_str().expect("rational")).expect("rational");
        *slot =
            feynkit_renorm::remainders::add(slot, &[(mono.to_owned(), x)].into_iter().collect());
    }
    [(RATIONAL.to_owned(), per)].into_iter().collect()
}

fn by_n(v: Option<&Value>) -> BTreeMap<u32, Coords> {
    v.and_then(Value::as_object)
        .into_iter()
        .flatten()
        .map(|(n, c)| (n.parse().expect("n"), coords_from_json(c).expect("coords")))
        .collect()
}

fn same(a: &Coords, b: &Coords) -> bool {
    is_zero(&sub(a, b))
}

fn reference_aux(v: &Value) -> BTreeMap<(u32, i32), Coords> {
    reference_keys(v)
        .remove(RATIONAL)
        .unwrap_or_default()
        .into_iter()
        .filter(|(_, c)| !is_zero(c))
        .map(|((r, k), c)| ((r, -(k as i32)), c))
        .collect()
}

/// The remainders of every class of every family of the exact toy reference
/// at targets 3 and 4, per `(n, 0)` key, by value: `E*^(L)[n]` and
/// `hatDelta*^(L)[n]` for `L <= T - 1` (exactly the keys `n <= T - L`), the
/// auxiliary keys (exactly the certified window), the true poles, and the
/// loop and tree parts of `hatDelta*`. The tree side below `eps^0` is the
/// toy's own (`b_d deltaS` is defined there by the pole identity), so the
/// pole identity is not tested on these data (it is on the oracle slice and
/// on `locality.json`).
#[test]
fn remainders_per_key_against_the_exact_toy_reference() {
    let doc = json("bstar/toy_bstar_reference.json");
    let mut compared = BTreeMap::<u32, usize>::new();
    let mut families = 0;
    for (fam, f) in doc["families"].as_object().expect("families") {
        let target = f["target"].as_u64().expect("target") as u32;
        if !(3..=4).contains(&target) {
            continue;
        }
        families += 1;
        for (cls, x) in f["classes"].as_object().expect("classes") {
            let order = x["order"].as_u64().expect("order") as u32;
            let keys = reference_keys(&x["class_keys_Kf"]);
            assert!(
                x["class_keys_transcendental"]
                    .as_array()
                    .is_some_and(Vec::is_empty),
                "{fam} {cls}: the toy keys are rational"
            );
            let what = format!("{fam}@{target} {cls}");
            if x["ghost"] == 0 {
                let g0 = ghost0_remainders(&keys, order, target).expect("ghost 0");
                for (j, v) in by_n(x.get("deltaS_Bstar_pole_j")) {
                    assert!(same(&g0.delta_s[RATIONAL][&j], &v), "{what}: deltaS[{j}]");
                }
                if order >= target {
                    continue;
                }
                assert_eq!(
                    x["Estar_depth"].as_u64(),
                    Some(u64::from(target - order)),
                    "{what}"
                );
                let e = by_n(x.get("Estar"));
                assert!(
                    e.keys().all(|n| *n <= target - order),
                    "{what}: E* deeper than the window"
                );
                for n in 0..=target - order {
                    let want = e.get(&n).cloned().unwrap_or_default();
                    assert!(same(&g0.e[RATIONAL][&n], &want), "{what}: E*[{n}]");
                    *compared.entry(target).or_default() += 1;
                }
                let aux = reference_aux(&x["aux_keys_stored"]);
                let got: BTreeMap<_, _> = g0.delta_s_eta[RATIONAL]
                    .iter()
                    .map(|(k, v)| (*k, neg(v)))
                    .collect();
                assert_eq!(got, aux, "{what}: deltaS_eta = -K_f on the window");
            } else {
                let parts = x["hatDelta_loop_and_tree_parts"]
                    .as_object()
                    .expect("parts");
                let mut tree: BTreeMap<i32, Coords> = parts
                    .iter()
                    .map(|(n, p)| {
                        (
                            n.parse().expect("n"),
                            coords_from_json(&p["tree_part"]).expect("tree"),
                        )
                    })
                    .collect();
                // the toy's b_d deltaS: minus the loop poles (its definition)
                for j in 1..=order {
                    let pole = feynkit_renorm::remainders::total(
                        keys[RATIONAL]
                            .iter()
                            .filter(|((r, k), _)| i64::from(*k) - i64::from(*r) == i64::from(j))
                            .map(|(_, v)| v),
                    );
                    tree.insert(-(j as i32), neg(&pole));
                }
                if order >= target {
                    continue;
                }
                complete_tree(&mut tree, (target - order) as i32);
                let g1 = ghost1_remainders(&keys, &tree, order, target, (target - order) as i32)
                    .expect("ghost 1");
                assert_eq!(
                    x["hatDelta_depth"].as_u64(),
                    Some(u64::from(target - order)),
                    "{what}"
                );
                let h = by_n(x.get("hatDelta_star"));
                assert!(
                    h.keys().all(|n| *n <= target - order),
                    "{what}: hatDelta* deeper than the window"
                );
                for n in 0..=target - order {
                    let want = h.get(&n).cloned().unwrap_or_default();
                    let got = &g1.hat[RATIONAL][&n];
                    let got = if n == 0 {
                        // [0] is written in the hatted subspace (P D_0 = 0 asserted by plain_bstar_entries)
                        got.iter()
                            .filter(|(m, _)| m.contains("hat"))
                            .map(|(a, b)| (a.clone(), b.clone()))
                            .collect()
                    } else {
                        got.clone()
                    };
                    assert!(same(&got, &want), "{what}: hatDelta*[{n}]");
                    let p = &parts[&n.to_string()];
                    assert!(
                        same(
                            &g1.loop_part[RATIONAL][&n],
                            &coords_from_json(&p["loop_part"]).unwrap()
                        ) || n == 0,
                        "{what}: loop part [{n}]"
                    );
                    *compared.entry(target).or_default() += 1;
                }
                let aux = reference_aux(&x["aux_keys_stored"]);
                assert_eq!(
                    g1.lambda[RATIONAL], aux,
                    "{what}: Lambda = K_f on the window"
                );
                assert!(
                    x["gate2_P_eta0_terms"]
                        .as_object()
                        .is_some_and(|o| o.is_empty())
                );
            }
        }
    }
    // every family of targets 3 and 4 in the fixture was compared (no count typed here)
    let in_fixture = doc["families"]
        .as_object()
        .unwrap()
        .values()
        .filter(|f| (3..=4).contains(&f["target"].as_u64().unwrap()))
        .count();
    assert!(
        families == in_fixture && families > 0,
        "{families} of {in_fixture}"
    );
    assert!(compared[&3] > 0 && compared[&4] > 0, "{compared:?}");
    eprintln!("per-key comparisons: {compared:?}");
}

/// The values at `L = T` of the reference (depth 0, not stored at target `T`)
/// equal the `n = 0` remainders formed at target `T + 1`.
#[test]
fn top_order_depth_zero_values() {
    let doc = json("bstar/toy_bstar_reference.json");
    let mut n = 0;
    for f in doc["families"].as_object().unwrap().values() {
        let target = f["target"].as_u64().unwrap() as u32;
        for x in f["classes"].as_object().unwrap().values() {
            let order = x["order"].as_u64().unwrap() as u32;
            if order != target || x["ghost"] != 0 {
                continue;
            }
            assert!(remainder_keys(order, target).unwrap().is_empty());
            let g0 =
                ghost0_remainders(&reference_keys(&x["class_keys_Kf"]), order, target + 1).unwrap();
            let want = by_n(x.get("Estar")).remove(&0).unwrap_or_default();
            assert!(same(&g0.e[RATIONAL][&0], &want));
            n += 1;
        }
    }
    assert!(n > 0);
}

fn chain_input(r: &Value) -> (Channels, BTreeMap<i32, Coords>) {
    let per: BTreeMap<(u32, u32), Coords> = r["keys"]
        .as_object()
        .unwrap()
        .iter()
        .map(|(k, v)| (parse_class_key(k).unwrap(), coords_from_json(v).unwrap()))
        .collect();
    let tree = r
        .get("tree")
        .and_then(Value::as_object)
        .into_iter()
        .flatten()
        .map(|(e, v)| (e.parse().unwrap(), coords_from_json(v).unwrap()))
        .collect();
    ([(RATIONAL.to_owned(), per)].into_iter().collect(), tree)
}

/// The `"r,e"` keys of the oracle's formation outputs (always with `r`).
fn out_key(k: &str) -> (u32, i32) {
    let (r, e) = k.split_once(',').expect("r,e");
    (r.parse().unwrap(), e.parse().unwrap())
}

fn check_ghost0(out: &Value, g0: &GhostZero, what: &str) {
    for (j, v) in by_n(out.get("deltaS")) {
        assert!(same(&g0.delta_s[RATIONAL][&j], &v), "{what}: deltaS[{j}]");
    }
    let e = by_n(out.get("E"));
    assert_eq!(
        e.keys().collect::<Vec<_>>(),
        g0.e[RATIONAL].keys().collect::<Vec<_>>(),
        "{what}: E keys"
    );
    for (n, v) in e {
        assert!(same(&g0.e[RATIONAL][&n], &v), "{what}: E[{n}]");
    }
    let aux: BTreeMap<(u32, i32), Coords> = out["deltaS_eta"]
        .as_object()
        .unwrap()
        .iter()
        .map(|(k, v)| (out_key(k), coords_from_json(v).unwrap()))
        .collect();
    assert_eq!(g0.delta_s_eta[RATIONAL], aux, "{what}: deltaS_eta");
}

fn check_ghost1(out: &Value, g1: &GhostOne, what: &str) {
    for (field, got) in [
        ("hat", &g1.hat[RATIONAL]),
        ("loop", &g1.loop_part[RATIONAL]),
        ("tree", &g1.tree),
    ] {
        let want = by_n(out.get(field));
        assert_eq!(
            want.keys().collect::<Vec<_>>(),
            got.keys().collect::<Vec<_>>(),
            "{what}: {field} keys"
        );
        for (n, v) in want {
            assert!(same(&got[&n], &v), "{what}: {field}[{n}]");
        }
    }
    let aux: BTreeMap<(u32, i32), Coords> = out["Lambda"]
        .as_object()
        .unwrap()
        .iter()
        .map(|(k, v)| (out_key(k), coords_from_json(v).unwrap()))
        .collect();
    assert_eq!(g1.lambda[RATIONAL], aux, "{what}: Lambda");
}

/// The oracle's formation on its slice of the toy (7 family-target cases, 31
/// class records): every output and every plain entry equal.
#[test]
fn formation_equals_the_oracle_on_the_toy_slice() {
    let doc = json("bstar/chain.json");
    let mut records = 0;
    for (case, list) in doc["cases"].as_object().unwrap() {
        for r in list.as_array().unwrap() {
            records += 1;
            let what = format!("{case} {} order {}", r["class"], r["order"]);
            let order = r["order"].as_u64().unwrap() as u32;
            let target = r["target"].as_u64().unwrap() as u32;
            let (keys, mut tree) = chain_input(r);
            let entries: Vec<PlainEntry> = r["entries"]
                .as_array()
                .unwrap()
                .iter()
                .map(|e| PlainEntry::from_json(e).unwrap())
                .collect();
            let got = if r["ghost_number"] == 0 {
                let g0 = ghost0_remainders(&keys, order, target).unwrap();
                check_ghost0(&r["out"], &g0, &what);
                plain_bstar_entries(Some(&g0), None, |m| m == "qhat2").unwrap()
            } else {
                let upto = r["tree_upto"]
                    .as_i64()
                    .expect("every ghost-1 record states its tree depth")
                    as i32;
                complete_tree(&mut tree, upto);
                let g1 = ghost1_remainders(&keys, &tree, order, target, upto).unwrap();
                check_ghost1(&r["out"], &g1, &what);
                plain_bstar_entries(None, Some(&g1), |m| m == "qhat2").unwrap()
            };
            // values equal key by key; the oracle drops zero keys, this writer writes every key
            // of the window (zeros included) so that its header window is the written one
            let nonzero = |es: &[PlainEntry]| -> Vec<PlainEntry> {
                es.iter()
                    .map(|e| {
                        let mut e = e.clone();
                        e.laurent.retain(|_, v| !is_zero(v));
                        e
                    })
                    .collect()
            };
            assert_eq!(nonzero(&got), nonzero(&entries), "{what}: plain entries");
            for e in &got {
                let l = e.loop_order;
                let want: Vec<(u32, i32)> = if e.vertex {
                    remainder_keys(l, target).unwrap()
                } else {
                    auxiliary_window(l, target)
                        .unwrap()
                        .into_iter()
                        .map(|(r, k)| (r, -(k as i32)))
                        .collect()
                };
                let mut want = want;
                want.sort();
                assert_eq!(
                    e.keys(),
                    want,
                    "{what}: {} writes every key of its window",
                    e.name
                );
            }
            for e in &got {
                assert_eq!(
                    PlainEntry::from_json(&e.to_json()).unwrap(),
                    *e,
                    "{what}: JSON round trip"
                );
            }
        }
    }
    let in_fixture: usize = doc["cases"]
        .as_object()
        .unwrap()
        .values()
        .map(|v| v.as_array().unwrap().len())
        .sum();
    assert!(
        records == in_fixture && records > 0,
        "{records} of {in_fixture}"
    );
}

/// The windows equal the oracle's table (orders and targets 1..5).
#[test]
fn windows_equal_the_oracle() {
    let doc = json("bstar/locality.json");
    let pairs = |v: &Value| -> Vec<(i64, i64)> {
        v.as_array()
            .unwrap()
            .iter()
            .map(|p| (p[0].as_i64().unwrap(), p[1].as_i64().unwrap()))
            .collect()
    };
    let mut n = 0;
    for (lt, w) in doc["cases"]["windows"].as_object().unwrap() {
        let (l, t) = lt.split_once(',').unwrap();
        let (l, t): (u32, u32) = (l.parse().unwrap(), t.parse().unwrap());
        let rk: Vec<(i64, i64)> = remainder_keys(l, t)
            .unwrap()
            .iter()
            .map(|k| (i64::from(k.0), i64::from(k.1)))
            .collect();
        assert_eq!(rk, pairs(&w["remainder_keys"]), "{lt}");
        let aw: Vec<(i64, i64)> = auxiliary_window(l, t)
            .unwrap()
            .iter()
            .map(|k| (i64::from(k.0), i64::from(k.1)))
            .collect();
        assert_eq!(aw, pairs(&w["auxiliary_window"]), "{lt}");
        let iw: Vec<(i64, i64)> = insertion_window(l, t)
            .unwrap()
            .iter()
            .map(|k| (i64::from(k.0), i64::from(k.1)))
            .collect();
        assert_eq!(iw, pairs(&w["insertion_window"]), "{lt}");
        n += 1;
    }
    assert!(n >= 20);
}

/// C5, the pole identity per `j`, the tree window and depth, the ultraviolet
/// keys and `P D_0 = 0`: the same outcome as the oracle on every case, the
/// same error class, and every entry, key, class or order the oracle's
/// message names is named.
#[test]
fn refusals_equal_the_oracle() {
    let doc = json("bstar/locality.json");
    for c in doc["cases"]["cases"].as_array().unwrap() {
        let name = c["name"].as_str().unwrap();
        let i = &c["input"];
        let order = i["order"].as_u64().unwrap() as u32;
        let target = i["target"].as_u64().unwrap() as u32;
        let mut keys = Channels::new();
        for (t, per) in i["keys"].as_object().unwrap() {
            let slot = keys.entry(t.clone()).or_default();
            for (k, v) in per.as_object().unwrap() {
                slot.insert(parse_class_key(k).unwrap(), coords_from_json(v).unwrap());
            }
        }
        let got: Result<(), BstarError> = if i["ghost"] == 0 {
            ghost0_remainders(&keys, order, target).map(|_| ())
        } else {
            let mut tree: BTreeMap<i32, Coords> = i
                .get("tree")
                .and_then(Value::as_object)
                .into_iter()
                .flatten()
                .map(|(e, v)| (e.parse().unwrap(), coords_from_json(v).unwrap()))
                .collect();
            // the oracle's cases give the tree depth only where they test it; elsewhere their
            // trees are complete to the window, which is stated here explicitly
            let upto = i
                .get("tree_upto")
                .and_then(Value::as_i64)
                .map_or((target - order) as i32, |x| x as i32);
            complete_tree(&mut tree, upto);
            ghost1_remainders(&keys, &tree, order, target, upto).and_then(|g1| {
                if name.starts_with("P D_0") {
                    plain_bstar_entries(None, Some(&g1), |n| n.ends_with("_e")).map(|_| ())
                } else {
                    Ok(())
                }
            })
        };
        // The tagged ghost-0 rule admits zeta3 at order 3 at the key (0, 1) only. The oracle predates
        // the per-key rule and accepts zeta3 at (1, 1); C5 refuses it here, naming the monomial and the key (the
        // fixture is kept as exported).
        if name == "zeta3 at order 3" {
            let e = got.expect_err("zeta3 at (1, 1), tagged ghost 0, order 3: refused");
            assert_eq!(e.oracle_class(), "NonLocalRemainder", "{name}: {e}");
            assert!(
                e.to_string().contains("\"zeta3\" at key (1, 1)"),
                "{name}: {e}"
            );
            continue;
        }
        same_outcome(name, &c["outcome"], got);
    }
}

/// The plain store's JSON round trip, with the header (target, key windows,
/// one-leg records) written and checked on reading; a header that disagrees
/// is refused.
#[test]
fn plain_store_header_round_trip() {
    let doc = json("bstar/stores.json");
    let first = &doc["cases"][0];
    let mut store = PlainStore::from_json(&first["store"]).unwrap();
    let again = PlainStore::from_json(&store.to_json()).unwrap();
    assert_eq!(again, store);
    let w = store.windows();
    assert!(
        w.iter()
            .any(|(n, k)| n == "E1" && k.depth == Some(i64::from(store.target) - 1))
    );
    // a one-leg part moves to the header (not insertable) and the round trip keeps it
    store.basis.insert(
        "gh_one".into(),
        feynkit_renorm::remainders::Element {
            class: vec!["gh".into()],
            form: feynkit_renorm::remainders::Form::Hatted,
        },
    );
    let h = store
        .entries
        .iter_mut()
        .find(|e| e.name == "hatDelta1")
        .unwrap();
    h.laurent
        .get_mut(&(0, 0))
        .unwrap()
        .insert("gh_one".into(), rational("1/3").unwrap());
    let moved = store.split_one_leg("hatDelta1").unwrap();
    assert_eq!(moved, vec![vec!["gh".to_owned()]]);
    assert!(
        !store
            .entry("hatDelta1")
            .unwrap()
            .coefficient((0, 0))
            .contains_key("gh_one")
    );
    let again = PlainStore::from_json(&store.to_json()).unwrap();
    assert_eq!(again, store);
    let mut doc2 = store.to_json();
    doc2["header"]["target"] = Value::from(store.target + 1);
    assert!(
        PlainStore::from_json(&doc2).is_err(),
        "a header that disagrees"
    );
}

fn ch(items: &[((u32, u32), &str, &str)]) -> Channels {
    let mut per: BTreeMap<(u32, u32), Coords> = BTreeMap::new();
    for (k, n, v) in items {
        let slot = per.entry(*k).or_default();
        *slot = feynkit_renorm::remainders::add(
            slot,
            &feynkit_renorm::remainders::coords(&[(n, v)]).unwrap(),
        );
    }
    [(RATIONAL.to_owned(), per)].into_iter().collect()
}

/// A tree that stops at `eps^0` while `hatDelta*`
/// needs `eps^1` and `eps^2`. The depth is a required argument (no default);
/// stated honestly it is refused naming the missing powers, and the same
/// data with the full tree give the correct `hatDelta*[1]`.
#[test]
fn the_tree_depth_is_required_and_a_shallow_tree_is_refused() {
    let keys = ch(&[
        ((0, 1), "qhat2", "1/2"),
        ((1, 1), "qhat2", "1/12"),
        ((2, 1), "qbar2", "-1/12"),
    ]);
    let mut tree = BTreeMap::new();
    tree.insert(
        -1,
        feynkit_renorm::remainders::coords(&[("qhat2", "-1/2")]).unwrap(),
    );
    tree.insert(
        0,
        feynkit_renorm::remainders::coords(&[("qhat2", "23/40")]).unwrap(),
    );
    let err = ghost1_remainders(&keys, &tree, 1, 3, 0).unwrap_err();
    assert!(
        matches!(err, BstarError::Input(_)) && err.to_string().contains("missing n = [1, 2]"),
        "{err}"
    );
    let mut full = tree.clone();
    full.insert(
        1,
        feynkit_renorm::remainders::coords(&[("qbar2", "-1/48")]).unwrap(),
    );
    // N-b1: the depth is read from the tree. The tree reaches eps^1 only: declared 2 (or 5) it is
    // refused (else hatDelta*[2] would lose its tree part and E1's -5/48 would read -1/12 in the
    // case of the defect); declared 1 it is shallow.
    for declared in [2, 5] {
        let err = ghost1_remainders(&keys, &full, 1, 3, declared).unwrap_err();
        assert!(
            matches!(err, BstarError::Input(_))
                && err.to_string().contains("highest coefficient is at eps^1"),
            "{err}"
        );
    }
    // the tree that stops at eps^0: no eps^1 coefficient, depth declared 2 with an eps^2 entry
    let mut e1 = tree.clone();
    e1.insert(2, feynkit_renorm::remainders::coords(&[]).unwrap());
    let err = ghost1_remainders(&keys, &e1, 1, 3, 2).unwrap_err();
    assert!(err.to_string().contains("for n = [1]"), "{err}");
    let err = ghost1_remainders(&keys, &full, 1, 3, 1).unwrap_err();
    assert!(err.to_string().contains("missing n = [2]"), "{err}");
    full.insert(2, feynkit_renorm::remainders::coords(&[]).unwrap());
    let g1 = ghost1_remainders(&keys, &full, 1, 3, 2).unwrap();
    let want = feynkit_renorm::remainders::add(
        &feynkit_renorm::remainders::coords(&[("qbar2", "-1/12")]).unwrap(),
        &feynkit_renorm::remainders::coords(&[("qbar2", "-1/48")]).unwrap(),
    );
    assert!(same(&g1.hat[RATIONAL][&1], &want));
    // a ghost-1 class without its tree depth is refused by name
    let cls = feynkit_renorm::remainders::ClassKeys {
        class: vec!["gh".into(), "phi".into()],
        ghost_number: 1,
        order: 1,
        keys,
        tree: full,
        tree_upto: None,
    };
    let err = cls.entries(3, |n| n.contains("hat")).unwrap_err();
    assert!(
        err.to_string()
            .contains("tree side was expanded is not given"),
        "{err}"
    );
}

/// No B* entry is written at `L >= T`.
#[test]
fn no_entry_at_an_order_not_below_the_target() {
    let keys = ch(&[((0, 1), "qbar2", "-1/2"), ((1, 1), "qbar2", "1/6")]);
    let g0 = ghost0_remainders(&keys, 1, 1).unwrap();
    let err = plain_bstar_entries(Some(&g0), None, |n| n.contains("hat")).unwrap_err();
    assert!(err.to_string().contains("entry 'E1'"), "{err}");
}

/// A key given twice, in two spellings or
/// raw in the JSON text, is refused by name; two entries of one name too.
#[test]
fn duplicated_keys_and_entries_are_refused() {
    let doc = json("bstar/stores.json");
    let base = doc["cases"][0]["store"].clone();
    let lam = |f: &dyn Fn(&mut serde_json::Map<String, Value>)| {
        let mut s = base.clone();
        let e = s["entries"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|e| e["name"] == "Lambda1")
            .unwrap();
        f(e["laurent"].as_object_mut().unwrap());
        s
    };
    // a second spelling of (0, 0) / (1, -1)
    let s = lam(&|m| {
        m.insert("0,0".into(), serde_json::json!({}));
    });
    assert!(
        PlainStore::from_json(&s)
            .unwrap_err()
            .to_string()
            .contains("canonical spelling")
    );
    let s = lam(&|m| {
        let v = m["1,-1"].clone();
        m.insert("1, -1".into(), v);
    });
    assert!(
        PlainStore::from_json(&s)
            .unwrap_err()
            .to_string()
            .contains("canonical spelling")
    );
    // a raw duplicate in the text
    let text =
        serde_json::to_string(&base)
            .unwrap()
            .replacen("\"1,-1\":", "\"1,-1\":{},\"1,-1\":", 1);
    let err = PlainStore::from_json_text(&text).unwrap_err();
    assert!(err.to_string().contains("occur twice"), "{err}");
    assert!(PlainStore::from_json_text(&serde_json::to_string(&base).unwrap()).is_ok());
    // two entries of one name
    let mut s = base.clone();
    let first = s["entries"][0].clone();
    s["entries"].as_array_mut().unwrap().push(first);
    assert!(
        PlainStore::from_json(&s)
            .unwrap_err()
            .to_string()
            .contains("unique entry names")
    );
    // a record that lists a class twice
    let mut s = base.clone();
    let rec = s["remainder_classes"]["hatDelta1"][0].clone();
    s["remainder_classes"]["hatDelta1"]
        .as_array_mut()
        .unwrap()
        .push(rec);
    assert!(
        PlainStore::from_json(&s)
            .unwrap_err()
            .to_string()
            .contains("twice")
    );
}

/// The computed classes of one ghost number only.
#[test]
fn computed_classes_are_per_ghost_number() {
    let mk = |c: &[&str], g: i32| feynkit_renorm::remainders::ClassKeys {
        class: c.iter().map(|x| (*x).to_owned()).collect(),
        ghost_number: g,
        order: 1,
        keys: Channels::new(),
        tree: BTreeMap::new(),
        tree_upto: Some(2),
    };
    let data = [
        mk(&["phi", "phi"], 0),
        mk(&["phi", "gh"], 1),
        mk(&["phi", "phi"], 0),
    ];
    assert_eq!(
        feynkit_renorm::remainders::computed_classes(&data, 0),
        vec![vec!["phi".to_owned(), "phi".to_owned()]]
    );
    assert_eq!(
        feynkit_renorm::remainders::computed_classes(&data, 1),
        vec![vec!["gh".to_owned(), "phi".to_owned()]]
    );
}

/// The insertion form is written in the header and read back.
#[test]
fn the_insertion_form_is_recorded() {
    let doc = json("bstar/stores.json");
    let mut store = PlainStore::from_json(&doc["cases"][0]["store"]).unwrap();
    assert_eq!(store.insertion_form, None);
    store.insertion_form = Some(feynkit_renorm::remainders::INSERTION_FORM_W.into());
    let j = store.to_json();
    assert_eq!(j["header"]["insertion_form"], "W");
    assert_eq!(PlainStore::from_json(&j).unwrap(), store);
}
