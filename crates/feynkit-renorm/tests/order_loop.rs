//! The order loop on the exact toy families at targets 3
//! and 4 (`fixtures/bstar/toy_bstar_reference.json`): order by order, the
//! matching (`deltaS^(L)` per pole order, `X_L`) and the remainders joined
//! into one plain store per target, checked (C4 windows, C6) and each store a
//! prefix of the next (C11, from target 2 up); every value compared with the
//! reference per key, `X_L` of topology T1 with `fixtures/order_l/toy3_T1`;
//! each refusal and a planted violation must fail. Every expected value is
//! read from a fixture.

mod bstar_support;

use std::collections::BTreeMap;

use bstar_support::json;
use feynkit_renorm::{
    checks::{check_prefix, check_stored_identities},
    order_loop::{
        LoopClass, admit_plain_lower, loop_store, order_loop, order_loop_from,
        order_loop_with_prefixes, toy_solve,
    },
    remainders::{
        BstarError, Channels, Coords, Element, Form, RATIONAL, coords_from_json, is_zero, neg,
        parse_class_key, rational, sub,
    },
};
use serde_json::Value;

const G1: &str = "_g1";

/// `{"mono r,k": "p/q"}` -> channel "1": `(r, k)` -> `{mono<suffix>: p/q}`.
fn keys(v: &Value, suffix: &str) -> Channels {
    let mut per: BTreeMap<(u32, u32), Coords> = BTreeMap::new();
    for (k, c) in v.as_object().expect("keys") {
        let (mono, rk) = k.split_once(' ').expect("'mono r,k'");
        let rk = parse_class_key(rk).expect("key");
        let slot = per.entry(rk).or_default();
        let x = rational(c.as_str().expect("rational")).expect("rational");
        *slot = feynkit_renorm::remainders::add(
            slot,
            &[(format!("{mono}{suffix}"), x)].into_iter().collect(),
        );
    }
    [(RATIONAL.to_owned(), per)].into_iter().collect()
}

fn renamed(c: &Coords, suffix: &str) -> Coords {
    c.iter()
        .map(|(n, v)| (format!("{n}{suffix}"), v.clone()))
        .collect()
}

fn by_n(v: Option<&Value>, suffix: &str) -> BTreeMap<u32, Coords> {
    v.and_then(Value::as_object)
        .into_iter()
        .flatten()
        .map(|(n, c)| {
            (
                n.parse().expect("n"),
                renamed(&coords_from_json(c).expect("coords"), suffix),
            )
        })
        .collect()
}

fn same(a: &Coords, b: &Coords) -> bool {
    is_zero(&sub(a, b))
}

fn hatted(n: &str) -> bool {
    n.starts_with("qhat")
}

/// The plain basis of a set of loop classes: one element per coordinate name
/// (ghost-1 names carry the suffix), hatted when the name starts with `qhat`.
fn basis_of(classes: &[LoopClass]) -> BTreeMap<String, Element> {
    let mut out = BTreeMap::new();
    for c in classes {
        let names = c
            .keys
            .values()
            .flat_map(|per| per.values())
            .chain(c.tree.values())
            .flat_map(|v| v.keys().cloned());
        for n in names {
            let class: Vec<String> = if c.ghost == 1 {
                vec!["c".into(), "phi".into(), "phi".into()]
            } else {
                vec!["phi".into(), "phi".into()]
            };
            let form = if hatted(&n) {
                Form::Hatted
            } else {
                Form::Barred
            };
            out.insert(n, Element { class, form });
        }
    }
    out
}

/// The loop inputs of one family: ghost-1 coordinates renamed apart; the
/// tree side of a ghost-1 class is the reference's tree part at `eps^n` with
/// the toy's own `b_d deltaS` below `eps^0` (minus the loop poles: its
/// definition), zeros explicit to `T - L`.
fn family(f: &Value) -> (u32, Vec<LoopClass>) {
    let target = f["target"].as_u64().expect("target") as u32;
    let mut out = Vec::new();
    for (name, x) in f["classes"].as_object().expect("classes") {
        let order = x["order"].as_u64().expect("order") as u32;
        let ghost = x["ghost"].as_i64().expect("ghost") as i32;
        let suffix = if ghost == 1 { G1 } else { "" };
        let k = keys(&x["class_keys_Kf"], suffix);
        let mut tree = BTreeMap::new();
        let mut upto = 0;
        if ghost == 1 {
            if let Some(parts) = x["hatDelta_loop_and_tree_parts"].as_object() {
                for (n, p) in parts {
                    tree.insert(
                        n.parse::<i32>().expect("n"),
                        renamed(&coords_from_json(&p["tree_part"]).expect("tree"), suffix),
                    );
                }
            }
            for j in 1..=order {
                let pole = feynkit_renorm::remainders::total(
                    k[RATIONAL]
                        .iter()
                        .filter(|((r, kk), _)| i64::from(*kk) - i64::from(*r) == i64::from(j))
                        .map(|(_, v)| v),
                );
                tree.insert(-(j as i32), neg(&pole));
            }
            upto = (target as i32 - order as i32).max(0);
            for n in 0..=upto {
                tree.entry(n).or_default();
            }
        }
        out.push(LoopClass {
            name: name.clone(),
            order,
            ghost,
            keys: k,
            tree,
            tree_upto: upto,
        });
    }
    (target, out)
}

#[test]
fn the_order_loop_at_targets_3_and_4_equals_the_toy_reference() {
    let doc = json("bstar/toy_bstar_reference.json");
    let toy3 = json("order_l/toy3_T1.json.gz");
    let (mut families, mut compared, mut x_compared) = (0, 0usize, 0usize);
    for (fam, f) in doc["families"].as_object().expect("families") {
        let (target, classes) = family(f);
        if !(3..=4).contains(&target) {
            continue;
        }
        families += 1;
        let b = basis_of(&classes);
        let (res, store) = order_loop_with_prefixes(&classes, 2, target, &hatted, &toy_solve, &b)
            .unwrap_or_else(|e| panic!("{fam}@{target}: {e}"));
        assert_eq!(res.steps.len(), target as usize);
        for (name, x) in f["classes"].as_object().unwrap() {
            let order = x["order"].as_u64().unwrap() as u32;
            let what = format!("{fam}@{target} {name}");
            let step = &res.steps[order as usize - 1];
            if x["ghost"] == 0 {
                let want = by_n(x.get("deltaS_Bstar_pole_j"), "");
                let got = &step.singular[name];
                for j in want.keys().chain(got.keys()) {
                    let w = want.get(j).cloned().unwrap_or_default();
                    let g = got.get(j).cloned().unwrap_or_default();
                    assert!(same(&g, &w), "{what}: deltaS[{j}]");
                }
                if order >= target {
                    continue;
                }
                let e = store.entry(&format!("E{order}")).expect("E");
                let want = by_n(x.get("Estar"), "");
                for n in 0..=target - order {
                    let w = want.get(&n).cloned().unwrap_or_default();
                    assert!(same(&e.coefficient((n, 0)), &w), "{what}: E[{n}]");
                    compared += 1;
                }
                let aux = store.entry(&format!("deltaS{order}_eta")).expect("aux");
                for (k, v) in x["aux_keys_stored"].as_object().unwrap() {
                    let (mono, rk) = k.split_once(' ').unwrap();
                    let (r, kk) = parse_class_key(rk).unwrap();
                    let w = rational(v.as_str().unwrap()).unwrap();
                    let got = aux.coefficient((r, -(kk as i32)));
                    let want: Coords = [(mono.to_owned(), w)].into_iter().collect();
                    assert!(
                        same(
                            &got.into_iter().filter(|(n, _)| n == mono).collect(),
                            &neg(&want)
                        ),
                        "{what}: deltaS_eta {k}"
                    );
                    compared += 1;
                }
            } else {
                if fam == "T1"
                    && let Some(xr) = toy3["classes"]
                        .as_object()
                        .and_then(|m| m.iter().find(|(n, _)| name.starts_with(n.as_str())))
                        .and_then(|(_, c)| c.get("X"))
                        .and_then(Value::as_object)
                {
                    let want: Coords = xr
                        .iter()
                        .map(|(m, v)| {
                            (
                                format!("{m}{G1}"),
                                rational(v["0,0"].as_str().unwrap()).unwrap(),
                            )
                        })
                        .collect();
                    assert!(same(&step.breaking[name], &want), "{what}: X_{order}");
                    x_compared += 1;
                }
                if order >= target {
                    continue;
                }
                let h = store.entry(&format!("hatDelta{order}")).expect("hatDelta");
                let want = by_n(x.get("hatDelta_star"), G1);
                for n in 0..=target - order {
                    let w = want.get(&n).cloned().unwrap_or_default();
                    assert!(same(&h.coefficient((n, 0)), &w), "{what}: hatDelta[{n}]");
                    compared += 1;
                }
                let lam = store.entry(&format!("Lambda{order}")).expect("Lambda");
                for (k, v) in x["aux_keys_stored"].as_object().unwrap() {
                    let (mono, rk) = k.split_once(' ').unwrap();
                    let (r, kk) = parse_class_key(rk).unwrap();
                    let w = rational(v.as_str().unwrap()).unwrap();
                    let name1 = format!("{mono}{G1}");
                    let got: Coords = lam
                        .coefficient((r, -(kk as i32)))
                        .into_iter()
                        .filter(|(n, _)| *n == name1)
                        .collect();
                    assert!(
                        same(&got, &[(name1.clone(), w)].into_iter().collect()),
                        "{what}: Lambda {k}"
                    );
                    compared += 1;
                }
            }
        }
    }
    eprintln!("families {families}, keys compared {compared}, X_L compared {x_compared}");
    assert_eq!(families, 10);
    assert!(compared > 0);
    assert_eq!(x_compared, 2, "X_1 and X_2 of topology T1");
}

#[test]
fn the_order_loop_refuses_and_its_checks_fail_on_planted_violations() {
    let doc = json("bstar/toy_bstar_reference.json");
    let (target, classes) = family(&doc["families"]["T1"]);
    assert_eq!(target, 4);
    let b = basis_of(&classes);
    // an order above the target
    let err = order_loop(&classes, 3, &hatted, &toy_solve).unwrap_err();
    assert!(err.to_string().contains("outside 1..=3"), "{err}");
    // two classes of one order and ghost number
    let mut two = classes.clone();
    two.push(LoopClass {
        name: "again".into(),
        ..classes[0].clone()
    });
    let err = order_loop(&two, 4, &hatted, &toy_solve).unwrap_err();
    assert!(err.to_string().contains("two classes of order"), "{err}");
    // the pole identity: a tree pole negated
    let mut bad = classes.clone();
    let c1 = bad
        .iter_mut()
        .find(|c| c.order == 1 && c.ghost == 1)
        .unwrap();
    let p = c1.tree[&-1].clone();
    c1.tree.insert(-1, neg(&p));
    let err = order_loop(&bad, 4, &hatted, &toy_solve).unwrap_err();
    assert!(
        matches!(&err, BstarError::Identity(e) if e.contains("order 1")),
        "{err}"
    );
    // C6: E1 changed after the loop; C11: the store of target 3 against a changed store of 4
    let (_, s3) = order_loop_with_prefixes(&classes, 3, 3, &hatted, &toy_solve, &b).unwrap();
    let (_, s4) = order_loop_with_prefixes(&classes, 2, 4, &hatted, &toy_solve, &b).unwrap();
    check_prefix(&s3, &s4).unwrap();
    let mut changed = s4.clone();
    let h = changed
        .entries
        .iter_mut()
        .find(|e| e.name == "hatDelta1")
        .unwrap();
    let v = h.coefficient((1, 0));
    let one: Coords = [(format!("qbar2{G1}"), rational("1/5").unwrap())]
        .into_iter()
        .collect();
    h.laurent
        .insert((1, 0), feynkit_renorm::remainders::add(&v, &one));
    assert!(
        check_prefix(&s3, &changed).is_err(),
        "C11 must see a changed hatDelta1[(1, 0)]"
    );
    let mut gf = family(&doc["families"]["GF"]);
    let bg = basis_of(&gf.1);
    let (_, mut s) = order_loop_with_prefixes(&gf.1, 4, 4, &hatted, &toy_solve, &bg).unwrap();
    let e = s.entries.iter_mut().find(|e| e.name == "E1").unwrap();
    let v = e.coefficient((0, 0));
    e.laurent
        .insert((0, 0), feynkit_renorm::remainders::add(&v, &v));
    assert!(
        check_stored_identities(&s).is_err(),
        "C6 must see a doubled E1[(0, 0)]"
    );
    gf.1.retain(|c| c.order != 2 || c.ghost != 1);
    assert!(
        order_loop(&gf.1, 4, &hatted, &toy_solve).is_ok(),
        "an order without a ghost-1 class is not refused (its class is absent)"
    );
}

/// The loop resumed at each order on the store of the orders below (as the
/// driver calls it, one order per barrier) gives the store of the one-shot
/// loop, for every toy family at targets 3 and 4; the admission of the lower
/// store refuses a missing lower-order record, a store of the wrong target,
/// a store holding the current order, a window one key short; a remainder
/// with a changed coefficient fails C6 or C11 by name.
#[test]
fn the_order_loop_resumes_order_by_order_and_refuses_bad_lower_stores() {
    let doc = json("bstar/toy_bstar_reference.json");
    let mut resumed = 0;
    for (fam, f) in doc["families"].as_object().expect("families") {
        let (target, classes) = family(f);
        if !(3..=4).contains(&target) {
            continue;
        }
        let b = basis_of(&classes);
        let whole = loop_store(
            &order_loop(&classes, target, &hatted, &toy_solve).unwrap(),
            &b,
        )
        .unwrap();
        let mut lower: Option<feynkit_renorm::remainders::PlainStore> = None;
        for from in 1..=target {
            let r = order_loop_from(lower.as_ref(), &classes, from, target, &hatted, &toy_solve)
                .unwrap_or_else(|e| panic!("{fam}@{target} from {from}: {e}"));
            // the entries of the orders <= from only: the store the next order resumes on
            let mut upto = r.clone();
            upto.entries.retain(|e| e.loop_order <= from);
            lower = Some(loop_store(&upto, &b).unwrap());
            if from == target {
                let last = loop_store(&r, &b).unwrap();
                assert_eq!(last.entries.len(), whole.entries.len(), "{fam}");
                for e in &whole.entries {
                    let g = last
                        .entry(&e.name)
                        .unwrap_or_else(|| panic!("{fam}: {}", e.name));
                    for k in e.keys() {
                        assert!(
                            same(&g.coefficient(k), &e.coefficient(k)),
                            "{fam}: {} {k:?}",
                            e.name
                        );
                    }
                }
            }
            resumed += 1;
        }
    }
    assert!(resumed >= 30, "{resumed}");
    // planted on the lower store of T1 (target 4) at order 3
    let (target, classes) = family(&doc["families"]["T1"]);
    let b = basis_of(&classes);
    let mut r = order_loop(&classes, target, &hatted, &toy_solve).unwrap();
    r.entries.retain(|e| e.loop_order <= 2);
    let good = loop_store(&r, &b).unwrap();
    admit_plain_lower(&good, &classes, 3, target).unwrap();
    // a missing lower-order record
    let mut s = good.clone();
    s.entries.retain(|e| e.name != "hatDelta2");
    let err = admit_plain_lower(&s, &classes, 3, target)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("missing lower-order record") && err.contains("hatDelta2"),
        "{err}"
    );
    let err = order_loop_from(None, &classes, 3, target, &hatted, &toy_solve)
        .unwrap_err()
        .to_string();
    assert!(err.contains("missing lower-order record"), "{err}");
    // a store of the wrong target
    let mut s = good.clone();
    s.target = 3;
    let err = admit_plain_lower(&s, &classes, 3, target)
        .unwrap_err()
        .to_string();
    assert!(err.contains("wrong target"), "{err}");
    // a store of the wrong order: it already holds order 3
    let full = loop_store(
        &order_loop(&classes, target, &hatted, &toy_solve).unwrap(),
        &b,
    )
    .unwrap();
    let err = admit_plain_lower(&full, &classes, 3, target)
        .unwrap_err()
        .to_string();
    assert!(err.contains("wrong order") && err.contains("3"), "{err}");
    // a window too shallow: hatDelta1 without its deepest key (3, 0)
    let mut s = good.clone();
    s.entries
        .iter_mut()
        .find(|e| e.name == "hatDelta1")
        .unwrap()
        .laurent
        .remove(&(3, 0));
    let err = admit_plain_lower(&s, &classes, 3, target)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("window too shallow") && err.contains("hatDelta1"),
        "{err}"
    );
    // the auxiliary window one key short
    let mut s = good.clone();
    let lam = s.entries.iter_mut().find(|e| e.name == "Lambda2").unwrap();
    let deepest = *lam
        .laurent
        .keys()
        .max_by_key(|k| (k.0 as i64) + i64::from(k.1))
        .unwrap();
    lam.laurent.remove(&deepest);
    let err = admit_plain_lower(&s, &classes, 3, target)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("window too shallow") && err.contains("Lambda2"),
        "{err}"
    );
    // a remainder with a changed coefficient: C6 (E1 of GF against deltaS1_eta) and C11 (hatDelta1)
    let (gt, gc) = family(&doc["families"]["GF"]);
    let gb = basis_of(&gc);
    let mut gr = order_loop(&gc, gt, &hatted, &toy_solve).unwrap();
    let e = gr.entries.iter_mut().find(|e| e.name == "E1").unwrap();
    let v = e.coefficient((1, 0));
    let one: Coords = [("qbar2".to_owned(), rational("1/7").unwrap())]
        .into_iter()
        .collect();
    e.laurent
        .insert((1, 0), feynkit_renorm::remainders::add(&v, &one));
    let err = loop_store(&gr, &gb).unwrap_err().to_string();
    assert!(err.contains("C6") && err.contains("E1"), "{err}");
    let (_, s3) = order_loop_with_prefixes(&classes, 3, 3, &hatted, &toy_solve, &b).unwrap();
    let mut s4 = full.clone();
    let h = s4
        .entries
        .iter_mut()
        .find(|e| e.name == "hatDelta1")
        .unwrap();
    let v = h.coefficient((0, 0));
    let one: Coords = [(format!("qhat2{G1}"), rational("1/3").unwrap())]
        .into_iter()
        .collect();
    h.laurent
        .insert((0, 0), feynkit_renorm::remainders::add(&v, &one));
    let err = check_prefix(&s3, &s4).unwrap_err().to_string();
    assert!(err.contains("C11") && err.contains("hatDelta1"), "{err}");
    let _ = check_stored_identities;
    // X_L takes the tree side at eps^0: a four-dimensional tree term moves X_1 by itself (the solve
    // cancels it, so the loop still closes); a hatted one does not move X_1
    let base = order_loop(&classes, target, &hatted, &toy_solve).unwrap();
    let name1 = classes
        .iter()
        .find(|c| c.order == 1 && c.ghost == 1)
        .unwrap()
        .name
        .clone();
    for (coord, moves) in [(format!("qbar2{G1}"), true), (format!("qhat2{G1}"), false)] {
        let mut more = classes.clone();
        let c1 = more.iter_mut().find(|c| c.name == name1).unwrap();
        let t: Coords = [(coord.clone(), rational("1/5").unwrap())]
            .into_iter()
            .collect();
        let t0 = c1.tree[&0].clone();
        c1.tree.insert(0, feynkit_renorm::remainders::add(&t0, &t));
        let r = order_loop(&more, target, &hatted, &toy_solve);
        if moves {
            let r = r.unwrap();
            let want = feynkit_renorm::remainders::add(&base.steps[0].breaking[&name1], &t);
            assert!(
                same(&r.steps[0].breaking[&name1], &want),
                "X_1 with a tree term at eps^0"
            );
        } else if let Ok(r) = r {
            assert!(same(
                &r.steps[0].breaking[&name1],
                &base.steps[0].breaking[&name1]
            ));
        }
    }
}
