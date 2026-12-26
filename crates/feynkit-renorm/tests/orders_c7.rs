//! C7 (the relations of the higher poles in B\* form) and the higher-pole
//! form of the pole identity on the exact toy fixtures (`fixtures/order_l/c7_*`):
//! every verdict stored in a fixture (the correct relation, every wrong
//! implementation, every data probe; target window and all keys) is
//! recomputed from the fixture alone and must be the same; with one insertion
//! stratum doubled the check must fail (negative control). And the toy of
//! `fixtures/order_l/toy3_T1`: `pole(j)`, `X_l` of topology T1 through the
//! crate's readouts, the non-local bookkeeping A refused, the mutated child
//! seen.

mod orders_support;

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::{
    exact::PrimeField,
    orders::c7::{
        C7Data, Data, Residues, Stratum, Variant, check_class, compare_keys, diagonal_finite,
        diagonal_poles, eta_keys, in_insertion_window, in_target_window, loop_grade,
        pole_identity_higher, predict_class, predict_variant, stratum_check, truncate_marked,
    },
    readout::{Laurent, Readout, ReadoutError},
};
use orders_support::{json, rational};
use serde_json::Value;
use symbolica::{
    atom::{Atom, AtomCore, Symbol},
    parser::ParseSettings,
    symbol,
};

const NS: &str = "c7fix";

fn parse(text: &str) -> Atom {
    let t = text.replace("**", "^");
    Atom::parse(&t, NS, ParseSettings::symbolica())
        .unwrap_or_else(|e| panic!("{t}: {e}"))
        .expand()
}

fn eta() -> Symbol {
    symbol!("c7fix::eta")
}

fn stratum(v: &Value, b: Option<String>) -> Stratum {
    let a = v.as_array().unwrap();
    Stratum {
        class: None,
        g: a[0].as_i64().unwrap(),
        l: a[1].as_i64().unwrap(),
        m: a[2].as_i64().unwrap(),
        w: a[3]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_i64().unwrap())
            .collect(),
        b,
    }
}

/// The Python representation of a 5-tuple stratum (the tie-break of the
/// specification's choice of the dropped stratum).
fn py_repr(s: &Stratum) -> String {
    let w = if s.w.len() == 1 {
        format!("({},)", s.w[0])
    } else {
        format!(
            "({})",
            s.w.iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(", ")
        )
    };
    let b = s.b.as_ref().map_or("None".to_owned(), |b| format!("'{b}'"));
    format!("({}, {}, {}, {w}, {b})", s.g, s.l, s.m)
}

struct Fixture {
    doc: Value,
    c: Data,
    sets: BTreeMap<String, Residues>,
}

fn load(name: &str) -> Fixture {
    let doc = json(&format!("order_l/{name}.json.gz"));
    let mut c: Data = BTreeMap::new();
    for item in doc["C"].as_array().unwrap() {
        let s = &item[0];
        let b = s[4].as_str().map(str::to_owned);
        let st = stratum(s, b);
        let ks: BTreeMap<i64, Atom> = item[1]
            .as_object()
            .unwrap()
            .iter()
            .map(|(k, v)| (k.parse().unwrap(), parse(v.as_str().unwrap())))
            .collect();
        c.insert(st, ks);
    }
    let mut sets = BTreeMap::new();
    for (name, bs) in doc["residue_sets"].as_object().unwrap() {
        let r: Residues = bs
            .as_object()
            .unwrap()
            .iter()
            .map(|(bid, v)| {
                (
                    bid.clone(),
                    (stratum(&v[0], None), parse(v[1].as_str().unwrap())),
                )
            })
            .collect();
        sets.insert(name.clone(), r);
    }
    Fixture { doc, c, sets }
}

type NamedGrade = (&'static str, Box<dyn Fn(&Stratum, i64) -> i64>);

fn grades(doc: &Value) -> Vec<NamedGrade> {
    let mut g: Vec<NamedGrade> = vec![
        ("E1", Box::new(|s: &Stratum, _| s.m + s.w[0])),
        ("H1", Box::new(|s: &Stratum, _| s.m + s.w[1])),
        ("order_all", Box::new(|s: &Stratum, b| s.l - b)),
    ];
    if doc.get("model").is_some() {
        g.push(("DS1", Box::new(|s: &Stratum, _| s.m + s.w[2])));
    }
    g
}

fn terms(a: &Atom) -> usize {
    let e = a.expand();
    if e.is_zero() {
        0
    } else {
        match e.as_view() {
            symbolica::atom::AtomView::Add(x) => x.iter().count(),
            _ => 1,
        }
    }
}

/// The fixture harness of the specification, in Rust: true iff the correct
/// relation holds from the fixture alone and every stored verdict is recomputed
/// equal (`corrupt`: one insertion stratum doubled first).
fn check(name: &str, corrupt: bool) -> (bool, usize, usize, Vec<String>) {
    let Fixture { doc, mut c, sets } = load(name);
    let eta = eta();
    let bt = &sets["correct"];
    if corrupt {
        let mut cand: Vec<&Stratum> = c
            .keys()
            .filter(|s| {
                s.b.as_ref().is_some_and(|b| bt.contains_key(b))
                    && s.l >= 2
                    && c[*s].get(&1).is_some_and(|v| !v.is_zero())
            })
            .collect();
        cand.sort_by_key(|s| py_repr(s));
        let sh = cand[0].clone();
        let v = (c[&sh][&1].clone() * Atom::num(2)).expand();
        c.get_mut(&sh).unwrap().insert(1, v);
    }
    let t = doc["T"].as_i64().unwrap();
    let gr = grades(&doc);
    let verdicts = &doc["verdicts"];
    let mut keys: Vec<&String> = verdicts["drop_stratum"]
        .as_object()
        .unwrap()
        .keys()
        .collect();
    keys.sort();
    let (mut n, mut same) = (0, 0);
    let mut bad = Vec::new();
    let mut correct_ok = true;
    for key in keys {
        let v: Vec<i64> = key.split(',').map(|x| x.parse().unwrap()).collect();
        let (l, g, kk) = (v[0], v[1], v[2]);
        let tgt: Vec<&Stratum> = c
            .keys()
            .filter(|s| s.g == g && s.l == l && s.b.is_none())
            .collect();
        let mut comp = Atom::num(0);
        for s in &tgt {
            if let Some(x) = c[*s].get(&kk) {
                comp += x;
            }
        }
        let ck = eta_keys(&BTreeMap::from([(kk, comp)]), eta);
        let pred = predict_class(&c, bt, g, l, kk, &loop_grade, None);
        let sok = tgt.iter().all(|s| {
            let (a, b) = stratum_check(&c, bt, s, kk, &loop_grade);
            (a - b).expand().is_zero()
        });
        correct_ok &= sok
            && compare_keys(&eta_keys(&BTreeMap::from([(kk, pred)]), eta), &ck, None).is_empty();
        let mut preds: Vec<(String, Atom)> = Vec::new();
        for (mu, grade) in &gr {
            preds.push((
                (*mu).to_owned(),
                predict_class(&c, bt, g, l, kk, grade.as_ref(), None),
            ));
        }
        for (variant, vname) in Variant::WRONG {
            let drop = if variant == Variant::DropStratum {
                c.iter()
                    .filter(|(sh, hd)| {
                        sh.b.as_ref().is_some_and(|b| bt.contains_key(b))
                            && sh.g == g
                            && sh.l == l
                            && hd.get(&(kk - 1)).is_some_and(|x| !x.expand().is_zero())
                    })
                    .map(|(sh, hd)| (terms(&hd[&(kk - 1)]), py_repr(sh), sh.clone()))
                    .max()
                    .map(|x| x.2)
            } else {
                None
            };
            preds.push((
                vname.to_owned(),
                predict_variant(&c, bt, g, l, kk, variant, None, drop.as_ref()),
            ));
        }
        for (sname, set) in &sets {
            if sname != "correct" {
                preds.push((
                    sname.clone(),
                    predict_class(&c, set, g, l, kk, &loop_grade, None),
                ));
            }
        }
        let w = in_insertion_window(t, l);
        preds.push((
            "insertion_window".into(),
            predict_class(
                &truncate_marked(&c, l, &w, eta),
                bt,
                g,
                l,
                kk,
                &loop_grade,
                None,
            ),
        ));
        let w1 = in_insertion_window(t, l + 1);
        preds.push((
            "insertion_window_minus1".into(),
            predict_class(
                &truncate_marked(&c, l, &w1, eta),
                bt,
                g,
                l,
                kk,
                &loop_grade,
                None,
            ),
        ));
        let tw = in_target_window(t, l);
        for (pname, pm) in preds {
            let Some(stored) = verdicts.get(&pname).and_then(|x| x.get(key)) else {
                continue;
            };
            let pk = eta_keys(&BTreeMap::from([(kk, pm)]), eta);
            let window: Vec<i64> = compare_keys(&pk, &ck, Some(&tw))
                .keys()
                .map(|rk| rk.0)
                .collect();
            let all: Vec<i64> = compare_keys(&pk, &ck, None).keys().map(|rk| rk.0).collect();
            let sw: Vec<i64> = stored["window"]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_i64().unwrap())
                .collect();
            let sa: Vec<i64> = stored["all"]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_i64().unwrap())
                .collect();
            n += 1;
            if window == sw && all == sa {
                same += 1;
            } else {
                bad.push(format!(
                    "{pname} {key}: mine {window:?}/{all:?} stored {sw:?}/{sa:?}"
                ));
            }
        }
    }
    let known: BTreeSet<String> = gr
        .iter()
        .map(|(n, _)| (*n).to_owned())
        .chain(Variant::WRONG.iter().map(|(_, n)| (*n).to_owned()))
        .chain(sets.keys().cloned())
        .collect();
    for name in verdicts.as_object().unwrap().keys() {
        if !known.contains(name) && !name.starts_with("insertion_window") {
            bad.push(format!("verdict {name} not re-evaluated"));
        }
    }
    (
        correct_ok && n == same && n > 0 && bad.is_empty(),
        n,
        same,
        bad,
    )
}

const FIXTURES: [&str; 4] = [
    "c7_M1_T3",
    "c7_M2_T3",
    "c7_t1_L4_Bstar",
    "c7_t1_L4_Bstar-Eeps",
];

#[test]
fn c7_reproduces_every_verdict_of_the_toy_fixtures() {
    for name in FIXTURES {
        let (ok, n, same, bad) = check(name, false);
        assert!(ok, "{name}: {same}/{n} verdicts equal; {bad:?}");
    }
}

#[test]
fn c7_with_one_insertion_stratum_doubled_fails() {
    for name in FIXTURES {
        let (ok, n, same, bad) = check(name, true);
        assert!(
            !ok,
            "{name}: the corrupted fixture passed ({same}/{n}; {bad:?})"
        );
    }
}

/// The higher-pole pole identity: projected on `W` the predicted ghost-1 keys
/// meet the tree side (here the diagonal poles of the computed class sums on
/// `W`, the toys' tree side defined by the pole identity); unprojected the
/// residual is the `V_r` part the fixture records. A sum without the
/// projection is refused by the comparison (negative control: not empty).
#[test]
fn pole_identity_higher_needs_the_projection_on_w() {
    let eta = eta();
    for name in FIXTURES {
        let Fixture { doc, c, sets } = load(name);
        let bt = &sets["correct"];
        let (qr, qr2) = (symbol!("c7fix::Qr"), symbol!("c7fix::qr2"));
        let project = move |e: &Atom| {
            e.replace(Atom::var(qr).to_pattern())
                .with(Atom::num(0).to_pattern())
                .replace(Atom::var(qr2).to_pattern())
                .with(Atom::num(0).to_pattern())
                .expand()
        };
        for (l, want) in doc["pole_identity"].as_object().unwrap() {
            let l: i64 = l.parse().unwrap();
            let tgt: Vec<&Stratum> = c
                .keys()
                .filter(|s| s.g == 1 && s.l == l && s.b.is_none())
                .collect();
            let sum_k = |k: i64| {
                let mut a = Atom::num(0);
                for s in &tgt {
                    if let Some(x) = c[*s].get(&k) {
                        a += x;
                    }
                }
                a.expand()
            };
            let mut computed = BTreeMap::new();
            let mut full = BTreeMap::from([(1, sum_k(1))]);
            for k in 1..=l {
                computed.insert(k, sum_k(k));
                if k >= 2 {
                    full.insert(k, predict_class(&c, bt, 1, l, k, &loop_grade, None));
                }
            }
            let tree: BTreeMap<i64, Atom> = diagonal_poles(&eta_keys(&computed, eta), &project)
                .into_iter()
                .map(|(j, v)| (j, (Atom::num(-1) * v).expand()))
                .collect();
            let keys = eta_keys(&full, eta);
            let rw = pole_identity_higher(&keys, &tree, &project, 2);
            let rv = pole_identity_higher(&keys, &tree, &|e: &Atom| e.clone(), 2);
            let as_map = |v: &Value| -> BTreeMap<i64, Atom> {
                v.as_object()
                    .unwrap()
                    .iter()
                    .map(|(j, x)| (j.parse().unwrap(), parse(x.as_str().unwrap())))
                    .collect()
            };
            let same = |a: &BTreeMap<i64, Atom>, b: &BTreeMap<i64, Atom>| {
                a.keys().collect::<Vec<_>>() == b.keys().collect::<Vec<_>>()
                    && a.iter().all(|(j, x)| (x - &b[j]).expand().is_zero())
            };
            assert!(
                same(&rw, &as_map(&want["projected_on_W"])),
                "{name} order {l}: projected {rw:?}"
            );
            assert!(
                same(&rv, &as_map(&want["unprojected"])),
                "{name} order {l}: unprojected {rv:?}"
            );
        }
    }
}

// ============================================================================================ toy3, topology T1

/// The values of a key map `{monomial: {"r,k": {channel: value}}}` of one
/// graph as Laurent data with two samples (sample 0 the coefficient of `q2`,
/// sample 1 that of `qhat2`), the rational part and the non-rational monomials
/// as transcendental channels; keys `k >= 1` only (an ultraviolet back-end).
fn graph_laurent(f: &PrimeField, order: u32, keys: &Value, monomials: &[String]) -> Laurent {
    let mut chans: BTreeMap<String, BTreeMap<(i32, i32), Vec<u64>>> = BTreeMap::new();
    for (s, mono) in monomials.iter().enumerate() {
        let Some(per) = keys.get(mono) else { continue };
        for (rk, parts) in per.as_object().unwrap() {
            let (r, k) = rk.split_once(',').unwrap();
            let (r, k): (i32, i32) = (r.parse().unwrap(), k.parse().unwrap());
            if k < 1 {
                continue;
            }
            for (ch, v) in parts.as_object().unwrap() {
                let x = f.rational(&rational(v.as_str().unwrap())).unwrap();
                let e = chans
                    .entry(ch.clone())
                    .or_default()
                    .entry((r, k))
                    .or_insert_with(|| vec![0; monomials.len()]);
                e[s] = f.add(e[s], x);
            }
        }
    }
    let rational_part = chans.remove("1").unwrap_or_default();
    Laurent::with_transcendental(
        order,
        f.clone(),
        monomials.len(),
        rational_part,
        chans,
        false,
    )
    .unwrap()
}

fn class_sum(f: &PrimeField, order: u32, graphs: &Value, monomials: &[String]) -> Laurent {
    let mut total =
        Laurent::new(order, f.clone(), monomials.len(), BTreeMap::new(), false).unwrap();
    for g in graphs.as_array().unwrap() {
        // the toy's normalisation has no factor i: every graph of the class is in the units of the order
        total = total
            .add(&graph_laurent(f, order, &g["keys"], monomials))
            .unwrap();
    }
    total
}

#[test]
fn toy3_poles_and_breaking_of_topology_t1_through_the_readouts() {
    let doc = json("order_l/toy3_T1.json.gz");
    let f = PrimeField::standard();
    let monomials: Vec<String> = doc["monomials"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| m.as_str().unwrap().to_owned())
        .collect();
    let q = |text: &str| f.rational(&rational(text)).unwrap();
    for (name, cl) in doc["classes"].as_object().unwrap() {
        let order = cl["order"].as_u64().unwrap() as u32;
        // THE class rule of the toy's tagged ghost-number-0 classes
        let allowed = feynkit_renorm::constants::ClassAdmission {
            order,
            scheme: feynkit_renorm::constants::Scheme::Tagged,
            ghost: feynkit_renorm::constants::Ghost::Zero,
        };
        let b = class_sum(&f, order, &cl["graphs_B"], &monomials);
        // P: sample 0 (q2 -> qbar2, qhat2 -> 0); the projected readouts against the reference
        for (j, want) in cl["P_at_eta_eps"].as_object().unwrap() {
            let j: i32 = j.parse().unwrap();
            let ro = if j == 0 {
                Readout::finite()
            } else {
                Readout::pole(j).unwrap()
            };
            let got = ro.value(&b, &allowed).unwrap();
            assert_eq!(got[0], q(want.as_str().unwrap()), "{name} {ro}");
        }
        let x = Readout::finite().value(&b, &allowed).unwrap();
        assert_eq!(
            x[0],
            q(cl["exact_finite_part"].as_str().unwrap()),
            "{name} X"
        );
        // the unprojected pole identity per monomial: pole(j) + [b_d deltaS]_eps^-j = 0
        if let Some(bd) = cl.get("bd_deltaS") {
            for j in 1..=order as i32 {
                let got = Readout::pole(j).unwrap().value(&b, &allowed).unwrap();
                for (s, mono) in monomials.iter().enumerate() {
                    let tree = bd
                        .get(mono)
                        .and_then(|m| m.get(format!("0,{j}")))
                        .map_or(0, |v| q(v.as_str().unwrap()));
                    assert_eq!(f.add(got[s], tree), 0, "{name} pole({j}) on {mono}");
                }
            }
        }
        // bookkeeping A: its per-graph keys at k >= 1 carry L and gE from order 2 on (non-local): refused by name
        if order >= 2 {
            let a = class_sum(&f, order, &cl["graphs_A"], &monomials);
            let refused = (1..=order as i32)
                .map(|j| Readout::pole(j).unwrap())
                .chain([Readout::finite()])
                .any(|ro| matches!(ro.value(&a, &allowed), Err(ReadoutError::NonLocal { .. })));
            assert!(refused, "{name}: the non-local keys of A were not refused");
        }
    }
    // the negative control: the mass-free child of graph (a) moves X_2 to the recorded value
    let m = &doc["mutation"];
    let cl = &doc["classes"][m["class"].as_str().unwrap()];
    let mut graphs = cl["graphs_B"].clone();
    for g in graphs.as_array_mut().unwrap() {
        if g["graph"] == m["graph"] {
            g["keys"][m["monomial"].as_str().unwrap()][m["key"].as_str().unwrap()] =
                serde_json::json!({"1": m["value"].as_str().unwrap()});
        }
    }
    let order = cl["order"].as_u64().unwrap() as u32;
    let bad = class_sum(&f, order, &graphs, &monomials);
    let x = Readout::finite()
        .value(
            &bad,
            &feynkit_renorm::constants::ClassAdmission {
                order,
                scheme: feynkit_renorm::constants::Scheme::Tagged,
                ghost: feynkit_renorm::constants::Ghost::Zero,
            },
        )
        .unwrap();
    assert_eq!(x[0], q(m["readout"].as_str().unwrap()));
    assert_ne!(x[0], q(cl["exact_finite_part"].as_str().unwrap()));
}

/// The keys of the B class sum of a toy class as atoms in `q2`, `qhat2`
/// (rational parts, `k >= 1`).
fn toy_keys(graphs: &Value, monomials: &[String]) -> BTreeMap<(i64, i64), Atom> {
    let mut out: BTreeMap<(i64, i64), Atom> = BTreeMap::new();
    for g in graphs.as_array().unwrap() {
        for mono in monomials {
            let Some(per) = g["keys"].get(mono) else {
                continue;
            };
            for (rk, parts) in per.as_object().unwrap() {
                let (r, k) = rk.split_once(',').unwrap();
                let (r, k): (i64, i64) = (r.parse().unwrap(), k.parse().unwrap());
                if k < 1 {
                    continue;
                }
                let parts = parts.as_object().unwrap();
                assert!(
                    parts.keys().all(|c| c == "1"),
                    "a non-rational part at k >= 1 in B"
                );
                let v = parse(parts["1"].as_str().unwrap()) * parse(mono);
                let e = out.entry((r, k)).or_insert_with(|| Atom::num(0));
                *e = (e.clone() + v).expand();
            }
        }
    }
    out
}

/// The toy through the relations: the projected diagonal poles and the finite
/// read-off of the B class sums equal the reference, the unprojected pole
/// identity holds at every pole order with the reference's `b_d deltaS`, and
/// the mass-free child moves `X_2` to the recorded value.
#[test]
fn toy3_through_the_order_l_relations() {
    let doc = json("order_l/toy3_T1.json.gz");
    let monomials: Vec<String> = doc["monomials"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| m.as_str().unwrap().to_owned())
        .collect();
    let qhat = symbol!("c7fix::qhat2");
    let q2 = symbol!("c7fix::q2");
    let p = move |e: &Atom| {
        e.replace(Atom::var(qhat).to_pattern())
            .with(Atom::num(0).to_pattern())
            .replace(Atom::var(q2).to_pattern())
            .with(Atom::num(1).to_pattern())
            .expand()
    };
    for (name, cl) in doc["classes"].as_object().unwrap() {
        let keys = toy_keys(&cl["graphs_B"], &monomials);
        let poles = diagonal_poles(&keys, &p);
        for (j, want) in cl["P_at_eta_eps"].as_object().unwrap() {
            let j: i64 = j.parse().unwrap();
            let got = if j == 0 {
                diagonal_finite(&keys, &p)
            } else {
                poles.get(&j).cloned().unwrap_or_else(|| Atom::num(0))
            };
            assert!(
                (got - parse(want.as_str().unwrap())).expand().is_zero(),
                "{name} j = {j}"
            );
        }
        let x = diagonal_finite(&keys, &p);
        assert!(
            (x - parse(cl["exact_finite_part"].as_str().unwrap()))
                .expand()
                .is_zero(),
            "{name} X"
        );
        if let Some(bd) = cl.get("bd_deltaS") {
            let mut tree: BTreeMap<i64, Atom> = BTreeMap::new();
            for mono in &monomials {
                if let Some(per) = bd.get(mono) {
                    for (rk, v) in per.as_object().unwrap() {
                        let j: i64 = rk.split_once(',').unwrap().1.parse().unwrap();
                        let e = tree.entry(j).or_insert_with(|| Atom::num(0));
                        *e = (e.clone() + parse(v.as_str().unwrap()) * parse(mono)).expand();
                    }
                }
            }
            let r = pole_identity_higher(&keys, &tree, &|e: &Atom| e.clone(), 1);
            assert!(r.is_empty(), "{name}: {r:?}");
        }
    }
    let m = &doc["mutation"];
    let cl = &doc["classes"][m["class"].as_str().unwrap()];
    let mut graphs = cl["graphs_B"].clone();
    for g in graphs.as_array_mut().unwrap() {
        if g["graph"] == m["graph"] {
            g["keys"][m["monomial"].as_str().unwrap()][m["key"].as_str().unwrap()] =
                serde_json::json!({"1": m["value"].as_str().unwrap()});
        }
    }
    let x = diagonal_finite(&toy_keys(&graphs, &monomials), &p);
    assert!(
        (x.clone() - parse(m["readout"].as_str().unwrap()))
            .expand()
            .is_zero()
    );
    assert!(
        !(x - parse(cl["exact_finite_part"].as_str().unwrap()))
            .expand()
            .is_zero()
    );
}

/// C7 certifies only on an exact toy fixture, and only when it holds; on
/// Standard-Model data it is a diagnostic and refuses to certify.
#[test]
fn c7_is_a_gate_on_the_fixtures_and_a_diagnostic_on_standard_model_classes() {
    let Fixture { c, sets, .. } = load("c7_M1_T3");
    let bt = &sets["correct"];
    let eta = eta();
    let ok = check_class(
        &c,
        bt,
        0,
        2,
        2,
        None,
        eta,
        None,
        C7Data::ExactToyFixture("M1".into()),
    );
    assert!(ok.holds() && ok.certificate().is_ok());
    let sm = check_class(
        &c,
        bt,
        0,
        2,
        2,
        None,
        eta,
        None,
        C7Data::StandardModel("B B".into()),
    );
    assert!(sm.holds() && sm.certificate().is_err());
    let bad = check_class(
        &c,
        &sets["resW"],
        0,
        2,
        2,
        None,
        eta,
        None,
        C7Data::ExactToyFixture("M1".into()),
    );
    assert!(!bad.holds() && bad.certificate().is_err());
    // nothing compared: never a certificate (a pole order below 2, a class absent from the
    // data, empty data, a blank fixture name)
    let empty = Default::default();
    for (what, data, kp1, cls, name) in [
        ("kp1 = 1", &c, 1, None, "M1"),
        ("an absent class", &c, 2, Some("no such class"), "M1"),
        ("empty data", &empty, 2, None, "M1"),
        ("a blank name", &c, 2, None, " "),
    ] {
        let v = check_class(
            data,
            bt,
            0,
            2,
            kp1,
            cls,
            eta,
            None,
            C7Data::ExactToyFixture(name.into()),
        );
        assert!(
            v.vacuous.is_some() && !v.holds() && v.certificate().is_err(),
            "{what}"
        );
    }
}
