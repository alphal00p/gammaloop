//! Every probe that could be a FALSE ACCEPTANCE of `m13_ng` is a required test asserting the exact refusal of
//! `m13_ng`'s ADMISSION (`m13_ng::admit`: the run model's bytes, the lower store's bytes and the records' binding;
//! nothing else).
//!
//! The inputs are the bytes read and the operator set is the tagged path's store's.
//! - the digest of the lower store is the sha256 of the bytes read; bytes of an unrelated "store" are refused
//!   (`m13ng_input`), a valid store of other entries is refused (`m13ng_operators`);
//! - a sign flip on `DeltaS1 B B` is refused (`m13ng_value`); scoped comparisons exist only as a DIAGNOSTIC (tree
//!   scope: no failure; empty scope: zero groups), a type that is not an admission;
//! - a new, consistently declared non-zero operator is refused (`m13ng_operators`);
//! - a binding of records of another order is refused (`m13ng_binding`).
//!
//! The dimensions are derived inside (by the rule of the bound on both operands): the `n(n - 2)(n - 4)` (zero
//! at D = 4, 6, 8) added to a four-Higgs rule is refused `m13ng_value` with the DEFAULT admission, on the rich fixture
//! and on the quartic-trace-only fixture; `n^5` (needs D up to 16) is refused `m13ng_dimension`.
//!
//! One comparison per PHYSICAL vertex: every four-Higgs rule duplicated after a leg permutation (the probe) is
//! refused `m13ng_value`; the same reprints replacing the rules are admitted (the transport to the canonical leg order
//! is exact); a Yukawa rule with its two odd legs exchanged is the same vertex only with its couplings times -1 (the
//! Grassmann sign): admitted with it, refused `m13ng_value` without it.
//!
//! Equality per gauge COMPONENT tuple: a four-gluon rule whose gauge tensor differs from the expected one by
//! an error `E` built so that one sampled product projection of `E` is exactly 0 (the error the contracted comparison
//! can miss) is refused `m13ng_value` at a named component tuple.
//!
//! The metadata the admission derives: the declared Laurent window of an operator equals its store entry's
//! (`DeltaS1.laurent_powers [0] -> [-7]` refused `m13ng_metadata`), and the multiplicity `N_g` the rules use is
//! declared once, external and REAL (declared complex: refused `m13ng_metadata`).
//!
//! Ng-check at TWO independent exact Yukawa points (`multiplet_check::ng_check`, seeded by `NG_CHECK_SEEDS`,
//! chosen by no producer): the shift `1225 Tr(y_u y_u^dag) - 1089 Tr(y_d y_d^dag)` on a `G G H Hdag` rule (the plants'
//! D6) is invisible on the single built-in table (`y_u = 3/7`, `y_d = -5/11`) and seen at each of the two points;
//! M13-ng refuses it `m13ng_value`.
//!
//! The walker ranks the JOINT support (word, power of `N_g`) of the sibling rules of one operator and particle
//! tuple, with `N_g` a random scalar independent of the matrix dimension `M` (`walker::joint_rank`,
//! `Multiplicity::Independent`): the `G G G G` rule writes `w = 1` and `N_g w` and their joint rank is full; the
//! rank-deficient CONTROL (`Multiplicity::Dimension`: `N_g = M`, the columns of `w` and `N_g w` proportional) is
//! refused `m13ng_walker` ("is not independent").

mod m13ng_support;
mod ng_fits_support;

use std::collections::BTreeSet;

use feynkit_renorm::{
    group_graphs::sha256_hex,
    m13_ng::{BINDING, INPUT, OPERATORS, admit, diagnose, meta_of_store, values::{VALUE, ValueOptions, expected_of_store}},
};
use m13ng_support::*;
use serde_json::{Value, json};

fn text(v: &Value) -> String {
    serde_json::to_string_pretty(v).unwrap()
}

fn vertex<'a>(d: &'a mut Value, name: &str) -> &'a mut Value {
    d["vertex_rules"].as_array_mut().unwrap().iter_mut().find(|v| v["name"] == name).unwrap()
}

/// The refusal of the admission (name, detail); panics on an admission.
fn refusal(fx: &Fixture, doc: &Value) -> (String, String) {
    match fx.m13(&text(doc)) {
        Ok(a) => panic!("admitted: groups {} digest {}", a.values().groups, a.values().digest),
        Err(e) => {
            println!("  refused {}: {}", e.name, e.detail.chars().take(400).collect::<String>());
            (e.name, e.detail)
        }
    }
}

#[test]
#[allow(clippy::too_many_lines)]
fn item2_the_admission_reads_its_inputs_and_derives_the_operators() {
    let fx = rich();
    let lower = fx.lower_text();
    let binding = fixture_binding(2);
    // the clean model: the digests are those of the bytes read; the operators the tagged path's store's
    let a = admit(&fx.text(), &lower, &binding).unwrap_or_else(|e| panic!("{e}"));
    println!(
        "clean: model {} store {} port {} operators {:?} records {} groups {} digest {}",
        a.model_sha256(),
        a.store_sha256(),
        a.port_model(),
        a.operators(),
        a.records().len(),
        a.values().groups,
        a.values().digest
    );
    assert_eq!(a.store_sha256(), sha256_hex(lower.as_bytes()));
    assert_eq!(a.model_sha256(), sha256_hex(fx.text().as_bytes()));
    assert_eq!(a.port_model(), "sm_ng");
    let want: BTreeSet<String> = ["S0", "Delta1", "DeltaS1"].map(str::to_owned).into();
    assert_eq!(a.operators(), &want);
    // the "unrelated digest": the admission hashes what it reads; unrelated bytes are no store
    println!("unrelated bytes as the lower store:");
    let e = admit(&fx.text(), "an unrelated lower store", &binding).map(|_| ()).unwrap_err();
    println!("  refused {}: {}", e.name, e.detail);
    assert_eq!(e.name, INPUT);
    // a VALID store of other entries (the tagged fixture's) against the rich model: its non-zero vertex entries are
    // not written
    println!("the tagged fixture's store against the rich model:");
    let other = tagged().lower_text();
    let e = admit(&fx.text(), &other, &binding).map(|_| ()).unwrap_err();
    println!("  refused {}: {}", e.name, e.detail.chars().take(400).collect::<String>());
    assert_eq!(e.name, OPERATORS);
    // a sign flip on DeltaS1 B B: refused by the admission
    let bb = rules_of(&fx.doc, "DeltaS1", &["B", "B"])[0].clone();
    let mut d = fx.doc.clone();
    map_couplings(&mut d, &bb, None, "sign", &|_, e| format!("(-1)*({e})"));
    println!("sign flip on {bb}:");
    let (n, _) = refusal(&fx, &d);
    assert_eq!(n, VALUE);
    // ... a scoped comparison is a DIAGNOSTIC (another type: m13_ng::Diagnostic, never an Admission): at tree scope
    // it sees no failure, at the empty scope it compares nothing
    let tree: BTreeSet<String> = ["S0", "Delta1"].map(str::to_owned).into();
    let diag = diagnose(&fx.ng, &text(&d), &expected_of_store(&fx.lower, &tree), &meta_of_store(&fx.lower, &tree), &ValueOptions::default())
        .unwrap_or_else(|e| panic!("{e}"));
    println!("  diagnostic at tree scope: first failure {:?}, groups {}", diag.first_failure().err().map(|e| e.name), diag.values.groups);
    assert!(diag.first_failure().is_ok());
    let empty = diagnose(&fx.ng, &text(&d), &[], &Default::default(), &ValueOptions::default()).unwrap_or_else(|e| panic!("{e}"));
    println!("  diagnostic at the empty scope: groups {} numbers {}", empty.values.groups, empty.values.values);
    assert_eq!((empty.values.groups, empty.values.values), (0, 0));
    // a new operator, consistently declared, with a non-zero rule (a copy of DeltaS1 B B)
    let mut d = fx.doc.clone();
    let mut op = d["operators"].as_array().unwrap().iter().find(|o| o["name"] == "DeltaS1").unwrap().clone();
    let mut rule = vertex(&mut d, &bb).clone();
    op["name"] = json!("PlantedExtra");
    op["vertex_rules"] = json!(["PlantedExtra_B_B"]);
    rule["name"] = json!("PlantedExtra_B_B");
    rule["operator"] = json!("PlantedExtra");
    d["operators"].as_array_mut().unwrap().push(op);
    d["vertex_rules"].as_array_mut().unwrap().push(rule);
    for pointer in ["/extensions/hepkit_renorm/operators", "/extensions/hepkit_renorm/index_model/operators"] {
        if let Some(table) = d.pointer_mut(pointer).and_then(Value::as_object_mut)
            && let Some(copy) = table.get("DeltaS1").cloned()
        {
            table.insert("PlantedExtra".to_owned(), copy);
        }
    }
    if let Some(rules) = d.pointer_mut("/extensions/hepkit_renorm/index_model/rules").and_then(Value::as_object_mut)
        && let Some(copy) = rules.get(&bb).cloned()
    {
        rules.insert("PlantedExtra_B_B".to_owned(), copy);
    }
    println!("a new consistently declared operator with a non-zero rule:");
    let (n, x) = refusal(&fx, &d);
    assert_eq!(n, OPERATORS);
    assert!(x.contains("PlantedExtra"), "{x}");
    // a binding of records of another order
    println!("a binding of order 3 for the store of order 2:");
    let e = admit(&fx.text(), &lower, &fixture_binding(3)).map(|_| ()).unwrap_err();
    println!("  refused {}: {}", e.name, e.detail);
    assert_eq!(e.name, BINDING);
}

/// The dimension alias: the Lorentz structure of `rule`'s first column plus `shift`, a scalar of products of
/// independently traced hatted metrics (`n = Metric(Hat(dummy(i)),Hat(dummy(i))) = D - 4`).
fn dimension_alias(doc: &mut Value, rule: &str, shift: &str) {
    let lor = vertex(doc, rule)["lorentz_structures"][0].as_str().unwrap().to_owned();
    let mut l = doc["lorentz_structures"].as_array().unwrap().iter().find(|l| l["name"] == lor).unwrap().clone();
    l["name"] = json!("PlantedDimension");
    l["structure"] = json!(format!("{}+{shift}", l["structure"].as_str().unwrap()));
    doc["lorentz_structures"].as_array_mut().unwrap().push(l);
    vertex(doc, rule)["lorentz_structures"][0] = json!("PlantedDimension");
}

/// `n(n - 2)(n - 4)` with `n = D - 4`: zero at `D = 4, 6, 8`, not at `D = 10`.
fn n_n2_n4(first: usize) -> String {
    let n = |i: usize| format!("Metric(Hat(dummy({i})),Hat(dummy({i})))");
    let (a, b, c) = (first, first + 1, first + 2);
    format!("{}*{}*{}+(-6)*{}*{}+8*{}", n(a), n(b), n(c), n(a), n(b), n(a))
}

#[test]
fn item1_the_dimensions_are_derived_from_both_operands() {
    use feynkit_renorm::{
        m13_ng::values::DIMENSION,
        spec::Model,
        store::{OrderStore, Role, StoreEntry},
    };
    // (a) the rich fixture: n(n-2)(n-4) added to a DeltaS1 four-Higgs rule, refused by the DEFAULT admission
    let fx = rich();
    let h4 = rules_of(&fx.doc, "DeltaS1", &["H", "H", "Hdag", "Hdag"])[0].clone();
    let mut d = fx.doc.clone();
    dimension_alias(&mut d, &h4, &n_n2_n4(21));
    println!("rich fixture, {h4} + n(n-2)(n-4):");
    let (n, x) = refusal(&fx, &d);
    assert_eq!(n, VALUE);
    assert!(x.contains("DeltaS1"), "{x}");
    // (b) the quartic-trace-only fixture (k = 0: the physical bound k <= l - #traces)
    let ng = ng_fits_support::sm_ng(1);
    let b = basis(&ng, 0, &["H", "H", "Hdag", "Hdag"]);
    let f = piece(&ng, &b, "H_H_Hdag_Hdag_b1", 0);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store.add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "quartic trace alone").unwrap()).unwrap();
    let qx = write(Model::builtin("sm_one_family").unwrap(), ng, store);
    let clean = qx.m13(&qx.text()).unwrap_or_else(|e| panic!("{e}"));
    println!("quartic trace alone: clean admitted, dimensions {:?}", clean.values().dimensions);
    let rule = qx.rules[0].clone();
    let mut d = qx.doc.clone();
    dimension_alias(&mut d, &rule, &n_n2_n4(11));
    println!("quartic trace alone, {rule} + n(n-2)(n-4):");
    let (n, _) = refusal(&qx, &d);
    assert_eq!(n, VALUE);
    // (c) a bound beyond the supported maximum: n^5 (t = 5, hatted) needs D up to 16
    let mut d = qx.doc.clone();
    let n5 = (31..36).map(|i| format!("Metric(Hat(dummy({i})),Hat(dummy({i})))")).collect::<Vec<_>>().join("*");
    dimension_alias(&mut d, &rule, &n5);
    println!("quartic trace alone, {rule} + n^5:");
    let (n, x) = refusal(&qx, &d);
    assert_eq!(n, DIMENSION);
    assert!(x.contains("needs D up to 16"), "{x}");
}

/// Exchange the texts `pat(a)` and `pat(b)` in `s`.
fn exchange(s: &str, a: usize, b: usize, pat: &dyn Fn(usize) -> String) -> String {
    let tmp = "\u{1}";
    s.replace(&pat(a), tmp).replace(&pat(b), &pat(a)).replace(tmp, &pat(b))
}

/// Reprint `rule` (in place, or as a new rule `fresh` of the same operator) with its printed legs `a` and `b` (from 1)
/// exchanged: the particles, the leg indices (`idx(1,k)`) and momenta (`P(.., k)`) of its Lorentz structures (fresh
/// structures), and `leg(k)` in its index-model rows. The same physical vertex, its legs in another printed order.
fn reprint(d: &mut Value, rule: &str, a: usize, b: usize, fresh: Option<&str>) -> String {
    let mut r = vertex(d, rule).clone();
    r["particles"].as_array_mut().unwrap().swap(a - 1, b - 1);
    let mut names = Vec::new();
    for ln in r["lorentz_structures"].as_array().unwrap().clone() {
        let ln = ln.as_str().unwrap();
        let mut l = d["lorentz_structures"].as_array().unwrap().iter().find(|l| l["name"] == ln).unwrap().clone();
        let s = exchange(l["structure"].as_str().unwrap(), a, b, &|k| format!("idx(1,{k})"));
        let s = exchange(&s, a, b, &|k| format!("),{k})"));
        let name = format!("{ln}_Legs{a}{b}");
        l["name"] = json!(name);
        l["structure"] = json!(s);
        if !d["lorentz_structures"].as_array().unwrap().iter().any(|x| x["name"] == name.as_str()) {
            d["lorentz_structures"].as_array_mut().unwrap().push(l);
        }
        names.push(json!(name));
    }
    r["lorentz_structures"] = json!(names);
    let entries = d["extensions"]["hepkit_renorm"]["index_model"]["rules"].as_object_mut().unwrap();
    let mut ix = entries[rule].clone();
    for row in ix["rows"].as_array_mut().unwrap() {
        let s = exchange(row["network"].as_str().unwrap(), a, b, &|k| format!("leg({k})"));
        row["network"] = json!(s);
    }
    let name = fresh.unwrap_or(rule).to_owned();
    r["name"] = json!(name);
    entries.insert(name.clone(), ix);
    if fresh.is_some() {
        d["vertex_rules"].as_array_mut().unwrap().push(r);
        let op = r_operator(d, rule);
        let o = d["operators"].as_array_mut().unwrap().iter_mut().find(|o| o["name"] == op.as_str()).unwrap();
        o["vertex_rules"].as_array_mut().unwrap().push(json!(name));
    } else {
        *vertex(d, rule) = r;
    }
    name
}

fn r_operator(d: &Value, rule: &str) -> String {
    d["vertex_rules"].as_array().unwrap().iter().find(|v| v["name"] == rule).unwrap()["operator"].as_str().unwrap().to_owned()
}

/// The printed legs (from 1) of `rule` whose particles' fields are `field`.
fn legs_of(d: &Value, rule: &str, field: &str) -> Vec<usize> {
    let r = d["vertex_rules"].as_array().unwrap().iter().find(|v| v["name"] == rule).unwrap();
    r["particles"]
        .as_array()
        .unwrap()
        .iter()
        .enumerate()
        .filter(|(_, p)| {
            d.pointer(&format!("/extensions/hepkit_renorm/reverse_map/particles/{}", p.as_str().unwrap().replace('~', "~0")))
                .and_then(|x| x["field"].as_str())
                == Some(field)
        })
        .map(|(k, _)| k + 1)
        .collect()
}

#[test]
#[allow(clippy::too_many_lines)]
fn item3_one_comparison_per_physical_vertex() {
    let fx = rich();
    let h4 = rules_of(&fx.doc, "DeltaS1", &["H", "H", "Hdag", "Hdag"]);
    assert!(!h4.is_empty());
    // (a) the probe: every four-Higgs rule DUPLICATED after a leg permutation (legs 2 and 3: H and Hdag)
    let mut d = fx.doc.clone();
    for name in &h4 {
        let (hs, hd) = (legs_of(&fx.doc, name, "H"), legs_of(&fx.doc, name, "Hdag"));
        let (a, b) = (hs[0].min(hd[0]), hs[0].max(hd[0]));
        reprint(&mut d, name, a, b, Some(&format!("{name}_Perm")));
    }
    println!("every four-Higgs rule duplicated after a leg permutation:");
    let (n, x) = refusal(&fx, &d);
    assert_eq!(n, VALUE, "{x}");
    assert!(x.contains("DeltaS1") && x.contains("\"H\", \"H\", \"Hdag\", \"Hdag\""), "{x}");
    // (b) the same reprints REPLACING the rules (no duplicate): one physical vertex, admitted (the transport is exact)
    let mut d = fx.doc.clone();
    for name in &h4 {
        let (hs, hd) = (legs_of(&fx.doc, name, "H"), legs_of(&fx.doc, name, "Hdag"));
        let (a, b) = (hs[0].min(hd[0]), hs[0].max(hd[0]));
        reprint(&mut d, name, a, b, None);
    }
    let a = fx.m13(&text(&d)).unwrap_or_else(|e| panic!("the four-Higgs rules in another leg order: {e}"));
    println!("the four-Higgs rules reprinted in another leg order: admitted, groups {}", a.values().groups);
    // (c) the Grassmann sign of the transport: a Yukawa rule with its two odd legs (Q, Ubar) exchanged is the same
    // vertex only with its couplings times -1
    let yuk = rules_of(&fx.doc, "DeltaS1", &["H", "Q", "Ubar"]);
    assert!(!yuk.is_empty());
    let mut with_sign = fx.doc.clone();
    let mut without = fx.doc.clone();
    for name in &yuk {
        let (q, u) = (legs_of(&fx.doc, name, "Q")[0], legs_of(&fx.doc, name, "Ubar")[0]);
        let (a, b) = (q.min(u), q.max(u));
        reprint(&mut with_sign, name, a, b, None);
        map_couplings(&mut with_sign, name, None, "grassmann", &|_, e| format!("(-1)*({e})"));
        reprint(&mut without, name, a, b, None);
    }
    let a = fx.m13(&text(&with_sign)).unwrap_or_else(|e| panic!("H Q Ubar with Q and Ubar exchanged, times -1: {e}"));
    println!("H Q Ubar rules with their odd legs exchanged and the couplings times -1: admitted, groups {}", a.values().groups);
    println!("H Q Ubar rules with their odd legs exchanged, no sign:");
    let (n, x) = refusal(&fx, &without);
    assert_eq!(n, VALUE, "{x}");
    assert!(x.contains("\"H\", \"Q\", \"Ubar\""), "{x}");
}

fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    u64::try_from(u128::from(a) * u128::from(b) % u128::from(p)).unwrap()
}

fn inv_mod(a: u64, p: u64) -> u64 {
    let (mut r, mut b, mut e) = (1u64, a % p, p - 2);
    while e > 0 {
        if e & 1 == 1 {
            r = mul_mod(r, b, p);
        }
        b = mul_mod(b, b, p);
        e >>= 1;
    }
    r
}

#[test]
#[allow(clippy::too_many_lines)]
fn item4_equality_per_gauge_component_tuple() {
    use feynkit_renorm::{m13_ng::values::row_tensor, networks::build::NetModel};
    let fx = rich();
    let rule = rules_of(&fx.doc, "DeltaS1", &["G", "G", "G", "G"])[0].clone();
    let rows0 = rows(&fx.doc, &rule);
    println!("{rule}: colour rows {rows0:?}");
    // the plant: legs 2 and 4 exchanged in the colour network of row 0 only (its Lorentz column and coupling kept):
    // Tr(T1 T2) Tr(T3 T4) -> Tr(T1 T4) Tr(T3 T2), a colour direction that no row of the rule has (exchanging legs 2
    // and 3 gives row 3's direction: the index model then refuses the form before M13-ng)
    let planted = rows0[0].replace("leg(2)", "LEG_T").replace("leg(4)", "leg(2)").replace("LEG_T", "leg(4)");
    assert_ne!(planted, rows0[0]);
    assert!(!rows0.contains(&planted), "a new colour direction");
    let mut d = fx.doc.clone();
    set_row(&mut d, &rule, 0, &planted);
    // the gauge-tensor error E = planted - original row (decision field 0): not zero
    let m0 = NetModel::from_text(&fx.text()).unwrap_or_else(|e| panic!("{}", e.detail));
    let m1 = NetModel::from_text(&text(&d)).unwrap_or_else(|e| panic!("{}", e.detail));
    let (shape, a, p) = row_tensor(&m0, &rule, 0, 0).unwrap_or_else(|e| panic!("{e}"));
    let (shape1, b, _) = row_tensor(&m1, &rule, 0, 0).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(shape, shape1);
    assert_eq!(shape.len(), 4, "four adjoint slots");
    let e: Vec<u64> = a.iter().zip(&b).map(|(x, y)| (y + p - x) % p).collect();
    let nonzero = e.iter().filter(|x| **x != 0).count();
    assert!(nonzero > 0, "the plant changes the gauge tensor");
    // a sampled product projection that does not see E: v1, v2, v3 drawn, v4 solved from the one linear condition
    let dim = shape[0];
    let draw = |leg: u64, c: usize| (leg * 1_000_003 + c as u64 * 7919 + 12_345) % p;
    let (v1, v2, v3): (Vec<u64>, Vec<u64>, Vec<u64>) =
        ((0..dim).map(|c| draw(1, c)).collect(), (0..dim).map(|c| draw(2, c)).collect(), (0..dim).map(|c| draw(3, c)).collect());
    let mut w = vec![0u64; dim];
    for (ix, x) in e.iter().enumerate() {
        if *x == 0 {
            continue;
        }
        let (i, j, k, l) = (ix / (dim * dim * dim), ix / (dim * dim) % dim, ix / dim % dim, ix % dim);
        let t = mul_mod(mul_mod(mul_mod(*x, v1[i], p), v2[j], p), v3[k], p);
        w[l] = (w[l] + t) % p;
    }
    let mut v4 = vec![1u64; dim];
    if let Some(d0) = w.iter().position(|x| *x != 0) {
        let rest = w.iter().enumerate().filter(|(l, _)| *l != d0).fold(0u64, |s, (_, x)| (s + x) % p);
        v4[d0] = mul_mod((p - rest) % p, inv_mod(w[d0], p), p);
    }
    let projection = w.iter().zip(&v4).fold(0u64, |s, (x, y)| (s + mul_mod(*x, *y, p)) % p);
    assert_eq!(projection, 0, "E is invisible to the product projection (v1, v2, v3, v4)");
    assert!(v4.iter().any(|x| *x != 0));
    println!("the error tensor: {nonzero} of {} components non-zero; its projection on (v1, v2, v3, v4) is 0", e.len());
    // the admission decides per gauge component tuple: refused, the tuples named
    let (n, x) = refusal(&fx, &d);
    assert_eq!(n, VALUE, "{x}");
    assert!(x.contains("[\"G\", \"G\", \"G\", \"G\"]") && x.contains("gauge component tuples"), "{x}");
    // The count of tuples, as decided per tuple (the pre-fix single contraction names "1 of 1"); the plant in the
    // kernel of the comparison's own guard vectors: ng_rules_spinor_cycles.rs
    assert!(x.contains(&format!("at {nonzero} of {} gauge component tuples", e.len())), "{x}");
}

#[test]
fn item5_the_declared_laurent_window_and_n_g_are_checked() {
    use feynkit_renorm::m13_ng::METADATA;
    let fx = rich();
    // the declared Laurent window of DeltaS1 is the store's ([0]); [-7] refused by name
    let mut d = fx.doc.clone();
    let w = &mut d["extensions"]["hepkit_renorm"]["operators"]["DeltaS1"]["laurent_powers"];
    println!("DeltaS1's declared window: {w}");
    assert_eq!(*w, json!([0]));
    *w = json!([-7]);
    let (n, x) = refusal(&fx, &d);
    assert_eq!(n, METADATA, "{x}");
    assert!(x.contains("operator DeltaS1") && x.contains("laurent_powers [-7]"), "{x}");
    // N_g declared complex: refused by name
    let mut d = fx.doc.clone();
    let p = d["parameters"].as_array_mut().unwrap().iter_mut().find(|p| p["name"] == "N_g").expect("N_g");
    assert_eq!((&p["nature"], &p["parameter_type"]), (&json!("external"), &json!("real")));
    p["parameter_type"] = json!("complex");
    let (n, x) = refusal(&fx, &d);
    assert_eq!(n, METADATA, "{x}");
    assert!(x.contains("N_g") && x.contains("parameter_type is \"complex\""), "{x}");
}

#[test]
fn item9_the_walker_ranks_the_joint_support_with_n_g_independent() {
    use feynkit_renorm::{
        m13_ng::walker::{Multiplicity, WALKER, joint_rank, walker_check},
        networks::build::NetModel,
    };
    let fx = rich();
    let m = NetModel::from_text(&fx.text()).unwrap_or_else(|e| panic!("{}", e.detail));
    // the check: every group of siblings, N_g a random scalar independent of M
    let w = walker_check(&m, &fx.rules, 4, 4).unwrap_or_else(|e| panic!("{e}"));
    println!("walker: rules {} rows {} numbers {} joint ranks {:?} failures {:?}", w.rules, w.rows, w.numbers, w.ranks, w.failures);
    assert!(w.failures.is_empty(), "{:?}", w.failures);
    assert!(w.ranks.iter().all(|(_, s, _, r)| s == r), "{:?}", w.ranks);
    // the G G G G rule writes the word 1 with N_g^0 and N_g^1 (C6's two elements; B B writes Tr(y_u y_u^dag) and
    // N_g x 1, two words): the joint support holds w and N_g w
    let gggg = rules_of(&fx.doc, "DeltaS1", &["G", "G", "G", "G"]);
    let ind = joint_rank(&m, &gggg, 4, 4, Multiplicity::Independent).unwrap_or_else(|e| panic!("{e}"));
    println!("G G G G, N_g independent of M: words {:?} ranks {:?} failures {:?}", ind.words, ind.ranks, ind.failures);
    assert!(ind.failures.is_empty(), "{:?}", ind.failures);
    assert!(ind.words.iter().any(|x| x == "1") && ind.words.iter().any(|x| x == "N_g^1"), "w and N_g w: {:?}", ind.words);
    assert_eq!(ind.ranks.iter().map(|r| (r.1, r.3)).collect::<Vec<_>>(), vec![(2, 2)], "{:?}", ind.ranks);
    // the rank-deficient CONTROL: N_g = M makes the columns of w and N_g w proportional; refused by name
    let ctl = joint_rank(&m, &gggg, 4, 4, Multiplicity::Dimension).unwrap_or_else(|e| panic!("{e}"));
    println!("G G G G, N_g = M (control): ranks {:?} failures {:?}", ctl.ranks, ctl.failures);
    assert!(
        ctl.failures.iter().any(|f| f.starts_with(&format!("{WALKER}: ")) && f.contains("is not independent")),
        "{:?}",
        ctl.failures
    );
}

/// Ng-check at two independent seeded exact Yukawa points; the single-table kernel shift refused.
#[test]
fn item8_ng_check_at_two_independent_yukawa_points() {
    use feynkit_renorm::multiplet_check::{n_g_at_one_within, ng_check, ng_check_points, ng_n1_yukawas};
    let fx = rich();
    let points = ng_check_points();
    for (i, p) in points.iter().enumerate() {
        let shown: Vec<String> = p.iter().map(|(y, a)| format!("{y} = {a}")).collect();
        println!("ng-check's point {}: {}", i + 1, shown.join(", "));
    }
    assert_eq!(points.len(), 2);
    assert_ne!(points[0], points[1]);
    assert_eq!(points, ng_check_points(), "seeded: the same on every call");
    let single = ng_n1_yukawas();
    for p in &points {
        assert_eq!(p.iter().map(|(y, _)| y).collect::<Vec<_>>(), single.iter().map(|(y, _)| y).collect::<Vec<_>>());
        assert_ne!(p, &single, "a point is not the single built-in table");
    }
    let image = fx.one_family_image();
    let clean = ng_check(&fx.doc, &image, Some(1)).unwrap();
    assert!(clean.failures().is_empty(), "{:?}", clean.failures());
    // the shift on a G G H Hdag rule with a Tr(y_u y_u^dag) row and a Tr(y_d y_d^dag) row (the plants' D6)
    let ggh = rules_of(&fx.doc, "DeltaS1", &["G", "G", "H", "Hdag"])
        .into_iter()
        .find(|r| {
            let rs = rows(&fx.doc, r);
            rs.iter().any(|x| x.contains("y_u(") && !x.contains("y_d("))
                && rs.iter().any(|x| x.contains("y_d(") && !x.contains("y_u("))
        })
        .expect("a G G H Hdag rule with a Tr(y_u y_u^dag) and a Tr(y_d y_d^dag) row");
    let mut d = fx.doc.clone();
    d6_kernel(&mut d, &ggh);
    let one = n_g_at_one_within(&d, &image, &single, Some(1)).unwrap();
    println!("the shift on {ggh}, the single built-in table: {} group values, failures {:?}", one.group_values, one.failures);
    assert!(one.failures.is_empty(), "the shift is invisible on the single built-in table");
    let two = ng_check(&d, &image, Some(1)).unwrap();
    println!("the shift, ng-check at its two points: {:?}", two.failures());
    for (i, (_, r)) in two.points.iter().enumerate() {
        assert!(!r.failures.is_empty(), "ng-check's point {} sees the shift", i + 1);
    }
    let (n, x) = refusal(&fx, &d);
    assert_eq!(n, VALUE, "{x}");
}
