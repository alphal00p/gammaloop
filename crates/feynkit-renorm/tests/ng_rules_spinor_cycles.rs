//! A written rule carries NO closed spinor cycle. M13-ng refuses every closed spinor cycle of every Lorentz structure a
//! compared rule names, `m13ng_spinor_cycle`, before anything is evaluated and whatever the dimensions (the
//! diagnostic's `opts.dims` included): the printed evaluator gives a closed cycle `2^(D/2)`, the expected side `4`, and
//! no count of `D` closes an exponential. A TRUE identity with a closed cycle is refused as well (V8a').
//!
//! Every plant sits on a GRADED fixture (`k <= l - #traces`; never `rich()`): the quartic-trace-only `DeltaS1` (`H H
//! Hdag Hdag`, one trace, `N_g^0`; its rule's structure is `1`) and the `DeltaS1 B Q Qbar` fixture (`[y_d y_d^dag]`,
//! `N_g^0`; an open Dirac line). Negative coefficients are parenthesised (the structure parser splits terms at `+`
//! only: the parser trap). Each test asserts the exact name AND the detail (the rule, the structure, the term, the
//! factors of the cycle), so that no other refusal (a parse error `m13ng_input`, a value `m13ng_value`) passes for it:
//! - a FALSE identity: `s1 s2 + (-36) s3 + 48 n1 + (-16)` with the rule's couplings divided by 48 (48 at D = 4, 6, 8
//!   unnormalised; `48 + 48 (D - 4)` with `tr 1 = 4`);
//! - V8a' (a TRUE identity): `1 + s1 s2 s3 + (-28) s4 s5 + 224 s6 + (-512)` (`= 1` with `tr 1 = 4`);
//! - the product `Q(s)` (`3 Q(s)` added, `Q(s) = (s - 4)(s - 8)(s - 16)`) and X (`12 s - n s - 48 - 12 n - 2 n n`
//!   added);
//! - the one-factor self-trace `Identity(dummy(i),dummy(i))` (it reached `explicit.rs`'s `assert!`);
//! - one cycle through `Gamma` and `ProjM` (`tr(p1slash p2slash ProjM)`);
//! - the diagnostic path (`diagnose` with `opts.dims` given) with V8a;
//! - the CONTROL: the `B Q Qbar` rule's open Dirac lines rewritten through `Identity`, `Gamma` and `ProjM`/`ProjP`
//!   (same value) are still ADMITTED, with the clean model's value digest.
//!
//! And the count of closed spinor cycles in the written rules: the accepted one-family model (sha256 pinned), the
//! loop-order-0 `N_g` model the writer writes from T2, and the loop-order-1 rules of every fixture of the suite.
//!
//! `a_plant_in_the_kernel_of_the_guard_vectors_is_refused_at_its_tuple_count`, a four-gluon plant in the
//! kernel of the comparison's OWN guard vectors (the pre-fix single contraction per sample admits it), refused by the
//! fixed comparison with its count of gauge component tuples.

mod m13ng_support;
mod ng_fits_support;

use std::collections::BTreeSet;

use feynkit_renorm::{
    bases::AllOrderBasis,
    functional::LocalFunctional,
    group_graphs::sha256_hex,
    m13_ng::{
        diagnose, meta_of_store,
        values::{SPINOR_CYCLE, ValueOptions, expected_of_store, spinor_cycles},
    },
    spec::Model,
    store::{OrderStore, Role, StoreEntry},
};
use m13ng_support::*;
use serde_json::{Value, json};

fn text(v: &Value) -> String {
    serde_json::to_string_pretty(v).unwrap()
}

fn vertex<'a>(d: &'a mut Value, name: &str) -> &'a mut Value {
    d["vertex_rules"].as_array_mut().unwrap().iter_mut().find(|v| v["name"] == name).unwrap()
}

/// The text of the Lorentz structure named `name`.
fn structure(d: &Value, name: &str) -> String {
    d["lorentz_structures"]
        .as_array()
        .unwrap()
        .iter()
        .find(|l| l["name"] == name)
        .and_then(|l| l["structure"].as_str())
        .unwrap_or_else(|| panic!("no Lorentz structure {name}"))
        .to_owned()
}

/// A new Lorentz structure `name` with `text` (the other fields, `spins`, of the structure it replaces), put in column
/// `col` of `rule`.
fn put_structure(d: &mut Value, rule: &str, col: usize, name: &str, text: &str) {
    let old = vertex(d, rule)["lorentz_structures"][col].as_str().expect("a column").to_owned();
    let mut l = d["lorentz_structures"].as_array().unwrap().iter().find(|l| l["name"] == old.as_str()).expect("declared").clone();
    l["name"] = json!(name);
    l["structure"] = json!(text);
    d["lorentz_structures"].as_array_mut().unwrap().push(l);
    vertex(d, rule)["lorentz_structures"][col] = json!(name);
}

/// `s = tr 1` as the closed cycle of two unit matrices on fresh labels `a`, `b`.
fn s(a: usize, b: usize) -> String {
    format!("Identity(dummy({a}),dummy({b}))*Identity(dummy({b}),dummy({a}))")
}

/// The factors of `s(a, b)` as the refusal names them.
fn s_factors(a: usize, b: usize) -> String {
    format!("Identity(dummy({a}),dummy({b})) * Identity(dummy({b}),dummy({a}))")
}

/// `n1 = Metric(dummy(a),dummy(b))*Metric(dummy(b),dummy(a)) = D` (V8a's `<n1>`).
fn n_full(a: usize, b: usize) -> String {
    format!("Metric(dummy({a}),dummy({b}))*Metric(dummy({b}),dummy({a}))")
}

/// `n = Metric(Hat(dummy(i)),Hat(dummy(i))) = D - 4` (`n`).
fn n_hat(i: usize) -> String {
    format!("Metric(Hat(dummy({i})),Hat(dummy({i})))")
}

/// The basis element of `b` whose flavour factor prints as `word`, times its first coupling monomial with `N_g^k`.
fn pick(ng: &Model, b: &AllOrderBasis, word: &str, k: i64) -> LocalFunctional {
    let e = b
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().is_some_and(|x| x.to_string() == word))
        .unwrap_or_else(|| {
            panic!(
                "no element {word}: {:?}",
                b.elements.iter().map(|e| e.flavour.as_ref().map_or("-".to_owned(), ToString::to_string)).collect::<Vec<_>>()
            )
        });
    piece(ng, b, &e.name.clone(), k)
}

/// A one-entry `DeltaS1` store (loop order 1) written as a run model.
fn one_entry(f: LocalFunctional, what: &str) -> Fixture {
    let ng = ng_fits_support::sm_ng(1);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store.add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], what).unwrap()).unwrap();
    write(Model::builtin("sm_one_family").unwrap(), ng, store)
}

/// The GRADED quartic-trace-only fixture (`k = 0`, one trace, `l = 1`: `k <= l - #traces`) and its one rule, whose
/// one Lorentz structure is `1`.
fn quartic() -> (Fixture, String) {
    let ng = ng_fits_support::sm_ng(1);
    let b = basis(&ng, 0, &["H", "H", "Hdag", "Hdag"]);
    let f = piece(&ng, &b, "H_H_Hdag_Hdag_b1", 0);
    let fx = one_entry(f, "spinor cycles: the quartic trace alone");
    assert_eq!(fx.rules.len(), 1, "{:?}", fx.rules);
    let rule = fx.rules[0].clone();
    let lor = fx.doc["vertex_rules"].as_array().unwrap().iter().find(|r| r["name"] == rule.as_str()).unwrap()["lorentz_structures"]
        .clone();
    assert_eq!(lor.as_array().unwrap().len(), 1, "{rule}: {lor}");
    assert_eq!(structure(&fx.doc, lor[0].as_str().unwrap()), "1", "{rule}");
    (fx, rule)
}

/// The GRADED `DeltaS1 B Q Qbar` fixture (`[y_d y_d^dag]`, no trace, `N_g^0`).
fn bqq() -> Fixture {
    let ng = ng_fits_support::sm_ng(1);
    let b = basis(&ng, 0, &["Qbar", "Q", "B"]);
    let f = pick(&ng, &b, "[y_d y_d^dag]_(0,0)", 0);
    one_entry(f, "spinor cycles: B Q Qbar [y_d y_d^dag]")
}

/// The admission's refusal (name, detail); panics on an admission.
fn refusal(fx: &Fixture, doc: &Value) -> (String, String) {
    match fx.m13(&text(doc)) {
        Ok(a) => panic!("admitted: groups {} digest {}", a.values().groups, a.values().digest),
        Err(e) => {
            println!("  refused {}: {}", e.name, e.detail.chars().take(600).collect::<String>());
            (e.name, e.detail)
        }
    }
}

/// The quartic fixture's rule with its structure `1` replaced by `plant` (structure `F2Plant`), refused
/// `m13ng_spinor_cycle` naming the rule, the structure, term `term` and the factors `factors`; `cycles` in all.
fn planted_on_the_quartic(what: &str, plant: &str, couplings_over: Option<&str>, term: usize, factors: &str, cycles: usize) {
    let (fx, rule) = quartic();
    let found = spinor_cycles(plant);
    println!("{what}: {plant}\n  closed spinor cycles found: {}", found.len());
    assert_eq!(found.len(), cycles, "{found:?}");
    let mut d = fx.doc.clone();
    put_structure(&mut d, &rule, 0, "F2Plant", plant);
    if let Some(c) = couplings_over {
        map_couplings(&mut d, &rule, None, "spinor_cycles", &|_, e| format!("(1/{c})*({e})"));
    }
    let (n, x) = refusal(&fx, &d);
    assert_eq!(n, SPINOR_CYCLE, "{x}");
    for part in [
        format!("{SPINOR_CYCLE}: rule {rule} (DeltaS1), Lorentz structure F2Plant, term {term} "),
        format!(": a closed spinor cycle through {factors} ({cycles} closed spinor cycle(s) in the structure"),
    ] {
        assert!(x.contains(&part), "{part:?} not in {x}");
    }
}

/// V8a (a FALSE identity `s1 s2 + (-36) s3 + 48 n1 + (-16) = 48`): on the quartic rule whose structure is `1`,
/// with its couplings divided by 48.
fn v8a() -> String {
    format!("{} + (-36)*{} + 48*{} + (-16)", [s(1, 2), s(3, 4)].join("*"), s(5, 6), n_full(7, 8))
}

#[test]
fn the_false_identity_against_48_is_refused_by_name() {
    planted_on_the_quartic("V8a", &v8a(), Some("48"), 1, &s_factors(1, 2), 3);
}

#[test]
fn the_true_identity_is_refused_by_name() {
    // V8a' (a TRUE identity): 1 + Q(s) = 1 with tr 1 = 4; the structure 1 replaced
    let plant = format!(
        "1 + {} + (-28)*{} + 224*{} + (-512)",
        [s(1, 2), s(3, 4), s(5, 6)].join("*"),
        [s(7, 8), s(9, 10)].join("*"),
        s(11, 12)
    );
    planted_on_the_quartic("V8a'", &plant, None, 2, &s_factors(1, 2), 6);
}

#[test]
fn q_of_s_is_refused_by_name() {
    // C Q(s), Q(s) = (s - 4)(s - 8)(s - 16), added to the rule's structure 1 (c = 3)
    let plant = format!(
        "1+3*{}+(-84)*{}+672*{}+(-1536)",
        [s(21, 22), s(23, 24), s(25, 26)].join("*"),
        [s(27, 28), s(29, 30)].join("*"),
        s(31, 32)
    );
    planted_on_the_quartic("Q(s)", &plant, None, 2, &s_factors(21, 22), 6);
}

#[test]
fn x_is_refused_by_name() {
    // X = 12 s - n s - 48 - 12 n - 2 n n (n = D - 4) added: zero at D = 4..10 unnormalised, not at 12
    let plant = format!(
        "1+12*{}+(-1)*{}*{}+(-48)+(-12)*{}+(-2)*{}*{}",
        s(41, 42),
        n_hat(43),
        s(44, 45),
        n_hat(46),
        n_hat(47),
        n_hat(48)
    );
    planted_on_the_quartic("X", &plant, None, 2, &s_factors(41, 42), 2);
}

#[test]
fn the_self_trace_is_refused_by_name() {
    // The one-factor self-trace reached explicit.rs's assert! ("open labels left") through M13-ng
    planted_on_the_quartic("the self-trace", "1+Identity(dummy(51),dummy(51))", None, 2, "Identity(dummy(51),dummy(51))", 1);
}

#[test]
fn a_cycle_through_gamma_and_projm_is_refused_by_name() {
    // tr(p1slash p2slash ProjM): Lorentz labels 61, 62, spinor labels 63-65
    let plant = "1+Gamma(dummy(61),dummy(63),dummy(64))*Gamma(dummy(62),dummy(64),dummy(65))*ProjM(dummy(65),dummy(63))*P(dummy(61),1)*P(dummy(62),2)";
    planted_on_the_quartic(
        "a cycle through Gamma and ProjM",
        plant,
        None,
        2,
        "Gamma(dummy(61),dummy(63),dummy(64)) * Gamma(dummy(62),dummy(64),dummy(65)) * ProjM(dummy(65),dummy(63))",
        1,
    );
}

#[test]
fn the_diagnostic_path_refuses_the_false_identity_by_name() {
    // the opts.dims path (a diagnostic's dimensions, values.rs's bypass of the derived ones) with V8a
    let (fx, rule) = quartic();
    let mut d = fx.doc.clone();
    put_structure(&mut d, &rule, 0, "F2Plant", &v8a());
    map_couplings(&mut d, &rule, None, "spinor_cycles", &|_, e| format!("(1/48)*({e})"));
    let ops = fx.ops(&d);
    assert!(ops.contains("DeltaS1"), "{ops:?}");
    let opts = ValueOptions {
        dims: Some(vec![4, 6, 8]),
        ..ValueOptions::default()
    };
    let e = match diagnose(&fx.ng, &text(&d), &expected_of_store(&fx.lower, &ops), &meta_of_store(&fx.lower, &ops), &opts) {
        Ok(g) => panic!("a diagnostic, not a refusal: first failure {:?}, groups {}", g.first_failure().err(), g.values.groups),
        Err(e) => e,
    };
    println!("diagnose at dims [4, 6, 8], V8a:\n  refused {}: {}", e.name, e.detail);
    assert_eq!(e.name, SPINOR_CYCLE, "{}", e.detail);
    for part in [
        format!("{SPINOR_CYCLE}: rule {rule} (DeltaS1), Lorentz structure F2Plant, term 1 "),
        format!(": a closed spinor cycle through {} (3 closed spinor cycle(s) in the structure", s_factors(1, 2)),
    ] {
        assert!(e.detail.contains(&part), "{part:?} not in {}", e.detail);
    }
}

/// `term` with the first spinor matrix whose row is `head(A, ...)` opened through a unit matrix: `head(A, B)` becomes
/// `Identity(A,dummy(fresh))*head(dummy(fresh), B)` (`Gamma(I, A, B)` likewise); the same value.
fn through_identity(term: &str, fresh: usize) -> Option<String> {
    for head in ["ProjM(", "ProjP(", "Gamma5(", "Gamma("] {
        let Some(i) = term.find(head) else { continue };
        let open = i + head.len();
        let mut depth = 1i32;
        let mut close = open;
        for (k, ch) in term[open..].char_indices() {
            match ch {
                '(' => depth += 1,
                ')' => depth -= 1,
                _ => {}
            }
            if depth == 0 {
                close = open + k;
                break;
            }
        }
        let args = feynkit_renorm::rules_min::lorentz::split_top(&term[open..close], ',');
        let (row, rebuilt) = if head == "Gamma(" {
            (args[1].trim().to_owned(), format!("Gamma({},dummy({fresh}),{})", args[0].trim(), args[2].trim()))
        } else {
            (args[0].trim().to_owned(), format!("{head}dummy({fresh}),{})", args[1].trim()))
        };
        return Some(format!("{}Identity({row},dummy({fresh}))*{rebuilt}{}", &term[..i], &term[close + 1..]));
    }
    None
}

#[test]
fn an_open_chain_through_the_same_factors_is_still_admitted() {
    let fx = bqq();
    let clean = fx.m13(&fx.text()).unwrap_or_else(|e| panic!("the clean B Q Qbar fixture: {e}"));
    println!("clean: admitted, groups {}, digest {}", clean.values().groups, clean.values().digest);
    let mut d = fx.doc.clone();
    let mut through = (false, false, false);
    for rule in fx.rules.clone() {
        let cols: Vec<String> = vertex(&mut d, &rule)["lorentz_structures"]
            .as_array()
            .unwrap()
            .iter()
            .map(|l| l.as_str().unwrap().to_owned())
            .collect();
        for (j, ln) in cols.iter().enumerate() {
            let old = structure(&d, ln);
            assert!(!old.contains("dummy(97)"), "{old}");
            let terms: Vec<String> = feynkit_renorm::rules_min::lorentz::split_top(&old, '+')
                .iter()
                .map(|t| through_identity(t.trim(), 97).unwrap_or_else(|| t.trim().to_owned()))
                .collect();
            let new = terms.join("+");
            println!("{rule} column {j}: {old}\n  -> {new}");
            assert!(spinor_cycles(&new).is_empty(), "{new}");
            through.0 |= new.contains("Identity(");
            through.1 |= new.contains("Gamma(");
            through.2 |= new.contains("ProjM(") || new.contains("ProjP(");
            put_structure(&mut d, &rule, j, &format!("F2Open_{rule}_{j}"), &new);
        }
    }
    assert_eq!(through, (true, true, true), "an open Dirac line through Identity, Gamma and ProjM or ProjP");
    let a = fx.m13(&text(&d)).unwrap_or_else(|e| panic!("the open chains through Identity: {e}"));
    println!("open chains through Identity: admitted, groups {}, digest {}", a.values().groups, a.values().digest);
    assert_eq!(a.values().digest, clean.values().digest, "the same numbers compared");
}

/// (rules, Lorentz structures the rules name, closed spinor cycles in them; declared structures, cycles in them).
fn cycles_in(doc: &Value) -> (usize, usize, usize, usize, usize) {
    let declared: Vec<(String, String)> = doc["lorentz_structures"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|l| (l["name"].as_str().unwrap_or_default().to_owned(), l["structure"].as_str().unwrap_or_default().to_owned()))
        .collect();
    let of = |n: &str| declared.iter().find(|(m, _)| m == n).map(|(_, t)| t.clone());
    let (mut rules, mut refs, mut cycles) = (0, 0, 0);
    for r in doc["vertex_rules"].as_array().into_iter().flatten() {
        rules += 1;
        for ln in r["lorentz_structures"].as_array().into_iter().flatten().filter_map(Value::as_str) {
            refs += 1;
            let found = of(ln).map(|t| spinor_cycles(&t)).unwrap_or_default();
            for (term, _, factors) in &found {
                println!("  CLOSED CYCLE: rule {}, structure {ln}, term {term}: {}", r["name"], factors.join(" * "));
            }
            cycles += found.len();
        }
    }
    let in_declared: usize = declared.iter().map(|(_, t)| spinor_cycles(t).len()).sum();
    (rules, refs, cycles, declared.len(), in_declared)
}

#[test]
fn closed_spinor_cycles_in_the_written_rules_are_counted() {
    let one = Model::builtin("sm_one_family").unwrap();
    let sm1f = gz("sm1f_multiplet_exact_rank.json.gz");
    assert_eq!(sha256_hex(sm1f.as_bytes()), "829a8ed517ee4cb1d89a1c85c6922de31c3320da7d3756829a8d8c819066f5ae");
    let mut docs: Vec<(String, Value)> = vec![
        ("the accepted one-family model (sha256 829a8ed5...)".to_owned(), serde_json::from_str(&sm1f).unwrap()),
        ("the loop-order-0 N_g model written from T2".to_owned(), base(&one)),
    ];
    for (name, fx) in [("rich", rich()), ("tagged", tagged()), ("quartic", quartic().0), ("B Q Qbar", bqq())] {
        let ops: BTreeSet<String> = fx.store.entries().iter().map(|e| e.name.clone()).collect();
        println!("fixture {name}: loop-order-1 entries {ops:?}, rules written {}", fx.rules.len());
        docs.push((format!("the loop-order-1 rules of the {name} fixture"), fx.doc.clone()));
    }
    let mut total = 0;
    for (what, doc) in &docs {
        let (rules, refs, cycles, declared, in_declared) = cycles_in(doc);
        println!(
            "{what}: {rules} rules, {refs} Lorentz structures named by them, {cycles} closed spinor cycles; {declared} declared structures, {in_declared} closed spinor cycles"
        );
        total += cycles + in_declared;
    }
    println!("closed spinor cycles in all: {total}");
    assert_eq!(total, 0);
}

// ---- a plant in the kernel of the comparison's OWN guard vectors ----

fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    u64::try_from(u128::from(a) * u128::from(b) % u128::from(p)).expect("below p")
}

fn inv_mod(a: u64, p: u64) -> u64 {
    let (mut base, mut e, mut out) = (a % p, p - 2, 1u64);
    while e > 0 {
        if e & 1 == 1 {
            out = mul_mod(out, base, p);
        }
        base = mul_mod(base, base, p);
        e >>= 1;
    }
    out
}

/// A basis of the kernel of the matrix `rows` (each of length `cols`) over `F_p`.
fn kernel_mod(rows: &[Vec<u64>], cols: usize, p: u64) -> Vec<Vec<u64>> {
    let mut m = rows.to_vec();
    let mut pivots: Vec<usize> = Vec::new();
    for c in 0..cols {
        let r = pivots.len();
        let Some(k) = (r..m.len()).find(|&i| m[i][c] != 0) else { continue };
        m.swap(r, k);
        let inv = inv_mod(m[r][c], p);
        for x in &mut m[r] {
            *x = mul_mod(*x, inv, p);
        }
        let pivot = m[r].clone();
        for (i, row) in m.iter_mut().enumerate() {
            let f = row[c];
            if i != r && f != 0 {
                for (x, y) in row.iter_mut().zip(&pivot) {
                    *x = (*x + p - mul_mod(f, *y, p)) % p;
                }
            }
        }
        pivots.push(c);
    }
    (0..cols)
        .filter(|c| !pivots.contains(c))
        .map(|fc| {
            let mut v = vec![0u64; cols];
            v[fc] = 1;
            for (row, pc) in m.iter().zip(&pivots) {
                v[*pc] = (p - row[fc]) % p;
            }
            v
        })
        .collect()
}

/// The integer in `[0, prod p)` with the residues `res` modulo the primes `primes` (Garner).
fn crt(res: &[u64], primes: &[u64]) -> u128 {
    let (mut x, mut m) = (0u128, 1u128);
    for (r, p) in res.iter().zip(primes) {
        let xp = u64::try_from(x % u128::from(*p)).expect("below p");
        let mp = u64::try_from(m % u128::from(*p)).expect("below p");
        let t = mul_mod((r + p - xp) % p, inv_mod(mp, *p), *p);
        x += m * u128::from(t);
        m *= u128::from(*p);
    }
    x
}

/// The four-gluon colour invariants as `TG` networks: `Tr(T1 Ta Tb Tc)` for the six orders of (2, 3, 4), and
/// `Tr(T1 T2) Tr(T3 T4)`, `Tr(T1 T3) Tr(T2 T4)`; factors in leg order, sum labels numbered by first appearance.
fn gluon_traces() -> Vec<String> {
    let net = |pairs: [(usize, usize); 4]| {
        let mut order: Vec<usize> = Vec::new();
        for (r, c) in pairs {
            for x in [r, c] {
                if !order.contains(&x) {
                    order.push(x);
                }
            }
        }
        let num = |x: usize| order.iter().position(|y| *y == x).expect("seen") + 1;
        pairs
            .iter()
            .enumerate()
            .map(|(k, (r, c))| format!("TG(leg({}),sum({}),sum({}))", k + 1, num(*r), num(*c)))
            .collect::<Vec<_>>()
            .join("*")
    };
    let mut out = Vec::new();
    for [a, b, c] in [[2, 3, 4], [2, 4, 3], [3, 2, 4], [3, 4, 2], [4, 2, 3], [4, 3, 2]] {
        let mut pairs = [(0, 0); 4];
        for (i, leg) in [1, a, b, c].into_iter().enumerate() {
            pairs[leg - 1] = (i + 1, (i + 1) % 4 + 1);
        }
        out.push(net(pairs));
    }
    for [a, b, c] in [[2, 3, 4], [3, 2, 4]] {
        let mut pairs = [(1, 2); 4];
        pairs[a - 1] = (2, 1);
        pairs[b - 1] = (3, 4);
        pairs[c - 1] = (4, 3);
        out.push(net(pairs));
    }
    out
}

/// The top-level terms of a Lorentz structure (split at `+` outside parentheses).
fn top_terms(s: &str) -> Vec<String> {
    let (mut out, mut cur, mut depth) = (Vec::new(), String::new(), 0i32);
    for ch in s.chars() {
        match ch {
            '(' => depth += 1,
            ')' => depth -= 1,
            '+' if depth == 0 => {
                out.push(std::mem::take(&mut cur));
                continue;
            }
            _ => {}
        }
        cur.push(ch);
    }
    out.push(cur);
    out
}

/// A second rule `name` of the physical vertex of `like`: colour rows `rows` (fresh labels), Lorentz columns
/// `columns` (fresh structures `{name}_L{j}`), the coupling `cn` on the diagonal (row j, column j).
fn add_rule(d: &mut Value, like: &str, name: &str, rows: &[String], columns: &[String], cn: &str) {
    let mut r = vertex(d, like).clone();
    let first = r["lorentz_structures"][0].as_str().expect("a column").to_owned();
    let model = d["lorentz_structures"].as_array().unwrap().iter().find(|l| l["name"] == first.as_str()).unwrap().clone();
    let mut names = Vec::new();
    for (j, s) in columns.iter().enumerate() {
        let mut l = model.clone();
        l["name"] = json!(format!("{name}_L{j}"));
        l["structure"] = json!(s);
        d["lorentz_structures"].as_array_mut().unwrap().push(l);
        names.push(json!(format!("{name}_L{j}")));
    }
    let entries = d["extensions"]["hepkit_renorm"]["index_model"]["rules"].as_object_mut().unwrap();
    let top = entries
        .values()
        .flat_map(|e| e["rows"].as_array().cloned().unwrap_or_default())
        .filter_map(|x| x["label"].as_u64())
        .max()
        .unwrap_or(0);
    let labels: Vec<u64> = (1..=rows.len() as u64).map(|i| top + i).collect();
    entries.insert(
        name.to_owned(),
        json!({"rank": rows.len(), "rows": rows.iter().zip(&labels).map(|(n, l)| json!({"label": l, "network": n})).collect::<Vec<_>>()}),
    );
    let grid: Vec<Value> = (0..rows.len())
        .map(|i| json!((0..columns.len()).map(|j| if i == j { json!(cn) } else { Value::Null }).collect::<Vec<_>>()))
        .collect();
    r["name"] = json!(name);
    r["color_structures"] = json!(labels.iter().map(|l| format!("lab({l})")).collect::<Vec<_>>());
    r["lorentz_structures"] = json!(names);
    r["couplings"] = json!(grid);
    d["vertex_rules"].as_array_mut().unwrap().push(r);
    let op = vertex(d, like)["operator"].as_str().unwrap().to_owned();
    let o = d["operators"].as_array_mut().unwrap().iter_mut().find(|o| o["name"] == op.as_str()).unwrap();
    o["vertex_rules"].as_array_mut().unwrap().push(json!(name));
}

/// The contraction of a colour tensor (`8^4` components, the last slot fastest) with `u[0] x u[1] x u[2] x u[3]`.
fn contract(t: &[u64], u: &[Vec<u64>], p: u64) -> u64 {
    let dim = u[0].len();
    t.iter().enumerate().filter(|(_, x)| **x != 0).fold(0u64, |s, (ix, x)| {
        let w = (0..u.len()).fold(*x, |w, a| {
            let stride = dim.pow(u32::try_from(u.len() - 1 - a).expect("small"));
            mul_mod(w, u[a][ix / stride % dim], p)
        });
        (s + w) % p
    })
}

/// The plant in the kernel of the comparison's OWN guard vectors. An earlier comparison decided a group on ONE
/// contraction per sample `j`, with the random gauge vectors `guard_vec[j]` the comparison draws per (field, D, seed,
/// tuple, axis, j, component) (`values.rs`, the guard's random gauge vectors; drawn here by its own
/// `values::guard_vectors`); the fixed comparison decides every gauge component tuple. The plant: a second rule of the
/// graded four-gluon vertex, `sum_r E_r x S0 n^r` (`r < R`; `S0` the rule's first column, `n = D - 4` as hatted
/// traces), each `E_r` a four-gluon colour invariant with integer coefficients (CRT over the four decision fields)
/// such that `sum_r n(D)^r <E_r, g> = 0` for EVERY guard product vector `g` the comparison draws (per field: 4 per
/// derived D (2 seeds x 2 samples), fewer than the `8 R` unknowns). Its printed vertex differs from the expected one
/// at every component tuple where some `E_r` is not zero: the fixed comparison refuses it with that count; the single
/// contraction is zero at every sample, so a comparison that rests on it admits the rule (and this test fails).
#[test]
#[allow(clippy::too_many_lines)]
fn a_plant_in_the_kernel_of_the_guard_vectors_is_refused_at_its_tuple_count() {
    use feynkit_renorm::{
        exact::decision_fields,
        fingerprint::DEFAULT_DIMENSIONS,
        index_model::Network,
        m13_ng::values::{VALUE, guard_vectors, printed_bound, row_tensor},
        networks::build::NetModel,
    };
    // the GRADED four-gluon fixture (G_G_G_G_b3 at N_g^0)
    let ng = ng_fits_support::sm_ng(1);
    let b = basis(&ng, 0, &["G", "G", "G", "G"]);
    let fx = one_entry(piece(&ng, &b, "G_G_G_G_b3", 0), "spinor cycles: the four-gluon vertex alone");
    assert_eq!(fx.rules.len(), 1, "{:?}", fx.rules);
    let rule = fx.rules[0].clone();
    let clean = fx.m13(&fx.text()).unwrap_or_else(|e| panic!("the clean four-gluon fixture: {e}"));
    let v = clean.values();
    println!("clean {rule}: tuples {}, dimensions {:?}, groups {}, digest {}", v.tuples, v.dimensions, v.groups, v.digest);
    // the vertex's tuple index: the comparison's tuples are keyed (operator, sorted fields) in a BTreeMap
    // (`values.rs`, `tuples`); here every one is written (their number is the report's), the fields are the particles
    let keys: BTreeSet<(String, Vec<String>)> = fx.doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| {
            let mut fs: Vec<String> =
                x["particles"].as_array().unwrap().iter().map(|q| q.as_str().unwrap().to_owned()).collect();
            fs.sort();
            (x["operator"].as_str().unwrap().to_owned(), fs)
        })
        .collect();
    assert_eq!(keys.len(), v.tuples, "every compared vertex is written");
    let me = ("DeltaS1".to_owned(), vec!["G".to_owned(); 4]);
    let ti = keys.iter().position(|k| *k == me).expect("the four-gluon vertex");
    println!("tuple index of {me:?}: {ti} of {}", keys.len());
    let r = fx.doc["vertex_rules"].as_array().unwrap().iter().find(|x| x["name"] == rule.as_str()).unwrap().clone();
    let cn = r["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .flat_map(|x| x.as_array().cloned().unwrap_or_default())
        .find_map(|c| c.as_str().map(str::to_owned))
        .expect("a coupling cell");
    let s0 = structure(&fx.doc, r["lorentz_structures"][0].as_str().unwrap());
    // the plant's columns S0 n^r (r < R; n = D - 4 as hatted traces): the fewest R whose derived dimensions give
    // fewer guard conditions (4 per D and field) than unknowns (8 per row)
    let column = |r: usize| {
        let ns: String = (0..r).map(|i| format!("*{}", n_hat(91 + i))).collect();
        top_terms(&s0).iter().map(|t| format!("{t}{ns}")).collect::<Vec<_>>().join("+")
    };
    // the comparison derives one dimension list per vertex from all its bounds (both rules, the expected side): the
    // clean vertex's list extended for the plant's columns
    assert_eq!(v.dimensions.len(), 1, "{:?}", v.dimensions);
    let clean_dims = v.dimensions.keys().next().cloned().unwrap_or_else(|| DEFAULT_DIMENSIONS.to_vec());
    assert!(clean_dims.starts_with(&DEFAULT_DIMENSIONS), "{clean_dims:?}");
    let derived = |cols: &[String]| {
        let mut dims = clean_dims.clone();
        for t in cols {
            let bs = printed_bound(t).unwrap_or_else(|e| panic!("{e}"));
            while bs.undecided(&dims).is_some() {
                dims.push(dims.last().copied().unwrap_or(8) + 2);
            }
        }
        dims
    };
    let opts = ValueOptions::default();
    let per_d = opts.seeds.len() * opts.samples;
    let (columns, dims) = (2..=4)
        .map(|rr| {
            let cols: Vec<String> = (0..rr).map(column).collect();
            let dims = derived(&cols);
            (cols, dims)
        })
        .find(|(cols, dims)| per_d * dims.len() < 8 * cols.len())
        .expect("a plant with fewer conditions than unknowns");
    let big_r = columns.len();
    println!("coupling {cn}; columns {columns:?}; derived dimensions {dims:?}");
    // the colour basis per field: a probe rule of the vertex with the eight invariants as rows
    let traces = gluon_traces();
    let mut probe = fx.doc.clone();
    add_rule(&mut probe, &rule, "F2Basis", &traces, &vec![s0.clone(); traces.len()], &cn);
    let pm = NetModel::from_text(&text(&probe)).unwrap_or_else(|e| panic!("the probe: {}", e.detail));
    let fields = decision_fields();
    let primes: Vec<u64> = fields.iter().map(|f| f.field.p()).collect();
    // the comparison's guard vectors at (field p, D, seed, sample j) of tuple ti: the comparison's own function
    // (`values::guard_vectors`), four gluon axes of dimension 8
    let guard = |p: u64, dim: usize, seed: u64, j: usize| -> Vec<Vec<u64>> { guard_vectors(seed, dim, p, ti, &[8; 4], j) };
    let mut kappa: Vec<Vec<u64>> = Vec::new();
    for (fi, p) in primes.iter().copied().enumerate() {
        let basis_t: Vec<Vec<u64>> = (0..traces.len())
            .map(|k| {
                let (shape, t, q) = row_tensor(&pm, "F2Basis", k, fi).unwrap_or_else(|e| panic!("{e}"));
                assert_eq!((shape, q), (vec![8; 4], p));
                t
            })
            .collect();
        if fi == 0 {
            // the eight invariants are independent (SU(3): nine trace structures, one relation)
            let comps: Vec<Vec<u64>> = (0..basis_t[0].len()).map(|c| basis_t.iter().map(|t| t[c]).collect()).collect();
            assert!(kernel_mod(&comps, traces.len(), p).is_empty(), "the eight invariants are independent");
        }
        // one condition per (D, seed, sample): sum_r n(D)^r <E_r, g>, unknowns (r, k)
        let mut a = Vec::new();
        for &dim in &dims {
            let n = (dim as u64 + p - 4) % p;
            for &seed in &opts.seeds {
                for j in 0..opts.samples {
                    let g: Vec<u64> = basis_t.iter().map(|t| contract(t, &guard(p, dim, seed, j), p)).collect();
                    let mut row = Vec::new();
                    let mut w = 1u64;
                    for _ in 0..big_r {
                        row.extend(g.iter().map(|x| mul_mod(*x, w, p)));
                        w = mul_mod(w, n, p);
                    }
                    a.push(row);
                }
            }
        }
        let ker = kernel_mod(&a, big_r * traces.len(), p);
        println!("field {fi} (p = {p}): {} conditions, {} unknowns, kernel dimension {}", a.len(), big_r * traces.len(), ker.len());
        assert!(ker.len() + a.len() >= big_r * traces.len() && !ker.is_empty());
        // a generic kernel vector: sum_i (i + 1) ker_i
        let mut kv = vec![0u64; big_r * traces.len()];
        for (i, k) in ker.iter().enumerate() {
            for (x, y) in kv.iter_mut().zip(k) {
                *x = (*x + mul_mod(i as u64 + 1, *y, p)) % p;
            }
        }
        kappa.push(kv);
    }
    // the integer coefficients (CRT over the four fields) and the plant's rows E_r
    let rows: Vec<String> = (0..big_r)
        .map(|rr| {
            traces
                .iter()
                .enumerate()
                .filter_map(|(k, t)| {
                    let res: Vec<u64> = kappa.iter().map(|kv| kv[rr * traces.len() + k]).collect();
                    let c = crt(&res, &primes);
                    (c != 0).then(|| format!("{c}*{t}"))
                })
                .collect::<Vec<_>>()
                .join(" + ")
        })
        .collect();
    for x in &rows {
        assert!(Network::parse(x).is_ok(), "{x}");
        println!("plant row: {x}");
    }
    let mut d = fx.doc.clone();
    add_rule(&mut d, &rule, "F2Kernel", &rows, &columns, &cn);
    // [run] the plant is in the kernel of every guard product vector, in every field, and is not zero
    let m = NetModel::from_text(&text(&d)).unwrap_or_else(|e| panic!("the plant: {}", e.detail));
    let mut tuples_differ = 0usize;
    let mut n_comp = 0usize;
    for (fi, p) in primes.iter().copied().enumerate() {
        let e: Vec<Vec<u64>> = (0..big_r).map(|rr| row_tensor(&m, "F2Kernel", rr, fi).unwrap_or_else(|x| panic!("{x}")).1).collect();
        let differ = (0..e[0].len()).filter(|c| e.iter().any(|t| t[*c] != 0)).count();
        if fi == 0 {
            (tuples_differ, n_comp) = (differ, e[0].len());
        }
        assert_eq!(differ, tuples_differ, "the same component tuples in field {fi}");
        for &dim in &dims {
            let n = (dim as u64 + p - 4) % p;
            for &seed in &opts.seeds {
                for j in 0..opts.samples {
                    let u = guard(p, dim, seed, j);
                    let (mut sum, mut w) = (0u64, 1u64);
                    for t in &e {
                        sum = (sum + mul_mod(w, contract(t, &u, p), p)) % p;
                        w = mul_mod(w, n, p);
                    }
                    assert_eq!(sum, 0, "field {fi}, D = {dim}, seed {seed}, sample {j}");
                }
            }
        }
    }
    assert!(tuples_differ > 0);
    println!("the plant: some E_r non-zero at {tuples_differ} of {n_comp} gauge component tuples; every guard contraction 0");
    // the fixed comparison: refused per gauge component tuple, with that count
    let (name, x) = refusal(&fx, &d);
    assert_eq!(name, VALUE, "{x}");
    assert!(x.contains("DeltaS1 [\"G\", \"G\", \"G\", \"G\"]"), "{x}");
    assert!(x.contains(&format!("at {tuples_differ} of {n_comp} gauge component tuples")), "{x}");
}
