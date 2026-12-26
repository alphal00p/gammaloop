//! The ROLES of the spinor indices of the written rules, refused by M13-ng's admission BY NAME before anything is
//! evaluated. `m13ng_spinor_chain` is the admission's name for a refusal of `index_model::spinor_roles::check` (its
//! kind (i),
//! (ii) or (iii) in the detail); `m13ng_spinor_cycle` keeps the closed components.
//!
//! The plants, each refused by name with its detail:
//! - the plants O4a, O4b, O4c, O4c' and O4d, the same fixture and the same strings: the graded `DeltaS1 B Q Qbar`
//!   fixture, its first rule, column 0; `a` is the leg at the ROW end of the clean open chain (the barred-fermion leg),
//!   `b` the leg at its column end;
//! - four more, on the same rule (legs 1, 2 are its spinor legs `a`, `b`; the Lorentz leg 3 is its vector leg `v`);
//! - the dangling all-dummy chain: the plant S1c on the quartic fixture;
//! - a pure `Gamma` trace, and cycles in one term that reuse the dummy names of the open chains of other terms; each is
//!   a PRINTED identity at D = 4, 6, 8 (`s = 2^(D/2)`), so that M_NOGAMMA and M_WHOLE (mutants of `spinor_cycles`)
//!   ADMIT it: they are killed on the decision;
//! - one plant per part (i), (ii) and (iii) whose value is the same in EVERY representation of the Dirac matrices (a
//!   malformed term cancelled by an honest one), so that the part switched off ADMITS it (the second representation
//!   cannot see it): each part is killed on the decision.
//!
//! The second representation keeps the Clifford relations, `gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3`, the
//! projectors and the traces, and `Gamma5`, `ProjM`, `ProjP` are not symmetric there; the plants R (first spinor factor
//! swapped: row-to-row) and C (last: column-to-column) are refused by name.
//!
//! Every plant prints ONE line `OUTCOME <tag>: ADMITTED ... | REFUSED <name>: <detail> | PANIC <message>` before
//! its assertion, so that the run of this file without the fix records what the admission did; the names are written as
//! text here, not as the library's constants, so that the file compiles there. Negative coefficients are parenthesised
//! (the structure parser splits terms at `+` only). Statements of an admission: STATEMENT line 1, printed through
//! `Admission::propagators()`.

mod m13ng_support;
mod ng_fits_support;

use feynkit_renorm::{
    bases::AllOrderBasis,
    functional::LocalFunctional,
    rules_min::lorentz::{Factor, Name, parse_product, split_top},
    spec::Model,
    store::{OrderStore, Role, StoreEntry},
};
use m13ng_support::*;
use serde_json::{Value, json};

/// The admission's names, as text.
const CHAIN: &str = "m13ng_spinor_chain";
const CYCLE: &str = "m13ng_spinor_cycle";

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

/// A new Lorentz structure `name` with `text` (the other fields of the structure it replaces), put in column `col` of
/// `rule`.
fn put_structure(d: &mut Value, rule: &str, col: usize, name: &str, text: &str) {
    let old = vertex(d, rule)["lorentz_structures"][col].as_str().expect("a column").to_owned();
    let mut l = d["lorentz_structures"].as_array().unwrap().iter().find(|l| l["name"] == old.as_str()).expect("declared").clone();
    l["name"] = json!(name);
    l["structure"] = json!(text);
    d["lorentz_structures"].as_array_mut().unwrap().push(l);
    vertex(d, rule)["lorentz_structures"][col] = json!(name);
}

/// `s = tr 1` as the closed cycle of two unit matrices on the labels `a`, `b`.
fn s(a: usize, b: usize) -> String {
    format!("Identity(dummy({a}),dummy({b}))*Identity(dummy({b}),dummy({a}))")
}

/// `n = Metric(Hat(dummy(i)),Hat(dummy(i))) = D - 4`.
fn n_hat(i: usize) -> String {
    format!("Metric(Hat(dummy({i})),Hat(dummy({i})))")
}

/// The basis element of `b` whose flavour factor prints as `word`, times its first coupling monomial with `N_g^k`.
fn pick(ng: &Model, b: &AllOrderBasis, word: &str, k: i64) -> LocalFunctional {
    let e = b
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().is_some_and(|x| x.to_string() == word))
        .unwrap_or_else(|| panic!("no element {word}"));
    piece(ng, b, &e.name.clone(), k)
}

/// A one-entry `DeltaS1` store (loop order 1) written as a run model.
fn one_entry(f: LocalFunctional, what: &str) -> Fixture {
    let ng = ng_fits_support::sm_ng(1);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store.add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], what).unwrap()).unwrap();
    write(Model::builtin("sm_one_family").unwrap(), ng, store)
}

/// The GRADED quartic-trace-only fixture and its one rule, whose one Lorentz structure is `1`.
fn quartic() -> (Fixture, String) {
    let ng = ng_fits_support::sm_ng(1);
    let b = basis(&ng, 0, &["H", "H", "Hdag", "Hdag"]);
    let f = piece(&ng, &b, "H_H_Hdag_Hdag_b1", 0);
    let fx = one_entry(f, "spinor roles: the quartic trace alone");
    assert_eq!(fx.rules.len(), 1, "{:?}", fx.rules);
    let rule = fx.rules[0].clone();
    let lor = fx.doc["vertex_rules"].as_array().unwrap().iter().find(|r| r["name"] == rule.as_str()).unwrap()["lorentz_structures"]
        .clone();
    assert_eq!(structure(&fx.doc, lor[0].as_str().unwrap()), "1", "{rule}");
    (fx, rule)
}

/// The GRADED `DeltaS1 B Q Qbar` fixture (`[y_d y_d^dag]`, no trace, `N_g^0`).
fn bqq() -> Fixture {
    let ng = ng_fits_support::sm_ng(1);
    let b = basis(&ng, 0, &["Qbar", "Q", "B"]);
    let f = pick(&ng, &b, "[y_d y_d^dag]_(0,0)", 0);
    one_entry(f, "spinor roles: B Q Qbar [y_d y_d^dag]")
}

/// What the admission did.
#[derive(Debug)]
enum Outcome {
    Admitted(String),
    Refused(String, String),
    Panic(String),
}

/// The admission of `doc` (with the fixture's lower store and binding), printed as ONE `OUTCOME` line.
fn outcome(tag: &str, fx: &Fixture, doc: &Value) -> Outcome {
    let t = text(doc);
    let o = match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| fx.m13(&t))) {
        Ok(Ok(a)) => Outcome::Admitted(format!("groups {} digest {}; {}", a.values().groups, a.values().digest, a.propagators())),
        Ok(Err(e)) => Outcome::Refused(e.name, e.detail),
        Err(p) => Outcome::Panic(
            p.downcast_ref::<String>()
                .cloned()
                .or_else(|| p.downcast_ref::<&str>().map(|s| (*s).to_owned()))
                .unwrap_or_default(),
        ),
    };
    match &o {
        Outcome::Admitted(x) => println!("OUTCOME {tag}: ADMITTED {x}"),
        Outcome::Refused(n, d) => println!("OUTCOME {tag}: REFUSED {n}: {}", d.chars().take(1200).collect::<String>()),
        Outcome::Panic(m) => println!("OUTCOME {tag}: PANIC {m}"),
    }
    o
}

/// `doc` is refused `name`, its detail holding every one of `parts`.
fn refused(tag: &str, fx: &Fixture, doc: &Value, name: &str, parts: &[String]) {
    match outcome(tag, fx, doc) {
        Outcome::Refused(n, d) => {
            assert_eq!(n, name, "{tag}: {d}");
            for p in parts {
                assert!(d.contains(p.as_str()), "{tag}: {p:?} not in {d}");
            }
        }
        o => panic!("{tag}: not refused {name}: {o:?}"),
    }
}

/// The leg numbers at the row ends and at the column ends of the spinor matrices of `term` (`idx(1,k)` only).
fn leg_ends(term: &str) -> (Vec<usize>, Vec<usize>) {
    let (_, fs) = parse_product(term).unwrap_or_else(|e| panic!("{term}: {e}"));
    let (mut rows, mut cols) = (Vec::new(), Vec::new());
    for f in fs {
        if let Factor::Gamma(_, r, c) | Factor::Mat(_, r, c) = f {
            if let Name::E(k) = r {
                rows.push(k);
            }
            if let Name::E(k) = c {
                cols.push(k);
            }
        }
    }
    (rows, cols)
}

/// The `B Q Qbar` fixture's first rule: its column-0 structure, its number of terms, and its legs: `a` at the row end of
/// the clean open chain (term 1), `b` at its column end, `v` the third leg; the particles.
struct Bqq {
    fx: Fixture,
    rule: String,
    old: String,
    terms: usize,
    a: usize,
    b: usize,
    v: usize,
    particles: Vec<String>,
}

fn bqq_rule() -> Bqq {
    let fx = bqq();
    let rule = fx.rules[0].clone();
    let r = fx.doc["vertex_rules"].as_array().unwrap().iter().find(|r| r["name"] == rule.as_str()).unwrap().clone();
    let ln = r["lorentz_structures"][0].as_str().unwrap().to_owned();
    let old = structure(&fx.doc, &ln);
    let first = split_top(&old, '+')[0].clone();
    let (rows, cols) = leg_ends(first.trim());
    assert_eq!((rows.len(), cols.len()), (1, 1), "one open chain in {old:?}");
    let particles: Vec<String> = r["particles"].as_array().unwrap().iter().map(|p| p.as_str().unwrap().to_owned()).collect();
    assert_eq!(particles.len(), 3, "{particles:?}");
    let v = (1..=3).find(|k| *k != rows[0] && *k != cols[0]).unwrap();
    let terms = split_top(&old, '+').len();
    println!(
        "B Q Qbar: rule {rule} (operator {}), particles {particles:?}, column 0 {ln} = {old:?} ({terms} terms); row end leg {}, column end leg {}, other leg {v}",
        r["operator"], rows[0], cols[0]
    );
    Bqq {
        fx,
        rule,
        old,
        terms,
        a: rows[0],
        b: cols[0],
        v,
        particles,
    }
}

/// The `B Q Qbar` rule's column 0 replaced by `plant(rule)` (structure `name`): the rule and the planted document.
fn on_bqq(tag: &str, name: &str, plant: &dyn Fn(&Bqq) -> String) -> (Bqq, Value) {
    let q = bqq_rule();
    let new = plant(&q);
    println!("{tag}: {} column 0:\n  {:?}\n  -> {new:?}", q.rule, q.old);
    let mut d = q.fx.doc.clone();
    put_structure(&mut d, &q.rule, 0, name, &new);
    (q, d)
}

/// The detail's start for a refusal of kind `kind` at term `term` of structure `name` of the `B Q Qbar` rule.
fn at(kind: &str, q: &Bqq, name: &str, term: usize) -> String {
    format!("{CHAIN}: ({kind}) rule {} (DeltaS1), Lorentz structure {name}, term {term} ", q.rule)
}

// ---- the planted roles, refused m13ng_spinor_chain ----

#[test]
fn the_clean_fixtures_are_admitted() {
    let q = bqq_rule();
    assert!(matches!(outcome("CLEAN B Q Qbar", &q.fx, &q.fx.doc), Outcome::Admitted(_)));
    let (fx, _) = quartic();
    assert!(matches!(outcome("CLEAN quartic", &fx, &fx.doc), Outcome::Admitted(_)));
}

/// The values of the clean `B Q Qbar` fixture are compared in BOTH representations of `values::BASES`. The
/// mutant that keeps the Dirac representation alone (`(0..BASES.len())` -> `(0..1)` in `compare_values`) is
/// killed here.
#[test]
fn low1_the_values_are_compared_in_both_representations() {
    let q = bqq_rule();
    let a = q.fx.m13(&text(&q.fx.doc)).expect("the clean B Q Qbar fixture is admitted");
    let want: std::collections::BTreeSet<&str> = feynkit_renorm::m13_ng::values::BASES.iter().map(|b| b.1).collect();
    println!("LOW-1: numbers compared {} in {:?}; {}", a.values().values, a.values().bases, a.propagators());
    assert_eq!(a.values().bases, want, "the representations the values were compared in");
}

fn o4c(q: &Bqq) -> String {
    format!(
        "{}+Gamma(Hat(dummy(91)),dummy(92),idx(1,{a}))*Gamma(Hat(dummy(91)),dummy(92),idx(1,{b}))",
        q.old,
        a = q.a,
        b = q.b
    )
}

fn o4c_prime(q: &Bqq) -> String {
    format!("{}+Gamma(dummy(93),idx(1,{a}),dummy(94))*Gamma(dummy(93),idx(1,{b}),dummy(94))", q.old, a = q.a, b = q.b)
}

fn w(q: &Bqq) -> String {
    format!("{}+Gamma(dummy(1),idx(1,{a}),dummy(2))*Gamma(dummy(1),idx(1,{b}),dummy(2))", q.old, a = q.a, b = q.b)
}

#[test]
fn o4c_a_row_to_row_contraction_is_refused_by_name() {
    let (q, d) = on_bqq("O4c", "I21Plant", &o4c);
    let t = q.terms + 1;
    refused("O4c", &q.fx, &d, CHAIN, &[at("i", &q, "I21Plant", t), ": a dummy used twice as a row: dummy(92)".to_owned()]);
}

#[test]
fn o4c_prime_a_column_to_column_contraction_is_refused_by_name() {
    let (q, d) = on_bqq("O4c'", "I21Plant", &o4c_prime);
    let t = q.terms + 1;
    refused("O4c'", &q.fx, &d, CHAIN, &[at("i", &q, "I21Plant", t), ": a dummy used twice as a column: dummy(94)".to_owned()]);
}

#[test]
fn two_legs_on_the_rows_is_refused_by_name() {
    let (q, d) = on_bqq("I24 W", "I21Plant", &w);
    let t = q.terms + 1;
    refused("I24 W", &q.fx, &d, CHAIN, &[at("i", &q, "I21Plant", t), ": a dummy used twice as a column: dummy(2)".to_owned()]);
}

/// Every factor of `text` whose head is one of `heads` with its last two arguments (the spinor row and column)
/// exchanged.
fn swap(text: &str, heads: &[&str]) -> String {
    split_top(text, '+')
        .iter()
        .map(|t| {
            split_top(t.trim(), '*')
                .iter()
                .map(|f| {
                    let f = f.trim();
                    for h in heads {
                        if let Some(inner) = f.strip_prefix(h).and_then(|x| x.strip_suffix(')')) {
                            let mut a: Vec<String> = split_top(inner, ',').iter().map(|x| x.trim().to_owned()).collect();
                            let n = a.len();
                            a.swap(n - 2, n - 1);
                            return format!("{h}{})", a.join(","));
                        }
                    }
                    f.to_owned()
                })
                .collect::<Vec<_>>()
                .join("*")
        })
        .collect::<Vec<_>>()
        .join("+")
}

/// The first transposed term of O4d: (rule, structure, term, text).
type FirstTransposed = Option<(String, String, usize, String)>;

/// The plant O4d on the `B Q Qbar` fixture: every `ProjM`, `ProjP`, `Gamma5` of every column of every rule of the
/// fixture transposed (structures `I21Swap_<rule>_<column>`); with the first changed (rule, column, term) in the
/// file's order.
fn o4d() -> (Fixture, Value, FirstTransposed) {
    let fx = bqq();
    let mut d = fx.doc.clone();
    let mut n = 0;
    for rule in fx.rules.clone() {
        let cols: Vec<String> =
            vertex(&mut d, &rule)["lorentz_structures"].as_array().unwrap().iter().map(|l| l.as_str().unwrap().to_owned()).collect();
        for (j, ln) in cols.iter().enumerate() {
            let old = structure(&d, ln);
            let new = swap(&old, &["ProjM(", "ProjP(", "Gamma5("]);
            if new != old {
                n += 1;
                println!("O4d: {rule} column {j}: {old:?}\n  -> {new:?}");
            }
            put_structure(&mut d, &rule, j, &format!("I21Swap_{rule}_{j}"), &new);
        }
    }
    println!("O4d: {n} structures changed");
    // the first changed term in the file's order (rules, their columns, terms)
    let mut first = None;
    'rules: for r in d["vertex_rules"].as_array().unwrap() {
        let name = r["name"].as_str().unwrap().to_owned();
        if !fx.rules.contains(&name) {
            continue;
        }
        for ln in r["lorentz_structures"].as_array().unwrap().iter().map(|l| l.as_str().unwrap().to_owned()) {
            let new = structure(&d, &ln);
            for (ti, t) in split_top(&new, '+').iter().enumerate() {
                if swap(t, &["ProjM(", "ProjP(", "Gamma5("]) != *t {
                    first = Some((name, ln, ti + 1, t.trim().to_owned()));
                    break 'rules;
                }
            }
        }
    }
    (fx, d, first)
}

/// The first spinor dummy of `term`, in order of first appearance, that is not once a row and once a column, with its
/// counts (rows, columns).
fn first_bad_dummy(term: &str) -> Option<(usize, usize, usize)> {
    let (_, fs) = parse_product(term).unwrap_or_else(|e| panic!("{term}: {e}"));
    let mut order: Vec<usize> = Vec::new();
    let mut counts: std::collections::BTreeMap<usize, (usize, usize)> = std::collections::BTreeMap::new();
    for f in fs {
        if let Factor::Gamma(_, r, c) | Factor::Mat(_, r, c) = f {
            for (n, row) in [(r, true), (c, false)] {
                if let Name::D(i) = n {
                    if !order.contains(&i) {
                        order.push(i);
                    }
                    let e = counts.entry(i).or_default();
                    if row {
                        e.0 += 1;
                    } else {
                        e.1 += 1;
                    }
                }
            }
        }
    }
    order.into_iter().find(|i| counts[i] != (1, 1)).map(|i| (i, counts[&i].0, counts[&i].1))
}

#[test]
fn o4d_every_projector_and_gamma5_transposed_is_refused_by_name() {
    let (fx, d, first) = o4d();
    let (rule, ln, term, written) = first.expect("a transposed term");
    let op = d["vertex_rules"].as_array().unwrap().iter().find(|r| r["name"] == rule.as_str()).unwrap()["operator"]
        .as_str()
        .unwrap()
        .to_owned();
    println!("O4d: the first transposed term is rule {rule}, structure {ln}, term {term}: {written:?}");
    let mut parts = Vec::new();
    match first_bad_dummy(&written) {
        Some((i, 0, 2)) => {
            parts.push(format!("{CHAIN}: (i) rule {rule} ({op}), Lorentz structure {ln}, term {term} "));
            parts.push(format!(": a dummy used twice as a column: dummy({i})"));
        }
        Some((i, 2, 0)) => {
            parts.push(format!("{CHAIN}: (i) rule {rule} ({op}), Lorentz structure {ln}, term {term} "));
            parts.push(format!(": a dummy used twice as a row: dummy({i})"));
        }
        Some(x) => panic!("O4d: an unexpected count {x:?} in {written}"),
        None => {
            // a one-factor chain transposed: the open chain runs from the column leg to the row leg
            let (rows, _) = leg_ends(&written);
            parts.push(format!("{CHAIN}: (iii) rule {rule} ({op}), Lorentz structure {ln}, term {term} "));
            parts.push(format!(": an open chain from idx(1,{}) (row; leg {}", rows[0], rows[0]));
        }
    }
    refused("O4d", &fx, &d, CHAIN, &parts);
}

#[test]
fn the_dangling_all_dummy_chain_is_a_dummy_used_once() {
    // An all-dummy segment with two ends, not a closed cycle
    let (fx, rule) = quartic();
    let mut d = fx.doc.clone();
    put_structure(&mut d, &rule, 0, "F3Plant", "1+Identity(dummy(1),dummy(2))+Identity(dummy(2),dummy(1))");
    refused(
        "dangling chain (S1c)",
        &fx,
        &d,
        CHAIN,
        &[
            format!("{CHAIN}: (i) rule {rule} (DeltaS1), Lorentz structure F3Plant, term 2 \"Identity(dummy(1),dummy(2))\""),
            ": a dummy used once: dummy(1) (as a row)".to_owned(),
        ],
    );
}

// The three parts, each on a plant whose value is the same in every representation: switched off, the part ADMITS
// its plant (killed on the decision, not only on the message).

#[test]
fn part_i_a_row_row_and_column_column_join_through_unit_matrices_is_refused() {
    // Identity(a, x) Identity(y, x) Identity(y, b) = 1_ab in every basis, minus Identity(a, b): the value is the clean one
    let (q, d) = on_bqq("part (i)", "F3Plant", &|q: &Bqq| {
        format!(
            "{}+Identity(idx(1,{a}),dummy(95))*Identity(dummy(96),dummy(95))*Identity(dummy(96),idx(1,{b}))+(-1)*Identity(idx(1,{a}),idx(1,{b}))",
            q.old,
            a = q.a,
            b = q.b
        )
    });
    let t = q.terms + 1;
    refused("part (i)", &q.fx, &d, CHAIN, &[at("i", &q, "F3Plant", t), ": a dummy used twice as a column: dummy(95)".to_owned()]);
}

#[test]
fn part_ii_a_term_without_the_fermion_legs_is_refused() {
    // `1 + (-1)`: no spinor label at all in its two terms; the value is the clean one
    let (q, d) = on_bqq("part (ii)", "F3Plant", &|q: &Bqq| format!("{}+1+(-1)", q.old));
    let t = q.terms + 1;
    let k = q.a.min(q.b);
    refused(
        "part (ii)",
        &q.fx,
        &d,
        CHAIN,
        &[
            at("ii", &q, "F3Plant", t),
            format!(": a fermion leg's label missing: idx(1,{k}) (leg {k}, {}, pdg_code ", q.particles[k - 1]),
            if k == q.b { ", an unbarred fermion)" } else { ", a barred fermion)" }.to_owned(),
        ],
    );
}

#[test]
fn part_iii_a_reversed_open_chain_is_refused() {
    // Identity(b, a) = Identity(a, b) as numbers in every basis; the chain runs from the fermion leg to the barred one
    let (q, d) = on_bqq("part (iii)", "F3Plant", &|q: &Bqq| {
        format!("{}+Identity(idx(1,{b}),idx(1,{a}))+(-1)*Identity(idx(1,{a}),idx(1,{b}))", q.old, a = q.a, b = q.b)
    });
    let t = q.terms + 1;
    refused(
        "part (iii)",
        &q.fx,
        &d,
        CHAIN,
        &[
            at("iii", &q, "F3Plant", t),
            format!(": an open chain from idx(1,{b}) (row; leg {b}, {}", q.particles[q.b - 1], b = q.b),
            format!(" to idx(1,{a}) (column; leg {a}, {}", q.particles[q.a - 1], a = q.a),
        ],
    );
}

// ---- every input that panicked at `rules_min/explicit.rs:150` is refused by name ----

#[test]
fn o4a_a_legs_label_used_twice_is_refused_by_name() {
    let (q, d) = on_bqq("O4a", "I21Plant", &|q: &Bqq| {
        format!("{}+Identity(idx(1,{a}),dummy(81))*Identity(dummy(81),idx(1,{a}))", q.old, a = q.a)
    });
    let t = q.terms + 1;
    refused(
        "O4a",
        &q.fx,
        &d,
        CHAIN,
        &[at("ii", &q, "I21Plant", t), format!(": a leg label used 2 times in spinor position: idx(1,{})", q.a)],
    );
}

#[test]
fn o4b_a_spinor_dummy_used_once_is_refused_by_name() {
    let (q, d) = on_bqq("O4b", "I21Plant", &|q: &Bqq| format!("{}+Identity(idx(1,{a}),dummy(82))", q.old, a = q.a));
    let t = q.terms + 1;
    refused("O4b", &q.fx, &d, CHAIN, &[at("i", &q, "I21Plant", t), ": a dummy used once: dummy(82) (as a column)".to_owned()]);
}

#[test]
fn a_dummy_used_once_on_a_chain_with_a_leg_is_refused_by_name() {
    let (q, d) = on_bqq("I24 L1 (a)", "F3Plant", &|q: &Bqq| format!("{}+Gamma(idx(1,{v}),idx(1,{a}),dummy(1))", q.old, v = q.v, a = q.a));
    let t = q.terms + 1;
    refused("I24 L1 (a)", &q.fx, &d, CHAIN, &[at("i", &q, "F3Plant", t), ": a dummy used once: dummy(1) (as a column)".to_owned()]);
}

#[test]
fn a_dummy_used_three_times_is_refused_by_name() {
    let (q, d) = on_bqq("I24 L1 (b)", "F3Plant", &|q: &Bqq| {
        format!(
            "{}+Identity(idx(1,{a}),dummy(1))*Identity(dummy(1),idx(1,{b}))*Identity(dummy(1),dummy(2))",
            q.old,
            a = q.a,
            b = q.b
        )
    });
    let t = q.terms + 1;
    refused(
        "I24 L1 (b)",
        &q.fx,
        &d,
        CHAIN,
        &[at("i", &q, "F3Plant", t), ": a dummy used 3 times: dummy(1) (2 as a row, 1 as a column)".to_owned()],
    );
}

#[test]
fn a_legs_label_used_twice_is_refused_by_name() {
    let (q, d) = on_bqq("I24 L1 (c)", "F3Plant", &|q: &Bqq| {
        format!("{}+Gamma(dummy(2),idx(1,{a}),dummy(1))*Gamma(dummy(2),dummy(1),idx(1,{a}))", q.old, a = q.a)
    });
    let t = q.terms + 1;
    refused(
        "I24 L1 (c)",
        &q.fx,
        &d,
        CHAIN,
        &[at("ii", &q, "F3Plant", t), format!(": a leg label used 2 times in spinor position: idx(1,{})", q.a)],
    );
}

// ---- the decision of `spinor_cycles` pinned ----

#[test]
fn low2_a_pure_gamma_trace_is_refused_by_name() {
    // 2 tr(g^m g_m) - 3 tr(ghat^m ghat_m) - 32 - 8 nhat = 2 D s - 3 (D - 4) s - 32 - 8 (D - 4): zero at D = 4, 6, 8 with
    // the printed s = 2^(D/2) (16 - 0 - 32 + 16 ... each 0), so the rule's structure 1 keeps its printed value there
    let f1 = "Gamma(dummy(1),dummy(3),dummy(4))*Gamma(dummy(1),dummy(4),dummy(3))";
    let f2 = "Gamma(Hat(dummy(5)),dummy(6),dummy(7))*Gamma(Hat(dummy(5)),dummy(7),dummy(6))";
    let plant = format!("1+2*{f1}+(-3)*{f2}+(-32)+(-8)*{}", n_hat(9));
    let (fx, rule) = quartic();
    let mut d = fx.doc.clone();
    put_structure(&mut d, &rule, 0, "F3Plant", &plant);
    println!("LOW-2: {plant}");
    refused(
        "LOW-2 pure Gamma trace",
        &fx,
        &d,
        CYCLE,
        &[
            format!("{CYCLE}: rule {rule} (DeltaS1), Lorentz structure F3Plant, term 2 "),
            ": a closed spinor cycle through Gamma(dummy(1),dummy(3),dummy(4)) * Gamma(dummy(1),dummy(4),dummy(3)) (2 closed spinor cycle(s) in the structure".to_owned(),
        ],
    );
}

#[test]
fn low3_cycles_reusing_the_dummies_of_open_chains_in_other_terms_are_refused_by_name() {
    // Q(s) M with Q(s) = s^3 - 28 s^2 + 224 s - 512 = (s - 4)(s - 8)(s - 16) (zero at D = 4, 6, 8, printed) and M an open
    // chain Identity * ProjM from the barred leg to the fermion leg; every cycle reuses the dummy of the open chain of
    // ANOTHER term (10, 20, 30, 40), so that the terms joined into one product (M_WHOLE) leave no closed cycle
    let (q, d) = on_bqq("LOW-3", "F3Plant", &|q: &Bqq| {
        let m = |x: usize| format!("Identity(idx(1,{a}),dummy({x}))*ProjM(dummy({x}),idx(1,{b}))", a = q.a, b = q.b);
        format!(
            "{}+{}*{}*{}*{}+(-28)*{}*{}*{}+224*{}*{}+(-512)*{}",
            q.old,
            s(20, 21),
            s(30, 22),
            s(40, 23),
            m(10),
            s(10, 24),
            s(30, 25),
            m(20),
            s(10, 26),
            m(30),
            m(40)
        )
    });
    let t = q.terms + 1;
    refused(
        "LOW-3",
        &q.fx,
        &d,
        CYCLE,
        &[
            format!("{CYCLE}: rule {} (DeltaS1), Lorentz structure F3Plant, term {t} ", q.rule),
            ": a closed spinor cycle through Identity(dummy(20),dummy(21)) * Identity(dummy(21),dummy(20)) (6 closed spinor cycle(s) in the structure".to_owned(),
        ],
    );
}

// ---- the second representation (its relations and non-symmetry), the plants R and C
// refused by name, and the net: run with the check of the roles switched off (mutant NET), the comparison refuses
// O4c, O4c', W, O4d and plant C by its own name in the second representation ALONE (the Dirac representation admits
// them: the raw run), and plant R in the second representation (the Dirac one too, printed) ----

/// A spinor matrix as rows.
type M = Vec<Vec<u64>>;

#[test]
fn item8_the_second_representation_keeps_the_clifford_relations_and_is_not_symmetric() {
    use feynkit_renorm::{
        exact::{FieldArray, PrimeField},
        fingerprint::{Representation, SpinorBasis},
    };
    for d in [4usize, 6, 8, 10, 14] {
        let dirac = Representation::new(PrimeField::standard(), d).unwrap();
        let skew = dirac.with_basis(SpinorBasis::Skew);
        assert_eq!((dirac.basis(), skew.basis()), (SpinorBasis::Dirac, SpinorBasis::Skew));
        let f = skew.field().clone();
        let s = skew.spinor_dim();
        let of = |a: &FieldArray| -> M { (0..s).map(|x| (0..s).map(|y| a.get(&[x, y])).collect()).collect() };
        let gamma = |r: &Representation, mu: usize| -> M { (0..s).map(|x| (0..s).map(|y| r.gamma().get(&[mu, x, y])).collect()).collect() };
        let mul = |x: &M, y: &M| -> M {
            (0..s).map(|a| (0..s).map(|b| (0..s).fold(0, |acc, k| f.add(acc, f.mul(x[a][k], y[k][b])))).collect()).collect()
        };
        let lin = |x: &M, cx: u64, y: &M, cy: u64| -> M {
            (0..s).map(|a| (0..s).map(|b| f.add(f.mul(cx, x[a][b]), f.mul(cy, y[a][b]))).collect()).collect()
        };
        let unit: M = (0..s).map(|a| (0..s).map(|b| u64::from(a == b)).collect()).collect();
        let zero: M = vec![vec![0; s]; s];
        let scaled = |c: u64, x: &M| lin(x, c, &zero, 0);
        let transposed = |x: &M| -> M { (0..s).map(|a| (0..s).map(|b| x[b][a]).collect()).collect() };
        let minus = f.neg(1);
        let metric = skew.metric().to_vec();
        let g: Vec<M> = (0..d).map(|mu| gamma(&skew, mu)).collect();
        let g5 = of(skew.gamma5());
        let (pl, pr) = (of(skew.projectors().0), of(skew.projectors().1));
        // {gamma^mu, gamma^nu} = 2 g^{mu nu}
        for mu in 0..d {
            for nu in 0..d {
                let anti = lin(&mul(&g[mu], &g[nu]), 1, &mul(&g[nu], &g[mu]), 1);
                let want = if mu == nu { scaled(f.mul(2, metric[mu]), &unit) } else { zero.clone() };
                assert_eq!(anti, want, "D = {d}: {{gamma^{mu}, gamma^{nu}}}");
            }
        }
        // gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3, gamma5^2 = 1, {gammabar, gamma5} = 0, [gammahat, gamma5] = 0
        let g0123 = mul(&mul(&mul(&g[0], &g[1]), &g[2]), &g[3]);
        assert_eq!(g5, scaled(skew.i(), &g0123), "D = {d}: gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3");
        assert_eq!(mul(&g5, &g5), unit, "D = {d}: gamma5^2");
        for (mu, gm) in g.iter().enumerate() {
            let sign = if mu < 4 { 1 } else { minus };
            assert_eq!(lin(&mul(gm, &g5), 1, &mul(&g5, gm), sign), zero, "D = {d}: gamma^{mu} and gamma5");
        }
        // the projectors from the new gamma5
        let half = f.inv(2).unwrap();
        assert_eq!(pl, lin(&unit, half, &g5, f.neg(half)), "D = {d}: PL");
        assert_eq!(pr, lin(&unit, half, &g5, half), "D = {d}: PR");
        assert_eq!((mul(&pl, &pl), mul(&pr, &pr), mul(&pl, &pr)), (pl.clone(), pr.clone(), zero.clone()), "D = {d}");
        // the similarity: gamma_skew S = S gamma_dirac, S = 1 + N (traces kept)
        let sm: M = (0..s).map(|a| (0..s).map(|b| u64::from(b == a || b == a + 1)).collect()).collect();
        for (mu, gm) in g.iter().enumerate() {
            assert_eq!(mul(gm, &sm), mul(&sm, &gamma(&dirac, mu)), "D = {d}: S gamma^{mu} S^-1");
        }
        assert_eq!(mul(&g5, &sm), mul(&sm, &of(dirac.gamma5())), "D = {d}: S gamma5 S^-1");
        let tr = |x: &M| (0..s).fold(0, |acc, a| f.add(acc, x[a][a]));
        assert_eq!((tr(&g5), tr(&unit), tr(&mul(&g[0], &g[0]))), (0, s as u64 % f.p(), s as u64 % f.p()), "D = {d}");
        // not symmetric here; symmetric in the Dirac representation
        for (name, x, y) in [
            ("Gamma5", &g5, of(dirac.gamma5())),
            ("ProjM", &pl, of(dirac.projectors().0)),
            ("ProjP", &pr, of(dirac.projectors().1)),
        ] {
            assert_ne!(*x, transposed(x), "D = {d}: {name} symmetric in the second representation");
            assert_eq!(y, transposed(&y), "D = {d}: {name} not symmetric in the Dirac representation");
        }
        // the hatted row-to-row contraction: sum_mu g_mu gammahat^mu^T gammahat^mu vanishes in the Dirac
        // representation, not in the second
        if d > 4 {
            let hat_sum = |r: &Representation| -> M {
                (4..d).fold(zero.clone(), |acc, mu| {
                    let gm = gamma(r, mu);
                    lin(&acc, 1, &mul(&transposed(&gm), &gm), metric[mu])
                })
            };
            assert_eq!(hat_sum(&dirac), zero, "D = {d}: the Dirac representation's hatted row-row sum");
            assert_ne!(hat_sum(&skew), zero, "D = {d}: the second representation's hatted row-row sum");
        }
        println!("D = {d}: the second representation (spinor dimension {s}): Clifford relations, gamma5, projectors and traces kept; Gamma5, ProjM, ProjP not symmetric; the hatted row-row sum non-zero");
    }
}

/// The plants R and C (census 4, `plant.py`): in every term of every column of every rule of the `B Q Qbar`
/// fixture, the FIRST (R: a row-to-row contraction, or a flipped one-factor chain) or the LAST (C: a
/// column-to-column contraction) spinor factor with its row and column exchanged.
fn swap_end(text: &str, last: bool) -> String {
    let heads = ["Gamma(", "Identity(", "ProjM(", "ProjP(", "Gamma5("];
    split_top(text, '+')
        .iter()
        .map(|t| {
            let mut fs: Vec<String> = split_top(t.trim(), '*').iter().map(|f| f.trim().to_owned()).collect();
            let spinor: Vec<usize> = (0..fs.len()).filter(|i| heads.iter().any(|h| fs[*i].starts_with(h))).collect();
            let pick = if last { spinor.last() } else { spinor.first() };
            if let Some(&i) = pick {
                let open = fs[i].find('(').unwrap();
                let (h, inner) = (fs[i][..=open].to_owned(), fs[i][open + 1..fs[i].len() - 1].to_owned());
                let mut a: Vec<String> = split_top(&inner, ',').iter().map(|x| x.trim().to_owned()).collect();
                let n = a.len();
                a.swap(n - 2, n - 1);
                fs[i] = format!("{h}{})", a.join(","));
            }
            fs.join("*")
        })
        .collect::<Vec<_>>()
        .join("+")
}

fn plant_rc(last: bool) -> (Fixture, Value, String) {
    let fx = bqq();
    let mut d = fx.doc.clone();
    let tag = if last { "C" } else { "R" };
    let mut first = String::new();
    for rule in fx.rules.clone() {
        let cols: Vec<String> =
            vertex(&mut d, &rule)["lorentz_structures"].as_array().unwrap().iter().map(|l| l.as_str().unwrap().to_owned()).collect();
        for (j, ln) in cols.iter().enumerate() {
            let old = structure(&d, ln);
            let new = swap_end(&old, last);
            println!("plant {tag}: {rule} column {j}: {old:?}\n  -> {new:?}");
            let name = format!("F3{tag}_{rule}_{j}");
            if first.is_empty() && new != old {
                first = format!("{rule} (DeltaS1), Lorentz structure {name}, term 1 ");
            }
            put_structure(&mut d, &rule, j, &name, &new);
        }
    }
    (fx, d, first)
}

#[test]
fn item8_the_plants_r_and_c_are_refused_by_name() {
    // B Q Qbar's chain Gamma(Bar(idx(1,1)),idx(1,3),dummy(1))*ProjM(dummy(1),idx(1,2)): R makes dummy(1) a row twice,
    // C a column twice
    let (fx, d, at) = plant_rc(false);
    refused("plant R (first factor swapped)", &fx, &d, CHAIN, &[format!("{CHAIN}: (i) rule {at}"), ": a dummy used twice as a row: dummy(1)".to_owned()]);
    let (fx, d, at) = plant_rc(true);
    refused("plant C (last factor swapped)", &fx, &d, CHAIN, &[format!("{CHAIN}: (i) rule {at}"), ": a dummy used twice as a column: dummy(1)".to_owned()]);
}

