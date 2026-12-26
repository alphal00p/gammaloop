//! The order-3 a2 composition: the `N_g` writer at loop order 2, on real elements of the ORDER-2 flavoured basis of
//! `sm_ng` (sampled at the order-2 step's minimum), written by `flavour_rows::write_loops` in the DIRECT mode from a
//! store whose provenance states the composition order 3 (its maximal loop order 3 - 1 = 2):
//!
//! - `DeltaS2` on `B B`: an element with TWO traces at `N_g^0` and `N_g^1` (one coupling monomial for both powers:
//!   one row whose coupling is `(c)+(c)*N_g`), the trace `Tr(y_u y_u^dag)` at `N_g^1`, the word `1` at `N_g^2`: the
//!   merge per (operator, legs, coupling-order class) writes one rule per class (`YUK` 4, 2, none), each of loop
//!   order 2;
//! - `DeltaS2` on `G G G G`: the two elements of the word `1` of the loop-order-1 sibling
//!   (`ng_rules_admission_plants.rs::merged_rows_of_different_pivots_are_reduced_jointly`), `b3` at `N_g^0` and `b8` at
//!   `N_g^1`, each with its first `N_g`-free coupling monomial ([`pair`]). In `sm_ng(2)` the writer gives the two
//!   pieces DIFFERENT coupling-order classes for every coefficient (`b3 N_g^0`: `YUK` 2, `b8 N_g^1`: `YUK` 4; the
//!   coefficients carry no Yukawa; the candidates K = 12 each, no class shared; merging them would break the order
//!   counting). So, option (a): the writer's merge per class writes TWO rules `DeltaS<l>_G_G_G_G_1` and `_2` at loop
//!   orders 1 and 2 ([`assert_per_class`]), each of ONE class, the class of its piece written alone, each admitted at
//!   its piece's own exact rank (its rows those of the piece written alone, the same at loop orders 1 and 2); every
//!   class is printed. The joint reduction of the Jacobi-dependent rows of the two pivots MERGED into one rule is the
//!   loop-order-1 sibling's, on `sm_ng(1)`, where the writer puts the pair in one rule
//!   (`ng_rules_admission_plants.rs`);
//! - `a2` (breaking, ghost number 1) on `gh_B Qbar Q`: `[y_u y_u^dag]` at `N_g^0` and `[1]` at `N_g^1` (the tagged
//!   fixture's `hatDelta1` words, with loop-order-2 coupling monomials): its rules and window written, of loop order 2;
//! - ROUND TRIP BY VALUE at `N_g = 1`: `n_g_at_one_within` (scope 2) against the one-family model written independently
//!   from the image of the same entries (flavour split; every letter its one-family scalar; `N_g -> 1`; the one-family
//!   writer), with no failure; a sign planted on the two-trace piece at `N_g^0` is refused, naming its group;
//! - the maximal loop order: 1 and 3 refused `ng_rules_loop_order` (the vertex entry `DeltaS2` above 1 refused, never
//!   skipped; 3 is not the composition's 3 - 1); the tagged mode refuses a store without `deltaS<l>`.
//!
//! Every expectation is the exact one of loop order 1: nothing is relaxed at loop order 2.

mod ng_fits_support;

use std::io::Read;

use feynkit_renorm::{
    bases::{AllOrderBasis, all_order_basis_on},
    classes::canonical,
    flavour::Structure,
    flavour_split::flavour_split,
    functional::{Density, LocalFunctional, parameter},
    matching::OrderContext,
    multiplet_check::{n_g_at_one_within, ng_n1_yukawas},
    params::GaussianRational,
    spec::Model,
    store::{OrderStore, Role, StoreEntry, json::Json},
    writer::{
        WriterOptions,
        flavour_rows::{LOOP_ORDER, LoopsMode, WrittenRules, one_family_density, write_loops, write_loops_upto},
        generations,
        index_rules::{RowForm, finish, layout_options},
        insertion_model,
    },
};
use ng_fits_support::*;
use serde_json::{Value, json};
use symbolica::atom::Atom;

fn gz(name: &str) -> String {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet")
            .join(name),
    )
    .expect("fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    text
}

fn val(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(Some(1), false)).unwrap()
}

fn t2(one: &Model) -> OrderStore {
    OrderStore::from_json(one, &gz("sm_one_family_store_T2_verified.json.gz")).expect("the store")
}

/// The loop-order-0 `N_g` document (the one-family T2 store's `S0`, `Delta1`, written with `N_g`).
fn base(one: &Model) -> Value {
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    let w = generations::write(one, &t2(one), &layout_options(one, "multiplet").unwrap(), Some(0))
        .expect("the N_g model");
    val(&w.document)
}

/// The basis of `order` of ghost number `ghost` on one class (fields in any order).
fn basis(ng: &Model, ghost: i32, order: u32, fields: &[&str]) -> AllOrderBasis {
    let cls = canonical(ng, &class(fields));
    all_order_basis_on(ng, ghost, order, Some(std::slice::from_ref(&cls)))
        .unwrap_or_else(|e| panic!("{fields:?}: {e}"))
}

fn listing(b: &AllOrderBasis) -> Vec<String> {
    b.elements
        .iter()
        .map(|e| format!("{} {}", e.name, e.flavour.as_ref().map_or("-".to_owned(), ToString::to_string)))
        .collect()
}

/// The functional of the first element of `b` whose flavour structure `pick` accepts.
fn element(b: &AllOrderBasis, what: &str, pick: impl Fn(Option<&Structure>) -> bool) -> LocalFunctional {
    let e = b
        .elements
        .iter()
        .find(|e| pick(e.flavour.as_ref()))
        .unwrap_or_else(|| panic!("no element {what}; elements: {:?}", listing(b)));
    e.functional.clone()
}

/// The functional of the element of `b` whose flavour structure prints `word`.
fn word_element(b: &AllOrderBasis, word: &str) -> LocalFunctional {
    element(b, word, |s| s.is_some_and(|s| s.to_string() == word))
}

/// The functional of the element `name` of `b`.
fn named(b: &AllOrderBasis, name: &str) -> LocalFunctional {
    let e = b
        .elements
        .iter()
        .find(|e| e.name == name)
        .unwrap_or_else(|| panic!("no element {name}; elements: {:?}", listing(b)));
    e.functional.clone()
}

/// The first support monomial of `f` in `ctx` WITHOUT `N_g`, times `N_g^power`: one coupling monomial for every
/// power, so that the pieces of one element at different powers share their coupling-order class (one row, its
/// couplings `sum_k c_k N_g^k`).
fn at_power(ctx: &OrderContext, f: &LocalFunctional, power: i64) -> Atom {
    let (m, _) = ctx.space.multiplicity_axis().unwrap();
    let mut e = ctx
        .support(f)
        .unwrap()
        .into_iter()
        .find(|e| e[m] == 0)
        .expect("a monomial without N_g");
    e[m] = power;
    ctx.space.expression(&[(e, GaussianRational::real(1.into()))].into())
}

/// `f` ALONE as the entry `DeltaS<l>` (ct_finite), written at loop order `l` by the `N_g` writer: 1 by
/// `write_loops_upto` from a store of order 2, 2 in the DIRECT mode from the composition of order 3 ([`ng_store`]).
fn written_alone(one: &Model, ng: &Model, o: &WriterOptions, b: &Value, l: u32, f: LocalFunctional) -> WrittenRules {
    let w = match l {
        1 => {
            let mut s = OrderStore::for_model(ng, 2).unwrap();
            s.add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "U12: one piece").unwrap())
                .unwrap();
            write_loops_upto(one, ng, &s, o, b, 1)
        }
        2 => write_loops(one, ng, &ng_store(ng, &[("DeltaS2", Role::CtFinite, f)]), LoopsMode::Direct, 2, o, b),
        _ => panic!("loop order {l}: not U12's"),
    };
    w.unwrap_or_else(|e| panic!("loop order {l}: {e}"))
}

/// One piece of the `G G G G` pair: the element times its first `N_g`-free coupling monomial times `N_g^power`
/// ([`at_power`]), with what the WRITER gives it written ALONE ([`written_alone`]): its one rule's one coupling-order
/// class and its rows in the index-model block (the piece's own exact rank).
struct Piece {
    f: LocalFunctional,
    class: Value,
    rows: usize,
}

fn piece_alone(
    one: &Model,
    ng: &Model,
    (o, b): (&WriterOptions, &Value),
    l: u32,
    (name, f, power): (&str, &LocalFunctional, i64),
) -> Piece {
    let c = at_power(&context(ng, l), f, power);
    let p = scale(ng, f, &c);
    let w = written_alone(one, ng, o, b, l, p.clone());
    assert_eq!(w.rules.len(), 1, "{name} alone at loop order {l}: one rule: {:?}", w.rules);
    let (n, class) = (&w.rules[0], classes_of(&w.document, &w.rules[0]));
    let rows = block_rows(&w.document, n);
    println!("G G G G at loop order {l}: {name} {c} alone: {n}, classes {class:?}, rows {rows}");
    assert_eq!(class.len(), 1, "{name} alone at loop order {l}: one class: {class:?}");
    assert!(rows >= 1, "{name} alone at loop order {l}: its rows");
    Piece { f: p, class: class[0].clone(), rows }
}

/// The `G G G G` pair at loop order `l`: `b3` at `N_g^0` and `b8` at `N_g^1` ([`piece_alone`]). In `sm_ng(2)` the
/// writer gives the two pieces DIFFERENT coupling-order classes for every coefficient (`YUK` 2 and 4; merging them
/// would break the order counting): asserted here.
fn pair(one: &Model, ng: &Model, ob: (&WriterOptions, &Value), l: u32, (b3, b8): (&LocalFunctional, &LocalFunctional)) -> [Piece; 2] {
    let p = [piece_alone(one, ng, ob, l, ("b3", b3, 0)), piece_alone(one, ng, ob, l, ("b8", b8, 1))];
    assert_ne!(p[0].class, p[1].class, "loop order {l}: the two pivots' coupling-order classes");
    p
}

/// THE WRITER'S MERGE PER CLASS on the pair: on `G G G G` exactly the rules `<stem>_1` and `<stem>_2`, of loop order
/// `l`, each of ONE class, the class of one piece written alone, each piece's once, and each rule admitted at its
/// piece's own exact rank (its rows those of the piece written alone).
fn assert_per_class(doc: &Value, g4: &[String], stem: &str, l: u32, pieces: &[Piece; 2]) {
    let names = [format!("{stem}_1"), format!("{stem}_2")];
    assert_eq!(g4, names.as_slice(), "the rules on G G G G at loop order {l}: one per class");
    let mut seen = [false; 2];
    for n in &names {
        let (c, rows) = (classes_of(doc, n), block_rows(doc, n));
        println!("G G G G at loop order {l}: {n}: classes {c:?}, rows {rows}");
        assert_eq!(c.len(), 1, "{n}: one coupling-order class");
        let k = pieces.iter().position(|p| p.class == c[0]).unwrap_or_else(|| panic!("{n}: {} is no piece's class", c[0]));
        assert!(!seen[k], "{n}: the class of a piece already met");
        seen[k] = true;
        assert_eq!(rows, pieces[k].rows, "{n}: admitted at its piece's own exact rank");
        assert_eq!(rule(doc, n)["loop_order"], l, "{n}");
    }
}

/// A loop-order-2 entry: name, role, coefficient.
type Entry2 = (&'static str, Role, LocalFunctional);

/// The loop-order-2 entries of the module documentation: `DeltaS2` (ct_finite) and `a2` (breaking, ghost number 1:
/// the elements `[y_u y_u^dag]` at `N_g^0` and `[1]` at `N_g^1` on `gh_B Qbar Q`, the tagged fixture's
/// `hatDelta1` words, with loop-order-2 coupling monomials); `sign` on the two-trace piece of `DeltaS2` at `N_g^0`.
/// Also the two pieces of the `G G G G` pair ([`pair`]).
fn entries(one: &Model, ng: &Model, o: &WriterOptions, b: &Value) -> (Vec<Entry2>, Vec<Entry2>, [Piece; 2]) {
    let ctx = context(ng, 2);
    let bb = basis(ng, 0, 2, &["B", "B"]);
    println!("B B at order 2: {:?}", listing(&bb));
    let two = element(&bb, "with two traces", |s| s.is_some_and(|s| s.chains.is_empty() && s.traces.len() == 2));
    let one_trace = word_element(&bb, "Tr(y_u y_u^dag)");
    let plain = element(&bb, "of the word 1", |s| s.is_none_or(|s| s.degree() == 0));
    let gggg = basis(ng, 0, 1, &["G", "G", "G", "G"]);
    let (b3, b8) = (named(&gggg, "G_G_G_G_b3"), named(&gggg, "G_G_G_G_b8"));
    // the pair: b3 at N_g^0 and b8 at N_g^1, of two coupling-order classes
    let g4 = pair(one, ng, (o, b), 2, (&b3, &b8));
    let rest = sum(&[
        &scale(ng, &two, &at_power(&ctx, &two, 1)),
        &scale(ng, &one_trace, &at_power(&ctx, &one_trace, 1)),
        &scale(ng, &plain, &at_power(&ctx, &plain, 2)),
        &g4[0].f,
        &g4[1].f,
    ]);
    let piece = |sign: i64| scale(ng, &two, &(at_power(&ctx, &two, 0) * Atom::num(sign)));
    let gh = basis(ng, 1, 1, &["gh_B", "Qbar", "Q"]);
    let (uu, unit) = (word_element(&gh, "[y_u y_u^dag]_(0,0)"), word_element(&gh, "[1]_(0,0)"));
    let a2 = sum(&[&scale(ng, &uu, &at_power(&ctx, &uu, 0)), &scale(ng, &unit, &at_power(&ctx, &unit, 1))]);
    let with = |sign: i64| -> Vec<Entry2> {
        vec![
            ("DeltaS2", Role::CtFinite, sum(&[&piece(sign), &rest])),
            ("a2", Role::Breaking, a2.clone()),
        ]
    };
    (with(1), with(-1), g4)
}

/// The store of the composition of order 3 (target 3) holding `entries` at loop order 2: its provenance states the
/// order, so the DIRECT mode's maximal loop order is 3 - 1 = 2.
fn ng_store(ng: &Model, entries: &[Entry2]) -> OrderStore {
    let mut s = OrderStore::for_model(ng, 3).unwrap();
    s.set_provenance(json!({"producer": "direct_closing::composition", "order": 3, "target": 3}));
    for (name, role, f) in entries {
        s.add(StoreEntry::new(name, 2, *role, [((0, 0), f.clone())], "U12: loop order 2").unwrap())
            .unwrap();
    }
    s
}

/// The map of an `sm_ng` functional, built here: per flavour factor, the flavour-free piece on one family times the
/// product of the one-family scalars of its letters (`N_g -> 1`).
fn d20(one: &Model, ng: &Model, f: &LocalFunctional) -> LocalFunctional {
    let split = flavour_split(ng, f.density()).unwrap();
    let mut out = Density::zero();
    for (factor, d) in split.pieces() {
        let mut c = Atom::num(1);
        for l in factor.letters() {
            c *= Atom::var(parameter(one, &l.name).unwrap());
        }
        let d1 = one_family_density(one, ng, d).unwrap();
        out = &out + &d1.scale(one.fields(), &c).unwrap();
    }
    LocalFunctional::integrate(out).unwrap()
}

/// The one-family model written from T2's tree entries and the image of every entry of `entries` (loop order 2),
/// by the one-family writer: the reference of `ng-check` at `N_g = 1`, independent of the `N_g` writer.
fn one_family_doc(one: &Model, ng: &Model, entries: &[Entry2]) -> Value {
    let t = t2(one);
    let mut s = OrderStore::for_model(one, 3).unwrap();
    for n in ["S0", "Delta1"] {
        s.add(t.entry(n).unwrap().clone()).unwrap();
    }
    for (name, role, f) in entries {
        let image = d20(one, ng, f);
        s.add(StoreEntry::new(name, 2, *role, [((0, 0), image)], "U12: the image").unwrap())
            .unwrap();
    }
    let o = layout_options(one, "multiplet").unwrap();
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    let w = insertion_model(one, &s, &o).unwrap();
    val(&finish(one, &w.document, w.index.as_ref().unwrap(), RowForm::ExactRank).unwrap().document)
}

fn rule<'a>(doc: &'a Value, name: &str) -> &'a Value {
    doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["name"] == name)
        .unwrap_or_else(|| panic!("no rule {name}"))
}

fn coupling<'a>(doc: &'a Value, name: &str) -> &'a Value {
    doc["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["name"] == name)
        .unwrap_or_else(|| panic!("no coupling {name}"))
}

/// The expressions of every cell of a rule.
fn expressions(doc: &Value, r: &Value) -> Vec<String> {
    r["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .flat_map(|row| row.as_array().into_iter().flatten())
        .filter_map(Value::as_str)
        .map(|c| coupling(doc, c)["expression"].as_str().unwrap().to_owned())
        .collect()
}

/// The power of `YUK` in the coupling orders of a rule (its first cell's; 0 without it).
fn yuk(doc: &Value, r: &Value) -> i64 {
    let first = r["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .flat_map(|row| row.as_array().into_iter().flatten())
        .find_map(Value::as_str)
        .expect("a coupling");
    coupling(doc, first)["orders"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|p| p[0] == "YUK")
        .filter_map(|p| p[1].as_i64())
        .sum()
}

/// The coupling-order classes of a rule: the `orders` of its cells' couplings, each once, in the order of the cells.
fn classes_of(doc: &Value, name: &str) -> Vec<Value> {
    let mut out: Vec<Value> = Vec::new();
    let cells = rule(doc, name)["couplings"].as_array().unwrap().iter().flat_map(|row| row.as_array().into_iter().flatten());
    for c in cells.filter_map(Value::as_str) {
        let o = coupling(doc, c)["orders"].clone();
        if !out.contains(&o) {
            out.push(o);
        }
    }
    out
}

/// The rows of a rule in the written index-model block (0 without an entry).
fn block_rows(doc: &Value, name: &str) -> usize {
    doc["extensions"]["hepkit_renorm"]["index_model"]["rules"][name]["rows"]
        .as_array()
        .map_or(0, Vec::len)
}

#[test]
fn the_rules_of_loop_order_two_round_trip_by_value_at_one_generation() {
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = sm_ng(2);
    let o = layout_options(&one, "multiplet").unwrap();
    let b = base(&one);
    let (clean, planted, pieces) = entries(&one, &ng, &o, &b);
    let s = ng_store(&ng, &clean);
    let w = write_loops(&one, &ng, &s, LoopsMode::Direct, 2, &o, &b).unwrap_or_else(|e| panic!("{e}"));
    println!("factors {:?}\nrules {:?}", w.factors, w.rules);
    let doc = &w.document;
    // every rule written is of loop order 2, its operator DeltaS2 or a2; both operators of loop order 2, their
    // windows declared from the unsplit entries
    assert!(!w.rules.is_empty());
    for n in &w.rules {
        let r = rule(doc, n);
        assert_eq!(r["loop_order"], 2, "{n}");
        assert!(r["operator"] == "DeltaS2" || r["operator"] == "a2", "{n}: {}", r["operator"]);
    }
    for name in ["DeltaS2", "a2"] {
        let op = doc["operators"]
            .as_array()
            .unwrap()
            .iter()
            .find(|x| x["name"] == name)
            .unwrap_or_else(|| panic!("the operator {name}"));
        assert_eq!(op["loop_order"], 2, "{name}");
        assert_eq!(doc["extensions"]["hepkit_renorm"]["operators"][name]["laurent_powers"], json!([0]), "{name}");
    }
    // [y_u y_u^dag] at N_g^0 and [1] at N_g^1, its N_g coupling written
    let a2: Vec<&String> = w.rules.iter().filter(|n| rule(doc, n)["operator"] == "a2").collect();
    assert!(!a2.is_empty(), "the rules of a2");
    assert!(
        a2.iter().any(|n| expressions(doc, rule(doc, n)).iter().any(|e| e.contains(")*N_g"))),
        "a2: no coupling with N_g: {a2:?}"
    );
    // the merge per (operator, legs, coupling-order class) on B B: one rule per class, YUK 4 (two traces), 2 (one
    // trace), none (the word 1)
    let bb: Vec<&Value> = w
        .rules
        .iter()
        .map(|n| rule(doc, n))
        .filter(|r| r["operator"] == "DeltaS2" && r["particles"] == json!(["B", "B"]))
        .collect();
    let mut classes: Vec<i64> = bb.iter().map(|r| yuk(doc, r)).collect();
    classes.sort_unstable();
    assert_eq!(classes, vec![0, 2, 4], "the order classes of DeltaS2 on B B");
    // the two traces at N_g^0 and N_g^1 with one coupling monomial: ONE row, its couplings (c)+(c)*N_g
    let two = bb.iter().find(|r| yuk(doc, r) == 4).unwrap();
    let two_name = two["name"].as_str().unwrap();
    assert_eq!(two["color_structures"].as_array().unwrap().len(), 1, "{two_name}: one word, one row");
    assert_eq!(block_rows(doc, two_name), 1, "{two_name}: the block entry of the flavour network");
    for e in expressions(doc, two) {
        assert!(e.starts_with("((") && e.contains(")*N_g"), "{two_name}: {e}");
    }
    // the word 1 at N_g^2 alone
    let plain = bb.iter().find(|r| yuk(doc, r) == 0).unwrap();
    for e in expressions(doc, plain) {
        assert!(e.contains(")*(N_g)^(2)"), "{}: {e}", plain["name"]);
    }
    // the two pivots on G G G G, of two coupling-order classes: one rule per class, each its piece's class and rank
    // alone (the test below compares the ranks with loop order 1)
    let g4: Vec<String> = w
        .rules
        .iter()
        .filter(|n| rule(doc, n)["particles"] == json!(["G", "G", "G", "G"]))
        .cloned()
        .collect();
    assert_per_class(doc, &g4, "DeltaS2_G_G_G_G", 2, &pieces);
    // the round trip by value at N_g = 1 against the independent one-family model
    let anchor = one_family_doc(&one, &ng, &clean);
    let r = n_g_at_one_within(doc, &anchor, &ng_n1_yukawas(), Some(2)).unwrap();
    println!("clean: groups {} values {} failures {:?}", r.groups, r.group_values, r.failures);
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert_eq!(r.scope, 2);
    assert!(r.groups >= 3 && r.group_values > 0, "DeltaS2 on B B and on G G G G, a2");
    // a sign on the two-trace piece at N_g^0: refused at N_g = 1, naming its group
    let p = write_loops(&one, &ng, &ng_store(&ng, &planted), LoopsMode::Direct, 2, &o, &b)
        .unwrap_or_else(|e| panic!("{e}"));
    let r = n_g_at_one_within(&p.document, &anchor, &ng_n1_yukawas(), Some(2)).unwrap();
    println!("planted: {:?}", r.failures);
    assert_eq!(r.failures.len(), 1, "{:?}", r.failures);
    assert!(
        r.failures[0].starts_with("group DeltaS2 [\"B\", \"B\"]") && r.failures[0].contains("differ by value"),
        "{:?}",
        r.failures
    );
    // the maximal loop order: the composition's 3 - 1 only; the entry above 1 refused, never skipped
    for max in [1, 3] {
        let e = write_loops(&one, &ng, &s, LoopsMode::Direct, max, &o, &b).unwrap_err();
        assert_eq!(e.name, LOOP_ORDER, "max {max}: {e}");
    }
    let e = write_loops_upto(&one, &ng, &s, &o, &b, 1).unwrap_err();
    assert_eq!(e.name, LOOP_ORDER, "{e}");
    assert!(e.detail.contains("DeltaS2 is a vertex entry of loop order 2"), "{e}");
    let e = write_loops(&one, &ng, &s, LoopsMode::Tagged, 2, &o, &b).unwrap_err();
    assert_eq!(e.name, LOOP_ORDER, "the tagged mode: no deltaS<l>: {e}");
}

/// The two pivots of the word `1` on `G G G G` (`b3` at `N_g^0`, `b8` at `N_g^1`, [`pair`]) written together at loop
/// orders 1 and 2 in `sm_ng(2)`: of two coupling-order classes, so the writer's merge per class writes TWO rules at
/// each ([`assert_per_class`]: each of its piece's class written alone, admitted at its piece's own exact rank), and
/// each piece's rank is the SAME at loop orders 1 and 2 (the reduction reads the rows, not the loop order); the
/// loop-order-2 rules equal by value at `N_g = 1` to the one-family model of the same coefficient. The joint reduction
/// of the Jacobi-dependent rows of the two pivots MERGED into one rule is the loop-order-1 sibling's, on `sm_ng(1)`
/// (`ng_rules_admission_plants.rs::merged_rows_of_different_pivots_are_reduced_jointly`).
#[test]
fn the_pivots_of_two_classes_are_written_per_class_at_loop_order_two_as_at_one() {
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = sm_ng(2);
    let o = layout_options(&one, "multiplet").unwrap();
    let b = base(&one);
    let gggg = basis(&ng, 0, 1, &["G", "G", "G", "G"]);
    let (b3, b8) = (named(&gggg, "G_G_G_G_b3"), named(&gggg, "G_G_G_G_b8"));
    // the pair at each loop order, each piece's class and rank written alone
    let (p1, p2) = (pair(&one, &ng, (&o, &b), 1, (&b3, &b8)), pair(&one, &ng, (&o, &b), 2, (&b3, &b8)));
    let mut s1 = OrderStore::for_model(&ng, 2).unwrap();
    s1.add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), sum(&[&p1[0].f, &p1[1].f]))], "U12: two pivots").unwrap())
        .unwrap();
    let w1 = write_loops_upto(&one, &ng, &s1, &o, &b, 1).unwrap_or_else(|e| panic!("loop order 1: {e}"));
    let f2: Vec<Entry2> = vec![("DeltaS2", Role::CtFinite, sum(&[&p2[0].f, &p2[1].f]))];
    let w2 = write_loops(&one, &ng, &ng_store(&ng, &f2), LoopsMode::Direct, 2, &o, &b)
        .unwrap_or_else(|e| panic!("loop order 2: {e}"));
    assert_per_class(&w1.document, &w1.rules, "DeltaS1_G_G_G_G", 1, &p1);
    assert_per_class(&w2.document, &w2.rules, "DeltaS2_G_G_G_G", 2, &p2);
    for (k, name) in ["b3", "b8"].into_iter().enumerate() {
        println!("{name}: rows at loop order 1 {}, at loop order 2 {}", p1[k].rows, p2[k].rows);
        assert_eq!(p2[k].rows, p1[k].rows, "{name}: the same rank at loop orders 1 and 2");
    }
    let anchor = one_family_doc(&one, &ng, &f2);
    let r = n_g_at_one_within(&w2.document, &anchor, &ng_n1_yukawas(), Some(2)).unwrap();
    println!("G G G G at loop order 2: groups {} values {} failures {:?}", r.groups, r.group_values, r.failures);
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert!(r.groups >= 1 && r.group_values > 0);
}
