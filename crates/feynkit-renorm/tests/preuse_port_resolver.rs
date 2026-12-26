//! The plan writer's port on the pre-use route is the consuming step's resolver, `classes::step_model(port,
//! order, None)` (`pre_use_route::plan_port`). This file compares, at the orders 1 to 3 and the ghost numbers 0 and
//! 1, everything the plan /3 and `dropped-classes` read of their PORT under the two resolvers: the sealed plans'
//! planning port (`Model::builtin("sm_one_family")`) and the step's resolver (`step_model("sm_ng", L, None)`):
//! - the class list, in its order and in each class's leg order (the step's `plan_rows` refuses any other);
//! - each class field's kind and ghost number (`plan3_classes`, `class_identity`);
//! - the structure route's derivation of every class (`native_enumeration::zero_by_structure`, embedded in a proof);
//! - the dropped candidates (`class_proofs::dropped_classes`), row by row (corrected after stage 1's gate): the
//!   candidate counts, the ordered and unique class identities, every field and decision; the ONE difference allowed
//!   is the one the gate evidenced (one family: `flavour_admissible` true and the computed all-zero full-Dirac count;
//!   the step's resolver: false and the count skipped, null), on exactly the evidenced set of classes.
//!
//! This file is test-only: no production code, resolver, port or plan changes with it.
//!
//! No graph is generated and no model FILE is read. The proofs' model-file parts (routes 1, 2 and 4 and the structure
//! route's model check) need a run model: that comparison is a separate check (the receipt). A difference is a
//! FAILURE that lists every difference: it is kept visible and goes to a decision before any use (the GO).

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use feynkit_renorm::class_proofs::{DropCase, DroppedClass, dropped_classes};
use feynkit_renorm::classes::{flavour_admissible, step_model, structure_counts};
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::group_plan::plan_classes;
use feynkit_renorm::native_enumeration::zero_by_structure;
use feynkit_renorm::spec::Model;
use serde_json::{Value, json};

const ORDERS: [u32; 3] = [1, 2, 3];
const GHOSTS: [i32; 2] = [0, 1];

/// The planning port of the sealed symbolic plans of orders 1 and 2.
fn one_family() -> Model {
    Model::builtin("sm_one_family").expect("the one-family port")
}

/// The consuming step's port at `order` (`feynkit-mu-ladder`'s order step, direct step and composition).
fn step_port(order: u32) -> Model {
    step_model("sm_ng", order, None).expect("the step's resolver").0
}

/// Every difference of two lists, named: the entries only on one side, else the order (or a repeated entry).
fn list_diff<T: Ord + std::fmt::Debug>(what: &str, a: &[T], b: &[T]) -> Option<String> {
    if a == b {
        return None;
    }
    let sa: BTreeSet<&T> = a.iter().collect();
    let sb: BTreeSet<&T> = b.iter().collect();
    let only_a: Vec<&&T> = sa.difference(&sb).collect();
    let only_b: Vec<&&T> = sb.difference(&sa).collect();
    if only_a.is_empty() && only_b.is_empty() {
        return Some(format!(
            "{what}: the same entries in another order or multiplicity ({} under the one-family port, {} under the \
             step's resolver)",
            a.len(),
            b.len()
        ));
    }
    Some(format!("{what}: only under the one-family port {only_a:?}; only under the step's resolver {only_b:?}"))
}

fn classes_of(port: &Model, ghost: i32) -> Vec<Vec<String>> {
    plan_classes(port)
        .expect("the port's enumeration")
        .into_iter()
        .filter(|(g, _)| *g == ghost)
        .map(|(_, c)| c)
        .collect()
}

fn report(bad: &[String]) {
    assert!(
        bad.is_empty(),
        "MATERIAL DIFFERENCE between the one-family port and the step's resolver (stop for a decision before use):\n{}",
        bad.join("\n")
    );
}

#[test]
fn the_class_list_is_the_same_under_both_resolvers_at_orders_one_to_three() {
    let one = one_family();
    let mut bad = Vec::new();
    for order in ORDERS {
        let step = step_port(order);
        for ghost in GHOSTS {
            let what = format!("order {order}, ghost number {ghost}: the classes");
            bad.extend(list_diff(&what, &classes_of(&one, ghost), &classes_of(&step, ghost)));
        }
    }
    report(&bad);
}

#[test]
fn every_class_field_has_the_same_kind_and_ghost_number_under_both_resolvers() {
    let one = one_family();
    let mut bad = Vec::new();
    for order in ORDERS {
        let step = step_port(order);
        let fields: BTreeSet<String> = GHOSTS
            .iter()
            .flat_map(|g| classes_of(&one, *g).into_iter().chain(classes_of(&step, *g)))
            .flatten()
            .collect();
        for f in &fields {
            let a = one.fields().get(f).map(|i| (i.kind, i.ghost_number));
            let b = step.fields().get(f).map(|i| (i.kind, i.ghost_number));
            if a != b {
                bad.push(format!("order {order}: the field {f}: one family {a:?}, the step's resolver {b:?}"));
            }
        }
    }
    report(&bad);
}

#[test]
fn the_structure_routes_derivation_is_the_same_under_both_resolvers() {
    let one = one_family();
    let mut bad = Vec::new();
    for order in ORDERS {
        let step = step_port(order);
        let classes: BTreeSet<Vec<String>> = GHOSTS
            .iter()
            .flat_map(|g| classes_of(&one, *g).into_iter().chain(classes_of(&step, *g)))
            .collect();
        for class in &classes {
            let a = zero_by_structure(&one, class);
            let b = zero_by_structure(&step, class);
            if a != b {
                bad.push(format!(
                    "order {order}, class {}: the structure route under the one-family port {}, under the step's \
                     resolver {}",
                    class.join(" "),
                    show(&a),
                    show(&b)
                ));
            }
        }
    }
    report(&bad);
}

fn show(r: &Result<serde_json::Value, String>) -> String {
    match r {
        Ok(v) => format!("shows the zero: {v}"),
        Err(e) => format!("does not show it: {e}"),
    }
}

/// The changed dropped rows, per ghost number and the same at the orders 1 to 3: their number and the sha256 of their
/// class names (`fields` joined by a space), sorted, each followed by a newline.
const CHANGED_GHOST_0: (usize, &str) = (864, "f0272a25e1fba07b373ee92d0289fbb228baf26d2f67104efde29aa818922b66");
const CHANGED_GHOST_1: (usize, &str) = (2190, "d9fc59a885942f60bf9fc2c89767e9bb97124feec6c893f4bd5043cf4fac0c3d");

/// The class to be reported (its classification and proof, if it is a candidate).
const WATCHED: [&str; 4] = ["gh_W", "gh_W", "gh_W", "src_gh_W"];

/// The two dropped lists of one order and ghost number, compared row by row.
#[derive(Debug, Default)]
struct DroppedTally {
    /// The rows (the same number on both sides).
    total: usize,
    /// The rows equal in every field.
    unchanged: usize,
    /// The class names of the rows that differ by exactly the evidenced difference, in candidate order.
    changed: Vec<String>,
}

/// The dropped candidates of the one-family port `a` (`na` candidates) and of the step's resolver `b` (`nb`),
/// compared: the candidate counts equal; the ORDERED class identities (ghost number, legs) equal and unique on each
/// side; then row by row, the recorded `flavour_admissible` of each side equal to the flavour check itself
/// (`classes::flavour_admissible` on that side's port), and each row either equal in every field or different by
/// exactly the evidenced difference ([`the_evidenced_difference`]). Any other difference is refused, by row.
fn compare_dropped(
    one: &Model,
    step: &Model,
    what: &str,
    (a, na): (&[DroppedClass], usize),
    (b, nb): (&[DroppedClass], usize),
) -> Result<DroppedTally, Vec<String>> {
    let mut bad = Vec::new();
    if na != nb {
        bad.push(format!("{what}: {na} candidates under the one-family port, {nb} under the step's resolver"));
    }
    let ids = |rows: &[DroppedClass]| -> Vec<(i32, Vec<String>)> {
        rows.iter().map(|d| (d.ghost_number, d.fields.clone())).collect()
    };
    let (ia, ib) = (ids(a), ids(b));
    for (side, list) in [("the one-family port", &ia), ("the step's resolver", &ib)] {
        let distinct: BTreeSet<&(i32, Vec<String>)> = list.iter().collect();
        if distinct.len() != list.len() {
            bad.push(format!("{what}: a class repeated under {side} ({} rows, {} distinct)", list.len(), distinct.len()));
        }
    }
    bad.extend(list_diff(&format!("{what}: the ordered class identities"), &ia, &ib));
    if !bad.is_empty() {
        return Err(bad);
    }
    let mut tally = DroppedTally { total: a.len(), ..DroppedTally::default() };
    for (x, y) in a.iter().zip(b) {
        let class = x.fields.join(" ");
        let (fa_one, fa_step) = (flavour_admissible(one, &x.fields), flavour_admissible(step, &y.fields));
        if (fa_one, fa_step) != (x.flavour_admissible, y.flavour_admissible) {
            bad.push(format!(
                "{what}, class {class}: flavour_admissible recorded {} and {}, the flavour check gives {fa_one} and \
                 {fa_step}",
                x.flavour_admissible, y.flavour_admissible
            ));
            continue;
        }
        if x == y {
            tally.unchanged += 1;
            continue;
        }
        match the_evidenced_difference(one, x, y) {
            Ok(()) => tally.changed.push(class),
            Err(e) => bad.push(format!("{what}, class {class}: {e}")),
        }
    }
    if bad.is_empty() { Ok(tally) } else { Err(bad) }
}

/// The ONE difference stage 1's gate evidenced between a one-family row `x` and the step's row `y` of the same class:
/// - one family: `flavour_admissible` true and the full-Dirac count COMPUTED, exactly the counter's vector
///   (`classes::structure_counts` on the one-family port), of length `max_degree + 1`, every entry zero;
/// - the step's resolver: `flavour_admissible` false and the count SKIPPED (`None`; in the line the key is present and
///   null): never a computed zero;
/// - every other field and decision identical: `x` with exactly these two fields set to the step's values equals `y`
///   (struct equality), and the two lines have the same keys and equal values on every other key.
fn the_evidenced_difference(one: &Model, x: &DroppedClass, y: &DroppedClass) -> Result<(), String> {
    if !x.flavour_admissible {
        return Err("the one-family row is not flavour admissible".into());
    }
    let counted = structure_counts(one, &x.fields, x.max_degree, false)
        .map_err(|e| format!("the one-family full-Dirac count: {e}"))?;
    let length = usize::try_from(x.max_degree.max(-1) + 1).map_err(|_| format!("max_degree {}", x.max_degree))?;
    match &x.full_dirac {
        Some(v) if *v == counted && v.len() == length && v.iter().all(|c| *c == 0) => {}
        other => {
            return Err(format!(
                "the one-family full-Dirac count {other:?} is not the counter's all-zero vector of length {length} \
                 ({counted:?})"
            ));
        }
    }
    if y.flavour_admissible {
        return Err("the step's row is flavour admissible".into());
    }
    if y.full_dirac.is_some() {
        return Err(format!("the step's full-Dirac count {:?} is not skipped", y.full_dirac));
    }
    let (lx, ly) = (x.to_json(), y.to_json());
    if ly.get("full_dirac_counts_per_degree") != Some(&Value::Null) {
        return Err("the step's line has no null full_dirac_counts_per_degree".into());
    }
    let mut z = x.clone();
    z.flavour_admissible = false;
    z.full_dirac = None;
    if z != *y {
        return Err(format!("another field differs: one family {x:?}; the step's resolver {y:?}"));
    }
    let keys = |v: &Value| -> Vec<String> { v.as_object().map(|o| o.keys().cloned().collect()).unwrap_or_default() };
    if keys(&lx) != keys(&ly) {
        return Err(format!("the lines' keys differ: {:?} and {:?}", keys(&lx), keys(&ly)));
    }
    for k in keys(&lx) {
        let k = k.as_str();
        if k != "flavour_admissible" && k != "full_dirac_counts_per_degree" && lx[k] != ly[k] {
            return Err(format!("the line's {k} differs: {} and {}", lx[k], ly[k]));
        }
    }
    Ok(())
}

/// sha256 of the class names, sorted, each followed by a newline.
fn names_sha256(names: &[String]) -> String {
    let mut sorted = names.to_vec();
    sorted.sort();
    let text: String = sorted.iter().map(|n| format!("{n}\n")).collect();
    sha256_hex(text.as_bytes())
}

/// The row of [`WATCHED`] (its legs in any order), as its line, or null.
fn watched(rows: &[DroppedClass]) -> Value {
    let mut w: Vec<&str> = WATCHED.to_vec();
    w.sort_unstable();
    rows.iter()
        .find(|d| {
            let mut f: Vec<&str> = d.fields.iter().map(String::as_str).collect();
            f.sort_unstable();
            f == w
        })
        .map_or(Value::Null, DroppedClass::to_json)
}

/// Whether [`WATCHED`] (its legs in any order) is a KEPT class of `port` at `ghost`.
fn watched_kept(port: &Model, ghost: i32) -> Option<String> {
    let mut w: Vec<&str> = WATCHED.to_vec();
    w.sort_unstable();
    classes_of(port, ghost).into_iter().map(|c| c.join(" ")).find(|c| {
        let mut f: Vec<&str> = c.split(' ').collect();
        f.sort_unstable();
        f == w
    })
}

/// `rows` as `dropped_classes.jsonl` lines, at `path` (the inventory: evidence only).
fn write_rows(path: &Path, rows: &[DroppedClass]) {
    let text: String = rows.iter().map(|d| format!("{}\n", d.to_json())).collect();
    std::fs::write(path, text).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
}

/// The dropped candidates under the two resolvers, corrected after stage 1's gate: row by row ([`compare_dropped`]),
/// at the orders 1 to 3 and the ghost numbers 0 and 1, every row equal in every field or different by exactly the
/// evidenced difference ([`the_evidenced_difference`]), and the changed rows exactly the evidenced set
/// ([`CHANGED_GHOST_0`], [`CHANGED_GHOST_1`]: count and names' sha256). Per order and ghost number one line on stdout
/// (candidates, total, unchanged, changed, the changed names' sha256, the [`WATCHED`] class on both sides). With
/// `PREUSE_GATE_INVENTORY` naming a directory, the full inventory is written there (evidence only):
/// `one_family_g<G>.jsonl`, `step_L<L>_g<G>.jsonl` and `summary.json`.
#[test]
fn the_dropped_candidates_are_the_same_under_both_resolvers() {
    let one = one_family();
    let inventory = std::env::var_os("PREUSE_GATE_INVENTORY").map(PathBuf::from);
    if let Some(dir) = &inventory {
        std::fs::create_dir_all(dir).unwrap_or_else(|e| panic!("{}: {e}", dir.display()));
    }
    let mut bad = Vec::new();
    let mut summary = Vec::new();
    for ghost in GHOSTS {
        let (a, na) = dropped_classes(&one, ghost).expect("the one-family port");
        if let Some(dir) = &inventory {
            write_rows(&dir.join(format!("one_family_g{ghost}.jsonl")), &a);
        }
        let expected = if ghost == 0 { CHANGED_GHOST_0 } else { CHANGED_GHOST_1 };
        for order in ORDERS {
            let step = step_port(order);
            let (b, nb) = dropped_classes(&step, ghost).expect("the step's port");
            if let Some(dir) = &inventory {
                write_rows(&dir.join(format!("step_L{order}_g{ghost}.jsonl")), &b);
            }
            let what = format!("order {order}, ghost number {ghost}: the dropped classes");
            let mut line = json!({
                "order": order, "ghost_number": ghost, "candidates_one_family": na, "candidates_step": nb,
                "watched": {
                    "class": WATCHED.join(" "),
                    "dropped_one_family": watched(&a), "dropped_step": watched(&b),
                    "kept_one_family": watched_kept(&one, ghost), "kept_step": watched_kept(&step, ghost),
                },
            });
            match compare_dropped(&one, &step, &what, (&a, na), (&b, nb)) {
                Err(e) => {
                    line["refused"] = json!(e.len());
                    bad.extend(e);
                }
                Ok(t) => {
                    let digest = names_sha256(&t.changed);
                    line["total"] = json!(t.total);
                    line["unchanged"] = json!(t.unchanged);
                    line["changed"] = json!(t.changed.len());
                    line["changed_names_sha256"] = json!(digest);
                    if (t.changed.len(), digest.as_str()) != expected {
                        bad.push(format!(
                            "{what}: {} changed rows, names sha256 {digest}; the evidenced set is {} rows, {}",
                            t.changed.len(),
                            expected.0,
                            expected.1
                        ));
                    }
                    line["changed_names"] = json!(t.changed);
                }
            }
            let mut shown = line.clone();
            if let Some(o) = shown.as_object_mut() {
                o.remove("changed_names");
            }
            println!("{shown}");
            summary.push(line);
        }
    }
    if let Some(dir) = &inventory {
        let path = dir.join("summary.json");
        std::fs::write(&path, format!("{}\n", Value::Array(summary)))
            .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    }
    report(&bad);
}

/// The discriminator of [`compare_dropped`] on the REAL rows of ghost number 0 at order 3: the real rows pass; then
/// each alteration of a copy is refused: an altered proof, an altered kind, a renamed leg, two rows swapped, a row
/// repeated, a row missing, another candidate count, a non-zero one-family count, a computed zero on the step's side,
/// and a recorded flag that is not the flavour check's.
#[test]
fn the_dropped_comparison_refuses_an_altered_proof_identity_or_count() {
    let one = one_family();
    let step = step_port(3);
    let (a, na) = dropped_classes(&one, 0).expect("the one-family port");
    let (b, nb) = dropped_classes(&step, 0).expect("the step's port");
    let real = compare_dropped(&one, &step, "the real rows", (&a, na), (&b, nb)).expect("the real rows pass");
    let i = a.iter().position(|x| real.changed.contains(&x.fields.join(" "))).expect("a changed row");
    assert!(b.len() > 1, "two rows at least");
    let refused = |a: &[DroppedClass], na: usize, b: &[DroppedClass], nb: usize, case: &str| {
        let e = compare_dropped(&one, &step, case, (a, na), (b, nb)).expect_err(case);
        assert!(!e.is_empty(), "{case}: refused without a reason");
    };
    let mut b1 = b.clone();
    b1[i].no_graph = Some(json!({"grading": "altered"}));
    refused(&a, na, &b1, nb, "an altered proof");
    let mut b2 = b.clone();
    b2[i].case = if b2[i].case == DropCase::Grading { DropCase::ChargeOnly } else { DropCase::Grading };
    refused(&a, na, &b2, nb, "an altered kind");
    let mut b3 = b.clone();
    b3[i].fields[0] = "not_a_field".into();
    refused(&a, na, &b3, nb, "a renamed leg");
    let mut b4 = b.clone();
    b4.swap(0, 1);
    refused(&a, na, &b4, nb, "two rows swapped");
    let mut b5 = b.clone();
    b5[1] = b5[0].clone();
    refused(&a, na, &b5, nb, "a row repeated");
    refused(&a, na, &b[1..], nb, "a row missing");
    refused(&a, na, &b, nb + 1, "another candidate count");
    let mut a6 = a.clone();
    let length = a6[i].full_dirac.as_ref().expect("a computed one-family count").len();
    a6[i].full_dirac = Some(vec![1; length]);
    refused(&a6, na, &b, nb, "a non-zero one-family count");
    let mut b7 = b.clone();
    b7[i].full_dirac = a[i].full_dirac.clone();
    refused(&a, na, &b7, nb, "a computed zero on the step's side");
    let mut b8 = b.clone();
    b8[i].flavour_admissible = true;
    refused(&a, na, &b8, nb, "the step's flag against its flavour check");
}
