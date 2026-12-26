//! Rung 1, the invariant level: the ORDER-1 STEP of the multiplet route on the class records of order 1, compared with
//! the VERIFIED order-1 store at target 2.
//!
//! The step itself is the order-L step of [`super::order_l::order_step`] at `L = 1`, `T = 2` with an empty lower store,
//! under the FIXED empty-class rule (a fit class without a record is taken as zero only when the run's plan proves it
//! empty, the proof re-run; a class the plan refused is refused). This module keeps what is the rung's own:
//!
//! 1. the per-key fit bound from the KEY TEXT of the class records, counted by the exact reduction
//!    ([`crate::dirac_basis::declaration_from_keys`]) on the port atoms of each class
//!    ([`ClassRecordSource::class_atoms`]): the analogue of [`crate::tree_side::forest_key_text_bound`];
//! 2. the comparison of two stores, entry by entry, key by key and class by class of the run, BY VALUE
//!    ([`compare_stores`]: without the loop factor; the one zero decision, [`crate::baction::certified_zero`]: the
//!    dimension rule decides, the exact reduction cross-checks; an undecided comparison is reported as such, never as
//!    equal).

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};

use crate::forest_keys::class_records::KeyAtoms;
use crate::functional::LocalFunctional;
use crate::orders::{ClassKeyBound, KeyTextBound, TermBound};
use crate::spec::Model;
use crate::store::OrderStore;

pub type Res<T> = Result<T, String>;

fn canon(mut c: Vec<String>) -> Vec<String> {
    c.sort();
    c
}

/// The key-text bound of `classes` from the class records (module docs, step 1).
pub fn class_key_text_bound(
    model: &Model,
    src: &dyn KeyAtoms,
    classes: &[Vec<String>],
    by: &str,
) -> Res<(KeyTextBound, BTreeMap<TermBound, usize>)> {
    let mut out: BTreeMap<Vec<String>, ClassKeyBound> = BTreeMap::new();
    let mut by_bound: BTreeMap<TermBound, usize> = BTreeMap::new();
    for c in classes {
        let name = c.join(" ");
        let legs = crate::functional::standard_legs(model.fields(), c)
            .map_err(|e| format!("class {name}: legs: {e}"))?;
        let (_, atoms) = src
            .key_atoms(c, &legs)
            .map_err(|e| format!("class {name}: key text: {e}"))?;
        let mut cb = ClassKeyBound {
            bounds: crate::orders::BoundSet::default(),
            keys: 0,
        };
        for ((r, k), a) in &atoms {
            let b = crate::dirac_basis::declaration_from_keys(std::slice::from_ref(a), by)
                .map_err(|e| format!("class {name}, key ({r}, {k}): {e}"))?
                .bound;
            *by_bound.entry(b).or_insert(0) += 1;
            cb.bounds.insert(b, Some(format!("class record, key ({r}, {k})")));
            cb.keys += 1;
        }
        out.insert(canon(c.clone()), cb);
    }
    Ok((
        KeyTextBound {
            classes: out,
            by: by.to_owned(),
        },
        by_bound,
    ))
}

/// The comparison of two functionals by value (the one zero decision): `Some(true)` equal, `Some(false)`
/// different, `None` undecided.
fn equal_value(model: &Model, a: &LocalFunctional, b: &LocalFunctional) -> Res<(Option<bool>, String)> {
    let d = LocalFunctional::integrate(a.density() - b.density()).map_err(|e| e.to_string())?;
    // the step's fields (orders::step_zero_fields)
    let z = crate::orders::certified_zero_in(
        model,
        &d,
        &crate::dirac_basis::DecisionRule::interim(),
        None,
        &crate::orders::step_zero_fields(model),
    )
    .map_err(|e| e.to_string())?;
    Ok((z.agreed(), z.record()))
}

/// The port model of `compare-stores` (the sm_ng comparison): the model the two stores `a`, `b` (their texts) were
/// produced with, loaded as the producers load it.
/// - A numeric multiplicity: [`Model::builtin`], exactly as before.
/// - A symbolic one: [`crate::classes::step_model`] at the stores' loop order `L`, as `direct-step` (order `L`) and
///   `direct-composition` (the consuming order) load it. `L` is the header's `provenance.order` when stated, else the
///   highest loop order of the entries (at least 1).
///
/// Refused by name (`StoreHeaderMismatch`), before either store is decoded:
/// - a header model other than `port_name` (a store without a header is of `port_name`);
/// - two headers that differ on model, generations or target (none stated: 1, as `OrderStore::from_value`);
/// - on a symbolic model, a header whose generations are not the model's symbol, or two stores of different `L`.
///
/// LIMIT: a store sampled with a margin (`order-step --sampling-margin`) is not reproduced: a store states no margin.
///
/// # Errors
///
/// `StoreHeaderMismatch`; not JSON; the model's refusals.
pub fn compare_port_model(port_name: &str, a: &str, b: &str) -> Res<Model> {
    let spec = Model::builtin_spec(port_name).map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let symbol = spec.generations.symbol().map(str::to_owned);
    let mismatch = |what: String| format!("StoreHeaderMismatch: {what} (refused)");
    let mut seen: Vec<(Value, Value, Value, u32)> = Vec::new();
    for (side, text) in [("--a", a), ("--b", b)] {
        let doc: Value = serde_json::from_str(text).map_err(|e| format!("{side}: not JSON: {e}"))?;
        let h = &doc["header"];
        // a store without a header (the oracle's format) is of --port-model and, as `OrderStore::from_value` reads
        // it, of target 1 when it states none
        let model = if h["model"].is_null() { json!(port_name) } else { h["model"].clone() };
        if model != json!(port_name) {
            return Err(mismatch(format!("{side} names the model {model}; --port-model is {port_name:?}")));
        }
        let target = [&h["target"], &doc["target"]].into_iter().find(|t| !t.is_null()).cloned().unwrap_or(json!(1));
        let order = h["provenance"]["order"]
            .as_u64()
            .or_else(|| doc["entries"].as_array().and_then(|es| es.iter().filter_map(|e| e["loop_order"].as_u64()).max()))
            .unwrap_or(1)
            .max(1);
        let order = u32::try_from(order).map_err(|e| format!("{side}: loop order {order}: {e}"))?;
        if let Some(s) = &symbol
            && h["generations"] != json!(s)
        {
            return Err(mismatch(format!(
                "{side} states generations {}; the model {port_name} has the symbolic multiplicity {s:?}",
                h["generations"]
            )));
        }
        seen.push((model, h["generations"].clone(), target, order));
    }
    let (x, y) = (&seen[0], &seen[1]);
    for (what, p, q) in [("model", &x.0, &y.0), ("generations", &x.1, &y.1), ("target", &x.2, &y.2)] {
        if p != q {
            return Err(mismatch(format!("the two stores' headers differ on {what}: {p} and {q}")));
        }
    }
    if symbol.is_none() {
        return Model::builtin(port_name).map_err(|e| format!("--port-model {port_name:?}: {e}"));
    }
    if x.3 != y.3 {
        return Err(mismatch(format!(
            "the two stores are of loop order {} and {}: one sampling of {port_name} cannot read both",
            x.3, y.3
        )));
    }
    crate::classes::step_model(port_name, x.3, None).map(|(m, _)| m)
}

/// The comparison of the store `mine` with the store `other`, per entry, key and class of the model's enumeration,
/// BY VALUE (without the loop factor; [`equal_value`]): equal, different, undecided; the entries and keys on one side
/// only (listed, not counted against `pass`: the rung's criterion, a verified store of another composition holds
/// entries the loop's store does not and windows of other depths). `pass` when nothing differs and nothing is
/// undecided.
///
/// # Errors
///
/// The enumeration's and the comparisons' refusals.
pub fn compare_stores(model: &Model, mine: &OrderStore, other: &OrderStore) -> Res<Value> {
    let every = [
        crate::orders::model_fit_classes(model, 0).map_err(|e| e.to_string())?,
        crate::orders::model_fit_classes(model, 1).map_err(|e| e.to_string())?,
    ];
    let out_store = mine;
    let verified = other;
    let (mut equal, mut differ, mut undecided_cmp, mut only_here, mut only_verified) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut per_entry: BTreeMap<String, (usize, usize, usize, usize)> = BTreeMap::new();
    let zero = LocalFunctional::default();
    for e in out_store.entries() {
        let Some(o) = verified.entry(&e.name) else {
            only_here.push(e.name.clone());
            continue;
        };
        let g = usize::from(e.name.starts_with("hatDelta") || e.name.starts_with("Lambda"));
        let mine: BTreeSet<Vec<String>> = every[g].iter().cloned().map(canon).collect();
        for key in e.laurent.keys() {
            if !o.laurent.contains_key(key) {
                only_here.push(format!("{} {key:?}", e.name));
                continue;
            }
            let lo = e.loop_order.max(1);
            let a = crate::brst::without_loop_factor(model.fields(), &e.coefficient(*key), lo)
                .map_err(|x| format!("{} {key:?}: {x}", e.name))?;
            let b = crate::brst::without_loop_factor(model.fields(), &o.coefficient(*key), lo)
                .map_err(|x| format!("{} {key:?}: {x}", e.name))?;
            let pa: BTreeMap<Vec<String>, LocalFunctional> = a
                .by_class()
                .map_err(|x| x.to_string())?
                .into_iter()
                .map(|(c, v)| (canon(c), v))
                .collect();
            let pb: BTreeMap<Vec<String>, LocalFunctional> = b
                .by_class()
                .map_err(|x| x.to_string())?
                .into_iter()
                .map(|(c, v)| (canon(c), v))
                .collect();
            let classes: BTreeSet<&Vec<String>> =
                pa.keys().chain(pb.keys()).filter(|c| mine.contains(*c)).collect();
            let row = per_entry.entry(e.name.clone()).or_default();
            for c in classes {
                let (x, y) = (pa.get(c).unwrap_or(&zero), pb.get(c).unwrap_or(&zero));
                let (d, rec) = equal_value(model, x, y)?;
                let both_zero = !pa.contains_key(c) && !pb.contains_key(c);
                let label = format!("{} {key:?} {}", e.name, c.join(" "));
                match d {
                    Some(true) => {
                        equal.push(label);
                        row.0 += 1;
                        if !both_zero {
                            row.3 += 1;
                        }
                    }
                    Some(false) => {
                        differ.push(json!({"at": label, "decision": rec}));
                        row.1 += 1;
                    }
                    None => {
                        undecided_cmp.push(json!({"at": label, "decision": rec}));
                        row.2 += 1;
                    }
                }
            }
        }
    }
    for o in verified.entries() {
        if out_store.entry(&o.name).is_none() {
            only_verified.push(o.name.clone());
        }
    }
    let pass = differ.is_empty() && undecided_cmp.is_empty();
    Ok(json!({
        "per_entry": per_entry.iter().map(|(n, (eq, d, u, nz))| (n.clone(),
            json!({"equal": eq, "equal_nonzero": nz, "differ": d, "undecided": u}))).collect::<BTreeMap<_, _>>(),
        "equal": equal.len(), "differ": differ, "undecided": undecided_cmp,
        "only_in_the_first_store": only_here, "only_in_the_second_store": only_verified,
        "pass": pass,
    }))
}

/// The leaves of a JSON value by path (`a.b`, `a[0]`), for [`compare_store_bytes`].
fn json_leaves(prefix: &str, v: &Value, out: &mut BTreeMap<String, Value>) {
    match v {
        Value::Object(m) if !m.is_empty() => {
            for (k, x) in m {
                json_leaves(&if prefix.is_empty() { k.clone() } else { format!("{prefix}.{k}") }, x, out);
            }
        }
        Value::Array(a) if !a.is_empty() => {
            for (i, x) in a.iter().enumerate() {
                json_leaves(&format!("{prefix}[{i}]"), x, out);
            }
        }
        _ => {
            out.insert(prefix.to_owned(), v.clone());
        }
    }
}

/// Two store DOCUMENTS compared by bytes (beside [`compare_stores`]' comparison by value): every entry by name, every
/// field equal with its strings byte for byte (`entries_byte_identical`, the differing names, the names in one store
/// only, each entry's sha256 of its compact JSON text); every other top-level key but the header equal
/// (`other_keys_differ`); the header's leaves that differ by path (`header_leaves_differ`: pins and binaries are
/// expected there); and each store's stage scope ([`crate::group_plan::StageScope`]).
#[must_use]
pub fn compare_store_bytes(a: &Value, b: &Value) -> Value {
    let entries = |d: &Value| -> BTreeMap<String, Value> {
        d["entries"]
            .as_array()
            .map(|es| es.iter().map(|e| (e["name"].as_str().unwrap_or("?").to_owned(), e.clone())).collect())
            .unwrap_or_default()
    };
    let (ea, eb) = (entries(a), entries(b));
    let sha = |e: &Value| crate::certificate::sha256_hex(e.to_string().as_bytes());
    let mut per_entry = Vec::new();
    let (mut identical, mut differ) = (0usize, Vec::new());
    for (name, x) in &ea {
        if let Some(y) = eb.get(name) {
            let same = x == y;
            if same {
                identical += 1;
            } else {
                differ.push(name.clone());
            }
            per_entry.push(json!({"entry": name, "byte_identical": same, "sha256_a": sha(x), "sha256_b": sha(y)}));
        }
    }
    let only_a: Vec<&String> = ea.keys().filter(|n| !eb.contains_key(*n)).collect();
    let only_b: Vec<&String> = eb.keys().filter(|n| !ea.contains_key(*n)).collect();
    let keys = |d: &Value| -> BTreeSet<String> { d.as_object().map(|o| o.keys().cloned().collect()).unwrap_or_default() };
    let other_keys_differ: Vec<String> = keys(a)
        .union(&keys(b))
        .filter(|k| k.as_str() != "header" && k.as_str() != "entries" && a[k.as_str()] != b[k.as_str()])
        .cloned()
        .collect();
    let (mut la, mut lb) = (BTreeMap::new(), BTreeMap::new());
    json_leaves("header", &a["header"], &mut la);
    json_leaves("header", &b["header"], &mut lb);
    let leaf_paths: BTreeSet<&String> = la.keys().chain(lb.keys()).collect();
    let header_leaves_differ: Vec<Value> = leaf_paths
        .into_iter()
        .filter(|p| la.get(*p) != lb.get(*p))
        .map(|p| json!({"leaf": p, "a": la.get(p), "b": lb.get(p)}))
        .collect();
    let scope = |d: &Value| {
        crate::group_plan::StageScope::read_stamp(&d["header"]["provenance"]).map_or_else(|e| json!({"refused": e}), |s| json!(s.label()))
    };
    json!({
        "entries_byte_identical": differ.is_empty() && only_a.is_empty() && only_b.is_empty(),
        "entries_compared": per_entry.len(),
        "entries_identical": identical,
        "entries_differ": differ,
        "entries_only_a": only_a,
        "entries_only_b": only_b,
        "other_keys_differ": other_keys_differ,
        "header_leaves_differ": header_leaves_differ,
        "stage_scope": {"a": scope(a), "b": scope(b)},
        "per_entry": per_entry,
        "rule": "entries by name: every field equal, strings byte for byte (serde_json values of the two documents); sha256 of each entry's compact JSON text",
    })
}

#[cfg(test)]
mod sf12_tests {
    use super::*;

    /// The byte comparison names a planted value, a planted pin and a planted scope.
    #[test]
    fn the_byte_comparison_names_the_entry_and_the_leaves_that_differ() {
        let a = json!({"header": {"provenance": {"binding": {"pin": "1"}}}, "target": 2,
            "entries": [{"name": "deltaS2", "laurent": {"0,-1": "x"}}, {"name": "DeltaS2", "laurent": {"0,0": "y"}}]});
        let r = compare_store_bytes(&a, &a);
        assert_eq!(r["entries_byte_identical"], true);
        assert_eq!(r["entries_identical"], 2);
        assert_eq!(r["header_leaves_differ"], json!([]));
        assert_eq!(r["stage_scope"], json!({"a": "full", "b": "full"}));
        let mut b = a.clone();
        b["entries"][1]["laurent"]["0,0"] = json!("y ");
        b["header"]["provenance"]["binding"]["pin"] = json!("2");
        b["header"]["provenance"]["stage_scope"] = json!("stages_1_2");
        let r = compare_store_bytes(&a, &b);
        assert_eq!(r["entries_byte_identical"], false);
        assert_eq!(r["entries_differ"], json!(["DeltaS2"]));
        let leaves: Vec<&str> = r["header_leaves_differ"].as_array().unwrap().iter().map(|l| l["leaf"].as_str().unwrap()).collect();
        assert_eq!(leaves, ["header.provenance.binding.pin", "header.provenance.stage_scope"]);
        assert_eq!(r["stage_scope"]["b"], "stages_1_2");
        b["target"] = json!(3);
        assert_eq!(compare_store_bytes(&a, &b)["other_keys_differ"], json!(["target"]));
    }
}
