//! The ORDER-L STEP of the multiplet route on class records: the generalisation of [`super::order1`] from order 1 with
//! an empty lower store to any order `L <= T` with the NATIVE store of the orders below as the lower store.
//!
//! This module holds, in the order the package builds them:
//!
//! 1. [`key_census`]: the census of the dimension bounds of every key of a set of class records (the count of
//!    [`super::order1::class_key_text_bound`]): per key the bound counted on the text as delivered and on its exact
//!    reduction, whether the even dimensions `4..=14` decide it, the dimension the zero test needs, and the fit
//!    dimension set rule 1 derives from it ([`crate::orders::DimensionSet::derive`]); per ghost number and key the
//!    bound set over the classes, which is what a fit of that key reads.
//!
//! Every number is computed here, in Rust; a caller only formats it.

use std::collections::BTreeMap;

use serde_json::{Value, json};

use crate::forest_keys::class_records::ClassRecordSource;
use crate::orders::{
    BoundSet, DimensionSet, FIT_DIMENSIONS, MAX_DIMENSION, TermBound, decides, needed_dimension,
};
use crate::spec::Model;

pub type Res<T> = Result<T, String>;

fn bound_json(b: TermBound) -> Value {
    json!({"h": b.h, "t": b.t, "hatted": b.hatted})
}

/// The dimension facts of one bound (module docs, 1): decided by `4..=14`; the dimension the zero test needs from
/// `D = 4, 6, 8` up; the fit set rule 1 derives from `FIT_DIMENSIONS` (or the refusal with the dimension it needs).
pub fn bound_facts(b: impl Into<BoundSet>) -> Value {
    let set: BoundSet = b.into();
    let all: Vec<usize> = (4..=MAX_DIMENSION).step_by(2).collect();
    let decided = set.decided_by(&all);
    let zero_test_needs = set
        .elements()
        .into_iter()
        .map(|e| needed_dimension(&[4, 6, 8], e))
        .max()
        .unwrap_or(4);
    let zero_test_needs = if set.elements().iter().all(|e| decides(&[4, 6, 8], *e)) {
        8
    } else {
        zero_test_needs
    };
    let fit = match DimensionSet::derive(&FIT_DIMENSIONS, set.clone(), MAX_DIMENSION, "census") {
        Ok(d) => json!({"fit": d.fit, "verification": d.check, "refused": null}),
        Err(e) => json!({"fit": null, "verification": null, "refused": e.to_string()}),
    };
    json!({
        "bounds": set.elements().into_iter().map(bound_json).collect::<Vec<_>>(),
        "decided_by_dimensions_up_to_14": decided,
        "zero_test_needs_dimension_up_to": zero_test_needs,
        "fit_dimensions": fit,
    })
}

/// The census of the key bounds of `records` (texts with their paths) read for `model` with the model file
/// `model_text`; `stages`: the plan's stage per class (sorted fields), for the table only. `jobs` threads.
///
/// # Errors
///
/// A record the reader refuses; a key the exact reduction refuses is REPORTED (per key, `reduction_refused`), never
/// dropped.
pub fn key_census(
    model: &Model,
    model_text: &str,
    records: &[(String, String)],
    stages: &BTreeMap<Vec<String>, String>,
    jobs: usize,
) -> Res<Value> {
    use rayon::prelude::*;
    let t0 = std::time::Instant::now();
    let mut src = ClassRecordSource::new(model, model_text).map_err(|e| format!("reader: {e}"))?;
    let mut classes = Vec::new();
    for (path, text) in records {
        let c = src
            .add(text)
            .map_err(|e| format!("{path}: refused by the reader: {e}"))?;
        classes.push((c, path.clone()));
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(jobs.max(1))
        .build()
        .map_err(|e| e.to_string())?;
    let rows: Vec<Res<Vec<Value>>> = pool.install(|| {
        classes
            .par_iter()
            .map(|(c, path)| -> Res<Vec<Value>> {
                let name = c.join(" ");
                let mut sorted = c.clone();
                sorted.sort();
                let ghost: i32 = c
                    .iter()
                    .map(|f| model.fields().field(f).map(|i| i.ghost_number))
                    .sum::<Result<i32, _>>()
                    .map_err(|e| format!("class {name}: {e}"))?;
                let legs = crate::functional::standard_legs(model.fields(), c)
                    .map_err(|e| format!("class {name}: legs: {e}"))?;
                let (order, atoms) = src.class_atoms(c, &legs).map_err(|e| format!("class {name}: key text: {e}"))?;
                let mut out = Vec::new();
                for ((r, k), a) in &atoms {
                    let t = std::time::Instant::now();
                    let terms = match a.as_view() {
                        symbolica::atom::AtomView::Add(s) => s.iter().count(),
                        _ => usize::from(!a.is_zero()),
                    };
                    let literal = crate::dirac_basis::literal_key_bound(a).map_err(|e| format!("class {name} key ({r}, {k}): {e}"));
                    let reduced = crate::dirac_basis::reduce_text(a, true)
                        .map(|c| (crate::dirac_basis::rule1_bound(&c), c.0.len()));
                    let seconds = t.elapsed().as_secs_f64();
                    let mut row = json!({
                        "class": name, "path": path, "stage": stages.get(&sorted), "ghost_number": ghost,
                        "order": order, "r": r, "k": k, "terms": terms, "seconds": seconds,
                    });
                    match (&literal, &reduced) {
                        (Ok(l), Ok((rb, ncoord))) => {
                            let b = TermBound::max(*l, *rb);
                            row["literal_bound"] = bound_json(*l);
                            row["reduced_bound"] = bound_json(*rb);
                            row["reduced_coordinates"] = json!(ncoord);
                            row["bound"] = bound_json(b);
                            row["facts"] = bound_facts(b);
                        }
                        _ => {
                            row["literal_bound"] = literal.as_ref().map(|l| bound_json(*l)).unwrap_or(Value::Null);
                            row["literal_refused"] = json!(literal.as_ref().err());
                            row["reduction_refused"] = json!(reduced.as_ref().err().map(|e| e.to_string()));
                            row["facts"] = Value::Null;
                        }
                    }
                    out.push(row);
                }
                if atoms.is_empty() {
                    out.push(json!({"class": name, "path": path, "stage": stages.get(&sorted), "ghost_number": ghost,
                        "order": order, "r": null, "k": null, "all_zero_class": true}));
                }
                Ok(out)
            })
            .collect()
    });
    let mut keys = Vec::new();
    for r in rows {
        keys.extend(r?);
    }
    keys.sort_by(|a, b| {
        (a["class"].as_str(), a["r"].as_i64(), a["k"].as_i64()).cmp(&(
            b["class"].as_str(),
            b["r"].as_i64(),
            b["k"].as_i64(),
        ))
    });
    // per ghost number and key (r, k): the bound set over the classes (what a fit of that key reads from the data)
    let mut per_fit: BTreeMap<(i64, i64, i64), (BoundSet, usize)> = BTreeMap::new();
    let mut undecided = Vec::new();
    let mut refused = Vec::new();
    let mut by_needed: BTreeMap<u64, usize> = BTreeMap::new();
    let mut by_bound: BTreeMap<String, usize> = BTreeMap::new();
    for row in &keys {
        if row["r"].is_null() {
            continue;
        }
        let at = format!(
            "{} ({}, {})",
            row["class"].as_str().unwrap_or("?"),
            row["r"],
            row["k"]
        );
        if row["facts"].is_null() {
            refused.push(at);
            continue;
        }
        let b = TermBound {
            h: row["bound"]["h"].as_u64().unwrap_or(0) as usize,
            t: row["bound"]["t"].as_u64().unwrap_or(0) as usize,
            hatted: row["bound"]["hatted"].as_bool().unwrap_or(true),
        };
        *by_bound
            .entry(format!("(h={}, t={}, hatted={})", b.h, b.t, b.hatted))
            .or_default() += 1;
        if row["facts"]["decided_by_dimensions_up_to_14"] != true {
            undecided.push(at.clone());
        }
        *by_needed
            .entry(
                row["facts"]["zero_test_needs_dimension_up_to"]
                    .as_u64()
                    .unwrap_or(0),
            )
            .or_default() += 1;
        let slot = per_fit
            .entry((
                row["ghost_number"].as_i64().unwrap_or(-1),
                row["r"].as_i64().unwrap_or(-1),
                row["k"].as_i64().unwrap_or(-1),
            ))
            .or_default();
        slot.0.insert(b, Some(at));
        slot.1 += 1;
    }
    let fits: Vec<Value> = per_fit
        .into_iter()
        .map(|((g, r, k), (set, n))| {
            json!({"ghost_number": g, "r": r, "k": k, "classes_with_the_key": n,
                "maximal_bounds_carried_by": set.maximal.iter().map(|(b, c)| json!({"bound": bound_json(*b), "carrier": c})).collect::<Vec<_>>(),
                "facts": bound_facts(set)})
        })
        .collect();
    let with_keys = keys.iter().filter(|r| !r["r"].is_null()).count();
    Ok(json!({
        "schema": "gamma5.mu_ladder.key_census/1",
        "rule": "rule 1 (ii): per key the larger of the count on the text as delivered (dirac_basis::literal_key_bound) and on its exact reduction (dirac_basis::rule1_bound of reduce_text), as order1::class_key_text_bound counts it (dirac_basis::declaration_from_keys); decided: orders::decides on the even dimensions 4..=MAX_DIMENSION (14); zero test: orders::needed_dimension from (4, 6, 8); fit: orders::DimensionSet::derive from FIT_DIMENSIONS (6, 8) up to MAX_DIMENSION",
        "max_dimension": MAX_DIMENSION,
        "fit_dimensions": FIT_DIMENSIONS,
        "class_records": records.len(),
        "keys": with_keys,
        "all_zero_classes": keys.iter().filter(|r| r["all_zero_class"] == true).count(),
        "undecided_up_to_14": undecided,
        "reduction_or_count_refused": refused,
        "keys_by_bound": by_bound,
        "keys_by_zero_test_dimension": by_needed,
        "fits_by_ghost_and_key": fits,
        "per_key": keys,
        "seconds": t0.elapsed().as_secs_f64(),
    }))
}

/// The seed of the samples of [`key_zero_tests`]' dimension rule (any fixed value).
const ZERO_TEST_SALT: u64 = 0x2e70;

/// The dimension rule on one key's atom (`class` in its leg order, `legs` the class's standard legs the atom was read
/// on): exact fingerprints on 3 samples, in every field of [`crate::exact::decision_fields`], in the even dimensions
/// from `4, 6, 8` up to the first set that decides `bound` ([`crate::orders::decides`]), at most
/// [`crate::fingerprint::MAX_DIMENSION`]. Returns (zero, the dimensions and fields used); the fields disagreeing
/// ([`crate::exact::fields_verdict`], `FieldsDisagree` by name), a bound no dimension up to the limit decides, or
/// samples on other legs are refusals.
fn dimension_rule(
    model: &Model,
    class: &[String],
    legs: &[crate::functional::Leg],
    atom: &symbolica::atom::Atom,
    bound: TermBound,
    fields: &crate::exact::ZeroFields,
) -> Res<(bool, String)> {
    use crate::exact::PrimeField;
    use crate::fingerprint::Fingerprinter;
    use symbolica::atom::AtomCore;
    let mut dims = vec![4usize, 6, 8];
    while !decides(&dims, bound) {
        let next = dims.last().copied().unwrap_or(8) + 2;
        if next > crate::fingerprint::MAX_DIMENSION {
            return Err(format!(
                "the dimensions up to {} do not decide the bound h = {}, t = {} (hatted: {})",
                crate::fingerprint::MAX_DIMENSION,
                bound.h,
                bound.t,
                bound.hatted
            ));
        }
        dims.push(next);
    }
    let labels = |l: &[crate::functional::Leg]| -> Vec<Vec<String>> {
        l.iter()
            .map(|x| x.labels.iter().map(|y| y.to_canonical_string()).collect())
            .collect()
    };
    // The standard pair stands for the four fields of exact::decision_fields (the former
    // `orders::ZeroFields::Decision`, same fields and verdict); no other pair is decided on (ZeroFieldsNotTheStep)
    if !fields.is_standard() {
        return Err(crate::exact::ZeroFieldsError::NotTheStep {
            model: model.name().to_owned(),
            primes: fields.primes(),
            step: crate::exact::ZeroFields::standard().primes(),
        }
        .to_string());
    }
    let list: Vec<PrimeField> = crate::exact::decision_fields().iter().map(|f| f.field.clone()).collect();
    let mut zero = Vec::new();
    for field in list {
        let mut z = true;
        for &d in &dims {
            let fp = Fingerprinter::new(model, field.clone(), d).map_err(|e| e.to_string())?;
            let smp = fp.samples(class, 3, ZERO_TEST_SALT).map_err(|e| e.to_string())?;
            if labels(smp.legs()) != labels(legs) {
                return Err("the samples' legs are not the class's standard legs".into());
            }
            let v = fp.evaluate(atom, &smp).map_err(|e| e.to_string())?;
            if v.iter().any(|x| *x != 0) {
                z = false;
                break;
            }
        }
        zero.push(z);
    }
    crate::exact::fields_verdict(&zero)
        .map(|z| (z, format!("D = {dims:?}, the four fields of exact::decision_fields ({}), 3 samples", crate::exact::decision_fields_text())))
        .map_err(|r| format!("{r} (D = {dims:?})"))
}

/// The two rules of the interim rule on one text atom of class data, as [`key_zero_tests`] runs them: the DIMENSION
/// RULE ([`dimension_rule`], in the dimensions that decide the larger of the literal and the reduced bound) and the
/// FULL TEST (the exact reduction, [`crate::dirac_basis::reduce_text`] with full bosonic objects split, and, when it
/// leaves coordinates, the group step [`crate::dirac_basis::vanishes_modulo_group`]); each `(zero, how)` or its
/// refusal, never one in place of the other. Also the bound and the number of coordinates before the group step.
/// (`class` in its leg order, `legs` the class's standard legs the atom was read on; `fields` the dimension rule's
/// prime fields: [`key_zero_tests`] and the direct method's qualification the four fields of `exact::decision_fields`)
#[allow(clippy::type_complexity)]
pub fn text_zero_rules(
    model: &Model,
    class: &[String],
    legs: &[crate::functional::Leg],
    atom: &symbolica::atom::Atom,
    fields: &crate::exact::ZeroFields,
) -> (Res<(bool, String)>, Res<(bool, String)>, Option<(TermBound, usize)>) {
    let literal = crate::dirac_basis::literal_key_bound(atom).map_err(|e| e.to_string());
    let coords = crate::dirac_basis::reduce_text(atom, true).map_err(|e| e.to_string());
    match (&literal, &coords) {
        (Ok(l), Ok(c)) => {
            let b = TermBound::max(*l, crate::dirac_basis::rule1_bound(c));
            let full = if c.is_zero() {
                Ok((true, "the exact reduction: no coordinate".to_owned()))
            } else {
                crate::dirac_basis::vanishes_modulo_group(c, model)
                    .map(|z| (z, format!("the exact reduction ({} coordinates), then the group step", c.0.len())))
                    .map_err(|e| format!("the group step refused: {e}"))
            };
            (dimension_rule(model, class, legs, atom, b, fields), full, Some((b, c.0.len())))
        }
        _ => {
            let why = format!(
                "the bound or the reduction refused: {}",
                [literal.as_ref().err(), coords.as_ref().err()]
                    .into_iter()
                    .flatten()
                    .cloned()
                    .collect::<Vec<_>>()
                    .join("; ")
            );
            (Err(why.clone()), Err(why), None)
        }
    }
}

/// One row of [`key_zero_tests`]: both rules on one atom ([`text_zero_rules`]); a key that carries a declared exact
/// constant is split by channel first ([`zero_test_row_channels`]).
fn zero_test_row(
    model: &Model,
    class: &[String],
    legs: &[crate::functional::Leg],
    atom: &symbolica::atom::Atom,
    order: u32,
    mut row: Value,
) -> Value {
    // a key that carries a declared exact constant (crate::constants): split by channel, each channel tested
    if !crate::constants::in_store(atom).is_empty() {
        return zero_test_row_channels(model, class, legs, atom, order, row);
    }
    let t = std::time::Instant::now();
    row["terms"] = json!(match atom.as_view() {
        symbolica::atom::AtomView::Add(s) => s.iter().count(),
        _ => usize::from(!atom.is_zero()),
    });
    let (dims, full, bound) = text_zero_rules(model, class, legs, atom, &crate::exact::ZeroFields::standard());
    if let Some((b, n)) = bound {
        row["bound"] = bound_json(b);
        row["reduced_coordinates_before_the_group_step"] = json!(n);
    }
    row["dimension_rule"] = match &dims {
        Ok((z, d)) => json!({"zero": z, "dimensions": d}),
        Err(e) => json!({"refused": e}),
    };
    row["full_test"] = match &full {
        Ok((z, by)) => json!({"zero": z, "by": by}),
        Err(e) => json!({"refused": e}),
    };
    row["agree"] = match (&dims, &full) {
        (Ok((a, _)), Ok((b, _))) => json!(a == b),
        _ => Value::Null,
    };
    row["seconds"] = json!(t.elapsed().as_secs_f64());
    row
}

/// [`zero_test_row`] of a key that carries a declared exact constant: the key is split into its channels (each
/// constant admitted at the record's `order`, else refused by name), each channel is tested by both rules (its own row
/// under `channels`), and each rule's verdict is the channels' verdict ([`crate::constants::verdict`]: zero iff every
/// channel is zero, non-zero only with proven independence); a refusal of a rule on any channel is that rule's refusal;
/// the row agrees only if every channel's sub-row agrees ([`channel_row_verdict`]).
fn zero_test_row_channels(
    model: &Model,
    class: &[String],
    legs: &[crate::functional::Leg],
    atom: &symbolica::atom::Atom,
    order: u32,
    mut row: Value,
) -> Value {
    let t = std::time::Instant::now();
    let chans = match crate::constants::channels_at(atom, order) {
        Ok(c) => c,
        Err(e) => {
            let why = format!("the channels of the key refused: {e}");
            row["dimension_rule"] = json!({"refused": why});
            row["full_test"] = json!({"refused": why});
            row["agree"] = Value::Null;
            row["seconds"] = json!(t.elapsed().as_secs_f64());
            return row;
        }
    };
    let mut subs = serde_json::Map::new();
    for (name, part) in &chans {
        subs.insert(name.clone(), zero_test_row(model, class, legs, part, order, json!({})));
    }
    let (d, f, agree, disagreeing) = channel_row_verdict(&subs);
    row["terms"] = json!(match atom.as_view() {
        symbolica::atom::AtomView::Add(s) => s.iter().count(),
        _ => usize::from(!atom.is_zero()),
    });
    row["dimension_rule"] = match &d {
        Ok(z) => json!({"zero": z, "dimensions": "per channel (see channels)"}),
        Err(e) => json!({"refused": e}),
    };
    row["full_test"] = match &f {
        Ok(z) => json!({"zero": z, "by": "per channel (see channels)"}),
        Err(e) => json!({"refused": e}),
    };
    row["agree"] = agree;
    if !disagreeing.is_empty() {
        row["disagreeing_channels"] = json!(disagreeing);
    }
    row["reduced_coordinates_before_the_group_step"] = json!(subs
        .values()
        .filter_map(|r| r["reduced_coordinates_before_the_group_step"].as_u64())
        .sum::<u64>());
    row["channels"] = Value::Object(subs);
    row["seconds"] = json!(t.elapsed().as_secs_f64());
    row
}

/// The verdict of a key row split by channel (`zero_test_row_channels`) from its channel sub-rows (each a
/// `zero_test_row`, keyed by channel name): each rule's verdict is the channels' verdict
/// ([`crate::constants::verdict`]: zero iff every channel is zero, non-zero only with proven independence), a refusal
/// of a rule on any channel being that rule's refusal (naming the channel); and the row AGREES only if EVERY channel's
/// sub-row agrees. A channel whose two rules disagree makes the row a disagreement, its name returned, even where the
/// two aggregate verdicts coincide (a rational channel non-zero by both rules beside a `zeta3` channel zero by one rule
/// and non-zero by the other) and even where another channel refused.
///
/// Returns (the dimension rule's verdict, the full test's verdict, `agree`: `true`, `false` or null when a rule is not
/// decided, the names of the disagreeing channels).
pub fn channel_row_verdict(
    subs: &serde_json::Map<String, Value>,
) -> (Result<bool, String>, Result<bool, String>, Value, Vec<String>) {
    let rule = |field: &str| -> Result<bool, String> {
        let mut v = Vec::new();
        for (name, sub) in subs {
            match sub[field]["zero"].as_bool() {
                Some(z) => v.push((name.as_str(), z)),
                None => return Err(format!("channel {name}: {}", sub[field])),
            }
        }
        crate::constants::verdict(v).map_err(|e| e.to_string())
    };
    let d = rule("dimension_rule");
    let f = rule("full_test");
    let disagreeing: Vec<String> = subs
        .iter()
        .filter(|(_, sub)| sub["agree"] == false)
        .map(|(name, _)| name.clone())
        .collect();
    let agree = if disagreeing.is_empty() {
        match (&d, &f) {
            (Ok(a), Ok(b)) => json!(a == b && subs.values().all(|sub| sub["agree"] == true)),
            _ => Value::Null,
        }
    } else {
        json!(false)
    };
    (d, f, agree, disagreeing)
}

/// The census's FULL zero test per key: the census ([`key_census`]) counts the exact reduction's coordinates BEFORE
/// the group step and does not decide a value; here every key of `records` is decided by both rules of the interim
/// rule as [`crate::dirac_basis::decide_text_zero`] decides them, its steps called one by one so that both verdicts
/// are recorded even where they disagree:
///
/// * the DIMENSION RULE ([`dimension_rule`]): the key's atom (the reader's, in the port's vocabulary on the class's
///   standard legs, as the census and the fits read it) as exact fingerprints, in the dimensions that decide the
///   census's bound of the key (the larger of the literal and the reduced count);
/// * the FULL TEST: the exact reduction ([`crate::dirac_basis::reduce_text`], group factors kept as text) and, when it
///   leaves coordinates, the group step ([`crate::dirac_basis::vanishes_modulo_group`]), which cancels them.
///
/// `by_invariant`: also one row per invariant `j` of each key (`value_j B_j`,
/// [`ClassRecordSource::class_atoms_by_invariant`]). `only_classes` (class leg order) and `only_keys` restrict the
/// rows. A refusal is recorded by name, never dropped; `disagree` names every row whose verdicts differ (a finding).
///
/// # Errors
///
/// A record the reader refuses; a class asked for that no record has.
#[allow(clippy::too_many_arguments)]
pub fn key_zero_tests(
    model: &Model,
    model_text: &str,
    records: &[(String, String)],
    only_classes: Option<&std::collections::BTreeSet<Vec<String>>>,
    only_keys: Option<&std::collections::BTreeSet<(i32, i32)>>,
    by_invariant: bool,
    jobs: usize,
) -> Res<Value> {
    use rayon::prelude::*;
    use symbolica::atom::AtomCore;
    // both rules of every row run on the standard field and the second: a symbolic model is refused
    // at entry, before any record is read
    crate::exact::ZeroFields::standard()
        .check_independent(model.name(), model.is_symbolic())
        .map_err(|e| format!("key_zero_tests: {e}"))?;
    let t0 = std::time::Instant::now();
    let mut src = ClassRecordSource::new(model, model_text).map_err(|e| format!("reader: {e}"))?;
    let mut classes = Vec::new();
    for (path, text) in records {
        let c = src
            .add(text)
            .map_err(|e| format!("{path}: refused by the reader: {e}"))?;
        if only_classes.is_none_or(|o| o.contains(&c)) {
            classes.push((c, path.clone()));
        }
    }
    if let Some(o) = only_classes {
        for c in o {
            if !classes.iter().any(|(x, _)| x == c) {
                return Err(format!(
                    "the class {} has no record here (in this leg order)",
                    c.join(" ")
                ));
            }
        }
    }
    // the units of work: (class, path, legs, key, invariant or the sum, atom)
    let mut units = Vec::new();
    for (c, path) in &classes {
        let name = c.join(" ");
        let legs = crate::functional::standard_legs(model.fields(), c)
            .map_err(|e| format!("class {name}: legs: {e}"))?;
        let (_, by_j) = src
            .class_atoms_by_invariant(c, &legs)
            .map_err(|e| format!("class {name}: key text: {e}"))?;
        let (order, sums) = src
            .class_atoms(c, &legs)
            .map_err(|e| format!("class {name}: key text: {e}"))?;
        for ((r, k), a) in sums {
            if only_keys.is_some_and(|o| !o.contains(&(r, k))) {
                continue;
            }
            units.push((c.clone(), path.clone(), legs.clone(), (r, k), None, a, order));
            if by_invariant {
                for (j, aj) in by_j.get(&(r, k)).into_iter().flatten() {
                    units.push((
                        c.clone(),
                        path.clone(),
                        legs.clone(),
                        (r, k),
                        Some(*j),
                        aj.expand(),
                        order,
                    ));
                }
            }
        }
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(jobs.max(1))
        .build()
        .map_err(|e| e.to_string())?;
    let mut rows: Vec<Value> = pool.install(|| {
        units
            .par_iter()
            .map(|(c, path, legs, (r, k), j, a, order)| {
                let row = json!({"class": c.join(" "), "path": path, "r": r, "k": k,
                    "invariant": j.map_or(json!("all (the key)"), |j| json!(j))});
                zero_test_row(model, c, legs, a, *order, row)
            })
            .collect()
    });
    rows.sort_by(|a, b| {
        (
            a["class"].as_str(),
            a["r"].as_i64(),
            a["k"].as_i64(),
            a["invariant"].as_u64(),
        )
            .cmp(&(
                b["class"].as_str(),
                b["r"].as_i64(),
                b["k"].as_i64(),
                b["invariant"].as_u64(),
            ))
    });
    let at = |r: &Value| {
        format!(
            "{} ({}, {}) {}",
            r["class"].as_str().unwrap_or("?"),
            r["r"],
            r["k"],
            r["invariant"]
        )
    };
    let keys: Vec<&Value> = rows.iter().filter(|r| r["invariant"].is_string()).collect();
    let count = |v: &[&Value], f: &dyn Fn(&Value) -> bool| v.iter().filter(|r| f(r)).count();
    let all: Vec<&Value> = rows.iter().collect();
    Ok(json!({
        "schema": "gamma5.mu_ladder.key_zero_tests/1",
        "decision_fields": crate::exact::decision_fields_text(),
        "rule": "per key (and with by_invariant per invariant j): the dimension rule (exact fingerprints, 3 samples, in the decision fields of exact::decision_fields: the standard pair and two independent primes, zero only if all say zero, a disagreement refused by name (FieldsDisagree), the even dimensions from 4, 6, 8 that decide the census's bound of the key: max of dirac_basis::literal_key_bound and dirac_basis::rule1_bound of reduce_text; orders::decides) and the full test (dirac_basis::reduce_text with the group step dirac_basis::vanishes_modulo_group), the steps of dirac_basis::decide_text_zero called one by one; agree = both decided and equal",
        "class_records": records.len(),
        "classes_tested": classes.len(),
        "keys": keys.len(),
        "rows": rows.len(),
        "agree": count(&all, &|r| r["agree"] == true),
        "zero_by_both": count(&all, &|r| r["agree"] == true && r["full_test"]["zero"] == true),
        "non_zero_by_both": count(&all, &|r| r["agree"] == true && r["full_test"]["zero"] == false),
        "keys_zero_by_both": count(&keys, &|r| r["agree"] == true && r["full_test"]["zero"] == true),
        "keys_non_zero_by_both": count(&keys, &|r| r["agree"] == true && r["full_test"]["zero"] == false),
        "zero_only_after_the_group_step": rows.iter().filter(|r| r["full_test"]["zero"] == true && r["reduced_coordinates_before_the_group_step"].as_u64().unwrap_or(0) > 0).map(at).collect::<Vec<_>>(),
        "disagree": rows.iter().filter(|r| r["agree"] == false).map(|r| match r["disagreeing_channels"].as_array() {
            Some(c) => format!("{} (the channels {})", at(r), c.iter().filter_map(Value::as_str).collect::<Vec<_>>().join(", ")),
            None => at(r),
        }).collect::<Vec<_>>(),
        "refused": rows.iter().filter(|r| r["agree"].is_null()).map(|r| format!("{}: dimension rule {}; full test {}", at(r), r["dimension_rule"], r["full_test"])).collect::<Vec<_>>(),
        "per_row": rows,
        "seconds": t0.elapsed().as_secs_f64(),
    }))
}

// ============================================================================================ 2. the order-L step

use std::collections::BTreeSet;

pub use super::binding::{BindingInput, BindingKind, BoundRecords, VerifiedBinding};
use crate::group_plan::plan3::{ClassStatus, Plan3, ProofContext};
use crate::group_plan::vertex_cut::{VertexCut, WRONG_CAMPAIGN};
use crate::laurent_data::{LaurentData, LaurentSource};
use crate::matching::{ClassData, OrderContext};
use crate::order_loop::{
    BasesPaths, FunctionalOrder, Restoring, admit_lower_store, fit_order, loop_order_step_solving,
    read_context_digested,
};
use crate::orders::{
    ClassKeyBound, ClassSelection, FitOptions, KeyTextData, LocalMatch, fit_classes, run_classes,
};
use crate::remainders::ClassKey;
use crate::store::OrderStore;
use crate::tree_side::{TreeSeries, tree_series};

fn canon(mut c: Vec<String>) -> Vec<String> {
    c.sort();
    c
}

/// A source of class data with the classes PROVED EMPTY by the run's plan (status `proved empty`, the proof re-run
/// at admission: [`Plan3::verify_proofs`]) stated as zero data; every other class is the inner source's. Only the
/// step's empty-class rule ([`settle_classes`]) puts a class here (an empty enumeration alone is never a computed
/// zero; a class the plan refused is refused, never zero).
pub(crate) struct WithProvedEmpty<'a> {
    /// The class records (or another source).
    pub(crate) inner: &'a dyn LaurentSource,
    /// The classes proved empty (class leg order).
    pub(crate) empty: Vec<Vec<String>>,
    /// The order of the data.
    pub(crate) order: u32,
}

impl LaurentSource for WithProvedEmpty<'_> {
    fn has_key_text(&self) -> bool {
        self.inner.has_key_text()
    }

    fn form(&self) -> Result<crate::direct::DataForm, crate::matching::MatchingError> {
        self.inner.form()
    }

    fn classes(&self) -> Vec<Vec<String>> {
        let mut v = self.inner.classes();
        v.extend(self.empty.iter().cloned());
        v
    }

    fn laurent(
        &self,
        class: &[String],
        fp: &crate::fingerprint::Fingerprinter,
        names: &[String],
        samples: &crate::fingerprint::Samples,
    ) -> Result<crate::laurent_data::ParametricLaurent, crate::matching::MatchingError> {
        if self.empty.iter().any(|c| c.as_slice() == class) {
            // zero data of the records' form: a proved-empty class of a direct run is direct zero data whose
            // constant is certified (the class has no graph: its sum, constant included, is zero by the proof
            // re-run at admission)
            let form = match self.inner.form()? {
                crate::direct::DataForm::Direct { option, space, .. } => crate::direct::DataForm::Direct {
                    option,
                    constant: crate::direct::DirectCertificate::Complete,
                    space,
                },
                t @ crate::direct::DataForm::Tagged => t,
            };
            return Ok(crate::laurent_data::ParametricLaurent::zero_of(
                form,
                self.order,
                fp.field().clone(),
                samples.n(),
            ));
        }
        self.inner.laurent(class, fp, names, samples)
    }
}

/// The classes of the step, settled against the run's plan /3.
#[derive(Clone, Debug, Default)]
pub struct Settled {
    /// Per ghost number the fit classes with a class record (class leg order).
    pub kept: [Vec<Vec<String>>; 2],
    /// The fit classes without a record that the plan PROVES empty: (class, route).
    pub proved_empty: Vec<(Vec<String>, String)>,
    /// The fit classes the run's stage scope drops (no record read, none expected): (class, stage). Empty under
    /// `full`.
    pub out_of_scope: Vec<(Vec<String>, String)>,
}

/// The plan's rows against the model's enumeration of classes, ONE TO ONE: every enumerated class (`every[g]`, in the
/// enumerator's leg order) has EXACTLY one row whose class is it (the identity of a physical class is the multiset of
/// its fields, never the row's name or id), and that row lists the fields in the enumerator's leg order; no row is for
/// a class the enumeration does not have. Checked on the whole plan BEFORE any row is looked up, so the order of the
/// rows decides nothing. Returns per enumerated class its row.
///
/// # Errors
///
/// Every `DuplicateRow` (two or more rows for one class, all named, whatever their order), `MissingRow`,
/// `RowLegOrder`, `RowNotEnumerated` (and `DuplicateEnumeration`), by name, all at once.
pub fn plan_rows<'p>(
    every: [&[Vec<String>]; 2],
    plan: &'p Plan3,
) -> Res<BTreeMap<Vec<String>, &'p crate::group_plan::plan3::Plan3Class>> {
    let mut by_identity: BTreeMap<Vec<String>, Vec<&crate::group_plan::plan3::Plan3Class>> =
        BTreeMap::new();
    for c in &plan.classes {
        by_identity
            .entry(canon(c.class_fields.clone()))
            .or_default()
            .push(c);
    }
    let mut out = BTreeMap::new();
    let mut bad = Vec::new();
    let mut enumerated = BTreeSet::new();
    for e in every.iter().flat_map(|x| x.iter()) {
        let key = canon(e.clone());
        let name = e.join(" ");
        if !enumerated.insert(key.clone()) {
            bad.push(format!(
                "DuplicateEnumeration: the model's enumeration lists {name} twice"
            ));
            continue;
        }
        match by_identity.get(&key).map(Vec::as_slice) {
            None | Some([]) => bad.push(format!(
                "MissingRow: the enumerated class {name} has no row in the plan"
            )),
            Some([r]) => {
                if r.class_fields == *e {
                    out.insert(e.clone(), *r);
                } else {
                    bad.push(format!(
                        "RowLegOrder: the row {} lists the class in the leg order {}, the model's enumeration in {name} (refused, never reordered)",
                        r.id,
                        r.class_fields.join(" ")
                    ));
                }
            }
            Some(rs) => bad.push(format!(
                "DuplicateRow: the class {name} has {} rows in the plan: {} (refused whatever their order)",
                rs.len(),
                rs.iter()
                    .map(|r| format!(
                        "{} ({})",
                        r.id,
                        r.status.map_or("pending", ClassStatus::as_str)
                    ))
                    .collect::<Vec<_>>()
                    .join(", ")
            )),
        }
    }
    for (key, rs) in &by_identity {
        if !enumerated.contains(key) {
            for r in rs {
                bad.push(format!(
                    "RowNotEnumerated: the row {} is for the class {} that the model's enumeration does not have",
                    r.id,
                    r.class_fields.join(" ")
                ));
            }
        }
    }
    if bad.is_empty() {
        Ok(out)
    } else {
        Err(format!(
            "the plan's rows against the model's enumeration (one row per class) refused: {}",
            bad.join("; ")
        ))
    }
}

/// Settles every fit class of the model's enumeration (`every[g]`, class leg order) against the class records read
/// (`have`) and the run's plan /3 (proofs re-run by the caller). First the plan's rows are matched one to one with
/// the enumeration ([`plan_rows`]: no duplicate, missing or foreign row, every row in the enumerator's leg order);
/// a record is then joined to its row by the class's full ordered identity (the record's legs in the row's order,
/// else `LegOrder`). THE PLAN DECIDES, for every class, whether a record exists or not: `generated` needs its
/// record (in this leg order); `proved empty` takes zero data by its route and admits NO record; `refused` or
/// pending stops the step, a record does not override it. Refused, every one named at once: a class the plan
/// refused (`RefusedClass`, with or without a record), a record of a class the plan proves empty
/// (`RecordForEmptyClass`), a class the plan generated without a record (`MissingClass`), a record in another leg
/// order (`LegOrder`), a fit class absent from the plan or pending (`NotInPlan`), a record of a class that is no
/// fit class (`ExtraRecord`).
///
/// # Errors
///
/// The list of refusals above.
pub fn settle_classes(
    every: [&[Vec<String>]; 2],
    have: &BTreeSet<Vec<String>>,
    plan: &Plan3,
) -> Res<Settled> {
    settle_classes_in(every, have, plan, crate::group_plan::StageScope::Full)
}

/// [`settle_classes`] for a run of the stage scope `scope` (THE stage filter): the plan's rows are still matched one
/// to one with the WHOLE enumeration (C10 (a)); a class whose row the scope drops is not settled (no record
/// expected; one given is refused `RecordOutOfScope`) and is listed in [`Settled::out_of_scope`] with its stage.
/// Under `full` this IS [`settle_classes`].
///
/// # Errors
///
/// [`settle_classes`]'s, `RecordOutOfScope`, and the scope's refusals on a row without a stage.
pub fn settle_classes_in(
    every: [&[Vec<String>]; 2],
    have: &BTreeSet<Vec<String>>,
    plan: &Plan3,
    scope: crate::group_plan::StageScope,
) -> Res<Settled> {
    let rows = plan_rows(every, plan)?;
    let mut out = Settled::default();
    let mut bad = Vec::new();
    // one record per class identity: two records of one class (in two leg orders) are refused, never one dropped
    let mut have_canon: BTreeMap<Vec<String>, Vec<String>> = BTreeMap::new();
    for c in have {
        if let Some(prev) = have_canon.insert(canon(c.clone()), c.clone()) {
            bad.push(format!(
                "DuplicateRecord: the class {} has two class records, in the leg orders {} and {} (refused)",
                canon(c.clone()).join(" "),
                prev.join(" "),
                c.join(" ")
            ));
        }
    }
    for (g, classes) in every.iter().enumerate() {
        for c in *classes {
            let name = c.join(" ");
            let record = have_canon.get(&canon(c.clone()));
            let Some(p) = rows.get(c) else {
                bad.push(format!(
                    "NotInPlan: fit class {name} is not in the run's plan /3{}",
                    if record.is_some() {
                        " (a record of it was given)"
                    } else {
                        ""
                    }
                ));
                continue;
            };
            match scope.admits(p.stage.as_deref()) {
                Ok(true) => {}
                Ok(false) => {
                    let stage = p.stage.clone().unwrap_or_default();
                    if record.is_some() {
                        bad.push(format!(
                            "RecordOutOfScope: ghost {g}: {name} is of stage {stage}, outside the stage scope {scope}, and a class record of it was given (refused)"
                        ));
                    } else {
                        out.out_of_scope.push((c.clone(), stage));
                    }
                    continue;
                }
                Err(e) => {
                    bad.push(format!("{name}: {e}"));
                    continue;
                }
            }
            match p.status {
                Some(ClassStatus::Generated) => match record {
                    Some(h) if h == c => out.kept[g].push(c.clone()),
                    Some(h) => bad.push(format!(
                        "LegOrder: the record of {name} lists its legs in the order {}, its plan row {} in {name} (refused, never reordered)",
                        h.join(" "),
                        p.id
                    )),
                    None => bad.push(format!(
                        "MissingClass: ghost {g}: {name} is generated in the run's plan ({} graphs) and has no class record (refused, never zero)",
                        p.total().unwrap_or(0)
                    )),
                },
                Some(ClassStatus::ProvedEmpty) => {
                    if record.is_some() {
                        bad.push(format!(
                            "RecordForEmptyClass: ghost {g}: {name} is proved empty in the run's plan and a class record of it was given (the plan does not list it as computed: refused)"
                        ));
                        continue;
                    }
                    let route = p
                        .proof
                        .as_ref()
                        .and_then(|x| x["route"].as_str())
                        .unwrap_or("?")
                        .to_owned();
                    out.proved_empty.push((c.clone(), route));
                }
                Some(ClassStatus::Refused) => {
                    let (n, d) = p.refusal.as_ref().map_or(("?".to_owned(), String::new()), |r| {
                        (r.name.clone(), r.detail.clone())
                    });
                    bad.push(format!(
                        "RefusedClass: ghost {g}: {name} is refused in the run's plan ({n}: {}){}: never taken as zero, never read (refused)",
                        d.chars().take(160).collect::<String>(),
                        if record.is_some() { "; a class record of it was given and is refused with it" } else { ": no data and no proof of vanishing" }
                    ));
                }
                None => bad.push(format!("NotInPlan: {name} is pending in the run's plan")),
            }
        }
    }
    let fitted: BTreeSet<Vec<String>> = every
        .iter()
        .flat_map(|e| e.iter().cloned().map(canon))
        .collect();
    for c in have {
        if !fitted.contains(&canon(c.clone())) {
            bad.push(format!(
                "ExtraRecord: a class record of {} that is no fit class of the model",
                c.join(" ")
            ));
        }
    }
    if bad.is_empty() {
        Ok(out)
    } else {
        Err(format!(
            "{} classes refused by the step's class rule: {}",
            bad.len(),
            bad.join("; ")
        ))
    }
}

/// THE PIN: two model files (a component model and the run model that goes with it) that are admitted WITHOUT a
/// publication receipt, by the full sha256 of each. It admits these two only, for replays and comparisons; any other
/// pair needs the receipt and the value check of the model admission. The two are the fixtures
/// `rigid_su2/model_order2_minimal.json.gz` and `multiplet/sm1f_multiplet_exact_rank.json.gz` (unpacked). The pin is
/// reachable from no argument, file or environment: [`check_publication`] compares the
/// bytes it is given with these two digests and nothing else.
pub const R_PIN: &[(&str, &str)] = &[
    // the component model
    (
        "component_model",
        "fdd4a0d8bf93d6703434a1668c15847a603f9e8825a72644a2c9b09d80b50235",
    ),
    // the run model
    (
        "run_model",
        "829a8ed517ee4cb1d89a1c85c6922de31c3320da7d3756829a8d8c819066f5ae",
    ),
];

/// The refusal of a component model without its receipt that is no pinned file.
const RECEIPT_MISSING: &str = "ReceiptMissing: the component model needs its publication receipt (the writer's verified invocation bound to the final bytes); without one only the two model files whose digests this program pins are admitted, and this is neither (refused)";

/// What admits the component model's bytes as PUBLISHED.
#[derive(Clone, Debug)]
pub struct Publication {
    /// The component model's final sha256 (the receipt's file, or the pinned digest).
    pub component_sha256: String,
    /// The publication receipt, checked. `None`: the pin admits the two files.
    pub receipt: Option<crate::writer::receipt::CheckedReceipt>,
}

impl Publication {
    /// The report's members `receipt` and `pin`: exactly one of them is not null.
    fn report(&self, comparison_input_sha256: &str) -> (Value, Value) {
        match &self.receipt {
            Some(r) => (
                json!({"sha256": r.receipt_sha256, "file": r.file, "invocation": r.invocation,
                       "same_composition_as_the_comparison_writing":
                           r.invocation["input_sha256"].as_str() == Some(comparison_input_sha256)}),
                Value::Null,
            ),
            None => (
                Value::Null,
                json!({"run": "R", "digests": R_PIN.iter().map(|(n, d)| json!({"file": n, "sha256": d})).collect::<Vec<_>>(),
                       "rule": "the pinned digests admit these two model files without a receipt; M13 checks the values"}),
            ),
        }
    }
}

/// Whether the two texts are the two pinned model files, byte for byte ([`R_PIN`]).
pub fn is_r(component_model_text: &str, run_model_text: &str) -> bool {
    let pinned = |name: &str| R_PIN.iter().find(|(n, _)| *n == name).map(|(_, d)| *d);
    let sha = |t: &str| crate::certificate::sha256_hex(t.as_bytes());
    pinned("component_model") == Some(sha(component_model_text).as_str())
        && pinned("run_model") == Some(sha(run_model_text).as_str())
}

/// The component model's PUBLICATION. With a receipt: its check ([`crate::writer::receipt::check_receipt`], form
/// `component`, published from the gated text itself, its invocation's producers' fields among `producers`). Without
/// one: the pin ([`R_PIN`]) must hold for BOTH files.
///
/// # Errors
///
/// `ModelAdmission (receipt): …` naming the defect of a receipt; `ReceiptMissing: …` for files that are not the
/// pinned ones and have no receipt.
pub fn check_publication(
    component_model_text: &str,
    run_model_text: &str,
    component_receipt: Option<&str>,
    producers: &[u64],
) -> Res<Publication> {
    let Some(component_receipt) = component_receipt else {
        return if is_r(component_model_text, run_model_text) {
            Ok(Publication {
                component_sha256: crate::certificate::sha256_hex(component_model_text.as_bytes()),
                receipt: None,
            })
        } else {
            Err(RECEIPT_MISSING.into())
        };
    };
    let receipt = crate::writer::receipt::check_receipt(
        component_receipt,
        "component",
        component_model_text.as_bytes(),
    )
    .map_err(|e| format!("ModelAdmission (receipt): {e}"))?;
    if !receipt.file["made_by"].is_null() {
        return Err("ModelAdmission (receipt): ReceiptRefused: the component model is not published from the writer's gated text itself (refused)".into());
    }
    if let Some(f) = receipt
        .producer_fields
        .iter()
        .find(|f| !producers.contains(f))
    {
        return Err(format!(
            "ModelAdmission (receipt): the publication's decisions used the producers' field {f}, not among the fields bound to this admission {producers:?} (refused)"
        ));
    }
    Ok(Publication {
        component_sha256: receipt.file_sha256.clone(),
        receipt: Some(receipt),
    })
}

/// The admission of the run's model against the lower store (the class-record route's analogue of the component
/// route's `sets.admission`), in two computed steps:
///
/// - (A) the COMPONENT model file written from the lower store ([`crate::writer::full_store`],
///   [`crate::writer::insertion_model`] in the component layout) against the run's component model file
///   `component_model_text`, rule group by rule group by vertex value ([`crate::model_values::compare`]: D = 4, 6, 8,
///   two seeds, momenta with sum zero: "equal by value at conserved momenta"; the native store and the run's model may
///   differ by momentum-routing terms);
/// - (B) when the run's model `run_model_text` is a multiplet model (it has the index-model block): rung M1
///   ([`crate::multiplet_check::m1`]) of the run's model against that component model, exact (every component rule
///   paired with a rule of the multiplet model and equal on every SU(2) tuple, an unpaired one zero by value). A
///   component run's model must be the component model itself (same bytes).
///
/// Why two steps: `model_values::compare` does not read a multiplet file (the index-model block's label heads, RUN
/// on the run's model: "colour head lab"), and writing the multiplet layout takes minutes; (A) and (B) together say
/// that the run's multiplet model is the model of the lower store by value at conserved momenta.
///
/// `producers`: the producers' fields of the lower store (the union of its chain's windows, [`producer_union`]), bound
/// to THIS call for its whole duration ([`crate::certificate::bind_producers`]): the writer's decisions and M13's
/// records carry them, whatever another call binds meanwhile; the report states them.
///
/// `component_receipt`: the component model's publication receipt ([`crate::writer::receipt`]), checked FIRST against
/// the supplied bytes ([`crate::writer::receipt::check_receipt`], form `component`, published from the gated text
/// itself), its invocation's producers' fields among `producers`; M13 then checks that the texts it compares are the
/// final bytes (the comparison writing's gated text, the receipt's final bytes). A receipt binds; it proves no value:
/// (A) compares the values. `None` admits the two pinned model files only, by [`R_PIN`] ([`check_publication`]); M13
/// then checks the values as for any run.
///
/// # Errors
///
/// `ModelAdmission (receipt)` naming the defect; `ForeignModel` (A or B) with the failures; the writer's and
/// readers' refusals.
pub fn admit_run_model(
    model: &Model,
    lower: &OrderStore,
    run_model_text: &str,
    component_model_text: &str,
    component_receipt: Option<&str>,
    producers: &[u64],
) -> Res<Value> {
    let _producers = crate::certificate::bind_producers(producers);
    // The supplied component model is the FINAL bytes of a verified writer's publication; or the two
    // pinned model files, by the pin
    let publication = check_publication(
        component_model_text,
        run_model_text,
        component_receipt,
        producers,
    )?;
    let t0 = std::time::Instant::now();
    let sub = crate::writer::full_store(model, lower)
        .map_err(|e| format!("ModelAdmission: the lower store: {e}"))?;
    admit_written(
        model,
        sub,
        run_model_text,
        component_model_text,
        Some(&publication),
        t0,
        ADMISSION_RULE,
    )
}

/// The rule text of the model admission of the tagged step.
const ADMISSION_RULE: &str = "(A) the component model written from the lower store (writer::full_store, layout component) against the run's component model, rule group by rule group by vertex value at D = 4, 6, 8, seeds 1, 2, momenta with sum zero (model_values::compare); (B) the run's multiplet model against that component model by rung M1 (multiplet_check::m1)";

/// The rule text of the model admission of the DIRECT step.
const DIRECT_ADMISSION_RULE: &str = "(A) the component model written from the DIRECT composition of the lower store (writer::full_store without hatDelta1, E1, Lambda1, deltaS1_eta, with the source a1 = a^(1) from the action: direct_sources::direct_store, layout component) against the run's component model, rule group by rule group by vertex value at D = 4, 6, 8, seeds 1, 2, momenta with sum zero (model_values::compare); (B) the run's multiplet model against that component model by rung M1 (multiplet_check::m1)";

/// [`admit_run_model`] of a DIRECT run (for the direct insertion model): the component model is written from the
/// direct composition of the lower store ([`crate::direct_sources::direct_store`] of [`crate::writer::full_store`]
/// with `a^(1)` computed from the lower store through `eps^2`; an explicit `eps^n` term is refused there), then the
/// same comparisons (A) and (B).
///
/// Kept ONLY as reference until the older path is deleted: no run and no binary reaches it (its one caller is a
/// test); it takes NO publication check and binds NO producers' fields, so where the M13 needs them it refuses by
/// the name (fail closed: [`m13_in_family`]'s `ProducerFieldsMissing` without a binding); its report writes
/// `receipt` and `pin` as null.
///
/// # Errors
///
/// As [`admit_run_model`]; the source's and the direct store's refusals.
pub fn admit_run_model_direct(
    model: &Model,
    lower: &OrderStore,
    run_model_text: &str,
    component_model_text: &str,
) -> Res<Value> {
    let t0 = std::time::Instant::now();
    // the composition contract (entries of the order-1 composition only, nothing of loop order >= 2: a2 is not built)
    // is ONE, inside direct_sources::direct_store, shared with the source step
    let full = crate::writer::full_store(model, lower)
        .map_err(|e| format!("ModelAdmission: the lower store: {e}"))?;
    let a1 = crate::direct_sources::sources_a1(model, lower, 2)
        .map_err(|e| format!("ModelAdmission: the direct source: {e}"))?;
    let sub = crate::direct_sources::direct_store(model, &full, &a1)
        .map_err(|e| format!("ModelAdmission: the direct store: {e}"))?;
    // no publication: the R path's report writes `receipt` and `pin` as null
    admit_written(model, sub, run_model_text, component_model_text, None, t0, DIRECT_ADMISSION_RULE)
}

/// M13's writing and comparisons, shared by [`admit_run_model`] (`publication` given: the component model's FINAL
/// bytes are its publication's) and [`admit_run_model_direct`] (`None`: no publication check; the component model's
/// final sha256 is its own, and the report's `receipt` and `pin` are null).
fn admit_written(
    model: &Model,
    sub: OrderStore,
    run_model_text: &str,
    component_model_text: &str,
    publication: Option<&Publication>,
    t0: std::time::Instant,
    rule: &str,
) -> Res<Value> {
    let opts = crate::writer::index_rules::layout_options(model, "component")
        .map_err(|e| format!("ModelAdmission: {e}"))?;
    // the comparison model's writing: its decisions verified by the writer's gate, the invocation bound to the
    // text compared
    let written = crate::writer::insertion_model(model, &sub, &opts)
        .map_err(|e| format!("ModelAdmission: writer: {e}"))?;
    let text = written.json_text();
    if written.certificate.invocation.result_sha256
        != crate::certificate::sha256_hex(text.as_bytes())
    {
        return Err(
            "ModelAdmission (A): the writer's certificate is not bound to the written model (refused)".into(),
        );
    }
    let written_seconds = t0.elapsed().as_secs_f64();
    let mj: Value = serde_json::from_str(component_model_text)
        .map_err(|e| format!("ModelAdmission: the run's component model: {e}"))?;
    let run: Value = serde_json::from_str(run_model_text)
        .map_err(|e| format!("ModelAdmission: the run's model: {e}"))?;
    let t = std::time::Instant::now();
    // M13 (A) reads the two texts itself; a failing group is its refusal (`ForeignModel (A)`). With the final
    // hashes they must have
    let component_final = publication.map_or_else(
        || crate::certificate::sha256_hex(component_model_text.as_bytes()),
        |p| p.component_sha256.clone(),
    );
    let mut m13 = m13_in_family(
        &text,
        &written.certificate.invocation.result_sha256,
        component_model_text,
        &component_final,
    )?;
    m13.writer = written.certificate.invocation.to_json();
    let c = &m13.first;
    let a_seconds = t.elapsed().as_secs_f64();
    let multiplet = crate::index_model::model_fingerprint(&run).is_some();
    let t = std::time::Instant::now();
    let b = if multiplet {
        admit_multiplet_by_m1(model, &run, &mj)?
    } else {
        if run_model_text != component_model_text {
            return Err("ForeignModel (B): a component run's model must be the component model given (refused)".into());
        }
        json!("the run's model is the component model itself (same bytes)")
    };
    // stated, not decided: whether the publication's writing had the comparison writing's composition
    let (receipt, pin) = publication.map_or((Value::Null, Value::Null), |p| {
        p.report(&written.certificate.invocation.input_sha256)
    });
    Ok(json!({
        "rule": rule,
        "written_component_sha256": crate::group_graphs::sha256_hex(text.as_bytes()),
        "component_model_sha256": crate::group_graphs::sha256_hex(component_model_text.as_bytes()),
        "run_model_sha256": crate::group_graphs::sha256_hex(run_model_text.as_bytes()),
        "producer_fields": crate::certificate::producer_fields(),
        "receipt": receipt,
        "pin": pin,
        "A": {"statement": c.statement, "comparisons": c.compared(), "nonzero": c.nonzero(), "groups_written": c.groups_a,
              "groups_component_model": c.groups_b, "per_operator": c.per_operator, "failures": 0,
              "family": m13.family, "groups_certified": m13.records, "records_sha256": m13.records_sha256,
              "writer": m13.writer},
        "B": b,
        "seconds": {"written": written_seconds, "A": a_seconds, "B": t.elapsed().as_secs_f64(), "total": t0.elapsed().as_secs_f64()},
    }))
}

/// What [`m13_in_family`] found when it ADMITS: the comparison in the family's first field (for the report's counts;
/// no failure: a failing group is a refusal), the family, the number and digest of the verified group records, and
/// the writer's invocation record.
pub struct M13Family {
    /// The comparison in the first field of the family.
    pub first: crate::model_values::Comparison,
    /// The family: (name, prime) per field.
    pub family: Vec<(String, u64)>,
    /// The group records verified.
    pub records: usize,
    /// Their sha256 ([`crate::certificate::records_sha256`]).
    pub records_sha256: String,
    /// The writer's invocation record of the written model (its decisions verified), as JSON.
    pub writer: Value,
}

/// The ONE domain of certified M13 (A): D = 4, 6, 8; seeds 1, 2; the union of all groups of the two files (no
/// operator chosen, not only the groups of one file). No caller chooses it ([`m13_in_family`] takes none).
pub const M13_SCOPE: crate::model_values::Scope<'static> = crate::model_values::Scope {
    dims: &[4, 6, 8],
    seeds: &[1, 2],
    operators: None,
    groups_of_a: false,
};

/// Step (A)'s comparison AT ITS BOUNDARY (`Boundary::ModelValues`): the two files compared in every field of the
/// companion family ([`crate::model_values::compare_in_family`]); the CONSUMER computes the obligations (every group of
/// either file, [`crate::model_values::compared_groups`]) before the comparison; one record per group (equal in every
/// field: holds; unequal in every field: fails; the fields disagreeing: refused `FieldsDisagree`), verified with the
/// bound inputs' producers' fields and a replay of each operand from the two files.
///
/// The two files are parsed HERE from the texts whose sha256 the records bind (`a_text`: the comparison model's text,
/// `mj_text`: the run's component model's), so no parsed value can stand for other bytes; and `Ok` means ADMITTED: a
/// failing group (the gate's `CheckFails` with failures in the family's first field) is returned as the refusal
/// `ForeignModel (A)` naming the failing groups, never as a value a caller could take for success.
///
/// `a_sha256` and `mj_sha256` are the FINAL hashes the two texts must have (the comparison writing's gated text, the
/// component model's final bytes as its publication receipt names them); a text with another sha256 is refused before
/// anything is compared.
///
/// The ONE certified entry of M13 (A), on the fixed domain [`M13_SCOPE`]; every field's comparison must carry the
/// evidence of a visit of every obligation ([`crate::model_values::Comparison::check_visits`]) before any record is
/// made, and a group that was not examined is never equal ([`crate::model_values::FamilyComparison::outcomes`]).
///
/// # Errors
///
/// `ForeignModel (A)`; `ModelAdmission (A)` naming the refusal (a text that is not its final bytes, a text that is not
/// JSON, a defect of the evidence); `StrayRest`: a record of another scope written inside the call.
pub fn m13_in_family(
    a_text: &str,
    a_sha256: &str,
    mj_text: &str,
    mj_sha256: &str,
) -> Res<M13Family> {
    // The one domain, chosen by no caller
    let scope = &M13_SCOPE;
    use crate::certificate::{
        self, Boundary, Disposition, Identity, Operand, RefusalName, Verdict,
    };
    let _one = certificate::exclusive();
    let producers = certificate::producer_fields().ok_or_else(|| {
        "ProducerFieldsMissing: M13 (A): the producers' fields of the models' inputs are not declared (refused)"
            .to_owned()
    })?;
    // The call's rest refuses at its source (`finish`); the in-call plant's site
    let in_call =
        certificate::ScopeGuard::hold_bound_at(certificate::CallSite::M13InFamily, &producers);
    // M13 checks the final hashes
    for (what, text, want) in [
        ("the comparison model", a_text, a_sha256),
        ("the run's component model", mj_text, mj_sha256),
    ] {
        let got = certificate::sha256_hex(text.as_bytes());
        if got != want {
            return Err(format!(
                "ModelAdmission (A): {what}'s bytes (sha256 {got}) are not its final bytes (sha256 {want}) (refused)"
            ));
        }
    }
    // The files read from the very bytes the records bind
    let a: Value = serde_json::from_str(a_text)
        .map_err(|e| format!("ModelAdmission (A): the comparison model: {e}"))?;
    let mj: Value = serde_json::from_str(mj_text)
        .map_err(|e| format!("ModelAdmission (A): the run's component model: {e}"))?;
    let (a, mj) = (&a, &mj);
    let (sa, sb) = (
        certificate::sha256_hex(a_text.as_bytes()),
        certificate::sha256_hex(mj_text.as_bytes()),
    );
    let scope_id = certificate::sha256_hex(format!("m13a|{sa}|{sb}").as_bytes());
    // the obligations: from the two files, before the comparison
    let keys = crate::model_values::compared_groups(a, mj, scope)
        .map_err(|e| format!("ModelAdmission (A): the groups: {e}"))?;
    let identity = |k: &(String, Vec<String>)| {
        let mut i = Identity::new(
            Boundary::ModelValues,
            &scope_id,
            "M13 (A)",
            "model_values",
            &k.1,
        );
        i.key = k.0.clone();
        i
    };
    let operand_text = |k: &(String, Vec<String>)| format!("{}|{:?}|{sa}|{sb}", k.0, k.1);
    let obligations: Vec<Identity> = keys.iter().map(identity).collect();
    let replays: std::collections::HashMap<Identity, String> = keys
        .iter()
        .map(|k| {
            (
                identity(k),
                certificate::sha256_hex(operand_text(k).as_bytes()),
            )
        })
        .collect();
    let fc = crate::model_values::compare_in_family(a, mj, scope)
        .map_err(|e| format!("ModelAdmission (A): compare: {e}"))?;
    let samples = format!(
        "D = {:?}, seeds {:?}, momenta with sum zero",
        scope.dims, scope.seeds
    );
    // The evidence of a visit per obligation, in every field, before any record
    for (name, _, c) in &fc.per_field {
        c.check_visits(&keys)
            .map_err(|e| format!("ModelAdmission (A): the field {name}: {e}"))?;
    }
    for (k, equal) in fc.outcomes(&keys) {
        let id = identity(&k);
        if certificate::plant_skips(&id) {
            continue; // the qualification plant of an unrecorded group only (never set in production)
        }
        let verdict = if equal.iter().all(|x| *x) {
            Verdict::Holds
        } else if equal.iter().all(|x| !*x) {
            Verdict::Fails
        } else {
            Verdict::Refused {
                name: RefusalName::FieldsDisagree,
                detail: format!("the fields of the companion family disagree on {k:?}: {equal:?}"),
            }
        };
        let disposition = if verdict == Verdict::Holds {
            Disposition::Admitted
        } else {
            Disposition::Published
        };
        certificate::certify_family(
            id,
            "the group's vertex values are equal in the two files",
            disposition,
            verdict,
            Some(Operand::of_text(
                &operand_text(&k),
                &[sa.clone(), sb.clone()],
            )),
            &equal,
            scope.dims,
            &samples,
        );
    }
    let records = in_call.finish(&scope_id).map_err(|e| e.to_string())?;
    let replay = |c: &certificate::Certificate| replays.get(&c.identity).cloned();
    let first = fc
        .per_field
        .first()
        .map(|(_, _, c)| c.clone())
        .ok_or("ModelAdmission (A): an empty family")?;
    // `Ok` only when every group holds; a first-field `CheckFails` is the refusal `ForeignModel (A)`
    match certificate::verify(&obligations, &[], &records, &producers, &replay, true) {
        Ok(_) if first.failures.is_empty() => {}
        Ok(_) => {
            return Err(format!(
                "ModelAdmission (A): certificate: the records hold where the family's first field fails ({} failures) (refused)",
                first.failures.len()
            ));
        }
        Err(e) if e.name == RefusalName::CheckFails && !first.failures.is_empty() => {
            return Err(format!(
                "ForeignModel (A): the run's component model is not the model of the lower store by value ({} of {} comparisons fail in {} groups; groups {:?}; first: {}) (refused; the certificate: {})",
                first.failures.len(),
                first.compared(),
                first.failed_keys.len(),
                first.failed_keys.iter().take(8).collect::<Vec<_>>(),
                first
                    .failures
                    .iter()
                    .take(3)
                    .cloned()
                    .collect::<Vec<_>>()
                    .join(" | "),
                e.name
            ));
        }
        Err(e) => return Err(format!("ModelAdmission (A): certificate: {e}")),
    }
    Ok(M13Family {
        first,
        family: fc
            .per_field
            .iter()
            .map(|(n, p, _)| (n.clone(), *p))
            .collect(),
        records: records.len(),
        records_sha256: certificate::records_sha256(&records),
        writer: Value::Null,
    })
}

/// Step (B) of [`admit_run_model`]: the run's MULTIPLET model `run` against the run's component model `mj` by rung M1
/// ([`crate::multiplet_check::m1`], exact: every component rule paired with a multiplet rule and equal on every SU(2)
/// tuple, an unpaired one zero by value). Inside the entry this step cannot be reached by a plant (the run's model is
/// pinned by the plan and the records, and a changed component model fails step (A) first); its own plant is a test.
///
/// # Errors
///
/// `ForeignModel (B)` with the failures; M1's refusal to read a file.
pub fn admit_multiplet_by_m1(model: &Model, run: &Value, mj: &Value) -> Res<Value> {
    let r = crate::multiplet_check::m1(model, mj, run)
        .map_err(|e| format!("ModelAdmission (B): rung M1: {e}"))?;
    if !r.failures.is_empty() {
        return Err(format!(
            "ForeignModel (B): the run's multiplet model is not the component model by rung M1 ({} failures; first: {}) (refused)",
            r.failures.len(),
            r.failures
                .iter()
                .take(3)
                .cloned()
                .collect::<Vec<_>>()
                .join(" | ")
        ));
    }
    Ok(
        json!({"rung": "M1 (multiplet_check::m1), exact", "statement": r.statement, "model_rules": r.model_rules, "component_rules": r.mj_rules,
        "component_rules_paired": r.mj_covered, "comparisons": r.comparisons, "nonzero": r.nonzero,
        "values": r.values, "component_rules_unpaired_zero_by_value": r.mj_zero_unpaired.len(), "failures": 0}),
    )
}

/// The tree sides of the orders below `order` from the lower store (the input `trees_below` of
/// `order_loop::loop_order_step_solving` that check C10 (b) reads): per lower order `l`, [`tree_series`] at order `l`
/// with `deltaS<l>` read off the store, `DeltaS<l>` of the store without its loop factor, `[S_q(C)]^(l)` from the
/// orders below `l`, to `eps^(T - l)` (the depth C10 (b) checks): the tree side the order-`l` step formed `hatDelta<l>`
/// from.
///
/// # Errors
///
/// A lower order without `DeltaS<l>`; the tree side's refusals.
pub fn trees_below(
    ctx: &OrderContext,
    lower: &OrderStore,
    order: u32,
    target: u32,
) -> Res<BTreeMap<u32, TreeSeries>> {
    let mut out = BTreeMap::new();
    for l in 1..order {
        let e = lower.entry(&format!("DeltaS{l}")).ok_or_else(|| {
            format!(
                "the lower store has no DeltaS{l} (the tree side of order {l} needs it; refused)"
            )
        })?;
        let ds = crate::brst::without_loop_factor(ctx.model.fields(), &e.coefficient((0, 0)), l)
            .map_err(|x| format!("DeltaS{l} without its loop factor: {x}"))?;
        let t = tree_series(
            ctx.model,
            &ctx.brst,
            l,
            lower,
            None,
            Some(&ds),
            (target - l) as i32,
        )
        .map_err(|x| format!("the tree side of order {l}: {x}"))?;
        out.insert(l, t);
    }
    Ok(out)
}

/// The order solved: the loop's result, its restoring solve, the fits.
pub struct Solved {
    /// `order_loop::loop_order_step_solving`'s order (store, checks, tree side).
    pub order: FunctionalOrder,
    /// The restoring solve.
    pub restoring: Restoring,
    /// The fits per ghost number.
    pub fits: [BTreeMap<ClassKey, LocalMatch>; 2],
    /// The tree sides of the lower orders handed to C10 (b).
    pub trees_below: BTreeMap<u32, TreeSeries>,
    /// Seconds: fits, trees, step.
    pub seconds: BTreeMap<String, f64>,
}

/// `X_L` as the step formed it ([`Restoring::breaking`], the `x` of `order_loop::loop_order_step_solving` that D-4
/// checks and the restoring solve takes), as canonical Symbolica text: whole, restricted to each ghost-number-1 fit
/// class of the model ([`crate::orders::model_fit_classes`], the classes C3 runs on, proved-empty ones included; `"0"`
/// when zero) by the restriction `order_loop::partial_closing` uses, and the part on no such class (`x` minus the sum
/// of the restrictions). A side datum only: the step's report is untouched.
///
/// # Errors
///
/// The model's classes; a restriction or a sum refused by the functional.
pub fn breaking_out(model: &Model, x: &crate::functional::LocalFunctional) -> Res<Value> {
    use crate::functional::{Density, LocalFunctional};
    let text = |f: &LocalFunctional| symbolica::atom::AtomCore::to_canonical_string(f.density().expression());
    let classes = crate::orders::model_fit_classes(model, 1).map_err(|e| e.to_string())?;
    let sorted = |c: &[String]| {
        let mut c = c.to_vec();
        c.sort();
        c
    };
    let mut by_class = serde_json::Map::new();
    let mut nonzero = 0usize;
    for c in &classes {
        let d = x.density().restricted(c).map_err(|e| format!("{}: {e}", c.join(" ")))?;
        let f = LocalFunctional::integrate(d).map_err(|e| format!("{}: {e}", c.join(" ")))?;
        nonzero += usize::from(!f.is_zero());
        by_class.insert(c.join(" "), json!(if f.is_zero() { "0".to_owned() } else { text(&f) }));
    }
    // the leg classes of x on no fit class: their restrictions summed (zero when every class of x is a fit class)
    let fit: BTreeSet<Vec<String>> = classes.iter().map(|c| sorted(c)).collect();
    let mut rest = Density::zero();
    for c in x.leg_classes(model.fields()).map_err(|e| e.to_string())? {
        if !fit.contains(&sorted(&c)) {
            rest = &rest + &x.density().restricted(&c).map_err(|e| format!("{}: {e}", c.join(" ")))?;
        }
    }
    let rest = LocalFunctional::integrate(rest).map_err(|e| e.to_string())?;
    Ok(json!({
        "whole": text(x),
        "whole_is_zero": x.is_zero(),
        "class_count": classes.len(),
        "nonzero_classes": nonzero,
        "by_class": by_class,
        "outside_the_classes": if rest.is_zero() { "0".to_owned() } else { text(&rest) },
    }))
}

/// The order `ctx.order` at target `target` on class data `data`, the classes `classes[g]` of both ghost numbers: the
/// fits ([`fit_order`]), the tree sides of the lower orders ([`trees_below`]), then the existing chain UNCHANGED
/// (`order_loop::loop_order_step_solving` (crate-private): admission of the lower store, `deltaS^(L)`, `X_L`, the
/// restoring solve with the rule (N1)-(N4) at `L >= 2` named, the B* formation for `L < T`, C6, C10 (b), C4 and the
/// store), on SYNTHETIC data only: `data` is [`crate::orders::KeyData`], made from local functionals (the synthetic
/// gate (iii)); it cannot be made from a run's class records. The record entries ([`order_step`], [`partial_step`])
/// reach the same chain privately, on the records the binding admitted ([`BoundRecords`]).
///
/// # Errors
///
/// The refusals of the fits and of the chain, by name.
pub fn solve_order(
    ctx: &OrderContext,
    data: &crate::orders::KeyData,
    classes: [&ClassSelection; 2],
    lower: &OrderStore,
    target: u32,
) -> Res<Solved> {
    crate::certificate::bd_prunes_not_carried("mu_ladder/order_l.rs:solve_order", || {
        solve_order_body(ctx, data, classes, lower, target)
    })
}

/// The body of `solve_order`, inside its not-carried scope (a non-closing entry).
fn solve_order_body(
    ctx: &OrderContext,
    data: &crate::orders::KeyData,
    classes: [&ClassSelection; 2],
    lower: &OrderStore,
    target: u32,
) -> Res<Solved> {
    // the synthetic front door: no run, no run model; its admission value says so (KeyData only, never run data);
    // the lower store's structure is admitted first, as on the run door (no fit on an inadmissible store)
    admit_lower_store(ctx.model, lower, ctx.order, target)
        .map_err(|e| format!("the lower store: {e}"))?;
    let admitted = LowerAdmitted {
        lower,
        admission: json!(
            "synthetic data (KeyData): no run and no run model; the model admission applies to closings on run records"
        ),
    };
    let form = crate::matching::ClassData::form(data).map_err(|e| e.to_string())?;
    // direct data are not the tagged step's
    refuse_direct_in_tagged_step(form, "order_l::solve_order")?;
    let mut solved = solve_on(ctx, data, classes, &admitted, target)?;
    // a store of the synthetic door is stamped as such, whatever its lower store said: the closing copies the lower
    // store, header included, so the lower store's provenance is never carried forward here; its flag is the one
    // rule's (`provenance::decide`, a synthetic step is never final); direct data: the form and the option beside the
    // synthetic status, as the record entry stamps them
    let mut provenance = json!({"final": super::provenance::decide(super::provenance::Outcome::Synthetic, false), "synthetic": true,
        "note": SYNTHETIC_STORE});
    if let Some(d) = direct_stamp(form) {
        provenance["direct"] = d;
    }
    solved.order.store.set_provenance(provenance);
    Ok(solved)
}

/// The provenance note of every store [`solve_order`] returns.
pub const SYNTHETIC_STORE: &str = "a store of the synthetic door (order_l::solve_order, KeyData): not from a run; it rests on no pin and is never final";

/// The lower store of a CLOSING, admitted for it in the SAME call: at order 1 the empty store; at order >= 2 the store
/// against which the run's model passed the model admission (M13, [`admit_run_model`]) in this call. Private fields,
/// no public constructor: only [`order_step`] makes one for run records (and the synthetic [`solve_order`], on
/// `KeyData` only); the closing takes the lower store FROM it, with no second lower-store argument, so a closing on
/// run records cannot be reached without the admission of its exact lower store.
///
/// ```compile_fail,E0451
/// use feynkit_renorm::{mu_ladder::order_l::LowerAdmitted, store::OrderStore};
/// fn made(lower: &OrderStore) -> LowerAdmitted<'_> {
///     LowerAdmitted { lower, admission: serde_json::json!("pass") }
/// }
/// ```
pub struct LowerAdmitted<'s> {
    lower: &'s OrderStore,
    admission: Value,
}

impl LowerAdmitted<'_> {
    /// The lower store admitted.
    #[must_use]
    pub fn store(&self) -> &OrderStore {
        self.lower
    }

    /// The record of its admission (M13's report, or the order-1 statement).
    #[must_use]
    pub fn admission(&self) -> &Value {
        &self.admission
    }
}

/// The lower store of a closing on RUN RECORDS admitted in this call: the structural admission
/// ([`admit_lower_store`]) and, at `order >= 2`, the model admission of the run's model against it (M13,
/// [`admit_run_model`]; the component model required).
fn admit_lower_for_closing<'s>(
    model: &Model,
    lower: &'s OrderStore,
    order: u32,
    target: u32,
    run_model_text: &str,
    component_model: Option<(&str, Option<&str>)>,
    producers: &[u64],
) -> Res<LowerAdmitted<'s>> {
    admit_lower_store(model, lower, order, target).map_err(|e| format!("the lower store: {e}"))?;
    let admission = if order >= 2 {
        let (mj, receipt) = component_model.ok_or("ModelAdmission: at order >= 2 the run's model is admitted against the lower store; no component model given (refused)")?;
        admit_run_model(model, lower, run_model_text, mj, receipt, producers)?
    } else {
        json!("order 1: the insertion model is the tree model (no lower order)")
    };
    Ok(LowerAdmitted { lower, admission })
}

/// The lower store of an order `L >= 2` step: the FILES of the store and of the report of the step that produced it,
/// and that report's PIN (the chain is the producer's pin -> its report -> `store.sha256` -> the store). The entry
/// reads them in that order, each verified before it is decoded and before its child is opened
/// ([`super::binding::read_verified`]).
#[derive(Clone, Copy, Debug)]
pub struct LowerInput<'a> {
    /// The lower store's file (native JSON).
    pub store: &'a std::path::Path,
    /// The producer's report file (the order `L - 1` step's report, which names the store's sha256 and its binding).
    pub producer: &'a std::path::Path,
    /// The producer report's pin (its sha256, as accepted).
    pub producer_pin: &'a str,
}

/// The lower store and its producer's report as BYTES, with the report's pin: what [`lower_provenance`] checks.
#[derive(Clone, Copy, Debug)]
pub struct LowerBytes<'a> {
    /// The lower store's bytes.
    pub store: &'a [u8],
    /// The producer report's bytes.
    pub producer_report: &'a [u8],
    /// The producer report's pin.
    pub producer_pin: &'a str,
}

/// The lower store of `input` read along its chain: the producer report against its pin, then its form, then the store
/// against the digest the report states; only then decoded by the caller. Returns the store's bytes and its provenance
/// ([`lower_provenance`]).
///
/// # Errors
///
/// `LowerProducerNotPinned`, `LowerProducerUnreadable`, `LowerProducerNotThePin`, the report's form, then
/// `LowerStoreUnreadable`, `LowerStoreNotTheProducers`; the rest of [`lower_provenance`].
fn read_lower(input: &LowerInput<'_>, order: u32, target: u32) -> Res<(Vec<u8>, Value)> {
    use super::binding::{Verified, read_verified};
    if input.producer_pin.is_empty() {
        return Err("LowerProducerNotPinned: the lower store's producer report is taken only with its pin (refused)".into());
    }
    let producer = read_verified(
        input.producer,
        input.producer_pin,
        &Verified {
            missing: "LowerProducerUnreadable",
            mismatch: "LowerProducerNotThePin",
            what: "the lower store's producer report",
            stated_by: "its pin (--lower-producer-sha256)",
        },
    )?;
    let p = producer_report_form(&producer)?;
    let stated = p["store"]["sha256"].as_str().unwrap_or_default().to_owned();
    let stated_by = format!("its producer report (pin {})", input.producer_pin);
    let store = read_verified(
        input.store,
        &stated,
        &Verified {
            missing: "LowerStoreUnreadable",
            mismatch: "LowerStoreNotTheProducers",
            what: "the lower store",
            stated_by: &stated_by,
        },
    )?;
    let prov = lower_provenance(
        &LowerBytes {
            store: &store,
            producer_report: &producer,
            producer_pin: input.producer_pin,
        },
        order,
        target,
    )?;
    Ok((store, prov))
}

/// The producer report decoded and in its one form: JSON, `order`, `target` integers, `store.sha256` hex,
/// `provenance.final` a boolean.
fn producer_report_form(report: &[u8]) -> Res<Value> {
    let p: Value = serde_json::from_slice(report).map_err(|e| {
        format!("LowerProducerUnreadable: the lower store's producer report is not JSON: {e}")
    })?;
    let hex = |v: &Value| {
        v.as_str().is_some_and(|s| {
            s.len() == 64
                && s.bytes()
                    .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        })
    };
    let mut form = Vec::new();
    if !p.is_object() {
        form.push("the report (an object)");
    }
    if !p["order"].is_u64() {
        form.push("order (an integer)");
    }
    if !p["target"].is_u64() {
        form.push("target (an integer)");
    }
    if !hex(&p["store"]["sha256"]) {
        form.push("store.sha256 (64 lower-case hex)");
    }
    if !p["provenance"]["final"].is_boolean() {
        form.push("provenance.final (a boolean)");
    }
    if !form.is_empty() {
        return Err(format!(
            "LowerProducerMalformed: the lower store's producer report lacks or mistypes {} (refused, never read as final)",
            form.join(", ")
        ));
    }
    Ok(p)
}

/// RULE 3 of the order, in ONE place: the note of a lower store's provenance states facts of the producer report it
/// rests on, quoted, and nothing else: the rehearsal sentence ([`NOT_FINAL_REHEARSAL`]) only when the producer's
/// binding IS the rehearsal index; for a gate-bound producer that is final, that fact; for a gate-bound
/// producer that is NOT final, its own `binding.kind` and its own `provenance.outcome` (quoted; "states no outcome"
/// when it has none), never a reason it does not state.
fn lower_store_note(kind: Option<BindingKind>, final_: bool, producer: &Value) -> String {
    match kind {
        Some(BindingKind::RehearsalIndex) => NOT_FINAL_REHEARSAL.to_owned(),
        _ if final_ => "the lower store's producer was bound by a gate verdict".to_owned(),
        _ => format!(
            "NOT FINAL: the lower store's producer report (binding.kind {}) says provenance.final false; its provenance.outcome: {}",
            producer["binding"]["kind"],
            match &producer["provenance"]["outcome"] {
                Value::Null => "(it states no outcome)".to_owned(),
                o => o.to_string(),
            }
        ),
    }
}

/// The note every report and store resting on a rehearsal lower store carries (printed only when the binding IS the
/// rehearsal index: [`lower_store_note`], and the order-1 step on the rehearsal binding).
pub const NOT_FINAL_REHEARSAL: &str = "NOT FINAL: the order-1 data have no end gate (a rehearsal binding); no result resting on them is final";

/// Whether the INPUTS of a step allow a final result: the records' own binding must allow it
/// ([`BindingKind::allows_final`]: only a gate verdict) AND, when the step rests on a lower store, that store's
/// producer must have been final. Both, at every order.
#[must_use]
pub fn inputs_allow_final(records: BindingKind, lower_prov: Option<&Value>) -> bool {
    records.allows_final() && lower_prov.is_none_or(|p| p["final"] == Value::Bool(true))
}

/// The provenance object of a step's report and store (`final` decided by the caller, [`inputs_allow_final`]): with
/// a lower store, its binding, note and producer pin; at order 1 the records' binding and its note.
#[must_use]
pub fn step_provenance_of_inputs(records: BindingKind, lower_prov: Option<&Value>, store_final: bool) -> Value {
    match lower_prov {
        Some(p) => json!({"final": store_final, "lower_store_binding": p["lower_store_binding"], "note": p["note"],
            "lower_producer_pin": p["producer_report_pin"]}),
        None if records == BindingKind::RehearsalIndex => json!({"final": store_final,
            "records_binding": records.as_str(), "note": NOT_FINAL_REHEARSAL}),
        None => json!({"final": store_final, "records_binding": records.as_str(),
            "note": "order 1 on records bound by a gate verdict"}),
    }
}

/// The tagged step's entries ([`order_step`], [`solve_order`]) refuse direct data: a direct order is closed by
/// `direct_closing::step` only. The direct arms behind them are dead code.
///
/// # Errors
///
/// `DirectRecordsInTaggedStep`.
pub fn refuse_direct_in_tagged_step(form: crate::direct::DataForm, entry: &str) -> Res<()> {
    if form.is_direct() {
        return Err(format!(
            "DirectRecordsInTaggedStep: {entry} is given {} data; a direct order is closed by direct_closing::step (the tagged step's direct arms are not an entry; refused)",
            form.describe()
        ));
    }
    Ok(())
}

/// A partial step reads the TAGGED readouts only (`fit_order`): direct data are refused at its admission (the direct
/// subset readouts are not built).
///
/// # Errors
///
/// `PartialStepOnDirectData`.
pub fn admit_partial_form(form: crate::direct::DataForm) -> Res<()> {
    if form.is_direct() {
        return Err(format!(
            "PartialStepOnDirectData: the records are {} data; a partial step fits with the tagged readouts only (the direct subset readouts are not built; refused at admission)",
            form.describe()
        ));
    }
    Ok(())
}

/// The provenance of a lower store (the pin): the producer's report against its PIN, then the store's exact bytes
/// against the report's `store.sha256` (the producer of order `order - 1` at the same `target`), the producer's
/// binding carried forward (kind, run, pin, digest) and whether a result resting on it can be final: only when the
/// producer was bound by a gate verdict and its own provenance says final. Every refusal by name.
///
/// The producer report has ONE accepted form (read strictly, applied to the step's own
/// earlier output): a JSON object with `order`, `target` integers, `store.sha256` 64 lower-case hex, `binding.kind`
/// exactly one of the two report kinds ([`BindingKind::report_kind`]), `provenance.final` a boolean (no default: a
/// report without it is refused, never read as final), and a rehearsal-bound producer never final.
///
/// # Errors
///
/// `LowerProducerNotPinned`, `LowerProducerNotThePin`, `LowerProducerUnreadable`, `LowerProducerMalformed`,
/// `LowerProducerOrder`, `LowerProducerTarget`, `LowerStoreNotTheProducers`, `LowerProducerUnbound`,
/// `LowerProducerContradicts`.
pub fn lower_provenance(input: &LowerBytes<'_>, order: u32, target: u32) -> Res<Value> {
    let report_sha = crate::group_graphs::sha256_hex(input.producer_report);
    if input.producer_pin.is_empty() {
        return Err(format!(
            "LowerProducerNotPinned: the lower store's producer report (sha256 {report_sha}) is taken only with its pin (refused)"
        ));
    }
    if input.producer_pin != report_sha {
        return Err(format!(
            "LowerProducerNotThePin: the lower store's producer report read has sha256 {report_sha}; its pin is {} (refused)",
            input.producer_pin
        ));
    }
    let p = producer_report_form(input.producer_report)?;
    let sha = crate::group_graphs::sha256_hex(input.store);
    let mut bad = Vec::new();
    if p["order"].as_u64() != Some(u64::from(order - 1)) {
        bad.push(format!("LowerProducerOrder: the producer report is of order {}, the lower store of order {order} needs order {}", p["order"], order - 1));
    }
    if p["target"].as_u64() != Some(u64::from(target)) {
        bad.push(format!(
            "LowerProducerTarget: the producer report is of target {}, the step's is {target}",
            p["target"]
        ));
    }
    if p["store"]["sha256"].as_str() != Some(sha.as_str()) {
        bad.push(format!(
            "LowerStoreNotTheProducers: the lower store read has sha256 {sha}, its producer report wrote {}",
            p["store"]["sha256"]
        ));
    }
    let kind = p["binding"]["kind"]
        .as_str()
        .and_then(BindingKind::from_report_kind);
    if kind.is_none() {
        bad.push(format!(
            "LowerProducerUnbound: the producer report names no binding of its records (binding.kind {} is none of the two report kinds)",
            p["binding"]["kind"]
        ));
    }
    let producer_final = p["provenance"]["final"] == Value::Bool(true);
    if kind == Some(BindingKind::RehearsalIndex) && producer_final {
        bad.push(
            "LowerProducerContradicts: the producer report says final on a rehearsal binding"
                .into(),
        );
    }
    if !bad.is_empty() {
        return Err(bad.join("; "));
    }
    let gated = kind.is_some_and(BindingKind::allows_final);
    let final_ = gated && producer_final;
    let note = lower_store_note(kind, final_, &p);
    let kind = p["binding"]["kind"].as_str().unwrap_or_default().to_owned();
    Ok(json!({
        "final": final_,
        "lower_store_binding": kind,
        "note": note,
        "lower_store_sha256": sha,
        "producer_report_sha256": report_sha,
        "producer_report_pin": input.producer_pin,
        "producer_order": p["order"], "producer_target": p["target"],
        "producer_binding": {"kind": p["binding"]["kind"], "run_dir": p["binding"]["run_dir"], "run_id": p["binding"]["run_id"],
            "pin": p["binding"]["pin"], "sha256": p["binding"]["sha256"]},
        "producer_provenance": p["provenance"],
        // The producers' offsets of this store's chain (the consumer refuses when they are not stated)
        "producer_offsets": match producer_offsets(&p) {
            Ok(v) => json!(v),
            Err(e) => json!({"refused": e}),
        },
    }))
}

/// The refusal name of [`refuse_unverified_fits`].
pub const UNVERIFIED_FIT: &str = "UnverifiedFit";

/// How many fit verifications reached the hook as `Unverified` in this process so far
/// (`ng_cert::hook_counts`, boundary `FitVerification`).
pub fn unverified_fit_records() -> u64 {
    crate::ng_cert::hook_counts()
        .get(&(crate::ng_cert::Boundary::FitVerification, crate::ng_cert::Outcome::Unverified))
        .copied()
        .unwrap_or(0)
}

/// No store rests on an unverified fit (a fit with its verification switched off reaches the hook as `Unverified`
/// instead of being refused, and a consumer refuses it): every fit `(label, verification)` must be
/// `Verification::Verified`, and no fit verification may have reached the hook as `Unverified` during the step
/// (`hook_unverified`: the increase of [`unverified_fit_records`]). The step calls it after the fits and before the
/// closing that forms the store.
///
/// # Errors
///
/// `UnverifiedFit: ...` naming the fits not verified (and their state), or the hook's count.
pub fn refuse_unverified_fits<'a>(
    fits: impl IntoIterator<Item = (String, &'a crate::orders::Verification)>,
    hook_unverified: u64,
) -> Res<()> {
    use crate::orders::Verification;
    let bad: Vec<String> = fits
        .into_iter()
        .filter_map(|(label, v)| match v {
            Verification::Verified(_) => None,
            Verification::NotRun => Some(format!("{label}: verification not run")),
            Verification::Skipped(why) => Some(format!("{label}: verification switched off ({why})")),
        })
        .collect();
    if !bad.is_empty() {
        return Err(format!(
            "{UNVERIFIED_FIT}: {} fit(s) not verified, no store rests on them: {} (refused before the store)",
            bad.len(),
            bad.join("; ")
        ));
    }
    if hook_unverified > 0 {
        return Err(format!(
            "{UNVERIFIED_FIT}: {hook_unverified} fit verification(s) reached the hook as Unverified during the step (refused before the store)"
        ));
    }
    Ok(())
}

/// [`solve_order`] on any class data (private: the entries call it on the admitted records' data, with the lower store
/// admitted in the same call).
fn solve_on(
    ctx: &OrderContext,
    data: &dyn ClassData,
    classes: [&ClassSelection; 2],
    admitted: &LowerAdmitted<'_>,
    target: u32,
) -> Res<Solved> {
    let lower = admitted.store();
    let mut seconds = BTreeMap::new();
    // the data's one form decides the step (crate::direct): the tagged step exactly as before, or the direct one
    let form = data.form().map_err(|e| format!("fits: {e}"))?;
    let t = std::time::Instant::now();
    let unverified_before = unverified_fit_records();
    let [g0, g1] = if form.is_direct() {
        crate::order_loop::fit_order_direct(ctx, data, classes, target, &FitOptions::default())
    } else {
        fit_order(ctx, data, classes, target, &FitOptions::default())
    }
    .map_err(|e| format!("fits: {e}"))?;
    seconds.insert("fits".to_owned(), t.elapsed().as_secs_f64());
    // No store rests on an unverified fit; refused here, before the closing that forms the store
    refuse_unverified_fits(
        [(0, &g0), (1, &g1)]
            .into_iter()
            .flat_map(|(g, fits)| fits.iter().map(move |(k, m)| (format!("ghost {g} key {k:?}"), &m.dimensions.verification))),
        unverified_fit_records().saturating_sub(unverified_before),
    )?;
    let t = std::time::Instant::now();
    let trees = trees_below(ctx, lower, ctx.order, target)?;
    seconds.insert("trees_below".to_owned(), t.elapsed().as_secs_f64());
    let t = std::time::Instant::now();
    let (order, restoring) =
        loop_order_step_solving(ctx, lower, &g0, &g1, &trees, None, target, None, 6, form)
            .map_err(|e| format!("order step: {e}"))?;
    seconds.insert("step".to_owned(), t.elapsed().as_secs_f64());
    Ok(Solved {
        order,
        restoring,
        fits: [g0, g1],
        trees_below: trees,
        seconds,
    })
}

/// The run's plan /3 from its TEXT (strict reader), of the step's order, of the vertex cut its verdict was admitted for,
/// complete.
fn read_plan(text: &str, order: u32, cut: VertexCut) -> Res<Plan3> {
    let read = if cut.is_cut() { Plan3::read_with_cut(text) } else { Plan3::read(text) };
    let plan = read.map_err(|e| format!("the plan: {e}"))?;
    if plan.header.vertex_cut != cut {
        return Err(format!(
            "{WRONG_CAMPAIGN}: the plan states {}, its verdict {} (refused)",
            plan.header.vertex_cut.describe(),
            cut.describe()
        ));
    }
    if plan.header.order != order as usize {
        return Err(format!(
            "WrongOrderPlan: the plan is of order {}, the step of order {order}",
            plan.header.order
        ));
    }
    plan.require_complete()?;
    Ok(plan)
}

/// The head of a step's hash chain, read in its order ([`super::binding::read_verified`]).
pub(crate) struct Chain {
    pub(crate) binding: VerifiedBinding,
    pub(crate) plan: Plan3,
    pub(crate) plan_sha256: String,
    pub(crate) model_text: String,
    /// The files read and their sha256 (for the report's header).
    pub(crate) inputs: Value,
}

/// The binding against its pin (`binding`: the root's bytes and pin), then the plan file against the digest the
/// verdict states (the rehearsal index states none: the order-1 plan is read as given), then the model file against the
/// digest the plan states (`model_sha256`); every buffer verified before it is decoded, no child opened before its
/// parent passed.
///
/// # Errors
///
/// The binding's refusals; `PlanUnreadable`, `PlanNotTheVerdicts`, the plan's form; `ModelUnreadable`, `ForeignModel`.
fn read_chain(
    binding: &BindingInput<'_>,
    plan_file: &std::path::Path,
    model_file: &std::path::Path,
    order: u32,
) -> Res<Chain> {
    read_chain_admitted(VerifiedBinding::admit(binding, order)?, plan_file, model_file, order)
}

/// [`read_chain`] after the binding's admission: the plan against the digest the admitted binding states, then the
/// model against the plan's. The direct step (`direct_closing`) checks the binding's kind and option between the
/// admission and this call, before the plan is read.
///
/// # Errors
///
/// As [`read_chain`], but the binding's own.
pub(crate) fn read_chain_admitted(
    binding: VerifiedBinding,
    plan_file: &std::path::Path,
    model_file: &std::path::Path,
    order: u32,
) -> Res<Chain> {
    use super::binding::{Verified, read_verified};
    let stated_by = binding.stated_by();
    let (plan_bytes, plan_how) = match binding.stated_plan() {
        Some(stated) => (
            read_verified(plan_file, stated, &Verified { missing: "PlanUnreadable", mismatch: "PlanNotTheVerdicts", what: "the plan", stated_by: &stated_by })?,
            format!("verified against the digest {stated_by} states"),
        ),
        None => (
            std::fs::read(plan_file).map_err(|e| format!("PlanUnreadable: the plan {} (read as given: the rehearsal index states no plan digest) cannot be read: {e}", plan_file.display()))?,
            "read as given (the rehearsal index states no plan digest)".to_owned(),
        ),
    };
    let plan_sha256 = crate::group_graphs::sha256_hex(&plan_bytes);
    binding.check_plan(&plan_sha256)?;
    let plan_text =
        String::from_utf8(plan_bytes).map_err(|e| format!("the plan: not UTF-8: {e}"))?;
    let plan = read_plan(&plan_text, order, binding.vertex_cut())?;
    let model_bytes = read_verified(
        model_file,
        &plan.header.model_sha256,
        &Verified {
            missing: "ModelUnreadable",
            mismatch: "ForeignModel",
            what: "the model file",
            stated_by: "the plan (model_sha256)",
        },
    )?;
    let model_sha256 = crate::group_graphs::sha256_hex(&model_bytes);
    let model_text =
        String::from_utf8(model_bytes).map_err(|e| format!("the model file: not UTF-8: {e}"))?;
    let inputs = json!({
        "binding": {"pin": binding.report()["pin"], "kind": binding.kind().as_str()},
        "plan": {"path": plan_file.display().to_string(), "sha256": plan_sha256, "how": plan_how},
        "model": {"path": model_file.display().to_string(), "sha256": model_sha256, "how": "verified against the digest the plan states"},
    });
    Ok(Chain {
        binding,
        plan,
        plan_sha256,
        model_text,
        inputs,
    })
}

/// Every proof of the plan RE-RUN on the proof context built here from the run's model file (its scheme, its rule
/// set, its cycle rules; [`Plan3::verify_proofs`], every class's identity first). Returns the number re-run.
pub(crate) fn verify_plan_proofs(plan: &Plan3, model: &Model, model_text: &str) -> Res<usize> {
    let scheme = crate::group_graphs::Scheme::from_text(model_text)
        .map_err(|e| format!("the model file: {e}"))?;
    let rules = crate::empty_groups::RuleSet::from_text(model_text)?;
    let cycle = crate::one_loop_route::CycleRules::from_text(model_text)?;
    let ctx = ProofContext {
        port: model,
        scheme: &scheme,
        rules: &rules,
        cycle: Some(&cycle),
    };
    plan.verify_proofs(&ctx)
        .map_err(|e| format!("a plan's proof of vanishing is not reproduced: {e}"))
}

/// The inputs of [`order_step`].
pub struct StepInputs<'a> {
    pub model: &'a Model,
    /// The run's model FILE (the class records' model): read only after the plan, against the digest the plan
    /// states.
    pub model_file: &'a std::path::Path,
    /// The directory of the class records: only `<dir>/<id>/class_record.json` of each id the binding names is read
    /// (nothing of it is listed).
    pub classes_dir: &'a std::path::Path,
    pub bases: BasesPaths,
    /// The directory of the bases and of their `manifest.json` (`feynkit-bases write`; the layout of
    /// [`BasesPaths::under`]): required for a model with a symbolic multiplicity, whose bases [`order_step`] admits
    /// against the step's sampling after the binding, the plan and the model file are verified
    /// ([`crate::order_loop::check_bases_sampling`]); not read for a numeric one.
    pub bases_dir: Option<&'a std::path::Path>,
    pub order: u32,
    pub target: u32,
    /// The store of the orders below: `None` at order 1 (the empty store); at `L >= 2` its FILE, its producer's report
    /// FILE and that report's pin, read in that chain's order ([`LowerInput`]).
    pub lower: Option<LowerInput<'a>>,
    /// The run's plan /3 FILE: read only after the binding, against the digest the verdict states; [`order_step`]
    /// parses it (strict) and re-runs its proofs on a proof context it builds from the model file.
    pub plan_file: &'a std::path::Path,
    /// The run's row form.
    pub row_form: &'a str,
    /// The binding of the records: the binding file's BYTES and its PIN, both required;
    /// [`order_step`] admits it itself ([`VerifiedBinding::admit`]) before any record is read.
    pub binding: BindingInput<'a>,
    /// The run's COMPONENT model FILE (M13, [`admit_run_model`]); required at order >= 2. Read as given (no pin states
    /// it), and only AFTER the binding's pin and the chain are verified: a bad pin is refused before it is opened; its
    /// sha256 is that of the bytes decoded (`inputs.component_model`).
    pub component_model: Option<&'a std::path::Path>,
    /// The component model's PUBLICATION RECEIPT (`<stem>.receipt.json`, written last by `feynkit-multiplet-writer
    /// write`, [`crate::writer::receipt`]): required with the component model and refused without it, read with it,
    /// checked by [`admit_run_model`] against the component model's bytes (`inputs.component_model_receipt`: its
    /// sha256). Absent ONLY for the two pinned model files, admitted by [`R_PIN`] ([`check_publication`]); any
    /// other component model without it is refused `ReceiptMissing`.
    pub component_model_receipt: Option<&'a std::path::Path>,
    /// Stop after the reading and the admissions (no fit).
    pub admission_only: bool,
    /// The seed of the matching context ([`OrderContext::seed`]; 0 is every earlier output's) and its prime offset
    /// ([`OrderContext::prime_offset`]; 0 likewise): the independent repeat, declared before a result.
    pub sampling: Sampling,
}

/// The seed and the prime offset of a step's matching context; the default is every earlier output's.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Sampling {
    /// [`OrderContext::seed`].
    pub seed: u64,
    /// [`OrderContext::prime_offset`].
    pub prime_offset: usize,
}

impl Sampling {
    /// A step's sampling from its two values (the CLI's `--seed` and `--prime-offset`, a library caller's), its prime
    /// offset checked before anything is read ([`crate::certificate::admit_prime_offset`]).
    ///
    /// # Errors
    ///
    /// `UnsupportedPrimeOffset`: an offset outside [`crate::certificate::ADMITTED_PRIME_OFFSETS`].
    pub fn new(seed: u64, prime_offset: usize) -> Res<Self> {
        let s = Sampling { seed, prime_offset };
        s.check()?;
        Ok(s)
    }

    /// The prime offset admitted: [`order_step`] and [`partial_step`] call it before they read anything,
    /// [`Sampling::apply`] before the context's first prime.
    ///
    /// # Errors
    ///
    /// `UnsupportedPrimeOffset`.
    pub fn check(&self) -> Res<()> {
        crate::certificate::admit_prime_offset(
            self.prime_offset,
            "the step's sampling prime offset",
        )
        .map(|_| ())
    }

    /// Set on `ctx`, and the record a report and a store header carry. It declares nothing for the process: the
    /// step binds its producers' fields to its own call ([`step_producers`]).
    pub(crate) fn apply(self, ctx: &mut OrderContext) -> Res<Value> {
        self.check()?;
        ctx.seed = self.seed;
        ctx.prime_offset = self.prime_offset;
        let first = ctx.prime(0).map_err(|e| e.to_string())?;
        Ok(
            json!({"seed": self.seed, "prime_offset": self.prime_offset, "first_prime": first.p(),
            "default": self == Sampling::default()}),
        )
    }
}

/// The prime offsets of every step whose fits made the store a PRODUCER REPORT states: the producer's own
/// (`provenance.sampling.prime_offset`) and every one below it: those it states (`provenance.producer_offsets`, which
/// every step writes) or, in a report without them, its lower producer's
/// (`lower_store.provenance.producer_provenance.sampling.prime_offset`, at order 2; none below order 1). Sorted, each
/// once.
///
/// # Errors
///
/// `ProducerFieldsMissing` naming what the report does not state: never a default offset.
pub fn producer_offsets(report: &Value) -> Res<Vec<usize>> {
    let missing = |what: &str| {
        format!(
            "ProducerFieldsMissing: the producer report states no {what}: the producers' fields of its store are not known (refused)"
        )
    };
    // Every offset the report states (its own, a legacy lower producer's, the summary's) is admitted before any
    // window is built
    let offset = |v: &Value, what: &str| -> Res<usize> {
        let k = v
            .as_u64()
            .and_then(|k| usize::try_from(k).ok())
            .ok_or_else(|| missing(what))?;
        crate::certificate::admit_prime_offset(k, what)
    };
    let own = offset(
        &report["provenance"]["sampling"]["prime_offset"],
        "provenance.sampling.prime_offset",
    )?;
    let order = report["order"].as_u64().ok_or_else(|| missing("order"))?;
    let mut out = BTreeSet::from([own]);
    match &report["provenance"]["producer_offsets"] {
        Value::Null if order <= 1 => {}
        Value::Null if order == 2 => {
            out.insert(offset(
                &report["lower_store"]["provenance"]["producer_provenance"]["sampling"]["prime_offset"],
                "lower_store.provenance.producer_provenance.sampling.prime_offset (its lower producer's offset)",
            )?);
        }
        Value::Null => {
            return Err(missing(
                "provenance.producer_offsets (a report of order 3 or more states every offset below it)",
            ));
        }
        Value::Array(list) => {
            for v in list {
                out.insert(offset(v, "provenance.producer_offsets as offsets")?);
            }
            if list.iter().all(|v| v.as_u64() != Some(own as u64)) {
                return Err(missing(
                    "provenance.producer_offsets holding its own provenance.sampling.prime_offset",
                ));
            }
        }
        _ => return Err(missing("provenance.producer_offsets as a list")),
    }
    Ok(out.into_iter().collect())
}

/// The members an order-L store header's provenance may hold: those of the pinned native header bytes (an
/// order-2 store: `final`, `limit`, `lower_producer_pin`, `lower_store_binding`, `note`,
/// `records_binding_pin`, `sampling`) and the order-1 binding's `records_binding`. The producer union
/// (`producer_offsets`) is NOT one of them: it is the producer report's.
pub const STORE_HEADER_MEMBERS: [&str; 8] = [
    "final",
    "limit",
    "lower_producer_pin",
    "lower_store_binding",
    "note",
    "records_binding",
    "records_binding_pin",
    "sampling",
];

/// The order-L step's two provenance records from its header object: the STORE HEADER (the object as it is: the
/// pinned native header bytes) and the PRODUCER REPORT's provenance (the same members and the producer union
/// `producer_offsets`, which [`producer_offsets`] reads back with all its checks). The union is never in the store
/// header; the report binds it.
///
/// # Errors
///
/// `StoreHeaderMember`: the header is not an object, or holds a member outside [`STORE_HEADER_MEMBERS`] (the producer
/// union above all).
pub fn step_provenance(header: Value, producer_offsets: &[usize]) -> Res<(Value, Value)> {
    let Some(members) = header.as_object() else {
        return Err(
            "StoreHeaderMember: the store header's provenance is not an object (refused)".into(),
        );
    };
    if let Some(m) = members
        .keys()
        .find(|m| !STORE_HEADER_MEMBERS.contains(&m.as_str()))
    {
        return Err(format!(
            "StoreHeaderMember: `{m}` is not a member of the pinned store header (refused; the producer union is the producer report's)"
        ));
    }
    let mut report = header.clone();
    report["producer_offsets"] = json!(producer_offsets);
    Ok((header, report))
}

/// The union of the producers' fields at `offsets` (each [`crate::certificate::engine_and_fit_window`]): sorted,
/// each once.
///
/// # Errors
///
/// `UnsupportedPrimeOffset`: an offset outside [`crate::certificate::ADMITTED_PRIME_OFFSETS`], refused before its
/// window is built; nothing is dropped.
pub fn producer_union(offsets: &[usize]) -> Res<Vec<u64>> {
    let mut v: Vec<u64> = Vec::new();
    for k in offsets {
        v.extend(crate::certificate::engine_and_fit_window(*k)?);
    }
    v.sort_unstable();
    v.dedup();
    Ok(v)
}

/// The producers' fields of a step's inputs, bound for its whole call: the fits' window at the step's own offset and
/// every offset of its lower store's chain ([`producer_offsets`] of the lower producer report, carried by
/// [`lower_provenance`] as `producer_offsets`). At order `>= 2` a lower store whose producers are not stated is refused
/// (`ProducerFieldsMissing`): the closing and M13 read its functionals. Returns the offsets and their union.
///
/// # Errors
///
/// `UnsupportedPrimeOffset`: the step's own offset or one of the lower chain's outside
/// [`crate::certificate::ADMITTED_PRIME_OFFSETS`], refused before any window is built; a lower provenance that carries
/// a refusal (or states no offsets) is refused at every order: nothing is dropped. `ProducerFieldsMissing` as above.
pub fn step_producers(
    order: u32,
    own: usize,
    lower: Option<&Value>,
) -> Res<(Vec<usize>, Vec<u64>)> {
    let own = crate::certificate::admit_prime_offset(own, "the step's own prime offset")?;
    let mut offsets = BTreeSet::from([own]);
    match lower.map(|p| &p["producer_offsets"]) {
        Some(Value::Array(list)) => {
            for v in list {
                let k = v.as_u64().and_then(|k| usize::try_from(k).ok()).ok_or_else(|| {
                    format!("ProducerFieldsMissing: the lower store's producer offsets {list:?} are not offsets (refused)")
                })?;
                offsets.insert(crate::certificate::admit_prime_offset(
                    k,
                    "the lower store's producer offset",
                )?);
            }
        }
        Some(other) => {
            return Err(other["refused"].as_str().map_or_else(
                || "ProducerFieldsMissing: the lower store's producers' fields are not stated (its producer report is not given; refused)".to_owned(),
                str::to_owned,
            ));
        }
        None if order >= 2 => {
            return Err(
                "ProducerFieldsMissing: the lower store's producers' fields are not stated (no producer report; refused)"
                    .into(),
            );
        }
        _ => {}
    }
    let offsets: Vec<usize> = offsets.into_iter().collect();
    let union = producer_union(&offsets)?;
    Ok((offsets, union))
}

/// The admission of the bases of a model with a SYMBOLIC multiplicity at an order step of order `l` ([`order_step`]):
/// the step's sampling derived from the model itself (its name, the loop order and its sampling margin,
/// [`crate::classes::step_model`], as the command line derives the model), which must be the model's own sampling,
/// then [`crate::order_loop::check_bases_sampling`] on `dir` (its `manifest.json`: port model, order, sampling, the
/// three files' digests). `None` for a numeric model (its bases carry no sampling; `dir` not read).
///
/// # Errors
///
/// `BasesSampling: ...` by name: no directory for a symbolic model, a model not sampled at the step's sampling, the
/// manifest's refusals.
pub fn admit_bases_sampling(
    model: &Model,
    l: u32,
    dir: Option<&std::path::Path>,
    bases: &BasesPaths,
) -> Res<Option<Value>> {
    use crate::order_loop::BASES_SAMPLING;
    if !model.is_symbolic() {
        return Ok(None);
    }
    let bad = |d: String| format!("{BASES_SAMPLING}: {d} (refused)");
    let dir = dir.ok_or_else(|| {
        bad(format!(
            "{} has a symbolic multiplicity: the step admits its bases against their manifest, and no bases directory was given",
            model.name()
        ))
    })?;
    let size = model
        .sampling()
        .ok_or_else(|| bad(format!("{} is not sampled (a symbolic model is sampled at the step's sampling)", model.name())))?;
    let (_, derived) = crate::classes::step_model(model.name(), l, Some(size.margin)).map_err(bad)?;
    let (step, step_size) =
        derived.ok_or_else(|| bad(format!("{}: the step derives no sampling", model.name())))?;
    if step_size != size {
        return Err(bad(format!(
            "the model is sampled at {size:?}; the step of order {l} samples at {step_size:?}"
        )));
    }
    crate::order_loop::check_bases_sampling(
        dir,
        bases,
        model.name(),
        l,
        &crate::classes::sampling_record(&step, &size),
    )
    .map(Some)
}

/// The ORDER-L STEP on class records (module docs): reads and admits every input, then [`solve_order`]. In order: the
/// plan (its order, complete, of the run's model, every proof RE-RUN); the model's class list equal to the plan's;
/// every class record through the reader ([`ClassRecordSource::add`]: strict reader, model, index model, loop ratio)
/// and the solve's admission (order, row form); the run's completeness against the gate verdict; the empty-class rule
/// ([`settle_classes`]); the key-text bound of every class (undecided: refused); the lower store
/// ([`admit_lower_store`]); at `L >= 2` the run's model against the lower store (M13, [`admit_run_model`]). With
/// `admission_only` it stops there (no fit). Returns the report and the solved order.
///
/// # Errors
///
/// Every refusal by name; nothing is ever taken as zero that is not proved so.
pub fn order_step(inp: &StepInputs<'_>) -> Res<(Value, Option<Solved>)> {
    crate::certificate::bd_prunes_not_carried("mu_ladder/order_l.rs:order_step", || {
        order_step_body(inp)
    })
}

/// The body of `order_step`, inside its not-carried scope (a non-closing entry).
fn order_step_body(inp: &StepInputs<'_>) -> Res<(Value, Option<Solved>)> {
    let (model, l, t) = (inp.model, inp.order, inp.target);
    // The sampling's prime offset is admitted before anything is read or any window is built
    inp.sampling.check()?;
    let t0 = std::time::Instant::now();
    if !(1..=t).contains(&l) {
        return Err(format!("order {l} outside 1..={t}"));
    }
    // the hash chain, each file verified before it is decoded and before its child is opened: the binding against its
    // pin, the plan against the digest the verdict states, the model against the plan's
    let Chain {
        binding,
        plan,
        plan_sha256,
        model_text,
        mut inputs,
    } = read_chain(&inp.binding, inp.plan_file, inp.model_file, l)?;
    let rows_against_plan = binding.check_plan_rows(&plan)?;
    // the rehearsal index binds order-1 data only as the provenance of a lower store
    if binding.kind() == BindingKind::RehearsalIndex && !(l == 1 && t > 1) {
        return Err(format!(
            "RehearsalNotLowerStore: the rehearsal binding takes order-1 data only as the lower store of a higher target (order {l}, target {t}); the records of an order being solved need the run's gate verdict (refused)"
        ));
    }
    // the lower store's chain: its producer's pin, the producer report, then the store (each verified, then decoded)
    let lower_read = match (l, &inp.lower) {
        (1, None) => None,
        (1, Some(_)) => {
            return Err(
                "LowerAtOrderOne: the store of the orders below 1 is empty; none is read (refused)"
                    .into(),
            );
        }
        (_, None) => {
            return Err(format!(
                "NoLowerStore: order {l} needs the native store of the orders below and its producer's report (refused)"
            ));
        }
        (_, Some(li)) => Some(read_lower(li, l, t)?),
    };
    // the component model, read as given, only now: after the pin and the chain are verified; hashed on the bytes
    // that are decoded; with its publication receipt, required with it
    let read_text = |p: &std::path::Path, what: &str| -> Res<(String, String)> {
        let raw = std::fs::read(p).map_err(|e| format!("the {what} {}: {e}", p.display()))?;
        let sha = crate::group_graphs::sha256_hex(&raw);
        let text = String::from_utf8(raw)
            .map_err(|e| format!("the {what} {}: not UTF-8: {e}", p.display()))?;
        Ok((text, sha))
    };
    let component_model = match (inp.component_model, inp.component_model_receipt) {
        (None, None) => None,
        (Some(p), r) => {
            let text = read_text(p, "component model")?;
            let receipt = r
                .map(|r| read_text(r, "component model's publication receipt"))
                .transpose()?;
            // Without a receipt, the two pinned model files by the pin or nothing: refused here, before any
            // other work (the admission checks it again, `check_publication`)
            if receipt.is_none() && !is_r(&text.0, &model_text) {
                return Err(RECEIPT_MISSING.into());
            }
            Some((text, receipt))
        }
        (None, Some(_)) => {
            return Err(
                "ReceiptMissing: a publication receipt without its component model (refused)"
                    .into(),
            );
        }
    };
    let model_text = model_text.as_str();
    let reproved = verify_plan_proofs(&plan, model, model_text)?;
    let plan = &plan;
    // A symbolic model's bases admitted HERE, after the binding, the plan and the model file are verified, against
    // their manifest and the step's own sampling; then the digests of the bytes the step decodes must be the manifest's
    // (a file replaced between the two reads is refused)
    let bases_sampling = admit_bases_sampling(model, l, inp.bases_dir, &inp.bases)?;
    let (mut ctx, bases_sha256) =
        read_context_digested(model, l, &inp.bases).map_err(|e| e.to_string())?;
    if let Some(b) = &bases_sampling {
        crate::order_loop::bind_bases_digests(b, &bases_sha256)?;
    }
    let sampling = inp.sampling.apply(&mut ctx)?;
    let ctx = ctx;
    // The producers' fields of this call's inputs (the fits' window at this step's offset and every offset of the
    // lower store's chain, from its producer report; refused when not stated), bound to THIS call until it returns:
    // M13 and the closing read them, whatever another call binds or the process declares meanwhile
    let (producer_offsets, producers) = step_producers(
        l,
        inp.sampling.prime_offset,
        lower_read.as_ref().map(|(_, p)| p),
    )?;
    let _producers = crate::certificate::bind_producers(&producers);
    // the inputs read as given, each hashed on the bytes that are decoded
    inputs["bases"] = json!(bases_sha256);
    inputs["bases_sampling"] = json!(bases_sampling);
    inputs["component_model"] = json!(component_model.as_ref().map(|((_, sha), _)| sha));
    inputs["component_model_receipt"] = json!(
        component_model
            .as_ref()
            .and_then(|(_, r)| r.as_ref().map(|(_, sha)| sha))
    );
    // the model's class list is the plan's
    let every = [
        fit_classes(&ctx, 0).map_err(|e| e.to_string())?,
        fit_classes(&ctx, 1).map_err(|e| e.to_string())?,
    ];
    // the plan's rows one to one with the model's enumeration, in its leg order
    plan_rows([&every[0], &every[1]], plan)?;
    // the class records the binding names, each read at <dir>/<id>/class_record.json and verified against the digest
    // the binding states, then bound: the fit data are exactly these bytes, each of the binding's order
    let records = binding.read_records(inp.classes_dir, None)?;
    let bound = binding.bind_records(model, model_text, &records)?;
    // direct records are not the tagged step's
    refuse_direct_in_tagged_step(bound.source().run_form(), "order_l::order_step")?;
    // the solve's admission of every record (order, row form)
    let mut nontrivial = 0usize;
    for ((path, text), class) in records.iter().zip(bound.classes_in_given_order()) {
        let h = bound.header(class).ok_or("reader: no header")?;
        crate::forest_keys::class_records::solve_admission(h, l, inp.row_form)
            .map_err(|e| format!("{path}: {e}"))?;
        let doc: Value = serde_json::from_str(text).map_err(|e| format!("{path}: {e}"))?;
        if doc["keys"].as_array().is_some_and(|k| !k.is_empty()) {
            nontrivial += 1;
        }
    }
    // every class the binding names read: by construction of read_records
    let completeness = json!({"records_read_and_verified": records.len(), "named_by_the_binding": binding.digests().len(),
        "rows_against_the_plan": rows_against_plan});
    // the empty-class rule
    let have: BTreeSet<Vec<String>> = bound.classes_in_given_order().iter().cloned().collect();
    let settled = settle_classes([&every[0], &every[1]], &have, plan)?;
    // the key-text bound
    let all: Vec<Vec<String>> = settled.kept.iter().flatten().cloned().collect();
    let (mut kt, by_bound) = super::order1::class_key_text_bound(
        model,
        bound.source(),
        &all,
        "the multiplet class records (key text)",
    )?;
    for (c, _) in &settled.proved_empty {
        kt.classes.insert(
            canon(c.clone()),
            ClassKeyBound {
                bounds: BoundSet::default(),
                keys: 0,
            },
        );
    }
    let undecided = kt.undecided(MAX_DIMENSION);
    if !undecided.is_empty() {
        return Err(format!(
            "classes whose key text the dimensions up to the limit do not decide: {undecided:?}"
        ));
    }
    // the lower store: verified along its chain above (its producer's pin, the report, the store's digest), decoded
    // here, then admitted for the closing in this call (structure, and at L >= 2 the run's model against it)
    let (lower_store, lower_prov) = match lower_read {
        None => (
            OrderStore::for_model(model, t).map_err(|e| e.to_string())?,
            None,
        ),
        Some((bytes, prov)) => {
            let text =
                String::from_utf8(bytes).map_err(|e| format!("the lower store: not UTF-8: {e}"))?;
            (
                OrderStore::from_native_json(model, &text)
                    .map_err(|e| format!("the lower store: {e}"))?,
                Some(prov),
            )
        }
    };
    if let Some(p) = &lower_prov {
        inputs["lower_store"] = json!({"sha256": p["lower_store_sha256"], "how": "verified against the digest its producer report states"});
        inputs["lower_producer"] =
            json!({"sha256": p["producer_report_sha256"], "pin": p["producer_report_pin"]});
    }
    // a direct run's model is admitted against the DIRECT composition of the lower store (crate::direct_sources)
    let admitted = admit_lower_for_closing(
        model,
        &lower_store,
        l,
        t,
        model_text,
        component_model
            .as_ref()
            .map(|((text, _), receipt)| (text.as_str(), receipt.as_ref().map(|(r, _)| r.as_str()))),
        &producers,
    )?;
    // what the INPUTS allow: the records bound by a gate verdict (order 1), or a lower store whose producer was final
    // (order >= 2); never the rehearsal binding. Not the report's own flag: that one is the one rule's
    // (`provenance::seal`, below and in the CLI once the store is written)
    let inputs_allow = inputs_allow_final(binding.kind(), lower_prov.as_ref());
    // what a result of this step rests on, on the report's first lines (`provenance`, written first by the CLI), with
    // the stated limit. Its `final` is the one rule's for the full step that writes a store (`provenance::decide`):
    // the store's header (L >= 2) carries this object as it is
    let store_final = super::provenance::decide(
        super::provenance::Outcome::Step {
            store_written: true,
            checks_passed: true,
        },
        inputs_allow,
    );
    let mut provenance = step_provenance_of_inputs(binding.kind(), lower_prov.as_ref(), store_final);
    provenance["records_binding_pin"] = json!(inp.binding.pin);
    provenance["limit"] = json!(super::binding::STATED_LIMIT);
    provenance["sampling"] = sampling;
    // The store's header is this object as it is, in the pinned native header bytes (the store exists only when the
    // full step ran to its end); the producer union (every prime offset of the fits this store rests on, its own and
    // its lower chain's) goes into the PRODUCER REPORT only, where its consumers read it
    let (store_provenance, mut provenance) = step_provenance(provenance, &producer_offsets)?;
    // the report's own: the inputs' allowance kept, its `final` sealed by the rule for what this call did
    provenance["inputs_allow_final"] = json!(inputs_allow);
    let mut report = json!({
        "provenance": provenance,
        "step": format!("order {l} at target {t} on class records (feynkit_renorm::mu_ladder::order_l::order_step)"),
        "order": l, "target": t,
        "binding": binding.report(),
        "inputs": inputs,
        "plan": {"sha256": plan_sha256, "proofs_re_run": reproved, "classes": plan.classes.len()},
        "class_records": records.len(), "classes_with_keys": nontrivial,
        "solve_admission": {"order": l, "row_form": inp.row_form, "key_form": crate::networks::formats::KEY_FORM, "value_form": crate::networks::formats::VALUE_FORM},
        "completeness": completeness,
        "fitted_classes": {"ghost0": settled.kept[0].len(), "ghost1": settled.kept[1].len()},
        "proved_empty": settled.proved_empty.iter().map(|(c, r)| json!({"class": c.join(" "), "route": r})).collect::<Vec<_>>(),
        "key_text": {"keys": by_bound.values().sum::<usize>(), "maximal_bounds": kt.bounds().describe()},
        "lower_store": {"admitted": true, "entries": lower_store.entries().iter().map(|e| e.name.clone()).collect::<Vec<_>>(), "target": lower_store.target(), "provenance": lower_prov},
        "model_admission": admitted.admission(),
    });
    // the direct form's stamp (crate::direct): on the report and, below, the store; absent for tagged records (the
    // report and the store are written exactly as before)
    let direct = direct_stamp(bound.source().run_form());
    if let Some(d) = &direct {
        report["solve_admission"]["value_form"] = json!(crate::direct::DIRECT_KEY_FORM);
        report["direct"] = d.clone();
    }
    if inp.admission_only {
        report["stopped"] =
            json!("after the reading and the admissions (--admission-only): no fit, no solve");
        report["seconds"] = json!({"total": t0.elapsed().as_secs_f64()});
        // admission only: never final, whatever the inputs allow
        super::provenance::seal(&mut report, super::provenance::Outcome::AdmissionOnly)?;
        return Ok((report, None));
    }
    let with_empty = WithProvedEmpty {
        inner: &bound,
        empty: settled
            .proved_empty
            .iter()
            .map(|(c, _)| c.clone())
            .collect(),
        order: l,
    };
    let bare = LaurentData::new(&with_empty, l, &ctx.space).map_err(|e| e.to_string())?;
    let data = KeyTextData {
        data: &bare,
        bound: kt.clone(),
    };
    let sel0 = run_classes(&ctx, 0, Some(&every[0])).map_err(|e| e.to_string())?;
    let sel1 = run_classes(&ctx, 1, Some(&every[1])).map_err(|e| e.to_string())?;
    let mut solved = solve_on(&ctx, &data, [&sel0, &sel1], &admitted, t)?;
    // a store resting on a lower store says what that rests on, in its header's first lines; an order-1 store has
    // no lower store: its report states the records' binding, the store keeps its bytes. A store of the direct form
    // carries the direct stamp in its provenance at every order (crate::direct)
    if let Some(d) = &direct {
        let mut p = store_provenance;
        p["direct"] = d.clone();
        solved.order.store.set_provenance(p);
    } else if l >= 2 {
        solved.order.store.set_provenance(store_provenance);
    }
    let rs = &solved.restoring.result;
    // existence: what was tested (the necessary-and-sufficient rank test), and, as an observation deciding nothing,
    // the conditions with a listed class in which X is non-zero. The graded route (a symbolic model) takes no rank
    // test: `existence` is absent there, not empty
    let existence = rs.outcome.test().map(|ex| json!({
        "test": "-X in b(U), U the span the conditions allow: rank b(U) = rank [b(U) | -X] at the analysis point (necessary and sufficient)",
        "conditions": ex.conditions,
        "rank b(U)": ex.rank,
        "rank [b(U) | -X]": ex.rank_with_x,
        "exists": ex.exists(),
        "existence conditions": ex.per_direction.len(),
        "existence conditions met": ex.per_direction.iter().filter(|c| c.met).count(),
        "observation, deciding nothing: conditions with a listed class where X is non-zero (vanishing there is neither necessary nor in general sufficient)":
            ex.x_nonzero_in_listed().iter().map(|c| (c.direction.clone(), c.x_nonzero_in.iter().map(|k| k.join(" ")).collect::<Vec<_>>())).collect::<BTreeMap<_, _>>(),
    }));
    report["restoring_solve"] = json!({"unknowns": rs.unknowns, "allowed": rs.allowed, "rank_allowed": rs.rank_allowed,
        "nonzero": rs.nonzero().len(), "flag": format!("{:?}", rs.flag()), "rule": solved.restoring.normalisation_rule});
    if let Some(existence) = existence {
        report["restoring_solve"]["existence"] = existence;
    }
    // The fits' verification stated in the record (a consumer's ledger reads it); the step's guard refused every
    // unverified fit before the closing (refuse_unverified_fits in solve_on)
    let verifications: Vec<&crate::orders::Verification> =
        solved.fits.iter().flat_map(|g| g.values().map(|m| &m.dimensions.verification)).collect();
    let verified = verifications.iter().filter(|v| matches!(v, crate::orders::Verification::Verified(_))).count();
    report["fit_verification"] = json!({"fits": verifications.len(), "verified": verified,
        "unverified": verifications.len() - verified,
        "guard": "order_l::refuse_unverified_fits, after the fits and before the closing"});
    // a symbolic model: the certificates per power of N_g and the verification (absent on the numeric route)
    if let Some(g) = &rs.graded {
        report["restoring_solve"]["graded"] = g.to_json();
    }
    report["loop_checks"] = json!(solved.order.checks);
    // direct data: the checks that do not apply, by name with the reason, and the count of PASSED checks without
    // them; absent for tagged data (their reports unchanged)
    if !solved.order.not_applicable.is_empty() {
        report["loop_checks_not_applicable"] = json!(solved
            .order
            .not_applicable
            .iter()
            .map(|(c, r)| json!({"check": c, "status": "not_applicable", "reason": r}))
            .collect::<Vec<_>>());
        report["loop_checks_passed"] = json!(solved.order.checks.len());
    }
    // the zero decisions the closing consumed, per class, with their fields
    report["closing_zero_decisions"] =
        crate::order_loop::published_zero_decisions(ctx.model, &solved.order.wz_classes, &solved.order.zero_decisions)
            .map_err(|e| e.to_string())?;
    report["store_entries"] = json!(
        solved
            .order
            .store
            .entries()
            .iter()
            .map(|e| e.name.clone())
            .collect::<Vec<_>>()
    );
    report["trees_below"] = json!(
        solved
            .trees_below
            .iter()
            .map(|(o, s)| json!({"order": o, "upto": s.upto}))
            .collect::<Vec<_>>()
    );
    report["seconds"] = json!({"steps": solved.seconds, "total": t0.elapsed().as_secs_f64()});
    // not final until the caller has WRITTEN the store and re-sealed the report (`Outcome::Step { store_written: true,
    // . }`)
    super::provenance::seal(
        &mut report,
        super::provenance::Outcome::Step {
            store_written: false,
            checks_passed: true,
        },
    )?;
    Ok((report, Some(solved)))
}

/// The direct form's stamp of a step's report and store (`None` for tagged data): the value form and the option
/// (recorded in every run report and store).
fn direct_stamp(form: crate::direct::DataForm) -> Option<Value> {
    form.option().map(|o| {
        json!({"value_form": crate::direct::DIRECT_KEY_FORM, crate::direct::OPTION_FIELD: o.label()})
    })
}

/// The classes a partial step on NAMED classes takes as ZERO DATA: the classes the run's plan PROVES empty (status
/// `proved empty`; every proof re-run at admission with its class's identity, [`Plan3::verify_proofs`]) that
///
/// 1. `b_d` couples into a ghost-number-1 class taken (`couplings`, sorted fields), or
/// 2. share a basis element (`elements`: per element its name and classes) with a class fitted, taken or already zero
///    data: a subset fit separates an element only from the rows of ALL its classes (the hermitian pairs
///    `gh_X F src_F` / `gh_X Fbar src_Fbar` carry the `hermitian+` and `hermitian-` elements, proportional on one
///    class alone), so the partner the plan proves empty enters as zero data, as in the full step.
///
/// Closed under both. A partner the plan does NOT prove empty is never zero: it is left out and the fit names the
/// kernel. Each class is returned in its row's leg order (`rows`, [`plan_rows`]) with the reason.
#[must_use]
pub fn zero_data_classes(
    taken: [&[Vec<String>]; 2],
    couplings: &BTreeMap<Vec<String>, BTreeSet<Vec<String>>>,
    elements: &[(String, Vec<Vec<String>>)],
    rows: &BTreeMap<Vec<String>, &crate::group_plan::plan3::Plan3Class>,
) -> Vec<(Vec<String>, String)> {
    let by_identity: BTreeMap<Vec<String>, (&Vec<String>, &crate::group_plan::plan3::Plan3Class)> =
        rows.iter()
            .map(|(e, r)| (canon(e.clone()), (e, *r)))
            .collect();
    let proved = |z: &Vec<String>| {
        by_identity
            .get(z)
            .filter(|(_, p)| p.status == Some(ClassStatus::ProvedEmpty))
            .map(|(e, p)| {
                let route = p
                    .proof
                    .as_ref()
                    .and_then(|x| x["route"].as_str())
                    .unwrap_or("?")
                    .to_owned();
                ((*e).clone(), route)
            })
    };
    let mut have: BTreeSet<Vec<String>> = taken
        .iter()
        .flat_map(|x| x.iter())
        .map(|c| canon(c.clone()))
        .collect();
    let mut out: Vec<(Vec<String>, String)> = Vec::new();
    for c in taken[1] {
        for z in couplings.get(&canon(c.clone())).into_iter().flatten() {
            if have.contains(z) {
                continue;
            }
            if let Some((e, route)) = proved(z) {
                have.insert(z.clone());
                out.push((e, format!("b_d couples it into the ghost-1 class taken {}; proved empty in the run's plan (route {route}), its proof re-run at admission", c.join(" "))));
            }
        }
    }
    loop {
        let mut added = false;
        for (name, classes) in elements {
            let cs: Vec<Vec<String>> = classes.iter().map(|c| canon(c.clone())).collect();
            let Some(anchor) = cs.iter().find(|c| have.contains(*c)).cloned() else {
                continue;
            };
            for z in &cs {
                if have.contains(z) {
                    continue;
                }
                if let Some((e, route)) = proved(z) {
                    have.insert(z.clone());
                    added = true;
                    out.push((e, format!("shares the basis element {name} with the fitted class {} (a subset fit separates an element only on all its classes); proved empty in the run's plan (route {route}), its proof re-run at admission", anchor.join(" "))));
                }
            }
        }
        if !added {
            break;
        }
    }
    out
}

// ============================================================================================ 3. a named subset

/// The order-L step's fits on a NAMED SUBSET of classes (`fitted[g]`, sorted fields; the fits carry the subset's mark
/// and never close an order) and what a subset allows to read: `deltaS^(L)` per pole, `X_L` on every ghost-number-1
/// class taken and C2 there ([`crate::order_loop::partial_closing`], with the ghost-number-0 classes `zero0` that `b_d`
/// couples in claimed zero and re-run on `own_model`), C3 and the parts of `hatDelta*^(L)[0]`
/// ([`crate::order_loop::partial_extras`]). Every text in the report is the crate's canonical text (native namespaces).
///
/// # Errors
///
/// The refusals of the fits and of the partial closing. Private: only [`partial_step`] calls it, on the admitted
/// records.
#[allow(clippy::too_many_arguments)]
fn partial_order(
    ctx: &OrderContext,
    data: &dyn ClassData,
    fitted: [&[Vec<String>]; 2],
    zero0: &BTreeMap<Vec<String>, String>,
    own_model: Option<&str>,
    lower: &OrderStore,
    target: u32,
    reason: &str,
) -> Res<Value> {
    let t0 = std::time::Instant::now();
    let sel = [
        ClassSelection::subset(fitted[0], reason),
        ClassSelection::subset(fitted[1], reason),
    ];
    let [g0, g1] = fit_order(
        ctx,
        data,
        [&sel[0], &sel[1]],
        target,
        &FitOptions::default(),
    )
    .map_err(|e| format!("fits: {e}"))?;
    let couplings = crate::order_loop::bd_couplings(ctx).map_err(|e| e.to_string())?;
    let pc = crate::order_loop::partial_closing(
        ctx, lower, &g0, &g1, fitted[0], fitted[1], zero0, own_model, &couplings, target,
    )
    .map_err(|e| format!("partial closing: {e}"))?;
    let px = crate::order_loop::partial_extras(ctx, lower, &g0, &g1, fitted[0], fitted[1], target)
        .map_err(|e| format!("partial extras: {e}"))?;
    let text = |f: &crate::functional::LocalFunctional| {
        symbolica::atom::AtomCore::to_canonical_string(f.density().expression())
    };
    Ok(json!({
        "order": ctx.order, "target": target, "reason": reason,
        "fitted": {"ghost0": fitted[0].iter().map(|c| c.join(" ")).collect::<Vec<_>>(), "ghost1": fitted[1].iter().map(|c| c.join(" ")).collect::<Vec<_>>()},
        "fits": {"ghost0": g0.keys().map(|k| format!("({}, {})", k.0, k.1)).collect::<Vec<_>>(), "ghost1": g1.keys().map(|k| format!("({}, {})", k.0, k.1)).collect::<Vec<_>>()},
        "deltaS per pole": pc.singular.iter().map(|(j, f)| (format!("eps^-{j}"), json!(text(f)))).collect::<serde_json::Map<_, _>>(),
        "X_L per ghost-1 class taken": pc.breaking.iter().map(|(c, f)| (c.join(" "), json!({"text": text(f), "zero": f.is_zero()}))).collect::<serde_json::Map<_, _>>(),
        "C2 closed": pc.closed,
        "defaults": pc.defaults,
        "missing inputs": pc.missing.len(),
        "C3: P c1[0, k] decided zero": px.step2.iter().map(|((c, k), z)| (format!("{} k={k}", c.join(" ")), json!(z))).collect::<serde_json::Map<_, _>>(),
        "not closable on the set": px.not_closable,
        "subsets": pc.subsets,
        "seconds": t0.elapsed().as_secs_f64(),
    }))
}

/// The inputs of [`partial_step`]: as [`StepInputs`], the records those of the NAMED classes only.
pub struct PartialInputs<'a> {
    pub model: &'a Model,
    /// The run's model FILE (as in [`StepInputs::model_file`]).
    pub model_file: &'a std::path::Path,
    /// The directory of the class records: only `<dir>/<id>/class_record.json` of the NAMED ids is read.
    pub classes_dir: &'a std::path::Path,
    /// The named classes' ids (fields joined by `_`), each once; each must be a class the binding names.
    pub classes: &'a [String],
    pub bases: BasesPaths,
    pub order: u32,
    pub target: u32,
    /// The store of the orders below: its FILE and, when given, its producer's report FILE with that report's pin (read
    /// along their chain, [`LowerInput`]); without one the store is read as given and the report says so.
    pub lower_store: &'a std::path::Path,
    pub lower_producer: Option<(&'a std::path::Path, &'a str)>,
    /// The run's plan /3 FILE (as in [`StepInputs::plan_file`]).
    pub plan_file: &'a std::path::Path,
    /// The run's row form.
    pub row_form: &'a str,
    /// The binding of the records, required ([`VerifiedBinding::admit`], as in [`order_step`]).
    pub binding: BindingInput<'a>,
    /// The seed and prime offset of the matching context (as in [`StepInputs::sampling`]).
    pub sampling: Sampling,
}

/// The order-L step's fits on the NAMED classes' records and what a subset allows to read ([`partial_order`]), the
/// whole admission in here: the plan from its text, the run's binding
/// ([`VerifiedBinding::admit`]: the pin, the place, the end gate), every proof re-run, the plan's rows one to one with
/// the enumeration ([`plan_rows`]); every record through the reader and the solve's admission, each class once
/// (`DuplicateClass`, by identity), byte-equal to the binding's record of its class, joined to its row in the row's leg
/// order (`LegOrder`), its row generated (`RecordForClassNotComputed`); the plan's proved-empty classes `b_d` couples
/// in, closed under shared basis elements, as ZERO DATA ([`zero_data_classes`]); the records as fit data only as
/// [`BoundRecords`].
///
/// # Errors
///
/// Every refusal by name.
pub fn partial_step(inp: &PartialInputs<'_>) -> Res<Value> {
    crate::certificate::bd_prunes_not_carried("mu_ladder/order_l.rs:partial_step", || {
        partial_step_body(inp)
    })
}

/// The body of `partial_step`, inside its not-carried scope (a non-closing entry).
fn partial_step_body(inp: &PartialInputs<'_>) -> Res<Value> {
    let (model, order, target) = (inp.model, inp.order, inp.target);
    // The sampling's prime offset is admitted before anything is read or any window is built
    inp.sampling.check()?;
    // the hash chain, each file verified before it is decoded, as in order_step
    let Chain {
        binding,
        plan,
        plan_sha256,
        model_text,
        mut inputs,
    } = read_chain(&inp.binding, inp.plan_file, inp.model_file, order)?;
    binding.check_plan_rows(&plan)?;
    // a partial step fits the records of the order it reads: never on the rehearsal binding
    if binding.kind() == BindingKind::RehearsalIndex {
        return Err("RehearsalNotLowerStore: the rehearsal binding takes order-1 data only as the lower store of a higher target; a partial step's records need the run's gate verdict (refused)".into());
    }
    // the lower store: along its chain when its producer's report is given (verified, then decoded); else as given
    let (lower_bytes, lower_prov) = match inp.lower_producer {
        Some((producer, pin)) => read_lower(
            &LowerInput {
                store: inp.lower_store,
                producer,
                producer_pin: pin,
            },
            order,
            target,
        )?,
        None => {
            let bytes = std::fs::read(inp.lower_store)
                .map_err(|e| format!("the lower store {}: {e}", inp.lower_store.display()))?;
            let prov = json!({"final": false, "lower_store_binding": null,
                "note": "NOT FINAL: the lower store's producer report was not given (its provenance is unknown)",
                "lower_store_sha256": crate::group_graphs::sha256_hex(&bytes)});
            (bytes, prov)
        }
    };
    let lower_text =
        String::from_utf8(lower_bytes).map_err(|e| format!("the lower store: not UTF-8: {e}"))?;
    let lower_store = OrderStore::from_native_json(model, &lower_text)
        .map_err(|e| format!("the lower store: {e}"))?;
    let model_text = model_text.as_str();
    let reproved = verify_plan_proofs(&plan, model, model_text)?;
    let (mut ctx, bases_sha256) =
        read_context_digested(model, order, &inp.bases).map_err(|e| e.to_string())?;
    let sampling = inp.sampling.apply(&mut ctx)?;
    let ctx = ctx;
    // As in order_step, bound to this call (its partial closing applies b_d to the lower store's functionals)
    let (producer_offsets, producers) =
        step_producers(order, inp.sampling.prime_offset, Some(&lower_prov))?;
    let _producers = crate::certificate::bind_producers(&producers);
    inputs["bases"] = json!(bases_sha256);
    inputs["lower_store"] = json!({"sha256": lower_prov["lower_store_sha256"]});
    inputs["lower_producer"] = json!({"sha256": lower_prov["producer_report_sha256"], "pin": lower_prov["producer_report_pin"]});
    let every = [
        fit_classes(&ctx, 0).map_err(|e| e.to_string())?,
        fit_classes(&ctx, 1).map_err(|e| e.to_string())?,
    ];
    let rows = plan_rows([&every[0], &every[1]], &plan)?;
    // the named records, each read at <dir>/<id>/class_record.json and verified against the digest the binding states
    // for it, then bound: the fit data are exactly these bytes, each of the binding's order
    let records = binding.read_records(inp.classes_dir, Some(inp.classes))?;
    let bound = binding.bind_records(model, model_text, &records)?;
    // a partial step fits with the TAGGED readouts (fit_order): direct records are refused here, at admission (the
    // direct subset readouts are not built)
    admit_partial_form(bound.source().run_form())?;
    let mut fitted: [Vec<Vec<String>>; 2] = [Vec::new(), Vec::new()];
    let mut seen: BTreeSet<Vec<String>> = BTreeSet::new();
    let mut taken = Vec::new();
    for ((path, text), class) in records.iter().zip(bound.classes_in_given_order()) {
        let class = class.clone();
        if !seen.insert(canon(class.clone())) {
            return Err(format!(
                "DuplicateClass: the class {} is given twice (by identity, whatever the leg order) (refused)",
                class.join(" ")
            ));
        }
        let h = bound.header(&class).ok_or("reader: no header")?;
        crate::forest_keys::class_records::solve_admission(h, order, inp.row_form)
            .map_err(|e| format!("{path}: {e}"))?;
        // the record joined to its plan row by the full ordered identity; the row must be generated
        match rows.get(&class) {
            Some(r) if r.status == Some(ClassStatus::Generated) => {}
            Some(r) => {
                return Err(format!(
                    "RecordForClassNotComputed: the record of {} is for a row the plan does not list as computed ({}) (refused)",
                    class.join(" "),
                    r.status.map_or("pending", ClassStatus::as_str)
                ));
            }
            None => {
                return Err(format!(
                    "LegOrder: the record lists its legs as {}, which is no enumerated class's row in its leg order (refused, never reordered)",
                    class.join(" ")
                ));
            }
        }
        let g: i32 = class
            .iter()
            .map(|x| model.fields().field(x).map(|i| i.ghost_number))
            .sum::<Result<i32, _>>()
            .map_err(|e| e.to_string())?;
        fitted[usize::from(g == 1)].push(class.clone());
        taken.push(json!({"class": class.join(" "), "path": path,
            "sha256": crate::group_graphs::sha256_hex(text.as_bytes())}));
    }
    // the plan's proved-empty classes b_d couples in, closed under shared basis elements: zero data
    let couplings = crate::order_loop::bd_couplings(&ctx).map_err(|e| e.to_string())?;
    let mut elements: Vec<(String, Vec<Vec<String>>)> = Vec::new();
    for g in [0, 1] {
        let b = crate::orders::all_order(&ctx, g)
            .map_err(|e| format!("the all-order basis, ghost number {g}: {e}"))?;
        elements.extend(
            b.elements
                .iter()
                .map(|e| (e.name.clone(), e.classes.clone())),
        );
    }
    let proved_empty = zero_data_classes([&fitted[0], &fitted[1]], &couplings, &elements, &rows);
    let all: Vec<Vec<String>> = fitted.iter().flatten().cloned().collect();
    let (mut kt, _) = super::order1::class_key_text_bound(
        model,
        bound.source(),
        &all,
        "the multiplet class records (key text)",
    )?;
    for (e, _) in &proved_empty {
        kt.classes.insert(
            canon(e.clone()),
            ClassKeyBound {
                bounds: BoundSet::default(),
                keys: 0,
            },
        );
        let g: i32 = e
            .iter()
            .map(|x| model.fields().field(x).map(|i| i.ghost_number))
            .sum::<Result<i32, _>>()
            .map_err(|x| x.to_string())?;
        fitted[usize::from(g == 1)].push(e.clone());
    }
    let with_empty = WithProvedEmpty {
        inner: &bound,
        empty: proved_empty.iter().map(|(e, _)| e.clone()).collect(),
        order,
    };
    let bare = LaurentData::new(&with_empty, order, &ctx.space).map_err(|e| e.to_string())?;
    let data = KeyTextData {
        data: &bare,
        bound: kt,
    };
    let none = BTreeMap::new();
    let mut report = partial_order(
        &ctx,
        &data,
        [&fitted[0], &fitted[1]],
        &none,
        None,
        &lower_store,
        target,
        "a partial step on named classes",
    )?;
    // a partial step is a DIAGNOSTIC: never final, whatever its lower store's producer says; the producer's own flag
    // stays nested under `lower_store.final`; the flag is the one rule's
    report["provenance"] = json!({
        "note": "a partial step is a diagnostic (no model admission, no closing): never final; the lower store's own provenance is under lower_store",
        "lower_store_binding": lower_prov["lower_store_binding"],
        "lower_producer_pin": lower_prov["producer_report_pin"], "records_binding_pin": inp.binding.pin,
        "limit": super::binding::STATED_LIMIT, "sampling": sampling, "producer_offsets": producer_offsets});
    super::provenance::seal(&mut report, super::provenance::Outcome::Partial)?;
    report["lower_store"] = lower_prov;
    report["inputs"] = inputs;
    report["binding"] = binding.report().clone();
    report["plan"] = json!({"sha256": plan_sha256, "proofs_re_run": reproved});
    report["proofs_re_run"] = json!(reproved);
    report["proved empty, zero data"] = json!(
        proved_empty
            .iter()
            .map(|(c, r)| (c.join(" "), r.clone()))
            .collect::<BTreeMap<_, _>>()
    );
    report["records"] = json!(taken);
    Ok(report)
}

/// `a` and `b` (canonical texts in the crate's namespaces) equal by value: the certified zero of the difference
/// (the one zero decision). `None`: undecided.
///
/// # Errors
///
/// A text that does not parse; the zero test's refusals.
pub fn same_text_value(model: &Model, a: &str, b: &str) -> Res<Option<bool>> {
    let fa = crate::functional::LocalFunctional::from_native(model.fields(), a)
        .map_err(|e| e.to_string())?;
    let fb = crate::functional::LocalFunctional::from_native(model.fields(), b)
        .map_err(|e| e.to_string())?;
    let d = crate::functional::LocalFunctional::integrate(fa.density() - fb.density())
        .map_err(|e| e.to_string())?;
    // the written-zero short cut behind the field check (orders::written_zero) the step's fields
    // (orders::step_zero_fields)
    let fields = crate::orders::step_zero_fields(model);
    if crate::orders::written_zero(model, &d, &fields).map_err(|e| e.to_string())? {
        return Ok(Some(true));
    }
    let z = crate::orders::certified_zero_in(model, &d, &crate::dirac_basis::DecisionRule::interim(), None, &fields)
        .map_err(|e| e.to_string())?;
    Ok(z.agreed())
}
