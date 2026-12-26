//! The checks of bookkeeping B\* on stored remainders: C4, C6 on stored data, C10 (a), (a'), (b), (c), C11, C12, and
//! the admission check of C10 (a').
//!
//! Every check is specified, not by the Python code it is compared with (the oracle's `orders` module ); the places
//! where this module follows the bookkeeping rules against that code are named in the function docs: one-leg classes,
//! the admission record with the model's fingerprint instead of a boolean (recommended), the vacuous C12 witness, a
//! store fitted in reduced dimensions, and a tree coefficient beyond its window.
//!
//! | check | function | refuses |
//! |---|---|---|
//! | S33, C4, C6 (stored), C11 window | [`check_insertable`] | a store of a lower target; a missing `hatDelta<L>` or `E<L>` (unless a valid C10 (a') record stands for it); a B\* entry with the wrong bookkeeping, vertex flag or loop order; a key outside the window; `E<L>` not equal to `-sum_(r-k=n) deltaS<L>_eta` (truncated or shifted); a non-hatted coordinate of `hatDelta<L>[(0, 0)]`; a `DeltaS<L>` that is not barred or has another key; reduced fit dimensions |
//! | C10 | [`check_class_coverage`] | a class of `F^0_L` without `E<L>`, of `F^1_L ∪ T_L` without `hatDelta<L>` (two legs or more; one-leg classes must be listed as not insertable); a wrong tree part on any stored class and key; an antighost or auxiliary leg on a B\* entry |
//! | C11 | [`check_prefix`] | a key of the old store whose value changes in the store rebuilt for a higher target; an uncertified key |
//! | C12 | [`check_tag_witness`] | a tagged key of a ghost-0 graph; a tagged key or a hatted object in the pole atom of an ordinary child |
//! | C10 (a') admission | [`admission_check`] | O1-O3 on a format-2 model file (projector with one chirality per Dirac field on every leg of every ghost-0 rule, sources included; no hatted object, tag or `d`; massless `PSlash/P^2` fermion propagators, full bosonic metrics, no fermion two-point tree rule) |

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Map, Value};
use sha2::{Digest, Sha256};

pub use crate::store::records::{
    ADMISSION_VERSION, AdmissionRecord, AdmissionRow, StructuralZero, TagWitness,
};
use crate::{
    remainders::{
        BstarError, Coords, Form, INSERTION_FORM_W, PlainEntry, PlainStore, add, auxiliary_window,
        describe, is_zero, neg, total,
    },
    store::{Bookkeeping, ClassRecords, LaurentKey, Role, class_record_problem},
};

type Result<T> = std::result::Result<T, BstarError>;

fn insert_err(msg: impl Into<String>) -> BstarError {
    BstarError::Insertability(msg.into())
}

fn cover_err(msg: impl Into<String>) -> BstarError {
    BstarError::Coverage(msg.into())
}

fn input(msg: impl Into<String>) -> BstarError {
    BstarError::Input(msg.into())
}

fn class_text(c: &[String]) -> String {
    let parts: Vec<String> = c.iter().map(|x| format!("'{x}'")).collect();
    if parts.len() == 1 {
        format!("({},)", parts[0])
    } else {
        format!("({})", parts.join(", "))
    }
}

fn sorted(c: &[String]) -> Vec<String> {
    let mut c = c.to_vec();
    c.sort();
    c
}

// ------------------------------------------------------------------------------------------ names

/// `(L, vertex)` of a B\* entry name (`E<L>`, `hatDelta<L>`: vertices;
/// `deltaS<L>_eta`, `Lambda<L>`: auxiliary); `None` for any other name.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::checks::bstar_name;
///
/// assert_eq!(bstar_name("hatDelta2"), Some((2, true)));
/// assert_eq!(bstar_name("deltaS1_eta"), Some((1, false)));
/// assert_eq!(bstar_name("DeltaS1"), None);
/// assert_eq!(bstar_name("E0"), None);
/// ```
pub fn bstar_name(name: &str) -> Option<(u32, bool)> {
    let number = |t: &str| -> Option<u32> {
        (!t.is_empty() && !t.starts_with('0') && t.bytes().all(|b| b.is_ascii_digit()))
            .then(|| t.parse().ok())
            .flatten()
    };
    if let Some(t) = name.strip_prefix("hatDelta") {
        return number(t).map(|l| (l, true));
    }
    if let Some(t) = name.strip_prefix("Lambda") {
        return number(t).map(|l| (l, false));
    }
    if let Some(t) = name
        .strip_prefix("deltaS")
        .and_then(|t| t.strip_suffix("_eta"))
    {
        return number(t).map(|l| (l, false));
    }
    if let Some(t) = name.strip_prefix('E') {
        return number(t).map(|l| (l, true));
    }
    None
}

/// The key windows on every B\* entry at the store's recorded target (C4, C11).
/// B\* entries are identified by name and must carry bookkeeping `B`, the
/// vertex flag of their kind and the loop order of their name; every other
/// entry with bookkeeping `B` is held to the same windows. `top` (C11 on a
/// stored prefix): an entry of loop order `>= T` is passed over (the one-loop
/// `hatDelta1` of a store of target 1).
pub fn check_bstar_keys(store: &PlainStore, top: bool) -> Result<()> {
    let t = store.target;
    for e in &store.entries {
        if let Some((l, vertex)) = bstar_name(&e.name) {
            if e.bookkeeping != Bookkeeping::B {
                return Err(insert_err(format!(
                    "entry '{}': a B* entry has bookkeeping 'B', got '{}' (the key checks would not see it)",
                    e.name,
                    e.bookkeeping.as_str()
                )));
            }
            if e.vertex != vertex {
                let kind = if vertex {
                    "a vertex"
                } else {
                    "an auxiliary entry (vertex = False)"
                };
                return Err(insert_err(format!(
                    "entry '{}': a B* entry of this name is {kind}",
                    e.name
                )));
            }
            if e.loop_order != l {
                return Err(insert_err(format!(
                    "entry '{}': loop order {}, the name says {l}",
                    e.name, e.loop_order
                )));
            }
        } else if e.bookkeeping != Bookkeeping::B {
            continue;
        }
        let l = e.loop_order;
        if l >= t && top {
            continue;
        }
        if l >= t {
            return Err(insert_err(format!(
                "entry '{}': a B* entry of loop order {l} in a store of target {t}",
                e.name
            )));
        }
        let depth = i64::from(t - l);
        if e.vertex {
            let bad: Vec<LaurentKey> = e
                .keys()
                .into_iter()
                .filter(|k| k.1 != 0 || i64::from(k.0) > depth)
                .collect();
            if !bad.is_empty() {
                return Err(insert_err(format!(
                    "entry '{}': keys {}; a B* vertex has the keys (n, 0) with 0 <= n <= T - L = {depth}",
                    e.name,
                    keys_text(&bad)
                )));
            }
        } else {
            let bad: Vec<LaurentKey> = e
                .keys()
                .into_iter()
                .filter(|k| {
                    let kk = -i64::from(k.1);
                    !(1 <= kk && kk <= i64::from(l) && i64::from(k.0) - kk <= depth)
                })
                .collect();
            if !bad.is_empty() {
                return Err(insert_err(format!(
                    "entry '{}': auxiliary keys {} outside the window (r, -k), 1 <= k <= {l}, r - k <= {depth}",
                    e.name,
                    keys_text(&bad)
                )));
            }
        }
    }
    Ok(())
}

fn keys_text(keys: &[LaurentKey]) -> String {
    let parts: Vec<String> = keys.iter().map(|(r, e)| format!("({r}, {e})")).collect();
    format!("[{}]", parts.join(", "))
}

/// C6 on stored data: for every `L <= T - 1` with `E<L>` stored,
/// `deltaS<L>_eta` is stored and `E<L>[n] = -sum_(r-k=n) deltaS<L>_eta[(r,
/// -k)]` for every `0 <= n <= T - L` (a truncated or shifted `E<L>` fails
/// here); with `hatDelta<L>` stored, `Lambda<L>` is stored (its tree part is
/// C10 (b)).
pub fn check_stored_identities(store: &PlainStore) -> Result<()> {
    let t = store.target;
    for l in 1..t {
        if store.entry(&format!("hatDelta{l}")).is_some()
            && store.entry(&format!("Lambda{l}")).is_none()
        {
            return Err(insert_err(format!(
                "the store has hatDelta{l} but no Lambda{l} (its auxiliary keys)"
            )));
        }
        let Some(e) = store.entry(&format!("E{l}")) else {
            continue;
        };
        let aux = store.entry(&format!("deltaS{l}_eta")).ok_or_else(|| {
            insert_err(format!(
                "the store has E{l} but no deltaS{l}_eta (its auxiliary keys)"
            ))
        })?;
        for n in 0..=t - l {
            let parts: Vec<Coords> = aux
                .keys()
                .into_iter()
                .filter(|k| i64::from(k.0) + i64::from(k.1) == i64::from(n))
                .map(|k| aux.coefficient(k))
                .collect();
            let sum = add(&e.coefficient((n, 0)), &total(parts.iter()));
            if !is_zero(&sum) {
                return Err(insert_err(format!(
                    "entry 'E{l}', key ({n}, 0): E{l}[{n}] + sum_(r-k={n}) deltaS{l}_eta[(r, -k)] = {}, not zero (a truncated or shifted E{l}; C6)",
                    describe(&sum)
                )));
            }
        }
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------ C12

fn record_keys(v: &Value, what: &str) -> Result<Vec<(u32, u32)>> {
    let mut out = Vec::new();
    let mut bad = Vec::new();
    for k in v.as_array().into_iter().flatten() {
        let a: Vec<i64> = k
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(Value::as_i64)
            .collect();
        if a.len() != 2 || a[0] < 0 || a[1] < 1 {
            bad.push(format!(
                "({})",
                a.iter().map(i64::to_string).collect::<Vec<_>>().join(", ")
            ));
        } else {
            out.push((a[0] as u32, a[1] as u32));
        }
    }
    if !bad.is_empty() {
        return Err(input(format!(
            "{what}: C12 keys (r, k) have r >= 0 and k >= 1, got [{}]",
            bad.join(", ")
        )));
    }
    Ok(out)
}

/// One proper subgraph of a computed graph (C12 (ii)): `ordinary` if it does
/// not contain the ghost-number-1 vertex; `keys` the non-zero keys `(r, k)` of
/// its pole atom; `hatted` whether that atom has a hatted object (the rule C12:
/// an explicit hatted head, `eta`, `dh`, or a full Dirac object with a non-zero
/// hatted part; a full bosonic object of `V` is not split).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ChildTagRecord {
    /// The child's name.
    pub child: String,
    /// Not containing the ghost-number-1 vertex.
    pub ordinary: bool,
    /// The non-zero keys of its pole atom.
    pub keys: Vec<(u32, u32)>,
    /// A hatted object in its pole atom.
    pub hatted: bool,
}

/// One computed graph: ghost number, order, non-zero keys of `K_f T_G Rbar_eta G`, children.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GraphTagRecord {
    /// The graph's name.
    pub graph: String,
    /// Its ghost number.
    pub ghost_number: i32,
    /// Its order (needed for a witness of C10 (a')).
    pub order: Option<u32>,
    /// The non-zero keys.
    pub keys: Vec<(u32, u32)>,
    /// Its proper subgraphs.
    pub children: Vec<ChildTagRecord>,
}

/// The fields of a JSON object, refused when one of `required` is missing or
/// a field outside `required` is present (C12 records are read fail-closed:
/// a missing flag is never read as "clean").
fn exact_fields<'a>(v: &'a Value, required: &[&str], what: &str) -> Result<&'a Map<String, Value>> {
    let o = v
        .as_object()
        .ok_or_else(|| input(format!("{what}: a JSON object is needed, got {v}")))?;
    let missing: Vec<&&str> = required.iter().filter(|f| !o.contains_key(**f)).collect();
    if !missing.is_empty() {
        return Err(input(format!(
            "{what}: the fields {missing:?} are missing (refused, never defaulted)"
        )));
    }
    let unknown: Vec<&String> = o
        .keys()
        .filter(|k| !required.contains(&k.as_str()))
        .collect();
    if !unknown.is_empty() {
        return Err(input(format!("{what}: unknown fields {unknown:?}")));
    }
    Ok(o)
}

fn json_bool(v: &Value, what: &str) -> Result<bool> {
    v.as_bool()
        .ok_or_else(|| input(format!("{what}: a boolean is needed, got {v}")))
}

fn json_int(v: &Value, what: &str) -> Result<i64> {
    v.as_i64()
        .ok_or_else(|| input(format!("{what}: an integer is needed, got {v}")))
}

impl GraphTagRecord {
    /// Reads a JSON record with exactly the fields `graph`, `ghost_number`,
    /// `order`, `keys`, `children` (each child exactly `child`, `ordinary`,
    /// `keys`, `hatted`); a missing or unknown field, keys with `r < 0` or
    /// `k < 1`, and an order below 1 are refused.
    pub fn from_json(v: &Value) -> Result<Self> {
        let name = v
            .get("graph")
            .and_then(Value::as_str)
            .unwrap_or("?")
            .to_owned();
        let what = format!("graph {name}");
        let o = exact_fields(
            v,
            &["graph", "ghost_number", "order", "keys", "children"],
            &what,
        )?;
        let keys = record_keys(&o["keys"], &what)?;
        let mut children = Vec::new();
        for c in o["children"]
            .as_array()
            .ok_or_else(|| input(format!("{what}: children is a list")))?
        {
            let child = c
                .get("child")
                .and_then(Value::as_str)
                .unwrap_or("?")
                .to_owned();
            let cw = format!("{what}, child {child}");
            let co = exact_fields(c, &["child", "ordinary", "keys", "hatted"], &cw)?;
            children.push(ChildTagRecord {
                keys: record_keys(&co["keys"], &format!("child {child}"))?,
                ordinary: json_bool(&co["ordinary"], &cw)?,
                hatted: json_bool(&co["hatted"], &cw)?,
                child,
            });
        }
        let order = json_int(&o["order"], &what)?;
        if order < 1 {
            return Err(input(format!(
                "{what}: the order of a computed graph is an integer >= 1, got {order}"
            )));
        }
        Ok(GraphTagRecord {
            ghost_number: json_int(&o["ghost_number"], &what)? as i32,
            graph: name,
            order: Some(order as u32),
            keys,
            children,
        })
    }
}

/// C12, per graph: (i) a ghost-number-0 graph has keys `(0, k)`
/// only; (ii) the pole atom of every ordinary child, in ghost-0 and ghost-1
/// parents alike, has no key with `r >= 1` and no hatted object. With
/// `raise_on_violation` the violations raise [`BstarError::TagWitness`] naming
/// graph, child and key (a failure withdraws every C10 (a') record). An empty
/// set of records gives `graphs = 0`, which no structural zero accepts.
pub fn check_tag_witness(
    records: &[GraphTagRecord],
    raise_on_violation: bool,
) -> Result<TagWitness> {
    let mut out = Vec::new();
    let mut orders = BTreeSet::new();
    let mut children = 0;
    for rec in records {
        if let Some(o) = rec.order {
            orders.insert(o);
        }
        if rec.ghost_number == 0 {
            for (r, k) in &rec.keys {
                if *r >= 1 {
                    out.push(format!(
                        "graph {} (ghost number 0): tagged key ({r}, {k})",
                        rec.graph
                    ));
                }
            }
        }
        for ch in rec.children.iter().filter(|c| c.ordinary) {
            children += 1;
            for (r, k) in &ch.keys {
                if *r >= 1 {
                    out.push(format!(
                        "graph {}, ordinary child {}: tagged key ({r}, {k})",
                        rec.graph, ch.child
                    ));
                }
            }
            if ch.hatted {
                out.push(format!(
                    "graph {}, ordinary child {}: a hatted object in its pole",
                    rec.graph, ch.child
                ));
            }
        }
    }
    let w = TagWitness {
        graphs: records.len(),
        children,
        violations: out,
        orders: orders.into_iter().collect(),
    };
    if raise_on_violation && !w.clean() {
        return Err(BstarError::TagWitness(format!(
            "C12 (ordinary tag witness) fails: {}",
            w.violations.join("; ")
        )));
    }
    Ok(w)
}

// ------------------------------------------------------------------------------------------ C10 (a')

// ------------------------------------------------------------------------------------------ inputs

/// An input a check needs: given, or skipped for a stated reason. A check
/// never skips by default: a missing input is refused by name, and a skip
/// with an empty reason too; a skip is recorded in the [`CheckReport`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Input<T> {
    /// The input.
    Given(T),
    /// Not given, for this reason (recorded).
    Skipped(String),
}

/// A part of a check that the caller may only switch off with a reason.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Require {
    /// Run it.
    Check,
    /// Do not run it, for this reason (recorded).
    Skip(String),
}

/// What a check did not run, and why (one line each).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct CheckReport {
    /// `"<part>: not checked (<reason>)"`.
    pub skipped: Vec<String>,
}

impl CheckReport {
    fn skip(&mut self, what: &str, reason: &str, err: fn(String) -> BstarError) -> Result<()> {
        if reason.trim().is_empty() {
            return Err(err(format!(
                "{what}: skipped without a reason (a check never skips by default)"
            )));
        }
        self.skipped.push(format!("{what}: not checked ({reason})"));
        Ok(())
    }

    fn given<'a, T>(
        &mut self,
        i: &'a Input<T>,
        what: &str,
        err: fn(String) -> BstarError,
    ) -> Result<Option<&'a T>> {
        match i {
            Input::Given(t) => Ok(Some(t)),
            Input::Skipped(r) => self.skip(what, r, err).map(|()| None),
        }
    }

    fn run(&mut self, r: &Require, what: &str, err: fn(String) -> BstarError) -> Result<bool> {
        match r {
            Require::Check => Ok(true),
            Require::Skip(why) => self.skip(what, why, err).map(|()| false),
        }
    }
}

/// The inputs of C10 (a') that a later order supplies: the structural-zero
/// records, the later C12 witness that can withdraw them, and the
/// fingerprint of the model in use (with which every admission record must
/// have been made; a legacy boolean is accepted only when the fingerprint is
/// skipped, and the skip is recorded). The last two are needed only when
/// `structural` is not empty.
#[derive(Clone, Debug)]
pub struct ZeroInputs<'a> {
    /// The C10 (a') records.
    pub structural: &'a [StructuralZero],
    /// The C12 witness of the computed graphs of the later orders.
    pub later_witness: Input<&'a TagWitness>,
    /// The fingerprint of the model in use ([`model_fingerprint`]).
    pub model_fingerprint: Input<&'a str>,
}

/// The skip reason of [`ZeroInputs::none`]: valid only with no record.
const NO_RECORD: &str = "no structural-zero record";

impl ZeroInputs<'_> {
    /// No C10 (a') record (nothing else is then needed). Its skip reasons are
    /// valid only without records: records given with them (a struct update
    /// over `none()`) are refused, never checked against a canned reason.
    pub fn none() -> Self {
        ZeroInputs {
            structural: &[],
            later_witness: Input::Skipped(NO_RECORD.into()),
            model_fingerprint: Input::Skipped(NO_RECORD.into()),
        }
    }
}

fn ghost_of(store: &PlainStore, x: &str) -> Option<i32> {
    store.ghost_numbers.get(x).copied()
}

fn class_ghost(store: &PlainStore, c: &[String]) -> Option<i32> {
    c.iter().map(|x| ghost_of(store, x)).sum()
}

/// The valid C10 (a') records by order. Refuses (`error`) an invalid
/// record, two records of one order, a record on a class with a field of
/// unknown ghost number or of ghost number other than 0, every record when
/// the later C12 witness is not clean, and a record whose admission was made
/// on another model or holds only a boolean (unless the fingerprint is
/// skipped with a reason).
fn valid_zeros(
    z: &ZeroInputs,
    error: fn(String) -> BstarError,
    store: &PlainStore,
    report: &mut CheckReport,
) -> Result<BTreeMap<u32, StructuralZero>> {
    let mut zeros = BTreeMap::new();
    if z.structural.is_empty() {
        return Ok(zeros);
    }
    for (what, canned) in [
        (
            "the later C12 witness",
            matches!(&z.later_witness, Input::Skipped(r) if r == NO_RECORD),
        ),
        (
            "the model fingerprint",
            matches!(&z.model_fingerprint, Input::Skipped(r) if r == NO_RECORD),
        ),
    ] {
        if canned {
            return Err(error(format!(
                "C10 (a'): {} structural-zero records are given, but {what} is skipped with the reason of ZeroInputs::none() (\"{NO_RECORD}\"): give it, or skip it with the caller's own reason",
                z.structural.len()
            )));
        }
    }
    let witness = report.given(&z.later_witness, "C10 (a'): the later C12 witness", error)?;
    let fp = report.given(
        &z.model_fingerprint,
        "C10 (a'): the model fingerprint",
        error,
    )?;
    for rec in z.structural {
        let mut problem = rec.problem();
        if problem.is_none()
            && let Some(w) = witness
            && !w.clean()
        {
            problem = Some(format!(
                "withdrawn: a later C12 witness has violations: {}",
                w.violations.join("; ")
            ));
        }
        if problem.is_none()
            && let Some(fp) = fp
        {
            let have = rec
                .admission
                .as_ref()
                .and_then(|a| a.fingerprint.as_deref());
            if have != Some(*fp) {
                problem = Some(format!(
                    "the admission record was made on another model (fingerprint {}, the model in use {fp})",
                    have.unwrap_or("none: a bare boolean")
                ));
            }
        }
        if problem.is_none() {
            for c in &rec.classes {
                match class_ghost(store, c) {
                    None => {
                        problem = Some(format!(
                            "the class {} has a field of unknown ghost number (the store's ghost numbers are needed)",
                            class_text(c)
                        ));
                        break;
                    }
                    Some(g) if g != 0 => {
                        problem = Some(format!(
                            "the class {} has ghost number {g}, not 0 (E<L> is a ghost-number-0 entry)",
                            class_text(c)
                        ));
                        break;
                    }
                    Some(_) => {}
                }
            }
        }
        if let Some(p) = problem {
            return Err(error(format!(
                "order {}: a zero-by-structure record of E{} needs a passing admission check and a clean C12 witness (admission, C12): {p}: refused (C10 (a'))",
                rec.order, rec.order
            )));
        }
        if zeros.insert(rec.order, rec.clone()).is_some() {
            return Err(error(format!(
                "order {}: two zero-by-structure records of E{}",
                rec.order, rec.order
            )));
        }
    }
    Ok(zeros)
}

/// The ghost number a B\* entry carries (0 for `E`, `deltaS_eta`; 1 for
/// `hatDelta`, `Lambda`) and the vertex entry whose record lists its classes.
fn entry_ghost_and_record(name: &str, l: u32) -> Option<(i32, String)> {
    if name.starts_with("hatDelta") || name.starts_with("Lambda") {
        Some((1, format!("hatDelta{l}")))
    } else if name.starts_with('E') || name.starts_with("deltaS") {
        Some((0, format!("E{l}")))
    } else {
        None
    }
}

/// The records and values of a plain store against its own field data
/// (fail closed): the ghost numbers are given and cover every field of the
/// basis, of the records and of the excluded list; every field of negative
/// ghost number (an antighost) is excluded; a recorded class has two legs or
/// more, the entry's ghost number, is listed once and not also as not
/// insertable; every value of a B\* entry of order `L < T` lies on a class of
/// the entry's ghost number with two legs or more that its vertex entry
/// records (or a valid C10 (a') record lists).
fn check_records(
    store: &PlainStore,
    zeros: &BTreeMap<u32, StructuralZero>,
    err: fn(String) -> BstarError,
) -> Result<()> {
    if store.ghost_numbers.is_empty() {
        return Err(err(
            "the store records no ghost numbers of its fields (needed to check its records and values; refused, never assumed)".into(),
        ));
    }
    let mut fields: BTreeSet<&String> = store.basis.values().flat_map(|b| b.class.iter()).collect();
    fields.extend(store.remainder_classes.values().flatten().flatten());
    fields.extend(store.excluded_fields.iter());
    for f in fields {
        if ghost_of(store, f).is_none() {
            return Err(err(format!(
                "the field {f:?} has no ghost number in the store"
            )));
        }
    }
    for (f, g) in &store.ghost_numbers {
        if *g < 0 && !store.excluded_fields.contains(f) {
            return Err(err(format!(
                "the field {f:?} has ghost number {g} (an antighost) but is not among the excluded fields (C10 (c))"
            )));
        }
    }
    for (name, classes) in &store.remainder_classes {
        let Some((l, true)) = bstar_name(name) else {
            return Err(err(format!(
                "entry '{name}': a record of computed classes belongs to a B* vertex entry"
            )));
        };
        let (g, _) = entry_ghost_and_record(name, l).expect("a B* vertex");
        let set: BTreeSet<&Vec<String>> = classes.iter().collect();
        if set.len() != classes.len() {
            return Err(err(format!(
                "entry '{name}': its record lists a class twice"
            )));
        }
        for c in classes {
            if c.iter().any(|x| store.excluded_fields.contains(x)) {
                return Err(err(format!(
                    "entry '{name}': the recorded class {} has an antighost or auxiliary leg (C10 (c))",
                    class_text(c)
                )));
            }
            if c.len() < 2 {
                return Err(err(format!(
                    "entry '{name}': the one-leg class {} is recorded; a one-leg class carries no remainder record",
                    class_text(c)
                )));
            }
            if class_ghost(store, c) != Some(g) {
                return Err(err(format!(
                    "entry '{name}': the recorded class {} has ghost number {:?}, the entry {g}",
                    class_text(c),
                    class_ghost(store, c)
                )));
            }
            if store
                .not_insertable_one_leg
                .get(name)
                .is_some_and(|m| m.contains_key(c))
            {
                return Err(err(format!(
                    "entry '{name}': the class {} is both recorded and listed as not insertable",
                    class_text(c)
                )));
            }
        }
    }
    for e in &store.entries {
        let Some((l, _)) = bstar_name(&e.name) else {
            continue;
        };
        if l >= store.target {
            continue;
        }
        let (g, rec_name) = entry_ghost_and_record(&e.name, l).expect("a B* entry");
        let mut allowed: BTreeSet<Vec<String>> = store
            .remainder_classes
            .get(&rec_name)
            .into_iter()
            .flatten()
            .map(|c| sorted(c))
            .collect();
        if g == 0
            && let Some(z) = zeros.get(&l)
        {
            allowed.extend(z.classes.iter().cloned());
        }
        for (k, v) in &e.laurent {
            for c in store.classes_of(v) {
                let at = format!(
                    "entry '{}', key ({}, {}), class {}",
                    e.name,
                    k.0,
                    k.1,
                    class_text(&c)
                );
                if c.iter().any(|x| store.excluded_fields.contains(x)) {
                    return Err(err(format!(
                        "entry '{}': the class {} has an antighost or auxiliary leg (C10 (c))",
                        e.name,
                        class_text(&c)
                    )));
                }
                if c.len() < 2 {
                    return Err(err(format!(
                        "{at}: a value on a one-leg class (it enters no graph; move it to the header as not insertable)"
                    )));
                }
                if class_ghost(store, &c) != Some(g) {
                    return Err(err(format!(
                        "{at}: ghost number {:?}, the entry has {g}",
                        class_ghost(store, &c)
                    )));
                }
                if !allowed.contains(&c) {
                    return Err(err(format!(
                        "{at}: a value on a class that the record of '{rec_name}' does not list (never checked by C10 (b); refused)"
                    )));
                }
            }
        }
    }
    Ok(())
}

/// The keys of every B\* entry of order `L < T` fill their window (vertices
/// `(n, 0)` for every `n <= T - L`, auxiliary entries every key of the
/// certified window, zero values written): a writer one key short everywhere is
/// refused by name.
fn check_filled_windows(store: &PlainStore, err: fn(String) -> BstarError) -> Result<()> {
    let t = store.target;
    for e in &store.entries {
        let Some((l, vertex)) = bstar_name(&e.name) else {
            continue;
        };
        if l >= t {
            continue;
        }
        let want: BTreeSet<LaurentKey> = if vertex {
            (0..=t - l).map(|n| (n, 0)).collect()
        } else {
            auxiliary_window(l, t)?
                .into_iter()
                .map(|(r, k)| (r, -(k as i32)))
                .collect()
        };
        let have: BTreeSet<LaurentKey> = e.laurent.keys().copied().collect();
        let missing: Vec<LaurentKey> = want.difference(&have).copied().collect();
        if !missing.is_empty() {
            return Err(err(format!(
                "entry '{}': keys {} of its window (T - L = {}) were not written (a writer short of its window)",
                e.name,
                keys_text(&missing),
                t - l
            )));
        }
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------ S33, C4

/// The inputs of [`check_insertable`] besides the store and the target.
#[derive(Clone, Debug)]
pub struct InsertOptions<'a> {
    /// C10 (a') records and what they need.
    pub zeros: ZeroInputs<'a>,
    /// The record of every class of every B\* vertex entry (fit and
    /// verification dimensions, status, rule-1 record), checked by the one
    /// check of the store ([`crate::store::class_record_problem`]).
    pub class_records: Input<&'a ClassRecords>,
    /// Every B\* entry fills its key window.
    pub filled_windows: Require,
    /// The store records the W-form as its insertion form.
    pub insertion_form: Require,
}

/// S33 (2.9 C4, C6, C11): the plain store can be inserted at `target`. Refuses
/// ([`BstarError::Insertability`] naming entry and key) a store whose recorded target is below
/// `target`; a missing `hatDelta<L>` for some `L <= target - 1`; a missing `E<L>` unless a valid
/// [`StructuralZero`] of order `L` stands for it (C10 (a')); the name and key checks of
/// [`check_bstar_keys`]; a B\* entry that does not fill its window; the stored identities of
/// [`check_stored_identities`]; a record or a value that its field data refuse (one-leg classes,
/// wrong ghost number, a value on an unrecorded class); a coordinate of `hatDelta<L>[(0, 0)]` on an
/// element that is not hatted (C4, on the inserted form); a `DeltaS<L>` that is not barred or has
/// another key; an insertion form other than the W-form; a class of a B\* vertex entry without an
/// insertable record ([`crate::store::class_record_problem`]). Every input is required; a skip
/// needs a reason and is returned in the [`CheckReport`].
pub fn check_insertable(
    store: &PlainStore,
    target: u32,
    options: &InsertOptions,
) -> Result<CheckReport> {
    let mut report = CheckReport::default();
    if target < 1 {
        return Err(input(format!(
            "the target is an integer >= 1, got {target}"
        )));
    }
    if store.target < target {
        return Err(insert_err(format!(
            "the store was written for target {}; target {target} needs the remainders to depth n <= {target} - L and the auxiliary keys of that window: rebuild the orders L <= {}",
            store.target,
            target - 1
        )));
    }
    if let Some(records) =
        report.given(&options.class_records, "C4: class records", insert_err_s)?
    {
        let mut bad = Vec::new();
        for (entry, classes) in &store.remainder_classes {
            for class in classes {
                let rec = records.get(entry).and_then(|m| m.get(&sorted(class)));
                if let Some(p) = class_record_problem(rec) {
                    bad.push(format!("{entry} {}: {p}", class_text(class)));
                }
            }
        }
        if !bad.is_empty() {
            return Err(insert_err(format!(
                "classes without an insertable record (C4, rules 1 and 2): {}",
                bad.join("; ")
            )));
        }
    }
    if report.run(&options.insertion_form, "C4: insertion form", insert_err_s)?
        && store.insertion_form.as_deref() != Some(INSERTION_FORM_W)
    {
        return Err(insert_err(format!(
            "the store records the insertion form {:?}; the stored B* vertices are inserted in the W-form, which the store must record",
            store.insertion_form
        )));
    }
    let zeros = valid_zeros(&options.zeros, insert_err_s, store, &mut report)?;
    for l in 1..target {
        if store.entry(&format!("hatDelta{l}")).is_none() {
            return Err(insert_err(format!(
                "the store has no hatDelta{l}: target {target} inserts it"
            )));
        }
        if store.entry(&format!("E{l}")).is_none() && !zeros.contains_key(&l) {
            return Err(insert_err(format!(
                "the store has no E{l} and no zero-by-structure record of it: target {target} inserts it"
            )));
        }
    }
    check_bstar_keys(store, false)?;
    if report.run(
        &options.filled_windows,
        "C4: filled key windows",
        insert_err_s,
    )? {
        check_filled_windows(store, insert_err_s)?;
    }
    check_stored_identities(store)?;
    check_records(store, &zeros, insert_err_s)?;
    for e in store
        .entries
        .iter()
        .filter(|e| e.name.starts_with("hatDelta"))
    {
        let bad: Vec<String> = e
            .coefficient((0, 0))
            .into_keys()
            .filter(|n| !store.hatted(n))
            .collect();
        if !bad.is_empty() {
            return Err(insert_err(format!(
                "entry '{}', key (0, 0): coordinates on elements that are not hatted {bad:?} (a four-dimensional coordinate, or a full element written full minus barred) (C4)",
                e.name
            )));
        }
    }
    for e in store.entries.iter().filter(|e| {
        e.name.starts_with("DeltaS")
            && e.role == Role::CtFinite
            && e.bookkeeping == Bookkeeping::Common
    }) {
        let keys = e.keys();
        if keys != vec![(0, 0)] {
            return Err(insert_err(format!(
                "entry '{}': keys {}; DeltaS<L> has the key (0, 0) only",
                e.name,
                keys_text(&keys)
            )));
        }
        if e.coefficient((0, 0))
            .keys()
            .any(|n| store.basis.get(n).map(|b| b.form) != Some(Form::Barred))
        {
            return Err(insert_err(format!(
                "entry '{}', key (0, 0): a hatted coordinate (DeltaS<L> is barred; a full or hatted element is refused)",
                e.name
            )));
        }
    }
    Ok(report)
}

fn insert_err_s(msg: String) -> BstarError {
    BstarError::Insertability(msg)
}

fn cover_err_s(msg: String) -> BstarError {
    BstarError::Coverage(msg)
}

// ------------------------------------------------------------------------------------------ C10

/// `F^g_L`: order -> ghost number -> the classes with at least one 1PI graph
/// of that order (from the graph enumeration, never from the recorded
/// classes). Every order `L <= T - 1` must be present with both ghost numbers
/// (an empty support is an explicit empty list).
pub type ForestClasses = BTreeMap<u32, BTreeMap<i32, Vec<Vec<String>>>>;

/// `T_L`: order -> the ghost-1 classes on which the tree side is non-zero in
/// the stored window; every order `L <= T - 1` must be present.
pub type TreeClasses = BTreeMap<u32, Vec<Vec<String>>>;

/// The tree side per order and power of `eps` (`trees[L][n]`, without the
/// loop factor; the functional the order step used); every order
/// `L <= T - 1` must be present.
pub type Trees = BTreeMap<u32, BTreeMap<u32, Coords>>;

/// C10 for every `L <= T - 1` of the plain store, fail closed: an order missing
/// from `forest_classes` (either ghost number), `tree_classes` or the given
/// `trees` is refused by name; `trees` skipped needs a reason and is reported.
/// (a) every class of `F^0_L` with two legs or more has a computed `E<L>` class
/// unless a valid C10 (a') record lists it (records excuse `F^0_L` only), every
/// class of `F^1_L ∪ T_L` with two legs or more a computed `hatDelta<L>` class,
/// naming the set; a one-leg class of `F^g_L ∪ T_L` carries no record (where
/// the oracle would demand one) and must be listed in the header as not
/// insertable; the records and values against the field data (as in
/// [`check_insertable`]);
/// (b) on every recorded class of `hatDelta<L>` and every `0 <= n <= T - L`,
/// `hatDelta<L>[n]` minus its loop part equals the tree coefficient (hatted
/// part for `n = 0`), naming the key; a tree coefficient on an unknown element
/// or outside the window is refused; (c) no B\* entry has a class with an
/// antighost or auxiliary leg.
pub fn check_class_coverage(
    store: &PlainStore,
    forest_classes: &ForestClasses,
    tree_classes: &TreeClasses,
    trees: Input<&Trees>,
    zeros: &ZeroInputs,
) -> Result<CheckReport> {
    let mut report = CheckReport::default();
    let t = store.target;
    for l in 1..t {
        for g in [0, 1] {
            if forest_classes.get(&l).and_then(|m| m.get(&g)).is_none() {
                return Err(cover_err(format!(
                    "order {l}: F^{g}_{l} is not given (an order missing from the forest classes is refused; an empty support is an explicit empty list) (C10 (a))"
                )));
            }
        }
        if !tree_classes.contains_key(&l) {
            return Err(cover_err(format!(
                "order {l}: T_{l} is not given (an order missing from the tree classes is refused) (C10 (a))"
            )));
        }
    }
    let zeros = valid_zeros(zeros, cover_err_s, store, &mut report)?;
    let set = |cs: Option<&Vec<Vec<String>>>| -> BTreeSet<Vec<String>> {
        cs.into_iter().flatten().map(|c| sorted(c)).collect()
    };
    for l in 1..t {
        let f0 = set(forest_classes.get(&l).and_then(|m| m.get(&0)));
        let f1 = set(forest_classes.get(&l).and_then(|m| m.get(&1)));
        let t1 = set(tree_classes.get(&l));
        let have0 = set(store.remainder_classes.get(&format!("E{l}")));
        let have1 = set(store.remainder_classes.get(&format!("hatDelta{l}")));
        let z0: BTreeSet<Vec<String>> = zeros
            .get(&l)
            .map(|z| z.classes.iter().cloned().collect())
            .unwrap_or_default();
        for (entry, need, have, excused) in [
            (format!("E{l}"), f0.clone(), &have0, &z0),
            (
                format!("hatDelta{l}"),
                f1.union(&t1).cloned().collect(),
                &have1,
                &BTreeSet::new(),
            ),
        ] {
            for c in &need {
                let source = if entry.starts_with('E') {
                    "F^0 (forest)"
                } else if f1.contains(c) {
                    "F^1 (forest)"
                } else {
                    "T (tree)"
                };
                if c.len() < 2 {
                    let listed = store
                        .not_insertable_one_leg
                        .get(&entry)
                        .is_some_and(|m| m.contains_key(c));
                    if !listed {
                        return Err(cover_err(format!(
                            "order {l}: the one-leg class {} of {source}_{l} is not listed as not insertable for {entry} (C10 (a))",
                            class_text(c)
                        )));
                    }
                    continue;
                }
                if !have.contains(c) && !excused.contains(c) {
                    return Err(cover_err(format!(
                        "order {l}: the class {} of {source}_{l} has no computed {entry} class (C10 (a))",
                        class_text(c)
                    )));
                }
            }
        }
    }
    // after (a), so that a missing class is named as such first; C10 (c) (antighost and auxiliary legs
    // of records and of values of every B* entry) is part of it
    check_records(store, &zeros, cover_err_s)?;
    if let Some(trees) = report.given(&trees, "C10 (b): the tree side", cover_err_s)? {
        for l in 1..t {
            if !trees.contains_key(&l) {
                return Err(cover_err(format!(
                    "order {l}: the tree side is not given (C10 (b) needs every order; an empty tree is an explicit empty map)"
                )));
            }
        }
        check_tree_parts(store, trees)?;
    }
    Ok(report)
}

fn check_tree_parts(store: &PlainStore, trees: &Trees) -> Result<()> {
    let t = store.target;
    for (l, per) in trees {
        for (n, v) in per {
            let unknown: Vec<&String> =
                v.keys().filter(|x| !store.basis.contains_key(*x)).collect();
            if !unknown.is_empty() {
                return Err(cover_err(format!(
                    "order {l}, tree coefficient at eps^{n}: coordinates on elements {unknown:?} that the store's basis does not have (C10 (b))"
                )));
            }
            if (*l >= t || *n > t - *l) && !is_zero(v) {
                return Err(cover_err(format!(
                    "order {l}, tree coefficient at eps^{n}: outside the stored window n <= T - L of target {t} (a tree deeper than its window; C10 (b))"
                )));
            }
        }
    }
    for l in 1..t {
        let Some(hat) = store.entry(&format!("hatDelta{l}")) else {
            continue;
        };
        let lam = store.entry(&format!("Lambda{l}"));
        for c in store
            .remainder_classes
            .get(&format!("hatDelta{l}"))
            .into_iter()
            .flatten()
        {
            for n in 0..=t - l {
                let mut sum = store.restrict(&hat.coefficient((n, 0)), c);
                if let Some(lam) = lam {
                    for rk in lam.keys() {
                        if i64::from(rk.0) + i64::from(rk.1) == i64::from(n) {
                            sum = add(&sum, &neg(&store.restrict(&lam.coefficient(rk), c)));
                        }
                    }
                }
                let tree = trees
                    .get(&l)
                    .and_then(|m| m.get(&n))
                    .cloned()
                    .unwrap_or_default();
                sum = add(&sum, &neg(&store.restrict(&tree, c)));
                if n == 0 {
                    sum.retain(|k, _| store.hatted(k));
                }
                if !is_zero(&sum) {
                    return Err(cover_err(format!(
                        "order {l}, class {}, key ({n}, 0): hatDelta{l} minus its loop part differs from the tree coefficient at eps^{n} on the component ({}) (C10 (b))",
                        class_text(c),
                        describe(&sum)
                    )));
                }
            }
        }
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------ C11

/// C11: `new` (rebuilt for a target `>= old.target`) agrees with `old` on every
/// key of the certified window of `old` (an absent key is a zero), for every
/// entry of `old`; both stores hold only keys of their windows (an uncertified
/// key in `old` is refused even when `new` has it).
pub fn check_prefix(old: &PlainStore, new: &PlainStore) -> Result<()> {
    if new.target < old.target {
        return Err(insert_err(format!(
            "C11: the new store has target {} < {}",
            new.target, old.target
        )));
    }
    for (which, st) in [("old", old), ("new", new)] {
        check_bstar_keys(st, true).map_err(|e| {
            insert_err(format!(
                "C11: the {which} store (target {}): {e}",
                st.target
            ))
        })?;
    }
    let t = old.target;
    for e in &old.entries {
        let f = new.entry(&e.name).ok_or_else(|| {
            insert_err(format!(
                "C11: entry '{}' of the old store is missing in the new one",
                e.name
            ))
        })?;
        let l = e.loop_order;
        let mut window: BTreeSet<LaurentKey> = if e.bookkeeping == Bookkeeping::B && e.vertex {
            (0..=t.saturating_sub(l)).map(|n| (n, 0)).collect()
        } else if e.bookkeeping == Bookkeeping::B {
            if t > l {
                auxiliary_window(l, t)?
                    .into_iter()
                    .map(|(r, k)| (r, -(k as i32)))
                    .collect()
            } else {
                BTreeSet::new()
            }
        } else {
            e.keys().into_iter().chain(f.keys()).collect()
        };
        window.extend(e.keys());
        for key in window {
            if !is_zero(&add(&e.coefficient(key), &neg(&f.coefficient(key)))) {
                return Err(insert_err(format!(
                    "C11: entry '{}', key ({}, {}): the store rebuilt for target {} differs from the store of target {t} (a prefix is required)",
                    e.name, key.0, key.1, new.target
                )));
            }
        }
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------ admission

/// The fingerprint of a model file: sha256 of its JSON text as serialised by
/// `serde_json` (one process, one model: equal files give equal prints).
pub fn model_fingerprint(model: &Value) -> String {
    let bytes = serde_json::to_vec(model).unwrap_or_default();
    Sha256::digest(&bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

/// Splits a structure into its top-level summands (signs kept with the term).
fn summands(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut depth = 0i32;
    let mut cur = String::new();
    for ch in s.chars() {
        if ch == '(' {
            depth += 1;
        }
        if ch == ')' {
            depth -= 1;
        }
        let prev = cur.trim_end().chars().last();
        if depth == 0
            && (ch == '+' || ch == '-')
            && !cur.trim().is_empty()
            && !matches!(prev, Some('*' | '^' | '/' | '('))
        {
            out.push(std::mem::take(&mut cur));
            if ch == '-' {
                cur.push('-');
            }
        } else {
            cur.push(ch);
        }
    }
    out.push(cur);
    out
}

/// The spinor factors `(head, args)` of one summand.
fn factors(term: &str) -> Vec<(String, Vec<String>)> {
    const HEADS: [&str; 8] = [
        "ProjP", "ProjM", "Gamma5", "Gamma", "Identity", "PSlash", "Sigma", "C",
    ];
    calls(term, &HEADS)
}

/// The calls `(head, args)` of the given heads in a text (a head is matched as
/// a whole word followed by `(`; arguments split at depth 0).
fn calls(term: &str, heads: &[&str]) -> Vec<(String, Vec<String>)> {
    let b = term.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        // a head starts at a character boundary (texts may hold non-ASCII, e.g. the imaginary unit)
        if !term.is_char_boundary(i) {
            i += 1;
            continue;
        }
        let at_word = i == 0 || !(b[i - 1].is_ascii_alphanumeric() || b[i - 1] == b'_');
        let head = heads
            .iter()
            .find(|h| at_word && term[i..].starts_with(&format!("{h}(")));
        let Some(h) = head else {
            i += 1;
            continue;
        };
        let start = i + h.len() + 1;
        let mut depth = 1;
        let mut k = start;
        while k < b.len() && depth > 0 {
            if b[k] == b'(' {
                depth += 1;
            } else if b[k] == b')' {
                depth -= 1;
            }
            k += 1;
        }
        let inner = &term[start..k.saturating_sub(1)];
        let mut args = Vec::new();
        let mut d = 0;
        let mut cur = String::new();
        for ch in inner.chars() {
            if ch == ',' && d == 0 {
                args.push(cur.trim().to_owned());
                cur.clear();
                continue;
            }
            if ch == '(' {
                d += 1;
            }
            if ch == ')' {
                d -= 1;
            }
            cur.push(ch);
        }
        args.push(cur.trim().to_owned());
        out.push(((*h).to_owned(), args));
        i = k;
    }
    out
}

/// The bosonic tensor heads of the format (metric, momentum, Levi-Civita) and
/// whether their slots are compared as a set (the metric is symmetric;
/// `Epsilon` with the same labels in another order is the same object up to a
/// sign).
const BOSONIC_HEADS: [(&str, bool); 3] = [("Metric", true), ("P", false), ("Epsilon", true)];

/// The hidden hatted objects of a text: a full and a barred bosonic object of
/// one head on the same labels, anywhere in the text (one summand or two).
/// `full - barred` is a hatted object that the counts made from text (rule 1 of
/// 2.9, "D = 4 never counts for a term with a hatted object") would not see.
/// See [`hidden_hatted_in`].
fn hidden_hatted(text: &str) -> Vec<String> {
    hidden_hatted_in(&[text])
}

/// [`hidden_hatted`] over several texts at once (the Lorentz structures of
/// one rule: a full object in one structure and the barred object on the same
/// labels in another is refused too, whatever their couplings). Per summand:
/// (1) metric chains are contracted first: a metric with a summed label
/// (`dummy(k)`) that one other bosonic object of the summand carries is
/// absorbed into it (`g(1,d) g(d,2)` is `g(1,2)`, `g(1,d) p(d)` is `p(1)`; the
/// result is barred when either was); (2) the summed labels left are renamed
/// canonically: each by its signature, the heads and slot positions of its
/// occurrences with the other labels (summed ones masked); two summed labels of
/// one signature get one name, which can only find more pairs, never fewer. An
/// object is barred when one of its slots is `Bar(..)`, full when none is
/// `Bar(..)` or `Hat(..)`; slots of the metric and of epsilon are compared as a
/// set. Returns `"<head> on (<labels>)"` for each pair.
fn hidden_hatted_in(texts: &[&str]) -> Vec<String> {
    let mut kinds: BTreeMap<(String, Vec<String>), (bool, bool)> = BTreeMap::new();
    let heads: Vec<&str> = BOSONIC_HEADS.iter().map(|(h, _)| *h).collect();
    for text in texts {
        for term in summands(text) {
            for (h, slots) in canonical_bosonic(calls(&term, &heads)) {
                let barred = slots.iter().any(|s| s.barred);
                let hatted = slots.iter().any(|s| s.hatted);
                let mut labels: Vec<String> = slots.into_iter().map(|s| s.label).collect();
                if BOSONIC_HEADS.iter().any(|(x, set)| *x == h && *set) {
                    labels.sort();
                }
                let e = kinds.entry((h, labels)).or_insert((false, false));
                if barred && !hatted {
                    e.1 = true;
                } else if !barred && !hatted {
                    e.0 = true;
                }
            }
        }
    }
    kinds
        .into_iter()
        .filter(|(_, (full, bar))| *full && *bar)
        .map(|((h, l), _)| format!("{h} on ({})", l.join(", ")))
        .collect()
}

/// One slot of a bosonic object of [`hidden_hatted_in`]: its label without
/// `Bar(..)` / `Hat(..)`, and which of the two it carried.
#[derive(Clone, Debug)]
struct BosonicSlot {
    label: String,
    barred: bool,
    hatted: bool,
}

impl BosonicSlot {
    fn of(arg: &str) -> Self {
        let (barred, hatted) = (arg.starts_with("Bar("), arg.starts_with("Hat("));
        let label = arg
            .strip_prefix("Bar(")
            .or_else(|| arg.strip_prefix("Hat("))
            .and_then(|x| x.strip_suffix(')'))
            .unwrap_or(arg)
            .trim()
            .to_owned();
        Self {
            label,
            barred,
            hatted,
        }
    }

    fn summed(&self) -> bool {
        self.label.starts_with("dummy(")
    }
}

/// The slots of a bosonic head that carry Lorentz labels (the momentum's
/// second argument is the number of its momentum, not a label).
fn lorentz_slot(head: &str, pos: usize) -> bool {
    head != "P" || pos == 0
}

/// The bosonic objects of one summand with metric chains contracted and the
/// summed labels left renamed canonically ([`hidden_hatted_in`]).
fn canonical_bosonic(objects: Vec<(String, Vec<String>)>) -> Vec<(String, Vec<BosonicSlot>)> {
    let mut objs: Vec<(String, Vec<BosonicSlot>)> = objects
        .into_iter()
        .map(|(h, a)| (h, a.iter().map(|x| BosonicSlot::of(x)).collect()))
        .collect();
    // (1) contract metrics through summed labels, until none is left to absorb
    'contract: loop {
        for i in 0..objs.len() {
            if objs[i].0 != "Metric" || objs[i].1.len() != 2 {
                continue;
            }
            for s in 0..2 {
                let lab = objs[i].1[s].label.clone();
                if !objs[i].1[s].summed() || objs[i].1[1 - s].label == lab {
                    continue;
                }
                let lab_ref = &lab;
                let others: Vec<(usize, usize)> = objs
                    .iter()
                    .enumerate()
                    .filter(|(j, _)| *j != i)
                    .flat_map(|(j, (h, sl))| {
                        sl.iter()
                            .enumerate()
                            .filter(move |(p, x)| lorentz_slot(h, *p) && x.label == *lab_ref)
                            .map(move |(p, _)| (j, p))
                    })
                    .collect();
                let [(j, p)] = others[..] else { continue };
                let metric = &objs[i].1;
                let kept = BosonicSlot {
                    label: metric[1 - s].label.clone(),
                    barred: metric.iter().any(|x| x.barred) || objs[j].1[p].barred,
                    hatted: metric.iter().any(|x| x.hatted) || objs[j].1[p].hatted,
                };
                objs[j].1[p] = kept;
                objs.remove(i);
                continue 'contract;
            }
        }
        break;
    }
    // (2) the summed labels left, renamed by their signature
    let mut sig: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (h, sl) in &objs {
        for (p, x) in sl.iter().enumerate() {
            if !x.summed() {
                continue;
            }
            let rest: Vec<String> = sl
                .iter()
                .enumerate()
                .filter(|(q, _)| *q != p)
                .map(|(_, y)| {
                    if y.summed() {
                        "#".into()
                    } else {
                        y.label.clone()
                    }
                })
                .collect();
            sig.entry(x.label.clone())
                .or_default()
                .push(format!("{h}:{p}:{}", rest.join(",")));
        }
    }
    for s in sig.values_mut() {
        s.sort();
    }
    for (_, sl) in &mut objs {
        for x in sl.iter_mut() {
            if let Some(s) = sig.get(&x.label) {
                x.label = format!("#[{}]", s.join(";"));
            }
        }
    }
    objs
}

/// The identifiers of an expression text (letters, digits, `_`).
fn identifiers(text: &str) -> Vec<String> {
    text.split(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
        .filter(|w| {
            w.chars()
                .next()
                .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
        })
        .map(str::to_owned)
        .collect()
}

fn has_symbol(text: &str, names: &[&str]) -> bool {
    let b = text.as_bytes();
    for name in names {
        let mut from = 0;
        while let Some(p) = text[from..].find(name) {
            let i = from + p;
            let j = i + name.len();
            let before = i == 0 || !(b[i - 1].is_ascii_alphanumeric() || b[i - 1] == b'_');
            let after =
                j >= b.len() || !(b[j].is_ascii_alphanumeric() || b[j] == b'_' || b[j] == b'(');
            if before && after {
                return true;
            }
            from = j;
        }
    }
    false
}

/// Options of [`admission_check`]: the recommended rows.
#[derive(Clone, Debug, Default)]
pub struct AdmissionOptions {
    /// O4: the operators that are loop vertices of the insertion model, and the recorded child form
    /// (`"in_place"` is admitted).
    pub o4: Option<(Vec<String>, String)>,
    /// The `E<L>` row (recommended): the plain store whose computed `E<L>`
    /// entries must be zero on every class.
    pub e_store: Option<PlainStore>,
}

/// The field kind of a physical field in the format (`writer::field_kind`).
const FIELD_KINDS_FIELD: &str = "field";

/// The admission check of C10 (a'): the rows O1-O3 (required) on every
/// vertex rule of ghost number 0 of a format-2 model file (selected by the
/// ghost numbers of its particles, whatever its role, except the singular
/// counterterms `deltaS<L>` (role `ct_singular`), which are never loop
/// vertices; the role `ct_finite` holds every `DeltaS<L>` the file was written
/// with) and on its propagators, decided exactly by syntax on each summand; O4
/// and `E` when [`AdmissionOptions`] gives them. Fail closed: an empty model, a
/// missing `regularization` block, a rule with fermion legs and no structure, a
/// missing structure or coupling, a particle without a ghost number fail. The
/// tag symbols are those the file's `regularization` block names, followed
/// through internal parameters into the couplings. O3 selects fermion
/// propagators by the particle's spin and requires exactly `+-i PSlash(p)/P^2`;
/// any other form (a mass under any name, a slash written out) fails. Positive
/// control: the committed Standard-Model files pass; negative controls: a
/// vector-like fermion with full Dirac matrices, a Dirac mass, a non-chiral
/// Yukawa coupling, a barred sterile term in a `DeltaS<L>`.
///
/// Chains: every Dirac chain is followed from each leg to its first projector,
/// flipping the chirality once per gamma matrix passed; `Gamma5` and `Identity`
/// are passed without a flip (the bookkeeping allows `Gamma5`; the oracle's
/// scan template refuses it, which only matters for files that use it). A
/// `psi_f` leg must reach `P_c(f)` and a `psibar_f` leg the opposite projector;
/// a field seen with both chiralities fails O1.
pub fn admission_check(model: &Value, options: &AdmissionOptions) -> Result<AdmissionRecord> {
    let err =
        |w: &str| BstarError::Admission(format!("admission check: the model file has no {w}"));
    let refuse = |w: String| BstarError::Admission(format!("admission check: {w}"));
    let mut particles: BTreeMap<String, &Value> = BTreeMap::new();
    for p in model["particles"]
        .as_array()
        .ok_or_else(|| err("particles"))?
    {
        // every property the scan reads is read from the particle's structure and
        // required: a particle without a name, an integer spin of the format
        // (-1, 1, 2, 3) or a known field kind is refused, never left out of the scan
        let name = p["name"]
            .as_str()
            .ok_or_else(|| refuse(format!("a particle without a name: {p}")))?;
        match p.get("spin").and_then(Value::as_i64) {
            Some(-1 | 1 | 2 | 3) if p["spin"].is_i64() => {}
            _ => {
                return Err(refuse(format!(
                    "particle {name}: spin {} is not an integer of the format (-1, 1, 2, 3); refused (a fermion must never leave the scan)",
                    p.get("spin")
                        .map_or_else(|| "absent".to_owned(), Value::to_string)
                )));
            }
        }
        match p.get("field_kind").and_then(Value::as_str) {
            Some(FIELD_KINDS_FIELD | "ghost" | "antighost" | "auxiliary" | "brst_source") => {}
            other => {
                return Err(refuse(format!(
                    "particle {name}: field_kind {other:?} is not one of the format's kinds (field, ghost, antighost, auxiliary, brst_source); refused, never defaulted"
                )));
            }
        }
        if particles.insert(name.to_owned(), p).is_some() {
            return Err(refuse(format!("particle {name} is given twice")));
        }
    }
    let structures: BTreeMap<String, String> = model["lorentz_structures"]
        .as_array()
        .ok_or_else(|| err("lorentz_structures"))?
        .iter()
        .filter_map(|l| {
            Some((
                l["name"].as_str()?.to_owned(),
                l["structure"].as_str()?.to_owned(),
            ))
        })
        .collect();
    let couplings: BTreeMap<String, &Value> = model["couplings"]
        .as_array()
        .ok_or_else(|| err("couplings"))?
        .iter()
        .filter_map(|c| c["name"].as_str().map(|n| (n.to_owned(), c)))
        .collect();
    let rules = model["vertex_rules"]
        .as_array()
        .ok_or_else(|| err("vertex_rules"))?;
    let propagators = model["propagators"]
        .as_array()
        .ok_or_else(|| err("propagators"))?;
    if rules.is_empty() || propagators.is_empty() {
        return Err(err(
            "vertex rule or no propagator (an empty model is no result)",
        ));
    }
    // the regularisation symbols as the file names them (a renamed tag is still a tag)
    let reg = model
        .get("regularization")
        .and_then(Value::as_object)
        .ok_or_else(|| err("regularization block"))?;
    let mut tags: Vec<String> = Vec::new();
    for f in ["epsilon", "evanescent_tag", "dimension", "hat_dimension"] {
        tags.push(
            reg.get(f)
                .and_then(Value::as_str)
                .ok_or_else(|| err(&format!("regularization.{f}")))?
                .to_owned(),
        );
    }
    let tag_refs: Vec<&str> = tags.iter().map(String::as_str).collect();
    let mut struct_tags = tag_refs.clone();
    struct_tags.push("D");
    // internal parameters: name -> expression (a tag can reach a coupling through them)
    let mut internal: BTreeMap<String, String> = BTreeMap::new();
    for p in model["parameters"]
        .as_array()
        .ok_or_else(|| err("parameters"))?
    {
        let name = p["name"]
            .as_str()
            .ok_or_else(|| refuse(format!("a parameter without a name: {p}")))?;
        match p.get("nature").and_then(Value::as_str) {
            Some("internal") => {
                // a constant (`ZERO`) has the expression null and a value; an absent or
                // non-text expression is refused (a tag could hide behind it)
                let expression = match p.get("expression") {
                    Some(Value::String(e)) => e.as_str(),
                    Some(Value::Null) if p.get("value").is_some_and(|v| !v.is_null()) => "",
                    other => {
                        return Err(refuse(format!(
                            "internal parameter {name}: expression {other:?} is neither a text nor null with a value"
                        )));
                    }
                };
                internal.insert(name.to_owned(), expression.to_owned());
            }
            Some("external") => {}
            other => {
                return Err(refuse(format!(
                    "parameter {name}: nature {other:?} is neither \"internal\" nor \"external\"; refused (an unknown spelling could hide a tag)"
                )));
            }
        }
    }
    let reaches_tag = |text: &str| -> bool {
        let mut seen = BTreeSet::new();
        let mut todo = vec![text.to_owned()];
        while let Some(t) = todo.pop() {
            if has_symbol(&t, &tag_refs) {
                return true;
            }
            for w in identifiers(&t) {
                if let Some(e) = internal.get(&w)
                    && seen.insert(w)
                {
                    todo.push(e.clone());
                }
            }
        }
        false
    };
    let ghost_of_particle = |f: &str| -> Option<i64> {
        particles
            .get(f)
            .and_then(|p| p.get("ghost_number"))
            .and_then(Value::as_i64)
    };
    let is_fermion = |f: &str| {
        particles.get(f).is_some_and(|p| {
            p["spin"].as_i64() == Some(2) && p["field_kind"].as_str() == Some(FIELD_KINDS_FIELD)
        })
    };
    // the antiparticle relation from the structure (the sign of `pdg_code` and
    // `antiname`, which must name each other with opposite codes), never from the
    // spelling of a name; a fermion without it is refused
    let mut barred_of: BTreeMap<&str, bool> = BTreeMap::new();
    let mut field_of: BTreeMap<&str, &str> = BTreeMap::new();
    for (name, p) in &particles {
        let code = p.get("pdg_code").and_then(Value::as_i64);
        let anti = p.get("antiname").and_then(Value::as_str);
        let back = anti.and_then(|a| particles.get(a)).map(|q| {
            (
                q.get("antiname").and_then(Value::as_str),
                q.get("pdg_code").and_then(Value::as_i64),
            )
        });
        match (code, anti, back) {
            (Some(c), Some(a), Some((Some(b), Some(d))))
                if c != 0
                    && b == name.as_str()
                    && (a != name.as_str() || c > 0)
                    && (a == name.as_str() || d == -c) =>
            {
                let barred = c < 0;
                barred_of.insert(name.as_str(), barred);
                field_of.insert(name.as_str(), if barred { a } else { name.as_str() });
            }
            _ if is_fermion(name) => {
                return Err(refuse(format!(
                    "particle {name}: no antiparticle relation in its structure (an integer pdg_code and an antiname that names it back with the opposite code); refused (never read from the spelling)"
                )));
            }
            _ => {}
        }
    }
    let barred = |f: &str| barred_of.get(f).copied().unwrap_or(false);
    let field = |f: &str| {
        field_of
            .get(f)
            .map_or_else(|| f.to_owned(), |x| (*x).to_owned())
    };
    // the ghost-number-0 vertex families: every rule of ghost number 0 (any role) except the
    // singular counterterms deltaS<L>, which are never loop vertices
    let mut o1 = AdmissionRow {
        condition: "O1".into(),
        required: true,
        rules: 0,
        summands: 0,
        legs: 0,
        failures: vec![],
    };
    let mut o2 = AdmissionRow {
        condition: "O2".into(),
        required: true,
        rules: 0,
        summands: 0,
        legs: 0,
        failures: vec![],
    };
    let mut o3 = AdmissionRow {
        condition: "O3".into(),
        required: true,
        rules: 0,
        summands: 0,
        legs: 0,
        failures: vec![],
    };
    let mut chir: BTreeMap<String, BTreeSet<char>> = BTreeMap::new();
    let mut value_memo: BTreeMap<String, std::result::Result<bool, String>> = BTreeMap::new();
    let mut first_seen: BTreeMap<String, String> = BTreeMap::new();
    for v in rules {
        let role = v["role"].as_str().unwrap_or("");
        let name = v["name"].as_str().unwrap_or("?").to_owned();
        let parts: Vec<String> = v["particles"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|p| p.as_str().map(str::to_owned))
            .collect();
        let ghost: Option<i64> = parts.iter().map(|p| ghost_of_particle(p)).sum();
        let Some(ghost) = ghost else {
            o2.failures.push(format!(
                "{name}: a particle without a ghost number (the rule cannot be classified)"
            ));
            continue;
        };
        if ghost != 0 || role == "ct_singular" {
            continue;
        }
        o2.rules += 1;
        if role == "tree" && parts.len() == 2 && parts.iter().any(|p| is_fermion(p)) {
            o3.failures
                .push(format!("{name}: a two-point tree rule of a fermion field"));
        }
        let fl: BTreeMap<String, String> = parts
            .iter()
            .enumerate()
            .filter(|(_, p)| is_fermion(p))
            .map(|(i, p)| (format!("idx(1,{})", i + 1), p.clone()))
            .collect();
        // couplings: no Laurent power other than 0, no eps, eta, d, dh. Read by the
        // format (an array of rows, each a name, null or an array of names and
        // nulls); any other entry fails by name, never dropped unread
        let mut coupling_names: Vec<&str> = Vec::new();
        match v.get("couplings") {
            Some(Value::Array(rows)) => {
                for row in rows {
                    let entries: Vec<&Value> = match row {
                        Value::Array(a) => a.iter().collect(),
                        x => vec![x],
                    };
                    for x in entries {
                        match x {
                            Value::String(c) => coupling_names.push(c),
                            Value::Null => {}
                            other => o2.failures.push(format!(
                                "{name}: a coupling entry that is neither a name nor null ({other}): undecidable"
                            )),
                        }
                    }
                }
            }
            other => o2.failures.push(format!(
                "{name}: the couplings are not an array of rows ({other:?}): undecidable"
            )),
        }
        // colour structures: no eps, eta, d, dh (read like couplings, through the
        // internal parameters); an entry that is not a text fails
        match v.get("color_structures") {
            Some(Value::Array(cs)) => {
                for c in cs {
                    match c.as_str() {
                        Some(t) if has_symbol(t, &struct_tags) || reaches_tag(t) => {
                            o2.failures.push(format!(
                                "{name}: the colour structure {t} has eps, eta, d or dh"
                            ));
                        }
                        Some(_) => {}
                        None => o2.failures.push(format!(
                            "{name}: a colour structure that is not a text ({c}): undecidable"
                        )),
                    }
                }
            }
            other => o2.failures.push(format!(
                "{name}: the colour structures are not an array ({other:?}): undecidable"
            )),
        }
        for c in coupling_names {
            let Some(x) = couplings.get(c) else {
                o2.failures.push(format!(
                    "{name}: the coupling {c} is not in the file (undecidable)"
                ));
                continue;
            };
            let terms = x
                .get("laurent")
                .and_then(|l| l.get("terms"))
                .and_then(Value::as_object);
            let mut texts = vec![x["expression"].as_str().unwrap_or("").to_owned()];
            if let Some(t) = terms {
                if t.keys().any(|k| k != "0") {
                    o2.failures.push(format!(
                        "{name}: coupling {c} has a Laurent power other than 0"
                    ));
                }
                texts.extend(t.values().filter_map(Value::as_str).map(str::to_owned));
            }
            if texts.iter().any(|t| reaches_tag(t)) {
                o2.failures
                    .push(format!("{name}: coupling {c} has eps, eta, d or dh"));
            }
            for t in &texts {
                for o in hidden_hatted(t) {
                    o2.failures.push(format!(
                        "{name}: coupling {c}: a full and a barred {o}: a hidden hatted object"
                    ));
                }
            }
        }
        let snames: Vec<String> = v["lorentz_structures"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|s| s.as_str().map(str::to_owned))
            .collect();
        if !fl.is_empty() {
            o1.rules += 1;
            if snames.is_empty() {
                o1.failures.push(format!(
                    "{name}: a rule with fermion legs and no Lorentz structure (undecidable)"
                ));
            }
        }
        // the texts of the rule's Lorentz structures: a full object in one and the barred object on
        // the same labels in another is refused too, never across rules
        let mut rule_structures: Vec<String> = Vec::new();
        for sname in &snames {
            let Some(s) = structures.get(sname).cloned() else {
                o1.failures.push(format!(
                    "{name}: the Lorentz structure {sname} is not in the file (undecidable)"
                ));
                continue;
            };
            if s.contains("Hat(") {
                o2.failures
                    .push(format!("{name} ({sname}): a hatted object"));
            }
            for o in hidden_hatted(&s) {
                o2.failures.push(format!(
                    "{name} ({sname}): a full and a barred {o}: a hidden hatted object"
                ));
            }
            rule_structures.push(s.clone());
            // by value: the exact reduction of the structure (every coordinate at
            // hatted rank 0, no hatted bosonic factor, no dh); a structure the
            // reader cannot read is refused, never passed
            let text_flag = s.contains("Hat(")
                || summands(&s).iter().any(|t| {
                    factors(t).iter().any(|(h, a)| {
                        (h == "Gamma" && !a.first().is_some_and(|x| x.starts_with("Bar(")))
                            || h == "PSlash"
                            || h == "Sigma"
                    })
                });
            let by_value = match value_memo.get(sname) {
                Some(v) => v.clone(),
                None => {
                    let v = crate::dirac_basis::hatted_by_value(&s).map_err(|e| e.to_string());
                    value_memo.insert(sname.clone(), v.clone());
                    v
                }
            };
            match by_value {
                Err(e) => o2.failures.push(format!(
                    "{name} ({sname}): not decidable by value: {e}"
                )),
                Ok(true) => o2.failures.push(format!(
                    "{name} ({sname}): a hatted part by value (exact reduction)"
                )),
                Ok(false) if text_flag => o2.failures.push(format!(
                    "{name} ({sname}): the text rule flags a hatted object and the exact reduction has none: disagreement, refused"
                )),
                Ok(false) => {}
            }
            if has_symbol(&s, &struct_tags) {
                o2.failures
                    .push(format!("{name} ({sname}): a dimension symbol or the tag"));
            }
            for term in summands(&s) {
                o2.summands += 1;
                let fac = factors(&term);
                for (h, a) in &fac {
                    let barred = a.first().is_some_and(|x| x.starts_with("Bar("));
                    if (h == "Gamma" && !barred) || h == "PSlash" || h == "Sigma" {
                        o2.failures
                            .push(format!("{name} ({sname}): an unbarred Dirac matrix {h}"));
                    }
                }
                if fl.is_empty() {
                    continue;
                }
                o1.summands += 1;
                // row -> (kind, column): G flips, N passes, P/M projectors
                let mut rowmap: BTreeMap<String, (char, String)> = BTreeMap::new();
                let mut cols = BTreeSet::new();
                for (h, a) in &fac {
                    let (kind, r, c) = match h.as_str() {
                        "Gamma" | "PSlash" | "Sigma" if a.len() >= 2 => {
                            ('G', &a[a.len() - 2], &a[a.len() - 1])
                        }
                        "Gamma5" | "Identity" if a.len() >= 2 => {
                            ('N', &a[a.len() - 2], &a[a.len() - 1])
                        }
                        "ProjP" if a.len() >= 2 => ('P', &a[0], &a[1]),
                        "ProjM" if a.len() >= 2 => ('M', &a[0], &a[1]),
                        _ => {
                            o1.failures
                                .push(format!("{name} ({sname}): the matrix {h} is not followed"));
                            continue;
                        }
                    };
                    if rowmap.insert(r.clone(), (kind, c.clone())).is_some() {
                        o1.failures
                            .push(format!("{name} ({sname}): a row index used twice"));
                    }
                    cols.insert(c.clone());
                }
                // chirality of psi at a projector seen through `flips` gamma matrices
                let scan = |seq: &[char]| -> Option<char> {
                    let mut flip = false;
                    for k in seq {
                        match k {
                            'G' => flip = !flip,
                            'P' => return Some(if flip { 'L' } else { 'R' }),
                            'M' => return Some(if flip { 'R' } else { 'L' }),
                            _ => {}
                        }
                    }
                    None
                };
                let mut reached = BTreeSet::new();
                let starts: Vec<String> = rowmap
                    .keys()
                    .filter(|r| !cols.contains(*r))
                    .cloned()
                    .collect();
                for start in starts {
                    let mut chain = Vec::new();
                    let mut cur = start.clone();
                    let mut guard = 0;
                    while let Some((k, c)) = rowmap.get(&cur) {
                        chain.push(*k);
                        cur = c.clone();
                        guard += 1;
                        if guard > 64 {
                            break;
                        }
                    }
                    let end = cur;
                    let mut legs: Vec<(&String, Option<char>, &str)> = Vec::new();
                    if let Some(p) = fl.get(&end) {
                        reached.insert(end.clone());
                        let rev: Vec<char> = chain.iter().rev().copied().collect();
                        legs.push((p, scan(&rev), "psi"));
                        if barred(p) {
                            o1.failures.push(format!(
                                "{name} ({sname}): the column end {p} is a barred field"
                            ));
                        }
                    }
                    if let Some(p) = fl.get(&start) {
                        reached.insert(start.clone());
                        let c = scan(&chain).map(|c| if c == 'R' { 'L' } else { 'R' });
                        legs.push((p, c, "psibar"));
                        if !barred(p) {
                            o1.failures.push(format!(
                                "{name} ({sname}): the row end {p} is an unbarred field"
                            ));
                        }
                    }
                    for (leg, c, rowname) in legs {
                        o1.legs += 1;
                        match c {
                            None => o1.failures.push(format!(
                                "{name} ({sname}): no projector at the {rowname} leg {leg}"
                            )),
                            Some(c) => {
                                let f = field(leg);
                                chir.entry(f.clone()).or_default().insert(c);
                                first_seen.entry(f).or_insert_with(|| name.clone());
                            }
                        }
                    }
                }
                for (idx, p) in &fl {
                    if !reached.contains(idx) {
                        o1.failures.push(format!(
                            "{name} ({sname}): the fermion leg {p} is on no chain"
                        ));
                    }
                }
            }
        }
        if rule_structures.len() > 1 {
            let texts: Vec<&str> = rule_structures.iter().map(String::as_str).collect();
            for o in hidden_hatted_in(&texts) {
                o2.failures.push(format!(
                    "{name}: a full and a barred {o} across its Lorentz structures: a hidden hatted object"
                ));
            }
        }
    }
    for (f, cs) in &chir {
        if cs.len() > 1 {
            o1.failures.push(format!(
                "the field {f} has two chiralities (first seen in {})",
                first_seen.get(f).cloned().unwrap_or_default()
            ));
        }
    }
    // O3: decided on the propagator's particle (spin), and on the exact massless form
    let squeeze = |t: &str| t.chars().filter(|c| !c.is_whitespace()).collect::<String>();
    let massless_den = "((P(idx(1,1)))^2)";
    let slashes: Vec<String> = ["(1)", "(-1)"]
        .iter()
        .flat_map(|sg| {
            ["idx(1,1),idx(1,2)", "idx(1,2),idx(1,1)"]
                .iter()
                .map(move |ix| format!("{sg}*1𝑖*PSlash({ix})"))
        })
        .collect();
    for p in propagators {
        let num = squeeze(p["numerator"].as_str().unwrap_or(""));
        let den = squeeze(p["denominator"].as_str().unwrap_or(""));
        let name = p["name"].as_str().unwrap_or("?");
        let particle = p["particle"].as_str().unwrap_or("");
        o3.rules += 1;
        for o in hidden_hatted(&format!("{num}+{den}")) {
            o3.failures.push(format!(
                "{name}: a full and a barred {o} in the propagator: a hidden hatted object"
            ));
        }
        if [&num, &den]
            .iter()
            .any(|t| has_symbol(t, &struct_tags) || reaches_tag(t))
        {
            o3.failures.push(format!(
                "{name}: a dimension symbol or the tag in the propagator ({num} / {den})"
            ));
        }
        if !particles.contains_key(particle) {
            o3.failures.push(format!(
                "{name}: the propagator's particle {particle:?} is not in the file (undecidable)"
            ));
        } else if is_fermion(particle) {
            if !slashes.contains(&num) || den != massless_den {
                o3.failures.push(format!(
                    "{name}: a fermion propagator that is not +-i PSlash(p)/p^2 with the full momentum and no mass ({num} / {den})"
                ));
            }
        } else if num.contains("Bar(")
            || num.contains("Hat(")
            || den.contains("Bar(")
            || den.contains("Hat(")
        {
            o3.failures.push(format!(
                "{name}: a bosonic propagator without the full metric and momentum ({num} / {den})"
            ));
        }
    }
    let mut rows = vec![o1, o2, o3];
    if let Some((ops, child_form)) = &options.o4 {
        let mut o4 = AdmissionRow {
            condition: "O4".into(),
            required: false,
            rules: ops.len(),
            summands: 0,
            legs: 0,
            failures: vec![],
        };
        for op in ops {
            let ok = op == "S0"
                || op == "Delta1"
                || (op.starts_with("DeltaS") && op[6..].parse::<u32>().is_ok())
                || matches!(bstar_name(op), Some((_, true)));
            if !ok {
                o4.failures.push(format!("the operator {op} is a loop vertex (only S0, Delta1, DeltaS<L>, E<L>, hatDelta<L> are)"));
            }
        }
        if child_form != "in_place" {
            o4.failures.push(format!(
                "the child form is {child_form:?}, not the in-place form"
            ));
        }
        rows.push(o4);
    }
    if let Some(st) = &options.e_store {
        let mut er = AdmissionRow {
            condition: "E".into(),
            required: false,
            rules: 0,
            summands: 0,
            legs: 0,
            failures: vec![],
        };
        for e in st
            .entries
            .iter()
            .filter(|e| matches!(bstar_name(&e.name), Some((_, true))) && e.name.starts_with('E'))
        {
            er.rules += 1;
            for (k, v) in &e.laurent {
                if !is_zero(v) {
                    er.failures.push(format!(
                        "entry '{}', key ({}, {}): E<L> is not zero ({})",
                        e.name,
                        k.0,
                        k.1,
                        describe(v)
                    ));
                }
            }
        }
        rows.push(er);
    }
    let chirality = chir
        .into_iter()
        .map(|(f, cs)| {
            (
                f,
                cs.into_iter()
                    .map(String::from)
                    .collect::<Vec<_>>()
                    .join(","),
            )
        })
        .collect();
    Ok(AdmissionRecord {
        fingerprint: Some(model_fingerprint(model)),
        entries: vec![
            "every vertex rule of ghost number 0 except the roles ct_singular".into(),
            "the propagators".into(),
        ],
        rows,
        chirality,
        version: ADMISSION_VERSION.into(),
        legacy: None,
    })
}

/// The entries of a plain store whose name is a B\* vertex (`E<L>`,
/// `hatDelta<L>`), with their loop order.
pub fn bstar_vertices(store: &PlainStore) -> Vec<(&PlainEntry, u32)> {
    store
        .entries
        .iter()
        .filter_map(|e| match bstar_name(&e.name) {
            Some((l, true)) => Some((e, l)),
            _ => None,
        })
        .collect()
}

/// C4 on an order store as it is inserted (the [`crate::store::OrderStore`]):
/// the name and key checks of [`check_bstar_keys`] on its key skeleton, and the
/// syntactic test of the `(0, 0)` key of every `hatDelta<L>`: every term of its
/// canonical density carries a hatted object (`ghat`, `gammahat`, a hatted
/// scalar product), so a four-dimensional coordinate or a full object written
/// "full minus barred" is refused, naming the entry and the key.
pub fn check_store_form(store: &crate::store::OrderStore) -> Result<()> {
    use symbolica::atom::AtomView;
    check_bstar_keys(&crate::remainders::key_skeleton(store), false)?;
    for e in store
        .entries()
        .iter()
        .filter(|e| e.name.starts_with("hatDelta"))
    {
        let f = e.coefficient((0, 0));
        let expr = f.density().expression();
        let terms: Vec<AtomView> = match expr.as_view() {
            AtomView::Add(a) => a.iter().collect(),
            v => vec![v],
        };
        if f.is_zero() {
            continue;
        }
        let bad = terms
            .iter()
            .filter(|t| !crate::functional::is_evanescent(**t))
            .count();
        if bad > 0 {
            return Err(insert_err(format!(
                "entry '{}', key (0, 0): {bad} of {} terms without a hatted object (a four-dimensional coordinate, or a full object written full minus barred) (C4)",
                e.name,
                terms.len()
            )));
        }
    }
    Ok(())
}
