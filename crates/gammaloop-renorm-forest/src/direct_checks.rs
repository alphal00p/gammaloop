//! The direct path's document checks of the end gate. Pure functions on ONE document or ONE pair; the direct readers
//! call them. The decoding is strict; `d21_interim_refusal` is final: no flagged group is removed or admitted at any
//! coordinate.
//!
//! - [`d21_interim_refusal`] (`DirectFlaggedGroup`): on the ORIGINAL bytes, before any value map is used. Only the
//!   exact empty state passes: `constant_flagged_groups == "no_flagged_group"`, `retained_constant_groups == []`,
//!   `coloured_elements_clean == true`. A retained group NEVER makes a document clean.
//! - [`c12_direct_form`] (`DirectWitnessForm`): the typed C12 entry, exactly as the contraction's writer and class sum
//!   write it; never credited as a witness.
//! - [`certificate_applicable`] (`CertificateNotApplicable`): ghost number 1 is `complete` or
//!   `zero_convergent_root`, ghost number 0 is `not_requested`.
//! - [`pair_mismatch`] (`DirectPairMismatch`): a contracted line and its raw graph agree on the whole stamp (the raw
//!   one without its retained groups' `terms`) and on the WHOLE `c12` object.
//!
//! THE TWINS' LIFT: the same ONE rule as the step and the admission, resolved ONLY with a complete erasure.
//! [`d21_interim_refusal`] also passes a transported document (contracted line, chunk sum, class record) in the state
//! `flagged_all_resolved` with its coloured elements clean whose own `erased_groups` cover every one of its retained
//! groups, each a complete two-decider erasure (THE coverage, `direct_admission::erasure_coverage`, the decider of
//! `DirectStamp::unresolved`); a raw record (the engine never writes `flagged_all_resolved`) in the state `unresolved`,
//! strictly well formed, is refused as before but marked [`D21Refused::lifted_by_twin`]: the reader lifts it only when
//! its contracted line is admitted resolved and its entries cover the RAW record's retained groups
//! (`direct_readers::line_resolves_raw`). [`pair_mismatch`] pairs a raw `unresolved` record with a contracted line
//! resolved by its `erased_groups` (the flagged status, `coloured_elements_clean` and `erased_groups` are the
//! erasure's; every other field and the `c12` stay equal). A contracted line carries its retained groups WITH their
//! `terms` (the contraction copies the raw fields, `gammaloop-api` `contract_networks.rs`, and the coverage reads the
//! terms): the lift admits `terms` on every kind.

use std::cell::RefCell;
use std::collections::BTreeSet;

use feynkit_renorm::direct_admission::{
    C12NotComputed, DirectCertificate, DirectStamp, ELEMENTS_CLEAN_FIELD, ERASED_GROUPS_FIELD, FLAGGED_GROUPS_FIELD,
    FlaggedGroups, RETAINED_GROUPS_FIELD, RetainedContent, erasure_coverage,
};
use feynkit_renorm::mu_ladder::binding::ErasedGroup;
use gammaloop_renorm::fsutil::sha256_hex;
use serde::de::{DeserializeSeed, Deserializer, MapAccess, SeqAccess, Visitor};
use serde_json::{Map, Value, json};

/// The kind of a direct document.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DocKind {
    /// A raw record (a line of `records.jsonl`).
    Raw,
    /// A contracted line (`contracted.jsonl`).
    Contracted,
    /// A chunk's class sum (`chunk_sum.json`, `constant: partial`).
    ChunkSum,
    /// A class record (`class_record.json`).
    ClassRecord,
}

impl DocKind {
    /// The kind as a refusal names it.
    pub fn label(self) -> &'static str {
        match self {
            DocKind::Raw => "raw record",
            DocKind::Contracted => "contracted line",
            DocKind::ChunkSum => "chunk sum",
            DocKind::ClassRecord => "class record",
        }
    }

    /// Whether the document holds its fields in its `header` (a class sum's documents) rather than at its top.
    fn in_header(self) -> bool {
        matches!(self, DocKind::ChunkSum | DocKind::ClassRecord)
    }
}

/// The members a retained group may carry, `terms` on every kind under the twins' lift (module documentation:
/// the contraction copies a raw record's groups with their terms, and THE coverage reads them).
const GROUP_MEMBERS: [&str; 9] = ["graph", "r", "k", "mass_state", "factor", "terms", "flags", "reader_outcome", "reason"];

/// The members of a retained group's `flags` object.
const FLAG_MEMBERS: [&str; 4] = ["auxiliary_mass", "logarithm", "master_constant", "float"];

/// A document refused by [`d21_interim_refusal`]: the document kind, the graph or class, the unit, the offending
/// member (a JSON pointer) and its state.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct D21Refused {
    pub kind: DocKind,
    pub at: String,
    pub unit: String,
    pub field: String,
    pub state: String,
    /// The twins' lift (module documentation): a raw record refused ONLY for its state `unresolved`, strictly well
    /// formed; the reader lifts it only when its contracted line resolves it with a complete erasure.
    pub lifted_by_twin: bool,
}

impl D21Refused {
    /// The refusal's detail text.
    pub fn detail(&self) -> String {
        format!("{} {} (unit {}): {} {}", self.kind.label(), self.at, self.unit, self.field, self.state)
    }
}

/// A JSON value read with the pointer of every member that occurs twice in its object (the FIRST occurrence is
/// kept): the strict reading that a `serde_json::Value` map cannot give (it keeps the last one silently).
struct Strict<'a> {
    path: String,
    twice: &'a RefCell<Vec<String>>,
}

impl<'de> DeserializeSeed<'de> for Strict<'_> {
    type Value = Value;
    fn deserialize<D: Deserializer<'de>>(self, d: D) -> Result<Value, D::Error> {
        d.deserialize_any(self)
    }
}

impl<'de> Visitor<'de> for Strict<'_> {
    type Value = Value;
    fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("a JSON value")
    }
    fn visit_bool<E: serde::de::Error>(self, v: bool) -> Result<Value, E> {
        Ok(Value::Bool(v))
    }
    fn visit_i64<E: serde::de::Error>(self, v: i64) -> Result<Value, E> {
        Ok(Value::from(v))
    }
    fn visit_u64<E: serde::de::Error>(self, v: u64) -> Result<Value, E> {
        Ok(Value::from(v))
    }
    fn visit_f64<E: serde::de::Error>(self, v: f64) -> Result<Value, E> {
        Ok(Value::from(v))
    }
    fn visit_str<E: serde::de::Error>(self, v: &str) -> Result<Value, E> {
        Ok(Value::from(v))
    }
    fn visit_string<E: serde::de::Error>(self, v: String) -> Result<Value, E> {
        Ok(Value::from(v))
    }
    fn visit_unit<E: serde::de::Error>(self) -> Result<Value, E> {
        Ok(Value::Null)
    }
    fn visit_none<E: serde::de::Error>(self) -> Result<Value, E> {
        Ok(Value::Null)
    }
    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Value, A::Error> {
        let mut out = Vec::new();
        while let Some(v) = seq.next_element_seed(Strict { path: format!("{}/{}", self.path, out.len()), twice: self.twice })? {
            out.push(v);
        }
        Ok(Value::Array(out))
    }
    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Value, A::Error> {
        let mut out = Map::new();
        while let Some(k) = map.next_key::<String>()? {
            let path = format!("{}/{k}", self.path);
            let v = map.next_value_seed(Strict { path: path.clone(), twice: self.twice })?;
            if out.contains_key(&k) {
                self.twice.borrow_mut().push(path);
            } else {
                out.insert(k, v);
            }
        }
        Ok(Value::Object(out))
    }
}

/// The state a document is read in (the twins' lift, module documentation).
#[derive(Clone, Copy, PartialEq, Eq)]
enum D21State {
    /// `no_flagged_group`: the exact empty state, as before.
    Empty,
    /// `flagged_all_resolved` on a transported document: resolved only by THE coverage of its own `erased_groups`.
    Erased,
    /// `unresolved` on a raw record: refused, lifted only by its contracted line ([`D21Refused::lifted_by_twin`]).
    RawUnresolved,
}

/// THE interim flagged-group refusal of a direct document (module documentation), on its ORIGINAL bytes. `None`: the
/// exact empty state, or (the twins' lift) a transported document resolved by a complete erasure. `Some`: refused by
/// name (`DirectFlaggedGroup`), with the first offending member in this order: a member twice on the path to the three
/// fields (the top level; for a chunk sum or a class record the `header`; the retained groups' members and their
/// `flags`; the `erased_groups` entries), bytes that are not one JSON object, then each of the three fields (absent,
/// `null`, the wrong type, a state other than the empty one, `flagged_all_resolved` on a transported document and
/// `unresolved` on a raw record), a retained group's unknown, `null` or mistyped member, a non-empty
/// `retained_constant_groups` in the empty state, and in the state `flagged_all_resolved` the first gap of THE
/// coverage (`erased_groups` absent, not an array, an entry not a complete two-decider erasure, a group not erased). A
/// raw record in the state `unresolved` with every member well formed is refused with [`D21Refused::lifted_by_twin`].
pub fn d21_interim_refusal(kind: DocKind, bytes: &[u8], at: &str, unit: &str) -> Option<D21Refused> {
    let refused = |field: String, state: String| {
        Some(D21Refused { kind, at: at.to_owned(), unit: unit.to_owned(), field, state, lifted_by_twin: false })
    };
    let twice = RefCell::new(Vec::new());
    let mut de = serde_json::Deserializer::from_slice(bytes);
    let strict = Strict { path: String::new(), twice: &twice };
    let doc = match strict.deserialize(&mut de).and_then(|v| de.end().map(|()| v)) {
        Ok(v) => v,
        Err(e) => return refused("/".into(), format!("is not one JSON document: {e}")),
    };
    let base = if kind.in_header() { "/header" } else { "" };
    let groups = format!("{base}/{RETAINED_GROUPS_FIELD}/");
    let erased_entries = format!("{base}/{ERASED_GROUPS_FIELD}/");
    let on_path = |p: &str| {
        let depth = p.matches('/').count();
        depth == 1
            || (kind.in_header() && p.starts_with("/header/") && depth == 2)
            || p.starts_with(&groups)
            || p.starts_with(&erased_entries)
    };
    if let Some(p) = twice.borrow().iter().find(|p| on_path(p.as_str())) {
        return refused(p.clone(), "occurs more than once (refused before any value is used)".into());
    }
    let Some(holder) = doc.pointer(base).and_then(Value::as_object) else {
        return refused(if base.is_empty() { "/".into() } else { base.into() }, "is not an object".into());
    };
    let field = |name: &str| format!("{base}/{name}");
    for name in [FLAGGED_GROUPS_FIELD, RETAINED_GROUPS_FIELD, ELEMENTS_CLEAN_FIELD] {
        match holder.get(name) {
            None => return refused(field(name), "absent".into()),
            Some(Value::Null) => return refused(field(name), "null".into()),
            Some(_) => {}
        }
    }
    let state = match &holder[FLAGGED_GROUPS_FIELD] {
        Value::String(s) if s == FlaggedGroups::NoFlaggedGroup.label() => D21State::Empty,
        Value::String(s) if s == FlaggedGroups::FlaggedAllResolved.label() && kind != DocKind::Raw => D21State::Erased,
        Value::String(s) if s == FlaggedGroups::Unresolved.label() && kind == DocKind::Raw => D21State::RawUnresolved,
        Value::String(s) => return refused(field(FLAGGED_GROUPS_FIELD), format!("{s:?}")),
        other => return refused(field(FLAGGED_GROUPS_FIELD), format!("not a string ({other})")),
    };
    match &holder[ELEMENTS_CLEAN_FIELD] {
        Value::Bool(true) => {}
        // the raw record's own state (its contracted line, resolved, states them clean)
        Value::Bool(false) if state == D21State::RawUnresolved => {}
        other => return refused(field(ELEMENTS_CLEAN_FIELD), format!("{other} (only true is clean)")),
    }
    let Value::Array(items) = &holder[RETAINED_GROUPS_FIELD] else {
        return refused(field(RETAINED_GROUPS_FIELD), "not an array".into());
    };
    for (i, item) in items.iter().enumerate() {
        let at_item = format!("{base}/{RETAINED_GROUPS_FIELD}/{i}");
        let Some(members) = item.as_object() else {
            return refused(at_item, "is not an object".into());
        };
        for (k, v) in members {
            let member = format!("{at_item}/{k}");
            if !GROUP_MEMBERS.contains(&k.as_str()) {
                return refused(member, "is an unknown member".into());
            }
            let typed = match k.as_str() {
                "r" | "k" => v.is_u64(),
                "flags" => v.as_object().is_some_and(|f| {
                    f.iter().all(|(n, b)| FLAG_MEMBERS.contains(&n.as_str()) && b.is_boolean())
                }),
                _ => v.is_string(),
            };
            if !typed {
                return refused(member, format!("{v} (null or the wrong type)"));
            }
        }
    }
    match state {
        D21State::Empty if !items.is_empty() => {
            refused(field(RETAINED_GROUPS_FIELD), format!("holds {} retained group(s): never clean", items.len()))
        }
        D21State::Empty => None,
        // the twins' lift: THE coverage of the document's own erased groups, the decider of `DirectStamp::unresolved`
        D21State::Erased => match holder.get(ERASED_GROUPS_FIELD) {
            None | Some(Value::Null) => refused(
                field(ERASED_GROUPS_FIELD),
                "absent (flagged_all_resolved only with a complete erasure of every retained group)".into(),
            ),
            Some(Value::Array(erased)) => erasure_coverage(items, erased)
                .err()
                .and_then(|gap| refused(field(ERASED_GROUPS_FIELD), format!("{gap} (no complete erasure)"))),
            Some(other) => refused(field(ERASED_GROUPS_FIELD), format!("not an array ({other})")),
        },
        D21State::RawUnresolved => Some(D21Refused {
            kind,
            at: at.to_owned(),
            unit: unit.to_owned(),
            field: field(FLAGGED_GROUPS_FIELD),
            state: format!(
                "{:?} (a raw record; lifted only when its contracted line resolves it with a complete erasure)",
                FlaggedGroups::Unresolved.label()
            ),
            lifted_by_twin: true,
        }),
    }
}

/// The DISTINCT graphs named by a chunk sum's or a class record's OWN erased groups: its `erased_groups` stamp field
/// in its `/header`, as `class-sum` writes it (`DirectStamp::erased_field`); each entry read by the binding's reader
/// ([`ErasedGroup::read`]), a complete two-decider erasure, its graph that of its name
/// ([`RetainedContent::of_erased`]). None when the document has no such field.
///
/// # Errors
///
/// A malformed field (null, not an array, an entry unread, not a complete erasure or of a malformed name): refused,
/// never defaulted.
pub fn erased_graphs(kind: DocKind, doc: &Value) -> Result<BTreeSet<String>, String> {
    let base = if kind.in_header() { "/header" } else { "" };
    let holder = doc.pointer(base).and_then(Value::as_object).ok_or_else(|| format!("{base} is not an object"))?;
    let list = match holder.get(ERASED_GROUPS_FIELD) {
        None => return Ok(BTreeSet::new()),
        Some(Value::Array(list)) => list,
        Some(other) => return Err(format!("{base}/{ERASED_GROUPS_FIELD} is not an array ({other})")),
    };
    let mut graphs = BTreeSet::new();
    for (i, entry) in list.iter().enumerate() {
        let at = format!("{base}/{ERASED_GROUPS_FIELD}/{i}");
        let group = ErasedGroup::read(entry, &at)?;
        group.complete_erasure().map_err(|e| format!("{at}: {e}"))?;
        graphs.insert(RetainedContent::of_erased(&group).map_err(|e| format!("{at}: {e}"))?.graph);
    }
    Ok(graphs)
}

/// The count [`c12_direct_form`] requires as the `c12.cleaned` of a chunk sum or a class record: the number of the
/// graphs that the gate itself counted (`counted`: `DirectChunkFacts::cleaned` of the piece, or of all pieces of the
/// class), never a number of the document. The document's own erased groups ([`erased_graphs`]) must read, and each
/// graph they name must be among the counted ones.
///
/// # Errors
///
/// A malformed `erased_groups` field, or a graph in it that the gate did not count.
pub fn cleaned_count(kind: DocKind, doc: &Value, counted: &BTreeSet<String>) -> Result<u64, String> {
    if let Some(g) = erased_graphs(kind, doc)?.difference(counted).next() {
        return Err(format!("{}: {ERASED_GROUPS_FIELD} names {g}, which no line of the run shows as cleaned", kind.label()));
    }
    u64::try_from(counted.len()).map_err(|e| e.to_string())
}

/// Whether the engine's exact reduction touched the keys of a direct raw record, as the writer of a class sum asks it
/// (`groups::record_cleaned`): its `removed_by_exact_reduction` has an entry, or it has an `exact_reduction` block. The
/// removals inside its elements do not count here, but they are read by the same rules.
///
/// # Errors
///
/// By name: a removal at `k = 0`, in the record or in an element (`DirectConstantRemoval`: from the constant nothing is
/// ever removed); a removal that does not read (`unread`, from `direct_readers::erased_items`) or an `exact_reduction`
/// that is neither absent nor a block with content (`DirectRemovalUnreadable`).
pub fn touched_by_exact_reduction(v: &Value, unread: &[String]) -> Result<bool, (&'static str, String)> {
    if let Some(u) = unread.first() {
        return Err(("DirectRemovalUnreadable", format!("{u} ({} in all)", unread.len())));
    }
    let entries = |o: &Value, field: &str| o[field].as_array().cloned().unwrap_or_default();
    let places = std::iter::once(("the record".to_owned(), v))
        .chain(v["elements"].as_array().into_iter().flatten().enumerate().map(|(i, e)| (format!("element {i}"), e)));
    for (at, o) in places {
        for field in ["removed_by_exact_reduction", "removed_by_exact_reduction_before_mass_identification"] {
            if let Some(x) = entries(o, field).iter().find(|x| x["k"] == 0) {
                return Err(("DirectConstantRemoval", format!("{at}: {field} holds {x}: nothing is removed from the constant")));
            }
        }
    }
    let block = match v.get("exact_reduction") {
        None | Some(Value::Null) => false,
        Some(Value::Object(o)) if !o.is_empty() => true,
        Some(other) => return Err(("DirectRemovalUnreadable", format!("exact_reduction is {other}"))),
    };
    Ok(block || !entries(v, "removed_by_exact_reduction").is_empty())
}

/// The typed C12 entry of a direct document (`DirectWitnessForm` otherwise): a raw record or a contracted line
/// carries EXACTLY `{"computed": false, "not_computed": "direct_scheme", "reason": <fixed sentence>}`; a chunk sum or a
/// class record EXACTLY `{"cleaned": e, "unclean": 0, "summary": {"clean": false, "failing": [], "graphs": n,
/// "not_computed": "direct_scheme", "ordinary_children_examined": 0, "vacuous": 0, "with_witness": 0}}`, where `e` is
/// `cleaned`, the number of graphs that the gate itself counted ([`cleaned_count`]): each graph once whose raw record
/// the engine's exact reduction touched or whose contracted line has erased groups. Any other shape (a missing or other
/// reason, `computed: true`, a claimed clean, an extra witness field, a `cleaned` other than `e`) is refused. `cleaned`
/// is not read for a raw record or a contracted line.
///
/// # Errors
///
/// What differs.
pub fn c12_direct_form(kind: DocKind, c12: Option<&Value>, cleaned: u64) -> Result<(), String> {
    let reason = C12NotComputed::DirectScheme;
    let got = c12.cloned().unwrap_or(Value::Null);
    let want = match kind {
        DocKind::Raw | DocKind::Contracted => {
            json!({"computed": false, "not_computed": reason.label(), "reason": reason.reason()})
        }
        DocKind::ChunkSum | DocKind::ClassRecord => {
            let graphs = got.pointer("/summary/graphs").filter(|g| g.is_u64()).cloned().unwrap_or(Value::Null);
            if graphs.is_null() {
                return Err(format!("{}: c12.summary.graphs is not a count: {got}", kind.label()));
            }
            json!({"cleaned": cleaned, "unclean": 0, "summary": {"clean": false, "failing": [], "graphs": graphs,
                   "not_computed": reason.label(), "ordinary_children_examined": 0, "vacuous": 0, "with_witness": 0}})
        }
    };
    if got == want { Ok(()) } else { Err(format!("{}: c12 {got} is not the typed {want}", kind.label())) }
}

/// Whether the certificate `constant` applies to a graph of ghost number `ghost` (`CertificateNotApplicable`
/// otherwise): ghost number 1 is `complete` or `zero_convergent_root`, ghost number 0 is `not_requested`.
///
/// # Errors
///
/// The certificate and the ghost number.
pub fn certificate_applicable(ghost: u64, constant: &str) -> Result<(), String> {
    let allowed: &[DirectCertificate] = match ghost {
        0 => &[DirectCertificate::NotRequested],
        1 => &[DirectCertificate::Complete, DirectCertificate::ZeroConvergentRoot],
        _ => &[],
    };
    if allowed.iter().any(|c| c.label() == constant) {
        Ok(())
    } else {
        Err(format!("the certificate {constant:?} does not apply at ghost number {ghost}"))
    }
}

/// The sha256 of a `c12` object's canonical JSON (keys sorted; the pairing's whole-`c12` digest).
pub fn c12_digest(c12: Option<&Value>) -> String {
    sha256_hex(serde_json::to_string(c12.unwrap_or(&Value::Null)).unwrap_or_default().as_bytes())
}

/// The pairing of a contracted line with its raw graph (`DirectPairMismatch` when `Some`): the stamp of each (both
/// without their retained groups' `terms`, which each side's coverage binds) equal field by field, and the whole
/// `c12` objects equal (by [`c12_digest`]). The twins' lift (module documentation): a contracted line carrying
/// `erased_groups` pairs only with a raw `unresolved` record and only when THE rule resolves the line
/// ([`DirectStamp::unresolved`]: its entries cover its retained groups, each a complete two-decider erasure); the
/// flagged status, `coloured_elements_clean` and `erased_groups` are then the erasure's, every other field equal.
/// `Some`: the fields that differ.
pub fn pair_mismatch(raw: &DirectStamp, raw_c12: Option<&Value>, contracted: &DirectStamp, contracted_c12: Option<&Value>) -> Option<String> {
    let without_terms = |stamp: &DirectStamp| {
        let mut stamp = stamp.clone();
        for group in &mut stamp.retained {
            if let Some(members) = group.as_object_mut() {
                members.remove("terms");
            }
        }
        stamp
    };
    // decided on the line as it is (THE coverage reads its groups' terms)
    let erased_line = contracted.erased.as_ref().map(|_| !contracted.unresolved());
    let mut raw = without_terms(raw);
    let contracted = &without_terms(contracted);
    let mut differ: Vec<String> = Vec::new();
    match erased_line {
        None => {}
        Some(false) => differ.push(
            "erased_groups: the contracted line is not resolved by them (a complete two-decider erasure of every \
             retained group is required)"
                .into(),
        ),
        Some(true) if raw.flagged != FlaggedGroups::Unresolved.label() => differ.push(format!(
            "constant_flagged_groups: raw {}, a line resolved by an erasure pairs only with a raw unresolved record",
            raw.flagged
        )),
        Some(true) => {
            raw.flagged.clone_from(&contracted.flagged);
            raw.elements_clean = contracted.elements_clean;
            raw.erased.clone_from(&contracted.erased);
        }
    }
    let theirs = contracted.fields();
    differ.extend(raw
        .fields()
        .into_iter()
        .zip(theirs)
        .filter(|((_, a), (_, b))| a != b)
        .map(|((name, a), (_, b))| format!("{name}: raw {a}, contracted {b}")));
    if raw != *contracted && differ.is_empty() {
        differ.push("the stamps differ".into());
    }
    if c12_digest(raw_c12) != c12_digest(contracted_c12) {
        differ.push(format!("c12: raw {}, contracted {}", c12_digest(raw_c12), c12_digest(contracted_c12)));
    }
    (!differ.is_empty()).then(|| differ.join("; "))
}

#[cfg(test)]
mod tests {
    use super::*;

    const CLEAN: &str = r#""constant_flagged_groups": "no_flagged_group", "retained_constant_groups": [], "coloured_elements_clean": true"#;
    const GROUP: &str = r#"{"graph": "g1", "r": 0, "k": 0, "mass_state": "massive", "factor": "F", "terms": "(t)", "reader_outcome": "zero"}"#;

    /// The refusal as `"<member> <state>"`, `None` when clean.
    fn d21(kind: DocKind, text: &str) -> Option<String> {
        d21_interim_refusal(kind, text.as_bytes(), "g1", "u0").map(|r| {
            assert_eq!((r.kind, r.at.as_str(), r.unit.as_str()), (kind, "g1", "u0"));
            format!("{} {}", r.field, r.state)
        })
    }

    /// Only the exact empty state passes, strictly decoded: one change at a time.
    #[test]
    fn only_the_exact_empty_state_passes_the_interim_refusal_of_erased_groups() {
        let raw = |d21: &str| format!(r#"{{"id": "g1", "keys": [{{"k": 1, "k": 2}}], {d21}}}"#);
        assert_eq!(d21(DocKind::Raw, &raw(CLEAN)), None, "clean (a member twice OFF the path is not the rule's)");
        let with = |field: &str, value: &str| {
            let mut v: Vec<String> = CLEAN.split(", ").map(str::to_owned).collect();
            for x in &mut v {
                if x.starts_with(&format!("\"{field}\"")) {
                    *x = if value.is_empty() { String::new() } else { format!("\"{field}\": {value}") };
                }
            }
            raw(&v.into_iter().filter(|x| !x.is_empty()).collect::<Vec<_>>().join(", "))
        };
        let group = |change: &str| GROUP.replacen('{', &format!("{{{change}"), 1);
        let cases: Vec<(String, &str, &str)> = vec![
            (with("constant_flagged_groups", "\"unresolved\""), "/constant_flagged_groups", "\"unresolved\""),
            (with("constant_flagged_groups", "\"flagged_all_resolved\""), "/constant_flagged_groups", "resolved"),
            (with("constant_flagged_groups", "\"made_up\""), "/constant_flagged_groups", "made_up"),
            (with("constant_flagged_groups", "null"), "/constant_flagged_groups", "null"),
            (with("constant_flagged_groups", "1"), "/constant_flagged_groups", "not a string"),
            (with("constant_flagged_groups", ""), "/constant_flagged_groups", "absent"),
            (with("coloured_elements_clean", "false"), "/coloured_elements_clean", "false"),
            (with("coloured_elements_clean", "\"true\""), "/coloured_elements_clean", "only true"),
            (with("coloured_elements_clean", ""), "/coloured_elements_clean", "absent"),
            (with("retained_constant_groups", "null"), "/retained_constant_groups", "null"),
            (with("retained_constant_groups", "{}"), "/retained_constant_groups", "not an array"),
            (with("retained_constant_groups", ""), "/retained_constant_groups", "absent"),
            (with("retained_constant_groups", &format!("[{GROUP}]")), "/retained_constant_groups", "never clean"),
            (with("retained_constant_groups", &format!("[{}]", group(r#""x": 1, "#))), "/retained_constant_groups/0/x", "unknown"),
            (with("retained_constant_groups", &format!("[{}]", group(r#""reason": null, "#))), "/retained_constant_groups/0/reason", "null"),
            (with("retained_constant_groups", &format!("[{}]", group(r#""flags": {"float": 1}, "#))), "/retained_constant_groups/0/flags", "wrong type"),
            (with("retained_constant_groups", &format!("[{}]", group(r#""flags": {"other": true}, "#))), "/retained_constant_groups/0/flags", "wrong type"),
            (with("retained_constant_groups", "[1]"), "/retained_constant_groups/0", "not an object"),
            // a member twice: at the top, inside a retained group, inside its flags (refused before any value is used)
            (raw(&format!(r#"{CLEAN}, "constant_flagged_groups": "no_flagged_group""#)), "/constant_flagged_groups", "more than once"),
            (raw(&format!(r#"{CLEAN}, "id": "g2""#)), "/id", "more than once"),
            (with("retained_constant_groups", &format!("[{}]", group(r#""k": 0, "#))), "/retained_constant_groups/0/k", "more than once"),
            (with("retained_constant_groups", &format!("[{}]", group(r#""flags": {"float": true, "float": false}, "#))), "/retained_constant_groups/0/flags/float", "more than once"),
            ("not json".into(), "/", "not one JSON document"),
            (format!("{} {{}}", raw(CLEAN)), "/", "not one JSON document"),
        ];
        for (text, member, state) in cases {
            let got = d21(DocKind::Raw, &text).unwrap_or_else(|| panic!("passed: {text}"));
            assert!(got.starts_with(member) && got.contains(state), "{got:?} for {text}");
        }
        // the twins' lift: a contracted line's groups carry their `terms` (the contraction copies them); in the empty
        // state a retained group is never clean, as on a raw record
        let terms = with("retained_constant_groups", &format!("[{GROUP}]"));
        assert!(d21(DocKind::Contracted, &terms).unwrap().contains("never clean"));
        // the class sums: the fields in the header; the top and the header strict
        let class = |header: &str| format!(r#"{{"schema": "s", "header": {{"class": "c", {header}}}, "graphs": [{{"a": 1, "a": 2}}]}}"#);
        for kind in [DocKind::ChunkSum, DocKind::ClassRecord] {
            assert_eq!(d21(kind, &class(CLEAN)), None);
            assert!(d21(kind, &raw(CLEAN)).unwrap().starts_with("/header "), "{kind:?}: fields at the top only");
            assert!(d21(kind, &class(&format!(r#"{CLEAN}, "class": "d""#))).unwrap().contains("/header/class occurs"));
            let two = format!(r#"{{"header": {{{CLEAN}}}, "header": {{{CLEAN}}}}}"#);
            assert!(d21(kind, &two).unwrap().contains("/header occurs more than once"));
            assert!(d21(kind, &class(&CLEAN.replace("true", "false"))).unwrap().starts_with("/header/coloured_elements_clean"));
        }
    }

    /// The typed C12 entry, exactly; every other shape is refused.
    #[test]
    fn the_typed_c12_entry_is_exact() {
        let r = C12NotComputed::DirectScheme;
        let raw = json!({"computed": false, "not_computed": r.label(), "reason": r.reason()});
        for kind in [DocKind::Raw, DocKind::Contracted] {
            assert!(c12_direct_form(kind, Some(&raw), 0).is_ok());
            for bad in [
                json!({"computed": true, "not_computed": r.label(), "reason": r.reason()}),
                json!({"computed": false, "not_computed": r.label()}),
                json!({"computed": false, "not_computed": r.label(), "reason": "another text"}),
                json!({"computed": false, "not_computed": "other", "reason": r.reason()}),
                json!({"computed": false, "not_computed": r.label(), "reason": r.reason(), "clean": true}),
                Value::Null,
            ] {
                assert!(c12_direct_form(kind, Some(&bad), 0).is_err(), "{kind:?} {bad}");
            }
            assert!(c12_direct_form(kind, None, 0).is_err());
        }
        let sum = json!({"cleaned": 0, "unclean": 0, "summary": {"clean": false, "failing": [], "graphs": 16,
                         "not_computed": "direct_scheme", "ordinary_children_examined": 0, "vacuous": 0, "with_witness": 0}});
        for kind in [DocKind::ChunkSum, DocKind::ClassRecord] {
            assert!(c12_direct_form(kind, Some(&sum), 0).is_ok());
            for (pointer, value) in [("/summary/clean", json!(true)), ("/summary/with_witness", json!(1)), ("/cleaned", json!(1)),
                                     ("/summary/graphs", json!(-1)), ("/summary/not_computed", json!("x")), ("/summary/failing", json!(["g"]))] {
                let mut bad = sum.clone();
                *bad.pointer_mut(pointer).unwrap() = value;
                assert!(c12_direct_form(kind, Some(&bad), 0).is_err(), "{kind:?} {pointer}");
            }
            let mut extra = sum.clone();
            extra["summary"]["vacuous_children"] = json!(0);
            assert!(c12_direct_form(kind, Some(&extra), 0).is_err());
            assert!(c12_direct_form(kind, Some(&raw), 0).is_err());
        }
    }

    /// A direct chunk sum's or class record's `c12.cleaned` EQUALS the number of graphs that the gate counted, on the
    /// tool's chunk sum of the erased twin (`erased_twin/chunk_sum.json`: `cleaned: 1`, six erased groups of the
    /// one graph): cleaned 1 with this graph counted passes; with none counted it is refused, with or without the
    /// erased groups; cleaned 2 is refused; an erased group of a graph that was not counted is refused; a malformed
    /// `erased_groups` is refused, never defaulted.
    #[test]
    fn a_direct_sum_s_cleaned_is_the_count_of_the_gate() {
        let real: Value = serde_json::from_str(include_str!("../tests/fixtures/erased_twin/chunk_sum.json")).unwrap();
        assert_eq!(real["header"][ERASED_GROUPS_FIELD].as_array().map(Vec::len), Some(6));
        assert_eq!(real["c12"]["cleaned"], json!(1));
        let mut none = real.clone();
        none["header"].as_object_mut().unwrap().remove(ERASED_GROUPS_FIELD);
        for kind in [DocKind::ChunkSum, DocKind::ClassRecord] {
            // cleaned 1 with its one graph counted passes
            let counted = erased_graphs(kind, &real).unwrap();
            assert_eq!(counted.len(), 1, "{kind:?}: six entries, one distinct graph");
            c12_direct_form(kind, real.get("c12"), cleaned_count(kind, &real, &counted).unwrap()).unwrap();
            // the same count without erased groups: a graph that the exact reduction touched
            assert!(erased_graphs(kind, &none).unwrap().is_empty());
            c12_direct_form(kind, none.get("c12"), cleaned_count(kind, &none, &counted).unwrap()).unwrap();
            // cleaned 1 with no graph counted is refused, and so is an erased group of a graph that was not counted
            let n = cleaned_count(kind, &none, &BTreeSet::new()).unwrap();
            assert_eq!(n, 0);
            assert!(c12_direct_form(kind, none.get("c12"), n).unwrap_err().contains("is not the typed"), "{kind:?}");
            assert!(cleaned_count(kind, &real, &BTreeSet::from(["another".to_owned()])).unwrap_err().contains("no line of the run"));
            // cleaned 2 with 1 graph counted is refused, and cleaned 1 with 2
            let mut two = real.clone();
            two["c12"]["cleaned"] = json!(2);
            let n = cleaned_count(kind, &two, &counted).unwrap();
            assert!(c12_direct_form(kind, two.get("c12"), n).unwrap_err().contains("is not the typed"), "{kind:?}");
            let more: BTreeSet<_> = counted.iter().cloned().chain(["another".to_owned()]).collect();
            let n = cleaned_count(kind, &real, &more).unwrap();
            assert!(c12_direct_form(kind, real.get("c12"), n).unwrap_err().contains("is not the typed"), "{kind:?}");
            c12_direct_form(kind, two.get("c12"), n).unwrap();
            // a malformed erased_groups is refused, never defaulted
            for (bad, why) in [
                (Value::Null, "not an array"),
                (json!({}), "not an array"),
                (json!([{"group": "x"}]), "/header/erased_groups/0"),
            ] {
                let mut doc = real.clone();
                doc["header"][ERASED_GROUPS_FIELD] = bad;
                assert!(cleaned_count(kind, &doc, &counted).unwrap_err().contains(why), "{kind:?} {why}");
            }
            let mut exact_only = real.clone();
            let entry = &mut exact_only["header"][ERASED_GROUPS_FIELD][0]["deciders"];
            entry.as_object_mut().unwrap().remove("second_decider");
            assert!(cleaned_count(kind, &exact_only, &counted).is_err(), "{kind:?}: an exact-only erasure is not counted");
        }
    }

    /// What the engine writes about its exact reduction; a removal at `k =
    /// 0` and every field that does not read are refused by name.
    #[test]
    fn the_exact_reduction_is_read_strictly() {
        let block = json!({"groups_tested": 2, "refused": [], "rule": "C1 on values", "seconds": 0.015});
        let touched = |v: Value| touched_by_exact_reduction(&v, &[]);
        let six = json!([{"k": 1, "r": 0, "terms": 6}]);
        for (v, want) in [
            (json!({"removed_by_exact_reduction": six, "exact_reduction": block}), true),
            (json!({"removed_by_exact_reduction": [], "exact_reduction": block}), true),
            (json!({"removed_by_exact_reduction": six}), true),
            (json!({}), false),
            (json!({"removed_by_exact_reduction": null, "exact_reduction": null}), false),
            // the removals of an element are read, and not counted
            (json!({"elements": [{"value": null}, {"removed_by_exact_reduction": six}]}), false),
        ] {
            assert_eq!(touched(v.clone()), Ok(want), "{v}");
            // the count of the writer of the sums is the same one
            assert_eq!(crate::groups::record_cleaned(&v), want, "{v}");
        }
        let at_zero = json!([{"k": 1, "r": 0, "terms": 6}, {"k": 0, "r": 0, "terms": 2}]);
        for v in [
            json!({"removed_by_exact_reduction": at_zero, "exact_reduction": block}),
            json!({"elements": [{}, {"removed_by_exact_reduction": at_zero}]}),
            json!({"elements": [{"removed_by_exact_reduction_before_mass_identification": at_zero}]}),
        ] {
            assert_eq!(touched(v.clone()).unwrap_err().0, "DirectConstantRemoval", "{v}");
        }
        for bad in [json!({}), json!(true), json!(1), json!("x"), json!([1])] {
            assert_eq!(touched(json!({"exact_reduction": bad})).unwrap_err().0, "DirectRemovalUnreadable", "{bad}");
        }
        let unread = ["g|record: not an array".to_owned()];
        assert_eq!(touched_by_exact_reduction(&json!({}), &unread).unwrap_err().0, "DirectRemovalUnreadable");
    }

    /// Ghost applicability of the certificate.
    #[test]
    fn the_certificate_applies_by_ghost_number() {
        for (ghost, constant, ok) in [
            (0, "not_requested", true), (0, "complete", false), (0, "zero_convergent_root", false),
            (1, "complete", true), (1, "zero_convergent_root", true), (1, "not_requested", false),
            (1, "incomplete", false), (1, "partial", false), (2, "complete", false), (0, "made_up", false),
        ] {
            assert_eq!(certificate_applicable(ghost, constant).is_ok(), ok, "{ghost} {constant}");
        }
    }

    /// The twins' lift: resolved ONLY with a complete erasure. A contracted line (and a class header) in the state
    /// `flagged_all_resolved` passes only when its own `erased_groups` cover every retained group, each a complete
    /// two-decider erasure; a raw record is never `flagged_all_resolved`, and in the state `unresolved`, well formed,
    /// it is refused and marked for its twin; the pairing of the two.
    #[test]
    fn twins_lift_resolved_only_with_a_complete_erasure() {
        use feynkit_renorm::direct_admission::{RECORD_LOCATION, RetainedContent};
        use feynkit_renorm::mu_ladder::binding::{ERASED_GROUP_DECIDERS, ErasedGroup, ErasureIdentity};
        let group = json!({"graph": "g1", "r": 0, "k": 0, "mass_state": "identified", "factor": "F", "terms": "(t)",
                           "reader_outcome": "zero"});
        let (content, _) = RetainedContent::of_group(&group, RECORD_LOCATION).unwrap();
        let sha = |c: &str| c.repeat(64);
        let entry = |deciders: &[&str]| {
            ErasedGroup {
                group: content.name(),
                terms_sha256: Some(content.terms_sha256.clone()),
                deciders: deciders.iter().map(|d| ((*d).to_owned(), "zero".to_owned())).collect(),
                identity: Some(ErasureIdentity {
                    engine_commit: "5e4a93472690869e98360cbe48f5293acd7c7dff".into(),
                    contraction_tool_commit: "3889d58e7c2f4edc5f21749c8b4d06528adc3f81".into(),
                    second_decider_sha256: sha("c"),
                    side_file_sha256: sha("e"),
                }),
                gate: None,
            }
            .json()
        };
        let doc = |flagged: &str, clean: bool, erased: Option<Value>| {
            let mut d = json!({"id": "g1", "constant_flagged_groups": flagged, "retained_constant_groups": [group.clone()],
                               "coloured_elements_clean": clean});
            if let Some(e) = erased {
                d["erased_groups"] = e;
            }
            serde_json::to_string(&d).unwrap()
        };
        let complete = json!([entry(&ERASED_GROUP_DECIDERS)]);
        // a contracted line resolved by a complete erasure passes; every gap is refused at its erased_groups
        assert_eq!(d21(DocKind::Contracted, &doc("flagged_all_resolved", true, Some(complete.clone()))), None);
        for (erased, state) in [
            (None, "absent"),
            (Some(json!({})), "not an array"),
            (Some(json!([])), "not erased"),
            (Some(json!([entry(&["exact_reduction"])])), "no complete erasure"),
        ] {
            let got = d21(DocKind::Contracted, &doc("flagged_all_resolved", true, erased)).expect("refused");
            assert!(got.starts_with("/erased_groups") && got.contains(state), "{got}");
        }
        let unclean = d21(DocKind::Contracted, &doc("flagged_all_resolved", false, Some(complete.clone())));
        assert!(unclean.unwrap().starts_with("/coloured_elements_clean"));
        assert!(d21(DocKind::Contracted, &doc("unresolved", true, None)).unwrap().starts_with("/constant_flagged_groups"));
        // a class header the same
        let header = |erased: &Value| {
            format!(
                r#"{{"header": {{"constant_flagged_groups": "flagged_all_resolved", "retained_constant_groups": [{group}], "coloured_elements_clean": true, "erased_groups": {erased}}}}}"#
            )
        };
        assert_eq!(d21(DocKind::ClassRecord, &header(&complete)), None);
        assert!(d21(DocKind::ClassRecord, &header(&json!([]))).unwrap().starts_with("/header/erased_groups"));
        // a raw record: never flagged_all_resolved; unresolved refused and marked for its twin, unless malformed
        assert!(d21(DocKind::Raw, &doc("flagged_all_resolved", true, None)).unwrap().starts_with("/constant_flagged_groups"));
        let marked = |text: &str| d21_interim_refusal(DocKind::Raw, text.as_bytes(), "g1", "u0").map(|r| r.lifted_by_twin);
        assert_eq!(marked(&doc("unresolved", false, None)), Some(true));
        let twice = doc("unresolved", false, None).replacen(r#""graph":"g1""#, r#""graph":"g1","graph":"g1""#, 1);
        assert_eq!(marked(&twice), Some(false));
        // the pairing: the raw unresolved record and its line resolved by the complete erasure
        let stamp = |flagged: &str, clean: bool, erased: Option<Vec<Value>>| DirectStamp {
            option: "A".into(),
            constant: "complete".into(),
            flagged: flagged.into(),
            elements_clean: clean,
            retained: vec![group.clone()],
            insertion_roles: Vec::new(),
            symbols: Value::Null,
            regularization_sha256: sha("5"),
            loop_normalisation: json!({}),
            erased,
        };
        let c12 = json!({"computed": false});
        let raw = stamp("unresolved", false, None);
        let line = stamp("flagged_all_resolved", true, complete.as_array().cloned());
        assert_eq!(pair_mismatch(&raw, Some(&c12), &line, Some(&c12)), None);
        let partial = stamp("flagged_all_resolved", true, Some(vec![entry(&["exact_reduction"])]));
        assert!(pair_mismatch(&raw, Some(&c12), &partial, Some(&c12)).unwrap().contains("not resolved"));
        let clean_raw = stamp("no_flagged_group", true, None);
        assert!(pair_mismatch(&clean_raw, Some(&c12), &line, Some(&c12)).unwrap().contains("raw unresolved record"));
        let mut other = line.clone();
        other.constant = "zero_convergent_root".into();
        assert!(pair_mismatch(&raw, Some(&c12), &other, Some(&c12)).unwrap().contains("constant: raw"));
        assert!(pair_mismatch(&raw, Some(&json!({})), &line, Some(&c12)).unwrap().contains("c12"));
    }

}
