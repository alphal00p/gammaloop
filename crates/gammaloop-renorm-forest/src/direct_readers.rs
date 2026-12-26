//! The direct path's document READERS of the end gate.
//!
//! One chunk's three files, or a class record, read ONCE from the bytes the gate holds (the bytes its receipts
//! hashed). Every document goes through, in this order:
//! 1. (records only) the ONE completion check on those bytes ([`verify_direct_bytes`]): a records file without a
//!    bound `finished` journal line is not done (`DirectRunNotFinished`; `DirectCompletionUnreadable`);
//! 2. the interim flagged-group refusal on its ORIGINAL bytes ([`d21_interim_refusal`], `DirectFlaggedGroup`), before
//!    any admission can fail;
//! 3. the strict journal: a line that is not JSON (`DirectRecordFragment`), a line without an id
//!    (`UnknownRecordFormat`), an id twice (`DirectRecordTwice`);
//! 4. the ONE admission (raw record: [`admit_direct_member`], `DirectRecordNotAdmitted`; contracted line:
//!    [`contracted_line_v1`], `ContractedNotAdmitted`), the typed C12 ([`c12_direct_form`], `DirectWitnessForm`), the
//!    certificate against the class's ghost number ([`certificate_applicable`], `CertificateNotApplicable`), the
//!    pairing of a contracted line with its raw graph ([`pair_mismatch`], `DirectPairMismatch`); of a raw record also
//!    what the engine's exact reduction removed ([`touched_by_exact_reduction`]: `DirectConstantRemoval`,
//!    `DirectRemovalUnreadable`);
//! 5. (chunk sum, class record) the admission of the `/2` class document with the join of the admitted members'
//!    stamps ([`join_direct_stamps`]): the seam [`admit_class_document`] calls DA's ONE admission,
//!    [`admit_direct_class_document`] (a class record through `direct_admission::admit_direct_class_record` inside
//!    it); a refusal is named `DirectClassNotAdmitted`, with DA's own name in its detail.
//!
//! The findings are returned by name; the gate places them (its class and unit). These readers decide no verdict.
//!
//! The twins' lift (`direct_checks`, module documentation): a raw record refused by the flagged-group rule ONLY for
//! its state `unresolved` ([`crate::direct_checks::D21Refused::lifted_by_twin`]) is lifted when its contracted line
//! is admitted resolved by THE rule and its entries cover the RAW record's retained groups ([`line_resolves_raw`],
//! the fill's one coverage); otherwise its `DirectFlaggedGroup` stands, with why.

use std::collections::BTreeMap;
use std::path::Path;

use feynkit_renorm::direct_admission::{
    ClassDocumentMode, DirectOptionLabel, DirectStamp, ERASED_GROUPS_FIELD, FlaggedGroups, RECORD_LOCATION,
    RETAINED_GROUPS_FIELD, ROOT_CHANNEL_KEYS, RetainedContent, admit_direct_class_document, admit_direct_member,
    contracted_line_v1, join_direct_stamps,
};
use feynkit_renorm::mu_ladder::binding::ErasedGroup;
use feynkit_renorm::direct_completion::verify_direct_bytes;
use feynkit_renorm::mu_ladder::binding::OptionCCounters;
use feynkit_renorm::networks::formats::ValueForm;
use serde_json::Value;

use crate::direct_checks::{
    D21Refused, DocKind, c12_direct_form, certificate_applicable, cleaned_count, d21_interim_refusal, pair_mismatch,
    touched_by_exact_reduction,
};

/// The seam's refusal name: a `/2` class document not admitted (or no join to admit it with).
pub const DIRECT_CLASS_NOT_ADMITTED: &str = "DirectClassNotAdmitted";

/// Every name these readers give (the completion names included).
pub const DIRECT_READER_NAMES: [&str; 13] = [
    "DirectRunNotFinished",
    "DirectCompletionUnreadable",
    "DirectFlaggedGroup",
    "DirectRecordFragment",
    "UnknownRecordFormat",
    "DirectRecordTwice",
    "DirectRecordNotAdmitted",
    "ContractedNotAdmitted",
    "DirectWitnessForm",
    "CertificateNotApplicable",
    "DirectPairMismatch",
    "DirectConstantRemoval",
    "DirectRemovalUnreadable",
];

/// One finding of a reader: its name (one of [`DIRECT_READER_NAMES`] or [`DIRECT_CLASS_NOT_ADMITTED`]) and detail.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DirectFinding {
    pub name: &'static str,
    pub detail: String,
}

/// What the direct reader found in one chunk.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DirectChunkFacts {
    pub findings: Vec<DirectFinding>,
    /// The documents whose typed C12 entry was verified (raw records, contracted lines, the chunk sum): the counts of
    /// the verdict's `not_computed` entry.
    pub c12_verified: usize,
    /// The stamps of the chunk's ADMITTED contracted lines (their join is the class record's member join).
    pub stamps: Vec<DirectStamp>,
    /// The counts of the records' bound journal (`finished.direct_constants`, the completion check; `None`: no
    /// completion). The gate's evidence fill compares them with [`DirectChunkFacts::raw_flagged`].
    pub journal_constants: Option<Value>,
    /// The ADMITTED raw records whose constant is `complete`, by their stamp's `constant_flagged_groups`
    /// ([`tally_constant`]: the engine's own counter of the journal's `direct_constants`).
    pub raw_flagged: BTreeMap<String, u64>,
    /// The ADMITTED raw records whose stamp is `unresolved`, by id.
    pub unresolved: Vec<String>,
    /// EVERY removal entry of the admitted raw records, each record once by id (`erased_items`):
    /// `<record id>|<record or element index>|<mass state>|<the entry's text>`.
    pub erased: Vec<String>,
    /// Every such field or item that does not read as the engine's list of `{k, r, terms}` (the fill refuses it).
    pub erased_unread: Vec<String>,
    /// The graphs that the chunk's sum has to count in `c12.cleaned`, each once: those whose ADMITTED raw record the
    /// engine's exact reduction touched ([`touched_by_exact_reduction`]) and those whose ADMITTED contracted line has
    /// erased groups. The class record has to count those of all its chunks.
    pub cleaned: std::collections::BTreeSet<String>,
    /// The non-blank lines of `contracted.jsonl`.
    pub contracted_lines: usize,
    /// The `external_space` values the ADMITTED raw records state (`feynkit_renorm::direct::EXTERNAL_SPACE_FIELD`; a
    /// non-string value as its JSON text); a record stating none counts as `d_dimensional` (the engine states the
    /// space only when it is `four_dimensional`).
    pub external_spaces: std::collections::BTreeSet<String>,
    /// The same of the ADMITTED contracted lines.
    pub line_spaces: std::collections::BTreeSet<String>,
    /// Option C's counters over the ADMITTED raw records of option C ([`tally_option_c`]); `None` when the chunk has
    /// none (every record of option A). The gate's evidence fill writes them on an option-C run.
    pub option_c: Option<OptionCCounters>,
    /// Every admitted option-C raw record whose six fields do not read as the admission checked them (the fill
    /// refuses it; never counted as zero).
    pub option_c_unread: Vec<String>,
    /// Per ADMITTED raw record stamped `unresolved` whose constant is `complete` (one the journal's
    /// `direct_constants` counts), by id, the CONTENT of all its retained groups, the record's own and its elements'
    /// ([`retained_contents`]), or why they do not read. The fill re-derives the coverage of a contracted line's
    /// `erased_groups` from it.
    pub raw_retained: BTreeMap<String, Result<std::collections::BTreeSet<RetainedContent>, String>>,
    /// Per ADMITTED contracted line that carries `erased_groups`, by id, its stamp's flagged status and the
    /// entries as the binding's reader reads them ([`LineErasure`]).
    pub line_erasures: BTreeMap<String, LineErasure>,
    /// The graphs whose raw record's raised engine flags are resolved by their admitted twin ([`resolved_raw_flags`],
    /// set by the gate with the run's frozen side pin); the gate refuses no other raised or missing flag.
    pub raw_flags_resolved: std::collections::BTreeSet<String>,
}

/// A contracted line's `erased_groups` (seam 1): the line's stamp's `constant_flagged_groups` and the entries read
/// by the binding's reader ([`ErasedGroup::read`]), or why they do not read.
#[derive(Debug, Clone, PartialEq)]
pub struct LineErasure {
    /// The line's `constant_flagged_groups`.
    pub flagged: String,
    /// The entries, or why they do not read.
    pub erased: Result<Vec<ErasedGroup>, String>,
}

/// What the direct reader found in a class record.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DirectClassRecordFacts {
    pub findings: Vec<DirectFinding>,
    /// Whether its typed C12 summary was verified.
    pub c12_verified: bool,
    /// The external space of its header ([`stated_space`]); `None`: the document is no JSON.
    pub external_space: Option<String>,
}

/// The mode of a `/2` class document for its admission.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClassDocMode {
    /// A chunk's class sum (`constant: partial`), with the join of the chunk's own contracted lines.
    ChunkSum,
    /// A class record, with the join of the gate's own admitted chunks.
    ClassRecord,
}

/// THE seam of the admission of the `/2` class document (its keys and certificate restrictions decided with the
/// members' join passed by the caller): DA's ONE admission, [`admit_direct_class_document`] (in class-record mode
/// it admits the record through `direct_admission::admit_direct_class_record`). No second admission here.
///
/// # Errors
///
/// DA's refusal, by its own name (`UnresolvedDirectConstant`, `ClassStampMismatch`, `DirectNormalisationRefused`,
/// ...).
pub fn admit_class_document(
    document: &Value,
    mode: ClassDocMode,
    join: &DirectStamp,
    form: ValueForm<'_>,
) -> Result<(), String> {
    let mode = match mode {
        ClassDocMode::ChunkSum => ClassDocumentMode::ChunkSum,
        ClassDocMode::ClassRecord => ClassDocumentMode::ClassRecord,
    };
    admit_direct_class_document(document, mode, join, form)
}

fn finding(name: &'static str, detail: impl Into<String>) -> DirectFinding {
    DirectFinding { name, detail: detail.into() }
}

/// The non-blank lines of a JSON-lines file.
fn lines(bytes: &[u8]) -> impl Iterator<Item = &[u8]> {
    bytes.split(|b| *b == b'\n').filter(|l| !l.iter().all(u8::is_ascii_whitespace))
}

/// Reads one chunk of a DIRECT run (module documentation): `records` (its path and the bytes the receipt hashed),
/// `contracted` and `chunk_sum` (their bytes; `None` when the gate could not read them, which the receipt check
/// names), for a class of ghost number `ghost`.
pub fn read_chunk_documents(
    ghost: u64,
    unit: &str,
    records: (&Path, &[u8]),
    contracted: Option<&[u8]>,
    chunk_sum: Option<&[u8]>,
    form: ValueForm<'_>,
) -> DirectChunkFacts {
    let mut f = DirectChunkFacts::default();
    match verify_direct_bytes(records.0, records.1) {
        Err(e) => f.findings.push(finding(e.name(), format!("records.jsonl: {e}"))),
        Ok(c) => f.journal_constants = Some(c.finished["direct_constants"].clone()),
    }
    // the raw records: (stamp, c12) by graph
    let mut raw: BTreeMap<String, (DirectStamp, Value)> = BTreeMap::new();
    let mut seen = std::collections::BTreeSet::new();
    // the twins' lift: the raw refusals only of the state `unresolved`, decided once the contracted lines are read
    let mut deferred: Vec<(String, D21Refused)> = Vec::new();
    for (i, line) in lines(records.1).enumerate() {
        let Some((id, v)) = journal_line(DocKind::Raw, line, i, unit, &mut seen, &mut f, Some(&mut deferred)) else {
            continue;
        };
        match admit_direct_member(&v, "key_form") {
            Err(e) => f.findings.push(finding("DirectRecordNotAdmitted", format!("raw record {id}: {e}"))),
            Ok(None) => f.findings.push(finding("DirectRecordNotAdmitted", format!("raw record {id}: not a direct record"))),
            Ok(Some(stamp)) => {
                // The content of an unresolved complete record's retained groups
                if stamp.flagged == FlaggedGroups::Unresolved.label() && stamp.constant == feynkit_renorm::direct::COMPLETE {
                    f.raw_retained.insert(id.clone(), retained_contents(&id, &v));
                }
                match c12_direct_form(DocKind::Raw, v.get("c12"), 0) {
                    Ok(()) => f.c12_verified += 1,
                    Err(e) => f.findings.push(finding("DirectWitnessForm", format!("raw record {id}: {e}"))),
                }
                if let Err(e) = certificate_applicable(ghost, &stamp.constant) {
                    f.findings.push(finding("CertificateNotApplicable", format!("raw record {id}: {e}")));
                }
                tally_constant(&mut f.raw_flagged, &stamp);
                if stamp.option == DirectOptionLabel::C.label()
                    && let Err(e) = tally_option_c(&mut f.option_c, &v)
                {
                    f.option_c_unread.push(format!("raw record {id}: {e}"));
                }
                if stamp.flagged == FlaggedGroups::Unresolved.label() {
                    f.unresolved.push(id.clone());
                }
                let unread = f.erased_unread.len();
                erased_items(&id, &v, &mut f.erased, &mut f.erased_unread);
                match touched_by_exact_reduction(&v, &f.erased_unread[unread..]) {
                    Ok(true) => {
                        f.cleaned.insert(id.clone());
                    }
                    Ok(false) => {}
                    Err((name, e)) => f.findings.push(finding(name, format!("raw record {id}: {e}"))),
                }
                f.external_spaces.insert(stated_space(&v));
                raw.insert(id, (stamp, v.get("c12").cloned().unwrap_or(Value::Null)));
            }
        }
    }
    // the contracted lines, each paired with its raw graph
    f.contracted_lines = contracted.map_or(0, |b| lines(b).count());
    let mut seen = std::collections::BTreeSet::new();
    // the twins' lift: the admitted lines resolved by THE rule through their erased groups
    let mut resolved_lines = std::collections::BTreeSet::new();
    for (i, line) in contracted.map(lines).into_iter().flatten().enumerate() {
        let Some((id, v)) = journal_line(DocKind::Contracted, line, i, unit, &mut seen, &mut f, None) else { continue };
        let stamp = match contracted_line_v1(&v) {
            Err(e) => {
                f.findings.push(finding("ContractedNotAdmitted", format!("contracted line {id}: {e}")));
                continue;
            }
            Ok((_, None)) => {
                f.findings.push(finding("ContractedNotAdmitted", format!("contracted line {id}: not a direct line")));
                continue;
            }
            Ok((_, Some(stamp))) => stamp,
        };
        if stamp.erased.is_some() && !stamp.unresolved() {
            resolved_lines.insert(id.clone());
        }
        match c12_direct_form(DocKind::Contracted, v.get("c12"), 0) {
            Ok(()) => f.c12_verified += 1,
            Err(e) => f.findings.push(finding("DirectWitnessForm", format!("contracted line {id}: {e}"))),
        }
        match raw.get(&id) {
            None => f.findings.push(finding("DirectPairMismatch", format!("contracted line {id}: no admitted raw record"))),
            Some((r, r_c12)) => {
                if let Some(d) = pair_mismatch(r, Some(r_c12), &stamp, v.get("c12")) {
                    f.findings.push(finding("DirectPairMismatch", format!("contracted line {id}: {d}")));
                }
            }
        }
        // A line carrying erased_groups, its entries read by the binding's reader (their coverage is the fill's,
        // re-derived from the raw record)
        if let Some(erased) = v.get(ERASED_GROUPS_FIELD) {
            let read = erased.as_array().ok_or_else(|| format!("{ERASED_GROUPS_FIELD} is not an array")).and_then(|list| {
                list.iter()
                    .enumerate()
                    .map(|(j, entry)| ErasedGroup::read(entry, &format!("{ERASED_GROUPS_FIELD}[{j}]")))
                    .collect::<Result<Vec<_>, _>>()
            });
            if erased.as_array().is_some_and(|list| !list.is_empty()) {
                f.cleaned.insert(id.clone());
            }
            f.line_erasures.insert(id.clone(), LineErasure { flagged: stamp.flagged.clone(), erased: read });
        }
        f.line_spaces.insert(stated_space(&v));
        f.stamps.push(stamp);
    }
    // the twins' lift: a raw `unresolved` record is lifted ONLY by its contracted line resolved with a complete erasure
    // covering the RAW record's retained groups; otherwise its refusal stands, with why
    for (id, r) in deferred {
        let lifted = if resolved_lines.contains(&id) {
            match f.line_erasures.get(&id) {
                None => Err("its contracted line carries no erased_groups".to_owned()),
                Some(line) => line_resolves_raw(&id, line, f.raw_retained.get(&id)).map(|_| ()),
            }
        } else {
            Err("no contracted line of it is admitted resolved by a complete erasure".to_owned())
        };
        if let Err(why) = lifted {
            f.findings.push(finding("DirectFlaggedGroup", format!("{} ({why})", r.detail())));
        }
    }
    // the chunk sum, with the join of the chunk's admitted contracted lines
    if let Some(bytes) = chunk_sum {
        if let Some(r) = d21_interim_refusal(DocKind::ChunkSum, bytes, unit, unit) {
            f.findings.push(finding("DirectFlaggedGroup", r.detail()));
        }
        match serde_json::from_slice::<Value>(bytes) {
            Err(e) => f.findings.push(finding(DIRECT_CLASS_NOT_ADMITTED, format!("chunk_sum.json is not JSON: {e}"))),
            Ok(v) => {
                // `cleaned` is held against the graphs that were counted above, in the chunk's own lines
                let typed = cleaned_count(DocKind::ChunkSum, &v, &f.cleaned);
                match typed.and_then(|n| c12_direct_form(DocKind::ChunkSum, v.get("c12"), n)) {
                    Ok(()) => f.c12_verified += 1,
                    Err(e) => f.findings.push(finding("DirectWitnessForm", format!("chunk_sum.json: {e}"))),
                }
                let members = f.stamps.clone();
                class_admission(&v, ClassDocMode::ChunkSum, &members, &mut f.findings, form);
            }
        }
    }
    f
}

/// Reads a class record of a DIRECT run (module documentation); `members`: the stamps of the gate's OWN admitted
/// chunks (their join is the class document's member join); `cleaned`: the graphs those chunks count as cleaned
/// ([`DirectChunkFacts::cleaned`], all chunks of the class together).
pub fn read_class_record_document(
    class: &str,
    bytes: &[u8],
    members: &[DirectStamp],
    cleaned: &std::collections::BTreeSet<String>,
    form: ValueForm<'_>,
) -> DirectClassRecordFacts {
    let mut f = DirectClassRecordFacts::default();
    if let Some(r) = d21_interim_refusal(DocKind::ClassRecord, bytes, class, "-") {
        f.findings.push(finding("DirectFlaggedGroup", r.detail()));
    }
    match serde_json::from_slice::<Value>(bytes) {
        Err(e) => f.findings.push(finding(DIRECT_CLASS_NOT_ADMITTED, format!("class_record.json is not JSON: {e}"))),
        Ok(v) => {
            f.external_space = Some(stated_space(&v["header"]));
            let typed = cleaned_count(DocKind::ClassRecord, &v, cleaned);
            match typed.and_then(|n| c12_direct_form(DocKind::ClassRecord, v.get("c12"), n)) {
                Ok(()) => f.c12_verified = true,
                Err(e) => f.findings.push(finding("DirectWitnessForm", format!("class_record.json: {e}"))),
            }
            class_admission(&v, ClassDocMode::ClassRecord, members, &mut f.findings, form);
        }
    }
    f
}

/// Counts one admitted raw record into the per-category constant counts AS THE ENGINE COUNTS its journal's
/// `finished.direct_constants`: only a record whose constant is `complete`, by its `constant_flagged_groups`
/// (gammaloop-api/src/commands/renormalize.rs:1297-1299, `DirectCounts::count`: `if constant != "complete" { return
/// Ok(()); }`). A ghost-zero `not_requested` record is stamped `no_flagged_group` too and is NOT counted, so the
/// gate's cross-check with the journal compares like with like.
pub fn tally_constant(counts: &mut BTreeMap<String, u64>, stamp: &DirectStamp) {
    if stamp.constant == feynkit_renorm::direct::COMPLETE {
        *counts.entry(stamp.flagged.clone()).or_default() += 1;
    }
}

/// Counts one ADMITTED raw record of option C into option C's counters over the run ([`OptionCCounters`], the
/// direct closing's schema): its `fallbacks` and its eight `root_channels` ([`ROOT_CHANNEL_KEYS`]) are added,
/// its `scalar_order_max`, `root_scalar_order_max`, `master_order_max` and `master_depth_max` taken as maxima
/// (`null`: not measured). The admission checked these fields with their types
/// (`direct_admission::check_option_c_fields`); a field that does not read so is an error, never a zero, and the
/// counters are then left unchanged.
pub fn tally_option_c(counters: &mut Option<OptionCCounters>, record: &Value) -> Result<(), String> {
    let count = |v: &Value, what: &str| v.as_u64().ok_or_else(|| format!("{what} is {v}, not a count"));
    let order = |name: &str| match record.get(name) {
        None => Err(format!("no field {name}")),
        Some(Value::Null) => Ok(None),
        Some(v) => v.as_i64().map(Some).ok_or_else(|| format!("{name} is {v}, not an integer or null")),
    };
    let mut root_channels = BTreeMap::new();
    for key in ROOT_CHANNEL_KEYS {
        root_channels.insert(key.to_owned(), count(&record["root_channels"][key], &format!("root_channels.{key}"))?);
    }
    let one = OptionCCounters {
        fallbacks: count(&record["fallbacks"], "fallbacks")?,
        root_channels,
        scalar_order_max: order("scalar_order_max")?,
        root_scalar_order_max: order("root_scalar_order_max")?,
        master_order_max: order("master_order_max")?,
        master_depth_max: order("master_depth_max")?,
    };
    merge_option_c(counters, &one);
    Ok(())
}

/// Adds `add` into `into` (ONE rule for a record and for a chunk): the counts summed, per channel; the orders and the
/// depth as maxima (`None` below every measured value).
pub fn merge_option_c(into: &mut Option<OptionCCounters>, add: &OptionCCounters) {
    let c = into.get_or_insert_with(OptionCCounters::default);
    c.fallbacks += add.fallbacks;
    for (channel, n) in &add.root_channels {
        *c.root_channels.entry(channel.clone()).or_default() += n;
    }
    c.scalar_order_max = c.scalar_order_max.max(add.scalar_order_max);
    c.root_scalar_order_max = c.root_scalar_order_max.max(add.root_scalar_order_max);
    c.master_order_max = c.master_order_max.max(add.master_order_max);
    c.master_depth_max = c.master_depth_max.max(add.master_depth_max);
}

/// The external space of the raw record, contracted line or header of a class record `v` (a value that is no string as
/// its JSON text): the engine states it only when it is `four_dimensional` and the contraction hands on what it reads,
/// so a record stating none is `d_dimensional`.
pub fn stated_space(v: &Value) -> String {
    match v.get(feynkit_renorm::direct::EXTERNAL_SPACE_FIELD).filter(|s| !s.is_null()) {
        Some(s) => s.as_str().map_or_else(|| s.to_string(), str::to_owned),
        None => feynkit_renorm::direct::D_DIMENSIONAL.to_owned(),
    }
}

/// The CONTENT of every retained group of the raw record `v` of graph `id` (seam 1): its own
/// `retained_constant_groups` (location `record`) and each element's (`element:<i>`), each read by
/// [`RetainedContent::of_group`] (graph, location, `(r, k)`, mass state, sha256 of the terms; the factor is bound
/// through the terms).
///
/// # Errors
///
/// A group that does not read, of another graph, or two groups of one content.
pub fn retained_contents(id: &str, v: &Value) -> Result<std::collections::BTreeSet<RetainedContent>, String> {
    let mut out = std::collections::BTreeSet::new();
    let mut add = |group: &Value, location: String| -> Result<(), String> {
        let (content, _) = RetainedContent::of_group(group, &location).map_err(|e| format!("{id} at {location}: {e}"))?;
        if content.graph != id {
            return Err(format!("{id} at {location}: a retained group of the graph {}", content.graph));
        }
        let name = content.name();
        if !out.insert(content) {
            return Err(format!("{id}: two retained groups of the content {name}"));
        }
        Ok(())
    };
    for group in v[RETAINED_GROUPS_FIELD].as_array().into_iter().flatten() {
        add(group, RECORD_LOCATION.to_owned())?;
    }
    for (i, element) in v["elements"].as_array().into_iter().flatten().enumerate() {
        for group in element[RETAINED_GROUPS_FIELD].as_array().into_iter().flatten() {
            add(group, format!("element:{i}"))?;
        }
    }
    Ok(out)
}

/// THE coverage of a raw `unresolved` complete record by its contracted line's `erased_groups` (seam 1; ONE place
/// for the fill's `direct_fill::reconcile_erasures` and, under the twins' lift, this reader's raw flagged-group
/// refusal): the line's `constant_flagged_groups` is `flagged_all_resolved`, its entries read, every entry a
/// complete two-decider erasure ([`ErasedGroup::complete_erasure`]), no content named twice, and the set of the
/// contents the entries name ([`RetainedContent::of_erased`]) EQUAL to the RAW record's retained groups `retained`,
/// its own and its elements' ([`retained_contents`]; `None`: the raw record is not an unresolved complete record).
/// The run's side-file pin is the fill's (seam 3). `key` names the line in the refusal.
///
/// # Errors
///
/// The first gap, in words.
pub fn line_resolves_raw<'a>(
    key: &str,
    line: &'a LineErasure,
    retained: Option<&Result<std::collections::BTreeSet<RetainedContent>, String>>,
) -> Result<&'a [ErasedGroup], String> {
    if line.flagged != FlaggedGroups::FlaggedAllResolved.label() {
        return Err(format!(
            "the contracted line {key} carries erased_groups beside constant_flagged_groups {}",
            line.flagged
        ));
    }
    let entries = line.erased.as_ref().map_err(|e| format!("the contracted line {key}: {e}"))?;
    let Some(retained) = retained else {
        return Err(format!(
            "the contracted line {key} carries erased_groups, its raw record is not an unresolved complete record"
        ));
    };
    let retained = retained.as_ref().map_err(|e| format!("the raw record {key}: {e}"))?;
    let mut named = std::collections::BTreeSet::new();
    for entry in entries {
        entry.complete_erasure().map_err(|e| format!("the contracted line {key}: {e}"))?;
        let content = RetainedContent::of_erased(entry).map_err(|e| format!("the contracted line {key}: {e}"))?;
        if !named.insert(content) {
            return Err(format!("the contracted line {key} names the erased group {} twice", entry.group));
        }
    }
    if &named != retained {
        let missing: Vec<String> = retained.difference(&named).map(RetainedContent::name).collect();
        let foreign: Vec<String> = named.difference(retained).map(RetainedContent::name).collect();
        return Err(format!(
            "the contracted line {key} does not cover its raw record's retained groups (not erased {missing:?}, \
             not retained {foreign:?})"
        ));
    }
    Ok(entries.as_slice())
}

/// THE per-graph decision on a raw record's RAISED engine check flags (ONE place for the worker's checks,
/// `multiplet::checks_of`, and the `/3` gate, `groups_gate::check_class_with` through
/// [`DirectChunkFacts::raw_flags_resolved`], each on its OWN verified raw record `raw` and contracted line `line` of
/// the graph `id`). The raw record's original bytes stay untouched; its flags are resolved, never cleared, only if ALL
/// hold:
/// - the raw flags are WELL FORMED: `checks` an object, each of the four engine flags
///   ([`crate::groups_gate::RAW_FLAGS`]) present, every value a boolean, and no other flag raised (a malformed or
///   missing flag is never resolved; it stays the gate's refusal);
/// - the raw record is a DIRECT, COMPLETE, `unresolved` record of the graph (its admission, [`admit_direct_member`]);
///   an ordinary direct record and a tagged record are never resolved;
/// - the line is its ADMITTED RESOLVED TWIN: of the graph, admitted ([`contracted_line_v1`]) with `erased_groups` and
///   resolved by them, paired with the raw record ([`pair_mismatch`]), and its entries cover EXACTLY the raw record's
///   retained groups, its own and ALL its elements' ([`line_resolves_raw`]: each a complete two-decider erasure);
/// - every entry names the run's pinned side file `side_pin` (the frozen `second_verdicts_sha256`; none pinned:
///   nothing is resolved);
/// - the line's `checks`: the four engine flags present and `false`, and no other flag raised (the engine's rule on
///   the erased keys, `erasure.rs`).
///
/// # Errors
///
/// The first condition that fails, in words.
pub fn twin_resolves_raw_flags(id: &str, raw: &Value, line: &Value, side_pin: Option<&str>) -> Result<(), String> {
    use crate::groups_gate::RAW_FLAGS;
    let checks = raw["checks"].as_object().ok_or_else(|| format!("the raw record {id} has no checks object"))?;
    if let Some(f) = RAW_FLAGS.iter().find(|f| checks.get(**f).and_then(Value::as_bool).is_none()) {
        return Err(format!("the raw record {id}: its flag {f} is missing or not a boolean"));
    }
    if let Some((k, v)) = checks.iter().find(|(k, v)| v.as_bool() != Some(false) && !RAW_FLAGS.contains(&k.as_str())) {
        return Err(format!("the raw record {id}: the flag {k} is {v} (not one of the engine's four)"));
    }
    if raw["id"].as_str() != Some(id) || line["id"].as_str() != Some(id) {
        return Err(format!("the raw record {} and the contracted line {} are not both of {id}", raw["id"], line["id"]));
    }
    let raw_stamp = match admit_direct_member(raw, "key_form") {
        Ok(Some(stamp)) => stamp,
        Ok(None) => return Err(format!("the raw record {id} is not a direct record")),
        Err(e) => return Err(format!("the raw record {id}: {e}")),
    };
    if raw_stamp.flagged != FlaggedGroups::Unresolved.label() || raw_stamp.constant != feynkit_renorm::direct::COMPLETE {
        return Err(format!(
            "the raw record {id} is {} {}, not a complete unresolved record",
            raw_stamp.constant, raw_stamp.flagged
        ));
    }
    let line_stamp = match contracted_line_v1(line) {
        Ok((_, Some(stamp))) => stamp,
        Ok((_, None)) => return Err(format!("the contracted line {id} is not a direct line")),
        Err(e) => return Err(format!("the contracted line {id}: {e}")),
    };
    if line_stamp.erased.is_none() || line_stamp.unresolved() {
        return Err(format!("the contracted line {id} is not resolved by a complete erasure"));
    }
    if let Some(d) = pair_mismatch(&raw_stamp, raw.get("c12"), &line_stamp, line.get("c12")) {
        return Err(format!("the contracted line {id} does not pair with its raw record: {d}"));
    }
    let erased = line[ERASED_GROUPS_FIELD]
        .as_array()
        .ok_or_else(|| format!("{ERASED_GROUPS_FIELD} is not an array"))
        .and_then(|list| {
            list.iter()
                .enumerate()
                .map(|(j, entry)| ErasedGroup::read(entry, &format!("{ERASED_GROUPS_FIELD}[{j}]")))
                .collect::<Result<Vec<_>, _>>()
        });
    let erasure = LineErasure { flagged: line_stamp.flagged.clone(), erased };
    let entries = line_resolves_raw(id, &erasure, Some(&retained_contents(id, raw)))?;
    let pin = side_pin.ok_or_else(|| format!("the contracted line {id}: the run pins no side file"))?;
    if let Some(e) = entries.iter().find(|e| e.identity.as_ref().map(|i| i.side_file_sha256.as_str()) != Some(pin)) {
        return Err(format!("the contracted line {id}: the erased group {} is not of the pinned side file {pin}", e.group));
    }
    let line_checks =
        line["checks"].as_object().ok_or_else(|| format!("the contracted line {id} has no checks object"))?;
    if let Some(f) = RAW_FLAGS.iter().find(|f| line_checks.get(**f).and_then(Value::as_bool) != Some(false)) {
        return Err(format!("the contracted line {id}: its flag {f} is {:?} after the erasure", line_checks.get(*f)));
    }
    if let Some((k, v)) = line_checks.iter().find(|(_, v)| v.as_bool() != Some(false)) {
        return Err(format!("the contracted line {id}: the flag {k} is {v} after the erasure"));
    }
    Ok(())
}

/// The graphs of a direct chunk whose raw record's RAISED engine flags are resolved by their twin: THE per-graph
/// decision [`twin_resolves_raw_flags`] on each raw record of `records` with the contracted line of the same id in
/// `contracted`, both the bytes the caller verified (the worker's named files, the gate's receipt-hashed files). A
/// graph whose id is not exactly once in each file is never resolved (the duplicate checks stay the callers'); a line
/// that is not JSON resolves nothing.
pub fn resolved_raw_flags(
    records: &[u8],
    contracted: Option<&[u8]>,
    side_pin: Option<&str>,
) -> std::collections::BTreeSet<String> {
    let parse = |b: &[u8]| -> Vec<Value> { lines(b).filter_map(|l| serde_json::from_slice::<Value>(l).ok()).collect() };
    let count = |vs: &[Value]| {
        let mut n: BTreeMap<String, usize> = BTreeMap::new();
        for id in vs.iter().filter_map(|v| v["id"].as_str()) {
            *n.entry(id.to_owned()).or_default() += 1;
        }
        n
    };
    let raw = parse(records);
    let con = contracted.map(parse).unwrap_or_default();
    let (n_raw, n_con) = (count(&raw), count(&con));
    let twins: BTreeMap<&str, &Value> = con.iter().filter_map(|v| v["id"].as_str().map(|id| (id, v))).collect();
    raw.iter()
        .filter_map(|v| {
            let id = v["id"].as_str()?;
            if n_raw.get(id) != Some(&1) || n_con.get(id) != Some(&1) {
                return None;
            }
            twin_resolves_raw_flags(id, v, twins.get(id)?, side_pin).is_ok().then(|| id.to_owned())
        })
        .collect()
}

/// The removal arrays of a raw record and their mass states (renormalize.rs, the record writer: the record's
/// `removed_by_exact_reduction`, and each element's two fields, one per mass state).
const REMOVAL_FIELDS: [(&str, &str); 2] = [
    ("removed_by_exact_reduction", "after_mass_identification"),
    ("removed_by_exact_reduction_before_mass_identification", "before_mass_identification"),
];

/// EVERY removal entry of a raw record. The unit is one element of a removal ARRAY: the record's
/// `removed_by_exact_reduction`, and each element's `removed_by_exact_reduction` and
/// `removed_by_exact_reduction_before_mass_identification` (both mass states count separately). Each entry goes to
/// `erased` as `<record id>|<record or element index>|<mass state>|<the entry's text>`, at any `(r, k)`. A
/// `removed_by_exact_reduction*` field that is not one of these, or not an array, goes to `unread`. So does an
/// entry without integer `r` and `k`. What cannot be read is never counted as no removal.
fn erased_items(id: &str, v: &Value, erased: &mut Vec<String>, unread: &mut Vec<String>) {
    let mut scan = |at: String, o: &serde_json::Map<String, Value>| {
        for (field, items) in o.iter().filter(|(k, _)| k.starts_with("removed_by_exact_reduction")) {
            let Some((_, state)) = REMOVAL_FIELDS.iter().find(|(f, _)| *f == field.as_str()) else {
                unread.push(format!("{id}|{at}: the field {field} is not an engine removal array"));
                continue;
            };
            match items {
                Value::Null => {}
                Value::Array(list) => {
                    for (j, item) in list.iter().enumerate() {
                        if item["r"].as_u64().is_some() && item["k"].as_u64().is_some() {
                            erased.push(format!("{id}|{at}|{state}|{item}"));
                        } else {
                            unread.push(format!("{id}|{at}|{state}: entry {j} has no integer r and k"));
                        }
                    }
                }
                _ => unread.push(format!("{id}|{at}|{state}: {field} is not an array")),
            }
        }
    };
    if let Some(o) = v.as_object() {
        scan("record".to_owned(), o);
    }
    for (i, e) in v["elements"].as_array().into_iter().flatten().enumerate() {
        if let Some(o) = e.as_object() {
            scan(i.to_string(), o);
        }
    }
}

/// The admission of a `/2` class document with the join of `members` (an empty or unjoinable member list is refused
/// by name).
fn class_admission(
    doc: &Value,
    mode: ClassDocMode,
    members: &[DirectStamp],
    findings: &mut Vec<DirectFinding>,
    form: ValueForm<'_>,
) {
    let what = match mode {
        ClassDocMode::ChunkSum => "chunk_sum.json",
        ClassDocMode::ClassRecord => "class_record.json",
    };
    if members.is_empty() {
        findings.push(finding(DIRECT_CLASS_NOT_ADMITTED, format!("{what}: no admitted member to join")));
        return;
    }
    match join_direct_stamps(members) {
        Err(e) => findings.push(finding(DIRECT_CLASS_NOT_ADMITTED, format!("{what}: the members do not join: {e}"))),
        Ok(join) => {
            if let Err(e) = admit_class_document(doc, mode, &join, form) {
                findings.push(finding(DIRECT_CLASS_NOT_ADMITTED, format!("{what}: {e}")));
            }
        }
    }
}

/// One line of a direct journal (raw records or contracted lines): the refusal on its ORIGINAL bytes FIRST, then the
/// strict journal (a fragment, no id, an id twice). `Some((id, value))` when the line goes on to admission. The
/// twins' lift: a raw refusal marked [`D21Refused::lifted_by_twin`] goes to `deferred` (the caller decides it with
/// the contracted line), every other refusal is a finding.
fn journal_line(
    kind: DocKind,
    line: &[u8],
    i: usize,
    unit: &str,
    seen: &mut std::collections::BTreeSet<String>,
    f: &mut DirectChunkFacts,
    deferred: Option<&mut Vec<(String, D21Refused)>>,
) -> Option<(String, Value)> {
    let file = if kind == DocKind::Raw { "records.jsonl" } else { "contracted.jsonl" };
    let v: Value = match serde_json::from_slice(line) {
        Ok(v) => v,
        Err(e) => {
            f.findings.push(finding("DirectRecordFragment", format!("{file} line {}: not one JSON document: {e}", i + 1)));
            return None;
        }
    };
    let Some(id) = v.get("id").and_then(Value::as_str).filter(|s| !s.is_empty()).map(str::to_owned) else {
        f.findings.push(finding("UnknownRecordFormat", format!("{file} line {}: a line without an id", i + 1)));
        return None;
    };
    if let Some(r) = d21_interim_refusal(kind, line, &id, unit) {
        match deferred {
            Some(deferred) if r.lifted_by_twin => deferred.push((id.clone(), r)),
            _ => f.findings.push(finding("DirectFlaggedGroup", r.detail())),
        }
    }
    if !seen.insert(id.clone()) {
        f.findings.push(finding("DirectRecordTwice", format!("{file}: {} {id} twice", kind.label())));
        return None;
    }
    Some((id, v))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn names(f: &[DirectFinding]) -> Vec<&'static str> {
        f.iter().map(|x| x.name).collect()
    }

    /// The strict journal and the completion check on a records file without a journal (a legacy direct file).
    #[test]
    fn a_direct_journal_is_read_strictly_and_its_completion_first() {
        let d = tempfile::tempdir().unwrap();
        let records = d.path().join("records.jsonl");
        let text = "{\"id\": \"g1\"}\nnot json\n{\"x\": 1}\n{\"id\": \"g1\"}\n";
        std::fs::write(&records, text).unwrap();
        let f = read_chunk_documents(0, "u0", (&records, text.as_bytes()), None, None, ValueForm::Plain);
        let n = names(&f.findings);
        assert_eq!(n[0], "DirectRunNotFinished", "{n:?}");
        for name in ["DirectRecordFragment", "UnknownRecordFormat", "DirectRecordTwice", "DirectFlaggedGroup", "DirectRecordNotAdmitted"] {
            assert!(n.contains(&name), "{name} not in {n:?}");
        }
        assert_eq!(f.c12_verified, 0);
        // the class record of no admitted member, and the seam
        let c = read_class_record_document("c", b"{}", &[], &Default::default(), ValueForm::Plain);
        assert!(names(&c.findings).contains(&DIRECT_CLASS_NOT_ADMITTED));
        assert!(names(&c.findings).contains(&"DirectFlaggedGroup"));
        assert!(names(&c.findings).contains(&"DirectWitnessForm"));
    }

    /// One erased group per element of a removal ARRAY (the record's `removed_by_exact_reduction`, each element's
    /// two, both mass states separately), named `<record id>|<record or element index>|<mass state>|<the entry's
    /// text>`, at any `(r, k)`. An empty or null array adds nothing; what does not read is named apart, never
    /// counted as no removal.
    #[test]
    fn every_removal_entry_counts_as_one_erased_group() {
        let entry = |k: u64, r: u64| serde_json::json!({"k": k, "r": r, "terms": ["t"]});
        let record = serde_json::json!({
            "id": "g1",
            "removed_by_exact_reduction": [entry(1, 0)],
            "elements": [
                {"removed_by_exact_reduction": [entry(0, 0), entry(2, 1)],
                 "removed_by_exact_reduction_before_mass_identification": [entry(0, 0)]},
                {"removed_by_exact_reduction": [], "removed_by_exact_reduction_before_mass_identification": null},
            ],
        });
        let (mut erased, mut unread) = (Vec::new(), Vec::new());
        erased_items("g1", &record, &mut erased, &mut unread);
        assert!(unread.is_empty(), "{unread:?}");
        assert_eq!(
            erased,
            vec![
                format!("g1|record|after_mass_identification|{}", entry(1, 0)),
                format!("g1|0|after_mass_identification|{}", entry(0, 0)),
                format!("g1|0|after_mass_identification|{}", entry(2, 1)),
                format!("g1|0|before_mass_identification|{}", entry(0, 0)),
            ]
        );
        // what does not read: a field that is not an array, an entry without integer r and k, an unknown field
        let bad = serde_json::json!({
            "removed_by_exact_reduction": {"k": 0},
            "elements": [{"removed_by_exact_reduction": [{"k": "0", "r": 0}], "removed_by_exact_reduction_x": []}],
        });
        let (mut erased, mut unread) = (Vec::new(), Vec::new());
        erased_items("g2", &bad, &mut erased, &mut unread);
        assert!(erased.is_empty(), "{erased:?}");
        assert_eq!(unread.len(), 3, "{unread:?}");
    }

    /// The pair in `tests/fixtures/erased_twin`: the engine's record of a graph with a planted numerator, whose six
    /// retained groups are zero, and the line that the contraction wrote for it with the second decider's side file. THE decision resolves the raw record's raised flags; each
    /// negative is refused by its reason.
    const TWIN_ID: &str = "B_gh_B_E_Ebar-916b30fbf2e31d6b";
    const TWIN_RAW: &str = include_str!("../../zside/tests/vectors/record_zero.json");
    const TWIN_LINE: &str = include_str!("../tests/fixtures/erased_twin/contracted.jsonl");
    /// The sha256 of the side file, the pin of every erased entry of the line.
    const TWIN_PIN: &str = "6839a08a3d930aa211b55a3e14aca83891c6439fd1b6298fe7e34dfd4df7e231";

    fn twin() -> (Value, Value) {
        (serde_json::from_str(TWIN_RAW.trim()).unwrap(), serde_json::from_str(TWIN_LINE.trim()).unwrap())
    }

    fn jsonl(v: &Value) -> Vec<u8> {
        (serde_json::to_string(v).unwrap() + "\n").into_bytes()
    }

    /// `c12.cleaned` of a chunk sum and of a class record is held against the graphs that the gate counts in the raw
    /// records and the contracted lines. On two pairs: a graph of gh_G_src_G, to which the two fields of a record with
    /// a removal are added in the engine's form (6 terms removed at `k = 1`), and the erased twin, whose record has an `exact_reduction` block AND whose line has erased groups.
    #[test]
    fn a_sum_counts_the_graphs_that_the_exact_reduction_touched_or_that_have_erased_groups() {
        use serde_json::json;
        let read = |text: &str| -> Value { serde_json::from_str(text.trim()).unwrap() };
        let plain = (
            read(include_str!("../tests/fixtures/raw_direct_gh_G_src_G.jsonl")),
            read(include_str!("../tests/fixtures/contracted_direct_gh_G_src_G.jsonl")),
        );
        let six = json!([{"k": 1, "r": 0, "terms": 6}]);
        let block = json!({"groups_tested": 2, "refused": [], "rule": "C1 on values (hook A, ...)", "seconds": 0.015});
        let with = |mut v: Value, fields: &[(&str, &Value)]| {
            fields.iter().for_each(|(k, x)| v[*k] = (*x).clone());
            v
        };
        let both = |removed: &Value, block: &Value| {
            let fields = [("removed_by_exact_reduction", removed), ("exact_reduction", block)];
            (with(plain.0.clone(), &fields), with(plain.1.clone(), &fields))
        };
        let removed = both(&six, &block);
        let erased = twin();
        assert_eq!((&erased.0["removed_by_exact_reduction"], erased.0["exact_reduction"].is_object()), (&json!([]), true));
        // the same twin with nothing about an exact reduction in its record: erased groups alone
        let null = Value::Null;
        let alone = (with(erased.0.clone(), &[("removed_by_exact_reduction", &null), ("exact_reduction", &null)]), erased.1.clone());
        let names_of = |f: &[DirectFinding]| -> Vec<&'static str> {
            let mine = ["DirectWitnessForm", "DirectConstantRemoval", "DirectRemovalUnreadable", "DirectRecordNotAdmitted", "ContractedNotAdmitted"];
            names(f).into_iter().filter(|n| mine.contains(n)).collect()
        };
        let header = |pairs: &[&(Value, Value)]| {
            let groups: Vec<Value> = pairs.iter().flat_map(|p| p.1[ERASED_GROUPS_FIELD].as_array().cloned().unwrap_or_default()).collect();
            if groups.is_empty() { json!({}) } else { json!({ERASED_GROUPS_FIELD: groups}) }
        };
        let sum = |pairs: &[&(Value, Value)], cleaned: u64| {
            json!({"header": header(pairs), "c12": {"cleaned": cleaned, "unclean": 0, "summary": {"clean": false, "failing": [],
                "graphs": pairs.len(), "not_computed": "direct_scheme", "ordinary_children_examined": 0, "vacuous": 0,
                "with_witness": 0}}})
        };
        let chunk = |pairs: &[&(Value, Value)], cleaned: u64| {
            let file = |one: fn(&(Value, Value)) -> &Value| pairs.iter().flat_map(|p| jsonl(one(p))).collect::<Vec<u8>>();
            let (raw, con) = (file(|p| &p.0), file(|p| &p.1));
            let sum = sum(pairs, cleaned).to_string();
            read_chunk_documents(1, "u", (Path::new("no journal"), &raw), Some(&con), Some(sum.as_bytes()), ValueForm::Plain)
        };
        for (what, pairs, want) in [
            ("nothing", vec![&plain], 0),
            ("6 terms removed at a pole", vec![&removed], 1),
            ("a block and erased groups, once", vec![&erased], 1),
            ("erased groups alone", vec![&alone], 1),
            ("two graphs", vec![&removed, &erased], 2),
        ] {
            let right = chunk(&pairs, want);
            assert_eq!((names_of(&right.findings), right.cleaned.len() as u64), (vec![], want), "{what}: {:?}", right.findings);
            for wrong in [want + 1, want.wrapping_sub(1)].into_iter().filter(|n| *n <= 3) {
                assert_eq!(names_of(&chunk(&pairs, wrong).findings), ["DirectWitnessForm"], "{what}: {wrong} for {want}");
            }
        }
        // a class record: the graphs of all its chunks; what one chunk alone counts is not enough
        let (a, b) = (chunk(&[&removed], 1), chunk(&[&erased], 1));
        let all: std::collections::BTreeSet<String> = a.cleaned.union(&b.cleaned).cloned().collect();
        let class = |n: u64, cleaned: &std::collections::BTreeSet<String>| {
            let bytes = sum(&[&removed, &erased], n).to_string();
            names_of(&read_class_record_document("c", bytes.as_bytes(), &[], cleaned, ValueForm::Plain).findings)
        };
        assert_eq!(class(2, &all), Vec::<&str>::new());
        for (n, cleaned) in [(1, &all), (3, &all), (2, &a.cleaned), (2, &b.cleaned), (0, &all)] {
            assert_eq!(class(n, cleaned), ["DirectWitnessForm"], "{n} for {cleaned:?}");
        }
        // refused by their own names: a removal from the constant, and what does not read
        for (removed, block, name) in [
            (json!([{"k": 0, "r": 0, "terms": 6}]), block.clone(), "DirectConstantRemoval"),
            (json!({"k": 1, "r": 0, "terms": 6}), block.clone(), "DirectRemovalUnreadable"),
            (json!([{"r": 0, "terms": 6}]), block.clone(), "DirectRemovalUnreadable"),
            (json!([{"k": "1", "r": 0, "terms": 6}]), block.clone(), "DirectRemovalUnreadable"),
            (json!(6), block.clone(), "DirectRemovalUnreadable"),
            (six.clone(), json!("C1 on values"), "DirectRemovalUnreadable"),
            (six.clone(), json!({}), "DirectRemovalUnreadable"),
        ] {
            let found = names_of(&chunk(&[&both(&removed, &block)], 1).findings);
            assert!(found.contains(&name), "{removed} {block}: {found:?}");
        }
    }

    #[test]
    fn the_erased_twin_resolves_its_raw_records_raised_flags() {
        let (raw, line) = twin();
        // the raw record raises two engine flags, its line none
        assert_eq!(raw["checks"], serde_json::json!({"auxiliary_mass": true, "float": false, "logarithm": true,
            "master_constant": false}));
        assert_eq!(line["checks"], serde_json::json!({"auxiliary_mass": false, "float": false, "logarithm": false,
            "master_constant": false}));
        assert_eq!(line[ERASED_GROUPS_FIELD].as_array().map(Vec::len), Some(6));
        twin_resolves_raw_flags(TWIN_ID, &raw, &line, Some(TWIN_PIN)).unwrap();
        let set = resolved_raw_flags(TWIN_RAW.as_bytes(), Some(TWIN_LINE.as_bytes()), Some(TWIN_PIN));
        assert_eq!(set.into_iter().collect::<Vec<_>>(), vec![TWIN_ID.to_owned()]);
    }

    /// The four negatives of the order (a missing before-identification entry, a dirty contracted flag, an absent raw
    /// flag, a wrong side pin), and the other refusals THE decision keeps: no pin, a malformed or an unrelated raw
    /// flag, an ordinary direct record, a record that is not direct, a graph twice, a line of another graph.
    #[test]
    fn each_negative_of_the_twin_is_refused_by_its_reason() {
        let (raw, line) = twin();
        let refused = |raw: &Value, line: &Value, pin: Option<&str>, why: &str| {
            let e = twin_resolves_raw_flags(TWIN_ID, raw, line, pin).expect_err(why);
            let set = resolved_raw_flags(&jsonl(raw), Some(&jsonl(line)), pin);
            assert!(set.is_empty(), "{why}: resolved {set:?}");
            e
        };
        // (1) a missing before-identification entry
        let mut l = line.clone();
        let list = l[ERASED_GROUPS_FIELD].as_array_mut().unwrap();
        let at = list.iter().position(|e| e["group"].as_str().is_some_and(|g| g.contains("/before_mass_identification/")));
        list.remove(at.expect("a before-identification entry"));
        let e = refused(&raw, &l, Some(TWIN_PIN), "a missing before-identification entry");
        assert!(e.contains(TWIN_ID), "{e}");
        // (2) a dirty contracted flag
        let mut l = line.clone();
        l["checks"]["logarithm"] = serde_json::json!(true);
        let e = refused(&raw, &l, Some(TWIN_PIN), "a dirty contracted flag");
        assert!(e.contains("logarithm"), "{e}");
        // (3) an absent raw flag
        let mut r = raw.clone();
        r["checks"].as_object_mut().unwrap().remove("float");
        let e = refused(&r, &line, Some(TWIN_PIN), "an absent raw flag");
        assert!(e.contains("its flag float is missing or not a boolean"), "{e}");
        // (4) a wrong side pin
        let other = "0".repeat(64);
        let e = refused(&raw, &line, Some(&other), "a wrong side pin");
        assert!(e.contains("is not of the pinned side file"), "{e}");
        // no pin
        let e = refused(&raw, &line, None, "no pin");
        assert!(e.contains("the run pins no side file"), "{e}");
        // a malformed raw flag
        let mut r = raw.clone();
        r["checks"]["logarithm"] = serde_json::json!("yes");
        let e = refused(&r, &line, Some(TWIN_PIN), "a malformed raw flag");
        assert!(e.contains("its flag logarithm is missing or not a boolean"), "{e}");
        // an unrelated raw flag raised
        let mut r = raw.clone();
        r["checks"]["another"] = serde_json::json!(true);
        let e = refused(&r, &line, Some(TWIN_PIN), "an unrelated raw flag");
        assert!(e.contains("not one of the engine's four"), "{e}");
        // an ordinary direct record (no flagged group) and a record that is not direct
        let mut r = raw.clone();
        r["constant_flagged_groups"] = serde_json::json!("no_flagged_group");
        refused(&r, &line, Some(TWIN_PIN), "an ordinary direct record");
        let mut r = raw.clone();
        r.as_object_mut().unwrap().remove("key_form");
        refused(&r, &line, Some(TWIN_PIN), "a record that is not direct");
        // a line of another graph
        let mut l = line.clone();
        l["id"] = serde_json::json!("B_gh_B_E_Ebar-0000000000000000");
        refused(&raw, &l, Some(TWIN_PIN), "a line of another graph");
        // a graph twice in the records: nothing is resolved
        let twice = [TWIN_RAW.as_bytes(), TWIN_RAW.as_bytes()].concat();
        assert!(resolved_raw_flags(&twice, Some(TWIN_LINE.as_bytes()), Some(TWIN_PIN)).is_empty());
        // no contracted file: nothing is resolved
        assert!(resolved_raw_flags(TWIN_RAW.as_bytes(), None, Some(TWIN_PIN)).is_empty());
    }
}
