//! THE READER of the result file `feynkit-renorm-d18-result/3` (the acceptance row and the pin). The form `/3` is the
//! form `/2` WITHOUT the member `identity.producer.binary_sha256` (the member could name any binary of the sums file);
//! `sums_sha256` stays; no other member, type, place or order changes. The file's page, whose digest is bound here,
//! gives the agreed entries and the scheme stamp; a change to the `/3` form needs a new acceptance.
//!
//! **LIMIT (stated wherever (A) is cited):** a result admitted this way is PINNED BY ACCEPTANCE, NOT RE-DECIDED IN
//! INDEPENDENT FIELDS. Its values rest on the check of the result and on M13-ng.
//!
//! THE CHECKS, in this order (the first refusal that applies fires; each by its stable name, [`ResultRefusalName`]):
//! 1. the BYTES are `index_model::canonical_json_bytes(doc)` and ONE newline (this check is what refuses a
//!    DUPLICATED member, at any depth: `serde_json` keeps the last value of a repeated key, so the canonical
//!    serialisation has the member once and differs from the bytes);
//! 2. the FORMAT is exactly [`FORMAT`] (every other string, `/1` and `/2` included, and a document without it: a
//!    self-described envelope among them);
//! 3. the MEMBERS: every member of the page a TYPED field (an unknown member, a missing one, a value of another type
//!    refused), `bases_sha256` with exactly its three keys, both `build_commit`s 40 lower-case hex;
//! 4. the VALUE RULES: the limit's text; `fit_verification` (stated: `fits` and `verified` integers, `verified = fits`,
//!    `unverified = 0`; not stated: all three null and the producer's commit on [`FITS_UNSTATED_PRODUCERS`]); the lower
//!    store null at order 1, a digest at order 2 or more;
//! 5. the SCHEME in {tagged, direct}, the one its stamp names;
//! 6. the ENTRIES: the list derived for `(l, T, scheme)` ([`agreed_entries`]), by name and in its order;
//! 7. the ROWS: every agreed `(entry, key)` in exactly one of `slots` and `zero_slots`, none outside the agreed keys,
//!    each list by the `entries` order and then by `key = [r, e]` ascending (r first, as integers), a slot's sha256 64
//!    lower-case hex;
//! 8. ACCEPTANCE: the file's sha256 against [`ADMITTED_RESULTS`], EMPTY, so a file whose structure passes is refused
//!    `NotAccepted`.
//!
//! LIMIT, NOT BUILT (named for the first-admission head; the `const` is empty, so nothing is admitted meanwhile): the
//! STORE checks of the page, the slot digest against the string stored in the store bound by `identity.store_sha256`
//! and the zero slots' stored strings; a binding of `sums_sha256` beyond its type(the page's rule, the producer's
//! binary named in the sums file, is the writer's check: `ProducerUnbound`); reading the store at all. `writer` stays
//! EVIDENCE: typed (check 3), its commit on no list. The derived keys are compared SORTED ascending by `(r, e)`
//! (`order_entries` gives `deltaS<l>`'s keys as `(0,-1), (0,-2), ...`).
//!
//! There is no admission by self-described JSON (`ng_envelope` is a RECORD only): [`admit_result`] is the only
//! admission path of an `N_g` result. The check of the LOWER slots (a result of order `l >= 2` binds the entries below
//! `l` only by `x_l.lower_store_sha256`) is a design text; nothing here checks them.

use std::collections::BTreeSet;
use std::fmt;

use serde_json::{Map, Value};

use crate::certificate::sha256_hex;
use crate::store::LaurentKey;

/// The format (`format`): the form `/3` (`/2` without `binary_sha256`).
pub const FORMAT: &str = "feynkit-renorm-d18-result/3";

/// The limit (`limit`), exact: another text needs a new format.
pub const LIMIT: &str = "pinned by acceptance, not re-decided in independent fields (D-18 (A), coordinator 2026-12-09T22:10Z point 3)";

/// The value form of a tagged result (`networks::formats::VALUE_FORM`).
pub const TAGGED_STAMP: &str = "bmhv_blocks/2";

/// The value form of a direct result (`direct_closing::has_direct_stamp`): the direct key form, defined once
/// ([`crate::direct::DIRECT_KEY_FORM`]).
pub use crate::direct::DIRECT_KEY_FORM as DIRECT_STAMP;

/// The producers' build commits whose records state no `fit_verification` (`stated = false` is accepted only for
/// them): today exactly the producer of the order-1 store.
pub const FITS_UNSTATED_PRODUCERS: &[&str] = &["19a90584279f403f2e2c32b08c1d402a84312fcf"];

/// The sha256 of every ADMITTED result file (of its bytes). EMPTY: no result is admitted by this program. A digest is
/// added only with its acceptance row, as a new result head with its own sample (the first-admission head, which also
/// makes the store checks).
pub const ADMITTED_RESULTS: &[&str] = &[];

/// The members of the file, of its identity and of their objects, in byte order.
const TOP: &[&str] = &[
    "entries",
    "format",
    "identity",
    "limit",
    "slots",
    "writer",
    "zero_slots",
];
const IDENTITY: &[&str] = &[
    "fit_verification",
    "model",
    "order",
    "producer",
    "scheme",
    "scheme_stamp",
    "step_record_sha256",
    "store_sha256",
    "target",
    "x_l",
];
const FIT_VERIFICATION: &[&str] = &["fits", "stated", "unverified", "verified"];
const MODEL: &[&str] = &["file_sha256", "name"];
const PRODUCER: &[&str] = &["build_commit", "sums_sha256", "tool"];
const X_L: &[&str] = &[
    "bases_sha256",
    "binding_kind",
    "component_model_sha256",
    "lower_store_sha256",
    "plan_sha256",
    "sha256",
];
const BASES: &[&str] = &["breaking", "counterterm", "singular"];
const WRITER: &[&str] = &["build_commit", "tool"];
const SLOT: &[&str] = &["entry", "key", "sha256"];
const ZERO_SLOT: &[&str] = &["entry", "key"];

/// The scheme of a result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Scheme {
    /// The tagged method (`bmhv_blocks/2`).
    Tagged,
    /// The direct method (`bmhv_direct/1`).
    Direct,
}

impl Scheme {
    /// The file's word.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Scheme::Tagged => "tagged",
            Scheme::Direct => "direct",
        }
    }

    /// The scheme a stamp names, or none.
    #[must_use]
    pub fn of_stamp(stamp: &str) -> Option<Self> {
        match stamp {
            TAGGED_STAMP => Some(Scheme::Tagged),
            DIRECT_STAMP => Some(Scheme::Direct),
            _ => None,
        }
    }
}

/// The refusals of the reader, each by its stable name (the first word of the message), grouped by the check that
/// raises it (module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResultRefusalName {
    /// Check 1: not JSON.
    NotJson,
    /// Check 1: not the canonical serialisation (`index_model::canonical_json_bytes` and one newline); a duplicated
    /// member is refused by this name.
    NotCanonical,
    /// Check 2: not a document of [`FORMAT`] (another format, `/1` and `/2` included; none, a self-described envelope
    /// included).
    NotAResultFile,
    /// Check 3: a member that the format does not have.
    UnknownMember,
    /// Check 3: a member of the format that is absent.
    MissingMember,
    /// Check 3: a member's value of another type (a digest not 64 lower-case hex, a commit not 40, a key not two
    /// integers with `r >= 0` included).
    WrongType,
    /// Check 4: the limit is not [`LIMIT`].
    LimitMismatch,
    /// Check 4: `fit_verification` stated with `unverified != 0`, `verified != fits`, or a count null.
    UnverifiedFits,
    /// Check 4: `fit_verification` not stated with a count not null, or for a producer not on
    /// [`FITS_UNSTATED_PRODUCERS`].
    FitsNotStated,
    /// Check 4: the lower store's digest stated at order 1, or null at order 2 or more.
    LowerStore,
    /// Check 5: a stamp that is neither value form, or a scheme that is neither word.
    SchemeUnknown,
    /// Check 5: the method is not the one its stamp names.
    SchemeMismatch,
    /// Check 6: an order outside `1..=target` (no derived list).
    OrderOutOfRange,
    /// Checks 6 and 7: an entry, or a row's `(entry, key)`, outside the agreed list.
    OutsideAgreedList,
    /// Check 6: an agreed entry the file does not list.
    AgreedEntryMissing,
    /// Check 6: the entries not in the agreed order (or one twice).
    EntryOrder,
    /// Check 7: an `(entry, key)` listed twice (in one list or in both).
    DuplicateSlot,
    /// Check 7: an agreed `(entry, key)` in neither list.
    AgreedSlotMissing,
    /// Check 7: a list of rows not by the entries' order and then by key ascending.
    SlotOrder,
    /// Check 7: a slot's sha256 that is not 64 lower-case hex.
    SlotDigest,
    /// Check 8: the file's sha256 is not in [`ADMITTED_RESULTS`].
    NotAccepted,
}

impl fmt::Display for ResultRefusalName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(self, f)
    }
}

/// A refusal: its name and what it names.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ResultRefusal {
    /// The stable name.
    pub name: ResultRefusalName,
    /// What is refused.
    pub detail: String,
}

impl fmt::Display for ResultRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {} (refused)", self.name, self.detail)
    }
}

impl std::error::Error for ResultRefusal {}

fn refusal(name: ResultRefusalName, detail: impl Into<String>) -> ResultRefusal {
    ResultRefusal {
        name,
        detail: detail.into(),
    }
}

/// The record's fit verification, as stated.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FitVerification {
    /// Whether the record states its fit verification.
    pub stated: bool,
    /// The fits (null when not stated).
    pub fits: Option<u64>,
    /// The verified fits (null when not stated).
    pub verified: Option<u64>,
    /// The unverified fits (0 when stated, null when not).
    pub unverified: Option<u64>,
}

/// The declared model of the result.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ModelIdentity {
    /// The store header's model name.
    pub name: String,
    /// The sha256 of the model file's bytes.
    pub file_sha256: String,
}

/// The digests of the three bases files.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BasesDigests {
    /// `breaking`.
    pub breaking: String,
    /// `counterterm`.
    pub counterterm: String,
    /// `singular`.
    pub singular: String,
}

/// `X_l` and the producer's other inputs, each its own typed field.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct XlIdentity {
    /// THE digest of `X_l`: the records-binding pin.
    pub sha256: String,
    /// The binding's kind (`gate verdict`).
    pub binding_kind: String,
    /// The plan's sha256.
    pub plan_sha256: String,
    /// The bases' sha256.
    pub bases_sha256: BasesDigests,
    /// The component model's sha256, if any.
    pub component_model_sha256: Option<String>,
    /// The lower store's sha256 (none exactly at order 1).
    pub lower_store_sha256: Option<String>,
}

/// The producer of the store.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Producer {
    /// The record's tool.
    pub tool: String,
    /// The record's build commit (40 lower-case hex).
    pub build_commit: String,
    /// The sha256 of the producer's `SHA256SUMS` bytes (read; not bound).
    pub sums_sha256: String,
}

/// The identity.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ResultIdentity {
    /// The record's fit verification.
    pub fit_verification: FitVerification,
    /// `l`.
    pub order: u32,
    /// `T`.
    pub target: u32,
    /// The scheme, the one its stamp names.
    pub scheme: Scheme,
    /// The stamp as read.
    pub scheme_stamp: String,
    /// The declared model.
    pub model: ModelIdentity,
    /// `X_l` and the producer's other inputs.
    pub x_l: XlIdentity,
    /// The sha256 of the store's bytes.
    pub store_sha256: String,
    /// The sha256 of the step record's bytes.
    pub step_record_sha256: String,
    /// The producer.
    pub producer: Producer,
}

/// A slot that is stored and not zero.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SlotRow {
    /// The entry.
    pub entry: String,
    /// The key `(r, e)`.
    pub key: LaurentKey,
    /// The sha256 of the stored string (read, never recomputed).
    pub sha256: String,
}

/// The writer of the file (evidence, not identity).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ResultWriter {
    /// Its tool.
    pub tool: String,
    /// Its build commit (40 lower-case hex; on no list).
    pub build_commit: String,
}

/// A result file whose STRUCTURE passed (checks 1 to 7, [`parse_result`]): nothing is admitted by it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ResultFile {
    /// The identity.
    pub identity: ResultIdentity,
    /// The agreed entries, in their order.
    pub entries: Vec<String>,
    /// The slots stored and not zero, in their order.
    pub slots: Vec<SlotRow>,
    /// The slots stored and zero, by name, in their order.
    pub zero_slots: Vec<(String, LaurentKey)>,
    /// Evidence: the writer.
    pub writer: ResultWriter,
    /// The sha256 of the file's bytes.
    pub sha256: String,
}

/// A result ADMITTED by [`admit_result`] (its digest in [`ADMITTED_RESULTS`]); made nowhere else.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AdmittedResult(ResultFile);

impl AdmittedResult {
    /// The admitted file.
    #[must_use]
    pub fn file(&self) -> &ResultFile {
        &self.0
    }
}

/// The AGREED entries of a result of order `order` at target `target` in `scheme`, names AND keys (unchanged; leads
/// N and P), each entry's keys ascending by `(r, e)`:
/// - tagged (`order_entries(l, T)` of `ng-m2`): `deltaS<l>` on `(0, -j)`, `1 <= j <= l`; `DeltaS<l>` on `(0, 0)`;
///   when `T > l`, `E<l>`, `deltaS<l>_eta`, `hatDelta<l>`, `Lambda<l>` on their windows (a remainder on `(n, 0)`, `n
///   <= T - l`; an auxiliary entry on the auxiliary window, [`crate::remainders::auxiliary_window`]);
/// - direct: `deltaS<l>` and `DeltaS<l>` with the same keys; then `a<l>` on `(0, n)`, `0 <= n <= T - l`, if and only
///   if `l <= T - 1`.
///
/// # Errors
///
/// `OrderOutOfRange`: `order` outside `1..=target`.
pub fn agreed_entries(
    order: u32,
    target: u32,
    scheme: Scheme,
) -> Result<Vec<(String, Vec<LaurentKey>)>, ResultRefusal> {
    use ResultRefusalName as R;
    if !(1..=target).contains(&order) {
        return Err(refusal(
            R::OrderOutOfRange,
            format!("the order {order} is outside 1..={target}"),
        ));
    }
    let l = order;
    let int =
        |n: u32| i32::try_from(n).map_err(|e| refusal(R::OrderOutOfRange, format!("{n}: {e}")));
    let li = int(l)?;
    let mut out: Vec<(String, Vec<LaurentKey>)> = vec![
        (format!("deltaS{l}"), (1..=li).map(|j| (0, -j)).collect()),
        (format!("DeltaS{l}"), vec![(0, 0)]),
    ];
    match scheme {
        Scheme::Tagged if target > l => {
            let vertex: Vec<LaurentKey> = (0..=target - l).map(|n| (n, 0)).collect();
            let aux = crate::remainders::auxiliary_window(l, target)
                .map_err(|e| refusal(R::OrderOutOfRange, e.to_string()))?
                .into_iter()
                .map(|(r, k)| int(k).map(|k| (r, -k)))
                .collect::<Result<Vec<LaurentKey>, _>>()?;
            out.push((format!("E{l}"), vertex.clone()));
            out.push((format!("deltaS{l}_eta"), aux.clone()));
            out.push((format!("hatDelta{l}"), vertex));
            out.push((format!("Lambda{l}"), aux));
        }
        Scheme::Direct if l < target => {
            let keys = (0..=target - l)
                .map(|n| int(n).map(|n| (0, n)))
                .collect::<Result<Vec<LaurentKey>, _>>()?;
            out.push((format!("a{l}"), keys));
        }
        _ => {}
    }
    for (_, keys) in &mut out {
        keys.sort_unstable();
    }
    Ok(out)
}

fn at<'v>(m: &'v Map<String, Value>, k: &str) -> &'v Value {
    m.get(k).unwrap_or(&Value::Null)
}

fn wrong(path: &str, k: &str, v: &Value, what: &str) -> ResultRefusal {
    refusal(
        ResultRefusalName::WrongType,
        format!("{path}.{k} is {v}, not {what}"),
    )
}

/// The object at `path` with EXACTLY the members `members`: an unknown member, then a missing one, refused by name.
fn object<'v>(
    v: &'v Value,
    path: &str,
    members: &[&str],
) -> Result<&'v Map<String, Value>, ResultRefusal> {
    use ResultRefusalName as R;
    let m = v
        .as_object()
        .ok_or_else(|| refusal(R::WrongType, format!("{path} is {v}, not an object")))?;
    if let Some(k) = m.keys().find(|k| !members.contains(&k.as_str())) {
        return Err(refusal(
            R::UnknownMember,
            format!("{path}.{k} is not a member of {FORMAT} (its members: {members:?})"),
        ));
    }
    if let Some(k) = members.iter().find(|k| !m.contains_key(**k)) {
        return Err(refusal(
            R::MissingMember,
            format!("{path}.{k}, a member of {FORMAT}, is absent"),
        ));
    }
    Ok(m)
}

fn text(m: &Map<String, Value>, path: &str, k: &str) -> Result<String, ResultRefusal> {
    at(m, k)
        .as_str()
        .map(str::to_owned)
        .ok_or_else(|| wrong(path, k, at(m, k), "a string"))
}

fn is_hex(s: &str, len: usize) -> bool {
    s.len() == len
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

fn hex(m: &Map<String, Value>, path: &str, k: &str, len: usize) -> Result<String, ResultRefusal> {
    let s = text(m, path, k)?;
    if is_hex(&s, len) {
        Ok(s)
    } else {
        Err(wrong(
            path,
            k,
            at(m, k),
            &format!("{len} lower-case hexadecimal digits"),
        ))
    }
}

fn hex_or_null(
    m: &Map<String, Value>,
    path: &str,
    k: &str,
) -> Result<Option<String>, ResultRefusal> {
    if at(m, k).is_null() {
        Ok(None)
    } else {
        hex(m, path, k, 64).map(Some)
    }
}

fn number(m: &Map<String, Value>, path: &str, k: &str) -> Result<u32, ResultRefusal> {
    at(m, k)
        .as_u64()
        .and_then(|n| u32::try_from(n).ok())
        .ok_or_else(|| wrong(path, k, at(m, k), "an unsigned 32-bit integer"))
}

fn count_or_null(
    m: &Map<String, Value>,
    path: &str,
    k: &str,
) -> Result<Option<u64>, ResultRefusal> {
    match at(m, k) {
        Value::Null => Ok(None),
        v => v
            .as_u64()
            .map(Some)
            .ok_or_else(|| wrong(path, k, v, "an integer >= 0 or null")),
    }
}

/// The identity's members, typed (check 3); its values are checked by [`value_rules`] (check 4) and [`scheme`]
/// (check 5).
struct RawIdentity {
    fit_verification: FitVerification,
    order: u32,
    target: u32,
    scheme_word: String,
    scheme_stamp: String,
    model: ModelIdentity,
    x_l: XlIdentity,
    store_sha256: String,
    step_record_sha256: String,
    producer: Producer,
}

fn typed_identity(v: &Value) -> Result<RawIdentity, ResultRefusal> {
    let p = "identity";
    let m = object(v, p, IDENTITY)?;
    let fp = "identity.fit_verification";
    let fm = object(at(m, "fit_verification"), fp, FIT_VERIFICATION)?;
    let fit_verification = FitVerification {
        stated: at(fm, "stated")
            .as_bool()
            .ok_or_else(|| wrong(fp, "stated", at(fm, "stated"), "true or false"))?,
        fits: count_or_null(fm, fp, "fits")?,
        verified: count_or_null(fm, fp, "verified")?,
        unverified: count_or_null(fm, fp, "unverified")?,
    };
    let mp = "identity.model";
    let mm = object(at(m, "model"), mp, MODEL)?;
    let model = ModelIdentity {
        file_sha256: hex(mm, mp, "file_sha256", 64)?,
        name: text(mm, mp, "name")?,
    };
    let order = number(m, p, "order")?;
    let pp = "identity.producer";
    let pm = object(at(m, "producer"), pp, PRODUCER)?;
    let producer = Producer {
        build_commit: hex(pm, pp, "build_commit", 40)?,
        sums_sha256: hex(pm, pp, "sums_sha256", 64)?,
        tool: text(pm, pp, "tool")?,
    };
    let scheme_word = text(m, p, "scheme")?;
    let scheme_stamp = text(m, p, "scheme_stamp")?;
    let step_record_sha256 = hex(m, p, "step_record_sha256", 64)?;
    let store_sha256 = hex(m, p, "store_sha256", 64)?;
    let target = number(m, p, "target")?;
    let xp = "identity.x_l";
    let xm = object(at(m, "x_l"), xp, X_L)?;
    let bp = "identity.x_l.bases_sha256";
    let bm = object(at(xm, "bases_sha256"), bp, BASES)?;
    let x_l = XlIdentity {
        bases_sha256: BasesDigests {
            breaking: hex(bm, bp, "breaking", 64)?,
            counterterm: hex(bm, bp, "counterterm", 64)?,
            singular: hex(bm, bp, "singular", 64)?,
        },
        binding_kind: text(xm, xp, "binding_kind")?,
        component_model_sha256: hex_or_null(xm, xp, "component_model_sha256")?,
        lower_store_sha256: hex_or_null(xm, xp, "lower_store_sha256")?,
        plan_sha256: hex(xm, xp, "plan_sha256", 64)?,
        sha256: hex(xm, xp, "sha256", 64)?,
    };
    Ok(RawIdentity {
        fit_verification,
        order,
        target,
        scheme_word,
        scheme_stamp,
        model,
        x_l,
        store_sha256,
        step_record_sha256,
        producer,
    })
}

fn typed_writer(v: &Value) -> Result<ResultWriter, ResultRefusal> {
    let p = "writer";
    let m = object(v, p, WRITER)?;
    Ok(ResultWriter {
        build_commit: hex(m, p, "build_commit", 40)?,
        tool: text(m, p, "tool")?,
    })
}

fn typed_key(v: &Value, path: &str) -> Result<LaurentKey, ResultRefusal> {
    let bad = || {
        refusal(
            ResultRefusalName::WrongType,
            format!("{path}.key is {v}, not [r, e] (two integers, r >= 0)"),
        )
    };
    let a = v.as_array().filter(|a| a.len() == 2).ok_or_else(bad)?;
    let r = a[0].as_u64().and_then(|r| u32::try_from(r).ok());
    let e = a[1].as_i64().and_then(|e| i32::try_from(e).ok());
    match (r, e) {
        (Some(r), Some(e)) => Ok((r, e)),
        _ => Err(bad()),
    }
}

fn list<'v>(v: &'v Value, what: &str) -> Result<&'v Vec<Value>, ResultRefusal> {
    v.as_array().ok_or_else(|| {
        refusal(
            ResultRefusalName::WrongType,
            format!("{what} is {v}, not a list"),
        )
    })
}

/// A slot row as typed by check 3: its `sha256` a string (its form is check 7's).
type RawSlot = (String, LaurentKey, String);

/// The rows as typed by check 3: the slot rows and the zero slots.
type TypedRows = (Vec<RawSlot>, Vec<(String, LaurentKey)>);

fn typed_rows(slots: &Value, zeros: &Value) -> Result<TypedRows, ResultRefusal> {
    let mut rows = Vec::new();
    for (i, s) in list(slots, "slots")?.iter().enumerate() {
        let p = format!("slots[{i}]");
        let m = object(s, &p, SLOT)?;
        rows.push((
            text(m, &p, "entry")?,
            typed_key(at(m, "key"), &p)?,
            text(m, &p, "sha256")?,
        ));
    }
    let mut zero_rows = Vec::new();
    for (i, z) in list(zeros, "zero_slots")?.iter().enumerate() {
        let p = format!("zero_slots[{i}]");
        let m = object(z, &p, ZERO_SLOT)?;
        zero_rows.push((text(m, &p, "entry")?, typed_key(at(m, "key"), &p)?));
    }
    Ok((rows, zero_rows))
}

fn typed_entries(v: &Value) -> Result<Vec<String>, ResultRefusal> {
    list(v, "entries")?
        .iter()
        .enumerate()
        .map(|(i, e)| {
            e.as_str().map(str::to_owned).ok_or_else(|| {
                refusal(
                    ResultRefusalName::WrongType,
                    format!("entries[{i}] is {e}, not a string"),
                )
            })
        })
        .collect()
}

/// Check 4: the limit, the fit verification, the lower store.
fn value_rules(limit: &str, id: &RawIdentity) -> Result<(), ResultRefusal> {
    use ResultRefusalName as R;
    if limit != LIMIT {
        return Err(refusal(
            R::LimitMismatch,
            format!("the limit is {limit:?}, not {LIMIT:?}"),
        ));
    }
    let f = id.fit_verification;
    if f.stated {
        match (f.fits, f.verified, f.unverified) {
            (Some(fits), Some(verified), Some(0)) if verified == fits => {}
            _ => {
                return Err(refusal(
                    R::UnverifiedFits,
                    format!(
                        "identity.fit_verification is stated with fits {:?}, verified {:?}, unverified {:?} (stated: \
                         fits and verified integers, verified = fits, unverified = 0)",
                        f.fits, f.verified, f.unverified
                    ),
                ));
            }
        }
    } else {
        if (f.fits, f.verified, f.unverified) != (None, None, None) {
            return Err(refusal(
                R::FitsNotStated,
                format!(
                    "identity.fit_verification is not stated, yet fits {:?}, verified {:?}, unverified {:?} (all \
                     three null)",
                    f.fits, f.verified, f.unverified
                ),
            ));
        }
        if !FITS_UNSTATED_PRODUCERS.contains(&id.producer.build_commit.as_str()) {
            return Err(refusal(
                R::FitsNotStated,
                format!(
                    "identity.fit_verification is not stated for the producer {}, which is not on the closed list \
                     {FITS_UNSTATED_PRODUCERS:?}",
                    id.producer.build_commit
                ),
            ));
        }
    }
    if (id.order >= 2) != id.x_l.lower_store_sha256.is_some() {
        return Err(refusal(
            R::LowerStore,
            format!(
                "identity.x_l.lower_store_sha256 is {:?} at order {} (null at order 1, a digest at order 2 or more)",
                id.x_l.lower_store_sha256, id.order
            ),
        ));
    }
    Ok(())
}

/// Check 5: the scheme a word of the two, the one its stamp names.
fn scheme(id: &RawIdentity) -> Result<Scheme, ResultRefusal> {
    use ResultRefusalName as R;
    let word = match id.scheme_word.as_str() {
        "tagged" => Scheme::Tagged,
        "direct" => Scheme::Direct,
        w => {
            return Err(refusal(
                R::SchemeUnknown,
                format!("the method {w:?} is neither tagged nor direct"),
            ));
        }
    };
    let stamped = Scheme::of_stamp(&id.scheme_stamp).ok_or_else(|| {
        refusal(
            R::SchemeUnknown,
            format!(
                "the stamp of the method, {:?}, is neither {TAGGED_STAMP} nor {DIRECT_STAMP}",
                id.scheme_stamp
            ),
        )
    })?;
    if word != stamped {
        return Err(refusal(
            R::SchemeMismatch,
            format!(
                "the method {} is not the one its stamp {} names ({})",
                word.name(),
                id.scheme_stamp,
                stamped.name()
            ),
        ));
    }
    Ok(word)
}

/// Check 6: the entries, the derived list by name and in its order.
fn entries(names: &[String], agreed: &[(String, Vec<LaurentKey>)]) -> Result<(), ResultRefusal> {
    use ResultRefusalName as R;
    let want: Vec<&str> = agreed.iter().map(|(n, _)| n.as_str()).collect();
    if let Some(n) = names.iter().find(|n| !want.contains(&n.as_str())) {
        return Err(refusal(
            R::OutsideAgreedList,
            format!(
                "the entry {n} is not in the agreed list {want:?} of this order, target and method"
            ),
        ));
    }
    if let Some(n) = want.iter().find(|n| !names.iter().any(|m| m == *n)) {
        return Err(refusal(
            R::AgreedEntryMissing,
            format!("the agreed entry {n} is not among the file's entries {names:?}"),
        ));
    }
    if names.iter().map(String::as_str).collect::<Vec<_>>() != want {
        return Err(refusal(
            R::EntryOrder,
            format!("the entries {names:?} are not the agreed list {want:?} in its order"),
        ));
    }
    Ok(())
}

/// Check 7: every agreed `(entry, key)` in exactly one list; none outside; each list by the entries' order, then by
/// key ascending; a slot's sha256 64 lower-case hex.
fn rows(
    raw: Vec<RawSlot>,
    zero_rows: &[(String, LaurentKey)],
    agreed: &[(String, Vec<LaurentKey>)],
) -> Result<Vec<SlotRow>, ResultRefusal> {
    use ResultRefusalName as R;
    // the agreed (entry, key) in THE order: the entries' order, then key ascending (agreed_entries sorts the keys)
    let order: Vec<(String, LaurentKey)> = agreed
        .iter()
        .flat_map(|(n, keys)| keys.iter().map(move |k| (n.clone(), *k)))
        .collect();
    let mut seen = BTreeSet::new();
    let listed = raw
        .iter()
        .map(|r| ("slots", (r.0.clone(), r.1)))
        .chain(zero_rows.iter().map(|z| ("zero_slots", z.clone())));
    for (what, slot) in listed {
        if !order.contains(&slot) {
            return Err(refusal(
                R::OutsideAgreedList,
                format!(
                    "{what}: ({}, {:?}) is not an agreed (entry, key)",
                    slot.0, slot.1
                ),
            ));
        }
        if !seen.insert(slot.clone()) {
            return Err(refusal(
                R::DuplicateSlot,
                format!("{what}: ({}, {:?}) is listed twice", slot.0, slot.1),
            ));
        }
    }
    if let Some((n, k)) = order.iter().find(|s| !seen.contains(*s)) {
        return Err(refusal(
            R::AgreedSlotMissing,
            format!("the agreed ({n}, {k:?}) is in neither slots nor zero_slots"),
        ));
    }
    let position = |s: &(String, LaurentKey)| order.iter().position(|o| o == s);
    let ascending = |p: Vec<Option<usize>>| p.windows(2).all(|w| w[0] < w[1]);
    if !ascending(raw.iter().map(|r| position(&(r.0.clone(), r.1))).collect()) {
        return Err(refusal(
            R::SlotOrder,
            "slots are not by the entries' order and then by key = [r, e] ascending",
        ));
    }
    if !ascending(zero_rows.iter().map(&position).collect()) {
        return Err(refusal(
            R::SlotOrder,
            "zero_slots are not by the entries' order and then by key = [r, e] ascending",
        ));
    }
    raw.into_iter()
        .map(|(entry, key, sha256)| {
            if is_hex(&sha256, 64) {
                Ok(SlotRow { entry, key, sha256 })
            } else {
                Err(refusal(
                    R::SlotDigest,
                    format!(
                        "the slot ({entry}, {key:?}) has the sha256 {sha256:?}, not 64 lower-case hexadecimal digits"
                    ),
                ))
            }
        })
        .collect()
}

/// THE STRUCTURE of a result file: checks 1 to 7 of the module documentation, in that order (the first refusal that
/// applies fires). It admits NOTHING: [`admit_result`] does.
///
/// # Errors
///
/// [`ResultRefusal`] by name ([`ResultRefusalName`]).
pub fn parse_result(bytes: &[u8]) -> Result<ResultFile, ResultRefusal> {
    use ResultRefusalName as R;
    // 1. the bytes
    let v: Value = serde_json::from_slice(bytes)
        .map_err(|e| refusal(R::NotJson, format!("the file is not JSON: {e}")))?;
    let mut canonical = crate::index_model::canonical_json_bytes(&v);
    canonical.push(b'\n');
    if canonical != bytes {
        return Err(refusal(
            R::NotCanonical,
            "the file is not its canonical serialisation (keys sorted by byte order at every depth, no whitespace, \
             then one newline)",
        ));
    }
    // 2. the format (a document of another kind, a self-described envelope included, /1 and /2: there is no
    // admission by self-described JSON)
    if v.get("format").and_then(Value::as_str) != Some(FORMAT) {
        return Err(refusal(
            R::NotAResultFile,
            format!(
                "the document's format is {}, not {FORMAT} (its schema: {}); no other document is admitted as a result",
                v.get("format")
                    .map_or_else(|| "absent".to_owned(), Value::to_string),
                v.get("schema")
                    .map_or_else(|| "none".to_owned(), Value::to_string)
            ),
        ));
    }
    // 3. the members, typed
    let top = object(&v, "result", TOP)?;
    let names = typed_entries(at(top, "entries"))?;
    let id = typed_identity(at(top, "identity"))?;
    let limit = at(top, "limit")
        .as_str()
        .ok_or_else(|| wrong("result", "limit", at(top, "limit"), "a string"))?;
    let (raw, zero_slots) = typed_rows(at(top, "slots"), at(top, "zero_slots"))?;
    let writer = typed_writer(at(top, "writer"))?;
    // 4. the value rules
    value_rules(limit, &id)?;
    // 5. the scheme
    let scheme = scheme(&id)?;
    // 6. the entries
    let agreed = agreed_entries(id.order, id.target, scheme)?;
    entries(&names, &agreed)?;
    // 7. the rows
    let slots = rows(raw, &zero_slots, &agreed)?;
    Ok(ResultFile {
        identity: ResultIdentity {
            fit_verification: id.fit_verification,
            order: id.order,
            target: id.target,
            scheme,
            scheme_stamp: id.scheme_stamp,
            model: id.model,
            x_l: id.x_l,
            store_sha256: id.store_sha256,
            step_record_sha256: id.step_record_sha256,
            producer: id.producer,
        },
        entries: names,
        slots,
        zero_slots,
        writer,
        sha256: sha256_hex(bytes),
    })
}

/// THE ADMISSION of a result file: its structure ([`parse_result`], checks 1 to 7), then check 8, its sha256 against
/// [`ADMITTED_RESULTS`] (EMPTY: every file is refused `NotAccepted` once its structure passes).
///
/// # Errors
///
/// The refusals of [`parse_result`]; `NotAccepted`.
pub fn admit_result(bytes: &[u8]) -> Result<AdmittedResult, ResultRefusal> {
    let file = parse_result(bytes)?;
    if !ADMITTED_RESULTS.contains(&file.sha256.as_str()) {
        return Err(refusal(
            ResultRefusalName::NotAccepted,
            format!(
                "the result file (sha256 {}) is not an admitted result: no acceptance row names it (admitted: {ADMITTED_RESULTS:?})",
                file.sha256
            ),
        ));
    }
    Ok(AdmittedResult(file))
}
