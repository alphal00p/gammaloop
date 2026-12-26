//! The order store: the local functionals that define the model at each loop
//! order, tagged with their role (port of the oracle's `hepkit_renorm.store`).
//!
//! # Entries
//!
//! An entry ([`StoreEntry`]) is a local functional of loop order `L`, a
//! [`Role`] and a double series in the evanescent tag `eta` and the regulator
//! `eps` (`d = 4 - 2 eps`):
//!
//! ```text
//! C = sum_(r, e) eta^r eps^e C_(r, e)          laurent = {(r, e): C_(r, e)}
//! ```
//!
//! with keys [`LaurentKey`] `(r, e)`, `r >= 0`. Every coefficient is free of
//! `eps` and of the tag (its powers are the key's `r`); it may contain `d`
//! (the writer re-expands `d = 4 - 2 eps`). Units `(1/(16 pi^2))^L` are inside
//! the coefficients. `vertex` is `false` for an auxiliary entry that is kept for
//! checks only and is never a vertex family (`deltaS<L>_eta`, `Lambda<L>`).
//!
//! | entry | role | bk | vertex | keys `(r, e)` |
//! |---|---|---|---|---|
//! | `S0` | tree | | yes | `(0, 0)` |
//! | `Delta1` | breaking | | yes | `(0, 0)` |
//! | `deltaS<L>` | ct_singular | | yes | `(0, -L..-1)` |
//! | `DeltaS<L>` | ct_finite | | yes | `(0, 0)` |
//! | `bd_deltaS<L>`, `bd_DeltaS<L>` | breaking | A | yes | `(0, -L..-1)`, `(0, 0)` |
//! | `Sq<L>` | breaking | A | yes | `(0, -L..0)` |
//! | `hatDelta<L>` | breaking | B | yes | `(n, 0)`, `0 <= n <= T - L` |
//! | `E<L>` | ct_finite | B | yes | `(n, 0)`, `0 <= n <= T - L` |
//! | `deltaS<L>_eta` | ct_singular | B | no | `(r, -k)`, `1 <= k <= L`, `r - k <= T - L` |
//! | `Lambda<L>` | breaking | B | no | `(r, -k)`, `1 <= k <= L`, `r - k <= T - L` |
//!
//! # Serialisation and the header
//!
//! [`OrderStore::to_json`] writes the oracle's format (readable by `hepkit_renorm.store.OrderStore.from_json`): every
//! coefficient as the canonical Symbolica string of its density **in the oracle's namespaces** (`hepkit_renorm*`),
//! under the key `"e"` for `r = 0` and `"r,e"` otherwise; `"vertex"` only when false, `"bookkeeping"` only when not
//! empty, `"coefficients"`, `"basis"`, `"remainder_classes"` only when present, `"target"` only when not 1. Added for
//! the native route (the oracle ignores unknown keys): a top-level `"header"` with the format, the model, the target
//! `T` and, per entry, its **key window** ([`KeyWindow`]: loop order, the bounds of its keys and, for the
//! bookkeeping-B\* entries, the certified depth `T - L`). [`OrderStore::from_json`] reads both the oracle's files (no
//! header) and its own; a header that disagrees with the entries is refused.
//!
//! # Comparisons
//!
//! Coefficients are kept as the crate's canonical densities
//! ([`crate::functional::Density`]); two stores read in one process are equal
//! iff their canonical densities are equal ([`OrderStore::same_values`]).
//! Values are compared, never texts: the oracle's strings and this crate's
//! canonical strings differ in namespaces and dummy labels.
//!
//! # Examples
//!
//! ```
//! use feynkit_renorm::store::{OrderStore, Role, StoreEntry};
//! use feynkit_renorm::functional::LocalFunctional;
//!
//! let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
//! let s0 = LocalFunctional::from_oracle(model.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)*hepkit_renorm::{}::occ(1,hepkit_renorm_field::{}::src_gh_B)")?;
//! let mut store = OrderStore::new(model.name(), 1)?;
//! store.add(StoreEntry::new("S0", 0, Role::Tree, [((0, 0), s0)], "toy")?)?;
//! let again = OrderStore::from_json(&model, &store.to_json()?)?;
//! assert!(store.same_values(&again));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
    sync::LazyLock,
};

use sha2::{Digest, Sha256};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    parser::ParseSettings,
    symbol,
};
use thiserror::Error;

use crate::{
    fields::{FieldKind, FieldTable, Space},
    functional::{
        COMPLEX_PARAMETER_NAMESPACE, Density, FACTOR_NAMESPACE, FIELD_NAMESPACE, FunctionalError,
        LabelKind, LocalFunctional, NAMESPACE, PARAMETER_NAMESPACE, heads, is_evanescent,
        label_kind, labels_in,
    },
    spec::Model,
};

/// The format tag of the store header written by this module in the oracle's namespaces ([`OrderStore::to_json`]):
/// read for cross-validation; new stores are native ([`NATIVE_STORE_FORMAT`]).
pub const STORE_FORMAT: &str = "feynkit-renorm-store/1";

/// The format tag of the NATIVE store (new stores in a native format, the oracle's format read only for
/// cross-validation): the document of [`STORE_FORMAT`] with every coefficient and every one-leg text in the crate's OWN
/// namespaces (`feynkit_renorm*`), never the oracle's ([`OrderStore::to_native_json`],
/// [`OrderStore::from_native_json`]).
///
/// A BARE STORE PROVES NOTHING ABOUT ITS ORIGIN: a store is a result only together with its producer report under a pin
/// (`mu_ladder::order_l::LowerInput`); a header `provenance`, when present, says what its producer rested on, and a
/// store of the synthetic door says so (`order_l::SYNTHETIC_STORE`). THE READING RULE: a store is valid only together
/// with the report of the same invocation, which states the store's sha256; a store without that report is an
/// unfinished invocation.
pub const NATIVE_STORE_FORMAT: &str = "feynkit-renorm-store/2";

/// The text form of a store document.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StoreDialect {
    /// The oracle's namespaces (`hepkit_renorm*`), header [`STORE_FORMAT`] (or none: the oracle's own files).
    Oracle,
    /// The crate's namespaces, header [`NATIVE_STORE_FORMAT`].
    Native,
}

impl StoreDialect {
    /// The header's format tag.
    pub fn format(self) -> &'static str {
        match self {
            StoreDialect::Oracle => STORE_FORMAT,
            StoreDialect::Native => NATIVE_STORE_FORMAT,
        }
    }

    /// A canonical text (crate namespaces) in this dialect.
    fn text(self, canonical: &str) -> String {
        match self {
            StoreDialect::Oracle => to_oracle_text(canonical),
            StoreDialect::Native => canonical.to_owned(),
        }
    }

    /// The dialect of a parsed store document: [`StoreDialect::Native`] for a header of
    /// [`NATIVE_STORE_FORMAT`], [`StoreDialect::Oracle`] for one of [`STORE_FORMAT`] or none.
    ///
    /// # Errors
    ///
    /// A header of another format (refused by name).
    pub fn of_document(doc: &serde_json::Value) -> Result<Self, StoreError> {
        match doc.get("header").map(|h| h.get("format").and_then(|f| f.as_str())) {
            None => Ok(StoreDialect::Oracle),
            Some(Some(STORE_FORMAT)) => Ok(StoreDialect::Oracle),
            Some(Some(NATIVE_STORE_FORMAT)) => Ok(StoreDialect::Native),
            Some(other) => Err(StoreError::Store(format!(
                "unknown header format {other:?} (known: {STORE_FORMAT:?}, {NATIVE_STORE_FORMAT:?})"
            ))),
        }
    }
}

/// `(r, e)`: the coefficient of `eta^r eps^e` (`r >= 0`, `e` any integer).
pub type LaurentKey = (u32, i32);

static ETA: LazyLock<Symbol> = LazyLock::new(|| symbol!("feynkit_renorm::eta"; Real));

/// The evanescent tag `eta` (the oracle's `hepkit_renorm::eta`, real).
///
/// # Examples
///
/// ```
/// assert_eq!(feynkit_renorm::store::evanescent_tag().get_stripped_name(), "eta");
/// ```
pub fn evanescent_tag() -> Symbol {
    *ETA
}

/// Errors of the store.
#[derive(Debug, Error)]
pub enum StoreError {
    /// A functional that cannot be read or built.
    #[error(transparent)]
    Functional(#[from] FunctionalError),
    /// A document that is not the store's JSON.
    #[error("store JSON: {0}")]
    Json(String),
    /// A key that is not canonical.
    #[error("not a canonical store key: {0:?} (expected 'e' or 'r,e' with r >= 1)")]
    Key(String),
    /// An entry that violates an invariant (the message names the entry).
    #[error("entry {entry:?}: {reason}")]
    Entry {
        /// The entry.
        entry: String,
        /// What is wrong.
        reason: String,
    },
    /// A basis record that violates an invariant.
    #[error("basis element {name:?}: {reason}")]
    Basis {
        /// The element.
        name: String,
        /// What is wrong.
        reason: String,
    },
    /// The store as a whole (target, header, remainder classes).
    #[error("store: {0}")]
    Store(String),
}

fn entry_error(entry: &str, reason: impl Into<String>) -> StoreError {
    StoreError::Entry {
        entry: entry.to_owned(),
        reason: reason.into(),
    }
}

fn basis_error(name: &str, reason: impl Into<String>) -> StoreError {
    StoreError::Basis {
        name: name.to_owned(),
        reason: reason.into(),
    }
}

/// The text of a key: `"e"` for `r = 0`, else `"r,e"`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::store::{key_text, parse_key};
///
/// assert_eq!(key_text((0, -1)), "-1");
/// assert_eq!(key_text((2, 0)), "2,0");
/// assert_eq!(parse_key("1,-1")?, (1, -1));
/// assert!(parse_key("0,-1").is_err() && parse_key("+1").is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn key_text(key: LaurentKey) -> String {
    if key.0 == 0 {
        key.1.to_string()
    } else {
        format!("{},{}", key.0, key.1)
    }
}

/// Parses the canonical spelling of a key (the oracle's `_parse_key`).
pub fn parse_key(text: &str) -> Result<LaurentKey, StoreError> {
    let bad = || StoreError::Key(text.to_owned());
    let canonical_int = |t: &str, allow_negative: bool| -> Option<i64> {
        let digits = if allow_negative {
            t.strip_prefix('-').unwrap_or(t)
        } else {
            t
        };
        if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        if digits.len() > 1 && digits.starts_with('0') {
            return None;
        }
        if t.starts_with('-') && digits == "0" {
            return None;
        }
        t.parse().ok()
    };
    let (r, e) = match text.split_once(',') {
        Some((r, e)) => {
            let r = canonical_int(r, false).ok_or_else(bad)?;
            if r < 1 {
                return Err(bad());
            }
            (r, canonical_int(e, true).ok_or_else(bad)?)
        }
        None => (0, canonical_int(text, true).ok_or_else(bad)?),
    };
    Ok((
        u32::try_from(r).map_err(|_| bad())?,
        i32::try_from(e).map_err(|_| bad())?,
    ))
}

/// The role of an entry.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Role {
    /// `S_0`; loop order 0.
    Tree,
    /// Ghost-number-one insertions (`Delta_1`, `b_d` images, `S_q`, `hatDelta`).
    Breaking,
    /// `deltaS^(L)`.
    CtSingular,
    /// `DeltaS^(L)` and `E^(L)`.
    CtFinite,
}

impl Role {
    /// The oracle's spelling.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::store::Role;
    ///
    /// assert_eq!(Role::parse(Role::CtSingular.as_str()), Some(Role::CtSingular));
    /// ```
    pub fn as_str(self) -> &'static str {
        match self {
            Role::Tree => "tree",
            Role::Breaking => "breaking",
            Role::CtSingular => "ct_singular",
            Role::CtFinite => "ct_finite",
        }
    }

    /// The role of a spelling.
    pub fn parse(text: &str) -> Option<Self> {
        Some(match text {
            "tree" => Role::Tree,
            "breaking" => Role::Breaking,
            "ct_singular" => Role::CtSingular,
            "ct_finite" => Role::CtFinite,
            _ => return None,
        })
    }
}

/// The bookkeeping an entry belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub enum Bookkeeping {
    /// Every bookkeeping (`""`).
    #[default]
    Common,
    /// Only bookkeeping A (`b_d` images, `S_q`).
    A,
    /// Only bookkeeping B\* (the remainders and the auxiliary entries).
    B,
}

impl Bookkeeping {
    /// The oracle's spelling (`""`, `"A"`, `"B"`).
    pub fn as_str(self) -> &'static str {
        match self {
            Bookkeeping::Common => "",
            Bookkeeping::A => "A",
            Bookkeeping::B => "B",
        }
    }

    /// The bookkeeping of a spelling.
    pub fn parse(text: &str) -> Option<Self> {
        Some(match text {
            "" => Bookkeeping::Common,
            "A" => Bookkeeping::A,
            "B" => Bookkeeping::B,
            _ => return None,
        })
    }
}

/// An ordered JSON value and the writer that prints it as Python's
/// `json.dumps` does (objects keep their key order).
pub mod json {
    use std::fmt::Write as _;

    /// A JSON value whose objects keep their key order.
    #[derive(Clone, Debug, PartialEq)]
    pub enum Json {
        /// `null`.
        Null,
        /// `true` / `false`.
        Bool(bool),
        /// An integer.
        Int(i64),
        /// A float (printed as Python's `repr`: `1.0`, `0.5`).
        Float(f64),
        /// A string.
        Str(String),
        /// An array.
        Array(Vec<Json>),
        /// An object, in key order.
        Object(Vec<(String, Json)>),
    }

    impl Json {
        /// An empty object.
        pub fn object() -> Self {
            Json::Object(Vec::new())
        }

        /// Appends (or replaces) a key of an object; no effect on other values.
        pub fn set(&mut self, key: &str, value: Json) {
            if let Json::Object(items) = self {
                if let Some(slot) = items.iter_mut().find(|(k, _)| k == key) {
                    slot.1 = value;
                } else {
                    items.push((key.to_owned(), value));
                }
            }
        }

        /// The value of a key of an object.
        pub fn get(&self, key: &str) -> Option<&Json> {
            match self {
                Json::Object(items) => items.iter().find(|(k, _)| k == key).map(|(_, v)| v),
                _ => None,
            }
        }

        /// A string value.
        pub fn str(text: impl Into<String>) -> Self {
            Json::Str(text.into())
        }

        /// The ordered value of a parsed `serde_json` value (keys sorted: serde's
        /// maps are ordered by key).
        pub fn from_serde(value: &serde_json::Value) -> Self {
            match value {
                serde_json::Value::Null => Json::Null,
                serde_json::Value::Bool(b) => Json::Bool(*b),
                serde_json::Value::Number(n) => match n.as_i64() {
                    Some(i) => Json::Int(i),
                    None => Json::Float(n.as_f64().unwrap_or(f64::NAN)),
                },
                serde_json::Value::String(s) => Json::Str(s.clone()),
                serde_json::Value::Array(a) => {
                    Json::Array(a.iter().map(Json::from_serde).collect())
                }
                serde_json::Value::Object(o) => Json::Object(
                    o.iter()
                        .map(|(k, v)| (k.clone(), Json::from_serde(v)))
                        .collect(),
                ),
            }
        }

        /// The `serde_json` value (for reading back; key order is lost).
        pub fn to_serde(&self) -> serde_json::Value {
            match self {
                Json::Null => serde_json::Value::Null,
                Json::Bool(b) => serde_json::Value::Bool(*b),
                Json::Int(i) => serde_json::Value::from(*i),
                Json::Float(x) => serde_json::Value::from(*x),
                Json::Str(s) => serde_json::Value::String(s.clone()),
                Json::Array(a) => serde_json::Value::Array(a.iter().map(Json::to_serde).collect()),
                Json::Object(o) => serde_json::Value::Object(
                    o.iter().map(|(k, v)| (k.clone(), v.to_serde())).collect(),
                ),
            }
        }

        /// The text of `json.dumps(value, indent=indent, ensure_ascii=ascii)`
        /// (`indent = None`: Python's compact default separators `", "`, `": "`).
        ///
        /// # Examples
        ///
        /// ```
        /// use feynkit_renorm::store::json::Json;
        ///
        /// let v = Json::Object(vec![("a".into(), Json::Array(vec![Json::Int(1), Json::Float(1.0)])), ("b".into(), Json::object())]);
        /// assert_eq!(v.dumps(Some(1), true), "{\n \"a\": [\n  1,\n  1.0\n ],\n \"b\": {}\n}");
        /// assert_eq!(v.dumps(None, true), "{\"a\": [1, 1.0], \"b\": {}}");
        /// assert_eq!(Json::str("\u{1d456}").dumps(None, true), "\"\\ud835\\udc56\"");
        /// ```
        pub fn dumps(&self, indent: Option<usize>, ascii: bool) -> String {
            let mut out = String::new();
            self.write(&mut out, indent, 0, ascii);
            out
        }

        fn write(&self, out: &mut String, indent: Option<usize>, level: usize, ascii: bool) {
            match self {
                Json::Null => out.push_str("null"),
                Json::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
                Json::Int(i) => {
                    let _ = write!(out, "{i}");
                }
                Json::Float(x) => out.push_str(&python_float(*x)),
                Json::Str(s) => write_string(out, s, ascii),
                Json::Array(items) => {
                    if items.is_empty() {
                        out.push_str("[]");
                        return;
                    }
                    out.push('[');
                    for (n, item) in items.iter().enumerate() {
                        separator(out, indent, level + 1, n == 0);
                        item.write(out, indent, level + 1, ascii);
                    }
                    close(out, indent, level);
                    out.push(']');
                }
                Json::Object(items) => {
                    if items.is_empty() {
                        out.push_str("{}");
                        return;
                    }
                    out.push('{');
                    for (n, (k, v)) in items.iter().enumerate() {
                        separator(out, indent, level + 1, n == 0);
                        write_string(out, k, ascii);
                        out.push_str(": ");
                        v.write(out, indent, level + 1, ascii);
                    }
                    close(out, indent, level);
                    out.push('}');
                }
            }
        }
    }

    fn separator(out: &mut String, indent: Option<usize>, level: usize, first: bool) {
        match indent {
            Some(w) => {
                if !first {
                    out.push(',');
                }
                out.push('\n');
                out.push_str(&" ".repeat(w * level));
            }
            None => {
                if !first {
                    out.push_str(", ");
                }
            }
        }
    }

    fn close(out: &mut String, indent: Option<usize>, level: usize) {
        if let Some(w) = indent {
            out.push('\n');
            out.push_str(&" ".repeat(w * level));
        }
    }

    fn write_string(out: &mut String, s: &str, ascii: bool) {
        out.push('"');
        for c in s.chars() {
            match c {
                '"' => out.push_str("\\\""),
                '\\' => out.push_str("\\\\"),
                '\n' => out.push_str("\\n"),
                '\r' => out.push_str("\\r"),
                '\t' => out.push_str("\\t"),
                '\u{8}' => out.push_str("\\b"),
                '\u{c}' => out.push_str("\\f"),
                c if (c as u32) < 0x20 => {
                    let _ = write!(out, "\\u{:04x}", c as u32);
                }
                c if ascii && (c as u32) > 0x7e => {
                    let mut buf = [0u16; 2];
                    for unit in c.encode_utf16(&mut buf) {
                        let _ = write!(out, "\\u{unit:04x}");
                    }
                }
                c => out.push(c),
            }
        }
        out.push('"');
    }

    /// Python's `repr` of a float for the values the writer emits.
    pub fn python_float(x: f64) -> String {
        if x.is_finite() && x.fract() == 0.0 && x.abs() < 1e16 {
            format!("{x:.1}")
        } else {
            format!("{x:?}")
        }
    }
}

use json::Json;

/// The oracle's namespaces for the crate's (inverse of
/// [`Density::from_oracle`]'s mapping).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::store::to_oracle_text;
///
/// assert_eq!(to_oracle_text("feynkit_renorm_field::{}::Q*feynkit_renorm::{}::occ"), "hepkit_renorm_field::{}::Q*hepkit_renorm::{}::occ");
/// ```
pub fn to_oracle_text(text: &str) -> String {
    text.replace(&format!("{FIELD_NAMESPACE}::"), "hepkit_renorm_field::")
        .replace(
            &format!("{COMPLEX_PARAMETER_NAMESPACE}::"),
            "hepkit_renorm_cparam::",
        )
        .replace(&format!("{PARAMETER_NAMESPACE}::"), "hepkit_renorm_param::")
        .replace(&format!("{FACTOR_NAMESPACE}::"), "hepkit_renorm_factor::")
        .replace(&format!("{NAMESPACE}::"), "hepkit_renorm::")
}

/// An expression read from a string of the oracle (namespaces
/// `hepkit_renorm*` mapped to the crate's, as [`Density::from_oracle`] does).
///
/// # Examples
///
/// ```
/// let a = feynkit_renorm::store::parse_oracle_atom("3/7")?;
/// assert_eq!(a, symbolica::atom::Atom::num(3) / symbolica::atom::Atom::num(7));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn parse_oracle_atom(text: &str) -> Result<Atom, StoreError> {
    let _ = heads();
    let mapped = text
        .replace("hepkit_renorm_field::", &format!("{FIELD_NAMESPACE}::"))
        .replace("hepkit_renorm_param::", &format!("{PARAMETER_NAMESPACE}::"))
        .replace(
            "hepkit_renorm_cparam::",
            &format!("{COMPLEX_PARAMETER_NAMESPACE}::"),
        )
        .replace("hepkit_renorm_factor::", &format!("{FACTOR_NAMESPACE}::"))
        .replace("hepkit_renorm::", &format!("{NAMESPACE}::"));
    let _ = evanescent_tag();
    Atom::parse(&mapped, "feynkit_renorm_oracle", ParseSettings::symbolica())
        .map_err(|e| StoreError::Json(format!("cannot parse {text:?}: {e}")))
}

/// The canonical text of a density in the namespaces of `dialect`.
fn density_text(density: &Density, dialect: StoreDialect) -> String {
    dialect.text(&density.expression().to_canonical_string())
}

/// The 12 hexadecimal digits of the sha256 of a definition.
fn digest(definition: &str) -> String {
    let h = Sha256::digest(definition.as_bytes());
    h.iter().take(6).fold(String::new(), |mut s, b| {
        let _ = write!(s, "{b:02x}");
        s
    })
}

// ------------------------------------------------------------------------------------------ basis records

/// One element `Q_alpha` of the all-order operator basis as the store keeps
/// it (the oracle's `BasisRecord`): stable `name`, the canonical `definition`
/// (the oracle's density string, kept as given so that the digest is the
/// oracle's), ghost number, form (`"b"` barred representative, `"e"` hatted
/// element), hermiticity kind (`"self"`, `"pair"`, `"complex"`), the sterile
/// leg and the flavour legs. Checked on construction; [`Self::check_fields`]
/// checks it against a field table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BasisRecord {
    /// The stable name.
    pub name: String,
    /// The canonical density string (oracle namespaces).
    pub definition: String,
    /// The ghost number.
    pub ghost_number: i32,
    /// `"b"` or `"e"`.
    pub form: String,
    /// `"self"`, `"pair"` or `"complex"`.
    pub hermitian: String,
    /// The sterile fermion leg (ghost number 1 only).
    pub sterile: Option<String>,
    /// The fields of the legs with an open flavour index.
    pub flavour_legs: Vec<String>,
}

/// The form of a canonical density: `"e"` if every term has a hatted object,
/// `"b"` if no term has one and every Lorentz label sits in a barred or hatted
/// object without full objects, `None` otherwise (the oracle's `_form_of`).
fn form_of(expr: &Atom) -> Option<&'static str> {
    let terms: Vec<AtomView> = match expr.as_view() {
        AtomView::Add(a) => a.iter().collect(),
        v => vec![v],
    };
    let hatted: Vec<bool> = terms.iter().map(|t| is_evanescent(*t)).collect();
    if hatted.iter().all(|&h| h) {
        return Some("e");
    }
    if !hatted.iter().any(|&h| h) && terms.iter().all(|t| split_lorentz_term(*t)) {
        return Some("b");
    }
    None
}

/// True if no full object (`g`, `gamma`, `sp`, `p`) occurs and every Lorentz
/// label sits in a barred or hatted object (`gbar`, `ghat`, `gammabar`,
/// `gammahat`, `eps`).
fn split_lorentz_term(term: AtomView) -> bool {
    let h = heads();
    let full = [h.g, h.gamma, h.sp, h.p];
    let projected_heads = [h.gbar, h.ghat, h.gammabar, h.gammahat, h.eps];
    let mut has_full = false;
    let mut projected = BTreeSet::new();
    term.visitor(&mut |a| {
        if let AtomView::Fun(f) = a {
            let s = f.get_symbol();
            if full.contains(&s) {
                has_full = true;
            }
            if projected_heads.contains(&s) {
                for lab in labels_in(a) {
                    projected.insert(lab.to_canonical_string());
                }
            }
        }
        !has_full
    });
    if has_full {
        return false;
    }
    labels_in(term)
        .iter()
        .filter(|l| label_kind(l.as_view()) == Some(LabelKind::Lorentz))
        .all(|l| projected.contains(&l.to_canonical_string()))
}

fn flavoured(fields: &FieldTable, name: &str) -> bool {
    fields
        .get(name)
        .and_then(|f| f.slots.last())
        .is_some_and(|s| matches!(s.space, Space::Flavour { .. }))
}

impl BasisRecord {
    /// A checked record (name without whitespace or `__`, canonical definition
    /// of the stated form, hermiticity consistent with the ghost number).
    pub fn new(
        name: &str,
        definition: &str,
        ghost_number: i32,
        form: &str,
        hermitian: &str,
        sterile: Option<&str>,
        flavour_legs: &[&str],
    ) -> Result<Self, StoreError> {
        if name.is_empty() || name.contains("__") || name.chars().any(char::is_whitespace) {
            return Err(basis_error(
                name,
                "a basis name is a non-empty string without whitespace and without '__'",
            ));
        }
        if definition.is_empty() {
            return Err(basis_error(name, "the definition is a non-empty string"));
        }
        if !matches!(form, "b" | "e") {
            return Err(basis_error(
                name,
                format!("form is 'b' or 'e', got {form:?}"),
            ));
        }
        if !matches!(hermitian, "self" | "pair" | "complex") {
            return Err(basis_error(
                name,
                format!("hermitian is 'self', 'pair' or 'complex', got {hermitian:?}"),
            ));
        }
        if (hermitian == "complex") != (ghost_number != 0) {
            return Err(basis_error(
                name,
                format!(
                    "hermiticity 'complex' is the kind of every element of ghost number not 0 and of no other, got {hermitian:?} at ghost number {ghost_number}"
                ),
            ));
        }
        if sterile.is_some_and(str::is_empty) || flavour_legs.iter().any(|x| x.is_empty()) {
            return Err(basis_error(
                name,
                "sterile and flavour legs are field names",
            ));
        }
        let record = BasisRecord {
            name: name.to_owned(),
            definition: definition.to_owned(),
            ghost_number,
            form: form.to_owned(),
            hermitian: hermitian.to_owned(),
            sterile: sterile.map(str::to_owned),
            flavour_legs: flavour_legs.iter().map(|x| (*x).to_owned()).collect(),
        };
        Ok(record)
    }

    /// 12 hexadecimal digits of the sha256 of the definition.
    pub fn digest(&self) -> String {
        digest(&self.definition)
    }

    /// The element as a functional over `fields`.
    pub fn functional(&self, fields: &FieldTable) -> Result<LocalFunctional, StoreError> {
        Ok(LocalFunctional::from_oracle(fields, &self.definition)?)
    }

    /// The record against `fields` and its own definition (the oracle's
    /// `check_fields` plus the form): every named field exists; the definition
    /// is not zero, of the stated form; every leg class has the record's ghost
    /// number; `"self"` exactly on self-conjugate classes; the sterile leg a
    /// fermion leg of every class (ghost number 1 only); the flavour legs a
    /// sub-multiset of every class's flavoured legs.
    pub fn check_fields(&self, fields: &FieldTable) -> Result<(), StoreError> {
        let name = &self.name;
        let named: Vec<&String> = self
            .sterile
            .iter()
            .chain(self.flavour_legs.iter())
            .collect();
        let unknown: Vec<&&String> = named.iter().filter(|x| fields.get(x).is_none()).collect();
        if !unknown.is_empty() {
            return Err(basis_error(
                name,
                format!("names fields the model does not have: {unknown:?}"),
            ));
        }
        let f = self.functional(fields)?;
        if f.is_zero() {
            return Err(basis_error(name, "is zero"));
        }
        let form = form_of(f.density().expression());
        if form != Some(self.form.as_str()) {
            return Err(basis_error(
                name,
                format!("form {:?}, but the definition is {form:?}", self.form),
            ));
        }
        let classes = f.leg_classes(fields)?;
        for cls in &classes {
            let ghost: i32 = cls
                .iter()
                .map(|x| fields.get(x).map_or(0, |i| i.ghost_number))
                .sum();
            if ghost != self.ghost_number {
                return Err(basis_error(
                    name,
                    format!(
                        "ghost number {}, but its leg class {cls:?} has ghost number {ghost}",
                        self.ghost_number
                    ),
                ));
            }
            if self.hermitian != "complex" {
                let mut conj: Vec<String> = cls
                    .iter()
                    .map(|x| fields.get(x).map_or(x.clone(), |i| i.conjugate.clone()))
                    .collect();
                conj.sort();
                let mut sorted = cls.clone();
                sorted.sort();
                if (conj == sorted) != (self.hermitian == "self") {
                    return Err(basis_error(
                        name,
                        format!(
                            "hermiticity {:?}, but its leg class {cls:?} is {}self-conjugate",
                            self.hermitian,
                            if conj == sorted { "" } else { "not " }
                        ),
                    ));
                }
            }
        }
        if let Some(sterile) = &self.sterile {
            if self.ghost_number != 1 {
                return Err(basis_error(
                    name,
                    "a sterile leg exists only at ghost number 1",
                ));
            }
            let kind = fields.get(sterile).map(|i| i.kind);
            if !matches!(kind, Some(FieldKind::Fermion | FieldKind::FermionBar)) {
                return Err(basis_error(
                    name,
                    format!("the sterile leg {sterile:?} is not a fermion"),
                ));
            }
            if let Some(cls) = classes.iter().find(|c| !c.contains(sterile)) {
                return Err(basis_error(
                    name,
                    format!("the sterile leg {sterile:?} is not a leg of {cls:?}"),
                ));
            }
        }
        if let Some(x) = self.flavour_legs.iter().find(|x| !flavoured(fields, x)) {
            return Err(basis_error(
                name,
                format!("flavour leg {x:?} carries no flavour index"),
            ));
        }
        for cls in &classes {
            let mut rest = cls.clone();
            for x in &self.flavour_legs {
                match rest.iter().position(|y| y == x) {
                    Some(k) => {
                        rest.remove(k);
                    }
                    None => {
                        return Err(basis_error(
                            name,
                            format!(
                                "the flavour legs {:?} are not legs of {cls:?}",
                                self.flavour_legs
                            ),
                        ));
                    }
                }
            }
        }
        Ok(())
    }

    fn to_json(&self) -> Json {
        Json::Object(vec![
            ("name".into(), Json::str(&self.name)),
            ("digest".into(), Json::Str(self.digest())),
            ("definition".into(), Json::str(&self.definition)),
            ("ghost_number".into(), Json::Int(self.ghost_number.into())),
            ("form".into(), Json::str(&self.form)),
            ("hermitian".into(), Json::str(&self.hermitian)),
            (
                "sterile".into(),
                self.sterile.as_ref().map_or(Json::Null, Json::str),
            ),
            (
                "flavour_legs".into(),
                Json::Array(self.flavour_legs.iter().map(Json::str).collect()),
            ),
        ])
    }

    fn from_json(doc: &serde_json::Value) -> Result<Self, StoreError> {
        let s = |k: &str| -> Result<&str, StoreError> {
            doc[k]
                .as_str()
                .ok_or_else(|| StoreError::Json(format!("basis record: {k} is not a string")))
        };
        let name = s("name")?;
        let legs: Vec<&str> = doc["flavour_legs"]
            .as_array()
            .ok_or_else(|| StoreError::Json(format!("basis record {name}: flavour_legs")))?
            .iter()
            .filter_map(|x| x.as_str())
            .collect();
        let ghost = doc["ghost_number"]
            .as_i64()
            .and_then(|g| i32::try_from(g).ok())
            .ok_or_else(|| StoreError::Json(format!("basis record {name}: ghost_number")))?;
        let record = BasisRecord::new(
            name,
            s("definition")?,
            ghost,
            s("form")?,
            s("hermitian")?,
            doc["sterile"].as_str(),
            &legs,
        )?;
        if s("digest")? != record.digest() {
            return Err(basis_error(
                name,
                format!(
                    "digest {:?} does not match its definition ({})",
                    s("digest")?,
                    record.digest()
                ),
            ));
        }
        Ok(record)
    }
}

// ------------------------------------------------------------------------------------------ entries

/// The key window of an entry: its loop order, the bounds of its keys, and for the bookkeeping-B\*
/// entries the certified depth `T - L` of the store's target.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct KeyWindow {
    /// The loop order `L`.
    pub loop_order: u32,
    /// The largest power of the tag among the keys.
    pub r_max: u32,
    /// The smallest power of `eps` among the keys.
    pub e_min: i32,
    /// The largest power of `eps` among the keys.
    pub e_max: i32,
    /// The certified depth `T - L` (bookkeeping-B\* entries only): remainders
    /// have keys `(n, 0)` with `n <= depth`, auxiliary entries `(r, -k)` with
    /// `r - k <= depth`.
    pub depth: Option<i64>,
}

impl KeyWindow {
    fn to_json(&self) -> Json {
        let mut o = Json::Object(vec![
            ("loop_order".into(), Json::Int(self.loop_order.into())),
            ("r_max".into(), Json::Int(self.r_max.into())),
            ("e_min".into(), Json::Int(self.e_min.into())),
            ("e_max".into(), Json::Int(self.e_max.into())),
        ]);
        if let Some(d) = self.depth {
            o.set("depth", Json::Int(d));
        }
        o
    }
}

/// One functional of the store (the oracle's `StoreEntry`): `sum eta^r eps^e
/// laurent[(r, e)]` of loop order `loop_order` and role `role`.
#[derive(Clone, Debug, PartialEq)]
pub struct StoreEntry {
    /// The name (the `operator` of the vertices written from it).
    pub name: String,
    /// The loop order.
    pub loop_order: u32,
    /// The role.
    pub role: Role,
    /// The coefficients by key, ascending.
    pub laurent: BTreeMap<LaurentKey, LocalFunctional>,
    /// Free text (provenance).
    pub description: String,
    /// The bookkeeping.
    pub bookkeeping: Bookkeeping,
    /// `false` for an auxiliary entry (never a vertex).
    pub vertex: bool,
    /// The decomposition on the all-order basis (loop order `>= 2` only):
    /// key -> basis name -> exact coefficient (oracle text, canonical Symbolica
    /// string of a rational number).
    pub coefficients: Option<BTreeMap<LaurentKey, BTreeMap<String, String>>>,
}

fn has_symbol(view: AtomView, s: Symbol) -> bool {
    let mut found = false;
    view.visitor(&mut |a| {
        match a {
            AtomView::Var(v) if v.get_symbol() == s => found = true,
            AtomView::Fun(f) if f.get_symbol() == s => found = true,
            _ => {}
        }
        !found
    });
    found
}

/// True if a coefficient text is an exact (complex) rational number.
fn exact_number(text: &str) -> bool {
    let Ok(atom) = parse_oracle_atom(text) else {
        return false;
    };
    matches!(atom.as_view(), AtomView::Num(n) if !matches!(n.get_coeff_view(), symbolica::coefficient::CoefficientView::Float(..)))
}

impl StoreEntry {
    /// A checked entry with bookkeeping `Common`, a vertex, without a
    /// decomposition (use the fields to change them, then [`Self::check`]).
    pub fn new(
        name: &str,
        loop_order: u32,
        role: Role,
        laurent: impl IntoIterator<Item = (LaurentKey, LocalFunctional)>,
        description: &str,
    ) -> Result<Self, StoreError> {
        let mut map = BTreeMap::new();
        for (k, v) in laurent {
            if map.insert(k, v).is_some() {
                return Err(entry_error(name, format!("gives the key {k:?} twice")));
            }
        }
        let e = StoreEntry {
            name: name.to_owned(),
            loop_order,
            role,
            laurent: map,
            description: description.to_owned(),
            bookkeeping: Bookkeeping::Common,
            vertex: true,
            coefficients: None,
        };
        e.check()?;
        Ok(e)
    }

    /// The invariants of the oracle's `StoreEntry.__post_init__`.
    pub fn check(&self) -> Result<(), StoreError> {
        let name = &self.name;
        if name.is_empty() {
            return Err(entry_error(name, "a store entry needs a name"));
        }
        if self.role == Role::Tree && self.loop_order != 0 {
            return Err(entry_error(name, "tree entries have loop order 0"));
        }
        if matches!(self.role, Role::CtSingular | Role::CtFinite) && self.loop_order < 1 {
            return Err(entry_error(
                name,
                "counterterm entries have loop order >= 1",
            ));
        }
        if self.role == Role::Tree && self.laurent.keys().any(|k| *k != (0, 0)) {
            return Err(entry_error(
                name,
                "tree entries have no regulator or tag dependence",
            ));
        }
        if self.laurent.is_empty() {
            return Err(entry_error(
                name,
                "an entry needs at least one Laurent coefficient",
            ));
        }
        // the declared exact constants, per Laurent key: native coefficients (no float, no foreign constant, no
        // unknown store scalar); linear, unconjugated and admitted at the loop order; then admitted by THE STORE
        // rule in this entry's role, bookkeeping and loop order at this key
        for (k, f) in &self.laurent {
            let value = f.density().expression();
            crate::constants::check_native(value, "the coefficient")
                .and_then(|()| crate::constants::check_stored(value, self.loop_order))
                .map_err(|e| entry_error(name, format!("key {k:?}: {e}")))?;
            let admitted = crate::constants::admitted_in_store(self.role, self.bookkeeping, self.loop_order, *k);
            if let Some(d) = crate::constants::in_store(value)
                .into_iter()
                .find(|d| !admitted.contains(d))
            {
                return Err(entry_error(
                    name,
                    crate::constants::ConstantError::NotAdmittedInStoreKey {
                        name: d.name.to_owned(),
                        entry: name.clone(),
                        role: self.role.as_str(),
                        loop_order: self.loop_order,
                        key: *k,
                    }
                    .to_string(),
                ));
            }
        }
        let eta = evanescent_tag();
        let tagged: Vec<LaurentKey> = self
            .laurent
            .iter()
            .filter(|(_, f)| has_symbol(f.density().expression().as_view(), eta))
            .map(|(k, _)| *k)
            .collect();
        if !tagged.is_empty() {
            return Err(entry_error(
                name,
                format!(
                    "the Laurent coefficients {tagged:?} contain the evanescent tag eta; a coefficient is free of eta (its powers are the first component of the key (r, e))"
                ),
            ));
        }
        if let Some(coeffs) = &self.coefficients {
            if self.loop_order < 2 {
                return Err(entry_error(
                    name,
                    "only entries of loop order >= 2 carry a basis decomposition (the writer computes the order-1 coordinates itself)",
                ));
            }
            let ck: BTreeSet<_> = coeffs.keys().collect();
            let lk: BTreeSet<_> = self.laurent.keys().collect();
            if ck != lk {
                return Err(entry_error(
                    name,
                    format!(
                        "the decomposition must have exactly the Laurent keys {lk:?}, got {ck:?}"
                    ),
                ));
            }
            let d = heads().d;
            let with_d: Vec<_> = self
                .laurent
                .iter()
                .filter(|(_, f)| has_symbol(f.density().expression().as_view(), d))
                .map(|(k, _)| *k)
                .collect();
            if !with_d.is_empty() {
                return Err(entry_error(
                    name,
                    format!(
                        "the Laurent coefficients {with_d:?} contain d; a decomposition needs d-free coefficients"
                    ),
                ));
            }
            for (k, coords) in coeffs {
                for (n, c) in coords {
                    if n.is_empty() || !exact_number(c) {
                        return Err(entry_error(
                            name,
                            format!(
                                "key {k:?}, {n:?}: a coefficient is an exact rational, got {c}"
                            ),
                        ));
                    }
                }
            }
        }
        Ok(())
    }

    /// The keys, ascending.
    pub fn keys(&self) -> Vec<LaurentKey> {
        self.laurent.keys().copied().collect()
    }

    /// The distinct powers of `eps`, ascending (the oracle's `_powers`).
    pub fn powers(&self) -> Vec<i32> {
        let s: BTreeSet<i32> = self.laurent.keys().map(|k| k.1).collect();
        s.into_iter().collect()
    }

    /// `C_(r, e)` (zero if absent).
    pub fn coefficient(&self, key: LaurentKey) -> LocalFunctional {
        self.laurent.get(&key).cloned().unwrap_or_default()
    }

    /// The union of the leg classes of the coefficients, in canonical order
    /// (by the field order of the table, element by element).
    pub fn leg_classes(&self, fields: &FieldTable) -> Result<Vec<Vec<String>>, StoreError> {
        let mut found = BTreeSet::new();
        for f in self.laurent.values() {
            for c in f.leg_classes(fields)? {
                found.insert(c);
            }
        }
        let mut out: Vec<Vec<String>> = found.into_iter().collect();
        let order = |c: &Vec<String>| -> Vec<usize> {
            c.iter()
                .map(|x| fields.order(x).unwrap_or(usize::MAX))
                .collect()
        };
        out.sort_by_key(order);
        Ok(out)
    }

    /// The key window of the entry in a store of target `target`.
    pub fn window(&self, target: u32) -> KeyWindow {
        let keys = self.keys();
        let depth = (self.bookkeeping == Bookkeeping::B)
            .then(|| i64::from(target) - i64::from(self.loop_order));
        KeyWindow {
            loop_order: self.loop_order,
            r_max: keys.iter().map(|k| k.0).max().unwrap_or(0),
            e_min: keys.iter().map(|k| k.1).min().unwrap_or(0),
            e_max: keys.iter().map(|k| k.1).max().unwrap_or(0),
            depth,
        }
    }

    /// The keys of a bookkeeping-B\* entry against the window of target
    /// `target` (the oracle writer's `_check_window`): such an entry exists only
    /// for `T > L`; a remainder has keys `(n, 0)`, `n <= T - L`; an auxiliary
    /// entry `(r, -k)` with `1 <= k <= L` and `r - k <= T - L`.
    pub fn check_window(&self, target: u32) -> Result<(), StoreError> {
        if self.bookkeeping != Bookkeeping::B {
            return Ok(());
        }
        let depth = i64::from(target) - i64::from(self.loop_order);
        if depth < 1 {
            return Err(entry_error(
                &self.name,
                format!(
                    "a bookkeeping-B* entry of loop order {} exists only for a store target T > {} (the target is {target})",
                    self.loop_order, self.loop_order
                ),
            ));
        }
        let (bad, what): (Vec<LaurentKey>, String) = if self.vertex {
            (
                self.keys()
                    .into_iter()
                    .filter(|k| k.1 != 0 || i64::from(k.0) > depth)
                    .collect(),
                format!("(n, 0) with 0 <= n <= T - L = {depth}"),
            )
        } else {
            let l = i64::from(self.loop_order);
            (
                self.keys()
                    .into_iter()
                    .filter(|k| {
                        let kk = -i64::from(k.1);
                        !(1 <= kk && kk <= l && i64::from(k.0) - kk <= depth)
                    })
                    .collect(),
                format!(
                    "(r, -k) with 1 <= k <= {} and r - k <= T - L = {depth}",
                    self.loop_order
                ),
            )
        };
        if !bad.is_empty() {
            return Err(entry_error(
                &self.name,
                format!("keys {bad:?} outside the window of target {target}: {what}"),
            ));
        }
        Ok(())
    }

    fn to_json(&self, dialect: StoreDialect) -> Result<Json, StoreError> {
        if dialect == StoreDialect::Native && self.coefficients.is_some() {
            return Err(StoreError::Store(format!(
                "entry '{}': coefficient records are kept in the oracle's text only; the native format does not carry them (refused)",
                self.name
            )));
        }
        let mut o = Json::Object(vec![
            ("name".into(), Json::str(&self.name)),
            ("loop_order".into(), Json::Int(self.loop_order.into())),
            ("role".into(), Json::str(self.role.as_str())),
            ("description".into(), Json::str(&self.description)),
            (
                "laurent".into(),
                Json::Object(
                    self.laurent
                        .iter()
                        .map(|(k, f)| (key_text(*k), Json::Str(density_text(f.density(), dialect))))
                        .collect(),
                ),
            ),
        ]);
        if self.bookkeeping != Bookkeeping::Common {
            o.set("bookkeeping", Json::str(self.bookkeeping.as_str()));
        }
        if !self.vertex {
            o.set("vertex", Json::Bool(false));
        }
        if let Some(coeffs) = &self.coefficients {
            o.set(
                "coefficients",
                Json::Object(
                    coeffs
                        .iter()
                        .map(|(k, m)| {
                            (
                                key_text(*k),
                                Json::Object(
                                    m.iter().map(|(n, c)| (n.clone(), Json::str(c))).collect(),
                                ),
                            )
                        })
                        .collect(),
                ),
            );
        }
        Ok(o)
    }

    fn from_json(
        fields: &FieldTable,
        doc: &serde_json::Value,
        dialect: StoreDialect,
    ) -> Result<Self, StoreError> {
        let name = doc["name"]
            .as_str()
            .ok_or_else(|| StoreError::Json("entry without a name".into()))?;
        let json_err = |what: &str| StoreError::Json(format!("entry {name:?}: {what}"));
        let loop_order = doc["loop_order"]
            .as_u64()
            .and_then(|x| u32::try_from(x).ok())
            .ok_or_else(|| json_err("loop_order"))?;
        let role = doc["role"]
            .as_str()
            .and_then(Role::parse)
            .ok_or_else(|| json_err("role"))?;
        let mut laurent = BTreeMap::new();
        for (k, v) in doc["laurent"]
            .as_object()
            .ok_or_else(|| json_err("laurent"))?
        {
            let key = parse_key(k)?;
            let text = v
                .as_str()
                .ok_or_else(|| json_err("a coefficient is not a string"))?;
            laurent.insert(
                key,
                match dialect {
                    StoreDialect::Oracle => LocalFunctional::from_oracle(fields, text)?,
                    StoreDialect::Native => LocalFunctional::from_native(fields, text)?,
                },
            );
        }
        let vertex = match doc.get("vertex") {
            None => true,
            Some(serde_json::Value::Bool(b)) => *b,
            Some(_) => return Err(json_err("'vertex' is a JSON boolean")),
        };
        let bookkeeping = Bookkeeping::parse(
            doc.get("bookkeeping")
                .and_then(|x| x.as_str())
                .unwrap_or(""),
        )
        .ok_or_else(|| json_err("bookkeeping is '', 'A' or 'B'"))?;
        let coefficients = match doc.get("coefficients") {
            None => None,
            Some(_) if dialect == StoreDialect::Native => {
                return Err(json_err(
                    "coefficient records in a native store (the native format does not carry them)",
                ));
            }
            Some(c) => {
                let mut out = BTreeMap::new();
                for (k, coords) in c.as_object().ok_or_else(|| json_err("coefficients"))? {
                    let mut m = BTreeMap::new();
                    for (n, v) in coords.as_object().ok_or_else(|| json_err("coefficients"))? {
                        let text = v
                            .as_str()
                            .ok_or_else(|| json_err("a coefficient is not a string"))?;
                        let atom = parse_oracle_atom(text)
                            .map_err(|e| json_err(&format!("coefficient {n}: {e}")))?;
                        if !atom.is_zero() {
                            m.insert(n.clone(), text.to_owned());
                        }
                    }
                    out.insert(parse_key(k)?, m);
                }
                Some(out)
            }
        };
        let e = StoreEntry {
            name: name.to_owned(),
            loop_order,
            role,
            laurent,
            description: doc
                .get("description")
                .and_then(|x| x.as_str())
                .unwrap_or("")
                .to_owned(),
            bookkeeping,
            vertex,
            coefficients,
        };
        e.check()?;
        Ok(e)
    }
}

// ------------------------------------------------------------------------------------------ the store

/// The entries of all orders computed so far, in insertion order (names
/// unique), with the target `T`, the basis records the decompositions use and
/// the computed classes of every remainder entry.
#[derive(Clone, Debug, PartialEq)]
pub struct OrderStore {
    model: String,
    /// The symbol of a SYMBOLIC multiplicity of the model (`N_g` of `sm_ng`), written in the header after the
    /// model (`"generations"`); `None` (absent from the header) for every numeric model.
    generations: Option<String>,
    entries: Vec<StoreEntry>,
    target: u32,
    basis: Vec<BasisRecord>,
    remainder_classes: BTreeMap<String, Vec<Vec<String>>>,
    structural_zeros: Vec<StructuralZero>,
    driver_record: Option<serde_json::Value>,
    restoring_normalisation: BTreeMap<String, Normalisation>,
    restoring_rule: BTreeMap<String, String>,
    /// The provenance of the store: written by a step whose lower store rests on a rehearsal binding (or on
    /// any lower store), second in the header, read back and checked.
    provenance: Option<serde_json::Value>,
}

impl OrderStore {
    /// An empty store of the model `model` for the target `target >= 1`.
    pub fn new(model: &str, target: u32) -> Result<Self, StoreError> {
        if target < 1 {
            return Err(StoreError::Store(format!(
                "the target order of a store is an integer >= 1, got {target}"
            )));
        }
        Ok(Self {
            model: model.to_owned(),
            generations: None,
            entries: Vec::new(),
            target,
            basis: Vec::new(),
            remainder_classes: BTreeMap::new(),
            structural_zeros: Vec::new(),
            driver_record: None,
            restoring_normalisation: BTreeMap::new(),
            restoring_rule: BTreeMap::new(),
            provenance: None,
        })
    }

    /// The model name.
    pub fn model(&self) -> &str {
        &self.model
    }

    /// An empty store of `model` for the target `target`: [`Self::new`] with the symbol of a symbolic
    /// multiplicity (`generations`, in the header after the model; absent for a numeric model).
    ///
    /// # Errors
    ///
    /// As [`Self::new`].
    pub fn for_model(model: &Model, target: u32) -> Result<Self, StoreError> {
        Ok(Self::new(model.name(), target)?
            .with_generations(model.multiplicity().symbol().map(str::to_owned)))
    }

    /// The same store with the symbol of a symbolic multiplicity (`None`: a numeric model).
    pub fn with_generations(mut self, generations: Option<String>) -> Self {
        self.generations = generations;
        self
    }

    /// The symbol of a symbolic multiplicity of the store's model (`N_g`), `None` for a numeric model.
    pub fn generations(&self) -> Option<&str> {
        self.generations.as_deref()
    }

    /// The store's provenance: what its lower store rests on; `None` when not stated.
    pub fn provenance(&self) -> Option<&serde_json::Value> {
        self.provenance.as_ref()
    }

    /// States the store's provenance (written second in the header, read back and checked).
    pub fn set_provenance(&mut self, provenance: serde_json::Value) {
        self.provenance = Some(provenance);
    }

    /// The target order `T`.
    pub fn target(&self) -> u32 {
        self.target
    }

    /// The basis records, in the order they were added.
    pub fn basis(&self) -> &[BasisRecord] {
        &self.basis
    }

    /// Remainder entry -> the leg classes it was computed on (canonical).
    pub fn remainder_classes(&self) -> &BTreeMap<String, Vec<Vec<String>>> {
        &self.remainder_classes
    }

    /// Adds an entry (unique name; every basis name of its decomposition
    /// recorded first; its keys inside the window of the target).
    pub fn add(&mut self, entry: StoreEntry) -> Result<(), StoreError> {
        if self.entries.iter().any(|e| e.name == entry.name) {
            return Err(entry_error(&entry.name, "duplicate store entry"));
        }
        entry.check()?;
        if let Some(c) = &entry.coefficients {
            let missing: BTreeSet<&String> = c
                .values()
                .flat_map(|m| m.keys())
                .filter(|n| !self.basis.iter().any(|r| &r.name == *n))
                .collect();
            if !missing.is_empty() {
                return Err(entry_error(
                    &entry.name,
                    format!(
                        "the decomposition names elements the store's basis lacks: {missing:?} (add the basis records first)"
                    ),
                ));
            }
        }
        entry.check_window(self.target)?;
        self.entries.push(entry);
        Ok(())
    }

    /// Adds a basis record (an equal record again does nothing; another record
    /// under the same name or another name for the same definition is refused).
    pub fn add_basis(
        &mut self,
        record: BasisRecord,
        fields: &FieldTable,
    ) -> Result<(), StoreError> {
        if let Some(old) = self.basis.iter().find(|r| r.name == record.name) {
            if *old != record {
                return Err(basis_error(
                    &record.name,
                    "already recorded with another content",
                ));
            }
            return Ok(());
        }
        if let Some(same) = self
            .basis
            .iter()
            .find(|r| r.definition == record.definition)
        {
            return Err(basis_error(
                &record.name,
                format!("has the definition of {:?}", same.name),
            ));
        }
        record.check_fields(fields)?;
        self.basis.push(record);
        Ok(())
    }

    /// Records the leg classes on which the remainder entry `name` (bookkeeping
    /// B, a vertex) was computed, computed zeros included (the oracle's
    /// `record_classes`): each class a field multiset of at least two legs, of
    /// the entry's ghost number (1 for a breaking entry, else 0), without an
    /// antighost or auxiliary leg; stored canonically, no class twice.
    pub fn record_classes(
        &mut self,
        name: &str,
        classes: &[Vec<String>],
        fields: &FieldTable,
    ) -> Result<(), StoreError> {
        let out = self.canonical_classes(name, classes, fields)?;
        self.remainder_classes.insert(name.to_owned(), out);
        Ok(())
    }

    fn canonical_classes(
        &self,
        name: &str,
        classes: &[Vec<String>],
        fields: &FieldTable,
    ) -> Result<Vec<Vec<String>>, StoreError> {
        let err = |r: String| StoreError::Store(format!("remainder classes of {name:?}: {r}"));
        let entry = self
            .entry(name)
            .ok_or_else(|| err("no such store entry".into()))?;
        if entry.bookkeeping != Bookkeeping::B || !entry.vertex {
            return Err(err(
                "only a bookkeeping-B entry that is a vertex has them".into()
            ));
        }
        let ghost = i32::from(entry.role == Role::Breaking);
        let order = |x: &String| fields.order(x).unwrap_or(usize::MAX);
        let mut out = Vec::new();
        for cls in classes {
            if let Some(x) = cls.iter().find(|x| fields.get(x).is_none()) {
                return Err(err(format!("unknown field {x:?} in {cls:?}")));
            }
            if cls.len() < 2 {
                return Err(err(format!("a class has at least two legs: {cls:?}")));
            }
            if let Some(x) = cls.iter().find(|x| {
                matches!(
                    fields.get(x).map(|i| i.kind),
                    Some(FieldKind::Antighost | FieldKind::Auxiliary)
                )
            }) {
                return Err(err(format!(
                    "a class has no antighost or auxiliary leg: {x:?} in {cls:?}"
                )));
            }
            let g: i32 = cls
                .iter()
                .map(|x| fields.get(x).map_or(0, |i| i.ghost_number))
                .sum();
            if g != ghost {
                return Err(err(format!(
                    "the class {cls:?} has ghost number {g}, the entry ({}) {ghost}",
                    entry.role.as_str()
                )));
            }
            let mut c = cls.clone();
            c.sort_by_key(order);
            out.push(c);
        }
        let set: BTreeSet<&Vec<String>> = out.iter().collect();
        if set.len() != out.len() {
            return Err(err("a class is given twice".into()));
        }
        // every class of the entry with two legs or more and without an
        // antighost or auxiliary leg (those are the source images) is listed
        let missing: Vec<Vec<String>> = entry
            .leg_classes(fields)?
            .into_iter()
            .filter(|c| {
                c.len() >= 2
                    && !c.iter().any(|x| {
                        matches!(
                            fields.get(x).map(|i| i.kind),
                            Some(FieldKind::Antighost | FieldKind::Auxiliary)
                        )
                    })
            })
            .map(|mut c| {
                c.sort_by_key(order);
                c
            })
            .filter(|c| !set.contains(c))
            .collect();
        if !missing.is_empty() {
            return Err(err(format!(
                "classes of the entry missing from the list: {missing:?}"
            )));
        }
        out.sort_by_key(|c| (c.len(), c.iter().map(order).collect::<Vec<_>>()));
        Ok(out)
    }

    /// The entry of a name.
    pub fn entry(&self, name: &str) -> Option<&StoreEntry> {
        self.entries.iter().find(|e| e.name == name)
    }

    /// All entries, in insertion order.
    pub fn entries(&self) -> &[StoreEntry] {
        &self.entries
    }

    /// The entries with `loop_order <= max_loop_order` (all if `None`) and the
    /// given vertex flag (all if `None`), in insertion order.
    pub fn select(&self, max_loop_order: Option<u32>, vertex: Option<bool>) -> Vec<&StoreEntry> {
        self.entries
            .iter()
            .filter(|e| max_loop_order.is_none_or(|m| e.loop_order <= m))
            .filter(|e| vertex.is_none_or(|v| e.vertex == v))
            .collect()
    }

    /// The loop orders present, ascending.
    pub fn loop_orders(&self) -> Vec<u32> {
        let s: BTreeSet<u32> = self.entries.iter().map(|e| e.loop_order).collect();
        s.into_iter().collect()
    }

    /// The sum of the tree entries (the functional whose quadratic part gives
    /// the propagators).
    pub fn tree_action(&self) -> Result<LocalFunctional, StoreError> {
        let mut total = Density::zero();
        for e in self.entries.iter().filter(|e| e.role == Role::Tree) {
            total = &total + e.coefficient((0, 0)).density();
        }
        Ok(LocalFunctional::integrate(total)?)
    }

    /// The key windows of the entries (the header).
    pub fn windows(&self) -> Vec<(String, KeyWindow)> {
        self.entries
            .iter()
            .map(|e| (e.name.clone(), e.window(self.target)))
            .collect()
    }

    /// True if both stores have the same target, entries (names, orders, roles,
    /// bookkeeping, vertex flags, keys) and canonical densities, basis records
    /// and remainder classes. Compare only stores read in one process.
    pub fn same_values(&self, other: &OrderStore) -> bool {
        self.target == other.target
            && self.basis == other.basis
            && self.remainder_classes == other.remainder_classes
            && self.structural_zeros == other.structural_zeros
            && self.driver_record == other.driver_record
            && self.restoring_normalisation == other.restoring_normalisation
            && self.restoring_rule == other.restoring_rule
            && self.entries.len() == other.entries.len()
            && self.entries.iter().zip(&other.entries).all(|(a, b)| {
                a.name == b.name
                    && a.loop_order == b.loop_order
                    && a.role == b.role
                    && a.bookkeeping == b.bookkeeping
                    && a.vertex == b.vertex
                    && a.laurent == b.laurent
                    && a.coefficients == b.coefficients
            })
    }

    /// The header block: format, model, target and the key window of every
    /// entry (the oracle's dialect, [`STORE_FORMAT`]).
    pub fn header(&self) -> Json {
        self.header_in(StoreDialect::Oracle)
    }

    /// [`Self::header`] in `dialect` (its format tag and the texts of the one-leg parts).
    pub fn header_in(&self, dialect: StoreDialect) -> Json {
        let mut first = vec![("format".into(), Json::str(dialect.format()))];
        // the provenance second, on the first lines of the file
        if let Some(p) = &self.provenance {
            first.push(("provenance".into(), Json::from_serde(p)));
        }
        first.push(("model".into(), Json::str(&self.model)));
        // a symbolic multiplicity after the model (absent for every numeric model: their headers unchanged)
        if let Some(g) = &self.generations {
            first.push(("generations".into(), Json::str(g)));
        }
        first.extend([
            ("target".into(), Json::Int(self.target.into())),
            (
                "windows".into(),
                Json::Object(
                    self.windows()
                        .into_iter()
                        .map(|(n, w)| (n, w.to_json()))
                        .collect(),
                ),
            ),
        ]);
        let mut h = Json::Object(first);
        if !self.restoring_normalisation.is_empty() {
            h.set(
                "restoring_normalisation",
                Json::Object(
                    self.restoring_normalisation
                        .iter()
                        .map(|(e, n)| (e.clone(), n.to_json()))
                        .collect(),
                ),
            );
        }
        // the declared exact constants the entries carry, ONLY when there is one (orders 1 and 2 unchanged)
        let constants = self.constants();
        if !constants.is_empty() {
            h.set(
                "constants",
                Json::from_serde(&serde_json::Value::Array(
                    constants.iter().map(|d| d.json()).collect(),
                )),
            );
        }
        if !self.restoring_rule.is_empty() {
            h.set(
                "restoring_normalisation_rule",
                Json::Object(
                    self.restoring_rule
                        .iter()
                        .map(|(e, r)| (e.clone(), Json::str(r)))
                        .collect(),
                ),
            );
        }
        let one_leg = self.not_insertable_in(dialect);
        if !one_leg.is_empty() {
            h.set(
                "not_insertable_one_leg",
                Json::Object(
                    one_leg
                        .into_iter()
                        .map(|(entry, keys)| {
                            (
                                entry,
                                Json::Object(
                                    keys.into_iter()
                                        .map(|(k, text)| (key_text(k), Json::Str(text)))
                                        .collect(),
                                ),
                            )
                        })
                        .collect(),
                ),
            );
        }
        h
    }

    /// The declared exact constants the entries carry ([`crate::constants`]); the header lists them (name, kind,
    /// first order) when there is one.
    pub fn constants(&self) -> BTreeSet<&'static crate::constants::Declared> {
        self.entries
            .iter()
            .flat_map(|e| e.laurent.values())
            .flat_map(|f| crate::constants::in_store(f.density().expression()))
            .collect()
    }

    /// The parts of the bookkeeping-B* vertex entries on one-leg classes: never
    /// inserted (no graph can contain them; the writer does not write them),
    /// recorded in the header with their value: entry -> key -> the canonical
    /// text (oracle namespaces) of the one-leg monomials.
    pub fn not_insertable(&self) -> Vec<(String, Vec<(LaurentKey, String)>)> {
        self.not_insertable_in(StoreDialect::Oracle)
    }

    /// [`Self::not_insertable`] with the texts in the namespaces of `dialect`.
    pub fn not_insertable_in(&self, dialect: StoreDialect) -> Vec<(String, Vec<(LaurentKey, String)>)> {
        let occ = heads().occ;
        let mut out = Vec::new();
        for e in &self.entries {
            if e.bookkeeping != Bookkeeping::B || !e.vertex {
                continue;
            }
            let mut keys = Vec::new();
            for (k, f) in &e.laurent {
                let mut part = Atom::Zero;
                let expr = f.density().expression();
                let terms: Vec<AtomView> = match expr.as_view() {
                    AtomView::Add(a) => a.iter().collect(),
                    v => vec![v],
                };
                for t in terms {
                    let mut n = 0;
                    t.visitor(&mut |a| {
                        if let AtomView::Fun(fun) = a
                            && fun.get_symbol() == occ
                        {
                            n += 1;
                        }
                        true
                    });
                    if n == 1 {
                        part += t.to_owned();
                    }
                }
                if !part.is_zero() {
                    keys.push((*k, dialect.text(&part.to_canonical_string())));
                }
            }
            if !keys.is_empty() {
                out.push((e.name.clone(), keys));
            }
        }
        out
    }

    /// The structural-zero records (C10 (a')), each with its full admission record.
    pub fn structural_zeros(&self) -> &[StructuralZero] {
        &self.structural_zeros
    }

    /// Records that the ghost-number-0 classes of `E<L>` are zero by structure
    /// (C10 (a')), with the full admission record and the C12 witness that
    /// allow it (never a boolean). Refused: an invalid record
    /// ([`StructuralZero::problem`]: a failed admission, a missing or unclean
    /// witness, a witness without the orders `1..L`, a class twice, a one-leg
    /// class), a legacy (boolean) admission, an order whose `E<L>` is not a
    /// bookkeeping-B\* vertex entry of this store, and a second record of the
    /// same order.
    pub fn record_structural_zero(&mut self, zero: StructuralZero) -> Result<(), StoreError> {
        let name = format!("E{}", zero.order);
        let refuse = |why: String| {
            Err(StoreError::Store(format!(
                "structural zero of {name} on {:?}: {why}",
                zero.classes
            )))
        };
        if let Some(p) = zero.problem() {
            return refuse(p);
        }
        if zero
            .admission
            .as_ref()
            .is_none_or(AdmissionRecord::is_legacy)
        {
            return refuse("a bare boolean admission is not a record".into());
        }
        match self.entry(&name) {
            Some(e) if e.bookkeeping == Bookkeeping::B && e.vertex => {}
            Some(_) => {
                return refuse("only a bookkeeping-B entry that is a vertex has them".into());
            }
            None => return refuse("no such entry".into()),
        }
        if self.structural_zeros.iter().any(|z| z.order == zero.order) {
            return refuse("a second record of the same order".into());
        }
        self.structural_zeros.push(zero);
        Ok(())
    }

    /// `check_insertable`'s fingerprint test: every structural-zero record was
    /// admitted on the model in use.
    pub fn check_structural_zeros(&self, model_fingerprint: &str) -> Result<(), StoreError> {
        for z in &self.structural_zeros {
            let have = z.admission.as_ref().and_then(|a| a.fingerprint.as_deref());
            if have != Some(model_fingerprint) {
                return Err(StoreError::Store(format!(
                    "structural zero of E{} on {:?}: admitted on model {}, the model in use is {model_fingerprint}",
                    z.order,
                    z.classes,
                    have.unwrap_or("none")
                )));
            }
        }
        Ok(())
    }

    /// The store as the oracle's JSON plus the header (module docs).
    pub fn to_document(&self) -> Result<Json, StoreError> {
        self.to_document_in(StoreDialect::Oracle)
    }

    /// [`Self::to_document`] in `dialect`. The native format carries no basis record and no coefficient record
    /// (their texts are the oracle's): a store with one is refused, never written with oracle texts.
    pub fn to_document_in(&self, dialect: StoreDialect) -> Result<Json, StoreError> {
        for e in &self.entries {
            e.check_window(self.target)?;
        }
        if dialect == StoreDialect::Native && !self.basis.is_empty() {
            return Err(StoreError::Store(
                "basis records are kept in the oracle's text only; the native format does not carry them (refused)"
                    .into(),
            ));
        }
        let mut o = Json::object();
        o.set("header", self.header_in(dialect));
        if !self.basis.is_empty() {
            o.set(
                "basis",
                Json::Array(self.basis.iter().map(BasisRecord::to_json).collect()),
            );
        }
        o.set(
            "entries",
            Json::Array(
                self.entries
                    .iter()
                    .map(|e| e.to_json(dialect))
                    .collect::<Result<_, _>>()?,
            ),
        );
        if self.target != 1 {
            o.set("target", Json::Int(self.target.into()));
        }
        let classes: Vec<(String, Json)> = self
            .entries
            .iter()
            .filter_map(|e| {
                self.remainder_classes.get(&e.name).map(|cs| {
                    (
                        e.name.clone(),
                        Json::Array(
                            cs.iter()
                                .map(|c| Json::Array(c.iter().map(Json::str).collect()))
                                .collect(),
                        ),
                    )
                })
            })
            .collect();
        if !classes.is_empty() {
            o.set("remainder_classes", Json::Object(classes));
        }
        if let Some(r) = &self.driver_record {
            o.set("driver_record", Json::from_serde(r));
        }
        if !self.structural_zeros.is_empty() {
            o.set(
                "structural_zeros",
                Json::Array(
                    self.structural_zeros
                        .iter()
                        .map(|z| {
                            z.to_json()
                                .map(|v| Json::from_serde(&v))
                                .map_err(|e| StoreError::Store(e.to_string()))
                        })
                        .collect::<Result<_, _>>()?,
                ),
            );
        }
        Ok(o)
    }

    /// The JSON text (indent 1, ASCII, as the oracle writes stores).
    pub fn to_json(&self) -> Result<String, StoreError> {
        Ok(self.to_document()?.dumps(Some(1), true))
    }

    /// The JSON text of the NATIVE format ([`NATIVE_STORE_FORMAT`]), indent 1, ASCII.
    ///
    /// # Errors
    ///
    /// As [`Self::to_document_in`] (a basis or coefficient record is refused).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::store::{OrderStore, Role, StoreEntry, NATIVE_STORE_FORMAT};
    /// use feynkit_renorm::functional::LocalFunctional;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let s0 = LocalFunctional::from_native(model.fields(), "feynkit_renorm::{}::occ(0,feynkit_renorm_field::{}::gh_B)*feynkit_renorm::{}::occ(1,feynkit_renorm_field::{}::src_gh_B)")?;
    /// let mut store = OrderStore::new(model.name(), 1)?;
    /// store.add(StoreEntry::new("S0", 0, Role::Tree, [((0, 0), s0)], "toy")?)?;
    /// let text = store.to_native_json()?;
    /// assert!(text.contains(NATIVE_STORE_FORMAT) && !text.contains("hepkit_renorm"));
    /// let again = OrderStore::from_native_json(&model, &text)?;
    /// assert!(store.same_values(&again));
    /// // the oracle's form is no production input
    /// assert!(OrderStore::from_native_json(&model, &store.to_json()?).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn to_native_json(&self) -> Result<String, StoreError> {
        Ok(self
            .to_document_in(StoreDialect::Native)?
            .dumps(Some(1), true))
    }

    /// The store of a document of the NATIVE format only (the production reader): a document of the
    /// oracle's format (header [`STORE_FORMAT`] or none) is refused by name.
    ///
    /// # Errors
    ///
    /// Not the native format; as [`Self::from_json`].
    pub fn from_native_json(model: &Model, text: &str) -> Result<Self, StoreError> {
        let doc: serde_json::Value =
            serde_json::from_str(text).map_err(|e| StoreError::Json(e.to_string()))?;
        if StoreDialect::of_document(&doc)? != StoreDialect::Native {
            return Err(StoreError::Store(format!(
                "OracleFormatStore: a store of the oracle's format ({STORE_FORMAT} or no header) is read for cross-validation only, never as a production input (the native format is {NATIVE_STORE_FORMAT})"
            )));
        }
        Self::from_value(model, &doc)
    }

    /// The store of a JSON document of the oracle (no header), of this
    /// module (header checked against the entries and the target), or of the
    /// native format ([`NATIVE_STORE_FORMAT`], by its header).
    pub fn from_json(model: &Model, text: &str) -> Result<Self, StoreError> {
        let doc: serde_json::Value =
            serde_json::from_str(text).map_err(|e| StoreError::Json(e.to_string()))?;
        Self::from_value(model, &doc)
    }

    /// [`Self::from_json`] on a parsed document.
    pub fn from_value(model: &Model, doc: &serde_json::Value) -> Result<Self, StoreError> {
        let fields = model.fields();
        let dialect = StoreDialect::of_document(doc)?;
        let target = match doc.get("target") {
            None => 1,
            Some(t) => t
                .as_u64()
                .and_then(|t| u32::try_from(t).ok())
                .ok_or_else(|| {
                    StoreError::Store(format!("the target is an integer >= 1, got {t}"))
                })?,
        };
        let mut store = OrderStore::for_model(model, target)?;
        for d in doc
            .get("basis")
            .and_then(|b| b.as_array())
            .into_iter()
            .flatten()
        {
            store.add_basis(BasisRecord::from_json(d)?, fields)?;
        }
        for d in doc["entries"]
            .as_array()
            .ok_or_else(|| StoreError::Json("no entries".into()))?
        {
            store.add(StoreEntry::from_json(fields, d, dialect)?)?;
        }
        if let Some(rc) = doc.get("remainder_classes").and_then(|x| x.as_object()) {
            for (name, classes) in rc {
                let classes: Vec<Vec<String>> = classes
                    .as_array()
                    .ok_or_else(|| StoreError::Json(format!("remainder classes of {name}")))?
                    .iter()
                    .map(|c| {
                        c.as_array()
                            .map(|c| {
                                c.iter()
                                    .filter_map(|x| x.as_str().map(str::to_owned))
                                    .collect()
                            })
                            .unwrap_or_default()
                    })
                    .collect();
                store.record_classes(name, &classes, fields)?;
            }
        }
        if let Some(r) = doc.get("driver_record") {
            if !r.is_object() {
                return Err(StoreError::Json("driver_record is an object".into()));
            }
            store.driver_record = Some(r.clone());
        }
        if let Some(n) = doc
            .get("header")
            .and_then(|h| h.get("restoring_normalisation"))
        {
            let n = n.as_object().ok_or_else(|| {
                StoreError::Json(format!(
                    "the header's restoring_normalisation is an object: {n}"
                ))
            })?;
            for (entry, v) in n {
                store.set_restoring_normalisation(entry, Normalisation::from_json(v)?)?;
            }
        }
        if let Some(n) = doc
            .get("header")
            .and_then(|h| h.get("restoring_normalisation_rule"))
        {
            let n = n.as_object().ok_or_else(|| {
                StoreError::Json(format!(
                    "the header's restoring_normalisation_rule is an object: {n}"
                ))
            })?;
            for (entry, v) in n {
                let rule = v.as_str().ok_or_else(|| {
                    StoreError::Json(format!("restoring normalisation rule of {entry}: {v}"))
                })?;
                store.set_restoring_rule(entry, rule)?;
            }
        }
        if let Some(zs) = doc.get("structural_zeros").and_then(|x| x.as_array()) {
            for z in zs {
                store.record_structural_zero(
                    StructuralZero::from_store_json(z)
                        .map_err(|e| StoreError::Json(e.to_string()))?,
                )?;
            }
        }
        if dialect == StoreDialect::Native && !store.basis.is_empty() {
            return Err(StoreError::Store(
                "basis records in a native store (the native format does not carry them)".into(),
            ));
        }
        if let Some(h) = doc.get("header") {
            if let Some(p) = h.get("provenance") {
                store.provenance = Some(p.clone());
            }
            store.check_header(h, dialect)?;
        }
        Ok(store)
    }

    /// The header against the store: same format, model, target and windows.
    fn check_header(&self, h: &serde_json::Value, dialect: StoreDialect) -> Result<(), StoreError> {
        let mine = self.header_in(dialect).to_serde();
        let known = [
            "format",
            "model",
            "generations",
            "target",
            "windows",
            "not_insertable_one_leg",
            "restoring_normalisation",
            "constants",
            "restoring_normalisation_rule",
            "provenance",
        ];
        let obj = h
            .as_object()
            .ok_or_else(|| StoreError::Json(format!("the header is an object: {h}")))?;
        if let Some(k) = obj.keys().find(|k| !known.contains(&k.as_str())) {
            return Err(StoreError::Store(format!(
                "unknown header key {k:?} (known: {known:?})"
            )));
        }
        if h["format"] != mine["format"] {
            return Err(StoreError::Store(format!(
                "unknown header format {}",
                h["format"]
            )));
        }
        for k in [
            "model",
            "generations",
            "target",
            "windows",
            "not_insertable_one_leg",
            "restoring_normalisation",
            "constants",
            "restoring_normalisation_rule",
            "provenance",
        ] {
            if h[k] != mine[k] {
                return Err(StoreError::Store(format!(
                    "the header's {k} ({}) disagrees with the store ({})",
                    h[k], mine[k]
                )));
            }
        }
        Ok(())
    }
}

// ------------------------------------------------------------------------------------------ structural zeros

pub mod records;

pub use records::{ADMISSION_VERSION, AdmissionRecord, AdmissionRow, StructuralZero, TagWitness};

// ------------------------------------------------------------------------------------------ decompositions

/// The dimensions in which a stored decomposition is checked by default (the
/// evanescent fit dimensions of orders `>= 2`).
pub const DECOMPOSITION_DIMENSIONS: [usize; 3] = [6, 8, 10];

/// `F[rho -> rho~]` with `rho~^mu_a = rho^mu_a + d^mu wbar_a` for the gauge
/// source of every factor that has an antighost (the oracle's
/// `shift_gauge_sources`: `exp(delta) F`, `delta rho = d wbar` even; the
/// series terminates).
pub fn shift_gauge_sources(
    model: &Model,
    f: &LocalFunctional,
) -> Result<LocalFunctional, StoreError> {
    use crate::functional::{Derivation, FieldImage, Occurrence};
    let fields = model.fields();
    let mut images = BTreeMap::new();
    for factor in model.group().factors() {
        let name = factor.name();
        let Some(rho) = fields.get(name).and_then(|i| i.source.clone()) else {
            continue;
        };
        let agh = format!("agh_{name}");
        if fields.get(&agh).is_none() {
            continue;
        }
        let labels =
            crate::groups::builders::slot_labels(fields, &rho).map_err(FunctionalError::from)?;
        let (mu, adj) = (labels[0].clone(), labels[1..].to_vec());
        let density = Density::monomial(
            fields,
            Atom::num(1),
            vec![Occurrence::new(&agh, adj).with_derivatives(vec![mu])],
        )?;
        images.insert(rho, FieldImage { labels, density });
    }
    let delta = Derivation {
        parity: false,
        images,
    };
    let mut total = f.density().clone();
    let mut term = f.density().clone();
    let mut k = 1i64;
    loop {
        let next = delta.apply(fields, &term)?;
        term = next.scale(fields, &(Atom::num(1) / Atom::num(k)))?;
        if term.is_zero() {
            return Ok(LocalFunctional::integrate(total)?);
        }
        total = &total + &term;
        k += 1;
    }
}

impl StoreEntry {
    /// Checks `laurent[k] == (16 pi^2)^-L sum_alpha coefficients[k][alpha] Q_alpha` (coordinates in
    /// loop-factor units, as the writer's `check_stored` reads them; the oracle's
    /// `check_decomposition` omits the factor) for every key with the exact zero test of the
    /// difference in `dimensions` (each `>= 6`, one `>= 8`), `Q_alpha` the records of `basis`, each
    /// checked against the fields. A bookkeeping-B* remainder (a vertex) is a functional of `src_A~
    /// = src_A + d agh` stored through its classes without an antighost or auxiliary leg, while
    /// every basis element carries its antighost image: it is compared as `F[src_A -> src_A + d
    /// agh]` of those classes, and a class with an antighost or auxiliary leg that the entry holds
    /// itself must be exactly that image.
    pub fn check_decomposition(
        &self,
        model: &Model,
        basis: &[BasisRecord],
        dimensions: &[usize],
    ) -> Result<(), StoreError> {
        let mut dims = dimensions.to_vec();
        dims.sort_unstable();
        if dims.is_empty() || dims[0] < 6 || *dims.last().unwrap_or(&0) < 8 {
            return Err(StoreError::Store(format!(
                "a decomposition is checked in dimensions >= 6, one of them >= 8, got {dimensions:?}"
            )));
        }
        let Some(coeffs) = &self.coefficients else {
            return Err(entry_error(&self.name, "has no basis decomposition"));
        };
        let fields = model.fields();
        let remainder = self.bookkeeping == Bookkeeping::B && self.vertex;
        let differs = |key: &LaurentKey| {
            entry_error(
                &self.name,
                format!(
                    "the Laurent coefficient {key:?} differs from its decomposition on the basis{}",
                    if remainder {
                        " (compared in src_A~, GENERAL_BOOKKEEPING 2.2)"
                    } else {
                        ""
                    }
                ),
            )
        };
        let zero = |f: &LocalFunctional| -> Result<bool, StoreError> {
            let pi = Atom::var(Symbol::PI);
            let expr = f
                .density()
                .expression()
                .replace(pi.to_pattern())
                .with((Atom::num(7) / Atom::num(3)).to_pattern());
            let g = LocalFunctional::integrate(Density::from_expression(fields, &expr)?)?;
            // the one recorded zero decision of the crate: rule 1 on the object as delivered with
            // the caller's dimensions added (never fewer), two primes (rule 3), the exact reduction
            // against the dimensions; a decision the dimensions took alone is refused by name in
            // this check
            crate::orders::zero_in_check_in(
                model,
                &g,
                &dims,
                "store decomposition",
                &crate::orders::step_zero_fields(model),
            )
                .map_err(|e| StoreError::Store(e.to_string()))
        };
        for (key, coords) in coeffs {
            let mut total = Density::zero();
            for (name, c) in coords {
                let rec = basis.iter().find(|r| r.name == *name).ok_or_else(|| {
                    entry_error(
                        &self.name,
                        format!("the decomposition names {name:?}, which the basis lacks"),
                    )
                })?;
                rec.check_fields(fields)?;
                total = &total
                    + &rec
                        .functional(fields)?
                        .density()
                        .scale(fields, &parse_oracle_atom(c)?)?;
            }
            // the coordinates are in loop-factor units (the oracle's store and
            // writer docs: "exact rational coefficient in loop-factor units"),
            // the Laurent coefficients carry (16 pi^2)^-L: compare
            // laurent[k] == (16 pi^2)^-L sum_alpha c_alpha Q_alpha
            let units = (Atom::num(16) * Atom::var(Symbol::PI).pow(Atom::num(2)))
                .pow(Atom::num(-i64::from(self.loop_order)));
            let total = total.scale(fields, &units)?;
            let stored = self.coefficient(*key);
            let mut differences = Vec::new();
            if remainder {
                let (kept, held) = split_no_class_legs(fields, &stored)?;
                let image = shift_gauge_sources(model, &kept)?;
                differences.push(LocalFunctional::integrate(image.density() - &total)?);
                if !held.is_zero() {
                    let (_, image_held) = split_no_class_legs(fields, &image)?;
                    differences.push(LocalFunctional::integrate(
                        held.density() - image_held.density(),
                    )?);
                }
            } else {
                differences.push(LocalFunctional::integrate(stored.density() - &total)?);
            }
            for d in differences {
                if !zero(&d)? {
                    return Err(differs(key));
                }
            }
        }
        Ok(())
    }
}

/// `f` split into its monomials without and with an antighost or auxiliary leg.
fn split_no_class_legs(
    fields: &FieldTable,
    f: &LocalFunctional,
) -> Result<(LocalFunctional, LocalFunctional), StoreError> {
    let (mut kept, mut held) = (Vec::new(), Vec::new());
    for m in f.density().monomials()? {
        let bad = m.occurrences.iter().any(|o| {
            matches!(
                fields.get(&o.field).map(|i| i.kind),
                Some(FieldKind::Antighost | FieldKind::Auxiliary)
            )
        });
        if bad { held.push(m) } else { kept.push(m) }
    }
    Ok((
        LocalFunctional::integrate(Density::from_monomials(fields, kept)?)?,
        LocalFunctional::integrate(Density::from_monomials(fields, held)?)?,
    ))
}

impl OrderStore {
    /// [`StoreEntry::check_decomposition`] on the store's basis for every entry
    /// with a decomposition.
    pub fn check_decompositions(
        &self,
        model: &Model,
        dimensions: &[usize],
    ) -> Result<(), StoreError> {
        for e in &self.entries {
            if e.coefficients.is_some() {
                e.check_decomposition(model, &self.basis, dimensions)?;
            }
        }
        Ok(())
    }
}

// ------------------------------------------------------------------------------------------ class records

/// The status of a remainder class (the Python driver's `driver_record`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClassStatus {
    /// Fitted and verified in a dimension outside the fit dimensions.
    Verified,
    /// Fitted only.
    Unverified,
    /// A class of the tree side only.
    Exact,
}

impl ClassStatus {
    /// The driver's spelling.
    pub fn as_str(self) -> &'static str {
        match self {
            ClassStatus::Verified => "verified",
            ClassStatus::Unverified => "fitted, not verified",
            ClassStatus::Exact => "exact (tree side, no loop fit)",
        }
    }

    fn parse(text: &str) -> Option<Self> {
        Some(match text {
            "verified" => ClassStatus::Verified,
            "fitted, not verified" => ClassStatus::Unverified,
            "exact (tree side, no loop fit)" => ClassStatus::Exact,
            _ => return None,
        })
    }
}

/// The fit record of one remainder class.
#[derive(Clone, Debug, PartialEq)]
pub struct ClassRecord {
    /// The fingerprint dimensions of the fit.
    pub fit_dimensions: Vec<u32>,
    /// The verification dimension (never a fit dimension).
    pub verification_dimension: Option<u32>,
    /// The status.
    pub status: ClassStatus,
    /// The rule-1 record (`orders::DimensionRecord::to_json()`), when recorded.
    pub rule1: Option<serde_json::Value>,
}

/// The class records of a store by entry and class (sorted fields), as a
/// reader of a plain store passes them to [`crate::checks::check_insertable`].
pub type ClassRecords = BTreeMap<String, BTreeMap<Vec<String>, ClassRecord>>;

/// The one check of a class record for insertion at the next order, used by
/// [`OrderStore::check_insertable_records`] and by
/// [`crate::checks::check_insertable`]: the class has a record; its status is
/// verified or exact; a verified class has two or more fit dimensions and a
/// verification dimension outside them; and every class carries its complete
/// rule-1 record ([`ClassRecord::rule1_problem`]). `None`: insertable.
pub fn class_record_problem(rec: Option<&ClassRecord>) -> Option<String> {
    let Some(r) = rec else {
        return Some("not recorded".into());
    };
    match r.status {
        ClassStatus::Unverified => return Some("fitted, not verified".into()),
        ClassStatus::Exact => {}
        ClassStatus::Verified => {
            if r.fit_dimensions.len() < 2 {
                return Some(format!(
                    "fewer than two fit dimensions {:?} (rule 2)",
                    r.fit_dimensions
                ));
            }
            let Some(v) = r.verification_dimension else {
                return Some("verified without a verification dimension".into());
            };
            if r.fit_dimensions.contains(&v) {
                return Some(format!("verified in a fit dimension ({v})"));
            }
        }
    }
    r.rule1_problem()
}

impl ClassRecord {
    /// What is wrong with the rule-1 record (an entry is insertable only if
    /// every class carries it); `None` if it is complete. Fails closed: a
    /// missing record or field is a fault. Every record needs to be an object
    /// with `decided: true` and the record's status; a fitted record also needs
    /// its `fit` to be the record's fit dimensions (as sets) and its
    /// `verification` to hold the verification dimension.
    pub fn rule1_problem(&self) -> Option<String> {
        let Some(r) = &self.rule1 else {
            return Some("no rule-1 record (rule 1: every class carries it)".into());
        };
        let Some(obj) = r.as_object() else {
            return Some(format!("the rule-1 record is not an object: {r}"));
        };
        match obj.get("decided") {
            Some(serde_json::Value::Bool(true)) => {}
            Some(serde_json::Value::Bool(false)) => {
                return Some("rule 1: the verification dimensions do not decide every term".into());
            }
            other => return Some(format!("rule 1: no decision recorded ({other:?})")),
        }
        match obj.get("status").and_then(|s| s.as_str()) {
            Some(s) if s == self.status.as_str() => {}
            other => {
                return Some(format!(
                    "rule 1: status {other:?}, the record's {:?}",
                    self.status.as_str()
                ));
            }
        }
        // the bounds the record names (a set of maximal bounds, or the single bound of an older
        // record) must read; a set that the record's own dimensions do not decide is refused (checked
        // below for a fitted record)
        let bounds = match crate::orders::DimensionRecord::bounds_of(r) {
            Some(Err(e)) => return Some(e),
            Some(Ok(b)) => Some(b),
            None => None,
        };
        if self.status == ClassStatus::Exact {
            return None;
        }
        let dims = |k: &str| -> Option<Vec<u32>> {
            obj.get(k)?
                .as_array()?
                .iter()
                .map(|x| x.as_u64().and_then(|d| u32::try_from(d).ok()))
                .collect()
        };
        let Some(mut fit) = dims("fit") else {
            return Some("rule 1: no fit dimensions".into());
        };
        let mut own = self.fit_dimensions.clone();
        fit.sort_unstable();
        own.sort_unstable();
        if fit != own {
            return Some(format!(
                "rule 1: fit dimensions {fit:?}, the record's {own:?}"
            ));
        }
        let Some(verification) = dims("verification") else {
            return Some("rule 1: no verification dimensions".into());
        };
        // a record that names its set of maximal bounds ("bounds") is decided only if its
        // verification dimensions decide every element (the older single "h", "t" carries no
        // "hatted" and keeps its recorded decision)
        if obj.contains_key("bounds")
            && let Some(b) = &bounds
        {
            let all: Vec<usize> = verification.iter().map(|&d| d as usize).collect();
            if let Some(e) = b.iter().find(|e| !crate::orders::decides(&all, **e)) {
                return Some(format!(
                    "rule 1: the bound (h = {}, t = {}) of the record is not decided by its dimensions {verification:?}",
                    e.h, e.t
                ));
            }
        }
        match self.verification_dimension {
            Some(d) if verification.contains(&d) => None,
            Some(d) => Some(format!(
                "rule 1: the verification dimension {d} is not among {verification:?}"
            )),
            None => Some("rule 1: a fitted record without a verification dimension".into()),
        }
    }
}

/// The normalisation of a restoring solve (`DeltaS<L>`): strict, or relaxed
/// with the names of the relaxed conditions (`RestoringResult::flag()` of the restoring solve).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Normalisation {
    /// Every normalisation condition held.
    Strict,
    /// The fallback relaxed these conditions: another scheme.
    Relaxed(Vec<String>),
}

impl Normalisation {
    fn to_json(&self) -> Json {
        match self {
            Normalisation::Strict => Json::Object(vec![
                ("mode".into(), Json::str("strict")),
                ("relaxed".into(), Json::Array(vec![])),
            ]),
            Normalisation::Relaxed(r) => Json::Object(vec![
                ("mode".into(), Json::str("relaxed")),
                (
                    "relaxed".into(),
                    Json::Array(r.iter().map(Json::str).collect()),
                ),
            ]),
        }
    }

    fn from_json(v: &serde_json::Value) -> Result<Self, StoreError> {
        let relaxed: Vec<String> = v["relaxed"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|x| x.as_str().map(str::to_owned))
            .collect();
        match v["mode"].as_str() {
            Some("strict") => Ok(Normalisation::Strict),
            Some("relaxed") if !relaxed.is_empty() => Ok(Normalisation::Relaxed(relaxed)),
            _ => Err(StoreError::Json(format!("restoring normalisation: {v}"))),
        }
    }
}

impl OrderStore {
    /// The driver's block, kept as given (JSON).
    pub fn driver_record(&self) -> Option<&serde_json::Value> {
        self.driver_record.as_ref()
    }

    /// Replaces the driver's block (an object).
    pub fn set_driver_record(&mut self, record: serde_json::Value) -> Result<(), StoreError> {
        if !record.is_object() {
            return Err(StoreError::Json("driver_record is an object".into()));
        }
        self.driver_record = Some(record);
        Ok(())
    }

    /// The class name of the driver's block: the fields in the store's
    /// canonical order, joined by one space.
    pub fn class_name(class: &[String]) -> String {
        class.join(" ")
    }

    /// Records the zero decisions of order `order` in the run record
    /// (`driver_record.zero_decisions.<order>`: counts by rule and by refusal
    /// reason, each refusal of the exact decision named). The order loop and
    /// the driver write it for every order they match; a reader of the store
    /// sees every decision the dimensions took alone.
    ///
    /// # Errors
    ///
    /// [`StoreError::Json`] if the run record is not an object.
    pub fn set_zero_decisions(
        &mut self,
        order: u32,
        counts: &crate::dirac_basis::ZeroDecisionCounts,
    ) -> Result<(), StoreError> {
        let block = self
            .driver_record
            .get_or_insert_with(|| serde_json::json!({}));
        let all = block
            .as_object_mut()
            .ok_or_else(|| StoreError::Json("driver_record is an object".into()))?
            .entry("zero_decisions")
            .or_insert_with(|| serde_json::json!({}));
        all.as_object_mut()
            .ok_or_else(|| StoreError::Json("zero_decisions is an object".into()))?
            .insert(order.to_string(), counts.to_json());
        Ok(())
    }

    /// The library writer of the zero decisions: adds the decisions of a match
    /// result to those recorded for its order (the same selection of the rule,
    /// else refused) and returns the run report's lines of that order
    /// ([`crate::dirac_basis::ZeroDecisionCounts::report`]: every refusal of
    /// the exact decision by name). Every library path that writes a store from
    /// a match result calls it ([`crate::tree_side::FormedOrder::record`]); a
    /// caller writing the singular or pole result of an order calls it with
    /// that result.
    ///
    /// # Errors
    ///
    /// [`StoreError::Json`] for a record of another shape or another selection.
    pub fn record_match_decisions(
        &mut self,
        result: &dyn crate::dirac_basis::MatchDecisions,
    ) -> Result<Vec<String>, StoreError> {
        let order = result.decision_order();
        let mut all = self.zero_decisions(order)?.unwrap_or_default();
        all.merge(&result.zero_decision_counts())
            .map_err(|e| StoreError::Json(format!("order {order}: {e}")))?;
        self.set_zero_decisions(order, &all)?;
        Ok(all.report(order))
    }

    /// The zero decisions of order `order` in the run record (`None`: not
    /// recorded).
    ///
    /// # Errors
    ///
    /// [`StoreError::Json`] for a record of another shape.
    pub fn zero_decisions(
        &self,
        order: u32,
    ) -> Result<Option<crate::dirac_basis::ZeroDecisionCounts>, StoreError> {
        match self
            .driver_record
            .as_ref()
            .and_then(|r| r.get("zero_decisions"))
            .and_then(|z| z.get(order.to_string()))
        {
            None => Ok(None),
            Some(v) => crate::dirac_basis::ZeroDecisionCounts::from_json(v)
                .map(Some)
                .map_err(|e| StoreError::Json(e.to_string())),
        }
    }

    /// Records the fit record of a remainder class (`fits.<entry>.<class>`).
    pub fn set_class_record(
        &mut self,
        entry: &str,
        class: &[String],
        record: &ClassRecord,
    ) -> Result<(), StoreError> {
        if record
            .verification_dimension
            .is_some_and(|d| record.fit_dimensions.contains(&d))
        {
            return Err(StoreError::Store(format!(
                "class record of {entry} {class:?}: the verification dimension is a fit dimension"
            )));
        }
        let mut rec = serde_json::json!({
            "fit_dimensions": record.fit_dimensions,
            "verification_dimension": record.verification_dimension,
            "status": record.status.as_str(),
        });
        if let Some(r) = &record.rule1 {
            rec["rule1"] = r.clone();
        }
        if record.status == ClassStatus::Exact {
            // an exact class keeps its status and its rule-1 record (every class carries it)
            rec = serde_json::json!({ "status": record.status.as_str() });
            if let Some(r) = &record.rule1 {
                rec["rule1"] = r.clone();
            }
        }
        let block = self
            .driver_record
            .get_or_insert_with(|| serde_json::json!({}));
        let fits = block
            .as_object_mut()
            .expect("an object")
            .entry("fits")
            .or_insert_with(|| serde_json::json!({}));
        let per = fits
            .as_object_mut()
            .ok_or_else(|| StoreError::Json("fits is an object".into()))?
            .entry(entry)
            .or_insert_with(|| serde_json::json!({}));
        per.as_object_mut()
            .ok_or_else(|| StoreError::Json("fits entry is an object".into()))?
            .insert(Self::class_name(class), rec);
        Ok(())
    }

    /// The fit record of a remainder class (`None`: not recorded).
    pub fn class_record(
        &self,
        entry: &str,
        class: &[String],
    ) -> Result<Option<ClassRecord>, StoreError> {
        let Some(rec) = self
            .driver_record
            .as_ref()
            .and_then(|r| r.get("fits"))
            .and_then(|f| f.get(entry))
            .and_then(|e| e.get(Self::class_name(class)))
        else {
            return Ok(None);
        };
        let bad = |w: &str| {
            StoreError::Json(format!(
                "class record of {entry} {}: {w}: {rec}",
                Self::class_name(class)
            ))
        };
        let status = rec["status"]
            .as_str()
            .and_then(ClassStatus::parse)
            .ok_or_else(|| bad("status"))?;
        let rule1 = rec.get("rule1").cloned();
        if status == ClassStatus::Exact {
            return Ok(Some(ClassRecord {
                fit_dimensions: Vec::new(),
                verification_dimension: None,
                status,
                rule1,
            }));
        }
        let dim = |x: &serde_json::Value| x.as_u64().and_then(|d| u32::try_from(d).ok());
        let fit_dimensions: Vec<u32> = rec["fit_dimensions"]
            .as_array()
            .ok_or_else(|| bad("no fit dimensions"))?
            .iter()
            .map(|x| dim(x).ok_or_else(|| bad("a fit dimension is not an integer")))
            .collect::<Result<_, _>>()?;
        if fit_dimensions.len() < 2 {
            return Err(bad("fewer than two fit dimensions (rule 2)"));
        }
        let verification_dimension = match &rec["verification_dimension"] {
            serde_json::Value::Null => None,
            x => Some(dim(x).ok_or_else(|| bad("the verification dimension is not an integer"))?),
        };
        if status == ClassStatus::Verified && verification_dimension.is_none() {
            return Err(bad("verified without a verification dimension"));
        }
        Ok(Some(ClassRecord {
            fit_dimensions,
            verification_dimension,
            status,
            rule1,
        }))
    }

    /// Sets the normalisation of a restoring entry (header `restoring_normalisation`).
    pub fn set_restoring_normalisation(
        &mut self,
        entry: &str,
        n: Normalisation,
    ) -> Result<(), StoreError> {
        if self.entry(entry).is_none() {
            return Err(StoreError::Store(format!(
                "restoring normalisation of {entry:?}: no such entry"
            )));
        }
        self.restoring_normalisation.insert(entry.to_owned(), n);
        Ok(())
    }

    /// The normalisation of a restoring entry (`None`: not recorded).
    pub fn restoring_normalisation(&self, entry: &str) -> Option<&Normalisation> {
        self.restoring_normalisation.get(entry)
    }

    /// Names the normalisation rule a restoring entry was solved with (header
    /// `restoring_normalisation_rule`; at `L >= 2` the rule (N1)-(N4) when the caller gave none).
    ///
    /// # Errors
    ///
    /// No such entry; an empty rule.
    pub fn set_restoring_rule(&mut self, entry: &str, rule: &str) -> Result<(), StoreError> {
        if self.entry(entry).is_none() {
            return Err(StoreError::Store(format!(
                "restoring normalisation rule of {entry:?}: no such entry"
            )));
        }
        if rule.trim().is_empty() {
            return Err(StoreError::Store(format!(
                "restoring normalisation rule of {entry:?}: empty"
            )));
        }
        self.restoring_rule
            .insert(entry.to_owned(), rule.to_owned());
        Ok(())
    }

    /// The normalisation rule of a restoring entry (`None`: not recorded).
    pub fn restoring_rule(&self, entry: &str) -> Option<&str> {
        self.restoring_rule.get(entry).map(String::as_str)
    }

    /// Whether the remainders of this store may be inserted at the next order.
    /// Fails closed (a missing or malformed record is a refusal, never a pass):
    /// every bookkeeping-B\* vertex entry with a value has a class list
    /// (`remainder_classes`, which covers the entry's own classes); every listed
    /// class has a record ([`Self::class_record`]: status verified or exact; a
    /// fitted record has two or more integer fit dimensions, a verified one an
    /// integer verification dimension that is not a fit dimension) and its
    /// rule-1 record ([`ClassRecord::rule1_problem`]); no order
    /// has failed checks (`driver_record.failed_checks`); every restoring entry
    /// `DeltaS<L>` has its normalisation record, and (unless `allow_relaxed`)
    /// none is relaxed; every remainder holds every key `(n, 0)`, `0 <= n <= T - L`
    /// (a zero coefficient stored as zero). Refuses naming every entry and class
    /// at fault.
    pub fn check_insertable_records(&self, allow_relaxed: bool) -> Result<(), StoreError> {
        let mut bad = Vec::new();
        match self
            .driver_record
            .as_ref()
            .and_then(|r| r.get("failed_checks"))
        {
            None => {}
            Some(serde_json::Value::Object(per_order)) => {
                for (order, names) in per_order {
                    match names.as_array() {
                        Some(n) if n.is_empty() => {}
                        Some(n) => bad.push(format!(
                            "failed checks at order {order}: {}",
                            n.iter()
                                .map(|x| x.as_str().map_or_else(|| x.to_string(), str::to_owned))
                                .collect::<Vec<_>>()
                                .join(", ")
                        )),
                        None => bad.push(format!("failed checks at order {order}: {names}")),
                    }
                }
            }
            Some(other) => bad.push(format!("failed_checks is an object, got {other}")),
        }
        for e in &self.entries {
            if e.bookkeeping != Bookkeeping::B || !e.vertex {
                continue;
            }
            let Some(classes) = self.remainder_classes.get(&e.name) else {
                if e.laurent.values().any(|f| !f.is_zero()) {
                    bad.push(format!("{}: no class list (remainder_classes)", e.name));
                }
                continue;
            };
            // a remainder holds every key of its window, a zero coefficient stored as zero: one
            // shorter than `T - L` is refused (the header's windows are derived from the keys)
            let depth = i64::from(self.target) - i64::from(e.loop_order);
            let keys = e.keys();
            let missing: Vec<LaurentKey> = (0..=depth)
                .map(|n| (u32::try_from(n).unwrap_or(u32::MAX), 0))
                .filter(|k| !keys.contains(k))
                .collect();
            if !missing.is_empty() {
                bad.push(format!(
                    "{}: a remainder holds every key (n, 0) with 0 <= n <= T - L = {depth}; missing {missing:?}",
                    e.name
                ));
            }
            for class in classes {
                let rec = match self.class_record(&e.name, class) {
                    Ok(r) => r,
                    Err(err) => {
                        bad.push(err.to_string());
                        continue;
                    }
                };
                if let Some(p) = class_record_problem(rec.as_ref()) {
                    bad.push(format!("{} {}: {p}", e.name, Self::class_name(class)));
                }
            }
        }
        // a restoring entry without its normalisation record is refused: its
        // absence never means strict
        for e in &self.entries {
            let restoring = e
                .name
                .strip_prefix("DeltaS")
                .is_some_and(|l| !l.is_empty() && l.chars().all(|c| c.is_ascii_digit()));
            if restoring && !self.restoring_normalisation.contains_key(&e.name) {
                bad.push(format!(
                    "{}: no restoring normalisation recorded (header restoring_normalisation)",
                    e.name
                ));
            }
        }
        if !allow_relaxed {
            for (e, n) in &self.restoring_normalisation {
                if let Normalisation::Relaxed(r) = n {
                    bad.push(format!("{e}: relaxed normalisation ({})", r.join(", ")));
                }
            }
        }
        if bad.is_empty() {
            Ok(())
        } else {
            Err(StoreError::Store(format!(
                "not insertable: {}",
                bad.join("; ")
            )))
        }
    }
}
