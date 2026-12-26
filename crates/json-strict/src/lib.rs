//! The one strict JSON parse of the workspace.
//!
//! [`parse`], [`parse_bytes`] and [`parse_located`] run serde_json's own deserializer with ONE visitor and return a
//! [`serde_json::Value`]. Where they admit a text, the value is the one `serde_json::from_str::<Value>` (or
//! `serde_json::from_slice::<Value>`) returns, number for number. Besides everything serde_json refuses
//! ([`StrictKind::Syntax`]), they refuse:
//!
//! - a member name given twice in ONE object, at any depth ([`StrictKind::RepeatedMember`]). Names are compared after
//!   unescaping, as serde_json compares them, so `"\u0061"` and `"a"` are the same name. The refusal is made when the
//!   second name is read, before its value, and names the RFC 6901 pointer of the repeated member.
//! - a number whose `as_f64()` is not finite ([`StrictKind::NonFinite`]). With serde_json's present features a number
//!   such as `1e400` is already refused by serde_json itself ("number out of range", a [`StrictKind::Syntax`]
//!   refusal). The crate's own check (a walk over the parsed value, plus the visitor where it can give a position)
//!   holds whatever serde_json features are unified later.
//!   So the kind for an out-of-range number depends on the serde_json features the workspace unifies: `not_json`
//!   with the present features, `non_finite_number` if `arbitrary_precision` is ever unified. A caller pins no kind
//!   for such a number.
//!
//! There is no second tokenizer and no number parser here: every token is read by serde_json. [`parse_located`]
//! feeds the same deserializer one byte at a time and counts the bytes, so the visitor knows how far serde_json has
//! read when each value ends; that is how it gives byte ranges without scanning the text a second time.
//!
//! A [`StrictRefusal`] names no caller's refusal. A caller keeps its own name by mapping, for example
//! `json_strict::parse(text).map_err(|e| format!("MalformedClassRecord: not JSON: {e}"))`.

#![forbid(unsafe_code)]

use std::cell::{Cell, RefCell};
use std::fmt::{self, Write as _};
use std::io;
use std::ops::Range;
use std::sync::OnceLock;

use serde::Deserialize as _;
use serde::de::{self, DeserializeSeed, MapAccess, SeqAccess, Visitor};
use serde_json::{Map, Number, Value};

/// What a [`StrictRefusal`] refuses.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum StrictKind {
    /// Anything serde_json itself refuses: syntax, an unpaired surrogate, trailing characters, a number out of range,
    /// too deep a nesting, invalid UTF-8 (for [`parse_bytes`]). The message is serde_json's.
    Syntax,
    /// A member name given twice in one object, at any depth. [`StrictRefusal::path`] is the repeated member's
    /// pointer.
    RepeatedMember,
    /// A number whose `as_f64()` is not finite. [`StrictRefusal::path`] is the number's pointer.
    NonFinite,
}

impl StrictKind {
    /// The stable name of the kind: `not_json`, `duplicate_member` or `non_finite_number`.
    pub const fn name(self) -> &'static str {
        match self {
            StrictKind::Syntax => "not_json",
            StrictKind::RepeatedMember => "duplicate_member",
            StrictKind::NonFinite => "non_finite_number",
        }
    }
}

impl fmt::Display for StrictKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// Where serde_json's reader stood when the refusal was made, in serde_json's own convention
/// (`serde_json::Error::line` and `serde_json::Error::column`: the line is 1-based, the column counts bytes).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Location {
    pub line: usize,
    pub column: usize,
}

/// The refusal of [`parse`], [`parse_bytes`] and [`parse_located`].
#[derive(Debug)]
pub struct StrictRefusal {
    kind: StrictKind,
    path: Option<String>,
    member: Option<String>,
    location: Option<Location>,
    message: String,
    source: Option<serde_json::Error>,
}

impl StrictRefusal {
    /// The kind: syntax, repeated member or non-finite number.
    pub fn kind(&self) -> StrictKind {
        self.kind
    }

    /// The kind's stable name (see [`StrictKind::name`]).
    pub fn name(&self) -> &'static str {
        self.kind.name()
    }

    /// The RFC 6901 pointer of the repeated member or of the non-finite number. `None` for [`StrictKind::Syntax`].
    pub fn path(&self) -> Option<&str> {
        self.path.as_deref()
    }

    /// The repeated member's name, unescaped. `None` for the other kinds.
    pub fn member(&self) -> Option<&str> {
        self.member.as_deref()
    }

    /// Where serde_json's reader stood. `None` only for a non-finite number found by the walk over the finished
    /// value (a number the visitor could not see as such).
    pub fn location(&self) -> Option<Location> {
        self.location
    }
}

impl fmt::Display for StrictRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let path = self.path.as_deref().unwrap_or("");
        match self.kind {
            // serde_json's message already ends with its "at line L column C".
            StrictKind::Syntax => return write!(f, "not_json: {}", self.message),
            StrictKind::RepeatedMember => write!(
                f,
                "duplicate_member at {path:?}: the member {:?} occurs twice in one object",
                self.member.as_deref().unwrap_or("")
            )?,
            StrictKind::NonFinite => write!(f, "non_finite_number at {path:?}: the number is not finite")?,
        }
        if let Some(Location { line, column }) = self.location {
            write!(f, " at line {line} column {column}")?;
        }
        Ok(())
    }
}

impl std::error::Error for StrictRefusal {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.source.as_ref().map(|e| e as &(dyn std::error::Error + 'static))
    }
}

/// Parses `text` as `serde_json::from_str::<Value>` does, and refuses a repeated member name at any depth and a
/// non-finite number. A JSONL reader calls it once per line.
pub fn parse(text: &str) -> Result<Value, StrictRefusal> {
    Ctx::new(None).run(serde_json::Deserializer::from_str(text))
}

/// Parses `bytes` as `serde_json::from_slice::<Value>` does, and refuses a repeated member name at any depth and a
/// non-finite number.
pub fn parse_bytes(bytes: &[u8]) -> Result<Value, StrictRefusal> {
    Ctx::new(None).run(serde_json::Deserializer::from_slice(bytes))
}

/// Admits and refuses exactly as [`parse`] does and returns the same value, together with, for each requested
/// pointer, the byte range in `text` of that member's VALUE token (quotes included for a string, brackets included
/// for an object or an array; no surrounding whitespace). A pointer that does not resolve gives `None`.
///
/// Pointers are resolved as `serde_json::Value::pointer` resolves them: `""` is the whole document; otherwise the
/// pointer starts with `/`, `~1` stands for `/` and `~0` for `~`, and an array index is a decimal number without a
/// sign or a leading zero.
///
/// The value and the ranges come from ONE pass of the same visitor. A refusal is reported exactly as [`parse`]
/// reports it (kind, path, message and location): serde_json's byte reader counts a byte it has only peeked at in
/// its column where its str reader does not, so the refusal itself is taken from [`parse`].
///
/// If serde_json's `arbitrary_precision` feature is unified, an object whose first member is serde_json's number
/// token is read as that number (as serde_json reads it), and its range is the whole object. If `raw_value` is
/// unified, an object whose first member is serde_json's raw-value token is read as the value of the text it holds,
/// and its range is the whole object; pointers INSIDE that text give `None`.
pub fn parse_located(text: &str, pointers: &[&str]) -> Result<(Value, Vec<Option<Range<usize>>>), StrictRefusal> {
    let fed = Cell::new(0);
    let ctx = Ctx::new(Some(Locate::new(text.as_bytes(), &fed, pointers)));
    let feed = Feed { text: text.as_bytes(), fed: &fed };
    match ctx.run(serde_json::Deserializer::from_reader(feed)) {
        Ok(value) => {
            let ranges = ctx.locate.map(|locate| locate.found.into_inner()).unwrap_or_default();
            Ok((value, ranges))
        }
        Err(own) => Err(parse(text).err().unwrap_or(own)),
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The one visitor.

/// serde_json's own value visitor reads an object whose FIRST member has one of these names as a number
/// (`arbitrary_precision`) or as a raw value (`raw_value`) when that feature is on. The visitor does the same, so
/// that the two still agree if a feature is unified later; [`features`] finds out which are on.
const NUMBER_TOKEN: &str = "$serde_json::private::Number";
const RAW_VALUE_TOKEN: &str = "$serde_json::private::RawValue";

#[derive(Clone, Copy)]
struct Features {
    arbitrary_precision: bool,
    raw_value: bool,
}

fn features() -> Features {
    static FEATURES: OnceLock<Features> = OnceLock::new();
    *FEATURES.get_or_init(|| {
        let probe = |token: &str| {
            let text = format!("{{{}:\"1\"}}", Value::String(token.to_owned()));
            matches!(serde_json::from_str::<Value>(&text), Ok(Value::Number(_)))
        };
        Features { arbitrary_precision: probe(NUMBER_TOKEN), raw_value: probe(RAW_VALUE_TOKEN) }
    })
}

enum Seg {
    Key(String),
    Index(usize),
}

#[derive(Clone, Copy)]
enum SegRef<'a> {
    Key(&'a str),
    Index(usize),
}

impl Seg {
    fn borrowed(&self) -> SegRef<'_> {
        match self {
            Seg::Key(k) => SegRef::Key(k),
            Seg::Index(i) => SegRef::Index(*i),
        }
    }
}

/// RFC 6901: `""` for the root, then `/` and the token for each step, with `~` written `~0` and `/` written `~1`.
fn render<'a>(segs: impl IntoIterator<Item = SegRef<'a>>) -> String {
    let mut out = String::new();
    for seg in segs {
        out.push('/');
        match seg {
            SegRef::Key(key) => {
                for c in key.chars() {
                    match c {
                        '~' => out.push_str("~0"),
                        '/' => out.push_str("~1"),
                        c => out.push(c),
                    }
                }
            }
            SegRef::Index(i) => {
                let _ = write!(out, "{i}");
            }
        }
    }
    out
}

/// What the visitor refused, kept here because serde_json's error carries only a message.
struct Pending {
    kind: StrictKind,
    path: Option<String>,
    member: Option<String>,
    message: Option<String>,
}

struct Ctx<'t> {
    /// The steps from the root to the value being read.
    path: RefCell<Vec<Seg>>,
    pending: RefCell<Option<Pending>>,
    features: Features,
    locate: Option<Locate<'t>>,
    /// How the value just read arrived: `true` after a number token (serde_json may have peeked at the byte after
    /// it), `false` after anything else, a token object included. Set by every visitor method, read by `end_of`.
    number_ended: Cell<bool>,
}

impl<'t> Ctx<'t> {
    fn new(locate: Option<Locate<'t>>) -> Self {
        Ctx {
            path: RefCell::new(Vec::new()),
            pending: RefCell::new(None),
            features: features(),
            locate,
            number_ended: Cell::new(false),
        }
    }

    fn pointer_here(&self, member: Option<&str>) -> String {
        let path = self.path.borrow();
        render(path.iter().map(Seg::borrowed).chain(member.map(SegRef::Key)))
    }

    fn set_pending(&self, pending: Pending) {
        let mut slot = self.pending.borrow_mut();
        if slot.is_none() {
            *slot = Some(pending);
        }
    }

    /// The same steps as `serde_json::from_str`: deserialize, then `end()` (nothing but whitespace may follow).
    fn run<'de, R: serde_json::de::Read<'de>>(
        &self,
        mut de: serde_json::Deserializer<R>,
    ) -> Result<Value, StrictRefusal> {
        let read = (|| -> Result<Value, serde_json::Error> {
            let value = Strict { ctx: self }.deserialize(&mut de)?;
            if let Some(locate) = &self.locate {
                locate.record(&[], locate.skip_ws(0)..locate.end_of(self.number_ended.get()));
            }
            de.end()?;
            Ok(value)
        })();
        let value = read.map_err(|e| self.refusal(e))?;
        check_finite(&value)?;
        Ok(value)
    }

    fn refusal(&self, error: serde_json::Error) -> StrictRefusal {
        // serde_json puts its reader's position on every error, the visitor's included.
        let location = (error.line() > 0).then(|| Location { line: error.line(), column: error.column() });
        match self.pending.borrow_mut().take() {
            Some(p) => StrictRefusal {
                kind: p.kind,
                path: p.path,
                member: p.member,
                location,
                message: p.message.unwrap_or_default(),
                source: None,
            },
            None => StrictRefusal {
                kind: StrictKind::Syntax,
                path: None,
                member: None,
                location,
                message: error.to_string(),
                source: Some(error),
            },
        }
    }
}

#[derive(Clone, Copy)]
struct Strict<'c, 't> {
    ctx: &'c Ctx<'t>,
}

impl Strict<'_, '_> {
    /// Records how the value now being returned arrived (see `Ctx::number_ended`).
    fn ended(self, number: bool) {
        self.ctx.number_ended.set(number);
    }

    fn refuse<E: de::Error>(self, kind: StrictKind, member: Option<String>) -> E {
        let path = self.ctx.pointer_here(member.as_deref());
        let text = format!("{} at {path:?}", kind.name());
        self.ctx.set_pending(Pending { kind, path: Some(path), member, message: None });
        E::custom(text)
    }

    /// A raw value's text (only with serde_json's `raw_value` feature) is parsed by the same strict parse; its
    /// refusal keeps its kind, and its path is put under the member that held it.
    fn refuse_inner<E: de::Error>(self, inner: StrictRefusal) -> E {
        let here = self.ctx.pointer_here(None);
        let text = inner.to_string();
        let message = (inner.kind == StrictKind::Syntax).then(|| inner.message.clone());
        let path = inner.path.map(|p| here + &p);
        self.ctx.set_pending(Pending { kind: inner.kind, path, member: inner.member, message });
        E::custom(text)
    }
}

fn finite(number: &Number) -> bool {
    number.as_f64().is_some_and(f64::is_finite)
}

impl<'de> DeserializeSeed<'de> for Strict<'_, '_> {
    type Value = Value;

    fn deserialize<D: de::Deserializer<'de>>(self, deserializer: D) -> Result<Value, D::Error> {
        deserializer.deserialize_any(self)
    }
}

/// Each method builds what serde_json's own value visitor builds (serde_json 1.0.154, `value/de.rs`), except that
/// a repeated member name and a non-finite number are refused.
impl<'de> Visitor<'de> for Strict<'_, '_> {
    type Value = Value;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("any valid JSON value")
    }

    fn visit_bool<E>(self, v: bool) -> Result<Value, E> {
        self.ended(false);
        Ok(Value::Bool(v))
    }

    fn visit_i64<E>(self, v: i64) -> Result<Value, E> {
        self.ended(true);
        Ok(Value::Number(v.into()))
    }

    fn visit_i128<E: de::Error>(self, v: i128) -> Result<Value, E> {
        self.ended(true);
        Number::deserialize(de::value::I128Deserializer::<E>::new(v)).map(Value::Number)
    }

    fn visit_u64<E>(self, v: u64) -> Result<Value, E> {
        self.ended(true);
        Ok(Value::Number(v.into()))
    }

    fn visit_u128<E: de::Error>(self, v: u128) -> Result<Value, E> {
        self.ended(true);
        Number::deserialize(de::value::U128Deserializer::<E>::new(v)).map(Value::Number)
    }

    /// serde_json's own visitor turns a non-finite f64 into `null`; here it is refused.
    fn visit_f64<E: de::Error>(self, v: f64) -> Result<Value, E> {
        self.ended(true);
        match Number::from_f64(v) {
            Some(number) => Ok(Value::Number(number)),
            None => Err(self.refuse(StrictKind::NonFinite, None)),
        }
    }

    fn visit_str<E>(self, v: &str) -> Result<Value, E> {
        self.ended(false);
        Ok(Value::String(v.to_owned()))
    }

    fn visit_string<E>(self, v: String) -> Result<Value, E> {
        self.ended(false);
        Ok(Value::String(v))
    }

    fn visit_none<E>(self) -> Result<Value, E> {
        self.ended(false);
        Ok(Value::Null)
    }

    fn visit_some<D: de::Deserializer<'de>>(self, deserializer: D) -> Result<Value, D::Error> {
        self.deserialize(deserializer)
    }

    fn visit_unit<E>(self) -> Result<Value, E> {
        self.ended(false);
        Ok(Value::Null)
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Value, A::Error> {
        let ctx = self.ctx;
        let mut items = Vec::new();
        // Where the previous element ended; at first, just after `[` (serde_json has read it and nothing more).
        let mut cursor = ctx.locate.as_ref().map(Locate::fed);
        loop {
            ctx.path.borrow_mut().push(Seg::Index(items.len()));
            let Some(item) = seq.next_element_seed(self)? else {
                ctx.path.borrow_mut().pop();
                break;
            };
            if let (Some(locate), Some(at)) = (&ctx.locate, cursor) {
                let range = locate.after(at, b',')..locate.end_of(ctx.number_ended.get());
                cursor = Some(range.end);
                locate.record(&ctx.path.borrow(), range);
            }
            ctx.path.borrow_mut().pop();
            items.push(item);
        }
        self.ended(false);
        Ok(Value::Array(items))
    }

    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Value, A::Error> {
        let ctx = self.ctx;
        let mut members = Map::new();
        let mut first = true;
        // serde_json hands its own parsed number (arbitrary_precision) to the visitor as a one-member map that reads
        // nothing more; a token object written in the text is read from the text. Only the second moves the feed.
        let fed_at_entry = ctx.locate.as_ref().map(Locate::fed);
        while let Some(name) = map.next_key::<String>()? {
            if std::mem::take(&mut first) {
                let literal = ctx.locate.as_ref().map(Locate::fed) != fed_at_entry;
                if ctx.features.arbitrary_precision && name == NUMBER_TOKEN {
                    let digits: String = map.next_value()?;
                    let number: Number = digits.parse().map_err(<A::Error as de::Error>::custom)?;
                    if !finite(&number) {
                        return Err(self.refuse(StrictKind::NonFinite, None));
                    }
                    // A number token may be followed by a peeked byte; a token object ends at its `}`.
                    self.ended(!literal);
                    return Ok(Value::Number(number));
                }
                if ctx.features.raw_value && name == RAW_VALUE_TOKEN {
                    let inner: String = map.next_value()?;
                    let value = parse(&inner).map_err(|refusal| self.refuse_inner(refusal))?;
                    self.ended(false);
                    return Ok(value);
                }
            }
            // The members already read are the names seen in this object.
            if members.contains_key(&name) {
                return Err(self.refuse(StrictKind::RepeatedMember, Some(name)));
            }
            // serde_json has read the name up to its closing quote, and nothing more.
            let start = ctx.locate.as_ref().map(|locate| locate.after(locate.fed(), b':'));
            ctx.path.borrow_mut().push(Seg::Key(name));
            let value = map.next_value_seed(self)?;
            if let (Some(locate), Some(start)) = (&ctx.locate, start) {
                locate.record(&ctx.path.borrow(), start..locate.end_of(ctx.number_ended.get()));
            }
            let Some(Seg::Key(name)) = ctx.path.borrow_mut().pop() else {
                unreachable!("the member pushed above");
            };
            members.insert(name, value);
        }
        self.ended(false);
        Ok(Value::Object(members))
    }
}

/// The crate's own non-finite check: a walk over the finished value. With serde_json's present features it never
/// finds one (serde_json refuses such a number first); it is the guarantee if features change.
fn check_finite(value: &Value) -> Result<(), StrictRefusal> {
    let mut path = Vec::new();
    if non_finite_at(value, &mut path) {
        return Err(StrictRefusal {
            kind: StrictKind::NonFinite,
            path: Some(render(path.iter().copied())),
            member: None,
            location: None,
            message: String::new(),
            source: None,
        });
    }
    Ok(())
}

fn non_finite_at<'v>(value: &'v Value, path: &mut Vec<SegRef<'v>>) -> bool {
    let step = |seg: SegRef<'v>, child: &'v Value, path: &mut Vec<SegRef<'v>>| {
        path.push(seg);
        let found = non_finite_at(child, path);
        if !found {
            path.pop();
        }
        found
    };
    match value {
        Value::Number(number) => !finite(number),
        Value::Array(items) => items.iter().enumerate().any(|(i, item)| step(SegRef::Index(i), item, path)),
        Value::Object(members) => members.iter().any(|(key, item)| step(SegRef::Key(key), item, path)),
        _ => false,
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Byte ranges for `parse_located`.

/// Hands the text to serde_json ONE byte per read, so `fed` is always the number of bytes serde_json has taken.
struct Feed<'t> {
    text: &'t [u8],
    fed: &'t Cell<usize>,
}

impl io::Read for Feed<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let at = self.fed.get();
        match (buf.first_mut(), self.text.get(at)) {
            (Some(slot), Some(&byte)) => {
                *slot = byte;
                self.fed.set(at + 1);
                Ok(1)
            }
            _ => Ok(0),
        }
    }
}

struct Locate<'t> {
    text: &'t [u8],
    fed: &'t Cell<usize>,
    /// The requested pointers as tokens; `None` for one that can never resolve (it neither is `""` nor starts with
    /// `/`).
    wanted: Vec<Option<Vec<String>>>,
    found: RefCell<Vec<Option<Range<usize>>>>,
}

impl<'t> Locate<'t> {
    fn new(text: &'t [u8], fed: &'t Cell<usize>, pointers: &[&str]) -> Self {
        Locate {
            text,
            fed,
            wanted: pointers.iter().map(|p| tokens(p)).collect(),
            found: RefCell::new(vec![None; pointers.len()]),
        }
    }

    fn fed(&self) -> usize {
        self.fed.get()
    }

    /// JSON whitespace only (RFC 8259: space, tab, line feed, carriage return), as serde_json skips it.
    fn skip_ws(&self, mut at: usize) -> usize {
        while matches!(self.text.get(at), Some(b' ' | b'\t' | b'\n' | b'\r')) {
            at += 1;
        }
        at
    }

    /// From the end of a token: whitespace, the separator if it is there, whitespace. serde_json has already
    /// checked these bytes when the value after them was admitted.
    fn after(&self, at: usize, separator: u8) -> usize {
        let at = self.skip_ws(at);
        let at = if self.text.get(at) == Some(&separator) { at + 1 } else { at };
        self.skip_ws(at)
    }

    /// Where the value just read ends. After a number token serde_json has peeked at the byte that ends it (unless
    /// the text ended there); every other value, a token object included, ends exactly where serde_json stopped
    /// reading. `number_ended` says how the value ARRIVED (set by the visitor), not what it became.
    fn end_of(&self, number_ended: bool) -> usize {
        let fed = self.fed.get();
        let peeked =
            number_ended && fed > 0 && !matches!(self.text[fed - 1], b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E');
        if peeked { fed - 1 } else { fed }
    }

    fn record(&self, path: &[Seg], range: Range<usize>) {
        let mut found = self.found.borrow_mut();
        for (slot, wanted) in found.iter_mut().zip(&self.wanted) {
            if wanted.as_deref().is_some_and(|tokens| same_path(path, tokens)) {
                *slot = Some(range.clone());
            }
        }
    }
}

/// The tokens of a pointer, exactly as `serde_json::Value::pointer` splits and unescapes them.
fn tokens(pointer: &str) -> Option<Vec<String>> {
    if pointer.is_empty() {
        return Some(Vec::new());
    }
    if !pointer.starts_with('/') {
        return None;
    }
    Some(pointer.split('/').skip(1).map(|t| t.replace("~1", "/").replace("~0", "~")).collect())
}

/// An array index, exactly as `serde_json::Value::pointer` reads one.
fn parse_index(token: &str) -> Option<usize> {
    if token.starts_with('+') || (token.starts_with('0') && token.len() != 1) {
        return None;
    }
    token.parse().ok()
}

fn same_path(path: &[Seg], tokens: &[String]) -> bool {
    path.len() == tokens.len()
        && path.iter().zip(tokens).all(|(seg, token)| match seg {
            Seg::Key(key) => key == token,
            Seg::Index(i) => parse_index(token) == Some(*i),
        })
}

#[cfg(test)]
mod tests {
    //! The crate's own non-finite check, driven by deserializers that can hand over an infinite f64. serde_json's
    //! parser cannot, with this build's features: it refuses `1e400` itself (see `tests/strict.rs`).
    use super::*;
    use serde::de::IntoDeserializer;
    use serde::de::value::{Error as ValueError, MapDeserializer, SeqDeserializer};

    fn drive<'de, D: de::Deserializer<'de, Error = ValueError>>(deserializer: D) -> StrictRefusal {
        let ctx = Ctx::new(None);
        let error = Strict { ctx: &ctx }.deserialize(deserializer).unwrap_err();
        let pending = ctx.pending.borrow_mut().take().expect("the visitor recorded its refusal");
        assert_eq!(error.to_string(), format!("{} at {:?}", pending.kind.name(), pending.path.as_deref().unwrap()));
        StrictRefusal {
            kind: pending.kind,
            path: pending.path,
            member: pending.member,
            location: None,
            message: String::new(),
            source: None,
        }
    }

    #[test]
    fn the_visitor_refuses_an_infinite_f64_with_its_path() {
        let top = drive(f64::INFINITY.into_deserializer());
        assert_eq!((top.kind(), top.path()), (StrictKind::NonFinite, Some("")));
        assert_eq!(top.to_string(), "non_finite_number at \"\": the number is not finite");

        let nested = drive(MapDeserializer::new(vec![("ok", 1.5f64), ("x~/y", f64::NEG_INFINITY)].into_iter()));
        assert_eq!((nested.kind(), nested.path()), (StrictKind::NonFinite, Some("/x~0~1y")));

        let in_array = drive(SeqDeserializer::new(vec![0.0f64, 2.0, f64::NAN].into_iter()));
        assert_eq!((in_array.kind(), in_array.path()), (StrictKind::NonFinite, Some("/2")));
    }

    #[test]
    fn the_visitor_refuses_a_repeated_name_from_any_deserializer() {
        let refusal = drive(MapDeserializer::new(vec![("a", 1u64), ("b", 2), ("a", 3)].into_iter()));
        assert_eq!((refusal.kind(), refusal.path(), refusal.member()), (StrictKind::RepeatedMember, Some("/a"), Some("a")));
    }

    #[test]
    fn the_walk_finds_no_non_finite_number_in_a_value_serde_json_can_hold() {
        let value: Value = serde_json::json!({"a": [f64::MAX, f64::MIN, f64::MIN_POSITIVE, u64::MAX, i64::MIN]});
        assert!(check_finite(&value).is_ok());
        // With this build's serde_json a Number cannot hold a non-finite value at all.
        assert!(Number::from_f64(f64::INFINITY).is_none() && Number::from_f64(f64::NAN).is_none());
    }

    #[test]
    fn pointers_render_and_split_as_rfc_6901_and_serde_json_do() {
        let segs = [Seg::Key("a/b".into()), Seg::Key("m~n".into()), Seg::Index(3), Seg::Key(String::new())];
        let pointer = render(segs.iter().map(Seg::borrowed));
        assert_eq!(pointer, "/a~1b/m~0n/3/");
        assert_eq!(tokens(&pointer).unwrap(), vec!["a/b", "m~n", "3", ""]);
        assert_eq!(tokens("/~01").unwrap(), vec!["~1"]);
        assert_eq!(tokens(""), Some(vec![]));
        assert_eq!(tokens("a"), None);
        assert_eq!([parse_index("0"), parse_index("10"), parse_index("01"), parse_index("+1"), parse_index("-")], [
            Some(0),
            Some(10),
            None,
            None,
            None
        ]);
    }
}
