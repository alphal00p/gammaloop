//! The capture file formats of the stages (sections 3.6, 5.1 and 5.2 of the
//! design): `vakint.p-lowered.v2` (capture 1, a text header, a deflated
//! LEB128 body and a blake3 digest line, plus a line-per-row text twin),
//! `vakint.p-reduced.v2` (capture 2, a text header and a deflated text body
//! of RustRed's native terminals and coefficients in `d`) and
//! `vakint.p-series.v2` (capture 3, text).
//!
//! Writes are byte-stable across processes: contexts, channels, bases and
//! entries are written in the canonical order (canonical strings, not Atom
//! `Ord`, which follows the symbol registration order of the process), and
//! dispositions sorted (equal records kept: one per leaf of merged captures).
//! Every header carries a `remnant_mode` line ([`StageHeader::remnant_mode`]).
//! Readers refuse with [`StageError::Damaged`] (naming the line, field or
//! body byte) or, for the library and families lines,
//! [`StageError::Incompatible`].

use std::collections::{BTreeMap, BTreeSet};
use std::io::{Read, Write};
use std::str::FromStr;

use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use super::*;
use crate::rustred_evaluation::p_data::PLibraryHandle;

const LOWERED_SCHEMA: &str = "vakint.p-lowered.v2";
const REDUCED_SCHEMA: &str = "vakint.p-reduced.v2";
const SERIES_SCHEMA: &str = "vakint.p-series.v2";

/// `None` of an optional order in the binary body (`cut`, `truncate`,
/// `exact_through`), as the design spells it.
const NONE_ORDER: i64 = i64::MIN;

/// An optional order as the binary body writes it (astra-impl-10 finding 7):
/// `i64::MIN` is the reserved spelling of `None`, so a PRESENT order of that
/// value (a valid bound in memory, e.g. a record certified through
/// `i64::MIN + 2` of two loops) would be read back as absent — it is refused
/// before anything is written; the format is unchanged.
fn encode_order(order: Option<i64>, field: &str) -> Result<i64, StageError> {
    match order {
        Some(NONE_ORDER) => Err(StageError::Invalid(format!(
            "the {field} order {NONE_ORDER} is the binary format's reserved spelling of an absent order: \
             the capture cannot be written"
        ))),
        order => Ok(order.unwrap_or(NONE_ORDER)),
    }
}

fn damaged(location: impl Into<String>, detail: impl Into<String>) -> StageError {
    StageError::Damaged {
        location: location.into(),
        detail: detail.into(),
    }
}

fn io_error(error: std::io::Error) -> StageError {
    StageError::Invalid(format!("capture i/o: {error}"))
}

// ------------------------------------------------------------ text escapes

/// A free text field on one line: `\`, newline, carriage return, tab and `=`
/// escaped.
fn escape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for c in text.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            '=' => out.push_str("\\="),
            other => out.push(other),
        }
    }
    out
}

fn unescape(text: &str) -> Option<String> {
    let mut out = String::with_capacity(text.len());
    let mut chars = text.chars();
    while let Some(c) = chars.next() {
        if c != '\\' {
            out.push(c);
            continue;
        }
        out.push(match chars.next()? {
            '\\' => '\\',
            'n' => '\n',
            'r' => '\r',
            't' => '\t',
            '=' => '=',
            _ => return None,
        });
    }
    Some(out)
}

// ------------------------------------------------------------ header

/// The header lines of every format (section 3.6), after the schema line.
fn header_lines(schema: &str, header: &StageHeader) -> String {
    let mut text = format!(
        "schema {schema}\nsemantics {}\nlibrary {}\nlibrary_source {}\nfamilies {}\nepsilon {}\nmu_r_sq {}\n\
         normalization {}\ndot_notation {}\nzero_prune {}\nfold {}\nfinalizer {}\nremnant_mode {}\ninput_validity {}\nvakint {}\n",
        header.semantics,
        header.library,
        escape(&header.library_source),
        header.families,
        escape(&header.epsilon),
        escape(&header.mu_r_sq),
        escape(&header.normalization),
        header.dot_notation,
        header.zero_prune,
        header.fold,
        header.finalizer,
        escape(&header.remnant_mode),
        header.input_validity,
        escape(&header.vakint),
    );
    for (key, value) in &header.provenance {
        text.push_str(&format!("provenance {}={}\n", escape(key), escape(value)));
    }
    for (name, tensor) in &header.tensors {
        text.push_str(&format!(
            "tensor {} {}\n",
            escape(name),
            escape(&tensor.to_canonical_string())
        ));
    }
    for (name, scalar) in &header.scalars {
        text.push_str(&format!(
            "scalar {} {} {}\n",
            escape(name),
            scalar.exact_through,
            escape(&scalar.value.to_canonical_string())
        ));
    }
    text.push_str(&format!("origin {}\n", escape(&header.origin)));
    text
}

/// The `key value` lines of a header up to (not including) the first line
/// whose key is in `stop`; returns them with the line numbers and the index
/// of the stop line.
struct HeaderText<'a> {
    single: BTreeMap<&'a str, (usize, &'a str)>,
    provenance: Vec<(usize, &'a str)>,
    tensors: Vec<(usize, &'a str)>,
    scalars: Vec<(usize, &'a str)>,
}

impl<'a> HeaderText<'a> {
    fn parse(lines: &[&'a str], schema: &str, extra: &[&str]) -> Result<Self, StageError> {
        let first = lines.first().copied().unwrap_or_default();
        if let Some(old) = schema
            .strip_suffix(".v2")
            .map(|stem| format!("schema {stem}.v1"))
            .filter(|old| first == old)
        {
            return Err(damaged(
                "line 1",
                format!(
                    "{old:?}: a file written before the depth certificates of 2026-11-26 \
                     (precision witnesses that survive cancellation, stated input validity); \
                     its depth cannot be certified, re-lower its inputs ({schema} expected)"
                ),
            ));
        }
        if first != format!("schema {schema}") {
            return Err(damaged(
                "line 1",
                format!("schema {first:?}, expected {schema}"),
            ));
        }
        let keys = [
            "semantics",
            "library",
            "library_source",
            "families",
            "epsilon",
            "mu_r_sq",
            "normalization",
            "dot_notation",
            "zero_prune",
            "fold",
            "finalizer",
            "remnant_mode",
            "input_validity",
            "vakint",
            "origin",
        ];
        let mut single = BTreeMap::new();
        let mut provenance = Vec::new();
        let mut tensors = Vec::new();
        let mut scalars = Vec::new();
        for (index, line) in lines.iter().enumerate().skip(1) {
            let (key, value) = line.split_once(' ').unwrap_or((line, ""));
            if key == "provenance" {
                provenance.push((index + 1, value));
            } else if key == "tensor" {
                tensors.push((index + 1, value));
            } else if key == "scalar" {
                scalars.push((index + 1, value));
            } else if keys.contains(&key) || extra.contains(&key) {
                if single.insert(key, (index + 1, value)).is_some() {
                    return Err(damaged(
                        format!("line {}", index + 1),
                        format!("repeated header key {key}"),
                    ));
                }
            } else {
                return Err(damaged(
                    format!("line {}", index + 1),
                    format!("unknown header key {key:?}"),
                ));
            }
        }
        for key in keys {
            if !single.contains_key(key) {
                return Err(damaged("header", format!("missing header key {key}")));
            }
        }
        let header = Self {
            single,
            provenance,
            tensors,
            scalars,
        };
        let (line, semantics) = header.get("semantics")?;
        if semantics != STAGE_SEMANTICS {
            return Err(damaged(
                format!("line {line}"),
                format!("semantics {semantics:?}, expected {STAGE_SEMANTICS}"),
            ));
        }
        Ok(header)
    }

    fn get(&self, key: &str) -> Result<(usize, &'a str), StageError> {
        self.single
            .get(key)
            .copied()
            .ok_or_else(|| damaged("header", format!("missing header key {key}")))
    }

    fn text(&self, key: &str) -> Result<String, StageError> {
        let (line, value) = self.get(key)?;
        unescape(value)
            .ok_or_else(|| damaged(format!("line {line}"), format!("bad escape in {key}")))
    }

    /// The header (without presentations and library handle).
    fn header(&self) -> Result<StageHeader, StageError> {
        let (line, dot) = self.get("dot_notation")?;
        let dot_notation = match dot {
            "true" => true,
            "false" => false,
            other => {
                return Err(damaged(
                    format!("line {line}"),
                    format!("dot_notation {other:?}"),
                ));
            }
        };
        let mut provenance = BTreeMap::new();
        for (line, value) in &self.provenance {
            let bad = || damaged(format!("line {line}"), "bad provenance line");
            // The key's `=` is escaped: split at the first bare `=`.
            let mut split = None;
            let mut escaped = false;
            for (index, c) in value.char_indices() {
                match c {
                    '\\' if !escaped => escaped = true,
                    '=' if !escaped => {
                        split = Some(index);
                        break;
                    }
                    _ => escaped = false,
                }
            }
            let split = split.ok_or_else(bad)?;
            let key = unescape(&value[..split]).ok_or_else(bad)?;
            let value = unescape(&value[split + 1..]).ok_or_else(bad)?;
            provenance.insert(key, value);
        }
        let mut tensors = BTreeMap::new();
        for (line, value) in &self.tensors {
            let bad = |detail: String| damaged(format!("line {line}"), detail);
            let (name, tensor) = value
                .split_once(' ')
                .ok_or_else(|| bad("bad tensor line".to_owned()))?;
            let name = unescape(name).ok_or_else(|| bad("bad tensor name".to_owned()))?;
            let tensor = unescape(tensor).ok_or_else(|| bad("bad tensor".to_owned()))?;
            let tensor = parse_stage_atom(&tensor)
                .map_err(|error| bad(format!("tensor {name}: {error}")))?;
            if tensors.insert(name.clone(), tensor).is_some() {
                return Err(bad(format!("repeated tensor {name}")));
            }
        }
        let mut scalars = BTreeMap::new();
        for (line, value) in &self.scalars {
            let bad = |detail: String| damaged(format!("line {line}"), detail);
            let mut parts = value.splitn(3, ' ');
            let (Some(name), Some(exact), Some(scalar)) = (parts.next(), parts.next(), parts.next()) else {
                return Err(bad("bad scalar line".to_owned()));
            };
            let name = unescape(name).ok_or_else(|| bad("bad scalar name".to_owned()))?;
            let exact_through = exact.parse::<i64>().map_err(|_| bad(format!("scalar {name}: bad exact-through order")))?;
            let scalar = unescape(scalar).ok_or_else(|| bad("bad scalar".to_owned()))?;
            let value = parse_stage_atom(&scalar).map_err(|error| bad(format!("scalar {name}: {error}")))?;
            if scalars.insert(name.clone(), super::OpaqueScalar { value, exact_through }).is_some() {
                return Err(bad(format!("repeated scalar {name}")));
            }
        }
        Ok(StageHeader {
            library: self.get("library")?.1.to_owned(),
            library_source: self.text("library_source")?,
            families: self.get("families")?.1.to_owned(),
            presentations: BTreeMap::new(),
            semantics: self.get("semantics")?.1.to_owned(),
            epsilon: self.text("epsilon")?,
            mu_r_sq: self.text("mu_r_sq")?,
            normalization: self.text("normalization")?,
            dot_notation,
            zero_prune: self.get("zero_prune")?.1.to_owned(),
            fold: self.get("fold")?.1.to_owned(),
            finalizer: self.get("finalizer")?.1.to_owned(),
            remnant_mode: self.text("remnant_mode")?,
            input_validity: {
                let (line, spelling) = self.get("input_validity")?;
                if ![INPUTS_UNSTATED, INPUTS_CERTIFIED, INPUTS_EXACT].contains(&spelling) {
                    return Err(damaged(
                        format!("line {line}"),
                        format!("input_validity {spelling:?}"),
                    ));
                }
                spelling.to_owned()
            },
            vakint: self.text("vakint")?,
            provenance,
            tensors,
            scalars,
            origin: self.text("origin")?,
            handle: LibraryRef(None),
        })
    }
}

/// Bind a read header to the loaded library: `Incompatible` when the
/// library identity or the families hash differ; then the presentation
/// table and the handle are the loaded library's.
fn bind_library(
    vakint: &Vakint,
    header: &mut StageHeader,
) -> Result<Arc<PLibraryHandle>, StageError> {
    let handle = vakint.p_library()?;
    let identity = handle.library.identity();
    if identity != header.library {
        return Err(StageError::Incompatible {
            field: "library",
            left: header.library.clone(),
            right: identity,
        });
    }
    let source = handle.source()?;
    if source != header.library_source {
        return Err(StageError::Incompatible {
            field: "library_source",
            left: header.library_source.clone(),
            right: source,
        });
    }
    let (families, presentations) = library_tables(&handle)?;
    if families != header.families {
        return Err(StageError::Incompatible {
            field: "families",
            left: header.families.clone(),
            right: families,
        });
    }
    header.presentations = presentations;
    header.handle = LibraryRef(Some(Arc::clone(&handle)));
    Ok(handle)
}

/// Presentation id → (family index, arity) of every top of the library.
fn library_presentations(
    handle: &PLibraryHandle,
) -> Result<BTreeMap<u32, (usize, usize)>, StageError> {
    let mut table = BTreeMap::new();
    for index in 0..super::super::P_FAMILIES.len() {
        if handle.holds(index) {
            let top = handle.top(index)?;
            table.insert(top.presentation.0, (index, top.arity));
        }
    }
    // Every other presentation of the library (the ε-shifted families of
    // analytic line markers, lane-stages/ep, and the presentations of their
    // DAG nodes): family code EPS_FAMILY, bound to the library by the header's
    // identity and content source.
    for presentation in handle.library.presentations() {
        table
            .entry(presentation.id.0)
            .or_insert((EPS_FAMILY, presentation.slots.len()));
    }
    Ok(table)
}

/// The family code of a presentation that is no top (an ε-shifted family of
/// the library) in a capture body.
pub(crate) const EPS_FAMILY: usize = u32::MAX as usize;



/// The exact-algebra limits of the codec (they bound work, not values).
fn exact_limits() -> rustred::algebra::ExactAlgebraLimits {
    VakintSettings::default()
        .rustred_application_options
        .reduction_limits
        .exact_algebra
}

// ------------------------------------------------------------ codes

fn reason_code(reason: RemnantReason) -> u8 {
    match reason {
        RemnantReason::Local => 0,
        RemnantReason::Forcer => 1,
        RemnantReason::Analytic => 2,
    }
}

fn reason_from(code: u64) -> Option<RemnantReason> {
    Some(match code {
        0 => RemnantReason::Local,
        1 => RemnantReason::Forcer,
        2 => RemnantReason::Analytic,
        _ => return None,
    })
}

fn outcome_code(outcome: Outcome) -> (u8, u8) {
    match outcome {
        Outcome::Rows => (0, 0),
        Outcome::Remnant(reason) => (1, reason_code(reason)),
        Outcome::Zero(reason) => (
            2,
            match reason {
                ZeroReason::ZeroInput => 0,
                ZeroReason::Scaleless => 1,
                ZeroReason::EmptyForcerInput => 2,
            },
        ),
    }
}

fn outcome_from(outcome: u64, reason: u64) -> Option<Outcome> {
    Some(match (outcome, reason) {
        (0, 0) => Outcome::Rows,
        (1, reason) => Outcome::Remnant(reason_from(reason)?),
        (2, 0) => Outcome::Zero(ZeroReason::ZeroInput),
        (2, 1) => Outcome::Zero(ZeroReason::Scaleless),
        (2, 2) => Outcome::Zero(ZeroReason::EmptyForcerInput),
        _ => return None,
    })
}

/// A disposition as one tab-separated line (text formats).
fn disposition_line(leaf: &Disposition) -> String {
    let (outcome, reason) = outcome_code(leaf.outcome);
    let optional = |value: Option<u32>| value.map_or("-".to_owned(), |value| value.to_string());
    format!(
        "disposition\t{}\t{}\t{}\t{}\t{outcome}\t{reason}\t{}\t{}\n",
        escape(&leaf.origin),
        leaf.path.input,
        optional(leaf.path.part),
        optional(leaf.path.term),
        leaf.via_ordinary
            .as_ref()
            .map_or("-".to_owned(), |via| format!("+{}", escape(via))),
        escape(&leaf.detail)
    )
}

fn parse_disposition(location: &str, fields: &[&str]) -> Result<Disposition, StageError> {
    let bad = |what: &str| damaged(location, format!("bad disposition {what}"));
    if fields.len() != 8 {
        return Err(bad("field count"));
    }
    let optional = |text: &str| -> Result<Option<u32>, StageError> {
        if text == "-" {
            Ok(None)
        } else {
            text.parse().map(Some).map_err(|_| bad("path"))
        }
    };
    let outcome = outcome_from(
        fields[4].parse().map_err(|_| bad("outcome"))?,
        fields[5].parse().map_err(|_| bad("reason"))?,
    )
    .ok_or_else(|| damaged(location, "unknown outcome or reason code"))?;
    Ok(Disposition {
        origin: unescape(fields[0]).ok_or_else(|| bad("origin"))?,
        path: InputPath {
            input: fields[1].parse().map_err(|_| bad("input"))?,
            part: optional(fields[2])?,
            term: optional(fields[3])?,
        },
        outcome,
        via_ordinary: match fields[6] {
            "-" => None,
            via => Some(
                via.strip_prefix('+')
                    .and_then(unescape)
                    .ok_or_else(|| bad("via_ordinary"))?,
            ),
        },
        detail: unescape(fields[7]).ok_or_else(|| bad("detail"))?,
    })
}

/// Remnant dispositions must be sorted (equal records are leaves of merged
/// captures, one each), never `Rows`, and `counts[r]` must be the number of
/// `Remnant(r)` dispositions ([`Remnant::check_counts`]).
fn check_dispositions(location: &str, remnant: &Remnant) -> Result<(), StageError> {
    for (index, pair) in remnant.dispositions.windows(2).enumerate() {
        if pair[0] > pair[1] {
            return Err(damaged(
                location,
                format!("dispositions {index} and {} are unsorted", index + 1),
            ));
        }
    }
    remnant
        .check_counts()
        .map_err(|detail| damaged(location, detail))
}

fn parse_atom(location: &str, text: &str) -> Result<Atom, StageError> {
    parse_stage_atom(text)
        .map_err(|error| damaged(location, format!("cannot parse {text:.80}: {error}")))
}

fn parse_rational(location: &str, text: &str) -> Result<Rational, StageError> {
    let bad = || damaged(location, format!("bad rational {text:?}"));
    let (numerator, denominator) = text.split_once('/').unwrap_or((text, "1"));
    let numerator = Integer::from_str(numerator).map_err(|_| bad())?;
    let denominator = Integer::from_str(denominator).map_err(|_| bad())?;
    if denominator.is_zero() || denominator.is_negative() {
        return Err(bad());
    }
    Ok(Rational::from((numerator, denominator)))
}

fn parse_order(location: &str, text: &str) -> Result<Option<i64>, StageError> {
    if text == "none" {
        Ok(None)
    } else {
        text.parse()
            .map(Some)
            .map_err(|_| damaged(location, format!("bad order {text:?}")))
    }
}

fn order_text(order: Option<i64>) -> String {
    order.map_or("none".to_owned(), |order| order.to_string())
}

/// Precision witnesses as `loops:order,...` (`order` = `none` for exact
/// inputs), in ascending loop count.
fn witness_text(witnesses: &Witnesses) -> String {
    witnesses
        .iter()
        .map(|(loops, order)| format!("{loops}:{}", order_text(*order)))
        .collect::<Vec<_>>()
        .join(",")
}

/// The witnesses of [`witness_text`]: `Damaged` on a malformed entry, a
/// repeated or descending loop count, or a loop count above the p-integral
/// registry's top loop count.
fn parse_witnesses(location: &str, text: &str) -> Result<Witnesses, StageError> {
    let mut witnesses = Witnesses::new();
    for entry in text.split(',').filter(|entry| !entry.is_empty()) {
        let bad = || damaged(location, format!("bad precision witness {entry:?}"));
        let (loops, order) = entry.split_once(':').ok_or_else(bad)?;
        let loops: usize = loops.parse().map_err(|_| bad())?;
        if loops > *crate::p_integral::P_INTEGRAL_LOOP_COUNTS.end()
            || witnesses
                .keys()
                .next_back()
                .is_some_and(|last| *last >= loops)
        {
            return Err(bad());
        }
        witnesses.insert(loops, parse_order(location, order)?);
    }
    Ok(witnesses)
}

/// The read invariants of a context's witnesses: every channel's loop count
/// is a witness (the writer writes [`LoweredGroup::effective_witnesses`]),
/// a lifted context's witnesses lie in `cut..=5`, and a context without
/// channels has a witness.
fn check_witnesses<'a>(
    location: &str,
    context: &TerminalContext,
    witnesses: &Witnesses,
    channel_loops: impl Iterator<Item = &'a usize>,
) -> Result<(), StageError> {
    let mut any = false;
    for loops in channel_loops {
        any = true;
        if !witnesses.contains_key(loops) {
            return Err(damaged(
                location,
                format!("a channel of {loops} loops without a precision witness"),
            ));
        }
    }
    if !any && witnesses.is_empty() {
        return Err(damaged(location, "a context without channels or witnesses"));
    }
    if let Some(cut) = context.cut_loops
        && let Some(loops) = witnesses.keys().find(|loops| **loops < cut as usize)
    {
        return Err(damaged(
            location,
            format!("a witness of {loops} loops in a context of {cut} cut loops"),
        ));
    }
    Ok(())
}

/// A context as tab-separated fields: `closure <momentum> <mass²> <power>`
/// or `plain - - -`, then head, cut (`-1` for `None`), extra, shift.
fn context_fields(context: &TerminalContext) -> String {
    let finalizer = match &context.finalizer {
        Finalizer::Closure {
            momentum,
            mass_squared,
            power,
        } => format!(
            "closure\t{}\t{}\t{power}",
            momentum.to_canonical_string(),
            mass_squared.to_canonical_string()
        ),
        Finalizer::Plain => "plain\t-\t-\t-".to_owned(),
    };
    format!(
        "{finalizer}\t{}\t{}\t{}\t{}",
        context.head.to_canonical_string(),
        context.cut_loops.map_or(-1, i64::from),
        context.eps_power,
        context.radial_shift
    )
}

fn parse_context(location: &str, fields: &[&str]) -> Result<TerminalContext, StageError> {
    let bad = |what: &str| damaged(location, format!("bad context {what}"));
    if fields.len() != 8 {
        return Err(bad("field count"));
    }
    let finalizer = match fields[0] {
        "closure" => Finalizer::Closure {
            momentum: parse_atom(location, fields[1])?,
            mass_squared: parse_atom(location, fields[2])?,
            power: fields[3].parse().map_err(|_| bad("power"))?,
        },
        "plain" => Finalizer::Plain,
        _ => return Err(bad("kind")),
    };
    let cut: i64 = fields[5].parse().map_err(|_| bad("cut"))?;
    let context = TerminalContext {
        finalizer,
        head: parse_atom(location, fields[4])?,
        cut_loops: match cut {
            -1 => None,
            cut => Some(u32::try_from(cut).map_err(|_| bad("cut"))?),
        },
        eps_power: fields[6].parse().map_err(|_| bad("extra"))?,
        radial_shift: fields[7].parse().map_err(|_| bad("shift"))?,
    };
    context
        .validate()
        .map_err(|error| damaged(location, error.to_string()))?;
    Ok(context)
}

// ------------------------------------------------------------ binary body

#[derive(Default)]
struct Encoder {
    bytes: Vec<u8>,
}

impl Encoder {
    fn unsigned(&mut self, mut value: u64) {
        loop {
            let byte = (value & 0x7f) as u8;
            value >>= 7;
            if value == 0 {
                self.bytes.push(byte);
                return;
            }
            self.bytes.push(byte | 0x80);
        }
    }

    fn signed(&mut self, value: i64) {
        self.unsigned(((value << 1) ^ (value >> 63)) as u64);
    }

    fn string(&mut self, text: &str) {
        self.unsigned(text.len() as u64);
        self.bytes.extend_from_slice(text.as_bytes());
    }

    /// Tag 0: an integer (zigzag); 1: numerator (zigzag) and denominator;
    /// 2: numerator and denominator as decimal strings.
    fn rational(&mut self, value: &Rational) {
        let numerator = value.numerator_ref().to_i64();
        let denominator = value.denominator_ref().to_i64();
        match (numerator, denominator) {
            (Some(numerator), Some(1)) => {
                self.bytes.push(0);
                self.signed(numerator);
            }
            (Some(numerator), Some(denominator)) => {
                self.bytes.push(1);
                self.signed(numerator);
                self.unsigned(denominator as u64);
            }
            _ => {
                self.bytes.push(2);
                self.string(&value.numerator_ref().to_string());
                self.string(&value.denominator_ref().to_string());
            }
        }
    }
}

struct Decoder<'a> {
    bytes: &'a [u8],
    position: usize,
}

impl<'a> Decoder<'a> {
    fn damaged(&self, detail: impl Into<String>) -> StageError {
        damaged(format!("body byte {}", self.position), detail)
    }

    fn byte(&mut self) -> Result<u8, StageError> {
        let byte = *self
            .bytes
            .get(self.position)
            .ok_or_else(|| self.damaged("truncated body"))?;
        self.position += 1;
        Ok(byte)
    }

    fn unsigned(&mut self) -> Result<u64, StageError> {
        let mut value = 0u64;
        for shift in (0..64).step_by(7) {
            let byte = self.byte()?;
            value |= u64::from(byte & 0x7f)
                .checked_shl(shift)
                .filter(|part| part >> shift == u64::from(byte & 0x7f))
                .ok_or_else(|| self.damaged("varint overflow"))?;
            if byte & 0x80 == 0 {
                return Ok(value);
            }
        }
        Err(self.damaged("varint too long"))
    }

    fn signed(&mut self) -> Result<i64, StageError> {
        let value = self.unsigned()?;
        Ok(((value >> 1) as i64) ^ -((value & 1) as i64))
    }

    fn index(&mut self) -> Result<usize, StageError> {
        let value = self.unsigned()?;
        usize::try_from(value).map_err(|_| self.damaged("index out of range"))
    }

    /// A count of items of at least one byte each.
    fn count(&mut self) -> Result<usize, StageError> {
        let count = self.index()?;
        if count > self.bytes.len() - self.position {
            return Err(self.damaged(format!("count {count} beyond the body")));
        }
        Ok(count)
    }

    fn string(&mut self) -> Result<String, StageError> {
        let length = self.count()?;
        let slice = &self.bytes[self.position..self.position + length];
        let text = std::str::from_utf8(slice)
            .map_err(|_| self.damaged("a string is not UTF-8"))?
            .to_owned();
        self.position += length;
        Ok(text)
    }

    fn rational(&mut self) -> Result<Rational, StageError> {
        let (numerator, denominator) = match self.byte()? {
            0 => (Integer::from(self.signed()?), Integer::from(1)),
            1 => (
                Integer::from(self.signed()?),
                Integer::from(self.signed_denominator()?),
            ),
            2 => {
                let numerator = self.string()?;
                let denominator = self.string()?;
                (
                    Integer::from_str(&numerator).map_err(|_| self.damaged("bad numerator"))?,
                    Integer::from_str(&denominator).map_err(|_| self.damaged("bad denominator"))?,
                )
            }
            tag => return Err(self.damaged(format!("unknown rational tag {tag}"))),
        };
        if denominator.is_zero() || denominator.is_negative() {
            return Err(self.damaged("a denominator is not positive"));
        }
        Ok(Rational::from((numerator, denominator)))
    }

    fn signed_denominator(&mut self) -> Result<i64, StageError> {
        let value = self.unsigned()?;
        i64::try_from(value).map_err(|_| self.damaged("denominator out of range"))
    }
}

/// One context of the binary body.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct ContextRecord {
    /// 0 plain, 1 closure.
    pub(crate) kind: u8,
    pub(crate) momentum: u64,
    pub(crate) mass: u64,
    pub(crate) power: i64,
    pub(crate) head: u64,
    pub(crate) cut: i64,
    pub(crate) extra: u64,
    pub(crate) shift: i64,
    pub(crate) epsilon_terms: i64,
    pub(crate) truncate: i64,
    /// (loop count, input order or [`NONE_ORDER`]) per precision witness.
    pub(crate) witnesses: Vec<(u64, i64)>,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct ChannelRecord {
    pub(crate) context: u64,
    pub(crate) loops: u64,
    pub(crate) scale_power: i64,
    pub(crate) spectator: u64,
    pub(crate) integrals: Vec<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct BlockRecord {
    pub(crate) channel: u64,
    pub(crate) basis: u64,
    pub(crate) presentation: u64,
    pub(crate) rows: Vec<(Vec<i64>, Rational)>,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct DispositionRecord {
    pub(crate) origin: String,
    pub(crate) input: u64,
    pub(crate) part: i64,
    pub(crate) term: i64,
    pub(crate) outcome: u8,
    pub(crate) reason: u8,
    pub(crate) via: Option<String>,
    pub(crate) detail: String,
}

/// The binary body of `vakint.p-lowered.v1`, section by section.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct LoweredBody {
    pub(crate) atoms: Vec<String>,
    /// (basis atom id, d-form canonical string).
    pub(crate) basis_d: Vec<(u64, String)>,
    /// (presentation id, family index, arity).
    pub(crate) presentations: Vec<(u64, u64, u64)>,
    pub(crate) contexts: Vec<ContextRecord>,
    pub(crate) channels: Vec<ChannelRecord>,
    pub(crate) blocks: Vec<BlockRecord>,
    /// 0: zero, else atom id + 1.
    pub(crate) remnant_value: u64,
    pub(crate) remnant_exact_through: i64,
    pub(crate) remnant_counts: Vec<(u64, u64)>,
    pub(crate) dispositions: Vec<DispositionRecord>,
    /// (placeholder atom, tensor canonical): empty until WP6.
    pub(crate) tensors: Vec<(u64, String)>,
}

impl LoweredBody {
    fn encode(&self) -> Vec<u8> {
        let mut out = Encoder::default();
        out.unsigned(self.atoms.len() as u64);
        for atom in &self.atoms {
            out.string(atom);
        }
        out.unsigned(self.basis_d.len() as u64);
        for (basis, form) in &self.basis_d {
            out.unsigned(*basis);
            out.string(form);
        }
        out.unsigned(self.presentations.len() as u64);
        for (id, family, arity) in &self.presentations {
            out.unsigned(*id);
            out.unsigned(*family);
            out.unsigned(*arity);
        }
        out.unsigned(self.contexts.len() as u64);
        for context in &self.contexts {
            out.bytes.push(context.kind);
            if context.kind == 1 {
                out.unsigned(context.momentum);
                out.unsigned(context.mass);
                out.signed(context.power);
            }
            out.unsigned(context.head);
            out.signed(context.cut);
            out.unsigned(context.extra);
            out.signed(context.shift);
            out.signed(context.epsilon_terms);
            out.signed(context.truncate);
            out.unsigned(context.witnesses.len() as u64);
            for (loops, order) in &context.witnesses {
                out.unsigned(*loops);
                out.signed(*order);
            }
        }
        out.unsigned(self.channels.len() as u64);
        for channel in &self.channels {
            out.unsigned(channel.context);
            out.unsigned(channel.loops);
            out.signed(channel.scale_power);
            out.unsigned(channel.spectator);
            out.unsigned(channel.integrals.len() as u64);
            for name in &channel.integrals {
                out.string(name);
            }
        }
        out.unsigned(self.blocks.len() as u64);
        for block in &self.blocks {
            out.unsigned(block.channel);
            out.unsigned(block.basis);
            out.unsigned(block.presentation);
            out.unsigned(block.rows.len() as u64);
            for (powers, value) in &block.rows {
                for power in powers {
                    out.signed(*power);
                }
                out.rational(value);
            }
        }
        out.unsigned(self.remnant_value);
        out.signed(self.remnant_exact_through);
        out.unsigned(self.remnant_counts.len() as u64);
        for (reason, count) in &self.remnant_counts {
            out.unsigned(*reason);
            out.unsigned(*count);
        }
        out.unsigned(self.dispositions.len() as u64);
        for leaf in &self.dispositions {
            out.string(&leaf.origin);
            out.unsigned(leaf.input);
            out.signed(leaf.part);
            out.signed(leaf.term);
            out.bytes.push(leaf.outcome);
            out.bytes.push(leaf.reason);
            match &leaf.via {
                None => out.bytes.push(0),
                Some(via) => {
                    out.bytes.push(1);
                    out.string(via);
                }
            }
            out.string(&leaf.detail);
        }
        out.unsigned(self.tensors.len() as u64);
        for (placeholder, tensor) in &self.tensors {
            out.unsigned(*placeholder);
            out.string(tensor);
        }
        out.bytes
    }

    fn decode(bytes: &[u8]) -> Result<Self, StageError> {
        let mut input = Decoder { bytes, position: 0 };
        let mut body = LoweredBody::default();
        for _ in 0..input.count()? {
            body.atoms.push(input.string()?);
        }
        for _ in 0..input.count()? {
            body.basis_d.push((input.unsigned()?, input.string()?));
        }
        for _ in 0..input.count()? {
            body.presentations
                .push((input.unsigned()?, input.unsigned()?, input.unsigned()?));
        }
        for _ in 0..input.count()? {
            let kind = input.byte()?;
            let (momentum, mass, power) = match kind {
                0 => (0, 0, 0),
                1 => (input.unsigned()?, input.unsigned()?, input.signed()?),
                kind => return Err(input.damaged(format!("unknown context kind {kind}"))),
            };
            body.contexts.push(ContextRecord {
                kind,
                momentum,
                mass,
                power,
                head: input.unsigned()?,
                cut: input.signed()?,
                extra: input.unsigned()?,
                shift: input.signed()?,
                epsilon_terms: input.signed()?,
                truncate: input.signed()?,
                witnesses: {
                    let mut witnesses = Vec::new();
                    for _ in 0..input.count()? {
                        witnesses.push((input.unsigned()?, input.signed()?));
                    }
                    witnesses
                },
            });
        }
        for _ in 0..input.count()? {
            let context = input.unsigned()?;
            let loops = input.unsigned()?;
            let scale_power = input.signed()?;
            let spectator = input.unsigned()?;
            let mut integrals = Vec::new();
            for _ in 0..input.count()? {
                integrals.push(input.string()?);
            }
            body.channels.push(ChannelRecord {
                context,
                loops,
                scale_power,
                spectator,
                integrals,
            });
        }
        for _ in 0..input.count()? {
            let channel = input.unsigned()?;
            let basis = input.unsigned()?;
            let presentation = input.unsigned()?;
            let arity = body
                .presentations
                .get(usize::try_from(presentation).unwrap_or(usize::MAX))
                .map(|(_, _, arity)| *arity)
                .ok_or_else(|| {
                    input.damaged(format!("presentation index {presentation} out of range"))
                })?;
            let mut rows = Vec::new();
            for _ in 0..input.count()? {
                let mut powers = Vec::new();
                for _ in 0..arity {
                    powers.push(input.signed()?);
                }
                rows.push((powers, input.rational()?));
            }
            body.blocks.push(BlockRecord {
                channel,
                basis,
                presentation,
                rows,
            });
        }
        body.remnant_value = input.unsigned()?;
        body.remnant_exact_through = input.signed()?;
        for _ in 0..input.count()? {
            body.remnant_counts
                .push((input.unsigned()?, input.unsigned()?));
        }
        for _ in 0..input.count()? {
            let origin = input.string()?;
            let leaf_input = input.unsigned()?;
            let part = input.signed()?;
            let term = input.signed()?;
            let outcome = input.byte()?;
            let reason = input.byte()?;
            let via = match input.byte()? {
                0 => None,
                1 => Some(input.string()?),
                flag => return Err(input.damaged(format!("unknown via_ordinary flag {flag}"))),
            };
            body.dispositions.push(DispositionRecord {
                origin,
                input: leaf_input,
                part,
                term,
                outcome,
                reason,
                via,
                detail: input.string()?,
            });
        }
        for _ in 0..input.count()? {
            body.tensors.push((input.unsigned()?, input.string()?));
        }
        if input.position != bytes.len() {
            return Err(input.damaged(format!(
                "{} trailing bytes after the tensors section",
                bytes.len() - input.position
            )));
        }
        Ok(body)
    }
}

/// The interned atoms of a body (ids in first-use order).
#[derive(Default)]
struct AtomTable {
    ids: BTreeMap<String, u64>,
    atoms: Vec<String>,
}

impl AtomTable {
    fn id(&mut self, atom: &Atom) -> u64 {
        let text = atom.to_canonical_string();
        if let Some(&id) = self.ids.get(&text) {
            return id;
        }
        let id = self.atoms.len() as u64;
        self.ids.insert(text.clone(), id);
        self.atoms.push(text);
        id
    }
}

fn deflate(bytes: &[u8]) -> Result<Vec<u8>, StageError> {
    let mut encoder =
        flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::default());
    encoder.write_all(bytes).map_err(io_error)?;
    encoder.finish().map_err(io_error)
}

fn inflate(location: &str, bytes: &[u8], expected: usize) -> Result<Vec<u8>, StageError> {
    // The declared size is unverified until the digest: cap the reservation
    // (the Vec grows if a large body really inflates that far).
    let mut out = Vec::with_capacity(expected.min(bytes.len().saturating_mul(64)).min(1 << 26));
    flate2::read::DeflateDecoder::new(bytes)
        .take(expected as u64 + 1)
        .read_to_end(&mut out)
        .map_err(|error| damaged(location, format!("cannot inflate the body: {error}")))?;
    if out.len() != expected {
        return Err(damaged(
            location,
            format!(
                "the body inflates to {} bytes, {expected} declared",
                out.len()
            ),
        ));
    }
    Ok(out)
}

/// The counts line of a lowered capture.
fn lowered_counts(capture: &LoweredCapture) -> String {
    let size = capture.size();
    let spectators = capture
        .groups
        .values()
        .flat_map(|group| group.folded.keys().map(|channel| &channel.coefficient))
        .collect::<BTreeSet<_>>()
        .len();
    format!(
        "counts contexts={} channels={} bases={} rows={} spectators={spectators} dispositions={}\n",
        size.contexts, size.channels, size.bases, size.rows, size.dispositions
    )
}

/// The d-form of every basis of a capture: the basis at `ε = (4 − d)/2` as
/// the library's coefficient in `d`, written by `Coefficient::to_expression`.
struct DForms {
    handle: Arc<PLibraryHandle>,
    epsilon: Symbol,
    epsilon_at_d: Coefficient,
}

impl DForms {
    fn new(handle: Arc<PLibraryHandle>, epsilon: &str) -> Result<Self, StageError> {
        let epsilon_at_d = rr::epsilon_at_d(
            handle.library.coefficient_context(),
            &handle,
            exact_limits(),
        )?;
        Ok(Self {
            handle,
            epsilon: settings_symbol(epsilon),
            epsilon_at_d,
        })
    }

    fn form(&self, basis: &Atom) -> Result<String, String> {
        rr::epsilon_coefficient(
            self.handle.library.coefficient_context(),
            basis.as_view(),
            self.epsilon,
            &self.epsilon_at_d,
            exact_limits(),
        )
        .map(|coefficient| coefficient.to_expression().to_canonical_string())
        .map_err(|error| error.to_string())
    }
}

/// The rows of one (channel, basis) block of one presentation, as written.
type KeyBlock = (u32, Vec<(Vec<i64>, Rational)>);

/// The binary body of a capture.
fn lowered_body(capture: &LoweredCapture) -> Result<LoweredBody, StageError> {
    let handle = capture.header.handle.0.clone().ok_or_else(|| {
        StageError::Invalid("the capture's header holds no loaded library".to_owned())
    })?;
    let forms = DForms::new(Arc::clone(&handle), &capture.header.epsilon)?;
    let families = |name: &str| {
        super::super::P_FAMILIES
            .iter()
            .position(|family| family.name == name)
    };
    let mut atoms = AtomTable::default();
    let mut body = LoweredBody::default();
    let mut presentations = BTreeMap::<u32, (u64, u64)>::new();
    let mut bases = BTreeMap::<u64, &Atom>::new();
    let mut presentation_index = |id: u32, arity: usize| -> Result<u32, StageError> {
        if let Some((_, known)) = presentations.get(&id) {
            if *known != arity as u64 {
                return Err(StageError::Invalid(format!(
                    "rows of presentation {id} with arities {known} and {arity}"
                )));
            }
        } else {
            let family = match capture.header.presentations.get(&id) {
                Some(name) => families(name)
                    .ok_or_else(|| StageError::Invalid(format!("unknown family {name}")))?,
                None => {
                    let library = handle.library.presentations();
                    match library.get(id as usize) {
                        Some(p) if p.id.0 == id => EPS_FAMILY,
                        _ => {
                            return Err(StageError::Invalid(format!(
                                "presentation {id} is not in the header's library"
                            )));
                        }
                    }
                }
            };
            presentations.insert(id, (family as u64, arity as u64));
        }
        Ok(id)
    };
    // Rows first (ids of presentations are resolved to indices below).
    let mut blocks = Vec::new();
    for CanonicalGroup {
        context,
        group,
        channels,
    } in capture.canonical_groups()
    {
        let (kind, momentum, mass, power) = match &context.finalizer {
            Finalizer::Closure {
                momentum,
                mass_squared,
                power,
            } => (1, atoms.id(momentum), atoms.id(mass_squared), *power),
            Finalizer::Plain => (0, 0, 0, 0),
        };
        let context_index = body.contexts.len() as u64;
        body.contexts.push(ContextRecord {
            kind,
            momentum,
            mass,
            power,
            head: atoms.id(&context.head),
            cut: context.cut_loops.map_or(-1, i64::from),
            extra: u64::from(context.eps_power),
            shift: context.radial_shift,
            epsilon_terms: group.epsilon_terms,
            truncate: encode_order(group.truncate, "truncate")?,
            witnesses: group
                .effective_witnesses()
                .into_iter()
                .map(|(loops, order)| Ok((loops as u64, encode_order(order, "witness")?)))
                .collect::<Result<_, StageError>>()?,
        });
        for CanonicalChannel {
            channel,
            inputs,
            bases: by_basis,
        } in channels
        {
            if channel.head != context.head {
                return Err(StageError::Invalid(format!(
                    "a channel head {} differs from its context head {}",
                    channel.head, context.head
                )));
            }
            let channel_index = body.channels.len() as u64;
            body.channels.push(ChannelRecord {
                context: context_index,
                loops: channel.loops as u64,
                scale_power: channel.scale_power,
                spectator: atoms.id(&channel.coefficient),
                integrals: inputs.integrals.iter().cloned().collect(),
            });
            for (basis, keys) in by_basis {
                let basis_id = atoms.id(basis);
                bases.insert(basis_id, basis);
                let mut current: Option<KeyBlock> = None;
                for ((presentation, powers), value) in keys {
                    let id = presentation_index(presentation.0, powers.len())?;
                    match &mut current {
                        Some((present, rows)) if *present == id => {
                            rows.push((powers.clone(), value.clone()))
                        }
                        _ => {
                            if let Some((present, rows)) = current.take() {
                                blocks.push((channel_index, basis_id, present, rows));
                            }
                            current = Some((id, vec![(powers.clone(), value.clone())]));
                        }
                    }
                }
                if let Some((present, rows)) = current {
                    blocks.push((channel_index, basis_id, present, rows));
                }
            }
        }
    }
    let remnant = &capture.remnant;
    body.remnant_value = if remnant.value.is_zero() {
        0
    } else {
        atoms.id(&remnant.value) + 1
    };
    body.remnant_exact_through = encode_order(remnant.exact_through, "remnant exact_through")?;
    body.remnant_counts = remnant
        .counts
        .iter()
        .map(|(reason, count)| (u64::from(reason_code(*reason)), *count as u64))
        .collect();
    let mut dispositions = remnant.dispositions.clone();
    dispositions.sort();
    body.dispositions = dispositions
        .iter()
        .map(|leaf| {
            let (outcome, reason) = outcome_code(leaf.outcome);
            DispositionRecord {
                origin: leaf.origin.clone(),
                input: u64::from(leaf.path.input),
                part: leaf.path.part.map_or(-1, i64::from),
                term: leaf.path.term.map_or(-1, i64::from),
                outcome,
                reason,
                via: leaf.via_ordinary.clone(),
                detail: leaf.detail.clone(),
            }
        })
        .collect();
    let index_of = presentations
        .keys()
        .enumerate()
        .map(|(index, id)| (*id, index as u64))
        .collect::<BTreeMap<_, _>>();
    body.presentations = presentations
        .iter()
        .map(|(id, (family, arity))| (u64::from(*id), *family, *arity))
        .collect();
    body.blocks = blocks
        .into_iter()
        .map(|(channel, basis, presentation, rows)| BlockRecord {
            channel,
            basis,
            presentation: index_of[&presentation],
            rows,
        })
        .collect();
    for (basis, atom) in bases {
        let form = forms.form(atom).map_err(|error| {
            StageError::Invalid(format!("the basis {atom} has no d-form: {error}"))
        })?;
        body.basis_d.push((basis, form));
    }
    body.atoms = atoms.atoms;
    Ok(body)
}

/// A complete `vakint.p-lowered.v1` file of `header` (the header text
/// without its `body` line) and `body`.
fn seal_lowered(header: &str, body: &LoweredBody) -> Result<Vec<u8>, StageError> {
    let uncompressed = body.encode();
    let compressed = deflate(&uncompressed)?;
    let text = format!(
        "{header}body deflate {} {}\n",
        compressed.len(),
        uncompressed.len()
    );
    let mut hasher = blake3::Hasher::new();
    hasher.update(text.as_bytes());
    hasher.update(&uncompressed);
    let mut out = text.into_bytes();
    out.extend_from_slice(&compressed);
    out.extend_from_slice(format!("\ndigest blake3 {}\n", hasher.finalize().to_hex()).as_bytes());
    Ok(out)
}

/// The text lines of a file up to and including the first line starting
/// with `body `, and the byte offset after it.
fn split_header(bytes: &[u8]) -> Result<(Vec<&str>, usize), StageError> {
    let mut lines = Vec::new();
    let mut start = 0;
    while let Some(end) = bytes[start..].iter().position(|byte| *byte == b'\n') {
        let line = std::str::from_utf8(&bytes[start..start + end])
            .map_err(|_| damaged(format!("line {}", lines.len() + 1), "not UTF-8"))?;
        lines.push(line);
        start += end + 1;
        if line.starts_with("body ") {
            return Ok((lines, start));
        }
    }
    Err(damaged("header", "no body line"))
}

/// The parsed envelope of a deflated file: header lines (without counts and
/// body), the counts line, and the verified, inflated body.
struct Envelope<'a> {
    lines: Vec<&'a str>,
    counts: Option<(usize, &'a str)>,
    body: Vec<u8>,
}

/// Split, check the library (when `library_check`) and the digest, inflate.
fn open_envelope<'a>(
    bytes: &'a [u8],
    schema: &str,
    extra: &[&str],
    vakint: &Vakint,
) -> Result<
    (
        Envelope<'a>,
        StageHeader,
        Arc<PLibraryHandle>,
        HeaderText<'a>,
    ),
    StageError,
> {
    let (mut lines, offset) = split_header(bytes)?;
    let body_line = lines.pop().unwrap_or_default();
    let body_location = format!("line {}", lines.len() + 1);
    let counts = match lines.last() {
        Some(line) if line.starts_with("counts ") => {
            let line = lines.pop().unwrap_or_default();
            Some((lines.len() + 1, line))
        }
        _ => None,
    };
    let text = HeaderText::parse(&lines, schema, extra)?;
    let mut header = text.header()?;
    let handle = bind_library(vakint, &mut header)?;
    let fields = body_line.split(' ').collect::<Vec<_>>();
    let (compressed, uncompressed) = match fields.as_slice() {
        ["body", "deflate", compressed, uncompressed] => (
            compressed.parse::<usize>().ok(),
            uncompressed.parse::<usize>().ok(),
        ),
        _ => (None, None),
    };
    let (Some(compressed), Some(uncompressed)) = (compressed, uncompressed) else {
        return Err(damaged(
            &body_location,
            format!("bad body line {body_line:?}"),
        ));
    };
    if offset + compressed > bytes.len() {
        return Err(damaged(&body_location, "the body is truncated"));
    }
    let trailer = std::str::from_utf8(&bytes[offset + compressed..])
        .map_err(|_| damaged("digest line", "not UTF-8"))?;
    let digest = trailer
        .strip_prefix("\ndigest blake3 ")
        .and_then(|rest| rest.strip_suffix('\n'))
        .ok_or_else(|| damaged("digest line", "missing or malformed digest line"))?;
    let body = inflate(
        &body_location,
        &bytes[offset..offset + compressed],
        uncompressed,
    )?;
    let mut hasher = blake3::Hasher::new();
    hasher.update(&bytes[..offset]);
    hasher.update(&body);
    if hasher.finalize().to_hex().as_str() != digest {
        return Err(damaged("digest line", "the blake3 digest does not match"));
    }
    Ok((
        Envelope {
            lines,
            counts,
            body,
        },
        header,
        handle,
        text,
    ))
}

// ------------------------------------------------------------ assembly

/// The parts of a lowered capture as a reader found them, before checks.
#[derive(Default)]
struct LoweredParts {
    contexts: Vec<(TerminalContext, i64, Option<i64>, Witnesses)>,
    /// (context index, loops, scale power, spectator, integrals).
    channels: Vec<(usize, usize, i64, Atom, BTreeSet<String>)>,
    /// (location, channel index, basis, presentation id, powers, value).
    rows: Vec<(String, usize, Atom, u32, Vec<i64>, Rational)>,
    remnant: Remnant,
}

/// Build and check a lowered capture (every refusal of section 3.6).
fn assemble(
    handle: &PLibraryHandle,
    header: StageHeader,
    parts: LoweredParts,
) -> Result<LoweredCapture, StageError> {
    let library = library_presentations(handle)?;
    let forms = DForms::new(
        header
            .handle
            .0
            .clone()
            .ok_or_else(|| StageError::Invalid("a header without library".to_owned()))?,
        &header.epsilon,
    )?;
    let mut contexts = Vec::new();
    let mut groups = BTreeMap::new();
    for (index, (context, epsilon_terms, truncate, witnesses)) in
        parts.contexts.into_iter().enumerate()
    {
        context
            .validate()
            .map_err(|error| damaged(format!("context {index}"), error.to_string()))?;
        if groups.contains_key(&context) {
            return Err(damaged(format!("context {index}"), "a repeated context"));
        }
        groups.insert(
            context.clone(),
            LoweredGroup {
                epsilon_terms,
                truncate,
                folded: BTreeMap::new(),
                witnesses,
            },
        );
        contexts.push(context);
    }
    let mut channels = Vec::new();
    for (index, (context, loops, scale_power, spectator, integrals)) in
        parts.channels.into_iter().enumerate()
    {
        let location = format!("channel {index}");
        let context = contexts
            .get(context)
            .ok_or_else(|| damaged(&location, format!("context id {context} out of range")))?;
        let channel = Channel {
            loops,
            head: context.head.clone(),
            scale_power,
            coefficient: spectator,
        };
        let folded = &mut groups.get_mut(context).expect("a listed context").folded;
        if folded.contains_key(&channel) {
            return Err(damaged(&location, "a repeated channel"));
        }
        folded.insert(
            channel.clone(),
            FoldedInputs {
                by_basis: BTreeMap::new(),
                integrals,
            },
        );
        channels.push((context.clone(), channel));
    }
    let mut checked_bases = BTreeMap::<Atom, ()>::new();
    for (location, channel, basis, presentation, powers, value) in parts.rows {
        let (context, channel) = channels
            .get(channel)
            .ok_or_else(|| damaged(&location, format!("channel id {channel} out of range")))?;
        let Some((_, arity)) = library.get(&presentation) else {
            return Err(damaged(
                &location,
                format!(
                    "presentation {presentation} is no top of the loaded library (a foreign family)"
                ),
            ));
        };
        if powers.len() != *arity {
            return Err(damaged(
                &location,
                format!(
                    "{} powers for presentation {presentation} of arity {arity}",
                    powers.len()
                ),
            ));
        }
        if value.is_zero() {
            return Err(damaged(&location, "a zero row"));
        }
        if !checked_bases.contains_key(&basis) {
            forms.form(&basis).map_err(|error| {
                damaged(
                    &location,
                    format!("the basis {basis} is not a rational function of ε: {error}"),
                )
            })?;
            checked_bases.insert(basis.clone(), ());
        }
        let keys = groups
            .get_mut(context)
            .expect("a listed context")
            .folded
            .get_mut(channel)
            .expect("a listed channel")
            .by_basis
            .entry(basis)
            .or_default();
        if keys
            .insert((PresentationId(presentation), powers), value)
            .is_some()
        {
            return Err(damaged(&location, "a repeated row"));
        }
    }
    for (context, group) in &groups {
        check_witnesses(
            &format!("context {}", context.canonical()),
            context,
            &group.witnesses,
            group.folded.keys().map(|channel| &channel.loops),
        )?;
        // A channel without rows is one whose rows cancelled in a merge
        // (its loop count and integral names are kept): accepted.
        context
            .validate_with(group.folded.keys())
            .map_err(|error| {
                damaged(
                    format!("context {}", context.canonical()),
                    error.to_string(),
                )
            })?;
    }
    check_dispositions("remnant dispositions", &parts.remnant)?;
    Ok(LoweredCapture {
        header,
        groups,
        remnant: parts.remnant,
    })
}

/// Check the counts line of a read capture against the capture.
fn check_lowered_counts(
    capture: &LoweredCapture,
    counts: Option<(usize, &str)>,
) -> Result<(), StageError> {
    let Some((line, text)) = counts else {
        return Err(damaged("header", "missing header key counts"));
    };
    let expected = lowered_counts(capture);
    if expected.trim_end() != text {
        return Err(damaged(
            format!("line {line}"),
            format!("counts {text:?}, the capture has {:?}", expected.trim_end()),
        ));
    }
    Ok(())
}

// ------------------------------------------------------------ capture 1

impl LoweredCapture {
    /// Write the capture as `vakint.p-lowered.v1` (section 3.6 of the
    /// design): the text header, `body deflate <compressed> <uncompressed>`,
    /// the deflated LEB128 body (atoms, basis d-forms, presentations,
    /// contexts, channels, row blocks, remnant, dispositions, an empty
    /// tensors section) and `digest blake3 <hex>` over the header bytes and
    /// the uncompressed body. Byte-stable.
    pub fn write(&self, out: &mut impl Write) -> Result<(), StageError> {
        let mut header = header_lines(LOWERED_SCHEMA, &self.header);
        header.push_str(&lowered_counts(self));
        let bytes = seal_lowered(&header, &lowered_body(self)?)?;
        out.write_all(&bytes).map_err(io_error)
    }

    /// Read a capture written by [`Self::write`]. Refused with
    /// `Incompatible` when its library or families differ from `vakint`'s
    /// loaded p library, and `Damaged` (naming the line, field or body byte)
    /// on a wrong schema or semantics, a missing header key, a digest or
    /// counts mismatch, an id out of range, a broken context invariant, a
    /// presentation that is no top of the library, a basis that is not a
    /// rational function of ε or whose d-form differs, a repeated or zero
    /// row, unknown outcome or reason codes, unsorted or repeated
    /// dispositions, or a nonempty tensors section.
    pub fn read(vakint: &Vakint, input: &mut impl Read) -> Result<Self, StageError> {
        Vakint::initialize_vakint_symbols();
        let mut bytes = Vec::new();
        input.read_to_end(&mut bytes).map_err(io_error)?;
        let (envelope, header, handle, _) = open_envelope(&bytes, LOWERED_SCHEMA, &[], vakint)?;
        let body = LoweredBody::decode(&envelope.body)?;
        let capture = lowered_from_body(&handle, header, body)?;
        check_lowered_counts(&capture, envelope.counts)?;
        Ok(capture)
    }

    /// The debug twin of [`Self::write`]: the same header, then one line per
    /// context, channel and row (`row<TAB>context<TAB>terms<TAB>loops<TAB>
    /// scale_power<TAB>spectator<TAB>basis<TAB>presentation<TAB>p1,..,pn<TAB>
    /// num/den`), the remnant, its counts and dispositions, and a digest line.
    pub fn write_text(&self) -> String {
        let mut text = header_lines(LOWERED_SCHEMA, &self.header);
        text.push_str(&lowered_counts(self));
        for (index, canonical) in self.canonical_groups().into_iter().enumerate() {
            let CanonicalGroup {
                context,
                group,
                channels,
            } = canonical;
            text.push_str(&format!(
                "context\t{index}\t{}\t{}\t{}\t{}\n",
                context_fields(context),
                group.epsilon_terms,
                order_text(group.truncate),
                witness_text(&group.effective_witnesses())
            ));
            for CanonicalChannel {
                channel,
                inputs,
                bases,
            } in channels
            {
                text.push_str(&format!(
                    "channel\t{index}\t{}\t{}\t{}",
                    channel.loops,
                    channel.scale_power,
                    channel.coefficient.to_canonical_string()
                ));
                for name in &inputs.integrals {
                    text.push('\t');
                    text.push_str(&escape(name));
                }
                text.push('\n');
                for (basis, keys) in bases {
                    let basis = basis.to_canonical_string();
                    for ((presentation, powers), value) in keys {
                        text.push_str(&format!(
                            "row\t{index}\t{}\t{}\t{}\t{}\t{basis}\t{}\t{}\t{value}\n",
                            group.epsilon_terms,
                            channel.loops,
                            channel.scale_power,
                            channel.coefficient.to_canonical_string(),
                            presentation.0,
                            powers
                                .iter()
                                .map(i64::to_string)
                                .collect::<Vec<_>>()
                                .join(",")
                        ));
                    }
                }
            }
        }
        text.push_str(&remnant_lines(&self.remnant));
        text.push_str("tensors 0\n");
        let digest = blake3::hash(text.as_bytes()).to_hex();
        text.push_str(&format!("digest blake3 {digest}\n"));
        text
    }

    /// Read the debug twin ([`Self::write_text`]) with the refusals of
    /// [`Self::read`].
    pub fn read_text(vakint: &Vakint, text: &str) -> Result<Self, StageError> {
        Vakint::initialize_vakint_symbols();
        let (content, digest) = text
            .strip_suffix('\n')
            .and_then(|rest| rest.rsplit_once('\n'))
            .ok_or_else(|| damaged("digest line", "missing digest line"))?;
        let digest = digest
            .strip_prefix("digest blake3 ")
            .ok_or_else(|| damaged("digest line", "missing or malformed digest line"))?;
        let all = text.lines().collect::<Vec<_>>();
        let header_end = all
            .iter()
            .position(|line| line.starts_with("counts "))
            .ok_or_else(|| damaged("header", "missing header key counts"))?;
        let header_text = HeaderText::parse(&all[..header_end], LOWERED_SCHEMA, &[])?;
        let mut header = header_text.header()?;
        let handle = bind_library(vakint, &mut header)?;
        if blake3::hash(format!("{content}\n").as_bytes())
            .to_hex()
            .as_str()
            != digest
        {
            return Err(damaged("digest line", "the blake3 digest does not match"));
        }
        let mut parts = LoweredParts::default();
        let mut channel_ids = BTreeMap::<(usize, usize, i64, String), usize>::new();
        let mut tensors = None;
        let body = &all[header_end + 1..all.len() - 1];
        let mut remnant = RemnantLines::default();
        for (offset, line) in body.iter().enumerate() {
            let location = format!("line {}", header_end + 2 + offset);
            let fields = line.split('\t').collect::<Vec<_>>();
            let bad = |what: &str| damaged(&location, format!("bad {what}"));
            match fields[0] {
                "context" => {
                    if fields.len() != 13 {
                        return Err(bad("context line"));
                    }
                    let id: usize = fields[1].parse().map_err(|_| bad("context id"))?;
                    if id != parts.contexts.len() {
                        return Err(bad("context id order"));
                    }
                    parts.contexts.push((
                        parse_context(&location, &fields[2..10])?,
                        fields[10].parse().map_err(|_| bad("epsilon_terms"))?,
                        parse_order(&location, fields[11])?,
                        parse_witnesses(&location, fields[12])?,
                    ));
                }
                "channel" => {
                    if fields.len() < 5 {
                        return Err(bad("channel line"));
                    }
                    let context: usize = fields[1].parse().map_err(|_| bad("context id"))?;
                    let loops: usize = fields[2].parse().map_err(|_| bad("loops"))?;
                    let scale_power: i64 = fields[3].parse().map_err(|_| bad("scale power"))?;
                    let integrals = fields[5..]
                        .iter()
                        .map(|name| unescape(name).ok_or_else(|| bad("integral name")))
                        .collect::<Result<BTreeSet<_>, _>>()?;
                    channel_ids.insert(
                        (context, loops, scale_power, fields[4].to_owned()),
                        parts.channels.len(),
                    );
                    parts.channels.push((
                        context,
                        loops,
                        scale_power,
                        parse_atom(&location, fields[4])?,
                        integrals,
                    ));
                }
                "row" => {
                    if fields.len() != 10 {
                        return Err(bad("row line"));
                    }
                    let context: usize = fields[1].parse().map_err(|_| bad("context id"))?;
                    let terms: i64 = fields[2].parse().map_err(|_| bad("terms"))?;
                    let (_, epsilon_terms, _, _) =
                        parts.contexts.get(context).ok_or_else(|| {
                            damaged(&location, format!("context id {context} out of range"))
                        })?;
                    if terms != *epsilon_terms {
                        return Err(bad("terms (the context's depth differs)"));
                    }
                    let loops: usize = fields[3].parse().map_err(|_| bad("loops"))?;
                    let scale_power: i64 = fields[4].parse().map_err(|_| bad("scale power"))?;
                    let channel = *channel_ids
                        .get(&(context, loops, scale_power, fields[5].to_owned()))
                        .ok_or_else(|| damaged(&location, "a row of an unlisted channel"))?;
                    let powers = fields[8]
                        .split(',')
                        .filter(|power| !power.is_empty())
                        .map(|power| power.parse().map_err(|_| bad("powers")))
                        .collect::<Result<Vec<i64>, _>>()?;
                    parts.rows.push((
                        location.clone(),
                        channel,
                        parse_atom(&location, fields[6])?,
                        fields[7].parse().map_err(|_| bad("presentation"))?,
                        powers,
                        parse_rational(&location, fields[9])?,
                    ));
                }
                "remnant" | "count" | "disposition" => {
                    remnant.line(&location, &fields)?;
                }
                _ if line.starts_with("tensors ") => {
                    let count: usize = line["tensors ".len()..]
                        .parse()
                        .map_err(|_| bad("tensors line"))?;
                    if count != 0 {
                        return Err(damaged(&location, "a nonempty tensors section (WP6 only)"));
                    }
                    tensors = Some(count);
                }
                other => return Err(damaged(&location, format!("unknown line kind {other:?}"))),
            }
        }
        if tensors.is_none() {
            return Err(damaged("body", "missing tensors line"));
        }
        parts.remnant = remnant.finish()?;
        let capture = assemble(&handle, header, parts)?;
        check_lowered_counts(&capture, Some((header_end + 1, all[header_end])))?;
        Ok(capture)
    }
}

/// The remnant of a body: values, counts by reason, dispositions.
fn lowered_from_body(
    handle: &PLibraryHandle,
    header: StageHeader,
    body: LoweredBody,
) -> Result<LoweredCapture, StageError> {
    let atom_count = body.atoms.len();
    let mut atoms = Vec::with_capacity(atom_count);
    for (index, text) in body.atoms.iter().enumerate() {
        atoms.push(parse_atom(&format!("atom {index}"), text)?);
    }
    let atom = |location: &str, id: u64| -> Result<Atom, StageError> {
        usize::try_from(id)
            .ok()
            .and_then(|id| atoms.get(id))
            .cloned()
            .ok_or_else(|| {
                damaged(
                    location,
                    format!("atom id {id} out of range ({atom_count} atoms)"),
                )
            })
    };
    // The presentations of the file are those of the loaded library.
    let library = library_presentations(handle)?;
    for (index, (id, family, arity)) in body.presentations.iter().enumerate() {
        let location = format!("presentation {index}");
        let known = u32::try_from(*id).ok().and_then(|id| library.get(&id));
        if known.map(|(family, arity)| (*family as u64, *arity as u64)) != Some((*family, *arity)) {
            return Err(damaged(
                location,
                format!(
                    "presentation {id} (family {family}, arity {arity}) is no top of the loaded library (a foreign family)"
                ),
            ));
        }
    }
    // The stored d-form of every basis equals the recomputed one.
    let forms = DForms::new(
        header
            .handle
            .0
            .clone()
            .ok_or_else(|| StageError::Invalid("a header without library".to_owned()))?,
        &header.epsilon,
    )?;
    let mut basis_ids = BTreeSet::new();
    for (index, (basis, form)) in body.basis_d.iter().enumerate() {
        let location = format!("basis_d {index}");
        let basis_atom = atom(&location, *basis)?;
        let recomputed = forms.form(&basis_atom).map_err(|error| {
            damaged(
                &location,
                format!("the basis {basis_atom} is not a rational function of ε: {error}"),
            )
        })?;
        if &recomputed != form {
            return Err(damaged(
                &location,
                format!(
                    "the d-form {form:?} of {basis_atom} differs from the recomputed {recomputed:?}"
                ),
            ));
        }
        if !basis_ids.insert(*basis) {
            return Err(damaged(&location, "a repeated basis"));
        }
    }
    let mut parts = LoweredParts::default();
    for (index, context) in body.contexts.iter().enumerate() {
        let location = format!("context {index}");
        let finalizer = match context.kind {
            1 => Finalizer::Closure {
                momentum: atom(&location, context.momentum)?,
                mass_squared: atom(&location, context.mass)?,
                power: context.power,
            },
            _ => Finalizer::Plain,
        };
        let cut_loops = match context.cut {
            -1 => None,
            cut => {
                Some(u32::try_from(cut).map_err(|_| damaged(&location, format!("bad cut {cut}")))?)
            }
        };
        parts.contexts.push((
            TerminalContext {
                finalizer,
                head: atom(&location, context.head)?,
                cut_loops,
                eps_power: u32::try_from(context.extra)
                    .map_err(|_| damaged(&location, "bad extra"))?,
                radial_shift: context.shift,
            },
            context.epsilon_terms,
            (context.truncate != NONE_ORDER).then_some(context.truncate),
            parse_witnesses(
                &location,
                &context
                    .witnesses
                    .iter()
                    .map(|(loops, order)| {
                        format!(
                            "{loops}:{}",
                            order_text((*order != NONE_ORDER).then_some(*order))
                        )
                    })
                    .collect::<Vec<_>>()
                    .join(","),
            )?,
        ));
    }
    for (index, channel) in body.channels.iter().enumerate() {
        let location = format!("channel {index}");
        let context = usize::try_from(channel.context).unwrap_or(usize::MAX);
        if context >= parts.contexts.len() {
            return Err(damaged(
                &location,
                format!("context id {} out of range", channel.context),
            ));
        }
        parts.channels.push((
            context,
            usize::try_from(channel.loops).map_err(|_| damaged(&location, "bad loops"))?,
            channel.scale_power,
            atom(&location, channel.spectator)?,
            channel.integrals.iter().cloned().collect(),
        ));
    }
    for (index, block) in body.blocks.iter().enumerate() {
        let location = format!("block {index}");
        if !basis_ids.contains(&block.basis) {
            return Err(damaged(
                &location,
                format!("basis atom {} has no d-form", block.basis),
            ));
        }
        let basis = atom(&location, block.basis)?;
        let (presentation, _, _) = body.presentations[block.presentation as usize];
        let channel = usize::try_from(block.channel).unwrap_or(usize::MAX);
        for (row, (powers, value)) in block.rows.iter().enumerate() {
            parts.rows.push((
                format!("{location} row {row}"),
                channel,
                basis.clone(),
                presentation as u32,
                powers.clone(),
                value.clone(),
            ));
        }
    }
    let mut counts = BTreeMap::new();
    for (reason, count) in &body.remnant_counts {
        let reason = reason_from(*reason)
            .ok_or_else(|| damaged("remnant counts", format!("unknown reason code {reason}")))?;
        if counts.insert(reason, *count as usize).is_some() {
            return Err(damaged("remnant counts", "a repeated reason"));
        }
    }
    let mut dispositions = Vec::new();
    for (index, leaf) in body.dispositions.iter().enumerate() {
        let location = format!("disposition {index}");
        let optional = |value: i64| -> Result<Option<u32>, StageError> {
            match value {
                -1 => Ok(None),
                value => u32::try_from(value)
                    .map(Some)
                    .map_err(|_| damaged(&location, "bad path")),
            }
        };
        dispositions.push(Disposition {
            origin: leaf.origin.clone(),
            path: InputPath {
                input: u32::try_from(leaf.input).map_err(|_| damaged(&location, "bad input"))?,
                part: optional(leaf.part)?,
                term: optional(leaf.term)?,
            },
            outcome: outcome_from(u64::from(leaf.outcome), u64::from(leaf.reason))
                .ok_or_else(|| damaged(&location, "unknown outcome or reason code"))?,
            via_ordinary: leaf.via.clone(),
            detail: leaf.detail.clone(),
        });
    }
    if !body.tensors.is_empty() {
        return Err(damaged("tensors", "a nonempty tensors section (WP6 only)"));
    }
    parts.remnant = Remnant {
        value: match body.remnant_value {
            0 => Atom::Zero,
            id => atom("remnant", id - 1)?,
        },
        exact_through: (body.remnant_exact_through != NONE_ORDER)
            .then_some(body.remnant_exact_through),
        counts,
        dispositions,
    };
    assemble(handle, header, parts)
}

// ------------------------------------------------------------ remnant lines

/// The remnant, its counts and dispositions as lines (text formats).
fn remnant_lines(remnant: &Remnant) -> String {
    let mut text = format!(
        "remnant\t{}\t{}\n",
        order_text(remnant.exact_through),
        remnant.value.to_canonical_string()
    );
    for (reason, count) in &remnant.counts {
        text.push_str(&format!("count\t{}\t{count}\n", reason_code(*reason)));
    }
    let mut dispositions = remnant.dispositions.clone();
    dispositions.sort();
    for leaf in &dispositions {
        text.push_str(&disposition_line(leaf));
    }
    text
}

#[derive(Default)]
struct RemnantLines {
    value: Option<(Atom, Option<i64>)>,
    counts: BTreeMap<RemnantReason, usize>,
    dispositions: Vec<Disposition>,
}

impl RemnantLines {
    fn line(&mut self, location: &str, fields: &[&str]) -> Result<(), StageError> {
        let bad = |what: &str| damaged(location, format!("bad {what}"));
        match fields[0] {
            "remnant" => {
                if fields.len() != 3 || self.value.is_some() {
                    return Err(bad("remnant line"));
                }
                self.value = Some((
                    parse_atom(location, fields[2])?,
                    parse_order(location, fields[1])?,
                ));
            }
            "count" => {
                if fields.len() != 3 {
                    return Err(bad("count line"));
                }
                let reason = reason_from(fields[1].parse().map_err(|_| bad("reason"))?)
                    .ok_or_else(|| damaged(location, "unknown reason code"))?;
                let count = fields[2].parse().map_err(|_| bad("count"))?;
                if self.counts.insert(reason, count).is_some() {
                    return Err(bad("count line (a repeated reason)"));
                }
            }
            _ => self
                .dispositions
                .push(parse_disposition(location, &fields[1..])?),
        }
        Ok(())
    }

    fn finish(self) -> Result<Remnant, StageError> {
        let (value, exact_through) = self
            .value
            .ok_or_else(|| damaged("body", "missing remnant line"))?;
        Ok(Remnant {
            value,
            exact_through,
            counts: self.counts,
            dispositions: self.dispositions,
        })
    }
}

// ------------------------------------------------------------ capture 2

/// A native terminal as one field: `unit`, `master <name>` or `residual
/// <node> <boxed 0|1> <p1,..,pn>[ retained <len>:<escaped text>]`.
fn terminal_text(terminal: &ReducedTerminal) -> String {
    match terminal {
        ReducedTerminal::Unit => "unit".to_owned(),
        ReducedTerminal::Master(name) => format!("master {name}"),
        ReducedTerminal::Residual {
            node,
            powers,
            boxed,
            retained,
        } => {
            let mut text = format!(
                "residual {node} {} {}",
                u8::from(*boxed),
                powers
                    .iter()
                    .map(i64::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            );
            if let Some(retained) = retained {
                let escaped = escape(retained);
                text.push_str(&format!(" retained {}:{escaped}", escaped.len()));
            }
            text
        }
    }
}

fn parse_terminal(location: &str, text: &str) -> Result<ReducedTerminal, StageError> {
    let bad = || damaged(location, format!("bad terminal {text:.80?}"));
    if text == "unit" {
        return Ok(ReducedTerminal::Unit);
    }
    if let Some(name) = text.strip_prefix("master ") {
        return Ok(ReducedTerminal::Master(name.to_owned()));
    }
    let rest = text.strip_prefix("residual ").ok_or_else(bad)?;
    let mut fields = rest.splitn(4, ' ');
    let node = fields.next().ok_or_else(bad)?.to_owned();
    let boxed = match fields.next() {
        Some("0") => false,
        Some("1") => true,
        _ => return Err(bad()),
    };
    let powers = fields
        .next()
        .ok_or_else(bad)?
        .split(',')
        .filter(|power| !power.is_empty())
        .map(|power| power.parse().map_err(|_| bad()))
        .collect::<Result<Vec<i64>, _>>()?;
    let retained = match fields.next() {
        None => None,
        Some(retained) => {
            let (length, escaped) = retained
                .strip_prefix("retained ")
                .and_then(|rest| rest.split_once(':'))
                .ok_or_else(bad)?;
            if length.parse::<usize>().ok() != Some(escaped.len()) {
                return Err(bad());
            }
            Some(unescape(escaped).ok_or_else(bad)?)
        }
    };
    Ok(ReducedTerminal::Residual {
        node,
        powers,
        boxed,
        retained,
    })
}

fn tag_text(tag: &[(i8, i16)]) -> String {
    tag.iter()
        .map(|(m, e)| format!("{m}^{e}"))
        .collect::<Vec<_>>()
        .join(",")
}

fn parse_tag(location: &str, text: &str) -> Result<Vec<(i8, i16)>, StageError> {
    text.split(',')
        .filter(|pair| !pair.is_empty())
        .map(|pair| {
            let (m, e) = pair
                .split_once('^')
                .ok_or_else(|| damaged(location, format!("bad tag {text:?}")))?;
            Ok((
                m.parse()
                    .map_err(|_| damaged(location, format!("bad tag {text:?}")))?,
                e.parse()
                    .map_err(|_| damaged(location, format!("bad tag {text:?}")))?,
            ))
        })
        .collect()
}

fn coefficient_text(coefficient: &Coefficient) -> String {
    coefficient.to_expression().to_canonical_string()
}

impl ReducedCapture {
    /// Write the capture as `vakint.p-reduced.v1` (section 5.1 of the
    /// design): the header of capture 1 plus the `reduction` line, a counts
    /// line, and a deflated text body (per context a `group` line; per
    /// channel an `entry` line with its `term`, `nonzero` and `integral`
    /// lines: RustRed's native terminals, Γ tags and coefficients in `d`),
    /// the remnant, its counts and dispositions; closed by a blake3 digest
    /// over the header and the uncompressed body.
    pub fn write(&self, out: &mut impl Write) -> Result<(), StageError> {
        let mut header = header_lines(REDUCED_SCHEMA, &self.header);
        header.push_str(&format!("reduction {}\n", self.reduction));
        let terms = self
            .entries
            .iter()
            .map(|entry| entry.channel.terms.len())
            .sum::<usize>();
        header.push_str(&format!(
            "counts groups={} entries={} terms={terms} dispositions={}\n",
            self.groups.len(),
            self.entries.len(),
            self.remnant.dispositions.len()
        ));
        let groups = self.canonical_groups();
        let ids = groups
            .iter()
            .enumerate()
            .map(|(index, (context, _))| (*context, index))
            .collect::<BTreeMap<_, _>>();
        let mut body = String::new();
        for (index, (context, group)) in groups.iter().enumerate() {
            body.push_str(&format!(
                "group\t{index}\t{}\t{}\t{}\t{}\n",
                context_fields(context),
                group.epsilon_terms,
                order_text(group.truncate),
                witness_text(&group.loops)
            ));
        }
        for entry in self.canonical_entries() {
            let id = ids.get(&entry.context).ok_or_else(|| {
                StageError::Invalid(format!(
                    "an entry of a context without group: {}",
                    entry.context.canonical()
                ))
            })?;
            body.push_str(&format!(
                "entry\t{id}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                entry.loops,
                entry.head.to_canonical_string(),
                entry.scale_power,
                entry.spectator.to_canonical_string(),
                entry.channel.terms.len(),
                entry.channel.digest
            ));
            for term in &entry.channel.terms {
                body.push_str(&format!(
                    "term\t{}\t{}\t{}\n",
                    terminal_text(&term.terminal),
                    tag_text(&term.tag),
                    coefficient_text(&term.coefficient)
                ));
            }
            for condition in &entry.channel.nonzero_conditions {
                body.push_str(&format!("nonzero\t{}\n", coefficient_text(condition)));
            }
            for name in &entry.channel.integrals {
                body.push_str(&format!("integral\t{}\n", escape(name)));
            }
        }
        body.push_str(&remnant_lines(&self.remnant));
        let compressed = deflate(body.as_bytes())?;
        header.push_str(&format!(
            "body deflate {} {}\n",
            compressed.len(),
            body.len()
        ));
        let mut hasher = blake3::Hasher::new();
        hasher.update(header.as_bytes());
        hasher.update(body.as_bytes());
        out.write_all(header.as_bytes()).map_err(io_error)?;
        out.write_all(&compressed).map_err(io_error)?;
        out.write_all(format!("\ndigest blake3 {}\n", hasher.finalize().to_hex()).as_bytes())
            .map_err(io_error)
    }

    /// Read a capture written by [`Self::write`]: the header checks of
    /// [`LoweredCapture::read`], coefficients parsed back in the library's
    /// `d`, and every entry's digest recomputed from its native terms and
    /// compared (`Damaged` on any difference).
    pub fn read(vakint: &Vakint, input: &mut impl Read) -> Result<Self, StageError> {
        Vakint::initialize_vakint_symbols();
        let mut bytes = Vec::new();
        input.read_to_end(&mut bytes).map_err(io_error)?;
        let (envelope, header, handle, text) =
            open_envelope(&bytes, REDUCED_SCHEMA, &["reduction"], vakint)?;
        let reduction = text.get("reduction")?.1.to_owned();
        let body = std::str::from_utf8(&envelope.body)
            .map_err(|_| damaged("body", "the body is not UTF-8"))?;
        let context = handle.library.coefficient_context();
        let AtomView::Var(d) = handle.dimension.as_view() else {
            return Err(StageError::Invalid(format!(
                "the library's dimension is no symbol: {}",
                handle.dimension
            )));
        };
        let d = d.get_symbol();
        let coefficient = |location: &str, text: &str| -> Result<Coefficient, StageError> {
            let atom = parse_atom(location, text)?;
            rr::d_coefficient(context, atom.as_view(), d, exact_limits())
                .map_err(|error| damaged(location, format!("not a coefficient in d: {error}")))
        };
        let mut groups = BTreeMap::new();
        let mut contexts = Vec::new();
        let mut entries: Vec<(String, usize, ReducedEntry)> = Vec::new();
        let mut remnant = RemnantLines::default();
        for (offset, line) in body.lines().enumerate() {
            let location = format!("body line {}", offset + 1);
            let fields = line.split('\t').collect::<Vec<_>>();
            let bad = |what: &str| damaged(&location, format!("bad {what}"));
            let current = || -> Result<usize, StageError> {
                entries
                    .len()
                    .checked_sub(1)
                    .ok_or_else(|| damaged(&location, "a line before any entry"))
            };
            match fields[0] {
                "group" => {
                    if fields.len() != 13 {
                        return Err(bad("group line"));
                    }
                    if fields[1].parse::<usize>().ok() != Some(contexts.len()) {
                        return Err(bad("group id order"));
                    }
                    let context = parse_context(&location, &fields[2..10])?;
                    let loops = parse_witnesses(&location, fields[12])?;
                    check_witnesses(&location, &context, &loops, std::iter::empty())?;
                    // External review 3, finding 6: a closing-line context
                    // holds p-integrals of one to five loops.
                    if matches!(context.finalizer, Finalizer::Closure { .. })
                        && let Some(loops) = loops.keys().find(|loops| {
                            !crate::p_integral::P_INTEGRAL_LOOP_COUNTS.contains(*loops)
                        })
                    {
                        return Err(damaged(
                            &location,
                            format!(
                                "a witness of {loops} loops outside the p-integral loop counts"
                            ),
                        ));
                    }
                    let group = ReducedGroup {
                        epsilon_terms: fields[10].parse().map_err(|_| bad("epsilon_terms"))?,
                        truncate: parse_order(&location, fields[11])?,
                        loops,
                    };
                    if groups.insert(context.clone(), group).is_some() {
                        return Err(damaged(&location, "a repeated context"));
                    }
                    contexts.push(context);
                }
                "entry" => {
                    if fields.len() != 8 {
                        return Err(bad("entry line"));
                    }
                    let id: usize = fields[1].parse().map_err(|_| bad("group id"))?;
                    let context = contexts
                        .get(id)
                        .ok_or_else(|| damaged(&location, format!("group id {id} out of range")))?
                        .clone();
                    let terms: usize = fields[6].parse().map_err(|_| bad("term count"))?;
                    entries.push((
                        location.clone(),
                        terms,
                        ReducedEntry {
                            context,
                            loops: fields[2].parse().map_err(|_| bad("loops"))?,
                            head: parse_atom(&location, fields[3])?,
                            scale_power: fields[4].parse().map_err(|_| bad("scale power"))?,
                            spectator: parse_atom(&location, fields[5])?,
                            channel: ReducedChannel {
                                terms: Vec::new(),
                                nonzero_conditions: Vec::new(),
                                integrals: BTreeSet::new(),
                                digest: fields[7].to_owned(),
                            },
                        },
                    ));
                }
                "term" => {
                    if fields.len() != 4 {
                        return Err(bad("term line"));
                    }
                    let index = current()?;
                    let term = ReducedTerm {
                        terminal: parse_terminal(&location, fields[1])?,
                        tag: parse_tag(&location, fields[2])?,
                        coefficient: coefficient(&location, fields[3])?,
                    };
                    entries[index].2.channel.terms.push(term);
                }
                "nonzero" => {
                    if fields.len() != 2 {
                        return Err(bad("nonzero line"));
                    }
                    let index = current()?;
                    let condition = coefficient(&location, fields[1])?;
                    entries[index].2.channel.nonzero_conditions.push(condition);
                }
                "integral" => {
                    if fields.len() != 2 {
                        return Err(bad("integral line"));
                    }
                    let index = current()?;
                    let name = unescape(fields[1]).ok_or_else(|| bad("integral name"))?;
                    entries[index].2.channel.integrals.insert(name);
                }
                "remnant" | "count" | "disposition" => remnant.line(&location, &fields)?,
                other => return Err(damaged(&location, format!("unknown line kind {other:?}"))),
            }
        }
        let remnant = remnant.finish()?;
        check_dispositions("remnant dispositions", &remnant)?;
        let mut checked = Vec::with_capacity(entries.len());
        for (location, terms, entry) in entries {
            if entry.channel.terms.len() != terms {
                return Err(damaged(
                    &location,
                    format!("{} terms, {terms} declared", entry.channel.terms.len()),
                ));
            }
            // External review 3, finding 6: the decoded metadata of an entry
            // agrees with its context (also on a correctly sealed file).
            if !crate::p_integral::P_INTEGRAL_LOOP_COUNTS.contains(&entry.loops) {
                return Err(damaged(
                    &location,
                    format!(
                        "an entry of {} loops outside the p-integral loop counts",
                        entry.loops
                    ),
                ));
            }
            if entry.head != entry.context.head {
                return Err(damaged(
                    &location,
                    format!(
                        "an entry head {} differs from its context head {}",
                        entry.head, entry.context.head
                    ),
                ));
            }
            if let Some(cut) = entry.context.cut_loops
                && entry.loops < cut as usize
            {
                return Err(damaged(
                    &location,
                    format!(
                        "an entry of {} loops in a context of {cut} cut loops",
                        entry.loops
                    ),
                ));
            }
            if !groups
                .get(&entry.context)
                .is_some_and(|group: &ReducedGroup| group.loops.contains_key(&entry.loops))
            {
                return Err(damaged(
                    &location,
                    format!(
                        "an entry of {} loops that is no precision witness of its group",
                        entry.loops
                    ),
                ));
            }
            let digest = rr::native_terms_digest(&entry.channel.terms);
            if digest != entry.channel.digest {
                return Err(damaged(
                    &location,
                    format!(
                        "the terms digest {digest} differs from the recorded {}",
                        entry.channel.digest
                    ),
                ));
            }
            checked.push(entry);
        }
        let capture = ReducedCapture {
            header,
            reduction,
            entries: checked,
            groups,
            remnant,
        };
        let terms = capture
            .entries
            .iter()
            .map(|entry| entry.channel.terms.len())
            .sum::<usize>();
        let expected = format!(
            "counts groups={} entries={} terms={terms} dispositions={}",
            capture.groups.len(),
            capture.entries.len(),
            capture.remnant.dispositions.len()
        );
        match envelope.counts {
            Some((_, line)) if line == expected => {}
            Some((line, text)) => {
                return Err(damaged(
                    format!("line {line}"),
                    format!("counts {text:?}, the capture has {expected:?}"),
                ));
            }
            None => return Err(damaged("header", "missing header key counts")),
        }
        let _ = envelope.lines;
        Ok(capture)
    }
}

// ------------------------------------------------------------ capture 3

impl SeriesCapture {
    /// The series as `vakint.p-series.v1` (section 5.2 of the design): the
    /// header of the capture it was finalised from, its presentation table,
    /// the master mode, `variable <ε>`, `series <valuation> <exact_through>
    /// <required_order>`, one `coeff <k> <canonical>` per power and a blake3
    /// digest line over the preceding text.
    pub fn write_text(&self) -> String {
        let mut text = header_lines(SERIES_SCHEMA, &self.header);
        text.push_str(&format!(
            "presentations {}\n",
            self.header
                .presentations
                .iter()
                .map(|(id, name)| format!("{id}:{name}"))
                .collect::<Vec<_>>()
                .join(",")
        ));
        text.push_str(&format!(
            "master_mode {}\n",
            self.master_mode.as_deref().unwrap_or("none")
        ));
        text.push_str(&format!("variable {}\n", escape(self.epsilon.get_name())));
        text.push_str(&format!(
            "series {} {} {}\n",
            self.valuation,
            self.exact_through,
            order_text(self.required_order)
        ));
        for (index, coefficient) in self.coefficients.iter().enumerate() {
            text.push_str(&format!(
                "coeff {} {}\n",
                self.valuation + index as i64,
                coefficient.to_canonical_string()
            ));
        }
        let digest = blake3::hash(text.as_bytes()).to_hex();
        text.push_str(&format!("digest blake3 {digest}\n"));
        text
    }

    /// Read a series written by [`Self::write_text`] (`Damaged` on a wrong
    /// schema or semantics, a missing key, a digest mismatch or a gap in the
    /// powers).
    pub fn read_text(text: &str) -> Result<Self, StageError> {
        Vakint::initialize_vakint_symbols();
        let (content, last) = text
            .strip_suffix('\n')
            .and_then(|rest| rest.rsplit_once('\n'))
            .ok_or_else(|| damaged("digest line", "missing digest line"))?;
        let digest = last
            .strip_prefix("digest blake3 ")
            .ok_or_else(|| damaged("digest line", "missing or malformed digest line"))?;
        if blake3::hash(format!("{content}\n").as_bytes())
            .to_hex()
            .as_str()
            != digest
        {
            return Err(damaged("digest line", "the blake3 digest does not match"));
        }
        let lines = content.lines().collect::<Vec<_>>();
        let series_line = lines
            .iter()
            .position(|line| line.starts_with("series "))
            .ok_or_else(|| damaged("header", "missing series line"))?;
        let header_text = HeaderText::parse(
            &lines[..series_line],
            SERIES_SCHEMA,
            &["presentations", "master_mode", "variable"],
        )?;
        let mut header = header_text.header()?;
        let (line, table) = header_text.get("presentations")?;
        for entry in table.split(',').filter(|entry| !entry.is_empty()) {
            let bad = || {
                damaged(
                    format!("line {line}"),
                    format!("bad presentation {entry:?}"),
                )
            };
            let (id, name) = entry.split_once(':').ok_or_else(bad)?;
            let family = super::super::P_FAMILIES
                .iter()
                .find(|family| family.name == name)
                .ok_or_else(bad)?;
            header
                .presentations
                .insert(id.parse().map_err(|_| bad())?, family.name);
        }
        let master_mode = match header_text.get("master_mode")?.1 {
            "none" => None,
            mode => Some(mode.to_owned()),
        };
        let (variable_line, _) = header_text.get("variable")?;
        let epsilon = settings_symbol(&header_text.text("variable")?);
        if epsilon.get_name() != settings_symbol(&header.epsilon).get_name() {
            return Err(damaged(
                format!("line {variable_line}"),
                format!(
                    "the variable {} is not the header's epsilon {}",
                    epsilon.get_name(),
                    header.epsilon
                ),
            ));
        }
        let location = format!("line {}", series_line + 1);
        let fields = lines[series_line].split(' ').collect::<Vec<_>>();
        if fields.len() != 4 {
            return Err(damaged(&location, "bad series line"));
        }
        let valuation: i64 = fields[1]
            .parse()
            .map_err(|_| damaged(&location, "bad valuation"))?;
        let exact_through: i64 = fields[2]
            .parse()
            .map_err(|_| damaged(&location, "bad exact_through"))?;
        let required_order = parse_order(&location, fields[3])?;
        // External review 3, finding 6: a series is never exact through less
        // than the order its finalising call required.
        if let Some(required) = required_order
            && required > exact_through
        {
            return Err(damaged(
                &location,
                format!("the required order {required} exceeds the exact order {exact_through}"),
            ));
        }
        let mut coefficients = Vec::new();
        for (offset, line) in lines[series_line + 1..].iter().enumerate() {
            let location = format!("line {}", series_line + 2 + offset);
            let (power, coefficient) = line
                .strip_prefix("coeff ")
                .and_then(|rest| rest.split_once(' '))
                .ok_or_else(|| damaged(&location, "bad coeff line"))?;
            if power.parse::<i64>().ok() != Some(valuation + coefficients.len() as i64) {
                return Err(damaged(
                    &location,
                    "the powers are not consecutive from the valuation",
                ));
            }
            coefficients.push(parse_atom(&location, coefficient)?);
        }
        Ok(SeriesCapture {
            header,
            epsilon,
            valuation,
            coefficients,
            exact_through,
            required_order,
            master_mode,
        })
    }
}

// ------------------------------------------------------------ tests

/// Tests: the header text (without the body line) and the decoded body of a
/// `vakint.p-lowered.v1` file, unchecked.
#[cfg(test)]
pub(crate) fn split_lowered(bytes: &[u8]) -> (String, LoweredBody) {
    let (lines, offset) = split_header(bytes).unwrap();
    let body_line = lines.last().unwrap();
    let fields = body_line.split(' ').collect::<Vec<_>>();
    let compressed: usize = fields[2].parse().unwrap();
    let uncompressed: usize = fields[3].parse().unwrap();
    let body = inflate("test", &bytes[offset..offset + compressed], uncompressed).unwrap();
    let header = lines[..lines.len() - 1]
        .iter()
        .map(|line| format!("{line}\n"))
        .collect::<String>();
    (header, LoweredBody::decode(&body).unwrap())
}

/// Tests: a `vakint.p-lowered.v1` file of a header text and a body with a
/// valid digest ([`seal_lowered`]).
#[cfg(test)]
pub(crate) fn seal_lowered_for_tests(header: &str, body: &LoweredBody) -> Vec<u8> {
    seal_lowered(header, body).unwrap()
}

/// Tests: the uncompressed and compressed body sizes of a lowered file.
#[cfg(test)]
pub(crate) fn body_sizes(bytes: &[u8]) -> (usize, usize) {
    let (lines, _) = split_header(bytes).unwrap();
    let fields = lines.last().unwrap().split(' ').collect::<Vec<_>>();
    (fields[3].parse().unwrap(), fields[2].parse().unwrap())
}

/// Tests: `bytes` (a lowered or reduced file) with its header text (the
/// lines before the body line) and uncompressed body text replaced by
/// `mutate(header, body)`, re-sealed with a valid body line and digest, as a
/// faulty producer could write it (external review 3, finding 6).
#[cfg(test)]
pub(crate) fn reseal_for_tests(
    bytes: &[u8],
    mutate: impl FnOnce(&str, &str) -> (String, String),
) -> Vec<u8> {
    let (lines, offset) = split_header(bytes).unwrap();
    let fields = lines.last().unwrap().split(' ').collect::<Vec<_>>();
    let compressed: usize = fields[2].parse().unwrap();
    let uncompressed: usize = fields[3].parse().unwrap();
    let body = inflate("test", &bytes[offset..offset + compressed], uncompressed).unwrap();
    let header = lines[..lines.len() - 1]
        .iter()
        .map(|line| format!("{line}\n"))
        .collect::<String>();
    let (header, body) = mutate(&header, std::str::from_utf8(&body).unwrap());
    let compressed = deflate(body.as_bytes()).unwrap();
    let text = format!("{header}body deflate {} {}\n", compressed.len(), body.len());
    let mut hasher = blake3::Hasher::new();
    hasher.update(text.as_bytes());
    hasher.update(body.as_bytes());
    let mut out = text.into_bytes();
    out.extend_from_slice(&compressed);
    out.extend_from_slice(format!("\ndigest blake3 {}\n", hasher.finalize().to_hex()).as_bytes());
    out
}

/// Tests: the header lines of `header` (any schema).
#[cfg(test)]
pub(crate) fn header_text_for_tests(header: &StageHeader) -> String {
    header_lines("vakint.p-lowered.v2", header)
}

/// Six-loop readiness (lane-six): a capture of a six-loop parent carries
/// precision witnesses of up to five loops (its UV children and the
/// five-loop p-integrals of its root), which the codec reads back; the bound
/// is the p-integral registry's top loop count, not a literal.
#[cfg(test)]
mod six_ready_tests {
    use super::*;

    #[test]
    fn witnesses_through_the_registry_top_round_trip() {
        let top = *crate::p_integral::P_INTEGRAL_LOOP_COUNTS.end();
        let text = (1..=top).map(|loops| format!("{loops}:{}", if loops % 2 == 0 { "none".into() } else { loops.to_string() })).collect::<Vec<_>>().join(",");
        let witnesses = parse_witnesses("test", &text).unwrap();
        assert_eq!(witnesses.len(), top);
        assert_eq!(witness_text(&witnesses), text);
        assert!(parse_witnesses("test", &format!("{}:none", top + 1)).is_err());
    }
}
