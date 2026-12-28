//! THE completion check of a run of the direct (coloured-vertex) method in the BMHV scheme: a direct records file is DONE if and
//! only if [`verify_direct_completion`] passes. It is the only definition of "done"; every production reader of direct
//! records calls it first (the contraction tool, the public group sum, the gate and runner, the run control).
//!
//! The proof is positive and bound to the bytes: a direct run creates its records file, its journal
//! ([`journal_path`]) and its group file each exclusively, appends its records in place and keeps a running digest of
//! EXACTLY the bytes it wrote ([`Binding`]); after the last graph it writes the group file, closes and syncs its
//! outputs and appends `finished` as its LAST write, with the digest and the byte count of the records file
//! ([`RECORDS_SHA256`], [`RECORDS_BYTES`]) and, when it wrote one, of its group file ([`GROUP_SHA256`],
//! [`GROUP_RECORD`]). Nothing is published, renamed, moved or removed: a run that stops (a wall limit, a writer error)
//! appends `stopped` with `void: true`, and a run the process does not survive has no terminal line; both are void.
//! A run that ends at a graph without a value says so in that line, with the digest of its records file: whoever keeps
//! the books of a campaign reads there that the graph was refused or failed ([`verify_direct_stop`]). The run stays void.
//!
//! Refused by name (`DirectRunNotFinished`): a journal whose last line is not a `finished` line with the binding (a
//! running attempt, a void run, a killed run, a legacy run without the binding, a line appended after `finished`), no
//! journal (a `.stopped.jsonl` archive of an older build), and a records or group file whose bytes are not the ones
//! bound (a foreign line interleaved or appended, a record edited). The check is not a signature: it proves that the
//! file holds what the run that wrote the journal wrote, not who wrote the journal. A file of the run that does not
//! exist is that refusal; a file that exists but cannot be read (any other I/O error) is no verdict
//! ([`CompletionError::DirectCompletionUnreadable`]). The command-line entry of the check is the binary
//! `feynkit-direct-completion` (a thin wrapper: it calls [`verify_direct_completion`] and prints its verdict).
//!
//! THE SCHEME OF A RECORDS FILE: ONE function, [`records_scheme`], decides it, from the FIRST line of the file's
//! journal, the `begin` line that the writer holding the journal's lock writes before any record. A `begin` line
//! without [`LORENTZ_SCHEME`] is a tagged run (the tagged writer's line, unchanged); a `begin` line with
//! [`LORENTZ_SCHEME`] = [`DIRECT_SCHEME`] is a direct run. Every other journal is refused by name
//! ([`SchemeUndeclared`]): no journal, a 0-byte journal, a first line that is torn (no newline within its first MiB)
//! or not JSON, a first line that repeats a member name (json-strict's rule), a first line that is not `begin`, a
//! `begin` line that names another scheme, and an old file (a records file of a build before the journals: it has
//! none). The line is read as strict JSON: a CR before its newline is whitespace, and names and values are compared
//! after their escapes are decoded. There is no fallback to "tagged" and none to the records' content. Every reader of
//! records files calls it (the readers of this crate through [`crate::records_read`], the engine-side readers directly). A
//! records file is then read by its method ([`crate::records_read::read_records_file`]): a direct file passes
//! [`verify_direct_completion`] (on the bytes read) BEFORE any line is parsed, every record agrees with the journal,
//! and several files read as one are all of one method. The test vectors of the rule, shared with the engine's
//! independent checkers, are `tests/fixtures/scheme_vectors/`. This module imports std, `serde_json` and `sha2` only:
//! the binary `feynkit-direct-completion` calls nothing else.

use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use serde_json::Value;
use sha2::{Digest, Sha256};

/// The refusal name of every failed completion check.
pub const NOT_FINISHED: &str = "DirectRunNotFinished";
/// The name of an I/O error of the check (a file of the run exists but cannot be read): no verdict.
pub const UNREADABLE: &str = "DirectCompletionUnreadable";
/// The journal line that ends a run that completed (`event`).
pub const FINISHED_EVENT: &str = "finished";
/// The journal line that ends a void run (`event`).
pub const STOPPED_EVENT: &str = "stopped";
/// The field of a `stopped` line that a graph without a value caused: the status of its record, `refused` or `failed`.
pub const STATUS: &str = "status";
/// The field of the `finished` line: the sha256 of the records file's bytes (64 lowercase hex digits).
pub const RECORDS_SHA256: &str = "records_sha256";
/// The field of the `finished` line: the number of bytes of the records file.
pub const RECORDS_BYTES: &str = "records_bytes";
/// The field of the `finished` line of a run that wrote a group file: the sha256 of its bytes.
pub const GROUP_SHA256: &str = "group_sha256";
/// The field of the `finished` line of a run that wrote a group file: its path (absolute, its directory resolved).
pub const GROUP_RECORD: &str = "group_record";

/// The journal of a records file: `<records>.journal`.
pub fn journal_path(records: &Path) -> PathBuf {
    let mut name = records.as_os_str().to_owned();
    name.push(".journal");
    PathBuf::from(name)
}

/// The running digest of the bytes a run writes into one file: the writer updates it with EXACTLY the bytes it
/// wrote, and the `finished` line states [`Binding::sha256_hex`] and [`Binding::bytes`].
#[derive(Clone, Default)]
pub struct Binding {
    hasher: Sha256,
    bytes: u64,
}

impl Binding {
    /// The digest of no byte.
    pub fn new() -> Self {
        Self::default()
    }

    /// Bytes written.
    pub fn update(&mut self, bytes: &[u8]) {
        self.hasher.update(bytes);
        self.bytes += bytes.len() as u64;
    }

    /// The number of bytes written.
    pub fn bytes(&self) -> u64 {
        self.bytes
    }

    /// The sha256 of the bytes written, as 64 lowercase hex digits.
    pub fn sha256_hex(&self) -> String {
        hex(&self.hasher.clone().finalize())
    }
}

fn hex(digest: &[u8]) -> String {
    digest.iter().map(|byte| format!("{byte:02x}")).collect()
}

fn is_sha256_hex(text: &str) -> bool {
    text.len() == 64 && text.bytes().all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
}

/// A direct run's completion as [`verify_direct_completion`] found it.
#[derive(Debug, Clone, PartialEq)]
pub struct Completion {
    /// The sha256 of the records file's bytes.
    pub records_sha256: String,
    /// The number of bytes of the records file.
    pub records_bytes: u64,
    /// The group file the run wrote and the sha256 of its bytes; `None` for a run without a group file.
    pub group: Option<(PathBuf, String)>,
    /// The journal's `finished` line (the run's counters and the three flagged-group counts,
    /// `direct_constants`).
    pub finished: Value,
}

/// Why [`verify_direct_completion`] gives no completion. The text of each begins with the variant's name.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum CompletionError {
    /// THE refusal ([`NOT_FINISHED`]): the run is not proven complete (the module documentation); a file of the run
    /// that does not exist (no journal, no records file, no group file) is this refusal.
    #[error("DirectRunNotFinished: {}: {reason}", .records.display())]
    DirectRunNotFinished {
        /// The records file checked.
        records: PathBuf,
        /// Why.
        reason: String,
    },
    /// A file of the run exists but cannot be read ([`UNREADABLE`]; an I/O error other than "not found"): no verdict
    /// on the run.
    #[error("DirectCompletionUnreadable: {}: {reason}", .records.display())]
    DirectCompletionUnreadable {
        /// The records file checked.
        records: PathBuf,
        /// Which file and the I/O error.
        reason: String,
    },
}

impl CompletionError {
    /// The variant's name ([`NOT_FINISHED`] or [`UNREADABLE`]).
    pub fn name(&self) -> &'static str {
        match self {
            Self::DirectRunNotFinished { .. } => NOT_FINISHED,
            Self::DirectCompletionUnreadable { .. } => UNREADABLE,
        }
    }
}

fn refused(records: &Path, what: impl std::fmt::Display) -> CompletionError {
    CompletionError::DirectRunNotFinished { records: records.to_owned(), reason: what.to_string() }
}

/// A file of the run that cannot be read: "not found" is the refusal (`what`), any other I/O error is no verdict.
fn read_error(records: &Path, error: &std::io::Error, what: String) -> CompletionError {
    match error.kind() {
        std::io::ErrorKind::NotFound => refused(records, what),
        _ => CompletionError::DirectCompletionUnreadable { records: records.to_owned(), reason: what },
    }
}

/// THE completion check of the direct run that wrote `records` (module documentation): the journal's LAST line is a
/// `finished` line with the binding, and the records file (and the group file, when the run wrote one) holds the
/// bound bytes. The records file is read once, streamed.
pub fn verify_direct_completion(records: &Path) -> Result<Completion, CompletionError> {
    let finished = bound_finished_line(records)?;
    let unreadable =
        |error: std::io::Error| read_error(records, &error, format!("the records file cannot be read ({error})"));
    let (sha256, bytes) = digest_of(File::open(records).map_err(unreadable)?).map_err(unreadable)?;
    compare(records, finished, &sha256, bytes)
}

/// [`verify_direct_completion`] on the records file's bytes as a reader already holds them (`bytes`, read from
/// `records`): the reader checks and parses ONE reading of the file.
pub fn verify_direct_bytes(records: &Path, bytes: &[u8]) -> Result<Completion, CompletionError> {
    let finished = bound_finished_line(records)?;
    let mut binding = Binding::new();
    binding.update(bytes);
    compare(records, finished, &binding.sha256_hex(), binding.bytes())
}

/// [`verify_direct_completion`] on a run whose journal and records file a reader holds as bytes (a run kept in an
/// archive): `records` names the run in a refusal. A group file, which a run names by its path, is read from there.
pub fn verify_direct_journal(records: &Path, journal: &[u8], bytes: &[u8]) -> Result<Completion, CompletionError> {
    let finished = finished_line_of(records, journal)?;
    let mut binding = Binding::new();
    binding.update(bytes);
    compare(records, finished, &binding.sha256_hex(), binding.bytes())
}

/// How a direct run ended at a graph without a value ([`verify_direct_stop`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WithoutValue {
    /// The graph.
    pub id: String,
    /// The status of its record: `refused` or `failed`.
    pub status: String,
}

/// The graph without a value at which the void direct run with this journal and these bytes of its records file ended.
/// The last line of the journal must be whole, `stopped` and void, name the graph and its status, and bind the bytes;
/// the wall limit, an error of the writer and a killed process leave no such line. It is an entry for the books of a
/// campaign and gives no reader a value: [`verify_direct_completion`] refuses the run.
pub fn verify_direct_stop(records: &Path, journal: &[u8], bytes: &[u8]) -> Result<WithoutValue, CompletionError> {
    let line = last_line_of(records, journal)?;
    let status = line[STATUS].as_str().filter(|status| ["refused", "failed"].contains(status));
    let (Some(id), Some(status), true) = (line["id"].as_str(), status, line["void"] == true && line["event"] == STOPPED_EVENT) else {
        return Err(refused(records, "the journal's last line does not say that the run stopped at a graph without a value"));
    };
    let mut binding = Binding::new();
    binding.update(bytes);
    if line[RECORDS_SHA256].as_str() != Some(binding.sha256_hex().as_str()) || line[RECORDS_BYTES].as_u64() != Some(binding.bytes()) {
        return Err(refused(records, "the records file does not hold the bytes that the stopped line binds"));
    }
    Ok(WithoutValue { id: id.to_owned(), status: status.to_owned() })
}

fn digest_of(file: File) -> std::io::Result<(String, u64)> {
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut binding = Binding::new();
    let mut buffer = vec![0u8; 1 << 20];
    loop {
        let read = reader.read(&mut buffer)?;
        if read == 0 {
            return Ok((binding.sha256_hex(), binding.bytes()));
        }
        binding.update(&buffer[..read]);
    }
}

/// The journal's last line, which must be `finished` with the binding.
fn bound_finished_line(records: &Path) -> Result<Value, CompletionError> {
    let journal = journal_path(records);
    let text = std::fs::read(&journal).map_err(|error| match error.kind() {
        std::io::ErrorKind::NotFound => refused(records, format!("no journal '{}' ({error})", journal.display())),
        _ => read_error(records, &error, format!("the journal '{}' cannot be read ({error})", journal.display())),
    })?;
    finished_line_of(records, &text)
}

/// The journal's last line, whole and JSON.
fn last_line_of(records: &Path, text: &[u8]) -> Result<Value, CompletionError> {
    let Some(body) = text.strip_suffix(b"\n") else {
        return Err(refused(records, "the journal has no complete last line (an empty journal or a cut write)"));
    };
    let last = match body.iter().rposition(|byte| *byte == b'\n') {
        Some(end) => &body[end + 1..],
        None => body,
    };
    serde_json::from_slice(last).map_err(|_| refused(records, "the journal's last line is not a JSON object"))
}

/// [`bound_finished_line`] on the journal's bytes.
fn finished_line_of(records: &Path, text: &[u8]) -> Result<Value, CompletionError> {
    let line = last_line_of(records, text)?;
    let event = line["event"].as_str().unwrap_or("?");
    if event != FINISHED_EVENT {
        let why = match event {
            STOPPED_EVENT => "a void run",
            "begin" | "started" | "done" | "skipped" => "a running attempt or a run the process did not survive",
            _ => "a line after the run's last write",
        };
        return Err(refused(records, format!("the journal's last line is '{event}' ({why}), not finished")));
    }
    let sha256 = line[RECORDS_SHA256].as_str();
    let bytes = line[RECORDS_BYTES].as_u64();
    if !(sha256.is_some_and(is_sha256_hex) && bytes.is_some()) {
        return Err(refused(
            records,
            format!(
                "the finished line carries no binding ({RECORDS_SHA256}, {RECORDS_BYTES}): a run of an older build"
            ),
        ));
    }
    match (line.get(GROUP_SHA256), line.get(GROUP_RECORD)) {
        (None, None) => {}
        (Some(Value::String(sha256)), Some(Value::String(_))) if is_sha256_hex(sha256) => {}
        _ => {
            return Err(refused(
                records,
                format!("the finished line has an incomplete group binding ({GROUP_SHA256}, {GROUP_RECORD})"),
            ));
        }
    }
    Ok(line)
}

fn compare(records: &Path, finished: Value, sha256: &str, bytes: u64) -> Result<Completion, CompletionError> {
    let bound_sha256 = finished[RECORDS_SHA256].as_str().unwrap_or_default().to_owned();
    let bound_bytes = finished[RECORDS_BYTES].as_u64().unwrap_or_default();
    if sha256 != bound_sha256 || bytes != bound_bytes {
        return Err(refused(
            records,
            format!(
                "the records file holds {bytes} bytes of sha256 {sha256}; the run bound {bound_bytes} bytes of sha256 \
                 {bound_sha256} (a line appended or interleaved, a record edited, or another run's file)"
            ),
        ));
    }
    let group = match (finished[GROUP_RECORD].as_str(), finished[GROUP_SHA256].as_str()) {
        (Some(path), Some(bound)) => {
            let path = PathBuf::from(path);
            let unreadable = |error: std::io::Error| {
                read_error(records, &error, format!("the group file '{}' cannot be read ({error})", path.display()))
            };
            let (sha256, _) = digest_of(File::open(&path).map_err(unreadable)?).map_err(unreadable)?;
            if sha256 != bound {
                return Err(refused(
                    records,
                    format!("the group file '{}' has sha256 {sha256}; the run bound {bound}", path.display()),
                ));
            }
            Some((path, sha256))
        }
        _ => None,
    };
    Ok(Completion { records_sha256: bound_sha256, records_bytes: bound_bytes, group, finished })
}

/// The journal line that opens a run (`event`), written before any record; its fields declare the run's scheme.
pub const BEGIN_EVENT: &str = "begin";
/// The refusal name of a records file whose journal has no readable `begin` line ([`SchemeUndeclared`]).
pub const SCHEME_UNDECLARED: &str = "SchemeUndeclared";
/// The field of the `begin` line of a direct run, and of every record a run writes, that names its Lorentz scheme.
pub const LORENTZ_SCHEME: &str = "lorentz_scheme";
/// The value of [`LORENTZ_SCHEME`] of the direct method.
pub const DIRECT_SCHEME: &str = "bmhv_direct";
/// The most bytes [`records_scheme`] reads of a journal's first line (a `begin` line is far shorter).
const BEGIN_LINE_LIMIT: u64 = 1 << 20;

/// The scheme of a records file, as its journal's `begin` line declares it ([`records_scheme`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RecordsScheme {
    /// A `begin` line without [`LORENTZ_SCHEME`]: a run of the tagged writer.
    Tagged,
    /// A `begin` line with [`LORENTZ_SCHEME`] = [`DIRECT_SCHEME`]: a run of the direct writer.
    Direct,
}

impl RecordsScheme {
    /// `tagged` or `bmhv_direct`.
    pub fn name(self) -> &'static str {
        match self {
            Self::Tagged => "tagged",
            Self::Direct => DIRECT_SCHEME,
        }
    }
}

/// THE refusal of [`records_scheme`] ([`SCHEME_UNDECLARED`]): the journal of `records` has no readable `begin` line.
/// Its text begins with the name. (`Display` and `Error` by hand: the scheme reader depends on std, `serde_json` and
/// `sha2` only.)
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SchemeUndeclared {
    /// The records file.
    pub records: PathBuf,
    /// Why: which journal, and what its first line is.
    pub reason: String,
}

impl std::fmt::Display for SchemeUndeclared {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(formatter, "{SCHEME_UNDECLARED}: {}: {}", self.records.display(), self.reason)
    }
}

impl std::error::Error for SchemeUndeclared {}

/// THE scheme reader (module documentation): the scheme of the records file `records` from the FIRST line of its
/// journal ([`journal_path`]) ONLY. That line must be complete (it ends with a newline), a JSON object, and the
/// `begin` line: without [`LORENTZ_SCHEME`] it is [`RecordsScheme::Tagged`], with [`LORENTZ_SCHEME`] =
/// [`DIRECT_SCHEME`] it is [`RecordsScheme::Direct`]. Neither the records file nor any later journal line is read.
///
/// # Errors
///
/// [`SchemeUndeclared`]: no journal, a journal that cannot be read, a 0-byte journal, a torn first line (no newline
/// within its first MiB: the line with its newline is at most 1048576 bytes), a first line that is not a JSON object,
/// a first line in which an object repeats a member name (at any depth, the names compared decoded: json-strict's
/// rule, [`repeated_member`]), a first line that is not `begin`, a `begin` line whose [`LORENTZ_SCHEME`] is not
/// [`DIRECT_SCHEME`]. The line is strict JSON (RFC 8259): a CR before the newline is whitespace, and `event`,
/// [`LORENTZ_SCHEME`] and their values are compared after their escapes are decoded.
pub fn records_scheme(records: &Path) -> Result<RecordsScheme, SchemeUndeclared> {
    let journal = journal_path(records);
    let unreadable = |error: std::io::Error| SchemeUndeclared {
        records: records.to_owned(),
        reason: format!("the journal '{}' cannot be read ({error})", journal.display()),
    };
    let file = File::open(&journal).map_err(|error| match error.kind() {
        std::io::ErrorKind::NotFound => {
            SchemeUndeclared { records: records.to_owned(), reason: format!("no journal '{}'", journal.display()) }
        }
        _ => unreadable(error),
    })?;
    scheme_of(records, BufReader::new(file)).map_err(unreadable)?
}

/// [`records_scheme`] on a journal a reader holds as bytes (a run kept in an archive): `records` names the run in a
/// refusal.
///
/// # Errors
///
/// As [`records_scheme`].
pub fn journal_scheme(records: &Path, journal: &[u8]) -> Result<RecordsScheme, SchemeUndeclared> {
    scheme_of(records, journal)
        .map_err(|error| SchemeUndeclared { records: records.to_owned(), reason: error.to_string() })?
}

/// The rule of [`records_scheme`] on the journal `text` of `records`; the outer error is the reader's.
fn scheme_of(records: &Path, text: impl BufRead) -> std::io::Result<Result<RecordsScheme, SchemeUndeclared>> {
    let mut line = Vec::new();
    text.take(BEGIN_LINE_LIMIT).read_until(b'\n', &mut line)?;
    Ok(scheme_in(records, &line))
}

fn scheme_in(records: &Path, line: &[u8]) -> Result<RecordsScheme, SchemeUndeclared> {
    let journal = journal_path(records);
    let undeclared = |reason: String| SchemeUndeclared { records: records.to_owned(), reason };
    let Some(body) = line.strip_suffix(b"\n") else {
        return Err(undeclared(if line.is_empty() {
            format!("the journal '{}' has 0 bytes (a run stopped before its begin line)", journal.display())
        } else {
            format!("the journal '{}' has a torn first line (no newline)", journal.display())
        }));
    };
    let first: Value = serde_json::from_slice(body).map_err(|_| {
        undeclared(format!("the first line of the journal '{}' is not a JSON object", journal.display()))
    })?;
    // A parser keeps the first or the last of two equal names; json-strict's rule refuses the line
    if let Some(name) = repeated_member(body) {
        return Err(undeclared(format!(
            "the first line of the journal '{}' repeats the member {} (a repeated member name is refused: \
             json-strict's rule)",
            journal.display(),
            Value::from(name)
        )));
    }
    let Some(fields) = first.as_object() else {
        return Err(undeclared(format!("the first line of the journal '{}' is not a JSON object", journal.display())));
    };
    if fields.get("event").and_then(Value::as_str) != Some(BEGIN_EVENT) {
        return Err(undeclared(format!(
            "the first line of the journal '{}' is not the begin line (event {})",
            journal.display(),
            fields.get("event").map_or_else(|| "absent".to_owned(), Value::to_string)
        )));
    }
    match fields.get(LORENTZ_SCHEME) {
        None => Ok(RecordsScheme::Tagged),
        Some(Value::String(scheme)) if scheme == DIRECT_SCHEME => Ok(RecordsScheme::Direct),
        Some(other) => Err(undeclared(format!(
            "the begin line of the journal '{}' names the {LORENTZ_SCHEME} {other}, which is neither tagged (no {LORENTZ_SCHEME}) \
             nor {DIRECT_SCHEME}",
            journal.display()
        ))),
    }
}

/// The first member name that an object of the JSON text `text` repeats (at any depth; the names compared after their
/// escapes are decoded), else `None`: json-strict's rule (its `parse_bytes` refuses a repeated member name), in
/// code of this module, which imports no other crate of the workspace. `text` is JSON that `serde_json` parsed already, so this walk
/// reads its tokens only (std and `serde_json` only, as the module).
fn repeated_member(text: &[u8]) -> Option<String> {
    Walk { text, at: 0 }.value().err()
}

/// A walk over the tokens of a JSON text that `serde_json` parsed ([`repeated_member`]); `Err` holds a repeated name.
struct Walk<'t> {
    text: &'t [u8],
    at: usize,
}

impl Walk<'_> {
    fn peek(&self) -> Option<u8> {
        self.text.get(self.at).copied()
    }

    fn whitespace(&mut self) {
        while matches!(self.peek(), Some(b' ' | b'\t' | b'\n' | b'\r')) {
            self.at += 1;
        }
    }

    /// One value from `at`: an object's names are collected and a repeated one returned.
    fn value(&mut self) -> Result<(), String> {
        self.whitespace();
        match self.peek() {
            Some(b'{') => {
                self.at += 1;
                let mut names = std::collections::BTreeSet::new();
                loop {
                    self.whitespace();
                    match self.peek() {
                        Some(b'"') => {}
                        Some(b',') => {
                            self.at += 1;
                            continue;
                        }
                        // `}` (or the end of a text that is not JSON)
                        _ => {
                            self.at += 1;
                            return Ok(());
                        }
                    }
                    let name = self.string();
                    if !names.insert(name.clone()) {
                        return Err(name);
                    }
                    self.whitespace();
                    self.at += 1; // `:`
                    self.value()?;
                }
            }
            Some(b'[') => {
                self.at += 1;
                loop {
                    self.whitespace();
                    match self.peek() {
                        Some(b',') => self.at += 1,
                        Some(b']') | None => {
                            self.at += 1;
                            return Ok(());
                        }
                        Some(_) => {
                            let before = self.at;
                            self.value()?;
                            if self.at == before {
                                self.at += 1;
                            }
                        }
                    }
                }
            }
            Some(b'"') => {
                self.string();
                Ok(())
            }
            None => Ok(()),
            // a number, `true`, `false` or `null`
            Some(_) => {
                while !matches!(self.peek(), None | Some(b',' | b'}' | b']' | b' ' | b'\t' | b'\n' | b'\r')) {
                    self.at += 1;
                }
                Ok(())
            }
        }
    }

    /// The string token at `at` (its quotes included), decoded.
    fn string(&mut self) -> String {
        let start = self.at;
        self.at += 1;
        while let Some(byte) = self.peek() {
            self.at += 1;
            match byte {
                b'\\' => self.at += 1,
                b'"' => break,
                _ => {}
            }
        }
        let token = &self.text[start..self.at.min(self.text.len())];
        serde_json::from_slice::<String>(token).unwrap_or_else(|_| String::from_utf8_lossy(token).into_owned())
    }
}

/// Writes the journal of a records file that the tool `tool` DERIVES from TAGGED records (a planted copy, a relabelled
/// copy, a concatenation: such a tool refuses direct inputs by name): ONE tagged `begin` line (no [`LORENTZ_SCHEME`])
/// naming the tool, replacing any journal at [`journal_path`]. The readers then read the derived file as tagged, like
/// its inputs.
///
/// # Errors
///
/// The I/O error of writing the journal.
pub fn write_derived_tagged_journal(records: &Path, tool: &str) -> std::io::Result<()> {
    let line = serde_json::json!({"event": BEGIN_EVENT, "tool": tool});
    std::fs::write(journal_path(records), format!("{line}\n"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The binding's digest is sha256 (the empty input and one byte at a time against the whole).
    #[test]
    fn the_binding_is_the_sha256_of_the_bytes_written() {
        assert_eq!(Binding::new().sha256_hex(), "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
        let mut whole = Binding::new();
        whole.update(b"one line\n");
        let mut parts = Binding::new();
        parts.update(b"one ");
        parts.update(b"line\n");
        assert_eq!(whole.sha256_hex(), parts.sha256_hex());
        assert_eq!(whole.bytes(), 9);
        assert_eq!(journal_path(Path::new("dir/records.jsonl")), PathBuf::from("dir/records.jsonl.journal"));
    }

    /// The line of a run that ended at a graph without a value is read as that and nothing else, and it completes no run.
    #[test]
    fn a_stopped_line_names_its_graph_and_binds_the_records() {
        let (at, records) = (Path::new("records.jsonl"), b"{\"id\":\"g\",\"status\":\"refused\"}\n");
        let mut binding = Binding::new();
        binding.update(records);
        let line = serde_json::json!({
            "event": STOPPED_EVENT, "void": true, "id": "g", STATUS: "refused",
            RECORDS_SHA256: binding.sha256_hex(), RECORDS_BYTES: binding.bytes(),
        });
        let read = |line: &Value| verify_direct_stop(at, format!("{{}}\n{line}\n").as_bytes(), records);
        assert_eq!(read(&line), Ok(WithoutValue { id: "g".into(), status: "refused".into() }));
        let refusal = verify_direct_journal(at, format!("{line}\n").as_bytes(), records).expect_err("a void run");
        assert_eq!(refusal.name(), NOT_FINISHED);
        for (field, value) in [
            ("event", Value::from(FINISHED_EVENT)),
            ("void", false.into()),
            ("id", Value::Null),
            (STATUS, "ok".into()),
            (STATUS, Value::Null),
            (RECORDS_SHA256, "0".repeat(64).into()),
            (RECORDS_BYTES, (binding.bytes() + 1).into()),
        ] {
            let mut other = line.clone();
            other[field] = value;
            assert!(read(&other).is_err(), "{other}");
        }
        let text = line.to_string();
        for cut in [&text[..], &text[..text.len() / 2], ""] {
            assert!(verify_direct_stop(at, cut.as_bytes(), records).is_err(), "{cut}");
        }
        assert!(verify_direct_stop(at, format!("{text}\n").as_bytes(), b"other bytes").is_err());
    }

    /// Json-strict's rule on a first line. A name twice in ONE object is found at any depth and after decoding; the
    /// same name in two objects, and braces, quotes and escapes inside strings, are not a repeat.
    #[test]
    fn a_repeated_member_name_is_found_at_any_depth_after_decoding() {
        let repeated = |text: &str| {
            serde_json::from_str::<Value>(text).expect("JSON");
            repeated_member(text.as_bytes())
        };
        // an escape is spelled with `~` for its backslash and checked on its bytes (0x5c 0x75): a typed escape can be
        // decoded by the tool that writes the file
        let spelled = |text: &str| -> String {
            let text = text.replace('~', &char::from(0x5c_u8).to_string());
            assert!(text.as_bytes().windows(2).any(|pair| pair == [0x5c, b'u']), "no raw escape in {text}");
            text
        };
        assert_eq!(repeated(r#"{"event":"begin","graphs":2,"resume":false}"#), None);
        assert_eq!(repeated(r#"{"event":"started","event":"begin"}"#), Some("event".to_owned()));
        assert_eq!(repeated(" {\"event\" : \"begin\" ,\r\n \"event\":\"begin\"}\r"), Some("event".to_owned()));
        assert_eq!(repeated(&spelled(r#"{"lorentz_scheme":"bmhv_direct","lorentz~u005fscheme":"x"}"#)), Some("lorentz_scheme".to_owned()));
        assert_eq!(repeated(r#"{"event":"begin","tool":{"name":"a","name":"b"}}"#), Some("name".to_owned()));
        assert_eq!(repeated(r#"{"a":[{"k":1},{"k":2}],"b":{"k":{"k":[]}},"k":0}"#), None);
        assert_eq!(repeated(r#"{"a":[1,[2,{"x":1,"x":2}]]}"#), Some("x".to_owned()));
        assert_eq!(repeated(r#"{"s":"\"event\":{\"event\"","event":"begin","t":"}]\\","u":-1.5e3,"v":null}"#), None);
        assert_eq!(repeated(r#"["event","event",{}]"#), None);
        assert_eq!(repeated(&spelled(r#"{"~u00e9":1,"é":2}"#)), Some("é".to_owned()));
    }
}
