//! The reading of a records file through the scheme its journal declares: THE scheme reader is
//! [`crate::direct_completion::records_scheme`] (the journal's `begin` line only); this module reads the file through
//! it. A DIRECT file passes the completion check ([`crate::direct_completion::verify_direct_bytes`], on the bytes read)
//! BEFORE any line is parsed (a line cut mid-way is `DirectRunNotFinished`, not a JSON error); every record agrees with
//! its journal (`SchemeContradiction`: a record of the direct method in a tagged run's file, a record of another method
//! in a direct run's file); files read as one (a directory, a multi-file load) are of ONE method, read from every
//! file's journal before any record (`MixedSchemeLoad`); a journal whose records file does not exist is refused
//! (direct: `DirectRunNotFinished`; tagged: `RecordsMissing`). Every reader of records files in the code calls
//! [`read_records_file`], [`read_records_text`] or [`scheme_of_files`].

use std::path::{Path, PathBuf};

use serde_json::Value;

use crate::direct_completion::{
    Completion, CompletionError, DIRECT_SCHEME, LORENTZ_SCHEME, RecordsScheme, SchemeUndeclared, journal_path,
    records_scheme, verify_direct_bytes,
};

/// Whether `record` declares the direct method: its run's [`LORENTZ_SCHEME`] or its key form
/// ([`crate::networks::formats::DIRECT_VALUE_FORM`]). Used only to REFUSE a record that contradicts its journal,
/// never to decide a file's scheme.
pub fn is_direct_record(record: &Value) -> bool {
    record[LORENTZ_SCHEME] == DIRECT_SCHEME || record["key_form"] == crate::networks::formats::DIRECT_VALUE_FORM
}

/// Why a records file is not read through its scheme. The text of each begins with its name ([`Self::name`]).
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum RecordsRefusal {
    /// The journal has no readable `begin` line ([`records_scheme`]).
    #[error(transparent)]
    SchemeUndeclared(#[from] SchemeUndeclared),
    /// A direct file that is not proven complete, or not readable for the check ([`verify_direct_completion`]).
    #[error(transparent)]
    Completion(#[from] CompletionError),
    /// A record of the direct method in a file whose journal is tagged, or a record of another scheme in a file whose
    /// journal is direct.
    #[error("SchemeContradiction: {} line {line}: {reason}", .records.display())]
    SchemeContradiction {
        /// The records file.
        records: PathBuf,
        /// The record's line (1-based).
        line: usize,
        /// What the record and the journal say.
        reason: String,
    },
    /// Files of two methods read as one (a directory, a multi-file load).
    #[error("MixedSchemeLoad: '{}' is tagged and '{}' is {DIRECT_SCHEME}: the files read as one are of one method", .tagged.display(), .direct.display())]
    MixedSchemeLoad {
        /// A tagged file of the load.
        tagged: PathBuf,
        /// A direct file of the load.
        direct: PathBuf,
    },
    /// A tagged file that cannot be read, is not UTF-8, or holds a line that is not JSON.
    #[error("RecordsUnreadable: {}: {reason}", .records.display())]
    RecordsUnreadable {
        /// The records file.
        records: PathBuf,
        /// Why.
        reason: String,
    },
    /// A journal that begins a TAGGED run, and its records file does not exist (a directory load lists the journals
    /// too, so a chunk without its records file is refused, never skipped). A direct run's journal without its records
    /// file is `DirectRunNotFinished` ([`CompletionError`]).
    #[error(
        "RecordsMissing: {}: the journal '{}' begins a tagged run and its records file does not exist",
        .records.display(),
        .journal.display()
    )]
    RecordsMissing {
        /// The records file (absent).
        records: PathBuf,
        /// Its journal.
        journal: PathBuf,
    },
}

impl RecordsRefusal {
    /// The refusal's name.
    pub fn name(&self) -> &'static str {
        match self {
            Self::SchemeUndeclared(_) => crate::direct_completion::SCHEME_UNDECLARED,
            Self::Completion(error) => error.name(),
            Self::SchemeContradiction { .. } => "SchemeContradiction",
            Self::MixedSchemeLoad { .. } => "MixedSchemeLoad",
            Self::RecordsUnreadable { .. } => "RecordsUnreadable",
            Self::RecordsMissing { .. } => "RecordsMissing",
        }
    }
}

/// One records file read through its journal's scheme ([`read_records_file`]).
#[derive(Debug, Clone)]
pub struct RecordsFile {
    /// The scheme its journal declares.
    pub scheme: RecordsScheme,
    /// Its records, one per non-empty line, in file order, each with its line number (1-based).
    pub records: Vec<(usize, Value)>,
    /// Of each of `records` the sha256 of its line without the newline ([`crate::campaign::RAW_LINE_FIELD`]).
    pub line_sha256: Vec<String>,
    /// Of each of `records` the sha256 of its line with the newline, by which the tables of a gate name a record.
    pub record_sha256: Vec<String>,
    /// The completion of a direct run (`None` for a tagged file).
    pub completion: Option<Completion>,
    /// The sha256 of the file's bytes, those that were read here.
    pub sha256: String,
}

/// The ONE method of the records files `files` read as one (a directory, a multi-file load), from each file's journal
/// ([`records_scheme`]) BEFORE any of them is read.
///
/// # Errors
///
/// [`RecordsRefusal::SchemeUndeclared`] for the first file without a `begin` line; [`RecordsRefusal::MixedSchemeLoad`]
/// when a file is tagged and another direct; `RecordsUnreadable` for an empty list.
pub fn scheme_of_files(files: &[PathBuf]) -> Result<RecordsScheme, RecordsRefusal> {
    let mut first: Option<(RecordsScheme, &PathBuf)> = None;
    for file in files {
        let scheme = records_scheme(file)?;
        match first {
            None => first = Some((scheme, file)),
            Some((seen, other)) if seen != scheme => {
                let (tagged, direct) = if seen == RecordsScheme::Tagged { (other, file) } else { (file, other) };
                return Err(RecordsRefusal::MixedSchemeLoad { tagged: tagged.clone(), direct: direct.clone() });
            }
            Some(_) => {}
        }
    }
    first.map(|(scheme, _)| scheme).ok_or_else(|| RecordsRefusal::RecordsUnreadable {
        records: PathBuf::new(),
        reason: "no records file to read".to_owned(),
    })
}

/// The text of the records file `records`, read through its journal's scheme: [`records_scheme`] first, then the
/// file's bytes; a direct file passes [`verify_direct_bytes`] on THOSE bytes before any line is parsed; then every
/// non-empty line is parsed and must agree with the journal (as [`read_records_file`]). For a reader that keeps the
/// lines as text (a byte count per record, a tool that parses the text itself).
///
/// # Errors
///
/// As [`read_records_file`].
pub fn read_records_text(records: &Path) -> Result<(RecordsScheme, String), RecordsRefusal> {
    let (scheme, text, _) = admitted_text(records)?;
    for_each_record(records, scheme, &text, |_, _, _| {})?;
    Ok((scheme, text))
}

/// The records file `records` read through its journal's scheme (module documentation): [`records_scheme`] first; the
/// file's bytes; a DIRECT file passes [`verify_direct_bytes`] on those bytes BEFORE any line is parsed (a line cut
/// mid-way is `DirectRunNotFinished`, not a JSON error); then every non-empty line is a JSON record that agrees with
/// the journal: a tagged file holds no record of the direct method ([`is_direct_record`]), a direct file only
/// records of the direct method ([`LORENTZ_SCHEME`] = [`DIRECT_SCHEME`], which every record of a direct run carries).
///
/// # Errors
///
/// [`RecordsRefusal::SchemeUndeclared`]; [`RecordsRefusal::Completion`] (`DirectRunNotFinished`, also a direct
/// journal without its records file, or `DirectCompletionUnreadable`); [`RecordsRefusal::SchemeContradiction`];
/// [`RecordsRefusal::RecordsMissing`] (a tagged journal without its records file);
/// [`RecordsRefusal::RecordsUnreadable`] (a tagged file that cannot be read, a file that is not UTF-8, a line that is
/// not JSON).
pub fn read_records_file(records: &Path) -> Result<RecordsFile, RecordsRefusal> {
    let (scheme, text, completion) = admitted_text(records)?;
    let (mut lines, mut line_sha256, mut record_sha256) = (Vec::new(), Vec::new(), Vec::new());
    for_each_record(records, scheme, &text, |number, line, record| {
        lines.push((number, record));
        line_sha256.push(crate::group_graphs::sha256_hex(line.as_bytes()));
        record_sha256.push(crate::group_graphs::sha256_hex(format!("{line}\n").as_bytes()));
    })?;
    // the completion of a direct run was checked on these bytes
    let sha256 = completion.as_ref().map_or_else(|| crate::group_graphs::sha256_hex(text.as_bytes()), |c| c.records_sha256.clone());
    Ok(RecordsFile { scheme, records: lines, line_sha256, record_sha256, completion, sha256 })
}

/// The scheme, the text and (direct) the completion of `records`, the completion checked before any line is parsed.
fn admitted_text(records: &Path) -> Result<(RecordsScheme, String, Option<Completion>), RecordsRefusal> {
    let scheme = records_scheme(records)?;
    let bytes = std::fs::read(records).map_err(|error| match scheme {
        // as the completion check: a records file of the run that does not exist is its refusal, any other I/O error
        // no verdict
        RecordsScheme::Direct => RecordsRefusal::Completion(match error.kind() {
            std::io::ErrorKind::NotFound => CompletionError::DirectRunNotFinished {
                records: records.to_owned(),
                reason: format!("the records file cannot be read ({error})"),
            },
            _ => CompletionError::DirectCompletionUnreadable {
                records: records.to_owned(),
                reason: format!("the records file cannot be read ({error})"),
            },
        }),
        // A tagged run's journal without its records file is refused by name
        RecordsScheme::Tagged if error.kind() == std::io::ErrorKind::NotFound => {
            RecordsRefusal::RecordsMissing { records: records.to_owned(), journal: journal_path(records) }
        }
        RecordsScheme::Tagged => RecordsRefusal::RecordsUnreadable {
            records: records.to_owned(),
            reason: format!("the records file cannot be read ({error})"),
        },
    })?;
    let completion = match scheme {
        RecordsScheme::Direct => Some(verify_direct_bytes(records, &bytes)?),
        RecordsScheme::Tagged => None,
    };
    let text = String::from_utf8(bytes).map_err(|_| RecordsRefusal::RecordsUnreadable {
        records: records.to_owned(),
        reason: "not UTF-8".to_owned(),
    })?;
    Ok((scheme, text, completion))
}

/// Every non-empty line of `text` parsed, checked against the journal's scheme, and handed to `each`.
fn for_each_record(
    records: &Path,
    scheme: RecordsScheme,
    text: &str,
    mut each: impl FnMut(usize, &str, Value),
) -> Result<(), RecordsRefusal> {
    for (index, line) in text.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let number = index + 1;
        let record: Value = serde_json::from_str(line).map_err(|error| RecordsRefusal::RecordsUnreadable {
            records: records.to_owned(),
            reason: format!("line {number} is not JSON ({error})"),
        })?;
        let contradiction = match scheme {
            RecordsScheme::Tagged if is_direct_record(&record) => {
                Some("a record of the direct method in a file whose journal begins a tagged run".to_owned())
            }
            RecordsScheme::Direct if record[LORENTZ_SCHEME] != DIRECT_SCHEME => Some(format!(
                "a record with the lorentz_scheme {} in a file whose journal begins a {DIRECT_SCHEME} run",
                record[LORENTZ_SCHEME]
            )),
            _ => None,
        };
        if let Some(reason) = contradiction {
            return Err(RecordsRefusal::SchemeContradiction { records: records.to_owned(), line: number, reason });
        }
        each(number, line, record);
    }
    Ok(())
}
