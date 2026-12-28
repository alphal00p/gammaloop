//! A crosscheck of the programs of one commit on real files.
//!
//! A [`list::List`] names entries. An entry has inputs, which are found by their SHA-256,
//! calls of programs, and what the calls must give: an output of given bytes, an output equal
//! to an input but for named fields, or a refusal with a given name and line. Every field that
//! is left out of a comparison has its reason in the list, and both values are shown. Every
//! entry ends in one [`Verdict`]; an entry that was not run is never counted as passed. The
//! program knows nothing about the files beyond this.
//!
//! What a crosscheck cannot show stands in [`LIMIT`].
//!
//! ```
//! let list = crosscheck::list::List::parse(
//!     r#"
//!     format = 1
//!
//!     [[entry]]
//!     name = "sum"
//!     finds = "a wrong weight in a large sum"
//!     cost = { core_hours = 0.1, memory_gib = 1.0, licence = false }
//!
//!     [[entry.input]]
//!     name = "terms.json"
//!     sha256 = "0000000000000000000000000000000000000000000000000000000000000000"
//!     bytes = 1024
//!     made = { program = "terms", commit = "0123abc", call = "terms --all", date = "2026-01-31" }
//!
//!     [[entry.input]]
//!     name = "accepted.json"
//!     sha256 = "1111111111111111111111111111111111111111111111111111111111111111"
//!     bytes = 512
//!     made = { program = "sum", commit = "0123abc", call = "sum terms.json", date = "2026-01-31" }
//!
//!     [[entry.call]]
//!     program = "sum"
//!     arguments = ["terms.json", "--out", "sum.json"]
//!
//!     [[entry.expected]]
//!     file = "sum.json"
//!     like = "accepted.json"
//!     but_for = [{ field = "/made_by/commit", why = "the commit of the program" }]
//!     "#,
//! )
//! .unwrap();
//! assert_eq!(list.entries[0].name, "sum");
//! ```

pub mod compare;
pub mod digest;
pub mod list;
pub mod run;

use serde::{Deserialize, Serialize};

/// What a crosscheck does not show; the last line of every run.
pub const LIMIT: &str = "This finds changes against the reference files that the list names. \
    It is no independent check that these files are right.";

/// A call or a list that is refused before any entry runs.
#[derive(Debug, thiserror::Error)]
pub enum Refusal {
    #[error("the list is refused: {0}")]
    List(String),
    #[error("the program {program:?} is refused: {reason}")]
    Program { program: String, reason: String },
    #[error("the call is refused: {0}")]
    Call(String),
    #[error("{0}")]
    Io(#[from] std::io::Error),
}

/// The end of an entry.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "verdict", content = "detail", rename_all = "snake_case")]
pub enum Verdict {
    /// Every expected output is there and equal, but for the fields that the list leaves out.
    Equal,
    /// An output differs, at the place that is named, or is not there or cannot be read; or an
    /// expected refusal did not come, or a call changed an input.
    Different(String),
    /// The calls ended with the refusals that the entry names, and every expected output is
    /// equal.
    RefusedAsExpected(String),
    /// A call ended in another way than it should, or did not end within the limit.
    Refused(String),
    /// Nothing is known, for the reason that is named.
    NotRun(String),
}

impl Verdict {
    /// The five words, in the order of the last line.
    pub const WORDS: [&str; 5] = [
        "equal",
        "different",
        "refused as expected",
        "refused",
        "not run",
    ];

    /// The position of the word of this verdict in [`Self::WORDS`].
    pub fn index(&self) -> usize {
        match self {
            Self::Equal => 0,
            Self::Different(_) => 1,
            Self::RefusedAsExpected(_) => 2,
            Self::Refused(_) => 3,
            Self::NotRun(_) => 4,
        }
    }

    /// What stands beside the word.
    pub fn detail(&self) -> Option<&str> {
        match self {
            Self::Equal => None,
            Self::Different(detail)
            | Self::RefusedAsExpected(detail)
            | Self::Refused(detail)
            | Self::NotRun(detail) => Some(detail),
        }
    }
}
