//! THE WRITER HEAD TABLE: the BMHV heads the writer may emit, ONE table the writer itself uses.
//!
//! Two rows, keyed by the ruled names `bmhv::bar` and `bmhv::hat` (the readers' [`crate::closed_list::RULED_HEADS`]).
//! Each row has one argument, stands in a Lorentz structure only, is opaque, and carries its v2 SPELLING: the UFO
//! wrapper the format-2 writer writes around a barred or hatted index, `Bar(x)` and `Hat(x)`. These are the readers'
//! census rows `(Kind::Lorentz, "Bar", 1)` and `(Kind::Lorentz, "Hat", 1)` of [`crate::closed_list::HEADS`]. The writer
//! does not port the format-1 markers `bmhv::bar(x)`/`bmhv::hat(x)` (`writer.rs`, module doc, "Not ported").
//!
//! The writer USES the table:
//! - the `Printer` of `writer.rs` marks an index by a row (`mark`) and renders it with the row's spelling (`render`);
//! - the parameter mapping of `writer/params.rs` takes the space word of its readable formulas (`bar`, `hat`) from the
//!   row ([`WriterHead::space`]);
//! - the UFO name check of `writer.rs` (`symbol_table`) reserves the rows' spellings.
//!
//! Any other marker is refused AT EMISSION, by name: [`WRITER_HEAD_NOT_IN_TABLE`] ([`row`]). The output bytes are
//! those of the writer before the table.
//!
//! the table's NAMES equal `RULED_HEADS`; the table's SPELLINGS, with arity 1, are exactly the `Kind::Lorentz` census
//! rows `Bar`/1 and `Hat`/1 of `HEADS`. The readers take the table; this module does not change theirs.

use crate::closed_list::Kind;

use super::WriterError;

/// One BMHV head the writer may emit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WriterHead {
    /// The ruled name, the key (`bmhv::bar`, `bmhv::hat`).
    pub name: &'static str,
    /// Its number of arguments: one.
    pub arity: usize,
    /// The only kind of structure it stands in: a Lorentz structure.
    pub kind: Kind,
    /// Opaque: no reader applies an identity to it.
    pub opaque: bool,
    /// Its v2 spelling: the wrapper the format-2 writer writes around the index (`Bar`, `Hat`).
    pub spelling: &'static str,
}

impl WriterHead {
    /// The space the head marks, as the readable formulas name it: the ruled name without its namespace (`bar`,
    /// `hat`).
    #[must_use]
    pub fn space(&self) -> &'static str {
        let name: &'static str = self.name;
        name.rsplit("::").next().unwrap_or(name)
    }
}

/// THE TABLE: exactly two rows, in this order. An index marked by both is refused by the writer (a barred slot
/// contracted with a hatted one: a term that vanishes, never written with one row's spelling).
pub const WRITER_HEADS: &[WriterHead] = &[
    WriterHead {
        name: "bmhv::bar",
        arity: 1,
        kind: Kind::Lorentz,
        opaque: true,
        spelling: "Bar",
    },
    WriterHead {
        name: "bmhv::hat",
        arity: 1,
        kind: Kind::Lorentz,
        opaque: true,
        spelling: "Hat",
    },
];

/// The ruled name of the four-dimensional (barred) space: the key of the table's first row.
pub const BAR: &str = "bmhv::bar";

/// The ruled name of the evanescent (hatted) space: the key of the table's second row.
pub const HAT: &str = "bmhv::hat";

/// The refusal of a marker outside the table, by name.
pub const WRITER_HEAD_NOT_IN_TABLE: &str = "WriterHeadNotInTable";

/// The row of the ruled name `name`, with its position in [`WRITER_HEADS`].
///
/// # Errors
///
/// [`WRITER_HEAD_NOT_IN_TABLE`] naming the marker: a name the table does not hold (refused at emission).
pub fn row(name: &str) -> Result<(usize, &'static WriterHead), WriterError> {
    WRITER_HEADS
        .iter()
        .enumerate()
        .find(|(_, h)| h.name == name)
        .ok_or_else(|| {
            let held: Vec<&str> = WRITER_HEADS.iter().map(|h| h.name).collect();
            WriterError::HeadNotInTable(format!(
                "the marker `{name}` is not in the writer head table (writer::heads::WRITER_HEADS: {}); refused at emission",
                held.join(", ")
            ))
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The two equalities of the table of heads, checked here too (the test is the binding one): the names are
    /// the readers' ruled heads; each spelling with arity 1 is a `Kind::Lorentz` census row of the readers'
    /// table.
    #[test]
    fn the_names_are_the_ruled_heads_and_the_spellings_the_census_rows() {
        let names: Vec<(Kind, &str, usize)> =
            WRITER_HEADS.iter().map(|h| (h.kind, h.name, h.arity)).collect();
        assert_eq!(names.as_slice(), crate::closed_list::RULED_HEADS);
        let spellings: Vec<(Kind, &str, usize)> =
            WRITER_HEADS.iter().map(|h| (h.kind, h.spelling, h.arity)).collect();
        assert_eq!(spellings, [(Kind::Lorentz, "Bar", 1), (Kind::Lorentz, "Hat", 1)]);
        for s in &spellings {
            assert!(crate::closed_list::HEADS.contains(s), "{s:?} is not a census row of the readers' table");
        }
        assert!(WRITER_HEADS.iter().all(|h| h.opaque));
        assert_eq!(
            WRITER_HEADS.iter().map(WriterHead::space).collect::<Vec<_>>(),
            ["bar", "hat"]
        );
        assert_eq!(
            (row(BAR).map(|r| r.0).ok(), row(HAT).map(|r| r.0).ok()),
            (Some(0), Some(1))
        );
    }
}
