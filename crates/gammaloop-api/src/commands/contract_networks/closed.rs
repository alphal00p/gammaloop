//! The elements that the contraction closed by their momentum conservation, of all graphs of a class sum: a list beside
//! the class record, which itself does not name them.

use std::collections::BTreeMap;
use std::fmt;
use std::path::{Path, PathBuf};

use feynkit_renorm::campaign::ClosedElement;
use serde::{Deserialize, Serialize};

/// The schema of the list.
pub const CLOSED_SCHEMA: &str = "gamma5.multiplet.closed_elements/1";

/// The list of the class record `class_record`: `class.json` has `class.closed_elements.json`.
pub fn closed_list(class_record: &Path) -> PathBuf {
    class_record.with_extension("closed_elements.json")
}

/// The closed elements by their graph, as the contracted lines state them.
pub type Closed = BTreeMap<String, Vec<ClosedElement>>;

/// How many graphs, elements and marked terms: the terms of both mass states.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Counts {
    pub graphs: usize,
    pub elements: usize,
    pub terms: usize,
}

impl Counts {
    pub fn of(closed: &Closed) -> Self {
        let elements = || closed.values().flatten();
        Self {
            graphs: closed.len(),
            elements: elements().count(),
            terms: elements().flat_map(|element| &element.closed).map(|closed| closed.terms).sum(),
        }
    }
}

impl fmt::Display for Counts {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self { graphs, elements, terms } = self;
        write!(f, "closed by the conservation of the element: {terms} marked terms in {elements} elements of {graphs} graphs")
    }
}

/// The list. A class without such an element has one too, with zero counts.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClosedInClass {
    /// [`CLOSED_SCHEMA`].
    pub schema: String,
    pub class: String,
    /// The class record that it stands beside.
    pub class_record_sha256: String,
    pub counts: Counts,
    pub graphs: Closed,
}
