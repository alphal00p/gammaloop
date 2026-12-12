use std::borrow::Borrow;
use std::collections::BTreeMap;
use std::fmt::Display;
use std::str::FromStr;

use itertools::Either;

use crate::half_edge::NodeIndex;

use super::syntax::Attr;
use super::{dot_id, dot_value, DotParseError, ExplicitIdKind, GlobalData};

#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)
)]
#[cfg_attr(feature = "rkyv", archive(check_bytes))]
pub struct DotVertexData {
    pub name: Option<String>,
    pub index: Option<NodeIndex>,
    pub payload: Option<Vec<u8>>,
    pub statements: BTreeMap<String, String>,
}

/// A node statement as the DOT writers emit it, without punctuation.
pub(super) struct DotNodeStatement {
    /// The DOT identifier: the quoted name, or the written index of an unnamed node.
    pub(super) identifier: String,
    /// The attribute list without brackets; empty when there is nothing to write.
    pub(super) attributes: String,
}

impl DotVertexData {
    pub fn remove_common(&mut self, common: &GlobalData) {
        self.statements.retain(|k, v| {
            if let Some(common_value) = common.node_statements.get(k) {
                v != common_value
            } else {
                true
            }
        });
    }
    pub fn name(&self) -> Option<&str> {
        if let Some(d) = self.statements.get("name") {
            Some(d.as_str())
        } else {
            self.name.as_deref()
        }
    }

    pub fn format(&self, template: impl AsRef<str>) -> String {
        let mut result = template.as_ref().to_owned();

        // Find all occurrences of {key} in the template
        for (key, value) in &self.statements {
            let placeholder = format!("{{{key}}}");
            result = result.replace(&placeholder, value);
        }

        // Remove any remaining {whatever} patterns
        while let Some(start) = result.find('{') {
            if let Some(end) = result[start..].find('}') {
                result.replace_range(start..=start + end, "");
            } else {
                break;
            }
        }

        result
    }

    pub fn empty() -> Self {
        DotVertexData {
            index: None,
            name: None,
            payload: None,
            statements: BTreeMap::new(),
        }
    }

    pub fn extend(&mut self, other: Self) {
        self.statements.extend(other.statements);
    }

    pub fn get<Q: Ord + ?Sized, F: FromStr>(&self, key: &Q) -> Option<Result<F, F::Err>>
    where
        String: Borrow<Q>,
    {
        self.statements.get(key).map(|s| s.parse())
    }

    pub fn add_statement(&mut self, key: impl ToString, value: impl ToString) {
        self.statements.insert(key.to_string(), value.to_string());
    }

    pub fn try_id_from_name(&mut self) {
        if self.index.is_none() {
            if let Some(name) = self.name.clone() {
                if let Ok(id) = name.parse::<usize>() {
                    self.index = Some(NodeIndex(id));
                    self.name = None;
                }
            }
        }
    }

    /// The statement of this node written at `index`, leaving out the node
    /// defaults of `global`.
    ///
    /// A named node carries `id=<index>` as its first attribute, so the parser
    /// restores its index whatever the order of the names. An unnamed node is
    /// identified by `index` itself and has no `id` attribute. The advisory
    /// [`Self::index`] is not consulted.
    pub(super) fn dot_statement(&self, index: usize, global: &GlobalData) -> DotNodeStatement {
        // A statement named `id` would override the written index on reading.
        let statements = self
            .written_statements()
            .filter(|(key, value)| {
                key.as_str() != "id" && global.node_statements.get(*key) != Some(*value)
            })
            .map(|(key, value)| format!("{}={}", dot_id(key), dot_value(value)));
        let (identifier, id) = match &self.name {
            Some(name) => (dot_id(name), Some(format!("id={index}"))),
            None => (index.to_string(), None),
        };
        DotNodeStatement {
            identifier,
            attributes: id
                .into_iter()
                .chain(statements)
                .collect::<Vec<_>>()
                .join(" "),
        }
    }

    /// The statements the DOT writers emit: all but the drawing-internal
    /// `__linnest-` keys.
    fn written_statements(&self) -> impl Iterator<Item = (&String, &String)> {
        (self.statements.iter()).filter(|(key, _)| !key.starts_with("__linnest-"))
    }

    /// The data of a DOT node named `name` with the attributes of its node
    /// statements, or the statements of an invisible node, which stands for the
    /// missing endpoint of dangling edges.
    pub(crate) fn from_parser(
        name: &str,
        attrs: Vec<Attr<'_>>,
        global: &GlobalData,
    ) -> Result<Either<Self, BTreeMap<String, String>>, DotParseError> {
        let mut is_dangling = false;
        let mut index = global
            .node_statements
            .get("id")
            .map(|value| {
                value.parse::<usize>().map(NodeIndex).map_err(|source| {
                    DotParseError::InvalidExplicitId {
                        kind: ExplicitIdKind::Node,
                        value: value.clone(),
                        source,
                    }
                })
            })
            .transpose()?;
        let mut node_statements = BTreeMap::new();
        for (key, value) in attrs {
            match key.as_ref() {
                "style" => {
                    if value == "invis" {
                        is_dangling = true
                    }
                }
                "id" => {
                    index = Some(NodeIndex(value.parse::<usize>().map_err(|source| {
                        DotParseError::InvalidExplicitId {
                            kind: ExplicitIdKind::Node,
                            value: value.to_string(),
                            source,
                        }
                    })?));
                }
                _ => {
                    node_statements.insert(key.into_owned(), value.into_owned());
                }
            }
        }

        if is_dangling {
            Ok(Either::Right(node_statements))
        } else {
            let mut statements = global.node_statements.clone();
            statements.remove("id");
            statements.extend(node_statements);

            let mut node = DotVertexData {
                name: Some(name.to_owned()),
                index,
                payload: None,
                statements,
            };

            node.try_id_from_name();
            Ok(Either::Left(node))
        }
    }
}

impl Display for DotVertexData {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut first = true;
        // if let Some(id) = self.name() {
        //     first = false;
        //     write!(f, "name={id}")?;
        // }
        for (key, value) in self.written_statements() {
            if !first {
                write!(f, " ")?;
            }
            write!(f, "{}={}", dot_id(key), dot_value(value))?;
            first = false;
        }
        Ok(())
    }
}
