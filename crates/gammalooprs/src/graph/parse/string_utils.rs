use feynkit_graph::symbols;
use feynkit_model::Model;
use symbolica::prelude::*;

use color_eyre::Result;
use eyre::{WrapErr, eyre};

fn escaped_dot_string(value: &str) -> String {
    let mut escaped = String::with_capacity(value.len());
    for c in value.chars() {
        match c {
            '\\' => escaped.push_str("\\\\"),
            '"' => escaped.push_str("\\\""),
            '\n' => escaped.push_str("\\n"),
            '\r' => escaped.push_str("\\r"),
            '\t' => escaped.push_str("\\t"),
            _ => escaped.push(c),
        }
    }
    escaped
}

/// Escapes raw text as a complete quoted DOT attribute value, including outer quotes.
/// Complete statement values remain semantic strings for Linnet's serializer to escape.
pub(crate) fn dot_attr_value(value: &str) -> String {
    format!("\"{}\"", escaped_dot_string(value))
}

pub trait ToQuoted {
    fn to_quoted(&self) -> String;
}

// impl ToQuoted for SmartString<LazyCompact> {
//     fn to_quoted(&self) -> String {
//         format!("\"{}\"", self)
//     }
// }

pub trait ToOrderedSimple {
    fn to_ordered_simple(&self) -> String;
}

impl<A> ToOrderedSimple for A
where
    A: AtomCore,
{
    fn to_ordered_simple(&self) -> String {
        self.to_canonically_ordered_string(
            CanonicalOrderingSettings::new()
                .include_namespace(false)
                .include_attributes(false)
                .hide_namespace(None),
        )
    }
}
impl<A> ToQuoted for A
where
    A: AtomCore,
{
    fn to_quoted(&self) -> String {
        // An explicit graph-local name can coincide with a tensor or active-model alias.
        self.to_canonically_ordered_string(
            CanonicalOrderingSettings::new()
                .include_namespace(true)
                .include_attributes(false)
                .hide_namespace(None),
        )
    }
}

pub trait FromStripedStr: Sized {
    fn strip_from(string: &str) -> Result<Self>;
}

pub trait StripParse {
    fn strip_parse<T: FromStripedStr>(&self) -> Result<T>;
}

impl StripParse for String {
    fn strip_parse<T: FromStripedStr>(&self) -> Result<T> {
        T::strip_from(self.as_str())
    }
}
impl StripParse for &String {
    fn strip_parse<T: FromStripedStr>(&self) -> Result<T> {
        T::strip_from(self.as_str())
    }
}
impl StripParse for &str {
    fn strip_parse<T: FromStripedStr>(&self) -> Result<T> {
        T::strip_from(self)
    }
}
impl FromStripedStr for String {
    fn strip_from(string: &str) -> Result<Self> {
        Ok(string
            .strip_prefix('"')
            .unwrap_or(string)
            .strip_suffix('"')
            .unwrap_or(string)
            .into())
    }
}

fn strip_outer_quotes(source: &str) -> &str {
    source
        .strip_prefix('"')
        .and_then(|quoted| quoted.strip_suffix('"'))
        .unwrap_or(source)
}

pub(crate) fn parse_expression_in_scope(
    source: &str,
    model: &Model,
    local_scalars: &[&str],
) -> Result<Atom> {
    symbols::parse_expression_in_scope(
        strip_outer_quotes(source),
        "gammalooprs",
        Some(model),
        local_scalars,
    )
    .wrap_err("Symbolica parsing error")
}

pub(crate) fn declared_local_scalar_name(source: &str) -> Option<String> {
    let expression = strip_outer_quotes(source).trim();
    let atom =
        symbols::parse_expression_in_scope(expression, "gammalooprs", None, &[expression]).ok()?;
    match atom.as_view() {
        AtomView::Var(var) => {
            let symbol = var.get_symbol();
            (symbol.get_namespace() == "gammalooprs").then(|| symbol.get_stripped_name().to_owned())
        }
        _ => None,
    }
}

impl FromStripedStr for bool {
    fn strip_from(s: &str) -> Result<Self> {
        Ok(s.strip_prefix('"')
            .unwrap_or(s)
            .strip_suffix('"')
            .unwrap_or(s)
            .parse()?)
    }
}
impl FromStripedStr for i32 {
    fn strip_from(s: &str) -> Result<Self> {
        Ok(s.strip_prefix('"')
            .unwrap_or(s)
            .strip_suffix('"')
            .unwrap_or(s)
            .parse()?)
    }
}
impl FromStripedStr for usize {
    fn strip_from(s: &str) -> Result<Self> {
        Ok(s.strip_prefix('"')
            .unwrap_or(s)
            .strip_suffix('"')
            .unwrap_or(s)
            .parse()?)
    }
}

/// Resolve a model entity named by redundant DOT attributes, rejecting
/// attributes that identify different entities.
pub(crate) fn consistent_dot_identity<T: Copy + PartialEq>(
    entity: &str,
    resolved: impl IntoIterator<Item = Option<Result<(&'static str, T)>>>,
    describe: impl Fn(T) -> String,
) -> Result<Option<T>> {
    let resolved = resolved.into_iter().flatten().collect::<Result<Vec<_>>>()?;
    let Some(&(_, first)) = resolved.first() else {
        return Ok(None);
    };
    if resolved.iter().any(|&(_, id)| id != first) {
        let identities = resolved
            .iter()
            .map(|&(attribute, id)| format!("{attribute} identifies {}", describe(id)))
            .collect::<Vec<_>>()
            .join(", ");
        return Err(eyre!("conflicting {entity} attributes: {identities}"));
    }
    Ok(Some(first))
}

#[cfg(test)]
mod tests {
    use linnet::parser::DotGraph;

    use super::dot_attr_value;

    const RAW_DOT_VALUE: &str = "quote:\" slash:\\ lf:\n cr:\r tab:\t";
    const ESCAPED_DOT_VALUE: &str = r#"quote:\" slash:\\ lf:\n cr:\r tab:\t"#;

    #[test]
    fn dot_values_escape_quoted_string_content() {
        assert_eq!(
            dot_attr_value(RAW_DOT_VALUE),
            format!(r#""{ESCAPED_DOT_VALUE}""#)
        );
    }

    #[test]
    fn dot_statement_value_survives_dot_round_trip() {
        let mut graph: DotGraph = DotGraph::from_string("digraph G {}").unwrap();
        graph
            .global_data
            .statements
            .insert("escaped".to_string(), RAW_DOT_VALUE.to_string());

        let reparsed: DotGraph = DotGraph::from_string(graph.debug_dot()).unwrap();

        assert_eq!(reparsed.global_data.statements["escaped"], RAW_DOT_VALUE);
    }

    #[test]
    fn literal_multiline_dot_string_is_preserved() {
        let graph: DotGraph = DotGraph::from_string(
            "digraph G { graph [embedded=\"schema_version = 1\n\ncuts = []\"] }",
        )
        .unwrap();

        assert_eq!(
            graph.global_data.statements["embedded"],
            "schema_version = 1\n\ncuts = []"
        );
    }

    #[test]
    fn dot_statements_preserve_unicode_and_embedded_language_escapes() {
        let raw = "eta:η theta:θ regex:\\d quote:\" newline:\n";
        let mut graph: DotGraph = DotGraph::from_string("digraph G {}").unwrap();
        graph
            .global_data
            .statements
            .insert("embedded".into(), raw.into());
        let reparsed: DotGraph = DotGraph::from_string(graph.debug_dot()).unwrap();
        assert_eq!(reparsed.global_data.statements["embedded"], raw);
    }
}
