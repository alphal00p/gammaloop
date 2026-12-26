//! The DOT of a graph, as the second contraction reads it (its own small reader).
//!
//! Read: the graph's `feynkit_name` (its id); per vertex `id` and `interaction` (the rule) and the label integers
//! `lab(<label id>,<vertex id>)` in its `numerator` when present; per edge `id`, `particle`, `directed`,
//! `source_slot`, `target_slot` (0-based leg positions) and `external` (JSON: `index`, `state`).

use std::collections::BTreeMap;

use serde_json::Value;

use super::{Result, SecondError};

fn dot_err(file: &str, why: impl Into<String>) -> SecondError {
    SecondError::Dot(format!("{file}: {}", why.into()))
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DotVertex {
    pub node: String,
    pub id: i64,
    pub rule: String,
    /// `(label id, vertex integer)` pairs found in the numerator.
    pub labels: Vec<(i64, i64)>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DotEdge {
    pub id: i64,
    pub source: String,
    pub target: String,
    pub particle: String,
    pub directed: bool,
    pub source_slot: usize,
    pub target_slot: usize,
    /// `(index, state)` of an external edge.
    pub external: Option<(usize, String)>,
}

#[derive(Clone, Debug)]
pub struct DotGraph {
    pub name: String,
    pub vertices: Vec<DotVertex>,
    pub edges: Vec<DotEdge>,
}

/// The statements of a DOT body: `(lhs, Option<rhs>, attributes)` for `a [..]` and `a -> b [..]`.
fn statements(
    text: &str,
    file: &str,
) -> Result<Vec<(String, Option<String>, BTreeMap<String, String>)>> {
    let chars: Vec<char> = text.chars().collect();
    let open = text.find('{').ok_or_else(|| dot_err(file, "no '{'"))?;
    let mut i = text[..open].chars().count() + 1;
    let mut out = Vec::new();
    let skip_ws = |i: &mut usize| {
        while *i < chars.len() && chars[*i].is_whitespace() {
            *i += 1;
        }
    };
    let ident = |i: &mut usize| -> String {
        let s = *i;
        while *i < chars.len()
            && (chars[*i].is_alphanumeric() || chars[*i] == '_' || chars[*i] == '.')
        {
            *i += 1;
        }
        chars[s..*i].iter().collect()
    };
    loop {
        skip_ws(&mut i);
        if i >= chars.len() {
            return Err(dot_err(file, "the body is not closed"));
        }
        if chars[i] == '}' {
            break;
        }
        let lhs = ident(&mut i);
        if lhs.is_empty() {
            return Err(dot_err(
                file,
                format!("unreadable statement at character {i}"),
            ));
        }
        skip_ws(&mut i);
        let mut rhs = None;
        if i + 1 < chars.len() && chars[i] == '-' && chars[i + 1] == '>' {
            i += 2;
            skip_ws(&mut i);
            rhs = Some(ident(&mut i));
            skip_ws(&mut i);
        }
        let mut attrs = BTreeMap::new();
        if i < chars.len() && chars[i] == '[' {
            i += 1;
            loop {
                skip_ws(&mut i);
                if i >= chars.len() {
                    return Err(dot_err(file, "an attribute list is not closed"));
                }
                if chars[i] == ']' {
                    i += 1;
                    break;
                }
                if chars[i] == ',' {
                    i += 1;
                    continue;
                }
                let k = ident(&mut i);
                skip_ws(&mut i);
                if k.is_empty() || i >= chars.len() || chars[i] != '=' {
                    return Err(dot_err(
                        file,
                        format!("unreadable attribute at character {i}"),
                    ));
                }
                i += 1;
                skip_ws(&mut i);
                let v = if chars[i] == '"' {
                    i += 1;
                    let mut s = String::new();
                    while i < chars.len() && chars[i] != '"' {
                        if chars[i] == '\\' && i + 1 < chars.len() {
                            s.push(chars[i + 1]);
                            i += 2;
                        } else {
                            s.push(chars[i]);
                            i += 1;
                        }
                    }
                    i += 1;
                    s
                } else {
                    let s = i;
                    while i < chars.len()
                        && !matches!(chars[i], ',' | ']')
                        && !chars[i].is_whitespace()
                    {
                        i += 1;
                    }
                    chars[s..i].iter().collect()
                };
                attrs.insert(k, v);
            }
        }
        skip_ws(&mut i);
        if i < chars.len() && chars[i] == ';' {
            i += 1;
        }
        out.push((lhs, rhs, attrs));
    }
    Ok(out)
}

/// The `lab(<int>,<int>)` pairs of a numerator text (the head may carry a namespace prefix).
fn labels_of(numerator: &str) -> Vec<(i64, i64)> {
    let mut out = Vec::new();
    let mut rest = numerator;
    while let Some(p) = rest.find("lab(") {
        let before_ok = p == 0
            || !rest[..p]
                .chars()
                .last()
                .is_some_and(|c| c.is_alphanumeric() || c == '_');
        let after = &rest[p + 4..];
        if before_ok
            && let Some(close) = after.find(')')
            && let Some((a, b)) = after[..close].split_once(',')
            && let (Ok(a), Ok(b)) = (a.trim().parse::<i64>(), b.trim().parse::<i64>())
        {
            out.push((a, b));
        }
        rest = after;
    }
    out
}

impl DotGraph {
    /// Reads a DOT file's text.
    ///
    /// # Errors
    ///
    /// A missing attribute, an unreadable statement, by name.
    pub fn parse(text: &str, file: &str) -> Result<DotGraph> {
        let mut name = None;
        let mut vertices = Vec::new();
        let mut edges = Vec::new();
        for (lhs, rhs, attrs) in statements(text, file)? {
            let get = |k: &str| -> Result<&String> {
                attrs
                    .get(k)
                    .ok_or_else(|| dot_err(file, format!("statement {lhs}: no attribute {k}")))
            };
            match (lhs.as_str(), rhs) {
                ("graph", None) => name = attrs.get("feynkit_name").cloned(),
                ("node" | "edge", None) => {}
                (_, None) => {
                    if attrs.get("style").map(String::as_str) == Some("invis")
                        && !attrs.contains_key("interaction")
                    {
                        continue;
                    }
                    let id = get("id")?
                        .parse::<i64>()
                        .map_err(|_| dot_err(file, format!("vertex {lhs}: id")))?;
                    vertices.push(DotVertex {
                        node: lhs.clone(),
                        id,
                        rule: get("interaction")?.clone(),
                        labels: attrs
                            .get("numerator")
                            .map(|n| labels_of(n))
                            .unwrap_or_default(),
                    });
                }
                (_, Some(target)) => {
                    let slot = |k: &str| -> Result<usize> {
                        get(k)?
                            .parse::<usize>()
                            .map_err(|_| dot_err(file, format!("edge {lhs} -> {target}: {k}")))
                    };
                    let external = match attrs.get("external").map(String::as_str) {
                        None | Some("null") => None,
                        Some(j) => {
                            let v: Value = serde_json::from_str(j).map_err(|e| {
                                dot_err(file, format!("edge {lhs} -> {target}: external {e}"))
                            })?;
                            let idx = v["index"].as_u64().ok_or_else(|| {
                                dot_err(
                                    file,
                                    format!("edge {lhs} -> {target}: external without index"),
                                )
                            })? as usize;
                            let state = v["state"].as_str().unwrap_or_default().to_owned();
                            Some((idx, state))
                        }
                    };
                    edges.push(DotEdge {
                        id: get("id")?
                            .parse::<i64>()
                            .map_err(|_| dot_err(file, format!("edge {lhs} -> {target}: id")))?,
                        source: lhs.clone(),
                        target: target.clone(),
                        particle: get("particle")?.clone(),
                        directed: get("directed")? == "true",
                        source_slot: slot("source_slot")?,
                        target_slot: slot("target_slot")?,
                        external,
                    });
                }
            }
        }
        Ok(DotGraph {
            name: name.ok_or_else(|| dot_err(file, "no graph attribute feynkit_name"))?,
            vertices,
            edges,
        })
    }
}
