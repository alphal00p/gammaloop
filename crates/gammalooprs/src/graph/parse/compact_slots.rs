//! Half-edge slot spellings of compact DOT input, before FeynKit reads it.

use std::collections::BTreeMap;

use color_eyre::Result;
use eyre::Context;
use feynkit_graph::{DotDialect, DotKeys};
use linnet::parser::DotGraph;
use symbolica::atom::{Atom, AtomCore};

use crate::graph::dot_keys::RuntimeDotKeys;
use crate::model::Model;
use crate::numerator::aind::CompactSlotSpelling;

use super::string_utils;

/// How a DOT attribute holds half-edge slots.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SlotAttribute {
    /// A symbolic expression.
    Expression,
    /// A JSON list of logical ports, each a symbolic expression.
    Ports,
}

/// The attributes of a compact DOT graph that FeynKit reads as expressions with slots,
/// in their compact and annotated spellings.
const GRAPH_ATTRIBUTES: [(&str, SlotAttribute); 8] = [
    (DotKeys::NUM, SlotAttribute::Expression),
    (DotKeys::NUMERATOR_PREFACTOR, SlotAttribute::Expression),
    (DotKeys::NUMERATOR, SlotAttribute::Expression),
    (DotKeys::NUM_INTERFACE, SlotAttribute::Ports),
    (DotKeys::PROJECTOR, SlotAttribute::Expression),
    (DotKeys::OVERALL_FACTOR, SlotAttribute::Expression),
    (DotKeys::NUMERATOR_PREFACTOR_INTERFACE, SlotAttribute::Ports),
    (DotKeys::PROJECTOR_INTERFACE, SlotAttribute::Ports),
];

/// The vertex and edge attributes of compact DOT that FeynKit reads with slots.
const LOCAL_ATTRIBUTES: [(&str, SlotAttribute); 3] = [
    (DotKeys::NUM, SlotAttribute::Expression),
    (DotKeys::NUMERATOR, SlotAttribute::Expression),
    (DotKeys::NUM_INTERFACE, SlotAttribute::Ports),
];

/// Resolve GammaLoop expression names (active-model scalars, canonical graph
/// and tensor heads, graph-local `params`, and edge-local `eid`/`source`/`sink`)
/// and normalize compact one-argument half-edge slots before FeynKit reads the
/// graph.
///
/// Annotated exports carry canonical expressions and native slots, so they are
/// unchanged. Runtime DOT resolves public expression names without renaming
/// native slots. Compact DOT additionally renames a graph written only with
/// `hedge(h)` slots to `hedge(h, 1)` and refuses a graph mixing the two
/// spellings. An expression that does not parse is left for FeynKit to report.
pub(crate) fn normalize_compact_slots(parsed: &mut DotGraph, model: &Model) -> Result<()> {
    if DotDialect::of(parsed) == DotDialect::Annotated {
        return Ok(());
    }
    let local_names =
        declared_param_locals(parsed.global_data.statements.get(RuntimeDotKeys::PARAMS));
    let local_scalars = local_names.iter().map(String::as_str).collect::<Vec<_>>();
    let mut edge_locals = Vec::with_capacity(local_scalars.len() + 3);
    edge_locals.extend_from_slice(&local_scalars);
    edge_locals.extend(["eid", "source", "sink"]);

    let renames = if is_runtime_dot(parsed) {
        false
    } else {
        let mut spelling = CompactSlotSpelling::default();
        visit_slot_attributes(parsed, |value, attribute, is_edge| {
            let locals = if is_edge {
                &edge_locals
            } else {
                &local_scalars
            };
            for expression in expressions(value, attribute, model, locals) {
                spelling.record(expression.as_view());
            }
            Ok(())
        })?;
        spelling.is_one_argument().with_context(|| {
            format!(
                "Graph '{}' mixes one- and two-argument half-edge slots",
                parsed.global_data.name
            )
        })?
    };

    visit_slot_attributes(parsed, |value, attribute, is_edge| {
        let locals = if is_edge {
            &edge_locals
        } else {
            &local_scalars
        };
        match attribute {
            SlotAttribute::Expression => {
                if let Ok(expression) =
                    string_utils::parse_expression_in_scope(value, model, locals)
                {
                    let resolved = if renames {
                        CompactSlotSpelling::rename(&expression)
                    } else {
                        expression
                    };
                    *value = resolved.to_canonical_string();
                }
            }
            SlotAttribute::Ports => {
                if let Ok(ports) = serde_json::from_str::<Vec<String>>(value)
                    && let Ok(ports) = ports
                        .iter()
                        .map(|port| string_utils::parse_expression_in_scope(port, model, locals))
                        .collect::<Result<Vec<_>>>()
                {
                    let resolved = ports
                        .iter()
                        .map(|port| {
                            if renames {
                                CompactSlotSpelling::rename(port)
                            } else {
                                port.clone()
                            }
                        })
                        .map(|port| port.to_canonical_string())
                        .collect::<Vec<_>>();
                    *value = serde_json::to_string(&resolved)?;
                }
            }
        }
        Ok(())
    })
}

/// Bare local scalar names declared in a graph's `params` attribute.
pub(crate) fn declared_param_locals(params: Option<&String>) -> Vec<String> {
    let Some(params) = params else {
        return Vec::new();
    };
    params
        .split(';')
        .map(str::trim)
        .filter(|entry| !entry.is_empty())
        .filter_map(string_utils::declared_local_scalar_name)
        .collect()
}

/// GammaLoop's runtime DOT dialect, whose expressions already use native slots.
fn is_runtime_dot(parsed: &DotGraph) -> bool {
    let attributes = &parsed.global_data.statements;
    attributes.contains_key(RuntimeDotKeys::GAMMALOOP_RUNTIME)
        || attributes.contains_key(RuntimeDotKeys::CANONICAL_CUTS_REQUIRED)
        || (attributes.contains_key(DotKeys::PROJECTOR)
            && parsed
                .iter_nodes()
                .all(|(_, _, vertex)| vertex.statements.contains_key(DotKeys::NUM))
            && parsed
                .iter_edges()
                .all(|(_, _, edge)| edge.data.statements.contains_key(DotKeys::NUM))
            && parsed.iter_hedges().all(|(_, hedge)| {
                hedge
                    .statement
                    .as_ref()
                    .is_some_and(|value| value.contains("ufo_order"))
            }))
}

/// The parseable expressions of one attribute value.
fn expressions(value: &str, attribute: SlotAttribute, model: &Model, locals: &[&str]) -> Vec<Atom> {
    match attribute {
        SlotAttribute::Expression => string_utils::parse_expression_in_scope(value, model, locals)
            .into_iter()
            .collect(),
        SlotAttribute::Ports => serde_json::from_str::<Vec<String>>(value)
            .map(|ports| {
                ports
                    .iter()
                    .filter_map(|port| {
                        string_utils::parse_expression_in_scope(port, model, locals).ok()
                    })
                    .collect()
            })
            .unwrap_or_default(),
    }
}

/// Visit every slot-carrying attribute value of the graph, its vertices and its edges.
fn visit_slot_attributes(
    parsed: &mut DotGraph,
    mut visit: impl FnMut(&mut String, SlotAttribute, bool) -> Result<()>,
) -> Result<()> {
    let mut visit_statements = |statements: &mut BTreeMap<String, String>,
                                attributes: &[(&str, SlotAttribute)],
                                is_edge: bool|
     -> Result<()> {
        for (key, attribute) in attributes {
            if let Some(value) = statements.get_mut(*key) {
                visit(value, *attribute, is_edge)?;
            }
        }
        Ok(())
    };
    visit_statements(&mut parsed.global_data.statements, &GRAPH_ATTRIBUTES, false)?;
    for (_, _, vertex) in parsed.graph.iter_nodes_mut() {
        visit_statements(&mut vertex.statements, &LOCAL_ATTRIBUTES, false)?;
    }
    let edges = parsed
        .iter_edges()
        .map(|(_, edge, _)| edge)
        .collect::<Vec<_>>();
    for edge in edges {
        visit_statements(&mut parsed.graph[edge].statements, &LOCAL_ATTRIBUTES, true)?;
    }
    Ok(())
}
