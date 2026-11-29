//! Half-edge slot spellings of compact DOT input, before FeynKit reads it.

use std::collections::BTreeMap;

use color_eyre::Result;
use eyre::Context;
use feynkit_graph::DotDiagram;
use linnet::parser::DotGraph;
use symbolica::atom::{Atom, AtomCore};

use crate::numerator::aind::CompactSlotSpelling;

use super::StripParse;

/// How a DOT attribute holds half-edge slots.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SlotAttribute {
    /// A symbolic expression.
    Expression,
    /// A JSON list of logical ports, each a symbolic expression.
    Ports,
}

/// The attributes of a compact DOT graph that FeynKit reads as expressions with slots.
const GRAPH_ATTRIBUTES: [(&str, SlotAttribute); 5] = [
    ("num", SlotAttribute::Expression),
    ("projector", SlotAttribute::Expression),
    ("overall_factor", SlotAttribute::Expression),
    ("numerator_prefactor_interface", SlotAttribute::Ports),
    ("projector_interface", SlotAttribute::Ports),
];

/// The vertex and edge attributes of compact DOT that FeynKit reads with slots.
const LOCAL_ATTRIBUTES: [(&str, SlotAttribute); 2] = [
    ("num", SlotAttribute::Expression),
    ("num_interface", SlotAttribute::Ports),
];

/// Rename the one-argument half-edge slots of a compact DOT graph, as
/// [`CompactSlotSpelling`] describes: a graph written only with `hedge(h)` slots
/// gets `hedge(h, 1)`, a graph written only with two-argument slots is unchanged,
/// and a graph mixing them is refused.
///
/// Annotated exports and GammaLoop runtime DOT carry native slots, so they are
/// unchanged. An expression that does not parse is left for FeynKit to report.
pub(crate) fn normalize_compact_slots(parsed: &mut DotGraph) -> Result<()> {
    if DotDiagram::is_annotated(parsed) || is_runtime_dot(parsed) {
        return Ok(());
    }
    let mut spelling = CompactSlotSpelling::default();
    visit_slot_attributes(parsed, |value, attribute| {
        for expression in expressions(value, attribute) {
            spelling.record(expression.as_view());
        }
        Ok(())
    })?;
    let renames = spelling.is_one_argument().with_context(|| {
        format!(
            "Graph '{}' mixes one- and two-argument half-edge slots",
            parsed.global_data.name
        )
    })?;
    if !renames {
        return Ok(());
    }
    visit_slot_attributes(parsed, |value, attribute| {
        match attribute {
            SlotAttribute::Expression => {
                if let Ok(expression) = value.strip_parse::<Atom>() {
                    let renamed = CompactSlotSpelling::rename(&expression);
                    if renamed != expression {
                        *value = renamed.to_canonical_string();
                    }
                }
            }
            SlotAttribute::Ports => {
                if let Ok(ports) = serde_json::from_str::<Vec<String>>(value)
                    && let Ok(ports) = ports
                        .iter()
                        .map(|port| port.strip_parse::<Atom>())
                        .collect::<Result<Vec<_>>>()
                {
                    let renamed = ports
                        .iter()
                        .map(CompactSlotSpelling::rename)
                        .collect::<Vec<_>>();
                    if renamed != ports {
                        let renamed = renamed
                            .iter()
                            .map(|port| port.to_canonical_string())
                            .collect::<Vec<_>>();
                        *value = serde_json::to_string(&renamed)?;
                    }
                }
            }
        }
        Ok(())
    })
}

/// GammaLoop's runtime DOT dialect, whose expressions already use native slots.
fn is_runtime_dot(parsed: &DotGraph) -> bool {
    let attributes = &parsed.global_data.statements;
    attributes.contains_key("gammaloop_runtime")
        || attributes.contains_key("canonical_cuts_required")
        || (attributes.contains_key("projector")
            && parsed
                .iter_nodes()
                .all(|(_, _, vertex)| vertex.statements.contains_key("num"))
            && parsed
                .iter_edges()
                .all(|(_, _, edge)| edge.data.statements.contains_key("num"))
            && parsed.iter_hedges().all(|(_, hedge)| {
                hedge
                    .statement
                    .as_ref()
                    .is_some_and(|value| value.contains("ufo_order"))
            }))
}

/// The parseable expressions of one attribute value.
fn expressions(value: &str, attribute: SlotAttribute) -> Vec<Atom> {
    match attribute {
        SlotAttribute::Expression => value.strip_parse::<Atom>().into_iter().collect(),
        SlotAttribute::Ports => serde_json::from_str::<Vec<String>>(value)
            .map(|ports| {
                ports
                    .iter()
                    .filter_map(|port| port.strip_parse::<Atom>().ok())
                    .collect()
            })
            .unwrap_or_default(),
    }
}

/// Visit every slot-carrying attribute value of the graph, its vertices and its edges.
fn visit_slot_attributes(
    parsed: &mut DotGraph,
    mut visit: impl FnMut(&mut String, SlotAttribute) -> Result<()>,
) -> Result<()> {
    let mut visit_statements = |statements: &mut BTreeMap<String, String>,
                                attributes: &[(&str, SlotAttribute)]|
     -> Result<()> {
        for (key, attribute) in attributes {
            if let Some(value) = statements.get_mut(*key) {
                visit(value, *attribute)?;
            }
        }
        Ok(())
    };
    visit_statements(&mut parsed.global_data.statements, &GRAPH_ATTRIBUTES)?;
    for (_, _, vertex) in parsed.graph.iter_nodes_mut() {
        visit_statements(&mut vertex.statements, &LOCAL_ATTRIBUTES)?;
    }
    let edges = parsed
        .iter_edges()
        .map(|(_, edge, _)| edge)
        .collect::<Vec<_>>();
    for edge in edges {
        visit_statements(&mut parsed.graph[edge].statements, &LOCAL_ATTRIBUTES)?;
    }
    Ok(())
}
