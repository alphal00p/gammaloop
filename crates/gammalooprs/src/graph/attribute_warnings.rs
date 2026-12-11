//! Warn about DOT attributes that neither FeynKit nor GammaLoop interprets.

use std::iter;
use std::mem;

use ahash::AHashSet;
use feynkit_graph::{DotDiagram, DotDialect, DotEntity, DotKeys, VertexId};
use tracing::warn;

use super::dot_keys::RuntimeDotKeys;

/// The keys of one DOT entity that FeynKit, in the graph's dialect, or GammaLoop reads.
struct EntityKeys {
    entity: DotEntity,
    owned: Vec<&'static str>,
}

impl EntityKeys {
    fn new(dialect: DotDialect, entity: DotEntity) -> Self {
        let owned = dialect
            .read_keys(entity)
            .chain(
                RuntimeDotKeys::OWNED
                    .for_entity(entity)
                    .iter()
                    .map(|key| key.name),
            )
            .collect();
        Self { entity, owned }
    }

    /// The DOT name of the entity in warnings.
    const fn label(&self) -> &'static str {
        match self.entity {
            DotEntity::Graph => "graph",
            DotEntity::Vertex => "node",
            DotEntity::Edge => "edge",
        }
    }

    /// Graphviz layout attributes and annotations that no layer reads.
    const fn ignored(&self) -> &'static [&'static str] {
        match self.entity {
            DotEntity::Graph => &[
                "bgcolor",
                "color",
                "label",
                "layout",
                "nodesep",
                "overlap",
                "pad",
                // Reference pole parts annotate UV test graphs.
                "pole_part",
                "rankdir",
                "ranksep",
                "ratio",
                "size",
                "splines",
                "start",
            ],
            DotEntity::Vertex => &[
                "color",
                "fillcolor",
                "fontcolor",
                "fontname",
                "fontsize",
                "height",
                "label",
                "penwidth",
                "pin",
                "pos",
                "shape",
                "style",
                "width",
                "xlabel",
            ],
            DotEntity::Edge => &[
                "color",
                "constraint",
                "decorate",
                "dir",
                "flow",
                "fontcolor",
                "fontsize",
                "id",
                "label",
                "penwidth",
                "pin",
                "pos",
                "sink",
                "source",
                "style",
            ],
        }
    }

    /// Common misspellings of owned keys.
    const fn aliases(&self) -> &'static [(&'static str, &'static str)] {
        match self.entity {
            DotEntity::Graph => &[
                ("group_master", RuntimeDotKeys::IS_GROUP_MASTER),
                ("numprojector", DotKeys::PROJECTOR),
            ],
            // A vertex or edge `numerator` is no misspelling: compact DOT reads it as `num`.
            DotEntity::Vertex => &[
                ("inter_id", DotKeys::INT_ID),
                ("vertex_rule", DotKeys::INT_ID),
            ],
            DotEntity::Edge => &[
                ("dummy", DotKeys::IS_DUMMY),
                ("iscut", DotKeys::IS_CUT),
                ("lmb_index", DotKeys::LMB_ID),
                ("momtrop_power", RuntimeDotKeys::MOMTROP_EDGE_POWER),
                ("pdg_code", DotKeys::PDG),
                ("vakint_power", RuntimeDotKeys::VAKINT_EDGE_POWER),
            ],
        }
    }

    /// Keys earlier exports wrote that no layer reads any more, with why ignoring them
    /// is safe.
    const fn retired(&self) -> &'static [(&'static str, &'static str)] {
        match self.entity {
            DotEntity::Graph => &[
                (
                    "gammaloop_runtime",
                    "no longer read; one-argument slots are always normalised",
                ),
                (
                    "canonical_cuts_required",
                    "no longer read; one-argument slots are always normalised",
                ),
            ],
            DotEntity::Vertex | DotEntity::Edge => &[
                (
                    "num_autogen",
                    "no longer read; the `num` beside it is imported as written",
                ),
                (
                    "name_autogen",
                    "no longer read; the `name` beside it is imported as written",
                ),
            ],
        }
    }

    fn is_known(&self, attr: &str) -> bool {
        self.owned
            .iter()
            .chain(RuntimeDotKeys::display(self.entity))
            .chain(self.ignored())
            .any(|known| *known == attr)
    }

    /// The owned key `attr` most likely misspells.
    fn best_match(&self, attr: &str) -> Option<&'static str> {
        if let Some((_, target)) = self.aliases().iter().find(|(alias, _)| *alias == attr) {
            return Some(*target);
        }

        let normalized_attr = normalize(attr);
        self.owned
            .iter()
            .copied()
            .filter_map(|candidate| {
                let normalized_candidate = normalize(candidate);
                let distance = edit_distance(&normalized_attr, &normalized_candidate);
                let threshold = normalized_attr
                    .len()
                    .max(normalized_candidate.len())
                    .clamp(1, 12)
                    / 3
                    + 1;
                let looks_related = normalized_candidate.contains(&normalized_attr)
                    || normalized_attr.contains(&normalized_candidate)
                    || distance <= threshold;
                looks_related.then_some((distance, candidate))
            })
            .min_by_key(|(distance, candidate)| (*distance, candidate.len()))
            .map(|(_, candidate)| candidate)
    }
}

/// Warn once per unknown attribute of a DOT graph, naming its first owner by its DOT
/// name. An attribute is known when FeynKit reads it in the graph's dialect, or when
/// GammaLoop reads or writes it.
pub(crate) fn warn_about_unknown_attributes(dot: &DotDiagram) {
    for message in unknown_attribute_warnings(dot) {
        warn!("{message}");
    }
}

fn unknown_attribute_warnings(dot: &DotDiagram) -> Vec<String> {
    let DotDiagram {
        diagram,
        dialect,
        attributes,
        ..
    } = dot;
    let [graph_keys, vertex_keys, edge_keys] =
        [DotEntity::Graph, DotEntity::Vertex, DotEntity::Edge]
            .map(|entity| EntityKeys::new(*dialect, entity));
    let vertex_name = |vertex: Option<VertexId>| {
        vertex
            .and_then(|vertex| diagram.vertices().find(|(id, _)| *id == vertex))
            .map_or("ext", |(_, vertex)| vertex.name.as_str())
    };
    // Default statements are merged into every owner: report them on the first.
    let owners =
        iter::once((&graph_keys, None, &attributes.graph))
            .chain(
                diagram
                    .vertices()
                    .zip(&attributes.vertices)
                    .map(|((_, vertex), attributes)| {
                        (&vertex_keys, Some(vertex.name.clone()), attributes)
                    }),
            )
            .chain(diagram.edges().zip(&attributes.edges).map(
                |((_, endpoints, _), attributes)| {
                    // An edge without a name is identified by its endpoints.
                    let name = attributes.get(DotKeys::NAME).cloned().unwrap_or_else(|| {
                        format!(
                            "{} -> {}",
                            vertex_name(endpoints.source),
                            vertex_name(endpoints.target)
                        )
                    });
                    (&edge_keys, Some(name), attributes)
                },
            ));
    let mut emitted = AHashSet::new();
    let mut warnings = Vec::new();
    for (keys, owner, attributes) in owners {
        for attr in attributes.keys() {
            if keys.is_known(attr) || !emitted.insert((keys.entity, attr)) {
                continue;
            }
            let mut message = format!(
                "Unknown {} attribute '{attr}' on graph '{}'",
                keys.label(),
                diagram.name().unwrap_or("<unnamed>")
            );
            if let Some(owner) = &owner {
                message.push_str(&format!(", {} '{owner}'", keys.label()));
            }
            if let Some((_, reason)) = keys.retired().iter().find(|(key, _)| *key == attr) {
                message.push_str(&format!(": {reason}."));
            } else if let Some(suggestion) = keys.best_match(attr) {
                message.push_str(&format!("; did you mean '{suggestion}'?"));
            } else {
                message.push('.');
            }
            warnings.push(message);
        }
    }
    warnings
}

fn normalize(value: &str) -> String {
    value
        .chars()
        .filter(|ch| ch.is_ascii_alphanumeric())
        .flat_map(char::to_lowercase)
        .collect()
}

fn edit_distance(lhs: &str, rhs: &str) -> usize {
    if lhs.is_empty() {
        return rhs.len();
    }
    if rhs.is_empty() {
        return lhs.len();
    }

    let rhs_chars = rhs.chars().collect::<Vec<_>>();
    let mut prev = (0..=rhs_chars.len()).collect::<Vec<_>>();
    let mut curr = vec![0; rhs_chars.len() + 1];

    for (i, lhs_char) in lhs.chars().enumerate() {
        curr[0] = i + 1;
        for (j, rhs_char) in rhs_chars.iter().enumerate() {
            let substitution_cost = usize::from(lhs_char != *rhs_char);
            curr[j + 1] = (prev[j + 1] + 1)
                .min(curr[j] + 1)
                .min(prev[j] + substitution_cost);
        }
        mem::swap(&mut prev, &mut curr);
    }

    prev[rhs_chars.len()]
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use feynkit_graph::{DotDiagram, DotDialect, DotEntity};
    use linnet::parser::DotGraph;

    use super::{EntityKeys, unknown_attribute_warnings};
    use crate::graph::Graph;
    use crate::graph::parse::serialization::tests::assert_levels_round_trip;
    use crate::initialisation::test_initialise;
    use crate::model::Model;
    use crate::processes::DotExportSettings;
    use crate::utils::load_generic_model;

    fn forward(model: &Arc<Model>, statements: &str) -> DotDiagram {
        DotDiagram::from_dot(
            Arc::clone(model),
            &format!(
                r#"digraph forward {{
                    {statements}
                    ext [style=invis];
                    ext -> a [particle="scalar_0", is_cut=0, colour=red];
                    a -> b [particle="scalar_0", lmb_index=0];
                    a -> b [particle="scalar_0", name=lower];
                    b -> ext [particle="scalar_0", is_cut=0];
                }}"#
            ),
        )
        .unwrap()
    }

    #[test]
    fn warns_once_per_unknown_attribute_naming_its_dot_owner() {
        test_initialise().unwrap();
        let model = Arc::new(load_generic_model("scalars"));
        let warnings = unknown_attribute_warnings(&forward(
            &model,
            r#"node [inter_id=V_3, dod_autogen=true, num_autogen=true, name_autogen=true]; edge [weight=2, lmb_rep="k"];
               graph [numprojector=1, group_id=0, full_num=1, gammaloop_runtime=1];"#,
        ));
        assert_eq!(
            warnings,
            [
                "Unknown graph attribute 'gammaloop_runtime' on graph 'forward': no longer read; one-argument slots are always normalised.",
                "Unknown graph attribute 'numprojector' on graph 'forward'; did you mean 'projector'?",
                "Unknown node attribute 'inter_id' on graph 'forward', node 'a'; did you mean 'int_id'?",
                "Unknown node attribute 'name_autogen' on graph 'forward', node 'a': no longer read; the `name` beside it is imported as written.",
                "Unknown node attribute 'num_autogen' on graph 'forward', node 'a': no longer read; the `num` beside it is imported as written.",
                "Unknown edge attribute 'colour' on graph 'forward', edge 'b -> a'.",
                "Unknown edge attribute 'weight' on graph 'forward', edge 'b -> a'.",
                "Unknown edge attribute 'lmb_index' on graph 'forward', edge 'a -> b'; did you mean 'lmb_id'?",
            ]
        );
    }

    #[test]
    fn annotated_graphs_warn_only_about_keys_no_layer_owns() {
        test_initialise().unwrap();
        let model = Arc::new(load_generic_model("scalars"));
        let exported = forward(&model, "").diagram.to_dot().unwrap();
        let mut parsed = DotGraph::from_string(exported).unwrap();
        let owned = |pairs: &[(&str, &str)]| {
            pairs
                .iter()
                .map(|(key, value)| (key.to_string(), value.to_string()))
                .collect::<Vec<_>>()
        };
        parsed.global_data.statements.extend(owned(&[
            ("tool", "x"),
            ("group_id", "0"),
            ("threshold_counterterms", ""),
            ("full_num", "1"),
        ]));
        for (_, _, vertex) in parsed.graph.iter_nodes_mut() {
            vertex
                .statements
                .extend(owned(&[("dod", "0"), ("dod_autogen", "true")]));
        }
        let edges = parsed
            .iter_edges()
            .map(|(_, edge, _)| edge)
            .collect::<Vec<_>>();
        for edge in edges {
            parsed.graph[edge].statements.extend(owned(&[
                ("dod_autogen", "true"),
                ("lmb_rep", "k"),
                ("weight", "2"),
            ]));
        }
        let annotated = DotDiagram::from_dot_graph(model, parsed).unwrap();
        assert_eq!(annotated.dialect, DotDialect::Annotated);
        let warnings = unknown_attribute_warnings(&annotated);
        assert_eq!(warnings.len(), 2, "{warnings:?}");
        assert!(warnings[0].starts_with("Unknown graph attribute 'tool' "));
        assert!(warnings[1].starts_with("Unknown edge attribute 'weight' "));
    }

    #[test]
    fn gammaloop_exports_import_without_warnings_at_both_levels() {
        test_initialise().unwrap();
        let model = Arc::new(load_generic_model("scalars"));
        let amplitude = r#"digraph amplitude {
            graph [params="a;b", group_id=0, is_group_master=true];
            edge [particle="scalar_0"];
            ext [style=invis];
            v4 [dod=1];
            ext -> v4 [name=p1, dod=-1, mass=2, momtrop_edge_power="1/2", vakint_edge_power=2];
            v5 -> ext;
            v6 -> ext;
            v4 -> v5 [lmb_id=0];
            v5 -> v6;
            v6 -> v4;
        }"#;
        let cross_section = r#"digraph cross_section {
            edge [particle="scalar_0"];
            ext [style=invis];
            ext -> a [is_cut=0];
            a -> b [lmb_id=0, name=upper];
            a -> b;
            b -> ext [is_cut=0];
        }"#;
        for input in [amplitude, cross_section] {
            let graph = Graph::from_dot(input, &model).unwrap().remove(0);
            // Masses, powers and `dod` values round-trip by value at both levels.
            assert_levels_round_trip(&graph, &model);
            for include_autogenerated_fields in [false, true] {
                let exported = graph
                    .dot_serialize(&DotExportSettings {
                        include_autogenerated_fields,
                        output_full_numerator: true,
                        ..DotExportSettings::default()
                    })
                    .unwrap();
                let dot = DotDiagram::from_dot(Arc::clone(&model), &exported).unwrap();
                assert_eq!(
                    unknown_attribute_warnings(&dot),
                    Vec::<String>::new(),
                    "{exported}"
                );
            }
        }
    }

    /// Typos the main warning test does not already cover.
    #[test]
    fn matches_common_typos() {
        let graph = EntityKeys::new(DotDialect::Compact, DotEntity::Graph);
        assert_eq!(graph.best_match("group_master"), Some("is_group_master"));
        let edge = EntityKeys::new(DotDialect::Compact, DotEntity::Edge);
        assert_eq!(edge.best_match("vakint_power"), Some("vakint_edge_power"));
    }
}
