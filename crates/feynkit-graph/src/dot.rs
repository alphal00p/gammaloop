//! DOT import: a finalized diagram together with the input data it does not store.

use super::{
    Arc, BTreeMap, BTreeSet, DiagramError, DiagramSourceMap, DotGraph, DotGraphSet, EdgeId,
    FeynmanDiagram, Model, VertexId,
};

/// DOT attributes of a graph and of each of its vertices and edges, after defaults and
/// invisible-node attributes have been merged into every statement.
///
/// The maps are indexed by the finalized [`VertexId`] and [`EdgeId`]. An application can
/// read its own attributes from them, for example evaluator settings that FeynKit does
/// not interpret. Sewing merges the two legs of a cross-section initial state into one
/// edge; the incoming leg's values take precedence.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct DotAttributes {
    pub graph: BTreeMap<String, String>,
    pub vertices: Vec<BTreeMap<String, String>>,
    pub edges: Vec<BTreeMap<String, String>>,
}

/// The local numerator fragments and the projector a DOT input wrote explicitly.
///
/// Every other fragment is one, and an omitted projector is one, until the model's
/// Feynman rules fill them in. The annotated dialect of [`FeynmanDiagram::to_dot`]
/// records a finalized diagram, so all of its factors are explicit.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ExplicitFactors {
    pub vertices: BTreeSet<VertexId>,
    pub edges: BTreeSet<EdgeId>,
    pub projector: bool,
}

/// A diagram read from DOT, with the attributes and explicit factors of its input.
#[derive(Debug, Clone)]
pub struct DotDiagram {
    pub diagram: FeynmanDiagram,
    pub attributes: DotAttributes,
    pub explicit: ExplicitFactors,
    /// The finalized vertex and edge of each DOT vertex and edge.
    pub source_map: DiagramSourceMap,
}

impl DotDiagram {
    /// Parse compact model-aware DOT or the annotated dialect emitted by
    /// [`FeynmanDiagram::to_dot`].
    pub fn from_dot(model: impl Into<Arc<Model>>, input: &str) -> Result<Self, DiagramError> {
        let parsed: DotGraph = DotGraph::from_string(input)
            .map_err(|error| DiagramError::DotParse(error.to_string()))?;
        Self::from_dot_graph(model.into(), parsed)
    }

    /// Parse every graph of one DOT document, in document order.
    ///
    /// Each graph may use either dialect. Annotated exports must carry the
    /// fingerprint of `model`.
    pub fn from_dot_set(
        model: impl Into<Arc<Model>>,
        input: &str,
    ) -> Result<Vec<Self>, DiagramError> {
        let model = model.into();
        let parsed = DotGraphSet::from_string(input)
            .map_err(|error| DiagramError::DotParse(error.to_string()))?;
        parsed
            .set
            .into_iter()
            .zip(parsed.global_data)
            .map(|(graph, global_data)| {
                Self::from_dot_graph(Arc::clone(&model), DotGraph { graph, global_data })
            })
            .collect()
    }

    /// Read one parsed DOT graph in its dialect, as [`Self::from_dot`] does.
    ///
    /// An application can rewrite its own attributes of a parsed graph before
    /// FeynKit reads it.
    ///
    /// ```no_run
    /// # use std::sync::Arc;
    /// # use feynkit_graph::{DiagramError, DotDiagram};
    /// # use feynkit_model::Model;
    /// # use linnet::parser::DotGraph;
    /// # fn example(model: Arc<Model>, input: &str) -> Result<(), DiagramError> {
    /// let parsed = DotGraph::from_string(input)
    ///     .map_err(|error| DiagramError::DotParse(error.to_string()))?;
    /// let diagram = DotDiagram::from_dot_graph(model, parsed)?;
    /// # Ok(()) }
    /// ```
    ///
    /// # Errors
    /// Returns the dialect's model, attribute or finalization error.
    pub fn from_dot_graph(model: Arc<Model>, parsed: DotGraph) -> Result<Self, DiagramError> {
        if Self::is_annotated(&parsed) {
            return FeynmanDiagram::from_annotated_dot(model, parsed);
        }
        FeynmanDiagram::from_compact_dot(model, parsed)
    }

    /// Whether `parsed` uses the annotated dialect of [`FeynmanDiagram::to_dot`]
    /// rather than compact DOT.
    ///
    /// ```
    /// # use feynkit_graph::DotDiagram;
    /// # use linnet::parser::DotGraph;
    /// let compact = DotGraph::from_string("digraph { a -> b [particle=\"a\"]; }").unwrap();
    /// assert!(!DotDiagram::is_annotated(&compact));
    /// ```
    #[must_use]
    pub fn is_annotated(parsed: &DotGraph) -> bool {
        [
            "model_fingerprint",
            "feynkit_name",
            "half_edge_order",
            "loop_momentum_basis",
            "cuts",
            "topology_threshold_candidates",
        ]
        .iter()
        .any(|key| parsed.global_data.statements.contains_key(*key))
            // Vertex bindings also identify partial annotated exports.
            || parsed.iter_nodes().any(|(_, _, vertex)| {
                [
                    "interaction_id",
                    "feynkit_name",
                    "numerator",
                    "external_state",
                    "external_index",
                    "external_connection",
                ]
                .iter()
                .any(|key| vertex.statements.contains_key(*key))
            })
    }
}
