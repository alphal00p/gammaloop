use std::collections::BTreeMap;

use linnest::{
    encode_graph_spec_bytes, TypstEdgeSpec, TypstEndpointSpec, TypstGraphSpec,
    TypstGraphSpecEnvelope, TypstNodeSpec,
};
use linnet::half_edge::builder::{HedgeData, HedgeGraphBuilder};
use linnet::half_edge::involution::{Flow, Hedge, HedgePair, Orientation};
use linnet::half_edge::subgraph::{Inclusion, SubSetLike};
use pyo3::exceptions::{PyReferenceError, PyRuntimeError, PyTypeError, PyValueError};
use pyo3::types::{PyAny, PyAnyMethods, PyDict, PyDictMethods, PyList, PyListMethods};
use pyo3::{Bound, Py, PyRef, PyResult, Python};

use crate::dot::PyGlobalData;
use crate::drawing;
use crate::drawing::DrawingKind;
use crate::graph::{
    EdgeRecord, GraphState, HalfEdgeRecord, NodeRecord, PyEdge, PyGraph, PyHalfEdge, PyNode,
};
use crate::native_graph::PyHedgeGraph;
use crate::topology::PySubgraph;
use crate::typst;
use crate::typst::{PyRenderSettings, RenderSettingsTransport, SelectorCallbacks};
use crate::PyDiagramView;

/// Stroke thickness, in points, of the edges that [`DrawingPatches::dash_edge`] emphasizes.
const DASHED_EDGE_THICKNESS: f64 = 1.5;

/// Drawing emphasis that a structural view (a cut, cycle or diagram) applies to its owner.
///
/// The owner graph and its drawing records stay unchanged. Patches replace the matching
/// drawing fields of one prepared render only, exactly as the element's own drawing would, so
/// configuration selectors still fill every field a patch leaves unset. The default title
/// applies unless the caller's configuration sets (or explicitly clears) a title.
#[derive(Debug, Default)]
pub(crate) struct DrawingPatches {
    title: Option<String>,
    /// The hexadecimal fill paint of each patched node.
    node_fills: BTreeMap<usize, String>,
    edges: BTreeMap<usize, EdgePatch>,
}

/// An edge label, optionally drawn with the edge dashed in the label's paint.
#[derive(Debug)]
struct EdgePatch {
    label: String,
    dash_paint: Option<String>,
}

impl EdgePatch {
    fn drawing<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let fields = PyDict::new(py);
        let paint = self.dash_paint.as_deref();
        fields.set_item("label", typst::text_label(py, &self.label, paint)?)?;
        if let Some(paint) = paint {
            let style = PyDict::new(py);
            style.set_item(
                "stroke",
                typst::dashed_stroke(py, paint, DASHED_EDGE_THICKNESS)?,
            )?;
            fields.set_item("style", style)?;
        }
        Ok(fields)
    }
}

impl DrawingPatches {
    /// Patches whose render shows `title` unless the configuration overrides it.
    pub(crate) fn titled(title: impl Into<String>) -> Self {
        Self {
            title: Some(title.into()),
            ..Self::default()
        }
    }

    /// Fill one node with a hexadecimal paint such as `#2563eb`.
    pub(crate) fn fill_node(&mut self, node: usize, paint: &str) {
        self.node_fills.insert(node, paint.to_owned());
    }

    /// Draw one edge dashed in a hexadecimal paint and label it in the same paint.
    pub(crate) fn dash_edge(&mut self, edge: usize, paint: &str, label: &str) {
        self.edges.insert(
            edge,
            EdgePatch {
                label: label.to_owned(),
                dash_paint: Some(paint.to_owned()),
            },
        );
    }

    /// Label one edge with plain text in the default label paint.
    pub(crate) fn label_edge(&mut self, edge: usize, label: &str) {
        self.edges.insert(
            edge,
            EdgePatch {
                label: label.to_owned(),
                dash_paint: None,
            },
        );
    }

    /// Put the default title beneath the caller's configuration, which keeps precedence.
    fn overlay<'py>(
        &self,
        py: Python<'py>,
        config: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Option<Bound<'py, PyAny>>> {
        let Some(title) = &self.title else {
            return Ok(config.cloned());
        };
        let defaults = PyDict::new(py);
        defaults.set_item("title", title)?;
        let defaults = PyRenderSettings::new(Some(&defaults))?;
        let merged = match config {
            Some(config) => {
                let config = config
                    .extract::<PyRef<'_, PyRenderSettings>>()
                    .map_err(|_| PyTypeError::new_err("config override must be RenderSettings"))?;
                defaults.merged(&config)
            }
            None => defaults,
        };
        Ok(Some(Bound::new(py, merged)?.into_any()))
    }

    /// Replace the patched fields of the prepared base element drawings.
    fn apply(&self, py: Python<'_>, elements: &Bound<'_, PyDict>) -> PyResult<()> {
        let nodes = self
            .node_fills
            .iter()
            .map(|(&index, paint)| {
                let style = PyDict::new(py);
                style.set_item("fill", typst::color(py, paint)?)?;
                let fields = PyDict::new(py);
                fields.set_item("style", style)?;
                Ok((index, fields))
            })
            .collect::<PyResult<Vec<_>>>()?;
        let edges = self
            .edges
            .iter()
            .map(|(&index, patch)| Ok((index, patch.drawing(py)?)))
            .collect::<PyResult<Vec<_>>>()?;
        for (key, kind, patches) in [
            ("nodes", DrawingKind::Node, nodes),
            ("edges", DrawingKind::Edge, edges),
        ] {
            let drawings = elements
                .get_item(key)?
                .expect("base elements")
                .cast_into::<PyList>()?;
            for (index, fields) in patches {
                let patch = drawing::element_drawing(py, &fields, kind)?;
                let element = drawings.get_item(index)?.cast_into::<PyDict>()?;
                merge_drawing(&element, &patch, true)?;
            }
        }
        Ok(())
    }
}

/// A count with its English noun, pluralized with `s` unless the count is one.
pub(crate) fn count_noun(count: usize, noun: &str) -> String {
    let suffix = if count == 1 { "" } else { "s" };
    format!("{count} {noun}{suffix}")
}

/// Copy a drawing patch onto an element. Unless `override_drawing` is set, only fields that
/// are missing or inherited are replaced.
fn merge_drawing(
    element: &Bound<'_, PyDict>,
    patch: &Bound<'_, PyDict>,
    override_drawing: bool,
) -> PyResult<()> {
    for (key, value) in patch.iter() {
        if override_drawing
            || element
                .get_item(&key)?
                .as_ref()
                .is_none_or(|value| typst::is_inherit(value))
        {
            element.set_item(key, value)?;
        }
    }
    Ok(())
}

fn base_elements(py: Python<'_>, graph: &PyGraph) -> PyResult<Py<PyDict>> {
    let state = graph.state.borrow();
    let state = state
        .as_ref()
        .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?;
    let nodes = PyList::empty(py);
    for (_, _, node) in state.graph.iter_nodes() {
        nodes.append(drawing::element_drawing(
            py,
            node.drawing.bind(py),
            DrawingKind::Node,
        )?)?;
    }
    let edges = PyList::empty(py);
    let half_edges = PyList::empty(py);
    for (_, _, edge) in state.graph.iter_edges() {
        edges.append(drawing::element_drawing(
            py,
            edge.data.drawing.bind(py),
            DrawingKind::Edge,
        )?)?;
    }
    for index in 0..state.graph.n_hedges() {
        half_edges.append(drawing::element_drawing(
            py,
            state.graph[Hedge(index)].drawing.bind(py),
            DrawingKind::HalfEdge,
        )?)?;
    }
    let elements = PyDict::new(py);
    elements.set_item("graph", PyDict::new(py))?;
    elements.set_item("nodes", nodes)?;
    elements.set_item("edges", edges)?;
    elements.set_item("hedges", half_edges)?;
    Ok(elements.unbind())
}

fn apply_selector(
    py: Python<'_>,
    selector: Option<&Py<PyAny>>,
    elements: &Bound<'_, PyList>,
    views: impl IntoIterator<Item = PyResult<Py<PyAny>>>,
    kind: DrawingKind,
    override_drawing: bool,
) -> PyResult<()> {
    let Some(selector) = selector else {
        return Ok(());
    };
    for (index, view) in views.into_iter().enumerate() {
        let Some(value) = typst::evaluate_selector(py, selector, view?.bind(py), kind)? else {
            continue;
        };
        let patch = drawing::element_drawing(py, value.bind(py), kind)?;
        let element = elements.get_item(index)?.cast_into::<PyDict>()?;
        merge_drawing(&element, &patch, override_drawing)?;
    }
    Ok(())
}

fn apply_selectors(
    py: Python<'_>,
    graph: &Py<PyGraph>,
    elements: &Bound<'_, PyDict>,
    selectors: &SelectorCallbacks,
    override_drawing: bool,
) -> PyResult<()> {
    let graph_ref = graph.borrow(py);
    let (revision, epoch, node_count, edge_count, half_edge_count, half_edge_roles) = {
        let state = graph_ref.state.borrow();
        let state = state
            .as_ref()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?;
        (
            state.revision,
            state.element_epoch,
            state.graph.n_live(),
            state.graph.n_edges(),
            state.graph.n_hedges(),
            (0..state.graph.n_hedges())
                .map(|index| state.graph.flow(Hedge(index)) == Flow::Source)
                .collect::<Vec<_>>(),
        )
    };
    drop(graph_ref);

    let nodes = elements
        .get_item("nodes")?
        .expect("base elements")
        .cast_into::<PyList>()?;
    apply_selector(
        py,
        selectors.node.as_ref(),
        &nodes,
        (0..node_count).map(|index| {
            Ok(Py::new(py, PyNode::new(graph.clone_ref(py), index, epoch))?.into_any())
        }),
        DrawingKind::Node,
        override_drawing,
    )?;

    let edges = elements
        .get_item("edges")?
        .expect("base elements")
        .cast_into::<PyList>()?;
    apply_selector(
        py,
        selectors.edge.as_ref(),
        &edges,
        (0..edge_count).map(|index| {
            Ok(Py::new(py, PyEdge::new(graph.clone_ref(py), index, epoch))?.into_any())
        }),
        DrawingKind::Edge,
        override_drawing,
    )?;

    let half_edges = elements
        .get_item("hedges")?
        .expect("base elements")
        .cast_into::<PyList>()?;
    for (index, is_source) in half_edge_roles
        .into_iter()
        .enumerate()
        .take(half_edge_count)
    {
        let view = Py::new(py, PyHalfEdge::new(graph.clone_ref(py), index, epoch))?.into_any();
        let selector = if is_source {
            selectors.source.as_ref()
        } else {
            selectors.sink.as_ref()
        };
        if let Some(selector) = selector {
            let Some(value) =
                typst::evaluate_selector(py, selector, view.bind(py), DrawingKind::HalfEdge)?
            else {
                continue;
            };
            let patch = drawing::element_drawing(py, value.bind(py), DrawingKind::HalfEdge)?;
            let element = half_edges.get_item(index)?.cast_into::<PyDict>()?;
            merge_drawing(&element, &patch, override_drawing)?;
        }
    }
    graph.borrow(py).check_revision(revision).map_err(|_| {
        PyReferenceError::new_err("drawing selectors must not mutate graph topology")
    })?;
    Ok(())
}

fn request(
    py: Python<'_>,
    graph: &Py<PyGraph>,
    overlay: Option<&Bound<'_, PyAny>>,
    override_drawing: bool,
    patches: Option<&DrawingPatches>,
) -> PyResult<(Vec<u8>, RenderSettingsTransport)> {
    let graph_ref = graph.borrow(py);
    let elements = base_elements(py, &graph_ref)?;
    if let Some(patches) = patches {
        patches.apply(py, elements.bind(py))?;
    }
    let base = graph_ref
        .state
        .borrow()
        .as_ref()
        .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?
        .render_config
        .clone_ref(py);
    let initial = typst::render_config_transport(py, &base, overlay, elements.bind(py))?;
    drop(graph_ref);
    apply_selectors(
        py,
        graph,
        elements.bind(py),
        &initial.selectors,
        override_drawing,
    )?;
    let transport = typst::render_config_transport(py, &base, overlay, elements.bind(py))?;
    let topology = topology_spec(&graph.borrow(py))?;
    Ok((topology, transport))
}

fn topology_endpoint(graph: &PyHedgeGraph, hedge: Hedge) -> TypstEndpointSpec {
    TypstEndpointSpec {
        node: graph.node_id(hedge).0,
        statement: None,
        id: Some(hedge.0),
        data: None,
        port_label: None,
        route_points: Vec::new(),
        compass: None,
        in_subgraph: false,
    }
}

fn topology_spec(graph: &PyGraph) -> PyResult<Vec<u8>> {
    let state = graph.state.borrow();
    let state = state
        .as_ref()
        .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?;
    let nodes = state
        .graph
        .iter_nodes()
        .map(|(index, _, node)| TypstNodeSpec {
            name: node.name.clone(),
            index: Some(index.0),
            data: None,
            pos: None,
            statements: BTreeMap::new(),
        })
        .collect();
    let mut edges = Vec::with_capacity(state.graph.n_edges());
    for (pair, index, edge) in state.graph.iter_edges() {
        let (source, sink, flow) = match pair {
            HedgePair::Paired { source, sink } => (
                Some(topology_endpoint(&state.graph, source)),
                Some(topology_endpoint(&state.graph, sink)),
                None,
            ),
            HedgePair::Unpaired { hedge, flow } => match flow {
                Flow::Source => (
                    Some(topology_endpoint(&state.graph, hedge)),
                    None,
                    Some("source".to_owned()),
                ),
                Flow::Sink => (
                    None,
                    Some(topology_endpoint(&state.graph, hedge)),
                    Some("sink".to_owned()),
                ),
            },
            HedgePair::Split { .. } => {
                return Err(PyValueError::new_err(
                    "a full graph cannot render a split edge",
                ));
            }
        };
        let orientation = match edge.orientation {
            Orientation::Default => "default",
            Orientation::Reversed => "reversed",
            Orientation::Undirected => "undirected",
        };
        edges.push(TypstEdgeSpec {
            name: edge.data.name.clone(),
            source,
            sink,
            data: None,
            orientation: Some(orientation.to_owned()),
            flow,
            id: Some(index.0),
            pos: None,
            statements: BTreeMap::new(),
        });
    }
    // GlobalData is a DOT-codec concern. Rendering transports only topology;
    // typed drawing state travels separately in the V1 configuration.
    let spec = TypstGraphSpec {
        name: Some(state.name.clone().unwrap_or_else(|| "linnet".to_owned())),
        data: None,
        statements: BTreeMap::new(),
        default_edge_statements: BTreeMap::new(),
        default_node_statements: BTreeMap::new(),
        nodes,
        edges,
    };
    encode_graph_spec_bytes(&spec).map_err(PyRuntimeError::new_err)
}

/// Prepare a drawing of `graph`, optionally highlighting `subgraph` and applying `patches`.
pub(crate) fn render_graph(
    py: Python<'_>,
    graph: &Py<PyGraph>,
    config: Option<&Bound<'_, PyAny>>,
    subgraph: Option<&PySubgraph>,
    patches: Option<&DrawingPatches>,
) -> PyResult<PyDiagramView> {
    // Validate before callbacks and again after preparation of the graph records.
    if let Some(subgraph) = subgraph {
        subgraph.selection_for(py, graph, graph.borrow(py).revision()?)?;
    }
    let overlay = match patches {
        Some(patches) => patches.overlay(py, config)?,
        None => config.cloned(),
    };
    let (topology, transport) = request(py, graph, overlay.as_ref(), false, patches)?;
    let selection = if let Some(subgraph) = subgraph {
        let owner = graph.borrow(py);
        let (selected, isolated) = subgraph.selection_for(py, graph, owner.revision()?)?;
        let state = owner.state.borrow();
        let state = state.as_ref().expect("checked selection owner");
        let hedges = (0..selected.size())
            .map(|index| selected.includes(&Hedge(index)))
            .collect();
        let nodes = state
            .graph
            .iter_nodes()
            .filter_map(|(node, mut crown, _)| {
                (isolated.contains(&node.0) || crown.any(|hedge| selected.includes(&hedge)))
                    .then_some(node.0)
            })
            .collect();
        Some((hedges, nodes))
    } else {
        None
    };
    let envelope: TypstGraphSpecEnvelope = ciborium::from_reader(topology.as_slice())
        .map_err(|error| PyRuntimeError::new_err(error.to_string()))?;
    let scene = transport.native_scene(envelope.graph, selection.as_ref(), None)?;
    PyDiagramView::from_scene(py, scene, None)
}

/// Supply live generic graph views only when the optional Linnet bindings are registered.
pub(crate) fn scene_selectors(
    py: Python<'_>,
    spec: &TypstGraphSpec,
    elements: &Bound<'_, PyDict>,
    settings: &PyRenderSettings,
) -> PyResult<RenderSettingsTransport> {
    let node_drawings = elements
        .get_item("nodes")?
        .expect("scene nodes")
        .cast_into::<PyList>()?;
    let edge_drawings = elements
        .get_item("edges")?
        .expect("scene edges")
        .cast_into::<PyList>()?;
    let details = |drawing: &Bound<'_, PyDict>| -> PyResult<Py<PyAny>> {
        drawing
            .get_item("extensions")?
            .map(|extensions| extensions.cast_into::<PyDict>()?.get_item("inspection"))
            .transpose()
            .map(|value| {
                value
                    .flatten()
                    .map(Bound::unbind)
                    .unwrap_or_else(|| py.None())
            })
    };
    let mut builder = HedgeGraphBuilder::new();
    let mut nodes = BTreeMap::new();
    for (index, node) in spec.nodes.iter().enumerate() {
        let drawing = node_drawings.get_item(index)?.cast_into::<PyDict>()?;
        nodes.insert(
            node.index.unwrap_or(index),
            builder.add_node(NodeRecord {
                name: node.name.clone(),
                data: details(&drawing)?,
                drawing: drawing.unbind(),
            }),
        );
    }
    for (index, edge) in spec.edges.iter().enumerate() {
        let drawing = edge_drawings.get_item(index)?.cast_into::<PyDict>()?;
        let record = EdgeRecord {
            name: edge.name.clone(),
            data: details(&drawing)?,
            drawing: drawing.unbind(),
        };
        let endpoint = |end: &TypstEndpointSpec| HedgeData {
            node: nodes[&end.node],
            data: HalfEdgeRecord {
                data: py.None(),
                drawing: PyDict::new(py).unbind(),
            },
            is_in_subgraph: end.in_subgraph,
        };
        let orientation = match edge.orientation.as_deref() {
            Some("undirected") => Orientation::Undirected,
            Some("reversed") => Orientation::Reversed,
            _ => Orientation::Default,
        };
        match (&edge.source, &edge.sink) {
            (Some(source), Some(sink)) => {
                builder.add_edge(endpoint(source), endpoint(sink), record, orientation);
            }
            (Some(source), None) => {
                builder.add_external_edge(endpoint(source), record, orientation, Flow::Source);
            }
            (None, Some(sink)) => {
                builder.add_external_edge(endpoint(sink), record, orientation, Flow::Sink);
            }
            _ => return Err(PyRuntimeError::new_err("scene edge has no endpoints")),
        }
    }
    let graph = Py::new(
        py,
        PyGraph::from_state(GraphState {
            graph: builder.build(),
            name: spec.name.clone(),
            global_data: PyGlobalData::default(),
            codec: None,
            render_config: Py::new(py, settings.clone())?.into_any(),
            revision: 0,
            element_epoch: 0,
        }),
    )?;
    request(py, &graph, None, true, None).map(|(_, transport)| transport)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::PyDiagramRender;
    use pyo3::types::PyAnyMethods;
    use pyo3::types::PyDict;
    use pyo3::types::{PyModule, PyModuleMethods};
    use pyo3::PyRef;
    use std::ffi::CString;

    /// Register the bindings as `symbolica.community.graph` and the shared metrics fixture,
    /// returning the fixture module.
    fn python_fixtures(py: Python<'_>) -> PyResult<Bound<'_, PyModule>> {
        let modules = py.import("sys")?.getattr("modules")?;
        let symbolica = PyModule::new(py, "symbolica")?;
        let community = PyModule::new(py, "symbolica.community")?;
        symbolica.add("community", &community)?;
        modules.set_item("symbolica", &symbolica)?;
        modules.set_item("symbolica.community", &community)?;
        let linnet = PyModule::new(py, "symbolica.community.graph")?;
        community.add("graph", &linnet)?;
        crate::register(&linnet)?;
        modules.set_item("symbolica.community.graph", &linnet)?;
        let metrics_source = CString::new(include_str!("../tests/rendering_metrics.py")).unwrap();
        let metrics = PyModule::from_code(
            py,
            &metrics_source,
            c"rendering_metrics.py",
            c"rendering_metrics",
        )?;
        modules.set_item("rendering_metrics", &metrics)?;
        Ok(metrics)
    }

    #[test]
    fn notebook_displays_render_structures_and_summaries() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            python_fixtures(py)?;
            let source = CString::new(include_str!("../tests/test_notebook_display.py")).unwrap();
            let fixture = PyModule::from_code(
                py,
                &source,
                c"test_notebook_display.py",
                c"test_notebook_display",
            )?;
            let unittest = py.import("unittest")?;
            let suite = unittest
                .getattr("defaultTestLoader")?
                .call_method1("loadTestsFromModule", (&fixture,))?;
            let options = PyDict::new(py);
            options.set_item("verbosity", 2)?;
            let result = unittest
                .getattr("TextTestRunner")?
                .call((), Some(&options))?
                .call_method1("run", (suite,))?;
            assert!(result.getattr("testsRun")?.extract::<usize>()? > 0);
            assert!(
                result.call_method0("wasSuccessful")?.extract::<bool>()?,
                "notebook display tests failed; see the unittest report above"
            );
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn measured_graph_inspection_preserves_native_drawing() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let metrics = python_fixtures(py)?;
            let source = CString::new(include_str!("../tests/test_svg_interaction.py")).unwrap();
            let fixture = PyModule::from_code(
                py,
                &source,
                c"test_svg_interaction.py",
                c"test_svg_interaction",
            )?;
            let case = fixture.getattr("SvgInteractionTests")?.call0()?;
            case.call_method0("setUp")?;
            let graph = case.getattr("graph")?.extract::<Py<PyGraph>>()?;
            let view = render_graph(py, &graph, None, None, None)?;
            let drawing = metrics
                .call_method1("external_metrics_snapshot", (Py::new(py, view)?,))?
                .extract::<PyRef<'_, PyDiagramRender>>()?
                .clone();
            let pages = drawing.to_svg_pages()?;
            assert_eq!(pages.len(), 1);
            case.call_method1(
                "assert_native_drawing_unchanged",
                (&pages[0], drawing.to_svg()?),
            )?;
            Ok(())
        })
        .unwrap();
    }
}
