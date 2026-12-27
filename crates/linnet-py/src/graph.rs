use linnet::half_edge::remap::{HedgeRemap, NodeRemap};
use linnet::half_edge::EdgeAccessors;
use linnet::half_edge::HedgeGraph;

use pyo3::{Borrowed, FromPyObject, IntoPyObject, PyErr, PyRefMut};
mod algorithms;
mod display;
mod generate;
mod keys;
pub use generate::{CancelCheck, GenerationCallbacks, PyBridges, PyClasses, PyPlanReport};

pub(crate) const SETTLED: &str = "Python graphs keep no pending identifications";
use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use linnet::half_edge::builder::{HedgeData, HedgeGraphBuilder};
use linnet::half_edge::involution::{EdgeIndex, Flow, Hedge, HedgePair, Orientation};
use linnet::half_edge::swap::Swap;
use linnet::half_edge::NodeIndex;
use linnet::permutation::Permutation;
use pyo3::class::gc::{PyTraverseError, PyVisit};
use pyo3::exceptions::{PyIndexError, PyKeyError, PyReferenceError, PyTypeError, PyValueError};
use pyo3::types::{
    PyAny, PyAnyMethods, PyDict, PyModule, PyModuleMethods, PyTuple, PyTupleMethods, PyType,
};
use pyo3::{pyclass, pyfunction, pymethods, wrap_pyfunction, Bound, Py, PyRef, PyResult, Python};

use crate::dot;
use crate::dot::{PyDotCodec, PyEdgeValue, PyGlobalData, PyNodeValue};
use crate::drawing::{
    copy_drawing, drawing_dict, DrawingGuard, PyEdgeDrawing, PyHalfEdgeDrawing, PyNodeDrawing,
    EDGE_FIELDS, HEDGE_FIELDS, NODE_FIELDS,
};
use crate::native_graph::PyHedgeGraph;
use crate::topology::{PyCutPartition, PyCycle, PyDirectionBasis, PySubgraph, PyTraversalTree};

use crate::{render, PyDiagramView};

static SPEC_ID: AtomicU64 = AtomicU64::new(0);

/// The directed role of a half-edge within its edge.
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass_enum)]
#[pyclass(
    module = "symbolica.community.graph",
    from_py_object,
    eq,
    eq_int,
    name = "Flow"
)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PyFlow {
    Source,
    Sink,
}

impl From<PyFlow> for Flow {
    fn from(value: PyFlow) -> Self {
        match value {
            PyFlow::Source => Self::Source,
            PyFlow::Sink => Self::Sink,
        }
    }
}

impl From<Flow> for PyFlow {
    fn from(value: Flow) -> Self {
        match value {
            Flow::Source => Self::Source,
            Flow::Sink => Self::Sink,
        }
    }
}

/// How an edge's declared endpoints determine its logical direction.
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass_enum)]
#[pyclass(
    module = "symbolica.community.graph",
    from_py_object,
    eq,
    eq_int,
    name = "Orientation"
)]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum PyOrientation {
    #[default]
    Default,
    Reversed,
    Undirected,
}

impl From<PyOrientation> for Orientation {
    fn from(value: PyOrientation) -> Self {
        match value {
            PyOrientation::Default => Self::Default,
            PyOrientation::Reversed => Self::Reversed,
            PyOrientation::Undirected => Self::Undirected,
        }
    }
}

impl From<Orientation> for PyOrientation {
    fn from(value: Orientation) -> Self {
        match value {
            Orientation::Default => Self::Default,
            Orientation::Reversed => Self::Reversed,
            Orientation::Undirected => Self::Undirected,
        }
    }
}

/// A reusable declarative node description accepted by `build()` and `Graph.add_node()`.
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass)]
#[pyclass(module = "symbolica.community.graph", unsendable, name = "NodeSpec")]
pub struct PyNodeSpec {
    token: u64,
    name: Option<String>,
    data: Option<Py<PyAny>>,
    drawing: Option<Py<PyDict>>,
}

impl PyNodeSpec {
    pub(crate) fn snapshot(&self, py: Python<'_>) -> PyResult<NodeRecord> {
        Ok(NodeRecord {
            name: self.name.clone(),
            data: self
                .data
                .as_ref()
                .ok_or_else(|| PyReferenceError::new_err("node specification has been cleared"))?
                .clone_ref(py),
            drawing: copy_drawing(
                py,
                self.drawing.as_ref().ok_or_else(|| {
                    PyReferenceError::new_err("node specification has been cleared")
                })?,
            )?,
        })
    }
}

#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
impl PyNodeSpec {
    /// Node name used to resolve string endpoint targets, or `None` for an unnamed node.
    ///
    /// Names must be unique among the nodes passed to `build()` or present in a graph.
    #[getter]
    fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }

    /// Arbitrary Python payload stored on the node, kept by identity (not copied).
    ///
    /// Raises `ReferenceError` if the specification was cleared by the garbage collector.
    #[getter]
    fn data(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self.data
            .as_ref()
            .map(|data| data.clone_ref(py))
            .ok_or_else(|| PyReferenceError::new_err("node specification has been cleared"))
    }

    /// Replace the payload that `build()` or `Graph.add_node()` will store, by identity.
    ///
    /// Any Python object is accepted, including `None`.
    #[setter]
    fn set_data(&mut self, value: Py<PyAny>) {
        self.data = Some(value);
    }

    /// Drawing metadata as a `NodeDrawing` view that shares this specification's storage.
    ///
    /// Assigning fields on the returned view changes what later `build()` or
    /// `Graph.add_node()` calls copy into a graph; graphs built earlier keep their own copy.
    /// Raises `ReferenceError` if the specification was cleared by the garbage collector.
    #[getter]
    fn drawing(&self, py: Python<'_>) -> PyResult<PyNodeDrawing> {
        self.drawing
            .as_ref()
            .map(|drawing| PyNodeDrawing::detached(py, drawing))
            .ok_or_else(|| PyReferenceError::new_err("node specification has been cleared"))
    }

    fn __repr__(&self) -> String {
        match &self.name {
            Some(name) => format!("node({name:?})"),
            None => "node()".to_string(),
        }
    }

    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.data)?;
        visit.call(&self.drawing)
    }

    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.data = None;
        self.drawing = None;
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum EndpointRole {
    Source,
    Sink,
}

impl EndpointRole {
    fn flow(self) -> PyFlow {
        match self {
            Self::Source => PyFlow::Source,
            Self::Sink => PyFlow::Sink,
        }
    }
}

/// A declarative edge endpoint produced by `source()` or `sink()`.
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass)]
#[pyclass(
    module = "symbolica.community.graph",
    unsendable,
    name = "HalfEdgeSpec"
)]
pub struct PyHalfEdgeSpec {
    node: Option<Py<PyAny>>,
    role: EndpointRole,
    data: Option<Py<PyAny>>,
    drawing: Option<Py<PyDict>>,
}

#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
impl PyHalfEdgeSpec {
    /// `Flow.Source` for a spec made by `source()`, `Flow.Sink` for one made by `sink()`.
    #[getter]
    fn flow(&self) -> PyFlow {
        self.role.flow()
    }

    /// Arbitrary Python payload stored on the endpoint's half-edge, kept by identity.
    ///
    /// Raises `ReferenceError` if the specification was cleared by the garbage collector.
    #[getter]
    fn data(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self.data
            .as_ref()
            .map(|data| data.clone_ref(py))
            .ok_or_else(|| PyReferenceError::new_err("half-edge specification has been cleared"))
    }

    /// Replace the half-edge payload that later builds store, by identity.
    ///
    /// Any Python object is accepted, including `None`.
    #[setter]
    fn set_data(&mut self, value: Py<PyAny>) {
        self.data = Some(value);
    }

    /// Drawing metadata as a `HalfEdgeDrawing` view that shares this specification's storage.
    ///
    /// Assigning fields on the returned view changes what later builds copy into a graph;
    /// graphs built earlier keep their own copy. Raises `ReferenceError` if the
    /// specification was cleared by the garbage collector.
    #[getter]
    fn drawing(&self, py: Python<'_>) -> PyResult<PyHalfEdgeDrawing> {
        self.drawing
            .as_ref()
            .map(|drawing| PyHalfEdgeDrawing::detached(py, drawing))
            .ok_or_else(|| PyReferenceError::new_err("half-edge specification has been cleared"))
    }

    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.node)?;
        visit.call(&self.data)?;
        visit.call(&self.drawing)
    }

    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.node = None;
        self.data = None;
        self.drawing = None;
    }
}

/// A reusable declarative edge description accepted by `build()` and `Graph.add_edge()`.
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass)]
#[pyclass(module = "symbolica.community.graph", unsendable, name = "EdgeSpec")]
pub struct PyEdgeSpec {
    name: Option<String>,
    first: Option<Py<PyHalfEdgeSpec>>,
    second: Option<Py<PyHalfEdgeSpec>>,
    data: Option<Py<PyAny>>,
    drawing: Option<Py<PyDict>>,
    orientation: PyOrientation,
}

#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
impl PyEdgeSpec {
    /// Edge name used by `Graph.edge()` and other edge lookups, or `None` for an unnamed edge.
    ///
    /// Names must be unique among the edges of one graph.
    #[getter]
    fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }

    /// Arbitrary Python payload stored on the edge, kept by identity (not copied).
    ///
    /// Raises `ReferenceError` if the specification was cleared by the garbage collector.
    #[getter]
    fn data(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self.data
            .as_ref()
            .map(|data| data.clone_ref(py))
            .ok_or_else(|| PyReferenceError::new_err("edge specification has been cleared"))
    }

    /// Replace the edge payload that `build()` or `Graph.add_edge()` will store, by identity.
    ///
    /// Any Python object is accepted, including `None`.
    #[setter]
    fn set_data(&mut self, value: Py<PyAny>) {
        self.data = Some(value);
    }

    /// Drawing metadata as an `EdgeDrawing` view that shares this specification's storage.
    ///
    /// Assigning fields on the returned view changes what later `build()` or
    /// `Graph.add_edge()` calls copy into a graph; graphs built earlier keep their own copy.
    /// Raises `ReferenceError` if the specification was cleared by the garbage collector.
    #[getter]
    fn drawing(&self, py: Python<'_>) -> PyResult<PyEdgeDrawing> {
        self.drawing
            .as_ref()
            .map(|drawing| PyEdgeDrawing::detached(py, drawing))
            .ok_or_else(|| PyReferenceError::new_err("edge specification has been cleared"))
    }

    /// Logical direction of the edge relative to its source and sink endpoints.
    ///
    /// `Orientation.Default` points from source to sink, `Orientation.Reversed` from sink
    /// to source, and `Orientation.Undirected` has no direction.
    #[getter]
    fn orientation(&self) -> PyOrientation {
        self.orientation
    }

    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.first)?;
        visit.call(&self.second)?;
        visit.call(&self.data)?;
        visit.call(&self.drawing)
    }

    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.first = None;
        self.second = None;
        self.data = None;
        self.drawing = None;
    }
}

#[doc = node_function_doc!()]
#[cfg_attr(
    feature = "python-stubs",
    pyo3_stub_gen::derive::gen_stub_pyfunction(
        module = "symbolica.community.graph",
        python = r#"
    import typing

    def node(name: _OptionalString = None, *, data: typing.Any = None, label: _OptionalStaticContent = ..., placement: _PlacementValue = ..., shift: _DrawingPoint = ..., rank: _OptionalInteger = ..., minimum_size: _OptionalNumber = ..., maximum_size: _OptionalNumber = ..., style: _OptionalStyle = ..., label_style: _OptionalStyle = ..., extensions: _NativeDict = ...) -> NodeSpec:
        ...
"#
    )
)]
#[pyfunction(signature = (name=None, *, data=None, **drawing))]
pub fn node(
    py: Python<'_>,
    name: Option<String>,
    data: Option<Py<PyAny>>,
    drawing: Option<&Bound<'_, PyDict>>,
) -> PyResult<PyNodeSpec> {
    Ok(PyNodeSpec {
        token: SPEC_ID.fetch_add(1, Ordering::Relaxed),
        name,
        data: Some(data.unwrap_or_else(|| py.None())),
        drawing: Some(drawing_dict(py, NODE_FIELDS, drawing)?),
    })
}

fn endpoint(
    py: Python<'_>,
    node: Py<PyAny>,
    role: EndpointRole,
    data: Option<Py<PyAny>>,
    drawing: Option<&Bound<'_, PyDict>>,
) -> PyResult<PyHalfEdgeSpec> {
    let target = node.bind(py);
    if !target.is_instance_of::<PyNodeSpec>()
        && !target.is_instance_of::<PyNode>()
        && target.extract::<usize>().is_err()
        && target.extract::<String>().is_err()
    {
        return Err(PyTypeError::new_err(
            "an endpoint target must be a NodeSpec, live Node, integer index, or node name",
        ));
    }
    Ok(PyHalfEdgeSpec {
        node: Some(node),
        role,
        data: Some(data.unwrap_or_else(|| py.None())),
        drawing: Some(drawing_dict(py, HEDGE_FIELDS, drawing)?),
    })
}

#[doc = source_function_doc!()]
#[cfg_attr(
    feature = "python-stubs",
    pyo3_stub_gen::derive::gen_stub_pyfunction(
        module = "symbolica.community.graph",
        python = r#"
    import typing

    def source(node: _EndpointTarget, *, data: typing.Any = None, label: _OptionalStaticContent = ..., statement: _DrawingString = ..., port_label: _DrawingString = ..., compass: _CompassValue = ..., anchor: _AnchorValue = ..., routing: _RoutingValue = ..., style: _OptionalStyleLayers = ..., extensions: _NativeDict = ...) -> HalfEdgeSpec:
        ...
"#
    )
)]
#[pyfunction(signature = (node, *, data=None, **drawing))]
pub fn source(
    py: Python<'_>,
    node: Py<PyAny>,
    data: Option<Py<PyAny>>,
    drawing: Option<&Bound<'_, PyDict>>,
) -> PyResult<PyHalfEdgeSpec> {
    endpoint(py, node, EndpointRole::Source, data, drawing)
}

#[doc = sink_function_doc!()]
#[cfg_attr(
    feature = "python-stubs",
    pyo3_stub_gen::derive::gen_stub_pyfunction(
        module = "symbolica.community.graph",
        python = r#"
    import typing

    def sink(node: _EndpointTarget, *, data: typing.Any = None, label: _OptionalStaticContent = ..., statement: _DrawingString = ..., port_label: _DrawingString = ..., compass: _CompassValue = ..., anchor: _AnchorValue = ..., routing: _RoutingValue = ..., style: _OptionalStyleLayers = ..., extensions: _NativeDict = ...) -> HalfEdgeSpec:
        ...
"#
    )
)]
#[pyfunction(signature = (node, *, data=None, **drawing))]
pub fn sink(
    py: Python<'_>,
    node: Py<PyAny>,
    data: Option<Py<PyAny>>,
    drawing: Option<&Bound<'_, PyDict>>,
) -> PyResult<PyHalfEdgeSpec> {
    endpoint(py, node, EndpointRole::Sink, data, drawing)
}

#[doc = edge_function_doc!()]
#[cfg_attr(
    feature = "python-stubs",
    pyo3_stub_gen::derive::gen_stub_pyfunction(
        module = "symbolica.community.graph",
        python = r#"
    import typing

    def edge(first: HalfEdgeSpec, name: _OptionalString = None, second: _OptionalHalfEdgeSpec = None, *, data: typing.Any = None, orientation: Orientation = Orientation.Default, label: _OptionalStaticContent = ..., placement: _PlacementValue = ..., label_position: _DrawingPoint = ..., label_offset: _OptionalNumber = ..., label_angle: _DrawingAngle = ..., bend: _DrawingAngle = ..., routing: _RoutingValue = ..., minimum_length: _OptionalInteger = ..., same_rank: _OptionalBoolean = ..., style: _OptionalStyleLayers = ..., label_style: _OptionalStyle = ..., decoration: _DrawingDecoration = ..., extensions: _NativeDict = ...) -> EdgeSpec:
        ...
"#
    )
)]
#[pyfunction(signature = (first, name=None, second=None, *, data=None, orientation=PyOrientation::Default, **drawing))]
pub fn edge(
    py: Python<'_>,
    first: Py<PyHalfEdgeSpec>,
    name: Option<String>,
    second: Option<Py<PyHalfEdgeSpec>>,
    data: Option<Py<PyAny>>,
    orientation: PyOrientation,
    drawing: Option<&Bound<'_, PyDict>>,
) -> PyResult<PyEdgeSpec> {
    if let Some(second) = &second {
        let first_role = first.borrow(py).role;
        let second_role = second.borrow(py).role;
        if first_role == second_role {
            return Err(PyValueError::new_err(
                "an internal edge needs one source and one sink",
            ));
        }
    }
    Ok(PyEdgeSpec {
        name,
        first: Some(first),
        second,
        data: Some(data.unwrap_or_else(|| py.None())),
        drawing: Some(drawing_dict(py, EDGE_FIELDS, drawing)?),
        orientation,
    })
}

pub(crate) struct NodeRecord {
    pub(crate) name: Option<String>,
    pub(crate) data: Py<PyAny>,
    pub(crate) drawing: Py<PyDict>,
}

impl NodeRecord {
    pub(crate) fn copy(&self, py: Python<'_>) -> PyResult<Self> {
        Ok(Self {
            name: self.name.clone(),
            data: self.data.clone_ref(py),
            drawing: copy_drawing(py, &self.drawing)?,
        })
    }
}

pub(crate) struct HalfEdgeRecord {
    pub(crate) data: Py<PyAny>,
    pub(crate) drawing: Py<PyDict>,
}

impl HalfEdgeRecord {
    pub(crate) fn copy(&self, py: Python<'_>) -> PyResult<Self> {
        Ok(Self {
            data: self.data.clone_ref(py),
            drawing: copy_drawing(py, &self.drawing)?,
        })
    }
}

pub(crate) struct EdgeRecord {
    pub(crate) name: Option<String>,
    pub(crate) data: Py<PyAny>,
    pub(crate) drawing: Py<PyDict>,
}

pub(crate) struct IncrementalEdgeRecords {
    pub(crate) source: Option<HedgeData<HalfEdgeRecord>>,
    pub(crate) sink: Option<HedgeData<HalfEdgeRecord>>,
    pub(crate) edge: EdgeRecord,
    pub(crate) orientation: PyOrientation,
}

impl EdgeRecord {
    pub(crate) fn copy(&self, py: Python<'_>) -> PyResult<Self> {
        Ok(Self {
            name: self.name.clone(),
            data: self.data.clone_ref(py),
            drawing: copy_drawing(py, &self.drawing)?,
        })
    }
}

pub(crate) struct GraphState {
    pub(crate) graph: PyHedgeGraph,
    pub(crate) name: Option<String>,
    pub(crate) global_data: PyGlobalData,
    pub(crate) codec: Option<Py<PyDotCodec>>,
    pub(crate) render_config: Py<PyAny>,
    pub(crate) revision: u64,
    pub(crate) element_epoch: u64,
}

impl GraphState {
    pub(crate) fn copy_graph(&self, py: Python<'_>) -> PyResult<PyHedgeGraph> {
        self.graph.map_data_ref_result(
            |_, _, node| node.copy(py),
            |_, _, _, edge| edge.map_result(|edge| edge.copy(py)),
            |(_, half_edge)| half_edge.copy(py),
        )
    }

    pub(crate) fn copy(&self, py: Python<'_>) -> PyResult<Self> {
        let revision = self.revision;
        let mut state = self.derived(py, self.copy_graph(py)?)?;
        state.revision = revision;
        state.element_epoch = self.element_epoch;
        Ok(state)
    }

    /// Move node `order[i]` to position `i`, keeping every payload with its element.
    pub(crate) fn reorder_nodes(&mut self, order: Vec<usize>) -> PyResult<()> {
        let order = checked_order(order, self.graph.node_bound(), "node")?;
        (self.graph)
            .permute_nodes(&NodeRemap::from_permutation(&Permutation::from_inv(order)))
            .expect(SETTLED);
        Ok(())
    }

    /// Move edge `order[i]` to position `i`, and its half-edges along, source first.
    pub(crate) fn reorder_edges(&mut self, order: Vec<usize>) -> PyResult<()> {
        let order = checked_order(order, self.graph.n_edges(), "edge")?;
        let hedge_order = order
            .iter()
            .flat_map(|index| match self.graph[&EdgeIndex(*index)].1 {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    [Some(source.0), Some(sink.0)]
                }
                HedgePair::Unpaired { hedge, .. } => [Some(hedge.0), None],
            })
            .flatten()
            .collect();
        (self.graph)
            .permute_hedges(&HedgeRemap::from_permutation(&Permutation::from_inv(
                hedge_order,
            )))
            .expect(SETTLED);
        <PyHedgeGraph as Swap<EdgeIndex>>::permute(&mut self.graph, &Permutation::from_inv(order));
        Ok(())
    }

    pub(crate) fn derived(&self, py: Python<'_>, graph: PyHedgeGraph) -> PyResult<Self> {
        Ok(Self {
            graph,
            name: self.name.clone(),
            global_data: self.global_data.clone(),
            codec: self.codec.as_ref().map(|codec| codec.clone_ref(py)),
            render_config: crate::typst::render_config_copy(py, &self.render_config)?,
            revision: 0,
            element_epoch: 0,
        })
    }
}

/// An owned topology with arbitrary element data and typed rendering configuration.
///
/// Examples
/// --------
/// ```python
/// from symbolica.community import graph as linnet
/// graph = linnet.build(linnet.node("source"), linnet.node("sink"))
/// ```
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass)]
#[pyclass(module = "symbolica.community.graph", unsendable, name = "Graph")]
pub struct PyGraph {
    pub(crate) state: RefCell<Option<GraphState>>,
}

impl PyGraph {
    pub fn from_hedge_graph<E, V, H>(
        py: Python<'_>,
        graph: &HedgeGraph<E, V, H>,
        mut node: impl FnMut(&V) -> PyResult<Py<PyAny>>,
        mut edge: impl FnMut(&E) -> PyResult<Py<PyAny>>,
        mut hedge: impl FnMut(&H) -> PyResult<Py<PyAny>>,
    ) -> PyResult<Self> {
        let graph = graph.map_data_ref_result(
            |_, _, data| {
                Ok::<_, PyErr>(NodeRecord {
                    name: None,
                    data: node(data)?,
                    drawing: drawing_dict(py, NODE_FIELDS, None)?,
                })
            },
            |_, _, _, data| {
                data.map_result(|data| {
                    Ok(EdgeRecord {
                        name: None,
                        data: edge(data)?,
                        drawing: drawing_dict(py, EDGE_FIELDS, None)?,
                    })
                })
            },
            |(_, data)| {
                Ok(HalfEdgeRecord {
                    data: hedge(data)?,
                    drawing: drawing_dict(py, HEDGE_FIELDS, None)?,
                })
            },
        )?;
        Ok(Self::from_state(GraphState {
            graph,
            name: None,
            global_data: PyGlobalData::default(),
            codec: None,
            render_config: crate::typst::default_render_config(py)?,
            revision: 0,
            element_epoch: 0,
        }))
    }
    pub(crate) fn from_state(state: GraphState) -> Self {
        Self {
            state: RefCell::new(Some(state)),
        }
    }

    pub(crate) fn check_revision(&self, revision: u64) -> PyResult<()> {
        let state = self.state.borrow();
        let state = state
            .as_ref()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?;
        if state.revision != revision {
            return Err(PyReferenceError::new_err(
                "this graph view is stale after a topology mutation",
            ));
        }
        Ok(())
    }

    pub(crate) fn revision(&self) -> PyResult<u64> {
        self.state
            .borrow()
            .as_ref()
            .map(|state| state.revision)
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))
    }

    pub(crate) fn element_epoch(&self) -> PyResult<u64> {
        self.state
            .borrow()
            .as_ref()
            .map(|state| state.element_epoch)
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))
    }
    pub(crate) fn check_element_epoch(&self, epoch: u64) -> PyResult<()> {
        if self.element_epoch()? != epoch {
            return Err(PyReferenceError::new_err(
                "this graph element view is stale after a topology transformation",
            ));
        }
        Ok(())
    }
    pub(crate) fn resolve_node(&self, key: &Bound<'_, PyAny>) -> PyResult<usize> {
        let state = self.state.borrow();
        let state = state
            .as_ref()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?;
        if let Ok(index) = key.extract::<usize>() {
            return (index < state.graph.n_live())
                .then_some(index)
                .ok_or_else(|| PyIndexError::new_err("node index out of range"));
        }
        if let Ok(name) = key.extract::<String>() {
            return state
                .graph
                .iter_nodes()
                .find_map(|(index, _, node)| {
                    (node.name.as_deref() == Some(name.as_str())).then_some(index.0)
                })
                .ok_or_else(|| PyKeyError::new_err(format!("unknown node {name:?}")));
        }
        Err(PyTypeError::new_err("node key must be an integer or name"))
    }

    pub(crate) fn resolve_edge(&self, key: &Bound<'_, PyAny>) -> PyResult<usize> {
        let state = self.state.borrow();
        let state = state
            .as_ref()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?;
        if let Ok(index) = key.extract::<usize>() {
            return (index < state.graph.n_edges())
                .then_some(index)
                .ok_or_else(|| PyIndexError::new_err("edge index out of range"));
        }
        if let Ok(name) = key.extract::<String>() {
            return state
                .graph
                .iter_edges()
                .find_map(|(_, index, edge)| {
                    (edge.data.name.as_deref() == Some(name.as_str())).then_some(index.0)
                })
                .ok_or_else(|| PyKeyError::new_err(format!("unknown edge {name:?}")));
        }
        Err(PyTypeError::new_err("edge key must be an integer or name"))
    }

    pub(crate) fn resolve_half_edge(
        &self,
        py: Python<'_>,
        owner: &Py<PyGraph>,
        key: &Bound<'_, PyAny>,
    ) -> PyResult<usize> {
        let epoch = self.element_epoch()?;
        if let Ok(view) = key.extract::<PyRef<'_, PyHalfEdge>>() {
            return view.index_for_graph(py, owner, epoch);
        }
        let index = key
            .extract::<usize>()
            .map_err(|_| PyTypeError::new_err("half-edge key must be an integer or HalfEdge"))?;
        let len = self
            .state
            .borrow()
            .as_ref()
            .expect("checked")
            .graph
            .n_hedges();
        (index < len)
            .then_some(index)
            .ok_or_else(|| PyIndexError::new_err("half-edge index out of range"))
    }
}

struct GraphDrawingGuard {
    graph: Py<PyGraph>,
    epoch: u64,
}

impl DrawingGuard for GraphDrawingGuard {
    fn check(&self, py: Python<'_>) -> PyResult<()> {
        self.graph.borrow(py).check_element_epoch(self.epoch)
    }

    fn traverse(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.graph)
    }
}

#[derive(Clone, Copy)]
enum ViewIndex {
    Node(usize),
    Edge(usize),
    Hedge(usize),
}

macro_rules! graph_view {
    ($doc:literal, $rust:ident, $python:literal, $index_variant:ident) => {
        #[doc = $doc]
        #[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass)]
        #[pyclass(module = "symbolica.community.graph", unsendable, name = $python)]
        pub struct $rust {
            graph: Option<Py<PyGraph>>,
            index: usize,
            epoch: u64,
        }

        impl $rust {
            pub(crate) fn new(graph: Py<PyGraph>, index: usize, epoch: u64) -> Self {
                Self {
                    graph: Some(graph),
                    index,
                    epoch,
                }
            }

            fn owner<'py>(&self, py: Python<'py>) -> PyResult<&Bound<'py, PyGraph>> {
                let graph = self
                    .graph
                    .as_ref()
                    .ok_or_else(|| PyReferenceError::new_err("graph view has been cleared"))?;
                graph.borrow(py).check_element_epoch(self.epoch)?;
                Ok(graph.bind(py))
            }

            fn clone_graph(&self, py: Python<'_>) -> PyResult<Py<PyGraph>> {
                self.owner(py)?;
                Ok(self.graph.as_ref().expect("checked").clone_ref(py))
            }
        }
    };
}

graph_view!(
    "A live node view whose data and drawing metadata update its graph.",
    PyNode,
    "Node",
    Node
);
graph_view!(
    "A live edge view whose data and drawing metadata update its graph.",
    PyEdge,
    "Edge",
    Edge
);
graph_view!(
    "A live half-edge view whose data and drawing metadata update its graph.",
    PyHalfEdge,
    "HalfEdge",
    Hedge
);

impl PyNode {
    pub(crate) fn index_for_graph(
        &self,
        py: Python<'_>,
        graph: &Py<PyGraph>,
        epoch: u64,
    ) -> PyResult<usize> {
        let owner = self.owner(py)?;
        if self.epoch != epoch || !owner.is(graph.bind(py)) {
            return Err(PyValueError::new_err(
                "node endpoint belongs to a different graph epoch",
            ));
        }
        Ok(self.index)
    }
}

impl PyHalfEdge {
    pub(crate) fn index_for_graph(
        &self,
        py: Python<'_>,
        graph: &Py<PyGraph>,
        epoch: u64,
    ) -> PyResult<usize> {
        let owner = self.owner(py)?;
        if self.epoch != epoch || !owner.is(graph.bind(py)) {
            return Err(PyValueError::new_err(
                "half-edge belongs to a different graph epoch",
            ));
        }
        Ok(self.index)
    }
}

impl PyEdge {
    pub(crate) fn index_for_graph(
        &self,
        py: Python<'_>,
        graph: &Py<PyGraph>,
        epoch: u64,
    ) -> PyResult<usize> {
        let owner = self.owner(py)?;
        if self.epoch != epoch || !owner.is(graph.bind(py)) {
            return Err(PyValueError::new_err(
                "edge belongs to a different graph epoch",
            ));
        }
        Ok(self.index)
    }

    fn endpoint_view(
        &self,
        py: Python<'_>,
        role: EndpointRole,
    ) -> PyResult<Option<Py<PyHalfEdge>>> {
        let graph_obj = self.clone_graph(py)?;
        let graph = graph_obj.borrow(py);
        let state = graph.state.borrow();
        let state = state.as_ref().expect("checked");
        let pair = state.graph[&EdgeIndex(self.index)].1;
        let hedge = match (pair, role) {
            (HedgePair::Paired { source, .. }, EndpointRole::Source)
            | (HedgePair::Split { source, .. }, EndpointRole::Source) => Some(source),
            (HedgePair::Paired { sink, .. }, EndpointRole::Sink)
            | (HedgePair::Split { sink, .. }, EndpointRole::Sink) => Some(sink),
            (
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Source,
                },
                EndpointRole::Source,
            ) => Some(hedge),
            (
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Sink,
                },
                EndpointRole::Sink,
            ) => Some(hedge),
            _ => None,
        };
        hedge
            .map(|index| {
                Py::new(
                    py,
                    PyHalfEdge::new(graph_obj.clone_ref(py), index.0, self.epoch),
                )
            })
            .transpose()
    }
}

#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
impl PyNode {
    /// Position of this node in `Graph.nodes()`.
    ///
    /// Raises `ReferenceError` once the view is stale after a topology transformation.
    #[getter]
    fn index(&self, py: Python<'_>) -> PyResult<usize> {
        self.owner(py)?;
        Ok(self.index)
    }

    /// The node's unique name, or `None` for an unnamed node.
    #[getter]
    fn name(&self, py: Python<'_>) -> PyResult<Option<String>> {
        let graph = self.owner(py)?.borrow();
        let state = graph.state.borrow();
        Ok(
            state.as_ref().expect("checked").graph[NodeIndex(self.index)]
                .name
                .clone(),
        )
    }

    /// The node's Python payload, returned by identity.
    #[getter]
    fn data(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let graph = self.owner(py)?.borrow();
        let state = graph.state.borrow();
        Ok(
            state.as_ref().expect("checked").graph[NodeIndex(self.index)]
                .data
                .clone_ref(py),
        )
    }

    /// Replace the node's payload in the owning graph; any Python object is stored by identity.
    ///
    /// Raises `ReferenceError` once the view is stale after a topology transformation.
    #[setter]
    fn set_data(slf: &Bound<'_, Self>, value: Py<PyAny>) -> PyResult<()> {
        let py = slf.py();
        let view = slf.borrow();
        let graph = view.owner(py)?.borrow();
        graph.state.borrow_mut().as_mut().expect("checked").graph[NodeIndex(view.index)].data =
            value;
        Ok(())
    }

    /// Live `NodeDrawing` view; assigning its fields updates the node in the owning graph.
    ///
    /// The returned view raises `ReferenceError` once the graph's element views go stale.
    #[getter]
    fn drawing(&self, py: Python<'_>) -> PyResult<PyNodeDrawing> {
        let graph_obj = self.clone_graph(py)?;
        let graph = graph_obj.borrow(py);
        let state = graph.state.borrow();
        Ok(PyNodeDrawing::live(
            py,
            &state.as_ref().expect("checked").graph[NodeIndex(self.index)].drawing,
            Box::new(GraphDrawingGuard {
                graph: graph_obj.clone_ref(py),
                epoch: self.epoch,
            }),
        ))
    }

    /// Live views of the half-edges incident to this node, in the node's stored order.
    #[getter]
    fn incidence(&self, py: Python<'_>) -> PyResult<Vec<Py<PyHalfEdge>>> {
        let graph_obj = self.clone_graph(py)?;
        let graph = graph_obj.borrow(py);
        let state = graph.state.borrow();
        let state = state.as_ref().expect("checked");
        state
            .graph
            .iter_crown(NodeIndex(self.index))
            .map(|hedge| {
                Py::new(
                    py,
                    PyHalfEdge::new(graph_obj.clone_ref(py), hedge.0, self.epoch),
                )
            })
            .collect()
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(match self.name(py)? {
            Some(name) => format!("Node({}: {name:?})", self.index),
            None => format!("Node({})", self.index),
        })
    }

    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.graph)
    }

    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.graph = None;
    }
}

#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
impl PyEdge {
    /// Position of this edge in `Graph.edges()`.
    ///
    /// Raises `ReferenceError` once the view is stale after a topology transformation.
    #[getter]
    fn index(&self, py: Python<'_>) -> PyResult<usize> {
        self.owner(py)?;
        Ok(self.index)
    }

    /// The edge's unique name, or `None` for an unnamed edge.
    #[getter]
    fn name(&self, py: Python<'_>) -> PyResult<Option<String>> {
        let graph = self.owner(py)?.borrow();
        let state = graph.state.borrow();
        Ok(
            state.as_ref().expect("checked").graph[EdgeIndex(self.index)]
                .name
                .clone(),
        )
    }

    /// The edge's Python payload, returned by identity.
    #[getter]
    fn data(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let graph = self.owner(py)?.borrow();
        let state = graph.state.borrow();
        Ok(
            state.as_ref().expect("checked").graph[EdgeIndex(self.index)]
                .data
                .clone_ref(py),
        )
    }

    /// Replace the edge's payload in the owning graph; any Python object is stored by identity.
    ///
    /// Raises `ReferenceError` once the view is stale after a topology transformation.
    #[setter]
    fn set_data(slf: &Bound<'_, Self>, value: Py<PyAny>) -> PyResult<()> {
        let py = slf.py();
        let view = slf.borrow();
        let graph = view.owner(py)?.borrow();
        graph.state.borrow_mut().as_mut().expect("checked").graph[EdgeIndex(view.index)].data =
            value;
        Ok(())
    }

    /// Live `EdgeDrawing` view; assigning its fields updates the edge in the owning graph.
    ///
    /// The returned view raises `ReferenceError` once the graph's element views go stale.
    #[getter]
    fn drawing(&self, py: Python<'_>) -> PyResult<PyEdgeDrawing> {
        let graph_obj = self.clone_graph(py)?;
        let graph = graph_obj.borrow(py);
        let state = graph.state.borrow();
        Ok(PyEdgeDrawing::live(
            py,
            &state.as_ref().expect("checked").graph[EdgeIndex(self.index)].drawing,
            Box::new(GraphDrawingGuard {
                graph: graph_obj.clone_ref(py),
                epoch: self.epoch,
            }),
        ))
    }

    /// Logical direction relative to the source and sink half-edges.
    ///
    /// Change it with `Graph.set_orientation()`.
    #[getter]
    fn orientation(&self, py: Python<'_>) -> PyResult<PyOrientation> {
        let graph = self.owner(py)?.borrow();
        let state = graph.state.borrow();
        Ok(state
            .as_ref()
            .expect("checked")
            .graph
            .orientation(EdgeIndex(self.index))
            .into())
    }

    /// The source half-edge, or `None` for a dangling edge whose only half-edge is a sink.
    #[getter]
    fn source(&self, py: Python<'_>) -> PyResult<Option<Py<PyHalfEdge>>> {
        self.endpoint_view(py, EndpointRole::Source)
    }

    /// The sink half-edge, or `None` for a dangling edge whose only half-edge is a source.
    #[getter]
    fn sink(&self, py: Python<'_>) -> PyResult<Option<Py<PyHalfEdge>>> {
        self.endpoint_view(py, EndpointRole::Sink)
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(match self.name(py)? {
            Some(name) => format!("Edge({}: {name:?})", self.index),
            None => format!("Edge({})", self.index),
        })
    }

    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.graph)
    }

    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.graph = None;
    }
}

#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
impl PyHalfEdge {
    /// Position of this half-edge in `Graph.half_edges()`.
    ///
    /// Raises `ReferenceError` once the view is stale after a topology transformation.
    #[getter]
    fn index(&self, py: Python<'_>) -> PyResult<usize> {
        self.owner(py)?;
        Ok(self.index)
    }

    /// Whether this half-edge is the source or the sink end of its edge.
    #[getter]
    fn flow(&self, py: Python<'_>) -> PyResult<PyFlow> {
        let graph = self.owner(py)?.borrow();
        let state = graph.state.borrow();
        Ok(state
            .as_ref()
            .expect("checked")
            .graph
            .flow(Hedge(self.index))
            .into())
    }

    /// The half-edge's Python payload, returned by identity.
    #[getter]
    fn data(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let graph = self.owner(py)?.borrow();
        let state = graph.state.borrow();
        Ok(state.as_ref().expect("checked").graph[Hedge(self.index)]
            .data
            .clone_ref(py))
    }

    /// Replace the half-edge's payload in the owning graph; any Python object is stored by
    /// identity.
    ///
    /// Raises `ReferenceError` once the view is stale after a topology transformation.
    #[setter]
    fn set_data(slf: &Bound<'_, Self>, value: Py<PyAny>) -> PyResult<()> {
        let py = slf.py();
        let view = slf.borrow();
        let graph = view.owner(py)?.borrow();
        graph.state.borrow_mut().as_mut().expect("checked").graph[Hedge(view.index)].data = value;
        Ok(())
    }

    /// Live `HalfEdgeDrawing` view; assigning its fields updates the half-edge in the owning
    /// graph.
    ///
    /// The returned view raises `ReferenceError` once the graph's element views go stale.
    #[getter]
    fn drawing(&self, py: Python<'_>) -> PyResult<PyHalfEdgeDrawing> {
        let graph_obj = self.clone_graph(py)?;
        let graph = graph_obj.borrow(py);
        let state = graph.state.borrow();
        Ok(PyHalfEdgeDrawing::live(
            py,
            &state.as_ref().expect("checked").graph[Hedge(self.index)].drawing,
            Box::new(GraphDrawingGuard {
                graph: graph_obj.clone_ref(py),
                epoch: self.epoch,
            }),
        ))
    }

    /// Live view of the node this half-edge is attached to.
    #[getter]
    fn node(&self, py: Python<'_>) -> PyResult<Py<PyNode>> {
        let graph_obj = self.clone_graph(py)?;
        let graph = graph_obj.borrow(py);
        let state = graph.state.borrow();
        let node = state
            .as_ref()
            .expect("checked")
            .graph
            .node_id(Hedge(self.index));
        Py::new(py, PyNode::new(graph_obj.clone_ref(py), node.0, self.epoch))
    }

    /// Live view of the edge this half-edge belongs to.
    #[getter]
    fn edge(&self, py: Python<'_>) -> PyResult<Py<PyEdge>> {
        let graph_obj = self.clone_graph(py)?;
        let graph = graph_obj.borrow(py);
        let state = graph.state.borrow();
        let edge = state.as_ref().expect("checked").graph[&Hedge(self.index)];
        Py::new(py, PyEdge::new(graph_obj.clone_ref(py), edge.0, self.epoch))
    }

    /// The opposite half-edge of an internal edge, or `None` for a dangling half-edge.
    #[getter]
    fn pair(&self, py: Python<'_>) -> PyResult<Option<Py<PyHalfEdge>>> {
        let graph_obj = self.clone_graph(py)?;
        let graph = graph_obj.borrow(py);
        let state = graph.state.borrow();
        let hedge = Hedge(self.index);
        let pair = state.as_ref().expect("checked").graph.inv(hedge);
        (pair != hedge)
            .then_some(pair)
            .map(|pair| {
                Py::new(
                    py,
                    PyHalfEdge::new(graph_obj.clone_ref(py), pair.0, self.epoch),
                )
            })
            .transpose()
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        self.owner(py)?;
        Ok(format!("HalfEdge({})", self.index))
    }

    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.graph)
    }

    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.graph = None;
    }
}

fn checked_order(order: Vec<usize>, len: usize, kind: &str) -> PyResult<Vec<usize>> {
    if order.len() != len {
        return Err(PyValueError::new_err(format!(
            "{kind} order has length {}, expected {len}",
            order.len()
        )));
    }
    let values = order.iter().copied().collect::<BTreeSet<_>>();
    if values.len() != len || values.iter().copied().ne(0..len) {
        return Err(PyValueError::new_err(format!(
            "{kind} order must be a permutation of 0..{len}"
        )));
    }
    Ok(order)
}

fn view_for(
    py: Python<'_>,
    graph: &Py<PyGraph>,
    epoch: u64,
    index: ViewIndex,
) -> PyResult<Py<PyAny>> {
    Ok(match index {
        ViewIndex::Node(index) => {
            Py::new(py, PyNode::new(graph.clone_ref(py), index, epoch))?.into_any()
        }
        ViewIndex::Edge(index) => {
            Py::new(py, PyEdge::new(graph.clone_ref(py), index, epoch))?.into_any()
        }
        ViewIndex::Hedge(index) => {
            Py::new(py, PyHalfEdge::new(graph.clone_ref(py), index, epoch))?.into_any()
        }
    })
}

#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
impl PyGraph {
    /// Create an empty graph; add elements with `add_node()` and `add_edge()`, or use `build()`.
    ///
    /// Parameters
    /// ----------
    /// name : str or None, optional
    ///     Graph name, exported with DOT metadata. Defaults to None.
    /// global_data : GlobalData or None, optional
    ///     Graph-level DOT data. Defaults to an empty `GlobalData`.
    /// codec : DotCodec or None, optional
    ///     Codec stored with the graph and used by `to_dot()` when no codec is passed.
    ///     Defaults to None.
    /// render_config : RenderSettings or None, optional
    ///     Default rendering settings stored with the graph. Defaults to an empty
    ///     `RenderSettings`.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If `render_config` is not `RenderSettings`.
    #[new]
    #[pyo3(signature = (*, name=None, global_data=None, codec=None, render_config=None))]
    fn new(
        py: Python<'_>,
        name: Option<String>,
        global_data: Option<PyGlobalData>,
        codec: Option<Py<PyDotCodec>>,
        #[gen_stub(override_type(type_repr = "RenderSettings | None"))] render_config: Option<
            Py<PyAny>,
        >,
    ) -> PyResult<Self> {
        Ok(Self::from_state(GraphState {
            graph: HedgeGraphBuilder::new().build(),
            name,
            global_data: global_data.unwrap_or_default(),
            codec,
            render_config: match render_config {
                Some(config) => {
                    crate::typst::validate_render_config(py, &config)?;
                    config
                }
                None => crate::typst::default_render_config(py)?,
            },
            revision: 0,
            element_epoch: 0,
        }))
    }

    /// Graph name, or `None`. It is set at construction or by DOT import and exported by
    /// `to_dot()`.
    #[getter]
    fn name(&self) -> PyResult<Option<String>> {
        Ok(self
            .state
            .borrow()
            .as_ref()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?
            .name
            .clone())
    }

    /// A copy of the graph-level DOT data; assign a `GlobalData` to replace it.
    #[getter]
    fn global_data(&self) -> PyResult<PyGlobalData> {
        Ok(self
            .state
            .borrow()
            .as_ref()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?
            .global_data
            .clone())
    }

    /// Replace the graph-level DOT data with a `GlobalData`; other values raise `TypeError`.
    #[setter]
    fn set_global_data(&self, value: PyGlobalData) -> PyResult<()> {
        self.state
            .borrow_mut()
            .as_mut()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?
            .global_data = value;
        Ok(())
    }

    /// Default `RenderSettings` used by `render()`, `to_svg()` and notebook display.
    ///
    /// Settings passed to `render(config=...)` are merged over these defaults.
    #[getter]
    #[gen_stub(override_return_type(type_repr = "RenderSettings"))]
    fn render_config(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(self
            .state
            .borrow()
            .as_ref()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?
            .render_config
            .clone_ref(py))
    }

    /// Replace the default rendering settings; values other than `RenderSettings` raise
    /// `TypeError`.
    #[setter]
    fn set_render_config(
        slf: &Bound<'_, Self>,
        #[gen_stub(override_type(type_repr = "RenderSettings"))] value: Py<PyAny>,
    ) -> PyResult<()> {
        let py = slf.py();
        crate::typst::validate_render_config(py, &value)?;
        slf.borrow()
            .state
            .borrow_mut()
            .as_mut()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?
            .render_config = value;
        Ok(())
    }

    fn __len__(&self) -> PyResult<usize> {
        Ok(self
            .state
            .borrow()
            .as_ref()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?
            .graph
            .n_live())
    }

    /// Number of nodes, equal to `len(graph)`.
    #[getter]
    fn n_nodes(&self) -> PyResult<usize> {
        self.__len__()
    }

    /// Number of edges, counting internal and dangling edges.
    #[getter]
    fn n_edges(&self) -> PyResult<usize> {
        Ok(self
            .state
            .borrow()
            .as_ref()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?
            .graph
            .n_edges())
    }

    /// Number of half-edges: two per internal edge and one per dangling edge.
    #[getter]
    fn n_half_edges(&self) -> PyResult<usize> {
        Ok(self
            .state
            .borrow()
            .as_ref()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?
            .graph
            .n_hedges())
    }

    /// Return a live view of one node.
    ///
    /// Parameters
    /// ----------
    /// key : int or str
    ///     Node index in `0..n_nodes` or a node name.
    ///
    /// Returns
    /// -------
    /// Node
    ///     A live view whose data and drawing edits update this graph.
    ///
    /// Raises
    /// ------
    /// IndexError
    ///     If the index is out of range.
    /// KeyError
    ///     If no node has the given name.
    /// TypeError
    ///     If `key` is neither an integer nor a string.
    #[pyo3(signature = (key))]
    fn node(
        slf: Py<PyGraph>,
        #[gen_stub(override_type(type_repr="builtins.int | builtins.str", imports=("builtins")))]
        key: &Bound<'_, PyAny>,
        py: Python<'_>,
    ) -> PyResult<Py<PyNode>> {
        let index = slf.borrow(py).resolve_node(key)?;
        let epoch = slf.borrow(py).element_epoch()?;
        Py::new(py, PyNode::new(slf.clone_ref(py), index, epoch))
    }

    /// Return a live view of one edge.
    ///
    /// Parameters
    /// ----------
    /// key : int or str
    ///     Edge index in `0..n_edges` or an edge name.
    ///
    /// Returns
    /// -------
    /// Edge
    ///     A live view whose data and drawing edits update this graph.
    ///
    /// Raises
    /// ------
    /// IndexError
    ///     If the index is out of range.
    /// KeyError
    ///     If no edge has the given name.
    /// TypeError
    ///     If `key` is neither an integer nor a string.
    #[pyo3(signature = (key))]
    fn edge(
        slf: Py<PyGraph>,
        #[gen_stub(override_type(type_repr="builtins.int | builtins.str", imports=("builtins")))]
        key: &Bound<'_, PyAny>,
        py: Python<'_>,
    ) -> PyResult<Py<PyEdge>> {
        let index = slf.borrow(py).resolve_edge(key)?;
        let epoch = slf.borrow(py).element_epoch()?;
        Py::new(py, PyEdge::new(slf.clone_ref(py), index, epoch))
    }

    /// Return a live view of one half-edge.
    ///
    /// Parameters
    /// ----------
    /// index : int
    ///     Half-edge index in `0..n_half_edges`.
    ///
    /// Returns
    /// -------
    /// HalfEdge
    ///     A live view whose data and drawing edits update this graph.
    ///
    /// Raises
    /// ------
    /// IndexError
    ///     If the index is out of range.
    #[pyo3(signature = (index))]
    fn half_edge(slf: Py<PyGraph>, index: usize, py: Python<'_>) -> PyResult<Py<PyHalfEdge>> {
        let graph = slf.borrow(py);
        let epoch = graph.element_epoch()?;
        let len = graph
            .state
            .borrow()
            .as_ref()
            .expect("checked")
            .graph
            .n_hedges();
        if index >= len {
            return Err(PyIndexError::new_err("half-edge index out of range"));
        }
        drop(graph);
        Py::new(py, PyHalfEdge::new(slf.clone_ref(py), index, epoch))
    }

    /// Return live views of all nodes, ordered by index.
    #[pyo3(signature = ())]
    fn nodes(slf: Py<PyGraph>, py: Python<'_>) -> PyResult<Vec<Py<PyNode>>> {
        let graph = slf.borrow(py);
        let epoch = graph.element_epoch()?;
        let len = graph
            .state
            .borrow()
            .as_ref()
            .expect("checked")
            .graph
            .n_live();
        drop(graph);
        (0..len)
            .map(|index| Py::new(py, PyNode::new(slf.clone_ref(py), index, epoch)))
            .collect()
    }

    /// Return live views of all edges, ordered by index.
    #[pyo3(signature = ())]
    fn edges(slf: Py<PyGraph>, py: Python<'_>) -> PyResult<Vec<Py<PyEdge>>> {
        let graph = slf.borrow(py);
        let epoch = graph.element_epoch()?;
        let len = graph
            .state
            .borrow()
            .as_ref()
            .expect("checked")
            .graph
            .n_edges();
        drop(graph);
        (0..len)
            .map(|index| Py::new(py, PyEdge::new(slf.clone_ref(py), index, epoch)))
            .collect()
    }

    /// Return live views of all half-edges, ordered by index.
    #[pyo3(signature = ())]
    fn half_edges(slf: Py<PyGraph>, py: Python<'_>) -> PyResult<Vec<Py<PyHalfEdge>>> {
        let graph = slf.borrow(py);
        let epoch = graph.element_epoch()?;
        let len = graph
            .state
            .borrow()
            .as_ref()
            .expect("checked")
            .graph
            .n_hedges();
        drop(graph);
        (0..len)
            .map(|index| Py::new(py, PyHalfEdge::new(slf.clone_ref(py), index, epoch)))
            .collect()
    }

    /// Permute node indices in place, moving node `order[i]` to index `i`.
    ///
    /// Every payload, name and drawing stays with its node. Existing element views and
    /// topology selections become stale.
    ///
    /// Parameters
    /// ----------
    /// order : list[int]
    ///     A permutation of `0..n_nodes` listing the current node indices in their new order.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `order` has the wrong length or is not a permutation.
    fn reorder_nodes(&self, order: Vec<usize>) -> PyResult<()> {
        let mut state = self.state.borrow_mut();
        let state = state
            .as_mut()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?;
        state.reorder_nodes(order)?;
        state.revision += 1;
        state.element_epoch += 1;
        Ok(())
    }

    /// Permute edge indices in place, moving edge `order[i]` to index `i`.
    ///
    /// Half-edges are renumbered to follow their edges, source before sink. Every payload,
    /// name and drawing stays with its element. Existing element views and topology
    /// selections become stale.
    ///
    /// Parameters
    /// ----------
    /// order : list[int]
    ///     A permutation of `0..n_edges` listing the current edge indices in their new order.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `order` has the wrong length or is not a permutation.
    fn reorder_edges(&self, order: Vec<usize>) -> PyResult<()> {
        let mut state = self.state.borrow_mut();
        let state = state
            .as_mut()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?;
        state.reorder_edges(order)?;
        state.revision += 1;
        state.element_epoch += 1;
        Ok(())
    }

    /// Change an edge's direction, preserving element identities and invalidating topology views.
    ///
    /// The source and sink half-edges keep their roles; only the logical orientation changes.
    /// Element views stay valid, while subgraphs and other topology results become stale.
    ///
    /// Parameters
    /// ----------
    /// key : int or str
    ///     Edge index or edge name.
    /// orientation : Orientation
    ///     New orientation: `Orientation.Default` (source to sink), `Orientation.Reversed`
    ///     (sink to source) or `Orientation.Undirected`.
    ///
    /// Raises
    /// ------
    /// IndexError
    ///     If the edge index is out of range.
    /// KeyError
    ///     If no edge has the given name.
    fn set_orientation(
        &self,
        #[gen_stub(override_type(type_repr="builtins.int | builtins.str", imports=("builtins")))]
        key: &Bound<'_, PyAny>,
        orientation: PyOrientation,
    ) -> PyResult<()> {
        let index = self.resolve_edge(key)?;
        let mut state = self.state.borrow_mut();
        let state = state.as_mut().expect("checked");
        state
            .graph
            .set_orientation(EdgeIndex(index), orientation.into());
        state.revision += 1;
        Ok(())
    }

    /// Swap the source and sink roles of an edge's half-edges, keeping its `Orientation` value.
    ///
    /// For an internal edge the former sink half-edge becomes the source and vice versa; a
    /// dangling half-edge flips its flow. Element views stay valid, while subgraphs and other
    /// topology results become stale.
    ///
    /// Parameters
    /// ----------
    /// key : int or str
    ///     Edge index or edge name.
    ///
    /// Raises
    /// ------
    /// IndexError
    ///     If the edge index is out of range.
    /// KeyError
    ///     If no edge has the given name.
    fn reverse_edge(
        &self,
        #[gen_stub(override_type(type_repr="builtins.int | builtins.str", imports=("builtins")))]
        key: &Bound<'_, PyAny>,
    ) -> PyResult<()> {
        let index = self.resolve_edge(key)?;
        let mut state = self.state.borrow_mut();
        let state = state.as_mut().expect("checked");
        let edge = EdgeIndex(index);
        let pair = state.graph[&edge].1;
        let orientation = state.graph.orientation(edge);
        match pair {
            HedgePair::Paired { source, .. } | HedgePair::Split { source, .. } => {
                state.graph.set_flow(source, Flow::Sink)
            }
            HedgePair::Unpaired { hedge, flow } => state.graph.set_flow(hedge, -flow),
        }
        state.graph.set_orientation(edge, orientation);
        state.revision += 1;
        Ok(())
    }

    /// Return a copy of the graph whose payloads are replaced by callback results.
    ///
    /// Topology, names, drawing metadata, global data, codec and render settings are copied.
    /// Each callback receives a live view into this (unchanged) graph and its return value
    /// becomes the copy's payload; elements without a callback keep their payload by identity.
    ///
    /// Parameters
    /// ----------
    /// node : typing.Callable[[Node], typing.Any] or None, optional
    ///     Called once per node. Defaults to None.
    /// edge : typing.Callable[[Edge], typing.Any] or None, optional
    ///     Called once per edge. Defaults to None.
    /// source : typing.Callable[[HalfEdge], typing.Any] or None, optional
    ///     Called once per source half-edge, including dangling source half-edges.
    ///     Defaults to None.
    /// sink : typing.Callable[[HalfEdge], typing.Any] or None, optional
    ///     Called once per sink half-edge, including dangling sink half-edges.
    ///     Defaults to None.
    ///
    /// Returns
    /// -------
    /// Graph
    ///     The mapped copy.
    ///
    /// Raises
    /// ------
    /// ReferenceError
    ///     If a callback changes this graph's topology.
    #[pyo3(signature = (*, node=None, edge=None, source=None, sink=None))]
    fn map(
        slf: Py<PyGraph>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr="typing.Callable[[Node], typing.Any] | None", imports=("typing")))]
        node: Option<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Callable[[Edge], typing.Any] | None", imports=("typing")))]
        edge: Option<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Callable[[HalfEdge], typing.Any] | None", imports=("typing")))]
        source: Option<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Callable[[HalfEdge], typing.Any] | None", imports=("typing")))]
        sink: Option<Py<PyAny>>,
    ) -> PyResult<Self> {
        let (revision, epoch, mut mapped) = {
            let graph = slf.borrow(py);
            let state_ref = graph.state.borrow();
            let state = state_ref
                .as_ref()
                .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?;
            (state.revision, state.element_epoch, state.copy(py)?)
        };

        for index in 0..mapped.graph.n_live() {
            if let Some(callback) = &node {
                mapped.graph[NodeIndex(index)].data =
                    callback.call1(py, (view_for(py, &slf, epoch, ViewIndex::Node(index))?,))?;
            }
        }
        let source_callback = source.as_ref();
        let sink_callback = sink.as_ref();
        for index in 0..mapped.graph.n_edges() {
            if let Some(callback) = &edge {
                mapped.graph[EdgeIndex(index)].data =
                    callback.call1(py, (view_for(py, &slf, epoch, ViewIndex::Edge(index))?,))?;
            }
            let pair = mapped.graph[&EdgeIndex(index)].1;
            for (hedge, callback) in match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    [(Some(source), source_callback), (Some(sink), sink_callback)]
                }
                HedgePair::Unpaired { hedge, flow } => match flow {
                    Flow::Source => [(Some(hedge), source_callback), (None, None)],
                    Flow::Sink => [(None, None), (Some(hedge), sink_callback)],
                },
            } {
                if let (Some(hedge), Some(callback)) = (hedge, callback) {
                    mapped.graph[hedge].data = callback
                        .call1(py, (view_for(py, &slf, epoch, ViewIndex::Hedge(hedge.0))?,))?;
                }
            }
        }
        slf.borrow(py).check_revision(revision)?;
        mapped.revision = 0;
        mapped.element_epoch = 0;
        Ok(Self::from_state(mapped))
    }

    /// Decode one DOT graph into a `Graph`.
    ///
    /// Node, edge and half-edge payloads and drawing metadata come from the codec's decode
    /// callbacks. Names and metadata written by `to_dot()` are restored; otherwise the DOT
    /// graph name becomes the graph name. The codec is stored for later `to_dot()` calls and
    /// the render settings start empty.
    ///
    /// Parameters
    /// ----------
    /// source : str
    ///     DOT source text of a single graph.
    /// codec : DotCodec
    ///     Codec that converts DOT element data into payloads and drawing metadata.
    ///
    /// Returns
    /// -------
    /// Graph
    ///     The decoded graph.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the DOT text cannot be parsed, embedded metadata is invalid, or node or edge
    ///     names repeat.
    #[classmethod]
    #[pyo3(signature = (source, codec, *))]
    fn from_dot(
        _cls: &Bound<'_, PyType>,
        py: Python<'_>,
        source: &str,
        codec: Py<PyDotCodec>,
    ) -> PyResult<Self> {
        dot::decode_dot(py, source, codec)
    }

    /// Decode every graph of a DOT document, in document order.
    ///
    /// Each graph is decoded as by `from_dot()` with the same codec.
    ///
    /// Parameters
    /// ----------
    /// source : str
    ///     DOT source text containing any number of graphs.
    /// codec : DotCodec
    ///     Codec that converts DOT element data into payloads and drawing metadata.
    ///
    /// Returns
    /// -------
    /// list[Graph]
    ///     The decoded graphs.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the DOT text cannot be parsed, embedded metadata is invalid, or names repeat
    ///     within a graph.
    #[classmethod]
    #[pyo3(signature = (source, codec, *))]
    fn from_dot_set(
        _cls: &Bound<'_, PyType>,
        py: Python<'_>,
        source: &str,
        codec: Py<PyDotCodec>,
    ) -> PyResult<Vec<Self>> {
        dot::decode_dot_set(py, source, codec)
    }

    /// Read a file and decode its single DOT graph as by `from_dot()`.
    ///
    /// Parameters
    /// ----------
    /// path : str or os.PathLike[str]
    ///     Path of a UTF-8 DOT file.
    /// codec : DotCodec
    ///     Codec that converts DOT element data into payloads and drawing metadata.
    ///
    /// Returns
    /// -------
    /// Graph
    ///     The decoded graph.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the file cannot be read or its DOT text cannot be decoded.
    #[classmethod]
    #[pyo3(signature = (path, codec, *))]
    fn from_dot_file(
        _cls: &Bound<'_, PyType>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr="builtins.str | os.PathLike[builtins.str]", imports=("builtins", "os")))]
        path: PathBuf,
        codec: Py<PyDotCodec>,
    ) -> PyResult<Self> {
        let source = std::fs::read_to_string(&path).map_err(|error| {
            PyValueError::new_err(format!("failed to read {}: {error}", path.display()))
        })?;
        dot::decode_dot(py, &source, codec)
    }

    /// Encode the graph as DOT text that `from_dot()` can decode again.
    ///
    /// Payloads and drawing metadata pass through the codec's encode callbacks; graph, node and
    /// edge names and codec payloads are embedded as Linnet metadata attributes.
    ///
    /// Parameters
    /// ----------
    /// codec : DotCodec or None, optional
    ///     Codec used for encoding. Defaults to None, which uses the codec stored with the graph.
    ///
    /// Returns
    /// -------
    /// str
    ///     The DOT source.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If no codec is given or stored, or encoded attributes use reserved names.
    #[pyo3(signature = (codec=None))]
    fn to_dot(&self, py: Python<'_>, codec: Option<Py<PyDotCodec>>) -> PyResult<String> {
        dot::encode_graph(py, self, codec)
    }

    /// Snapshot a drawing, using native SVG geometry for ordinary graph settings.
    ///
    /// Drawing selectors in the effective settings are evaluated against live element views
    /// before the scene is laid out.
    ///
    /// Parameters
    /// ----------
    /// config : RenderSettings or None, optional
    ///     Settings merged over `render_config` for this drawing only; fields it sets take
    ///     precedence. Defaults to None, which uses `render_config` unchanged.
    ///
    /// Returns
    /// -------
    /// DiagramView
    ///     A prepared view that can be displayed or exported.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If `config` is not `RenderSettings`.
    #[pyo3(signature = (*, config=None))]
    fn render(
        slf: Py<PyGraph>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "RenderSettings | None"))] config: Option<
            &Bound<'_, PyAny>,
        >,
    ) -> PyResult<PyDiagramView> {
        render::render_graph(py, &slf, config, None, None)
    }

    /// Render the graph and return a static single-page SVG document.
    ///
    /// Without `browser`, labels use a completed notebook measurement when available, outlines
    /// from the optional `typst` Python package when installed, and estimated metrics
    /// otherwise.
    ///
    /// Parameters
    /// ----------
    /// config : RenderSettings or None, optional
    ///     Settings merged over `render_config` for this export. Defaults to None.
    /// browser : str or None, optional
    ///     `"chromium"` measures labels in headless Chromium before exporting. Defaults to
    ///     None.
    ///
    /// Returns
    /// -------
    /// str
    ///     The SVG markup.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If `config` is not `RenderSettings`.
    /// ValueError
    ///     If `browser` is not `"chromium"`.
    #[pyo3(signature = (*, config=None, browser=None))]
    fn to_svg(
        slf: Py<PyGraph>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "RenderSettings | None"))] config: Option<
            &Bound<'_, PyAny>,
        >,
        browser: Option<&str>,
    ) -> PyResult<String> {
        render::render_graph(py, &slf, config, None, None)?
            .snapshot(py, browser)?
            .to_svg()
    }

    #[pyo3(signature = ())]
    fn _mime_(slf: Py<PyGraph>, py: Python<'_>) -> PyResult<Py<PyAny>> {
        render::render_graph(py, &slf, None, None, None)?._mime_(py)
    }

    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        slf: Py<PyGraph>,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        render::render_graph(py, &slf, None, None, None)?._repr_mimebundle_(py, include, exclude)
    }

    /// Select every half-edge of the graph together with its isolated nodes.
    #[pyo3(name = "full_subgraph", signature = ())]
    fn py_full_subgraph(slf: Py<PyGraph>, py: Python<'_>) -> PyResult<PySubgraph> {
        Self::full_subgraph(slf, py)
    }

    /// Return a selection of this graph that contains nothing.
    #[pyo3(name = "empty_subgraph", signature = ())]
    fn py_empty_subgraph(slf: Py<PyGraph>, py: Python<'_>) -> PyResult<PySubgraph> {
        Self::empty_subgraph(slf, py)
    }

    /// Select elements of the graph by index or name.
    ///
    /// The selection is the union of each node's incident half-edges (an isolated node is
    /// recorded as a node), both half-edges of each edge (the single half-edge of a dangling
    /// edge) and each listed half-edge.
    ///
    /// Parameters
    /// ----------
    /// nodes : typing.Sequence[int | str], optional
    ///     Node indices or names to include. Defaults to none.
    /// edges : typing.Sequence[int | str], optional
    ///     Edge indices or names to include. Defaults to none.
    /// half_edges : typing.Sequence[int], optional
    ///     Half-edge indices to include. Defaults to none.
    ///
    /// Returns
    /// -------
    /// Subgraph
    ///     The selection, valid until the graph's topology changes.
    ///
    /// Raises
    /// ------
    /// IndexError
    ///     If an index is out of range.
    /// KeyError
    ///     If a name matches no node or edge.
    #[pyo3(
        name = "subgraph",
        signature = (*, nodes=Vec::new(), edges=Vec::new(), half_edges=Vec::new())
    )]
    fn py_subgraph(
        slf: Py<PyGraph>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr="typing.Sequence[builtins.int | builtins.str]", imports=("builtins", "typing")))]
        nodes: Vec<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Sequence[builtins.int | builtins.str]", imports=("builtins", "typing")))]
        edges: Vec<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Sequence[builtins.int]", imports=("builtins", "typing")))]
        half_edges: Vec<usize>,
    ) -> PyResult<PySubgraph> {
        Self::subgraph(slf, py, nodes, edges, half_edges)
    }

    /// Select elements for which predicates return a truthy value.
    ///
    /// Each predicate receives a live view of every element of its kind. Accepted nodes
    /// contribute their incident half-edges (or themselves when isolated), accepted edges both
    /// half-edges, and accepted half-edges themselves.
    ///
    /// Parameters
    /// ----------
    /// node : typing.Callable[[Node], bool] or None, optional
    ///     Node predicate. Defaults to None, which selects no node.
    /// edge : typing.Callable[[Edge], bool] or None, optional
    ///     Edge predicate. Defaults to None, which selects no edge.
    /// half_edge : typing.Callable[[HalfEdge], bool] or None, optional
    ///     Half-edge predicate. Defaults to None, which selects no half-edge.
    ///
    /// Returns
    /// -------
    /// Subgraph
    ///     The union of all accepted elements.
    ///
    /// Raises
    /// ------
    /// ReferenceError
    ///     If a predicate changes the graph's topology.
    #[pyo3(
        name = "filter",
        signature = (*, node=None, edge=None, half_edge=None)
    )]
    fn py_filter(
        slf: Py<PyGraph>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr="typing.Callable[[Node], builtins.bool] | None", imports=("builtins", "typing")))]
        node: Option<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Callable[[Edge], builtins.bool] | None", imports=("builtins", "typing")))]
        edge: Option<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Callable[[HalfEdge], builtins.bool] | None", imports=("builtins", "typing")))]
        half_edge: Option<Py<PyAny>>,
    ) -> PyResult<PySubgraph> {
        Self::filter(slf, py, node, edge, half_edge)
    }

    /// Return live views of the nodes a selection touches, in ascending index order.
    ///
    /// A node is touched when one of its half-edges is selected or it is a selected isolated
    /// node.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph
    ///     Selection of this graph at its current revision.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "nodes_of", signature = (subgraph))]
    fn py_nodes_of(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: &PySubgraph,
    ) -> PyResult<Vec<Py<PyNode>>> {
        Self::nodes_of(slf, py, subgraph)
    }

    /// Return live views of the edges with at least one selected half-edge.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph
    ///     Selection of this graph at its current revision.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "edges_of", signature = (subgraph))]
    fn py_edges_of(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: &PySubgraph,
    ) -> PyResult<Vec<Py<PyEdge>>> {
        Self::edges_of(slf, py, subgraph)
    }

    /// Return live views of the selected half-edges, in ascending index order.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph
    ///     Selection of this graph at its current revision.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "half_edges_of", signature = (subgraph))]
    fn py_half_edges_of(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: &PySubgraph,
    ) -> PyResult<Vec<Py<PyHalfEdge>>> {
        Self::half_edges_of(slf, py, subgraph)
    }

    /// Return selected half-edges that lie on the selection's internal boundary.
    ///
    /// These are the selected half-edges that are dangling or whose opposite half-edge is not
    /// selected.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph
    ///     Selection of this graph at its current revision.
    ///
    /// Returns
    /// -------
    /// Subgraph
    ///     The internal boundary half-edges.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "internal_boundary", signature = (subgraph))]
    fn py_internal_boundary(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: &PySubgraph,
    ) -> PyResult<PySubgraph> {
        Self::internal_boundary(slf, py, subgraph)
    }

    /// Return all boundary half-edges incident to nodes touched by the selection.
    ///
    /// A half-edge at a touched node belongs to the boundary when it is dangling or its
    /// opposite half-edge is not selected, so unselected half-edges can be included.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph
    ///     Selection of this graph at its current revision.
    ///
    /// Returns
    /// -------
    /// Subgraph
    ///     The boundary half-edges.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "boundary", signature = (subgraph))]
    fn py_boundary(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: &PySubgraph,
    ) -> PyResult<PySubgraph> {
        Self::boundary(slf, py, subgraph)
    }

    /// Return dangling/external half-edges as a composable structural selection.
    #[pyo3(name = "external_half_edges", signature = ())]
    fn py_external_half_edges(slf: Py<PyGraph>, py: Python<'_>) -> PyResult<PySubgraph> {
        Self::external_half_edges(slf, py)
    }

    /// Split a selection into its connected components.
    ///
    /// Components are connected through selected half-edges; each selected isolated node forms
    /// its own component, listed after the others.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    ///
    /// Returns
    /// -------
    /// list[Subgraph]
    ///     One selection per component.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "connected_components", signature = (subgraph=None))]
    fn py_connected_components(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: Option<&PySubgraph>,
    ) -> PyResult<Vec<PySubgraph>> {
        Self::connected_components(slf, py, subgraph)
    }

    /// Count the connected components of a selection, including selected isolated nodes.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "count_connected_components", signature = (subgraph=None))]
    fn py_count_connected_components(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: Option<&PySubgraph>,
    ) -> PyResult<usize> {
        Self::count_connected_components(slf, py, subgraph)
    }

    /// Return whether a selection has at most one connected component.
    ///
    /// Selected isolated nodes count as components, so an empty selection is connected.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "is_connected", signature = (subgraph=None))]
    fn py_is_connected(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: Option<&PySubgraph>,
    ) -> PyResult<bool> {
        Self::is_connected(slf, py, subgraph)
    }

    /// Return the number of independent cycles of a selection.
    ///
    /// This is the number of internal edges plus the number of connected components minus the
    /// number of nodes.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "cyclomatic_number", signature = (subgraph=None))]
    fn py_cyclomatic_number(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: Option<&PySubgraph>,
    ) -> PyResult<usize> {
        Self::cyclomatic_number(slf, py, subgraph)
    }

    /// Test directed reachability within an optional structural selection.
    ///
    /// Both endpoints must belong to the selected subgraph; otherwise this raises `ValueError`.
    ///
    /// A node always reaches itself; a selected isolated node reaches no other node.
    ///
    /// Parameters
    /// ----------
    /// source : Node, int, or str
    ///     Start node, as a live view, index or name.
    /// target : Node, int, or str
    ///     Destination node, as a live view, index or name.
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    /// direction : DirectionBasis, optional
    ///     `DirectionBasis.Underlying` follows the stored source-to-sink roles;
    ///     `DirectionBasis.Superficial` applies each edge's orientation and ignores undirected
    ///     edges. Defaults to `DirectionBasis.Underlying`.
    ///
    /// Returns
    /// -------
    /// bool
    ///     Whether a directed path from `source` to `target` exists within the selection.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If an endpoint is not part of the selection, `subgraph` is a live selection of a
    ///     different graph, or a live `Node` view belongs to another graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created, or if a `Node`
    ///     view is stale after a topology transformation of its graph.
    #[pyo3(
        name = "is_reachable",
        signature = (source, target, *, subgraph=None, direction=PyDirectionBasis::Underlying)
    )]
    fn py_is_reachable(
        slf: Py<PyGraph>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr="Node | builtins.int | builtins.str", imports=("builtins")))]
        source: &Bound<'_, PyAny>,
        #[gen_stub(override_type(type_repr="Node | builtins.int | builtins.str", imports=("builtins")))]
        target: &Bound<'_, PyAny>,
        subgraph: Option<&PySubgraph>,
        direction: PyDirectionBasis,
    ) -> PyResult<bool> {
        Self::is_reachable(slf, py, source, target, subgraph, direction)
    }

    /// Return a deterministic topological order for the selected directed graph.
    ///
    /// Explicitly selected zero-crown nodes appear first in ascending graph order.
    ///
    /// The remaining nodes follow in Kahn order.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    /// direction : DirectionBasis, optional
    ///     `DirectionBasis.Underlying` follows the stored source-to-sink roles;
    ///     `DirectionBasis.Superficial` applies each edge's orientation and ignores undirected
    ///     edges. Defaults to `DirectionBasis.Underlying`.
    ///
    /// Returns
    /// -------
    /// list[Node]
    ///     Live views in topological order.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the selected directed graph contains a cycle, or `subgraph` is a live selection
    ///     of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(
        name = "topological_order",
        signature = (*, subgraph=None, direction=PyDirectionBasis::Underlying)
    )]
    fn py_topological_order(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: Option<&PySubgraph>,
        direction: PyDirectionBasis,
    ) -> PyResult<Vec<Py<PyNode>>> {
        Self::topological_order(slf, py, subgraph, direction)
    }

    /// Return a new graph with directionally redundant DAG edges removed.
    ///
    /// An edge is redundant when a longer directed path connects the same nodes. The copy keeps
    /// the graph's name, global data, codec and render settings; this graph is unchanged.
    ///
    /// Parameters
    /// ----------
    /// direction : DirectionBasis, optional
    ///     `DirectionBasis.Underlying` follows the stored source-to-sink roles;
    ///     `DirectionBasis.Superficial` applies each edge's orientation and ignores undirected
    ///     edges. Defaults to `DirectionBasis.Underlying`.
    ///
    /// Returns
    /// -------
    /// Graph
    ///     The reduced graph.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the directed graph contains a cycle.
    #[pyo3(
        name = "transitive_reduction",
        signature = (*, direction=PyDirectionBasis::Underlying)
    )]
    fn py_transitive_reduction(
        slf: Py<PyGraph>,
        py: Python<'_>,
        direction: PyDirectionBasis,
    ) -> PyResult<PyGraph> {
        Self::transitive_reduction(slf, py, direction)
    }

    /// Build a depth-first traversal tree from a root node.
    ///
    /// Parameters
    /// ----------
    /// root : Node, int, or str
    ///     Root node, as a live view, index or name; it must belong to the selection.
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    /// include : int or None, optional
    ///     Index of an internal half-edge at the root that the traversal follows first.
    ///     Defaults to None.
    ///
    /// Returns
    /// -------
    /// TraversalTree
    ///     The traversal tree over the reachable part of the selection.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the root is not part of the selection, `include` is dangling or not incident to
    ///     the root (or the root is an isolated node), `subgraph` is a live selection of a
    ///     different graph, or a live `Node` view belongs to another graph.
    /// IndexError
    ///     If `include` is out of range.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created, or if a `Node`
    ///     view is stale after a topology transformation of its graph.
    #[pyo3(
        name = "depth_first_traverse",
        signature = (root, *, subgraph=None, include=None)
    )]
    fn py_depth_first_traverse(
        slf: Py<PyGraph>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr="Node | builtins.int | builtins.str", imports=("builtins")))]
        root: &Bound<'_, PyAny>,
        subgraph: Option<&PySubgraph>,
        include: Option<usize>,
    ) -> PyResult<PyTraversalTree> {
        Self::depth_first_traverse(slf, py, root, subgraph, include)
    }

    /// Build a breadth-first traversal tree from a root node.
    ///
    /// Parameters
    /// ----------
    /// root : Node, int, or str
    ///     Root node, as a live view, index or name; it must belong to the selection.
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    /// include : int or None, optional
    ///     Index of an internal half-edge at the root that the traversal follows first.
    ///     Defaults to None.
    ///
    /// Returns
    /// -------
    /// TraversalTree
    ///     The traversal tree over the reachable part of the selection.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the root is not part of the selection, `include` is dangling or not incident to
    ///     the root (or the root is an isolated node), `subgraph` is a live selection of a
    ///     different graph, or a live `Node` view belongs to another graph.
    /// IndexError
    ///     If `include` is out of range.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created, or if a `Node`
    ///     view is stale after a topology transformation of its graph.
    #[pyo3(
        name = "breadth_first_traverse",
        signature = (root, *, subgraph=None, include=None)
    )]
    fn py_breadth_first_traverse(
        slf: Py<PyGraph>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr="Node | builtins.int | builtins.str", imports=("builtins")))]
        root: &Bound<'_, PyAny>,
        subgraph: Option<&PySubgraph>,
        include: Option<usize>,
    ) -> PyResult<PyTraversalTree> {
        Self::breadth_first_traverse(slf, py, root, subgraph, include)
    }

    /// Select the half-edges of a selection that lie on no cycle within it.
    ///
    /// Dangling half-edges lie on no cycle and are therefore included.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    ///
    /// Returns
    /// -------
    /// Subgraph
    ///     The bridge half-edges.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "bridges", signature = (subgraph=None))]
    fn py_bridges(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: Option<&PySubgraph>,
    ) -> PyResult<PySubgraph> {
        Self::bridges(slf, py, subgraph)
    }

    /// Compute a cycle basis of a selection from depth-first spanning trees.
    ///
    /// Each non-tree internal edge closes one fundamental cycle with the tree.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    ///
    /// Returns
    /// -------
    /// tuple[list[Cycle], Subgraph]
    ///     The basis cycles and the spanning forest that defines them.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "cycle_basis", signature = (subgraph=None))]
    fn py_cycle_basis(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: Option<&PySubgraph>,
    ) -> PyResult<(Vec<PyCycle>, PySubgraph)> {
        Self::cycle_basis(slf, py, subgraph)
    }

    /// Enumerate every spanning forest of a selection.
    ///
    /// Each forest also records the selection's isolated nodes.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    ///
    /// Returns
    /// -------
    /// list[Subgraph]
    ///     One selection per spanning forest.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "all_spanning_forests", signature = (subgraph=None))]
    fn py_all_spanning_forests(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: Option<&PySubgraph>,
    ) -> PyResult<Vec<PySubgraph>> {
        Self::all_spanning_forests(slf, py, subgraph)
    }

    /// Enumerate inclusion-minimal cutsets with an inclusive boundary-size range.
    ///
    /// Bounds default to `[1, unbounded]`; `min_size=0` is rejected because a bond is non-empty.
    ///
    /// A bond is returned as the boundary half-edges of one side of the cut, and its size is
    /// the number of those half-edges. Results are sorted by their half-edge indices.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    /// min_size : int or None, optional
    ///     Smallest accepted bond size. Defaults to None, meaning 1.
    /// max_size : int or None, optional
    ///     Largest accepted bond size. Defaults to None, meaning unbounded.
    ///
    /// Returns
    /// -------
    /// list[Subgraph]
    ///     The bonds within the size range.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `min_size` is 0, exceeds `max_size`, or `subgraph` is a live selection of a
    ///     different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(
        name = "all_bonds",
        signature = (*, subgraph=None, min_size=None, max_size=None)
    )]
    fn py_all_bonds(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: Option<&PySubgraph>,
        min_size: Option<usize>,
        max_size: Option<usize>,
    ) -> PyResult<Vec<PySubgraph>> {
        Self::all_bonds(slf, py, subgraph, min_size, max_size)
    }

    /// Find one native inclusion-minimal cutset within an inclusive size range.
    ///
    /// The bond is returned as in `all_bonds()`; which bond is found depends on the search
    /// order.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    /// min_size : int or None, optional
    ///     Smallest accepted bond size. Defaults to None, meaning 1.
    /// max_size : int or None, optional
    ///     Largest accepted bond size. Defaults to None, meaning unbounded.
    ///
    /// Returns
    /// -------
    /// Subgraph or None
    ///     One bond within the size range, or None if none exists.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `min_size` is 0, exceeds `max_size`, or `subgraph` is a live selection of a
    ///     different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(
        name = "find_bond",
        signature = (*, subgraph=None, min_size=None, max_size=None)
    )]
    fn py_find_bond(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: Option<&PySubgraph>,
        min_size: Option<usize>,
        max_size: Option<usize>,
    ) -> PyResult<Option<PySubgraph>> {
        Self::find_bond(slf, py, subgraph, min_size, max_size)
    }

    /// Enumerate circuits only when the complete cycle-space candidate count fits the bound.
    ///
    /// `max_results` bounds all non-empty combinations of a cycle basis, not only
    /// the combinations that ultimately form circuits.
    ///
    /// Parameters
    /// ----------
    /// max_results : int
    ///     Upper bound on `2**r - 1`, the number of candidate combinations for cycle-space
    ///     rank `r`.
    /// subgraph : Subgraph or None, optional
    ///     Restrict the computation to this selection of the graph at its current revision.
    ///     Defaults to None, the whole graph.
    ///
    /// Returns
    /// -------
    /// list[Cycle]
    ///     Every circuit (simple cycle) of the selection.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the candidate count exceeds `max_results` or is not representable, or `subgraph`
    ///     is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(
        name = "all_cycles",
        signature = (*, max_results, subgraph=None)
    )]
    fn py_all_cycles(
        slf: Py<PyGraph>,
        py: Python<'_>,
        max_results: usize,
        subgraph: Option<&PySubgraph>,
    ) -> PyResult<Vec<PyCycle>> {
        Self::all_cycles(slf, py, max_results, subgraph)
    }

    /// Enumerate tadpole components after identifying a non-empty terminal node set.
    ///
    /// After identifying the terminals into one node, each tadpole is a bridge-separated
    /// component of cycles that does not touch the identified node. Its selection also contains
    /// every edge incident to its nodes. Results are sorted by their half-edge indices.
    ///
    /// Parameters
    /// ----------
    /// externals : typing.Sequence[Node | int | str]
    ///     Distinct terminal nodes, as live views, indices or names, each with at least one
    ///     incident half-edge.
    ///
    /// Returns
    /// -------
    /// list[Subgraph]
    ///     One selection per tadpole.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `externals` is empty, repeats a node, contains a node without incident
    ///     half-edges, or a live `Node` view belongs to another graph.
    /// ReferenceError
    ///     If a `Node` view is stale after a topology transformation of its graph.
    #[pyo3(name = "tadpoles", signature = (externals))]
    fn py_tadpoles(
        slf: Py<PyGraph>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr="typing.Sequence[Node | builtins.int | builtins.str]", imports=("builtins", "typing")))]
        externals: Vec<Py<PyAny>>,
    ) -> PyResult<Vec<PySubgraph>> {
        Self::tadpoles(slf, py, externals)
    }

    /// Enumerate all native separating partitions between two disjoint, non-empty node groups.
    ///
    /// Returns an empty list if no terminal-rooted partition exists (for example, when the graph
    /// contains live isolated nodes or components disconnected from both terminal groups).
    /// Disconnected terminal-rooted components yield a partition with an empty boundary.
    ///
    /// Results are sorted by the half-edge indices of the source side, boundary and target
    /// side.
    ///
    /// Parameters
    /// ----------
    /// source : typing.Sequence[int | str]
    ///     Indices or names of the source-side terminal nodes.
    /// target : typing.Sequence[int | str]
    ///     Indices or names of the target-side terminal nodes.
    ///
    /// Returns
    /// -------
    /// list[CutPartition]
    ///     The separating partitions.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If a group is empty, the groups overlap, a terminal has no incident half-edge, or a
    ///     group has no boundary half-edge.
    /// IndexError
    ///     If a node index is out of range.
    /// KeyError
    ///     If a name matches no node.
    #[pyo3(name = "all_cuts", signature = (source, target))]
    fn py_all_cuts(
        slf: Py<PyGraph>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr="typing.Sequence[builtins.int | builtins.str]", imports=("builtins", "typing")))]
        source: Vec<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Sequence[builtins.int | builtins.str]", imports=("builtins", "typing")))]
        target: Vec<Py<PyAny>>,
    ) -> PyResult<Vec<PyCutPartition>> {
        Self::all_cuts(slf, py, source, target)
    }

    /// Append one declarative node and return its fresh live view.
    ///
    /// The node receives the next node index, the spec's data by identity and a copy of its
    /// drawing metadata. Existing element views stay valid; subgraphs and other topology results
    /// become stale.
    ///
    /// Parameters
    /// ----------
    /// spec : NodeSpec
    ///     Node description returned by `node()`.
    ///
    /// Returns
    /// -------
    /// Node
    ///     Live view of the new node.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the spec's name is already used by a node of this graph.
    #[pyo3(name = "add_node", signature = (spec))]
    fn py_add_node(
        slf: Py<PyGraph>,
        py: Python<'_>,
        spec: PyRef<'_, PyNodeSpec>,
    ) -> PyResult<Py<PyNode>> {
        Self::add_node(slf, py, spec)
    }

    /// Append one declarative internal or dangling edge and return its fresh live view.
    ///
    /// The edge receives the next edge index, the spec's data by identity and copies of its
    /// drawing metadata. Endpoint targets resolve against this graph: live `Node` views of
    /// this graph, named `NodeSpec`s by name, node indices and node names. Existing element views
    /// stay valid; subgraphs and other topology results become stale.
    ///
    /// Parameters
    /// ----------
    /// spec : EdgeSpec
    ///     Edge description returned by `edge()`.
    ///
    /// Returns
    /// -------
    /// Edge
    ///     Live view of the new edge.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the spec's name is already used by an edge of this graph, a live `Node` endpoint
    ///     view belongs to another graph, or both endpoints have the same flow.
    /// TypeError
    ///     If an endpoint is an unnamed `NodeSpec` or has an unsupported type.
    /// KeyError
    ///     If an endpoint name matches no node.
    /// IndexError
    ///     If an endpoint index is out of range.
    /// ReferenceError
    ///     If a `Node` endpoint view is stale after a topology transformation of its graph.
    #[pyo3(name = "add_edge", signature = (spec))]
    fn py_add_edge(
        slf: Py<PyGraph>,
        py: Python<'_>,
        spec: PyRef<'_, PyEdgeSpec>,
    ) -> PyResult<Py<PyEdge>> {
        Self::add_edge(slf, py, spec)
    }

    /// Split a paired edge at one half-edge, preserving the opposite edge value.
    ///
    /// Both half-edges become dangling and keep their flows. The half-edge `at` gets a new
    /// edge built from `replacement`, while the opposite half-edge keeps the original edge's
    /// data, name, drawing and orientation. Existing element views and topology results of this
    /// graph become stale.
    ///
    /// Parameters
    /// ----------
    /// at : HalfEdge or int
    ///     Half-edge (live view of this graph, or index) that receives the new edge.
    /// replacement : EdgeValue
    ///     Data and drawing metadata for the new edge; data is stored by identity and drawing
    ///     metadata is copied.
    /// name : str or None, optional
    ///     Unique name of the new edge. Defaults to None.
    /// orientation : Orientation, optional
    ///     Orientation of the new edge. Defaults to `Orientation.Default`.
    ///
    /// Returns
    /// -------
    /// tuple[Edge, Edge]
    ///     Live views of the new edge at `at` and of the original edge at the opposite
    ///     half-edge.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `at` is a dangling half-edge, `name` duplicates an edge name, or a live
    ///     `HalfEdge` view belongs to another graph.
    /// IndexError
    ///     If the half-edge index is out of range.
    /// ReferenceError
    ///     If a `HalfEdge` view is stale after a topology transformation of its graph.
    #[pyo3(
        name = "split_edge",
        signature = (at, replacement, *, name=None, orientation=PyOrientation::Default)
    )]
    fn py_split_edge(
        slf: Py<PyGraph>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "_HalfEdgeTarget"))] at: &Bound<'_, PyAny>,
        replacement: PyRef<'_, PyEdgeValue>,
        name: Option<String>,
        orientation: PyOrientation,
    ) -> PyResult<(Py<PyEdge>, Py<PyEdge>)> {
        Self::split_edge(slf, py, at, replacement, name, orientation)
    }

    /// Connect two dangling half-edges; the first becomes the source endpoint.
    ///
    /// The two dangling edges are replaced by one internal edge built from `replacement`; the
    /// data of the replaced dangling edges is discarded. Existing element views and topology
    /// results of this graph become stale.
    ///
    /// Parameters
    /// ----------
    /// source : HalfEdge or int
    ///     Dangling half-edge (live view of this graph, or index) that becomes the source.
    /// sink : HalfEdge or int
    ///     A different dangling half-edge that becomes the sink.
    /// replacement : EdgeValue
    ///     Data and drawing metadata for the connected edge; data is stored by identity and
    ///     drawing metadata is copied.
    /// name : str or None, optional
    ///     Unique name of the connected edge. Defaults to None.
    /// orientation : Orientation, optional
    ///     Orientation of the connected edge. Defaults to `Orientation.Default`.
    ///
    /// Returns
    /// -------
    /// Edge
    ///     Live view of the connected edge.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If both arguments name the same half-edge, either half-edge is not dangling, `name`
    ///     duplicates an edge name, or a live `HalfEdge` view belongs to another graph.
    /// IndexError
    ///     If a half-edge index is out of range.
    /// ReferenceError
    ///     If a `HalfEdge` view is stale after a topology transformation of its graph.
    #[pyo3(
        name = "connect",
        signature = (source, sink, replacement, *, name=None, orientation=PyOrientation::Default)
    )]
    fn py_connect(
        slf: Py<PyGraph>,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "_HalfEdgeTarget"))] source: &Bound<'_, PyAny>,
        #[gen_stub(override_type(type_repr = "_HalfEdgeTarget"))] sink: &Bound<'_, PyAny>,
        replacement: PyRef<'_, PyEdgeValue>,
        name: Option<String>,
        orientation: PyOrientation,
    ) -> PyResult<Py<PyEdge>> {
        Self::connect(slf, py, source, sink, replacement, name, orientation)
    }

    /// Copy a structural subgraph into an independent graph.
    ///
    /// The copy contains the touched nodes and selected half-edges; an edge with only one
    /// selected half-edge becomes dangling. Payloads are shared by identity, drawing metadata is
    /// copied, and the graph's name, global data, codec and render settings are carried over.
    /// This graph is unchanged.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph
    ///     Selection of this graph at its current revision.
    ///
    /// Returns
    /// -------
    /// Graph
    ///     The independent copy.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "concretize", signature = (subgraph))]
    fn py_concretize(slf: Py<PyGraph>, py: Python<'_>, subgraph: &PySubgraph) -> PyResult<PyGraph> {
        Self::concretize(slf, py, subgraph)
    }

    /// Remove a structural subgraph and return it as an independent graph.
    ///
    /// The returned graph is built as by `concretize()` and carries this graph's name, global
    /// data, codec and render settings. An empty selection returns an empty graph and leaves
    /// this graph untouched; otherwise existing element views and topology results of this graph
    /// become stale.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph
    ///     Selection of this graph at its current revision.
    ///
    /// Returns
    /// -------
    /// Graph
    ///     The removed part.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "extract", signature = (subgraph))]
    fn py_extract(slf: Py<PyGraph>, py: Python<'_>, subgraph: &PySubgraph) -> PyResult<PyGraph> {
        Self::extract(slf, py, subgraph)
    }

    /// Delete a structural subgraph.
    ///
    /// Selected half-edges and selected isolated nodes are removed. An empty selection leaves
    /// the graph untouched; otherwise existing element views and topology results of this graph
    /// become stale.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph
    ///     Selection of this graph at its current revision.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `subgraph` is a live selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(name = "delete", signature = (subgraph))]
    fn py_delete(slf: Py<PyGraph>, py: Python<'_>, subgraph: &PySubgraph) -> PyResult<()> {
        Self::delete(slf, py, subgraph)
    }

    /// Contract a non-empty subgraph into one replacement node.
    ///
    /// The selected nodes and half-edges are replaced by a single node built from
    /// `replacement`; half-edges leaving the selection attach to it. A selection with no
    /// half-edge leaving it is deleted and the replacement node is added separately.
    /// Existing element views and topology results of this graph become stale.
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph
    ///     Selection of this graph at its current revision.
    /// replacement : NodeValue
    ///     Data and drawing metadata for the new node; data is stored by identity and drawing
    ///     metadata is copied.
    /// name : str or None, optional
    ///     Unique name of the new node. Defaults to None.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the selection is empty, `name` duplicates a node name, or `subgraph` is a live
    ///     selection of a different graph.
    /// ReferenceError
    ///     If `subgraph` is stale because its graph was cleared or its topology changed (for
    ///     example by a mutation or `set_orientation`) after it was created.
    #[pyo3(
        name = "contract",
        signature = (subgraph, replacement, *, name=None)
    )]
    fn py_contract(
        slf: Py<PyGraph>,
        py: Python<'_>,
        subgraph: &PySubgraph,
        replacement: PyRef<'_, PyNodeValue>,
        name: Option<String>,
    ) -> PyResult<()> {
        Self::contract(slf, py, subgraph, replacement, name)
    }

    /// Append another graph without matching dangling half-edges.
    ///
    /// The result contains this graph's elements followed by copies of `other`'s, with indices
    /// of `other`'s elements shifted accordingly. It keeps this graph's name, global data,
    /// codec and render settings. Neither input is changed.
    ///
    /// Parameters
    /// ----------
    /// other : Graph
    ///     Graph whose elements are appended.
    ///
    /// Returns
    /// -------
    /// Graph
    ///     The combined graph.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If node or edge names collide between the two graphs.
    #[pyo3(name = "append", signature = (other))]
    fn py_append(slf: Py<PyGraph>, py: Python<'_>, other: Py<PyGraph>) -> PyResult<PyGraph> {
        Self::append(slf, py, other)
    }

    /// Append another graph in place without matching dangling half-edges.
    ///
    /// Copies of `other`'s elements are added after this graph's elements; `other` is
    /// unchanged. Existing element views and topology results of this graph become stale.
    ///
    /// Parameters
    /// ----------
    /// other : Graph
    ///     Graph whose elements are appended.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If node or edge names collide between the two graphs.
    #[pyo3(name = "append_mut", signature = (other))]
    fn py_append_mut(slf: Py<PyGraph>, py: Python<'_>, other: Py<PyGraph>) -> PyResult<()> {
        Self::append_mut(slf, py, other)
    }

    /// Join dangling half-edges selected by Python callbacks.
    ///
    /// Dangling half-edges of this graph are visited in index order and paired with the first
    /// dangling half-edge of `other` that `matching` accepts; each matched pair becomes one
    /// internal edge described by `merge`. Unmatched dangling half-edges remain dangling. The
    /// callbacks receive live views into the unchanged input graphs.
    ///
    /// Parameters
    /// ----------
    /// other : Graph
    ///     Graph whose elements are joined after this graph's elements; it is not changed.
    /// matching : typing.Callable[[HalfEdge, HalfEdge], bool]
    ///     Called with a dangling half-edge of this graph and one of `other`; returns whether
    ///     they should be connected.
    /// merge : typing.Callable[[HalfEdge, HalfEdge], tuple]
    ///     Called with each matched pair; returns the flow of this graph's half-edge in the new
    ///     edge (`Flow.Source` makes it the source), the new edge's orientation and name, and an
    ///     `EdgeValue` with its data and drawing metadata.
    ///
    /// Returns
    /// -------
    /// Graph
    ///     The joined graph, keeping this graph's name, global data, codec and render
    ///     settings.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If `matching` does not return a bool, or `merge` does not return a
    ///     `(Flow, Orientation, str | None, EdgeValue)` tuple.
    /// ValueError
    ///     If node or edge names collide in the joined graph.
    /// ReferenceError
    ///     If a callback changes the topology of either input graph.
    #[pyo3(name = "join", signature = (other, *, matching, merge))]
    fn py_join(
        slf: Py<PyGraph>,
        py: Python<'_>,
        other: Py<PyGraph>,
        #[gen_stub(override_type(type_repr="typing.Callable[[HalfEdge, HalfEdge], builtins.bool]", imports=("builtins", "typing")))]
        matching: Py<PyAny>,
        #[gen_stub(override_type(type_repr="typing.Callable[[HalfEdge, HalfEdge], tuple[Flow, Orientation, builtins.str | None, EdgeValue]]", imports=("builtins", "typing")))]
        merge: Py<PyAny>,
    ) -> PyResult<PyGraph> {
        Self::join(slf, py, other, matching, merge)
    }

    /// Join another graph in place while leaving the other graph unchanged.
    ///
    /// Dangling half-edges of this graph are visited in index order and paired with the first
    /// dangling half-edge of `other` that `matching` accepts; each matched pair becomes one
    /// internal edge described by `merge`. Unmatched dangling half-edges remain dangling. The
    /// callbacks receive live views into the input graphs before the join. Existing element
    /// views and topology results of this graph become stale.
    ///
    /// Parameters
    /// ----------
    /// other : Graph
    ///     Graph whose elements are joined after this graph's elements; it is not changed.
    /// matching : typing.Callable[[HalfEdge, HalfEdge], bool]
    ///     Called with a dangling half-edge of this graph and one of `other`; returns whether
    ///     they should be connected.
    /// merge : typing.Callable[[HalfEdge, HalfEdge], tuple]
    ///     Called with each matched pair; returns the flow of this graph's half-edge in the new
    ///     edge (`Flow.Source` makes it the source), the new edge's orientation and name, and an
    ///     `EdgeValue` with its data and drawing metadata.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If `matching` does not return a bool, or `merge` does not return a
    ///     `(Flow, Orientation, str | None, EdgeValue)` tuple.
    /// ValueError
    ///     If node or edge names collide in the joined graph.
    /// ReferenceError
    ///     If a callback changes the topology of either input graph.
    #[pyo3(name = "join_mut", signature = (other, *, matching, merge))]
    fn py_join_mut(
        slf: Py<PyGraph>,
        py: Python<'_>,
        other: Py<PyGraph>,
        #[gen_stub(override_type(type_repr="typing.Callable[[HalfEdge, HalfEdge], builtins.bool]", imports=("builtins", "typing")))]
        matching: Py<PyAny>,
        #[gen_stub(override_type(type_repr="typing.Callable[[HalfEdge, HalfEdge], tuple[Flow, Orientation, builtins.str | None, EdgeValue]]", imports=("builtins", "typing")))]
        merge: Py<PyAny>,
    ) -> PyResult<()> {
        Self::join_mut(slf, py, other, matching, merge)
    }

    fn __repr__(&self) -> PyResult<String> {
        let state = self.state.borrow();
        let state = state
            .as_ref()
            .ok_or_else(|| PyReferenceError::new_err("graph has been cleared"))?;
        Ok(format!(
            "Graph(nodes={}, edges={}, half_edges={})",
            state.graph.n_live(),
            state.graph.n_edges(),
            state.graph.n_hedges(),
        ))
    }

    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        let Ok(state) = self.state.try_borrow() else {
            return Ok(());
        };
        let Some(state) = state.as_ref() else {
            return Ok(());
        };
        for (_, _, node) in state.graph.iter_nodes() {
            visit.call(&node.data)?;
            visit.call(&node.drawing)?;
        }
        for (_, _, edge) in state.graph.iter_edges() {
            visit.call(&edge.data.data)?;
            visit.call(&edge.data.drawing)?;
        }
        for (_, half_edge) in state.graph.iter_hedges() {
            visit.call(&half_edge.data)?;
            visit.call(&half_edge.drawing)?;
        }
        visit.call(&state.codec)?;
        visit.call(&state.render_config)
    }

    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        *self.state.get_mut() = None;
    }
}

fn endpoint_record(
    py: Python<'_>,
    endpoint: &Py<PyHalfEdgeSpec>,
    node_indices: &BTreeMap<u64, NodeIndex>,
    node_names: &BTreeMap<String, NodeIndex>,
    node_count: usize,
) -> PyResult<(EndpointRole, HedgeData<HalfEdgeRecord>)> {
    let endpoint = endpoint.borrow(py);
    let target = endpoint
        .node
        .as_ref()
        .ok_or_else(|| PyReferenceError::new_err("half-edge specification has been cleared"))?
        .bind(py);
    let index = if let Ok(node) = target.extract::<PyRef<'_, PyNodeSpec>>() {
        node_indices.get(&node.token).copied().ok_or_else(|| {
            PyValueError::new_err(
                "an edge endpoint refers to a node that was not passed to build()",
            )
        })?
    } else if let Ok(node) = target.extract::<PyRef<'_, PyNode>>() {
        if let Some(name) = node.name(py)? {
            node_names.get(&name).copied().ok_or_else(|| {
                PyValueError::new_err(format!(
                    "live node endpoint name {name:?} does not match a node passed to build()"
                ))
            })?
        } else {
            let index = node.index(py)?;
            (index < node_count)
                .then_some(NodeIndex(index))
                .ok_or_else(|| PyIndexError::new_err("node endpoint index out of range"))?
        }
    } else if let Ok(index) = target.extract::<usize>() {
        (index < node_count)
            .then_some(NodeIndex(index))
            .ok_or_else(|| PyIndexError::new_err("node endpoint index out of range"))?
    } else if let Ok(name) = target.extract::<String>() {
        node_names
            .get(&name)
            .copied()
            .ok_or_else(|| PyKeyError::new_err(format!("unknown node {name:?}")))?
    } else {
        return Err(PyTypeError::new_err(
            "an endpoint target must be a NodeSpec, live Node, integer index, or node name",
        ));
    };
    Ok((
        endpoint.role,
        HedgeData {
            node: index,
            is_in_subgraph: false,
            data: HalfEdgeRecord {
                data: endpoint
                    .data
                    .as_ref()
                    .ok_or_else(|| {
                        PyReferenceError::new_err("half-edge specification has been cleared")
                    })?
                    .clone_ref(py),
                drawing: copy_drawing(
                    py,
                    endpoint.drawing.as_ref().ok_or_else(|| {
                        PyReferenceError::new_err("half-edge specification has been cleared")
                    })?,
                )?,
            },
        },
    ))
}

fn endpoint_record_for_graph(
    py: Python<'_>,
    endpoint: &Py<PyHalfEdgeSpec>,
    graph: &Py<PyGraph>,
    epoch: u64,
) -> PyResult<(EndpointRole, HedgeData<HalfEdgeRecord>)> {
    let endpoint = endpoint.borrow(py);
    let target = endpoint
        .node
        .as_ref()
        .ok_or_else(|| PyReferenceError::new_err("half-edge specification has been cleared"))?
        .bind(py);
    let node = if let Ok(view) = target.extract::<PyRef<'_, PyNode>>() {
        view.index_for_graph(py, graph, epoch)?
    } else if let Ok(spec) = target.extract::<PyRef<'_, PyNodeSpec>>() {
        let name = spec.name.as_deref().ok_or_else(|| {
            PyTypeError::new_err(
                "Graph.add_edge() cannot resolve an unnamed NodeSpec; use a live Node or index",
            )
        })?;
        let graph = graph.borrow(py);
        let state = graph.state.borrow();
        let index = state
            .as_ref()
            .expect("checked")
            .graph
            .iter_nodes()
            .find_map(|(index, _, node)| (node.name.as_deref() == Some(name)).then_some(index.0))
            .ok_or_else(|| PyKeyError::new_err(format!("unknown node {name:?}")))?;
        index
    } else {
        graph.borrow(py).resolve_node(target)?
    };
    Ok((
        endpoint.role,
        HedgeData {
            node: NodeIndex(node),
            is_in_subgraph: false,
            data: HalfEdgeRecord {
                data: endpoint
                    .data
                    .as_ref()
                    .ok_or_else(|| {
                        PyReferenceError::new_err("half-edge specification has been cleared")
                    })?
                    .clone_ref(py),
                drawing: copy_drawing(
                    py,
                    endpoint.drawing.as_ref().ok_or_else(|| {
                        PyReferenceError::new_err("half-edge specification has been cleared")
                    })?,
                )?,
            },
        },
    ))
}

impl PyEdgeSpec {
    fn snapshot(&self, py: Python<'_>) -> PyResult<EdgeRecord> {
        Ok(EdgeRecord {
            name: self.name.clone(),
            data: self
                .data
                .as_ref()
                .ok_or_else(|| PyReferenceError::new_err("edge specification has been cleared"))?
                .clone_ref(py),
            drawing: copy_drawing(
                py,
                self.drawing.as_ref().ok_or_else(|| {
                    PyReferenceError::new_err("edge specification has been cleared")
                })?,
            )?,
        })
    }

    pub(crate) fn incremental_records(
        &self,
        py: Python<'_>,
        graph: &Py<PyGraph>,
        epoch: u64,
    ) -> PyResult<IncrementalEdgeRecords> {
        let first = endpoint_record_for_graph(
            py,
            self.first
                .as_ref()
                .ok_or_else(|| PyReferenceError::new_err("edge specification has been cleared"))?,
            graph,
            epoch,
        )?;
        let second = self
            .second
            .as_ref()
            .map(|endpoint| endpoint_record_for_graph(py, endpoint, graph, epoch))
            .transpose()?;
        let (source, sink) = match (first, second) {
            ((EndpointRole::Source, source), Some((EndpointRole::Sink, sink)))
            | ((EndpointRole::Sink, sink), Some((EndpointRole::Source, source))) => {
                (Some(source), Some(sink))
            }
            ((EndpointRole::Source, source), None) => (Some(source), None),
            ((EndpointRole::Sink, sink), None) => (None, Some(sink)),
            _ => {
                return Err(PyValueError::new_err(
                    "an internal edge needs one source and one sink",
                ));
            }
        };
        Ok(IncrementalEdgeRecords {
            source,
            sink,
            edge: self.snapshot(py)?,
            orientation: self.orientation,
        })
    }
}

#[doc = build_function_doc!()]
#[cfg_attr(
    feature = "python-stubs",
    pyo3_stub_gen::derive::gen_stub_pyfunction(
        module = "symbolica.community.graph",
        python = r#"
    import typing

    def build(*items: _GraphItem, name: _OptionalString = None, global_data: _OptionalGlobalData = None, codec: _OptionalDotCodec = None, render_config: _OptionalRenderSettings = None) -> Graph:
        ...
"#
    )
)]
#[pyfunction(signature = (*items, name=None, global_data=None, codec=None, render_config=None))]
pub fn build(
    py: Python<'_>,
    items: &Bound<'_, PyTuple>,
    name: Option<String>,
    global_data: Option<PyGlobalData>,
    codec: Option<Py<PyDotCodec>>,
    render_config: Option<Py<PyAny>>,
) -> PyResult<PyGraph> {
    let mut node_specs = Vec::<Py<PyNodeSpec>>::new();
    let mut edge_specs = Vec::<Py<PyEdgeSpec>>::new();
    for item in items.iter() {
        if item.is_instance_of::<PyNodeSpec>() {
            node_specs.push(item.extract()?);
        } else if item.is_instance_of::<PyEdgeSpec>() {
            edge_specs.push(item.extract()?);
        } else {
            return Err(PyTypeError::new_err(
                "build() accepts only values returned by node() and edge()",
            ));
        }
    }

    let mut names = BTreeSet::new();
    let mut node_indices = BTreeMap::new();
    let mut node_names = BTreeMap::new();
    let mut builder = HedgeGraphBuilder::<EdgeRecord, NodeRecord, HalfEdgeRecord>::new();
    for spec in &node_specs {
        let spec = spec.borrow(py);
        if let Some(name) = &spec.name {
            if !names.insert(name.clone()) {
                return Err(PyValueError::new_err(format!(
                    "duplicate node name {name:?}"
                )));
            }
        }
        let index = builder.add_node(spec.snapshot(py)?);
        if let Some(name) = &spec.name {
            node_names.insert(name.clone(), index);
        }
        if node_indices.insert(spec.token, index).is_some() {
            return Err(PyValueError::new_err(
                "the same node specification was passed to build() more than once",
            ));
        }
    }

    names.clear();
    for spec in edge_specs {
        let spec = spec.borrow(py);
        if let Some(name) = &spec.name {
            if !names.insert(name.clone()) {
                return Err(PyValueError::new_err(format!(
                    "duplicate edge name {name:?}"
                )));
            }
        }
        let first = endpoint_record(
            py,
            spec.first
                .as_ref()
                .ok_or_else(|| PyReferenceError::new_err("edge specification has been cleared"))?,
            &node_indices,
            &node_names,
            node_specs.len(),
        )?;
        let second = spec
            .second
            .as_ref()
            .map(|endpoint| {
                endpoint_record(py, endpoint, &node_indices, &node_names, node_specs.len())
            })
            .transpose()?;
        let (source, sink) = match (first, second) {
            ((EndpointRole::Source, source), Some((EndpointRole::Sink, sink)))
            | ((EndpointRole::Sink, sink), Some((EndpointRole::Source, source))) => {
                (Some(source), Some(sink))
            }
            ((EndpointRole::Source, source), None) => (Some(source), None),
            ((EndpointRole::Sink, sink), None) => (None, Some(sink)),
            _ => {
                return Err(PyValueError::new_err(
                    "an internal edge needs one source and one sink",
                ));
            }
        };
        let record = spec.snapshot(py)?;
        match (source, sink) {
            (Some(source), Some(sink)) => builder.add_edge(source, sink, record, spec.orientation),
            (Some(source), None) => {
                builder.add_external_edge(source, record, spec.orientation, Flow::Source)
            }
            (None, Some(sink)) => {
                builder.add_external_edge(sink, record, spec.orientation, Flow::Sink)
            }
            (None, None) => unreachable!("validated edge has an endpoint"),
        }
    }

    Ok(PyGraph::from_state(GraphState {
        graph: builder.build(),
        name,
        global_data: global_data.unwrap_or_default(),
        codec,
        render_config: match render_config {
            Some(config) => {
                crate::typst::validate_render_config(py, &config)?;
                config
            }
            None => crate::typst::default_render_config(py)?,
        },
        revision: 0,
        element_epoch: 0,
    }))
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyFlow>()?;
    module.add_class::<PyOrientation>()?;
    module.add_class::<PyNodeSpec>()?;
    module.add_class::<PyHalfEdgeSpec>()?;
    module.add_class::<PyEdgeSpec>()?;
    module.add_class::<PyGraph>()?;
    algorithms::register(module)?;
    generate::register(module)?;
    module.add_class::<PyNode>()?;
    module.add_class::<PyEdge>()?;
    module.add_class::<PyHalfEdge>()?;
    module.add_function(wrap_pyfunction!(node, module)?)?;
    module.add_function(wrap_pyfunction!(source, module)?)?;
    module.add_function(wrap_pyfunction!(sink, module)?)?;
    module.add_function(wrap_pyfunction!(edge, module)?)?;
    module.add_function(wrap_pyfunction!(build, module)?)?;
    Ok(())
}
