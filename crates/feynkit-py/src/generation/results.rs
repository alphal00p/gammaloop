use super::{
    Arc, Bound, GroupingInput, LoopMomentumBases, Model, NamingInput, NonNegativeInt,
    NumeratorFields, Py, PyAmplitudeOptions, PyAny, PyDiagramGroup, PyDiagramStyle, PyDiagramView,
    PyFeynmanDiagram, PyGenerationReport, PyModule, PyNumeratorOptions, PyParticle,
    PyRenderSettings, PyResult, PyRun, PySelection, PyVertexRule, Python, PythonExpression,
    display, error, execution, pyclass, pymethods,
};
use crate::amplitude::PyAmplitude;
use crate::display::PREVIEW_LIMIT;
use crate::explorer;
use crate::explorer::{MimeFilter, Source};
use crate::graph::PyLoopMomentumBasis;
use crate::staged_scenes;
use feynkit_amplitude::AmplitudeOptions;
use feynkit_generator::{
    BuiltDiagramSet, DiagramSet, ExternalLabel, ExternalNode, GenerationError, Grouping,
    PreparedDiagram, PreparedEdge, PreparedEndpoint, RoutedSet, SignedRoutedDiagram,
};
use feynkit_model::ParticleId;
use linnet::half_edge::generate::SkeletonSnapshot;
use linnet_py::PyGraph;
use pyo3::exceptions::{PyIndexError, PyOverflowError, PyUserWarning};
use pyo3::types::PyModuleMethods;
use pyo3::types::PyTuple;
use pyo3::{IntoPyObject, IntoPyObjectExt, PyErr, PyRef};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};
#[cfg(not(feature = "python-stubs"))]
use pyo3_stub_gen_derive::remove_gen_stub;
use std::ffi::CString;
use symbolica::api::python::ConvertibleToExpression;

/// An external state from a prepared diagram. Obtain records from PreparedDiagram.legs or external edge endpoints.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> generated = request.generate()
/// >>> diagram = generated[0]
/// >>> attachment, leg, edge_index = diagram.legs[0]
/// >>> assert leg.index >= 0 and leg.particle.name
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "PreparedLeg",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PyPreparedLeg {
    inner: ExternalNode,
    model: Arc<Model>,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl PyPreparedLeg {
    /// External-state index retained by the physical process.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert leg.index >= 0
    #[getter]
    fn index(&self) -> usize {
        self.inner.index
    }
    /// External-state role, such as incoming or outgoing.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert leg.state in {"incoming", "outgoing"}
    #[getter]
    fn state(&self) -> &'static str {
        self.inner.state.as_str()
    }
    /// Particle record from the originating interaction model.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert abs(leg.particle.pdg_code) in {11, 22}
    #[getter]
    fn particle(&self) -> PyParticle {
        PyParticle::new(self.inner.particle, self.model.clone())
    }
}

/// A compact edge from PreparedDiagram.edges. Endpoints are vertex indices or PreparedLeg records.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> generated = request.generate()
/// >>> diagram = generated[0]
/// >>> edge = diagram.edges[0]
/// >>> assert abs(edge.particle.pdg_code) in {11, 22}
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "PreparedEdge",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PyPreparedEdge {
    inner: PreparedEdge,
    model: Arc<Model>,
}
impl PyPreparedEdge {
    fn endpoint<'py>(
        &self,
        py: Python<'py>,
        endpoint: PreparedEndpoint,
    ) -> PyResult<Bound<'py, PyAny>> {
        match endpoint {
            PreparedEndpoint::Vertex(index) => index.into_bound_py_any(py),
            PreparedEndpoint::External(inner) => PyPreparedLeg {
                inner,
                model: self.model.clone(),
            }
            .into_bound_py_any(py),
        }
    }
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyPreparedEdge {
    /// The source endpoint: an internal vertex index or an external leg.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> endpoints = [(edge.source, edge.sink) for edge in diagram.edges]
    /// >>> assert len(endpoints) == len(diagram.edges)
    #[getter]
    #[gen_stub(override_return_type(type_repr = "int | PreparedLeg"))]
    fn source<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        self.endpoint(py, self.inner.source)
    }
    /// The sink endpoint: an internal vertex index or an external leg.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> endpoints = [(edge.source, edge.sink) for edge in diagram.edges]
    /// >>> assert len(endpoints) == len(diagram.edges)
    #[getter]
    #[gen_stub(override_return_type(type_repr = "int | PreparedLeg"))]
    fn sink<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        self.endpoint(py, self.inner.sink)
    }
    /// Particle species assigned to this edge.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert abs(edge.particle.pdg_code) in {11, 22}
    #[getter]
    fn particle(&self) -> PyParticle {
        PyParticle::new(self.inner.particle, self.model.clone())
    }
    /// Whether the particle assignment orients the edge.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> directed_particles = [edge.particle.pdg_code for edge in diagram.edges if edge.directed]
    /// >>> assert all(abs(pdg) == 11 for pdg in directed_particles)
    #[getter]
    fn directed(&self) -> bool {
        self.inner.directed
    }
}

/// A shared skeleton snapshot independent of an active search. Obtain it from a prepared diagram or DiagramSet.skeletons.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> generated = request.generate()
/// >>> diagram = generated[0]
/// >>> skeleton = diagram.skeleton
/// >>> assert skeleton.loops == 0
/// >>> identities = {skeleton.id}
/// >>> assert skeleton.id in identities
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Skeleton",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PySkeleton {
    inner: SkeletonSnapshot<ParticleId, ExternalLabel>,
    model: Arc<Model>,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl PySkeleton {
    /// Hashable key uniquely identifying this skeleton topology within its model (distinct from a ``FeynmanDiagram`` ID).
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> identities = {skeleton.id}
    /// >>> assert diagram.skeleton.id in identities
    #[getter]
    fn id(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let form = self.inner.id();
        let words = PyTuple::new(py, form.words())?;
        let nodes = PyTuple::new(py, form.node_keys())?;
        let edges = PyTuple::new(
            py,
            form.edge_keys()
                .iter()
                .map(|field| field.map(|id| id.index())),
        )?;
        let labels = PyTuple::new(
            py,
            form.hedge_keys().iter().map(|label| {
                label.map(|label| match label {
                    ExternalLabel::Exact { state, index } => (state.as_str(), Some(index)),
                    ExternalLabel::WithinState(state) => (state.as_str(), None),
                    ExternalLabel::AcrossStates => ("crossed", None),
                })
            }),
        )?;
        (
            self.model.fingerprint().to_string(),
            words,
            nodes,
            edges,
            labels,
        )
            .into_pyobject(py)
            .map(Bound::unbind)
    }
    /// Loop order of this skeleton.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert skeleton.loops == 0
    #[getter]
    fn loops(&self) -> usize {
        self.inner.view().loops()
    }
    /// Exact skeleton automorphism-group order. Raises OverflowError if the order exceeds 2**128 - 1.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert skeleton.automorphisms >= 1
    #[getter]
    fn automorphisms(&self) -> PyResult<u128> {
        self.inner
            .automorphisms()
            .ok_or_else(|| PyOverflowError::new_err("skeleton automorphism order exceeds u128"))
    }
    /// Build an independent ``Graph`` from this skeleton, with ``Particle`` objects on assigned edges and state/index labels on external legs.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> graph = skeleton.graph
    /// >>> assert graph.n_edges > 0
    #[getter]
    fn graph(&self, py: Python<'_>) -> PyResult<PyGraph> {
        PyGraph::from_hedge_graph(
            py,
            self.inner.graph(),
            |rank| rank.into_bound_py_any(py).map(Bound::unbind),
            |field| {
                field
                    .map(|id| PyParticle::new(id, self.model.clone()))
                    .into_bound_py_any(py)
                    .map(Bound::unbind)
            },
            |label| {
                label
                    .map(|label| match label {
                        ExternalLabel::Exact { state, index } => (state.as_str(), Some(index)),
                        ExternalLabel::WithinState(state) => (state.as_str(), None),
                        ExternalLabel::AcrossStates => ("crossed", None),
                    })
                    .into_bound_py_any(py)
                    .map(Bound::unbind)
            },
        )
    }
    /// Describe the loop and vertex counts.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert "loops=0" in repr(skeleton)
    fn __repr__(&self) -> String {
        format!(
            "Skeleton(loops={}, vertices={})",
            self.inner.view().loops(),
            self.inner.view().n_vertices()
        )
    }
    /// Draw the untyped wireframe of this skeleton without constructing numerators.
    ///
    /// Examples
    /// --------
    /// Using the Skeleton class example:
    ///
    /// >>> svg = skeleton.render().to_svg()
    /// >>> assert svg.startswith("<svg")
    ///
    /// Parameters
    /// ----------
    /// config : RenderSettings or None, optional
    ///     Shared layout and drawing overrides.
    /// style : DiagramStyle or None, optional
    ///     Edge, node, and half-edge index labels; tensor indices appear only on
    ///     the particle legs, and a skeleton has no momenta.
    #[pyo3(signature = (config=None, style=None))]
    fn render(
        &self,
        py: Python<'_>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
    ) -> PyResult<PyDiagramView> {
        let options = PyDiagramStyle::resolve(style, false);
        let mut scene = staged_scenes::skeleton_scene(&self.inner, &self.model, false)
            .map_err(error::diagram)?;
        staged_scenes::add_index_labels(&mut scene, &self.model, &options)
            .map_err(error::diagram)?;
        let view = self.inner.view();
        let aut = self
            .inner
            .automorphisms()
            .map_or_else(|| "> 2¹²⁸".to_owned(), |value| value.to_string());
        let facts = [
            ("Loops", view.loops().to_string()),
            ("Vertices", view.n_vertices().to_string()),
            ("Aut", aut),
        ];
        explorer::object_view(py, scene, config, "Skeleton", "untyped wireframe", &facts)
    }
    /// Display the drawing and its summary in the requested MIME types.
    ///
    /// Examples
    /// --------
    /// Using the Skeleton class example:
    ///
    /// >>> bundle = skeleton._repr_mimebundle_(include=["text/html"])
    /// >>> assert "<svg" in bundle["text/html"]
    ///
    /// Parameters
    /// ----------
    /// include : sequence[str] or None, optional
    ///     MIME types to include; None permits every supported representation.
    /// exclude : sequence[str] or None, optional
    ///     MIME types to omit from the returned bundle.
    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        let filter = MimeFilter { include, exclude };
        if filter.plain_only() {
            return filter.plain_bundle(py);
        }
        self.render(py, None, None)?
            ._repr_mimebundle_(py, filter.include, filter.exclude)
    }
    /// Return Marimo MIME data for the drawing.
    ///
    /// Examples
    /// --------
    /// Using the Skeleton class example in a Marimo notebook:
    ///
    /// >>> mime_type, data = skeleton._mime_()
    fn _mime_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self.render(py, None, None)?._mime_(py)
    }
    /// Render this skeleton summary as an HTML card.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert "Skeleton" in skeleton._repr_html_()
    fn _repr_html_(&self) -> String {
        let view = self.inner.view();
        let aut = self
            .inner
            .automorphisms()
            .map_or_else(|| "> 2^128".to_owned(), |value| value.to_string());
        let rows = [
            ("Loops", view.loops().to_string()),
            ("Vertices", view.n_vertices().to_string()),
            ("Automorphisms", aut),
        ];
        display::record_html("compact topology", "Skeleton", &rows)
    }
}

/// A physically prepared assignment without numerators, names, or canonical diagram IDs. Obtained by indexing or iterating DiagramSet.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> generated = request.generate()
/// >>> diagram = generated[0]
/// >>> assert diagram.loops == 0 and diagram.aut >= 1
/// >>> assert len(diagram.legs) == 4
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "PreparedDiagram",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PyPreparedDiagram {
    set: Arc<DiagramSet>,
    index: usize,
    model: Arc<Model>,
}
impl PyPreparedDiagram {
    pub(crate) fn new(set: Arc<DiagramSet>, index: usize, model: Arc<Model>) -> Self {
        Self { set, index, model }
    }
    fn inner(&self) -> &PreparedDiagram {
        self.set.get(self.index).expect("retained compact index")
    }
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl PyPreparedDiagram {
    /// Loop order of the prepared diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert diagram.loops == 0
    #[getter]
    fn loops(&self) -> usize {
        self.inner().loops()
    }
    /// Automorphism-group order of this field and interaction assignment.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> from fractions import Fraction
    /// >>> assert Fraction(1, diagram.aut) > 0
    #[getter]
    fn aut(&self) -> u128 {
        self.inner().aut()
    }
    /// Assigned model vertex rules, in vertex order.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert len(diagram.rules) == diagram.graph.n_nodes
    #[getter]
    fn rules(&self) -> Vec<PyVertexRule> {
        self.inner()
            .rules()
            .map(|id| PyVertexRule::new(id, self.model.clone()))
            .collect()
    }
    /// Compact edge records, in edge order.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert len(diagram.edges) == diagram.graph.n_edges
    #[getter]
    fn edges(&self) -> Vec<PyPreparedEdge> {
        self.inner()
            .edges()
            .map(|inner| PyPreparedEdge {
                inner,
                model: self.model.clone(),
            })
            .collect()
    }
    /// External legs as ``(edge, leg, vertex)`` tuples in edge order, where ``edge`` is the
    /// edge index, ``leg`` is the external-state record, and ``vertex`` is the attachment vertex index.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert len(diagram.legs) == 4
    /// >>> assert all(0 <= edge < len(diagram.edges) for edge, leg, vertex in diagram.legs)
    #[getter]
    fn legs(&self) -> Vec<(usize, PyPreparedLeg, usize)> {
        self.inner()
            .legs()
            .map(|(edge, inner, vertex)| {
                (
                    edge,
                    PyPreparedLeg {
                        inner,
                        model: self.model.clone(),
                    },
                    vertex,
                )
            })
            .collect()
    }
    /// Coupling powers of the assigned interaction rules.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert diagram.orders["QED"] == 2
    #[getter]
    fn orders(&self) -> std::collections::BTreeMap<String, usize> {
        self.inner().orders().clone()
    }
    /// Skeleton topology for this particle assignment.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert diagram.skeleton.loops == diagram.loops
    #[getter]
    fn skeleton(&self) -> PySkeleton {
        PySkeleton {
            inner: self.inner().skeleton().clone(),
            model: self.model.clone(),
        }
    }
    /// Convert this diagram into an independent ``Graph`` with the model's vertex rules and particles. Modifying the returned graph does not change this set.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> graph = diagram.graph
    /// >>> assert graph.n_edges == len(diagram.edges)
    #[getter]
    fn graph(&self, py: Python<'_>) -> PyResult<PyGraph> {
        PyGraph::from_hedge_graph(
            py,
            &self.inner().to_graph(),
            |&id| {
                PyVertexRule::new(id, self.model.clone())
                    .into_bound_py_any(py)
                    .map(Bound::unbind)
            },
            |&id| {
                PyParticle::new(id, self.model.clone())
                    .into_bound_py_any(py)
                    .map(Bound::unbind)
            },
            |external| {
                external
                    .map(|inner| PyPreparedLeg {
                        inner,
                        model: self.model.clone(),
                    })
                    .into_bound_py_any(py)
                    .map(Bound::unbind)
            },
        )
    }
    /// Describe the loop count and automorphism order.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert "loops=0" in repr(diagram)
    fn __repr__(&self) -> String {
        format!(
            "PreparedDiagram(loops={}, aut={})",
            self.inner().loops(),
            self.inner().aut()
        )
    }
    /// Draw this field assignment with its physical particle lines without constructing numerators.
    ///
    /// Examples
    /// --------
    /// Using the PreparedDiagram class example:
    ///
    /// >>> svg = diagram.render().to_svg()
    /// >>> assert svg.startswith("<svg")
    ///
    /// Parameters
    /// ----------
    /// config : RenderSettings or None, optional
    ///     Shared layout and drawing overrides.
    /// style : DiagramStyle or None, optional
    ///     Particle, edge and node index presentation; momenta are assigned by routing.
    #[pyo3(signature = (config=None, style=None))]
    fn render(
        &self,
        py: Python<'_>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
    ) -> PyResult<PyDiagramView> {
        let options = PyDiagramStyle::resolve(style, false);
        let inner = self.inner();
        let scene = staged_scenes::prepared_diagram_scene(inner, &self.model, &options)
            .map_err(error::diagram)?;
        let orders: Vec<String> = inner
            .orders()
            .iter()
            .map(|(name, power)| format!("{name}={power}"))
            .collect();
        let facts = [
            ("Loops", inner.loops().to_string()),
            ("Aut", inner.aut().to_string()),
            ("Orders", orders.join(", ")),
        ];
        explorer::object_view(
            py,
            scene,
            config,
            "PreparedDiagram",
            "no numerator constructed",
            &facts,
        )
    }
    /// Display the drawing and its summary in the requested MIME types.
    ///
    /// Examples
    /// --------
    /// Using the PreparedDiagram class example:
    ///
    /// >>> bundle = diagram._repr_mimebundle_(include=["text/html"])
    /// >>> assert "<svg" in bundle["text/html"]
    ///
    /// Parameters
    /// ----------
    /// include : sequence[str] or None, optional
    ///     MIME types to include; None permits every supported representation.
    /// exclude : sequence[str] or None, optional
    ///     MIME types to omit from the returned bundle.
    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        let filter = MimeFilter { include, exclude };
        if filter.plain_only() {
            return filter.plain_bundle(py);
        }
        self.render(py, None, None)?
            ._repr_mimebundle_(py, filter.include, filter.exclude)
    }
    /// Return Marimo MIME data for the drawing.
    ///
    /// Examples
    /// --------
    /// Using the PreparedDiagram class example in a Marimo notebook:
    ///
    /// >>> mime_type, data = diagram._mime_()
    fn _mime_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self.render(py, None, None)?._mime_(py)
    }
    /// Render this compact prepared diagram metadata as an HTML card without constructing numerators.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert "PreparedDiagram" in diagram._repr_html_()
    fn _repr_html_(&self) -> String {
        let inner = self.inner();
        let orders = if inner.orders().is_empty() {
            "—".to_owned()
        } else {
            inner
                .orders()
                .iter()
                .map(|(k, v)| format!("{k}={v}"))
                .collect::<Vec<_>>()
                .join(", ")
        };
        let rows = [
            ("Loops", inner.loops().to_string()),
            ("Automorphisms", inner.aut().to_string()),
            ("Orders", display::escape_html(&orders)),
            ("Vertices", inner.rules().len().to_string()),
            ("Edges", inner.edges().len().to_string()),
            ("External legs", inner.legs().count().to_string()),
        ];
        display::record_html("compact diagram (no numerator)", "PreparedDiagram", &rows)
    }
}

/// Compact physical diagrams without numerators, returned by ``generate()`` on a request or by
/// ``Process.generate_diagrams(numerators=False)``. Iteration does not construct Feynman
/// diagrams; ``apply_feynman_rules()`` constructs them with their numerators.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> generated = request.generate()
/// >>> assert generated.report.completed
/// >>> assert all(diagram.loops == 0 for diagram in generated)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "DiagramSet",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PyDiagramSet {
    pub(super) inner: Arc<DiagramSet>,
    pub(super) model: Arc<Model>,
}
impl PyDiagramSet {
    fn source(&self) -> Source {
        Source::Discovered(Arc::clone(&self.inner))
    }
    fn at(&self, index: usize) -> PyPreparedDiagram {
        PyPreparedDiagram {
            set: self.inner.clone(),
            index,
            model: self.model.clone(),
        }
    }
    pub(crate) fn index(index: isize, len: usize) -> PyResult<usize> {
        let index = if index < 0 {
            len.checked_sub(index.unsigned_abs())
        } else {
            Some(index as usize)
        };
        index
            .filter(|&i| i < len)
            .ok_or_else(|| PyIndexError::new_err("diagram index out of range"))
    }
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyDiagramSet {
    /// Number of items in this collection.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert len(generated) > 0
    fn __len__(&self) -> usize {
        self.inner.len()
    }
    /// Return the item at ``index`` (supports negative indexing; raises ``IndexError`` if out of range).
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert generated[0].loops == 0
    ///
    /// Parameters
    /// ----------
    /// index : int
    ///     Sequence index, with Python negative-index semantics.
    fn __getitem__(&self, index: isize) -> PyResult<PyPreparedDiagram> {
        Ok(self.at(Self::index(index, self.inner.len())?))
    }
    /// Iterate over the items in this collection.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert sum(1 for item in generated) == len(generated)
    fn __iter__(&self) -> PyDiagramIterator {
        PyDiagramIterator {
            inner: self.inner.clone(),
            model: self.model.clone(),
            index: 0,
        }
    }
    /// Summary report of the generation run, including diagram counts and completion status.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert generated.report.retained_count == len(generated)
    #[getter]
    fn report(&self) -> PyGenerationReport {
        PyGenerationReport {
            inner: self.inner.report().clone(),
        }
    }
    /// All generated diagram skeletons.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert all(skeleton.loops == 0 for skeleton in generated.skeletons)
    #[getter]
    fn skeletons(&self) -> PySkeletons {
        PySkeletons {
            set: self.inner.clone(),
            model: self.model.clone(),
        }
    }
    /// Finalize signed geometry without evaluating local rules or projectors.
    ///
    /// Examples
    /// --------
    /// Using the setup in the DiagramSet class example:
    ///
    /// >>> routed = generated.route(hep.diagram.NumeratorOptions(name_prefix=hep.diagram.Naming.named()))
    /// >>> assert len(routed) == len(generated)
    /// >>> assert len(generated.route(name_prefix="D")) == len(generated)
    /// >>> assert len(generated.route(name_prefix="D", threads=1)) == len(generated)
    ///
    /// Parameters
    /// ----------
    /// options : NumeratorOptions | None
    ///     Pre-built routing and numerator settings (names and loop-momentum bases apply
    ///     during routing; numerator settings are retained for ``apply_feynman_rules()``).
    ///     Defaults to ``None``. Cannot be combined with ``prefactor``, ``projector``,
    ///     ``name_prefix``, ``filter_zero_color``, or ``loop_momentum_bases``.
    /// prefactor : Expression | None
    ///     Overall factor multiplied into every diagram's numerator (retained for
    ///     ``apply_feynman_rules()``). Defaults to ``None`` (factor of 1). Cannot be
    ///     combined with ``options``.
    /// projector : Expression | None
    ///     Expression replacing the automatically generated external-state wavefunctions in
    ///     every numerator (retained for ``apply_feynman_rules()``); pass ``E("1")`` to omit
    ///     external wavefunctions altogether. Defaults to ``None`` (use physical external
    ///     wavefunctions). Cannot be combined with ``options``.
    /// name_prefix : Naming | str | None
    ///     Naming scheme for the diagrams. Pass a string prefix such as ``"D"`` to name
    ///     them ``D0``, ``D1``, ... (zero-padded to equal width), or a ``Naming`` policy.
    ///     Defaults to ``None`` (leave diagrams unnamed). Cannot be combined with
    ///     ``options``.
    /// filter_zero_color : bool | None
    ///     If ``True``, discard diagrams whose color factor vanishes identically (applied
    ///     during ``apply_feynman_rules()``). Defaults to ``None`` (keep all diagrams).
    ///     Cannot be combined with ``options``.
    /// loop_momentum_bases : sequence[tuple[FeynmanDiagram | str, sequence[int]]] | None
    ///     Explicit loop-momentum bases for selected diagrams, given as
    ///     ``(diagram, edge_indices)`` pairs identifying each diagram (by
    ///     ``FeynmanDiagram``, stable ID string, or name) and the edge indices to use as
    ///     independent loop momenta (one edge per loop). Unlisted diagrams use an
    ///     automatically chosen basis. Defaults to ``None``. Cannot be combined with
    ///     ``options``.
    /// run : Run | None
    ///     Execution settings for routing (worker threads, cancellation, and progress
    ///     reporting). Defaults to ``None``. Cannot be combined with ``threads``.
    /// threads : int | None
    ///     Maximum number of worker threads to use; pass ``1`` to run serially. Defaults to
    ///     ``None`` (uses the default thread pool size, honoring ``RAYON_NUM_THREADS``). Cannot
    ///     be combined with ``run``.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If options is combined with any of the numerator keywords (even
    ///     ``filter_zero_color=False``), or run with threads.
    #[pyo3(signature=(options=None, *, prefactor=None, projector=None, name_prefix=None, filter_zero_color=None, loop_momentum_bases=None, run=None, threads=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python accepts the NumeratorOptions fields as keyword-only arguments"
    )]
    fn route(
        &self,
        py: Python<'_>,
        options: Option<&PyNumeratorOptions>,
        prefactor: Option<PythonExpression>,
        projector: Option<PythonExpression>,
        name_prefix: Option<NamingInput>,
        filter_zero_color: Option<bool>,
        loop_momentum_bases: Option<LoopMomentumBases>,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<PyRoutedSet> {
        let options = PyNumeratorOptions::resolve(
            options,
            NumeratorFields {
                prefactor,
                projector,
                name_prefix,
                filter_zero_color,
                loop_momentum_bases,
            },
        )?;
        let inline_run = PyRun::inline(py, run, threads)?;
        let set = Arc::clone(&self.inner);
        let inner = execution::execute(
            py,
            Arc::clone(&self.model),
            None,
            inline_run.as_ref().or(run),
            Some("Routing diagrams"),
            move |_, run| set.route(&options, &run),
        )?;
        Ok(PyRoutedSet {
            inner: Arc::new(inner),
            model: Arc::clone(&self.model),
        })
    }
    /// Apply the model's Feynman rules to these compact diagrams: construct each Feynman
    /// diagram with its numerator.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> built = generated.apply_feynman_rules(hep.diagram.NumeratorOptions(name_prefix="sample"))
    /// >>> assert len(built) == len(generated)
    /// >>> short = generated.apply_feynman_rules(name_prefix="sample")
    /// >>> assert [d.name for d in short] == [d.name for d in built]
    /// >>> assert len(generated.apply_feynman_rules(name_prefix="sample", threads=1)) == len(built)
    ///
    /// Parameters
    /// ----------
    /// options : NumeratorOptions | None
    ///     Pre-built numerator, naming, color-filtering, and loop-momentum-basis settings.
    ///     Defaults to ``None``. Cannot be combined with ``prefactor``, ``projector``,
    ///     ``name_prefix``, ``filter_zero_color``, or ``loop_momentum_bases``.
    /// prefactor : Expression | None
    ///     Overall factor multiplied into every diagram's numerator (for example, a coupling
    ///     or normalization convention). Defaults to ``None`` (factor of 1). Cannot be
    ///     combined with ``options``.
    /// projector : Expression | None
    ///     Expression replacing the automatically generated external-state wavefunctions
    ///     (spinors and polarization vectors) in every numerator; pass ``E("1")`` to omit
    ///     external wavefunctions altogether. Defaults to ``None`` (use physical external
    ///     wavefunctions). Cannot be combined with ``options``.
    /// name_prefix : Naming | str | None
    ///     Naming scheme for the diagrams. Pass a string prefix such as ``"D"`` to name
    ///     them ``D0``, ``D1``, ... (zero-padded to equal width), or a ``Naming`` policy.
    ///     Defaults to ``None`` (leave diagrams unnamed). Cannot be combined with
    ///     ``options``.
    /// filter_zero_color : bool | None
    ///     If ``True``, discard diagrams whose color factor vanishes identically (such as a
    ///     single gluon attached to a closed quark loop). Defaults to ``None`` (keep all
    ///     diagrams). Cannot be combined with ``options``.
    /// loop_momentum_bases : sequence[tuple[FeynmanDiagram | str, sequence[int]]] | None
    ///     Explicit loop-momentum bases for selected diagrams, given as
    ///     ``(diagram, edge_indices)`` pairs identifying each diagram (by
    ///     ``FeynmanDiagram``, stable ID string, or name) and the edge indices to use as
    ///     independent loop momenta (one edge per loop). Unlisted diagrams use an
    ///     automatically chosen basis. Defaults to ``None``. Cannot be combined with
    ///     ``options``.
    /// run : Run | None
    ///     Execution settings for construction (worker threads, cancellation, and progress
    ///     reporting). Defaults to ``None``. Cannot be combined with ``threads``.
    /// threads : int | None
    ///     Maximum number of worker threads to use; pass ``1`` to run serially. Defaults to
    ///     ``None`` (uses the default thread pool size, honoring ``RAYON_NUM_THREADS``). Cannot
    ///     be combined with ``run``.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If options is combined with any of the numerator keywords (even
    ///     ``filter_zero_color=False``), or run with threads.
    #[pyo3(signature=(options=None, *, prefactor=None, projector=None, name_prefix=None, filter_zero_color=None, loop_momentum_bases=None, run=None, threads=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python accepts the NumeratorOptions fields as keyword-only arguments"
    )]
    fn apply_feynman_rules(
        &self,
        py: Python<'_>,
        options: Option<&PyNumeratorOptions>,
        prefactor: Option<PythonExpression>,
        projector: Option<PythonExpression>,
        name_prefix: Option<NamingInput>,
        filter_zero_color: Option<bool>,
        loop_momentum_bases: Option<LoopMomentumBases>,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<PyFeynmanDiagramSet> {
        let options = PyNumeratorOptions::resolve(
            options,
            NumeratorFields {
                prefactor,
                projector,
                name_prefix,
                filter_zero_color,
                loop_momentum_bases,
            },
        )?;
        let inline_run = PyRun::inline(py, run, threads)?;
        let set = self.inner.clone();
        let inner = execution::execute(
            py,
            self.model.clone(),
            None,
            inline_run.as_ref().or(run),
            Some("Applying Feynman rules"),
            move |_, run| set.build(&options, &run),
        )?;
        Ok(PyFeynmanDiagramSet {
            inner: Arc::new(inner),
            model: self.model.clone(),
        })
    }
    /// Render a notebook gallery of the first prepared diagrams without constructing numerators.
    ///
    /// Examples
    /// --------
    /// Using the DiagramSet class example:
    ///
    /// >>> html = generated.render(max_diagrams=2).to_html()
    /// >>> assert "<svg" in html
    ///
    /// Parameters
    /// ----------
    /// config : RenderSettings or None, optional
    ///     Shared layout and drawing overrides.
    /// style : DiagramStyle or None, optional
    ///     Particle, edge and node index presentation; momenta are assigned by routing.
    /// max_diagrams : int or None, optional
    ///     Maximum number of preview diagrams; None includes the full collection.
    #[pyo3(signature = (config=None, style=None, max_diagrams=Some(6)),
        text_signature = "($self, config=None, style=None, max_diagrams=6)")]
    fn render(
        &self,
        py: Python<'_>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        max_diagrams: Option<usize>,
    ) -> PyResult<PyDiagramView> {
        explorer::prepared_gallery(
            py,
            &self.inner,
            &self.model,
            config,
            style,
            max_diagrams.unwrap_or(self.inner.len()),
        )
    }
    /// Display a static summary and, with anywidget, a live browser of every diagram.
    ///
    /// Examples
    /// --------
    /// Using the DiagramSet class example:
    ///
    /// >>> bundle = generated._repr_mimebundle_(include=["text/plain", "text/html"])
    /// >>> assert "DiagramSet" in bundle["text/html"]
    ///
    /// Parameters
    /// ----------
    /// include : sequence[str] or None, optional
    ///     MIME types to include; None permits every supported representation.
    /// exclude : sequence[str] or None, optional
    ///     MIME types to omit from the returned bundle.
    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        explorer::summary_mimebundle(
            py,
            self.source(),
            Arc::clone(&self.model),
            &self.__repr__(),
            &MimeFilter { include, exclude },
        )
    }
    /// Return an interactive notebook explorer widget whose ``.value`` tracks the selected diagram.
    ///
    /// In Marimo notebooks this returns a reactive ``UIElement`` directly (no ``anywidget``
    /// installation required); in Jupyter it returns an ``AnyWidget`` with synced selection state.
    ///
    /// Examples
    /// --------
    /// Using the DiagramSet class example:
    ///
    /// >>> widget = generated.widget(selected=0)  # Requires marimo or anywidget.
    ///
    /// Parameters
    /// ----------
    /// selected : int or None, optional
    ///     Initial diagram index (supports negative Python indices); None opens the default view.
    #[pyo3(signature = (*, selected=None))]
    #[gen_stub(override_return_type(type_repr = "_DiagramExplorer[PreparedDiagram]"))]
    fn widget(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "typing.Optional[builtins.int]"))] selected: Option<
            &Bound<'_, PyAny>,
        >,
    ) -> PyResult<Py<PyAny>> {
        explorer::interactive_widget(py, self.source(), Arc::clone(&self.model), selected)
    }
    /// Return Marimo MIME data for the live browser, or the static summary without anywidget.
    ///
    /// Examples
    /// --------
    /// Using the DiagramSet class example:
    ///
    /// >>> mime_type, data = generated._mime_()
    /// >>> assert mime_type and data
    fn _mime_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        explorer::summary_mime(py, self.source(), Arc::clone(&self.model))
    }
    /// Render topologies with their dressing counts and sample diagrams without constructing numerators.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> html = generated._repr_html_()
    /// >>> assert "retained diagrams" in html
    fn _repr_html_(&self) -> String {
        explorer::summary_html(self.source(), Arc::clone(&self.model))
    }
    /// Describe the compact result count and completion state.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert "completed=true" in repr(generated)
    fn __repr__(&self) -> String {
        format!(
            "DiagramSet(diagrams={}, completed={})",
            self.inner.len(),
            self.inner.report().completed
        )
    }
}
/// Iterator over the compact diagrams in a ``DiagramSet``.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> generated = request.generate()
/// >>> iterator = iter(generated)
/// >>> assert next(iterator).loops == 0
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "DiagramIterator",
    module = "symbolica.community.hepkit.diagram"
)]
pub struct PyDiagramIterator {
    inner: Arc<DiagramSet>,
    model: Arc<Model>,
    index: usize,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyDiagramIterator {
    /// Return this iterator without resetting its position.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert iter(iterator) is iterator
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }
    /// Return the next item, or raise ``StopIteration`` when finished.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> iterator = iter(generated)
    /// >>> assert next(iterator).loops == 0
    #[gen_stub(override_return_type(type_repr = "PreparedDiagram"))]
    fn __next__(&mut self) -> Option<PyPreparedDiagram> {
        if self.index >= self.inner.len() {
            return None;
        }
        let result = PyPreparedDiagram {
            set: self.inner.clone(),
            index: self.index,
            model: self.model.clone(),
        };
        self.index += 1;
        Some(result)
    }
}
/// A shared sequence of skeleton snapshots obtained from DiagramSet.skeletons.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> generated = request.generate()
/// >>> skeletons = generated.skeletons
/// >>> assert len(skeletons) > 0
/// >>> assert all(skeleton.loops == 0 for skeleton in skeletons)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Skeletons",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PySkeletons {
    set: Arc<DiagramSet>,
    model: Arc<Model>,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl PySkeletons {
    /// Number of items in this collection.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert len(skeletons) > 0
    fn __len__(&self) -> usize {
        self.set.skeletons().len()
    }
    /// Return the item at ``index`` (supports negative indexing; raises ``IndexError`` if out of range).
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert skeletons[0].loops == 0
    ///
    /// Parameters
    /// ----------
    /// index : int
    ///     Sequence index, with Python negative-index semantics.
    fn __getitem__(&self, index: isize) -> PyResult<PySkeleton> {
        let i = PyDiagramSet::index(index, self.set.skeletons().len())?;
        Ok(PySkeleton {
            inner: self.set.skeletons()[i].clone(),
            model: self.model.clone(),
        })
    }
    /// Iterate over the items in this collection.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert sum(1 for item in skeletons) == len(skeletons)
    fn __iter__(&self) -> PySkeletonIterator {
        PySkeletonIterator {
            set: self.set.clone(),
            model: self.model.clone(),
            index: 0,
        }
    }
}
/// Iterator over the skeletons in a ``SkeletonSet``.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> generated = request.generate()
/// >>> skeletons = generated.skeletons
/// >>> iterator = iter(skeletons)
/// >>> assert next(iterator).loops == 0
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "SkeletonIterator",
    module = "symbolica.community.hepkit.diagram"
)]
pub struct PySkeletonIterator {
    set: Arc<DiagramSet>,
    model: Arc<Model>,
    index: usize,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PySkeletonIterator {
    /// Return this iterator without resetting its position.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert iter(iterator) is iterator
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }
    /// Return the next item, or raise ``StopIteration`` when finished.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> iterator = iter(skeletons)
    /// >>> assert next(iterator).loops == 0
    #[gen_stub(override_return_type(type_repr = "Skeleton"))]
    fn __next__(&mut self) -> Option<PySkeleton> {
        let inner = self.set.skeletons().get(self.index)?.clone();
        self.index += 1;
        Some(PySkeleton {
            inner,
            model: self.model.clone(),
        })
    }
}

/// Generated Feynman diagrams with their numerators, ready to use or sum into an amplitude.
///
/// Returned by ``Process.generate_diagrams()``, ``Process.cross_section()`` and
/// ``generate_diagrams()`` on a request, or by ``DiagramSet.apply_feynman_rules()`` and
/// ``RoutedSet.apply_feynman_rules()`` after the optional staged steps. Index or iterate it for
/// ``FeynmanDiagram`` objects, call ``to_amplitude()`` for their coherent sum, or ``group()`` to
/// merge diagrams with equal numerators. The set remembers its generation report and which
/// squared coupling orders may interfere.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> process = model.process([11, -11], [22, 22])
/// >>> built = process.generate_diagrams(loops=0, name_prefix="D")
/// >>> generated = process.generate_diagrams(loops=0, numerators=False)
/// >>> assert len(built) == len(generated.apply_feynman_rules())
/// >>> built.validate_groups()
/// >>> amplitude = built.to_amplitude()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "FeynmanDiagramSet",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PyFeynmanDiagramSet {
    pub(super) inner: Arc<BuiltDiagramSet>,
    pub(super) model: Arc<Model>,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyFeynmanDiagramSet {
    /// Number of items in this collection.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert len(built) > 0
    fn __len__(&self) -> usize {
        self.inner.len()
    }
    /// Return the item at ``index`` (supports negative indexing; raises ``IndexError`` if out of range).
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> first = built[0]
    /// >>> last = built[-1]
    /// >>> assert len(built) > 0
    ///
    /// Parameters
    /// ----------
    /// index : int
    ///     Sequence index, with Python negative-index semantics.
    fn __getitem__(&self, index: isize) -> PyResult<PyFeynmanDiagram> {
        let i = PyDiagramSet::index(index, self.inner.len())?;
        Ok(self.inner.diagrams()[i].clone().into())
    }
    /// Iterate over the items in this collection.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert sum(1 for item in built) == len(built)
    fn __iter__(&self) -> PyFeynmanDiagramIterator {
        PyFeynmanDiagramIterator {
            inner: self.inner.clone(),
            index: 0,
        }
    }
    /// All constructed diagrams in this set.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert len(built.diagrams) == len(built)
    #[getter]
    fn diagrams(&self) -> PyFeynmanDiagramSet {
        Self {
            inner: self.inner.clone(),
            model: self.model.clone(),
        }
    }
    /// Numerator-equivalence groups and their member weights.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> grouped = built.group(hep.diagram.Grouping("identical"))
    /// >>> grouped.validate_groups()
    /// >>> groups = grouped.groups
    #[getter]
    fn groups(&self) -> Vec<PyDiagramGroup> {
        self.inner
            .groups()
            .iter()
            .cloned()
            .map(|inner| PyDiagramGroup { inner })
            .collect()
    }
    /// Owned report from construction, selection, or grouping.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert built.report.completed
    #[getter]
    fn report(&self) -> PyGenerationReport {
        PyGenerationReport {
            inner: self.inner.report().clone(),
        }
    }
    /// Return the subset selected by IDs, names, vetoes, and forced cuts.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> empty = built.select(hep.diagram.Selection(select=[]))
    /// >>> assert len(empty) == 0
    /// >>> assert len(built.select(hep.diagram.Selection(), threads=1)) == len(built)
    ///
    /// Parameters
    /// ----------
    /// selection : Selection
    ///     Selection policy; explicit empty inclusion retains no diagrams.
    /// run : Run | None
    ///     Execution settings for the selection as one ``Run(...)`` object: worker threads,
    ///     cancellation and progress display. None, the default, uses ``Run()``, or a ``Run``
    ///     with the given thread limit when threads is passed. Cannot be combined with threads.
    /// threads : int | None
    ///     Maximum number of worker threads, a positive integer; ``1`` runs serially. None, the
    ///     default, uses one worker per available CPU core. Cannot be combined with run.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If run and threads are both given.
    #[pyo3(signature=(selection, *, run=None, threads=None))]
    fn select(
        &self,
        py: Python<'_>,
        selection: &PySelection,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<Self> {
        let inline_run = PyRun::inline(py, run, threads)?;
        let set = self.inner.clone();
        let selection = selection.inner.clone();
        execution::execute(
            py,
            self.model.clone(),
            None,
            inline_run.as_ref().or(run),
            Some("Selecting diagrams"),
            move |_, run| set.select(&selection, &run),
        )
        .map(|inner| Self {
            inner: Arc::new(inner),
            model: self.model.clone(),
        })
    }
    /// Return numerator-equivalence groups under the requested comparison relation.
    ///
    /// Scalar rescaling with one numerical sample is refused; identical and sign grouping
    /// with one sample issue a ``UserWarning``.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> grouped = built.group("identical")
    /// >>> grouped.validate_groups()
    /// >>> assert len(built.group(hep.diagram.Grouping("identical"), threads=1)) == len(grouped)
    /// >>> built.group("up_to_sign").validate_groups()
    ///
    /// Parameters
    /// ----------
    /// grouping : Grouping | 'none' | 'identical' | 'up_to_sign' | 'up_to_scalar'
    ///     Numerator equivalence relation and comparison settings; a mode string means
    ///     ``Grouping(mode)`` with the default comparison settings.
    /// run : Run | None
    ///     Execution settings for the grouping as one ``Run(...)`` object: worker threads,
    ///     cancellation and progress display. None, the default, uses ``Run()``, or a ``Run``
    ///     with the given thread limit when threads is passed. Cannot be combined with threads.
    /// threads : int | None
    ///     Maximum number of worker threads, a positive integer; ``1`` runs serially. None, the
    ///     default, uses one worker per available CPU core. Cannot be combined with run.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If grouping is neither a Grouping nor a string, or run and threads are both given.
    /// ValueError
    ///     If grouping is a string other than the four grouping modes.
    #[pyo3(signature=(grouping, *, run=None, threads=None))]
    fn group(
        &self,
        py: Python<'_>,
        grouping: GroupingInput,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<Self> {
        let inline_run = PyRun::inline(py, run, threads)?;
        let set = self.inner.clone();
        let grouping = Grouping::from(grouping);
        if let Some(warning) = grouping.single_sample_warning() {
            let warning = CString::new(warning).expect("the grouping warning has no interior NUL");
            PyErr::warn(py, &py.get_type::<PyUserWarning>(), &warning, 1)?;
        }
        execution::execute(
            py,
            self.model.clone(),
            None,
            inline_run.as_ref().or(run),
            Some("Grouping diagrams"),
            move |_, run| Arc::unwrap_or_clone(set).group(&grouping, &run),
        )
        .map(|inner| Self {
            inner: Arc::new(inner),
            model: self.model.clone(),
        })
    }
    /// Check that the group masters, members and weights are consistent; raise on inconsistency.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> grouped = built.group(hep.diagram.Grouping("up_to_sign"))
    /// >>> grouped.validate_groups()
    fn validate_groups(&self) -> PyResult<()> {
        self.inner.validate_groups().map_err(error::generation)
    }
    /// Sum these diagrams coherently into an ``Amplitude``, preserving the resolved allowed
    /// interference pairs. The set itself is unchanged.
    ///
    /// Completion, model consistency, external-state compatibility, and the first
    /// diagram's operator are checked immediately; remaining diagrams' symbolic
    /// terms are constructed lazily when indexed, rendered, or summed via
    /// ``terms``, ``expression``, or ``squared``.
    ///
    /// A ``UserWarning`` shows up to five of the counterterm rules that the request left out,
    /// and the number of the others; ``GenerationReport.omitted_counterterms`` lists them all.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> amplitude = built.to_amplitude(dimension=4)
    /// >>> same = built.to_amplitude(hep.amplitude.AmplitudeOptions(dimension=4))
    /// >>> squared = amplitude.squared()
    ///
    /// Parameters
    /// ----------
    /// options : AmplitudeOptions | None
    ///     Pre-built spacetime dimension and reality assumptions. Defaults to ``None``.
    ///     Cannot be combined with ``dimension`` or ``real``.
    /// dimension : Expression | int | None
    ///     Spacetime dimension for Lorentz indices: a non-negative integer such as ``4``, a
    ///     symbol such as ``D`` for dimensional regularization, or an expression such as
    ///     ``4 - 2*ep``. Defaults to ``None`` (uses ``4``). Cannot be combined with
    ///     ``options``.
    /// real : sequence[Expression] | None
    ///     Additional expressions (such as masses or couplings) treated as real under
    ///     complex conjugation, for example in ``Amplitude.squared()``. Physical momenta
    ///     and parameters declared real in the model are always real. Defaults to ``None``.
    ///     Cannot be combined with ``options``.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If options is combined with dimension or real.
    #[pyo3(signature=(options=None, *, dimension=None, real=None))]
    fn to_amplitude(
        &self,
        py: Python<'_>,
        options: Option<&PyAmplitudeOptions>,
        dimension: Option<ConvertibleToExpression>,
        real: Option<Vec<PythonExpression>>,
    ) -> PyResult<PyAmplitude> {
        let options = PyAmplitudeOptions::resolve(options, dimension, real)?;
        amplitude_of(py, Arc::clone(&self.inner), options)
    }
    /// Describe diagram count, group count, and completion state.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert "FeynmanDiagramSet" in repr(built)
    fn __repr__(&self) -> String {
        format!(
            "FeynmanDiagramSet(diagrams={}, groups={}, completed={})",
            self.inner.len(),
            self.inner.groups().len(),
            self.inner.report().completed
        )
    }
    /// Render a notebook preview of the constructed diagram collection.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> view = built.render()
    /// >>> assert view is not None
    ///
    /// Parameters
    /// ----------
    /// config : RenderSettings or None, optional
    ///     Shared layout and drawing overrides.
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation.
    /// max_diagrams : int or None, optional
    ///     Maximum number of preview diagrams; None includes the full collection.
    #[pyo3(signature = (*, config=None, style=None, max_diagrams=Some(6)),
        text_signature = "($self, *, config=None, style=None, max_diagrams=6)")]
    fn render(
        &self,
        py: Python<'_>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        max_diagrams: Option<usize>,
    ) -> PyResult<PyDiagramView> {
        let subtitle = format!(
            "Generation result · {} diagrams · {} groups · {}",
            self.inner.len(),
            self.inner.groups().len(),
            if self.inner.report().completed {
                "complete"
            } else {
                "incomplete"
            }
        );
        display::collection_view(
            py,
            "Feynman diagrams",
            &subtitle,
            self.inner
                .diagrams()
                .iter()
                .cloned()
                .map(PyFeynmanDiagram::from),
            None,
            config,
            style,
            max_diagrams.unwrap_or(self.inner.len()),
        )
    }

    /// Display the constructed collection as a notebook preview.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> bundle = built._repr_mimebundle_(include=["text/plain"])
    /// >>> assert bundle["text/plain"]
    ///
    /// Parameters
    /// ----------
    /// include : sequence[str] or None, optional
    ///     MIME types to include; None permits every supported representation.
    /// exclude : sequence[str] or None, optional
    ///     MIME types to omit from the returned bundle.
    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        let filter = MimeFilter { include, exclude };
        // Text alone needs no drawing or explorer index.
        if filter.plain_only() {
            return filter.plain_bundle(py);
        }
        explorer::preview_mimebundle(
            py,
            Source::Built(Arc::clone(&self.inner)),
            Arc::clone(&self.model),
            || self.render(py, None, None, Some(PREVIEW_LIMIT)),
            filter,
        )
    }

    /// Return an interactive notebook explorer widget whose ``.value`` tracks the selected diagram.
    ///
    /// In Marimo notebooks this returns a reactive ``UIElement`` directly (no ``anywidget``
    /// installation required); in Jupyter it returns an ``AnyWidget`` with synced selection state.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> explorer = built.widget(selected=0)  # Requires marimo or anywidget.
    ///
    /// Parameters
    /// ----------
    /// selected : int or None, optional
    ///     Initial diagram index (supports negative Python indices); None opens the default view.
    #[pyo3(signature = (*, selected=None))]
    #[gen_stub(override_return_type(type_repr = "_DiagramExplorer[FeynmanDiagram]"))]
    fn widget(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "typing.Optional[builtins.int]"))] selected: Option<
            &Bound<'_, PyAny>,
        >,
    ) -> PyResult<Py<PyAny>> {
        explorer::interactive_widget(
            py,
            Source::Built(Arc::clone(&self.inner)),
            Arc::clone(&self.model),
            selected,
        )
    }

    /// Return Marimo MIME data with static output and an optional live diagram gallery widget.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> mime_type, _ = built._mime_()
    /// >>> assert mime_type
    fn _mime_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let source = Source::Built(Arc::clone(&self.inner));
        match explorer::live_mime(py, source, Arc::clone(&self.model))? {
            Some(live) => Ok(live),
            None => self.render(py, None, None, Some(PREVIEW_LIMIT))?._mime_(py),
        }
    }
}
/// Sum `set` coherently into an amplitude, cloning it only while other references remain. The
/// amplitude has no generation report, so a warning shows the counterterm rules left out.
pub(super) fn amplitude_of(
    py: Python<'_>,
    set: Arc<BuiltDiagramSet>,
    options: AmplitudeOptions,
) -> PyResult<PyAmplitude> {
    if let Some(omitted) = &set.report().omitted_counterterms {
        let warning = CString::new(omitted.to_string())?;
        PyErr::warn(py, &py.get_type::<PyUserWarning>(), &warning, 1)?;
    }
    py.detach(move || Arc::unwrap_or_clone(set).into_amplitude(options))
        .map(|inner| PyAmplitude { inner })
        .map_err(|err| match err {
            GenerationError::Amplitude(err) => error::amplitude(*err),
            err => error::generation(err),
        })
}

/// Iterator over the Feynman diagrams in a ``FeynmanDiagramSet``.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> built = model.process([11, -11], [22, 22]).generate_diagrams(loops=0)
/// >>> iterator = iter(built)
/// >>> first = next(iterator)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "FeynmanDiagramIterator",
    module = "symbolica.community.hepkit.diagram"
)]
pub struct PyFeynmanDiagramIterator {
    inner: Arc<BuiltDiagramSet>,
    index: usize,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyFeynmanDiagramIterator {
    /// Return this iterator without resetting its position.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert iter(iterator) is iterator
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }
    /// Return the next item, or raise ``StopIteration`` when finished.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> iterator = iter(built)
    /// >>> first = next(iterator)
    #[gen_stub(override_return_type(type_repr = "FeynmanDiagram"))]
    fn __next__(&mut self) -> Option<PyFeynmanDiagram> {
        let result = self.inner.diagrams().get(self.index)?.clone().into();
        self.index += 1;
        Some(result)
    }
}

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyPreparedLeg>()?;
    module.add_class::<PyPreparedEdge>()?;
    module.add_class::<PyPreparedDiagram>()?;
    module.add_class::<PySkeleton>()?;
    module.add_class::<PyDiagramSet>()?;
    module.add_class::<PyDiagramIterator>()?;
    module.add_class::<PySkeletons>()?;
    module.add_class::<PySkeletonIterator>()?;
    module.add_class::<PyRoutedSet>()?;
    module.add_class::<PySignedRoutedDiagram>()?;
    module.add_class::<PyFeynmanDiagramSet>()?;
    module.add_class::<PyFeynmanDiagramIterator>()?;
    Ok(())
}

/// Signed geometry before local Feynman rules and projectors. Obtain it from DiagramSet.route().
///
/// Examples
/// --------
/// Using the setup in the ``DiagramSet`` class example:
///
/// >>> routed = generated.route(name_prefix="D")
/// >>> selected = routed.select(hep.diagram.Selection(select=[routed[0].id]))
/// >>> built = selected.apply_feynman_rules()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "RoutedSet",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PyRoutedSet {
    inner: Arc<RoutedSet>,
    model: Arc<Model>,
}

impl PyRoutedSet {
    fn source(&self) -> Source {
        Source::Routed(Arc::clone(&self.inner))
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyRoutedSet {
    /// Number of finalized geometries; see the class example.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert len(routed) > 0
    fn __len__(&self) -> usize {
        self.inner.len()
    }
    /// Index a finalized geometry; negative indices count from the end.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> first = routed[0]
    ///
    /// Parameters
    /// ----------
    /// index : int
    ///     Retained position, allowing Python negative indices.
    fn __getitem__(&self, index: isize) -> PyResult<PySignedRoutedDiagram> {
        let index = PyDiagramSet::index(index, self.inner.len())?;
        Ok(PySignedRoutedDiagram {
            set: Arc::clone(&self.inner),
            index,
            model: Arc::clone(&self.model),
        })
    }
    /// Completion and retained count; see DiagramSet.route().
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert routed.report.completed
    #[getter]
    fn report(&self) -> PyGenerationReport {
        PyGenerationReport {
            inner: self.inner.report().clone(),
        }
    }
    /// Select IDs, names, pins or cuts before numerator construction; see the class example.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> selected = routed.select(hep.diagram.Selection(select=[routed[0].id]))
    /// >>> assert len(routed.select(hep.diagram.Selection(), threads=1)) == len(routed)
    ///
    /// Parameters
    /// ----------
    /// selection : Selection
    ///     Stable IDs, names, pins, vetoes and cuts to retain.
    /// run : Run | None
    ///     Execution settings for the selection as one ``Run(...)`` object: worker threads,
    ///     cancellation and progress display. None, the default, uses ``Run()``, or a ``Run``
    ///     with the given thread limit when threads is passed. Cannot be combined with threads.
    /// threads : int | None
    ///     Maximum number of worker threads, a positive integer; ``1`` runs serially. None, the
    ///     default, uses one worker per available CPU core. Cannot be combined with run.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If run and threads are both given.
    #[pyo3(signature=(selection, *, run=None, threads=None))]
    fn select(
        &self,
        py: Python<'_>,
        selection: &PySelection,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<Self> {
        let inline_run = PyRun::inline(py, run, threads)?;
        let set = Arc::clone(&self.inner);
        let selection = selection.inner.clone();
        let inner = execution::execute(
            py,
            Arc::clone(&self.model),
            None,
            inline_run.as_ref().or(run),
            Some("Selecting routed diagrams"),
            move |_, run| set.select(&selection, &run),
        )?;
        Ok(Self {
            inner: Arc::new(inner),
            model: Arc::clone(&self.model),
        })
    }
    /// Apply the model's Feynman rules to each routed diagram to compute its numerator,
    /// using the settings passed to ``route()``. The routed set remains
    /// reusable; the construction consumes an independent copy.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> built = routed.apply_feynman_rules()
    /// >>> assert len(routed.apply_feynman_rules(threads=1)) == len(built)
    ///
    /// Parameters
    /// ----------
    /// run : Run | None
    ///     Execution settings for the numerator construction as one ``Run(...)`` object: worker threads,
    ///     cancellation and progress display. None, the default, uses ``Run()``, or a ``Run``
    ///     with the given thread limit when threads is passed. Cannot be combined with threads.
    /// threads : int | None
    ///     Maximum number of worker threads, a positive integer; ``1`` runs serially. None, the
    ///     default, uses one worker per available CPU core. Cannot be combined with run.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If run and threads are both given.
    #[pyo3(signature=(*, run=None, threads=None))]
    fn apply_feynman_rules(
        &self,
        py: Python<'_>,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<PyFeynmanDiagramSet> {
        let inline_run = PyRun::inline(py, run, threads)?;
        let set = Arc::clone(&self.inner);
        let inner = execution::execute(
            py,
            Arc::clone(&self.model),
            None,
            inline_run.as_ref().or(run),
            Some("Applying Feynman rules"),
            move |_, run| set.numerators_ref(&run),
        )?;
        Ok(PyFeynmanDiagramSet {
            inner: Arc::new(inner),
            model: Arc::clone(&self.model),
        })
    }
    /// Describe the routed diagram count and completion state.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert "RoutedSet(" in repr(routed)
    fn __repr__(&self) -> String {
        format!(
            "RoutedSet(diagrams={}, completed={})",
            self.inner.len(),
            self.inner.report().completed
        )
    }
    /// Render a notebook gallery of the first signed geometries without constructing numerators.
    ///
    /// Examples
    /// --------
    /// Using the RoutedSet class example:
    ///
    /// >>> html = routed.render(max_diagrams=2).to_html()
    /// >>> assert "<svg" in html
    ///
    /// Parameters
    /// ----------
    /// config : RenderSettings or None, optional
    ///     Shared layout and drawing overrides.
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation; momenta are shown by default.
    /// max_diagrams : int or None, optional
    ///     Maximum number of preview diagrams; None includes the full collection.
    #[pyo3(signature = (config=None, style=None, max_diagrams=Some(6)),
        text_signature = "($self, config=None, style=None, max_diagrams=6)")]
    fn render(
        &self,
        py: Python<'_>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        max_diagrams: Option<usize>,
    ) -> PyResult<PyDiagramView> {
        explorer::routed_gallery(
            py,
            &self.inner,
            &self.model,
            config,
            style,
            max_diagrams.unwrap_or(self.inner.len()),
        )
    }
    /// Display a static summary and, with anywidget, a live browser of every diagram.
    ///
    /// Examples
    /// --------
    /// Using the RoutedSet class example:
    ///
    /// >>> bundle = routed._repr_mimebundle_(include=["text/plain", "text/html"])
    /// >>> assert "RoutedSet" in bundle["text/html"]
    ///
    /// Parameters
    /// ----------
    /// include : sequence[str] or None, optional
    ///     MIME types to include; None permits every supported representation.
    /// exclude : sequence[str] or None, optional
    ///     MIME types to omit from the returned bundle.
    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        explorer::summary_mimebundle(
            py,
            self.source(),
            Arc::clone(&self.model),
            &self.__repr__(),
            &MimeFilter { include, exclude },
        )
    }
    /// Return an interactive notebook explorer widget whose ``.value`` tracks the selected diagram.
    ///
    /// In Marimo notebooks this returns a reactive ``UIElement`` directly (no ``anywidget``
    /// installation required); in Jupyter it returns an ``AnyWidget`` with synced selection state.
    ///
    /// Examples
    /// --------
    /// Using the RoutedSet class example:
    ///
    /// >>> explorer = routed.widget(selected=0)  # Requires marimo or anywidget.
    ///
    /// Parameters
    /// ----------
    /// selected : int or None, optional
    ///     Initial diagram index (supports negative Python indices); None opens the default view.
    #[pyo3(signature = (*, selected=None))]
    #[gen_stub(override_return_type(type_repr = "_DiagramExplorer[SignedRoutedDiagram]"))]
    fn widget(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "typing.Optional[builtins.int]"))] selected: Option<
            &Bound<'_, PyAny>,
        >,
    ) -> PyResult<Py<PyAny>> {
        explorer::interactive_widget(py, self.source(), Arc::clone(&self.model), selected)
    }
    /// Return Marimo MIME data for the live browser, or the static summary without anywidget.
    ///
    /// Examples
    /// --------
    /// Using the RoutedSet class example:
    ///
    /// >>> mime_type, data = routed._mime_()
    /// >>> assert mime_type and data
    fn _mime_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        explorer::summary_mime(py, self.source(), Arc::clone(&self.model))
    }
    /// Render topologies with their dressing counts and signed sample diagrams without constructing numerators.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert "RoutedSet" in routed._repr_html_()
    fn _repr_html_(&self) -> String {
        explorer::summary_html(self.source(), Arc::clone(&self.model))
    }
}

/// A finalized signed geometry from a RoutedSet. It has no numerator or projector API.
///
/// Examples
/// --------
/// Using the setup in the ``DiagramSet`` class example:
///
/// >>> routed = generated.route(name_prefix="D")
/// >>> first = routed[0]
/// >>> assert first.sign in (-1, 1)
/// >>> assert len(first.id) == 32
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "SignedRoutedDiagram",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PySignedRoutedDiagram {
    set: Arc<RoutedSet>,
    index: usize,
    model: Arc<Model>,
}
impl PySignedRoutedDiagram {
    pub(crate) fn new(set: Arc<RoutedSet>, index: usize, model: Arc<Model>) -> Self {
        Self { set, index, model }
    }
    fn inner(&self) -> &SignedRoutedDiagram {
        self.set.get(self.index).expect("validated routed index")
    }
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl PySignedRoutedDiagram {
    /// Lazy finalized structural ID, distinct from the canonical naming key.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert len(first.id) == 32
    #[getter]
    fn id(&self) -> PyResult<String> {
        self.inner()
            .id()
            .map(|id| id.to_string())
            .map_err(error::diagram)
    }
    /// Canonical name when requested at route().
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert first.name is not None
    #[getter]
    fn name(&self) -> Option<String> {
        self.inner().name().map(str::to_owned)
    }
    /// Grassmann sign; see the class example.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert first.sign in (-1, 1)
    #[getter]
    fn sign(&self) -> i8 {
        self.inner().sign()
    }
    /// Orbit multiplicity in sign * multiplicity / automorphism_order.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert first.multiplicity > 0
    #[getter]
    fn multiplicity(&self) -> u64 {
        self.inner().multiplicity()
    }
    /// Denominator of the exact symmetry weight.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert first.automorphism_order > 0
    #[getter]
    fn automorphism_order(&self) -> u128 {
        self.inner().automorphism_order()
    }
    /// Finalized signed routing, without constructing numerators.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> basis = first.loop_momentum_basis
    #[getter]
    fn loop_momentum_basis(&self) -> PyLoopMomentumBasis {
        PyLoopMomentumBasis::from_routing(self.inner().loop_momentum_basis().clone())
    }
    /// Validate finalized geometry and routing.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> first.validate()
    fn validate(&self) -> PyResult<()> {
        self.inner().validate().map_err(error::diagram)
    }
    /// Describe the finalized routed diagram name, sign, and symmetry weight.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert "SignedRoutedDiagram(" in repr(first)
    fn __repr__(&self) -> String {
        format!(
            "SignedRoutedDiagram(name={:?}, sign={}, multiplicity={}, aut={})",
            self.inner().name(),
            self.inner().sign(),
            self.inner().multiplicity(),
            self.inner().automorphism_order(),
        )
    }
    /// Draw this signed geometry with its momentum routing without constructing numerators.
    ///
    /// Examples
    /// --------
    /// Using the SignedRoutedDiagram class example:
    ///
    /// >>> svg = first.render().to_svg()
    /// >>> assert svg.startswith("<svg")
    ///
    /// Parameters
    /// ----------
    /// config : RenderSettings or None, optional
    ///     Shared layout and drawing overrides.
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation; momenta are shown by default.
    #[pyo3(signature = (config=None, style=None))]
    fn render(
        &self,
        py: Python<'_>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
    ) -> PyResult<PyDiagramView> {
        let options = PyDiagramStyle::resolve(style, true);
        let inner = self.inner();
        let scene = staged_scenes::routed_diagram_scene(inner, &self.model, &options, true)
            .map_err(error::diagram)?;
        let id = inner.id().map_err(error::diagram)?.to_string();
        let facts = [
            ("Weight", explorer::signed_weight(inner)),
            ("Loop basis", explorer::loop_carriers(inner)),
            ("ID", explorer::short_id(&id)),
        ];
        explorer::object_view(
            py,
            scene,
            config,
            inner.name().unwrap_or("SignedRoutedDiagram"),
            "signed routing, no numerator constructed",
            &facts,
        )
    }
    /// Display the drawing and its summary in the requested MIME types.
    ///
    /// Examples
    /// --------
    /// Using the SignedRoutedDiagram class example:
    ///
    /// >>> bundle = first._repr_mimebundle_(include=["text/html"])
    /// >>> assert "<svg" in bundle["text/html"]
    ///
    /// Parameters
    /// ----------
    /// include : sequence[str] or None, optional
    ///     MIME types to include; None permits every supported representation.
    /// exclude : sequence[str] or None, optional
    ///     MIME types to omit from the returned bundle.
    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        let filter = MimeFilter { include, exclude };
        if filter.plain_only() {
            return filter.plain_bundle(py);
        }
        self.render(py, None, None)?
            ._repr_mimebundle_(py, filter.include, filter.exclude)
    }
    /// Return Marimo MIME data for the drawing.
    ///
    /// Examples
    /// --------
    /// Using the SignedRoutedDiagram class example in a Marimo notebook:
    ///
    /// >>> mime_type, data = first._mime_()
    fn _mime_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self.render(py, None, None)?._mime_(py)
    }
    /// Render this finalized signed geometry as an HTML summary card without constructing numerators.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert "SignedRoutedDiagram" in first._repr_html_()
    fn _repr_html_(&self) -> String {
        let inner = self.inner();
        let full_id = inner
            .id()
            .map(|id| id.to_string())
            .unwrap_or_else(|_| "—".to_owned());
        let basis = inner
            .loop_momentum_basis()
            .loop_edges
            .iter()
            .map(|edge| edge.0.to_string())
            .collect::<Vec<_>>()
            .join(", ");
        let rows = [
            (
                "Name",
                format!(
                    "<code>{}</code>",
                    display::escape_html(inner.name().unwrap_or("(unnamed)"))
                ),
            ),
            (
                "ID",
                format!("<code>{}</code>", display::escape_html(&full_id)),
            ),
            (
                "Sign",
                if inner.sign() < 0 {
                    "−1".to_owned()
                } else {
                    "+1".to_owned()
                },
            ),
            (
                "Symmetry weight",
                format!(
                    "<code>{}/{}</code>",
                    inner.multiplicity(),
                    inner.automorphism_order()
                ),
            ),
            (
                "Loop basis edges",
                format!(
                    "<code>{}</code>",
                    display::escape_html(&if basis.is_empty() {
                        "tree".to_owned()
                    } else {
                        format!("[{basis}]")
                    })
                ),
            ),
        ];
        display::record_html(
            "signed geometry (no numerator)",
            "SignedRoutedDiagram",
            &rows,
        )
    }
}
