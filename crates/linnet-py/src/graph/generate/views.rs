//! Typed read-only views. Borrowed callbacks expire before native search resumes; owned
//! skeleton views retain compact data and the Python key tuples, without a plan or execution.

use crate::graph::PyFlow;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::gen_stub_pyclass;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::gen_stub_pyclass_enum;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::gen_stub_pymethods;
#[cfg(not(feature = "python-stubs"))]
use pyo3_stub_gen_derive::remove_gen_stub;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

use linnet::half_edge::generate;
use linnet::half_edge::generate::VertexSet;
use pyo3::class::gc::{PyTraverseError, PyVisit};
use pyo3::exceptions::{PyIndexError, PyReferenceError, PyValueError};
use pyo3::prelude::pyclass;
use pyo3::prelude::pymethods;
use pyo3::prelude::Bound;
use pyo3::prelude::Py;
use pyo3::prelude::PyAny;
use pyo3::prelude::PyDictMethods;
use pyo3::prelude::PyErr;
use pyo3::prelude::PyModule;
use pyo3::prelude::PyModuleMethods;
use pyo3::prelude::PyResult;
use pyo3::prelude::Python;
use pyo3::types::{PyDict, PyTuple};

use super::{cleared, Objects, PyEdgeSignature, PyGraph};

/// How far a typed generation view has been built.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass_enum)]
#[pyclass(from_py_object, frozen, eq, eq_int, hash, name = "GenerationStage")]
#[pyo3(module = "symbolica.community.graph")]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) enum PyGenerationStage {
    /// An untyped topology with vertices, edges, attached legs and any remaining open stubs.
    Topology,
    /// A complete topology with fields assigned to some of its edges.
    Fields,
    /// Every edge has a field and every vertex has a rule.
    Complete,
}

impl From<generate::Stage> for PyGenerationStage {
    fn from(stage: generate::Stage) -> Self {
        match stage {
            generate::Stage::Topology => Self::Topology,
            generate::Stage::Fields => Self::Fields,
            generate::Stage::Complete => Self::Complete,
        }
    }
}

fn expired() -> PyErr {
    PyReferenceError::new_err("a callback generation view is only valid during its callback")
}

enum DressedValue {
    Class(Py<PyTuple>),
    Particle(Py<PyAny>),
}

/// An owned field value with an explicit class/particle tag, so tuple-valued keys remain distinct.
/// Values may be retained after a callback; asking an expired view for a value is an error.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Dressed")]
#[pyo3(module = "symbolica.community.graph")]
pub(super) struct PyDressed {
    value: Option<DressedValue>,
}

impl PyDressed {
    fn from_native(
        py: Python<'_>,
        objects: &Objects,
        value: generate::Dressed<'_, u32>,
    ) -> PyResult<Self> {
        let value = match value {
            generate::Dressed::Class(members) => DressedValue::Class(
                PyTuple::new(
                    py,
                    members
                        .iter()
                        .map(|&rank| objects.field(py, rank))
                        .collect::<PyResult<Vec<_>>>()?,
                )?
                .unbind(),
            ),
            generate::Dressed::Particle(&rank) => DressedValue::Particle(objects.field(py, rank)?),
        };
        Ok(Self { value: Some(value) })
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyDressed {
    /// Either "class" or "particle"; the tag is independent of the Python key's type.
    #[getter]
    fn kind(&self) -> PyResult<&'static str> {
        Ok(match self.value.as_ref().ok_or_else(cleared)? {
            DressedValue::Class(_) => "class",
            DressedValue::Particle(_) => "particle",
        })
    }
    /// Original keys in a class; None for a concrete particle.
    #[getter]
    #[gen_stub(override_return_type(type_repr = "tuple[_Key, ...] | None"))]
    fn members(&self, py: Python<'_>) -> PyResult<Option<Py<PyTuple>>> {
        Ok(match self.value.as_ref().ok_or_else(cleared)? {
            DressedValue::Class(members) => Some(members.clone_ref(py)),
            DressedValue::Particle(_) => None,
        })
    }
    /// The original particle key; None for a class. Use kind when None itself is a key.
    #[getter]
    #[gen_stub(override_return_type(type_repr = "_Key | None"))]
    fn particle(&self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        Ok(match self.value.as_ref().ok_or_else(cleared)? {
            DressedValue::Class(_) => None,
            DressedValue::Particle(particle) => Some(particle.clone_ref(py)),
        })
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        match &self.value {
            Some(DressedValue::Class(members)) => visit.call(members),
            Some(DressedValue::Particle(particle)) => visit.call(particle),
            None => Ok(()),
        }
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.value = None;
    }
}

// Native typed views deliberately expose the same read-only methods. Generate their Python
// counterparts together so validation, expiry and payload conversion cannot diverge by stage.
macro_rules! typed_view {
    (
        $(#[$doc:meta])* $python:ident, $name:literal, $native:ident, $source:ident, $request:ident
        $(, $owned:ident($payload:ty) => $accessor:ident)* $(,)?
    ) => {
        enum $source {
            Request(Arc<generate::batch::Request<u32, u32>>),
            $($owned($payload),)*
        }

        $(#[$doc])*
        #[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass)]
        #[pyclass(name = $name)]
        #[pyo3(module = "symbolica.community.graph")]
        pub(super) struct $python {
            source: Option<$source>,
            valid: Arc<AtomicBool>,
            objects: Option<Objects>,
        }

        impl $python {
            /// Own a compact callback request; the dispatcher expires its shared validity flag.
            pub(super) fn from_request(
                request: Arc<generate::batch::Request<u32, u32>>,
                valid: Arc<AtomicBool>,
                objects: Objects,
            ) -> Self {
                Self {
                    source: Some($source::Request(request)),
                    valid,
                    objects: Some(objects),
                }
            }

            /// Release the compact request and its Python keys as the callback ends.
            pub(super) fn expire(&mut self) {
                self.valid.store(false, Ordering::Release);
                self.source = None;
                self.objects = None;
            }

            pub(super) fn activate(&self) -> PyResult<()> {
                self.source.as_ref().ok_or_else(expired)?;
                self.valid.store(true, Ordering::Release);
                Ok(())
            }

            fn objects(&self) -> PyResult<&Objects> {
                self.objects.as_ref().ok_or_else(expired)
            }

            fn with<R>(
                &self,
                f: impl for<'v> FnOnce(&'v generate::$native<'v, u32, u32>) -> PyResult<R>,
            ) -> PyResult<R> {
                if !self.valid.load(Ordering::Acquire) {
                    return Err(expired());
                }
                match self.source.as_ref().ok_or_else(expired)? {
                    $source::Request(request) => {
                        let view = request.$request().ok_or_else(expired)?;
                        f(&view)
                    }
                    $($source::$owned(owner) => f(&owner.$accessor()),)*
                }
            }

            fn check_vertex(view: &generate::$native<'_, u32, u32>, vertex: usize) -> PyResult<()> {
                if vertex < view.n_vertices() {
                    Ok(())
                } else {
                    Err(PyIndexError::new_err(format!(
                        "vertex {vertex} is out of range for {} vertices",
                        view.n_vertices(),
                    )))
                }
            }

            fn at<R>(
                &self,
                vertex: usize,
                f: impl for<'v> FnOnce(&'v generate::$native<'v, u32, u32>, usize) -> PyResult<R>,
            ) -> PyResult<R> {
                self.with(|view| {
                    Self::check_vertex(view, vertex)?;
                    f(view, vertex)
                })
            }
        }

        #[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
        #[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
        #[pymethods]
        impl $python {
            /// How far this view has been built: topology, partial fields, or complete.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            #[getter]
            fn stage(&self) -> PyResult<PyGenerationStage> {
                self.with(|view| Ok(view.stage().into()))
            }

            /// The loop order being generated.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            #[getter]
            fn loop_order(&self) -> PyResult<usize> {
                self.with(|view| Ok(view.loop_order()))
            }

            /// Number of vertices placed so far.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            #[getter]
            fn n_vertices(&self) -> PyResult<usize> {
                self.with(|view| Ok(view.n_vertices()))
            }

            /// Independent cycles of the edges placed so far.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            #[getter]
            fn loops(&self) -> PyResult<usize> {
                self.with(|view| Ok(view.loops()))
            }

            /// External legs not attached to a vertex yet; zero from the `Fields` stage on.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            #[getter]
            fn unplaced_legs(&self) -> PyResult<usize> {
                self.with(|view| Ok(view.unplaced_legs()))
            }

            /// Whether every vertex, edge and leg is placed, leaving no open stubs and no
            /// unattached legs; always true from the `Fields` stage on.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            #[getter]
            fn is_topology_complete(&self) -> PyResult<bool> {
                self.with(|view| Ok(view.is_topology_complete()))
            }

            /// Whether this is a complete diagram: every edge carries a field and every vertex a
            /// rule.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            #[getter]
            fn is_complete(&self) -> PyResult<bool> {
                self.with(|view| Ok(view.is_complete()))
            }

            /// Number of stubs of a vertex, fixed by its degree when it was placed.
            ///
            /// Parameters
            /// ----------
            /// vertex : int
            ///     Vertex index in `0..n_vertices`; vertex numbers are kept by every refinement
            ///     of a state.
            ///
            /// Raises
            /// ------
            /// IndexError
            ///     If `vertex` is out of range.
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn degree(&self, vertex: usize) -> PyResult<usize> {
                self.at(vertex, |view, v| Ok(view.degree(v)))
            }

            /// Stubs of a vertex not yet taken by an edge or a leg; zero from the `Fields` stage
            /// on.
            ///
            /// Parameters
            /// ----------
            /// vertex : int
            ///     Vertex index in `0..n_vertices`; vertex numbers are kept by every refinement
            ///     of a state.
            ///
            /// Raises
            /// ------
            /// IndexError
            ///     If `vertex` is out of range.
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn open_stubs(&self, vertex: usize) -> PyResult<usize> {
                self.at(vertex, |view, v| Ok(view.open_stubs(v)))
            }

            /// Number of self-loop edges at a vertex.
            ///
            /// Parameters
            /// ----------
            /// vertex : int
            ///     Vertex index in `0..n_vertices`; vertex numbers are kept by every refinement
            ///     of a state.
            ///
            /// Raises
            /// ------
            /// IndexError
            ///     If `vertex` is out of range.
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn self_loops(&self, vertex: usize) -> PyResult<usize> {
                self.at(vertex, |view, v| Ok(view.self_loops(v)))
            }

            /// Number of edges between distinct vertices; use self_loops for equal ends.
            ///
            /// Parameters
            /// ----------
            /// u : int
            ///     Index of the first vertex, in `0..n_vertices`.
            /// v : int
            ///     Index of the second vertex, in `0..n_vertices` and different from `u`.
            ///
            /// Raises
            /// ------
            /// IndexError
            ///     If `u` or `v` is out of range.
            /// ValueError
            ///     If `u == v`.
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn multiplicity(&self, u: usize, v: usize) -> PyResult<usize> {
                self.with(|view| {
                    Self::check_vertex(view, u)?;
                    Self::check_vertex(view, v)?;
                    if u == v {
                        return Err(PyValueError::new_err(
                            "multiplicity needs distinct vertices; use self_loops",
                        ));
                    }
                    Ok(view.multiplicity(u, v))
                })
            }

            /// Attached external labels and their field/direction at this vertex.
            ///
            /// Parameters
            /// ----------
            /// vertex : int
            ///     Vertex index in `0..n_vertices`; vertex numbers are kept by every refinement
            ///     of a state.
            ///
            /// Returns
            /// -------
            /// list[tuple[hashable or Expression, EdgeSignature]]
            ///     One `(label, signature)` pair per leg attached to the vertex, with the leg's
            ///     stub at that vertex.
            ///
            /// Raises
            /// ------
            /// IndexError
            ///     If `vertex` is out of range.
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            #[gen_stub(override_return_type(type_repr = "list[tuple[_Key, EdgeSignature]]"))]
            fn legs(&self, py: Python<'_>, vertex: usize) -> PyResult<Vec<(Py<PyAny>, PyEdgeSignature)>> {
                self.at(vertex, |view, vertex| {
                    let objects = self.objects()?;
                    view.legs(vertex)
                        .map(|(&label, stub)| Ok((objects.label(py, label)?, objects.signature(py, stub)?)))
                        .collect()
                })
            }

            /// Internal edges `(u, v, stub)`; stub is None before its field is assigned.
            ///
            /// `u` and `v` are equal for a self-loop and an outgoing stub makes the edge point
            /// from `u` to `v`. From the `Fields` stage on, edges are listed in the order their
            /// fields are assigned.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn edges(&self, py: Python<'_>) -> PyResult<Vec<(usize, usize, Option<PyEdgeSignature>)>> {
                self.with(|view| {
                    let objects = self.objects()?;
                    view.edges()
                        .map(|edge| {
                            let [u, v] = edge.vertices;
                            Ok((u, v, edge.stub.map(|stub| objects.signature(py, stub)).transpose()?))
                        })
                        .collect()
                })
            }

            /// A class or concrete original particle for this edge; None while unassigned.
            ///
            /// A class is not a representative particle: pruning must hold for every particle
            /// it may refine to.
            ///
            /// Parameters
            /// ----------
            /// edge : int
            ///     Position of the edge in `edges()`. An out-of-range index gives None, as does
            ///     any index at the `Topology` stage.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn field(&self, py: Python<'_>, edge: usize) -> PyResult<Option<PyDressed>> {
                self.with(|view| {
                    let objects = self.objects()?;
                    view.field(edge).map(|value| PyDressed::from_native(py, objects, value)).transpose()
                })
            }

            /// Known direction at the edge's first vertex, including during class refinement.
            /// None denotes an undirected or unassigned edge; field() distinguishes them.
            ///
            /// Parameters
            /// ----------
            /// edge : int
            ///     Position of the edge in `edges()`. An out-of-range index gives None, as does
            ///     any index at the `Topology` stage.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn flow(&self, edge: usize) -> PyResult<Option<PyFlow>> {
                self.with(|view| Ok(view.flow(edge).map(Into::into)))
            }

            /// Exact matching rules once all vertex stubs have fields; otherwise None.
            ///
            /// The rules are those whose stubs equal the vertex's assigned stubs; in a complete
            /// diagram this is the single rule of the vertex.
            ///
            /// Parameters
            /// ----------
            /// vertex : int
            ///     Vertex index in `0..n_vertices`; vertex numbers are kept by every refinement
            ///     of a state.
            ///
            /// Raises
            /// ------
            /// IndexError
            ///     If `vertex` is out of range.
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn rules(&self, vertex: usize) -> PyResult<Option<Vec<u32>>> {
                self.at(vertex, |view, v| Ok(view.rules(v).map(<[u32]>::to_vec)))
            }

            /// Compatible rules in declaration order, including rules for partial assignments.
            ///
            /// Parameters
            /// ----------
            /// vertex : int
            ///     Vertex index in `0..n_vertices`; vertex numbers are kept by every refinement
            ///     of a state.
            ///
            /// Raises
            /// ------
            /// IndexError
            ///     If `vertex` is out of range.
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn domains(&self, vertex: usize) -> PyResult<Vec<u32>> {
                self.at(vertex, |view, v| Ok(view.domains(v)))
            }

            /// Inclusive named weight bounds once the skeleton is complete and feasible.
            ///
            /// Maps each declared theory weight to the `(low, high)` range its sum over the
            /// vertices can still reach; None before the vertex set is final or when a vertex
            /// has no possible rule.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            #[gen_stub(override_return_type(type_repr = "dict[str, tuple[int, int]] | None"))]
            fn order_bounds(&self, py: Python<'_>) -> PyResult<Option<Py<PyDict>>> {
                self.with(|view| {
                    let Some(bounds) = view.order_bounds() else { return Ok(None) };
                    let result = PyDict::new(py);
                    for bound in bounds {
                        result.set_item(bound.name, (bound.range[0], bound.range[1]))?;
                    }
                    Ok(Some(result.unbind()))
                })
            }

            /// Stable untyped topology identity; None while edges or external labels are missing.
            ///
            /// The tuple has the same form as `Skeleton.id()`.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            #[gen_stub(override_return_type(type_repr = "tuple[typing.Any, ...] | None", imports=("typing")))]
            fn skeleton_id(&self, py: Python<'_>) -> PyResult<Option<Py<PyTuple>>> {
                self.with(|view| {
                    view.skeleton_id()
                        .map(|form| self.objects()?.skeleton_form(py, form))
                        .transpose()
                })
            }

            /// Bridges with a final side, as `(outside, inside, side_vertices)`.
            ///
            /// The final side contains `inside` and has no open stubs, so no later vertex or
            /// edge attaches to it and the bridge stays a bridge. In a complete topology each
            /// bridge is listed once per side.
            ///
            /// Raises
            /// ------
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn bridges(&self) -> PyResult<Vec<(usize, usize, Vec<usize>)>> {
                self.with(|view| Ok(view.bridges().into_iter().map(|bridge| {
                    let [outside, inside] = bridge.ends;
                    (outside, inside, bridge.side.iter().collect())
                }).collect()))
            }

            /// Independent cycles on a nonempty connected set of vertices.
            ///
            /// Parameters
            /// ----------
            /// side : list[int]
            ///     Vertex indices, in `0..n_vertices`, forming a nonempty set connected by the
            ///     edges placed so far, such as the `side_vertices` of a bridge.
            ///
            /// Raises
            /// ------
            /// IndexError
            ///     If a vertex is out of range.
            /// ValueError
            ///     If `side` is empty or not connected by placed edges.
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn loops_in(&self, side: Vec<usize>) -> PyResult<usize> {
                self.with(|view| {
                    for &vertex in &side {
                        Self::check_vertex(view, vertex)?;
                    }
                    let side = side.into_iter().collect::<VertexSet>();
                    if !view.is_connected(side) {
                        return Err(PyValueError::new_err(
                            "loops_in needs a non-empty set of vertices connected by placed edges",
                        ));
                    }
                    Ok(view.loops_in(side))
                })
            }

            /// Materialize the current state, omitting open slots and using None for unknown keys.
            ///
            /// Edges carry their resolved particle field or None (also for a class), nodes
            /// carry their rule once it is unique, and leg half-edges carry their label.
            ///
            /// Raises
            /// ------
            /// RuntimeError
            ///     If the view comes from FeynKit generation hooks and is called on a thread
            ///     other than the one that started the generation; graph snapshots there
            ///     require `thread_safe=False`.
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn graph(&self, py: Python<'_>) -> PyResult<PyGraph> {
                self.with(|view| {
                    let objects = self.objects()?;
                    objects.check_graph_snapshots()?;
                    objects.graph(py, &view.graph(), |&field| field)
                })
            }

            /// Materialize a fully assigned graph; None before the Complete stage.
            ///
            /// The graph has the same data layout as `Diagram.graph()`.
            ///
            /// Raises
            /// ------
            /// RuntimeError
            ///     If the view comes from FeynKit generation hooks and is called on a thread
            ///     other than the one that started the generation; graph snapshots there
            ///     require `thread_safe=False`.
            /// ReferenceError
            ///     If a callback view is used after its callback returned.
            fn complete_graph(&self, py: Python<'_>) -> PyResult<Option<PyGraph>> {
                self.with(|view| {
                    let objects = self.objects()?;
                    objects.check_graph_snapshots()?;
                    view.complete_graph()
                        .map(|graph| objects.graph(py, graph, |&field| Some(field)))
                        .transpose()
                })
            }

            #[gen_stub(skip)]
            fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
                if let Some(objects) = &self.objects {
                    objects.traverse(&visit)?;
                }
                Ok(())
            }

            #[gen_stub(skip)]
            fn __clear__(&mut self) {
                self.expire();
            }
        }
    };
}

typed_view!(
    /// An untyped topology, borrowed during a callback or retained as compact owned data.
    PySkeletonView, "SkeletonView", SkeletonView, SkeletonSource, skeleton,
    Snapshot(generate::SkeletonSnapshot<u32, u32>) => view,
    Diagram(Arc<generate::Diagram<u32, u32>>) => skeleton,
);
typed_view!(
    /// A scoped complete topology with fields and rules being assigned.
    PyDressingView, "DressingView", DressingView, DressingSource, dressing,
);
typed_view!(
    /// A scoped fully assigned diagram supplied to final selection.
    PyDiagramView, "GenerationDiagramView", DiagramView, DiagramSource, diagram,
);

impl PySkeletonView {
    pub(super) fn from_snapshot(
        snapshot: generate::SkeletonSnapshot<u32, u32>,
        objects: Objects,
    ) -> Self {
        Self {
            source: Some(SkeletonSource::Snapshot(snapshot)),
            valid: Arc::new(AtomicBool::new(true)),
            objects: Some(objects),
        }
    }

    pub(super) fn from_diagram(
        diagram: Arc<generate::Diagram<u32, u32>>,
        objects: Objects,
    ) -> Self {
        Self {
            source: Some(SkeletonSource::Diagram(diagram)),
            valid: Arc::new(AtomicBool::new(true)),
            objects: Some(objects),
        }
    }
}

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyGenerationStage>()?;
    module.add_class::<PyDressed>()?;
    module.add_class::<PySkeletonView>()?;
    module.add_class::<PyDressingView>()?;
    module.add_class::<PyDiagramView>()?;
    Ok(())
}
