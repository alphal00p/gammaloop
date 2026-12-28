//! Staged generation. Python keys are interned once per theory; native search and compact
//! outputs carry only integer ranks. Python tuples own the original keys and participate in GC.
use pyo3::types::{PyAnyMethods, PyDictMethods, PyModuleMethods, PyTupleMethods};
use pyo3::IntoPyObjectExt;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::gen_stub_pyclass;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::gen_stub_pymethods;
#[cfg(not(feature = "python-stubs"))]
use pyo3_stub_gen_derive::remove_gen_stub;
use self_cell::self_cell;

use std::ops::Bound as Limit;
use std::sync::atomic::{AtomicBool, AtomicU64};
use std::sync::Arc;

use linnet::half_edge::generate;
use linnet::half_edge::generate::Stub;
use pyo3::exceptions::PyOverflowError;
use pyo3::types::{PyBool, PyRange, PyRangeMethods, PyTuple};

use super::algorithms::automorphism_order;
use super::keys::PayloadKeys;
use super::{
    pyclass, pymethods, BTreeMap, Borrowed, Bound, Flow, FromPyObject, HedgeGraph, IntoPyObject,
    Ordering, Py, PyAny, PyDict, PyErr, PyGraph, PyModule, PyRef, PyRefMut, PyReferenceError,
    PyResult, PyTraverseError, PyTypeError, PyValueError, PyVisit, Python,
};
use crate::render::DrawingPatches;
use crate::{render, PyDiagramView};

mod callbacks;
pub use callbacks::{CancelCheck, GenerationCallbacks};
mod reports;
#[doc(hidden)]
pub use reports::PyPlanReport;
mod views;

/// A field and its direction at a vertex: outgoing True, incoming False, undirected None.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "EdgeSignature")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PyEdgeSignature {
    data: Option<Py<PyAny>>,
    flow: Option<Flow>,
}

impl PyEdgeSignature {
    fn field(&self) -> PyResult<&Py<PyAny>> {
        self.data.as_ref().ok_or_else(cleared)
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyEdgeSignature {
    /// Create a typed stub: a field key with its direction relative to a vertex.
    ///
    /// Two stubs pair into an internal edge when they carry equal field keys and are either
    /// both undirected or one outgoing and the other incoming. An external leg keeps the
    /// direction of its stub at the vertex it attaches to.
    ///
    /// Parameters
    /// ----------
    /// data : hashable or Expression
    ///     Field key. Keys are compared by Python equality and hashing, or structurally for
    ///     Symbolica expressions; the object is stored and returned by identity.
    /// direction : bool or None
    ///     `True` for a stub flowing out of the vertex, `False` for one flowing into it, and
    ///     `None` (the default) for an undirected, self-conjugate field.
    #[new]
    #[pyo3(signature=(data, direction=None))]
    fn new(
        #[gen_stub(override_type(type_repr = "_Key"))] data: Py<PyAny>,
        direction: Option<bool>,
    ) -> Self {
        Self {
            data: Some(data),
            flow: direction.map(|out| if out { Flow::Source } else { Flow::Sink }),
        }
    }
    /// Return the conjugate stub: the same field key with the opposite direction.
    ///
    /// Outgoing becomes incoming and vice versa; an undirected stub is returned unchanged.
    ///
    /// Raises
    /// ------
    /// ReferenceError
    ///     If the signature's field key was cleared by garbage collection.
    fn flip(&self, py: Python<'_>) -> PyResult<Self> {
        Ok(Self {
            data: Some(self.field()?.clone_ref(py)),
            flow: self.flow.map(|flow| -flow),
        })
    }
    /// The field key supplied at construction, returned by identity.
    #[getter]
    #[gen_stub(override_return_type(type_repr = "_Key"))]
    fn data(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(self.field()?.clone_ref(py))
    }
    /// `True` for an outgoing stub, `False` for an incoming one, `None` when undirected.
    #[getter]
    fn direction(&self) -> Option<bool> {
        self.flow.map(|flow| flow == Flow::Source)
    }
    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let direction = match self.direction() {
            None => "None",
            Some(true) => "True",
            Some(false) => "False",
        };
        Ok(format!(
            "EdgeSignature({}, direction={direction})",
            self.field()?.bind(py).repr()?
        ))
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.data)
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.data = None;
    }
}

fn cleared() -> PyErr {
    PyReferenceError::new_err("generation object was cleared by garbage collection")
}

/// Immutable tuple ownership is visible to Python's collector; each wrapper owns its own
/// references to the tuples, instead of traversing one hidden Arc-held reference repeatedly.
struct Objects {
    fields: Py<PyTuple>,
    labels: Py<PyTuple>,
    graph_thread: Option<std::thread::ThreadId>,
}
impl Objects {
    fn clone_ref(&self, py: Python<'_>) -> Self {
        Self {
            fields: self.fields.clone_ref(py),
            labels: self.labels.clone_ref(py),
            graph_thread: self.graph_thread,
        }
    }
    fn check_graph_snapshots(&self) -> PyResult<()> {
        if self
            .graph_thread
            .is_none_or(|thread| thread == std::thread::current().id())
        {
            Ok(())
        } else {
            Err(pyo3::exceptions::PyRuntimeError::new_err(
                "Graph snapshots require thread_safe=False on FeynKit Run and hooks",
            ))
        }
    }
    fn field(&self, py: Python<'_>, rank: u32) -> PyResult<Py<PyAny>> {
        Ok(self.fields.bind(py).get_item(rank as usize)?.unbind())
    }
    fn label(&self, py: Python<'_>, rank: u32) -> PyResult<Py<PyAny>> {
        Ok(self.labels.bind(py).get_item(rank as usize)?.unbind())
    }
    fn signature(&self, py: Python<'_>, stub: Stub<&u32>) -> PyResult<PyEdgeSignature> {
        Ok(PyEdgeSignature {
            data: Some(self.field(py, *stub.field)?),
            flow: stub.flow,
        })
    }
    fn graph<E, V>(
        &self,
        py: Python<'_>,
        graph: &HedgeGraph<E, V, Option<u32>>,
        field: impl Fn(&E) -> Option<u32>,
    ) -> PyResult<PyGraph>
    where
        V: Clone + for<'py> IntoPyObject<'py>,
    {
        PyGraph::from_hedge_graph(
            py,
            graph,
            |node| node.clone().into_py_any(py),
            |edge| {
                field(edge)
                    .map(|f| self.field(py, f))
                    .transpose()?
                    .into_py_any(py)
            },
            |label| {
                label
                    .map(|l| self.label(py, l))
                    .transpose()?
                    .into_py_any(py)
            },
        )
    }
    fn skeleton_form(
        &self,
        py: Python<'_>,
        form: &linnet::half_edge::canon::CanonicalForm<Option<usize>, Option<u32>, Option<u32>>,
    ) -> PyResult<Py<PyTuple>> {
        let words = PyTuple::new(py, form.words())?;
        let nodes = PyTuple::new(py, form.node_keys())?;
        let edges = PyTuple::new(
            py,
            form.edge_keys()
                .iter()
                .map(|f| match f {
                    Some(f) => PyTuple::new(py, [true.into_py_any(py)?, self.field(py, *f)?]),
                    None => PyTuple::new(py, [false.into_py_any(py)?]),
                })
                .collect::<PyResult<Vec<_>>>()?,
        )?;
        let hedges = PyTuple::new(
            py,
            form.hedge_keys()
                .iter()
                .map(|l| match l {
                    Some(l) => PyTuple::new(py, [true.into_py_any(py)?, self.label(py, *l)?]),
                    None => PyTuple::new(py, [false.into_py_any(py)?]),
                })
                .collect::<PyResult<Vec<_>>>()?,
        )?;
        Ok(PyTuple::new(py, [words, nodes, edges, hedges])?.unbind())
    }
    fn traverse(&self, visit: &PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.fields)?;
        visit.call(&self.labels)
    }
}

/// Canonical ordering of the supplied top-level keys. Nested tuple terms used by PayloadKeys
/// are not themselves fields or labels and therefore do not occupy output-table entries.
fn intern(
    py: Python<'_>,
    kind: &'static str,
    values: &[Py<PyAny>],
) -> PyResult<(Vec<u32>, Py<PyTuple>)> {
    let mut keys = PayloadKeys::new(py, None, None, None);
    let ids = values
        .iter()
        .map(|value| keys.term(kind, value.bind(py)))
        .collect::<PyResult<Vec<_>>>()?;
    let ranks = keys.ranks()?;
    let mut ordered: Vec<_> = ids.iter().copied().enumerate().collect();
    ordered.sort_unstable_by_key(|&(position, id)| (ranks[id as usize], position));
    ordered.dedup_by_key(|entry| entry.1);
    let mut dense = BTreeMap::new();
    for (rank, &(_, id)) in ordered.iter().enumerate() {
        dense.insert(id, rank as u32);
    }
    let table = PyTuple::new(py, ordered.iter().map(|&(i, _)| values[i].clone_ref(py)))?.unbind();
    Ok((ids.into_iter().map(|id| dense[&id]).collect(), table))
}

struct Slot {
    label: Py<PyAny>,
    field: Py<PyAny>,
    flow: Option<Flow>,
}
impl Slot {
    fn new(py: Python<'_>, label: Py<PyAny>, stub: &PyEdgeSignature) -> PyResult<Self> {
        Ok(Self {
            label,
            field: stub.field()?.clone_ref(py),
            flow: stub.flow,
        })
    }
    fn clone_ref(&self, py: Python<'_>) -> Self {
        Self {
            label: self.label.clone_ref(py),
            field: self.field.clone_ref(py),
            flow: self.flow,
        }
    }
    fn traverse(&self, visit: &PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.label)?;
        visit.call(&self.field)
    }
}

/// Ordered external slots. Equal labels and signatures describe interchangeable legs.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Legs")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PyLegs {
    slots: Vec<Slot>,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyLegs {
    /// Create an ordered list of external slots.
    ///
    /// Parameters
    /// ----------
    /// slots : Sequence[tuple[hashable or Expression, EdgeSignature]] or None
    ///     Initial `(label, signature)` slots in order. The label names the external leg and
    ///     the signature is its stub at the vertex it attaches to. Slots with equal labels and
    ///     signatures are interchangeable. `None` (the default) starts with no slots.
    ///
    /// Raises
    /// ------
    /// ReferenceError
    ///     If a signature's field key was cleared by garbage collection.
    #[new]
    #[pyo3(signature=(slots=None))]
    fn new(
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "typing.Sequence[tuple[_Key, EdgeSignature]] | None", imports=("typing")))]
        slots: Option<Vec<(Py<PyAny>, Py<PyEdgeSignature>)>>,
    ) -> PyResult<Self> {
        Ok(Self {
            slots: slots
                .unwrap_or_default()
                .into_iter()
                .map(|(label, stub)| Slot::new(py, label, &stub.borrow(py)))
                .collect::<PyResult<_>>()?,
        })
    }
    /// Append one external slot and return this `Legs` for chaining.
    ///
    /// Parameters
    /// ----------
    /// label : hashable or Expression
    ///     Label of the external leg; it becomes the data of the leg's dangling half-edge in
    ///     generated graphs.
    /// stub : EdgeSignature
    ///     Field and direction of the leg at the vertex it attaches to.
    ///
    /// Returns
    /// -------
    /// Legs
    ///     This object, after appending the slot.
    fn leg<'py>(
        mut slf: PyRefMut<'py, Self>,
        #[gen_stub(override_type(type_repr = "_Key"))] label: Py<PyAny>,
        stub: &PyEdgeSignature,
    ) -> PyResult<PyRefMut<'py, Self>> {
        let slot = Slot::new(slf.py(), label, stub)?;
        slf.slots.push(slot);
        Ok(slf)
    }
    /// Append `multiplicity` copies of one external slot and return this `Legs`.
    ///
    /// The copies are interchangeable legs, exactly as if `leg(label, stub)` were called
    /// `multiplicity` times; this expresses symmetrized identical external states.
    ///
    /// Parameters
    /// ----------
    /// label : hashable or Expression
    ///     Label shared by every copy.
    /// stub : EdgeSignature
    ///     Field and direction shared by every copy, at the vertex each copy attaches to.
    /// multiplicity : int
    ///     Number of copies to append; `0` appends nothing.
    ///
    /// Returns
    /// -------
    /// Legs
    ///     This object, after appending the copies.
    fn identical<'py>(
        mut slf: PyRefMut<'py, Self>,
        #[gen_stub(override_type(type_repr = "_Key"))] label: Py<PyAny>,
        stub: &PyEdgeSignature,
        multiplicity: usize,
    ) -> PyResult<PyRefMut<'py, Self>> {
        let slot = Slot::new(slf.py(), label, stub)?;
        for _ in 0..multiplicity {
            let copy = slot.clone_ref(slf.py());
            slf.slots.push(copy);
        }
        Ok(slf)
    }
    fn __len__(&self) -> usize {
        self.slots.len()
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        for slot in &self.slots {
            slot.traverse(&visit)?;
        }
        Ok(())
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.slots.clear();
    }
}

/// Bridge policy for one-particle irreducibility (1PI).
///
/// A bridge is an internal propagator whose removal disconnects the diagram. A diagram
/// without bridges is one-particle irreducible (1PI). Dangling external legs never count
/// as bridges, so an amputated vertex correction is 1PI while a tree-level exchange or a
/// self-energy insertion on an external leg is not.
///
/// Examples
/// --------
/// >>> from symbolica.community import graph as g
/// >>> strict = g.Bridges.one_pi()
/// >>> mixed = g.Bridges.one_pi_in_loops()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Bridges", frozen, from_py_object)]
#[pyo3(module = "symbolica.community.graph")]
#[derive(Clone)]
#[doc(hidden)]
pub struct PyBridges(generate::Bridges);

impl From<generate::Bridges> for PyBridges {
    fn from(value: generate::Bridges) -> Self {
        Self(value)
    }
}

impl From<PyBridges> for generate::Bridges {
    fn from(value: PyBridges) -> Self {
        value.0
    }
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl PyBridges {
    /// Allow any number of bridges, keeping one-particle reducible diagrams.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> unrestricted = g.Bridges.any()
    #[staticmethod]
    fn any() -> Self {
        Self(generate::Bridges::Any)
    }
    /// Allow at most `count` bridges in every diagram, at every loop order.
    ///
    /// `at_most(0)` is equivalent to `one_pi()`. External legs never count as bridges.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> one_bridge = g.Bridges.at_most(1)
    ///
    /// Parameters
    /// ----------
    /// count : int
    ///     Maximum number of internal propagators whose removal disconnects the diagram.
    #[staticmethod]
    fn at_most(count: usize) -> Self {
        Self(generate::Bridges::AtMost(count))
    }
    /// Require strict one-particle irreducibility (1PI) at every loop order.
    ///
    /// No bridge is allowed, including the s-, t- and u-channel exchanges of tree
    /// diagrams. External legs never count as bridges, so this also removes self-energy
    /// insertions on external legs and bridge-attached tadpoles. Use `one_pi_in_loops()`
    /// to keep tree exchange channels when an amplitude loop range also includes tree level.
    /// Forward cross-section graphs for a two-particle final state already contain a loop at
    /// tree level, so `one_pi_in_loops()` can remove their physical s-channel bridges as well;
    /// use `any()` (or an explicit `at_most(...)`) for unrestricted cross sections.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> strict = g.Bridges.one_pi()
    #[staticmethod]
    fn one_pi() -> Self {
        Self(generate::Bridges::OnePI)
    }
    /// Require one-particle irreducibility (1PI) only for diagrams with loops.
    ///
    /// Tree diagrams keep their exchange bridges, while every diagram of positive loop order
    /// must be 1PI. Prefer this over `one_pi()` for mixed tree-and-loop ranges such as
    /// `loops=(0, 1)`.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> loops_only = g.Bridges.one_pi_in_loops()
    #[staticmethod]
    fn one_pi_in_loops() -> Self {
        Self(generate::Bridges::OnePIInLoops)
    }
    fn __repr__(&self) -> String {
        format!("Bridges({:?})", self.0)
    }
}

/// Safe directed-line flavour refinement policy; Auto retains exact particle/rule outputs.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Classes", frozen, eq, hash, from_py_object)]
#[pyo3(module = "symbolica.community.graph")]
#[derive(Clone, PartialEq, Eq, Hash)]
#[doc(hidden)]
pub struct PyClasses(generate::Classes);

impl From<generate::Classes> for PyClasses {
    fn from(value: generate::Classes) -> Self {
        Self(value)
    }
}
impl From<PyClasses> for generate::Classes {
    fn from(value: PyClasses) -> Self {
        value.0
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl PyClasses {
    /// Assign safe flavour classes, then refine to original particles and rules.
    #[staticmethod]
    fn auto() -> Self {
        Self(generate::Classes::Auto)
    }
    /// Assign particles directly, for exact comparison with class refinement.
    #[staticmethod]
    fn none() -> Self {
        Self(generate::Classes::None)
    }
    fn __repr__(&self) -> String {
        format!("Classes({:?})", self.0)
    }
}

/// Restrictions on the shape of the generated graphs, independent of which fields they carry.
///
/// `Structure()` allows any number of bridges but no self-loops and no zero-flow edges, and
/// sets no vertex bound beyond the one implied by the loop order.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Structure", frozen, from_py_object)]
#[pyo3(module = "symbolica.community.graph")]
#[derive(Clone)]
pub(crate) struct PyStructure(generate::Structure);
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl PyStructure {
    /// Create shape restrictions for generated graphs.
    ///
    /// By default any number of bridges is allowed, self-loops and zero-flow edges are
    /// forbidden, and only the loop order bounds the number of vertices.
    ///
    /// Parameters
    /// ----------
    /// bridges : Bridges or None
    ///     How many bridges a graph may contain, a bridge being an internal edge whose removal
    ///     disconnects the graph; `Bridges.one_pi()` keeps only one-particle-irreducible
    ///     graphs. `None` (the default) allows any number of bridges, like `Bridges.any()`.
    /// self_loops : bool
    ///     Whether an internal edge may start and end at the same vertex. Defaults to `False`.
    /// zero_flow_edges : bool
    ///     Whether to allow bridges with no external leg on one side, including vacuum
    ///     bridges such as bridge-attached tadpoles. Defaults to `False`.
    /// max_vertices : int or None
    ///     Upper bound on the number of vertices of every diagram. `None` (the default) leaves
    ///     the bound to the loop order; a bound is required when the loop order is unbounded or
    ///     when a vertex rule has at most two stubs.
    #[new]
    #[pyo3(signature=(*, bridges=None, self_loops=false, zero_flow_edges=false, max_vertices=None))]
    fn new(
        bridges: Option<&PyBridges>,
        self_loops: bool,
        zero_flow_edges: bool,
        max_vertices: Option<usize>,
    ) -> Self {
        Self(generate::Structure {
            bridges: bridges.map_or(generate::Bridges::Any, |b| b.0),
            self_loops,
            zero_flow_edges,
            max_vertices,
        })
    }
    /// Restrictions that keep only one-particle-irreducible graphs, which contain no bridge.
    ///
    /// Equivalent to `Structure(bridges=Bridges.one_pi())`: self-loops and zero-flow edges stay
    /// forbidden and no vertex bound is set.
    #[staticmethod]
    fn one_pi() -> Self {
        Self(generate::Structure::one_pi())
    }
    /// The bridge (one-particle reducibility) policy.
    #[getter]
    fn bridges(&self) -> PyBridges {
        PyBridges(self.0.bridges)
    }
    /// Whether internal edges may start and end at the same vertex.
    #[getter]
    fn self_loops(&self) -> bool {
        self.0.self_loops
    }
    /// Whether bridges with no external leg on one side, including vacuum bridges, are allowed.
    #[getter]
    fn zero_flow_edges(&self) -> bool {
        self.0.zero_flow_edges
    }
    /// The upper bound on the number of vertices, or `None` when only the loop order bounds it.
    #[getter]
    fn max_vertices(&self) -> Option<usize> {
        self.0.max_vertices
    }
}

enum CountKind {
    Vertices(Vec<usize>),
    Propagators,
    Chords,
    ClosedLines,
}
/// What a count constraint counts: vertices of given rules, propagators, chords or closed lines.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Countable")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PyCountable {
    kind: CountKind,
    fields: Vec<Py<PyAny>>,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyCountable {
    /// Count the vertices whose rule is one of `rules`.
    ///
    /// Parameters
    /// ----------
    /// rules : Sequence[int]
    ///     Rule indices, that is positions in the `vertices` list given to `Theory`.
    #[staticmethod]
    fn vertices(rules: Vec<usize>) -> Self {
        Self {
            kind: CountKind::Vertices(rules),
            fields: Vec::new(),
        }
    }
    /// Count the propagators carrying one of `fields`.
    ///
    /// Propagators are paired internal edges; external legs are never counted.
    ///
    /// Parameters
    /// ----------
    /// fields : Sequence[hashable or Expression]
    ///     Field keys, compared with the keys of the theory's edge signatures.
    #[staticmethod]
    fn propagators(
        #[gen_stub(override_type(type_repr="typing.Sequence[_Key]", imports=("typing")))]
        fields: Vec<Py<PyAny>>,
    ) -> Self {
        Self {
            kind: CountKind::Propagators,
            fields,
        }
    }
    /// Count the propagators carrying one of `fields` that lie on a cycle.
    ///
    /// A chord here is a propagator that is not a bridge.
    ///
    /// Parameters
    /// ----------
    /// fields : Sequence[hashable or Expression]
    ///     Field keys, compared with the keys of the theory's edge signatures.
    #[staticmethod]
    fn chords(
        #[gen_stub(override_type(type_repr="typing.Sequence[_Key]", imports=("typing")))]
        fields: Vec<Py<PyAny>>,
    ) -> Self {
        Self {
            kind: CountKind::Chords,
            fields,
        }
    }
    /// Count the closed lines of `fields`, such as closed fermion loops.
    ///
    /// A closed line is a cycle of edges carrying the fields through vertices that have no
    /// other stubs of them; a line through an external leg of one of the fields is open. Lines
    /// are only defined while every vertex has at most two stubs of the fields, so a graph with
    /// a vertex carrying three or more is not constrained by this count.
    ///
    /// Parameters
    /// ----------
    /// fields : Sequence[hashable or Expression]
    ///     Field keys, compared with the keys of the theory's edge signatures.
    #[staticmethod]
    fn closed_lines(
        #[gen_stub(override_type(type_repr="typing.Sequence[_Key]", imports=("typing")))]
        fields: Vec<Py<PyAny>>,
    ) -> Self {
        Self {
            kind: CountKind::ClosedLines,
            fields,
        }
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        for field in &self.fields {
            visit.call(field)?;
        }
        Ok(())
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.fields.clear();
    }
}

#[derive(Clone)]
struct LoopOrders(Limit<usize>, Limit<usize>);
impl<'a, 'py> FromPyObject<'a, 'py> for LoopOrders {
    type Error = PyErr;
    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if value.is_instance_of::<PyBool>() {
            return Err(PyTypeError::new_err(
                "loops must be an int or a range, not a bool",
            ));
        }
        let Ok(range) = value.cast::<PyRange>() else {
            let n = value.extract()?;
            return Ok(Self(Limit::Included(n), Limit::Included(n)));
        };
        if range.step()? != 1 {
            return Err(PyValueError::new_err("a range of loop orders needs step 1"));
        }
        let bound = |n| {
            usize::try_from(n).map_err(|_| PyValueError::new_err("loop orders are non-negative"))
        };
        Ok(Self(
            Limit::Included(bound(range.start()?)?),
            Limit::Excluded(bound(range.stop()?)?),
        ))
    }
}
type WeightLimits = Vec<(String, (Option<i32>, Option<i32>))>;
type CountLimits = Vec<(Py<PyCountable>, (Option<usize>, Option<usize>))>;

/// A request snapshot. Later edits to the supplied Legs do not change it.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Query")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PyQuery {
    slots: Vec<Slot>,
    loops: LoopOrders,
    structure: generate::Structure,
    classes: generate::Classes,
    weights: WeightLimits,
    counts: CountLimits,
    hooks: Option<Py<callbacks::Hooks>>,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyQuery {
    /// Snapshot a generation request; compile it against a theory with `Plan(theory, query)`.
    ///
    /// Parameters
    /// ----------
    /// legs : Legs
    ///     External slots. They are copied, so later edits to this `Legs` do not change the
    ///     request.
    /// loops : int or range or None
    ///     Non-negative loop orders to generate: an `int` selects exactly that order and a
    ///     `range` with step 1 selects its orders (`range(0, 2)` is tree level and one loop).
    ///     `None` (the default) leaves the loop order unbounded, which then needs
    ///     `Structure(max_vertices=...)`.
    /// structure : Structure or None
    ///     Topology restrictions. `None` (the default) is `Structure()`: any bridges, no
    ///     self-loops, no zero-flow edges and no vertex bound.
    /// classes : Classes or None
    ///     Flavour refinement policy. `None` (the default) is `Classes.auto()`.
    /// weights : dict[str, tuple[int or None, int or None]] or None
    ///     Inclusive bounds `(low, high)` on the sum over a diagram's vertices of each named
    ///     theory weight column; `None` leaves that side unbounded. Names must be declared in
    ///     the theory's `weights`. `None` (the default) adds no weight bounds.
    /// counts : Sequence[tuple[Countable, tuple[int or None, int or None]]] or None
    ///     Inclusive bounds `(low, high)` on each `Countable`; `None` leaves that side
    ///     unbounded. At most 64 propagator, chord and closed-line counts are supported.
    ///     `None` (the default) adds no count bounds.
    /// prune_skeletons : Callable[[SkeletonView], bool] or None
    ///     Predicate called on partial and complete untyped topologies; returning `False` prunes
    ///     the topology and all its extensions, `True` keeps it. It must be hereditary: once it
    ///     rejects a state it must reject every refinement of that state.
    /// prune_dressings : Callable[[DressingView], bool] or None
    ///     Predicate called on partial and complete field and rule assignments of a complete
    ///     topology; returning `False` prunes the assignment, `True` keeps it. It must be
    ///     hereditary in the same sense as `prune_skeletons`.
    /// select : Callable[[GenerationDiagramView], bool] or None
    ///     Final predicate on fully assigned diagrams; returning `True` keeps the diagram. It
    ///     may be arbitrary and does not change which skeletons `Plan.skeletons` streams.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If `loops` is a `bool`, neither an `int` nor a `range`, or a supplied hook is not
    ///     callable.
    /// OverflowError
    ///     If `loops` is a negative `int`.
    /// ValueError
    ///     If `loops` is a `range` with a negative endpoint or a step other than 1.
    #[new]
    #[pyo3(signature=(legs, *, loops=None, structure=None, classes=None, weights=None, counts=None, prune_skeletons=None, prune_dressings=None, select=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python<'_>,
        legs: &PyLegs,
        #[gen_stub(override_type(type_repr = "int | range | None"))] loops: Option<LoopOrders>,
        structure: Option<&PyStructure>,
        classes: Option<&PyClasses>,
        #[gen_stub(override_type(type_repr = "dict[str, tuple[int | None, int | None]] | None"))]
        weights: Option<&Bound<'_, PyDict>>,
        #[gen_stub(override_type(type_repr="typing.Sequence[tuple[Countable, tuple[int | None, int | None]]] | None", imports=("typing")))]
        counts: Option<CountLimits>,
        #[gen_stub(override_type(type_repr="typing.Callable[[SkeletonView], bool] | None", imports=("typing")))]
        prune_skeletons: Option<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Callable[[DressingView], bool] | None", imports=("typing")))]
        prune_dressings: Option<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Callable[[GenerationDiagramView], bool] | None", imports=("typing")))]
        select: Option<Py<PyAny>>,
    ) -> PyResult<Self> {
        Ok(Self {
            slots: legs.slots.iter().map(|s| s.clone_ref(py)).collect(),
            loops: loops.unwrap_or(LoopOrders(Limit::Unbounded, Limit::Unbounded)),
            structure: structure.map_or_else(generate::Structure::default, |s| s.0.clone()),
            classes: classes.map_or_else(generate::Classes::default, |mode| mode.0),
            weights: weights
                .map(|d| {
                    d.iter()
                        .map(|(k, v)| Ok((k.extract()?, v.extract()?)))
                        .collect::<PyResult<_>>()
                })
                .transpose()?
                .unwrap_or_default(),
            counts: counts.unwrap_or_default(),
            hooks: callbacks::Hooks::new(py, prune_skeletons, prune_dressings, select)?,
        })
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        for slot in &self.slots {
            slot.traverse(&visit)?;
        }
        for (count, _) in &self.counts {
            visit.call(count)?;
        }
        visit.call(&self.hooks)
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.slots.clear();
        self.counts.clear();
        self.hooks = None;
    }
}

/// Ordered rules and reusable structural automata. Equal signatures remain distinct rules.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Theory")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PyTheory {
    inner: Arc<generate::Theory<u32>>,
    fields: Option<Py<PyTuple>>,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyTheory {
    /// Compile vertex rules and their optional named weight columns.
    ///
    /// Parameters
    /// ----------
    /// vertices : list[list[EdgeSignature]]
    ///     Vertex rules in order; each rule is the multiset of stubs meeting at the vertex.
    ///     A rule's position is its rule index in generated diagrams. Rules with equal stubs
    ///     remain distinct and produce distinct diagrams.
    /// weights : dict[str, Sequence[int]] or None
    ///     Named weight columns, such as coupling orders, each with one integer per rule in
    ///     the order of `vertices`. `Query` bounds the sum of a column over a diagram's
    ///     vertices. `None` (the default) declares no weights.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If a weight column does not have one value per rule, a rule has fewer than 1 or
    ///     more than 15 stubs, or more than 84 distinct fields are used.
    /// ReferenceError
    ///     If a signature's field key was cleared by garbage collection.
    #[new]
    #[pyo3(signature=(vertices, *, weights=None))]
    fn new(
        py: Python<'_>,
        vertices: Vec<Vec<Py<PyEdgeSignature>>>,
        #[gen_stub(override_type(type_repr="dict[str, typing.Sequence[int]] | None", imports=("typing")))]
        weights: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<Self> {
        let columns: Vec<(String, Vec<i32>)> = weights
            .map(|d| {
                d.iter()
                    .map(|(k, v)| Ok((k.extract()?, v.extract()?)))
                    .collect::<PyResult<_>>()
            })
            .transpose()?
            .unwrap_or_default();
        for (name, values) in &columns {
            if values.len() != vertices.len() {
                return Err(PyValueError::new_err(format!(
                    "weight {name:?} needs {} values, found {}",
                    vertices.len(),
                    values.len()
                )));
            }
        }
        let values = vertices
            .iter()
            .flatten()
            .map(|s| s.borrow(py).field().map(|f| f.clone_ref(py)))
            .collect::<PyResult<Vec<_>>>()?;
        let (ranks, fields) = intern(py, "field", &values)?;
        let mut ranks = ranks.into_iter();
        let signatures: Vec<Vec<_>> = vertices
            .iter()
            .map(|v| {
                v.iter()
                    .map(|s| Stub {
                        field: ranks.next().expect("one rank per stub"),
                        flow: s.borrow(py).flow,
                    })
                    .collect()
            })
            .collect();
        let theory = py
            .detach(move || {
                let mut builder = generate::Theory::builder()
                    .weights(columns.iter().map(|(name, _)| name.clone()));
                for (i, signature) in signatures.into_iter().enumerate() {
                    builder = builder.vertex(signature, columns.iter().map(|(_, v)| v[i]));
                }
                builder.build()
            })
            .map_err(|error| generation_error(py, error))?;
        Ok(Self {
            inner: Arc::new(theory),
            fields: Some(fields),
        })
    }
    /// Number of vertex rules, including rules with equal stubs.
    #[getter]
    fn n_rules(&self) -> usize {
        self.inner.n_rules()
    }
    /// Names of the declared weight columns, in declaration order.
    #[getter]
    fn weight_names(&self) -> Vec<String> {
        self.inner.weight_names().map(str::to_owned).collect()
    }
    /// Compile a generation request against this theory.
    ///
    /// Equivalent to `Plan(theory, Query(legs, ...))` with the same arguments.
    ///
    /// Parameters
    /// ----------
    /// legs : Legs
    ///     External slots. They are copied, so later edits to this `Legs` do not change the
    ///     request.
    /// loops : int or range or None
    ///     Non-negative loop orders to generate: an `int` selects exactly that order and a
    ///     `range` with step 1 selects its orders (`range(0, 2)` is tree level and one loop).
    ///     `None` (the default) leaves the loop order unbounded, which then needs
    ///     `Structure(max_vertices=...)`.
    /// structure : Structure or None
    ///     Topology restrictions. `None` (the default) is `Structure()`: any bridges, no
    ///     self-loops, no zero-flow edges and no vertex bound.
    /// classes : Classes or None
    ///     Flavour refinement policy. `None` (the default) is `Classes.auto()`.
    /// weights : dict[str, tuple[int or None, int or None]] or None
    ///     Inclusive bounds `(low, high)` on the sum over a diagram's vertices of each named
    ///     theory weight column; `None` leaves that side unbounded. Names must be declared in
    ///     the theory's `weights`. `None` (the default) adds no weight bounds.
    /// counts : Sequence[tuple[Countable, tuple[int or None, int or None]]] or None
    ///     Inclusive bounds `(low, high)` on each `Countable`; `None` leaves that side
    ///     unbounded. At most 64 propagator, chord and closed-line counts are supported.
    ///     `None` (the default) adds no count bounds.
    /// prune_skeletons : Callable[[SkeletonView], bool] or None
    ///     Predicate called on partial and complete untyped topologies; returning `False` prunes
    ///     the topology and all its extensions, `True` keeps it. It must be hereditary: once it
    ///     rejects a state it must reject every refinement of that state.
    /// prune_dressings : Callable[[DressingView], bool] or None
    ///     Predicate called on partial and complete field and rule assignments of a complete
    ///     topology; returning `False` prunes the assignment, `True` keeps it. It must be
    ///     hereditary in the same sense as `prune_skeletons`.
    /// select : Callable[[GenerationDiagramView], bool] or None
    ///     Final predicate on fully assigned diagrams; returning `True` keeps the diagram. It
    ///     may be arbitrary and does not change which skeletons `Plan.skeletons` streams.
    ///
    /// Returns
    /// -------
    /// Plan
    ///     The compiled request, reusable across independent executions.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If `loops` is a `bool`, neither an `int` nor a `range`, or a supplied hook is not
    ///     callable.
    /// OverflowError
    ///     If `loops` is a negative `int`.
    /// ValueError
    ///     If `loops` is a `range` with a negative endpoint or a step other than 1, or the
    ///     request cannot be compiled, as for `Plan`; an infeasible request's exception carries
    ///     the `PlanReport` as its `report` attribute.
    #[pyo3(signature=(legs, *, loops=None, structure=None, classes=None, weights=None, counts=None, prune_skeletons=None, prune_dressings=None, select=None))]
    #[allow(clippy::too_many_arguments)]
    fn query(
        &self,
        py: Python<'_>,
        legs: &PyLegs,
        #[gen_stub(override_type(type_repr = "int | range | None"))] loops: Option<LoopOrders>,
        structure: Option<&PyStructure>,
        classes: Option<&PyClasses>,
        #[gen_stub(override_type(type_repr = "dict[str, tuple[int | None, int | None]] | None"))]
        weights: Option<&Bound<'_, PyDict>>,
        #[gen_stub(override_type(type_repr="typing.Sequence[tuple[Countable, tuple[int | None, int | None]]] | None", imports=("typing")))]
        counts: Option<CountLimits>,
        #[gen_stub(override_type(type_repr="typing.Callable[[SkeletonView], bool] | None", imports=("typing")))]
        prune_skeletons: Option<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Callable[[DressingView], bool] | None", imports=("typing")))]
        prune_dressings: Option<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Callable[[GenerationDiagramView], bool] | None", imports=("typing")))]
        select: Option<Py<PyAny>>,
    ) -> PyResult<PyPlan> {
        PyPlan::new(
            py,
            self,
            &PyQuery::new(
                py,
                legs,
                loops,
                structure,
                classes,
                weights,
                counts,
                prune_skeletons,
                prune_dressings,
                select,
            )?,
        )
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.fields)
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.fields = None;
    }
}

fn generation_error(py: Python<'_>, error: generate::GenerationError) -> PyErr {
    if matches!(error, generate::GenerationError::AutomorphismOverflow) {
        return PyOverflowError::new_err(error.to_string());
    }
    let exception = PyValueError::new_err(error.to_string());
    if let generate::GenerationError::Infeasible(report) = error {
        if let Err(error) = exception
            .value(py)
            .setattr("report", reports::PyPlanReport(report))
        {
            return error;
        }
    }
    exception
}

/// Transient execution controls. Cancellation and dispatch statistics are shared by executions
/// using this Run; callbacks are invoked on the Python thread advancing the execution.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Run")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PyRun {
    parallel: bool,
    check_heredity: bool,
    cancelled: Arc<AtomicBool>,
    progress: Option<Py<PyAny>>,
    round_trips: Arc<AtomicU64>,
}
impl PyRun {
    fn native(&self) -> generate::Run<'static> {
        let flag = Arc::clone(&self.cancelled);
        generate::Run::default()
            .parallel(self.parallel)
            .check_heredity(self.check_heredity)
            .deferred_progress(self.progress.is_some())
            .abort_check(move || flag.load(Ordering::Relaxed))
    }
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyRun {
    /// Create execution controls to pass to `Plan.count`, `Plan.diagrams` or `Plan.skeletons`.
    ///
    /// Parameters
    /// ----------
    /// parallel : bool
    ///     Search independent subtrees on several threads. Output order is the same as
    ///     for a sequential run; builds without threads (such as WebAssembly) stay sequential.
    ///     Defaults to `False`.
    /// check_heredity : bool
    ///     Continue searching past states rejected by `prune_skeletons` or `prune_dressings`
    ///     and raise `RuntimeError` if the same hook later accepts a refinement of a rejected
    ///     state. Built-in restrictions still prune. Defaults to `False`.
    /// progress : Callable[[Progress], bool] or None
    ///     Called on the Python thread advancing the execution whenever its totals change at a
    ///     committed output boundary. Returning `False` stops the execution after the output
    ///     already counted at that notification. `None` (the default) reports no progress.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If `progress` is not callable.
    #[new]
    #[pyo3(signature=(*, parallel=false, check_heredity=false, progress=None))]
    fn new(
        py: Python<'_>,
        parallel: bool,
        check_heredity: bool,
        #[gen_stub(override_type(type_repr="typing.Callable[[Progress], bool] | None", imports=("typing")))]
        progress: Option<Py<PyAny>>,
    ) -> PyResult<Self> {
        if progress.as_ref().is_some_and(|p| !p.bind(py).is_callable()) {
            return Err(PyTypeError::new_err("progress must be callable"));
        }
        Ok(Self {
            parallel,
            check_heredity,
            progress,
            cancelled: Arc::new(AtomicBool::new(false)),
            round_trips: Arc::new(AtomicU64::new(0)),
        })
    }
    /// Request cancellation of every execution using this `Run`.
    ///
    /// Executions stop at their next cancellation check, between individual predicate calls or
    /// after a batch; streams then end with `aborted` set and counts report `complete=False`.
    /// Cancellation cannot be undone; create a new `Run` for further executions.
    fn cancel(&self) {
        self.cancelled.store(true, Ordering::Relaxed);
    }
    /// Whether `cancel()` has been called on this `Run`.
    #[getter]
    fn cancelled(&self) -> bool {
        self.cancelled.load(Ordering::Relaxed)
    }
    /// Number of outer predicate-batch dispatches across executions using this Run.
    #[getter]
    fn callback_round_trips(&self) -> u64 {
        self.round_trips.load(Ordering::Relaxed)
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.progress)
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.cancel();
        self.progress = None;
    }
}

/// A compiled request, reusable across independent executions.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Plan")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PyPlan {
    inner: Arc<generate::Plan<u32, u32>>,
    objects: Option<Objects>,
    hooks: Option<Py<callbacks::Hooks>>,
}
impl PyPlan {
    fn objects(&self) -> PyResult<&Objects> {
        self.objects.as_ref().ok_or_else(cleared)
    }
    fn execution(
        &self,
        py: Python<'_>,
        run: Option<&PyRun>,
        parallel: Option<bool>,
        check_heredity: Option<bool>,
    ) -> PyResult<(Arc<Execution>, Controls)> {
        if run.is_some() && (parallel.is_some() || check_heredity.is_some()) {
            return Err(PyValueError::new_err(
                "pass either Run or execution keyword controls",
            ));
        }
        let default;
        let run = match run {
            Some(run) => run,
            None => {
                default = PyRun::new(
                    py,
                    parallel.unwrap_or(false),
                    check_heredity.unwrap_or(false),
                    None,
                )?;
                &default
            }
        };
        let controls = Controls {
            hooks: self.hooks.as_ref().map(|h| h.clone_ref(py)),
            progress: run.progress.as_ref().map(|p| p.clone_ref(py)),
            round_trips: Arc::clone(&run.round_trips),
            cancelled: {
                let token = Arc::clone(&run.cancelled);
                Arc::new(move || token.load(Ordering::Relaxed))
            },
        };
        Ok((
            Arc::new(Execution {
                plan: Arc::clone(&self.inner),
                run: run.native(),
            }),
            controls,
        ))
    }
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyPlan {
    /// Compile `query` against `theory` once, validating it and planning every loop order.
    ///
    /// Loop orders whose vertex multisets cannot meet the request are recorded in `explain()`
    /// and are never searched.
    ///
    /// Parameters
    /// ----------
    /// theory : Theory
    ///     Vertex rules and weight columns to generate from.
    /// query : Query
    ///     External legs, loop orders, restrictions, bounds and hooks to compile.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the request cannot be compiled: an unknown weight name, an unbounded request
    ///     (neither a finite loop range nor `max_vertices` bounds the vertex count where
    ///     needed), too many legs, counts or vertices, or an infeasible request. An infeasible
    ///     request's exception carries the `PlanReport` as its `report` attribute.
    /// ReferenceError
    ///     If the theory was cleared by garbage collection.
    #[new]
    fn new(py: Python<'_>, theory: &PyTheory, query: &PyQuery) -> PyResult<Self> {
        let fields = theory.fields.as_ref().ok_or_else(cleared)?;
        let mut keys = PayloadKeys::new(py, None, None, None);
        let mut field_ids = BTreeMap::new();
        for (rank, field) in fields.bind(py).iter().enumerate() {
            field_ids.insert(keys.term("field", &field)?, rank as u32);
        }
        let mut rank = |value: &Py<PyAny>| -> PyResult<u32> {
            let id = keys.term("field", value.bind(py))?;
            let next = field_ids.len() as u32;
            Ok(*field_ids.entry(id).or_insert(next))
        };
        let labels: Vec<_> = query.slots.iter().map(|s| s.label.clone_ref(py)).collect();
        let (label_ids, labels) = intern(py, "label", &labels)?;
        let mut legs = generate::Legs::new();
        for (slot, label) in query.slots.iter().zip(label_ids) {
            legs = legs.leg(
                label,
                Stub {
                    field: rank(&slot.field)?,
                    flow: slot.flow,
                },
            );
        }
        let mut native = generate::Query::new(&legs)
            .loops((query.loops.0, query.loops.1))
            .structure(query.structure.clone())
            .classes(query.classes);
        for (name, (low, high)) in &query.weights {
            native = native.weight(
                name,
                (
                    low.map_or(Limit::Unbounded, Limit::Included),
                    high.map_or(Limit::Unbounded, Limit::Included),
                ),
            );
        }
        for (selector, (low, high)) in &query.counts {
            let selector = selector.borrow(py);
            let selected = selector
                .fields
                .iter()
                .map(&mut rank)
                .collect::<PyResult<Vec<_>>>()?;
            let count = match &selector.kind {
                CountKind::Vertices(rules) => generate::Countable::Vertices(rules.clone()),
                CountKind::Propagators => generate::Countable::Propagators(selected),
                CountKind::Chords => generate::Countable::Chords(selected),
                CountKind::ClosedLines => generate::Countable::ClosedLines(selected),
            };
            native = native.count(
                count,
                (
                    low.map_or(Limit::Unbounded, Limit::Included),
                    high.map_or(Limit::Unbounded, Limit::Included),
                ),
            );
        }
        if let Some(hooks) = &query.hooks {
            native = native.deferred_hooks(hooks.borrow(py).mask());
        }
        keys.ranks()?; // Preserve canonical custom-key validation for later query fields too.
        let inner = py
            .detach(|| generate::Plan::new(&theory.inner, &native))
            .map_err(|e| generation_error(py, e))?;
        Ok(Self {
            inner: Arc::new(inner),
            hooks: query.hooks.as_ref().map(|h| h.clone_ref(py)),
            objects: Some(Objects {
                fields: fields.clone_ref(py),
                labels,
                graph_thread: None,
            }),
        })
    }
    /// Return the report produced while compiling this plan, without planning again.
    fn explain(&self) -> reports::PyPlanReport {
        reports::PyPlanReport(self.inner.explain().clone())
    }
    /// Count skeletons, diagrams and the exact sum of inverse symmetry factors.
    ///
    /// The search runs to completion (or cancellation) without creating Python diagrams.
    ///
    /// Parameters
    /// ----------
    /// run : Run or None
    ///     Shared execution settings (cancellation, progress reporting, and dispatch
    ///     statistics). Defaults to ``None``. Cannot be combined with ``parallel`` or
    ///     ``check_heredity``.
    /// parallel : bool or None
    ///     Whether to search independent branches on several threads. The output order is
    ///     the same as for a sequential search; builds without threads, such as WebAssembly,
    ///     always search sequentially. `None` (the default) searches sequentially. Cannot be
    ///     combined with `run`.
    /// check_heredity : bool or None
    ///     Debugging aid for the pruning hooks: keep searching past states rejected by
    ///     `prune_skeletons` or `prune_dressings` and raise `RuntimeError` if the same hook
    ///     later accepts a refinement of a rejected state, which means the hook is not
    ///     hereditary. Built-in restrictions still prune. `None` (the default) performs no
    ///     such check. Cannot be combined with `run`.
    ///
    /// Returns
    /// -------
    /// Counts
    ///     Exact totals, with `complete=False` if the execution was stopped early.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `run` is combined with `parallel` or `check_heredity`.
    /// OverflowError
    ///     If an automorphism order is `2**128` or more, beyond the largest representable
    ///     order `2**128 - 1`, so its reciprocal cannot be summed.
    /// RuntimeError
    ///     If `check_heredity` detects a non-hereditary pruning hook.
    #[pyo3(signature=(run=None, *, parallel=None, check_heredity=None))]
    fn count(
        &self,
        py: Python<'_>,
        run: Option<&PyRun>,
        parallel: Option<bool>,
        check_heredity: Option<bool>,
    ) -> PyResult<reports::PyCounts> {
        let objects = self.objects()?;
        let (execution, controls) = self.execution(py, run, parallel, check_heredity)?;
        let mut search = DriverSearch::try_new(execution, |e| {
            e.plan.batched(&e.run, generate::batch::Output::Count)
        })
        .map_err(|e| generation_error(py, e))?;
        match search.advance(py, objects, &controls)? {
            generate::batch::Event::Done => search
                .with_dependent(|_, d| d.counts().cloned())
                .map(reports::PyCounts)
                .map_err(|error| generation_error(py, error)),
            _ => Err(pyo3::exceptions::PyRuntimeError::new_err(
                "count execution emitted an object",
            )),
        }
    }
    /// Start a lazy stream of diagrams, one per isomorphism class.
    ///
    /// The search runs as `next()` requests diagrams, but it buffers ahead: later search
    /// branches may be evaluated, and accepted diagrams held back until their turn, before
    /// even the first diagram is yielded, also when `parallel` is `False`. `prune_skeletons`,
    /// `prune_dressings` and `select` can therefore be called for candidates beyond the
    /// diagram that `next()` returns, including before the first one is yielded. Output
    /// order is the depth-first order of the search, independent of `parallel` and of this
    /// buffering.
    ///
    /// Parameters
    /// ----------
    /// run : Run or None
    ///     Shared execution settings (cancellation, progress reporting, and dispatch
    ///     statistics). Defaults to ``None``. Cannot be combined with ``parallel`` or
    ///     ``check_heredity``.
    /// parallel : bool or None
    ///     Whether to search independent branches on several threads. The output order is
    ///     the same as for a sequential search; builds without threads, such as WebAssembly,
    ///     always search sequentially. `None` (the default) searches sequentially. Cannot be
    ///     combined with `run`.
    /// check_heredity : bool or None
    ///     Debugging aid for the pruning hooks: keep searching past states rejected by
    ///     `prune_skeletons` or `prune_dressings` and raise `RuntimeError` if the same hook
    ///     later accepts a refinement of a rejected state, which means the hook is not
    ///     hereditary. Built-in restrictions still prune. `None` (the default) performs no
    ///     such check. Cannot be combined with `run`.
    ///
    /// Returns
    /// -------
    /// Diagrams
    ///     An iterator of compact `Diagram` objects.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `run` is combined with `parallel` or `check_heredity`.
    #[pyo3(signature=(run=None, *, parallel=None, check_heredity=None))]
    fn diagrams(
        &self,
        py: Python<'_>,
        run: Option<&PyRun>,
        parallel: Option<bool>,
        check_heredity: Option<bool>,
    ) -> PyResult<PyDiagrams> {
        let objects = self.objects()?.clone_ref(py);
        let (execution, controls) = self.execution(py, run, parallel, check_heredity)?;
        let search = DriverSearch::try_new(execution, |e| {
            e.plan.batched(&e.run, generate::batch::Output::Diagrams)
        })
        .map_err(|e| generation_error(py, e))?;
        Ok(PyDiagrams {
            search: Some(search),
            objects: Some(objects),
            controls,
        })
    }
    /// Start a lazy stream of complete untyped skeletons, without decorating them.
    ///
    /// Skeletons are the complete topologies accepted by the structural restrictions and
    /// `prune_skeletons`; `Skeleton.diagrams()` decorates one later without repeating the
    /// topology search. As for `diagrams()`, the search buffers ahead: later search branches
    /// may be evaluated before even the first skeleton is yielded, also when `parallel` is
    /// `False`, so `prune_skeletons` can be called for candidates beyond the skeleton that
    /// `next()` returns, including before the first one is yielded. Output order stays the
    /// depth-first order of the search.
    ///
    /// Parameters
    /// ----------
    /// run : Run or None
    ///     Shared execution settings (cancellation, progress reporting, and dispatch
    ///     statistics). Defaults to ``None``. Cannot be combined with ``parallel`` or
    ///     ``check_heredity``.
    /// parallel : bool or None
    ///     Whether to search independent branches on several threads. The output order is
    ///     the same as for a sequential search; builds without threads, such as WebAssembly,
    ///     always search sequentially. `None` (the default) searches sequentially. Cannot be
    ///     combined with `run`.
    /// check_heredity : bool or None
    ///     Debugging aid for the pruning hooks: keep searching past states rejected by
    ///     `prune_skeletons` or `prune_dressings` and raise `RuntimeError` if the same hook
    ///     later accepts a refinement of a rejected state, which means the hook is not
    ///     hereditary. Built-in restrictions still prune. `None` (the default) performs no
    ///     such check. Cannot be combined with `run`.
    ///
    /// Returns
    /// -------
    /// Skeletons
    ///     An iterator of `Skeleton` objects.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `run` is combined with `parallel` or `check_heredity`.
    #[pyo3(signature=(run=None, *, parallel=None, check_heredity=None))]
    fn skeletons(
        &self,
        py: Python<'_>,
        run: Option<&PyRun>,
        parallel: Option<bool>,
        check_heredity: Option<bool>,
    ) -> PyResult<PySkeletons> {
        let objects = self.objects()?.clone_ref(py);
        let (execution, controls) = self.execution(py, run, parallel, check_heredity)?;
        let search = DriverSearch::try_new(execution, |e| {
            e.plan.batched(&e.run, generate::batch::Output::Skeletons)
        })
        .map_err(|e| generation_error(py, e))?;
        Ok(PySkeletons {
            search: Some(search),
            objects: Some(objects),
            controls,
        })
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(o) = &self.objects {
            o.traverse(&visit)?;
        }
        visit.call(&self.hooks)
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.objects = None;
        self.hooks = None;
    }
}

struct Execution {
    plan: Arc<generate::Plan<u32, u32>>,
    run: generate::Run<'static>,
}
struct Controls {
    cancelled: CancelCheck,
    hooks: Option<Py<callbacks::Hooks>>,
    progress: Option<Py<PyAny>>,
    round_trips: Arc<AtomicU64>,
}
impl Controls {
    fn clone_ref(&self, py: Python<'_>) -> Self {
        Self {
            hooks: self.hooks.as_ref().map(|h| h.clone_ref(py)),
            progress: self.progress.as_ref().map(|p| p.clone_ref(py)),
            round_trips: Arc::clone(&self.round_trips),
            cancelled: Arc::clone(&self.cancelled),
        }
    }
    fn traverse(&self, visit: &PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.hooks)?;
        visit.call(&self.progress)
    }
    fn clear(&mut self) {
        self.hooks = None;
        self.progress = None;
    }
}
type Driver<'a> = generate::batch::Driver<'a, u32, u32>;
self_cell!(
    struct DriverSearch {
        owner: Arc<Execution>,
        #[not_covariant]
        dependent: Driver,
    }
);
impl DriverSearch {
    fn abort(&mut self) {
        self.with_dependent_mut(|_, d| d.abort());
    }
    fn native<T: Send>(
        &mut self,
        py: Python<'_>,
        operation: impl FnOnce(&mut Driver<'_>) -> Result<T, generate::GenerationError> + Send,
    ) -> PyResult<T> {
        py.detach(|| {
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                self.with_dependent_mut(|_, driver| operation(driver))
            }))
        })
        .map_err(|panic| {
            let message = panic
                .downcast_ref::<String>()
                .map(String::as_str)
                .or_else(|| panic.downcast_ref::<&str>().copied())
                .unwrap_or("generation panicked");
            pyo3::exceptions::PyRuntimeError::new_err(message.to_owned())
        })?
        .map_err(|error| generation_error(py, error))
    }
    fn advance(
        &mut self,
        py: Python<'_>,
        objects: &Objects,
        controls: &Controls,
    ) -> PyResult<generate::batch::Event<u32, u32>> {
        let result = (|| loop {
            py.check_signals()?;
            let event = self.native(py, |driver| driver.poll())?;
            match event {
                generate::batch::Event::Batch(requests) => {
                    let hooks = controls.hooks.as_ref().ok_or_else(cleared)?;
                    controls.round_trips.fetch_add(1, Ordering::Relaxed);
                    let Some(replies) =
                        callbacks::dispatch(py, requests, objects, hooks, &controls.cancelled)?
                    else {
                        self.abort();
                        return Ok(generate::batch::Event::Done);
                    };
                    self.native(py, |driver| driver.resolve(&replies))?;
                }
                generate::batch::Event::Progress(progress) => {
                    let callback = controls.progress.as_ref().ok_or_else(cleared)?;
                    if !callback
                        .call1(py, (reports::PyProgress(progress),))?
                        .extract::<bool>(py)?
                    {
                        self.with_dependent_mut(|_, driver| driver.stop_after_progress());
                    }
                }
                generate::batch::Event::Yield => {}
                event => return Ok(event),
            }
        })();
        if result.is_err() {
            self.abort();
        }
        result
    }
}

/// Complete untyped skeletons, streamed without decorating them.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Skeletons")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PySkeletons {
    search: Option<DriverSearch>,
    controls: Controls,
    objects: Option<Objects>,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PySkeletons {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }
    #[gen_stub(override_return_type(type_repr = "Skeleton"))]
    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<PySkeleton>> {
        let Some(search) = &mut self.search else {
            return Ok(None);
        };
        match search.advance(
            py,
            self.objects.as_ref().ok_or_else(cleared)?,
            &self.controls,
        )? {
            generate::batch::Event::Skeleton(snapshot) => Ok(Some(PySkeleton {
                snapshot,
                execution: Some(Arc::clone(search.borrow_owner())),
                objects: self.objects.as_ref().map(|o| o.clone_ref(py)),
                controls: self.controls.clone_ref(py),
            })),
            generate::batch::Event::Done => Ok(None),
            _ => Err(pyo3::exceptions::PyRuntimeError::new_err(
                "skeleton execution emitted a diagram",
            )),
        }
    }
    /// Whether the execution was stopped early by cancellation, a progress veto or an error,
    /// rather than exhausting the search.
    #[getter]
    fn aborted(&self) -> bool {
        self.search
            .as_ref()
            .is_some_and(|s| s.with_dependent(|_, i| i.aborted()))
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(o) = &self.objects {
            o.traverse(&visit)?;
        }
        self.controls.traverse(&visit)
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.search = None;
        self.objects = None;
        self.controls.clear();
    }
}

/// An immutable compact skeleton and its originating plan, independent of its source iterator.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Skeleton")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PySkeleton {
    snapshot: generate::SkeletonSnapshot<u32, u32>,
    execution: Option<Arc<Execution>>,
    objects: Option<Objects>,
    controls: Controls,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PySkeleton {
    /// Loop order of this skeleton.
    #[getter]
    fn loops(&self) -> usize {
        self.snapshot.view().loop_order()
    }
    /// Order of the half-edge automorphism group of this untyped skeleton.
    ///
    /// It permutes vertices, identical legs and parallel edges, and swaps the ends of
    /// self-loops; fields are not yet assigned.
    ///
    /// Raises
    /// ------
    /// OverflowError
    ///     If the group order is `2**128` or more, beyond the largest representable order
    ///     `2**128 - 1`.
    fn automorphisms(&self) -> PyResult<u128> {
        automorphism_order(self.snapshot.automorphisms())
    }
    /// Build a new `Graph` from this skeleton.
    ///
    /// Edge data is `None` because no field is assigned yet; external legs are dangling
    /// half-edges whose data is the leg label, and paired half-edges carry `None`.
    ///
    /// Raises
    /// ------
    /// ReferenceError
    ///     If the skeleton was cleared by garbage collection.
    fn graph(&self, py: Python<'_>) -> PyResult<PyGraph> {
        self.objects
            .as_ref()
            .ok_or_else(cleared)?
            .graph(py, self.snapshot.graph(), |&field| field)
    }
    /// Stable, hashable identity of this untyped topology.
    ///
    /// The tuple holds the canonical words and node, edge and half-edge key tables of the
    /// skeleton's canonical form, so isomorphic skeletons have equal ids.
    ///
    /// Raises
    /// ------
    /// ReferenceError
    ///     If the skeleton was cleared by garbage collection.
    #[gen_stub(override_return_type(type_repr="tuple[typing.Any, ...]", imports=("typing")))]
    fn id(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        self.objects
            .as_ref()
            .ok_or_else(cleared)?
            .skeleton_form(py, self.snapshot.id())
    }
    /// Return an owned, read-only `SkeletonView` of this topology that never expires.
    ///
    /// Raises
    /// ------
    /// ReferenceError
    ///     If the skeleton was cleared by garbage collection.
    fn view(&self, py: Python<'_>) -> PyResult<views::PySkeletonView> {
        Ok(views::PySkeletonView::from_snapshot(
            self.snapshot.clone(),
            self.objects.as_ref().ok_or_else(cleared)?.clone_ref(py),
        ))
    }
    /// Start fresh decoration without repeating topology search, using this execution's hooks.
    fn diagrams(&self, py: Python<'_>) -> PyResult<PyDiagrams> {
        let objects = self.objects.as_ref().ok_or_else(cleared)?.clone_ref(py);
        let execution = Arc::clone(self.execution.as_ref().ok_or_else(cleared)?);
        let snapshot = self.snapshot.clone();
        let search =
            DriverSearch::try_new(execution, |e| e.plan.batched_dressings(&snapshot, &e.run))
                .map_err(|e| generation_error(py, e))?;
        Ok(PyDiagrams {
            search: Some(search),
            objects: Some(objects),
            controls: self.controls.clone_ref(py),
        })
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(o) = &self.objects {
            o.traverse(&visit)?;
        }
        self.controls.traverse(&visit)
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.execution = None;
        self.objects = None;
        self.controls.clear();
    }
}

/// A lazy stream of compact diagrams; no Python Graph or canonical form is created by next().
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Diagrams")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PyDiagrams {
    search: Option<DriverSearch>,
    controls: Controls,
    objects: Option<Objects>,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyDiagrams {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }
    #[gen_stub(override_return_type(type_repr = "Diagram"))]
    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<PyDiagram>> {
        let Some(search) = &mut self.search else {
            return Ok(None);
        };
        match search.advance(
            py,
            self.objects.as_ref().ok_or_else(cleared)?,
            &self.controls,
        )? {
            generate::batch::Event::Diagram(inner) => Ok(Some(PyDiagram {
                inner: Arc::from(inner),
                objects: self.objects.as_ref().map(|o| o.clone_ref(py)),
            })),
            generate::batch::Event::Done => Ok(None),
            _ => Err(pyo3::exceptions::PyRuntimeError::new_err(
                "diagram execution emitted a skeleton",
            )),
        }
    }
    /// Whether the execution was stopped early by cancellation, a progress veto or an error,
    /// rather than exhausting the search.
    #[getter]
    fn aborted(&self) -> bool {
        self.search
            .as_ref()
            .is_some_and(|s| s.with_dependent(|_, d| d.aborted()))
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(o) = &self.objects {
            o.traverse(&visit)?;
        }
        self.controls.traverse(&visit)
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.search = None;
        self.objects = None;
        self.controls.clear();
    }
}

/// Owned compact output. Graph and canonical identity are computed only by their accessors.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Diagram")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PyDiagram {
    inner: Arc<generate::Diagram<u32, u32>>,
    objects: Option<Objects>,
}
impl PyDiagram {
    fn objects(&self) -> PyResult<&Objects> {
        self.objects.as_ref().ok_or_else(cleared)
    }
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyDiagram {
    /// Loop order of this diagram.
    #[getter]
    fn loops(&self) -> usize {
        self.inner.loops
    }
    /// Order of the diagram's half-edge automorphism group, its symmetry factor.
    ///
    /// Interchangeable parallel edges or legs contribute `m!` and an undirected self-loop
    /// contributes `2`. No graph is materialized to compute it.
    ///
    /// Raises
    /// ------
    /// OverflowError
    ///     If the group order is `2**128` or more, beyond the largest representable order
    ///     `2**128 - 1`.
    fn symmetry_factor(&self) -> PyResult<u128> {
        automorphism_order(self.inner.automorphism_count)
    }
    /// Vertex rule indices in vertex order, without building a full `Graph`.
    ///
    /// A rule index is the position of the vertex rule in the `vertices` list given to
    /// `Theory`.
    fn rules(&self) -> Vec<u32> {
        self.inner.rules().to_vec()
    }
    /// Internal edges as `(u, v, signature)` tuples, in decorator order.
    ///
    /// `u` and `v` are vertex indices (equal for a self-loop) and `signature` is the edge's
    /// field and direction at `u`: an outgoing signature makes the edge point from `u` to `v`.
    ///
    /// Raises
    /// ------
    /// ReferenceError
    ///     If the diagram was cleared by garbage collection.
    fn edges(&self, py: Python<'_>) -> PyResult<Vec<(usize, usize, PyEdgeSignature)>> {
        let objects = self.objects()?;
        self.inner
            .edges()
            .map(|e| {
                Ok((
                    e.vertices[0],
                    e.vertices[1],
                    objects.signature(py, e.stub.expect("complete edge"))?,
                ))
            })
            .collect()
    }
    /// External legs as `(vertex, label, signature)` tuples, one per external slot.
    ///
    /// `vertex` is the index of the vertex the leg attaches to and `signature` is the leg's
    /// field and direction at that vertex.
    ///
    /// Raises
    /// ------
    /// ReferenceError
    ///     If the diagram was cleared by garbage collection.
    #[gen_stub(override_return_type(type_repr = "list[tuple[int, _Key, EdgeSignature]]"))]
    fn legs(&self, py: Python<'_>) -> PyResult<Vec<(usize, Py<PyAny>, PyEdgeSignature)>> {
        let objects = self.objects()?;
        self.inner
            .legs()
            .map(|(v, l, s)| Ok((v, objects.label(py, *l)?, objects.signature(py, s)?)))
            .collect()
    }
    /// Return an owned `SkeletonView` of this diagram's untyped topology that never expires.
    ///
    /// Raises
    /// ------
    /// ReferenceError
    ///     If the diagram was cleared by garbage collection.
    fn skeleton(&self, py: Python<'_>) -> PyResult<views::PySkeletonView> {
        Ok(views::PySkeletonView::from_diagram(
            Arc::clone(&self.inner),
            self.objects()?.clone_ref(py),
        ))
    }
    /// Build a new `Graph` from this diagram.
    ///
    /// Edge data is the field key, node data is the vertex's rule index, the dangling
    /// half-edge of each external leg carries its label, and paired half-edges carry `None`.
    /// Directed edges point from the outgoing to the incoming stub.
    ///
    /// Raises
    /// ------
    /// ReferenceError
    ///     If the diagram was cleared by garbage collection.
    fn graph(&self, py: Python<'_>) -> PyResult<PyGraph> {
        self.objects()?.graph(py, self.inner.graph(), |&f| Some(f))
    }
    /// Prepare a drawing of this diagram's graph with each edge labelled by its field.
    ///
    /// Edges are labelled with `str(edge.data)` when the field is present and its text is
    /// non-empty. The default title gives the loop count and the automorphism-group order;
    /// `config` takes precedence, and its selectors fill every drawing field left unset.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> gluon = g.EdgeSignature("g")
    /// >>> plan = g.Theory([[gluon] * 3]).query(
    /// ...     g.Legs([(1, gluon), (2, gluon)]), loops=1
    /// ... )
    /// >>> diagram = next(iter(plan.diagrams()))
    /// >>> view = diagram.render(config=g.RenderSettings(title="Gluon self-energy"))
    /// >>> assert "DiagramView" in repr(view)
    ///
    /// Parameters
    /// ----------
    /// config : RenderSettings or None
    ///     Rendering settings. Its title replaces the generated one and its selectors fill
    ///     every drawing field the field labels leave unset. `None` (the default) uses the
    ///     generated title and field labels only.
    #[pyo3(signature = (*, config=None))]
    fn render(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "RenderSettings | None"))] config: Option<
            &Bound<'_, PyAny>,
        >,
    ) -> PyResult<PyDiagramView> {
        let graph = Py::new(py, self.graph(py)?)?;
        let mut patches = DrawingPatches::titled(format!(
            "{} \u{b7} |Aut| = {}",
            render::count_noun(self.inner.loops, "loop"),
            self.symmetry_factor()?
        ));
        {
            let owner = graph.borrow(py);
            let state = owner.state.borrow();
            let state = state.as_ref().expect("a fresh diagram graph is live");
            for (_, edge, data) in state.graph.iter_edges() {
                let field = data.data.data.bind(py);
                if field.is_none() {
                    continue;
                }
                let label = field.str()?.to_string();
                if !label.is_empty() {
                    patches.label_edge(edge.0, &label);
                }
            }
        }
        render::render_graph(py, &graph, config, None, Some(&patches))
    }
    /// Show this diagram's labelled graph in Marimo output.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> gluon = g.EdgeSignature("g")
    /// >>> plan = g.Theory([[gluon] * 3]).query(
    /// ...     g.Legs([(1, gluon), (2, gluon)]), loops=1
    /// ... )
    /// >>> mime = next(iter(plan.diagrams()))._mime_()
    fn _mime_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self.render(py, None)?._mime_(py)
    }
    /// Show this diagram's labelled graph in Jupyter output.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> gluon = g.EdgeSignature("g")
    /// >>> plan = g.Theory([[gluon] * 3]).query(
    /// ...     g.Legs([(1, gluon), (2, gluon)]), loops=1
    /// ... )
    /// >>> diagram = next(iter(plan.diagrams()))
    /// >>> bundle = diagram._repr_mimebundle_(include=["text/plain"])
    /// >>> assert "DiagramView" in bundle["text/plain"]
    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        self.render(py, None)?
            ._repr_mimebundle_(py, include, exclude)
    }
    /// Hashable canonical representation of this diagram for deduplication or dictionary keys, without building a full `Graph`.
    #[gen_stub(override_return_type(type_repr="tuple[tuple[int, ...], tuple[int, ...], tuple[_Key, ...], tuple[tuple[typing.Any, ...], ...]]", imports=("typing")))]
    fn canonical_form(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let o = self.objects()?;
        let form = self.inner.canonical_form();
        let words = PyTuple::new(py, form.words())?;
        let nodes = PyTuple::new(py, form.node_keys())?;
        let edges = PyTuple::new(
            py,
            form.edge_keys()
                .iter()
                .map(|&f| o.field(py, f))
                .collect::<PyResult<Vec<_>>>()?,
        )?;
        // Tag absent half-edge labels, preserving the distinction from a leg whose key is None.
        let hedges = PyTuple::new(
            py,
            form.hedge_keys()
                .iter()
                .map(|l| match l {
                    Some(l) => PyTuple::new(py, [true.into_py_any(py)?, o.label(py, *l)?]),
                    None => PyTuple::new(py, [false.into_py_any(py)?]),
                })
                .collect::<PyResult<Vec<_>>>()?,
        )?;
        Ok(PyTuple::new(py, [words, nodes, edges, hedges])?.unbind())
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(o) = &self.objects {
            o.traverse(&visit)?;
        }
        Ok(())
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.objects = None;
    }
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyEdgeSignature>()?;
    module.add_class::<PyLegs>()?;
    module.add_class::<PyBridges>()?;
    module.add_class::<PyClasses>()?;
    module.add_class::<PyStructure>()?;
    module.add_class::<PyCountable>()?;
    module.add_class::<PyQuery>()?;
    module.add_class::<PyTheory>()?;
    module.add_class::<PyRun>()?;
    module.add_class::<PyPlan>()?;
    module.add_class::<PyDiagrams>()?;
    module.add_class::<PySkeletons>()?;
    module.add_class::<PySkeleton>()?;
    module.add_class::<PyDiagram>()?;
    views::register(module)?;
    reports::register(module)
}
