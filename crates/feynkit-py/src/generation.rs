//! Staged physics requests, compact results, and explicit numerator construction.
#[cfg(not(feature = "python-stubs"))]
use pyo3_stub_gen_derive::remove_gen_stub;
use serde_json::json;
mod execution;
mod groups;
mod hooks;
#[cfg(feature = "python-stubs")]
#[macro_use]
mod overloads;
mod reports;
mod requests;
pub(crate) mod results;
mod specs;

pub use groups::{PyDiagramGroup, PyGroupMember};
use hooks::{DiagramPredicate, DressingPredicate, Predicate, SkeletonPredicate};
#[cfg(feature = "python-stubs")]
use overloads::{Literal, NoneArgument};
pub use reports::{
    PyCounts, PyGenerationProgress, PyGenerationReport, PyLoopCounts, PyPlanReport, PyStage,
};
pub use requests::{PyAmplitudeRequest, PyCrossSectionRequest};
use requests::{RequestCore, RequestKeywords};
pub use results::{PyDiagramSet, PyFeynmanDiagramSet, PyPreparedDiagram, PySkeleton};
use specs::{
    BridgesInput, InlineTopology, LoopMomentumBases, LoopsInput, NamingInput, NonNegativeInt,
    NumeratorFields, OnePiInput, OrdersInput, QgrafOptionsInput, RangeInput, RestrictFields,
    TopologyFields, VetoInput,
};
pub use specs::{
    PyAmplitudeOptions, PyCutAmplitude, PyCuts, PyGrouping, PyLoops, PyNaming, PyNumeratorOptions,
    PyOrders, PyRange, PyRestrict, PySelection, PySymmetrize, PyTopologyRules, PyVeto,
};

use crate::amplitude::PyAmplitude;
use crate::display;
use crate::error;
use crate::graph::PyFeynmanDiagram;
use crate::model::{PyModel, PyParticle, PyVertexRule};
use crate::render_settings::PyDiagramStyle;
use feynkit_generator::{
    Bridges, CancellationToken, DiagramGroup, GenerationType, GroupMember, Loops, ModelProcessExt,
    Orders, ParticleSelector, Process, Range, Request, Restrict, Run, TopologyRules,
    VertexSelector, Veto,
};
use feynkit_graph::DiagramId;
use feynkit_model::Model;
use linnet::half_edge::generate::batch::{Hook, HookMask};
use linnet_py::PyClasses;
use linnet_render_py::PyErrExt;
use linnet_render_py::{PyDiagramView, PyRenderSettings};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::Bound;
use pyo3::prelude::IntoPyObject;
use pyo3::prelude::Py;
use pyo3::prelude::PyAnyMethods;
use pyo3::prelude::PyDictMethods;
use pyo3::prelude::PyErr;
use pyo3::prelude::PyModuleMethods;
use pyo3::prelude::PyResult;
use pyo3::prelude::Python;
use pyo3::prelude::pyclass;
use pyo3::prelude::pymethods;
use pyo3::types::{PyAny, PyBool, PyDict, PyModule, PyString, PyTypeMethods};
use pyo3::{Borrowed, FromPyObject, IntoPyObjectExt, PyTraverseError, PyVisit};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::{PyStubType, TypeInfo};
use std::collections::BTreeSet;
use std::fmt::Write;
use std::ops::RangeInclusive;
use std::sync::Arc;
use symbolica::api::python::{ConvertibleToExpression, PythonExpression};

/// Select one model particle by name, signed PDG code, or stable model ID.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> selector = hep.diagram.ParticleSelector.by_name("e-")
/// >>> assert selector.name == "e-"
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ParticleSelector",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PyParticleSelector {
    inner: ParticleSelector,
}

impl From<ParticleSelector> for PyParticleSelector {
    fn from(inner: ParticleSelector) -> Self {
        Self { inner }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyParticleSelector {
    /// Select a particle by its model name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParticleSelector`` class example:
    ///
    /// >>> hep.diagram.ParticleSelector.by_name("e-").name
    /// 'e-'
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Particle name as it appears in the model.
    #[staticmethod]
    fn by_name(name: String) -> Self {
        Self {
            inner: ParticleSelector::Name(name),
        }
    }

    /// Select a particle by its signed PDG code.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParticleSelector`` class example:
    ///
    /// >>> hep.diagram.ParticleSelector.by_pdg(11).pdg
    /// 11
    ///
    /// Parameters
    /// ----------
    /// pdg : int
    ///     Signed PDG code of the particle.
    #[staticmethod]
    fn by_pdg(#[pyo3(from_py_with = extract_pdg_code)] pdg: i64) -> Self {
        Self {
            inner: ParticleSelector::Pdg(pdg),
        }
    }

    /// Return the selected particle name.
    ///
    /// Raises :class:`TypeError` for a PDG selector. Use :attr:`is_name` to
    /// distinguish the selector variants before accessing their payloads.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParticleSelector`` class example:
    ///
    /// >>> assert hep.diagram.ParticleSelector.by_name("e-").name == "e-"
    #[getter]
    fn name(&self) -> PyResult<&str> {
        match &self.inner {
            ParticleSelector::Id { .. } => Err(PyTypeError::new_err(
                "an ID particle selector does not carry a name",
            )),
            ParticleSelector::Name(name) => Ok(name),
            ParticleSelector::Pdg(_) => Err(PyTypeError::new_err(
                "a PDG particle selector does not carry a name",
            )),
        }
    }

    /// Return the selected PDG code.
    ///
    /// Raises :class:`TypeError` for a name selector. Use :attr:`is_pdg` to
    /// distinguish the selector variants before accessing their payloads.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParticleSelector`` class example:
    ///
    /// >>> assert hep.diagram.ParticleSelector.by_pdg(11).pdg == 11
    #[getter]
    fn pdg(&self) -> PyResult<i64> {
        match &self.inner {
            ParticleSelector::Id { .. } | ParticleSelector::Name(_) => Err(PyTypeError::new_err(
                "this particle selector does not carry a PDG code",
            )),
            ParticleSelector::Pdg(pdg) => Ok(*pdg),
        }
    }

    /// Report whether this selector identifies a particle by name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParticleSelector`` class example:
    ///
    /// >>> assert hep.diagram.ParticleSelector.by_name("e-").is_name
    #[getter]
    fn is_name(&self) -> bool {
        matches!(&self.inner, ParticleSelector::Name(_))
    }

    /// Report whether this selector identifies a particle by PDG code.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParticleSelector`` class example:
    ///
    /// >>> assert hep.diagram.ParticleSelector.by_pdg(11).is_pdg
    #[getter]
    fn is_pdg(&self) -> bool {
        matches!(&self.inner, ParticleSelector::Pdg(_))
    }
    /// Whether this selector retains an exact model fingerprint and particle ID.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParticleSelector`` class example:
    ///
    /// >>> model = hep.Model.standard_model()
    /// >>> selector = model.process([model.particle("e-")], []).incoming[0]
    /// >>> assert selector.is_id
    #[getter]
    fn is_id(&self) -> bool {
        matches!(&self.inner, ParticleSelector::Id { .. })
    }
    /// Resolve this selector in a model, validating any stored model identity.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParticleSelector`` class example:
    ///
    /// >>> model = hep.Model.standard_model()
    /// >>> assert selector.resolve(model).pdg_code == 11
    ///
    /// Parameters
    /// ----------
    /// model : Model
    ///     Model in which to resolve and validate the selector.
    fn resolve(&self, model: &PyModel) -> PyResult<PyParticle> {
        let id = self
            .inner
            .resolve(&model.inner)
            .map_err(|e| error::generation(e.into()))?;
        Ok(PyParticle::new(id, model.inner.clone()))
    }

    /// Format the selector as its particle name or signed PDG code.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParticleSelector`` class example:
    ///
    /// >>> str(hep.diagram.ParticleSelector.by_pdg(11))
    /// '11'
    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    /// Return a constructor-style representation of the selector.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParticleSelector`` class example:
    ///
    /// >>> print(hep.diagram.ParticleSelector.by_pdg(11))  # electron selector in a process
    fn __repr__(&self) -> String {
        match &self.inner {
            ParticleSelector::Id { particle, model } => {
                format!("ParticleSelector(<particle#{}@{model}>)", particle.index())
            }
            ParticleSelector::Name(name) => format!("ParticleSelector.by_name('{name}')"),
            ParticleSelector::Pdg(pdg) => format!("ParticleSelector.by_pdg({pdg})"),
        }
    }

    /// Compare with another selector, a particle name, or a PDG code.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParticleSelector`` class example:
    ///
    /// >>> hep.diagram.ParticleSelector.by_pdg(11) == 11
    /// True
    ///
    /// Parameters
    /// ----------
    /// other : object
    ///     Selector, particle-name string, or integer PDG code to compare with.
    fn __eq__(&self, other: &Bound<'_, PyAny>) -> bool {
        if let Ok(other) = other.cast::<Self>() {
            self == other.get()
        } else if let Ok(name) = other.extract::<String>() {
            self.inner == ParticleSelector::Name(name)
        } else {
            other
                .extract::<i64>()
                .is_ok_and(|pdg| self.inner == ParticleSelector::Pdg(pdg))
        }
    }
}

pub(crate) fn extract_pdg_code(value: &Bound<'_, PyAny>) -> PyResult<i64> {
    if value.is_instance_of::<PyBool>() {
        return Err(PyTypeError::new_err(
            "a PDG code must be an integer, not bool",
        ));
    }
    value.extract()
}

#[derive(Clone)]
pub(crate) struct ParticleInput(ParticleSelector);

impl<'a, 'py> FromPyObject<'a, 'py> for ParticleInput {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        if let Ok(particle) = value.cast::<PyParticle>() {
            return Ok(Self(particle.get().selector()));
        }
        // Python bools are ints: True would otherwise select PDG code 1, the down quark.
        if value.is_instance_of::<PyBool>() {
            return Err(PyTypeError::new_err(
                "expected a Particle, particle name or PDG code, not bool",
            ));
        }
        if let Ok(pdg) = value.extract::<i64>() {
            return Ok(Self(ParticleSelector::Pdg(pdg)));
        }
        value
            .extract::<String>()
            .map(|name| Self(ParticleSelector::Name(name)))
            .map_err(|_| {
                PyTypeError::new_err(format!(
                    "expected a Particle, particle name or PDG code, not {}",
                    value
                        .get_type()
                        .name()
                        .map_or_else(|_| "?".into(), |name| name.to_string())
                ))
            })
    }
}

/// A particle selector: a `ParticleSelector`, or anything [`ParticleInput`] accepts. Booleans
/// are rejected rather than read as PDG codes.
pub(crate) enum SelectorInput {
    Particle(ParticleInput),
    Selector(PyParticleSelector),
}

impl<'a, 'py> FromPyObject<'a, 'py> for SelectorInput {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        if let Ok(selector) = value.cast::<PyParticleSelector>() {
            return Ok(Self::Selector(selector.get().clone()));
        }
        value
            .extract::<ParticleInput>()
            .map_err(|error| {
                if value.is_instance_of::<PyBool>() {
                    error
                } else {
                    PyTypeError::new_err(format!(
                        "expected a Particle, ParticleSelector, particle name or PDG code, not {}",
                        value
                            .get_type()
                            .name()
                            .map_or_else(|_| "?".into(), |name| name.to_string())
                    ))
                }
            })
            .map(Self::Particle)
    }
}

#[derive(FromPyObject)]
pub(crate) enum VertexInput {
    Vertex(PyVertexRule),
    Name(String),
}

// PyO3 can extract the concrete pyclass here, but does not implement
// `FromPyObject` for `Box<T>`, so boxing the large variant would break Python input.
#[allow(clippy::large_enum_variant)]
#[derive(FromPyObject)]
pub(crate) enum DiagramSelectionInput {
    Diagram(PyFeynmanDiagram),
    Text(String),
}

impl DiagramSelectionInput {
    fn split(self, ids: &mut Vec<DiagramId>, names: &mut Vec<String>) -> PyResult<()> {
        match self {
            Self::Diagram(diagram) => ids.push(diagram.inner.id().map_err(error::diagram)?),
            // IDs use their displayed width; short hexadecimal names such as D0 stay names.
            Self::Text(text)
                if text.len() == 32 && text.bytes().all(|byte| byte.is_ascii_hexdigit()) =>
            {
                ids.push(text.parse().expect("32 hexadecimal digits"));
            }
            Self::Text(text) => names.push(text),
        }
        Ok(())
    }
}

pub(crate) struct OrderRangeInput<const UNBOUNDED: bool = false> {
    pub(crate) minimum: usize,
    pub(crate) maximum: Option<usize>,
}

impl OrderRangeInput {
    /// The validated finite inclusive interval.
    pub(crate) fn finite(&self) -> RangeInclusive<usize> {
        self.minimum..=self.maximum.expect("finite range input")
    }
}

impl<const UNBOUNDED: bool> Default for OrderRangeInput<UNBOUNDED> {
    fn default() -> Self {
        Self {
            minimum: 0,
            maximum: Some(0),
        }
    }
}

impl<'py, const UNBOUNDED: bool> IntoPyObject<'py> for OrderRangeInput<UNBOUNDED> {
    type Target = PyAny;
    type Output = Bound<'py, PyAny>;
    type Error = PyErr;

    fn into_pyobject(self, py: Python<'py>) -> PyResult<Self::Output> {
        if Some(self.minimum) == self.maximum {
            self.minimum.into_bound_py_any(py)
        } else {
            (self.minimum, self.maximum).into_bound_py_any(py)
        }
    }
}

impl<'a, 'py, const UNBOUNDED: bool> FromPyObject<'a, 'py> for OrderRangeInput<UNBOUNDED> {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        let (minimum, maximum) = PyRange::bounds(&value)?;
        if !UNBOUNDED && maximum.is_none() {
            return Err(PyValueError::new_err(
                "this order requires a finite maximum",
            ));
        }
        if maximum.is_some_and(|maximum| maximum < minimum) {
            return Err(PyValueError::new_err(
                "order bounds must satisfy minimum <= maximum",
            ));
        }
        Ok(Self { minimum, maximum })
    }
}

impl From<SelectorInput> for ParticleSelector {
    fn from(value: SelectorInput) -> Self {
        match value {
            SelectorInput::Particle(particle) => particle.0,
            SelectorInput::Selector(selector) => selector.inner,
        }
    }
}

impl From<VertexInput> for VertexSelector {
    fn from(value: VertexInput) -> Self {
        match value {
            VertexInput::Vertex(vertex) => vertex.selector(),
            VertexInput::Name(name) => Self::Name(name),
        }
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for SelectorInput {
    fn type_input() -> TypeInfo {
        PyParticle::type_input()
            | PyParticleSelector::type_input()
            | String::type_input()
            | i64::type_input()
    }

    fn type_output() -> TypeInfo {
        PyParticle::type_output()
            | PyParticleSelector::type_output()
            | String::type_output()
            | i64::type_output()
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for ParticleInput {
    fn type_input() -> TypeInfo {
        PyParticle::type_input() | String::type_input() | i64::type_input()
    }

    fn type_output() -> TypeInfo {
        PyParticle::type_output() | String::type_output() | i64::type_output()
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for VertexInput {
    fn type_input() -> TypeInfo {
        PyVertexRule::type_input() | String::type_input()
    }

    fn type_output() -> TypeInfo {
        PyVertexRule::type_output() | String::type_output()
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for DiagramSelectionInput {
    fn type_input() -> TypeInfo {
        PyFeynmanDiagram::type_input() | String::type_input()
    }

    fn type_output() -> TypeInfo {
        PyFeynmanDiagram::type_output() | String::type_output()
    }
}

#[cfg(feature = "python-stubs")]
impl<const UNBOUNDED: bool> PyStubType for OrderRangeInput<UNBOUNDED> {
    fn type_input() -> TypeInfo {
        usize::type_input()
            | if UNBOUNDED {
                <(usize, Option<usize>)>::type_input()
            } else {
                <(usize, usize)>::type_input()
            }
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

// Docstrings of the eager `Process` methods whose stubs are overloaded on ``numerators``: the
// runtime method and both stub overloads share one text.

macro_rules! process_generate_diagrams_doc {
    () => {
        "Generate this process's amplitude diagrams and apply the Feynman rules: the usual way
to obtain diagrams.

Returns a ``FeynmanDiagramSet`` of ``FeynmanDiagram`` objects with numerators; pass
``name_prefix=\"D\"`` to name them ``D0``, ``D1``, ... With ``numerators=False`` it returns
the compact ``DiagramSet`` instead, to inspect or select before
``DiagramSet.apply_feynman_rules()``. The keywords describing what to generate are those of
``amplitude_request``: ``process.generate_diagrams(loops=1, one_pi=True)`` equals
``process.amplitude_request(loops=1, one_pi=True).generate_diagrams()``.

Examples
--------
Using the setup in the ``Process`` class example:

>>> diagrams = process.generate_diagrams(loops=0, name_prefix=\"D\")
>>> assert all(diagram.name.startswith(\"D\") for diagram in diagrams)
>>> compact = process.generate_diagrams(loops=0, numerators=False, threads=1)
>>> assert len(compact.apply_feynman_rules()) == len(diagrams)

Parameters
----------
loops, orders, restrict, symmetrize : see ``Process.amplitude_request``
    Loop order, coupling orders, restrictions and external-leg symmetrization.
only_particles, exclude_particles, only_vertices, exclude_vertices : see ``Process.amplitude_request``
    Inline Restrict clauses.
topology, one_pi, amputated, qgraf, bridges, self_loops, zero_flow_edges : see ``Process.amplitude_request``
    Topology rules, or their inline presets and fields.
max_vertices, self_energies, leg_insertions, tadpoles, snails, fermion_loops, factorized_loops : see ``Process.amplitude_request``
    Further inline topology fields.
prune_skeletons, prune_dressings, select : see ``Process.amplitude_request``
    Generation hooks.
numerators : bool
    True (the default) to apply the Feynman rules, False for compact diagrams.
options : NumeratorOptions | None
    Complete numerator settings; requires numerators=True and is mutually exclusive with
    the inline fields below.
prefactor : Expression | None
    Inline NumeratorOptions field: global numerator prefactor.
projector : Expression | None
    Inline NumeratorOptions field: optional numerator projector.
name_prefix : Naming | str | None
    Inline NumeratorOptions field: diagram-name prefix such as ``\"D\"``, or a naming
    policy; None requests no names.
filter_zero_color : bool | None
    Inline NumeratorOptions field: remove diagrams whose color numerator vanishes.
loop_momentum_bases : sequence[tuple[FeynmanDiagram | str, sequence[int]]] | None
    Inline NumeratorOptions field: loop-momentum edges keyed by diagram, ID, or name.
run : Run | None
    Execution settings, cancellation, and progress. Mutually exclusive with threads.
threads : int | None
    Shorthand for ``run=Run(threads=threads)``: positive native worker limit.

Raises
------
TypeError
    For conflicting request keywords as in ``amplitude_request``, if a numerator setting is
    given with numerators=False, if options is combined with an inline field, or run with
    threads.
ValueError
    If qgraf names a QGRAF option without a topology-rule equivalent."
    };
}

macro_rules! process_cross_section_doc {
    () => {
        "Generate this process's cross-section graphs and apply the Feynman rules.

Returns a ``FeynmanDiagramSet`` of forward-scattering graphs with their physical cuts and
numerators; with ``numerators=False`` it returns the compact ``DiagramSet`` instead. The
keywords describing what to generate are those of ``cross_section_request``:
``process.cross_section(loops=1, cuts=...)`` equals
``process.cross_section_request(loops=1, cuts=...).generate_diagrams()``.

Examples
--------
Using the setup in the ``Process`` class example:

>>> one_cut = hep.diagram.Cuts(blobs=1, spectators=0)
>>> graphs = process.cross_section(loops=1, cuts=one_cut, snails=\"all\", name_prefix=\"S\")
>>> compact = process.cross_section(loops=1, cuts=one_cut, snails=\"all\", numerators=False)
>>> assert len(graphs) == len(compact)

Parameters
----------
loops, orders, restrict, cuts, symmetrize : see ``Process.cross_section_request``
    Forward loop order, coupling orders, restrictions, physical cuts and external-leg
    symmetrization.
only_particles, exclude_particles, only_vertices, exclude_vertices : see ``Process.cross_section_request``
    Inline Restrict clauses.
topology, amputated, qgraf, bridges, self_loops, zero_flow_edges : see ``Process.cross_section_request``
    Topology rules, or their inline presets and fields.
max_vertices, self_energies, leg_insertions, tadpoles, snails, fermion_loops, factorized_loops : see ``Process.cross_section_request``
    Further inline topology fields.
prune_skeletons, prune_dressings, select : see ``Process.cross_section_request``
    Generation hooks.
numerators : bool
    True (the default) to apply the Feynman rules, False for compact graphs.
options : NumeratorOptions | None
    Complete numerator settings; requires numerators=True and is mutually exclusive with
    the inline fields below.
prefactor : Expression | None
    Inline NumeratorOptions field: global numerator prefactor.
projector : Expression | None
    Inline NumeratorOptions field: optional numerator projector.
name_prefix : Naming | str | None
    Inline NumeratorOptions field: graph-name prefix such as ``\"S\"``, or a naming policy;
    None requests no names.
filter_zero_color : bool | None
    Inline NumeratorOptions field: remove graphs whose color numerator vanishes.
loop_momentum_bases : sequence[tuple[FeynmanDiagram | str, sequence[int]]] | None
    Inline NumeratorOptions field: loop-momentum edges keyed by graph, ID, or name.
run : Run | None
    Execution settings, cancellation, and progress. Mutually exclusive with threads.
threads : int | None
    Shorthand for ``run=Run(threads=threads)``: positive native worker limit.

Raises
------
TypeError
    For conflicting request keywords as in ``cross_section_request``, if a numerator
    setting is given with numerators=False, if options is combined with an inline field, or
    run with threads.
ValueError
    If qgraf names a QGRAF option without a topology-rule equivalent."
    };
}

/// The incoming and outgoing particles of a scattering process, checked against a model.
///
/// Create a process with ``Model.process``. It fixes only the external particles; each
/// method is named after what it returns:
///
/// - ``generate_diagrams(loops=...)``: a ``FeynmanDiagramSet`` of amplitude diagrams with
///   numerators;
/// - ``amplitude(loops=...)``: their coherent sum, an ``Amplitude``;
/// - ``cross_section(loops=...)``: forward-scattering graphs with physical cuts;
/// - ``amplitude_request(...)`` and ``cross_section_request(...)``: reusable requests to
///   refine, count, explain or generate in stages.
///
/// Pipeline: ``Model -> Process -> FeynmanDiagramSet -> FeynmanDiagram / Amplitude``.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> process = model.process(["e-", "e+"], ["a", "a"])
/// >>> diagrams = process.generate_diagrams(loops=0, name_prefix="D")
/// >>> amplitude = process.amplitude(loops=0)
/// >>> assert process.amplitude_request(loops=0).count().complete
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Process",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyProcess {
    pub(crate) inner: Process,
    model: Arc<Model>,
}

impl PyProcess {
    pub(crate) fn from_model(
        model: &PyModel,
        incoming: Vec<SelectorInput>,
        outgoing: Vec<SelectorInput>,
    ) -> PyResult<Self> {
        let inner = model
            .inner
            .process(
                incoming.into_iter().map(ParticleSelector::from),
                outgoing.into_iter().map(ParticleSelector::from),
            )
            .map_err(error::generation)?;
        inner.validate_in(&model.inner).map_err(error::generation)?;
        Ok(Self {
            inner,
            model: model.inner.clone(),
        })
    }
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyProcess {
    /// Model owning these external states.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> assert process.model.name == model.name
    #[getter]
    fn model(&self) -> PyModel {
        self.model.clone().into()
    }
    /// Incoming particle selectors.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> particles = [selector.resolve(model) for selector in process.incoming]
    #[getter]
    fn incoming(&self) -> Vec<PyParticleSelector> {
        self.inner
            .incoming()
            .iter()
            .cloned()
            .map(Into::into)
            .collect()
    }
    /// Accepted outgoing particle lists.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> states = [[selector.resolve(model).name for selector in state] for state in process.outgoing_alternatives]
    #[getter]
    fn outgoing_alternatives(&self) -> Vec<Vec<PyParticleSelector>> {
        self.inner
            .outgoing_alternatives()
            .iter()
            .map(|s| s.iter().cloned().map(Into::into).collect())
            .collect()
    }
    /// Describe the current value.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> print(process)
    fn __repr__(&self) -> String {
        let names = |s: &[ParticleSelector]| {
            s.iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(", ")
        };
        format!(
            "Process({:?}: [{}] -> {})",
            self.model.name(),
            names(self.inner.incoming()),
            self.inner
                .outgoing_alternatives()
                .iter()
                .map(|s| format!("[{}]", names(s)))
                .collect::<Vec<_>>()
                .join(" | ")
        )
    }
    /// Create a displayable process card pairing the schematic blob with its MathML reaction
    /// and model/PDG/channel metadata. Alternative final states are displayed side by side.
    ///
    /// Notebook HTML renders the split schematic and record card, while ``.to_svg()`` exports
    /// the standalone SVG drawing.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> drawing = process.render()
    /// >>> drawing
    /// >>> svg = drawing.measured(browser="chromium").to_svg()
    ///
    /// Parameters
    /// ----------
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation.
    /// config : RenderSettings or None, optional
    ///     Particle-label, layout and drawing overrides shared with Feynman diagrams.
    #[pyo3(signature = (*, config=None, style=None))]
    fn render(
        &self,
        py: Python<'_>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
    ) -> PyResult<PyDiagramView> {
        let resolve = |state: &[ParticleSelector]| {
            state
                .iter()
                .map(|p| {
                    p.resolve(&self.model)
                        .map_err(|e| error::generation(e.into()))
                })
                .collect::<PyResult<Vec<_>>>()
        };
        let incoming = resolve(self.inner.incoming())?;
        let outgoing = self
            .inner
            .outgoing_alternatives()
            .iter()
            .map(|state| resolve(state))
            .collect::<PyResult<Vec<_>>>()?;
        let view = display::process_view(py, &self.model, &incoming, &outgoing, config, style)?;
        let html =
            display::process_html(&self.model, &incoming, &outgoing).map_err(error::model)?;
        Ok(view.with_html(html))
    }

    /// Measure and display the process schematic in notebook frontends.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(process)
    ///
    /// Select the static output and optional widget through the existing diagram view.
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
        self.render(py, None, None)?
            ._repr_mimebundle_(py, include, exclude)
    }

    /// Return Marimo MIME data with static output and an optional live widget.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> view = process.render()
    /// >>> view  # static output is immediate; an optional widget refines label sizes
    /// >>> snapshot = view.measured(browser="chromium")
    fn _mime_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let view = self.render(py, None, None)?;
        view._mime_(py)
    }

    /// Return a process accepting any of the supplied final states.
    /// Generating amplitudes requires exactly one alternative; cross sections may include an empty
    /// alternative for a vacuum final state.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> process = model.process([11, -11], [22, 22])
    /// >>> inclusive = process.with_final_state_alternatives([[22, 22], [13, -13]])
    ///
    /// Parameters
    /// ----------
    /// alternatives : sequence[sequence[Particle | ParticleSelector | str | int]]
    ///     Allowed outgoing particle lists.
    fn with_final_state_alternatives(
        &self,
        alternatives: Vec<Vec<SelectorInput>>,
    ) -> PyResult<Self> {
        let inner = self
            .inner
            .clone()
            .with_final_state_alternatives(
                alternatives
                    .into_iter()
                    .map(|state| state.into_iter().map(ParticleSelector::from)),
            )
            .map_err(error::process)?;
        inner.validate_in(&self.model).map_err(error::generation)?;
        Ok(Self {
            inner,
            ..self.clone()
        })
    }
    /// Create a reusable request for this process's amplitude diagrams.
    ///
    /// Only ``loops`` is required: ``loops=1`` asks for the one-loop diagrams and
    /// ``loops=(0, 1)`` for trees and one-loop diagrams together. Optionally constrain the
    /// coupling ``orders`` (for example ``{"QED": 2}``), restrict the particles and vertices
    /// (``exclude_particles=["H"]``), or select topologies (``one_pi=True`` for 1PI diagrams,
    /// ``amputated=True``, or QGRAF options such as ``qgraf=["onepi", "nosnail"]``).
    /// A process with no external particles, ``model.process([], [])``, yields vacuum diagrams.
    ///
    /// The restriction and topology keywords build the ``Restrict`` and ``TopologyRules``
    /// that ``restrict=`` and ``topology=`` otherwise take; pass each group in one form only.
    /// Inline topology keywords start from ``TopologyRules.qgraf(qgraf)``, from
    /// ``TopologyRules.amputated()`` for ``amputated=True``, or from ``TopologyRules()``, and
    /// the field keywords override that start.
    ///
    /// Creating the request does no work. Refine it with chained methods such as
    /// ``snails()`` or ``exclude_particles([...])``, each returning a new request, then call
    /// ``generate_diagrams()``, ``amplitude()``, ``count()`` or ``generate()``. For a single
    /// result, ``generate_diagrams()`` and ``amplitude()`` on the process take the same
    /// keywords.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> request = process.amplitude_request(loops=0, orders={"QED": 2})
    /// >>> assert request.count().complete
    /// >>> explicit = process.amplitude_request(loops=hep.diagram.Loops.total(0))
    /// >>> assert repr(request.loops) == repr(explicit.loops)
    /// >>> loop = process.amplitude_request(loops=1, one_pi=True, exclude_particles=["H"])
    /// >>> chained = process.amplitude_request(loops=1).one_pi().exclude_particles(["H"])
    /// >>> assert repr(loop.topology()) == repr(chained.topology()) == repr(hep.diagram.TopologyRules.one_pi())
    ///
    /// Parameters
    /// ----------
    /// loops : Loops | int | tuple[int, int]
    ///     Number of loops, such as ``1``, or an inclusive ``(minimum, maximum)`` range;
    ///     both mean ``Loops.total(...)``. An explicit Loops must count total loops.
    /// orders : Orders | Mapping[str, Range | int | tuple[int, int | None]] or None, optional
    ///     Coupling-order constraints. A mapping such as ``{"QED": 2}`` constrains plain
    ///     orders, exactly as ``Orders(plain=...)``; use Orders for squared orders.
    /// restrict : Restrict or None, optional
    ///     Allowed or excluded particles and vertices, checked against the model. Mutually
    ///     exclusive with the four restriction keywords below.
    /// only_particles : sequence[Particle | ParticleSelector | str | int] or None, optional
    ///     Inline Restrict clause: allowed internal particle species.
    /// exclude_particles : sequence[Particle | ParticleSelector | str | int] or None, optional
    ///     Inline Restrict clause: excluded internal particle species.
    /// only_vertices : sequence[VertexRule | str] or None, optional
    ///     Inline Restrict clause: allowed vertex rules.
    /// exclude_vertices : sequence[VertexRule | str] or None, optional
    ///     Inline Restrict clause: excluded vertex rules.
    /// topology : TopologyRules or None, optional
    ///     Topology rules such as ``TopologyRules.one_pi()``; None keeps every topology.
    ///     Mutually exclusive with the topology keywords below.
    /// one_pi : bool | 'loops' or None, optional
    ///     Inline topology field: True keeps one-particle irreducible (1PI) diagrams at every
    ///     loop order, and ``"loops"`` keeps trees and requires 1PI from one loop on.
    ///     Mutually exclusive with bridges and qgraf.
    /// amputated : bool or None, optional
    ///     Inline topology preset: True starts from ``TopologyRules.amputated()``, vetoing
    ///     self-energy insertions on external legs, tadpoles and snails.
    /// qgraf : str | sequence[str] or None, optional
    ///     Inline topology preset: QGRAF options, as in ``TopologyRules.qgraf``. Mutually
    ///     exclusive with one_pi, amputated and bridges.
    /// bridges : Bridges | 'any' | 'one_pi' | 'one_pi_in_loops' | int or None, optional
    ///     Inline topology field: bridge policy; an int ``n`` means ``Bridges.at_most(n)``.
    /// self_loops : bool or None, optional
    ///     Inline topology field: allow graph edges joining a vertex to itself.
    /// zero_flow_edges : bool or None, optional
    ///     Inline topology field: allow edges carrying identically zero momentum.
    /// max_vertices : int or None, optional
    ///     Inline topology field: upper bound on the number of internal vertices.
    /// self_energies : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    ///     Inline topology field: veto of self-energy insertions on external legs whose loop
    ///     carries the leg momentum, as GammaLoop's ``--filter-selfenergies``.
    /// leg_insertions : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    ///     Inline topology field: veto of every loop insertion on an external leg, snails and
    ///     tadpoles cut off with the leg included, as QGRAF's ``onshell``.
    /// tadpoles : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    ///     Inline topology field: tadpole veto.
    /// snails : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    ///     Inline topology field: snail veto.
    /// fermion_loops : Range | int | tuple[int, int | None] or None, optional
    ///     Inline topology field: allowed number of closed fermion loops.
    /// factorized_loops : Range | int | tuple[int, int | None] or None, optional
    ///     Inline topology field: allowed number of factorized loops.
    /// symmetrize : Symmetrize or None, optional
    ///     Symmetrize over permutations of the external legs; off by default.
    /// prune_skeletons : Callable[[SkeletonView], bool] or None, optional
    ///     Called on partial particle-agnostic topologies while they grow; return False to
    ///     prune the topology and every diagram grown from it. Same as
    ///     ``AmplitudeRequest.prune_skeletons``.
    /// prune_dressings : Callable[[DressingView], bool] or None, optional
    ///     Called on partial particle assignments; return False to prune the assignment and
    ///     every refinement. Same as ``AmplitudeRequest.prune_dressings``.
    /// select : Callable[[GenerationDiagramView], bool] or None, optional
    ///     Called once on every complete diagram; return False to drop it. Same as
    ///     ``AmplitudeRequest.select``.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If restrict or topology is combined with any non-None keyword of its group
    ///     (including ``amputated=False`` or ``one_pi=False``), if one_pi is combined with
    ///     bridges, or if qgraf is combined with one_pi, amputated or bridges.
    /// ValueError
    ///     If qgraf names a QGRAF option without a topology-rule equivalent.
    #[pyo3(signature=(*, loops, orders=None, restrict=None, only_particles=None, exclude_particles=None, only_vertices=None, exclude_vertices=None, topology=None, one_pi=None, amputated=None, qgraf=None, bridges=None, self_loops=None, zero_flow_edges=None, max_vertices=None, self_energies=None, leg_insertions=None, tadpoles=None, snails=None, fermion_loops=None, factorized_loops=None, symmetrize=None, prune_skeletons=None, prune_dressings=None, select=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python accepts the Restrict and TopologyRules fields as keyword-only arguments"
    )]
    fn amplitude_request(
        &self,
        loops: LoopsInput,
        orders: Option<OrdersInput>,
        restrict: Option<&PyRestrict>,
        only_particles: Option<Vec<SelectorInput>>,
        exclude_particles: Option<Vec<SelectorInput>>,
        only_vertices: Option<Vec<VertexInput>>,
        exclude_vertices: Option<Vec<VertexInput>>,
        topology: Option<&PyTopologyRules>,
        one_pi: Option<OnePiInput>,
        amputated: Option<bool>,
        qgraf: Option<QgrafOptionsInput>,
        bridges: Option<BridgesInput>,
        self_loops: Option<bool>,
        zero_flow_edges: Option<bool>,
        max_vertices: Option<NonNegativeInt>,
        self_energies: Option<VetoInput>,
        leg_insertions: Option<VetoInput>,
        tadpoles: Option<VetoInput>,
        snails: Option<VetoInput>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
        symmetrize: Option<&PySymmetrize>,
        prune_skeletons: Option<SkeletonPredicate>,
        prune_dressings: Option<DressingPredicate>,
        select: Option<DiagramPredicate>,
    ) -> PyResult<PyAmplitudeRequest> {
        let keywords = RequestKeywords {
            orders,
            restrict,
            restrict_fields: RestrictFields {
                only_particles,
                exclude_particles,
                only_vertices,
                exclude_vertices,
            },
            topology,
            inline_topology: InlineTopology {
                amputated,
                qgraf,
                fields: TopologyFields {
                    one_pi,
                    bridges,
                    self_loops,
                    zero_flow_edges,
                    max_vertices,
                    self_energies,
                    leg_insertions,
                    tadpoles,
                    snails,
                    fermion_loops,
                    factorized_loops,
                },
            },
            cuts: None,
            symmetrize,
            prune_skeletons,
            prune_dressings,
            select,
        };
        let request = Request::amplitude(self.inner.clone(), loops.into_loops(Loops::total));
        RequestCore::new(Arc::clone(&self.model), request, keywords).map(Into::into)
    }

    #[doc = process_generate_diagrams_doc!()]
    #[gen_stub(skip)]
    #[pyo3(signature=(*, loops, orders=None, restrict=None, only_particles=None, exclude_particles=None, only_vertices=None, exclude_vertices=None, topology=None, one_pi=None, amputated=None, qgraf=None, bridges=None, self_loops=None, zero_flow_edges=None, max_vertices=None, self_energies=None, leg_insertions=None, tadpoles=None, snails=None, fermion_loops=None, factorized_loops=None, symmetrize=None, prune_skeletons=None, prune_dressings=None, select=None, numerators=true, options=None, prefactor=None, projector=None, name_prefix=None, filter_zero_color=None, loop_momentum_bases=None, run=None, threads=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python accepts the request and NumeratorOptions fields as keyword-only arguments"
    )]
    fn generate_diagrams(
        &self,
        py: Python<'_>,
        loops: LoopsInput,
        orders: Option<OrdersInput>,
        restrict: Option<&PyRestrict>,
        only_particles: Option<Vec<SelectorInput>>,
        exclude_particles: Option<Vec<SelectorInput>>,
        only_vertices: Option<Vec<VertexInput>>,
        exclude_vertices: Option<Vec<VertexInput>>,
        topology: Option<&PyTopologyRules>,
        one_pi: Option<OnePiInput>,
        amputated: Option<bool>,
        qgraf: Option<QgrafOptionsInput>,
        bridges: Option<BridgesInput>,
        self_loops: Option<bool>,
        zero_flow_edges: Option<bool>,
        max_vertices: Option<NonNegativeInt>,
        self_energies: Option<VetoInput>,
        leg_insertions: Option<VetoInput>,
        tadpoles: Option<VetoInput>,
        snails: Option<VetoInput>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
        symmetrize: Option<&PySymmetrize>,
        prune_skeletons: Option<SkeletonPredicate>,
        prune_dressings: Option<DressingPredicate>,
        select: Option<DiagramPredicate>,
        numerators: bool,
        options: Option<&PyNumeratorOptions>,
        prefactor: Option<PythonExpression>,
        projector: Option<PythonExpression>,
        name_prefix: Option<NamingInput>,
        filter_zero_color: Option<bool>,
        loop_momentum_bases: Option<LoopMomentumBases>,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<Py<PyAny>> {
        let request = self.amplitude_request(
            loops,
            orders,
            restrict,
            only_particles,
            exclude_particles,
            only_vertices,
            exclude_vertices,
            topology,
            one_pi,
            amputated,
            qgraf,
            bridges,
            self_loops,
            zero_flow_edges,
            max_vertices,
            self_energies,
            leg_insertions,
            tadpoles,
            snails,
            fermion_loops,
            factorized_loops,
            symmetrize,
            prune_skeletons,
            prune_dressings,
            select,
        )?;
        let fields = NumeratorFields {
            prefactor,
            projector,
            name_prefix,
            filter_zero_color,
            loop_momentum_bases,
        };
        request
            .core
            .generate(py, numerators, options, fields, run, threads)
    }

    /// Generate this process's amplitude diagrams, apply the Feynman rules and sum them
    /// coherently into an ``Amplitude``.
    ///
    /// Equal to ``amplitude_request(...).amplitude(...)``, or to
    /// ``generate_diagrams(...).to_amplitude(...)`` under one Run. The keywords describing
    /// what to generate are those of ``amplitude_request``; amplitude settings go either in
    /// ``amplitude_options=AmplitudeOptions(...)`` or inline as ``dimension=`` and ``real=``,
    /// and numerator settings as in ``generate_diagrams``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> amplitude = process.amplitude(loops=0)
    /// >>> squared = amplitude.squared()
    /// >>> in_four = process.amplitude(loops=0, orders={"QED": 2}, dimension=4, name_prefix="D")
    ///
    /// Parameters
    /// ----------
    /// loops, orders, restrict, symmetrize : see ``Process.amplitude_request``
    ///     Loop order, coupling orders, restrictions and external-leg symmetrization.
    /// only_particles, exclude_particles, only_vertices, exclude_vertices : see ``Process.amplitude_request``
    ///     Inline Restrict clauses.
    /// topology, one_pi, amputated, qgraf, bridges, self_loops, zero_flow_edges : see ``Process.amplitude_request``
    ///     Topology rules, or their inline presets and fields.
    /// max_vertices, self_energies, leg_insertions, tadpoles, snails, fermion_loops, factorized_loops : see ``Process.amplitude_request``
    ///     Further inline topology fields.
    /// prune_skeletons, prune_dressings, select : see ``Process.amplitude_request``
    ///     Generation hooks.
    /// dimension : Expression | int | str | None
    ///     Inline AmplitudeOptions field: Lorentz dimension; None keeps the default.
    /// real : sequence[Expression] | None
    ///     Inline AmplitudeOptions field: additional expressions treated as real under
    ///     complex conjugation.
    /// amplitude_options : AmplitudeOptions | None
    ///     Complete amplitude settings; mutually exclusive with dimension and real.
    /// options : NumeratorOptions | None
    ///     Complete numerator settings; mutually exclusive with the inline fields below.
    /// prefactor : Expression | None
    ///     Inline NumeratorOptions field: global numerator prefactor.
    /// projector : Expression | None
    ///     Inline NumeratorOptions field: optional numerator projector.
    /// name_prefix : Naming | str | None
    ///     Inline NumeratorOptions field: diagram-name prefix such as ``"D"``, or a naming
    ///     policy; None requests no names.
    /// filter_zero_color : bool | None
    ///     Inline NumeratorOptions field: remove diagrams whose color numerator vanishes.
    /// loop_momentum_bases : sequence[tuple[FeynmanDiagram | str, sequence[int]]] | None
    ///     Inline NumeratorOptions field: loop-momentum edges keyed by diagram, ID, or name.
    /// run : Run | None
    ///     Execution settings, cancellation, and progress. Mutually exclusive with threads.
    /// threads : int | None
    ///     Shorthand for ``run=Run(threads=threads)``: positive native worker limit.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     For conflicting request keywords as in ``amplitude_request``, or if
    ///     amplitude_options is combined with dimension or real, options with an inline
    ///     NumeratorOptions field, or run with threads.
    /// ValueError
    ///     If qgraf names a QGRAF option without a topology-rule equivalent.
    #[pyo3(signature=(*, loops, orders=None, restrict=None, only_particles=None, exclude_particles=None, only_vertices=None, exclude_vertices=None, topology=None, one_pi=None, amputated=None, qgraf=None, bridges=None, self_loops=None, zero_flow_edges=None, max_vertices=None, self_energies=None, leg_insertions=None, tadpoles=None, snails=None, fermion_loops=None, factorized_loops=None, symmetrize=None, prune_skeletons=None, prune_dressings=None, select=None, dimension=None, real=None, amplitude_options=None, options=None, prefactor=None, projector=None, name_prefix=None, filter_zero_color=None, loop_momentum_bases=None, run=None, threads=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python accepts the request, AmplitudeOptions and NumeratorOptions fields as keyword-only arguments"
    )]
    fn amplitude(
        &self,
        py: Python<'_>,
        loops: LoopsInput,
        orders: Option<OrdersInput>,
        restrict: Option<&PyRestrict>,
        only_particles: Option<Vec<SelectorInput>>,
        exclude_particles: Option<Vec<SelectorInput>>,
        only_vertices: Option<Vec<VertexInput>>,
        exclude_vertices: Option<Vec<VertexInput>>,
        topology: Option<&PyTopologyRules>,
        one_pi: Option<OnePiInput>,
        amputated: Option<bool>,
        qgraf: Option<QgrafOptionsInput>,
        bridges: Option<BridgesInput>,
        self_loops: Option<bool>,
        zero_flow_edges: Option<bool>,
        max_vertices: Option<NonNegativeInt>,
        self_energies: Option<VetoInput>,
        leg_insertions: Option<VetoInput>,
        tadpoles: Option<VetoInput>,
        snails: Option<VetoInput>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
        symmetrize: Option<&PySymmetrize>,
        prune_skeletons: Option<SkeletonPredicate>,
        prune_dressings: Option<DressingPredicate>,
        select: Option<DiagramPredicate>,
        dimension: Option<ConvertibleToExpression>,
        real: Option<Vec<PythonExpression>>,
        amplitude_options: Option<&PyAmplitudeOptions>,
        options: Option<&PyNumeratorOptions>,
        prefactor: Option<PythonExpression>,
        projector: Option<PythonExpression>,
        name_prefix: Option<NamingInput>,
        filter_zero_color: Option<bool>,
        loop_momentum_bases: Option<LoopMomentumBases>,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<PyAmplitude> {
        let amplitude_options = PyAmplitudeOptions::resolve(amplitude_options, dimension, real)?;
        let request = self.amplitude_request(
            loops,
            orders,
            restrict,
            only_particles,
            exclude_particles,
            only_vertices,
            exclude_vertices,
            topology,
            one_pi,
            amputated,
            qgraf,
            bridges,
            self_loops,
            zero_flow_edges,
            max_vertices,
            self_energies,
            leg_insertions,
            tadpoles,
            snails,
            fermion_loops,
            factorized_loops,
            symmetrize,
            prune_skeletons,
            prune_dressings,
            select,
        )?;
        let fields = NumeratorFields {
            prefactor,
            projector,
            name_prefix,
            filter_zero_color,
            loop_momentum_bases,
        };
        request
            .core
            .amplitude(py, amplitude_options, options, fields, run, threads)
    }

    /// Create a reusable request for this process's cross-section graphs.
    ///
    /// Each generated forward-scattering graph glues an amplitude to a conjugate amplitude,
    /// and its physical cuts (Cutkosky cuts through the final state) are enumerated as well.
    /// ``loops`` counts the loops of the whole forward graph, so a two-particle final state
    /// starts at ``loops=1`` at tree level and each further order adds real and virtual
    /// corrections. ``cuts`` restricts which cuts are kept; the other keywords match
    /// ``amplitude_request``.
    ///
    /// There is no ``one_pi=`` keyword: the forward graph of a two-particle final state
    /// already contains a loop at tree level, and a 1PI requirement removes its physical
    /// s-channel bridges. Pass ``bridges=`` or ``topology=`` to bound bridges deliberately.
    ///
    /// Creating the request does no work. Refine it with chained methods such as
    /// ``cuts(...)`` or ``snails()``, then call ``generate_diagrams()``, ``count()`` or
    /// ``generate()``; ``Process.cross_section`` takes the same keywords for a single result.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> forward = process.cross_section_request(loops=1, cuts=hep.diagram.Cuts(blobs=1, spectators=0))
    /// >>> compact = forward.generate()
    /// >>> explicit = process.cross_section_request(loops=hep.diagram.Loops.forward(1),
    /// ...     cuts=hep.diagram.Cuts(blobs=hep.diagram.Range.exact(1), spectators=hep.diagram.Range.exact(0)))
    /// >>> assert repr(forward.loops) == repr(explicit.loops)
    /// >>> photons = process.cross_section_request(loops=1, only_particles=["e-", "a"], snails="all")
    /// >>> assert photons.topology().snails.enabled()
    ///
    /// Parameters
    /// ----------
    /// loops : Loops | int | tuple[int, int]
    ///     Number of loops of the forward graph, or an inclusive ``(minimum, maximum)``
    ///     range; both mean ``Loops.forward(...)``. An explicit Loops must be forward.
    /// orders : Orders | Mapping[str, Range | int | tuple[int, int | None]] or None, optional
    ///     Plain, squared, and perturbative coupling-order constraints. A mapping such as
    ///     ``{"QED": 2}`` constrains plain orders, exactly as ``Orders(plain=...)``.
    /// restrict : Restrict or None, optional
    ///     Allowed or excluded particles and vertices, checked against the model. Mutually
    ///     exclusive with the four restriction keywords below.
    /// only_particles : sequence[Particle | ParticleSelector | str | int] or None, optional
    ///     Inline Restrict clause: allowed internal particle species.
    /// exclude_particles : sequence[Particle | ParticleSelector | str | int] or None, optional
    ///     Inline Restrict clause: excluded internal particle species.
    /// only_vertices : sequence[VertexRule | str] or None, optional
    ///     Inline Restrict clause: allowed vertex rules.
    /// exclude_vertices : sequence[VertexRule | str] or None, optional
    ///     Inline Restrict clause: excluded vertex rules.
    /// topology : TopologyRules or None, optional
    ///     Topology rules for the forward graphs; None keeps every topology. Mutually
    ///     exclusive with the topology keywords below.
    /// amputated : bool or None, optional
    ///     Inline topology preset: True starts from ``TopologyRules.amputated()``.
    /// qgraf : str | sequence[str] or None, optional
    ///     Inline topology preset: QGRAF options, as in ``TopologyRules.qgraf``. Mutually
    ///     exclusive with amputated and bridges.
    /// bridges : Bridges | 'any' | 'one_pi' | 'one_pi_in_loops' | int or None, optional
    ///     Inline topology field: bridge policy of the forward graphs; an int ``n`` means
    ///     ``Bridges.at_most(n)``.
    /// self_loops : bool or None, optional
    ///     Inline topology field: allow graph edges joining a vertex to itself.
    /// zero_flow_edges : bool or None, optional
    ///     Inline topology field: allow edges carrying identically zero momentum.
    /// max_vertices : int or None, optional
    ///     Inline topology field: upper bound on the number of internal vertices.
    /// self_energies : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    ///     Inline topology field: veto of self-energy insertions on external legs whose loop
    ///     carries the leg momentum, as GammaLoop's ``--filter-selfenergies``.
    /// leg_insertions : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    ///     Inline topology field: veto of every loop insertion on an external leg, snails and
    ///     tadpoles cut off with the leg included, as QGRAF's ``onshell``.
    /// tadpoles : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    ///     Inline topology field: tadpole veto.
    /// snails : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    ///     Inline topology field: snail veto.
    /// fermion_loops : Range | int | tuple[int, int | None] or None, optional
    ///     Inline topology field: allowed number of closed fermion loops.
    /// factorized_loops : Range | int | tuple[int, int | None] or None, optional
    ///     Inline topology field: allowed number of factorized loops.
    /// cuts : Cuts or None, optional
    ///     Which physical cuts to keep; blobs and spectators are unrestricted by default.
    /// symmetrize : Symmetrize or None, optional
    ///     Symmetrize over permutations of the external legs; off by default.
    /// prune_skeletons : Callable[[SkeletonView], bool] or None, optional
    ///     Called on partial particle-agnostic topologies while they grow; return False to
    ///     prune the topology and every diagram grown from it. Same as
    ///     ``CrossSectionRequest.prune_skeletons``.
    /// prune_dressings : Callable[[DressingView], bool] or None, optional
    ///     Called on partial particle assignments; return False to prune the assignment and
    ///     every refinement. Same as ``CrossSectionRequest.prune_dressings``.
    /// select : Callable[[GenerationDiagramView], bool] or None, optional
    ///     Called once on every complete diagram; return False to drop it. Same as
    ///     ``CrossSectionRequest.select``.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If restrict or topology is combined with any non-None keyword of its group
    ///     (including ``amputated=False``), or if qgraf is combined with amputated or bridges.
    /// ValueError
    ///     If qgraf names a QGRAF option without a topology-rule equivalent.
    #[pyo3(signature=(*, loops, orders=None, restrict=None, only_particles=None, exclude_particles=None, only_vertices=None, exclude_vertices=None, topology=None, amputated=None, qgraf=None, bridges=None, self_loops=None, zero_flow_edges=None, max_vertices=None, self_energies=None, leg_insertions=None, tadpoles=None, snails=None, fermion_loops=None, factorized_loops=None, cuts=None, symmetrize=None, prune_skeletons=None, prune_dressings=None, select=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python accepts the Restrict and TopologyRules fields as keyword-only arguments"
    )]
    fn cross_section_request(
        &self,
        loops: LoopsInput,
        orders: Option<OrdersInput>,
        restrict: Option<&PyRestrict>,
        only_particles: Option<Vec<SelectorInput>>,
        exclude_particles: Option<Vec<SelectorInput>>,
        only_vertices: Option<Vec<VertexInput>>,
        exclude_vertices: Option<Vec<VertexInput>>,
        topology: Option<&PyTopologyRules>,
        amputated: Option<bool>,
        qgraf: Option<QgrafOptionsInput>,
        bridges: Option<BridgesInput>,
        self_loops: Option<bool>,
        zero_flow_edges: Option<bool>,
        max_vertices: Option<NonNegativeInt>,
        self_energies: Option<VetoInput>,
        leg_insertions: Option<VetoInput>,
        tadpoles: Option<VetoInput>,
        snails: Option<VetoInput>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
        cuts: Option<&PyCuts>,
        symmetrize: Option<&PySymmetrize>,
        prune_skeletons: Option<SkeletonPredicate>,
        prune_dressings: Option<DressingPredicate>,
        select: Option<DiagramPredicate>,
    ) -> PyResult<PyCrossSectionRequest> {
        let keywords = RequestKeywords {
            orders,
            restrict,
            restrict_fields: RestrictFields {
                only_particles,
                exclude_particles,
                only_vertices,
                exclude_vertices,
            },
            topology,
            inline_topology: InlineTopology {
                amputated,
                qgraf,
                fields: TopologyFields {
                    one_pi: None,
                    bridges,
                    self_loops,
                    zero_flow_edges,
                    max_vertices,
                    self_energies,
                    leg_insertions,
                    tadpoles,
                    snails,
                    fermion_loops,
                    factorized_loops,
                },
            },
            cuts,
            symmetrize,
            prune_skeletons,
            prune_dressings,
            select,
        };
        let request = Request::cross_section(self.inner.clone(), loops.into_loops(Loops::forward));
        RequestCore::new(Arc::clone(&self.model), request, keywords).map(Into::into)
    }

    #[doc = process_cross_section_doc!()]
    #[gen_stub(skip)]
    #[pyo3(signature=(*, loops, orders=None, restrict=None, only_particles=None, exclude_particles=None, only_vertices=None, exclude_vertices=None, topology=None, amputated=None, qgraf=None, bridges=None, self_loops=None, zero_flow_edges=None, max_vertices=None, self_energies=None, leg_insertions=None, tadpoles=None, snails=None, fermion_loops=None, factorized_loops=None, cuts=None, symmetrize=None, prune_skeletons=None, prune_dressings=None, select=None, numerators=true, options=None, prefactor=None, projector=None, name_prefix=None, filter_zero_color=None, loop_momentum_bases=None, run=None, threads=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python accepts the request and NumeratorOptions fields as keyword-only arguments"
    )]
    fn cross_section(
        &self,
        py: Python<'_>,
        loops: LoopsInput,
        orders: Option<OrdersInput>,
        restrict: Option<&PyRestrict>,
        only_particles: Option<Vec<SelectorInput>>,
        exclude_particles: Option<Vec<SelectorInput>>,
        only_vertices: Option<Vec<VertexInput>>,
        exclude_vertices: Option<Vec<VertexInput>>,
        topology: Option<&PyTopologyRules>,
        amputated: Option<bool>,
        qgraf: Option<QgrafOptionsInput>,
        bridges: Option<BridgesInput>,
        self_loops: Option<bool>,
        zero_flow_edges: Option<bool>,
        max_vertices: Option<NonNegativeInt>,
        self_energies: Option<VetoInput>,
        leg_insertions: Option<VetoInput>,
        tadpoles: Option<VetoInput>,
        snails: Option<VetoInput>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
        cuts: Option<&PyCuts>,
        symmetrize: Option<&PySymmetrize>,
        prune_skeletons: Option<SkeletonPredicate>,
        prune_dressings: Option<DressingPredicate>,
        select: Option<DiagramPredicate>,
        numerators: bool,
        options: Option<&PyNumeratorOptions>,
        prefactor: Option<PythonExpression>,
        projector: Option<PythonExpression>,
        name_prefix: Option<NamingInput>,
        filter_zero_color: Option<bool>,
        loop_momentum_bases: Option<LoopMomentumBases>,
        run: Option<&PyRun>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<Py<PyAny>> {
        let request = self.cross_section_request(
            loops,
            orders,
            restrict,
            only_particles,
            exclude_particles,
            only_vertices,
            exclude_vertices,
            topology,
            amputated,
            qgraf,
            bridges,
            self_loops,
            zero_flow_edges,
            max_vertices,
            self_energies,
            leg_insertions,
            tadpoles,
            snails,
            fermion_loops,
            factorized_loops,
            cuts,
            symmetrize,
            prune_skeletons,
            prune_dressings,
            select,
        )?;
        let fields = NumeratorFields {
            prefactor,
            projector,
            name_prefix,
            filter_zero_color,
            loop_momentum_bases,
        };
        request
            .core
            .generate(py, numerators, options, fields, run, threads)
    }
}

// Typed overloads of the eager methods whose result depends on ``numerators``.
#[cfg(feature = "python-stubs")]
submit_overloads!(
    PyProcess,
    [
        stub_overload!(
            "generate_diagrams",
            process_generate_diagrams_doc!(),
            PyFeynmanDiagramSet,
            amplitude_request_stub_params!(
                stub_param!(KeywordOnly numerators: Literal<true> = "True"),
                stub_param!(KeywordOnly options: Option<PyNumeratorOptions> = "None"),
                stub_param!(KeywordOnly prefactor: Option<PythonExpression> = "None"),
                stub_param!(KeywordOnly projector: Option<PythonExpression> = "None"),
                stub_param!(KeywordOnly name_prefix: Option<NamingInput> = "None"),
                stub_param!(KeywordOnly filter_zero_color: Option<bool> = "None"),
                stub_param!(KeywordOnly loop_momentum_bases: Option<LoopMomentumBases> = "None"),
                stub_param!(KeywordOnly run: Option<PyRun> = "None"),
                stub_param!(KeywordOnly threads: Option<NonNegativeInt> = "None"),
            ),
        ),
        stub_overload!(
            "generate_diagrams",
            process_generate_diagrams_doc!(),
            PyDiagramSet,
            amplitude_request_stub_params!(
                stub_param!(KeywordOnly numerators: Literal<false>),
                stub_param!(KeywordOnly options: NoneArgument = "None"),
                stub_param!(KeywordOnly prefactor: NoneArgument = "None"),
                stub_param!(KeywordOnly projector: NoneArgument = "None"),
                stub_param!(KeywordOnly name_prefix: NoneArgument = "None"),
                stub_param!(KeywordOnly filter_zero_color: NoneArgument = "None"),
                stub_param!(KeywordOnly loop_momentum_bases: NoneArgument = "None"),
                stub_param!(KeywordOnly run: Option<PyRun> = "None"),
                stub_param!(KeywordOnly threads: Option<NonNegativeInt> = "None"),
            ),
        ),
        stub_overload!(
            "cross_section",
            process_cross_section_doc!(),
            PyFeynmanDiagramSet,
            cross_section_request_stub_params!(
                stub_param!(KeywordOnly numerators: Literal<true> = "True"),
                stub_param!(KeywordOnly options: Option<PyNumeratorOptions> = "None"),
                stub_param!(KeywordOnly prefactor: Option<PythonExpression> = "None"),
                stub_param!(KeywordOnly projector: Option<PythonExpression> = "None"),
                stub_param!(KeywordOnly name_prefix: Option<NamingInput> = "None"),
                stub_param!(KeywordOnly filter_zero_color: Option<bool> = "None"),
                stub_param!(KeywordOnly loop_momentum_bases: Option<LoopMomentumBases> = "None"),
                stub_param!(KeywordOnly run: Option<PyRun> = "None"),
                stub_param!(KeywordOnly threads: Option<NonNegativeInt> = "None"),
            ),
        ),
        stub_overload!(
            "cross_section",
            process_cross_section_doc!(),
            PyDiagramSet,
            cross_section_request_stub_params!(
                stub_param!(KeywordOnly numerators: Literal<false>),
                stub_param!(KeywordOnly options: NoneArgument = "None"),
                stub_param!(KeywordOnly prefactor: NoneArgument = "None"),
                stub_param!(KeywordOnly projector: NoneArgument = "None"),
                stub_param!(KeywordOnly name_prefix: NoneArgument = "None"),
                stub_param!(KeywordOnly filter_zero_color: NoneArgument = "None"),
                stub_param!(KeywordOnly loop_momentum_bases: NoneArgument = "None"),
                stub_param!(KeywordOnly run: Option<PyRun> = "None"),
                stub_param!(KeywordOnly threads: Option<NonNegativeInt> = "None"),
            ),
        ),
    ]
);

// Request summary: sits flush in the notebook cell without a separate outer card
// border, sharing Spenso's soft borderless tiles and blue accent tokens.
const REQUEST_CSS: &str = concat!(
    ".feynkit-request{container-type:inline-size;max-width:100%;padding:.35rem 0;color:inherit;",
    "--fk-accent:#245b91;--fk-selected:color-mix(in srgb,#245b91 12%,transparent);",
    "--fk-soft:color-mix(in srgb,currentColor 4.5%,transparent);",
    "--fk-line:color-mix(in srgb,currentColor 14%,transparent)}",
    "@media(prefers-color-scheme:dark){.feynkit-request{--fk-accent:#a4cdf7;",
    "--fk-selected:color-mix(in srgb,#a4cdf7 16%,transparent)}}",
    ":is(.dark,[data-theme=\"dark\"],[data-jp-theme-light=\"false\"]) .feynkit-request{",
    "--fk-accent:#a4cdf7;--fk-selected:color-mix(in srgb,#a4cdf7 16%,transparent)}",
    ":is(.light,[data-theme=\"light\"],[data-jp-theme-light=\"true\"]) .feynkit-request{",
    "--fk-accent:#245b91;--fk-selected:color-mix(in srgb,#245b91 12%,transparent)}",
    ".feynkit-request .fk-req-card{display:grid;gap:.6rem;min-width:0;padding:0;box-sizing:border-box;",
    "border:0;background:transparent}",
    ".feynkit-request .fk-req-head{display:flex;flex-wrap:wrap;align-items:baseline;gap:.25rem .7rem;min-width:0}",
    ".feynkit-request .fk-req-reaction{min-width:0;max-width:100%;overflow-x:auto}",
    ".feynkit-request .fk-req-reaction math{font-size:1.08rem;color:inherit}",
    ".feynkit-request .fk-req-stage{padding:.1rem .55rem;border-radius:6px;font-size:.78em;font-weight:600;",
    "border:0;background:var(--fk-selected);color:var(--fk-accent)}",
    ".feynkit-request .fk-req-chips,.feynkit-request .fk-req-topology{display:flex;flex-wrap:wrap;gap:.4rem;",
    "align-items:center;min-width:0}",
    ".feynkit-request .fk-req-chip{display:inline-flex;align-items:baseline;gap:.4em;min-width:0;max-width:100%;",
    "padding:.2rem .55rem;box-sizing:border-box;border-radius:6px;font-size:.85em;",
    "border:1px solid transparent;background:var(--fk-soft);overflow-wrap:anywhere}",
    ".feynkit-request .fk-req-chip[data-tone=\"hook\"]{border-style:dashed;border-color:var(--fk-line)}",
    ".feynkit-request .fk-req-key{font-size:.85em;opacity:.65;white-space:nowrap}",
    ".feynkit-request .fk-req-rule{display:inline-flex;align-items:center;gap:.45rem;",
    "padding:.3rem .65rem .3rem .45rem;border-radius:6px;font-size:.82em;line-height:1.25;",
    "border:1px solid transparent;background:var(--fk-soft)}",
    ".feynkit-request .fk-req-rule svg{flex:none;width:28px;height:18px;overflow:visible}",
    ".feynkit-request .fk-req-rule-text{display:flex;flex-direction:column}",
    ".feynkit-request .fk-req-rule-name{font-weight:600}",
    ".feynkit-request .fk-req-rule-state{opacity:.65}",
    ".feynkit-request .fk-req-rule[data-state=\"allowed\"]{border-style:dashed;",
    "border-color:var(--fk-line);background:transparent}",
    ".feynkit-request .fk-req-rule[data-state=\"allowed\"] .fk-req-rule-name{font-weight:500}",
    ".feynkit-request .fk-req-rule[data-state=\"allowed\"] svg{opacity:.55}",
    ".feynkit-request .fk-req-badge{padding:.15rem .55rem;border-radius:6px;font-size:.78em;font-weight:600;",
    "letter-spacing:.02em;border:0;background:var(--fk-selected);color:var(--fk-accent)}",
    ".feynkit-request code{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;",
    "font-size:.9em;background:none;color:inherit;padding:0}",
);

/// Inner strokes of the 28×18 topology glyphs, in `currentColor`.
const SELF_ENERGY_GLYPH: &str = r#"<path d="M1 9H8.5M19.5 9H27"/><circle cx="14" cy="9" r="5.5"/>"#;
const TADPOLE_GLYPH: &str = r#"<path d="M1 14H27M14 14V10"/><circle cx="14" cy="6" r="4"/>"#;
const SNAIL_GLYPH: &str = concat!(
    r#"<path d="M1 15H27"/><circle cx="14" cy="9" r="6"/>"#,
    r#"<circle cx="14" cy="15" r="1.4" fill="currentColor" stroke="none"/>"#,
);

/// `7`, `2..=4`, `2..`, or `unrestricted`; a crossed range reads as empty.
fn range_text(range: Range) -> String {
    match range.bounds() {
        (0, None) => "unrestricted".to_owned(),
        (min, Some(max)) if min == max => min.to_string(),
        (min, Some(max)) if min > max => format!("empty ({min}..={max})"),
        (min, Some(max)) => format!("{min}..={max}"),
        (min, None) => format!("{min}.."),
    }
}

/// `QCD = 7`, `QCD ≤ 4`, `QCD ≥ 2`, or `QCD ∈ 2..=4`.
fn order_text(name: &str, range: Range) -> String {
    match range.bounds() {
        (0, None) => format!("{name} unrestricted"),
        (min, Some(max)) if min == max => format!("{name} = {min}"),
        (0, Some(max)) => format!("{name} \u{2264} {max}"),
        (min, None) => format!("{name} \u{2265} {min}"),
        _ => format!("{name} \u{2208} {}", range_text(range)),
    }
}

/// Plain, squared and perturbative coupling-order constraints, one text per entry.
fn order_texts(orders: &Orders) -> Vec<String> {
    orders
        .plain
        .iter()
        .map(|(name, range)| order_text(name, *range))
        .chain(
            orders
                .squared
                .iter()
                .map(|(name, range)| format!("squared {}", order_text(name, *range))),
        )
        .chain(
            orders
                .perturbative
                .iter()
                .map(|(name, power)| format!("perturbative {name} = {power}")),
        )
        .collect()
}

/// One selector clause, `∅` when it admits nothing.
fn selector_set<T: ToString>(clause: &BTreeSet<T>) -> String {
    if clause.is_empty() {
        "\u{2205}".to_owned()
    } else {
        clause
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ")
    }
}

/// Allow clauses intersect: one clause reads as its selectors, several as `{…} ∩ {…}`.
fn allow_text<T: ToString>(clauses: &[BTreeSet<T>]) -> String {
    match clauses {
        [clause] => selector_set(clause),
        clauses => clauses
            .iter()
            .map(|clause| format!("{{{}}}", selector_set(clause)))
            .collect::<Vec<_>>()
            .join(" \u{2229} "),
    }
}

/// Escaped chips for every active particle and vertex restriction.
fn restriction_chips(html: &mut String, restrict: &Restrict) {
    let code = |text: String| format!("<code>{}</code>", display::escape_html(&text));
    if !restrict.particle_allow.is_empty() {
        let value = code(allow_text(&restrict.particle_allow));
        chip(html, "restrict", "Only particles", &value);
    }
    if !restrict.particle_exclude.is_empty() {
        let value = code(selector_set(&restrict.particle_exclude));
        chip(html, "restrict", "Exclude particles", &value);
    }
    if !restrict.vertex_allow.is_empty() {
        let value = code(allow_text(&restrict.vertex_allow));
        chip(html, "restrict", "Only vertices", &value);
    }
    if !restrict.vertex_exclude.is_empty() {
        let value = code(selector_set(&restrict.vertex_exclude));
        chip(html, "restrict", "Exclude vertices", &value);
    }
}

fn loops_text(loops: &Loops) -> String {
    let (kind, range) = match loops {
        Loops::Total(range) => ("total", range),
        Loops::Forward(range) => ("forward", range),
    };
    if range.start() == range.end() {
        format!("{kind} {}", range.start())
    } else {
        format!("{kind} {}..={}", range.start(), range.end())
    }
}

fn bridges_text(bridges: Bridges) -> String {
    match bridges {
        Bridges::Any => "any".to_owned(),
        Bridges::AtMost(limit) => format!("at most {limit}"),
        Bridges::OnePI => "1PI".to_owned(),
        Bridges::OnePIInLoops => "1PI in loops".to_owned(),
    }
}

/// A key/value pill; `value` is already escaped markup.
fn chip(html: &mut String, tone: &str, key: &str, value: &str) {
    write!(
        html,
        "<span class=\"fk-req-chip\" data-tone=\"{tone}\"><span class=\"fk-req-key\">{key}</span>{value}</span>"
    )
    .expect("formatting into a String cannot fail");
}

/// One topology veto as a glyph card, crossed out while any mass class is vetoed.
fn topology_rule(html: &mut String, name: &str, glyph: &str, veto: Veto) {
    let (state, label) = match (veto.massive, veto.massless) {
        (true, true) => ("vetoed", "vetoed: all"),
        (true, false) => ("partial", "vetoed: massive"),
        (false, true) => ("partial", "vetoed: massless"),
        (false, false) => ("allowed", "allowed"),
    };
    let slash = if veto.enabled() {
        r#"<path d="M4 17 24 1" stroke-width="1.8"/>"#
    } else {
        ""
    };
    write!(
        html,
        "<span class=\"fk-req-rule\" data-state=\"{state}\" role=\"listitem\">\
         <svg viewBox=\"0 0 28 18\" width=\"28\" height=\"18\" fill=\"none\" stroke=\"currentColor\" \
         stroke-width=\"1.4\" stroke-linecap=\"round\" aria-hidden=\"true\">{glyph}{slash}</svg>\
         <span class=\"fk-req-rule-text\"><span class=\"fk-req-rule-name\">{name}</span>\
         <span class=\"fk-req-rule-state\">{label}</span></span></span>"
    )
    .expect("formatting into a String cannot fail");
}

/// The reaction in MathML when every selector resolves in `model`, else `None`.
fn request_mathml(process: &Process, model: &Model) -> Option<String> {
    let resolve = |state: &[ParticleSelector]| {
        state
            .iter()
            .map(|selector| selector.resolve(model).ok())
            .collect::<Option<Vec<_>>>()
    };
    let incoming = resolve(process.incoming())?;
    let outgoing = process
        .outgoing_alternatives()
        .iter()
        .map(|state| resolve(state))
        .collect::<Option<Vec<_>>>()?;
    display::process_mathml(model, &incoming, &outgoing).ok()
}

/// Deterministic, script-free summary card for the `_repr_html_()` of both request classes.
fn request_card_html(request: &Request, model: &Model, hooks: &[&str]) -> String {
    let process = request.process();
    let legs = |state: &[ParticleSelector]| {
        if state.is_empty() {
            "\u{2205}".to_owned()
        } else {
            state
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(", ")
        }
    };
    let process_label = format!(
        "{} \u{2192} {}",
        legs(process.incoming()),
        process
            .outgoing_alternatives()
            .iter()
            .map(|state| legs(state))
            .collect::<Vec<_>>()
            .join(" | ")
    );
    let label = display::escape_html(&process_label);
    let reaction = match request_mathml(process, model) {
        Some(math) => format!("<span class=\"fk-req-reaction\" title=\"{label}\">{math}</span>"),
        None => format!("<code class=\"fk-req-reaction\">{label}</code>"),
    };
    let kind = request.kind();
    let mut html = format!(
        "<style>{REQUEST_CSS}</style><section class=\"feynkit-request\" data-kind=\"{}\">\
         <div class=\"fk-req-card\"><div class=\"fk-req-head\">{reaction}\
         <span class=\"fk-req-stage\">{kind} request</span></div>\
         <div class=\"fk-req-chips\" aria-label=\"Constraints\">",
        match kind {
            GenerationType::Amplitude => "amplitude",
            GenerationType::CrossSection => "cross-section",
        },
    );
    chip(
        &mut html,
        "model",
        "Model",
        &display::escape_html(model.name()),
    );
    chip(
        &mut html,
        "loops",
        "Loops",
        &display::escape_html(&loops_text(request.loops())),
    );
    let order_chips = order_texts(request.orders());
    if order_chips.is_empty() {
        chip(&mut html, "order", "Orders", "unrestricted");
    }
    for order in &order_chips {
        let value = format!("<code>{}</code>", display::escape_html(order));
        chip(&mut html, "order", "Order", &value);
    }
    if kind == GenerationType::CrossSection {
        let cuts = request.cuts();
        let mut parts = vec![
            format!("blobs={}", range_text(cuts.blobs)),
            format!("spectators={}", range_text(cuts.spectators)),
        ];
        if cuts.amplitude.loops != Range::Unrestricted {
            parts.push(format!("cut_loops={}", range_text(cuts.amplitude.loops)));
        }
        if cuts.sewn_tadpoles {
            parts.push("sewn_tadpoles=true".to_owned());
        }
        if cuts.symmetrize_left_right {
            parts.push("symmetrize_left_right=true".to_owned());
        }
        let value = format!("<code>{}</code>", display::escape_html(&parts.join(", ")));
        chip(&mut html, "cuts", "Cuts", &value);
        // Coupling orders of each cut amplitude side, apart from the request's own.
        for order in order_texts(&cuts.amplitude.orders) {
            let value = format!("<code>{}</code>", display::escape_html(&order));
            chip(&mut html, "cuts", "Cut order", &value);
        }
    }
    restriction_chips(&mut html, request.restrictions());
    let sym = request.symmetrization();
    let symmetrized = [
        ("initial", sym.initial),
        ("final_state", sym.final_state),
        ("external_fermions", sym.external_fermions),
        ("left_right", sym.left_right),
    ]
    .into_iter()
    .filter_map(|(name, active)| active.then_some(name))
    .collect::<Vec<_>>();
    if !symmetrized.is_empty() {
        chip(
            &mut html,
            "symmetrize",
            "Symmetrize",
            &symmetrized.join(", "),
        );
    }
    if !hooks.is_empty() {
        let value = format!("<code>{}</code>", display::escape_html(&hooks.join(", ")));
        chip(&mut html, "hook", "Hooks", &value);
    }
    html.push_str(
        "</div><div class=\"fk-req-topology\" role=\"list\" aria-label=\"Topology rules\">",
    );
    let topo = request.topology();
    topology_rule(
        &mut html,
        "Self-energies",
        SELF_ENERGY_GLYPH,
        topo.self_energies,
    );
    topology_rule(&mut html, "Tadpoles", TADPOLE_GLYPH, topo.tadpoles);
    topology_rule(&mut html, "Snails", SNAIL_GLYPH, topo.snails);
    let defaults = TopologyRules::default();
    let mut extras = Vec::new();
    if topo.bridges != defaults.bridges {
        extras.push(format!("bridges: {}", bridges_text(topo.bridges)));
    }
    if !topo.self_loops {
        extras.push("self_loops=false".to_owned());
    }
    if topo.zero_flow_edges {
        extras.push("zero_flow_edges=true".to_owned());
    }
    if let Some(max_vertices) = topo.max_vertices {
        extras.push(format!("max_vertices={max_vertices}"));
    }
    if topo.leg_insertions.enabled() {
        let masses = match (topo.leg_insertions.massive, topo.leg_insertions.massless) {
            (true, true) => "all",
            (true, false) => "massive",
            _ => "massless",
        };
        extras.push(format!("leg_insertions={masses}"));
    }
    if topo.fermion_loops != Range::Unrestricted {
        extras.push(format!("fermion_loops={}", range_text(topo.fermion_loops)));
    }
    if topo.factorized_loops != Range::Unrestricted {
        extras.push(format!(
            "factorized_loops={}",
            range_text(topo.factorized_loops)
        ));
    }
    for extra in &extras {
        write!(
            html,
            "<span class=\"fk-req-chip\" data-tone=\"topology\" role=\"listitem\"><code>{}</code></span>",
            display::escape_html(extra)
        )
        .expect("formatting into a String cannot fail");
    }
    if *topo == TopologyRules::amputated() {
        html.push_str(
            "<span class=\"fk-req-badge\" role=\"listitem\" \
             title=\"Self-energies, tadpoles and snails vetoed\">amputated</span>",
        );
    }
    html.push_str("</div></div></section>");
    html
}

#[cfg(test)]
mod request_card_tests {
    use super::*;
    use feynkit_generator::{CutAmplitude, Cuts};

    #[test]
    fn request_card_shows_reaction_constraints_and_vetoes() {
        let model = Model::standard_model();
        let process = model.process(["e-", "e+"], ["a", "a"]).unwrap();
        let orders = Orders::new()
            .exact("QED", 2)
            .squared_max("QCD", 4)
            .perturbative("QCD", 1);
        let request = Request::amplitude(process, Loops::total(1..=1))
            .with_orders(orders)
            .with_topology(TopologyRules::amputated());
        let html = request_card_html(&request, &model, &["select"]);
        for needle in [
            "<span class=\"fk-req-reaction\" title=\"e-, e+ \u{2192} a, a\"><math display=\"inline\">",
            "<span class=\"fk-req-stage\">Amplitude request</span>",
            "<span class=\"fk-req-key\">Model</span>sm</span>",
            "<span class=\"fk-req-key\">Loops</span>total 1</span>",
            "<code>QED = 2</code>",
            "<code>squared QCD \u{2264} 4</code>",
            "<code>perturbative QCD = 1</code>",
            "data-tone=\"hook\"><span class=\"fk-req-key\">Hooks</span><code>select</code>",
            ">amputated</span>",
        ] {
            assert!(html.contains(needle), "missing {needle} in {html}");
        }
        assert_eq!(
            html.matches("class=\"fk-req-rule\" data-state=\"vetoed\"")
                .count(),
            3
        );
        assert_eq!(html.matches("vetoed: all").count(), 3);
        assert_eq!(html.matches("M4 17 24 1").count(), 3);
        assert!(
            html.contains("border:0;background:transparent")
                && html.contains("prefers-color-scheme:dark")
                && !html.contains("<script")
                && !html.contains("Cuts")
        );
        assert_eq!(
            html.matches("<span").count(),
            html.matches("</span>").count()
        );
        assert_eq!(html, request_card_html(&request, &model, &["select"]));
    }

    #[test]
    fn request_card_falls_back_to_escaped_selectors_and_lists_rule_chips() {
        let model = Model::standard_model();
        let topology = TopologyRules::default()
            .with_bridges(Bridges::OnePI)
            .with_max_vertices(4)
            .with_self_energies(Veto::massive());
        let request =
            Request::cross_section(Process::new(["<b>", "e+"], ["a"]), Loops::forward(0..=2))
                .with_topology(topology);
        let html = request_card_html(&request, &model, &[]);
        for needle in [
            "<code class=\"fk-req-reaction\">&lt;b&gt;, e+ \u{2192} a</code>",
            "<span class=\"fk-req-stage\">Cross-section request</span>",
            "<span class=\"fk-req-key\">Loops</span>forward 0..=2</span>",
            "<span class=\"fk-req-key\">Orders</span>unrestricted</span>",
            "<span class=\"fk-req-key\">Cuts</span><code>blobs=",
            "vetoed: massive",
            "<code>bridges: 1PI</code>",
            "<code>max_vertices=4</code>",
        ] {
            assert!(html.contains(needle), "missing {needle} in {html}");
        }
        assert_eq!(
            html.matches("class=\"fk-req-rule\" data-state=\"allowed\"")
                .count(),
            2
        );
        assert_eq!(html.matches("M4 17 24 1").count(), 1);
        assert!(!html.contains("<b>") && !html.contains("amputated") && !html.contains("Hooks"));
        assert!(!html.contains("<math"));
        assert!(!html.contains("Cut order") && !html.contains("particles"));
    }

    #[test]
    fn request_card_distinguishes_restrictions() {
        let model = Model::standard_model();
        let process = || model.process(["e-", "e+"], ["a", "a"]).unwrap();
        let card = |restrict: Restrict| {
            let request =
                Request::amplitude(process(), Loops::total(1..=1)).with_restrict(restrict);
            request_card_html(&request, &model, &[])
        };
        let plain = card(Restrict::new());
        assert!(!plain.contains("data-tone=\"restrict\""));

        let only = card(Restrict::new().only_particles(["e-", "a"]));
        assert!(
            only.contains("<span class=\"fk-req-key\">Only particles</span><code>a, e-</code>"),
            "{only}"
        );
        // Several allow clauses intersect, which the card shows explicitly.
        let both = card(
            Restrict::new()
                .only_particles(["e-", "a"])
                .only_particles(["e-", "Z"]),
        );
        assert!(
            both.contains("<code>{a, e-} \u{2229} {Z, e-}</code>"),
            "{both}"
        );
        let excluded = card(
            Restrict::new()
                .exclude_particles(["<Z>"])
                .only_vertices(["V_1"])
                .exclude_vertices(["V_2", "V_3"]),
        );
        for needle in [
            "<span class=\"fk-req-key\">Exclude particles</span><code>&lt;Z&gt;</code>",
            "<span class=\"fk-req-key\">Only vertices</span><code>V_1</code>",
            "<span class=\"fk-req-key\">Exclude vertices</span><code>V_2, V_3</code>",
        ] {
            assert!(excluded.contains(needle), "missing {needle} in {excluded}");
        }
        assert!(!excluded.contains("<Z>"));
        let nothing = card(Restrict::new().only_particles(Vec::<&str>::new()));
        assert!(nothing.contains("Only particles</span><code>\u{2205}</code>"));
        let cards = [&plain, &only, &both, &excluded, &nothing];
        for (index, left) in cards.iter().enumerate() {
            for right in &cards[index + 1..] {
                assert_ne!(left, right);
            }
        }
    }

    #[test]
    fn request_card_shows_cut_amplitude_orders() {
        let model = Model::standard_model();
        let card = |orders: Orders| {
            let cuts = Cuts {
                amplitude: CutAmplitude {
                    orders,
                    ..CutAmplitude::default()
                },
                ..Cuts::default()
            };
            let request = Request::cross_section(
                model.process(["e-", "e+"], ["a", "a"]).unwrap(),
                Loops::forward(0..=1),
            )
            .with_cuts(cuts);
            request_card_html(&request, &model, &[])
        };
        let unconstrained = card(Orders::new());
        assert!(!unconstrained.contains("Cut order"));
        let constrained = card(
            Orders::new()
                .exact("QED", 2)
                .squared_max("QCD", 4)
                .perturbative("QCD", 1),
        );
        for needle in [
            "<span class=\"fk-req-key\">Cut order</span><code>QED = 2</code>",
            "<span class=\"fk-req-key\">Cut order</span><code>squared QCD \u{2264} 4</code>",
            "<span class=\"fk-req-key\">Cut order</span><code>perturbative QCD = 1</code>",
            "<span class=\"fk-req-key\">Orders</span>unrestricted",
        ] {
            assert!(
                constrained.contains(needle),
                "missing {needle} in {constrained}"
            );
        }
        assert_ne!(
            card(Orders::new().exact("QED", 2)),
            card(Orders::new().exact("QED", 4))
        );
    }
}

/// Shared cancellation flag, independent of request criteria.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> token = hep.diagram.CancellationToken()
/// >>> run = hep.diagram.Run(cancellation=token)
/// >>> token.cancel()
/// >>> assert run.cancellation.is_cancelled
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "CancellationToken",
    module = "symbolica.community.hepkit.diagram",
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PyCancellationToken {
    inner: CancellationToken,
}

impl PyCancellationToken {
    /// Borrow the shared token. Clone it to poll for cancellation outside the GIL.
    pub fn token(&self) -> &CancellationToken {
        &self.inner
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[pymethods]
impl PyCancellationToken {
    /// Create an uncancelled shared token.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CancellationToken`` class example:
    ///
    /// >>> token = hep.diagram.CancellationToken()
    #[new]
    fn new() -> Self {
        Self::default()
    }
    /// Request cooperative cancellation.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CancellationToken`` class example:
    ///
    /// >>> token.cancel()
    /// >>> assert token.is_cancelled
    fn cancel(&self) {
        self.inner.cancel();
    }
    /// Whether cancellation has been requested.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CancellationToken`` class example:
    ///
    /// >>> token.cancel()
    /// >>> assert token.is_cancelled
    #[getter]
    fn is_cancelled(&self) -> bool {
        self.inner.is_cancelled()
    }
}
/// Execution controls and an optional invoking-thread progress callback.
/// ``thread_safe=True`` permits typed predicates to run on one reused callback worker.
/// Worker predicates may inspect typed fields, but ``graph()`` and ``complete_graph()``
/// raise ``RuntimeError`` because mutable Graph snapshots require the calling thread.
/// Progress remains on the invoking thread; WebAssembly always runs callbacks inline.
/// This permission makes no parallel acceleration guarantee. Progress accepts None or
/// True to continue and False to cancel; other return values raise TypeError.
///
/// Native stages share a worker pool for this Run and its active executions.
/// Overlapping executions use temporary pools. A shared-pool initialization failure
/// stays cached; construct a new Run to retry. With ``threads=1``, stages run on the
/// caller without creating a pool.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> run = hep.diagram.Run(threads=1)
/// >>> process = hep.Model.standard_model().process(["e-", "e+"], ["a", "a"])
/// >>> counts = process.amplitude_request(loops=hep.diagram.Loops.total(0)).count(run=run)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Run", module = "symbolica.community.hepkit.diagram")]
pub struct PyRun {
    inner: Run,
    progress: Option<Py<PyAny>>,
    thread_safe: bool,
}
impl PyRun {
    /// Resolve `run=` against the inline `threads=` shorthand of a staged method. `threads=n`
    /// builds the controls of `Run(threads=n)`, validated by the same constructor; None means
    /// that no shorthand was given, so the caller keeps `run`.
    ///
    /// # Errors
    ///
    /// Raises TypeError when `run` and `threads` are both given, and the `Run` constructor's
    /// errors for an invalid thread count.
    fn inline(
        py: Python<'_>,
        run: Option<&Self>,
        threads: Option<NonNegativeInt>,
    ) -> PyResult<Option<Self>> {
        match (run, threads) {
            (Some(_), Some(_)) => Err(PyTypeError::new_err(
                "pass execution settings either as run=Run(...) or as threads=..., not both",
            )),
            (_, None) => Ok(None),
            (None, threads) => {
                let progress = PyString::new(py, "auto").into_any().unbind();
                Self::new(py, threads, None, true, false, None, Some(progress), false).map(Some)
            }
        }
    }
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyRun {
    /// Construct execution controls.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Run`` class example:
    ///
    /// >>> run = hep.diagram.Run(threads=1, progress=lambda update: None)
    ///
    /// Parameters
    /// ----------
    /// threads : int or None, optional
    ///     Positive native worker limit; None uses the native default.
    /// classes : hep.diagram.Classes or None, optional
    ///     Flavour-class search policy for this execution; None uses Classes.auto().
    /// parallel : bool, optional
    ///     Permit native parallel search, default True; WebAssembly runs inline.
    /// check_heredity : bool, optional
    ///     Check that pruning callbacks preserve hereditary rejection.
    /// cancellation : CancellationToken or None, optional
    ///     Shared cancellation flag; None creates an execution control token.
    /// progress : callable, str or None, optional
    ///     Defaults to "auto": show a live Marimo progress bar (for stages with a known
    ///     total) or spinner (for unknown totals) when running in a Marimo notebook.
    ///     Pass None to disable progress display, or a calling-thread observer receiving
    ///     each stage's latest snapshot (at most every 150 ms).
    /// thread_safe : bool, optional
    ///     Opt into one reused predicate worker; Graph snapshots require False.
    #[new]
    #[pyo3(
        signature=(*, threads=None, classes=None, parallel=true, check_heredity=false, cancellation=None, progress=Some(Python::attach(|py| PyString::new(py, "auto").into_any().unbind())), thread_safe=false),
        text_signature = "($cls, *, threads=None, classes=None, parallel=True, check_heredity=False, cancellation=None, progress='auto', thread_safe=False)"
    )]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python exposes the independent Run controls as keyword-only arguments"
    )]
    fn new(
        py: Python<'_>,
        threads: Option<NonNegativeInt>,
        classes: Option<&PyClasses>,
        parallel: bool,
        check_heredity: bool,
        cancellation: Option<&PyCancellationToken>,
        #[gen_stub(override_type(
            type_repr = "typing.Literal['auto'] | collections.abc.Callable[[GenerationProgress], bool | None] | None",
            imports = ("collections.abc", "typing")
        ))]
        progress: Option<Py<PyAny>>,
        thread_safe: bool,
    ) -> PyResult<Self> {
        let threads = threads.map(|NonNegativeInt(threads)| threads);
        if threads == Some(0) {
            return Err(PyValueError::new_err("threads must be positive"));
        }
        if let Some(v) = &progress
            && !v.bind(py).is_callable()
            && !v.bind(py).extract::<String>().is_ok_and(|s| s == "auto")
        {
            return Err(PyTypeError::new_err(
                "progress must be callable, 'auto', or None",
            ));
        }
        let mut inner = Run::default()
            .parallel(parallel)
            .check_heredity(check_heredity);
        if let Some(v) = classes {
            inner = inner.classes(v.clone().into());
        }
        if let Some(v) = threads {
            inner = inner.threads(v);
        }
        if let Some(v) = cancellation {
            inner = inner.cancellation_token(v.inner.clone());
        }
        Ok(Self {
            inner,
            progress,
            thread_safe,
        })
    }
    /// Shared cancellation token used by these controls.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Run`` class example:
    ///
    /// >>> run.cancellation.cancel()
    /// >>> assert run.cancellation.is_cancelled
    #[getter]
    fn cancellation(&self) -> PyCancellationToken {
        PyCancellationToken {
            inner: self.inner.cancellation().clone(),
        }
    }
    /// Describe the current value.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Run`` class example:
    ///
    /// >>> print(run)
    fn __repr__(&self, py: Python<'_>) -> String {
        let progress = self.progress.as_ref().map_or("None", |value| {
            if value
                .bind(py)
                .extract::<String>()
                .is_ok_and(|s| s == "auto")
            {
                "auto"
            } else {
                "callable"
            }
        });
        format!(
            "Run(controls={:?}, progress={progress}, thread_safe={})",
            self.inner, self.thread_safe
        )
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.progress)
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.progress = None;
    }
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    specs::register(module.py(), module)?;
    reports::register(module)?;
    results::register(module)?;
    module.add_class::<PyParticleSelector>()?;
    module.add_class::<PyProcess>()?;
    module.add_class::<PyAmplitudeRequest>()?;
    module.add_class::<PyCrossSectionRequest>()?;
    module.add_class::<PyRun>()?;
    module.add_class::<PyCancellationToken>()?;
    module.add_class::<PyGroupMember>()?;
    module.add_class::<PyDiagramGroup>()?;
    Ok(())
}

#[cfg(test)]
mod tests;
