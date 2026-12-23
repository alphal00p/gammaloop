//! Staged physics requests, compact results, and explicit numerator construction.
#[cfg(not(feature = "python-stubs"))]
use pyo3_stub_gen_derive::remove_gen_stub;
use serde_json::json;
mod execution;
mod groups;
mod hooks;
mod reports;
pub(crate) mod results;
mod specs;

pub use groups::{PyDiagramGroup, PyGroupMember};
use hooks::{DiagramPredicate, DressingPredicate, Predicate, SkeletonPredicate};
#[cfg(feature = "python-stubs")]
use hooks::{DiagramView, DressingView, PredicateDecorator, SkeletonView};
pub use reports::{
    PyCounts, PyGenerationProgress, PyGenerationReport, PyLoopCounts, PyPlanReport, PyStage,
};
pub use results::{PyBuiltDiagramSet, PyDiagramSet, PyPreparedDiagram, PySkeleton};
use specs::{LoopMomentumBases, LoopsInput, NamingInput, OrdersInput};
pub use specs::{
    PyAmplitudeOptions, PyCutAmplitude, PyCuts, PyGrouping, PyLoops, PyNaming, PyNumeratorOptions,
    PyOrders, PyRange, PyRestrict, PySelection, PySymmetrize, PyTopologyRules, PyVeto,
};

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
use pyo3::types::{PyAny, PyDict, PyModule, PyString};
use pyo3::{FromPyObject, IntoPyObjectExt, PyTraverseError, PyVisit};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_methods_from_python, gen_stub_pyclass, gen_stub_pymethods};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::inventory::submit;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::{PyStubType, TypeInfo};
use std::collections::BTreeSet;
use std::fmt::Write;
use std::ops::RangeInclusive;
use std::sync::Arc;
use symbolica::api::python::PythonExpression;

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
    fn by_pdg(pdg: i64) -> Self {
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

#[derive(Clone)]
pub(crate) struct ParticleInput(ParticleSelector);

impl<'a, 'py> FromPyObject<'a, 'py> for ParticleInput {
    type Error = PyErr;

    fn extract(value: pyo3::Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        if let Ok(particle) = value.cast::<PyParticle>() {
            Ok(Self(particle.get().selector()))
        } else if let Ok(pdg) = value.extract::<i64>() {
            Ok(Self(ParticleSelector::Pdg(pdg)))
        } else {
            value
                .extract::<String>()
                .map(ParticleSelector::Name)
                .map(Self)
        }
    }
}

#[derive(FromPyObject)]
pub(crate) enum SelectorInput {
    Particle(ParticleInput),
    Selector(PyParticleSelector),
    Name(String),
    Pdg(i64),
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

    fn extract(value: pyo3::Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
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
            SelectorInput::Name(name) => Self::Name(name),
            SelectorInput::Pdg(pdg) => Self::Pdg(pdg),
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

/// The incoming and outgoing particles of a scattering process, checked against a model.
///
/// Create a process with ``Model.process``. It fixes only the external particles; choose
/// what to generate with ``amplitude`` (amplitude diagrams at a given loop order) or
/// ``cross_section`` (forward-scattering graphs with physical cuts). Both return a
/// ``Request`` that holds the loop order, coupling orders and topology rules.
///
/// Pipeline: ``Model -> Process -> Request -> BuiltDiagramSet -> FeynmanDiagram /
/// Amplitude``.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> process = model.process(["e-", "e+"], ["a", "a"])
/// >>> request = process.amplitude(loops=hep.diagram.Loops.total(0))
/// >>> assert request.count().complete
/// >>> diagrams = process.amplitude(loops=0).build(naming="D")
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
    /// Request the Feynman diagrams of this process's scattering amplitude.
    ///
    /// Only ``loops`` is required: ``loops=1`` asks for the one-loop diagrams and
    /// ``loops=(0, 1)`` for trees and one-loop diagrams together. Optionally constrain the
    /// coupling ``orders`` (for example ``{"QED": 2}``), ``restrict`` the particles and
    /// vertices, or pass ``topology=hep.diagram.TopologyRules.one_pi()`` for 1PI diagrams.
    /// A process with no external particles, ``model.process([], [])``, yields vacuum diagrams.
    ///
    /// Creating the request does no work. Call ``build()`` on it for Feynman diagrams with
    /// numerators, or ``count()`` and ``generate()`` to inspect the diagrams first.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> request = process.amplitude(loops=0, orders={"QED": 2})
    /// >>> diagrams = request.build(naming="D")
    /// >>> amplitude = diagrams.into_amplitude()
    /// >>> explicit = process.amplitude(loops=hep.diagram.Loops.total(0))
    /// >>> assert repr(request.loops) == repr(explicit.loops)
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
    ///     Allowed or excluded particles and vertices, checked against the model.
    /// topology : TopologyRules or None, optional
    ///     Topology rules such as ``TopologyRules.one_pi()``; None keeps every topology.
    /// symmetrize : Symmetrize or None, optional
    ///     Symmetrize over permutations of the external legs; off by default.
    /// prune_skeletons : Callable[[SkeletonView], bool] or None, optional
    ///     Called on partial particle-agnostic topologies while they grow; return False to
    ///     prune the topology and every diagram grown from it. Same as
    ///     ``Request.prune_skeletons``.
    /// prune_dressings : Callable[[DressingView], bool] or None, optional
    ///     Called on partial particle assignments; return False to prune the assignment and
    ///     every refinement. Same as ``Request.prune_dressings``.
    /// select : Callable[[GenerationDiagramView], bool] or None, optional
    ///     Called once on every complete diagram; return False to drop it. Same as
    ///     ``Request.select``.
    #[pyo3(signature=(*, loops, orders=None, restrict=None, topology=None, symmetrize=None, prune_skeletons=None, prune_dressings=None, select=None))]
    #[allow(clippy::too_many_arguments)]
    fn amplitude(
        &self,
        loops: LoopsInput,
        orders: Option<OrdersInput>,
        restrict: Option<&PyRestrict>,
        topology: Option<&PyTopologyRules>,
        symmetrize: Option<&PySymmetrize>,
        prune_skeletons: Option<SkeletonPredicate>,
        prune_dressings: Option<DressingPredicate>,
        select: Option<DiagramPredicate>,
    ) -> PyResult<PyRequest> {
        PyRequest::new(
            self,
            Request::amplitude(self.inner.clone(), loops.into_loops(Loops::total)),
            orders,
            restrict,
            topology,
            None,
            symmetrize,
            prune_skeletons,
            prune_dressings,
            select,
        )
    }
    /// Request the forward-scattering graphs of this process's cross section.
    ///
    /// Each generated graph glues an amplitude to a conjugate amplitude, and its physical
    /// cuts (Cutkosky cuts through the final state) are enumerated as well. ``loops`` counts
    /// the loops of the whole forward graph, so a two-particle final state starts at
    /// ``loops=1`` at tree level and each further order adds real and virtual corrections.
    /// ``cuts`` restricts which cuts are kept; the other options match ``amplitude``.
    ///
    /// Creating the request does no work. Call ``build()`` on it for Feynman diagrams with
    /// numerators, or ``count()`` and ``generate()`` to inspect the graphs first.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Process`` class example:
    ///
    /// >>> forward = process.cross_section(loops=1, cuts=hep.diagram.Cuts(blobs=1, spectators=0))
    /// >>> compact = forward.generate()
    /// >>> explicit = process.cross_section(loops=hep.diagram.Loops.forward(1),
    /// ...     cuts=hep.diagram.Cuts(blobs=hep.diagram.Range.exact(1), spectators=hep.diagram.Range.exact(0)))
    /// >>> assert repr(forward.loops) == repr(explicit.loops)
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
    ///     Allowed or excluded particles and vertices, checked against the model.
    /// topology : TopologyRules or None, optional
    ///     Topology rules for the forward graphs; None keeps every topology.
    /// cuts : Cuts or None, optional
    ///     Which physical cuts to keep; blobs and spectators are unrestricted by default.
    /// symmetrize : Symmetrize or None, optional
    ///     Symmetrize over permutations of the external legs; off by default.
    /// prune_skeletons : Callable[[SkeletonView], bool] or None, optional
    ///     Called on partial particle-agnostic topologies while they grow; return False to
    ///     prune the topology and every diagram grown from it. Same as
    ///     ``Request.prune_skeletons``.
    /// prune_dressings : Callable[[DressingView], bool] or None, optional
    ///     Called on partial particle assignments; return False to prune the assignment and
    ///     every refinement. Same as ``Request.prune_dressings``.
    /// select : Callable[[GenerationDiagramView], bool] or None, optional
    ///     Called once on every complete diagram; return False to drop it. Same as
    ///     ``Request.select``.
    #[pyo3(signature=(*, loops, orders=None, restrict=None, topology=None, cuts=None, symmetrize=None, prune_skeletons=None, prune_dressings=None, select=None))]
    #[allow(clippy::too_many_arguments)]
    fn cross_section(
        &self,
        loops: LoopsInput,
        orders: Option<OrdersInput>,
        restrict: Option<&PyRestrict>,
        topology: Option<&PyTopologyRules>,
        cuts: Option<&PyCuts>,
        symmetrize: Option<&PySymmetrize>,
        prune_skeletons: Option<SkeletonPredicate>,
        prune_dressings: Option<DressingPredicate>,
        select: Option<DiagramPredicate>,
    ) -> PyResult<PyRequest> {
        PyRequest::new(
            self,
            Request::cross_section(self.inner.clone(), loops.into_loops(Loops::forward)),
            orders,
            restrict,
            topology,
            cuts,
            symmetrize,
            prune_skeletons,
            prune_dressings,
            select,
        )
    }
}

/// What to generate for a process: loop order, coupling orders, restrictions and topology.
///
/// Obtain a request from ``Process.amplitude`` or ``Process.cross_section``; creating it does
/// no work. Then call one of
///
/// - ``build()``: generate the diagrams and construct their numerators, giving a
///   ``BuiltDiagramSet`` of ``FeynmanDiagram`` objects (``into_amplitude()`` sums them);
/// - ``count()``: exact diagram counts without constructing anything;
/// - ``generate()``: compact diagrams without numerators, to inspect or filter before
///   ``route()`` or ``build()``.
///
/// Pipeline: ``Model -> Process -> Request -> BuiltDiagramSet -> FeynmanDiagram /
/// Amplitude``; ``generate()`` and ``route()`` are optional intermediate stages.
///
/// The physics criteria are fixed when the request is created. Python predicates prune or
/// select diagrams while they are generated: pass them to ``Process.amplitude`` or register
/// them with the ``prune_skeletons``, ``prune_dressings`` and ``select`` decorators.
/// Registering a hook again replaces the previous one; the decorated function is returned
/// unchanged.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> process = model.process(["e-", "e+"], ["a", "a"])
/// >>> request = process.amplitude(loops=hep.diagram.Loops.total(0))
/// >>> generated = request.generate(run=hep.diagram.Run(threads=1))
/// >>> assert generated.report.completed and len(generated) > 0
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Request", module = "symbolica.community.hepkit.diagram")]
pub struct PyRequest {
    inner: Request,
    model: Arc<Model>,
    prune_skeletons: Option<Py<PyAny>>,
    prune_dressings: Option<Py<PyAny>>,
    select: Option<Py<PyAny>>,
    worker_hooks: HookMask,
    check_heredity: bool,
}
impl PyRequest {
    #[allow(clippy::too_many_arguments)]
    fn new(
        process: &PyProcess,
        mut inner: Request,
        orders: Option<OrdersInput>,
        restrict: Option<&PyRestrict>,
        topology: Option<&PyTopologyRules>,
        cuts: Option<&PyCuts>,
        symmetrize: Option<&PySymmetrize>,
        prune_skeletons: Option<SkeletonPredicate>,
        prune_dressings: Option<DressingPredicate>,
        select: Option<DiagramPredicate>,
    ) -> PyResult<Self> {
        if let Some(v) = orders {
            inner = inner.with_orders(v.into());
        }
        if let Some(v) = restrict {
            inner = inner.with_restrict(v.inner.clone());
        }
        if let Some(v) = topology {
            inner = inner.with_topology(v.inner.clone());
        }
        if let Some(v) = cuts {
            inner = inner.with_cuts(v.inner.clone());
        }
        if let Some(v) = symmetrize {
            inner = inner.with_symmetrize(v.inner);
        }
        inner
            .validate_in(&process.model)
            .map_err(error::generation)?;
        Ok(Self {
            inner,
            model: process.model.clone(),
            prune_skeletons: prune_skeletons.map(Predicate::into_callback),
            prune_dressings: prune_dressings.map(Predicate::into_callback),
            select: select.map(Predicate::into_callback),
            worker_hooks: HookMask::default(),
            check_heredity: false,
        })
    }

    fn register_hook(
        slf: Py<PyRequest>,
        py: Python<'_>,
        hook: Hook,
        callback: Option<Py<PyAny>>,
        thread_safe: bool,
    ) -> PyResult<Py<PyAny>> {
        if let Some(callback) = callback {
            let mut request = slf.try_borrow_mut(py)?;
            match hook {
                Hook::Skeleton => {
                    request.prune_skeletons = Some(callback.clone_ref(py));
                    request.worker_hooks.skeletons = thread_safe;
                }
                Hook::Dressing => {
                    request.prune_dressings = Some(callback.clone_ref(py));
                    request.worker_hooks.dressings = thread_safe;
                }
                Hook::Select => {
                    request.select = Some(callback.clone_ref(py));
                    request.worker_hooks.select = thread_safe;
                }
            }
            Ok(callback)
        } else {
            // functools owns parameterized decorator binding and participates in Python GC.
            let name = match hook {
                Hook::Skeleton => "prune_skeletons",
                Hook::Dressing => "prune_dressings",
                Hook::Select => "select",
            };
            let kwargs = PyDict::new(py);
            kwargs.set_item("thread_safe", thread_safe)?;
            py.import("functools")?
                .getattr("partial")?
                .call((slf.bind(py).getattr(name)?,), Some(&kwargs))
                .map(Bound::unbind)
        }
    }
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyRequest {
    /// Register a hereditary topology predicate and return the original callable.
    ///
    /// Use ``@request.prune_skeletons`` or ``@request.prune_skeletons(thread_safe=True)``.
    /// The predicate receives a scoped ``symbolica.community.graph.SkeletonView`` of each
    /// partial topology and returns ``False`` to prune it and every extension. Registration
    /// replaces the previous topology hook. Worker permission applies only to this hook;
    /// unmarked hooks and progress stay on the invoking thread.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> @request.prune_skeletons
    /// ... def no_self_edges(view):
    /// ...     return all(view.self_loops(v) == 0 for v in range(view.n_vertices))
    /// >>> assert request.count().complete
    ///
    /// Parameters
    /// ----------
    /// callback : Callable[[SkeletonView], bool] or None
    ///     Topology predicate. None returns a parameterized decorator.
    /// thread_safe : bool
    ///     Permit the existing predicate worker; mutable graph snapshots require False.
    #[gen_stub(skip)]
    #[pyo3(signature=(callback=None, *, thread_safe=false))]
    fn prune_skeletons(
        slf: Py<PyRequest>,
        py: Python<'_>,
        callback: Option<SkeletonPredicate>,
        thread_safe: bool,
    ) -> PyResult<Py<PyAny>> {
        let callback = callback.map(Predicate::into_callback);
        Self::register_hook(slf, py, Hook::Skeleton, callback, thread_safe)
    }

    /// Register a hereditary field-assignment predicate and return the original callable.
    ///
    /// Use ``@request.prune_dressings`` or ``@request.prune_dressings(thread_safe=True)``.
    /// The predicate receives a scoped ``symbolica.community.graph.DressingView`` of each
    /// partial particle assignment and returns ``False`` to prune it and every refinement.
    /// Registration replaces the previous dressing hook. States with unresolved flavour
    /// classes are skipped unless ``request.class_dressings = True`` opts in. An opted-in
    /// rejection must hold for every refinement. The scoped view expires after each call;
    /// retain an explicit graph snapshot only on the invoking thread.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> @request.prune_dressings(thread_safe=True)
    /// ... def no_gluon_ghosts(view):
    /// ...     return all(abs(getattr(stub.data, "pdg_code", 0)) != 9000005
    /// ...                for _, _, stub in view.edges() if stub is not None)
    /// >>> assert request.count(run=hep.diagram.Run(threads=1)).complete
    ///
    /// Parameters
    /// ----------
    /// callback : Callable[[DressingView], bool] or None
    ///     Field-assignment predicate. None returns a parameterized decorator.
    /// thread_safe : bool
    ///     Permit this hook to run on the existing predicate worker.
    #[gen_stub(skip)]
    #[pyo3(signature=(callback=None, *, thread_safe=false))]
    fn prune_dressings(
        slf: Py<PyRequest>,
        py: Python<'_>,
        callback: Option<DressingPredicate>,
        thread_safe: bool,
    ) -> PyResult<Py<PyAny>> {
        let callback = callback.map(Predicate::into_callback);
        Self::register_hook(slf, py, Hook::Dressing, callback, thread_safe)
    }

    /// Register a complete-diagram predicate and return the original callable.
    ///
    /// Use ``@request.select`` or ``@request.select(thread_safe=True)``. The predicate
    /// receives a scoped ``symbolica.community.graph.GenerationDiagramView`` of each complete
    /// diagram and returns ``False`` to drop it. Registration replaces the previous selection
    /// hook. This terminal predicate need not be hereditary.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> @request.select
    /// ... def two_vertices(view):
    /// ...     return view.n_vertices == 2
    /// >>> selected = request.generate()
    /// >>> assert all(len(diagram.rules) == 2 for diagram in selected)
    ///
    /// Parameters
    /// ----------
    /// callback : Callable[[GenerationDiagramView], bool] or None
    ///     Complete-diagram predicate. None returns a parameterized decorator.
    /// thread_safe : bool
    ///     Permit this hook to run on the existing predicate worker.
    #[gen_stub(skip)]
    #[pyo3(signature=(callback=None, *, thread_safe=false))]
    fn select(
        slf: Py<PyRequest>,
        py: Python<'_>,
        callback: Option<DiagramPredicate>,
        thread_safe: bool,
    ) -> PyResult<Py<PyAny>> {
        let callback = callback.map(Predicate::into_callback);
        Self::register_hook(slf, py, Hook::Select, callback, thread_safe)
    }

    /// Enable native hereditary-pruning checks for this Python request.
    /// Either this preference or ``Run(check_heredity=True)`` enables checking; False
    /// never disables an explicitly enabled Run. This preference is not persisted.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> request.check_heredity = True
    /// >>> assert request.check_heredity and request.count().complete
    #[getter]
    fn check_heredity(&self) -> bool {
        self.check_heredity
    }

    /// Set the request-local preference for native hereditary-pruning checks.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> request.check_heredity = True
    /// >>> checked = request.count(run=hep.diagram.Run(threads=1))
    /// >>> assert checked.complete
    ///
    /// Parameters
    /// ----------
    /// value : bool
    ///     Enable checking for this request; False does not override an enabled Run.
    #[setter]
    fn set_check_heredity(&mut self, value: bool) {
        self.check_heredity = value;
    }

    /// Permit dressing hooks to inspect unresolved flavour classes (default False).
    /// Rejection must hold for every refinement. By default these states are skipped
    /// for both calling-thread and worker hooks, delaying particle-only pruning safely.
    /// This preference is not persisted.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> request.class_dressings = True
    /// >>> assert request.class_dressings
    #[getter]
    fn class_dressings(&self) -> bool {
        self.inner.class_dressings()
    }

    /// Opt dressing hooks into class states.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> request.class_dressings = True
    /// >>> assert request.class_dressings
    ///
    /// Parameters
    /// ----------
    /// value : bool
    ///     Whether the hook understands all refinements of a class.
    #[setter]
    fn set_class_dressings(&mut self, value: bool) {
        self.inner.set_class_dressings(value);
    }

    /// Validated external-state definition.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> assert request.process.incoming == process.incoming
    #[getter]
    fn process(&self) -> PyProcess {
        PyProcess {
            inner: self.inner.process().clone(),
            model: self.model.clone(),
        }
    }
    /// Required loop domain and inclusive limits.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> bounds = request.loops
    #[getter]
    fn loops(&self) -> PyLoops {
        PyLoops {
            inner: self.inner.loops().clone(),
        }
    }
    /// Coupling-order constraints.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> criteria = request.orders
    #[getter]
    fn orders(&self) -> PyOrders {
        PyOrders {
            inner: self.inner.orders().clone(),
        }
    }
    /// Particle and interaction restrictions.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> species = request.restrict
    #[getter]
    fn restrict(&self) -> PyRestrict {
        PyRestrict {
            inner: self.inner.restrictions().clone(),
        }
    }
    /// Topology criteria.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> assert request.topology.self_loops
    #[getter]
    fn topology(&self) -> PyTopologyRules {
        PyTopologyRules {
            inner: self.inner.topology().clone(),
        }
    }
    /// Physical cut criteria.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> assert request.cuts.blobs.maximum is None
    #[getter]
    fn cuts(&self) -> PyCuts {
        PyCuts {
            inner: self.inner.cuts().clone(),
        }
    }
    /// External-state symmetry choices.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> symmetry = request.symmetrize
    #[getter]
    fn symmetrize(&self) -> PySymmetrize {
        PySymmetrize {
            inner: self.inner.symmetrization(),
        }
    }
    /// Generate compact diagrams without constructing their numerators.
    ///
    /// The result is a ``DiagramSet`` that is cheap to count, iterate and render. Call
    /// ``build()`` on it to construct Feynman diagrams, or use ``Request.build()`` directly
    /// when no inspection is needed.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> compact = request.generate(run=hep.diagram.Run(threads=1))
    /// >>> assert len(compact) == request.count().diagrams
    ///
    /// Parameters
    /// ----------
    /// run : Run or None, optional
    ///     Execution controls; None uses Run defaults.
    #[pyo3(signature=(*,run=None))]
    fn generate(&self, py: Python<'_>, run: Option<&PyRun>) -> PyResult<PyDiagramSet> {
        let model = self.model.clone();
        let inner = execution::execute(
            py,
            model.clone(),
            Some(self),
            run,
            Some("Generating diagrams"),
            move |request, run| request.expect("request execution").generate(model, &run),
        )?;
        Ok(PyDiagramSet {
            inner: Arc::new(inner),
            model: self.model.clone(),
        })
    }
    /// Generate the diagrams and construct their Feynman rules and numerators.
    ///
    /// This is the usual way to obtain diagrams: it equals ``generate().build(...)`` under
    /// one Run. Pass ``naming="D"`` to name the diagrams ``D0``, ``D1``, ... and call
    /// ``into_amplitude()`` on the result to sum them into an ``Amplitude``.
    ///
    /// Hooks, ``check_heredity``, ``class_dressings``, cancellation and the Run settings
    /// apply to generation exactly as in :meth:`generate`. When this call returns normally
    /// (including an incomplete result after cancellation), progress receives one terminal
    /// ``Stage.Done`` after numerator construction; errors raise before emitting ``Stage.Done``.
    /// The result is a BuiltDiagramSet, not an amplitude: call ``into_amplitude()`` to check
    /// completion and keep squared-order pairs.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> built = request.build(naming="D", run=hep.diagram.Run(threads=1))
    /// >>> assert built.report.completed and all(d.name.startswith("D") for d in built)
    /// >>> amplitude = built.into_amplitude()
    ///
    /// Parameters
    /// ----------
    /// options : NumeratorOptions | None
    ///     Complete numerator options; mutually exclusive with any non-None keyword field below.
    /// prefactor : Expression | None
    ///     Inline NumeratorOptions field: global numerator prefactor.
    /// projector : Expression | None
    ///     Inline NumeratorOptions field: optional numerator projector.
    /// naming : Naming | str | None
    ///     Inline NumeratorOptions field: naming policy or name prefix; None requests no names.
    /// filter_zero_color : bool | None
    ///     Inline NumeratorOptions field: remove diagrams whose color numerator vanishes.
    /// loop_momentum_bases : sequence[tuple[FeynmanDiagram | str, sequence[int]]] | None
    ///     Inline NumeratorOptions field: loop-momentum edges keyed by diagram, ID, or name.
    /// run : Run | None
    ///     Execution settings, cancellation, and progress for generation and construction.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If options is combined with any non-None inline NumeratorOptions field (including
    ///     filter_zero_color=False).
    #[pyo3(signature=(options=None, *, prefactor=None, projector=None, naming=None, filter_zero_color=None, loop_momentum_bases=None, run=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python accepts the NumeratorOptions fields as keyword-only arguments"
    )]
    fn build(
        &self,
        py: Python<'_>,
        options: Option<&PyNumeratorOptions>,
        prefactor: Option<PythonExpression>,
        projector: Option<PythonExpression>,
        naming: Option<NamingInput>,
        filter_zero_color: Option<bool>,
        loop_momentum_bases: Option<LoopMomentumBases>,
        run: Option<&PyRun>,
    ) -> PyResult<PyBuiltDiagramSet> {
        let options = PyNumeratorOptions::resolve(
            options,
            prefactor,
            projector,
            naming,
            filter_zero_color,
            loop_momentum_bases,
        )?;
        let model = self.model.clone();
        let inner = execution::execute(
            py,
            model.clone(),
            Some(self),
            run,
            Some("Building diagrams"),
            move |request, run| {
                request
                    .expect("request execution")
                    .build(model, &options, &run)
            },
        )?;
        Ok(PyBuiltDiagramSet {
            inner: Arc::new(inner),
            model: self.model.clone(),
        })
    }
    /// Count physical assignments and exact weights without constructing diagrams.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> counts = request.count(run=hep.diagram.Run(threads=1))
    /// >>> exact_weight = counts.sum_inv_aut
    ///
    /// Parameters
    /// ----------
    /// run : Run or None, optional
    ///     Execution controls; no FeynmanDiagram or numerator is constructed.
    #[pyo3(signature=(*,run=None))]
    fn count(&self, py: Python<'_>, run: Option<&PyRun>) -> PyResult<PyCounts> {
        let model = self.model.clone();
        execution::execute(
            py,
            model.clone(),
            Some(self),
            run,
            Some("Counting diagrams"),
            move |request, run| request.expect("request execution").count(model, &run),
        )
        .map(PyCounts)
    }
    /// Explain active criteria without searching.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> report = request.explain()
    /// >>> criteria = report.criteria
    fn explain(&self, py: Python<'_>) -> PyResult<PyPlanReport> {
        let model = self.model.clone();
        execution::execute(
            py,
            model.clone(),
            Some(self),
            None,
            None,
            move |request, _| request.expect("request execution").explain(&model),
        )
        .map(Into::into)
    }
    /// Render this request's physics criteria and active hooks as an HTML summary card.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> html = request._repr_html_()
    /// >>> assert "Generation request" in html
    fn _repr_html_(&self) -> String {
        let hooks = [
            ("prune_skeletons", self.prune_skeletons.is_some()),
            ("prune_dressings", self.prune_dressings.is_some()),
            ("select", self.select.is_some()),
        ]
        .into_iter()
        .filter_map(|(name, active)| active.then_some(name))
        .collect::<Vec<_>>();
        request_card_html(&self.inner, &self.model, &hooks)
    }
    /// Describe the current value.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Request`` class example:
    ///
    /// >>> print(request)
    fn __repr__(&self) -> PyResult<String> {
        // The native serialization owns all physical defaults and omits callable handles.
        // Add the actual Python execution preferences, without reporting dormant native hooks.
        let mut effective = serde_json::to_value(&self.inner)
            .map_err(|error| PyValueError::new_err(error.to_string()).with_rust_cause(&error))?;
        effective["prune_skeletons"] = self.prune_skeletons.is_some().into();
        effective["prune_dressings"] = self.prune_dressings.is_some().into();
        effective["class_dressings"] = self.inner.class_dressings().into();
        effective["select"] = self.select.is_some().into();
        effective["thread_safe_hooks"] = json!({
            "prune_skeletons": self.worker_hooks.skeletons,
            "prune_dressings": self.worker_hooks.dressings,
            "select": self.worker_hooks.select,
        });
        effective["check_heredity"] = self.check_heredity.into();
        Ok(format!("Request({effective})"))
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.prune_skeletons)?;
        visit.call(&self.prune_dressings)?;
        visit.call(&self.select)
    }
    #[gen_stub(skip)]
    fn __clear__(&mut self) {
        self.prune_skeletons = None;
        self.prune_dressings = None;
        self.select = None;
        self.worker_hooks = HookMask::default();
    }
}

// Registering a callback returns it unchanged; omitting it returns a decorator. Both
// overloads keep the common documentation, which Jedi shows for either call.
#[cfg(feature = "python-stubs")]
submit! {
    gen_methods_from_python! {
        r#"
        import typing

        class PyRequest:
            @typing.overload
            def prune_skeletons(
                self,
                callback: pyo3_stub_gen.RustType["SkeletonPredicate"],
                *,
                thread_safe: bool = False,
            ) -> pyo3_stub_gen.RustType["SkeletonPredicate"]:
                """
                Register a hereditary topology predicate and return the original callable.

                Use ``@request.prune_skeletons`` or ``@request.prune_skeletons(thread_safe=True)``.
                The predicate receives a scoped ``symbolica.community.graph.SkeletonView`` of each
                partial topology and returns ``False`` to prune it and every extension. Registration
                replaces the previous topology hook. Worker permission applies only to this hook;
                unmarked hooks and progress stay on the invoking thread.

                Examples
                --------
                Using the setup in the ``Request`` class example:

                >>> @request.prune_skeletons
                ... def no_self_edges(view):
                ...     return all(view.self_loops(v) == 0 for v in range(view.n_vertices))
                >>> assert request.count().complete

                Parameters
                ----------
                callback : Callable[[SkeletonView], bool] or None
                    Topology predicate. None returns a parameterized decorator.
                thread_safe : bool
                    Permit the existing predicate worker; mutable graph snapshots require False.
                """

            @typing.overload
            def prune_skeletons(
                self,
                callback: None = None,
                *,
                thread_safe: bool = False,
            ) -> pyo3_stub_gen.RustType["PredicateDecorator<SkeletonView>"]:
                """
                Register a hereditary topology predicate and return the original callable.

                Use ``@request.prune_skeletons`` or ``@request.prune_skeletons(thread_safe=True)``.
                The predicate receives a scoped ``symbolica.community.graph.SkeletonView`` of each
                partial topology and returns ``False`` to prune it and every extension. Registration
                replaces the previous topology hook. Worker permission applies only to this hook;
                unmarked hooks and progress stay on the invoking thread.

                Examples
                --------
                Using the setup in the ``Request`` class example:

                >>> @request.prune_skeletons
                ... def no_self_edges(view):
                ...     return all(view.self_loops(v) == 0 for v in range(view.n_vertices))
                >>> assert request.count().complete

                Parameters
                ----------
                callback : Callable[[SkeletonView], bool] or None
                    Topology predicate. None returns a parameterized decorator.
                thread_safe : bool
                    Permit the existing predicate worker; mutable graph snapshots require False.
                """

            @typing.overload
            def prune_dressings(
                self,
                callback: pyo3_stub_gen.RustType["DressingPredicate"],
                *,
                thread_safe: bool = False,
            ) -> pyo3_stub_gen.RustType["DressingPredicate"]:
                """
                Register a hereditary field-assignment predicate and return the original callable.

                Use ``@request.prune_dressings`` or ``@request.prune_dressings(thread_safe=True)``.
                The predicate receives a scoped ``symbolica.community.graph.DressingView`` of each
                partial particle assignment and returns ``False`` to prune it and every refinement.
                Registration replaces the previous dressing hook. States with unresolved flavour
                classes are skipped unless ``request.class_dressings = True`` opts in. An opted-in
                rejection must hold for every refinement. The scoped view expires after each call;
                retain an explicit graph snapshot only on the invoking thread.

                Examples
                --------
                Using the setup in the ``Request`` class example:

                >>> @request.prune_dressings(thread_safe=True)
                ... def no_gluon_ghosts(view):
                ...     return all(abs(getattr(stub.data, "pdg_code", 0)) != 9000005
                ...                for _, _, stub in view.edges() if stub is not None)
                >>> assert request.count(run=hep.diagram.Run(threads=1)).complete

                Parameters
                ----------
                callback : Callable[[DressingView], bool] or None
                    Field-assignment predicate. None returns a parameterized decorator.
                thread_safe : bool
                    Permit this hook to run on the existing predicate worker.
                """

            @typing.overload
            def prune_dressings(
                self,
                callback: None = None,
                *,
                thread_safe: bool = False,
            ) -> pyo3_stub_gen.RustType["PredicateDecorator<DressingView>"]:
                """
                Register a hereditary field-assignment predicate and return the original callable.

                Use ``@request.prune_dressings`` or ``@request.prune_dressings(thread_safe=True)``.
                The predicate receives a scoped ``symbolica.community.graph.DressingView`` of each
                partial particle assignment and returns ``False`` to prune it and every refinement.
                Registration replaces the previous dressing hook. States with unresolved flavour
                classes are skipped unless ``request.class_dressings = True`` opts in. An opted-in
                rejection must hold for every refinement. The scoped view expires after each call;
                retain an explicit graph snapshot only on the invoking thread.

                Examples
                --------
                Using the setup in the ``Request`` class example:

                >>> @request.prune_dressings(thread_safe=True)
                ... def no_gluon_ghosts(view):
                ...     return all(abs(getattr(stub.data, "pdg_code", 0)) != 9000005
                ...                for _, _, stub in view.edges() if stub is not None)
                >>> assert request.count(run=hep.diagram.Run(threads=1)).complete

                Parameters
                ----------
                callback : Callable[[DressingView], bool] or None
                    Field-assignment predicate. None returns a parameterized decorator.
                thread_safe : bool
                    Permit this hook to run on the existing predicate worker.
                """

            @typing.overload
            def select(
                self,
                callback: pyo3_stub_gen.RustType["DiagramPredicate"],
                *,
                thread_safe: bool = False,
            ) -> pyo3_stub_gen.RustType["DiagramPredicate"]:
                """
                Register a complete-diagram predicate and return the original callable.

                Use ``@request.select`` or ``@request.select(thread_safe=True)``. The predicate
                receives a scoped ``symbolica.community.graph.GenerationDiagramView`` of each complete
                diagram and returns ``False`` to drop it. Registration replaces the previous selection
                hook. This terminal predicate need not be hereditary.

                Examples
                --------
                Using the setup in the ``Request`` class example:

                >>> @request.select
                ... def two_vertices(view):
                ...     return view.n_vertices == 2
                >>> selected = request.generate()
                >>> assert all(len(diagram.rules) == 2 for diagram in selected)

                Parameters
                ----------
                callback : Callable[[GenerationDiagramView], bool] or None
                    Complete-diagram predicate. None returns a parameterized decorator.
                thread_safe : bool
                    Permit this hook to run on the existing predicate worker.
                """

            @typing.overload
            def select(
                self,
                callback: None = None,
                *,
                thread_safe: bool = False,
            ) -> pyo3_stub_gen.RustType["PredicateDecorator<DiagramView>"]:
                """
                Register a complete-diagram predicate and return the original callable.

                Use ``@request.select`` or ``@request.select(thread_safe=True)``. The predicate
                receives a scoped ``symbolica.community.graph.GenerationDiagramView`` of each complete
                diagram and returns ``False`` to drop it. Registration replaces the previous selection
                hook. This terminal predicate need not be hereditary.

                Examples
                --------
                Using the setup in the ``Request`` class example:

                >>> @request.select
                ... def two_vertices(view):
                ...     return view.n_vertices == 2
                >>> selected = request.generate()
                >>> assert all(len(diagram.rules) == 2 for diagram in selected)

                Parameters
                ----------
                callback : Callable[[GenerationDiagramView], bool] or None
                    Complete-diagram predicate. None returns a parameterized decorator.
                thread_safe : bool
                    Permit this hook to run on the existing predicate worker.
                """
        "#
    }
}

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
    ".feynkit-request .fk-req-kind{opacity:.65;font-size:.82em}",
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

/// Deterministic, script-free summary card for `Request._repr_html_()`.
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
         <span class=\"fk-req-stage\">{kind}</span>\
         <span class=\"fk-req-kind\">Generation request</span></div>\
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
            "<span class=\"fk-req-stage\">Amplitude</span>",
            "<span class=\"fk-req-kind\">Generation request</span>",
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
            "<span class=\"fk-req-stage\">Cross-section</span>",
            "Generation request",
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
/// >>> counts = process.amplitude(loops=hep.diagram.Loops.total(0)).count(run=run)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Run", module = "symbolica.community.hepkit.diagram")]
pub struct PyRun {
    inner: Run,
    progress: Option<Py<PyAny>>,
    thread_safe: bool,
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
        threads: Option<usize>,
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
    module.add_class::<PyRequest>()?;
    module.add_class::<PyRun>()?;
    module.add_class::<PyCancellationToken>()?;
    module.add_class::<PyGroupMember>()?;
    module.add_class::<PyDiagramGroup>()?;
    Ok(())
}

#[cfg(test)]
mod tests;
