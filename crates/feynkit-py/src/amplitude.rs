use crate::display;
use crate::display::PREVIEW_LIMIT;
use crate::render_settings::PyDiagramStyle;
use linnet_render_py::{PyDiagramView, PyRenderSettings};
use spynso3::display as tensor_display;
use spynso3::display::DisplaySettings;
use std::collections::BTreeMap;
use std::sync::Arc;

use feynkit_amplitude::{Amplitude, AmplitudeLeg, AmplitudeOptions, SquaredAmplitude};
use feynkit_graph::ExternalState;
use pyo3::exceptions::PyIndexError;
use pyo3::prelude::{
    Bound, Py, PyAny, PyAnyMethods, PyDictMethods, PyModuleMethods, PyRef, PyResult, Python,
    pyclass, pymethods,
};
use pyo3::types::{PyDict, PyModule};
use spynso3::expression::TensorExpression;
use spynso3::structure::SpensoSlot;
use symbolica::api::python::{ConvertibleToExpression, PythonExpression};
use symbolica::atom::Atom;

#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};
#[cfg(not(feature = "python-stubs"))]
use pyo3_stub_gen_derive::remove_gen_stub;

use crate::error;
use crate::explorer;
use crate::explorer::{MimeFilter, Source};
use crate::graph::PyFeynmanDiagram;
use crate::model::PyParticle;

/// One physical external state of a symbolic amplitude.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> generated = process.generate_diagrams(loops=0, name_prefix="D")
/// >>> diagram = generated.diagrams[0]
/// >>> amplitude = generated.to_amplitude()
/// >>> leg = amplitude.legs[0]
/// >>> state = (leg.index, leg.particle.name, leg.state)
/// >>> spin_sum = leg.particle.spin_sum(leg.momentum, leg.tensor_index, S("conjugate_index"))
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "AmplitudeLeg",
    module = "symbolica.community.hepkit.amplitude",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyAmplitudeLeg {
    inner: AmplitudeLeg,
    model: Arc<feynkit_model::Model>,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_amplitude)]
#[pymethods]
impl PyAmplitudeLeg {
    /// Stable external-leg label shared by every diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``AmplitudeLeg`` class example:
    ///
    /// >>> label = leg.index
    /// >>> assert label in [state.index for state in amplitude.legs]
    #[getter]
    fn index(&self) -> usize {
        self.inner.index
    }
    /// Model particle, including particle/antiparticle identity.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``AmplitudeLeg`` class example:
    ///
    /// >>> particle_name = leg.particle.name
    #[getter]
    fn particle(&self) -> PyParticle {
        PyParticle::new(self.inner.particle, self.model.clone())
    }
    /// Whether the state is incoming or outgoing.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``AmplitudeLeg`` class example:
    ///
    /// >>> incoming = [state for state in amplitude.legs if state.state == "incoming"]
    #[getter]
    fn state(&self) -> &'static str {
        match self.inner.state {
            ExternalState::Incoming => "incoming",
            ExternalState::Outgoing => "outgoing",
        }
    }
    /// Unindexed physical momentum P(index).
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``AmplitudeLeg`` class example:
    ///
    /// >>> external_momentum = leg.momentum
    #[getter]
    fn momentum(&self) -> PythonExpression {
        PythonExpression {
            expr: self.inner.momentum(),
        }
    }
    /// Bare label shared by this leg's spin and color slots.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``AmplitudeLeg`` class example:
    ///
    /// >>> spin_sum = leg.particle.spin_sum(leg.momentum, leg.tensor_index, S("bra"))
    #[getter]
    fn tensor_index(&self) -> PythonExpression {
        PythonExpression {
            expr: self.inner.index_atom(),
        }
    }
    /// Typed open spin/color slots attached to this physical state.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``AmplitudeLeg`` class example:
    ///
    /// >>> open_slots = leg.slots
    #[getter]
    fn slots(&self) -> Vec<SpensoSlot> {
        self.inner
            .slots
            .iter()
            .map(|&slot| SpensoSlot { slot })
            .collect()
    }
    /// Describe the state and its physical leg identity.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``AmplitudeLeg`` class example:
    ///
    /// >>> print(amplitude.legs[0])
    fn __repr__(&self) -> String {
        format!(
            "AmplitudeLeg(index={}, particle={:?}, state={:?})",
            self.inner.index,
            self.model.particle_by_id(self.inner.particle).unwrap().name,
            self.state()
        )
    }
}

/// A coherent sum of amputated, unintegrated Feynman-diagram operators.
///
/// Diagrams must describe the same external states in the same model. Named
/// couplings are expanded; model-declared real parameters and physical momenta
/// are real under conjugation. Complex parameters remain complex. Quadratic
/// denominators use the graph convention without widths or an i0 prescription.
/// Already-sewn forward diagrams are rejected. Convert a generated FeynmanDiagramSet with
/// ``to_amplitude()`` to preserve its allowed interference pairs. Constructing
/// ``Amplitude`` from a plain diagram sequence explicitly uses unrestricted pairing.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> generated = process.generate_diagrams(loops=0, name_prefix="D")
/// >>> diagram = generated.diagrams[0]
/// >>> amplitude = generated.to_amplitude()
/// >>> operator = amplitude.expression()
/// >>> adjoint = amplitude.conjugate().expression()
/// >>> squared = amplitude.squared().sum_spins(average_initial=True).sum_colors()
/// >>> scalar = squared.expression()
/// >>> scalar = scalar.contract(collect_chains=False, collect_traces=False)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Amplitude",
    module = "symbolica.community.hepkit.amplitude",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyAmplitude {
    pub(crate) inner: Amplitude,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[spenso_macros::track_usage(crate::citations::record_amplitude)]
#[pymethods]
impl PyAmplitude {
    /// Sum weighted diagram operators with matching graph external indices.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> amplitude = hep.Amplitude(list(generated))
    ///
    /// Parameters
    /// ----------
    /// diagrams : list[FeynmanDiagram]
    ///     Nonempty collection of complete, unsewn diagrams.
    /// dimension : int or Expression, optional
    ///     Lorentz dimension, default four. Bispinor spaces retain dimension four.
    /// real : list[Expression] or None, optional
    ///     Additional scalar expressions assumed real under conjugation.
    #[new]
    #[pyo3(signature = (diagrams, *, dimension=None, real=None))]
    pub(crate) fn new(
        diagrams: Vec<PyFeynmanDiagram>,
        dimension: Option<ConvertibleToExpression>,
        real: Option<Vec<PythonExpression>>,
    ) -> PyResult<Self> {
        let mut options = AmplitudeOptions::default();
        if let Some(dimension) = dimension {
            options.dimension = dimension
                .to_expression()
                .expr
                .as_view()
                .try_into()
                .map_err(error::amplitude_dimension)?;
        }
        options.real = real
            .unwrap_or_default()
            .into_iter()
            .map(|r| r.expr)
            .collect();
        if diagrams.iter().any(|d| !d.is_whole_diagram()) {
            return Err(error::AmplitudeError::new_err(
                "an amplitude requires complete diagrams, not selected regions",
            ));
        }
        Ok(Self {
            inner: Amplitude::new(diagrams.into_iter().map(|d| d.inner), options)
                .map_err(error::amplitude)?,
        })
    }

    /// Construct an amplitude from one complete diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> amplitude = hep.Amplitude.from_diagram(diagram)
    ///
    /// Parameters
    /// ----------
    /// diagram : FeynmanDiagram
    ///     Complete, unsewn source diagram.
    /// dimension : int or Expression, optional
    ///     Lorentz dimension, default four.
    /// real : list[Expression] or None, optional
    ///     Additional scalar reality assumptions.
    #[staticmethod]
    #[pyo3(signature = (diagram, *, dimension=None, real=None))]
    fn from_diagram(
        diagram: PyFeynmanDiagram,
        dimension: Option<ConvertibleToExpression>,
        real: Option<Vec<PythonExpression>>,
    ) -> PyResult<Self> {
        Self::new(vec![diagram], dimension, real)
    }

    /// Source diagrams, retaining weights, routing, and graph provenance.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> assert len(amplitude.diagrams) == len(generated.diagrams)
    #[getter]
    fn diagrams(&self) -> Vec<PyFeynmanDiagram> {
        self.inner
            .diagrams()
            .iter()
            .map(|d| PyFeynmanDiagram::from(Arc::clone(d)))
            .collect()
    }
    /// Physical external states in increasing external-label order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> external_states = [(leg.index, leg.particle.name) for leg in amplitude.legs]
    #[getter]
    fn legs(&self) -> Vec<PyAmplitudeLeg> {
        self.inner
            .legs()
            .iter()
            .map(|l| PyAmplitudeLeg {
                inner: l.clone(),
                model: self.inner.diagrams()[0].model_arc(),
            })
            .collect()
    }
    /// Individual weighted operators, with aligned external tensor ports.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> operators = amplitude.terms
    /// >>> assert len(operators) == len(amplitude.diagrams)
    #[getter]
    fn terms(&self, py: Python<'_>) -> PyResult<Vec<Py<TensorExpression>>> {
        self.inner
            .try_terms()
            .map_err(error::amplitude)?
            .iter()
            .map(|t| TensorExpression::from_structured(py, t.clone()))
            .collect()
    }
    /// The weighted operator of one diagram, constructing no other term.
    ///
    /// Negative indices count from the end, as for ``terms``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> first = amplitude.term(0)
    /// >>> last = amplitude.term(-1)
    ///
    /// Parameters
    /// ----------
    /// index : int
    ///     Position in ``diagrams``; negative values count from the end.
    ///
    /// Raises
    /// ------
    /// IndexError
    ///     If ``index`` is outside ``diagrams``.
    fn term(&self, py: Python<'_>, index: isize) -> PyResult<Py<TensorExpression>> {
        let count = self.inner.diagrams().len();
        let position = if index < 0 {
            count.checked_sub(index.unsigned_abs())
        } else {
            Some(index.unsigned_abs()).filter(|&position| position < count)
        };
        let term = position
            .map(|position| self.inner.term(position))
            .transpose()
            .map_err(error::amplitude)?
            .flatten()
            .ok_or_else(|| {
                PyIndexError::new_err(format!(
                    "term index {index} is out of range for {count} diagrams"
                ))
            })?;
        TensorExpression::from_structured(py, term.clone())
    }
    /// Whether this amplitude is the physical adjoint of its source diagrams.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> assert not amplitude.is_conjugated
    /// >>> assert amplitude.conjugate().is_conjugated
    #[getter]
    fn is_conjugated(&self) -> bool {
        self.inner.is_conjugated()
    }

    /// Return the complete operator as a Spenso tensor expression.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> operator = amplitude.expression()
    fn expression(&self, py: Python<'_>) -> PyResult<Py<TensorExpression>> {
        TensorExpression::from_structured(py, self.inner.expression().map_err(error::amplitude)?)
    }
    /// Conjugate scalar coefficients, color tensors, and Dirac chains.
    ///
    /// Physical external-leg labels are preserved across different fermion pairings.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> adjoint = amplitude.conjugate()
    fn conjugate(&self) -> PyResult<Self> {
        Ok(Self {
            inner: self.inner.conjugate().map_err(error::amplitude)?,
        })
    }
    /// Form the coherent square, including all interferences, with distinct ports.
    ///
    /// Spin/color sums and initial-state averages remain explicit operations.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> squared = amplitude.squared().sum_spins().sum_colors()
    fn squared(&self) -> PyResult<PySquaredAmplitude> {
        Ok(PySquaredAmplitude {
            inner: self.inner.squared().map_err(error::amplitude)?,
        })
    }
    /// Describe the retained diagrams, external states, and conjugation state.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> print(amplitude)
    fn __repr__(&self) -> String {
        format!(
            "Amplitude(diagrams={}, external_legs={}, conjugated={})",
            self.inner.diagrams().len(),
            self.inner.legs().len(),
            self.inner.is_conjugated()
        )
    }
    /// Prepare a browser-measured view of the amplitude's diagrams and weighted terms.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> from symbolica.community.graph import RenderSettings, DrawOptions
    /// >>> drawing = amplitude.render(config=RenderSettings(drawing=DrawOptions(node_radius=5)), max_diagrams=2)
    /// >>> snapshot = drawing.measured(browser="chromium")
    /// >>> html = snapshot.to_html()
    ///
    /// Parameters
    /// ----------
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation.
    /// config : RenderSettings, optional
    ///     Layout, labels, and stroke settings shared by all diagrams.
    /// max_diagrams : int or None, optional
    ///     Maximum displayed contributions (default 6); None includes all, 0 none.
    /// term_settings : DisplaySettings, optional
    ///     Tensor notation settings for each weighted contribution, and the default
    ///     tensor settings of half-edge indices in the diagrams.
    ///
    #[pyo3(signature = (*, config=None, style=None, max_diagrams=Some(6), term_settings=None),
        text_signature = "($self, *, config=None, style=None, max_diagrams=6, term_settings=None)")]
    fn render(
        &self,
        py: Python<'_>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        max_diagrams: Option<usize>,
        term_settings: Option<&DisplaySettings>,
    ) -> PyResult<PyDiagramView> {
        let total = self.inner.diagrams().len();
        let limit = max_diagrams.unwrap_or(total);
        let defaults = DisplaySettings::default();
        let settings = term_settings.unwrap_or(&defaults);
        // Diagrams print half-edge indices as the terms beside them, unless the
        // style selects its own tensor settings.
        let style = PyDiagramStyle::with_tensor_defaults(style, term_settings);
        // An explicit full rendering populates the contiguous term slice directly to
        // avoid retaining duplicate individual slots. A bounded preview materializes
        // only its displayed entries, even when they happen to be all of them.
        let terms = if max_diagrams.is_none() {
            self.inner
                .try_terms()
                .map_err(error::amplitude)?
                .iter()
                .map(|term| tensor_display::structured_to_html(py, term, settings, None))
                .collect::<PyResult<Vec<_>>>()?
        } else {
            (0..limit.min(total))
                .map_while(|index| self.inner.term(index).transpose())
                .map(|term| {
                    let term = term.map_err(error::amplitude)?;
                    tensor_display::structured_to_html(py, term, settings, None)
                })
                .collect::<PyResult<Vec<_>>>()?
        };
        display::collection_view(
            py,
            if self.inner.is_conjugated() {
                "Conjugate amplitude"
            } else {
                "Amplitude"
            },
            &format!(
                "{} diagrams · {} external legs",
                self.inner.diagrams().len(),
                self.inner.legs().len()
            ),
            self.inner
                .diagrams()
                .iter()
                .map(|diagram| PyFeynmanDiagram::from(Arc::clone(diagram))),
            Some(&terms),
            config,
            style.as_ref(),
            limit,
        )
    }
    /// Render compact diagram rows with weighted operators and expandable graphs.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(amplitude)
    ///
    /// Parameters
    /// ----------
    /// include : list[str] or None, optional
    ///     MIME types requested by the frontend; None allows all available types.
    /// exclude : list[str] or None, optional
    ///     MIME types omitted from the frontend response.
    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        let filter = MimeFilter { include, exclude };
        // Text alone needs no drawing, explorer index or term.
        if filter.plain_only() {
            return filter.plain_bundle(py);
        }
        explorer::preview_mimebundle(
            py,
            Source::Amplitude(self.inner.clone()),
            self.inner.diagrams()[0].model_arc(),
            || self.render(py, None, None, Some(PREVIEW_LIMIT), None),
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
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> explorer = amplitude.widget(selected=0)  # Requires marimo or anywidget.
    ///
    /// Parameters
    /// ----------
    /// selected : int or None, optional
    ///     Initial diagram index (supports negative Python indices); None opens the default view.
    #[pyo3(signature = (*, selected=None))]
    #[gen_stub(override_return_type(
        type_repr = "symbolica.community.hepkit.diagram._DiagramExplorer[symbolica.community.hepkit.diagram.FeynmanDiagram]",
        imports = ("symbolica.community.hepkit.diagram")
    ))]
    fn widget(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "typing.Optional[builtins.int]"))] selected: Option<
            &Bound<'_, PyAny>,
        >,
    ) -> PyResult<Py<PyAny>> {
        explorer::interactive_widget(
            py,
            Source::Amplitude(self.inner.clone()),
            self.inner.diagrams()[0].model_arc(),
            selected,
        )
    }

    /// Return Marimo MIME data with static output and an optional live widget.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Amplitude`` class example:
    ///
    /// >>> view = amplitude.render()
    /// >>> view  # static output is immediate; an optional widget refines label sizes
    /// >>> snapshot = view.measured(browser="chromium")
    fn _mime_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let source = Source::Amplitude(self.inner.clone());
        match explorer::live_mime(py, source, self.inner.diagrams()[0].model_arc())? {
            Some(live) => Ok(live),
            None => self
                .render(py, None, None, Some(PREVIEW_LIMIT), None)?
                ._mime_(py),
        }
    }
}

/// A coherent amplitude square with independent ket and bra tensor indices.
///
/// State sums return new objects; an already-summed leg raises AmplitudeError.
/// No phase-space integration, symmetry factor, flux, or state average is implicit.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> generated = process.generate_diagrams(loops=0, name_prefix="D")
/// >>> diagram = generated.diagrams[0]
/// >>> amplitude = generated.to_amplitude()
/// >>> squared = amplitude.squared()
/// >>> unpolarized = squared.sum_spins(average_initial=True).sum_colors(average_initial=True)
/// >>> tensor = unpolarized.expression()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "SquaredAmplitude",
    module = "symbolica.community.hepkit.amplitude",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PySquaredAmplitude {
    inner: SquaredAmplitude,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_amplitude)]
#[pymethods]
impl PySquaredAmplitude {
    /// Construct the coherent square of a single unsewn diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``SquaredAmplitude`` class example:
    ///
    /// >>> squared = hep.SquaredAmplitude.from_diagram(diagram)
    ///
    /// Parameters
    /// ----------
    /// diagram : FeynmanDiagram
    ///     Complete, unsewn source diagram.
    /// dimension : int or Expression, optional
    ///     Lorentz dimension, default four.
    /// real : list[Expression] or None, optional
    ///     Additional scalar reality assumptions.
    #[staticmethod]
    #[pyo3(signature = (diagram, *, dimension=None, real=None))]
    fn from_diagram(
        diagram: PyFeynmanDiagram,
        dimension: Option<ConvertibleToExpression>,
        real: Option<Vec<PythonExpression>>,
    ) -> PyResult<Self> {
        PyAmplitude::from_diagram(diagram, dimension, real)?.squared()
    }
    /// The original coherent amplitude and its source diagrams.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``SquaredAmplitude`` class example:
    ///
    /// >>> source_diagrams = squared.amplitude.diagrams
    #[getter]
    fn amplitude(&self) -> PyAmplitude {
        PyAmplitude {
            inner: self.inner.amplitude().clone(),
        }
    }
    /// External labels whose spin states have been summed.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``SquaredAmplitude`` class example:
    ///
    /// >>> summed = squared.sum_spins()
    /// >>> assert set(summed.spin_summed) == {leg.index for leg in amplitude.legs}
    #[getter]
    fn spin_summed(&self) -> Vec<usize> {
        self.inner.spin_summed().iter().copied().collect()
    }
    /// External labels whose color states have been summed.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``SquaredAmplitude`` class example:
    ///
    /// >>> summed = squared.sum_colors()
    /// >>> assert set(summed.color_summed) == {leg.index for leg in amplitude.legs}
    #[getter]
    fn color_summed(&self) -> Vec<usize> {
        self.inner.color_summed().iter().copied().collect()
    }
    /// Return the current tensor expression for further Spenso simplification.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``SquaredAmplitude`` class example:
    ///
    /// >>> tensor = squared.expression()
    /// >>> tensor = tensor.contract(collect_chains=False, collect_traces=False)
    fn expression(&self, py: Python<'_>) -> PyResult<Py<TensorExpression>> {
        TensorExpression::from_structured(py, self.inner.expression().clone())
    }
    /// Sum selected physical spin states, optionally averaging incoming states.
    ///
    /// Omitted legs selects all unsummed legs. Omitting a massless vector reference
    /// uses the covariant sum and requires a gauge-invariant amplitude. At most
    /// one colored massless vector leg, such as a gluon, may omit its reference
    /// across all sums of this square; otherwise AmplitudeError is raised because
    /// unphysical contributions require external ghosts. Multiple QED photons
    /// may use covariant sums under their Ward identities. This color-based guard
    /// does not establish gauge invariance for a custom model or incomplete amplitude.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``SquaredAmplitude`` class example:
    ///
    /// >>> unpolarized = squared.sum_spins(average_initial=True)
    /// >>> assert set(unpolarized.spin_summed) == {leg.index for leg in amplitude.legs}
    ///
    /// Parameters
    /// ----------
    /// legs : list[int] or None, optional
    ///     External labels to sum; default all remaining labels.
    /// average_initial : bool, optional
    ///     Divide each selected incoming completeness tensor by its state count.
    /// references : dict[int, Expression] or None, optional
    ///     Unindexed axial reference momentum per selected vector leg.
    /// spin_vectors : dict[int, Expression] or None, optional
    ///     Physical spin vector per selected massive Dirac leg.
    #[pyo3(signature = (legs=None, *, average_initial=false, references=None, spin_vectors=None))]
    fn sum_spins(
        &self,
        legs: Option<Vec<usize>>,
        average_initial: bool,
        references: Option<BTreeMap<usize, PythonExpression>>,
        spin_vectors: Option<BTreeMap<usize, PythonExpression>>,
    ) -> PyResult<Self> {
        let legs = legs.unwrap_or_else(|| {
            self.inner
                .amplitude()
                .legs()
                .iter()
                .map(|l| l.index)
                .filter(|i| !self.inner.spin_summed().contains(i))
                .collect()
        });
        let convert = |values: Option<BTreeMap<usize, PythonExpression>>| -> BTreeMap<usize, Atom> {
            values
                .unwrap_or_default()
                .into_iter()
                .map(|(i, e)| (i, e.expr))
                .collect()
        };
        Ok(Self {
            inner: self
                .inner
                .sum_spins(
                    &legs,
                    average_initial,
                    &convert(references),
                    &convert(spin_vectors),
                )
                .map_err(error::amplitude)?,
        })
    }
    /// Sum selected color states, optionally averaging incoming states.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``SquaredAmplitude`` class example:
    ///
    /// >>> color_averaged = squared.sum_colors(average_initial=True)
    ///
    /// Parameters
    /// ----------
    /// legs : list[int] or None, optional
    ///     External labels to sum; default all remaining labels.
    /// average_initial : bool, optional
    ///     Divide by the selected incoming color-space dimensions.
    #[pyo3(signature = (legs=None, *, average_initial=false))]
    fn sum_colors(&self, legs: Option<Vec<usize>>, average_initial: bool) -> PyResult<Self> {
        let legs = legs.unwrap_or_else(|| {
            self.inner
                .amplitude()
                .legs()
                .iter()
                .map(|l| l.index)
                .filter(|i| !self.inner.color_summed().contains(i))
                .collect()
        });
        Ok(Self {
            inner: self
                .inner
                .sum_colors(&legs, average_initial)
                .map_err(error::amplitude)?,
        })
    }
    /// Describe which external states have already been summed.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``SquaredAmplitude`` class example:
    ///
    /// >>> print(squared)
    fn __repr__(&self) -> String {
        format!(
            "SquaredAmplitude(diagrams={}, spin_summed={:?}, color_summed={:?})",
            self.inner.amplitude().diagrams().len(),
            self.spin_summed(),
            self.color_summed()
        )
    }
    /// Explore the current tensor expression with the interactive notebook pager.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``SquaredAmplitude`` class example:
    ///
    /// >>> viewer = squared.paged()
    /// >>> first_page = viewer.page()
    ///
    /// Parameters
    /// ----------
    /// page_size : int, optional
    ///     None uses automatic previews: compact products may be shown completely,
    ///     with 25 entries per page otherwise. An explicit size sets the maximum
    ///     entries per page, between 1 and 500. Rendering budgets may show fewer.
    /// settings : DisplaySettings, optional
    ///     Tensor notation, index labels, and presentation preferences.
    /// notation_source : str, optional
    ///     Unsupported by the direct MathML pager, as for TensorExpression.paged().
    #[pyo3(signature = (page_size=None, *, settings=None, notation_source=None))]
    fn paged(
        &self,
        py: Python<'_>,
        page_size: Option<usize>,
        settings: Option<PyRef<'_, DisplaySettings>>,
        notation_source: Option<String>,
    ) -> PyResult<Py<PyAny>> {
        let kwargs = PyDict::new(py);
        kwargs.set_item("settings", settings)?;
        kwargs.set_item("notation_source", notation_source)?;
        Ok(self
            .expression(py)?
            .bind(py)
            .call_method("paged", (page_size,), Some(&kwargs))?
            .unbind())
    }
    /// Present the current tensor expression with its interactive notebook display.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``SquaredAmplitude`` class example:
    ///
    /// >>> presentation = squared._display_()
    fn _display_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(self
            .expression(py)?
            .bind(py)
            .call_method0("_display_")?
            .unbind())
    }
    /// Return the tensor expression's static and optional live representations.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``SquaredAmplitude`` class example:
    ///
    /// >>> bundle = squared._repr_mimebundle_(include=["text/html"])
    /// >>> html = bundle["text/html"]
    ///
    /// Parameters
    /// ----------
    /// include : list[str], optional
    ///     MIME types to return, such as ``"text/html"``; None returns every supported
    ///     representation.
    /// exclude : list[str], optional
    ///     MIME types to leave out of the returned representations; None leaves out none.
    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        Ok(self
            .expression(py)?
            .bind(py)
            .call_method1("_repr_mimebundle_", (include, exclude))?
            .unbind())
    }
    /// Render the current tensor expression with Spenso's printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``SquaredAmplitude`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(squared)
    fn _repr_html_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(self
            .expression(py)?
            .bind(py)
            .call_method0("_repr_html_")?
            .unbind())
    }
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyAmplitude>()?;
    module.add_class::<PySquaredAmplitude>()?;
    module.add_class::<PyAmplitudeLeg>()?;
    Ok(())
}
