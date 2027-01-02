use std::collections::BTreeMap;
use std::path::PathBuf;
use std::sync::Arc;

use feynkit_generator::ParticleSelector;
use feynkit_graph::symbols;
use feynkit_model::{
    ComplexValue, Coupling, CouplingId, EvaluatedValues, EvaluationRequest, LorentzStructure,
    LorentzStructureId, Model, ModelError, ModelEvaluator, ModelExpression, ModelFormFactor,
    ModelFormFactorId, ModelFunction, ModelFunctionId, Parameter, ParameterCard, ParameterId,
    ParameterNature, ParameterType, Particle, ParticleId, Propagator, PropagatorId,
    RegularizationScheme, VertexRole, VertexRule, VertexRuleId,
};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::Bound;
use pyo3::prelude::Py;
use pyo3::prelude::PyAnyMethods;
use pyo3::prelude::PyDictMethods;
use pyo3::prelude::PyErr;
use pyo3::prelude::PyModuleMethods;
use pyo3::prelude::PyRef;
use pyo3::prelude::PyResult;
use pyo3::prelude::Python;
use pyo3::prelude::pyclass;
use pyo3::prelude::pymethods;
use pyo3::types::{PyAny, PyBool, PyBoolMethods, PyComplex, PyDict, PyModule, PyTypeMethods};
use pyo3::{Borrowed, FromPyObject};

#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{
    gen_methods_from_python, gen_stub_pyclass, gen_stub_pyclass_enum, gen_stub_pymethods,
};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::inventory::submit;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::{PyStubType, TypeInfo};

use crate::display;
use crate::error;
use crate::generation::{PyProcess, SelectorInput};
use idenso::display::TensorDisplaySettings;
use spenso::network::tags::mathml;
use spynso3::expression::TensorExpression;
use symbolica::api::python;
use symbolica::api::python::{ConvertibleToExpression, PythonExpression};
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::parser::ParseSettings;
use symbolica::symbol;

fn complex_value<'py>(py: Python<'py>, value: ComplexValue) -> Bound<'py, PyComplex> {
    PyComplex::from_doubles(py, value.re, value.im)
}

fn display_value(value: Option<ComplexValue>) -> String {
    match value {
        Some(v) if v.im == 0.0 => v.re.to_string(),
        Some(v) => format!("{} {:+}i", v.re, v.im),
        None => "not evaluated".to_owned(),
    }
}

/// A particle species in a loaded interaction model.
///
/// Particle records expose the signed PDG code, spin and color
/// representations, electric charge, and the parameters used for mass and
/// width.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> electron = model.particle_by_pdg(11)
/// >>> assert electron.name == "e-"
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Particle",
    module = "symbolica.community.hepkit.model",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyParticle {
    id: ParticleId,
    model: Arc<Model>,
}

impl PyParticle {
    pub(crate) fn new(id: ParticleId, model: Arc<Model>) -> Self {
        Self { id, model }
    }

    fn inner(&self) -> &Particle {
        self.model.particle_by_id(self.id).unwrap()
    }

    pub(crate) fn selector(&self) -> feynkit_generator::ParticleSelector {
        feynkit_generator::ParticleSelector::Id {
            particle: self.id,
            model: self.model.fingerprint(),
        }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyParticle {
    /// Construct the identity on this particle's color space.
    ///
    /// The bare ``left`` index carries the particle representation; ``right``
    /// carries its dual. Antiquarks and antisextets reverse the dual orientation.
    /// Supports UFO singlet, fundamental, sextet and adjoint representations.
    /// ``average=True`` divides by the number of color states (1, 3, 6 or 8).
    /// This sums color only; spin sums and color-algebra simplification remain
    /// separate operations. To close an existing tensor, use indices whose
    /// slots are dual to the open color slots of that tensor.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> from symbolica import S
    /// >>> i, j = S("i", "j")
    /// >>> color_projector = model.particle_by_pdg(5).color_sum(i, j, average=True)
    /// >>> model.particle_by_pdg(11).color_sum(i, j) == 1
    /// True
    ///
    /// Parameters
    /// ----------
    /// left : Expression
    ///     Bare index in the particle's color representation.
    /// right : Expression
    ///     Bare index in its dual representation.
    /// average : bool, optional
    ///     Divide by the number of color states. Defaults to ``False``.
    ///
    /// Returns
    /// -------
    /// Expression
    ///     Spenso color identity, or one for a color singlet.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the particle's UFO color representation is unsupported.
    #[pyo3(signature = (left, right, *, average=false))]
    fn color_sum(
        &self,
        left: &PythonExpression,
        right: &PythonExpression,
        average: bool,
    ) -> PyResult<PythonExpression> {
        let sum = feynkit_amplitude::ColorSum::new(self.inner())
            .map_err(|error| PyValueError::new_err(error.to_string()))?
            .averaged(average);
        Ok(PythonExpression {
            expr: sum.expression([left.expr.clone(), right.expr.clone()]),
        })
    }

    /// Construct this particle's external-state spin or polarization sum.
    ///
    /// Return an ordinary Symbolica expression using Spenso gamma matrices
    /// and metrics. Indices are bare symbols; momentum and reference are
    /// unindexed symbols or labeled calls such as ``Q(1)``. The calculation
    /// defaults to four-dimensional external states. ``dimension`` changes the
    /// Lorentz dimension while Dirac spinor slots retain dimension four.
    /// Massive vectors use the Proca
    /// projector. For massless vectors, supply a reference for a physical
    /// axial sum, or omit it for the covariant sum of a gauge-invariant
    /// amplitude. Subsequent kinematic substitutions must enforce on-shell
    /// conditions and a nonzero momentum-reference scalar product.
    ///
    /// For a massive Dirac particle, ``spin_vector`` selects one physical spin
    /// state instead of summing states. Supply a dimensionless unindexed vector
    /// satisfying ``p.s = 0`` and ``s.s = -1``: the rest-frame spin direction,
    /// boosted with the particle. The same projector sign applies to fermions
    /// and antifermions; do not reverse this vector for an antiparticle.
    /// This option requires ``average=False`` and four Lorentz dimensions.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> from symbolica import S
    /// >>> p, i, j = S("p", "i", "j")
    /// >>> projector = model.particle("e-").spin_sum(p, i, j, average=True)
    /// >>> polarized = model.particle("ta-").spin_sum(p, i, j, spin_vector=S("s"))
    /// >>> dimensional = model.particle("g").spin_sum(p, i, j, dimension=S("D"))
    /// >>> six_dimensional = model.particle("g").spin_sum(p, i, j, dimension=6)
    ///
    /// Parameters
    /// ----------
    /// momentum : Expression
    ///     Unindexed external momentum.
    /// left : Expression
    ///     Open index on the amplitude.
    /// right : Expression
    ///     Open index on the conjugate amplitude.
    /// average : bool
    ///     Divide by two for Dirac fermions, D-2 for massless vectors, or D-1
    ///     for massive vectors. Scalars have one state.
    /// dimension : Expression | int | None
    ///     Integer, symbolic or composite Lorentz dimension, such as
    ///     ``4 - 2*eps``; defaults to four. Dirac spinor slots and their trace
    ///     dimension stay four. To use a fixed two-state vector average at
    ///     symbolic D, leave average=False and divide the result by two.
    /// reference : Expression | None
    ///     Axial reference momentum for a massless vector; need not be null.
    /// covariant : bool
    ///     Use the Feynman-gauge vector numerator even for a massive vector.
    /// spin_vector : Expression | None
    ///     Physical spin vector of a massive Dirac state, with ``p.s = 0`` and
    ///     ``s.s = -1``. Requires ``average=False``; ``None`` sums both states.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If ``spin_vector`` is used with averaging, a massless particle, or
    ///     a particle other than a Dirac fermion, non-four-dimensional Lorentz
    ///     slots, or is not an unindexed name. Also raised for an invalid
    ///     dimension, a concrete dimension with no physical vector states, or
    ///     ``average=True`` for a vector particle in a subspace ``slice(D, offset, length)``.
    #[pyo3(signature = (momentum, left, right, *, average=false, reference=None, covariant=false, spin_vector=None, dimension=None))]
    #[allow(clippy::too_many_arguments)]
    fn spin_sum(
        &self,
        momentum: &PythonExpression,
        left: &PythonExpression,
        right: &PythonExpression,
        average: bool,
        reference: Option<&PythonExpression>,
        covariant: bool,
        spin_vector: Option<&PythonExpression>,
        dimension: Option<ConvertibleToExpression>,
    ) -> PyResult<PythonExpression> {
        let sum = feynkit_amplitude::SpinSum::new(self.inner(), &self.model)
            .map_err(|error| PyValueError::new_err(error.to_string()))?
            .with_dimension(
                &dimension
                    .map_or_else(|| symbolica::atom::Atom::num(4), |d| d.to_expression().expr),
            )
            .map_err(|error| PyValueError::new_err(error.to_string()))?
            .averaged(average)
            .covariant(covariant);
        sum.expression(
            &momentum.expr,
            [left.expr.clone(), right.expr.clone()],
            reference.map(|reference| &reference.expr),
            spin_vector.map(|spin_vector| &spin_vector.expr),
        )
        .map(|expr| PythonExpression { expr })
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// Sum paired generated external wavefunctions for one edge.
    ///
    /// Replace this particle's wavefunction and its adjoint using the same
    /// completeness relation as ``spin_sum``. The expression may be a sewn
    /// diagram's ``projector_expression()`` or a squared amplitude. Only pairs
    /// with the supplied edge label are replaced; unpaired wavefunctions stay
    /// unchanged. Scalar particles have no external wavefunction factors.
    /// Vector wavefunction slots must use the requested Lorentz dimension.
    /// External states default to four dimensions; reference and gauge conventions
    /// are those of ``spin_sum``. For a massive Dirac particle, ``spin_vector``
    /// selects the same physical spin state as in ``spin_sum``, including for
    /// antiparticles. This does not sum color, conjugate amplitudes, or apply
    /// graph symmetry factors.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> from symbolica import S, E
    /// >>> from symbolica.community import hepkit as hep
    /// >>> model = hep.Model.standard_model()
    /// >>> diagram = model.process(["e-", "e+"], ["mu-", "mu+"]).generate_diagrams(loops=0, name_prefix="D").diagrams[0]
    /// >>> electron = model.particle("e-")
    /// >>> projector = diagram.projector_expression()
    /// >>> spin_summed = electron.sum_spins(projector, S("gammalooprs::P")(1), edge=1)
    ///
    /// Parameters
    /// ----------
    /// expression : Expression
    ///     Projector or squared expression containing paired wavefunctions.
    /// momentum : Expression
    ///     Unindexed external momentum in the physical particle direction.
    /// edge : int
    ///     Generated edge label of the pair to replace.
    /// average : bool
    ///     Divide by two for Dirac fermions, D-2 for massless vectors, or D-1
    ///     for massive vectors. Scalars have one state.
    /// dimension : Expression | int | None
    ///     Integer, symbolic or composite Lorentz dimension, such as
    ///     ``4 - 2*eps``; defaults to four. Dirac spinor slots and their trace
    ///     dimension stay four. To use a fixed two-state vector average at
    ///     symbolic D, leave average=False and divide the result by two.
    /// reference : Expression | None
    ///     Axial reference for a massless vector; need not be null.
    /// covariant : bool
    ///     Use the Feynman-gauge vector numerator even for a massive vector.
    /// spin_vector : Expression | None
    ///     Physical spin vector of a massive Dirac state, with ``p.s = 0`` and
    ///     ``s.s = -1``. Requires ``average=False``; ``None`` sums both states.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If ``spin_vector`` is used with averaging, a massless particle, or
    ///     a particle other than a Dirac fermion, non-four-dimensional Lorentz
    ///     slots, or is not an unindexed name. Also raised for an invalid
    ///     dimension, a concrete dimension with no physical vector states, or
    ///     ``average=True`` for a vector particle in a subspace ``slice(D, offset, length)``.
    #[pyo3(signature = (expression, momentum, *, edge, average=false, reference=None, covariant=false, spin_vector=None, dimension=None))]
    #[allow(clippy::too_many_arguments)]
    fn sum_spins(
        &self,
        expression: &PythonExpression,
        momentum: &PythonExpression,
        edge: usize,
        average: bool,
        reference: Option<&PythonExpression>,
        covariant: bool,
        spin_vector: Option<&PythonExpression>,
        dimension: Option<ConvertibleToExpression>,
    ) -> PyResult<PythonExpression> {
        feynkit_amplitude::SpinSum::new(self.inner(), &self.model)
            .map_err(|error| PyValueError::new_err(error.to_string()))?
            .with_dimension(
                &dimension
                    .map_or_else(|| symbolica::atom::Atom::num(4), |d| d.to_expression().expr),
            )
            .map_err(|error| PyValueError::new_err(error.to_string()))?
            .averaged(average)
            .covariant(covariant)
            .apply(
                &expression.expr,
                &momentum.expr,
                edge,
                reference.map(|reference| &reference.expr),
                spin_vector.map(|spin_vector| &spin_vector.expr),
            )
            .map(|expr| PythonExpression { expr })
            .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// Typst math label without dollar delimiters, or None if not supplied.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> hep.Model.phi4().particle("phi").typstname
    /// 'phi'
    #[getter]
    fn typstname(&self) -> Option<&str> {
        self.inner().typstname.as_deref()
    }

    /// Typst math label of the antiparticle without dollar delimiters,
    /// or None if not supplied.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> hep.Model.phi4().particle("phi").antitypstname
    /// 'phi'
    #[getter]
    fn antitypstname(&self) -> Option<&str> {
        self.inner().antitypstname.as_deref()
    }

    /// Return the particle name used by the model.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> assert electron.name == "e-"
    #[getter]
    fn name(&self) -> &str {
        &self.inner().name
    }

    /// Return the name of the corresponding antiparticle.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> assert electron.antiname == "e+"
    #[getter]
    fn antiname(&self) -> &str {
        &self
            .model
            .particle_by_id(self.inner().antiparticle)
            .unwrap()
            .name
    }

    /// Return the corresponding antiparticle from the same model.
    ///
    /// Self-conjugate particles map to themselves.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> electron = model.particle_by_pdg(11)
    /// >>> electron.antiparticle.name
    /// 'e+'
    /// >>> model.particle_by_pdg(22).antiparticle.name  # the photon is self-conjugate
    /// 'a'
    #[getter]
    fn antiparticle(&self) -> PyResult<PyParticle> {
        Ok(Self::new(
            self.inner().antiparticle,
            Arc::clone(&self.model),
        ))
    }

    /// Return the signed Particle Data Group code.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle("e-").pdg_code
    /// 11
    #[getter]
    fn pdg_code(&self) -> i64 {
        self.inner().pdg_code
    }

    /// Return the UFO spin code ``2S + 1`` (negative for ghost fields).
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle_by_pdg(11).spin  # spin-1/2 electron
    /// 2
    #[getter]
    fn spin(&self) -> i64 {
        self.inner().spin
    }

    /// Return the signed UFO SU(3) color representation code.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle_by_pdg(11).color  # color-singlet electron
    /// 1
    #[getter]
    fn color(&self) -> i64 {
        self.inner().color
    }

    /// Return the name of the particle's mass parameter.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> particle = model.particle_by_pdg(13)
    /// >>> mass = model.parameter(particle.mass_parameter)
    #[getter]
    fn mass_parameter(&self) -> &str {
        &self.model.parameter_by_id(self.inner().mass).unwrap().name
    }

    /// Return the name of the particle's width parameter.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> particle = model.particle_by_pdg(23)
    /// >>> width = model.parameter(particle.width_parameter)
    #[getter]
    fn width_parameter(&self) -> &str {
        &self.model.parameter_by_id(self.inner().width).unwrap().name
    }

    /// Exact symbolic mass, with the UFO ZERO parameter represented as zero.
    /// Other parameters remain symbolic, even when their current value is zero.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle("c").mass
    #[getter]
    fn mass(&self) -> PythonExpression {
        self.inner().symbolic_mass(&self.model).into()
    }

    /// Signed symbolic electric charge Q e, including the model's coupling.
    /// An electron has charge ``-e`` and a positron ``+e``. Neutral particles
    /// return exact zero. Use ``charge`` for the dimensionless charge Q.
    /// The unit charge is inferred from minimal photon (PDG 22) interactions
    /// with fermions or scalars, including their Lorentz normalization; no
    /// parameter name is assumed. Use ``-electron.electric_charge`` for positive e.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> qed_model = hep.Model.qed()
    /// >>> electron = qed_model.particle("e-")
    /// >>> mass, charge = electron.mass, electron.electric_charge
    /// >>> assert electron.antiparticle.electric_charge == -charge
    /// >>> assert qed_model.particle("a").electric_charge == 0
    ///
    /// Raises
    /// ------
    /// ModelError
    ///     If a charged particle's model has no supported minimal photon vertex,
    ///     or its photon vertices imply inconsistent unit charges.
    #[getter]
    fn electric_charge(&self) -> PyResult<PythonExpression> {
        self.inner()
            .electric_charge(&self.model)
            .map(Into::into)
            .map_err(error::model)
    }

    /// Electric charge in units of e, as an exact Symbolica expression.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle("c").charge
    #[getter]
    fn charge(&self) -> PythonExpression {
        Atom::num(self.inner().charge.clone()).into()
    }

    /// Hypercharge in Q = T3 + Y/2; left-handed for fermions.
    /// None means absent, undefined, or unspecified, rather than zero.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle("c").y_charge
    #[getter]
    fn y_charge(&self) -> Option<PythonExpression> {
        self.inner().y_charge.clone().map(|y| Atom::num(y).into())
    }

    /// Right-handed fermion hypercharge in Q = T3 + Y/2, if specified.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle("c").y_charge_right
    #[getter]
    fn y_charge_right(&self) -> Option<PythonExpression> {
        self.inner()
            .y_charge_right
            .clone()
            .map(|y| Atom::num(y).into())
    }

    /// Third weak-isospin component Q - Y/2; left-handed for fermions.
    /// Antiparticle chiralities are exchanged by charge conjugation.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle("c").weak_isospin
    #[getter]
    fn weak_isospin(&self) -> Option<PythonExpression> {
        self.inner().weak_isospin().map(|t| Atom::num(t).into())
    }

    /// Right-handed fermion third weak-isospin component, if specified.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle("c").weak_isospin_right
    #[getter]
    fn weak_isospin_right(&self) -> Option<PythonExpression> {
        self.inner()
            .weak_isospin_right()
            .map(|t| Atom::num(t).into())
    }

    /// Report whether this object represents an antiparticle.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle_by_pdg(11).is_antiparticle
    /// False
    #[getter]
    fn is_antiparticle(&self) -> bool {
        self.inner().is_antiparticle()
    }

    /// Report whether the particle is its own antiparticle.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle_by_pdg(22).is_self_antiparticle
    /// True
    #[getter]
    fn is_self_antiparticle(&self) -> bool {
        self.model.particle_is_self_conjugate(self.id)
    }

    /// Report whether the particle has fermionic spin.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle_by_pdg(11).is_fermion
    /// True
    #[getter]
    fn is_fermion(&self) -> bool {
        self.inner().is_fermion()
    }

    /// Report whether the particle's mass parameter is zero.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> model.particle_by_pdg(22).is_massless
    /// True
    #[getter]
    fn is_massless(&self) -> bool {
        self.model.particle_is_massless(self.id)
    }

    /// Summarize the defining data as well as the name and PDG code.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> print(model.particle_by_pdg(11))
    fn __repr__(&self) -> String {
        format!(
            "Particle({:?}, pdg={}, antiparticle={:?}, spin={}, color={}, charge={}, mass={}, width={})",
            self.name(),
            self.pdg_code(),
            self.model
                .particle_by_id(self.inner().antiparticle)
                .unwrap()
                .name,
            self.spin(),
            self.color(),
            self.inner().charge,
            self.mass_parameter(),
            self.width_parameter()
        )
    }

    /// Display the model member's physical data and defining expressions.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(electron)
    fn _repr_html_(&self, py: Python<'_>) -> PyResult<String> {
        let p = self.inner();
        let spin = if p.is_ghost() {
            "ghost".to_owned()
        } else {
            format!(
                "{} (UFO {})",
                symbolica::domains::rational::Rational::from((p.spin - 1, 2)),
                p.spin
            )
        };
        let mut rows = vec![
            ("PDG", p.pdg_code.to_string()),
            (
                "Antiparticle",
                display::escape_html(&self.model.particle_by_id(p.antiparticle).unwrap().name),
            ),
            ("Spin", spin),
            ("Color", p.color.to_string()),
            ("Charge", display::expression_html(py, self.charge())?),
            ("Mass", display::expression_html(py, self.mass())?),
            (
                "Width",
                display::expression_html(py, p.symbolic_width(&self.model).into())?,
            ),
            (
                "Ghost / lepton number",
                format!("{} / {}", p.ghost_number, p.lepton_number),
            ),
            (
                "Propagating / Goldstone",
                format!("{} / {}", p.propagating, p.goldstone),
            ),
        ];
        if let Some(y) = self.y_charge() {
            rows.push(("Hypercharge (left)", display::expression_html(py, y)?));
        }
        if let Some(y) = self.y_charge_right() {
            rows.push(("Hypercharge (right)", display::expression_html(py, y)?));
        }
        Ok(display::record_html("Particle", self.name(), &rows))
    }

    /// Write the complete text summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Particle`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(electron)
    ///
    /// Parameters
    /// ----------
    /// pretty : object
    ///     IPython pretty printer receiving the text.
    /// cycle : bool
    ///     Whether the object occurs recursively in the current display.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "Particle(...)".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

/// Whether a model parameter is supplied externally or derived internally.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> nature = hep.model.ParameterNature.EXTERNAL
/// >>> external = [p for p in model.parameters if p.nature == nature]
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass_enum)]
#[pyclass(
    name = "ParameterNature",
    module = "symbolica.community.hepkit.model",
    rename_all = "SCREAMING_SNAKE_CASE",
    frozen,
    eq,
    eq_int,
    from_py_object
)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PyParameterNature {
    External,
    Internal,
}

impl From<ParameterNature> for PyParameterNature {
    fn from(value: ParameterNature) -> Self {
        match value {
            ParameterNature::External => Self::External,
            ParameterNature::Internal => Self::Internal,
        }
    }
}

/// Whether a model parameter is real-valued or complex-valued.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> real_parameters = [p for p in model.parameters
/// ...                    if p.parameter_type == hep.model.ParameterType.REAL]
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass_enum)]
#[pyclass(
    name = "ParameterType",
    module = "symbolica.community.hepkit.model",
    rename_all = "SCREAMING_SNAKE_CASE",
    frozen,
    eq,
    eq_int,
    from_py_object
)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PyParameterType {
    Real,
    Complex,
}

impl From<ParameterType> for PyParameterType {
    fn from(value: ParameterType) -> Self {
        match value {
            ParameterType::Real => Self::Real,
            ParameterType::Complex => Self::Complex,
        }
    }
}

/// A numerical or symbolic parameter in a particle-physics model.
///
/// External parameters carry parameter-card coordinates and values; internal
/// parameters carry expressions derived from the external inputs.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> mass = model.parameter("MM")
/// >>> assert mass.nature == hep.model.ParameterNature.EXTERNAL
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Parameter",
    module = "symbolica.community.hepkit.model",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyParameter {
    id: ParameterId,
    model: Arc<Model>,
}

impl PyParameter {
    fn new(id: ParameterId, model: Arc<Model>) -> Self {
        Self { id, model }
    }

    fn inner(&self) -> &Parameter {
        self.model.parameter_by_id(self.id).unwrap()
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyParameter {
    /// Return the symbolic reference used by this model's expressions.
    /// TeX and Typst output use ``texname`` and ``typstname``, respectively. Plain output keeps
    /// its symbolic name; no defining expression or numerical value is substituted.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> model = hep.Model.standard_model()
    /// >>> reference = model.parameter("ee").symbol
    /// >>> mass = model.parameter("Me").symbol
    /// >>> assert "m_e" in (mass**2).to_latex()
    #[getter]
    fn symbol(&self) -> PythonExpression {
        Atom::var(symbol!(&format!("UFO::{}", self.inner().name))).into()
    }

    /// The model's presentation MathML fragment for this symbol, or None when absent.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> assert "<msub>" in hep.Model.standard_model().parameter("Me").mathmlname
    #[getter]
    fn mathmlname(&self) -> Option<&str> {
        self.inner().mathmlname.as_ref().map(|label| label.as_str())
    }

    /// Typst math label without dollar delimiters, or None if not supplied.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> hep.Model.phi4().parameter("lam").typstname
    /// 'lambda'
    #[getter]
    fn typstname(&self) -> Option<&str> {
        self.inner().typstname.as_deref()
    }

    /// Return the parameter name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Parameter`` class example:
    ///
    /// >>> assert mass.name == "MM"
    #[getter]
    fn name(&self) -> &str {
        &self.inner().name
    }

    /// The model's LaTeX display label, or None when no label was supplied.
    /// Typst output uses ``typstname`` independently.
    ///
    /// >>> hep.Model.standard_model().parameter("ee").texname
    /// 'e'
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Parameter`` class example:
    ///
    /// >>> label = model.parameter("ee").texname
    /// >>> assert label == "e"
    #[getter]
    fn texname(&self) -> Option<&str> {
        self.inner().texname.as_deref()
    }

    /// Return the Les Houches block name, when defined.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Parameter`` class example:
    ///
    /// >>> mass = model.parameter(model.particle_by_pdg(13).mass_parameter)
    /// >>> mass.lhablock
    /// 'MASS'
    #[getter]
    fn lhablock(&self) -> Option<String> {
        self.inner().lhablock.clone()
    }

    /// Return the Les Houches entry indices, when defined.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Parameter`` class example:
    ///
    /// >>> mass = model.parameter(model.particle_by_pdg(13).mass_parameter)
    /// >>> mass.lhacode
    /// [13]
    #[getter]
    fn lhacode(&self) -> Option<Vec<usize>> {
        self.inner().lhacode.clone()
    }

    /// Return whether the parameter is external or internal.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Parameter`` class example:
    ///
    /// >>> mass = model.parameter(model.particle_by_pdg(13).mass_parameter)
    /// >>> mass.nature == hep.model.ParameterNature.EXTERNAL
    /// True
    #[getter]
    fn nature(&self) -> PyParameterNature {
        self.inner().nature.clone().into()
    }

    /// Return whether the parameter is real or complex.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Parameter`` class example:
    ///
    /// >>> mass = model.parameter(model.particle_by_pdg(13).mass_parameter)
    /// >>> mass.parameter_type == hep.model.ParameterType.REAL
    /// True
    #[getter]
    fn parameter_type(&self) -> PyParameterType {
        self.inner().parameter_type.clone().into()
    }

    /// Return the evaluated value as a Python ``complex`` number.
    ///
    /// Raises :class:`ModelError` when this parameter has not been evaluated.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Parameter`` class example:
    ///
    /// >>> mass_value = model.parameter("MM").value
    /// >>> print("mass:", mass_value.real, "width component:", mass_value.imag)
    #[getter]
    fn value<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyComplex>> {
        self.inner()
            .value
            .map(|value| complex_value(py, value))
            .ok_or_else(|| {
                error::ModelError::new_err(format!(
                    "parameter {:?} has not been evaluated",
                    self.inner().name
                ))
            })
    }

    /// Return the defining expression for an internal parameter.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Parameter`` class example:
    ///
    /// >>> internal = next(p for p in model.parameters if p.expression is not None)
    /// >>> formula = internal.expression
    #[getter]
    fn expression(&self) -> Option<PythonExpression> {
        self.inner()
            .expression
            .clone()
            .map(|expr| PythonExpression { expr })
    }

    /// Summarize the defining data as well as the parameter name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Parameter`` class example:
    ///
    /// >>> print(model.parameter(model.particle_by_pdg(13).mass_parameter))
    fn __repr__(&self) -> String {
        format!(
            "Parameter({:?}, {:?}, {:?}, expression={}, value={})",
            self.name(),
            self.inner().nature,
            self.inner().parameter_type,
            self.inner().expression.as_ref().map_or_else(
                || "external input".to_owned(),
                AtomCore::to_canonical_string
            ),
            display_value(self.inner().value)
        )
    }

    /// Display the model member's physical data and defining expressions.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Parameter`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(mass)
    fn _repr_html_(&self, py: Python<'_>) -> PyResult<String> {
        let p = self.inner();
        let mut rows = vec![
            (
                "Symbol",
                display::expression_html(
                    py,
                    PythonExpression {
                        expr: Atom::var(symbol!(&format!("UFO::{}", p.name))),
                    },
                )?,
            ),
            (
                "Nature / type",
                format!("{:?} / {:?}", p.nature, p.parameter_type),
            ),
            ("Value", display::escape_html(&display_value(p.value))),
        ];
        if let Some(expression) = self.expression() {
            rows.push(("Definition", display::expression_html(py, expression)?));
        }
        if let Some(block) = &p.lhablock {
            rows.push((
                "LHA entry",
                display::escape_html(&format!(
                    "{} {:?}",
                    block,
                    p.lhacode.as_deref().unwrap_or_default()
                )),
            ));
        }
        Ok(display::record_html("Parameter", self.name(), &rows))
    }

    /// Write the complete text summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Parameter`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(mass)
    ///
    /// Parameters
    /// ----------
    /// pretty : object
    ///     IPython pretty printer receiving the text.
    /// cycle : bool
    ///     Whether the object occurs recursively in the current display.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "Parameter(...)".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

/// A coupling coefficient associated with interaction vertices.
///
/// Couplings retain their symbolic expression, perturbative coupling orders,
/// and evaluated complex value when the model has been numerically resolved.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> coupling = model.couplings[0]
/// >>> orders = coupling.orders
/// >>> formula = coupling.expression
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Coupling",
    module = "symbolica.community.hepkit.model",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyCoupling {
    id: CouplingId,
    model: Arc<Model>,
}

impl PyCoupling {
    fn new(id: CouplingId, model: Arc<Model>) -> Self {
        Self { id, model }
    }

    fn inner(&self) -> &Coupling {
        self.model.coupling_by_id(self.id).unwrap()
    }

    fn display_value(&self) -> String {
        if self.inner().depends_on_regulator() {
            "none, see `laurent`".to_owned()
        } else {
            display_value(self.inner().value)
        }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyCoupling {
    /// Return the symbolic reference used by this model's expressions.
    /// This preserves the parameter or function identity without substituting
    /// its defining expression or numerical value.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> model = hep.Model.standard_model()
    /// >>> reference = model.couplings[0].symbol
    #[getter]
    fn symbol(&self) -> PythonExpression {
        Atom::var(symbol!(&format!("UFO::{}", self.inner().name))).into()
    }

    /// Return the coupling name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Coupling`` class example:
    ///
    /// >>> coupling_by_name = {item.name: item.expression for item in model.couplings}
    #[getter]
    fn name(&self) -> &str {
        &self.inner().name
    }

    /// Return the expression defining the coupling.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Coupling`` class example:
    ///
    /// >>> formula = coupling.expression
    #[getter]
    fn expression(&self) -> PythonExpression {
        PythonExpression {
            expr: self.inner().expression.clone(),
        }
    }

    /// Return the coupling-order powers keyed by order name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Coupling`` class example:
    ///
    /// >>> qed_couplings = [c for c in model.couplings if c.orders.get("QED", 0) > 0]
    #[getter]
    fn orders(&self) -> BTreeMap<String, usize> {
        self.inner().orders.clone()
    }

    /// Return the coefficients of the powers of the regulator in the expression.
    ///
    /// The result is ``None`` if the model file states none. The name of the regulator is in
    /// ``Model.regularization``. A coupling with a power other than 0 has no number.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Coupling`` class example:
    ///
    /// >>> assert coupling.laurent is None
    #[getter]
    fn laurent(&self) -> Option<BTreeMap<i32, PythonExpression>> {
        let terms = self.inner().laurent.as_ref()?.iter();
        Some(
            terms
                .map(|(&power, term)| (power, term.clone().into()))
                .collect(),
        )
    }

    /// Return the evaluated coupling as a Python ``complex`` number.
    ///
    /// Raises :class:`ModelError` when this coupling has not been evaluated, or has no number
    /// because its expression has a power of the regulator other than 0.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Coupling`` class example:
    ///
    /// >>> coupling_value = model.couplings[0].value
    /// >>> print("coupling:", coupling_value.real, coupling_value.imag)
    #[getter]
    fn value<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyComplex>> {
        self.inner()
            .value
            .map(|value| complex_value(py, value))
            .ok_or_else(|| {
                let reason = if self.inner().depends_on_regulator() {
                    "depends on the regulator and has no number: see `laurent`"
                } else {
                    "has not been evaluated"
                };
                error::ModelError::new_err(format!("coupling {:?} {reason}", self.inner().name))
            })
    }

    /// Summarize the defining data as well as the coupling name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Coupling`` class example:
    ///
    /// >>> print(next(c for c in model.couplings if c.orders.get("QED", 0) > 0))
    fn __repr__(&self) -> String {
        format!(
            "Coupling({:?}, expression={}, orders={:?}, value={})",
            self.name(),
            self.inner().expression.to_canonical_string(),
            self.inner().orders,
            self.display_value()
        )
    }

    /// Display the model member's physical data and defining expressions.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Coupling`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(coupling)
    fn _repr_html_(&self, py: Python<'_>) -> PyResult<String> {
        Ok(display::record_html(
            "Coupling",
            self.name(),
            &[
                (
                    "Definition",
                    display::expression_html(py, self.expression())?,
                ),
                (
                    "Orders",
                    display::escape_html(&format!("{:?}", self.inner().orders)),
                ),
                ("Value", display::escape_html(&self.display_value())),
            ],
        ))
    }

    /// Write the complete text summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Coupling`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(coupling)
    ///
    /// Parameters
    /// ----------
    /// pretty : object
    ///     IPython pretty printer receiving the text.
    /// cycle : bool
    ///     Whether the object occurs recursively in the current display.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "Coupling(...)".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

/// An interaction vertex rule from a particle model.
///
/// A vertex rule links its participating particles to color tensors, Lorentz
/// structures, and the corresponding matrix of coupling names.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> vertex = model.vertex_rules[0]
/// >>> particles = [model.particle(name) for name in vertex.particles]
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "VertexRule",
    module = "symbolica.community.hepkit.model",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyVertexRule {
    id: VertexRuleId,
    model: Arc<Model>,
}

impl PyVertexRule {
    pub(crate) fn new(id: VertexRuleId, model: Arc<Model>) -> Self {
        Self { id, model }
    }

    fn inner(&self) -> &VertexRule {
        self.model.vertex_rule_by_id(self.id).unwrap()
    }

    pub(crate) fn selector(&self) -> feynkit_generator::VertexSelector {
        feynkit_generator::VertexSelector::Id {
            vertex: self.id,
            model: self.model.fingerprint(),
        }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyVertexRule {
    /// Return the vertex-rule name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> rules_by_name = {rule.name: rule for rule in model.vertex_rules}
    #[getter]
    fn name(&self) -> &str {
        &self.inner().name
    }

    /// Return the ordered particle names attached to the vertex.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> vertex = model.vertex_rules[0]
    /// >>> particles = [model.particle(name) for name in vertex.particles]
    #[getter]
    fn particles(&self) -> Vec<String> {
        self.inner()
            .particles
            .iter()
            .map(|id| self.model.particle_by_id(*id).unwrap().name.clone())
            .collect()
    }

    /// Return the color structures used by the vertex.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> color_basis = vertex.color_structures
    #[getter]
    fn color_structures(&self) -> Vec<PythonExpression> {
        self.inner()
            .color_structures
            .iter()
            .cloned()
            .map(|expr| PythonExpression { expr })
            .collect()
    }

    /// Return the Lorentz-structure names used by the vertex.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> vertex = model.vertex_rules[0]
    /// >>> tensors = [model.lorentz_structure(name) for name in vertex.lorentz_structures]
    #[getter]
    fn lorentz_structures(&self) -> Vec<String> {
        self.inner()
            .lorentz_structures
            .iter()
            .map(|id| {
                self.model
                    .lorentz_structure_by_id(*id)
                    .unwrap()
                    .name
                    .clone()
            })
            .collect()
    }

    /// Return the coupling-name matrix indexed by color and Lorentz structure.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> vertex = model.vertex_rules[0]
    /// >>> names = [name for row in vertex.couplings for name in row if name is not None]
    /// >>> couplings = [model.coupling(name) for name in names]
    #[getter]
    fn couplings(&self) -> Vec<Vec<Option<String>>> {
        self.inner()
            .couplings
            .iter()
            .map(|row| {
                row.iter()
                    .map(|id| id.map(|id| self.model.coupling_by_id(id).unwrap().name.clone()))
                    .collect()
            })
            .collect()
    }

    /// Return the order of the anticommuting legs for which this rule states its coefficient.
    ///
    /// The entries are positions in ``particles``, counted from 0, of the fermions and ghosts.
    /// A rule with the legs ``["e+", "e-", "a"]`` and the order ``[1, 0]`` states the
    /// coefficient of the monomial with the leg ``e-`` before the leg ``e+``. Only a model file
    /// of version 2 states orders. The value is None for a rule that states none.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> assert vertex.grassmann_order is None
    #[getter]
    fn grassmann_order(&self) -> Option<Vec<usize>> {
        self.inner().grassmann_order.clone()
    }

    /// Return the factor, 1 or -1, that belongs to every coupling of this rule.
    ///
    /// The coefficient of a rule is used for one fixed order of its anticommuting legs: the
    /// antiparticles first, then the self-conjugate legs, then the particles, and legs of one
    /// kind as they stand in ``particles``. The labels in ``particles`` say what a leg is. First
    /// the self-conjugate legs are set apart. Of the others, those with a negative PDG code are
    /// antiparticles, and the rest are particles. For ghosts whose propagator is the contraction
    /// of the ghost with the antighost, as ``i/(p^2-M^2)`` is for the quadratic term
    /// ``cbar*(p^2-M^2)*c``, this order goes with the coefficient of the monomial
    /// "antighost, ghost", whichever of the two has the negative code.
    ///
    /// The factor is the sign of the permutation from ``grassmann_order`` to that order, since
    /// these fields anticommute. It is 1 for a rule that states no order.
    ///
    /// The numerator that FeynKit builds for a vertex contains the factor already.
    /// ``couplings``, the fermion sign of a graph, its overall factor and the weight of a count
    /// do not: if you multiply one of these signs or factors with the ``couplings`` of the
    /// graph, multiply with this factor too. After grouping, the overall factor also contains
    /// the numerators of the other graphs of the group, divided by the numerator that is kept.
    /// The signs in these ratios are right, and the ``couplings`` of the graph that is kept
    /// still need this factor.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> assert vertex.coupling_sign == 1
    #[getter]
    fn coupling_sign(&self) -> PyResult<i64> {
        self.inner()
            .coupling_sign(&self.model)
            .map_err(error::model)
    }

    /// Return the role of this rule: ``"tree"``, or for a counterterm ``"ct_finite"`` for a finite
    /// value and ``"ct_singular"`` for poles in the regulator.
    ///
    /// A request leaves counterterm rules out unless it names the coupling order that counts
    /// their loops, as in ``orders={"CT": 1}`` for an order ``CT``. Only a model file of version 2
    /// states roles.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> assert vertex.role == "tree"
    #[getter]
    fn role(&self) -> &'static str {
        self.inner().role.as_str()
    }

    /// Return the loop order of a counterterm: the number of loops of the diagrams it belongs to.
    ///
    /// It is 0 for the role ``"tree"``, and otherwise the power of the coupling order that counts
    /// the loops of counterterms. It is not added to the number of loops of a graph.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> assert vertex.loop_order == 0
    #[getter]
    fn loop_order(&self) -> usize {
        self.inner().loop_order
    }

    /// Combine the coupling-order powers referenced by this vertex.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> vertex.coupling_orders()
    /// {'QED': 2}
    fn coupling_orders(&self) -> BTreeMap<String, usize> {
        self.inner().coupling_orders(&self.model)
    }

    /// Summarize the defining data as well as the vertex-rule name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> print(next(v for v in model.vertex_rules if "e-" in v.particles))
    fn __repr__(&self) -> String {
        let colors = self
            .inner()
            .color_structures
            .iter()
            .map(AtomCore::to_canonical_string)
            .collect::<Vec<_>>();
        let lorentz = self
            .inner()
            .lorentz_structures
            .iter()
            .map(|id| {
                let l = self.model.lorentz_structure_by_id(*id).unwrap();
                format!("{}={}", l.name, l.structure.to_canonical_string())
            })
            .collect::<Vec<_>>();
        let couplings = self
            .inner()
            .couplings
            .iter()
            .enumerate()
            .flat_map(|(c, row)| {
                row.iter().enumerate().filter_map(move |(l, id)| {
                    id.map(|id| {
                        let g = self.model.coupling_by_id(id).unwrap();
                        format!(
                            "({c},{l}): {}={}",
                            g.name,
                            g.expression.to_canonical_string()
                        )
                    })
                })
            })
            .collect::<Vec<_>>();
        let order = (self.inner().grassmann_order.as_ref())
            .map_or_else(String::new, |order| format!(", grassmann_order={order:?}"));
        let role = match self.inner().role {
            VertexRole::Tree => String::new(),
            role => format!(", role=\"{role}\", loop_order={}", self.inner().loop_order),
        };
        format!(
            "VertexRule({:?}, particles={:?}{order}{role}, color=[{}], lorentz=[{}], couplings=[{}])",
            self.name(),
            self.particles(),
            colors.join(", "),
            lorentz.join(", "),
            couplings.join(", ")
        )
    }

    /// Display the model member's physical data and defining expressions.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(vertex)
    fn _repr_html_(&self, py: Python<'_>) -> PyResult<String> {
        let particles = self
            .particles()
            .iter()
            .enumerate()
            .map(|(i, p)| format!("{}: {}", i + 1, display::escape_html(p)))
            .collect::<Vec<_>>()
            .join(" &nbsp;·&nbsp; ");
        let colors = self
            .color_structures()
            .iter()
            .enumerate()
            .map(|(i, c)| {
                Ok(format!(
                    "<div>C<sub>{i}</sub> = {}</div>",
                    display::expression_html(py, c.clone())?
                ))
            })
            .collect::<PyResult<Vec<_>>>()?
            .join("");
        let lorentz = self
            .inner()
            .lorentz_structures
            .iter()
            .enumerate()
            .map(|(i, id)| {
                let l = self.model.lorentz_structure_by_id(*id).unwrap();
                let expr = display::expression_html(
                    py,
                    PythonExpression {
                        expr: l.structure.clone(),
                    },
                )?;
                Ok(format!(
                    "<div>L<sub>{i}</sub> ({}) = {expr}</div>",
                    display::escape_html(&l.name)
                ))
            })
            .collect::<PyResult<Vec<_>>>()?
            .join("");
        let mut couplings = String::new();
        for (c, row) in self.inner().couplings.iter().enumerate() {
            for (l, id) in row.iter().enumerate() {
                if let Some(id) = id {
                    let g = self.model.coupling_by_id(*id).unwrap();
                    let expr = display::expression_html(
                        py,
                        PythonExpression {
                            expr: g.expression.clone(),
                        },
                    )?;
                    couplings.push_str(&format!("<div><code>{}</code> C<sub>{c}</sub> L<sub>{l}</sub>; &nbsp; <code>{}</code> = {expr}</div>", display::escape_html(&g.name), display::escape_html(&g.name)));
                }
            }
        }
        if couplings.is_empty() {
            couplings.push_str("No nonzero couplings");
        }
        let mut rows = vec![
            ("Particles (leg order)", particles),
            ("Color structures", colors),
            ("Lorentz structures", lorentz),
            ("Coupling terms", couplings),
            (
                "Orders",
                display::escape_html(&format!("{:?}", self.coupling_orders())),
            ),
        ];
        // This table counts the legs from 1, as the row of the particles does.
        if let Some(order) = &self.inner().grassmann_order {
            let order = order.iter().map(|leg| (leg + 1).to_string());
            let order = order.collect::<Vec<_>>().join(", ");
            rows.insert(1, ("Grassmann order (legs as above)", order));
        }
        if self.inner().role != VertexRole::Tree {
            let role = format!("{}, loop order {}", self.role(), self.loop_order());
            rows.push(("Role", role));
        }
        Ok(display::record_html("Vertex rule", self.name(), &rows))
    }

    /// Write the complete text summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``VertexRule`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(vertex)
    ///
    /// Parameters
    /// ----------
    /// pretty : object
    ///     IPython pretty printer receiving the text.
    /// cycle : bool
    ///     Whether the object occurs recursively in the current display.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "VertexRule(...)".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

/// A reusable spin-dependent tensor structure in an interaction rule.
///
/// The structure records the spin representation of each leg and the UFO
/// expression used when constructing a diagram numerator.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> lorentz = model.lorentz_structures[0]
/// >>> spins = lorentz.spins
/// >>> formula = lorentz.structure
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "LorentzStructure",
    module = "symbolica.community.hepkit.model",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyLorentzStructure {
    id: LorentzStructureId,
    model: Arc<Model>,
}

impl PyLorentzStructure {
    fn new(id: LorentzStructureId, model: Arc<Model>) -> Self {
        Self { id, model }
    }

    fn inner(&self) -> &LorentzStructure {
        self.model.lorentz_structure_by_id(self.id).unwrap()
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyLorentzStructure {
    /// Return the Lorentz-structure name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LorentzStructure`` class example:
    ///
    /// >>> structures = {item.name: item.structure for item in model.lorentz_structures}
    #[getter]
    fn name(&self) -> &str {
        &self.inner().name
    }

    /// Return the UFO ``2S + 1`` spin codes of the structure's particle slots.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LorentzStructure`` class example:
    ///
    /// >>> vertex = model.vertex_rules[0]
    /// >>> lorentz = model.lorentz_structure(vertex.lorentz_structures[0])
    /// >>> len(lorentz.spins) == len(vertex.particles)
    /// True
    #[getter]
    fn spins(&self) -> Vec<i64> {
        self.inner().spins.clone()
    }

    /// Return the symbolic Lorentz expression.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LorentzStructure`` class example:
    ///
    /// >>> formula = lorentz.structure
    #[getter]
    fn structure(&self) -> PythonExpression {
        PythonExpression {
            expr: self.inner().structure.clone(),
        }
    }

    /// Summarize the defining data as well as the structure name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LorentzStructure`` class example:
    ///
    /// >>> vertex = model.vertex_rules[0]
    /// >>> print(model.lorentz_structure(vertex.lorentz_structures[0]))
    fn __repr__(&self) -> String {
        format!(
            "LorentzStructure({:?}, spins={:?}, structure={})",
            self.name(),
            self.inner().spins,
            self.inner().structure.to_canonical_string()
        )
    }

    /// Display the model member's physical data and defining expressions.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LorentzStructure`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(lorentz)
    fn _repr_html_(&self, py: Python<'_>) -> PyResult<String> {
        Ok(display::record_html(
            "Lorentz structure",
            self.name(),
            &[
                ("Spins (UFO)", format!("{:?}", self.inner().spins)),
                ("Structure", display::expression_html(py, self.structure())?),
            ],
        ))
    }

    /// Write the complete text summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LorentzStructure`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(lorentz)
    ///
    /// Parameters
    /// ----------
    /// pretty : object
    ///     IPython pretty printer receiving the text.
    /// cycle : bool
    ///     Whether the object occurs recursively in the current display.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "LorentzStructure(...)".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

/// A particle propagator with symbolic numerator and denominator.
///
/// Propagator formulas are kept in their model representation so that diagram
/// construction can combine them with interaction Lorentz structures.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> propagator = model.propagators[0]
/// >>> formula = propagator.numerator / propagator.denominator
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Propagator",
    module = "symbolica.community.hepkit.model",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyPropagator {
    id: PropagatorId,
    model: Arc<Model>,
}

impl PyPropagator {
    pub(crate) fn new(id: PropagatorId, model: Arc<Model>) -> Self {
        Self { id, model }
    }

    fn inner(&self) -> &Propagator {
        self.model.propagator_by_id(self.id).unwrap()
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyPropagator {
    /// Return the propagator name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Propagator`` class example:
    ///
    /// >>> propagators_by_name = {item.name: item for item in model.propagators}
    #[getter]
    fn name(&self) -> &str {
        &self.inner().name
    }

    /// Return the name of the particle using this propagator.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Propagator`` class example:
    ///
    /// >>> propagator = model.propagators[0]
    /// >>> particle = model.particle(propagator.particle)
    #[getter]
    fn particle(&self) -> &str {
        &self
            .model
            .particle_by_id(self.inner().particle)
            .unwrap()
            .name
    }

    /// Return the symbolic propagator numerator.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Propagator`` class example:
    ///
    /// >>> formula = propagator.numerator / propagator.denominator
    #[getter]
    fn numerator(&self) -> PythonExpression {
        PythonExpression {
            expr: self.inner().numerator.clone(),
        }
    }

    /// Return the symbolic propagator denominator.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Propagator`` class example:
    ///
    /// >>> inverse_propagator = propagator.denominator
    #[getter]
    fn denominator(&self) -> PythonExpression {
        PythonExpression {
            expr: self.inner().denominator.clone(),
        }
    }

    /// Summarize the defining data as well as the propagator name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Propagator`` class example:
    ///
    /// >>> print(model.propagators[0])
    fn __repr__(&self) -> String {
        format!(
            "Propagator({:?}, particle={:?}, numerator={}, denominator={})",
            self.name(),
            self.particle(),
            self.inner().numerator.to_canonical_string(),
            self.inner().denominator.to_canonical_string()
        )
    }

    /// Display the model member's physical data and defining expressions.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Propagator`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(propagator)
    fn _repr_html_(&self, py: Python<'_>) -> PyResult<String> {
        Ok(display::record_html(
            "Propagator",
            self.name(),
            &[
                ("Particle", display::escape_html(self.particle())),
                ("Numerator", display::expression_html(py, self.numerator())?),
                (
                    "Denominator",
                    display::expression_html(py, self.denominator())?,
                ),
            ],
        ))
    }

    /// Write the complete text summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Propagator`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(propagator)
    ///
    /// Parameters
    /// ----------
    /// pretty : object
    ///     IPython pretty printer receiving the text.
    /// cycle : bool
    ///     Whether the object occurs recursively in the current display.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "Propagator(...)".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

/// A named helper function used by model expressions.
///
/// Functions expose their formal arguments and, when available, a symbolic
/// implementation that an evaluator can use during parameter recomputation.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> functions = {function.name: function.arguments for function in model.functions}
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ModelFunction",
    module = "symbolica.community.hepkit.model",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyModelFunction {
    id: ModelFunctionId,
    model: Arc<Model>,
}

impl PyModelFunction {
    fn new(id: ModelFunctionId, model: Arc<Model>) -> Self {
        Self { id, model }
    }

    fn inner(&self) -> &ModelFunction {
        self.model.function_by_id(self.id).unwrap()
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyModelFunction {
    /// Return the symbolic reference used by this model's expressions.
    /// This preserves the parameter or function identity without substituting
    /// its defining expression or numerical value.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> model = hep.Model.standard_model()
    /// >>> import json
    /// >>> definition = json.loads(model.to_json())
    /// >>> definition["functions"] = [{"name": "square", "arguments": ["x"], "expression": "x^2"}]
    /// >>> custom = hep.Model.from_json(json.dumps(definition))
    /// >>> reference = custom.function("square").symbol
    #[getter]
    fn symbol(&self) -> PythonExpression {
        Atom::var(symbol!(&format!("UFO::{}", self.inner().name))).into()
    }

    /// Return the function name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ModelFunction`` class example:
    ///
    /// >>> names = [function.name for function in model.functions]
    #[getter]
    fn name(&self) -> &str {
        &self.inner().name
    }

    /// Return the ordered argument names.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ModelFunction`` class example:
    ///
    /// >>> arguments_by_name = {function.name: function.arguments for function in model.functions}
    #[getter]
    fn arguments(&self) -> Vec<String> {
        self.inner().arguments.clone()
    }

    /// Return the function body, when one is defined by the model.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ModelFunction`` class example:
    ///
    /// >>> implementations = {function.name: function.expression for function in model.functions}
    #[getter]
    fn expression(&self) -> Option<PythonExpression> {
        self.inner()
            .expression
            .clone()
            .map(|expr| PythonExpression { expr })
    }

    /// Summarize the defining data as well as the function name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ModelFunction`` class example:
    ///
    /// >>> summaries = [repr(function) for function in model.functions]
    fn __repr__(&self) -> String {
        format!(
            "ModelFunction({:?}, arguments={:?}, expression={})",
            self.name(),
            self.inner().arguments,
            self.inner()
                .expression
                .as_ref()
                .map_or_else(|| "not defined".to_owned(), AtomCore::to_canonical_string)
        )
    }

    /// Display the model member's physical data and defining expressions.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ModelFunction`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(model.functions)
    fn _repr_html_(&self, py: Python<'_>) -> PyResult<String> {
        let expression = self
            .expression()
            .map(|e| display::expression_html(py, e))
            .transpose()?
            .unwrap_or_else(|| "Not defined in the model".to_owned());
        Ok(display::record_html(
            "Model function",
            self.name(),
            &[
                (
                    "Arguments",
                    display::escape_html(&self.inner().arguments.join(", ")),
                ),
                ("Definition", expression),
            ],
        ))
    }

    /// Write the complete text summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ModelFunction`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(model.functions)
    ///
    /// Parameters
    /// ----------
    /// pretty : object
    ///     IPython pretty printer receiving the text.
    /// cycle : bool
    ///     Whether the object occurs recursively in the current display.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "ModelFunction(...)".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

/// A momentum-dependent form factor referenced by interaction rules.
///
/// Form factors keep their model type and symbolic value so specialized
/// amplitude backends can evaluate them at the relevant kinematic point.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> form_factors = {ff.name: ff.value for ff in model.form_factors}
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "FormFactor",
    module = "symbolica.community.hepkit.model",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyFormFactor {
    id: ModelFormFactorId,
    model: Arc<Model>,
}

impl PyFormFactor {
    fn new(id: ModelFormFactorId, model: Arc<Model>) -> Self {
        Self { id, model }
    }

    fn inner(&self) -> &ModelFormFactor {
        self.model.form_factor_by_id(self.id).unwrap()
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyFormFactor {
    /// Return the form-factor name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FormFactor`` class example:
    ///
    /// >>> names = [ff.name for ff in model.form_factors]
    #[getter]
    fn name(&self) -> &str {
        &self.inner().name
    }

    /// Return the model-defined form-factor type, when present.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FormFactor`` class example:
    ///
    /// >>> types = {ff.name: ff.type_name for ff in model.form_factors}
    #[getter]
    fn type_name(&self) -> Option<String> {
        self.inner().type_name.clone()
    }

    /// Return the symbolic form-factor value, when present.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FormFactor`` class example:
    ///
    /// >>> formulas = {ff.name: ff.value for ff in model.form_factors}
    #[getter]
    fn value(&self) -> Option<PythonExpression> {
        self.inner()
            .value
            .clone()
            .map(|expr| PythonExpression { expr })
    }

    /// Summarize the defining data as well as the form-factor name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FormFactor`` class example:
    ///
    /// >>> summaries = [repr(ff) for ff in model.form_factors]
    fn __repr__(&self) -> String {
        format!(
            "FormFactor({:?}, type={:?}, value={})",
            self.name(),
            self.inner().type_name,
            self.inner()
                .value
                .as_ref()
                .map_or_else(|| "not defined".to_owned(), AtomCore::to_canonical_string)
        )
    }

    /// Display the model member's physical data and defining expressions.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FormFactor`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(model.form_factors)
    fn _repr_html_(&self, py: Python<'_>) -> PyResult<String> {
        let expression = self
            .value()
            .map(|e| display::expression_html(py, e))
            .transpose()?
            .unwrap_or_else(|| "Not defined in the model".to_owned());
        Ok(display::record_html(
            "Form factor",
            self.name(),
            &[
                (
                    "Type",
                    display::escape_html(
                        self.inner().type_name.as_deref().unwrap_or("unspecified"),
                    ),
                ),
                ("Value", expression),
            ],
        ))
    }

    /// Write the complete text summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FormFactor`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(model.form_factors)
    ///
    /// Parameters
    /// ----------
    /// pretty : object
    ///     IPython pretty printer receiving the text.
    /// cycle : bool
    ///     Whether the object occurs recursively in the current display.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "FormFactor(...)".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

/// A named symbolic expression awaiting numerical model evaluation.
///
/// These records describe internal parameters or couplings passed to a custom
/// ``Model.recompute_with`` callback.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> requests = []
/// >>> def evaluate(request):
/// ...     requests.append(request)
/// ...     return hep.model.EvaluatedValues(
/// ...         couplings={"SCALAR_COUPLING": (0.0, -1.0)},
/// ...     )
/// >>> updated_model = model.recompute_with(evaluate)
/// >>> request = requests[0]
/// >>> item = request.couplings[0]
/// >>> formula = item.expression
/// >>> name = item.name
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ModelExpression",
    module = "symbolica.community.hepkit.model",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyModelExpression {
    inner: ModelExpression,
}

impl From<ModelExpression> for PyModelExpression {
    fn from(inner: ModelExpression) -> Self {
        Self { inner }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyModelExpression {
    /// Return the name assigned to the expression.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ModelExpression`` class example:
    ///
    /// >>> formulas = {item.name: item.expression for item in request.couplings}
    #[getter]
    fn name(&self) -> &str {
        &self.inner.name
    }

    /// Return the formula with its model parameter and coupling symbols.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ModelExpression`` class example:
    ///
    /// >>> formula = item.expression
    #[getter]
    fn expression(&self) -> PythonExpression {
        Atom::parse(&self.inner.expression, "UFO", ParseSettings::default())
            .expect("evaluation requests contain canonical Symbolica expressions")
            .into()
    }
}

/// The complete input supplied to a custom model evaluator.
///
/// An evaluation request contains already-known numerical parameters and the
/// internal parameters, couplings, functions, and form factors still needed.
///
/// Examples
/// --------
/// This evaluator implements the built-in scalar model at its default ``lam=1``.
/// A callback must return every requested internal parameter and coupling.
///
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> requests = []
/// >>> def evaluate(request):
/// ...     requests.append(request)
/// ...     return hep.model.EvaluatedValues(
/// ...         couplings={"SCALAR_COUPLING": (0.0, -1.0)},
/// ...     )
/// >>> updated_model = model.recompute_with(evaluate)
/// >>> request = requests[0]
/// >>> formulas = {item.name: item.expression for item in request.couplings}
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "EvaluationRequest",
    module = "symbolica.community.hepkit.model",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyEvaluationRequest {
    inner: EvaluationRequest,
    model: Arc<Model>,
}

impl PyEvaluationRequest {
    fn new(inner: EvaluationRequest, model: Arc<Model>) -> Self {
        Self { inner, model }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyEvaluationRequest {
    /// Return the known parameter values keyed by name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``EvaluationRequest`` class example:
    ///
    /// >>> def evaluate(request):
    /// ...     alpha_s = request.known_parameters["aS"]
    /// ...     return hep.model.EvaluatedValues()
    #[getter]
    fn known_parameters(&self) -> BTreeMap<String, (f64, f64)> {
        self.inner
            .known_parameters
            .iter()
            .map(|(name, value)| (name.clone(), (value.re, value.im)))
            .collect()
    }

    /// Return the derived parameter expressions that must be evaluated.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``EvaluationRequest`` class example:
    ///
    /// >>> formulas = {item.name: item.expression for item in request.internal_parameters}
    #[getter]
    fn internal_parameters(&self) -> Vec<PyModelExpression> {
        self.inner
            .internal_parameters
            .iter()
            .cloned()
            .map(Into::into)
            .collect()
    }

    /// Return the coupling expressions that must be evaluated.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``EvaluationRequest`` class example:
    ///
    /// >>> coupling_formulas = {item.name: item.expression for item in request.couplings}
    #[getter]
    fn couplings(&self) -> Vec<PyModelExpression> {
        self.inner
            .couplings
            .iter()
            .cloned()
            .map(Into::into)
            .collect()
    }

    /// Return the function definitions available during evaluation.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``EvaluationRequest`` class example:
    ///
    /// >>> helper_functions = {function.name: function for function in request.functions}
    #[getter]
    fn functions(&self) -> Vec<PyModelFunction> {
        self.inner
            .functions
            .iter()
            .map(|function| {
                PyModelFunction::new(
                    self.model.function_id(&function.name).unwrap(),
                    Arc::clone(&self.model),
                )
            })
            .collect()
    }

    /// Return the form-factor definitions available during evaluation.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``EvaluationRequest`` class example:
    ///
    /// >>> form_factors = {factor.name: factor for factor in request.form_factors}
    #[getter]
    fn form_factors(&self) -> Vec<PyFormFactor> {
        self.inner
            .form_factors
            .iter()
            .map(|form_factor| {
                PyFormFactor::new(
                    self.model.form_factor_id(&form_factor.name).unwrap(),
                    Arc::clone(&self.model),
                )
            })
            .collect()
    }
}

/// Numerical values returned by a custom model evaluator.
///
/// Values are complex numbers represented as ``(real, imaginary)`` pairs and
/// are applied atomically to the model after the callback completes.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> values = hep.model.EvaluatedValues(couplings={"GC_1": (0.3, 0.0)})
///
/// Parameters
/// ----------
/// internal_parameters : dict[str, tuple[float, float]], optional
///     Evaluated internal parameter values keyed by name.
/// couplings : dict[str, tuple[float, float]], optional
///     Evaluated coupling values keyed by name.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "EvaluatedValues",
    module = "symbolica.community.hepkit.model",
    frozen,
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PyEvaluatedValues {
    inner: EvaluatedValues,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyEvaluatedValues {
    /// Create values returned by a custom model evaluator.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``EvaluatedValues`` class example:
    ///
    /// >>> values = hep.model.EvaluatedValues(couplings={"GC_1": (1.0, 0.0)})
    ///
    /// Parameters
    /// ----------
    /// internal_parameters : dict[str, tuple[float, float]] or None
    ///     Evaluated internal parameters keyed by name.
    /// couplings : dict[str, tuple[float, float]] or None
    ///     Evaluated couplings keyed by name.
    #[new]
    #[pyo3(signature = (*, internal_parameters=None, couplings=None))]
    fn new(
        internal_parameters: Option<BTreeMap<String, (f64, f64)>>,
        couplings: Option<BTreeMap<String, (f64, f64)>>,
    ) -> Self {
        Self {
            inner: EvaluatedValues {
                internal_parameters: internal_parameters
                    .unwrap_or_default()
                    .into_iter()
                    .map(|(name, (re, im))| (name, ComplexValue::new(re, im)))
                    .collect(),
                couplings: couplings
                    .unwrap_or_default()
                    .into_iter()
                    .map(|(name, (re, im))| (name, ComplexValue::new(re, im)))
                    .collect(),
            },
        }
    }

    /// Return the evaluated internal parameters keyed by name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``EvaluatedValues`` class example:
    ///
    /// >>> values = hep.model.EvaluatedValues(internal_parameters={"alpha": (0.1, 0.0)})
    /// >>> assert values.internal_parameters["alpha"] == (0.1, 0.0)
    #[getter]
    fn internal_parameters(&self) -> BTreeMap<String, (f64, f64)> {
        self.inner
            .internal_parameters
            .iter()
            .map(|(name, value)| (name.clone(), (value.re, value.im)))
            .collect()
    }

    /// Return the evaluated couplings keyed by name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``EvaluatedValues`` class example:
    ///
    /// >>> values = hep.model.EvaluatedValues(couplings={"GC_1": (0.3, 0.0)})
    /// >>> assert values.couplings["GC_1"] == (0.3, 0.0)
    #[getter]
    fn couplings(&self) -> BTreeMap<String, (f64, f64)> {
        self.inner
            .couplings
            .iter()
            .map(|(name, value)| (name.clone(), (value.re, value.im)))
            .collect()
    }
}

struct PythonModelEvaluator<'a, 'py> {
    callable: &'a Bound<'py, PyAny>,
    model: Arc<Model>,
}

impl ModelEvaluator for PythonModelEvaluator<'_, '_> {
    type Error = PyErr;

    fn evaluate(&mut self, request: EvaluationRequest) -> Result<EvaluatedValues, Self::Error> {
        Ok(self
            .callable
            .call1((PyEvaluationRequest::new(request, Arc::clone(&self.model)),))?
            .extract::<PyEvaluatedValues>()
            .map(|values| values.inner)?)
    }
}

/// Mutable external parameter values for a particle model.
///
/// A parameter card can be initialized from a model, edited by parameter name,
/// serialized as JSON, and atomically applied to a model copy.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> card = model.default_parameter_card()
/// >>> card.set("MM", 0.105658, 0.0)
/// >>> shifted_model = model.with_parameter_card(card)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ParameterCard",
    module = "symbolica.community.hepkit.model",
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PyParameterCard {
    pub(crate) inner: ParameterCard,
}

impl From<ParameterCard> for PyParameterCard {
    fn from(inner: ParameterCard) -> Self {
        Self { inner }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyParameterCard {
    /// Create an empty parameter card.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> card = hep.model.ParameterCard()
    #[new]
    fn new() -> Self {
        Self::default()
    }

    /// Parse a parameter card from its JSON representation.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> card = hep.model.ParameterCard.from_json('{"mass": [1.0, 0.0]}')
    ///
    /// Parameters
    /// ----------
    /// json : str
    ///     Serialized parameter-card object.
    #[staticmethod]
    fn from_json(json: &str) -> PyResult<Self> {
        ParameterCard::from_json(json)
            .map(Self::from)
            .map_err(error::model)
    }

    /// Load a parameter card from a JSON file.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> from pathlib import Path
    /// >>> from tempfile import TemporaryDirectory
    /// >>> with TemporaryDirectory() as directory:
    /// ...     path = Path(directory) / "parameters.json"
    /// ...     path.write_text(card.to_json())
    /// ...     restored = hep.model.ParameterCard.from_path(path)
    ///
    /// Parameters
    /// ----------
    /// path : str or os.PathLike
    ///     Path to the JSON parameter card.
    #[staticmethod]
    fn from_path(py: Python<'_>, path: PathBuf) -> PyResult<Self> {
        py.detach(move || ParameterCard::from_path(path))
            .map(Self::from)
            .map_err(error::model)
    }

    /// Return a parameter's complex value, or ``None`` when it is absent.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> card.get("mass")
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Parameter name to look up.
    fn get(&self, name: &str) -> Option<(f64, f64)> {
        self.inner.get(name).map(|value| (value.re, value.im))
    }

    /// Store a complex parameter value.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> card.set("mass", 1.0)
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Parameter name to store.
    /// real : float
    ///     Real component of the value.
    /// imaginary : float
    ///     Imaginary component of the value.
    #[pyo3(signature = (name, real, imaginary=0.0))]
    fn set(&mut self, name: String, real: f64, imaginary: f64) {
        self.inner.insert(name, ComplexValue::new(real, imaginary));
    }

    /// Remove and return a parameter value, if present.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> card.remove("mass")
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Parameter name to remove.
    fn remove(&mut self, name: &str) -> Option<(f64, f64)> {
        self.inner.remove(name).map(|value| (value.re, value.im))
    }

    /// Return all parameter-card entries.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> card.items()
    fn items(&self) -> Vec<(String, (f64, f64))> {
        self.inner
            .iter()
            .map(|(name, value)| (name.clone(), (value.re, value.im)))
            .collect()
    }

    /// Serialize the parameter card as JSON.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> card.to_json(pretty=False)
    ///
    /// Parameters
    /// ----------
    /// pretty : bool
    ///     Indent the output when true.
    #[pyo3(signature = (pretty=true))]
    fn to_json(&self, pretty: bool) -> PyResult<String> {
        if pretty {
            self.inner.to_json_pretty()
        } else {
            self.inner.to_json()
        }
        .map_err(error::model)
    }

    /// Write the parameter card to a JSON file.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> card.write_json("parameters.json")
    ///
    /// Parameters
    /// ----------
    /// path : str or os.PathLike
    ///     Destination for the JSON parameter card.
    fn write_json(&self, py: Python<'_>, path: PathBuf) -> PyResult<()> {
        let card = self.inner.clone();
        py.detach(move || card.write_json(path))
            .map_err(error::model)
    }

    /// Return the number of entries in the parameter card.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> number_of_external_inputs = len(model.default_parameter_card())
    fn __len__(&self) -> usize {
        self.inner.len()
    }

    /// Return a concise summary with the number of stored parameters.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> print(repr(card))
    fn __repr__(&self) -> String {
        format!("ParameterCard(parameters={})", self.inner.len())
    }

    /// Render parameter names and values as a bounded notebook table.
    ///
    /// Entries are sorted by name. At most 50 rows are shown so notebook display
    /// stays responsive for large models; a note counts the omitted entries.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(card)
    /// >>> assert "Parameter card" in card._repr_html_()
    fn _repr_html_(&self) -> String {
        const DISPLAY_LIMIT: usize = 50;
        let rows = self
            .inner
            .iter()
            .take(DISPLAY_LIMIT)
            .map(|(name, value)| {
                format!(
                    "<tr><td style=\"padding:.2rem .55rem;text-align:left\"><code>{}</code></td>\
                     <td style=\"padding:.2rem .55rem;text-align:right;white-space:nowrap\">{}\
                     </td></tr>",
                    display::escape_html(name),
                    display::escape_html(&display_value(Some(*value))),
                )
            })
            .collect::<String>();
        let omitted = self.inner.len().saturating_sub(DISPLAY_LIMIT);
        let note = match omitted {
            0 => String::new(),
            1 => "<div style=\"opacity:.7\">1 additional parameter omitted</div>".to_owned(),
            _ => format!("<div style=\"opacity:.7\">{omitted} additional parameters omitted</div>"),
        };
        let table = if self.inner.is_empty() {
            "<div style=\"opacity:.7\">no parameters</div>".to_owned()
        } else {
            format!(
                "<table style=\"border-collapse:collapse;margin-top:.3rem\"><thead><tr><th \
                 style=\"padding:.2rem .55rem;text-align:left\">parameter</th><th style=\"\
                 padding:.2rem .55rem;text-align:right\">value</th></tr></thead><tbody>{rows}\
                 </tbody></table>"
            )
        };
        format!(
            "<div class=\"feynkit-parameter-card\" style=\"display:inline-block;max-width:100%;\
             overflow-x:auto\"><strong>Parameter card ({})</strong>{table}{note}</div>",
            self.inner.len(),
        )
    }

    /// Write the concise parameter-card summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ParameterCard`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(card)
    ///
    /// Parameters
    /// ----------
    /// pretty : object
    ///     The IPython pretty-printer object.
    /// cycle : bool
    ///     Whether this object is part of a recursive formatting cycle.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "...".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

/// A loaded particle model ready for diagram generation.
///
/// Models provide typed access to particles, parameters, couplings, interaction
/// rules, propagators, and numerical parameter-card updates.
///
/// Examples
/// --------
/// Built-in models need no external files. To import your own UFO directory,
/// see ``UfoLoader``; to restore a normalized JSON model, use ``Model(path)``
/// or ``Model.from_json``.
///
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> photon = model.particle("a")
/// >>> process = model.process(["e-", "e+"], ["mu-", "mu+"])
/// >>> result = process.generate_diagrams(loops=0, name_prefix="D")
/// >>> assert result.report.completed
/// >>> scalar_model = hep.Model.phi4()
/// >>> assert scalar_model.particle("phi").spin == 1
///
/// Parameters
/// ----------
/// path : str or os.PathLike
///     Path to a normalized HEP JSON model.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Model",
    module = "symbolica.community.hepkit.model",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyModel {
    pub(crate) inner: Arc<Model>,
}

/// A particle chosen for a model sector, by name or PDG code. A model particle stands for its
/// PDG code, so particles of any model select the same Standard Model particle.
pub(crate) enum SectorParticle {
    Name(String),
    Pdg(i64),
}

impl SectorParticle {
    fn resolve(&self, model: &Model) -> Result<ParticleId, ModelError> {
        match self {
            Self::Name(name) => model.particle_id(name),
            Self::Pdg(pdg) => model.particle_id_by_pdg(*pdg),
        }
    }

    /// Resolve every particle in `model`, raising ModelError for the first unknown one.
    fn resolve_all(particles: &[Self], model: &Model) -> PyResult<Vec<ParticleId>> {
        particles
            .iter()
            .map(|particle| particle.resolve(model))
            .collect::<Result<_, _>>()
            .map_err(error::model)
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for SectorParticle {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if let Ok(particle) = value.cast::<PyParticle>() {
            let particle = particle.get();
            let record = particle
                .model
                .particle_by_id(particle.id)
                .map_err(error::model)?;
            return Ok(Self::Pdg(record.pdg_code));
        }
        // Python bools are ints: True would otherwise select PDG code 1, the down quark.
        if value.is_instance_of::<PyBool>() {
            return Err(PyTypeError::new_err(
                "expected a Particle, particle name or PDG code, not bool",
            ));
        }
        if let Ok(pdg) = value.extract::<i64>() {
            return Ok(Self::Pdg(pdg));
        }
        value.extract::<String>().map(Self::Name).map_err(|_| {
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

#[cfg(feature = "python-stubs")]
impl PyStubType for SectorParticle {
    fn type_input() -> TypeInfo {
        PyParticle::type_input() | String::type_input() | i64::type_input()
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

/// The ``massless=`` choice of a model sector: True for every fermion of the sector, False
/// for none, or the listed particles.
pub(crate) enum MasslessInput {
    All(bool),
    Particles(Vec<SectorParticle>),
}

impl MasslessInput {
    /// Zero the chosen masses in `model`; already massless particles stay as they are.
    fn apply(massless: Option<Self>, model: Model) -> PyResult<Model> {
        let particles = match massless {
            None | Some(Self::All(false)) => return Ok(model),
            Some(Self::All(true)) => model
                .particles()
                .iter()
                .enumerate()
                .filter(|(_, particle)| particle.is_fermion())
                .map(|(index, _)| ParticleId::from_index(index))
                .collect(),
            Some(Self::Particles(particles)) => SectorParticle::resolve_all(&particles, &model)?,
        };
        model
            .with_massless_particles(particles)
            .map_err(error::model)
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for MasslessInput {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if let Ok(all) = value.cast::<PyBool>() {
            return Ok(Self::All(all.is_true()));
        }
        value.extract().map(Self::Particles)
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for MasslessInput {
    fn type_input() -> TypeInfo {
        bool::type_input() | Vec::<SectorParticle>::type_input()
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

impl PyModel {
    /// Borrow the shared native model without serializing or reloading it.
    pub fn as_model(&self) -> &Arc<Model> {
        &self.inner
    }
}

impl From<Model> for PyModel {
    fn from(inner: Model) -> Self {
        Arc::new(inner).into()
    }
}

impl From<Arc<Model>> for PyModel {
    fn from(inner: Arc<Model>) -> Self {
        for parameter in inner.parameters() {
            let symbol = symbol!(&format!("UFO::{}", parameter.name));
            TensorDisplaySettings::register_names(
                symbol,
                parameter.texname.as_deref().unwrap_or_default(),
                // UFO models declare LaTeX names only, so use the labels derived from them.
                parameter.typst_label().as_deref().unwrap_or_default(),
            );
            mathml::set_scalar_label(symbol, parameter.mathml_label().as_ref());
        }
        Self { inner }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyModel {
    /// Load the complete embedded Standard Model with default parameters.
    /// No model files or UFO installation are required.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model = hep.Model.standard_model()
    #[staticmethod]
    fn standard_model() -> Self {
        Model::standard_model().into()
    }

    /// Load QCD: gluons, gluon ghosts and quarks, filtered from the Standard Model with its
    /// parameters and their default values.
    ///
    /// By default all six quark flavors are kept. ``quarks`` keeps only the listed flavors
    /// and their antiquarks; ``quarks=[]`` gives pure Yang-Mills theory. ``massless``
    /// zeroes quark masses in the result: True for every kept quark, or the listed
    /// particles exactly as ``with_massless``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model = hep.Model.qcd()
    /// >>> down = hep.Model.qcd(quarks=["d"], massless=["d"])
    /// >>> assert sorted(p.name for p in down.particles) == ["d", "d~", "g", "ghG", "ghG~"]
    /// >>> assert down.particle("d~").is_massless
    /// >>> gluons = hep.Model.qcd(quarks=[])
    /// >>> light = hep.Model.qcd(quarks=["u", "d", "s"], massless=True)
    ///
    /// Parameters
    /// ----------
    /// quarks : sequence[Particle | str | int] or None, optional
    ///     Quark flavors to keep, by particle, name or PDG code; their antiquarks are kept
    ///     too. None keeps all six flavors.
    /// massless : bool | sequence[Particle | str | int] or None, optional
    ///     True zeroes the masses of all kept quarks and a sequence those of the listed
    ///     particles; False or None keeps the Standard Model masses.
    ///
    /// Raises
    /// ------
    /// ModelError
    ///     If a listed particle is unknown or not a quark, or a massless particle is not in
    ///     the model.
    #[staticmethod]
    #[pyo3(signature = (*, quarks=None, massless=None))]
    fn qcd(quarks: Option<Vec<SectorParticle>>, massless: Option<MasslessInput>) -> PyResult<Self> {
        let model = match quarks {
            None => Model::qcd(),
            Some(quarks) => {
                let standard_model = Model::standard_model();
                let quarks = SectorParticle::resolve_all(&quarks, &standard_model)?;
                standard_model.qcd_sector(quarks).map_err(error::model)?
            }
        };
        MasslessInput::apply(massless, model).map(Self::from)
    }

    /// Load QED: the photon and charged fermions, filtered from the Standard Model with its
    /// parameters and their default values.
    ///
    /// By default every charged fermion is kept, the charged leptons and the quarks.
    /// ``fermions`` keeps only the listed fermions and their antiparticles. ``massless``
    /// zeroes fermion masses in the result: True for every kept fermion, or the listed
    /// particles exactly as ``with_massless``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model = hep.Model.qed()
    /// >>> electrons = hep.Model.qed(fermions=["e-"], massless=True)
    /// >>> assert sorted(p.name for p in electrons.particles) == ["a", "e+", "e-"]
    /// >>> assert electrons.particle("e+").is_massless
    /// >>> leptons = hep.Model.qed(fermions=["e-", "mu-", "ta-"], massless=["e-"])
    ///
    /// Parameters
    /// ----------
    /// fermions : sequence[Particle | str | int] or None, optional
    ///     Charged fermions to keep, by particle, name or PDG code; their antiparticles are
    ///     kept too. None keeps every charged fermion.
    /// massless : bool | sequence[Particle | str | int] or None, optional
    ///     True zeroes the masses of all kept fermions and a sequence those of the listed
    ///     particles; False or None keeps the Standard Model masses.
    ///
    /// Raises
    /// ------
    /// ModelError
    ///     If a listed particle is unknown or not a charged fermion, or a massless particle
    ///     is not in the model.
    #[staticmethod]
    #[pyo3(signature = (*, fermions=None, massless=None))]
    fn qed(
        fermions: Option<Vec<SectorParticle>>,
        massless: Option<MasslessInput>,
    ) -> PyResult<Self> {
        let model = match fermions {
            None => Model::qed(),
            Some(fermions) => {
                let standard_model = Model::standard_model();
                let fermions = SectorParticle::resolve_all(&fermions, &standard_model)?;
                standard_model.qed_sector(fermions).map_err(error::model)?
            }
        };
        MasslessInput::apply(massless, model).map(Self::from)
    }

    /// Load the electroweak Standard Model, retaining quarks, Higgs, Goldstones,
    /// and electroweak ghosts, and removing gluons and gluon ghosts.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model = hep.Model.electroweak()
    #[staticmethod]
    fn electroweak() -> Self {
        Model::electroweak().into()
    }

    /// Load strong and electromagnetic interactions of all quarks and charged
    /// leptons, including gluon ghosts, with Standard Model parameters.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model = hep.Model.qcd_qed()
    #[staticmethod]
    fn qcd_qed() -> Self {
        Model::qcd_qed().into()
    }

    /// Load pure SU(3) Yang-Mills theory: gluons and gluon ghosts without quarks.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model = hep.Model.yang_mills()
    #[staticmethod]
    fn yang_mills() -> Self {
        Model::yang_mills().into()
    }

    /// Load a real scalar phi with L_int = -g phi^3 / 3!.
    /// The external parameters mass and g default to one; the width is zero.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model = hep.Model.phi3()
    #[staticmethod]
    fn phi3() -> Self {
        Model::phi3().into()
    }

    /// Load a real scalar phi with L_int = -lam phi^4 / 4!.
    /// The external parameters mass and lam default to one; the width is zero.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model = hep.Model.phi4()
    #[staticmethod]
    fn phi4() -> Self {
        Model::phi4().into()
    }

    /// Load a real scalar phi with L_int = -g phi^3 / 3! - lam phi^4 / 4!.
    /// Independent parameters mass, g, and lam default to one; the width is zero.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model = hep.Model.phi_3_4()
    #[staticmethod]
    fn phi_3_4() -> Self {
        Model::phi_3_4().into()
    }

    /// Load scalar QED in Feynman gauge with a, phi+, and phi-.
    /// Parameters mass=e=1 and lam=0; the scalar potential is
    /// mass^2 |phi|^2 + lam |phi|^4 / 4, and all widths vanish.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model = hep.Model.scalar_qed()
    #[staticmethod]
    fn scalar_qed() -> Self {
        Model::scalar_qed().into()
    }

    /// Load a model from a normalized HEP JSON file.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> from pathlib import Path
    /// >>> from tempfile import TemporaryDirectory
    /// >>> with TemporaryDirectory() as directory:
    /// ...     path = Path(directory) / "model.json"
    /// ...     model.write_json(path)
    /// ...     restored = hep.Model(path)
    /// ...     assert restored.name == model.name
    ///
    /// Parameters
    /// ----------
    /// path : str or os.PathLike
    ///     Path to the JSON model.
    #[new]
    fn new(py: Python<'_>, path: PathBuf) -> PyResult<Self> {
        py.detach(move || Model::from_path(path))
            .map(Self::from)
            .map_err(error::model)
    }

    /// Parse a model from its JSON representation.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model_json = model.to_json()
    /// >>> restored = hep.Model.from_json(model_json)
    /// >>> assert restored.name == model.name
    ///
    /// Parameters
    /// ----------
    /// json : str
    ///     Serialized model object.
    #[staticmethod]
    fn from_json(json: &str) -> PyResult<Self> {
        Model::from_json(json).map(Self::from).map_err(error::model)
    }

    /// Start a scattering process from its incoming and outgoing particles.
    ///
    /// This is the first step of diagram generation:
    /// ``Model -> Process -> FeynmanDiagramSet -> FeynmanDiagram / Amplitude``.
    /// Particles are given by name, PDG code, ``Particle`` or ``ParticleSelector`` and are
    /// checked against this model. Loop order, coupling orders and topology rules are chosen
    /// afterwards, with ``Process.generate_diagrams``, ``Process.amplitude``,
    /// ``Process.cross_section`` or the request methods.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> process = model.process(["e-", "e+"], ["a", "a"])
    /// >>> diagrams = process.generate_diagrams(loops=0, name_prefix="D")
    /// >>> amplitude = diagrams.to_amplitude()
    ///
    /// Parameters
    /// ----------
    /// incoming : sequence[Particle | ParticleSelector | str | int]
    ///     Incoming particles, such as ``["e-", "e+"]`` or ``[11, -11]``.
    /// outgoing : sequence[Particle | ParticleSelector | str | int]
    ///     Outgoing particles. Two empty lists give vacuum diagrams.
    #[pyo3(signature = (incoming, outgoing))]
    fn process(
        &self,
        incoming: Vec<SelectorInput>,
        outgoing: Vec<SelectorInput>,
    ) -> PyResult<PyProcess> {
        PyProcess::from_model(self, incoming, outgoing)
    }

    /// Return the model name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model = hep.Model.standard_model()
    /// >>> model_name = model.name
    #[getter]
    fn name(&self) -> &str {
        self.inner.name()
    }

    /// Return the version of the model file format that this model is written in.
    ///
    /// It is the version of the file from which the model was read. A model that is made from
    /// another one keeps its version. Built-in models and files that name no version have
    /// version 1. ``to_json`` writes a version above 1 as the first key, ``schema_version``.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> model = hep.Model.phi4()
    /// >>> assert model.schema_version == 1
    /// >>> newer = hep.Model.from_json(model.to_json().replace("{", '{"schema_version": 2,', 1))
    /// >>> assert newer.schema_version == 2
    #[getter]
    fn schema_version(&self) -> u32 {
        self.inner.schema_version()
    }

    /// Return the regularization that the counterterms belong to, if the model file states it.
    ///
    /// ``"epsilon"`` is the name of the regulator in the expressions of the couplings, where the
    /// dimension is 4 minus twice the regulator. ``"scheme"`` is ``"BMHV"`` or ``None``.
    ///
    /// Examples
    /// --------
    /// >>> import json
    /// >>> from symbolica.community import hepkit as hep
    /// >>> file = json.loads(hep.Model.phi4().to_json())
    /// >>> file["schema_version"] = 2
    /// >>> file["regularization"] = {"scheme": "BMHV", "epsilon": "eps"}
    /// >>> model = hep.Model.from_json(json.dumps(file))
    /// >>> model.regularization
    /// {'epsilon': 'eps', 'scheme': 'BMHV'}
    #[getter]
    fn regularization(&self) -> Option<BTreeMap<&str, Option<&str>>> {
        let stated = self.inner.regularization()?;
        let scheme = stated.scheme.map(RegularizationScheme::as_str);
        let epsilon = Some(stated.epsilon.as_str());
        Some(BTreeMap::from([("scheme", scheme), ("epsilon", epsilon)]))
    }

    /// Return the applied restriction name, when present.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model = hep.Model.standard_model()
    /// >>> restriction = model.restriction
    #[getter]
    fn restriction(&self) -> Option<String> {
        self.inner.restriction().map(str::to_owned)
    }

    /// Return a copy in which the given particles are massless.
    ///
    /// Each particle's mass parameter becomes exactly zero, so its antiparticle
    /// and every particle sharing that parameter, such as a Goldstone boson
    /// sharing its gauge boson's mass, become massless too. Independent widths
    /// and Yukawa couplings keep their values; values that depend on a zeroed
    /// mass are cleared and ``recompute_with`` evaluates them again. Models
    /// with covariant massive cut multiplets (such as the Standard Model ``Z``
    /// and ``W`` bosons) reject zeroing their masses.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> model = hep.Model.standard_model()
    /// >>> massless = model.with_massless(["t", 5])
    /// >>> assert massless.particle("t~").is_massless
    /// >>> assert not model.particle("t").is_massless
    ///
    /// Parameters
    /// ----------
    /// particles : sequence[Particle | ParticleSelector | str | int]
    ///     Particles, names or PDG codes whose masses are set to zero.
    fn with_massless(&self, particles: Vec<SelectorInput>) -> PyResult<Self> {
        let particles = particles
            .into_iter()
            .map(|particle| ParticleSelector::from(particle).resolve(&self.inner))
            .collect::<Result<Vec<_>, _>>()
            .map_err(|error| error::generation(error.into()))?;
        self.inner
            .with_massless_particles(particles)
            .map(Self::from)
            .map_err(error::model)
    }

    /// Return all particle species in deterministic model order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> fermions = [particle for particle in model.particles if particle.spin == 2]
    #[getter]
    fn particles(&self) -> Vec<PyParticle> {
        self.inner
            .particles()
            .iter()
            .enumerate()
            .map(|(index, _)| {
                PyParticle::new(ParticleId::from_index(index), Arc::clone(&self.inner))
            })
            .collect()
    }

    /// Look up a particle by name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> electron = model.particle("e-")
    /// >>> assert electron.pdg_code == 11
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Particle name or antiname.
    fn particle(&self, name: &str) -> PyResult<PyParticle> {
        self.inner
            .particle_id(name)
            .map(|id| PyParticle::new(id, Arc::clone(&self.inner)))
            .map_err(error::model)
    }

    /// Look up a particle by PDG code.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> particle = model.particle_by_pdg(11)
    ///
    /// Parameters
    /// ----------
    /// pdg : int
    ///     Signed PDG particle code.
    fn particle_by_pdg(
        &self,
        #[pyo3(from_py_with = crate::generation::extract_pdg_code)] pdg: i64,
    ) -> PyResult<PyParticle> {
        self.inner
            .particle_id_by_pdg(pdg)
            .map(|id| PyParticle::new(id, Arc::clone(&self.inner)))
            .map_err(error::model)
    }

    /// Return all external and internal parameters in model order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> external = [p for p in model.parameters if p.nature == hep.model.ParameterNature.EXTERNAL]
    #[getter]
    fn parameters(&self) -> Vec<PyParameter> {
        self.inner
            .parameters()
            .iter()
            .enumerate()
            .map(|(index, _)| {
                PyParameter::new(ParameterId::from_index(index), Arc::clone(&self.inner))
            })
            .collect()
    }

    /// Look up a parameter by name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> mass = model.parameter("MM")
    /// >>> assert mass.nature == hep.model.ParameterNature.EXTERNAL
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Parameter name.
    fn parameter(&self, name: &str) -> PyResult<PyParameter> {
        self.inner
            .parameter_id(name)
            .map(|id| PyParameter::new(id, Arc::clone(&self.inner)))
            .map_err(error::model)
    }

    /// Return all interaction couplings in model order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> qed = [c for c in model.couplings if c.orders.get("QED", 0) > 0]
    #[getter]
    fn couplings(&self) -> Vec<PyCoupling> {
        self.inner
            .couplings()
            .iter()
            .enumerate()
            .map(|(index, _)| {
                PyCoupling::new(CouplingId::from_index(index), Arc::clone(&self.inner))
            })
            .collect()
    }

    /// Look up a coupling by name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> coupling = model.coupling("GC_1")
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Coupling name.
    fn coupling(&self, name: &str) -> PyResult<PyCoupling> {
        self.inner
            .coupling_id(name)
            .map(|id| PyCoupling::new(id, Arc::clone(&self.inner)))
            .map_err(error::model)
    }

    /// Parse a diagram expression with this model's parameter, coupling and regulator names.
    ///
    /// Graph and tensor functions use the same short names as DOT input.
    /// Bare ``dim``, ``dim_hat`` and ``Nc`` resolve to ``gammalooprs::dim``,
    /// ``gammalooprs::dim_hat`` and ``spenso::Nc``, unless the model has a parameter
    /// or coupling of that name.
    /// Other unknown names use the calling module's Symbolica namespace, as in
    /// ``E(...)``. Explicit namespaces select the exact symbol.
    ///
    /// Examples
    /// --------
    /// >>> model = hep.Model.standard_model()
    /// >>> weight = model.parse_expression("GC_11*Q(0,cind(0))")
    /// >>> assert model.parse_expression("MT") == model.parameter("MT").symbol
    ///
    /// Parameters
    /// ----------
    /// source : str
    ///     Symbolica expression in diagram notation.
    ///
    /// Returns
    /// -------
    /// Expression
    ///     Parsed expression, suitable for operations such as ``model.expand_couplings``.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the expression cannot be parsed.
    fn parse_expression(&self, py: Python<'_>, source: &str) -> PyResult<PythonExpression> {
        symbols::parse_expression(source, python::get_namespace(py)?, Some(&self.inner))
            .map(PythonExpression::from)
            .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// Replace named UFO coefficients by their analytic model expressions.
    ///
    /// The input and the stored model are unchanged.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> analytic = model.expand_couplings(S("UFO::GC_11"))
    ///
    /// Parameters
    /// ----------
    /// expression : Expression
    ///     Symbolica expression containing named couplings from this model.
    #[gen_stub(skip)]
    fn expand_couplings(
        &self,
        py: Python<'_>,
        expression: &Bound<'_, PyAny>,
    ) -> PyResult<Py<PyAny>> {
        if let Ok(tensor) = expression.extract::<PyRef<'_, TensorExpression>>() {
            let result = self
                .inner
                .expand_couplings(tensor.structured().expression());
            return TensorExpression::preserving_interface(&tensor, py, result).map(Py::into_any);
        }
        let input = expression.extract::<PyRef<'_, PythonExpression>>()?;
        let result = self.inner.expand_couplings(&input.expr);
        Py::new(py, PythonExpression { expr: result }).map(Py::into_any)
    }

    /// Return exact model scalar bindings with all named dependencies resolved.
    ///
    /// Internal parameter and coupling definitions remain analytic; cached
    /// dependent values are not used. Numerical model/card inputs are converted
    /// to exact binary64 rationals. This operation does not mutate the model or
    /// numerically recompute it. Unknown symbols and UFO functions outside the
    /// returned map are retained, not evaluated.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import E
    /// >>> model = hep.Model.standard_model()
    /// >>> values = model.scalar_bindings(overrides={
    /// ...     model.parameter("MT").symbol: E("345/2"),
    /// ...     model.parameter("ymt").symbol: E("345/2"),
    /// ...     model.parameter("WT").symbol: E("0"),
    /// ...     model.parameter("WH").symbol: E("0"),
    /// ... })
    /// >>> assert values[model.parameter("MT").symbol] == E("345/2")
    ///
    /// Parameters
    /// ----------
    /// card : ParameterCard or None, optional
    ///     Restriction applied to a copy, including explicit internal overrides.
    ///     Pass it explicitly even if already applied to the model, because
    ///     the model does not retain the history of internal overrides.
    /// overrides : dict[Expression, Expression] or None, optional
    ///     Exact scalar definitions, keyed by plain symbols. They take
    ///     precedence over model/card values before dependencies are resolved.
    ///     Model parameters can be set here without creating a parameter card.
    ///
    /// Returns
    /// -------
    /// dict[Expression, Expression]
    ///     Exact symbolic expressions keyed by model and additional override symbols.
    #[pyo3(signature = (card=None, *, overrides=None))]
    #[gen_stub(override_return_type(type_repr="typing.Dict[symbolica.Expression, symbolica.Expression]", imports=("typing", "symbolica")))]
    fn scalar_bindings<'py>(
        &self,
        py: Python<'py>,
        card: Option<&PyParameterCard>,
        #[gen_stub(override_type(type_repr="typing.Optional[typing.Dict[symbolica.Expression, symbolica.Expression]]", imports=("typing", "symbolica")))]
        overrides: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let mut native_overrides = BTreeMap::new();
        if let Some(overrides) = overrides {
            for (key, value) in overrides.iter() {
                let key = key.extract::<PyRef<'_, PythonExpression>>()?;
                let AtomView::Var(symbol) = key.expr.as_view() else {
                    return Err(PyValueError::new_err(
                        "scalar binding keys must be plain symbols",
                    ));
                };
                let value = value.extract::<PyRef<'_, PythonExpression>>()?;
                native_overrides.insert(symbol.get_symbol(), value.expr.clone());
            }
        }
        let bindings = self
            .inner
            .scalar_bindings(card.map(|card| &card.inner), &native_overrides)
            .map_err(error::model)?;
        let result = PyDict::new(py);
        for (symbol, value) in bindings {
            result.set_item(
                Py::new(
                    py,
                    PythonExpression {
                        expr: Atom::var(symbol),
                    },
                )?,
                Py::new(py, PythonExpression { expr: value })?,
            )?;
        }
        Ok(result)
    }

    /// Return all interaction vertex rules in model order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> electron_vertices = [v for v in model.vertex_rules if "e-" in v.particles]
    #[getter]
    fn vertex_rules(&self) -> Vec<PyVertexRule> {
        self.inner
            .vertex_rules()
            .iter()
            .enumerate()
            .map(|(index, _)| {
                PyVertexRule::new(VertexRuleId::from_index(index), Arc::clone(&self.inner))
            })
            .collect()
    }

    /// Look up a vertex rule by name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> vertex = model.vertex_rule("V_1")
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Vertex-rule name.
    fn vertex_rule(&self, name: &str) -> PyResult<PyVertexRule> {
        self.inner
            .vertex_rule_id(name)
            .map(|id| PyVertexRule::new(id, Arc::clone(&self.inner)))
            .map_err(error::model)
    }

    /// Return all reusable Lorentz structures in model order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> lorentz_by_name = {item.name: item for item in model.lorentz_structures}
    #[getter]
    fn lorentz_structures(&self) -> Vec<PyLorentzStructure> {
        self.inner
            .lorentz_structures()
            .iter()
            .enumerate()
            .map(|(index, _)| {
                PyLorentzStructure::new(
                    LorentzStructureId::from_index(index),
                    Arc::clone(&self.inner),
                )
            })
            .collect()
    }

    /// Look up a Lorentz structure by name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> lorentz = model.lorentz_structure("FFV1")
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Lorentz-structure name.
    fn lorentz_structure(&self, name: &str) -> PyResult<PyLorentzStructure> {
        self.inner
            .lorentz_structure_id(name)
            .map(|id| PyLorentzStructure::new(id, Arc::clone(&self.inner)))
            .map_err(error::model)
    }

    /// Return all model-defined propagators in model order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> propagators_by_name = {item.name: item for item in model.propagators}
    #[getter]
    fn propagators(&self) -> Vec<PyPropagator> {
        self.inner
            .propagators()
            .iter()
            .enumerate()
            .map(|(index, _)| {
                PyPropagator::new(PropagatorId::from_index(index), Arc::clone(&self.inner))
            })
            .collect()
    }

    /// Look up a propagator by name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> name = model.propagators[0].name
    /// >>> propagator = model.propagator(name)
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Propagator name.
    fn propagator(&self, name: &str) -> PyResult<PyPropagator> {
        self.inner
            .propagator_id(name)
            .map(|id| PyPropagator::new(id, Arc::clone(&self.inner)))
            .map_err(error::model)
    }

    /// Return all helper functions available to model expressions.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> functions = {function.name: function for function in model.functions}
    #[getter]
    fn functions(&self) -> Vec<PyModelFunction> {
        self.inner
            .functions()
            .iter()
            .enumerate()
            .map(|(index, _)| {
                PyModelFunction::new(ModelFunctionId::from_index(index), Arc::clone(&self.inner))
            })
            .collect()
    }

    /// Look up a model function by name.
    ///
    /// Examples
    /// --------
    /// Using ``model`` from the class example. A model may have no helper functions:
    ///
    /// >>> functions = [model.function(item.name) for item in model.functions]
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Function name.
    fn function(&self, name: &str) -> PyResult<PyModelFunction> {
        self.inner
            .function_id(name)
            .map(|id| PyModelFunction::new(id, Arc::clone(&self.inner)))
            .map_err(error::model)
    }

    /// Return all momentum-dependent model form factors in model order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> form_factors = {factor.name: factor for factor in model.form_factors}
    #[getter]
    fn form_factors(&self) -> Vec<PyFormFactor> {
        self.inner
            .form_factors()
            .iter()
            .enumerate()
            .map(|(index, _)| {
                PyFormFactor::new(
                    ModelFormFactorId::from_index(index),
                    Arc::clone(&self.inner),
                )
            })
            .collect()
    }

    /// Look up a form factor by name.
    ///
    /// Examples
    /// --------
    /// Using ``model`` from the class example. A model may have no form factors:
    ///
    /// >>> form_factors = [model.form_factor(item.name) for item in model.form_factors]
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Form-factor name.
    fn form_factor(&self, name: &str) -> PyResult<PyFormFactor> {
        self.inner
            .form_factor_id(name)
            .map(|id| PyFormFactor::new(id, Arc::clone(&self.inner)))
            .map_err(error::model)
    }

    /// Build a parameter card from the model's current external values.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> card = model.default_parameter_card()
    fn default_parameter_card(&self) -> PyResult<PyParameterCard> {
        self.inner
            .default_parameter_card()
            .map(Into::into)
            .map_err(error::model)
    }

    /// Return a copy with a parameter card applied atomically.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> card = model.default_parameter_card()
    /// >>> card.set("MM", 0.105658, 0.0)
    /// >>> updated = model.with_parameter_card(card)
    ///
    /// Parameters
    /// ----------
    /// card : ParameterCard
    ///     External parameter values to apply.
    /// evaluator : Callable[[EvaluationRequest], EvaluatedValues] or None
    ///     Optional evaluator used to recompute dependent values.
    #[pyo3(signature = (card, evaluator=None))]
    fn with_parameter_card(
        &self,
        card: &PyParameterCard,
        #[gen_stub(override_type(
            type_repr = "collections.abc.Callable[[EvaluationRequest], EvaluatedValues] | None",
            imports = ("collections.abc")
        ))]
        evaluator: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Self> {
        let mut model = self.inner.as_ref().clone();
        if let Some(callable) = evaluator {
            let mut evaluator = PythonModelEvaluator {
                callable,
                model: Arc::clone(&self.inner),
            };
            model
                .apply_parameter_card_with(&card.inner, &mut evaluator)
                .map_err(error::recompute)?;
        } else {
            model
                .apply_parameter_card(&card.inner)
                .map_err(error::model)?;
        }
        Ok(model.into())
    }

    /// Return a copy with all dependent values recomputed by a callback.
    ///
    /// Examples
    /// --------
    /// This callback evaluates the built-in scalar model at its default coupling
    /// ``lam=1``. See ``EvaluationRequest`` for callback inputs.
    ///
    /// >>> from symbolica import S, E
    /// >>> from symbolica.community import hepkit as hep
    /// >>> model = hep.Model.phi4()
    /// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
    /// >>> requests = []
    /// >>> def evaluate(request):
    /// ...     requests.append(request)
    /// ...     return hep.model.EvaluatedValues(
    /// ...         couplings={"SCALAR_COUPLING": (0.0, -1.0)},
    /// ...     )
    /// >>> updated_model = model.recompute_with(evaluate)
    /// >>> request = requests[0]
    /// >>> formulas = {item.name: item.expression for item in request.couplings}
    ///
    /// Parameters
    /// ----------
    /// evaluator : Callable[[EvaluationRequest], EvaluatedValues]
    ///     Callback that evaluates every expression in a request.
    fn recompute_with(
        &self,
        #[gen_stub(override_type(
            type_repr = "collections.abc.Callable[[EvaluationRequest], EvaluatedValues]",
            imports = ("collections.abc")
        ))]
        evaluator: &Bound<'_, PyAny>,
    ) -> PyResult<Self> {
        let mut model = self.inner.as_ref().clone();
        let mut evaluator = PythonModelEvaluator {
            callable: evaluator,
            model: Arc::clone(&self.inner),
        };
        model
            .recompute_with(&mut evaluator)
            .map_err(error::recompute)?;
        Ok(model.into())
    }

    /// Serialize the model as JSON.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model.to_json(pretty=False)
    ///
    /// Parameters
    /// ----------
    /// pretty : bool
    ///     Indent the output when true.
    #[pyo3(signature = (pretty=true))]
    fn to_json(&self, pretty: bool) -> PyResult<String> {
        if pretty {
            self.inner.to_json_pretty()
        } else {
            self.inner.to_json()
        }
        .map_err(error::model)
    }

    /// Write the model to a JSON file.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> model.write_json("model.json")
    ///
    /// Parameters
    /// ----------
    /// path : str or os.PathLike
    ///     Destination for the JSON model.
    fn write_json(&self, py: Python<'_>, path: PathBuf) -> PyResult<()> {
        let model = self.inner.clone();
        py.detach(move || model.write_json(path))
            .map_err(error::model)
    }

    /// Summarize the defining data as well as the name and particle count.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> print(model)
    fn __repr__(&self) -> String {
        format!(
            "Model(name='{}', particles={})",
            self.inner.name(),
            self.inner.particles().len()
        )
    }

    /// Render a compact inventory of the model in notebook frontends.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(model)
    fn _repr_html_(&self) -> String {
        let restriction = self
            .inner
            .restriction()
            .map_or_else(|| "none".to_owned(), display::escape_html);
        format!(
            "<div class=\"feynkit-model\" style=\"display:inline-block;max-width:100%;\
             overflow-x:auto\"><strong>{}</strong><span style=\"margin-left:.45rem;\
             opacity:.7\">restriction: {restriction}</span><table style=\"border-collapse:\
             collapse;margin-top:.35rem\"><thead><tr><th style=\"padding:.2rem .65rem;\
             text-align:right\">particles</th><th style=\"padding:.2rem .65rem;text-align:\
             right\">parameters</th><th style=\"padding:.2rem .65rem;text-align:right\">\
             couplings</th><th style=\"padding:.2rem .65rem;text-align:right\">vertex rules\
             </th><th style=\"padding:.2rem .65rem;text-align:right\">Lorentz structures\
             </th></tr></thead><tbody><tr><td style=\"padding:.2rem .65rem;text-align:right\">\
             {}</td><td style=\"padding:.2rem .65rem;text-align:right\">{}</td><td style=\"\
             padding:.2rem .65rem;text-align:right\">{}</td><td style=\"padding:.2rem .65rem;\
             text-align:right\">{}</td><td style=\"padding:.2rem .65rem;text-align:right\">\
             {}</td></tr></tbody></table></div>",
            display::escape_html(self.inner.name()),
            self.inner.particles().len(),
            self.inner.parameters().len(),
            self.inner.couplings().len(),
            self.inner.vertex_rules().len(),
            self.inner.lorentz_structures().len(),
        )
    }

    /// Write the concise model summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Model`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(model)
    ///
    /// Parameters
    /// ----------
    /// pretty : object
    ///     The IPython pretty-printer object.
    /// cycle : bool
    ///     Whether this object is part of a recursive formatting cycle.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "...".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyParticle>()?;
    module.add_class::<PyParameterNature>()?;
    module.add_class::<PyParameterType>()?;
    module.add_class::<PyParameter>()?;
    module.add_class::<PyCoupling>()?;
    module.add_class::<PyVertexRule>()?;
    module.add_class::<PyLorentzStructure>()?;
    module.add_class::<PyPropagator>()?;
    module.add_class::<PyModelFunction>()?;
    module.add_class::<PyFormFactor>()?;
    module.add_class::<PyModelExpression>()?;
    module.add_class::<PyEvaluationRequest>()?;
    module.add_class::<PyEvaluatedValues>()?;
    module.add_class::<PyParameterCard>()?;
    module.add_class::<PyModel>()?;
    Ok(())
}

#[cfg(feature = "python-stubs")]
submit! {
    gen_methods_from_python! {
        r#"
        import typing

        class PyModel:
            @typing.overload
            def expand_couplings(
                self,
                expression: pyo3_stub_gen.RustType["TensorExpression"],
            ) -> pyo3_stub_gen.RustType["TensorExpression"]:
                """
                Replace named UFO coefficients by their analytic model expressions.

                The input and the stored model are unchanged.

                Examples
                --------
                Using the setup in the ``Model`` class example:

                >>> analytic = model.expand_couplings(S("UFO::GC_11"))

                Parameters
                ----------
                expression : Expression
                    Symbolica expression containing named couplings from this model.
                """

            @typing.overload
            def expand_couplings(
                self,
                expression: pyo3_stub_gen.RustType["PythonExpression"],
            ) -> pyo3_stub_gen.RustType["PythonExpression"]:
                """
                Replace named UFO coefficients by their analytic model expressions.

                The input and the stored model are unchanged.

                Examples
                --------
                Using the setup in the ``Model`` class example:

                >>> analytic = model.expand_couplings(S("UFO::GC_11"))

                Parameters
                ----------
                expression : Expression
                    Symbolica expression containing named couplings from this model.
                """
        "#
    }
}

#[cfg(test)]
mod tests {
    use std::ffi::CString;

    use pyo3::types::PyDict;
    use serde_json::json;

    use super::*;
    use crate::display::tests as display_tests;

    #[test]
    fn native_model_borrow_preserves_shared_identity() {
        let model = Arc::new(Model::phi4());
        let wrapper = PyModel::from(Arc::clone(&model));
        assert!(Arc::ptr_eq(wrapper.as_model(), &model));
        let retained = Arc::clone(wrapper.as_model());
        drop(wrapper);
        assert!(Arc::ptr_eq(&retained, &model));
    }

    #[test]
    fn particle_html_shows_mass_and_width_as_mathematics() {
        Python::initialize();
        Python::attach(|py| {
            let model = Arc::new(Model::standard_model());
            for (name, mass, width) in [
                (
                    "Z",
                    "<msub><mi>m</mi><mi>Z</mi></msub>",
                    "<msub><mi>Γ</mi><mi>Z</mi></msub>",
                ),
                ("d", "<msub><mi>m</mi><mi>d</mi></msub>", "<mn>0</mn>"),
                ("a", "<mn>0</mn>", "<mn>0</mn>"),
            ] {
                let particle =
                    PyParticle::new(model.particle_id(name).unwrap(), Arc::clone(&model));
                let html = particle._repr_html_(py).unwrap();
                for (label, expected) in [("Mass", mass), ("Width", width)] {
                    let row = html
                        .split("<tr")
                        .find(|row| row.contains(&format!(">{label}<")))
                        .unwrap();
                    assert!(row.contains(expected), "{name} {label}: {row}");
                    assert!(!row.contains("ZERO"), "{name} {label}: {row}");
                }
            }
        });
    }

    #[test]
    fn a_vertex_rule_shows_its_grassmann_order_if_it_states_one() {
        let model = Model::standard_model();
        let electron = model.particle_id("e-").unwrap();
        let mut definition = serde_json::to_value(model.qed_sector([electron]).unwrap()).unwrap();
        let version_1 = Model::from_json(&definition.to_string()).unwrap();
        definition["schema_version"] = json!(2);
        definition["vertex_rules"][0]["grassmann_order"] = json!([1, 0]);
        let version_2 = Model::from_json(&definition.to_string()).unwrap();
        Python::initialize();
        Python::attach(|py| {
            for (model, version, order, sign) in [
                (version_1, 1, None, 1),
                (version_2, 2, Some(vec![1, 0]), -1),
            ] {
                let model = PyModel::from(Arc::new(model));
                assert_eq!(model.schema_version(), version);
                let rule =
                    PyVertexRule::new(VertexRuleId::from_index(0), Arc::clone(model.as_model()));
                assert_eq!(rule.grassmann_order(), order);
                assert_eq!(rule.coupling_sign().unwrap(), sign);
                let stated = order.is_some();
                let text = rule.__repr__();
                assert_eq!(text.contains("grassmann_order=[1, 0]"), stated, "{text}");
                assert_eq!(text.contains("grassmann_order"), stated, "{text}");
                let html = rule._repr_html_(py).unwrap();
                assert_eq!(html.contains("Grassmann order"), stated, "{html}");
                assert_eq!(html.contains(">2, 1<"), stated, "{html}");
            }
        });
    }

    #[test]
    fn a_coupling_with_a_pole_shows_its_terms_and_has_no_number() {
        let mut definition = serde_json::to_value(Model::phi4()).unwrap();
        definition["schema_version"] = json!(2);
        definition["regularization"] = json!({"epsilon": "eps"});
        let mut pole = definition["couplings"][0].clone();
        pole["name"] = json!("POLE");
        pole["expression"] = json!("3*lam^2/eps");
        pole["laurent"] = json!({"variable": "eps", "terms": {"-1": "3*lam^2"}});
        pole["value"] = json!(null);
        definition["couplings"].as_array_mut().unwrap().push(pole);
        let model = Model::from_json(&definition.to_string()).unwrap();
        let model = PyModel::from(Arc::new(model));
        let expected = [("epsilon", Some("eps")), ("scheme", None)];
        assert_eq!(model.regularization(), Some(BTreeMap::from(expected)));
        let coupling =
            |index| PyCoupling::new(CouplingId::from_index(index), Arc::clone(model.as_model()));
        Python::initialize();
        Python::attach(|py| {
            assert!(coupling(0).laurent().is_none());
            assert!(coupling(0).value(py).is_ok());
            let terms = coupling(1).laurent().unwrap();
            let terms: Vec<_> = terms
                .iter()
                .map(|(power, term)| (*power, &term.expr))
                .collect();
            let expected = symbolica::parse!("3*UFO::lam^2");
            assert_eq!(terms, [(-1, &expected)]);
            let error = coupling(1).value(py).unwrap_err().to_string();
            assert!(error.contains("depends on the regulator"), "{error}");
            for index in 0..2 {
                let html = coupling(index)._repr_html_(py).unwrap();
                for text in [coupling(index).__repr__(), html] {
                    let has = |part: &str| text.contains(part);
                    assert_eq!(has("none, see `laurent`"), index == 1, "{text}");
                    assert!(!has("not evaluated"), "{text}");
                }
            }
        });
    }

    #[test]
    fn external_ufo_parameters_keep_their_derived_labels() {
        // Declarations of assets/models/ufo/scalars, which supplies LaTeX names only.
        let parameters = [
            ("lam", r"\lambda", "λ", "<mi>λ</mi>"),
            (
                "mass_scalar_1",
                "m_1",
                "m_(1)",
                "<msub><mi>m</mi><mn>1</mn></msub>",
            ),
            (
                "width_scalar_2",
                "w_2",
                "w_(2)",
                "<msub><mi>w</mi><mn>2</mn></msub>",
            ),
            (
                "aEW",
                r"\alpha _{\text{EW}}",
                "α_(\"EW\")",
                "<msub><mi>α</mi><mi>EW</mi></msub>",
            ),
        ];
        Python::initialize();
        Python::attach(|py| {
            // A symbol that precedes its model, as in a notebook, has no printer of its own.
            for prefix in ["derived_", "existing_"] {
                let names = parameters.map(|(name, ..)| format!("{prefix}{name}"));
                if prefix == "existing_" {
                    for name in &names {
                        symbol!(&format!("UFO::{name}"));
                    }
                }
                let mut definition = serde_json::to_value(Model::empty("scalars")).unwrap();
                definition["parameters"] = names
                    .iter()
                    .zip(parameters)
                    .map(|(name, (_, texname, ..))| {
                        json!({
                            "name": name, "nature": "external", "parameter_type": "real",
                            "value": [1.0, 0.0], "texname": texname
                        })
                    })
                    .collect();
                let model = PyModel::from(Model::from_json(&definition.to_string()).unwrap());
                for (name, (_, _, typst, mathml)) in names.iter().zip(parameters) {
                    let parameter = model.inner.parameter(name).unwrap();
                    assert!(parameter.typstname.is_none() && parameter.mathmlname.is_none());
                    let atom = Atom::var(symbol!(&format!("UFO::{name}")));
                    let html = display::expression_html(py, atom.clone().into()).unwrap();
                    assert!(html.contains(mathml), "{name}: {html}");
                    let source: String = TensorExpression::from_atom_interface(py, atom, None)
                        .unwrap()
                        .call_method0(py, "to_typst")
                        .unwrap()
                        .extract(py)
                        .unwrap();
                    assert!(source.contains(typst), "{name}: {source}");
                    assert!(!source.contains(name), "{name}: {source}");
                }
            }
        });
    }

    const MODEL_JSON: &str = r#"{
        "name": "scalar",
        "restriction": null,
        "orders": [{"name":"QED","expansion_order":99,"hierarchy":1}],
        "parameters": [{
            "name":"ZERO","lhablock":null,"lhacode":null,"nature":"internal",
            "parameter_type":"real","value":[0.0,0.0],"expression":null
        },{
            "name":"mass","lhablock":"MASS","lhacode":[1],"nature":"external",
            "parameter_type":"real","value":[1.0,0.0],"expression":null
        },{
            "name":"double_mass","lhablock":null,"lhacode":null,"nature":"internal",
            "parameter_type":"complex","value":[2.0,0.0],"expression":"2*mass"
        }],
        "particles": [{
            "pdg_code":1,"name":"s","antiname":"s","spin":1,"color":1,
            "mass":"mass","width":"ZERO","texname":"s","antitexname":"s",
            "charge":0.0,"ghost_number":0,"lepton_number":0,"y_charge":0,
            "propagator":"s_prop"
        },{
            "pdg_code":11,"name":"e-","antiname":"e+","spin":2,"color":1,
            "mass":"mass","width":"ZERO","texname":"e^-","antitexname":"e^+",
            "charge":-1.0,"ghost_number":0,"lepton_number":1,"y_charge":-1
        },{
            "pdg_code":-11,"name":"e+","antiname":"e-","spin":2,"color":1,
            "mass":"mass","width":"ZERO","texname":"e^+","antitexname":"e^-",
            "charge":1.0,"ghost_number":0,"lepton_number":-1,"y_charge":1
        }],
        "propagators": [{
            "name":"s_prop","particle":"s","numerator":"1","denominator":"P^2-mass^2"
        }],
        "lorentz_structures": [{"name":"L1","spins":[1,1,1],"structure":"1"}],
        "couplings": [{
            "name":"GC1","expression":"double_mass","orders":[["QED",1]],"value":[2.0,0.0]
        }],
        "vertex_rules": [{
            "name":"V1","particles":["s","s","s"],"color_structures":["1"],
            "lorentz_structures":["L1"],"couplings":[["GC1"]]
        }],
        "functions":[{"name":"twice","arguments":["x"],"expression":"2*x"}],
        "form_factors":[{"name":"FF1","type":"complex","value":"twice(P(1)^2)"}]
    }"#;

    fn registered_module<'py>(py: Python<'py>) -> Bound<'py, PyModule> {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        module
    }

    #[test]
    fn model_constructor_loads_paths_and_reports_read_errors() {
        let directory = tempfile::tempdir().unwrap();
        let model_path = directory.path().join("model.json");
        let missing_path = directory.path().join("missing.json");
        std::fs::write(&model_path, MODEL_JSON).unwrap();

        Python::initialize();
        Python::attach(|py| {
            let module = registered_module(py);
            let locals = PyDict::new(py);
            locals.set_item("fk", &module).unwrap();
            locals
                .set_item("MODEL_PATH", model_path.to_string_lossy().as_ref())
                .unwrap();
            locals
                .set_item("MISSING_PATH", missing_path.to_string_lossy().as_ref())
                .unwrap();
            let code = CString::new(
                r#"
from pathlib import Path

model = fk.Model(Path(MODEL_PATH))
assert model.name == "scalar"
assert model.particle("e-").antiparticle.name == "e+"
assert not hasattr(fk.Model, "from_path")

try:
    fk.Model(MISSING_PATH)
except fk.model.ModelError as error:
    assert "missing.json" in str(error)
else:
    raise AssertionError("loading a missing model path must raise ModelError")
"#,
            )
            .unwrap();
            py.run(&code, Some(&locals), Some(&locals)).unwrap();
        });
    }

    #[test]
    fn exposes_typed_model_entities_and_atomic_python_evaluation() {
        Python::initialize();
        Python::attach(|py| {
            let module = registered_module(py);
            let locals = PyDict::new(py);
            locals.set_item("fk", &module).unwrap();
            locals.set_item("MODEL_JSON", MODEL_JSON).unwrap();
            let code = CString::new(
                r#"
model = fk.Model.from_json(MODEL_JSON)

try:
    model.parse_expression("g+")
except ValueError:
    pass
else:
    raise AssertionError("malformed diagram input must raise ValueError")

def plain(expression):
    return expression.format(
        max_line_length=None,
        color_top_level_sum=False,
        color_builtin_symbols=False,
        bracket_level_colors=None,
        multiplication_operator="*",
        num_exp_as_superscript=False,
    )

electron = model.particle_by_pdg(11)
positron = electron.antiparticle
assert isinstance(positron, fk.model.Particle)
assert positron.name == "e+"
assert positron.pdg_code == -11
assert str(positron.charge) == "1"
assert positron.antiparticle.name == "e-"

scalar = model.particle("s")
assert scalar.is_self_antiparticle
assert scalar.antiparticle.name == scalar.name
assert scalar.antiparticle.pdg_code == scalar.pdg_code

# A particle keeps enough native model context to resolve its antiparticle
# after the Python Model object has gone out of scope.
detached_positron = fk.Model.from_json(MODEL_JSON).particle("e-").antiparticle
assert detached_positron.name == "e+"
assert detached_positron.antiparticle.name == "e-"

assert len(model.parameters) == 3
mass = model.parameter("mass")
assert isinstance(mass, fk.model.Parameter)
assert mass.name == "mass"
assert mass.lhablock == "MASS"
assert mass.lhacode == [1]
assert mass.nature == fk.model.ParameterNature.EXTERNAL
assert mass.parameter_type == fk.model.ParameterType.REAL
assert mass.value == 1.0 + 0.0j
try:
    mass.name = "changed"
except AttributeError:
    pass
else:
    raise AssertionError("model entity wrappers must be immutable")

internal = model.parameter("double_mass")
assert internal.nature == fk.model.ParameterNature.INTERNAL
assert internal.parameter_type == fk.model.ParameterType.COMPLEX
assert plain(internal.expression) == "2*mass"

coupling = model.coupling("GC1")
assert isinstance(coupling, fk.model.Coupling)
assert coupling.orders == {"QED": 1}
assert coupling.value == 2.0 + 0.0j

vertex = model.vertex_rule("V1")
assert isinstance(vertex, fk.model.VertexRule)
assert vertex.particles == ["s", "s", "s"]
assert [str(structure) for structure in vertex.color_structures] == ["1"]
assert vertex.lorentz_structures == ["L1"]
assert vertex.couplings == [["GC1"]]
assert vertex.coupling_orders() == {"QED": 1}

lorentz = model.lorentz_structure("L1")
assert isinstance(lorentz, fk.model.LorentzStructure)
assert lorentz.spins == [1, 1, 1]
assert plain(lorentz.structure) == "1"

propagator = model.propagator("s_prop")
assert isinstance(propagator, fk.model.Propagator)
assert propagator.particle == "s"
assert plain(propagator.numerator) == "1"
denominator = str(propagator.denominator)
assert "P^2" in denominator and "mass^2" in denominator

function = model.function("twice")
assert isinstance(function, fk.model.ModelFunction)
assert function.arguments == ["x"]
assert plain(function.expression) == "2*x"

form_factor = model.form_factor("FF1")
assert isinstance(form_factor, fk.model.FormFactor)
assert form_factor.type_name == "complex"
assert plain(form_factor.value) == "twice(P(1)^2)"

assert all(isinstance(value, fk.model.Parameter) for value in model.parameters)
assert all(isinstance(value, fk.model.Coupling) for value in model.couplings)
assert all(isinstance(value, fk.model.VertexRule) for value in model.vertex_rules)
assert all(isinstance(value, fk.model.LorentzStructure) for value in model.lorentz_structures)
assert all(isinstance(value, fk.model.Propagator) for value in model.propagators)
assert all(isinstance(value, fk.model.ModelFunction) for value in model.functions)
assert all(isinstance(value, fk.model.FormFactor) for value in model.form_factors)

requests = []
def evaluate(request):
    assert isinstance(request, fk.model.EvaluationRequest)
    assert all(isinstance(value, fk.model.ModelExpression) for value in request.internal_parameters)
    assert all(isinstance(value, fk.model.ModelExpression) for value in request.couplings)
    assert request.internal_parameters[0].name == "double_mass"
    assert request.internal_parameters[0].expression == 2 * model.parameter("mass").symbol
    assert request.couplings[0].name == "GC1"
    assert request.couplings[0].expression == model.coupling("GC1").expression
    assert request.functions[0].name == "twice"
    assert request.form_factors[0].name == "FF1"
    requests.append(request)
    real, imaginary = request.known_parameters["mass"]
    value = (2.0 * real, 2.0 * imaginary)
    return fk.model.EvaluatedValues(
        internal_parameters={"double_mass": value},
        couplings={"GC1": value},
    )

recomputed = model.recompute_with(evaluate)
assert isinstance(recomputed, fk.Model)
assert recomputed.parameter("double_mass").value == 2.0 + 0.0j
assert recomputed.coupling("GC1").value == 2.0 + 0.0j
assert model.parameter("double_mass").value == 2.0 + 0.0j

card = fk.model.ParameterCard()
card.set("mass", 3.0, 0.5)
updated = model.with_parameter_card(card, evaluator=evaluate)
assert updated.parameter("mass").value == 3.0 + 0.5j
assert updated.parameter("double_mass").value == 6.0 + 1.0j
assert updated.coupling("GC1").value == 6.0 + 1.0j
assert requests[-1].known_parameters["mass"] == (3.0, 0.5)

invalidated = model.with_parameter_card(card)
assert invalidated.parameter("mass").value == 3.0 + 0.5j
try:
    invalidated.parameter("double_mass").value
except fk.model.ModelError:
    pass
else:
    raise AssertionError("invalidated parameters must reject value access")
try:
    invalidated.coupling("GC1").value
except fk.model.ModelError:
    pass
else:
    raise AssertionError("invalidated couplings must reject value access")

before = model.to_json(pretty=False)
def fail(_request):
    raise ValueError("evaluator failed")

try:
    model.with_parameter_card(card, evaluator=fail)
except ValueError as error:
    assert str(error) == "evaluator failed"
else:
    raise AssertionError("the evaluator exception must be preserved")
assert model.to_json(pretty=False) == before

try:
    model.recompute_with(lambda _request: fk.model.EvaluatedValues())
except fk.model.ModelError as error:
    assert "did not return a value" in str(error)
else:
    raise AssertionError("incomplete evaluated values must be rejected")
assert model.to_json(pretty=False) == before

try:
    model.recompute_with(lambda _request: {})
except TypeError:
    pass
else:
    raise AssertionError("the evaluator must return EvaluatedValues")
assert model.to_json(pretty=False) == before

sm = fk.Model.standard_model()
massless = sm.with_massless(["t", 5, sm.particle("ta-")])
assert massless.particle("t~").is_massless
assert massless.particle("b").is_massless
assert massless.particle("ta+").is_massless
assert not sm.particle("t").is_massless

try:
    massless.with_massless([sm.particle("c")])
except Exception:
    pass
else:
    raise AssertionError("cross-model particles must be rejected")

try:
    massless.with_parameter_card(sm.default_parameter_card())
except fk.model.ModelError as error:
    assert "MB" in str(error)
else:
    raise AssertionError("nonzero card values for exact zeros must be rejected")
"#,
            )
            .unwrap();
            py.run(&code, Some(&locals), Some(&locals)).unwrap();
        });
    }

    #[test]
    fn parameter_card_html_is_sorted_escaped_and_bounded() {
        let mut card = PyParameterCard::new();
        card.set("mass".to_owned(), 1.5, 0.0);
        card.set("<alpha&>".to_owned(), 0.25, -1.0);
        let html = card._repr_html_();
        display_tests::assert_well_formed(&html);
        display_tests::assert_theme_neutral(&html);
        assert!(
            html.contains("<strong>Parameter card (2)</strong>"),
            "{html}"
        );
        assert!(html.contains("<code>&lt;alpha&amp;&gt;</code>"), "{html}");
        assert!(!html.contains("<alpha"), "{html}");
        assert!(html.contains(">1.5</td>"), "{html}");
        assert!(html.contains(">0.25 -1i</td>"), "{html}");
        assert!(html.find("alpha").unwrap() < html.find("mass").unwrap());
        assert!(!html.contains("omitted"), "{html}");
        assert_eq!(card.__repr__(), "ParameterCard(parameters=2)");

        let empty = PyParameterCard::new()._repr_html_();
        display_tests::assert_well_formed(&empty);
        assert!(empty.contains("Parameter card (0)") && empty.contains("no parameters"));

        let mut large = PyParameterCard::new();
        for index in 0..53 {
            large.set(format!("p{index:02}"), f64::from(index), 0.0);
        }
        let html = large._repr_html_();
        display_tests::assert_well_formed(&html);
        assert!(html.contains("Parameter card (53)"), "{html}");
        assert_eq!(html.matches("<tr><td").count(), 50);
        assert!(html.contains("p49") && !html.contains("p50"), "{html}");
        assert!(html.contains("3 additional parameters omitted"), "{html}");
    }
}
