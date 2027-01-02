use feynkit_kinematics::symbols as kinematics_symbols;
use feynkit_kinematics::{
    Axis, Boost, ClusteringResult, FourMomentum, Helicity, Jet, JetAlgorithm, JetDefinition,
    Rotation, ThreeMomentum,
};
use std::fmt::Write;

use pyo3::{
    exceptions::PyIndexError,
    prelude::*,
    types::{PyAny, PyList, PyModule},
};

#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::{
    derive::{
        gen_methods_from_python, gen_stub_pyclass, gen_stub_pyclass_enum, gen_stub_pymethods,
    },
    inventory::submit,
};

use crate::error;
use spynso3::expression::TensorExpression;
use symbolica::{
    api::python::{ConvertibleToExpression, PythonExpression},
    atom::Atom,
    symbol,
};

/// Scoped symbolic scalar products and two-to-two Mandelstam kinematics.
///
/// The immutable object uses Spenso's dot products and metric
/// shorthand. Apply it after contracting tensors with Idenso. Momentum inputs
/// are unindexed names, and mass inputs are squared masses.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> P = hep.Kinematics.external_momentum()
/// >>> p1, p2, p3, p4 = [P(i) for i in range(4)]
/// >>> s, t, u = hep.Kinematics.s(), hep.Kinematics.t(), hep.Kinematics.u()
/// >>> kin = hep.Kinematics.mandelstam([p1, p2, p3, p4], [E("0")]*4, [s, t, u])
/// >>> assert kin.scalar_product(p1, p2) == s/2
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Kinematics",
    module = "symbolica.community.hepkit.kinematics",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyKinematics {
    pub(crate) inner: feynkit_kinematics::Kinematics,
}

impl PyKinematics {
    /// Borrow the shared native assumptions when calling another HEPKit backend.
    pub fn as_kinematics(&self) -> &feynkit_kinematics::Kinematics {
        &self.inner
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyKinematics {
    /// Mandelstam invariant ``s=(p1+p2)^2`` for ``p1 + p2 -> p3 + p4``.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> s = hep.Kinematics.s()
    #[staticmethod]
    fn s() -> PythonExpression {
        Atom::var(symbol!("feynkit::s")).into()
    }

    /// Mandelstam invariant ``t=(p1-p3)^2`` for ``p1 + p2 -> p3 + p4``.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> t = hep.Kinematics.t()
    #[staticmethod]
    fn t() -> PythonExpression {
        Atom::var(symbol!("feynkit::t")).into()
    }

    /// Mandelstam invariant ``u=(p1-p4)^2`` for ``p1 + p2 -> p3 + p4``.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> u = hep.Kinematics.u()
    #[staticmethod]
    fn u() -> PythonExpression {
        Atom::var(symbol!("feynkit::u")).into()
    }

    /// External momentum family indexed by physical leg.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> reference = hep.Kinematics.external_momentum()
    #[staticmethod]
    fn external_momentum() -> PythonExpression {
        Atom::var(kinematics_symbols::external_momentum()).into()
    }

    /// Loop momentum family indexed by loop basis position.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> reference = hep.Kinematics.loop_momentum()
    #[staticmethod]
    fn loop_momentum() -> PythonExpression {
        Atom::var(kinematics_symbols::loop_momentum()).into()
    }

    /// Start with no scalar-product assumptions in the chosen dimension.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Kinematics`` class example:
    ///
    /// >>> kin = hep.Kinematics()
    /// >>> dimensional = hep.Kinematics(S("D"))
    ///
    /// Parameters
    /// ----------
    /// dimension : Expression | None
    ///     Integer, symbolic or composite Lorentz dimension, such as
    ///     ``4 - 2*eps``; defaults to four.
    /// momenta : list[Expression] | None
    ///     Momentum names used in linear combinations with scalar coefficients.
    #[new]
    #[pyo3(signature = (dimension=None, *, momenta=None))]
    fn new(
        dimension: Option<&PythonExpression>,
        momenta: Option<Vec<PythonExpression>>,
    ) -> PyResult<Self> {
        let inner = match dimension {
            None => feynkit_kinematics::Kinematics::new(),
            Some(dimension) => feynkit_kinematics::Kinematics::in_dimension(&dimension.expr)
                .map_err(|error| pyo3::exceptions::PyValueError::new_err(error.to_string()))?,
        };
        let inner = inner
            .with_momenta(momenta.unwrap_or_default().into_iter().map(|p| p.expr))
            .map_err(error::kinematics)?;
        Ok(Self { inner })
    }

    /// Lorentz dimension as a Symbolica integer, symbol or composite expression.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Kinematics`` class example:
    ///
    /// >>> assert hep.Kinematics(S("D")).dimension == S("D")
    #[getter]
    fn dimension(&self) -> PythonExpression {
        PythonExpression {
            expr: self.inner.dimension().to_symbolic(),
        }
    }

    /// Set the invariants for ``p1 + p2 -> p3 + p4``.
    ///
    /// The convention is ``s=(p1+p2)^2``, ``t=(p1-p3)^2``, and
    /// ``u=(p1-p4)^2``. These obey ``s+t+u=sum(mass_squared)``; use Symbolica
    /// substitution when you want to eliminate one invariant.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Kinematics`` class example:
    ///
    /// >>> kin = hep.Kinematics.mandelstam([p1, p2, p3, p4], [E("0")]*4, [s, t, u])
    ///
    /// Parameters
    /// ----------
    /// momenta : list[Expression]
    ///     Four unindexed momenta, with the incoming pair first.
    /// mass_squared : list[Expression]
    ///     Four squared masses in the same order.
    /// invariants : list[Expression]
    ///     The three symbols or expressions ``s, t, u``.
    #[staticmethod]
    fn mandelstam(
        momenta: [PythonExpression; 4],
        mass_squared: [PythonExpression; 4],
        invariants: [PythonExpression; 3],
    ) -> PyResult<Self> {
        Ok(Self {
            inner: feynkit_kinematics::Kinematics::mandelstam(
                momenta.each_ref().map(|p| &p.expr),
                mass_squared.map(|m| m.expr),
                invariants.map(|s| s.expr),
            )
            .map_err(error::kinematics)?,
        })
    }

    /// Return a new context with one scalar product set.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Kinematics`` class example:
    ///
    /// >>> p, m = S("p", "m")
    /// >>> kin = hep.Kinematics(momenta=[p]).with_scalar_product(p, p, m**2)
    /// >>> assert kin.scalar_product(p, p) == m**2
    ///
    /// Parameters
    /// ----------
    /// left : Expression
    ///     First unindexed momentum.
    /// right : Expression
    ///     Second unindexed momentum.
    /// value : Expression
    ///     Assumed scalar product.
    fn with_scalar_product(
        &self,
        left: &PythonExpression,
        right: &PythonExpression,
        value: &PythonExpression,
    ) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .with_scalar_product(&left.expr, &right.expr, value.expr.clone())
                .map_err(error::kinematics)?,
        })
    }

    /// Expand a bilinear scalar product and apply known assumptions.
    ///
    /// For linear combinations, declare the momentum names in the constructor
    /// or by setting scalar products. Other symbols are scalar coefficients.
    /// Nonlinear momentum expressions raise ``KinematicsError``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Kinematics`` class example:
    ///
    /// >>> assert kin.scalar_product(p1, p2) == s/2
    /// >>> assert kin.scalar_product(p1 + p2, p1 + p2) == s
    ///
    /// Parameters
    /// ----------
    /// left : Expression
    ///     First unindexed momentum or linear combination.
    /// right : Expression
    ///     Second unindexed momentum or linear combination.
    fn scalar_product(
        &self,
        left: &PythonExpression,
        right: &PythonExpression,
    ) -> PyResult<PythonExpression> {
        Ok(PythonExpression {
            expr: self
                .inner
                .scalar_product(&left.expr, &right.expr)
                .map_err(error::kinematics)?,
        })
    }

    /// Return the initial-state denominator for a cross section or decay rate.
    ///
    /// Two momenta give ``4*sqrt((p1.p2)**2-p1**2*p2**2)``. One momentum
    /// gives ``2*sqrt(p**2)`` for a decay in its rest frame. Divide the squared
    /// matrix element times phase space by this value. Inputs must be physical,
    /// future-directed on-shell momenta. Symbolica retains square-root branches;
    /// declare positive invariants with ``S("s", is_positive=True)`` when known.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Kinematics`` class example:
    ///
    /// >>> p1, p2, s = S("p1", "p2", "s")
    /// >>> kin = hep.Kinematics(momenta=[p1, p2])
    /// >>> kin = kin.with_scalar_product(p1, p1, E("0")).with_scalar_product(p2, p2, E("0"))
    /// >>> kin = kin.with_scalar_product(p1, p2, s/2)
    /// >>> flux = kin.flux(p1, p2)
    ///
    /// Parameters
    /// ----------
    /// first : Expression
    ///     Incoming unindexed momentum or declared linear combination.
    /// second : Expression | None
    ///     Other incoming momentum; None selects a rest-frame decay.
    #[pyo3(signature = (first, second=None))]
    fn flux(
        &self,
        first: &PythonExpression,
        second: Option<&PythonExpression>,
    ) -> PyResult<PythonExpression> {
        Ok(PythonExpression {
            expr: self
                .inner
                .flux(&first.expr, second.map(|p| &p.expr))
                .map_err(error::kinematics)?,
        })
    }

    /// Return four-dimensional two-body phase space per unit solid angle.
    ///
    /// This is ``dPhi_2/dOmega`` in the final pair's rest frame, with
    /// ``(2*pi)**4*delta**4(P-p1-p2)`` and ``d**3p/((2*pi)**3*2E)`` for each
    /// final particle. Use physical on-shell momenta above threshold. Flux,
    /// spin/color averages and identical-particle factors are separate. For an
    /// angle-independent amplitude, integrating this measure gives ``4*pi``
    /// times the returned expression. Non-four-dimensional contexts are rejected.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Kinematics`` class example:
    ///
    /// >>> p1, p2, p3, p4, s, t, u = S("p1", "p2", "p3", "p4", "s", "t", "u")
    /// >>> kin = hep.Kinematics.mandelstam([p1, p2, p3, p4], [E("0")]*4, [s, t, u])
    /// >>> density = kin.two_body_phase_space(p3, p4)
    ///
    /// Parameters
    /// ----------
    /// first : Expression
    ///     First outgoing unindexed momentum or declared linear combination.
    /// second : Expression
    ///     Second outgoing unindexed momentum or declared linear combination.
    fn two_body_phase_space(
        &self,
        first: &PythonExpression,
        second: &PythonExpression,
    ) -> PyResult<PythonExpression> {
        Ok(PythonExpression {
            expr: self
                .inner
                .two_body_phase_space(&first.expr, &second.expr)
                .map_err(error::kinematics)?,
        })
    }

    /// Return four-dimensional three-body phase space per two Dalitz invariants.
    ///
    /// This is ``dPhi_3/(ds12*ds23) = 1/(128*pi**3*P**2)``, where
    /// ``P=first+second+third`` and ``sij=(pi+pj)**2``. The overall spatial
    /// orientation is integrated. Use an orientation-independent or
    /// orientation-averaged squared amplitude and physical on-shell momenta.
    /// The measure includes ``(2*pi)**4*delta**4`` and one
    /// ``d**3p/((2*pi)**3*2E)`` for each final particle.
    ///
    /// Masses constrain the allowed Dalitz region; its boundaries are not
    /// imposed here. Flux, spin/color averages and identical-particle factors
    /// remain separate. Non-four-dimensional contexts are rejected.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Kinematics`` class example:
    ///
    /// >>> k1, k2, k3 = S("k1", "k2", "k3")
    /// >>> kin = hep.Kinematics(momenta=[k1, k2, k3])
    /// >>> density = kin.three_body_phase_space(k1, k2, k3)
    ///
    /// Parameters
    /// ----------
    /// first : Expression
    ///     On-shell momentum of the first final-state particle. It enters the Dalitz
    ///     invariants ``s12=(first+second)**2`` and, through ``P=first+second+third``,
    ///     the total invariant mass squared ``P**2`` evaluated in this kinematic context.
    /// second : Expression
    ///     On-shell momentum of the second final-state particle, shared by both Dalitz
    ///     invariants ``s12=(first+second)**2`` and ``s23=(second+third)**2``.
    /// third : Expression
    ///     On-shell momentum of the third final-state particle. It enters the Dalitz
    ///     invariant ``s23=(second+third)**2`` and the total momentum ``P``.
    fn three_body_phase_space(
        &self,
        first: &PythonExpression,
        second: &PythonExpression,
        third: &PythonExpression,
    ) -> PyResult<PythonExpression> {
        Ok(PythonExpression {
            expr: self
                .inner
                .three_body_phase_space(&first.expr, &second.expr, &third.expr)
                .map_err(error::kinematics)?,
        })
    }

    /// Substitute scalar products without mutating global assumptions.
    ///
    /// Accepts a scalar Expression or a tensor expression. Tensor results retain
    /// the ordered open slots, including when the result is zero.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Kinematics`` class example:
    ///
    /// >>> p1, p2, p3, p4, s, t, u = S("p1", "p2", "p3", "p4", "s", "t", "u")
    /// >>> free = hep.Kinematics(momenta=[p1, p2, p3, p4])
    /// >>> kin = hep.Kinematics.mandelstam([p1, p2, p3, p4], [E("0")]*4, [s, t, u])
    /// >>> contracted_expression = free.scalar_product(p1, p2)
    /// >>> assert kin.apply(contracted_expression) == s/2
    ///
    /// Parameters
    /// ----------
    /// expression : Expression
    ///     Expression with compact scalar products.
    #[gen_stub(skip)]
    fn apply(&self, py: Python<'_>, expression: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        if let Ok(tensor) = expression.extract::<PyRef<'_, TensorExpression>>() {
            let result = self.inner.apply(tensor.structured().expression());
            return TensorExpression::preserving_interface(&tensor, py, result).map(Py::into_any);
        }
        let atom = expression
            .extract::<ConvertibleToExpression>()?
            .to_expression()
            .expr;
        let result = self.inner.apply(&atom);
        Py::new(py, PythonExpression { expr: result }).map(Py::into_any)
    }
}

#[cfg(feature = "python-stubs")]
submit! {
    gen_methods_from_python! {
        r#"
        import typing

        class PyKinematics:
            @typing.overload
            def apply(
                self,
                expression: pyo3_stub_gen.RustType["TensorExpression"],
            ) -> pyo3_stub_gen.RustType["TensorExpression"]:
                """
                Substitute scalar products without mutating global assumptions.

                Accepts a scalar Expression or a tensor expression. Tensor results retain
                the ordered open slots, including when the result is zero.

                Examples
                --------
                Using the setup in the ``Kinematics`` class example:

                >>> p1, p2, p3, p4, s, t, u = S("p1", "p2", "p3", "p4", "s", "t", "u")
                >>> free = hep.Kinematics(momenta=[p1, p2, p3, p4])
                >>> kin = hep.Kinematics.mandelstam([p1, p2, p3, p4], [E("0")]*4, [s, t, u])
                >>> contracted_expression = free.scalar_product(p1, p2)
                >>> assert kin.apply(contracted_expression) == s/2

                Parameters
                ----------
                expression : Expression
                    Expression with compact scalar products.
                """

            @typing.overload
            def apply(
                self,
                expression: pyo3_stub_gen.RustType["ConvertibleToExpression"],
            ) -> pyo3_stub_gen.RustType["PythonExpression"]:
                """
                Substitute scalar products without mutating global assumptions.

                Accepts a scalar Expression or a tensor expression. Tensor results retain
                the ordered open slots, including when the result is zero.

                Examples
                --------
                Using the setup in the ``Kinematics`` class example:

                >>> p1, p2, p3, p4, s, t, u = S("p1", "p2", "p3", "p4", "s", "t", "u")
                >>> free = hep.Kinematics(momenta=[p1, p2, p3, p4])
                >>> kin = hep.Kinematics.mandelstam([p1, p2, p3, p4], [E("0")]*4, [s, t, u])
                >>> contracted_expression = free.scalar_product(p1, p2)
                >>> assert kin.apply(contracted_expression) == s/2

                Parameters
                ----------
                expression : Expression
                    Expression with compact scalar products.
                """
        "#
    }
}

/// A spin projection along a particle's direction of motion.
///
/// HEP represents the physical minus, longitudinal, and plus helicity
/// states by the integers -1, 0, and 1.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> incoming_fermion_helicity = hep.kinematics.Helicity(-1)
/// >>> incoming_fermion_helicity == hep.kinematics.Helicity.MINUS
/// True
///
/// Parameters
/// ----------
/// value : int
///     Helicity value; must be -1, 0, or 1.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Helicity",
    module = "symbolica.community.hepkit.kinematics",
    frozen,
    from_py_object
)]
#[derive(Clone, Copy)]
pub struct PyHelicity {
    inner: Helicity,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyHelicity {
    /// Construct a physical helicity from -1, 0, or 1.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Helicity`` class example:
    ///
    /// >>> helicity = hep.kinematics.Helicity(-1)
    ///
    /// Parameters
    /// ----------
    /// value : int
    ///     Integer helicity value.
    #[new]
    fn new(value: i8) -> PyResult<Self> {
        Helicity::try_from(value)
            .map(|inner| Self { inner })
            .map_err(error::kinematics)
    }

    /// Parse a named, signed, or integer helicity value.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Helicity`` class example:
    ///
    /// >>> hep.kinematics.Helicity.parse("+") == hep.kinematics.Helicity.PLUS
    /// True
    ///
    /// Parameters
    /// ----------
    /// value : str
    ///     Helicity spelling such as ``"-"``, ``"0"``, or ``"+"``.
    #[staticmethod]
    fn parse(value: &str) -> PyResult<Self> {
        value
            .parse()
            .map(|inner| Self { inner })
            .map_err(error::kinematics)
    }

    /// Return the negative-helicity singleton.
    ///
    /// Examples
    /// --------
    /// >>> int(Helicity.MINUS)
    /// -1
    ///
    #[classattr]
    #[pyo3(name = "MINUS")]
    fn minus() -> PyHelicity {
        Self {
            inner: Helicity::MINUS,
        }
    }

    /// Return the zero-helicity singleton.
    ///
    /// Examples
    /// --------
    /// >>> int(Helicity.ZERO)
    /// 0
    ///
    #[classattr]
    #[pyo3(name = "ZERO")]
    fn zero() -> PyHelicity {
        Self {
            inner: Helicity::ZERO,
        }
    }

    /// Return the positive-helicity singleton.
    ///
    /// Examples
    /// --------
    /// >>> int(Helicity.PLUS)
    /// 1
    ///
    #[classattr]
    #[pyo3(name = "PLUS")]
    fn plus() -> PyHelicity {
        Self {
            inner: Helicity::PLUS,
        }
    }

    /// Return the helicity as -1, 0, or 1.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Helicity`` class example:
    ///
    /// >>> hep.kinematics.Helicity.PLUS.value
    /// 1
    #[getter]
    fn value(&self) -> i8 {
        self.inner.integer()
    }

    /// Convert this helicity to its integer value.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Helicity`` class example:
    ///
    /// >>> int(hep.kinematics.Helicity.MINUS)
    /// -1
    fn __int__(&self) -> i8 {
        self.inner.integer()
    }

    /// Compare with another helicity value.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Helicity`` class example:
    ///
    /// >>> hep.kinematics.Helicity(0) == hep.kinematics.Helicity.ZERO
    /// True
    ///
    /// Parameters
    /// ----------
    /// other : object
    ///     Object to compare with this helicity value.
    fn __eq__(&self, other: &Bound<'_, PyAny>) -> bool {
        other
            .cast::<Self>()
            .is_ok_and(|other| self.inner == other.get().inner)
    }

    /// Return an evaluable-style representation of this helicity.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Helicity`` class example:
    ///
    /// >>> print(f"selected external helicity: {hep.kinematics.Helicity.PLUS!r}")
    fn __repr__(&self) -> String {
        format!("Helicity({})", self.inner.integer())
    }
}

/// A Cartesian axis used to specify spatial rotations.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> beam_axis = hep.kinematics.Axis.Z
/// >>> rotation = hep.kinematics.Rotation.quarter_turn(beam_axis)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass_enum)]
#[pyclass(
    name = "Axis",
    module = "symbolica.community.hepkit.kinematics",
    frozen,
    eq,
    eq_int,
    from_py_object
)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PyAxis {
    X,
    Y,
    Z,
}

impl From<PyAxis> for Axis {
    fn from(value: PyAxis) -> Self {
        match value {
            PyAxis::X => Self::X,
            PyAxis::Y => Self::Y,
            PyAxis::Z => Self::Z,
        }
    }
}

/// A sequential-recombination algorithm for collider jet clustering.
///
/// The available choices are kT, Cambridge--Aachen, and anti-kT.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> algorithm = hep.kinematics.JetAlgorithm.AntiKt
/// >>> definition = hep.kinematics.JetDefinition(algorithm, radius=0.4)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass_enum)]
#[pyclass(
    name = "JetAlgorithm",
    module = "symbolica.community.hepkit.kinematics",
    frozen,
    eq,
    eq_int,
    from_py_object
)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PyJetAlgorithm {
    Kt,
    CambridgeAachen,
    AntiKt,
}

impl From<PyJetAlgorithm> for JetAlgorithm {
    fn from(value: PyJetAlgorithm) -> Self {
        match value {
            PyJetAlgorithm::Kt => Self::Kt,
            PyJetAlgorithm::CambridgeAachen => Self::CambridgeAachen,
            PyJetAlgorithm::AntiKt => Self::AntiKt,
        }
    }
}

impl From<JetAlgorithm> for PyJetAlgorithm {
    fn from(value: JetAlgorithm) -> Self {
        match value {
            JetAlgorithm::Kt => Self::Kt,
            JetAlgorithm::CambridgeAachen => Self::CambridgeAachen,
            JetAlgorithm::AntiKt => Self::AntiKt,
        }
    }
}

/// A Cartesian spatial momentum ``(px, py, pz)``.
///
/// Three-momenta are used for boost velocities, spatial rotations, and the
/// three-vector part of a relativistic four-momentum.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> momentum = hep.kinematics.ThreeMomentum(3.0, 4.0, 0.0)
/// >>> p = momentum
/// >>> first = hep.kinematics.ThreeMomentum(0.0, 1.0, 0.0)
/// >>> second = hep.kinematics.ThreeMomentum(1.0, 0.0, 0.0)
/// >>> assert momentum.pt == 5.0
///
/// Parameters
/// ----------
/// px : float
///     Momentum component along the x axis.
/// py : float
///     Momentum component along the y axis.
/// pz : float
///     Momentum component along the z axis.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ThreeMomentum",
    module = "symbolica.community.hepkit.kinematics",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyThreeMomentum {
    pub(crate) inner: ThreeMomentum<f64>,
}

impl From<ThreeMomentum<f64>> for PyThreeMomentum {
    fn from(inner: ThreeMomentum<f64>) -> Self {
        Self { inner }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyThreeMomentum {
    /// Construct a Cartesian three-momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> momentum = hep.kinematics.ThreeMomentum(3.0, 4.0, 0.0)
    ///
    /// Parameters
    /// ----------
    /// px : float
    ///     Momentum along the x axis.
    /// py : float
    ///     Momentum along the y axis.
    /// pz : float
    ///     Momentum along the z axis.
    #[new]
    fn new(px: f64, py: f64, pz: f64) -> Self {
        ThreeMomentum::new(px, py, pz).into()
    }

    /// Return the x component.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> assert momentum.px == 3.0
    #[getter]
    fn px(&self) -> f64 {
        self.inner.px
    }
    /// Return the y component.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> assert momentum.py == 4.0
    #[getter]
    fn py(&self) -> f64 {
        self.inner.py
    }
    /// Return the z component.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> assert momentum.pz == 0.0
    #[getter]
    fn pz(&self) -> f64 {
        self.inner.pz
    }
    /// Return the squared Euclidean norm.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> hep.kinematics.ThreeMomentum(3.0, 4.0, 0.0).norm_squared
    /// 25.0
    #[getter]
    fn norm_squared(&self) -> f64 {
        self.inner.norm_squared()
    }
    /// Return the Euclidean norm.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> hep.kinematics.ThreeMomentum(3.0, 4.0, 0.0).norm
    /// 5.0
    #[getter]
    fn norm(&self) -> f64 {
        self.inner.norm()
    }
    /// Return the transverse-momentum magnitude.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> hep.kinematics.ThreeMomentum(3.0, 4.0, 12.0).pt
    /// 5.0
    #[getter]
    fn pt(&self) -> f64 {
        self.inner.pt()
    }
    /// Return the azimuthal angle in radians.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> hep.kinematics.ThreeMomentum(1.0, 0.0, 0.0).phi
    /// 0.0
    #[getter]
    fn phi(&self) -> f64 {
        self.inner.phi()
    }
    /// Return the pseudorapidity derived from the momentum direction.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> abs(hep.kinematics.ThreeMomentum(1.0, 0.0, 0.0).pseudorapidity) < 1e-12
    /// True
    #[getter]
    fn pseudorapidity(&self) -> f64 {
        self.inner.pseudorapidity()
    }
    /// Return the Euclidean dot product with another three-momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> hep.kinematics.ThreeMomentum(1.0, 0.0, 0.0).dot(hep.kinematics.ThreeMomentum(2.0, 0.0, 0.0))
    /// 2.0
    ///
    /// Parameters
    /// ----------
    /// other : ThreeMomentum
    ///     Momentum to contract with this one.
    fn dot(&self, other: &Self) -> f64 {
        self.inner.dot(&other.inner)
    }
    /// Return the vector cross product with another three-momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> hep.kinematics.ThreeMomentum(1.0, 0.0, 0.0).cross(hep.kinematics.ThreeMomentum(0.0, 1.0, 0.0))
    /// ThreeMomentum(0, 0, 1)
    ///
    /// Parameters
    /// ----------
    /// other : ThreeMomentum
    ///     Right-hand operand of the cross product.
    fn cross(&self, other: &Self) -> Self {
        self.inner.cross(&other.inner).into()
    }
    /// Return the wrapped azimuthal separation from another momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> first.delta_phi(second)
    /// 1.5707963267948966
    ///
    /// Parameters
    /// ----------
    /// other : ThreeMomentum
    ///     Momentum whose azimuth is compared.
    fn delta_phi(&self, other: &Self) -> f64 {
        self.inner.delta_phi(&other.inner)
    }
    /// Return the angular distance in pseudorapidity-azimuth space.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> separation = first.delta_r(second)
    /// >>> passes_isolation = separation > 0.4
    ///
    /// Parameters
    /// ----------
    /// other : ThreeMomentum
    ///     Momentum to compare with this one.
    fn delta_r(&self, other: &Self) -> f64 {
        self.inner.delta_r(&other.inner)
    }

    /// Add two spatial momenta component by component.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> total = first + second
    ///
    /// Parameters
    /// ----------
    /// other : ThreeMomentum
    ///     Momentum to add.
    fn __add__(&self, other: &Self) -> Self {
        (self.inner + other.inner).into()
    }

    /// Subtract another spatial momentum component by component.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> incoming = hep.kinematics.ThreeMomentum(3.0, 4.0, 0.0)
    /// >>> outgoing = hep.kinematics.ThreeMomentum(1.0, 0.0, 0.0)
    /// >>> transfer = incoming - outgoing
    /// >>> assert transfer.px == 2.0
    ///
    /// Parameters
    /// ----------
    /// other : ThreeMomentum
    ///     Momentum to subtract.
    fn __sub__(&self, other: &Self) -> Self {
        (self.inner - other.inner).into()
    }

    /// Reverse every spatial momentum component.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> incoming_convention = hep.kinematics.ThreeMomentum(3.0, 4.0, 0.0)
    /// >>> outgoing_convention = -incoming_convention
    /// >>> assert outgoing_convention.px == -3.0
    fn __neg__(&self) -> Self {
        (-self.inner).into()
    }

    /// Scale every spatial momentum component.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> half_momentum = momentum * 0.5
    ///
    /// Parameters
    /// ----------
    /// scalar : float
    ///     Multiplicative scale factor.
    fn __mul__(&self, scalar: f64) -> Self {
        (self.inner * scalar).into()
    }

    /// Scale every spatial momentum component from the left.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> half_momentum = 0.5 * momentum
    ///
    /// Parameters
    /// ----------
    /// scalar : float
    ///     Multiplicative scale factor.
    fn __rmul__(&self, scalar: f64) -> Self {
        (self.inner * scalar).into()
    }

    /// Lift this spatial momentum to an on-shell four-momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> hep.kinematics.ThreeMomentum(3.0, 4.0, 0.0).on_shell().energy
    /// 5.0
    ///
    /// Parameters
    /// ----------
    /// mass : float, optional
    ///     On-shell mass; omitted values describe a massless momentum.
    #[pyo3(signature = (mass=None))]
    fn on_shell(&self, mass: Option<f64>) -> PyFourMomentum {
        self.inner.on_shell(mass.as_ref()).into()
    }

    /// Return a constructor-style representation of the components.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> track_momentum = hep.kinematics.ThreeMomentum(1.0, 2.0, 3.0)
    /// >>> print(f"track momentum: {track_momentum!r}")
    fn __repr__(&self) -> String {
        format!(
            "ThreeMomentum({}, {}, {})",
            self.inner.px, self.inner.py, self.inner.pz
        )
    }

    /// Render the momentum as a mathematical three-vector.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> latex = momentum._repr_latex_()
    fn _repr_latex_(&self) -> String {
        format!(
            r"$\vec{{p}}=\left({},{},{}\right)$",
            self.inner.px, self.inner.py, self.inner.pz
        )
    }

    /// Render the components and derived collider quantities as a notebook table.
    ///
    /// Shows ``p_x``, ``p_y``, ``p_z``, the norm ``|p|``, the transverse
    /// momentum ``p_T``, the pseudorapidity ``η`` and the azimuth ``φ``.
    /// On the beam axis ``η`` diverges and is shown as ``∞`` or ``−∞``;
    /// undefined values, such as ``η`` of the zero momentum, are shown as ``—``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(momentum)
    /// >>> assert "Three-momentum" in momentum._repr_html_()
    fn _repr_html_(&self) -> String {
        quantity_table(
            "feynkit-three-momentum",
            "Three-momentum",
            &[
                ("p<sub>x</sub>", self.inner.px),
                ("p<sub>y</sub>", self.inner.py),
                ("p<sub>z</sub>", self.inner.pz),
                ("|p|", self.inner.norm()),
                ("p<sub>T</sub>", self.inner.pt()),
                ("&eta;", displayed_pseudorapidity(&self.inner)),
                ("&phi;", self.inner.phi()),
            ],
        )
    }

    /// Write the constructor-style form to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ThreeMomentum`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(momentum)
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

/// A relativistic four-momentum in ``(energy, px, py, pz)`` order.
///
/// The class provides collider observables, invariant products, rotations, and
/// boosts while keeping the component convention explicit.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> momentum = hep.FourMomentum(5.0, 3.0, 4.0, 0.0)
/// >>> p = momentum
/// >>> first = hep.FourMomentum(5.0, 0.0, 5.0, 0.0)
/// >>> second = hep.FourMomentum(5.0, 5.0, 0.0, 0.0)
/// >>> assert momentum.mass_squared == 0.0
///
/// Parameters
/// ----------
/// energy : float
///     Energy component.
/// px : float
///     Momentum component along the x axis.
/// py : float
///     Momentum component along the y axis.
/// pz : float
///     Momentum component along the z axis.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "FourMomentum",
    module = "symbolica.community.hepkit.kinematics",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyFourMomentum {
    pub(crate) inner: FourMomentum<f64>,
}

impl From<FourMomentum<f64>> for PyFourMomentum {
    fn from(inner: FourMomentum<f64>) -> Self {
        Self { inner }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyFourMomentum {
    /// Construct a four-momentum from energy and Cartesian spatial components.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> momentum = hep.FourMomentum(5.0, 3.0, 4.0, 0.0)
    ///
    /// Parameters
    /// ----------
    /// energy : float
    ///     Temporal component.
    /// px : float
    ///     Momentum along the x axis.
    /// py : float
    ///     Momentum along the y axis.
    /// pz : float
    ///     Momentum along the z axis.
    #[new]
    fn new(energy: f64, px: f64, py: f64, pz: f64) -> Self {
        FourMomentum::from_args(energy, px, py, pz).into()
    }

    /// Construct a fixed scalar, vector or spinor external state.
    ///
    /// ``kind`` is ``scalar``, ``epsilon``, ``epsilon_bar``, ``u``, ``u_bar``,
    /// ``v`` or ``v_bar``. Scalar helicity is zero; spinors use plus or minus.
    /// A massive vector also admits zero helicity for a longitudinal state.
    /// The inherited longitudinal convention is undefined at rest or zero mass
    /// and raises ``KinematicsError``. All states use four-dimensional external
    /// components and GammaLoop's MadGraph phases; no averaging is included.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> p = hep.FourMomentum(150.0, 0.0, 0.0, 150.0)
    /// >>> eps = p.wavefunction("epsilon", hep.kinematics.Helicity.PLUS)
    /// >>> assert len(eps.components) == 4 and eps.bar().bar() == eps
    ///
    /// Parameters
    /// ----------
    /// kind : str
    ///     Scalar, vector or spinor state kind, including the barred variants above.
    /// helicity : Helicity
    ///     Fixed helicity; zero for scalars, plus/minus for spinors, and also zero
    ///     for a massive longitudinal vector with nonzero spatial momentum.
    fn wavefunction(&self, kind: &str, helicity: &PyHelicity) -> PyResult<crate::PyWavefunction> {
        self.inner
            .wavefunction(kind.parse().map_err(error::kinematics)?, helicity.inner)
            .map(|inner| crate::PyWavefunction { inner })
            .map_err(error::kinematics)
    }

    /// Return the energy component.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> assert momentum.energy == 5.0
    #[getter]
    fn energy(&self) -> f64 {
        self.inner.temporal.value
    }
    /// Return the x component of spatial momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> assert momentum.px == 3.0
    #[getter]
    fn px(&self) -> f64 {
        self.inner.spatial.px
    }
    /// Return the y component of spatial momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> assert momentum.py == 4.0
    #[getter]
    fn py(&self) -> f64 {
        self.inner.spatial.py
    }
    /// Return the z component of spatial momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> assert momentum.pz == 0.0
    #[getter]
    fn pz(&self) -> f64 {
        self.inner.spatial.pz
    }
    /// Return the spatial three-momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> hep.FourMomentum(5.0, 3.0, 4.0, 0.0).spatial.pt
    /// 5.0
    #[getter]
    fn spatial(&self) -> PyThreeMomentum {
        self.inner.spatial.into()
    }
    /// Return ``(energy, px, py, pz)``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> hep.FourMomentum(5.0, 3.0, 4.0, 0.0).components()
    /// (5.0, 3.0, 4.0, 0.0)
    fn components(&self) -> (f64, f64, f64, f64) {
        self.inner.into()
    }
    /// Return the Minkowski dot product with another four-momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> momentum.dot(momentum)
    /// 0.0
    ///
    /// Parameters
    /// ----------
    /// other : FourMomentum
    ///     Momentum to contract with this one.
    fn dot(&self, other: &Self) -> f64 {
        self.inner.dot(&other.inner)
    }
    /// Return the invariant mass squared.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> hep.FourMomentum(5.0, 3.0, 4.0, 0.0).mass_squared
    /// 0.0
    #[getter]
    fn mass_squared(&self) -> f64 {
        self.inner.mass_squared()
    }

    /// Return the decay denominator ``2E`` or the invariant two-particle flux.
    ///
    /// Inputs must be physical, future-directed on-shell momenta. Decay rates
    /// refer to this momentum's frame; the rest-frame result is ``2M``.
    /// No unit conversion, spin/color average or symmetry factor is included.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> p = hep.FourMomentum(5.0, 0.0, 0.0, 5.0)
    /// >>> q = hep.FourMomentum(5.0, 0.0, 0.0, -5.0)
    /// >>> p.flux(q)
    /// 200.0
    ///
    /// Parameters
    /// ----------
    /// other : FourMomentum | None
    ///     Other incoming momentum; None selects a decay in this frame.
    #[pyo3(signature = (other=None))]
    fn flux(&self, other: Option<&PyFourMomentum>) -> f64 {
        self.inner.flux(other.map(|p| &p.inner))
    }

    /// Return the invariant mass.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> hep.FourMomentum(5.0, 0.0, 0.0, 0.0).mass
    /// 5.0
    #[getter]
    fn mass(&self) -> f64 {
        self.inner.mass()
    }
    /// Return the transverse-momentum magnitude.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> hep.FourMomentum(13.0, 3.0, 4.0, 12.0).pt
    /// 5.0
    #[getter]
    fn pt(&self) -> f64 {
        self.inner.pt()
    }
    /// Return the azimuthal angle in radians.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> hep.FourMomentum(1.0, 1.0, 0.0, 0.0).phi
    /// 0.0
    #[getter]
    fn phi(&self) -> f64 {
        self.inner.phi()
    }
    /// Return the pseudorapidity of the spatial momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> abs(hep.FourMomentum(1.0, 1.0, 0.0, 0.0).pseudorapidity) < 1e-12
    /// True
    #[getter]
    fn pseudorapidity(&self) -> f64 {
        self.inner.pseudorapidity()
    }
    /// Return the longitudinal rapidity.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> hep.FourMomentum(1.0, 1.0, 0.0, 0.0).rapidity
    /// 0.0
    #[getter]
    fn rapidity(&self) -> f64 {
        self.inner.rapidity()
    }
    /// Return the wrapped azimuthal separation from another momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> first.delta_phi(second)
    /// 1.5707963267948966
    ///
    /// Parameters
    /// ----------
    /// other : FourMomentum
    ///     Momentum whose azimuth is compared.
    fn delta_phi(&self, other: &Self) -> f64 {
        self.inner.delta_phi(&other.inner)
    }
    /// Return the distance in rapidity-azimuth space.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> separation = first.delta_r(second)
    /// >>> same_jet = separation < 0.4
    ///
    /// Parameters
    /// ----------
    /// other : FourMomentum
    ///     Momentum to compare with this one.
    fn delta_r(&self, other: &Self) -> f64 {
        self.inner.delta_r(&other.inner)
    }
    /// Add two four-momenta component by component.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> (first + second).energy == first.energy + second.energy
    /// True
    ///
    /// Parameters
    /// ----------
    /// other : FourMomentum
    ///     Momentum to add.
    fn __add__(&self, other: &Self) -> Self {
        (self.inner + other.inner).into()
    }
    /// Subtract another four-momentum component by component.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> (first - second).energy == first.energy - second.energy
    /// True
    ///
    /// Parameters
    /// ----------
    /// other : FourMomentum
    ///     Momentum to subtract.
    fn __sub__(&self, other: &Self) -> Self {
        (self.inner - other.inner).into()
    }

    /// Reverse the four-momentum flow convention.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> incoming_convention = hep.FourMomentum(5.0, 3.0, 4.0, 0.0)
    /// >>> outgoing_convention = -incoming_convention
    /// >>> assert outgoing_convention.energy == -5.0
    fn __neg__(&self) -> Self {
        (-self.inner).into()
    }

    /// Scale every four-momentum component.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> half_momentum = momentum * 0.5
    ///
    /// Parameters
    /// ----------
    /// scalar : float
    ///     Multiplicative scale factor.
    fn __mul__(&self, scalar: f64) -> Self {
        (self.inner * scalar).into()
    }

    /// Scale every four-momentum component from the left.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> half_momentum = 0.5 * momentum
    ///
    /// Parameters
    /// ----------
    /// scalar : float
    ///     Multiplicative scale factor.
    fn __rmul__(&self, scalar: f64) -> Self {
        (self.inner * scalar).into()
    }

    /// Return a constructor-style representation of the components.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> muon_momentum = hep.FourMomentum(5.0, 3.0, 4.0, 0.0)
    /// >>> print(f"muon four-momentum: {muon_momentum!r}")
    fn __repr__(&self) -> String {
        let (energy, px, py, pz): (f64, f64, f64, f64) = self.inner.into();
        format!("FourMomentum({energy}, {px}, {py}, {pz})")
    }

    /// Render the momentum as a contravariant four-vector.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> latex = momentum._repr_latex_()
    fn _repr_latex_(&self) -> String {
        let (energy, px, py, pz): (f64, f64, f64, f64) = self.inner.into();
        format!(r"$p^\mu=\left({energy},{px},{py},{pz}\right)$")
    }

    /// Render the components and derived kinematic invariants as a notebook table.
    ///
    /// Shows ``(E, p_x, p_y, p_z)``, the invariant mass squared ``m²``, the
    /// mass ``m`` (``—`` for spacelike momenta), the transverse momentum
    /// ``p_T``, the rapidity ``y`` and the azimuth ``φ``. The rapidity is
    /// defined only for ``E > |p_z|``; it diverges to ``∞`` or ``−∞`` for a
    /// lightlike momentum along the beam axis. Undefined values are shown
    /// as ``—``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(momentum)
    /// >>> assert "Four-momentum" in momentum._repr_html_()
    fn _repr_html_(&self) -> String {
        let (energy, px, py, pz): (f64, f64, f64, f64) = self.inner.into();
        let mass_squared = self.inner.mass_squared();
        // A spacelike momentum has no real invariant mass.
        let mass = if mass_squared >= 0.0 {
            self.inner.mass()
        } else {
            f64::NAN
        };
        quantity_table(
            "feynkit-four-momentum",
            "Four-momentum",
            &[
                ("E", energy),
                ("p<sub>x</sub>", px),
                ("p<sub>y</sub>", py),
                ("p<sub>z</sub>", pz),
                ("m<sup>2</sup>", mass_squared),
                ("m", mass),
                ("p<sub>T</sub>", self.inner.pt()),
                ("y", displayed_rapidity(&self.inner)),
                ("&phi;", self.inner.phi()),
            ],
        )
    }

    /// Write the constructor-style form to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FourMomentum`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(momentum)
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

/// A spatial rotation acting on three- and four-momenta.
///
/// Rotations may be built from Euler angles, an identity transformation, or a
/// quarter turn around a Cartesian axis.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> rotation = hep.kinematics.Rotation.quarter_turn(hep.kinematics.Axis.Z)
/// >>> rotated = rotation.apply_three(hep.kinematics.ThreeMomentum(1.0, 0.0, 0.0))
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Rotation",
    module = "symbolica.community.hepkit.kinematics",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyRotation {
    inner: Rotation<f64>,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyRotation {
    /// Construct the identity rotation.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Rotation`` class example:
    ///
    /// >>> rotation = hep.kinematics.Rotation.identity()
    #[staticmethod]
    fn identity() -> Self {
        Self {
            inner: Rotation::Identity,
        }
    }

    /// Construct a rotation from three Euler angles in radians.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Rotation`` class example:
    ///
    /// >>> rotation = hep.kinematics.Rotation.euler(0.1, 0.2, 0.3)
    ///
    /// Parameters
    /// ----------
    /// alpha : float
    ///     First Euler angle.
    /// beta : float
    ///     Second Euler angle.
    /// gamma : float
    ///     Third Euler angle.
    #[staticmethod]
    fn euler(alpha: f64, beta: f64, gamma: f64) -> Self {
        Self {
            inner: Rotation::euler(alpha, beta, gamma),
        }
    }

    /// Construct a positive quarter turn around a Cartesian axis.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Rotation`` class example:
    ///
    /// >>> rotation = hep.kinematics.Rotation.quarter_turn(hep.kinematics.Axis.Z)
    ///
    /// Parameters
    /// ----------
    /// axis : Axis
    ///     Axis about which to rotate by pi/2.
    #[staticmethod]
    fn quarter_turn(axis: PyAxis) -> Self {
        Self {
            inner: Rotation::quarter_turn(axis.into()),
        }
    }

    /// Apply this rotation to a three-momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Rotation`` class example:
    ///
    /// >>> momentum = hep.kinematics.ThreeMomentum(1.0, 0.0, 0.0)
    /// >>> rotated = rotation.apply_three(momentum)
    ///
    /// Parameters
    /// ----------
    /// momentum : ThreeMomentum
    ///     Spatial momentum to rotate.
    fn apply_three(&self, momentum: &PyThreeMomentum) -> PyThreeMomentum {
        self.inner.rotate_three(&momentum.inner).into()
    }

    /// Apply this spatial rotation to a four-momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Rotation`` class example:
    ///
    /// >>> momentum = hep.FourMomentum(2.0, 1.0, 0.0, 0.0)
    /// >>> rotated = rotation.apply_four(momentum)
    ///
    /// Parameters
    /// ----------
    /// momentum : FourMomentum
    ///     Four-momentum whose spatial components are rotated.
    fn apply_four(&self, momentum: &PyFourMomentum) -> PyFourMomentum {
        self.inner.rotate_four(&momentum.inner).into()
    }

    /// Apply the inverse rotation to a three-momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Rotation`` class example:
    ///
    /// >>> momentum = hep.kinematics.ThreeMomentum(1.0, 0.0, 0.0)
    /// >>> original = rotation.apply_inverse_three(rotation.apply_three(momentum))
    ///
    /// Parameters
    /// ----------
    /// momentum : ThreeMomentum
    ///     Spatial momentum to inverse-rotate.
    fn apply_inverse_three(&self, momentum: &PyThreeMomentum) -> PyThreeMomentum {
        self.inner.inverse_rotate_three(&momentum.inner).into()
    }

    /// Apply the inverse spatial rotation to a four-momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Rotation`` class example:
    ///
    /// >>> momentum = hep.FourMomentum(2.0, 1.0, 0.0, 0.0)
    /// >>> original = rotation.apply_inverse_four(rotation.apply_four(momentum))
    ///
    /// Parameters
    /// ----------
    /// momentum : FourMomentum
    ///     Four-momentum whose spatial components are inverse-rotated.
    fn apply_inverse_four(&self, momentum: &PyFourMomentum) -> PyFourMomentum {
        self.inner.inverse_rotate_four(&momentum.inner).into()
    }
}

/// A proper Lorentz boost specified by a three-velocity ``beta``.
///
/// Use boosts to move four-momenta between the laboratory frame and a useful
/// rest frame, with units chosen so that the speed of light is one.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> momentum = hep.FourMomentum(10.0, 0.0, 0.0, 0.0)
/// >>> boost = hep.kinematics.Boost(hep.kinematics.ThreeMomentum(0.0, 0.0, 0.5))
/// >>> boosted = boost.apply(momentum)
/// >>> assert abs(boosted.mass_squared - momentum.mass_squared) < 1e-10
///
/// Parameters
/// ----------
/// beta : ThreeMomentum
///     Dimensionless boost velocity, whose magnitude must be smaller than one.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Boost",
    module = "symbolica.community.hepkit.kinematics",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyBoost {
    inner: Boost<f64>,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyBoost {
    /// Construct a Lorentz boost from a dimensionless three-velocity.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Boost`` class example:
    ///
    /// >>> boost = hep.kinematics.Boost(hep.kinematics.ThreeMomentum(0.0, 0.0, 0.5))
    ///
    /// Parameters
    /// ----------
    /// beta : ThreeMomentum
    ///     Boost velocity in units where the speed of light is one.
    #[new]
    fn new(beta: &PyThreeMomentum) -> PyResult<Self> {
        Boost::new(beta.inner)
            .map(|inner| Self { inner })
            .map_err(error::kinematics)
    }

    /// Construct the boost that takes a massive particle from rest to a momentum.
    ///
    /// ``apply`` leads from the rest frame of the particle to the frame in which it has this
    /// momentum, and ``apply_inverse`` leads back. Momentum and mass determine the boost of a fast
    /// particle accurately, while a velocity close to one does not. Take the mass from an
    /// independent source: ``FourMomentum.mass`` has lost the same digits. A mass that is not
    /// positive raises ``KinematicsError``.
    ///
    /// Energy and momentum still cancel if ``apply_inverse`` acts on a particle that moves with a
    /// fast frame, or ``apply`` on one emitted backwards. This costs a factor of about ``gamma**2``
    /// in precision: the momentum of a particle in its own rest frame is off by up to ``5e-4`` of
    /// the mass at ``gamma = 1e6``, and by more than the mass at ``1e8``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Boost`` class example:
    ///
    /// >>> fast = hep.kinematics.ThreeMomentum(0.0, 0.0, 1e9)
    /// >>> boost = hep.kinematics.Boost.from_momentum(fast, 1.0)
    /// >>> assert boost.apply(hep.FourMomentum(1.0, 0.0, 0.0, 0.0)).pz == 1e9
    ///
    /// Parameters
    /// ----------
    /// momentum : ThreeMomentum
    ///     Spatial momentum of the particle.
    /// mass : float
    ///     Positive mass of the particle, in the units of the momentum.
    #[staticmethod]
    fn from_momentum(momentum: &PyThreeMomentum, mass: f64) -> PyResult<Self> {
        Boost::from_momentum(&momentum.inner, &mass)
            .map(|inner| Self { inner })
            .map_err(error::kinematics)
    }

    /// Return the dimensionless boost velocity.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Boost`` class example:
    ///
    /// >>> assert boost.beta.pz == 0.5
    #[getter]
    fn beta(&self) -> PyThreeMomentum {
        self.inner.beta().to_owned().into()
    }
    /// Apply this Lorentz boost to a four-momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Boost`` class example:
    ///
    /// >>> boosted = boost.apply(momentum)
    ///
    /// Parameters
    /// ----------
    /// momentum : FourMomentum
    ///     Four-momentum to boost.
    fn apply(&self, momentum: &PyFourMomentum) -> PyFourMomentum {
        self.inner.apply(&momentum.inner).into()
    }
    /// Apply the inverse Lorentz boost to a four-momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Boost`` class example:
    ///
    /// >>> original = boost.apply_inverse(boost.apply(momentum))
    ///
    /// Parameters
    /// ----------
    /// momentum : FourMomentum
    ///     Four-momentum to inverse-boost.
    fn apply_inverse(&self, momentum: &PyFourMomentum) -> PyFourMomentum {
        self.inner.apply_inverse(&momentum.inner).into()
    }
}

/// A reconstructed collider jet and its input-particle constituents.
///
/// Jets are returned by ``JetDefinition.cluster`` and expose the recombined
/// four-momentum together with the indices of their original inputs.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> particles = [hep.FourMomentum(50.0, 30.0, 40.0, 0.0),
/// ...              hep.FourMomentum(25.0, -15.0, -20.0, 0.0)]
/// >>> definition = hep.kinematics.JetDefinition.anti_kt(radius=0.4, minimum_pt=20.0)
/// >>> clustering = definition.cluster(particles)
/// >>> jets = clustering.jets
/// >>> leading_jet = jets[0]
/// >>> assert leading_jet.pt == 50.0
/// >>> inputs = [particles[i] for i in leading_jet.constituent_indices]
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Jet",
    module = "symbolica.community.hepkit.kinematics",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyJet {
    inner: Jet<f64>,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyJet {
    /// Return the recombined four-momentum of this jet.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Jet`` class example:
    ///
    /// >>> assert leading_jet.momentum.pt == leading_jet.pt
    #[getter]
    fn momentum(&self) -> PyFourMomentum {
        self.inner.momentum.into()
    }
    /// Return sorted positions of the input momenta assigned to this jet.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Jet`` class example:
    ///
    /// >>> inputs = [particles[i] for i in leading_jet.constituent_indices]
    #[getter]
    fn constituent_indices(&self) -> Vec<usize> {
        self.inner.constituent_indices().to_vec()
    }
    /// Return the jet transverse momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Jet`` class example:
    ///
    /// >>> assert leading_jet.pt == 50.0
    #[getter]
    fn pt(&self) -> f64 {
        self.inner.pt()
    }
    /// Return the jet rapidity.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Jet`` class example:
    ///
    /// >>> assert leading_jet.rapidity == 0.0
    #[getter]
    fn rapidity(&self) -> f64 {
        self.inner.rapidity()
    }
    /// Return the jet azimuthal angle in radians.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Jet`` class example:
    ///
    /// >>> azimuth = leading_jet.phi
    #[getter]
    fn phi(&self) -> f64 {
        self.inner.phi()
    }

    /// Return a concise jet summary with its kinematics and constituent count.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Jet`` class example:
    ///
    /// >>> summary = repr(leading_jet)
    fn __repr__(&self) -> String {
        format!(
            "Jet(pt={}, rapidity={}, phi={}, constituents={})",
            self.inner.pt(),
            self.inner.rapidity(),
            self.inner.phi(),
            self.inner.constituent_indices().len(),
        )
    }

    /// Render the jet kinematics as a compact notebook table.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Jet`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(leading_jet)
    fn _repr_html_(&self) -> String {
        format!(
            "<table class=\"feynkit-jet\" style=\"border-collapse:collapse\"><thead><tr>\
             <th style=\"padding:.2rem .55rem;text-align:right\">p<sub>T</sub></th>\
             <th style=\"padding:.2rem .55rem;text-align:right\">y</th><th style=\"\
             padding:.2rem .55rem;text-align:right\">&phi;</th><th style=\"padding:.2rem \
             .55rem;text-align:left\">constituents</th></tr></thead><tbody><tr><td style=\"\
             padding:.2rem .55rem;text-align:right\">{:.6}</td><td style=\"padding:.2rem \
             .55rem;text-align:right\">{:.6}</td><td style=\"padding:.2rem .55rem;\
             text-align:right\">{:.6}</td><td style=\"padding:.2rem .55rem\"><code>{:?}\
             </code></td></tr></tbody></table>",
            self.inner.pt(),
            self.inner.rapidity(),
            self.inner.phi(),
            self.inner.constituent_indices(),
        )
    }

    /// Write the concise jet summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Jet`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(leading_jet)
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

/// The selected jets from one clustering operation.
///
/// Jets are ordered by decreasing transverse momentum, and each jet's
/// ``constituent_indices`` map back to positions in the supplied momentum list.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> particles = [hep.FourMomentum(50.0, 30.0, 40.0, 0.0),
/// ...              hep.FourMomentum(25.0, -15.0, -20.0, 0.0)]
/// >>> definition = hep.kinematics.JetDefinition.anti_kt(radius=0.4, minimum_pt=20.0)
/// >>> clustering = definition.cluster(particles)
/// >>> jets = clustering.jets
/// >>> assert len(jets) == 2
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ClusteringResult",
    module = "symbolica.community.hepkit.kinematics",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyClusteringResult {
    inner: ClusteringResult<f64>,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyClusteringResult {
    /// Return inclusive jets ordered by decreasing transverse momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ClusteringResult`` class example:
    ///
    /// >>> jets = clustering.jets
    /// >>> all(left.pt >= right.pt for left, right in zip(jets, jets[1:]))
    /// True
    #[getter]
    fn jets(&self) -> Vec<PyJet> {
        self.inner
            .jets
            .iter()
            .cloned()
            .map(|inner| PyJet { inner })
            .collect()
    }
    /// Return the number of clustered jets.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ClusteringResult`` class example:
    ///
    /// >>> jet_multiplicity = len(clustering)
    fn __len__(&self) -> usize {
        self.inner.len()
    }

    /// Return one jet by decreasing-transverse-momentum index.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ClusteringResult`` class example:
    ///
    /// >>> leading_jet = clustering[0]
    ///
    /// Parameters
    /// ----------
    /// index : int
    ///     Zero-based index; negative indices count from the end.
    fn __getitem__(&self, index: isize) -> PyResult<PyJet> {
        let length = self.inner.jets.len() as isize;
        let index = if index < 0 { length + index } else { index };
        if !(0..length).contains(&index) {
            return Err(PyIndexError::new_err("jet index out of range"));
        }
        Ok(PyJet {
            inner: self.inner.jets[index as usize].clone(),
        })
    }

    /// Iterate over jets from highest to lowest transverse momentum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ClusteringResult`` class example:
    ///
    /// >>> transverse_momenta = [jet.pt for jet in clustering]
    #[gen_stub(override_return_type(
        type_repr = "collections.abc.Iterator[Jet]",
        imports = ("collections.abc")
    ))]
    fn __iter__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyList::new(py, self.jets())?.call_method0("__iter__")
    }

    /// Return a concise summary of the clustered jet collection.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ClusteringResult`` class example:
    ///
    /// >>> print(clustering)
    fn __repr__(&self) -> String {
        format!("ClusteringResult(jets={})", self.inner.len())
    }

    /// Render a bounded table of clustered jet kinematics.
    ///
    /// At most 20 jets are included so notebook display remains responsive for
    /// unusually large clustering results.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ClusteringResult`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(clustering)
    fn _repr_html_(&self) -> String {
        const DISPLAY_LIMIT: usize = 20;
        let rows = self
            .inner
            .jets
            .iter()
            .take(DISPLAY_LIMIT)
            .enumerate()
            .map(|(index, jet)| {
                format!(
                    "<tr><td style=\"padding:.2rem .55rem;text-align:right\">{index}</td>\
                     <td style=\"padding:.2rem .55rem;text-align:right\">{:.6}</td><td \
                     style=\"padding:.2rem .55rem;text-align:right\">{:.6}</td><td style=\"\
                     padding:.2rem .55rem;text-align:right\">{:.6}</td><td style=\"padding:\
                     .2rem .55rem\"><code>{:?}</code></td></tr>",
                    jet.pt(),
                    jet.rapidity(),
                    jet.phi(),
                    jet.constituent_indices(),
                )
            })
            .collect::<String>();
        let omitted = self.inner.len().saturating_sub(DISPLAY_LIMIT);
        let note = if omitted > 0 {
            format!("<div style=\"opacity:.7\">{omitted} additional jets omitted</div>")
        } else {
            String::new()
        };
        format!(
            "<div class=\"feynkit-clustering-result\" style=\"display:inline-block;max-width:\
             100%;overflow-x:auto\"><strong>Clustered jets ({})</strong><table style=\"\
             border-collapse:collapse;margin-top:.3rem\"><thead><tr><th style=\"padding:.2rem \
             .55rem;text-align:right\">#</th><th style=\"padding:.2rem .55rem;text-align:\
             right\">p<sub>T</sub></th><th style=\"padding:.2rem .55rem;text-align:right\">\
             y</th><th style=\"padding:.2rem .55rem;text-align:right\">&phi;</th><th style=\"\
             padding:.2rem .55rem;text-align:left\">constituents</th></tr></thead><tbody>{rows}\
             </tbody></table>{note}</div>",
            self.inner.len(),
        )
    }

    /// Write the concise collection summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ClusteringResult`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(clustering)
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

/// A generalized-kT jet definition for sequential recombination.
///
/// The definition selects the distance measure, jet radius, and transverse-
/// momentum threshold used to reconstruct jets from final-state momenta.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> particles = [hep.FourMomentum(50.0, 30.0, 40.0, 0.0),
/// ...              hep.FourMomentum(25.0, -15.0, -20.0, 0.0)]
/// >>> definition = hep.kinematics.JetDefinition.anti_kt(radius=0.4, minimum_pt=20.0)
/// >>> clustering = definition.cluster(particles)
/// >>> assert definition.radius == 0.4
/// >>> assert len(clustering.jets) == 2
///
/// Parameters
/// ----------
/// algorithm : JetAlgorithm
///     Generalized-kT algorithm to use.
/// radius : float
///     Jet-radius parameter.
/// minimum_pt : float, optional
///     Minimum transverse momentum of returned jets.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "JetDefinition",
    module = "symbolica.community.hepkit.kinematics",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyJetDefinition {
    inner: JetDefinition<f64>,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyJetDefinition {
    /// Construct a generalized-kT jet definition.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``JetDefinition`` class example:
    ///
    /// >>> definition = hep.kinematics.JetDefinition(hep.kinematics.JetAlgorithm.AntiKt, 0.4, 20.0)
    ///
    /// Parameters
    /// ----------
    /// algorithm : JetAlgorithm
    ///     Generalized-kT algorithm.
    /// radius : float
    ///     Jet-radius parameter.
    /// minimum_pt : float, optional
    ///     Minimum transverse momentum for returned jets.
    #[new]
    #[pyo3(signature = (algorithm, radius, minimum_pt=0.0))]
    fn new(algorithm: PyJetAlgorithm, radius: f64, minimum_pt: f64) -> Self {
        Self {
            inner: JetDefinition::new(algorithm.into(), radius).with_minimum_pt(minimum_pt),
        }
    }

    /// Construct a kT jet definition.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``JetDefinition`` class example:
    ///
    /// >>> definition = hep.kinematics.JetDefinition.kt(0.4)
    ///
    /// Parameters
    /// ----------
    /// radius : float
    ///     Jet-radius parameter.
    /// minimum_pt : float, optional
    ///     Minimum transverse momentum for returned jets.
    #[staticmethod]
    #[pyo3(signature = (radius, minimum_pt=0.0))]
    fn kt(radius: f64, minimum_pt: f64) -> Self {
        Self {
            inner: JetDefinition::kt(radius).with_minimum_pt(minimum_pt),
        }
    }

    /// Construct a Cambridge-Aachen jet definition.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``JetDefinition`` class example:
    ///
    /// >>> definition = hep.kinematics.JetDefinition.cambridge_aachen(0.4)
    ///
    /// Parameters
    /// ----------
    /// radius : float
    ///     Jet-radius parameter.
    /// minimum_pt : float, optional
    ///     Minimum transverse momentum for returned jets.
    #[staticmethod]
    #[pyo3(signature = (radius, minimum_pt=0.0))]
    fn cambridge_aachen(radius: f64, minimum_pt: f64) -> Self {
        Self {
            inner: JetDefinition::cambridge_aachen(radius).with_minimum_pt(minimum_pt),
        }
    }

    /// Construct an anti-kT jet definition.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``JetDefinition`` class example:
    ///
    /// >>> definition = hep.kinematics.JetDefinition.anti_kt(0.4, minimum_pt=20.0)
    ///
    /// Parameters
    /// ----------
    /// radius : float
    ///     Jet-radius parameter.
    /// minimum_pt : float, optional
    ///     Minimum transverse momentum for returned jets.
    #[staticmethod]
    #[pyo3(signature = (radius, minimum_pt=0.0))]
    fn anti_kt(radius: f64, minimum_pt: f64) -> Self {
        Self {
            inner: JetDefinition::anti_kt(radius).with_minimum_pt(minimum_pt),
        }
    }

    /// Return the selected clustering algorithm.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``JetDefinition`` class example:
    ///
    /// >>> assert definition.algorithm == hep.kinematics.JetAlgorithm.AntiKt
    #[getter]
    fn algorithm(&self) -> PyJetAlgorithm {
        self.inner.algorithm().into()
    }
    /// Return the jet-radius parameter.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``JetDefinition`` class example:
    ///
    /// >>> assert definition.radius == 0.4
    #[getter]
    fn radius(&self) -> f64 {
        *self.inner.radius()
    }
    /// Return the minimum transverse momentum for retained jets.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``JetDefinition`` class example:
    ///
    /// >>> assert definition.minimum_pt == 20.0
    #[getter]
    fn minimum_pt(&self) -> f64 {
        *self.inner.minimum_pt()
    }

    /// Cluster four-momenta with this sequential-recombination definition.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``JetDefinition`` class example:
    ///
    /// >>> result = definition.cluster(particles)
    /// >>> assert len(result.jets) == 2
    ///
    /// Parameters
    /// ----------
    /// momenta : sequence of FourMomentum
    ///     Input four-momenta to cluster.
    fn cluster(
        &self,
        py: Python<'_>,
        momenta: Vec<PyFourMomentum>,
    ) -> PyResult<PyClusteringResult> {
        let definition = self.inner.clone();
        let momenta = momenta
            .into_iter()
            .map(|momentum| momentum.inner)
            .collect::<Vec<_>>();
        py.detach(move || definition.cluster(&momenta))
            .map(|inner| PyClusteringResult { inner })
            .map_err(error::kinematics)
    }
}

/// Pseudorapidity for notebook tables, with the beam-axis limits made explicit.
///
/// The kinematics crate returns a large finite sentinel on the beam axis for
/// clustering; a table shows the divergence as `±∞` instead, and `NaN` for the
/// direction-less zero momentum or non-finite components.
fn displayed_pseudorapidity(momentum: &ThreeMomentum<f64>) -> f64 {
    let (px, py, pz) = (momentum.px, momentum.py, momentum.pz);
    if !px.is_finite() || !py.is_finite() || !pz.is_finite() {
        return f64::NAN;
    }
    let pt = px.hypot(py);
    if pt > 0.0 {
        (pz / pt).asinh()
    } else if pz != 0.0 {
        f64::INFINITY.copysign(pz)
    } else {
        f64::NAN
    }
}

/// Rapidity `y = 1/2 ln((E + p_z) / (E - p_z))` for notebook tables.
///
/// It is finite only for `E > |p_z|` with finite components and diverges to
/// `±∞` for a lightlike momentum along the beam axis; other momenta give `NaN`.
/// Halving `E` and `|p_z|` before summing is exact for normal binary64 values
/// and avoids overflow for large inputs and cancellation from squaring.
fn displayed_rapidity(momentum: &FourMomentum<f64>) -> f64 {
    let energy = momentum.temporal.value;
    let (px, py, pz) = (
        momentum.spatial.px,
        momentum.spatial.py,
        momentum.spatial.pz,
    );
    if !energy.is_finite() || !px.is_finite() || !py.is_finite() || !pz.is_finite() {
        return f64::NAN;
    }
    let abs_pz = pz.abs();
    if energy > abs_pz {
        let half_e = energy * 0.5;
        let half_pz = abs_pz * 0.5;
        (0.5 * ((half_e + half_pz) / (half_e - half_pz)).ln()).copysign(pz)
    } else if energy > 0.0 && energy == abs_pz && px.hypot(py) == 0.0 {
        f64::INFINITY.copysign(pz)
    } else {
        f64::NAN
    }
}

/// Format a floating-point quantity compactly for notebook tables.
///
/// Magnitudes in `[1e-4, 1e6)` use up to six decimals; others use scientific
/// notation. Infinities become `∞` or `−∞`, and `NaN` becomes an em dash.
fn format_quantity(value: f64) -> String {
    if value.is_nan() {
        return "\u{2014}".to_owned();
    }
    if value.is_infinite() {
        let infinity = if value > 0.0 {
            "\u{221e}"
        } else {
            "\u{2212}\u{221e}"
        };
        return infinity.to_owned();
    }
    if value == 0.0 {
        return "0".to_owned();
    }
    if (1e-4..1e6).contains(&value.abs()) {
        let fixed = format!("{value:.6}");
        fixed.trim_end_matches('0').trim_end_matches('.').to_owned()
    } else {
        let scientific = format!("{value:.6e}");
        let (mantissa, exponent) = scientific
            .split_once('e')
            .expect("scientific formatting always contains an exponent");
        let mantissa = mantissa.trim_end_matches('0').trim_end_matches('.');
        format!("{mantissa}e{exponent}")
    }
}

/// A one-row, theme-neutral table of labelled quantities in the style of the
/// jet displays. Labels are trusted static HTML.
fn quantity_table(class: &str, title: &str, quantities: &[(&str, f64)]) -> String {
    let mut header = String::new();
    let mut values = String::new();
    for (label, value) in quantities {
        write!(
            header,
            "<th style=\"padding:.2rem .55rem;text-align:right\">{label}</th>"
        )
        .expect("formatting into a String cannot fail");
        write!(
            values,
            "<td style=\"padding:.2rem .55rem;text-align:right;white-space:nowrap\">{}</td>",
            format_quantity(*value)
        )
        .expect("formatting into a String cannot fail");
    }
    format!(
        "<div class=\"{class}\" style=\"display:inline-block;max-width:100%;overflow-x:auto\">\
         <strong>{title}</strong><table style=\"border-collapse:collapse;margin-top:.3rem\">\
         <thead><tr>{header}</tr></thead><tbody><tr>{values}</tr></tbody></table></div>"
    )
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyKinematics>()?;
    module.add_class::<PyHelicity>()?;
    module.add_class::<PyAxis>()?;
    module.add_class::<PyJetAlgorithm>()?;
    module.add_class::<PyThreeMomentum>()?;
    module.add_class::<PyFourMomentum>()?;
    module.add_class::<crate::PyWavefunction>()?;
    module.add_class::<PyRotation>()?;
    module.add_class::<PyBoost>()?;
    module.add_class::<PyJet>()?;
    module.add_class::<PyClusteringResult>()?;
    module.add_class::<PyJetDefinition>()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::display::tests as display_tests;

    fn cell(value: &str) -> String {
        format!(">{value}</td>")
    }

    #[test]
    fn quantities_are_formatted_compactly() {
        assert_eq!(format_quantity(5.0), "5");
        assert_eq!(format_quantity(-2.5), "-2.5");
        assert_eq!(format_quantity(0.1 + 0.2), "0.3");
        assert_eq!(format_quantity(-0.0), "0");
        assert_eq!(format_quantity(1e-12), "1e-12");
        assert_eq!(format_quantity(1_234_567.0), "1.234567e6");
        assert_eq!(format_quantity(f64::NAN), "\u{2014}");
        assert_eq!(format_quantity(f64::INFINITY), "\u{221e}");
        assert_eq!(format_quantity(f64::NEG_INFINITY), "\u{2212}\u{221e}");
    }

    #[test]
    fn four_momentum_html_shows_components_and_invariants() {
        let html = PyFourMomentum::new(5.0, 3.0, 4.0, 0.0)._repr_html_();
        display_tests::assert_well_formed(&html);
        display_tests::assert_theme_neutral(&html);
        assert!(html.contains("<strong>Four-momentum</strong>"));
        assert!(html.contains("border-collapse:collapse"));
        for label in [
            "E",
            "p<sub>x</sub>",
            "m<sup>2</sup>",
            "p<sub>T</sub>",
            "y",
            "&phi;",
        ] {
            assert!(html.contains(&format!(">{label}</th>")), "{label}: {html}");
        }
        for value in ["5", "3", "4", "0", "0.927295"] {
            assert!(html.contains(&cell(value)), "{value}: {html}");
        }
    }

    /// The value shown in the labelled column of a `quantity_table`.
    fn column_value<'a>(html: &'a str, label: &str) -> &'a str {
        let (header, body) = html
            .split_once("</thead>")
            .expect("quantity tables have a header");
        let column = header
            .split("</th>")
            .position(|cell| cell.ends_with(&format!(">{label}")))
            .unwrap_or_else(|| panic!("missing column {label}: {html}"));
        let value = body
            .split("</td>")
            .nth(column)
            .unwrap_or_else(|| panic!("missing value of {label}: {html}"));
        &value[value.rfind('>').expect("value cells are tags") + 1..]
    }

    #[test]
    fn spacelike_four_momentum_has_no_real_mass() {
        let momentum = PyFourMomentum::new(1.0, 3.0, 0.0, 0.0);
        assert!(momentum.mass_squared() < 0.0);
        let html = momentum._repr_html_();
        assert_eq!(column_value(&html, "m<sup>2</sup>"), "-8");
        assert_eq!(column_value(&html, "m"), "\u{2014}");
        // `E > |p_z|`: the unclamped rapidity is `atanh(0 / 1) = 0`.
        assert_eq!(column_value(&html, "y"), "0");
        assert!(!html.contains("NaN"), "{html}");

        let html = PyFourMomentum::new(1.0, 0.0, 0.0, 3.0)._repr_html_();
        assert_eq!(column_value(&html, "y"), "\u{2014}");
    }

    #[test]
    fn four_momentum_rapidity_matches_its_definition() {
        let html = PyFourMomentum::new(5.0, 0.0, 3.0, 4.0)._repr_html_();
        assert_eq!(column_value(&html, "y"), "1.098612");
        let html = PyFourMomentum::new(2.0, 1.0, 0.0, -1.0)._repr_html_();
        assert_eq!(column_value(&html, "y"), "-0.549306");
        // A massive momentum along the beam axis keeps a finite rapidity.
        let html = PyFourMomentum::new(5.0, 0.0, 0.0, 3.0)._repr_html_();
        assert_eq!(column_value(&html, "y"), "0.693147");
        // Near the light cone and for large finite inputs, avoid square-difference
        // cancellation and intermediate overflow.
        let html = PyFourMomentum::new(5.0, 0.0, 0.0, 4.999_999_999_999_999)._repr_html_();
        assert_eq!(column_value(&html, "y"), "18.479972");
        let html = PyFourMomentum::new(1e300, 0.0, 0.0, 0.6e300)._repr_html_();
        assert_eq!(column_value(&html, "y"), "0.693147");
    }

    #[test]
    fn beam_axis_four_momentum_rapidity_diverges() {
        let html = PyFourMomentum::new(5.0, 0.0, 0.0, 5.0)._repr_html_();
        assert_eq!(column_value(&html, "y"), "\u{221e}");
        let html = PyFourMomentum::new(5.0, 0.0, 0.0, -5.0)._repr_html_();
        assert_eq!(column_value(&html, "y"), "\u{2212}\u{221e}");
    }

    #[test]
    fn zero_four_momentum_has_no_rapidity() {
        let html = PyFourMomentum::new(0.0, 0.0, 0.0, 0.0)._repr_html_();
        assert_eq!(column_value(&html, "m"), "0");
        assert_eq!(column_value(&html, "y"), "\u{2014}");
    }

    #[test]
    fn beam_axis_three_momentum_pseudorapidity_diverges() {
        let html = PyThreeMomentum::new(0.0, 0.0, 5.0)._repr_html_();
        assert_eq!(column_value(&html, "&eta;"), "\u{221e}");
        let html = PyThreeMomentum::new(0.0, 0.0, -5.0)._repr_html_();
        assert_eq!(column_value(&html, "&eta;"), "\u{2212}\u{221e}");
        let html = PyThreeMomentum::new(0.0, 0.0, 0.0)._repr_html_();
        assert_eq!(column_value(&html, "&eta;"), "\u{2014}");
        let html = PyThreeMomentum::new(3.0, 0.0, 4.0)._repr_html_();
        assert_eq!(column_value(&html, "&eta;"), "1.098612");
        // NaN components stay undefined, and tiny transverse components do not underflow to ∞.
        let html = PyThreeMomentum::new(f64::NAN, 0.0, 5.0)._repr_html_();
        assert_eq!(column_value(&html, "&eta;"), "\u{2014}");
        let html = PyThreeMomentum::new(0.0, 0.0, f64::NAN)._repr_html_();
        assert_eq!(column_value(&html, "&eta;"), "\u{2014}");
        let html = PyThreeMomentum::new(1e-200, 0.0, 1e-200)._repr_html_();
        assert_eq!(column_value(&html, "&eta;"), "0.881374");
    }

    #[test]
    fn three_momentum_html_shows_components_and_direction() {
        let html = PyThreeMomentum::new(3.0, 4.0, 0.0)._repr_html_();
        display_tests::assert_well_formed(&html);
        display_tests::assert_theme_neutral(&html);
        assert!(html.contains("<strong>Three-momentum</strong>"));
        for label in ["|p|", "p<sub>T</sub>", "&eta;", "&phi;"] {
            assert!(html.contains(&format!(">{label}</th>")), "{label}: {html}");
        }
        assert!(html.contains(&cell("5")), "{html}");
        assert!(html.contains(&cell("0")), "{html}");
    }
}
