use feynkit_kinematics::symbols as kinematics_symbols;
use pyo3::prelude::*;
use symbolica::{api::python::PythonExpression, atom::Atom, symbol};

#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};

/// Canonical expression heads owned by diagrams and imported models.
///
/// Tensor and representation vocabulary belongs to `symbolica.community.tensor`.
/// Symbols are constructed on demand so importing the module leaves time to set a license key.
/// Use these references for diagram patterns and momentum construction without
/// depending on internal namespaces. External and loop momenta belong to
/// ``Kinematics``. Model parameters and couplings belong to
/// their model; obtain those through ``model.parameter(name).symbol`` or
/// ``model.coupling(name).symbol`` instead.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> Q = hep.Symbols.edge_momentum()
/// >>> edge_momentum = Q(0)
/// >>> mass = hep.Model.standard_model().particle("e-").mass
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Symbols", module = "symbolica.community.hepkit", frozen)]
pub struct PySymbols;

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_general)]
#[pymethods]
impl PySymbols {
    /// Momentum family indexed by graph edge.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> reference = hep.Symbols.edge_momentum()
    #[staticmethod]
    fn edge_momentum() -> PythonExpression {
        Atom::var(kinematics_symbols::momentum()).into()
    }

    /// Tagged propagator denominator head; its fourth argument is the inverse denominator.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> reference = hep.Symbols.denominator()
    #[staticmethod]
    fn denominator() -> PythonExpression {
        Atom::var(feynkit_graph::symbols::denominator()).into()
    }

    /// Lorentz dimension used by generated diagram expressions.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> reference = hep.Symbols.dimension()
    #[staticmethod]
    fn dimension() -> PythonExpression {
        Atom::var(feynkit_graph::symbols::dimension()).into()
    }

    /// Dimension of the hatted subspace of the Lorentz dimension in the BMHV scheme.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> from symbolica.community.tensor import Representation
    /// >>> full, hat = hep.Symbols.dimension(), hep.Symbols.hat_dimension()
    /// >>> hatted = Representation.mink(full).slice(4, hat)
    #[staticmethod]
    fn hat_dimension() -> PythonExpression {
        Atom::var(feynkit_graph::symbols::hat_dimension()).into()
    }

    /// Half-edge index family used to match external tensor slots.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> reference = hep.Symbols.half_edge()
    #[staticmethod]
    fn half_edge() -> PythonExpression {
        Atom::var(feynkit_graph::symbols::hedge_index()).into()
    }

    /// Vector polarization wavefunction head.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> reference = hep.Symbols.polarization()
    #[staticmethod]
    fn polarization() -> PythonExpression {
        Atom::var(feynkit_graph::symbols::epsilon()).into()
    }

    /// Conjugated vector polarization wavefunction head.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> reference = hep.Symbols.polarization_conjugate()
    #[staticmethod]
    fn polarization_conjugate() -> PythonExpression {
        Atom::var(feynkit_graph::symbols::epsilonbar()).into()
    }

    /// Metric head in model propagator definitions.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> reference = hep.Symbols.ufo_metric()
    #[staticmethod]
    fn ufo_metric() -> PythonExpression {
        Atom::var(symbol!("UFO::Metric")).into()
    }

    /// Index placeholder head in model propagator definitions.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> reference = hep.Symbols.ufo_index()
    #[staticmethod]
    fn ufo_index() -> PythonExpression {
        Atom::var(symbol!("UFO::idx")).into()
    }

    /// Momentum head in model propagator definitions.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> reference = hep.Symbols.ufo_momentum()
    #[staticmethod]
    fn ufo_momentum() -> PythonExpression {
        Atom::var(symbol!("UFO::P")).into()
    }
    /// Complex-conjugation helper used in imported model formulas.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> model = hep.Model.standard_model()
    /// >>> conjugate = hep.Symbols.model_conjugate()(model.parameter("CKM1x1").symbol)
    #[staticmethod]
    fn model_conjugate() -> PythonExpression {
        Atom::var(symbol!("UFO::complexconjugate")).into()
    }
}
