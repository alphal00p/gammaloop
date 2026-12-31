use feynkit_amplitude::AmplitudeError as NativeAmplitudeError;
use feynkit_cff::CffError as NativeCffError;
use feynkit_generator::{GenerationError as NativeGenerationError, ProcessError};
use feynkit_graph::{
    DiagramError as NativeDiagramError, IntegralFamilyError as NativeIntegralFamilyError,
};
use feynkit_model::{ModelError as NativeModelError, RecomputeError};
use feynkit_tensor::TensorReductionError as NativeTensorReductionError;
#[cfg(feature = "ufo")]
use feynkit_ufo::UfoLoadError as NativeUfoLoadError;
use linnet_render_py::PyErrExt;
use pyo3::exceptions::{PyException, PyTypeError};
use pyo3::{PyErr, create_exception};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::TypeInfo;
use spenso::structure::dimension::DimensionError;
use std::error::Error;
use std::fmt::Display;

#[cfg(feature = "python-stubs")]
macro_rules! register_exception_docs {
    ($module:expr, $name:ident, $base:expr, $doc:expr) => {
        pyo3_stub_gen::inventory::submit! {
            pyo3_stub_gen::type_info::PyClassInfo {
                pyclass_name: stringify!($name),
                struct_id: std::any::TypeId::of::<$name>,
                getters: &[],
                setters: &[],
                // Same spelling as PyO3's `__module__` for the runtime type.
                module: Some(stringify!($module)),
                doc: $doc,
                bases: &[|| $base],
                has_eq: false,
                has_ord: false,
                has_hash: false,
                has_str: false,
                subclass: true,
            }
        }
    };
}

/// Define an exception in its canonical HEPKit module. Domain exceptions derive from
/// the top-level `FeynkitError`, which their stubs import from the parent package.
macro_rules! define_exception {
    ($module:expr, $name:ident, $base:ty, $stub_base:expr, $doc:literal) => {
        create_exception!($module, $name, $base, $doc);
        #[cfg(feature = "python-stubs")]
        register_exception_docs!($module, $name, $stub_base, $doc);
    };
}

define_exception!(
    symbolica.community.hepkit,
    FeynkitError,
    PyException,
    TypeInfo::builtin("Exception"),
    "Base exception for errors raised by hepkit operations.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> model = hep.Model.standard_model()\n>>> try:\n...     model.particle_by_pdg(999999)\n... except hep.FeynkitError as error:\n...     message = str(error)"
);
define_exception!(
    symbolica.community.hepkit.model,
    ModelError,
    FeynkitError,
    TypeInfo::locally_defined("FeynkitError", "symbolica.community.hepkit".into()),
    "Invalid particle-model data or model operation.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> model = hep.Model.standard_model()\n>>> try:\n...     model.particle_by_pdg(999999)\n... except hep.model.ModelError as error:\n...     message = str(error)"
);
define_exception!(
    symbolica.community.hepkit.diagram,
    DiagramError,
    FeynkitError,
    TypeInfo::locally_defined("FeynkitError", "symbolica.community.hepkit".into()),
    "Invalid Feynman-diagram topology, annotation, or model reference.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> model = hep.Model.phi4()\n>>> process = model.process([\"phi\", \"phi\"], [\"phi\", \"phi\"])\n>>> result = process.generate_diagrams(loops=1)\n>>> diagram = result.diagrams[0]\n>>> try:\n...     diagram.with_loop_momentum_edges([])\n... except hep.diagram.DiagramError as error:\n...     message = str(error)"
);
define_exception!(
    symbolica.community.hepkit.diagram,
    GenerationError,
    FeynkitError,
    TypeInfo::locally_defined("FeynkitError", "symbolica.community.hepkit".into()),
    "Invalid process configuration or Feynman-diagram generation failure.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> model = hep.Model.phi4()\n>>> process = model.process([\"phi\", \"phi\"], [\"phi\", \"phi\"])\n>>> try:\n...     process.amplitude_request(loops=hep.diagram.Loops.forward(1))\n... except hep.diagram.GenerationError as error:\n...     message = str(error)"
);
define_exception!(
    symbolica.community.hepkit.energy,
    CffError,
    FeynkitError,
    TypeInfo::locally_defined("FeynkitError", "symbolica.community.hepkit".into()),
    "Failure while constructing a Cross-Free Family representation.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> model = hep.Model.phi4()\n>>> process = model.process([\"phi\", \"phi\"], [\"phi\", \"phi\"])\n>>> result = process.generate_diagrams(loops=1, one_pi=\"loops\", self_energies=\"all\", tadpoles=\"all\", snails=\"massless\", name_prefix=\"D\")\n>>> diagram = result.diagrams[0]\n>>> try:\n...     diagram.integrate_energy(method=\"cff\", contracted_edges=[999999])\n... except hep.energy.CffError as error:\n...     message = str(error)"
);
define_exception!(
    symbolica.community.hepkit.kinematics,
    KinematicsError,
    FeynkitError,
    TypeInfo::locally_defined("FeynkitError", "symbolica.community.hepkit".into()),
    "Invalid Lorentz transformation, momentum, or jet-clustering request.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> try:\n...     hep.kinematics.JetDefinition.anti_kt(-0.4)\n... except hep.kinematics.KinematicsError as error:\n...     message = str(error)"
);
define_exception!(
    symbolica.community.hepkit.tensor,
    TensorReductionError,
    FeynkitError,
    TypeInfo::locally_defined("FeynkitError", "symbolica.community.hepkit".into()),
    "Failure while parsing or reducing a Lorentz tensor.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> from symbolica.community.tensor import Representation, TensorName\n>>> D, mu = S(\"D\", \"mu\")\n>>> k = TensorName.vector(\"tensor_reduction_error_example::k\")\n>>> reducer = hep.TensorReducer(D)\n>>> try:\n...     reducer.reduce(k(Representation.mink(D)(mu)))\n... except hep.tensor.TensorReductionError as error:\n...     assert \"no integrated vectors selected\" in str(error)\n... else:\n...     raise AssertionError(\"expected a missing-selector error\")"
);
#[cfg(feature = "ufo")]
define_exception!(
    symbolica.community.hepkit.ufo,
    UfoLoadError,
    FeynkitError,
    TypeInfo::locally_defined("FeynkitError", "symbolica.community.hepkit".into()),
    "Failure while importing or normalizing a UFO model.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> try:\n...     hep.UfoLoader().load(\"/path/to/missing-model\")\n... except hep.ufo.UfoLoadError as error:\n...     message = str(error)"
);

define_exception!(
    symbolica.community.hepkit.amplitude,
    AmplitudeError,
    FeynkitError,
    TypeInfo::locally_defined("FeynkitError", "symbolica.community.hepkit".into()),
    "Invalid amplitude, conjugation, or external-state sum.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> try:\n...     hep.Amplitude([])\n... except hep.amplitude.AmplitudeError as error:\n...     message = str(error)"
);

pub(crate) fn amplitude(error: NativeAmplitudeError) -> PyErr {
    AmplitudeError::new_err(error.to_string())
}

/// Present an invalid amplitude dimension, keeping Spenso's reason as its cause.
pub(crate) fn amplitude_dimension(error: DimensionError) -> PyErr {
    AmplitudeError::new_err(format!("invalid dimension: {error}")).with_rust_cause(&error)
}

/// Present an invalid dimension argument, keeping Spenso's reason as its cause.
pub(crate) fn dimension_argument(error: DimensionError) -> PyErr {
    PyTypeError::new_err(format!("invalid dimension: {error}")).with_rust_cause(&error)
}

pub(crate) fn model(error: NativeModelError) -> PyErr {
    ModelError::new_err(error.to_string())
}

pub(crate) fn recompute(error: RecomputeError<PyErr>) -> PyErr {
    match error {
        RecomputeError::Model(error) => model(error),
        RecomputeError::Evaluator(error) => error,
        error => ModelError::new_err(error.to_string()),
    }
}

pub(crate) fn diagram(error: NativeDiagramError) -> PyErr {
    DiagramError::new_err(error.to_string()).with_rust_cause(&error)
}

pub(crate) fn generation(error: NativeGenerationError) -> PyErr {
    GenerationError::new_err(error.to_string()).with_rust_cause(&error)
}

pub(crate) fn process(error: ProcessError) -> PyErr {
    GenerationError::new_err(error.to_string()).with_rust_cause(&error)
}

pub(crate) fn cff(error: NativeCffError) -> PyErr {
    CffError::new_err(error.to_string())
}

pub(crate) fn kinematics(error: impl Display) -> PyErr {
    KinematicsError::new_err(error.to_string())
}

define_exception!(
    symbolica.community.hepkit.observables,
    ObservableError,
    FeynkitError,
    TypeInfo::locally_defined("FeynkitError", "symbolica.community.hepkit".into()),
    "Invalid observable definitions, sample coefficients, or incompatible histogram snapshots.\n\nExamples\n--------\n>>> from symbolica.community import hepkit as hep\n>>> try:\n...     hep.observables.ObservableAccumulator(\"invalid JSON\")\n... except hep.observables.ObservableError as error:\n...     message = str(error)"
);

pub(crate) fn observable(error: impl Error + 'static) -> PyErr {
    ObservableError::new_err(error.to_string()).with_rust_cause(&error)
}

define_exception!(
    symbolica.community.hepkit.integrals,
    IntegralFamilyError,
    FeynkitError,
    TypeInfo::locally_defined("FeynkitError", "symbolica.community.hepkit".into()),
    "Invalid loop-integral family, dependent propagators, or incomplete scalar-product basis.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> D, k, p, s = S(\"D\", \"k\", \"p\", \"s\")\n>>> d1, d2, x1, x2 = S(\"d1\", \"d2\", \"x1\", \"x2\")\n>>> kin = hep.Kinematics(D, momenta=[k, p]).with_scalar_product(p, p, s)\n>>> denominators = [kin.scalar_product(k, k), kin.scalar_product(k-p, k-p)]\n>>> family = hep.IntegralFamily([k], [p], denominators, kinematics=kin)\n>>> try:\n...     hep.IntegralFamily([k], [p], [denominators[0], denominators[0]], kinematics=kin).complete()\n... except hep.integrals.IntegralFamilyError as error:\n...     message = str(error)"
);

pub(crate) fn integral_family(error: NativeIntegralFamilyError) -> PyErr {
    IntegralFamilyError::new_err(error.to_string())
}

pub(crate) fn tensor(error: NativeTensorReductionError) -> PyErr {
    TensorReductionError::new_err(error.to_string())
}

#[cfg(feature = "ufo")]
pub(crate) fn ufo(error: NativeUfoLoadError) -> PyErr {
    UfoLoadError::new_err(error.to_string())
}
