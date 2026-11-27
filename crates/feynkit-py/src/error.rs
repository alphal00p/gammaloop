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
use feynkit_uv::{CountertermError, UvDisplayError, UvGraphError};
use linnet_render_py::PyErrExt;
use pyo3::exceptions::PyException;
use pyo3::types::{PyModule, PyModuleMethods};
use pyo3::{Bound, PyErr, PyResult, create_exception};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::TypeInfo;
use std::error::Error;
use std::fmt::Display;

#[cfg(feature = "python-stubs")]
macro_rules! register_exception_docs {
    ($name:ident, $base:expr, $doc:expr) => {
        pyo3_stub_gen::inventory::submit! {
            pyo3_stub_gen::type_info::PyClassInfo {
                pyclass_name: stringify!($name),
                struct_id: std::any::TypeId::of::<$name>,
                getters: &[],
                setters: &[],
                module: Some("symbolica.community.hepkit"),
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

macro_rules! define_exception {
    ($name:ident, $base:ty, $stub_base:expr, $doc:literal) => {
        create_exception!(symbolica.community.hepkit, $name, $base, $doc);
        #[cfg(feature = "python-stubs")]
        register_exception_docs!($name, $stub_base, $doc);
    };
}

define_exception!(
    FeynkitError,
    PyException,
    TypeInfo::builtin("Exception"),
    "Base exception for native HEP operations.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> model = hep.Model.standard_model()\n>>> try:\n...     model.particle_by_pdg(999999)\n... except hep.FeynkitError as error:\n...     message = str(error)"
);
define_exception!(
    ModelError,
    FeynkitError,
    TypeInfo::unqualified("FeynkitError"),
    "Invalid particle-model data or model operation.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> model = hep.Model.standard_model()\n>>> try:\n...     model.particle_by_pdg(999999)\n... except hep.ModelError as error:\n...     message = str(error)"
);
define_exception!(
    DiagramError,
    FeynkitError,
    TypeInfo::unqualified("FeynkitError"),
    "Invalid Feynman-diagram topology, annotation, or model reference.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> model = hep.Model.phi4()\n>>> process = model.process([\"phi\", \"phi\"], [\"phi\", \"phi\"])\n>>> result = process.amplitude(loops=hep.Loops.total(1)).generate().build()\n>>> diagram = result.diagrams[0]\n>>> try:\n...     diagram.with_loop_momentum_edges([])\n... except hep.DiagramError as error:\n...     message = str(error)"
);
define_exception!(
    GenerationError,
    FeynkitError,
    TypeInfo::unqualified("FeynkitError"),
    "Invalid process configuration or Feynman-diagram generation failure.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> model = hep.Model.phi4()\n>>> process = model.process([\"phi\", \"phi\"], [\"phi\", \"phi\"])\n>>> try:\n...     process.amplitude(loops=hep.Loops.forward(1))\n... except hep.GenerationError as error:\n...     message = str(error)"
);
define_exception!(
    CffError,
    FeynkitError,
    TypeInfo::unqualified("FeynkitError"),
    "Failure while constructing a Cross-Free Family representation.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import graph, hepkit as hep\n>>> model = hep.Model.phi4()\n>>> process = model.process([\"phi\", \"phi\"], [\"phi\", \"phi\"])\n>>> result = process.amplitude(loops=hep.Loops.total(1), topology=hep.TopologyRules(bridges=graph.Bridges.one_pi_in_loops(), self_energies=hep.Veto.all(), tadpoles=hep.Veto.all(), snails=hep.Veto.massless())).generate().build(hep.NumeratorOptions(naming=hep.Naming.named(\"D\")))\n>>> diagram = result.diagrams[0]\n>>> try:\n...     diagram.integrate_energy(method=\"cff\", contracted_edges=[999999])\n... except hep.CffError as error:\n...     message = str(error)"
);
define_exception!(
    KinematicsError,
    FeynkitError,
    TypeInfo::unqualified("FeynkitError"),
    "Invalid Lorentz transformation, momentum, or jet-clustering request.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> try:\n...     hep.JetDefinition.anti_kt(-0.4)\n... except hep.KinematicsError as error:\n...     message = str(error)"
);
define_exception!(
    TensorReductionError,
    FeynkitError,
    TypeInfo::unqualified("FeynkitError"),
    "Failure while parsing or reducing a Lorentz tensor.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> from symbolica.community.tensor import Representation, TensorName\n>>> D, mu = S(\"D\", \"mu\")\n>>> k = TensorName.vector(\"tensor_reduction_error_example::k\")\n>>> reducer = hep.TensorReducer(D)\n>>> try:\n...     reducer.reduce(k(Representation.mink(D)(mu)))\n... except hep.TensorReductionError as error:\n...     assert \"no integrated vectors selected\" in str(error)\n... else:\n...     raise AssertionError(\"expected a missing-selector error\")"
);
#[cfg(feature = "ufo")]
define_exception!(
    UfoLoadError,
    FeynkitError,
    TypeInfo::unqualified("FeynkitError"),
    "Failure while importing or normalizing a UFO model.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> try:\n...     hep.UfoLoader().load(\"/path/to/missing-model\")\n... except hep.UfoLoadError as error:\n...     message = str(error)"
);

define_exception!(
    AmplitudeError,
    FeynkitError,
    TypeInfo::unqualified("FeynkitError"),
    "Invalid amplitude, conjugation, or external-state sum.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> try:\n...     hep.Amplitude([])\n... except hep.AmplitudeError as error:\n...     message = str(error)"
);

define_exception!(
    UvError,
    FeynkitError,
    TypeInfo::unqualified("FeynkitError"),
    "Invalid UV spinney, wood, forest or counterterm, such as a spinney of another diagram.\n\nExamples\n--------\n>>> from symbolica.community import hepkit as hep\n>>> try:\n...     hep.Counterterm([])\n... except hep.UvError as error:\n...     message = str(error)"
);

pub(crate) fn uv(error: UvGraphError<NativeDiagramError>) -> PyErr {
    UvError::new_err(error.to_string()).with_rust_cause(&error)
}

pub(crate) fn uv_display(error: UvDisplayError) -> PyErr {
    UvError::new_err(error.to_string()).with_rust_cause(&error)
}

pub(crate) fn counterterm(error: CountertermError<NativeDiagramError>) -> PyErr {
    UvError::new_err(error.to_string()).with_rust_cause(&error)
}

pub(crate) fn amplitude(error: NativeAmplitudeError) -> PyErr {
    AmplitudeError::new_err(error.to_string())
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
    ObservableError,
    FeynkitError,
    TypeInfo::unqualified("FeynkitError"),
    "Invalid observable definitions, sample coefficients, or incompatible histogram snapshots.\n\nExamples\n--------\n>>> from symbolica.community import hepkit as hep\n>>> try:\n...     hep.ObservableAccumulator(\"invalid JSON\")\n... except hep.ObservableError as error:\n...     message = str(error)"
);

pub(crate) fn observable(error: impl Error + 'static) -> PyErr {
    ObservableError::new_err(error.to_string()).with_rust_cause(&error)
}

define_exception!(
    IntegralFamilyError,
    FeynkitError,
    TypeInfo::unqualified("FeynkitError"),
    "Invalid loop-integral family, dependent propagators, or incomplete scalar-product basis.\n\nExamples\n--------\n>>> from symbolica import S, E\n>>> from symbolica.community import hepkit as hep\n>>> D, k, p, s = S(\"D\", \"k\", \"p\", \"s\")\n>>> d1, d2, x1, x2 = S(\"d1\", \"d2\", \"x1\", \"x2\")\n>>> kin = hep.Kinematics(D, momenta=[k, p]).with_scalar_product(p, p, s)\n>>> denominators = [kin.scalar_product(k, k), kin.scalar_product(k-p, k-p)]\n>>> family = hep.IntegralFamily([k], [p], denominators, kinematics=kin)\n>>> try:\n...     hep.IntegralFamily([k], [p], [denominators[0], denominators[0]], kinematics=kin).complete()\n... except hep.IntegralFamilyError as error:\n...     message = str(error)"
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

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = module.py();
    module.add("FeynkitError", py.get_type::<FeynkitError>())?;
    module.add("AmplitudeError", py.get_type::<AmplitudeError>())?;
    module.add("ModelError", py.get_type::<ModelError>())?;
    module.add("DiagramError", py.get_type::<DiagramError>())?;
    module.add("GenerationError", py.get_type::<GenerationError>())?;
    module.add("CffError", py.get_type::<CffError>())?;
    module.add("KinematicsError", py.get_type::<KinematicsError>())?;
    module.add("ObservableError", py.get_type::<ObservableError>())?;
    module.add("IntegralFamilyError", py.get_type::<IntegralFamilyError>())?;
    module.add(
        "TensorReductionError",
        py.get_type::<TensorReductionError>(),
    )?;
    module.add("UvError", py.get_type::<UvError>())?;
    #[cfg(feature = "ufo")]
    module.add("UfoLoadError", py.get_type::<UfoLoadError>())?;
    Ok(())
}
