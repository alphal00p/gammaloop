//! Domain submodules of `symbolica.community.hepkit` and their runtime registration.
//!
//! One table drives the native module tree, the top-level entry-point re-exports and the
//! generated stubs, so the three cannot drift apart.

use pyo3::types::{PyAnyMethods, PyList, PyModule, PyModuleMethods};
use pyo3::{Bound, PyResult};

#[cfg(feature = "ufo")]
use crate::error::UfoLoadError;
use crate::error::{
    AmplitudeError, CffError, DiagramError, FeynkitError, GenerationError, IntegralFamilyError,
    KinematicsError, ModelError, ObservableError, TensorReductionError,
};
use crate::generation::PyAmplitudeOptions;
use crate::symbols::PySymbols;
#[cfg(feature = "ufo")]
use crate::ufo;
use crate::{
    PyEnergySurface, PyLtdReport, PyLtdRepresentation, PyLtdResidue, PyOnShellEnergy,
    PySurfaceFactor, PySurfacePair, amplitude, cff, generation, graph, integrals, kinematics,
    model, observables, render_settings, tensor,
};

/// Python package that owns every HEPKit submodule.
pub const PACKAGE: &str = "symbolica.community.hepkit";

/// Docstring of the `symbolica.community.hepkit` front door, shared with its stub.
pub const PACKAGE_DOC: &str = "\
High-energy-physics tools for Symbolica: models, Feynman diagrams, amplitudes and kinematics.

The package re-exports the main entry points; every other class lives in a domain
submodule: ``model``, ``ufo``, ``diagram``, ``amplitude``, ``kinematics``,
``observables``, ``energy``, ``integrals`` and ``tensor``.

Typical pipeline: ``Model -> Process -> FeynmanDiagramSet -> FeynmanDiagram / Amplitude``.
Each ``Process`` method is named after what it returns: ``generate_diagrams()`` gives
Feynman diagrams with numerators, ``amplitude()`` their sum and ``cross_section()``
forward-scattering graphs. ``amplitude_request()`` and ``cross_section_request()`` give
reusable requests to refine, count or generate in stages.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> model = hep.Model.qcd(quarks=[\"d\"], massless=[\"d\"])
>>> process = model.process([\"d\", \"d~\"], [\"g\", \"g\"])
>>> diagrams = process.generate_diagrams(loops=0, name_prefix=\"D\")
>>> amplitude = process.amplitude(loops=0)
>>> loop = process.amplitude_request(loops=1).one_pi().snails()";

/// One domain submodule of `symbolica.community.hepkit`.
///
/// ```
/// let diagram = feynkit_py::SUBMODULES
///     .iter()
///     .find(|submodule| submodule.name == "diagram")
///     .expect("the diagram submodule is always registered");
/// assert_eq!(diagram.qualified_name(), "symbolica.community.hepkit.diagram");
/// assert!(diagram.entry_points.contains(&"Process"));
/// ```
#[derive(Clone, Copy, Debug)]
pub struct Submodule {
    /// Attribute name on the parent package, such as `diagram`.
    pub name: &'static str,
    /// Module docstring shared by the runtime module and its stub.
    pub doc: &'static str,
    /// Classes that the parent package re-exports as headline entry points.
    pub entry_points: &'static [&'static str],
    register: fn(&Bound<'_, PyModule>) -> PyResult<()>,
}

impl Submodule {
    /// Fully qualified Python module name, such as `symbolica.community.hepkit.diagram`.
    pub fn qualified_name(&self) -> String {
        format!("{PACKAGE}.{}", self.name)
    }
}

/// Canonical HEPKit submodules in documentation order.
pub const SUBMODULES: &[Submodule] = &[
    Submodule {
        name: "model",
        doc: "\
Particle models: particles, parameters, couplings, vertex rules and propagators.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> model = hep.Model.standard_model()
>>> electron = model.particle(\"e-\")
>>> assert isinstance(electron, hep.model.Particle)",
        entry_points: &["Model"],
        register: register_model,
    },
    #[cfg(feature = "ufo")]
    Submodule {
        name: "ufo",
        doc: "\
Import Universal FeynRules Output (UFO) models as ``hep.Model`` instances.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> loader = hep.UfoLoader()",
        entry_points: &["UfoLoader"],
        register: register_ufo,
    },
    Submodule {
        name: "diagram",
        doc: "\
Feynman-diagram generation, inspection and display.

``Model.process`` creates a ``Process``. ``Process.generate_diagrams`` returns a
``FeynmanDiagramSet`` of ``FeynmanDiagram`` objects with numerators;
``Process.amplitude_request`` and ``Process.cross_section_request`` return an
``AmplitudeRequest`` or ``CrossSectionRequest`` to refine with chained methods, count, or
generate in stages before ``DiagramSet.apply_feynman_rules()``.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> process = hep.Model.phi4().process([\"phi\", \"phi\"], [\"phi\", \"phi\"])
>>> diagrams = process.generate_diagrams(loops=1, one_pi=True, name_prefix=\"D\")
>>> request = process.amplitude_request(loops=1).one_pi()
>>> assert len(request.generate_diagrams(name_prefix=\"D\")) == len(diagrams)",
        entry_points: &["Process", "FeynmanDiagram"],
        register: register_diagram,
    },
    Submodule {
        name: "amplitude",
        doc: "\
Coherent diagram sums, squared amplitudes and their external-state treatment.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> process = hep.Model.phi4().process([\"phi\", \"phi\"], [\"phi\", \"phi\"])
>>> amplitude = process.amplitude(loops=0)",
        entry_points: &["Amplitude", "SquaredAmplitude"],
        register: register_amplitude,
    },
    Submodule {
        name: "kinematics",
        doc: "\
Momenta, scalar-product kinematics, Lorentz transformations, helicities,
wavefunctions and jet clustering.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> p = hep.FourMomentum(5.0, 3.0, 4.0, 0.0)
>>> jets = hep.kinematics.JetDefinition.anti_kt(0.4).cluster([p])",
        entry_points: &["Kinematics", "FourMomentum"],
        register: register_kinematics,
    },
    Submodule {
        name: "observables",
        doc: "\
Event observables, histogram accumulation, snapshots and rebinning.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> event = hep.observables.ObservableEvent([], [hep.FourMomentum(5, 3, 4, 0)], [], [1])",
        entry_points: &[],
        register: register_observables,
    },
    Submodule {
        name: "energy",
        doc: "\
Loop-energy integration: cross-free family (CFF) and loop-tree duality (LTD)
representations with their energy surfaces.

Obtain them from ``FeynmanDiagram.integrate_energy(method=\"cff\")`` or
``method=\"ltd\"``.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> process = hep.Model.phi4().process([\"phi\", \"phi\"], [\"phi\", \"phi\"])
>>> diagram = process.generate_diagrams(loops=1, one_pi=True)[0]
>>> cff = diagram.integrate_energy(method=\"cff\")
>>> assert isinstance(cff, hep.energy.CffRepresentation)",
        entry_points: &[],
        register: register_energy,
    },
    Submodule {
        name: "integrals",
        doc: "\
Loop-integral families, scalar-product completion and propagator mappings.

Examples
--------
>>> from symbolica import S
>>> from symbolica.community import hepkit as hep
>>> D, k, p, s = S(\"D\", \"k\", \"p\", \"s\")
>>> kin = hep.Kinematics(D, momenta=[k, p]).with_scalar_product(p, p, s)
>>> denominators = [kin.scalar_product(k, k), kin.scalar_product(k - p, k - p)]
>>> family = hep.IntegralFamily([k], [p], denominators, kinematics=kin)",
        entry_points: &["IntegralFamily"],
        register: register_integrals,
    },
    Submodule {
        name: "tensor",
        doc: "\
Tensor reduction of loop-momentum numerators onto metric and external-vector structures.

Examples
--------
>>> from symbolica import S
>>> from symbolica.community import hepkit as hep
>>> reducer = hep.TensorReducer(S(\"D\"))",
        entry_points: &["TensorReducer"],
        register: register_tensor,
    },
];

/// Register the package-level classes, every domain submodule and the entry-point re-exports.
///
/// Each submodule becomes an attribute of `package` named after its last path component and
/// keeps its qualified `__name__`. Registration leaves `sys.modules` alone: the installed
/// package wrapper publishes the submodules there, so standalone hosts never gain
/// `symbolica.*` aliases.
pub(crate) fn register(package: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = package.py();
    package.setattr("__doc__", PACKAGE_DOC)?;
    package.add_class::<PySymbols>()?;
    package.add("FeynkitError", py.get_type::<FeynkitError>())?;
    for submodule in SUBMODULES {
        let name = submodule.qualified_name();
        // `add_submodule` binds the last path component, so the attribute is `submodule.name`.
        let module = PyModule::new(py, &name)?;
        module.setattr("__doc__", submodule.doc)?;
        (submodule.register)(&module)?;
        package.add_submodule(&module)?;
        for entry_point in submodule.entry_points {
            package.add(*entry_point, module.getattr(*entry_point)?)?;
        }
    }
    Ok(())
}

/// Set the package `__all__` to its public top-level names, in registration order: the
/// package-level classes, every domain submodule and their headline entry points.
///
/// PyO3 appends every added attribute to `__all__`, including private helpers such as the
/// optional `_oneloop_native` module, so this runs after every registration.
pub(crate) fn set_public_exports(package: &Bound<'_, PyModule>) -> PyResult<()> {
    let mut exports = vec!["Symbols", "FeynkitError"];
    for submodule in SUBMODULES {
        exports.push(submodule.name);
        exports.extend_from_slice(submodule.entry_points);
    }
    package.setattr("__all__", PyList::new(package.py(), exports)?)
}

fn register_model(module: &Bound<'_, PyModule>) -> PyResult<()> {
    model::register(module)?;
    module.add("ModelError", module.py().get_type::<ModelError>())
}

#[cfg(feature = "ufo")]
fn register_ufo(module: &Bound<'_, PyModule>) -> PyResult<()> {
    ufo::register(module)?;
    module.add("UfoLoadError", module.py().get_type::<UfoLoadError>())
}

fn register_diagram(module: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = module.py();
    render_settings::register(module)?;
    graph::register(module)?;
    generation::register(module)?;
    module.add("GenerationError", py.get_type::<GenerationError>())?;
    module.add("DiagramError", py.get_type::<DiagramError>())
}

fn register_amplitude(module: &Bound<'_, PyModule>) -> PyResult<()> {
    amplitude::register(module)?;
    module.add_class::<PyAmplitudeOptions>()?;
    module.add("AmplitudeError", module.py().get_type::<AmplitudeError>())
}

fn register_kinematics(module: &Bound<'_, PyModule>) -> PyResult<()> {
    kinematics::register(module)?;
    module.add("KinematicsError", module.py().get_type::<KinematicsError>())
}

fn register_observables(module: &Bound<'_, PyModule>) -> PyResult<()> {
    observables::register(module)?;
    module.add("ObservableError", module.py().get_type::<ObservableError>())
}

fn register_energy(module: &Bound<'_, PyModule>) -> PyResult<()> {
    cff::register(module)?;
    module.add("CffError", module.py().get_type::<CffError>())?;
    module.add_class::<PyLtdRepresentation>()?;
    module.add_class::<PyLtdResidue>()?;
    module.add_class::<PyLtdReport>()?;
    module.add_class::<PySurfacePair>()?;
    module.add_class::<PyEnergySurface>()?;
    module.add_class::<PyOnShellEnergy>()?;
    module.add_class::<PySurfaceFactor>()
}

fn register_integrals(module: &Bound<'_, PyModule>) -> PyResult<()> {
    integrals::register(module)?;
    module.add(
        "IntegralFamilyError",
        module.py().get_type::<IntegralFamilyError>(),
    )
}

fn register_tensor(module: &Bound<'_, PyModule>) -> PyResult<()> {
    tensor::register(module)?;
    module.add(
        "TensorReductionError",
        module.py().get_type::<TensorReductionError>(),
    )
}
