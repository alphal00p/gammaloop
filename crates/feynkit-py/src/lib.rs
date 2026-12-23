//! Python bindings installed as `symbolica.community.hepkit`.

mod amplitude;
mod cff;
mod display;
mod energy;
mod error;
mod explorer;
mod generation;
mod graph;
#[cfg(feature = "linnet-python")]
mod graph_interop;
mod integrals;
mod kinematics;
mod ltd;
mod model;
mod observables;
mod progress;
mod render_settings;
mod sector_decomposition;
mod staged_scenes;
#[cfg(feature = "python-stubs")]
mod stubs;
mod submodules;
mod tensor;
#[cfg(feature = "ufo")]
mod ufo;
mod wavefunction;

#[cfg(all(feature = "oneloop", not(target_arch = "wasm32")))]
use oneloop_native as oneloop;
use pyo3::types::PyModule;
use pyo3::{Bound, PyResult, Python};
use symbolica::api::python::{Citation, SymbolicaCommunityModule};

pub use amplitude::{PyAmplitude, PyAmplitudeLeg, PySquaredAmplitude};
pub use cff::{
    PyCffOrientation, PyCffReport, PyCffRepresentation, PyCffSurfaceGroup, PyCrossFreeFamily,
    PyCutPropagator,
};
pub use energy::{PyEnergySurface, PyOnShellEnergy, PySurfaceFactor};
pub use generation::{
    PyAmplitudeOptions, PyBuiltDiagramSet, PyCancellationToken, PyCounts, PyCutAmplitude, PyCuts,
    PyDiagramGroup, PyDiagramSet, PyGenerationProgress, PyGenerationReport, PyGroupMember,
    PyGrouping, PyLoopCounts, PyLoops, PyNaming, PyNumeratorOptions, PyOrders, PyParticleSelector,
    PyPreparedDiagram, PyProcess, PyRange, PyRequest, PyRestrict, PyRun, PySelection, PySkeleton,
    PyStage, PySymmetrize, PyTopologyRules, PyVeto,
};
pub use graph::{
    PyDiagramCut, PyDiagramCutSide, PyDiagramEdge, PyDiagramThresholdCandidate, PyDiagramVertex,
    PyFeynmanDiagram, PyLoopMomentumBasis, PyMomentumSignature,
};
pub use integrals::{PyIntegralFamily, PyIntegralMapping, PyPropagatorMapping};
pub use kinematics::{
    PyAxis, PyBoost, PyClusteringResult, PyFourMomentum, PyHelicity, PyJet, PyJetAlgorithm,
    PyJetDefinition, PyKinematics, PyRotation, PyThreeMomentum,
};
pub use ltd::{PyLtdReport, PyLtdRepresentation, PyLtdResidue, PySurfacePair};
pub use model::{
    PyCoupling, PyEvaluatedValues, PyEvaluationRequest, PyFormFactor, PyLorentzStructure, PyModel,
    PyModelExpression, PyModelFunction, PyParameter, PyParameterCard, PyParameterNature,
    PyParameterType, PyParticle, PyPropagator, PyVertexRule,
};
pub use progress::MarimoProgress;
pub use render_settings::PyDiagramStyle;
pub use sector_decomposition::SECTOR_DECOMPOSE;
#[cfg(feature = "python-stubs")]
pub use stubs::{
    StubFile, stale_stub_paths, stub_files, stub_info, stub_modules, stub_path, stub_source,
};
pub use submodules::{PACKAGE, PACKAGE_DOC, SUBMODULES, Submodule};
pub use tensor::PyTensorReducer;
#[cfg(feature = "ufo")]
pub use ufo::{PyLoadedModel, PyUfoLoadDiagnostics, PyUfoLoader};
pub use wavefunction::PyWavefunction;

mod symbols;

pub struct FeynkitModule;

impl FeynkitModule {
    /// Record FeynKit operations performed through another community binding.
    pub fn record_usage() {
        record_usage();
    }

    /// Record tensor reduction and its FeynKit and Spenso citations.
    pub fn record_tensor_usage() {
        record_tensor_usage();
    }
}

impl SymbolicaCommunityModule for FeynkitModule {
    fn get_citations() -> Vec<Citation> {
        if !CITATIONS_USED.load(std::sync::atomic::Ordering::Relaxed) {
            return Vec::new();
        }
        // The product registry credits FeynKit contributors collectively.
        let mut citations = vec![
            Citation {
                id: "https://github.com/alphal00p/gammaloop#feynkit".into(),
                url: "https://github.com/alphal00p/gammaloop#feynkit".into(),
                reference: "FeynKit contributors. FeynKit (2026).".into(),
                bibtex: r#"@software{feynkit,
  author = {{FeynKit contributors}},
  title = {FeynKit},
  year = {2026},
  url = {https://github.com/alphal00p/gammaloop}
}"#.into(),
                reasons: vec!["Provides the FeynKit functionality in this community module.".into()],
                description: "".into(),
                relevance: None,
            },
            Citation {
                id: "arXiv:0903.5143".into(),
                url: "https://arxiv.org/abs/0903.5143".into(),
                reference: "Benoît Collins and Sho Matsumoto. On some properties of orthogonal Weingarten functions (2009).".into(),
                bibtex: r#"@article{feynkit_0903.5143,
  author = {Benoît Collins and Sho Matsumoto},
  title = {{On some properties of orthogonal Weingarten functions}},
  year = {2009},
  eprint = {0903.5143},
  archivePrefix = {arXiv}
}"#.into(),
                reasons: vec!["Orthogonal Weingarten functions used by FeynKit tensor reduction.".into()],
                description: "Method and validation source listed in crates/feynkit-tensor/README.md.".into(),
                relevance: None,
            },
            Citation {
                id: "arXiv:1701.04493".into(),
                url: "https://arxiv.org/abs/1701.04493".into(),
                reference: "Benoît Collins and Sho Matsumoto. Weingarten calculus via orthogonality relations: new applications (2017).".into(),
                bibtex: r#"@article{feynkit_1701.04493,
  author = {Benoît Collins and Sho Matsumoto},
  title = {{Weingarten calculus via orthogonality relations: new applications}},
  year = {2017},
  eprint = {1701.04493},
  archivePrefix = {arXiv}
}"#.into(),
                reasons: vec!["Orthogonality relations underlying FeynKit tensor projectors.".into()],
                description: "Method and validation source listed in crates/feynkit-tensor/README.md.".into(),
                relevance: None,
            },
            Citation {
                id: "arXiv:1801.06084".into(),
                url: "https://arxiv.org/abs/1801.06084".into(),
                reference: "B. Ruijl and F. Herzog and T. Ueda and J. A. M. Vermaseren and A. Vogt. R*-operation and five-loop calculations (2018).".into(),
                bibtex: r#"@article{feynkit_1801.06084,
  author = {B. Ruijl and F. Herzog and T. Ueda and J. A. M. Vermaseren and A. Vogt},
  title = {{R*-operation and five-loop calculations}},
  year = {2018},
  eprint = {1801.06084},
  archivePrefix = {arXiv}
}"#.into(),
                reasons: vec!["Symmetry-reduced tensor projectors in the R* operation.".into()],
                description: "Method and validation source listed in crates/feynkit-tensor/README.md.".into(),
                relevance: None,
            },
            Citation {
                id: "arXiv:2408.05137".into(),
                url: "https://arxiv.org/abs/2408.05137".into(),
                reference: "Jae Goode and Franz Herzog and Anthony Kennedy and Sam Teale and Jos Vermaseren. Tensor Reduction for Feynman Integrals with Lorentz and Spinor Indices (2024).".into(),
                bibtex: r#"@article{feynkit_2408.05137,
  author = {Jae Goode and Franz Herzog and Anthony Kennedy and Sam Teale and Jos Vermaseren},
  title = {{Tensor Reduction for Feynman Integrals with Lorentz and Spinor Indices}},
  year = {2024},
  eprint = {2408.05137},
  archivePrefix = {arXiv}
}"#.into(),
                reasons: vec!["Orbit-partition formulation and high-rank tensor projectors.".into()],
                description: "Method and validation source listed in crates/feynkit-tensor/README.md.".into(),
                relevance: None,
            },
            Citation {
                id: "arXiv:2411.02233".into(),
                url: "https://arxiv.org/abs/2411.02233".into(),
                reference: "Jae Goode and Franz Herzog and Sam Teale. OPITeR: A program for tensor reduction of multi-loop Feynman Integrals (2024).".into(),
                bibtex: r#"@article{feynkit_2411.02233,
  author = {Jae Goode and Franz Herzog and Sam Teale},
  title = {{OPITeR: A program for tensor reduction of multi-loop Feynman Integrals}},
  year = {2024},
  eprint = {2411.02233},
  archivePrefix = {arXiv}
}"#.into(),
                reasons: vec!["Method reference for integrand-symmetry-aware tensor reduction.".into()],
                description: "Method and validation source listed in crates/feynkit-tensor/README.md.".into(),
                relevance: None,
            }
        ];
        if !TENSOR_CITATIONS_USED.load(std::sync::atomic::Ordering::Relaxed) {
            citations.truncate(1);
        }
        #[cfg(all(feature = "oneloop", not(target_arch = "wasm32")))]
        citations.extend(oneloop::CommunityModule::get_citations());
        citations
    }

    fn get_name() -> String {
        "feynkit".to_owned()
    }

    fn register_module(module: &Bound<'_, PyModule>) -> PyResult<()> {
        initialize_feynkit(module)
    }

    fn initialize(_py: Python<'_>) -> PyResult<()> {
        Ok(())
    }
}

/// Register FeynKit in an existing Symbolica community module.
///
/// The module receives `Symbols`, `FeynkitError`, every domain submodule of [`SUBMODULES`] and
/// the submodules' headline entry points. Each submodule's `__name__` is its
/// [`Submodule::qualified_name`]; the installed package wrapper publishes it in `sys.modules`.
/// `__all__` lists exactly these public names, even when an optional feature registers a
/// private helper module on the package.
pub fn initialize_feynkit(module: &Bound<'_, PyModule>) -> PyResult<()> {
    submodules::register(module)?;
    #[cfg(all(feature = "oneloop", not(target_arch = "wasm32")))]
    oneloop::register_hep_module(module)?;
    submodules::set_public_exports(module)
}

static CITATIONS_USED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

#[inline]
pub(crate) fn record_usage() {
    use std::sync::atomic::Ordering;
    if !CITATIONS_USED.load(Ordering::Relaxed) {
        CITATIONS_USED.store(true, Ordering::Relaxed);
    }
}

static TENSOR_CITATIONS_USED: std::sync::atomic::AtomicBool =
    std::sync::atomic::AtomicBool::new(false);

#[inline]
fn record_tensor_usage() {
    record_usage();
    spynso3::SpensoModule::record_usage();
    if !TENSOR_CITATIONS_USED.load(std::sync::atomic::Ordering::Relaxed) {
        TENSOR_CITATIONS_USED.store(true, std::sync::atomic::Ordering::Relaxed);
    }
}

#[cfg(test)]
mod tests {
    use spynso3::SpensoModule;
    use std::ffi::CString;
    use symbolica::api::python;

    use pyo3::types::{PyAnyMethods, PyDict, PyDictMethods};
    use spynso3::expression::TensorExpression;

    use super::*;

    const NORMALIZED_SCALAR_MODEL: &str = include_str!("../tests/fixtures/scalars_2p_3p.json");

    fn registered_module<'py>(py: Python<'py>) -> Bound<'py, PyModule> {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        FeynkitModule::register_module(&module).unwrap();
        FeynkitModule::initialize(py).unwrap();
        module
    }

    #[test]
    fn advertises_the_community_module_name() {
        assert_eq!(FeynkitModule::get_name(), "feynkit");
    }

    #[test]
    fn primary_wrappers_are_send() {
        fn assert_send<T: Send>() {}
        assert_send::<PyModel>();
        assert_send::<PyProcess>();
        assert_send::<PyFeynmanDiagram>();
        assert_send::<PyTensorReducer>();
    }

    /// Canonical class and exception ownership; every registered type must appear here once.
    const SUBMODULE_SURFACE: &str = r#"
SURFACE = {
    "model": {
        "Model", "Particle", "Parameter", "ParameterCard", "ParameterNature", "ParameterType",
        "Coupling", "VertexRule", "LorentzStructure", "Propagator", "ModelFunction", "FormFactor",
        "ModelExpression", "EvaluationRequest", "EvaluatedValues", "ModelError",
    },
    "ufo": {"UfoLoader", "LoadedModel", "UfoLoadDiagnostics", "UfoLoadError"},
    "diagram": {
        "Process", "Request", "Restrict", "TopologyRules", "Bridges", "Classes", "Veto",
        "Orders", "Loops", "Range", "Cuts", "CutAmplitude", "CutPartition", "Symmetrize",
        "ParticleSelector", "Naming", "NumeratorOptions", "Selection", "Grouping", "Run",
        "CancellationToken", "Stage", "GenerationProgress", "GenerationReport", "Counts",
        "LoopCounts", "DiagramSet", "DiagramIterator", "RoutedSet", "SignedRoutedDiagram",
        "BuiltDiagramSet", "BuiltDiagramIterator", "PreparedDiagram", "PreparedEdge",
        "PreparedLeg", "Skeleton", "Skeletons", "SkeletonIterator", "DiagramGroup",
        "GroupMember", "GenerationError", "FeynmanDiagram", "Subgraph", "DiagramVertex",
        "DiagramEdge", "DiagramHalfEdge", "DiagramCut", "DiagramCutSide",
        "DiagramThresholdCandidate", "LoopMomentumBasis", "MomentumSignature", "TraversalTree",
        "DiagramStyle", "DiagramError",
    },
    "amplitude": {
        "Amplitude", "SquaredAmplitude", "AmplitudeLeg", "AmplitudeOptions", "AmplitudeError",
    },
    "kinematics": {
        "Kinematics", "FourMomentum", "ThreeMomentum", "Helicity", "Axis", "Rotation", "Boost",
        "Wavefunction", "Jet", "JetAlgorithm", "JetDefinition", "ClusteringResult",
        "KinematicsError",
    },
    "observables": {
        "ObservableEvent", "ObservableEntry", "ObservableQuantity", "ObservableSnapshot",
        "ObservableAccumulator", "ObservableBundle", "ObservableBatchDelta", "ObservableSample",
        "RebinningDescriptor", "ObservableError",
    },
    "energy": {
        "CffRepresentation", "CrossFreeFamily", "CffOrientation", "CffReport",
        "CffSurfaceGroup", "CutPropagator", "CffError", "LtdRepresentation", "LtdResidue",
        "LtdReport", "SurfacePair", "EnergySurface", "OnShellEnergy", "SurfaceFactor",
    },
    "integrals": {
        "IntegralFamily", "IntegralMapping", "PropagatorMapping", "IntegralFamilyError",
    },
    "tensor": {"TensorReducer", "TensorReductionError"},
}
ENTRY_POINTS = {
    "Model": "model", "Process": "diagram", "FeynmanDiagram": "diagram",
    "Amplitude": "amplitude", "SquaredAmplitude": "amplitude", "UfoLoader": "ufo",
    "Kinematics": "kinematics", "FourMomentum": "kinematics", "TensorReducer": "tensor",
    "IntegralFamily": "integrals",
}
SHARED_GRAPH = {"Bridges", "Classes"}
if not ufo_enabled:
    del SURFACE["ufo"]
    del ENTRY_POINTS["UfoLoader"]
"#;

    #[cfg(feature = "python-stubs")]
    #[test]
    fn generated_stubs_cover_every_registered_native_class() {
        Python::initialize();
        Python::attach(|py| {
            let module = registered_module(py);
            let info = stub_info().unwrap();
            let sources = PyDict::new(py);
            for file in stub_files(&info).unwrap() {
                sources.set_item(file.module, file.source).unwrap();
            }
            let graph = PyModule::new(py, "symbolica.community.graph").unwrap();
            linnet_py::register(&graph).unwrap();
            let locals = PyDict::new(py);
            locals.set_item("fk", module).unwrap();
            locals.set_item("graph", graph).unwrap();
            locals
                .set_item("ufo_enabled", cfg!(feature = "ufo"))
                .unwrap();
            locals.set_item("sources", sources).unwrap();
            let code = CString::new(format!(
                "{SUBMODULE_SURFACE}{}",
                r#"
import ast

assert set(sources) == {fk.__name__, *(f"{fk.__name__}.{name}" for name in SURFACE)}
trees = {name: ast.parse(source) for name, source in sources.items()}
for name, tree in trees.items():
    assert ast.get_docstring(tree), f"{name} stub has no module docstring"

def reexports(tree, module):
    return {
        alias.name
        for node in tree.body
        if isinstance(node, ast.ImportFrom) and node.module == module
        for alias in node.names
        if alias.asname == alias.name
    }

for short, names in SURFACE.items():
    submodule = getattr(fk, short)
    tree = trees[submodule.__name__]
    stub_classes = {node.name for node in tree.body if isinstance(node, ast.ClassDef)}
    runtime_classes = {
        name for name, value in vars(submodule).items()
        if isinstance(value, type) and value.__module__ == submodule.__name__
    }
    missing = sorted(runtime_classes - stub_classes)
    assert not missing, f"{submodule.__name__} classes missing from its stub: {missing}"
    shared = reexports(tree, graph.__name__)
    assert shared == (SHARED_GRAPH if short == "diagram" else set()), shared
    public_classes = {name for name in stub_classes if not name.startswith("_")}
    assert public_classes | shared == names, sorted((public_classes | shared) ^ names)

package = trees[fk.__name__]
assert {node.name for node in package.body if isinstance(node, ast.ClassDef)} == {
    "Symbols", "FeynkitError"
}
assert reexports(package, None) == set(SURFACE)
for name, short in ENTRY_POINTS.items():
    assert name in reexports(package, short), f"package stub does not re-export {name}"
"#
            ))
            .unwrap();
            py.run(&code, Some(&locals), Some(&locals)).unwrap();
        });
    }

    #[test]
    fn registers_domain_submodules_and_headline_entry_points() {
        Python::initialize();
        Python::attach(|py| {
            let module = registered_module(py);
            let graph = PyModule::new(py, "symbolica.community.graph").unwrap();
            linnet_py::register(&graph).unwrap();
            let locals = PyDict::new(py);
            locals.set_item("fk", module).unwrap();
            locals.set_item("graph", graph).unwrap();
            locals
                .set_item("ufo_enabled", cfg!(feature = "ufo"))
                .unwrap();
            let code = CString::new(format!(
                "{SUBMODULE_SURFACE}{}",
                r#"
import sys

expected_package = {"Symbols", "FeynkitError", *SURFACE, *ENTRY_POINTS}
public = {name for name in vars(fk) if not name.startswith("_")}
assert public == expected_package, sorted(public ^ expected_package)
assert set(fk.__all__) == expected_package, sorted(set(fk.__all__) ^ expected_package)
assert len(fk.__all__) == len(expected_package), fk.__all__
assert fk.Symbols.__module__ == fk.FeynkitError.__module__ == fk.__name__

owners = {}
for short, names in SURFACE.items():
    submodule = getattr(fk, short)
    assert submodule.__name__ == f"{fk.__name__}.{short}"
    # Only the installed package wrapper publishes qualified submodule names.
    assert submodule.__name__ not in sys.modules
    assert submodule.__doc__ and "Examples" in submodule.__doc__
    public = {name for name in vars(submodule) if not name.startswith("_")}
    assert public == names, (short, sorted(public ^ names))
    for name in names:
        value = getattr(submodule, name)
        assert isinstance(value, type), (short, name)
        if name in SHARED_GRAPH:
            assert value is getattr(graph, name), f"{name} is not the shared graph class"
            continue
        assert value.__module__ == submodule.__name__, (name, value.__module__)
        assert name not in owners, f"{name} is owned by {owners[name]} and {short}"
        owners[name] = short
        if issubclass(value, BaseException):
            assert issubclass(value, fk.FeynkitError), name
for name, short in ENTRY_POINTS.items():
    assert getattr(fk, name) is getattr(getattr(fk, short), name), name

# Moved classes have no deprecated top-level aliases.
for name in ("TopologyRules", "Veto", "Loops", "CffRepresentation", "ModelError", "Bridges"):
    assert not hasattr(fk, name), f"{name} must only live in its domain submodule"
for removed_function in (
    "generate_diagrams", "build_cff", "cross_free_family", "cluster_jets", "load_ufo_model",
):
    assert not hasattr(fk, removed_function), removed_function
"#
            ))
            .unwrap();
            py.run(&code, Some(&locals), Some(&locals)).unwrap();
        });
    }

    #[test]
    fn standalone_python_pipeline_covers_generation_graphs_cff_and_kinematics() {
        Python::initialize();
        Python::attach(|py| {
            let module = registered_module(py);
            let tensor = PyModule::new(py, "standalone_tensor").unwrap();
            SpensoModule::register_module(&tensor).unwrap();
            SpensoModule::initialize(py).unwrap();
            let graph = PyModule::new(py, "standalone_graph").unwrap();
            linnet_py::register(&graph).unwrap();
            let core = PyModule::new(py, "standalone_core").unwrap();
            python::create_symbolica_module(&core).unwrap();
            let locals = PyDict::new(py);
            locals.set_item("fk", &module).unwrap();
            locals.set_item("tensor", &tensor).unwrap();
            locals.set_item("graph", &graph).unwrap();
            locals.set_item("core", &core).unwrap();
            locals.set_item("standalone_host", true).unwrap();
            locals
                .set_item("MODEL_JSON", NORMALIZED_SCALAR_MODEL)
                .unwrap();
            let code = CString::new(
                r#"
import sys

assert "_gammaloop" not in sys.modules
assert fk.__name__ == "symbolica.community.hepkit"


def external_metrics_snapshot(view):
    # EXTERNAL METRICS FIXTURE in points, not browser measurements.
    request = view.measurement_request()
    return view.measured(measurements={
        "id": request["id"],
        "metrics": [
            {"id": label["id"], "width": 24.0, "height": 12.0, "baseline": 9.0}
            for label in request["labels"]
        ],
    })


model = fk.Model.from_json(MODEL_JSON)
assert model.name == "scalars"
scalar = model.particle("scalar_0")
assert scalar.pdg_code == 1000
assert scalar.antiparticle.name == "scalar_0"
model = fk.Model.from_json(model.to_json(pretty=False))

scalar = model.particle("scalar_0")
process = model.process([scalar], [1000, scalar.antiparticle])
assert isinstance(process, fk.Process)
assert not hasattr(process, "loop_count")
restriction = fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]).exclude_particles([model.particle("scalar_1"),1002])
topology = fk.diagram.TopologyRules(max_vertices=3, bridges=graph.Bridges.one_pi_in_loops(), self_loops=True,
    self_energies=fk.diagram.Veto.all(), tadpoles=fk.diagram.Veto.all(), snails=fk.diagram.Veto.massless(),
    fermion_loops=fk.diagram.Range.exact(0), factorized_loops=fk.diagram.Range.between(0,1))
request = process.amplitude(loops=fk.diagram.Loops.total((0,1)), restrict=restriction, orders=fk.diagram.Orders().min("QCD",0), topology=topology)
generated = request.generate().build(fk.diagram.NumeratorOptions(naming=fk.diagram.Naming.named("D")))
assert len(generated) > 0
assert generated[0].name == next(iter(generated)).name
assert generated.report.completed
generation_view = generated.render(max_diagrams=2)
assert len(generation_view.diagrams) == min(2, len(generated))
generation_html = external_metrics_snapshot(generation_view).to_html()
assert generated.render(max_diagrams=0).diagrams == []
assert len(generated.render(max_diagrams=None).diagrams) == len(generated)
assert "Generation result" in generation_html
assert "retained diagrams" in generated.report._repr_html_()
assert "particles" in model._repr_html_()

loop_diagram = next(
    diagram
    for diagram in generated.diagrams
    if diagram.loop_count == 1
    and all(edge.source != edge.target for edge in diagram.edges)
)
loop_diagram.validate()
assert loop_diagram.superficial_degree_of_divergence() == -2
assert loop_diagram.superficial_degree_of_divergence(dimension=6) == 0
denominator = loop_diagram.denominator_expression()
assert denominator.rank == 0
assert "ZERO" not in str(denominator)
assert denominator != 1
integrand = loop_diagram.numerator_expression() / denominator
diagram_view = loop_diagram.render()
diagram_snapshot = external_metrics_snapshot(diagram_view)
diagram_svg = diagram_snapshot.to_svg()
assert diagram_svg.startswith("<svg")
assert diagram_snapshot.to_html() == diagram_snapshot._repr_html_()
assert diagram_snapshot._repr_svg_() == diagram_svg
assert diagram_view.measured().to_svg() == diagram_svg
assert "Feynman diagram" in diagram_snapshot.to_html()
assert not hasattr(loop_diagram, "_repr_html_")
assert not hasattr(loop_diagram, "_repr_svg_")
assert "DiagramView" in loop_diagram._repr_mimebundle_(include=["text/plain"])["text/plain"]

json_diagram = fk.FeynmanDiagram.from_json(model, loop_diagram.to_json())
dot_diagram = fk.FeynmanDiagram.from_dot(model, loop_diagram.to_dot())
json_diagram.validate()
dot_diagram.validate()
assert json_diagram.loop_count == dot_diagram.loop_count == 1

bases = json_diagram.loop_momentum_bases()
assert bases
assert len(bases[0].loop_edges) == 1
assert len(bases[0].edge_signatures) == len(json_diagram.edges)
assert "Loop-momentum basis" in bases[0]._repr_html_()

external_spatial = [
    fk.kinematics.ThreeMomentum(0.0, 0.0, 10.0),
    fk.kinematics.ThreeMomentum(0.0, 0.0, 4.0),
    fk.kinematics.ThreeMomentum(0.0, 0.0, 6.0),
]
routed = bases[0].route(
    [fk.kinematics.ThreeMomentum(1.0, 2.0, 3.0)],
    external_spatial,
)
assert set(routed) == {edge.id for edge in json_diagram.edges}

cff = json_diagram.integrate_energy(method="cff")
assert len(cff) > 0
expression = cff.to_expression()
assert "Cross-free family" in external_metrics_snapshot(cff.render()).to_html()
assert "candidate orientations" in cff.report._repr_html_()

momentum = fk.kinematics.ThreeMomentum(3.0, 4.0, 0.0)
assert momentum.on_shell().components() == (5.0, 3.0, 4.0, 0.0)
assert r"\vec{p}" in momentum._repr_latex_()
assert r"p^\mu" in momentum.on_shell()._repr_latex_()
rotated = fk.kinematics.Rotation.quarter_turn(fk.kinematics.Axis.Z).apply_three(
    fk.kinematics.ThreeMomentum(1.0, 0.0, 0.0)
)
assert abs(rotated.px) < 1.0e-12
assert abs(rotated.py - 1.0) < 1.0e-12

clustered = fk.kinematics.JetDefinition.anti_kt(0.4).cluster([
    fk.FourMomentum(10.0, 10.0, 0.0, 0.0),
    fk.FourMomentum(5.0, 5.0, 0.0, 0.0),
])
assert len(clustered) == 1
assert clustered[0].constituent_indices == [0, 1]
assert next(iter(clustered)).momentum.components() == (15.0, 15.0, 0.0, 0.0)
assert "Clustered jets" in clustered._repr_html_()
assert "constituents" in clustered.jets[0]._repr_html_()
assert "_gammaloop" not in sys.modules
"#,
            )
            .unwrap();

            py.run(&code, Some(&locals), Some(&locals)).unwrap();
            let forwarding = CString::new(include_str!("../tests/native_forwarding.py")).unwrap();
            py.run(&forwarding, Some(&locals), Some(&locals)).unwrap();
            let expression = locals.get_item("expression").unwrap().unwrap();
            assert!(expression.is_instance_of::<TensorExpression>());
            assert_eq!(
                expression
                    .getattr("rank")
                    .unwrap()
                    .extract::<usize>()
                    .unwrap(),
                0
            );
        });
    }

    #[test]
    fn standalone_python_errors_keep_their_public_types_and_module_isolation() {
        Python::initialize();
        Python::attach(|py| {
            let module = registered_module(py);
            let locals = PyDict::new(py);
            locals.set_item("fk", &module).unwrap();
            let graph_module = PyModule::new(py, "symbolica.community.graph").unwrap();
            linnet_py::register(&graph_module).unwrap();
            locals.set_item("graph", &graph_module).unwrap();
            let code = CString::new(
                r#"
import sys

assert "_gammaloop" not in sys.modules

model = fk.Model.from_json(MODEL_JSON)

def assert_feynkit_error(error_type, operation):
    try:
        operation()
    except error_type as error:
        assert isinstance(error, fk.FeynkitError)
        assert type(error).__module__ == error_type.__module__
        assert error_type.__module__.startswith(fk.__name__ + ".")
    else:
        raise AssertionError(f"{error_type.__name__} was not raised")

assert_feynkit_error(fk.model.ModelError, lambda: fk.Model.from_json("{}"))
assert_feynkit_error(
    fk.diagram.GenerationError,
    lambda: model.process(["missing_particle"], []),
)
assert_feynkit_error(
    fk.diagram.DiagramError,
    lambda: fk.FeynmanDiagram.from_json(model, "{}"),
)
assert_feynkit_error(
    fk.kinematics.KinematicsError,
    lambda: fk.kinematics.Boost(fk.kinematics.ThreeMomentum(1.0, 0.0, 0.0)),
)


topology = fk.diagram.TopologyRules(max_vertices=3, bridges=graph.Bridges.one_pi_in_loops(),
    self_energies=fk.diagram.Veto.massless(), tadpoles=fk.diagram.Veto.massless(), snails=fk.diagram.Veto.massive(),
    fermion_loops=fk.diagram.Range.between(0,1), factorized_loops=fk.diagram.Range.between(0,1))
grouping_arguments = dict(
    numerical_sample_seed=7, number_of_numerical_samples=11,
    differentiate_particle_masses_only=False, fully_numerical_substitution=True,
    check_canonical_numerator=True, symmetric_polarizations=True,
)
assert not hasattr(fk, "GenerationOptions")
assert not hasattr(fk, "GenerationSettings")
amplitude = model.process(["scalar_0"],["scalar_0","scalar_0"])
restriction = fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"])
request = amplitude.amplitude(loops=fk.diagram.Loops.total(0), restrict=restriction, topology=topology, orders=fk.diagram.Orders().min("QCD",0))
assert request.generate().report.completed
for mode in ("none","identical","up_to_sign","up_to_scalar"):
    assert request.generate().build().group(fk.diagram.Grouping(mode,**grouping_arguments)).report.completed
# Contradictory constraints remain explicit empty requests, rather than clearing filters.
for empty_topology in (
    fk.diagram.TopologyRules(max_vertices=3, fermion_loops=fk.diagram.Range.between(2,1)),
    fk.diagram.TopologyRules(max_vertices=3, factorized_loops=fk.diagram.Range.between(2,1)),
):
    assert len(amplitude.amplitude(loops=fk.diagram.Loops.total(0),restrict=restriction,topology=empty_topology).generate()) == 0
for cuts in (
    fk.diagram.Cuts(blobs=fk.diagram.Range.between(0,1)), fk.diagram.Cuts(spectators=fk.diagram.Range.between(0,1)),
    fk.diagram.Cuts(amplitude=fk.diagram.CutAmplitude(orders=fk.diagram.Orders().min("QCD",0))),
    fk.diagram.Cuts(amplitude=fk.diagram.CutAmplitude(loops=fk.diagram.Range.between(0,1))),
):
    # Amplitude Process has no cuts argument; the typed request prevents this misuse.
    try:
        amplitude.amplitude(loops=fk.diagram.Loops.total(0),cuts=cuts)
    except TypeError:
        pass
    else:
        raise AssertionError("amplitude accepted cross-section cut options")
for loop_range in ((2,1),(0,None)):
    try:
        fk.diagram.Loops.total(loop_range)
    except ValueError:
        pass
    else:
        raise AssertionError("invalid loop range was accepted")
exact_orders = fk.diagram.Orders().exact("QCD",1)
exact = amplitude.amplitude(loops=fk.diagram.Loops.total(0),restrict=restriction,orders=exact_orders).generate().build()
ranged = amplitude.amplitude(loops=fk.diagram.Loops.total(0),restrict=restriction,orders=fk.diagram.Orders(plain={"QCD":fk.diagram.Range.between(1,1)})).generate().build()
assert len(exact) > 0
assert [d.id for d in exact] == [d.id for d in ranged]
assert [d.id for d in amplitude.amplitude(loops=fk.diagram.Loops.total(0),restrict=restriction,orders=exact_orders).generate().build()] == [d.id for d in exact]
assert len(amplitude.amplitude(loops=fk.diagram.Loops.total(0),restrict=restriction,orders=fk.diagram.Orders().exact("QCD",0)).generate()) == 0
assert len(amplitude.amplitude(loops=fk.diagram.Loops.total(0),restrict=restriction.exclude_particles(["scalar_0"])).generate()) == 0
assert len(amplitude.amplitude(loops=fk.diagram.Loops.total(0),restrict=restriction.exclude_vertices(["V_3_SCALAR_000"])).generate()) == 0
assert len(exact.select(fk.diagram.Selection(select=[exact[0]]))) == 1
assert len(exact.select(fk.diagram.Selection(veto=[d.id for d in exact]))) == 0
for make in (
    lambda: amplitude.amplitude(loops=fk.diagram.Loops.total(0),options=None),
    lambda: amplitude.amplitude(loops=fk.diagram.Loops.total(0),coupling_order={"QCD":0}),
    lambda: fk.diagram.Orders().exact("QCD",True),
    lambda: fk.diagram.Range.exact(True),
):
    try:
        make()
    except TypeError:
        pass
    else:
        raise AssertionError("invalid generation keyword/type was accepted")
assert_feynkit_error(fk.diagram.GenerationError,lambda: amplitude.amplitude(loops=fk.diagram.Loops.total(0),orders=fk.diagram.Orders().perturbative("QCD",1)))
token = fk.diagram.CancellationToken()
token.cancel()
assert not request.generate(run=fk.diagram.Run(cancellation=token)).report.completed
loop_topology=fk.diagram.TopologyRules(max_vertices=3,bridges=graph.Bridges.one_pi_in_loops(),self_energies=fk.diagram.Veto.all(),tadpoles=fk.diagram.Veto.all(),snails=fk.diagram.Veto.massless())
diagram = amplitude.amplitude(loops=fk.diagram.Loops.total(1),restrict=restriction,topology=loop_topology).generate().build()[0]
assert_feynkit_error(fk.energy.CffError,lambda:diagram.integrate_energy(method="cff",max_orientations=0))

assert "_gammaloop" not in sys.modules
"#,
            )
            .unwrap();
            locals
                .set_item("MODEL_JSON", NORMALIZED_SCALAR_MODEL)
                .unwrap();

            py.run(&code, Some(&locals), Some(&locals)).unwrap();
        });
    }
}
