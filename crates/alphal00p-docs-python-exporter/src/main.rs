//! Emit one pyo3-stub-gen inventory as a deterministic checked-in stub.
//!
//! FeynKit documents `symbolica.community.hepkit` as one component per module: the package
//! front door is `feynkit-community` and each domain submodule `<name>` is `hepkit-<name>`.

use std::env;
use std::error::Error;
use std::fs;
use std::path::PathBuf;

#[cfg(feature = "feynkit")]
use feynkit_py::{PACKAGE, SUBMODULES};
#[cfg(any(feature = "feynkit", feature = "linnet"))]
use pyo3::types::{PyAny, PyStringMethods as _, PyTypeMethods as _};
#[cfg(any(
    feature = "feynkit",
    feature = "gammaloop",
    feature = "vakint",
    feature = "linnet"
))]
use pyo3::types::{PyAnyMethods as _, PyDictMethods as _, PyModule, PyModuleMethods as _};
#[cfg(any(
    feature = "feynkit",
    feature = "gammaloop",
    feature = "vakint",
    feature = "linnet"
))]
use pyo3::{Bound, PyResult, Python};
use pyo3_stub_gen::StubInfo;
use pyo3_stub_gen::generate::Module;
#[cfg(any(
    feature = "feynkit",
    feature = "gammaloop",
    feature = "spenso",
    feature = "linnet",
    feature = "vakint"
))]
use std::collections::BTreeSet;
#[cfg(feature = "feynkit")]
use std::iter;

/// Exporter component of the `symbolica.community.hepkit` package front door.
#[cfg(feature = "feynkit")]
const HEPKIT_PACKAGE_COMPONENT: &str = "feynkit-community";

/// Component prefix of a HEPKit domain submodule; `hepkit-diagram` documents `diagram`.
#[cfg(feature = "feynkit")]
const HEPKIT_SUBMODULE_PREFIX: &str = "hepkit-";

/// One HEPKit module documented as its own exporter component.
#[cfg(feature = "feynkit")]
#[derive(Clone, Debug, PartialEq, Eq)]
struct HepkitComponent {
    /// Exporter component, which is also the `docs/api/python/<id>.pyi` stem.
    id: String,
    /// Qualified Python module, such as `symbolica.community.hepkit.diagram`.
    module: String,
}

/// The HEPKit package component followed by one component per domain submodule.
///
/// All of them render from the single inventory gathered by `feynkit_py::stub_info`.
#[cfg(feature = "feynkit")]
fn hepkit_components() -> impl Iterator<Item = HepkitComponent> {
    let package = HepkitComponent {
        id: HEPKIT_PACKAGE_COMPONENT.to_owned(),
        module: PACKAGE.to_owned(),
    };
    let submodules = SUBMODULES.iter().map(|submodule| HepkitComponent {
        id: format!("{HEPKIT_SUBMODULE_PREFIX}{}", submodule.name),
        module: submodule.qualified_name(),
    });
    iter::once(package).chain(submodules)
}

/// Qualified module of a HEPKit exporter component, or `None` for any other component.
#[cfg(feature = "feynkit")]
fn hepkit_module(component: &str) -> Option<String> {
    hepkit_components().find_map(|hepkit| (hepkit.id == component).then_some(hepkit.module))
}

/// Whether `module_name` is the HEPKit package or one of its domain submodules.
///
/// Separately registered extensions below the package, such as Vakint, are not.
#[cfg(feature = "feynkit")]
fn is_hepkit_module(module_name: &str) -> bool {
    hepkit_components().any(|hepkit| hepkit.module == module_name)
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut arguments = env::args().skip(1);
    let component = arguments
        .next()
        .ok_or("usage: alphal00p-docs-python-exporter <component> <output.pyi>")?;
    let output = PathBuf::from(
        arguments
            .next()
            .ok_or("usage: alphal00p-docs-python-exporter <component> <output.pyi>")?,
    );
    let check = match arguments.next().as_deref() {
        None => false,
        Some("--check") => true,
        Some(_) => return Err("the optional third argument must be --check".into()),
    };
    if arguments.next().is_some() {
        return Err("expected a component, output, and optional --check".into());
    }

    let (module_name, stub_info) = gather(&component)?;
    let module = stub_info
        .modules
        .get(&module_name)
        .ok_or_else(|| format!("{component} inventory has no module {module_name}"))?;
    #[cfg(any(feature = "feynkit", feature = "gammaloop", feature = "linnet"))]
    if validates_runtime_surface(&component) {
        validate_runtime_stub_surface(&module_name, module)?;
    }
    #[cfg(feature = "spenso")]
    if component == "spynso3" {
        validate_spenso_stub_surface(module)?;
    }
    #[cfg(feature = "vakint")]
    if component == "vakint-community" {
        validate_vakint_stub_surface(module)?;
    }
    if let Some(parent) = output.parent() {
        fs::create_dir_all(parent)?;
    }
    let normalized = normalize_stub(&render(&component, module)?);
    if check {
        if fs::read_to_string(&output)? != normalized {
            return Err(format!(
                "generated Python stub drifted: {}; regenerate the checked-in stub",
                output.display()
            )
            .into());
        }
    } else {
        fs::write(output, normalized)?;
    }
    Ok(())
}

/// Whether a component's stub is compared with the names its runtime registration installs.
#[cfg(any(feature = "feynkit", feature = "gammaloop", feature = "linnet"))]
fn validates_runtime_surface(component: &str) -> bool {
    #[cfg(feature = "feynkit")]
    if hepkit_module(component).is_some() {
        return true;
    }
    matches!(component, "gammaloop-python" | "linnet-graph")
}

/// Compare the public names of a stub module with those its runtime registration installs.
///
/// Linnet is checked against the declarations of its rendered stub. HEPKit modules combine the
/// inventory's local declarations with the explicit `X as X` re-exports of the rendered stub:
/// the package re-exports its submodules and their entry points, and `diagram` re-exports the
/// shared Linnet `Bridges` and `Classes` classes.
#[cfg(any(feature = "feynkit", feature = "gammaloop", feature = "linnet"))]
fn validate_runtime_stub_surface(module_name: &str, module: &Module) -> Result<(), Box<dyn Error>> {
    let runtime = Python::attach(|py| {
        runtime_module(py, module_name).and_then(|registered| public_module_names(&registered))
    })?;
    let stub = match module_name {
        // Validate the shipped names, including macro-generated declarations.
        #[cfg(feature = "linnet")]
        "symbolica.community.graph" => rendered_declarations(&linnet_py::canonical_stub(module)?)?,
        #[cfg(feature = "gammaloop")]
        "gammaloop._gammaloop" => stub_names(module),
        #[cfg(feature = "feynkit")]
        name if is_hepkit_module(name) => {
            let mut names = stub_names(module);
            names.extend(explicit_reexports(&feynkit_py::stub_source(module))?);
            names
        }
        _ => unreachable!("component has no runtime stub validator"),
    };
    if stub == runtime {
        return Ok(());
    }
    Err(format!(
        "{module_name} StubInfo does not match runtime registration: missing {:?}; unreachable {:?}",
        runtime.difference(&stub).collect::<Vec<_>>(),
        stub.difference(&runtime).collect::<Vec<_>>()
    )
    .into())
}

/// Register a component's runtime surface into a fresh module named `module_name`.
#[cfg(any(feature = "feynkit", feature = "gammaloop", feature = "linnet"))]
fn runtime_module<'py>(py: Python<'py>, module_name: &str) -> PyResult<Bound<'py, PyModule>> {
    match module_name {
        #[cfg(feature = "linnet")]
        "symbolica.community.graph" => {
            let module = PyModule::new(py, module_name)?;
            linnet_py::register(&module)?;
            Ok(module)
        }
        #[cfg(feature = "gammaloop")]
        "gammaloop._gammaloop" => {
            let module = PyModule::new(py, module_name)?;
            gammaloop_api::python::register_python_api_for_docs(&module)?;
            Ok(module)
        }
        #[cfg(feature = "feynkit")]
        name if is_hepkit_module(name) => hepkit_runtime_module(py, name),
        _ => unreachable!("component has no runtime stub validator"),
    }
}

/// Register HEPKit into a fresh package and return the package or its submodule `module_name`.
///
/// Submodules exist only as attributes of a registered package, so every HEPKit module is
/// validated through the same registration that the installed package performs.
#[cfg(feature = "feynkit")]
fn hepkit_runtime_module<'py>(
    py: Python<'py>,
    module_name: &str,
) -> PyResult<Bound<'py, PyModule>> {
    let package = PyModule::new(py, PACKAGE)?;
    feynkit_py::initialize_feynkit(&package)?;
    match module_name
        .strip_prefix(PACKAGE)
        .and_then(|name| name.strip_prefix('.'))
    {
        Some(submodule) => Ok(package.getattr(submodule)?.cast_into::<PyModule>()?),
        None => Ok(package),
    }
}

/// Top-level statements of a rendered stub with their `ast` node type names.
#[cfg(any(feature = "feynkit", feature = "linnet"))]
fn stub_statements<'py>(
    py: Python<'py>,
    source: &str,
) -> PyResult<Vec<(String, Bound<'py, PyAny>)>> {
    py.import("ast")?
        .call_method1("parse", (source,))?
        .getattr("body")?
        .try_iter()?
        .map(|node| {
            let node = node?;
            let kind = node.get_type().name()?.to_str()?.to_owned();
            Ok((kind, node))
        })
        .collect()
}

/// Public class, function and annotated-variable declarations of a rendered stub.
#[cfg(feature = "linnet")]
fn rendered_declarations(source: &str) -> PyResult<BTreeSet<String>> {
    Python::attach(|py| {
        let mut names = BTreeSet::new();
        for (kind, node) in stub_statements(py, source)? {
            let name: String = match kind.as_str() {
                "ClassDef" | "FunctionDef" => node.getattr("name")?.extract()?,
                "AnnAssign" => node.getattr("target")?.getattr("id")?.extract()?,
                _ => continue,
            };
            if !name.starts_with('_') {
                names.insert(name);
            }
        }
        Ok(names)
    })
}

/// Public names that a rendered stub re-exports as `from module import X as X`.
///
/// Type checkers treat only this same-name alias form as a re-export from a stub.
#[cfg(feature = "feynkit")]
fn explicit_reexports(source: &str) -> PyResult<BTreeSet<String>> {
    Python::attach(|py| {
        let mut names = BTreeSet::new();
        for (kind, node) in stub_statements(py, source)? {
            if kind != "ImportFrom" {
                continue;
            }
            for alias in node.getattr("names")?.try_iter()? {
                let alias = alias?;
                let name: String = alias.getattr("name")?.extract()?;
                let asname: Option<String> = alias.getattr("asname")?.extract()?;
                if !name.starts_with('_') && asname.as_deref() == Some(name.as_str()) {
                    names.insert(name);
                }
            }
        }
        Ok(names)
    })
}

/// Trim trailing whitespace from every line and end the stub with exactly one newline.
fn normalize_stub(rendered: &str) -> String {
    let mut normalized = rendered
        .trim_end()
        .lines()
        .map(str::trim_end)
        .collect::<Vec<_>>()
        .join("\n");
    normalized.push('\n');
    normalized
}

fn render(component: &str, module: &Module) -> Result<String, Box<dyn Error>> {
    #[cfg(feature = "feynkit")]
    if hepkit_module(component).is_some() {
        return Ok(feynkit_py::stub_source(module));
    }
    match component {
        #[cfg(feature = "spenso")]
        "spynso3" => Ok(spynso3::SpensoModule::stub_source(module)),
        #[cfg(feature = "linnet")]
        "linnet-graph" => Ok(linnet_py::canonical_stub(module)?),
        _ => Ok(module.to_string()),
    }
}

#[cfg(feature = "spenso")]
fn validate_spenso_stub_surface(module: &Module) -> Result<(), Box<dyn Error>> {
    let surface = &spynso3::PYTHON_STUB_SURFACE;
    let expected = surface
        .registered
        .iter()
        .chain(surface.returned_opaque)
        .copied()
        .collect::<BTreeSet<_>>();
    let actual = stub_names(module);
    let expected = expected
        .into_iter()
        .map(str::to_owned)
        .collect::<BTreeSet<_>>();

    let missing = expected.difference(&actual).cloned().collect::<Vec<_>>();
    let unreachable = actual.difference(&expected).cloned().collect::<Vec<_>>();
    if missing.is_empty() && unreachable.is_empty() {
        return Ok(());
    }

    Err(format!(
        "Spenso StubInfo does not match the community-module surface: missing {missing:?}; unreachable {unreachable:?}"
    )
    .into())
}

#[cfg(feature = "vakint")]
fn validate_vakint_stub_surface(module: &Module) -> Result<(), Box<dyn Error>> {
    use symbolica::api::python::SymbolicaCommunityModule;

    let expected = vakint::symbolica_community_module::PYTHON_STUB_SURFACE
        .iter()
        .map(|name| (*name).to_owned())
        .collect::<BTreeSet<_>>();
    let runtime = Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit.vakint")?;
        vakint::symbolica_community_module::VakintWrapper::register_module(&module)?;
        public_module_names(&module)
    })?;
    validate_exact_surface("Vakint", &expected, &stub_names(module), &runtime)
}

#[cfg(any(
    feature = "feynkit",
    feature = "gammaloop",
    feature = "spenso",
    feature = "vakint"
))]
fn stub_names(module: &Module) -> BTreeSet<String> {
    module
        .class
        .values()
        .map(|class| class.name.to_owned())
        .chain(module.enum_.values().map(|enum_| enum_.name.to_owned()))
        .chain(module.function.keys().map(|name| (*name).to_owned()))
        .chain(
            module
                .variables
                .values()
                // Private typing helpers describe annotations, not runtime exports.
                .filter(|variable| {
                    !(variable.name.starts_with('_')
                        && matches!(
                            variable.type_.name.as_str(),
                            "typing.TypeAlias" | "typing.TypeVar"
                        ))
                })
                .map(|variable| variable.name.to_owned()),
        )
        .collect()
}

#[cfg(any(
    feature = "feynkit",
    feature = "gammaloop",
    feature = "vakint",
    feature = "linnet"
))]
fn public_module_names(module: &Bound<'_, PyModule>) -> PyResult<BTreeSet<String>> {
    module
        .dict()
        .iter()
        .filter_map(|(name, _)| name.extract::<String>().ok())
        .filter(|name| !name.starts_with('_'))
        .map(Ok)
        .collect()
}

#[cfg(feature = "vakint")]
fn validate_exact_surface(
    product: &str,
    expected: &BTreeSet<String>,
    stub: &BTreeSet<String>,
    runtime: &BTreeSet<String>,
) -> Result<(), Box<dyn Error>> {
    if stub == expected && runtime == expected {
        return Ok(());
    }
    Err(format!(
        "{product} Python surface mismatch: declared {expected:?}; StubInfo {stub:?}; registered {runtime:?}"
    )
    .into())
}

/// Gather the stub inventory of `component` and name the module it documents.
fn gather(component: &str) -> Result<(String, StubInfo), Box<dyn Error>> {
    #[cfg(feature = "feynkit")]
    if let Some(module_name) = hepkit_module(component) {
        return Ok((
            module_name,
            scope_symbolica_floats(feynkit_py::stub_info()?),
        ));
    }
    let gathered: Result<(&str, StubInfo), Box<dyn Error>> = match component {
        #[cfg(feature = "gammaloop")]
        "gammaloop-python" => {
            let mut stub_info = gammaloop_api::python::stub_info()?;
            let module = stub_info
                .modules
                .get_mut("gammaloop._gammaloop")
                .ok_or("GammaLoop inventory has no extension module")?;
            // pyo3-stub-gen 0.17.2 emits `other` as keyword-capable for derived
            // equality, but PyO3 exposes the native slot as `(self, value, /)`.
            for name in ["LinearEnergyExpression", "ResidueMapKey"] {
                let class = module
                    .class
                    .values_mut()
                    .find(|class| class.name == name)
                    .ok_or_else(|| format!("GammaLoop inventory has no {name}"))?;
                let methods = class
                    .methods
                    .get_mut("__eq__")
                    .ok_or_else(|| format!("{name} inventory has no derived equality"))?;
                let [method] = methods.as_mut_slice() else {
                    return Err(format!("{name} must have one derived equality method").into());
                };
                if method.parameters.positional_only.len()
                    + method.parameters.positional_or_keyword.len()
                    != 1
                {
                    return Err(format!("{name} derived equality must have one argument").into());
                }
                for parameter in &mut method.parameters.positional_or_keyword {
                    parameter.name = "value";
                    parameter.kind = pyo3_stub_gen::type_info::ParameterKind::PositionalOnly;
                }
                method
                    .parameters
                    .positional_only
                    .append(&mut method.parameters.positional_or_keyword);
            }
            Ok(("gammaloop._gammaloop", stub_info))
        }
        #[cfg(feature = "linnet")]
        "linnet-graph" => Ok(("symbolica.community.graph", linnet_py::stub_info()?)),
        #[cfg(feature = "spenso")]
        "spynso3" => Ok(("symbolica.community.tensor", spynso3::stub_info()?)),
        #[cfg(feature = "vakint")]
        "vakint-community" => Ok(("symbolica.community.hepkit.vakint", vakint::stub_info()?)),
        _ => Err(format!(
            "component {component} is not enabled; select its matching Cargo feature"
        )
        .into()),
    };
    let (module_name, stub_info) = gathered?;
    #[cfg(any(
        feature = "linnet",
        feature = "spenso",
        feature = "feynkit",
        feature = "gammaloop",
        feature = "vakint"
    ))]
    let stub_info = scope_symbolica_floats(stub_info);
    Ok((module_name.to_owned(), stub_info))
}

#[cfg(any(
    feature = "linnet",
    feature = "spenso",
    feature = "feynkit",
    feature = "gammaloop",
    feature = "vakint"
))]
fn scope_symbolica_floats(mut stub_info: StubInfo) -> StubInfo {
    use std::any::TypeId;
    use symbolica::domains::float::{PythonComplexFloat, PythonFloat};

    // Numerica leaves these two classes unscoped in its stub inventory.
    // They belong to Symbolica, even when another product gathers first.
    // Their metadata may be enabled alongside GammaLoop's standalone f64 API.
    let float_types = [
        TypeId::of::<PythonFloat>(),
        TypeId::of::<PythonComplexFloat>(),
    ];
    let mut floats = Vec::new();
    for (name, module) in &mut stub_info.modules {
        if name != "symbolica" {
            for type_id in float_types {
                if let Some(class) = module.class.remove(&type_id) {
                    floats.push((type_id, class));
                }
            }
        }
    }
    if !floats.is_empty() {
        let module = stub_info
            .modules
            .entry("symbolica".to_owned())
            .or_insert_with(|| Module {
                name: "symbolica".to_owned(),
                default_module_name: "symbolica".to_owned(),
                ..Default::default()
            });
        module.default_module_name = "symbolica".to_owned();
        module.class.extend(floats);
    }
    stub_info
}

#[cfg(test)]
mod tests {
    #[cfg(any(feature = "gammaloop", feature = "linnet"))]
    use std::ffi::CString;
    use std::fs;
    use std::path::PathBuf;

    #[cfg(feature = "feynkit")]
    use pyo3_stub_gen::TypeInfo;
    #[cfg(feature = "feynkit")]
    use pyo3_stub_gen::generate::VariableDef;

    #[cfg(feature = "gammaloop")]
    const GAMMALOOP_STUB: &str = include_str!("../../../docs/api/python/gammaloop-python.pyi");

    /// Checked-in documentation stub of every HEPKit component, in documentation order.
    #[cfg(feature = "feynkit")]
    const HEPKIT_DOCS_STUBS: [(&str, &str); 10] = [
        (
            "feynkit-community",
            include_str!("../../../docs/api/python/feynkit-community.pyi"),
        ),
        (
            "hepkit-model",
            include_str!("../../../docs/api/python/hepkit-model.pyi"),
        ),
        (
            "hepkit-ufo",
            include_str!("../../../docs/api/python/hepkit-ufo.pyi"),
        ),
        (
            "hepkit-diagram",
            include_str!("../../../docs/api/python/hepkit-diagram.pyi"),
        ),
        (
            "hepkit-amplitude",
            include_str!("../../../docs/api/python/hepkit-amplitude.pyi"),
        ),
        (
            "hepkit-kinematics",
            include_str!("../../../docs/api/python/hepkit-kinematics.pyi"),
        ),
        (
            "hepkit-observables",
            include_str!("../../../docs/api/python/hepkit-observables.pyi"),
        ),
        (
            "hepkit-energy",
            include_str!("../../../docs/api/python/hepkit-energy.pyi"),
        ),
        (
            "hepkit-integrals",
            include_str!("../../../docs/api/python/hepkit-integrals.pyi"),
        ),
        (
            "hepkit-tensor",
            include_str!("../../../docs/api/python/hepkit-tensor.pyi"),
        ),
    ];

    /// Module-level bindings that exercise both rendered-name selections.
    #[cfg(any(feature = "feynkit", feature = "linnet"))]
    const RENDERED_NAMES_STUB: &str = "\
import builtins
from typing import overload
from . import model as model
from .diagram import Process as Process, FeynmanDiagram
from symbolica.community.graph import Bridges as Bridges, Graph as _Graph, _Hidden as _Hidden
class Symbols: ...
class _DiagramExplorer: ...
def helper() -> None: ...
CONSTANT: int
";

    #[cfg(feature = "linnet")]
    #[test]
    fn rendered_declarations_ignore_imports_and_private_names() {
        let names = super::rendered_declarations(RENDERED_NAMES_STUB).unwrap();
        assert_eq!(
            names.into_iter().collect::<Vec<_>>(),
            ["CONSTANT", "Symbols", "helper"]
        );
    }

    #[cfg(feature = "feynkit")]
    #[test]
    fn explicit_reexports_require_same_name_public_aliases() {
        let names = super::explicit_reexports(RENDERED_NAMES_STUB).unwrap();
        assert_eq!(
            names.into_iter().collect::<Vec<_>>(),
            ["Bridges", "Process", "model"]
        );
    }

    #[cfg(feature = "feynkit")]
    #[test]
    fn hepkit_components_name_the_package_and_each_submodule() {
        let components = super::hepkit_components()
            .map(|component| component.id)
            .collect::<Vec<_>>();
        assert_eq!(
            components,
            HEPKIT_DOCS_STUBS.map(|(component, _)| component)
        );
        assert_eq!(
            super::hepkit_module("feynkit-community").as_deref(),
            Some("symbolica.community.hepkit")
        );
        assert_eq!(
            super::hepkit_module("hepkit-diagram").as_deref(),
            Some("symbolica.community.hepkit.diagram")
        );
        for other in [
            "hepkit-",
            "hepkit-vakint",
            "vakint-community",
            "linnet-graph",
        ] {
            assert_eq!(super::hepkit_module(other), None, "{other}");
        }
        // Vakint registers its own extension below the package; it is not a domain submodule.
        assert!(!super::is_hepkit_module(
            "symbolica.community.hepkit.vakint"
        ));
        assert!(super::validates_runtime_surface("hepkit-tensor"));
    }

    #[cfg(feature = "feynkit")]
    #[test]
    fn hepkit_stubs_track_runtime_registration_and_checked_in_docs() {
        let (package, info) = super::gather("feynkit-community").unwrap();
        assert_eq!(package, feynkit_py::PACKAGE);
        for (component, checked_in) in HEPKIT_DOCS_STUBS {
            let module_name = super::hepkit_module(component).unwrap();
            let module = info
                .modules
                .get(&module_name)
                .unwrap_or_else(|| panic!("{component} has no {module_name} inventory"));
            super::validate_runtime_stub_surface(&module_name, module)
                .unwrap_or_else(|error| panic!("{component}: {error}"));
            let rendered = super::normalize_stub(&super::render(component, module).unwrap());
            assert!(
                rendered == checked_in,
                "{component} drifted from docs/api/python/{component}.pyi; regenerate it"
            );
        }

        let source = super::render("feynkit-community", &info.modules[&package]).unwrap();
        let reexports = super::explicit_reexports(&source).unwrap();
        for name in [
            "model",
            "diagram",
            "tensor",
            "Model",
            "Process",
            "FeynmanDiagram",
            "TensorReducer",
        ] {
            assert!(
                reexports.contains(name),
                "package does not re-export {name}"
            );
        }
        let diagram = super::hepkit_module("hepkit-diagram").unwrap();
        let source = super::render("hepkit-diagram", &info.modules[&diagram]).unwrap();
        let reexports = super::explicit_reexports(&source).unwrap();
        assert_eq!(
            reexports.into_iter().collect::<Vec<_>>(),
            ["Bridges", "Classes"]
        );
    }

    #[cfg(feature = "feynkit")]
    #[test]
    fn hepkit_validation_reports_missing_and_unreachable_names() {
        let (package, info) = super::gather("feynkit-community").unwrap();
        let mut without_symbols = info.modules[&package].clone();
        without_symbols
            .class
            .retain(|_, class| class.name != "Symbols");
        let error = super::validate_runtime_stub_surface(&package, &without_symbols)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("missing [\"Symbols\"]; unreachable []"),
            "{error}"
        );

        let diagram = super::hepkit_module("hepkit-diagram").unwrap();
        let mut with_phantom = info.modules[&diagram].clone();
        with_phantom.variables.insert(
            "phantom",
            VariableDef {
                name: "phantom",
                type_: TypeInfo::builtin("int"),
                default: None,
            },
        );
        let error = super::validate_runtime_stub_surface(&diagram, &with_phantom)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("missing []; unreachable [\"phantom\"]"),
            "{error}"
        );
    }

    #[cfg(feature = "gammaloop")]
    const GAMMALOOP_RUNTIME_VALIDATOR: &str = r#"
import ast
import inspect

_EMPTY = inspect.Parameter.empty
_PROTOCOL_SLOT_ONLY = {"__getattr__"}


def _fail(message):
    raise AssertionError(message)


def _stub_parameters(function, drop_receiver=False):
    arguments = function.args
    positional = [
        (argument, inspect.Parameter.POSITIONAL_ONLY)
        for argument in arguments.posonlyargs
    ] + [
        (argument, inspect.Parameter.POSITIONAL_OR_KEYWORD)
        for argument in arguments.args
    ]
    defaults = [None] * (len(positional) - len(arguments.defaults)) + list(arguments.defaults)
    parameters = []
    for (argument, kind), default in zip(positional, defaults):
        parameters.append((argument.arg, kind, default))
    if arguments.vararg is not None:
        parameters.append((arguments.vararg.arg, inspect.Parameter.VAR_POSITIONAL, None))
    parameters.extend(
        (argument.arg, inspect.Parameter.KEYWORD_ONLY, default)
        for argument, default in zip(arguments.kwonlyargs, arguments.kw_defaults)
    )
    if arguments.kwarg is not None:
        parameters.append((arguments.kwarg.arg, inspect.Parameter.VAR_KEYWORD, None))
    if drop_receiver and parameters and parameters[0][0] in {"self", "cls"}:
        parameters.pop(0)
    return parameters


def _runtime_parameters(callable_, drop_receiver=False):
    try:
        parameters = list(inspect.signature(callable_).parameters.values())
    except (TypeError, ValueError) as error:
        _fail(f"cannot inspect {callable_!r}: {error}")
    if drop_receiver and parameters and parameters[0].name in {"self", "cls"}:
        parameters.pop(0)
    return parameters


def _literal_default(node):
    if node is None:
        return _EMPTY
    if isinstance(node, ast.Constant) and node.value is Ellipsis:
        return Ellipsis
    try:
        return ast.literal_eval(node)
    except (TypeError, ValueError):
        return Ellipsis


def _check_signature(label, stub_function, runtime_callable, drop_receiver=False):
    expected = _stub_parameters(stub_function, drop_receiver)
    actual = _runtime_parameters(runtime_callable, drop_receiver)
    expected_shape = [(name, kind) for name, kind, _ in expected]
    actual_shape = [(parameter.name, parameter.kind) for parameter in actual]
    if actual_shape != expected_shape:
        _fail(f"{label} parameters differ: stub {expected_shape!r}; runtime {actual_shape!r}")
    for (name, _, stub_default), parameter in zip(expected, actual):
        expected_default = _literal_default(stub_default)
        runtime_default = parameter.default
        if (expected_default is _EMPTY) != (runtime_default is _EMPTY):
            _fail(
                f"{label}.{name} required/default status differs: "
                f"stub {expected_default!r}; runtime {runtime_default!r}"
            )
        if (
            expected_default is not _EMPTY
            and expected_default is not Ellipsis
            and runtime_default is not Ellipsis
            and runtime_default != expected_default
        ):
            _fail(
                f"{label}.{name} default differs: "
                f"stub {expected_default!r}; runtime {runtime_default!r}"
            )


def _stub_exports(tree):
    for statement in tree.body:
        if isinstance(statement, (ast.Assign, ast.AnnAssign)):
            targets = statement.targets if isinstance(statement, ast.Assign) else [statement.target]
            if any(isinstance(target, ast.Name) and target.id == "__all__" for target in targets):
                return set(ast.literal_eval(statement.value))
    return {
        statement.name
        for statement in tree.body
        if isinstance(statement, (ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef))
    }


def _check_class(stub_class, runtime_class):
    expected_members = {
        statement.target.id
        for statement in stub_class.body
        if isinstance(statement, ast.AnnAssign) and isinstance(statement.target, ast.Name)
    }
    expected_members.update(
        target.id
        for statement in stub_class.body
        if isinstance(statement, ast.Assign)
        for target in statement.targets
        if isinstance(target, ast.Name)
    )
    callables = {}
    for statement in stub_class.body:
        if not isinstance(statement, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        if any(
            isinstance(decorator, ast.Attribute) and decorator.attr == "setter"
            for decorator in statement.decorator_list
        ):
            expected_members.add(statement.name)
            continue
        callables[statement.name] = statement
    expected_members.update(callables)
    expected_runtime_members = expected_members - _PROTOCOL_SLOT_ONLY
    runtime_members = {
        name
        for name in vars(runtime_class)
        if not name.startswith("_") or name in expected_runtime_members
    }
    if runtime_members != expected_runtime_members:
        _fail(
            f"{stub_class.name} members differ: "
            f"missing {sorted(expected_runtime_members - runtime_members)!r}; "
            f"undocumented {sorted(runtime_members - expected_runtime_members)!r}"
        )
    for name, stub_function in callables.items():
        if name in _PROTOCOL_SLOT_ONLY:
            continue
        decorators = {
            decorator.id
            for decorator in stub_function.decorator_list
            if isinstance(decorator, ast.Name)
        }
        if "property" in decorators:
            if callable(getattr(runtime_class, name)):
                _fail(f"{stub_class.name}.{name} is documented as a property but is callable")
            continue
        if name == "__new__":
            runtime_callable = runtime_class
        else:
            runtime_callable = getattr(runtime_class, name)
        _check_signature(
            f"{stub_class.name}.{name}",
            stub_function,
            runtime_callable,
            drop_receiver=True,
        )


def validate(runtime_module, stub_source):
    tree = ast.parse(stub_source, filename="gammaloop-python.pyi", mode="exec")
    declarations = {
        statement.name: statement
        for statement in tree.body
        if isinstance(statement, (ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef))
    }
    expected_exports = _stub_exports(tree)
    runtime_exports = {name for name in vars(runtime_module) if not name.startswith("_")}
    if runtime_exports != expected_exports:
        _fail(
            "GammaLoop module exports differ: "
            f"missing {sorted(expected_exports - runtime_exports)!r}; "
            f"undocumented {sorted(runtime_exports - expected_exports)!r}"
        )
    if set(declarations) != expected_exports:
        _fail(
            "GammaLoop stub declarations and __all__ differ: "
            f"missing {sorted(expected_exports - set(declarations))!r}; "
            f"unexported {sorted(set(declarations) - expected_exports)!r}"
        )
    for name in sorted(expected_exports):
        stub_declaration = declarations[name]
        runtime_declaration = getattr(runtime_module, name)
        if isinstance(stub_declaration, ast.ClassDef):
            if not isinstance(runtime_declaration, type):
                _fail(f"{name} is documented as a class but runtime exposes {runtime_declaration!r}")
            _check_class(stub_declaration, runtime_declaration)
        else:
            if not callable(runtime_declaration):
                _fail(f"{name} is documented as callable but runtime exposes {runtime_declaration!r}")
            _check_signature(name, stub_declaration, runtime_declaration)
"#;

    #[cfg(feature = "linnet")]
    #[test]
    fn linnet_package_and_docs_share_the_typed_stub_info_surface() {
        let (module_name, info) = super::gather("linnet-graph").unwrap();
        let module = info.modules.get(&module_name).unwrap();
        let canonical = linnet_py::canonical_stub(module).unwrap();
        assert_eq!(
            canonical,
            include_str!("../../linnet-py/python/symbolica/community/graph/__init__.pyi")
        );
        for declaration in [
            "_NativeValue: typing.TypeAlias = (",
            "def __new__(cls, *, encode_node: typing.Callable[[NodeValue], DotVertexData]",
            "def build(*items: _GraphItem, name: _OptionalString = None",
            "def map(self, *, node: typing.Callable[[Node], typing.Any] | None = None",
            "def render(self, *, config: RenderSettings | None = None)",
            "node_outset: _AutoNumber = ...",
            "_Padding: typing.TypeAlias = builtins.int | builtins.float | _NativeArray | _NativeDict | Insets",
            "def call(self, *args: _NativeValue, **kwargs: _NativeValue) -> TypstCall",
        ] {
            assert!(canonical.contains(declaration), "missing `{declaration}`");
        }
        for legacy_or_broad in ["**kwargs: typing.Any", "**drawing", "slf:"] {
            assert!(
                !canonical.contains(legacy_or_broad),
                "unexpected `{legacy_or_broad}`"
            );
        }
        assert_eq!(canonical.matches("def anchor(self)").count(), 1);
    }

    /// Python validator for the NumPy docstring contract of a rendered stub.
    ///
    /// `problems(source)` returns one message per public class or member without a
    /// docstring, per signature parameter missing from its own `Parameters` entry, per
    /// docstring with more than one `Parameters` section, and per grouped (`a, b : ...`) or
    /// cross-reference (`see ...`, `Further ...`) entry. Only the implicit first parameter is
    /// exempt: `self` of instance methods and `cls` of class methods and `__new__`; module
    /// functions and static methods document every parameter. Properties and setters need a
    /// docstring but no `Parameters` section.
    #[cfg(feature = "linnet")]
    const NUMPY_DOCSTRING_VALIDATOR: &str = r#"
import ast
import re

_SECTION = re.compile(r"^([A-Z][A-Za-z ]*)\n-+$", re.M)
_ENTRY = re.compile(r"^(?P<names>\*{0,2}\w+(?:\s*,\s*\*{0,2}\w+)*)\s*:\s*(?P<type>.*)$")
_SHORTCUT = re.compile(r"^(see|further)\b", re.I)
_CONSTRUCTORS = {"__init__", "__new__"}


def _parameters_sections(doc):
    marks = list(_SECTION.finditer(doc))
    sections = []
    for index, mark in enumerate(marks):
        if mark.group(1) == "Parameters":
            end = marks[index + 1].start() if index + 1 < len(marks) else len(doc)
            sections.append(doc[mark.end() : end])
    return sections


def _checked_parameters_sections(where, doc, problems):
    marks = list(_SECTION.finditer(doc))
    sections = []
    first_params = None
    example_positions = []
    for index, mark in enumerate(marks):
        heading = mark.group(1)
        if heading == "Parameters":
            if first_params is None:
                first_params = mark.start()
            end = marks[index + 1].start() if index + 1 < len(marks) else len(doc)
            sections.append(doc[mark.end() : end])
        elif heading in ("Examples", "Example"):
            example_positions.append(mark.start())
    if len(sections) > 1:
        problems.append(f"{where}: {len(sections)} Parameters sections")
    if first_params is not None and any(pos > first_params for pos in example_positions):
        problems.append(f"{where}: Parameters section appears before Examples section")
    return sections


def _implicit_parameter(function):
    decorators = {
        decorator.id for decorator in function.decorator_list if isinstance(decorator, ast.Name)
    }
    if "staticmethod" in decorators:
        return None
    if "classmethod" in decorators or function.name == "__new__":
        return "cls"
    return "self"


def _entries(where, section, problems):
    entries = []
    for line in section.strip("\n").splitlines():
        if not line.strip():
            continue
        if line.startswith(" "):
            if not entries:
                problems.append(f"{where}: description before the first parameter")
            else:
                entries[-1][2].append(line.strip())
            continue
        entry = _ENTRY.match(line)
        if entry is None:
            problems.append(f"{where}: unparsable parameter line {line!r}")
            continue
        entries.append((entry.group("names"), entry.group("type").strip(), []))
    return entries


def _check_function(where, function, problems, implicit=None):
    setter = any(
        isinstance(decorator, ast.Attribute) and decorator.attr == "setter"
        for decorator in function.decorator_list
    )
    is_property = setter or any(
        isinstance(decorator, ast.Name) and decorator.id == "property"
        for decorator in function.decorator_list
    )
    where = f"{where}{' setter' if setter else ''}"
    doc = ast.get_docstring(function)
    if not doc:
        problems.append(f"{where}: missing docstring")
        return
    sections = _checked_parameters_sections(where, doc, problems)
    if is_property:
        return
    arguments = function.args
    positional = arguments.posonlyargs + arguments.args
    if implicit is not None and positional and positional[0].arg == implicit:
        positional = positional[1:]
    expected = [argument.arg for argument in positional + arguments.kwonlyargs]
    expected += [argument.arg for argument in (arguments.vararg, arguments.kwarg) if argument]
    documented = []
    for section in sections:
        for names, annotation, description in _entries(where, section, problems):
            if "," in names:
                problems.append(f"{where}: grouped parameter entry {names!r}")
            if _SHORTCUT.match(annotation) or (description and _SHORTCUT.match(description[0])):
                problems.append(f"{where}: parameter {names!r} defers to another entry")
            if not annotation or not description:
                problems.append(f"{where}: parameter {names!r} needs a type and description")
            documented += [name.strip().lstrip("*") for name in names.split(",")]
    for name in expected:
        if name not in documented:
            problems.append(f"{where}: parameter {name!r} is not documented")
    for name in documented:
        if name not in expected:
            problems.append(f"{where}: documents unknown parameter {name!r}")
    if len(set(documented)) != len(documented):
        problems.append(f"{where}: duplicate parameter entries")


def problems(source):
    problems = []
    for node in ast.parse(source).body:
        if isinstance(node, ast.FunctionDef) and not node.name.startswith("_"):
            _check_function(node.name, node, problems)
        if not isinstance(node, ast.ClassDef) or node.name.startswith("_"):
            continue
        doc = ast.get_docstring(node)
        if not doc:
            problems.append(f"{node.name}: missing class docstring")
        else:
            _checked_parameters_sections(node.name, doc, problems)
        for member in node.body:
            if isinstance(member, ast.FunctionDef) and (
                not member.name.startswith("_") or member.name in _CONSTRUCTORS
            ):
                _check_function(
                    f"{node.name}.{member.name}", member, problems, _implicit_parameter(member)
                )
    return problems
"#;

    #[cfg(feature = "linnet")]
    fn numpy_docstring_problems(source: &str) -> pyo3::PyResult<Vec<String>> {
        use pyo3::{prelude::*, types::PyModule};

        Python::attach(|py| {
            PyModule::from_code(
                py,
                CString::new(NUMPY_DOCSTRING_VALIDATOR)
                    .expect("validator has no NUL bytes")
                    .as_c_str(),
                c"numpy_docstring_validator.py",
                c"numpy_docstring_validator",
            )?
            .getattr("problems")?
            .call1((source,))?
            .extract()
        })
    }

    #[cfg(feature = "linnet")]
    #[test]
    fn linnet_docs_stub_documents_every_public_member() -> pyo3::PyResult<()> {
        let problems =
            numpy_docstring_problems(include_str!("../../../docs/api/python/linnet-graph.pyi"))?;
        assert!(
            problems.is_empty(),
            "linnet-graph.pyi violates the NumPy docstring contract:\n{}",
            problems.join("\n")
        );
        Ok(())
    }

    #[cfg(feature = "linnet")]
    #[test]
    fn numpy_docstring_validator_reports_each_contract_violation() -> pyo3::PyResult<()> {
        let source = r#"
class Undocumented:
    def method(self) -> None: ...

class Documented:
    """A documented class."""
    @property
    def value(self) -> int:
        """A documented property."""
    @value.setter
    def value(self, value: int) -> None: ...
    def __new__(cls, first: int, *, second: int = 0) -> Documented:
        """
        Create a value.

        Parameters
        ----------
        first, second : int
            Grouped values.
        """
    def scale(self, factor: float, **options: int) -> None:
        """
        Scale a value.

        Parameters
        ----------
        factor : see `Documented.__new__`
            Scale factor.
        stale : int
            A parameter that is not in the signature.
        """
    def shift(self, offset: int) -> None:
        """
        Shift a value.

        Parameters
        ----------
        offset : int
            Shift amount.

        Parameters
        ----------
        other : int
            A second section is checked as well.
        """
    @classmethod
    def create(cls) -> Documented:
        """Create a value; `cls` is implicit."""
    @staticmethod
    def make(self, cls: int) -> Documented:
        """Make a value; a static method has no implicit parameter."""

class Repeated:
    """
    A class whose constructor documentation repeats its section.

    Parameters
    ----------
    first : int
        First value.

    Parameters
    ----------
    first : int
        Repeated value.
    """
    @property
    def value(self) -> int:
        """
        A property with repeated sections.

        Parameters
        ----------
        value : int
            Value.

        Parameters
        ----------
        value : int
            Repeated value.
        """
    @value.setter
    def value(self, value: int) -> None:
        """
        A setter with repeated sections.

        Parameters
        ----------
        value : int
            Value.

        Parameters
        ----------
        value : int
            Repeated value.
        """

def build(*items: int) -> None:
    """Build without a Parameters section."""

def standalone(self: int, cls: int) -> None:
    """A module function has no implicit parameter."""
"#;
        let problems = numpy_docstring_problems(source)?;
        for expected in [
            "Undocumented: missing class docstring",
            "Undocumented.method: missing docstring",
            "Documented.value setter: missing docstring",
            "Documented.__new__: grouped parameter entry 'first, second'",
            "Documented.scale: parameter 'factor' defers to another entry",
            "Documented.scale: parameter 'options' is not documented",
            "Documented.scale: documents unknown parameter 'stale'",
            "Documented.shift: 2 Parameters sections",
            "Documented.shift: documents unknown parameter 'other'",
            "Documented.make: parameter 'self' is not documented",
            "Documented.make: parameter 'cls' is not documented",
            "Repeated: 2 Parameters sections",
            "Repeated.value: 2 Parameters sections",
            "Repeated.value setter: 2 Parameters sections",
            "build: parameter 'items' is not documented",
            "standalone: parameter 'self' is not documented",
            "standalone: parameter 'cls' is not documented",
        ] {
            assert!(
                problems.iter().any(|problem| problem == expected),
                "missing `{expected}` in {problems:#?}"
            );
        }
        assert_eq!(problems.len(), 17, "{problems:#?}");
        Ok(())
    }

    #[cfg(feature = "linnet")]
    #[test]
    fn linnet_stub_keeps_aliases_before_import_like_docstrings() {
        let (module_name, mut stub_info) = super::gather("linnet-graph").unwrap();
        let module = stub_info.modules.get_mut(&module_name).unwrap();
        module
            .class
            .values_mut()
            .find(|class| class.name == "Graph")
            .unwrap()
            .doc = "Construct a graph\nfrom its nodes and edges.\nimport drawing data as needed.";

        let canonical = super::render("linnet-graph", module).unwrap();
        let graph = canonical.find("class Graph:").unwrap();
        assert!(canonical.find("\n__all__ = [\n").unwrap() < graph);
        assert!(canonical.find("\n_NativeValue: typing.TypeAlias").unwrap() < graph);
        assert!(canonical.contains("    from its nodes and edges."));
        assert!(canonical.contains("    import drawing data as needed."));
    }

    #[cfg(feature = "gammaloop")]
    #[test]
    fn gammaloop_stubinfo_tracks_runtime_registration() {
        let (module_name, stub_info) =
            super::gather("gammaloop-python").expect("GammaLoop StubInfo");
        let module = stub_info
            .modules
            .get(&module_name)
            .expect("GammaLoop extension module");
        let symbolica_module = stub_info
            .modules
            .get("symbolica")
            .expect("Symbolica owns its numeric type definitions");
        for (type_id, name) in [
            (
                std::any::TypeId::of::<symbolica::domains::float::PythonFloat>(),
                "Float",
            ),
            (
                std::any::TypeId::of::<symbolica::domains::float::PythonComplexFloat>(),
                "ComplexFloat",
            ),
        ] {
            assert!(!module.class.contains_key(&type_id));
            assert_eq!(
                symbolica_module.class.get(&type_id).map(|class| class.name),
                Some(name),
                "numeric definitions must remain available from their owning module"
            );
        }
        super::validate_runtime_stub_surface(&module_name, module)
            .expect("StubInfo and runtime registration match");

        let mut rendered = module
            .to_string()
            .trim_end()
            .lines()
            .map(str::trim_end)
            .collect::<Vec<_>>()
            .join("\n");
        rendered.push('\n');
        assert_eq!(rendered, GAMMALOOP_STUB);
    }

    #[cfg(feature = "gammaloop")]
    #[test]
    fn gammaloop_runtime_surface_and_signatures_match_the_docs_stub() -> pyo3::PyResult<()> {
        use pyo3::{prelude::*, types::PyModule};

        Python::attach(|py| {
            let runtime = PyModule::new(py, "gammaloop._gammaloop")?;
            gammaloop_api::python::register_python_api_for_docs(&runtime)?;
            let validator = PyModule::from_code(
                py,
                CString::new(GAMMALOOP_RUNTIME_VALIDATOR)
                    .expect("validator has no NUL bytes")
                    .as_c_str(),
                c"gammaloop_docs_runtime_validator.py",
                c"gammaloop_docs_runtime_validator",
            )?;
            validator
                .getattr("validate")?
                .call1((runtime, GAMMALOOP_STUB))?;
            Ok(())
        })
    }

    #[cfg(feature = "gammaloop")]
    #[test]
    fn gammaloop_stub_preserves_supported_reference_prose() {
        let (module_name, stub_info) =
            super::gather("gammaloop-python").expect("GammaLoop StubInfo");
        let rendered = stub_info
            .modules
            .get(&module_name)
            .expect("GammaLoop extension module")
            .to_string()
            .lines()
            .map(str::trim_end)
            .collect::<Vec<_>>()
            .join("\n");

        for excerpt in [
            "def e(self) -> builtins.float:\n        r\"\"\"\n        Energy component.",
            "def graph_groups(self) -> builtins.list[IntegrandGraphGroup]:\n        r\"\"\"\n        Per-group graph, orientation, basis, threshold, and cut metadata.",
            "def samples(self) -> builtins.list[EvaluationResult]:\n        r\"\"\"\n        Evaluation records in the same order as the requested samples.",
            "def combine_diagrams(self, value: builtins.bool) -> None:\n        r\"\"\"\n        Write all diagrams of an integrand to one file during filesystem export.",
            "Create an evenly binned continuous histogram accumulator.\n\n        Parameters\n        ----------\n        title : str",
            "Resolve a relative string path or array index.\n\n        Parameters\n        ----------\n        key : str or int",
            "Return a detached snapshot of one graph's persisted native residue map.\n\n        Keys retain the complete direction vector and exact ordered affine loop and\n        edge energy maps. Values retain every native residue ID and all scalar\n        variants, with exact Fraction coefficients and unexpanded denominator trees.\n        This is graph-level generation data, not the evaluated UV/threshold catalogue.\n\n        Parameters\n        ----------\n        graph_name : str",
        ] {
            assert!(rendered.contains(excerpt), "missing `{excerpt}`");
        }
    }

    #[cfg(feature = "spenso")]
    #[test]
    fn spenso_stub_tracks_registered_and_returned_opaque_types() {
        let (module_name, stub_info) = super::gather("spynso3").expect("Spenso StubInfo");
        let module = stub_info
            .modules
            .get(&module_name)
            .expect("Spenso community module");

        super::validate_spenso_stub_surface(module).expect("matching Spenso Python surface");
        let rendered = module.to_string();
        assert!(rendered.contains("class TensorFunctionLibrary:"));
        assert!(!rendered.contains("LibraryTensor"));
        assert!(!rendered.contains("TensorIndices"));
        assert!(rendered.contains("class TensorStructure:"));
        assert!(rendered.contains("class RepresentationName:"));
        assert!(!rendered.contains("TensorNamespace"));
    }

    #[cfg(feature = "spenso")]
    #[test]
    fn spenso_stub_distinguishes_typing_aliases_from_runtime_variables() {
        let (module_name, mut stub_info) = super::gather("spynso3").expect("Spenso StubInfo");
        let module = stub_info
            .modules
            .get_mut(&module_name)
            .expect("Spenso community module");
        assert!(
            module
                .to_string()
                .contains("_ScalarInput: typing.TypeAlias")
        );
        super::validate_spenso_stub_surface(module)
            .expect("typing aliases are not runtime exports");

        module.variables.insert(
            "_unexpected_runtime_value",
            pyo3_stub_gen::generate::VariableDef {
                name: "_unexpected_runtime_value",
                type_: pyo3_stub_gen::TypeInfo::builtin("int"),
                default: None,
            },
        );
        let error = super::validate_spenso_stub_surface(module).unwrap_err();
        assert!(error.to_string().contains("_unexpected_runtime_value"));
    }

    #[cfg(feature = "spenso")]
    #[test]
    fn spenso_stub_preserves_expression_inheritance() {
        let (module_name, stub_info) = super::gather("spynso3").expect("Spenso StubInfo");
        let module = stub_info
            .modules
            .get(&module_name)
            .expect("Spenso community module");
        assert!(
            module
                .to_string()
                .contains("class TensorExpression(Expression):")
        );
    }

    #[cfg(feature = "spenso")]
    #[test]
    fn spenso_stub_preserves_typed_index_defaults_and_execution_semantics() {
        let (module_name, stub_info) = super::gather("spynso3").expect("Spenso StubInfo");
        let module = stub_info
            .modules
            .get(&module_name)
            .expect("Spenso community module");
        let rendered = module.to_string();

        for signature in [
            "def __new__(cls, expr: typing.Any, library: typing.Optional[TensorLibrary] = None) -> TensorNetwork:",
            "def __call__(self, *indices: _IndexInput, intern: typing.Optional[typing.Literal['indices', 'flattened']] = None) -> TensorExpression:",
            "def index(self, *indices: _IndexInput, intern: typing.Optional[typing.Literal['indices', 'flattened']] = None) -> TensorExpression:",
            "def __call__(self, *indices: _IndexInput, intern: typing.Optional[typing.Literal['indices', 'flattened']] = None) -> TensorNetwork:",
            "def index(self, *indices: _IndexInput, intern: typing.Optional[typing.Literal['indices', 'flattened']] = None) -> TensorNetwork:",
        ] {
            assert!(rendered.contains(signature), "missing `{signature}`");
        }
        assert!(rendered.contains("def __new__(cls, expression: TensorExpression | _ScalarInput, *, structure: typing.Optional[TensorStructure] = None, intern: typing.Optional[typing.Literal['indices', 'flattened']] = None) -> TensorExpression:"));
        for retired in [
            "CookSettings",
            "CookMode",
            "CookSourceFilter",
            "CookTagFilter",
            "cook_indices",
        ] {
            assert!(!rendered.contains(retired), "retired Python API {retired}");
        }
        assert!(rendered.contains(
            "Single: typing.ClassVar[ExecutionMode]\n    r\"\"\"\n    Select one smallest-degree rewrite per step; without `n_steps`, continue until no work remains\n    \"\"\""
        ));
        assert!(!rendered.contains("Execute one contraction at a time"));
    }

    fn extract_python_triple_quoted_strings(source: &str) -> Vec<(usize, String)> {
        let bytes = source.as_bytes();
        let mut results = Vec::new();
        let mut i = 0usize;
        let mut line = 1usize;
        while i < bytes.len() {
            match bytes[i] {
                b'\n' => {
                    line += 1;
                    i += 1;
                }
                b'#' => {
                    while i < bytes.len() && bytes[i] != b'\n' {
                        i += 1;
                    }
                }
                b'"' | b'\'' => {
                    let quote = bytes[i];
                    let triple =
                        i + 2 < bytes.len() && bytes[i + 1] == quote && bytes[i + 2] == quote;
                    let start_line = line;
                    i += if triple { 3 } else { 1 };
                    let content_start = i;
                    while i < bytes.len() {
                        // In Python, a backslash escapes the following character even inside raw strings.
                        if bytes[i] == b'\\' && i + 1 < bytes.len() {
                            if bytes[i + 1] == b'\n' {
                                line += 1;
                            }
                            i += 2;
                            continue;
                        }
                        if bytes[i] == b'\n' {
                            line += 1;
                            i += 1;
                            continue;
                        }
                        if triple
                            && i + 2 < bytes.len()
                            && bytes[i] == quote
                            && bytes[i + 1] == quote
                            && bytes[i + 2] == quote
                        {
                            results.push((start_line, source[content_start..i].to_owned()));
                            i += 3;
                            break;
                        }
                        if !triple && bytes[i] == quote {
                            i += 1;
                            break;
                        }
                        i += 1;
                    }
                }
                _ => i += 1,
            }
        }
        results
    }

    fn find_examples_after_parameters(label: &str, source: &str) -> Vec<String> {
        let mut violations = Vec::new();
        for (line_no, doc) in extract_python_triple_quoted_strings(source) {
            let lines: Vec<&str> = doc.lines().collect();
            let mut first_params = None;
            let mut example_indices = Vec::new();
            for idx in 0..lines.len().saturating_sub(1) {
                let heading = lines[idx].trim();
                let rule = lines[idx + 1].trim();
                if rule.len() < 3 || !rule.chars().all(|c| c == '-') {
                    continue;
                }
                if matches!(
                    heading,
                    "Parameters" | "Arguments" | "Other Parameters" | "Keyword Arguments"
                ) && first_params.is_none()
                {
                    first_params = Some(idx);
                } else if matches!(heading, "Examples" | "Example") {
                    example_indices.push(idx);
                }
            }
            if let Some(params_idx) = first_params
                && example_indices.iter().any(|&ex_idx| ex_idx > params_idx)
            {
                violations.push(format!(
                    "{label}:{line_no}: Examples appears after Parameters"
                ));
            }
        }
        violations
    }

    #[test]
    fn examples_after_parameters_scanner_handles_second_examples_and_quotes() {
        let bad = r#"
def foo():
    '''Summary.

    Examples
    --------
    >>> foo()

    Parameters
    ----------
    x : int
        Value.

    Examples
    --------
    >>> foo(1)
    '''
    ...

def bar():
    "\"\"\"not a docstring"
    """Summary with escaped \"\"\" quote.

    Parameters
    ----------
    x : int
        Value.

    Examples
    --------
    >>> bar(1)
    """
    ...
def baz():
    r"""Summary with escaped raw \"\"\" quote.

    Parameters
    ----------
    x : int
        Value.

    Examples
    --------
    >>> baz(1)
    """
    ...
"#;
        let found = find_examples_after_parameters("sample.pyi", bad);
        assert_eq!(found.len(), 3, "expected 3 violations, got {found:?}");
    }

    #[test]
    fn all_published_python_stubs_place_examples_before_parameters() {
        let stubs_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../docs/api/python");
        let mut checked = 0usize;
        let mut violations = Vec::new();
        for entry in fs::read_dir(&stubs_dir).expect("read docs/api/python") {
            let path = entry.expect("dir entry").path();
            if path.extension().and_then(|ext| ext.to_str()) != Some("pyi") {
                continue;
            }
            checked += 1;
            let source = fs::read_to_string(&path).expect("read stub");
            let label = path.file_name().unwrap().to_string_lossy().into_owned();
            violations.extend(find_examples_after_parameters(&label, &source));
        }
        assert!(
            checked > 0,
            "expected .pyi stubs in {}",
            stubs_dir.display()
        );
        assert!(
            violations.is_empty(),
            "Python stubs must place Examples before Parameters:\n{}",
            violations.join("\n")
        );
    }
}
