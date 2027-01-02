//! Python stub inventory and rendering for `symbolica.community.hepkit` and its submodules.

use std::env;
use std::fmt::Write;
use std::io::{Error as IoError, ErrorKind};
use std::path::PathBuf;

use pyo3::types::{PyAnyMethods, PyDict, PyDictMethods, PyModule};
use pyo3::{PyResult, Python};
use pyo3_stub_gen::generate::{Module, ParameterDefault};
use pyo3_stub_gen::{Result as StubResult, StubInfo};

use crate::submodules::{PACKAGE, PACKAGE_DOC, SUBMODULES};

/// Structural protocol for notebook explorer widgets, declared once in the diagram stub.
const DIAGRAM_EXPLORER_PROTOCOL: &str = "\
_SelectedDiagram = typing.TypeVar(\"_SelectedDiagram\", covariant=True)

class _DiagramExplorer(typing.Protocol[_SelectedDiagram]):
    @property
    def value(self) -> typing.Optional[_SelectedDiagram]: ...
    @property
    def selected(self) -> typing.Optional[_SelectedDiagram]: ...
    @property
    def selected_index(self) -> typing.Optional[builtins.int]: ...
    @property
    def selected_group(self) -> typing.Optional[builtins.int]: ...
    @property
    def selected_name(self) -> typing.Optional[builtins.str]: ...
    def close(self) -> None: ...
";

/// Shared Linnet classes that `symbolica.community.hepkit.diagram` re-exports.
const SHARED_GRAPH_CLASSES: [&str; 2] = ["Bridges", "Classes"];

/// One rendered HEPKit stub file.
///
/// ```no_run
/// for file in feynkit_py::stub_files(&feynkit_py::stub_info()?)? {
///     println!("{} -> {}", file.module, file.path.display());
/// }
/// # pyo3_stub_gen::Result::Ok(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StubFile {
    /// Qualified Python module name, such as `symbolica.community.hepkit.diagram`.
    pub module: String,
    /// Stub path relative to the package's `python/` source root.
    pub path: PathBuf,
    /// Rendered `.pyi` source.
    pub source: String,
}

/// Qualified names of every HEPKit stub module: the package first, then [`SUBMODULES`].
///
/// ```
/// let modules = feynkit_py::stub_modules();
/// assert_eq!(modules[0], "symbolica.community.hepkit");
/// assert!(modules.contains(&"symbolica.community.hepkit.diagram".to_owned()));
/// ```
pub fn stub_modules() -> Vec<String> {
    let submodules = SUBMODULES
        .iter()
        .map(|submodule| submodule.qualified_name());
    [PACKAGE.to_owned()].into_iter().chain(submodules).collect()
}

/// Every domain submodule stub the generator owns, across all feature sets.
///
/// Feature-gated submodules such as `ufo` stay listed when disabled, so [`stale_stub_paths`]
/// finds the stubs that a build with more features left behind.
const GENERATOR_OWNED_SUBMODULES: [&str; 9] = [
    "model",
    "ufo",
    "diagram",
    "amplitude",
    "kinematics",
    "observables",
    "energy",
    "integrals",
    "tensor",
];

/// Generator-owned stub paths that the active feature set does not produce.
///
/// Paths are relative to the package's `python/` source root, like [`stub_path`]. Only domain
/// submodule stubs are listed; hand-written files such as the `oneloop/` package never are.
///
/// ```
/// let ufo = "symbolica.community.hepkit.ufo";
/// let stale = feynkit_py::stale_stub_paths();
/// let active = feynkit_py::stub_modules();
/// assert_eq!(
///     stale.contains(&feynkit_py::stub_path(ufo)),
///     !active.iter().any(|module| module == ufo),
/// );
/// ```
pub fn stale_stub_paths() -> Vec<PathBuf> {
    let active = stub_modules();
    GENERATOR_OWNED_SUBMODULES
        .iter()
        .map(|name| format!("{PACKAGE}.{name}"))
        .filter(|module| !active.contains(module))
        .map(|module| stub_path(&module))
        .collect()
}

/// Stub path of a HEPKit module relative to the package's `python/` source root.
///
/// The package stub is `__init__.pyi` inside its directory; submodules are sibling files.
///
/// ```
/// use std::path::Path;
/// assert_eq!(
///     feynkit_py::stub_path("symbolica.community.hepkit.diagram"),
///     Path::new("symbolica/community/hepkit/diagram.pyi"),
/// );
/// assert_eq!(
///     feynkit_py::stub_path("symbolica.community.hepkit"),
///     Path::new("symbolica/community/hepkit/__init__.pyi"),
/// );
/// ```
pub fn stub_path(module: &str) -> PathBuf {
    let path = PathBuf::from(module.replace('.', "/"));
    if module == PACKAGE {
        path.join("__init__.pyi")
    } else {
        path.with_extension("pyi")
    }
}

/// Gather the validated FeynKit stub inventory without declaring an independent wheel.
///
/// The inventory contains every HEPKit module of [`stub_modules`] with its docstring, alongside
/// the dependency modules linked into this crate.
///
/// # Errors
///
/// Fails when a HEPKit module contributes no declarations or when the documentation audit
/// rejects a rendered module.
pub fn stub_info() -> StubResult<StubInfo> {
    // A caller can be another crate's test binary; its manifest directory is not ours.
    let project_root = env::var_os("GAMMALOOP_WORKSPACE_ROOT")
        .or_else(|| env::var_os("NEXTEST_WORKSPACE_ROOT"))
        .map(|root| PathBuf::from(root).join("crates/feynkit-py"))
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")));
    // Unqualified dependency classes belong to Symbolica; FeynKit declarations
    // explicitly name their community module.
    let mut info =
        StubInfo::from_project_root("symbolica".to_owned(), project_root.join("python"))?;
    let docs = [(PACKAGE.to_owned(), PACKAGE_DOC)].into_iter().chain(
        SUBMODULES
            .iter()
            .map(|submodule| (submodule.qualified_name(), submodule.doc)),
    );
    for (name, doc) in docs {
        let module = info.modules.get_mut(&name).ok_or_else(|| {
            IoError::new(
                ErrorKind::NotFound,
                format!("FeynKit did not contribute a {name} stub module"),
            )
        })?;
        module.doc = doc.to_owned();
        normalize_defaults(module);
        apply_constructor_docs(module);
        validate_stub_documentation(&module.to_string())?;
    }
    Ok(info)
}

/// Render every HEPKit stub of [`stub_modules`] from an inventory gathered by [`stub_info`].
///
/// # Errors
///
/// Fails when the inventory lacks a HEPKit module.
pub fn stub_files(info: &StubInfo) -> StubResult<Vec<StubFile>> {
    stub_modules()
        .into_iter()
        .map(|name| -> StubResult<StubFile> {
            let module = info.modules.get(&name).ok_or_else(|| {
                IoError::new(
                    ErrorKind::NotFound,
                    format!("the stub inventory has no {name} module"),
                )
            })?;
            Ok(StubFile {
                path: stub_path(&name),
                source: stub_source(module),
                module: name,
            })
        })
        .collect()
}

/// Render one HEPKit module stub as shipped in the package and API documentation.
///
/// The package stub re-exports the domain submodules and their entry points explicitly. The
/// diagram stub declares the notebook explorer protocol and re-exports the shared Linnet
/// `Bridges` and `Classes` classes.
pub fn stub_source(module: &Module) -> String {
    let source = if module.name == PACKAGE {
        // Submodules are re-exported explicitly below, not through the generic import list.
        let package = Module {
            submodules: Default::default(),
            ..module.clone()
        };
        insert_after_imports(&package.to_string(), &package_reexports())
    } else {
        module.to_string()
    };
    let source = notebook_overloads(&source);
    let source = declare_diagram_explorer(source);
    normalize_stub_source(&source, module.name == diagram_module())
}

fn diagram_module() -> String {
    format!("{PACKAGE}.diagram")
}

/// Set the class and `__new__` docstrings composed from shared macros, which the derived stubs
/// cannot read; see [`ConstructorDoc`](crate::generation::ConstructorDoc).
fn apply_constructor_docs(module: &mut Module) {
    for doc in &crate::generation::CONSTRUCTOR_DOCS {
        let Some(class) = module.class.get_mut(&(doc.type_id)()) else {
            continue;
        };
        class.doc = doc.class_doc;
        for method in class.methods.get_mut("__new__").into_iter().flatten() {
            method.doc = doc.new_doc;
        }
    }
}

/// Render non-literal Rust default expressions as clean Python stub literals.
fn normalize_defaults(module: &mut Module) {
    for class in module.class.values_mut() {
        for method in class.methods.values_mut().flatten() {
            if class.name == "TensorReducer" && method.name == "__new__" {
                for parameter in &mut method.parameters.keyword_only {
                    if matches!(parameter.name, "integrated" | "external") {
                        parameter.default = ParameterDefault::Expr("()".to_owned());
                    }
                }
            } else if class.name == "Run" && method.name == "__new__" {
                for parameter in &mut method.parameters.keyword_only {
                    if parameter.name == "progress" {
                        parameter.default = ParameterDefault::Expr("'auto'".to_owned());
                    }
                }
            } else if class.name == "DiagramStyle" && method.name == "replace" {
                // Omitted arguments keep their fields, unlike an explicit `None`.
                for parameter in &mut method.parameters.keyword_only {
                    parameter.default = ParameterDefault::Expr("...".to_owned());
                }
            }
        }
    }
}

/// Explicit `X as X` re-exports of the domain submodules and their entry points.
fn package_reexports() -> String {
    let mut lines = String::new();
    for submodule in SUBMODULES {
        writeln!(lines, "from . import {0} as {0}", submodule.name)
            .expect("writing to a String cannot fail");
    }
    for submodule in SUBMODULES.iter().filter(|s| !s.entry_points.is_empty()) {
        let names = submodule
            .entry_points
            .iter()
            .map(|name| format!("{name} as {name}"))
            .collect::<Vec<_>>()
            .join(", ");
        writeln!(lines, "from .{} import {names}", submodule.name)
            .expect("writing to a String cannot fail");
    }
    lines
}

/// Insert `block` after the leading import statements of a rendered stub.
fn insert_after_imports(source: &str, block: &str) -> String {
    let lines = source.lines().collect::<Vec<_>>();
    let after_imports = lines
        .iter()
        .rposition(|line| line.starts_with("import ") || line.starts_with("from "))
        .map_or(0, |index| index + 1);
    let (head, tail) = lines.split_at(after_imports);
    let mut rendered = head.join("\n");
    rendered.push('\n');
    rendered.push_str(block);
    for line in tail {
        rendered.push_str(line);
        rendered.push('\n');
    }
    rendered
}

/// Render overloads in the form recognized by notebook language servers.
fn notebook_overloads(source: &str) -> String {
    // Jedi only collects adjacent overloads with the bare decorator name;
    // `@typing.overload` silently exposes just the last CFF/LTD signature.
    source
        .replace(
            "import typing\n",
            "import typing\nfrom typing import overload\n",
        )
        .replace("@typing.overload\n", "@overload\n")
}

/// Declare the explorer protocol where it is used without a module qualifier.
fn declare_diagram_explorer(source: String) -> String {
    if source.contains(" _DiagramExplorer[") && !source.contains("class _DiagramExplorer(") {
        source.replacen(
            "\n@typing.final\nclass ",
            &format!("\n{DIAGRAM_EXPLORER_PROTOCOL}\n@typing.final\nclass "),
            1,
        )
    } else {
        source
    }
}

fn normalize_stub_source(source: &str, reexports_graph_classes: bool) -> String {
    let mut lines = source
        .lines()
        .map(|line| {
            let line = line.trim_end_matches([' ', '\t']);
            // The diagram module re-exports these shared runtime classes, whereas other
            // graph imports are only used in annotations. Same-name aliases make that
            // distinction explicit to Python type checkers.
            match line.strip_prefix("from symbolica.community.graph import ") {
                Some(imports) if reexports_graph_classes => {
                    let imports = imports
                        .split(", ")
                        .map(|name| {
                            if SHARED_GRAPH_CLASSES.contains(&name) {
                                format!("{name} as {name}")
                            } else {
                                name.to_owned()
                            }
                        })
                        .collect::<Vec<_>>()
                        .join(", ");
                    format!("from symbolica.community.graph import {imports}")
                }
                _ => line.to_owned(),
            }
        })
        .collect::<Vec<_>>();
    while lines.last().is_some_and(|line| line.is_empty()) {
        lines.pop();
    }
    lines.join("\n") + "\n"
}

fn validate_stub_documentation(source: &str) -> PyResult<()> {
    const DOCUMENTATION_AUDIT: &str = r#"
import ast
import re

tree = ast.parse(source)
errors = []

INTERNAL_JARGON = (
    r"Inline topology",
    r"Inline NumeratorOptions",
    r"Inline AmplitudeOptions",
    r"Inline ``Restrict``",
    r"NumeratorOptions field:",
    r"AmplitudeOptions field:",
    r"of the start\b",
    r"(?:overrides its field )?of that start\b",
    r"shared with Rust",
    r"native (?:Structure )?defaults",
    r"Shorthand for",
)

def section_body(doc, heading):
    lines = doc.splitlines()
    try:
        start = lines.index(heading) + 2
    except ValueError:
        return None
    end = len(lines)
    for index in range(start, len(lines) - 1):
        underline = lines[index + 1].strip()
        if lines[index].strip() and len(underline) >= 3 and set(underline) == {"-"}:
            end = index
            break
    return [line.strip() for line in lines[start:end] if line.strip()]

def parameter_entries(doc):
    """The unindented ``name : type`` header lines of the Parameters section."""
    lines = doc.splitlines()
    try:
        start = lines.index("Parameters") + 2
    except ValueError:
        return []
    entries = []
    for index in range(start, len(lines)):
        line = lines[index]
        if index + 1 < len(lines) and line.strip() and set(lines[index + 1].strip()) == {"-"}:
            break
        if line and not line[0].isspace() and ":" in line:
            entries.append(line)
    return entries

def section_count(doc, heading):
    """The number of ``heading`` lines underlined with dashes."""
    lines = doc.splitlines()
    return sum(
        1
        for index in range(len(lines) - 1)
        if lines[index].strip() == heading
        and len(lines[index + 1].strip()) >= 3
        and set(lines[index + 1].strip()) == {"-"}
    )

def audit_parameter_entries(owner, doc):
    """One Parameters section, where every parameter has its own entry and a type, never a
    cross-reference."""
    if section_count(doc, "Parameters") > 1:
        errors.append(f"{owner} has more than one Parameters section")
    for entry in parameter_entries(doc):
        names, annotation = entry.split(":", 1)
        names = names.strip()
        if "," in names:
            errors.append(f"{owner} groups parameters in one entry: {names}")
        if "see " in annotation.lower():
            errors.append(f"{owner} gives a cross-reference as the type of {names}")
    for shortcut in ("Further inline", "Same as "):
        if shortcut in doc:
            errors.append(f"{owner} refers elsewhere with {shortcut.strip()!r}")
    # User documentation explains each keyword directly, without the binding structures behind
    # it; "propagators that start and end at a vertex" is ordinary prose.
    for jargon in INTERNAL_JARGON:
        for found in sorted({match.group(0) for match in re.finditer(jargon, doc)}):
            errors.append(f"{owner} describes internal structure with {found!r}")

# Private protocol helpers, such as ``_DiagramExplorer``, are not public API.
private = {
    id(child)
    for node in ast.walk(tree)
    if isinstance(node, ast.ClassDef) and node.name.startswith("_")
    for child in ast.walk(node)
}

def is_staticmethod(function):
    return any(
        (isinstance(decorator, ast.Name) and decorator.id == "staticmethod")
        or (isinstance(decorator, ast.Attribute) and decorator.attr == "staticmethod")
        for decorator in function.decorator_list
    )

# The implicit first argument, ``self`` or ``cls``, of every instance and class method;
# standalone functions and static methods document all of their arguments.
implicit = set()
for node in ast.walk(tree):
    if not isinstance(node, ast.ClassDef):
        continue
    for child in node.body:
        if not isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)) or is_staticmethod(child):
            continue
        positional = [*child.args.posonlyargs, *child.args.args]
        if positional and positional[0].arg in {"self", "cls"}:
            implicit.add(id(positional[0]))

for node in ast.walk(tree):
    if id(node) in private:
        continue
    if isinstance(node, ast.ClassDef):
        audit_parameter_entries(f"class {node.name}", ast.get_docstring(node) or "")
        doc = ast.get_docstring(node) or ""
        if "Examples\n--------" not in doc:
            errors.append(f"class {node.name} has no Examples section")
        if "Examples\n--------" in doc and "Parameters\n----------" in doc:
            if doc.rindex("Examples\n--------") > doc.index("Parameters\n----------"):
                errors.append(f"class {node.name} puts Parameters before Examples")
        parameters = section_body(doc, "Parameters")
        if parameters is not None and (not parameters or parameters == ["None"]):
            errors.append(f"class {node.name} has an empty Parameters section")
        if "isinstance(" in doc or "is None or" in doc:
            errors.append(f"class {node.name} uses a type-check-only example")
        continue
    if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
        continue

    doc = ast.get_docstring(node) or ""
    is_property = any(
        isinstance(decorator, ast.Name) and decorator.id == "property"
        for decorator in node.decorator_list
    )
    arguments = [
        *node.args.posonlyargs,
        *node.args.args,
        *node.args.kwonlyargs,
    ]
    arguments = [argument for argument in arguments if id(argument) not in implicit]
    if node.args.vararg is not None:
        arguments.append(node.args.vararg)
    if node.args.kwarg is not None:
        arguments.append(node.args.kwarg)
    has_examples = "Examples\n--------" in doc
    has_parameters = "Parameters\n----------" in doc
    parameters = section_body(doc, "Parameters")
    documented_parameters = set()
    for line in parameter_entries(doc):
        names = line.split(":", 1)[0]
        documented_parameters.update(
            name.strip().lstrip("*") for name in names.split(",")
        )

    if not doc:
        errors.append(f"callable {node.name} has no documentation")
    if not has_examples:
        errors.append(f"callable {node.name} has no Examples section")
    if not is_property and arguments and not has_parameters:
        errors.append(f"callable {node.name} has undocumented parameters")
    elif arguments:
        missing = [
            argument.arg for argument in arguments
            if argument.arg not in documented_parameters
        ]
        if missing:
            errors.append(
                f"callable {node.name} omits parameters: {', '.join(missing)}"
            )
    if not arguments and has_parameters:
        errors.append(f"callable {node.name} has an empty Parameters section")
    if parameters is not None and (not parameters or parameters == ["None"]):
        errors.append(f"callable {node.name} has an empty Parameters section")
    if has_examples and has_parameters and doc.rindex("Examples\n--------") > doc.index("Parameters\n----------"):
        errors.append(f"callable {node.name} puts Parameters before Examples")
    if "isinstance(" in doc or "is None or" in doc:
        errors.append(f"callable {node.name} uses a type-check-only example")
    audit_parameter_entries(f"callable {node.name}", doc)

if errors:
    raise AssertionError("invalid FeynKit API documentation:\n" + "\n".join(errors))
"#;

    Python::initialize();
    Python::attach(|py| {
        PyModule::import(py, "ast")?
            .getattr("parse")?
            .call1((source,))?;
        let globals = PyDict::new(py);
        globals.set_item("source", source)?;
        PyModule::import(py, "builtins")?.getattr("exec")?.call1((
            DOCUMENTATION_AUDIT,
            &globals,
            &globals,
        ))?;
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::path::Path;

    use super::*;

    #[test]
    fn normalizes_trailing_whitespace_and_end_of_file() {
        assert_eq!(
            normalize_stub_source("class Example:  \n    ...\t\n   \n\n", false),
            "class Example:\n    ...\n"
        );
    }

    #[test]
    fn shared_graph_reexports_are_explicit_idempotent_and_diagram_only() {
        let source = concat!(
            "from symbolica.community.graph import Bridges, Classes, DiagramRender, RenderSettings  \n",
            "from other import Bridges, Classes\n",
            "class Example:\n",
            "    from symbolica.community.graph import Bridges, Classes\n",
        );
        let expected = source.replace(
            "import Bridges, Classes, DiagramRender, RenderSettings  ",
            "import Bridges as Bridges, Classes as Classes, DiagramRender, RenderSettings",
        );
        assert_eq!(normalize_stub_source(source, true), expected);
        assert_eq!(normalize_stub_source(&expected, true), expected);
        assert_eq!(
            normalize_stub_source(source, false),
            source.replace("RenderSettings  ", "RenderSettings")
        );
    }

    #[test]
    fn generator_owned_stubs_cover_every_submodule() {
        let owned: Vec<_> = SUBMODULES.iter().map(|submodule| submodule.name).collect();
        assert!(
            owned
                .iter()
                .all(|name| GENERATOR_OWNED_SUBMODULES.contains(name)),
            "{owned:?} is not covered by {GENERATOR_OWNED_SUBMODULES:?}"
        );
        let stale = stale_stub_paths();
        let ufo = stub_path(&format!("{PACKAGE}.ufo"));
        assert_eq!(stale.contains(&ufo), !cfg!(feature = "ufo"));
        assert_eq!(
            stale.len(),
            GENERATOR_OWNED_SUBMODULES.len() - SUBMODULES.len()
        );
    }

    #[test]
    fn package_reexports_follow_the_submodule_table() {
        let reexports = package_reexports();
        assert!(reexports.starts_with("from . import model as model\n"));
        assert!(reexports.contains(
            "from .diagram import Process as Process, FeynmanDiagram as FeynmanDiagram\n"
        ));
        assert!(!reexports.contains("from .observables import"));
        let source = insert_after_imports(
            "# header\n\nimport builtins\nfrom x import y\n\nclass Symbols: ...\n",
            "from . import model as model\n",
        );
        assert_eq!(
            source,
            "# header\n\nimport builtins\nfrom x import y\nfrom . import model as model\n\nclass Symbols: ...\n"
        );
    }

    #[test]
    fn documentation_audit_accepts_documented_classes_methods_and_accessors() {
        validate_stub_documentation(
            r#"
class Diagram:
    """A diagram.

    Examples
    --------
    >>> diagram = model.process([], []).generate_diagrams(loops=2)[0]
    """

    @property
    def loops(self) -> int:
        """Return the loop count.

        Examples
        --------
        >>> diagram.loops
        1
        """
        ...

    def render(self, width: int) -> str:
        """Render the diagram.

        Examples
        --------
        >>> diagram.render(640)

        Parameters
        ----------
        width : int
            Target width.
        """
        ...
"#,
        )
        .unwrap();
    }

    #[test]
    fn documentation_audit_rejects_undocumented_accessors() {
        let error = validate_stub_documentation(
            r#"
class Diagram:
    """A diagram.

    Examples
    --------
    >>> diagram
    """

    @property
    def loops(self) -> int: ...
"#,
        )
        .unwrap_err();

        assert!(
            error
                .to_string()
                .contains("callable loops has no documentation")
        );
    }

    #[test]
    fn documentation_audit_rejects_missing_parameter_entries() {
        let error = validate_stub_documentation(
            r#"
class Generator:
    """A generator.

    Examples
    --------
    >>> generator.generate(diagram, options)
    """

    def generate(self, diagram: object, options: object) -> object:
        """Generate diagrams.

        Examples
        --------
        >>> generator.generate(diagram, options)

        Parameters
        ----------
        diagram : object
            Diagram to process.
        """
        ...
"#,
        )
        .unwrap_err();

        assert!(
            error
                .to_string()
                .contains("callable generate omits parameters: options")
        );
    }

    #[test]
    fn documentation_audit_rejects_grouped_and_cross_referenced_parameters() {
        let error = validate_stub_documentation(
            r#"
class Cuts:
    """Cut constraints.

    Examples
    --------
    >>> cuts = Cuts()

    Parameters
    ----------
    blobs, spectators : int
        Counts.
    """

    def refine(self, rules: object, tadpoles: object) -> object:
        """Refine the request.

        Examples
        --------
        >>> cuts.refine(rules, "all")

        Parameters
        ----------
        rules : see TopologyRules
            Further inline topology fields.
        tadpoles : Veto
            Same as snails.
        """
        ...
"#,
        )
        .unwrap_err()
        .to_string();

        for expected in [
            "class Cuts groups parameters in one entry: blobs, spectators",
            "callable refine gives a cross-reference as the type of rules",
            "callable refine refers elsewhere with 'Further inline'",
            "callable refine refers elsewhere with 'Same as'",
        ] {
            assert!(
                error.contains(expected),
                "{expected:?} missing from {error}"
            );
        }
    }

    #[test]
    fn documentation_audit_rejects_internal_structure_jargon() {
        let error = validate_stub_documentation(
            r#"
class Structure:
    """Restrictions. Defaults are the native Structure defaults.

    Examples
    --------
    >>> structure = Structure()
    """

    def generate(self, one_pi: object, name_prefix: object, threads: object) -> object:
        """Generate diagrams; omitted arguments keep the native defaults.

        Examples
        --------
        >>> structure.generate(True, "D", 1)

        Parameters
        ----------
        one_pi : bool
            Inline topology field for one-particle irreducibility (1PI). None keeps the
            value of the start, shared with Rust's ``TopologyRules::one_pi()``.
        name_prefix : str
            NumeratorOptions field: diagram names; each keyword overrides its field of that start.
        threads : int
            Shorthand for ``run=Run(threads=threads)``.
        """
        ...

    def refine(self, self_loops: bool) -> object:
        """Allow propagators that start and end at the same vertex.

        Examples
        --------
        >>> structure.refine(True)

        Parameters
        ----------
        self_loops : bool
            Whether propagators that start at a vertex and return to it are allowed.
        """
        ...
"#,
        )
        .unwrap_err()
        .to_string();

        for expected in [
            "class Structure describes internal structure with 'native Structure defaults'",
            "callable generate describes internal structure with 'native defaults'",
            "callable generate describes internal structure with 'Inline topology'",
            "callable generate describes internal structure with 'NumeratorOptions field:'",
            "callable generate describes internal structure with 'of the start'",
            "callable generate describes internal structure with 'overrides its field of that start'",
            "callable generate describes internal structure with 'shared with Rust'",
            "callable generate describes internal structure with 'Shorthand for'",
        ] {
            assert!(
                error.contains(expected),
                "{expected:?} missing from {error}"
            );
        }
        assert!(
            !error.contains("callable refine"),
            "ordinary prose was rejected: {error}"
        );
    }

    #[test]
    fn documentation_audit_skips_private_protocols() {
        validate_stub_documentation(
            r#"
class _Explorer(typing.Protocol):
    def close(self) -> None: ...
"#,
        )
        .unwrap();
    }

    #[test]
    fn documentation_audit_rejects_duplicate_sections_compact_groups_and_bare_self() {
        let error = validate_stub_documentation(
            r#"
class Cuts:
    """Cut constraints.

    Examples
    --------
    >>> cuts = Cuts()

    Parameters
    ----------
    blobs : int
        Blob count.

    Parameters
    ----------
    spectators : int
        Spectator count.
    """

    def refine(self, blobs: int, spectators: int) -> object:
        """Refine the cuts.

        Examples
        --------
        >>> cuts.refine(1, 0)

        Parameters
        ----------
        blobs,spectators: int
            Counts.
        """
        ...

    @staticmethod
    def build(cls: object) -> object:
        """Build cuts.

        Examples
        --------
        >>> Cuts.build(Cuts)
        """
        ...

def standalone(self: object, cls: object) -> object:
    """A function.

    Examples
    --------
    >>> standalone(1, 2)
    """
    ...
"#,
        )
        .unwrap_err()
        .to_string();

        for expected in [
            "class Cuts has more than one Parameters section",
            "callable refine groups parameters in one entry: blobs,spectators",
            "callable build has undocumented parameters",
            "callable standalone has undocumented parameters",
        ] {
            assert!(
                error.contains(expected),
                "{expected:?} missing from {error}"
            );
        }
    }

    #[test]
    fn documentation_audit_exempts_only_implicit_method_arguments() {
        validate_stub_documentation(
            r#"
class Cuts:
    """Cut constraints.

    Examples
    --------
    >>> cuts = Cuts()
    """

    def __new__(cls) -> Cuts:
        """Construct cuts.

        Examples
        --------
        >>> Cuts()
        """
        ...

    @classmethod
    def default(cls) -> Cuts:
        """Default cuts.

        Examples
        --------
        >>> Cuts.default()
        """
        ...

    def copy(self) -> Cuts:
        """Copy the cuts.

        Examples
        --------
        >>> cuts.copy()
        """
        ...
"#,
        )
        .unwrap();
    }

    /// The package stub and every submodule stub published in `directory`.
    fn published_stubs(directory: &Path) -> Result<Vec<PathBuf>, String> {
        let mut expected = vec![PathBuf::from("feynkit-community.pyi")];
        expected.extend(
            GENERATOR_OWNED_SUBMODULES
                .iter()
                .map(|name| PathBuf::from(format!("hepkit-{name}.pyi"))),
        );
        let missing = expected
            .iter()
            .filter(|name| !directory.join(name).is_file())
            .map(|name| name.display().to_string())
            .collect::<Vec<_>>();
        if missing.is_empty() {
            Ok(expected.iter().map(|name| directory.join(name)).collect())
        } else {
            Err(format!(
                "{} lacks the published stubs {}",
                directory.display(),
                missing.join(", ")
            ))
        }
    }

    #[test]
    fn published_stub_lookup_requires_the_package_stub() {
        let directory = tempfile::tempdir().unwrap();
        for submodule in SUBMODULES {
            fs::write(
                directory
                    .path()
                    .join(format!("hepkit-{}.pyi", submodule.name)),
                "",
            )
            .unwrap();
        }
        let error = published_stubs(directory.path()).unwrap_err();
        assert!(
            error.ends_with("lacks the published stubs feynkit-community.pyi"),
            "{error}"
        );
        fs::write(directory.path().join("feynkit-community.pyi"), "").unwrap();
        assert_eq!(
            published_stubs(directory.path()).unwrap().len(),
            SUBMODULES.len() + 1
        );
    }

    /// The published HEPKit stubs document every public class, method and parameter on its own.
    #[test]
    fn published_hepkit_stubs_document_every_parameter_individually() {
        let workspace_root = env::var_os("GAMMALOOP_WORKSPACE_ROOT")
            .or_else(|| env::var_os("NEXTEST_WORKSPACE_ROOT"))
            .map(PathBuf::from)
            .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../.."));
        let stubs = published_stubs(&workspace_root.join("docs/api/python"))
            .unwrap_or_else(|error| panic!("{error}"));
        for stub in stubs {
            let source = fs::read_to_string(&stub)
                .unwrap_or_else(|error| panic!("cannot read {}: {error}", stub.display()));
            if let Err(error) = validate_stub_documentation(&source) {
                panic!("{}: {error}", stub.display());
            }
        }
    }
}
