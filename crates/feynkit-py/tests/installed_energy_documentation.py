"""Run the energy API examples and check the docs used by notebook hovers.

Requires the installed community package and notebook development dependencies.
"""

import ast
import doctest
import inspect
import io
import re
from contextlib import redirect_stdout
from pathlib import Path

import jedi
from marimo._runtime.complete import _convert_docstring_to_markdown
from symbolica.community import hepkit as hep

CLASSES = {
    "CffRepresentation",
    "CffOrientation",
    "CrossFreeFamily",
    "CffReport",
    "LtdRepresentation",
    "LtdResidue",
    "LtdReport",
    "SurfacePair",
    "OnShellEnergy",
    "EnergySurface",
    "SurfaceFactor",
}
STUB_DIR = Path(hep.__file__).parent
PACKAGE_STUB = STUB_DIR / "__init__.pyi"
# Energy classes live in the ``energy`` submodule; ``integrate_energy`` in ``diagram``.
STUB = STUB_DIR / "energy.pyi"
DIAGRAM_STUB = STUB_DIR / "diagram.pyi"
PARSER = doctest.DocTestParser()


def check_doc(name, doc, setup=""):
    assert "Examples\n--------" in doc, name
    assert PARSER.get_examples(doc), name
    namespace = {}
    for source in (setup, doc):
        for example in PARSER.get_examples(source):
            with redirect_stdout(io.StringIO()) as output:
                mode = "single" if example.want else "exec"
                # Execute trusted examples from the installed, generated stub.
                exec(compile(example.source, name, mode), namespace)  # noqa: S102
            if example.want:
                assert doctest.OutputChecker().check_output(
                    example.want, output.getvalue(), doctest.ELLIPSIS
                ), name
    rendered = _convert_docstring_to_markdown(doc)
    assert "<blockquote>" not in rendered, name
    assert '<div class="language-python codehilite">' in rendered, name
    if ":math:" in doc or "$$" in doc:
        assert "<marimo-tex" in rendered, name
        assert ":math:" not in rendered and "$$" not in rendered, name
    assert not re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f]", doc), name


def stub_classes(path):
    return {
        node.name: node
        for node in ast.parse(path.read_text(encoding="utf-8")).body
        if isinstance(node, ast.ClassDef)
    }


# The package stub re-exports submodules and entry points; it owns no energy class.
package_classes = stub_classes(PACKAGE_STUB)
assert not CLASSES & package_classes.keys(), CLASSES & package_classes.keys()
assert "from . import energy as energy" in PACKAGE_STUB.read_text(encoding="utf-8")
energy_classes = stub_classes(STUB)
assert CLASSES <= energy_classes.keys(), CLASSES - energy_classes.keys()
assert hep.energy.__name__ == "symbolica.community.hepkit.energy"
assert hep.energy.__doc__ and "Examples\n--------" in hep.energy.__doc__
check_doc("symbolica.community.hepkit.energy", hep.energy.__doc__)
diagram_classes = stub_classes(DIAGRAM_STUB)
assert "FeynmanDiagram" in diagram_classes and not CLASSES & diagram_classes.keys()
integrate_energy = [
    node
    for node in diagram_classes["FeynmanDiagram"].body
    if isinstance(node, ast.FunctionDef) and node.name == "integrate_energy"
]
assert len(integrate_energy) == 2, (
    "integrate_energy must keep its CFF and LTD overloads"
)

checked = 0
for cls in energy_classes.values():
    if cls.name not in CLASSES:
        continue
    native = getattr(hep.energy, cls.name)
    assert native.__module__ == "symbolica.community.hepkit.energy", cls.name
    assert not hasattr(hep, cls.name), cls.name
    setup = ast.get_docstring(cls)
    assert inspect.cleandoc(native.__doc__) == setup, cls.name
    check_doc(cls.name, setup)
    checked += 1
    for method in cls.body:
        if not isinstance(method, ast.FunctionDef):
            continue
        if method.name.startswith("_repr_") or method.name == "_display_":
            continue
        name = f"{cls.name}.{method.name}"
        doc = ast.get_docstring(method)
        # CPython slot wrappers replace __repr__/__len__ documentation with
        # generic text; their authored stub examples are still checked below.
        if not method.name.startswith("__"):
            assert inspect.cleandoc(getattr(native, method.name).__doc__) == doc, name
        args = [*method.args.args, *method.args.kwonlyargs]
        expected = {arg.arg for arg in args} - {"self", "cls"}
        if expected:
            assert doc.index("Examples\n--------") < doc.index(
                "Parameters\n----------"
            ), name
            for parameter in expected:
                assert re.search(rf"^{parameter} :", doc, re.MULTILINE), name
        check_doc(name, doc, setup)
        checked += 1

# Notebook hover must retain both overloads; qualified @typing.overload caused
# Jedi to show only LTD, even when the cell called integrate_energy(method="cff").
source = (
    "from symbolica.community import hepkit as hep\n"
    "diagram: hep.FeynmanDiagram\n"
    'diagram.integrate_energy(method="cff")'
)
method = jedi.Script(source).infer(3, 20)[0]
signatures = [signature.to_string() for signature in method.get_signatures()]
assert len(signatures) == 2, signatures
assert any("CffRepresentation" in signature for signature in signatures)
assert any("LtdRepresentation" in signature for signature in signatures)
assert method.docstring(raw=True) == inspect.cleandoc(
    hep.FeynmanDiagram.integrate_energy.__doc__
)
check_doc(
    "FeynmanDiagram.integrate_energy",
    method.docstring(raw=True),
    hep.energy.CffRepresentation.__doc__,
)
# Diagram generation keeps both numerator overloads in the stub and the notebook hover:
# numerators=True returns a FeynmanDiagramSet and numerators=False a DiagramSet.
for owner, name in (
    ("Process", "generate_diagrams"),
    ("Process", "cross_section"),
    ("AmplitudeRequest", "generate"),
    ("CrossSectionRequest", "generate"),
):
    overloads = [
        node
        for node in diagram_classes[owner].body
        if isinstance(node, ast.FunctionDef) and node.name == name
    ]
    returns = {ast.unparse(node.returns) for node in overloads}
    assert returns == {"FeynmanDiagramSet", "DiagramSet"}, (owner, name, returns)
source = (
    "from symbolica.community import hepkit as hep\n"
    "process: hep.Process\n"
    "process.generate_diagrams(loops=0)"
)
method = jedi.Script(source).infer(3, 15)[0]
signatures = [signature.to_string() for signature in method.get_signatures()]
assert len(signatures) == 2, signatures
assert any("FeynmanDiagramSet" in signature for signature in signatures)
assert any(
    "DiagramSet" in signature.replace("FeynmanDiagramSet", "")
    for signature in signatures
)
assert checked > len(CLASSES)
print(
    f"{checked} energy API docstrings: examples, native/stub parity and hover conversion passed; both overloads visible"
)
