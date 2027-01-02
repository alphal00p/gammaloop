"""Execution metadata and immutable standalone-runtime publication regressions."""

import asyncio
import importlib.util
import json
import re
import sys
import tempfile
import tomllib
import types
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

spec = importlib.util.spec_from_file_location(
    "cells", Path(__file__).with_name("prepare-documentation-cells.py")
)
cells = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cells)


class DocumentationCellsTest(unittest.TestCase):
    def test_authored_contexts_cover_current_documentation_cells(self):
        root = Path(__file__).resolve().parents[1]
        contexts = tomllib.loads((root / "docs/documentation-cells.toml").read_text())[
            "cell"
        ]
        cells.validate_contexts(cells.inventory(root), contexts)

    def test_illustration_preview_opt_in_preserves_authored_source(self):
        root = Path(__file__).resolve().parents[1]
        contexts = tomllib.loads((root / "docs/documentation-cells.toml").read_text())[
            "cell"
        ]
        previews = [
            key for key, value in contexts.items() if value.get("contentPreview")
        ]
        self.assertEqual(
            previews,
            [
                "docs/products/linnet/content/quickstart-typst.typ:1",
                "docs/products/linnet/content/typst-reference.typ:1",
            ],
        )
        entry = next(
            cell for cell in cells.inventory(root) if cell["id"] == previews[0]
        )
        self.assertIn("graph.style(g, edge-label: edge => edge.label)", entry["source"])
        self.assertIn("draw(layout(g))", entry["source"])
        self.assertNotIn("#set page", entry["source"])

    def test_fenced_api_example_retains_imports_and_multiline_statements(self):
        examples = list(
            cells.python_examples("""A docstring without an Examples heading.

```python
>>> from package import Graph
>>> graph = Graph(
...     name="diagram",
... )
>>> assert graph.name == "diagram"
```
""")
        )
        self.assertEqual(
            examples,
            [
                'from package import Graph\ngraph = Graph(\n    name="diagram",\n)\nassert graph.name == "diagram"'
            ],
        )

    def test_api_method_uses_the_displayed_class_prerequisite(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stubs = root / "docs/api/python"
            stubs.mkdir(parents=True)
            for name in cells.PYTHON_REFERENCE_STUBS:
                (stubs / (name + ".pyi")).write_text("")
            (stubs / "feynkit-community.pyi").write_text('''
class Matrix:
    """Examples
    --------
    >>> value = 2
    >>> assert value == 2
    """
    def squared(self):
        """Examples
        --------
        Using the setup in the ``Matrix`` class example:

        >>> assert value ** 2 == 4
        """
''')
            entries = cells.python_reference_inventory(root)
            parent, method = entries
            self.assertEqual(method["source"], "assert value ** 2 == 4")
            self.assertEqual(method["depends"], [parent["id"]])
            self.assertEqual(method["setup"], "")
            cells.validate_contexts(
                entries,
                {
                    entry["id"]: {"depends": entry["depends"], "setup": entry["setup"]}
                    for entry in entries
                },
            )

    def test_prerequisites_stay_within_one_language(self):
        entries = [
            {"id": "python", "language": "python"},
            {"id": "typst", "language": "typst"},
        ]
        with self.assertRaisesRegex(ValueError, "cross-language"):
            cells.validate_contexts(
                entries, {"python": {"depends": ["typst"]}, "typst": {}}
            )
        with self.assertRaisesRegex(ValueError, "Python execution context"):
            cells.validate_contexts(
                entries, {"python": {}, "typst": {"depends": ["python"]}}
            )
        cells.validate_contexts(entries, {"python": {}, "typst": {}})

    def test_displayed_linnest_prelude_matches_the_example_scope(self):
        root = Path(__file__).resolve().parents[1]
        scope = (root / "crates/linnest/typst/docs/example-scope.typ").read_text()
        bindings = scope[scope.index("#import") : scope.index("#let api-link")]
        (displayed,) = [
            cell["source"]
            for cell in cells.inventory(root)
            if cell["file"] == cells.LINNEST_MANUAL
            and cell["source"].startswith('#import "@preview/cetz')
        ]

        def tokens(text):
            return re.findall(r"[^\s(),]+", text)

        self.assertEqual(
            tokens(displayed),
            tokens(bindings.replace('"../src/', '"/crates/linnest/typst/src/')),
        )

    def test_published_linnest_prelude_provides_the_example_scope(self):
        root = Path(__file__).resolve().parents[1]
        manual = (root / cells.LINNEST_MANUAL).read_text()
        start = manual.index("=== Choose an import path")
        block = manual[manual.index("#raw(", start) : manual.index("lang:", start)]
        published = "".join(map(json.loads, re.findall(r'"(?:\\.|[^"\\])*"', block)))
        scope = (root / "crates/linnest/typst/docs/example-scope.typ").read_text()
        # The wildcard replaces the scope's selected names; the rest is the same.
        self.assertEqual(
            published.splitlines(),
            [
                '#import "@preview/cetz:0.5.1" as cetz',
                '#import "@preview/linnest:": *',
                "#import graph: *",
                "#let options = layouts.options",
            ],
        )
        for line in (published.splitlines()[index] for index in (0, 2, 3)):
            self.assertIn(line + "\n", scope)

    def test_typst_quickstart_runs_with_the_import_it_shows(self):
        root = Path(__file__).resolve().parents[1]
        page = "docs/products/linnet/content/quickstart-typst.typ"
        text = (root / page).read_text()
        shown = re.search(
            r'"#import \\"@preview/linnest:" \+ linnest-version \+ "\\": (.+)",', text
        )
        contexts = tomllib.loads((root / "docs/documentation-cells.toml").read_text())
        self.assertEqual(
            contexts["cell"][f"{page}:1"]["prefix"],
            f'#import "/crates/linnest/typst/src/lib.typ": {shown[1]}\n',
        )

    def test_linnest_manual_cells_import_files_of_the_package(self):
        root = Path(__file__).resolve().parents[1]
        package = root / "crates/linnest/typst"
        contexts = tomllib.loads((root / "docs/documentation-cells.toml").read_text())
        imports = []
        for cell in cells.inventory(root):
            if cell["file"] != cells.LINNEST_MANUAL or contexts["cell"][cell["id"]].get(
                "reason"
            ):
                continue
            # The manual evaluates each example beside itself, as cells run.
            directory = (root / cell["path"]).parent
            self.assertEqual(directory, (root / cells.LINNEST_MANUAL).parent)
            self.assertFalse((root / cell["path"]).exists())
            for target in re.findall(r'#import "([^@"][^"]*)"', cell["source"]):
                with self.subTest(cell=cell["id"], target=target):
                    # A root path would not resolve in the published package.
                    self.assertFalse(target.startswith("/"))
                    path = (directory / target).resolve()
                    self.assertTrue(path.is_relative_to(package))
                    self.assertTrue(path.is_file())
                    imports.append(target)
        self.assertEqual(imports, ["../examples/map-style.typ"] * 2)

    def test_tidy_keeps_hidden_execution_and_display_only_lines_distinct(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "crates/linnest/typst/src/graph.typ"
            source.parent.mkdir(parents=True)
            source.write_text("""/// ```example
/// >>>#let expected = 4
/// #let value = 2 * 2
/// <<<#value
/// #assert.eq(value, expected)
/// ```
""")
            (entry,) = cells.typst_reference_inventory(root)
            self.assertNotIn("expected = 4", entry["source"])
            self.assertIn("#let expected = 4", entry["execution"])
            self.assertIn("#value", entry["source"])
            self.assertNotIn("\n#value\n", entry["execution"])
            self.assertIn("#assert.eq(value, expected)", entry["execution"])
            self.assertIn("example-scope.typ", entry["prefix"])

    def test_raw_text_dedents_like_typst(self):
        for body, expected in (
            # The closing fence's own line takes part in the common indent.
            ("\n    #a\n      #b\n  ", "  #a\n    #b"),
            ("\n  #a\n    #b\n  ", "#a\n  #b"),
            # Blank interior lines do not; trailing whitespace is trimmed.
            ("\n    #a\n\n    #b   \n    ", "#a\n\n#b"),
            ("\n#a\n", "#a"),
        ):
            with self.subTest(body=body):
                self.assertEqual(cells.raw_text(body.removeprefix("\n")), expected)

    def test_linnest_manual_cells_route_to_their_published_page(self):
        root = Path(__file__).resolve().parents[1]
        manual = [
            cell
            for cell in cells.inventory(root)
            if cell["file"] == cells.LINNEST_MANUAL
        ]
        text = (root / cells.LINNEST_MANUAL).read_text()
        self.assertEqual(len(manual), len(cells.FENCES.findall(text)))
        routes = {cell["route"] for cell in manual}
        self.assertEqual(
            routes,
            {"guides/linnest/"}
            | {
                f"reference/typst/{name}/"
                for name in (
                    "graph",
                    "layout",
                    "drawing",
                    "templates",
                    "subgraph",
                    "overlays",
                    "legend",
                )
            },
        )
        for cell in manual:
            with self.subTest(cell=cell["id"]):
                self.assertEqual(cell["product"], "linnet")
                self.assertEqual(cell["prefix"], cells.LINNEST_EXAMPLE_PREFIX)
                self.assertEqual(cell["path"], cells.LINNEST_CELL_PATH)
                self.assertIs(cell["contentPreview"], True)
                self.assertNotIn("html.frame", cell["source"])
                self.assertFalse(cell["source"].startswith((" ", "\n")))
        first = text.index("```typ\n", text.index("#let linnest-guide = ["))
        self.assertEqual(manual[0]["line"], text[:first].count("\n") + 1)

    def test_linnest_manual_sections_publish_exactly_once(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            manual = root / cells.LINNEST_MANUAL
            manual.parent.mkdir(parents=True)
            page = "docs/products/linnet/content/page.typ"
            (root / page).parent.mkdir(parents=True)
            (root / page).write_text(
                f'#import "/{cells.LINNEST_MANUAL}": guide, other\n'
            )
            routes = {page: {"product": "linnet", "route": "guides/x/"}}
            manual.write_text("#let guide = [\n  ```typ\n  #a\n  ```\n]\n")
            (cell,) = cells.linnest_manual_inventory(root, routes)
            self.assertEqual(cell["source"], "#a")
            self.assertEqual(cell["route"], "guides/x/")
            twice = {**routes, page.replace("page", "copy"): routes[page]}
            (root / page.replace("page", "copy")).write_text((root / page).read_text())
            with self.assertRaisesRegex(ValueError, "on 2 pages"):
                cells.linnest_manual_inventory(root, twice)
            manual.write_text("#let hidden = [\n```typ\n#a\n```\n]\n")
            with self.assertRaisesRegex(ValueError, "on 0 pages"):
                cells.linnest_manual_inventory(root, routes)
            manual.write_text("```typ\n#a\n```\n#let guide = []\n")
            with self.assertRaisesRegex(ValueError, "outside published sections"):
                cells.linnest_manual_inventory(root, routes)

    def test_typst_reference_examples_are_fenced_and_preview_content(self):
        root = Path(__file__).resolve().parents[1]
        for path in (root / "crates").glob("*/typst/src/*.typ"):
            with self.subTest(path=path.name):
                self.assertNotRegex(path.read_text(), r"(?m)^\s*/// #example\(")
        entries = cells.typst_reference_inventory(root)
        draw = [
            entry
            for entry in entries
            if entry["file"] == "crates/linnest/typst/src/draw.typ"
        ]
        self.assertEqual(len(draw), 4)
        self.assertTrue(all(entry["contentPreview"] is True for entry in entries))
        self.assertIn("oriented-arrow", draw[-1]["source"])

    def test_context_fields_are_known_and_typed(self):
        entries = [{"id": "a", "language": "typst"}, {"id": "b"}]
        for context in (
            {"contentPreview": "yes"},
            {"prefix": 1},
            {"route": "guides/"},
            {"depends": ["b"]},
            {"setup": "import x"},
            {"packages": ["numpy"]},
        ):
            with self.subTest(context=context), self.assertRaises(ValueError):
                cells.validate_contexts(entries, {"a": context, "b": {}})
        cells.validate_contexts(
            entries,
            {
                "a": {"contentPreview": True, "prefix": "#let x = 1\n", "depends": []},
                "b": {"depends": [], "setup": "", "path": "main.py"},
            },
        )

    def test_context_rejects_cycles_missing_and_excluded_dependencies(self):
        entries = [{"id": "a"}, {"id": "b"}]
        for contexts in (
            {"a": {"depends": ["b"]}, "b": {"depends": ["a"]}},
            {"a": {"depends": ["missing"]}, "b": {}},
            {"a": {"depends": ["b"]}, "b": {"reason": "native only"}},
            {"a": {}},
        ):
            with self.subTest(contexts=contexts), self.assertRaises(ValueError):
                cells.validate_contexts(entries, contexts)
        cells.validate_contexts(entries, {"a": {"depends": ["b"]}, "b": {}})

    def test_manifest_and_publication_reject_content_mutation(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            bundle, runtime, site = (
                root / name for name in ("bundle", "runtime", "site")
            )
            bundle.mkdir()
            runtime.mkdir()
            (bundle / "python-files.json").write_text("{}")
            (bundle / "fonts.json").write_text("[]")
            (bundle / "cache-worker.js").write_text("// cache")
            (bundle / "worker.wasm").write_bytes(b"runtime bytes")
            manifest = cells.content_manifest(bundle)
            (bundle / "manifest.json").write_text(json.dumps(manifest))
            (runtime / "runtime-manifest.json").write_text(
                json.dumps(
                    {
                        "identity": "python",
                        "shared_files": {
                            "wheels/symbolica-test.whl": "wheel-hash",
                            "python_stdlib.zip": "stdlib-hash",
                        },
                    }
                )
            )
            (runtime / "wheels").mkdir()
            (runtime / "wheels/symbolica-test.whl").write_bytes(b"wheel")
            target_runtime = site / "assets/notebook-runtime/python"
            target_runtime.mkdir(parents=True)
            (target_runtime / "native-loader.js").write_text("export {}")
            (site / "assets/site.js").write_text("// site")
            cells.publish(site, runtime, bundle)
            config = (site / "assets/documentation-cells-config.json").read_bytes()
            cells.publish(site, runtime, bundle)
            self.assertEqual(
                config, (site / "assets/documentation-cells-config.json").read_bytes()
            )
            target = site / "assets/documentation-runtime" / manifest["identity"]
            (target / "worker.wasm").write_bytes(b"collision")
            with self.assertRaisesRegex(ValueError, "collision"):
                cells.publish(site, runtime, bundle)
            self.assertEqual(
                config, (site / "assets/documentation-cells-config.json").read_bytes()
            )
            (bundle / "worker.wasm").write_bytes(b"tampered")
            with self.assertRaisesRegex(ValueError, "manifest"):
                cells.publish(site, runtime, bundle)

    def test_type_stubs_expose_symbolica_community_modules(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            api = root / "docs/api/python"
            api.mkdir(parents=True)
            for name in (
                "linnet-graph.pyi",
                "feynkit-community.pyi",
                *(f"hepkit-{name}.pyi" for name in cells.HEPKIT_SUBMODULES),
                "spynso3.pyi",
            ):
                (api / name).write_text(f"# {name}\n")
            symbolica_stub = root / "symbolica.pyi"
            symbolica_stub.write_text("class Expression: ...\n")
            wheel = root / "symbolica.whl"
            with zipfile.ZipFile(wheel, "w") as archive:
                archive.writestr("symbolica/core.pyi", "class Expression: ...\n")
            stubs = cells.build_type_stubs(root, wheel, symbolica_stub)
            self.assertIn("community", stubs["symbolica/__init__.pyi"])
            self.assertEqual(
                stubs["symbolica/community/__init__.pyi"],
                "from . import graph as graph, hepkit as hepkit, tensor as tensor\n",
            )
            self.assertEqual(
                stubs["symbolica/community/hepkit/__init__.pyi"],
                "# feynkit-community.pyi\n",
            )
            # The package stub re-exports its domain submodules, so type checking
            # resolves each one from its own generated stub.
            for name in cells.HEPKIT_SUBMODULES:
                self.assertEqual(
                    stubs[f"symbolica/community/hepkit/{name}.pyi"],
                    f"# hepkit-{name}.pyi\n",
                )

    def test_python_worker_runtime_supports_display_and_mathml_pager(self):
        worker_js = (
            Path(__file__).resolve().parents[1]
            / "docs/assets/documentation-python-worker.js"
        ).read_text()
        match = re.search(r"await python\.runPythonAsync\(`([\s\S]*?)`\);", worker_js)
        self.assertIsNotNone(match)
        source = match.group(1).replace("\\\\n", "\\n")

        class FakeViewer:
            def __init__(self):
                self.closed = False
                self.messages = []

            def page(self):
                return {
                    "html": "<math><mn>1</mn></math>",
                    "start": 0,
                    "end": 1,
                    "total": 1,
                }

            def handle_message(self, message):
                self.messages.append(message)
                if message.get("action") == "next":
                    return (
                        "page",
                        {"html": "<math><mn>2</mn></math>", "start": 1, "end": 2},
                    )
                return None

            def close(self):
                self.closed = True

        class FakeFormattedOutput:
            def __init__(self, viewer):
                self._viewer = viewer

            def mathml_viewer(self):
                return self._viewer

        class FakeExpression:
            def __init__(self, viewer):
                self._viewer = viewer

            def formatted(self):
                return FakeFormattedOutput(self._viewer)

        viewer = FakeViewer()
        expr = FakeExpression(viewer)

        js_mod = types.ModuleType("js")
        js_mod.documentationMeasure = lambda request: None
        pyodide_mod = types.ModuleType("pyodide")
        pyodide_code_mod = types.ModuleType("pyodide.code")
        pyodide_code_mod.find_imports = lambda _src: []
        symbolica_core = types.ModuleType("symbolica.core")
        symbolica_core.MathMLViewer = FakeViewer
        symbolica_core.FormattedOutput = FakeFormattedOutput
        symbolica_core.Expression = FakeExpression
        symbolica_mod = types.ModuleType("symbolica")
        symbolica_mod.core = symbolica_core
        symbolica_mod.set_namespace = lambda _ns: None
        symbolica_mod.TEST_EXPR = expr

        namespace = {}
        with patch.dict(
            sys.modules,
            {
                "js": js_mod,
                "pyodide": pyodide_mod,
                "pyodide.code": pyodide_code_mod,
                "symbolica": symbolica_mod,
                "symbolica.core": symbolica_core,
            },
        ):
            exec(  # noqa: S102 -- Test executes the repository's own worker Python snippet.
                compile(source, "documentation-python-worker.py", "exec"), namespace
            )
            raw = asyncio.run(
                namespace["_docs_execute"](
                    "test-session",
                    [("cell", "from symbolica import TEST_EXPR\ndisplay(TEST_EXPR)")],
                    True,
                )
            )
            payload = json.loads(raw)
            self.assertTrue(payload["success"], payload)
            self.assertEqual(len(payload["outputs"]), 1)
            pager = payload["outputs"][0]["application/x-symbolica-pager"]
            self.assertEqual(pager["page"]["html"], "<math><mn>1</mn></math>")

            reply = json.loads(
                namespace["_docs_pager_message"](
                    pager["id"], json.dumps({"action": "next", "view": "v1"})
                )
            )
            self.assertEqual(reply[0], "page")
            self.assertEqual(reply[1]["start"], 1)

            self.assertFalse(viewer.closed)
            namespace["_docs_release_pager"](pager["id"])
            self.assertTrue(viewer.closed)


if __name__ == "__main__":
    unittest.main()
