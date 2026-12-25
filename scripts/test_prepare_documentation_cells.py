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
            previews, ["docs/products/linnet/content/quickstart-typst.typ:1"]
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
            cells.validate_contexts(entries, {entry["id"]: entry for entry in entries})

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
