import json
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path

SCRIPT = Path(__file__).with_name("measure-notebook-cells.py")
HEADER = "import marimo\napp = marimo.App()\n"


class CellTimingTests(unittest.TestCase):
    def collect(self, cells, name="example.py", expect_error=False):
        with tempfile.TemporaryDirectory() as directory:
            notebook = Path(directory) / name
            notebook.parent.mkdir(parents=True, exist_ok=True)
            notebook.write_text(HEADER + textwrap.dedent(cells))
            output = Path(directory) / "result.json"
            process = subprocess.run(
                [sys.executable, SCRIPT, "--notebook", notebook, "--output", output],
                capture_output=True,
                check=False,
                text=True,
            )
            if expect_error:
                self.assertNotEqual(process.returncode, 0)
                self.assertFalse(output.exists())
                return process.stderr
            self.assertEqual(process.returncode, 0, process.stderr)
            return json.loads(output.read_text())

    def test_real_setup_and_awaited_cells_in_dependency_order(self):
        receipt = self.collect(
            """
            with app.setup:
                import asyncio

            @app.cell
            def _(x):
                assert x == 17
                return

            @app.cell
            async def producer():
                await asyncio.sleep(0.015)
                x = 17
                return (x,)

            @app.cell(disabled=True)
            def disabled():
                raise RuntimeError("disabled")
            """
        )
        self.assertEqual(set(receipt["cells"]), {"setup", "uses.x", "named.producer"})
        self.assertGreaterEqual(receipt["cells"]["named.producer"], 0.015)
        self.assertTrue(all(seconds > 0 for seconds in receipt["cells"].values()))

    def test_errors_and_stopped_leaf_cannot_produce_success(self):
        self.assertIn(
            "cell error",
            self.collect(
                "@app.cell\ndef _():\n    raise ValueError('cell error')\n",
                expect_error=True,
            ),
        )
        self.assertIn(
            "did not finish",
            self.collect(
                "@app.cell\ndef _():\n    import marimo as mo\n    mo.stop(True)\n",
                expect_error=True,
            ),
        )

    def test_submitted_defaults_drive_dependent_cell(self):
        receipt = self.collect(
            """
            @app.cell
            def _():
                import marimo as mo
                batch_size = mo.ui.dropdown([1, 4], value=4)
                batches = mo.ui.slider(1, 4, value=2)
                map_scale = mo.ui.slider(0.5, 2.0, value=1.0)
                channel_alpha = mo.ui.slider(0.0, 4.0, value=2.0)
                random_seed = mo.ui.number(0, 10, value=7)
                run_integration = mo.ui.run_button()
                return (
                    batch_size,
                    batches,
                    channel_alpha,
                    map_scale,
                    random_seed,
                    run_integration,
                )

            @app.cell
            def _(batch_size, run_integration):
                assert run_integration.value is True
                assert batch_size.value == 4
                return
            """,
            "examples/notebooks/feynkit/08_numerical_cff_ltd_marimo.py",
        )
        self.assertEqual(
            receipt["settings"],
            {"batch_size": 4, "batches": 2, "scale": 1.0, "alpha": 2.0, "seed": 7},
        )
        self.assertEqual(receipt["scenario"], "submit-integration-defaults")
        self.assertEqual(len(receipt["cells"]), 2)

        baseline_receipt = self.collect(
            """
            @app.cell
            def _():
                import marimo as mo
                integration_settings = mo.ui.dictionary({
                    "size": mo.ui.dropdown([1, 4], value=4)
                }).form()
                return (integration_settings,)

            @app.cell
            def _(integration_settings):
                assert integration_settings.value == {"size": 4}
                return
            """,
            "examples/notebooks/feynkit/08_numerical_cff_ltd_marimo.py",
        )
        self.assertEqual(baseline_receipt["settings"], {"size": 4})
        self.assertEqual(baseline_receipt["scenario"], "submit-integration-defaults")
        self.assertEqual(len(baseline_receipt["cells"]), 2)

    def test_native_reference_timing_rejects_browser_fallback(self):
        error = self.collect(
            """
            @app.cell
            def oneloop_c0_reference():
                reference = None
                return (reference,)
            """,
            "examples/notebooks/feynkit/08_numerical_cff_ltd_marimo.py",
            expect_error=True,
        )
        self.assertIn("Native notebook timing requires the OneLOop C0 reference", error)

    def test_identifiers_survive_reordering_and_implementation_edits(self):
        first = "@app.cell\ndef _():\n    x = 1\n    return (x,)\n"
        second = "@app.cell\ndef _(x):\n    x + 1\n    return\n"
        third = "@app.cell\ndef _(x):\n    x * 3\n    return\n"
        baseline = self.collect(first + second + third)
        revised = self.collect(third + first.replace("x = 1", "x = 2") + second)
        self.assertEqual(baseline["labels"], revised["labels"])
        self.assertEqual(set(baseline["cells"]), set(revised["cells"]))
        self.assertEqual(len(baseline["cells"]), 3)

    def test_background_failure_in_layout_cell_fails_capture(self):
        error = self.collect(
            """
            @app.cell
            def _():
                import marimo as mo
                from ipywidgets import Widget as LayoutView
                return LayoutView, mo

            @app.cell
            def _(LayoutView, mo):
                def _animate():
                    LayoutView()
                    raise ValueError("layout worker failed")
                mo.Thread(target=_animate, daemon=True).start()
                return
            """,
            "crates/linnet-py/examples/layout_stream.py",
            expect_error=True,
        )
        self.assertIn("layout worker failed", error)
        self.assertIn("Layout animation thread failed", error)

    @staticmethod
    def _four_loop_notebook(
        *, reverse_order=False, drop_last=False, stop_on_third=False
    ):
        return f"""
            with app.setup:
                from types import SimpleNamespace
                import marimo as mo
                import time

            @app.cell
            def _():
                SPECS = [
                    ({{"g": 11}}, 8, {{"V_36": 8}}, 6),
                    ({{"g": 10}}, 16, {{"V_36": 6, "V_37": 1}}, 2),
                    ({{"g": 9}}, 6, {{"V_36": 4, "V_37": 2}}, 4),
                    ({{"d": 2, "g": 6}}, 4, {{"V_37": 3, "V_74": 2}}, 1),
                    ({{"d": 2, "g": 5, "ghG": 2}}, 1, {{"V_35": 2, "V_37": 2, "V_74": 2}}, 1),
                    ({{"g": 5, "ghG": 4}}, 1, {{"V_35": 4, "V_37": 2}}, 1),
                ]
                diagrams = []
                # Include a non-matching decoy diagram at index 0 so default index 0 is never selected.
                diagrams.append(
                    SimpleNamespace(
                        name="DECOY",
                        symmetry_factor=2,
                        internal_edges=[SimpleNamespace(particle_name="g")] * 8,
                        vertices=[SimpleNamespace(interaction="V_36")] * 4,
                    )
                )
                for content, sym, interactions, count in SPECS:
                    for copy in range(count):
                        edges = [
                            SimpleNamespace(particle_name=p)
                            for p, n in content.items()
                            for _ in range(n)
                        ]
                        verts = [
                            SimpleNamespace(interaction=v)
                            for v, n in interactions.items()
                            for _ in range(n)
                        ]
                        diagrams.append(
                            SimpleNamespace(
                                name=f"D_{{len(diagrams)}}",
                                symmetry_factor=sym,
                                internal_edges=edges,
                                vertices=verts,
                            )
                        )
                if {reverse_order!r}:
                    diagrams = list(reversed(diagrams))
                if {drop_last!r}:
                    diagrams.pop()
                generation_result = SimpleNamespace(diagrams=diagrams)
                upstream_calls = [0]
                upstream_calls[0] += 1
                return generation_result, upstream_calls

            @app.cell
            def _(generation_result):
                _options = {{
                    f"{{i + 1}}: {{d.name}}": i
                    for i, d in enumerate(generation_result.diagrams)
                }}
                topology_choice = mo.ui.dropdown(
                    options=_options,
                    value=next(iter(_options)),
                    allow_select_none=False,
                )
                seen_names = []
                return seen_names, topology_choice

            @app.cell
            def _(generation_result, seen_names, topology_choice):
                diagram = generation_result.diagrams[topology_choice.value]
                assert diagram.name != "DECOY"
                seen_names.append(diagram.name)
                if {stop_on_third!r} and len(seen_names) == 3:
                    mo.stop(True, "stopped on third representative")
                time.sleep(0.002)
                return (diagram,)

            @app.cell
            def _(diagram, upstream_calls):
                assert upstream_calls == [1]
                reduced = diagram.name
                return (reduced,)
            """

    def test_four_loop_scenario_is_order_independent_and_accumulates_downstream(self):
        path = "examples/notebooks/feynkit/05_four_loop_numerator_marimo.py"
        forward = self.collect(self._four_loop_notebook(reverse_order=False), path)
        reversed_run = self.collect(self._four_loop_notebook(reverse_order=True), path)
        self.assertEqual(forward["scenario"], "four-loop-representatives")
        self.assertEqual(reversed_run["scenario"], "four-loop-representatives")
        self.assertEqual(forward["settings"], reversed_run["settings"])
        self.assertEqual(forward["settings"]["graph_count"], 15)
        self.assertEqual(len(forward["settings"]["representatives"]), 6)
        self.assertEqual(forward["labels"], reversed_run["labels"])
        self.assertEqual(set(forward["cells"]), set(reversed_run["cells"]))
        # 15 representatives * 2 ms sleep in defines.diagram >= 30 ms accumulated.
        self.assertGreaterEqual(forward["cells"]["defines.diagram"], 0.025)
        self.assertGreaterEqual(reversed_run["cells"]["defines.diagram"], 0.025)

    def test_four_loop_scenario_rejects_missing_representative_class(self):
        path = "examples/notebooks/feynkit/05_four_loop_numerator_marimo.py"
        error = self.collect(
            self._four_loop_notebook(drop_last=True), path, expect_error=True
        )
        self.assertIn("Expected 1 four-loop diagrams matching", error)

    def test_four_loop_scenario_rejects_stop_on_later_representative(self):
        path = "examples/notebooks/feynkit/05_four_loop_numerator_marimo.py"
        error = self.collect(
            self._four_loop_notebook(stop_on_third=True), path, expect_error=True
        )
        self.assertIn("did not finish all representatives", error)

    def test_four_loop_explorer_control_drives_downstream_representatives(self):
        path = "examples/notebooks/feynkit/05_four_loop_numerator_marimo.py"
        for marimo_wrapped in (False, True):
            notebook = f"""
                with app.setup:
                    from types import SimpleNamespace
                    import time

                @app.cell
                def _():
                    SPECS = [
                        ({{"g": 11}}, 8, {{"V_36": 8}}, 6),
                        ({{"g": 10}}, 16, {{"V_36": 6, "V_37": 1}}, 2),
                        ({{"g": 9}}, 6, {{"V_36": 4, "V_37": 2}}, 4),
                        ({{"d": 2, "g": 6}}, 4, {{"V_37": 3, "V_74": 2}}, 1),
                        ({{"d": 2, "g": 5, "ghG": 2}}, 1, {{"V_35": 2, "V_37": 2, "V_74": 2}}, 1),
                        ({{"g": 5, "ghG": 4}}, 1, {{"V_35": 4, "V_37": 2}}, 1),
                    ]
                    diagrams = [
                        SimpleNamespace(
                            name="DECOY",
                            symmetry_factor=2,
                            internal_edges=[SimpleNamespace(particle_name="g")] * 8,
                            vertices=[SimpleNamespace(interaction="V_36")] * 4,
                        )
                    ]
                    for content, sym, interactions, count in SPECS:
                        for _ in range(count):
                            edges = [
                                SimpleNamespace(particle_name=p)
                                for p, n in content.items()
                                for _ in range(n)
                            ]
                            verts = [
                                SimpleNamespace(interaction=v)
                                for v, n in interactions.items()
                                for _ in range(n)
                            ]
                            diagrams.append(
                                SimpleNamespace(
                                    name=f"D_{{len(diagrams)}}",
                                    symmetry_factor=sym,
                                    internal_edges=edges,
                                    vertices=verts,
                                )
                            )
                    generation_result = SimpleNamespace(diagrams=diagrams)
                    upstream_calls = [0]
                    upstream_calls[0] += 1
                    return generation_result, upstream_calls

                @app.cell
                def _(generation_result):
                    class FakeExplorer:
                        def __init__(self, diagrams):
                            self._diagrams = diagrams
                            self.selected_index = 0

                        @property
                        def value(self):
                            if self.selected_index is None:
                                return None
                            return self._diagrams[self.selected_index]

                    class FakeMarimoUI:
                        def __init__(self, inner):
                            self.widget = inner

                        def _update(self, state):
                            self.widget.selected_index = state["selected_index"]

                        @property
                        def value(self):
                            return self.widget.value

                    raw = FakeExplorer(generation_result.diagrams)
                    explorer = FakeMarimoUI(raw) if {marimo_wrapped!r} else raw
                    return (explorer,)

                @app.cell
                def _(explorer):
                    diagram = explorer.value
                    assert diagram is not None and diagram.name != "DECOY"
                    time.sleep(0.002)
                    return (diagram,)

                @app.cell
                def _(diagram, upstream_calls):
                    assert upstream_calls == [1]
                    reduced = diagram.name
                    return (reduced,)
                """
            receipt = self.collect(notebook, path)
            self.assertEqual(receipt["scenario"], "four-loop-representatives")
            self.assertEqual(receipt["settings"]["graph_count"], 15)
            self.assertEqual(len(receipt["settings"]["representatives"]), 6)
            self.assertGreaterEqual(receipt["cells"]["defines.diagram"], 0.025)


if __name__ == "__main__":
    unittest.main()
