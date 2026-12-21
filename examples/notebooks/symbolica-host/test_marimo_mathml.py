"""Unit tests for the MarimoComm MathMLViewer host bridge."""

import importlib.util
import sys
import types
import unittest
from pathlib import Path
from unittest.mock import patch


def _load_bridge():
    path = Path(__file__).resolve().parent / "python/symbolica/_marimo_mathml.py"
    spec = importlib.util.spec_from_file_location("_marimo_mathml_under_test", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class _FakeViewer:
    def __init__(self, initial_page):
        self._page = initial_page
        self.messages = []
        self.closed = False

    @staticmethod
    def javascript():
        return "export default { render() {} };"

    def page(self):
        return dict(self._page)

    def handle_message(self, message):
        self.messages.append(message)
        action = message.get("action")
        if action == "next":
            return ("page", {"html": "<math><mn>2</mn></math>", "start": 1, "end": 2})
        if action == "preview":
            return ("preview", {"html": "<math><mi>x</mi></math>"})
        if action == "dispose":
            return ("", {})
        return None

    def close(self):
        self.closed = True


class _FakeFormattedOutput:
    def __init__(self, viewer):
        self._viewer = viewer

    def mathml_viewer(self):
        return self._viewer


class _FakeExpression:
    def __init__(self, viewer):
        self._viewer = viewer

    def formatted(self):
        return _FakeFormattedOutput(self._viewer)


def _fake_marimo_env():
    sent_comms = []
    lifecycle_items = []

    class FakeMarimoComm:
        def __init__(self, *, comm_id, comm_manager, target_name, data, buffers):
            self.comm_id = comm_id
            self.comm_manager = comm_manager
            self.target_name = target_name
            self.open_data = data
            self.buffers = buffers
            self.sent = []
            self.closed = False
            self._msg_cb = None
            sent_comms.append(self)

        def on_msg(self, callback):
            self._msg_cb = callback

        def send(self, *, data, buffers):
            self.sent.append((data, buffers))

        def close(self):
            self.closed = True

        def receive(self, payload):
            if self._msg_cb is not None:
                self._msg_cb(payload)

    class FakeLifecycleItem:
        def __init__(self, comm):
            self._comm = comm

        def dispose(self, context, deletion):
            self._comm.close()
            return True

    class FakeContext:
        class _Registry:
            def add(self, item):
                lifecycle_items.append(item)

        cell_lifecycle_registry = _Registry()

    class FakeUIElement:
        def __init__(self, widget):
            self.widget = widget

        def _mime_(self):
            return (
                "text/html",
                f"<marimo-anywidget model-id='{self.widget._model_id}'/>",
            )

    marimo_mod = types.ModuleType("marimo")
    marimo_mod.ui = types.SimpleNamespace(anywidget=FakeUIElement)

    init_mod = types.ModuleType("marimo._plugins.ui._impl.anywidget.init")
    init_mod.WIDGET_COMM_MANAGER = object()
    init_mod.CommLifecycleItem = FakeLifecycleItem

    comm_mod = types.ModuleType("marimo._plugins.ui._impl.comm")
    comm_mod.MarimoComm = FakeMarimoComm

    ctx_mod = types.ModuleType("marimo._runtime.context")

    class ContextNotInitializedError(Exception):
        pass

    ctx_mod.ContextNotInitializedError = ContextNotInitializedError
    ctx_mod.get_context = lambda: FakeContext()

    fmt_mod = types.ModuleType("marimo._output.formatting")
    fmt_mod.get_formatter = lambda obj, include_opinionated=None: (
        lambda v: ("text/plain", repr(v))
    )
    fmt_mod.as_html = lambda obj: types.SimpleNamespace(
        _mime_=lambda: ("text/html", str(obj))
    )

    core_mod = types.ModuleType("symbolica.core")
    core_mod.MathMLViewer = _FakeViewer
    core_mod.FormattedOutput = _FakeFormattedOutput
    core_mod.Expression = _FakeExpression
    symbolica_mod = types.ModuleType("symbolica")
    symbolica_mod.core = core_mod

    output_mod = types.ModuleType("marimo._output")
    output_mod.formatting = fmt_mod

    modules = {
        "anywidget": None,
        "marimo": marimo_mod,
        "marimo._plugins": types.ModuleType("marimo._plugins"),
        "marimo._plugins.ui": types.ModuleType("marimo._plugins.ui"),
        "marimo._plugins.ui._impl": types.ModuleType("marimo._plugins.ui._impl"),
        "marimo._plugins.ui._impl.anywidget": types.ModuleType(
            "marimo._plugins.ui._impl.anywidget"
        ),
        "marimo._plugins.ui._impl.anywidget.init": init_mod,
        "marimo._plugins.ui._impl.comm": comm_mod,
        "marimo._runtime": types.ModuleType("marimo._runtime"),
        "marimo._runtime.context": ctx_mod,
        "marimo._output": output_mod,
        "marimo._output.formatting": fmt_mod,
        "symbolica": symbolica_mod,
        "symbolica.core": core_mod,
    }
    return modules, sent_comms, lifecycle_items, fmt_mod


class MarimoMathMLBridgeTest(unittest.TestCase):
    def test_host_viewer_relays_page_preview_and_dispose_over_marimo_comm(self):
        bridge = _load_bridge()
        modules, comms, lifecycle, _ = _fake_marimo_env()
        viewer = _FakeViewer({"html": "<math><mn>1</mn></math>", "start": 0, "end": 1})

        with patch.dict(sys.modules, modules):
            element = bridge.host_viewer(viewer, owned=True)
            self.assertIsNotNone(element)
            self.assertEqual(len(comms), 1)
            comm = comms[0]
            self.assertEqual(comm.open_data["method"], "open")
            self.assertEqual(comm.open_data["state"]["_model_module"], "anywidget")
            self.assertIn("render", comm.open_data["state"]["_esm"])
            self.assertEqual(comm.open_data["state"]["page"]["start"], 0)

            comm.receive(
                {
                    "content": {
                        "data": {"method": "custom", "content": {"action": "next"}}
                    }
                }
            )
            self.assertEqual(comm.sent[-1][0]["method"], "update")
            self.assertEqual(comm.sent[-1][0]["state"]["page"]["start"], 1)

            comm.receive(
                {
                    "content": {
                        "data": {"method": "custom", "content": {"action": "preview"}}
                    }
                }
            )
            self.assertEqual(
                comm.sent[-1][0]["state"]["preview"]["html"], "<math><mi>x</mi></math>"
            )

            self.assertFalse(viewer.closed)
            comm.receive(
                {
                    "content": {
                        "data": {"method": "custom", "content": {"action": "dispose"}}
                    }
                }
            )
            self.assertTrue(viewer.closed)
            self.assertTrue(comm.closed)

            self.assertEqual(len(lifecycle), 1)

    def test_install_intercepts_expression_and_falls_back_for_plain_formatted_output(
        self,
    ):
        bridge = _load_bridge()
        modules, comms, lifecycle, fmt_mod = _fake_marimo_env()
        viewer = _FakeViewer({"html": "<math><mi>a</mi></math>"})
        expr = _FakeExpression(viewer)
        plain = _FakeFormattedOutput(None)

        with patch.dict(sys.modules, modules):
            self.assertTrue(bridge.install())
            expr_formatter = fmt_mod.get_formatter(expr)
            mime, html = expr_formatter(expr)
            self.assertEqual(mime, "text/html")
            self.assertIn("marimo-anywidget", html)
            self.assertEqual(len(comms), 1)

            # Cell lifecycle disposal closes owned viewer and comm.
            self.assertFalse(viewer.closed)
            lifecycle[0].dispose(None, True)
            self.assertTrue(viewer.closed)
            self.assertTrue(comms[0].closed)

            # FormattedOutput without a viewer falls back cleanly to original formatter.
            plain_formatter = fmt_mod.get_formatter(plain)
            plain_mime, _ = plain_formatter(plain)
            self.assertEqual(plain_mime, "text/plain")

    def test_display_formatted_skips_when_anywidget_is_present(self):
        bridge = _load_bridge()
        modules, _, _, _ = _fake_marimo_env()
        modules["anywidget"] = types.ModuleType("anywidget")
        viewer = _FakeViewer({"html": "<math><mi>a</mi></math>"})

        with patch.dict(sys.modules, modules):
            self.assertIsNone(bridge.display_formatted(_FakeFormattedOutput(viewer)))
            self.assertFalse(bridge.install())


if __name__ == "__main__":
    unittest.main()
