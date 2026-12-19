"""Host Symbolica MathMLViewer widgets over MarimoComm without anywidget."""

from __future__ import annotations

import importlib.util
import sys
import types
from uuid import uuid4

_installed = False


def _anywidget_absent() -> bool:
    if "anywidget" in sys.modules:
        return sys.modules["anywidget"] is None
    try:
        return importlib.util.find_spec("anywidget") is None
    except (ImportError, ValueError):
        return True


def _marimo_comm_backend():
    marimo = sys.modules.get("marimo")
    if not isinstance(marimo, types.ModuleType) or not hasattr(
        getattr(marimo, "ui", None), "anywidget"
    ):
        return None
    try:
        from marimo._plugins.ui._impl.anywidget.init import (
            WIDGET_COMM_MANAGER,
            CommLifecycleItem,
        )
        from marimo._plugins.ui._impl.comm import MarimoComm
        from marimo._runtime.context import ContextNotInitializedError, get_context
    except ImportError:
        return None
    return (
        marimo,
        MarimoComm,
        WIDGET_COMM_MANAGER,
        CommLifecycleItem,
        get_context,
        ContextNotInitializedError,
    )


def _mathml_types():
    from symbolica import core

    names = (
        "Expression",
        "Series",
        "Polynomial",
        "NumberFieldPolynomial",
        "FiniteFieldPolynomial",
        "RationalPolynomial",
        "FiniteFieldRationalPolynomial",
        "Matrix",
    )
    return tuple(
        cls for name in names if isinstance((cls := getattr(core, name, None)), type)
    )


def _is_mathml_candidate(obj) -> bool:
    from symbolica import core

    if isinstance(obj, (core.MathMLViewer, core.FormattedOutput)):
        return True
    return isinstance(obj, _mathml_types())


def _viewer_for(obj):
    from symbolica import core

    if isinstance(obj, core.MathMLViewer):
        return obj, False
    if isinstance(obj, core.FormattedOutput):
        viewer = obj.mathml_viewer()
        return (viewer, False) if viewer is not None else (None, False)
    if isinstance(obj, _mathml_types()):
        formatted = obj.formatted()
        viewer = formatted.mathml_viewer()
        return (viewer, True) if viewer is not None else (None, False)
    return None, False


def host_viewer(viewer, *, owned: bool = True):
    """Wrap a Symbolica MathMLViewer in marimo.ui.anywidget over MarimoComm."""
    from symbolica import core

    backend = _marimo_comm_backend()
    if backend is None:
        return None
    (
        marimo,
        MarimoComm,
        comm_manager,
        CommLifecycleItem,
        get_context,
        ContextNotInitializedError,
    ) = backend

    esm = core.MathMLViewer.javascript()
    page = viewer.page()

    class _ViewerLifecycleItem(CommLifecycleItem):
        def __init__(self, comm, owner):
            super().__init__(comm)
            self._owner = owner

        def dispose(self, context, deletion: bool) -> bool:
            try:
                self._owner._release_viewer()
            finally:
                disposed = super().dispose(context, deletion)
            return disposed

    class _MarimoMathPages:
        _esm = esm

        def __init__(self, active_viewer, initial_page, owns_viewer: bool):
            self._viewer = active_viewer
            self._owned = owns_viewer
            self._state = {"page": initial_page, "preview": {}}
            self._model_id = uuid4().hex
            init_state = {
                **self._state,
                "_esm": self._esm,
                "_model_module": "anywidget",
            }
            self.comm = MarimoComm(
                comm_id=self._model_id,
                comm_manager=comm_manager,
                target_name="jupyter.widget",
                data={"state": init_state, "buffer_paths": [], "method": "open"},
                buffers=[],
            )
            self.comm.on_msg(self._handle_comm_msg)
            try:
                get_context().cell_lifecycle_registry.add(
                    _ViewerLifecycleItem(self.comm, self)
                )
            except ContextNotInitializedError:
                pass

        def get_state(self):
            return dict(self._state)

        def set_state(self, state):
            if isinstance(state, dict):
                self._state.update(state)

        def _set_trait(self, name: str, value):
            self._state[name] = value
            self.comm.send(
                data={
                    "method": "update",
                    "state": {name: value},
                    "buffer_paths": [],
                },
                buffers=[],
            )

        def _handle_comm_msg(self, msg):
            data = (msg.get("content") or {}).get("data") or {}
            method = data.get("method")
            if method == "update":
                self.set_state(data.get("state"))
                return
            if method != "custom" or self._viewer is None:
                return
            content = data.get("content")
            if not isinstance(content, dict):
                return
            response = self._viewer.handle_message(content)
            if response is None:
                return
            field, value = response
            if not field:
                self.close()
            else:
                self._set_trait(field, value)

        def _release_viewer(self):
            active = self._viewer
            self._viewer = None
            if active is not None and self._owned:
                active.close()

        def close(self):
            try:
                self._release_viewer()
            finally:
                self.comm.close()

    try:
        raw = _MarimoMathPages(viewer, page, owned)
    except Exception:
        if owned:
            viewer.close()
        raise
    return marimo.ui.anywidget(raw)


def display_formatted(formatted, *, owned: bool = True):
    """Return a live MarimoComm widget for FormattedOutput when anywidget is absent."""
    if not _anywidget_absent():
        return None
    viewer = formatted.mathml_viewer()
    if viewer is None:
        return None
    return host_viewer(viewer, owned=owned)


def install() -> bool:
    """Install a Marimo formatter hook for Symbolica MathMLViewer without anywidget."""
    global _installed
    if _installed or not _anywidget_absent() or _marimo_comm_backend() is None:
        return _installed
    try:
        from marimo._output import formatting
    except ImportError:
        return False

    original = formatting.get_formatter

    def get_formatter(obj, include_opinionated=None):
        if _anywidget_absent() and _is_mathml_candidate(obj):

            def format_mathml(value):
                viewer, owned = _viewer_for(value)
                if viewer is not None:
                    hosted = host_viewer(viewer, owned=owned)
                    if hosted is not None:
                        return hosted._mime_()
                    if owned:
                        viewer.close()
                fallback = original(value, include_opinionated=include_opinionated)
                if fallback is not None:
                    return fallback(value)
                return formatting.as_html(value)._mime_()

            return format_mathml
        return original(obj, include_opinionated=include_opinionated)

    formatting.get_formatter = get_formatter
    _installed = True
    return True
