"""Optional notebook adapter for the native collection explorer."""

from functools import lru_cache
from threading import RLock

_widget_lock = RLock()


def _diagram_index(content):
    diagram = content["diagram"]
    if isinstance(diagram, bool) or not isinstance(diagram, int):
        raise TypeError("diagram index must be an integer")
    if diagram < 0:
        raise ValueError("diagram index must be non-negative")
    return diagram


def _optional_non_negative_int(value, limit=None):
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        return None
    if limit is not None and value >= limit:
        return None
    return value


def _initial_selection(initial, limit=None):
    selection = initial.get("selection") if isinstance(initial, dict) else None
    if not isinstance(selection, dict):
        return None, None, None
    diagram = _optional_non_negative_int(selection.get("diagram"), limit)
    group = _optional_non_negative_int(selection.get("group"))
    title = selection.get("title")
    name = title if diagram is not None and isinstance(title, str) else None
    return diagram, group, name


@lru_cache(maxsize=4)
def _marimo_ui_class(anywidget_ui_base):
    class CollectionExplorerUI(anywidget_ui_base):
        """Reactive Marimo UIElement whose ``.value`` is the selected diagram."""

        def _convert_value(self, value):
            super()._convert_value(value)
            return self.widget.selected

        @property
        def value(self):
            return self.widget.selected

        def __deepcopy__(self, memo):
            return self

    return CollectionExplorerUI


def available(module):
    """Optional display dependencies are absent only when their import fails."""
    from importlib import import_module

    try:
        import_module(module)
    except ImportError:
        return False
    return True


def _marimo_comm_backend():
    """Return Marimo's direct widget comm primitives when real Marimo is loaded.

    Bypassing ``anywidget`` avoids importing ``ipywidgets`` and ``IPython`` in
    Marimo notebooks while speaking the exact ``marimo-anywidget`` comm protocol.
    """
    import sys
    import types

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


def marimo_comm_available():
    """Whether Marimo's native widget comm backend can host the explorer directly."""
    return _marimo_comm_backend() is not None


def marimo_runtime_active():
    """Whether a live Marimo runtime context is currently active."""
    backend = _marimo_comm_backend()
    if backend is None:
        return False
    marimo, _, _, _, get_context, ContextNotInitializedError = backend
    running = getattr(marimo, "running_in_notebook", None)
    if callable(running):
        try:
            if running():
                return True
        except Exception:  # noqa: BLE001 -- Treat broken probe as inactive.
            return False
    try:
        return get_context() is not None
    except ContextNotInitializedError:
        return False


def _explorer_esm(javascript, css, controls):
    import json

    return (
        f"{javascript}\n"
        f"const CONTROLS = {json.dumps(controls)};\n"
        f"const STYLES = {json.dumps(css)};\n"
    )


def marimo_widget(explorer, javascript, css, controls, initial_request="{}"):
    """Return a reactive Marimo UIElement over MarimoComm without importing anywidget."""
    import json
    from uuid import uuid4

    backend = _marimo_comm_backend()
    if backend is None:
        raise ImportError("Marimo widget comm backend is unavailable")
    (
        marimo,
        MarimoComm,
        comm_manager,
        CommLifecycleItem,
        get_context,
        ContextNotInitializedError,
    ) = backend

    esm = _explorer_esm(javascript, css, controls)

    class MarimoCollectionExplorer:
        """Relays browser requests to the native index directly over MarimoComm."""

        _esm = esm
        _css = css

        def __init__(self, owner, initial_req):
            initial = json.loads(owner.request(initial_req))
            self._len = owner.len()
            selected_index, selected_group, selected_name = _initial_selection(
                initial, self._len
            )
            self._initial = initial
            self._state = {
                "selected_index": selected_index,
                "selected_group": selected_group,
                "selected_name": selected_name,
            }
            self._explorer = owner
            self._callbacks = []
            self._model_id = uuid4().hex
            init_state = {
                "initial": initial,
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
                get_context().cell_lifecycle_registry.add(CommLifecycleItem(self.comm))
            except ContextNotInitializedError:
                pass
            self.on_msg(self._receive)

        @property
        def initial(self):
            return self._initial

        @property
        def selected_index(self):
            return self._state["selected_index"]

        @property
        def selected_group(self):
            return self._state["selected_group"]

        @property
        def selected_name(self):
            return self._state["selected_name"]

        @property
        def selected(self):
            if self._explorer is None:
                return None
            index = _optional_non_negative_int(self._state["selected_index"], self._len)
            if index is None:
                return None
            return self._explorer.diagram(index)

        @property
        def value(self):
            return self.selected

        def get_state(self):
            return dict(self._state)

        def set_state(self, state):
            if not isinstance(state, dict):
                return
            if "selected_index" in state:
                self._state["selected_index"] = _optional_non_negative_int(
                    state["selected_index"], self._len
                )
            if "selected_group" in state:
                self._state["selected_group"] = _optional_non_negative_int(
                    state["selected_group"]
                )
            if "selected_name" in state:
                name = state["selected_name"]
                self._state["selected_name"] = name if isinstance(name, str) else None

        def on_msg(self, callback, remove=False):
            if remove:
                if callback in self._callbacks:
                    self._callbacks.remove(callback)
            else:
                self._callbacks.append(callback)

        def send(self, content, buffers=None):
            self.comm.send(
                data={"method": "custom", "content": content},
                buffers=buffers or [],
            )

        def _handle_comm_msg(self, msg):
            data = (msg.get("content") or {}).get("data") or {}
            method = data.get("method")
            if method == "custom":
                content = data.get("content")
                buffers = msg.get("buffers") or []
                for callback in list(self._callbacks):
                    callback(self, content, buffers)
            elif method == "update":
                self.set_state(data.get("state"))

        def _receive(self, widget, content, buffers):
            if self._explorer is None or not isinstance(content, dict):
                return
            action = content.get("action")
            if action == "view":
                self._reply(
                    "view",
                    content,
                    lambda: json.loads(self._explorer.request(json.dumps(content))),
                )
            elif action == "term":
                self._reply(
                    "term",
                    content,
                    lambda: {"html": self._explorer.term(_diagram_index(content))},
                )
            elif action == "integrand":
                self._reply(
                    "integrand",
                    content,
                    lambda: json.loads(
                        self._explorer.integrand(_diagram_index(content))
                    ),
                )
            elif action == "font":
                font_css = self._explorer.font()
                if font_css:
                    self.send({"channel": "font", "css": font_css})

        def _reply(self, channel, content, answer):
            reply = {
                "channel": channel,
                "id": content.get("id"),
                "client": content.get("client"),
            }
            try:
                reply["payload"] = answer()
            except Exception as error:  # noqa: BLE001 -- Report failures in the widget.
                reply["error"] = str(error)
            self.send(reply)

        def close(self):
            if getattr(self, "_explorer", None) is not None:
                self.on_msg(self._receive, remove=True)
                self._explorer = None
            self.comm.close()

    raw = MarimoCollectionExplorer(explorer, initial_request)
    ui_anywidget = marimo.ui.anywidget
    if isinstance(ui_anywidget, type):
        with _widget_lock:
            ui_cls = _marimo_ui_class(ui_anywidget)
        return ui_cls(raw)
    return ui_anywidget(raw)


def marimo_live_mime(explorer, javascript, css, controls):
    """Return Marimo MIME output via MarimoComm without importing anywidget/IPython."""
    return marimo_widget(explorer, javascript, css, controls)._mime_()


def widget(explorer, javascript, css, controls, initial_request="{}"):
    import anywidget
    import traitlets

    # Imports may release the GIL. Keying by the resolved base classes keeps one
    # widget subclass in normal runs while isolating tests that swap sys.modules.
    int_trait = getattr(traitlets, "Int", traitlets.Dict)
    unicode_trait = getattr(traitlets, "Unicode", traitlets.Dict)
    with _widget_lock:
        cls = _widget_class(
            anywidget.AnyWidget,
            traitlets.Dict,
            int_trait,
            unicode_trait,
            javascript,
            css,
            controls,
        )
    return cls(explorer, initial_request)


@lru_cache(maxsize=4)
def _widget_class(
    anywidget_base, dict_trait, int_trait, unicode_trait, javascript, css, controls
):
    import json

    class CollectionExplorer(anywidget_base):
        """Relays the browser's requests to the native index; holds no diagrams."""

        # The drawing controls and stylesheet are constant, so they travel with the module.
        _esm = _explorer_esm(javascript, css, controls)
        _css = css
        # Only the first view and lightweight selection pointers are synchronized state.
        # Every later view/term/integrand reply is a custom message addressed to the view
        # that asked, so no diagram payload is ever retransmitted with state updates.
        initial = dict_trait().tag(sync=True)
        selected_index = int_trait(None, allow_none=True).tag(sync=True)
        selected_group = int_trait(None, allow_none=True).tag(sync=True)
        selected_name = unicode_trait(None, allow_none=True).tag(sync=True)

        def __init__(self, explorer, initial_request="{}"):
            initial = json.loads(explorer.request(initial_request))
            self._len = explorer.len()
            selected_index, selected_group, selected_name = _initial_selection(
                initial, self._len
            )
            super().__init__(
                initial=initial,
                selected_index=selected_index,
                selected_group=selected_group,
                selected_name=selected_name,
            )
            self._explorer = explorer
            self.on_msg(self._receive)

        @property
        def selected(self):
            if self._explorer is None:
                return None
            index = _optional_non_negative_int(self.selected_index, self._len)
            if index is None:
                return None
            return self._explorer.diagram(index)

        @property
        def value(self):
            return self.selected

        def _receive(self, widget, content, buffers):
            if self._explorer is None or not isinstance(content, dict):
                return
            action = content.get("action")
            if action == "view":
                self._reply(
                    "view",
                    content,
                    lambda: json.loads(self._explorer.request(json.dumps(content))),
                )
            elif action == "term":
                self._reply(
                    "term",
                    content,
                    lambda: {"html": self._explorer.term(_diagram_index(content))},
                )
            elif action == "integrand":
                self._reply(
                    "integrand",
                    content,
                    lambda: json.loads(
                        self._explorer.integrand(_diagram_index(content))
                    ),
                )
            elif action == "font":
                css = self._explorer.font()
                if css:
                    self.send({"channel": "font", "css": css})

        def _reply(self, channel, content, answer):
            reply = {
                "channel": channel,
                "id": content.get("id"),
                "client": content.get("client"),
            }
            try:
                reply["payload"] = answer()
            except Exception as error:  # noqa: BLE001 -- Report failures in the widget.
                reply["error"] = str(error)
            self.send(reply)

        def close(self):
            if getattr(self, "_explorer", None) is not None:
                self.on_msg(self._receive, remove=True)
                self._explorer = None
            super().close()

    return CollectionExplorer


def marimo_wrap_widget(widget_instance):
    """Wrap an AnyWidget-backed explorer in a reactive Marimo UIElement."""
    import marimo

    ui_anywidget = marimo.ui.anywidget
    if isinstance(ui_anywidget, type):
        with _widget_lock:
            ui_cls = _marimo_ui_class(ui_anywidget)
        return ui_cls(widget_instance)
    return ui_anywidget(widget_instance)


def marimo_mime(widget):
    """The ``(mimetype, data)`` pair Marimo expects from ``_mime_``."""
    return marimo_wrap_widget(widget)._mime_()
