"""Optional notebook and headless adapters for the native prepared scene."""

import hashlib
from collections import OrderedDict
from functools import lru_cache
from threading import RLock

_widget_lock = RLock()
_metric_cache_lock = RLock()
_METRIC_CACHE = OrderedDict()
_METRIC_CACHE_MAX = 4096
_PROBE_VERSION = 1


def _metric_cache_key(request, mathml):
    style = request.get("font_style") or {}
    return (
        _PROBE_VERSION,
        request.get("font_key") or "",
        request.get("coordinate_system") or "",
        tuple(sorted(style.items())),
        mathml,
    )


def _metric_cache_lookup(request):
    labels = request.get("labels") or []
    if not labels:
        return None
    metrics = []
    with _metric_cache_lock:
        for label in labels:
            key = _metric_cache_key(request, label["mathml"])
            metric = _METRIC_CACHE.get(key)
            if metric is None:
                return None
            _METRIC_CACHE.move_to_end(key)
            metrics.append({"id": label["id"], **metric})
    return {"id": request["id"], "metrics": metrics}


def _metric_cache_record(request, receipt):
    labels = request.get("labels") or []
    metrics = receipt.get("metrics") or []
    if len(labels) != len(metrics):
        return
    by_id = {label["id"]: label["mathml"] for label in labels}
    with _metric_cache_lock:
        for item in metrics:
            mathml = by_id.get(item.get("id"))
            if mathml is None:
                continue
            key = _metric_cache_key(request, mathml)
            _METRIC_CACHE[key] = {
                "width": float(item["width"]),
                "height": float(item["height"]),
                "baseline": float(item["baseline"]),
            }
            _METRIC_CACHE.move_to_end(key)
            while len(_METRIC_CACHE) > _METRIC_CACHE_MAX:
                _METRIC_CACHE.popitem(last=False)


def _runtime_hash(js, css):
    if not js and not css:
        return ""
    h = hashlib.sha256()
    h.update((js or "").encode("utf-8"))
    h.update(b"\0")
    h.update((css or "").encode("utf-8"))
    return h.hexdigest()


def available(module):
    """Optional display dependencies are absent only when their import fails."""
    from importlib import import_module

    try:
        import_module(module)
    except ImportError:
        return False
    return True


def iframe(html, javascript):
    """Keep Marimo's isolated frame hidden until its own document is initialized."""
    import marimo

    # A hidden parent is present from the first paint. The child reveals only
    # its iframe after layout; the notebook's React-owned container stays intact.
    return marimo.iframe(f"<script>{javascript}</script>{html}").style(
        {"visibility": "hidden"}
    )


def scripts(templates, interactive):
    """Only Rust-authored templates supply executable notebook controls.

    Extract before inserting any user labels or snapshot SVG. The iframe CSP
    blocks document scripts and inline handlers; the parent runs only these exact trusted sources.
    """
    from html.parser import HTMLParser

    class Controls(HTMLParser):
        def __init__(self):
            super().__init__()
            self.active = False
            self.parts = []
            self.sources = [interactive] if interactive else []

        def handle_starttag(self, tag, attrs):
            self.active = tag == "script" and not dict(attrs).get("type")

        def handle_data(self, data):
            if self.active:
                self.parts.append(data)

        def handle_endtag(self, tag):
            if tag == "script" and self.active:
                self.sources.append("".join(self.parts))
                self.parts.clear()
                self.active = False

    parser = Controls()
    for template in templates:
        parser.feed(template)
    return list(dict.fromkeys(parser.sources))


def _marimo_comm_backend():
    """Return Marimo's direct widget comm primitives when real Marimo is loaded.

    Bypassing ``anywidget`` avoids importing ``ipywidgets`` and ``IPython`` in
    Marimo notebooks (saving ~2.5s on desktop WASM and ~18s on mobile Safari)
    while speaking the exact ``marimo-anywidget`` comm protocol.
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
    """Whether Marimo's native widget comm backend can host live widgets directly."""
    return _marimo_comm_backend() is not None


def _diagram_esm(javascript):
    import base64
    import json

    # AnyWidget loads each source through a fresh Blob URL. Importing a stable
    # inner URL gives the browser one module owner for document-scoped caches.
    module_url = "data:text/javascript;base64," + base64.b64encode(
        javascript.encode("utf-8")
    ).decode("ascii")
    module = json.dumps(module_url)
    return f"export {{ default, measure }} from {module};"


def _strip_font_block(html, font_css):
    # Only the exact block owned by native capture is transported as a
    # separate resource. Immutable exports retain their embedded font.
    if font_css:
        html = html.replace(
            '<style data-linnet-font="true"><![CDATA[' + font_css + "]]></style>",
            "",
        )
        html = html.replace(
            '<style data-linnet-font="true">' + font_css + "</style>", ""
        )
    return html


def marimo_widget(
    view,
    request,
    javascript,
    completed=None,
    scripts=(),
    runtime_js="",
    runtime_css="",
):
    """Host a live diagram widget directly on Marimo's comm without importing anywidget."""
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

    esm = _diagram_esm(javascript)
    runtime_key = _runtime_hash(runtime_js, runtime_css)

    class MarimoDiagramWidget:
        _esm = esm

        def __init__(self, owner, initial, html, script_sources):
            initial = dict(initial)
            self._font_css = initial.pop("font_css")
            self._runtime_key = runtime_key
            self._runtime_js = runtime_js
            self._runtime_css = runtime_css
            if runtime_key:
                initial["runtime_key"] = runtime_key
            self._view = owner
            self._views = set()
            self._callbacks = []
            optimistic = False
            if html is None and initial.get("pending", True):
                assumed = _metric_cache_lookup(initial)
                if assumed is not None:
                    try:
                        html = owner._widget_html(assumed)
                        initial["assumed_metrics"] = assumed["metrics"]
                        optimistic = True
                    except Exception:  # noqa: BLE001 -- Fall back to normal browser measure.
                        html = None
                if html is None:
                    try:
                        html = owner._widget_html()
                    except Exception:  # noqa: BLE001 -- Leave empty if fallback fails.
                        html = None
            rendered = (
                {
                    "id": initial["id"],
                    "html": _strip_font_block(html, self._font_css),
                    **({"optimistic": True} if optimistic else {}),
                }
                if html is not None
                else {}
            )
            self._state = {
                "request": initial,
                "rendered": rendered,
                "font": {},
                "runtime": {},
                "scripts": list(script_sources),
            }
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
                get_context().cell_lifecycle_registry.add(CommLifecycleItem(self.comm))
            except ContextNotInitializedError:
                pass
            self.on_msg(self._receive)

        @property
        def request(self):
            return self._state["request"]

        @request.setter
        def request(self, value):
            self._set_trait("request", value)

        @property
        def rendered(self):
            return self._state["rendered"]

        @rendered.setter
        def rendered(self, value):
            self._set_trait("rendered", value)

        @property
        def font(self):
            return self._state["font"]

        @font.setter
        def font(self, value):
            self._set_trait("font", value)

        @property
        def runtime(self):
            return self._state["runtime"]

        @runtime.setter
        def runtime(self, value):
            self._set_trait("runtime", value)

        @property
        def scripts(self):
            return self._state["scripts"]

        @scripts.setter
        def scripts(self, value):
            self._set_trait("scripts", value)

        def _set_trait(self, name, value):
            self._state[name] = value
            self.comm.send(
                data={"method": "update", "state": {name: value}, "buffer_paths": []},
                buffers=[],
            )

        def get_state(self):
            return dict(self._state)

        def set_state(self, state):
            if isinstance(state, dict):
                self._state.update(state)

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
            if not isinstance(content, dict):
                return
            action = content.get("action")
            if action == "attach":
                self._views.add(content["view"])
            elif action == "dispose":
                # Detaching a frontend does not close a retained widget's comm.
                self._views.discard(content["view"])
            elif action == "font" and self._view is not None:
                if content.get("key") == self.request["font_key"]:
                    self.font = {"key": self.request["font_key"], "css": self._font_css}
            elif action == "runtime" and self._view is not None:
                if self._runtime_key and content.get("key") == self._runtime_key:
                    self.runtime = {
                        "key": self._runtime_key,
                        "js": self._runtime_js,
                        "css": self._runtime_css,
                    }
            elif action == "confirm" and self._view is not None:
                receipt = content.get("measurements", {})
                if (
                    not isinstance(receipt, dict)
                    or not self.request.get("pending", True)
                    or receipt.get("id") != self.request["id"]
                ):
                    return
                try:
                    self._view.measured(measurements=receipt)
                    _metric_cache_record(self.request, receipt)
                    self.request = {**self.request, "pending": False}
                except Exception:  # noqa: BLE001, S110 -- Optimistic paint stays visible.
                    pass
            elif action == "measure" and self._view is not None:
                receipt = content.get("measurements", {})
                if (
                    not isinstance(receipt, dict)
                    or not self.request.get("pending", True)
                    or receipt.get("id") != self.request["id"]
                ):
                    return
                try:
                    snapshot = self._view.measured(measurements=receipt)
                    _metric_cache_record(self.request, receipt)
                    self.request = {**self.request, "pending": False}
                    widget_html = (
                        self._view._widget_html(receipt)
                        if self._runtime_key
                        else snapshot.to_html()
                    )
                    self.rendered = {
                        "id": self.request["id"],
                        "html": _strip_font_block(widget_html, self._font_css),
                    }
                except Exception as error:  # noqa: BLE001 -- Report failures in the widget.
                    # A reentrant/concurrent completion may already have won.
                    # Keep the initial static snapshot on malformed receipts.
                    if not self.rendered.get("html"):
                        self.rendered = {"id": self.request["id"], "error": str(error)}

        def _notebook_html(self, html):
            return _strip_font_block(html, self._font_css)

        def close(self):
            if getattr(self, "_view", None) is not None:
                self.on_msg(self._receive, remove=True)
                self._view = None
                self._font_css = ""
                self._runtime_js = ""
                self._runtime_css = ""
            self.comm.close()

    return marimo.ui.anywidget(MarimoDiagramWidget(view, request, completed, scripts))


def widget(view, request, javascript, completed=None, scripts=()):
    # Imports may release the GIL. lru_cache alone permits concurrent initial
    # misses to construct separate classes for the same source.
    with _widget_lock:
        cls = _widget_class(javascript)
    return cls(view, request, completed, scripts)


@lru_cache(maxsize=1)
def _widget_class(javascript):
    try:
        import anywidget
        import traitlets
    except ImportError as error:
        raise ImportError(
            "Notebook diagram measurement requires anywidget; "
            "install it with `python -m pip install anywidget`. "
            "Scripts can explicitly use measured(browser='chromium')."
        ) from error

    esm = _diagram_esm(javascript)

    class DiagramWidget(anywidget.AnyWidget):
        _esm = esm
        request = traitlets.Dict().tag(sync=True)
        rendered = traitlets.Dict().tag(sync=True)
        font = traitlets.Dict().tag(sync=True)
        scripts = traitlets.List(traitlets.Unicode()).tag(sync=True)

        def __init__(self, owner, initial, html, scripts):
            initial = dict(initial)
            self._font_css = initial.pop("font_css")
            super().__init__(request=initial, scripts=list(scripts))
            self._view = owner
            self._views = set()
            if html is not None:
                self.rendered = {
                    "id": self.request["id"],
                    "html": _strip_font_block(html, self._font_css),
                }
            self.on_msg(self._receive)

        def _receive(self, widget, content, buffers):
            action = content.get("action")
            if action == "attach":
                self._views.add(content["view"])
            elif action == "dispose":
                # Detaching a frontend does not close a retained widget's comm.
                self._views.discard(content["view"])
            elif action == "font" and self._view is not None:
                if content.get("key") == self.request["font_key"]:
                    self.font = {"key": self.request["font_key"], "css": self._font_css}
            elif action == "measure" and self._view is not None:
                receipt = content.get("measurements", {})
                if (
                    not isinstance(receipt, dict)
                    or not self.request.get("pending", True)
                    or receipt.get("id") != self.request["id"]
                ):
                    return
                try:
                    snapshot = self._view.measured(measurements=receipt)
                    self.request = {**self.request, "pending": False}
                    self.rendered = {
                        "id": self.request["id"],
                        "html": _strip_font_block(snapshot.to_html(), self._font_css),
                    }
                except Exception as error:  # noqa: BLE001 -- Report failures in the widget.
                    # A reentrant/concurrent completion may already have won.
                    # Keep the initial static snapshot on malformed receipts.
                    if not self.rendered.get("html"):
                        self.rendered = {"id": self.request["id"], "error": str(error)}

        def _notebook_html(self, html):
            return _strip_font_block(html, self._font_css)

        def close(self):
            if getattr(self, "_view", None) is not None:
                self.on_msg(self._receive, remove=True)
                self._view = None
                self._font_css = ""
            super().close()

    return DiagramWidget


def headless(request, javascript):
    """Measure explicitly; a five-second browser deadline raises TimeoutError."""
    import asyncio

    try:
        asyncio.get_running_loop()
    except RuntimeError:
        return _headless(request, javascript)

    # Sync Playwright owns an event loop. A notebook may already own this
    # thread's loop, so finish the explicit request in a temporary worker.
    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(
        max_workers=1, thread_name_prefix="linnet-measure"
    ) as worker:
        return worker.submit(_headless, request, javascript).result()


def _headless(request, javascript):
    try:
        from playwright.sync_api import sync_playwright
    except ImportError as error:
        raise ImportError(
            "Headless diagram measurement requires Playwright and Chromium; "
            "install `playwright` and run `python -m playwright install chromium`."
        ) from error

    with sync_playwright() as driver:
        browser = driver.chromium.launch()
        try:
            page = browser.new_page()
            # Every required byte is in the request/module. Never resolve a CDN.
            # The inline font needs no widget transfer allowance; bound browser
            # layout by the same five seconds used after notebook font transfer.
            page.route("**/*", lambda route: route.abort())
            receipt = page.evaluate(
                """async ({request, javascript}) => {
                    const url = URL.createObjectURL(new Blob([javascript],
                        {type: 'text/javascript'}));
                    let timer;
                    try {
                        const module = await import(url);
                        return await Promise.race([
                            module.measure(request),
                            new Promise((_, reject) => { timer = setTimeout(() => {
                                const error = new Error('Diagram measurement exceeded 5 seconds');
                                error.name = 'LinnetMeasurementTimeout';
                                reject(error);
                            }, 5000); }),
                        ]);
                    } catch (error) {
                        if (error.name === 'LinnetMeasurementTimeout')
                            return {__linnet_timeout: error.message};
                        throw error;
                    } finally { clearTimeout(timer); URL.revokeObjectURL(url); }
                }""",
                {"request": request, "javascript": javascript},
            )
            if "__linnet_timeout" in receipt:
                raise TimeoutError(
                    "Diagram measurement exceeded 5 seconds"
                ) from RuntimeError(receipt["__linnet_timeout"])
            return receipt
        finally:
            browser.close()
