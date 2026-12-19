// Direct Pyodide execution. Supports both SharedWorker (persisting Symbolica
// across documentation navigations) and dedicated Worker fallback.
let initialized;
let python;
let marimoLoaded = false;
let stage = 'imports';
let chain = Promise.resolve();
let measurementId = 0;
let activePort = null;
let pagerJavascript = null;
const pagerCodeSentPorts = new WeakSet();
const measurements = new Map();
const writtenFiles = new Set();

self.documentationMeasure = request => new Promise((resolve, reject) => {
  if (!activePort) {
    reject(Error('No active page port for graph measurement'));
    return;
  }
  const id = ++measurementId;
  measurements.set(id, {resolve, reject});
  activePort.postMessage({type: 'measure', id, request: JSON.parse(request)});
});

function syncFiles(files) {
  if (!python || !files) return;
  python.FS.mkdirTree('/project');
  for (const [path, content] of Object.entries(files)) {
    if (writtenFiles.has(path)) continue;
    const filename = '/project/' + path;
    python.FS.mkdirTree(filename.slice(0, filename.lastIndexOf('/')));
    python.FS.writeFile(filename, content);
    writtenFiles.add(path);
  }
}

async function initialize(config) {
  const runtime = new URL(config.runtime, self.location.href);
  const [{loadPyodide}, {mountNative}, lock] = await Promise.all([
    import(new URL('pyodide/pyodide.mjs', config.compilerRoot).href),
    import(new URL('native-loader.js', runtime).href),
    fetch(new URL('pyodide-lock.json', runtime)).then(r => {
      if (!r.ok) throw Error(`Python package lock: HTTP ${r.status}`);
      return r.json();
    }),
  ]);
  for (const item of Object.values(lock.packages)) {
    if (item.file_name.startsWith('__LOCAL_WHEEL__/')) {
      item.file_name = new URL('../../notebook-runtime-files/' + item.file_name.slice(16), runtime).href;
    }
  }
  stage = 'Pyodide';
  python = await loadPyodide({
    indexURL: new URL('pyodide/', config.compilerRoot).href,
    stdLibURL: new URL(config.stdlib, runtime).href,
    lockFileContents: lock,
    packageBaseUrl: new URL('wheels/', runtime).href,
  });
  stage = 'packages';
  // Load only the lightweight Symbolica support wheel; pure-Python display shims
  // below replace IPython/Marimo without unpacking ~20 extra wheels on startup.
  await python.loadPackage([new URL(config.wheel, runtime).href]);
  stage = 'native mount';
  await mountNative(python);
  stage = 'filesystem';
  syncFiles(config.files);
  python.FS.chdir('/project');
  stage = 'runtime setup';
  await python.runPythonAsync(`
import ast, base64, contextlib, hashlib, inspect, io, json, sys, traceback, types
from js import documentationMeasure
from pyodide.code import find_imports as _find_imports

_ACTIVE_MIMES = (
    "application/x-symbolica-pager",
    "text/plain",
    "text/html",
    "image/svg+xml",
    "text/latex",
    "image/png",
)
_docs_displayed = []
_docs_viewers = {}
_docs_viewer_refs = {}
_docs_viewer_serial = 0
_docs_mathml_cache = None

def _docs_mathml_types():
    global _docs_mathml_cache
    if _docs_mathml_cache is not None:
        return _docs_mathml_cache
    try:
        import symbolica.core as core
    except Exception:
        return None
    viewer_cls = getattr(core, "MathMLViewer", None)
    formatted_cls = getattr(core, "FormattedOutput", None)
    if viewer_cls is None:
        return None
    math_types = tuple(
        cls
        for name in (
            "Expression",
            "Series",
            "Polynomial",
            "NumberFieldPolynomial",
            "FiniteFieldPolynomial",
            "RationalPolynomial",
            "FiniteFieldRationalPolynomial",
            "Matrix",
        )
        if isinstance((cls := getattr(core, name, None)), type)
    )
    _docs_mathml_cache = (viewer_cls, formatted_cls, math_types)
    return _docs_mathml_cache

def _docs_release_pager(identifier):
    record = _docs_viewers.pop(identifier, None)
    if record is None:
        return
    viewer, attached_views = record
    key = id(viewer)
    ref = _docs_viewer_refs.get(key)
    try:
        for view in list(attached_views):
            try:
                viewer.handle_message({"action": "dispose", "view": view})
            except Exception:
                pass
    finally:
        if ref is not None:
            ref["count"] -= 1
            if ref["count"] <= 0:
                _docs_viewer_refs.pop(key, None)
                if ref["owned"]:
                    viewer.close()

def _docs_pager_message(identifier, message_json):
    record = _docs_viewers.get(identifier)
    if record is None:
        raise ValueError("This expression viewer has been released. Run the cell again.")
    viewer, attached_views = record
    request = json.loads(message_json)
    response = viewer.handle_message(request)
    action = request.get("action")
    if action == "attach" and "view" in request:
        attached_views.add(request["view"])
    elif action == "dispose" and "view" in request:
        attached_views.discard(request["view"])
    return json.dumps(response)

def _docs_mathml_viewer(value):
    info = _docs_mathml_types()
    if info is None:
        return None, False
    viewer_cls, formatted_cls, math_types = info
    if isinstance(value, viewer_cls):
        return value, False
    if formatted_cls is not None and isinstance(value, formatted_cls):
        viewer = value.mathml_viewer()
        return (viewer, False) if viewer is not None else (None, False)
    if isinstance(value, math_types):
        formatted = value.formatted()
        viewer = formatted.mathml_viewer()
        return (viewer, True) if viewer is not None else (None, False)
    if type(value).__name__ == "SquaredAmplitude" and callable(getattr(value, "expression", None)):
        formatted = value.expression().formatted()
        viewer = formatted.mathml_viewer()
        return (viewer, True) if viewer is not None else (None, False)
    factory = getattr(value, "mathml_viewer", None)
    if callable(factory):
        viewer = factory()
        return (viewer, True) if viewer is not None else (None, False)
    return None, False

class _RepresentationPrinter:
    def __init__(self, stream):
        self._stream = stream
    def text(self, obj):
        self._stream.write(str(obj))
    def pretty(self, obj):
        self._stream.write(_pretty(obj))
    def break_(self, sep=" "):
        self._stream.write(sep)
    def breakable(self, sep=" "):
        self._stream.write(sep)

def _pretty(obj):
    fn = getattr(obj, "_repr_pretty_", None)
    if callable(fn):
        buf = io.StringIO()
        try:
            fn(_RepresentationPrinter(buf), False)
            return buf.getvalue()
        except Exception:
            pass
    return repr(obj)

class _DisplayObject:
    def __init__(self, data=None, **kwargs):
        self.data = data

class _HTML(_DisplayObject):
    def _repr_html_(self):
        return "" if self.data is None else str(self.data)

class _SVG(_DisplayObject):
    def _repr_svg_(self):
        return "" if self.data is None else str(self.data)

class _Latex(_DisplayObject):
    def _repr_latex_(self):
        return "" if self.data is None else str(self.data)

class _Math(_DisplayObject):
    def _repr_latex_(self):
        text = "" if self.data is None else str(self.data)
        return text if text.startswith("$") else "$$" + text + "$$"

class _Pretty(_DisplayObject):
    def _repr_pretty_(self, p, cycle):
        p.text("" if self.data is None else str(self.data))

class _Image(_DisplayObject):
    def _repr_png_(self):
        return self.data

def _display(*objects, **kwargs):
    _docs_displayed.extend(objects)

# Install lightweight IPython display/pretty shims so documentation examples
# ('from IPython.display import display', 'from IPython.lib.pretty import pretty')
# run directly without downloading the full IPython wheel closure.
if "IPython" not in sys.modules:
    _ipy = types.ModuleType("IPython")
    _ipy.__path__ = []
    _ipy.get_ipython = lambda: None
    _ipy_display = types.ModuleType("IPython.display")
    _ipy_display.display = _display
    _ipy_display.HTML = _HTML
    _ipy_display.SVG = _SVG
    _ipy_display.Latex = _Latex
    _ipy_display.Math = _Math
    _ipy_display.Pretty = _Pretty
    _ipy_display.Image = _Image
    _ipy_lib = types.ModuleType("IPython.lib")
    _ipy_lib.__path__ = []
    _ipy_pretty = types.ModuleType("IPython.lib.pretty")
    _ipy_pretty.pretty = _pretty
    _ipy_pretty.RepresentationPrinter = _RepresentationPrinter
    _ipy.display = _ipy_display
    _ipy.lib = _ipy_lib
    _ipy_lib.pretty = _ipy_pretty
    sys.modules["IPython"] = _ipy
    sys.modules["IPython.display"] = _ipy_display
    sys.modules["IPython.lib"] = _ipy_lib
    sys.modules["IPython.lib.pretty"] = _ipy_pretty

def _unwrap_repr(value):
    if isinstance(value, tuple) and len(value) == 2:
        return value[0]
    return value

def _docs_format(value):
    global _docs_viewer_serial
    try:
        viewer, owned = _docs_mathml_viewer(value)
    except Exception:
        viewer, owned = None, False
    if viewer is not None:
        try:
            page = viewer.page()
            _docs_viewer_serial += 1
            viewer_id = _docs_viewer_serial
            _docs_viewers[viewer_id] = (viewer, set())
            ref = _docs_viewer_refs.setdefault(id(viewer), {"count": 0, "owned": owned})
            ref["count"] += 1
            ref["owned"] = ref["owned"] and owned
            while len(_docs_viewers) > 256:
                _docs_release_pager(next(iter(_docs_viewers)))
            return {"application/x-symbolica-pager": {"id": viewer_id, "page": page}}
        except Exception:
            if owned and id(viewer) not in _docs_viewer_refs:
                try:
                    viewer.close()
                except Exception:
                    pass
    data = {}
    bundle_fn = getattr(value, "_repr_mimebundle_", None)
    if callable(bundle_fn):
        try:
            raw = _unwrap_repr(bundle_fn(include=list(_ACTIVE_MIMES), exclude=[]))
            if isinstance(raw, dict):
                for mime in _ACTIVE_MIMES:
                    if mime in raw and raw[mime] is not None:
                        data[mime] = raw[mime]
        except Exception:
            pass
    for attr, mime in (
        ("_repr_html_", "text/html"),
        ("_repr_svg_", "image/svg+xml"),
        ("_repr_latex_", "text/latex"),
        ("_repr_png_", "image/png"),
    ):
        if mime in data:
            continue
        fn = getattr(value, attr, None)
        if callable(fn):
            try:
                rendered = _unwrap_repr(fn())
            except Exception:
                rendered = None
            if rendered is not None:
                if mime == "image/png" and isinstance(rendered, (bytes, bytearray)):
                    rendered = base64.b64encode(rendered).decode("ascii")
                data[mime] = rendered
    if "text/plain" not in data:
        data["text/plain"] = _pretty(value)
    return data

def _docs_missing_imports(source):
    return [name for name in _find_imports(source) if name not in sys.modules]

async def _docs_execute(session, sources, reset):
    namespace = {"__name__": "__main__", "display": _display}
    # Symbol attributes live in the native registry, beyond Python dictionaries.
    # Keep one stable public Symbolica namespace per documentation page.
    scope = "docs_" + hashlib.sha256(session.encode()).hexdigest()[:20]
    exec("from symbolica import set_namespace\\nset_namespace(" + repr(scope) + ")", namespace)
    outputs = []
    _docs_displayed.clear()
    def publish(data):
        filtered = {key: value for key, value in data.items() if key in _ACTIVE_MIMES}
        if filtered:
            outputs.append(filtered)
    stdout, stderr = io.StringIO(), io.StringIO()
    success = True
    with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
        try:
            for filename, source in sources:
                tree = ast.parse(source, filename=filename)
                last = tree.body.pop() if tree.body and isinstance(tree.body[-1], ast.Expr) else None
                pending = eval(compile(tree, filename, "exec", flags=ast.PyCF_ALLOW_TOP_LEVEL_AWAIT), namespace)
                if inspect.isawaitable(pending):
                    await pending
                if last is not None:
                    expression = ast.Expression(last.value)
                    value = eval(compile(expression, filename, "eval", flags=ast.PyCF_ALLOW_TOP_LEVEL_AWAIT), namespace)
                    if inspect.isawaitable(value):
                        value = await value
                    if value is not None:
                        _docs_displayed.append(value)
                for value in _docs_displayed:
                    if hasattr(value, "measurement_request") and hasattr(value, "measured"):
                        receipt = await documentationMeasure(json.dumps(value.measurement_request()))
                        value.measured(measurements=json.loads(receipt))
                    publish(_docs_format(value))
                _docs_displayed.clear()
        except BaseException:
            success = False
            traceback.print_exc()
    if stdout.getvalue():
        outputs.insert(0, {"text/plain": stdout.getvalue()})
    if stderr.getvalue():
        outputs.append({"text/plain": stderr.getvalue()})
    return json.dumps({"success": success, "outputs": outputs})
`);
}

function ensureInitialized(config) {
  if (!initialized) {
    initialized = initialize(config).catch(error => {
      initialized = null;
      throw error;
    });
  }
  return initialized.then(() => syncFiles(config.files));
}

function attachPort(port) {
  port.onmessage = ({data}) => {
    if (data.type === 'measurement') {
      const pending = measurements.get(data.id);
      if (pending) {
        measurements.delete(data.id);
        data.error ? pending.reject(Error(data.error)) : pending.resolve(JSON.stringify(data.receipt));
      }
      return;
    }
    if (data.type === 'init') {
      ensureInitialized(data.config).then(
        () => port.postMessage({type: 'ready'}),
        error => port.postMessage({type: 'error', message: stage + ': ' + String(error) + '\n' + (error.stack || JSON.stringify(error))}),
      );
      return;
    }
    if (data.type === 'pager-request') {
      chain = chain.catch(() => {}).then(async () => {
        try {
          await initialized;
          python.globals.set('_docs_pager_id', data.viewerId);
          python.globals.set('_docs_pager_msg', JSON.stringify(data.message));
          const response = JSON.parse(python.runPython('_docs_pager_message(_docs_pager_id, _docs_pager_msg)'));
          port.postMessage({type: 'pager-response', id: data.id, response});
        } catch (error) {
          port.postMessage({type: 'error', id: data.id, message: String(error)});
        }
      });
      return;
    }
    if (data.type === 'pager-release') {
      chain = chain.catch(() => {}).then(async () => {
        try {
          await initialized;
          python.globals.set('_docs_pager_id', data.viewerId);
          python.runPython('_docs_release_pager(_docs_pager_id)');
        } catch {}
      });
      return;
    }
    if (data.type !== 'run') return;
    chain = chain.catch(() => {}).then(async () => {
      activePort = port;
      try {
        await initialized;
        if (data.packages?.length) await python.loadPackage(data.packages);
        const combined = data.sources.map(([, source]) => source).join('\n');
        python.globals.set('_docs_import_probe', combined);
        const missing = JSON.parse(python.runPython('json.dumps(_docs_missing_imports(_docs_import_probe))'));
        if (missing.length) {
          await python.loadPackagesFromImports(missing.map(name => `import ${name}`).join('\n'));
        }
        // A requested cell executes in a fresh namespace with its explicitly
        // declared prerequisites. Edits to prerequisites are supplied by the host.
        const start = performance.now();
        python.globals.set('_docs_request', JSON.stringify(data));
        let parsed = JSON.parse(await python.runPythonAsync(`
_docs_data = json.loads(_docs_request)
await _docs_execute(_docs_data["session"], _docs_data["sources"], True)
`));
        // Lazily load Marimo only when an API example invokes a method that
        // imports marimo dynamically (such as ._display_(), ._mime_(), .widget()).
        if (!parsed.success && !marimoLoaded && parsed.outputs?.some(o =>
            typeof o['text/plain'] === 'string' && /No module named 'marimo'|requires marimo/.test(o['text/plain']))) {
          await python.loadPackage(['marimo']);
          python.runPython('import importlib; importlib.invalidate_caches(); import marimo');
          marimoLoaded = true;
          parsed = JSON.parse(await python.runPythonAsync(`
_docs_data = json.loads(_docs_request)
await _docs_execute(_docs_data["session"], _docs_data["sources"], True)
`));
        }
        if (parsed.outputs?.some(o => o['application/x-symbolica-pager'])) {
          if (!pagerJavascript) {
            pagerJavascript = python.runPython('__import__("symbolica").MathMLViewer.javascript()');
          }
          if (!pagerCodeSentPorts.has(port)) {
            const firstPager = parsed.outputs.find(o => o['application/x-symbolica-pager']);
            firstPager['application/x-symbolica-pager'].javascript = pagerJavascript;
            pagerCodeSentPorts.add(port);
          }
        }
        port.postMessage({type: 'result', id: data.id, milliseconds: performance.now() - start, ...parsed});
      } catch (error) {
        port.postMessage({type: 'result', id: data.id, success: false, outputs: [{'text/plain': String(error)}]});
      } finally {
        activePort = null;
      }
    });
  };
}

if ('onconnect' in self) {
  self.onconnect = event => {
    const port = event.ports[0];
    attachPort(port);
    port.start();
  };
} else {
  attachPort(self);
}
