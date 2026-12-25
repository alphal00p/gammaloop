(() => {
  const root = document.documentElement;
  const body = document.body;
  root.classList.add("js");
  const getDocsRoot = () => new URL(body.dataset.docsRoot || "", location.href).href;
  const getSearchIndex = () => new URL(body.dataset.searchIndex || `${body.dataset.docsRoot || ""}search-index.json`, location.href).href;
  const getSearchRoot = () => new URL(body.dataset.searchRoot || body.dataset.docsRoot || "", location.href).href;

  // Marimo copies same-origin sheets into editor shadows but strips @import.
  // Expose the shared source owner directly, and load it before mounting views.
  const sourceStylesReady = Promise.all([...document.querySelectorAll('link[rel="stylesheet"]')]
    .filter(link => new URL(link.href).pathname.endsWith('/assets/site.css'))
    .map(link => {
      // One preferred set keeps every sheet active, including in WebKit.
      // The marimo prefix also lets the runtime discover versioned CSS URLs.
      link.title = 'marimo';
      const source = document.createElement('link');
      source.rel = 'stylesheet'; source.title = 'marimo';
      const sourceURL = new URL('code.css', link.href);
      sourceURL.search = new URL(link.href).search;
      source.href = sourceURL;
      const loaded = new Promise(resolve => {
        source.onload = () => resolve(true);
        source.onerror = () => resolve(false);
      });
      link.before(source);
      return loaded;
    }));

  // The front-page tour loads its stage and styles only where a host asks for them.
  if (document.querySelector("[data-showcase]")) {
    const stylesheet = document.createElement("link");
    stylesheet.rel = "stylesheet";
    stylesheet.href = new URL("assets/showcase.css", getDocsRoot()).href;
    document.head.append(stylesheet);
    const script = document.createElement("script");
    script.src = new URL("assets/showcase.js", getDocsRoot()).href;
    document.head.append(script);
  }
  if (document.querySelector("[data-lu-workbench]")) {
    const stylesheet = document.createElement("link");
    stylesheet.rel = "stylesheet";
    stylesheet.href = new URL("assets/lu-showcase.css", getSearchRoot()).href;
    stylesheet.onload = () => {
      const script = document.createElement("script");
      script.src = new URL("assets/lu-showcase.js", getSearchRoot()).href;
      document.head.append(script);
    };
    document.head.append(stylesheet);
  }

  const searchDialog = document.querySelector("[data-search-dialog]");
  const searchInput = document.querySelector("[data-search-input]");
  const searchResults = document.querySelector("[data-search-results]");
  const searchStatus = searchResults ? document.createElement("span") : null;
  if (searchStatus) {
    searchStatus.className = "search-status";
    searchStatus.setAttribute("role", "status");
    searchResults.before(searchStatus);
  }
  const searchButtons = document.querySelectorAll("[data-search-open]");
  const themeButton = document.querySelector("[data-theme-toggle]");
  const themeColor = document.querySelector('meta[name="theme-color"]');
  let navigation;
  const siteScript = [...document.scripts].find(script => new URL(script.src || location.href).pathname.endsWith('/assets/site.js'));
  const siteScriptSrc = siteScript?.src || new URL('assets/site.js', location.href).href;
  import(new URL('navigation.js', siteScriptSrc)).then(module => {
    navigation = module.initializeNavigation();
  });

  // Islands cache their initial theme. Keep widget shadow-root boundaries in
  // sync so an initial `.light` class cannot override the documentation theme.
  const notebookThemeRoots = new WeakSet();
  const notebookTables = new WeakMap();
  let notebookIntegration;
  const syncNotebookTheme = () => {
    const theme = root.dataset.theme;
    document.querySelectorAll(".live-notebook marimo-code-editor").forEach((editor) => {
      const value = JSON.stringify(theme);
      if (editor.dataset.theme !== value) editor.dataset.theme = value;
    });
    document.querySelectorAll(".live-notebook *").forEach((widget) => {
      const shadow = widget.shadowRoot;
      if (!shadow) return;
      if (!notebookThemeRoots.has(shadow)) {
        notebookThemeRoots.add(shadow);
        notebookThemeObserver.observe(shadow, { childList: true, subtree: true });
      }
      shadow.querySelectorAll(".marimo > .contents").forEach((boundary) => {
        boundary.dataset.theme = theme;
        boundary.style.colorScheme = theme;
        boundary.classList.toggle("dark", theme === "dark");
        boundary.classList.toggle("light", theme === "light");
      });
      shadow.querySelectorAll(".documentation-type-info").forEach((popup) => {
        if (popup.dataset.codeTheme !== theme) popup.dataset.codeTheme = theme;
      });
      if (widget.matches("marimo-table")) {
        const table = shadow.querySelector("table");
        const scroll = table?.parentElement;
        if (table && scroll && notebookTables.get(widget)?.table !== table) {
          notebookTables.get(widget)?.observer.disconnect();
          const hint = shadow.querySelector(".notebook-table-scroll-hint") || document.createElement("p");
          hint.className = "notebook-table-scroll-hint";
          hint.textContent = "Scroll table horizontally →";
          shadow.querySelector('[part="table-wrapper"]').after(hint);
          const update = () => {
            if (!widget.isConnected) { observer.disconnect(); return; }
            const overflow = scroll.scrollWidth > scroll.clientWidth + 1;
            widget.toggleAttribute("data-notebook-table-overflow", overflow);
            widget.toggleAttribute("data-notebook-table-quiet", !overflow && widget.dataset.totalRows === "1" &&
              widget.dataset.pagination === "false" && !widget.hasAttribute("data-selection"));
            hint.hidden = !overflow;
            if (overflow) {
              scroll.tabIndex = 0;
              scroll.setAttribute("role", "region");
              scroll.setAttribute("aria-label", "Table; scroll horizontally to see all columns");
            } else {
              scroll.removeAttribute("tabindex");
              scroll.removeAttribute("role");
              scroll.removeAttribute("aria-label");
            }
          };
          let resizeFrame;
          const observer = new ResizeObserver(() => {
            cancelAnimationFrame(resizeFrame);
            resizeFrame = requestAnimationFrame(update);
          });
          observer.observe(scroll); observer.observe(table);
          notebookTables.set(widget, {table, observer});
          update();
        }
      }
      if (widget.matches("marimo-code-editor")) {
        const source = widget.matches("marimo-island > marimo-ui-element > marimo-code-editor");
        if (source) widget.setAttribute("data-notebook-source", "");
        notebookIntegration?.styleEditor(shadow, source);
      }
    });
  };
  const notebookThemeObserver = new MutationObserver(syncNotebookTheme);
  notebookThemeObserver.observe(root, { attributes: true, attributeFilter: ["data-theme"] });
  document.querySelectorAll(".live-notebook").forEach((notebook) => {
    notebookThemeObserver.observe(notebook, { childList: true, subtree: true });
  });

  let explicitTheme;
  try {
    const stored = localStorage.getItem("alphal00p-docs-theme");
    if (stored === "dark" || stored === "light") explicitTheme = stored;
  } catch { /* Theme selection remains usable when storage is unavailable. */ }
  const syncExplicitTheme = (force = false) => {
    if (!explicitTheme) return;
    try {
      const nativeTheme = localStorage.getItem("rustdoc-theme");
      const lastSynced = localStorage.getItem("alphal00p-rustdoc-theme-synced");
      // A later native Settings choice belongs to Rustdoc until the next site toggle.
      const followsSite = nativeTheme === lastSynced
        && localStorage.getItem("rustdoc-use-system-theme") === "false";
      if (force || nativeTheme === null || followsSite) {
        localStorage.setItem("rustdoc-use-system-theme", "false");
        localStorage.setItem("rustdoc-theme", explicitTheme);
        localStorage.setItem("alphal00p-rustdoc-theme-synced", explicitTheme);
      }
    } catch { /* Native references retain their defaults without storage. */ }
    document.querySelectorAll("a.notebook-full-link").forEach((link) => {
      const url = new URL(link.href);
      url.searchParams.set("theme", explicitTheme);
      link.href = url.href;
    });
  };
  const systemTheme = matchMedia("(prefers-color-scheme: dark)");
  const applyTheme = (theme, forceSync = false) => {
    root.dataset.theme = theme;
    syncNotebookTheme();
    syncExplicitTheme(forceSync);
    const nextTheme = theme === "dark" ? "light" : "dark";
    themeButton?.setAttribute("aria-label", `Switch to ${nextTheme} theme`);
    themeButton?.setAttribute("aria-pressed", String(theme === "dark"));
    themeColor?.setAttribute("content", theme === "dark" ? "#141419" : "#ffffff");
  };
  applyTheme(explicitTheme || (systemTheme.matches ? "dark" : "light"));
  systemTheme.addEventListener("change", ({ matches }) => {
    if (!explicitTheme) applyTheme(matches ? "dark" : "light");
  });
  themeButton?.addEventListener("click", () => {
    const theme = root.dataset.theme === "dark" ? "light" : "dark";
    explicitTheme = theme;
    applyTheme(theme, true);
    try { localStorage.setItem("alphal00p-docs-theme", theme); }
    catch { /* Keep the chosen appearance for this page. */ }
  });

  document.addEventListener("change", (event) => {
    const select = event.target.closest?.("[data-product-select]");
    if (!select || !select.value) return;
    if (document.querySelector(".docs-shell")) {
      void softNavigate(new URL(select.value, location.href).href, { push: true });
    } else {
      window.location.assign(select.value);
    }
  });

  let documentationConfiguration;
  const loadDocumentationConfiguration = () => documentationConfiguration ||= (async () => {
    const url = new URL('documentation-cells-config.json', siteScriptSrc);
    // This mutable pointer selects immutable runtime assets after publication.
    const response = await fetch(url, {cache: 'no-cache'});
    if (!response.ok) throw Error(`Documentation cell configuration: HTTP ${response.status}`);
    return {url, value: await response.json()};
  })();
  // Observe the pinned scientific worker without rewriting immutable runtime
  // assets or rewrapping fetch responses (which loses WASM code-cache metadata).
  const notebookStartup = {phase: "Starting Python…", listeners: new Set()};
  let rejectNotebookStartup;
  let resolveNotebookExecution;
  notebookStartup.failure = new Promise((_, reject) => { rejectNotebookStartup = reject; });
  // Failure may arrive before the dynamic import finishes.
  notebookStartup.failure.catch(() => {});
  const reportNotebookStartup = (phase) => {
    notebookStartup.phase = phase;
    for (const update of notebookStartup.listeners) update(phase);
  };
  const observeNotebookWorker = (runtimeURL) => {
    const workerURL = new URL("assets/worker-D7hWi02M.js", runtimeURL).href;
    const OriginalWorker = window.Worker;
    // This wrapper executes before the original module's native-loader import.
    // Preserve incoming RPC messages until that module has installed handlers.
    const observe = async (url) => {
      const send = (value) => self.postMessage({notebookStartup: value});
      const queued = [];
      const hold = (event) => { event.stopImmediatePropagation(); queued.push(event.data); };
      self.addEventListener("message", hold);
      let phase = "Loading Python environment…";
      const pending = new Map();
      const cachedUrls = new Set();
      let nextRequest = 0;
      // Distinguish local CacheStorage hits from genuine network downloads
      // without delaying fetches when CacheStorage is restricted or unavailable.
      if (typeof caches !== "undefined") {
        caches.open("alphal00p-notebook-runtime-v1")
          .then(cache => cache.keys())
          .then(keys => { for (const key of keys) cachedUrls.add(key.url); })
          .catch(() => {});
      }
      new PerformanceObserver(list => {
        for (const resource of list.getEntries()) {
          for (const [id, request] of pending) {
            if (resource.name === request.url && resource.startTime >= request.start - 1) pending.delete(id);
          }
        }
      }).observe({entryTypes: ["resource"]});
      const fetchOriginal = self.fetch;
      self.fetch = async (...args) => {
        const rawUrl = String(args[0]?.url || args[0]);
        let resolvedUrl = rawUrl;
        try { resolvedUrl = new URL(rawUrl, url).href; } catch {}
        const id = ++nextRequest;
        pending.set(id, {url: resolvedUrl, start: performance.now()});
        try {
          const response = await fetchOriginal(...args);
          if (!response.ok) {
            let pathname = resolvedUrl;
            try { pathname = new URL(resolvedUrl).pathname; } catch {}
            phase = `Runtime download returned HTTP ${response.status}: ${pathname}`;
            send({phase});
          }
          if (pending.has(id)) pending.get(id).headers = true;
          return response;
        } catch (error) {
          pending.delete(id);
          send({error: `Runtime download failed: ${error.message}`});
          throw error;
        }
      };
      self.addEventListener("unhandledrejection", (event) => send({error: String(event.reason?.message || event.reason)}));
      const errorOriginal = console.error;
      console.error = (...args) => {
        // These pinned Marimo catches log and swallow failed dependency promises,
        // leaving the session mounted but never instantiating its cells.
        if (["Failed to load notebook dependencies", "Failed to load packages from micropip"].includes(args[0])) {
          send({error: args.map(value => value?.message || String(value)).join(": ")});
        }
        errorOriginal.apply(console, args);
      };
      const compileOriginal = WebAssembly.compileStreaming;
      WebAssembly.compileStreaming = async (...args) => {
        phase = "Loading Python runtime…";
        send({phase});
        try { return await compileOriginal.apply(WebAssembly, args); }
        finally { phase = "Starting Python session…"; }
      };
      const timer = setInterval(() => {
        const span = self.t?.getSpans?.().findLast(span => !span.endTime);
        const stages = {loadPyodide: phase, "startSession.runPython": "Starting Python session…",
          "pyodide.loadPackage": "Installing example packages…", "micropip.install": "Installing example packages…"};
        const networkPending = [...pending.values()].some(request => !cachedUrls.has(request.url));
        send({phase: networkPending ? "Downloading Python and example packages…" : pending.size ? "Loading Python and example packages…" : stages[span?.name] || phase});
      }, 1000);
      self.addEventListener("message", (event) => {
        if (event.data?.notebookStartupStop) { event.stopImmediatePropagation(); clearInterval(timer); }
      });
      try {
        await import(url);
        send({loaded: true});
        self.removeEventListener("message", hold);
        for (const data of queued) self.dispatchEvent(new MessageEvent("message", {data}));
      } catch (error) {
        clearInterval(timer);
        send({error: `Notebook worker failed to load: ${error.message}`});
      }
    };
    window.Worker = class extends OriginalWorker {
      postMessage(message, ...options) {
        // Observe the exact code handed to the pinned Marimo worker, before
        // later edits or queued/running UI updates can change editor state.
        const request = message?.data;
        const command = request?.method === "bridge" && request.params?.functionName === "put_control_request"
          ? request.params.payload : null;
        if (command?.type === "execute-cells" && Array.isArray(command.cellIds) && Array.isArray(command.codes)) {
          document.dispatchEvent(new CustomEvent("notebook-execution-request", {
            detail: {appId: request.params.appId, cellIds: command.cellIds, codes: command.codes},
          }));
        }
        return super.postMessage(message, ...options);
      }
      constructor(url, options) {
        if (String(url) !== workerURL) { super(url, options); return; }
        notebookStartup.executing = new Promise(resolve => { resolveNotebookExecution = resolve; });
        const wrapper = URL.createObjectURL(new Blob([`(${observe.toString()})(${JSON.stringify(workerURL)})`], {type: "text/javascript"}));
        super(wrapper, {...options, type: "module"});
        let released = false;
        const release = () => { if (!released) { released = true; URL.revokeObjectURL(wrapper); } };
        const fail = (message) => { release(); rejectNotebookStartup(Error(message)); };
        this.addEventListener("error", (event) => fail(`Notebook worker failed: ${event.message || "module could not be loaded"}`));
        this.addEventListener("messageerror", () => fail("Notebook worker sent an unreadable message"));
        this.addEventListener("message", ({data}) => {
          if (data?.notebookStartup) {
            const value = data.notebookStartup;
            if (value.loaded) release();
            if (value.error) fail(value.error);
            if (value.phase) reportNotebookStartup(value.phase);
          }
          const rpc = data?.data;
          if (rpc?.id === "initializedError") fail(`Python initialization failed: ${rpc.payload?.error}`);
          if (rpc?.id === "kernelMessage") {
            const message = JSON.parse(rpc.payload.message);
            if (message.op === "cell-op" && ["queued", "running"].includes(message.data.status)) {
              notebookStartup.ready = true;
              resolveNotebookExecution();
              this.postMessage({notebookStartupStop: true});
              release();
            }
          }
        });
      }
    };
  };
  let notebookRuntime;
  let notebookRuntimeURL;
  let notebookIntegrationPromise;
  // Marimo 0.25.1 islands expose neither cell timings nor syntax extensions.
  // Keep this pinned bundle boundary together; review it on runtime upgrades.
  const loadNotebookIntegration = (runtimeURL) => notebookIntegrationPromise ||= Promise.all([
    import(new URL("useTheme-DzXmYZ5V.js", runtimeURL).href),
    import(new URL("cells-Cv93oav_.js", runtimeURL).href),
    loadDocumentationConfiguration().then(async ({url, value}) => {
      const module = await import(new URL('documentation-editor.js', new URL(value.compilerRoot, url)));
      return module.load(runtimeURL);
    }),
  ]).then(([{ _: store }, { d: cells }, editor]) => {
    const {EditorView, StateEffect, StateField, syntaxHighlighting, classHighlighter, highlightActiveLine, highlightActiveLineGutter, outsetGutter} = editor;
    if (!store?.get(cells)?.cellRuntime || !store.sub || !EditorView?.findFromDOM ||
        !StateEffect?.appendConfig || !StateField?.define || !syntaxHighlighting || !classHighlighter ||
        !highlightActiveLine || !highlightActiveLineGutter || !outsetGutter) {
      throw new Error("Review the pinned Marimo editor and timing integration");
    }
    // React can reconfigure an existing view on theme changes, dropping appended
    // extensions. Track the extension in editor state, rather than view identity.
    const styled = StateField.define({ create: () => true, update: () => true });
    notebookIntegration = {
      cellRuntime: (id) => store.get(cells).cellRuntime[id],
      editorSource: (element) => element && EditorView.findFromDOM(element)?.state.doc.toString(),
      focusEditor: (element) => {
        const editor = element.closest?.(".cm-editor");
        const view = editor && EditorView.findFromDOM(editor);
        if (!view) return false;
        view.focus();
        return true;
      },
      subscribe: (update) => store.sub(cells, update),
      styleEditor: (shadow, source) => {
        const element = shadow.querySelector(".cm-editor");
        const view = element && EditorView.findFromDOM(element);
        if (!view || view.state.field(styled, false)) return;
        view.dispatch({ effects: StateEffect.appendConfig.of([styled, syntaxHighlighting(classHighlighter),
          ...(source ? [highlightActiveLine(), highlightActiveLineGutter(), outsetGutter,
            EditorView.updateListener.of(update => {
              if (update.docChanged) shadow.host.dispatchEvent(new CustomEvent("notebook-source-change", {
                bubbles: true, composed: true, detail: update.state.doc.toString(),
              }));
            })] : [])]) });
        if (source) document.dispatchEvent(new CustomEvent("documentation-editor-ready", {detail: {editor: shadow.host}}));
      },
    };
    syncNotebookTheme();
    return notebookIntegration;
  }).catch((error) => {
    // An unavailable integration must not stop Python or invent durations.
    console.warn("Notebook editor styling and cell timings unavailable", error);
  });
  let notebookElementId = 0;
  const loadNotebook = async (container, pageSignal) => {
    if (pageSignal?.aborted) return;
    container.dataset.notebookState = "loading";
    const status = document.createElement("p");
    status.setAttribute("role", "status");
    status.setAttribute("aria-atomic", "true");
    status.dataset.state = "busy";
    status.textContent = "Loading notebook…";
    const notebook = document.createElement("div");
    notebook.className = "live-notebook-cells";
    notebook.setAttribute("aria-busy", "true");
    let started = false;
    let restarting = false;
    let runGeneration = 0;
    let showSetup = false;
    let unsubscribeTimings;
    const editedCode = new Map();
    const lastRunCode = new WeakMap();
    const currentCode = (island) => {
      const editor = island.querySelector(sourceSelector);
      // Prose cells have no source editor and cannot be edited. Marimo consumes
      // their source element, so a rerun of dynamic prose keeps its last code.
      if (!editor) return lastRunCode.get(island) ?? "";
      const dom = editor.shadowRoot?.querySelector(".cm-editor");
      return notebookIntegration?.editorSource(dom) ?? editedCode.get(Number(island.dataset.cellIdx))
        ?? JSON.parse(editor.dataset.initialValue || '""');
    };
    const markEdited = (island, code) => {
      if (code === lastRunCode.get(island)) delete island.dataset.notebookEdited;
      else island.dataset.notebookEdited = "true";
    };
    const sourceSelector = ":scope > marimo-ui-element > marimo-code-editor";
    const runSelector = ':scope > .relative > .absolute button:has(svg.lucide-play)';
    const toolbar = document.createElement("div");
    toolbar.className = "notebook-toolbar";
    toolbar.setAttribute("role", "region");
    toolbar.setAttribute("aria-label", "Notebook runtime controls");
    const more = document.createElement("details");
    more.className = "notebook-more";
    const summary = document.createElement("summary");
    summary.textContent = "More";
    summary.title = "Notebook options and help";
    const options = document.createElement("div");
    options.className = "notebook-options";
    more.append(summary, options);
    const closeOptions = (restoreFocus = false) => {
      if (!more.open) return;
      more.open = false;
      if (restoreFocus) summary.focus({ preventScroll: true });
    };
    document.addEventListener("keydown", (event) => {
      if (event.key === "Escape" && more.open && !searchDialog?.open) {
        event.preventDefault();
        closeOptions(true);
      }
    }, { signal: pageSignal });
    document.addEventListener("click", (event) => {
      if (!searchDialog?.open && !searchDialog?.contains(event.target) && !more.contains(event.target)) closeOptions();
    }, { signal: pageSignal });
    more.addEventListener("focusout", (event) => {
      // Modal search restores this control when it closes.
      if (!searchDialog?.open && event.relatedTarget && !more.contains(event.relatedTarget)) closeOptions();
    });
    // Reserve the viewport-wide bar's real height, including safe-area padding.
    const placeToolbar = () => {
      let bottom = 0;
      document.querySelectorAll(".notebook-toolbar").forEach((bar) => {
        bar.style.bottom = `${bottom}px`;
        bottom += bar.getBoundingClientRect().height;
      });
      document.documentElement.style.setProperty("--notebook-bar-height", `${bottom}px`);
    };
    let toolbarFrame;
    const scheduleToolbar = () => {
      if (toolbarFrame) return;
      toolbarFrame = requestAnimationFrame(() => { toolbarFrame = 0; placeToolbar(); });
    };
    const toolbarResize = new ResizeObserver(scheduleToolbar);
    toolbarResize.observe(container);
    toolbarResize.observe(toolbar);
    window.addEventListener("resize", scheduleToolbar, { signal: pageSignal });
    const runAll = document.createElement("button");
    runAll.type = "button";
    runAll.textContent = "Run all";
    runAll.title = "Start a fresh notebook session and run every cell, retaining code edits";
    runAll.disabled = true;
    const restart = document.createElement("button");
    restart.type = "button";
    restart.textContent = "Restart original";
    restart.title = "Reload the page to restart Python and run the original example, discarding edits";
    restart.disabled = false;
    restart.addEventListener("click", () => {
      // A pinned reset can be invoked far below a lazily initialized notebook.
      // Restore its viewport before reload so the fresh loader is observed.
      container.scrollIntoView({ block: "start", behavior: "instant" });
      window.location.reload();
    });
    runAll.className = "notebook-run-all";
    toolbar.append(status, runAll, more);
    options.append(restart);
    const setupToggle = document.createElement("button");
    setupToggle.type = "button";
    setupToggle.textContent = "Show setup cells";
    setupToggle.setAttribute("aria-expanded", "false");
    setupToggle.disabled = true;
    setupToggle.addEventListener("click", () => {
      showSetup = !showSetup;
      notebook.querySelectorAll("[data-notebook-setup]").forEach((cell) => cell.hidden = !showSetup);
      setupToggle.textContent = showSetup ? "Hide setup cells" : "Show setup cells";
      setupToggle.setAttribute("aria-expanded", String(showSetup));
    });
    options.prepend(setupToggle);
    container.append(toolbar);
    const help = document.createElement("p");
    help.className = "notebook-help";
    help.textContent = "Run all starts a fresh session and keeps your edits. Restart original discards your edits.";
    options.append(help);
    const updateCells = () => {
      notebook.querySelectorAll("marimo-island").forEach((island) => {
        const label = island.parentElement.querySelector(":scope > .notebook-cell-header > .notebook-cell-state");
        const state = island.dataset.status;
        const runtime = notebookIntegration?.cellRuntime(island.cellId);
        const text = ["running", "queued"].includes(state) ? state
          : island.querySelector(".text-error") ? "error"
          : island.hasAttribute("data-notebook-edited") ? "edited"
          : runtime?.stopped ? (runtime.runElapsedTimeMs === null ? "not run" : "stopped")
          : started ? "finished" : "";
        if (label && label.textContent !== text) label.textContent = text;
        if (label) label.hidden = !text;
        const busy = ["running", "queued"].includes(state);
        const timing = island.parentElement.querySelector(":scope > .notebook-cell-header > .notebook-cell-time");
        const elapsed = runtime?.runElapsedTimeMs;
        if (timing) {
          const available = started && !busy && !["running", "queued"].includes(runtime?.status) &&
            Number.isFinite(elapsed) && elapsed >= 0;
          timing.hidden = !available;
          if (available) {
            const duration = elapsed < 1 ? "<1 ms" : elapsed < 1000
              ? `${Math.round(elapsed)} ms` : `${(elapsed / 1000).toFixed(2)} s`;
            if (timing.textContent !== duration) timing.textContent = duration;
            timing.dataset.elapsedMs = String(elapsed);
            timing.setAttribute("aria-label", `Last cell execution: ${duration}`);
          } else {
            timing.removeAttribute("data-elapsed-ms");
          }
        }
        island.parentElement.setAttribute("aria-busy", String(busy));
        const run = island.parentElement.querySelector(":scope > .notebook-cell-header > .notebook-run");
        const upstreamRun = island.querySelector(runSelector);
        const disabled = busy || !started || !upstreamRun || upstreamRun.disabled;
        if (run && run.disabled !== disabled) run.disabled = disabled;
        run?.setAttribute("aria-busy", String(busy));
        const sourceToggle = island.parentElement.querySelector(":scope > .notebook-cell-header > .notebook-source-toggle");
        const source = island.querySelector(sourceSelector)?.closest("marimo-ui-element");
        if (source && sourceToggle) {
          // Marimo replaces the payload's source host during hydration.
          source.id = sourceToggle.getAttribute("aria-controls");
          source.hidden = island.dataset.notebookSourceHidden === "true";
          const action = source.hidden ? "Show source" : "Hide source";
          sourceToggle.setAttribute("aria-label", action);
          sourceToggle.title = action;
          sourceToggle.setAttribute("aria-expanded", String(!source.hidden));
        }
        // Label upstream controls; execution remains Marimo's own click handler.
        for (const [icon, name] of [["play", "Run cell"], ["copy", "Copy code"]]) {
          island.querySelectorAll(`:scope > .relative > .absolute button:has(svg.lucide-${icon})`).forEach((button) => {
            button.setAttribute("aria-label", name);
            button.title = name;
            button.dataset.notebookAction = name;
          });
        }
      });
    };
    // Marimo mirrors actual cell execution to each island's data-status.
    // Initial idle cells precede Python startup, so wait for the first run.
    const updateNotebookState = (mutations = []) => {
      if (restarting) return;
      for (const mutation of mutations) {
        if (mutation.attributeName === "data-status" &&
            ["queued", "running"].includes(mutation.target.dataset.status)) {
          markEdited(mutation.target, currentCode(mutation.target));
        }
      }
      const runtimes = [...notebook.querySelectorAll("marimo-island")]
        .map((island) => notebookIntegration?.cellRuntime(island.cellId));
      const busy = runtimes.some((runtime) => ["queued", "running"].includes(runtime?.status)) ||
        Boolean(notebook.querySelector('marimo-island:is([data-status="queued"], [data-status="running"])'));
      const failed = Boolean(notebook.querySelector("marimo-island .text-error"));
      const edited = Boolean(notebook.querySelector("[data-notebook-edited]"));
      // React may render a completed cell directly as idle. Kernel measurements
      // establish execution even when no transient busy DOM state was observed.
      started ||= busy || runtimes.some((runtime) => Number.isFinite(runtime?.runElapsedTimeMs));
      updateCells();
      runAll.disabled = busy || !started;
      if (!started && !failed) return;
      status.dataset.state = busy ? "busy" : failed ? "error" : edited ? "stale" : "ready";
      const running = [...notebook.querySelectorAll('marimo-island[data-status="running"]')];
      let message = busy ? "Running notebook…" : failed ? "A cell failed. See its error below."
        : edited ? "Code changed. Run the cell to update its results." : "Ready — all queued cells finished.";
      const setupError = notebook.querySelector('[data-notebook-setup] .text-error');
      if (setupError && !busy) message = `Notebook setup failed: ${setupError.textContent}. Setup cells contain the error details. Restart original to retry.`;
      if (running.some((island) => island.dataset.notebookPhase === "install")) {
        message = "Preparing Python packages…";
      } else if (running.some((island) => island.dataset.notebookPhase === "activate")) {
        message = "Activating Symbolica and loading its modules…";
      }
      if (status.textContent !== message) status.textContent = message;
      notebook.setAttribute("aria-busy", String(busy));
    };
    const executionObserver = new MutationObserver(updateNotebookState);
    executionObserver.observe(notebook, {
      subtree: true, childList: true, attributes: true,
      attributeFilter: ["data-status", "data-notebook-edited", "class", "disabled"],
    });
    pageSignal?.addEventListener("abort", () => {
      if (toolbarFrame) cancelAnimationFrame(toolbarFrame);
      toolbarResize.disconnect();
      executionObserver.disconnect();
      unsubscribeTimings?.();
    }, { once: true });
    document.addEventListener("notebook-execution-request", ({detail}) => {
      detail.cellIds.forEach((id, index) => {
        const island = [...notebook.querySelectorAll("marimo-island")]
          .find(island => island.cellId === id && island.dataset.appId === detail.appId);
        if (!island || typeof detail.codes[index] !== "string") return;
        lastRunCode.set(island, detail.codes[index]);
        markEdited(island, currentCode(island));
      });
    }, { signal: pageSignal });
    notebook.addEventListener("notebook-source-change", (event) => {
      const island = event.target.closest("marimo-island");
      if (!island || typeof event.detail !== "string") return;
      editedCode.set(Number(island.dataset.cellIdx), event.detail);
      markEdited(island, event.detail);
    });
    // Marimo UI elements publish their complete value with this event; native
    // input contains only DOM edits, which can be virtualized by CodeMirror.
    notebook.addEventListener("marimo-value-input", (event) => {
      const editor = event.detail?.element;
      if (!editor?.matches("marimo-code-editor")) return;
      const island = editor.closest("marimo-island");
      if (island && island.querySelector(sourceSelector) === editor && typeof event.detail.value === "string") {
        // A debounced widget value can trail a newer CodeMirror transaction.
        editedCode.set(Number(island.dataset.cellIdx),
          notebookIntegration?.editorSource(editor.shadowRoot?.querySelector(".cm-editor")) ?? event.detail.value);
      }
    }, { capture: true });
    try {
      const url = new URL(`assets/notebooks/${container.dataset.notebook}.json`, getDocsRoot());
      // Payloads contain authored source and must revalidate across site updates.
      // The runtime worker separately caches only content-addressed binaries.
      const response = await fetch(url, { cache: "no-cache", signal: pageSignal });
      if (!response.ok) throw new Error("This documentation build does not include the browser notebook assets.");
      const payload = await response.json();
      if (pageSignal?.aborted) return;
      // Islands run Python in a worker, whose URL can belong to the CDN.
      // Resolve our wheel against the version-local asset URL on this page.
      const wheel = new URL(payload.runtime_wheel || payload.wheel, url).href;
      let cells = payload.body.replaceAll("__NOTEBOOK_WHEEL_URL__", wheel);
      if (payload.dependency_wheel) {
        cells = cells.replaceAll("__DEPENDENCY_WHEEL_URL__", new URL(payload.dependency_wheel, url).href);
      }
      cells = cells.replaceAll("__SPENSO_STUB_URL__", new URL("spynso3.pyi", url).href);
      notebook.innerHTML = cells;
      const originalBody = cells;
      const replaceSession = async () => {
        restarting = true;
        runAll.disabled = true;
        status.dataset.state = "busy";
        status.textContent = "Restarting and running all cells…";
        try {
          container.dataset.notebookRuntime = notebookRuntimeURL;
      const runtime = await notebookRuntime;
          // Dispose widgets while their kernel session still accepts cleanup.
          notebook.replaceChildren();
          await new Promise(requestAnimationFrame);
          const template = document.createElement("template");
          template.innerHTML = originalBody;
          const script = template.content.querySelector('script[type="application/vnd.marimo.islands+json"]');
          const app = JSON.parse(script.textContent);
          for (const [index, code] of editedCode) app.cells[index].code = code;
          // A changed hidden bootstrap makes initialize replace the active
          // session even when the user's cells have no edits. Keeping the
          // bridge active lets late widget cleanup use its session transition.
          app.cells[0].code += `\n# Run all generation ${++runGeneration}`;
          script.textContent = JSON.stringify(app);
          started = false;
          notebook.replaceChildren(template.content);
          prepareCells();
          restarting = false;
          await runtime.initialize();
        } catch (error) {
          restarting = false;
          status.dataset.state = "error";
          status.textContent = `${error.message} Reload this page to retry.`;
          restart.disabled = false;
        }
      };
      runAll.addEventListener("click", () => void replaceSession());
      if (payload.full_notebook) {
        const full = document.createElement("a");
        full.href = new URL(payload.full_notebook, url).href;
        full.textContent = "Open full notebook";
        full.className = "notebook-full-link";
        const narrow = window.matchMedia("(max-width: 40rem)");
        const placeFullLink = () => {
          if (narrow.matches) options.insertBefore(full, help);
          else toolbar.insertBefore(full, more);
        };
        narrow.addEventListener("change", placeFullLink, { signal: pageSignal });
        placeFullLink();
        syncExplicitTheme();
      }
      const prepareCells = () => {
        // Capture hidden bootstrap code before Marimo consumes its source elements.
        notebook.querySelectorAll("marimo-island").forEach((island, index) => {
          const wrapper = document.createElement("div");
          wrapper.className = "notebook-cell";
          island.before(wrapper);
          const label = document.createElement("p");
          label.className = "notebook-cell-state";
          label.id = `notebook-state-${++notebookElementId}`;
          label.textContent = "";
          label.hidden = true;
          const header = document.createElement("div");
          header.className = "notebook-cell-header";
          header.append(label);
          const prose = payload.prose_cells?.includes(index);
          if (prose) {
            wrapper.dataset.notebookProse = "";
            // The surrounding guide already supplies the page title. Retain the
            // first prose cell's introduction and every later notebook heading.
            if (index === payload.prose_cells[0]) wrapper.dataset.notebookIntro = "";
          }
          else {
            const timing = document.createElement("span");
            timing.className = "notebook-cell-time";
            timing.title = "Last cell execution time, measured by the Python kernel; excludes queueing and startup";
            timing.hidden = true;
            header.append(timing);
            const run = document.createElement("button");
            run.type = "button";
            run.className = "notebook-run";
            run.setAttribute("aria-label", "Run cell");
            run.title = "Run cell";
            run.innerHTML = '<svg viewBox="0 0 20 20" aria-hidden="true"><path d="M6 3.5 16 10 6 16.5Z" fill="currentColor"/></svg>';
            run.setAttribute("aria-describedby", label.id);
            run.disabled = true;
            run.addEventListener("click", () => {
              island.querySelector(runSelector)?.click();
            });
            header.append(run);
          }
          wrapper.append(header, island);
          const code = decodeURIComponent(island.querySelector("marimo-cell-code")?.textContent || "")
            || JSON.parse(island.querySelector("marimo-code-editor")?.dataset.initialValue || '""');
          lastRunCode.set(island, editedCode.get(index) ?? code);
          if (code.includes("_micropip.install(")) island.dataset.notebookPhase = "install";
          else if (/^\s*(?:from|import) symbolica\b/m.test(code)) island.dataset.notebookPhase = "activate";
          // Collapse generated installation work as a whole. Source-only
          // toggles below always retain the authored cell's output.
          if (island.dataset.notebookPhase === "install" || payload.setup_cells?.includes(index)) {
            wrapper.dataset.notebookSetup = "";
            wrapper.id = `notebook-setup-${++notebookElementId}`;
            wrapper.hidden = !showSetup;
            label.hidden = false;
            const editor = island.querySelector(sourceSelector);
            if (editor) editor.dataset.disabled = "true";
          } else if (!prose) {
            const source = island.querySelector(sourceSelector)?.closest("marimo-ui-element");
            if (source && payload.hidden_source_cells?.includes(index)) {
              source.hidden = true;
              island.dataset.notebookSourceHidden = "true";
            }
            if (source) {
              source.id = `notebook-source-${++notebookElementId}`;
              const toggle = document.createElement("button");
              toggle.type = "button";
              toggle.className = "notebook-source-toggle";
              toggle.setAttribute("aria-label", source.hidden ? "Show source" : "Hide source");
              toggle.title = source.hidden ? "Show source" : "Hide source";
              toggle.innerHTML = '<svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.4" aria-hidden="true"><path d="m6 5-5 5 5 5M14 5l5 5-5 5M12 3l-4 14"/></svg>';
              toggle.setAttribute("aria-controls", source.id);
              toggle.setAttribute("aria-expanded", String(!source.hidden));
              toggle.addEventListener("click", () => {
                island.dataset.notebookSourceHidden = String(island.dataset.notebookSourceHidden !== "true");
                updateCells();
              });
              header.append(toggle);
              if (code.split("\n").length > 15) {
                const expand = document.createElement("button");
                expand.type = "button";
                expand.className = "notebook-source-expand";
                expand.textContent = "Expand code";
                expand.setAttribute("aria-expanded", "false");
                expand.setAttribute("aria-controls", source.id);
                expand.addEventListener("click", () => {
                  const expanded = expand.getAttribute("aria-expanded") !== "true";
                  island.querySelector(sourceSelector)?.toggleAttribute("data-notebook-expanded", expanded);
                  expand.setAttribute("aria-expanded", String(expanded));
                  expand.textContent = expanded ? "Collapse code" : "Expand code";
                });
                header.append(expand);
              }
            }
          }
        });
        const setup = [...notebook.querySelectorAll("[data-notebook-setup]")];
        setupToggle.disabled = setup.length === 0;
        setupToggle.setAttribute("aria-controls", setup.map((cell) => cell.id).join(" "));
        notebook.querySelectorAll("marimo-island > marimo-ui-element > marimo-code-editor").forEach((editor) => {
          editor.dataset.theme = JSON.stringify(root.dataset.theme === "dark" ? "dark" : "light");
          editor.dataset.showCopyButton = "true";
          if (container.dataset.notebook === "rendering_api") editor.dataset.maxHeight = "360";
          // Readable source while the editor's JavaScript downloads. The wrapper
          // is retained by the islands runtime; :defined hides this once mounted.
          const preview = document.createElement("pre");
          preview.className = "live-notebook-code-preview";
          const code = document.createElement("code");
          code.textContent = JSON.parse(editor.dataset.initialValue || '""');
          preview.append(code);
          editor.after(preview);
        });
      };
      prepareCells();
      status.textContent = notebookStartup.ready ? "Running notebook…" : "Loading notebook runtime…";
      container.append(notebook);
      if (!notebookRuntime) {
        const workerSetup = (async () => {
          if (!payload.cache_worker || !("serviceWorker" in navigator)) return;
          const workerURL = new URL(payload.cache_worker, url);
          // Warm navigations already have the exact immutable cache worker active;
          // check for updates in the background instead of blocking runtime boot.
          if (navigator.serviceWorker.controller?.scriptURL === workerURL.href) {
            void navigator.serviceWorker.register(workerURL, {updateViaCache: "none"}).catch(() => {});
            return;
          }
          let cacheDeadline;
          const cacheEvents = new AbortController();
          try {
            const cacheReady = (async () => {
              const registration = await navigator.serviceWorker.register(workerURL, {updateViaCache: "none"});
              const installing = registration.installing || registration.waiting;
              if (installing && installing.state !== "activated") {
                await new Promise((resolve, reject) => installing.addEventListener("statechange", () => {
                  if (installing.state === "activated") resolve();
                  else if (installing.state === "redundant") reject(new Error("Cache worker update failed"));
                }, {signal: cacheEvents.signal}));
              }
            })();
            // Caching is optional. A restricted or stalled worker must not
            // prevent the scientific runtime from starting over the network.
            await Promise.race([cacheReady, new Promise(resolve => {
              cacheDeadline = setTimeout(resolve, 2000);
            })]);
          } catch {
            // Storage and worker restrictions affect caching, not correctness.
          } finally {
            clearTimeout(cacheDeadline);
            cacheEvents.abort();
          }
        })();
        const [stylesLoaded] = await Promise.all([sourceStylesReady, workerSetup]);
        if (pageSignal?.aborted) return;
        if (!stylesLoaded.every(Boolean)) throw new Error("Source stylesheet failed to load");
        const head = new DOMParser().parseFromString(payload.head, "text/html");
        // Use the documentation fonts instead of downloading Marimo's unused
        // Fira Mono, Lora and PT Sans. Keep the runtime and math stylesheets.
        head.querySelectorAll("link").forEach((link) => {
          if (!["fonts.googleapis.com", "fonts.gstatic.com"].includes(new URL(link.href).hostname)) {
            if (link.title.startsWith('marimo')) link.title = 'marimo';
            document.head.append(link);
          }
        });
        const runtimeURL = payload.runtime ? new URL(payload.runtime, url).href : head.querySelector('script[type="module"]').src;
        notebookRuntimeURL = runtimeURL;
        observeNotebookWorker(runtimeURL);
        notebookRuntime = import(runtimeURL).catch((error) => {
          notebookRuntime = undefined;
          throw error;
        });
        void loadNotebookIntegration(runtimeURL);
      }
      container.dataset.notebookRuntime = notebookRuntimeURL;
      const runtime = await notebookRuntime;
      if (pageSignal?.aborted) return;
      void notebookIntegrationPromise.then((integration) => {
        if (pageSignal?.aborted || !integration || container.dataset.notebookState === "error") return;
        unsubscribeTimings = integration.subscribe(() => updateNotebookState());
        updateNotebookState();
      });
      addEventListener("pagehide", (event) => {
        if (!event.persisted) unsubscribeTimings?.();
      }, { signal: pageSignal });
      const startupBegan = performance.now();
      const updateStartup = (phase) => {
        container.dataset.notebookStartup = phase;
        const elapsed = Math.floor((performance.now() - startupBegan) / 1000);
        if (!started) status.textContent = phase + (elapsed >= 10 ? ` (${elapsed} s since worker startup; waiting for this step.)` : "");
      };
      if (!notebookStartup.ready) {
        notebookStartup.listeners.add(updateStartup);
        updateStartup(notebookStartup.phase);
      }
      pageSignal?.addEventListener("abort", () => notebookStartup.listeners.delete(updateStartup), { once: true });
      try {
        await Promise.race([(async () => {
          await runtime.initialized;
          if (pageSignal?.aborted) return;
          // A second notebook or soft-navigated page attaches to the warm runtime.
          await runtime.initialize();
          if (!notebookStartup.ready) await notebookStartup.executing;
        })(), notebookStartup.failure]);
      } finally { notebookStartup.listeners.delete(updateStartup); }
      if (pageSignal?.aborted) return;
      container.dataset.notebookState = "active";
    } catch (error) {
      if (pageSignal?.aborted || error?.name === "AbortError") return;
      unsubscribeTimings?.();
      executionObserver.disconnect();
      notebook.setAttribute("aria-busy", "false");
      container.dataset.notebookState = "error";
      status.dataset.state = "error";
      status.textContent = `${error.message} Reload this page to retry.`;
      restart.disabled = false;
    }
  };
  const initNotebooks = (pageSignal) => {
    const containers = [...document.querySelectorAll("[data-notebook]")];
    containers.forEach((notebook) => {
      notebookThemeObserver.observe(notebook, { childList: true, subtree: true });
    });
    if (!containers.length) return;
    const notebookObserver = new IntersectionObserver((entries, observer) => {
      for (const { target: container, isIntersecting } of entries) {
        if (!isIntersecting) continue;
        observer.unobserve(container);
        // Independent notebooks fetch together and share the same runtime import.
        void loadNotebook(container, pageSignal);
      }
    }, { rootMargin: "600px" });
    pageSignal?.addEventListener("abort", () => notebookObserver.disconnect(), { once: true });
    containers.forEach((container) => {
      // Boot visible/near-top notebooks immediately without waiting for an observer tick.
      if (container.getBoundingClientRect().top < window.innerHeight + 900) {
        void loadNotebook(container, pageSignal);
      } else {
        notebookObserver.observe(container);
      }
    });
  };

  const indexPromises = new Map();
  const getIndex = () => {
    const url = getSearchIndex();
    let promise = indexPromises.get(url);
    if (!promise) {
      promise = fetch(url)
        .then((response) => response.ok ? response.json() : [])
        .catch(() => []);
      indexPromises.set(url, promise);
    }
    return promise;
  };

  const normalizeSearch = (value) => String(value || "").normalize("NFKD").toLowerCase();
  const searchScore = (entry, query, terms) => {
    const title = normalizeSearch(entry.title);
    const summary = normalizeSearch(entry.summary);
    const kind = normalizeSearch(entry.kind);
    const text = normalizeSearch(entry.text);
    const haystack = `${title} ${summary} ${kind} ${text}`;
    if (!terms.every((term) => haystack.includes(term))) return null;

    const words = title.split(/[^a-z0-9_.:-]+/).filter(Boolean);
    let score = title === query ? 1200 : title.startsWith(query) ? 700 : title.includes(query) ? 420 : 0;
    for (const term of terms) {
      if (words.includes(term)) score += 150;
      else if (title.includes(term)) score += 90;
      if (kind.includes(term)) score += 35;
      if (summary.includes(term)) score += 15;
      if (text.includes(term)) score += 3;
    }
    if (/command|setting/.test(kind)) score += 120;
    else if (/product|tutorial|manual|guide|reference|version history|python-api|rust-api/.test(kind)) score += 80;
    else if (!/developer/.test(kind)) score += 30;
    if (/developer/.test(kind)) {
      score -= / heading/.test(kind) ? 100 : 60;
      if (!/developer current /.test(kind)) score -= 120;
    }
    return score;
  };

  let searchGeneration = 0;
  let activeSearchResult = -1;
  const setActiveSearchResult = (index, scroll = false) => {
    const links = [...(searchResults?.querySelectorAll("a") || [])];
    activeSearchResult = links.length ? (index + links.length) % links.length : -1;
    links.forEach((link, i) => link.setAttribute("aria-selected", String(i === activeSearchResult)));
    const active = links[activeSearchResult];
    if (active) {
      searchInput.setAttribute("aria-activedescendant", active.id);
      if (scroll) {
        active.scrollIntoView({ block: "nearest" });
        // The sticky search form covers the top of the dialog's scroll area.
        const searchForm = searchDialog?.querySelector(".search-form");
        const hidden = searchForm ? searchForm.getBoundingClientRect().bottom + 4 - active.getBoundingClientRect().top : 0;
        if (hidden > 0) searchDialog.scrollTop -= hidden;
      }
    } else searchInput?.removeAttribute("aria-activedescendant");
  };
  const searchKindLabel = (kind) => {
    const developer = String(kind).match(/^Developers · developer (current|proposal|archived|investigation)\b/);
    if (developer) return `Developer note · ${developer[1][0].toUpperCase()}${developer[1].slice(1)}`;
    const labels = {
      "python-api": "Python API", "rust-api": "Rust API", "typst api": "Typst API",
      "guides": "Guide", "start here": "Overview", "getting started": "Getting started",
      "version history": "Version history", "companion tools": "Companion tools",
      "settings namespace": "Settings namespace", "setting": "Setting", "command": "Command",
      "advanced": "Advanced", "product": "Overview", "reference": "Reference",
      "showcases": "Showcases", "tutorial": "Tutorial", "examples": "Examples",
      "dependency": "Dependency", "topology": "Topology", "collaboration": "Collaboration", "talk": "Talk",
    };
    return String(kind).split(" · ").map((part) => labels[part] || part).join(" · ");
  };
  const renderSearch = async (query) => {
    if (!searchResults) return;
    const generation = ++searchGeneration;
    const normalized = normalizeSearch(query.trim());
    searchResults.replaceChildren();
    searchStatus.textContent = "";
    setActiveSearchResult(-1);
    if (!normalized) {
      const hint = document.createElement("li");
      hint.className = "search-empty";
      hint.textContent = body.dataset.searchIndex
        ? "Search the product manuals and developer notes."
        : "Search tutorials, manual headings, and API entries.";
      searchResults.append(hint);
      return;
    }
    const terms = normalized.split(/\s+/);
    const index = await getIndex();
    if (generation !== searchGeneration) return;
    searchResults.replaceChildren();
    const seen = new Set();
    const matches = index
      .map((entry, index) => ({ entry, index, score: searchScore(entry, normalized, terms) }))
      .filter((match) => match.score !== null)
      .sort((left, right) => right.score - left.score ||
        left.entry.title.length - right.entry.title.length ||
        left.entry.title.localeCompare(right.entry.title) || left.index - right.index)
      .filter(({ entry }) => {
        // Shared Python modules have identical reference pages in multiple
        // product manuals. Keep one destination for the same documented object.
        const target = /python-api/.test(entry.kind)
          ? entry.href.replace(/^products\/[^/]+\/(snapshots\/[^/]+|[^/]+)\/reference\/python\//, "$1/python/")
          : entry.href;
        const key = `${target}\n${entry.title}`;
        if (seen.has(key)) return false;
        seen.add(key);
        return true;
      })
      .slice(0, 30)
      .map((match) => match.entry);
    for (const entry of matches) {
      const item = document.createElement("li");
      item.className = "search-result";
      item.setAttribute("role", "presentation");
      const link = document.createElement("a");
      link.href = new URL(entry.href, getSearchRoot()).href;
      link.id = `search-result-${generation}-${searchResults.children.length}`;
      link.setAttribute("role", "option");
      link.tabIndex = -1;
      link.addEventListener("pointermove", () => setActiveSearchResult([...searchResults.querySelectorAll("a")].indexOf(link)));
      link.addEventListener("focus", () => setActiveSearchResult([...searchResults.querySelectorAll("a")].indexOf(link)));
      const title = document.createElement("span");
      title.className = "search-result-title";
      title.textContent = entry.title;
      const kind = document.createElement("span");
      kind.className = "search-result-kind";
      kind.textContent = searchKindLabel(entry.kind);
      const summary = document.createElement("span");
      summary.className = "search-result-summary";
      summary.textContent = entry.summary || searchKindLabel(entry.kind);
      link.append(title, kind, summary);
      item.append(link);
      searchResults.append(item);
    }
    if (!matches.length) {
      const empty = document.createElement("li");
      empty.className = "search-empty";
      empty.textContent = "No matching documentation.";
      searchResults.append(empty);
    }
    searchStatus.textContent = matches.length ? `${matches.length} ${matches.length === 1 ? "result" : "results"}` : "No results";
    setActiveSearchResult(0);
  };

  let searchFocus;
  const openSearch = () => {
    if (!searchDialog || !searchInput || !searchResults) return false;
    navigation?.close();
    if (searchDialog.open) return true;
    searchFocus = document.activeElement;
    while (searchFocus?.shadowRoot?.activeElement) searchFocus = searchFocus.shadowRoot.activeElement;
    searchDialog.showModal();
    searchInput.setAttribute("aria-expanded", "true");
    searchInput.focus();
    searchInput.select();
    renderSearch(searchInput.value);
    return true;
  };
  // Set when a result already moved focus to its in-page destination.
  let searchFocusMoved = false;
  searchDialog?.addEventListener("close", () => {
    searchInput?.setAttribute("aria-expanded", "false");
    if (searchFocusMoved) {
      searchFocusMoved = false;
      return;
    }
    if (searchFocus?.isConnected && !notebookIntegration?.focusEditor(searchFocus)) {
      searchFocus.focus({ preventScroll: true });
    }
  });
  // Capture before editor keymaps and native search-input Escape handling.
  document.addEventListener("keydown", (event) => {
    if (event.key === "Escape" && searchDialog?.open) {
      event.preventDefault();
      event.stopPropagation();
      searchDialog.close();
      return;
    }
    if (event.key.toLowerCase() === "k" && (event.metaKey || event.ctrlKey) && openSearch()) {
      event.preventDefault();
      event.stopPropagation();
    }
  }, { capture: true });
  searchButtons.forEach((button) => button.addEventListener("click", openSearch));
  if (searchInput && searchResults) {
    searchResults.id ||= "documentation-search-results";
    searchResults.setAttribute("role", "listbox");
    searchResults.setAttribute("aria-label", "Documentation results");
    searchInput.setAttribute("role", "combobox");
    searchInput.setAttribute("aria-autocomplete", "list");
    searchInput.setAttribute("aria-controls", searchResults.id);
    searchInput.setAttribute("aria-expanded", "false");
    searchInput.addEventListener("keydown", (event) => {
      if (event.key === "ArrowDown" || event.key === "ArrowUp") {
        event.preventDefault();
        setActiveSearchResult(activeSearchResult + (event.key === "ArrowDown" ? 1 : -1), true);
      }
    });
    searchDialog.querySelector("form")?.addEventListener("submit", (event) => {
      event.preventDefault();
      searchResults.querySelectorAll("a")[activeSearchResult]?.click();
    });
    // A result on the current page only changes the fragment, so the modal
    // would stay open over its destination. Close it and focus the target.
    searchResults.addEventListener("click", (event) => {
      const link = event.target.closest("a[href]");
      if (!link || event.defaultPrevented || event.button !== 0 ||
        event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
      const url = new URL(link.href, location.href);
      if (url.origin !== location.origin || url.pathname !== location.pathname || !url.hash) return;
      const target = document.getElementById(fragmentId(url.hash));
      if (!target) return;
      event.preventDefault();
      searchFocusMoved = true;
      searchDialog.close();
      if (!revealReferenceFragment(url.hash)) return;
      if (location.hash !== url.hash) location.hash = url.hash;
      else target.scrollIntoView({ block: "start" });
      if (!target.matches("a[href], button, input, select, textarea, summary, [tabindex]")) {
        target.tabIndex = -1;
        target.addEventListener("blur", () => target.removeAttribute("tabindex"), { once: true });
      }
      target.focus({ preventScroll: true });
      scheduleScrollspy();
    });
    searchDialog.querySelectorAll('button[value="close"], [data-search-close]').forEach((button) => {
      button.type = "button";
      button.addEventListener("click", () => searchDialog.close());
    });
  }
  searchInput?.addEventListener("input", (event) => renderSearch(event.target.value));
  searchDialog?.addEventListener("click", (event) => {
    if (event.target === searchDialog) searchDialog.close();
  });
  document.addEventListener("keydown", (event) => {
    const shortcut = !event.composedPath().some((target) => target.isContentEditable) && (
      event.key === "/" && !event.metaKey && !event.ctrlKey && !event.altKey &&
      !/input|textarea|select/i.test(document.activeElement?.tagName)
    );
    if (shortcut && openSearch()) {
      event.preventDefault();
    }
  });

  const fragmentId = (hash) => {
    try {
      return hash ? decodeURIComponent(hash.slice(1)) : "";
    } catch {
      return "";
    }
  };
  let scheduleScrollspy = () => {};
  const initScrollspy = (signal) => {
    // Developer inline outlines are tracked even when a link lacks `.toc-link`;
    // a bare anchor there only counts when it points at a heading on this page.
    const tocHeadingIds = [];
    const tocHeadingById = new Map();
    const tocLinks = [...document.querySelectorAll(".toc-link, .developer-inline-toc a")].flatMap((link) => {
      if (!link.matches(".toc-link") && link.pathname !== location.pathname) return [];
      const id = fragmentId(link.hash);
      if (!id) return [];
      if (!tocHeadingById.has(id)) {
        const heading = document.getElementById(id);
        if (!heading) return [];
        tocHeadingById.set(id, heading);
        tocHeadingIds.push({ id, heading });
      }
      return [{ link, id }];
    });
    // A heading reached through a TOC link or fragment navigation stays preferred
    // until the reader scrolls by hand: near the page end the browser cannot lift
    // it to the reading line, and the last heading must not overrule the click.
    let navigatedHeadingId = tocHeadingById.has(fragmentId(location.hash)) ? fragmentId(location.hash) : "";
    let scrollspyFrame = 0;
    const updateScrollspy = () => {
      scrollspyFrame = 0;
      if (!tocHeadingIds.length) return;
      const visibleHeadings = tocHeadingIds.filter(({ heading }) => !heading.closest("[hidden]"));
      if (!visibleHeadings.length) return;
      const offset = (parseFloat(getComputedStyle(root).scrollPaddingTop) || 80) + 28;
      const nearBottom = window.innerHeight + window.scrollY >= document.documentElement.scrollHeight - 4;
      let activeId = visibleHeadings[0].id;
      if (nearBottom) {
        activeId = visibleHeadings[visibleHeadings.length - 1].id;
        const navigatedBox = visibleHeadings.find((entry) => entry.id === navigatedHeadingId)?.heading.getBoundingClientRect();
        const readingLimit = Math.max(offset + 120, window.innerHeight * 0.45);
        if (navigatedBox && navigatedBox.top >= 0 && (navigatedBox.top <= readingLimit || navigatedBox.bottom <= window.innerHeight)) {
          activeId = navigatedHeadingId;
        }
      } else {
        for (const { id, heading } of visibleHeadings) {
          if (heading.getBoundingClientRect().top <= offset) activeId = id;
          else break;
        }
      }
      tocLinks.forEach(({ link, id }) => {
        const active = id === activeId;
        link.classList.toggle("active", active);
        if (active) link.setAttribute("aria-current", "location");
        else link.removeAttribute("aria-current");
      });
    };
    scheduleScrollspy = () => {
      if (!scrollspyFrame) scrollspyFrame = requestAnimationFrame(updateScrollspy);
    };
    signal?.addEventListener("abort", () => {
      if (scrollspyFrame) cancelAnimationFrame(scrollspyFrame);
      scrollspyFrame = 0;
    }, { once: true });
    if (tocHeadingIds.length) {
      const releaseNavigatedHeading = () => {
        if (!navigatedHeadingId) return;
        navigatedHeadingId = "";
        scheduleScrollspy();
      };
      const scrollKeys = new Set(["ArrowDown", "ArrowUp", "PageDown", "PageUp", "Home", "End", " "]);
      addEventListener("wheel", releaseNavigatedHeading, { passive: true, signal });
      addEventListener("touchmove", releaseNavigatedHeading, { passive: true, signal });
      addEventListener("keydown", (event) => {
        if (scrollKeys.has(event.key) && !event.composedPath().some((target) =>
          target.isContentEditable || /^(input|textarea|select)$/i.test(target.tagName || ""))) {
          releaseNavigatedHeading();
        }
      }, { signal });
      // Dragging the page scrollbar targets the root element.
      addEventListener("pointerdown", (event) => {
        if (event.target === root) releaseNavigatedHeading();
      }, { signal });
      document.addEventListener("click", (event) => {
        const entry = tocLinks.find(({ link }) => link === event.target.closest?.("a[href]"));
        if (!entry) return;
        navigatedHeadingId = entry.id;
        scheduleScrollspy();
      }, { signal });
      addEventListener("scroll", scheduleScrollspy, { passive: true, signal });
      addEventListener("resize", scheduleScrollspy, { passive: true, signal });
      addEventListener("hashchange", () => {
        const id = fragmentId(location.hash);
        if (tocHeadingById.has(id)) navigatedHeadingId = id;
        scheduleScrollspy();
      }, { signal });
      // Late layout shifts (framed code, fonts, images) move headings without scrolling.
      addEventListener("load", scheduleScrollspy, { once: true, signal });
      const article = document.querySelector(".docs-article");
      if (article && "ResizeObserver" in window) {
        const articleObserver = new ResizeObserver(scheduleScrollspy);
        articleObserver.observe(article);
        signal?.addEventListener("abort", () => articleObserver.disconnect(), { once: true });
      }
      updateScrollspy();
    }
  };

  const publicationFilters = document.querySelector("[data-publication-filters]");
  if (publicationFilters) {
    const search = publicationFilters.querySelector("[data-publication-search]");
    const author = publicationFilters.querySelector("[data-publication-author]");
    const year = publicationFilters.querySelector("[data-publication-year]");
    const type = publicationFilters.querySelector("[data-publication-type]");
    const sort = publicationFilters.querySelector("[data-publication-sort]");
    const count = publicationFilters.querySelector("[data-publication-count]");
    const reset = publicationFilters.querySelector('button[type="reset"]');
    const list = document.querySelector("[data-publication-list]");
    const cards = [...document.querySelectorAll("[data-publication]")];
    const restorePublicationFilters = () => {
      const params = new URLSearchParams(location.search);
      search.value = params.get("q") || "";
      author.value = params.get("author") || "";
      year.value = params.get("year") || "";
      type.value = params.get("type") || "";
      sort.value = params.get("sort") || "newest";
    };
    restorePublicationFilters();

    const updatePublications = (historyMode = "replace") => {
      const query = search.value.trim().toLowerCase();
      const matches = cards.filter((card) => {
        const people = card.dataset.people.split(/\s+/);
        const types = card.dataset.types.split("|");
        return (!query || `${card.textContent} ${card.dataset.arxiv}`.toLowerCase().includes(query)) &&
          (!author.value || people.includes(author.value)) &&
          (!year.value || card.dataset.year === year.value) &&
          (!type.value || types.includes(type.value));
      });
      const visible = new Set(matches);
      cards.forEach((card) => card.hidden = !visible.has(card));
      const ordered = [...cards].sort((left, right) => sort.value === "cited"
        ? Number(right.dataset.citations) - Number(left.dataset.citations) || right.dataset.date.localeCompare(left.dataset.date)
        : right.dataset.date.localeCompare(left.dataset.date));
      ordered.forEach((card) => list.append(card));
      count.textContent = `${matches.length} publication${matches.length === 1 ? "" : "s"}`;
      // Reset is offered only once the form differs from its default state.
      if (reset) {
        reset.hidden = !(query || author.value || year.value || type.value || sort.value !== "newest");
      }

      const next = new URLSearchParams();
      if (query) next.set("q", search.value.trim());
      if (author.value) next.set("author", author.value);
      if (year.value) next.set("year", year.value);
      if (type.value) next.set("type", type.value);
      if (sort.value !== "newest") next.set("sort", sort.value);
      const url = `${location.pathname}${next.size ? `?${next}` : ""}${location.hash}`;
      if (historyMode && url !== `${location.pathname}${location.search}${location.hash}`) {
        history[`${historyMode}State`](null, "", url);
      }
    };
    publicationFilters.addEventListener("input", (event) => {
      if (event.target === search) updatePublications();
    });
    publicationFilters.addEventListener("change", () => updatePublications("push"));
    addEventListener("popstate", () => { restorePublicationFilters(); updatePublications(false); });
    publicationFilters.addEventListener("submit", (event) => event.preventDefault());
    publicationFilters.addEventListener("reset", () => {
      // Native values reset after this event returns.
      setTimeout(() => { updatePublications("push"); search.focus(); }, 0);
    });
    updatePublications();
  }

  const talkFilters = document.querySelector("[data-talk-filters]");
  if (talkFilters) {
    const search = talkFilters.querySelector("[data-talk-search]");
    const year = talkFilters.querySelector("[data-talk-year]");
    const count = talkFilters.querySelector("[data-talk-count]");
    const reset = talkFilters.querySelector('button[type="reset"]');
    const cards = [...document.querySelectorAll("[data-talk]")];
    const restoreTalkFilters = () => {
      const params = new URLSearchParams(location.search);
      search.value = params.get("q") || "";
      year.value = params.get("year") || "";
    };
    restoreTalkFilters();
    const updateTalks = (historyMode = "replace") => {
      const query = search.value.trim().toLowerCase();
      let matches = 0;
      for (const card of cards) {
        card.hidden = Boolean((query && !card.textContent.toLowerCase().includes(query)) ||
          (year.value && card.dataset.year !== year.value));
        if (!card.hidden) matches++;
      }
      document.querySelectorAll(".talk-year").forEach((section) => {
        section.hidden = !section.querySelector("[data-talk]:not([hidden])");
      });
      count.textContent = `${matches} talk${matches === 1 ? "" : "s"}`;
      if (reset) reset.hidden = !(query || year.value);
      const next = new URLSearchParams();
      if (query) next.set("q", search.value.trim());
      if (year.value) next.set("year", year.value);
      const url = `${location.pathname}${next.size ? `?${next}` : ""}${location.hash}`;
      if (historyMode && url !== `${location.pathname}${location.search}${location.hash}`) {
        history[`${historyMode}State`](null, "", url);
      }
    };
    talkFilters.addEventListener("input", (event) => {
      if (event.target === search) updateTalks();
    });
    talkFilters.addEventListener("change", () => updateTalks("push"));
    addEventListener("popstate", () => { restoreTalkFilters(); updateTalks(false); });
    talkFilters.addEventListener("submit", (event) => event.preventDefault());
    talkFilters.addEventListener("reset", () => {
      setTimeout(() => { updateTalks("push"); search.focus(); }, 0);
    });
    updateTalks();
  }

  // Unbounded Compact Linnet Chalk-Slice hero pile (35% layered overlap, red cuts).
  const heroSliceStage = document.querySelector("[data-hero-slice]");
  if (heroSliceStage) {
    const svg = heroSliceStage.querySelector("[data-hero-slice-svg]");
    const readout = heroSliceStage.querySelector("[data-hero-slice-readout]");
    const modeBtn = heroSliceStage.querySelector("[data-hero-slice-mode]");
    const scatterBtn = heroSliceStage.querySelector("[data-hero-slice-scatter]");
    const healBtn = heroSliceStage.querySelector("[data-hero-slice-heal]");
    const heroSection = heroSliceStage.closest(".portal-hero");
    const mobileQuery = window.matchMedia("(max-width: 52rem)");
    const coarseQuery = window.matchMedia("(pointer: coarse), (hover: none)");

    const quadPt = (x1, y1, cx, cy, x2, y2, t) => {
      const mt = 1 - t;
      return [mt * mt * x1 + 2 * mt * t * cx + t * t * x2, mt * mt * y1 + 2 * mt * t * cy + t * t * y2];
    };
    const quadTan = (x1, y1, cx, cy, x2, y2, t) => {
      const dx = 2 * (1 - t) * (cx - x1) + 2 * t * (x2 - cx);
      const dy = 2 * (1 - t) * (cy - y1) + 2 * t * (y2 - cy);
      const len = Math.hypot(dx, dy) || 1;
      return [dx / len, dy / len];
    };
    const controlPoint = (x1, y1, x2, y2, bend) => {
      const mx = (x1 + x2) * 0.5, my = (y1 + y2) * 0.5;
      return bend ? [mx - (y2 - y1) * bend, my + (x2 - x1) * bend] : [mx, my];
    };
    const sampleCurve = (x1, y1, x2, y2, bend, steps = 14) => {
      const [cx, cy] = controlPoint(x1, y1, x2, y2, bend);
      const pts = [];
      for (let i = 0; i <= steps; i += 1) pts.push(quadPt(x1, y1, cx, cy, x2, y2, i / steps));
      return pts;
    };
    const curveLength = (x1, y1, cx, cy, x2, y2) => {
      let len = 0, px = x1, py = y1;
      for (let i = 1; i <= 14; i += 1) {
        const [nx, ny] = quadPt(x1, y1, cx, cy, x2, y2, i / 14);
        len += Math.hypot(nx - px, ny - py);
        px = nx; py = ny;
      }
      return len;
    };
    const curvedGluonPath = (x1, y1, x2, y2, bend, amp, pitch) => {
      const [cx, cy] = controlPoint(x1, y1, x2, y2, bend);
      const len = curveLength(x1, y1, cx, cy, x2, y2);
      if (len < 7) return `M${x1.toFixed(1)} ${y1.toFixed(1)}L${x2.toFixed(1)} ${y2.toFixed(1)}`;
      const loops = Math.max(3, Math.round(len / pitch));
      const steps = loops * 14;
      let d = "";
      for (let i = 0; i <= steps; i += 1) {
        const t = i / steps;
        const [bx, by] = quadPt(x1, y1, cx, cy, x2, y2, t);
        const [tx, ty] = quadTan(x1, y1, cx, cy, x2, y2, t);
        const nx = -ty, ny = tx;
        const env = Math.sin(Math.min(1, t * loops * 1.5) * Math.PI * 0.5)
          * Math.sin(Math.min(1, (1 - t) * loops * 1.5) * Math.PI * 0.5);
        const phi = t * loops * Math.PI * 2;
        const along = -Math.sin(phi) * amp * 0.70 * env;
        const perp = ((1 - Math.cos(phi)) * 0.5 - 0.5) * amp * 1.65 * env;
        d += `${i === 0 ? "M" : "L"}${(bx + tx * along + nx * perp).toFixed(1)} ${(by + ty * along + ny * perp).toFixed(1)}`;
      }
      return d;
    };
    const curvedPhotonPath = (x1, y1, x2, y2, bend, amp, pitch) => {
      const [cx, cy] = controlPoint(x1, y1, x2, y2, bend);
      const len = curveLength(x1, y1, cx, cy, x2, y2);
      if (len < 7) return `M${x1.toFixed(1)} ${y1.toFixed(1)}L${x2.toFixed(1)} ${y2.toFixed(1)}`;
      const waves = Math.max(2, Math.round(len / pitch));
      const steps = waves * 10;
      let d = "";
      for (let i = 0; i <= steps; i += 1) {
        const t = i / steps;
        const [bx, by] = quadPt(x1, y1, cx, cy, x2, y2, t);
        const [tx, ty] = quadTan(x1, y1, cx, cy, x2, y2, t);
        const nx = -ty, ny = tx;
        const env = Math.sin(Math.min(1, t * waves * 1.9) * Math.PI * 0.5)
          * Math.sin(Math.min(1, (1 - t) * waves * 1.9) * Math.PI * 0.5);
        const perp = Math.sin(t * waves * Math.PI * 2) * amp * env;
        d += `${i === 0 ? "M" : "L"}${(bx + nx * perp).toFixed(1)} ${(by + ny * perp).toFixed(1)}`;
      }
      return d;
    };
    const curvedArrowPoly = (x1, y1, x2, y2, bend, size) => {
      const [cx, cy] = controlPoint(x1, y1, x2, y2, bend);
      if (curveLength(x1, y1, cx, cy, x2, y2) < 12) return "";
      const [mx, my] = quadPt(x1, y1, cx, cy, x2, y2, 0.5);
      const [ux, uy] = quadTan(x1, y1, cx, cy, x2, y2, 0.5);
      const nx = -uy, ny = ux;
      const tipX = mx + ux * size * 1.15, tipY = my + uy * size * 1.15;
      const b1X = mx - ux * size * 0.90 + nx * size * 0.78, b1Y = my - uy * size * 0.90 + ny * size * 0.78;
      const b2X = mx - ux * size * 0.90 - nx * size * 0.78, b2Y = my - uy * size * 0.90 - ny * size * 0.78;
      return `${tipX.toFixed(1)},${tipY.toFixed(1)} ${b1X.toFixed(1)},${b1Y.toFixed(1)} ${b2X.toFixed(1)},${b2Y.toFixed(1)}`;
    };
    const edgePath = (type, x1, y1, x2, y2, bend, wp) => {
      if (type === "gluon") return curvedGluonPath(x1, y1, x2, y2, bend, wp.coilAmp, wp.coilPitch);
      if (type === "photon") return curvedPhotonPath(x1, y1, x2, y2, bend, wp.waveAmp, wp.wavePitch);
      if (bend) {
        const [cx, cy] = controlPoint(x1, y1, x2, y2, bend);
        return `M${x1.toFixed(1)} ${y1.toFixed(1)}Q${cx.toFixed(1)} ${cy.toFixed(1)} ${x2.toFixed(1)} ${y2.toFixed(1)}`;
      }
      return `M${x1.toFixed(1)} ${y1.toFixed(1)}L${x2.toFixed(1)} ${y2.toFixed(1)}`;
    };

    const WP = {
      massless: 1.75, massive: 2.55, cutStroke: 2.95,
      nodeR: 3.7, nodeStroke: 1.85, arrowSize: 4.3,
      coilAmp: 4.4, coilPitch: 8.6, waveAmp: 3.4, wavePitch: 10.2,
    };
    const PILE_CFG = {
      clearance: 0.62,
      scaleBoost: 1.18,
      layerOp: [0.44, 0.68, 0.86, 1.00],
      desktopLayerOp: [0.34, 0.58, 0.84, 1.00],
    };

    const SPECS = {
      doubleTri: {
        name: "γ* → q q̄ (+g)", order: "2L",
        nodes: [[-1.18, 0, true, "γ*"], [-0.64, 0], [0, -0.58], [0, 0.58], [0.64, 0], [1.18, 0, true, "γ*"]],
        edges: [[0, 1, "photon", 0], [1, 2, "fermion", -0.18], [2, 3, "gluon", 0.08], [3, 1, "fermion", -0.18], [2, 4, "fermion", -0.18], [4, 3, "fermion", -0.18], [4, 5, "photon", 0]],
        cuts: [[[-0.36, -0.86], [0.36, 0.86]], [[-0.34, -0.88], [-0.34, 0.88]], [[0.34, -0.88], [0.34, 0.88]]],
      },
      gghhh: {
        name: "gg → HHH", order: "1L",
        nodes: [[-1.18, -0.48, true, "g"], [-1.18, 0.48, true, "g"], [-0.50, -0.48], [-0.50, 0.48], [0.16, 0.62], [0.58, 0], [0.16, -0.62], [1.14, -0.68, true, "H"], [1.22, 0, true, "H"], [1.14, 0.68, true, "H"]],
        edges: [[0, 2, "gluon", 0], [1, 3, "gluon", 0], [2, 3, "fermion", 0.12], [3, 4, "fermion", 0.12], [4, 5, "fermion", 0.12], [5, 6, "fermion", 0.12], [6, 2, "fermion", 0.12], [6, 7, "higgs", 0], [5, 8, "higgs", 0], [4, 9, "higgs", 0]],
        cuts: [[[-0.14, -0.88], [-0.14, 0.88]], [[-0.28, -0.84], [0.48, 0.78]]],
      },
      tripleBox: {
        name: "γγ → γγ", order: "3L",
        nodes: [[-1.32, -0.54, true, "γ"], [-1.32, 0.54, true, "γ"], [-0.78, -0.44], [-0.78, 0.44], [-0.26, -0.47], [-0.26, 0.47], [0.26, -0.47], [0.26, 0.47], [0.78, -0.44], [0.78, 0.44], [1.32, -0.54, true, "γ"], [1.32, 0.54, true, "γ"]],
        edges: [[0, 2, "photon", 0], [1, 3, "photon", 0], [2, 3, "fermion", 0.12], [2, 4, "fermion", -0.08], [5, 3, "fermion", -0.08], [4, 5, "gluon", 0], [4, 6, "fermion", -0.06], [7, 5, "fermion", -0.06], [6, 7, "gluon", 0], [6, 8, "fermion", -0.08], [9, 7, "fermion", -0.08], [8, 9, "fermion", -0.12], [8, 10, "photon", 0], [9, 11, "photon", 0]],
        cuts: [[[-0.54, -0.78], [0.54, 0.78]], [[0, -0.78], [0, 0.78]]],
      },
      pentabox: {
        name: "q q̄ → γγγ", order: "2L",
        nodes: [[-1.18, -0.46, true, "q"], [-1.18, 0.46, true, "q̄"], [-0.58, -0.44], [-0.58, 0.44], [-0.02, -0.48], [-0.02, 0.48], [0.56, -0.40], [0.78, 0], [0.56, 0.40], [1.18, -0.60, true, "γ"], [1.26, 0, true, "γ"], [1.18, 0.60, true, "γ"]],
        edges: [[0, 2, "fermion", 0], [3, 1, "fermion", 0], [2, 3, "gluon", 0.10], [2, 4, "fermion", -0.08], [5, 3, "fermion", -0.08], [4, 5, "gluon", 0], [4, 6, "fermion", -0.10], [6, 7, "fermion", -0.10], [7, 8, "fermion", -0.10], [8, 5, "fermion", -0.10], [6, 9, "photon", 0], [7, 10, "photon", 0], [8, 11, "photon", 0]],
        cuts: [[[-0.32, -0.78], [0.30, 0.78]], [[0.30, -0.78], [0.30, 0.78]]],
      },
      doubleBox: {
        name: "gg → gg", order: "2L",
        nodes: [[-1.18, -0.54, true, "g"], [-1.18, 0.54, true, "g"], [-0.60, -0.44], [-0.60, 0.44], [0, -0.46], [0, 0.46], [0.60, -0.44], [0.60, 0.44], [1.18, -0.54, true, "g"], [1.18, 0.54, true, "g"]],
        edges: [[0, 2, "gluon", 0], [1, 3, "gluon", 0], [2, 3, "gluon", 0.12], [2, 4, "gluon", -0.10], [3, 5, "gluon", 0.10], [4, 5, "gluon", 0], [4, 6, "gluon", -0.10], [5, 7, "gluon", 0.10], [6, 7, "gluon", -0.12], [6, 8, "gluon", 0], [7, 9, "gluon", 0]],
        cuts: [[[-0.34, -0.78], [0.34, 0.78]], [[-0.30, -0.78], [-0.30, 0.78]]],
      },
      hgg: {
        name: "H → γγ", order: "1L",
        nodes: [[-1.08, 0, true, "H"], [-0.48, 0], [0.40, -0.54], [0.40, 0.54], [1.08, -0.62, true, "γ"], [1.08, 0.62, true, "γ"]],
        edges: [[0, 1, "higgs", 0], [1, 2, "fermion", -0.18], [2, 3, "fermion", -0.16], [3, 1, "fermion", -0.18], [2, 4, "photon", 0], [3, 5, "photon", 0]],
        cuts: [[[0, -0.80], [0, 0.80]], [[-0.16, -0.74], [0.58, 0.34]]],
      },
      epem: {
        name: "e⁺e⁻ → b b̄", order: "1L",
        nodes: [[-1.12, -0.44, true, "e⁻"], [-1.12, 0.44, true, "e⁺"], [-0.56, 0], [0.02, 0], [0.54, -0.46], [0.54, 0.46], [1.10, -0.58, true, "b"], [1.10, 0.58, true, "b̄"]],
        edges: [[0, 2, "fermion", 0], [2, 1, "fermion", 0], [2, 3, "photon", 0], [3, 4, "fermion", -0.14], [4, 5, "gluon", -0.22], [5, 3, "fermion", -0.14], [4, 6, "fermion", 0], [7, 5, "fermion", 0]],
        cuts: [[[0.30, -0.78], [0.30, 0.78]]],
      },
      sunrise: {
        name: "2L sunrise", order: "2L",
        nodes: [[-1.12, 0, true, "p"], [-0.56, 0], [0.56, 0], [1.12, 0, true, "p"]],
        edges: [[0, 1, "higgs", 0], [1, 2, "fermion", -0.55], [1, 2, "gluon", 0], [2, 1, "fermion", -0.55], [2, 3, "higgs", 0]],
        cuts: [[[0, -0.78], [0, 0.78]]],
      },
      bubble: {
        name: "g → q q̄ → g", order: "1L",
        nodes: [[-1.06, 0, true, "g"], [-0.48, 0], [0.48, 0], [1.06, 0, true, "g"]],
        edges: [[0, 1, "gluon", 0], [1, 2, "fermion", -0.48], [2, 1, "fermion", -0.48], [2, 3, "gluon", 0]],
        cuts: [[[0, -0.74], [0, 0.74]]],
      },
      crossedBox: {
        name: "2L non-planar", order: "2L",
        nodes: [[-1.16, -0.52, true, "γ"], [-1.16, 0.52, true, "γ"], [-0.56, -0.46], [-0.56, 0.46], [0.10, -0.50], [0.10, 0.50], [0.64, -0.44], [0.64, 0.44], [1.18, -0.52, true, "γ"], [1.18, 0.52, true, "γ"]],
        edges: [[0, 2, "photon", 0], [1, 3, "photon", 0], [2, 3, "fermion", 0.14], [2, 4, "fermion", -0.10], [5, 3, "fermion", -0.10], [4, 7, "fermion", 0.08], [6, 5, "fermion", 0.08], [4, 6, "gluon", -0.22], [5, 7, "gluon", 0.22], [6, 8, "photon", 0], [7, 9, "photon", 0]],
        cuts: [[[0.36, -0.78], [0.36, 0.78]], [[-0.22, -0.78], [0.42, 0.78]]],
      },
      kite: {
        name: "2L kite", order: "2L",
        nodes: [[-1.10, 0, true, "γ"], [-0.54, 0], [0, -0.52], [0, 0.52], [0.54, 0], [1.10, 0, true, "γ"]],
        edges: [[0, 1, "photon", 0], [1, 2, "fermion", -0.24], [2, 4, "fermion", -0.24], [4, 3, "fermion", -0.24], [3, 1, "fermion", -0.24], [2, 3, "photon", 0.22], [4, 5, "photon", 0]],
        cuts: [[[-0.28, -0.78], [0.28, 0.78]], [[0, -0.78], [0, 0.78]]],
      },
      box1L: {
        name: "γγ → γγ", order: "1L",
        nodes: [[-1.12, -0.58, true, "γ"], [-1.12, 0.58, true, "γ"], [-0.48, -0.48], [-0.48, 0.48], [0.48, -0.48], [0.48, 0.48], [1.12, -0.58, true, "γ"], [1.12, 0.58, true, "γ"]],
        edges: [[0, 2, "photon", 0], [1, 3, "photon", 0], [2, 4, "fermion", -0.14], [4, 5, "fermion", -0.14], [5, 3, "fermion", -0.14], [3, 2, "fermion", -0.14], [4, 6, "photon", 0], [5, 7, "photon", 0]],
        cuts: [[[0, -0.82], [0, 0.82]], [[-0.62, -0.62], [0.62, 0.62]]],
      },
      ggH: {
        name: "gg → H", order: "1L",
        nodes: [[-1.08, -0.60, true, "g"], [-1.08, 0.60, true, "g"], [-0.40, -0.52], [-0.40, 0.52], [0.48, 0], [1.08, 0, true, "H"]],
        edges: [[0, 2, "gluon", 0], [1, 3, "gluon", 0], [2, 3, "fermion", 0.16], [3, 4, "fermion", 0.18], [4, 2, "fermion", 0.18], [4, 5, "higgs", 0]],
        cuts: [[[0, -0.80], [0, 0.80]]],
      },
      ttBox: {
        name: "q q̄ → t t̄", order: "1L",
        nodes: [[-1.12, -0.54, true, "q"], [-1.12, 0.54, true, "q̄"], [-0.46, -0.46], [-0.46, 0.46], [0.46, -0.46], [0.46, 0.46], [1.12, -0.54, true, "t"], [1.12, 0.54, true, "t̄"]],
        edges: [[0, 2, "fermion", 0], [3, 1, "fermion", 0], [2, 3, "fermion", 0.14], [2, 4, "gluon", -0.12], [3, 5, "gluon", 0.12], [4, 5, "fermion", -0.14], [4, 6, "fermion", 0], [7, 5, "fermion", 0]],
        cuts: [[[0, -0.80], [0, 0.80]]],
      },
      doubleBubble: {
        name: "2L double bubble", order: "2L",
        nodes: [[-1.18, 0, true, "g"], [-0.68, 0], [0, 0], [0.68, 0], [1.18, 0, true, "g"]],
        edges: [[0, 1, "gluon", 0], [1, 2, "fermion", -0.50], [2, 1, "fermion", -0.50], [2, 3, "fermion", -0.50], [3, 2, "fermion", -0.50], [3, 4, "gluon", 0]],
        cuts: [[[-0.34, -0.72], [-0.34, 0.72]], [[0.34, -0.72], [0.34, 0.72]]],
      },
    };

    const MASTER_LIST = [
      { key: "bubble", scale: 44, layer: 0 },
      { key: "sunrise", scale: 46, layer: 0 },
      { key: "doubleBubble", scale: 45, layer: 0 },
      { key: "ggH", scale: 47, layer: 0 },
      { key: "ttBox", scale: 48, layer: 1 },
      { key: "hgg", scale: 47, layer: 1 },
      { key: "kite", scale: 48, layer: 1 },
      { key: "epem", scale: 49, layer: 1 },
      { key: "box1L", scale: 48, layer: 1 },
      { key: "doubleBox", scale: 52, layer: 2 },
      { key: "tripleBox", scale: 54, layer: 2 },
      { key: "pentabox", scale: 54, layer: 2 },
      { key: "crossedBox", scale: 53, layer: 2 },
      { key: "gghhh", scale: 57, layer: 2 },
      { key: "doubleTri", scale: 66, layer: 3, precut: 0 },
    ];
    const EXTRA_POOL = [
      { key: "kite", scale: 50, layer: 0 },
      { key: "doubleBox", scale: 55, layer: 1 },
      { key: "box1L", scale: 49, layer: 0 },
      { key: "pentabox", scale: 56, layer: 1 },
      { key: "hgg", scale: 48, layer: 0 },
    ];

    const mulberry32 = (seed) => {
      let a = seed >>> 0;
      return () => {
        a = (a + 0x6D2B79F5) | 0;
        let t = Math.imul(a ^ (a >>> 15), 1 | a);
        t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
        return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
      };
    };

    const graphHalfExtents = (key, scale, rotDeg) => {
      const rad = (rotDeg * Math.PI) / 180;
      const ca = Math.cos(rad), sa = Math.sin(rad);
      let mx = 0, my = 0;
      for (const [lx, ly] of SPECS[key].nodes) {
        const wx = Math.abs(lx * ca - ly * sa) * scale;
        const wy = Math.abs(lx * sa + ly * ca) * scale;
        if (wx > mx) mx = wx;
        if (wy > my) my = wy;
      }
      return [mx + 6, my + 6];
    };

    let lastLineRects = [];
    const measureCopyExclusions = (isMobile) => {
      if (isMobile || !heroSection) return [];
      const stageRect = heroSliceStage.getBoundingClientRect();
      const rects = [];
      const addRect = (r, kind) => {
        if (r.width < 2 || r.height < 2) return;
        rects.push({
          x0: r.left - stageRect.left,
          y0: r.top - stageRect.top,
          x1: r.right - stageRect.left,
          y1: r.bottom - stageRect.top,
          kind,
        });
      };
      for (const [sel, kind] of [[".portal-hero-copy h1", "h1"], [".portal-hero-copy .portal-lede", "lede"]]) {
        const el = heroSection.querySelector(sel);
        if (!el) continue;
        const walker = document.createTreeWalker(el, NodeFilter.SHOW_TEXT);
        const lineBoxes = [];
        while (walker.nextNode()) {
          const node = walker.currentNode;
          if (!node.data.trim()) continue;
          const range = document.createRange();
          range.selectNodeContents(node);
          for (const r of range.getClientRects()) {
            if (r.width < 1 || r.height < 1) continue;
            const midY = (r.top + r.bottom) * 0.5;
            const existing = lineBoxes.find(
              (b) => Math.abs((b.top + b.bottom) * 0.5 - midY) < Math.min(r.height, b.bottom - b.top) * 0.55,
            );
            if (existing) {
              existing.left = Math.min(existing.left, r.left);
              existing.right = Math.max(existing.right, r.right);
              existing.top = Math.min(existing.top, r.top);
              existing.bottom = Math.max(existing.bottom, r.bottom);
            } else {
              lineBoxes.push({ left: r.left, right: r.right, top: r.top, bottom: r.bottom });
            }
          }
        }
        for (const b of lineBoxes) {
          addRect({ left: b.left, right: b.right, top: b.top, bottom: b.bottom, width: b.right - b.left, height: b.bottom - b.top }, kind);
        }
      }
      heroSection.querySelectorAll(".portal-hero-actions .portal-button").forEach((btn) => {
        addRect(btn.getBoundingClientRect(), "btn");
      });
      return rects;
    };

    const distToRect = (px, py, r) => {
      const cx = Math.max(r.x0, Math.min(r.x1, px));
      const cy = Math.max(r.y0, Math.min(r.y1, py));
      return [px - cx, py - cy, Math.hypot(px - cx, py - cy)];
    };

    const inExclusion = (px, py, rects, padX = 10, padY = 8) => rects.some(
      (r) => px >= r.x0 - padX && px <= r.x1 + padX && py >= r.y0 - padY && py <= r.y1 + padY,
    );

    const generateLayout = (seed, W, H, isMobile) => {
      const rand = mulberry32(seed);
      const excl = measureCopyExclusions(isMobile);
      lastLineRects = excl;
      const areaT = isMobile ? 0 : Math.max(0, Math.min(1, (W * H - 900 * 440) / (1312 * 560 - 900 * 440)));
      const extraCount = isMobile ? 0 : Math.round(areaT * EXTRA_POOL.length);
      const list = extraCount ? [...EXTRA_POOL.slice(0, extraCount), ...MASTER_LIST] : MASTER_LIST;
      const sizeNorm = isMobile
        ? Math.min(1.0, W / 420)
        : Math.max(0.92, Math.min(1.38, Math.sqrt((W * H) / (860 * 420))));
      const scaleBoost = isMobile ? PILE_CFG.scaleBoost : PILE_CFG.scaleBoost + areaT * 0.10;
      const clearance = isMobile ? PILE_CFG.clearance : 0.50 - areaT * 0.04;
      const lloydPasses = isMobile ? 12 : Math.round(7 - areaT * 2);
      const edgeBleedR = isMobile ? 0.55 : 0.44 - areaT * 0.08;
      const layerOp = isMobile ? PILE_CFG.layerOp : PILE_CFG.desktopLayerOp;
      const n = list.length;
      const heroIdx = n - 1;
      const copyRight = excl.length ? Math.max(...excl.map((r) => r.x1)) : 0;

      const samples = [];
      const GX = isMobile ? 22 : Math.max(28, Math.round(W / 24));
      const GY = isMobile ? 16 : Math.max(18, Math.round(H / 20));
      for (let gy = 0; gy < GY; gy += 1) {
        const sy = 14 + ((gy + 0.5) / GY) * (H - (isMobile ? 42 : 34));
        for (let gx = 0; gx < GX; gx += 1) {
          const sx = 12 + ((gx + 0.5) / GX) * (W - 18);
          if (inExclusion(sx, sy, excl, isMobile ? 22 : 10, isMobile ? 16 : 8)) continue;
          samples.push([sx, sy]);
        }
      }
      if (!samples.length) samples.push([W * 0.65, H * 0.5]);

      const pts = new Array(n);
      pts[heroIdx] = isMobile
        ? [W * (0.50 + (rand() - 0.5) * 0.08), H * (0.48 + (rand() - 0.5) * 0.08)]
        : [copyRight + (W - copyRight) * (0.46 + (rand() - 0.5) * 0.08), H * (0.47 + (rand() - 0.5) * 0.08)];

      const order = list.map((_, i) => i);
      order.pop();
      for (let i = order.length - 1; i > 0; i -= 1) {
        const j = Math.floor(rand() * (i + 1));
        [order[i], order[j]] = [order[j], order[i]];
      }
      const seeded = [pts[heroIdx]];
      for (const idx of order) {
        let bestPt = samples[0], bestD = -1;
        for (let k = 0; k < 28; k += 1) {
          const cand = samples[Math.floor(rand() * samples.length)];
          let md = Infinity;
          for (const sp of seeded) md = Math.min(md, Math.hypot(cand[0] - sp[0], cand[1] - sp[1]));
          if (md > bestD) { bestD = md; bestPt = cand; }
        }
        pts[idx] = [bestPt[0], bestPt[1]];
        seeded.push(pts[idx]);
      }

      for (let pass = 0; pass < lloydPasses; pass += 1) {
        const sumX = new Float64Array(n), sumY = new Float64Array(n), cnt = new Float64Array(n);
        for (const [sx, sy] of samples) {
          let best = 0, bestD = Infinity;
          for (let i = 0; i < n; i += 1) {
            const d = Math.hypot(sx - pts[i][0], sy - pts[i][1]) / (list[i].scale / 50);
            if (d < bestD) { bestD = d; best = i; }
          }
          sumX[best] += sx; sumY[best] += sy; cnt[best] += 1;
        }
        for (let i = 0; i < n; i += 1) {
          if (cnt[i] > 0) {
            const alpha = i === heroIdx ? 0.20 : (isMobile ? 0.72 : 0.65);
            pts[i][0] += (sumX[i] / cnt[i] - pts[i][0]) * alpha;
            pts[i][1] += (sumY[i] / cnt[i] - pts[i][1]) * alpha;
          }
        }
      }

      const items = list.map((raw, i) => {
        const isHero = i === heroIdx;
        const rot = isHero ? (rand() - 0.5) * 24 : (rand() - 0.5) * 62;
        const scaled = raw.scale * scaleBoost * sizeNorm;
        const [hx, hy] = graphHalfExtents(raw.key, scaled, rot);
        return {
          ...raw, effScale: scaled, op: layerOp[raw.layer],
          cx: pts[i][0], cy: pts[i][1], rot, hx, hy, isHero,
        };
      });

      for (let iter = 0; iter < 65; iter += 1) {
        for (let i = 0; i < n; i += 1) {
          const a = items[i];
          for (let j = i + 1; j < n; j += 1) {
            const b = items[j];
            const dx = b.cx - a.cx, dy = b.cy - a.cy;
            const sx = (a.hx + b.hx) * clearance;
            const sy = (a.hy + b.hy) * clearance;
            const nx = dx / sx, ny = dy / sy;
            const dist = Math.hypot(nx, ny) || 0.001;
            if (dist < 1.0) {
              const push = (1.0 - dist) * 0.24;
              const fx = (nx / dist) * push * sx;
              const fy = (ny / dist) * push * sy;
              const wa = a.isHero ? 0.16 : 0.5;
              const wb = b.isHero ? 0.16 : 0.5;
              a.cx -= fx * wa; a.cy -= fy * wa;
              b.cx += fx * wb; b.cy += fy * wb;
            }
          }
        }
        for (const a of items) {
          const isForeground = a.isHero || a.layer >= 2;
          const factorX = isForeground ? 0.78 : 0.42;
          const factorY = isForeground ? 0.74 : 0.36;
          const marginX = isForeground ? 10 : 4;
          const marginY = isForeground ? 8 : 3;
          for (const r of excl) {
            const [dx, dy] = distToRect(a.cx, a.cy, r);
            const padX = a.hx * factorX + marginX;
            const padY = a.hy * factorY + marginY;
            const nx = dx / padX, ny = dy / padY;
            const ed = Math.hypot(nx, ny);
            if (ed < 1.0) {
              if (ed < 0.01) a.cx = r.x1 + padX;
              else {
                const push = (1.0 - ed) * 0.42;
                a.cx += (nx / ed) * push * padX;
                a.cy += (ny / ed) * push * padY;
              }
            }
          }
          const padL = a.isHero ? a.hx + 14 : a.hx * (isMobile ? 0.78 : 0.65);
          const padR = a.isHero ? a.hx + 16 : a.hx * edgeBleedR;
          const padT = a.isHero ? a.hy + 14 : a.hy * (isMobile ? 0.72 : 0.54);
          const padB = a.isHero ? a.hy + 34 : a.hy * (isMobile ? 0.72 : 0.60) + (isMobile ? 18 : 16);
          const minX = isMobile ? padL : (a.isHero ? copyRight + a.hx + 10 : padL);
          const maxX = W - padR;
          const minY = padT;
          const maxY = H - padB;
          if (minX < maxX) {
            if (a.cx < minX) a.cx += (minX - a.cx) * 0.42;
            if (a.cx > maxX) a.cx += (maxX - a.cx) * 0.42;
          }
          if (minY < maxY) {
            if (a.cy < minY) a.cy += (minY - a.cy) * 0.42;
            if (a.cy > maxY) a.cy += (maxY - a.cy) * 0.42;
          }
        }
      }
      return items;
    };

    const segIntersect = (x1, y1, x2, y2, x3, y3, x4, y4) => {
      const den = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4);
      if (Math.abs(den) < 1e-6) return null;
      const t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / den;
      const u = -((x1 - x2) * (y1 - y3) - (y1 - y2) * (x1 - x3)) / den;
      return (t >= 0 && t <= 1 && u >= 0 && u <= 1)
        ? { x: x1 + t * (x2 - x1), y: y1 + t * (y2 - y1) }
        : null;
    };
    const curveSegIntersect = (x1, y1, x2, y2, ax, ay, bx, by, bend) => {
      const pts = sampleCurve(ax, ay, bx, by, bend, 14);
      for (let i = 0; i < pts.length - 1; i += 1) {
        const hit = segIntersect(x1, y1, x2, y2, pts[i][0], pts[i][1], pts[i + 1][0], pts[i + 1][1]);
        if (hit) return hit;
      }
      return null;
    };
    const localToWorld = (cfg, lx, ly) => {
      const rad = (cfg.rot * Math.PI) / 180;
      const ca = Math.cos(rad), sa = Math.sin(rad);
      return [(lx * ca - ly * sa) * cfg.effScale + cfg.cx, (lx * sa + ly * ca) * cfg.effScale + cfg.cy];
    };

    let scatterSeed = 23;
    let viewW = 1000, viewH = 460;
    let graphs = [];
    let blade = null;
    let touchTap = null;
    let sliceMode = false;
    let hoveredIdx = -1;
    let animRaf = null;
    let lastSizeKey = "";

    const testCut = (g, x1, y1, x2, y2) => {
      const hits = [], cutSet = new Set();
      g.edges.forEach((e, idx) => {
        const a = g.nodes[e.a], b = g.nodes[e.b];
        if (a.ext || b.ext) return;
        const pt = curveSegIntersect(x1, y1, x2, y2, a.x, a.y, b.x, b.y, e.bend);
        if (pt) { cutSet.add(idx); hits.push(pt); }
      });
      return { cutSet, hits };
    };

    const startAnim = () => {
      if (animRaf) return;
      const tick = () => {
        let active = false;
        for (const g of graphs) {
          const diff = g.cleaveTarget - g.cleave;
          if (Math.abs(diff) > 0.06) { g.cleave += diff * 0.22; active = true; }
          else g.cleave = g.cleaveTarget;
        }
        renderAll();
        if (active) animRaf = requestAnimationFrame(tick);
        else animRaf = null;
      };
      animRaf = requestAnimationFrame(tick);
    };

    const applyCut = (g, x1, y1, x2, y2, instant = false) => {
      const { cutSet, hits } = testCut(g, x1, y1, x2, y2);
      if (!cutSet.size) return 0;
      const dx = x2 - x1, dy = y2 - y1;
      const len = Math.hypot(dx, dy) || 1;
      const ux = dx / len, uy = dy / len;
      const projs = hits.map((h) => (h.x - x1) * ux + (h.y - y1) * uy);
      const pad = Math.min(18, g.cfg.effScale * 0.30);
      const pMin = Math.min(...projs) - pad, pMax = Math.max(...projs) + pad;
      g.cutLine = [x1 + ux * pMin, y1 + uy * pMin, x1 + ux * pMax, y1 + uy * pMax];
      g.cutEdges = cutSet;
      g.hits = hits;
      g.cleaveTarget = 4.6;
      if (instant) g.cleave = 4.6;
      else startAnim();
      return cutSet.size;
    };

    const renderAll = () => {
      if (!svg) return;
      const livePreview = new Map();
      if (blade && Math.hypot(blade.x2 - blade.x1, blade.y2 - blade.y1) > 6) {
        graphs.forEach((g, idx) => {
          const res = testCut(g, blade.x1, blade.y1, blade.x2, blade.y2);
          if (res.cutSet.size > 0) livePreview.set(idx, res);
        });
      }
      const drawOrder = graphs.map((_, i) => i).sort((a, b) => {
        const rank = (i) => ((i === hoveredIdx || livePreview.has(i)) ? 3 : (graphs[i].cutEdges.size > 0 ? 2 : 1));
        return rank(a) - rank(b) || a - b;
      });
      const anyHovered = hoveredIdx !== -1 && !blade;
      const isDesktop = !mobileQuery.matches;
      let maskDefs = "";
      if (isDesktop && lastLineRects.length) {
        const holes = lastLineRects.map((r) => {
          const px = r.kind === "h1" ? 12 : 10;
          const py = r.kind === "h1" ? 6 : 5;
          return `<rect x="${(r.x0 - px).toFixed(1)}" y="${(r.y0 - py).toFixed(1)}" width="${(r.x1 - r.x0 + px * 2).toFixed(1)}" height="${(r.y1 - r.y0 + py * 2).toFixed(1)}" rx="6" fill="#3d3d3d"/>`;
        }).join("");
        maskDefs = `<defs><filter id="hero-mask-blur" x="-15%" y="-15%" width="130%" height="130%"><feGaussianBlur stdDeviation="9"/></filter><mask id="hero-text-mask" maskUnits="userSpaceOnUse"><rect x="0" y="0" width="${viewW}" height="${viewH}" fill="#fff"/><g filter="url(#hero-mask-blur)">${holes}</g></mask></defs>`;
      }
      let html = maskDefs + (maskDefs ? '<g mask="url(#hero-text-mask)">' : "<g>");

      drawOrder.forEach((idx) => {
        const g = graphs[idx];
        const prev = livePreview.get(idx);
        const isTop = idx === hoveredIdx || Boolean(prev) || g.cutEdges.size > 0;
        let op = isTop ? 1 : g.op;
        if (isDesktop && !isTop && g.cfg.cx < viewW * 0.40) op *= 0.84;
        if (anyHovered && !isTop) op *= 0.62;
        const scFactor = g.cfg.effScale / 58;

        html += `<g class="g-unit" style="opacity:${op.toFixed(2)}">`;
        const pts = g.nodes.map((n) => {
          if (!g.cutLine || g.cleave < 0.05) return n;
          const [x1, y1, x2, y2] = g.cutLine;
          const dx = x2 - x1, dy = y2 - y1;
          const len = Math.hypot(dx, dy) || 1;
          const side = ((n.x - x1) * (-dy) + (n.y - y1) * dx) >= 0 ? 1 : -1;
          return { ...n, x: n.x + (-dy / len) * side * g.cleave, y: n.y + (dx / len) * side * g.cleave };
        });

        if (idx === hoveredIdx && !g.cutEdges.size && !blade && g.spec.cuts[0]) {
          const [p1, p2] = g.spec.cuts[0];
          const [gx1, gy1] = localToWorld(g.cfg, p1[0] * 0.85, p1[1] * 0.85);
          const [gx2, gy2] = localToWorld(g.cfg, p2[0] * 0.85, p2[1] * 0.85);
          html += `<line class="cut-line ghost" x1="${gx1.toFixed(1)}" y1="${gy1.toFixed(1)}" x2="${gx2.toFixed(1)}" y2="${gy2.toFixed(1)}"/>`;
        }

        const localWp = {
          coilAmp: WP.coilAmp * (0.76 + 0.24 * scFactor),
          coilPitch: WP.coilPitch * (0.82 + 0.18 * scFactor),
          waveAmp: WP.waveAmp * (0.78 + 0.22 * scFactor),
          wavePitch: WP.wavePitch * (0.82 + 0.18 * scFactor),
        };
        const edgeDs = g.edges.map((e) => {
          const a = pts[e.a], b = pts[e.b];
          return edgePath(e.type, a.x, a.y, b.x, b.y, e.bend, localWp);
        });

        if (isTop) {
          g.edges.forEach((e, ei) => {
            const sw = (e.type === "fermion" ? WP.massive : WP.massless) * (0.80 + 0.20 * scFactor) + 4.4;
            html += `<path class="e-halo" stroke-width="${sw.toFixed(1)}" d="${edgeDs[ei]}"/>`;
          });
        }

        g.edges.forEach((e, ei) => {
          const a = pts[e.a], b = pts[e.b];
          const isPrev = prev && prev.cutSet.has(ei);
          const isCut = !prev && g.cutEdges.has(ei);
          const isFermion = e.type === "fermion";
          const cls = `e-path${isFermion ? " is-fermion" : ""}${e.type === "higgs" ? " dashed" : ""}${isPrev ? " is-preview" : isCut ? " is-cut" : ""}`;
          const baseSw = isFermion ? WP.massive : WP.massless;
          const sw = (isCut || isPrev) ? WP.cutStroke : baseSw * (0.80 + 0.20 * scFactor);
          html += `<path class="${cls}" stroke-width="${sw.toFixed(2)}" d="${edgeDs[ei]}"/>`;
          if (isFermion) {
            const poly = curvedArrowPoly(a.x, a.y, b.x, b.y, e.bend, WP.arrowSize * (0.80 + 0.20 * scFactor));
            if (poly) {
              html += `<polygon class="e-arrow${isPrev ? " is-preview" : isCut ? " is-cut" : ""}" points="${poly}"/>`;
            }
          }
        });

        pts.forEach((n) => {
          if (!n.ext) {
            const r = WP.nodeR * (0.78 + 0.22 * scFactor);
            const nsw = WP.nodeStroke * (0.80 + 0.20 * scFactor);
            html += `<circle class="v-dot${isTop ? " is-hot" : ""}" cx="${n.x.toFixed(1)}" cy="${n.y.toFixed(1)}" r="${r.toFixed(1)}" stroke-width="${nsw.toFixed(2)}"/>`;
          } else if (n.lbl && g.cfg.layer >= 2) {
            const dx = n.x - g.cfg.cx, dy = n.y - g.cfg.cy;
            const d = Math.hypot(dx, dy) || 1;
            const lx = n.x + (dx / d) * 8.5, ly = n.y + (dy / d) * 8.5 + 3;
            if (lx > 8 && lx < viewW - 8 && ly > 12 && ly < viewH - 12) {
              html += `<text class="ext-lbl" text-anchor="middle" x="${lx.toFixed(1)}" y="${ly.toFixed(1)}">${n.lbl}</text>`;
            }
          }
        });

        if (g.cutLine && !prev) {
          const [x1, y1, x2, y2] = g.cutLine;
          html += `<line class="cut-line" x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}"/>`;
          g.cutEdges.forEach((ei) => {
            const e = g.edges[ei];
            const a = pts[e.a], b = pts[e.b];
            const h = curveSegIntersect(x1, y1, x2, y2, a.x, a.y, b.x, b.y, e.bend)
              || { x: (a.x + b.x) * 0.5, y: (a.y + b.y) * 0.5 };
            html += `<circle class="cut-ring" cx="${h.x.toFixed(1)}" cy="${h.y.toFixed(1)}" r="4.5"/>`;
            html += `<circle class="cut-ring-core" cx="${h.x.toFixed(1)}" cy="${h.y.toFixed(1)}" r="1.9"/>`;
          });
          const bx = y1 > y2 ? x1 : x2;
          const by = Math.max(y1, y2) + 13;
          const txt = g.cutEdges.size === 1 ? "1-cut" : `${g.cutEdges.size}-body cut`;
          const pw = txt.length * 5.7 + 12;
          const px = Math.max(6, Math.min(viewW - 6 - pw, bx - pw * 0.5));
          const py = Math.max(12, Math.min(viewH - 34, by));
          html += `<rect class="cut-pill-bg" x="${px.toFixed(1)}" y="${(py - 10.5).toFixed(1)}" width="${pw.toFixed(1)}" height="15" rx="2"/>`;
          html += `<text class="cut-pill-txt" x="${(px + 6).toFixed(1)}" y="${py.toFixed(1)}">${txt}</text>`;
        }

        if (prev) {
          prev.hits.forEach((h) => {
            html += `<circle class="cut-ring" cx="${h.x.toFixed(1)}" cy="${h.y.toFixed(1)}" r="4.8"/>`;
          });
        }
        html += "</g>";
      });
      html += "</g>";

      if (blade) {
        html += `<line class="cut-line live" x1="${blade.x1.toFixed(1)}" y1="${blade.y1.toFixed(1)}" x2="${blade.x2.toFixed(1)}" y2="${blade.y2.toFixed(1)}"/>`;
      }
      svg.innerHTML = html;
    };

    const setReadout = (lead, rest) => {
      if (!readout) return;
      readout.replaceChildren();
      if (lead) {
        const strong = document.createElement("strong");
        strong.textContent = lead;
        readout.append(strong, rest || "");
      } else {
        readout.textContent = rest || "";
      }
    };

    const rebuild = () => {
      if (!svg) return;
      const isMobile = mobileQuery.matches;
      const rect = heroSliceStage.getBoundingClientRect();
      const W = Math.max(300, Math.round(rect.width || (isMobile ? 390 : 1040)));
      const H = Math.max(220, Math.round(rect.height || (isMobile ? 272 : 460)));
      lastSizeKey = `${isMobile}-${Math.round(W / 24)}-${Math.round(H / 24)}`;
      viewW = W; viewH = H;
      svg.setAttribute("viewBox", `0 0 ${W} ${H}`);

      const items = generateLayout(scatterSeed, W, H, isMobile);
      graphs = items.map((cfg, idx) => {
        const spec = SPECS[cfg.key];
        const nodes = spec.nodes.map(([x, y, ext, lbl]) => {
          const [wx, wy] = localToWorld(cfg, x, y);
          return { x: wx, y: wy, ext: Boolean(ext), lbl: lbl || "" };
        });
        const edges = spec.edges.map(([a, b, type, bend]) => ({ a, b, type, bend: bend || 0 }));
        const g = {
          id: idx, cfg, spec, nodes, edges, op: cfg.op,
          cutLine: null, cutEdges: new Set(), hits: [],
          cleave: 0, cleaveTarget: 0, cycleIdx: -1,
        };
        if (typeof cfg.precut === "number" && spec.cuts[cfg.precut]) {
          const [p1, p2] = spec.cuts[cfg.precut];
          const [x1, y1] = localToWorld(cfg, p1[0], p1[1]);
          const [x2, y2] = localToWorld(cfg, p2[0], p2[1]);
          applyCut(g, x1, y1, x2, y2, true);
          g.cycleIdx = cfg.precut;
        }
        return g;
      });
      hoveredIdx = -1;
      renderAll();
      const cutG = graphs.find((g) => g.cutEdges.size > 0);
      if (cutG) setReadout(`${cutG.cutEdges.size}-body cut`, ` · ${cutG.spec.name} (${cutG.spec.order})`);
    };

    const svgPt = (event) => {
      const pt = svg.createSVGPoint();
      pt.x = event.clientX; pt.y = event.clientY;
      const ctm = svg.getScreenCTM();
      return ctm ? pt.matrixTransform(ctm.inverse()) : { x: viewW * 0.5, y: viewH * 0.5 };
    };

    const findNearestGraph = (p) => {
      let best = -1, bestScore = Infinity;
      for (let idx = graphs.length - 1; idx >= 0; idx -= 1) {
        const g = graphs[idx];
        const d = Math.hypot(p.x - g.cfg.cx, p.y - g.cfg.cy);
        if (d < g.cfg.effScale * 0.94) {
          const score = d - g.cfg.layer * 6;
          if (score < bestScore) { bestScore = score; best = idx; }
        }
      }
      return best;
    };

    const cycleGraphCut = (idx) => {
      const g = graphs[idx];
      if (!g) return;
      const next = g.cycleIdx + 1;
      if (next >= g.spec.cuts.length) {
        g.cutLine = null; g.cutEdges = new Set(); g.hits = [];
        g.cleaveTarget = 0; g.cycleIdx = -1;
        setReadout("", `${g.spec.name} healed`);
        startAnim();
      } else {
        const [p1, p2] = g.spec.cuts[next];
        const [x1, y1] = localToWorld(g.cfg, p1[0], p1[1]);
        const [x2, y2] = localToWorld(g.cfg, p2[0], p2[1]);
        const count = applyCut(g, x1, y1, x2, y2, false);
        g.cycleIdx = next;
        setReadout(`${count}-body cut`, ` · ${g.spec.name} (${g.spec.order})`);
      }
    };

    const setSliceMode = (next, announce = false) => {
      sliceMode = Boolean(next);
      if (sliceMode) heroSliceStage.dataset.sliceMode = "on";
      else delete heroSliceStage.dataset.sliceMode;
      modeBtn?.setAttribute("aria-pressed", String(sliceMode));
      if (!sliceMode && blade) {
        blade = null;
        renderAll();
      }
      if (announce) {
        if (sliceMode) setReadout("slice mode", " · drag to cut");
        else setReadout("", "tap any diagram to cut");
      }
    };

    if (svg) {
      svg.addEventListener("pointerdown", (event) => {
        if (event.pointerType === "mouse" && event.button !== 0) return;
        if (event.pointerType === "touch") {
          heroSliceStage.dataset.touchSeen = "";
          if (!sliceMode) {
            if (touchTap && touchTap.id !== event.pointerId) {
              touchTap = null;
              return;
            }
            touchTap = {
              id: event.pointerId,
              clientX: event.clientX,
              clientY: event.clientY,
              moved: false,
            };
            return;
          }
        }
        event.preventDefault();
        try { svg.setPointerCapture(event.pointerId); } catch {}
        const p = svgPt(event);
        blade = { x1: p.x, y1: p.y, x2: p.x, y2: p.y, moved: false };
        renderAll();
      });
      svg.addEventListener("pointermove", (event) => {
        if (event.pointerType === "touch" && !sliceMode) {
          if (touchTap && touchTap.id === event.pointerId) {
            if (Math.hypot(event.clientX - touchTap.clientX, event.clientY - touchTap.clientY) > 10) {
              touchTap.moved = true;
            }
          }
          return;
        }
        const p = svgPt(event);
        if (blade) {
          blade.x2 = p.x; blade.y2 = p.y;
          if (Math.hypot(blade.x2 - blade.x1, blade.y2 - blade.y1) > 10) blade.moved = true;
          renderAll();
          return;
        }
        if (event.pointerType === "touch") return;
        const hit = findNearestGraph(p);
        if (hit !== hoveredIdx) {
          hoveredIdx = hit;
          if (hit >= 0) {
            const g = graphs[hit];
            if (g.cutEdges.size > 0) setReadout(`${g.cutEdges.size}-body cut`, ` · ${g.spec.name} (${g.spec.order})`);
            else setReadout("", `${g.spec.name} (${g.spec.order})`);
          }
          renderAll();
        }
      });
      svg.addEventListener("pointerleave", () => {
        if (!blade && hoveredIdx !== -1) { hoveredIdx = -1; renderAll(); }
      });
      const finishBlade = () => {
        if (!blade) return;
        const b = blade;
        blade = null;
        if (!b.moved) {
          const idx = findNearestGraph({ x: b.x1, y: b.y1 });
          if (idx >= 0) {
            cycleGraphCut(idx);
            renderAll();
            return;
          }
        } else {
          let cutGraphs = 0, totalEdges = 0, lastG = null;
          graphs.forEach((g) => {
            const count = applyCut(g, b.x1, b.y1, b.x2, b.y2, false);
            if (count > 0) { cutGraphs += 1; totalEdges += count; lastG = g; }
          });
          if (cutGraphs === 1 && lastG) {
            setReadout(`${totalEdges}-body cut`, ` · ${lastG.spec.name} (${lastG.spec.order})`);
          } else if (cutGraphs > 1) {
            setReadout(`${cutGraphs} diagrams sliced`, ` · ${totalEdges} on-shell propagators`);
          }
        }
        renderAll();
      };
      svg.addEventListener("pointerup", (event) => {
        if (event.pointerType === "touch" && !sliceMode) {
          const tap = touchTap;
          touchTap = null;
          if (tap && tap.id === event.pointerId && !tap.moved) {
            const idx = findNearestGraph(svgPt(event));
            if (idx >= 0) {
              cycleGraphCut(idx);
              renderAll();
            }
          }
          return;
        }
        finishBlade();
      });
      svg.addEventListener("pointercancel", (event) => {
        if (touchTap && touchTap.id === event.pointerId) {
          touchTap = null;
          return;
        }
        finishBlade();
      });
    }

    [modeBtn, scatterBtn, healBtn].forEach((btn) => btn?.removeAttribute("tabindex"));
    modeBtn?.addEventListener("click", () => setSliceMode(!sliceMode, true));
    document.addEventListener("keydown", (event) => {
      if (event.key === "Escape" && sliceMode) setSliceMode(false, true);
    });
    scatterBtn?.addEventListener("click", () => {
      scatterSeed = (scatterSeed * 1664525 + 1013904223) >>> 0;
      rebuild();
    });
    healBtn?.addEventListener("click", () => {
      graphs.forEach((g) => {
        g.cutLine = null; g.cutEdges = new Set(); g.hits = [];
        g.cleaveTarget = 0; g.cycleIdx = -1;
      });
      const canFreehand = sliceMode || (!coarseQuery.matches && !("touchSeen" in heroSliceStage.dataset));
      setReadout("", canFreehand ? "drag across any diagram to cut" : "tap any diagram to cut");
      startAnim();
    });

    const maybeRebuild = () => {
      const rect = heroSliceStage.getBoundingClientRect();
      const k = `${mobileQuery.matches}-${Math.round((rect.width || 0) / 24)}-${Math.round((rect.height || 0) / 24)}`;
      if (k !== lastSizeKey) rebuild();
    };
    if (typeof ResizeObserver === "function") {
      new ResizeObserver(maybeRebuild).observe(heroSliceStage);
    }
    window.addEventListener("resize", maybeRebuild);
    document.fonts?.ready?.then(() => rebuild());
    rebuild();
  }

  // Pointing at a package highlights the workflow plates that use it.
  const packageStrip = document.querySelector(".portal-packages");
  if (packageStrip) {
    const packageLinks = [...packageStrip.querySelectorAll("a[data-pkg]")];
    const plates = [...document.querySelectorAll(".portal-atlas [data-pkgs]")];
    const packageLink = (node) => node?.closest?.(".portal-packages a[data-pkg]") ?? null;
    const highlightPackage = (link) => {
      const name = link?.dataset.pkg ?? null;
      document.querySelectorAll(".portal-atlas").forEach((atlas) => atlas.classList.toggle("is-filtering", name !== null));
      plates.forEach((plate) => {
        plate.classList.toggle("is-match", name !== null && plate.dataset.pkgs.split(" ").includes(name));
      });
      packageLinks.forEach((candidate) => candidate.classList.toggle("is-active", candidate === link));
    };
    const leavePackage = (event) => {
      const from = packageLink(event.target);
      if (!from || from.contains(event.relatedTarget)) return;
      // A pointer leaving the strip falls back to the keyboard-focused package, if any.
      const focused = event.type === "pointerout" ? packageStrip.querySelector("a[data-pkg]:focus") : null;
      highlightPackage(packageLink(event.relatedTarget) ?? focused);
    };
    packageStrip.addEventListener("pointerover", (event) => {
      const link = packageLink(event.target);
      if (link && event.pointerType !== "touch") highlightPackage(link);
    });
    packageStrip.addEventListener("focusin", (event) => {
      const link = packageLink(event.target);
      if (link) highlightPackage(link);
    });
    packageStrip.addEventListener("pointerout", leavePackage);
    packageStrip.addEventListener("focusout", leavePackage);
  }

  // Tensor plate: contract μ (A·B → C), or trace the metric g^μ_μ, which then
  // collapses to D = 4 − 2ε. Every state is pre-rendered; only one is shown.
  if (document.querySelector("[data-tensor-stage]")) {
    const reducedMotion = matchMedia("(prefers-reduced-motion: reduce)");
    const tensorTimers = new WeakMap();
    const tensorScope = (node) => node.closest(".plate-art") ?? node.parentElement ?? document;
    const setTensor = (stage, state) => {
      clearTimeout(tensorTimers.get(stage));
      const hadFocus = stage.contains(document.activeElement);
      stage.dataset.state = state;
      let shown = null;
      stage.querySelectorAll("[data-tensor-frame]").forEach((frame) => {
        frame.hidden = frame.dataset.tensorFrame !== state;
        if (!frame.hidden) shown = frame;
      });
      if (hadFocus) shown?.querySelector("[data-tensor-mu]")?.focus();
      tensorScope(stage).querySelectorAll("[data-contract-mode]").forEach((button) => {
        const on = button.dataset.contractMode === "ab" ? state === "ab" : state === "metric" || state === "dim";
        button.setAttribute("aria-pressed", String(on));
      });
      if (state === "metric") {
        tensorTimers.set(stage, setTimeout(() => setTensor(stage, "dim"), reducedMotion.matches ? 0 : 850));
      }
    };
    const toggleTensor = (control) => {
      const mode = control.closest("[data-contract-mode]")?.dataset.contractMode;
      const stage = mode ? tensorScope(control).querySelector("[data-tensor-stage]") : control.closest("[data-tensor-stage]");
      if (!stage) return;
      const now = stage.dataset.state || "open";
      const next = mode === "ab" ? (now === "ab" ? "open" : "ab")
        : mode === "metric" ? (now === "metric" || now === "dim" ? "open" : "metric")
        : {open: "ab", ab: "open", metric: "dim", dim: "metric"}[now] ?? "open";
      setTensor(stage, next);
    };
    document.addEventListener("click", (event) => {
      const control = event.target.closest?.("[data-contract-mode], [data-tensor-mu]");
      if (control) toggleTensor(control);
    });
    document.addEventListener("keydown", (event) => {
      if (event.key !== "Enter" && event.key !== " ") return;
      const control = event.target.closest?.("[data-tensor-mu]");
      if (!control) return;
      event.preventDefault();
      toggleTensor(control);
    });
    // Tensor nodes become buttons only once this script can contract them.
    document.querySelectorAll("[data-tensor-mu]").forEach((control) => {
      control.setAttribute("role", "button");
      control.setAttribute("tabindex", "0");
    });
  }

  const pythonTokens = /(?<comment>#[^\n]*)|(?<string>[rRuUbBfF]{0,2}(?:"""[\s\S]*?"""|'''[\s\S]*?'''|"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'))|(?<keyword>\b(?:False|None|True|and|as|assert|async|await|break|case|class|continue|def|del|elif|else|except|finally|for|from|global|if|import|in|is|lambda|match|nonlocal|not|or|pass|raise|return|try|while|with|yield)\b)|(?<number>\b(?:0[xX][\dA-Fa-f](?:_?[\dA-Fa-f])*|\d(?:_?\d)*(?:\.\d(?:_?\d)*)?(?:[eE][+-]?\d(?:_?\d)*)?j?)\b)|(?<call>\b[A-Za-z_]\w*(?=\s*\())|(?<operator>->|:=|==|!=|<=|>=|\/\/|\*\*|<<|>>|[-+*/%@&|^~<>:=])/g;
  const syntaxSelector = ".syntax-call, .syntax-comment, .syntax-keyword, .syntax-number, .syntax-operator, .syntax-string";
  const writeClipboard = async (value) => {
    if (navigator.clipboard?.writeText) {
      try {
        await navigator.clipboard.writeText(value);
        return;
      } catch {
        // Fall through for browsers that expose Clipboard without granting it.
      }
    }
    const input = document.createElement("textarea");
    input.value = value;
    input.readOnly = true;
    input.setAttribute("aria-hidden", "true");
    Object.assign(input.style, { position: "fixed", inset: "0 auto auto -100vw", opacity: "0" });
    body.append(input);
    let copied = false;
    try {
      input.select();
      copied = document.execCommand("copy");
    } finally {
      input.remove();
    }
    if (!copied) throw new Error("clipboard copy unavailable");
  };

  // Opens the details and clears any filter hiding a fragment target; false when it redirects away.
  const revealReferenceFragment = (hash = location.hash) => {
    const target = document.getElementById(fragmentId(hash));
    if (!target) return true;
    if (target.matches("a[data-reference-redirect]") && target.href) {
      location.replace(target.href);
      return false;
    }
    if (target.closest("[hidden]")) {
      const filterRoot = target.closest("[data-reference-filter-root]");
      const filterInput = filterRoot?.querySelector("[data-reference-filter]");
      if (filterInput && filterInput.value) {
        filterInput.value = "";
        filterInput.dispatchEvent(new Event("input"));
      }
    }
    if (target.matches("details")) target.open = true;
    let parent = target.parentElement?.closest("details");
    while (parent) {
      parent.open = true;
      parent = parent.parentElement?.closest("details");
    }
    return true;
  };
  addEventListener("hashchange", () => revealReferenceFragment());

  let copySerial = 0;
  let codeBlocksPromise;
  let documentationCellsPromise;
  let docsCacheWorkerRegistered = false;
  let currentRenderedUrl = `${location.pathname}${location.search}`;
  const initPageContent = (signal) => {
    initScrollspy(signal);
    initNotebooks(signal);

    // Add quiet hover permalink anchors to docs section headings that lack one.
    document.querySelectorAll(".docs-article h2[id], .docs-article h3[id]").forEach((heading) => {
      if (heading.closest(".api-member-heading") || heading.querySelector("a[href]")) return;
      const anchor = document.createElement("a");
      anchor.className = "heading-anchor";
      anchor.href = `#${encodeURIComponent(heading.id)}`;
      anchor.setAttribute("aria-label", `Link to ${heading.textContent.trim()}`);
      anchor.textContent = "#";
      heading.append(anchor);
    });

    document.querySelectorAll("code[data-lang='python']").forEach((code) => {
      const walker = document.createTreeWalker(code, NodeFilter.SHOW_TEXT, {
        acceptNode: (node) => node.parentElement?.closest(syntaxSelector)
          ? NodeFilter.FILTER_REJECT
          : NodeFilter.FILTER_ACCEPT,
      });
      const textNodes = [];
      while (walker.nextNode()) textNodes.push(walker.currentNode);
      textNodes.forEach((node) => {
        const source = node.data;
        const highlighted = document.createDocumentFragment();
        let cursor = 0;
        let found = false;
        pythonTokens.lastIndex = 0;
        for (const match of source.matchAll(pythonTokens)) {
          found = true;
          highlighted.append(source.slice(cursor, match.index));
          const token = document.createElement("span");
          token.className = `syntax-${Object.keys(match.groups).find((name) => match.groups[name])}`;
          token.textContent = match[0];
          highlighted.append(token);
          cursor = match.index + match[0].length;
        }
        if (!found) return;
        highlighted.append(source.slice(cursor));
        node.replaceWith(highlighted);
      });
    });

    document.querySelectorAll(".reference-table-wrap").forEach((region) => {
      const hint = document.createElement("p");
      hint.className = "reference-table-scroll-hint";
      hint.textContent = "Scroll table horizontally →";
      region.before(hint);
      const update = () => {
        const overflowing = region.scrollWidth > region.clientWidth + 1;
        hint.hidden = !overflowing;
        if (overflowing) {
          region.tabIndex = 0;
          region.setAttribute("role", "region");
          region.setAttribute("aria-label", "Reference table; scroll horizontally for more columns");
        } else {
          region.removeAttribute("tabindex");
          region.removeAttribute("role");
          region.removeAttribute("aria-label");
        }
      };
      const observer = new ResizeObserver(update);
      observer.observe(region);
      if (region.firstElementChild) observer.observe(region.firstElementChild);
      signal?.addEventListener("abort", () => observer.disconnect(), { once: true });
      update();
    });

    const copyButtons = new Map([...document.querySelectorAll("[data-copy-target]")]
      .map((button) => [button.dataset.copyTarget, button]));
    document.querySelectorAll(".docs-article pre, .citation-card pre").forEach((pre) => {
      let button = pre.id ? copyButtons.get(pre.id) : undefined;
      let row = pre.parentElement?.classList.contains("reference-copy-row")
        ? pre.parentElement
        : undefined;
      if (!button) {
        if (!pre.id) {
          let target;
          do {
            target = `copy-block-${++copySerial}`;
          } while (document.getElementById(target));
          pre.id = target;
        }
        button = document.createElement("button");
        button.type = "button";
        button.dataset.copyTarget = pre.id;
        button.textContent = pre.closest(".api-doc-examples")
          ? "Copy example"
          : pre.matches(".api-signature, .api-member-signature")
            ? "Copy signature"
            : "Copy code";
        copyButtons.set(pre.id, button);
      }
      if (!row) {
        row = document.createElement("div");
        row.className = "reference-copy-row api-example-copy-row";
        pre.before(row);
        row.append(pre);
      }
      if (button.parentElement !== row) row.append(button);
    });
    const staticCodeBlocks = [...document.querySelectorAll(".docs-article pre:has(> code)")].filter((pre) =>
      !pre.matches(".api-signature, .api-member-signature, .live-notebook-code-preview") &&
      !pre.closest(".live-notebook, .reference-default, .documentation-cell-output, .cm-tooltip, .documentation-type-info")
    );
    if (staticCodeBlocks.length && siteScriptSrc) {
      (codeBlocksPromise ||= import(new URL("code-blocks.js", siteScriptSrc))).then(({ frameSource }) => {
        if (signal?.aborted) return;
        staticCodeBlocks.forEach((pre) => frameSource(pre));
        scheduleScrollspy();
      }).catch((error) => console.error("Code frames:", error));
    }

    document.querySelectorAll("[data-copy-target]").forEach((button) => {
      if (button.dataset.copyWired) return;
      button.dataset.copyWired = "true";
      const label = button.textContent.trim() || "Copy code";
      button.setAttribute("aria-label", label);
      button.title = label;
      const status = document.createElement("span");
      status.className = "copy-status";
      status.setAttribute("role", "status");
      button.parentElement?.append(status);
      let resetTimer;
      const resetCopyState = () => {
        delete button.dataset.copyState;
        delete button.dataset.copyFeedback;
        button.setAttribute("aria-label", label);
        button.title = label;
        status.textContent = "";
      };
      button.addEventListener("click", async () => {
        const target = document.getElementById(button.dataset.copyTarget);
        if (!target) return;
        clearTimeout(resetTimer);
        try {
          await writeClipboard(target.textContent.trim());
          button.dataset.copyState = "copied";
          button.dataset.copyFeedback = "Copied";
          button.setAttribute("aria-label", "Copied");
          button.title = "Copied";
          status.textContent = `${label.replace(/^Copy /, "")} copied.`;
        } catch {
          button.dataset.copyState = "error";
          button.dataset.copyFeedback = "Copy unavailable";
          button.setAttribute("aria-label", "Copy unavailable");
          button.title = "Copy unavailable";
          status.textContent = "Copy unavailable. Select the code and copy it manually.";
        }
        button.focus({ preventScroll: true });
        resetTimer = setTimeout(resetCopyState, 1800);
      });
    });

    // Outline links whose heading sits inside a reference filter root follow the
    // filter: a link is hidden while its heading is hidden, and an outline with no
    // visible links is hidden with it. Clearing the filter restores both.
    const outlines = [...document.querySelectorAll(".docs-inline-toc, .docs-toc")];
    const filteredOutlineLinks = outlines.flatMap((outline) =>
      [...outline.querySelectorAll(".toc-link")].flatMap((link) => {
        const id = link.hash ? decodeURIComponent(link.hash.slice(1)) : "";
        const target = id && document.getElementById(id);
        return target?.closest("[data-reference-filter-root]") ? [{link, target}] : [];
      })
    );
    const syncFilteredOutlines = () => {
      if (!filteredOutlineLinks.length) return;
      filteredOutlineLinks.forEach(({link, target}) => {
        link.hidden = Boolean(target.closest("[hidden]"));
      });
      outlines.forEach((outline) => {
        outline.hidden = !outline.querySelector(".toc-link:not([hidden])");
      });
      scheduleScrollspy();
    };

    document.querySelectorAll("[data-reference-filter]").forEach((input) => {
      const filterRoot = input.closest("[data-reference-filter-root]");
      const scope = filterRoot?.querySelector("[data-reference-filter-scope]") ||
        document.querySelector("[data-reference-filter-scope]");
      if (!scope) return;
      const entries = [...scope.querySelectorAll("[data-reference-entry]")]
        .filter((entry) => !entry.closest("[data-reference-jump-target], [data-reference-jump-group]"));
      const groups = [...scope.querySelectorAll("[data-reference-group]")];
      // Jump-list links (such as a member overview) mirror their target entry;
      // they are not entries themselves and do not enter the count.
      const entryById = new Map(entries.filter((entry) => entry.id).map((entry) => [entry.id, entry]));
      const jumpLinks = [...(filterRoot || document).querySelectorAll("[data-reference-jump-target]")]
        .flatMap((link) => {
          const target = entryById.get(link.dataset.referenceJumpTarget);
          return target ? [{ link, target }] : [];
        });
      const jumpGroups = [...(filterRoot || document).querySelectorAll("[data-reference-jump-group]")];
      const count = input.parentElement?.querySelector("[data-reference-filter-count]") ||
        document.querySelector("[data-reference-filter-count]");
      // Plural noun for this filter's entries, such as "symbols" or "commands".
      const noun = input.dataset.referenceFilterNoun || "entries";
      const counted = (total) => {
        if (total !== 1) return `${total} ${noun}`;
        return `1 ${noun.endsWith("ies") ? `${noun.slice(0, -3)}y` : noun.replace(/s$/, "")}`;
      };
      const initialQuery = new URLSearchParams(location.search).get("q");
      if (initialQuery && !input.value) input.value = initialQuery;
      const updateReference = () => {
        const terms = input.value.trim().toLowerCase().split(/\s+/).filter(Boolean);
        let visible = 0;
        entries.forEach((entry) => {
          const haystack = (entry.dataset.referenceSearch || entry.textContent).toLowerCase();
          const match = terms.every((term) => haystack.includes(term));
          entry.hidden = !match;
          if (match) visible += 1;
        });
        groups.forEach((group) => {
          group.hidden = !group.querySelector("[data-reference-entry]:not([hidden])");
        });
        jumpLinks.forEach(({ link, target }) => {
          link.hidden = target.hidden;
          if (link.parentElement?.tagName === "LI") link.parentElement.hidden = target.hidden;
        });
        jumpGroups.forEach((group) => {
          group.hidden = !group.querySelector("[data-reference-jump-target]:not([hidden])");
        });
        if (jumpGroups.length) {
          const jumpNav = jumpGroups[0].closest(".reference-jump-nav");
          if (jumpNav) jumpNav.hidden = jumpGroups.every((group) => group.hidden);
        }
        if (count) {
          count.textContent = terms.length
            ? `${visible} of ${counted(entries.length)}`
            : counted(entries.length);
        }
        syncFilteredOutlines();
      };
      input.addEventListener("input", () => {
        const params = new URLSearchParams(location.search);
        if (input.value.trim()) params.set("q", input.value.trim());
        else params.delete("q");
        const nextUrl = `${location.pathname}${params.size ? `?${params}` : ""}${location.hash}`;
        history.replaceState(history.state, "", nextUrl);
        currentRenderedUrl = `${location.pathname}${location.search}`;
        updateReference();
      });
      updateReference();
    });

    revealReferenceFragment();
    if (document.querySelector('.docs-article pre code[data-lang], .live-notebook')) {
      loadDocumentationConfiguration().then(async ({url, value}) => {
        if (signal?.aborted) return;
        if (!docsCacheWorkerRegistered && value.cacheWorker && 'serviceWorker' in navigator) {
          docsCacheWorkerRegistered = true;
          navigator.serviceWorker.register(new URL(value.cacheWorker, url), {updateViaCache: 'none'}).catch(console.warn);
        }
        const module = await (documentationCellsPromise ||= import(new URL(value.entry, url)));
        if (signal?.aborted) return;
        await module.initialize(url);
      }).catch(error => console.error('Documentation cells:', error));
    }
  };

  // Resolve persistent header/sidebar URLs against the page URL they were
  // authored for so changing directory depth via History API keeps them valid.
  const normalizeRelativeURLs = (scope, baseHref) => {
    if (!scope) return;
    scope.querySelectorAll("a[href]").forEach((el) => {
      const raw = el.getAttribute("href");
      if (!raw || raw.startsWith("#") || /^(?:[a-z][a-z0-9+.-]*:|\/\/)/i.test(raw)) return;
      try {
        const resolved = new URL(raw, baseHref);
        el.setAttribute("href", resolved.origin === location.origin
          ? `${resolved.pathname}${resolved.search}${resolved.hash}`
          : resolved.href);
      } catch {}
    });
    scope.querySelectorAll('img[src], link[rel="icon"][href]').forEach((el) => {
      const attr = el.hasAttribute("src") ? "src" : "href";
      const raw = el.getAttribute(attr);
      if (!raw || /^(?:[a-z][a-z0-9+.-]*:|\/\/)/i.test(raw)) return;
      try {
        const resolved = new URL(raw, baseHref);
        el.setAttribute(attr, resolved.origin === location.origin
          ? `${resolved.pathname}${resolved.search}${resolved.hash}`
          : resolved.href);
      } catch {}
    });
    scope.querySelectorAll("select[data-product-select] option[value]").forEach((el) => {
      const raw = el.getAttribute("value");
      if (!raw || /^(?:[a-z][a-z0-9+.-]*:|\/\/)/i.test(raw)) return;
      try {
        const resolved = new URL(raw, baseHref);
        el.setAttribute("value", resolved.origin === location.origin
          ? `${resolved.pathname}${resolved.search}${resolved.hash}`
          : resolved.href);
      } catch {}
    });
  };

  let pageAbort = new AbortController();
  let navGeneration = 0;
  let navFetchAbort = null;
  const teardownDocsPage = async () => {
    const notebooks = [...document.querySelectorAll(".docs-main [data-notebook]")];
    const hadNotebook = notebooks.length > 0;
    pageAbort.abort();
    document.documentElement.style.setProperty("--notebook-bar-height", "0px");
    if (hadNotebook && notebookRuntime) {
      try {
        // Dispose mounted widgets while the session still accepts cleanup messages.
        notebooks.forEach((el) => el.querySelector(".live-notebook-cells")?.replaceChildren());
        await new Promise(requestAnimationFrame);
        const runtime = await notebookRuntime;
        await runtime?.stopApp?.();
      } catch {
        // Keep navigation working even if the previous notebook session failed.
      }
    }
  };

  // Soft SPA navigation across docs-shell pages keeps the live Marimo Pyodide
  // worker, documentation Python worker, and ty worker warm in RAM.
  const softNavigate = async (rawUrl, { push = true, scrollY = null } = {}) => {
    let target;
    try { target = new URL(rawUrl, location.href); } catch { window.location.assign(rawUrl); return; }
    if (target.origin !== location.origin) { window.location.assign(target.href); return; }
    const myGen = ++navGeneration;
    navFetchAbort?.abort();
    const fetchAbort = new AbortController();
    navFetchAbort = fetchAbort;
    if (searchDialog?.open) { searchFocusMoved = true; searchDialog.close(); }
    navigation?.close();
    let html;
    let finalURL = target;
    try {
      const response = await fetch(target.href, {
        signal: fetchAbort.signal,
        headers: { "X-Requested-With": "alphal00p-docs-spa" },
      });
      const contentType = response.headers.get("content-type") || "";
      if (!response.ok || !contentType.includes("text/html")) {
        window.location.assign(target.href);
        return;
      }
      finalURL = new URL(response.url || target.href, location.href);
      if (target.hash && !finalURL.hash) finalURL.hash = target.hash;
      html = await response.text();
    } catch (error) {
      if (error?.name === "AbortError") return;
      window.location.assign(target.href);
      return;
    }
    if (myGen !== navGeneration) return;
    const doc = new DOMParser().parseFromString(html, "text/html");
    const nextMain = doc.querySelector(".docs-shell > .docs-main");
    const hasSiteScript = [...doc.querySelectorAll("script[src]")].some((s) =>
      /(?:^|\/)assets\/site\.js(?:$|\?)/.test(s.getAttribute("src") || "")
    );
    if (!nextMain || !hasSiteScript) {
      window.location.assign(finalURL.href);
      return;
    }
    if (push) {
      try {
        history.replaceState({ ...(history.state || {}), spa: true, scrollY: window.scrollY }, "", location.href);
      } catch {}
    }
    await teardownDocsPage();
    if (myGen !== navGeneration) return;
    if (push) {
      history.pushState({ spa: true, scrollY: 0 }, "", finalURL.href);
    }
    currentRenderedUrl = `${location.pathname}${location.search}`;
    document.title = doc.title;
    const nextDesc = doc.querySelector('meta[name="description"]');
    const curDesc = document.querySelector('meta[name="description"]');
    if (nextDesc && curDesc) curDesc.setAttribute("content", nextDesc.getAttribute("content") || "");
    for (const key of ["docsRoot", "searchIndex", "searchRoot", "hasToc", "referenceLanguage"]) {
      if (key in doc.body.dataset) body.dataset[key] = doc.body.dataset[key];
      else delete body.dataset[key];
    }
    const curNavLinks = [...document.querySelectorAll("#portal-navigation a")];
    const nextNavLinks = [...doc.querySelectorAll("#portal-navigation a")];
    if (curNavLinks.length === nextNavLinks.length) {
      curNavLinks.forEach((link, idx) => {
        const nextCurrent = nextNavLinks[idx].getAttribute("aria-current");
        if (nextCurrent) link.setAttribute("aria-current", nextCurrent);
        else link.removeAttribute("aria-current");
      });
    }
    const curMain = document.querySelector(".docs-shell > .docs-main");
    const shell = document.querySelector(".docs-shell");
    if (curMain) {
      curMain.className = nextMain.className;
      curMain.replaceChildren(...[...nextMain.childNodes].map((node) => document.importNode(node, true)));
    }
    shell?.querySelector(":scope > .docs-toc")?.remove();
    const nextToc = doc.querySelector(".docs-shell > .docs-toc");
    if (nextToc && shell) shell.append(document.importNode(nextToc, true));
    const curLocalLabel = document.querySelector(".docs-local-bar > span");
    const nextLocalLabel = doc.querySelector(".docs-local-bar > span");
    if (curLocalLabel && nextLocalLabel) curLocalLabel.textContent = nextLocalLabel.textContent;
    const curSidebar = document.querySelector(".docs-sidebar");
    const nextSidebar = doc.querySelector(".docs-sidebar");
    if (curSidebar && nextSidebar) {
      const sameManual = curSidebar.getAttribute("aria-label") === nextSidebar.getAttribute("aria-label");
      if (sameManual) {
        navigation?.syncCurrent(finalURL.pathname);
      } else {
        curSidebar.setAttribute("aria-label", nextSidebar.getAttribute("aria-label") || "");
        curSidebar.replaceChildren(...[...nextSidebar.childNodes].map((node) => document.importNode(node, true)));
        normalizeRelativeURLs(curSidebar, finalURL.href);
        navigation?.refreshSidebar();
      }
    }
    pageAbort = new AbortController();
    initPageContent(pageAbort.signal);
    if (finalURL.hash) {
      const hashTarget = document.getElementById(fragmentId(finalURL.hash));
      if (hashTarget) hashTarget.scrollIntoView({ block: "start" });
      else window.scrollTo(0, 0);
    } else if (typeof scrollY === "number") {
      window.scrollTo(0, scrollY);
    } else {
      window.scrollTo(0, 0);
    }
    syncExplicitTheme();
  };

  if (document.querySelector(".docs-shell")) {
    normalizeRelativeURLs(document.querySelector(".portal-header"), location.href);
    normalizeRelativeURLs(document.querySelector(".docs-sidebar"), location.href);
    normalizeRelativeURLs(document.head, location.href);
    document.addEventListener("click", (event) => {
      if (event.defaultPrevented || event.button !== 0 ||
          event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
      const link = event.target.closest?.("a[href]");
      if (!link || (link.target && link.target !== "_self") || link.hasAttribute("download")) return;
      let target;
      try { target = new URL(link.href, location.href); } catch { return; }
      if (target.origin !== location.origin) return;
      if (target.pathname === location.pathname && target.search === location.search) return;
      if (/\/reference\/rust(\/|$)/.test(target.pathname) || /\/full\//.test(target.pathname)) return;
      if (/\.(pdf|svg|png|jpe?g|webp|gif|json|whl|zip|gz|tar|py|rs|dot|wasm|txt|bib|typ)$/i.test(target.pathname)) return;
      event.preventDefault();
      void softNavigate(target.href, { push: true });
    });
    addEventListener("popstate", (event) => {
      const nextUrl = `${location.pathname}${location.search}`;
      if (nextUrl === currentRenderedUrl) return;
      void softNavigate(location.href, { push: false, scrollY: event.state?.scrollY ?? 0 });
    });
  }

  initPageContent(pageAbort.signal);
})();
