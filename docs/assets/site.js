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

  // Linnet Chalk-Slice hero pile. The first frame draws the Linnest layouts that
  // the portal inlines from assets/hero-graphs.json, so it needs no fetch. Once
  // the Linnet playground kernel has loaded, on idle or at the first pointer, a
  // sliced diagram relaxes with longer springs on its cut propagators; until
  // then it cleaves rigidly. Cuts follow Linnest's alphabet: a split gap where
  // the cut crosses a propagator, a dashed cut line, and a flag toward the final
  // state when the cut separates the incoming from the outgoing legs.
  const initHeroSlice = (signal) => {
    const heroSliceStage = document.querySelector("[data-hero-slice]");
    const svg = heroSliceStage?.querySelector("[data-hero-slice-svg]");
    if (!svg || "heroSliceReady" in heroSliceStage.dataset) return;
    heroSliceStage.dataset.heroSliceReady = "";
    const readout = heroSliceStage.querySelector("[data-hero-slice-readout]");
    const modeBtn = heroSliceStage.querySelector("[data-hero-slice-mode]");
    const scatterBtn = heroSliceStage.querySelector("[data-hero-slice-scatter]");
    const healBtn = heroSliceStage.querySelector("[data-hero-slice-heal]");
    const heroSection = heroSliceStage.closest(".portal-hero");
    const mobileQuery = window.matchMedia("(max-width: 52rem)");
    const coarseQuery = window.matchMedia("(pointer: coarse), (hover: none)");
    const reducedMotion = window.matchMedia("(prefers-reduced-motion: reduce)");
    const listen = { signal };

    const WP = { massless: 1.75, massive: 2.55, nodeR: 3.7, nodeStroke: 1.85 };
    const PILE_CFG = {
      clearance: 0.62,
      scaleBoost: 1.18,
      layerOp: [0.44, 0.68, 0.86, 1.00],
      desktopLayerOp: [0.34, 0.58, 0.84, 1.00],
    };
    // Linnest's cut alphabet in layout units (crates/linnest/src/overlays.rs),
    // for a freehand cut drawn before the kernel can: the cut line's overhang
    // past its outermost gaps, and the hoist, fly and scale of its flag.
    const CUT = { overhang: 1.15, hoist: 5.8 / 13.5, fly: 5.0 / 13.5, flag: 0.88 };
    // A sliced diagram relaxes with longer springs on its cut propagators, a
    // few solver steps per animation frame; without the kernel it cleaves.
    // Healing relaxes it without them and blends into its first layout over
    // `heal` frames, since a continued solve rests a little wider.
    const RELAX = { spring: "1.55", iterations: 5, frames: 40, heal: 28 };
    const CLEAVE = 4.6;
    // A cut diagram moves at most this close to the stage's edges, so its cut
    // line and flag stay in view; it moves back once healed.
    const CUT_MARGIN = 8;
    // A click this soon after a pointer went down, up or away on the stage
    // ends that gesture, which already cut.
    const POINTER_CLICK_MS = 1000;
    const SVG_NS = "http://www.w3.org/2000/svg";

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
    // A wider desktop stage adds these, in order, mostly behind the copy and
    // the foreground; mobile shows only the master list.
    const EXTRA_POOL = [
      { key: "sunrise", scale: 46, layer: 0 },
      { key: "box1L", scale: 49, layer: 1 },
      { key: "kite", scale: 50, layer: 0 },
      { key: "doubleBox", scale: 54, layer: 2 },
      { key: "epem", scale: 48, layer: 0 },
      { key: "hgg", scale: 48, layer: 1 },
      { key: "bubble", scale: 45, layer: 1 },
      { key: "ttBox", scale: 49, layer: 0 },
      { key: "pentabox", scale: 55, layer: 1 },
      { key: "doubleBubble", scale: 46, layer: 1 },
      { key: "ggH", scale: 47, layer: 0 },
      { key: "crossedBox", scale: 53, layer: 2 },
      { key: "tripleBox", scale: 52, layer: 1 },
      { key: "gghhh", scale: 55, layer: 0 },
    ];

    const f1 = (value) => value.toFixed(1);
    const unit = ([x, y]) => {
      const length = Math.hypot(x, y) || 1;
      return [x / length, y / length];
    };

    // Linnest path data as segments with absolute points: the kernel writes
    // absolute M, L, Q, C and Z, the bundle relative l, q, c and z after each M.
    const ARITY = { M: 2, L: 2, Q: 4, C: 6 };
    const segments = (d) => {
      const tokens = d.match(/[MLQCZ]|-?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?/gi) || [];
      const out = [];
      let index = 0, command = "", relative = false, x = 0, y = 0, startX = 0, startY = 0;
      while (index < tokens.length) {
        const token = tokens[index];
        if (/^[a-z]$/i.test(token)) {
          command = token.toUpperCase();
          relative = token !== command;
          index += 1;
          if (command === "Z") {
            out.push(["Z", []]);
            x = startX; y = startY;
          }
          continue;
        }
        const arity = ARITY[command];
        if (!arity) { index += 1; continue; }
        if (index + arity > tokens.length) break;
        const points = [];
        for (let k = 0; k < arity; k += 2) {
          const px = Number(tokens[index + k]), py = Number(tokens[index + k + 1]);
          points.push(relative ? [x + px, y + py] : [px, py]);
        }
        index += arity;
        [x, y] = points[points.length - 1];
        out.push([command, points]);
        // Coordinates repeated after a move continue it as lines.
        if (command === "M") { startX = x; startY = y; command = "L"; }
      }
      return out;
    };
    // The subpaths of segments; a move to where the last one ends continues it.
    const subpaths = (segs) => {
      const pieces = [];
      let end = null;
      for (const segment of segs) {
        const [command, points] = segment;
        const at = points[points.length - 1];
        if (command !== "M" || !end || Math.hypot(at[0] - end[0], at[1] - end[1]) > 1e-3) {
          if (command === "M" || !pieces.length) pieces.push([]);
          pieces[pieces.length - 1].push(segment);
        }
        if (at) end = at;
      }
      return pieces;
    };
    // Points along segments, with every curve flattened.
    const flatten = (segs) => {
      const points = [];
      const push = ([px, py]) => {
        const last = points[points.length - 1];
        if (!last || Math.abs(last[0] - px) > 1e-6 || Math.abs(last[1] - py) > 1e-6) points.push([px, py]);
      };
      let start = [0, 0];
      for (const [command, controls] of segs) {
        const from = points[points.length - 1] ?? start;
        if (command === "M") start = controls[0];
        if (command === "Z") {
          push(start);
        } else if (command === "Q" || command === "C") {
          const [x, y] = from;
          const [a, b, e = b] = controls;
          for (let k = 1; k <= 10; k += 1) {
            const t = k / 10, m = 1 - t;
            const w = command === "Q" ? [m * m, 2 * m * t, 0, t * t] : [m * m * m, 3 * m * m * t, 3 * m * t * t, t * t * t];
            push([
              w[0] * x + w[1] * a[0] + w[2] * b[0] + w[3] * e[0],
              w[0] * y + w[1] * a[1] + w[2] * b[1] + w[3] * e[1],
            ]);
          }
        } else {
          push(controls[0]);
        }
      }
      return points;
    };
    // Affine maps [a, b, c, d, e, f] take (x, y) to (a x + c y + e, b x + d y + f);
    // they carry Bézier segments exactly.
    const apply = (m, [x, y]) => [m[0] * x + m[2] * y + m[4], m[1] * x + m[3] * y + m[5]];
    const compose = (m, n) => [
      m[0] * n[0] + m[2] * n[1], m[1] * n[0] + m[3] * n[1],
      m[0] * n[2] + m[2] * n[3], m[1] * n[2] + m[3] * n[3],
      m[0] * n[4] + m[2] * n[5] + m[4], m[1] * n[4] + m[3] * n[5] + m[5],
    ];
    const translate = ([x, y]) => [1, 0, 0, 1, x, y];
    // Moves `a` by `da` and `b` by `db`, and everything else as its projection
    // on the chord between them, so a stroke stretches along with its ends.
    const stretch = (a, b, da, db) => {
      const ux = b[0] - a[0], uy = b[1] - a[1], n = ux * ux + uy * uy;
      if (n < 1e-12) return translate(da);
      const gx = ux / n, gy = uy / n, wx = db[0] - da[0], wy = db[1] - da[1];
      const at = gx * a[0] + gy * a[1];
      return [1 + wx * gx, wy * gx, wx * gy, 1 + wy * gy, da[0] - wx * at, da[1] - wy * at];
    };
    const mapSegments = (segs, m) => segs.map(([command, points]) => [command, points.map((point) => apply(m, point))]);
    const pathD = (segs) => segs.map(([command, points]) => command + points.map(([x, y]) => `${f1(x)} ${f1(y)}`).join(" ")).join("");

    // Cumulative arc lengths of a polyline.
    const arcs = (points) => {
      const lengths = [0];
      for (let i = 1; i < points.length; i += 1) {
        lengths.push(lengths[i - 1] + Math.hypot(points[i][0] - points[i - 1][0], points[i][1] - points[i - 1][1]));
      }
      return lengths;
    };
    const pointAt = (points, lengths, s) => {
      const total = lengths[lengths.length - 1];
      if (points.length < 2 || !(total > 0)) return [points[0][0], points[0][1]];
      const at = Math.max(0, Math.min(total, s));
      let low = 0, high = lengths.length - 1;
      while (high - low > 1) {
        const mid = (low + high) >> 1;
        if (lengths[mid] <= at) low = mid;
        else high = mid;
      }
      const t = (at - lengths[low]) / (lengths[high] - lengths[low] || 1);
      return [points[low][0] + (points[high][0] - points[low][0]) * t, points[low][1] + (points[high][1] - points[low][1]) * t];
    };

    const lineD = (points) => points.map(([x, y], i) => `${i ? "L" : "M"}${f1(x)} ${f1(y)}`).join("");
    // A smooth curve through `points`, as cubic Bézier pieces.
    const curveD = (points) => {
      let d = `M${f1(points[0][0])} ${f1(points[0][1])}`;
      for (let i = 0; i + 1 < points.length; i += 1) {
        const p0 = points[Math.max(0, i - 1)], p1 = points[i], p2 = points[i + 1];
        const p3 = points[Math.min(points.length - 1, i + 2)];
        d += `C${f1(p1[0] + (p2[0] - p0[0]) / 6)} ${f1(p1[1] + (p2[1] - p0[1]) / 6)} `
          + `${f1(p2[0] - (p3[0] - p1[0]) / 6)} ${f1(p2[1] - (p3[1] - p1[1]) / 6)} ${f1(p2[0])} ${f1(p2[1])}`;
      }
      return d;
    };
    // Centroid and principal direction of `points`, pointing up the page; a
    // single point runs across `tangent`.
    const principal = (points, tangent) => {
      const n = points.length;
      const cx = points.reduce((sum, p) => sum + p[0], 0) / n;
      const cy = points.reduce((sum, p) => sum + p[1], 0) / n;
      let axis = [-tangent[1], tangent[0]];
      if (n > 1) {
        let sxx = 0, syy = 0, sxy = 0;
        for (const [x, y] of points) {
          sxx += (x - cx) ** 2; syy += (y - cy) ** 2; sxy += (x - cx) * (y - cy);
        }
        const angle = 0.5 * Math.atan2(2 * sxy, sxx - syy);
        axis = [Math.cos(angle), Math.sin(angle)];
      }
      if (axis[1] > 1e-6 || (Math.abs(axis[1]) <= 1e-6 && axis[0] < 0)) axis = [-axis[0], -axis[1]];
      return [[cx, cy], axis];
    };
    // Where segment (x1, y1)-(x2, y2) crosses (x3, y3)-(x4, y4), as a fraction of
    // the second one.
    const crossing = (x1, y1, x2, y2, x3, y3, x4, y4) => {
      const den = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4);
      if (Math.abs(den) < 1e-9) return null;
      const t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / den;
      const u = -((x1 - x2) * (y1 - y3) - (y1 - y2) * (x1 - x3)) / den;
      return t >= 0 && t <= 1 && u >= 0 && u <= 1 ? u : null;
    };

    // Linnest's drawing of a graph, in layout units: each edge as its pieces,
    // two around the gap where a cut splits it, with its flow arrow; and the
    // marks of its cut, the dashed curve and the flag toward the final state.
    const strokeArt = (d, head) => ({ pieces: subpaths(segments(d)), head: head ? segments(head) : null });
    const marksArt = (curve, flag) => (curve ? { curve: segments(curve), flag: flag ? segments(flag) : null } : null);
    // A kernel frame as a layout: positions, centre lines and drawing.
    const frameLayout = (frame) => {
      const curve = frame.over.find((shape) => shape.fill === "none");
      const flag = frame.over.find((shape) => shape.fill !== "none");
      return {
        nodes: frame.nodes,
        anchors: frame.edges,
        paths: frame.paths.map((path) => flatten(segments(path.hit ?? path.d))),
        art: {
          edges: frame.paths.map((path) => strokeArt(path.d, path.head)),
          marks: marksArt(curve?.d, flag?.d),
        },
      };
    };

    // One bundle entry with what drawing and cutting it needs: the side each
    // path starts on, the vertices of the incoming and outgoing legs, Linnest's
    // strokes whole and split, and the canonical cuts with their marks.
    const prepare = (entry) => {
      const [cx, cy, scale] = entry.frame;
      const paths = entry.edges.map((edge) => flatten(segments(edge.path)));
      const near = (point, node) => Math.hypot(point[0] - entry.nodes[node][0], point[1] - entry.nodes[node][1]);
      const edges = entry.edges.map((edge, index) => {
        const points = paths[index];
        const first = points[0], last = points[points.length - 1];
        const internal = edge.source != null && edge.sink != null;
        const vertex = edge.source ?? edge.sink;
        // Whether the path runs along the DOT orientation: source to sink, or
        // from the free end into the vertex of an incoming leg.
        const forward = internal
          ? near(first, edge.source) <= near(first, edge.sink)
          : (near(first, vertex) <= near(last, vertex)) === (edge.source != null);
        return { ...edge, internal, vertex, forward };
      });
      const legVertices = (incoming) => [...new Set(edges
        .filter((edge) => !edge.internal && (edge.sink != null) === incoming)
        .map((edge) => edge.vertex))];
      const anchors = entry.edges.map((edge) => edge.anchor);
      const cuts = entry.cuts.map((cut) => ({
        edges: cut.edges,
        marks: marksArt(cut.curve, cut.flag),
        // The opening cut, relaxed apart as the kernel would.
        relaxed: cut.relaxed && {
          nodes: cut.relaxed.nodes,
          anchors: cut.relaxed.anchors,
          paths: cut.relaxed.edges.map((edge) => flatten(segments(edge.path))),
          art: {
            edges: cut.relaxed.edges.map((edge) => strokeArt(edge.d ?? edge.path, edge.head)),
            marks: marksArt(cut.relaxed.curve, cut.relaxed.flag),
          },
        },
      }));
      const local = ([x, y]) => [(x - cx) * scale, (cy - y) * scale];
      const markPoints = (marks) => (marks ? [...flatten(marks.curve), ...(marks.flag ? flatten(marks.flag) : [])] : []);
      return {
        ...entry,
        edges,
        cuts,
        // Where the canonical cuts reach, at rest or relaxed: their lines run
        // past the graph, and their flags further.
        cutPoints: cuts.flatMap((cut) => [...markPoints(cut.marks), ...markPoints(cut.relaxed?.art.marks)]).map(local),
        incoming: legVertices(true),
        outgoing: legVertices(false),
        // At rest, the drawing depends on the cut: see `restArt`.
        layout: { nodes: entry.nodes, anchors, paths, art: null },
        strokes: entry.edges.map((edge) => ({
          whole: strokeArt(edge.d ?? edge.path, edge.head),
          split: edge.split && { pieces: edge.split.map(segments), head: edge.splitHead ? segments(edge.splitHead) : null },
        })),
        localPoints: [...entry.nodes, ...anchors].map(([x, y]) => [(x - cx) * scale, (cy - y) * scale]),
      };
    };

    // The drawing at rest: split where `cut` crosses, with the marks of the
    // canonical cut it is, if any.
    const restArt = (spec, cut) => {
      const edges = spec.strokes.map((stroke, index) => (cut?.edges.has(index) && stroke.split) || stroke.whole);
      const canonical = cut && spec.cuts.find((candidate) => candidate.edges.length === cut.edges.size
        && candidate.edges.every((index) => cut.edges.has(index)));
      return { edges, marks: canonical?.marks ?? null };
    };

    // The vertices the incoming legs still reach without the `cut` edges, and
    // whether the outgoing legs all lie beyond them.
    const separation = (spec, cut) => {
      const neighbors = spec.nodes.map(() => []);
      spec.edges.forEach((edge, index) => {
        if (!edge.internal || cut.has(index)) return;
        neighbors[edge.source].push(edge.sink);
        neighbors[edge.sink].push(edge.source);
      });
      const initial = new Set();
      const stack = [...spec.incoming];
      while (stack.length) {
        const vertex = stack.pop();
        if (initial.has(vertex)) continue;
        initial.add(vertex);
        stack.push(...neighbors[vertex]);
      }
      const separating = spec.incoming.length > 0 && spec.outgoing.length > 0
        && !spec.outgoing.some((vertex) => initial.has(vertex));
      return { separating, initial };
    };

    let specs = null;
    const adoptBundle = (bundle) => {
      if (Array.isArray(bundle?.graphs)) specs = new Map(bundle.graphs.map((entry) => [entry.key, prepare(entry)]));
    };

    const mulberry32 = (seed) => {
      let a = seed >>> 0;
      return () => {
        a = (a + 0x6D2B79F5) | 0;
        let t = Math.imul(a ^ (a >>> 15), 1 | a);
        t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
        return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
      };
    };

    // Half extents of a graph's vertices and edge handles on the page, and
    // with `cuts` of its canonical cut lines and flags too.
    const graphHalfExtents = (spec, scale, rotDeg, cuts = false) => {
      const rad = (rotDeg * Math.PI) / 180;
      const ca = Math.cos(rad), sa = Math.sin(rad);
      let mx = 0, my = 0;
      for (const [lx, ly] of cuts ? [...spec.localPoints, ...spec.cutPoints] : spec.localPoints) {
        mx = Math.max(mx, Math.abs(lx * ca - ly * sa) * scale);
        my = Math.max(my, Math.abs(lx * sa + ly * ca) * scale);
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

    const inExclusion = (px, py, rects, padX = 10, padY = 8) => rects.some(
      (r) => px >= r.x0 - padX && px <= r.x1 + padX && py >= r.y0 - padY && py <= r.y1 + padY,
    );

    const generateLayout = (seed, W, H, isMobile) => {
      const rand = mulberry32(seed);
      const excl = measureCopyExclusions(isMobile);
      lastLineRects = excl;
      const areaT = isMobile ? 0 : Math.max(0, Math.min(1, (W * H - 900 * 440) / (1312 * 560 - 900 * 440)));
      // About one more diagram per 29k px² of stage past 230k px²: six at
      // 900 × 440, the whole pool from 1312 × 504.
      const extraCount = isMobile ? 0 : Math.max(0, Math.min(EXTRA_POOL.length, Math.round((W * H - 230000) / 29000)));
      // `slot` names an entry across rebuilds, whichever extras the area adds.
      const list = [
        ...EXTRA_POOL.slice(0, extraCount).map((raw, i) => ({ ...raw, slot: `extra${i}` })),
        ...MASTER_LIST.map((raw, i) => ({ ...raw, slot: `master${i}` })),
      ].filter((raw) => specs.has(raw.key));
      const sizeNorm = isMobile
        ? Math.min(1.0, W / 420)
        : Math.max(0.92, Math.min(1.38, Math.sqrt((W * H) / (860 * 420))));
      const scaleBoost = isMobile ? PILE_CFG.scaleBoost : PILE_CFG.scaleBoost + areaT * 0.10;
      const clearance = isMobile ? PILE_CFG.clearance : 0.47 - areaT * 0.05;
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
      // Farthest-point seeding, where another copy of the same diagram counts
      // as twice as close, so that repeats spread over the stage.
      const seeded = [heroIdx];
      for (const idx of order) {
        let bestPt = samples[0], bestD = -1;
        for (let k = 0; k < 28; k += 1) {
          const cand = samples[Math.floor(rand() * samples.length)];
          let md = Infinity;
          for (const sj of seeded) {
            const sp = pts[sj];
            const d2 = (cand[0] - sp[0]) ** 2 + (cand[1] - sp[1]) ** 2;
            md = Math.min(md, list[sj].key === list[idx].key ? d2 * 0.25 : d2);
          }
          if (md > bestD) { bestD = md; bestPt = cand; }
        }
        pts[idx] = [bestPt[0], bestPt[1]];
        seeded.push(idx);
      }

      // Weighted Lloyd relaxation on squared distances: larger diagrams claim
      // more of the stage.
      const invW2 = Float64Array.from(list, (raw) => (50 / raw.scale) ** 2);
      const px = new Float64Array(n), py = new Float64Array(n);
      for (let pass = 0; pass < lloydPasses; pass += 1) {
        const sumX = new Float64Array(n), sumY = new Float64Array(n), cnt = new Float64Array(n);
        for (let i = 0; i < n; i += 1) { px[i] = pts[i][0]; py[i] = pts[i][1]; }
        for (const [sx, sy] of samples) {
          let best = 0, bestD = Infinity;
          for (let i = 0; i < n; i += 1) {
            const ex = sx - px[i], ey = sy - py[i];
            const d = (ex * ex + ey * ey) * invW2[i];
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
        const [hx, hy] = graphHalfExtents(specs.get(raw.key), scaled, rot);
        // The stage keeps room for the cut lines and flags of the hero, which
        // opens cut; any other diagram moves into view once it is cut.
        const [kx, ky] = graphHalfExtents(specs.get(raw.key), scaled, rot, true);
        return {
          ...raw, effScale: scaled, op: layerOp[raw.layer],
          cx: pts[i][0], cy: pts[i][1], rot, hx, hy, kx, ky, isHero,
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
            if (Math.abs(nx) >= 1 || Math.abs(ny) >= 1) continue;
            const dist = Math.sqrt(nx * nx + ny * ny) || 0.001;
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
          const factorX = isForeground ? 0.82 : 0.42;
          const factorY = isForeground ? 0.80 : 0.36;
          const marginX = isForeground ? 10 : 4;
          const marginY = isForeground ? 8 : 3;
          for (const r of excl) {
            // The foreground keeps a little more air around the buttons.
            const air = isForeground && r.kind === "btn" ? 12 : 0;
            const padX = a.hx * factorX + marginX + air;
            const padY = a.hy * factorY + marginY + air;
            // The offset from the copy's box to the diagram's centre.
            const dx = a.cx - Math.max(r.x0, Math.min(r.x1, a.cx));
            const dy = a.cy - Math.max(r.y0, Math.min(r.y1, a.cy));
            const nx = dx / padX, ny = dy / padY;
            if (Math.abs(nx) >= 1 || Math.abs(ny) >= 1) continue;
            const ed = Math.sqrt(nx * nx + ny * ny);
            if (ed < 1.0) {
              if (ed < 0.01) a.cx = r.x1 + padX;
              else {
                const push = (1.0 - ed) * 0.42;
                a.cx += (nx / ed) * push * padX;
                a.cy += (ny / ed) * push * padY;
              }
            }
          }
          const padL = a.isHero ? Math.max(a.hx + 14, a.kx + CUT_MARGIN) : a.hx * (isMobile ? 0.78 : 0.65);
          const padR = a.isHero ? Math.max(a.hx + 16, a.kx + CUT_MARGIN) : a.hx * edgeBleedR;
          const padT = a.isHero ? Math.max(a.hy + 14, a.ky + CUT_MARGIN) : a.hy * (isMobile ? 0.72 : 0.54);
          const padB = a.isHero ? Math.max(a.hy + 34, a.ky + CUT_MARGIN) : a.hy * (isMobile ? 0.72 : 0.60) + (isMobile ? 18 : 16);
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
      // A foreground diagram that the pile still squeezes against the copy
      // falls back to the midground, dimmed and unlabelled behind the scrim.
      for (const a of items) {
        if (a.isHero || a.layer < 2) continue;
        const padX = a.hx * 0.82 + 10, padY = a.hy * 0.80 + 8;
        const squeezed = excl.some((r) => {
          const nx = (a.cx - Math.max(r.x0, Math.min(r.x1, a.cx))) / padX;
          const ny = (a.cy - Math.max(r.y0, Math.min(r.y1, a.cy))) / padY;
          return nx * nx + ny * ny < 0.85 * 0.85;
        });
        if (squeezed) Object.assign(a, { layer: 1, op: layerOp[1] });
      }
      return items;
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
    let kernel = null;
    let kernelRequested = false;
    // Whether the kernel has solved a cut once, and the idle warm-up that would.
    let kernelWarmed = false;
    let warmIdle = null;
    // The diagram with keyboard focus, and the one that Tab reaches in the pile.
    let focusedG = null;
    let rovingG = null;
    // The stage's layers: the scrim's blur, the diagrams, the scrim under the
    // copy, and the blade with its one line; and what the scrim was drawn for.
    let stageDefs = null, pileLayer = null, scrimLayer = null, bladeLayer = null, bladeLine = null;
    let scrimShown = "";
    let pileOrder = "";
    // The latest pointer move not yet applied: moves apply once a frame.
    let pendingMove = null, moveRaf = null;
    // Page to stage coordinates, until scrolling or layout may move the stage.
    let screenToStage = null;
    // When a pointer last went down, up or away on the stage.
    let lastPointer = -Infinity;

    // Where a diagram sits on the page: its placement, moved to keep its cut
    // in view.
    const centerOf = (g) => [g.cfg.cx + g.nudge[0], g.cfg.cy + g.nudge[1]];
    // Layout units of a graph's drawing to page pixels and back, for shifts.
    const toWorld = (g, [x, y]) => {
      const [cx, cy, scale] = g.spec.frame;
      const [px, py] = centerOf(g);
      const lx = (x - cx) * scale, ly = (cy - y) * scale;
      return [(lx * g.ca - ly * g.sa) * g.cfg.effScale + px, (lx * g.sa + ly * g.ca) * g.cfg.effScale + py];
    };
    const toLayoutShift = (g, [dx, dy]) => {
      const scale = g.spec.frame[2] * g.cfg.effScale;
      return [(dx * g.ca + dy * g.sa) / scale, (dx * g.sa - dy * g.ca) / scale];
    };
    // `toWorld` as an affine map, which carries Linnest's curves exactly.
    const pageMap = (g) => {
      const [cx, cy, scale] = g.spec.frame;
      const [px, py] = centerOf(g);
      const k = scale * g.cfg.effScale;
      return [
        k * g.ca, k * g.sa, k * g.sa, -k * g.ca,
        px - k * (g.ca * cx + g.sa * cy), py - k * (g.sa * cx - g.ca * cy),
      ];
    };
    const IDENTITY = [1, 0, 0, 1, 0, 0];

    // Per-vertex page offsets of a rigid cleave, if one shows.
    const cleaveShifts = (g) => {
      if (!g.rigid || g.cleave < 0.05) return null;
      const [nx, ny] = g.rigid.normal;
      return g.rigid.side.map((side) => [nx * side * g.cleave, ny * side * g.cleave]);
    };
    // The shifts at the start and end of edge `index`'s path.
    const endShifts = (g, index, shift) => {
      const edge = g.spec.edges[index];
      if (!edge.internal) return [shift[edge.vertex], shift[edge.vertex]];
      return edge.forward ? [shift[edge.source], shift[edge.sink]] : [shift[edge.sink], shift[edge.source]];
    };
    // Moves a path with its vertices, blending along it from one end's shift to
    // the other's.
    const shiftPath = (points, [from, to]) => {
      const lengths = arcs(points), total = lengths[lengths.length - 1] || 1;
      return points.map(([x, y], i) => {
        const w = lengths[i] / total;
        return [x + from[0] + (to[0] - from[0]) * w, y + from[1] + (to[1] - from[1]) * w];
      });
    };
    // The ends of edge `index` in `layout`, in the order its path runs: its
    // vertices, or the vertex and the free tip of a leg.
    const ends = (spec, layout, index) => {
      const edge = spec.edges[index];
      if (!edge.internal) {
        const vertex = layout.nodes[edge.vertex], tip = layout.anchors[index];
        return edge.forward === (edge.source != null) ? [vertex, tip] : [tip, vertex];
      }
      const [from, to] = edge.forward ? [edge.source, edge.sink] : [edge.sink, edge.source];
      return [layout.nodes[from], layout.nodes[to]];
    };
    // Maps that move an edge's pieces with its ends: a whole stroke stretches
    // between them, and each half of a split one goes with its own end.
    const pieceMaps = (pieces, [a, b], [da, db]) => (pieces.length > 1
      ? [translate(da), translate(db)]
      : [stretch(a, b, da, db)]);

    // Page geometry of a graph: its vertices, and the centre line of each edge,
    // which a blade crosses.
    const geometry = (g) => {
      const shift = cleaveShifts(g);
      const nodes = g.layout.nodes.map((point, vertex) => {
        const [x, y] = toWorld(g, point);
        return shift ? [x + shift[vertex][0], y + shift[vertex][1]] : [x, y];
      });
      const edges = g.layout.paths.map((path, index) => {
        const points = path.map((point) => toWorld(g, point));
        return shift ? shiftPath(points, endShifts(g, index, shift)) : points;
      });
      return { nodes, edges };
    };

    // Linnest's drawing of the graph's geometry, in layout units, with a map
    // for each piece of each edge: the kernel's frame or the bundle's, as drawn,
    // or during a heal the uncut drawing it started from, else the one at rest,
    // stretched onto the blend.
    const artOf = (g) => {
      const fixed = (art) => ({ ...art, edges: art.edges.map((edge) => ({ ...edge, maps: edge.pieces.map(() => IDENTITY) })) });
      if (g.layout.art) return fixed(g.layout.art);
      if (g.layout === g.spec.layout) return fixed(restArt(g.spec, g.cut));
      const whole = g.healing?.from?.art?.edges.every((edge) => edge.pieces.length === 1);
      const from = whole ? g.healing.from : g.spec.layout;
      const art = from.art ?? restArt(g.spec, null);
      return {
        marks: null,
        edges: art.edges.map((edge, index) => {
          const [a, b] = ends(g.spec, from, index);
          const [toA, toB] = ends(g.spec, g.layout, index);
          const moves = [[toA[0] - a[0], toA[1] - a[1]], [toB[0] - b[0], toB[1] - b[1]]];
          return { ...edge, maps: pieceMaps(edge.pieces, [a, b], moves) };
        }),
      };
    };

    // Where the halves of a split edge face each other: the middle of the gap,
    // and the direction across it.
    const gapOf = (halves) => {
      const tips = halves.map((segs) => [segs[0][1][0], segs[segs.length - 1][1].at(-1)]);
      let best = null;
      for (const a of tips[0]) {
        for (const b of tips[1]) {
          const width = Math.hypot(b[0] - a[0], b[1] - a[1]);
          if (!best || width < best.width) best = { width, a, b };
        }
      }
      const { a, b } = best;
      return { at: [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2], tangent: unit([b[0] - a[0], b[1] - a[1]]) };
    };

    // A dashed cut line through the gaps, past them by Linnest's overhang, with
    // a flag at its upper end toward the final state when the cut separates the
    // states: the marks of a freehand cut that the kernel has not drawn yet.
    const cutMarks = (g, gaps, nodes, initial, separating) => {
      const [origin, axis] = principal(gaps.map((gap) => gap.at), gaps[0].tangent);
      const sorted = gaps.map((gap) => gap.at).sort((a, b) =>
        ((a[0] - origin[0]) * axis[0] + (a[1] - origin[1]) * axis[1])
        - ((b[0] - origin[0]) * axis[0] + (b[1] - origin[1]) * axis[1]));
      const unitPx = g.spec.frame[2] * g.cfg.effScale;
      const over = Math.max(8, CUT.overhang * unitPx);
      const last = sorted.length - 1;
      const startDir = last ? unit([sorted[1][0] - sorted[0][0], sorted[1][1] - sorted[0][1]]) : axis;
      const endDir = last ? unit([sorted[last][0] - sorted[last - 1][0], sorted[last][1] - sorted[last - 1][1]]) : axis;
      const start = [sorted[0][0] - startDir[0] * over, sorted[0][1] - startDir[1] * over];
      const end = [sorted[last][0] + endDir[0] * over, sorted[last][1] + endDir[1] * over];
      let flag = "";
      const finals = nodes.filter((_, vertex) => !initial.has(vertex));
      if (separating && finals.length) {
        const hoist = Math.max(4.5, CUT.hoist * CUT.flag * unitPx);
        const fly = Math.max(3.8, CUT.fly * CUT.flag * unitPx);
        const fx = finals.reduce((sum, p) => sum + p[0], 0) / finals.length;
        const fy = finals.reduce((sum, p) => sum + p[1], 0) / finals.length;
        let [nx, ny] = [-endDir[1], endDir[0]];
        if ((fx - end[0]) * nx + (fy - end[1]) * ny < 0) [nx, ny] = [-nx, -ny];
        flag = `${lineD([
          end,
          [end[0] - endDir[0] * hoist, end[1] - endDir[1] * hoist],
          [end[0] - endDir[0] * hoist * 0.5 + nx * fly, end[1] - endDir[1] * hoist * 0.5 + ny * fly],
        ])}Z`;
      }
      return { curve: curveD([start, ...sorted, end]), flag, start };
    };

    const cutTitle = (g) => (g.cut.separating ? `${g.cut.edges.size}-body cut` : `Cut (${g.cut.edges.size})`);

    // Cached page drawing of a graph; it changes only with its geometry. Every
    // stroke is Linnest's, through affine maps: onto the page, and apart along
    // a rigid cleave.
    const drawing = (g) => {
      const key = `${g.version}:${g.cleave.toFixed(2)}:${g.nudge.map(f1).join(",")}`;
      if (g.drawn?.key === key) return g.drawn;
      const geom = geometry(g);
      const art = artOf(g);
      const page = pageMap(g);
      const shift = cleaveShifts(g)?.map((offset) => toLayoutShift(g, offset));
      const gaps = new Map();
      const edges = art.edges.map((edge, index) => {
        const cleave = shift
          ? pieceMaps(edge.pieces, ends(g.spec, g.layout, index), endShifts(g, index, shift))
          : edge.pieces.map(() => IDENTITY);
        const maps = edge.maps.map((base, k) => compose(page, compose(cleave[k], base)));
        const pieces = edge.pieces.map((segs, k) => mapSegments(segs, maps[k]));
        if (pieces.length > 1) gaps.set(index, gapOf(pieces));
        return {
          ds: pieces.map(pathD),
          split: pieces.length > 1,
          // A split edge carries its arrow on its first half, as Linnest draws it.
          arrow: edge.head ? pathD(mapSegments(edge.head, maps[0])) : "",
        };
      });
      let cut = null;
      if (!g.cut) {
        // Healing: the marks go at once, the strokes close as the layout does.
      } else if (art.marks) {
        const curve = mapSegments(art.marks.curve, page);
        const flag = art.marks.flag ? pathD(mapSegments(art.marks.flag, page)) : "";
        cut = { curve: pathD(curve), flag, start: curve[0][1][0] };
      } else if (g.cut) {
        const cutGaps = [...g.cut.edges].map((index) => gaps.get(index)).filter(Boolean);
        if (cutGaps.length) cut = cutMarks(g, cutGaps, geom.nodes, g.cut.initial, g.cut.separating);
      }
      if (cut) cut.box = bounds([...flatten(segments(cut.curve)), ...flatten(segments(cut.flag))]);
      const box = bounds([...geom.nodes, ...geom.edges.flat()], cut?.box);
      g.drawn = { key, geom, edges, gaps, cut, box };
      return g.drawn;
    };

    // The box `[x0, y0, x1, y1]` around `points` and the box `with`.
    const bounds = (points, within = null) => points.reduce(
      ([x0, y0, x1, y1], [x, y]) => [Math.min(x0, x), Math.min(y0, y), Math.max(x1, x), Math.max(y1, y)],
      within ?? [Infinity, Infinity, -Infinity, -Infinity],
    );
    // How far a diagram moves from its placement to keep the line and flag of
    // its cut on the stage, `CUT_MARGIN` clear of every edge: none without a
    // cut, and centred on a stage too small for them.
    const nudgeFor = (g, cut) => {
      if (!cut || !Number.isFinite(cut.box[0])) return [0, 0];
      const fit = (low, high, size) => {
        if (high - low > size - 2 * CUT_MARGIN) return (size - low - high) / 2;
        if (low < CUT_MARGIN) return CUT_MARGIN - low;
        if (high > size - CUT_MARGIN) return size - CUT_MARGIN - high;
        return 0;
      };
      const [x0, y0, x1, y1] = cut.box;
      return [fit(x0 - g.nudge[0], x1 - g.nudge[0], viewW), fit(y0 - g.nudge[1], y1 - g.nudge[1], viewH)];
    };
    // Along which axes the line or flag of a cut comes closer than
    // `CUT_MARGIN` to an edge of the stage.
    const offStage = (cut) => {
      if (!cut || !Number.isFinite(cut.box[0])) return [false, false];
      const [x0, y0, x1, y1] = cut.box;
      return [[x0, x1, viewW], [y0, y1, viewH]]
        .map(([low, high, size]) => low < CUT_MARGIN - 1e-6 || high > size - CUT_MARGIN + 1e-6);
    };

    // Propagators that a stroke crosses; none if it misses the diagram's box.
    const hitEdges = (g, x1, y1, x2, y2) => {
      const { geom, box } = drawing(g);
      if (Math.max(x1, x2) < box[0] || Math.min(x1, x2) > box[2]
        || Math.max(y1, y2) < box[1] || Math.min(y1, y2) > box[3]) return new Set();
      return new Set(g.spec.edges.flatMap((edge, index) => {
        if (!edge.internal) return [];
        const points = geom.edges[index];
        const crossed = points.some((point, i) => i > 0
          && crossing(x1, y1, x2, y2, points[i - 1][0], points[i - 1][1], point[0], point[1]) != null);
        return crossed ? [index] : [];
      }));
    };

    // The uncut geometry a rigid cleave displaces, and whether that geometry is
    // already off the bundle's layout.
    const restOf = (g) => (g.rigid
      ? { layout: g.rigid.base, relaxed: g.rigid.relaxed }
      : { layout: g.layout, relaxed: g.relaxed });
    // Turn a shown cleave into geometry, so that what comes next starts there.
    // The shift applies to the geometry the cleave started from, never to an
    // already cleaved one, so baking twice moves nothing twice.
    const bakeCleave = (g) => {
      const shift = cleaveShifts(g);
      if (shift) {
        const layoutShift = shift.map((offset) => toLayoutShift(g, offset));
        const { nodes, anchors, paths } = restOf(g).layout;
        // Linnest's strokes go along, through the same maps as on the page; the
        // cut's marks stay, as a cleave keeps the middle of every gap in place.
        const art = artOf(g);
        g.layout = {
          art: {
            marks: art.marks,
            edges: art.edges.map((edge, index) => {
              const cleave = pieceMaps(edge.pieces, ends(g.spec, g.layout, index), endShifts(g, index, layoutShift));
              const maps = edge.maps.map((base, k) => compose(cleave[k], base));
              return {
                pieces: edge.pieces.map((segs, k) => mapSegments(segs, maps[k])),
                head: edge.head && mapSegments(edge.head, maps[0]),
              };
            }),
          },
          nodes: nodes.map(([x, y], vertex) => [x + layoutShift[vertex][0], y + layoutShift[vertex][1]]),
          anchors: anchors.map(([x, y], index) => {
            const [from, to] = endShifts(g, index, layoutShift);
            return [x + (from[0] + to[0]) / 2, y + (from[1] + to[1]) / 2];
          }),
          paths: paths.map((points, index) => shiftPath(points, endShifts(g, index, layoutShift))),
        };
        g.relaxed = true;
      }
      g.rigid = null;
      g.cleave = 0;
      g.cleaveTarget = 0;
      g.version += 1;
    };

    const dropSession = (g) => {
      if (!g.session) return;
      try { kernel?.call("pg_drop", g.session.handle); } catch {}
      g.session = null;
    };
    const loseKernel = (error) => {
      console.warn("Hero diagrams: the Linnet kernel stopped, cuts cleave rigidly now.", error);
      graphs.forEach(dropSession);
      kernel = null;
    };
    // A solver frame becomes the geometry, or the layout a heal blends from.
    const showFrame = (g, frame) => {
      const layout = frameLayout(frame);
      if (g.healing) {
        g.healing.from = layout;
        return;
      }
      g.layout = layout;
      g.relaxed = true;
      g.version += 1;
    };
    const resample = (points, count) => {
      const lengths = arcs(points), total = lengths[lengths.length - 1];
      return Array.from({ length: count }, (_, i) => pointAt(points, lengths, (total * i) / (count - 1)));
    };
    const blend = (a, b, w) => [a[0] + (b[0] - a[0]) * w, a[1] + (b[1] - a[1]) * w];
    const blendLayout = (a, b, w) => ({
      nodes: a.nodes.map((point, i) => blend(point, b.nodes[i], w)),
      anchors: a.anchors.map((point, i) => blend(point, b.anchors[i], w)),
      paths: a.paths.map((path, i) => {
        const count = Math.max(16, path.length, b.paths[i].length);
        const rest = resample(b.paths[i], count);
        return resample(path, count).map((point, k) => blend(point, rest[k], w));
      }),
    });
    const stepSession = (g, iterations) => {
      try {
        const frame = kernel.request("pg_step", g.session.handle, iterations);
        showFrame(g, frame);
        g.session.frames += 1;
        if (frame.done || g.session.frames >= RELAX.frames) dropSession(g);
      } catch (error) {
        loseKernel(error);
      }
    };
    // Relax g from its current geometry with the Linnet kernel: apart along its
    // cut, or back together without one. False if the kernel is not there.
    const relax = (g) => {
      if (!kernel) return false;
      dropSession(g);
      bakeCleave(g);
      const request = {
        dot: g.spec.dot,
        solver: g.spec.solver,
        start: { nodes: g.layout.nodes, edges: g.layout.anchors },
      };
      if (g.cut) {
        request.edge_attributes = Object.fromEntries([...g.cut.edges]
          .map((index) => [index, { cut: "R", "spring-length": RELAX.spring }]));
      }
      try {
        const opened = kernel.open(request);
        kernelWarmed = true;
        g.session = { handle: opened.handle, frames: 0 };
        showFrame(g, opened.frame);
      } catch (error) {
        loseKernel(error);
        return false;
      }
      if (reducedMotion.matches) {
        while (g.session && kernel) stepSession(g, 60);
      }
      startAnim();
      return true;
    };

    const cleaveRigidly = (g, instant) => {
      const { geom, gaps: split } = drawing(g);
      const gaps = [...g.cut.edges].map((index) => split.get(index)).filter(Boolean);
      if (!gaps.length) return;
      const [origin, axis] = principal(gaps.map((gap) => gap.at), gaps[0].tangent);
      let normal = [-axis[1], axis[0]];
      const across = ([x, y]) => (x - origin[0]) * normal[0] + (y - origin[1]) * normal[1];
      let side;
      if (g.cut.separating) {
        const initial = geom.nodes.filter((_, vertex) => g.cut.initial.has(vertex));
        const lean = initial.reduce((sum, point) => sum + across(point), 0);
        if (lean > 0) normal = [-normal[0], -normal[1]];
        side = geom.nodes.map((_, vertex) => (g.cut.initial.has(vertex) ? -1 : 1));
      } else {
        side = geom.nodes.map((point) => (across(point) >= 0 ? 1 : -1));
      }
      g.rigid = { side, normal, base: g.layout, relaxed: g.relaxed };
      g.cleaveTarget = CLEAVE;
      if (instant || reducedMotion.matches) g.cleave = CLEAVE;
      g.version += 1;
      startAnim();
    };

    // Cut the propagators in `edges` and pull the graph apart along them: the
    // kernel relaxes it from wherever it is now, while a rigid cleave always
    // starts from the drawing at rest, which Linnest split where the cut
    // crosses, so slicing a cleaved diagram again does not push it further
    // apart. A rigid cut made because the kernel is not there yet is
    // `deferred`: it relaxes once the kernel arrives.
    const setCut = (g, edges, instant = false) => {
      const shown = g.cleave;
      g.healing = null;
      bakeCleave(g);
      const { separating, initial } = separation(g.spec, edges);
      g.cut = { edges, separating, initial, deferred: false };
      g.version += 1;
      if (instant || !relax(g)) {
        dropSession(g);
        g.layout = g.spec.layout;
        g.relaxed = false;
        g.cut.deferred = !instant;
        g.version += 1;
        cleaveRigidly(g, instant);
        // The same cut again shows no jump; another one opens from as far.
        if (!instant && !reducedMotion.matches) g.cleave = shown;
      }
      return edges.size;
    };
    const canonicalCut = (g, index, instant = false) => {
      g.cycleIdx = index;
      return setCut(g, new Set(g.spec.cuts[index].edges), instant);
    };
    // A diagram that opens cut shows its cut relaxed apart as the bundle has it
    // from the kernel, or else cleaved rigidly.
    const openCut = (g, index) => {
      const { edges, relaxed } = g.spec.cuts[index];
      if (!relaxed) return canonicalCut(g, index, true);
      const cut = new Set(edges);
      g.cycleIdx = index;
      g.cut = { edges: cut, ...separation(g.spec, cut), deferred: false };
      g.layout = relaxed;
      g.relaxed = true;
      g.version += 1;
      return cut.size;
    };
    // Without motion, a healed diagram is at once back at rest, uncleaved.
    const heal = (g) => {
      const rigidOnly = Boolean(g.rigid) && !g.relaxed;
      g.cut = null;
      g.cycleIdx = -1;
      g.version += 1;
      if (reducedMotion.matches) {
        dropSession(g);
        Object.assign(g, {
          rigid: null, cleave: 0, cleaveTarget: 0, healing: null, layout: g.spec.layout, relaxed: false,
        });
        return;
      }
      if (rigidOnly) {
        g.cleaveTarget = 0;
        startAnim();
        return;
      }
      if (!g.relaxed) return;
      bakeCleave(g);
      g.healing = { frames: 0, from: g.layout };
      relax(g);
      startAnim();
    };

    // Without motion, a diagram is at once where it is heading: healed, relaxed
    // to the end, and fully cleaved and moved into view.
    const finishMotion = (g) => {
      if (g.healing) {
        g.healing = null;
        dropSession(g);
        g.layout = g.spec.layout;
        g.relaxed = false;
        g.version += 1;
      }
      while (g.session && kernel) stepSession(g, 60);
      g.cleave = g.cleaveTarget;
      if (!g.cleave) g.rigid = null;
      g.nudge = g.nudgeTarget;
    };
    // Motion turned off mid-animation stops it where it was going.
    reducedMotion.addEventListener("change", () => {
      if (!reducedMotion.matches) return;
      if (animRaf) cancelAnimationFrame(animRaf);
      animRaf = null;
      graphs.forEach(finishMotion);
      renderAll();
    }, listen);

    const tick = () => {
      animRaf = null;
      flushFrameMove();
      if (reducedMotion.matches) {
        graphs.forEach(finishMotion);
        renderAll();
        return;
      }
      let active = false;
      for (const g of graphs) {
        if (g.session && kernel) stepSession(g, RELAX.iterations);
        if (g.healing) {
          const healing = g.healing;
          healing.frames += 1;
          const w = Math.min(1, healing.frames / RELAX.heal);
          g.version += 1;
          if (w < 1) {
            g.layout = blendLayout(healing.from, g.spec.layout, w * w * (3 - 2 * w));
            active = true;
          } else {
            g.healing = null;
            dropSession(g);
            g.layout = g.spec.layout;
            g.relaxed = false;
          }
        }
        if (g.session) active = true;
        const diff = g.cleaveTarget - g.cleave;
        if (Math.abs(diff) > 0.06 && !reducedMotion.matches) {
          g.cleave += diff * 0.22;
          active = true;
        } else {
          g.cleave = g.cleaveTarget;
          if (!g.cleave) g.rigid = null;
        }
        const [dx, dy] = [g.nudgeTarget[0] - g.nudge[0], g.nudgeTarget[1] - g.nudge[1]];
        if (Math.hypot(dx, dy) > 0.25 && !reducedMotion.matches) {
          g.nudge = [g.nudge[0] + dx * 0.2, g.nudge[1] + dy * 0.2];
          active = true;
        } else {
          g.nudge = g.nudgeTarget;
        }
      }
      renderAll();
      if (active) startAnim();
    };
    const startAnim = () => {
      if (!animRaf && !signal?.aborted) animRaf = requestAnimationFrame(tick);
    };

    // The kernel compiles its solver as it first runs it, which would stall
    // the first cut for a few frames: solve one step of a cut while the page
    // is idle instead, unless a cut already has. Warming up only saves time,
    // so its failure leaves the kernel and the visitor's cuts alone.
    const warmKernel = () => {
      warmIdle = null;
      const g = graphs.find((other) => other.cfg.isHero) ?? graphs[0];
      if (!kernel || kernelWarmed || !g || signal?.aborted || graphs.some((other) => other.session)) return;
      kernelWarmed = true;
      let opened = null;
      try {
        opened = kernel.open({
          dot: g.spec.dot,
          solver: g.spec.solver,
          start: { nodes: g.spec.layout.nodes, edges: g.spec.layout.anchors },
          edge_attributes: Object.fromEntries((g.spec.cuts[0]?.edges ?? [])
            .map((index) => [index, { cut: "R", "spring-length": RELAX.spring }])),
        });
        kernel.request("pg_step", opened.handle, RELAX.iterations);
      } catch (error) {
        console.warn("Hero diagrams: the Linnet kernel did not warm up, the first cut may stall.", error);
      } finally {
        if (opened) try { kernel.call("pg_drop", opened.handle); } catch {}
      }
    };
    // Run `callback` once the page is idle, or after `delay` ms where pages
    // have no idle callbacks; the handle cancels it.
    const whenIdle = (callback, timeout, delay) => (window.requestIdleCallback
      ? { id: window.requestIdleCallback(callback, { timeout }), cancel: window.cancelIdleCallback }
      : { id: setTimeout(callback, delay), cancel: clearTimeout });

    const requestKernel = () => {
      if (kernelRequested || signal?.aborted) return;
      kernelRequested = true;
      loadLinnetPlaygroundScript()
        .then(() => window.LinnetPlayground?.kernel?.())
        .then((loaded) => {
          if (!loaded || signal?.aborted) return;
          kernel = loaded;
          // Cuts made while the kernel loaded cleaved rigidly: relax them now,
          // from where their cleave shows them.
          graphs.forEach((g) => {
            if (!kernel || !g.cut?.deferred || g.session || g.healing) return;
            g.cut.deferred = false;
            relax(g);
          });
          warmIdle = whenIdle(warmKernel, 2000, 300);
        })
        .catch((error) => console.warn("Hero diagrams: no Linnet kernel, cuts cleave rigidly.", error));
    };

    // The accessible name of a diagram: its process, and how it is cut.
    const graphLabel = (g) => {
      const cuts = g.spec.cuts.length;
      const state = !g.cut ? "uncut"
        : g.cycleIdx >= 0 ? `${cutTitle(g)}, canonical cut ${g.cycleIdx + 1} of ${cuts}` : cutTitle(g);
      return `${g.spec.name} (${g.spec.order}), ${state}; Enter or Space cycles its cuts`;
    };
    // Put `ordered`, the children of `parent`, in that order without moving
    // the element that has focus, which moving would lose. Every move redraws
    // a diagram, so the longest run already in order through the focused
    // element stays where it is, and only the others move.
    const arrange = (parent, ordered) => {
      const place = new Map([...parent.children].map((el, i) => [el, i]));
      const at = ordered.map((el) => place.get(el) ?? -1);
      const focused = ordered.indexOf(document.activeElement);
      // `run[i]` is the length of the longest such run ending at `i`, which
      // past the focused element must pass through it; `prev[i]` its last.
      const run = ordered.map(() => 0), prev = ordered.map(() => -1);
      let last = -1;
      ordered.forEach((_, i) => {
        if (at[i] < 0) return;
        if (focused < 0 || i <= focused) run[i] = 1;
        for (let j = i > focused && focused >= 0 ? focused : 0; j < i; j += 1) {
          if (run[j] && at[j] < at[i] && run[j] + 1 > run[i]) { run[i] = run[j] + 1; prev[i] = j; }
        }
        if (run[i] && (focused < 0 || i >= focused) && (last < 0 || run[i] > run[last])) last = i;
      });
      const stays = new Set();
      for (let i = last; i >= 0; i = prev[i]) stays.add(i);
      let next = null;
      for (let i = ordered.length - 1; i >= 0; i -= 1) {
        if (!stays.has(i)) parent.insertBefore(ordered[i], next);
        next = ordered[i];
      }
    };
    // Tab reaches one diagram of the pile, the last one focused; the arrow keys
    // move between them from left to right.
    const setRoving = (g) => {
      rovingG = g;
      graphs.forEach((other) => other.el?.setAttribute("tabindex", other === g ? "0" : "-1"));
    };
    // A diagram as a button: a click or Enter or Space cycles its cuts.
    const graphElement = (g) => {
      const el = document.createElementNS(SVG_NS, "g");
      el.setAttribute("class", "g-unit");
      el.setAttribute("data-graph", g.spec.key);
      el.setAttribute("role", "button");
      el.setAttribute("tabindex", "-1");
      el.addEventListener("keydown", (event) => {
        const idx = graphs.indexOf(g);
        if (idx < 0 || event.altKey || event.ctrlKey || event.metaKey) return;
        if (event.key === "Enter" || event.key === " ") {
          event.preventDefault();
          if (event.repeat) return;
          requestKernel();
          cycleGraphCut(idx);
          return;
        }
        const step = { ArrowRight: 1, ArrowDown: 1, ArrowLeft: -1, ArrowUp: -1 }[event.key];
        if (!step) return;
        event.preventDefault();
        const order = [...graphs].sort((a, b) => a.cfg.cx - b.cfg.cx || a.cfg.cy - b.cfg.cy);
        order[(order.indexOf(g) + step + order.length) % order.length].el.focus({ preventScroll: true });
      }, listen);
      // Pointer gestures on the stage cut on their own, so a pointer's click
      // that ends one does nothing here. Clicks from assistive technology or a
      // script carry no pointer and cycle even right after a gesture.
      el.addEventListener("click", (event) => {
        const idx = graphs.indexOf(g);
        const fromPointer = event.detail > 0 || Boolean(event.pointerType);
        if (idx < 0 || (fromPointer && performance.now() - lastPointer < POINTER_CLICK_MS)) return;
        event.preventDefault();
        requestKernel();
        cycleGraphCut(idx);
      }, listen);
      el.addEventListener("focus", () => {
        focusedG = g;
        setRoving(g);
        if (g.cut) announceCut(g);
        else setReadout("", `${g.spec.name} (${g.spec.order})`);
        renderAll();
      }, listen);
      el.addEventListener("blur", () => {
        if (focusedG !== g) return;
        focusedG = null;
        if (el.isConnected) renderAll();
      }, listen);
      return el;
    };
    // Give the pile its layers and each diagram its element, keeping the
    // diagram that Tab reaches by its slot. Whether a diagram had focus.
    const mountPile = () => {
      const slot = (focusedG ?? rovingG)?.cfg.slot;
      const hadFocus = Boolean(focusedG);
      focusedG = null;
      [stageDefs, pileLayer, scrimLayer, bladeLayer, bladeLine] = ["defs", "g", "g", "g", "line"].map((tag) => document.createElementNS(SVG_NS, tag));
      scrimLayer.setAttribute("class", "scrim-layer");
      bladeLayer.setAttribute("class", "blade-layer");
      bladeLine.setAttribute("class", "cut-line live");
      graphs.forEach((g) => { g.el = graphElement(g); });
      scrimShown = "";
      pileOrder = "";
      svg.replaceChildren(stageDefs, pileLayer, scrimLayer, bladeLayer);
      setRoving(graphs.find((g) => g.cfg.slot === slot) ?? graphs.find((g) => g.cfg.isHero) ?? graphs[0] ?? null);
      return hadFocus;
    };

    // The pile fades under the copy's lines behind a scrim of the page's own
    // colour, blurred at its edges: the scrim stays still, so only the parts
    // of the pile under the copy repaint it, where a mask on the whole pile
    // would blur again for every part that repaints. Its blur sits in the
    // stage's own <defs>, outside the promoted scrim layer.
    const SCRIM_BLUR = `<filter id="hero-copy-blur" x="-15%" y="-15%" width="130%" height="130%" color-interpolation-filters="sRGB"><feGaussianBlur stdDeviation="9"/></filter>`;
    const copyScrim = () => {
      const rects = lastLineRects.map((r) => {
        const px = r.kind === "h1" ? 12 : 10;
        const py = r.kind === "h1" ? 6 : 5;
        return `<rect x="${f1(r.x0 - px)}" y="${f1(r.y0 - py)}" width="${f1(r.x1 - r.x0 + px * 2)}" height="${f1(r.y1 - r.y0 + py * 2)}" rx="6"/>`;
      }).join("");
      return `<g class="copy-scrim" filter="url(#hero-copy-blur)">${rects}</g>`;
    };

    const renderAll = () => {
      if (!pileLayer) return;
      const livePreview = new Map();
      if (blade && Math.hypot(blade.x2 - blade.x1, blade.y2 - blade.y1) > 6) {
        graphs.forEach((g, idx) => {
          const hits = hitEdges(g, blade.x1, blade.y1, blade.x2, blade.y2);
          if (hits.size) livePreview.set(idx, hits);
        });
      }
      const raised = (idx) => idx === hoveredIdx || graphs[idx] === focusedG || livePreview.has(idx);
      const drawOrder = graphs.map((_, i) => i).sort((a, b) => {
        const rank = (i) => (raised(i) ? 3 : (graphs[i].cut ? 2 : 1));
        return rank(a) - rank(b) || a - b;
      });
      const anyHovered = hoveredIdx !== -1 && !blade;
      const isDesktop = !mobileQuery.matches;
      const scrimKey = isDesktop ? copyKey(lastLineRects) : "";
      if (scrimKey !== scrimShown) {
        if (scrimKey && !stageDefs.firstChild) stageDefs.innerHTML = SCRIM_BLUR;
        scrimLayer.innerHTML = scrimKey ? copyScrim() : "";
        scrimShown = scrimKey;
      }

      let moving = false;
      drawOrder.forEach((idx) => {
        const g = graphs[idx];
        const preview = livePreview.get(idx);
        const isTop = raised(idx) || Boolean(g.cut);
        let op = isTop ? 1 : g.op;
        if (isDesktop && !isTop && g.cfg.cx < viewW * 0.40) op *= 0.84;
        if (anyHovered && !isTop) op *= 0.62;
        const sc = g.cfg.effScale / 58;
        // A cut diagram moves into view, at once when first drawn or without
        // motion, else a little every frame. Its cut never leaves the stage on
        // the way: along an axis where this frame would take it out, the
        // diagram moves in at once, and only easing back out is gradual.
        let drawn = drawing(g);
        g.nudgeTarget = nudgeFor(g, drawn.cut);
        const instant = reducedMotion.matches || !g.shown;
        const outside = offStage(drawn.cut);
        const nudge = g.nudge.map((value, axis) => (instant || outside[axis] ? g.nudgeTarget[axis] : value));
        if (nudge.some((value, axis) => value !== g.nudge[axis])) {
          g.nudge = nudge;
          drawn = drawing(g);
        }
        if (Math.hypot(g.nudgeTarget[0] - g.nudge[0], g.nudgeTarget[1] - g.nudge[1]) > 0.25) moving = true;
        g.shown = true;
        const opacity = op.toFixed(2);
        if (g.opacity !== opacity) {
          g.el.style.opacity = opacity;
          g.opacity = opacity;
        }
        const label = graphLabel(g);
        if (g.el.getAttribute("aria-label") !== label) g.el.setAttribute("aria-label", label);

        // A hovered diagram at rest hints at its first canonical cut with
        // Linnest's own curve for it.
        const hint = g.spec.cuts[0]?.marks;
        const hinted = idx === hoveredIdx && !g.cut && !blade && hint && g.layout === g.spec.layout && !cleaveShifts(g);
        // The markup changes only with the drawing and how it shows; most
        // diagrams keep theirs from frame to frame.
        const look = `${hinted ? 1 : 0}${isTop ? 1 : 0}:${preview ? [...preview].join(",") : ""}:${viewW}x${viewH}`;
        if (g.markup === drawn && g.look === look) return;
        g.markup = drawn;
        g.look = look;
        const { geom, edges, cut, box } = drawn;
        const [gx, gy] = centerOf(g);

        let html = "";
        if (hinted) html += `<path class="cut-line ghost" d="${pathD(mapSegments(hint.curve, pageMap(g)))}"/>`;

        const width = (edge) => (edge.particle === "fermion" ? WP.massive : WP.massless) * (0.80 + 0.20 * sc);
        if (isTop) {
          g.spec.edges.forEach((edge, index) => {
            edges[index].ds.forEach((d) => {
              html += `<path class="e-halo" stroke-width="${f1(width(edge) + 4.4)}" d="${d}"/>`;
            });
          });
        }
        preview?.forEach((index) => {
          html += `<path class="e-glow" stroke-width="${f1(width(g.spec.edges[index]) + 5.2)}" d="${lineD(geom.edges[index])}"/>`;
        });
        g.spec.edges.forEach((edge, index) => {
          const { ds, split, arrow } = edges[index];
          const cls = `e-path${edge.particle === "fermion" ? " is-fermion" : ""}${edge.particle === "higgs" ? " dashed" : ""}${split ? " is-split" : ""}`;
          ds.forEach((d) => {
            html += `<path class="${cls}" data-edge="${index}" stroke-width="${width(edge).toFixed(2)}" d="${d}"/>`;
          });
          if (arrow) html += `<path class="e-arrow" d="${arrow}"/>`;
        });

        const r = WP.nodeR * (0.78 + 0.22 * sc);
        const nsw = WP.nodeStroke * (0.80 + 0.20 * sc);
        geom.nodes.forEach(([x, y]) => {
          html += `<circle class="v-dot" cx="${f1(x)}" cy="${f1(y)}" r="${f1(r)}" stroke-width="${nsw.toFixed(2)}"/>`;
        });
        if (g.cfg.layer >= 2) {
          g.spec.edges.forEach((edge, index) => {
            if (edge.internal || !edge.label) return;
            const points = geom.edges[index];
            const vertex = geom.nodes[edge.vertex];
            const ends = [points[0], points[points.length - 1]];
            const tip = ends.reduce((a, b) => (Math.hypot(b[0] - vertex[0], b[1] - vertex[1]) > Math.hypot(a[0] - vertex[0], a[1] - vertex[1]) ? b : a));
            const dx = tip[0] - gx, dy = tip[1] - gy;
            const d = Math.hypot(dx, dy) || 1;
            const lx = tip[0] + (dx / d) * 8.5, ly = tip[1] + (dy / d) * 8.5 + 3;
            if (lx > 8 && lx < viewW - 8 && ly > 12 && ly < viewH - 12) {
              html += `<text class="ext-lbl" text-anchor="middle" x="${f1(lx)}" y="${f1(ly)}">${edge.label}</text>`;
            }
          });
        }

        if (cut && !preview) {
          html += `<path class="cut-line" d="${cut.curve}"/>`;
          if (cut.flag) html += `<path class="cut-flag" d="${cut.flag}"/>`;
          const txt = cutTitle(g);
          const pw = txt.length * 5.7 + 12;
          const px = Math.max(6, Math.min(viewW - 6 - pw, cut.start[0] - pw * 0.5));
          const py = Math.max(12, Math.min(viewH - 34, cut.start[1] + 13));
          html += `<rect class="cut-pill-bg" x="${f1(px)}" y="${f1(py - 10.5)}" width="${f1(pw)}" height="15" rx="2"/>`;
          html += `<text class="cut-pill-txt" x="${f1(px + 6)}" y="${f1(py)}">${txt}</text>`;
        }
        // The keyboard focus ring, around the part of the diagram on the stage.
        const [x0, y0] = [Math.max(2, box[0] - 7), Math.max(2, box[1] - 7)];
        const [x1, y1] = [Math.min(viewW - 2, box[2] + 7), Math.min(viewH - 2, box[3] + 7)];
        if (x1 > x0 && y1 > y0) {
          html += `<rect class="g-focus" x="${f1(x0)}" y="${f1(y0)}" width="${f1(x1 - x0)}" height="${f1(y1 - y0)}" rx="8"/>`;
        }
        g.el.innerHTML = html;
      });
      const order = drawOrder.join(",");
      if (order !== pileOrder) {
        arrange(pileLayer, drawOrder.map((idx) => graphs[idx].el));
        pileOrder = order;
      }
      if (blade) {
        const ends = { x1: blade.x1, y1: blade.y1, x2: blade.x2, y2: blade.y2 };
        for (const [name, value] of Object.entries(ends)) {
          if (bladeLine.getAttribute(name) !== f1(value)) bladeLine.setAttribute(name, f1(value));
        }
        if (bladeLine.parentNode !== bladeLayer) bladeLayer.append(bladeLine);
      } else {
        bladeLine.remove();
      }
      if (moving) startAnim();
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
    const announceCut = (g) => setReadout(cutTitle(g), ` · ${g.spec.name} (${g.spec.order})`);

    // What the pile's placement depends on besides the seed: the stage's size
    // in coarse steps, and on desktop the copy's line boxes it keeps clear of.
    const sizeKey = () => {
      const rect = heroSliceStage.getBoundingClientRect();
      return `${mobileQuery.matches}-${Math.round((rect.width || 0) / 24)}-${Math.round((rect.height || 0) / 24)}`;
    };
    const copyKey = (rects) => rects.map((r) => [r.x0, r.y0, r.x1, r.y1].map(Math.round).join(",")).join(";");
    let lastCopyKey = "";

    // A diagram keeps what the visitor did to it when the pile is placed anew:
    // its cut, its geometry in layout units, and a running solve or heal. A
    // rigid cleave is recomputed, since its direction is in page units.
    const carryState = (g, old) => {
      const rest = restOf(old);
      Object.assign(g, {
        layout: rest.layout, relaxed: rest.relaxed, cut: old.cut, cycleIdx: old.cycleIdx,
        session: old.session, healing: old.healing, version: old.version + 1,
      });
      old.session = null;
      if (old.rigid && g.cut && old.cleaveTarget > 0) {
        cleaveRigidly(g, false);
        g.cleave = old.cleave;
      }
    };

    // Diagrams that a narrower stage leaves out, by slot, as the visitor left
    // them, until a wider stage shows them again. A new seed forgets them.
    const slotStates = new Map();
    // The uncut diagram, at the geometry it was first drawn with.
    const forgetCut = (g) => Object.assign(g, {
      cut: null, cycleIdx: -1, rigid: null, cleave: 0, cleaveTarget: 0, healing: null,
      layout: g.spec.layout, relaxed: false, resume: false, version: g.version + 1,
    });
    // Set aside a diagram that leaves the stage: its solve ends, and so does a
    // heal, but its cut and geometry stay. A cut that was still relaxing
    // resumes when the diagram returns.
    const setAside = (g) => {
      g.resume = Boolean(g.session && g.cut);
      dropSession(g);
      if (!g.cut || g.healing) forgetCut(g);
      return g;
    };

    // Place the pile for the stage as it is now. A new seed (`preserve` false)
    // starts over from the precut diagrams; a resize or a late font keeps every
    // diagram's cuts, heals and running solves, also of diagrams that only a
    // wider stage shows.
    const rebuild = (preserve = false) => {
      if (!specs) return;
      const isMobile = mobileQuery.matches;
      const rect = heroSliceStage.getBoundingClientRect();
      const W = Math.max(300, Math.round(rect.width || (isMobile ? 390 : 1040)));
      const H = Math.max(220, Math.round(rect.height || (isMobile ? 272 : 460)));
      lastSizeKey = sizeKey();
      viewW = W; viewH = H;
      svg.setAttribute("viewBox", `0 0 ${W} ${H}`);

      const previous = new Map(graphs.map((g) => [g.cfg.slot, g]));
      if (!preserve) slotStates.clear();
      const resumed = [];
      graphs = generateLayout(scatterSeed, W, H, isMobile).map((cfg, id) => {
        const spec = specs.get(cfg.key);
        const rad = (cfg.rot * Math.PI) / 180;
        const g = {
          id, cfg, spec, op: cfg.op, ca: Math.cos(rad), sa: Math.sin(rad),
          layout: spec.layout, cut: null, cycleIdx: -1, rigid: null, cleave: 0, cleaveTarget: 0,
          session: null, healing: null, relaxed: false, version: 0, drawn: null,
          nudge: [0, 0], nudgeTarget: [0, 0], shown: false, el: null,
          // What its element shows: the drawing, how, and how opaque.
          markup: null, look: "", opacity: "",
        };
        const old = preserve ? previous.get(cfg.slot) ?? slotStates.get(cfg.slot) : null;
        slotStates.delete(cfg.slot);
        if (old?.spec === spec) {
          carryState(g, old);
          if (old.resume || (g.cut?.deferred && kernel)) resumed.push(g);
        } else if (typeof cfg.precut === "number" && spec.cuts[cfg.precut]) openCut(g, cfg.precut);
        return g;
      });
      const shown = new Set(graphs.map((g) => g.cfg.slot));
      previous.forEach((old, slot) => {
        if (preserve && !shown.has(slot)) slotStates.set(slot, setAside(old));
        else dropSession(old);
      });
      // A returning cut relaxes on with the kernel, from where it was left.
      resumed.forEach((g) => {
        if (relax(g)) g.cut.deferred = false;
      });
      lastCopyKey = copyKey(lastLineRects);
      forgetStagePlace();
      const hadFocus = mountPile();
      hoveredIdx = -1;
      renderAll();
      if (hadFocus) rovingG?.el.focus({ preventScroll: true });
      if (graphs.some((g) => g.session || g.healing)) startAnim();
      if (preserve) return;
      const cutG = graphs.find((g) => g.cut);
      if (cutG) announceCut(cutG);
    };

    // A pointer's stage coordinates. Reading the stage's place on the page
    // can force a layout, so it is read again only once it may have moved.
    const svgPt = ({ clientX, clientY }) => {
      screenToStage ??= svg.getScreenCTM()?.inverse() ?? null;
      const m = screenToStage;
      return m
        ? { x: m.a * clientX + m.c * clientY + m.e, y: m.b * clientX + m.d * clientY + m.f }
        : { x: viewW * 0.5, y: viewH * 0.5 };
    };
    const forgetStagePlace = () => { screenToStage = null; };

    const findNearestGraph = (p) => {
      let best = -1, bestScore = Infinity;
      for (let idx = graphs.length - 1; idx >= 0; idx -= 1) {
        const g = graphs[idx];
        const [cx, cy] = centerOf(g);
        const d = Math.hypot(p.x - cx, p.y - cy);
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
        heal(g);
        setReadout("", `${g.spec.name} healed`);
      } else {
        canonicalCut(g, next);
        announceCut(g);
      }
      renderAll();
    };

    const setSliceMode = (next, announce = false) => {
      sliceMode = Boolean(next);
      if (sliceMode) heroSliceStage.dataset.sliceMode = "on";
      else delete heroSliceStage.dataset.sliceMode;
      modeBtn?.setAttribute("aria-pressed", String(sliceMode));
      if (!sliceMode && blade) {
        dropMove();
        blade = null;
        renderAll();
      }
      if (announce) {
        if (sliceMode) setReadout("slice mode", " · drag to cut");
        else setReadout("", "tap any diagram to cut");
      }
    };

    // Apply a pointer move: the blade follows it, or the hover moves with it.
    // Whether the stage needs drawing again.
    const applyMove = (move) => {
      const p = svgPt(move);
      if (blade) {
        if (blade.pointerId !== move.pointerId) return false;
        blade.x2 = p.x; blade.y2 = p.y;
        if (Math.hypot(blade.x2 - blade.x1, blade.y2 - blade.y1) > 10) blade.moved = true;
        return true;
      }
      const hit = findNearestGraph(p);
      if (hit === hoveredIdx) return false;
      hoveredIdx = hit;
      if (hit >= 0) {
        const g = graphs[hit];
        if (g.cut) announceCut(g);
        else setReadout("", `${g.spec.name} (${g.spec.order})`);
      }
      return true;
    };
    const dropMove = () => {
      if (moveRaf) cancelAnimationFrame(moveRaf);
      moveRaf = null;
      pendingMove = null;
    };
    // Apply the pending move, or a later one, now. Whether the stage needs
    // drawing again.
    const flushMove = (move = pendingMove) => {
      dropMove();
      return Boolean(move) && applyMove(move);
    };
    // Once a frame, before the stage draws, its place is read again: a shift
    // of the page around it, such as a late font above it, moves it unseen.
    const flushFrameMove = () => {
      forgetStagePlace();
      return flushMove();
    };
    // Pointers can move many times a frame; only the latest move applies.
    const queueMove = ({ pointerId, clientX, clientY }) => {
      pendingMove = { pointerId, clientX, clientY };
      if (moveRaf || signal?.aborted) return;
      moveRaf = requestAnimationFrame(() => {
        moveRaf = null;
        if (flushFrameMove()) renderAll();
      });
    };
    document.addEventListener("scroll", forgetStagePlace, { capture: true, passive: true, signal });

    svg.addEventListener("pointerenter", () => {
      forgetStagePlace();
      requestKernel();
    }, listen);
    svg.addEventListener("pointerdown", (event) => {
      lastPointer = performance.now();
      forgetStagePlace();
      requestKernel();
      // One blade at a time: a second finger neither starts nor ends it.
      if (blade && blade.pointerId !== event.pointerId) return;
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
      // A move not yet applied first takes the hover to the diagram under the
      // pointer, where the blade leaves it once it goes up.
      if (event.pointerType === "touch") dropMove();
      else flushMove(event);
      const p = svgPt(event);
      blade = { pointerId: event.pointerId, x1: p.x, y1: p.y, x2: p.x, y2: p.y, moved: false };
      renderAll();
    }, listen);
    svg.addEventListener("pointermove", (event) => {
      if (event.pointerType === "touch" && !sliceMode) {
        if (touchTap && touchTap.id === event.pointerId) {
          if (Math.hypot(event.clientX - touchTap.clientX, event.clientY - touchTap.clientY) > 10) {
            touchTap.moved = true;
          }
        }
        return;
      }
      if (blade ? blade.pointerId !== event.pointerId : event.pointerType === "touch") return;
      // Only the latest move of a frame applies, so a drag that goes out and
      // back within one frame counts as a drag here, not as a click.
      if (blade && !blade.moved) {
        const p = svgPt(event);
        if (Math.hypot(p.x - blade.x1, p.y - blade.y1) > 10) blade.moved = true;
      }
      queueMove(event);
    }, listen);
    svg.addEventListener("pointerleave", () => {
      if (blade) return;
      dropMove();
      if (hoveredIdx !== -1) { hoveredIdx = -1; renderAll(); }
    }, listen);
    const finishBlade = () => {
      if (!blade) return;
      const b = blade;
      blade = null;
      if (!b.moved) {
        const idx = findNearestGraph({ x: b.x1, y: b.y1 });
        if (idx >= 0) {
          cycleGraphCut(idx);
          return;
        }
      } else {
        let sliced = 0, propagators = 0, lastG = null;
        graphs.forEach((g) => {
          const hits = hitEdges(g, b.x1, b.y1, b.x2, b.y2);
          if (!hits.size) return;
          g.cycleIdx = -1;
          setCut(g, hits);
          sliced += 1; propagators += hits.size; lastG = g;
        });
        if (sliced === 1 && lastG) announceCut(lastG);
        else if (sliced > 1) setReadout(`${sliced} diagrams sliced`, ` · ${propagators} on-shell propagators`);
      }
      renderAll();
    };
    svg.addEventListener("pointerup", (event) => {
      lastPointer = performance.now();
      if (event.pointerType === "touch" && !sliceMode) {
        const tap = touchTap;
        touchTap = null;
        if (tap && tap.id === event.pointerId && !tap.moved) {
          const idx = findNearestGraph(svgPt(event));
          if (idx >= 0) cycleGraphCut(idx);
        }
        return;
      }
      if (blade?.pointerId !== event.pointerId) return;
      // A flick can go down, move and up within one frame: the blade ends
      // where the pointer went up, on the stage as it is placed now.
      forgetStagePlace();
      flushMove(event);
      finishBlade();
    }, listen);
    // A cancelled gesture (a scroll, a palm, the browser taking over) cuts nothing.
    svg.addEventListener("pointercancel", (event) => {
      lastPointer = performance.now();
      if (touchTap && touchTap.id === event.pointerId) {
        touchTap = null;
        return;
      }
      if (blade?.pointerId !== event.pointerId) return;
      dropMove();
      blade = null;
      try { svg.releasePointerCapture(event.pointerId); } catch {}
      renderAll();
    }, listen);

    [modeBtn, scatterBtn, healBtn].forEach((btn) => btn?.removeAttribute("tabindex"));
    modeBtn?.addEventListener("click", () => setSliceMode(!sliceMode, true), listen);
    document.addEventListener("keydown", (event) => {
      if (event.key === "Escape" && sliceMode) setSliceMode(false, true);
    }, listen);
    scatterBtn?.addEventListener("click", () => {
      scatterSeed = (scatterSeed * 1664525 + 1013904223) >>> 0;
      rebuild();
    }, listen);
    healBtn?.addEventListener("click", () => {
      requestKernel();
      graphs.forEach(heal);
      // Diagrams set aside by a narrower stage come back healed too.
      slotStates.forEach(forgetCut);
      const canFreehand = sliceMode || (!coarseQuery.matches && !("touchSeen" in heroSliceStage.dataset));
      setReadout("", canFreehand ? "drag across any diagram to cut" : "tap any diagram to cut");
      renderAll();
    }, listen);

    const maybeRebuild = () => {
      forgetStagePlace();
      if (sizeKey() !== lastSizeKey) rebuild(true);
    };
    const resizeObserver = typeof ResizeObserver === "function" ? new ResizeObserver(maybeRebuild) : null;
    resizeObserver?.observe(heroSliceStage);
    window.addEventListener("resize", maybeRebuild, listen);
    // The kernel loads while the page is idle, or at the first pointer.
    const idle = whenIdle(requestKernel, 4000, 1500);
    signal?.addEventListener("abort", () => {
      idle.cancel.call(window, idle.id);
      warmIdle?.cancel.call(window, warmIdle.id);
      warmIdle = null;
      resizeObserver?.disconnect();
      if (animRaf) cancelAnimationFrame(animRaf);
      animRaf = null;
      dropMove();
      graphs.forEach(dropSession);
      slotStates.clear();
      delete heroSliceStage.dataset.heroSliceReady;
    }, { once: true });

    const inline = heroSliceStage.querySelector("[data-hero-graphs]");
    try {
      if (inline) adoptBundle(JSON.parse(inline.textContent));
    } catch (error) {
      console.warn("Hero diagrams: the inlined layouts do not parse.", error);
    }
    if (specs) {
      rebuild();
    } else {
      fetch(new URL("assets/hero-graphs.json", getDocsRoot()), { signal })
        .then((response) => response.json())
        .then((bundle) => {
          adoptBundle(bundle);
          rebuild();
        })
        .catch(() => {});
    }
    // A late font can move the copy the pile keeps clear of; place it again
    // only then, and keep what the visitor cut or healed.
    document.fonts?.ready?.then(() => {
      forgetStagePlace();
      if (signal?.aborted || !graphs.length) return;
      if (sizeKey() !== lastSizeKey || copyKey(measureCopyExclusions(mobileQuery.matches)) !== lastCopyKey) rebuild(true);
    });
  };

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
  // The Linnet playground fetches its sheet, then its script, on the first page
  // that hosts one. Every visit mounts a fresh playground on the script's cached
  // WebAssembly kernel, and the page signal closes it when a soft navigation leaves.
  // The homepage hero loads only the script, for the same kernel.
  let linnetPlaygroundCss;
  let linnetPlaygroundJs;
  const loadPageAsset = (element) => new Promise((resolve, reject) => {
    element.onload = resolve;
    element.onerror = () => {
      element.remove();
      reject(new Error(`${element.src || element.href} did not load`));
    };
    document.head.append(element);
  });
  const loadLinnetPlaygroundScript = () => {
    linnetPlaygroundJs ||= window.LinnetPlayground ? Promise.resolve() : (() => {
      const script = document.createElement("script");
      script.src = new URL("assets/linnet-playground.js", getDocsRoot()).href;
      return loadPageAsset(script).catch((error) => {
        linnetPlaygroundJs = undefined;
        throw error;
      });
    })();
    return linnetPlaygroundJs;
  };
  const initLinnetPlayground = (signal) => {
    const hosts = [...document.querySelectorAll("[data-linnet-playground]")];
    if (!hosts.length) return;
    const cssHref = new URL("assets/linnet-playground.css", getDocsRoot()).href;
    linnetPlaygroundCss ||= (() => {
      if (document.head.querySelector(`link[rel="stylesheet"][href="${CSS.escape(cssHref)}"]`)) {
        return Promise.resolve();
      }
      const stylesheet = document.createElement("link");
      stylesheet.rel = "stylesheet";
      stylesheet.href = cssHref;
      return loadPageAsset(stylesheet).catch((error) => {
        linnetPlaygroundCss = undefined;
        throw error;
      });
    })();
    linnetPlaygroundCss.then(loadLinnetPlaygroundScript).then(() => {
      if (signal?.aborted) return;
      hosts.forEach((host) => window.LinnetPlayground?.mount(host, { signal }));
    }, (error) => {
      console.error("Linnet playground:", error);
    });
  };

  let currentRenderedUrl = `${location.pathname}${location.search}`;
  const initPageContent = (signal) => {
    initScrollspy(signal);
    initNotebooks(signal);
    initLinnetPlayground(signal);
    initHeroSlice(signal);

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
