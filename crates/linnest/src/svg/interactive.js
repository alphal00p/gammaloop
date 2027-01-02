(() => {
  /* Scope state to the SVG: identical graph IDs can occur in several outputs.
     Use block comments because notebook iframe wrappers may flatten newlines. */
  for (const svg of document.querySelectorAll('svg[data-linnet-interactive]')) {
    if (svg.linnetSelection !== undefined) continue;
    /* Composite channels own fixed viewports; only their parent controls size. */
    const embedded = !!svg.parentElement?.closest('svg');
    const targets = [...svg.querySelectorAll('[data-linnet-kind]')];
    let _detailTable = null;
    const readDetail = el => {
      const raw = el?.dataset?.linnetDetail;
      if (raw) { try { return JSON.parse(raw) || {}; } catch (_) { return {}; } }
      const ref = el?.dataset?.linnetDetailRef;
      if (ref !== undefined) {
        if (_detailTable === null) {
          const tbl = svg.querySelector('script[data-linnet-details]');
          try { _detailTable = tbl ? JSON.parse(tbl.textContent) : []; } catch (_) { _detailTable = []; }
        }
        return _detailTable[Number(ref)] || {};
      }
      return {};
    };
    const selected = { node: new Set(), edge: new Set(), halfedge: new Set() };
    const edgeHighlights = new Map();
    const selection = () => ({
      nodes: [...selected.node].sort((a, b) => a - b),
      edges: [...selected.edge].sort((a, b) => a - b),
      half_edges: [...selected.halfedge].sort((a, b) => a - b),
    });
    Object.defineProperty(svg, 'linnetSelection', { get: selection });
    const bounds = svg.viewBox.baseVal;
    const box = { x: bounds.x, y: bounds.y, width: bounds.width, height: bounds.height };
    const measureNaturalScale = () => {
      /* SVG lengths resolve pt/mm to CSS pixels. The viewer sizes the drawing
         by its style, so the width attribute stays the authored width. */
      const authoredScale = embedded ? 1 : svg.width.baseVal.value / box.width;
      /* Enlarge small standalone diagrams to a readable notebook baseline.
         This is 100% for zoom/reset; fixed and embedded views keep their own
         authored scale. Bound enlargement independently of the column width. */
      const previewScale = embedded || Number(svg.dataset.linnetViewportHeight) > 0 ? 1
        : Math.max(1, Math.min(2.25, 450 / (box.width * authoredScale), 300 / (box.height * authoredScale)));
      return authoredScale * previewScale;
    };
    let naturalScale = measureNaturalScale();
    let scale = 1;
    let fitted = true;
    let pinned = false;
    let hoverDismissed = false;
    let dragging = false;
    let suppressClick = false;
    let inspected;
    let resize;
    let resizeFrame = () => {};
    let closePopup = () => {};
    let syncPopupTheme = () => {};
    const lifecycle = new AbortController();
    const frames = [];

    /* Notebook components can put their iframe inside a shadow root or slot.
       Follow that rendered ancestry to reach the actual theme/scroll owner. */
    const parent = element => {
      const container = element.assignedSlot || element.parentElement || element.getRootNode().host;
      if (container) return container;
      try { return element.ownerDocument.defaultView.frameElement; }
      catch (_) { return null; }
    };
    const theme = () => {
      /* Marimo executes scripted HTML in an iframe. Read its notebook theme
         when accessible; standalone SVGs retain the system color preference. */
      let element = parent(svg);
      while (element) {
        const explicit = element.getAttribute('data-theme');
        const jupyter = element.getAttribute('data-jp-theme-light');
        if (explicit === 'dark' || explicit === 'light') return explicit;
        if (jupyter !== null) return jupyter === 'true' ? 'light' : 'dark';
        if (element.classList.contains('dark')) return 'dark';
        if (element.classList.contains('light')) return 'light';
        element = parent(element);
      }
      return null;
    };
    let selBarEl = null;
    let selCountEl = null;
    let selChipsEl = null;
    let cutSegEl = null;
    let cutSegBtns = [];
    let selFocusBtn = null;
    let selCutBtn = null;
    let focusDim = false;
    let multiSelect = false;
    let selMultiBtn = null;
    let activeCut = null;
    let cutShadeLayers = [];
    let barGraphIdx = null;
    let closeSelectionBar = () => {};
    const syncHost = () => {
      if (!svg.isConnected || frames.some(frame => !frame.isConnected)
          || frames[0] && frames[0].contentDocument !== document) {
        closePopup();
        closeSelectionBar();
        lifecycle.abort();
        observer.disconnect();
        if (resize) resize.disconnect();
        return;
      }
      for (let ancestor = parent(svg); ancestor; ancestor = parent(ancestor)) {
        /* Reserve notebook scrollbars in both inline and iframe displays.
           Opening the inspector must not move the hovered target sideways:
           otherwise pointerout closes it and pointerover immediately reopens it.
           Hosts may enable scrolling after mounting, or replace inline styles. */
        const style = ancestor.ownerDocument.defaultView.getComputedStyle(ancestor);
        if (['auto', 'scroll'].includes(style.overflowY) && style.scrollbarGutter === 'auto') {
          ancestor.style.scrollbarGutter = 'stable';
        }
      }
      const value = theme();
      if (value) svg.setAttribute('data-theme', value);
      else svg.removeAttribute('data-theme');
      syncPopupTheme();
      try {
        const frame = window.frameElement;
        if (frame && frame.parentElement && document.body) {
          const style = frame.ownerDocument.defaultView.getComputedStyle(frame.parentElement);
          if (document.body.style.color !== style.color) document.body.style.color = style.color;
          if (document.body.style.fontFamily !== style.fontFamily) document.body.style.fontFamily = style.fontFamily;
          /* Browsers paint an opaque canvas when an iframe's declared scheme
             differs from its document, even when both backgrounds are transparent. */
          const scheme = frame.ownerDocument.defaultView.getComputedStyle(frame).colorScheme;
          if (document.documentElement.style.colorScheme !== scheme) document.documentElement.style.colorScheme = scheme;
        }
      } catch (_) { /* Cross-origin embeddings retain their own text styling. */ }
    };
    const observer = new MutationObserver(syncHost);
    syncHost();
    let ancestor = parent(svg);
    while (ancestor) {
      if (ancestor.localName === 'iframe') frames.push(ancestor);
      observer.observe(ancestor, { attributes: true, childList: true, attributeFilter: ['class', 'style', 'data-theme', 'data-jp-theme-light'] });
      ancestor = parent(ancestor);
    }
    try {
      const frame = window.frameElement;
      if (frame && document.body && !svg.closest('[data-linnet-frame-owner]')) {
        /* A graph-only notebook frame needs no second browser body inset.
           Leave authored page margins and surrounding notebook padding alone. */
        const roots = [...document.body.children].filter(element => !['style', 'script', 'link'].includes(element.localName));
        if (roots.length === 1 && (roots[0] === svg || roots[0].localName === 'figure' && roots[0].contains(svg))
          && getComputedStyle(document.body).margin === '8px') document.body.style.margin = '0';
        /* Measure content rather than the viewport: Marimo's own iframe
           observer grows outputs but deliberately does not shrink them. */
        document.documentElement.style.overflow = 'hidden';
        frame.style.display = 'block';
        resizeFrame = () => {
          if (!svg.isConnected) { resize.disconnect(); return; }
          const style = getComputedStyle(document.body);
          const contents = document.createRange();
          contents.selectNodeContents(document.body);
          const bottom = contents.getBoundingClientRect().bottom + window.scrollY;
          const height = Math.ceil(bottom + parseFloat(style.paddingBottom) + parseFloat(style.marginBottom));
          frame.style.height = height + 'px';
        };
        resize = new ResizeObserver(resizeFrame);
        resize.observe(document.body);
        resize.observe(svg);
      }
    } catch (_) { /* The embedding controls sizing across origins. */ }

    const html = (tag, text) => {
      const element = document.createElementNS('http://www.w3.org/1999/xhtml', tag);
      if (text !== undefined) element.textContent = text;
      return element;
    };
    const svgElement = tag => document.createElementNS('http://www.w3.org/2000/svg', tag);
    /* Keep the drawing in its own camera. Inspector and controls use CSS-pixel
       coordinates, so zooming never scales their text or changes the notebook height. */
    const viewport = svgElement('svg');
    viewport.classList.add('linnet-viewport');
    viewport.setAttribute('tabindex', '0');
    viewport.setAttribute('role', 'group');
    viewport.setAttribute('aria-label', 'Graph. Drag to pan; plus or minus to zoom; zero to fit.');
    for (const child of [...svg.children]) {
      if (!['style', 'script', 'defs', 'title', 'desc'].includes(child.localName)) viewport.append(child);
    }
    const panSurface = svgElement('rect');
    panSurface.classList.add('linnet-pan-surface');
    svg.append(panSurface, viewport);
    const camera = { ...box };
    const toolbar = svgElement('foreignObject');
    const controls = html('div');
    controls.className = 'linnet-toolbar';
    controls.setAttribute('role', 'group');
    controls.setAttribute('aria-label', 'Graph navigation');
    const zoomLabel = html('output');
    zoomLabel.setAttribute('aria-label', 'Graph zoom');
    const fitScale = () => Math.min(1,
      viewport.width.baseVal.value / (box.width * naturalScale),
      viewport.height.baseVal.value / (box.height * naturalScale));
    const paintCamera = () => {
      viewport.setAttribute('viewBox', `${camera.x} ${camera.y} ${camera.width} ${camera.height}`);
      const percent = Math.round(100 * scale);
      zoomLabel.textContent = `${percent}%`;
      /* Brighten the idle corner overlay only when zoom departs from the
         current fitted scale; panning at fitted scale keeps it muted. */
      const fit = fitScale();
      controls.toggleAttribute('data-zoomed', !fitted && fit > 0 && Math.abs(scale - fit) > 1e-3);
      schedulePopupPosition();
    };
    const zoom = (factor, anchor = { x: camera.x + camera.width / 2, y: camera.y + camera.height / 2 }) => {
      const next = Math.max(Math.min(.25, fitScale()), Math.min(20, scale * factor));
      const ratio = scale / next;
      scale = next;
      fitted = false;
      camera.x = anchor.x + (camera.x - anchor.x) * ratio;
      camera.y = anchor.y + (camera.y - anchor.y) * ratio;
      camera.width *= ratio;
      camera.height *= ratio;
      paintCamera();
    };
    const reset = () => { fitted = true; layout(); };
    controls.append(zoomLabel);
    const help = html('span');
    help.className = 'linnet-navigation-help';
    help.tabIndex = 0;
    help.setAttribute('role', 'img');
    const shortcuts = 'Drag to pan · Ctrl/⌘ + scroll or +/− to zoom · 0 to fit · 100% = default size';
    help.setAttribute('aria-label', shortcuts);
    controls.append(help);
    toolbar.append(controls);
    /* Use the accessible notebook document's top layer. Neither SVG bounds
       nor a notebook scroll pane should clip details or change graph geometry.
       Opaque sandbox frames keep their popup in their own document. */
    const popupDocument = frames.at(-1)?.ownerDocument || document;
    const panel = html('div');
    panel.className = 'linnet-inspector-popup';
    panel.setAttribute('popover', 'manual');
    panel.style.cssText = 'position:fixed;inset:auto;margin:0;padding:0;border:0;'
      + 'background:transparent;width:max-content;max-width:min(340px,calc(100vw - 16px));overflow:visible;';
    const popupRoot = panel.attachShadow({mode:'open'});
    const popupStyle = html('style');
    const hintPanel = html('div');
    hintPanel.className = 'linnet-navigation-hint-popup';
    hintPanel.setAttribute('popover', 'manual');
    hintPanel.style.cssText = 'position:fixed;inset:auto;margin:0;padding:0;border:0;'
      + 'background:transparent;overflow:visible;';
    const hintRoot = hintPanel.attachShadow({mode:'open'});
    const hintStyle = html('style');
    /* A host can dock the selection bar in a positioned element around the drawing,
       which then keeps it inside its own bounds. Elsewhere it floats in the top layer. */
    const selDock = svg.closest('[data-linnet-selection-dock]');
    const selPanel = html('div');
    selPanel.className = 'linnet-selection-popup';
    if (!selDock) selPanel.setAttribute('popover', 'manual');
    selPanel.style.cssText = 'padding:0;border:0;background:transparent;overflow:visible;'
      + (selDock ? 'position:absolute;inset:auto 8px 8px;z-index:3;width:fit-content;margin:0 auto;'
        : 'position:fixed;inset:auto;width:max-content;margin:0;');
    const selRoot = selPanel.attachShadow({mode:'open'});
    const selStyle = html('style');
    /* The SVG stylesheet remains the sole owner of popup styling. Copy
       its rules into each portal's shadow root, without notebook CSS resets. */
    const prefix = 'svg[data-linnet-interactive] ';
    const inspectorRules = new Set();
    const hintRules = new Set();
    const selRules = new Set();
    for (const sheet of document.styleSheets) {
      let rules;
      try { rules = sheet.cssRules; } catch (_) { continue; }
      for (const rule of rules) {
        if (rule.selectorText?.startsWith(prefix + '.linnet-inspector'))
          inspectorRules.add(rule.cssText.replaceAll(prefix, ''));
        if (rule.selectorText?.startsWith(prefix + '.linnet-navigation-hint'))
          hintRules.add(rule.cssText.replaceAll(prefix, ''));
        if (rule.selectorText?.startsWith(prefix + '.linnet-selection'))
          selRules.add(rule.cssText.replaceAll(prefix, ''));
      }
    }
    popupStyle.textContent = [...inspectorRules].join('\n');
    const content = html('div');
    content.className = 'linnet-inspector';
    content.style.cssText = 'max-height:calc(100vh - 16px);overflow:auto;text-align:left;';
    popupRoot.append(popupStyle, content);
    hintStyle.textContent = [...hintRules].join('\n');
    const hint = html('div', shortcuts);
    hint.className = 'linnet-navigation-hint';
    hint.setAttribute('aria-hidden', 'true');
    hintRoot.append(hintStyle, hint);
    selStyle.textContent = [...selRules].join('\n');
    selBarEl = html('div');
    selBarEl.className = 'linnet-selection-bar';
    selRoot.append(selStyle, selBarEl);
    svg.append(toolbar);
    let anchor = {x:.5, y:.5};
    let positionFrame;
    const projectPoint = (x, y) => {
      for (const frame of frames) {
        const rect = frame.getBoundingClientRect();
        const sx = rect.width / frame.offsetWidth, sy = rect.height / frame.offsetHeight;
        x = rect.left + (frame.clientLeft + x) * sx;
        y = rect.top + (frame.clientTop + y) * sy;
      }
      return { x, y };
    };
    const positionHint = () => {
      if (!hintPanel.isConnected || !help.isConnected) return;
      const helpRect = help.getBoundingClientRect();
      const svgRect = svg.getBoundingClientRect();
      const topRight = projectPoint(helpRect.right, helpRect.top);
      const bottomRight = projectPoint(helpRect.right, helpRect.bottom);
      const svgLeft = projectPoint(svgRect.left, svgRect.top).x;
      const svgRight = projectPoint(svgRect.right, svgRect.top).x;
      const view = popupDocument.defaultView;
      const maxHintWidth = Math.max(1, Math.min(svgRight - svgLeft - 8, view.innerWidth - 16));
      hintPanel.style.setProperty('--linnet-hint-width', `${maxHintWidth}px`);
      const width = hintPanel.offsetWidth, height = hintPanel.offsetHeight;
      const right = view.innerWidth - 8, bottom = view.innerHeight - 8;
      const left = Math.max(8, Math.min(right - width, topRight.x - width));
      const top = bottomRight.y + 4 + height <= bottom
        ? bottomRight.y + 4
        : Math.max(8, topRight.y - 4 - height);
      hintPanel.style.left = `${left}px`;
      hintPanel.style.top = `${top}px`;
    };
    const positionSelectionBar = () => {
      if (selDock || !selPanel.isConnected || !svg.isConnected) return;
      const svgRect = svg.getBoundingClientRect();
      const topLeft = projectPoint(svgRect.left, svgRect.top);
      const bottomRight = projectPoint(svgRect.right, svgRect.bottom);
      const view = popupDocument.defaultView;
      if (bottomRight.y < 0 || topLeft.y > view.innerHeight) {
        selPanel.style.visibility = 'hidden';
        return;
      }
      selPanel.style.visibility = '';
      /* The bar wraps at the drawing's own width. */
      selPanel.style.maxWidth = `${Math.max(1, Math.min(bottomRight.x - topLeft.x, view.innerWidth - 16))}px`;
      const width = selPanel.offsetWidth, height = selPanel.offsetHeight;
      const right = view.innerWidth - 8, bottom = view.innerHeight - 8;
      const centerX = (topLeft.x + bottomRight.x) / 2;
      const left = Math.max(8, Math.min(right - width, centerX - width / 2));
      const top = bottomRight.y + 4 + height <= bottom
        ? Math.max(8, bottomRight.y + 4)
        : Math.max(8, Math.min(bottom - height, bottomRight.y - height - 6));
      selPanel.style.left = `${left}px`;
      selPanel.style.top = `${top}px`;
    };
    const positionPopup = () => {
      positionFrame = null;
      if (hintPanel.isConnected) positionHint();
      if (selPanel.isConnected) positionSelectionBar();
      if (!panel.isConnected || !inspected?.isConnected) return;
      const target = inspected.getBoundingClientRect();
      const point = projectPoint(target.left + anchor.x * target.width, target.top + anchor.y * target.height);
      const view = popupDocument.defaultView;
      const width = panel.offsetWidth, height = panel.offsetHeight;
      const right = view.innerWidth - 8, bottom = view.innerHeight - 8;
      panel.style.left = Math.max(8, Math.min(right - width,
        point.x + 12 + width <= right ? point.x + 12 : point.x - width - 12)) + 'px';
      panel.style.top = Math.max(8, Math.min(bottom - height,
        point.y + 12 + height <= bottom ? point.y + 12 : point.y - height - 12)) + 'px';
    };
    const schedulePopupPosition = () => {
      if ((!panel.isConnected && !hintPanel.isConnected && !selPanel.isConnected) || positionFrame) return;
      positionFrame = requestAnimationFrame(positionPopup);
    };
    /* The popups can live outside the drawing's ancestry, so hand them its palette and
       the host's chrome. An unset host property must stay unset there as well. */
    const popupProperties = [
      ...['selection', 'panel-bg', 'panel-ink', 'paper', 'accent', 'on-accent', 'note', 'line', 'muted'],
      ...['surface', 'popup-surface', 'border', 'hairline', 'ink', 'ink-strong', 'ink-muted', 'accent',
        'accent-soft', 'on-accent', 'radius', 'control-radius', 'shadow', 'backdrop-filter', 'font-ui',
        'font-mono'].map(name => `ui-${name}`),
    ].map(name => `--linnet-${name}`);
    syncPopupTheme = () => {
      const style = getComputedStyle(svg);
      for (const name of popupProperties) {
        const value = style.getPropertyValue(name).trim() || 'initial';
        for (const popup of [panel, hintPanel, selPanel]) popup.style.setProperty(name, value);
      }
    };
    const rememberAnchor = (target, event) => {
      const rect = target.getBoundingClientRect();
      anchor = event?.type.startsWith('pointer') || event?.type === 'click' && event.detail > 0
        ? {x:(event.clientX - rect.left) / (rect.width || 1), y:(event.clientY - rect.top) / (rect.height || 1)}
        : {x:.5, y:.5};
    };
    /* An SVG document has no HTML body. A zero-sized foreignObject supplies
       the HTML mounting context; the popover still paints in the top layer. */
    const popupMount = popupDocument.body || svg.appendChild(svgElement('foreignObject'));
    const hideHint = () => {
      if (hintPanel.matches(':popover-open')) hintPanel.hidePopover();
      hintPanel.remove();
    };
    const showHint = () => {
      syncPopupTheme();
      if (!hintPanel.isConnected) popupMount.append(hintPanel);
      if (!hintPanel.matches(':popover-open')) hintPanel.showPopover();
      positionHint();
    };
    help.addEventListener('pointerenter', showHint);
    help.addEventListener('focus', showHint);
    help.addEventListener('pointerleave', () => {
      if (document.activeElement !== help) hideHint();
    });
    help.addEventListener('blur', () => {
      if (!help.matches(':hover')) hideHint();
    });
    help.addEventListener('keydown', event => {
      if (event.key !== 'Escape') return;
      event.preventDefault();
      hideHint();
    });
    const close = event => {
      /* Removing a pinned popup can expose a hit target under its Close
         button. Resume previews on pointer motion, not that synthetic enter. */
      if (event?.type === 'click' || event?.type === 'keydown') hoverDismissed = true;
      if (panel.matches(':popover-open')) panel.hidePopover();
      panel.remove();
      hideHint();
      content.replaceChildren();
      cancelAnimationFrame(positionFrame);
      positionFrame = null;
      pinned = false;
    };
    closePopup = close;
    panel.addEventListener('linnet-close', close);
    panel.addEventListener('keydown', event => {
      if (event.key !== 'Escape') return;
      event.preventDefault();
      inspected?.focus({preventScroll:true});
      close(event);
    });
    for (const view of new Set([window, ...frames.map(frame => frame.ownerDocument.defaultView)])) {
      view.addEventListener('scroll', schedulePopupPosition, {capture:true, passive:true, signal:lifecycle.signal});
      view.addEventListener('resize', schedulePopupPosition, {passive:true, signal:lifecycle.signal});
    }
    for (const frame of frames) frame.addEventListener('load', syncHost, {signal:lifecycle.signal});
    window.addEventListener('pagehide', () => { close(); closeSelectionBar(); }, {signal:lifecycle.signal});
    window.matchMedia('(prefers-color-scheme: dark)')
      .addEventListener('change', syncPopupTheme, {signal:lifecycle.signal});
    let layoutWidth = 0;
    const layout = () => {
      const screenWidth = Math.max(1, svg.getBoundingClientRect().width);
      const width = embedded ? box.width : screenWidth;
      layoutWidth = screenWidth;
      const fixedHeight = Number(svg.dataset.linnetViewportHeight) || 0;
      const graphWidth = width;
      /* Keep the graph and caption centered without reserving empty space for
         an inspector. The camera height follows the bounded initial drawing size. */
      const fitWidth = Math.min(1, graphWidth / (box.width * naturalScale));
      const graphHeight = embedded ? box.height : fixedHeight || box.height * naturalScale * fitWidth;
      /* Navigation floats over one corner; it never reserves a canvas row. */
      const controlWidth = Math.min(84, Math.max(1, width - 8));
      toolbar.setAttribute('x', Math.max(0, width - controlWidth - 4));
      toolbar.setAttribute('y', 4);
      toolbar.setAttribute('width', controlWidth);
      toolbar.setAttribute('height', 24);
      controls.style.setProperty('--linnet-hint-width', `${Math.max(1, width - 8)}px`);
      viewport.setAttribute('x', 0);
      viewport.setAttribute('y', 0);
      viewport.setAttribute('width', graphWidth);
      viewport.setAttribute('height', graphHeight);
      const center = fitted
        ? { x: box.x + box.width / 2, y: box.y + box.height / 2 }
        : { x: camera.x + camera.width / 2, y: camera.y + camera.height / 2 };
      if (fitted) scale = fitScale();
      camera.width = graphWidth / (naturalScale * scale);
      camera.height = graphHeight / (naturalScale * scale);
      camera.x = center.x - camera.width / 2;
      camera.y = center.y - camera.height / 2;
      paintCamera();
      panSurface.setAttribute('y', 0);
      panSurface.setAttribute('width', graphWidth);
      panSurface.setAttribute('height', graphHeight);
      const height = graphHeight;
      if (!embedded) {
        svg.setAttribute('viewBox', `0 0 ${width} ${height}`);
        svg.setAttribute('height', height);
        svg.style.height = `${height}px`;
      }
      requestAnimationFrame(resizeFrame);
    };
    if (!embedded) {
      svg.style.width = '100%';
      svg.style.maxWidth = '100%';
    }
    const layoutObserver = new ResizeObserver(() => {
      if (!svg.isConnected) { layoutObserver.disconnect(); return; }
      if (Math.abs(svg.getBoundingClientRect().width - layoutWidth) > .5) requestAnimationFrame(layout);
    });
    layoutObserver.observe(svg);
    /* A host that resizes its fixed viewport sets the width attribute and
       data-linnet-viewport-height again and calls this. Selection, cut, zoom and
       inspector stay; the popups follow the camera. */
    svg.linnetFitViewport = () => {
      naturalScale = measureNaturalScale();
      layout();
    };
    /* Detaching the drawing ends the lifecycle, which also releases this observer. */
    if (lifecycle.signal.aborted) layoutObserver.disconnect();
    else lifecycle.signal.addEventListener('abort', () => layoutObserver.disconnect(), { once: true });
    layout();
    const show = (target, event) => {
      /* Pinning holds the shared inspector even while crossing another graph
         on the way to its floating controls. An explicit click can replace it. */
      if (!pinned && [...popupDocument.querySelectorAll('.linnet-inspector-popup[data-pinned]')]
        .some(previous => previous !== panel)) return;
      inspected = target;
      rememberAnchor(target, event);
      content.replaceChildren();
      const kind = target.dataset.linnetKind;
      const id = Number(target.dataset.linnetId);
      const detail = readDetail(target);
      const dismiss = html('button', '×');
      dismiss.className = 'linnet-inspector-close';
      dismiss.setAttribute('aria-label', 'Close graph details');
      dismiss.hidden = !pinned;
      dismiss.addEventListener('click', close);
      const MATH_NS = 'http://www.w3.org/1998/Math/MathML';
      const mml = (tag, text, attrs) => {
        const el = document.createElementNS(MATH_NS, tag);
        if (text !== undefined) el.textContent = text;
        if (attrs) for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
        return el;
      };
      const mathmlIdx = (head, n) => {
        const w = mml('math');
        const sub = mml('msub');
        sub.append(mml('mi', head), mml('mn', String(n)));
        w.append(sub);
        return w;
      };
      const mathmlParticle = raw => {
        const s = String(raw || '').trim();
        const wrap = mml('math');
        const map = {
          a: ['mi', 'γ'], gamma: ['mi', 'γ'], photon: ['mi', 'γ'],
          g: ['mi', 'g'], gluon: ['mi', 'g'],
          phi: ['mi', 'ϕ'], chi: ['mi', 'χ'], pi: ['mi', 'π'],
          mu: ['mi', 'μ'], tau: ['mi', 'τ'], nu: ['mi', 'ν'],
          H: ['mi', 'H'], Z: ['mi', 'Z'], W: ['mi', 'W'],
        };
        const supMap = {
          'e-': ['e', '−'], 'e+': ['e', '+'],
          'mu-': ['μ', '−'], 'mu+': ['μ', '+'],
          'tau-': ['τ', '−'], 'tau+': ['τ', '+'],
          'W+': ['W', '+'], 'W-': ['W', '−'],
        };
        if (supMap[s]) {
          const sup = mml('msup');
          sup.append(mml('mi', supMap[s][0]), mml('mo', supMap[s][1]));
          wrap.append(sup);
          return wrap;
        }
        if (map[s]) {
          wrap.append(mml(map[s][0], map[s][1]));
          return wrap;
        }
        if (s.endsWith('~') && s.length > 1) {
          const base = s.slice(0, -1);
          const over = mml('mover');
          over.append(mml('mi', map[base] ? map[base][1] : base), mml('mo', '¯', { stretchy: 'true' }));
          wrap.append(over);
          return wrap;
        }
        const mSub = /^([A-Za-z]+)_(\d+)$/.exec(s);
        if (mSub) {
          const sub = mml('msub');
          sub.append(mml('mi', map[mSub[1]] ? map[mSub[1]][1] : mSub[1]), mml('mn', mSub[2]));
          wrap.append(sub);
          return wrap;
        }
        wrap.append(mml('mi', s));
        return wrap;
      };
      const mathmlMomentum = raw => {
        const s = String(raw || '').trim();
        const wrap = mml('math');
        const row = mml('mrow');
        const re = /([+-])|(\d+)|([A-Za-z]+)_(\d+)|([A-Za-z]+)/g;
        let m;
        let any = false;
        while ((m = re.exec(s)) !== null) {
          any = true;
          if (m[1]) {
            row.append(mml('mo', m[1] === '-' ? '−' : '+'));
          } else if (m[2]) {
            row.append(mml('mn', m[2]));
          } else if (m[3] && m[4]) {
            const sub = mml('msub');
            sub.append(mml('mi', m[3]), mml('mn', m[4]));
            row.append(sub);
          } else if (m[5]) {
            row.append(mml('mi', m[5]));
          }
        }
        if (!any) row.append(mml('mtext', s));
        wrap.append(row);
        return wrap;
      };
      const header = html('div');
      header.className = 'linnet-inspector-header';
      const idChip = html('span');
      idChip.className = 'linnet-inspector-id';
      const pref = kind === 'node' ? 'v' : kind === 'halfedge' ? 'h' : 'e';
      idChip.append(mathmlIdx(pref, id));
      header.append(idChip);
      if (kind !== 'node' && detail.particle !== undefined) {
        const pChip = html('span');
        pChip.className = 'linnet-inspector-chip';
        pChip.append(mathmlParticle(detail.particle));
        header.append(pChip);
      } else if (detail.chip) {
        const chip = html('span', String(detail.chip));
        chip.className = 'linnet-inspector-chip';
        header.append(chip);
      }
      if (kind !== 'node' && detail.momentum !== undefined && String(detail.momentum).trim() !== '') {
        header.append(mathmlMomentum(detail.momentum));
      }
      if (kind !== 'node' && detail['external-state']) {
        const st = String(detail['external-state']);
        const b = html('span', st === 'incoming' ? 'IN' : st === 'outgoing' ? 'OUT' : st.toUpperCase());
        b.className = 'linnet-inspector-badge';
        header.append(b);
      } else if (detail.badge) {
        const badge = html('span', String(detail.badge));
        badge.className = 'linnet-inspector-badge';
        header.append(badge);
      }
      if (kind === 'node' && Array.isArray(detail.edges)) {
        header.append(html('span', `deg ${detail.edges.length}`));
      }
      if (pinned) {
        const pinState = html('span', 'Pinned');
        pinState.className = 'linnet-inspector-pinned';
        header.append(pinState);
      }
      header.append(dismiss);
      content.append(header);
      /* A hovered card stays compact: pinning it adds the `expanded-properties` and
         every incident edge. A target whose clicks its host handles cannot be
         pinned, so its card is complete at once. */
      const complete = pinned || 'linnetHoverOnly' in target.dataset;
      let abridged = false;
      const details = html('div');
      details.className = 'linnet-inspector-details';
      const addDetail = (...parts) => {
        const sp = html('span');
        sp.append(...parts);
        details.append(sp);
      };
      if (kind === 'halfedge' && detail.edge != null) {
        const place = [mathmlIdx('v', detail.node), ` ${detail.flow || ''}`.trimEnd()];
        addDetail(mathmlIdx('e', detail.edge), ' · ',
          ...(detail.context ? [`${detail.context} (`, ...place, ')'] : place));
      } else if (detail.context) {
        addDetail(String(detail.context));
      }
      if (kind !== 'node') {
        if ('source' in detail || 'sink' in detail) {
          const conn = detail.orientation === 'undirected' ? ' — ' : detail.orientation === 'reversed' ? ' ← ' : ' → ';
          addDetail(detail.source == null ? 'ext' : mathmlIdx('v', detail.source), conn, detail.sink == null ? 'ext' : mathmlIdx('v', detail.sink));
        }
        if (kind === 'edge') {
          const halves = [detail['source-hedge'], detail['sink-hedge']]
            .filter(hedge => hedge != null).map(hedge => mathmlIdx('h', hedge));
          if (halves.length) addDetail(...halves.flatMap((half, idx) => idx ? [' ↔ ', half] : [half]));
        }
        if (detail.pdg !== undefined) addDetail(`PDG ${detail.pdg}`);
      } else if (Array.isArray(detail.edges) && detail.edges.length) {
        const shown = complete ? detail.edges : detail.edges.slice(0, 8);
        const more = detail.edges.length - shown.length;
        abridged = more > 0;
        addDetail(...shown.flatMap((eid, idx) => idx ? [', ', mathmlIdx('e', eid)] : [mathmlIdx('e', eid)]),
          more ? ` +${more}` : '');
      }
      if (details.childNodes.length) content.append(details);
      const addRows = (rows, className) => {
        if (!Array.isArray(rows) || !rows.length) return;
        const properties = html('dl');
        properties.className = className;
        for (const [label, value] of rows) {
          properties.append(html('dt', String(label)), html('dd', String(value)));
        }
        content.append(properties);
      };
      addRows(detail.properties, 'linnet-inspector-properties');
      const expanded = detail['expanded-properties'];
      if (complete) addRows(expanded, 'linnet-inspector-properties linnet-inspector-expanded');
      else if (target.getAttribute('aria-pressed') !== 'true'
        && (abridged || Array.isArray(expanded) && expanded.length)) {
        /* Clicking a selected target deselects it instead of pinning its card. */
        const more = html('div', 'Click to pin full details');
        more.className = 'linnet-inspector-more';
        content.append(more);
      }
      for (const previous of popupDocument.querySelectorAll('.linnet-inspector-popup')) {
        if (previous !== panel) previous.dispatchEvent(new CustomEvent('linnet-close'));
      }
      if (!panel.isConnected) popupMount.append(panel);
      syncPopupTheme();
      content.setAttribute('role', pinned ? 'dialog' : 'tooltip');
      panel.toggleAttribute('data-pinned', pinned);
      panel.style.pointerEvents = pinned ? 'auto' : 'none';
      /* The top layer stacks in opening order. Open again, so that a selection
         bar shown since the hover does not cover the details. */
      if (panel.matches(':popover-open')) panel.hidePopover();
      panel.showPopover();
      positionPopup();
      svg.dispatchEvent(new CustomEvent('linnet-inspect', { bubbles: true, detail: { kind, id, data: detail } }));
    };
    const buildBarGraphIndex = () => {
      if (barGraphIdx) return barGraphIdx;
      const edges = new Map();
      const nodes = new Map();
      /* Half-edge id -> its parent edge and the vertex it is attached to. */
      const halfedges = new Map();
      for (const item of targets) {
        const k = item.dataset.linnetKind;
        const id = Number(item.dataset.linnetId);
        const d = readDetail(item);
        if (k === 'halfedge' && !halfedges.has(id)) {
          halfedges.set(id, {
            id,
            edge: d.edge != null ? Number(d.edge) : null,
            node: d.node != null ? Number(d.node) : null,
            flow: d.flow || null,
          });
        }
        if (k === 'edge' || (k === 'halfedge' && d.edge != null)) {
          const eid = k === 'edge' ? id : Number(d.edge);
          if (!edges.has(eid)) {
            edges.set(eid, {
              id: eid,
              source: d.source != null ? Number(d.source) : null,
              sink: d.sink != null ? Number(d.sink) : null,
              detail: d,
            });
          }
        } else if (k === 'node') {
          if (!nodes.has(id)) nodes.set(id, { id, edges: new Set(), detail: d });
        }
      }
      edges.forEach(e => {
        for (const nid of [e.source, e.sink]) {
          if (nid == null) continue;
          if (!nodes.has(nid)) nodes.set(nid, { id: nid, edges: new Set(), detail: {} });
          nodes.get(nid).edges.add(e.id);
        }
      });
      barGraphIdx = { edges, nodes, halfedges };
      return barGraphIdx;
    };
    /* Static cut overlays (curve, flag, puncture) hidden while an active user cut over the
       same edges replaces them. */
    const replacedStaticCut = [];
    const restoreStaticCut = () => {
      for (const el of replacedStaticCut.splice(0)) el.style.removeProperty('visibility');
    };
    /* The renderer groups the marks of each static cut and names the edges it crosses, so
       no mark lingers under the user cut and no other dashed drawing is mistaken for one. */
    const hideReplacedStaticCut = edgeIds => {
      const key = [...new Set(edgeIds)].sort((a, b) => a - b).join(',');
      for (const cut of viewport.querySelectorAll('[data-linnet-cut-overlay="true"]')) {
        if (cut.dataset.linnetCutEdges !== key) continue;
        cut.style.visibility = 'hidden';
        replacedStaticCut.push(cut);
      }
    };
    /* What a cut through the selection consists of. Selected half-edges orient it: their
       attached vertices seed the L side. Every cut edge needs one, so plain edges, alone or
       mixed in, leave the cut unoriented. Both halves of one edge contradict each other. */
    const cutSelection = () => {
      const g = buildBarGraphIndex();
      const edges = new Set(selected.edge);
      const halfByEdge = new Map();
      let contradictory = false;
      for (const hid of selected.halfedge) {
        const h = g.halfedges.get(hid);
        if (!h || h.edge == null) continue;
        edges.add(h.edge);
        const prev = halfByEdge.get(h.edge);
        if (!prev) halfByEdge.set(h.edge, h);
        else if (prev.id !== h.id) contradictory = true;
      }
      const halves = [...halfByEdge.values()];
      return {
        edges,
        halves,
        contradictory,
        oriented: !contradictory && halves.length > 0 && halves.length === edges.size && halves.every(h => h.node != null),
      };
    };
    /* The sides a cut splits the graph into: L grows from `seeds` along uncut edges and every
       other vertex is on R. Null unless each cut edge joining two vertices runs between L
       and R. */
    const cutSides = (cutSet, seeds) => {
      const g = buildBarGraphIndex();
      const leftNodes = new Set(seeds);
      const queue = [...leftNodes];
      while (queue.length) {
        const u = queue.shift();
        const nd = g.nodes.get(u);
        if (!nd) continue;
        nd.edges.forEach(eid => {
          if (cutSet.has(eid)) return;
          const e = g.edges.get(eid);
          /* Initial-state edges glue a cross-section's two sides across its seam. */
          if (!e || (e.detail['external-state'] && e.source != null && e.sink != null)) return;
          const v = e.source === u ? e.sink : e.sink === u ? e.source : null;
          if (v != null && !leftNodes.has(v)) { leftNodes.add(v); queue.push(v); }
        });
      }
      for (const eid of cutSet) {
        const e = g.edges.get(eid);
        if (e && e.source != null && e.sink != null && leftNodes.has(e.source) === leftNodes.has(e.sink)) return null;
      }
      const rightNodes = new Set([...g.nodes.keys()].filter(n => !leftNodes.has(n)));
      const leftEdges = new Set();
      const rightEdges = new Set();
      g.edges.forEach(e => {
        if (cutSet.has(e.id)) return;
        const inL = (e.source != null && leftNodes.has(e.source)) || (e.sink != null && leftNodes.has(e.sink));
        if (inL) leftEdges.add(e.id);
        else rightEdges.add(e.id);
      });
      return { leftNodes, rightNodes, leftEdges, rightEdges };
    };
    /* The L sides to try for a cut. Without half-edges it holds the first vertex if that
       separates the graph, else one end of a cut edge, so that whether a cut separates does
       not depend on the vertex numbering. A cut through legs alone separates nothing. */
    const cutSeeds = ({ edges, halves, contradictory }) => {
      const g = buildBarGraphIndex();
      const crossed = [...edges].map(eid => g.edges.get(eid)).find(e => e && e.source != null && e.sink != null);
      if (contradictory || !crossed) return [];
      const seeds = halves.map(h => h.node).filter(n => n != null && g.nodes.has(n));
      return seeds.length ? [seeds] : [Math.min(...g.nodes.keys()), crossed.source, crossed.sink].map(n => [n]);
    };
    /* Red dashed cut curve through the cut edges, bottom to top; through a single edge it
       crosses that edge at right angles. Only an oriented cut (built from half-edges)
       carries a flag, its wing pointing from L across the cut into R like the default
       static cut flag. The user cut replaces a static cut over the same edges. */
    const drawCutCurve = () => {
      const g = buildBarGraphIndex();
      const group = svgElement('g');
      group.classList.add('linnet-cut-overlay', 'linnet-user-cut');
      group.dataset.oriented = String(activeCut.oriented);
      viewport.append(group);
      const inverse = group.getScreenCTM()?.inverse();
      if (!inverse) { group.remove(); return; }
      const local = (el, x, y) => {
        const p = new DOMPoint(x, y).matrixTransform(inverse.multiply(el.getScreenCTM()));
        return [p.x, p.y];
      };
      const average = pts => pts.length
        ? [pts.reduce((s, p) => s + p[0], 0) / pts.length, pts.reduce((s, p) => s + p[1], 0) / pts.length]
        : null;
      const rectCenters = items => items.flatMap(item => [...item.querySelectorAll('rect')])
        .map(r => local(r, r.x.baseVal.value + r.width.baseVal.value / 2, r.y.baseVal.value + r.height.baseVal.value / 2));
      const carriers = [...svg.querySelectorAll('[data-linnet-carrier]')];
      const unit = (x, y) => {
        const l = Math.hypot(x, y);
        return l > 1e-6 ? [x / l, y / l] : null;
      };
      const nodePoint = nid => {
        const shape = svg.querySelector(`[data-linnet-node="${nid}"]`);
        if (shape?.cx) return local(shape, shape.cx.baseVal.value, shape.cy.baseVal.value);
        return average(rectCenters(targets.filter(t => t.dataset.linnetKind === 'node' && Number(t.dataset.linnetId) === nid)));
      };
      /* Where the cut crosses an edge, `{ p, t }` with the edge's unit tangent `t` there.
         Native carriers: the gap between split halves, else the midpoint. Authored
         drawings: the centre of the edge's hit regions, tangent along its vertices. */
      const edgeCrossing = eid => {
        if (svg.dataset.linnetRenderer !== 'native') {
          const p = average(rectCenters(targets.filter(t => t.dataset.linnetKind !== 'node' && readDetail(t).edge === eid)));
          const e = g.edges.get(eid);
          const a = e?.source != null ? nodePoint(e.source) : null;
          const b = e?.sink != null ? nodePoint(e.sink) : null;
          return p ? { p, t: a && b ? unit(b[0] - a[0], b[1] - a[1]) : null } : null;
        }
        const paths = carriers.filter(c => readDetail(c).edge === eid).map(c => c.querySelector('path')).filter(Boolean);
        const tangentAt = (path, at) => {
          const total = path.getTotalLength();
          const q0 = path.getPointAtLength(Math.max(0, at - 0.5)), q1 = path.getPointAtLength(Math.min(total, at + 0.5));
          const a = local(path, q0.x, q0.y), b = local(path, q1.x, q1.y);
          return unit(b[0] - a[0], b[1] - a[1]);
        };
        try {
          if (paths.length >= 2) {
            const a = paths[0], b = paths[paths.length - 1];
            const la = a.getTotalLength();
            const pa = a.getPointAtLength(la), pb = b.getPointAtLength(0);
            const qa = local(a, pa.x, pa.y), qb = local(b, pb.x, pb.y);
            return { p: average([qa, qb]), t: unit(qb[0] - qa[0], qb[1] - qa[1]) || tangentAt(a, la) };
          }
          if (paths.length === 1) {
            const mid = paths[0].getTotalLength() / 2;
            const q = paths[0].getPointAtLength(mid);
            return { p: local(paths[0], q.x, q.y), t: tangentAt(paths[0], mid) };
          }
        } catch (_) { /* Unrendered geometry has no length. */ }
        return null;
      };
      const mids = activeCut.edges.map(eid => ({ eid, ...edgeCrossing(eid) })).filter(m => m.p);
      if (!mids.length) { group.remove(); return; }
      hideReplacedStaticCut(activeCut.edges);
      mids.sort((a, b) => b.p[1] - a.p[1]);
      const first = mids[0].p, last = mids[mids.length - 1].p;
      let dx = 0, dy = -1;
      if (mids.length === 1 && mids[0].t) {
        /* Perpendicular to the edge, pointing up the page like multi-edge cuts. */
        [dx, dy] = [-mids[0].t[1], mids[0].t[0]];
        if (dy > 1e-9 || (Math.abs(dy) <= 1e-9 && dx < 0)) { dx = -dx; dy = -dy; }
      }
      const span = Math.hypot(last[0] - first[0], last[1] - first[1]);
      if (mids.length >= 2 && span > 1e-6) { dx = (last[0] - first[0]) / span; dy = (last[1] - first[1]) / span; }
      const ext = 15.5;
      const start = [first[0] - dx * ext, first[1] - dy * ext];
      const end = [last[0] + dx * ext, last[1] + dy * ext];
      const pts = [start, ...mids.map(m => m.p), end];
      const curve = svgElement('path');
      curve.setAttribute('d', pts.map((p, k) => `${k ? 'L' : 'M'}${p[0]} ${p[1]}`).join(' '));
      for (const [key, value] of Object.entries({ fill: 'none', stroke: '#dc2626', 'stroke-width': 1.15, 'stroke-dasharray': '4 3', 'stroke-linecap': 'round' }))
        curve.setAttribute(key, value);
      const puncture = svgElement('circle');
      for (const [key, value] of Object.entries({ cx: start[0], cy: start[1], r: 3.4, fill: '#ffffff', stroke: '#dc2626', 'stroke-width': 1.15 }))
        puncture.setAttribute(key, value);
      group.append(curve, puncture);
      if (activeCut.oriented) {
        /* Which side of the curve holds L, from each cut edge's L and R vertices. */
        let score = 0;
        mids.forEach(({ eid, p }, k) => {
          const e = g.edges.get(eid);
          const a = pts[k], b = pts[k + 2];
          const tl = Math.hypot(b[0] - a[0], b[1] - a[1]);
          if (!e || tl < 1e-9) return;
          const nx = -(b[1] - a[1]) / tl, ny = (b[0] - a[0]) / tl;
          for (const nid of [e.source, e.sink]) {
            const q = nid == null ? null : nodePoint(nid);
            if (!q) continue;
            score += (activeCut.sides.leftNodes.has(nid) ? 1 : -1) * ((q[0] - p[0]) * nx + (q[1] - p[1]) * ny);
          }
        });
        const side = score > 0 ? -1 : 1;
        const hoist = 5.8 * .88, fly = 5.0 * .88;
        const base = [end[0] - dx * hoist, end[1] - dy * hoist];
        const wing = [end[0] - dx * hoist / 2 - dy * side * fly, end[1] - dy * hoist / 2 + dx * side * fly];
        const flag = svgElement('path');
        flag.classList.add('linnet-cut-flag');
        flag.setAttribute('d', `M${end[0]} ${end[1]} L${base[0]} ${base[1]} L${wing[0]} ${wing[1]} Z`);
        flag.setAttribute('fill', '#dc2626');
        group.append(flag);
      }
      cutShadeLayers.push(group);
    };
    const clearCutShade = () => {
      for (const layer of cutShadeLayers) layer.remove();
      cutShadeLayers = [];
      restoreStaticCut();
    };
    const hideSelectionBar = () => {
      if (selPanel.matches(':popover-open')) selPanel.hidePopover();
      selPanel.remove();
    };
    closeSelectionBar = hideSelectionBar;
    const syncSelectionBar = () => {
      for (const item of targets) {
        const k = item.dataset.linnetKind;
        const id = Number(item.dataset.linnetId);
        item.setAttribute('aria-pressed', String(selected[k].has(id)));
      }
      for (const [key, group] of edgeHighlights.entries()) {
        const [k, rawId] = key.split(':');
        const id = Number(rawId);
        const on = selected[k] && selected[k].has(id);
        group.toggleAttribute('data-selected', on);
        if (!on) group.style.display = 'none';
      }
      for (const kind of ['edge', 'halfedge']) {
        for (const id of selected[kind]) {
          const key = `${kind}:${id}`;
          let group = edgeHighlights.get(key);
          if (!group) {
            group = svg.linnetShade(kind === 'edge' ? { edges: [id] } : { half_edges: [id] });
            viewport.append(group);
            edgeHighlights.set(key, group);
          }
          group.toggleAttribute('data-selected', true);
          group.style.display = '';
        }
      }
      clearCutShade();
      if (activeCut) {
        const s = activeCut.sides;
        const addCutShade = (ids, color, opacity) => {
          if (!ids.length) return;
          const layer = svg.linnetShade({ edges: ids }, { width: 8 });
          layer.classList.add('linnet-cut-overlay');
          layer.style.color = color;
          layer.style.opacity = String(opacity);
          viewport.append(layer);
          cutShadeLayers.push(layer);
        };
        if (activeCut.part === 'L' || activeCut.part === 'ALL') addCutShade([...s.leftEdges], '#2563eb', 0.32);
        if (activeCut.part === 'R' || activeCut.part === 'ALL') addCutShade([...s.rightEdges], '#d97706', 0.32);
        addCutShade(activeCut.edges, '#dc2626', 0.45);
        drawCutCurve();
      }
      const total = selected.node.size + selected.edge.size + selected.halfedge.size;
      svg.classList.toggle('linnet-focus-dim', focusDim && (total > 0 || !!activeCut));
      if (selFocusBtn) selFocusBtn.classList.toggle('is-active', focusDim && (total > 0 || !!activeCut));
      if (selCutBtn) {
        selCutBtn.classList.toggle('is-active', !!activeCut);
        selCutBtn.title = activeCut
          ? activeCut.separating
            ? `Clear the ${activeCut.oriented ? 'oriented' : 'unoriented'} cut`
            : 'Clear the cut (it does not separate the graph, so it has no sides or flag)'
          : cutSelection().oriented
            ? "Oriented cut: the selected half-edges' vertices form the L side (flagged)"
            : 'Unoriented cut across the selected edges (no flag) · select a half-edge of each cut edge to orient it';
      }
      if (cutSegEl) {
        cutSegEl.hidden = !activeCut;
        if (activeCut) {
          cutSegBtns.forEach(b => {
            const p = b.dataset.part;
            b.classList.toggle('is-active', p === activeCut.part);
            /* A non-separating cut has no L or R side to show. */
            b.hidden = !activeCut.separating && p !== 'C';
            if (p === 'L') b.textContent = `L (${activeCut.sides.leftEdges.size})`;
            else if (p === 'C') b.textContent = `Cut (${activeCut.edges.length})`;
            else if (p === 'R') b.textContent = `R (${activeCut.sides.rightEdges.size})`;
          });
        }
      }
      /* Embedded channels have no selection bar; they still select and inspect. */
      if (embedded || (total === 0 && !activeCut)) {
        hideSelectionBar();
        return;
      }
      selChipsEl.replaceChildren();
      selCountEl.textContent = !activeCut
        ? `${total} selected`
        : activeCut.separating
          ? `${activeCut.oriented ? 'Oriented cut' : 'Cut'} (${activeCut.edges.length})`
          : 'Cut (not separating)';
      const allChips = [];
      for (const id of [...selected.edge].sort((a, b) => a - b)) allChips.push(['edge', 'e', id]);
      for (const id of [...selected.halfedge].sort((a, b) => a - b)) allChips.push(['halfedge', 'h', id]);
      for (const id of [...selected.node].sort((a, b) => a - b)) allChips.push(['node', 'v', id]);
      for (const [k, p, id] of allChips.slice(0, 6)) {
        const chip = html('span');
        chip.className = 'linnet-selection-chip';
        const rm = html('button', '×');
        rm.type = 'button';
        rm.addEventListener('click', () => {
          selected[k].delete(id);
          activeCut = null;
          if (selected.node.size + selected.edge.size + selected.halfedge.size === 0) focusDim = false;
          syncSelectionBar();
          svg.dispatchEvent(new CustomEvent('linnet-selection-change', { bubbles: true, detail: selection() }));
        });
        chip.append(`${p}${id}`, rm);
        selChipsEl.append(chip);
      }
      if (allChips.length > 6) selChipsEl.append(html('span', `+${allChips.length - 6}`));
      if (!selPanel.isConnected) (selDock || popupMount).append(selPanel);
      syncPopupTheme();
      if (!selDock && !selPanel.matches(':popover-open')) selPanel.showPopover();
      positionSelectionBar();
    };
    const clearSelectionBar = () => {
      selected.node.clear();
      selected.edge.clear();
      selected.halfedge.clear();
      activeCut = null;
      focusDim = false;
      multiSelect = false;
      if (selMultiBtn) selMultiBtn.classList.remove('is-active');
      if (pinned) close();
      syncSelectionBar();
      svg.dispatchEvent(new CustomEvent('linnet-selection-change', { bubbles: true, detail: selection() }));
    };
    if (!embedded) {
      selCountEl = html('span');
      selCountEl.className = 'linnet-selection-count';
      selChipsEl = html('div');
      selChipsEl.className = 'linnet-selection-chips';
      cutSegEl = html('div');
      cutSegEl.className = 'linnet-selection-seg';
      cutSegEl.hidden = true;
      for (const [part, cls, lbl] of [['L', 'is-l', 'L'], ['C', 'is-c', 'Cut'], ['R', 'is-r', 'R']]) {
        const b = html('button', lbl);
        b.type = 'button';
        b.className = cls;
        b.dataset.part = part;
        b.addEventListener('click', () => {
          if (!activeCut) return;
          activeCut.part = activeCut.part === part ? 'ALL' : part;
          syncSelectionBar();
        });
        cutSegBtns.push(b);
        cutSegEl.append(b);
      }
      const mkBtn = (label, titleText, onClick) => {
        const b = html('button', label);
        b.type = 'button';
        b.className = 'linnet-selection-btn';
        if (titleText) b.title = titleText;
        b.addEventListener('click', onClick);
        return b;
      };
      const growBtn = mkBtn('+1 hop', 'Grow selection by one hop', () => {
        const g = buildBarGraphIndex();
        const addN = new Set(selected.node);
        const addE = new Set(selected.edge);
        selected.edge.forEach(eid => {
          const e = g.edges.get(eid);
          if (e) { if (e.source != null) addN.add(e.source); if (e.sink != null) addN.add(e.sink); }
        });
        addN.forEach(nid => {
          const n = g.nodes.get(nid);
          if (n) n.edges.forEach(eid => addE.add(eid));
        });
        addN.forEach(nid => selected.node.add(nid));
        addE.forEach(eid => selected.edge.add(eid));
        activeCut = null;
        syncSelectionBar();
        svg.dispatchEvent(new CustomEvent('linnet-selection-change', { bubbles: true, detail: selection() }));
      });
      const invertBtn = mkBtn('Invert', 'Invert edge selection', () => {
        const g = buildBarGraphIndex();
        const next = new Set();
        g.edges.forEach(e => { if (!selected.edge.has(e.id)) next.add(e.id); });
        selected.edge.clear();
        selected.node.clear();
        selected.halfedge.clear();
        next.forEach(eid => selected.edge.add(eid));
        activeCut = null;
        syncSelectionBar();
        svg.dispatchEvent(new CustomEvent('linnet-selection-change', { bubbles: true, detail: selection() }));
      });
      selFocusBtn = mkBtn('Focus', 'Dim unselected geometry', () => {
        focusDim = !focusDim;
        syncSelectionBar();
      });
      selCutBtn = mkBtn('✂ Cut', 'Unoriented cut across the selected edges (no flag) · select a half-edge of each cut edge to orient it', () => {
        if (activeCut) { activeCut = null; syncSelectionBar(); return; }
        const cut = cutSelection();
        const cutIds = [...cut.edges].sort((a, b) => a - b);
        if (!cutIds.length) return;
        let sides = null;
        for (const seeds of cutSeeds(cut)) sides = sides || cutSides(cut.edges, seeds);
        const separating = !!sides;
        const oriented = separating && cut.oriented;
        activeCut = {
          edges: cutIds,
          halfEdges: oriented ? cut.halves.map(h => h.id).sort((a, b) => a - b) : [],
          oriented,
          separating,
          part: 'ALL',
          sides: sides || { leftNodes: new Set(), rightNodes: new Set(), leftEdges: new Set(), rightEdges: new Set() },
        };
        syncSelectionBar();
      });
      /* Valid Python: a Feynman diagram (physics metadata) renders a cut through
         `DiagramStyle(cut_edges=...)`, a bare graph selects its edges. An oriented cut also
         records its L-side half-edges, which `DiagramStyle` does not take. */
      const copyPyBtn = mkBtn('Copy Py', 'Copy Python subgraph/cut snippet', async () => {
        const physics = targets.some(t => {
          const d = readDetail(t);
          return d.particle !== undefined || d.pdg !== undefined;
        });
        const owner = physics ? 'diagram' : 'graph';
        let snippet;
        if (activeCut) {
          const edges = `[${activeCut.edges.join(', ')}]`;
          snippet = physics
            ? `diagram.render(style=DiagramStyle(cut_edges=${edges}))`
            : `graph.subgraph(edges=${edges})`;
          if (activeCut.oriented) snippet = `cut_half_edges = [${activeCut.halfEdges.join(', ')}]  # oriented cut: L-side half-edges\n${snippet}`;
        } else {
          snippet = `${owner}.subgraph(${Object.entries(selection()).filter(([, v]) => v.length).map(([k, v]) => `${k}=[${v.join(', ')}]`).join(', ')})`;
        }
        try {
          await navigator.clipboard.writeText(snippet);
          copyPyBtn.textContent = 'Copied';
          setTimeout(() => { copyPyBtn.textContent = 'Copy Py'; }, 1000);
        } catch (_) {}
      });
      const clearBtn = mkBtn('Clear', 'Clear selection (Esc)', clearSelectionBar);
      selMultiBtn = mkBtn('+ Multi', 'Keep adding tapped elements to selection (touch-friendly)', () => {
        multiSelect = !multiSelect;
        selMultiBtn.classList.toggle('is-active', multiSelect);
      });
      /* Actions wrap together below the status, so a growing status never moves them. */
      const actions = html('div');
      actions.className = 'linnet-selection-actions';
      actions.append(selMultiBtn, growBtn, invertBtn, selFocusBtn, selCutBtn, copyPyBtn, clearBtn);
      selBarEl.append(selCountEl, selChipsEl, cutSegEl, actions);
    }
    const activate = (target, event) => {
      event.preventDefault();
      const kind = target.dataset.linnetKind;
      const id = Number(target.dataset.linnetId);
      activeCut = null;
      if (event.shiftKey || event.ctrlKey || event.metaKey || multiSelect) {
        if (selected[kind].has(id)) selected[kind].delete(id);
        else selected[kind].add(id);
      } else {
        const sole = selected[kind].has(id)
          && (selected.node.size + selected.edge.size + selected.halfedge.size === 1);
        selected.node.clear();
        selected.edge.clear();
        selected.halfedge.clear();
        if (!sole) selected[kind].add(id);
      }
      if (selected.node.size + selected.edge.size + selected.halfedge.size === 0) {
        focusDim = false;
        multiSelect = false;
        if (selMultiBtn) selMultiBtn.classList.remove('is-active');
      }
      syncSelectionBar();
      svg.dispatchEvent(new CustomEvent('linnet-selection-change', { bubbles: true, detail: selection() }));
      pinned = selected[kind].has(id);
      if (pinned) show(target, event);
      else close(event);
    };
    const targetOf = event => event.target.closest && event.target.closest('[data-linnet-kind]');
    /* Domain overlays and hover share the native structural half-edge paths.
       One opacity layer composites shared vertices and adjoining halves once. */
    let shadeSerial = 0;
    svg.linnetShade = ({ nodes = [], edges = [], half_edges = [] },
      { width = 8, padding = 2, outline = 0, fillOpacity = .12 } = {}) => {
      /* Read current geometry: domain viewers can replace the drawing while
         keeping this camera, and several regions may share the same carriers. */
      const carriers = [...svg.querySelectorAll('[data-linnet-carrier]')];
      const nodeShapes = new Map([...svg.querySelectorAll('[data-linnet-node]')]
        .map(node => [Number(node.dataset.linnetNode), node]));
      const included = { node: new Set(nodes), edge: new Set(edges), halfedge: new Set(half_edges) };
      const group = svgElement('g');
      group.classList.add('linnet-edge-highlight');
      if (outline > 0) {
        /* Outline the union, not each primitive: no seams where halves meet
           vertices. A faint interior and opaque rim stay distinct when nested. */
        const filter = svgElement('filter');
        filter.id = `linnet-region-${Math.random().toString(36).slice(2)}-${shadeSerial++}`;
        for (const [key, value] of Object.entries({x: '-50%', y: '-50%', width: '200%', height: '200%'}))
          filter.setAttribute(key, value);
        /* Construct nodes, not markup inside this embedded SVG script. */
        const primitive = (tag, attrs, parent = filter) => {
          const element = svgElement(tag);
          for (const [key, value] of Object.entries(attrs)) element.setAttribute(key, value);
          parent.append(element);
          return element;
        };
        primitive('feMorphology', {in: 'SourceAlpha', operator: 'dilate', radius: outline, result: 'outer'});
        primitive('feComposite', {in: 'outer', in2: 'SourceAlpha', operator: 'out', result: 'rim'});
        primitive('feFlood', {'flood-color': 'currentColor'});
        primitive('feComposite', {in2: 'rim', operator: 'in', result: 'border'});
        const tint = primitive('feComponentTransfer', {in: 'SourceGraphic', result: 'tint'});
        primitive('feFuncA', {type: 'linear', slope: fillOpacity}, tint);
        const merge = primitive('feMerge', {});
        for (const input of ['tint', 'border']) primitive('feMergeNode', {in: input}, merge);
        const defs = svgElement('defs');
        defs.append(filter);
        group.append(defs);
        group.setAttribute('filter', `url(#${filter.id})`);
        group.style.opacity = '1';
      }
      /* Measure a child of the camera: Firefox's matrix for a nested <svg>
         omits its own viewBox transform. The empty layer has no painted ink. */
      viewport.append(group);
      const inverse = group.getScreenCTM().inverse();
      group.remove();
      const place = (copy, original) => {
        const transform = inverse.multiply(original.getScreenCTM());
        copy.setAttribute('transform', `matrix(${transform.a} ${transform.b} ${transform.c} ${transform.d} ${transform.e} ${transform.f})`);
        group.append(copy);
      };
      /* Authored Typst drawings expose sampled hit regions rather than native
         carriers. Preserve their painted geometry, including custom glyphs. */
      if (svg.dataset.linnetRenderer !== 'native') {
        for (const item of targets) {
          const detail = readDetail(item);
          const node = item.dataset.linnetKind === 'node';
          if (node ? !included.node.has(Number(item.dataset.linnetId))
            : !included.edge.has(detail.edge) && !included.halfedge.has(detail['half-edge'])) continue;
          for (const rect of item.querySelectorAll('rect')) {
            const copy = rect.cloneNode(false);
            copy.setAttribute('fill', 'currentColor');
            copy.setAttribute('rx', Math.min(rect.width.baseVal.value, rect.height.baseVal.value) / 2);
            place(copy, rect);
          }
        }
        return group;
      }
      for (const carrier of carriers) {
        const detail = readDetail(carrier);
        if (!included.edge.has(detail.edge) && !included.halfedge.has(detail['half-edge'])) continue;
        const original = carrier.querySelector('path');
        const path = svgElement('path');
        let d = original.getAttribute('d');
        const node = nodeShapes.get(detail.node);
        if (node && included.node.has(detail.node)) {
          /* Join selected vertices to their incident halves even when labels
             reserved a larger vertex disc in the original drawing. */
          const center = new DOMPoint(node.cx.baseVal.value, node.cy.baseVal.value)
            .matrixTransform(original.getScreenCTM().inverse().multiply(node.getScreenCTM()));
          d = detail.flow === 'source' ? `M${center.x} ${center.y} L${d.slice(1)}` : `${d} L${center.x} ${center.y}`;
        }
        path.setAttribute('d', d);
        path.setAttribute('fill', 'none');
        path.setAttribute('stroke', 'currentColor');
        path.setAttribute('stroke-width', width);
        /* Half-edge membership ends exactly at the cut, including narrow gaps. */
        path.setAttribute('stroke-linecap', 'butt');
        path.setAttribute('stroke-linejoin', 'round');
        path.dataset.linnetShadeHalfedge = detail['half-edge'];
        place(path, original);
      }
      for (const id of included.node) {
        const node = nodeShapes.get(id);
        if (!node) continue;
        const copy = node.cloneNode(false);
        copy.removeAttribute('data-linnet-node');
        copy.setAttribute('r', node.r.baseVal.value + padding);
        copy.setAttribute('fill', 'currentColor');
        copy.setAttribute('stroke', 'none');
        copy.dataset.linnetShadeNode = id;
        place(copy, node);
      }
      return group;
    };
    const highlightEdge = (target, active) => {
      const kind = target.dataset.linnetKind;
      if (kind === 'node') return;
      const id = Number(target.dataset.linnetId);
      const key = `${kind}:${id}`;
      let group = edgeHighlights.get(key);
      if (!group) {
        group = svg.linnetShade(kind === 'edge' ? { edges: [id] } : { half_edges: [id] });
        viewport.append(group);
        edgeHighlights.set(key, group);
      }
      group.toggleAttribute('data-selected', selected[kind].has(id));
      group.style.display = active || selected[kind].has(id) ? '' : 'none';
    };
    const graphPoint = event => new DOMPoint(event.clientX, event.clientY).matrixTransform(viewport.getScreenCTM().inverse());
    const inGraph = event => event.target === panSurface || viewport.contains(event.target);
    const graphContent = event => inGraph(event)
      && !event.target.closest('button, input, select, textarea, [contenteditable], [role=button]');
    /* Native mouse focus otherwise overrides the camera focus from pointerdown.
       Keep pointer capture and clicks intact; controls retain their defaults. */
    svg.addEventListener('mousedown', event => {
      if (graphContent(event)) event.preventDefault();
    });
    svg.addEventListener('wheel', event => {
      if (!inGraph(event)) return;
      if (!event.ctrlKey && !event.metaKey) return;
      event.preventDefault();
      const unit = event.deltaMode === 1 ? 16 : event.deltaMode === 2 ? viewport.height.baseVal.value : 1;
      const delta = Math.max(-100, Math.min(100, event.deltaY * unit));
      zoom(Math.exp(-delta * .001), graphPoint(event));
    }, { passive: false });
    let pointer;
    svg.addEventListener('pointerdown', event => {
      if (event.button !== 0 || !inGraph(event)) return;
      if (graphContent(event)) viewport.focus({preventScroll:true});
      pointer = { id: event.pointerId, x: event.clientX, y: event.clientY, camera: { ...camera }, matrix: viewport.getScreenCTM().inverse() };
      suppressClick = false;
    });
    svg.addEventListener('pointermove', event => {
      if (hoverDismissed) {
        hoverDismissed = false;
        const target = targetOf(event);
        if (!pinned && target) show(target, event);
      }
      if (!pinned && panel.isConnected && inspected) {
        rememberAnchor(inspected, event);
        schedulePopupPosition();
      }
      if (!pointer || pointer.id !== event.pointerId) return;
      if (!(event.buttons & 1)) { endPan(event); return; }
      const dx = event.clientX - pointer.x, dy = event.clientY - pointer.y;
      if (!dragging && Math.hypot(dx, dy) < 4) return;
      dragging = true;
      fitted = false;
      viewport.setPointerCapture(event.pointerId);
      viewport.classList.add('linnet-panning');
      camera.x = pointer.camera.x - dx * pointer.matrix.a - dy * pointer.matrix.c;
      camera.y = pointer.camera.y - dx * pointer.matrix.b - dy * pointer.matrix.d;
      paintCamera();
    });
    const endPan = event => {
      if (!pointer || pointer.id !== event.pointerId) return;
      suppressClick = dragging;
      dragging = false;
      pointer = null;
      viewport.classList.remove('linnet-panning');
      if (viewport.hasPointerCapture(event.pointerId)) viewport.releasePointerCapture(event.pointerId);
    };
    svg.addEventListener('pointerup', endPan);
    svg.addEventListener('pointercancel', endPan);
    viewport.addEventListener('lostpointercapture', endPan);
    viewport.addEventListener('keydown', event => {
      if (event.key === '+' || event.key === '=') zoom(1.05);
      else if (event.key === '-') zoom(1 / 1.05);
      else if (event.key === '0') reset();
      else if (['ArrowLeft', 'ArrowRight', 'ArrowUp', 'ArrowDown'].includes(event.key)) {
        fitted = false;
        camera.x += (event.key === 'ArrowLeft' ? -1 : event.key === 'ArrowRight' ? 1 : 0) * camera.width / 10;
        camera.y += (event.key === 'ArrowUp' ? -1 : event.key === 'ArrowDown' ? 1 : 0) * camera.height / 10;
        paintCamera();
      } else return;
      event.preventDefault();
    });
    /* Domain controls also live inside the viewport. Cancel a drag's click
       before it reaches their handlers, not just the built-in inspector. */
    svg.addEventListener('click', event => {
      if (suppressClick) { suppressClick = false; event.stopImmediatePropagation(); }
    }, true);
    svg.addEventListener('click', event => {
      const target = targetOf(event);
      if (target) { activate(target, event); highlightEdge(target, target.hasAttribute('data-linnet-active')); }
      else if (inGraph(event)) {
        if (pinned) close(event);
        if (selected.node.size + selected.edge.size + selected.halfedge.size > 0 || activeCut) clearSelectionBar();
      }
    });
    svg.addEventListener('keydown', event => {
      if (event.key === 'Escape') {
        if (pinned) {
          if (inspected) inspected.focus();
          close(event);
          return;
        }
        if (selected.node.size + selected.edge.size + selected.halfedge.size > 0 || activeCut) {
          clearSelectionBar();
          return;
        }
        if (inspected) inspected.focus();
        close(event);
      }
      const target = targetOf(event);
      if (target && (event.key === 'Enter' || event.key === ' ')) {
        activate(target, event);
        highlightEdge(target, target.hasAttribute('data-linnet-active'));
      }
    });
    for (const [name, active] of [['pointerover', true], ['pointerout', false], ['focusin', true], ['focusout', false]]) {
      svg.addEventListener(name, event => {
        const target = targetOf(event);
        if (!target || dragging) return;
        const related = event.relatedTarget?.closest?.('[data-linnet-kind]');
        if (related && svg.contains(related) && related.dataset.linnetKind === target.dataset.linnetKind && related.dataset.linnetId === target.dataset.linnetId) return;
        if (!pinned) {
          if (name === 'focusin') hoverDismissed = false;
          if (active && !hoverDismissed) show(target, event);
          else if (!active) close();
        }
        highlightEdge(target, active);
        for (const item of targets) {
          if (item.dataset.linnetKind === target.dataset.linnetKind && item.dataset.linnetId === target.dataset.linnetId) {
            item.toggleAttribute('data-linnet-active', active);
          }
        }
      });
    }
  }
})();
