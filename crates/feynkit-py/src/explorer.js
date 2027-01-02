/* Presentation only. Rust indexes, filters, pages and draws the collection; this module
   sends the complete browser state with every request and shows the view it gets back.
   Text reaches the page through textContent. Native drawings and formulas are parsed in
   an inert document, and only allowlisted elements and attributes are imported. */
const SEARCH_DELAY_MS = 180;
const TERM_DELAY_MS = 150;
const SILENCE_MS = 15000;
const STAGE_HEIGHT = 250;
const MAX_ENLARGEMENT = 1.7;
const PIXELS_PER_POINT = 4 / 3;
const THUMBNAILS = 200;
const TERMS = 20;

const SORTS = [['dressings', 'Dressings ↓'], ['index', 'Index'], ['aut', '|Aut| ↓']];
const HINT = 'Search #42, #S12, a name, a particle or aut>=4';
const WEIGHT_TITLE = 'Sign and symmetry weight';

function h(doc, tag, properties = {}, ...children) {
  const element = doc.createElement(tag);
  for (const [key, value] of Object.entries(properties)) {
    if (value === null || value === undefined) continue;
    if (key === 'onclick') element.addEventListener('click', value);
    else element.setAttribute(key, value);
  }
  element.append(...children.filter(child => child !== null && child !== undefined));
  return element;
}

const SVG = 'http://www.w3.org/2000/svg';
const MATHML = 'http://www.w3.org/1998/Math/MathML';
const XHTML = 'http://www.w3.org/1999/xhtml';

function sidebarIcon(doc) {
  const ns = (tag, attrs) => {
    const node = doc.createElementNS(SVG, tag);
    for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
    return node;
  };
  const svg = ns('svg', {
    viewBox: '0 0 16 16', fill: 'none', stroke: 'currentColor',
    'stroke-width': '1.5', 'aria-hidden': 'true', focusable: 'false',
  });
  svg.append(
    ns('rect', { x: '1.5', y: '2.5', width: '13', height: '11', rx: '2' }),
    ns('line', { x1: '6', y1: '2.5', x2: '6', y2: '13.5' }),
  );
  return svg;
}

/* Safe MathML for one quadratic propagator (q² − m²), constructed purely via DOM APIs. */
function propagatorMath(doc, prop) {
  const m = (tag, ...children) => {
    const node = doc.createElementNS(MATHML, tag);
    for (const child of children) {
      if (typeof child === 'string') node.textContent = child;
      else if (child) node.append(child);
    }
    return node;
  };
  const terms = [];
  for (const [head, coeffs] of [['k', prop.loops || []], ['p', prop.externals || []]]) {
    for (let i = 0; i < coeffs.length; i += 1) {
      const coeff = coeffs[i];
      if (!coeff) continue;
      terms.push({ head, index: i, coeff });
    }
  }
  const math = m('math');
  const qNode = (() => {
    if (!terms.length) return m('msup', m('mn', '0'), m('mn', '2'));
    if (terms.length === 1 && terms[0].coeff === 1) {
      return m('msubsup', m('mi', terms[0].head), m('mn', String(terms[0].index)), m('mn', '2'));
    }
    const inner = m('mrow', m('mo', '('));
    terms.forEach((term, pos) => {
      if (term.coeff < 0) inner.append(m('mo', '−'));
      else if (pos > 0) inner.append(m('mo', '+'));
      const abs = Math.abs(term.coeff);
      if (abs !== 1) inner.append(m('mn', String(abs)));
      inner.append(m('msub', m('mi', term.head), m('mn', String(term.index))));
    });
    inner.append(m('mo', ')'));
    return m('msup', inner, m('mn', '2'));
  })();
  math.append(qNode);
  if (prop.mass) {
    math.append(m('mo', '−'), m('msup', m('mi', prop.mass), m('mn', '2')));
  }
  return math;
}
/* Everything native drawings, labels and formulas use; anything else is dropped whole. */
const ALLOWED = new Map([
  [SVG, new Set(['svg', 'g', 'path', 'line', 'rect', 'circle', 'ellipse', 'polygon', 'polyline',
    'defs', 'clipPath', 'pattern', 'marker', 'use', 'symbol', 'title', 'desc', 'style',
    'foreignObject', 'text', 'tspan', 'linearGradient', 'radialGradient', 'stop', 'mask', 'a'])],
  [MATHML, new Set(['math', 'mrow', 'mi', 'mn', 'mo', 'ms', 'msup', 'msub', 'msubsup', 'mfrac',
    'msqrt', 'mroot', 'mover', 'munder', 'munderover', 'mtable', 'mtr', 'mtd', 'mtext', 'mspace',
    'mpadded', 'mfenced', 'mstyle', 'mphantom', 'menclose', 'mmultiscripts', 'mprescripts',
    'none', 'semantics'])],
  [XHTML, new Set(['div', 'span', 'p', 'code', 'pre', 'strong', 'em', 'b', 'i', 'small', 'sub',
    'sup', 'br', 'table', 'thead', 'tbody', 'tfoot', 'tr', 'td', 'th', 'caption',
    'details', 'summary', 'section', 'figure', 'figcaption', 'ul', 'ol', 'li'])],
]);
/* Strict attribute allowlist: only known SVG/MathML/XHTML presentation attributes,
   plus `data-*` and `aria-*`, survive sanitization. */
const ALLOWED_ATTRS = new Set([
  'id', 'class', 'title', 'role', 'tabindex', 'dir', 'lang', 'style', 'space',
  'xmlns', 'viewbox', 'width', 'height', 'x', 'y', 'dx', 'dy', 'cx', 'cy', 'r', 'rx', 'ry',
  'x1', 'y1', 'x2', 'y2', 'd', 'points', 'transform', 'preserveaspectratio', 'overflow',
  'fill', 'fill-opacity', 'fill-rule', 'stroke', 'stroke-width', 'stroke-linecap',
  'stroke-linejoin', 'stroke-miterlimit', 'stroke-dasharray', 'stroke-dashoffset',
  'stroke-opacity', 'opacity', 'color', 'paint-order', 'vector-effect', 'pointer-events',
  'shape-rendering', 'text-rendering',
  'clip-path', 'clip-rule', 'clippathunits', 'mask', 'marker-start', 'marker-mid', 'marker-end',
  'markerwidth', 'markerheight', 'markerunits', 'refx', 'refy', 'orient',
  'patternunits', 'patterncontentunits', 'patterntransform',
  'gradientunits', 'gradienttransform', 'spreadmethod', 'offset', 'stop-color', 'stop-opacity',
  'font-family', 'font-size', 'font-weight', 'font-style', 'text-anchor', 'dominant-baseline',
  'alignment-baseline', 'baseline-shift', 'letter-spacing', 'white-space', 'href',
  'display', 'mathvariant', 'mathsize', 'mathcolor', 'mathbackground', 'stretchy', 'symmetric',
  'maxsize', 'minsize', 'largeop', 'movablelimits', 'accent', 'accentunder', 'lspace', 'rspace',
  'linethickness', 'fence', 'separator', 'open', 'close', 'separators', 'notation',
  'columnalign', 'rowalign', 'columnspacing', 'rowspacing', 'depth', 'scriptlevel',
  'displaystyle', 'columnspan', 'rowspan', 'colspan', 'scope', 'open',
]);
/* Attributes that may carry a URL reference (must be strictly local `#id` only). */
const LOCAL_LINKS = new Set(['href']);
const URL_BEARING = new Set([
  'fill', 'stroke', 'clip-path', 'mask', 'marker-start', 'marker-mid', 'marker-end', 'style',
]);
const SAFE_LOCAL_URL = /^#[\w:.-]+$/;
const UNSAFE_CSS =
  /\\|@import|@font-face|@charset|@namespace|javascript:|vbscript:|expression\s*\(|behavior\s*:|-moz-binding|(?:^|[^\w-])(?:-webkit-)?image-set\s*\(|(?:^|[^\w-])cross-fade\s*\(|(?:^|[^\w-])src\s*\(/i;
const CSS_URL = /url\s*\(([^)]*)\)/gi;
const SCOPED_SELECTOR =
  /^(?:\.feynkit-diagram-svg(?=$|[\s.:\[>~+])|:is\(\.dark,\[data-theme="dark"\],\[data-jp-theme-light="false"\]\)\s+\.feynkit-diagram-svg(?=$|[\s.:\[>~+])|:is\(\.light,\[data-theme="light"\],\[data-jp-theme-light="true"\]\)\s+\.feynkit-diagram-svg(?=$|[\s.:\[>~+])|svg\[data-linnet-interactive\](?=$|[\s.:\[>~+])|:where\(svg\[data-linnet-interactive\]\)(?=$|[\s.:\[>~+]))/;

function splitTopLevelCommas(selector) {
  const parts = [];
  let start = 0;
  let parens = 0;
  let brackets = 0;
  for (let i = 0; i < selector.length; i += 1) {
    const ch = selector[i];
    if (ch === '(') parens += 1;
    else if (ch === ')' && parens > 0) parens -= 1;
    else if (ch === '[') brackets += 1;
    else if (ch === ']' && brackets > 0) brackets -= 1;
    else if (ch === ',' && parens === 0 && brackets === 0) {
      parts.push(selector.slice(start, i).trim());
      start = i + 1;
    }
  }
  parts.push(selector.slice(start).trim());
  return parts.filter(Boolean);
}

function hasOnlyLocalUrls(value) {
  if (value.includes('\\')) return false;
  CSS_URL.lastIndex = 0;
  for (let match; (match = CSS_URL.exec(value));) {
    const target = match[1].trim().replace(/^['"]|['"]$/g, '').replace(/[\u0000- ]/g, '');
    if (!SAFE_LOCAL_URL.test(target)) return false;
  }
  return true;
}

function safeCssText(css) {
  if (UNSAFE_CSS.test(css) || !hasOnlyLocalUrls(css)) return false;
  /* Strip comments and reject unclosed comments or unbalanced braces. */
  const stripped = css.replace(/\/\*[\s\S]*?\*\//g, '');
  if (stripped.includes('/*')) return false;
  let depth = 0;
  let inMedia = false;
  let head = '';
  for (let i = 0; i < stripped.length; i += 1) {
    const ch = stripped[i];
    if (ch === '{') {
      const selector = head.trim();
      head = '';
      if (depth === 0 && selector.startsWith('@media')) {
        if (!/^@media\s*\(\s*prefers-color-scheme\s*:\s*(?:dark|light)\s*\)$/.test(selector)) {
          return false;
        }
        inMedia = true;
      } else if ((depth === 0 || (depth === 1 && inMedia)) && selector && !selector.startsWith('@')) {
        const parts = splitTopLevelCommas(selector);
        if (!parts.length || !parts.every(part => SCOPED_SELECTOR.test(part))) return false;
      } else {
        return false;
      }
      depth += 1;
    } else if (ch === '}') {
      if (depth === 0) return false;
      depth -= 1;
      if (depth === 0) inMedia = false;
      head = '';
    } else if (depth === 0 || (depth === 1 && inMedia)) {
      head += ch;
    }
  }
  return depth === 0;
}

function safeAttribute({ localName, value }) {
  const name = localName.toLowerCase();
  if (name.startsWith('on')) return false;
  if (!ALLOWED_ATTRS.has(name) && !name.startsWith('data-') && !name.startsWith('aria-')) {
    return false;
  }
  if (LOCAL_LINKS.has(name)) {
    return SAFE_LOCAL_URL.test(value.replace(/[\u0000- ]/g, ''));
  }
  if (name === 'style') {
    return !UNSAFE_CSS.test(value) && hasOnlyLocalUrls(value);
  }
  if (URL_BEARING.has(name)) {
    return hasOnlyLocalUrls(value);
  }
  return true;
}

/* Clean an allowlisted node of the inert document in place; false drops it. */
function scrub(node) {
  if (node.nodeType === 3) return true;
  if (node.nodeType !== 1 || !ALLOWED.get(node.namespaceURI)?.has(node.localName)) return false;
  if (node.localName === 'style' && !safeCssText(node.textContent)) return false;
  for (const attribute of [...node.attributes]) {
    if (!safeAttribute(attribute)) node.removeAttributeNode(attribute);
  }
  for (const child of [...node.childNodes]) if (!scrub(child)) child.remove();
  return true;
}

/* Native markup, parsed where nothing runs or loads, then imported node by node. */
function sanitized(doc, markup) {
  const inert = new doc.defaultView.DOMParser().parseFromString(
    `<!doctype html><html><body>${markup}</body></html>`, 'text/html');
  const fragment = doc.createDocumentFragment();
  for (const node of [...inert.body.childNodes]) {
    if (scrub(node)) fragment.append(doc.importNode(node, true));
  }
  return fragment;
}

/* Keep a Map at its most recent entries, never evicting `pinned` keys. */
function remember(map, key, value, limit, pinned = null) {
  map.delete(key);
  map.set(key, value);
  for (const oldest of [...map.keys()]) {
    if (map.size <= limit) break;
    if (oldest !== key && !pinned?.has(oldest)) map.delete(oldest);
  }
}

/* Notebooks mount widgets in shadow roots and frames; follow the rendered ancestry. */
function container(element) {
  const direct = element.assignedSlot || element.parentElement || element.getRootNode().host;
  if (direct) return direct;
  try { return element.ownerDocument.defaultView.frameElement; } catch (_) { return null; }
}

function hostTheme(root) {
  for (let element = container(root); element; element = container(element)) {
    const explicit = element.getAttribute('data-theme');
    if (explicit === 'dark' || explicit === 'light') return explicit;
    const jupyter = element.getAttribute('data-jp-theme-light');
    if (jupyter !== null) return jupyter === 'true' ? 'light' : 'dark';
    const names = element.classList;
    if (names.contains('dark') || names.contains('vscode-dark')) return 'dark';
    if (names.contains('light') || names.contains('vscode-light')) return 'light';
  }
  return null;
}

/* Native labels name a bundled font. A document needs its face once, outside any
   shadow root, whichever widget or view delivers it; explorer.css styles the labels. */
const FONTS = new WeakMap();

function hasFont(doc) {
  if (!FONTS.has(doc) && doc.querySelector('style[data-feynkit-font]')) FONTS.set(doc, true);
  return FONTS.has(doc);
}

function installFont(doc, css) {
  if (hasFont(doc)) return;
  const style = doc.createElement('style');
  style.setAttribute('data-feynkit-font', '');
  style.textContent = css;
  doc.head.append(style);
  FONTS.set(doc, true);
}

async function copyText(doc, text) {
  try {
    await doc.defaultView.navigator.clipboard.writeText(text);
    return true;
  } catch (_) {
    /* Insecure and framed notebooks have no clipboard API. */
    const area = h(doc, 'textarea', { style: 'position:fixed;opacity:0' });
    area.value = text;
    doc.body.append(area);
    area.select();
    const copied = doc.execCommand('copy');
    area.remove();
    return copied;
  }
}

class Explorer {
  constructor(model, el) {
    this.model = model;
    this.doc = el.ownerDocument;
    this.win = this.doc.defaultView;
    this.client = globalThis.crypto?.randomUUID?.() || `${Date.now()}-${Math.random()}`;
    this.serial = 0;
    /* Every contribution or integrand request has its own number; a later one discards the rest. */
    this.termSerial = 0;
    this.termAwaited = null;
    this.integrandSerial = 0;
    this.integrandAwaited = null;
    this.integrandShown = null;
    this.integrandDiagram = null;
    this.integrandOpen = false;
    this.integrandTab = 'num';
    this.collapsed = false;
    this.nav = { prev: null, next: null };
    this.synced = { selected_index: null, selected_group: null, selected_name: null };
    this.syncingModel = false;
    this.mounted = null;
    this.thumbnails = new Map();
    this.terms = new Map();
    this.integrands = new Map();
    this.state = {
      query: '', sort: 'dressings', page: 0, group: null, diagram: null,
      flavour: null, chips: 0, momenta: null,
    };
    this.build();
    el.replaceChildren(this.root);
    /* Replies are messages addressed to one view, so none is ever sent twice. */
    this.onMessage = message => this.receive(message);
    model.on('msg:custom', this.onMessage);
    this.onSelectedChange = () => this.adoptModelSelection();
    model.on('change:selected_index', this.onSelectedChange);
    /* Drawings measure their stage, so wait until the notebook has attached it. */
    const start = () => {
      if (this.disposed) return;
      if (!this.root.isConnected) { this.win.requestAnimationFrame(start); return; }
      this.watchTheme();
      this.show(model.get('initial'), true);
      this.adoptModelSelection();
    };
    start();
  }

  /* Reconcile this view with the model's live selection traits when a widget is
     redisplayed after an earlier selection or updated from Python / another view. */
  adoptModelSelection() {
    if (this.disposed || this.syncingModel) return;
    const rawIndex = this.model.get('selected_index');
    if (rawIndex === undefined) return;
    const rawGroup = this.model.get('selected_group');
    const rawName = this.model.get('selected_name');
    const nextIndex = typeof rawIndex === 'number' ? rawIndex : null;
    const nextGroup = typeof rawGroup === 'number' ? rawGroup : null;
    const nextName = typeof rawName === 'string' ? rawName : null;
    if (
      nextIndex === this.synced.selected_index &&
      nextGroup === this.synced.selected_group
    ) return;
    this.synced = {
      selected_index: nextIndex,
      selected_group: nextGroup,
      selected_name: nextName,
    };
    if (nextIndex !== null) {
      this.ask('diagram', { group: nextGroup, diagram: nextIndex });
    } else if (nextGroup !== null) {
      this.ask('diagram', { group: nextGroup, diagram: 'wireframe', flavour: null });
    }
  }

  element(tag, properties, ...children) {
    return h(this.doc, tag, properties, ...children);
  }

  button(text, onclick, properties = {}) {
    return this.element('button', { type: 'button', onclick, ...properties }, text);
  }

  build() {
    const e = this.element.bind(this);
    this.kind = e('strong', { class: 'fkx-kind' });
    this.counts = e('span', { class: 'fkx-counts' });
    this.completion = e('span', { class: 'fkx-state' });
    this.search = e('input', {
      type: 'text', placeholder: HINT, 'aria-label': HINT, spellcheck: 'false',
      autocomplete: 'off', 'data-focus': 'search',
    });
    this.clear = this.button('×', () => {
      this.search.value = '';
      this.search.focus();
      this.find();
    }, { 'aria-label': 'Clear search', hidden: '' });
    this.notice = e('span', { class: 'fkx-notice', role: 'status' });
    this.sorts = new Map(SORTS.map(([sort, label]) =>
      [sort, this.button(label, () => this.ask('sort', { sort }))]));
    this.collapseLabel = e('span', {}, 'Hide grid');
    this.collapseButton = this.button('', () => this.toggleGrid(), {
      class: 'fkx-collapse', 'aria-pressed': 'false', 'data-focus': 'collapse',
      title: 'Collapse topology grid to show graph only',
    });
    this.collapseButton.append(sidebarIcon(this.doc), this.collapseLabel);
    this.stepPrev = this.button('◀', () => {
      if (this.nav.prev !== null) this.ask('group', { group: this.nav.prev, flavour: null });
    }, { class: 'fkx-step-btn', 'aria-label': 'Previous topology', 'data-focus': 'step-prev' });
    this.stepLabel = e('span', { class: 'fkx-step-pill' });
    this.stepNext = this.button('▶', () => {
      if (this.nav.next !== null) this.ask('group', { group: this.nav.next, flavour: null });
    }, { class: 'fkx-step-btn', 'aria-label': 'Next topology', 'data-focus': 'step-next' });
    this.stepMeta = e('span', { class: 'fkx-step-meta' });
    this.stepper = e('div', { class: 'fkx-stepper', hidden: '' },
      this.stepPrev, this.stepLabel, this.stepNext, this.stepMeta);
    this.rows = e('div', { class: 'fkx-rows' });
    this.listPager = this.pager('Topology page', page => this.ask('page', { page }));
    this.title = e('strong');
    this.position = e('small');
    this.weight = e('span', { class: 'fkx-weight', title: WEIGHT_TITLE });
    this.selector = e('code');
    this.copied = e('span', {}, 'Copy');
    this.copyButton = this.button('', () => this.copy(), {
      class: 'fkx-selector', title: 'Copy this Python expression', 'data-focus': 'copy',
    });
    this.copyButton.append(this.selector, this.copied);
    /* A wireframe of a later stage has no Python expression of its own. */
    this.badge = e('span', { class: 'fkx-selector fkx-badge', hidden: '' });
    this.pills = e('div', { class: 'fkx-pills' });
    this.momenta = this.button('Momenta', () => {
      this.ask('momenta', { momenta: this.momenta.getAttribute('aria-pressed') !== 'true' });
    }, { class: 'fkx-toggle', 'data-focus': 'momenta' });
    this.stage = e('div', { class: 'fkx-stage' });
    this.term = e('div');
    this.contribution = e('details', { class: 'fkx-term' },
      e('summary', {}, 'Contribution'), this.term);
    this.integrandCaret = e('span', { 'aria-hidden': 'true' }, '▸');
    this.integrandHint = e('span', { class: 'fkx-term-hint' });
    this.integrandToggle = this.button('', () => this.toggleIntegrand(), {
      class: 'fkx-term-toggle', 'aria-expanded': 'false', 'data-focus': 'integrand-toggle',
    });
    this.integrandToggle.append(this.integrandCaret, e('span', {}, 'Integrand'), this.integrandHint);
    this.integrandTabButtons = new Map([
      ['num', this.button('Numerator', () => this.selectIntegrandTab('num'),
        { role: 'tab', 'aria-selected': 'true', 'data-focus': 'integrand-tab-num' })],
      ['den', this.button('Propagators', () => this.selectIntegrandTab('den'),
        { role: 'tab', 'aria-selected': 'false', 'data-focus': 'integrand-tab-den' })],
      ['fac', this.button('Factor', () => this.selectIntegrandTab('fac'),
        { role: 'tab', 'aria-selected': 'false', 'data-focus': 'integrand-tab-fac' })],
    ]);
    this.integrandTabs = e('div', {
      class: 'fkx-term-tabs', role: 'tablist', 'aria-label': 'Integrand sections', hidden: '',
    }, ...this.integrandTabButtons.values());
    this.integrandBody = e('div', { class: 'fkx-term-body', hidden: '' });
    this.integrandPanel = e('div', { class: 'fkx-term fkx-integrand', hidden: '' },
      e('div', { class: 'fkx-term-head' }, this.integrandToggle, this.integrandTabs),
      this.integrandBody);
    this.filters = e('div', { class: 'fkx-filters', role: 'group', 'aria-label': 'Internal particle' });
    this.chips = e('div', { class: 'fkx-chips', role: 'group', 'aria-label': 'Dressings' });
    this.chipPager = this.pager('Dressing page', chips => this.ask('chips', { chips }));
    this.detail = e('div', { class: 'fkx-detail' },
      e('div', { class: 'fkx-title' }, this.title, this.position, this.weight,
        this.copyButton, this.badge),
      this.pills, this.stage, this.contribution, this.integrandPanel,
      e('div', { class: 'fkx-drawer' }, this.filters, this.chips, this.chipPager.root));
    this.empty = e('p', { class: 'fkx-empty', hidden: '' }, 'No diagram matches this search.');
    this.body = e('div', { class: 'fkx-body' },
      e('div', { class: 'fkx-list' }, this.rows, this.listPager.root), this.detail);
    /* Own the stylesheet inside the widget root so host CSS races (e.g. a shadow-DOM
       host mounting before ModelOpen or stripping adoptedStyleSheets on ModelClose)
       never leave the explorer unstyled. */
    const css = (typeof STYLES === 'string' && STYLES) || this.model.get?.('_css') || '';
    const stylesheet = css ? e('style', { 'data-fkx-css': '' }, css) : null;
    /* The frame-owner mark keeps the drawing controls from resizing a notebook frame. */
    this.root = e('section', { class: 'fkx', 'data-linnet-frame-owner': '' },
      stylesheet,
      e('header', { class: 'fkx-head' }, this.kind, this.counts, this.completion),
      e('div', { class: 'fkx-tools' },
        e('div', { class: 'fkx-search' }, this.search, this.clear), this.notice,
        e('div', { class: 'fkx-segments', role: 'group', 'aria-label': 'Sort topologies' },
          ...this.sorts.values()),
        this.collapseButton),
      this.stepper, this.body, this.empty);

    this.search.addEventListener('input', () => {
      if (this.disposed) return;
      this.clear.hidden = !this.search.value;
      this.win.clearTimeout(this.searching);
      this.searching = this.win.setTimeout(() => this.find(), SEARCH_DELAY_MS);
    });
    this.search.addEventListener('keydown', event => {
      /* Notebooks bind plain keys to cell commands. */
      event.stopPropagation();
      if (event.key === 'Enter') this.find();
      if (event.key === 'Escape' && this.search.value) {
        event.preventDefault();
        this.search.value = '';
        this.find();
      }
    });
    this.contribution.addEventListener('toggle', () => this.requestTerm());
    this.gridArrows(this.rows);
    this.arrows(this.chips, 'ArrowLeft', 'ArrowRight');
    this.arrows(this.integrandTabs, 'ArrowLeft', 'ArrowRight');
  }

  /* 2D arrow-key navigation over the topology tile grid, following rendered columns. */
  gridArrows(group) {
    group.addEventListener('keydown', event => {
      const tracks = this.win.getComputedStyle(group).gridTemplateColumns.trim();
      const cols = tracks && tracks !== 'none'
        ? Math.max(1, tracks.split(/\s+/).length)
        : (this.body.dataset.cols === '1' ? 1 : 2);
      const step = event.key === 'ArrowRight' ? 1
        : event.key === 'ArrowLeft' ? -1
        : event.key === 'ArrowDown' ? cols
        : event.key === 'ArrowUp' ? -cols : 0;
      if (!step) return;
      const buttons = [...group.querySelectorAll('button')];
      const target = buttons[buttons.indexOf(event.target) + step];
      if (!target) return;
      event.preventDefault();
      event.stopPropagation();
      target.focus();
    });
  }

  toggleGrid(force) {
    const active = this.root.getRootNode().activeElement;
    const fromStepper = Boolean(active && this.stepper.contains(active));
    this.collapsed = typeof force === 'boolean' ? force : !this.collapsed;
    this.applyCollapsed(!this.body.hidden);
    if (fromStepper && this.stepper.hidden && !this.collapseButton.hidden) {
      this.collapseButton.focus();
    }
  }

  applyCollapsed(hasSelection) {
    const collapsed = this.collapsed && hasSelection;
    this.body.dataset.collapsed = String(collapsed);
    this.collapseButton.setAttribute('aria-pressed', String(collapsed));
    this.collapseLabel.textContent = collapsed ? 'Show grid' : 'Hide grid';
    this.collapseButton.title = collapsed
      ? 'Show the topology grid beside the graph'
      : 'Collapse topology grid to show graph only';
    this.stepper.hidden = !collapsed;
  }

  toggleIntegrand() {
    this.integrandOpen = !this.integrandOpen;
    this.syncIntegrandChrome();
    this.requestIntegrand();
  }

  selectIntegrandTab(tab) {
    this.integrandTab = tab;
    for (const [key, button] of this.integrandTabButtons) {
      button.setAttribute('aria-selected', String(key === tab));
    }
    this.renderIntegrand();
  }

  syncIntegrandChrome() {
    this.integrandToggle.setAttribute('aria-expanded', String(this.integrandOpen));
    this.integrandCaret.textContent = this.integrandOpen ? '▾' : '▸';
    this.integrandHint.hidden = this.integrandOpen;
    this.integrandTabs.hidden = !this.integrandOpen;
    this.integrandBody.hidden = !this.integrandOpen;
  }

  /* Arrow keys move between sibling buttons; Enter or Space selects as usual. */
  arrows(group, previous, next) {
    group.addEventListener('keydown', event => {
      const step = event.key === next ? 1 : event.key === previous ? -1 : 0;
      if (!step) return;
      const buttons = [...group.querySelectorAll('button')];
      const target = buttons[buttons.indexOf(event.target) + step];
      if (!target) return;
      event.preventDefault();
      event.stopPropagation();
      target.focus();
    });
  }

  pager(label, go) {
    const range = this.element('span');
    const total = this.element('span');
    const input = this.element('input', {
      type: 'text', inputmode: 'numeric', 'aria-label': label, 'data-focus': `${label} number`,
    });
    let page = 0;
    let pages = 1;
    /* Pages are numbered from zero here and from one on screen; nothing precedes the first. */
    const open = target => go(Math.min(pages - 1, Math.max(0, target)));
    const previous = this.button('◀', () => open(page - 1),
      { 'aria-label': `Previous ${label.toLowerCase()}`, 'data-focus': `${label} previous` });
    const next = this.button('▶', () => open(page + 1),
      { 'aria-label': `Next ${label.toLowerCase()}`, 'data-focus': `${label} next` });
    const jump = () => {
      const wanted = Number.parseInt(input.value.replace(/[,\s]/g, ''), 10);
      const target = Math.min(pages, Math.max(1, Number.isNaN(wanted) ? page + 1 : wanted)) - 1;
      input.value = String(target + 1);
      if (target !== page) open(target);
    };
    input.addEventListener('change', jump);
    input.addEventListener('keydown', event => {
      event.stopPropagation();
      if (event.key === 'Enter') jump();
    });
    const number = this.element('span', { class: 'fkx-page' }, input, total);
    const root = this.element('div', { class: 'fkx-pager' }, previous, range, next, number);
    return {
      root,
      update: list => {
        pages = Math.max(1, list.pages);
        page = Math.min(pages - 1, Math.max(0, list.page));
        range.textContent = list.range;
        input.value = String(page + 1);
        total.textContent = ` / ${pages.toLocaleString('en-US')}`;
        previous.disabled = page === 0;
        next.disabled = page >= pages - 1;
        for (const part of [previous, next, number]) part.hidden = pages <= 1;
      },
    };
  }

  watchTheme() {
    const apply = () => {
      const theme = hostTheme(this.root);
      if (theme) this.root.setAttribute('data-theme', theme);
      else this.root.removeAttribute('data-theme');
    };
    this.themes = new this.win.MutationObserver(apply);
    for (let element = container(this.root); element; element = container(element)) {
      this.themes.observe(element,
        { attributes: true, attributeFilter: ['class', 'data-theme', 'data-jp-theme-light'] });
    }
    apply();
  }

  find() {
    if (this.disposed) return;
    this.win.clearTimeout(this.searching);
    this.clear.hidden = !this.search.value;
    this.ask('search', { query: this.search.value });
  }

  ask(event, changes) {
    if (this.disposed) return;
    Object.assign(this.state, changes);
    this.state.page = Math.max(0, this.state.page || 0);
    this.state.chips = Math.max(0, this.state.chips || 0);
    this.serial += 1;
    this.detail.setAttribute('aria-busy', 'true');
    this.win.clearTimeout(this.silence);
    this.silence = this.win.setTimeout(() => {
      this.notice.textContent = 'Waiting for the Python kernel…';
    }, SILENCE_MS);
    this.model.send({
      action: 'view', client: this.client, id: this.serial, event, ...this.state,
      stage: this.mounted, thumbnails: [...this.thumbnails.keys()],
    });
  }

  receive(message) {
    if (this.disposed || !message) return;
    if (message.channel === 'font') {
      if (typeof message.css === 'string') installFont(this.doc, message.css);
      return;
    }
    if (message.client !== this.client) return;
    if (message.channel === 'view' && message.id === this.serial && message.id !== this.answered) {
      this.answered = message.id;
      this.win.clearTimeout(this.silence);
      this.detail.removeAttribute('aria-busy');
      if (message.error) this.notice.textContent = message.error;
      else this.show(message.payload);
    }
    const awaited = this.termAwaited;
    if (message.channel === 'term' && awaited && message.id === awaited.id) {
      this.termAwaited = null;
      this.termShown = awaited.diagram;
      if (message.error) this.term.textContent = message.error;
      else {
        const { html } = message.payload;
        remember(this.terms, awaited.diagram, html, TERMS);
        this.term.replaceChildren(sanitized(this.doc, html));
      }
    }
    const awaitedIntegrand = this.integrandAwaited;
    if (message.channel === 'integrand' && awaitedIntegrand && message.id === awaitedIntegrand.id) {
      this.integrandAwaited = null;
      this.integrandShown = awaitedIntegrand.diagram;
      if (message.error) {
        this.integrandBody.replaceChildren(
          this.element('p', { class: 'fkx-term-status' }, message.error));
      } else {
        remember(this.integrands, awaitedIntegrand.diagram, message.payload, TERMS);
        this.renderIntegrand();
      }
    }
  }

  show(view, isInitial = false) {
    if (!view?.list) return;
    const focused = this.root.getRootNode().activeElement?.getAttribute?.('data-focus');
    this.kind.textContent = view.title;
    this.kind.title = view.stage;
    this.counts.textContent = view.counts.join(' · ');
    this.completion.dataset.complete = String(view.completed);
    this.completion.textContent = view.completed ? 'completed' : 'cancelled';
    this.notice.textContent = view.query.notice || view.query.matched || '';
    for (const [sort, button] of this.sorts) button.setAttribute('aria-pressed', String(sort === view.sort));
    /* The server omitted the thumbnails this view reported holding: resolve every visible
       one before new arrivals may evict anything, and never evict a visible one. */
    const { rows } = view.list;
    const visible = new Set(rows.map(row => row.group));
    const drawings = new Map(rows.map(row =>
      [row.group, row.thumbnail ?? this.thumbnails.get(row.group)]));
    for (const row of rows) {
      if (row.thumbnail) remember(this.thumbnails, row.group, row.thumbnail, THUMBNAILS, visible);
    }
    const totalGroups = view.list.total ?? rows.length;
    this.body.dataset.cols = totalGroups <= 4 ? '1' : '2';
    this.rows.replaceChildren(...rows.map(row => this.row(row, drawings.get(row.group))));
    this.listPager.update(view.list);
    this.nav = {
      prev: view.list.prev_group ?? null,
      next: view.list.next_group ?? null,
    };
    this.stepPrev.disabled = this.nav.prev === null;
    this.stepNext.disabled = this.nav.next === null;
    const activeGroup = view.list.active_group;
    if (activeGroup) {
      this.stepLabel.textContent = activeGroup.label;
      const parts = [];
      if (typeof view.list.position === 'number' && totalGroups > 0) {
        parts.push(`${(view.list.position + 1).toLocaleString('en-US')} / ${totalGroups.toLocaleString('en-US')}`);
      }
      if (activeGroup.meta) parts.push(activeGroup.meta);
      if (activeGroup.count_label) parts.push(activeGroup.count_label);
      this.stepMeta.textContent = parts.join(' · ');
    }
    const { selection, drawer } = view;
    this.body.hidden = !selection;
    this.empty.hidden = !!selection;
    if (!selection) {
      this.empty.textContent = this.search.value.trim()
        ? 'No diagram matches this search.'
        : 'No diagrams retained.';
    }
    this.collapseButton.hidden = !selection;
    this.applyCollapsed(!!selection);
    Object.assign(this.state, { page: view.list.page });
    if (selection) {
      this.showSelection(selection);
      this.showDrawer(drawer);
    } else this.clearSelection();
    this.syncSelection(selection, isInitial);
    if (focused) {
      const target = this.root.querySelector(`[data-focus="${this.win.CSS.escape(focused)}"]`);
      if (target && !target.disabled && !target.hidden) target.focus();
      else if (focused === 'step-prev' || focused === 'step-next') {
        const fallback = !this.stepNext.disabled ? this.stepNext
          : !this.stepPrev.disabled ? this.stepPrev : this.collapseButton;
        if (!fallback.hidden) fallback.focus();
      }
    }
  }

  /* Sync the active selection back to Python so reactive notebook cells re-run
     only when the chosen diagram or topology actually changes. */
  syncSelection(selection, isInitial) {
    const nextIndex = typeof selection?.diagram === 'number' ? selection.diagram : null;
    const nextGroup = typeof selection?.group === 'number' ? selection.group : null;
    const nextName = nextIndex !== null && typeof selection?.title === 'string'
      ? selection.title : null;
    const next = {
      selected_index: nextIndex,
      selected_group: nextGroup,
      selected_name: nextName,
    };
    if (isInitial) {
      this.synced = next;
      return;
    }
    if (
      this.synced.selected_index === next.selected_index &&
      this.synced.selected_group === next.selected_group &&
      this.synced.selected_name === next.selected_name
    ) return;
    this.synced = next;
    if (typeof this.model.set === 'function' && typeof this.model.save_changes === 'function') {
      /* Trait writes emit change events synchronously; ignore our own writes so a
         half-updated selection is never adopted back as a new request. */
      this.syncingModel = true;
      try {
        this.model.set('selected_group', next.selected_group);
        this.model.set('selected_name', next.selected_name);
        this.model.set('selected_index', next.selected_index);
        this.model.save_changes();
      } finally {
        this.syncingModel = false;
      }
    }
  }

  /* Nothing matches: no drawing stays mounted and no contribution or integrand may still arrive. */
  clearSelection() {
    this.stage.replaceChildren();
    this.mounted = null;
    this.contribution.hidden = true;
    this.term.replaceChildren();
    this.termDiagram = null;
    this.win.clearTimeout(this.evaluating);
    this.termSerial += 1;
    this.termAwaited = null;
    this.termShown = null;
    this.integrandPanel.hidden = true;
    this.integrandBody.replaceChildren();
    this.integrandDiagram = null;
    this.win.clearTimeout(this.integrandTimer);
    this.integrandSerial += 1;
    this.integrandAwaited = null;
    this.integrandShown = null;
  }

  row(row, thumbnail) {
    const drawing = this.element('span', { class: 'fkx-thumb' });
    if (thumbnail) drawing.append(sanitized(this.doc, thumbnail));
    const share = this.element('i');
    share.style.width = `${100 * row.fraction}%`;
    const tooltip = `${row.label} · ${row.meta} · ${row.count}`;
    const button = this.element('button', {
      type: 'button', class: 'fkx-tile', title: tooltip, 'data-focus': `row ${row.group}`,
      'aria-current': row.active ? 'true' : null,
      onclick: () => this.ask('group', { group: row.group, flavour: null }),
    },
    this.element('span', { class: 'fkx-tile-top' },
      this.element('strong', {}, row.label),
      this.element('span', { class: 'fkx-count', title: 'Dressings' }, row.count)),
    drawing,
    this.element('span', { class: 'fkx-tile-foot' },
      this.element('span', { class: 'fkx-tile-meta' }, row.compact_meta || row.meta),
      this.element('span', { class: 'fkx-bar' }, share)));
    return button;
  }

  showSelection(selection) {
    this.state.group = selection.group;
    this.state.diagram = selection.diagram ?? 'wireframe';
    this.title.textContent = selection.title;
    this.position.textContent = selection.position || '';
    this.weight.hidden = !selection.weight;
    this.weight.textContent = selection.weight || '';
    this.weight.title = selection.weight_title || WEIGHT_TITLE;
    this.copyButton.hidden = !selection.selector;
    this.selector.textContent = selection.selector || '';
    this.copied.textContent = 'Copy';
    this.badge.hidden = !selection.badge;
    this.badge.textContent = selection.badge?.label || '';
    this.badge.title = selection.badge?.title || '';
    this.pills.replaceChildren(
      ...selection.pills.map(pill => this.element('span', {
        class: pill.startsWith('ID ') ? 'fkx-pill fkx-pill-mono' : 'fkx-pill',
      }, pill)),
      ...(selection.momenta === null ? [] : [this.momenta]));
    this.momenta.setAttribute('aria-pressed', String(selection.momenta === true));
    if (selection.font && !hasFont(this.doc) && !this.fontAsked) {
      this.fontAsked = true;
      this.model.send({ action: 'font' });
    }
    if (selection.failure) {
      this.mounted = null;
      this.stage.replaceChildren(this.element('p', { class: 'fkx-empty' },
        `This diagram could not be drawn: ${selection.failure}`));
    } else if (selection.svg && selection.key !== this.mounted) this.mount(selection.svg, selection.key);
    this.contribution.hidden = !selection.contribution;
    this.termDiagram = selection.contribution ? selection.diagram : null;
    this.requestTerm();
    const hasIntegrand = Boolean(selection.integrand);
    this.integrandPanel.hidden = !hasIntegrand;
    if (hasIntegrand) {
      const props = typeof selection.propagator_count === 'number' ? selection.propagator_count : 0;
      const propWord = props === 1 ? '1 propagator' : `${props} propagators`;
      this.integrandHint.textContent = props > 0
        ? `· show numerator & ${propWord}`
        : '· show numerator & factor';
      this.integrandTabButtons.get('den').textContent = `Propagators (${props})`;
      this.syncIntegrandChrome();
    }
    this.integrandDiagram = hasIntegrand ? selection.diagram : null;
    this.requestIntegrand();
  }

  mount(svg, key) {
    this.stage.replaceChildren(sanitized(this.doc, svg));
    this.mounted = key;
    const drawing = this.stage.querySelector('svg');
    if (!drawing) return;
    drawing.dataset.linnetViewportHeight = String(STAGE_HEIGHT);
    /* The controls take the authored size as 100%. Enlarge small drawings to use the
       stage first; larger ones are fitted by the controls. */
    const [width, height] = ['width', 'height'].map(side => parseFloat(drawing.getAttribute(side)));
    const room = Math.min(MAX_ENLARGEMENT, 0.9 * STAGE_HEIGHT / (height * PIXELS_PER_POINT),
      0.92 * this.stage.clientWidth / (width * PIXELS_PER_POINT));
    if (room > 1) {
      drawing.setAttribute('width', `${width * room}pt`);
      drawing.setAttribute('height', `${height * room}pt`);
    }
    try {
      new Function('document', 'window', 'ResizeObserver', 'linnetStage', CONTROLS)(
        this.doc, this.win, this.win.ResizeObserver, this.stage);
    } catch (error) {
      /* A strict content policy forbids evaluation: the drawing stays static. */
      this.win.console.warn('Diagram controls are unavailable', error);
    }
  }

  /* Contributions can be expensive, so only an open panel that settles on a diagram
     asks for one, and a later selection never waits behind skipped ones. */
  requestTerm() {
    if (this.disposed) return;
    const diagram = this.termDiagram;
    const wanted = diagram !== null && diagram !== undefined && this.contribution.open;
    /* Other updates of the same selection neither repeat nor discard its request. */
    if (wanted && (this.termAwaited?.diagram === diagram || this.termShown === diagram)) return;
    this.win.clearTimeout(this.evaluating);
    this.termSerial += 1;
    this.termAwaited = null;
    this.termShown = null;
    if (!wanted) return;
    const known = this.terms.get(diagram);
    if (known !== undefined) {
      remember(this.terms, diagram, known, TERMS);
      this.term.replaceChildren(sanitized(this.doc, known));
      this.termShown = diagram;
      return;
    }
    this.term.textContent = 'Evaluating contribution…';
    const id = this.termSerial;
    this.termAwaited = { id, diagram };
    this.evaluating = this.win.setTimeout(() => {
      this.model.send({ action: 'term', client: this.client, id, diagram });
    }, TERM_DELAY_MS);
  }

  requestIntegrand() {
    if (this.disposed) return;
    const diagram = this.integrandDiagram;
    const wanted = diagram !== null && diagram !== undefined && this.integrandOpen;
    if (wanted && (this.integrandAwaited?.diagram === diagram || this.integrandShown === diagram)) return;
    this.win.clearTimeout(this.integrandTimer);
    this.integrandSerial += 1;
    this.integrandAwaited = null;
    this.integrandShown = null;
    if (!wanted) return;
    const known = this.integrands.get(diagram);
    if (known !== undefined) {
      remember(this.integrands, diagram, known, TERMS);
      this.integrandShown = diagram;
      this.renderIntegrand();
      return;
    }
    this.integrandBody.replaceChildren(
      this.element('p', { class: 'fkx-term-status' }, 'Evaluating integrand…'));
    const id = this.integrandSerial;
    this.integrandAwaited = { id, diagram };
    this.integrandTimer = this.win.setTimeout(() => {
      this.model.send({ action: 'integrand', client: this.client, id, diagram });
    }, TERM_DELAY_MS);
  }

  renderIntegrand() {
    const diagram = this.integrandShown;
    if (diagram === null || diagram === undefined) return;
    const data = this.integrands.get(diagram);
    if (!data) return;
    if (this.integrandTab === 'num') {
      if (data.numerator_error) {
        this.integrandBody.replaceChildren(
          this.element('p', { class: 'fkx-term-status' }, data.numerator_error));
      } else {
        this.integrandBody.replaceChildren(
          this.element('div', { class: 'fkx-math-scroll' },
            sanitized(this.doc, data.numerator_html || '')));
      }
    } else if (this.integrandTab === 'den') {
      const props = data.propagators || [];
      if (!props.length) {
        this.integrandBody.replaceChildren(
          this.element('p', { class: 'fkx-term-status' }, 'No internal propagators (contact diagram).'));
        return;
      }
      const grid = this.element('div', { class: 'fkx-prop-grid' }, ...props.map(prop =>
        this.element('div', {
          class: 'fkx-prop-item',
          'data-lmb': prop.in_lmb ? 'true' : null,
          title: prop.in_lmb ? `Loop-momentum basis carrier (edge ${prop.edge})` : `Internal edge ${prop.edge}`,
        },
        this.element('span', { class: 'fkx-prop-idx' }, `e${prop.edge}`),
        this.element('span', { class: 'fkx-prop-part', title: prop.particle }, prop.particle),
        this.element('span', { class: 'fkx-prop-mom' }, propagatorMath(this.doc, prop)))));
      this.integrandBody.replaceChildren(grid);
    } else {
      const factors = data.factors || [];
      const grid = this.element('div', { class: 'fkx-factor-grid' }, ...factors.map(item =>
        this.element('div', { class: 'fkx-factor-kv' },
          this.element('span', {}, item.label),
          this.element('code', {}, item.value))));
      this.integrandBody.replaceChildren(grid);
    }
  }

  showDrawer(drawer) {
    this.state.chips = drawer.page;
    this.state.flavour = drawer.filters.find(filter => filter.active)?.flavour ?? null;
    this.filters.replaceChildren(...drawer.filters.map(filter =>
      this.button(`${filter.label} (${filter.count})`,
        () => this.ask('flavour', { flavour: filter.flavour }),
        { 'aria-pressed': String(filter.active), 'data-focus': `flavour ${filter.flavour}` })));
    this.filters.hidden = drawer.filters.length <= 2;
    const chip = (diagram, active, ...content) => this.element('button', {
      type: 'button', 'aria-pressed': String(active), 'data-focus': `chip ${diagram}`,
      onclick: () => this.ask('diagram', { diagram }),
    }, ...content);
    this.chips.replaceChildren(
      ...(drawer.wireframe === null ? [] : [chip('wireframe', drawer.wireframe, 'wireframe')]),
      ...drawer.chips.map(entry => chip(entry.diagram, entry.active,
        entry.label, this.element('span', {}, ` · ${entry.detail}`))));
    this.chipPager.update(drawer);
  }

  async copy() {
    const copied = await copyText(this.doc, this.selector.textContent);
    this.copied.textContent = copied ? 'Copied ✓' : 'Copy failed';
    this.win.clearTimeout(this.copying);
    this.copying = this.win.setTimeout(() => { this.copied.textContent = 'Copy'; }, 1400);
  }

  dispose() {
    if (this.disposed) return;
    this.disposed = true;
    for (const timer of [this.searching, this.silence, this.evaluating, this.integrandTimer, this.copying])
      this.win.clearTimeout(timer);
    this.themes?.disconnect();
    this.model.off('msg:custom', this.onMessage);
    this.model.off('change:selected_index', this.onSelectedChange);
    this.detail.removeAttribute('aria-busy');
    /* Detach the live drawing so its own observers and popups shut down cleanly.
       If the host keeps this output visible (e.g. while a cell is invalidated and
       queued to re-run), replace it with a static, listener-free snapshot. */
    const live = this.stage.querySelector('svg');
    if (live) {
      const snapshot = this.root.isConnected ? live.cloneNode(true) : null;
      this.stage.replaceChildren();
      if (snapshot) {
        for (const node of snapshot.querySelectorAll('.linnet-toolbar'))
          node.closest('foreignObject')?.remove();
        for (const node of snapshot.querySelectorAll('.linnet-pan-surface, .linnet-edge-highlight'))
          node.remove();
        for (const node of snapshot.querySelectorAll('[tabindex]'))
          node.removeAttribute('tabindex');
        for (const node of snapshot.querySelectorAll('[data-linnet-active]'))
          node.removeAttribute('data-linnet-active');
        snapshot.style.pointerEvents = 'none';
        this.stage.append(snapshot);
      }
    }
  }
}

export default {
  render({ model, el }) {
    const explorer = new Explorer(model, el);
    return () => explorer.dispose();
  },
};
