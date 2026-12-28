/* Linnet playground: a live DOT editor on top of Linnest's native layout kernel.
   The kernel (crates/linnest/src/wasm_playground.rs) solves, draws and exports; this
   script only moves its JSON frames to the page and pointer positions back. Frames
   use layout units with y pointing up. */
(() => {
  'use strict';

  const SVG = 'http://www.w3.org/2000/svg';
  const ASSETS = new URL('.', document.currentScript.src);
  /* Label size and stroke unit of Linnest's SVG export: 9px text on 13.5px units. */
  const LABEL_SIZE = 9 / 13.5;
  const MAX_FIT_SCALE = 52;
  const DRAG_THRESHOLD = 4;
  const EDIT_DELAY = 250;
  const SLIDER_DELAY = 90;
  const ROLL_SECONDS = 0.95;
  /* A caret held on an arrow key crosses graphs faster than they can be solved. */
  const CARET_DELAY = 150;
  /* The grid solves its cards a slice at a time, so that no graph stalls the page:
     the milliseconds of one animation frame it may take, and the most one card may
     take in all before it is shown unsettled. */
  const GRID_SLICE = 12;
  const CARD_LIMIT = 6000;
  /* Rendered cards kept across edits, solver changes and shapes. */
  const CARD_CACHE = 64;
  const reducedMotion = matchMedia('(prefers-reduced-motion: reduce)');

  const clamp = (value, low, high) => Math.min(high, Math.max(low, value));
  const smooth = (t) => t * t * (3 - 2 * t);
  const plural = (count, one, many) => `${count} ${count === 1 ? one : many}`;
  const escapeHTML = (text) => text.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
  const debounce = (action, delay) => {
    let timer = 0;
    const run = () => { clearTimeout(timer); timer = setTimeout(action, delay); };
    run.cancel = () => clearTimeout(timer);
    return run;
  };
  /** Disconnect an observer once the playground that owns it closes. */
  const until = (signal, observer) => {
    signal.addEventListener('abort', () => observer.disconnect(), { once: true });
    return observer;
  };

  function el(tag, attributes = {}, ...children) {
    const node = document.createElement(tag);
    for (const [name, value] of Object.entries(attributes)) {
      if (name.startsWith('on')) node.addEventListener(name.slice(2), value);
      else if (value === true) node.setAttribute(name, '');
      else if (value !== false && value != null) node.setAttribute(name, value);
    }
    node.append(...children.filter((child) => child != null));
    return node;
  }
  function svg(tag, attributes = {}, ...children) {
    const node = document.createElementNS(SVG, tag);
    for (const [name, value] of Object.entries(attributes)) node.setAttribute(name, value);
    node.append(...children);
    return node;
  }
  /* Most path data is unchanged between frames of a settled drawing. */
  function setAttribute(node, name, value) {
    if (node.getAttribute(name) !== value) node.setAttribute(name, value);
  }

  // ---------------------------------------------------------------- Kernel

  /** A mistake in the reader's input, worded for the editor. A drawing that
      fails to open still lists the graphs of its source in `outline`. */
  class InputError extends Error {
    constructor(message, outline = null) {
      super(message);
      this.outline = outline;
    }
  }
  /** The module trapped; its memory is no longer trustworthy. */
  class KernelError extends Error {}

  class Kernel {
    static async load() {
      const started = performance.now();
      const response = await fetch(new URL('linnet-playground.wasm.gz', ASSETS));
      if (!response.ok) throw new Error(`the layout engine did not load (HTTP ${response.status})`);
      let bytes = await response.arrayBuffer();
      const fetched = performance.now();
      const [first, second] = new Uint8Array(bytes);
      /* Some servers decode .gz files on the way out. */
      if (first === 0x1f && second === 0x8b) {
        const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
        bytes = await new Response(stream).arrayBuffer();
      }
      const kernel = new Kernel(await WebAssembly.compile(bytes));
      await kernel.restart();
      kernel.timing = { started, download: fetched - started, compile: performance.now() - fetched };
      return kernel;
    }

    constructor(module) {
      this.module = module;
      this.encoder = new TextEncoder();
      this.decoder = new TextDecoder();
    }

    /** Start from fresh memory. Every open drawing is gone. */
    async restart() {
      this.wasm = (await WebAssembly.instantiate(this.module, {})).exports;
    }

    call(name, ...args) {
      try {
        return this.wasm[name](...args);
      } catch (error) {
        throw new KernelError(`${name}: ${error.message}`);
      }
    }

    read(length) {
      if (length < 0) throw new KernelError('this drawing is no longer open');
      const bytes = new Uint8Array(this.wasm.memory.buffer, this.call('pg_out_ptr'), length);
      return JSON.parse(this.decoder.decode(bytes));
    }

    request(name, ...args) {
      const reply = this.read(this.call(name, ...args));
      if (!reply.ok) {
        const outline = reply.graphs ? { graphIndex: reply.graph_index, graphs: reply.graphs } : null;
        throw new InputError(reply.error, outline);
      }
      return reply;
    }

    catalog() {
      return this.read(this.call('pg_catalog'));
    }

    open(request) {
      const bytes = this.encoder.encode(JSON.stringify(request));
      const pointer = this.call('pg_alloc', bytes.length);
      new Uint8Array(this.wasm.memory.buffer, pointer, bytes.length).set(bytes);
      try {
        return this.request('pg_create', pointer, bytes.length);
      } finally {
        this.call('pg_free', pointer, bytes.length);
      }
    }
  }

  // ---------------------------------------------------------------- Editor

  /* Linnet's lexer (crates/linnet/src/parser/syntax.rs) reads every non-ASCII
     character as a letter, and `#` as a comment wherever a token can start. */
  const LETTERS = '\\w\\u0080-\\u{10ffff}';
  const COMMENT = '//[^\\n]*|/\\*(?:[\\s\\S]*?\\*/|[\\s\\S]*)';
  const STRING = '"(?:\\\\[\\s\\S]|[^"\\\\])*"?';

  const DOT_TOKENS = new RegExp([
    `(?<comment>${COMMENT}|#[^\\n]*)`,
    `(?<string>${STRING})`,
    `(?<keyword>(?<![${LETTERS}])(?:strict|graph|digraph|subgraph|node|edge)(?![${LETTERS}]))`,
    `(?<property>(?<![${LETTERS}])(?!\\d)[${LETTERS}][${LETTERS}\\-]*(?=\\s*=))`,
    '(?<operator>->|--)',
    `(?<number>-?(?<![${LETTERS}])\\d+(?:\\.\\d+)?(?![${LETTERS}]))`,
  ].join('|'), 'gu');

  function highlightDOT(source) {
    let html = '';
    let end = 0;
    for (const match of source.matchAll(DOT_TOKENS)) {
      const [kind] = Object.entries(match.groups).find(([, text]) => text !== undefined);
      html += escapeHTML(source.slice(end, match.index));
      html += `<span class="lp-${kind}">${escapeHTML(match[0])}</span>`;
      end = match.index + match[0].length;
    }
    /* A final newline needs content after it to take up a line. */
    return `${html}${escapeHTML(source.slice(end))}\n`;
  }

  // ---------------------------------------------------------------- Completions

  /* Only what the kernel reads: crates/linnest/src/svg/playground/style.rs and mod.rs,
     and linnet's DOT parser, which owns `dir` and a node's `style=invis`.
     [value, hint] pairs; colors are names from style.rs's COLOR_NAMES. */
  const COLORS = [['blue'], ['orange'], ['red'], ['green'], ['teal'], ['purple'], ['pink'], ['gold'],
    ['gray'], ['accent', 'theme accent'], ['ink', 'theme ink'], ['white', 'page surface']];
  const VALUES = {
    particle: [['gluon', 'coil'], ['photon', 'wave'], ['quark', 'solid + arrow'], ['fermion', 'solid + arrow'],
      ['electron', 'solid + arrow'], ['higgs', 'dashed'], ['scalar', 'dashed'], ['ghost', 'dotted + arrow'],
      ['W', 'zigzag'], ['Z', 'zigzag']],
    line: [['solid', 'plain line'], ['bold', 'thick line'], ['dashed', 'scalar / cut'], ['dotted', 'ghost'],
      ['wave', 'photon'], ['coil', 'gluon'], ['zigzag', 'weak boson']],
    vertex: [['invis', 'external leg sink/source']],
    shape: [['circle', 'default vertex'], ['box', 'rectangular'], ['point', 'dot'], ['none', 'label only']],
    dir: [['forward', 'source → sink'], ['back', 'sink → source'], ['none', 'undirected']],
    arrowhead: [['none', 'no flow arrow'], ['normal', 'flow arrow']],
    cut: [['R', 'final-state cut']],
    is_cut: [['1', 'seam pair 1'], ['2', 'seam pair 2'], ['3', 'seam pair 3']],
    color: COLORS,
    fillcolor: COLORS,
  };
  /* [key, hint, values or how to insert]: a value list opens right after `key=`,
     'quoted' puts the caret between quotes, 'pin' selects a position to overwrite. */
  const ATTRIBUTES = {
    edge: [['label', 'MathML or text label', 'quoted'], ['particle', 'propagator style', 'particle'],
      ['style', 'stroke pattern', 'line'], ['color', 'stroke color', 'color'], ['dir', 'arrow direction', 'dir'],
      ['arrowhead', 'flow arrow', 'arrowhead'], ['penwidth', 'stroke width (pt)'],
      ['cut', 'final-state cut group', 'cut'], ['is_cut', 'initial-state seam pair', 'is_cut'],
      ['pos', 'edge control point', 'quoted']],
    node: [['label', 'vertex label', 'quoted'], ['shape', 'vertex shape', 'shape'],
      ['style', 'invis for open legs', 'vertex'], ['fillcolor', 'vertex fill color', 'fillcolor'],
      ['color', 'vertex border color', 'color'], ['penwidth', 'border width (pt)'],
      ['pos', 'pin vertex position', 'pin']],
  };
  const KEYWORDS = [['digraph', 'directed graph'], ['graph', 'undirected graph'],
    ['subgraph', 'group of statements'], ['node', 'default vertex attributes'], ['edge', 'default edge attributes']];
  const RESERVED = new Set(['strict', 'graph', 'digraph', 'subgraph', 'node', 'edge']);

  /* A color or particle right after `=` stays one word while it still lacks the
     quotes DOT asks for: `#3d2645`, `W+`, `e-`. */
  const LOOSE_VALUE = '[^\\s"[\\]{};,=/<>#]';
  const DOT_SCAN = new RegExp([
    `(?<comment>${COMMENT}|(?<!=[ \\t]*)#[^\\n]*|#(?![0-9a-fA-F])[^\\n]*)`,
    `(?<string>${STRING})`,
    '(?<edge>->|--)',
    '(?<newline>\\n)',
    `(?<word>(?<==[ \\t]*)(?:#[0-9a-fA-F]+|${LOOSE_VALUE}+)|-?[${LETTERS}.+]+)`,
    '(?<space>[ \\t\\r\\f]+)',
    '(?<mark>[^])',
  ].join('|'), 'gu');
  const REST_OF_VALUE = new RegExp(`^${LOOSE_VALUE}*`, 'u');
  const REST_OF_WORD = new RegExp(`^[${LETTERS}.+]*`, 'u');
  const CLOSED_STRING = /^"(?:\\[\s\S]|[^"\\])*"$/;
  const BARE_ID = new RegExp(`^(?:(?!\\d)[${LETTERS}]+|-?(?:\\d+(?:\\.\\d*)?|\\.\\d+))$`, 'u');

  const isBare = (text) => BARE_ID.test(text) && !RESERVED.has(text.toLowerCase());
  const escapeDOT = (text) => text.replace(/["\\]/g, '\\$&');
  const quoteDOT = (text) => (isBare(text) ? text : `"${escapeDOT(text)}"`);
  /** The identifier a word or string token spells. */
  const idOf = ({ kind, text }) => (kind !== 'string' ? text
    : text.replace(/^"|"$/g, '').replace(/\\(["\\\n])/g, (_, char) => (char === '\n' ? '' : char)));

  /** The end of the HTML string `<…>` at `start`, whose angle brackets nest as in
      Linnet's lexer, or the end of `source` while it is unclosed. */
  function htmlEnd(source, start) {
    let depth = 0;
    for (let index = start; index < source.length; index += 1) {
      if (source[index] === '<') depth += 1;
      else if (source[index] === '>' && --depth === 0) return index + 1;
    }
    return source.length;
  }

  /** The tokens of `source`. Like Linnet's lexer, a `<` where a token can start opens
      an HTML string, one `html` token whatever braces or quotes it holds. A `#color`
      after `=` is a value to complete, unless `strictComments` asks for Linnet's
      reading, in which every `#` comments out the rest of its line. */
  function* dotTokens(source, { strictComments = false } = {}) {
    const scan = new RegExp(DOT_SCAN);
    for (let match = scan.exec(source); match; match = scan.exec(source)) {
      const [kind] = Object.entries(match.groups).find(([, text]) => text !== undefined);
      const { index } = match;
      let end = index + match[0].length;
      if (kind === 'mark' && match[0] === '<') {
        end = htmlEnd(source, index);
        scan.lastIndex = end;
        yield { kind: 'html', text: source.slice(index, end), index, end };
      } else if (strictComments && kind === 'word' && match[0].startsWith('#')) {
        const newline = source.indexOf('\n', index);
        end = newline < 0 ? source.length : newline;
        scan.lastIndex = end;
        yield { kind: 'comment', text: source.slice(index, end), index, end };
      } else yield { kind, text: match[0], index, end };
    }
  }

  const isId = (token) => token?.kind === 'word' || token?.kind === 'string' || token?.kind === 'html';
  /** Whether a graph name or body follows: `digraph`, `subgraph` and the like. */
  const isHeader = (token) => token?.kind === 'word' && /^(?:strict|graph|digraph|subgraph)$/i.test(token.text);
  /** Whether the statement goes on after `token`, even on another line. */
  const isJoint = (token) => token?.kind === 'edge' || token?.text === ':' || token?.text === '=' || isHeader(token);

  /** Which attributes a statement's lists hold; none for the graph's own. */
  function scopeOf({ first, edge }) {
    if (first === 'graph') return null;
    return edge || first === 'edge' ? 'edge' : 'node';
  }

  /** Follow the statements of `source`, which may stop anywhere: the state at its end,
      with the vertex names and attribute values on the way. As in the parser, line
      breaks mean nothing: an identifier that nothing joins to its statement starts
      the next one. */
  function scanDOT(source) {
    const fresh = () => ({ first: null, edge: false, size: 0, keys: new Set() });
    /* Statements around the current one, whose `{ … }` groups are still open. */
    const outer = [];
    const state = { statement: fresh(), list: false, broke: false, last: null, recent: [], names: [], values: [] };
    for (const token of dotTokens(source)) {
      state.last = token;
      if (token.kind === 'space' || token.kind === 'comment') continue;
      if (token.kind === 'newline') { state.broke = true; continue; }
      const { kind, text } = token;
      const [prior, prev] = [state.recent.at(-2), state.recent.at(-1)];
      state.recent.push(token);
      state.broke = false;
      if (state.list) {
        if (text === ']') state.list = false;
        else if (text === '=' && isId(prev)) state.statement.keys.add(idOf(prev));
        else if (isId(token) && prev.text === '=' && isId(prior)) {
          state.values.push({ scope: scopeOf(state.statement), key: idOf(prior), value: idOf(token) });
        }
      } else if (text === '[') state.list = true;
      else if (text === ';') state.statement = fresh();
      else if (text === '}') {
        /* A closed group is an operand of the statement around it; a closed graph is not. */
        const around = outer.pop();
        state.statement = around && !/^(?:strict|graph|digraph)$/.test(around.first) ? around : fresh();
      } else {
        const joined = isJoint(prev) || (text === '{' && isId(prev) && isHeader(prior));
        if ((isId(token) || text === '{') && !joined) state.statement = fresh();
        const { statement } = state;
        if (!statement.size) statement.first = kind === 'word' ? text.toLowerCase() : text;
        statement.edge ||= kind === 'edge';
        statement.size += 1;
        if (text === '{') {
          outer.push(statement);
          state.statement = fresh();
        } else if (kind === 'word' && isBare(text) && (!joined || prev.kind === 'edge')) state.names.push(text);
        /* `rankdir=LR` sets a graph attribute. */
        else if (text === '=' && state.names.at(-1) === prev?.text) state.names.pop();
      }
    }
    return state;
  }

  /* Blanks and comments after a graph's closing brace, up to its line's end. */
  const GRAPH_TAIL = /(?:[ \t\r\f]+|(?:\/\/|#)[^\n]*|\/\*(?:(?!\*\/)[^\n])*(?:\*\/)?)*\n?/y;

  /** Every closed top-level graph of `source`: its extent [start, end) from the end
      of the graph before, where its header starts, its first and last lines,
      counted from 1, and `reach`, its end with the rest of its closing line. Its
      braces are those Linnet reads, outside every comment, string and HTML label. */
  function graphSpans(source) {
    const spans = [];
    let depth = 0;
    let start = 0;
    let headerStart = -1;
    for (const { kind, text, index, end } of dotTokens(source, { strictComments: true })) {
      if (!depth && headerStart < 0 && kind !== 'space' && kind !== 'newline' && kind !== 'comment') headerStart = index;
      if (kind !== 'mark') continue;
      if (text === '{') depth += 1;
      else if (text === '}' && depth > 0 && --depth === 0) {
        spans.push({ start, end, headerStart });
        start = end;
        headerStart = -1;
      }
    }
    let line = 1;
    let at = 0;
    const lineOf = (offset) => {
      for (; at < offset; at += 1) if (source.charCodeAt(at) === 10) line += 1;
      return line;
    };
    for (const span of spans) {
      span.line = lineOf(span.headerStart);
      span.endLine = lineOf(span.end - 1);
      GRAPH_TAIL.lastIndex = span.end;
      GRAPH_TAIL.test(source);
      span.reach = GRAPH_TAIL.lastIndex;
    }
    return spans;
  }

  /** Which of `spans` holds `caret`: a caret at the end of a graph's closing line
      is still in it, and text after the last graph belongs to it. */
  function graphAt(spans, caret) {
    const index = spans.findIndex(({ reach }) => reach > caret);
    return index < 0 ? spans.length - 1 : index;
  }

  /** Whether `source` pairs two edges under the same `is_cut` value, so that a
      graph not yet drawn may roll up into an annulus. */
  function setsCut(source) {
    const seen = new Set();
    let expect = 0;
    for (const token of dotTokens(source, { strictComments: true })) {
      if (['space', 'newline', 'comment'].includes(token.kind)) continue;
      if (expect === 2) {
        if (isId(token)) {
          const value = idOf(token).trim();
          if (value && seen.has(value)) return true;
          if (value) seen.add(value);
        }
        expect = 0;
      } else if (expect === 1 && token.text === '=') {
        expect = 2;
      } else {
        expect = isId(token) && idOf(token) === 'is_cut' ? 1 : 0;
      }
    }
    return false;
  }

  /** The extent [start, end) of the top-level graph around `caret`, so that a
      source with several graphs completes each from its own names and values. */
  function graphSpan(source, caret) {
    const spans = graphSpans(source);
    const span = spans.find(({ end }) => end > caret);
    return span ? [span.start, span.end] : [spans.at(-1)?.end ?? 0, source.length];
  }

  /** What the caret at `caret` can complete: an attribute key or value, or a vertex.
      [from, to) is the text to replace, and `others` the caret's graph without it. */
  function dotContext(source, caret) {
    /* Only the caret's graph is scanned, so that an earlier graph the permissive
       tokens read differently from Linnet cannot leak into it. */
    const [start, end] = graphSpan(source, caret);
    const { statement, list, broke, last, recent } = scanDOT(source.slice(start, caret));
    /* Of the scanned tokens, only the last one's offsets are used: make them absolute. */
    const current = last && last.end + start === caret
      ? { ...last, index: last.index + start, end: caret } : null;
    if (current?.kind === 'comment' && !/^\/\*[\s\S]*\*\/$/.test(current.text)) return null;
    if (current?.kind === 'html') return null;
    const scope = scopeOf(statement);
    if (list && !scope) return null;
    const after = source.slice(caret);
    if (current?.kind === 'string' && !CLOSED_STRING.test(current.text)) {
      if (!list || recent.at(-2)?.text !== '=' || !isId(recent.at(-3))) return null;
      /* The next quote closes this value only if a delimiter (or end of line)
         immediately follows it, rather than the content of a later attribute. */
      const quoteMatch = /^(?:\\[\s\S]|[^"\\\n;\]])*"/.exec(after);
      const closing = quoteMatch && /^(?:[ \t]*(?:[,;\]\n]|\/[/*]|#|$))/.test(after.slice(quoteMatch[0].length))
        ? quoteMatch
        : null;
      const to = caret + (closing
        ? closing[0].length - 1
        : /^(?:(?!\/[/*])[^\s",;\]\n#])*/.exec(after)[0].length);
      return { kind: 'value', key: idOf(recent.at(-3)), scope, quoted: true, unclosed: !closing,
        from: current.index + 1, to, prefix: current.text.slice(1),
        others: `${source.slice(start, current.index)}""${source.slice(closing ? caret + closing[0].length : to, end)}` };
    }
    const word = current?.kind === 'word' ? current : null;
    const [prev, prior] = word ? [recent.at(-2), recent.at(-3)] : [recent.at(-1), recent.at(-2)];
    const from = word ? word.index : caret;
    const value = list && prev?.text === '=';
    const to = caret + (value ? REST_OF_VALUE : REST_OF_WORD).exec(after)[0].length;
    const prefix = word ? word.text : '';
    if (value) {
      return isId(prior) ? { kind: 'value', key: idOf(prior), scope, quoted: false, from, to, prefix,
        others: `${source.slice(start, from)}""${source.slice(to, end)}` } : null;
    }
    const others = source.slice(start, from) + source.slice(to, end);
    if (list) {
      /* Keys already set in this list, before or after the caret. */
      const present = new Set(statement.keys);
      let key = null;
      for (const token of dotTokens(source.slice(to))) {
        if (token.kind === 'edge' || (token.kind === 'mark' && '[]{}'.includes(token.text))) break;
        if (token.text === '=' && key) present.add(idOf(key));
        if (!['space', 'comment', 'newline'].includes(token.kind)) key = isId(token) ? token : null;
      }
      return { kind: 'key', scope, present, from, to, prefix, others };
    }
    if (prev?.kind === 'edge') return { kind: 'node', afterEdge: true, from, to, prefix, others };
    const starts = word ? statement.size === 1 : !statement.size || (broke && !isJoint(prev));
    return starts ? { kind: 'node', afterEdge: false, from, to, prefix, others } : null;
  }

  /** The light paint of each palette name, read from the kernel's own stylesheet. */
  let themePaints = null;
  function paintOf(color, soft) {
    if (!themePaints) {
      themePaints = new Map();
      const css = document.querySelector('style[data-linnet-playground-paints]')?.textContent ?? '';
      for (const [, name, paint] of css.matchAll(/--linnet-playground-([\w-]+):(#[\da-f]+);/gi)) {
        if (!themePaints.has(name)) themePaints.set(name, paint);
      }
    }
    if (/^#[\da-f]{3,8}$/i.test(color)) return color;
    const hue = { white: 'surface', black: 'ink' }[color.toLowerCase()] ?? color.toLowerCase();
    return (soft && themePaints.get(`${hue}-soft`)) || themePaints.get(hue);
  }

  /** Candidates for a context, best first, each with the span of `prefix` it matches. */
  function completions(context) {
    const query = context.prefix.toLowerCase();
    let items;
    if (context.kind === 'key') {
      items = ATTRIBUTES[context.scope].filter(([key]) => !context.present.has(key))
        .map(([key, hint, values]) => ({ label: key, hint, kind: 'key', values }));
    } else if (context.kind === 'value') {
      const attribute = ATTRIBUTES[context.scope]?.find(([key]) => key === context.key);
      const list = VALUES[attribute?.[2]];
      if (!list) return [];
      const color = list === COLORS;
      const soft = context.key === 'fillcolor';
      /* Values this graph's other vertices or edges use for the key, such as its cut names. */
      const used = new Set(scanDOT(context.others).values
        .filter(({ scope, key, value }) => scope === context.scope && key === context.key && value && !value.includes('\n'))
        .map(({ value }) => value));
      const known = new Set(list.map(([value]) => value.toLowerCase()));
      items = [...list, ...[...used].filter((value) => !known.has(value.toLowerCase())).map((value) => [value, 'used in this graph'])]
        .map(([value, hint = soft && value !== 'white' && value !== 'ink' ? 'soft tint' : '']) => ({
          label: value, hint, kind: 'value', swatch: color ? paintOf(value, soft) ?? null : undefined,
        }));
    } else {
      items = [...new Set(scanDOT(context.others).names)]
        .sort((a, b) => a.localeCompare(b, undefined, { numeric: true }))
        .map((name) => ({ label: name, hint: '', kind: 'node' }));
      if (!context.afterEdge) items.push(...KEYWORDS.map(([label, hint]) => ({ label, hint, kind: 'keyword' })));
    }
    if (!query) return items.map((item) => ({ ...item, match: [0, 0] }));
    const starts = [];
    const contains = [];
    for (const item of items) {
      const at = item.label.toLowerCase().indexOf(query);
      if (at === 0) starts.push({ ...item, match: [0, query.length] });
      else if (at > 0 && query.length > 1) contains.push({ ...item, match: [at, at + query.length] });
    }
    return [...starts, ...contains];
  }

  const KIND_BADGES = { key: ['a', 'attribute'], value: ['v', 'value'], node: ['n', 'vertex'], keyword: ['k', 'keyword'] };
  let completerCount = 0;

  /** The autocomplete listbox of one editor, placed under its caret. */
  class Completer {
    constructor(editor, signal) {
      this.editor = editor;
      this.id = `lp-complete-${completerCount += 1}`;
      this.items = [];
      this.active = 0;
      this.accepting = false;
      this.mirror = el('div', { class: 'lp-mirror', 'aria-hidden': 'true' });
      this.list = el('div', {
        class: 'lp-complete', id: this.id, role: 'listbox', 'aria-label': 'DOT completions', hidden: true,
        /* The textarea keeps focus, and with it the caret and the undo history. */
        onmousedown: (event) => event.preventDefault(),
      });
      editor.input.setAttribute('aria-autocomplete', 'list');
      window.addEventListener('resize', () => this.close(), { signal });
      /* Browsers report a textarea's selection on the textarea, the document or both. */
      editor.input.addEventListener('select', () => this.dismissSelected());
      document.addEventListener('selectionchange', () => this.dismissSelected(), { signal });
    }

    get open() { return !this.list.hidden; }

    /** Open or refresh from the caret; `explicit` shows every candidate (Ctrl+Space). */
    update(explicit = false) {
      const { value, selectionStart, selectionEnd } = this.editor.input;
      const context = selectionStart === selectionEnd ? dotContext(value, selectionStart) : null;
      if (!context || !(explicit || this.wanted(context, value.slice(0, selectionStart)))) return this.close();
      const items = completions(context);
      /* Nothing to add, not even the quotes of a bare `W+`. */
      const sole = items.length === 1 && items[0].label === context.prefix
        && (context.kind !== 'value' || context.quoted || isBare(context.prefix));
      if (!items.length || (sole && !explicit)) return this.close();
      const kept = this.open && this.context?.kind === context.kind ? this.items[this.active]?.label : null;
      this.context = context;
      this.items = items;
      this.active = Math.max(0, items.findIndex((item) => item.label === kept));
      this.render();
      return this.place();
    }

    /** Whether typing, rather than Ctrl+Space, should show this context. */
    wanted(context, before) {
      if (context.prefix) return true;
      if (context.kind === 'key') return /[[,]\s*$/.test(before);
      if (context.kind === 'value') return /=\s*"?$/.test(before);
      return context.afterEdge && /(?:->|--)\s+$/.test(before);
    }

    /** After an edit: open on a typed character, refresh while open. */
    typed(event) {
      if (this.accepting) return;
      if (this.open) this.update();
      else if (/^insert(?:Text|CompositionText)$/.test(event.inputType) && event.data?.length === 1) this.update();
    }

    refresh() { if (this.open) this.update(); }

    /** A selection is not a word to complete. */
    dismissSelected() {
      const { selectionStart, selectionEnd } = this.editor.input;
      if (selectionStart !== selectionEnd) this.close();
    }

    close() {
      if (!this.open) return;
      this.list.hidden = true;
      this.list.replaceChildren();
      this.items = [];
      this.context = null;
      for (const name of ['aria-controls', 'aria-activedescendant']) this.editor.input.removeAttribute(name);
    }

    render() {
      const options = this.items.map((item, index) => {
        const [start, end] = item.match;
        const [glyph, kind] = KIND_BADGES[item.kind];
        const badge = item.swatch !== undefined
          ? svg('svg', { class: 'linnet-playground-svg lp-swatch', viewBox: '0 0 14 14', 'aria-hidden': 'true' },
            svg('circle', { cx: 7, cy: 7, r: 5, fill: item.swatch ?? 'none' }))
          : el('span', { class: `lp-option-kind lp-kind-${item.kind}`, title: kind, 'aria-hidden': 'true' }, glyph);
        return el('div', {
          class: 'lp-option', id: `${this.id}-${index}`, role: 'option', 'aria-selected': 'false',
          onmousemove: () => { if (this.active !== index) this.highlight(index); },
          onmousedown: (event) => { if (event.button === 0) this.accept(index); },
        }, badge,
        el('span', { class: 'lp-option-label' },
          item.label.slice(0, start), el('b', {}, item.label.slice(start, end)), item.label.slice(end)),
        item.hint ? el('span', { class: 'lp-option-hint' }, item.hint) : null);
      });
      this.list.replaceChildren(...options);
      this.list.hidden = false;
      this.editor.input.setAttribute('aria-controls', this.id);
      this.highlight(this.active);
    }

    highlight(index) {
      const options = this.list.children;
      options[this.active]?.setAttribute('aria-selected', 'false');
      this.active = (index + options.length) % options.length;
      const option = options[this.active];
      option.setAttribute('aria-selected', 'true');
      this.editor.input.setAttribute('aria-activedescendant', option.id);
      const { list } = this;
      if (option.offsetTop < list.scrollTop) list.scrollTop = option.offsetTop - list.clientTop - 4;
      else if (option.offsetTop + option.offsetHeight > list.scrollTop + list.clientHeight) {
        list.scrollTop = option.offsetTop + option.offsetHeight - list.clientHeight + 4;
      }
    }

    /** Where `offset` of the source sits in the editor, from an unscrolled copy of the text. */
    point(offset) {
      const { input } = this.editor;
      const mark = el('span', {}, '\u200b');
      this.mirror.replaceChildren(input.value.slice(0, offset), mark);
      const code = input.parentElement;
      const point = {
        x: code.offsetLeft + mark.offsetLeft - input.scrollLeft,
        y: code.offsetTop + mark.offsetTop - input.scrollTop,
        line: mark.offsetHeight,
        visible: mark.offsetTop - input.scrollTop + mark.offsetHeight > 0 && mark.offsetTop - input.scrollTop < code.clientHeight,
      };
      this.mirror.replaceChildren();
      return point;
    }

    /** Under the start of the word, flipped above near the bottom, always inside the
        editor and above its error. */
    place() {
      if (!this.open) return;
      const { list } = this;
      const box = this.editor.element;
      const code = this.editor.input.parentElement;
      const at = this.point(this.context.from);
      if (!at.visible) { this.close(); return; }
      const gap = 3;
      list.style.maxHeight = '';
      list.style.left = '0px';
      list.style.top = '0px';
      const below = code.offsetTop + code.clientHeight - (at.y + at.line + gap) - gap;
      const above = at.y - gap * 2;
      const height = list.offsetHeight;
      const down = height <= below || below >= above;
      if (height > (down ? below : above)) list.style.maxHeight = `${Math.max(0, down ? below : above)}px`;
      /* Line the label column up with the word it completes. */
      const label = list.querySelector('.lp-option-label');
      const indent = label ? label.offsetLeft : 0;
      list.style.left = `${clamp(at.x - indent, gap, Math.max(gap, box.clientWidth - list.offsetWidth - gap))}px`;
      list.style.top = `${down ? at.y + at.line + gap : at.y - gap - list.offsetHeight}px`;
    }

    accept(index = this.active) {
      const item = this.items[index];
      const { context } = this;
      if (!item || !context) return;
      const { input } = this.editor;
      let text = item.label;
      if (item.kind === 'value') {
        text = context.quoted ? `${escapeDOT(text)}${context.unclosed ? '"' : ''}` : quoteDOT(text);
      }
      let select = null;
      let follow = false;
      if (item.kind === 'key' && !/^\s*=/.test(input.value.slice(context.to))) {
        if (item.values === 'quoted') { text = `${item.label}=""`; select = [text.length - 1, text.length - 1]; }
        else if (item.values === 'pin') { text = `${item.label}="0,0!"`; select = [text.length - 5, text.length - 2]; }
        else { text = `${item.label}=`; follow = Boolean(VALUES[item.values]); }
      }
      this.close();
      this.accepting = true;
      try {
        this.editor.replace(context.from, context.to, text);
      } finally {
        this.accepting = false;
      }
      if (select) input.setSelectionRange(context.from + select[0], context.from + select[1]);
      if (follow) this.update(true);
    }

    /** Keys while the list is open, and Ctrl+Space; true when the key was handled. */
    keydown(event) {
      const plain = !event.ctrlKey && !event.metaKey && !event.altKey && !event.shiftKey;
      if (event.ctrlKey && !event.altKey && !event.metaKey && (event.code === 'Space' || event.key === ' ')) {
        event.preventDefault();
        this.update(true);
        return true;
      }
      /* These keys select; the textarea does so after this event. */
      if (event.shiftKey ? /^(?:Arrow|Home$|End$|Page)/.test(event.key)
        : (event.ctrlKey || event.metaKey) && event.key.toLowerCase() === 'a') this.close();
      this.dismissSelected();
      if (!this.open || event.isComposing) return false;
      if (plain && (event.key === 'ArrowDown' || event.key === 'ArrowUp')) {
        this.highlight(this.active + (event.key === 'ArrowDown' ? 1 : -1));
      } else if (plain && (event.key === 'Enter' || event.key === 'Tab')) {
        this.accept();
      } else if (event.key === 'Escape') {
        this.close();
        event.stopPropagation();
      } else {
        if (event.key === 'Tab' || event.key === 'Enter') this.close();
        return false;
      }
      event.preventDefault();
      return true;
    }
  }

  /** A textarea over its own highlighted copy, with line numbers outside the frame. */
  class Editor {
    constructor(onInput, signal) {
      this.lines = el('div', { class: 'lp-lines', 'aria-hidden': 'true' });
      this.highlight = el('div', { class: 'lp-highlight', 'aria-hidden': 'true' });
      this.input = el('textarea', {
        class: 'lp-input', wrap: 'off', spellcheck: 'false', autocomplete: 'off',
        autocapitalize: 'off', autocorrect: 'off', 'aria-label': 'DOT source',
        'aria-description': 'Tab indents and Ctrl+Space suggests completions. Press Escape, then Tab, to leave the editor.',
      });
      this.error = el('div', { class: 'lp-error', role: 'status', hidden: true });
      this.completer = new Completer(this, signal);
      this.element = el('div', { class: 'lp-editor' },
        el('div', { class: 'lp-gutter' }, this.lines),
        el('div', { class: 'lp-code' }, this.completer.mirror, this.highlight, this.input), this.error,
        this.completer.list);
      this.releaseTab = false;
      /* Told where the caret went after a click, a move or an edit; see `caret`. */
      this.onCaret = null;
      /* The lines of the graph shown, marked in the gutter. */
      this.activeLines = null;
      this.input.addEventListener('input', (event) => {
        this.paint();
        onInput();
        this.completer.typed(event);
        this.caret();
      });
      this.input.addEventListener('scroll', () => { this.scroll(); this.completer.place(); });
      this.input.addEventListener('keydown', (event) => this.keydown(event));
      this.input.addEventListener('keyup', (event) => {
        if (/^(?:Arrow(?:Left|Right)|Home|End|Page(?:Up|Down))$/.test(event.key)) this.completer.refresh();
        if (/^(?:Arrow(?:Left|Right|Up|Down)|Home|End|Page(?:Up|Down))$/.test(event.key)) this.caret();
      });
      this.input.addEventListener('click', () => { this.completer.refresh(); this.caret(); });
      this.input.addEventListener('blur', () => { this.releaseTab = false; this.completer.close(); });
    }

    get value() { return this.input.value; }
    set value(text) {
      this.completer.close();
      this.input.value = text;
      this.input.scrollTo(0, 0);
      this.paint();
    }

    paint() {
      const count = this.value.split('\n').length;
      if (this.lines.childElementCount !== count) {
        this.lines.replaceChildren(...Array.from({ length: count }, (_, index) => el('span', {}, `${index + 1}`)));
        this.markLines();
      }
      this.highlight.innerHTML = highlightDOT(this.value);
      this.scroll();
    }

    /** Report the caret, which programmatic selections never do: they keep it in
        the graph shown, so they cannot start another switch. */
    caret() { this.onCaret?.(this.input.selectionStart); }

    /** Mark lines `start` to `end` (from 1, inclusive) in the gutter, or none for null. */
    setActiveLines(start, end = start) {
      this.activeLines = start == null ? null : [start, end];
      this.markLines();
    }

    markLines() {
      for (const row of this.lines.querySelectorAll('.lp-in-graph')) row.classList.remove('lp-in-graph');
      if (!this.activeLines) return;
      const [start, end] = this.activeLines;
      const rows = this.lines.children;
      for (let line = start; line <= Math.min(end, rows.length); line += 1) rows[line - 1].classList.add('lp-in-graph');
    }

    /** Scroll the line of `offset` near the top, a line and a half below it, and with
        `focus`, put the caret there. */
    reveal(offset, { focus = false } = {}) {
      const { input } = this;
      const line = input.value.slice(0, offset).split('\n').length;
      const height = this.lines.firstElementChild?.offsetHeight || parseFloat(getComputedStyle(input).lineHeight) || 21;
      this.completer.close();
      if (focus) {
        input.focus({ preventScroll: true });
        input.setSelectionRange(offset, offset);
      }
      input.scrollTop = Math.max(0, (line - 2.5) * height);
      this.scroll();
    }

    scroll() {
      const { scrollLeft, scrollTop } = this.input;
      this.lines.style.transform = `translateY(${-scrollTop}px)`;
      this.highlight.style.transform = `translate(${-scrollLeft}px, ${-scrollTop}px)`;
    }

    showError(message) {
      const { input } = this;
      const height = input.clientHeight;
      this.lines.querySelector('.lp-wrong')?.classList.remove('lp-wrong');
      this.error.hidden = !message;
      input.toggleAttribute('aria-invalid', Boolean(message));
      if (!message) return;
      const [summary, ...context] = message.split('\n');
      const line = /line (\d+)/.exec(summary);
      const wrong = line && this.lines.children[line[1] - 1];
      wrong?.classList.add('lp-wrong');
      this.error.replaceChildren(el('strong', {}, summary), el('span', {},
        context.length ? context.join('\n').replace(/^\s*\|/gm, '').trimEnd() : ''));
      /* The error takes its row from the source: scroll the mistake and the caret
         back into view if that hid them, and leave any other view alone. */
      const caret = document.activeElement === input
        && this.lines.children[input.value.slice(0, input.selectionStart).split('\n').length - 1];
      for (const row of [wrong, caret]) {
        if (!row) continue;
        const { top, bottom } = row.getBoundingClientRect();
        const start = input.getBoundingClientRect().top;
        const hidden = bottom - start - input.clientHeight;
        if (top - start >= height || hidden <= 0) continue;
        input.scrollTop += Math.ceil(hidden) + 4;
        this.scroll();
      }
      this.completer.place();
    }

    /** Replace the selection through the browser's own undo history. */
    replace(start, end, text) {
      this.input.setSelectionRange(start, end);
      if (!document.execCommand('insertText', false, text)) {
        this.input.setRangeText(text, start, end, 'end');
        this.input.dispatchEvent(new Event('input'));
      }
    }

    keydown(event) {
      /* An Escape releases Tab even when it also closes the completions. */
      if (this.completer.keydown(event)) { this.releaseTab = event.key === 'Escape'; return; }
      if (event.key === 'Escape') { this.releaseTab = true; return; }
      if (event.key === 'Tab' && !this.releaseTab && !event.ctrlKey && !event.metaKey && !event.altKey) {
        event.preventDefault();
        this.indent(event.shiftKey);
      } else if (event.key === 'Enter' && !event.isComposing && !event.ctrlKey && !event.metaKey) {
        event.preventDefault();
        const { value, selectionStart: start, selectionEnd: end } = this.input;
        const line = value.slice(value.lastIndexOf('\n', start - 1) + 1, start);
        const opens = /[{[]\s*$/.test(line) ? '  ' : '';
        this.replace(start, end, `\n${/^\s*/.exec(line)[0]}${opens}`);
      }
      if (event.key !== 'Shift') this.releaseTab = false;
    }

    indent(outward) {
      const { value, selectionStart: start, selectionEnd: end } = this.input;
      if (!outward && start === end) { this.replace(start, end, '  '); return; }
      const from = value.lastIndexOf('\n', start - 1) + 1;
      const lines = value.slice(from, end).split('\n');
      const moved = lines.map((line) => (outward ? line.replace(/^ {1,2}|^\t/, '') : `  ${line}`));
      if (moved.join('\n') === lines.join('\n')) return;
      this.replace(from, end, moved.join('\n'));
      const shift = moved[0].length - lines[0].length;
      this.input.setSelectionRange(Math.max(from, start + shift),
        end + moved.join('\n').length - lines.join('\n').length);
    }
  }

  // ---------------------------------------------------------------- Settings

  /* [option, label, minimum, maximum, step, description], or [option, label,
     choices, description] for a select whose choices are values or [value, text]
     pairs. A label may also be a function of the solver's values. The unified
     knobs of Linnest's `layout` multiply each solver's own baseline, so 1 is the
     default everywhere and a value carries over when the solver changes. */
  const SHARED = {
    spacing: ['spacing', 'Spacing', 0.4, 2.5, 0.05, 'Length of an edge, relative to the solver default'],
    external_length: ['external_length', 'Leg length', 0.2, 3, 0.05, 'Length of dangling legs, relative to an edge'],
    attraction: ['attraction', 'Attraction', 0.1, 3, 0.05, 'How strongly an edge pulls its two ends together'],
    spread: ['spread', 'Spread', 0.1, 3, 0.05, 'How strongly vertices push each other apart'],
    pull: ['pull', 'Leg pull', 0, 3, 0.05, 'How strongly legs pull the drawing outward'],
    edge_clearance: ['edge_clearance', 'Edge clearance', 0.1, 3, 0.05, 'How far vertices keep away from edges'],
    edge_repulsion: ['edge_repulsion', 'Edge repulsion', 0, 4, 0.05, 'How strongly edges repel each other (curvature and angular spread)'],
  };
  const UNIFIED = Object.values(SHARED);
  const SETTINGS = {
    impred: [
      ...UNIFIED,
      ['iterations', 'Iterations', 50, 1500, 50, 'Length of the cooling schedule'],
      ['parallel_balance', 'Parallel spread', 0, 2, 0.05, 'How far parallel edges spread apart'],
      ['external_max_points', 'Leg bends', 0, 3, 1, 'Bend points a leg may use to avoid other edges'],
    ],
    force: [
      ...UNIFIED,
      ['iterations', 'Steps per epoch', 20, 300, 10, 'Iterations before each cooling'],
      ['depth_scale', '3D depth', 0, 2.5, 0.05, 'Depth of the third dimension the layout starts in, to untangle'],
      ['seed', 'Seed', 1, 40, 1, 'Random starting positions'],
    ],
    anneal: [
      ['method', 'Method', [['basin_hopping', 'Basin-hopping'], ['stochastic_fire', 'Stochastic FIRE']],
        'Hop between relaxed layouts, or integrate forces with thermal kicks'],
      ...UNIFIED,
      ['temp', 'Temperature', 0, 2, 0.05, 'How readily the search accepts a worse layout, in squared edge lengths'],
      ['crossing_penalty', 'Crossing penalty', 0, 60, 1, 'Energy of one edge crossing, in squared edge lengths'],
      ['iterations', ({ method }) => (method === 'basin_hopping' ? 'Hops' : 'Steps per epoch'), 10, 200, 5,
        'Hops between relaxed layouts, or force steps before each cooling'],
      ['seed', 'Seed', 1, 40, 1, 'Random kicks and Metropolis draws'],
    ],
    layered: [
      ['direction', 'Direction', ['down', 'right'], 'Where the arrows of a dependency graph point'],
      SHARED.spacing,
      ['rank_stretch', 'Rank ratio', 0.4, 2.5, 0.05, 'Distance between ranks, relative to the distance within one'],
    ],
  };

  /** The collapsible settings of one solver at a time. A unified knob is the
      same value in every solver that has it. */
  class Settings {
    constructor(defaults, onChange) {
      this.defaults = defaults;
      this.values = structuredClone(defaults);
      this.onChange = onChange;
      this.fields = el('div', { class: 'lp-fields' });
      this.reset = el('button', {
        type: 'button', class: 'lp-button', onclick: () => {
          const { solver } = this;
          for (const [name] of SETTINGS[solver]) this.set(name, structuredClone(this.defaults[solver][name]));
          this.build(solver);
          this.syncReset();
          onChange();
        },
      }, 'Reset defaults');
      this.element = el('details', { class: 'lp-settings' },
        el('summary', {}, 'Solver controls'), this.fields, this.reset);
    }

    options(solver) { return this.values[solver]; }

    /** Set `name` in the active solver, and in every other one if it is shared. */
    set(name, value) {
      this.values[this.solver][name] = value;
      if (!(name in SHARED)) return;
      for (const values of Object.values(this.values)) if (name in values) values[name] = value;
    }

    /** Every redraw shows its solver's settings: fields that are already there stay
        mounted, so the one in use keeps the keyboard focus. */
    show(solver) {
      if (solver !== this.solver) this.build(solver);
      this.syncReset();
    }

    build(solver) {
      this.solver = solver;
      this.relabels = [];
      this.fields.replaceChildren(...SETTINGS[solver].map((setting) => this.field(setting)));
    }

    syncReset() {
      const { solver } = this;
      this.reset.disabled = SETTINGS[solver].every(([name]) => this.values[solver][name] === this.defaults[solver][name]);
    }

    field([name, label, ...rest]) {
      const values = this.values[this.solver];
      const change = (value) => {
        this.set(name, value);
        for (const relabel of this.relabels) relabel();
        this.syncReset();
        this.onChange();
      };
      const caption = el('span', {}, typeof label === 'function' ? label(values) : label);
      if (typeof label === 'function') this.relabels.push(() => { caption.textContent = label(values); });
      if (Array.isArray(rest[0])) {
        const [choices, description] = rest;
        const select = el('select', { onchange: () => change(select.value) },
          ...choices.map((choice) => {
            const [value, text] = Array.isArray(choice) ? choice : [choice, choice[0].toUpperCase() + choice.slice(1)];
            return el('option', { value, selected: value === values[name] }, text);
          }));
        return el('label', { title: description }, caption, select);
      }
      const [min, max, step, description] = rest;
      const output = el('output', {}, `${values[name]}`);
      const range = el('input', {
        type: 'range', min, max, step, value: values[name],
        oninput: () => { output.textContent = `${range.valueAsNumber}`; change(range.valueAsNumber); },
      });
      return el('label', { title: description }, caption, range, output);
    }
  }

  // ---------------------------------------------------------------- Live stage

  /** The animated SVG of one drawing, with its camera and pointer handling. */
  class Stage {
    constructor(handlers, signal) {
      this.handlers = handlers;
      this.signal = signal;
      this.camera = { scale: 40, x: 0, y: 0 };
      this.following = true;
      this.layers = Object.fromEntries(['under', 'targets', 'edges', 'nodes', 'over']
        .map((name) => [name, svg('g', { class: `lp-layer-${name}` })]));
      this.world = svg('g', {}, ...Object.values(this.layers));
      this.svg = svg('svg', { class: 'linnet-playground-svg lp-live', role: 'group', 'aria-label': 'Live graph drawing' }, this.world);
      this.labels = el('div', { class: 'lp-labels', 'aria-hidden': 'true' });
      this.element = el('div', { class: 'lp-stage' }, this.svg, this.labels);
      this.size = { width: 0, height: 0 };
      this.insets = { top: 0, bottom: 0 };
      until(signal, new ResizeObserver(([entry]) => {
        const { width, height } = entry.contentRect;
        this.size = { width, height };
        if (width && height) handlers.resize();
      })).observe(this.element);
      this.listen();
    }

    /** Build the elements of a drawing; `draw` moves them. */
    open(info) {
      this.info = info;
      this.draggable = info.supports_drag;
      this.svg.classList.toggle('lp-draggable', this.draggable);
      const labels = [];
      const label = (content, kind, index) => {
        if (!content) return null;
        const element = el('div', { class: 'lp-label' });
        element.innerHTML = `<math>${content.mathml}</math>`;
        if (content.ink) element.style.color = content.ink;
        const entry = { element, kind, index, at: null };
        labels.push(entry);
        return entry;
      };
      this.edges = info.edges.map((edge, index) => {
        const line = svg('path', { fill: 'none', stroke: edge.color, 'stroke-width': edge.stroke_width, 'stroke-linecap': 'round' });
        if (edge.dash) line.setAttribute('stroke-dasharray', edge.dash.join(' '));
        const head = svg('path', { fill: edge.color, stroke: 'none' });
        const target = svg('path', { class: 'lp-target', 'data-edge': edge.index });
        /* A leg's tip is easy to miss, so its handle is larger than its line. */
        const tip = edge.is_dangling ? svg('circle', { class: 'lp-target lp-tip', 'data-edge': edge.index, r: 0.42 }) : null;
        return { line, head, target, tip, label: label(edge.label, 'edge', index) };
      });
      this.nodes = info.nodes.map((node, index) => {
        const [width, height] = node.half_size;
        const paint = { fill: node.fill, stroke: node.stroke, 'stroke-width': node.stroke_width };
        if (node.literal_fill) paint['data-linnet-literal-fill'] = 'true';
        const shape = node.shape === 'box' || node.shape === 'none'
          ? svg('rect', { ...paint, x: -width, y: -height, width: 2 * width, height: 2 * height, rx: 0.12 })
          : svg('circle', { ...paint, r: width });
        const reach = Math.max(width, height, 0.36);
        const group = svg('g', { class: 'lp-node', 'data-node': index },
          svg('circle', { class: 'lp-grip', r: reach }), shape,
          svg('circle', { class: 'lp-pin', cx: node.shape === 'point' ? 0 : 0.8 * width, cy: node.shape === 'point' ? 0 : 0.8 * height, r: 0.15 }));
        if (this.draggable) {
          group.setAttribute('tabindex', '0');
          group.setAttribute('role', 'button');
        }
        return { group, name: node.name, label: label(node.label, 'node', index) };
      });
      this.labelled = labels;
      this.layers.targets.replaceChildren(...this.edges.flatMap(({ target, tip }) => (tip ? [target, tip] : [target])));
      this.layers.edges.replaceChildren(...this.edges.flatMap(({ line, head }) => [line, head]));
      this.layers.nodes.replaceChildren(...this.nodes.map(({ group }) => group));
      this.layers.under.replaceChildren();
      this.layers.over.replaceChildren();
      this.labels.replaceChildren(...labels.map(({ element }) => element));
      this.frame = null;
    }

    /** Show the pinned vertices; `fixed` ones are pinned by the DOT source. */
    markPins(pins) {
      this.nodes.forEach(({ group, name }, index) => {
        const { fixed } = this.info.nodes[index];
        const pinned = fixed || pins.has(index);
        group.classList.toggle('lp-pinned', pinned);
        if (!this.draggable) return;
        group.setAttribute('aria-pressed', `${pinned}`);
        group.setAttribute('aria-label', `Vertex ${name}, ${fixed ? 'pinned in the DOT source' : pinned ? 'pinned' : 'not pinned'}`);
      });
    }

    draw(frame) {
      const first = !this.frame;
      this.frame = frame;
      frame.nodes.forEach(([x, y], index) => {
        setAttribute(this.nodes[index].group, 'transform', `translate(${x} ${y})`);
      });
      frame.paths.forEach((path, index) => {
        const { line, head, target, tip } = this.edges[index];
        setAttribute(line, 'd', path.d);
        setAttribute(head, 'd', path.head || '');
        setAttribute(target, 'd', path.hit || path.d);
        if (tip) {
          setAttribute(tip, 'cx', `${frame.edges[index][0]}`);
          setAttribute(tip, 'cy', `${frame.edges[index][1]}`);
        }
      });
      this.shapes(this.layers.under, frame.under);
      this.shapes(this.layers.over, frame.over);
      if (first && this.following) Object.assign(this.camera, this.fitted());
    }

    shapes(layer, shapes) {
      while (layer.childElementCount < shapes.length) layer.append(svg('path', { 'stroke-linecap': 'butt' }));
      while (layer.childElementCount > shapes.length) layer.lastElementChild.remove();
      shapes.forEach((shape, index) => {
        const path = layer.children[index];
        setAttribute(path, 'd', shape.d);
        setAttribute(path, 'fill', shape.fill);
        setAttribute(path, 'stroke', shape.stroke);
        setAttribute(path, 'stroke-width', `${shape.width}`);
        setAttribute(path, 'stroke-dasharray', shape.dash ? shape.dash.join(' ') : 'none');
        setAttribute(path, 'opacity', `${shape.opacity}`);
      });
    }

    /** Keep the fitted drawing clear of what floats over the stage's top and bottom. */
    reserve(overlays) {
      const height = this.element.clientHeight;
      const insets = { top: 0, bottom: 0 };
      for (const { offsetTop, offsetHeight } of overlays) {
        if (!offsetHeight) continue;
        if (2 * offsetTop + offsetHeight < height) insets.top = Math.max(insets.top, offsetTop + offsetHeight);
        else insets.bottom = Math.max(insets.bottom, height - offsetTop);
      }
      this.insets = insets;
    }

    fitted() {
      const [left, bottom, right, top] = this.frame.bounds;
      const { width, height } = this.size;
      const padding = Math.min(28, 0.06 * width);
      const above = Math.max(padding, this.insets.top + 10);
      const below = Math.max(padding, this.insets.bottom + 10);
      const scale = clamp(Math.min(
        (width - 2 * padding) / Math.max(right - left, 1e-3),
        (height - above - below) / Math.max(top - bottom, 1e-3),
      ), 2, MAX_FIT_SCALE);
      return {
        scale,
        x: width / 2 - scale * (left + right) / 2,
        y: (height + above - below) / 2 + scale * (bottom + top) / 2,
      };
    }

    /** Ease the camera and labels toward their goals; true while they move. */
    settle(elapsed) {
      if (!this.frame || !this.size.width) return false;
      const ease = reducedMotion.matches ? 1 : 1 - Math.exp(-elapsed / 70);
      let moving = false;
      if (this.following) {
        const goal = this.fitted();
        const { camera } = this;
        for (const key of ['scale', 'x', 'y']) {
          const gap = goal[key] - camera[key];
          if (Math.abs(gap) < 0.05) camera[key] = goal[key];
          else { camera[key] += ease * gap; moving = true; }
        }
      }
      const { scale, x, y } = this.camera;
      setAttribute(this.world, 'transform', `matrix(${scale} 0 0 ${-scale} ${x} ${y})`);
      const size = `${(LABEL_SIZE * scale).toFixed(2)}px`;
      if (this.labels.style.fontSize !== size) this.labels.style.fontSize = size;
      for (const entry of this.labelled) {
        const { element, kind, index } = entry;
        const goal = kind === 'node' ? this.frame.nodes[index] : this.frame.paths[index].label;
        /* An edge too short to carry its label gets no position. */
        element.hidden = !goal;
        if (!goal) { entry.at = null; continue; }
        let point = goal;
        /* Edge labels switch sides at once in the kernel; glide instead. */
        if (kind === 'edge' && entry.at) {
          const [dx, dy] = [goal[0] - entry.at[0], goal[1] - entry.at[1]];
          if (Math.hypot(dx, dy) > 1e-3 && ease < 1) {
            const share = Math.min(1, 1.4 * ease);
            point = [entry.at[0] + share * dx, entry.at[1] + share * dy];
            moving = true;
          }
        }
        entry.at = point;
        element.style.transform = `translate(${(x + scale * point[0]).toFixed(2)}px, ${(y - scale * point[1]).toFixed(2)}px) translate(-50%, -50%)`;
      }
      return moving;
    }

    fit() {
      this.following = true;
      this.handlers.wake();
    }

    pointer(event) {
      const box = this.svg.getBoundingClientRect();
      return [event.clientX - box.left, event.clientY - box.top];
    }

    unproject([x, y]) {
      const { camera } = this;
      return [(x - camera.x) / camera.scale, (camera.y - y) / camera.scale];
    }

    zoom(factor, [x, y]) {
      const { camera } = this;
      const scale = clamp(camera.scale * factor, 3, 400);
      camera.x = x - (x - camera.x) * scale / camera.scale;
      camera.y = y - (y - camera.y) * scale / camera.scale;
      camera.scale = scale;
      this.following = false;
      this.handlers.wake();
    }

    /** What the pointer is on: a vertex, an edge, or the background. */
    grab(event) {
      const target = event.target.closest?.('[data-node], [data-edge]');
      if (!target || !this.draggable) return null;
      const [kind, index] = target.dataset.node !== undefined
        ? ['node', Number(target.dataset.node)] : ['edge', Number(target.dataset.edge)];
      return { kind, index, center: this.frame[kind === 'node' ? 'nodes' : 'edges'][index] };
    }

    listen() {
      const { signal } = this;
      let press = null;
      const release = (event) => {
        if (!press || event.pointerId !== press.id) return;
        if (press.dragging) {
          /* The camera held still for the drag; now it may catch up. */
          if (press.item) this.following = press.following;
          this.handlers.drop();
        } else if (press.item?.kind === 'node' && event.altKey && event.type === 'pointerup') this.handlers.togglePin(press.item.index);
        this.svg.classList.remove('lp-dragging', 'lp-panning');
        press = null;
        window.removeEventListener('pointerup', release);
        window.removeEventListener('pointercancel', release);
      };
      this.svg.addEventListener('pointerdown', (event) => {
        if (event.button !== 0 || !this.frame || press) return;
        const at = this.pointer(event);
        const item = this.grab(event);
        /* A touch on the background scrolls the page. */
        if (!item && event.pointerType === 'touch') return;
        const world = this.unproject(at);
        press = {
          id: event.pointerId, at, last: at, item, dragging: false,
          /* Keep the grabbed spot under the pointer instead of the center. */
          offset: item && [item.center[0] - world[0], item.center[1] - world[1]],
        };
        /* The stage captures the pointer only once it drags, so a press can
           still end anywhere on the page. */
        window.addEventListener('pointerup', release, { signal });
        window.addEventListener('pointercancel', release, { signal });
      });
      this.svg.addEventListener('pointermove', (event) => {
        if (!press || event.pointerId !== press.id) return;
        const at = this.pointer(event);
        if (!press.dragging && Math.hypot(at[0] - press.at[0], at[1] - press.at[1]) < DRAG_THRESHOLD) return;
        if (!press.dragging) {
          this.svg.setPointerCapture(event.pointerId);
          this.svg.classList.add(press.item ? 'lp-dragging' : 'lp-panning');
          press.following = this.following;
          this.following = false;
          if (press.item) this.handlers.lift(press.item);
          press.dragging = true;
        }
        if (press.item) {
          const [x, y] = this.unproject(at);
          this.handlers.drag(press.item, [x + press.offset[0], y + press.offset[1]]);
        } else {
          this.camera.x += at[0] - press.last[0];
          this.camera.y += at[1] - press.last[1];
          this.handlers.wake();
        }
        press.last = at;
      });
      this.svg.addEventListener('dblclick', (event) => {
        const item = this.grab(event);
        if (item?.kind === 'node') { event.preventDefault(); this.handlers.togglePin(item.index); }
      });
      /* Zoom only when the gesture starts here, so scrolling past the stage
         keeps scrolling the page. */
      let scrolled = -Infinity;
      window.addEventListener('scroll', () => { scrolled = performance.now(); }, { passive: true, signal });
      this.svg.addEventListener('wheel', (event) => {
        if (!event.ctrlKey && performance.now() - scrolled < 180) return;
        event.preventDefault();
        const unit = event.deltaMode === 1 ? 16 : event.deltaMode === 2 ? this.size.height : 1;
        const speed = event.ctrlKey ? 0.01 : 0.0016;
        this.zoom(Math.exp(-clamp(event.deltaY * unit, -160, 160) * speed), this.pointer(event));
      }, { passive: false });
      this.svg.addEventListener('keydown', (event) => {
        const item = this.grab(event);
        if (item?.kind !== 'node') return;
        const nudge = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, 1], ArrowDown: [0, -1] }[event.key];
        if (event.key === 'Enter' || event.key === ' ') this.handlers.togglePin(item.index);
        else if (nudge) this.handlers.nudge(item, nudge);
        else return;
        event.preventDefault();
      });
    }
  }

  // ---------------------------------------------------------------- Playground

  const SOLVERS = { impred: 'ImPrEd', force: 'Force', anneal: 'Anneal', layered: 'Layered' };
  /* Solver iterations per second of animation, by solver or annealing method. A
     force layout settles in 300 to 500 iterations, so it glides for about a
     second; basin hopping shows each of its 40 hops for a moment. */
  const SPEED = { impred: 125, force: 400, basin_hopping: 15, stochastic_fire: 400, layered: 1 };

  function segments(label, choices, onSelect) {
    const buttons = Object.entries(choices).map(([value, [text, title]]) => el('button', {
      type: 'button', title, 'data-value': value, 'aria-pressed': 'false', onclick: () => onSelect(value),
    }, ...(Array.isArray(text) ? text : [text])));
    const element = el('div', { class: 'lp-segments', role: 'group', 'aria-label': label }, ...buttons);
    element.select = (value) => {
      for (const button of buttons) button.setAttribute('aria-pressed', `${button.dataset.value === value}`);
    };
    return element;
  }

  /** The key of a solver and its settings, to tell whether they changed. */
  const settingsKey = (solver, options) => `${solver}\0${JSON.stringify(options)}`;
  /* What a card whose graph trapped the kernel shows from then on. */
  const TRAPPED_CARD = Object.freeze({ error: 'The layout engine stopped on this graph.' });

  /** The cards of the grid already drawn, least recently used first. A key is a
      graph's own source, its solver and settings, and whether it is rolled up; a
      card that cannot roll serves either shape. */
  class CardCache {
    constructor(size) {
      this.size = size;
      this.entries = new Map();
    }

    get(key) {
      const entry = this.entries.get(key);
      if (entry) {
        this.entries.delete(key);
        this.entries.set(key, entry);
      }
      return entry;
    }

    /** The card of `base` in the shape asked for, if one was drawn. */
    find(base, annulus) {
      if (!annulus) return this.get(`${base}\0${0}`);
      const flat = this.entries.get(`${base}\0${0}`);
      return this.get(`${base}\0${1}`) ?? (flat && !flat.supportsAnnulus ? this.get(`${base}\0${0}`) : undefined);
    }

    set(key, entry) {
      this.entries.delete(key);
      this.entries.set(key, entry);
      while (this.entries.size > this.size) this.entries.delete(this.entries.keys().next().value);
    }
  }

  class Playground {
    constructor(host, kernel) {
      this.host = host;
      this.kernel = kernel;
      /* Ends every listener, observer and frame of this playground; see `destroy`. */
      this.lifetime = new AbortController();
      this.catalog = kernel.catalog();
      this.solver = 'impred';
      /* `live`, `styled`, or `grid` for every graph of a source with several. */
      this.mode = 'live';
      /* The view a graph opens in from the grid: the last one the reader chose. */
      this.singleMode = 'live';
      this.annulus = false;
      this.roll = 0;
      this.paused = false;
      this.pins = new Set();
      this.carriedPins = [];
      /* `sourceEdited` holds from an edit to the next drawing that opens, so that
         the drawing takes no pins from the one before; `editPending` only until the
         edit's redraw runs, whether it opens a drawing or not. */
      this.sourceEdited = false;
      this.editPending = false;
      /* The graph drawn from a source with several, and all of them. `outlineCount`
         is how many the last source that parsed held, and `gridSuspended` says that
         the grid closed for a source that does not, to return once it does. */
      this.graphIndex = 0;
      this.graphs = [];
      this.outlineCount = 0;
      this.gridSuspended = false;
      /* The grid's cards by graph, those on screen, and those on screen still to draw.
         `gridGeneration` moves on with every refresh, so stale work stops. One card at
         a time is solved, by `gridJob`; `trappedCards` are the graphs that trapped
         the kernel, by key, never solved again. */
      this.cards = [];
      this.gridVisible = new Set();
      this.gridQueue = new Set();
      this.gridGeneration = 0;
      this.gridJob = null;
      this.gridCache = new CardCache(CARD_CACHE);
      this.trappedCards = new Set();
      this.visible = true;
      this.build();
      this.select(this.catalog.presets[0].id);
      const { download, compile, started } = kernel.timing;
      const layout = this.openTime;
      this.badge(`WASM ${Math.round(download + compile + layout)} ms`,
        `WASM ready: download ${download.toFixed(0)} ms, compile ${compile.toFixed(0)} ms, first layout ${layout.toFixed(1)} ms`);
      host.dataset.ready = `${Math.round(performance.now() - started)}`;
    }

    build() {
      const button = (text, title, onclick) => el('button', { type: 'button', class: 'lp-button', title, onclick }, text);
      this.presets = el('select', { onchange: () => this.select(this.presets.value) },
        ...this.catalog.presets.map((preset) => el('option', { value: preset.id }, preset.title)));
      this.summary = el('p', { class: 'lp-summary' });
      /* Shown only for a source with several graphs. */
      this.graphPicker = el('select', {
        'aria-label': 'Graph', onchange: () => this.selectGraph(Number(this.graphPicker.value)),
      });
      this.previousGraph = button('‹', 'Previous graph', () => this.selectGraph(this.graphIndex - 1));
      this.nextGraph = button('›', 'Next graph', () => this.selectGraph(this.graphIndex + 1));
      this.graphBar = el('div', { class: 'lp-bar lp-graph-bar', hidden: true },
        el('span', { class: 'lp-graph-label' }, 'Graph'), this.previousGraph, this.graphPicker, this.nextGraph);
      const { signal } = this.lifetime;
      const edited = debounce(() => {
        this.editPending = false;
        this.followCaret();
        this.reopen();
      }, EDIT_DELAY);
      const tuned = debounce(() => this.reopen(), SLIDER_DELAY);
      this.pending = [edited, tuned];
      this.editor = new Editor(() => {
        this.edited = true;
        this.sourceEdited = true;
        this.editPending = true;
        /* The cards still being drawn are of the source before. */
        if (this.mode === 'grid') { this.stopGrid(); this.gridStale = true; }
        edited();
      }, signal);
      this.editor.onCaret = (caret) => this.caretMoved(caret);
      this.settings = new Settings(this.catalog.defaults, tuned);

      this.solvers = segments('Solver', {
        impred: ['ImPrEd', 'Crossing-free forces from a planar embedding; vertices can be dragged'],
        force: ['Force', 'Springs and repulsion, flattened from three dimensions; vertices can be dragged'],
        anneal: ['Anneal', 'The force energy with thermal moves that untangle crossings; vertices can be dragged'],
        layered: ['Layered', 'Ranks along the arrows, solved at once'],
      }, (solver) => this.setSolver(solver));
      this.modes = segments('View', {
        live: ['Live', 'Watch and steer the solver'],
        styled: [[el('span', { class: 'lp-wide-only' }, 'Styled '), 'SVG'], "Linnest's native SVG of the same positions, with hover details and selection"],
        grid: ['Grid', 'Every graph of the source at once; click one to open it'],
      }, (mode) => this.setMode(mode));
      /* Only a source with several graphs has a grid. */
      this.gridButton = this.modes.querySelector('[data-value="grid"]');
      this.gridButton.hidden = true;
      this.shapes = segments('Cross-section shape', {
        strip: ['Strip', 'The amplitude and its conjugate, side by side'],
        annulus: ['Annulus', 'Glue the initial state and roll the strip up'],
      }, (shape) => this.setAnnulus(shape === 'annulus'));

      this.pause = button('Pause', 'Hold the solver', () => this.setPaused(!this.paused));
      this.reheat = button('Reheat', 'Warm the solver up again from the current positions', () => {
        this.attempt(() => {
          this.kernel.call('pg_reheat', this.drawing.handle, 0.25);
          this.resume();
        });
      });
      this.restart = button('Restart', 'Solve again from the start', () => { this.setPaused(false); this.reopen(); });
      this.fit = button('Fit', 'Fit the drawing into the stage', () => this.stage.fit());
      this.unpin = button('Unpin all', 'Release every pinned vertex', () => this.attempt(() => {
        this.kernel.request('pg_clear_pins', this.drawing.handle);
        this.pins.clear();
        this.carriedPins = [];
        this.resume();
      }));
      this.unpin.classList.add('lp-unpin');
      const copy = (label, name, title) => {
        const element = button(label, title, () => this.attempt(async () => {
          const copied = await copyText(this.export(name), this.lifetime.signal);
          if (!this.closed && copied !== false) this.confirm(element, label);
        }));
        element.dataset.export = name;
        return element;
      };
      const exports = el('div', { class: 'lp-exports', role: 'group', 'aria-label': 'Export' },
        copy('Copy SVG', 'svg', 'Copy a static, themed SVG of this drawing'),
        button('Download SVG', 'Save an interactive, self-contained SVG', () => this.attempt(() => this.download())),
        copy('Copy Typst', 'typst', 'Copy a Typst document that lays out and draws this graph'),
        copy('Copy DOT', 'dot', 'Copy the DOT source with pinned vertex positions'));

      this.stage = new Stage({
        wake: () => this.wake(),
        resize: () => this.resized(),
        lift: (item) => this.lift(item),
        drag: (item, target) => this.drag(item, target),
        drop: () => this.drop(),
        nudge: (item, direction) => this.nudge(item, direction),
        togglePin: (node) => this.togglePin(node),
      }, signal);
      this.styled = el('div', { class: 'lp-styled', hidden: true });
      this.grid = el('div', { class: 'lp-grid', hidden: true, role: 'region', 'aria-label': 'All graphs' });
      this.gridObserver = until(signal, new IntersectionObserver((entries) => this.cardsSeen(entries), {
        root: this.grid, rootMargin: '25% 0px',
      }));
      this.hint = el('p', { class: 'lp-hint' });
      this.solverName = el('span', { class: 'lp-solver-name' });
      this.progressText = el('span');
      this.status = el('p', { class: 'lp-status', role: 'status', 'aria-live': 'off' }, this.solverName, this.progressText);
      this.timing = el('p', { class: 'lp-timing' });
      this.announce = el('p', { class: 'lp-announce', 'aria-live': 'polite' });
      this.controls = el('div', { class: 'lp-controls', role: 'group', 'aria-label': 'Solver' },
        this.pause, this.reheat, this.restart, this.fit);
      /* The styled SVG keeps its selection bar inside this element. */
      this.canvas = el('div', { class: 'lp-canvas', 'data-linnet-selection-dock': true },
        this.stage.element, this.styled, this.grid, this.controls, this.unpin, this.hint);
      this.host.replaceChildren(
        el('div', { class: 'lp-frame' },
          el('section', { class: 'lp-source', 'aria-label': 'Graph source' },
            el('div', { class: 'lp-bar lp-preset-bar' }, el('label', { class: 'lp-example' }, el('span', {}, 'Example'), this.presets)),
            this.graphBar,
            this.summary, this.editor.element, this.settings.element),
          el('section', { class: 'lp-view', 'aria-label': 'Drawing' },
            el('div', { class: 'lp-bar lp-view-bar' }, this.solvers, this.shapes, this.modes),
            this.canvas,
            el('div', { class: 'lp-footer' },
              el('div', { class: 'lp-meta' }, this.status, this.timing),
              exports))),
        this.announce);
      until(signal, new IntersectionObserver(([entry]) => {
        this.visible = entry.isIntersecting;
        if (this.visible) this.wake();
      })).observe(this.host);
      until(signal, new ResizeObserver(() => this.fitStyled())).observe(this.styled);
      const dockObserver = until(signal, new ResizeObserver(() => this.syncStyledDock()));
      let dockedBar = null;
      const watchDock = () => {
        const bar = this.canvas.querySelector(':scope > .linnet-selection-popup');
        if (bar !== dockedBar) {
          if (dockedBar) dockObserver.unobserve(dockedBar);
          dockedBar = bar;
          if (dockedBar) dockObserver.observe(dockedBar);
        }
        this.syncStyledDock();
      };
      until(signal, new MutationObserver(watchDock)).observe(this.canvas, { childList: true });
    }

    /** Stop for good: the page that held this playground is going away. The
        kernel stays loaded for the next playground; this drawing leaves it. */
    destroy() {
      if (this.lifetime.signal.aborted) return;
      this.lifetime.abort();
      cancelAnimationFrame(this.scheduled);
      this.scheduled = 0;
      this.stopGrid();
      clearTimeout(this.caretTimer);
      clearTimeout(this.nudgeTimer);
      this.cancelPending();
      this.styled.replaceChildren();
      if (this.drawing) {
        try {
          this.kernel.call('pg_drop', this.drawing.handle);
        } catch {
          /* A trapped kernel restarts with the next playground. */
        }
      }
      this.drawing = null;
      this.dragging = null;
    }

    get closed() { return this.lifetime.signal.aborted; }

    badge(text, title) {
      this.timing.textContent = text;
      this.timing.title = title;
    }

    // -------------------------------------------------------- Drawing

    select(id) {
      const preset = this.catalog.presets.find((candidate) => candidate.id === id);
      this.preset = preset;
      this.edited = false;
      this.cancelPending();
      clearTimeout(this.caretTimer);
      this.presets.value = id;
      this.summary.textContent = preset.summary;
      this.editor.value = preset.dot;
      this.graphIndex = 0;
      this.solver = preset.solver;
      this.annulus = false;
      this.paused = false;
      this.reopen({ keepPins: false });
    }

    /** Drop the edit and the settings change still waiting to redraw. */
    cancelPending() {
      for (const task of this.pending) task.cancel();
      this.editPending = false;
    }

    /** Open the editor's graph; on a mistake, keep the last valid drawing. Pinned
        vertices stay where they are, unless `keepPins` is false or the source
        was edited since the last drawing opened. The layered solver pins
        nothing, so `carriedPins` keeps the last spring drawing's pins through
        it for the next spring solver; a new preset, a source edit or Unpin all
        forgets them. */
    reopen(options) {
      if (this.closed) return;
      this.attempt(() => this.openCurrent(options));
    }

    /** `reopen`, throwing the mistake instead of showing it. */
    openCurrent({ keepPins = true } = {}) {
      clearTimeout(this.caretTimer);
      this.settings.show(this.solver);
      this.solvers.select(this.solver);
      // An edited source never takes the pins of the drawing it replaces,
      // even when a settings change reopens it before the edit's own turn,
      // and nor does another graph of the source, after a switch to it failed.
      const sameGraph = this.drawing?.graph_index === this.graphIndex;
      if (!keepPins || this.sourceEdited || !sameGraph) this.carriedPins = [];
      else if (this.request?.solver !== 'layered') {
        this.carriedPins = this.pins.size ? this.kernel.request('pg_pins', this.drawing.handle).pins : [];
      }
      const pins = this.solver === 'layered' ? [] : this.carriedPins;
      try {
        this.open({
          dot: this.editor.value, graph: this.graphIndex, solver: this.solver,
          options: this.settings.options(this.solver), pins,
        });
      } catch (error) {
        if (error instanceof InputError && !error.outline) this.sourceFailed();
        throw error;
      }
      this.sourceEdited = false;
      this.editor.showError(null);
    }

    /** A source that does not parse lists no graphs: forget the stale ones until it
        does again, keeping the selected graph for then. The grid closes on the last
        drawing that opened, and comes back with the graphs. */
    sourceFailed() {
      this.graphs = [];
      this.graphBar.hidden = true;
      this.gridButton.hidden = true;
      this.markGraph();
      if (this.mode !== 'grid') return;
      this.gridSuspended = true;
      this.switchMode(this.singleMode);
      this.showDrawing('grid');
    }

    /** Whether the open drawing is the one the editor, the graph selected, the solver
        and its settings ask for now. */
    drawingMatchesCurrent() {
      return Boolean(this.drawing) && this.drawing.graph_index === this.graphIndex
        && this.request?.dot === this.editor.value
        && this.requestSettings === settingsKey(this.solver, this.settings.options(this.solver));
    }

    open(request) {
      const started = performance.now();
      const drawing = this.kernel.open(request);
      this.openTime = performance.now() - started;
      if (this.drawing) this.kernel.call('pg_drop', this.drawing.handle);
      this.request = request;
      /* The settings are those of the settings panel, which change in place. */
      this.requestSettings = settingsKey(request.solver, request.options);
      this.drawing = drawing;
      this.dragging = null;
      this.progress = 0;
      this.pins = new Set(drawing.nodes.flatMap((node, index) => (node.pinned && !node.fixed ? [index] : [])));
      this.showGraphs({ graphIndex: drawing.graph_index, graphs: drawing.graphs });
      /* The grid keeps the shape for the cross sections among its graphs. */
      if (!drawing.supports_annulus && this.mode !== 'grid') this.annulus = false;
      this.roll = this.annulus && drawing.supports_annulus ? 1 : 0;
      this.stage.open(drawing);
      this.stage.following = true;
      if (this.roll) this.kernel.call('pg_set_roll', drawing.handle, 1);
      this.show(this.roll ? this.kernel.request('pg_frame', drawing.handle) : drawing.frame);
      if (this.mode === 'styled' || (reducedMotion.matches && this.mode === 'live')) this.finish();
      if (this.mode === 'styled') this.renderStyled();
      this.sync();
      this.wake();
    }

    /** Draw another graph of the source with the same solver and settings, and show
        its source. Its vertices are not those of the graph before, so no pins
        carry over. The grid only marks its card. */
    selectGraph(index) {
      clearTimeout(this.caretTimer);
      if (index === this.graphIndex || index < 0 || index >= this.graphs.length) return;
      this.revealGraph(index);
      if (this.mode === 'grid') { this.pickCard(index); return; }
      this.graphIndex = index;
      this.reopen({ keepPins: false });
    }

    /** List the graphs of the source; the bar and the grid show only for several.
        A source that gains graphs opens in the grid, as does one that had it open
        before it stopped parsing, and one left with a single graph returns to the
        view the reader chose last. */
    showGraphs({ graphIndex, graphs }) {
      const before = this.outlineCount;
      const resume = this.gridSuspended;
      const count = graphs.length;
      this.outlineCount = count;
      this.gridSuspended = false;
      this.graphIndex = graphIndex;
      this.graphs = graphs;
      this.graphBar.hidden = count <= 1;
      this.graphPicker.replaceChildren(...graphs.map(({ index, name, nodes, edges }) => el('option', { value: index },
        `${index + 1} / ${count} · ${name ?? `Graph ${index + 1}`} (${nodes}v · ${edges}e)`)));
      this.gridButton.hidden = count <= 1;
      if (count > 1 && (before <= 1 || resume) && this.mode !== 'grid') {
        this.switchMode('grid');
      } else if (count <= 1 && this.mode === 'grid') {
        this.switchMode(this.singleMode);
      }
      this.markGraph();
      if (this.mode === 'grid') this.refreshGrid();
    }

    /** Mark the graph shown in the graph bar, the grid and the editor's gutter. */
    markGraph() {
      const count = this.graphs.length;
      const index = this.graphIndex;
      this.graphPicker.value = index;
      this.previousGraph.disabled = index <= 0;
      this.nextGraph.disabled = index >= count - 1;
      for (const card of this.cards) {
        const active = card.index === index;
        card.element.classList.toggle('lp-active', active);
        if (active) card.open.setAttribute('aria-current', 'true');
        else card.open.removeAttribute('aria-current');
      }
      const span = count > 1 ? this.spanOf(index) : null;
      this.editor.setActiveLines(span ? span.line : null, span?.endLine);
    }

    /** The graphs of the editor's source, read again only when it changed. */
    get spans() {
      const source = this.editor.value;
      if (source !== this.spannedSource) {
        this.spannedSource = source;
        this.spanList = graphSpans(source);
      }
      return this.spanList;
    }

    /** Where graph `index` is in the source, if the editor's graphs are the kernel's. */
    spanOf(index) {
      const { spans } = this;
      return spans.length === this.graphs.length ? spans[index] ?? null : null;
    }

    /** Scroll the editor to graph `index`, and with `focus`, put the caret there. */
    revealGraph(index, { focus = false } = {}) {
      const span = this.spanOf(index);
      if (span) this.editor.reveal(span.headerStart, { focus });
    }

    /** The caret went to `caret`: show the graph around it. The grid marks its card
        at once; a drawing follows once the caret rests, unless an edit is still to
        redraw, in which case the edit's own redraw follows it. */
    caretMoved(caret) {
      clearTimeout(this.caretTimer);
      if (this.graphs.length <= 1 || this.spans.length !== this.graphs.length) return;
      const index = graphAt(this.spans, caret);
      if (index === this.graphIndex) return;
      if (this.mode === 'grid') { this.pickCard(index); return; }
      this.caretTimer = setTimeout(() => {
        if (this.closed || this.editPending || this.mode === 'grid' || index === this.graphIndex) return;
        if (this.spans.length !== this.graphs.length || graphAt(this.spans, this.editor.input.selectionStart) !== index) return;
        this.graphIndex = index;
        this.reopen({ keepPins: false });
      }, CARET_DELAY);
    }

    /** Before an edit redraws, select the graph that holds the caret, so that lines
        added or removed above it do not leave another graph shown. */
    followCaret() {
      if (document.activeElement !== this.editor.input || this.spans.length <= 1) return;
      this.graphIndex = graphAt(this.spans, this.editor.input.selectionStart);
    }

    // -------------------------------------------------------- Grid

    /** Mark card `index` as the graph shown, without solving it, and scroll it into view. */
    pickCard(index) {
      this.graphIndex = index;
      this.markGraph();
      this.scrollToCard(index);
    }

    /** Scroll card `index` into the grid's view; the page stays where it is. */
    scrollToCard(index) {
      const card = this.cards[index]?.element;
      if (!card) return;
      const { grid } = this;
      const margin = 12;
      if (card.offsetTop < grid.scrollTop) grid.scrollTop = card.offsetTop - margin;
      else if (card.offsetTop + card.offsetHeight > grid.scrollTop + grid.clientHeight) {
        grid.scrollTop = card.offsetTop + card.offsetHeight - grid.clientHeight + margin;
      }
    }

    /** Open graph `index` in the view the reader chose last, and show its source.
        A graph that cannot be drawn stays in the grid with its source in focus. */
    openCard(index) {
      const card = this.cards[index];
      if (!card?.pending && card?.entry?.error) { this.pickCard(index); this.revealGraph(index, { focus: true }); return; }
      this.graphIndex = index;
      this.markGraph();
      this.revealGraph(index);
      this.setMode(this.singleMode);
    }

    /** One graph's card: a header with its line button, and a button that opens it
        around a picture of the graph, in which nothing takes the focus. */
    card(index) {
      const title = el('span', { class: 'lp-card-title' });
      const counts = el('span', { class: 'lp-card-counts' });
      const line = el('button', {
        type: 'button', class: 'lp-card-line',
        onclick: () => {
          this.pickCard(index);
          this.revealGraph(index, { focus: true });
        },
      });
      const preview = el('span', { class: 'lp-card-preview', inert: true });
      const open = el('button', { type: 'button', class: 'lp-card-open' }, preview);
      /* A click anywhere else on the card opens it too; the keyboard has the button. */
      const element = el('article', {
        class: 'lp-card', 'data-graph': index,
        onclick: (event) => { if (!event.target.closest('.lp-card-line')) this.openCard(index); },
      }, el('div', { class: 'lp-card-head' }, title, counts, line), open);
      return { index, element, title, counts, line, open, preview, base: null, entry: null, pending: false };
    }

    /** Lay the cards out for the graphs of the source. A card whose graph, solver,
        settings and shape are unchanged keeps its drawing; the others come from the
        cache or are drawn once they are on screen. */
    refreshGrid() {
      const job = this.gridJob;
      this.stopGrid({ keepJob: true });
      this.gridStale = false;
      this.grid.hidden = false;
      if (this.graphError) this.editor.showError(null);
      const source = this.editor.value;
      const { solver } = this;
      const options = this.settings.options(solver);
      const settings = settingsKey(solver, options);
      this.gridSettings = { solver, options: structuredClone(options) };
      const before = this.cards.length;
      while (this.cards.length > this.graphs.length) {
        const { element, index } = this.cards.pop();
        this.gridObserver.unobserve(element);
        this.gridVisible.delete(index);
        element.remove();
      }
      while (this.cards.length < this.graphs.length) {
        const card = this.card(this.cards.length);
        this.cards.push(card);
        this.grid.append(card.element);
        this.gridObserver.observe(card.element);
      }
      this.grid.classList.toggle('lp-grid-many', this.graphs.length > 4);
      this.gridStats = { drawn: 0, cached: 0, time: 0 };
      for (const card of this.cards) {
        const { index, nodes, edges, name } = this.graphs[card.index];
        const span = this.spanOf(index);
        const label = `${index + 1} · ${name ?? `Graph ${index + 1}`}`;
        card.title.textContent = label;
        card.title.title = label;
        card.counts.textContent = `${nodes}v · ${edges}e`;
        card.line.hidden = !span;
        if (span) {
          card.line.textContent = `L${span.line}`;
          card.line.title = `Show graph ${index + 1} in the editor, from line ${span.line}`;
        }
        card.open.setAttribute('aria-label', `Open graph ${label}, ${plural(nodes, 'vertex', 'vertices')}, ${plural(edges, 'edge', 'edges')}`);
        /* A card lays out its graph's own text alone, which is then its key, so that
           no other graph's mistake reaches it; only while the editor reads the
           graphs differently from the kernel does it take the whole source. */
        card.request = span ? { dot: source.slice(span.headerStart, span.end), graph: 0 } : { dot: source, graph: index };
        card.base = `${span ? card.request.dot : `${source}\0${index}`}\0${settings}`;
        card.mayRoll = setsCut(card.request.dot);
        const entry = this.gridCache.find(card.base, this.annulus);
        if (entry) {
          if (entry !== card.entry) this.paintCard(card, entry);
          else this.settleCard(card);
          card.element.dataset.source = 'cache';
          this.gridStats.cached += 1;
        } else {
          card.pending = true;
          card.element.classList.add('lp-pending');
          card.element.dataset.source = 'pending';
          if (!card.entry) card.preview.replaceChildren(el('span', { class: 'lp-card-wait' }, 'Laying out…'));
          if (this.gridVisible.has(index) && job?.card !== card) this.gridQueue.add(index);
        }
      }
      /* The card being solved goes on if its graph and settings are the same. */
      if (job && (job.card !== this.cards[job.card.index] || job.base !== job.card.base || !job.card.pending)) {
        this.dropGridJob();
        if (this.cards.includes(job.card) && job.card.pending && this.gridVisible.has(job.card.index)) {
          this.gridQueue.add(job.card.index);
        }
      }
      this.markGraph();
      /* A grid built anew shows the graph selected, such as the last one of a source
         pasted with the caret at its end. */
      if (this.cards.length !== before) this.scrollToCard(this.graphIndex);
      this.syncGridShapes();
      this.pumpGrid();
      this.writeStatus();
    }

    /** Cards that came into view or left it. */
    cardsSeen(entries) {
      for (const { target, isIntersecting } of entries) {
        const index = Number(target.dataset.graph);
        const card = this.cards[index];
        if (isIntersecting) this.gridVisible.add(index);
        else this.gridVisible.delete(index);
        if (card?.element !== target) continue;
        if (isIntersecting && card.pending && !this.gridStale && this.gridJob?.card !== card) this.gridQueue.add(index);
        else this.gridQueue.delete(index);
      }
      this.pumpGrid();
      if (this.mode === 'grid') this.writeStatus();
    }

    /** Solve the queued cards, the graph shown first, one card at a time and a slice
        of each animation frame at a time. */
    pumpGrid() {
      if (this.gridFrame || this.closed || this.gridStale || this.restarting || this.mode !== 'grid') return;
      if (!this.gridJob && !this.gridQueue.size) return;
      const generation = this.gridGeneration;
      this.gridFrame = requestAnimationFrame(() => {
        this.gridFrame = 0;
        if (generation !== this.gridGeneration || this.closed || this.gridStale || this.mode !== 'grid') return;
        const started = performance.now();
        const deadline = started + GRID_SLICE;
        let card = null;
        try {
          while ((this.gridJob || this.gridQueue.size) && performance.now() < deadline) {
            card = this.gridJob?.card ?? this.nextCard();
            if (!this.gridJob) this.startCard(card);
            if (this.gridJob) this.stepCard(deadline);
          }
        } catch (error) {
          if (!(error instanceof KernelError)) throw error;
          this.cardTrapped(card, error);
          return;
        }
        this.gridStats.time += performance.now() - started;
        this.syncGridShapes();
        this.writeStatus();
        if (this.gridJob || this.gridQueue.size) this.pumpGrid();
        else if (this.gridStats.drawn) {
          const { drawn, cached, time } = this.gridStats;
          this.badge(`Grid ${Math.round(time)} ms`,
            `Grid: ${plural(drawn, 'graph', 'graphs')} drawn in ${time.toFixed(0)} ms, ${cached} from the cache`);
        }
      });
    }

    /** The queued card to solve next: the graph shown, or the first. */
    nextCard() {
      const index = this.gridQueue.has(this.graphIndex) ? this.graphIndex : Math.min(...this.gridQueue);
      this.gridQueue.delete(index);
      return this.cards[index];
    }

    /** Open a card's graph as the grid's drawing in progress, or show why it cannot be. */
    startCard(card) {
      if (this.trappedCards.has(card.base)) { this.finishCard(card, TRAPPED_CARD, true); return; }
      const { solver, options } = this.gridSettings;
      const started = performance.now();
      try {
        const drawing = this.kernel.open({ ...card.request, solver, options, pins: [] });
        this.gridJob = {
          card, base: card.base, handle: drawing.handle, frame: drawing.frame,
          supportsAnnulus: drawing.supports_annulus, spent: performance.now() - started, batch: 1,
        };
      } catch (error) {
        if (!(error instanceof InputError)) throw error;
        /* A mistake of the graph's own is kept with it; one of a source that does
           not parse belongs to no graph. */
        this.finishCard(card, { error: error.message }, Boolean(error.outline));
      }
    }

    /** Step the drawing in progress until `deadline`, in batches sized to a fraction of
        the slice. Once it settles, or took its whole limit, draw it and close it: an
        unsettled drawing is shown as such and never cached. */
    stepCard(deadline) {
      const job = this.gridJob;
      const rolled = Number(this.annulus && job.supportsAnnulus);
      try {
        while (!job.frame.done && job.spent < CARD_LIMIT) {
          const started = performance.now();
          if (started >= deadline) return;
          job.frame = this.kernel.request('pg_step', job.handle, job.batch);
          const took = performance.now() - started;
          job.spent += took;
          job.batch = clamp(Math.round(job.batch * GRID_SLICE / 4 / Math.max(took, 0.05)), 1, Math.min(50, 2 * job.batch));
        }
        if (rolled) {
          this.kernel.call('pg_set_roll', job.handle, 1);
          this.kernel.request('pg_frame', job.handle);
        }
        const { svg: picture } = this.kernel.request('pg_render_svg', job.handle, rolled, 0);
        const settled = job.frame.done;
        this.dropGridJob();
        this.finishCard(job.card, { svg: picture, supportsAnnulus: job.supportsAnnulus, settled }, settled, rolled);
      } catch (error) {
        if (!(error instanceof InputError)) throw error;
        this.dropGridJob();
        this.finishCard(job.card, { error: error.message }, true, rolled);
      }
    }

    /** Show a card that is done, and keep it in the cache with `cache`. */
    finishCard(card, entry, cache, rolled = 0) {
      if (cache) this.gridCache.set(`${card.base}\0${rolled}`, entry);
      this.paintCard(card, entry);
      card.element.dataset.source = 'render';
      this.gridStats.drawn += 1;
    }

    /** Close the drawing in progress. */
    dropGridJob() {
      const job = this.gridJob;
      this.gridJob = null;
      if (!job) return;
      try {
        this.kernel.call('pg_drop', job.handle);
      } catch {
        /* A trapped kernel restarts; see `cardTrapped`. */
      }
    }

    /** A card's graph trapped the kernel: mark it failed for good, restart the kernel,
        and go on with the other cards (or reopen the focused view if the reader left Grid). */
    async cardTrapped(card, error) {
      console.error(error);
      /* Its handle died with the kernel. */
      this.gridJob = null;
      this.stopGrid();
      if (card) {
        this.trappedCards.add(card.base);
        this.finishCard(card, TRAPPED_CARD, true);
      }
      this.request = null;
      this.drawing = null;
      this.dragging = null;
      this.restarting = true;
      try {
        await this.kernel.restart();
      } finally {
        this.restarting = false;
      }
      if (this.closed) return;
      if (this.mode === 'grid') {
        if (!this.gridStale) this.refreshGrid();
      } else {
        this.reopen({ keepPins: false });
      }
    }

    /** Show a drawn card: its SVG fitted to the tile, or why it cannot be drawn. */
    paintCard(card, entry) {
      card.entry = entry;
      this.settleCard(card);
      const partial = entry.settled === false;
      card.element.classList.toggle('lp-card-failed', Boolean(entry.error));
      card.element.classList.toggle('lp-card-partial', partial);
      card.element.dataset.settled = `${!partial}`;
      card.open.title = partial ? 'Still settling: open it to finish the layout' : '';
      if (entry.error) {
        card.preview.replaceChildren(el('span', { class: 'lp-card-error', title: entry.error }, entry.error));
        return;
      }
      card.preview.innerHTML = entry.svg;
      /* Inert already keeps the focus out; links keep out of the tab order anyway. */
      for (const link of card.preview.querySelectorAll('a[href], [tabindex]')) link.setAttribute('tabindex', '-1');
      const drawing = card.preview.querySelector('svg');
      if (!drawing) return;
      /* No larger than the live stage would draw it. */
      const { width, height } = drawing.viewBox.baseVal;
      const most = MAX_FIT_SCALE / 13.5;
      drawing.removeAttribute('width');
      drawing.removeAttribute('height');
      drawing.setAttribute('aria-hidden', 'true');
      drawing.setAttribute('focusable', 'false');
      drawing.style.maxWidth = `${width * most}px`;
      drawing.style.maxHeight = `${height * most}px`;
    }

    /** A card no longer waits, whether drawn now or already. */
    settleCard(card) {
      card.pending = false;
      card.element.classList.remove('lp-pending');
    }

    /** Offer the shapes while any graph of the source is a cross section: a drawn card
        knows, and one still to draw is if it pairs seams. */
    syncGridShapes() {
      if (this.mode !== 'grid') return;
      const rolls = this.cards.some((card) => (card.pending || !card.entry ? card.mayRoll
        : Boolean(card.entry.supportsAnnulus)));
      this.shapes.hidden = !rolls;
      this.shapes.select(this.annulus ? 'annulus' : 'strip');
    }

    /** Stop drawing cards, and close the one in progress unless `keepJob`; the next
        refresh starts again. */
    stopGrid({ keepJob = false } = {}) {
      this.gridGeneration += 1;
      cancelAnimationFrame(this.gridFrame);
      this.gridFrame = 0;
      this.gridQueue.clear();
      if (!keepJob) this.dropGridJob();
    }

    leaveGrid() {
      this.stopGrid();
      this.gridObserver.disconnect();
      this.gridVisible.clear();
      this.grid.replaceChildren();
      this.cards = [];
    }

    writeGridStatus() {
      const total = this.cards.length;
      const done = this.cards.filter((card) => !card.pending).length;
      const nodes = this.graphs.reduce((sum, graph) => sum + graph.nodes, 0);
      const edges = this.graphs.reduce((sum, graph) => sum + graph.edges, 0);
      this.solverName.textContent = `${SOLVERS[this.solver]} · `;
      this.progressText.textContent = this.gridQueue.size || this.gridJob ? `rendering ${done} / ${total} graphs…`
        : `${plural(total, 'graph', 'graphs')} · ${nodes}v · ${edges}e`;
    }

    show(frame) {
      this.frame = frame;
      this.stage.draw(frame);
    }

    /** Run the solver to its end without showing every step. */
    finish() {
      const deadline = performance.now() + 1500;
      while (!this.frame.done && performance.now() < deadline) {
        this.show(this.kernel.request('pg_step', this.drawing.handle, 50));
      }
    }

    /** Run an action that may fail on the reader's input, or trap the kernel. */
    async attempt(action) {
      try {
        await action();
      } catch (error) {
        if (error instanceof InputError) {
          if (error.outline) {
            this.showGraphs(error.outline);
            this.sync();
          }
          /* The grid says why a graph cannot be drawn on its card. */
          this.graphError = Boolean(error.outline);
          this.editor.showError(this.graphError && this.mode === 'grid' ? null : error.message);
        }
        else if (error instanceof KernelError) await this.recover(error);
        else throw error;
      }
    }

    /** Restart the kernel after a trap and return to the last drawing that opened,
        unless that drawing already trapped once. */
    async recover(error) {
      console.error(error);
      const { request } = this;
      this.request = null;
      this.drawing = null;
      this.dragging = null;
      /* The card in progress closes with the kernel; the reopened drawing refreshes the grid. */
      this.gridJob = null;
      this.stopGrid();
      this.editor.showError('The layout engine stopped unexpectedly and was restarted.');
      await this.kernel.restart();
      if (this.closed || !request || request === this.trapped) return;
      this.trapped = request;
      this.open(request);
    }

    // -------------------------------------------------------- Animation

    /** Iterations per second of animation for the current solver. */
    get speed() {
      const { solver } = this;
      return SPEED[solver === 'anneal' ? this.settings.options(solver).method : solver];
    }

    get moving() {
      return Boolean(this.dragging) || (!this.paused && !this.frame.done);
    }

    /** Iterations due after `elapsed` milliseconds. A solver slower than the
        display waits frames for its next one, except under a drag, which
        follows the pointer at every frame. */
    due(elapsed) {
      this.progress += Math.min(elapsed, 50) / 1000 * this.speed;
      const iterations = Math.max(Number(Boolean(this.dragging)), Math.floor(this.progress));
      this.progress = Math.max(0, this.progress - iterations);
      return iterations;
    }

    wake() {
      if (this.scheduled || !this.drawing || this.mode !== 'live') return;
      this.scheduled = requestAnimationFrame((now) => {
        this.scheduled = 0;
        const elapsed = this.last && now - this.last < 200 ? now - this.last : 16;
        this.last = now;
        if (!this.visible || !this.drawing || this.mode !== 'live') { this.last = 0; return; }
        this.attempt(() => {
          if (this.tick(elapsed)) this.wake();
          else this.last = 0;
        });
      });
    }

    /** Advance one animation frame; true while anything still moves. */
    tick(elapsed) {
      const { handle } = this.drawing;
      const goal = this.annulus ? 1 : 0;
      const rolling = this.rollFrom !== undefined;
      if (rolling) {
        this.rollTime = reducedMotion.matches ? 1 : Math.min(1, this.rollTime + elapsed / 1000 / ROLL_SECONDS);
        this.roll = this.rollFrom + (goal - this.rollFrom) * smooth(this.rollTime);
        this.kernel.call('pg_set_roll', handle, this.roll);
        if (this.rollTime === 1) this.rollFrom = undefined;
      }
      const iterations = this.moving ? this.due(elapsed) : 0;
      if (iterations) {
        this.show(this.kernel.request('pg_step', handle, iterations));
        if (!this.moving) this.sync();
      } else if (rolling || this.frame.settling) {
        this.show(this.kernel.request('pg_frame', handle));
      }
      const gliding = this.stage.settle(elapsed);
      this.writeStatus();
      return this.moving || this.rollFrom !== undefined || this.frame.settling || gliding;
    }

    writeStatus() {
      if (this.mode === 'grid') { this.writeGridStatus(); return; }
      const { frame, drawing } = this;
      if (!drawing) return;
      const counts = `${drawing.nodes.length}v · ${drawing.edges.length}e`;
      const state = this.dragging ? 'dragging' : frame.done ? 'settled' : this.paused ? 'paused' : 'settling';
      const progress = this.solver === 'layered' ? 'layered'
        : `${state} #${frame.iteration} · Δ${frame.max_movement.toFixed(3)}`;
      this.solverName.textContent = `${SOLVERS[this.solver]} · `;
      this.progressText.textContent = `${progress} · ${counts}`;
    }

    // -------------------------------------------------------- Controls

    sync() {
      const live = this.mode === 'live';
      const grid = this.mode === 'grid';
      const { supports_annulus: rolls = false, supports_drag: draggable = false } = this.drawing ?? {};
      this.modes.select(this.mode);
      this.shapes.hidden = !rolls;
      this.shapes.select(this.annulus ? 'annulus' : 'strip');
      this.syncGridShapes();
      this.stage.element.hidden = !live || !this.drawing;
      this.styled.hidden = this.mode !== 'styled' || !this.drawing;
      this.grid.hidden = !grid;
      this.canvas.classList.toggle('lp-gridded', grid);
      this.controls.hidden = !live || !this.drawing;
      this.pause.hidden = !live || this.solver === 'layered';
      this.pause.textContent = this.paused ? 'Resume' : 'Pause';
      this.pause.disabled = Boolean(this.frame?.done) && !this.paused;
      this.reheat.hidden = !live || !draggable;
      this.fit.hidden = !live;
      this.unpin.hidden = !live || !this.pins.size;
      this.unpin.textContent = `Unpin all (${this.pins.size})`;
      if (this.drawing) this.stage.markPins(this.pins);
      /* Cards fill the grid to its bottom, so no hint floats over them. */
      this.hint.hidden = grid || !this.drawing;
      this.hint.textContent = !live ? 'Hover or click to inspect · Ctrl/⌘ + scroll to zoom'
        : draggable ? 'Drag vertices, edges, or legs · Double-click vertex to pin · Scroll to zoom'
          : 'Drag to pan · Scroll to zoom · Choose ImPrEd, Force or Anneal to drag vertices';
      this.reserve();
      this.writeStatus();
    }

    setSolver(solver) {
      if (solver === this.solver) return;
      this.solver = solver;
      this.paused = false;
      this.reopen();
    }

    setPaused(paused) {
      this.paused = paused;
      this.sync();
      this.wake();
    }

    setAnnulus(annulus) {
      if (annulus === this.annulus) return;
      this.annulus = annulus;
      this.stage.following = true;
      if (this.mode === 'grid') {
        /* Roll the open drawing too, for the exports and the view it opens in; the
           cross sections' cards redraw. */
        this.rollFrom = undefined;
        this.roll = annulus && this.drawing?.supports_annulus ? 1 : 0;
        if (this.drawing?.supports_annulus) {
          this.attempt(() => {
            this.kernel.call('pg_set_roll', this.drawing.handle, this.roll);
            this.show(this.kernel.request('pg_frame', this.drawing.handle));
          });
        }
        this.refreshGrid();
      } else if (this.mode === 'live') {
        this.rollFrom = this.roll;
        this.rollTime = 0;
      } else {
        this.rollFrom = undefined;
        this.roll = annulus ? 1 : 0;
        this.kernel.call('pg_set_roll', this.drawing.handle, this.roll);
        this.attempt(() => {
          this.show(this.kernel.request('pg_frame', this.drawing.handle));
          this.renderStyled();
        });
      }
      this.sync();
      this.wake();
    }

    setMode(mode) {
      if (mode === this.mode) return;
      clearTimeout(this.caretTimer);
      this.gridSuspended = false;
      const from = this.mode;
      this.switchMode(mode);
      if (mode === 'grid') {
        this.sync();
        this.refreshGrid();
        return;
      }
      /* The grid may have marked another graph than the one open, and the source,
         solver or settings may have changed since it opened: open the one asked for,
         which shows itself, or keep the last valid drawing on a mistake. */
      if (!this.drawingMatchesCurrent()) {
        this.cancelPending();
        this.reopen();
        if (this.drawingMatchesCurrent()) return;
      }
      this.showDrawing(from);
    }

    /** Swap the view, closing the grid or the styled SVG left behind. */
    switchMode(mode) {
      const from = this.mode;
      this.mode = mode;
      if (mode !== 'grid') this.singleMode = mode;
      if (from === 'grid') this.leaveGrid();
      if (mode !== 'styled') this.styled.replaceChildren();
    }

    /** Show the open drawing in the live or styled view. The grid rolls the drawing
        without drawing it and never steps it, so one from there is drawn again. */
    showDrawing(from) {
      if (this.drawing && !this.drawing.supports_annulus) this.annulus = false;
      this.sync();
      if (this.drawing) {
        this.attempt(() => {
          if (from === 'grid') {
            this.rollFrom = undefined;
            this.roll = this.annulus ? 1 : 0;
            if (this.drawing.supports_annulus) this.kernel.call('pg_set_roll', this.drawing.handle, this.roll);
            this.stage.following = true;
            this.show(this.kernel.request('pg_frame', this.drawing.handle));
            if (this.mode === 'styled' || reducedMotion.matches) this.finish();
            this.sync();
          }
          if (this.mode === 'styled') this.renderStyled();
        });
      }
      this.wake();
    }

    reserve() { this.stage.reserve([this.controls, this.unpin, this.hint]); }

    resized() {
      this.reserve();
      if (this.mode === 'live') this.wake();
    }

    // -------------------------------------------------------- Dragging

    lift(item) {
      if (!this.drawing) return;
      this.dragging = item;
      /* A pinned vertex moves with the pointer and is pinned where it lands. */
      if (item.kind === 'node' && this.pins.has(item.index)) {
        item.pinned = true;
        this.attempt(() => this.kernel.request('pg_set_pinned', this.drawing.handle, item.index, 0));
      }
      this.sync();
    }

    drag({ kind, index }, [x, y]) {
      if (!this.drawing) return;
      const { handle, seams } = this.drawing;
      const seam = kind === 'edge' && seams.find((pair) => pair.includes(index));
      if (seam) this.kernel.call('pg_set_drag_seam_pair', handle, seam[0], seam[1], x, y);
      else this.kernel.call(kind === 'node' ? 'pg_set_drag_node' : 'pg_set_drag_edge', handle, index, x, y);
      this.wake();
    }

    drop() {
      const item = this.dragging;
      if (!item) return;
      this.dragging = null;
      if (!this.drawing) return;
      this.attempt(() => {
        this.kernel.call('pg_clear_drag', this.drawing.handle);
        if (item.pinned) this.kernel.request('pg_set_pinned', this.drawing.handle, item.index, 1);
        this.show(this.kernel.request('pg_frame', this.drawing.handle));
        this.sync();
        this.wake();
      });
    }

    /** Move a vertex from the keyboard: a short drag by a fraction of an edge. */
    nudge(item, [dx, dy]) {
      if (!this.drawing) return;
      if (this.dragging && this.dragging !== this.nudged) return;
      clearTimeout(this.nudgeTimer);
      if (!this.dragging) this.lift(this.nudged = item);
      this.drag(item, [item.center[0] + 0.5 * dx, item.center[1] + 0.5 * dy]);
      this.nudgeTimer = setTimeout(() => this.drop(), 220);
    }

    togglePin(node) {
      if (!this.drawing || !this.drawing.supports_drag || this.drawing.nodes[node].fixed) {
        if (this.drawing?.nodes[node]?.fixed) this.announce.textContent = 'This vertex is pinned in the DOT source.';
        return;
      }
      this.attempt(() => {
        const pinned = !this.pins.has(node);
        this.kernel.request('pg_set_pinned', this.drawing.handle, node, Number(pinned));
        if (pinned) this.pins.add(node);
        else this.pins.delete(node);
        this.announce.textContent = `Vertex ${this.drawing.nodes[node].name} ${pinned ? 'pinned' : 'released'}`;
        if (pinned) this.sync();
        else this.resume();
      });
    }

    /** Run on after the kernel resumed a layout that may have finished or been
        paused: only a fresh frame says that there is something left to do. */
    resume() {
      this.show(this.kernel.request('pg_frame', this.drawing.handle));
      if (reducedMotion.matches) this.finish();
      this.setPaused(false);
    }

    // -------------------------------------------------------- Styled SVG and exports

    renderStyled() {
      const started = performance.now();
      const { svg: source } = this.kernel.request('pg_render_svg', this.drawing.handle, Number(this.annulus), 1);
      const rendered = performance.now() - started;
      this.styled.innerHTML = source;
      /* The viewer replaces the viewBox, so keep the drawing's own size. */
      const { width, height } = this.styled.querySelector('svg').viewBox.baseVal;
      this.styledBox = { width, height };
      this.fitStyled();
      /* Scripts only run when they are inserted as elements. */
      for (const inert of this.styled.querySelectorAll('script:not([type="application/json"])')) {
        const script = document.createElementNS(inert.namespaceURI, 'script');
        for (const { name, value } of inert.attributes) script.setAttribute(name, value);
        script.textContent = inert.textContent;
        inert.replaceWith(script);
      }
      this.badge(`SVG ${rendered.toFixed(1)} ms`, `SVG rendered in ${rendered.toFixed(1)} ms`);
    }

    /** Reserve the docked selection bar's rendered height so it never overlaps the SVG. */
    syncStyledDock() {
      if (this.closed) return;
      const bar = this.canvas.querySelector(':scope > .linnet-selection-popup');
      if (bar) {
        const height = bar.getBoundingClientRect().height;
        if (height > 0) {
          const maxReserve = Math.max(0, Math.floor(this.canvas.clientHeight - 80));
          const reserve = Math.min(Math.ceil(height + 14), maxReserve);
          this.styled.style.setProperty('--lp-styled-bottom', `${reserve}px`);
          this.fitStyled();
          return;
        }
      }
      if (this.styled.style.getPropertyValue('--lp-styled-bottom')) {
        this.styled.style.removeProperty('--lp-styled-bottom');
        this.fitStyled();
      }
    }

    /** Fit the styled SVG to its room in place, so its selection and cut survive. */
    fitStyled() {
      const drawing = this.styled.querySelector('svg');
      const { width, height } = this.styled.getBoundingClientRect();
      if (!drawing || width < 2 || height < 2) return;
      /* The SVG's own viewer owns zoom and height. Its 100% is the authored
         size, so set that to the size that fits here. */
      const box = this.styledBox;
      const scale = Math.min((width - 32) / box.width, (height - 32) / box.height, MAX_FIT_SCALE / 13.5);
      drawing.setAttribute('width', `${box.width * scale}px`);
      drawing.dataset.linnetViewportHeight = `${Math.floor(height)}`;
      drawing.linnetFitViewport?.();
    }

    /** The drawing of the graph shown, as the editor, solver and settings ask for it
        now. One that differs, such as another graph the grid marked or a source still
        to redraw, opens first; one from the grid, which never steps it, settles. */
    exported() {
      let reopened = false;
      if (!this.drawingMatchesCurrent()) {
        this.cancelPending();
        try {
          this.openCurrent();
        } catch (error) {
          if (!(error instanceof InputError)) throw error;
          if (error.outline) {
            this.showGraphs(error.outline);
            this.sync();
          }
          /* Said in the editor, even where the grid says it on a card, since the
             export did nothing. */
          throw new InputError(this.graphs.length > 1 ? `Graph ${this.graphIndex + 1}: ${error.message}` : error.message);
        }
        reopened = true;
      }
      if (this.mode === 'grid' || reopened) this.finish();
      return this.drawing;
    }

    export(name) {
      const { handle, supports_annulus: rolls } = this.exported();
      const annulus = Number(this.annulus && rolls);
      if (name === 'svg') return this.kernel.request('pg_render_svg', handle, annulus, 0).svg;
      if (name === 'typst') return this.kernel.request('pg_export_typst', handle, annulus).text;
      return this.kernel.request('pg_export_dot', handle, 0).text;
    }

    download() {
      const { handle, supports_annulus: rolls } = this.exported();
      const annulus = this.annulus && rolls;
      const { svg: source } = this.kernel.request('pg_render_svg', handle, Number(annulus), 1);
      const url = URL.createObjectURL(new Blob([source], { type: 'image/svg+xml' }));
      /* One of several graphs is named after itself, or its place in the source,
         as the drawing shown, not a graph that failed to open, knows them. */
      const { graphs, graph_index: graphIndex } = this.drawing;
      const graph = graphs.length > 1 ? graphs[graphIndex] : null;
      const slug = graph?.name?.toLowerCase().replace(/[^a-z0-9_-]+/g, '-').replace(/^-+|-+$/g, '');
      const name = graph ? slug || `graph-${graph.index + 1}` : this.edited ? 'graph' : this.preset.id;
      el('a', { href: url, download: `linnet-${name}${annulus ? '-annulus' : ''}.svg` }).click();
      setTimeout(() => URL.revokeObjectURL(url), 10_000);
    }

    confirm(button, label) {
      if (this.closed) return;
      clearTimeout(button.restore);
      button.style.minWidth = `${button.offsetWidth}px`;
      button.textContent = 'Copied!';
      this.announce.textContent = `${label.replace('Copy ', '')} copied to the clipboard`;
      button.restore = setTimeout(() => {
        if (this.closed) return;
        button.textContent = label;
        button.style.minWidth = '';
      }, 1500);
    }
  }

  async function copyText(text, signal) {
    try {
      await navigator.clipboard.writeText(text);
    } catch {
      if (signal?.aborted) return false;
      /* Insecure pages have no clipboard API. */
      const field = el('textarea', { readonly: true, style: 'position:fixed;inset:0 auto auto 0;opacity:0' });
      field.value = text;
      document.body.append(field);
      field.select();
      const copied = document.execCommand('copy');
      field.remove();
      if (!copied) throw new InputError('The browser did not allow copying to the clipboard.');
    }
    return true;
  }

  // ---------------------------------------------------------------- Mounting

  /* One kernel and one paint sheet serve every playground of this document,
     including the ones that a docs page swap brings back. */
  let kernelLoad = null;
  function loadKernel() {
    if (!kernelLoad) {
      kernelLoad = Kernel.load();
      kernelLoad.catch(() => { kernelLoad = null; });
    }
    return kernelLoad;
  }

  async function start(host, signal) {
    host.setAttribute('aria-busy', 'true');
    try {
      const kernel = await loadKernel();
      if (signal.aborted) return null;
      if (!document.querySelector('style[data-linnet-playground-paints]')) {
        document.head.append(el('style', { 'data-linnet-playground-paints': true }, kernel.catalog().stylesheet));
      }
      const playground = new Playground(host, kernel);
      host.playground = playground;
      signal.addEventListener('abort', () => {
        playground.destroy();
        delete host.playground;
        delete host.dataset.ready;
      }, { once: true });
      return playground;
    } catch (error) {
      if (signal.aborted) return null;
      /* Leave the page's own fallback in place and say what went wrong. */
      console.error(error);
      host.prepend(el('p', { class: 'lp-failed', role: 'alert' }, `The playground could not start: ${error.message}.`));
      return null;
    } finally {
      if (!signal.aborted) host.removeAttribute('aria-busy');
    }
  }

  const mounts = new WeakMap();

  /** Start the playground of `host` unless it runs already; aborting `signal`
      closes it. The docs site passes the signal of the page that shows it. */
  function mount(host, { signal } = {}) {
    let mounted = mounts.get(host);
    if (!mounted || mounted.lifetime.signal.aborted) {
      const lifetime = new AbortController();
      mounted = { lifetime, ready: start(host, lifetime.signal) };
      mounts.set(host, mounted);
    }
    if (signal) {
      const { lifetime } = mounted;
      if (signal.aborted) lifetime.abort();
      else signal.addEventListener('abort', () => lifetime.abort(), { once: true });
    }
    return mounted.ready;
  }

  /* `kernel()` resolves to the shared kernel for other drawings of the page, such
     as the homepage hero: `open`, `request` and `call` with the `pg_*` ABI. A
     restart after a trap closes every open drawing, so callers drop theirs on error. */
  const api = (window.LinnetPlayground ||= { mount, kernel: loadKernel });
  for (const host of document.querySelectorAll('[data-linnet-playground]')) api.mount(host);
})();
