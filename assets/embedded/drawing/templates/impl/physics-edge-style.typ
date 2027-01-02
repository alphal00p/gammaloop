// Internal physics edge-style implementation. Public users should import
// `../physics-edge-style.typ`.

#let _record-data(record) = {
  if type(record) != dictionary {
    (:)
  } else {
    let data = record.at("data", default: none)
    if type(data) == dictionary { data } else { (:) }
  }
}

#let _data-field(record, field, default) = {
  _record-data(record).at(field, default: default)
}

#let _edge-data-field(edge, field, default) = {
  edge.at(field, default: _data-field(edge, field, default))
}

#let _half-record(edge, half) = {
  let half-edge = edge.at(half + "-half-edge", default: none)
  if half-edge != none {
    half-edge
  } else {
    let value = edge.at(half, default: none)
    if type(value) == dictionary { value } else { none }
  }
}

#let _half-data-field(edge, half, field, default) = {
  _data-field(_half-record(edge, half), field, default)
}

#let _base-half-style(edge, half, options) = {
  let api = options.api
  let map = options.map
  let default = options.default
  let orientation-split = options.orientation-split
  let entry = (api.edge-entry)(edge, map: map, default: default)
  let source = entry.at("source", default: (:))
  let sink = entry.at("sink", default: source)
  let base = if half == "source" {
    source
  } else if orientation-split {
    sink
  } else {
    source
  }
  let has-source = edge.at("source-half-edge", default: none) != none
  let has-sink = edge.at("sink-half-edge", default: none) != none
  let needs-arrow = entry.at("fermion-arrow", default: false)
  let arrow-half = (
    needs-arrow
      and (
        (half == "source" and has-source) or (half == "sink" and has-sink)
      )
  )
  if arrow-half {
    (
      base
        + (
          mark: entry.at("fermion-arrow-mark", default: api.fermion-arrow-mark),
          mark-position: "center-if-dangling",
          mark-orientation: "edge",
        )
    )
  } else {
    base
  }
}

#let _orient-harpoon-end(mark, flip-outward) = {
  if type(mark) != dictionary { return mark }
  let end = mark.at("end", default: none)
  if type(end) == dictionary and end.at("harpoon", default: false) == true and not ("flip" in end) {
    mark + (end: end + (flip: flip-outward))
  } else if mark.at("harpoon", default: false) == true and not ("flip" in mark) {
    mark + (flip: flip-outward)
  } else {
    mark
  }
}

#let _single-end-mark(mark, arrow-stroke) = {
  if type(mark) == str {
    mark = mark.trim("\"")
    if mark == "none" { mark = none } else if mark == "auto" { mark = auto }
  }
  let base = (end: "straight", stroke: arrow-stroke, scale: 0.8)
  if mark == auto { base } else if mark == none { none } else if (
    type(mark) == dictionary
  ) {
    let clean = mark
    if clean.keys().contains("start") { let _ = clean.remove("start") }
    base + clean
  } else { base + (end: mark) }
}

// The edge's bend relative to its chord sets the preferred annotation side.
// Automatic placement may switch it; fixed external arrows retain it.
// Straight, dangling and closed edges use the signed offset.
#let _auto-arrow-side(edge, offset) = {
  let direction = if offset < 0 { -1 } else { 1 }
  let source = edge.at("source-node", default: none)
  let sink = edge.at("sink-node", default: none)
  let record = edge.at("edge", default: none)
  let point = if type(record) == dictionary {
    record.at("pos", default: none)
  } else { none }
  if type(point) == array { point = (x: point.at(0), y: point.at(1)) }
  if source != none and sink != none and point != none {
    let a = source.pos
    let b = sink.pos
    let cross = (b.x - a.x) * (point.y - a.y) - (b.y - a.y) * (point.x - a.x)
    if calc.abs(cross) > 1e-9 {
      direction *= if cross < 0 { -1 } else { 1 }
    }
  }
  if direction < 0 { "right" } else { "left" }
}

#let _momentum-keys = (
  "momentum-arrow-offset",
  "momentum-arrow-length",
  "momentum-arrow-ratio",
  "momentum-arrow-stroke",
  "momentum-arrow-mark",
  "momentum-arrow-side",
  "momentum-arrow-shift",
  "momentum-label-gap",
  "momentum-label-shift",
  "momentum-label-slide",
  "momentum-label-side",
  "momentum-label-anchor",
)

// Resolve momentum controls of one half: endpoint data, then edge data, then
// the style option. Arrow layers and half-edge label placement share this.
#let _momentum-options(edge, half, options, keys: _momentum-keys) = {
  for key in keys {
    let value = _half-data-field(edge, half, key, _edge-data-field(
      edge,
      key,
      options.at(key),
    ))
    if (
      key
        in (
          "momentum-arrow-offset",
          "momentum-arrow-length",
          "momentum-arrow-ratio",
          "momentum-arrow-shift",
          "momentum-label-gap",
          "momentum-label-shift",
        )
        and type(value) == str
    ) {
      let value-text = value.trim("\"")
      value = if value-text == "none" { none } else if value-text == "auto" {
        auto
      } else { float(value-text) }
    }
    if key == "momentum-label-slide" and type(value) == str {
      let value-text = value.trim("\"")
      assert(value-text in ("true", "false"), message: "momentum-label-slide must be true or false")
      value = value-text == "true"
    }
    options.insert(key, value)
  }
  options
}

#let _side-name(side) = if side == auto { "auto" } else { str(side).trim("\"") }

// The momentum-arrow side, `"left"` or `"right"` of source -> sink travel,
// from resolved `_momentum-options`.
#let _momentum-arrow-side(edge, options) = {
  let side = _side-name(options.momentum-arrow-side)
  assert(
    side in ("auto", "left", "right"),
    message: "momentum-arrow-side must be auto, left, or right",
  )
  if side == "auto" { _auto-arrow-side(edge, options.momentum-arrow-offset) } else { side }
}

#let _momentum-arrow-layer(edge, options) = {
  let side = _momentum-arrow-side(edge, options)
  // An automatic label side follows an explicit arrow side; after an
  // automatic arrow side, Linnest may still switch both together.
  let label-side = _side-name(options.momentum-label-side)
  if label-side == "auto" and _side-name(options.momentum-arrow-side) != "auto" {
    label-side = side
  }
  assert(label-side in ("auto", "left", "right"), message: "momentum-label-side must be auto, left, or right")
  let stroke = options.momentum-arrow-stroke
  if stroke == none { stroke = options.api.momentum-arrow-defaults.stroke }
  let offset = options.momentum-arrow-offset
  let anchor = options.momentum-label-anchor
  // Resolved sides are relative to source -> sink and shared with the label carrier.
  // Patterned carriers (wave/coil/zigzag) add their pattern amplitude so arrows
  // keep consistent visual clearance from crests as well as straight lines.
  // The gap is in graph units: to the box for auto, or to an explicit anchor.
  let pattern-pad = options.at("pattern-pad", default: 0.0)
  let geometry = (
    offset: (calc.abs(offset) + pattern-pad) * if side == "left" { 1 } else { -1 },
    offset-side: none,
    label-side: side,
    label-gap: options.momentum-label-gap,
    label-style: (
      anchor: if type(anchor) == str { anchor.trim("\"") } else { anchor },
    ),
  )
  let shift = options.momentum-arrow-shift
  let label-shift = options.momentum-label-shift
  // Auto clears the complete label box; explicit anchors use only the gap.
  // The full base carrier keeps label clamps independent of arrow length.
  // Linnest evaluates the offset arrow and label together for each candidate.
  let raw-mark = if options.show-mark {
    _single-end-mark(options.momentum-arrow-mark, stroke)
  } else { none }
  let arrow = geometry + (
    length: options.momentum-arrow-length,
    ratio: options.momentum-arrow-ratio,
    resolve-length: if options.momentum-arrow-ratio == none { "length" } else { "min" },
    shift: shift,
    stroke: stroke,
    pattern: none,
    mark: raw-mark,
    // A numeric end position uses Linnest's continuous paired-edge carrier,
    // keeping one arrowhead when a shift crosses the source/sink split.
    mark-position: 1,
    mark-orientation: "path",
    fixed-arrow: true,
  )
  let fixed-arrow = if raw-mark == none { arrow } else {
    arrow + (mark: _orient-harpoon-end(raw-mark, side == "right"))
  }
  (
    fixed-arrow,
    geometry + (
      offset: 0,
      length: none,
      ratio: none,
      resolve-length: "none",
      shift: 0,
      label-only: true,
      label: auto,
      label-shift: if label-shift == auto { shift } else { label-shift },
      label-slide: options.momentum-label-slide,
      label-side: if label-side == "auto" { auto } else { label-side },
      label-gap-tiers: ((extra: 0.30, bias: 0.10), (extra: 0.62, bias: 0.35)),
      label-arrow-avoid-edges: true,
      label-path: arrow,
    ),
  )
}

#let _half-style(edge, half, options) = {
  let style = _base-half-style(edge, half, options)
  let enabled = _edge-data-field(
    edge,
    "momentum-arrows",
    options.momentum-arrows,
  )
  if enabled not in (true, "true", "\"true\"") { return style }
  // Domain controls create particle, arrow, and label layers directly; generic
  // styles and decorations are composed once by Linnest after these defaults.
  let dangling = (
    edge.at("source-half-edge", default: none) == none
      or edge.at("sink-half-edge", default: none) == none
  )
  // Linnest draws one shared arrow from the source half's style on paired
  // edges, but paints each half's arrow separately when it carries no label
  // text. Both halves resolve the source half's overrides, as the half-edge
  // label callbacks do, so the painted halves never split across the edge.
  // A dangling edge's only half owns its arrow.
  options = _momentum-options(edge, if dangling { half } else { "source" }, options)
  let arrow-half = if edge.at("sink-half-edge", default: none) != none {
    "sink"
  } else { "source" }
  let pattern-pad = if style.at("pattern", default: none) != none {
    calc.abs(float(style.at("pattern-amplitude", default: 0)))
  } else { 0.0 }
  let layers = _momentum-arrow-layer(
    edge,
    options + (show-mark: half == arrow-half, pattern-pad: pattern-pad),
  )
  let anchor = _edge-data-field(edge, "label-anchor", none)
  if type(anchor) == str { anchor = anchor.trim("\"") }
  // Ordered external labels stay outside their endpoint at Linnest's solved
  // label position. Explicit momentum placement still selects the path carrier.
  if (
    dangling and (anchor == auto or type(anchor) == str)
      and options.momentum-arrow-shift == 0
      and options.momentum-label-shift == auto
      and options.momentum-label-anchor == auto
      and options.momentum-label-side in (auto, "auto", "\"auto\"")
  ) {
    layers = layers.slice(0, 1)
  } else {
    layers = layers.slice(1)
  }
  (style, ..layers)
}

#let source-style(edge, options) = _half-style(edge, "source", options)

#let sink-style(edge, options) = _half-style(edge, "sink", options)

#let _prefixed-content(prefix, value, api) = {
  if value == none {
    none
  } else if prefix == none {
    [#((api.text-value)(value))]
  } else {
    prefix + [#((api.text-value)(value))]
  }
}

#let _join-content(pieces, separator) = {
  let out = none
  let count = 0
  for piece in pieces {
    if piece != none {
      let inline-piece = if type(piece) == content and piece.func() == math.equation and piece.at("block", default: false) {
        math.equation(piece.body, block: false)
      } else {
        piece
      }
      if out == none {
        out = inline-piece
      } else {
        out = out + separator + inline-piece
      }
      count += 1
    }
  }
  out
}

#let _selected-label(edge, options) = {
  let api = options.api
  let particle = none
  if options.show-particle != false {
    particle = (api.edge-entry)(
      edge,
      map: options.map,
      default: options.default,
    ).at("label", default: none)
    if particle != none {
      particle = (api.label-content)(
        particle,
        edge,
        map: options.map,
        scope: options.scope,
      )
      if options.particle-prefix != none {
        particle = options.particle-prefix + particle
      }
    }
  }
  // Momentum lines: one, or a long routed sum split between two lines.
  let momentum = ()
  let term-count = 0
  if options.show-momentum {
    let ext-sum-lbl = options.at("external-sum-label", default: none)
    let terms = (api.momentum-terms)(edge, external-sum-label: ext-sum-lbl)
    if terms != none {
      term-count = terms.len()
    } else {
      term-count = 1
    }
    momentum = if terms == none {
      let value = (api.momentum-value)(edge)
      (if value == none { [$q_(#edge.eid)$] } else {
        (api.label-content)(value, edge, map: options.map, scope: options.scope)
      },)
    } else if (
      options.label-stack
        and options.label-stack-terms != none
        and terms.len() >= options.label-stack-terms
    ) {
      let split = calc.ceil(terms.len() / 2)
      (
        (api.momentum-sum)(terms.slice(0, split)),
        (api.momentum-sum)(terms.slice(split), continued: true),
      )
    } else { ((api.momentum-sum)(terms),) }
  }
  let indices = ()
  if options.show-edge-index {
    indices.push(_prefixed-content(
      options.edge-index-prefix,
      (api.edge-index)(edge, fields: options.edge-index-fields),
      api,
    ))
  }
  if options.show-half-edge-index {
    indices.push(_prefixed-content(
      options.half-edge-index-prefix,
      (api.dangling-half-edge-index)(edge),
      api,
    ))
  }
  let inline-limit = options.at("label-inline-terms", default: none)
  let keep-inline = (
    not options.label-stack
      or (inline-limit != none and momentum.len() <= 1 and term-count <= inline-limit)
  )
  let lines = if keep-inline {
    let line = _join-content((particle, ..momentum, ..indices), options.label-separator)
    if line == none { () } else { (line,) }
  } else {
    // The particle and any indices head the stack, above the momentum.
    let head = _join-content((particle, ..indices), options.label-separator)
    (if head == none { () } else { (head,) }) + momentum
  }
  if lines.len() == 0 { return none }
  let body = if lines.len() == 1 { lines.first() } else {
    grid(columns: 1, align: center, row-gutter: 0.45em, ..lines)
  }
  text(size: options.label-size, fill: options.label-fill)[#body]
}

#let edge-label(edge, options) = {
  let api = options.api
  // Explicit labels take precedence over generated particle/momentum portions.
  // Explicit false show flags suppress their portion, including all labels,
  // rather than falling through to the particle-map default.
  for (index, record) in (_record-data(edge), edge).enumerate() {
    for key in ("display-label", "label") {
      if (
        record.keys().contains(key) and (index == 0 or record.at(key) != none)
      ) {
        return (api.label-content)(
          record.at(key),
          edge,
          mode: options.typst-fields,
          map: options.map,
          scope: options.scope,
        )
      }
    }
  }
  _selected-label(edge, options)
}

#let _flag(value) = value in (true, "true", "\"true\"")

// Index families named as FeynKit's `HalfEdgeIndexKind` displays them.
#let _dual-kind = (
  fundamental: "antifundamental",
  antifundamental: "fundamental",
  sextet: "antisextet",
  antisextet: "sextet",
)

#let _color-kinds = (
  "3": "fundamental",
  "-3": "antifundamental",
  "6": "sextet",
  "-6": "antisextet",
  "8": "adjoint",
)

#let _code(value) = if type(value) == str { int(value.trim("\"")) } else { value }

/// The diagram half-edge ID of a half-edge callback record: explicit native
/// `diagram-hedge` endpoint data, then inspection identities, then the original
/// half-edge of an opened cut, then the drawn half-edge.
#let half-edge-id(half-edge) = {
  let data = half-edge.at("data", default: none)
  if type(data) == dictionary and data.at("diagram-hedge", default: none) != none {
    return data.at("diagram-hedge")
  }
  let side = half-edge.at("side", default: none)
  let edge = half-edge.at("edge", default: none)
  if type(edge) == dictionary and side in ("source", "sink") {
    // Keys may be present with a `none` value; fall through on either.
    let inspection = edge.at("inspection", default: none)
    if inspection == none { inspection = _record-data(edge).at("inspection", default: none) }
    if type(inspection) == dictionary {
      let id = inspection.at(side + "-hedge", default: none)
      if id != none { return id }
    }
  }
  // `graph.join` and `graph.join-edges` store `origin: none` on new halves.
  let origin = half-edge.at("origin", default: none)
  if origin != none { origin } else { half-edge.at("hedge", default: none) }
}

// Spenso's built-in index palettes as Typst math source: the eight Lorentz,
// fundamental and sextet labels, and the six bispinor and adjoint labels. Each
// length is coprime to the five lanes of `_alphabet-position`.
#let _mink-palette = ("italic(μ)", "italic(ν)", "italic(ρ)", "italic(σ)", "italic(λ)", "italic(τ)", "italic(κ)", "italic(ω)")
#let _cof-palette = ("i", "j", "k", "l", "m", "n", "r", "s")
#let _bis-palette = ("a", "b", "c", "d", "e", "f")
#let _cos-palette = ("I", "J", "K", "L", "M", "N", "R", "S")

// The Spenso slot of each index family, as FeynKit prints half-edge indices:
// its index palette, its representation and dimension, and the row of its
// index, which a dual slot reverses.
#let _index-families = (
  lorentz: (palette: _mink-palette, rep: "mink", dim: 4, row: "top", dual: false),
  bispinor: (palette: _bis-palette, rep: "bis", dim: 4, row: "bottom", dual: false),
  fundamental: (palette: _cof-palette, rep: "cof", dim: 3, row: "top", dual: false),
  antifundamental: (palette: _cof-palette, rep: "cof", dim: 3, row: "bottom", dual: true),
  adjoint: (palette: _bis-palette, rep: "coad", dim: 8, row: "top", dual: false),
  sextet: (palette: _cos-palette, rep: "cos", dim: 6, row: "top", dual: false),
  antisextet: (palette: _cos-palette, rep: "cos", dim: 6, row: "bottom", dual: true),
)

#let index-styles = ("alphabet", "graph", "raw")

#let index-style(style) = {
  assert(
    style in index-styles,
    message: "index-style must be \"alphabet\", \"graph\", or \"raw\", got " + repr(style),
  )
  style
}

#let _superscript-digits = "⁰¹²³⁴⁵⁶⁷⁸⁹".clusters()

// A label subscript as Symbolica prints it in Typst: one digit as a number,
// longer numbers as text.
#let _index-subscript(number) = {
  if number < 10 { "_(" + str(number) + ")" } else { "_(\"" + str(number) + "\")" }
}

// Whether `value` is a half-edge ID: a non-negative integer.
#let _is-hedge(value) = type(value) == int and value >= 0

// Whether `value` distinguishes a repeated index family: `none` or a positive
// integer.
#let _is-ordinal(value) = value == none or (type(value) == int and value >= 1)

// Spenso's `MAX_EXACT_RANKS` on the 64-bit targets of the native renderer:
// larger ranks are hashed into the upper half of their lane.
#let _exact-ranks = 281474976710656

// From this owner or paired local index `local + 1` on, a Cantor pair exceeds
// every exact rank; such a pair is never computed, so it cannot overflow.
#let _pair-limit = 33554432

// Spenso's `stable_hash`, 64-bit FNV-1a, modulo `_exact-ranks` = 2^48, the only
// part that positions use. The low 48 bits of each step depend only on the low
// 48 bits of the state, so the state stays below 2^48, and with the prime
// 0x100000001b3 = 2^40 + 0x1b3 every product fits Typst's 64-bit integers.
#let _stable-hash(text) = array(bytes(text)).fold(
  // The offset basis 0xcbf29ce484222325 modulo 2^48.
  0x9ce484222325,
  (hash, byte) => {
    let hash = hash.bit-xor(byte)
    calc.rem(calc.rem(hash, 256) * 0x10000000000 + hash * 0x1b3, _exact-ranks)
  },
)

// The position of `hedge(owner, local)` in an alphabet of `letters` labels
// from position 1, exactly as Spenso's `IndexAliases` allocates it on 64-bit
// targets. Primary indices `hedge(owner, 1)` have rank `owner` in the first of
// five lanes, others the fifth lane by Cantor pairing. The primary half-edges
// 0 to `letters - 1` take the first cycle, whose labels carry no subscript;
// the lanes interleave from position `1 + letters` on, where the remaining
// primary half-edges continue from rank zero. Ranks past the exact ones hash
// the index into the upper half of the same lane, so no position overflows.
#let _alphabet-position(owner, local, letters) = {
  let (lane, rank) = if local == 1 { (0, owner) } else if (
    owner <= _pair-limit and local < _pair-limit
  ) {
    // Zero stands for an absent local index, so `local` pairs as `local + 1`.
    let l = local + 1
    let s = owner + l
    (4, (calc.quo(s * (s + 1), 2) + l) * 5)
  } else { (4, none) }
  if lane == 0 {
    if rank < letters { return 1 + rank }
    rank -= letters
  }
  if rank == none or rank >= _exact-ranks {
    // Symbolica's canonical string of the index, tags included.
    let source = "gammalooprs::{spenso::index}::hedge(" + str(owner) + "," + str(local) + ")"
    rank = _exact-ranks + _stable-hash(source)
  }
  1 + letters + rank * 5 + lane
}

/// The Typst math source of the half-edge index `hedge(owner, local)` of
/// family `kind`, exactly as FeynKit's native renderer prints it with Spenso's
/// tensor display. Without numerator collisions, which only FeynKit's trusted
/// `tensor-index-labels` know, both agree byte for byte. `owner` must be a
/// non-negative and `local` a positive integer: nothing else enters the source.
#let index-source(kind, owner, local: 1, style: "alphabet", show-dimensions: false) = {
  let family = _index-families.at(kind, default: none)
  if family == none { panic("unknown half-edge index kind " + repr(kind)) }
  assert(
    _is-hedge(owner),
    message: "a half-edge index owner must be a non-negative integer, got " + repr(owner),
  )
  assert(
    type(local) == int and local >= 1,
    message: "a half-edge index ordinal must be a positive integer, got " + repr(local),
  )
  let label = if index-style(style) == "alphabet" {
    let letters = family.palette.len()
    let position = _alphabet-position(owner, local, letters) - 1
    let symbol = family.palette.at(calc.rem(position, letters))
    let generation = calc.quo(position, letters)
    if generation == 0 { symbol } else { symbol + _index-subscript(generation) }
  } else if style == "graph" {
    // A half-edge needs no prefix: its primary index reads as the number
    // `owner`, and its others as the text `owner.local`.
    let subscript = if local == 1 {
      _index-subscript(owner)
    } else {
      "_(upright(\"" + str(owner) + "." + str(local) + "\"))"
    }
    family.palette.at(0) + subscript
  } else {
    let digits = number => str(number).clusters().map(digit => _superscript-digits.at(int(digit))).join()
    digits(owner) + "." + digits(local)
  }
  if not _flag(show-dimensions) { return label }
  let base = "\"" + family.rep + "\"_(" + str(family.dim) + ")"
  if family.dual { base += "^(\"*\")" }
  let script = if family.row == "top" { "^(" } else { "_(" }
  "class(\"normal\"," + base + ")" + script + label + ")"
}

#let index-content(kind, id, ordinal: none, style: "alphabet", show-dimensions: false) = eval(
  index-source(
    kind,
    id,
    local: if ordinal == none { 1 } else { ordinal },
    style: style,
    show-dimensions: show-dimensions,
  ),
  mode: "math",
)

// Canonical families of a UFO spin/color pair: spin indices, then color, with
// color conjugated on sink half-edges.
#let derived-index-kinds(spin, color, side) = {
  let spin = _code(spin)
  let color = _code(color)
  let kinds = ()
  if spin != none and spin > 1 {
    let count = calc.quo(spin, 2)
    let kind = if calc.rem(spin, 2) == 0 { "bispinor" } else { "lorentz" }
    for index in range(count) {
      kinds.push((kind: kind, ordinal: if count > 1 { index + 1 } else { none }))
    }
  }
  // `str` renders negative integers with U+2212, so spell ASCII keys directly.
  let key = if color == none { "" } else if color < 0 { "-" + str(-color) } else { str(color) }
  let kind = _color-kinds.at(key, default: none)
  if kind != none {
    if side == "sink" { kind = _dual-kind.at(kind, default: kind) }
    kinds.push((kind: kind, ordinal: none))
  }
  kinds
}

// One JSON token (RFC 8259): a string, a number, a literal, a structural
// character, or whitespace. Strings escape supplementary characters as UTF-16
// surrogate pairs; a lone surrogate escape, which the decoder refuses, matches
// no string token and so leaves its backslash uncovered.
#let _json-token = regex(
  "\"(?:[^\"\\\\\\x00-\\x1f]|\\\\[\"\\\\/bfnrt]|\\\\u(?:[0-9a-cA-Ce-fE-F][0-9a-fA-F]{3}|[dD][0-7][0-9a-fA-F]{2}|[dD][89abAB][0-9a-fA-F]{2}\\\\u[dD][c-fC-F][0-9a-fA-F]{2}))*\""
    + "|-?(?:0|[1-9][0-9]*)(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?"
    + "|true|false|null|[{}\\[\\]:,]|[ \\t\\n\\r]+",
)

// Whether the decoder accepts the JSON number `token`. It refuses magnitudes
// that overflow a finite float and underflows the rest to zero. Within a few
// ULPs of `f64::MAX`, `serde_json`'s fast path can disagree with `float(token)`
// on values above `1.7976931348623157e308` or mantissas longer than 19 digits,
// so that narrow band is checked by normalized decimal digits.
#let _json-finite(token) = {
  let value = calc.abs(float(token))
  if value <= 1.7976931348623e308 { return true }
  if value == float.inf { return false }
  let body = token.trim("-", at: start)
  let parts = body.replace("E", "e").split("e")
  let mantissa = parts.at(0)
  let raw = mantissa.replace(".", "")
  if raw.len() > 19 { return false }
  let exp = if parts.len() > 1 { int(parts.at(1)) } else { 0 }
  let dot = mantissa.position(".")
  let lead = raw.len() - raw.trim("0", at: start).len()
  let digits = raw.slice(lead).trim("0", at: end)
  let int-len = if dot == none { mantissa.len() } else { dot }
  let scale = exp + int-len - lead - 1
  scale < 308 or (scale == 308 and digits <= "17976931348623157")
}

// `text` decoded as a JSON object, or `none` unless it is one. Typst's `json`
// aborts on malformed input and has no fallible form, so DOT statements such as
// a port `source="{port}"` are tokenized and checked against the JSON grammar
// first. `layout-core.typ` keeps an identical copy for its standalone template.
#let _json-object(text) = {
  if type(text) != str or not text.trim().starts-with("{") { return none }
  let tokens = text.matches(_json-token)
  // Matches never overlap, so full coverage leaves no unknown character.
  if tokens.map(token => token.end - token.start).sum(default: 0) != text.len() {
    return none
  }
  let open = ()
  let expect = "value"
  for token in tokens.map(token => token.text).filter(token => token.trim() != "") {
    let close = if open.len() > 0 and open.last() == "{" { "}" } else { "]" }
    if expect in ("value", "value-or-close") and token not in ("}", "]", ":", ",") {
      if token in ("{", "[") {
        open.push(token)
        // Well below the decoder's recursion limit.
        if open.len() > 64 { return none }
        expect = if token == "{" { "key-or-close" } else { "value-or-close" }
      } else if token.at(0) in "-0123456789" and not _json-finite(token) {
        return none
      } else { expect = "comma-or-close" }
    } else if expect in ("key", "key-or-close") and token.starts-with("\"") {
      expect = "colon"
    } else if expect == "colon" and token == ":" {
      expect = "value"
    } else if expect == "comma-or-close" and token == "," {
      expect = if close == "}" { "key" } else { "value" }
    } else if expect in ("comma-or-close", "key-or-close", "value-or-close") and token == close {
      let _ = open.pop()
      expect = "comma-or-close"
    } else { return none }
    if open.len() == 0 and expect == "comma-or-close" { expect = "end" }
  }
  if expect == "end" { json(bytes(text)) } else { none }
}

#let _index-kinds = _color-kinds.values() + ("bispinor", "lorentz")

// `indices` metadata, if every entry is an index name, literal content or a
// dictionary with a known `kind`, a half-edge `hedge` and a positive
// `ordinal`, where present; other metadata does not override the derived
// indices.
#let _recognized-indices(indices) = {
  let entries = if type(indices) == array { indices } else { (indices,) }
  let known = entries.all(entry => type(entry) in (str, content) or (
    type(entry) == dictionary
      and entry.at("kind", default: none) in _index-kinds
      and _is-hedge(entry.at("hedge", default: 0))
      and _is-ordinal(entry.at("ordinal", default: none))
  ))
  if known { indices } else { none }
}

// Explicit `indices` on native half-edge data or in a JSON port statement,
// if recognized.
#let _explicit-indices(half-edge) = {
  let data = half-edge.at("data", default: none)
  if type(data) == dictionary and data.keys().contains("indices") {
    return _recognized-indices(data.indices)
  }
  let parsed = _json-object(half-edge.at("statement", default: none))
  if type(parsed) == dictionary and parsed.keys().contains("indices") {
    return _recognized-indices(parsed.indices)
  }
  none
}

// The labels that FeynKit printed natively for half-edge `id` in the index
// style and dimension setting of `options`, or `none`. They arrive through the
// trusted `tensor-index-labels` render option, keyed by half-edge ID, as math
// content that is never evaluated; endpoint data cannot supply them.
#let _trusted-indices(id, options) = {
  let labels = options.at("tensor-index-labels", default: none)
  if type(labels) != dictionary or not _is-hedge(id) { return none }
  let styles = labels.at(str(id), default: none)
  if type(styles) != dictionary { return none }
  let settings = styles.at(index-style(options.index-style), default: none)
  if type(settings) != dictionary { return none }
  let indices = settings.at(repr(_flag(options.show-dimensions)), default: none)
  if type(indices) == array and indices.all(index => type(index) == content) { indices } else { none }
}

#let half-edge-tensor-indices(half-edge, edge, options) = {
  let id = half-edge-id(half-edge)
  let style = index-style(options.index-style)
  let content(kind, hedge, ordinal: none) = index-content(
    kind,
    hedge,
    ordinal: ordinal,
    style: style,
    show-dimensions: options.show-dimensions,
  )
  let explicit = _explicit-indices(half-edge)
  if explicit != none {
    let explicit = if type(explicit) == array { explicit } else { (explicit,) }
    // An index family without its own `hedge` takes this half-edge's ID;
    // without a half-edge ID to take, it carries no index, as derived ones.
    return explicit
      .map(entry => if type(entry) == dictionary {
        let owner = entry.at("hedge", default: id)
        if _is-hedge(owner) {
          content(entry.kind, owner, ordinal: entry.at("ordinal", default: none))
        }
      } else if type(entry) == str and entry in _index-kinds {
        if _is-hedge(id) { content(entry, id) }
      } else if type(entry) == str { [#entry] } else { entry })
      .filter(entry => entry != none)
  }
  // FeynKit's labels also know the numerator's dimensions and collisions.
  let trusted = _trusted-indices(id, options)
  if trusted != none { return trusted }
  // Only a half-edge ID enters the derived sources; others carry no indices.
  if not _is-hedge(id) { return () }
  let entry = (options.api.edge-entry)(edge, map: options.map, default: options.default)
  derived-index-kinds(
    entry.at("spin", default: none),
    entry.at("color", default: none),
    half-edge.at("side", default: "source"),
  ).map(slot => content(slot.kind, id, ordinal: slot.ordinal))
}

// The ink of half-edge labels: the default ink gives way to the subordinate
// half-edge ink; a custom label fill is inherited.
#let _half-edge-fill(options) = {
  let fill = options.half-edge-label-fill
  if fill != auto { return fill }
  if options.label-fill == options.api.palette.ink {
    options.api.palette.half-edge
  } else { options.label-fill }
}

// The ink of half-edge leaders: the label's ink when it is a plain color,
// else, for a gradient or tiling label fill, the half-edge ink.
#let _half-edge-leader-color(options) = {
  let fill = _half-edge-fill(options)
  if type(fill) == color { fill } else { options.api.palette.half-edge }
}

#let half-edge-label(half-edge, options) = {
  let ids = _flag(options.show-half-edge-ids)
  let indices = _flag(options.show-tensor-indices)
  if not ids and not indices { return none }
  let edge = half-edge.at("edge", default: (:))
  let pieces = if indices { half-edge-tensor-indices(half-edge, edge, options) } else { () }
  let id = half-edge-id(half-edge)
  // A tight `:` (no relation spacing) and thin spaces after the commas, as in
  // the native `<mo lspace="0.06em" rspace="0.14em">:</mo>`.
  let body = if ids and pieces.len() > 0 {
    $h_(#id) #h(0.06em) class("normal", :) #h(0.14em) #pieces.join($, $)$
  } else if ids { $h_(#id)$ } else if pieces.len() > 0 { pieces.join($, $) } else {
    return none
  }
  text(size: options.half-edge-label-size, fill: _half-edge-fill(options))[#body]
}

// Clear patterned lines and prefer the side opposite the drawn momentum arrow,
// with the endpoint overrides that the arrow layer honors. Linnest draws one
// shared arrow from the source half's style on paired edges, so both halves
// resolve that half's overrides; a dangling edge's only half owns its arrow.
// The automatic side remains a preference: crowded labels may still cross.
// Leaders take the label's ink.
#let half-edge-label-style(half-edge, options) = {
  if not _flag(options.show-half-edge-ids) and not _flag(options.show-tensor-indices) {
    return (:)
  }
  let half = half-edge.at("side", default: "source")
  // The callback record is this half's endpoint record.
  let edge = half-edge.at("edge", default: (:)) + ((half + "-half-edge"): half-edge)
  let entry = (options.api.edge-entry)(edge, map: options.map, default: options.default)
  let source = entry.at("source", default: (:))
  let style = if half == "sink" { entry.at("sink", default: source) } else { source }
  let amplitude = if style.at("pattern", default: none) != none {
    calc.abs(float(style.at("pattern-amplitude", default: 0)))
  } else { 0.0 }
  let offset = options.half-edge-label-offset
  if offset == auto { offset = amplitude + 0.26 }
  let placement = (offset: offset, leader-color: _half-edge-leader-color(options))
  // Explicit sides, including signed numbers, pass through to Linnest fixed.
  let side = options.half-edge-label-side
  if side == auto or type(side) == str { side = _side-name(side) }
  if side != "auto" { return placement + (side: side) }
  if not _flag(_edge-data-field(edge, "momentum-arrows", options.momentum-arrows)) {
    return placement
  }
  let paired = (
    edge.at("source-half-edge", default: none) != none
      and edge.at("sink-half-edge", default: none) != none
  )
  let arrow-side = _momentum-arrow-side(edge, _momentum-options(
    edge,
    if paired { "source" } else { half },
    options,
    keys: ("momentum-arrow-side", "momentum-arrow-offset"),
  ))
  placement + (preferred-side: if arrow-side == "right" { "left" } else { "right" })
}
