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

#let _momentum-arrow-layer(edge, options) = {
  let side = options.momentum-arrow-side
  let side = if side == auto { "auto" } else { str(side).trim("\"") }
  assert(
    side in ("auto", "left", "right"),
    message: "momentum-arrow-side must be auto, left, or right",
  )
  let label-side = options.momentum-label-side
  let label-side = if label-side == auto { "auto" } else { str(label-side).trim("\"") }
  let label-side = if label-side == "auto" { side } else { label-side }
  assert(label-side in ("auto", "left", "right"), message: "momentum-label-side must be auto, left, or right")
  let stroke = options.momentum-arrow-stroke
  if stroke == none { stroke = options.api.momentum-arrow-defaults.stroke }
  let offset = options.momentum-arrow-offset
  if side == "auto" {
    // The edge's bend relative to its chord sets the preferred annotation side.
    // Automatic placement may switch it; fixed external arrows retain it.
    // Straight, dangling and closed edges use the signed offset.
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
    side = if direction < 0 { "right" } else { "left" }
  }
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
  for key in (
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
  ) {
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
  let dangling = (
    edge.at("source-half-edge", default: none) == none
      or edge.at("sink-half-edge", default: none) == none
  )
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
