// Internal drawing implementation. Public users should import `draw.typ`.

#import "@preview/cetz:0.5.1" as cetz
#import "../curve.typ" as curve-api
#import "../graph.typ" as graph-api
#import "../subgraph.typ" as subgraph-api

#let _plugin = plugin("../../linnest.wasm")

#let _style-key = "linnest-style"

#let _point-x(p) = if type(p) == array { p.at(0) } else { p.x }
#let _point-y(p) = if type(p) == array { p.at(1) } else { p.y }
#let _point(p) = (_point-x(p), _point-y(p))
#let _point-add(a, b) = (_point-x(a) + _point-x(b), _point-y(a) + _point-y(b))
#let _point-sub(a, b) = (_point-x(a) - _point-x(b), _point-y(a) - _point-y(b))
#let _point-scale(p, factor) = (_point-x(p) * factor, _point-y(p) * factor)
#let _point-lerp(a, b, t) = _point-add(a, _point-scale(_point-sub(b, a), t))
#let _point-length(p) = calc.sqrt(
  _point-x(p) * _point-x(p) + _point-y(p) * _point-y(p),
)
#let _point-distance(a, b) = _point-length(_point-sub(b, a))
#let _route-points(endpoint) = {
  if endpoint == none {
    ()
  } else {
    endpoint.at("route-points", default: ()).map(_point)
  }
}

// Preserve the caller's span indexes while removing solver-collapsed knots
// from the Hobby solve. Empty spans keep the half-edge split at its anchor.
#let _routed-split-through(points, omega: 1.0, accuracy: 0.001) = {
  let knots = ()
  let indexes = ()
  for point in points.map(_point) {
    if knots.len() == 0 or _point-distance(knots.last(), point) > 2.220446049250313e-16 {
      knots.push(point)
    }
    indexes.push(knots.len() - 1)
  }
  let split = if knots.len() < 2 {
    (curve: curve-api.path(), parts: ())
  } else {
    curve-api.split-through(knots, omega: omega, accuracy: accuracy)
  }
  (
    curve: split.curve,
    parts: range(calc.max(0, points.len() - 1)).map(i => {
      if indexes.at(i) == indexes.at(i + 1) { curve-api.path() }
      else { split.parts.at(indexes.at(i)) }
    }),
  )
}

#let _trim-routed-path(path, start-outset: 0, end-outset: 0, accuracy: 0.001) = {
  if curve-api.elements(path).len() == 0 or (start-outset == 0 and end-outset == 0) {
    return path
  }
  if start-outset + end-outset >= curve-api.length(path, accuracy: accuracy) {
    return curve-api.path()
  }
  curve-api.trim(path, start-outset: start-outset, end-outset: end-outset, accuracy: accuracy)
}

#let _statement-number(record, key, default: none) = {
  let value = record.statements.at(key, default: none)
  if value == none {
    default
  } else if type(value) in (int, float) {
    value
  } else {
    float(str(value))
  }
}

#let _canvas-length(unit) = {
  if type(unit) in (int, float) {
    unit * 1em
  } else {
    unit
  }
}

// Typst preserves links as transparent SVG rectangles. Floating content keeps
// these identity targets out of the graph's bounds and visible drawing styles.
#let _identity-href(kind, id, details) = {
  // SVG link attributes escape quotes but need JSON escapes for XML metacharacters.
  let details = json.encode(details).replace("&", "\\u0026").replace("<", "\\u003c").replace(">", "\\u003e")
  "#linnet-" + kind + "-" + str(id) + "?" + details
}

#let _identity-target(pos, href, width: 8pt, height: 8pt) = {
  ((position: _point(pos), body: link(href, box(width: width, height: height))),)
}

#let _draw-identity-targets(ctx, targets) = {
  if "content-many" not in cetz.draw {
    let result = cetz.process.many(ctx, targets.map(target => {
      cetz.draw.floating(cetz.draw.content(target.position, target.body, padding: 0))
    }).flatten(), compute-bounds: false)
    return (ctx: result.ctx, drawables: result.drawables)
  }
  cetz.draw.content-many(ctx, targets, padding: 0, tags: (cetz.drawable.TAG.no-bounds,))
}

#let _edge-identity-targets(ctx, parts, hrefs) = {
  if hrefs == none { return () }
  let targets = ()
  // Preserve arc-length quarters and the control-polygon sampling bound while
  // batching path construction, trimming and de Casteljau evaluation.
  for (region, points) in curve-api.region-samples(
    parts, regions: 4, unit: ctx.length / 1pt, step: 4,
  ) {
    let body = link(hrefs.at(region), box(width: 8pt, height: 8pt))
    targets += points.map(point => (position: point, body: body))
  }
  targets
}

#let _graph-style(info) = {
  let data = info.at("data", default: none)
  if type(data) == dictionary {
    data.at(_style-key, default: (:))
  } else {
    (:)
  }
}

#let _radius-outset(radius) = {
  if type(radius) == array {
    calc.max(..radius)
  } else {
    radius
  }
}

// The `(width, height)` of a CeTZ circle radius: a scalar or an `(rx, ry)`
// ellipse.
#let _radius-diameters(radius) = if type(radius) == array {
  let (rx, ry) = radius
  (2 * rx, 2 * ry)
} else { (2 * radius, 2 * radius) }

#let _edge-geometry-defaults = (
  offset: 0,
  length: none,
  ratio: none,
  resolve-length: "min",
  shift: 0,
  accuracy: 0.001,
  optimize: true,
  offset-side: none,
  split-gap: 0,
)

#let _edge-crossing-defaults = (
  crossing-under: none,
  crossing-gap: 0.55,
)

#let _edge-label-defaults = (
  label-only: false,
  label: none,
  label-style: (:),
  label-shift: 0,
  label-slide: true,
  label-path: none,
  label-gap: 0.15,
  label-gap-tiers: (),
  label-arrow-avoid-edges: false,
  // Tag an unlabelled physics momentum arrow layer so it paints over half-edge
  // leaders without reordering unrelated bounded offset decorations.
  fixed-arrow: false,
  label-side: auto,
  // Arc fractions `(low, high)` of the carrier a movable label slides in;
  // `none` uses the whole carrier. Half-edge labels keep near their vertex.
  label-range: none,
  // `(direction: ±1, tiers: ((extra:, bias:), ..))`: at the tier steps of its
  // range, a movable label may also trail along its carrier, forward or
  // backward by `direction`, its box beginning at its point on the carrier,
  // at each tier's extra gap and cost. `none` keeps boxes centred.
  label-along: none,
  // This label's extra collision padding; `none` uses the shared default.
  label-padding: none,
)

#let _edge-routing-defaults = (
  source-anchor: auto,
  sink-anchor: auto,
  anchor-control-distance: auto,
  route: "edge-pos",
  route-points: "through",
  dangling-tangent: auto,
)

#let _mark-defaults = (
  mark-position: "end",
  mark-shift: 0,
  mark-orientation: "path",
  mark-direction: "forward",
)

#let _pattern-defaults = (
  pattern: none,
  pattern-amplitude: 0.1,
  pattern-wavelength: 1.0,
  pattern-fit: false,
  pattern-phase: 0,
  pattern-samples-per-period: 16,
  pattern-coil-longitudinal-scale: 1.25,
  pattern-endpoint-slope: 0,
  pattern-natural-endpoints: false,
  pattern-accuracy: 0.001,
)

#let _style-defaults = (_mark-defaults + _pattern-defaults + _edge-label-defaults
  + _edge-routing-defaults + _edge-crossing-defaults + _edge-geometry-defaults)

#let _without-keys(style, keys) = {
  let clean = style
  for key in keys {
    if key in clean {
      let _ = clean.remove(key)
    }
  }
  clean
}

#let _without-pattern-style(style) = _without-keys(
  style,
  _pattern-defaults.keys(),
)

#let _draw-style(style) = _without-keys(style, _style-defaults.keys())

#let _without-mark-style(style) = {
  let clean = style
  if clean.keys().contains("mark") {
    let _ = clean.remove("mark")
  }
  clean
}

#let _start-mark-entry(entry) = if type(entry) == dictionary {
  entry
} else {
  (symbol: entry)
}

#let _backward-mark(mark) = if mark == none {
  none
} else if type(mark) == dictionary {
  let clean = mark
  let entry = none
  if clean.keys().contains("end") {
    entry = clean.end
    let _ = clean.remove("end")
  } else if clean.keys().contains("symbol") {
    entry = clean.symbol
    let _ = clean.remove("symbol")
  } else if clean.keys().contains("start") {
    entry = clean.start
    let _ = clean.remove("start")
  }
  if entry == none {
    mark
  } else {
    clean + (start: _start-mark-entry(entry))
  }
} else {
  (start: _start-mark-entry(mark))
}

#let _style-value(style, key) = style.at(key, default: _style-defaults.at(key, default: none))

#let _edge-geometry(style) = _edge-geometry-defaults + style

#let _edge-routing(style) = _edge-routing-defaults + style

#let _pattern-style(style) = _pattern-defaults + style

#let _style-offset(style) = {
  _style-value(style, "offset")
}

#let _resolve-length-method(style) = {
  _style-value(style, "resolve-length")
}

#let _call(value, data) = {
  if type(value) == function {
    value(data)
  } else {
    value
  }
}

#let _style(value, data) = {
  let value = _call(value, data)
  if value == none { (:) } else { value }
}

#let _style-dictionary(value) = if type(value) == dictionary {
  value
} else {
  panic("style layer must be a dictionary")
}

#let _overlay-style(base, patch) = {
  if (
    patch == none
      or patch == auto
      or (type(patch) == dictionary and patch.len() == 0)
  ) {
    return base
  }
  if base == none {
    return patch
  }
  if type(patch) == array {
    let bases = if type(base) == array {
      if base.len() == 0 { ((:),) } else { base }
    } else {
      (base,)
    }
    return patch
      .enumerate()
      .map(((index, layer)) => (
        _style-dictionary(bases.at(index, default: bases.last()))
          + _style-dictionary(layer)
      ))
  }
  if type(base) == array {
    return base.map(layer => (
      _style-dictionary(layer) + _style-dictionary(patch)
    ))
  }
  _style-dictionary(base) + _style-dictionary(patch)
}

#let _half-edge-style(record, side) = {
  let half-edge = record.at(side + "-half-edge", default: none)
  if half-edge == none { return (:) }
  let data = half-edge.at("data", default: none)
  if type(data) != dictionary { return (:) }
  let routing = (:)
  if data.keys().contains("anchor") {
    routing.insert(side + "-anchor", data.anchor)
  }
  if data.keys().contains("routing") {
    routing.insert("route", data.routing)
  }
  _overlay-style(routing, _call(
    data.at(side + "-style", default: data.at("style", default: (:))), record,
  ))
}

#let _edge-style-layers(defaults, options, data) = {
  // Resolve logical-edge callbacks once, before composing the two endpoints.
  let base = _call(defaults.at("edge-style", default: (:)), data)
  let configured = _call(options.edge-style, data)
  let local = _call(data.at("edge-style", default: auto), data)
  if base == none or configured == none or local == none {
    return (source: (), sink: ())
  }
  if base == auto { base = (:) }
  let routing = if data.keys().contains("routing") {
    (route: data.routing)
  } else { (:) }
  let decoration = if data.keys().contains("decoration") {
    let value = _call(data.decoration, data)
    if value == none { (pattern: none) }
    else if type(value) in (dictionary, array) { value }
    else { (pattern: value) }
  } else { auto }
  let result = (:)
  for side in ("source", "sink") {
    let style = _overlay-style(base, _call(
      defaults.at(side + "-style", default: (:)), data,
    ))
    style = _overlay-style(style, configured)
    style = _overlay-style(style, routing)
    style = _overlay-style(style, local)
    style = _overlay-style(style, _call(options.at(side + "-style"), data))
    style = _overlay-style(style, _call(data.at(side + "-style", default: (:)), data))
    style = _overlay-style(style, _half-edge-style(data, side))
    let layers = if type(style) == array { style } else { (style,) }
    // Per-edge decoration patches the base layer. Multiple explicit decorations
    // create multiple decorated layers while retaining any later custom layers.
    if decoration != auto {
      let patches = if type(decoration) == array { decoration } else { (decoration,) }
      let first = layers.at(0, default: (:))
      layers = (patches.map(patch => _overlay-style(first, patch))
        + layers.slice(calc.min(1, layers.len())))
    }
    result.insert(side, layers)
  }
  result
}

#let _style-layer(layers, index) = {
  if index < layers.len() {
    layers.at(index)
  } else {
    none
  }
}

#let _as-content(value) = if value == none {
  none
} else if type(value) == str or type(value) == label {
  [#str(value)]
} else {
  value
}

#let _content(value, data, default) = {
  if value == auto {
    default
  } else {
    _as-content(_call(value, data))
  }
}

#let _data-label(record) = {
  let data = record.at("data", default: none)
  if type(data) == dictionary {
    data.at("label", default: none)
  } else {
    none
  }
}

#let _data-fields(record) = {
  let data = record.at("data", default: none)
  if type(data) == dictionary { data } else { (:) }
}

// Whether `overlays.to-annulus` glued this dangling leg to the annulus seam,
// directly or through its data. Such a leg has no free tip to label.
#let _is-glued-seam(edge) = (
  edge.at("annulus-seam", default: false) == true
    or _data-fields(edge).at("annulus-seam", default: false) == true
)

// The render `label-offset` of an edge whose label sits past its free tip.
// Such a label has no position to move, so the offset widens its clearance.
#let _endpoint-label-offset(edge) = {
  let offset = _data-fields(edge).at("label-offset", default: none)
  if type(offset) in (int, float) { offset } else { 0 }
}

// Whether the edge's label position was authored rather than computed by
// layout, as recorded by the `label-pos-set` field of the edge record.
#let _authored-label-pos(edge) = (
  edge.at("label-pos", default: none) != none and edge.at("label-pos-set", default: false) == true
)

#let _pattern-name(style) = _style-value(style, "pattern")

#let _has-pattern(style) = {
  let pattern = _pattern-name(style)
  (not _style-value(style, "label-only")
    and pattern != none and pattern != "normal" and pattern != "curve")
}

#let _has-mark(style) = (
  not _style-value(style, "label-only") and style.at("mark", default: none) != none
)

#let _mark-position(style) = _style-value(style, "mark-position")

#let _mark-ratio(style) = {
  let position = _mark-position(style)
  if position == "center" {
    0.5
  } else if type(position) in (int, float) {
    if position < 0 or position > 1 {
      panic("draw: numeric mark-position must be between 0 and 1")
    }
    position
  } else {
    none
  }
}

#let _positioned-mark-style(style) = if (
  _mark-position(style) == "center-if-dangling"
) {
  (
    style
      + (
        mark-position: if _style-value(style, "mark-direction") == "backward" {
          0
        } else { 1 },
      )
  )
} else {
  style
}

#let _mark-orientation(style) = _style-value(style, "mark-orientation")

#let _mark-direction(style) = _style-value(style, "mark-direction")

#let _dangling-mark-style(style) = {
  if _mark-position(style) == "center-if-dangling" {
    style + (mark-position: "center")
  } else {
    style
  }
}

#let _edge-has-source(edge) = edge.at("source-half-edge", default: none) != none

#let _edge-has-sink(edge) = edge.at("sink-half-edge", default: none) != none

#let _edge-oriented-mark-half(edge) = {
  let has-source = _edge-has-source(edge)
  let has-sink = _edge-has-sink(edge)
  if has-source and has-sink {
    if edge.at("orientation", default: "default") == "reversed" {
      "sink"
    } else { "source" }
  } else if has-source {
    "source"
  } else if has-sink {
    "sink"
  } else {
    none
  }
}

#let _orient-mark-style(style, edge, half) = {
  if (
    style == none or not _has-mark(style) or _mark-orientation(style) != "edge"
  ) {
    style
  } else {
    let orientation = edge.at("orientation", default: "default")
    let oriented-half = _edge-oriented-mark-half(edge)
    if orientation == "undirected" or half != oriented-half {
      _without-mark-style(style)
    } else if orientation == "reversed" {
      (
        style
          + (
            mark: _backward-mark(style.mark),
            mark-direction: "backward",
          )
      )
    } else {
      style + (mark-direction: "forward")
    }
  }
}

#let _same-layer-geometry(source-style, sink-style) = {
  let same = _style-offset(source-style) == _style-offset(sink-style)
  same = (
    same
      and _style-value(source-style, "length")
        == _style-value(sink-style, "length")
  )
  same = (
    same
      and _style-value(source-style, "ratio")
        == _style-value(sink-style, "ratio")
  )
  same = (
    same
      and _resolve-length-method(source-style)
        == _resolve-length-method(sink-style)
  )
  same = (
    same
      and _style-value(source-style, "shift")
        == _style-value(sink-style, "shift")
  )
  same = (
    same
      and _style-value(source-style, "accuracy")
        == _style-value(sink-style, "accuracy")
  )
  same = (
    same
      and _style-value(source-style, "optimize")
        == _style-value(sink-style, "optimize")
  )
  same = (
    same
      and _style-value(source-style, "offset-side")
        == _style-value(sink-style, "offset-side")
  )
  same = (
    same
      and _style-value(source-style, "split-gap")
        == _style-value(sink-style, "split-gap")
  )
  same
}

#let _same-pattern-geometry(source-style, sink-style) = {
  let same = _has-pattern(source-style)
  same = same and _pattern-name(source-style) == _pattern-name(sink-style)
  same = same and _same-layer-geometry(source-style, sink-style)
  same = (
    same
      and _style-value(source-style, "pattern-amplitude")
        == _style-value(sink-style, "pattern-amplitude")
  )
  same = (
    same
      and _style-value(source-style, "pattern-wavelength")
        == _style-value(sink-style, "pattern-wavelength")
  )
  same = (
    same
      and _style-value(source-style, "pattern-fit")
        == _style-value(sink-style, "pattern-fit")
  )
  same = (
    same
      and _style-value(source-style, "pattern-phase")
        == _style-value(sink-style, "pattern-phase")
  )
  same = (
    same
      and _style-value(source-style, "pattern-samples-per-period")
        == _style-value(sink-style, "pattern-samples-per-period")
  )
  same = (
    same
      and _style-value(source-style, "pattern-coil-longitudinal-scale")
        == _style-value(sink-style, "pattern-coil-longitudinal-scale")
  )
  same = (
    same
      and _style-value(source-style, "pattern-endpoint-slope")
        == _style-value(sink-style, "pattern-endpoint-slope")
  )
  same = (
    same
      and _style-value(source-style, "pattern-natural-endpoints")
        == _style-value(sink-style, "pattern-natural-endpoints")
  )
  same = (
    same
      and _style-value(source-style, "pattern-accuracy")
        == _style-value(sink-style, "pattern-accuracy")
  )
  same
}

#let _same-draw-path-style(source-style, sink-style) = {
  let same-path-geometry = if (
    _has-pattern(source-style) or _has-pattern(sink-style)
  ) {
    _same-pattern-geometry(source-style, sink-style)
  } else {
    _same-layer-geometry(source-style, sink-style)
  }
  (same-path-geometry
    and _style-value(source-style, "label-only") == _style-value(sink-style, "label-only")
    and _draw-style(source-style) == _draw-style(sink-style))
}

#let _center-outset(base-length, style, source-outset, sink-outset) = {
  let geometry = _edge-geometry(style)
  curve-api.center-outset(
    base-length,
    length: geometry.length,
    ratio: geometry.ratio,
    resolve-length: geometry.resolve-length,
    start-outset: source-outset,
    end-outset: sink-outset,
  )
}

#let _clamp(value, low, high) = calc.min(high, calc.max(low, value))

#let _node-anchor-point(box, anchor) = {
  let anchor = if anchor == auto or anchor == none { "center" } else { anchor }
  let center = box.center
  let half-width = box.width / 2
  let half-height = box.height / 2
  if anchor == "center" {
    center
  } else if anchor == "north" {
    (center.at(0), center.at(1) + half-height)
  } else if anchor == "south" {
    (center.at(0), center.at(1) - half-height)
  } else if anchor == "east" {
    (center.at(0) + half-width, center.at(1))
  } else if anchor == "west" {
    (center.at(0) - half-width, center.at(1))
  } else if anchor == "north-east" {
    (center.at(0) + half-width, center.at(1) + half-height)
  } else if anchor == "north-west" {
    (center.at(0) - half-width, center.at(1) + half-height)
  } else if anchor == "south-east" {
    (center.at(0) + half-width, center.at(1) - half-height)
  } else if anchor == "south-west" {
    (center.at(0) - half-width, center.at(1) - half-height)
  } else {
    center
  }
}

#let _anchor-control-point(anchor, point, amount) = {
  if anchor == "north" {
    (point.at(0), point.at(1) + amount)
  } else if anchor == "south" {
    (point.at(0), point.at(1) - amount)
  } else if anchor == "east" {
    (point.at(0) + amount, point.at(1))
  } else if anchor == "west" {
    (point.at(0) - amount, point.at(1))
  } else if anchor == "north-east" {
    (point.at(0) + amount, point.at(1) + amount)
  } else if anchor == "north-west" {
    (point.at(0) - amount, point.at(1) + amount)
  } else if anchor == "south-east" {
    (point.at(0) + amount, point.at(1) - amount)
  } else if anchor == "south-west" {
    (point.at(0) - amount, point.at(1) - amount)
  } else {
    point
  }
}

#let _visible-half-outsets(
  base-length,
  half-start,
  half-length,
  style,
  source-outset,
  sink-outset,
) = {
  let center-outset = _center-outset(
    base-length,
    style,
    source-outset,
    sink-outset,
  )
  let shift = _clamp(
    _style-value(style, "shift"),
    -center-outset,
    center-outset,
  )
  let visible-start = source-outset + center-outset + shift
  let visible-end = base-length - sink-outset - center-outset + shift
  let local-start = _clamp(visible-start - half-start, 0, half-length)
  let local-end = _clamp(visible-end - half-start, 0, half-length)
  if local-end <= local-start {
    none
  } else {
    (
      start: local-start,
      end: half-length - local-end,
    )
  }
}

#let _path-layer(
  path,
  style,
  start-outset,
  end-outset,
  label-pos,
  center-outset,
) = {
  if curve-api.elements(path).len() == 0 { return path }
  let geometry = _edge-geometry(style)
  let side-point = if geometry.offset-side == "label" { label-pos } else {
    none
  }
  let length = geometry.length
  let ratio = geometry.ratio
  if center-outset != auto {
    let shift = _clamp(geometry.shift, -center-outset, center-outset)
    start-outset = start-outset + center-outset + shift
    end-outset = end-outset + center-outset - shift
    length = none
    ratio = none
    geometry.shift = 0
  }
  curve-api.layer(
    path,
    offset: geometry.offset,
    length: length,
    ratio: ratio,
    resolve-length: geometry.resolve-length,
    shift: geometry.shift,
    start-outset: start-outset,
    end-outset: end-outset,
    side-point: if side-point == none { none } else { _point(side-point) },
    accuracy: geometry.accuracy,
    optimize: geometry.optimize,
  )
}

#let _layer(
  segment,
  style,
  start-outset,
  end-outset,
  label-pos,
  center-outset,
) = {
  _path-layer(
    curve-api.from-cubic(segment),
    style,
    start-outset,
    end-outset,
    label-pos,
    center-outset,
  )
}

#let _geometry-segments(
  segment,
  style,
  start-outset,
  end-outset,
  label-pos,
  center-outset,
) = {
  curve-api.segments(_layer(
    segment,
    style,
    start-outset,
    end-outset,
    label-pos,
    center-outset,
  ))
}

#let _geometry-path-segments(
  path,
  style,
  start-outset,
  end-outset,
  label-pos,
  center-outset,
) = {
  curve-api.segments(_path-layer(
    path,
    style,
    start-outset,
    end-outset,
    label-pos,
    center-outset,
  ))
}

#let _half-geometry(segment, style, outsets, label-pos) = {
  if outsets == none {
    ()
  } else {
    _geometry-segments(
      segment,
      style,
      outsets.start,
      outsets.end,
      label-pos,
      0,
    )
  }
}

#let _half-path-geometry(path, style, outsets, label-pos) = {
  if outsets == none {
    ()
  } else {
    _geometry-path-segments(
      path,
      style,
      outsets.start,
      outsets.end,
      label-pos,
      0,
    )
  }
}

#let _merged-half-outsets(outsets, half-length, start: 0, end: 0) = {
  if outsets == none {
    return none
  }
  let start = calc.max(outsets.start, start)
  let end = calc.max(outsets.end, end)
  if start + end >= half-length { none } else { (start: start, end: end) }
}

#let _auto-anchor-control-distance(start, route, end) = {
  let dx = calc.abs(_point-x(end) - _point-x(start))
  let dy = calc.abs(_point-y(end) - _point-y(start))
  calc.max(0.45, calc.min(4.0, 0.18 * dx + 0.3 * dy))
}

#let _anchor-control-distance(style, start, route, end) = {
  let value = _style-value(style, "anchor-control-distance")
  if value == auto {
    _auto-anchor-control-distance(start, route, end)
  } else {
    value
  }
}

#let _anchor-points(start, anchor, route, amount, reverse: false) = {
  if anchor == auto or anchor == none or anchor == "center" {
    (start, route)
  } else if reverse {
    (route, _anchor-control-point(anchor, start, amount), start)
  } else {
    (start, _anchor-control-point(anchor, start, amount), route)
  }
}

#let _anchor-control-guide(anchor, point, fallback, amount) = {
  if anchor == auto or anchor == none or anchor == "center" {
    fallback
  } else {
    _anchor-control-point(anchor, point, amount)
  }
}

#let _route-aware-anchor-amount(point, amount, route-points, fallback) = {
  let target = if route-points.len() > 0 { route-points.first() } else {
    fallback
  }
  let distance = _point-distance(point, target)
  if distance == 0 {
    amount
  } else {
    calc.min(amount, 0.55 * distance)
  }
}

#let _anchored-cubic-route-split(
  start,
  source-anchor,
  route,
  sink-anchor,
  end,
  source-amount,
  sink-amount,
) = {
  let source-guide = _anchor-control-guide(
    source-anchor,
    start,
    _point-lerp(start, route, 1 / 3),
    source-amount,
  )
  let sink-guide = _anchor-control-guide(
    sink-anchor,
    end,
    _point-lerp(end, route, 1 / 3),
    sink-amount,
  )
  let route-direction = _point-sub(end, start)
  let route-direction-length = _point-length(route-direction)
  // Share a middle handle to keep the two halves tangent-continuous.
  let route-handle = if route-direction-length == 0 {
    (0, 0)
  } else {
    let max-handle = (
      calc.min(_point-distance(start, route), _point-distance(route, end)) / 3
    )
    _point-scale(
      route-direction,
      calc.min(source-amount, sink-amount, max-handle) / route-direction-length,
    )
  }
  let source-route-guide = _point-sub(route, route-handle)
  let sink-route-guide = _point-add(route, route-handle)
  let source = curve-api.cubic(start, source-guide, source-route-guide, route)
  let sink = curve-api.cubic(route, sink-route-guide, sink-guide, end)
  (
    source: source,
    sink: sink,
    curve: curve-api.path(source, sink),
  )
}

#let _straight-through-route-split(start, route, end) = (
  source: curve-api.line(start, route),
  sink: curve-api.line(route, end),
  curve: curve-api.path(curve-api.line(start, route), curve-api.line(
    route,
    end,
  )),
)

#let _split-edge-geometry(
  source-path,
  sink-path,
  curve,
  source-style,
  sink-style,
  source-outset,
  sink-outset,
  label-pos,
  accuracy,
  pattern-curve: none,
) = {
  let shared = _same-layer-geometry(source-style, sink-style)
  let whole-path = if shared {
    _path-layer(
      if pattern-curve == none { curve } else { pattern-curve },
      source-style,
      source-outset,
      sink-outset,
      label-pos,
      auto,
    )
  } else { none }
  if (
    shared
      and _style-value(source-style, "offset-side") == "label"
      and curve-api.elements(whole-path).len() > 0
  ) {
    // The label chooses one side of the full carrier, including both paint halves.
    let resolved = (offset: whole-path.offset, offset-side: none)
    source-style += resolved
    sink-style += resolved
  }
  let geometries = ()
  let split-gap = 0
  for (index, style) in (source-style, sink-style).enumerate() {
    // Window distances belong to the offset geometry, including split layers.
    let offset-style = style + (length: none, ratio: none, shift: 0)
    let paths = (source-path, sink-path).map(path => _path-layer(
      path,
      offset-style,
      0,
      0,
      label-pos,
      auto,
    ))
    let lengths = ()
    for path in paths {
      lengths.push(curve-api.length(path, accuracy: accuracy))
    }
    let half-length = lengths.at(index)
    let split-outset = calc.min(
      half-length,
      calc.max(0, _style-value(style, "split-gap")) / 2,
    )
    split-gap += split-outset
    let outsets = _merged-half-outsets(
      _visible-half-outsets(
        lengths.sum(),
        if index == 0 { 0 } else { lengths.first() },
        half-length,
        style,
        source-outset,
        sink-outset,
      ),
      half-length,
      start: if index == 1 { split-outset } else { 0 },
      end: if index == 0 { split-outset } else { 0 },
    )
    geometries.push(_half-path-geometry(
      paths.at(index),
      style + (offset: 0),
      outsets,
      label-pos,
    ))
  }
  let whole-geometry = if shared { curve-api.segments(whole-path) } else {
    none
  }
  (
    source: geometries.first(),
    sink: geometries.last(),
    curve: curve,
    whole: if split-gap == 0 { whole-geometry } else { none },
    pattern-whole: whole-geometry,
    split-gap: split-gap,
  )
}

#let _anchored-edge-geometry-halves(
  edge,
  node-boxes,
  source-style,
  sink-style,
  options,
) = {
  let omega = options.omega
  let source-outset = options.source-outset
  let sink-outset = options.sink-outset
  let accuracy = options.accuracy
  let label-pos = options.label-pos
  let source-anchor = _style-value(source-style, "source-anchor")
  let sink-anchor = _style-value(sink-style, "sink-anchor")
  let source-box = node-boxes.at(edge.source.node)
  let sink-box = node-boxes.at(edge.sink.node)
  let start = _node-anchor-point(source-box, source-anchor)
  let end = _node-anchor-point(sink-box, sink-anchor)
  let route-mode = _style-value(source-style, "route")
  let route = _point(edge.pos)
  let source-route = _route-points(edge.source)
  let sink-route = _route-points(edge.sink)
  let source-start-outset = if source-anchor == auto { source-outset } else {
    0
  }
  let sink-end-outset = if sink-anchor == auto { sink-outset } else { 0 }
  let route-points-mode = _style-value(source-style, "route-points")
  if route-points-mode != "through" {
    route-points-mode = _style-value(sink-style, "route-points")
  }
  if route-mode == "straight-through" {
    let split = _straight-through-route-split(start, route, end)
    return _split-edge-geometry(
      split.source,
      split.sink,
      split.curve,
      source-style,
      sink-style,
      source-start-outset,
      sink-end-outset,
      label-pos,
      accuracy,
    )
  }
  let source-amount = _anchor-control-distance(source-style, start, route, end)
  let sink-amount = _anchor-control-distance(sink-style, start, route, end)
  if (
    route-mode != "direct"
      and route-points-mode == "through"
      and (source-route.len() > 0 or sink-route.len() > 0)
  ) {
    let source-amount = _route-aware-anchor-amount(
      start,
      source-amount,
      source-route,
      route,
    )
    let sink-amount = _route-aware-anchor-amount(
      end,
      sink-amount,
      sink-route,
      route,
    )
    let source-guide = _anchor-control-guide(
      source-anchor,
      start,
      _point-lerp(start, route, 1 / 3),
      source-amount,
    )
    let sink-guide = _anchor-control-guide(
      sink-anchor,
      end,
      _point-lerp(end, route, 1 / 3),
      sink-amount,
    )
    let source-points = (start, source-guide, ..source-route, route)
    let sink-points = (..sink-route.rev(), sink-guide, end)
    let split = _routed-split-through(
      (..source-points, ..sink-points),
      omega: omega,
      accuracy: accuracy,
    )
    let source-span-count = source-points.len() - 1
    let source-path = curve-api.path(..split.parts.slice(0, source-span-count))
    let sink-path = curve-api.path(..split.parts.slice(source-span-count))
    return _split-edge-geometry(
      source-path,
      sink-path,
      split.curve,
      source-style,
      sink-style,
      source-start-outset,
      sink-end-outset,
      label-pos,
      accuracy,
    )
  }
  if route-mode in ("direct", "edge-pos") {
    let split = _anchored-cubic-route-split(
      start,
      source-anchor,
      route,
      sink-anchor,
      end,
      source-amount,
      sink-amount,
    )
    return _split-edge-geometry(
      split.source,
      split.sink,
      split.curve,
      source-style,
      sink-style,
      source-start-outset,
      sink-end-outset,
      label-pos,
      accuracy,
    )
  } else if route-mode == "hobby-through" {
    let source-guide = _anchor-control-guide(
      source-anchor,
      start,
      _point-lerp(start, route, 1 / 3),
      source-amount,
    )
    let sink-guide = _anchor-control-guide(
      sink-anchor,
      end,
      _point-lerp(end, route, 1 / 3),
      sink-amount,
    )
    let split = curve-api.split-through(
      (start, source-guide, route, sink-guide, end),
      omega: omega,
      accuracy: accuracy,
    )
    let source-path = curve-api.path(split.parts.at(0), split.parts.at(1))
    let sink-path = curve-api.path(split.parts.at(2), split.parts.at(3))
    return _split-edge-geometry(
      source-path,
      sink-path,
      split.curve,
      source-style,
      sink-style,
      source-start-outset,
      sink-end-outset,
      label-pos,
      accuracy,
    )
  }
  let source-path = curve-api.hobby-spline(
    _anchor-points(start, source-anchor, route, source-amount),
    omega: omega,
    accuracy: accuracy,
  )
  let sink-path = curve-api.hobby-spline(
    _anchor-points(end, sink-anchor, route, sink-amount, reverse: true),
    omega: omega,
    accuracy: accuracy,
  )
  let halves = _split-edge-geometry(
    source-path,
    sink-path,
    curve-api.hobby-spline(
      (start, route, end),
      omega: omega,
      accuracy: accuracy,
    ),
    source-style,
    sink-style,
    source-start-outset,
    sink-end-outset,
    label-pos,
    accuracy,
    pattern-curve: curve-api.path(source-path, sink-path),
  )
  // The fallback halves contain anchor guides that are absent from `curve`.
  halves.whole = none
  halves
}

#let edge-halves(edge, nodes, options) = {
  let omega = options.omega
  let source-outset = options.source-outset
  let sink-outset = options.sink-outset
  let accuracy = options.accuracy
  if edge.source == none or edge.sink == none {
    panic("edge-halves currently requires a paired edge with source and sink")
  }

  let carrier = _data-fields(edge).at("layout-carrier", default: none)
  let source-route = _route-points(edge.source)
  let sink-route = _route-points(edge.sink)
  let points = (
    _point(nodes.at(edge.source.node).pos),
    ..source-route,
    _point(edge.pos),
    ..sink-route.rev(),
    _point(nodes.at(edge.sink.node).pos),
  )
  let routed = carrier != none or source-route.len() > 0 or sink-route.len() > 0
  let split = if carrier != none {
    _routed-split-through(carrier, omega: omega, accuracy: accuracy)
  } else if routed {
    _routed-split-through(points, omega: omega, accuracy: accuracy)
  } else {
    curve-api.split-through(points,
      omega: omega, start-outset: source-outset,
      end-outset: sink-outset, accuracy: accuracy,
    )
  }
  let split-outset = calc.max(0, options.at("split-gap", default: 0)) / 2
  let boundary = source-route.len() + 1
  let half-length = if carrier == none { 0 } else {
    curve-api.length(split.curve, accuracy: accuracy) / 2
  }
  let source = if carrier != none {
    curve-api.trim(split.curve, end-outset: half-length, accuracy: accuracy)
  } else if source-route.len() == 0 { split.parts.at(0) }
    else { curve-api.path(..split.parts.slice(0, boundary)) }
  let sink = if carrier != none {
    curve-api.trim(split.curve, start-outset: half-length, accuracy: accuracy)
  } else if sink-route.len() == 0 { split.parts.at(boundary) }
    else { curve-api.path(..split.parts.slice(boundary)) }
  if routed {
    source = _trim-routed-path(source, start-outset: source-outset, accuracy: accuracy)
    sink = _trim-routed-path(sink, end-outset: sink-outset, accuracy: accuracy)
  }
  let source-split-outset = 0
  let sink-split-outset = 0
  if split-outset > 0 {
    let source-length = curve-api.length(source, accuracy: accuracy)
    let sink-length = curve-api.length(sink, accuracy: accuracy)
    source-split-outset = calc.min(split-outset, source-length)
    sink-split-outset = calc.min(split-outset, sink-length)
    source = if source-split-outset == source-length {
      curve-api.path()
    } else {
      curve-api.trim(
        source,
        end-outset: source-split-outset,
        accuracy: accuracy,
      )
    }
    sink = if sink-split-outset == sink-length {
      curve-api.path()
    } else {
      curve-api.trim(sink, start-outset: sink-split-outset, accuracy: accuracy)
    }
  }

  (
    source: source,
    sink: sink,
    curve: split.curve,
    split-gap: source-split-outset + sink-split-outset,
  )
}
#let to-cetz-edge-halves(
  edge,
  nodes,
  options,
) = {
  let halves = edge-halves(
    edge,
    nodes,
    (
      omega: options.omega,
      source-outset: options.source-outset,
      sink-outset: options.sink-outset,
      split-gap: options.at("split-gap", default: 0),
      accuracy: options.accuracy,
    ),
  )
  curve-api.to-cetz(halves.source, unit: options.unit, ..options.source-style)
  curve-api.to-cetz(halves.sink, unit: options.unit, ..options.sink-style)
}

#let _edge-geometry-halves(
  edge,
  nodes,
  node-boxes,
  source-style,
  sink-style,
  options,
) = {
  if (
    _style-value(source-style, "source-anchor") != auto
      or _style-value(sink-style, "sink-anchor") != auto
  ) {
    return _anchored-edge-geometry-halves(
      edge,
      node-boxes,
      source-style,
      sink-style,
      options,
    )
  }

  let omega = options.omega
  let source-outset = options.source-outset
  let sink-outset = options.sink-outset
  let accuracy = options.accuracy
  let label-pos = options.label-pos
  let route-mode = _style-value(source-style, "route")
  if route-mode == "straight-through" {
    let start = _point(nodes.at(edge.source.node).pos)
    let route = _point(edge.pos)
    let end = _point(nodes.at(edge.sink.node).pos)
    let split = _straight-through-route-split(start, route, end)
    return _split-edge-geometry(
      split.source,
      split.sink,
      split.curve,
      source-style,
      sink-style,
      source-outset,
      sink-outset,
      label-pos,
      accuracy,
    )
  }
  let routed-edge = if (
    _style-value(source-style, "route-points") == "ignore"
      and _style-value(sink-style, "route-points") == "ignore"
  ) {
    edge + (
      data: _data-fields(edge) + (layout-carrier: none),
      source: edge.source + (route-points: ()),
      sink: edge.sink + (route-points: ()),
    )
  } else { edge }
  let base = edge-halves(routed-edge, nodes, (
    omega: omega,
    source-outset: 0,
    sink-outset: 0,
    split-gap: 0,
    accuracy: accuracy,
  ))
  _split-edge-geometry(
    base.source,
    base.sink,
    base.curve,
    source-style,
    sink-style,
    source-outset,
    sink-outset,
    label-pos,
    accuracy,
  )
}


#let _bezier-element(segment, style) = {
  if _has-mark(style) {
    return _mark-carrier-elements(
      curve-api.from-cubic(segment),
      style,
      paint: true,
    ).flatten()
  }
  cetz.draw.bezier(
    _point(segment.start),
    _point(segment.end),
    _point(segment.control-start),
    _point(segment.control-end),
    .._draw-style(style),
  )
}

#let _segments-path(segments) = {
  curve-api.path(..segments.map(curve-api.from-cubic))
}

#let _pattern-path(
  path,
  style,
  phase: auto,
  anchor-start: true,
  anchor-end: true,
  split-at: (),
) = {
  let pattern-style = _pattern-style(style)
  let length = curve-api.length(path, accuracy: pattern-style.pattern-accuracy)
  let pattern = pattern-style.pattern
  let wavelength = pattern-style.pattern-wavelength
  let samples = pattern-style.pattern-samples-per-period
  let phase = if phase == auto { pattern-style.pattern-phase } else { phase }
  assert(wavelength > 0, message: "pattern-wavelength must be positive")
  // Fit the physical endpoints before dividing the decorated path for painting.
  let natural = (
    pattern-style.pattern-natural-endpoints and anchor-start and anchor-end
  )
  if natural and length > 0 {
    assert(
      type(pattern) == str and pattern.trim() in ("coil", "helix", "spring"),
      message: "pattern-natural-endpoints requires a built-in coil",
    )
    pattern = (
      kind: "fitted-coil",
      fit-length: length,
      amplitude: pattern-style.pattern-amplitude,
      wavelength: wavelength,
      samples-per-period: calc.max(1, samples),
      longitudinal-scale: pattern-style.pattern-coil-longitudinal-scale,
    )
    wavelength = length
    samples = calc.max(1, samples)
    phase = 0
  } else if (
    pattern-style.pattern-fit and anchor-start and anchor-end and length > 0
  ) {
    wavelength = length / calc.max(1, calc.round(length / wavelength))
  }
  let patterned = curve-api.pattern(
    path,
    pattern: pattern,
    amplitude: pattern-style.pattern-amplitude,
    wavelength: wavelength,
    phase: phase,
    samples-per-period: samples,
    coil-longitudinal-scale: pattern-style.pattern-coil-longitudinal-scale,
    anchor-start: anchor-start,
    anchor-end: anchor-end,
    endpoint-slope: pattern-style.pattern-endpoint-slope,
    accuracy: pattern-style.pattern-accuracy,
    split-at: split-at,
  )
  patterned
}

#let _segments-elements(segments, style, phase, anchor-start, anchor-end, complete: true) = {
  if _style-value(style, "label-only") { return (elements: (), length: 0) }
  if _has-mark(style) {
    return _derived-path-elements(
      _segments-path(segments),
      style,
      phase,
      anchor-start,
      anchor-end,
      complete: complete,
    )
  }
  let elements = ()
  let length = 0
  if _has-pattern(style) {
    let pattern-style = _pattern-style(style)
    let path = _segments-path(segments)
    length = curve-api.length(path, accuracy: pattern-style.pattern-accuracy)
    let pattern = pattern-style.pattern
    let wavelength = pattern-style.pattern-wavelength
    let samples = pattern-style.pattern-samples-per-period
    let phase = if phase == auto { pattern-style.pattern-phase } else { phase }
    assert(wavelength > 0, message: "pattern-wavelength must be positive")
    // Fit only complete edges; split styles and crossing gaps retain phase continuity.
    let natural = complete and pattern-style.pattern-natural-endpoints and anchor-start and anchor-end
    if natural and length > 0 {
      assert(
        type(pattern) == str and pattern.trim() in ("coil", "helix", "spring"),
        message: "pattern-natural-endpoints requires a built-in coil",
      )
      pattern = (
        kind: "fitted-coil",
        fit-length: length,
        amplitude: pattern-style.pattern-amplitude,
        wavelength: wavelength,
        samples-per-period: calc.max(1, samples),
        longitudinal-scale: pattern-style.pattern-coil-longitudinal-scale,
      )
      wavelength = length
      samples = calc.max(1, samples)
      phase = 0
    } else if complete and pattern-style.pattern-fit and anchor-start and anchor-end and length > 0 {
      wavelength = length / calc.max(1, calc.round(length / wavelength))
    }
    let draw-style = _draw-style(style)
    let unit = draw-style.remove("unit", default: 1)
    let patterned = curve-api.pattern-to-cetz(
      path,
      pattern: pattern,
      amplitude: pattern-style.pattern-amplitude,
      wavelength: wavelength,
      phase: phase,
      samples-per-period: samples,
      coil-longitudinal-scale: pattern-style.pattern-coil-longitudinal-scale,
      anchor-start: anchor-start,
      anchor-end: anchor-end,
      endpoint-slope: pattern-style.pattern-endpoint-slope,
      accuracy: pattern-style.pattern-accuracy,
      unit: unit, style: draw-style,
    )
    elements.push(patterned)
  } else {
    for segment in segments {
      elements.push(curve-api.to-cetz(
        curve-api.from-cubic(segment),
        .._draw-style(style),
      ))
    }
  }
  (elements: elements, length: length)
}

// Windows are distances on the carrier, not on the longer decorated curve.
#let _path-window-elements(path, style, windows) = {
  let windows = windows.filter(window => window.end > window.start)
  if windows.len() == 0 { return () }
  let parts = if _has-pattern(style) {
    let boundaries = windows.map(window => (window.start, window.end)).flatten()
    _pattern-path(path, style, split-at: boundaries).parts
  } else { () }
  let total = curve-api.length(path, accuracy: _style-value(style, "accuracy"))
  let elements = ()
  for (index, window) in windows.enumerate() {
    if not _style-value(window.style, "label-only") {
      let piece = if _has-pattern(style) { parts.at(2 * index + 1) } else {
        curve-api.trim(
          path,
          start-outset: window.start,
          end-outset: total - window.end,
          accuracy: _style-value(style, "accuracy"),
        )
      }
      elements.push(curve-api.to-cetz(piece, .._draw-style(_without-mark-style(
        window.style,
      ))))
    }
  }
  elements
}

#let _half-paint-windows(halves, source-style, sink-style, total) = {
  if halves.at("split-gap", default: 0) == 0 and _same-draw-path-style(
    _without-mark-style(source-style), _without-mark-style(sink-style),
  ) {
    return ((start: 0, end: total, style: source-style),)
  }
  let accuracy = _style-value(source-style, "accuracy")
  let source-end = calc.min(total, curve-api.length(
    _segments-path(halves.source),
    accuracy: accuracy,
  ))
  let sink-start = if halves.at("split-gap", default: 0) == 0 {
    source-end
  } else {
    calc.max(
      source-end,
      total - curve-api.length(_segments-path(halves.sink), accuracy: accuracy),
    )
  }
  (
    (start: 0, end: source-end, style: source-style),
    (start: sink-start, end: total, style: sink-style),
  )
}

// Canonical mark geometry is independent of the candidate carrier.
#let _mark-template(ctx, entry, unresolved-placement: false) = {
  let (shape, defaults) = cetz.mark-shapes.get-mark(
    ctx,
    entry.symbol,
  )
  let symbol = ctx.marks.mnemonics.at(
    entry.symbol,
    default: entry.symbol,
  )
  let builtin = symbol not in ctx.marks.marks
  if builtin {
    symbol = cetz
      .mark-shapes
      .mnemonics
      .at(symbol, default: (symbol, (:)))
      .first()
  }
  // A custom shape receives the full processed entry and may use a relative
  // pos/offset to change its geometry. It needs its actual carrier context.
  if unresolved-placement and not builtin and (
    type(entry.pos) == ratio or type(entry.offset) == ratio
  ) { return none }
  for flag in ("reverse", "flip", "harpoon") {
    entry.at(flag) = (
      entry.at(flag) != defaults.at(flag, default: false)
    )
  }
  entry.mark = none
  let mark = cetz.mark._eval-mark-shape-and-anchors(
    ctx,
    shape(entry),
    entry,
  )
  // Triangle/straight stroke anchors are not their geometric tip/back;
  // in particular, straight's declared base is beside its tip.
  if builtin and symbol in ("triangle", "straight") {
    mark.tip = (0, 0, 0)
    mark.base = (entry.length, 0, 0)
    mark.center = cetz.vector.lerp(mark.tip, mark.base, 0.5)
    mark.reverse-tip = mark.base
    mark.reverse-base = mark.tip
    mark.reverse-center = mark.center
  }
  // Let CeTZ resolve reversal, slant and anchors on a straight reference,
  // then map both contacts to a chord of the full, unpatterned carrier.
  let reference = cetz.drawable.line-strip((mark.tip, mark.base))
  // Keep the contact pair even for a zero-length mark.
  reference.segments = ((mark.tip, false, (("l", mark.base),)),)
  mark.drawables.push(reference)
  mark = cetz.mark.transform-mark(
    entry,
    mark,
    (0, 0, 0),
    (1, 0, 0),
    reverse: entry.reverse,
    slant: entry.slant,
    flip: entry.flip,
    harpoon: entry.harpoon,
  )
  let reference = mark.drawables.pop().segments.first()
  let tip = reference.first()
  let back = reference.last().last().last()
  let axis = cetz.vector.sub(back, tip)
  let length = cetz.vector.len(axis)
  (entry: entry, mark: mark, builtin: builtin, symbol: symbol,
    tip: tip, back: back, length: length)
}

#let _mark-carrier-style(draw-style, ctx) = {
  let resolved = cetz.styles.resolve(ctx.style, merge: draw-style, root: "bezier")
  if ctx.at("_perspective-projection", default: false) {
    resolved.mark.transform-shape = true
  }
  resolved
}

// Both painted arrows and numeric footprints use the same canonical shape
// preparation. Only placement ratios may remain unresolved in shared templates.
#let _mark-templates(ctx, style, path-length) = {
  let sides = ()
  for root in ("start", "end") {
    let templates = ()
    for (index, entry) in cetz.mark.process-style(ctx, style, root, path-length).enumerate() {
      if entry.symbol == none { continue }
      let prepared = _mark-template(ctx, entry, unresolved-placement: path-length == none)
      if prepared == none { return none }
      templates.push((..prepared, index: index))
    }
    sides.push(templates)
  }
  sides
}

// Resolve styles and custom marker geometry once, before positioning the mark
// on its carrier. Both painting and candidate collision bounds use this plan.
#let _prepare-mark-carrier(draw-style, element, paint, ratio, shift, ctx) = {
  let resolved = _mark-carrier-style(draw-style, ctx)
  let transform = ctx.transform
  let plain = element.first()(ctx + (transform: cetz.matrix.ident(4)))
  let carrier = plain.drawables.first()
  // Match CeTZ's coordinate space so physical mark sizes survive canvas transforms.
  let flat = not resolved.mark.transform-shape
  if flat {
    carrier = cetz
      .drawable
      .apply-transform(
        cetz.matrix.mul-mat(
          cetz.matrix.transform-scale((1, 1, 0)),
          transform,
        ),
        carrier,
      )
      .first()
  }
  let total = cetz.path-util.length(carrier.segments)
  let mark-ctx = ctx + (resolve-coordinate: ())
  let templates = ()
  let marks = ()
  if total > 0 {
    for (side, prepared-marks) in _mark-templates(mark-ctx, resolved.mark, total).enumerate() {
      let at = if ratio == none { 0 } else {
        if side == 0 { ratio * total + shift }
        else { (1 - ratio) * total - shift }
      }
      for prepared in prepared-marks {
        let entry = prepared.entry
        if entry.pos != none { at = entry.pos }
        at += entry.offset
        templates.push(prepared.mark.drawables)
        marks.push((
          tip: prepared.tip, back: prepared.back, length: prepared.length,
          at: at, side: side,
          shorten: ratio == none and entry.shorten-to != none
            and (entry.shorten-to == auto or prepared.index <= entry.shorten-to),
          straight: prepared.builtin and prepared.symbol == "straight",
        ))
        at += prepared.length + entry.sep
      }
    }
  }
  (
    plain: plain, carrier: carrier, transform: transform, flat: flat,
    paint: paint, templates: templates,
    geometry: (segments: carrier.segments, total: total, paint: paint, marks: marks),
  )
}

// The native batch receives actual canonical geometry, not an approximate head
// envelope. Context-dependent hooks and shapes retain their drawing semantics.
#let _mark-carrier-footprint-spec(ctx, packets, style) = {
  if ("footprints" not in cetz.mark or not _has-mark(style) or _has-pattern(style) or ctx.debug
    or (type(ctx.resolve-coordinate) == array and ctx.resolve-coordinate.len() > 0)
    or cetz.mark.check-mark(cetz.styles.resolve(ctx.style, root: "line").mark)
    or cetz.mark.check-mark(cetz.styles.resolve(ctx.style, root: "bezier").mark)
    or not style.at("join", default: true) or style.at("close", default: false)) {
    return none
  }
  let style = _positioned-mark-style(style)
  let draw-style = _draw-style(style)
  let resolved = _mark-carrier-style(draw-style, ctx)
  let flat = not resolved.mark.transform-shape
  let transform = ctx.transform
  // A collapsed carrier never evaluates its custom shape when painted. Keep
  // that conditional evaluation for singular projections of the drawing plane.
  if (flat and transform.at(0).at(0) * transform.at(1).at(1)
      - transform.at(0).at(1) * transform.at(1).at(0) == 0) { return none }
  let mark-ctx = ctx + (resolve-coordinate: ())
  let unit = draw-style.at("unit", default: 1)
  if packets.any(packet => not packet.supported or (
    not packet.all-single and (type(unit) not in (int, float) or unit == 0)
  )) { return none }
  // Zero-length carriers never evaluate custom mark shapes when painted.
  if not packets.any(packet => packet.nonzero) { return none }
  // A single cubic uses the Bezier root. Longer carriers use merge-path's
  // unrooted style, just as _mark-carrier-input does for painting.
  let shaft-styles = ()
  for root in ("bezier", ()) {
    let shaft = cetz.styles.resolve(ctx.style, merge: draw-style + (mark: none), root: root)
    let stroke = cetz.util.resolve-stroke(shaft.stroke)
    shaft-styles.push((
      shaft-radius: cetz.util.resolve-number(ctx, stroke.thickness) / 2,
      shaft-visible: shaft.stroke != none or shaft.fill != none,
    ))
  }
  let templates = _mark-templates(mark-ctx, resolved.mark, none)
  if templates == none { return none }
  let mark-ratio = _mark-ratio(style)
  let marks = ()
  for (side, prepared-marks) in templates.enumerate() {
    for prepared in prepared-marks {
      let entry = prepared.entry
      let distances = ()
      for value in (entry.pos, entry.offset) {
        distances.push(if value == none { none } else {
          (value: if type(value) == ratio { value / 100% } else { value },
            relative: type(value) == ratio)
        })
      }
      let drawables = ()
      for drawable in prepared.mark.drawables {
        if cetz.drawable.TAG.hidden in drawable.tags { continue }
        if (drawable.type == "path" and drawable.at("stroke", default: none) == none
          and drawable.at("fill", default: none) == none) { continue }
        let stroke = cetz.util.resolve-stroke(drawable.at("stroke", default: none))
        let radius = cetz.util.resolve-number(ctx, stroke.thickness) / 2
        if drawable.type == "path" {
          drawables.push((type: "path", segments: drawable.segments, radius: radius, visible: true))
        } else if drawable.type == "content" {
          drawables.push((type: "content", pos: drawable.pos, width: drawable.width,
            height: drawable.height, radius: radius, visible: true))
        }
      }
      marks.push((
        tip: prepared.tip, back: prepared.back, length: prepared.length,
        side: side,
        shorten: mark-ratio == none and entry.shorten-to != none
          and (entry.shorten-to == auto or prepared.index <= entry.shorten-to),
        straight: prepared.builtin and prepared.symbol == "straight",
        pos: distances.first(), offset: distances.last(), sep: entry.sep,
        drawables: drawables,
      ))
    }
  }
  (paths: packets.map(packet => packet.footprints), shaft-styles: shaft-styles,
    transform: ctx.transform,
    flat: flat,
    ratio: mark-ratio, shift: _style-value(style, "mark-shift"), marks: marks)
}

#let _paint-mark-carrier(plan, geometry) = {
  let painted = plan.carrier + (segments: geometry.segments)
  if not plan.paint { painted.stroke = none; painted.fill = none }
  let marks = ()
  for (template, placement) in plan.templates.zip(geometry.marks) {
    marks += cetz.drawable.apply-transform(placement.alignment, template)
  }
  let drawables = (painted,) + cetz.drawable.apply-tags(marks, cetz.drawable.TAG.mark)
  if not plan.flat {
    drawables = cetz.drawable.apply-transform(plan.transform, drawables)
  }
  (
    ..plan.plain,
    ctx: plan.plain.ctx + (transform: plan.transform),
    anchors: plan.plain.anchors.with(transform: plan.transform),
    drawables: drawables,
  )
}

// Pure-Typst contact placement and shaft trimming fallback when CeTZ does not
// provide the optional native `cetz.mark.geometry` batch kernel.
#let _mark-carrier-geometry(carrier) = {
  let total = carrier.total
  let cuts = (none, none)
  let marks = ()
  for entry in carrier.marks {
    let (tip, back, length, at, side) = (entry.tip, entry.back, entry.length, entry.at, entry.side)
    let axis = cetz.vector.sub(back, tip)
    let compression = if length == 0 { 1 } else { calc.min(1, total / length) }
    let direction = if axis.first() < 0 { -1 } else { 1 }
    let stations = ()
    for point in (tip, back) {
      stations.push(at + if length == 0 { 0 } else {
        cetz.vector.dot(point, axis) / length * direction * compression
      })
    }
    let low = calc.min(..stations)
    let span = calc.abs(stations.last() - stations.first())
    let inward = calc.clamp(low, 0, calc.max(0, total - span)) - low
    stations = (
      calc.clamp(stations.first() + inward, 0, total),
      calc.clamp(stations.last() + inward, 0, total),
    )
    let contacts = ()
    for station in stations {
      contacts.push(cetz.path-util.point-at(carrier.segments, if side == 1 { total - station } else { station }))
    }
    let chord = cetz.vector.sub(contacts.last().point, contacts.first().point)
    let angle = if cetz.vector.len(chord) == 0 { 0deg } else { calc.atan2(..chord.slice(0, 2)) }
    let reference-angle = if length == 0 { 0deg } else { calc.atan2(..axis.slice(0, 2)) }
    let alignment = cetz.matrix.mul-mat(
      cetz.matrix.transform-translate(..contacts.first().point),
      cetz.matrix.transform-rotate-z(angle),
      cetz.matrix.transform-scale((if length == 0 { 1 } else { cetz.vector.len(chord) / length }, 1, 1)),
      cetz.matrix.transform-rotate-z(-reference-angle),
      cetz.matrix.transform-translate(..cetz.vector.scale(tip, -1)),
    )
    marks.push((alignment: alignment))
    if entry.shorten {
      let contact = if entry.straight { 0 } else { if stations.first() > stations.last() { 0 } else { 1 } }
      cuts.at(side) = contacts.at(contact)
    }
  }
  let painted = carrier.segments
  if carrier.paint and cuts != (none, none) {
    let (origin, closed, commands) = carrier.segments.first()
    let bezier = cetz.path-util.bezier
    let bounds = cuts.enumerate().map(((side, cut)) => {
      if cut == none { return side * commands.len() }
      let (kind, ..args) = commands.at(cut.segment-index)
      let t = if kind == "l" {
        cut.distance / cetz.vector.dist(cut.previous-point, args.last())
      } else {
        bezier.cubic-t-for-distance(cut.previous-point, args.last(), ..args.slice(0, 2), cut.distance, samples: cetz.path-util.number-of-samples(auto))
      }
      cut.segment-index + calc.clamp(t, 0, 1)
    })
    painted = ()
    if bounds.first() < bounds.last() {
      let first = calc.floor(bounds.first())
      let last = calc.ceil(bounds.last()) - 1
      if first > 0 { origin = commands.at(first - 1).last() }
      commands = commands.slice(first, last + 1)
      let end = bounds.last() - last
      let start = (bounds.first() - first) / if first == last { end } else { 1 }
      for (side, t) in (end, start).enumerate() {
        let index = if side == 0 { commands.len() - 1 } else { 0 }
        let previous = if index == 0 { origin } else { commands.at(index - 1).last() }
        let (kind, ..args) = commands.at(index)
        if kind == "c" {
          let (s, e, c1, c2) = bezier.split(previous, args.last(), ..args.slice(0, 2), t).at(side)
          if side == 1 { origin = s }
          args = (c1, c2, e)
        } else if side == 0 {
          args = (cetz.vector.lerp(previous, args.last(), t),)
        } else { origin = cetz.vector.lerp(previous, args.last(), t) }
        commands.at(index) = (kind, ..args)
      }
      painted = ((origin, closed, commands),)
    }
  }
  (segments: painted, marks: marks)
}

#let _resolve-mark-carriers(carriers) = {
  if carriers.len() == 0 { return () }
  if "geometry" in cetz.mark {
    cetz.mark.geometry(carriers)
  } else {
    carriers.map(_mark-carrier-geometry)
  }
}

#let _mark-carrier(draw-style, element, paint, ratio, shift, ctx) = {
  let plan = _prepare-mark-carrier(draw-style, element, paint, ratio, shift, ctx)
  _paint-mark-carrier(plan, _resolve-mark-carriers((plan.geometry,)).first())
}

#let _mark-carrier-input(path, style, paint: false) = {
  let segments = curve-api.segments(path)
  let style = _positioned-mark-style(style)
  let draw-style = _draw-style(style)
  let plain-style = draw-style + (mark: none)
  let element = if segments.len() == 1 {
    _bezier-element(segments.first(), plain-style)
  } else { curve-api.to-cetz(path, ..plain-style) }
  (draw-style, element, paint, _mark-ratio(style), _style-value(style, "mark-shift"))
}

#let _mark-carrier-elements(path, style, paint: false) = {
  if style == none or not _has-mark(style) or curve-api.segments(path).len() == 0 { return () }
  ((_mark-carrier.with(.._mark-carrier-input(path, style, paint: paint)),),)
}

// Keep geometry preparation independent of the element callback wrapper, so
// candidate arrows can share one numeric placement batch with ordinary drawing.
#let _derived-path(path, style, phase, anchor-start, anchor-end, complete: true) = {
  let segments = curve-api.segments(path)
  if segments.len() == 0 { return (elements: (), marker: none, length: 0) }
  if _has-mark(style) {
    if _has-pattern(style) {
      let painted = _segments-elements(segments, _without-mark-style(style), phase, anchor-start, anchor-end, complete: complete)
      (..painted, marker: _mark-carrier-input(path, style))
    } else {
      (elements: (), marker: _mark-carrier-input(path, style, paint: true),
        length: curve-api.length(path, accuracy: _style-value(style, "accuracy")))
    }
  } else {
    (.._segments-elements(segments, style, phase, anchor-start, anchor-end, complete: complete), marker: none)
  }
}

#let _derived-path-elements(path, style, phase, anchor-start, anchor-end, complete: true) = {
  let prepared = _derived-path(path, style, phase, anchor-start, anchor-end, complete: complete)
  (
    elements: prepared.elements + if prepared.marker == none { () } else {
      ((_mark-carrier.with(..prepared.marker),),)
    },
    length: prepared.length,
  )
}

#let _derived-segments-elements(
  segments,
  style,
  phase,
  anchor-start,
  anchor-end,
  complete: true,
) = {
  if segments.len() == 0 {
    (elements: (), length: 0)
  } else {
    _derived-path-elements(
      _segments-path(segments),
      style,
      phase,
      anchor-start,
      anchor-end,
      complete: complete,
    )
  }
}

#let _path-elements(path, style, phase, anchor-start, anchor-end, label-pos) = {
  _derived-path-elements(
    _path-layer(path, style, 0, 0, label-pos, auto),
    style,
    phase,
    anchor-start,
    anchor-end,
  )
}

#let _center-mark-style(source-style, sink-style) = {
  for style in (source-style, sink-style) {
    if (
      style != none
        and _has-mark(style)
        and (
          _mark-ratio(style) != none
            or _mark-position(style) == "center-if-dangling"
        )
    ) {
      return style
    }
  }
  none
}

#let _paired-carrier-style(path, halves, style) = {
  if style == none or _mark-position(style) != "center-if-dangling" {
    return style
  }
  let accuracy = _style-value(style, "accuracy")
  let total = curve-api.length(path, accuracy: accuracy)
  let source-length = if halves.source.len() == 0 {
    0
  } else {
    curve-api.length(_segments-path(halves.source), accuracy: accuracy)
  }
  (
    style
      + (
        mark-position: if total <= accuracy { 0.5 } else {
          source-length / total
        },
      )
  )
}

#let _path-mid-frame(path, accuracy, shift: 0) = {
  let segments = curve-api.segments(path)
  if segments.len() == 0 {
    return none
  }
  let total = curve-api.length(path, accuracy: accuracy)
  let at = calc.clamp(total / 2 + shift, 0, total)
  let (segment, t) = if at == 0 {
    (segments.first(), 0)
  } else if at == total {
    (segments.last(), 1)
  } else if total <= accuracy {
    (segments.first(), 0)
  } else {
    let prefix = curve-api.segments(curve-api.trim(
      path, end-outset: total - at, accuracy: accuracy,
    ))
    if prefix.len() == 0 { (segments.first(), 0) } else { (prefix.last(), 1) }
  }
  (
    point: if t == 0 { segment.start } else { segment.end },
    tangent: curve-api.cubic-tangent(segment, t),
  )
}

#let _label-side(style, frame, label-pos, label-origin) = {
  let side = _style-value(style, "label-side")
  if side == auto {
    if label-pos == none or label-origin == none {
      if _style-value(style, "offset") < 0 { -1 } else { 1 }
    } else {
      let toward = _point-sub(_point(label-pos), _point(label-origin))
      if _point-length(toward) <= 1e-9 {
        return if _style-value(style, "offset") < 0 { -1 } else { 1 }
      }
      let cross = (
        _point-x(frame.tangent) * _point-y(toward)
          - _point-y(frame.tangent) * _point-x(toward)
      )
      if cross < 0 { -1 } else { 1 }
    }
  } else if side in ("left", "+") {
    1
  } else if side in ("right", "-") {
    -1
  } else if type(side) in (int, float) {
    if side < 0 { -1 } else { 1 }
  } else {
    panic("draw: label-side must be auto, left, right, +, -, or a number")
  }
}

#let _layer-label(style, data) = if style == none {
  none
} else {
  _as-content(_call(_style-value(style, "label"), data))
}

#let _has-layer-label(layers, data) = layers.any(style => (
  _layer-label(style, data) != none
))

// Collision footprints use actual rendered shafts and marks. Keep separate
// pieces: the empty space between an arrow and its text is not occupied.
// Each group starts from the same context; candidate arrows must not inherit
// another candidate's styles, named anchors or coordinate state.
#let _annotation-drawable-bounds(ctx, drawables) = {
  let arrow-bounds = ()
  for drawable in drawables {
    if cetz.drawable.TAG.hidden in drawable.tags { continue }
    if drawable.type == "path" and drawable.at("stroke", default: none) == none and drawable.at("fill", default: none) == none { continue }
    let stroke = cetz.util.resolve-stroke(drawable.at("stroke", default: none))
    let radius = cetz.util.resolve-number(ctx, stroke.thickness) / 2
    let pieces = ()
    if drawable.type == "path" {
      if cetz.drawable.TAG.mark in drawable.tags {
        pieces.push(cetz.path-util.bounds(drawable.segments))
      } else {
        for (start, _, commands) in drawable.segments {
          for command in commands {
            pieces.push(cetz.path-util.bounds(((start, false, (command,)),)))
            start = command.last()
          }
        }
      }
    } else if drawable.type == "content" {
      let (x, y, _) = drawable.pos
      pieces.push(((x - drawable.width / 2, y - drawable.height / 2),
        (x + drawable.width / 2, y + drawable.height / 2)))
    }
    for points in pieces {
      if points.len() == 0 { continue }
      let xs = ()
      let ys = ()
      for point in points { xs.push(point.at(0)); ys.push(point.at(1)) }
      arrow-bounds.push((
        left: calc.min(..xs) - radius,
        right: calc.max(..xs) + radius,
        bottom: calc.min(..ys) - radius,
        top: calc.max(..ys) + radius,
      ))
    }
  }
  arrow-bounds
}

#let _annotation-bounds(ctx, groups) = {
  groups.map(group => _annotation-drawable-bounds(ctx,
    cetz.process.many(ctx, group.flatten(), compute-bounds: false).drawables))
}

#let _annotation-path-bounds(ctx, paths) = {
  let prepared = ()
  let carriers = ()
  for path in paths {
    // Preserve pattern/custom element state before resolving its marker.
    let painted = cetz.process.many(ctx, path.elements.flatten(), compute-bounds: false)
    let plan = if path.marker == none { none } else {
      _prepare-mark-carrier(..path.marker, painted.ctx)
    }
    prepared.push((painted: painted.drawables, marker: plan))
    if plan != none { carriers.push(plan.geometry) }
  }
  let placements = _resolve-mark-carriers(carriers)
  let next = 0
  let results = ()
  for path in prepared {
    let drawables = path.painted
    if path.marker != none {
      drawables += _paint-mark-carrier(path.marker, placements.at(next)).drawables
      next += 1
    }
    results.push(_annotation-drawable-bounds(ctx, drawables))
  }
  results
}

// One native request owns all candidate shaft/mark bounds for this label.
// The general rendering owner remains the reference for geometry whose custom
// callbacks depend on the individual carrier or on CeTZ's evolving context.
#let _annotation-candidate-bounds(ctx, packets, style) = {
  let spec = if "footprints" in cetz.mark {
    _mark-carrier-footprint-spec(ctx, packets, style)
  } else { none }
  if spec == none {
    let paths = packets.map(packet => cbor(packet.layers).map(layer =>
      layer.path + (offset: packet.offset))).flatten()
    _annotation-path-bounds(ctx, paths.map(path =>
      _derived-path(path, style, auto, true, true)))
  } else { cetz.mark.footprints(spec, format: "cbor") }
}

// Flatten only the finite attachment geometry. Affine transformation happens
// before the flatness test, so rotated text and scaled canvases use one metric.
#let _label-path-lines(ctx, path, accuracy) = {
  if path == none { return () }
  cbor(_plugin.label_path_lines(cbor.encode((
    segments: curve-api.segments(path),
    transform: ctx.transform.map(row => row.map(float)),
    accuracy: accuracy,
  )))).fold((), (all, lines) => all + lines)
}

// Find actual clearance from a measured quad to the finite attachment path.
// The arc frame is unchanged; only its outward normal offset is adjusted.
#let _label-attachment-offset(lines, corners, frame, outward, gap, initial) = {
  cbor(_plugin.label_attachment_offset(cbor.encode((
    lines: lines, corners: corners.map(_point), frame: frame,
    outward: _point(outward), gap: gap, initial: initial,
  ))))
}

// A `label-range` holds `_label-range-steps + 1` evenly spaced candidate
// positions; gap tiers step out at the `_label-range-tier-steps` among them.
#let _label-range-steps = 16
#let _label-range-tier-steps = (0, 4, 8, 12, 16)

#let _layer-label-element(ctx, path, style, label-pos, data, href: none, fixed-position: none, endpoint-direction: none, placement: false) = {
  let label = _layer-label(style, data)
  if label == none { return none }
  if href != none { label = link(href, label) }
  let edge = data.at("edge", default: none)
  let label-origin = if edge == none { none } else { edge.at("pos", default: none) }
  let accuracy = _style-value(style, "accuracy")
  let shift = _style-value(style, "label-shift")
  let frame = if fixed-position != none {
    (point: _point(fixed-position), tangent: (1, 0))
  } else { _path-mid-frame(path, accuracy, shift: shift) }
  if frame == none { return none }
  let attached = _style-value(style, "label-path")
  let side = _label-side(
    if attached == none { style } else { style + (offset: _style-value(attached, "offset")) },
    frame,
    if attached != none and _style-value(attached, "offset-side") != "label" { none } else { label-pos },
    label-origin,
  )
  let label-style = _style(_style-value(style, "label-style"), data)
  let gap = calc.max(0, _style-value(style, "label-gap"))
  // Explicit anchors are deliberate placement, not a request for box clearance.
  let clear-box = label-style.at("anchor", default: auto) in (auto, "auto")
  if clear-box { label-style.anchor = "center" }
  // CeTZ owns text bounds, wrapping, padding and rotation; measure its actual box.
  let element = cetz.draw.content((0, 0), label, padding: 0, ..label-style)
  let measured = element.first()(ctx)
  let origin = cetz.matrix.mul4x4-vec3(ctx.transform, (0, 0, 0))
  let corners = ()
  for anchor in ("north-west", "north-east", "south-west", "south-east") {
    corners.push(cetz.vector.sub((measured.anchors)(anchor), origin))
  }
  let total = if path == none { 0 } else { curve-api.length(path, accuracy: accuracy) }
  let movable = placement and fixed-position == none and clear-box and _style-value(style, "label-slide") and total > accuracy
  let sides = (side,)
  if movable and _style-value(style, "label-side") == auto { sides.push(-side) }
  // Momentum annotations share one full carrier. The short arrow is painted
  // only after choosing the label position, with exactly the same arc shift.
  let paths = sides.map(candidate-side => if attached == none { path } else {
    _path-layer(path, attached + (
      offset: calc.abs(_style-value(attached, "offset")) * candidate-side,
      offset-side: none, length: none, ratio: none, resolve-length: "none", shift: 0,
    ), 0, 0, none, auto)
  })
  let attachment = clear-box and fixed-position == none
  let carrier-segments = if attachment and path != none { curve-api.segments(path) } else { () }
  let label-range = _style-value(style, "label-range")
  let path-options = paths.map(candidate-path => {
    let total = if candidate-path == none { 0 } else { curve-api.length(candidate-path, accuracy: accuracy) }
    let preferred = calc.clamp(total / 2 + shift, 0, total)
    let low = 0
    let high = total
    if movable and attached != none {
      let centered = _path-layer(candidate-path, attached + (offset: 0, offset-side: none, shift: 0), 0, 0, none, auto)
      let half-length = curve-api.length(centered, accuracy: accuracy) / 2
      let relative-shift = _style-value(attached, "shift") - shift
      // Bound the shared displacement so neither end of the arrow is clamped
      // independently of its label. Deliberate pinned placements still clamp.
      low = calc.clamp(half-length - relative-shift, 0, total)
      high = calc.clamp(total - half-length - relative-shift, low, total)
      preferred = calc.clamp(preferred, low, high)
    }
    if movable and label-range != none {
      // A window of arc fractions, such as the half of a half-edge nearer its
      // vertex. Candidates step evenly through it rather than the carrier.
      low = calc.clamp(label-range.at(0) * total, low, high)
      high = calc.clamp(label-range.at(1) * total, low, high)
      preferred = calc.clamp(preferred, low, high)
    }
    (
      total: total, preferred: preferred, low: low, high: high,
    )
  })
  let batches = ()
  let packets = ()
  let extra-batches = ()
  let extra-packets = ()
  let along-batches = ()
  let along-packets = ()
  let candidate-count = 0
  let configured-tiers = _style-value(style, "label-gap-tiers")
  let extra-tiers = if movable and clear-box and type(configured-tiers) == array {
    configured-tiers
  } else { () }
  let along = _style-value(style, "label-along")
  let along-tiers = if movable and clear-box and along != none and label-range != none {
    along.tiers
  } else { () }
  let avoid-arrow-edges = _style-value(style, "label-arrow-avoid-edges") == true
  let arrow-unit = if attached == none { 1 } else {
    _draw-style(_positioned-mark-style(attached)).at("unit", default: 1)
  }
  for (path-index, options) in path-options.enumerate() {
    let positions = (options.preferred,)
    // Even steps through a label range, of which the tier steps step out.
    let range-step(i) = options.low + (options.high - options.low) * i / _label-range-steps
    if movable {
      // Stay inside the carrier; endpoints belong to the vertex labels.
      let slides = if label-range == none {
        range(3, 30).map(i => calc.clamp(options.total * i / 32, options.low, options.high))
      } else { range(_label-range-steps + 1).map(range-step) }
      positions += slides.dedup().filter(at => calc.abs(at - options.preferred) > accuracy)
    }
    let candidate-path = paths.at(path-index)
    let candidate-side = sides.at(path-index)
    // Native stages exchange geometry as bytes. Typst retains only candidate
    // enumeration and style decisions until the selected records return.
    let frames = if fixed-position != none {
      ((point: frame.point.map(float), tangent: frame.tangent.map(float)),)
    } else {
      curve-api.frames(candidate-path,
        positions.map(at => options.total / 2 + (at - options.total / 2)),
        accuracy: accuracy, format: "cbor")
    }
    let arrows = if attached == none { none } else {
      let geometry = _edge-geometry(attached)
      let relative-shift = geometry.shift - shift
      curve-api.layers(candidate-path,
        positions.map(at => at - options.total / 2 + relative-shift),
        offset: 0, length: geometry.length, ratio: geometry.ratio,
        resolve-length: geometry.resolve-length,
        accuracy: geometry.accuracy, optimize: geometry.optimize,
        format: "cbor", unit: if type(arrow-unit) in (int, float) { arrow-unit } else { 1 },
      )
    }
    let resolved = _plugin.label_candidates(cbor.encode((
      frames: frames,
      positions: positions.map(float), transform: ctx.transform.map(row => row.map(float)),
      origin: origin.map(float), corners: corners.map(corner => corner.map(float)),
      total: float(options.total), preferred: float(options.preferred),
      accuracy: float(accuracy), side: float(candidate-side), preferred-side: float(side),
      path-index: path-index,
      path-shift: float(if attached == none { 0 } else { _style-value(attached, "shift") - shift }),
      gap: float(gap), avoid-arrow-edges: avoid-arrow-edges, clear-box: clear-box, fixed: fixed-position != none,
      endpoint-direction: if endpoint-direction == none { none } else { _point(endpoint-direction) },
      attachment: if attachment {
        (carrier: carrier-segments, paths: if arrows == none {
          positions.map(_ => ())
        } else { arrows.layers })
      } else { none },
    )))
    batches.push((candidates: resolved, positions: positions,
      side: candidate-side, path-index: path-index))
    candidate-count += positions.len()
    if arrows != none { packets.push(arrows) }
    if extra-tiers.len() > 0 or along-tiers.len() > 0 {
      let tier-slides = if label-range == none {
        (5, 11, 16, 21, 27).map(i => calc.clamp(options.total * i / 32, options.low, options.high))
      } else { _label-range-tier-steps.map(range-step) }
      let tier-positions = (options.preferred,) + tier-slides
        .dedup().filter(at => calc.abs(at - options.preferred) > accuracy)
      let tier-frames = curve-api.frames(candidate-path,
        tier-positions.map(at => options.total / 2 + (at - options.total / 2)),
        accuracy: accuracy, format: "cbor")
      let tier-arrows = if attached == none { none } else {
        let geometry = _edge-geometry(attached)
        let relative-shift = geometry.shift - shift
        curve-api.layers(candidate-path,
          tier-positions.map(at => at - options.total / 2 + relative-shift),
          offset: 0, length: geometry.length, ratio: geometry.ratio,
          resolve-length: geometry.resolve-length,
          accuracy: geometry.accuracy, optimize: geometry.optimize,
          format: "cbor", unit: if type(arrow-unit) in (int, float) { arrow-unit } else { 1 },
        )
      }
      // One batch per tier list at the shared tier frames, its boxes moved
      // `along` the carrier.
      let tier-batch(tiers, along) = {
        let resolved = _plugin.label_candidates(cbor.encode((
          frames: tier-frames,
          positions: tier-positions.map(float), transform: ctx.transform.map(row => row.map(float)),
          origin: origin.map(float), corners: corners.map(corner => corner.map(float)),
          total: float(options.total), preferred: float(options.preferred),
          accuracy: float(accuracy), side: float(candidate-side), preferred-side: float(side),
          path-index: path-index,
          path-shift: float(if attached == none { 0 } else { _style-value(attached, "shift") - shift }),
          gap: float(gap), tiers: tiers.map(tier => (
            extra: float(tier.extra),
            bias: float(tier.at("bias", default: 0.0)),
          )),
          along: float(along),
          avoid-arrow-edges: avoid-arrow-edges, clear-box: clear-box, fixed: false,
          endpoint-direction: if endpoint-direction == none { none } else { _point(endpoint-direction) },
          attachment: if attachment {
            (carrier: carrier-segments, paths: if tier-arrows == none {
              tier-positions.map(_ => ())
            } else { tier-arrows.layers })
          } else { none },
        )))
        (candidates: resolved, positions: tiers.map(_ => tier-positions).flatten(),
          side: candidate-side, path-index: path-index)
      }
      if extra-tiers.len() > 0 {
        let batch = tier-batch(extra-tiers, 0)
        extra-batches.push(batch)
        candidate-count += batch.positions.len()
        if tier-arrows != none {
          for _ in extra-tiers { extra-packets.push(tier-arrows) }
        }
      }
      if along-tiers.len() > 0 {
        let batch = tier-batch(along-tiers, along.direction)
        along-batches.push(batch)
        candidate-count += batch.positions.len()
        if tier-arrows != none {
          for _ in along-tiers { along-packets.push(tier-arrows) }
        }
      }
    }
  }
  batches += extra-batches + along-batches
  packets += extra-packets + along-packets
  let candidates = (
    batches: batches, count: candidate-count,
    footprints: if placement and attached != none {
      _annotation-candidate-bounds(ctx, packets, attached)
    } else { none },
    // `[left, right, left tiers, right tiers, left along, right along]`:
    // alternate sides for the base and then for each tier, in native SVG's
    // candidate order.
    interleave: attached == none and sides.len() == 2 and calc.rem(batches.len(), 2) == 0,
  )
  if placement {
    (
      label: label, style: label-style, candidates: candidates,
      edge: data.at("eid", default: none), paths: paths, path-style: attached,
      label-padding: _style-value(style, "label-padding"),
    )
  } else {
    let first = cbor(_plugin.label_first(cbor.encode(candidates)))
    cetz.draw.content(first.position, label, padding: 0, ..label-style)
  }
}

// Base pair padding is shared between the two boxes. Extra label padding
// enlarges only label boxes; the collision overlay uses the same clearances.
// Beside half-edge labels, other labels take the compact `half-edges` extra
// padding: the larger `extra` would keep them far from every small
// half-edge label sharing their edge, off their own curve.
#let _label-collision-padding = (labels: 0.35, obstacles: 0.08, extra: 0.6, half-edges: 0.15)

// Extra clearances `(extra, bias)` a crowded carrier-following edge label may
// step out to, as native SVG's `linnest::overlays::DEFAULT_GAP_TIERS`.
#let _carrier-label-gap-tiers = ((extra: 0.30, bias: 0.10), (extra: 0.62, bias: 0.35))

// Use the painted paths, including waves, coils and crossing gaps. Collision
// scoring must not turn their empty surrounding space into an edge obstacle.
// Native dash styles use the continuous stroke envelope, as for a solid edge.
// Overlay callbacks may contribute `none` for an empty group (no cuts, say).
#let _edge-collision-lines(ctx, elements) = {
  let painted = cetz.process.many(
    ctx,
    elements.flatten().filter(element => element != none),
    compute-bounds: false,
  )
  let spans = ()
  let curves = ()
  for drawable in painted.drawables {
    if drawable.type != "path" or cetz.drawable.TAG.hidden in drawable.tags { continue }
    let stroke = cetz.util.resolve-stroke(drawable.at("stroke", default: none))
    if drawable.at("stroke", default: none) == none { continue }
    let radius = cetz.util.resolve-number(ctx, stroke.thickness) / 2
    for (origin, closed, commands) in drawable.segments {
      let start = origin
      for command in commands {
        if command.first() == "l" {
          for end in command.slice(1) {
            spans.push((curve: none, lines: ((_point(start), _point(end)),), radius: radius))
            start = end
          }
        } else if command.first() == "c" {
          spans.push((curve: curves.len(), radius: radius))
          curves.push((start: _point(start), control-start: _point(command.at(1)),
            control-end: _point(command.at(2)), end: _point(command.at(3))))
          start = command.last()
        }
      }
      if closed and start != origin {
        spans.push((curve: none, lines: ((_point(start), _point(origin)),), radius: radius))
      }
    }
  }
  // Painted geometry is already transformed. Batch all cubics from this layer
  // while retaining straight endpoints, subpath closures and original ordering.
  let flattened = if curves.len() == 0 { () } else {
    cbor(_plugin.label_path_lines(cbor.encode((
      segments: curves, transform: cetz.matrix.ident(4).map(row => row.map(float)),
      accuracy: 0.005,
    ))))
  }
  let lines = ()
  for span in spans {
    let pieces = if span.curve == none { span.lines } else { flattened.at(span.curve) }
    lines += pieces.map(((a, b)) => (start: a, end: b, radius: span.radius))
  }
  lines
}

// Optimize arc length and automatic side choices with fixed normal clearance.
// Joint proposals let annotations pass one another without requiring a single
// temporarily worse move; a short joint descent settles remaining collisions.
#let _relax-label-placements(placements, obstacles, label-padding: _label-collision-padding.extra, fixed-arrows: (), edge-lines: ()) = {
  assert(label-padding >= 0, message: "label-collision-padding must be non-negative")
  if placements.len() == 0 { return () }
  let fixed = placements.all(label => (
    if type(label.candidates) == dictionary { label.candidates.count }
    else { label.candidates.len() }
  ) == 1)
  let coordinated = placements.any(label => (
    type(label.candidates) == dictionary or label.candidates.any(candidate => (
      candidate.keys().contains("arrow-bounds")
    ))
  ))
  // Normal clearance handles ordinary carriers. Only actual text intersections,
  // vertices and self-loop bends contribute static annotation penalties.
  let obstacles = if coordinated { obstacles.filter(obstacle => (
    obstacle.at("edge", default: none) == none or obstacle.at("self-loop", default: false)
  )) } else { obstacles }
  // A placement's own `label-padding`, such as a small half-edge label's,
  // replaces the shared extra padding of its boxes. A half-edge label's
  // `leader` joins the collision geometry from its fixed anchor, else from each
  // candidate's own anchor on its half.
  let geometry = cbor.encode((
    placements: placements.map(label => {
      let padding = label.at("label-padding", default: none)
      let leader = label.at("leader", default: none)
      (
        edge: label.at("edge", default: none),
        candidates: label.candidates,
      ) + if padding == none { (:) } else { (label-padding: float(padding)) } + if leader == none {
        (:)
      } else { (leader: (anchor: leader.anchor)) }
    }),
    obstacles: obstacles, label-padding: label-padding,
    fixed-arrows: fixed-arrows, coordinated: coordinated, edge-lines: edge-lines,
    fixed: fixed,
    obstacle-padding: _label-collision-padding.obstacles,
  ))
  let math = (
    temperatures: if fixed { () } else { range(84).map(sweep => 0.15 * calc.pow(0.9, sweep)) },
    exponentials: (), pair-padding: _label-collision-padding.labels,
  )
  let result = cbor(_plugin.label_search(geometry, cbor.encode(math)))
  // Native exp is only a prediction. Its value only affects comparisons with
  // RNG thresholds, so Typst can certify all decisions through their interval.
  // A mismatch replays with exact host values, extending the verified prefix.
  while result.missing.len() > 0 {
    let verified = true
    for check in result.missing {
      let probability = calc.exp(check.argument)
      math.exponentials.push((check.argument, probability))
      // Negate the original comparison to certify every rejection.
      verified = (verified
        and (check.lower == none or check.lower < probability)
        and (check.upper == none or not (check.upper < probability)))
    }
    if verified { break }
    result = cbor(_plugin.label_search(geometry, cbor.encode(math)))
  }
  result.selected
}

#let _paired-layer-label-element(
  ctx,
  halves,
  source-style,
  sink-style,
  label-pos,
  data,
  href: none,
  placement: false,
) = {
  let source-label = _layer-label(source-style, data)
  let sink-label = _layer-label(sink-style, data)
  let style = if source-label != none { source-style } else { sink-style }
  if style == none {
    return none
  }
  if source-label != none and sink-label != none {
    let source-path = _style-value(source-style, "label-path")
    let sink-path = _style-value(sink-style, "label-path")
    if source-path != none and sink-path != none and not _has-mark(source-path) and _has-mark(sink-path) {
      style.label-path = source-path + (mark: sink-path.mark)
    }
  }
  let segments = if source-label != none and sink-label != none {
    if halves.whole == none { halves.source + halves.sink } else {
      halves.whole
    }
  } else if source-label != none {
    halves.source
  } else {
    halves.sink
  }
  if segments.len() == 0 {
    none
  } else {
    _layer-label-element(ctx, _segments-path(segments), style, label-pos, data, href: href, placement: placement)
  }
}

#let _segment-elements(
  segment,
  style,
  phase,
  anchor-start,
  anchor-end,
  label-pos,
) = {
  _path-elements(
    curve-api.from-cubic(segment),
    style,
    phase,
    anchor-start,
    anchor-end,
    label-pos,
  )
}

#let _pattern-edge-halves(halves, source-style, sink-style) = {
  let elements = ()
  let whole = halves.at("whole", default: none)
  if whole != none and _same-draw-path-style(source-style, sink-style) {
    return _derived-segments-elements(
      whole,
      source-style,
      auto,
      true,
      true,
    ).elements
  }
  let pattern-whole = halves.at("pattern-whole", default: whole)
  if (
    pattern-whole != none and _same-pattern-geometry(source-style, sink-style)
  ) {
    let path = _segments-path(pattern-whole)
    let total = curve-api.length(path, accuracy: _style-value(
      source-style,
      "accuracy",
    ))
    elements = _path-window-elements(path, source-style, _half-paint-windows(
      halves,
      source-style,
      sink-style,
      total,
    ))
    // Marks retain their original carrier and placement, above both painted halves.
    for (segments, style) in (
      (halves.source, source-style),
      (halves.sink, sink-style),
    ) {
      elements += _mark-carrier-elements(_segments-path(segments), style)
    }
  } else {
    let source-elements = _derived-segments-elements(
      halves.source,
      source-style,
      auto,
      true,
      true,
      complete: false,
    ).elements
    let sink-elements = _derived-segments-elements(
      halves.sink,
      sink-style,
      auto,
      true,
      true,
      complete: false,
    ).elements
    if _has-mark(source-style) and not _has-mark(sink-style) {
      for element in sink-elements {
        elements.push(element)
      }
      for element in source-elements {
        elements.push(element)
      }
    } else {
      for element in source-elements {
        elements.push(element)
      }
      for element in sink-elements {
        elements.push(element)
      }
    }
  }
  elements
}

#let _pattern-line(start, end, style, label-pos) = {
  _segment-elements(
    curve-api.line-segment(_point(start), _point(end)),
    style,
    auto,
    true,
    true,
    label-pos,
  ).elements
}

#let _bent-line-segment(start, end, bend) = {
  let start = _point(start)
  let end = _point(end)
  if bend == none or bend == 0 {
    return curve-api.line-segment(start, end)
  }

  let dx = _point-x(end) - _point-x(start)
  let dy = _point-y(end) - _point-y(start)
  let length = calc.sqrt(dx * dx + dy * dy)
  if length == 0 {
    return curve-api.line-segment(start, end)
  }

  let amount = calc.sin(bend) * length * 0.5
  let control = (
    (_point-x(start) + _point-x(end)) / 2 - dy / length * amount,
    (_point-y(start) + _point-y(end)) / 2 + dx / length * amount,
  )
  curve-api.segments(curve-api.quad(start, control, end)).first()
}

#let _dangling-path(
  start, end, bend, style, dangling-at-start: false,
  route-points: (), node-point: none, node-outset: 0, omega: 1.0, carrier: none,
  apply-split: true,
) = {
  let split-outset = if apply-split {
    calc.max(0, _style-value(style, "split-gap")) / 2
  } else { 0 }
  if (carrier != none or route-points.len() > 0) and _style-value(style, "route-points") != "ignore" {
    let start = if not dangling-at-start and node-point != none { _point(node-point) } else { _point(start) }
    let end = if dangling-at-start and node-point != none { _point(node-point) } else { _point(end) }
    let route = if dangling-at-start { route-points.rev() } else { route-points }
    // Explicit box anchors override only the carrier endpoint; interior knots
    // still follow the accepted route. Automatic anchors resolve to node centers.
    let points = if carrier == none { (start, ..route.map(_point), end) } else {
      (start, ..carrier.slice(1, carrier.len() - 1), end)
    }
    let path = _routed-split-through(points, omega: omega).curve
    let segments = curve-api.segments(path)
    if segments.len() > 0 and _style-value(style, "dangling-tangent") != auto {
      let index = if dangling-at-start { 0 } else { segments.len() - 1 }
      let segment = segments.at(index)
      // Keep the interior Hobby tangent while imposing the existing external
      // endpoint tangent on its adjacent span only.
      let endpoint = curve-api.segments(_dangling-path(
        segment.start, segment.end, none, style, dangling-at-start: dangling-at-start,
        apply-split: false,
      )).first()
      if dangling-at-start { segment.control-start = endpoint.control-start }
      else { segment.control-end = endpoint.control-end }
      segments.at(index) = segment
      path = curve-api.path(..segments.map(curve-api.from-cubic))
    }
    return _trim-routed-path(path,
      start-outset: if dangling-at-start { split-outset } else { node-outset },
      end-outset: if dangling-at-start { node-outset } else { split-outset },
    )
  }

  let segment = _bent-line-segment(start, end, bend)
  let tangent = _style-value(style, "dangling-tangent")
  if tangent == auto {
    let path = curve-api.from-cubic(segment)
    return if split-outset > 0 {
      _trim-routed-path(path,
        start-outset: if dangling-at-start { split-outset } else { 0 },
        end-outset: if dangling-at-start { 0 } else { split-outset },
      )
    } else { path }
  }
  if tangent != "horizontal" and tangent != "vertical" {
    panic(
      "draw: dangling-tangent must be auto, \"horizontal\", or \"vertical\"",
    )
  }

  let distance = _point-distance(start, end)
  if distance == 0 {
    return curve-api.from-cubic(segment)
  }
  let control-distance = _style-value(style, "anchor-control-distance")
  if control-distance == auto or control-distance <= 0 {
    control-distance = distance / 3
  } else {
    control-distance = calc.min(control-distance, 0.9 * distance)
  }
  let delta = if tangent == "horizontal" {
    _point-x(end) - _point-x(start)
  } else {
    _point-y(end) - _point-y(start)
  }
  let direction = if delta < 0 { -1 } else { 1 }
  if tangent == "horizontal" and dangling-at-start {
    segment.control-start = (
      _point-x(start) + direction * control-distance,
      _point-y(start),
    )
  } else if tangent == "horizontal" {
    segment.control-end = (
      _point-x(end) - direction * control-distance,
      _point-y(end),
    )
  } else if dangling-at-start {
    segment.control-start = (
      _point-x(start),
      _point-y(start) + direction * control-distance,
    )
  } else {
    segment.control-end = (
      _point-x(end),
      _point-y(end) - direction * control-distance,
    )
  }
  let path = curve-api.from-cubic(segment)
  if split-outset > 0 {
    _trim-routed-path(path,
      start-outset: if dangling-at-start { split-outset } else { 0 },
      end-outset: if dangling-at-start { 0 } else { split-outset },
    )
  } else {
    path
  }
}

#let _pattern-dangling(path, style, label-pos) = {
  _path-elements(path, style, auto, true, true, label-pos).elements
}

#let _crossing-target(crossing-paths, under, eid) = {
  let targets = if type(under) == int {
    crossing-paths.ids
  } else if type(under) == label {
    crossing-paths.names
  } else {
    panic(
      "draw: crossing-under on edge "
        + str(eid)
        + " must be an integer edge id or Typst edge name",
    )
  }
  let key = str(under)
  if not targets.keys().contains(key) {
    let shown = if type(under) == label { "<" + key + ">" } else { key }
    panic(
      "draw: crossing-under on edge "
        + str(eid)
        + " refers to unknown or invisible edge "
        + shown,
    )
  }
  let target = targets.at(key)
  if target.eid == eid {
    panic(
      "draw: crossing-under on edge " + str(eid) + " cannot refer to itself",
    )
  }
  target
}

#let _crossing-arclengths(path, style, crossing-paths, eid) = {
  let under = _style-value(style, "crossing-under")
  if under == none {
    return ()
  }
  let target = _crossing-target(crossing-paths, under, eid)
  let accuracy = _style-value(style, "accuracy")
  curve-api
    .intersections(path, target.path, accuracy: accuracy)
    .map(hit => hit.at("distance-a"))
}

#let _cut-path-elements(
  path,
  style,
  cuts,
  mark-style: none,
  paint-windows: none,
) = {
  let accuracy = _style-value(style, "accuracy")
  let total = curve-api.length(path, accuracy: accuracy)
  let gap = calc.max(0, _style-value(style, "crossing-gap"))
  let windows = if paint-windows == none {
    ((start: 0, end: total, style: style),)
  } else { paint-windows }
  let visible = ()
  let cursor = 0
  if gap > 0 {
    for center in cuts.sorted() {
      let cut-start = _clamp(center - gap / 2, cursor, total)
      if cut-start > cursor { visible.push((start: cursor, end: cut-start)) }
      cursor = _clamp(center + gap / 2, cursor, total)
    }
  }
  if cursor < total { visible.push((start: cursor, end: total)) }
  let clipped = ()
  for window in windows {
    for interval in visible {
      let start = calc.max(window.start, interval.start)
      let end = calc.min(window.end, interval.end)
      if end > start { clipped.push(window + (start: start, end: end)) }
    }
  }
  let elements = _path-window-elements(path, style, clipped)
  if mark-style != none { elements += _mark-carrier-elements(path, mark-style) }
  elements
}

#let _node-outset(style, node-outset) = {
  if node-outset == auto {
    _radius-outset(style.at("radius", default: 0))
  } else {
    node-outset
  }
}

#let _fit-node-radius(ctx, label, minimum, padding) = {
  if label == none {
    minimum
  } else {
    let size = measure(text(
      top-edge: "cap-height",
      bottom-edge: "bounds",
      label,
    ))
    let width = calc.abs(size.width / ctx.length) + 2 * padding
    let height = calc.abs(size.height / ctx.length) + 2 * padding
    calc.max(minimum, calc.sqrt(width * width + height * height) / 2)
  }
}

#let _node-radius(ctx, label, style, minimum, padding) = {
  let radius = style.at("radius", default: auto)
  if radius == auto {
    _fit-node-radius(ctx, label, minimum, padding)
  } else {
    radius
  }
}

#let _debug-level(debug) = {
  if type(debug) == bool {
    if debug { 1 } else { 0 }
  } else {
    debug
  }
}

#let _subgraph-record(graph, entry, default-style) = {
  let selected = entry
  let style = default-style
  if (
    type(entry) == dictionary
      and entry.at("linnest-kind", default: none) != "linnest-subgraph"
  ) {
    selected = entry.at("subgraph", default: entry.at("graph", default: none))
    if selected == none {
      panic("draw: subgraph dictionary entries need a `subgraph` field")
    }
    style = entry.at(
      "edge-style",
      default: entry.at(
        "style",
        default: entry.at("subgraph-edge-style", default: default-style),
      ),
    )
  }
  (
    hedges: subgraph-api.hedges(subgraph-api._impl.validate(graph, selected)),
    edge-style: style,
  )
}

#let _subgraph-records(graph, subgraph, default-style) = {
  if subgraph == none {
    ()
  } else if type(subgraph) == array {
    subgraph
      .filter(entry => entry != none)
      .map(entry => _subgraph-record(graph, entry, default-style))
  } else {
    (_subgraph-record(graph, subgraph, default-style),)
  }
}

#let _subgraph-edge-styles(records, half-edge, edge-data) = {
  if half-edge == none {
    ()
  } else {
    let styles = ()
    for record in records {
      if record.hedges.contains(half-edge.hedge) {
        styles.push(_style(record.edge-style, edge-data))
      }
    }
    styles
  }
}

#let _last-style(styles) = {
  if styles.len() == 0 { none } else { styles.last() }
}

#let _node-pos(node) = {
  if node.pos == none {
    panic(
      "draw: graph node has no position; call layout(...) or pass pos: to graph.node/build",
    )
  }
  node.pos
}

#let _midpoint(a, b) = (
  (_point-x(a) + _point-x(b)) / 2,
  (_point-y(a) + _point-y(b)) / 2,
)

#let _edge-pos(edge, nodes) = {
  if edge.pos != none {
    edge.pos
  } else if edge.source != none and edge.sink != none {
    _midpoint(_node-pos(nodes.at(edge.source.node)), _node-pos(nodes.at(
      edge.sink.node,
    )))
  } else {
    panic(
      "draw: dangling graph edge has no position; call layout(...) or pass pos: to graph.edge/build",
    )
  }
}

// The displayed ID of `half-edge` on `side` of an edge with `inspection`
// identities: explicit `diagram-hedge` endpoint data, then the inspection
// `{side}-hedge`, then the original half-edge of an opened cut, then the drawn
// half-edge. Physics labels resolve the same precedence, so a label's text and
// its identity link agree.
#let _half-edge-display-id(half-edge, side, inspection) = {
  let data = half-edge.at("data", default: none)
  if type(data) == dictionary and data.at("diagram-hedge", default: none) != none {
    return data.at("diagram-hedge")
  }
  if type(inspection) == dictionary {
    let id = inspection.at(side + "-hedge", default: none)
    if id != none { return id }
  }
  // `graph.join` and `graph.join-edges` store `origin: none` on new halves.
  let origin = half-edge.at("origin", default: none)
  if origin != none { origin } else { half-edge.hedge }
}

// The fields that name an edge, its vertices and its half-edges. Only the drawn
// topology and the inspection data of the whole edge set them, never the details
// of one half, as in native SVG's `HALF_EDGE_TOPOLOGY`.
#let _half-edge-topology = (
  "edge", "source", "sink", "orientation", "source-hedge", "sink-hedge",
  "half-edge", "node", "flow", "pair",
)

// The inspection `details` of an edge, extended for one half with the fields of
// its `own` details, which win except for `_half-edge-topology`. The
// `properties` of both are listed together, the edge's first and without the
// rows whose label the half lists itself, as native SVG merges them.
#let _half-edge-details(details, own) = {
  if type(own) != dictionary { return details }
  for key in _half-edge-topology {
    if key in own { let _ = own.remove(key) }
  }
  let merged = details + own
  let shared = details.at("properties", default: none)
  if type(shared) == array and type(own.at("properties", default: none)) == array {
    let listed = own.properties.map(row => row.first())
    merged.properties = shared.filter(row => row.first() not in listed) + own.properties
  }
  merged
}

// Explicit endpoint data labels win, then the configured callback; IDs are
// the fallback when the callback is absent or returns `none`.
#let _half-edge-label(half-edge, label, show-ids) = {
  let data = half-edge.at("data", default: (:))
  if type(data) == dictionary and data.keys().contains("label") {
    return _as-content(data.label)
  }
  let generated = if label == none { none } else {
    _as-content(_call(label, half-edge))
  }
  if generated != none {
    generated
  } else if show-ids {
    let inspection = half-edge.edge.at("inspection", default: none)
    [$h_(#_half-edge-display-id(half-edge, half-edge.side, inspection))$]
  } else {
    none
  }
}

// Extra clearances `(extra, bias)` a crowded movable half-edge label may step
// out to after sliding along its half and, with an automatic side, crossing it:
// about a half, one and one and a half label heights (3, 6 and 9.5pt at the
// 13.5pt unit), so a step clears a colliding neighbour or curve while the
// leader ties the label back. A costlier step of nearly three heights
// (15.5pt) lets a label of a crowded vertex leave the pocket between short
// halves for open space, and two last steps (21.6 and 28.4pt) let a label
// whose scripts stack step past a neighbour as tall, or past a momentum label,
// while the search keeps its leader off other labels. Native SVG uses the same
// tiers.
#let _half-edge-label-gap-tiers = (
  (extra: 0.22, bias: 0.10),
  (extra: 0.45, bias: 0.25),
  (extra: 0.70, bias: 0.50),
  (extra: 1.15, bias: 0.80),
  (extra: 1.60, bias: 1.00),
  (extra: 2.10, bias: 1.30),
)
// Clearances `(extra, bias)` at which a half-edge label with gap tiers may
// also trail away from its vertex, its box beginning at its point on the half
// instead of straddling it: beside the carrier and one or three label heights
// out. A wide label on a short half otherwise reaches over its vertex, where
// the leader of a neighbour must cross it. Native SVG uses the same tiers.
#let _half-edge-label-along-tiers = (
  (extra: 0.0, bias: 0.20),
  (extra: 0.45, bias: 0.35),
  (extra: 1.15, bias: 0.90),
)

// A half-edge label prefers `_half-edge-label-position` of its half from its
// vertex and slides within `_half-edge-label-range`: arc fractions of a source
// half, which starts at its vertex. A sink half ends at its vertex and mirrors
// both, which also holds for a self-loop's halves. The range keeps leader dots
// off the vertex and spans most of the half, so the labels around a crowded
// vertex can stagger along their halves.
#let _half-edge-label-position = 0.25
#let _half-edge-label-range = (0.14, 0.85)
// Collision padding of the small half-edge label boxes, in place of
// `_label-collision-padding.extra`, so they can stay beside their vertex.
#let _half-edge-label-padding = 0.08
// The text size of half-edge labels, relative to the surrounding text: 5.4pt
// at 9pt, as the physics `half-edge-label-size` and native SVG's
// `mathsize="60%"`. A label setting its own absolute size keeps it.
#let _half-edge-label-size = 0.60em
// A half-edge label's leader, as Linnest's native SVG paints it: a hairline
// from the label's anchor on its half toward the box center, stopping `pad`
// graph units outside the box, unless less than `1 - max-exit` of that way
// remains, and a dot of physical `radius` at the anchor with a paper halo:
// like the hairline and halo widths, the dot keeps its size at any drawing
// unit. The default color is the subordinate half-edge ink.
#let _half-edge-leader = (
  color: rgb("#6d597a"),
  pad: 0.08,
  max-exit: 0.96,
  thickness: 0.55pt,
  opacity: 65%,
  radius: 1.15pt,
  halo: 0.45pt,
  paper: rgb("#ffffff"),
)

// A half-edge label side as `1` (left of source -> sink travel) or `-1`.
#let _half-edge-label-side(side, key) = if side == "left" { 1 } else if side == "right" {
  -1
} else if type(side) in (int, float) {
  if side < 0 { -1 } else { 1 }
} else {
  panic("half-edge-label-style " + key + " must be \"left\", \"right\", or a signed number")
}

// Split placement keys from the style forwarded to `cetz.draw.content`. An
// automatic anchor clears the measured box by `offset`; an explicit anchor is
// placed `offset` along the normal. `position` and the sliding `range` are arc
// fractions of the half in its own direction, so a sink half's vertex is at 1.
// `leader` is the leader's color, or `none` without a leader.
#let _half-edge-label-placement(style, source) = {
  let style = if type(style) == dictionary { style } else { (:) }
  let position = style.at("position", default: auto)
  let side = style.at("side", default: auto)
  let preferred-side = style.at("preferred-side", default: auto)
  let offset = style.at("offset", default: auto)
  let gap-tiers = style.at("gap-tiers", default: auto)
  let leader = style.at("leader", default: auto)
  let leader-color = style.at("leader-color", default: auto)
  for key in ("position", "side", "preferred-side", "offset", "gap-tiers", "leader", "leader-color") {
    if style.keys().contains(key) {
      let _ = style.remove(key)
    }
  }
  assert(leader in (auto, true, false), message: "half-edge-label-style leader must be auto, true, or false")
  if type(side) == str { side = side.trim("\"") }
  if type(preferred-side) == str { preferred-side = preferred-side.trim("\"") }
  // An explicit side is fixed; an automatic side starts from `preferred-side`,
  // else the left of source halves and the right of sink halves.
  let free-side = side in (auto, "auto")
  side = if not free-side {
    _half-edge-label-side(side, "side")
  } else if preferred-side not in (auto, "auto") {
    _half-edge-label-side(preferred-side, "preferred-side")
  } else if source { 1 } else { -1 }
  gap-tiers = if gap-tiers == auto { _half-edge-label-gap-tiers } else if gap-tiers == none { () } else {
    gap-tiers
  }
  let (low, high) = _half-edge-label-range
  let range = if source { (low, high) } else { (1 - high, 1 - low) }
  position = if position == auto {
    if source { _half-edge-label-position } else { 1 - _half-edge-label-position }
  } else {
    assert(
      type(position) in (int, float) and position >= 0 and position <= 1,
      message: "half-edge-label-style position must be auto or a number in [0, 1]",
    )
    position
  }
  // Less the leader pad, the default offset leaves even a straight half's
  // leader 2.43pt long at the 13.5pt drawing unit, well past its dot and
  // halo (1.375pt).
  offset = if offset == auto { 0.26 } else { offset }
  (
    position: position,
    // An explicit position outside the window widens it.
    range: (calc.min(range.at(0), position), calc.max(range.at(1), position)),
    side: side,
    free-side: free-side,
    offset: offset,
    gap-tiers: gap-tiers,
    // Away from the vertex: forward along a source half, back along a sink's.
    along: if gap-tiers.len() == 0 { none } else {
      (direction: if source { 1 } else { -1 }, tiers: _half-edge-label-along-tiers)
    },
    leader: if leader == false { none } else if leader-color == auto {
      _half-edge-leader.color
    } else { leader-color },
    style: (padding: 0) + style,
  )
}

// The frame at arc fraction `t` of the half's segments, as the automatic
// placement measures `position`, or `none` without segments.
#let _half-edge-frame(segments, t, accuracy) = {
  if segments == none or segments.len() == 0 {
    return none
  }
  let path = _segments-path(segments)
  let total = curve-api.length(path, accuracy: accuracy)
  curve-api.frames(path, (t * total,), accuracy: accuracy).first()
}

// The point `offset` along the normal at arc fraction `t` of the half's
// segments, else `fallback`.
#let _half-edge-label-pos(segments, t, side, fallback, offset, accuracy) = {
  let frame = _half-edge-frame(segments, t, accuracy)
  if frame == none {
    return fallback
  }
  let point = frame.point
  let tangent = frame.tangent
  let length = _point-length(tangent)
  let normal = if length <= 1e-9 {
    (0, offset * side)
  } else {
    _point-scale((-_point-y(tangent), _point-x(tangent)), offset * side / length)
  }
  _point-add(point, normal)
}

// A half-edge label joins the collision search like an edge label, with the
// smaller `_half-edge-label-padding`. With an automatic anchor its measured box
// clears this half's carrier by the offset at the requested position and may
// slide within `placement.range`, most of the half from near its vertex. An
// automatic side prefers `placement.side` but may cross when that side is
// crowded; an explicit side never crosses. A movable label may also step out
// by its gap tiers. An explicit anchor, or a half without curve segments, stays
// at its point; `fallback` is then its label point and `fallback-anchor` its
// point on the untrimmed chord. `href` links the label text to the half-edge's
// inspection identity. Unless `placement.leader` is `none`, the placement
// carries its `leader`: its `color` and, for a label pinned off its half, its
// fixed `anchor` in canvas coordinates. A sliding label's leader starts at the
// chosen candidate's own `anchor`, its point on the half. The search keeps
// other labels off every leader and leaders off one another.
// Every half-edge placement is marked `half-edge: true`.
#let _half-edge-label-element(
  ctx, label, segments, placement, fallback, edge-data, href: none, fallback-anchor: none,
) = {
  // `_label-side` reads the preferred automatic side from the offset sign.
  let style = (
    label: label,
    label-style: placement.style,
    label-gap-tiers: placement.gap-tiers,
    label-along: placement.along,
    label-range: placement.range,
    label-padding: _half-edge-label-padding,
  ) + if placement.free-side {
    (label-side: auto, offset: placement.side)
  } else { (label-side: placement.side) }
  let clear-box = placement.style.at("anchor", default: auto) in (auto, "auto")
  let accuracy = _style-value(style, "accuracy")
  let sliding = clear-box and segments != none and segments.len() > 0
  let leader = (color: placement.leader, anchor: none)
  let element = if sliding {
    let path = _segments-path(segments)
    let total = curve-api.length(path, accuracy: accuracy)
    _layer-label-element(
      ctx, path,
      style + (label-gap: placement.offset, label-shift: (placement.position - 0.5) * total),
      none, edge-data, href: href, placement: true,
    )
  } else {
    let frame = _half-edge-frame(segments, placement.position, accuracy)
    let anchor = if frame == none { fallback-anchor } else { frame.point }
    if placement.leader != none and anchor != none {
      let (x, y, _) = cetz.matrix.mul4x4-vec3(ctx.transform, (_point-x(anchor), _point-y(anchor), 0))
      leader.anchor = (float(x), float(y))
    }
    _layer-label-element(
      ctx, none, style, none, edge-data, href: href, placement: true,
      fixed-position: _half-edge-label-pos(
        segments, placement.position, placement.side, fallback, placement.offset, accuracy,
      ),
    )
  }
  if element == none { return none }
  element += (half-edge: true)
  if placement.leader == none or (not sliding and leader.anchor == none) {
    return element
  }
  element + (leader: leader)
}

// The leader of a half-edge label placed at `candidate` (see
// `_half-edge-label-element`), as Linnest's native SVG paints it and the label
// search scores it, in the canvas coordinates of the candidate's `bounds`: a
// dot at the anchor on the half and, unless the anchor lies within
// `_half-edge-leader.max-exit` of the padded label box, a hairline toward the
// box center ending on that box. `pad` and `max-exit` match Linnest's
// `LEADER_BOX_PAD` and `LEADER_MAX_EXIT`.
#let _half-edge-leader-elements(ctx, leader, candidate) = {
  let (ax, ay) = if leader.anchor != none { leader.anchor } else { candidate.anchor }
  let box = candidate.bounds
  let (cx, cy) = ((box.left + box.right) / 2, (box.bottom + box.top) / 2)
  let (dx, dy) = (ax - cx, ay - cy)
  let style = _half-edge-leader
  // A zero component never reaches its sides.
  let exit(half, delta) = if delta == 0 { float.inf } else { (half + style.pad) / calc.abs(delta) }
  let t = calc.min(exit((box.right - box.left) / 2, dx), exit((box.top - box.bottom) / 2, dy))
  // Only a plain color fades: a gradient or tiling paints the hairline as is.
  let hairline = if type(leader.color) == color {
    leader.color.transparentize(100% - style.opacity)
  } else { leader.color }
  cetz.draw.scope({
    cetz.draw.set-transform(none)
    if t < style.max-exit {
      cetz.draw.line(
        (ax, ay),
        (cx + t * dx, cy + t * dy),
        stroke: (
          paint: hairline,
          thickness: style.thickness,
          cap: "round",
        ),
      )
    }
    cetz.draw.circle(
      (ax, ay),
      radius: cetz.util.resolve-number(ctx, style.radius),
      fill: leader.color,
      stroke: (paint: style.paper, thickness: style.halo),
    )
  })
}

#let _drawing-edge-record(e, nodes, node-boxes, scope) = {
  let edge = e + (pos: _edge-pos(e, nodes))
  let source-half-edge = edge.source
  let sink-half-edge = edge.sink
  let source-statement = if source-half-edge == none { none } else {
    source-half-edge.statement
  }
  let sink-statement = if sink-half-edge == none { none } else {
    sink-half-edge.statement
  }
  let source-node = if source-half-edge == none { none } else {
    node-boxes.at(source-half-edge.node).node
  }
  let sink-node = if sink-half-edge == none { none } else {
    node-boxes.at(sink-half-edge.node).node
  }
  let data = edge.statements
  let record-label = _data-label(edge)
  let statement-label = data.at("label", default: none)
  let data-label = if record-label == none { statement-label } else {
    record-label
  }
  let label-pos = if edge.label-pos == none { edge.pos } else { edge.label-pos }
  let aliases = (
    eid: edge.edge,
    edge: edge,
    source-statement: source-statement,
    sink-statement: sink-statement,
    source-half-edge: source-half-edge,
    sink-half-edge: sink-half-edge,
    source-node: source-node,
    sink-node: sink-node,
    data: edge.at("data", default: none),
    label: data-label,
    label-pos: label-pos,
    orientation: edge.orientation,
    ext: source-half-edge == none or sink-half-edge == none,
  )
  let fields = data + _data-fields(edge) + aliases
  (
    edge: edge,
    source-half-edge: source-half-edge,
    sink-half-edge: sink-half-edge,
    data-label: data-label,
    label-pos: label-pos,
    edge-data: (
      scope + fields + (fields: fields)
    ),
  )
}

#let _has-crossing-style(style) = (
  style != none and not _style-value(style, "label-only")
    and style.at("crossing-under", default: none) != none
)

#let _has-crossing-layer(layers) = layers.any(_has-crossing-style)

#let _has-visible-stroke(style) = if style == none or _style-value(style, "label-only") {
  false
} else {
  let stroke = style.at("stroke", default: none)
  (
    stroke != none
      and (
        type(stroke) != dictionary or stroke.at("paint", default: black) != none
      )
  )
}

#let _primary-edge-path(
  record,
  nodes,
  node-boxes,
  node-outsets,
  geometry-style,
  edge-stroke,
  edge-omega,
  edge-trim-accuracy,
) = {
  let source-layer = _style-layer(record.source-style-layers, 0)
  let sink-layer = _style-layer(record.sink-style-layers, 0)
  let source-style = if source-layer == none {
    none
  } else {
    (stroke: edge-stroke) + geometry-style + source-layer
  }
  let sink-style = if sink-layer == none {
    none
  } else {
    (stroke: edge-stroke) + geometry-style + sink-layer
  }
  if (
    not _has-visible-stroke(source-style)
      and not _has-visible-stroke(sink-style)
  ) {
    return none
  }

  let edge = record.edge
  let source-half-edge = record.source-half-edge
  let sink-half-edge = record.sink-half-edge
  if source-half-edge != none and sink-half-edge != none {
    let source-geometry-style = if source-style == none { sink-style } else {
      source-style
    }
    let sink-geometry-style = if sink-style == none { source-style } else {
      sink-style
    }
    let halves = _edge-geometry-halves(
      edge,
      nodes,
      node-boxes,
      source-geometry-style,
      sink-geometry-style,
      (
        omega: edge-omega,
        source-outset: node-outsets.at(source-half-edge.node),
        sink-outset: node-outsets.at(sink-half-edge.node),
        accuracy: edge-trim-accuracy,
        label-pos: record.label-pos,
      ),
    )
    let segments = if halves.whole == none {
      halves.source + halves.sink
    } else {
      halves.whole
    }
    if segments.len() == 0 { none } else { _segments-path(segments) }
  } else if source-half-edge != none {
    let source-geometry-style = if source-style == none { sink-style } else {
      source-style
    }
    let source-anchor = _style-value(source-geometry-style, "source-anchor")
    let line-start = if source-anchor == auto {
      curve-api.outset-point(
        _point(_node-pos(nodes.at(source-half-edge.node))),
        _point(edge.pos),
        distance: node-outsets.at(source-half-edge.node),
      )
    } else {
      _node-anchor-point(node-boxes.at(source-half-edge.node), source-anchor)
    }
    let path = _dangling-path(
      line-start,
      edge.pos,
      edge.at("bend", default: none),
      source-geometry-style,
      route-points: _route-points(source-half-edge),
      carrier: _data-fields(edge).at("layout-carrier", default: none),
      node-point: if source-anchor == auto { _node-pos(nodes.at(source-half-edge.node)) } else { none },
      node-outset: if source-anchor == auto { node-outsets.at(source-half-edge.node) } else { 0 },
      omega: edge-omega,
    )
    _path-layer(path, source-geometry-style, 0, 0, record.label-pos, auto)
  } else {
    let sink-geometry-style = if sink-style == none { source-style } else {
      sink-style
    }
    let sink-anchor = _style-value(sink-geometry-style, "sink-anchor")
    let line-end = if sink-anchor == auto {
      curve-api.outset-point(
        _point(_node-pos(nodes.at(sink-half-edge.node))),
        _point(edge.pos),
        distance: node-outsets.at(sink-half-edge.node),
      )
    } else {
      _node-anchor-point(node-boxes.at(sink-half-edge.node), sink-anchor)
    }
    let path = _dangling-path(
      edge.pos,
      line-end,
      edge.at("bend", default: none),
      sink-geometry-style,
      dangling-at-start: true,
      route-points: _route-points(sink-half-edge),
      carrier: _data-fields(edge).at("layout-carrier", default: none),
      node-point: if sink-anchor == auto { _node-pos(nodes.at(sink-half-edge.node)) } else { none },
      node-outset: if sink-anchor == auto { node-outsets.at(sink-half-edge.node) } else { 0 },
      omega: edge-omega,
    )
    _path-layer(path, sink-geometry-style, 0, 0, record.label-pos, auto)
  }
}

#let _crossing-path-index(
  records,
  nodes,
  node-boxes,
  node-outsets,
  geometry-style,
  edge-stroke,
  edge-omega,
  edge-trim-accuracy,
) = {
  let ids = (:)
  let names = (:)
  for record in records {
    let path = _primary-edge-path(
      record,
      nodes,
      node-boxes,
      node-outsets,
      geometry-style,
      edge-stroke,
      edge-omega,
      edge-trim-accuracy,
    )
    if path != none {
      let entry = (eid: record.edge.edge, path: path)
      ids.insert(str(entry.eid), entry)
      let name = record.edge.at("name", default: none)
      if name != none {
        names.insert(str(name), entry)
      }
    }
  }
  (ids: ids, names: names)
}

#let draw(graph, options) = {
  let scope = options.scope
  let unit = options.unit
  let title = options.title
  let subgraph = options.subgraph
  let debug = options.debug
  let show-half-edge-ids = options.show-half-edge-ids
  let half-edge-label = options.half-edge-label
  let half-edge-label-style = options.half-edge-label-style
  let node-radius = options.node-radius
  let node-min-radius = options.node-min-radius
  let node-label-padding = options.node-label-padding
  let node-fill = options.node-fill
  let node-stroke = options.node-stroke
  let node-outset = options.node-outset
  let node-label-style = options.node-label-style
  let node-style = options.node-style
  let node-label = options.node-label
  let draw-node = options.draw-node
  let edge-stroke = options.edge-stroke
  let edge-offset = options.edge-offset
  let edge-length = options.edge-length
  let edge-ratio = options.edge-ratio
  let edge-resolve-length = options.edge-resolve-length
  let edge-accuracy = options.edge-accuracy
  let edge-optimize = options.edge-optimize
  let edge-split-gap = options.edge-split-gap
  let edge-dangling-tangent = options.edge-dangling-tangent
  let edge-label = options.edge-label
  let edge-label-style = options.edge-label-style
  let edge-omega = options.edge-omega
  let edge-trim-accuracy = options.edge-trim-accuracy
  let padding = options.padding
  let debug-edge-radius = options.debug-edge-radius
  let debug-edge-fill = options.debug-edge-fill
  let debug-edge-stroke = options.debug-edge-stroke
  let debug-edge-label-fill = options.debug-edge-label-fill
  let subgraph-edge-style = options.subgraph-edge-style
  let subgraph-edge-underlay = options.subgraph-edge-underlay
  let info = graph-api.info(graph)
  let graph-style = _graph-style(info)
  unit = if unit == auto { graph-style.at("unit", default: 1) } else { unit }
  scope = graph-style.at("scope", default: (:)) + scope
  node-label = if node-label == auto {
    graph-style.at("node-label", default: auto)
  } else {
    node-label
  }
  let graph-node-label-style = graph-style.at("node-label-style", default: (:))
  let graph-node-style = graph-style.at("node-style", default: (:))
  let graph-edge-label = graph-style.at("edge-label", default: none)
  edge-label = if edge-label == none { graph-edge-label } else { edge-label }
  let graph-edge-label-style = graph-style.at("edge-label-style", default: (:))
  half-edge-label = if half-edge-label == none {
    graph-style.at("half-edge-label", default: none)
  } else { half-edge-label }
  let graph-half-edge-label-style = graph-style.at(
    "half-edge-label-style",
    default: (:),
  )
  let debug-level = _debug-level(debug)
  let diagram-content = cetz.canvas(
    length: _canvas-length(unit),
    debug: debug-level >= 1,
    padding: padding,
    (
      ctx => {
        let identity-targets = if options.identity-targets == auto {
          target() == "html" or document.format in ("html", "svg") or (
            sys.inputs.at("linnest-identity-targets", default: "false") == "true"
          )
        } else { options.identity-targets }
        let nodes = graph-api.nodes(graph)
        let edges = graph-api.edges(graph)
        let elements = ()
        let node-elements = ()
        let node-outsets = ()
        let node-boxes = ()
        let node-targets = ()
        let edge-targets = ()
        let label-placements = ()
        let fixed-arrows = ()
        let fixed-arrow-elements = ()
        let edge-layers = ()
        let label-obstacles = ()
        let debug-level = _debug-level(debug)
        let subgraph-records = _subgraph-records(
          graph,
          subgraph,
          subgraph-edge-style,
        )

        for (i, v) in nodes.enumerate() {
          let boundary = v.at("boundary", default: none) != none
          let pos = _node-pos(v)
          let node = v + (pos: pos)
          let record-label = _data-label(v)
          let statement-label = v.statements.at("label", default: none)
          let data-label = if record-label == none { statement-label } else {
            record-label
          }
          let aliases = (
            vid: i,
            node: node,
            name: node.name,
            data: v.at("data", default: none),
            label: data-label,
          )
          let fields = v.statements + _data-fields(v) + aliases
          let node-data = scope + fields + (fields: fields)
          let default-label-value = node-data.at("label", default: node.name)
          let default-label = _as-content(default-label-value)
          let label = if boundary { none } else {
            _content(node-label, node-data, default-label)
          }
          let node-style-value = if boundary {
            (radius: 0, fill: none, stroke: none)
          } else {
            (
              (
                radius: node-radius,
                fill: node-fill,
                stroke: node-stroke,
              )
                + _style(graph-node-style, node-data)
                + _style(node-style, node-data)
            )
          }
          let node-style = (
            node-style-value
              + (
                radius: _node-radius(
                  ctx,
                  label,
                  node-style-value,
                  node-min-radius,
                  node-label-padding,
                ),
              )
          )
          let node-label-draw-style = if boundary { (:) } else {
            _style(graph-node-label-style, node-data) + node-label-style
          }
          let layout-width = _statement-number(v, "layout-width", default: none)
          let layout-height = _statement-number(
            v,
            "layout-height",
            default: none,
          )
          let (diameter-x, diameter-y) = _radius-diameters(node-style.radius)
          let node-width = if boundary { 0 } else if layout-width == none {
            diameter-x
          } else { layout-width }
          let node-height = if boundary { 0 } else if layout-height == none {
            diameter-y
          } else { layout-height }
          let box = (
            name: "n" + str(i),
            center: _point(pos),
            pos: pos,
            width: node-width,
            height: node-height,
            unit: unit,
            label: label,
            label-style: node-label-draw-style,
            style: node-style,
            radius: node-style.radius,
            node: node,
          )
          node-boxes.push(box)
          if not boundary {
            // Labels avoid the drawn circle too: a draw-time `node-radius` or
            // `node-min-radius` may exceed the size measured for layout.
            let (drawn-width, drawn-height) = if draw-node == auto {
              (diameter-x, diameter-y)
            } else { (0, 0) }
            let (obstacle-width, obstacle-height) = (
              calc.max(node-width, drawn-width),
              calc.max(node-height, drawn-height),
            )
            let corners = ()
            for sign in ((-1, -1), (-1, 1), (1, -1), (1, 1)) {
              corners.push(cetz.matrix.mul4x4-vec3(ctx.transform, (
                _point-x(pos) + sign.at(0) * obstacle-width / 2,
                _point-y(pos) + sign.at(1) * obstacle-height / 2,
                0,
              )))
            }
            label-obstacles.push((
              left: calc.min(..corners.map(p => p.at(0))),
              right: calc.max(..corners.map(p => p.at(0))),
              bottom: calc.min(..corners.map(p => p.at(1))),
              top: calc.max(..corners.map(p => p.at(1))),
            ))
          }
          node-outsets.push(if boundary { 0 } else if draw-node == auto {
            _node-outset(node-style, node-outset)
          } else if node-outset == auto {
            calc.max(node-width, node-height) / 2
          } else {
            node-outset
          })

          if boundary {
            // Cut boundary nodes are endpoint positions, not interactions.
            node-elements.push(cetz.draw.anchor(box.name, box.center))
          } else if draw-node == auto {
            node-elements.push(cetz.draw.circle(
              _point(pos),
              name: box.name,
              ..node-style,
            ))
          } else {
            node-elements.push(draw-node(node-data, box))
          }
          if label != none {
            if draw-node == auto {
              node-elements.push(cetz.draw.content(
                _point(pos),
                label,
                padding: 0,
                ..node-label-draw-style,
              ))
            }
          }
          if identity-targets and not boundary {
            let details = (
              edges: edges.filter(e => (
                (e.source != none and e.source.node == i)
                  or (e.sink != none and e.sink.node == i)
              )).map(e => e.edge),
            )
            // Display transformations may retain the source graph's inspection identities.
            details += node-data.at("inspection", default: (:))
            let name = node-data.at("feynkit-name", default: node.name)
            if name != none {
              details.insert("name", str(name))
            }
            let label-size = if label == none { (width: 0pt, height: 0pt) } else {
              measure(label)
            }
            node-targets += _identity-target(
              pos,
              _identity-href("node", details.at("node", default: i), details),
              width: calc.max(10pt, node-width * ctx.length, label-size.width),
              height: calc.max(10pt, node-height * ctx.length, label-size.height),
            )
          }
        }

        let geometry-style = (
          _edge-geometry-defaults
            + (
              offset: edge-offset,
              length: edge-length,
              ratio: edge-ratio,
              resolve-length: edge-resolve-length,
              accuracy: edge-accuracy,
              optimize: edge-optimize,
              split-gap: edge-split-gap,
              dangling-tangent: edge-dangling-tangent,
            )
        )
        let edge-records = ()
        for e in edges {
          let record = _drawing-edge-record(e, nodes, node-boxes, scope)
          let source-subgraph-styles = _subgraph-edge-styles(
            subgraph-records,
            record.source-half-edge,
            record.edge-data,
          )
          let sink-subgraph-styles = _subgraph-edge-styles(
            subgraph-records,
            record.sink-half-edge,
            record.edge-data,
          )
          let layers = _edge-style-layers(graph-style, options, record.edge-data)
          let hidden = layers.source.len() == 0 and layers.sink.len() == 0
          let ordinary-label = if hidden { none } else {
            _content(edge-label, record.edge-data, _as-content(record.data-label))
          }
          let edge-label-draw-style = (
            _style(graph-edge-label-style, record.edge-data)
              + _style(edge-label-style, record.edge-data)
          )
          for side in ("source", "sink") {
            layers.at(side) = layers.at(side).map(layer => {
              // With no label direction, the signed offset sets the preferred
              // label side. Keep automatic labels free to flip during placement.
              if (
                _style-value(layer, "offset-side") == "label"
                  and _point-distance(record.label-pos, record.edge.pos) <= 1e-9
              ) {
                layer.offset-side = none
                layer.offset = layer.at("offset", default: geometry-style.offset)
              }
              let label = _call(_style-value(layer, "label"), record.edge-data)
              layer = if label == auto {
                layer + (
                  label: ordinary-label,
                  label-style: edge-label-draw-style
                    + _style(_style-value(layer, "label-style"), record.edge-data),
                )
              } else { layer + (label: _as-content(label)) }
              // A momentum arrow remains visible when its text is disabled.
              let attached = _style-value(layer, "label-path")
              if layer.label == none and attached != none {
                layer + attached + (label: none, label-path: none, label-only: false)
              } else { layer }
            })
          }
          let source-style-layers = layers.source
          let sink-style-layers = layers.sink
          let has-attached-label = (
            (record.source-half-edge != none
              and _has-layer-label(source-style-layers, record.edge-data))
              or (record.sink-half-edge != none
                and _has-layer-label(sink-style-layers, record.edge-data))
          )
          edge-records.push(
            record
              + (
                source-subgraph-styles: source-subgraph-styles,
                sink-subgraph-styles: sink-subgraph-styles,
                source-in-subgraph: source-subgraph-styles.len() > 0,
                sink-in-subgraph: sink-subgraph-styles.len() > 0,
                source-style-layers: source-style-layers,
                sink-style-layers: sink-style-layers,
                layer-count: calc.max(
                  source-style-layers.len(),
                  sink-style-layers.len(),
                ),
                ev-label: if hidden or has-attached-label {
                  none
                } else {
                  ordinary-label
                },
                edge-label-draw-style: edge-label-draw-style,
              ),
          )
        }
        let has-crossings = edge-records.any(record => (
          _has-crossing-layer(record.source-style-layers)
            or _has-crossing-layer(record.sink-style-layers)
            or (
              not subgraph-edge-underlay
                and (
                  _has-crossing-style(_last-style(
                    record.source-subgraph-styles,
                  ))
                    or _has-crossing-style(_last-style(
                      record.sink-subgraph-styles,
                    ))
                )
            )
        ))
        let crossing-paths = if has-crossings or edge-records.any(record => (
          record.ev-label != none and (
            _statement-number(record.edge, "layout-label-gap") != none
              or _is-glued-seam(record.edge)
          )
        )) {
          _crossing-path-index(
            edge-records,
            nodes,
            node-boxes,
            node-outsets,
            geometry-style,
            edge-stroke,
            edge-omega,
            edge-trim-accuracy,
          )
        } else {
          (ids: (:), names: (:))
        }

        for (i, record) in edge-records.enumerate() {
          let edge = record.edge
          let source-half-edge = record.source-half-edge
          let sink-half-edge = record.sink-half-edge
          let label-pos = record.label-pos
          let edge-data = record.edge-data
          let source-subgraph-styles = record.source-subgraph-styles
          let sink-subgraph-styles = record.sink-subgraph-styles
          let source-in-subgraph = record.source-in-subgraph
          let sink-in-subgraph = record.sink-in-subgraph
          let source-style-layers = record.source-style-layers
          let sink-style-layers = record.sink-style-layers
          let layer-count = record.layer-count
          let ev-label = record.ev-label
          let edge-label-draw-style = record.edge-label-draw-style
          let source-label-segments = none
          let sink-label-segments = none
          let self-loop = (
            source-half-edge != none
              and sink-half-edge != none
              and source-half-edge.node == sink-half-edge.node
          )
          let (href, hrefs) = if identity-targets {
            let inspection = edge-data.at("inspection", default: (:))
            let details = (
              edge: edge.edge,
              source: if source-half-edge == none { none } else { source-half-edge.node },
              sink: if sink-half-edge == none { none } else { sink-half-edge.node },
              orientation: edge.orientation,
            ) + inspection
            if edge.name != none {
              details.insert("name", str(edge.name))
            }
            for key in ("particle", "pdg", "external-state", "external-index", "external-name", "momentum") {
              let value = edge-data.at(key, default: none)
              if type(value) in (str, int, float, bool) {
                details.insert(key, value)
              }
            }
            // Every link names both half-edges, by the IDs that their labels
            // display unless the inspection data renames them.
            for (side, half-edge) in (("source", source-half-edge), ("sink", sink-half-edge)) {
              if side + "-hedge" not in details {
                details.insert(side + "-hedge", if half-edge == none { none } else {
                  _half-edge-display-id(half-edge, side, inspection)
                })
              }
            }
            // Each half alone carries the details of its own side.
            let own-details = (:)
            for side in ("source", "sink") {
              own-details.insert(side, details.remove(side + "-details", default: none))
            }
            let half-hrefs = ()
            let edge-hrefs = ()
            for (side, half-edge, pair) in (
              ("source", source-half-edge, sink-half-edge),
              ("sink", sink-half-edge, source-half-edge),
            ) {
              let owner = if half-edge == none { pair } else { half-edge }
              let flow = if half-edge != none { side } else if side == "source" { "sink" } else { "source" }
              let other = if flow == "source" { "sink" } else { "source" }
              // The IDs that the half-edge labels display.
              let hedge = _half-edge-display-id(owner, flow, inspection)
              let pair-hedge = if half-edge == none or pair == none {
                inspection.at(other + "-hedge", default: none)
              } else { _half-edge-display-id(pair, other, inspection) }
              let half-details = details + ("half-edge": hedge)
              edge-hrefs.push(_identity-href("edge", details.edge, half-details))
              half-hrefs.push(_identity-href("halfedge", hedge, _half-edge-details(half-details, own-details.at(flow)) + (
                "half-edge": hedge,
                node: owner.node,
                flow: flow,
                pair: pair-hedge,
              )))
            }
            (
              _identity-href("edge", details.edge, details),
              (half-hrefs.at(0), edge-hrefs.at(0), edge-hrefs.at(1), half-hrefs.at(1)),
            )
          } else { (none, none) }

          for layer-index in range(0, layer-count) {
            let layer-start = elements.len()
            let source-layer = _style-layer(source-style-layers, layer-index)
            let sink-layer = _style-layer(sink-style-layers, layer-index)
            let source-style-value = if source-layer == none {
              none
            } else {
              (stroke: edge-stroke) + geometry-style + source-layer
            }
            let sink-style-value = if sink-layer == none {
              none
            } else {
              (stroke: edge-stroke) + geometry-style + sink-layer
            }
            let source-draw-style = if source-style-value == none {
              none
            } else if (
              source-in-subgraph and not subgraph-edge-underlay
                and not _style-value(source-style-value, "label-only")
            ) {
              source-style-value + _last-style(source-subgraph-styles)
            } else {
              source-style-value
            }
            source-draw-style = _orient-mark-style(
              source-draw-style,
              edge-data,
              "source",
            )
            let sink-draw-style = if sink-style-value == none {
              none
            } else if (
              sink-in-subgraph and not subgraph-edge-underlay
                and not _style-value(sink-style-value, "label-only")
            ) {
              sink-style-value + _last-style(sink-subgraph-styles)
            } else {
              sink-style-value
            }
            sink-draw-style = _orient-mark-style(
              sink-draw-style,
              edge-data,
              "sink",
            )
            let source-crossing-under = if not _has-crossing-style(source-draw-style) {
              none
            } else {
              _style-value(source-draw-style, "crossing-under")
            }
            let sink-crossing-under = if not _has-crossing-style(sink-draw-style) {
              none
            } else {
              _style-value(sink-draw-style, "crossing-under")
            }
            let source-crossing-gap = if source-draw-style == none {
              none
            } else {
              _style-value(source-draw-style, "crossing-gap")
            }
            let sink-crossing-gap = if sink-draw-style == none {
              none
            } else {
              _style-value(sink-draw-style, "crossing-gap")
            }
            let crossing-under = if source-crossing-under != none {
              source-crossing-under
            } else {
              sink-crossing-under
            }
            if (
              crossing-under != none
                and subgraph-edge-underlay
                and (source-in-subgraph or sink-in-subgraph)
            ) {
              panic(
                "draw: crossing-under is incompatible with a subgraph edge underlay",
              )
            }

            if source-style-value == none and sink-style-value == none {
              ()
            } else if source-half-edge != none and sink-half-edge != none {
              let source-geometry-style = if source-style-value == none {
                sink-style-value
              } else { source-style-value }
              let sink-geometry-style = if sink-style-value == none {
                source-style-value
              } else { sink-style-value }
              let halves = _edge-geometry-halves(
                edge,
                nodes,
                node-boxes,
                source-geometry-style,
                sink-geometry-style,
                (
                  omega: edge-omega,
                  source-outset: node-outsets.at(source-half-edge.node),
                  sink-outset: node-outsets.at(sink-half-edge.node),
                  accuracy: edge-trim-accuracy,
                  label-pos: label-pos,
                ),
              )
              if source-label-segments == none and halves.source.len() > 0 {
                source-label-segments = halves.source
              }
              if sink-label-segments == none and halves.sink.len() > 0 {
                sink-label-segments = halves.sink
              }
              edge-targets += _edge-identity-targets(
                ctx,
                ((halves.source, source-draw-style), (halves.sink, sink-draw-style)).map(
                  ((segments, style)) => (
                    segments: segments,
                    visible: style != none and (_has-visible-stroke(style) or _has-mark(style)),
                  ),
                ),
                hrefs,
              )
              if (
                source-style-value != none
                  and not _style-value(source-style-value, "label-only")
                  and source-in-subgraph
                  and subgraph-edge-underlay
              ) {
                for subgraph-style in source-subgraph-styles {
                  for element in (
                    _segments-elements(
                      halves.source,
                      _without-mark-style(
                        _without-pattern-style(source-style-value),
                      )
                        + subgraph-style,
                      auto,
                      true,
                      true,
                    ).elements
                  ) {
                    elements.push(element)
                  }
                }
              }
              if (
                sink-style-value != none
                  and not _style-value(sink-style-value, "label-only")
                  and sink-in-subgraph
                  and subgraph-edge-underlay
              ) {
                for subgraph-style in sink-subgraph-styles {
                  for element in (
                    _segments-elements(
                      halves.sink,
                      _without-mark-style(
                        _without-pattern-style(sink-style-value),
                      )
                        + subgraph-style,
                      auto,
                      true,
                      true,
                    ).elements
                  ) {
                    elements.push(element)
                  }
                }
              }
              if crossing-under != none {
                let source-paint-style = if source-draw-style == none {
                  none
                } else {
                  _without-mark-style(source-draw-style)
                }
                let sink-paint-style = if sink-draw-style == none {
                  none
                } else {
                  _without-mark-style(sink-draw-style)
                }
                let carrier = halves.at("pattern-whole", default: halves.whole)
                let same-geometry = if source-paint-style == none or sink-paint-style == none {
                  false
                } else if _has-pattern(source-paint-style) or _has-pattern(sink-paint-style) {
                  _same-pattern-geometry(source-paint-style, sink-paint-style)
                } else { _same-layer-geometry(source-paint-style, sink-paint-style) }
                if (
                  source-draw-style == none
                    or sink-draw-style == none
                    or source-crossing-under != sink-crossing-under
                    or source-crossing-gap != sink-crossing-gap
                    or carrier == none
                    or not same-geometry
                ) {
                  panic(
                    "draw: crossing-under on paired edge "
                      + str(edge-data.eid)
                      + " requires continuous source/sink geometry with the same pattern",
                  )
                }
                let path = _segments-path(carrier)
                let mark-style = if _has-mark(source-draw-style) {
                  source-draw-style
                } else if _has-mark(sink-draw-style) {
                  sink-draw-style
                } else {
                  none
                }
                mark-style = _paired-carrier-style(path, halves, mark-style)
                let cuts = _crossing-arclengths(
                  path,
                  source-paint-style,
                  crossing-paths,
                  edge-data.eid,
                )
                for element in _cut-path-elements(
                  path,
                  source-paint-style,
                  cuts,
                  mark-style: mark-style,
                  paint-windows: _half-paint-windows(halves,
                    source-paint-style, sink-paint-style,
                    curve-api.length(path, accuracy: _style-value(source-paint-style, "accuracy")),
                  ),
                ) {
                  elements.push(element)
                }
              } else if (
                source-style-value != none and sink-style-value != none
              ) {
                let source-paint-style = _without-mark-style(source-draw-style)
                let sink-paint-style = _without-mark-style(sink-draw-style)
                let center-mark-style = _center-mark-style(
                  source-draw-style,
                  sink-draw-style,
                )
                if (
                  center-mark-style != none
                    and halves.whole != none
                    and _same-draw-path-style(
                      source-paint-style,
                      sink-paint-style,
                    )
                ) {
                  let path = _segments-path(halves.whole)
                  for element in (
                    _segments-elements(
                      halves.whole,
                      source-paint-style,
                      auto,
                      true,
                      true,
                    ).elements
                  ) {
                    elements.push(element)
                  }
                  let carrier-style = _paired-carrier-style(
                    path,
                    halves,
                    center-mark-style,
                  )
                  for element in _mark-carrier-elements(path, carrier-style) {
                    elements.push(element)
                  }
                } else {
                  for element in _pattern-edge-halves(
                    halves,
                    source-draw-style,
                    sink-draw-style,
                  ) {
                    elements.push(element)
                  }
                }
              } else if source-style-value != none {
                for element in (
                  _derived-segments-elements(
                    halves.source,
                    source-draw-style,
                    auto,
                    true,
                    true,
                    complete: false,
                  ).elements
                ) {
                  elements.push(element)
                }
              } else if sink-style-value != none {
                for element in (
                  _derived-segments-elements(
                    halves.sink,
                    sink-draw-style,
                    auto,
                    true,
                    true,
                    complete: false,
                  ).elements
                ) {
                  elements.push(element)
                }
              }
              let attached-label = _paired-layer-label-element(
                ctx,
                halves,
                source-draw-style,
                sink-draw-style,
                label-pos,
                edge-data,
                href: href,
                placement: true,
              )
              if attached-label != none {
                label-placements.push(attached-label + (hrefs: hrefs))
              }
            } else if source-half-edge != none {
              let source-geometry-style = if source-style-value == none {
                sink-style-value
              } else { source-style-value }
              let source-anchor = _style-value(
                source-geometry-style,
                "source-anchor",
              )
              let line-start = if source-anchor == auto {
                curve-api.outset-point(
                  _point(_node-pos(nodes.at(source-half-edge.node))),
                  _point(edge.pos),
                  distance: node-outsets.at(source-half-edge.node),
                )
              } else {
                _node-anchor-point(
                  node-boxes.at(source-half-edge.node),
                  source-anchor,
                )
              }
              let bend = edge.at("bend", default: none)
              let dangling-path = _dangling-path(
                line-start,
                edge.pos,
                bend,
                source-geometry-style,
                route-points: _route-points(source-half-edge),
                carrier: _data-fields(edge).at("layout-carrier", default: none),
                node-point: if source-anchor == auto { _node-pos(nodes.at(source-half-edge.node)) } else { none },
                node-outset: if source-anchor == auto { node-outsets.at(source-half-edge.node) } else { 0 },
                omega: edge-omega,
              )
              let visible-path = _path-layer(
                dangling-path,
                source-geometry-style,
                0,
                0,
                label-pos,
                auto,
              )
              if (
                source-label-segments == none and source-geometry-style != none
              ) {
                source-label-segments = _geometry-path-segments(
                  dangling-path,
                  source-geometry-style,
                  0,
                  0,
                  label-pos,
                  auto,
                )
              }
              if (
                source-style-value != none
                  and not _style-value(source-style-value, "label-only")
                  and source-in-subgraph
                  and subgraph-edge-underlay
              ) {
                for subgraph-style in source-subgraph-styles {
                  for element in _pattern-dangling(
                    dangling-path,
                    _without-mark-style(_without-pattern-style(
                      _dangling-mark-style(source-style-value),
                    ))
                      + subgraph-style,
                    label-pos,
                  ) {
                    elements.push(element)
                  }
                }
              }
              if source-style-value != none {
                let draw-style = _dangling-mark-style(source-draw-style)
                let cuts = _crossing-arclengths(
                  visible-path,
                  draw-style,
                  crossing-paths,
                  edge-data.eid,
                )
                let drawn = if (
                  not _has-crossing-style(draw-style)
                ) {
                  _pattern-dangling(dangling-path, draw-style, label-pos)
                } else {
                  _cut-path-elements(
                    visible-path,
                    _without-mark-style(draw-style),
                    cuts,
                    mark-style: if _has-mark(draw-style) { draw-style } else {
                      none
                    },
                  )
                }
                for element in drawn {
                  elements.push(element)
                }
                let attached-label = _layer-label-element(
                  ctx,
                  visible-path,
                  draw-style,
                  label-pos,
                  edge-data,
                  href: href,
                  placement: true,
                )
                if attached-label != none {
                  label-placements.push(attached-label + (hrefs: hrefs))
                }
                if _has-visible-stroke(draw-style) or _has-mark(draw-style) {
                  edge-targets += _edge-identity-targets(
                    ctx, ((segments: curve-api.segments(visible-path), visible: true),), hrefs,
                  )
                }
              }
            } else if sink-half-edge != none {
              let sink-geometry-style = if sink-style-value == none {
                source-style-value
              } else { sink-style-value }
              let sink-anchor = _style-value(sink-geometry-style, "sink-anchor")
              let line-end = if sink-anchor == auto {
                curve-api.outset-point(
                  _point(_node-pos(nodes.at(sink-half-edge.node))),
                  _point(edge.pos),
                  distance: node-outsets.at(sink-half-edge.node),
                )
              } else {
                _node-anchor-point(
                  node-boxes.at(sink-half-edge.node),
                  sink-anchor,
                )
              }
              let bend = edge.at("bend", default: none)
              let dangling-path = _dangling-path(
                edge.pos,
                line-end,
                bend,
                sink-geometry-style,
                dangling-at-start: true,
                route-points: _route-points(sink-half-edge),
                carrier: _data-fields(edge).at("layout-carrier", default: none),
                node-point: if sink-anchor == auto { _node-pos(nodes.at(sink-half-edge.node)) } else { none },
                node-outset: if sink-anchor == auto { node-outsets.at(sink-half-edge.node) } else { 0 },
                omega: edge-omega,
              )
              let visible-path = _path-layer(
                dangling-path,
                sink-geometry-style,
                0,
                0,
                label-pos,
                auto,
              )
              if sink-label-segments == none and sink-geometry-style != none {
                sink-label-segments = _geometry-path-segments(
                  dangling-path,
                  sink-geometry-style,
                  0,
                  0,
                  label-pos,
                  auto,
                )
              }
              if (
                sink-style-value != none
                  and not _style-value(sink-style-value, "label-only")
                  and sink-in-subgraph
                  and subgraph-edge-underlay
              ) {
                for subgraph-style in sink-subgraph-styles {
                  for element in _pattern-dangling(
                    dangling-path,
                    _without-mark-style(_without-pattern-style(
                      _dangling-mark-style(sink-style-value),
                    ))
                      + subgraph-style,
                    label-pos,
                  ) {
                    elements.push(element)
                  }
                }
              }
              if sink-style-value != none {
                let draw-style = _dangling-mark-style(sink-draw-style)
                let cuts = _crossing-arclengths(
                  visible-path,
                  draw-style,
                  crossing-paths,
                  edge-data.eid,
                )
                let drawn = if (
                  not _has-crossing-style(draw-style)
                ) {
                  _pattern-dangling(dangling-path, draw-style, label-pos)
                } else {
                  _cut-path-elements(
                    visible-path,
                    _without-mark-style(draw-style),
                    cuts,
                    mark-style: if _has-mark(draw-style) { draw-style } else {
                      none
                    },
                  )
                }
                for element in drawn {
                  elements.push(element)
                }
                let attached-label = _layer-label-element(
                  ctx,
                  visible-path,
                  draw-style,
                  label-pos,
                  edge-data,
                  href: href,
                  placement: true,
                )
                if attached-label != none {
                  label-placements.push(attached-label + (hrefs: hrefs))
                }
                if _has-visible-stroke(draw-style) or _has-mark(draw-style) {
                  edge-targets += _edge-identity-targets(
                    ctx, ((segments: curve-api.segments(visible-path), visible: true),), hrefs,
                  )
                }
              }
            }
            // Unlabelled tagged momentum arrows (including offset 0) paint with
            // the movable arrows, above half-edge leaders, and repel labels.
            // Other unlabelled bounded offset decorations keep their layer order
            // while still contributing collision bounds.
            let is-fixed-arrow = (source-draw-style, sink-draw-style).any(style => (
              style != none and not _style-value(style, "label-only")
                and _layer-label(style, edge-data) == none
                and _style-value(style, "fixed-arrow") == true
            ))
            let is-offset-decoration = (source-draw-style, sink-draw-style).any(style => (
              style != none and not _style-value(style, "label-only")
                and _layer-label(style, edge-data) == none
                and _style-value(style, "offset") != 0
                and (_style-value(style, "length") != none or _style-value(style, "ratio") != none)
            ))
            if is-fixed-arrow {
              let fixed = elements.slice(layer-start)
              fixed-arrows += _annotation-bounds(ctx, (fixed,)).first()
              fixed-arrow-elements += fixed
              elements = elements.slice(0, layer-start)
            } else if is-offset-decoration {
              fixed-arrows += _annotation-bounds(ctx, (elements.slice(layer-start),)).first()
            } else {
              edge-layers.push((ctx: ctx, elements: elements.slice(layer-start)))
            }
          }

          // Only self-loop bends repel annotations: a remote part of the loop
          // can approach from another side. Ordinary carriers are handled by the
          // fixed normal gap. Waves and coils occupy a band, not just a line.
          let radius = 0.06 + calc.max(0, ..(source-style-layers + sink-style-layers).map(style => (
            if _style-value(style, "pattern") == none { 0 } else {
              calc.abs(_style-value(style, "pattern-amplitude"))
            }
          )))
          let pad-x = radius * (calc.abs(ctx.transform.at(0).at(0)) + calc.abs(ctx.transform.at(0).at(1)))
          let pad-y = radius * (calc.abs(ctx.transform.at(1).at(0)) + calc.abs(ctx.transform.at(1).at(1)))
          if self-loop {
            let obstacle-segments = (source-label-segments, sink-label-segments)
              .filter(segments => segments != none).flatten()
            label-obstacles += cbor(_plugin.label_obstacle_boxes(cbor.encode((
              segments: obstacle-segments, transform: ctx.transform.map(row => row.map(float)),
              pad-x: pad-x, pad-y: pad-y,
            )))).map(box => (edge: edge.edge, self-loop: self-loop, ..box))
          }

          if ev-label != none {
            let gap = _statement-number(edge, "layout-label-gap")
            // A leg glued across an annulus seam ends on the seam ray, not at a
            // free tip: its label follows the carrier, as a paired edge's does,
            // with or without an explicit label gap.
            let glued-seam = _is-glued-seam(edge)
            if glued-seam and gap == none { gap = 0 }
            if gap != none {
              // Carrier-following labels clear the painted band, and plain
              // lines by at least their label gap.
              gap = calc.max(gap, radius, ..(source-style-layers + sink-style-layers).map(
                style => _style-value(style, "label-gap"),
              ))
            }
            let carrier = crossing-paths.ids.at(str(edge.edge), default: none)
            // An authored label position stays where it was put.
            let follows-path = gap != none and carrier != none and not _authored-label-pos(edge)
            let endpoint-direction = none
            if (
              edge.label-pos == none
                and (source-half-edge == none or sink-half-edge == none)
                and not (glued-seam and follows-path)
            ) {
              // Follow the rendered endpoint tangent, including routed edges.
              // The text-box measurement below supplies clearance at any angle.
              let segments = if source-half-edge == none { sink-label-segments } else { source-label-segments }
              if segments != none and segments.len() > 0 {
                endpoint-direction = if source-half-edge == none {
                  _point-scale(curve-api.cubic-tangent(segments.first(), 0), -1)
                } else { curve-api.cubic-tangent(segments.last(), 1) }
              }
              if endpoint-direction == none or _point-length(endpoint-direction) <= 1e-9 {
                let owner = if source-half-edge == none { sink-half-edge } else { source-half-edge }
                endpoint-direction = _point-sub(edge.pos, _node-pos(nodes.at(owner.node)))
              }
              if _point-length(endpoint-direction) <= 1e-9 { endpoint-direction = (1, 0) }
            }
            label-placements.push(_layer-label-element(
              ctx,
              if follows-path { carrier.path } else { none },
              (
                label: ev-label,
                label-style: edge-label-draw-style,
                label-gap: if endpoint-direction != none {
                  calc.max(0, options.external-label-gap + _endpoint-label-offset(edge))
                } else if gap == none { 0 } else { gap },
                // A crowded carrier label may step out, as in native SVG.
                label-gap-tiers: if follows-path { _carrier-label-gap-tiers } else { () },
              ),
              label-pos,
              edge-data,
              href: href,
              placement: true,
              fixed-position: if follows-path { none } else { label-pos },
              endpoint-direction: endpoint-direction,
            ))
          }

          for half-edge in (source-half-edge, sink-half-edge) {
            // Like its ordinary label, a hidden edge (no style layers) shows
            // no half-edge labels or their identity links.
            if half-edge != none and layer-count > 0 {
              let source = (
                source-half-edge != none
                  and half-edge.hedge == source-half-edge.hedge
              )
              // Callbacks see the endpoint record, its side, and the edge data.
              let half-edge-data = half-edge + (
                side: if source { "source" } else { "sink" },
                edge: edge-data,
              )
              let label = _half-edge-label(
                half-edge-data,
                half-edge-label,
                show-half-edge-ids,
              )
              if label != none {
                let placement = _half-edge-label-placement(
                  _style(graph-half-edge-label-style, half-edge-data)
                    + _style(half-edge-label-style, half-edge-data),
                  source,
                )
                // Without curve segments, measure from the endpoint node toward
                // the edge point; that direction reverses the sink half.
                let node-pos = _node-pos(nodes.at(half-edge.node))
                let fallback-direction = _point-sub(edge.pos, node-pos)
                let fallback-length = _point-length(fallback-direction)
                let fallback-offset = placement.offset * placement.side * if source { 1 } else { -1 }
                let fallback-normal = if fallback-length <= 1e-9 {
                  (0, fallback-offset)
                } else {
                  _point-scale(
                    (
                      -_point-y(fallback-direction),
                      _point-x(fallback-direction),
                    ),
                    fallback-offset / fallback-length,
                  )
                }
                let fallback-anchor = _point-lerp(node-pos, edge.pos, if source {
                  placement.position
                } else { 1 - placement.position })
                label-placements.push(_half-edge-label-element(
                  ctx,
                  text(size: _half-edge-label-size)[#label],
                  if source { source-label-segments } else { sink-label-segments },
                  placement,
                  _point-add(fallback-anchor, fallback-normal),
                  edge-data,
                  // Identity links list the source half first and the sink last.
                  href: if hrefs == none { none } else if source { hrefs.first() } else { hrefs.last() },
                  fallback-anchor: fallback-anchor,
                ))
              }
            }
          }

          if debug-level >= 2 {
            elements.push(cetz.draw.circle(
              _point(edge.pos),
              radius: debug-edge-radius,
              fill: debug-edge-fill,
              stroke: debug-edge-stroke,
            ))
            elements.push(cetz.draw.content(
              _point(edge.pos),
              text(size: 0.65em, fill: debug-edge-label-fill)[e#i],
              padding: 0,
            ))
          }
        }

        label-placements = label-placements.filter(label => label != none)
        // Fixed labels return before collision scoring; avoid flattening painted
        // curves unless an annotation can actually move. Keep each layer's
        // original context and processing boundary when materializing its lines.
        let edge-lines = ()
        if label-placements.any(label => label.candidates.count > 1) {
          for layer in edge-layers {
            edge-lines += _edge-collision-lines(layer.ctx, layer.elements)
          }
          let avoid-spec = options.at("label-avoid", default: none)
          if avoid-spec != none {
            let xs = nodes.map(n => n.pos.x) + edges.map(e => e.pos.x)
            let ys = nodes.map(n => n.pos.y) + edges.map(e => e.pos.y)
            let approx-bounds = if xs.len() > 0 and ys.len() > 0 {
              let l = calc.min(..xs)
              let r = calc.max(..xs)
              let b = calc.min(..ys)
              let t = calc.max(..ys)
              (left: l, right: r, bottom: b, top: t, width: r - l, height: t - b)
            } else {
              (left: 0, right: 0, bottom: 0, top: 0, width: 0, height: 0)
            }
            let avoid = if type(avoid-spec) == function {
              avoid-spec(graph, approx-bounds)
            } else {
              avoid-spec
            }
            if type(avoid) == dictionary {
              for box in avoid.at("boxes", default: ()) {
                let corners = ()
                for p in (
                  (box.left, box.bottom),
                  (box.left, box.top),
                  (box.right, box.bottom),
                  (box.right, box.top),
                ) {
                  corners.push(cetz.matrix.mul4x4-vec3(ctx.transform, (p.at(0), p.at(1), 0)))
                }
                label-obstacles.push((
                  left: calc.min(..corners.map(p => p.at(0))),
                  right: calc.max(..corners.map(p => p.at(0))),
                  bottom: calc.min(..corners.map(p => p.at(1))),
                  top: calc.max(..corners.map(p => p.at(1))),
                ))
              }
              let avoid-els = avoid.at("elements", default: ())
              if avoid-els != none and avoid-els.len() > 0 {
                edge-lines += _edge-collision-lines(ctx, avoid-els)
              }
            } else if type(avoid) == array and avoid.len() > 0 {
              edge-lines += _edge-collision-lines(ctx, avoid)
            }
          }
        }
        let label-padding = options.label-collision-padding
        if label-padding == auto {
          label-padding = if label-placements.any(label => label.at("half-edge", default: false)) {
            _label-collision-padding.half-edges
          } else { _label-collision-padding.extra }
        }
        let relaxed = _relax-label-placements(label-placements, label-obstacles, label-padding: label-padding, fixed-arrows: fixed-arrows, edge-lines: edge-lines)
        // Half-edge leaders lie over the painted edges, under momentum arrows
        // (fixed ones included), labels and vertices. The search has kept the
        // other labels off them.
        for (label, candidate) in label-placements.zip(relaxed) {
          let leader = label.at("leader", default: none)
          if leader != none {
            elements.push(_half-edge-leader-elements(ctx, leader, candidate))
          }
        }
        elements += fixed-arrow-elements
        for (label, candidate) in label-placements.zip(relaxed) {
          if label.path-style != none {
            let path-mark = label.path-style.at("mark", default: none)
            let oriented-mark = if type(path-mark) == dictionary {
              let end = path-mark.at("end", default: none)
              if type(end) == dictionary and end.at("harpoon", default: false) == true and not ("flip" in end) {
                path-mark + (end: end + (flip: candidate.side < 0))
              } else if path-mark.at("harpoon", default: false) == true and not ("flip" in path-mark) {
                path-mark + (flip: candidate.side < 0)
              } else { path-mark }
            } else { path-mark }
            let style = label.path-style + (
              offset: 0, offset-side: none, shift: candidate.path-shift,
              ..if oriented-mark != path-mark { (mark: oriented-mark) } else { (:) },
            )
            let path = _path-layer(label.paths.at(candidate.path-index), style, 0, 0, none, auto)
            elements += _derived-path-elements(path, style, auto, true, true).elements
            edge-targets += _edge-identity-targets(
              ctx, ((segments: curve-api.segments(path), visible: true),), label.hrefs,
            )
          }
          elements.push(cetz.draw.content(
            candidate.position, label.label, padding: 0, ..label.style,
          ))
        }

        for element in node-elements {
          elements.push(element)
        }

        if options.debug-label-collisions {
          // Bounds are already in canvas coordinates. Reset the transform only
          // inside this floating overlay, so it cannot change graph bounds.
          elements.push(cetz.draw.floating(cetz.draw.scope({
            cetz.draw.set-transform(none)
            // Each chosen label box with its own extra padding, if any.
            let label-boxes(base) = label-placements.zip(relaxed).map(((label, candidate)) => {
              let own = label.at("label-padding", default: none)
              (candidate.bounds, base + if own == none { label-padding } else { own })
            })
            let fixed-boxes(boxes, padding) = boxes.map(box => (box, padding))
            for (boxes, color, dashed) in (
              (fixed-boxes(label-obstacles, _label-collision-padding.obstacles / 2), rgb("#f59e0b"), false),
              (label-boxes(_label-collision-padding.labels / 2), rgb("#a855f7"), true),
              (label-boxes(_label-collision-padding.obstacles / 2), rgb("#06b6d4"), false),
              (fixed-boxes(
                relaxed.map(candidate => candidate.arrow-bounds).flatten() + fixed-arrows,
                _label-collision-padding.labels / 2,
              ), rgb("#22c55e"), true),
            ) {
              for (box, padding) in boxes {
                cetz.draw.rect(
                  (box.left - padding, box.bottom - padding),
                  (box.right + padding, box.top + padding),
                  fill: color.transparentize(94%),
                  stroke: (paint: color, thickness: 0.4pt, dash: if dashed { "dashed" } else { "solid" }),
                )
              }
            }
          })))
        }

        // Measure the graph before overlays and reuse its processed drawables,
        // so custom drawing callbacks run once and named anchors remain available.
        let drawable-elements = ()
        for element in elements.flatten() {
          if element != none { drawable-elements.push(element) }
        }
        let rendered = cetz.process.many(
          ctx, drawable-elements,
          compute-bounds: type(options.draw-after) == function,
        )
        let overlay = options.draw-after
        if type(overlay) == function {
          let low = if rendered.bounds == none { (0, 0, 0) } else { rendered.bounds.low }
          let high = if rendered.bounds == none { (0, 0, 0) } else { rendered.bounds.high }
          overlay = overlay(graph, (
            left: low.at(0), right: high.at(0),
            bottom: low.at(1), top: high.at(1),
            width: high.at(0) - low.at(0), height: high.at(1) - low.at(1),
          ))
        }
        let after = cetz.process.many(
          rendered.ctx,
          if overlay == none { () } else { overlay.flatten().filter(element => element != none) },
          compute-bounds: false,
        )
        // Nodes come last so incident edge targets cannot intercept node hits.
        let targets = _draw-identity-targets(after.ctx, edge-targets + node-targets)
        (ctx: targets.ctx, drawables: rendered.drawables + after.drawables + targets.drawables)
      },
    ),
  )

  if title == none {
    diagram-content
  } else {
    let shown-title = if title == auto { info.name } else { title }
    grid(
      align: center + top,
      gutter: 1em,
      [#shown-title],
      diagram-content,
    )
  }
}
