#import "../draw.typ": _overlay-style, draw
#import "../impl/draw.typ": _is-glued-seam
#import "../graph.typ" as graph
#import "../layout.typ": _rank-subgraph, layout as apply-layout
#import "../overlays.typ" as overlays
#import "../subgraph.typ" as subgraph

#let _dictionary(value, context_) = if value == none {
  (:)
} else if type(value) == dictionary {
  value
} else {
  panic(context_ + " must be a dictionary")
}

#let _indexed(values, index) = if type(values) == array {
  values.at(index, default: none)
} else if type(values) == dictionary {
  values.at(str(index), default: none)
} else {
  none
}

// Native drawing values are correlated by the Rust graph indices before any
// generated style or layout pass runs. graph.map normalizes structural fields
// and merges the remaining native values into each record's existing data.
/// Attach indexed graph, node, edge and half-edge drawing values to a graph.
/// Call this before domain preparation and layout-graph. Entries are sparse
/// graph.map patches; omitted entries preserve the graph's native data.
#let attach-elements(g, elements) = {
  let elements = _dictionary(elements, "config.elements")
  let graph-data = elements.at("graph", default: none)
  let nodes = elements.at("nodes", default: ())
  let edges = elements.at("edges", default: ())
  let hedges = elements.at("hedges", default: ())
  graph.map(
    g,
    graph: if graph-data == none { none } else { _ => graph-data },
    node: if type(nodes) in (array, dictionary) and nodes.len() > 0 {
      node => _indexed(nodes, node.node)
    } else { none },
    edge: if type(edges) in (array, dictionary) and edges.len() > 0 {
      edge => _indexed(edges, edge.edge)
    } else { none },
    source: if type(hedges) in (array, dictionary) and hedges.len() > 0 {
      half-edge => _indexed(hedges, half-edge.hedge)
    } else { none },
    sink: if type(hedges) in (array, dictionary) and hedges.len() > 0 {
      half-edge => _indexed(hedges, half-edge.hedge)
    } else { none },
  )
}

#let _call(value, record) = if type(value) == function { value(record) } else {
  value
}
#let _style(value, record) = {
  let value = _call(value, record)
  if value == none { (:) } else { value }
}
#let _record-style(record, key) = _style(record.at(key, default: (:)), record)
#let _record-data(record) = {
  let data = record.at("data", default: none)
  if type(data) == dictionary { data } else { (:) }
}

#let _merged-style(value, record, key) = {
  _overlay-style(_style(value, record), _record-style(record, key))
}
#let _label(value, record, fallback) = {
  let data = record.at("data", default: none)
  if type(data) == dictionary and data.keys().contains("label") {
    data.at("label")
  } else if value == auto {
    fallback
  } else {
    _call(value, record)
  }
}

#let _constraint-number(value, context_, integer: false) = {
  if value == none {
    return none
  }
  if (
    (integer and type(value) != int)
      or (not integer and type(value) not in (int, float))
  ) {
    panic(
      context_
        + if integer { " must be an integer" } else { " must be a number" },
    )
  }
  if value < 0 {
    panic(context_ + " must be non-negative")
  }
  value
}

#let _statement-number(record, key, default: 0) = {
  let value = record.at("statements", default: (:)).at(key, default: none)
  if value == none {
    default
  } else if type(value) in (int, float) {
    value
  } else {
    float(str(value))
  }
}

// Convert first-class per-element layout constraints to the statement names
// consumed by Linnest's layered layout. Size bounds clamp graph.style's final
// measured dimensions, so explicit labels and node styles still affect layout.
#let _apply-element-layout-constraints(g) = {
  // These options live in native data; avoid hydrating structural records when
  // no element asks for a layout adjustment. Explicit none remains a no-op.
  let data = graph._impl._native-data(g)
  let nodes = data.nodes.any(value => type(value) == dictionary and (
    "rank", "minimum-size", "maximum-size",
  ).any(key => value.at(key, default: none) != none))
  let edges = data.edges.any(value => type(value) == dictionary
    and value.at("minimum-length", default: none) != none)
  graph.map(
    g,
    node: if not nodes { none } else { node => {
      let data = _record-data(node)
      let statements = (:)
      if data.keys().contains("rank") and data.at("rank") != none {
        statements.insert("layout-rank", _constraint-number(
          data.at("rank"),
          "NodeDrawing.rank",
          integer: true,
        ))
      }
      let minimum = _constraint-number(
        data.at("minimum-size", default: none),
        "NodeDrawing.minimum_size",
      )
      let maximum = _constraint-number(
        data.at("maximum-size", default: none),
        "NodeDrawing.maximum_size",
      )
      if minimum != none and maximum != none and minimum > maximum {
        panic("NodeDrawing.minimum_size must not exceed maximum_size")
      }
      if minimum != none or maximum != none {
        for key in ("layout-width", "layout-height") {
          let value = _statement-number(node, key)
          if minimum != none {
            value = calc.max(value, minimum)
          }
          if maximum != none {
            value = calc.min(value, maximum)
          }
          statements.insert(key, value)
        }
      }
      if statements.len() == 0 { none } else { (statements: statements) }
    } },
    edge: if not edges { none } else { edge => {
      let data = _record-data(edge)
      if (
        not data.keys().contains("minimum-length")
          or data.at("minimum-length") == none
      ) {
        none
      } else {
        (
          statements: (
            minlen: _constraint-number(
              data.at("minimum-length"),
              "EdgeDrawing.minimum_length",
              integer: true,
            ),
          ),
        )
      }
    } },
    source: none,
    sink: none,
  )
}

#let _edge-rank-same(g) = {
  let groups = ()
  for edge in graph.edges(g) {
    let data = _record-data(edge)
    if data.keys().contains("same-rank") {
      let value = data.at("same-rank")
      if value != none and type(value) != bool {
        panic("EdgeDrawing.same_rank must be a boolean")
      }
      if value == true and edge.source != none and edge.sink != none {
        groups.push((edge.source.node, edge.sink.node))
      }
    }
  }
  groups
}

#let _point-x(point) = if type(point) == array { point.at(0) } else { point.x }
#let _point-y(point) = if type(point) == array { point.at(1) } else { point.y }
#let _point-difference(left, right) = (
  x: _point-x(left) - _point-x(right),
  y: _point-y(left) - _point-y(right),
)
#let _point-length(point) = calc.sqrt(
  _point-x(point) * _point-x(point) + _point-y(point) * _point-y(point),
)

#let _edge-label-offset-point(edge, nodes, offset) = {
  let base = edge.at("label-pos", default: none)
  if base == none {
    base = edge.pos
  }
  let radial = _point-difference(base, edge.pos)
  let length = _point-length(radial)
  let direction = radial
  if length <= 1e-9 {
    let tangent = if edge.source != none and edge.sink != none {
      _point-difference(
        nodes.at(edge.sink.node).pos,
        nodes.at(edge.source.node).pos,
      )
    } else if edge.source != none {
      _point-difference(edge.pos, nodes.at(edge.source.node).pos)
    } else if edge.sink != none {
      _point-difference(nodes.at(edge.sink.node).pos, edge.pos)
    } else {
      (x: 1, y: 0)
    }
    length = _point-length(tangent)
    direction = if length <= 1e-9 {
      (x: 0, y: 1)
    } else {
      (x: -tangent.y / length, y: tangent.x / length)
    }
  } else {
    direction = (x: radial.x / length, y: radial.y / length)
  }
  (
    _point-x(base) + offset * direction.x,
    _point-y(base) + offset * direction.y,
  )
}

// Label relaxation selects the side first. A per-edge offset then moves the
// result farther along that radial direction; fixed-gap labels adjust their
// curve clearance instead, from drawing's implicit zero gap on glued seam legs.
// Coincident labels use the oriented edge's left normal. The moved position stays
// computed unless it was authored, so carrier-following labels keep their
// automatic clearance and use it only as a side hint. Unpositioned labels at a
// free tip get no position: drawing adds the offset to their endpoint clearance.
// With `annulus`, the graph is about to pass through `overlays.to-annulus`,
// which glues every dangling leg to the seam, so those legs count as glued
// seam legs before it marks them.
#let _apply-label-offsets(g, annulus: false) = {
  if not graph._impl._native-data(g).edges.any(value => type(value) == dictionary
    and value.at("label-offset", default: none) != none) {
    return g
  }
  let nodes = graph.nodes(g)
  graph.map(
    g,
    node: none,
    edge: edge => {
      let data = _record-data(edge)
      if (
        not data.keys().contains("label-offset")
          or data.at("label-offset") == none
      ) {
        none
      } else {
        let offset = data.at("label-offset")
        if type(offset) not in (int, float) {
          panic("EdgeDrawing.label_offset must be a number")
        }
        let glued-seam = (
          _is-glued-seam(edge)
            or annulus and ((edge.source == none) != (edge.sink == none))
        )
        let free-tip = (
          edge.label-pos == none
            and (edge.source == none or edge.sink == none)
            and not glued-seam
        )
        // A zero offset moves nothing. An unpositioned free tip label keeps
        // its automatic endpoint clearance, which drawing widens by the offset.
        if offset == 0 or free-tip {
          none
        } else {
          let gap = _statement-number(edge, "layout-label-gap", default: none)
          // Drawing gives a glued seam leg an implicit zero layout gap.
          if gap == none and glued-seam { gap = 0 }
          let statements = if gap == none { (:) } else {
            (layout-label-gap: calc.max(0, gap + offset))
          }
          if edge.at("label-pos-set", default: false) != true {
            statements.insert("label-pos-set", "false")
          }
          (
            label-pos: _edge-label-offset-point(edge, nodes, offset),
            statements: statements,
          )
        }
      }
    },
    source: none,
    sink: none,
  )
}

#let _bool-array(value) = (
  type(value) == array and value.all(item => type(item) == bool)
)

#let _subgraph-bits(g, value, context_) = {
  let value = if type(value) == function { value(g) } else { value }
  if type(value) == dictionary {
    return subgraph._impl.validate(g, value)
  }
  if not _bool-array(value) {
    panic(
      context_
        + " must be a subgraph object, boolean half-edge array, or module function",
    )
  }
  subgraph.bits(g, value)
}

#let _layout-pass(g, value) = {
  let pass = _dictionary(value, "config.layouts entry")
  if pass.keys().contains("subgraph") and pass.subgraph != none {
    pass.subgraph = _subgraph-bits(g, pass.subgraph, "config.layouts subgraph")
  }
  let constraints = _dictionary(
    pass.at("constraints", default: (:)),
    "config.layouts constraints",
  )
  let groups = if constraints.keys().contains("same-rank") {
    constraints.at("same-rank")
  } else {
    pass.at("rank-same", default: ())
  }
  if type(groups) != array {
    panic("config.layouts rank-same/constraints.same-rank must be an array")
  }
  groups += _edge-rank-same(g)
  if groups.len() > 0 {
    pass.insert("rank-same", groups.map(group => _rank-subgraph(g, group)))
  }
  if constraints.keys().contains("same-rank") {
    let _ = constraints.remove("same-rank")
    pass.insert("constraints", constraints)
  }
  pass
}

#let _layout-passes(value) = if value == none {
  ()
} else if type(value) == dictionary {
  (value,)
} else if type(value) == array {
  value
} else {
  panic(
    "config.layouts must be one layout dictionary, an array of passes, or none",
  )
}

#let _draw-subgraph(g, value) = {
  let value = if type(value) == function { value(g) } else { value }
  if value == none {
    return none
  }
  if _bool-array(value) and value.len() == 0 {
    return ()
  }
  let multiple = type(value) == array and not _bool-array(value)
  let entries = if multiple { value } else { (value,) }
  let result = entries.map(item => {
    let item = if type(item) == function { item(g) } else { item }
    if (
      type(item) == dictionary
        and item.at("linnest-kind", default: none) != "linnest-subgraph"
    ) {
      (
        item
          + (
            subgraph: _subgraph-bits(
              g,
              item.at("subgraph", default: none),
              "config.draw subgraph entry",
            ),
          )
      )
    } else {
      _subgraph-bits(g, item, "config.draw subgraph entry")
    }
  })
  if multiple { result } else { result.first() }
}

#let _effective-options(defaults, style-options, draw-options) = {
  let result = defaults + style-options
  for key in (
    "scope",
    "unit",
    "node-label",
    "node-label-style",
    "node-style",
    "edge-label",
    "edge-label-style",
  ) {
    // An explicit `auto`, as `draw` takes it, inherits the style's value.
    if draw-options.at(key, default: auto) != auto {
      result.insert(key, draw-options.at(key))
    }
  }
  // As in `draw`, an explicit `half-edge-label: none` inherits the style
  // callback, so a domain style such as physics keeps its labels.
  let half-edge-label = draw-options.at("half-edge-label", default: none)
  if half-edge-label != none {
    result.half-edge-label = half-edge-label
  }
  // A draw-level half-edge label style patches the graph-style one, as
  // `draw(half-edge-label-style:)` patches `graph.style`: a padding or fill
  // keeps the placement that a domain style such as physics computes.
  if draw-options.keys().contains("half-edge-label-style") {
    let base = result.at("half-edge-label-style", default: (:))
    let patch = draw-options.half-edge-label-style
    result.half-edge-label-style = half-edge => (
      _style(base, half-edge) + _style(patch, half-edge)
    )
  }
  result
}

#let _callbacks(options) = {
  let node-label = options.at("node-label", default: auto)
  let node-label-style = options.at("node-label-style", default: (:))
  let node-style = options.at("node-style", default: (:))
  let edge-label = options.at("edge-label", default: none)
  let edge-label-style = options.at("edge-label-style", default: (:))
  let half-edge-label = options.at("half-edge-label", default: none)
  let half-edge-label-style = options.at("half-edge-label-style", default: (:))
  (
    node-label: node => _label(node-label, node, node.at(
      "name",
      default: none,
    )),
    node-label-style: node => (
      _style(node-label-style, node) + _record-style(node, "node-label-style")
    ),
    node-style: node => _merged-style(node-style, node, "node-style"),
    edge-label: edge => _label(edge-label, edge, none),
    edge-label-style: edge => (
      _style(edge-label-style, edge) + _record-style(edge, "edge-label-style")
    ),
    // Half-edge callbacks receive endpoint records; Linnest composes them in draw.
    half-edge-label: half-edge-label,
    half-edge-label-style: half-edge-label-style,
  )
}

#let _draw-options(config, g) = {
  let options = _dictionary(config.at("draw", default: (:)), "config.draw")
  if options.keys().contains("annulus") {
    let _ = options.remove("annulus")
  }
  // `draw(unit: auto)` inherits the styled unit; dropping it keeps an annulus
  // `unit` from being overwritten by the forwarded `auto`.
  if options.at("unit", default: none) == auto {
    let _ = options.remove("unit")
  }
  if options.keys().contains("subgraph") {
    options.subgraph = _draw-subgraph(g, options.subgraph)
  }
  if not options.keys().contains("title") {
    options.title = config.at("title", default: auto)
  }
  // graph.style stores the final callbacks. `draw` retrieves them through these
  // sentinel values without applying the element-local layer a second time.
  options.node-label = auto
  options.node-label-style = (:)
  options.node-style = (:)
  options.edge-label = none
  options.edge-label-style = (:)
  options.half-edge-label = none
  options.half-edge-label-style = (:)
  options
}

// Annulus overlay defaults of Linnest's native SVG renderer
// (`AnnulusOverlay::default()`, `crates/linnest/src/svg/overlays.rs`) and its
// canvas padding (`PAD`, `svg/output.rs`), so a `layout-graph` annulus, in
// either form, matches a native one at the same drawing unit: the canonical
// conformal preset, whose seam opens at the bottom. An explicit `radial-scale`
// overrides `conformal`. `draw-annulus`'s own standalone defaults (`r-in: 1.0`,
// `r-out: 2.6`, `unit: 8mm`, `padding: 0.5`, a linear ring seamed at the top)
// stay for direct callers. The grid ink is the theme palette's `grid`. As in
// `draw`, vertices fit their labels and keep the `0.16` minimum radius.
#let _annulus-defaults = (
  r-in: 2.4,
  r-out: 8.2,
  canonical: true,
  conformal: true,
  seam-pad: 0.80,
  show-grid: true,
  grid-rings: 3,
  grid-spokes: 6,
  grid-stroke: 0.35pt + rgb("#e4e4e7"),
  padding: 0.4,
  node-radius: auto,
)

// The annulus options of `layout-graph`: the native defaults patched by the
// caller's `annulus` dictionary and then by any `r-in` / `r-out` of `draw`, at
// the layout's resolved drawing `unit`. A caller's single positive radius keeps
// the native `r-out / r-in` ratio for the other, so that `(r-out: 2.0)` cannot
// end inside a default `r-in`; a zero `r-in` fills the disc out to the default
// `r-out`. Both resolved radii must be finite.
#let _annulus-options(annulus, draw-options, unit) = {
  let annulus = annulus
  for key in ("r-in", "r-out") {
    if draw-options.keys().contains(key) {
      annulus.insert(key, draw-options.at(key))
    }
  }
  let options = _annulus-defaults
  let ratio = _annulus-defaults.r-out / _annulus-defaults.r-in
  let finite(value) = (
    type(value) in (int, float)
      and not float.is-nan(float(value))
      and not float.is-infinite(float(value))
  )
  let positive(value) = finite(value) and value > 0
  let has-in = annulus.keys().contains("r-in")
  let has-out = annulus.keys().contains("r-out")
  if has-out and not has-in and positive(annulus.r-out) {
    options.r-in = annulus.r-out / ratio
  } else if has-in and not has-out and positive(annulus.r-in) {
    options.r-out = annulus.r-in * ratio
  }
  let resolved = options + annulus + (unit: unit)
  let (r-in, r-out) = (resolved.r-in, resolved.r-out)
  assert(
    finite(r-in) and finite(r-out) and r-in >= 0 and r-out > r-in,
    message: "layout-graph annulus radii need finite numbers with 0 <= r-in < r-out, got r-in: "
      + repr(r-in)
      + " and r-out: "
      + repr(r-out),
  )
  resolved
}

// `draw-annulus` forwards `draw` options, but its own `draw-after` receives
// the annulus `info`. Adapt a `draw`-style `(graph, bounds)` callback or
// element array, after any annulus `draw-after`, which an explicit
// `draw-after: none` keeps. The radii validated by `_annulus-options`, which
// already include any `draw` radii, are kept.
#let _annulus-draw-options(annulus, draw-opts) = {
  let options = annulus + draw-opts
  options.r-in = annulus.r-in
  options.r-out = annulus.r-out
  let own = annulus.at("draw-after", default: none)
  let after = draw-opts.at("draw-after", default: none)
  options.draw-after = if after == none { own } else {
    info => {
      if type(own) == function { own(info) } else if own != none { own }
      if type(after) == function { after(info.annulus-graph, info.drawn-bounds) } else { after }
    }
  }
  options
}

// Apply final style before layout so native labels, custom node shapes and
// label padding contribute to the measured layout dimensions.
// Element attachment and domain preparation are explicit preceding operations.
#let layout-graph(config, g) = {
  let style-options = _dictionary(
    config.at("style", default: (:)),
    "config.style",
  )
  let draw-options = _dictionary(config.at("draw", default: (:)), "config.draw")
  let passes = _layout-passes(if config.keys().contains("layouts") {
    config.at("layouts")
  } else {
    ((:),)
  })

  let defaults = (
    scope: (:),
    unit: 1.5,
    node-label: node => [$n_(#node.vid)$],
    node-label-style: (padding: 0.08),
    node-style: (:),
    edge-label: edge => [$e_(#edge.eid)$],
    edge-label-style: (:),
  )
  let prepared-style = _record-data(graph.info(g)).at(
    "linnest-style",
    default: (:),
  )
  // The annulus resolves first: its `unit`, below an explicit `draw` unit,
  // is the drawing unit at which labels are measured for layout.
  let annulus = config.at(
    "annulus",
    default: draw-options.at("annulus", default: false),
  )
  let annulus-unit = if type(annulus) == dictionary {
    annulus.at("unit", default: auto)
  } else { auto }
  let effective = _effective-options(
    defaults + prepared-style,
    style-options + if annulus-unit == auto { (:) } else { (unit: annulus-unit) },
    draw-options,
  )
  // Invalid annulus radii fail before the layout solves.
  let annulus = if annulus == true or type(annulus) == dictionary {
    _annulus-options(
      if annulus == true { (:) } else { annulus },
      draw-options,
      effective.unit,
    )
  } else { none }
  let callbacks = _callbacks(effective)
  g = graph.style(g, ..(effective + callbacks))
  g = _apply-element-layout-constraints(g)
  let layout-defaults = _dictionary(
    config.at("layout-defaults", default: (:)),
    "config.layout-defaults",
  )
  for pass in passes {
    let pass = _layout-pass(
      g,
      layout-defaults + _dictionary(pass, "config.layouts entry"),
    )
    let algorithm = _dictionary(
      pass.at("solver", default: (:)),
      "layout solver",
    ).at("algorithm", default: pass.at("layout-algo", default: "impred"))
    pass.insert("layout-algo", algorithm)
    g = apply-layout(g, ..pass)
  }
  g = _apply-label-offsets(g, annulus: annulus != none)
  let draw-opts = _draw-options(config, g)
  if annulus != none {
    overlays.draw-annulus(g, .._annulus-draw-options(annulus, draw-opts))
  } else {
    draw(g, ..draw-opts)
  }
}

#let layout-spec(config) = {
  let path = config.at("graph-spec-path", default: none)
  if path == none {
    panic("render config requires graph-spec-path")
  }
  let g = graph.from-spec(read(path, encoding: none))
  let g = attach-elements(g, config.at("elements", default: (:)))
  layout-graph(config, g)
}
