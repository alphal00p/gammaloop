// GammaLoop supplies physics styles and external-edge placement. Location-specific
// adapters bind Linnest's shared renderer; it owns measurement, constraints,
// subgraphs, layout passes, generic style composition, and drawing.

#let _field(record, name, default: none) = {
  let data = record.at("data", default: none)
  if type(data) == dictionary and data.keys().contains(name) {
    return data.at(name)
  }
  record
    .at("fields", default: record.at("statements", default: (:)))
    .at(name, default: default)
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
// aborts on malformed input and has no fallible form, so hand-written DOT
// values such as `external="{leg}"` are tokenized and checked against the JSON
// grammar first. This standalone template keeps an identical copy of
// `impl/physics-edge-style.typ`'s decoder, since neither imports the other.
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

// The connection tag of a sewn initial-state edge (both endpoints present):
// its `is_cut` field (compact DOT, native FeynKit data) or else the
// `connection` of its non-null `external` statement (annotated FeynKit DOT).
// Dangling legs and ordinary internal edges have no tag.
#let _initial-state-tag(edge) = {
  if edge.source == none or edge.sink == none { return none }
  let tag = _field(edge, "is_cut")
  if tag != none { return tag }
  let external = _field(edge, "external")
  // Only a JSON object is FeynKit's leg record; other hand-written values,
  // malformed JSON included, are no tag.
  if type(external) == str { external = _json-object(external) }
  if type(external) == dictionary { external.at("connection", default: none) }
}

#let _resolved-mode(
  g,
  graph: none,
  amplitude-mode: false,
  cross-section-mode: false,
  auto-mode: false,
) = {
  if not auto-mode {
    return (amplitude: amplitude-mode, cross-section: cross-section-mode)
  }
  let external = graph
    .edges(g)
    .filter(edge => edge.source == none or edge.sink == none)
  let cut = graph
    .edges(g)
    .any(edge => (
      _field(edge, "is_cut") != none or _initial-state-tag(edge) != none
    ))
  (amplitude: external.len() > 0 and not cut, cross-section: cut)
}

// Open every sewn initial-state edge of a forward-scattering graph: the left
// leg keeps the original sink and the right leg the original source, and both
// carry the edge's `is_cut` tag, so cross-section placement gives them one
// shared Y group. Final-state cut edges stay paired. The result has no sewn
// initial-state edge, so opening is idempotent.
#let open-initial-states(g, graph: none, subgraph: none) = {
  let tags = (:)
  for edge in graph.edges(g) {
    let tag = _initial-state-tag(edge)
    if tag != none { tags.insert(str(edge.edge), tag) }
  }
  if tags.len() == 0 { return g }
  assert(
    subgraph != none,
    message: "opening sewn initial states needs Linnest's subgraph module: pass `subgraph:` to `bind-layout` or `bind-render`, or set `split-initial-state: false`",
  )
  let initial = tags.keys().map(int)
  g = graph.map(g, edge: edge => {
    let tag = tags.at(str(edge.edge), default: none)
    if tag != none and _field(edge, "is_cut") == none { (is_cut: tag) }
  })
  graph.cut(
    g,
    left: subgraph.select(g, sink: initial),
    right: subgraph.select(g, source: initial),
  )
}

// Match GammaLoop external-edge conventions with outward-facing particle
// labels. Both modes start in half-edge order, with one free X group per side.
// Cross-section cut tags share free Y groups without becoming momentum-label
// indices; dangling-centroid repulsion spreads the endpoints. Every endpoint
// stays at raw depth zero, independently of explicit XY placement or an unmatched cut tag.
#let autogen-external-edge-fields(
  g,
  graph: none,
  match-field: none,
  place: true,
  y-scale: 10,
) = {
  let left = ()
  let right = ()
  let edges = graph.edges(g)
  for edge in edges {
    if edge.source == none and edge.sink != none {
      left.push(edge.edge)
    } else if edge.source != none and edge.sink == none {
      right.push(edge.edge)
    }
  }
  // A single momentum direction has no scattering axis: let all legs spread radially.
  let place = place and left.len() > 0 and right.len() > 0
  if place {
    left = left.sorted(key: id => edges.at(id).sink.hedge)
    right = right.sorted(key: id => edges.at(id).source.hedge)
  }
  graph.map(g, edge: edge => {
    let side = if edge.source == none and edge.sink != none { "left" } else if (
      edge.source != none and edge.sink == none
    ) { "right" } else { return none }
    let generated = (pos: graph.pos(z: graph.pin(0)))
    // Native drawing data retains precedence over mode-generated side labels
    // and XY placements. The external depth pin is deliberately unconditional.
    let data = edge.at("data", default: none)
    if (
      (type(data) != dictionary or not data.keys().contains("label-anchor"))
        and not edge.statements.keys().contains("label-anchor")
    ) {
      // Resolve the anchor after layout: explicit coordinates can put either
      // incoming or outgoing legs on either side of the graph.
      generated.insert("label-anchor", auto)
    }
    if place {
      let ids = if side == "left" { left } else { right }
      let rank = ids.position(id => id == edge.edge)
      let position = (z: graph.pin(0))
      if not edge.at("pos-x-set", default: false) {
        position.x = graph.group(side, side: if side == "left" { "-" } else {
          "+"
        })
        position.dx = if side == "left" { -y-scale } else { y-scale }
      }
      if not edge.at("pos-y-set", default: false) {
        let y = ((ids.len() - 1) / 2 - rank) * y-scale
        let tag = if match-field == none { none } else { _field(edge, match-field) }
        position.y = if tag == none { graph.start(y) } else {
          if match-field == "is_cut" { tag = int(tag) }
          graph.group(match-field + "-" + str(tag), start: y)
        }
      }
      generated.pos = graph.pos(..position)
    }
    generated
  })
}

#let layout(
  input,
  graph: none,
  subgraph: none,
  overlays: none,
  renderer: none,
  physics: none,
  edge-style: none,
  diagram-options: (:),
  scope: (:),
  columns: 1fr,
  unit: 1,
  typst-fields: "plain",
  edge-style-options: (:),
  show-node-index: false,
  debug: false,
  show-half-edge-ids: auto,
  show-tensor-indices: false,
  index-style: "alphabet",
  show-dimensions: false,
  amplitude-mode: false,
  cross-section-mode: false,
  additional-data: (:),
  elements: (:),
  style-options: (:),
  layout-passes: ((:),),
  auto-mode: false,
  split-initial-state: true,
  show-seam-cuts: true,
  annulus: false,
  external-length: auto,
) = {
  // Explicit template-option map entries override the generated model map,
  // which itself extends the model-neutral aliases.
  let options = (
    (default: edge-style.default-edge)
      + edge-style-options
      + (
        map: physics.default-map
          + edge-style.map
          + edge-style-options.at("map", default: (:)),
        typst-fields: typst-fields,
      )
  )
  // Half-edge IDs follow `debug` unless requested explicitly; an explicit
  // draw option stays authoritative for both Linnest and the physics labels.
  let show-half-edge-ids = options.at("show-half-edge-ids", default: show-half-edge-ids)
  if show-half-edge-ids in (auto, "auto") { show-half-edge-ids = debug }
  show-half-edge-ids = diagram-options.at("show-half-edge-ids", default: show-half-edge-ids)
  show-half-edge-ids = show-half-edge-ids in (true, "true", "\"true\"")
  options.insert("show-half-edge-ids", show-half-edge-ids)
  options.insert(
    "show-tensor-indices",
    options.at("show-tensor-indices", default: show-tensor-indices),
  )
  // Half-edge tensor indices print as the tensor display does: in this index
  // style, with or without representation dimensions.
  for (key, value) in (("index-style", index-style), ("show-dimensions", show-dimensions)) {
    options.insert(key, options.at(key, default: value))
  }
  let show-momentum = options.at("show-momentum", default: auto)
  if show-momentum == auto {
    show-momentum = options.at("momentum-arrows", default: false)
  }
  let (internal-label-length-scale, external-label-length-scale) = if (
    show-momentum in (true, "true", "\"true\"")
  ) {
    (0.45, 0.60)
  } else { (0.36, 0.45) }
  let styles = (
    (
      scope: scope,
      unit: unit,
      // Plain vertices draw without their DOT names, as in the native
      // renderer, so nodes keep the minimum radius; explicit labels remain.
      node-label: if debug or show-node-index {
        node => [$n_(#node.vid)$]
      } else {
        node => node.at("label", default: none)
      },
      node-label-style: (padding: 0.08),
    )
      + physics.style(..options)
      + style-options
  )
  // Native callers already have a graph; DOT callers share the same pipeline.
  for g in if type(input) == dictionary { (input,) } else { graph.parse(input) } {
    g = (renderer.attach-elements)(g, elements)
    if split-initial-state {
      g = open-initial-states(g, graph: graph, subgraph: subgraph)
    }
    let mode = _resolved-mode(
      g,
      graph: graph,
      amplitude-mode: amplitude-mode,
      cross-section-mode: cross-section-mode,
      auto-mode: auto-mode,
    )
    if mode.amplitude or mode.cross-section {
      g = autogen-external-edge-fields(
        g,
        graph: graph,
        match-field: if mode.cross-section { "is_cut" } else { none },
      )
    }
    let defaults = if mode.amplitude {
      (
        k-spring: 9.0,
        eps: 1e-7,
        step: 0.6,
        gamma-dangling: 2.3,
        internal-label-length-scale: internal-label-length-scale,
        external-label-length-scale: external-label-length-scale,
        label-steps: 100,
        directional-force: 4.5,
        label-layout: "fixed-gap",
      )
    } else if mode.cross-section {
      (
        length-scale: 0.4,
        k-spring: 22.0,
        internal-label-length-scale: internal-label-length-scale,
        external-label-length-scale: external-label-length-scale,
        impred-external-length: if external-length != auto { external-length } else { 2.0 },
        label-steps: 100,
        label-layout: "fixed-gap",
      )
    } else if external-length != auto {
      (impred-external-length: external-length)
    } else { (:) }
    if mode.amplitude and external-length != auto {
      defaults.insert("impred-external-length", external-length)
    }
    if mode.amplitude or mode.cross-section {
      defaults.insert("gamma-dangling-centroid", 1.25)
      defaults.insert("external-pull", 1.0)
      defaults.insert("spring-length-scale", 0.75)
      defaults.insert("initial-repulsion", 0.15)
      defaults.insert("repulsion-growth", 0.7)
    }
    let draw-opts = (show-half-edge-ids: show-half-edge-ids) + diagram-options
    let use-annulus = annulus != false and annulus != none and mode.cross-section
    if not use-annulus and mode.cross-section and show-seam-cuts and overlays != none {
      let compose-cb(existing, extra) = (sg, bounds) => {
        if existing != none {
          if type(existing) == function { existing(sg, bounds) } else { existing }
        }
        extra(sg, bounds)
      }
      let seam-cb = (sg, bounds) => overlays.seam-cuts(sg, bounds)
      draw-opts.insert("draw-after", compose-cb(draw-opts.at("draw-after", default: none), seam-cb))
      // Label obstacles may be `none`, an element array, or `(boxes:, elements:)`;
      // join the parts separately so a caller's boxes survive the seam rays.
      let obstacle-parts(value) = if value == none { (boxes: (), elements: ()) } else if type(value) == dictionary {
        (boxes: value.at("boxes", default: ()), elements: value.at("elements", default: ()))
      } else { (boxes: (), elements: value) }
      let label-avoid = draw-opts.at("label-avoid", default: none)
      draw-opts.insert("label-avoid", (sg, bounds) => {
        let own = obstacle-parts(if type(label-avoid) == function { label-avoid(sg, bounds) } else { label-avoid })
        (boxes: own.boxes, elements: (own.elements, seam-cb(sg, bounds)))
      })
    }
    (renderer.layout-graph)(
      (
        style: styles,
        draw: draw-opts,
        annulus: if use-annulus { annulus } else { false },
        layouts: layout-passes,
        layout-defaults: (seed: 42) + defaults + additional-data,
      ),
      g,
    )
  }
}

// V1 template adapter. The caller supplies native Typst dictionaries and
// arrays; this layer never parses strings or evaluates source fragments.
#let render-layout(
  config,
  input: none,
  graph: none,
  subgraph: none,
  overlays: none,
  renderer: none,
  physics: none,
  edge-style: none,
  diagram-options: (:),
) = {
  let path = config.at("data-path", default: none)
  if input == none {
    if path == none { panic("render config requires data-path") }
    input = read(path)
  }
  let options = config.at("options", default: (:))
  let amplitude = options.at("amplitude-mode", default: false)
  let cross-section = options.at("cross-section-mode", default: false)
  assert(
    not (amplitude and cross-section),
    message: "amplitude-mode and cross-section-mode cannot both be true",
  )
  let mode = options.at("mode", default: if amplitude {
    "amplitude"
  } else if cross-section { "cross-section" } else { "auto" })
  assert(
    mode in ("auto", "generic", "amplitude", "cross-section"),
    message: "config.options.mode must be auto, generic, amplitude, or cross-section",
  )
  let physics-options = options
  for key in (
    "mode",
    "amplitude-mode",
    "cross-section-mode",
    "split-initial-state",
    "show-seam-cuts",
    "annulus",
    "external-length",
    "show-node-index",
    "debug",
    "show-half-edge-ids",
    "show-tensor-indices",
    "columns",
    "rows",
  ) {
    if physics-options.keys().contains(key) {
      let _ = physics-options.remove(key)
    }
  }
  if (
    not physics-options.keys().contains("momentum-arrow-stroke")
      and (
        physics-options.keys().contains("momentum-arrow-paint")
          or physics-options.keys().contains("momentum-arrow-thickness")
      )
  ) {
    physics-options.insert("momentum-arrow-stroke", (
      paint: physics-options.at(
        "momentum-arrow-paint",
        default: physics.palette.ink,
      ),
      thickness: physics-options.at("momentum-arrow-thickness", default: 1pt),
      cap: "round",
    ))
  }
  for key in ("momentum-arrow-paint", "momentum-arrow-thickness") {
    if physics-options.keys().contains(key) {
      let _ = physics-options.remove(key)
    }
  }
  let styles = config.at("style", default: (:))
  let drawing = (
    (title: config.at("title", default: auto))
      + diagram-options
      + config.at("draw", default: (:))
  )
  layout(
    input,
    graph: graph,
    subgraph: subgraph,
    overlays: overlays,
    renderer: renderer,
    physics: physics,
    edge-style: edge-style,
    diagram-options: drawing,
    // An explicit `draw: (unit: auto)` inherits the style unit, as in `draw`.
    unit: if drawing.at("unit", default: auto) == auto {
      styles.at("unit", default: 1.5)
    } else { drawing.unit },
    scope: drawing.at("scope", default: styles.at("scope", default: (:))),
    // The V1 boundary accepts native values only; executable field evaluation
    // remains an explicit choice of the standalone physics callback API.
    typst-fields: "plain",
    edge-style-options: physics-options,
    show-node-index: options.at("show-node-index", default: false),
    debug: options.at("debug", default: false),
    show-half-edge-ids: options.at("show-half-edge-ids", default: auto),
    show-tensor-indices: options.at("show-tensor-indices", default: false),
    amplitude-mode: mode == "amplitude",
    cross-section-mode: mode == "cross-section",
    auto-mode: mode == "auto",
    split-initial-state: options.at("split-initial-state", default: true),
    show-seam-cuts: options.at("show-seam-cuts", default: true),
    annulus: options.at("annulus", default: false),
    external-length: options.at("external-length", default: auto),
    elements: config.at("elements", default: (:)),
    style-options: styles,
    layout-passes: config.at("layouts", default: ((:),)),
  )
}

// Bind one location's Linnest package and particle-style adapter once. The
// returned function preserves the public GammaLoop layout signature.
#let bind-layout(
  graph: none,
  subgraph: none,
  overlays: none,
  renderer: none,
  physics: none,
  edge-style: none,
  diagram-options: (:),
) = layout.with(
  graph: graph,
  subgraph: subgraph,
  overlays: overlays,
  renderer: renderer,
  physics: physics,
  edge-style: edge-style,
  diagram-options: diagram-options,
)

// Bind the same location-specific dependencies to the V1 render(config)
// contract used by Clinnet-generated entrypoints.
#let bind-render(
  graph: none,
  subgraph: none,
  overlays: none,
  renderer: none,
  physics: none,
  edge-style: none,
  diagram-options: (:),
) = render-layout.with(
  graph: graph,
  subgraph: subgraph,
  overlays: overlays,
  renderer: renderer,
  physics: physics,
  edge-style: edge-style,
  diagram-options: diagram-options,
)
