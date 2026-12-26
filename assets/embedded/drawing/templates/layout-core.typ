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

// The connection tag of a sewn initial-state edge (both endpoints present):
// its `is_cut` field (compact DOT, native FeynKit data) or else the
// `connection` of its non-null `external` statement (annotated FeynKit DOT).
// Dangling legs and ordinary internal edges have no tag.
#let _initial-state-tag(edge) = {
  if edge.source == none or edge.sink == none { return none }
  let tag = _field(edge, "is_cut")
  if tag != none { return tag }
  let external = _field(edge, "external")
  // Only a JSON object is FeynKit's leg record; other hand-written values are no tag.
  if type(external) == str and external.trim().starts-with("{") {
    external = json(bytes(external))
  }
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
      node-label: if debug or show-node-index {
        node => [$n_(#node.vid)$]
      } else {
        auto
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
    let draw-opts = (show-half-edge-ids: debug) + diagram-options
    let use-annulus = annulus != false and annulus != none and mode.cross-section
    if not use-annulus and mode.cross-section and show-seam-cuts and overlays != none {
      let compose-cb(existing, extra) = (sg, bounds) => {
        if existing != none {
          if type(existing) == function { existing(sg, bounds) } else { existing }
        }
        extra(sg, bounds)
      }
      let seam-cb = (sg, _) => overlays.seam-cuts(sg)
      draw-opts.insert("draw-after", compose-cb(draw-opts.at("draw-after", default: none), seam-cb))
      draw-opts.insert("label-avoid", compose-cb(draw-opts.at("label-avoid", default: none), seam-cb))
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
    unit: drawing.at("unit", default: styles.at("unit", default: 1.5)),
    scope: drawing.at("scope", default: styles.at("scope", default: (:))),
    // The V1 boundary accepts native values only; executable field evaluation
    // remains an explicit choice of the standalone physics callback API.
    typst-fields: "plain",
    edge-style-options: physics-options,
    show-node-index: options.at("show-node-index", default: false),
    debug: options.at("debug", default: false),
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
