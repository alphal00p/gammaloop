#import "@preview/cetz:0.5.1" as cetz
#import "crates/linnest/typst/src/lib.typ": draw, graph, subgraph
#import "crates/linnest/typst/src/curve.typ" as curve
#import "crates/linnest/typst/src/impl/draw.typ" as draw-impl
#import "crates/linnest/typst/src/render/layout.typ" as renderer
#import "gamma-physics-edge-style.typ" as physics
#import "impl/physics-edge-style.typ" as physics-impl
#import "gamma-layout-core.typ" as layout-core
#import "gamma-layout-core.typ": bind-render
#set page(width: auto, height: auto)

#let render = bind-render(
  graph: graph,
  renderer: renderer,
  physics: physics,
  edge-style: (default-edge: physics.default-edge, map: physics.default-map),
)

// Callback-level conventions: derived indices, explicit indices, identities
// and placement opposite momentum arrows.
#let index = physics.half-edge-index
#let gluon = (particle: "g")
#assert.eq(
  physics.half-edge-tensor-indices((hedge: 3, side: "source"), gluon),
  (index("lorentz", 3), index("adjoint", 3)),
)
#assert.eq(
  physics.half-edge-tensor-indices((hedge: 3, side: "source"), (particle: "q")),
  (index("bispinor", 3), index("fundamental", 3)),
)
#assert.eq(
  physics.half-edge-tensor-indices((hedge: 3, side: "sink"), (particle: "q")),
  (index("bispinor", 3), index("antifundamental", 3)),
)
#assert.eq(
  physics.half-edge-tensor-indices((hedge: 3, side: "source"), (particle: "qbar")),
  (index("bispinor", 3), index("antifundamental", 3)),
)
#assert.eq(physics.half-edge-tensor-indices((hedge: 3, side: "sink"), (particle: "a")), (
  index("lorentz", 3),
))
#assert.eq(physics.half-edge-tensor-indices((hedge: 3, side: "sink"), (particle: "scalar")), ())
#assert.eq(physics.half-edge-tensor-indices((hedge: 3, side: "sink"), (particle: "ghost")), ())
#let exotic = (
  s6: physics.default-edge + (spin: 1, color: 6),
  s6bar: physics.default-edge + (spin: 1, color: -6),
  graviton: physics.default-edge + (spin: 5, color: 1),
)
#assert.eq(
  physics.half-edge-tensor-indices((hedge: 7, side: "sink"), (particle: "s6"), map: exotic),
  (index("antisextet", 7),),
)
#assert.eq(
  physics.half-edge-tensor-indices((hedge: 7, side: "sink"), (particle: "s6bar"), map: exotic),
  (index("sextet", 7),),
)
#assert.eq(
  physics.half-edge-tensor-indices((hedge: 7, side: "source"), (particle: "graviton"), map: exotic),
  (index("lorentz", 7, ordinal: 1), index("lorentz", 7, ordinal: 2)),
)
#assert.eq(
  physics.half-edge-tensor-indices(
    (hedge: 2, side: "source", data: (indices: ("lorentz", (kind: "adjoint", ordinal: 2)))),
    gluon,
  ),
  (index("lorentz", 2), index("adjoint", 2, ordinal: 2)),
)
#assert.eq(
  physics.half-edge-tensor-indices(
    (hedge: 2, side: "source", statement: "{\"indices\": [\"bispinor\"]}"),
    gluon,
  ),
  (index("bispinor", 2),),
)
// Other brace-prefixed port statements, malformed JSON, and JSON without
// recognized index metadata keep the derived indices instead of aborting.
#for statement in (
  "{port}",
  " {\"indices\": [\"bispinor\"] ",
  "{\"indices\": [\"bispinor\",]}",
  "{\"indices\": [{\"kind\": \"bogus\"}]}",
  "{\"indices\": [{\"ordinal\": 2}]}",
  "{\"port\": 1}",
) {
  assert.eq(
    physics.half-edge-tensor-indices((hedge: 2, side: "source", statement: statement), gluon),
    (index("lorentz", 2), index("adjoint", 2)),
    message: statement,
  )
}
// Without native data, the template derives the Typst sources that FeynKit
// prints natively for every index style, with and without dimensions; the
// Rust tests of `half_edge_labels` pin the same fixture.
#let sources = json("half-edge-index-sources.json")
#for slot in sources.indices {
  for (position, style) in sources.styles.enumerate() {
    let label = slot.labels.at(position)
    for show-dimensions in (false, true) {
      let options = (index-style: style, show-dimensions: show-dimensions)
      let source = physics.half-edge-index-source(slot.kind, slot.hedge, ordinal: slot.ordinal, ..options)
      let case = repr((slot.hedge, slot.kind, slot.ordinal, style, show-dimensions))
      assert.eq(source, if show-dimensions { slot.dimensions.replace("#", label) } else { label }, message: case)
      assert.eq(
        index(slot.kind, slot.hedge, ordinal: slot.ordinal, ..options),
        eval(source, mode: "math"),
        message: case,
      )
    }
  }
}
// The index style and dimensions reach every derived index of a half-edge.
#for style in sources.styles {
  let options = (index-style: style, show-dimensions: true)
  assert.eq(
    physics.half-edge-tensor-indices((hedge: 3, side: "source"), gluon, ..options),
    (index("lorentz", 3, ..options), index("adjoint", 3, ..options)),
    message: style,
  )
}
// FeynKit passes the indices that it printed for every style as trusted math
// content in the `tensor-index-labels` render option, keyed by half-edge ID;
// they win over the derived indices, whose aliases cannot see the numerator.
#let native = (
  alphabet: ("false": ($italic(τ)$,), "true": ($class("normal","mink"_(D))^(italic(τ))$,)),
  graph: ("false": ($italic(μ)_(4)$,), "true": ($class("normal","mink"_(D))^(italic(μ)_(4))$,)),
  raw: ("false": ($⁴.¹$,), "true": ($class("normal","mink"_(D))^(⁴.¹)$,)),
)
#let trusted = ("4": native)
#for style in sources.styles {
  for show-dimensions in (false, true) {
    assert.eq(
      physics.half-edge-tensor-indices(
        (hedge: 9, side: "source", data: (diagram-hedge: 4)),
        (particle: "a"),
        index-style: style,
        show-dimensions: show-dimensions,
        tensor-index-labels: trusted,
      ),
      native.at(style).at(repr(show-dimensions)),
      message: style + " " + repr(show-dimensions),
    )
  }
}
// Other half-edges keep their derived indices.
#assert.eq(
  physics.half-edge-tensor-indices((hedge: 5, side: "source"), (particle: "a"), tensor-index-labels: trusted),
  (index("lorentz", 5),),
)
// Explicit indices keep priority over the trusted labels.
#assert.eq(
  physics.half-edge-tensor-indices(
    (hedge: 9, side: "source", data: (diagram-hedge: 4, indices: ("bispinor",))),
    (particle: "a"),
    tensor-index-labels: trusted,
  ),
  (index("bispinor", 4),),
)
// Both copies of the JSON object decoder accept every number Typst's `json`
// decodes, surrogate-paired escapes included, and give `none` for overflow,
// lone surrogates and malformed numbers instead of aborting.
#let digits-400 = "1" + "0" * 400
#for decode in (physics-impl._json-object, layout-core._json-object) {
  for (text, expected) in (
    ("{\"connection\":1,\"other\":1e-100}", (connection: 1, other: 1e-100)),
    ("{\"n\":12345678901234567,\"m\":-1234567890123456789}", (
      n: 12345678901234567,
      m: -1234567890123456789,
    )),
    ("{\"n\":1e308,\"m\":-1.5E+300,\"z\":1e-400,\"e\":2e-0300,\"max\":1.7976931348623157e308,\"min\":-1.7976931348623157e308}", (
      n: 1e308,
      m: -1.5e300,
      z: 0.0,
      e: 2e-300,
      max: 1.7976931348623157e308,
      min: -1.7976931348623157e308,
    )),
    ("{\"n\":" + digits-400 + "e-300}", (n: 1e100)),
    ("{\"s\":\"\\uD83D\\uDE00 \\udbff\\udfff \\u00e9\"}", (s: "\u{1f600} \u{10ffff} \u{e9}")),
  ) {
    assert.eq(decode(text), expected, message: text)
  }
  for text in ("{\"n\":99999999999999999999}", "{\"n\":-123456789012345678901234567890e-10}") {
    assert.eq(type(decode(text).n), float, message: text)
  }
  for text in (
    "{\"n\":1e400}",
    "{\"n\":-1e400}",
    "{\"n\":1e0400}",
    "{\"n\":" + digits-400 + "}",
    "{\"n\":1.7976931348623158e308}",
    "{\"n\":1.7976931348623159e308}",
    "{\"n\":1.797693134862315700000e308}",
    "{\"n\":01}",
    "{\"n\":1.}",
    "{\"n\":.5}",
    "{\"n\":+1}",
    "{\"n\":1e}",
    "{\"s\":\"\\uD83D\"}",
    "{\"s\":\"\\uDE00\"}",
    "{\"s\":\"\\uDE00\\uD83D\"}",
    "{\"s\":\"\\uD83D\\u0041\"}",
    "{\"s\":\"\\uD83Dx\"}",
  ) {
    assert.eq(decode(text), none, message: text)
  }
}
// A sewn initial-state edge whose `external` leg record holds such numbers
// still yields its connection tag and opens; overflow leaves it no tag.
#let sewn(external) = (source: (hedge: 0), sink: (hedge: 1), statements: (external: external))
#assert.eq(layout-core._initial-state-tag(sewn("{\"connection\":1,\"other\":1e-100}")), 1)
#assert.eq(layout-core._initial-state-tag(sewn("{\"connection\":1,\"other\":1e400}")), none)
#let sewn-forward = graph.parse(```dot
digraph {
  a; b;
  b -> a [id=0, particle="e-", external="{\"connection\":1,\"other\":1e-100}"];
  a -> b [id=1, particle="e-"];
  a -> b [id=2, particle="photon"];
}
```.text).first()
#let opened-forward = layout-core.open-initial-states(sewn-forward, graph: graph, subgraph: subgraph)
#assert.eq(
  graph.edges(opened-forward).filter(edge => edge.source == none or edge.sink == none).len(),
  2,
)
#let inspected = (sink-hedge: 11)
#assert.eq(physics.half-edge-id((hedge: 9, origin: 4, side: "sink", edge: (inspection: inspected))), 11)
#assert.eq(physics.half-edge-id((hedge: 9, origin: 4, side: "sink", edge: (:))), 4)
#assert.eq(physics.half-edge-id((hedge: 9, side: "sink", edge: (:))), 9)
#assert.eq(
  physics.half-edge-id((hedge: 9, data: (diagram-hedge: 12), side: "sink", edge: (inspection: inspected))),
  12,
)
// `graph.join` and `graph.join-edges` give the joined halves `origin: none`;
// their IDs fall back to the drawn half-edge.
#let joined = graph.join(
  graph.build({
    graph.node(<a>)
    graph.edge(graph.sink(<a>, statement: "j"))
  }),
  graph.build({
    graph.node(<b>)
    graph.edge(graph.source(<b>, statement: "j"))
  }),
)
#let edge-joined = graph.join-edges(
  graph.build({
    graph.node(<a>)
    graph.edge(graph.sink(<a>), statements: (link: "k"))
  }),
  graph.build({
    graph.node(<b>)
    graph.edge(graph.source(<b>), statements: (link: "k"))
  }),
  key: "link",
)
#for g in (joined, edge-joined) {
  let edges = graph.edges(g)
  assert.eq(edges.len(), 1)
  for (side, half) in (("source", edges.first().source), ("sink", edges.first().sink)) {
    assert.eq(half.origin, none)
    assert.eq(physics.half-edge-id(half + (side: side, edge: (:))), half.hedge)
  }
}
#let callback = (hedge: 0, side: "source", edge: gluon)
#assert.eq(physics.half-edge-label(callback), none)
#assert.eq(physics.half-edge-label-style(callback), (:))
#let placement = physics.half-edge-label-style(callback, show-tensor-indices: true)
#assert(calc.abs(placement.offset - (physics.coil.pattern-amplitude + 0.26)) < 1e-9)
#assert(not placement.keys().contains("side"))
#assert(not placement.keys().contains("preferred-side"))
// Leaders take the label's ink: the half-edge ink by default, an explicit
// half-edge label fill, or an inherited custom label fill. A gradient or
// tiling label fill leaves its leaders in the half-edge ink.
#assert.eq(placement.leader-color, physics.palette.half-edge)
#let rainbow = gradient.linear(red, blue)
#for (options, expected) in (
  ((half-edge-label-fill: red), red),
  ((label-fill: blue), blue),
  ((label-fill: blue, half-edge-label-fill: green), green),
  ((half-edge-label-fill: rainbow), physics.palette.half-edge),
  ((label-fill: rainbow), physics.palette.half-edge),
  ((half-edge-label-fill: tiling(size: (2pt, 2pt), square(size: 1pt))), physics.palette.half-edge),
) {
  let style = physics.half-edge-label-style(callback, show-half-edge-ids: true, ..options)
  assert.eq(style.leader-color, expected, message: repr(options))
}
// A straight edge prefers a left momentum arrow, so labels prefer the right;
// the side stays automatic so Linnest may still cross a crowded half.
#let automatic = physics.half-edge-label-style(callback, show-half-edge-ids: true, momentum-arrows: true)
#assert.eq(automatic.preferred-side, "right")
#assert(not automatic.keys().contains("side"))
#assert.eq(
  physics.half-edge-label-style(
    callback,
    show-half-edge-ids: true,
    momentum-arrows: true,
    momentum-arrow-side: "right",
  ).preferred-side,
  "left",
)
// Explicit sides stay fixed.
#let explicit = physics.half-edge-label-style(
  callback,
  show-half-edge-ids: true,
  momentum-arrows: true,
  half-edge-label-side: "left",
)
#assert.eq(explicit.side, "left")
#assert(not explicit.keys().contains("preferred-side"))
// A dangling edge's only endpoint owns its arrow: endpoint momentum overrides
// follow `_half-style`, and edge data still applies.
#let endpoint-side(side, data: (:), edge: gluon) = {
  let half = (hedge: 0, data: data)
  let edge = edge + (source-half-edge: none, sink-half-edge: none) + ((side + "-half-edge"): half)
  physics.half-edge-label-style(
    half + (side: side, edge: edge),
    show-half-edge-ids: true,
    momentum-arrows: true,
  ).preferred-side
}
#assert.eq(endpoint-side("source", data: (momentum-arrow-side: "right")), "left")
#assert.eq(endpoint-side("sink", data: (momentum-arrow-side: "right")), "left")
#assert.eq(endpoint-side("sink"), "right")
#assert.eq(endpoint-side("sink", edge: gluon + (data: (momentum-arrow-side: "right"))), "left")
#assert.eq(
  endpoint-side("source", data: (momentum-arrow-side: "left"), edge: gluon + (data: (momentum-arrow-side: "right"))),
  "right",
)
// A paired edge draws one momentum arrow from its source style, so conflicting
// endpoint overrides move both half-edge labels opposite that shared arrow.
#for (source-data, sink-data) in (
  ((momentum-arrow-side: "right"), (momentum-arrow-side: "left")),
  ((momentum-arrow-side: "left"), (momentum-arrow-side: "right")),
  ((:), (momentum-arrow-side: "right")),
) {
  let edge = gluon + (
    source-half-edge: (hedge: 0, data: source-data),
    sink-half-edge: (hedge: 1, data: sink-data),
  )
  let carrier = physics.source-style(edge, momentum-arrows: true).last().label-path
  let opposite = if carrier.offset < 0 { "left" } else { "right" }
  for side in ("source", "sink") {
    let style = physics.half-edge-label-style(
      edge.at(side + "-half-edge") + (side: side, edge: edge),
      show-half-edge-ids: true,
      momentum-arrows: true,
    )
    assert.eq(style.preferred-side, opposite, message: side + " " + repr(source-data) + " " + repr(sink-data))
  }
}
// Without ordinary label text, Linnest paints each half's attached momentum
// arrow as its own layer. Both painted halves still follow the source
// override, the arrowhead stays on the sink half, and both half-edge labels
// prefer the side opposite that arrow.
#for (source-side, sink-side) in (("right", "left"), ("left", "right")) {
  let edge = gluon + (
    source-half-edge: (hedge: 0, data: (momentum-arrow-side: source-side)),
    sink-half-edge: (hedge: 1, data: (momentum-arrow-side: sink-side)),
  )
  assert.eq(physics.edge-label(edge, show-momentum: false, show-particle: false), none)
  let opposite = if source-side == "right" { "left" } else { "right" }
  for (side, half-style) in (("source", physics.source-style), ("sink", physics.sink-style)) {
    let painted = half-style(edge, momentum-arrows: true).last().label-path
    let painted-side = if painted.offset < 0 { "right" } else { "left" }
    assert.eq(painted-side, source-side, message: side + " arrow, source " + source-side)
    assert.eq(painted.label-side, source-side, message: side + " arrow, source " + source-side)
    assert.eq(painted.mark != none, side == "sink", message: side + " arrowhead")
    let style = physics.half-edge-label-style(
      edge.at(side + "-half-edge") + (side: side, edge: edge),
      show-half-edge-ids: true,
      momentum-arrows: true,
    )
    assert.eq(style.preferred-side, opposite, message: side + " label, source " + source-side)
  }
}
// The same holds for the callbacks a render stores with these options.
#context render((
  data-path: "gamma-half-edge.dot",
  options: (show-half-edge-ids: true, momentum-arrows: true, show-momentum: false, show-particle: false),
  layouts: ((steps: 0, label-steps: 0),),
  draw: (
    title: none,
    draw-after: (g, _) => {
      let style = graph.info(g).data.at("linnest-style")
      let edge = gluon + (
        source-half-edge: (hedge: 0, data: (momentum-arrow-side: "right")),
        sink-half-edge: (hedge: 1, data: (momentum-arrow-side: "left")),
      )
      assert.eq((style.edge-label)(edge), none)
      for side in ("source", "sink") {
        let painted = (style.at(side + "-style"))(edge).last().label-path
        assert(painted.offset < 0, message: side + " arrow stays on the source's right")
        let label = (style.half-edge-label-style)(edge.at(side + "-half-edge") + (side: side, edge: edge))
        assert.eq(label.preferred-side, "left", message: side + " label")
      }
      ()
    },
  ),
))
#assert.eq(
  physics.half-edge-label-style(
    (hedge: 0, side: "sink", edge: (particle: "a")),
    show-tensor-indices: true,
    half-edge-label-offset: 0.5,
  ),
  (offset: 0.5, leader-color: physics.palette.half-edge),
)

// A draw-level half-edge style patch composes with the physics placement
// stored in the graph style instead of replacing it.
#context render((
  data-path: "gamma-half-edge.dot",
  options: (show-half-edge-ids: true, momentum-arrows: true),
  layouts: ((steps: 0, label-steps: 0),),
  draw: (
    title: none,
    half-edge-label-style: half-edge => (padding: 0.05, fill: if half-edge.side == "sink" { white }),
    draw-after: (g, _) => {
      let style = graph.info(g).data.at("linnest-style").at("half-edge-label-style")
      for (side, fill) in (("source", none), ("sink", white)) {
        let resolved = style((hedge: 0, side: side, edge: gluon))
        assert.eq(resolved.padding, 0.05)
        assert.eq(resolved.fill, fill)
        assert(calc.abs(resolved.offset - (physics.coil.pattern-amplitude + 0.26)) < 1e-9)
        assert.eq(resolved.preferred-side, "right")
      }
      ()
    },
  ),
))

// A vertical gluon keeps each half-edge label's measured box off its coil,
// with and without momentum arrows. Probes record the placed label boxes and
// the node centres in page coordinates; the canvas unit is fixed at 1cm.
#let probe-label(half-edge) = {
  let body = physics.half-edge-label(half-edge, show-half-edge-ids: true, show-tensor-indices: true)
  if body == none { return none }
  box(context {
    [#metadata((pos: here().position(), size: measure(body))) <gamma-vertical-label>]
    body
  })
}
#let probe-node(node) = box(width: 0pt, height: 0pt, context [
  #metadata(here().position()) <gamma-vertical-node>
])
#for momentum in (false, true) {
  context render((
    data-path: "gamma-half-edge-vertical.dot",
    options: (show-half-edge-ids: true, show-tensor-indices: true, momentum-arrows: momentum),
    style: (half-edge-label: probe-label, node-label: probe-node),
    layouts: ((steps: 0, label-steps: 0),),
    draw: (unit: 1cm, title: none),
  ))
}
#context {
  let labels = query(<gamma-vertical-label>).map(it => it.value)
  let nodes = query(<gamma-vertical-node>).map(it => it.value)
  assert.eq(labels.len(), 4)
  assert.eq(nodes.len(), 4)
  for (index, label) in labels.enumerate() {
    let (a, b) = nodes.slice(2 * calc.div-euclid(index, 2), count: 2)
    assert(calc.abs(a.x - b.x) < 0.01pt, message: "the gluon is vertical")
    // The coil's transverse extent plus half its stroke.
    let band = physics.coil.pattern-amplitude * 1cm + physics.massless / 2
    let left = label.pos.x
    let right = left + label.size.width
    assert(
      right < a.x - band or left > a.x + band,
      message: "half-edge label " + str(index) + " crosses the coil: " + repr((left, right, a.x, band)),
    )
    // The label stays beside its own half, between the two vertices.
    let top = label.pos.y
    assert(top > calc.min(a.y, b.y) - label.size.height and top < calc.max(a.y, b.y))
  }
}

// Observe rendered math after layout. Half-edge IDs work without node IDs,
// tensor indices work without half-edge IDs, and debug overrides still apply.
#let modes = (
  plain: (options: (:), draw: (:)),
  ids: (options: (show-half-edge-ids: true), draw: (:)),
  indices: (options: (show-tensor-indices: true), draw: (:)),
  both: (options: (show-half-edge-ids: true, show-tensor-indices: true), draw: (:)),
  // An explicit `none` inherits the physics callback, as `draw` documents.
  inherit: (
    options: (show-half-edge-ids: true, show-tensor-indices: true),
    draw: (half-edge-label: none),
  ),
  momentum: (
    options: (show-half-edge-ids: true, show-tensor-indices: true, momentum-arrows: true),
    draw: (:),
  ),
  debug: (options: (debug: true), draw: (:)),
  override: (options: (debug: true, show-tensor-indices: true), draw: (show-half-edge-ids: false)),
)
#for (mode, config) in modes {
  show math.attach: it => {
    [#metadata((mode, repr(it.base), repr(it.b))) <gamma-half-edge-id>]
    it
  }
  // The graph index style subscripts every tensor index with its half-edge.
  context render((
    data-path: "gamma-half-edge.dot",
    options: config.options + (index-style: "graph"),
    layouts: ((steps: 0, label-steps: 0),),
    draw: config.draw,
  ))
}
#context {
  let found = query(<gamma-half-edge-id>).map(it => it.value)
  let of(mode, base) = found
    .filter(it => it.at(0) == mode and it.at(1) == base)
    .map(it => it.at(2))
    .sorted()
  // Half-edge IDs and graph-style indices both subscript the half-edge number.
  let hedge(id) = "[" + str(id) + "]"
  let hedges = range(6).map(hedge)
  // Gluon a -> b (h0, h1), photon b -> c (h2, h3), outgoing scalar (h4) and
  // the incoming quark's sink at a (h5): Lorentz indices print as mu, adjoint
  // and bispinor ones as a, and antifundamental ones as an unbarred i.
  let indices = (
    "styled(child: [μ], ..)": range(4).map(hedge),
    "[a]": (0, 1, 5).map(hedge),
    "[i]": (hedge(5),),
  )
  for mode in modes.keys() {
    assert.eq(of(mode, "[n]"), if mode in ("debug", "override") { ("[0]", "[1]", "[2]") } else { () }, message: mode)
    assert.eq(
      of(mode, "[h]"),
      if mode in ("ids", "both", "inherit", "momentum", "debug") { hedges } else { () },
      message: mode,
    )
    for (base, expected) in indices {
      assert.eq(
        of(mode, base),
        if mode in ("indices", "both", "inherit", "momentum", "override") { expected } else { () },
        message: mode + " " + base,
      )
    }
  }
}

// With identity targets, each half-edge label's text links to the matching
// half-edge identity, as in native SVG.
#{
  show link: it => {
    show math.attach: label => {
      if repr(label.base) == "[h]" {
        [#metadata((dest: it.dest, hedge: repr(label.b))) <gamma-linked-half-edge>]
      }
      label
    }
    it
  }
  context render((
    data-path: "gamma-half-edge.dot",
    options: (show-half-edge-ids: true),
    layouts: ((steps: 0, label-steps: 0),),
    draw: (title: none, identity-targets: true),
  ))
}
#context {
  let linked = query(<gamma-linked-half-edge>).map(it => it.value)
  assert.eq(linked.map(it => it.hedge).sorted(), ("[0]", "[1]", "[2]", "[3]", "[4]", "[5]"))
  for entry in linked {
    let id = entry.hedge.trim("[", at: start).trim("]", at: end)
    assert(
      type(entry.dest) == str and entry.dest.starts-with("#linnet-halfedge-" + id + "?"),
      message: repr(entry),
    )
  }
}

// Identity links name the half-edge IDs the physics labels display: endpoint
// `diagram-hedge` data first, then inspection identities, then the `origin` of
// an opened cut, then the drawn half-edge.
#let displayed-ids(g) = {
  let ids = ()
  for edge in graph.edges(g) {
    for side in ("source", "sink") {
      if edge.at(side) != none {
        ids.push(str(physics.half-edge-id(edge.at(side) + (side: side, edge: edge))))
      }
    }
  }
  ids.sorted()
}
#let native-identities = graph.build({
  graph.node(<a>)
  graph.node(<b>)
  graph.node(<c>)
  graph.edge(
    graph.source(<a>, diagram-hedge: 12),
    graph.sink(<b>, diagram-hedge: 13),
    particle: "g",
    inspection: (source-hedge: 98, sink-hedge: 99),
  )
  graph.edge(
    graph.source(<b>),
    graph.sink(<c>),
    particle: "a",
    inspection: (source-hedge: 21, sink-hedge: 22),
  )
})
#assert.eq(displayed-ids(native-identities), ("12", "13", "21", "22"))
// A cut winding twice through a gluon opens a middle fragment whose new
// half-edges keep the IDs of the half-edges they copy as their `origin`.
#let wound = graph.build({
  graph.node(<a>)
  graph.node(<b>)
  graph.edge(graph.source(<a>), graph.sink(<b>), particle: "g")
  graph.edge(graph.source(<a>), graph.sink(<b>), particle: "a")
})
#let wound-side(hedge) = subgraph.with-data(
  wound,
  subgraph.select(wound, hedges: (hedge,)),
  hedge: (winding: 2),
)
#let opened-identities = {
  let gluon = graph.edges(wound).first()
  graph.cut(wound, left: wound-side(gluon.source.hedge), right: wound-side(gluon.sink.hedge))
}
#assert(graph.edges(opened-identities).any(edge => ("source", "sink").any(side => {
  let half = edge.at(side)
  half != none and half.origin not in (none, half.hedge)
})))
#let identity-cases = (
  native: (graph: native-identities, mode: "generic"),
  opened: (graph: opened-identities, mode: "generic"),
)
#for (case, entry) in identity-cases {
  show link: it => {
    show math.attach: label => {
      if repr(label.base) == "[h]" {
        [#metadata((case: case, dest: it.dest, hedge: repr(label.b))) <gamma-identity-link>]
      }
      label
    }
    it
  }
  context render(
    (
      options: (show-half-edge-ids: true, mode: entry.mode),
      draw: (title: none, identity-targets: true),
    ),
    input: entry.graph,
  )
}
#context {
  let links = query(<gamma-identity-link>).map(it => it.value)
  for (case, entry) in identity-cases {
    let linked = links.filter(it => it.case == case)
    let shown = linked.map(it => it.hedge.trim("[", at: start).trim("]", at: end))
    assert.eq(shown.sorted(), displayed-ids(entry.graph), message: case)
    for (link, id) in linked.zip(shown) {
      assert(
        type(link.dest) == str and link.dest.starts-with("#linnet-halfedge-" + id + "?"),
        message: repr(link),
      )
      let details = json(bytes(link.dest.split("?").slice(1).join("?")))
      assert.eq(str(details.at("half-edge")), id, message: repr(link))
    }
  }
}

// An elliptical `node-radius` sizes the label obstacles of its vertices along
// each axis instead of aborting the obstacle search. Vertices without a
// layout measurement take their extent from the radius alone.
#let placed = graph.build({
  graph.node(<a>, pos: graph.pos(x: 0, y: 0))
  graph.node(<b>, pos: graph.pos(x: 4, y: 0))
  graph.edge(graph.source(<a>), graph.sink(<b>))
})
#draw(placed, node-radius: (0.2, 0.4), show-half-edge-ids: true, title: none)
// Like its ordinary label, a hidden edge (`style: none`) shows no half-edge
// labels and no identity links; the visible edge keeps both of its own (each
// link recurs once per measured label placement).
#let partly-hidden = graph.build({
  graph.node(<a>, pos: graph.pos(x: 0, y: 0))
  graph.node(<b>, pos: graph.pos(x: 4, y: 0))
  graph.node(<c>, pos: graph.pos(x: 0, y: 3))
  graph.node(<d>, pos: graph.pos(x: 4, y: 3))
  graph.edge(graph.source(<a>), graph.sink(<b>), label: "shown")
  graph.edge(graph.source(<c>), graph.sink(<d>), label: "hidden", style: none)
})
#{
  show link: it => [#metadata(it.dest) <hidden-edge-link>#it]
  show math.attach: it => {
    if repr(it.base) == "[h]" {
      [#metadata(repr(it.b).trim("[", at: start).trim("]", at: end)) <hidden-edge-label>]
    }
    it
  }
  draw(partly-hidden, show-half-edge-ids: true, identity-targets: true, title: none)
}
#context {
  let (visible, hidden) = graph.edges(partly-hidden)
  let ids(edge) = (str(edge.source.hedge), str(edge.sink.hedge))
  assert.eq(query(<hidden-edge-label>).map(it => it.value).sorted(), ids(visible))
  let half-links = query(<hidden-edge-link>)
    .map(it => it.value)
    .filter(dest => type(dest) == str and dest.starts-with("#linnet-halfedge-"))
    .map(dest => dest.split("?").first().trim("#linnet-halfedge-", at: start))
  assert.eq(half-links.sorted().dedup(), ids(visible))
  let hidden-edge = "#linnet-edge-" + str(hidden.edge) + "?"
  assert(
    query(<hidden-edge-link>).all(it => type(it.value) != str or not it.value.starts-with(hidden-edge)),
  )
}
#assert.eq(draw-impl._radius-diameters((0.2, 0.4)), (0.4, 0.8))
#assert.eq(draw-impl._radius-diameters(0.3), (0.6, 0.6))

// An explicit anchor sits at the arc-length `position` of its half, as the
// automatic placement measures it, however unevenly the half is segmented.
#let unequal = (curve.line-segment((0, 0), (1, 0)), curve.line-segment((1, 0), (10, 0)))
#for (position, x) in ((0.05, 0.5), (0.5, 5), (0.9, 9)) {
  let point = draw-impl._half-edge-label-pos(unequal, position, 1, none, 0.25, 0.001)
  assert(
    calc.abs(point.at(0) - x) < 1e-3 and calc.abs(point.at(1) - 0.25) < 1e-3,
    message: repr((position, point)),
  )
}
#context render((
  data-path: "gamma-half-edge.dot",
  options: (show-half-edge-ids: true),
  layouts: ((steps: 0, label-steps: 0),),
  draw: (title: none, half-edge-label-style: (anchor: "south", position: 0.3)),
))

// A half-edge label prefers a quarter of its half from the vertex, slides in
// `[0.14, 0.85]` of the half, mirrored on a sink half, and clears it by `0.26`,
// with a leader in the half-edge ink unless `leader: false`. Leader keys never
// reach the label. It is set in `0.60em`, 5.4pt at 9pt as native SVG's
// `mathsize="60%"`, and steps out by about a half, one and one and a half
// label heights.
#let source-placement = draw-impl._half-edge-label-placement((:), true)
#assert.eq(source-placement.position, 0.25)
#assert.eq(source-placement.range, (0.14, 0.85))
#assert.eq(source-placement.offset, 0.26)
#assert.eq(source-placement.leader, rgb("#6d597a"))
#let sink-placement = draw-impl._half-edge-label-placement((leader-color: red, fill: white), false)
#assert.eq(sink-placement.position, 0.75)
#assert(
  calc.abs(sink-placement.range.at(0) - 0.15) < 1e-9 and sink-placement.range.at(1) == 0.86,
  message: repr(sink-placement.range),
)
#assert.eq(sink-placement.leader, red)
#assert.eq(sink-placement.style, (padding: 0, fill: white))
#assert.eq(draw-impl._half-edge-label-placement((leader: false, leader-color: red), true).leader, none)
#assert.eq(draw-impl._half-edge-label-placement((leader: true), true).leader, rgb("#6d597a"))
#assert.eq(draw-impl._half-edge-label-size, 0.60em)
#assert.eq(
  source-placement.gap-tiers,
  (
    (extra: 0.22, bias: 0.10),
    (extra: 0.45, bias: 0.25),
    (extra: 0.70, bias: 0.50),
    (extra: 1.15, bias: 0.80),
    (extra: 1.60, bias: 1.00),
    (extra: 2.10, bias: 1.30),
  ),
)

// The placement carries its leader. A movable label's leader starts at the
// chosen candidate's own `anchor`, its point on the half in canvas
// coordinates, which the search also scores; a fixed label carries its canvas
// anchor: its point on its half at `position`, or on its untrimmed chord
// without segments. The painted leader is a dot at the anchor and a hairline
// toward the label center that ends on the box padded by `0.08`, or the dot
// alone when the anchor nearly touches that box.
#cetz.canvas(length: 1cm, {
  cetz.draw.get-ctx(ctx => {
    let element(style, segments, ..options) = draw-impl._half-edge-label-element(
      ctx, [h], segments, draw-impl._half-edge-label-placement(style, true), (0, 1), (:), ..options,
    )
    let canvas(x, y) = cetz.matrix.mul4x4-vec3(ctx.transform, (x, y, 0)).slice(0, 2)
    let near-point(a, b) = calc.abs(a.at(0) - b.at(0)) < 1e-3 and calc.abs(a.at(1) - b.at(1)) < 1e-3
    let movable = element((:), unequal)
    assert.eq(movable.leader, (color: rgb("#6d597a"), anchor: none))
    let anchored = element((anchor: "south"), unequal).leader
    assert(near-point(anchored.anchor, canvas(2.5, 0)), message: repr(anchored))
    assert(near-point(element((:), (), fallback-anchor: (7, 3)).leader.anchor, canvas(7, 3)))
    assert(not element((leader: false), unequal).keys().contains("leader"))
    assert(not element((:), ()).keys().contains("leader"))

    let painted(anchor, bounds, color: red) = cetz.process.many(
      ctx,
      draw-impl._half-edge-leader-elements(ctx, (color: color, anchor: anchor), (bounds: bounds)),
      compute-bounds: false,
    ).drawables
    let (ax, ay) = canvas(0, 0)
    let box = (left: ax + 1, right: ax + 2, bottom: ay - 0.25, top: ay + 0.25)
    let (line, dot) = painted((ax, ay), box)
    let ((origin, _, commands),) = line.segments
    assert.eq(origin.map(v => calc.round(v, digits: 9)), (ax, ay, 0).map(v => calc.round(v, digits: 9)))
    let ((kind, end),) = commands
    assert.eq(kind, "l")
    assert(calc.abs(end.at(0) - (ax + 0.92)) < 1e-9 and calc.abs(end.at(1) - ay) < 1e-9, message: repr(end))
    assert.eq(line.stroke.paint, red.transparentize(35%))
    assert.eq(line.stroke.thickness, 0.55pt)
    assert.eq(line.stroke.cap, "round")
    assert.eq(dot.fill, red)
    assert.eq(dot.stroke.paint, rgb("#ffffff"))
    assert.eq(dot.stroke.thickness, 0.45pt)
    // Within `0.04` of the way to the padded box, only the dot remains.
    let near = (left: ax + 0.081, right: ax + 1.081, bottom: ay - 0.25, top: ay + 0.25)
    assert.eq(painted((ax, ay), near).len(), 1)
    // A gradient leader, which cannot fade, paints its hairline as is.
    let (line, dot) = painted((ax, ay), box, color: rainbow)
    assert.eq(repr(line.stroke.paint), repr(rainbow))
    assert.eq(repr(dot.fill), repr(rainbow))

    // Beside a straight horizontal or vertical half, a label at the default
    // offset leaves a hairline of that offset less the pad: at Linnest's
    // 13.5pt drawing unit, 2.43pt, well past the dot and its halo.
    let offset = draw-impl._half-edge-label-placement((:), true).offset
    let style = draw-impl._half-edge-leader
    let unit = 13.5pt
    for (nx, ny) in ((0, 1), (0, -1), (1, 0), (-1, 0)) {
      let (cx, cy) = (ax + nx * (offset + 0.5), ay + ny * (offset + 0.5))
      let beside = (left: cx - 0.5, right: cx + 0.5, bottom: cy - 0.5, top: cy + 0.5)
      let (line, _) = painted((ax, ay), beside)
      let ((_, _, ((_, end),)),) = line.segments
      let length = calc.sqrt(calc.pow(end.at(0) - ax, 2) + calc.pow(end.at(1) - ay, 2))
      assert(calc.abs(length - (offset - style.pad)) < 1e-9, message: repr(length))
      assert(calc.abs(length * unit - 2.43pt) < 1e-6pt, message: repr(length * unit))
      assert(
        length * unit - (style.radius + style.halo / 2) > 1.0pt,
        message: "a " + repr(length * unit) + " hairline hides under its dot",
      )
    }
    ()
  })
})

// A leader dot keeps the native SVG's physical `1.15pt` radius, like its
// `0.55pt` hairline and `0.45pt` halo, at the physics drawings' 13.5pt
// drawing unit (`unit: 1.5` at 9pt text) and at twice that (`unit: 3.0`).
#assert.eq(draw-impl._half-edge-leader.radius, 1.15pt)
#for unit in (13.5pt, 27pt) {
  cetz.canvas(length: unit, {
    cetz.draw.get-ctx(ctx => {
      let drawables = cetz.process.many(
        ctx,
        draw-impl._half-edge-leader-elements(
          ctx,
          (color: red, path: none, anchor: (0, 0), accuracy: 0.001),
          (at: 0, bounds: (left: 1, right: 2, bottom: -0.25, top: 0.25)),
        ),
        compute-bounds: false,
      ).drawables
      let (line, dot) = drawables
      assert.eq(line.stroke.thickness, 0.55pt)
      assert.eq(dot.stroke.thickness, 0.45pt)
      // The dot's Bézier outline spans its diameter on both axes.
      let points = ()
      for (origin, _, commands) in dot.segments {
        points.push(origin)
        for command in commands { points += command.slice(1) }
      }
      for axis in (0, 1) {
        let values = points.map(point => point.at(axis))
        let radius = (calc.max(..values) - calc.min(..values)) / 2 * unit
        assert(
          calc.abs(radius - 1.15pt) < 1e-6pt,
          message: "a leader dot of radius " + repr(radius) + " at a " + repr(unit) + " unit",
        )
      }
    })
  })
}

// Gradient label fills and gradient leader colors render: a gradient label
// fill leaves its leaders in the half-edge ink, and an explicit gradient
// `leader-color` paints them unfaded.
#context render(
  (
    data-path: "gamma-half-edge.dot",
    options: (show-half-edge-ids: true, half-edge-label-fill: rainbow),
    layouts: ((steps: 0, label-steps: 0),),
    draw: (title: none),
  ),
)
#context render(
  (
    data-path: "gamma-half-edge.dot",
    options: (show-half-edge-ids: true),
    layouts: ((steps: 0, label-steps: 0),),
    draw: (title: none, half-edge-label-style: (leader-color: rainbow)),
  ),
)

// Brace-prefixed DOT values that are not JSON objects render as plain
// statements: a port `source="{port}"` with tensor indices on, and an
// `external` value that is no FeynKit leg record.
#context render(
  (
    options: (show-half-edge-ids: true, show-tensor-indices: true),
    layouts: ((steps: 0, label-steps: 0),),
    draw: (title: none),
  ),
  input: ```dot
  digraph {
    a [pos="0,0!"]; b [pos="4,0!"];
    a -> b [particle=g, source="{port}", sink="{\"indices\": [\"lorentz\"]"];
    b -> a [particle=g, external="{leg}"];
  }
  ```.text,
)
