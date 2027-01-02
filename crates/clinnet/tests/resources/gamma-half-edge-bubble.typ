#import "@preview/cetz:0.5.1" as cetz
#import "crates/linnest/typst/src/lib.typ": curve, graph
#import "crates/linnest/typst/src/draw.typ" as drawing
#import "crates/linnest/typst/src/render/layout.typ" as renderer
#import "gamma-physics-edge-style.typ" as physics
#import "gamma-layout-core.typ": bind-render
#set page(width: auto, height: auto)

// A quark-gluon bubble with combined half-edge labels and momentum arrows at
// default internal spacing: automatic placement prefers the side opposite each arrow
// but may cross or step out, so no half-edge label may overlap another, a
// vertex, or a painted edge. Probes record the placed label boxes and points
// sampled along each edge centreline in page coordinates (unit 1cm).
#let render = bind-render(
  graph: graph,
  renderer: renderer,
  physics: physics,
  edge-style: (default-edge: physics.default-edge, map: physics.default-map),
)
#let bubble = ```dot
digraph {
  ext0 [style=invis]; ext1 [style=invis];
  ext0 -> a [particle=q];
  a -> b [particle=q];
  b -> a [particle=g];
  b -> ext1 [particle=q];
}
```.text
#let node-radius = 0.3
#let probe-label(mode, half-edge) = {
  let body = physics.half-edge-label(half-edge, show-half-edge-ids: true, show-tensor-indices: true)
  if body == none { return none }
  box(context {
    [#metadata((mode: mode, hedge: half-edge.hedge, pos: here().position(), size: measure(body))) <bubble-label>]
    body
  })
}
#let probe(value) = box(width: 0pt, height: 0pt, context [
  #metadata(value + (pos: here().position())) <bubble-carrier>
])
// Vertices are discs; edges are their centreline thickened by half the
// stroke plus, for the gluon, the coil amplitude.
#let sample-carriers(mode, g) = {
  let nodes = graph.nodes(g)
  let probes = nodes.map(node => cetz.draw.content(
    node.pos,
    probe((mode: mode, radius: node-radius * 1cm)),
  ))
  for edge in graph.edges(g) {
    if edge.source == none or edge.sink == none { continue }
    let amplitude = if edge.statements.particle == "g" { physics.coil.pattern-amplitude } else { 0 }
    let path = drawing.edge-halves(edge, nodes).curve
    let total = curve.length(path)
    let count = calc.ceil(total / 0.02)
    for frame in curve.frames(path, range(count + 1).map(i => total * i / count)) {
      probes.push(cetz.draw.content(
        frame.point,
        probe((mode: mode, radius: amplitude * 1cm + physics.massless / 2)),
      ))
    }
  }
  probes
}
// Half-edge labels stay on the half nearer their vertex. Longer external legs
// leave that half room for a label beside the leg's own label and arrow.
#let labels = (
  show-half-edge-ids: true,
  show-tensor-indices: true,
  momentum-arrows: true,
  external-length: 2.4,
)
#let modes = (
  momentum: labels,
  indexed: labels + (show-edge-index: true, show-node-index: true),
)
#for (mode, options) in modes {
  context render(
    (
      options: options,
      style: (half-edge-label: probe-label.with(mode)),
      layouts: ((solver: (seed: 42),),),
      draw: (
        unit: 1cm,
        title: none,
        node-radius: node-radius,
        draw-after: (g, _) => sample-carriers(mode, g),
      ),
    ),
    input: bubble,
  )
}
#context {
  let found = query(<bubble-label>).map(it => it.value)
  let carriers = query(<bubble-carrier>).map(it => it.value)
  for mode in modes.keys() {
    let boxes = found.filter(it => it.mode == mode)
    // Two internal edges and two external legs: six labelled half-edges.
    assert.eq(boxes.len(), 6, message: mode)
    for (index, a) in boxes.enumerate() {
      for b in boxes.slice(index + 1) {
        let width = calc.min(a.pos.x + a.size.width, b.pos.x + b.size.width) - calc.max(a.pos.x, b.pos.x)
        let height = calc.min(a.pos.y + a.size.height, b.pos.y + b.size.height) - calc.max(a.pos.y, b.pos.y)
        assert(
          width <= 0pt or height <= 0pt,
          message: mode + ": half-edge labels " + repr((a.hedge, b.hedge)) + " overlap by " + repr((width, height)),
        )
      }
      for carrier in carriers.filter(it => it.mode == mode) {
        let dx = calc.max(a.pos.x - carrier.pos.x, 0pt, carrier.pos.x - a.pos.x - a.size.width)
        let dy = calc.max(a.pos.y - carrier.pos.y, 0pt, carrier.pos.y - a.pos.y - a.size.height)
        assert(
          calc.pow(dx / 1pt, 2) + calc.pow(dy / 1pt, 2) >= calc.pow(carrier.radius.to-absolute() / 1pt, 2),
          message: mode + ": half-edge label " + str(a.hedge) + " covers a carrier at " + repr(carrier.pos),
        )
      }
    }
  }
}
