#import "@preview/cetz:0.5.1" as cetz
#import "crates/linnest/typst/src/lib.typ": graph, overlays, subgraph
#import "crates/linnest/typst/src/render/layout.typ" as renderer
#import "gamma-physics-edge-style.typ" as physics
#import "gamma-layout-core.typ": bind-render
#set page(width: auto, height: auto)

// Opened cross-sections draw through two overlay routes: seam cuts on the flat
// strip (`overlays` bound, `show-seam-cuts` on) and the annulus embedding.
// Both must accept the half-edge draw options the shared layout forwards.
#let render = bind-render(
  graph: graph,
  subgraph: subgraph,
  overlays: overlays,
  renderer: renderer,
  physics: physics,
  edge-style: (default-edge: physics.default-edge, map: physics.default-map),
)
#let forward = ```dot
digraph {
  a; b;
  b -> a [id=0, particle="e-", is_cut=5];
  a -> b [id=1, particle="e-"];
  a -> b [id=2, particle="photon"];
}
```.text
// The graph index style subscripts every tensor index with its half-edge, and
// must reach both overlay routes as well.
#let labels = (show-half-edge-ids: true, show-tensor-indices: true, index-style: "graph")
// A draw-level title and half-edge style patch must reach both overlay routes.
#let base-draw = (title: none, half-edge-label-style: (padding: 0.02))
// A dictionary obstacle composes with the seam rays instead of being joined
// to their element array.
#let obstacle = (label-avoid: (boxes: ((left: 0, right: 1, bottom: 0, top: 1),)))
// FeynKit's highlighted drawing options, with identity targets, a dictionary
// obstacle, and a `draw`-style `(graph, bounds)` overlay callback.
#let highlight(mode) = obstacle + (
  subgraph: (
    (subgraph: g => subgraph.select(g, nodes: (0,)), edge-style: (stroke: red)),
  ),
  subgraph-edge-underlay: false,
  identity-targets: true,
  draw-after: (g, bounds) => {
    assert(graph.edges(g).len() > 0)
    assert(bounds.width > 0 and bounds.height > 0)
    cetz.draw.content((bounds.left, bounds.bottom), [#metadata(mode) <gamma-overlay-draw-after>])
  },
)
#let modes = (
  seam: (options: (mode: "cross-section", show-seam-cuts: true), draw: (:)),
  seam-momentum: (
    options: (mode: "cross-section", show-seam-cuts: true, momentum-arrows: true),
    draw: (:),
  ),
  seam-obstacle: (options: (mode: "cross-section", show-seam-cuts: true), draw: obstacle),
  annulus: (options: (mode: "cross-section", annulus: true), draw: (:)),
  annulus-dictionary: (
    options: (mode: "cross-section", annulus: (canonical: true, r-in: 0.8, r-out: 2.4)),
    draw: (:),
  ),
  // A single radius keeps the other inside it.
  annulus-outer: (
    options: (mode: "cross-section", annulus: (canonical: true, r-out: 2.0)),
    draw: (:),
  ),
  annulus-highlight: (
    options: (mode: "cross-section", annulus: true, momentum-arrows: true),
    draw: highlight("annulus-highlight"),
  ),
  // An annulus `draw-after` still receives the annulus `info`.
  annulus-info: (
    options: (
      mode: "cross-section",
      annulus: (
        canonical: true,
        draw-after: info => {
          assert(info.r-out > info.r-in)
          assert(info.drawn-bounds.width > 0)
          ()
        },
      ),
    ),
    draw: highlight("annulus-info"),
  ),
)
#for (mode, config) in modes {
  show math.attach: it => {
    [#metadata((mode, repr(it.base), repr(it.b))) <gamma-overlay-half-edge>]
    it
  }
  context render(
    (
      options: config.options + labels,
      layouts: ((solver: (seed: 42), labels: (steps: 2)),),
      draw: base-draw + config.draw,
    ),
    input: forward,
  )
}
#context {
  let found = query(<gamma-overlay-half-edge>).map(it => it.value)
  for mode in modes.keys() {
    let of(base) = found.filter(it => it.at(0) == mode and it.at(1) == base)
    // Two opened electron legs and two internal edges: six half-edges, each
    // with its ID; electrons carry bispinor indices and the photon a Lorentz
    // one, each printed as its palette symbol subscripted with the half-edge.
    assert.eq(of("[h]").len(), 6, message: mode)
    assert.eq(of("[a]").len(), 4, message: mode)
    assert.eq(of("styled(child: [μ], ..)").len(), 2, message: mode)
  }
  assert.eq(
    query(<gamma-overlay-draw-after>).map(it => it.value),
    ("annulus-highlight", "annulus-info"),
  )
}
