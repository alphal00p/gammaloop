// The same bindings drive the manual's evaluated examples and the standalone
// documentation cells, which import this module as their prelude.
#import "@preview/cetz:0.5.1" as cetz
#import "../src/lib.typ": (
  curve, draw, edge-halves, graph, layout, layout-sequence, layouts, legend,
  overlays, subgraph, to-cetz-edge-halves,
)
#import graph: *
#let options = layouts.options

#let api-link(prefix, name, display: none) = {
  // Documentation comments name functions of other modules with this helper.
  raw(if display == none { name } else { display }, lang: none)
}

// The reference cells also execute the hidden >>> lines. Their sample
// graphs are separate from the public imports shown in the guide.
#import "reference-examples.typ" as samples
