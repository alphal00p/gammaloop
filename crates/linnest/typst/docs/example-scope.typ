// The same bindings drive the manual's evaluated examples, Tidy previews, and
// standalone documentation cells, which import this module as their prelude.
#import "@preview/cetz:0.5.1" as cetz
#import "../src/lib.typ": (
  curve, draw, edge-halves, graph, layout, layout-sequence, layouts, legend,
  overlays, subgraph, to-cetz-edge-halves,
)
#import graph: *
#let options = layouts.options

#let api-link(prefix, name, display: none) = {
  raw(if display == none { name } else { display }, lang: none)
}

#let scope = (
  api-link: api-link,
  cetz: cetz,
  curve: curve,
  draw: draw,
  graph: graph,
  layout: layout,
  legend: legend,
  options: options,
  overlays: overlays,
  subgraph: subgraph,
)
