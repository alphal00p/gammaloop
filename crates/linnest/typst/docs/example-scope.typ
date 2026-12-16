// The same bindings drive Tidy previews and standalone documentation cells.
#import "../src/lib.typ": curve, draw, graph, layout, layouts, legend, overlays, subgraph
#let options = layouts.options

#let api-link(prefix, name, display: none) = {
  raw(if display == none { name } else { display }, lang: none)
}

#let scope = (
  api-link: api-link,
  curve: curve,
  draw: draw,
  graph: graph,
  layout: layout,
  legend: legend,
  options: options,
  overlays: overlays,
  subgraph: subgraph,
)
