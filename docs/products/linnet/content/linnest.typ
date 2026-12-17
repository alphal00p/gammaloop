#import "../../shared.typ": boundary, callout
#import "/crates/linnest/typst/docs/manual.typ": linnest-guide

#let linnest = [
= Build and draw with Linnest

Linnest is the Typst and WebAssembly interface to Linnet's graph model, DOT parser,
layout algorithms, graph queries, and generic drawing styles. This guide follows one graph
from construction through layout and drawing; the separate
#link("reference/typst/")[Typst API reference] carries the supported symbol inventory.

#boundary("Choose the interface deliberately", [
  Use Linnet's Rust or Python interfaces for graph construction and algorithms in an
  application. Use Linnest when the graph, layout, or final drawing is owned by a Typst
  document.
])

#callout("Live examples", [
  The Typst examples on this page compile in your browser. Click a code block to edit it, press
  Play or Ctrl/Cmd+Enter to render it, and press Reset to restore the original source and figure.
  Each example runs after the prelude shown under _Choose an import path_. To edit a DOT graph
  and watch its layout update, open the #link("playground/")[Linnet playground].
])

#linnest-guide

== Continue into the API

Use the #link("reference/typst/graph/")[graph module] for construction and queries,
the #link("reference/typst/layout/")[layout functions] for placement, and the
#link("reference/typst/drawing/")[drawing functions] for CeTZ output. Domain-template
composition and subgraph objects have their own focused reference pages.
]
