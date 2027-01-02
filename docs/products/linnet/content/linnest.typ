#import "../../shared.typ": boundary, callout
#import "/crates/linnest/typst/docs/manual.typ": linnest-guide

#let linnest = [
= Build and draw with Linnest

Linnest renders half-edge graphs in Typst from DOT or native Typst input.
This guide covers graph construction, layout, and styling individual
half-edges. The #link("reference/typst/")[Typst API reference] documents
each function and its options.

#boundary("Linnet and Linnest", [
  Linnet provides graph data structures and algorithms for Rust and Python
  applications. Linnest exposes the graph model, DOT parser, layout algorithms,
  and selected queries in Typst through WebAssembly. Drawing styles are
  defined in Typst.
])

#callout("Live examples", [
  Click the code to edit it, then press Play or Ctrl/Cmd+Enter to compile
  in the browser. Reset restores the original code and drawing.

  Each example includes the imports listed under _Choose an import path_.
  The #link("playground/")[Linnet playground] also supports direct DOT
  editing with a live layout preview.
])

#linnest-guide

== API reference

The #link("reference/typst/graph/")[graph module] covers topology, data, and
queries. The #link("reference/typst/layout/")[layout functions] compute positions
and the #link("reference/typst/drawing/")[drawing functions] render the result
with CeTZ. Separate reference pages cover subgraphs and domain-specific templates.
]
