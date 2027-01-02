#import "../../shared.typ": callout

#let linnest-version = toml("/crates/linnest/typst/typst.toml").package.version

#let quickstart-typst = [
= Using Linnet from Typst

Linnest provides Linnet's graph model and layout algorithms in Typst
through a bundled WebAssembly plugin. This example draws a propagator
with momentum $p$ between two labeled vertices.

== Create the document

Linnest requires Typst `0.15.0` or later. If version #raw(linnest-version)
is available on Typst Universe, start `linnest-quickstart.typ` with the
following import.

#raw(
  "#import \"@preview/linnest:" + linnest-version + "\": draw, graph, layout",
  lang: "typ",
  block: true,
)

On first compilation, Typst downloads Linnest, its WebAssembly plugins,
and Kurvst for curve rendering. If this version is awaiting publication
on Typst Universe, use the instructions under _Local GammaLoop checkout_
below.

== Define the graph

Add the following definition after the import. The edge name
`<propagator>` identifies the edge in queries, while `label` specifies
its visible content.

// docs-example: syntax linnet-typst-quickstart
```typ
#let g = graph.build({
  graph.node(<left>, label: [left])
  graph.node(<right>, label: [right])
  graph.edge(
    graph.source(<left>),
    <propagator>,
    graph.sink(<right>),
    label: [$p$],
  )
})

#context {
  let g = graph.style(g, edge-label: edge => edge.label)
  draw(layout(g))
}
```

Calling `graph.style` inside `context` measures the label in the document's
text style before layout. The original graph `g` remains available for
queries and subgraph selection.

#callout("Live example", [
  The editor includes the import. Edit the code and press Play or
  Ctrl/Cmd+Enter to recompile. Reset restores the original example.
  The #link("playground/")[Linnet playground] accepts DOT input and
  displays the resulting layout.
])

== Compile the PDF

// docs-example: syntax
```sh
typst compile linnest-quickstart.typ
```

#callout("Local GammaLoop checkout", [
  Save the file in the repository root and replace the package path in
  the import with `"crates/linnest/typst/src/lib.typ"`. Compile with
  `typst compile --root . linnest-quickstart.typ`. Keep both
  `crates/linnest/typst/` and `crates/kurvst/typst/` intact so the source
  files can load the adjacent `.wasm` plugins.
])

The #link("guides/linnest/")[Linnest guide] covers DOT input, styling,
and subgraph selection. The #link("reference/typst/")[Typst API reference]
documents graph construction, layout, drawing, subgraphs, and application
templates.
]
