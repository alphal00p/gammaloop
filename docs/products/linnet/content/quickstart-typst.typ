#import "../../shared.typ": callout

#let linnest-version = toml("/crates/linnest/typst/typst.toml").package.version

#let quickstart-typst = [
= Using Linnet from Typst

Linnest brings Linnet's graph model, layout algorithms, and generic drawing styles into Typst
through a bundled WebAssembly plugin. This first document draws two nodes joined by one internal
edge.

== Create the document

Once version #raw(linnest-version) is published on Typst Universe, import Linnest at the top of a
new file, `linnest-quickstart.typ`:

#raw(
  "#import \"@preview/linnest:" + linnest-version + "\": draw, graph, layout",
  lang: "typ",
  block: true,
)

Typst `0.15.0` or newer is required. It downloads Linnest, with its WebAssembly plugins, and the
Kurvst package that Linnest draws with the first time you compile the document. If that version is
not yet merged into Typst Universe (for example right after a `main` release bump), use the
checkout import in _Use a GammaLoop checkout instead_ below.

Below the import, build the graph and draw it:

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

On this page the example is live, with the import already in place: click it to edit, press Play or
Ctrl/Cmd+Enter to render it in your browser, and press Reset to restore the original. To edit a DOT
graph and watch its layout update, open the #link("playground/")[Linnet playground].

Compile the file:

// docs-example: syntax
```sh
typst compile linnest-quickstart.typ
```

The PDF should contain two labeled nodes and one labeled edge. Construction, layout, and drawing
are separate stages: keep the graph value when you need queries or subgraphs before rendering it.

#callout("Use a GammaLoop checkout instead", [
  To draw with unpublished sources, save the file in the repository root, import
  `"crates/linnest/typst/src/lib.typ"` instead of the package, and compile with
  `typst compile --root . linnest-quickstart.typ`. Keep the `crates/linnest/typst/` and
  `crates/kurvst/typst/` directories complete: their sources load the `.wasm` plugins beside them.
])

Continue with the #link("guides/linnest/")[Linnest guide] for DOT parsing, explicit styling, and
subgraph drawing, then use the #link("reference/typst/")[Typst API reference] for graph, layout,
drawing, subgraph, and application-template composition.
]
