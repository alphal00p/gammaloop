#import "../../shared.typ": callout

#let linnest-version = toml("/crates/linnest/typst/typst.toml").package.version

#let quickstart-typst = [
= Using Linnet from Typst

Let's draw two nodes and label the edge between them with a momentum $p$.
We'll use Linnest, which brings Linnet's graph model, layout algorithms, and
drawing styles into Typst through a bundled WebAssembly plugin.

== Create the document

You'll need Typst `0.15.0` or newer. Once version #raw(linnest-version) is available
on Typst Universe, start a new file called `linnest-quickstart.typ` with this import.

#raw(
  "#import \"@preview/linnest:" + linnest-version + "\": draw, graph, layout",
  lang: "typ",
  block: true,
)

The first time you compile the file, Typst downloads Linnest, its WebAssembly plugins,
and Kurvst, the package that draws the curves. If this version hasn't reached Typst
Universe yet, for example just after a version bump on `main`, follow _Use a GammaLoop
checkout instead_ below.

Now add the two nodes below the import. To join them, give `graph.edge` a source
at `<left>` and a sink at `<right>`.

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

Notice that `<propagator>` gives the edge a name, while `label` gives it the text
you'll see. We use `graph.style` inside `context` so Linnest can measure the label
in your document's text style before placing it.

#callout("Try another label", [
  Click the example and change `$p$` to `$p - k$`. Press Play or Ctrl/Cmd+Enter to
  see the result in your browser. The import is already in place. Press Reset to
  restore the example, or open the #link("playground/")[Linnet playground] to
  edit a DOT graph and watch its layout change.
])

To make a PDF, compile your file from the command line.

// docs-example: syntax
```sh
typst compile linnest-quickstart.typ
```

You should see two labeled nodes with $p$ on the edge between them. Since we built
`g` separately, you can also query it or select a subgraph before you call `layout`
and `draw`.

#callout("Use a GammaLoop checkout instead", [
  Save the file in the repository root, replace the package path in the import with
  `"crates/linnest/typst/src/lib.typ"`, and run `typst compile --root . linnest-quickstart.typ`.
  Keep both `crates/linnest/typst/` and `crates/kurvst/typst/` intact so the sources can
  load the `.wasm` plugins alongside them.
])

Next, try parsing DOT, styling your graph, or drawing a subgraph in the
#link("guides/linnest/")[Linnest guide]. The #link("reference/typst/")[Typst API reference]
covers graph construction, layout, drawing, subgraphs, and composing application templates.
]
