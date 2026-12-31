# Linnest

Build half-edge graphs or parse DOT, lay them out automatically, and draw them with CeTZ,
complete with cuts, overlays, and legends. The Rust
[`linnet`](https://crates.io/crates/linnet) graph library does the work inside Typst as a
WebAssembly plugin.

![Linnest graph layout, diagrams, and overlays](docs/showcase.png)

## Quickstart

Parse a DOT graph, lay it out, and draw it:

```typ
#import "@preview/linnest:0.1.0": *

#let g = graph.parse("digraph { a -> b; b -> c; c -> a; c -> d }").first()
#draw(layout(g))
```

Or build the graph from Typst values and style it. An edge with one endpoint is an external
leg:

```typ
#import "@preview/linnest:0.1.0": *
#import graph: build, edge, node, sink, source

#let g = build({
  node(<a>, label: [$a$])
  node(<b>, label: [$b$])
  edge(<in>, sink(<a>), label: [$p$])
  edge(source(<a>), <top>, sink(<b>), label: [$k$])
  edge(source(<a>), <bottom>, sink(<b>), label: [$p - k$])
  edge(source(<b>), <out>, label: [$p$])
})
#draw(
  layout(g, layout-algo: "impred"),
  unit: 1.5,
  edge-label: edge => edge.label,
  edge-style: (stroke: blue + 1pt),
)
```

The wildcard import also binds `layout` and `curve`, which replace Typst's own functions of
those names. Import only the names you need if your document uses both.

## Features

| Module or function | Use it to |
| --- | --- |
| `graph` | Build, parse, inspect, cut, and join graphs |
| `layout` | Place nodes, edges, and labels |
| `draw` | Render a graph with CeTZ, keeping labels and arrows clear of each other |
| `subgraph` | Select and annotate half-edges |
| `overlays` | Add cut curves, punctures, counterterms, and annulus embeddings |
| `legend` | Build diagram keys from the figure's own styles |

`layout(g, layout-algo: ..)` selects the algorithm:

| Algorithm | Choose it for |
| --- | --- |
| `"force"` (default) | General graphs, pins, and partial layouts |
| `"impred"` | Diagrams with external legs and few crossings |
| `"anneal"`, `"stochastic-fire"` | Small graphs that `"force"` leaves crossed |
| `"tree"` | Trees and selected spanning forests |
| `"dot"` | Directed acyclic graphs in ranked layers |
| `"stable-layered"` | Flowcharts whose input order matters |

## Documentation and examples

- [Linnest Typst guide](https://alphal00p.github.io/gammaloop/products/linnet/latest/guides/linnest/):
  concepts and workflow, with live examples
- [Linnest Typst API reference](https://alphal00p.github.io/gammaloop/products/linnet/latest/reference/typst/):
  every function and option
- [`docs/manual.pdf`](docs/manual.pdf): guide and reference in one file, from
  [`docs/manual.typ`](docs/manual.typ)
- [`examples/`](examples/): complete drawings to start from

## Interactive SVG

HTML output links nodes, edges, and half-edges to inspection data. PDF and PNG leave the
links out, and so does a standalone SVG unless you ask for them:

```sh
typst compile --input linnest-identity-targets=true figure.typ figure.svg
```

`draw(g, identity-targets: true)` or `false` sets this for one drawing.

## Compatibility and license

Linnest requires Typst 0.15.0 or newer. It draws curves with its sibling package
[Kurvst](https://github.com/alphal00p/gammaloop/tree/main/crates/kurvst/typst), which Typst
fetches automatically.

Linnest is available under the [MIT license](LICENSE). The bundled `ec-layout.wasm` planar
embedding plugin includes OGDF (GPL version 2 or 3) and other components; their terms are in
[`LICENSE.ec-layout`](LICENSE.ec-layout).

Linnest is developed in [GammaLoop](https://github.com/alphal00p/gammaloop), which also covers
the Clinnet renderer and the standalone mirror; see
[`CONTRIBUTING.typ`](https://github.com/alphal00p/gammaloop/blob/main/CONTRIBUTING.typ).
