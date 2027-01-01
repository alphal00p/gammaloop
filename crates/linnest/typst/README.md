# Linnest

Linnest builds, lays out, and draws half-edge graphs in Typst. It accepts DOT
or native Typst input and renders diagrams with CeTZ. The bundled WebAssembly
plugin runs the Rust library [`linnet`](https://crates.io/crates/linnet) inside Typst.

![Automatic layouts of an expression tree, a build pipeline, a half-edge nest with two eggs and a perched bird, a state machine, and a Feynman diagram](docs/showcase.png)

## Linnest, Fletcher, and CeTZ

[Fletcher](https://typst.app/universe/package/fletcher) places nodes on explicit
grids with hand-specified arrow bends for commutative diagrams and flowcharts.
Linnest borrows Fletcher's declarative `node` and `edge` syntax for
`graph.build`, taking a topology in Typst or Graphviz DOT (`graph.parse`) and
computing vertex coordinates and edge routes in its bundled Rust plugin.

Before rendering, Linnest supports cycle bases, spanning forests, half-edge
subgraph selections, and weighted directed cuts, then draws parallel curves,
crossing gaps, overlays, and Kurvst patterns. Because both Linnest and Fletcher
render through [CeTZ](https://typst.app/universe/package/cetz), diagrams from
both packages compose in the same document.

## Quickstart

### Import a DOT graph

```typ
#import "@preview/linnest:0.1.0": *

#let g = graph.parse("digraph { a -> b; b -> c; c -> a; c -> d }").first()
#draw(layout(g))
```

`graph.parse` accepts multiple DOT graphs and always returns an array.
For a single graph, `.first()` extracts the graph object. The positioned graph
returned by `layout` can be reused across drawings.

### Build a diagram in Typst

Native graph definitions accept Typst content, including mathematical labels.
In this one-loop diagram the internal lines carry momenta *k* and *p − k*.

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

An edge with a `source` and a `sink` connects two vertices. An external leg
has only a sink for incoming momentum or a source for outgoing momentum.

> **Wildcard imports**
>
> The wildcard import shadows Typst's built-in `layout` and `curve` functions.
> Import individual Linnest names to avoid conflicts.

## Features

| Module or function | Purpose |
| --- | --- |
| `graph` | Build, parse, inspect, cut, and join graphs |
| `layout` | Place nodes, edges, and labels |
| `draw` | Render positioned graphs with CeTZ and adjust label and arrow placement |
| `subgraph` | Select and annotate half-edges |
| `overlays` | Add cut curves, punctures, counterterms, and annulus embeddings |
| `legend` | Create legends from the diagram's styles |

## Layout algorithms

The `layout-algo` argument to `layout` selects the placement algorithm.

| Algorithm | Applications |
| --- | --- |
| `"force"` (default) | General graphs, pins, and partial layouts |
| `"impred"` | Diagrams with external legs and few crossings |
| `"anneal"`, `"stochastic-fire"` | Small graphs with persistent crossings |
| `"tree"` | Trees and selected spanning forests |
| `"dot"` | Directed acyclic graphs in ranked layers |
| `"stable-layered"` | Flowcharts whose input order matters |

For periodic graphs, `overlays.to-annulus` can map a laid-out strip
conformally onto an annulus.

## Documentation and examples

- [Linnest Typst guide](https://alphal00p.github.io/gammaloop/products/linnet/latest/guides/linnest/) with live examples
- [Typst API reference](https://alphal00p.github.io/gammaloop/products/linnet/latest/reference/typst/) for functions and parameters
- [PDF manual](docs/manual.pdf) with the guide and API reference, compiled from [`docs/manual.typ`](docs/manual.typ)
- [Complete Typst examples](examples/)

## Interactive SVG

HTML output links nodes, edges, and half-edges to their inspection data.
PDF, PNG, and standalone SVG omit these links by default. To enable them in
a standalone SVG, pass `linnest-identity-targets=true` at compile time.

```sh
typst compile --input linnest-identity-targets=true figure.typ figure.svg
```

For an individual diagram, `draw(g, identity-targets: true)` enables links
and `identity-targets: false` disables them.

## Compatibility and license

Linnest requires Typst 0.15.0 or later. Typst automatically downloads
[Kurvst](https://github.com/alphal00p/gammaloop/tree/main/crates/kurvst/typst)
for curve construction and decoration.

Linnest is available under the [MIT license](LICENSE). The bundled `ec-layout.wasm`
plugin for planar embeddings includes OGDF (GPL version 2 or 3) and other components.
See [`LICENSE.ec-layout`](LICENSE.ec-layout) for their terms.

Development takes place in [GammaLoop](https://github.com/alphal00p/gammaloop).
See the [contribution guide](https://github.com/alphal00p/gammaloop/blob/main/CONTRIBUTING.typ)
for Linnest and the standalone mirror.
