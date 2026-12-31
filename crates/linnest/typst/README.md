# Linnest

Linnest lets you draw graphs in Typst. Start with a DOT string or build a graph one
half-edge at a time. Linnest lays it out for you, and you can add labels, cuts,
overlays, and a legend to the CeTZ drawing.

The Rust library [`linnet`](https://crates.io/crates/linnet) runs right inside Typst
as a WebAssembly plugin.

![Linnest graph layout, diagrams, and overlays](docs/showcase.png)

## Quickstart

Let's draw a triangle with one more node attached to it.

```typ
#import "@preview/linnest:0.1.0": *

#let g = graph.parse("digraph { a -> b; b -> c; c -> a; c -> d }").first()
#draw(layout(g))
```

Why `.first()`? You can give `graph.parse` several DOT graphs at once, so even a single
graph comes back in an array. Here we pick the first graph, let `layout` place it, and
pass the result to `draw`.

Now let's build a diagram directly in Typst so we can use math for the labels.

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

Notice how the two edges between *a* and *b* make a loop. Each has a source and a sink.
The incoming and outgoing edges each have just one endpoint, giving us two external legs.

> The wildcard import brings `layout` and `curve` into scope. If you also use Typst's
> functions of the same names, import just the Linnest names you need.

## Features

| Module or function | Use it to |
| --- | --- |
| `graph` | Build, parse, inspect, cut, and join graphs |
| `layout` | Place nodes, edges, and labels |
| `draw` | Render a graph with CeTZ, keeping labels and arrows clear of each other |
| `subgraph` | Select and annotate half-edges |
| `overlays` | Add cut curves, punctures, counterterms, and annulus embeddings |
| `legend` | Build diagram keys from the figure's own styles |

You can try another layout on the same graph by changing `layout-algo` in
`layout(g, layout-algo: ..)`.

| Algorithm | Choose it for |
| --- | --- |
| `"force"` (default) | General graphs, pins, and partial layouts |
| `"impred"` | Diagrams with external legs and few crossings |
| `"anneal"`, `"stochastic-fire"` | Small graphs that `"force"` leaves crossed |
| `"tree"` | Trees and selected spanning forests |
| `"dot"` | Directed acyclic graphs in ranked layers |
| `"stable-layered"` | Flowcharts whose input order matters |

## Documentation and examples

- Try the live examples in the [Linnest Typst guide](https://alphal00p.github.io/gammaloop/products/linnet/latest/guides/linnest/).
- Look up a function or option in the [Linnest Typst API reference](https://alphal00p.github.io/gammaloop/products/linnet/latest/reference/typst/).
- Read both in [`docs/manual.pdf`](docs/manual.pdf), compiled from [`docs/manual.typ`](docs/manual.typ).
- Pick a complete drawing from [`examples/`](examples/) and adapt it to your graph.

## Interactive SVG

In HTML, you can follow links from nodes, edges, and half-edges to their inspection
data. By default, PDF, PNG, and standalone SVG output omit these links. To include
them in an SVG, compile your figure with the following option.

```sh
typst compile --input linnest-identity-targets=true figure.typ figure.svg
```

For a single drawing, turn the links on with `draw(g, identity-targets: true)` or
off with `identity-targets: false`.

## Compatibility and license

You'll need Typst 0.15.0 or newer. Typst automatically downloads
[Kurvst](https://github.com/alphal00p/gammaloop/tree/main/crates/kurvst/typst),
the companion package Linnest uses to draw curves.

Linnest is available under the [MIT license](LICENSE). The bundled `ec-layout.wasm`
plugin for planar embeddings includes OGDF (GPL version 2 or 3) and other components.
See [`LICENSE.ec-layout`](LICENSE.ec-layout) for their terms.

We develop Linnest in [GammaLoop](https://github.com/alphal00p/gammaloop). If you'd like
to contribute to Linnest, the Clinnet renderer, or the standalone mirror, see
[`CONTRIBUTING.typ`](https://github.com/alphal00p/gammaloop/blob/main/CONTRIBUTING.typ).
