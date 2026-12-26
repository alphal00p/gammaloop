#import "../../shared.typ": source-link, product-link

#let showcase = [
= Linnet live showcase

Build half-edge graphs from open pieces, run topological queries directly on subgraphs, inspect
canonicalization and vertex orbits with Symbolica payloads, and enumerate diagrams from valence
rules. This editable Marimo notebook runs `symbolica.community.graph` directly in your browser.

== Explore the notebook

Pick a subgraph to concretize or contract, step through cuts, bonds, spanning trees, cycles,
bridges, and tadpoles, toggle mass symmetry to watch vertex orbits split, and switch theories in
the combinatorial diagram generator. Every cell is editable. The first run downloads Python and
the example packages.

#context if target() == "html" {
  html.elem("div", attrs: (
    class: "live-notebook",
    "data-notebook": "graph_showcase",
    "aria-label": "Linnet graph algorithms, symmetries, and generation showcase",
  ))[
    #html.elem("p", attrs: (class: "live-notebook-fallback"))[
      Enable JavaScript to edit this example here, or open the
      #source-link("crates/linnet-py/examples/graph_showcase.py", label: "notebook source")
      to run it locally.
    ]
  ]
} else {
  [Open the #source-link("crates/linnet-py/examples/graph_showcase.py", label: "Marimo source")
  to run the interactive showcase.]
}

== What the examples establish

- Half-edge sewing (`join`) connects dangling ports without temporary dummy vertices, while
  `concretize()` and `contract()` turn any `Subgraph` into a standalone open graph or a collapsed
  vertex.
- Structural queries (`all_cuts`, `all_bonds`, `all_spanning_forests`, `cycle_basis`, `bridges`,
  `tadpoles`) return `Subgraph` values that render directly in place inside their owner graph.
- `canonize()` compares Symbolica `Expression` payloads structurally, computing canonical graphs,
  exact automorphism-group orders, generators, and vertex orbits.
- `Theory` and `Plan` enumerate unlabeled skeletons and dressed diagrams with exact symmetry
  factors verified against `graph().canonize()[2]`.

== Related guides

- #link("guides/python-rendering/")[Rendering graphs from Python]: custom drawing selectors,
  layout choices, and arbitrary Python dataclass payloads preserved by identity.
- #link("playground/")[Linnet playground]: edit DOT in the browser and watch Linnest's native
  WebAssembly solver update geometry frame by frame.
- #link("guides/algorithms/")[Graph algorithms] and #link("reference/python/")[Python API reference]:
  complete reference for Rust and Python graph operations.
- #product-link("feynkit", page: "guides/showcases/", label: "FeynKit notebook showcases"):
  full physics models, Feynman rules, CFF, and numerical integration built on Linnet graphs.
]
