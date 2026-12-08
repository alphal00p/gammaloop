# Linnest

Linnest is the Typst wrapper for the `linnest.wasm` graph-layout plugin. It requires Typst 0.15.0
or newer.

The standalone mirror rewrites Linnest's sibling Kurvst import to the version declared by
Kurvst's manifest and expects that package in Typst's `@local` namespace.

`src/render/figure.typ` owns the domain-neutral `render(config)` implementation used by native
graph-spec consumers. DOT-oriented tools can pass a parsed graph to the shared
`layout-graph(config, graph)` adapter instead of duplicating the styling and layout pipeline.

The canonical source manual is [`docs/manual.typ`](docs/manual.typ). Its workflow is published
as the [Linnest Typst guide](https://alphal00p.github.io/gammaloop/products/linnet/latest/guides/linnest/),
with the supported symbol reference split across the
[Linnest Typst API reference](https://alphal00p.github.io/gammaloop/products/linnet/latest/reference/typst/).
Compile-checked examples live under [`examples/`](examples/).

Contributor policy is in GammaLoop's
[`CONTRIBUTING.typ`](https://github.com/alphal00p/gammaloop/blob/main/CONTRIBUTING.typ).

Render a PDF from its Typst source in the development shell, for example
`typst compile --root . crates/linnest/typst/examples/play.typ target/play.pdf`
from the workspace root. `just docs-svg-assets` also renders this example as SVG.

PDFs omit graph inspection links by default. Clinnet enables them for SVG output.
With the Typst CLI, pass `--input linnest-identity-targets=true` when compiling
an interactive SVG. To override the output default for a single drawing, use
`draw(g, identity-targets: true)` or `draw(g, identity-targets: false)`.
