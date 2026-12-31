// README showcase. Render it from the repository root with:
// typst compile --root . -f png --ppi 220 \
//   crates/linnest/typst/docs/showcase.typ crates/linnest/typst/docs/showcase.png
#import "@preview/cetz:0.5.1" as cetz
#import "../src/lib.typ": draw, graph, layout, legend, overlays
#import "../examples/map-style.typ" as feynman
#import graph: build, edge, node, pos, sink, source

#let blue = rgb("#2e4f7e")
#let red = rgb("#c8323c")
#let amber = rgb("#c77d0a")
#let ink = rgb("#26303d")
#let muted = rgb("#5b6472")

#set document(title: "Linnest showcase")
#set page(width: 170mm, height: auto, margin: 4mm, fill: white)
#set text(font: "Libertinus Serif", size: 9pt)
#show raw: set text(font: "DejaVu Sans Mono", size: 0.92em)

#let panel(title, caption, height: 54mm, body) = block(
  width: 100%,
  height: height,
  inset: 3.5mm,
  radius: 1.5mm,
  stroke: 0.6pt + rgb("#cdd8e6"),
  {
    text(weight: "bold", size: 10.5pt, fill: blue, title)
    linebreak()
    text(size: 8pt, fill: muted, caption)
    block(height: 1fr, width: 100%, align(center + horizon, body))
  },
)

// A declarative multigraph: parallel edges and labels placed by ImPrEd.
#let network = context {
  let kinds = (
    data: (stroke: blue + 1.1pt),
    control: (stroke: (paint: red, thickness: 1.1pt, dash: "dashed")),
  )
  let g = build({
    node(<api>, label: [API])
    node(<queue>, label: [queue])
    node(<pool>, label: [pool])
    node(<store>, label: [store])
    edge(source(<api>), sink(<queue>), kind: "data", label: [jobs])
    edge(source(<queue>), sink(<api>), kind: "control", label: [limit])
    edge(source(<queue>), sink(<pool>), kind: "data", label: [batch])
    edge(source(<pool>), sink(<store>), kind: "data", label: [write])
    edge(source(<store>), sink(<pool>), kind: "data", label: [read])
    edge(source(<store>), sink(<api>), kind: "data", label: [reply])
    edge(source(<api>), sink(<pool>), kind: "control", label: [scale])
  })
  draw(
    layout(
      graph.style(
        g,
        node-label: node => text(size: 7.5pt, node.data.label),
        edge-label: edge => text(size: 8pt, fill: muted, edge.label),
      ),
      layout-algo: "impred",
      label-room: true,
      spacing: 1.2,
    ),
    unit: 4.6mm,
    padding: 0.1,
    node-fill: rgb("#eef3fa"),
    node-stroke: blue + 0.9pt,
    edge-style: edge => kinds.at(edge.kind) + (
      mark: (end: ">", fill: kinds.at(edge.kind).stroke.paint, scale: 0.7),
      mark-position: "center",
    ),
  )
}

// A one-loop diagram with every propagator style and momentum arrows.
#let diagram = context {
  let g = build({
    node(<a>)
    node(<b>)
    node(<c>)
    node(<d>)
    edge(<in>, sink(<a>), particle: "photon", momentum: [$q$])
    edge(source(<a>), sink(<b>), momentum: [$k$])
    edge(source(<b>), sink(<d>), momentum: [$k - l$])
    edge(source(<d>), sink(<c>), momentum: [$k - l - q$])
    edge(source(<c>), sink(<a>), momentum: [$k - q$])
    edge(source(<b>), sink(<c>), particle: "gluon", momentum: [$l$])
    edge(source(<d>), <out>, particle: "photon", momentum: [$q$])
  })
  draw(
    layout(
      graph.style(g, ..feynman.graph-style(
        unit: 5.9mm,
        line-width: 1pt,
        node-radius: 0.09,
        momentum-line-width: 0.7pt,
      )),
      layout-algo: "impred",
    ),
    ..feynman.draw-style,
    padding: 0.1,
  )
}

// A cut box opened into a periodic strip, then glued onto an annulus.
#let line-style = (stroke: ink + 1.2pt)
#let box-graph = build({
  node(<a>, pos: pos(x: -1, y: 0.7))
  node(<b>, pos: pos(x: -1, y: -0.7))
  node(<c>, pos: pos(x: 1, y: 0.7))
  node(<d>, pos: pos(x: 1, y: -0.7))
  edge(<t>, source(<a>), sink(<c>))
  edge(<u>, source(<b>), sink(<d>))
  edge(<l>, source(<a>), sink(<b>))
  edge(<r>, source(<c>), sink(<d>))
  edge(<p1>, source(<c>), sink(<a>))
  edge(<p2>, source(<d>), sink(<b>))
})
#let strip = layout(
  graph.cut-edges(
    box-graph,
    (p1: (group: "p1", y: 0.7), p2: (group: "p2", y: -0.7)),
    x: (left: -2.2, right: 2.2),
  ),
  steps: 0,
  epochs: 0,
)
#let cut-style = overlays.cut-edge-style(_ => line-style, (<t>, <u>))
#let dots = (node-fill: ink, node-stroke: none, node-radius: 0.09, node-label: none)
#let strip-view = draw(
  strip,
  unit: 8mm,
  ..dots,
  ..cut-style,
  draw-after: (g, bounds) => {
    overlays.seam-cuts(g, bounds)
    overlays.cut-through(g, (<u>, <t>))
  },
)
#let annulus-view = overlays.draw-annulus(
  strip,
  unit: 6mm,
  canonical: true,
  conformal: true,
  cuts: ((<t>, <u>),),
  ..dots,
  ..cut-style,
)
#let swatch(..style) = legend.edge-swatch(
  unit: 4.2mm,
  length: 1.8,
  edge-style: _ => line-style + style.named(),
)
#let key = legend.key(
  title: none,
  accent: blue,
  (
    (
      title: [Propagators],
      items: (
        (swatch(), [line]),
        (swatch(split-gap: 0.5), [cut line]),
        (legend.under-crossing-swatch(color: ink), [crossing]),
      ),
    ),
    (
      title: [Overlays],
      items: (
        (legend.swatch(width: 1.5, {
          overlays.rooted-cut-ray((-1.0, 0.0), angle: 0deg, length: 1.4)
        }), [final-state cut]),
        (legend.swatch(width: 1.5, overlays.puncture((0, 0))), [puncture]),
        (legend.swatch(width: 1.5, overlays.counterterm((0, 0))), [counterterm]),
      ),
    ),
  ),
)

#grid(
  columns: (1fr, 1fr),
  gutter: 4mm,
  panel([Declarative graph, automatic layout], [`build` · `layout(layout-algo: "impred")`], network),
  panel([Custom styles and momentum labels], [wave, coil, and arrow styles · collision-free labels], diagram),
  grid.cell(colspan: 2, panel(
    [Cuts, annulus embedding, and legends],
    [`overlays.cut-through` · `overlays.draw-annulus` · `legend.key`],
    grid(
      columns: (auto, auto, 66mm),
      column-gutter: 7mm,
      align: horizon,
      strip-view, annulus-view, key,
    ),
  )),
)
