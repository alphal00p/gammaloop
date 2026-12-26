// Standalone example demonstrating `linnest.overlays`, `linnest.legend`,
// `graph.cut-edges`, and strip-to-annulus embedding without depending on
// external GammaLoop templates.

#set page(width: 17.6cm, height: auto, margin: 9mm, fill: white)
#set text(size: 8.5pt)

#import "@preview/cetz:0.5.1" as cetz
#import "../src/lib.typ" as linnest
#import linnest: curve, draw, graph, layout, legend, overlays

= Linnest Overlays, Declarative Cuts & Legend Builder

#let ink = rgb("#18181b")
#let cut-red = rgb("#dc2626")
#let uv-red = rgb("#e4504f")
#let beam-blue = rgb("#2563eb")
#let beam-orange = rgb("#ea580c")

#legend.key(
  title: [Standalone Diagram Key (`linnest.legend` + `linnest.overlays`)],
  (
    (
      title: [Edges & Crossings],
      items: (
        (
          legend.edge-swatch(
            edge-style: _ => (stroke: (paint: ink, thickness: 0.95pt, cap: "round")),
            length: 1.7,
          ),
          [solid edge],
        ),
        (
          legend.edge-swatch(
            edge-style: _ => (
              stroke: (paint: ink, thickness: 0.95pt, cap: "round"),
              pattern: "wave",
              pattern-amplitude: 0.14,
              pattern-wavelength: 0.52,
            ),
            length: 1.7,
          ),
          [wave pattern],
        ),
        (
          legend.edge-swatch(
            edge-style: _ => (
              stroke: (paint: ink, thickness: 0.95pt, cap: "round"),
              pattern: "coil",
              pattern-amplitude: 0.14,
              pattern-wavelength: 0.52,
              pattern-coil-longitudinal-scale: 1.55,
            ),
            length: 1.7,
          ),
          [coil pattern],
        ),
        (legend.under-crossing-swatch(color: ink), [over/under crossing]),
      ),
    ),
    (
      title: [Oriented Punctures & Cuts],
      items: (
        (
          legend.swatch(width: 1.7, {
            overlays.rooted-cut-ray((-1.2, 0.0), angle: 0deg, length: 1.85, color: cut-red, side: 1, flag-scale: 0.84, puncture-radius: 3.1pt)
          }),
          [$times.o$ into page (CW, $+1$ right)],
        ),
        (
          legend.swatch(width: 1.7, {
            overlays.rooted-cut-ray((-1.2, 0.0), angle: 0deg, length: 1.85, color: beam-blue, side: -1, flag-scale: 0.84, puncture-radius: 3.1pt)
          }),
          [$dot.o$ out of page (CCW, $+1$ left)],
        ),
      ),
    ),
    (
      title: [UV Counterterms],
      items: (
        (
          legend.swatch(width: 1.5, {
            overlays.counterterm((-0.85, 0), scheme: "ms-bar", color: uv-red, radius: 3.5pt)
            overlays.counterterm((0.0, 0), scheme: "on-shell", color: uv-red, radius: 3.5pt)
            overlays.counterterm((0.85, 0), scheme: "unspecified", color: uv-red, radius: 3.5pt)
          }),
          [$overline("MS")$ / on-shell / unspec.],
        ),
      ),
    ),
  ),
)

== Strip-to-Annulus Embedding via `graph.cut-edges` & `overlays.draw-annulus`

#{
  let box-g = graph.build({
    graph.node(<a>, pos: graph.pos(x: -1.1, y: 0.72))
    graph.node(<b>, pos: graph.pos(x: -1.1, y: -0.72))
    graph.node(<c>, pos: graph.pos(x: 1.1, y: 0.72))
    graph.node(<d>, pos: graph.pos(x: 1.1, y: -0.72))
    graph.edge(<top>, graph.source(<a>), graph.sink(<c>), kind: "plain")
    graph.edge(<bot>, graph.source(<b>), graph.sink(<d>), kind: "plain")
    graph.edge(<left-v>, graph.source(<a>), graph.sink(<b>), kind: "wave")
    graph.edge(<right-v>, graph.source(<c>), graph.sink(<d>), kind: "coil")
    graph.edge(<p1>, graph.source(<c>), graph.sink(<a>), kind: "p1")
    graph.edge(<p2>, graph.source(<d>), graph.sink(<b>), kind: "p2")
  })
  let cut-g = graph.cut-edges(
    box-g,
    (
      p1: (group: "p1", y: 0.72),
      p2: (group: "p2", y: -0.72),
    ),
    x: (left: -2.4, right: 2.4),
  )
  let solved = layout(graph.style(cut-g, unit: 8.5mm), steps: 0, epochs: 0)
  let edge-style = e => {
    let kind = e.at("kind", default: "plain")
    if kind == "wave" {
      (stroke: (paint: ink, thickness: 0.9pt, cap: "round"), pattern: "wave", pattern-amplitude: 0.11, pattern-wavelength: 0.42)
    } else if kind == "coil" {
      (stroke: (paint: ink, thickness: 0.9pt, cap: "round"), pattern: "coil", pattern-amplitude: 0.11, pattern-wavelength: 0.42, pattern-coil-longitudinal-scale: 1.55)
    } else if kind == "p1" {
      (stroke: (paint: beam-blue, thickness: 1.05pt, cap: "round"))
    } else if kind == "p2" {
      (stroke: (paint: beam-orange, thickness: 1.05pt, cap: "round"))
    } else {
      (stroke: (paint: ink, thickness: 0.95pt, cap: "round"))
    }
  }
  let node-style = n => if n.name in (<a>, <b>) {
    (radius: 0.14, fill: white, stroke: ink + 0.95pt)
  } else {
    (radius: 0.14, fill: ink, stroke: ink + 0.95pt)
  }
  let cluster-fills = (
    p1: beam-blue.transparentize(82%),
    p2: beam-orange.transparentize(82%),
  )

  grid(
    columns: (1fr, auto, 1fr),
    column-gutter: 8pt,
    align: center + horizon,
    draw(
      solved,
      padding: 0.65,
      edge-style: edge-style,
      node-label: none,
      node-style: node-style,
      draw-after: (sg, bounds) => {
        overlays.endpoint-clusters(sg, fills: cluster-fills, pad-x: 0.25, pad-y: 0.25, radius: 0.14)
        overlays.seam-cuts(sg, bounds, pad-y: 0.4, color: cut-red)
        overlays.cut-through(sg, (<bot>, <top>), color: rgb("#0f766e"), overhang: 0.55)
      },
    ),
    text(size: 13pt, fill: rgb("#1b4965"))[$==>$],
    overlays.draw-annulus(
      solved,
      r-in: 0.9,
      r-out: 2.2,
      unit: 8.5mm,
      edge-style: edge-style,
      node-style: node-style,
      cluster-fills: cluster-fills,
      show-grid: true,
    ),
  )
}
