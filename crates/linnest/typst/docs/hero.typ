// Shared artwork for the manual and README.
#import "@preview/cetz:0.5.1" as cetz
#import "../src/lib.typ": draw, graph, layout, legend, overlays, subgraph
#import graph: build, edge, node, sink, source

#let ink = rgb("#112945")
#let slate = rgb("#486179")
#let sheet = rgb("#eef3f8")
#let rule = rgb("#c6d4e1")
#let ice = rgb("#f3f9ff")
#let mint = rgb("#54e1d3")
#let gold = rgb("#ffbd65")
#let teal = rgb("#007d7c")
#let halo = rgb("#ace6e3")
#let amber = rgb("#bf6404")
#let title-font = ("Hanken Grotesk", "Libertinus Serif")
#let mono = "DejaVu Sans Mono"
#let subtitle = [Half-edge graph layout in Typst]

#let directed(color, width: 1.5pt, scale: .75) = (
  stroke: (paint: color, thickness: width, cap: "round"), mark: (end: ">", fill: color, scale: scale),
  mark-position: "center", mark-orientation: "edge",
)

#let render-network(dark: true) = context {
  let paper = if dark { ink } else { white }
  let line = if dark { ice } else { ink }
  let highlight = if dark { mint } else { teal }
  let port = if dark { gold } else { amber }
  let glow = if dark { rgb("#146072") } else { halo }
  let spoke = if dark { rgb("#9ebbd6") } else { slate }
  set text(size: 11pt, fill: line)

  // Double the spokes of a Petersen graph and add a second set of spokes.
  // Rotate the inner ring by half a sector and widen the projection for the
  // landscape banner.
  let indices = range(5)
  let rim(i) = label("v" + str(calc.rem(i, 5)))
  let inner(i) = label("u" + str(calc.rem(i, 5)))
  let chord(i) = label("chord" + str(calc.rem(i, 5)))
  let cycle = indices.map(i => label("rim" + str(i)))
  let aspect = if dark { 1.22 } else { 1 }
  let point(i, radius, mode: "pin") = {
    let a = 126deg - 72deg * i
    graph.pos(x: radius * aspect * calc.cos(a), y: radius * calc.sin(a), mode: mode)
  }

  let g = build({
    for i in indices {
      node(rim(i), pos: point(i, 6.4), index: i + 1)
      node(inner(i), pos: point(i + .5, 4.17))
    }
    for i in indices {
      edge(source(rim(i)), pos: point(i, 8.46), port: [$h_(#(i + 1))$])
      edge(source(rim(i)), cycle.at(i), sink(rim(i + 1)), pos: point(i + .5, 6.98))

      // Seed the paired spokes on opposite sides and let the solver separate them.
      edge(source(rim(i)), sink(inner(i)), pos: point(i + .25, 5.45, mode: "start"))
      edge(source(rim(i)), sink(inner(i)), pos: point(i + .15, 4.2, mode: "start"))
      edge(
        source(inner(i)), sink(rim(i + 1)), pos: point(i + .83, 4.69),
        style: directed(port, width: 1.35pt, scale: .57) + (mark-position: .71),
      )

      // Step two vertices at a time. Each chord goes under its clockwise
      // neighbor and over its counterclockwise neighbor.
      edge(
        source(inner(i)), chord(i), sink(inner(i + 2)), pos: point(i + 1.5, 1.97),
        style: (
          stroke: (paint: line, thickness: 2.5pt, cap: "round"),
          crossing-under: chord(i + 1), crossing-gap: 1.23,
        ),
      )
    }
  })
  let ring = subgraph.select(g, edges: cycle)
  let vertices = graph.nodes(g, subgraph: ring).map(n => n.name)
  let styled = graph.style(
    g, unit: 8.65pt,
    node-label: n => if n.name in vertices { text(fill: paper, size: 10pt)[$v_(#n.index)$] },
    node-style: n => if n.name in vertices {
      (radius: .96, fill: highlight, stroke: paper + 1.35pt)
    } else {
      (radius: .56, fill: line, stroke: .4pt + line)
    },
  )
  let g = layout(styled, edge-repulsion: 1.45, steps: 30, epochs: 4)
  draw(
    g, padding: .1, subgraph: ring,
    subgraph-edge-style: (stroke: (paint: glow, thickness: 8.5pt, cap: "round")),
    edge-style: e => if e.ext {
      (stroke: port + 1.55pt)
    } else if subgraph.contains-edge(ring, e) {
      directed(highlight, width: 1.8pt)
    } else {
      (stroke: (paint: spoke, thickness: 1.34pt, cap: "round"))
    },
    draw-after: (g, _) => {
      overlays.vertex-hull(
        g, indices.map(inner), radius: .91, color: highlight.transparentize(60%),
        fill-alpha: 72%, dash: none, thickness: .6pt,
      )
      for v in graph.nodes(g) {
        if v.name in vertices {
          cetz.draw.circle(v.pos, radius: 1.09, fill: none, stroke: highlight + .85pt)
        } else {
          cetz.draw.circle(v.pos, radius: .255, fill: paper, stroke: none)
        }
      }
      for e in graph.edges(g) {
        if e.sink == none {
          cetz.draw.circle(e.pos, radius: .335, fill: paper, stroke: port + 1.5pt)
          let label-pos = (e.pos.x * 1.18, e.pos.y * 1.18)
          cetz.draw.content(label-pos, text(fill: port, e.data.port))
        }
      }
    },
  )
}

#let network = render-network(dark: true)
#let network-light = render-network(dark: false)

#let panel(width, height, top-inset: 12pt, body) = block(
  width: width, height: height, radius: 7pt, fill: ink,
  {
    for y in range(int(top-inset / 1pt), int(height / 1pt) - 7, step: 12) {
      place(dx: 12pt, dy: y * 1pt, line(
        length: width - 20pt,
        stroke: (paint: rgb("#304a64"), cap: "round", thickness: .8pt, dash: (0pt, 12pt)),
      ))
    }
    body
  },
)

// Use darker inks for the same marks on light paper.
#let sample(style, length: 2.2) = legend.edge-swatch(unit: 9pt, length: length, edge-style: style)
#let open-port-on(paper) = legend.swatch(width: 1.1, height: .55, length: 9pt, {
  cetz.draw.line((-1.05, 0), (.73, 0), stroke: amber + 1.25pt)
  cetz.draw.circle((.73, 0), radius: .29, fill: paper, stroke: amber + 1.25pt)
})
#let open-port = open-port-on(sheet)
#let crossing = legend.under-crossing-swatch(color: ink, length: 9pt, thickness: 1.1pt)
#let selection = sample((
  (stroke: (paint: halo, thickness: 6.5pt, cap: "round")),
  (stroke: (paint: teal, thickness: 1.45pt, cap: "round")),
), length: 1.65)
#let parallel = legend.swatch(width: 1.1, height: .55, length: 9pt, {
  for y in (-.52, .52) {
    cetz.draw.bezier((-1, 0), (1, 0), (-.5, y), (.5, y), stroke: slate + 1.1pt)
  }
})
#let hull = legend.swatch(width: 1.1, height: .55, length: 9pt, {
  let points = ((-.54, -.1), (0, .21), (.54, -.1))
  cetz.draw.line(..overlays.rounded-hull(points, .42), close: true,
    stroke: teal.transparentize(45%) + .6pt, fill: teal.transparentize(87%))
  for p in points { cetz.draw.circle(p, radius: .11, fill: ink, stroke: none) }
})
