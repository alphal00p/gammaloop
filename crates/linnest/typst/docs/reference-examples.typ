// Shared setup for the reference’s >>> lines. Each comparison uses one scale
// for all its panels, so differences in spacing remain visible.
#import "../src/lib.typ": graph, layout, draw
#import graph: build, node, edge, source, sink, pos, cut-edges

#let compare(values, render, captions: auto, columns: auto) = {
  let count = if columns == auto { values.len() } else { columns }
  let titles = if captions == auto {
    values.map(v => if type(v) == str { v } else { repr(v) })
  } else { captions }
  let cells = ()
  for first in range(0, values.len(), step: count) {
    let last = calc.min(first + count, values.len())
    cells += values.slice(first, last).map(render)
    cells += ([],) * (count - (last - first))
    cells += titles.slice(first, last).map(t => text(size: 9pt, weight: "semibold", fill: rgb("#2e4f7e"), t))
  }
  grid(columns: count, column-gutter: 12pt, row-gutter: 5pt, align: center + horizon, ..cells)
}

// Keep matching ends on the same baseline before and after a join.
#let joining(l, r, both) = {
  let panel(g) = draw(
    graph.map(g,
      node: n => (pos: pos(x: if n.name == <a> { -2 } else { 2 }, y: 0)),
      edge: _ => (pos: pos(x: 0, y: 0)),
    ),
    unit: 1.8,
    node-label: n => str(n.name),
    edge-style: (stroke: navy, mark: (end: ">"), mark-position: "center-if-dangling",
      mark-orientation: "edge"),
  )
  grid(columns: 5, align: center + horizon, column-gutter: 7pt,
    panel(l), [$+$], panel(r), [$arrow.r$], panel(both))
}

// A pinned carrier, with an optional bend at its midpoint.
#let link-graph(rise: 0) = build({
  node(<a>, label: [a], pos: pos(x: -2, y: 0))
  node(<b>, label: [b], pos: pos(x: 2, y: 0))
  edge(<e>, source(<a>, compass: "e"), sink(<b>, compass: "w"), pos: pos(x: 0, y: rise))
})

#let diamond = build({
  node(<a>, label: [a], pos: pos(x: -2.4, y: 0))
  node(<b>, label: [b], pos: pos(x: 0, y: 1.4))
  node(<c>, label: [c], pos: pos(x: 0, y: -1.4))
  node(<d>, label: [d], pos: pos(x: 2.4, y: 0))
  edge(<ab>, source(<a>, compass: "e"), sink(<b>))
  edge(<ac>, source(<a>, compass: "e"), sink(<c>))
  edge(<bd>, source(<b>), sink(<d>))
  edge(<cd>, source(<c>), sink(<d>))
  edge(<bc>, source(<b>), sink(<c>))
})

// Two parallel routes, with both incoming and outgoing legs.
#let bubble = build({
  node(<a>); node(<b>)
  edge(<in>, sink(<a>))
  edge(<top>, source(<a>), sink(<b>))
  edge(<bot>, source(<a>), sink(<b>))
  edge(<out>, source(<b>))
})

#let strip = {
  let g = build({
    node(<a>, pos: pos(x: -1, y: 0.8))
    node(<b>, pos: pos(x: -1, y: -0.8))
    node(<c>, pos: pos(x: 1, y: 0.8))
    node(<d>, pos: pos(x: 1, y: -0.8))
    edge(<top>, source(<a>), sink(<c>))
    edge(<bot>, source(<b>), sink(<d>))
    edge(<l>, source(<a>), sink(<b>))
    edge(<r>, source(<c>), sink(<d>))
    edge(<p>, source(<c>), sink(<a>))
    edge(<q>, source(<d>), sink(<b>))
  })
  let opened = cut-edges(g, (p: (group: "p", y: 0.8), q: (group: "q", y: -0.8)), x: (left: -2.5, right: 2.5))
  layout(opened, steps: 0, epochs: 0)
}

// Let the two incoming legs share an axis at different attachment nodes.
// With one outgoing leg the two sides carry different loads.
#let branches = build({
  node(<a>); node(<b>); node(<c>)
  edge(sink(<a>), pos: pos(x: graph.group("left", side: "-"), y: 1.6))
  edge(sink(<b>), pos: pos(x: graph.group("left", side: "-"), y: -1.6))
  edge(source(<a>), sink(<b>))
  edge(source(<b>), sink(<c>))
  edge(source(<c>))
})

#let fork = graph.parse("digraph { a -> b; a -> c; c -> d; b -> d; c -> e }").first()
#let branch-tree = graph.parse("digraph { a -> b; a -> c; b -> d; b -> e; c -> f }").first()
#let compact-link = build({
  node(<a>, label: [a], pos: pos(x: -0.85, y: 0))
  node(<b>, label: [b], pos: pos(x: 0.85, y: 0))
  edge(<e>, source(<a>, compass: "e"), sink(<b>, compass: "w"), pos: pos(x: 0, y: 0))
})
#let compact-diamond = build({
  node(<a>, label: [a], pos: pos(x: -1.1, y: 0))
  node(<b>, label: [b], pos: pos(x: 0, y: 0.65))
  node(<c>, label: [c], pos: pos(x: 0, y: -0.65))
  node(<d>, label: [d], pos: pos(x: 1.1, y: 0))
  edge(<ab>, source(<a>, compass: "e"), sink(<b>))
  edge(<ac>, source(<a>, compass: "e"), sink(<c>))
  edge(<bd>, source(<b>), sink(<d>))
  edge(<cd>, source(<c>), sink(<d>))
  edge(<bc>, source(<b>), sink(<c>))
})
#let dense = graph.parse("digraph { a -> b; b -> c; c -> a; a -> d; b -> d; c -> d }").first()
#let triangle = graph.parse(
  "digraph { i [style=invis]; i -> a; a -> b; a -> c; c -> b; b -> i; c -> i }",
).first()
