// From the repository root:
// typst compile --ignore-system-fonts --font-path docs/assets/fonts --creation-timestamp 0 \
//   --root . -f png --ppi 220 \
//   crates/linnest/typst/docs/showcase.typ crates/linnest/typst/docs/showcase.png
#import "hero.typ" as art
#import art: ink, slate, rule, sheet, title-font, teal, amber
#import "../src/lib.typ": draw, graph, layout, legend
#import graph: build, edge, node, sink, source
#import "../examples/map-style.typ" as feynman
#import feynman: momentum as mom

#let blue = rgb("#365cc5")

#set document(title: "Linnest showcase")
#set page(width: 523.6pt, height: 314.15pt, margin: 0pt, fill: none)
#set text(font: "Libertinus Serif", size: 9pt, fill: ink)

#let heading(number, title, dark: false) = stack(
  dir: ltr, spacing: 6pt,
  text(font: title-font, size: 9pt, fill: if dark { art.mint } else { teal }, weight: "bold", number),
  text(font: title-font, size: 12pt, weight: "bold", fill: if dark { white } else { ink }, title),
)

// Keep node identities, colors and arrows fixed across the two layouts.
#let topology = graph.parse("digraph { A -> B; A -> C; B -> D; C -> E; D -> F; E -> F }").first()
#let view(algo, title) = context {
  let terminal(n) = n.name in (<A>, <F>)
  let styled = graph.style(
    topology, unit: 6pt,
    node-label: n => text(
      size: 7.2pt, weight: "bold", fill: if terminal(n) { white } else { ink }, str(n.name),
    ),
    node-style: n => (
      radius: .91, fill: if terminal(n) { ink } else { rgb("#dbf3f1") },
      stroke: .75pt + if terminal(n) { ink } else { teal },
    ),
  )
  let g = layout(
    styled, layout-algo: algo, layout-direction: "right",
    tree-dx: 1.63, tree-dy: 2, spacing: if algo == "dot" { 1 } else { .9 },
  )
  stack(
    dir: ttb, spacing: 4pt,
    block(width: 100%, height: 57pt, place(center + horizon, draw(
      g, padding: .05, edge-style: art.directed(slate, width: .9pt, scale: .48),
    ))),
    align(center, text(size: 8.5pt, fill: slate, title)),
  )
}

// The example style maps particle and momentum data to Kurvst patterns and arrows.
#let wave = feynman.photon + (
  stroke: teal + 1.2pt, pattern-amplitude: .21, pattern-wavelength: .71, pattern-fit: true,
)
#let physics = context {
  set text(size: 9.25pt, fill: ink)
  let arrows = mom(offset: .59, length: 2.55, ratio: .64, label: (gap: .23, slide: false))
  let g = build(default-edge-data: arrows, {
    for v in (<a>, <b>, <c>, <d>) { node(v) }
    edge(<in1>, sink(<a>), momentum: [$p_1$], ..mom(side: "right"))
    edge(<in2>, sink(<b>), momentum: [$p_2$], ..mom(side: "left"))
    edge(source(<c>), <out1>, momentum: [$p_3$], ..mom(side: "right"))
    edge(source(<d>), <out2>, momentum: [$p_4$], ..mom(side: "left"))
    edge(source(<a>), sink(<c>), show-momentum: false)
    edge(source(<b>), sink(<d>), show-momentum: false)
    edge(source(<a>), sink(<b>), particle: "photon", momentum: [$k$], ..mom(side: "left", offset: .72))
    edge(source(<c>), sink(<d>), particle: "gluon", momentum: [$q$], ..mom(side: "right", offset: .72))
  })
  let style = feynman.graph-style(unit: 9.15pt, line-width: 1.2pt, momentum-line-width: .7pt)
  let f = style.scope.feynman
  f.fermion.stroke.paint = ink
  f.fermion.mark.end.stroke = ink + .5pt
  f.fermion.mark.end.fill = ink
  f.fermion.mark.scale = .62
  f.particles.photon = wave
  f.particles.gluon.stroke.paint = amber
  f.particles.gluon.pattern-amplitude = .235
  f.particles.gluon.pattern-wavelength = .65
  f.momentum-stroke.paint = blue
  f.momentum-mark.end.stroke = blue + .7pt
  f.momentum-mark.end.fill = blue
  f.node-style = (radius: .23, fill: ink, stroke: none)
  let styled = graph.style(g, ..style, scope: (feynman: f))
  draw(
    layout(styled, layout-algo: "impred", impred-pull: 3.4),
    ..feynman.draw-style, padding: .05,
  )
}

// Align samples of different natural heights on the same centerline.
#let section(items, width: auto) = (
  width: width, columns: items.len(), column-gutter: 5.45pt,
  items: items.map(((sample, label)) => (
    box(width: 21pt, height: 12pt, place(center + horizon, sample)), label,
  )),
)
#let key = legend.key(
  title: none, accent: slate, text-color: ink, font-size: 8.5pt,
  above: 0pt, below: 0pt, column-gutter: 7pt, divider-height: 12pt,
  (
    section((
      (art.sample(art.directed(ink, width: 1.15pt, scale: .56)), [Directed edge]),
      (art.open-port, [Open half-edge]),
    ), width: 1fr),
    section((
      (art.crossing, [Crossing gap]),
      (art.selection, [Subgraph]),
    )),
    section((
      (art.parallel, [Parallel edges]),
      (art.sample(wave), [Custom pattern]),
    )),
  ),
)

#align(center + horizon, block(
  width: 522pt, height: 312.5pt, radius: 11pt, fill: sheet, stroke: .7pt + rule, inset: (x: 13pt),
  align(left + top, stack(
    dir: ttb,
    block(width: 100%, height: 58pt, align(horizon, grid(
      columns: (auto, 1fr), column-gutter: 19pt, align: left + horizon,
      text(font: title-font, size: 36pt, weight: "bold", tracking: -.03em)[Linnest],
      text(font: title-font, size: 16pt, weight: "medium", fill: slate, art.subtitle),
    ))),
    grid(
      columns: (278pt, 1fr), column-gutter: 9pt,
      art.panel(278pt, 206pt, top-inset: 28pt, {
        place(dx: 12pt, dy: 11pt, heading("01", [Half-edges and subgraphs], dark: true))
        place(center + horizon, dy: 10pt, art.network)
      }),
      block(width: 100%, height: 206pt, fill: white, stroke: .5pt + rule, radius: 7pt, inset: 11pt, {
        place(heading("02", [One graph, two layouts]))
        place(center, dy: 15pt, grid(
          columns: (98pt, 1fr), column-gutter: 7pt, align: center + horizon,
          view("dot", [Layered DOT]), view("force", [Force-directed]),
        ))
        place(dy: 96pt, line(length: 100%, stroke: .5pt + rule))
        place(dy: 107pt, heading("03", [Custom styles]))
        place(right, dy: 109pt, text(size: 8.5pt, fill: slate)[Kurvst patterns])
        place(center, dy: 131pt, physics)
      }),
    ),
    v(9pt),
    key,
  )),
))
