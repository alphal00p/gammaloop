// The manual and README share the same five graphs and layout parameters.
#import "@preview/cetz:0.5.1" as cetz
#import "../src/lib.typ": curve, draw, graph, layout
#import graph: build, edge, node, sink, source
#import "../examples/map-style.typ" as feynman
#import feynman: momentum as mom

#let title-font = ("Hanken Grotesk", "Libertinus Serif")
#let mono = "DejaVu Sans Mono"
#let subtitle = [Half-edge graph layout in Typst]
#let ink = rgb("#112945")
#let slate = rgb("#486179")
#let rule = rgb("#c6d4e1")
#let light = (
  ink: ink, slate: slate, paper: white,
  suffix: rgb("#239dad"), wood: rgb("#925435"),
  teal: rgb("#007d7c"), amber: rgb("#bf5904"),
  mint: (rgb("#def6ee"), rgb("#297780")), cream: (rgb("#fff1d7"), rgb("#ae642f")),
  blue: rgb("#305ac0"), stage: rgb("#e4efff"),
  green: rgb("#346d4d"), branch: rgb("#b1dbb7"), leaf: rgb("#eaf7e7"),
  indigo: rgb("#5e50a7"), state: rgb("#eeeafa"), coral: rgb("#ce4f36"),
)
#let dark = (
  ink: rgb("#eaf3ff"), slate: rgb("#afc1dc"), paper: rgb("#0f2239"),
  suffix: rgb("#54e1d3"), wood: rgb("#dc9461"),
  teal: rgb("#40e3c3"), amber: rgb("#ffb45d"),
  mint: (rgb("#2a5862"), rgb("#a9e7dd")), cream: (rgb("#514f52"), rgb("#ffe4b7")),
  blue: rgb("#87bbff"), stage: rgb("#203856"),
  green: rgb("#98da91"), branch: rgb("#355c47"), leaf: rgb("#193e37"),
  indigo: rgb("#b6a5fe"), state: rgb("#322c54"), coral: rgb("#ff8e71"),
)

// Match the italic x-height and tuck the s into the open side of the e.
#let wordmark(c, size) = {
  set text(font: title-font, size: size, weight: "bold", fill: c.ink)
  text(tracking: -.03em)[Linne]
  h(-.065em)
  text(font: "Libertinus Serif", style: "italic", size: 1.13em, tracking: -.02em, fill: c.suffix)[st]
}

#let directed(color, width: 1.2pt, scale: .62) = (
  stroke: (paint: color, thickness: width, cap: "round"),
  mark: (end: ">", fill: color, scale: scale),
  mark-position: "center", mark-orientation: "edge",
)

// Every specimen starts without pinned vertices, edge midpoints or half-edge tips.
#let automatic(g, ..options) = {
  let free(v) = not v.pos-x-set and not v.pos-y-set
  assert(graph.nodes(g).all(free))
  assert(graph.edges(g).all(e => (
    free(e) and e.bend == none and e.shift == none
      and (e.source == none or e.source.route-points == ())
      and (e.sink == none or e.sink.route-points == ())
  )))
  layout(g, ..options)
}

// I3, the Reed crescent. Stagger two rows of triangles and leave out the
// middle rail to make diamonds. Parallel edges round the sides and base.
#let reed-crescent() = {
  let rim = range(6)
  let middle = range(6, 11)
  let base = range(11, 15)
  let knot(i) = label("v" + str(i))
  let strand(i, j, color) = edge(source(knot(i)), sink(knot(j)), strand: color)
  let chain(row, color) = {
    for (a, b) in row.zip(row.slice(1)) { strand(a, b, color) }
  }
  let g = build({
    for i in rim + middle + base { node(knot(i)) }
    chain(rim, "rim")
    chain(base, "gold")
    for (upper, lower) in ((rim, middle), (middle, base)) {
      let center = (lower.len() - 1) / 2
      for (i, v) in lower.enumerate() {
        let (a, b) = upper.slice(i, i + 2)
        strand(a, v, if i <= center { "gold" } else { "weft" })
        strand(b, v, if i >= center { "gold" } else { "weft" })
        if i == 0 { strand(a, v, "weft") }
        if v == lower.last() { strand(b, v, "weft") }
      }
    }
    chain(base, "weft")
    for v in (rim.first(), ..base, rim.last()) { edge(source(knot(v)), strand: "twig") }
  })
  assert.eq(graph.nodes(g).len(), 15)
  assert.eq(graph.edges(g).len(), 39)
  assert.eq(graph.edges(g).filter(e => e.sink == none).len(), 6)
  automatic(
    g, algorithm: "impred", seed: 29, impred-steps: 330, impred-pull: 1.18,
    impred-edge-repulsion: .9, impred-external-length: .64,
  )
}

#let pen(color) = (paint: color, thickness: 1.9pt, cap: "round", join: "round")

#let linnet(c) = {
  let ink = pen(c.ink)
  let chin = (-39.5, 32)
  let brow = (-45, 39)
  let tail = (42, 36)
  // Double back at the tail and finish the wing without lifting the pen.
  let back = curve.hobby-spline((
    brow, (-42, 50), (-31, 56), (-19, 53), (-8, 46), (8, 42), (27, 38), tail,
  ))
  let wing = curve.hobby-spline((
    tail, (22, 31), (2, 27), (-11, 30), (-15, 37), (-11, 40), (3, 36), (13, 35),
  ))
  curve.to-cetz(curve.path(
    curve.line(chin, (-51.5, 29)), curve.line-to(brow), back, wing,
  ), stroke: ink)
  // Split one continuous spline so the breast changes colour smoothly.
  let belly = curve.hobby-spline((
    chin, (-31, 26), (-23, 18), (-14, 13), (-3, 12), (9, 16), (19, 22), (27, 25),
  ))
  let spans = curve.segments(belly).map(curve.from-cubic)
  curve.to-cetz(curve.path(..spans.slice(0, 3)), stroke: pen(c.coral))
  curve.to-cetz(curve.path(..spans.slice(3)), stroke: ink)
  cetz.draw.circle((-37, 42), radius: 2, fill: c.ink, stroke: none)
  cetz.draw.line((-3, 12), "front", stroke: ink)
  cetz.draw.line((9, 16), "rear", stroke: ink)
}

#let bud(path, c, unit, i) = {
  import cetz.draw: scope, translate, rotate, scale, bezier, merge-path
  let tip = curve.frames(path, (curve.length(path),)).first()
  scope({
    translate(tip.point)
    rotate(calc.atan2(..tip.tangent))
    scale(x: 1pt / unit, y: (if calc.even(i) { 1 } else { -1 }) * 1pt / unit)
    merge-path(close: true, stroke: none, fill: c.green, {
      bezier((-.7, 0), (5.9, .8), (.9, 2.65), (3.6, 2.55))
      bezier((), (-.7, 0), (4.4, -1.6), (1.7, -2.1))
    })
  })
}

#let nest(c, zoom) = context {
  import cetz.draw: anchor, bezier, circle, merge-path, rotate, scale, scope, translate
  let g = reed-crescent()
  let nodes = graph.nodes(g)
  let edges = graph.edges(g)
  // ImPrEd supplies the whole carrier, including each free twig tip.
  let paths = edges.map(e => curve.split-through(e.data.layout-carrier).curve)
  for (i, p) in paths.enumerate() {
    assert(paths.slice(i + 1).all(q => curve.intersections(p, q) == ()))
  }
  let rim = edges.filter(e => e.data.strand == "rim").map(e => paths.at(e.edge))
  let xy(n) = (n.pos.x, n.pos.y)
  // Level the view only, leaving every carrier in solver coordinates.
  let (a, b) = (nodes.first().pos, nodes.at(rim.len()).pos)
  let turn = -calc.atan2(b.x - a.x, b.y - a.y)
  let xs = (nodes + edges).map(v => v.pos.x * calc.cos(turn) - v.pos.y * calc.sin(turn))
  let unit = 188pt / (calc.max(..xs) - calc.min(..xs))
  let colors = (rim: c.teal, weft: c.wood, gold: c.amber, twig: c.amber)

  let on-rim(seat, body) = scope({
    translate(curve.frames(seat, (curve.length(seat) / 2,)).first().point)
    rotate(-turn)
    scale(1pt / unit)
    body
  })

  // Cut the shells at the actual rim before drawing the reeds over them.
  // This leaves the background visible through every opening in the weave.
  let bowl = curve.to-cetz(curve.path(
    ..rim, curve.line-to(xy(nodes.last())), curve.line-to(xy(nodes.at(11))), curve.close(),
  ), close: true)
  let egg(seat, angle, fill, outline) = cetz.draw.boolean(
    on-rim(seat, {
      translate((0, 9.5))
      rotate(angle)
      merge-path(close: true, {
        bezier((0, 20), (-12.5, -3), (-7, 20), (-12.5, 7))
        bezier((), (0, -17), (-12.5, -12), (-7.4, -17))
        bezier((), (12.5, -3), (7.4, -17), (12.5, -12))
        bezier((), (0, 20), (12.5, 7), (7, 20))
      })
    }), bowl, op: "difference", fill: fill, stroke: pen(outline),
  )
  cetz.canvas(length: unit, padding: 1.5pt, {
    // Scale coordinates in CeTZ so the pen stays 1.9pt on both pages.
    scale(zoom / 100%)
    rotate(turn)
    egg(rim.at(1), 16deg, ..c.mint)
    egg(rim.at(2), -12deg, ..c.cream)
    // The feet meet the outer reed at two arc distances on the spline.
    let seat = rim.last()
    let length = curve.length(seat)
    let feet = curve.frames(seat, (.29 * length, .71 * length))
    anchor("front", feet.first().point)
    anchor("rear", feet.last().point)
    on-rim(seat, linnet(c))
    for (e, path) in edges.zip(paths) {
      curve.to-cetz(path, stroke: pen(colors.at(e.data.strand)))
      if e.sink == none { bud(path, c, unit, e.edge) }
    }
    for n in nodes {
      let top = n.node <= rim.len()
      circle(
        xy(n), radius: (if top { 3.38pt } else { 2.98pt }) / unit,
        fill: if top { c.teal } else { c.amber }, stroke: c.paper + 1.08pt,
      )
    }
  })
}

#let pipeline(c) = context {
  let g = graph.parse("digraph build {
    src -> api -> doc -> zip;
    src -> app -> bin -> test -> zip;
    src -> css -> html -> web -> zip;
    api -> bin;
    app -> html;
  }").first()
  let styled = graph.style(
    g, unit: 7pt, node-style: (radius: 0, fill: none, stroke: none),
    node-label: n => {
      let terminal = n.name in (<src>, <zip>)
      box(
        inset: (x: 3pt, y: 3pt), radius: if terminal { 8pt } else { 2pt },
        fill: if terminal { c.blue } else { c.stage }, stroke: c.blue + .75pt,
        text(
          font: title-font, size: 9pt, weight: "bold",
          fill: if terminal { c.paper } else { c.ink }, str(n.name),
        ),
      )
    },
  )
  draw(
    automatic(
      styled, layout-algo: "dot", layout-direction: "right",
      layout-roots: (graph.nodes(g).find(n => n.name == <src>).node,),
      tree-dx: 1.9, tree-dy: 2.15,
    ),
    edge-style: directed(c.blue, width: 1pt, scale: .56), padding: .05,
  )
}

#let syntax(c) = context {
  let expr = (
    [$+$],
    ([$times$], [$a$], ([$+$], [$b$], [$c$])),
    ([$div$], [$x$], [$y$]),
    ([$times$], ([$-$], [$d$], [$e$]), [$f$]),
  )
  let branch(term, id) = {
    let (symbol, ..args) = if type(term) == array { term } else { (term,) }
    node(label(id), label: symbol, leaf: args.len() == 0)
    for (i, arg) in args.enumerate() {
      let child = id + str(i)
      branch(arg, child)
      edge(source(label(id)), sink(label(child)))
    }
  }
  let g = build(branch(expr, "root"))
  let styled = graph.style(
    g, unit: 8pt,
    node-label: n => text(fill: if n.name == <root> { c.paper } else { c.ink }, size: 11pt, n.label),
    node-style: n => (
      radius: if n.name == <root> { 1.14 } else if n.leaf { .9 } else { 1 },
      stroke: c.green + .9pt,
      fill: if n.name == <root> { c.green } else if n.leaf { c.leaf } else { c.branch },
    ),
  )
  draw(
    automatic(styled, layout-algo: "tree", layout-roots: (0,), tree-dx: .76, tree-dy: 1.6),
    edge-style: (stroke: c.green + 1.1pt), padding: .05,
  )
}

#let states(c) = context {
  let g = graph.parse("digraph {
    A -> B -> C -> D -> E -> F -> A [step=inc];
    A -> F -> E -> D -> C -> B -> A [step=dec];
    B -> F [step=inc];
    E -> C [step=inc];
  }").first()
  let accept = 3
  let styled = graph.style(
    g, unit: 9pt,
    node-label: n => text(size: 11pt, fill: if n.vid == 0 { c.paper } else { c.ink })[$q_(#n.vid)$],
    node-style: n => (
      radius: if n.vid == accept { 1.3 } else { 1.05 },
      stroke: c.indigo + 1pt, fill: if n.vid == 0 { c.indigo } else { c.state },
    ),
  )
  draw(
    automatic(
      styled, layout-algo: "force", seed: 8, tree-dx: 7, length-scale: .42, edge-repulsion: 1.65,
    ),
    edge-style: e => directed(if e.step == "inc" { c.indigo } else { c.coral }),
    draw-after: (g, _) => {
      let p = graph.nodes(g).at(accept).pos
      cetz.draw.circle((p.x, p.y), radius: 1, stroke: c.indigo + .85pt)
    },
    padding: .05,
  )
}

// The example style maps particle and momentum data to Kurvst patterns and arrows.
#let physics(c) = context {
  set text(size: 9.25pt, fill: c.ink)
  let arrows = mom(offset: .59, length: 2.55, ratio: .64, label: (gap: .23, slide: false))
  let g = build(default-edge-data: arrows, {
    for v in (<a>, <b>, <c>, <d>, <e>, <f>) { node(v) }
    edge(<in1>, sink(<a>), momentum: [$p_1$], ..mom(side: "right"))
    edge(<in2>, sink(<b>), momentum: [$p_2$], ..mom(side: "left"))
    edge(source(<c>), <out1>, momentum: [$p_3$], ..mom(side: "right"))
    edge(source(<d>), <out2>, momentum: [$p_4$], ..mom(side: "left"))
    for (a, b) in ((<a>, <e>), (<e>, <c>), (<b>, <f>), (<f>, <d>)) {
      edge(source(a), sink(b), show-momentum: false)
    }
    edge(source(<e>), sink(<f>), particle: "gluon", show-momentum: false)
    edge(source(<a>), sink(<b>), particle: "photon", momentum: [$k$], ..mom(side: "left", offset: .72))
    edge(source(<c>), sink(<d>), particle: "photon", momentum: [$q$], ..mom(side: "right", offset: .72))
  })
  let style = feynman.graph-style(unit: 9.15pt, line-width: 1.2pt, momentum-line-width: .7pt)
  let f = style.scope.feynman
  f.fermion.stroke.paint = c.ink
  f.fermion.mark.end.stroke = c.ink + .5pt
  f.fermion.mark.end.fill = c.ink
  f.fermion.mark.scale = .62
  f.particles.photon = feynman.photon + (
    stroke: c.teal + 1.2pt, pattern-amplitude: .21, pattern-wavelength: .71, pattern-fit: true,
  )
  f.particles.gluon.stroke.paint = c.amber
  f.particles.gluon.pattern-amplitude = .235
  f.particles.gluon.pattern-wavelength = .65
  f.momentum-stroke.paint = c.blue
  f.momentum-mark.end.stroke = c.blue + .7pt
  f.momentum-mark.end.fill = c.blue
  f.node-style = (radius: .23, fill: c.ink, stroke: none)
  let styled = graph.style(g, ..style, scope: (feynman: f))
  draw(
    automatic(styled, layout-algo: "impred", impred-steps: 500, impred-pull: .81),
    ..feynman.draw-style, padding: .05,
  )
}

#let cloud(cover: false) = block(
  width: 100%, height: if cover { 416pt } else { 253pt },
  {
    let c = if cover { light } else { dark }
    let satellite(render) = (c, zoom) => scale(zoom, reflow: true, render(c))
    // Offsets from the center of the page field apply to entire drawings.
    let specimen(portrait, landscape, render) = {
      let (x, y, zoom) = if cover { portrait } else { landscape }
      place(center + horizon, dx: x * 1pt, dy: y * 1pt, {
        set text(font: "Libertinus Serif", size: 9pt, fill: c.ink)
        render(c, zoom)
      })
    }
    specimen((-131, -143, 131%), (161, -81, 101%), satellite(pipeline))
    specimen((144, -154, 122%), (-171, -71, 96%), satellite(syntax))
    specimen((3, 0, 128%), (-5, -3, 100%), nest)
    specimen((-152, 146, 140%), (-174, 57, 111%), satellite(states))
    specimen((139, 154, 165%), (168, 60, 133%), satellite(physics))
  },
)
