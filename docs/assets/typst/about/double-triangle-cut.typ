#import "../../../../crates/linnest/typst/src/lib.typ": graph, overlays
#import "../../../../crates/linnest/typst/src/render/layout.typ" as renderer
#import "@preview/cetz:0.5.1" as cetz
#import "../../../../assets/embedded/drawing/templates/layout-core.typ": (
  bind-layout,
)
#import "../../../../assets/embedded/drawing/templates/physics-edge-style.typ" as physics
#import "../../../../assets/embedded/drawing/templates/physics-edge-style.typ": (
  coil, massless, sink-stroke, source-stroke, wave,
)
#import "double-triangle-geometry.typ": arrow, frame, input, split-propagator

// Linnest Cut Explorer frames for the portal. One source renders every
// Cutkosky cut of GammaLoop's double-triangle test supergraph; the portal
// stacks the frames and switches between them. Linnest threads each cut
// through its propagators with an oriented flag toward the final state and
// opens them with the bare cut gap. Every frame shares the same fixed vertex
// positions and an invisible frame, so all eight SVGs have one viewBox and the
// supergraph stays still while the cut moves.
#let _input(key, default) = str(sys.inputs.at(key, default: default)).trim(
  "\"",
)

#let theme = _input("theme", "light")
#let cut = _input("cut", "1")

#let palette = if theme == "light" {
  (
    ink: rgb("#1a1920"),
    muted: rgb("#555462"),
    surface: rgb("#ffffff"),
    virtual: rgb("#245ab8"),
    real: rgb("#6d367e"),
  )
} else if theme == "dark" {
  (
    ink: rgb("#f6f4f9"),
    muted: rgb("#b6b3c6"),
    surface: rgb("#1e1e26"),
    virtual: rgb("#92bbff"),
    real: rgb("#dfafea"),
  )
} else {
  panic("website SVG theme must be light or dark")
}

// Cut index -> propagators on shell and cut family, in the ledger's order.
#let cuts = (
  "0": (edges: ("q1", "q4"), kind: "virtual"),
  "1": (edges: ("q1", "q5", "q3"), kind: "real"),
  "2": (edges: ("q2", "q5", "q4"), kind: "real"),
  "3": (edges: ("q2", "q3"), kind: "virtual"),
)
#if cut not in cuts { panic("double-triangle cut must be 0, 1, 2 or 3") }
#let active = cuts.at(cut)
#let cut-paint = palette.at(active.kind)

#let propagator(paint, thickness, shape: (:)) = (
  source: source-stroke(c: paint, thickness: thickness) + shape,
  sink: sink-stroke(c: paint, thickness: thickness) + shape,
  label: none,
)

#let edge-map = (
  "cut-photon": propagator(palette.muted, 1.25pt, shape: wave),
  "cut-fermion": propagator(palette.ink, 1.65pt) + (
    fermion-arrow: true,
    fermion-arrow-mark: arrow(palette.ink),
  ),
  "cut-fermion-on": split-propagator(cut-paint, 2.35pt, flow: arrow(cut-paint)),
  "cut-gluon": propagator(palette.ink, 1.2pt, shape: coil),
  "cut-gluon-on": split-propagator(cut-paint, 1.75pt, shape: coil),
)

#let default-edge = propagator(palette.ink, massless)

#let edge-style = (map: edge-map, default-edge: default-edge)

#let _hidden(node) = node.at("hidden", default: false) in (true, "true")

#let node-style(node) = if _hidden(node) {
  (radius: 0, fill: none, stroke: none)
} else {
  (:)
}

#let draw-node(node, box) = if not _hidden(node) {
  cetz.draw.circle(
    box.center,
    name: box.name,
    radius: 0.22,
    fill: palette.surface,
    stroke: palette.ink + 1.65pt,
  )
}

#let draw-after(solved, _) = {
  overlays.cut-through(
    solved,
    active.edges,
    color: cut-paint,
    thickness: 1.75pt,
    dash: (4.5pt, 3pt),
    overhang: 1.15,
    flag-scale: 1.6,
    show-puncture: false,
  )
  frame()
}

#let layout = bind-layout(
  graph: graph,
  renderer: renderer,
  physics: physics,
  edge-style: edge-style,
  diagram-options: (
    title: none,
    node-fill: palette.surface,
    node-stroke: palette.ink + 1.65pt,
    node-radius: 0.22,
    node-style: node-style,
    draw-node: draw-node,
    draw-after: draw-after,
  ),
)

#let particle(name) = {
  let base = if name in ("p1", "p2") {
    "photon"
  } else if name == "q5" { "gluon" } else { "fermion" }
  if name in active.edges { "cut-" + base + "-on" } else { "cut-" + base }
}

#set page(width: auto, height: auto, margin: (x: 2mm, y: 1.5mm), fill: none)
#set text(fill: palette.ink)

#let (g,) = graph.parse(input(particle))
#context layout(
  g,
  columns: 1,
  unit: 1.8,
  typst-fields: "plain",
  edge-style-options: (
    momentum-arrows: false,
    show-edge-index: false,
    show-momentum: false,
    show-particle: false,
    label-fill: palette.ink,
  ),
  style-options: (node-label: none),
  amplitude-mode: false,
  cross-section-mode: false,
  additional-data: (seed: 42),
)
