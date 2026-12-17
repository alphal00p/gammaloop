#import "../../../../crates/linnest/typst/src/lib.typ": overlays
#import "../../../../assets/embedded/drawing/templates/physics-edge-style.typ": (
  coil,
)
#import "../portal-graphs/figure.typ": render
#import "../portal-graphs/edge-style.typ": about-massive, about-massless
#import "../theme.typ": palette
#import "double-triangle-geometry.typ": arrow, frame, input, split-propagator

// GammaLoop's scalar double-triangle test supergraph with two of its Cutkosky
// cuts: the virtual cut through q1 and q4 in blue and the real cut through q2,
// q5 and q4 in red. Linnest lays out and draws the graph at the Cut Explorer's
// fixed positions, threads each cut through its propagators with an oriented
// flag toward the final state, and opens the cut propagators with the bare cut
// gap; q4 lies on both cuts, so they meet in its gap.
#let blue-cut = ("q1", "q4")
#let red-cut = ("q2", "q5", "q4")

#let particle(name) = {
  let base = if name in ("p1", "p2") {
    "about-photon"
  } else if name == "q5" { "about-gluon" } else { "about-fermion" }
  if name in blue-cut or name in red-cut { base + "-cut" } else { base }
}

#let edge-map = (
  "about-fermion-cut": split-propagator(
    palette.accent,
    about-massive,
    flow: arrow(palette.ink, scale: 1.3),
  ),
  "about-gluon-cut": split-propagator(palette.ink, about-massless, shape: coil),
)

#let cut(solved, edges, paint) = overlays.cut-through(
  solved,
  edges,
  color: paint,
  thickness: 1.75pt,
  dash: (4.5pt, 3pt),
  overhang: 1.15,
  flag-scale: 1.6,
  show-puncture: false,
)

#render(
  input(particle),
  momentum-arrows: false,
  unit: 1.8,
  edge-map: edge-map,
  diagram-options: (
    node-fill: palette.surface,
    node-stroke: palette.ink + 1.7pt,
    node-radius: 0.2,
    draw-after: (solved, _) => {
      cut(solved, blue-cut, palette.cut-blue)
      cut(solved, red-cut, palette.cut-red)
      frame()
    },
  ),
)
