#import "@preview/cetz:0.5.1" as cetz

// Fixed presentation geometry of the About page's double triangle, shared by
// the static illustration, every Cut Explorer frame and the interactive
// workbench (`lu_workbench.rs` in Linnest's playground kernel). The quark loop
// sits on an ellipse with these half axes; each arc bows out of its chord
// through the point equidistant from its vertices, so that its middle, where
// Linnest opens the cut gap, is where a cut through it passes.
#let (half-width, half-height) = (80 / 24, 49 / 24)
#let leg = 160 / 24
#let bow = 0.18
// Linnest's bare cut gap, `DEFAULT_CUT_GAP`.
#let cut-gap = 0.40

#let arc-anchor(sx, sy) = (
  sx * (half-width / 2 + bow * half-height),
  sy * (half-height / 2 + bow * half-width),
)

// DOT wants an ASCII minus, where `str` writes U+2212.
#let _number(value) = str(value).replace("\u{2212}", "-")
#let pin((x, y)) = "pos=\"" + _number(x) + "," + _number(y) + "!\""

#let arrow(paint, scale: 1.25) = (
  end: (
    symbol: ">",
    fill: paint,
    stroke: paint + 0.4pt,
    anchor: "center",
    shorten-to: auto,
  ),
  scale: scale,
)

// A cut propagator: two butt-capped halves the bare cut gap apart. A quark
// keeps its flow arrow on the middle of its first half, clear of the gap.
#let split-propagator(paint, thickness, shape: (:), flow: none) = {
  let half = (
    (stroke: (paint: paint, thickness: thickness, cap: "butt"), split-gap: cut-gap)
      + shape
  )
  if flow != none {
    half += (mark: flow, mark-position: 0.5, mark-orientation: "edge")
  }
  (source: half, sink: half, label: none)
}

// Invisible frame giving every rendering of the graph one viewBox.
#let frame() = cetz.draw.rect(
  (-leg - 0.35, -half-height - 1.4),
  (leg + 0.35, half-height + 1.4),
  stroke: none,
  fill: none,
)

// GammaLoop's double-triangle test supergraph with fixed vertex positions and
// `particle(name)` styling each edge. The topology remains owned by the test
// resource; only website particle styles and presentation coordinates are
// attached here.
#let input(particle) = {
  let quark(name, anchor) = (
    "particle=\"" + particle(name) + "\", name=" + name + ", " + pin(anchor)
  )
  (
    read("../../../../tests/resources/graphs/double_triangle.dot")
      .replace("v1;", "v1 [label=\"\", hidden=true, " + pin((-leg, 0)) + "];")
      .replace("v2;", "v2 [label=\"\", hidden=true, " + pin((leg, 0)) + "];")
      .replace("\nv3 [", "\nv3 [label=\"\", " + pin((-half-width, 0)) + ", ")
      .replace("\nv4 [", "\nv4 [label=\"\", " + pin((0, half-height)) + ", ")
      .replace("\nv5 [", "\nv5 [label=\"\", " + pin((half-width, 0)) + ", ")
      .replace("\nv6 [", "\nv6 [label=\"\", " + pin((0, -half-height)) + ", ")
      .replace(
        "pdg=1000, name=p1, mom=p1",
        "particle=\"" + particle("p1") + "\", name=p1, mom=p1, "
          + pin((-(leg + half-width) / 2, 0)),
      )
      .replace(
        "pdg=1000, name=p2, mom=p2",
        "particle=\"" + particle("p2") + "\", name=p2, mom=p2, "
          + pin(((leg + half-width) / 2, 0)),
      )
      .replace("pdg=1000, name=q1", quark("q1", arc-anchor(-1, 1)))
      .replace("pdg=1000, name=q2", quark("q2", arc-anchor(1, 1)))
      .replace("pdg=1000, name=q3", quark("q3", arc-anchor(1, -1)))
      .replace("pdg=1000, name=q4", quark("q4", arc-anchor(-1, -1)))
      .replace("pdg=1000, name=q5", quark("q5", (0, 0)))
  )
}
