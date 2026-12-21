#import "../../../../crates/linnest/typst/src/lib.typ": graph
#import "../../../../crates/linnest/typst/src/render/layout.typ" as renderer
#import "@preview/cetz:0.5.1" as cetz
#import "../../../../assets/embedded/drawing/templates/layout-core.typ": (
  bind-layout,
)
#import "../../../../assets/embedded/drawing/templates/physics-edge-style.typ" as physics
#import "../../../../assets/embedded/drawing/templates/physics-edge-style.typ": (
  coil, massless, sink-stroke, source-stroke, wave,
)

// Linnest Cut Explorer frames for the portal hero. One source renders every
// Cutkosky cut of GammaLoop's double-triangle test supergraph; the portal
// stacks the frames and switches between them. Every frame shares the same
// fixed vertex positions and invisible bounding-box anchors, so all eight SVGs
// have one viewBox and the supergraph stays still while the cut moves.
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

// Cut index -> cut propagators, cut family and cubic contour (start, end,
// start control, end control) in Linnest layout coordinates.
#let cuts = (
  "0": (
    edges: ("q1", "q4"),
    kind: "virtual",
    contour: ("-1.45,3.8", "-1.45,-3.8", "-2.85,1.7", "-2.85,-1.7"),
  ),
  "1": (
    edges: ("q1", "q5", "q3"),
    kind: "real",
    contour: ("-3.0,3.8", "3.0,-3.8", "-0.95,1.75", "0.95,-1.75"),
  ),
  "2": (
    edges: ("q2", "q5", "q4"),
    kind: "real",
    contour: ("3.0,3.8", "-3.0,-3.8", "0.95,1.75", "-0.95,-1.75"),
  ),
  "3": (
    edges: ("q2", "q3"),
    kind: "virtual",
    contour: ("1.45,3.8", "1.45,-3.8", "2.85,1.7", "2.85,-1.7"),
  ),
)
#if cut not in cuts { panic("double-triangle cut must be 0, 1, 2 or 3") }
#let active = cuts.at(cut)
#let cut-paint = palette.at(active.kind)

#let arrow-mark(paint) = (
  fermion-arrow: true,
  fermion-arrow-mark: (
    end: (
      symbol: ">",
      fill: paint,
      stroke: paint + 0.4pt,
      anchor: "center",
      shorten-to: auto,
    ),
    scale: 1.25,
  ),
)

#let propagator(paint, thickness, shape: (:)) = (
  source: source-stroke(c: paint, thickness: thickness) + shape,
  sink: sink-stroke(c: paint, thickness: thickness) + shape,
  label: none,
)

#let edge-map = (
  "cut-photon": propagator(palette.muted, 1.25pt, shape: wave),
  "cut-fermion": propagator(palette.ink, 1.65pt) + arrow-mark(palette.ink),
  "cut-fermion-on": propagator(cut-paint, 2.35pt) + arrow-mark(cut-paint),
  "cut-gluon": propagator(palette.ink, 1.2pt, shape: coil),
  "cut-gluon-on": propagator(cut-paint, 1.75pt, shape: coil),
)

#let default-edge = propagator(palette.ink, massless)

#let edge-style = (map: edge-map, default-edge: default-edge)

#let _point(value) = {
  let coordinates = str(value).trim("\"").split(",").map(value => float(
    value.trim(),
  ))
  (coordinates.at(0), coordinates.at(1))
}

#let _hidden(node) = node.at("hidden", default: false) in (true, "true")

#let node-style(node) = if _hidden(node) {
  (radius: 0, fill: none, stroke: none)
} else {
  (:)
}

#let draw-node(node, box) = {
  if node.at("cut_curve", default: none) != none {
    cetz.draw.bezier(
      _point(node.at("cut_start")),
      _point(node.at("cut_end")),
      _point(node.at("cut_control_start")),
      _point(node.at("cut_control_end")),
      stroke: (
        paint: cut-paint,
        thickness: 2.35pt,
        dash: (5pt, 3.5pt),
        cap: "round",
      ),
    )
  } else if node.at("bbox", default: none) != none {
    // Invisible anchor fixing the shared viewBox of every cut frame.
    cetz.draw.circle(
      _point(node.at("bbox")),
      radius: 0.01,
      stroke: none,
      fill: none,
    )
  } else if not _hidden(node) {
    cetz.draw.circle(
      box.center,
      name: box.name,
      radius: 0.22,
      fill: palette.surface,
      stroke: palette.ink + 1.65pt,
    )
  }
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
  ),
)

#let particle(name, base) = if name in active.edges {
  "cut-" + base + "-on"
} else {
  "cut-" + base
}

#let (start, end, control-start, control-end) = active.contour
#let overlay = (
  "cut_active [label=\"\", hidden=true, cut_curve="
    + active.kind
    + ", cut_start=\""
    + start
    + "\", cut_end=\""
    + end
    + "\", cut_control_start=\""
    + control-start
    + "\", cut_control_end=\""
    + control-end
    + "\", pos=\"0,0!\"];\n"
    + "bb_tl [label=\"\", hidden=true, bbox=\"-8.5,4.1\", pos=\"0,0!\"];\n"
    + "bb_br [label=\"\", hidden=true, bbox=\"8.5,-4.1\", pos=\"0,0!\"];\n"
)

// The topology remains owned by GammaLoop's test resource; only website
// particle styles and fixed presentation coordinates are attached here.
#let input = (
  read("../../../../tests/resources/graphs/double_triangle.dot")
    .replace("v1;", "v1 [label=\"\", hidden=true, pos=\"-8.2,0!\"];")
    .replace("v2;", "v2 [label=\"\", hidden=true, pos=\"8.2,0!\"];")
    .replace("\nv3 [", "\nv3 [label=\"\", pos=\"-4,0!\", ")
    .replace("\nv4 [", "\nv4 [label=\"\", pos=\"0,2.35!\", ")
    .replace("\nv5 [", "\nv5 [label=\"\", pos=\"4,0!\", ")
    .replace("\nv6 [", "\nv6 [label=\"\", pos=\"0,-2.35!\", ")
    .replace(
      "v1 -> v3 [pdg=1000, name=p1, mom=p1];",
      "v1 -> v3 [particle=\"cut-photon\", name=p1, mom=p1, pos=\"-6.1,0!\"];",
    )
    .replace(
      "v5 -> v2 [pdg=1000, name=p2, mom=p2];",
      "v5 -> v2 [particle=\"cut-photon\", name=p2, mom=p2, pos=\"6.1,0!\"];",
    )
    .replace(
      "v3 -> v4 [pdg=1000, name=q1];",
      "v3 -> v4 [particle=\""
        + particle("q1", "fermion")
        + "\", name=q1, pos=\"-2.1,2.2!\"];",
    )
    .replace(
      "v4 -> v5 [pdg=1000, name=q2];",
      "v4 -> v5 [particle=\""
        + particle("q2", "fermion")
        + "\", name=q2, pos=\"2.1,2.2!\"];",
    )
    .replace(
      "v5 -> v6 [pdg=1000, name=q3, lmb_index=0];",
      "v5 -> v6 [particle=\""
        + particle("q3", "fermion")
        + "\", name=q3, lmb_index=0, pos=\"2.1,-2.2!\"];",
    )
    .replace(
      "v6 -> v3 [pdg=1000, name=q4];",
      "v6 -> v3 [particle=\""
        + particle("q4", "fermion")
        + "\", name=q4, pos=\"-2.1,-2.2!\"];",
    )
    .replace(
      "v4 -> v6 [pdg=1000, name=q5, lmb_index=1];",
      "v4 -> v6 [particle=\""
        + particle("q5", "gluon")
        + "\", name=q5, lmb_index=1, pos=\"0,0!\"];",
    )
    .replace("\n}", "\n" + overlay + "}\n")
)

#set page(width: auto, height: auto, margin: (x: 2mm, y: 1.5mm), fill: none)
#set text(fill: palette.ink)

#let (g,) = graph.parse(input)
#context layout(
  g,
  columns: 1,
  unit: 1.5,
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
