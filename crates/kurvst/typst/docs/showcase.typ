// README showcase. Render it from the repository root with:
// typst compile --root . -f png --ppi 220 \
//   crates/kurvst/typst/docs/showcase.typ crates/kurvst/typst/docs/showcase.png
#import "../src/lib.typ" as kurvst
#import "@preview/cetz:0.5.1" as cetz

#let green = rgb("#1f6f50")
#let blue = rgb("#355c9a")
#let red = rgb("#d72638")
#let guide = luma(175) + 0.6pt
#let muted = rgb("#5d6863")

#set document(title: "Kurvst showcase")
#set page(width: 160mm, height: auto, margin: 4mm, fill: white)
#set text(font: "Libertinus Serif", size: 9pt)
#show raw: set text(font: "DejaVu Sans Mono", size: 0.92em)

#let panel(title, caption, body) = block(
  width: 100%,
  height: 44mm,
  inset: 3.5mm,
  radius: 1.5mm,
  stroke: 0.6pt + rgb("#cfe0d8"),
  {
    text(weight: "bold", size: 10.5pt, fill: green, title)
    linebreak()
    text(size: 8pt, fill: muted, caption)
    align(center + horizon, block(height: 1fr, body))
  },
)

// Hobby spline, trimmed by arc length, with its transverse crossings.
#let splines = cetz.canvas(length: 11mm, {
  let points = ((0, 0.3), (1.2, 1.6), (2.7, 0.1), (4.1, 1.5), (5.4, 0.5))
  let spline = kurvst.hobby-spline(points)
  let trimmed = kurvst.trim(spline, start-outset: 0.7, end-outset: 0.7)
  let line = kurvst.cubic((0, 1.4), (1.8, 0.9), (3.4, 1.0), (5.4, 1.5))
  kurvst.to-cetz(spline, stroke: guide)
  kurvst.to-cetz(line, stroke: blue + 1.1pt)
  kurvst.to-cetz(trimmed, stroke: green + 1.8pt)
  for point in points {
    cetz.draw.circle(point, radius: 0.055, fill: white, stroke: muted + 0.7pt)
  }
  for hit in kurvst.intersections(trimmed, line) {
    cetz.draw.circle(hit.point, radius: 0.085, fill: red, stroke: white + 0.8pt)
  }
})

// Built-in patterns, a fitted coil, and a custom point pattern.
#let patterns = cetz.canvas(length: 11mm, {
  let base = kurvst.cubic((0, 0), (1.3, 0.35), (2.7, -0.35), (4, 0))
  let L = kurvst.length(base)
  let coil = kurvst.coil(fit-length: L, amplitude: 0.17, wavelength: 0.4)
  let pulse = (
    kind: "points",
    interpolation: "linear",
    points: (
      (at: 0, x: 0, y: 0),
      (at: 0.4, x: 0, y: 0),
      (at: 0.5, x: 0, y: 1),
      (at: 0.7, x: 0, y: -1),
      (at: 0.8, x: 0, y: 0),
      (at: 1, x: 0, y: 0),
    ),
  )
  let rows = (
    ("wave", blue, kurvst.pattern(base, pattern: "wave", amplitude: 0.13, wavelength: 0.5)),
    ("zigzag", red, kurvst.pattern(base, pattern: "zigzag", amplitude: 0.13, wavelength: 0.4)),
    ("coil", green, kurvst.pattern(
      base,
      pattern: coil,
      amplitude: 0.17,
      wavelength: L,
      samples-per-period: coil.points.len() - 1,
    )),
    ("custom", muted, kurvst.pattern(base, pattern: pulse, amplitude: 0.18, wavelength: 0.8)),
  )
  for (row, (name, paint, path)) in rows.enumerate() {
    cetz.draw.group({
      cetz.draw.translate(y: -0.65 * row)
      cetz.draw.content((-0.2, 0), raw(name), anchor: "east")
      kurvst.to-cetz(path, stroke: paint + 1.2pt)
    })
  }
})

// Fitted offsets on both sides, and a layer on the side of its label.
#let layers = cetz.canvas(length: 11mm, {
  let base = kurvst.hobby-spline(((0, 0.2), (1.5, 1.2), (3.4, 0.2), (5.2, 1.1)))
  for step in range(1, 4) {
    let paint = green.lighten(22% * (step - 1))
    kurvst.to-cetz(kurvst.parallel(base, distance: -0.16 * step), stroke: paint + 1.1pt)
  }
  kurvst.to-cetz(base, stroke: black + 1.4pt)
  let label = (3.55, 1.05)
  kurvst.to-cetz(
    kurvst.layer(base, offset: 0.24, length: 1.7, shift: 0.55, side-point: label),
    stroke: red + 1.3pt,
    mark: (end: ">", fill: red, scale: 0.8),
  )
  cetz.draw.content(label, text(fill: red, size: 11pt, $k$))
})

// One motif drawn with native curves and with CeTZ.
#let petal(angle) = {
  let turn(x, y) = (
    x * calc.cos(angle) - y * calc.sin(angle),
    x * calc.sin(angle) + y * calc.cos(angle),
  )
  kurvst.hobby-spline((
    turn(0.4, 0), turn(0.9, 0.36), turn(1.35, 0), turn(0.9, -0.36), turn(0.4, 0),
  ))
}
#let angles = range(0, 8).map(index => index * 45deg)
#let output = grid(
  columns: 2,
  column-gutter: 9mm,
  row-gutter: 1.5mm,
  box(width: 24mm, height: 24mm, {
    for angle in angles {
      place(center + horizon, place(kurvst.to-native(
        petal(angle),
        unit: 8.6mm,
        stroke: blue + 1.1pt,
      )))
    }
  }),
  box(width: 24mm, height: 24mm, align(center + horizon, cetz.canvas(length: 8.6mm, {
    for angle in angles {
      kurvst.to-cetz(
        petal(angle),
        fill: green.transparentize(72%),
        stroke: green + 1.1pt,
      )
    }
  }))),
  align(center, `to-native`),
  align(center, `to-cetz`),
)

#grid(
  columns: (1fr, 1fr),
  gutter: 4mm,
  panel([Splines by arc length], [`hobby-spline` · `trim` · `intersections`], splines),
  panel([Path patterns], [`wave` · `zigzag` · fitted `coil` · custom points], patterns),
  panel([Parallel paths], [`parallel` · `layer` with `side-point`], layers),
  panel([Native or CeTZ output], [one path dictionary, two renderers], output),
)
