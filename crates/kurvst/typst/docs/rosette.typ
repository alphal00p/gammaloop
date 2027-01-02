#import "../src/lib.typ" as kurvst
#import "@preview/cetz:0.5.1" as cetz

#let night = rgb("#0b2d37")
#let paper = rgb("#f4f8f4")
#let rule = rgb("#c6d9ce")
#let subtitle = [Kurbo 2D curve geometry in Typst]

// Hobby splines are open. Fit repeated turns and take the middle loop so
// the handles meet at the top of the knot with the same tangent.
#let anchor(i) = {
  let angle = calc.rem(i, 5) * 72deg
  let radius = if calc.even(i) { 90 } else { 35 }
  (radius * calc.sin(angle), -radius * calc.cos(angle))
}
#let spline = kurvst.hobby-spline(range(-30, 41).map(anchor))
#let spans = kurvst.segments(spline).slice(30, 40).map(kurvst.from-cubic)
#let closed(parts) = kurvst.path(..parts, kurvst.close())
#let knot = closed(spans)
#let rails = (-7.9, 7.9).map(d => spans.map(s => kurvst.parallel(s, distance: d)))

// Five waves per lobe, or five half-waves per span. Fit one extra span at
// either end so the closing crest has neighbours on both sides. Split the
// finished curves at their extrema and discard just the two extra spans.
#let accuracy = 1e-10
#let wavelength = kurvst.length(knot, accuracy: accuracy) / 25
#let braid(phase) = kurvst.pattern(
  kurvst.path(spans.last(), ..spans, spans.first()),
  pattern: "wave", phase: phase, amplitude: 4.25, wavelength: wavelength,
  samples-per-period: 32, anchor-start: false, anchor-end: false, accuracy: accuracy,
  split-at: range(5, 56).map(i => i * wavelength / 2),
).parts.slice(1, -1)
#let gold = braid(calc.pi / 2)
#let mint = braid(-calc.pi / 2)

// One continuous ribbon runs from an underpass, over its neighbour and
// back under the next. Its ends lie inside the two crossing outlines.
#let rosette(size) = box(width: size, height: size, {
  let ribbon-width = 23.5
  let gap = 2.25
  let solid(path, width) = kurvst.to-cetz(
    kurvst.outline(path, width: width), close: true, stroke: none,
  )

  // Rejoin coincident endpoints after trimming so each open path gives
  // one closed outline, including along the fitted rails and waves.
  let trim(path, start, end) = kurvst.path(kurvst.trim(
    path, start-outset: start, end-outset: end, accuracy: accuracy,
  ))
  // Spans 9 and 1 pass under 4 and 6, one full turn away. Trim the
  // ribbon and each rail to those intersections before expanding them.
  let bridges = (spans.at(4), spans.at(6))
  let section(paths) = {
    let path = kurvst.path(paths.last(), paths.first(), paths.at(1))
    let (start, end) = bridges.map(over => kurvst.intersections(path, over).first().distance-a)
    trim(path, start, kurvst.length(path) - end)
  }
  let ribbon = section(spans)

  // Subtract the same two contours from every layer, so even the ends
  // of the thin strands follow the curved edges of the crossing ribbons.
  let cuts = bridges.map(over => solid(over, ribbon-width + 2 * gap)).join()
  let draw(path, paint, width) = cetz.draw.boolean(
    solid(path, width), cuts, op: "difference", stroke: none, fill: paint,
  )
  let emerald = gradient.radial(rgb("#045d51"), rgb("#1ba48a"), radius: 50%, relative: "parent")
  let edge = gradient.radial(rgb("#119b81"), rgb("#55ddbb"), radius: 50%, relative: "parent")
  let champagne = rgb("#ffe2a0")
  let frost = rgb("#b3ffdc")
  let border = rgb("#06564f")

  // Start and end on extrema inside the cuts. The five intervening
  // mint bridges cross gold on alternate half-waves.
  let waves(parts) = parts.slice(-4) + parts.slice(0, 7)
  let strand(parts, ink) = {
    let path = kurvst.path(..waves(parts))
    draw(path, border, 2.6)
    draw(path, ink, 1.4)
  }
  let lobe = cetz.canvas(length: size / 200, y: -1, {
    // Keep the knot's centre fixed when rotating the finished lobe.
    cetz.draw.hide(cetz.draw.rect((-102, -102), (102, 102)), bounds: true)
    draw(ribbon, rgb("#04504b"), ribbon-width)
    draw(ribbon, edge, 21.5)
    draw(ribbon, emerald, 16)
    for (rail, ink) in rails.zip((frost, champagne)) {
      draw(section(rail), ink, 0.9)
    }
    strand(mint, frost)
    strand(gold, champagne)
    let upper = waves(mint)
    for i in range(1, upper.len(), step: 2) {
      let bridge = upper.at(i)
      draw(trim(bridge, 2, 2), border, 2.6)
      draw(bridge, frost, 1.4)
    }
  })
  for i in range(5) {
    place(center + horizon, dy: size * 3%, rotate(i * 72deg, lobe))
  }
})
