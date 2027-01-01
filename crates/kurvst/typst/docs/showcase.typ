// From the repository root:
// typst compile --ignore-system-fonts --font-path docs/assets/fonts --creation-timestamp 0 --root . -f png --ppi 220 \
//   crates/kurvst/typst/docs/showcase.typ crates/kurvst/typst/docs/showcase.png
#import "../src/lib.typ" as kurvst
#import "@preview/cetz:0.5.1" as cetz
#import "rosette.typ": night, paper, rule, subtitle, rosette
#import "wordmark.typ": wordmark

#let emerald = rgb("#087860")
#let amber = rgb("#b4601d")
#let blue = rgb("#27597f")
#let mono = text.with(font: "DejaVu Sans Mono", size: 8.8pt)

#set document(title: "Kurvst showcase")
#set page(width: 523.6pt, height: 301pt, margin: 0.6pt, fill: none)
#set text(font: "Libertinus Serif", fill: night)
#set par(leading: 0pt)

#let rail = kurvst.hobby-spline(((0, 0), (1.4, 0.38), (3.75, -0.34), (5.4, 0.07)))
#let L = kurvst.length(rail)
#let loops = kurvst.coil(fit-length: L, amplitude: 0.185, wavelength: 0.41)
#let pulse = (
  kind: "points", interpolation: "linear",
  points: (0, 0, 0.25, -0.2, 1, -0.65, 0, 0, 0).map(y => (x: 0, y: y)),
)

// Keep the same spline visible behind each pattern to show how the
// spacing and orientation follow the bend.
#let sample(pattern, amplitude, wavelength, samples, ink) = cetz.canvas(length: 32pt, {
  let path = kurvst.pattern(
    rail, pattern: pattern, amplitude: amplitude, wavelength: wavelength,
    samples-per-period: samples,
  )
  kurvst.to-cetz(rail, stroke: rgb("#b3c7c2") + 0.55pt)
  kurvst.to-cetz(path, stroke: (paint: ink, thickness: 1.35pt, cap: "round", join: "round"))
  for end in (kurvst.points(rail).first(), kurvst.points(rail).last()) {
    cetz.draw.circle(end, radius: 0.07, fill: paper, stroke: night + 0.95pt)
  }
})

#let momentum = cetz.canvas(length: 32pt, {
  for i in range(1, 4) {
    kurvst.to-cetz(kurvst.parallel(rail, distance: -0.11 * i),
      stroke: emerald.lighten(i * 18%) + 0.9pt)
  }
  kurvst.to-cetz(rail, stroke: night + 1.45pt)
  let label = (3.55, 0.44)
  let arrow = kurvst.layer(rail, offset: 0.31, length: 2.45, shift: 0.68, side-point: label)
  kurvst.to-cetz(arrow, stroke: amber + 1.3pt, mark: (end: ">", fill: amber, scale: 0.85))
  cetz.draw.content(label, text(fill: amber, size: 12pt, $k$))
})

#let plate = block(width: 100%, height: 100%, fill: night, radius: (left: 12pt), {
  place(center + horizon, rosette(196pt))
})

#let specimens = block(width: 100%, height: 100%, inset: (x: 19pt, y: 16pt), {
  let title = text.with(font: ("Hanken Grotesk", "Libertinus Serif"))
  place(top + left, title(size: 36pt, wordmark))
  place(top + left, dy: 37pt, title(size: 14pt, weight: 500, fill: emerald, subtitle))
  place(top + left, dy: 61pt, line(length: 100%, stroke: rule + 0.6pt))
  place(bottom + left, dy: 6pt, grid(
    columns: (1fr, auto), rows: (52pt,) * 4, align: (left + horizon, center + horizon),
    mono[coil], sample(loops, 0.185, L, loops.points.len() - 1, emerald),
    mono[wave], sample("wave", 0.18, L / 9, 24, blue),
    mono[points], sample(pulse, 0.23, L / 7, 8, amber),
    mono[layer], momentum,
  ))
})

#block(width: 100%, height: 100%, radius: 12pt, fill: paper, stroke: 0.85pt + rule,
  grid(columns: (240pt, 1fr), rows: (1fr,), plate, specimens),
)
