// Match the italic's x-height to Hanken and let the K set the line height.
#let wordmark = {
  set text(weight: 800, tracking: -0.015em)
  [Kurv]
  h(-0.14em)
  text(
    font: "Libertinus Serif", style: "italic", weight: "bold", fill: rgb("#199f85"),
    size: 1.14em, tracking: -0.05em, top-edge: 0pt,
  )[st]
}
