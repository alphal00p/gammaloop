// The hero image of the package README. Regenerate `showcase.png` with
//
//   typst compile --root . --ignore-system-fonts --ppi 220 \
//     typst/examples/showcase.typ typst/examples/showcase.png
//
// from the `tydenso` directory. Every formula is computed by the package.
#import "../lib.typ": *

#let accent = rgb("#704b7c")
#let muted = rgb("#61616b")
#let rule-color = rgb("#d7cfda")

#set page(width: 430pt, height: auto, margin: 12pt, fill: white)
#set text(font: "Libertinus Serif", size: 9.5pt)
#set par(leading: 0.5em)

#let panel(title, caption, body) = block(
  width: 100%,
  height: 100%,
  inset: 9pt,
  radius: 4pt,
  stroke: 0.6pt + rule-color,
)[
  #text(size: 10.5pt, weight: "bold", fill: accent, title) \
  #text(size: 8pt, fill: muted, caption)
  #v(1fr)
  #body
  #v(1fr)
]
#let arrow = text(fill: accent, $arrow.r.long$)
#let step(before, after) = (
  $ #to-typst(before) $, $ #arrow $, $ #to-typst(after) $,
)
#let steps(..rows) = align(center + horizon, grid(
  columns: (auto, auto, auto),
  column-gutter: 7pt,
  row-gutter: 9pt,
  align: (right + horizon, center + horizon, left + horizon),
  ..rows.pos().flatten(),
))

// Metric contraction and Dirac algebra.
#let M = mink(4)
#let B = bis(4)
#let (mu, nu, rho, sigma) = range(1, 5).map(n => slot(M, n))
#let p = vector("p")
#let q = vector("q")
#let metrics = mul(metric(M, mu, nu), metric(M, nu, rho), p(rho))
#let scalar = mul(p(1, mu), q(2, mu))
#let short-trace = trace(B, cyclic(gamma(mu), gamma(nu)))
#let sandwich = chain(slot(B, 1), slot(B, 2), gamma(mu), gamma(nu), gamma(mu))

// Spenso chains and color algebra.
#let u = vector("u")
#let v-spinor = vector("v")
#let line = chain(u(1, B), v-spinor(2, B), gamma(mu), gamma(p(3, M)), gamma(nu))
#let adjoint = coad(8)
#let fundamental = cof(3)
#let (a, b, c, d) = range(1, 5).map(n => slot(adjoint, n))
#let generator(index, from, to) = function("t")(
  index, slot(fundamental, from), slot(fundamental, to, dual: true),
)
#let f = function("f")
#let quark-line = mul(generator(a, 1, 2), generator(a, 2, 3))
#let quark-loop = mul(generator(a, 1, 2), generator(b, 2, 1))
#let gluon-loop = mul(f(a, c, d), f(b, c, d))

// One tensor in three notations.
#let L = lor(4)
#let A = tensor("A", namespace: "showcase")
#let k = vector("k", namespace: "showcase")
#let same-tensor = A(slot(L, 1), k(1, L), slot(L, 2), slot(L, 3, dual: true))
#let layouts = ("ports", "schoonschip", "call")

#grid(
  columns: (1fr, 1fr),
  rows: (128pt, 74pt),
  gutter: 8pt,
  panel[Contract and trace][Metrics, scalar products, and Dirac matrices][
    #steps(
      step(metrics, contract(metrics)),
      step(scalar, to-dots(contract(scalar))),
      step(short-trace, simplify-gamma(short-trace)),
      step(sandwich, simplify-gamma(sandwich)),
    )
  ],
  panel[Chains and color][Spinor lines, generators, and structure constants][
    #align(center, $ #to-typst(line) $)
    #v(1fr)
    #steps(
      step(quark-line, simplify-color(quark-line)),
      step(quark-loop, simplify-color(quark-loop)),
      step(gluon-loop, simplify-color(gluon-loop)),
    )
  ],
  grid.cell(colspan: 2, panel[Your notation][One tensor, three values of `tensor-layout`][
    #align(center, grid(
      columns: (1fr,) * layouts.len(),
      row-gutter: 6pt,
      ..layouts.map(name => $ #to-typst(same-tensor, notation: notation(tensor-layout: name)) $),
      ..layouts.map(name => text(size: 7.5pt, fill: muted, raw(name))),
    ))
  ]),
)
