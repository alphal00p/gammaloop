// From the repository root:
// typst compile --ignore-system-fonts --font-path docs/assets/fonts --creation-timestamp 0 --root tydenso/typst -f png --ppi 220 \
//   tydenso/typst/examples/showcase.typ tydenso/typst/examples/showcase.png
#import "../lib.typ": *
#import "reductions.typ": M, B, mu, nu, p, source, loop, expansion, color-factors, fermion-loop

#let plum = rgb("#704b7c")
#let ink = rgb("#252638")
#let jade = rgb("#096c62")
#let paper = rgb("#f7f3f8")
#let hairline = rgb("#dacdde")
#let title-font = ("Hanken Grotesk", "Libertinus Serif")
#let mono = text.with(font: "DejaVu Sans Mono", size: 8pt)

#set document(title: "Tydenso showcase")
#set page(width: 523.6pt, height: 301pt, margin: 0.6pt, fill: none)
#set text(font: "Libertinus Serif", size: 11pt, fill: ink)
#set par(spacing: 0pt, leading: 0pt)

// The two vertices on the fermion loop carry the free indices of the trace.
#let diagram = box(width: 82pt, height: 30pt, {
  for dx in (0pt, 55pt) {
    place(top + left, dx: dx, dy: 15pt, curve(
      curve.move((0pt, 0pt)),
      ..range(6).map(i => {
        let y = if calc.even(i) { -3.6pt } else { 3.6pt }
        curve.cubic((i * 4.5pt + 1.5pt, y), (i * 4.5pt + 3pt, y), ((i + 1) * 4.5pt, 0pt))
      }),
      stroke: plum + 1.05pt,
    ))
  }
  place(center + horizon, fermion-loop(14pt, plum, jade, 1.05pt))
})

#let header = grid(columns: (auto, 1fr, auto), column-gutter: 12pt, align: horizon,
  text(font: title-font, size: 32pt, weight: "bold", fill: plum, tracking: -0.025em)[Tydenso],
  text(font: title-font, size: 13.5pt)[Symbolic tensor algebra inside Typst],
  diagram,
)

#let code = block(width: 100%, height: 100%, radius: 7pt, fill: ink, inset: (x: 13pt), {
  set text(font: "DejaVu Sans Mono", size: 8.1pt, fill: rgb("#f2f0f7"))
  show regex("#let"): set text(fill: rgb("#efb6fc"))
  show regex("trace|bis|cyclic|gamma|simplify-algebra"): set text(fill: rgb("#86e6d0"))
  show regex("[0-9]"): set text(fill: rgb("#ffce86"))
  align(left + horizon, stack(dir: ttb, spacing: 6pt,
    ..source.text.split("\n").map(line => text(line.replace(" ", "\u{a0}"))),
  ))
})

#let trace-panel = block(width: 100%, height: 100%, fill: rgb("#ede5f1"), radius: 7pt, {
  grid(columns: (252pt, 1fr), rows: (1fr,), align: center + horizon,
    code,
    stack(dir: ttb, spacing: 9pt,
      text(size: 16pt)[$#to-typst(loop)$],
      text(size: 13.5pt, fill: jade)[$= #to-typst(expansion)$],
    ),
  )
  place(left + horizon, dx: 241pt, circle(radius: 11pt, stroke: paper + 2pt, fill: plum,
    align(center + horizon, text(size: 13pt, fill: white)[$arrow.r$])))
})

#let u = vector("u")
#let spinor = vector("v")
#let open = chain(u(1), spinor(2), gamma(mu), gamma(p(3, M)), gamma(nu), projm())
#let D = mink("D")
#let g = gamma(slot(D, 1))
#let sandwich = chain(slot(B, 1), slot(B, 2), g, gamma(slot(D, 2)), g)
#let step(expr, reduce) = (
  to-typst(expr), text(fill: plum, $arrow.r.long$), text(fill: jade, to-typst(reduce(expr))),
)

#let algebra = grid(
  columns: (1fr, auto, 1fr), rows: (22pt, 24pt, 3pt, 21pt, 20pt, 20pt),
  column-gutter: 10pt, align: (right + horizon, center + horizon, left + horizon),
  grid.cell(colspan: 3, align: center + horizon, to-typst(open)),
  ..step(sandwich, simplify-algebra),
  grid.cell(colspan: 3, align: center + horizon, line(length: 100%, stroke: 0.5pt + hairline)),
  ..color-factors.map(expr => step(expr, simplify-algebra)).flatten(),
)

// One Atom, four document-local renderings.
#let L = lor(4)
#let A = tensor("A", namespace: "showcase")
#let k = vector("k", namespace: "showcase")
#let tensor-example = A(slot(L, 1), k(1, L), slot(L, 2), slot(L, 3, dual: true))
#let layouts = (
  ports: notation(),
  schoonschip: notation(tensor-layout: "schoonschip"),
  call: notation(tensor-layout: "call"),
  custom: notation(heads: ("showcase::A": $cal(F)$), with-dim: true),
)
#let lettering = grid(
  columns: (auto, 1fr), rows: (26pt,) * 4, align: (left + horizon, center + horizon),
  ..layouts.pairs().map(((name, style)) => (
    box(radius: 3pt, inset: (x: 5pt, y: 3pt), fill: paper, mono(fill: plum, name)),
    text(size: 12pt, fill: if name == "custom" { jade } else { ink },
      to-typst(tensor-example, notation: style)),
  )).flatten(),
)

#let panel(title, body) = block(width: 100%, height: 100%, fill: white,
  stroke: 0.55pt + hairline, radius: 7pt, inset: (x: 13pt, y: 10pt), {
    text(font: title-font, size: 13pt, fill: plum, weight: "bold", title)
    v(6pt)
    body
  })

#block(width: 100%, height: 100%, radius: 12pt, fill: paper, stroke: 0.85pt + hairline,
  inset: (x: 15pt, y: 13pt), grid(
    columns: (1fr, 1fr), rows: (32pt, 80pt, 1fr), gutter: 10pt,
    grid.cell(colspan: 2, header),
    grid.cell(colspan: 2, trace-panel),
    panel[Dirac chains and color algebra][#algebra],
    panel[One tensor, four notations][#lettering],
  ),
)
