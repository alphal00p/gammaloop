// Shared inputs for the manual cover and the README.
#import "../lib.typ": *

#let M = mink(4)
#let B = bis(4)
#let (mu, nu) = (slot(M, 1), slot(M, 2))
#let p = vector("p")

// Evaluate the same two expressions that the source panel displays.
#let source = ```typ
#let t = trace(bis(4), cyclic(
  gamma(mu), gamma(p(1, M)),
  gamma(nu), gamma(p(2, M)),
))
#let r = simplify-algebra(t, contract: "dots")
```
#let (loop, expansion) = eval(
  source.text.replace("#let", "let") + "\n(t, r)",
  scope: (
    M: M, mu: mu, nu: nu, p: p, bis: bis, trace: trace, cyclic: cyclic,
    gamma: gamma, simplify-algebra: simplify-algebra,
  ),
)

#let adjoint = coad("Nadj")
#let fundamental = cof("N")
#let (a, b, c, d) = range(1, 5).map(n => slot(adjoint, n))
#let generator(index, i, j) = function("t")(
  index, slot(fundamental, i), slot(fundamental, j, dual: true),
)
#let f = function("f")
#let color-loop = mul(generator(a, 1, 2), generator(b, 2, 1))
#let color-factors = (
  mul(generator(a, 1, 2), generator(a, 2, 3)),
  color-loop,
  mul(f(a, c, d), f(b, c, d)),
)

// The two vertices carry the free indices of the traces. Draw the upper
// fermion arrow and the left vertex, then rotate both for the other half.
#let fermion-loop(r, ink, vertex, weight) = box(width: 2 * r, height: 2 * r, {
  place(center + horizon, circle(radius: r, stroke: ink + weight))
  for angle in (0deg, 180deg) {
    place(center + horizon, rotate(angle, box(width: 2 * r, height: 2 * r, {
      let tip = 2.2 * weight
      place(center + top, dy: -tip, polygon((0pt, 0pt), (2.5 * tip, tip), (0pt, 2 * tip), fill: ink))
      place(left + horizon, dx: -tip, circle(radius: tip, fill: vertex))
    })))
  }
})
