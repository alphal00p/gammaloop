#import "../lib.typ": *

#set page(width: auto, height: auto, margin: 0pt)

#let equal(actual, expected) = assert.eq(inspect(actual), inspect(expected))
#let (M, B, V) = (mink(4), bis(4), euc(3))
#let (mu, nu, rho, sigma) = range(1, 5).map(n => slot(M, n))
#let (a, b, c) = range(1, 4).map(n => slot(B, n))
#let (p, q) = (vector("p"), vector("q"))
#let structural = simplify-algebra.with(gamma: false, color: false)

// Dirac traces and open chains.
#let dirac = trace(B, cyclic(gamma(mu), gamma(nu)))
#let dirac-value = mul(4, metric(M, mu, nu))
#equal(simplify-algebra(dirac), dirac-value)
#equal(
  simplify-algebra(chain(a, b, gamma(mu), gamma(nu), gamma(mu))),
  mul(-2, chain(a, b, gamma(nu))),
)
#equal(
  simplify-algebra(trace(B, cyclic(..(gamma(slot(mink("D"), 1)),) * 2))),
  mul(4, "D"),
)
#let descending = chain(a, b, gamma(nu), gamma(mu))
#equal(simplify-algebra(descending), descending)
#equal(
  simplify-algebra(descending, gamma-ordering: "canonical"),
  sub(
    mul(2, metric(M, mu, nu), metric(B, a, b)),
    chain(a, b, gamma(mu), gamma(nu)),
  ),
)
#equal(
  simplify-algebra(
    mul(gamma(a, c, mu), gamma(c, b, mu)), gamma-output: "chains",
  ),
  chain(a, b, gamma(mu), gamma(mu)),
)
#equal(simplify-algebra(dirac, gamma-evaluate-traces: false), dirac)

// Color traces, invariants, and the independence of both families.
#let (A, F) = (coad("Nadj"), cof("N"))
#let t = function("t")
#let T(n) = t(slot(A, n), "in", "out")
#let color = trace(F, cyclic(T(1), T(2)))
#let color-value = mul(function("idx")(2, F), metric(A, 1, 2))
#equal(simplify-algebra(color), color-value)
#equal(
  simplify-algebra(color, color-substitute-cof-dimension-invariants: true),
  div(metric(A, 1, 2), 2),
)
#equal(simplify-algebra(color, color-evaluate-traces: false), color)
#let both = mul(dirac, color)
#equal(simplify-algebra(both), mul(dirac-value, color-value))
#equal(simplify-algebra(both, color: false), mul(dirac-value, color))
#equal(simplify-algebra(both, gamma: false), mul(dirac, color-value))
#equal(structural(both), both)
#let open = mul(
  t(slot(A, 1), slot(F, 1), slot(F, 2, dual: true)),
  t(slot(A, 1), slot(F, 3), slot(F, 4, dual: true)),
)
#assert(
  inspect(simplify-algebra(open))
    != inspect(simplify-algebra(open, color-expand-fierz: false)),
)

// Contraction modes.
#let slashed = trace(B, cyclic(
  gamma(mu), gamma(p(1, M)), gamma(nu), gamma(p(2, M)),
))
#equal(
  simplify-algebra(slashed, contract: "dots"),
  to-dots(simplify-algebra(slashed)),
)
#equal(structural(mul(p(mu), q(mu)), contract: "dots"), dot(p(M), q(M)))
#let mixed = mul(
  metric(M, mu, nu), p(nu), metric(V, 1, 2), q(slot(V, 2)),
)
#let selected = structural.with(mixed, contract: "selected")
#equal(selected(representations: ()), mixed)
#equal(
  selected(representations: (V,)),
  mul(metric(M, mu, nu), p(nu), q(slot(V, 1))),
)
#equal(
  selected(representations: (M, V)), mul(p(mu), q(slot(V, 1))),
)
#equal(structural(mixed, contract: "none"), mixed)
#let factored = mul(
  add(metric(M, mu, nu), mul(p(mu), q(nu))), add(p(mu), q(mu)),
)
#equal(structural(factored, contract: "minimal"), factored)

// A custom representation reaches the engine through the option itself.
#let R = representation(
  "R", 4, namespace: "algebra_test", indices: ($r$, $s$),
)
#let custom = mul(metric(R, slot(R, 1), slot(R, 2, dual: true)), q(slot(R, 2)))
#equal(
  structural(custom, contract: "selected", representations: (R,)),
  q(slot(R, 1)),
)
#equal(selected(representations: (R,)), mixed)

// Levi-Civita tensors and their normalization.
#let eps = function("epsilon")
#let minkowski = eps(mu, nu, rho, sigma)
#let axial = trace(B, cyclic(
  gamma5(), gamma(mu), gamma(nu), gamma(rho), gamma(sigma),
))
#equal(simplify-algebra(axial), mul(4, minkowski))
#equal(
  simplify-algebra(axial, epsilon-convention: "imaginary-plus"),
  mul(-4, minkowski),
)
#let pair = mul(minkowski, eps(mu, nu, rho, slot(M, 5)))
#equal(simplify-algebra(pair), pair)
#for (convention, sign) in (
  "imaginary-minus": 1, "imaginary-plus": 1, "real-plus": -1, "real-minus": -1,
) {
  equal(
    structural(pair, epsilon: true, epsilon-convention: convention),
    mul(6 * sign, metric(M, sigma, slot(M, 5))),
  )
}
#equal(
  simplify-algebra(
    trace(B, function("ordered")(
      gamma5(), gamma(mu), gamma(nu), gamma(rho), gamma(sigma),
    )),
    gamma-scheme: "kks",
  ),
  mul(4, minkowski),
)

// The hatted slice of the BMHV scheme.
#let hat = mink(function("slice")("D", 4, "Dh"))
#let word = trace(B, cyclic(
  gamma5(), gamma(slot(hat, 1)), gamma5(), gamma(slot(hat, 2)),
))
#equal(simplify-algebra(word, gamma-scheme: "four-dimensional"), word)
#equal(
  simplify-algebra(word, gamma-scheme: "anticommuting-gamma5-pairs"),
  mul(-4, metric(hat, 1, 2)),
)
#for (full, extra) in (
  ("D", "Dh"),
  ($D$, symbol("Dh")),
  (symbol("D"), atom("Dh")),
  (math($D$), "Dh"),
) {
  let bmhv = simplify-algebra.with(
    gamma-scheme: "bmhv", bmhv-dimension: full, bmhv-hat-dimension: extra,
  )
  equal(bmhv(word), mul(4, metric(hat, 1, 2)))
  let mixed = trace(B, cyclic(gamma(slot(hat, 1)), gamma(p(mink("D")))))
  equal(bmhv(mixed), mul(4, p(slot(hat, 1))))
  equal(bmhv(mixed, bmhv-four-dimensional: ()), bmhv(mixed))
  equal(bmhv(mixed, bmhv-four-dimensional: (q,)), bmhv(mixed))
  // A vector function names its head. An explicit symbol needs the same tags.
  let tagged = symbol("p", tags: ("spenso::tensor", "spenso::rank1"))
  for vector in (p, tagged) {
    equal(bmhv(mixed, bmhv-four-dimensional: (vector,)), atom(0))
  }
}

// Output form and the step limit.
#let (x, y) = (symbol("x"), symbol("y"))
#let sum = mul(add(mul(x, p(mu)), mul(y, p(mu))), q(mu))
#let product = dot(p(M), q(M))
#let dots = structural.with(sum, contract: "dots")
#equal(dots(), add(mul(x, product), mul(y, product)))
#equal(dots(collect-factors: true), mul(add(x, y), product))
#equal(simplify-algebra(dirac, max-steps-per-domain: 0), dirac)
#equal(
  simplify-algebra(simplify-algebra(dirac, max-steps-per-domain: 0)),
  dirac-value,
)

// A configured engine exposes the same operation and defaults.
#let engine = init()
#equal((engine.simplify-algebra)(both), simplify-algebra(both))
#equal(
  (engine.simplify-algebra)(slashed, contract: "dots"),
  simplify-algebra(slashed, contract: "dots"),
)
