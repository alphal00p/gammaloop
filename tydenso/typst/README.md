# Tydenso

**Symbolic tensor algebra inside Typst.** Write an expression in ordinary
Typst math and let Tydenso simplify it as your document compiles. You can
typeset both sides of the calculation in your own notation.

![Tydenso symbolic tensor algebra showcase](examples/showcase.png)

## Quickstart

Let's contract a Minkowski metric with a vector. Then we'll use the same two
indices to take the trace of a pair of gamma matrices.

```typ
#import "@preview/tydenso:0.1.0": *

#let M = mink(4)
#let mu = slot(M, 1)
#let nu = slot(M, 2)
#let p = vector("p")

// Contract a Minkowski metric with a vector.
#let before = math($#metric(M, mu, nu) #p(nu)$)
$ #to-typst(before) = #to-typst(contract(before)) $

// Evaluate a Dirac trace.
#let loop = trace(bis(4), cyclic(gamma(mu), gamma(nu)))
$ #to-typst(loop) = #to-typst(simplify-gamma(loop)) $
```

Notice how the slots `1` and `2` appear as μ and ν. In the first line, ν
occurs twice and drops out on contraction, leaving p<sup>μ</sup>. In the
trace, both indices remain free and we get 4g<sup>μν</sup>.

Each tensor call carries its exact Symbolica expression along with the math
you see. That lets you change how a tensor looks without changing the algebra.

## What else can I do?

- Use the built-in Minkowski, Euclidean, Lorentz, bispinor, and color
  representations, or choose a dimension, duality, and index names of your own.
- Simplify Dirac chains, switch between indexed contractions and scalar
  products, or reduce color structures to C<sub>F</sub>, C<sub>A</sub>, and
  T<sub>R</sub>.
- Switch tensor layouts or use a Typst function to restyle a symbol, a whole
  call, or a family of tensors.
- Pass expressions between packages built on the same Symbolica release.
  The Atom bytes preserve symmetries, notation, and index names on the round trip.

## Documentation and examples

The [manual](manual.pdf) walks you through the calculations and includes the
full API reference. You can read its [source](manual.typ) or try one of the
[complete examples](examples/), including the [drawing above](examples/showcase.typ).

We welcome issues and contributions in
[GammaLoop](https://github.com/alphal00p/gammaloop/tree/main/tydenso).

## Compatibility and licensing

You'll need Typst 0.15.0 or newer. The WebAssembly plugin runs inside the
compiler, so there's nothing else to install.

Tydenso's own source is available under the [MIT license](LICENSE). The bundled
engine also includes Spenso, Idenso, and Symbolica. Their upstream terms still
apply, and Tydenso's MIT license does not relicense Symbolica. Please read
[Symbolica's license](https://symbolica.io/license/) before redistributing or
deploying the engine.
