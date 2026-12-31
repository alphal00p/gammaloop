# Tydenso

**Symbolic tensor algebra inside Typst.** Write indexed tensors as ordinary
math, contract and simplify them while the document compiles, and typeset the
result in the notation you choose.

![Tydenso symbolic tensor algebra showcase](examples/showcase.png)

## Quickstart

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

The integer slots `1` and `2` print as μ and ν, and the two results are
p<sup>μ</sup> and 4g<sup>μν</sup>.

## Highlights

- **Representations with index palettes.** Minkowski, Euclidean, Lorentz,
  bispinor, and color representations are built in. Define your own with a
  dimension, a duality, and the index names to print.
- **Math in, exact algebra out.** Tensor calls are readable Typst math that
  carries its exact Symbolica expression, so nothing is guessed from
  appearance.
- **Physics transformations.** Contract metrics, evaluate Dirac traces and
  chains, reduce color structures to C<sub>F</sub>, C<sub>A</sub>, and
  T<sub>R</sub>, and move between indices and scalar products.
- **Notation you control.** Switch tensor layouts or restyle any symbol, call,
  or family of tensors with ordinary Typst functions.
- **Lossless exchange with Symbolica.** Expressions are Symbolica Atom
  payloads. Packages built on the same Symbolica release can pass them back and
  forth without losing symmetries, notation, or index names.

## Documentation and examples

- [`manual.pdf`](manual.pdf) is the user manual, with worked examples and the
  complete API reference. Its source is [`manual.typ`](manual.typ).
- [`examples/`](examples/) holds complete documents, including the
  [source of the image above](examples/showcase.typ).
- Tydenso is developed in
  [GammaLoop](https://github.com/alphal00p/gammaloop/tree/main/tydenso), where
  issues and contributions are welcome.

## Compatibility and licensing

Tydenso requires Typst 0.15.0 or newer. It runs entirely inside the compiler as
a WebAssembly plugin, so there is nothing else to install.

Tydenso's own source is released under the [MIT license](LICENSE). The bundled
WebAssembly engine also contains Spenso, Idenso, and Symbolica, whose upstream
license terms continue to apply. In particular, the MIT license does not
relicense Symbolica: read
[Symbolica's license](https://symbolica.io/license/) before redistributing or
deploying the engine.
