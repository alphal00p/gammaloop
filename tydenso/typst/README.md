# Tydenso

Tydenso evaluates symbolic tensor expressions as Typst compiles a document.
It combines Spenso's tensor notation with Idenso's contraction, Dirac algebra,
and color simplification routines.

![Tydenso symbolic tensor algebra showcase](examples/showcase.png)

## Quickstart

A slot pairs an index with its representation. The same Minkowski slots
can appear in a metric contraction and a Dirac trace.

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
$ #to-typst(loop) = #to-typst(simplify-algebra(loop)) $
```

`contract` sums over the repeated index ν. The trace runs over bispinor
indices, leaving both Lorentz indices free and giving 4g<sup>μν</sup>.

Tensor constructors store the exact Symbolica expression (an *Atom*) in
the metadata of the rendered math. Changing the notation preserves the
expression used for subsequent calculations.

## Features

- Use built-in Minkowski, Euclidean, Lorentz, bispinor, and color
  representations or define a representation with its own dimension,
  duality, and index names.
- Simplify Dirac chains, convert between indexed contractions and scalar
  products, and reduce color structures to C<sub>F</sub>, C<sub>A</sub>,
  and T<sub>R</sub>.
- Customize tensor layouts or define Typst renderers for individual
  symbols, function calls, and families of tensors.
- Exchange Atom bytes with packages built on the same Symbolica release
  while preserving symmetries, attached notation, and index names.

## Documentation and examples

The [manual](manual.pdf) includes worked calculations and the API reference.
The [manual source](manual.typ) and [standalone examples](examples/) include
the code for the [showcase](examples/showcase.typ).

Tydenso is developed in [GammaLoop](https://github.com/alphal00p/gammaloop/tree/main/tydenso).

## Compatibility and licensing

Tydenso requires Typst 0.15.0 or newer. The bundled WebAssembly engine
runs inside the compiler without a separate Symbolica installation.

Tydenso's source is available under the [MIT license](LICENSE). The bundled
engine includes Spenso, Idenso, and Symbolica under their respective terms.
Tydenso's MIT license does not relicense Symbolica. Review
[Symbolica's license](https://symbolica.io/license/) before redistributing
or deploying the engine.
