#import "../../shared.typ": source-link

#let showcase-first-diagram = [
= A first diagram

This tour follows the FeynKit pipeline, `Model -> Process -> FeynmanDiagramSet -> FeynmanDiagram / Amplitude`, through `import symbolica.community.hepkit as hep`. Generate a one-loop one-particle-irreducible vertex correction with `process.generate_diagrams(loops=1, one_pi=True, name_prefix="D")`, inspect its generation report and edges, assemble its complete loop integrand, and square the tree-level amplitude returned by `process.amplitude(loops=0)` into Mandelstam invariants.

#context if target() == "html" {
  html.elem("div", attrs: (
    class: "live-notebook",
    "data-notebook": "00_quickstart_marimo",
    "aria-label": "FeynKit: A first diagram",
  ))[
    #html.elem("p", attrs: (class: "live-notebook-fallback"))[
      Enable JavaScript to edit this example here, or open the
      #source-link("examples/notebooks/feynkit/00_quickstart_marimo.py", label: "notebook source")
      to run it locally.
    ]
  ]
} else {
  [The online guide includes an interactive notebook. Open the
  #source-link("examples/notebooks/feynkit/00_quickstart_marimo.py", label: "notebook source")
  to run it locally.]
}

== What to explore

Change the process or loop order and compare the resulting diagrams and expressions. The model and graph stay typed throughout, while numerators, denominators and squared matrix elements remain native Symbolica expressions. Continue with #link("guides/showcases/amplitudes/")[amplitudes and squared matrix elements] for a spin-summed QED calculation.

== Run locally

From a checkout, use a Python environment containing the shared Symbolica host and the
notebook dependencies. The #link("guides/showcases/")[showcase gallery] gives the setup.

// docs-example: syntax
```sh
just notebook feynkit/00_quickstart_marimo /path/to/python
```

Continue with the #link("guides/showcases/")[other FeynKit showcases] or the
#link("reference/python/feynkit-community/")[Python API reference].
]
