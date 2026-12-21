#import "../../shared.typ": source-link

#let showcase-tensor-reduction = [
= Vacuum tensor reduction

Distinguish integrated and external momenta, preserve the symbolic dimension, and use contraction symmetry to reduce the numerator of a two-loop gluon vacuum graph.

#context if target() == "html" {
  html.elem("div", attrs: (
    class: "live-notebook",
    "data-notebook": "07_tensor_reduction_marimo",
    "aria-label": "FeynKit: Vacuum tensor reduction",
  ))[
    #html.elem("p", attrs: (class: "live-notebook-fallback"))[
      Enable JavaScript to edit this example here, or open the
      #source-link("examples/notebooks/feynkit/07_tensor_reduction_marimo.py", label: "notebook source")
      to run it locally.
    ]
  ]
} else {
  [The online guide includes an interactive notebook. Open the
  #source-link("examples/notebooks/feynkit/07_tensor_reduction_marimo.py", label: "notebook source")
  to run it locally.]
}

== What to explore

Compare symbolic projectors of different ranks, then inspect the scalar graph terms. The projection is valid under Lorentz-invariant vacuum integration; it is not an identity of the original unintegrated numerator.

== Run locally

From a checkout, use a Python environment containing the shared Symbolica host and the
notebook dependencies. The #link("guides/showcases/")[showcase gallery] gives the setup.

// docs-example: syntax
```sh
just notebook feynkit/07_tensor_reduction_marimo /path/to/python
```

Continue with the #link("guides/showcases/")[other FeynKit showcases] or the
#link("reference/python/feynkit-community/")[Python API reference].
]
