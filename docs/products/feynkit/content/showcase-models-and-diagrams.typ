#import "../../shared.typ": source-link

#let showcase-models-and-diagrams = [
= Models, generation, and graphs

Change a model parameter, generate diagrams across loop orders, and inspect their JSON/DOT interchange and signed momentum routing.

#context if target() == "html" {
  html.elem("div", attrs: (
    class: "live-notebook",
    "data-notebook": "01_models_and_diagrams_marimo",
    "aria-label": "FeynKit: Models, generation, and graphs",
  ))[
    #html.elem("p", attrs: (class: "live-notebook-fallback"))[
      Enable JavaScript to edit this example here, or open the
      #source-link("examples/notebooks/feynkit/01_models_and_diagrams_marimo.py", label: "notebook source")
      to run it locally.
    ]
  ]
} else {
  [The online guide includes an interactive notebook. Open the
  #source-link("examples/notebooks/feynkit/01_models_and_diagrams_marimo.py", label: "notebook source")
  to run it locally.]
}

== What to explore

Change the parameter card and inspect which dependent values require recomputation. Compare tree and one-loop graphs, then follow a momentum signature through a chosen basis.

== Run locally

From a checkout, use a Python environment containing the shared Symbolica host and the
notebook dependencies. The #link("guides/showcases/")[showcase gallery] gives the setup.

// docs-example: syntax
```sh
just notebook feynkit/01_models_and_diagrams_marimo /path/to/python
```

Continue with the #link("guides/showcases/")[other FeynKit showcases] or the
#link("reference/python/feynkit-community/")[Python API reference].
]
