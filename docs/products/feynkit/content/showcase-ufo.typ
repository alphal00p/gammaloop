#import "../../shared.typ": source-link

#let showcase-ufo = [
= Loading UFO models

Load a scalar UFO model and its default restriction card, normalize its parameters and vertices, and generate diagrams through the typed `Model` API.

#context if target() == "html" {
  html.elem("div", attrs: (
    class: "live-notebook",
    "data-notebook": "04_ufo_loading_marimo",
    "aria-label": "FeynKit: Loading UFO models",
  ))[
    #html.elem("p", attrs: (class: "live-notebook-fallback"))[
      Enable JavaScript to edit this example here, or open the
      #source-link("examples/notebooks/feynkit/04_ufo_loading_marimo.py", label: "notebook source")
      to run it locally.
    ]
  ]
} else {
  [The online guide includes an interactive notebook. Open the
  #source-link("examples/notebooks/feynkit/04_ufo_loading_marimo.py", label: "notebook source")
  to run it locally.]
}

The checkout and notebook pin the released
#link("https://pypi.org/project/ufo-model-loader/1.0.1/")[`ufo-model-loader==1.0.1`].
Native and browser execution use the same release; the browser installs its pure Python wheel.

== What to explore

Inspect the normalization counts, numerical parameter card, and tree-diagram generation report. Native execution needs Python 3.11 or newer and `ufo-model-loader==1.0.1`; the browser notebook installs the matching dependency.

== Run locally

From a checkout, use a Python environment containing the shared Symbolica host and the
notebook dependencies. The #link("guides/showcases/")[showcase gallery] gives the setup.

// docs-example: syntax
```sh
just notebook feynkit/04_ufo_loading_marimo /path/to/python
```

Continue with the #link("guides/showcases/")[other FeynKit showcases] or the
#link("reference/python/feynkit-community/")[Python API reference].
]
