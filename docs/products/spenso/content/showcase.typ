#import "../../shared.typ": source-link, product-link

#let showcase = [
= Spenso + Idenso live showcase

Build a typed tensor expression, simplify its Dirac trace and contractions, and inspect
how its mathematical display changes. This Marimo notebook shares one Symbolica kernel
between Spenso and Idenso. Its concrete tensor network is drawn with Linnet and evaluated
to a checked scalar result.

== Explore the notebook

Choose Ports, Schoonschip, or Function call notation, then change dimensions, spacing,
parentheses, or symbol scripts. The cells are editable: changing a constructor or an
Idenso pass recomputes the affected results. The first run downloads Python and the
example packages.

#context if target() == "html" {
  html.elem("div", attrs: (
    class: "live-notebook",
    "data-notebook": "spenso_idenso_display",
    "aria-label": "Spenso and Idenso tensor display showcase",
  ))[
    #html.elem("p", attrs: (class: "live-notebook-fallback"))[
      Enable JavaScript to edit this example here, or open the
      #source-link("examples/notebooks/spenso_idenso_display.py", label: "notebook source")
      to run it locally.
    ]
  ]
} else {
  [Open the #source-link("examples/notebooks/spenso_idenso_display.py", label: "Marimo source")
  to run the interactive showcase.]
}

== What the examples establish

- Typed vector products and Dirac traces retain their representation and free-index structure.
- Idenso simplifies the underlying Symbolica expressions; Spenso presents the resulting tensor
  semantics using the selected display settings.
- A concrete two-vector network separates the tensor view, graph, DOT source, and scalar
  result. Contracting `(1, 2)` with `(3, 4)` gives `11`.

For the full workflows, see
#product-link("spenso", page: "guides/python/", label: "Python tensor workflows") and
#product-link("idenso", page: "guides/algebra/", label: "algebra and rewrites").
#product-link("feynkit", page: "guides/showcases/", label: "FeynKit's showcase gallery")
connects these symbolic tools to models, Feynman diagrams, CFF, and tensor reduction.

== More executable examples

- #product-link("spenso", page: "guides/api-tour/", label: "Python API tour"): symbolic objects, component data, network execution and evaluators. C++ compilation remains a local operation.
- #product-link("spenso", page: "guides/current-kernel/", label: "Derive a quark current"): contract the vertex and propagator and check four complex components.
- #product-link("spenso", page: "guides/notation/", label: "Read tensor notation"): compare display conventions and verify component identities.
- #product-link("spenso", page: "guides/tensor-explorer/", label: "Explore a spinor tensor"): execute the current and select any of its 256 components.
- #product-link("idenso", page: "guides/gamma5-slices/", label: "Gamma five, slices and projections"): compare gamma-five schemes and epsilon conventions, and project a BMHV result to four dimensions.

== Run and edit locally

From a checkout, use an interpreter with the combined Symbolica community host containing
Spenso and Idenso, plus Marimo 0.25.1, Typst 0.15.0, and this checkout's Linnet Python wheel:

// docs-example: syntax
```sh
just notebook spenso_idenso_display /path/to/python
```
]
