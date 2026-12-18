#import "../../shared.typ": source-link, product-link

#let gamma5-slices = [
= Gamma five, slices and projections

Follow a dimensionally regularized Dirac calculation from its index spaces to its
four-dimensional limit. Spenso describes the barred and hatted parts of a `d`-dimensional
Lorentz space as coordinate slices of one root space, related by the projection tensor `Π`.
Idenso uses these spaces when it applies a gamma-five prescription and a Levi-Civita
normalization. The core slice, trace, convention and BMHV identities are checked by
assertions in the notebook.

== Explore the notebook

Choose a gamma-five scheme and an epsilon convention to recompute the benchmark traces. A
fixed table compares all six schemes and four conventions. The final section follows a
BMHV calculation from its split, through the declaration of four-dimensional external
momenta and the embedding of a loop momentum, to the physical projection. The cells are
editable. The first visit downloads the browser Python runtime and this documentation
version's WebAssembly wheels.

#context if target() == "html" {
  html.elem("div", attrs: (
    class: "live-notebook",
    "data-notebook": "idenso_gamma5_slices",
    "aria-label": "Gamma-five schemes, subspace slices and projections",
  ))[
    #html.elem("p", attrs: (class: "live-notebook-fallback"))[
      This notebook requires JavaScript and the documentation build's notebook assets.
      Open the #source-link("examples/notebooks/idenso_gamma5_slices.py", label: "Marimo source")
      to run it locally.
    ]
  ]
} else {
  [Open the #source-link("examples/notebooks/idenso_gamma5_slices.py", label: "Marimo source")
  to run the interactive showcase.]
}

== What the examples establish

- `Representation.mink(d).slice(0, 4)` and `.slice(4, dh)` are orthogonal subspaces of one
  root space. A native `mink(4)` has four coordinates too, but it is a different space:
  `TensorExpression.proj` between the two raises `ValueError`.
- `Π(bar, full) Π(full, bar)` contracts to the barred metric and `Π(bar, full) Π(full, hat)` to
  zero. The traces of the two projectors are `4` and `dh`. The reverse product
  `Π(full, bar) Π(bar, full)` is the barred part of the full metric and stays explicit.
- On a concrete `mink(4)`, the spatial slice `slice(1, 3)` keeps the root's metric signs
  `(-1, -1, -1)`, while `Π` restricts a vector's components without changing their sign.
- In four dimensions, `tr(γ5 γ^μ γ^ν γ^ρ γ^σ)` equals `+4ε`, `-4ε`, `-4iε` or `+4iε` under the
  `imaginary_minus` (FORM, default), `imaginary_plus`, `real_plus` and `real_minus` epsilon
  conventions.
- In `d` dimensions, the default scheme leaves `tr(γ5 γ^μ γ5 γ^ν)` unevaluated. The
  anticommuting, NDR and KKS schemes give `-4 g^(μν)`, and Larin gives
  `(d-1)(d-2)(d-3)(d-8)/6 g^(μν)`, which is `-4 g^(μν)` at `d = 4`. BMHV gives
  `4(-ḡ^(μν) + ĝ^(μν))` through `Π`; its physical projection is `-4 g^(μν)` in `mink(4)`.
  KKS reads an odd loop from a chosen matrix, rendering the non-cyclic reading point `|` in
  `Tr(| ...)` and showing the resulting `d T` and `(8 - d) T`. Under Larin, the explicit
  `larin_axial_current` (`Γ₅,L`) and `larin_pseudoscalar` (`γ₅,L(d)`) constructors lower under the
  selected epsilon convention, and closed-form epsilon contractions are checked in `d` dimensions,
  on the `d[0:4]` slice, and in `SU(3)` color.
- The BMHV calculation sandwiches the axial Ward-identity combination
  `(k̸ + p̸)γ5 + γ5 k̸` between `γ^a` and `γ_a`. The split leaves `(2 - dh) p̸̄γ5` together with
  hatted `p̸̂` and `k̸̂` terms. Declaring `p` four-dimensional removes `p̸̂`. Embedding `k̂` through
  `Π` prepares the loop momentum for a `d`-dimensional tensor reduction and is undone by
  `simplify_algebra` (while `bmhv_physical_projection` refuses the unreduced embedded form).
  Applying `bmhv_physical_projection` directly to the compact step-2 expression illustrates the
  formal projection, yielding `(2 - dh) p̸γ5` in `mink(4)` while NDR gives `(d - 2) p̸γ5`; in a
  genuine loop calculation, tensor reduction completes before external hatted terms are dropped.

For the conventions behind these results, see
#product-link("idenso", page: "guides/algebra/", label: "algebra and rewrites") and
#product-link("idenso", page: "reference/form-color-dirac/", label: "the shipped color and Dirac rules").

== Run and edit locally

From a checkout, use an interpreter that has the combined Symbolica community host, with
Spenso and Idenso, and Marimo 0.25.1:

// docs-example: syntax
```sh
just notebook idenso_gamma5_slices /path/to/python
```

The notebook source is shared by the browser export and the local editor.
]
