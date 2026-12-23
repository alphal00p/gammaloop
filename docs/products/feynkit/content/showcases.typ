#import "../../shared.typ": product-link

#let showcases = [
= FeynKit notebook showcases

Nine executable Marimo notebooks cover the FeynKit components, complete amplitude calculations and
numerical integration. Start with a small scalar model, then choose the physics operation you want to
explore. Diagrams, tables, and symbolic
expressions are computed by the same APIs documented in the reference.

== Choose a showcase

- #link("guides/showcases/first-diagram/")[A first diagram] follows the pipeline from a built-in
  model to a one-loop 1PI diagram, its complete integrand and a tree-level squared matrix element.
- #link("guides/showcases/amplitudes/")[Amplitudes and squared matrix elements] carries QED
  $e^- e^+ -> mu^- mu^+$ to its cross section and filters one-loop QCD diagrams while they are generated.
- #link("guides/showcases/models-and-diagrams/")[Models, generation, and graphs] explores
  parameter cards, process selectors, loop ranges, serialization, and momentum bases.
- #link("guides/showcases/cff/")[Cross-free families] inspects orientations, surfaces,
  denominator products, and native Symbolica expressions.
- #link("guides/showcases/numerical-integration/")[Numerical integration with CFF and LTD]
  compares stability, coordinate maps, and adaptive sampling against OneLOop in a full native host.
- #link("guides/showcases/kinematics/")[Kinematics and jets] covers momenta, Lorentz
  transformations, angular distances, and jet algorithms.
- #link("guides/showcases/ufo/")[Loading UFO models] normalizes a raw model and inspects
  its diagnostics before generating diagrams.
- #link("guides/showcases/tensor-reduction/")[Vacuum tensor reduction] projects low- and
  high-rank numerators and turns a vacuum graph into scalar contributions.

- #link("guides/showcases/four-loop-numerator/")[Four-loop gluon numerators] generates the complete one-flavor QCD propagator collection, contracts selected numerators and reduces a two-loop batch.

== Component coverage

#table(
  columns: (1fr, 2fr),
  table.header([Component], [Showcase]),
  [`feynkit` facade], [#link("guides/showcases/first-diagram/")[A first diagram]],
  [`feynkit-py`], [All nine notebooks through `symbolica.community.hepkit`],
  [`feynkit-model`], [#link("guides/showcases/models-and-diagrams/")[Models and parameter cards]],
  [`feynkit-generator`], [#link("guides/showcases/models-and-diagrams/")[Processes and generation]],
  [`feynkit-graph`], [#link("guides/showcases/models-and-diagrams/")[Serialization and momentum bases]],
  [`feynkit-amplitude`], [#link("guides/showcases/amplitudes/")[Amplitudes and squared matrix elements]],
  [`feynkit-cff`], [#link("guides/showcases/cff/")[Cross-free families]],
  [CFF numerical evaluation and sampling], [#link("guides/showcases/numerical-integration/")[Numerical integration]],
  [`feynkit-kinematics`], [#link("guides/showcases/kinematics/")[Kinematics and jets]],
  [`feynkit-ufo`], [#link("guides/showcases/ufo/")[Loading UFO models]],
  [`feynkit-tensor`], [#link("guides/showcases/tensor-reduction/")[Vacuum tensor reduction]],
)

The Python notebooks exercise the focused Rust components through
`import symbolica.community.hepkit as hep` and its domain submodules. The
#link("reference/interfaces/")[interface guide] links the
Rust and Python references. For tensor-aware notation and algebraic identities, continue to
#product-link("spenso", page: "guides/showcase/", label: "the Spenso + Idenso showcase").

== Running a notebook locally

Use a shared Symbolica host containing FeynKit, as described in the
#link("guides/community-host/")[host guide]. Its Python environment needs `marimo==0.25.1`
and `anywidget>=0.9,<1`; Python `linnet` is optional for explicit graph interoperability.
Notebook graphs use browser-measured MathML. Install optional `typst>=0.15` for
outlined graph labels and vector exports.
The UFO example additionally needs Python 3.11 or newer and the
#link("guides/showcases/ufo/")[pinned UFO loader 1.0.1]. Set
`SYMBOLICA_LICENSE` through your local environment when required by your Symbolica
distribution.

The numerical integration showcase runs its symbolic multiloop gallery, CFF/LTD
plots, and sampling in the browser with NumPy and Matplotlib. Only its independent
OneLOop reference needs the native community host; no substitute reference is used.

Run the following from the checkout, replacing the interpreter path with that environment's
Python. The command opens an editable Marimo notebook using FeynKit's built-in models.

// docs-example: syntax
```sh
just notebook feynkit/00_quickstart_marimo /path/to/python
```

Each showcase page links its source and gives the corresponding command. The
#link("guides/notebooks/")[notebook rendering guide] explains the SVG, HTML, Typst, and symbolic
display APIs used by the examples.
]
