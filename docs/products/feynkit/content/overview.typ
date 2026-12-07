#import "../../shared.typ": boundary, developer-link, product-link

#let overview = [
#context if target() == "html" {
  html.elem("span", attrs: (id: "overview"))[]
} else {
  heading(level: 1)[Overview]
}

FeynKit is a collection of reusable Rust and Python tools for perturbative quantum field
theory: validated models, Feynman diagrams,
deterministic generation, cross-free family (CFF) and loop-tree duality (LTD)
energy representations, relativistic kinematics, and
covariant tensor reduction. Rust clients use the focused crates or the `feynkit` facade. Python
clients use `symbolica.community.hepkit` inside a shared Symbolica kernel.

Use the focused crates independently, alongside the `linnet-*` graph libraries and
`spenso-*` tensor libraries, or within the `gammaloop-*` application and APIs. The
#link("reference/interfaces/")[interface guide] maps the components to their responsibilities;
a calculation can combine several of them.

== Choose a starting point

- Generate and inspect a small diagram with the #link("quickstart/rust/")[Rust] or
  #link("quickstart/python/")[Python] quickstart.
- Load a UFO model, configure generation, or retain symbolic couplings with the
  #link("tutorial/")[model-to-diagram tutorial].
- Reduce vacuum or external-momentum tensor numerators with the
  #link("guides/tensor-reduction/")[tensor-reduction guide].
- Compare supported algebra and outstanding calculations with the
  #link("guides/feyncalc-coverage/")[FeynCalc example audit].
- Explore every component in the #link("guides/showcases/")[executable notebook showcases].
- Render diagrams and inspect CFF or LTD results with the #link("guides/notebooks/")[notebook guide].
- Embed the Python module in a Symbolica distribution using the
  #link("guides/community-host/")[community-host integration guide].

#boundary("Where FeynKit ends", [
  FeynKit returns reusable models, finalized diagrams, and symbolic results. It does not own a
  GammaLoop state, numerical integration, event generation, or a complete scattering
  calculation. #product-link("gammaloop", label: "GammaLoop") supplies those application layers.
])

The standalone `feynkit-observables` crate owns event quantities, selectors, and
correlated histogram accumulation. It accepts caller-supplied weighted events and
explicit sampling coefficients; it does not generate events or drive an integrator.

== Shared representations

A `FeynmanDiagram` retains its model, particle and interaction assignments, numerator,
external-state projector, scalar prefactor, loop routing, and physical cuts. Generation builds
these once; downstream applications add their own numerical caches. CFF surface IDs resolve
through the arena returned with the expression, including when related expressions share it.

FeynKit builds on #product-link("linnet", label: "Linnet") graphs and uses
#product-link("spenso", label: "Spenso") tensor notation with
#product-link("idenso", label: "Idenso") identities. Its vacuum projector is also the default
numerator-reduction backend in #product-link("vakint", label: "Vakint"); scalar-integral
matching and evaluation remain Vakint's responsibility.

The #link("reference/interfaces/")[interface guide] links all Rust components and the
Python reference. Contributors can follow the
#developer-link("gammaloop-architecture", "architecture-current.typ", "ownership architecture")
and #developer-link("cff-surface-cache-ownership", "cff-surface-cache-ownership.typ", "CFF arena invariants").
]
