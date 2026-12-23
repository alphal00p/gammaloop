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
clients use `symbolica.community.hepkit` inside a shared Symbolica kernel, conventionally imported
as `hep`.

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

== Python package layout

Every calculation follows one pipeline:
`Model -> Process -> FeynmanDiagramSet -> FeynmanDiagram / Amplitude`.
`model.process(...)` validates the external states, and each `Process` method is named after
what it returns: `process.generate_diagrams(...)` gives the diagrams with their numerators,
`process.amplitude(...)` their coherent sum and `process.cross_section(...)` sewn
forward-scattering diagrams. `process.amplitude_request(...)` and
`process.cross_section_request(...)` return lazy requests whose `count()`, `generate()`,
`route()` and `apply_feynman_rules()` stages count, inspect or select diagrams before
numerators are built.

`import symbolica.community.hepkit as hep` exposes the entry points directly: `hep.Model`,
`hep.Process`, `hep.FeynmanDiagram`, `hep.Amplitude`, `hep.SquaredAmplitude`, `hep.UfoLoader`,
`hep.Kinematics`, `hep.FourMomentum`, `hep.TensorReducer`, `hep.IntegralFamily`, `hep.Symbols`
and the base exception `hep.FeynkitError`. Everything else lives in one domain submodule:

#table(
  columns: (auto, 1fr),
  table.header([Submodule], [Contents]),
  [#link("reference/python/hepkit-model/")[`hep.model`]],
  [Models, particles, parameters and parameter cards, couplings, vertex rules, `ModelError`],
  [#link("reference/python/hepkit-ufo/")[`hep.ufo`]],
  [`UfoLoader`, `LoadedModel`, `UfoLoadDiagnostics`, `UfoLoadError`],
  [#link("reference/python/hepkit-diagram/")[`hep.diagram`]],
  [Processes, `AmplitudeRequest` and `CrossSectionRequest`; `Loops`, `Orders`, `Restrict`, `TopologyRules`, `Bridges`, `Veto`,
   `Cuts`, `Symmetrize`; `Run`, progress and cancellation; `DiagramSet`, `RoutedSet`,
   `FeynmanDiagramSet`, `FeynmanDiagram`, `Subgraph`, edges, vertices and loop-momentum bases;
   `GenerationError`, `DiagramError`],
  [#link("reference/python/hepkit-amplitude/")[`hep.amplitude`]],
  [`Amplitude`, `SquaredAmplitude`, `AmplitudeLeg`, `AmplitudeOptions`, `AmplitudeError`],
  [#link("reference/python/hepkit-kinematics/")[`hep.kinematics`]],
  [Momenta, helicities, rotations, boosts, wavefunctions, symbolic `Kinematics` and jet clustering],
  [#link("reference/python/hepkit-observables/")[`hep.observables`]],
  [Event quantities, observable accumulation, snapshots and rebinning],
  [#link("reference/python/hepkit-energy/")[`hep.energy`]],
  [CFF and LTD energy representations, energy surfaces and on-shell energies],
  [#link("reference/python/hepkit-integrals/")[`hep.integrals`]],
  [`IntegralFamily`, `IntegralMapping`, `PropagatorMapping`, `IntegralFamilyError`],
  [#link("reference/python/hepkit-tensor/")[`hep.tensor`]],
  [`TensorReducer`, `TensorReductionError`],
  [`hep.oneloop`], [Optional OneLOop scalar master integrals, when the host enables them],
)

The #link("quickstart/python/")[Python quickstart] walks through the pipeline to a squared matrix
element and a one-loop diagram.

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

The focused crates can also run independently or within GammaLoop. The
#link("reference/interfaces/")[interface guide] maps each component to its Rust and Python
interfaces. Contributors can follow the
#developer-link("gammaloop-architecture", "architecture-current.typ", "ownership architecture")
and #developer-link("cff-surface-cache-ownership", "cff-surface-cache-ownership.typ", "CFF arena invariants").
]
