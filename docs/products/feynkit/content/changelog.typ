#import "../../shared.typ": release-note, source-link

#let changelog = [
= Version history

#release-note([
  FeynKit's focused crates currently carry version `0.1.0`. This manual describes the source
  revision recorded by the documentation build, not a claim that every matching crate or
  Symbolica wheel has been published with these APIs.
])

Record the Git revision, model fingerprint, generation options, Symbolica version, and tensor
reduction settings with results. Python installations additionally depend on which community
modules the host wheel registers. Rebuild that host and regenerate its stubs when changing the
native API; importing an older installed wheel does not exercise a newly edited checkout.

Python symbolic constants are now static methods: use `Symbols.dimension()`,
`Symbols.edge_momentum()`, `Kinematics.s()` (likewise `t()` and `u()`), and
`Kinematics.external_momentum()` / `loop_momentum()`. All expression-valued `Symbols` attributes
follow this convention, as does the tensor module's `Nc()`. Deferring their construction lets
callers set a license key after import.

The new crate `feynkit-counterterm` (Python `FeynmanDiagram.extract_counterterm`,
`CountertermLaurent`, `CountertermError`) extracts symbolic ultraviolet counterterms with the
BMHV evanescent tag at one loop, with the interfaces of an order-`l` calculation. The loop
momentum is reduced in `d` dimensions before the BMHV algebra, so the tag does not depend on
how the integrand is written.
`FeynmanDiagram::uv_expansion_with_masses_of` takes explicit squared propagator masses.

Model format version 2 gains the particle key `mass_squared`: a particle with `mass: "ZERO"` and
no parameter for its mass (the Higgs doublet of the unbroken phase) declares its squared mass,
which every line denominator uses (`Particle::symbolic_mass_squared`; `is_massless` is false); the
loader checks the propagator denominator against it. The counterterm extraction no longer reads
masses from propagator denominators.

Diagram generation now drops many of the graphs that a filter rejects while it builds them, not
afterwards. The diagrams that it returns are the same, but:

- `topology_count` and `interaction_assignment_count` of a generation report can be smaller than
  before for the same diagrams.
- `UnsupportedFermionBranching` is no longer returned for a graph that a filter removes, for example
  a vertex of four fermions that a limit on an order of the couplings excludes.
- `ForestGuideMismatch` is an error in release builds too; before, only a debug build noticed that a
  loop-momentum basis along a guide leaves out vertices of its component.
- `count_diagrams` gives the number of diagrams; without an option that acts on finished diagrams it
  builds none of them.

The current toolkit provides canonical model and graph ownership, deterministic generation,
shared CFF arenas, native rank-20 vacuum tensor projection, and notebook diagram rendering.
Use the #link("reference/interfaces/")[component references] to inspect the exact shipped surface.

GammaLoop states written before the unified FeynKit model/graph format require regeneration;
that application-level state version is separate from FeynKit crate versions. See
#source-link("docs/architecture/architecture-current.typ", label: "the persistence contract")
before replacing an existing GammaLoop binary or state.
]
