= GammaLoop architecture
<gammaloop-current-architecture>
#quote(block: true)[
#strong[Reviewed:] 2026-08-18 against the verified source scopes registered in
`docs/developers.toml`.

#strong[Lifecycle:] Current implementation architecture. The review
checked the state, evaluator, event-processing, integration, and
quantity contracts named below against their implementations.
]

== Scope
<scope>
This document describes the current, implemented architecture of the
GammaLoop application. It is not an architecture overview of the entire
multi-product repository; Linnet, Spenso, Idenso, and Vakint have their
own manuals and reference surfaces.

The GammaLoop application is organized around two principal Rust crates
while using those shared workspace libraries:

- `gammalooprs` (`crates/gammalooprs`): core physics/domain logic, graph
  processing, integrand construction, evaluation, and integration.
- `gammaloop-api` (`crates/gammaloop-api`): CLI, REPL, Python bindings,
  command parsing, and persisted state orchestration.

== High-Level Architecture
<high-level-architecture>
At a high level, gammaLoop uses a layered architecture with a stateful
application shell.

```text
User / Automation
  -> CLI binary (`gammaloop`) and REPL
  -> Python module (`_gammaloop` via pyo3)
  -> run cards (`run.toml`)

Application Layer (`gammaloop-api`)
  -> clap command parsing
  -> command execution against mutable `State`
  -> state/load/save and logging control

Domain Layer (`gammalooprs`)
  -> model + parameter cards
  -> graph and process representations (amplitude/cross-section)
  -> shared preprocessing and CFF/LTD generation
  -> GL integrand construction + evaluator stacks
  -> differential event generation, selectors, and observables
  -> Monte Carlo integration and stability checks

Infrastructure
  -> filesystem persistence (`gammaloop_state/`)
  -> optional local scratch persistence (`.local/scratch/...`)
  -> Symbolica state import/export
  -> tracing/logging
```

== Main Components
<main-components>
=== 1. Entry Points and Interfaces
<1-entry-points-and-interfaces>
- CLI entry point: `crates/gammaloop-api/src/cli.rs`.
- Main app orchestration: `crates/gammaloop-api/src/lib.rs`
  (`OneShot::load`, `OneShot::run`).
- Python module entry: `crates/gammaloop-api/src/python.rs`
  (`#[pymodule(name = "_gammaloop")]`).
- Python package shim:
  `crates/gammaloop-api/python/gammaloop/__init__.py`.

=== 1.1 CLI architecture
<11-cli-architecture>
- The CLI is state-centric: every session operates on one active state
  folder and one active in-memory `RunHistory`.
- Startup is orchestrated by `OneShot`:
  - resolve the state folder from CLI / boot card / defaults
  - load or create the state
  - load persisted settings and run history
  - optionally apply a boot card before entering the REPL or running a
    one-shot subcommand
- Command execution is centralized in
  `crates/gammaloop-api/src/session.rs` (`CliSession`):
  - top-level commands
  - boot-card replay
  - nested `run` execution
  - command-history recording policy
  - command-block-definition mode
- The REPL layer in `crates/gammaloop-api/src/repl.rs` is state-aware:
  - prompt text reflects the active state settings
  - tab completion is driven from the active state, active command
    blocks, and clap argument metadata

=== 1.2 Python session architecture
<12-python-session-architecture>
- The `_gammaloop` module exposes a stateful `GammaLoopAPI`. One instance
  owns its `State`, `CLISettings`, `RunHistory`, default `RuntimeSettings`,
  and `CliSessionState`.
- Construction delegates startup to `StateLoadOption::load`, so Python and
  CLI sessions share state-folder, settings, boot-card, and logging setup.
- Command strings run through `CliSession`; structured sample evaluation
  uses the shared `EvaluateSamples` command. Python integration uses
  `api.run("integrate ...")`. The retained typed `GammaLoopAPI.integrate()`
  entrypoint remains disabled in the source. Its command-building helper covers
  slot selection, workspace/resume settings, and optional Gaussian-reference
  acceptance; signed and componentwise absolute integration-result classes
  remain registered, without a supported structured Python integration producer.
- `GammaLoopAPI` is a PyO3 `unsendable` class: each instance remains bound
  to its Python thread, while native work invoked by it may still use
  internal parallelism.
- `read_only_state` blocks writes inside the state directory. It does not
  make the session immutable: commands may still change in-memory state,
  settings, caches, observables, and history.

`IntegrandInfo` and its Python counterpart derive the ordered representation inventory from
persisted integrand payloads, not mutable generation settings. Native residue counts come from
the graph's generated expressions; execution orientations come from its runtime layout. The CLI
shows both and marks imported diagrams without an integrand as ungenerated. Generation reports
retain aggregate `GenerationTimings` and an ordered list of disjoint representation timings.
Shared graph, four-dimensional UV, and helper work is the aggregate remainder. The existing
generation summary renders these partitions, including compilation, without double counting.
Graph-job duration sums can overlap under parallel generation and are not process wall time.

Python's `get_residue_map` exposes the stored graph-level native expression through
`python/residue_map.rs`. Detached snapshots retain immutable keys built from complete
directions and affine loop/edge maps, exact `Fraction` coefficients, all scalar variants,
denominator trees, surfaces and convention metadata. Equal keys retain their separate native IDs.
This inspection boundary does not rebuild representations;
it replaces the former direction-only `get_orientations` endpoint.

=== 2. Application State and Command Model
<2-application-state-and-command-model>
- Central mutable app state: `crates/gammaloop-api/src/state.rs`
  (`State`).
- Command history and run cards: `CommandHistory`, `RunHistory`.
- Command dispatch: `crates/gammaloop-api/src/commands/mod.rs` with
  concrete subcommands in `commands/*`.

The command model is stateful by design: commands mutate a long-lived
`State` that can be saved and resumed.

Integrand generation validates the selected representations and initial runtime
settings before clearing processes, parsing the process specification or running
diagram generation. `--only-diagrams` defers these integrand-specific checks.

Selective loading filters processes and integrands before loading their heavy
payloads. The retained in-memory process IDs are dense, and loaded generation
reports are rebound to those IDs. This selection uses the same manifest and
version validation as a complete state load.

Saved-state introspection lives in `gammaloop-api::state_metadata`. Its save-time
adapter captures data-only graph-group, routing, orientation, tropical-table,
backend and observable facts. Its reader never constructs `State` or parses
symbolic model expressions. Sampling catalogue expansion, exact master-name
resolution and coordinate dimensions reuse production owners in `gammalooprs`;
observable compilation reuses `feynkit-observables` without statistical allocation.
The module remains part of the API crate, not a new standalone FeynKit dependency.

`State::save_with_publication` owns one exclusive filesystem lease through payload
and caller-supplied history/settings writes. A durable pending marker invalidates
interrupted saves; atomic sidecar replacement publishes schema-versioned BLAKE3
content identities. Readers take shared leases, and `State::load_at_revision`
checks the observed revision under the same lease as loading. Artifact-only
compilation takes the exclusive lease before checking for a published manifest and keeps it
until compilation ends, so it cannot overtake a concurrent first save. It invalidates
published metadata rather than publishing an in-memory configuration that has not been
saved. Overwriting a state prunes obsolete managed process and
integrand records so catalogue and subsequent loading agree. Read-only checks stay
at command boundaries and metadata reads never create locks or repair files.
Write preflight rejects symlink roots and managed descendants before any payload mutation
or pruning; canonicalized parent aliases remain usable. Unix readers additionally lock the
directory, so copied read-only states do not require the optional legacy lockfile. Other
platforms require a retained lockfile and report a lease error when it is absent.
Graph selection and copy replacement defer artifact deletion until explicit save. A failed
artifact compilation invalidates the sidecar and clears its pending marker so the saved
payload remains loadable. Manifests are published atomically, as are metadata sidecars.
Schema 2 hashes the exact serialized metadata document before typed reconstruction, avoiding
dependence on the process-wide show-defaults policy. Generation constraints are checked for
each described integrand independently. Typed axes and distinct group-index types enforce
domain layout; effective physical context reflects supported runtime overrides.

Descriptions distinguish sampler-local, named-filtered evaluation and saved group
indices. Frozen generation-point data is a validity constraint. Unsupported
physical overrides and arbitrary preprocessing explicitly require preparation.
Separate domain, program, physics and effective-configuration keys permit cheap
compatibility checks without pretending to prove physical equivalence. The
revision trusts managed writers; explicit integrity verification hashes payloads
and detects unmanaged changes. Neither a matching fingerprint nor an artifact's
existence certifies dynamic-loader/ABI compatibility on another host.

Generation preserves the original forward sides by default. The optional `--symmetrize-left-right-states` CP optimization remains a user assertion about the selected theory, process and coupling point, with warnings at generation and runtime warm-up. Models declare covariant cut multiplets, and generated integrands retain their physical event representatives. Regenerate saved processes and integrands after the phase/model changes; see #link("phase-conventions.typ#generation-options-and-generated-states")[the generation options and generated-state contract];.

=== Standalone Physics Toolkit (FeynKit)
<standalone-physics-toolkit-feynkit>
FeynKit exposes reusable physics operations through focused crates
rather than through GammaLoop's application state:

#figure(
  align(center)[#table(
    columns: (50%, 50%),
    align: (auto,auto,),
    table.header([Crate], [Owned boundary],),
    table.hline(),
    [`feynkit-model`], [The canonical immutable runtime model, including
    particles, parameters, interactions, symbolic rule data, parameter
    cards, JSON I/O, and stable typed IDs],
    [`feynkit-ufo`], [Attached-interpreter adapter for
    `ufo_model_loader`; it returns normalized model data and never owns
    Python process initialization or global stream/logging
    configuration],
    [`feynkit-kinematics`], [Generic three-/four-momenta, boosts,
    rotations, momentum signatures, canonical Q/K/P momentum symbols and
    their notation, and generalized-(k\_T) clustering],
    [`feynkit-observables`], [Producer-neutral events, quantity and selector definitions,
    event-level clustering preparation, correlated histograms, raw snapshots, and estimate combination],
    [`feynkit-graph`], [Linnet-backed finalized diagram IR, external/cut
    metadata, canonical symbolic numerators and factors, DOT/serde
    support, and selected loop-momentum routing],
    [`feynkit-amplitude`], [Coherent diagram-backed symbolic amplitudes, physical-leg
    conjugation, squared operators, and shared spin/color completeness relations;
    independent of integration settings, CFF caches, and GammaLoop runtime state],
    [`feynkit-generator`], [The complete deterministic generation
    pipeline: topology expansion, interaction assignment, filters,
    canonicalization, fermion flow, numerator/projector construction,
    routing, zero detection, and tensor-aware grouping],
    [`feynkit-cff`], [Canonical CFF topology, orientations, surfaces,
    shared caches, expression forests, residues, raised surfaces, and
    ordinary/contracted/UV generation],
    [`feynkit-tensor`], [Spenso-native vacuum tensor reduction,
    contraction-orbit compression, and exact orthogonal-Weingarten
    coefficient tables],
    [`feynkit`], [Feature-gated, zero-logic Rust facade; core generation
    is enabled by default and raw UFO loading uses the opt-in `ufo`
    feature],
    [`feynkit-py`], [Symbolica community binding for
    `symbolica.community.hepkit`, including generated type stubs and
    direct Symbolica expression conversion],
  )]
  , kind: table
  )

Selected dependencies within this family point from foundations to consumers.
This sketch highlights shared owners and is not the complete Cargo graph:

```text
feynkit-model ------> feynkit-graph, feynkit-generator, feynkit-ufo
feynkit-kinematics -> feynkit-graph, feynkit-amplitude,
                     feynkit-generator, feynkit-cff, feynkit-tensor
feynkit-graph ------> feynkit-amplitude, feynkit-generator, feynkit-cff
feynkit-amplitude -> feynkit-generator
feynkit-graph,
spenso, idenso ------> feynkit-tensor

focused crates -> feynkit / feynkit-py
```

`symbolica-notation` owns the small structured `IndexDisplay` tree and its
bounded MathML/Typst/plain rendering and existing portable user-data encoding.
It depends on Symbolica, `thiserror` and the XML parser `roxmltree`, below both Spenso and
`linnet-render-py`; graph presentation no longer needs Spenso for these labels.
This extraction preserves rendering and the `spenso.math-display` attachment
format. Representation palettes, classes and rows remain owned by Spenso.
`Notation::register` and `Notation::lookup` provide process-local, immutable
shared notation with idempotent registration and typed conflict/poison errors.
Renderers resolve callbacks, process-local notation, and escaped symbol names
in that order. Display-only symbol tags and tensor-head user data are not read.
Python MathML mappings use a bounded presentation allowlist and reconstruct
escaped markup. Typst exports carry notation in explicit document settings;
canonical symbol strings and saved states contain no display-only tags.
Identity-derived index attachments retain their portable encoding. Portable
presentation export will require a later explicit opt-in attachment.

No FeynKit crate depends on `gammalooprs`, `gammaloop-api`,
`GlobalSettings`, or GammaLoop `State`. Generation receives explicit
`Request`, with progress, threads and cancellation owned by a separate `Run`. The CI metadata guard also checks this direction
transitively and rejects source references that bypass a Cargo
dependency.

Cross-section preparation admits an assignment to CP-rule validation only when
its available particle/antiparticle species can supply at least one expanded
physical-cut target. Species membership is a necessary bound that ignores
multiplicity and connectivity; exact cuts and the remaining physical filters
still apply. Assignments lacking any such target are rejected before CP-rule
validation, while those passing the bound retain their ordinary validation
errors. Amplitude generation bypasses this admission bound.

An explicit `Run::threads(1)` performs skeleton enumeration (linnet's search
with its parallel mode off), interaction assignment, diagram construction,
numerator preparation, zero-colour filtering and group preparation on the
calling thread. Unspecified and multi-worker native runs reuse a lazy dedicated
Rayon pool owned by Run and shared by its clones. Pool-build failures are cached for
clones sharing that configuration; a new Run or a changed thread count gets a fresh pool.
Worker re-entry and overlapping external executions use temporary pools so nested
work has workers independent of the outer callback;
browser kernels remain serial. This avoids acquiring a second Symbolica thread
license for an otherwise serial caller. Numerical algorithms and input order
remain unchanged; fresh paired measurements qualify any timing effect.

Rust clients load the canonical `Model`, construct a generation request,
receive compact `DiagramSet` values, and explicitly build `FeynmanDiagram` values. Enabling `feynkit/ufo`
exposes an attached-interpreter loader that returns the same model type
directly. Python clients use this ownership flow through
`symbolica.community.hepkit`; the curated PyO3 API does not expose
GammaLoop runtime details.

Generation and grouping share one first-use registration of the six
overall-factor bookkeeping heads. Together with ordered coupling declaration,
this removes generation-worker races in their creation order. The serial,
parallel and Born-first regressions compare fresh processes; this does not
reorder symbols already registered by other consumers. Canonical model export
ordering remains a separate contract.

The canonical model retains exact rational electric charges and optional
left- and right-handed hypercharges. Model-supplied parameter labels are
registered in declaration order, followed by coupling names in model order,
before their expressions are parsed. Coupling expansion matches both names
and replacement expressions literally. Propagator lookup, including
antiparticle orientation, belongs to the model and is reused by generation.
Accepted conjugate names exclude the literal `UFO::{}::complexconjugate` placeholder
alias.
The model lazily caches the fingerprint of its canonical definition, including qualified
symbol names and function attributes. Model edits invalidate that cache; interchange
printing remains a separate concern. Native Typst labels and shared particle line styles
are also model metadata.

The model file format has a version, `schema_version`, which is 1 when the file does not
name it. The canonical reader reads versions 1 and 2, and refuses any other. It refuses an
unknown or repeated key on the model object or on one of its entries: a dropped key could
describe a different model.
It accepts and drops the source records `raw_ufo` and `raw_ufo_error` of the Python UFO
loader. Export writes neither of them, and `schema_version` only above 1, so fingerprints
and saved states of version 1 models do not depend on these keys. For a JSON input, the UFO
adapter checks the version and the keys of the original text with `Model::check_json_keys`
before the Python loader rewrites it; values are left to that loader. It refuses version 2,
whose keys the loader would drop. A new key is therefore an incompatible change of the
format for every build that does not know it.

Each key belongs to a version: a list in the reader names those of version 2, and the key
check refuses them in a version 1 file, also in an object that is written as an array of
its values, where a key is only a position. A model keeps its version. Above 1 it is
written, and is therefore part of both fingerprints. Version 2 has two keys.
`grassmann_order` of a vertex rule is the order of the anticommuting legs for which the rule
states its coefficient. The coefficient is used for one reference order: antiparticles,
then self-conjugate legs, then particles, and legs of one kind as they stand in
`particles`. The labels in `particles` say what a leg is. First the self-conjugate legs are set
apart. Of the others, those with a negative PDG code are antiparticles, and the rest are
particles. For ghosts whose propagator is the contraction of the ghost with the antighost, as
`i/(p^2-M^2)` is for the quadratic term $overline(c) (p^2 - M^2) c$, this order goes with the
coefficient of the monomial "antighost, ghost", whichever of the two has the negative code; the
#link("sm-conventions-audit.typ#ghost-slot-dictionary")[ghost slot dictionary] says which field
each ghost label of the Standard Model file stands for.
`VertexRule::coupling_sign` is the parity of the permutation between the two
orders, defined for every rule and 1 in version 1, and is the only owner of this sign. The
generator puts it beside the coupling in the vertex numerator. The electric charge, the
certificate of the minimal quark-gluon rule and GammaLoop's coupling tensor of a rule use
the same function. Closed-loop signs, the ordering of external states, the overall factor
of a single graph and diagram counts contain no coupling and do not know the key. For a
rule with one antiparticle and one particle, they are the same for both ways to write it.
The factor of a group contains the ratios of the numerators of its members to that of its
master, which can contain couplings and their signs. The group keeps the numerator of its
master.

`VertexRule::has_graph_sign` is a separate question: whether the fermion sign of a graph
with this rule is defined. It is for a rule without anticommuting legs, and for a rule
with exactly one antiparticle and one particle. The counter without preparation uses it to
choose its requests. For a version 2 model, the preparation of a graph refuses any other
rule by its name before it computes the sign, which covers counting, generation without
numerators and routing. A hand-written graph states its own overall factor, or has the
factor 1, and is not refused for its fermion sign. The fermion sign in this factor is the one
for the reference order of its rules. In a vertex numerator you supply yourself, multiply each
coupling taken from a rule by that rule's `coupling_sign` once.

`mass_squared` of a particle is the parameter `X` of the denominator `P^2 - X`. It exists in the
file only. The first step of the constructor, `model/squared_mass.rs`, defines the internal
parameter `sqrt_X = X^(1/2)` as the ordinary mass of all particles with this `X`, and the
propagators of these particles are written with `sqrt_X^2`. There is no second kind of mass
anywhere after the constructor, and the usual rules for masses apply: if `X` is exactly zero, these
particles are massless and their mass is written as `ZERO`. If only its value is zero, their mass
stays `sqrt_X`, unless `Model::simplify_zero_values` makes the zero exact. The definition of the
parameter is added as text: a symbol of `X` made before the labels of the parameters are registered
would never get its label. For the same reason the name `sqrt_X` is looked for, and refused, in the
parsed expressions of the file.
Because the mass is defined by `X`, `Model::with_massless_particles` zeroes the parameter `X` of
every mass that is exactly `X^(1/2)`. The value of `sqrt_X` is the root of the value, if any, that
the file states for `X`, or 0 if `X` is proven to be zero.

`Propagator::has_squared_mass` compares a propagator with `P^2 - X` for this key. `P^2` is the
square of `P` or of `P` with one index, and the line may stand behind the index, as in
`P(dummy(1),idx(1,1))` or `P('mu',id)`. The members of a covariant-cut multiplet are compared with
each other in the same way. `Model::line_form` asks the same for the mass of the particle, which the
file may write as `Mass(id)` if it declares no function of this name, for the grouping of diagrams and
the check of cross sections. It tells
apart the mass, the mass with the width of the particle unless it is exactly zero, another
denominator and no propagator. A line of a particle is one of its
antiparticle running backwards, so both have the later of their two forms in this list, and the
constructor refuses a pair with two masses. Numerators of a pair are not compared.
`Model::validate_denominator` refuses the last two forms by name,
for a program that puts the numerator of the file over `P^2 - m^2`. `FeynmanDiagram::validate_denominators`
asks it for the terms of an `Amplitude` and for a UV expansion that takes the numerator of the diagram
and no power for the line. Without a propagator the numerator has to be stated: 1 and the colour
identity, which generation writes then, do not count. A parameter, coupling,
function or form factor cannot have the name `P` or `UFO::P`, which are reserved for the momentum
in propagators and vertices. A propagator whose numerator is not finite once every parameter that
is exactly zero is replaced by zero is refused.

A model of either version refuses `Bar(...)` and `Hat(...)` in Lorentz structures, propagators
and colour structures, unless it declares a function or form factor of that name. This is not
the notation for a part of an index here, so the tensor layer would take the call for the name of
an index and contract it.

Chemical potentials are optional validated parameter identifiers in that same
model and survive JSON and binary round trips. Exact internal zero expressions
are propagated through dependent masses and chemical potentials when the model
is constructed or restricted. An external parameter whose current numerical
value is zero remains adjustable; it does not establish a structural zero.
Neither does an internal `Y - MH` with `Y = MH` and an external `MH`: only known
zeros are put into a definition.
`Parameter::is_zero` is the single structural-zero test, covering the UFO `ZERO`
convention and exact internal zero expressions. `Model::with_zero_parameters` and
`Model::with_massless_particles` return a new model in which the selected
parameters (for particles, their possibly shared mass parameters) become exact
internal zeros through the same construction and validation. Evaluation requests
pass exact zeros as known values, so evaluators never compute them.
Validation of a massive covariant cut multiplet additionally rejects a known
zero numerical pole mass, because that polarization basis requires a massive
state. This check does not change the particle's structural classification.
Model expression export uses canonical ordering, so fingerprints and JSON round
trips do not depend on process-local symbol-registration order. Generated sewn
connections retain exact incoming labels; permitted initial-state permutations
move both paired partners together. Default loop routing starts at the outgoing
attachment, preserving the documented sampling-coordinate convention.
Converting a generation result into a coherent amplitude requires its completed
status; cancellation cannot silently publish a complete amplitude.

Python diagram, edge, and vertex numerators use Spenso's `TensorExpression`
directly, wrapping their retained tensors without re-inferring their interfaces
or discarding admitted regional facts. Diagram
denominators use the same scalar tensor interface and Spenso Minkowski products,
with symbolic masses owned by the canonical particle model. They contain one
quadratic factor per internal edge, excluding widths and the imaginary prescription.
Local superficial UV power counting lives in `feynkit-graph`. The diagram method combines
its stored local numerator degrees with the loop measure and quadratic internal denominators;
GammaLoop's vertex, edge, and rescaled-integrand checks use the same momentum-scaling trait.
This bound excludes global projectors/prefactors and does not replace subdivergence analysis.

Python publishes FeynKit as nine `hepkit.*` domain submodules (`model`, `ufo` with the `ufo`
feature, `diagram`, `amplitude`, `kinematics`, `observables`, `energy`, `integrals` and
`tensor`); the package itself re-exports only their headline entry points, such as `Model`,
`UfoLoader` and `Process`. `Model.qcd` and `Model.qed` build the gauge-theory sectors from
selected quarks or fermions, and the model-bound `Process` from `Model.process` describes
external states independently of calculation kind. Its `amplitude_request(loops=...)` and
`cross_section_request(loops=...)` return an `AmplitudeRequest` or `CrossSectionRequest`
wrapping the native `Request`, with native `Orders`, `Restrict`, `TopologyRules`, `Cuts` and
`Symmetrize` values; chained refinements return new requests. `Process.generate_diagrams`,
`Process.amplitude` and `Process.cross_section` take the same keywords and run request,
discovery and Feynman rules (for `amplitude`, also the coherent sum) under one `Run`.
`Classes` is an execution-only `Run` policy, not persisted `Request` data. Loops are explicit
for every request, including vacuum requests. Both languages use the same minimal defaults;
there are no Python-only topology presets or keyword-to-filter translators. The one preset,
`TopologyRules::amputated()` (`TopologyRules.amputated()` in Python), is shared: it enables
GammaLoop's `self_energies`, `tadpoles` and `snails` vetoes for both mass classes
(`Veto::all()`) and leaves every other field at its `TopologyRules` default, including
`leg_insertions`, the broader QGRAF `onshell` veto that also removes snails and tadpoles cut
off with an external leg. `TopologyRules::from_qgraf` (`TopologyRules.qgraf` and the `qgraf=`
keyword in Python) is the shared translation of QGRAF `options`, naming an alternative for the
options without an equivalent rule. Python accepts plain shorthands that desugar to the typed
values: a loop count or `(min, max)` pair takes the request's own domain (`Loops.total` for
amplitudes, `Loops.forward` for cross sections; explicit `Loops` keep theirs and are
validated), a count or `(min, max | None)` pair is the matching `Range`, an order mapping is
`Orders(plain=...)`, and a `name_prefix` string is a native `Naming::prefix`. The staged
`DiagramSet.route` and `apply_feynman_rules` accept either a `NumeratorOptions` or its
non-`None` fields as keywords, never both; the shorthand generation methods (`generate`,
`generate_diagrams`, `amplitude` and `cross_section`) take only the keyword fields, with
`filter_zero_color: bool = False`, and `FeynmanDiagramSet.group` also accepts a bare mode
string such as `"identical"` for `Grouping(mode)`. Python
count inputs reject booleans in scalar and container forms, and particle inputs reject them in
place of PDG codes.

Natively, `Request::generate` performs complete physics preparation while retaining compact
diagrams and shared skeleton storage. `Request::count` uses the same physical acceptance with
exact integer and rational accumulators, without building numerators.
`DiagramSet::route(NumeratorOptions)` finalizes signed geometry and resolves loop bases into a
`RoutedSet`, whose `select` can restrict identities and cuts before constructing local rules or
projectors. `RoutedSet::numerators` constructs only retained sources; its zero count excludes
sources rejected by routed selection. `DiagramSet::build` composes routing and numerator
construction; the resulting `BuiltDiagramSet` owns subsequent `select` and `group` stages.
`Request::build` composes `generate` and `build` under one `Run`, emitting one terminal
`Stage::Done` on `Ok` (including incomplete cancelled results) and none on `Err`; it still
returns the `BuiltDiagramSet`, so `BuiltDiagramSet::into_amplitude` remains the explicit
completion and interference-pair boundary. Python keeps these stages under physics names:
`generate(numerators=False)` on a request returns the compact `DiagramSet`, `DiagramSet.route`
the `RoutedSet`, and `DiagramSet.apply_feynman_rules` and `RoutedSet.apply_feynman_rules`
(native `DiagramSet::build` and `RoutedSet::numerators_ref`) a `FeynmanDiagramSet`, the native
`BuiltDiagramSet`, whose `to_amplitude` wraps `into_amplitude`. A request's
`generate_diagrams` composes the stages like `Request::build`. Naming is opt-in. Complete discovery sorts canonical physical sources;
CP orbits retain their least canonical accepted compact source independently of visit
order and Classes. Selectors and named loop bases validate names, IDs and `name@ID` pins, rejecting
unknown or ambiguous keys in complete inventories and preserving incomplete-set limits. Private collection storage keeps diagram/source/order-class
alignment valid. Amplitude squared-order constraints resolve one common partner relation,
which survives selection, grouping and conversion into `Amplitude`; symbolic squaring uses
only permitted class pairs. Cross sections test squared powers on the summed forward graph.

Native or deferred pruning hooks run before beam/CP aggregation. Each accepted member
starts with multiplicity one, and rejected partners contribute no multiplicity. Discovery
and counting use the same exact orbit keys without rerunning hooks on transformed images.
Generation without pruning hooks retains its existing orbit admission.

Generation exposes signed loop routing, strict selector diagnostics, execution-only
`Classes` and class-aware callback deferral. Ghost CP partners are declared by the model;
generation does not derive a general CP property from them. Discovery diagrams and
skeletons share their original `Vec` owners through routing and building. A collapsed
grouping releases the preparations, while `Grouping::None` retains them. Because sharing
can keep spare discovery capacity alive after a caller drops discovery early, it is not a
general memory saving.

Numerical numerator preparation restricts symbolic contraction to color;
complete Lorentz contraction follows momentum sampling. Canonical comparison
retains its symbolic tensor view and honors the concrete-color option even
when no numerical samples are requested. Scalar rescaling ratios and grouped
normalizations use exact rational arithmetic; conjugation is accepted only when
its argument remains a model/color scalar. Vanishing weighted classes are
removed before cut transport, while surviving provenance retains original
source identities. Graph numerator products and powers are not distributed by
these scalar-normalization operations.

Stored numerators can have slots in the barred and hatted subspaces of the Lorentz
dimension, `feynkit_graph::symbols::lorentz_spaces()`. They survive JSON and DOT and simplify
in the BMHV scheme once the full slots are promoted to `symbols::dimension()`. Hatted
indices belong to `GammaScheme::Bmhv`; the other schemes apply their own rules to them, so
an anticommuting `gamma5` also anticommutes with a hatted gamma.
`FeynmanDiagram::refuse_split_indices` guards the steps without a value for them: numerical
samples in grouping, `Amplitude` and the construction of a GammaLoop graph. It also looks at
the overall factor, but not for grouping, which keeps that factor as a weight, and at the
projector, but not for `Amplitude`, which does not read it.
Stored numerators name their couplings. Grouping with samples and `Amplitude` therefore call
`refuse_split_couplings` once they have written the definitions out, which can hold scalar
products of barred or hatted momenta. GammaLoop graphs keep a coupling as a parameter: a model
gives it one value, and a definition through momenta has none.
Grouping refuses color indices in a subspace in every mode, because its color algebra sums
over the whole representation.

An explicit-leg slash source uses the same all-incoming momentum as `P` on that leg. An
empty sum of active couplings is zero, and active symbolic couplings remain admitted.
Sewn pairs require matching normalized particle species.

The execution-only `Run` field-search policy `Classes::Auto` first assigns safe directed-line flavour
classes, then refines them to exact particles; `Classes::None` retains direct particle search.
FeynKit supplies equality distinctions for spin and colour, active mass vetoes, cut and
unresolved content, rule colour/Lorentz structures and coupling occupancy, plus active cut
orders and left/right exchange. These distinctions only split Linnet's structural classes.
The adapter indexes rules by their surviving Theory position, preserving sparse original
model rule IDs. Class labels are search-local equality values, not model identities.

Diagram names are optional; structural IDs and aggregate numerators are computed on demand. Both Rust
accessors return `Result`: failed identity or tensor composition is propagated
rather than cached as a successful value.
The ID hashes Linnet's structural canonical form, including model particle/rule names,
with BLAKE3; numerical model parameters, numerator expressions and display names do not
enter it. Canonical forms remain comparable only within one Linnet version. Vertex IDs resolve
only live nodes: an absorbed node slot cannot be read or assigned a numerator before compaction,
and callers follow the compaction remap for renumbered vertices. Local
numerator fragments stay attached to their edges and vertices; an explicitly supplied
aggregate is checked against them. Validation and routing certificates are cached and
invalidated at their owning edit boundaries. `FeynmanDiagram::validate` compares
materialized ordered interaction signatures, besides the dense vertex inventory, endpoint
checks, the dummy-gap guard and partition validation. The `u128` automorphism order records
provenance; the symbolic overall factor already carries the physical weight.

Three hereditary/terminal hooks use typed Linnet views: `prune_skeletons`, `prune_dressings`,
and complete-assignment `select`. Particle fields are model records. User dressing hooks
skip states containing unresolved flavour-class edges by default: a hereditary particle
predicate can safely wait for refinement instead of interpreting a class as a particle.
`Request::with_class_dressings(true)` (Python `request.class_dressings = True`)
opts both native and deferred hooks into class states. An opted-in rejection must hold
for every refinement; `Run::check_heredity(true)` checks this obligation. The preference
is execution-local and is omitted with the callbacks from saved requests. Deferring a hook
can increase the coarse search before particle refinement; the hook-free reference
generation workloads do not measure this cost. Class-aware hooks can opt in to earlier pruning.
Native workers join
bounded search waves before a batch is dispatched; default Python callbacks, progress and
signal checks execute on the invoking thread. Views expire after each callback, while explicit
owned graph snapshots survive. `Run(thread_safe=True)` permits worker callbacks; mutable
Graph snapshots require the calling-thread mode. Wasm always executes inline. Callback and
signal exceptions cancel execution and propagate with their original identity. Valid empty
requests return complete empty collections; cancellation produces explicitly incomplete
reports. Runtime controls and Python callbacks are never serialized into process definitions.

`feynkit-kinematics::symbols` owns the canonical generic, loop and external
momentum heads `Q`, `K` and `P`. Their `gammalooprs` namespace and tensor identity
tags are preserved. The constructors register the display labels $q$, $k$ and
$p$ through process-local `symbolica-notation`; these labels are not serialized
symbol tags. The shared tensor printer uses this notation with the object label
and tensor index.

`feynkit-graph` retains index and wavefunction symbols, edge-momentum assignment
and graph-specific routing. Index identities retain their source, sink, edge or
vertex head; label metadata drives Spenso's shared plain, LaTeX and Typst printers,
including portable render trees.

FeynKit graph figures and GammaLoop drawings share the canonical particle-to-style
mapping and Typst physics callbacks. Line patterns and labels derive from model
metadata; the Python host embeds those same styles for standalone notebook rendering.
Optional half-edge labels show the native half-edge ID, the tensor indices the numerator
attaches to that half-edge, or both. `Particle::half_edge_tensor_indices` derives the
indices from the UFO spin and color codes, and `feynkit-graph` prints them with
`idenso::display`; the
#link("gammaloop-drawing-architecture.typ")[drawing architecture] specifies both modes.
The Python graph APIs share `linnet-render-py`, which renders native SVG through
Linnest and loads verified font resources supplied by the host. The application
retains its separate Typst drawing workflow.

DOT is layered on one linnet `DotGraph`. Linnet is the only DOT writer and parser and
keeps node, edge and half-edge identity: named nodes are written with `id=`, edges with
their ids and half-edges as ports, so a written graph parses back with the same indices.
FeynKit owns the diagram keys, registered once in `DotKeys` with the per-dialect sets
`DotDiagram::{ANNOTATED_KEYS, COMPACT_KEYS}` (including edge `mass` overrides); GammaLoop owns its runtime keys
(`RuntimeDotKeys`: grouping, parameters, threshold directives, `dod`, powers,
edge names and display-only values). Each layer adds its keys to the same `DotGraph`
by vertex, edge and half-edge index and consumes only its own keys on import; no layer
copies attributes between separately parsed graphs.

`DotDialect::of` selects the annotated dialect only by `model_fingerprint`, which binds
the file to a model structure; every other graph is compact. The compact reader also
consumes every annotated key a user adds by hand: a value consistent with what it would
derive is accepted, a representable value is used as an explicit value (a vertex
`numerator` acts like `num`, given cuts or a loop basis are used), and a contradicting
value is refused with an error naming the key. No key is ignored.

GammaLoop imports DOT through `Graph::from_dot` in
`crates/gammalooprs/src/graph/parse/from_dot.rs`; `from_dot_path` reads a file
or the `.dot` files of a directory in file-name order. FeynKit's `DotDiagram`
reads the selected dialect without retrying malformed input through the other.
There is no separate finalized GammaLoop artifact dialect, and DOT files of
earlier versions are not supported: a key the current format no longer writes
is consumed and checked or refused by name, never silently reinterpreted.

`save dot` writes one of two levels through this writer. The default short level
is compact DOT: cross sections stay sewn, with `is_cut` on each initial-state edge
and `final_state` when needed, and each graph carries only the FeynKit keys the
compact reader cannot re-derive for it, which FeynKit's writer establishes directly
through the compact reader's shared inference rules without composing or serializing
derived aggregate numerators or reparsing text (`FeynmanDiagram::to_compact_dot_graph`,
`to_compact_dot_graph_with`, `write_compact_dot_with`). Batch exports share reusable
`SourceNotationCache` instances (including `to_dot_graph_with`, `write_dot_with`, and
the multi-graph streaming `DotSetWriter`) and model-bound `FeynmanRules` evaluators
(including `DiagramSet::feynman_rules`, backed by bounded, sharded localized numerator
caches); GammaLoop's `export_dot` and `write_dot` paths reuse one export cache and
buffered writers across all graphs in a process. GammaLoop
writes its runtime keys when they are not generated. The full level
(`--include-autogenerated-fields`) is annotated DOT bound to the model fingerprint,
with every value and the `dod_autogen` markers. The levels satisfy
`full(import(full(g))) == full(g)`, `full(import(short(g))) == full(g)`,
`short(import(short(g))) == short(g)` and `short(import(full(g))) == short(g)`
byte for byte for graph-level exports (generated diagrams and imported graphs); a
derived value is omitted at the short level only when it equals what import would
derive. Display keys (`overall_factor_evaluated`, `lmb_rep`) are checked against the
imported graph; `full_num` is ignored. After integrand generation the full level writes
the resolved threshold directives, which import as explicit, so the short re-export
states them. Retired keys of earlier exports that import could misread
(`gammaloop_runtime`, `canonical_cuts_required`, half-edge `ufo_order`) are refused by
name. Drawings open each sewn initial-state edge into forward
scattering, with incoming and outgoing legs on opposite sides.
`DotDiagram::apply_feynman_rules` retains explicit local factors and projectors,
including literal zero or one, and fills omitted fragments from the model.
Native topology parsing alone does not apply Feynman rules; rule construction
belongs to the generator's explicit extension.
Rule construction first localizes and admits the unreduced interaction, checking
all indices and additive tensor interfaces. Only then does vertex momentum
conservation shorten its Lorentz structures
(`LorentzStructure::reduced_by_momentum_conservation`): the FeynRules ghost rule
`P(3,2) + P(3,3)` becomes `-P(3,1)`, while the model keeps the literal UFO
expression. The checked rewrite retains the admitted interface and regional facts,
including when a complete momentum sum becomes zero. Static templates retain the
unreduced rule's label universe before this rewrite and localize it through the
existing shared transport owner. Dynamic rules keep one unreduced actual-owner
admission, preserving callback execution and fresh compact-index allocation;
shortening is restricted to intrinsic templates.
Reduction cannot hide malformed summands or invalid leg indices.
GammaLoop requires explicitly indexed fragment interfaces, then checks that the
aggregate numerator, prefactor and projector contract every index except the
model's external colour ports. Runtime momentum validation borrows the retained
tensor payload and scalar factor, checking `Q3` before `Q` edge bounds. If
FeynKit import fails, source-expression momentum diagnosis reports malformed
`Q` or `Q3` directly (accepting edge-local `eid` shorthand on edge numerators).
GammaLoop applies its own group, parameter, degree
and threshold-counterterm attributes after native rule application; threshold
edge references follow the finalization source map.
Compact cross sections pair incoming/outgoing dangling legs using `is_cut` tags.
An edge `mass` override belongs to FeynKit's `DiagramEdge` and updates both the
propagator denominator and any model-generated propagator numerator (refusing
substitutions that make the model propagator singular, through a zero base of a
non-positive power or a nonfinite value such as `log(0)`, or apply a nonzero mass to
a structurally massless fermion without an explicit `num`; the model's `ZERO` and `0`
are the same override). An external leg's spin sum uses the same effective mass, in
FeynKit amplitudes, whose legs compare by effective mass, and in GammaLoop's sewn cross
sections. A short export keeps the explicit `num` of an edge whose
override the model propagator refuses. On compact DOT import, bare non-unary
`gamma` resolves to `spenso::gamma` (keeping one-argument Euler `gamma(z)`), and
bare `in`/`out` inside `chain` and `trace` bodies resolve to Spenso's chain
placeholders unless shadowed by local scalars, so Idenso's native compact-vector,
dot, chain, and trace shorthands pass straight through to `NumeratorInterface::admit`.
An explicit edge `num` omitting colour indices automatically receives the
model's colour identity when each incident vertex carries the colour index of its own
half-edge,
unless its `num_interface` is stated; `ExplicitFactors` records stated interfaces, so a
short export states an empty one again. An annotated import states the interface of each
edge whose colour a compact reading would complete. Runtime classification reads a `mass=ZERO`
override as `0`, and only a `UFO`-namespaced mass is read as a model parameter, so a
graph-local `params` mass is evaluated as written. Mass overrides are installed before the parameter and energy map
is built; overridden mass evaluators use that completed parameter layout.
Selection-only cross-section diagrams retain the spectator cuts that selected
them. They are generated only for a bounded spectator range admitting spectators,
as on main. They support listing, grouping, DOT and JSON export at both levels and saved
states. Having no physical Cutkosky cut, they admit no integrand:
`CrossSection::contributing_graphs` refuses integrand generation, before any
preprocessing or mutation, whenever a cross section contains one, and names the
graphs; amplitude construction also rejects them. Main also selects no
Cutkosky cut for them, but preprocesses them and panics on their empty cut
groups. Import infers final states from physical cuts only
and never from selection metadata. A file in which every graph is
selection-only therefore needs an explicit `--process-spec`; a file that also
contains graphs with physical cuts reimports without one.

A compact cross section's `final_state` attribute lists comma-separated particles, with `|` between
allowed alternatives; physical cuts are the deduplicated union, while topology
threshold candidates and the declared loop basis are independent of this filter.

Cross-section construction transfers the finalized physical cut inventory to the
runtime cross-section owner, and every generation reselects process cuts from
that full inventory. DOT export reattaches the full inventory and threshold
catalogue only in a temporary graph view, then transports the finalized graph
into a FeynKit diagram with the same vertex, edge and half-edge indices
(`Graph::to_feynkit_diagram`), preserving edge orientations, local factors and
loop coordinates; conversion checks every routing signature before export. No
rule generation or cut enumeration occurs at this boundary. Import restores the
runtime metadata such as names, mass overrides and threshold directives.

DOT expressions use the native model frame: `hedge(h,k)` names local slot `k`
of half-edge `h`, with model slots counted from one. Native local zero is valid
and serializes as `hedge(h)`; it is not model slot one. Compact DOT and the
command-line projector also accept the spelling of earlier compact files, which
count every local slot from zero: an input written only with one-argument slots
`hedge(h)` names model slot one with each and is renamed to `hedge(h,1)` before
FeynKit reads it. An input mixing one- and two-argument slots is refused, since
the earlier convention would make its `hedge(h,1)` model slot two. Annotated DOT
keeps its native slots. The finalization source map transports fragments and
attributes. The graph owner shares immutable fragments and exports the finalization map
for deferred tensor transport. During finalization only the exact crate-static `ONE`
skips fragment translation; non-static fragments with live indices are still
translated. DOT import borrows vertex and edge tensors and keeps their interface checks. Runtime operations resolve particle and rule identifiers through the
canonical model rather than retaining a second model representation.
Process-level projector owners are external-leg labels. The generator retains
the native slot spelling, and the model-aware CLI applies the compact rename
above; the generator resolves each external label to its topology edge and
attached half-edge.
They must not be interpreted as provisional internal-edge identifiers.


Resolved explicit LMB requests are tracked by prepared-source index through
forced-cut selection and grouping. Group members retain their original pre-cut
source identities rather than identities rebuilt from selected cut geometry.

GammaLoop converts each finalized diagram once into its
evaluator-oriented runtime graph. That conversion translates identifiers
and builds derived caches; it does not repeat model loading, rule
lookup, canonicalization, numerator construction, grouping, or momentum
routing. FeynKit and GammaLoop share the CFF recursion in
`three-dimensional-reps`. FeynKit exposes its generalized generation API
and adapts topology-only callers to that same recursion. GammaLoop adds
its runtime surface classification and numerical behavior. Integrands, compiled evaluators, numerical
threshold/subtraction machinery, events, observables, and histogramming
remain downstream.

CFF symbolic surface lowering is shared through `feynkit-cff` borrowed-term
owners. GammaLoop E/H surface adapters retain raw ordered shifts, duplicate
energies, zero and cancelling terms; they do not normalize shifts or change
runtime equality or cache keys.

Model recipes and DOT/JSON expression strings remain source boundaries. Live
`FeynmanDiagram` fragments, aggregate numerators, prefactors and projectors
retain `SymbolicTensor<PartialStructure>`, as do the generator's localized
factor caches and prepared grouping values. Diagram fragment products use
`SymbolicTensor::try_mul_many`: consecutive named interfaces share a metadata
merge with canonical free-axis order, while positional factors use the existing
tensor multiplication operation. Fragments are written independently, so each
vertex and edge fragment claims its private contractions under its owner scope,
and the numerator prefactor and projector do the same wherever they multiply a
graph numerator; tensor multiplication wraps an owned private contraction in
`spenso::index_scope(owner, idx)` only when another factor in the product spells
that slot key, keeping non-colliding contractions unscoped so isomorphic sums
combine. `feynkit_graph::symbols` owns these scopes, which GammaLoop's runtime
fragments and `GlobalPrefactor` reuse; aggregate numerators, subgraph selections
in Rust and Python, serialized aggregates and runtime numerators therefore name
the same private contractions. Retained fragments keep their contractions as
written. An explicit aggregate that agrees only with the unscoped or eagerly
scoped product of its retained fragments, as in earlier serialized artifacts, is
replaced by the collision-scoped product when the diagram is built; any other
disagreement still fails validation. Live typed reconstruction retains logical ports,
including those of ranked zero, and admitted regional facts. JSON/DOT serialization
retains the expression and logical ports. Grouping samples which still carry
color ports retain tensors; only completed scalar components and ratios are
Atoms. Runtime `Graph` checks that every public port is explicitly indexed and
transfers these carriers into `SymbolicTensor<IndexedStructure>` edge/vertex
`Autogen` fields and `GlobalPrefactor`, preserving reversible index encoding,
logical interfaces and reduction state. `IndexedStructure` retains the
`Canonicalized` layout around `OrderedStructure<LibraryRep, AbstractIndex>`;
unresolved public ports are rejected rather than assigned dummy labels. Closed
scalar shorthand remains valid. Native export back to FeynKit transfers the same
tensor into its more general interface without an Atom round-trip.
`UltravioletGraph::numerator` returns
`Result<Numerator<AppliedFeynmanRule>>`; its `SymbolicExpression<Local>` stores
that same carrier. Reduced-graph composition, color algebra and later UV operations use
it directly. `get_single_atom` is an explicit decoded expression view for
exports, diagnostics and external algebra consumers, rather than the handoff
between typed generation stages.

JSON and DOT export reject source notation whose reversible index aliases would
collapse across aggregate, prefactor, projector, vertex and edge carriers: live
explicit indices must map injectively into the source index frame and match the
reconstructed carrier's live explicit indices. DOT export reuses
the checked snapshot's local notation in the same iteration order.

JSON and annotated DOT record `numerator_source = derived | explicit`. Derived imports
reconstruct the checked local edges, then the vertices. Export checks alias injectivity
and live explicit-index agreement across the complete reconstructed local product;
the aggregate expression and interface are an independently checked value and port
summary. Explicit aggregates and every local factor, prefactor and projector keep
independent source-reconstruction checks, and global factors are checked independently.
Both formats require the aggregate numerator and its provenance.

The generator's model-bound numerator cache retains admitted templates for rules
whose explicit index identities can be localized injectively. Instantiation
transports their logical ports and live explicit indices, including nominal ports
of a normalized zero. Raw rules declare no axis order: interaction and
edge constructors canonicalize named interfaces after template transport or
actual-owner admission. `NumeratorInterface::translate` separately preserves an
established declared logical port order, including ranked zero ports,
when transporting templates and existing graph factors. It retains checked
callback boundaries and uses Idenso's metadata-preserving index renaming.
Rules with unresolved ports, callback-sensitive notation or
ambiguous scoped aliases remain source expressions until localized at their
actual graph owner, where they undergo checked admission. The same cache retains
the resulting localized vertex and propagator factors by their complete binding keys.
Cache hits clone Arc handles and may outlive the generator; racing bound-factor misses
compute outside locks and need not share allocation identity. This differs from the
shared template publication winner described below.
Template admission and symbolic callbacks run outside cache write guards.
Concurrent cold callers may compute the same immutable template, but publication
retains one shared value; all callers reuse that winner. Poisoned caches fail
instead of continuing with potentially invalid retained tensors.
`PreparedNumerator` retains separate typed
values for exact comparison, routed sampling input and sampled results.
Sampling evaluates the Lorentz sector to finite scalar components; its color
sector can remain symbolic with open ports, so the combined sample remains a
tensor. Canonicalization, coefficient comparison and dimension transport use
the shared native owners. Dimension transport covers indexed and compact
representations, including ports carried only by zero. Numerical sample
budgets, seeds and scalar-ratio certification remain separate grouping policy.
Exact comparison finishes numerical-content and common-factor normalization
before labeling dummy indices. Factoring afterward can change the index frame
and make equivalent chiral matrix products appear different. The scalar
normalizations and the single native canonicalization retain their typed inputs;
no graph-numerator expansion or extra canonicalization pass is introduced.

A finalized diagram's `with_numerator_prefactor` consumes a retained
`SymbolicTensor<PartialStructure>` in that diagram's existing index frame.
It replaces only the global multiplier and moves its interface and reduction
proofs; local fragments, aggregate numerator, topology and routing are unchanged.
`ordered_propagators` exposes the existing denominator construction in edge-ID
order, and `propagator_family` delegates to that same owner. Symbolic kinematics
can expose borrowed momentum/assumption views and map distinct scalar values
simultaneously without changing keys, momenta or dimension. Exact complex-null
Weyl charts belong to `FourMomentum<Atom>` and require a caller-selected nonzero
pivot and the null-momentum assumption.

The shared `NumeratorInterface` codec owns source admission and export. Live
diagram-to-runtime conversion copies the existing carriers; it does not pass
them through that codec again. Diagram DOT/JSON retains expression strings and
adds ordered interface metadata only when the expression cannot recover it.
Without a declared interface, admission orders explicit ports by decoded source
notation rather than Symbolica's registration-dependent term order. Aggregate
fragment products use the same inferred order. The native permutation owner
retains admitted regional facts and typed zeros; anonymous axes keep their positions.
Translation preserves the established axis correspondence for both inferred and
declared carriers, including canonical-looking declarations. A declaration's
provenance cannot be inferred from its current sort order. Aggregate validation
matches named ports by label, so differently ordered explicit declarations retain
their order on import.
`num_interface` describes node, edge and aggregate numerator ports;
`numerator_prefactor_interface` and `projector_interface` describe the two
graph-wide factors. `GlobalPrefactor`'s own JSON uses `num_interface` and
`projector_interface` beside its `num` and `projector` fields. These metadata
preserve ranked zeros and logical port order without changing source recipes.

=== 3. Domain Core (gammalooprs)
<3-domain-core-gammalooprs>
- Root module wiring: `crates/gammalooprs/src/lib.rs`.
- Initialization and shared symbol registries:
  `crates/gammalooprs/src/initialisation.rs`.
- Diagram generation and filtering: `crates/feynkit-generator`; GammaLoop
  integration: `crates/gammalooprs/src/feyngen`.
- Canonical model and parameters: `crates/feynkit-model`; GammaLoop numerical
  extension traits: `crates/gammalooprs/src/model/canonical.rs`.
- Graph domain: `crates/gammalooprs/src/graph/mod.rs` and submodules.
- Momentum routing and parameterization: `crates/gammalooprs/src/momentum`.
- CFF construction, numerator processing, and subtraction:
  `crates/gammalooprs/src/cff`, `crates/gammalooprs/src/numerator`, and
  `crates/gammalooprs/src/subtraction`.
- Process orchestration: `crates/gammalooprs/src/processes/mod.rs`,
  `crates/gammalooprs/src/processes/process.rs`.
- Amplitude and cross-section pipelines:
  - `crates/gammalooprs/src/processes/amplitude.rs`
  - `crates/gammalooprs/src/processes/cross_section.rs`
- Integrand abstraction and implementations:
  - `crates/gammalooprs/src/integrands/mod.rs`
  - `crates/gammalooprs/src/integrands/process/mod.rs`
  - `crates/gammalooprs/src/integrands/process/amplitude/mod.rs`
  - `crates/gammalooprs/src/integrands/process/cross_section/mod.rs`
- Integration engine: `crates/gammalooprs/src/integrate/mod.rs`.
- Global/runtime settings: `crates/gammalooprs/src/settings/mod.rs`,
  `crates/gammalooprs/src/settings/global.rs`,
  `crates/gammalooprs/src/settings/runtime.rs`.
- Differential event/observable pipeline:
  - `crates/gammalooprs/src/observables/events.rs`
  - `crates/gammalooprs/src/observables/mod.rs`
  - `crates/gammalooprs/src/observables/clustering/*`
  - `crates/gammalooprs/src/integrands/evaluation.rs`

=== 3.1 UV renormalization
<31-uv-renormalization>
UV generation uses the hedge-poset forest, which also represents
disconnected UV unions.
Scheme policy remains on each Spinney while compute nodes store typed
local, integrated, and cut-dependent results. Four-dimensional
disconnected counterterms factorize over complete component
counterterms; three-dimensional disconnected terms replay
component-local operations from their common root so CFF structure is
not multiplied as though it were scalar. The maintained sign,
projection, marker, and backend-boundary invariants are documented in
#link("uv-renormalization.typ")[`uv-renormalization.typ`].

The soft/IR operator is `H = U + S - US` in both the direct 3D Taylor route
and the route that projects local 4D counterterms to 3D. The projected route
requires explicit orientation sums and computes its local 4D coefficients even
when integrated counterterms are disabled. Common soft acceptance fixtures run
through both routes with the same physical controls.

Integrated soft counterterms use the shared 4D integration boundary. Each
completed signed sector supplies its retained active momentum frames and actual
squared masses; integration must eliminate its hard coordinates. Only certified
massless vacuum terms with polynomial loop numerators are discarded as
scaleless. Massive soft terms remain. Equal-momentum mixed-mass propagators
reduce by denominator-only partial fractions, contracting the removed serial
edges while preserving the loop domain. Independent vacuum factors integrate
sequentially with spectator loop vectors retained for tensor projection. MATAD
also handles the one-scale sunsets with one or two massless lines; other coupled
mass patterns remain subject to backend support. The resulting Laurent series
keeps positive powers of ε for nested products with parent poles. Its signed finite addback completes
recursive IR children and is localized once in the common nominal frame used by
both final 3D routes.

For a massive quark self-energy, the OS operation adds both ordered projected
branches at a fixed component-owned point $p_*=m v$ and subtracts their
ordinary degree-one UV expansion. The forest minus applies once after that
complete operation. The analytic scheme correction integrates only the signed
vacuum remainder; the local physical branch retains the OS mass shift. Fields
and couplings remain MS-bar. Parent operations act on complete child results,
including owned finite coefficients, with localization kernels frozen.
Projected CFF reconstructs fixed energy and spatial shifts with exact numerator
and denominator certificates. The direct routes use the same certified
physical source and retain their own post-residue operation and component
replay. The actual-rule Ward certificate admits the stated two-loop IR gluon
parent with an OS child; it does not authorize unproved mixed histories. The
supported domains and independent validation requirements are maintained in
#link("on-shell-counterterms.typ")[the OS design note] and
#link("uv-renormalization.typ")[UV renormalization architecture].

A positive-degree MUV parent over an IR child still requires the
reduced-cograph subtraction of an explicit finite effective-vertex counterterm.
The integrated child addback alone does not supply that local subtraction, so
this mixed assignment remains rejected with integrated generation enabled.

Computed forest export belongs to `Process`, which pairs the runtime graph with
its stored production expression and generation settings before constructing
residue maps. In-memory diagnostics and disk exports use that same boundary.

=== 3.2 Three-dimensional representations and numerator-energy ownership
<cff-production-and-numerator-energy-ownership>
GammaLoop owns production graph/source construction, UV orchestration, exact source mapping, and evaluator preparation. The `three-dimensional-reps` crate owns CFF and native LTD generation through the shared `RepresentationMode` enum. The `3Drep` command and feature-gated eager evaluator are diagnostic tools, not production contracts: GammaLoop may prepare their inputs, factors, and expressions differently.

`global.generation.three_dimensional_representations` accepts one mode or a nonempty list of `cff` and `ltd`.
Its default is `["cff"]`; parsing preserves the first occurrence of each mode,
and serialization emits a list. Any list containing LTD requires
`global.generation.uv.local_uv_cts_from_expanded_4d_integrands = true` and implies
complete residue summation, including when
the same build also contains CFF. Generation and runtime reject orientation
filters, orientation Monte Carlo and individual-orientation inspection or
profiling for these builds. CFF-only orientation-local operation remains available.
LTD supports only `medium.mode = "vacuum"` without vacuum subtraction.
Finite-temperature and finite-density requests, including mixed CFF/LTD lists,
fail before process mutation or representation generation. Runtime validation uses
the persisted graph medium, independently of later global-settings changes.

Ordinary LTD determines complete affine loop-energy maps without CFF capacity
analysis. Raised propagators use exact polynomial sampling with numerator-degree
bounds to obtain higher residues without expanding or differentiating the graph
numerator. The resulting denominator factors retain physical E-surfaces and
dual-cancellation H-surfaces. Complete LTD sums are required for the latter's
cancellation; a residue-map row is not an independent integration contribution.

Finite-temperature and zero-temperature equilibrium share `MediumMode`, the
structural CFF recursion, and bounded polynomial numerator reduction in
`three-dimensional-reps`. Numerator reduction includes denominator-cancelling
contact terms; each surviving denominator sector generates its own
`CFFVariant::thermal_weight`. These weights retain cyclic orientations, thermal
contraction numerators, and distribution derivatives separately from rational
coefficients, keeping physical distributions outside Laurent interpolation.
Distribution derivatives are ordinary energy derivatives at fixed temperature,
chemical potential, and orientation. An m-edge cyclic chain has a common pole when
all of its edges share the full momentum signature (loop and external) up to sign and the same
symbolic mass key. Reducing it contributes `(-1)^(m-1)/(m-1)!` to the CFF coefficient and a
distribution derivative of order `m-1` on the chain's lowest edge ID. Equal routing
with distinct mass keys is not a common pole and stays a divided difference.
Amplitude and cross-section warm-up call `Graph::validate_denominator_hsurfaces` to reject
selected-orientation denominator H-surfaces that vanish identically at the current masses
and external momenta, including distinct mass parameters with values equal up to sign.
Each generated representation retains its source denominator IDs; only representations
selected by the runtime stability stack are checked. These comparisons use exact equality;
the check does not cover UV-counterterm expressions or coincidences introduced only by
Cutkosky localization, including the existing CFF coincident-cut limitation.
Amplitude warm-up also calls `Graph::validate_squared_masses`, which refuses a mass whose square
has a negative real part. It evaluates the masses in double precision with the model, the scales,
the external momenta and the graph parameters of the run, on copies, so the stored graph does not
change. It runs for all graphs before the first one stores a value of the run, so its error precedes
the one of `ParamBuilder::update_model_values`, which refuses a real evaluator input that became
complex. A mass that depends on a momentum is checked at one point: at zero loop momenta, without the
stability rotations, and at the external momenta that the settings hold when the warm-up starts. These
are the momenta as entered, before phase-space improvement; or, if an earlier warm-up stored them, the
improved ones of that warm-up, even if the entered ones were edited in place since. A square that is
negative only at another point is not noticed. A generation
checks only where it takes numbers itself: the external lines of the first graph, and all lines
if `enable_thresholds` and `check_esurface_at_generation` are both true. The information about an
amplitude checks all lines. These checks take a mass that is a parameter of the model from the
current model, and evaluate an expression with the values stored in the graph.
`Graph::validate_denominators` stands at the start of `AmplitudeGraph::preprocess`,
`renormalization_part` and `analytical_evaluation`. For integrands that were saved it stands in the
amplitude warm-up and in the standalone and the computed UV-forest export. All of them take a line as
its numerator over `P^2 - m^2`, so it refuses an internal line with the numerator of a model entry
that `Model::validate_denominator` refuses. A numerator of the user, which `explicit_factors` tells
by value from the one of the model, passes with a warning. If the factors of the model cannot be
built for the graph, the line is refused too.
The constructor and the decoder of a graph do not check: such diagrams can be generated, listed,
drawn and exported.
Ordinary thermal contractions require a connected virtual complement. Sources
and sinks take priority; a mixed vertex needs at least three virtual boundary
edges, or one incoming and one outgoing virtual edge with external attachments
on both sides. External multiplicity alone cannot make a vertex eligible.
Vacuum and thermal recursion prune tadpoles before selecting a vertex and
retain the same contour prescription. Free tadpoles average the two closures:
each vacuum orientation has weight one half, while each thermal pole has weight
`1/2 + n_B(E - sigma*mu)` for bosons or `1/2 - n_F(E - sigma*mu)` for fermions.
A contact instead inherits its parent's contour. If that contour selects pole
`s0`, its vacuum weight is `(1 + sigma*s0)/2`; the thermal weight adds
`n_B(E - sigma*mu)` or subtracts `n_F(E - sigma*mu)` from that same vacuum weight.
The energy orientation `sigma` remains separate, preserving both the numerator
evaluation at `sigma E` and the particle/antiparticle chemical potential. The contour
offset is `s = sigma*s0` for a contact and `s = 0` for a free tadpole. Ordinary
thermal contraction numerators retain their signed distribution differences.
Detachable chains with unequal poles use
divided-difference contractions, leaving coincident-pole child cycles to the
derivative reduction. An orientation with no admissible contraction or chain
reduction fails generation explicitly.
These weights survive serialization, variant fusion, source-edge remapping, and
products of disconnected components. Initial-state cuts remain external energy
aliases and never acquire thermal distribution factors. GammaLoop's graph and
parameter layer expands the symbolic weights using particle statistics,
chemical potentials, and inverse temperature; the shared generator does not
own the physics model.

Each distribution factor is the tagged call `N(e, r, t, s, sigma)`. Here `e` is
the edge ID and `r` the derivative order with respect to the positive on-shell
energy `E` of `e`. The flag `t` is 1 at finite temperature and 0 in the
zero-temperature limit. The contour offset `s` is +1 or -1 for a directed weight
and 0 for their symmetric average. The physical energy orientation
`sigma = sign(e)` selects the chemical potential `sigma*mu` and stays symbolic
until orientation selection. With `x = beta*(E - sigma*mu)/2`, order zero is
`(s + tanh(x))/2 = (1 + s)/2 - n_F(E - sigma*mu)` for fermions and
`(s + coth(x))/2 = (1 + s)/2 + n_B(E - sigma*mu)` for bosons. The evaluated body
keeps the occupation separate from the vacuum weight `(1 + s)/2` and factors
`exp(-(x + |x|))` out of it, so its exponents are nonpositive and an
exponentially small occupation is not lost once `tanh(x)` rounds to one; `coth`
keeps `n_B` accurate in the soft limit. The function map registers every body once
per contour offset, with `s` as a tag, so the vacuum weight folds symbolically and
an `s = -1` body is the bare occupation. As a runtime argument, `s` would let
evaluator optimization add the constant to an exponentially small occupation
first. Orders one and two are written in closed form with `sech` and `csch`;
higher orders are differentiated symbolically from order two. The
zero-temperature order zero is
`(1 + s)/2 - theta(sigma*mu - E)`, whose positive orders are the distributions
localized below. The registered step is zero for a negative real argument and one
for a positive argument up to rounding; at argument zero it is undefined (NaN).
Pointwise evaluation exactly on a Fermi boundary therefore enters the numerical
failure path, while localized distribution terms remain separate from that point value.
Without a chemical potential it is the vacuum weight `(1 + s)/2`,
whose derivatives vanish. Vacuum subtraction removes the value `V(W)` that a
completed weight `W` takes when every factor is replaced by this vacuum weight.
It does so symbolically: an order-zero factor differs from its vacuum weight by
its occupation, `N(s) - (1 + s)/2 = N(-1)`, and products follow the product rule
`D(a b) = D(a) V(b) + a D(b)`. Every term of `W - V(W)` thus keeps an occupation
or a derivative, so the vacuum constant never cancels in floating point against
occupations that round away, and the result stays linear in the number of
factors. Weights with `V(W) = 0` are left unchanged. At zero density, the
zero-temperature tadpole weights reduce to the corresponding vacuum
prescription; occupied fermionic states retain their finite-density
contribution at zero temperature.

The bounded and known-factor numerator builders share occurrence sampling and
polynomial reduction across all medium modes. Every resulting scalar sector,
including a contact, a terminal residue basis, or the zero-edge unit, goes
through `LowerSectorCffBuilder`. Each connected denominator graph retains its
original incidence throughout generation, including shared vertices and
external attachments. Products are formed only for genuinely disconnected
denominator graphs. Surface shifts use the complete affine flow across the
virtual boundary, including coordinates shared by cut aliases and ordinary
external legs. Contact sectors use the surviving denominator rank to
solve their active energies and lift the result into the parent's coordinate
namespace; this coordinate reduction does not split or reconstruct the graph.
That boundary converts into the immutable source convention using the surviving
denominator rank in every medium. The same scalar CFF constructor handles
standalone and contact sectors. Ordered inherited contour rows, structural cuts,
and embedded residue-basis context determine terminal pole preferences without
splitting or projecting the graph. Occurrence interpolation preserves the
scalar sector's pole weights and introduces no additional terminal multiplicity.
Variant lifting remaps thermal weights, energy IDs, surface IDs, and sign provenance before
attaching numerator factors; it applies no further medium-dependent normalization.
Surviving pole orientations remain independent of numerator interpolation maps,
so zero or uniform-scale samples never set the chemical-potential sign. Residue
map identities and labels distinguish both the pole directions and the samples.

Medium modes use direct local 3D UV subtraction. Their local UV kernels take the
vacuum limit while the surrounding observable retains its medium dependence;
CFF conversion wraps each completed medium coefficient as `thermal_weight(W)`;
optional vacuum subtraction replaces it with `thermal_weight(W - V(W))` before
local UV operations. The wrapper survives UV subtraction and final assembly,
then the evaluator function map resolves it as the identity. Only
`thermal_weight(0)` normalizes immediately, so vanishing branches are pruned.
With vacuum subtraction enabled, the spinney covering all loop edges is excluded
before both 4D and 3D counterterm computation, including when bridges remain in the
graph; there are no separate vacuum-subtraction forest branches.
Vacuum mode emits a plain unit without a thermal wrapper. Generation validation
rejects combining vacuum mode with vacuum subtraction and rejects
`local_uv_cts_from_expanded_4d_integrands` for either medium mode.
The diagnostic `3Drep build` command forwards the
configured medium and records it alongside the serialized expression. Its
model-free standalone eager evaluator rejects thermal expressions because it
does not accept distribution inputs; production evaluation remains owned by
GammaLoop.

Process generation configures the graph's parameter builder with its selected medium and
registers only that mode's distribution functions. Finite-temperature energy derivatives
are built incrementally. Zero-temperature registration contains only order zero; positive-order
factors are removed or localized before ordinary evaluator construction, as described below.
The builder persists the mode so runtime warmup can validate the current
temperature, chemical potentials, bosonic mass domain, and finite real fermion masses
where finite-temperature distributions or zero-temperature occupation steps are used,
including after loading or updating a model. The stable finite-temperature occupation
formula uses absolute values of real arguments and does not analytically continue
complex shell energies.
Medium warm-up also checks particle/antiparticle chemical potentials for exact opposite
values and requires zero for self-conjugate particles. It uses current parameter values,
treating missing or literal-zero assignments as zero; independent external inputs are
allowed when consistent. Vacuum evaluation does not consume or validate these assignments.
Vacuum builders register no thermal distribution functions.

`integrands::process::fermi_surface::FermiSurfaceProduct` localizes zero-temperature
distribution derivatives. Production amplitude evaluation separates these
distributions from the completed UV-subtracted expression before compiling
numerical evaluators. Each positive-order
thermal factor belongs to an independent cyclic chain: a derivative of order
`r` represents `delta^(r-1)(E - sigma*mu)`, while the CFF coefficient retains its
existing cyclic-chain sign and factorial. The constructor checks the selected
edge routing and chooses a loop basis containing one momentum per factor.
Repeated or dependent constraints within a product are malformed expressions;
fixed external shifts do not make dependent loop directions independent.

For each selected momentum, the localizer inserts a caller-supplied profile
normalized over positive scale `t` and uses `q = t*k`, retaining the original
spatial integration dimension. Independent energy-offset jets give the analytic
root `t(u) = sqrt((sigma*mu + u)^2 - m^2)/|k|`. The differentiated weight includes
the complete `h(t)*t^3/g'(t)` measure and the smooth coefficient callback.
HyperDual Taylor coefficients are converted to ordinary mixed derivatives with
the distribution-action signs and factorials. Only the squared mass enters the
shell. Empty shells, including a zero oriented chemical potential for a massless
fermion, contribute zero; degenerate onsets `sigma*mu = |m| > 0`, invalid radial
coordinates and nonfinite results are errors.
The onset check runs on selected sectors during sample evaluation, after the
empty-product check, using native shell parameters at that evaluation's precision.
Binary64 warm-up cannot decide this for every later precision: a near-onset mass
expression may round to equality in binary64 while retaining a regular shell in
Quad or Arb. Ordinary order-zero steps do not enter this localization check.
Masses and chemical potentials are held fixed during differentiation.

The callback receives momenta in the adapted basis, with all unconstrained
coordinates held fixed. It must preserve the jets through every momentum-dependent
factor. A future conditional Cutkosky localization can return its complete
root- and Jacobian-dependent weight through this callback before the Fermi
derivatives are extracted. Deltas and steps must not be differentiated
numerically inside it; such boundary and intersection terms have to be expanded
symbolically and validated as Fermi products first. Thermal cross sections
and threshold subtraction remain rejected by the existing settings validation.

Production sector extraction collects the tagged thermal functions while
retaining factorized smooth coefficients and shared numerator definitions.
It runs after vacuum subtraction and both local and integrated UV contributions
have been assembled. Parametric orientation branches select the complete residue
key before fixing orientation signs; explicit orientation sums are extracted
once. Each parametric sector compiles only its originating orientation, with
local evaluator index zero mapped to that orientation's production residue-map ID.
Runtime sampling and filtering still select sectors by the graph's orientation ID;
all evaluator methods then evaluate the sector's complete one-entry catalogue.
This avoids selecting and evaluating inactive catalogue entries for every sector.
Distinct signed chemical-potential supports stay separate, and the
ordinary bulk retains its existing evaluator path. Only fermions with a chemical
potential have Fermi surfaces. The shared edge accessor treats a missing chemical potential
and literal `ZERO` identically; named parameters remain symbolic even at runtime value zero.
Warm-up restricts bosons to `|mu| < m` or `m = mu = 0`; their zero-temperature occupation
is then constant on `E > 0`, so extraction removes their positive orders and
ignores their steps. Expanded keys with a repeated distribution are rejected.
Residual fermion steps must be independent of the localized loop directions;
unsupported moving step boundaries are rejected instead of differentiated pointwise.
Basis completion first retains additional independent fermion routes with chemical
potentials before choosing arbitrary remaining graph chords. Fermions without an
occupation step cannot displace these preferred routes. This keeps an untouched occupation
step independent when the input basis mixes its momentum with a localized one,
as in a dotted sunset with a boson and an undotted fermion as its input LMB.

Each sector evaluates its masses and signed chemical potentials in the current
numerical precision using the shared parameter builder. Warm-up applies the
LU-h sampling checks to the configured positive-scale profile: a positive finite
`sigma`, a supported power, and no `exponential_ct`. The profile normalization
is evaluated in the active precision from its closed form, `e^2 K_nu(2)` for the
polynomial profiles, so precision retries inherit no binary64 constants. The runtime maps the
sample to its adapted loop basis, uses that profile,
then routes momentum jets back to the graph basis for the smooth coefficient
evaluator. Numerical representability failures enter the existing precision
retry path. Model refresh, evaluator backends and saved process state include
the sectors. Standalone evaluator archives cannot encode this runtime momentum
localization and reject processes containing Fermi sectors; saved process state
retains the complete calculation.

The tests cover analytic shell integrals, independent products, profile
independence, the relation to raised-cut residue algebra, pointwise production
orientation sums, model refresh and persistence. Symbolic reconstruction checks
verify that vacuum subtraction and both UV contributions retain their Fermi
sectors. A generated one-loop double pole is checked against an independent
contour derivative, including its phase and spatial normalization, at fixed
momenta inside and outside a massive Fermi sphere. A factorized two-loop graph
checks numerical composition with local and integrated UV terms against that
analytic cycle factor times a separately generated scalar tadpole.

The cold-dense inspection card includes the bare tennis ball and fixes its
positive-scale profile explicitly. Its ordinary Fermi delta gives a pointwise
value of the form `B(k) + A(k)*h(t*)`; inspection checks that dependence across
profile widths. These local values are representation dependent and are not
integrated reference values. A one-loop convergence test integrates a massive
fermion triple pole, including both the delta and its derivative. With unit
local numerators its vacuum-subtracted integral is
`i*mu/(32*pi^2*m^2*sqrt(mu^2-m^2))`. Production Monte Carlo runs with fixed sample
budgets check this analytic target, decreasing uncertainty and independence
of the normalized localization profile. Numerical convergence against
multi-loop literature values remains separate work.

A genuine two-loop dotted-sunset convergence test covers a raised fermion
whose momentum is not aligned with either input loop momentum. Its independent
reference calculation is documented in comments in
`tests/resources/run_cards/fermi_surface_2l_integration.toml`.

The shared `LinearEnergyExpr` stores exact `Rational` coefficients for indexed internal/external energies, the uniform scale and the constant term; `CFFVariant::prefactor` is also `Rational`. Arithmetic and cut handling retain that type until symbolic output converts it with `Atom::num`. Native rational serde/bincode support owns coefficient persistence; old Atom coefficient encodings are not a compatibility contract.

CFF capacities belong to independently sampled denominator occurrences. Physical sources use their EMR/source-edge identities; completed UV sources additionally accept typed canonical denominator classes, which are distinct from `EdgeIndex`. LMB coordinates certify routing and fixed affine carriers. They do not authorize redistributing a physical source's energy powers or combining contours.

Both direct local-3D modes first perform the complete loop-energy integration and build the complete/global CFF expression; the UV Taylor operators then act on that CFF expression. They use the same Taylor-transformed CFF bodies. Writing the generalized residue map as `{ k -> C_k }`, `explicit_orientation_sum_only=false` is `sum_k sigma(k) C_k`, with `sigma(k)` the one-hot selector for the complete residue-map key. The Taylor operator is applied independently to every keyed body and leaves that selector opaque. `explicit_orientation_sum_only=true` only replaces each selector by one and explicitly sums the same bodies. Neither direct mode reconstructs or projects completed local-4D Taylor structures.

Active direct-3D on-shell energies use `OnShellEnergy(owner, s) = sqrt(s)`, where the invariant `s = m^2 + q^2` retains the complete routed spatial momentum and mass scopes. Its custom derivative is `dE/ds = 1/(2E)`; the owner has zero derivative. Only this invariant argument participates in the Taylor chain rule. Hard/soft normalization factors the common rescaling out of the invariant, with the established UV expansion/vacuum mass completion. Squared momentum sums remain factored. Ownership survives enclosing Taylor operations and is discarded only on the final evaluator copy, where even energy powers can reduce to invariant powers. The evaluator function map supplies `sqrt(s)`.

The surrounding CFF denominator sum uses `Esurface(a1, ..., an) = a1 + ... + an`. Its arguments contain the signed on-shell energies and energy shifts, with their momentum and mass dependence visible to enclosing transformations. Each partial derivative with respect to an argument is one. This distinguishes the energy sum from its individual `OnShellEnergy` square roots.

`Integrands` stores `BTreeMap<CutCFFIndex, Atom>` dispatch roots and flat shared
`Arc<NumeratorDefinition>` bodies. `NumeratorDefinition` is
`FnMapEntry<SymbolicTensor<IndexedStructure>>`; scalar function definitions use
`FnMapEntry<Atom>`. A root calls `numerator_family(scope, coefficients...)`.
The call is part of the coefficient program: its hidden tensor body is not
inferred to be scalar. Tensor normalization acts on the retained bodies;
root operations preserve the calls while transforming scalar weights and
arguments. Each body is a factorized tensor expression with scalar formals. For CFF and LTD maps these include the sign multiplying an on-shell energy and the integer coefficient multiplying the independent sampling scale `M`. The binding uses the complete `LinearEnergyExpr`, including rational loop-basis and external-energy coefficients and constant shifts. It therefore does not assume that a numerator depends only on energies inside its UV component. Different complete maps remain distinct even when their production selector host is equal.

Root-only operations attach prefactors without multiplying the shared bodies. Semantic substitutions and derivatives visit both roots and definitions; exports and algebraic comparisons explicitly resolve the definitions. Saved amplitude data retains the definitions with its roots. Older saved-state layouts must be regenerated.

The projected local-4D route retains `Local4dCts` tensors, recursive sectors and their original post-Taylor coordinates and provenance for subsequent outer Taylor operations. Its projection view normalizes completed hard roles zero and one into exact signed denominator classes. Each class includes the component domain, routing, mass and full polynomial; physical/soft provenance, frozen localizers and cograph bindings remain explicit. The class algebra contains powered denominators and a factorized numerator, with no CFF capacities or sampling conventions. The same certified source feeds CFF or LTD projection. UV orchestration shares the four-dimensional Taylor data and integrated Vakint results across the requested representations.

Independent LTD sources can have different Laurent orders at the same physical
cut or threshold. Smooth integrated-CT localization factors use the actual source's
order inventory. Final LTD addition combines the union of those orders, treating
an absent coefficient as zero while retaining shared numerator definitions.
Selected residue axes must agree; different physical cuts remain separate.
CFF addition and all source multiplication retain their strict key-set checks.

Amplitude and cross-section owners store representation-indexed symbolic payloads
and evaluator programs. Physical topology, cut identities, sampling geometry and
threshold solve groups remain shared. Cut groups and threshold variants are ordered
by physical cut IDs and edge support, respectively, so independently generated
representations feed overlap solvers the same ordered constraints. Cache insertion
order must not change overlap centers or local counterterm weights.
The common surface cache gives the generated
representations the same physical identity domain; it does not establish equality
of their separate residue-order coefficients. In particular, a momentum-routing
identity can produce nonzero, canceling CFF threshold-order weights while every
consistent LTD numerator sample vanishes. Cross-representation comparisons sum
those pieces for each physical degenerate higher-pole cut/residue and its common
observable function. Distinct physical cuts, threshold occurrences, sampling
channels and observable components remain separate; simple-pole contributions
are compared individually. LTD identifies and extracts these physical residues
from its own signed denominator factors, without constructing a CFF expression.

Local Taylor construction retains spinor products, chains and traces after metric simplification. Numerical tensor execution contracts them after residue mapping; the integrated-CT preparation separately performs the required analytic Dirac algebra on its copy before Vakint. An independent color pass reduces color contractions before shorthand traces are opened, preventing equal color spectators from acquiring distinct dummy-index copies while keeping kinematic coefficients factorized. This avoids expanding a local trace into scalar contractions before canonical merging and energy sampling. The local 3D, infrared and local 4D Taylor calls use the existing `NumeratorAtomExt` to retain an outer product's factors that do not depend on the expansion variable. The native series engine expands the complete dependent product, including Laurent poles, and the independent product multiplies its truncated Atom once. Outer sums retain native coefficient collection, preserving literal zeros exposed by that collection. This boundary does not move a dependent mapped numerator outside Taylor or collect distinct denominators together. For a retained numerator family, direct-3D Taylor expansion computes coefficient bodies once with the energy-map coefficients left formal. Finite absolute-order Laurent probes give lower bounds for both bodies and complete products, including denominator poles. The resulting coefficient families are specialized only by their residue arguments. Independent tensor factors stay outside coefficient collection. Known multilinear dot and projector arguments are normalized before the native series call; temporary linear heads never escape that operation. Specialization must be polynomial in the formal map coefficients, so it can cancel leading terms without introducing unaccounted Laurent poles. Analytic spin preparation uses the retained symbolic carrier and the shared algebra and contraction owners. Raw backend expressions enter through explicit checked admission. Completed scalar coefficients retain their factorization, while selected tensor connections remain visible to the enabled identities. Materializing a powered tensor product allocates independent dummy scopes for each copy. No temporary tensor-coefficient alias carrier participates in this preparation. Tensor execution evaluates odd powers as paired contractions times the remaining base, preserving its free indices and the requested exponent. Both local routes simplify the reduced numerator's color algebra before Taylor construction and the cograph's color algebra before residue mapping. The direct 3D reduced-kernel call and both final-cograph calls select only color in `AlgebraSettings`, retaining the factorized momentum coefficient while reducing the collected color payload. Open color indices remain explicit; the final color pass contracts indices closed by attached UV terms and projectors. When fundamental-dimension invariant substitution is requested, the color simplifier also applies it after each local rewrite and before tensor collection. Resolved scalar Casimirs and indices therefore do not cause collection over a factorized residue sum; newly produced invariants follow the same rule. Model recipes and serialized diagram expression strings remain source boundaries; live canonical and runtime graph fragments retain the checked tensor carrier described above.

Diagram numerators requested with `in_lmb=True` use the stored loop-momentum basis before tensor simplification. Network parsing lowers a self-dual tensor square to a product so the selected contraction strategy also handles squares of routed momentum sums. With contracted-sum expansion enabled, Schoonschip distributes numerical coefficients after each local contraction, exposing cancellations without distributing symbolic spectator factors. Recursive parsing with no depth limit reaches contractions nested inside scalar coefficients; this does not request a global polynomial expansion.

Idenso builds a depth-limited Spenso network to plan contractions. The network shares the enclosing tensor’s admitted interfaces. A tensor’s public interface lists its surviving axes. For a self-contraction such as `T(i, i)`, the public interface is scalar and the constructor still supplies two ordered incidences to the network. Each symbolic leaf carries its expression, ordered slots and admitted regional facts. A leaf with a distinct boundary keeps its own declaration. Live private contractions are tracked on demand by `IndexBindings`/`OuterBindings` rather than persisted as dead collision history. The tensor allocates its graph and reduction state on demand.

Typed tensor collection uses the shared graph/tape representation to select tensor sectors and preserve unrelated scalar coefficient subtrees. Selected payloads retain their complete slots, powers and shorthand structure; collection does not promise polynomial simplification of opaque coefficients. Structural cancellations and enabled tensor identities remain available without distributing a graph numerator. Algebra reduction and contraction share a regional scheduler, with independent permissions for identity families and structural connections. A color-only request therefore reduces color payloads while retaining unrelated spin and momentum structure. Callbacks validate their resulting interfaces through that same typed boundary. Chain-projector structure inference combines the exposed slots of its factor sequence when no direct slot or index-bundle arguments are present. Enabled chain and trace materialization expands the projector through its existing owner before constructing links, so symmetric, antisymmetric and cyclic sequences retain their external indices.

CFF final residue assembly validates the complete cut-key shape of every summand, then uses Symbolica's native bulk addition once per cut order. Projected sectors and direct-route selector materialization retain their already mapped branch values until this merge. This avoids repeatedly copying the growing numerator; it merges existing top-level sums without distributing product factors or constructing common denominators. After all selected forests are assembled, final factor collection protects complete functions and powers. Inverse-containing factors and selectors stay local to each occurrence; tensor sums under products retain their original contraction boundary. The collector therefore recovers common numerator factors without clearing denominators, sharing branch guards, or pulling a summed vector across independent contractions. Repeated collection stops at a fixed point.

Vakint's pole-order query uses absolute series depth zero, which includes every pole without searching indefinitely for a nonzero leading term in an exactly cancelling coefficient. The complete coefficient remains available to the separate finite/evanescent Laurent expansion; that expansion's depth is unchanged.

Tensor-network edge joins use Linnet's existing dense edge swap, which updates the moved edges through their owning half-edges. Each join therefore avoids a scan over the growing graph while preserving its edge payloads and merge flow. Operator merging uses its existing disjoint union groups to mark newly internal half-edges directly from each group's node crowns. One shared deletion set preserves original self-loops, dangling slots and edges between groups without allocating and combining graph-sized masks for each operator island.

Ready-operation batches likewise retain sorted visible half-edge lists per operation. Disjointness checks and the optional batch union visit these lists; counts use their lengths. Node identification consumes the same ordered list and its exact membership predicate, preserving the dense subset's representative node and newly internal edge marks, including partially hidden edges. Sequential, parallel and partial-rewrite strategies use this common payload. Only extraction materializes a dense subset for an individual operation, with the complete graph extent. Retained batch membership therefore scales with touched incidence rather than the product of graph size and ready-operation count. Root alignment uses the existing traversal's discovery order to collect one root per visited node, without converting that traversal to child vectors. Requests for disjoint node crowns commute. The traversal is released before the graph's node-store conversion, which still normalizes sibling ordering.

Rational-shell extraction groups equal denominator multisets through sums, products and powers while leaving denominator-free numerator subtrees opaque. It adds powers and numerators, prunes exact zeros, and never constructs a global common denominator. Positive typed denominator factors remain indivisible numerator blocks with their complete polynomial and signed binding. Compatible sectors merge before reconstruction. Exact cancellation at this boundary returns the existing typed zero with all cut-order outputs preserved, before any energy map or orientation is required. Frozen domains and localizers remain part of the compatibility test; opposite terms in different domains do not cancel. After each independent component contour, states with equal remaining requests and bindings share numerators when their carriers agree, or share carriers when their numerators agree. Grouping repeats until the state count stops decreasing, because one sum can create an equality for the next grouping pass.

Every algebra bucket retains one deterministic physical source witness. The existing source builder inherits original incidence, contracts omitted edges, and adds serial copies for raised occurrences. Only certified serial paths or pure cycles permit incidence contraction of equal channels. Nonadjacent equal channels can merge algebraically while retaining distinct edges in that witness. Exact signatures validate routing and its sign; they never infer endpoints. The source separately checks rank, measure, boundary attachments and contour. The class numerator is certified in one neutral momentum frame, independently of denominator routing, mass, multiplicity and domain. The signed occurrence lift obeys `H=hR`, `P=rR`, hence `H^0=hrP^0`.

Completed hard numerator factors may use any certified occurrence of their class, including occurrences inherited from different physical owners. Equal channels with unequal masses or prescriptions remain distinct pools. A hard carrier without a surviving class uses an exact fixed affine lift through retained base occurrences and external shifts; it creates no new pole family. Physical source ownership and soft crown provenance retain their restrictions. Non-vacuum exact sources retain pure-external boundaries as explicit source-crown hedges. Future on-shell insertions such as `(m,0,0,0)` require an explicit fixed boundary payload rather than inferred attachments.

The immutable CFF assignment is constructed compositionally. Sums take the componentwise maximum, products and registered multilinear arguments add degrees, and positive integer powers retain compressed repetitions. A deterministic checkpoint with a doubling interval detects assignment cycles after a transient while retaining one offset context, including packed tails beyond 64 occurrences. The inert cyclic, symmetric and antisymmetric tensor projectors use the same slotwise degree rule while keeping their symbolic heads intact. Freely assignable leaves use cyclic offsets within each class; opaque blocks use deterministic least-loaded placement. An ordinary affine request admits one candidate. A nonlinear request admits at most three distinct valid candidates: baseline, packed unavoidable excess, then reversal of the best-scored placement (rotation only replaces a duplicate). Each challenger changes one eligible occurrence pool, with no Cartesian search across pools.

Selection uses native `generated.expression.orientations.len()` before surface conversion and host selection. Maximum rank, descending rank envelope and stable candidate order break ties. The cache key preserves exact ordered capacities; identical physical energies do not authorize permuting loads. This bounded selection is not an exhaustive minimum. The sunset regression compares complete signed contours against independent residues: at energies `(2,3,7)`, the degree-five and degree-seven values are `1213/16387080192` and `-365/47775744`. It covers all 126 degree-five distributions over the five equivalent occurrences and the allocator's degree-five/seven proposals. It imposes no native row count or proposal order. All losing generation belongs to selection cost. Soft routing retains its existing exact-basis/Pareto frontier for off-shell proposals, including every fixed external shift. Its at-most-three native generation trials do not bound that separate frontier's preparation cost. Root-expression reuse retains its established capacities.

Generation profiling includes raw physical-degree reports and the complete outer routing selection interval. Raw CFF requests separate source reconstruction, degree/preparation, native generation and postprocessing, and selection records the winner explicitly. This keeps winning generation separate while charging every losing proposal, its preparation and destruction to dispatch. Full local UV accounting uses completed nonroot forest nodes; child projection timers alone do not include the outer routing and assembly boundary.

One nonserialized `Local4dProjectionContext` spans all requested representations for one graph. Shared four-dimensional results remain on the forest nodes across projections. Its deterministic LRU caches retain canonical sectors, owned source analysis and immutable numerator templates together (48 MiB, 4,096 entries), winning CFF payloads and contender counts (64 MiB, 4,096 keys), and component-local mapped subtrees (16 MiB, 16,384 entries). Owned keys, containers and symbolic payloads are charged; oversized entries bypass retention. These are retained-payload limits, not RSS limits. Clearing or evicting entries changes computation cost only. Source preparation owns its parsed incidence and signed namespace maps, so a warm hit skips reconstruction without retaining a borrowed graph adapter. The context belongs to one graph computation and cannot be reused for another graph; its keys describe that graph's requests rather than a global graph registry. Representation-dependent generation keys retain the selected mode. Projection reuse tests compare complete coefficients with cold, warm, disabled and evicted retention, while checking only the configured byte ceiling. Hit counts, prepared entry counts and traversal order remain diagnostic observations.

`PlannedExactSourceNumerator` owns the assignment, prepared expression and exact signed mapping context behind an immutable `Arc`. A cache miss prepares the same generic template. Capture-free loop/occurrence parameters remain symbolic until a residue row arrives; each subtree records its exact dependencies. Mapping converts required energies once per row and memoizes only the relevant sample tuple. Constants are reused unchanged. Zero contact samples and the order of inactive-energy elimination are preserved. Mutable row caches live outside the immutable template and are cleared after each component wave. No graph-specific tables, global caches or serialized caches are involved.

Projected local-4D assembly maps one ordinary numerator template per compatible component family. Subsequent components see that template with earlier residue coefficients still formal; joint rows append only scalar arguments, representation-specific carriers and their source-map tuple. Families merge only when their remaining denominator powers, ordinary body, logical tensor interface and ordered formal signature agree. The final outer-CFF preparation keeps the ordinary numerator and scalar carrier visible as separate factors of the same certified routing product, then binds both with the same complete outer map. Derivatives can couple components, so this representation generally retains a joint residue sum. It does not replace that sum by a product of independent sums without a dependency proof, or copy the complete numerator into every row.

Each candidate prepares or reuses its exact immutable template before native CFF generation. Preparation certifies the occurrence diagonal in a formal spatial/temporal frame, including fixed external four-vectors. The selected payload carries this same certified template into row mapping. Profiling separates winning template construction from discarded candidate construction; all discarded preparation and cache work count toward dispatch overhead. Its only distribution is the finite projector action on an affine energy sum; numerator products and powers remain intact. A positive denominator block with a pinched hard carrier keeps its whole polynomial and an exact source-owned affine-rewrite witness. Only that witness permits joint fixed dependencies in the existing planned factor; uncertified mixed ownership and soft provenance keep their original rules.

The full reconstruction invariant, sign argument for `D(Q)=D(-Q)`, and worked fixtures are documented in #link("exact-powered-denominator-cff-lifting.typ")[`exact-powered-denominator-cff-lifting.typ`];.

The production numerator remains factorized. Degree analysis traverses its factors without expanding them, each UV step attaches only newly owned factors, and final assembly attaches outside and global factors exactly once. When one outer CFF serves independently evaluated residue branches, its capacity is the per-edge maximum of their separately analyzed factorized products, including the common remaining numerator. Equal branch bodies need only one rank analysis; opposite bodies remain independent and cannot cancel each other's capacity. The analysis streams degree maps without constructing a tagged symbolic sum. Initial-cut and tree-edge energies remain outside this internal CFF capacity domain; stored production-root CFF reuse retains its existing boundary. For higher power projection, the term parser splits only the completed expression's outer Taylor sum when its addends carry separate denominator topologies. Nested numerator sums and positive typed `GS.den` factors remain factorized and are never cancelled against denominator occurrences upstream; generalized CFF owns the resulting pinches and lower sectors. For higher powers, interpolation may replace an EMR energy by `a*M`, where `a` is a signed integer and `M` is the common auxiliary CFF numerator-sampling scale. This is an EMR substitution, never an LMB rewrite. Production evaluator parameter lists always include `M`, and runtime settings require `M != 0` for every process. The physical result is invariant under changing its nonzero value.

The signed sampling coefficient is neither a physical edge-direction sign nor the runtime residue-map-key selector `sigma(map_id)`. Pole signs enter the generation-time affine map, after which an orientation entry stores `a` in `LinearEnergyExpr::uniform_scale_coeff` and its interpolation weight stores the compensating inverse power in `CFFVariant::uniform_scale_power`. Multiple numerator maps may therefore share the same coarse orientation. Their complete loop/edge energy maps and distinct `numerator_map_index` values remain attached to the factorized numerator. Each such entry has its own complete map key and therefore its own `sigma(map_id)`; entries must never be merged merely because their physical edge directions agree.

Integrated finite UV terms retain their exact source-local EMR maps. Production map-key selectors partition complete generalized residue-map entries but do not replace those maps. In orientation-local direct-3D generation, shrinking a UV subgraph preserves the orientation selected on every surviving outer edge. Among the cut-valid full orientations which extend that outer assignment, one deterministic inner orientation is selected to host the complete integrated finite counterterm; the other inner extensions receive none, so summing orientations counts the addback exactly once. In explicit-sum direct-3D generation the same reduced residue is kept once without a selector. Projected local-4D counterterms are likewise selector-free: each completed exact source owns its full source-local residue sum, independently of production-orientation IDs. After that sum, a projected sector stores only its coefficient and frozen localizing factor. Its child map lengths need not agree across Taylor topologies. Actual outer branches keep their own maps until the coefficient and remaining numerator have been mapped, then sum by cut order. Typed zeros retain the allowed cut keys without requiring a map; direct and integrated localization retain their own production-host rules. The empty UV forest is the ordinary factorized production root in both local-UV routes; the expanded-4D setting changes only proper, nonempty UV nodes.

Final assembly uses one `Integrands` map of cut-indexed factorized expressions. UV markers and tensor replacements act on those expressions before the ordinary evaluator preprocessing; there is no parallel deferred-body state. Direct-3D sequential forest construction composes the same local and integrated replay operations used by disconnected forests. Integrated localization registers its source surfaces before either Taylor branch reads the graph, and its normalized localizing factor remains inert under subsequent Taylor operations. Evaluator preparation skips residue-selector parametrization when the selector symbol is absent, and skips orientation collection when neither theta nor IF occurs. Expressions with conditionals retain the existing guarded-branch rewrites so inactive residue-local inverses are never evaluated.

An LTD UV source can carry higher Laurent orders at a selected physical pole than
the production root. Its smooth localization factor therefore follows the actual
source's order inventory. Final addition combines these independent source maps
over their union of orders, treating absent coefficients as zero while requiring
the same selected physical axes. Multiplication and CFF assembly retain their
strict matching-key checks; numerator definitions remain shared.


The shared CFF core also returns its surviving-denominator-rank source frame as typed metadata. GammaLoop consumes that bridge exactly once for root, reduced, and exact production CFF sources, cancelling the shared-core-local uniform convention before the physical Minkowski measure `i^L/(2*pi)^(3L)` is applied. Integrated UV addbacks use the same convention, with additional Vakint normalization `1`. The NLO acceptance layer independently generates orientation-local direct 3D, explicit-sum direct 3D, and projected local 4D with local and integrated UV and threshold counterterms. It compares complete GL0/GL2 values at a common native- Arb point in all three routes; the fast Monte Carlo tests integrate explicit-sum 3D. DD acceptance checks the inclusive `(alpha_s/pi) * LO` correction, graphwise UV-mass and localization-scale independence, cancellation of total renormalization-scale dependence, opposite GL0/GL2 squared-scale logarithms, and the physical and projected EMR energy bounds. TT acceptance retains the published fully-MSbar control and adds a separate
pole-mass test with OS quark self-energies and MS-bar vertex corrections. The
OS test includes virtual ttbar and real ttbar-g cuts, requires agreement with
an independent inclusive vector-current reference, and varies the UV mass
and localization scale at the summed/integrated boundary. The full statistical
scale scan belongs to the main-push suite; small exact algebra and pointwise
route controls remain separate.

Direct-photon benchmarks use the off-shell spin projector `-g^(mu nu)` and no picobarn conversion. The inclusive lepton-process targets instead use the Eq. (7.1) normalization `2(4 pi alpha)/(3 Ecm^3)` and the conversion to picobarns; individual lepton-process graph components are not assigned the unconverted published photon targets. Acceptances require positive real LO and the signed real NLO correction, checking the imaginary component separately. Diagram contributions can have either real sign. Current validation results and measured timings belong in the accompanying test evidence and PR.

The raw forward graph already contains inverse-process UFO vertices with their Hermitian-partner spin structures and couplings. An additional RHS numerator adjoint would conjugate those structures a second time. Marking vertices and virtual propagators, together with the reversed RHS virtual contours, instead gives `(-1)^C_R`, with boundary hairs retained in the RHS component count. The complete LU residue factor is `2*pi*i*(-1)^C_R`, hence `-2*pi*i` for connected RHS, while retaining the cut propagator numerators exactly once. Bare, local and integrated UV, and threshold branches use this same cut-group factor. Runtime subtracts threshold helpers with left `-i*pi` and right `+i*pi` integrated coefficients; iterated terms use their product. See #link("phase-conventions.typ")[phase conventions and the independent conjugation audit] for the cut-line `i` cancellation, intrinsic complex CKM phases, and the unsupported complex-mass-scheme boundary. There are no conjugation modes.

The scalar local-equivalence matrix is generated from the scalar model rather than from hand-built graph data. Its lanes without an additional numerator retain the full UFO Feynman rules; companion probes use only Feynman-rule-local edge factors, and there is no graph-specific production branch. The matrix enables local UV, integrated UV and threshold counterterms while comparing orientation-local CFF/from3D, explicit-sum CFF/from3D, CFF/from4D, and LTD/from4D, including native-Arb checks. `just test_LU_scalar_xs` selects the strict fast lane with `ci-optim` compilation and stops on the first failure. Complete acceptance separately selects the whole scalar family under `ci_full`, including the GL16 quartic case excluded from the fast lane. Nonzero route comparisons require finite values and precision-scaled relative agreement. Independent exact source, cut, or threshold certificates permit separate absolute-zero bounds; small magnitude alone does not qualify. Each bound is a dimensionless precision-dependent tolerance times the characteristic physical scale. For these three-loop scalar decay fixtures with six cubic vertices and numerator rank `r`, that scale is `E_cm^(1+r)`. Raw additional weights include their recorded event normalization before comparison; detailed decomposition values already carry it. A certificate for a complete higher-pole residue does not certify its separate derivative-order contributions. The curated suite includes the six base scalar graphs GL00, GL02, GL04, GL08, GL09 and GL24. Each profiles direct local3D separately for every complete residue-map key and projected local4D after the complete residue sum.

Profile samples carry their candidate LMB into canonical source preparation. The source promotes the input momentum tokens exactly, then routes them into the selected graph's stored LMB before native materialization and stability rotation. This also applies when the selected graph is a non-master member of a group. Ordinary direct momentum inspection supplies no candidate LMB and keeps its existing coordinate convention.

UV profiling defaults to `only-divergent`: every expected cycle union with DOD \>= 0 is tested using the generation LMB when suitable, otherwise the first suitable basis in the deterministically sorted complete LMB list. The exhaustive `all` mode is opt-in. Amplitude and LU inputs share this behavior, with graph and Cutkosky-cut selectors for LU profiling and a colored final failure summary. Per-key profiling is defined for orientation-parametric, localized direct local3D. Selector-free explicit-sum direct local3D and projected local4D are summed representations and reject that request.

=== 3.3 Tensor-network contraction order
<tensor-network-contraction-order>
Generic metric normalization retains its ordered vector, redundant-metric, vector-power, metric-power and trace passes. The first two passes traverse the factorized expression from the root downward and use conservative symbol-tag checks before applying their unchanged rules at the current node. Ordinary momentum components and scalar dots avoid unnecessary wildcard matching. A matched replacement keeps the original descendant-skipping behavior, and the redundant-metric pass still runs to a fixed point. In particular, metric-power normalization continues to precede tracing.

Evaluator construction normalizes its factorized input once, then parses each existing top-level summand into an independent Spenso network. This bounds network preparation to the current summand. Products, powers and nested sums retain their grouping. Parsing and contraction use `ParamTensor<ShadowedStructure<Aind>>` throughout, with symbolic `Atom` components. The HEP tensor library supplies `ParamTensor<ExplicitKey<Aind>>` entries, including exact metric and identity components. Numerical evaluation remains a later evaluator step.

Shared numerator families are lowered before this outer contraction. Preparation first groups complete contractions of family calls with their surrounding tensor factors, including trace and chain contexts. Closed additive scopes are prepared from the inside out and remain factors in surrounding products. The existing tensor collector exposes residue sums over opaque family calls while preserving inline numerator sums, scalar coefficients, independent closed products and conditional guards. Only a closed tensor interface becomes a shared joint body. Each call occurrence receives fresh scalar formals and private contraction indices; exposed ports retain their identity. Existing chains and traces own their implicit endpoint markers: chainification keeps those scopes opaque, and joint preparation rejects substitutions that would introduce nested binders. A structural template reuses this body across physical argument rows. Parameter-dependent tensor ports and formals captured by existing aliases retain their original family boundary. Only referenced bodies are then contracted, once per definition in an evaluator stack, and any remaining open tensor indices are represented by temporary tensor calls. The outer contraction closes those indices and selects the corresponding scalar component functions. Only generated functions reachable from the final roots and scalar aliases are registered; outer projectors can discard otherwise populated components. Component and scalar-alias signatures retain only their required formal arguments, including transitive alias dependencies; physical family signatures still describe the complete energy map. Known sparse zero components vanish, while unknown families and invalid index dimensions remain errors. All evaluator modes receive the resulting function-map definitions. The pinned Symbolica translator inlines these scalar functions when generating instructions, so a compact input does not by itself guarantee fewer runtime operations. Closed shared bodies avoid enumerating their open tensor components; generation and runtime effects still require measurement.


During open component enumeration, a family callback collects compact factors
once per distinct raw scalar value. Equal values reuse that result within the
callback. The profiling counters record requests, cache hits and unique inputs.
Each component retains its original logical position and function registration
order.

Before parsing a summand's complete contraction, evaluator preparation may materialize an existing additive tensor factor of its root product. It inspects the parsed factor's actual scalar and tensor entries and admits only Gaussian integers (integer real and imaginary parts), with a nonempty self-dual exposed boundary. Exact Gaussian-integer components retain symbolic arithmetic at arbitrary integer size. Floating coefficients decline this preparation and retain their original contraction order. Conservative Cartesian-capacity and component-size estimates reuse the 16 MiB eager tensor-sum budget. Explicit lazy tensor sums skip this preparation. Qualifying factors use the same execution and contraction strategies as the complete network, retaining their symbolic components and index ownership. Existing network multiplication joins them to the grouped residual before scalar aliasing and sum-boundary closure. When no factor qualifies, preparation parses the original summand directly. Taylor and other raw symbolic callers do not use this finite component preparation.

Each network aliases large scalar references and contracts its tensor products, then carries the root and definitions in Symbolica's existing `AliasedAtom`. Selectors stay visible outside these scalar definitions. Distinct network, summand, output and concrete-orientation scopes prevent handle collisions; fresh symbols also avoid registered alternate names. Handle lookup avoids hashing subtrees larger than any key; renaming still visits their children. Explicit alias resolution retains its exact fixed point for nested or newly exposed handles, avoiding unrelated hashes and copies of alias-free results. Within a network, bulk Atom addition accepts every leaf whose existing scalar conversion succeeds, including rank-zero tensors and lazy sums with scales. The conversion preserves alias handles and rejects open tensors before the store changes. Owned scalar results move into the existing bulk or streaming sum, avoiding repeated pairwise addition of large closed-tensor results. Scalar roots and their definitions are combined before global evaluator optimization; open tensors, including open zero tensors, remain invalid scalar outputs. Optional evaluator variants borrow these scalars before the final parametric evaluator takes ownership. Root substitutions also apply to alias bodies. Concrete residue-map selection precedes physical orientation signs and prunes unused definitions, keeping inactive singular branches out of evaluation. After tensor contraction, scalar sums with the same complete residue-map condition share one lazy guard. Their bodies remain inside that guard so numeric construction can share calculations without evaluating an inactive contribution.

For scalar `SingleParametric` programs with runtime residue dispatch, evaluator construction compares zero and two common-pair elimination passes. The default trial requires at most 64 orientations and 1 MiB of aliased source. The zero-pass program must have at most 16,384 instructions and one million arithmetic operand pairs for the trial to run. Dual programs and retained sub-evaluators use zero passes by default. The comparison follows the exported instruction stream for every generated orientation using exact residue identifiers and orientation signs. A candidate must lower total modeled work on at least one path without increasing total work, addition work or multiplication work on any path. Unknown guards keep the zero-pass program. Explicit common-pair settings are honored, including when multiple scalar programs are merged; ordinary DAG sharing remains enabled.

The actual Symbolica evaluator registers the retained definitions in its function map. When source storage is enabled, stored roots and complete function-map entries together form the source representation, including for archive reloads. Selector-free inputs and empty function-map replacement lists retain that ownership without copying the expression. Once symbolic programs are built, unstored source expressions are released before dual and numeric programs are constructed. Profiling separates expression preparation, Symbolica construction and numeric-program conversion. At this finite component boundary, a ready tensor whose exposed indices all contract with a pending tensor sum is attached to each immediate sum branch first. One expression traversal selects all eligible disjoint outermost sums, including siblings within a product. Small product wrappers copy only the closing leaf references and their exact slot order, flow and internal traces. Native arms and sum shells stay in place; stable half-edge identifiers bind the consumed inputs while residual seams remain untouched. The wrappers are appended together, followed by one deletion and operator merge per wave. This reduces the sum's open tensor rank before large component expressions are constructed, without repeated extraction of a whole sum or its arms. The tensor store is shared by reference and scalar spectators stay outside; sums are not multiplied through other sums, powers or opaque functions. Repeating the transformation decreases an existing sum's exposed rank. Eligibility requires self-dual exposed sum slots, so shared edge descriptors retain their exact endpoint meaning; internal dual contractions and spectator incidence are preserved. It changes the contraction graph, leaving the input Atom, raw Taylor algebra and selected energy assignments untouched. Symbolic networks used to reconstruct numerator Atoms do not invoke this preparation.

Completed contraction waves reclaim tensors no longer referenced by the whole network graph. The owned store moves surviving entries and remaps every tensor leaf variant, including shared references and scaled sums. Tensor indices are local execution handles and may change between waves. Reclamation occurs only after replacement leaves are installed and deferred node identifications are finished; parallel workers first return all additions from their borrowed overlays. Extracted subgraphs cannot determine whole-store liveness. Scalar indices remain stable, preserving alias handles embedded inside expressions and the original definitions used during final restoration. No symbolic expression is rewritten by this storage compaction.

The default `intermediate_cost` preset selects `MinIntermediateCost`, a configuration of the existing `ContractionStrategy` implementation. It changes pair selection, preserving the scalar, trace, library, disconnected-product and final cleanup rules.

The greedy score first estimates copied symbolic payload, then symbolic normalization work, before using sparse support, tensor volume and rank as later criteria. For a candidate pair, let `J` count the estimated nonzero entry products with matching contracted coordinates. Let `b` and `t` be each operand's mean entry bytes and top-level terms, rounded up. The two leading scores are `J * (b_left + b_right)` and `J * (b_left * t_right + b_right * t_left)`. Sparse support supplies the join count without multiplying coefficients. Otherwise the fallback uses the Cartesian entry count, capped by output and contracted-coordinate volume for single tensors. That cap is not applied to lazy sums, whose terms may share coordinates. The existing bounded output-support join and deterministic operand-order ties remain in use. The bounded join counts output coordinates through borrowed slices of its immutable support groups, avoiding per-product coordinate copies while merging equal output coordinates from distinct contracted groups by their contents.

These scores estimate work before cancellations. They are not physical memory bounds or a prediction of the globally best contraction sequence. They use existing structure and scalar-size profiles, with saturating arithmetic; the planner performs no speculative contractions or numerator expansion. A higher rank intermediate can therefore be preferred when its estimated cost is lower. Performance claims require identical-input measurements of both time and memory.

The previous sparse-aware preset and all other presets remain explicit choices. To restore the preceding production configuration in a run card, use:

```toml
[cli_settings.global.generation.evaluator]
spenso_execution_mode = ["Sequential", "MinResultRank"]
tensor_network_contraction_order = "sparse_atom_aware"
```

Within a running session, switch the preset with the existing command `set global kv global.generation.evaluator.tensor_network_contraction_order=sparse_atom_aware`. Use `intermediate_cost` to select the default again. The preset applies to `ContractionMode::MinResultRank` with the supported sequential executors; explicit `SmallestDegree` selection is unchanged. The existing `bnl_evaluator_atom_mwe` diagnostic exposes the same choices through `--contraction-order`, using hyphenated names such as `intermediate-cost`.

== Lifecycle and Data Flow
<lifecycle-and-data-flow>
=== 1. Startup
<1-startup>
+ CLI parses command input (`OneShot::parse_env_with_capture`).
+ Initialization runs (`initialise()`), installs hooks and symbol
  registries.
+ State is loaded from state folder if available (`State::load`),
  otherwise default state is created.
+ CLI settings/runtime defaults are loaded and synchronized with tracing
  filters.

=== 2. Process Generation Flow
<process-generation-flow>
+ `generate` uses the shared FeynKit parser to construct a required-loop `Request`,
  then stores its separate numerator, selection and grouping settings.
+ FeynKit generates compact physical diagrams, builds their numerators, applies selection,
  and groups them through the explicit staged API. `Run` supplies runtime controls only.
+ Each final diagram is converted once into a GammaLoop runtime graph,
  which adds only derived evaluator and integration state.
+ `ProcessList::preprocess` delegates to amplitude/cross-section
  preprocessors.
+ `ProcessList::generate_integrands` builds `ProcessIntegrand` instances
  from preprocessed graphs.
+ Optional compile/export steps persist compiled evaluator artifacts and
  DOT/standalone outputs.
+ Each generated integrand embeds its frozen f64 backend choice in
  `integrand.bin`:
  - `eager`
  - `symjit`
  - external `c++` / `assembly` plus the external compile options used
+ Runtime-only evaluator backends are then activated from that frozen
  metadata:
  - eager uses the saved eager evaluator directly
  - symjit is rebuilt after generation/load from the saved Symbolica
    evaluator
  - complete external compiled artifacts are loaded while the saved
    state is activated
  - missing external artifacts leave the frozen backend metadata
    unchanged but activate the portable eager evaluator for the current
    session
  - if external loading fails and startup globals explicitly opt into
    symjit, GammaLoop falls back to symjit for that integrand and logs
    it

Diagram grouping selects a common momentum chart from a colored skeleton.
Ghost arrows encode physical ghost flow: reversing an edge's stored endpoints
and conjugating its particle leaves that skeleton unchanged. Mass/spin coloring
identifies a ghost with its antighost, so the canonicalizer reverses the temporary
skeleton arrow for a negative-PDG ghost. Sorting the final graph retains its
existing endpoint and particle rules, including on a second canonicalization
pass. For neutral adjoint QCD ghosts, the left/right charge-conjugation step
preserves ghost number, keeping the differentiated endpoint fixed. It
conjugates the quark fields using the existing particle rule. The correction
is restricted to neutral color-adjoint ghosts; charged electroweak ghosts
retain their existing treatment. Closed ghost loops receive their Grassmann
sign. A directed self-loop's
automorphism factor already includes its symmetry and receives no extra factor
of two. Generation parses and validates the original graph before grouping.

For uncut diagrams, the skeleton may colour internal lines by their propagator
denominator alone (`GraphGroupingOptions::identify_equal_denominators`), so lines of
different species with equal denominators, such as a W and its Goldstone boson or massless
gluons, ghosts and quarks, can share a class; numerators are still compared. The class is the
mass for `P^2 - m^2`, the mass and the width with the width of the particle, and for another
denominator its text with both, which the text may call `Mass(id)` and `Width(id)`. Lines without a
propagator share a class for each mass. For a denominator other than `P^2 - m^2`, a particle and its
antiparticle need the same width and one and the same denominator, even in the momentum. Otherwise
the class is the particle itself, and the sign of its momentum counts. So lines of one class have
equal denominators and the same form of `Model::line_form`, and a check of the masters of the groups
sees every line that has to be refused. The skeleton of a cut or sewn diagram colours its lines by
mass, spin and this class. A medium weights each
line by its statistics and chemical potential, which the denominator does not record, so GammaLoop
turns the option off for non-vacuum generations. Their lines are then coloured by propagator class,
spin and chemical potential.
When flow normalization leaves its ordered vertices, edge IDs, particle data
and directions unchanged, the normalized graph reuses that parsed state.
Changed flows receive a separate parse with their own momentum chart.
Spatial-momentum validation examines the normalized factorized numerator and
all prefactors before tensor-network parsing. Indexed printers use ordinary
function notation for malformed calls, so validation can report the error.

Numerator-comparison samples use incoming and outgoing wavefunction keys with
the same flow convention as amplitude generation. A sewn external edge has two
occupied endpoints and therefore samples both wavefunction heads; an unsewn leg
samples only its declared external state. Each head keeps its connection-local
sample label. Only the explicit symmetric-polarization option shares those
labels; sampling does not impose complex conjugation between the heads.
Model scalars remain symbolic unless full numerical substitution is requested.
The configured tensor samples retain their own Lorentz contractions and scalar
substitutions. Exact comparison uses typed coefficient proofs; rescaling may
cancel existing common factors but does not expand a graph numerator to prove
a polynomial identity. An inconclusive comparison keeps separate graph groups.
Graph numerators remain factorized throughout.
After grouping, the scalar symmetry weights are combined over a common
denominator before testing whether the class vanishes. This also removes zeros hidden
behind polynomial denominators in the member ratios; stored provenance and
nonzero coefficients retain their existing form.

The compilation snapshot persists `jit_direct_translation`, enabled by default.
Direct translation lowers instructions to SymJIT IR and uses O2. The indirect path
caps the configured level at O2 and disables its extra common-expression cache;
compaction remains disabled for complex temporary layouts. Both paths consume the
same saved numeric evaluator. Runtime JIT programs are rebuilt after generation or
loading rather than persisted as raw MIR blobs.

=== Threshold directives and solve groups
<threshold-directives-and-solve-groups>
`graph::threshold_counterterms` owns the strict versioned DOT schema and graph-independent
normalization. Explicit variants require a complete parent LMB; absent declarations request
the maximal inferred side defaults. On an ungrouped graph or group master, the short `save dot`
level omits directives equal to that generated default and import recognizes a stated
default as generated; a group member writes only explicit directives, which grouping refuses. The amplitude and cross-section process resolvers attach
native subspaces, side ownership, physical/raised-cut associations and stable variant IDs in
`ResolvedThresholdCounterterms`. Its materialized export combines persisted association-local
bases with the original declarations; the runtime evaluator registry and flattened display
rows cannot reconstruct that generation provenance.

Projected E-surface existence bounds use the surface's own signed topological
boundary and its complete affine momentum routing in the declared parent LMB.
The complement stays fixed as spectator data. These signs do not come from the
hosting physical cut; sewn initial-state edges are excluded at both endpoints
when reconstructing the boundary.

`SubspaceData::solve_signature` is the shared geometry identity: selected defining edges paired
with their full signed fundamental cycles, each normalized along its defining edge. Parent
IDs, slot order and the complement chart are excluded. An optional explicit `group_id` refines
this identity; incompatible signatures sharing an ID fail with all offending associations
listed. Constituents of a merged higher-power residue must agree on their variant directives
before aggregation. Grouped-amplitude explicit metadata uses master topology, while native
implicit defaults retain member equations; cross-section non-master metadata is rejected.

The overlap owner in `subtraction::overlap_subspace` partitions by these identities and builds
each group's maximal overlaps and SOCP problems independently. Cross-section runtime first
prepares every accepted cut's own LU rescaling and external data. All equivalent surface
instances then participate in the shared problem, including instances owned by other cuts.
Foreign surfaces remain in the group's multichannel complement even when only local
counterterms are being evaluated. The chosen active center is transported by defining edge
to each native parent; fixed complements, radial powers and LU Jacobians remain association
specific. Incompatible spaces never share centers or threshold multichannel normalization.

The multichannel weight of a center is the product of an even power of every surface that the
center leaves out, normalized over the centers of the group. Each surface value enters relative
to the quadratic mean of all surfaces in the group. Centers can leave out different numbers of
surfaces, so products of values in GeV would favor the center with the fewest factors almost
everywhere. The relative values make the weights independent of the energy unit.
`overlap_subspace::OverlapGroup::multichanneling_weight` evaluates them for cross sections and for
all amplitudes. Two evaluations with different guarantees share this work:

- The exact path takes every precision beyond binary64, and the binary64 points that the shortcut
  below leaves. It treats the products, their sum and the numerator and denominator of every Taylor
  coefficient as dyadic numbers, and rounds each ratio once to the precision and exponent range at
  hand. A double-double ratio rounds its leading limb, then the exact rest. High powers can take more
  memory than there is, so every number has a storage budget of $2^16$ bits. It counts the
  significant bits of each limb and an overhead of 4096 bits per limb, where limbs are the parts of
  a number that long runs of zero bits separate. A budget thus holds fewer significant bits than its
  size, and at most 16 limbs. Beyond it, a number keeps its leading limbs, at any distance from each
  other, with an error bound. A coefficient is accepted only if all ends of the bounds round to the
  identical number, including the sign of a zero. Otherwise the evaluation repeats with a budget of
  $2^20$ bits, or at most 256 limbs. If this leaves any coefficient open, all coefficients of the
  weight are undefined (NaN), never an approximation. This happens next to an exact tie or if a
  derivative cancels below the bounds, for example to zero for proportional surfaces, and only for
  products beyond the larger budget. The derivatives of a weight $w$ above one half are those of
  $-(1 - w)$, so the product of a dominant center does not cancel in them.
- The binary64 shortcut takes the ordinary points in floating-point arithmetic with error bounds. It
  applies if these certify a relative error below $1.2 dot 10^(-13)$ for every coefficient. The
  coefficients are not correctly rounded, so their sum over the centers matches one, or zero for a
  derivative, only within that relative error of the individual coefficients.

The exact path stores exponents in 128-bit integers. It checks the exponent of every sum, product
and error bound against the limit $2^125$. The exponents of the surface values stay below $2^31$, so
no intermediate overflow or underflow occurs for any power below $2^64$ and any realistic number of
surfaces. Beyond the limit, the weights would be undefined (NaN) rather than wrong. Only the surfaces
that matter need a finite value: all of them where the centers leave out different numbers,
otherwise those which some center leaves out, and none for a single center.

The groups which share a weight must be maximal: no group may cover a subset of the surfaces of
another. The nested group would keep a finite share where the surfaces that it omits coincide with
surfaces that it covers, and the residues of these poles would no longer cancel. The overlap search
only returns maximal groups. `overlap::OverlapStructure::localized_to_existing_surfaces` restricts
the groups of a graph group to the surfaces of one graph and drops those that this makes nested.
Cross sections and amplitudes with explicit variants normalize over the unrestricted groups instead,
including foreign surfaces.

On a raised cut, the LU rescaling `t` is differentiated along rays through the active momenta
`K(t) = t k + s` of the parent basis, where `s` is the external momentum in the routing of its
defining edges. Their center is `C(t) = s + (t/t*)(C - s)`, so the displacement
`K(t) - C(t) = (t/t*)(K(t*) - C)` keeps its direction and only scales its radius. The counterterm
integrates to zero around any interior center, so the motion of the center does not change the
integral and adds no Jacobian. Any other motion, such as that of a fixed center or of `(t/t*) C` for
`s != 0`, would add a term `~ 1/r^d` near `r = 0` to the derivative of `(r*/r)^(d-1)`, which is not
absolutely integrable. The solve of the projection `alpha(t)` and the evaluation of the counterterm
take the ray from the same `comoving_ray` with the same `s`. Momenta outside the active subspace
have no center and keep their own dependence on `t`.

Only a strictly interior physical center proves an overlap. The origin, forced centers and
solver results all pass the same test. Its margin follows the summed magnitude of the routed
momenta and energies. Large fixed momenta can cancel, which leaves an `f64` error far above
the rounding of `E_cm`. A center exactly on a surface is therefore rejected however its fixed
complement rounds.

The solver checks the returned center even if optimization did not converge. It accepts
Clarabel's `PrimalInfeasible` status directly. If neither the original solve nor the retry in
rescaled energy units decides the question, every remaining route to separation requires an
exact certificate.
The verifier repairs a proposed dual ray in rational arithmetic. It checks dual-cone
membership, stationarity and a negative `b·z` on the literal physical problem, with
a margin above the strict interior tolerance.

The first candidates are the two solver rays. For a pair, two binary64 Newton steps can
refine a failed iterate toward the minimax point. A disjoint pair also rules out a common
center for a larger group. The algorithm tests pair restrictions of the original rays,
then Newton proposals for individual pairs. A pair certificate is repaired on that pair
alone and checked on the full problem after extending it by zeros.

If the iterates are unusable, two-energy surfaces depending on a single loop three-momentum
can still supply a candidate. The algorithm finds opposing support points of the two
spheroids along the line joining their centers. Their outward gradients give multipliers
for the same certificate check. This direction can miss a separation along another axis.

A thin common interior can leave both iterates just outside it. When there is one free loop
three-momentum, the solver searches from each iterate toward each distinct energy minimum.
It halves the step along that segment to maximize the smallest margin over the surfaces.
The solver tests the deepest candidates first. A candidate must pass the same strict
interior test on every surface as the original iterates. The segments can miss an overlap.
Without a verified decision the solver returns `UncertifiedOverlap`.

One overlap search decides the center of each ordered member list at most once, so the pair
table answers the failed all-member search of two surfaces and the size-two round. Identical
problem data under different labels reuses Clarabel's raw answer; each request still runs its
own center test and certificates. Because the supporting-plane certificate needs no iterate,
the pair table asks it before solving a pair whenever the literal conic data and `e_cm` lie
inside the normal binary64 square domain (preventing squared-norm underflow or overflow in the
physical center check); pairs outside that domain fall through to the full solve.

When an evaluation starts at `Double` without active event selectors, canonical cut roots and
threshold existence may be prepared on a guarded 256-bit pass with certified root-error bounds,
existence margins, and 320-bit directed MPFR `f64` rounding enclosures. Any uncertain point falls
back to full canonical precision, and any escalation above `Double` replaces guarded overlap
authority with full canonical geometry before higher-precision dispatch.

`threshold_multiplier` owns scalar kinematic binding and eager evaluators. Shared and local
function-map scopes are resolved before the existing Symbolica function-map construction;
only reachable scalar functions enter evaluation. Multipliers are evaluated separately for
the effective/star context of each local/integrated component, after residue differentiation,
and lifted as opaque constants. Identity weights have no evaluator. Exact-zero weights do
not remove geometry from overlap discovery. Left/right Cartesian products and their
component contexts are generated internally; same-amplitude intersections rely on dual
cancellation with compatible solve spaces. User weights must preserve the required residue
and principal-value identities; schema and geometry validation alone do not prove IR safety.

The user-facing contract and worked GL297/GL638 examples live in
#link("../products/gammaloop/content/threshold-subtraction.typ")[threshold subtraction metadata].

=== 3. Evaluation and Integration Flow
<3-evaluation-and-integration-flow>
+ Commands (`inspect`, `evaluate`, `integrate`) resolve process +
  integrand references.
+ Integrand is warmed up (`ProcessIntegrand::warm_up`) to initialize
  rotations and caches.
+ Sampling path parameterizes points and evaluates graph terms.
+ Stability checks follow the ordered `runtime.stability.levels` stack and
  rotate kinematics. Each level may select `three_dimensional_representation`; omission selects the first
  generated representation. Unavailable modes fail validation before generation
  or runtime warm-up. Precision may repeat, for example Double/LTD, Double/CFF,
  then Quad/CFF. Forced Arb uses the configured Arb level's representation, or
  inherits the first level's selection when synthesizing an Arb level.
+ Process graph evaluation returns a rich `GraphEvaluationResult<T>`
  rather than only a complex weight. This carries:
  - the graph contribution
  - grouped generated events
  - event-processing timing
  - generated / accepted event counts
+ A shared process-layer prepared-event helper is used by both
  cross-section and amplitude graph evaluation:
  - it decides whether an event must be built for the current rotation
  - runs selectors immediately on that candidate event
  - retains only accepted identity-rotation events when buffering is
    needed
  - reports generated / accepted event counts and event-processing timing
  - selector failures zero the local contribution, so rejected events do
    not survive into the final retained result
+ Stability selection checks the signed graph weight, retained absolute
  contributions, and Gaussian reference moments independently when present.
  All required checks must pass; the retained branch also carries the final
  grouped event payload.
+ The final `EvaluationResult` contains:
  - the stable `integrand_result`, including each map's Jacobian and channel
    partition factor, combined with the physical value at native precision
  - a unit unapplied `parameterization_jacobian` for x-space evaluation
    (`None` for direct momentum-space evaluation); the actual map Jacobian
    remains on the bridge's map evaluation for diagnostics (the selected
    momentum sample carries the combined map/partition factor)
  - the separate `integrator_weight`, i.e. the Monte Carlo/grid weight
    only
  - grouped accepted events with native factors but no outer-grid weight
  - event-processing timing in `evaluation_metadata`
  - generated / accepted event counts in `evaluation_metadata`
  - ordered per-level stability results, each with precision, resolved `three_dimensional_representation`,
    relative accuracy and total time spent in that stability level
  - evaluation metadata
  Native reconstruction and stability selection return the same retained
  precision-tagged result to both API routes. The ordinary route checks final
  f64 representability of contributions and event weights; the precise Rust
  route keeps the native result without a preliminary f64 reporting pass.
+ Evaluation produces one final stable `EvaluationResult` per input without committing
  observable statistics. Configured observables retain its complete event-group list.
  `new_observable_accumulator()` reuses the compiled definitions in an independent reducer.
  `accumulate_sample(groups, coefficient)` applies the explicit outer weight once and
  sums correlated fills before squaring. Zero coefficients still count one attempted sample.
  It works at the precision of the groups it receives. `EvaluationResult` and
  `SampleEvaluationResult` report events in f64, where weights that cancel beyond f64 precision
  leave only rounding errors. When the evaluating integrand has observables and accepts a sample
  in quadruple or arbitrary precision, both results therefore keep its native events in process
  memory, without additional weights and outside every serialized form.
  `prepare_observable_sample(runtime, coefficient)` and `accumulate_observables` on either result
  sum the native events, or the f64 events of a double-precision sample. They promote the binary64
  coefficient exactly and reject results whose reported events no longer match the native ones.
  The native integrator, the sample-evaluation commands and the Python accumulator use them;
  `clear_events()` drops both payloads. Consumers that pass the reported `event_groups` to
  `accumulate_sample` remain limited to f64 cancellations, as are exported event lists.
  The native integrator explicitly performs this accumulation after evaluation; numerical
  caches and stability diagnostics remain attached to the evaluator.
  Native batch evaluation currently retains event contributions until the complete batch
  has been evaluated, then accumulates them. Peak event storage therefore depends on batch
  size, and includes the native events of samples accepted above f64 precision; separating
  evaluation from accumulation does not itself require this buffering.
+ Raw snapshots merge independent draws within a population. Summing independent
  population estimates is a distinct operation: it sums means and variances while keeping
  sample counts separate. The derived estimates cannot be used as raw checkpoints.
  Rust and Python continuous/discrete fill helpers share sample-level grouping, including
  underflow, overflow and empty samples.
  `feynkit-observables` `compensated.rs` owns the compensated sums of one draw and its bins;
  gammalooprs `observables/native.rs` owns the retained native events;
  `observables/sample.rs` owns sample-level fill reduction and its errors;
  `observables/estimates.rs` owns the independent-population estimate combination.
+ `havana_integrate` runs iterative Monte Carlo updates, merges
  worker-local observable accumulators, and writes integration
  artifacts.
+ Interactive integration status uses a renderer-neutral snapshot and a
  separately owned terminal event loop, as documented in the maintained
  #link("ratatui-integration-dashboard.typ")[integration dashboard architecture].

Representation selection travels in the evaluation context without mutating the
runtime settings. Attempts reuse the prepared sample, graph/channel selection,
Jacobian and overlap geometry. Each representation has its own evaluator program
and value caches. Only the accepted attempt supplies retained events and
observable contributions.

CFF/from4D retains the existing explicit-sum construction: its `SingleParametric`
program already contains the complete physical sum. CFF orientation-local modes
retain their existing orientation catalogue and execution methods. LTD supplies its
complete residue sum to the same generic evaluator constructor, with one execution
slot. Requested `SingleParametric` and `SummedFunctionMap` programs are supported for
LTD; either evaluates that complete sum. CFF numerator construction keeps its existing
owner. Derivative programs retain the existing
forced-inlining boundary required by the stock Symbolica vectorizer.

Every evaluator receives the auxiliary numerator sampling scale `M` as an input, defaulting to one. Warm-up rejects a zero runtime scale for every amplitude or cross-section integrand, including evaluators that do not use `M`. No source-expression scan or serialized usage flag is needed. `M` is an auxiliary numerator-sampling coordinate, not an LMB energy; LTD arguments can additionally contain on-shell and external energies.

Binary64 reporting may round exponentially suppressed, fully weighted components
to zero. Numerical factors are combined before this rounding so a compensating
factor cannot hide a meaningful contribution. UV profiling applies its scaling
measure after native evaluation, so stability bounds include that measure as part
of the full weight. For an averaged stability result,
the mean absolute fully weighted probe value can establish underflow below the
smallest normal binary64 value. This bound stays separate for each component and
observable; an imaginary scale cannot excuse a meaningful real discrepancy.
Overflow and invalid operations remain failures.

With `stability.check_on_norm`, amplitudes compare full complex magnitudes even
when integration selects only Re or Im: a fixed-helicity amplitude can acquire
a global phase under spatial rotation. A private sum of channel-point complex
norms separately detects instability hidden by signed channel cancellation.
Common-point physical terms are summed before taking each norm. The public
componentwise absolute result remains the primary probe's value. Cross sections
retain checks of the selected integration components, and Gaussian-reference
values and moments retain independent checks.

A generated massive OS contribution with a fixed boosted subtraction point
retains its exact spatial reference with the graph term. Warm-up validates
stability rotations against every retained reference, including after graph
selection and state loading. A probe that rotates live momenta away from a
fixed reference compares different local integrands and is rejected. The
`axis_angle` setting supplies nontrivial rotations about that reference,
using an exactly parallel axis and a cosine in $[-1,1]$. A cosine of zero
selects a quarter-turn. Axis normalization and momentum rotation use the
active numeric precision; the usual accuracy checks and precision escalation
remain in force. Rest-frame OS contributions impose no spatial constraint.

=== 3.1 Differential event-processing runtime
<31-differential-event-processing-runtime>
The differential pipeline is split into three layers:

- Declarative settings in `RuntimeSettings`:
  - `quantities`
  - `selectors`
  - `observables`
- A compiled runtime-only cache:
  - `EventProcessingRuntime`
  - owned by the process integrand
  - built in `warm_up()`
  - invalidated when runtime settings are mutated
- Per-sample / per-integration results:
  - `GraphEvaluationResult<T>`
  - `EvaluationResult`
  - observable accumulator state / snapshots

The runtime-only cache is intentionally not serialized in binary state
dumps. It is wrapped in a no-op `Encode` / default-empty `Decode`
container. Warm-up rebuilds the compiled definition, but retains the existing runtime and
accumulated statistics when that definition is unchanged. Definition queries and detached
delta evaluation therefore preserve live moments, including for empty requests. Scoped
event-export overrides do not invalidate observable statistics and restore the original flag.

The same pattern is now also used for evaluator execution backends:

- per-integrand frozen backend metadata lives inside `integrand.bin`
- loaded external `.so` evaluators are runtime-only
- symjit evaluators are runtime-only
- the saved portable representation remains centered on eager Symbolica
  evaluators

=== Canonical sampling channels
<canonical-sampling-channels>
The user-facing settings, supported map grammar and worked amplitude/cross-section examples
are documented in #link("../products/gammaloop/content/sampling.typ")[Sampling channels and maps].
The internal owners live together under
`crates/gammalooprs/src/integrands/process/sampling/`:

- `maps.rs` owns the Symbolica map AST, component contract, ordinary/radial kernels and compositions.
- `selection.rs` resolves settings into the single canonical catalogue and compiles its graph-bound
  channel bridge; it also owns affine routing and ordered block plans.
- `context.rs` retains conditional surface and physical-host data, support decisions and proposal policies.
- `evaluator.rs` compiles shared Symbolica eager value/dual programs for Jacobians, profiles and scores.
- `joint.rs` owns the supported shared-energy two-normal component and its domain certificates.
- `partition.rs` evaluates support-aware positive scores and their normalized partition.
- `reference.rs` substitutes normalized reference functions through the real process traversal.

`SamplingChannelCatalogue` supplies one zero-based channel-ID domain for grids, summed
execution, direct inspection and event metadata. Generated LMB basis IDs remain routing
identifiers, and physical cut IDs remain independent. Explicit generated `lmb(...)` selectors
match admissible bases by exact ordered edges. Automatic and named selectors expand through
this same catalogue; display never implements a second enumeration algorithm. Production
`auto:surfaces` currently supplies optimized-LMB coverage without automatic surface discovery.

==== Estimator and statistics

Both amplitudes and cross sections map each selected cube point into the graph-group master's
raw frame. Group members reuse that point. Antiparallel stored bundle edges are reflected through the
existing signed affine map; external shifts stay fixed and numerator factors remain on
their physical edges. The graph-derived weighted-sum regression certifies partition unity,
not independent full-evaluator contribution multiplicity. The bridge evaluates the partition in that same
frame, including foreign inverse densities. For channel c the body receives `J_c * w_c`,
where `w_c = rho_c / sum_b rho_b`; adaptive cube/discrete-grid corrections remain with the
integrator. This static-score partition is not a full adaptive balance heuristic. One channel's
cut host does not select the physical cuts evaluated by the body. Sampling factors stay outside
raised LU residue derivatives and threshold multiplier algebra and are applied once to both
results and events.

`map_density` and `inverse_jacobian` use the actual unadapted map density. OSE scores use
`E_cm^(-3L) product(E_cm/E_e)^alpha` in the raw frame and require a complete ordinary LMB map.
A named channel may override the global strategy. Explicit Symbolica proxies use raw coordinate
components; they never replace a map's actual support. Logarithmic score accumulation avoids
intermediate overflow. The selected forward determinant is checked against its actual inverse
density even when its partition score is OSE or a proxy.

Coverage (`Full` or `Restricted`) is separate from context/preparation requirements. Certified
inverse exclusion returns `None`, which contributes zero to the partition. Numerical uncertainty
is an error. A restricted catalogue requires an explicitly selected full-support sibling; a proxy
cannot create support outside a map. An explicitly selected point must have positive density.
Automatic soft coverage addresses elementary massless edges, not every compound soft/collinear
stratum; explicit `lmb_basis_ids` retain exactly the requested order and disable augmentation.

The absolute monitor sums physical cuts, counterterms, summed orientations and graph-group
members at each mapped point before taking each component's absolute value. Summed channels
add these positive terms before one outer statistics update, preserving their covariance.
Taking the absolute value only after the signed sum over different mapped points would estimate
a different quantity. Graph groups remain separate integration domains; sampled orientations
likewise define a sampled-orientation domain. Native, precise and Python outputs expose the
separate `absolute_integrand_result` before the outer grid weight. Integration workspace version
4 retains the version-3 absolute-moment convention and rejects earlier checkpoint layouts.

==== Geometry, composition and absent surfaces

A regular radial chart holds its complement fixed, chooses an interior center, then solves one
positive root per direction in its active subspace. The active space must have full routing rank;
an energy surface cylindrical in a larger space is not a bounded radial target there. Two-energy
rank-one fibers have analytic minima; general fibers use the existing SOCP solver as a candidate
source and certify the actual native energy residual. Existence preparation is outside radial
iteration, and complement-free preparation can be frozen at warm-up. Certified absent or
pinched fibers select a normalized ordinary conditional fallback. Ambiguous signs, failed roots
and unrepresentable inverse points are numerical errors, never clipped roots or hidden zero weights.

`then` blocks follow a routed dependency order; `product` requires independence. The geometry
key contains the qualified equation, complete parent, active edges and ordered prerequisites.
Cut/side compositions must leave the prepared physical host invariant under later displacements.
The existing embedding solves the host from actual preceding coordinates and includes the full
affine physical-to-raw pullback and determinant. Foreign inverses prepare the geometry of their
own supplied point. Fixed signed velocities are routed before radial scaling to avoid subtracting
large already-scaled host-null components.

A physical-cut block may fit `radial_profile = "lu_h"` to the runtime LU h-function. It samples
`t = R/r` through a normalized log-logistic plus broad proposal, using a safeguarded inverse CDF
in log(t). Its derivative is the proposal's actual derivative, not an assumed inverse physical h.
The broad component induces an ordinary raw-radius law independently of R. The profile attaches
to a standalone cut or the unique physical-cut block in a composition and requires the LU fixed
point to be interior. It is rejected for amplitudes. Physical h, raised derivatives and threshold
localization remain unchanged; the fit is not a derivative-envelope optimizer.

The shared-energy joint kernel supports two equations in one three-dimensional active block,
`f1 = E0(x) + E1(x+a) - C1` and `f2 = E0(x) + E2(x+b) - C2`.
Routing, masses and fixed external shifts must establish this form; equal edge labels are
insufficient. For residuals h,z and shared energy u, the two squared equations determine
`x_parallel = d + e*u`. With `kappa = e.e - 1 > 0`, the remaining physical solutions form a
complete tangential circle. The kernel keeps both signs of its transverse momentum. Its smooth
Jacobian in `(h,z,phi)` is `u*(C1+h-u)*(C2+z-u)/(|a cross b|*sqrt(kappa))`.
Original unsquared energy signs and strict domain inequalities must hold over the entire disk,
not just at its center. The normal-plane radial law gives density proportional to `1/R` on
that certified compact patch. A complement-dependent ordinary fallback is normalized separately;
full-support sibling channels cover points outside an accepted compact patch.

Binding and physical adoption retain the original global equations, including hosted targets
that are not threshold-CT associations. A relation true only at an exact LU root must not replace
one of these equations at a finite residual. Directed checks compare completed-point normals
and the host residual with the normal-radius accuracy budget. Tangencies, clipped-circle domains,
arbitrary joint equation classes, dedicated pinched-collinear charts and CT-star pullbacks remain
unsupported. In particular a future CT-star map must consume the actual common center and
projection scale with a certified dependency order; adding a star label alone would not supply
its inverse or Jacobian. Existing blocks/context/partition owners provide that extension boundary.

==== Warm-up, precision and physical centers

Each graph's runtime-only sampling setup owns its catalogue, compiled programs and precision
bridges. Warm-up runs after numeric masses and improved external kinematics are ready and
publishes a complete valid binding transactionally. Settings mutation invalidates it. Workers
share immutable programs and clone mutable evaluator buffers; maps and score programs are not
compiled per point. Eager dual evaluators differentiate only requested active columns. Prepared
parameters remain fixed; a singular derivative in an inactive column cannot contaminate an
otherwise valid active Jacobian.

The source policy is fixed at warm-up for the complete integrand epoch. It selects Quad when
the catalogue, requested accuracy and represented inputs permit it, otherwise fixed 256-bit or
Arb precision. It does not switch maps based on a point's physical stability. Each source draw
retains its complete mapped points, `J*w` factors, support decisions and selected-host records in
canonical storage. Physical Double/Quad/Arb attempts materialize independently from that anchor;
they never redraw maps, choose another support branch or recompute the partition. Matching only
discrete branch decisions would be insufficient: a point-dependent switch between two separately
normalized continuous maps can change the sampled law. Direct selected momenta prepare their
partition without a forward Jacobian; direct unselected momenta need neither.

Cross-section threshold overlaps have a separate immutable authority. Before choosing common
centers, the physical LU owner prepares every accepted cut's actual rescaled kinematics. The
existing solve groups then choose SOCP/forced centers once in the identity frame. Subsequent
rotations and precision attempts retain those centers, validate full group membership and signed
solve signatures, and preserve each association's native parent/complement and LU/alpha solves.
Stored binary64 center bits are promoted exactly before native rotation. A mismatch is an error,
not a reason to choose a different center. Reference targets and disabled threshold subtraction
skip this physical preparation. See
#link("../products/gammaloop/content/threshold-subtraction.typ")[threshold subtraction metadata]
for subspace grouping, variants and multiplier semantics.

`parameterization_time` includes map preparation, inverses/partitions, materialization and
sampling adoption checks. Physical body time excludes these nested sampling costs. Evaluator
and event times are subsets of physical time; canonical sampling and physical preparation have
separate subset counters. Report summed worker cost separately from elapsed wall time, and do
not add subsets twice when deriving integrand overhead. These counters do not themselves
establish a throughput or variance improvement.

==== Acceptance through the production pipeline

`integrate --reference-gaussian '{"width":300}'` retains graph traversal, real channel maps,
partitions, adaptive grids and native stability checks while substituting a normalized raw-frame
Gaussian. Re reports normalization and Im reports `|K|^2` divided by its known Gaussian
expectation; both targets are one. Each quantity is checked independently for stability.
Summed maps aggregate values and moments before statistical squaring. Graph/orientation and
outer-grid probabilities are applied once. Invalid draws fail acceptance rather than disappearing
from its sample count. A fixed discrete-channel inspection is a partial partition contribution,
not a unit integral by itself.

Reference descriptors resolve an omitted center to the loaded spatial dimension and require one
common nonzero loop count per integrand slot. Physical selectors/observables are incompatible
with this substitution. The descriptor and observable convention are persisted in the integration
workspace; resume checks them before restoring settings. This is one integration engine, not a
second sampler or a unit-integrand replacement of its Jacobians. Tests pair Gaussian normalization
and nonconstant moments with forward/inverse, independent Jacobian, support-boundary, native
retry and actual amplitude/cross-section checks. Finite reference statistics and local H/Z scans
cannot establish a global bound on physical weights.

=== 3.2 Differential event model
<32-differential-event-model>
Events are stored in precision-homogeneous containers:

- `GenericEvent<T>`
- `GenericEventGroup<T>`
- `GenericEventGroupList<T>`

This avoids enum-based mixed-precision layouts that would otherwise
force storage to be sized by the largest precision variant.

Each event carries:

- kinematics
- cut metadata
- one event `weight` with native normalization but no outer sampler weight
- `additional_weights`

Observable-specific entry reweighting remains internal to the observable
runtime; it is not stored on the event.

`additional_weights.weights` is a generic `BTreeMap` keyed by lightweight
identifiers such as:

- `FullMultiplicativeFactor`
- `Original`
- `ThresholdCounterterm { subset_index }`
- `AmplitudeThresholdCounterterm { esurface_id, overlap_group }`
- `AmplitudeThresholdCountertermVariant { variant_id, esurface_id, overlap_group }`

Counterterm weights are stored with the sign with which they contribute
to the final event weight. Cross-section events use
`ThresholdCounterterm`; amplitude events use
`AmplitudeThresholdCounterterm`. The fully normalized event weight is
therefore reconstructed as:

`(Original + sum(the event's counterterm entries)) * FullMultiplicativeFactor`.

This is populated only when
`settings.general.store_additional_weights_in_event = true`.

Sample evaluation leaves the outer sampler weight unapplied. Explicit observable
accumulation receives it as a coefficient; native integration event-list export
applies it to both the event total and its recorded multiplicative factor.

The shared evaluation driver rejects NaN and infinite integration or momentum
coordinates before point-dependent preparation. For integration-space inputs, it
validates discrete selections and dimensions before returning zero for finite
coordinates outside the open unit cube. Such samples bypass mapping, stability
retries, physical evaluation, and event generation, and explicitly report a zero
absolute contribution. Their empty event-group lists retain the outer weight and
count as samples during explicit observable accumulation. Single,
batched, precise, and reference evaluation share this behavior; direct momentum
inputs are not subject to the unit-cube restriction.

Directive-enabled events can also retain an addable `threshold_counterterms`
decomposition. A component ID refers to the graph's static registry, while an
occurrence identifies its amplitude surface/overlap or local-unitarity overlaps
and raised orders. Each component records the multiplier values, effective
multiplier, fully normalized weighted contribution, and bare contribution with
only the user multiplier omitted. When an exact-zero multiplier skips the bare
evaluation, `bare` is absent, `weighted` is zero, and `evaluation_skipped` is true.
The Rust and Python event surfaces expose the same component and provenance
boundaries. JSON omits absent decompositions and bare weights and retains the
occurrence's `kind` tag. Positional binary serialization keeps every optional-field
marker and uses enum discriminants, preserving round trips through both formats.

For physical W/Z final states, generation includes the model-declared covariant vector, Goldstone and ghost cut states. Event construction preserves their momenta and maps their PDGs to the requested physical vector before selectors or observables run. The same event receives its bare, UV and threshold weights, so measurement functions respect the complete gauge sum. The representative map is persisted with each cross-section graph term. Ambiguous requests mixing an explicit unphysical state with its physical-vector sector are rejected; separate diagnostic requests retain their original PDGs. See the #link("sm-conventions-audit.typ#electroweak-virtual-and-cut-state-gauge-contract")[electroweak gauge contract] for the required graph completeness and treatment of intentional subsets.

Serialized event `additional_weights.weights` is a list of `[key, value]` pairs. This preserves structured counterterm identifiers in JSON, including `AmplitudeThresholdCounterterm { esurface_id, overlap_group }`, and supports round trips without converting identifiers to display strings. `inspect --json-output` retains the same event weights and evaluation as ordinary inspection. Consumers of event JSON must read the pair list, including `[]` for no weights.

=== 3.3 Event generation policy
<33-event-generation-policy>
Event generation is controlled by two related runtime decisions:

- `should_generate_events()`
  - true when `general.generate_events = true`
  - or active selectors exist
  - or observables exist
- `should_buffer_generated_events()`
  - true when `general.generate_events = true`
  - or observables exist

This means:

- `general.generate_events = false`
  - selector-only evaluations still build temporary events for selector
    checks
  - evaluations with observables retain accepted identity-rotation events
    in the returned sample for later explicit accumulation
  - selector-only temporary events are not retained
- `general.generate_events = true`
  - events are built, buffered, and returned even when no selector or
    observable is configured

The standard Rust/Python sample-evaluation helpers may temporarily
override the returned-event behavior per call, but internal event
generation still follows this same policy after that override is
applied.

Accepted LU events are retained as grouped event lists:

- one `EventGroup` per graph-group evaluation
- all accepted cuts from graphs sharing the same `group_id` are merged
  into the same retained event group
- each event stores its concrete `graph_id` and `cut_id`
- incoming PDGs are sourced from the initial-state cut edges

This preserves the correlation structure needed by downstream
observables.

=== 3.4 Observable architecture
<34-observable-architecture>
`feynkit-observables` owns the reusable definitions and statistical implementation.
GammaLoop's `observables` module retains diagnostic event provenance and a thin runtime
adapter: it resolves model-dependent jet defaults and process labels, translates kinematics
once per processing boundary, and passes the complete retained group list upstream. Detailed
cut and threshold-counterterm diagnostics do not enter the standalone crate.
The standalone crate root contains declarations and re-exports. Quantity evaluation, selectors,
resolved clustering, bin layouts, per-sample processing, sparse moments, and binary transport
have separate private owners. Rust callers retain the same public root imports.

`ObservableBundleDefinition` is the immutable compiled owner. Its source envelope retains
application-resolved PDGs and categorical-domain context, while its identity hashes the resolved
program with a shared protocol version. Workers share the compiled owner rather than copying
histogram or covariance arrays. `EventProcessingRuntime` initially keeps sparse pending moments.
Its borrowed `EventClassifier` shares the same compiled selections, transforms and binning
without requiring a final event weight. One context caches clustering and global selections
across named-observable queries; canonical sorted entries preserve repeats and complex modifiers.
`CosTheta` quantities measure against the second incoming particle or, with `beam_pdg`, the
first incoming particle with that PDG. Continuous ranges keep half-open boundaries unless
`include_upper_edge` assigns the upper bound to the last bin.
`computation = "moments"` expands each object's scalar into discrete bins `0, ..., n - 1`
with weight modifiers `p_i(x)` from a monomial, Legendre or explicit polynomial basis, so one
full-covariance histogram records the draw covariance of all moments. A nonfinite scalar makes
every modifier of its object nonfinite. Classification and accumulation share one entry
boundary that omits nonfinite coordinates and modifiers; accumulation counts them as
`nan_value_count`. Moment quantities cannot drive selectors and require `entry_selection = all`.
`classify_with_margin` and `selector_boundary_margin` additionally report, at the event
precision, the distance to the nearest sharp boundary that decides the result: active bin edges
in units of the bin width, and selector bounds in units of the selected range or, for a one-sided
bound, of the extent the quantity can reach beyond it. `boundary_distances` keeps every one of
these distances without the minimum, counting a selector that is both global and local once.
A boundary counts only if the natural domain of the quantity has values on both sides, where
the side that includes the boundary value attains it: for `CosTheta`, a lower edge or minimum
at -1 and a closed upper edge or maximum at 1 do not count, whereas `CosTheta <= -1` and an
open upper edge or `CosTheta >= 1` at 1 isolate the exact backward and forward directions. For
the non-negative `PT`, `Mass` and `DeltaR`, a lower edge or minimum at 0 does not count,
whereas a maximum at 0 isolates 0. Discrete binnings, including moment bins, have no margin.
Committed receiving statistics, when present, are shared immutably across worker clones.
Each pending moment family promotes independently to indexed storage at 75% occupancy of its
configured slots, including when an incoming batch already reaches that occupancy. Promotion
never uses marginal occupancy to allocate cross moments. Draining clears adaptive storage and
still produces the identical sparse protocol; no full snapshot or definition is sent per batch.

Every retained draw becomes an `ObservableSample` after group-local mitigation and
complete-draw aggregation. One moment kernel converts this into sparse sufficient statistics
for both serial and worker accumulation. Worker batches use `ObservableBatchDelta`: sorted
numeric identifiers, marginal/cross/dyadic moments, totals, and diagnostics. Compatible receivers
validate all updates before mutation. Draining a worker excludes committed history. Full
snapshots retain the definition for independent reconstruction, but are no longer worker payloads.
Input-only `ObservableBatchDelta::validate` avoids constructing a disposable reducer. Persistent
receivers support `prepare_merge_delta`, whose exclusive borrow protects a checked merge until
`commit` or abandonment. GammaLoop's master detaches its receiver while coordinating numerical
updates and restores it on either success or error; observables are committed only on success,
without a second validation pass. The preparation does not make other components transactional.

The active local integration loop reduces workers in the same deterministic order, then moves
the owner integrands into their slots and releases finished workers before committing the next
observable iteration. This avoids keeping unnecessary shared-history references alive across
copy-on-write finalization. The runtime's `accumulator_view` borrows a committed receiver when
there are no pending draws; otherwise it materializes one independent pending-inclusive receiver
without flushing the worker. Snapshot callers with no pending draws no longer clone the
committed receiver.

Numerical-stability diagnostics use direct checked raw-bundle merges and pending-inclusive
counts and median queries. Their persisted `histograms` field and binary representation remain
unchanged. Status rendering does not construct histogram snapshots merely to inspect these summaries.

`ObservableBundleDefinition::combine_same_draw` assembles prepared, fully weighted contributions
before the shared moment kernel. It validates contributions without squaring partial weights;
inputs must belong to one draw and contain complete mitigation groups. It compensates the sum of
the parts' binary64 bin weights, which cannot recover residuals lost when each part was rounded;
cancelling fills therefore belong in one prepared part. An overflowing compensated sum is rejected.
Only the final assembled sample advances the attempt count.
Binary sample and delta transport share one versioned codec across Rust and both Python hosts;
decoding rejects wrong payload kinds, unsupported versions, truncation, and trailing bytes.
Definition compatibility and moment structure remain checked at the receiving statistical boundary.

Prepared bin inputs have a typed `ObservableSample::new` constructor and allocation-free
`validate`; validation no longer requires a binary round trip or single-input combination.
Writer-based encoding reuses caller-owned buffers. Complete borrowed snapshot views include
pending state, while selected views are explicitly display-only. The statistics-only checkpoint
references a shared definition and restores without recompiling its worker program. Full borrowed
JSON matches owned snapshot output; flattened settings are not a binary recovery format.
Worker commits and combined committed/pending views are fallible; rejected merges retain both
populations. Conditional sparse covariance may require rebuilding from original or finer-grained
contributions after inverse-mean cancellation. Local feasibility validation does not certify the
entire covariance matrix's positive semidefiniteness or finite-sample rank.
Live and snapshot raw merges borrow their sources. Explicit drains transfer live statistics
or a worker's pending draws. Owned and borrowed publications share the same pending-inclusive
bin projection, including flow placement and the canonical ID of each displayed discrete bin.
Discrete display sorting may allocate indices. The borrowed projection streams bin values
directly and the recovery checkpoint retains every required statistic.

`IndependentEstimateLayout` fixes requested statistical coverage before campaign ingestion.
`IndependentEstimateAccumulator` adds normalized child means and estimate covariances, scaling
them by c and c² respectively, without pooling unequal sample counts. It preserves named
observable identities, canonical discrete-bin ordering, estimator provenance, cross/range/flow
variance coverage and reversible unknown-statistic counts. Compensated numerical state and
roundoff bounds survive its versioned checkpoint. Prepared addition/removal/replacement is
bundle-atomic, and no per-child histogram collection is retained. Exact old-contribution ownership,
population independence, retry deduplication, revision fencing and database transactions belong to
the application. Rebinning produces a fresh normalized analysis histogram; it is not raw data.

Raw receiver-to-receiver and snapshot-to-receiver merges separately pool draws. Checked delta
scaling preserves counts, and expanding rescales reject joint moments that the scaled bins cannot
support before mutating; checked removal subtracts moments and additive diagnostics, including
pending and empty draws. It does not subtract extrema. Material numerical inconsistency and count
underflow fail before mutation; raw cancellation can require rebuilding. These operations are not
substitutes for normalized campaign accumulation. Rust drops the old presentation-only independent
sum; Python keeps its previous API/dictionary coverage through a binding adapter. Python parity
for the new mutable aggregate is deferred.

An explicit legacy JSON importer targets the pre-correlation GammaLoop bundle schema and
returns an independent normalized analysis aggregate. It preserves means and geometry while
marking all uncertainties unavailable; callers supply estimator provenance for every named
histogram. It never invents centered moments, resumes raw accumulation, or runs implicitly
during current snapshot decoding. Current-format fields in a legacy import are rejected.

`RebinningDescriptor` represents current coverage with per-start contiguous end limits and
canonical extra aggregate ranges. It is computed from retained moments, not the original policy
name or observed values. Rebinning and capability queries share its structural checks. This does
not assert sufficient sample counts, numerical conditioning, or absence of mitigation bias.
GammaLoop Python histogram snapshots retain the full standalone snapshot, including covariance,
so they can expose the descriptor and subsequent statistical transformations without information loss.

GammaLoop's distributed `EventOutput::Histogram` carries a delta instead of a cloned accumulator.
GammaLoop forwards user-configured covariance policies without choosing or overriding them.
The master initializes its receiving bundle from a definition. The ordinary evaluation API can
optionally return a detached observable delta, omitting raw event buffers unless explicitly
requested, without committing integrand-owned moments. Scheduling, deduplication and statistical
population boundaries remain outside the standalone crate.

`EvaluateSamples::run_observables` and Python `evaluate_observables` return the delta directly.
Both use the same validation and per-draw evaluator as ordinary sample evaluation, but consume
and release each result immediately, without building a numerical-result batch or its diagnostic
histograms. Combined numerical/delta evaluation also consumes events before retaining each
numerical result. Workers do not instantiate dense observable bundles; transient per-draw physics
results and events remain necessary for quantity evaluation and numerical stability.

Standalone events use canonical FeynKit momenta and are scalar-generic. Quantity evaluation
does not require a histogram, model, or integrand. Clustering is shared between quantities
within a processing call, never cached by positional handles on an event across runtimes.
The shared skip-default serialization switch lives in `symbolica-utils`, so GammaLoop and
standalone configuration continue to respect the same show-defaults policy.

Observable definitions are shared between selector and histogram
use-cases:

- one quantity definition extracts zero or more `ObservableEntry<T>`
  values from an event
- selectors consume those entries on a single event
- histogram observables consume grouped events and fill per-group
  contributions

Histogram accumulation is based on:

- a histogram-level `sample_count`
- sparse per-bin sufficient statistics:
  - `entry_count`
  - `sum_weights`
  - `sum_weights_squared`
  - `mitigated_fill_count`
  - centered means and second/co-moments, including lazy implicit-zero counts
- `HistogramAccumulatorState` / `ObservableAccumulatorBundle` for
  mergeable runtime state
- `ObservableSnapshotBundle` for JSON / HwU output and API responses

Each Monte Carlo sample contributes exactly one statistical sample to a
histogram. Contributions from all retained event groups are summed first
per bin at the widest precision of their events, with Neumaier compensation, and rounded to binary64
once, so cancelling bare and counterterm fills keep their net. Each fill raises weight, modifier
and coefficient to the widest precision among them and multiplies its
smallest and largest factors first, so weight, modifier and coefficient cannot underflow or
overflow before their product does. The per-draw integral and dyadic totals add the rounded bins
with the same compensation. Untouched bins are handled implicitly through the
histogram-level `sample_count` rather than explicit zero fills.
Centered moments are authoritative for uncertainty queries, parallel merging and checked
removal; raw sums are retained for reporting and validated for consistency. Integral
statistics retain their own first moments to preserve their original signed summation order.
For raw squared-sum validation, the rounding budget is at least one subnormal binary64
spacing per draw. This accounts for independently rounded squares and centered corrections
when the relative tolerance underflows. The same budget bounds products and spreads lost to
underflow, including before an expanding rescale. Histogram checks also accept discrepancies
below 1e-100 times the root sum of squares of the histogram's per-draw totals, which cannot
matter next to them. The checks preserve all recorded moments.
This budget assumes gradual underflow. Under flush-to-zero or denormals-are-zero, dropped
subnormal products are reported unless they lie below that floor, so only histograms without
normal-scale content still detect them. Applications should check
`FloatEnvironment::has_gradual_underflow` on accumulating threads. A failed consistency check
returns `ObservableError::InconsistentMoments`. It names the histogram, entry, check and
compared numbers, and the subnormal mode of the validating thread (`FloatEnvironment`).
Checked removal instead reports residuals that fail validation as
`ObservableError::RebuildRequired`. Structurally invalid moments remain
`ObservableError::InvalidMoments`.

For fresh runs, a positive finite `misbinning_max_normalized_distance` selects connected
clusters. This changes the interpretation of distance-only cards from the pairing era.
Omission and zero select ordinary filling. Cluster mitigation sorts the finite fills of each group by
transformed coordinate and links consecutive fills separated by less than the configured
fraction of a bin width. Each connected cluster shares its weight equally among its original
entries, including flow entries. Each non-singleton component counts as one mitigated cluster.
Full, banded and dyadic moments are accumulated after complete sample reduction. Covariance uses
sample means and includes zero/empty attempts. Full mode includes flow correlations;
every mode records inclusive moments with and without flows. New and committed moments
follow the same worker-transfer, checkpoint, rescaling, and merge lifecycle as bin moments.

Raw histogram snapshots remain mergeable and re-constructible into live accumulator state.
Rebinning instead returns a derived analysis snapshot: it preserves available cross moments
and hierarchy blocks, rejects missing information, and cannot be resumed with a different
fill pipeline. Statistical status distinguishes uncertainty availability from estimator
provenance, rather than asserting physical accuracy. The Rust-facing histogram
API exposes `merge(...)`, `merge_in_place(...)`, and `rebin(...)`.
Restoring an unlabeled continuous histogram keeps the same empty label
metadata as a fresh worker. Explicit labels and discrete-bin metadata
remain intact, and the merge compatibility checks still reject mismatches.

Current built-in quantities include:

- `particle` with `computation = scalar | count | pair | moments`
- `jet` with `computation = scalar | count | pair | moments`
- `integral`
- `graph_id`
- `graph_group_id`
- `orientation_id`
- `sampling_channel_id`

Current pair quantities include `DeltaR`. Current scalar projections
include `E`, `CosTheta`, `PT`, `y`, `eta`, `Px`, `Py`, `Pz`, and `Mass`.

Object and pair quantities are ordered before `entry_selection` is
applied. The ordering contract is configurable per quantity through:

- `ordering = PT | Energy | AbsRapidity | Quantity`
- `order = Ascending | Descending`

Family defaults are:

- particle scalar quantities: `ordering = Quantity`
- jet scalar quantities: `ordering = PT`
- pair quantities: `ordering = Quantity`

`leading_only` and `nth_only` therefore operate on this explicit ordered
list, not on incidental source/event enumeration order.

Jet clustering is implemented natively in Rust with IRC-safe algorithms:

- `kt`
- `cambridge_aachen`
- `anti_kt`

and is validated against `fjcore` in tests.

== Persistence and Runtime Artifacts
<persistence-and-runtime-artifacts>
Primary persisted state lives under `gammaloop_state/` (default):

- `state_manifest.toml` (state version and UFO/subgraph printer registrations)
- `model.json`, `model_parameters.json`
- `symbolica_state.bin`
- `processes/` (amplitudes/cross\_sections + integrands)
- `run.toml`
- `default_runtime_settings.toml`
- `global_settings.toml`
- `logs/`

For local experimentation, prefer an isolated path such as
`.local/scratch/<run>/gammaloop_state` to keep repository root output
minimal.

The persistence model is file-system based and intentionally
human-editable for settings/run cards, mixed with binary artifacts for
performance-heavy data.

Runtime graph fragments and retained numerator definitions encode the symbolic
expression, its logical indexed interface, and its retained regional and raw-leaf
interface facts. This preserves
axis order and the rank of a zero tensor, native composite slot dimensions and
the producer scopes of private contractions. The same format covers the global
numerator and projector. Runtime numerators require fully resolved ports.
On load, the tensor decoder remaps symbols, checks the stored metadata for
consistency, and restores the saved regional interfaces and raw leaf ports
without inferring them from the expression. Reduction certificates and observed
graphs remain transient. Generated amplitudes and cross sections retain their
fixed OS frames, subtraction velocities and axis-angle rotations.

Canonical FeynKit models and source recipes accept raw expressions. Diagram
DOT/JSON exports pair each retained numerator expression with its logical-port
declaration, including an empty `[]` for a scalar. Standalone evaluator archives
store lowered scalar programs in their own formats, amplitude version 17 and
cross-section version 20.

=== Persistence Compatibility Contract
<persistence-compatibility-contract>
- State format is versioned with `state_manifest.toml` (`version = 34` currently).
- Version 34 drops the evaluators of the multichannel weights from the overlap
  groups of amplitude threshold counterterms, which evaluate these weights
  numerically, on top of version 33. States through version 33 are incompatible
  predecessors and are rejected before model parsing, Symbolica import or process
  decoding; regenerate states from their run cards or source recipes. Version 34
  keeps version 32's `integrand/format.toml` LU threshold helper layout tag.
- Version 33 moves to Idenso tensor archive v5, which retires the
  `idenso::cooked_dimension_v1_*` encodings of representation dimensions and
  persists native composite (`Dimension::Expr`) and slice (`Dimension::Slice`)
  slot dimensions, on top of version 32. Encoded dimensions in an older state
  would load as opaque symbols and leak into slots and counterterms. States
  through version 32 are therefore incompatible predecessors and are rejected
  before model parsing, Symbolica import or process decoding; regenerate states
  from their run cards or source recipes. Version 33 keeps version 32's
  `integrand/format.toml` LU threshold helper layout tag.
- Version 32 stored in each graph parameter builder which model parameters its
  evaluators accept as complex inputs, on top of version 31. A declared-real
  parameter that was complex at generation therefore stays complex-capable
  after it is set to a real value, saved and reloaded, while one that was real
  at generation still cannot become complex without regeneration. Each
  evaluator stack also stores which residue maps (`reachable_residue_maps`) can
  be nonzero, so SingleParametric evaluation skips the others. States
  through version 31 were incompatible predecessors and were rejected before
  model parsing, Symbolica import or process decoding; regenerate states from
  their run cards or source recipes. Version 32 keeps version 31's
  `integrand/format.toml` LU threshold helper layout tag.
- Version 31 stores process layout 6, whose generation topology rules add the
  `leg_insertions` veto (QGRAF's `onshell`), on top of version 30. States
  through version 30 are incompatible predecessors and are rejected before
  model parsing, Symbolica import or process decoding; regenerate states from
  their run cards or source recipes. Version 31 keeps version 30's LU threshold
  helper layout tag: cross-section integrands whose LU threshold helpers use
  the `divided_difference_raised_dampers` layout also save
  `integrand/format.toml` recording that layout; original-layout integrands
  (including resaved original-layout raised-pole helpers) omit it. Loading an
  integrand without `integrand/format.toml` selects the original layout, so
  original-layout integrands load unchanged while raised-damper integrands
  without `integrand/format.toml` are rejected. The superseded
  `appended_raised_dampers` tag, whose dampers were not divided differences
  of one simple-pole damper and so left uncancelled spurious poles between
  coalescing thresholds, no longer parses: regenerate those states.
- Version 30 removed the UV forest orchestrator selector and adopted the
  per-component renormalization prescription layout in the generation settings,
  on top of version 29's tensor archive v4. States through version 29 are
  incompatible predecessors and are rejected before model parsing, Symbolica
  import or process decoding; regenerate states from their run cards or source
  recipes. Version 30 introduced `integrand/format.toml` for cross-section
  integrands whose LU threshold helpers use the `appended_raised_dampers`
  layout; version-30 states without it used the original layout.
- Version 29 moved to Idenso tensor archive v4 (dropping persisted
  `ExplicitIndexOccurrences` index history in favor of live public/private
  bindings and regional/raw leaf facts) on top of version 28's
  `os_soft_carrier_edges` in `LmbMultiChannelingSetup`, fixed on-shell graph
  layout, staged generation requests, checked graph numerator data, and
  amplitude left/right symmetrization (process layout 5). Field-class search
  belongs to execution-only `Run` settings. States through version 28 are
  incompatible predecessors and are rejected before model parsing, Symbolica
  import or process decoding; regenerate states from their run cards or source
  recipes.
- Version 28 added `os_soft_carrier_edges` to `LmbMultiChannelingSetup` on top
  of version 27's tensor archive v3.
- Version 26 kept the version-25 tensor proofs and moved to Idenso tensor
  archive v3 with native composite tensor dimensions and producer-scoped private
  indices.
- Version 25 stored authoritative regional interfaces and raw leaf ports in
  Idenso tensor archive v2, with encoded composite dimensions and unscoped
  private indices.
- Graph JSON and annotated DOT require the aggregate numerator and its provenance,
  and annotated DOT every local numerator; artifacts without them and unknown
  provenance modes fail. Older readers do not support derived artifacts, whose
  provenance they would silently ignore.
- Version 24 stores the full physical cut inventory, ordered CFF/LTD
  representation payloads and generated fixed OS frames together. Graphs carry
  a structural fingerprint and rebind to the state’s `model.json` on load. Cross sections select cuts from the full inventory on each
  generation. The two previous version-23 layouts were incompatible. Main
  stored shared-model references and the full and selected cut inventories. The on-shell branch stored
  the generated fixed OS frames. Regenerate states from either predecessor
  using their source recipes. The loader checks the manifest before parsing
  the model, importing symbols or decoding the process.
- Version 22 on FeynKit stored indexed tensors with the ordered CFF/LTD
  expressions, evaluators and denominator catalogues. The earlier
  counterterms version 22 stored fixed OS frames with explicit indexed
  interfaces. Both layouts require regeneration.
- Parameter builders persist authoritative entries, values and pair layout;
  their derived function map is rebuilt on decode and is excluded from the
  wire payload and resume fingerprints. Parameter identities use canonical
  namespaced/attributed skeletons with exact native floating-point leaves.
  Finite-field leaves retain their value and modulus; rational-polynomial
  leaves retain exact integer terms and fully qualified variable identities.
  Fingerprint inputs exclude process-local field and variable-list indices;
  range and slot order remain unchanged across process-local remapping.
  Standalone archives already flatten
  parameter entries independently and retain their own unchanged versions.
- The older version history below describes FeynKit's development lineage;
  its format20 is distinct from main's independently evolved format20.
- Version 21 stores explicit indexed slots rather than partial-index wire tags.
  The parallel OS version 21 used partial-interface tags with its fixed-frame
  metadata. Regenerate either version from the source recipe. The logical layout and ranked-zero axes remain retained.
- Version 20 also retains the tensor interfaces of global numerator prefactors
  and projectors. Their positional runtime payload cannot be read as the former
  Atom fields; earlier full states must be regenerated.
- Version 19 retains tensor interfaces in runtime graph fragments and shared
  numerator definitions, with checked decoding and no serialized reduction caches.
- Version 18 combined canonical FeynKit model and graph ownership with
  compact runtime/evaluator records. Earlier persisted layouts must be
  regenerated rather than relabeled; source reconciliation does not migrate
  positional bincode payloads.
- The combined layout also retains medium parameters, thermal H-surfaces and
  Fermi sectors with one-entry coefficient catalogues evaluated at local index zero.
- The integrated layout also stores ordered CFF/LTD symbolic payloads, per-representation evaluators and denominator catalogues. Physical-cut reversal masks are removed; projected E-surface bounds retain each surface's signed boundary and fixed-spectator routing.
- Version 12 names the square-root primitive `OnShellEnergy` and the CFF surface
  sum `Esurface`. Older states used `Esurface` for the square root and must be
  regenerated: importing those atoms with the new callbacks would change their
  meaning. Standalone amplitude and cross-section archives enforce their own versioned
  payload boundary.
- Version 11 persists function-inlining policies and caller-scope alias metadata.
  Local UV forest contributions are combined into one persisted integrand before
  evaluator construction. Older states must be regenerated because this changes
  positional bincode data.
- Version 10 records UFO symbol names and Linnet subgraph labels with custom print callbacks,
  including couplings removed from the saved model by restrictions. State loading restores
  those registrations before parsing the model or importing Symbolica's archive. Linnet's
  existing subset printer is restored from its label without reconstructing graph topology.
  Model loading registers parameter names and their presentation callbacks, then
  predeclares coupling names before parsing expressions. Coupling predeclaration
  establishes symbol identity and order; it does not install parameter presentation
  callbacks on couplings. Symbolica cannot serialize the Rust
  callbacks themselves; version 9 and older states must be regenerated, not relabeled.
- Version 9 combined Symbolica 3 evaluator/rational payloads with native sampling and threshold metadata. Version 7 stored exact CFF coefficients as native rationals. Version 6 removed obsolete deferred-integrand fields; version 5 added component-local generated-CFF ownership and prefactor metadata; version 4 added the typed global-prefactor sign.
- Standalone amplitude and cross-section payload versions are 17 and 20,
  respectively. Older archives are rejected before importing symbolic state.
  JSON and binary archives retain the ordered mode list and
  representation-indexed programs; loaders validate both together. Binary loaders
  import the saved Symbolica state before decoding atoms. The generated standalone
  tools select `--three-dimensional-representation`, defaulting to the first generated mode. Compiled original
  and counterterm artifact names include the representation to prevent collisions.
  Physical input strides follow each stack's derivative shape; amplitude sample
  values are serialized as constant jets. Cross-section callers provide their inputs.
- State loading and direct overwrite both require exactly the current manifest version; older states must be regenerated, and states from newer binaries require a newer GammaLoop binary.
- A missing manifest denotes an unmanifested folder rather than a legacy state and is never loaded as saved state.
- Process settings history is saved and restored through `settings_history.toml`
  for both amplitudes and cross sections, retaining the generation settings
  required by UV exports after reloading a state.

=== Integration workspaces
<integration-workspaces>
Integration resume state is persisted in a dedicated integration
workspace. In a normal writable session its default is
`<state.folder>/integration_workspace` (therefore normally inside
`gammaloop_state/`); a read-only session defaults to
`./integration_workspace[_<state-name>]`, and `--workspace-path`
overrides the default. `manifest.json` records the selected
process/integrand slots, targets, effective model parameters, integrand
fingerprints, training and settings slots, and sampling-correlation
mode. Authoritative completed-iteration state lives in
`state/integration_state.bin`; per-slot settings live under
`integrands/<process>@<integrand>/settings.toml`, and observable resume
snapshots live under `state/observables/<process>@<integrand>/`.
User-facing `integration_result.json` and observable files are derived
snapshots, not the resume authority.
Workspace manifest version 8 includes centered covariance/estimator metadata in binary
diagnostic histogram checkpoints and iteration-addressed observable checkpoints. It rejects
both incompatible version-4 layouts (main's selected-group fingerprints and this branch's
earlier raw covariance histograms), versions 5 and 6 with their earlier AFB selector/observable
semantics, and version 7, whose checkpoints predate closed upper edges, the CosTheta beam
selection and the removal of AFB. The AFB rejection also matters for runs using AFB only as a
selector, without configured observables. Binary enum encoding does not require
self-describing Serde input. Standalone observable transport separately uses protocol
version 5, and independent aggregates use layout version 3. Workspaces through version 6
additionally require a restart because their recorded histograms may represent legacy pairing. The manifest retains the
resolved Gaussian-reference request and version-3 convention for physical absolute
contributions at distinct channel points. Earlier workspaces require a fresh run with
`--restart`; resume verifies the version and reference request before restoring settings
or completed-iteration state. This is separate from the saved-generation-state format.

Observable publication writes per-slot `checkpoint_NNNN.json` resume statistics before
atomically publishing `integration_state.bin`, whose iteration selects the committed files.
A failure between slot writes leaves the previous committed iteration intact. Only after
that commit does publication refresh `latest.json`, prune obsolete internal checkpoints when
archives are disabled, and refresh derived outputs. JSON is streamed
from the borrowed receiver once per slot and copied atomically to the requested archive and
user-facing JSON paths. HwU is rendered once per slot and copied for its archive. Archive files
are independent files, not links to mutable latest output. Failed writes leave existing targets
in place and remove their incomplete temporary file. Numerical-stability output likewise reuses
its encoded latest files for archives. Resume reads the committed iteration's full-definition
JSON checkpoints, never the mutable convenience latest files; statistics-only checkpoint
formats are not adopted here.

Workspace version 8 retains main's version-4 fingerprinting of the exact selected integrand collection after warm-up and
before observable checkpoints are restored. Preparation restores saved non-model settings on
private clones while preserving current model overrides, selects graph groups, and warms only
that selection. Excluded groups do not enter the resume fingerprint. Settings and workspace
writes occur only after preparation, fingerprint and compatibility checks succeed; rejection
leaves the generated source intact. Older full-source-fingerprint workspaces require a restart.

== Configuration Architecture
<configuration-architecture>
Configuration is split into:

- Global settings (`GlobalSettings`): generation, logging directives,
  parallelism.
- Runtime settings (`RuntimeSettings`): kinematics, integrator behavior,
  sampling, stability, subtraction, and differential event-processing
  configuration.

Runtime updates normalize the input aliases `lmb_multichanneling`, `lmb_channels`, and `lmb_channel_weight` to `sampling_multichanneling`, `sampling_channels`, and `sampling_channel_weight` before merging with stored settings. These aliases work with files, TOML strings, and key/value updates; one update cannot specify both spellings of the same field.

Differential runtime configuration currently includes:

- `general.generate_events`
- `general.store_additional_weights_in_event`
- named `quantities`
- named `selectors`
- named `observables`
- `integrator.observables_output`

This split is good: generation-time and evaluation-time concerns are
separated and independently serializable.

The maintained #link("../../../products/gammaloop/latest/guides/diagnostics/")[logging and
diagnostics guide] documents the user-facing startup precedence, filter language, tag
vocabulary, and sink-routing contract implemented by these settings.

== Concurrency Model
<concurrency-model>
Concurrency is explicit and use-case scoped:

- Native generation reuses the Run-owned pool across stages and clones; compile thread
  pools use configurable thread counts. Grouping samples run in parallel but publish
  completed input prefixes and zero counts in order, outside the progress mutex; first
  errors retain input order. FeynKit browser
  kernels process graph coloring serially with the same filtering and assignment pipeline.
- Integrator parallelism is controlled via runtime/global settings.
- Some loops over processes/integrands remain sequential at
  orchestration level while heavy operations inside are parallelized.

For the differential pipeline:

- each worker/integrand clone owns its own mutable observable
  accumulator state
- local worker results are merged back into the master integrand after
  chunk evaluation
- distributed batch mode can return either grouped events or
  serializable observable accumulator bundles
- observable snapshots are written only from the merged master state

== Testing Architecture
<testing-architecture>
Testing is organized into layers:

- Unit tests in modules across `crates/gammalooprs/src/`.
- Integration test crate: `tests/` with reusable harness
  (`tests/src/lib.rs`).
- Additional Rust integration tests in `crates/gammalooprs/tests/`.
- Snapshot-heavy coverage for symbolic outputs and numerics.

Differential coverage is currently split into:

- `tests/tests/test_clustering.rs`
  - compares the native jet clustering implementation against `fjcore`
- `tests/tests/test_differential.rs`
  - validates grouped event propagation
  - selector behavior
  - observable filling and merge semantics
  - JSON / HwU snapshot output
  - API-facing result shaping using handcrafted fixtures
- `tests/tests/test_evaluation_api.rs`
  - real generated-process end-to-end coverage for Rust
    `evaluate_sample(s)`
  - graph/cut grouping and incoming-PDG propagation checks
  - selectors / observables / event-group retention
  - detached observable accumulation with explicit coefficients
  - evaluation leaves accumulated statistics unchanged
  - per-sample evaluation metadata
  - x-space vs momentum-space Jacobian behavior
  - minimal-output mode
- `tests/tests/test_runs.rs`
  - real generated-process end-to-end coverage for `integrate`
  - integration-workspace observable output in JSON / HwU formats
  - repeated `save dot` overwrite behavior
- `tests/tests/test_python_api.rs`
  - subprocess-based end-to-end coverage for the public Python API
  - returned event grouping / ids / incoming PDGs
  - selectors / observables / returned metadata
  - minimal-output mode
  - x-space batch and momentum-space sample coverage
  - requires a separately prepared Python environment where
    `import gammaloop` already works

== Architectural Strengths
<architectural-strengths>
- Clear separation between application shell (`gammaloop-api`) and
  domain core (`gammalooprs`).
- Rich, serializable settings model with schema generation hooks.
- Strong process abstraction (`Process`, `ProcessCollection`,
  `ProcessIntegrand`) that supports amplitude and cross-section
  workflows.
- Robust stability pipeline with multi-precision escalation and rotation
  checks.
- Differential event-processing is now integrated into the core
  evaluation path without compromising the stable-weight selection
  logic.
- Observable accumulation is mergeable across rayon workers and
  distributed batch outputs.
