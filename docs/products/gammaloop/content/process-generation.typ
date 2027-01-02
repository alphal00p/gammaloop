#import "../../shared.typ": callout, boundary, developer-link, source-link

#let process-generation = [
= Process generation and state workflows

GammaLoop describes a calculation with a TOML run card and stores its reusable state in a
directory. Start the command-line interface through the repository wrapper (`./gammaloop`) or
the Cargo-built executable, then generate processes, integrands, and integration jobs within
that state.

== Model import and restrictions

JSON and UFO models use the same restriction semantics. With the default
`--simplify-model=true`, applying a restriction freezes zero-valued parameters as constants.
A mass fixed to exact zero is replaced by symbolic `ZERO` in particles and propagators.
Diagram generation, unresolved-particle selection, and graph grouping then treat it as
massless, just as if the model had declared `ZERO` from the start. Nonzero masses, however
small, remain symbolic.
Chemical potentials whose internal expressions become exact zero, including through other
restriction-fixed parameters, likewise become symbolic `ZERO` and generate no Fermi sectors.

Importing the full model or using `--simplify-model=false` retains adjustable external mass
parameters. Runtime changes to their numerical values preserve the symbolic mass assignment
used for generation, including when the new value is zero.

The full bundled Standard Model includes masses and Higgs/Goldstone Yukawa interactions for
all quark flavors. Its light-quark benchmark inputs are `MU = ymu = 0.0022`,
`MD = ymd = 0.0047`, and `MS = yms = 0.095`, in GeV. As for the heavier flavors, the
propagator masses and Yukawa input masses are independently adjustable; the dimensionless
couplings satisfy `yq = sqrt(2) * ymq / vev`. These are model defaults, not running-mass evolution.
The ordinary restriction cards fix all six light-quark inputs to zero. The exception,
`thermal_s_mass`, retains nonzero `MS` and `yms` so both remain adjustable.

Default jet clustering selects colored particles with zero resolved mass. When using finite
quark masses in the full model, set `clustered_pdgs` explicitly to include those quarks in jets.

== Choose a generation mode

The interactive command tree separates cross sections, amplitudes, and operations on processes
already stored in the active state:

// docs-example: syntax
```text
generate xs INITIAL > FINAL [{{1}}] ...
generate amp INITIAL > FINAL [{0}] ...
generate existing ...
generate help xs
```

`xs` constructs forward-scattering graphs and filters compatible Cutkosky cuts. `amp` constructs
ordinary amplitudes. Their final-state lists therefore have different meanings even when the
printed particle syntax is identical. Use the #link("guides/dot-input/")[GammaLoop DOT input guide] when preparing or reviewing imported graph files. Use `generate help <mode>` inside the stateful CLI to see
the flags supported by your installed version.
Amplitudes can also be generated in an equilibrium medium; see
#link("guides/thermal-and-dense-media/")[thermal and dense media].

Diagram generation uses one worker by default. To use eight workers, run
`set global kv global.n_cores.feyngen=8` before `generate amp` or `generate xs`.
A positive worker count takes precedence over `RAYON_NUM_THREADS`.

== Process specification grammar

Process specifications accept `to` or `>` between space-separated initial and final states.
Braces express alternatives in a cross-section final state, while `{}` denotes an empty state:

// docs-example: syntax
```text
e+ e- > mu+ mu- [{0}]
e+ e- > { Z Z, a a, H H } [{{1}}]
{} > {} [{2}]
```

The empty-initial-state form is generation grammar, not evidence that the default
cross-section flux evaluator supports a zero-incoming-particle calculation. Its implemented
flux branches require exactly one or two incoming particles.

A slash vetoes particles and a vertical bar selects an allow-list. The words `veto` and `only`
are equivalent forms. Outside the bracketed perturbative block, coupling constraints use the
active model's coupling-order name:

// docs-example: syntax
```text
e+ e- > d d~ g / u c QED==2 QCD>=2 QCD<=4 [{1}]
e+ e- > mu+ mu- | g ghG QED==2 QCD>=2 [{1}]
```

Plain orders constrain each amplitude diagram; in a cross section they constrain each cut
amplitude. Squared orders retain their exponent: `QED^2==4` constrains the summed forward-graph
order for a cross section. For an amplitude, an order class survives only when a partner class
satisfies all squared constraints together. Thus QED classes 1 and 3 can pair, as can 2 and 2.
The resolved pair relation survives selection and grouping; squaring a converted amplitude
uses only those pairs. Removing a partner does not authorize a different interference term.
Repeated bounds intersect. Powers other than `^2` are rejected.

Every request requires an explicit loop count, including vacuum requests. Amplitudes use
`[{n}]`; cross sections require `[{{n}}]` for the forward graph. There is no implicit one-loop
request. Empty allow-lists select nothing, and repeated allow-lists intersect after resolving
model aliases.

The bracketed perturbative block is intentionally distinct from ordinary flags. For `amp`,
`{n}` fixes the amplitude graph's loop count; for `xs`, it fixes the sum of loop counts on the
two cut sides. `{{n}}` fixes the forward graph's loop count. On a cross-section process,
bracketed `QCD=n` or the shorthand `QCD` resolves the model's unresolved-particle set and permits
at most the summed requested count of additional cut particles from those sets; it is not an
exact graph coupling power. That named-order spelling is rejected for
amplitudes; use ordinary or squared coupling constraints there:

// docs-example: syntax
```text
e+ e- > Z [ {1} {{2}} QCD=2 QED=1 ]
e+ e- > Z [ {{1}} QCD ]
```

These selectors are generation filters, not universal definitions of LO, NLO, or NNLO. Record
the amplitude-side loops, forward loops, unresolved-cut allowance, and coupling filters
explicitly for the chosen generation mode; use the #link("physics/")[physics-scope guide] to
distinguish that calculation definition from the formal perturbative reach of Local Unitarity.

#callout("Resolve names through the active model", [
  Particle names, antiparticles, coupling-order names, and allowed interactions come from the
  model loaded in the current state. A syntactically valid specification can still be rejected
  when that model does not define a requested name.
])

=== Counterterm rules

A model file of version 2 can contain vertex rules of the roles `ct_finite` and `ct_singular` and a
coupling order of kind `loop_counterterm`, here called `CT`, whose power is the loop order of these
rules. *This
order is 0 unless the process names it.* A run without it has no counterterm, and a warning
shows up to five of the rules that it leaves out and the number of the others; `CT==0` says the
same without a warning:

// docs-example: syntax
```text
e+ e- > mu+ mu- CT==1 [{0}]
e+ e- > mu+ mu- CT==1 [{{1}}]
e+ e- > mu+ mu- CT^2==1 [{{1}}]
```

The first line has the amplitudes with one counterterm of loop order 1. In a cross section, a plain
order bounds each side of the cut, so the second line has such a counterterm on both sides; the
third has one in the forward graph, on either side. The order cannot stand in the bracketed block.
Naming another order there does not include counterterms, and a counterterm makes no particle
unresolved. The order selects among generated graphs only: an imported graph keeps its
counterterms, see the #link("guides/dot-input/")[GammaLoop DOT input guide].

The loop order is not added to the number of loops: request the counterterm diagrams of a
calculation with their own number of loops. For a cross section, give them a process name of their
own with `-p`: if `-a` adds them to an existing process, the request that created the process also
selects their cuts.

A rule with one or two legs adds no loop, so the number of loops does not limit how often it occurs.
A bound on the vertices follows from the number of loops if each such rule has a nonzero power of an
order with a maximum, except rules that are left out by default or that a selection of rules or
particles excludes. If none follows, the request is refused, or has no diagrams because an external
particle is left without a rule. For `CT` every maximum counts, as in `CT==1` or `CT<=2`; `CT>=1`
alone gives none. For another order only a maximum for the whole graph counts, as in `QED<=8` for an
amplitude or `QED^2<=8` for a cross section. The bound on the vertices must not be above 64.

`--allowed-vertex-interactions` with a rule that is left out because the process does not name `CT`
is an error. `display model --show-vertices` shows
roles, loop orders and the kind of the order. The generated names and cards are the same for a model
with and without counterterm rules.

A rule of role `ct_singular` has poles in the regulator $epsilon$. GammaLoop has no value for it and
refuses its graphs, generated or imported, so a process with `CT==1` needs a model file without these
rules, or `--veto-vertex-interactions` with their names. An import with a restriction drops the
couplings with the value 0, and a rule when none remain, unless `--simplify-model=false`. A pole has
no value, so it stays.

A model file can state the scheme of its counterterms, `"regularization": {"scheme": "BMHV", ...}`.
Then GammaLoop refuses to build an integrand for a graph with a counterterm if
`global.generation.uv.subtract_uv` is `true`, the default, also for a graph without a loop. With
`false` it builds the integrand, and nothing checks what its value is added to. `renormalize` and
`evaluate` refuse such a graph in both cases. This holds for every `uv.lorentz_scheme` and every
model, with $gamma_5$ or without: the file gives too little information to establish a match to any
of these settings. For analytically integrated UV subgraphs with $gamma_5$ or a chiral projector,
`bmhv` accepts only one-loop insertions of a non-singlet axial current, and adds a finite axial
renormalization, which the counterterms of the file may already contain.
*If the file states no scheme, nothing checks that its finite counterterms belong to the subtraction
that GammaLoop uses for the loop diagrams.*

`--filter-selfenergies` removes only insertions with a loop, so a counterterm with two legs stays
on an external leg, next to a propagator that diverges on shell if the two particles of the rule
have the same mass. Leave such a rule out with `--veto-vertex-interactions`, which removes it from
internal lines as well, or remove only these graphs with `--veto-graphs`.

== Filters, grouping, and multiplicity

Defaults impose no bridge limit, tadpole/snail/self-energy veto, or symmetrization. Numerator
grouping defaults to `group_identical_graphs_up_to_scalar_rescaling` with five numerical
samples; pass `--numerator-grouping no_grouping` to keep every graph. Graph-theoretic
self-loops are allowed; zero-flow edges are excluded. Cross sections default to one cut blob
on each side and no spectators, `--n-cut-blobs 1 1 --n-cut-spectators 0 0`, as on GammaLoop
main; pass wider ranges explicitly. Request additional restrictions explicitly. Existing
cards in this repository state their filters and grouping explicitly. Numeric bounds are
nonnegative; omitting any other bound means unrestricted, except for the coupling order that
counts the loops of counterterms.
The unsupported `--veto-only-scaleless-*` flags have been removed.

=== Graphs selected only through spectator cuts

Each side of a cross-section cut consists of blobs, connected parts with more than one
half-edge, and spectators, the initial-state legs that the cut crosses. As on GammaLoop main,
the spectator range, not the blob range, decides whether graphs that only a spectator cut
selects are generated:

- `--n-cut-spectators 0 0`, the default, generates none of them;
- a range admitting spectators, such as `--n-cut-spectators 0 1`, generates them as well, as
  main does. For NLO DIS with a `d g e-` initial state it yields eleven graphs instead of
  four. The graphs with physical cuts keep their content, but their generated names can
  differ.

Widening `--n-cut-blobs` alone does not generate them. The generator report counts them as
spectator-only graphs. They are stored as selection-only diagrams, which carry the spectator
cuts that selected them in place of physical cuts. They can be listed, drawn, saved with
`save dot`, re-imported and grouped. They have no physical Cutkosky cut, so no integrand
can be built from them. Integrand generation for a cross section that contains any of
them, beside graphs with physical cuts or alone, stops with an error naming them, as does
`generate existing` on such a stored or imported process. Before integrating, regenerate
with `--n-cut-spectators 0 0` (`-S 0 0`), or exclude them with `--veto-graphs` or by removing
them from the imported graph file. Use `--only-diagrams` to generate them for inspection
only. GammaLoop main also selected no Cutkosky cut for them, but stopped with an internal
error when generating an integrand that contained them. No amplitude can be built from a
selection-only diagram.

The shared native API separates the calculation into `Request.generate`, `DiagramSet.build`,
`BuiltDiagramSet.select`, and `BuiltDiagramSet.group`. `Request.count` returns exact physical
counts without constructing numerators. `Run` owns threads, progress, and cancellation;
`NumeratorOptions`, `Selection`, and `Grouping` own their corresponding stages. The CLI stores
these persistent settings separately and creates runtime controls for each invocation. It
requests names with the `GL` prefix; standalone generation is unnamed until naming is requested.
Canonical-form ordering in `Request::generate` assigns source positions before numerator
construction; Classes, grouping and thread count do not change their names. To protect a
card against a changed model or diagram inventory, pin a selection or named loop-momentum
basis with `GL06@838dac0d` (name plus a DiagramId hexadecimal prefix). Unknown or ambiguous
names, IDs and LMB keys are errors. A pin mismatch reports where its diagram moved.


Generation flags control topology filters, loop ranges, cut blobs and spectators,
symmetrization, and numerator-aware grouping. These choices are physics-significant. In
particular, grouping can combine graph multiplicities and numerator ratios; external-fermion
symmetrization requires the caller to retain the associated ordering signs. For a cross
section, `--symmetrize-initial-states` exchanges its two identical beams. With more than two
incoming particles and a repeated species, for example DIS `d d e-`, the request is refused,
because no Lorentz transformation permutes those particles; this is an intentional difference
from GammaLoop main, which accepted it. Run
`generate help <mode>` before choosing filters to see the available aliases, defaults, values,
and argument counts.

The generated graph's overall factor keeps separate contributions for automorphisms, internal
fermion loops, external-fermion ordering, numerator-independent symmetry grouping, and
numerator-dependent grouping. It does not establish a universal incoming-color average.
Persist the state and inspect that factor together with any explicit projector when auditing
diagram normalization instead of replacing it with an assumed factorial; the
#link("guides/conventions/")[normalization checklist] assigns each factor to its owner.

== A maintainable generation card

The following reduced card uses the repository's scalar model and the same one-loop bubble
command exercised by the maintained scalar-topology example. Save it as `manual-bubble.toml`
and run `./gammaloop --clean-state manual-bubble.toml run generate -c "quit -o"` from the
repository root.

// docs-example: syntax gammaloop-process-generation
```toml
commands = []

[cli_settings.state]
folder = "./gammaloop_state/manual-bubble"
name = "manual_bubble"

[[command_blocks]]
name = "generate"
commands = [
  "import model scalars-default.json",
  "generate amp scalar_1 > scalar_1 [{1}] --allowed-vertex-interactions V_3_SCALAR_122 --filter-selfenergies true --filter-snails true --filter-tadpoles true --numerator-grouping group_identical_graphs_up_to_scalar_rescaling -p bubble -i scalar_bubble",
  "generate",
  "save state -o",
]
```

The acceptance invariant is a persisted state in which `display processes` identifies process
`bubble` and integrand `scalar_bubble`; replaying the card with a clean destination must produce
the same named objects. The exact command and setting semantics are linked from the
#link("reference/cli/commands/gammaloop/generate/amp/#command-gammaloop-generate-amp-23b125bb12cb4529")[amplitude-generation reference],
#link("reference/cli/commands/gammaloop/save/state/#command-gammaloop-save-state-6caa72db99ca51d0")[state-persistence reference], and
#link("reference/cli/settings/cli/state/#setting-cli-state-folder-ea5760beb855f86c")[state-folder setting]. The full maintained source is
the #source-link("examples/cli/scalar_topologies/bubble.toml", label: "scalar bubble run card").

#callout("Interpret the first failing stage", [
  An unknown particle or `V_3_SCALAR_122` error means the scalar model was not imported or no
  longer exposes that interaction. A process with no retained diagram points to the process
  specification or generation filters. A generated process that disappears after restart means
  `save state -o` did not complete or the resumed `-s` path differs from `cli_settings.state.folder`.
])

Saved GammaLoop states from the previous generation API must be regenerated from their run
cards. The manifest and process-definition formats changed together; older files receive a
clear regeneration error instead of being interpreted as the new settings.

== From generation to evaluation

A reproducible run keeps its stages explicit:

- import or select the model before resolving a process specification;
- generate the process and inspect the retained diagrams;
- generate the requested integrand representations;
- set kinematics, sampling, stability, and subtraction settings;
- evaluate samples or run an integration command block;
- exit with persistence enabled when the state should be resumed.

== Choose three-dimensional representations

`global.generation.three_dimensional_representations` selects the representations built for an integrand. Its default is
`["cff"]`; `"ltd"` and `["ltd", "cff"]` are also valid. The list must be nonempty, and duplicate
entries are removed while preserving the first occurrence. The first entry supplies the default
representation for stability levels that omit `three_dimensional_representation`.

LTD requires `global.generation.uv.local_uv_cts_from_expanded_4d_integrands = true` and automatically
selects complete residue sums. Generation orientation filters and runtime selection or sampling of
individual orientations are unavailable for these integrands: LTD's cancellation of H-surfaces
requires summing its residues. LTD is supported only with `medium.mode = "vacuum"`
and `vacuum_subtraction = false`; finite-temperature and finite-density modes require CFF alone,
including when the requested list contains both representations. Both vacuum representations share the generated graph, physical cuts,
threshold geometry, and four-dimensional UV counterterms.

Integrand generation validates these options and the initial runtime settings before generating
diagrams or clearing existing processes. Requests with `--only-diagrams` skip runtime evaluator
validation but retain the process and medium compatibility checks.

// docs-example: syntax
```toml
[global.generation]
three_dimensional_representations = ["ltd", "cff"]

[global.generation.uv]
local_uv_cts_from_expanded_4d_integrands = true
```

Each entry of `runtime.stability.levels` can set `three_dimensional_representation = "cff"` or `three_dimensional_representation = "ltd"`, provided that
representation was generated. Repeated precisions are allowed: a ladder may try double-precision
LTD, then double-precision CFF, then a higher precision. CFF avoids the H-surface cancellations
present in LTD, so switching representation supplies a distinct stability check. The numerical result, cut weights,
and threshold-counterterm weights agree after the complete sums.
For a degenerate higher-order pole, this comparison includes all derivative-order
pieces of the same physical cut or threshold residue. Individual pieces can differ
between representations; contributions for different cuts or observables remain
separate.

`display processes` and `display integrands` report the representations actually stored in each
integrand, in generation order. Changing `global.generation.three_dimensional_representations` does not change that inventory;
imported diagrams without an integrand are marked as not generated. The detailed orientation
view distinguishes native residue-map keys from runtime execution slots. For example, an LTD
triacontagon has 30 native keys and one complete-sum execution slot. Shared graph topology, cuts,
and threshold geometry appear once.

The generation summary and `display integrand -p <process> -i <integrand> --category generation` divide accumulated graph work
into an aggregate row, shared preparation, and ordered representation rows. CFF and LTD each
have expression preparation, Spenso contraction, Symbolica evaluator construction, and compilation
timings. Common graph preparation, four-dimensional UV work, and helper programs are counted
once in the shared row. Percentages use the aggregate duration; graph jobs can overlap when
generation runs in parallel, so the summed durations are not elapsed process time. Saved states
retain the same inventory and timing breakdown.

The `3drep` diagnostic (also spelled `3Drep`) builds the selected graph's symbolic
expression directly, without UV or threshold subtraction. Select LTD with
`3drep build -g 0 --representation ltd --no-color`; `validate` checks its input
topology. This diagnostic choice is independent of the integrand's generated
representation list. It does not generate an auxiliary CFF expression.

The LTD summary displays each affine loop-energy key using internal on-shell
energies `OSE[i]`, external energies `E[i]`, and any numerator sampling scale `M`.
It lists E/H surfaces, exact prefactors, factor powers, and denominator trees.
The numerator is shared across the map. Use `--show-details-for-residue 0` for
the full loop/edge maps and terms of row 0; the existing
`--show-details-for-orientation` spelling also works. A quoted
`"<label>|N<map>|<variant>"` selector disambiguates maps with the same orientation
label. These selectors inspect symbolic terms; numerical evaluation uses the
ordinary integrand commands and sums all LTD residues.

== Select integration slots and targets

An integration slot is one `(process, integrand)` pair. Repeat `-p/--process` and
`-i/--integrand-name` in matching order to integrate several slots together. By default those
slots train and sample a shared grid, so their sample shapes must be compatible; add
`--uncorrelated` when each slot needs an independent grid.

A single `--target re im` (or `--target re,im`) applies the same known comparison value to every
selected slot. Multi-slot runs can instead use one keyed value per slot:

// docs-example: syntax
```text
integrate \
  -p bubble_no_integrated_UV -i scalar_bubble_below_thres \
  -p bubble -i scalar_bubble_below_thres \
  --target bubble_no_integrated_UV@scalar_bubble_below_thres=1.471664021721597e-2,0.0 \
           bubble@scalar_bubble_below_thres=2.7029875684552542e-3,0.0 \
  --workspace-path ./integration/bubble-below-threshold \
  --n-cores 1
```

Targets annotate result deltas; they do not replace `integrator.target_relative_accuracy`,
`integrator.target_absolute_accuracy`, or the sample-budget settings that control convergence.
The maintained
#source-link("examples/cli/scalar_topologies/bubble.toml", label: "scalar bubble run card")
contains the complete settings and both below- and above-threshold target sets. The generated
#link("reference/cli/commands/gammaloop/integrate/#command-gammaloop-integrate-eac2ec37911d2fab")[integration reference] is authoritative for
selectors, renderers, batching controls, and allowed values.

== Resume or replace an integration workspace

An integration workspace is a completed-iteration checkpoint, not a second GammaLoop state.
Without `--workspace-path`, writable sessions use `STATE_FOLDER/integration_workspace`;
read-only sessions use `./integration_workspace_STATE_NAME` (or `./integration_workspace`) so
they do not write into the active state.

- Without `--restart`, GammaLoop resumes when the workspace already contains a compatible
  checkpoint. Slots, shared-versus-uncorrelated sampling, effective model parameters, and
  generated-integrand fingerprints must match. Saved targets and non-model runtime settings win
  over changed values and produce a warning.
- With `--restart`, GammaLoop removes that specific workspace and starts the integration from
  scratch. Use it when changing slots, sampling correlation, generated integrands, or settings
  that should take effect. It does not mean “resume”.
- `--show-summary-only` reads the last completed result without evaluating more samples and
  cannot be combined with `--restart`.

The workspace root contains `manifest.json`, the latest user-facing `integration_result.json`,
per-slot settings and results under `integrands/`, and the internal resume checkpoint under
`state/integration_state.bin`. Observable resume snapshots live at
`state/observables/<process@integrand>/latest.json`. Configured user-facing output is written per
slot as `integrands/<process@integrand>/observables_final.json` or
`integrands/<process@integrand>/observables_final.hwu`. `--write-results-for-each-iteration`
additionally retains numbered result and observable history at the corresponding root or slot
boundary.

#callout("Archive the right boundary", [
  `integration_result.json` is a presentation snapshot, not the authoritative resume state.
  Keep the complete integration workspace when a run must be resumed, and keep the GammaLoop
  state/run card that produced the referenced integrands. A copied result JSON alone is suitable
  for analysis, not continuation.
])

#boundary("Keep the complete state together", [
  `run.toml` records boot settings, reusable command blocks, and top-level commands. Generated
  process and integrand artifacts live beside it. Resume with `-s STATE_FOLDER`; replay the run
  card to reconstruct the state from scratch. Copy or archive the entire state directory rather
  than moving a generated subdirectory on its own, because settings and fingerprints are
  checked together.
])

Contributor-facing ownership and data flow are documented in the
#developer-link("gammaloop-architecture", "architecture-current.typ", "GammaLoop architecture")
and the
#developer-link("uv-renormalization", "uv-renormalization.typ", "UV renormalization architecture").
]

A supplied `--global-prefactor-projector` uses model slots: the first local
index of external owner `h` is `hedge(h, 1)`. A projector written only with the
one-argument indices of older compact input, `hedge(h)`, names those first slots;
a projector mixing `hedge(h)` with two-argument indices is refused. The CLI
rejects an explicit local zero, `hedge(h, 0)`, instead of shifting indices.
Native runtime serialization still permits local zero, whose canonical spelling
is `hedge(h)`.
