#import "../../shared.typ": boundary

#let api = [
= CLI, Rust, and Python APIs

== Rust packages

The Rust API spans two primary packages.

- `gammalooprs` contains the physics implementation, data model, integrands, integration,
  observables, and lower-level algorithms.
- `gammaloop-api` provides the supported state-loading API, session/command integration,
  CLI assembly, and the PyO3 extension used by the Python distribution.

Load a state with `StateLoadOption::load()`. Its options select a state directory, boot card,
logging overrides, read-only behavior, and optional settings overrides. Once loaded, callers
can create a CLI-style session or use dedicated structured operations. A raw command string is
the compatibility fallback, not a replacement for a typed operation where one exists.

```rust
use std::path::PathBuf;
use gammaloop_api::{state::CommandHistory, StateLoadOption};

let mut loaded = StateLoadOption {
    state_folder: Some(PathBuf::from("./state")),
    ..StateLoadOption::default()
}.load()?;

let command = CommandHistory::from_raw_string("display settings global")?;
loaded.cli_session().execute_command(command)?;
```

Some Rust types are public so that GammaLoop's packages can work together, but are not intended
as stable integration points. Prefer the state-loading and structured-operation APIs described
here; use the #link("reference/rust/")[Rust orientation] to choose a crate, then use that
revision's Rustdoc for exact signatures, trait implementations, and lower-level types.

=== Inspect saved states without loading evaluators

Every explicit state save publishes `state_metadata.json`. Use the independent
`StateMetadataReader`, not `StateLoadOption` or `GammaLoopAPI`, for catalogue and
sampler setup. Reading does not import the Symbolica archive, decode graphs or
expressions, activate shared libraries, compile sampling maps, or allocate histogram
statistics. A model is a lazy, content-checked JSON reference rather than a symbolic
object embedded in the metadata.

```rust
use gammaloop_api::state_metadata::{DescribeRequest, StateMetadataReader};

let reader = StateMetadataReader::open("./state")?;
let description = reader.describe_integrand(&DescribeRequest {
    process_id: Some(0),
    integrand_name: Some("default".into()),
    ..Default::default()
})?;
let revision = &description.saved_revision;
for branch in description.domain.branches() {
    println!("{:?}: {} coordinates", branch.local_group, branch.continuous_dimensions);
}
```

The Python reader is independent of an evaluator session:

```python
from gammaloop import StateMetadataReader

reader = StateMetadataReader("./state")
description = reader.describe_integrand(process_id=0, integrand_name="default")
catalogue = reader.metadata
model_data = reader.read_json_artifact(catalogue["model"]["definition"])
```

The catalogue retains saved process IDs, integrand kinds and names, ordered graph
groups, member graph identities, and ungenerated entries. Omitted selections must
identify exactly one integrand: ambiguous or missing selections are errors, not
implicit first-entry choices. A description includes:

- A conditional sampling domain. Follow `domain.axes` in order; each branch gives
  continuous dimensionality, optional orientation/channel cardinalities, and its
  group indices. Tropical dimensions use the selected group's loop-edge count;
  momentum-space inputs are loop-major finite Cartesian three-vectors. Rust's
  `domain.dimension(discrete_indices)` checks a complete local selection.
- Effective sampling settings and the production channel catalogue, including
  canonical selectors, ordered entries, and categorical labels. The resolver is
  shared with evaluation; metadata never invents an alternative channel order.
- FeynKit observable definitions and resolved histogram schemas, keyed by stable
  observable names. Display titles may repeat. Uniform continuous axes are encoded
  by their endpoints and bin count, rather than allocating an array of edges.
  Covariance, the cluster mitigation distance, and selections remain user choices.
  There are no bin contents, accumulated moments or covariance matrices.
- Output components, supported details/diagnostics, and separate observable-support
  and observables-configured flags. Numeric values exclude the outer sampler weight;
  observable contributions already include it once.
- Saved revision, integrand/program identity, domain identity, physics identity,
  and effective configuration identity. These are conservative content/compatibility
  keys, not a proof of algebraic equivalence between independently generated programs.
- Generated representations, arithmetic precisions, configured precision ladder,
  frozen compilation mode, required artifacts, producer platform, and external
  compilation status. The external evaluator ABI has no independent version number:
  this is reported explicitly, and actual loading still verifies host compatibility.
  Compiled payloads may retain absolute library paths; relocating files does not
  promise that those references can be activated without recompilation.
  Libraries referenced outside the managed payload layout have a separate fingerprint
  inventory; they are not silently copied into the state.
- Physical context, model/parameter-file references, runtime model overlays,
  kinematics, loop counts and frozen generation-point constraints.

`sampling.graph_names` is an exact master-name filter preserving saved order, just
as in evaluation. `graph_groups` optionally restricts/reorders the sampler's domain
*after* that filter; it does not rebuild the integrand. Each branch therefore exposes
`local_group`, `evaluation_group` (the discrete index to pass to that integrand), and
`original_group` (its saved identity). Observable process categories describe the
named-filtered integrand, not the sampler's compact index space.
Reordering the same selected groups changes domain/configuration identities but
not the physics identity; restricting the selected population changes both.
Process IDs are saved IDs: selective full loading renumbers retained processes,
so resolve `process_name` in that loaded state rather than reusing a saved numeric ID.

Runtime overrides are JSON objects: Rust uses `DescribeRequest.overrides`; Python
uses `overrides_json`. Objects merge recursively and arrays replace. Supported
changes include sampling, quantities, selectors, observable policies, integration
settings and stability levels/recording. Cache/event flags and selecting the always
generated `SingleParametric` evaluator are supported. Changing rotations, model
parameters, kinematics, subtraction, other general physics settings, or supplying
arbitrary preprocessing commands reports `RequiresPreparation`. This conservative
boundary does not bypass value-dependent generation constraints. Python metadata
failures raise `ValueError(code, message)`, including `requires_preparation`,
`invalid_selection`, `incomplete_save`, and `revision_mismatch`.

=== Revision and immutability contract

Managed saves take an exclusive state lock and leave a pending marker until all
payloads, generation summaries, model files, run history and configuration files
have been written. Publication uses an atomic metadata replacement; readers use
shared leases. Interrupted saves fail closed rather than serving old metadata for
new payloads. Artifact-only compilation holds the exclusive state lock for its whole duration
and checks for a published state only under that lock, so it cannot overtake a concurrent
first save. When the state was published, compilation, including a failed attempt,
invalidates the sidecar until the next explicit save. Metadata reads never repair, upgrade or
write to a state; read-only sessions keep their existing restrictions. Old states without a
sidecar report `Missing`; explicitly load and save them to create one.
Metadata schema 6 accompanies observable protocol 6, which counts bin entries as sums of shares
and derives the in-range entry count from the bins. Like protocol 5, it records closed upper
edges and the CosTheta beam selection and no longer accepts the retired `afb` quantity; use a
two-bin `CosTheta` histogram with full covariance instead. A fresh run with a positive
distance-only misbinning setting clusters cuts within each complete event group. Remove any explicit
`misbinning_mode` from the card. Restart earlier integration workspaces and rebuild accumulated
observables from draws under the chosen rule. Older metadata sidecars
report `UnsupportedSchema`; regenerate them by explicitly loading and saving a compatible
state. The full saved-generation payload still follows main's separate version-29 policy.
On Unix, a directory lease also protects copied read-only states without
`state_metadata.lock`; readers do not recreate the file. Existing lockfiles remain
part of cooperative synchronization. Platforms without directory-lock support require
the lockfile and report an explicit lease error when it is absent. Managed payload,
control-file and mutation-ancestry symlinks are rejected before writing or pruning.
Read-side root-directory aliases and explicitly referenced external libraries remain supported.
Graph selection and copy replacement change in-memory state first; obsolete saved artifacts
are removed only by explicit save. Manifests and metadata are atomically replaced so a
failed manifest write cannot corrupt the previous manifest and block retry.

`reader.ensure_current()` cheaply detects managed revision changes. Use
`State::load_at_revision(path, expected_revision, selection)` to guard the transition
from inspection to full loading. Content identities remain unchanged when a saved
directory is copied byte-for-byte to another location. They do not rely on inode,
mtime or the directory's absolute path. The locking contract assumes cooperating
writers on a filesystem supporting advisory locks; first-time migration of an old
state must not race a legacy reader/writer.
The load lease ends after decoding; it is not a lifetime lock on an evaluation
session. Keep deployed states and their external libraries immutable while workers
use them, rather than overwriting libraries that may already be mapped into a process.

An external file editor does not participate in that contract. After manual edits,
untrusted transfers or deployment, call `reader.verify_integrity()` explicitly;
it scans and hashes the recorded artifact inventory and checks for additions.
The inventory covers saved root inputs and the process payload tree, not logs,
drawings, integration workspaces or arbitrary output directories. Updating Monte
Carlo results therefore does not change the saved-state revision.
Do not use it on the sampler's ordinary metadata-only hot path. A failed save is
not automatically rolled back: finish an explicit save from the owning session,
or restore a known complete state before resuming readers.

=== Rust reference map

This authored map separates the supported workflow from the much larger compiled surface.
Follow these exact Rustdoc paths instead of beginning in an arbitrary internal module:

- *Load and command a state:* begin with
  #link("reference/rust/gammaloop_api/struct.StateLoadOption.html")[`StateLoadOption`],
  retain the returned
  #link("reference/rust/gammaloop_api/struct.LoadedState.html")[`LoadedState`], and
  execute parsed
  #link("reference/rust/gammaloop_api/state/struct.CommandHistory.html")[`CommandHistory`]
  values through
  #link("reference/rust/gammaloop_api/session/struct.CliSession.html")[`CliSession`].
- *Replay and inspect:* use
  #link("reference/rust/gammaloop_api/state/struct.RunHistory.html")[`RunHistory`] for run
  cards and
  #link("reference/rust/gammaloop_api/integrand_info/struct.IntegrandInfo.html")[`IntegrandInfo`] for
  structured graph-group, orientation, loop-basis, cut, and threshold metadata.
- *Evaluate samples:* construct
  #link("reference/rust/gammaloop_api/commands/evaluate_samples/struct.EvaluateSamples.html")[`EvaluateSamples`]
  for the ordinary `f64` boundary. Use
  #link("reference/rust/gammaloop_api/commands/evaluate_samples/struct.EvaluateSamplesPrecise.html")[`EvaluateSamplesPrecise`]
  only when the caller must retain the active `f64`, `f128`, or arbitrary-precision result type.
- *Work below the facade:* the `gammalooprs` Rustdoc includes the
  #link("reference/rust/gammalooprs/integrands/trait.HasIntegrand.html")[integrand contract],
  #link("reference/rust/gammalooprs/settings/struct.RuntimeSettings.html")[runtime settings],
  precision-specific result records, and the mergeable
  #link("reference/rust/gammalooprs/observables/struct.HistogramSnapshot.html")[histogram snapshot]
  boundary. Treat public items not named by a maintained workflow as implementation-facing
  unless their crate documents a stronger compatibility promise.

== Python packaging

#boundary("A standalone GammaLoop distribution", [
  The Python distribution and import package are both named `gammaloop`. Its compiled backend
  is `gammaloop._gammaloop`, which applications normally access through the public package.
  This is separate from the `symbolica.community.*` modules used by Spenso, Idenso, and Vakint;
  installing GammaLoop does not install those community modules as independent packages.
])

The main Python entry point is
#link("reference/python/gammaloop-python/GammaLoopAPI/")[`GammaLoopAPI`]. Its
#link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-new-associatedfunction")[constructor]
loads or creates one stateful session:

// docs-example: compile
```python
from gammaloop import GammaLoopAPI

gl = GammaLoopAPI(
    state_folder="./state",
    boot_commands_path="./run.toml",
)
gl.run("display settings global")
```

The Python package requires Python 3.11 or newer. Run `just build-api` when building the bindings
from a source checkout.

=== Python reference map

The generated module reference covers every registered public export, but the objects form a few
connected workflows rather than forty unrelated entry points:

- *Session lifecycle:* construct
  #link("reference/python/gammaloop-python/GammaLoopAPI/")[`GammaLoopAPI`], then use
  #link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-run-method")[`run`], the history
  getters, and
  #link("reference/python/gammaloop-python/SettingsValue/")[`SettingsValue`] to automate
  the same state and commands as the CLI.
- *Point evaluation:* `evaluate_sample` returns one
  #link("reference/python/gammaloop-python/EvaluationResult/")[`EvaluationResult`].
  `evaluate_samples` returns
  #link("reference/python/gammaloop-python/BatchEvaluationResult/")[`BatchEvaluationResult`]
  with those same records in `samples` and optional numerical-stability diagnostics.
  Both retain each sample's observable contribution without accumulating statistics.
  Create an #link("reference/python/gammaloop-python/ObservableAccumulator/")[`ObservableAccumulator`]
  with `observable_accumulator()` and add samples with explicit outer coefficients.
- *Generated-integrand structure:* start at
  #link("reference/python/gammaloop-python/IntegrandInfo/")[`IntegrandInfo`], then follow its
  graph groups into graph, orientation, loop-momentum-basis, cut, and threshold records. These
  objects describe compiled structure; they do not mutate it. `generated_representations` keeps
  the stored generation order. Each graph's `native_residue_counts` records the native map size
  for those modes; a group's `complete_residue_sum` distinguishes a full physical sum from
  individual orientation execution. The `orientations` list describes runtime slots, which can
  contain one complete-sum slot even when the native LTD map has many keys.
- *Native residue maps:* `get_residue_map` returns the stored graph-level CFF or LTD catalogue,
  including exact affine energy bindings, immutable map keys, scalar variants, and surfaces.
  Its native entries are distinct from the execution slots in `IntegrandInfo`.
- *Events and observables:* evaluation records lead to
  #link("reference/python/gammaloop-python/EventGroup/")[`EventGroup`] and
  #link("reference/python/gammaloop-python/Event/")[`Event`]. For caller-owned aggregation,
  #link("reference/python/gammaloop-python/HistogramAccumulator/")[`HistogramAccumulator`]
  produces immutable
  #link("reference/python/gammaloop-python/HistogramSnapshot/")[`HistogramSnapshot`]
  records with raw statistics that remain mergeable and reconstructible.

#boundary("Full integrations still use the command interface", [
  The current Python module does not expose a supported structured `integrate()` method. Run an
  integration through `GammaLoopAPI.run("integrate ...")` or the CLI and consume its persisted
  workspace/results. Several integration-result record classes are registered by the native
  module for ongoing API work, but without a public producer they are not part of the curated
  Python boundary yet.
])

#boundary("Result ownership", [
  Objects returned by evaluation and integration are snapshots. Mutating a Python list or
  dictionary derived from them does not update the live GammaLoop session. The explicit mutable
  exceptions are `HistogramAccumulator`, `ObservableAccumulator`, and `ObservableBundle`,
  whose methods update caller-owned aggregation state.
])

#boundary("Caller-owned histogram sample boundary", [
  Pass all correlated entries from one independent draw together to
  `HistogramAccumulator.fill_continuous_sample` or `fill_discrete_sample`.
  Each call counts as one sample, including empty calls. Splitting one draw across calls
  incorrectly treats its parts as independent. Configure covariance and group-local
  mitigation through the standalone FeynKit observable definitions.
])

=== Aggregate independent histogram samples

For configured observables, `api.observable_bundle_definition()` exports a self-contained
standalone definition with resolved model defaults and process-domain context.
`api.observable_bundle()` instantiates an empty receiving bundle. These objects are independent
of the integrand's internal statistics.
GammaLoop forwards the configured observable definition; it does not select or enable covariance
recording on the user's behalf. Configure that policy before producing samples or deltas. A receiver
cannot recover moments that were not recorded, and a changed definition has a different identity.

```python
bundle = api.observable_bundle()
delta = api.evaluate_observables(points)
bundle.merge_delta(delta)
histograms = bundle.snapshot()
```

`evaluate_observables` returns only `ObservableBatchDelta`: no numerical result wrapper, sample
list, raw event buffers, or batch diagnostics. Pass a one-row array for a single sample.
Each draw's transient events are reduced immediately, before evaluating the next draw. Workers
never instantiate dense observable or covariance arrays; only the receiver owns those objects.
The serialized delta contains the definition identity and sparse moments, not the definition.
Transient events and numerical results required for evaluation and stability checks still exist.

When numerical results are also wanted, use `evaluate_samples(points, return_observables=True)`
and merge `batch.observable_delta`. The same option is available for `evaluate_sample`; its delta counts
one attempt. Observable processing includes the supplied integration weights and counts finite
out-of-domain zero results. Raw events are omitted from these responses unless `return_events=True`
is also supplied. Attempting to replay an omitted event buffer through `add_sample` raises an
error: merge the delta instead. The ordinary evaluation interface remains non-accumulating and
unchanged when the new option is disabled.

Rust callers use `ObservableBundleRequest::definition` or `instantiate`, and
`EvaluateSamples::run_observables` for a delta alone, or `run_with_observables` for numerical results
as well. Native integration workers likewise reduce sparse
sample contributions and transfer only pending deltas. Distributed receivers must be initialized
with the corresponding definition; retries and population separation remain integration-layer
responsibilities. Python deltas offer `to_bytes` / `from_bytes` using the same versioned binary
format as FeynKit's standalone bindings and Rust methods. JSON remains available for inspection.
Unsupported versions, wrong payload kinds, truncation, and trailing bytes are errors; compatibility
with the receiving definition is checked at merge.

Rust callers holding an `EvaluationResult` or `SampleEvaluationResult` use
`result.prepare_observable_sample(&mut accumulator, &coefficient)` or `accumulate_observables`.
Evaluations accepted above `f64` precision keep their native events for these calls, so bins keep
nets that the reported `event_groups` cannot resolve. Results whose events were modified are rejected.

To assemble contributions from the same draw, use `accumulator.prepare_sample(result, coefficient)`
on raw evaluation results, `accumulator.combine_same_draw(parts)`, and
`accumulator.accumulate_contribution(complete)`. `ObservableSample` also supports binary and JSON
transport. Each part must contain complete mitigation groups and its complete weight. Part
weights are already rounded to `f64`, so evaluate cancelling contributions in the same part.
Independent draws must not use this operation; merge their deltas instead. No group- or draw-ID
inference, scheduling, or retry deduplication is performed by the observable layer.

GammaLoop's `HistogramSnapshot` retains covariance and estimator provenance, rather than only
projecting per-bin fields. Its `rebinning_descriptor()` reports supported uniform factors and
arbitrary boundary partitions, including after previous rebinnings. Use `allows(boundaries)`
or `rejection_reason(boundaries)` to inspect a choice before calling `rebin_at(boundaries)`.
Snapshots also expose `rebin`, `rebin_to_edges`, `covariance`, `integral`, `statistical_status_json`,
and full raw `to_json`. These operations delegate to the standalone statistical implementation.

Entries within one histogram sample-fill call are correlated: weights landing in the same bin are summed before
squaring. Retain raw sums and squared sums for later combinations of independent sample batches:

// docs-example: compile gammaloop-python-histogram-accumulator
```python
from gammaloop import HistogramAccumulator

left = HistogramAccumulator.continuous("energy", 0.0, 4.0, 4)
right = HistogramAccumulator.continuous("energy", 0.0, 4.0, 4)
left.fill_continuous_sample([(0.5, 2.0)])
right.fill_continuous_sample([(2.5, 3.0)])
left.merge_in_place(right)
left.update_results()

snapshot = left.snapshot()
assert snapshot.sample_count == 2
assert snapshot.bins[0].sum_weights == 2.0
assert snapshot.bins[0].sum_weights_squared == 4.0
assert snapshot.bins[0].sum_weights / snapshot.sample_count == 1.0
assert snapshot.bins[2].sum_weights == 3.0
assert snapshot.bins[2].sum_weights_squared == 9.0
assert right.snapshot().sample_count == 0
assert len(left.rebin(4).bins) == 1
```

`snapshot()` includes both committed and pending samples. `update_results()` moves pending values
into the completed counters; it is not needed merely to inspect the current snapshot. A successful
`merge_in_place` consumes all donor statistics, including committed samples. Rebinning returns
an analysis snapshot, not a resumable accumulator. With covariance recording disabled, the
inclusive in-range merge remains available; other merges require the necessary cross moments.

== Inspect and evaluate an existing state

The following workflow assumes that `./state` contains a generated integrand. Evaluation points
are integrand-specific: their length must match the selected integrand and any discrete dimensions.
Use the generated reference for the exact
#link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-evaluate-sample-method")[single-sample]
and
#link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-evaluate-samples-method")[batch]
contracts.

// docs-example: compile
```python
from collections.abc import Sequence

from gammaloop import GammaLoopAPI

api = GammaLoopAPI(state_folder="./state", read_only_state=True)
api.run("display processes")

print(api.get_run_history())
runtime = api.get_default_runtime_settings()
print(runtime.get("integrator.n_start"))


def evaluate_one(point: Sequence[float]) -> complex:
    result = api.evaluate_sample(
        point,
        process_id=0,
        minimal_output=True,
    )
    return result.integrand_result
```

#boundary("Verification tier: compile", [
  The documentation checks compile this example as Python syntax. They do not import or execute
  the native module: a runtime check additionally needs a built GammaLoop package, a provisioned
  backend and license, an existing generated state, and a point with the correct dimension.
])

The #link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-run-method")[`run` method]
uses the same command language as the CLI and can change the in-memory state, settings, and run
history. `read_only_state=True` protects files inside the active state directory; it does not make
the Python object immutable or automatically persist the session. Inspect the live session through
#link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-get-run-history-method")[`get_run_history`],
#link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-get-global-settings-method")[`get_global_settings`],
and
#link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-get-active-command-blocks-method")[`get_active_command_blocks`].

For structured inspection,
#link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-get-integrand-info-method")[`get_integrand_info`]
describes the selected backend and graph structure, while
#link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-get-integrand-settings-method")[`get_integrand_settings`]
and
#link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-get-default-runtime-settings-method")[`get_default_runtime_settings`]
return detached, read-only `SettingsValue` snapshots. Use `get(path)`, attribute access, indexing,
or `to_dict()` to read them; modifying derived Python values does not update the live session.

=== Inspect native residue maps

`get_residue_map(graph_name, process_id=None, integrand_name=None,
three_dimensional_representation=None)` returns a detached `ResidueMap` for one generated graph.
Select `"cff"` or `"ltd"` explicitly, or omit the representation to use the first mode in the
stored generation order. The requested representation must already have been generated; this
getter does not regenerate the graph. Process and integrand selectors resolve the same session
ambiguities as the other inspection methods.

// docs-example: compile gammaloop-python-residue-map
```python
from gammaloop import GammaLoopAPI

api = GammaLoopAPI(state_folder="./state", read_only_state=True)
residue_map = api.get_residue_map(
    "graph_name",
    process_id=0,
    integrand_name="integrand_name",
    three_dimensional_representation="ltd",
)
for key, residues in residue_map.entries.items():
    print(key.canonical_string)
    for residue in residues:
        print(residue.native_id, residue.label, len(residue.variants))
```

`entries` is a Python dictionary from immutable, hashable `ResidueMapKey` objects to lists of
`Residue` snapshots. A key contains the complete ordered edge `directions`, `loop_energy_map`,
and `edge_energy_map`. Equality and hashing use these native values; labels, expression-local
IDs, and scalar variants do not enter the key. Equal keys retain every associated native entry
in their value list. A hash is a Python lookup value, not a persistent residue identifier.

Each `LinearEnergyExpression` exposes ordered `internal_terms` and `external_terms` pairs of
edge ID and exact `fractions.Fraction`, together with `uniform_scale_coeff` and `constant`.
These describe on-shell energies, external energies, the uniform numerator-sampling scale M,
and the affine constant, respectively. The map arrays retain their native loop-slot and
edge-slot order. `canonical_string` provides the existing native identity spelling for a key
and a readable exact spelling for an affine expression. Snapshot classes have no public
constructors; their returned containers do not mutate the stored graph or a key's hash.

Each residue retains `native_id`, `label`, `numerator_map_index`, and all scalar `variants`.
Variants preserve the exact prefactor, origin, repeated half-edge factors, denominator-edge
support, both denominator sign-provenance maps, uniform-scale power, numerator surfaces, and
the denominator tree. `variant.thermal_weight` supplies typed `ThermalWeight`,
`ThermalNumerator` and `ThermalDistributionFactor` records for CFF media, preserving
medium mode, signed energy lists, contour offsets and derivative orders. Vacuum LTD
weights contain no thermal factors. Tree nodes retain their IDs, surface references, parents, and children;
the getter does not expand the tree or discard repeated factors. Surface references use
`("esurface", id)`, `("hsurface", id)`, or `("linear", id)`; unit and infinite references use
`("unit", None)` and `("infinite", None)`.

The shared `surfaces` dictionary supplies cached E/H/linear records, including physical
E/H energy occurrences and external shifts, or exact linear expressions with their kind,
origin, and numerator-only flag. `residual_denominators`, `energy_factor_ownership`,
`energy_factor_components` and `source_frame` retain the generated scalar expression's remaining denominators
and convention metadata.

This is the stored graph-level native catalogue. It is not a catalogue of all projected UV or
threshold-counterterm expressions, nor an evaluated, fully normalized production integrand.
Native map IDs and keys remain separate from runtime complete-sum slots. Use the evaluation
methods for physical values.

== Sample evaluation contract

All three supported interfaces use the same two input layouts:

- An *integration-space* row contains the unit-hypercube coordinates expected by the selected
  integrand and discrete dimensions. Its required length is integrand-specific.
- A *momentum-space* row is
  `[k1x, k1y, k1z, k2x, k2y, k2z, ...]`: exactly one spatial `(px, py, pz)` triplet per
  independent loop momentum. It contains neither loop-energy components nor external momenta;
  GammaLoop obtains the latter from the integrand's kinematics. Select momentum space explicitly
  with `--momentum-space`, `momentum_space=true`, or `momentum_space=True`.

Every momentum-space row must therefore have a coordinate count divisible by three, and its number
of complete triplets must match the selected integrand, graph, or graph group. `approach` axes use
the same layout and dimension as their midpoint. The CLI, structured Rust API, and Python API all
reach the same input builder and reject incomplete triplets before numerical evaluation.
Momentum-space components must be finite. NaN and infinity are rejected before
point-dependent preparation, including threshold solves, and integrand evaluation.

Integration-space coordinates containing NaN or infinity remain errors, as do invalid
discrete selections and incorrect dimensions. Otherwise, a finite coordinate outside
the open interval `(0, 1)`, including either endpoint, returns a zero contribution,
an explicit zero `absolute_integrand_result`, and empty event groups.
Mapping, stability retries, integrand evaluation, and
observable calculation are skipped. Batches retain one result per input in the
original order, with the original sampler weight. Explicit accumulation still
counts these zero samples for normalization and statistical errors.

Precision selection is independent of the coordinate layout. With `use_arb_prec=false`, the
configured stability ladder may evaluate and escalate through `f64`, `f128`, and arbitrary
precision. Setting `use_arb_prec=true` forces arbitrary-precision (Arb) internal evaluation,
using the configured Arb stability level when available and a default Arb level otherwise.
The `-f` CLI shorthand has the same behavior. CLI output, Python numeric fields,
and ordinary Rust `EvaluateSamples` results remain `f64`. Only Rust `EvaluateSamplesPrecise`
retains the numeric type used by the selected stability level. Each stability level can also set
`three_dimensional_representation` to a generated `cff` or `ltd` representation; omission selects the first entry of the
generation-time `three_dimensional_representations` list. Stability diagnostics report both precision and representation.
When forcing Arb without a configured Arb level, the fallback inherits the first stability
level's representation choice.

#link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-evaluate-sample-method")[`evaluate_sample`]
returns one sample result with its complete event-group payload.
#link("reference/python/gammaloop-python/GammaLoopAPI/#exports-gammaloopapi-evaluate-samples-method")[`evaluate_samples`]
accepts a two-dimensional NumPy array and returns one result per row without accumulating
observable statistics. Per-sample weights, discrete coordinates, graph names, and orientations must have the same
row count as the input batch when provided. Graph and orientation selection applies only to
momentum-space evaluation.

Both the ordinary Rust and Python endpoints expose numeric results through an `f64` contract, even
when `use_arb_prec=True` forces arbitrary-precision internal evaluation. Evaluation may warm the
integrand and update in-memory caches, including in a read-only-state
session. Observable statistics require explicit accumulation. Rust-only callers that must retain the active precision use `evaluate_sample_precise` and
`evaluate_samples_precise`.

Point evaluation returns the native contribution including map Jacobians and channel
partition factors, before the outer-grid weight. The
#link("guides/conventions/")[kinematics, normalization, and weights guide] defines the exact
$I_"returned" J_"parameterization" w_"MC"$ relation, with the reported unapplied
$J_"parameterization" = 1$ for parameterized samples, and the correlated event-weight
boundary. Direct momentum inputs can omit the reported Jacobian.

For a complete, source-backed run card and scripts that expose event groups, cut metadata,
selectors, and merged histogram snapshots, follow the
#link("guides/events-and-observables/")[events and observables guide].

== Symbolic conversion helpers

The supported module-level helpers are
#link("reference/python/gammaloop-python/atom_to_canonical_string-function/")[`atom_to_canonical_string`]
for parsing and canonicalizing a Symbolica expression,
#link("reference/python/gammaloop-python/evaluate_graph_overall_factor-function/")[`evaluate_graph_overall_factor`]
for evaluating a graph's symbolic prefactor, and
#link("reference/python/gammaloop-python/contract-function/")[`contract`] for rewriting tensor
contractions into Idenso dot-product notation. Their generated entries document accepted strings,
return values, failure modes, and task-oriented examples.

== CLI and settings reference

=== Shell completion

`--completions` emits a static script from the same Clap command tree as `--help`. Load it for
the current shell or save it in the shell's normal completion directory:

// docs-example: syntax
```sh
# Bash for the current session
source <(./gammaloop --completions bash)

# Zsh for the current session
source <(./gammaloop --completions zsh)
```

Fish, Elvish, PowerShell, and Nushell are also supported values. For Fish, pipe the output to
`source`; for Nushell, save the generated module and then source it. Bash and Fish output also
registers the repository wrapper spelling `./gammaloop`.

#boundary("Static and state-aware completion", [
  The generated shell script covers executable subcommands, flags, enumerated values, and path
  hints. Completion inside the interactive GammaLoop prompt additionally knows the active
  state's processes, integrands, settings, model objects, graphs, cuts, and orientations. A
  static shell script cannot contain that changing session data.
])

Use `./gammaloop --help` and the generated #link("reference/cli/")[CLI and settings reference]
for command names, aliases, flags, positional arguments, defaults, possible values, and setting
paths. The tutorials explain how commands and settings combine into a persistent workflow. The
#link("guides/diagnostics/")[logging and diagnostics guide] covers startup precedence, selective tag
filters, sink routing, release-build limitations, and copyable investigation patterns.
]
