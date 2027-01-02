#import "../../shared.typ": catalog-contract

#let api = [
= Rust and Python interfaces

#catalog-contract(
  rust-scope: "feynkit, feynkit-model, feynkit-ufo, feynkit-kinematics, feynkit-observables, feynkit-graph, feynkit-amplitude, feynkit-generator, feynkit-cff, feynkit-tensor, feynkit-tropical",
  python-scope: "symbolica.community.hepkit",
)

== Rust ownership map

- #link("reference/rust/feynkit/")[`feynkit`] re-exports the focused crates through feature gates.
- #link("reference/rust/feynkit_model/")[`feynkit-model`] owns validated models, parameter cards,
  typed IDs, and the explicit recomputation protocol.
- #link("reference/rust/feynkit_ufo/")[`feynkit-ufo`] loads UFO models through a caller-owned Python
  interpreter and `ufo_model_loader`.
- #link("reference/rust/feynkit_kinematics/")[`feynkit-kinematics`] owns momenta, transformations,
  signatures, helicities, symbolic scalar products, Mandelstam substitutions, and generalized-kt clustering.
- #link("reference/rust/feynkit_observables/")[`feynkit-observables`] owns producer-neutral
  events, quantity/selector definitions, clustering preparation, correlated histogram statistics,
  snapshots, merging, rebinning, and independent-estimate combination.
- #link("reference/rust/feynkit_graph/")[`feynkit-graph`] owns finalized diagrams, cuts, routing,
  serialization, integral-family bases, and Linnest source output.
- #link("reference/rust/feynkit_amplitude/")[`feynkit-amplitude`] owns coherent symbolic amplitudes,
  physical conjugation, squared amplitudes, and shared external-state spin/color sums.
- #link("reference/rust/feynkit_generator/")[`feynkit-generator`] owns process selectors,
  generation options, progress/cancellation, and diagram grouping.
- #link("reference/rust/feynkit_cff/")[`feynkit-cff`] owns CFF expressions, surface arenas,
  orientations, residues, and topology conversion.
- #link("reference/rust/feynkit_tensor/")[`feynkit-tensor`] owns covariant tensor reduction, contraction
  orbits, and exact coefficient tables.
- #link("reference/rust/feynkit_tropical/")[`feynkit-tropical`] owns tropical sampling of
  momentum-space loop integrals; its opt-in `dot` feature reads sampler graphs from DOT.

The facade's default features are `amplitude`, `cff`, `generator`, `graph`, `kinematics`, `model`, and
`tensor`. `tropical` and `ufo` are opt-in. Native Rustdoc for this product includes those optional interfaces;
applications choose their features explicitly. When using `feynkit-model` in isolation, enable
its `native` feature to select the GMP integer and MPFR floating-point backends. The kinematics crate selects those backends through its default `native` feature;
use `default-features = false` and `wasm` for the portable backends.
The APIs shown here correspond to the source
revision of this manual, so pin matching dependencies when reproducing a calculation.

== Python submodule map

Import the package as `import symbolica.community.hepkit as hep`. The
#link("reference/python/feynkit-community/")[package reference] covers the entry points re-exported
at the top level: `hep.Model`, `hep.Process`, `hep.FeynmanDiagram`, `hep.Amplitude`,
`hep.SquaredAmplitude`, `hep.UfoLoader`, `hep.Kinematics`, `hep.FourMomentum`,
`hep.TensorReducer`, `hep.IntegralFamily`, `hep.Symbols` and `hep.FeynkitError`. Every other class
has one owning domain submodule, with its own generated reference page:

- #link("reference/python/hepkit-model/")[`hep.model`] (`feynkit-model`): `Model`, `Particle`,
  `Parameter`, `ParameterCard`, `Coupling`, `VertexRule`, `LorentzStructure`, `Propagator`,
  `EvaluationRequest`, `EvaluatedValues`, `ModelError`.
- #link("reference/python/hepkit-ufo/")[`hep.ufo`] (`feynkit-ufo`): `UfoLoader`, `LoadedModel`,
  `UfoLoadDiagnostics`, `UfoLoadError`.
- #link("reference/python/hepkit-diagram/")[`hep.diagram`] (`feynkit-generator`, `feynkit-graph`):
  `Process`, `AmplitudeRequest`, `CrossSectionRequest`, `Loops`, `Orders`, `Range`, `Restrict`, `TopologyRules`, `Bridges`,
  `Veto`, `Cuts`, `Symmetrize`, `ParticleSelector`, `NumeratorOptions`, `Naming`, `Selection`,
  `Grouping`, `Run`, `CancellationToken`, `Stage`, `GenerationProgress`, `GenerationReport`,
  `Counts`, `DiagramSet`, `RoutedSet`, `FeynmanDiagramSet`, `FeynmanDiagram`, `Subgraph`,
  `DiagramVertex`, `DiagramEdge`, `LoopMomentumBasis`, `CutAmplitude`, `CutPartition`,
  `DiagramStyle`, `GenerationError`, `DiagramError`.
- #link("reference/python/hepkit-amplitude/")[`hep.amplitude`] (`feynkit-amplitude`): `Amplitude`,
  `SquaredAmplitude`, `AmplitudeLeg`, `AmplitudeOptions`, `AmplitudeError`.
- #link("reference/python/hepkit-kinematics/")[`hep.kinematics`] (`feynkit-kinematics`):
  `Kinematics`, `FourMomentum`, `ThreeMomentum`, `Helicity`, `Axis`, `Rotation`, `Boost`,
  `Wavefunction`, `Jet`, `JetAlgorithm`, `JetDefinition`, `ClusteringResult`, `KinematicsError`.
- #link("reference/python/hepkit-observables/")[`hep.observables`] (`feynkit-observables`):
  `ObservableAccumulator`, `ObservableBundle`, `ObservableEvent`, `ObservableSample`,
  `ObservableSnapshot`, `RebinningDescriptor`, `ObservableError` and related classes.
- #link("reference/python/hepkit-energy/")[`hep.energy`] (`feynkit-cff`): `CffRepresentation`,
  `CrossFreeFamily`, `LtdRepresentation`, `EnergySurface`, `OnShellEnergy`, `SurfaceFactor`,
  `CutPropagator`, `CffError` and the CFF and LTD report types.
- #link("reference/python/hepkit-integrals/")[`hep.integrals`] (`feynkit-graph`): `IntegralFamily`,
  `IntegralMapping`, `PropagatorMapping`, `IntegralFamilyError`.
- #link("reference/python/hepkit-tensor/")[`hep.tensor`] (`feynkit-tensor`): `TensorReducer`,
  `TensorReductionError`.
- `hep.oneloop`: optional OneLOop scalar master integrals, present when the host enables the
  native `oneloop` feature.

`hep.diagram.Bridges` and `hep.diagram.Classes` re-export the shared Linnet policies from
`symbolica.community.graph`, which also owns `RenderSettings`, `DiagramView` and the generation
views passed to request hooks. Expressions cross the boundary as Symbolica values.

Use the #link("quickstart/python/")[quickstart] for an installed host or the
#link("guides/community-host/")[community-host guide] when packaging the module. The Python
adapter does not publish a standalone wheel. Every exception derives from `hep.FeynkitError`;
the submodule exception classes keep model, generation, graph, amplitude, CFF, kinematics, and
tensor-reduction failures distinguishable.

== Standalone event analysis

`feynkit::observables` is a feature-gated facade over `feynkit-observables`.
`Event<Scalar>` uses canonical `FourMomentum<Scalar>` objects, PDG lists, complex weights,
and optional categorical metadata. `QuantityEvaluator` evaluates quantities without a
histogram. `EventProcessingRuntime` compiles `EventProcessingSettings` without GammaLoop
settings, a model, or an integrand. Supply jet PDGs explicitly or pass application-resolved
defaults through `from_settings_with_context`; process-specific histogram labels are optional.

Apply active global selectors with `process_event` while collecting events. Then call
`accumulate_sample` once with all retained groups from one independent draw and the complete
outer coefficient. Zero coefficients count as attempts without fills. Observable-specific
selectors still run during accumulation. Clustering caches are local to the evaluator call,
so deserialized events and events reused with different definitions require no preparation.
Quantities and weight multiplication retain the input scalar precision; histogram storage
and persisted numeric settings remain explicit binary64 boundaries.

For pre-weight decisions, create `runtime.event_classifier(&event)` and call
`classify(observable_name)` repeatedly. The borrowed context reuses prepared clustering and
global-selector results. Unknown names are errors; rejected events return `None`, distinct
from a selected event with no valid entries. Results preserve repeated entries and their
precision-generic complex weight modifiers, sorted by canonical bin position including flows.
Classification shares histogram-local selection, coordinate transforms and binning with
accumulation. Weighting and group-local mitigation take place when the draw is filled.
`classify_with_margin` returns the same entries with the event's dimensionless distances to every
applicable sharp selector bound and bin edge (`boundary_distances`), and their minimum (`margin`),
which vanishes linearly where the classification switches. Discrete bins have no such edges.
GammaLoop's native adapter forwards this context API: convert a diagnostic event once with
`to_observable_event`, then pass the converted event to its runtime's `event_classifier`.

Angular hemispheres use a `particle` quantity with `quantity = "CosTheta"`. Its optional
`beam_pdg` selects the first incoming particle with that PDG, irrespective of beam ordering;
without a matching incoming particle the quantity has no entries. Omitting `beam_pdg` keeps the
second incoming particle. PDGs match with their signs, and every matching outgoing particle
contributes an entry. Other quantities and computations reject `beam_pdg`. The cosine is
computed from momenta scaled by their largest component and clamped to $[-1, 1]$, so extreme
finite scales and rounding cannot leave the physical range. Continuous histograms are half-open,
`[x_min, x_max)`, unless `include_upper_edge = true` assigns a transformed coordinate equal to
`x_max` to the last bin. Discrete histograms reject the field. The retired `afb` quantity is
replaced by a two-bin histogram with full covariance:

```toml
[quantities.b_cos]
type = "particle"
pdgs = [5]
quantity = "CosTheta"
beam_pdg = 11

[observables.b_hemispheres]
quantity = "b_cos"
x_min = -1.0
x_max = 1.0
n_bins = 2
include_upper_edge = true
covariance = { type = "full" }
```

With $lambda = (-1, 1)$ over the backward and forward bins, $F - B = lambda^T mu$ has variance
$lambda^T Sigma lambda = "Var"(B) + "Var"(F) - 2 "Cov"(B, F)$, using
`HistogramSnapshot::variance` and `HistogramSnapshot::covariance`. Ratios such as
$A_"FB" = (F - B) / (F + B)$ follow from the same covariance by linear error propagation.

Smooth angular moments use `computation = "moments"` with a scalar `quantity` and a
`moments` basis: `monomial` and `legendre` take a `degree`, and `polynomials` takes explicit
coefficients in ascending powers. Each selected object fills discrete bin $i$ of a
`domain = { type = "moments" }` histogram with weight modifier $p_i(x)$, so classification
returns the same signed modifiers that accumulation multiplies by the event weight. The
single polynomial $1.5 cos theta$ gives the smooth forward-backward numerator, and the three
monomials $(1, c, c^2)$ give the helicity cross sections
$sigma_T = 5 M_2 - M_0$, $sigma_L = 2 M_0 - 5 M_2$ and $sigma_A = 2 M_1$ of
$(3/8)(1 + c^2) sigma_T + (3/4)(1 - c^2) sigma_L + (3/4) c sigma_A$. With full covariance one
histogram records their exact draw-level covariance:

```toml
[quantities.top_moments]
type = "particle"
pdgs = [6]
computation = "moments"
quantity = "CosTheta"
beam_pdg = 11
moments = { basis = "monomial", degree = 2 }

[quantities.top_afb]
type = "particle"
pdgs = [6]
computation = "moments"
quantity = "CosTheta"
beam_pdg = 11
moments = { basis = "polynomials", coefficients = [[0.0, 1.5]] }

[observables.top_moments]
quantity = "top_moments"
domain = { type = "moments" }
covariance = { type = "full" }
```

Moment quantities fill every moment of each object, so their histograms keep
`entry_selection = "all"` and selectors reject them. Fills of one draw are summed per bin across
cuts and groups at the widest precision of their events, with Neumaier compensation, and rounded to
binary64 once, so large cancelling bare and counterterm weights keep their small net.
`combine_same_draw` compensates the sum of its parts too, but each part was already rounded:
the fills $[2^53, 1]$ and $[-2^53]$ give one in a single draw and zero as two parts. Keep
cancelling fills in the same `prepare_sample` call.

*Behavior change for existing cards.* A positive finite `misbinning_max_normalized_distance`
now selects connected-cluster averaging. Previously a distance-only card selected opposite-sign
pairing. Read the card as a fresh run to use the new estimator. Omit the distance or set it
to zero for ordinary filling. Negative and nonfinite distances are errors. Remove the retired
`misbinning_mode` field, including null values.

```toml
misbinning_max_normalized_distance = 0.5
```

For each complete event group the worker sorts selected finite fills by their transformed
coordinate. Consecutive fills link when their gap is strictly less than the configured
distance in bin-width units. Links are transitive: the cutoff bounds the gap, not the
cluster diameter. All signs, zero weights, repeated bins and finite flow entries participate.
A zero cutoff disables links. Each entry in a non-singleton cluster receives the arithmetic
mean of the cluster's projected weights and fills its own original bin. For example, in unit-width bins run three cuts in one group at coordinates
`[0.75, 0.875, 1.125]` with weights `[10, 10, -17]`. At distance 0.5 their total is 3,
each entry receives 1, and the two bins receive `[2, 1]`. The former pairing estimator
produced `[6.5, -3.5]` for these cuts. Run the `clustered_cuts` Rust example to reproduce this.
This conserves the inclusive group weight up to floating-point rounding and may move weight
across a flow boundary. Clustering trades bin resolution for cancellation near edges.
Entry counts retain their original multiplicities; `mitigated_fill_count` counts entries in
non-singleton clusters and `mitigated_cluster_count` counts these clusters. Contributions
from all groups of one draw are combined before its covariance or variance is accumulated.

The former `local_smoothing` option has been removed. To switch an analysis that used it,
configure the desired mitigation rule and replay its draws. Smoothed checkpoints cannot
be restored as cluster-mitigated statistics. Direct histogram accumulators now take only
the covariance mode in `configure_statistics(mode)`.

=== Covariance and rebinning

Each observable accepts `covariance = { type = "none" | "full" | "banded" | "dyadic" }`.
`none` is the default. `banded` also requires `max_bin_distance`, measured in ascending
original-bin indices, not display order. `full` records all pairs including underflow and
overflow. `dyadic` records squared sums on an aligned binary hierarchy, with an incomplete
last block when the bin count is not a power of two; it is not a full covariance matrix.
All modes record marginal moments and the inclusive integral, with and without flows.
Uncertainties use mergeable centered moments rather than subtracting nearly equal
raw sums. Recorded integral moments include their own first moments, so signed
flow cancellations do not depend on a later reconstruction's summation order.
Untouched draws remain implicit zeros. Raw sums and squares remain available for
reporting and are checked against the centered state at ingestion.

`HistogramSnapshot.rebin(factor)`, `rebin_at(boundary_indices)`, and `rebin_to_edges(edges)`
return fresh analysis snapshots. They merge existing continuous bins, preserve the full
range, and never infer sub-bin information. Missing cross moments produce a typed error
rather than an independence assumption. Full recording supports arbitrary aligned
coarsening; banded recording supports groups whose required pairs are all available;
dyadic recording supports stored aligned blocks. Repeated coarsening retains the remaining
coverage instead of reinterpreting the original distance. The original grid size is retained
as provenance: matching output edges do not make differently mitigated source grids compatible.
Every mode can merge the entire
in-range histogram using its directly accumulated total moment. Discrete category grouping
is not yet supported. Derived snapshots cannot be restored as live accumulators.

`variance`, `covariance`, `integral`, and `integral_including_flows` expose uncertainties
of estimated sample means. Bin indices follow snapshot display order, with indices $B$
and $B+1$ representing the two flow bins. `statistical_status` separates marginal-error
availability, recording mode, estimator provenance, and rebinning history. It does not
certify convergence or absence of systematic bias. Insufficient or invalid moments are
not reported as trustworthy zero uncertainties; the legacy scalar `error` accessor
returns NaN when no valid uncertainty is available.

`ObservableSettings.estimate_memory(resolved_discrete_bins)` is an explicit, allocation-free
query for one definition. No estimate is computed or printed during ordinary accumulation.
The returned per-accumulator estimate excludes variable event buffers, labels, clustering,
allocator overhead, and spare capacity. Process-dependent discrete domains need a supplied
resolved bin count. Independently accumulated populations must still be combined as
independent estimates, not pooled as though they shared one sampling distribution.
Rust campaigns use `IndependentEstimateLayout` and `IndependentEstimateAccumulator`.
They retain normalized estimate covariances and integral variances, not a fictitious pooled
sample count. The previous Rust presentation-only `sum_independent_estimates` API has been
removed. Python retains that method and its existing bin-wise dictionary shape through a
binding-layer adapter; rebin each population before using that Python presentation result.

==== Mutable independent estimates

Construct a fixed layout with `IndependentEstimateLayout::from_snapshots`. Its union of
requested covariance and dyadic/range coverage is explicit; it does not change worker recording
policies. Observable names identify members, while titles and labels are presentation. Bound
snapshots additionally check resolved quantity, selector and clustering semantics. Unbound
snapshots cannot prove common physical meaning or units: the caller must assert them. Source
grid size and estimator provenance are retained, including the active cluster distance and any explicitly imported historical estimator.

`layout.contribution(snapshot, coefficient)` normalizes each population by its own sample count.
Means scale by the signed coefficient and estimate covariances by its square. An external
estimator, such as a sum of stratum estimates, can instead provide `NormalizedHistogram` values
through `contribution_from_estimates`; its vectors follow the layout's canonical ordering.
Discrete bin IDs, not display positions, define that ordering.

`layout.into_accumulator()` creates an empty aggregate. `add_contribution`, `remove_contribution`
and `replace_contribution` are checked and failure-atomic across the whole bundle. The exclusive
`prepare_update` guard supports application coordination without cloning the aggregate; dropping
it does not commit. The aggregate retains no per-child histogram collection. A campaign can
persist one inactive-child baseline, clone it once for publication, and add active children
sequentially. The application owns membership, exact old source/coefficient retention, retries,
independence assertions, revision fencing and transactional publication.

Each statistic retains contributor availability. Missing histograms and insufficient samples
are unknown, not measured zeros. Removing an unknown contribution can restore availability.
A zero coefficient has exactly zero numerical effect, without inventing source presence or
sample counts. An aggregate with no contributors reports absent estimates. Bin means, covariances,
integrals and fresh `rebin_at` results retain supported statistical information. The aggregate's
rebinning descriptor reflects currently available exact coverage. Unknown covariance never
silently becomes zero; adding target coverage later requires rebuilding from sources.

Compensated addition/subtraction records a conservative arithmetic roundoff bound, separately
from Monte Carlo uncertainty. Tiny negative variance residuals within that bound are treated as
zero; material inconsistency returns an error. Bounds exclude input rounding and conditioning
of raw moment centering. They do not promise bitwise inversion or arbitrarily long cancellation
churn. Inspect the bound, and rebuild sequentially when it is too large for the application.
Versioned aggregate checkpoints retain compensation and availability; unsupported versions error.
The crate cannot verify contribution membership from moments alone.

==== Explicit legacy import

`IndependentEstimateAccumulator::import_legacy_json(reader, &estimators)` imports the old
GammaLoop JSON bundle schema that has neither correlations nor centered moments. The file
convenience is `import_legacy_json_file`. Supply an exact-name map of `HistogramEstimator`
assertions: the old data cannot establish estimator provenance, quantity semantics or units.
This is an analysis-only migration, not implicit deserialization compatibility.
For an individual legacy histogram, wrap it as `{"histograms": {"chosen_name": histogram}}`
and use the same name in the estimator map.

The importer retains normalized bin/flow means, names, titles, phase, transform, canonical
coordinates and labels. Every variance, covariance and integral error is explicitly unavailable,
not zero, even if old raw square sums exist. Zero-sample means are also unavailable. Raw counters,
display flags and definitions are not retained. The existing independent-estimate availability,
serialization and checked combination APIs apply; the result cannot resume a raw accumulator.
Malformed geometry, counters and moments, mismatched provenance names, or current-format fields
are rejected. Current snapshot decoding remains strict: adding default correlation fields cannot
recover statistics that were never recorded.

==== Publication and raw updates

`ObservableSample::new` consumes already weighted, sorted bin contributions without a Serde
round trip. `ObservableSample::validate` checks them without allocations or moment formation;
single-input `combine_same_draw` is not a validation shortcut. Same-draw combination remains
necessary for actual fragments before squaring. Zero/empty contributions still count as draws.

`snapshot_view` serializes pending-inclusive raw statistics without copying bin or covariance
arrays. Full JSON agrees with owned snapshots. `selected_snapshot_view` visits only sorted,
requested names and is explicitly incomplete: it cannot serve as a recovery checkpoint.
`statistics_view` omits the definition and writes a versioned reference plus statistics.
Deserialize `ObservableStatisticsSnapshot` and call `restore(existing_definition)` to reuse the
validated shared definition without recompiling quantities or clustering. For non-human-readable
codecs use this statistics-only format, not flattened settings/definition JSON representations.
Borrowed views require synchronous serialization or application-owned immutable generations.

`EventProcessingRuntime.accumulator_view()` borrows committed receiving statistics when no
draws are pending. Otherwise its owned view includes both committed and pending data without
flushing or draining the worker. Worker `accumulator_view`, `snapshot_bundle`, and
`update_results` return checked results; numerical failures preserve pending and committed
statistics. Sparse conditional covariance reconstruction can return `RebuildRequired` when
inverse-mean cancellation loses necessary information. Rebuild from finer-grained or original
contributions, not the identical merged snapshot. Validation checks local moment feasibility,
not complete covariance-matrix positive semidefiniteness or finite-sample rank.
`HistogramAccumulatorState.approximate_weighted_median_position`
inspects the same positive-weight median as a snapshot, including pending values, without
allocating a snapshot. `examples/internal_pipeline_benchmark.rs` compares diagnostic raw
merges and repeated versus borrowed publication, excluding physics, filesystem and UI costs.

For a single live Rust histogram, `target.merge_in_place(&source)` borrows the source and
`target.drain_from(&mut source)` transfers all its statistics. A successful drain clears the
source for reuse. For a worker, `target.drain_pending_from(&mut worker)` transfers only pending
draws. Call `worker.update_results()?` to commit a worker's pending draws. Use
`worker.definition().worker()` for independent empty worker state. GammaLoop owns iteration numbers.
Snapshot and bundle merges borrow their sources. Bundle preflight checks every named layout
and all counters and moments before committing any histogram.

Use `histogram.variance(display_index)?.sqrt()` for a checked standard error. Flow indices
are B and B+1. When an external estimator explicitly pads a conditional population to a
larger count, `histogram.bin_moment(display_index)?` supplies its validated centered moment.

`prepare_merge_accumulator` and `prepare_merge_snapshot` pool independent raw draws with
bundle-atomic preflight, without copying the source histogram arrays. `merge_scaled_delta`
applies first/second-moment scaling but preserves counts; it copies only the sparse input delta.
`remove_delta` and `prepare_remove_delta` subtract original moments and additive diagnostics,
including pending state and empty attempts. Negative scaling is not subtraction. Raw removal
allows negative second-moment residuals only within 32 machine epsilons times the larger operand;
inconsistent remaining moments or count underflow error without mutation. Rebuild on precision loss.
None of these operations subtract maxima or top-k diagnostics.

Binary sample/delta `write_to` methods stream into caller-owned buffers or writers. A writer
failure can leave partial bytes but does not change statistical state. Compression and transport
framing outside this envelope belong to the application. `total_sample_count` and per-bin total
accessors include pending values without flushing. `pending_storage_usage` explicitly reports
moment payloads and dense spare capacity; sparse tree-node, allocator and event-scratch overhead
are excluded, and no memory estimate is printed automatically.

`examples/pipeline_benchmark.rs` separates construction, validation, accumulation, raw receiving,
normalization, independent add/remove, snapshot serialization and binary encoding. Its timings
exclude GammaBoard conversion, compression, database work, networking and browser costs.

The shared Python host exposes `ObservableEvent`, `ObservableQuantity`, `ObservableEntry`,
`ObservableAccumulator`, and `ObservableSnapshot` through `hep.observables`.
These adapters use the existing double-precision Python `FourMomentum` objects and accept
the Rust definition schemas as JSON. Raw snapshot JSON can be merged or restored without
loading a GammaLoop process. Definition, coefficient, and snapshot failures raise `ObservableError`.
`ObservableSnapshot` exposes named-histogram rebinning, covariance, integral, and statistical
status queries; `ObservableAccumulator.estimate_memory` accepts a single definition as JSON.

=== Sparse workers and receiving bundles

`ObservableBundleDefinition` compiles quantities, selectors, resolved histogram layouts, and
statistical policies once. `definition.histograms()` exposes the resolved metadata without
allocating bin statistics. Definitions can be serialized separately from accumulated results;
their fingerprint covers the resolved program and the versioned accumulation contract.

Create `definition.worker()` for each evaluation worker and `definition.accumulator()` for the
receiver. Workers share immutable definitions, keep sample-local scratch and sparse pending
moments initially, and do not eagerly allocate full covariance matrices. `EventProcessingRuntime` is the worker
owner; its existing serial convenience methods use the same statistical kernel.

```rust
use feynkit_observables::{
    EventGroupList, EventProcessingSettings, ObservableBundleDefinition,
    ObservableAccumulationError, ObservableSnapshotBundle,
};

fn accumulate_draws(
    settings: &EventProcessingSettings,
    draws: impl IntoIterator<Item = (EventGroupList<f64>, f64)>,
) -> Result<ObservableSnapshotBundle, ObservableAccumulationError> {
    let definition = ObservableBundleDefinition::new(settings)?;
    let mut receiver = definition.accumulator();
    let mut worker = definition.worker();

    for (event_groups, coefficient) in draws {
        worker.accumulate_sample(&event_groups, &coefficient)?;
    }
    receiver.merge_delta(&worker.take_delta())?;
    Ok(receiver.snapshot_bundle())
}
```

Global selectors still apply when collecting retained events. `prepare_sample` instead returns
one `ObservableSample` without updating worker statistics. Its sparse bins already include
the outer weight, group-local mitigation and complete-sample aggregation. Pass it to `receiver.accumulate_sample` or `worker.accumulate_contribution`, once,
without applying any of those transformations again.

`take_delta` moves only pending statistics into an `ObservableBatchDelta` and clears the batch.
It never resends committed checkpoints. Deltas carry one attempted-sample count, numeric
observable/bin identifiers, touched marginal and cross moments, dyadic node moments, inclusive
moments, and diagnostics. Empty or zero-weight draws still count. Zero weight sums do not
remove nonzero second moments or entry counters. Missing entries mean zero raw moments only
inside the declared recording policy, not zero centered covariance or known independence.
The wire payload is Serde-compatible, including binary codecs; full snapshots are not the
worker transport format.

Observable definitions, sample and delta transport, and statistics-only recovery use
protocol version 5. Restoring data is different from reading settings for a fresh run:
protocol 3 could bind that same distance to legacy-paired moments, and protocol 4 neither
recorded closed upper edges and the CosTheta beam nor rejected the retired AFB quantity.
Older definitions and deltas are rejected. Start fresh receivers and replay original draws
under the new definition. Never change a version or definition ID on already-mitigated data.
Campaign checkpoints and contributions use independent-estimate version 3, whose layouts
record `include_upper_edge`; recreate old campaign caches. The explicit
pre-correlation GammaLoop JSON importer retains historical estimator provenance for analysis.

Individual histogram accumulators and snapshots also support Serde/Bincode checkpoints,
including pending moments, covariance coverage, and estimator provenance. Their JSON metadata
keeps its tagged representation; binary checkpoints use enum discriminants instead.
Centered fields are required, and definition identities include the protocol version.
For raw continuous checkpoints, the live uniform grid determines the edges. Use the exact
endpoints for indices 0 and B and `(max - min) * (i / B) + min` in binary64 for each
interior edge. A snapshot with different edges cannot restore into that grid. Derived
analysis rebinnings may have nonuniform edges. Producers can use a fresh receiver snapshot
as the geometry template and avoid a second edge calculation.

Both worker reducers and receiving bundles validate definition identity, supported moment
indices, ordering, finite values, and counter/moment overflow before applying a batch. Workers
can merge deltas into a reduction tree. `pending_sample_count` and `pending_moment_count` let
the caller choose bounded flush intervals; long batches can become dense. Full recording
keeps conditional centered moments for jointly populated pairs, rather than expanding a
sparse draw to every configured partner. Full-population covariance is reconstructed from
those joint subsets and the marginal centered moments; omitted products do not imply
independence. This preserves up to quadratic pair work in the number of populated bins,
not the histogram's configured width. Dyadic
updates visit only ancestors of touched bins rather than scanning the complete hierarchy.

Pending storage adapts independently for marginal, cross, and dyadic moments. At 75% occupancy
of a family's configured slots it changes from a sorted map to indexed storage. Incoming dense
batches can select indexed storage before insertion. This is a bounded-memory CPU heuristic,
not a wire-size threshold: dense marginal bins never trigger an empty full-covariance matrix.
Promotion preserves zero-valued touched entries and reduction order. Draining resets storage
to sparse, and the output remains a sorted protocol-2 sparse delta. Promotion itself changes
neither the definition identity nor wire version. The worker never constructs full histogram
snapshots for this optimization.

Keep one receiving `ObservableAccumulatorBundle` alive in a pooled aggregator; merge deltas
into it and request snapshots only for reporting or checkpoints. Repeatedly cloning a snapshot,
restoring an accumulator and snapshotting it again adds work over the entire layout even when
the incoming batch touches one bin. If input-only validation is needed, Rust callers can use
`delta.validate(&definition)` without constructing a temporary worker. This checks the payload,
not arithmetic overflow against the receiver's accumulated state.

Rust callers coordinating numerical and observable results can use
`receiver.prepare_merge_delta(&delta)`: it validates once and returns a borrowed preparation.
Call `commit()` after the other checks succeed, or drop it to leave observables unchanged.
Exclusive access to the receiver prevents a stale validation result. GammaLoop's distributed
master uses this operation, avoiding its former preflight-plus-merge double validation.
This does not make external updates, retry handling, or storage transactions automatic.

==== Dense transport and pooled reduction

Returning full snapshots at high occupancy is not recommended: they repeat definitions,
labels and checkpoint state. A future adaptive wire format should instead encode the same
batch sufficient statistics as sparse entries or dense numeric arrays, independently per
moment family. Such a protocol extension is not implemented here; all current public payloads
remain sparse and require no negotiation changes.

Choose a wire representation from actual occupied entries and encoded bytes at flush time,
not solely from the nominal bin count or expected draws. In-memory element sizes are not the
binary-codec sizes: indices and counters use variable-length integers. For example, with
one-byte counters and three-byte bin indices, marginal records use about 21 bytes versus
18 bytes without the index, so a dense payload only wins above roughly 86% occupancy.
Centered cross-moment payloads carry more than a raw cross-product scalar. Compare the
actual encoded sizes for the current protocol instead of using an eight-byte-per-pair model.
Headers, masks, compression and actual counts change the crossover. A measured minimum saving should cover
conversion cost. The internal 75% storage threshold is deliberately a different policy.

Workers and intermediate reducers should negotiate the definition and supported wire version
once. Each reducer accepts either representation, accumulates into its local storage, then
chooses its outgoing representation independently: the union of many sparse worker batches
can be dense. The final receiver stays persistent. Keep exact batch identity, attempt counts,
iteration/stratum boundaries and deduplication outside either encoding. Never choose coverage
from observed zeros, infer pair occupancy from marginal occupancy, or change the user's
covariance policy to enable a smaller payload. Same-draw assembly still precedes moment formation.

The standalone `merge_benchmark` example compares receiver merges, the former double preflight,
worker reduction, full-snapshot merging, snapshot reconstruction, validation and binary transport
over four occupancy levels and all covariance modes. Build it with
`just build feynkit-observables --example merge_benchmark`. Its CSV timings are synthetic
warm-process microbenchmarks, not end-to-end distributed integration throughput; setup and
event evaluation are excluded. Full-snapshot merging is the current standalone implementation,
not a reconstruction of a historical GammaLoop binary. Both receiver paths perform checked
preflight before committing; their source materialization costs differ.

==== Draw identity and Python transport

The caller owns scheduling, transport, batch/retry identifiers, and separation of statistical
populations. A delta must be delivered exactly once. If multiple workers evaluate parts of
one correlated draw, call `definition.combine_same_draw(parts)` on their prepared contributions,
then accumulate that result once. This sums bin weights before squaring or forming cross moments;
each group's weights and mitigation have already been applied. Even an empty collection represents one
empty draw when accumulated. Inputs are validated without first squaring them, so individually
large, cancelling contributions do not prematurely overflow their second moments. Combination
fails if a bin sum, including its compensation, overflows binary64.

Each part must contain complete event groups. Clusters that straddle two parts cannot
be reconstructed from binned contributions. The caller establishes draw identity and prevents duplicates;
the method name is an explicit statistical operation, not automatic inference from graph IDs.
Independent draws instead use delta merging. Arbitrary batching does not promise bitwise equality.

The Python host exposes `ObservableSample`, `ObservableBatchDelta`, and `ObservableBundle`.
An `ObservableAccumulator` acts as a sparse worker: export `definition_json()`, prepare samples
or accumulate events, and call `take_delta()`. Instantiate `ObservableBundle(definition_json)`
on the receiving side. `ObservableAccumulator.from_definition_json` accepts definitions exported
by GammaLoop as well, without requiring GammaLoop in the standalone worker environment.
The explicit memory estimate describes fixed receiving storage; data-dependent worker scratch
and pending sparse moments are excluded.

`ObservableBatchDelta.to_bytes()` / `from_bytes()` and the corresponding `ObservableSample`
methods use one shared binary codec in Rust, FeynKit Python, and GammaLoop Python. The format
has a payload-kind/version header and a versioned statistical payload; wrong kinds, unsupported
versions, truncation, and trailing bytes are rejected. Definition identity and statistical
structure are validated on combination or accumulation. Send the compiled definition separately;
binary payloads do not contain it. JSON remains available for inspection.

```python
left = worker.prepare_sample(left_complete_groups, coefficient=weight)
right = worker.prepare_sample(right_complete_groups, coefficient=weight)
received = hep.observables.ObservableSample.from_bytes(right.to_bytes())
complete = worker.combine_same_draw([left, received])
worker.accumulate_contribution(complete)
receiver.merge_delta(hep.observables.ObservableBatchDelta.from_bytes(worker.take_delta().to_bytes()))
```

=== Known limitations and future work

The following is an implementation backlog, not a description of available APIs.

- Custom quantities or precomputed entries should enter the same compiled-definition and sparse
  sample pipeline. Low-level histogram filling already exists, but configured quantities currently
  come from a closed set. Extensions must preserve definition identity and worker validation.
- Initial histogram definitions should support explicit nonuniform bin edges. Also add discrete
  category grouping and bin-width-normalized density views; current rebinning only coarsens
  existing continuous bins.
- Derived analysis should support normalized distributions, ratios, efficiencies, and asymmetries
  with the necessary covariance propagation. Deterministic rescaling is not normalization by an
  estimated integral. Nonlinear error propagation must state its approximation and handle invalid
  or near-zero denominators explicitly; signed weights do not imply binomial counting statistics.
- Optional cross-observable covariance should cover explicitly requested pairs or blocks. Current
  `full` coverage is within one histogram, not across every observable in the bundle. An optional
  bin-to-total cross moment could support normalized-bin marginal errors with linear storage;
  it would not supply the full covariance of the normalized distribution.
- Python parity with the Rust mutable independent-estimate and borrowed-publication APIs is
  deferred. The Python `sum_independent_estimates` result retains only bin-wise estimates and errors.
- Numerical hardening should include cancellation and reduction-order stress tests, compensated
  sums, and investigation of sparse-compatible stable moment accumulation. Ordinary raw second
  moments can lose accuracy when centering nearly equal large numbers. Statistical availability
  does not certify numerical conditioning or Monte Carlo convergence.
- Later extensions include multidimensional histograms, profiles, and named weight variations.
  Reuse quantity evaluation and clustering for weight variations where their definitions permit it.

==== Pooling samples versus adding independent estimates

Identical bin definitions do not determine the statistical operation. Independent batches of
fully weighted draws estimating the same target can pool sample counts, weight sums, squared
sums, and recorded cross products. Different importance-sampling proposals alone do not imply
different targets.

Independently integrated additive components instead retain their separate sample counts: add
each component's mean and the variance of that mean. Their covariance matrices, where recorded,
also add. Pooling the raw counts would average the component contributions instead of summing
them. Graph groups are an example only when integrated separately with independent draws;
group identity itself does not imply independence. Groups evaluated at a shared Monte Carlo
point must be combined within that draw before moments are formed. A group randomly selected
with its inverse selection-probability weight can instead constitute a draw estimating the total.

=== Discover supported rebinnings

`HistogramSnapshot.rebinning_descriptor()` describes supported merges on the current grid.
Its Rust `check_boundaries` method and strict `rebin_at` share the same eligibility decision.
`uniform_factors()` discovers supported equal-size groups without constructing histograms.
Unsupported merged ranges produce `ObservableError::UnsupportedRebinning`; malformed boundaries
and unsupported histogram kinds remain definition errors. Direct unavailable covariance queries
still produce `MissingCovariance`.

The descriptor represents supported contiguous merge ranges using current bin-boundary indices. A complete
rebinning partitions the full range into supported ranges. Equivalently, boundaries are vertices
and each permitted merge is a forward transition; a path from zero to the bin count describes
one valid rebinning. Its canonical representation consists of a per-start contiguous end limit
and sorted, unique extra aggregate ranges, rather than exponentially many partitions.
A list of individually permitted boundary positions is insufficient because
validity depends on which boundaries are consecutive.

For an original continuous histogram:
- Full covariance permits every coarsening at existing edges.
- Banded distance `d` permits groups of at most `d + 1` consecutive bins, plus the complete
  in-range merge whose second moment is recorded separately.
- Dyadic recording permits stored aligned blocks, including clipped final blocks, and individual
  bins; arbitrary unions of those blocks require additional cross moments.
- No cross-bin recording permits the unchanged binning and the complete in-range merge.

The descriptor uses actual retained moment coverage, including aggregate and total
moments, not just the original covariance-mode setting. Repeated rebinning changes that coverage.
Missing covariance is never inferred from observed zeros. Flow bins remain unchanged and discrete
category grouping is reported as unsupported.

In FeynKit Python, obtain it with `snapshot.rebinning_descriptor(name)`; in GammaLoop Python,
use `histogram.rebinning_descriptor()`. Both expose `bin_count`, `supported`,
`contiguous_end_limits`, `aggregate_ranges`, `uniform_factors()`, `allows(boundaries)`,
`rejection_reason(boundaries)`, and `to_json()`. `rejection_reason` returns `None` for a supported
partition and a diagnostic otherwise. Bin coordinates on the source histogram provide physical
edges. Structural support is distinct from insufficient samples, invalid numerical moments,
and estimator bias; the descriptor does not certify those properties.

```python
options = snapshot.rebinning_descriptor("pt")
factors = options.uniform_factors()
boundaries = [0, options.bin_count]
if options.allows(boundaries):
    coarse = snapshot.rebin_at("pt", boundaries)
else:
    print(options.rejection_reason(boundaries))
```

== Three-dimensional energy representations

`diagram.integrate_energy(method="cff")` returns a `CffRepresentation`;
`diagram.integrate_energy(method="ltd")` returns a `LtdRepresentation`.
Both organize the result of symbolic loop-energy integration. The remaining
spatial loop momenta are still variables: constructing either result does not
perform the numerical integral or insert a diagram numerator, couplings or
graph weight.

`integrate_energy` is the only construction entry point. Its `method` argument
is required. The Python stub uses `Literal` overloads: a known method gives a
single concrete return type; a runtime choice annotated `Literal["cff", "ltd"]`
gives `CffRepresentation | LtdRepresentation`. Unknown methods raise
`ValueError`. CFF-specific `max_orientations`, `fixed_orientations`,
`contracted_edges` and `initial_state_edges` are keyword options on this same
method; supplying them for LTD raises `ValueError`.

```python
import symbolica.community.hepkit as hep

diagram = (
    hep.Model.phi3().process(["phi"], ["phi", "phi"])
    .generate_diagrams(
        loops=1,
        topology=hep.diagram.TopologyRules.one_pi(max_vertices=3),
    )
    .diagrams[0]
)
cff = diagram.integrate_energy(method="cff")
ltd = diagram.integrate_energy(method="ltd")

orientation = cff.orientations[0]
family = orientation.families[0]  # CrossFreeFamily: one denominator family
residue = ltd.residues[0]        # LtdResidue: one retained signed assignment
assert sum(r.to_expression() for r in ltd.residues) == ltd.to_expression()
```

Both results expose `diagram`, `surfaces`, `on_shell_energies`, `report`, and
`to_expression()`. Displaying a result opens its interactive explorer. Displaying
an orientation shows only its family sum and fixed energy-flow graph; a family
shows only its contribution and circlings. A residue shows its signed expression
and fixed cut assignment, with selectable surface pairs. These smaller displays
keep their graphs collapsed initially and do not navigate to sibling objects.
Surfaces, factors, pairs and on-shell energies have compact mathematical displays;
generation reports have matching statistics tables.
All inspection objects are read-only. CFF reports candidate/acyclic orientations,
unfolded terms and interned surfaces; LTD reports residues, distinct trees,
unfolded terms and interned surfaces. `len(cff)` counts unfolded denominator
products and `len(ltd)` counts retained signed residues.

=== Expressions and on-shell energies

Both `to_expression()` methods return the scalar energy integral as a rank-zero
`TensorExpression`, including
contour coefficients and on-shell factors for one $d q^0/(2 pi i)$ contour
closed below per loop. The spatial measure, numerator, couplings and graph
weights remain separate. CFF multiplies its denominator sum by
$product_(e in "uncontracted internal") (-1)/(2 E_e)$; LTD retains its native
residue coefficients and energy factors. There is no separate normalization flag.
Use the same explicit remaining measure for either result.

Orientations, families, residues, surfaces, factors and on-shell energies also
convert to `TensorExpression`. This subclass of Symbolica's `Expression` provides
the shared mathematical renderer and paged notebook output. Its own
`to_expression()` method returns an ordinary Symbolica expression when needed.
Tensor equality includes the ordered tensor interface: use `is_zero()` for a
zero test, or convert to an ordinary expression before comparing with raw
Symbolica expressions. Algebraic transformations that preserve the tensor
interface keep the richer display; inherited transformations may return a plain
`Expression`.

Surface expansion defaults to `True` and replaces result-local surface
placeholders with affine energy combinations. It leaves
`gammalooprs::OSE(edge_id)` symbolic. CFF and LTD use the same OSE symbol for the
same physical diagram edge. `rep.on_shell_energies` maps physical edge IDs to
`OnShellEnergy` objects: `symbol` returns OSE, and `to_expression()` returns the
positive square root of the routed spatial momentum squared plus the symbolic
mass squared. Routing uses `gammalooprs::K` and `gammalooprs::P`, indexed by
positions in `loop_momentum_basis.loop_edges` and `.external_edges`, with
`spenso::cind(1..3)` Cartesian components. OSE itself remains keyed by physical
edge ID. These definitions work directly with Symbolica replacement and
custom function evaluation:

```python
from symbolica import FunctionDefinition
energy_functions = [
    FunctionDefinition(e.symbol, [], e.to_expression())
    for e in cff.on_shell_energies.values()
]
```

Use those same definitions for either representation; choose coordinate and
parameter values through Symbolica. This keeps surface expansion separate from
square-root expansion. External energy components remain
`gammalooprs::Q(edge_id, spenso::cind(0))`. CFF retains external-edge energies,
while LTD applies the stored routing; impose the same external
momentum-conservation relations when comparing their expanded expressions.
The #link("guides/showcases/numerical-integration/")[numerical showcase] uses
these shared energies and verifies the scalar triangle identity exactly.

=== Structured inspection

`EnergySurface` exposes `kind` (`"E"` or `"H"`), `symbol`, `index`, exact signed
`energy_coefficients`, `external_shift`, `constant`, and `to_expression()`.
Coefficients are keyed by physical edge ID. Surface indices and symbols are local
to a representation, so equal indices in different results need not mean the same
surface. `vertices` records a CFF circling; LTD regions belong to occurrences on
a particular tree rather than a globally stored surface.

`orientation.families` contains `CrossFreeFamily` objects. Each family's
`factors` are `SurfaceFactor` objects carrying a stored `surface`, a relative
`sign` and a positive `power`. A factor's expression is the denominator
$("sign" dot "surface")^"power"$, before inversion. Family and orientation
expression conversions include their common energy prefactor, so summing the
families gives the orientation and summing orientations gives the representation.
Raised-surface grouping, pole coefficients and analytic residues remain available;
residues now use that same energy normalization by default.

A CFF orientation's `edge_signs` maps physical edge IDs to `+1` when the flow
agrees with the stored diagram arrow, `-1` when reversed, and `None` for an
undirected edge. These signs describe the orientation; a surface coefficient
also depends on the boundary crossing. `edge_orientations` supplies the same
directions as `"default"`, `"reversed"` or `"undirected"` strings.

An LTD residue exposes `tree_edges`, `cut_edges`, `pole_signs`, `energy_map` and
`surface_pairs`. Pole signs mean $q_e^0 = sigma_e E_e$ relative to the stored
momentum arrows. `energy_map` gives the resulting $q_e^0$ for each internal edge.
`surface_pairs[edge].minus` and `.plus` retain the factors $q_e^0-E_e$ and
$q_e^0+E_e$ respectively. Their occurrence signs are separate from the cut pole
signs. Pairs are reported for surviving uncut propagators; repeated propagators
can contribute several algebraic terms to one residue. Its `to_expression()`
retains the exact coefficients and multiplicities.

=== Routing, pole signs and surface pairs

For LTD, the ordered `diagram.loop_momentum_basis.loop_edges` supplies the
reference energy coordinates and integration order. Use
`diagram.with_loop_momentum_edges([...])` to construct a diagram with another
ordered basis before calling `integrate_energy(method="ltd")`. Reordering the reference
basis can change individual retained residues and their pole signs.

For a retained cut set $C$, write the routed internal energies as
$q^0 = S k^0 + p^0$, with $p^0$ the known external shifts. The native residue
algorithm selects a pole assignment $sigma_c$ from the successive lower
contours, then solves
$ k^0 = S_C^(-1) (sigma_C E_C - p_C^0). $
Here $sigma_C E_C$ means componentwise multiplication. Each uncut tree edge $e$
therefore has one routed energy
$ a_e = S_e S_C^(-1) (sigma_C E_C - p_C^0) + p_e^0 $
and the two denominator factors $a_e - E_e$ and $a_e + E_e$. The cut-energy
coefficients are fixed by the same pole assignment throughout that residue;
switching within a pair changes the tree-edge factor. For repeated propagators,
higher-order residues can produce several terms in one signed cut assignment.

After factoring out an overall sign, a surface with on-shell energy coefficients
of one sign is an E-surface; mixed signs give an H-surface. This is an algebraic
classification, not a guarantee of a real zero for the selected kinematics.
A shaded graph component helps read the boundary incidence. Choosing its
complement reverses all boundary signs and does not select the other factor of
the pair. Pole signs come from the residue calculation, not the shading choice.

=== Inspection and supported inputs

Both classes display automatically through `_display_()` in Marimo and
`_repr_html_()` in other HTML notebooks. The expression comes first; expand its
explorer to inspect the original graph with shared Linnet layout, shading and
zoom. Browser selections do not change the symbolic result.

- CFF: click an orientation arrowhead, select a family, and click a surface to
  inspect its circling. Shift-click combines surface regions.
- LTD: click a cut gap to navigate residues containing that cut, and click an
  uncut tree edge to switch its surface pair. Hover a cut to trace its sign
  through the reference routing. Parallel arrows show momentum orientation;
  gap chevrons show the pole direction relative to the shaded component.

CFF accepts orientation constraints, contractions and selected subgraphs. Its
`max_orientations` limit bounds candidate enumeration; constrained output need
not represent the full unconstrained sum. LTD currently accepts complete
ordinary diagrams, with scalar numerator one, and supports repeated propagators.
Partial subgraphs and auxiliary cut edges are rejected. Neither constructor
accepts an arbitrary energy-dependent numerator.

=== CFF coefficients and generalized cuts

`diagram.subgraph(selection).integrate_energy(method="cff")` constructs the selected region's CFF;
`integrate_energy(method="cff")` accepts the diagram or its `Subgraph` view.
`result.to_expression()` includes on-shell factors and expands surfaces by
default, using the same contour convention as LTD. Set `expand_surfaces=False`
to retain canonical surface placeholders. Numerators, projectors, spatial
measure and global weights remain separate.

`result.raised_surface_groups(edge_representatives)` identifies equivalent
surfaces after mapping repeated propagators to their representative edge.
`result.pole_coefficients(group)` returns coefficients in increasing pole order;
these are not yet analytic residues. `result.residue` additionally requires the
integration variable, its root, the surface in that variable, and the complete
remaining coefficient. Raised-surface groups belong to the result that
created them; passing a group to another result is rejected. EnergySurface
objects carry their own affine definitions and can be inspected independently.

```python
from symbolica import Expression
from symbolica.community.hepkit.energy import CutPropagator

q0 = Expression.symbol("q0")
cut = CutPropagator(q0, 2, power=3, normalization=1)
assert cut.apply(q0**2, q0) == -Expression.num(1) / 128
```

`CutPropagator` follows the generalized distributional cutting rules in
#link("https://arxiv.org/abs/2203.11038")[Local Unitarity, section 2.2].
Its default factor is $-2 pi i$ for a reciprocal propagator. The orientation
chooses the positive or negative energy root; the prescription specifies the
sign of the infinitesimal imaginary part. A raised cut differentiates both
the remaining integrand and the uncut energy factor before imposing the shell.
The energy-space symbol `Delta(n,x)` denotes the normalized divided-difference
distribution whose action is the derivative of order `n-1` divided by `(n-1)!`.
Route to an independent energy coordinate before calling `apply`.

]
