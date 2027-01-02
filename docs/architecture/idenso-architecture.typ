= Idenso implementation architecture

#quote(block: true)[
#strong[Status:] Current implementation architecture, audited against the Idenso source on
2026-10-18. This date records source review; qualification is recorded separately below.

This note covers the `idenso` Rust crate: representation-aware Symbolica transformations built
on Spenso's tensor syntax and network parser. It does not describe concrete tensor-component
evaluation, which belongs to Spenso and its tensor libraries.
]

== Boundaries

Idenso is an in-process symbolic identity layer. Its public modules divide responsibility as
follows:

- `representations` and `rep_symbols` define spin, bispinor, and color representations plus the
  namespaced Symbolica symbols used by patterns;
- `tensor` adapts a Symbolica expression plus an ordered Spenso structure into `SymbolicTensor`
  and `SymbolicNet`;
- `shorthands` owns chain, trace, dot-product, metric, and Schoonschip-style normalization;
- `dirac`, `color`, and `epsilon` own domain-specific identities and settings;
- typed collection, `IndexTooling`, and `cook` provide expression preparation, index hygiene,
  compact symbol encodings, and canonicalization;
- `display` owns the tensor display settings, the index alias tables and the notation that
  prints an expression with them, for every consumer that shows tensor indices;
- `spynso3` owns the unified Python facade, exposing Idenso algebra on `TensorExpression`.

Idenso always depends on Spenso with `symbolica`, as well as Linnet and Symbolica. It reuses
Spenso's representation tags, slot parser, tensor-network graph, and contraction scheduling;
it does not fork those abstractions. It has no FORM process, numerical backend, filesystem
workspace, network service, or database.

== Symbol and representation boundary

`initialize()` forces registration of Spenso's standard Lorentz-family representations,
Idenso's `SpinFundamental`, `Bispinor`, `ColorFundamental`, `ColorSextet`, and `ColorAdjoint`
types, their duals, and the metric, gamma, epsilon, and color symbols used by rewrite rules. The
crate-level Symbolica initializer performs the same registration when the community module is
loaded.

These representation types implement Spenso's `RepName` contract through
`SimpleRepresentation`: their Symbolica spelling, dual orientation, ordering, and tags become
the structural vocabulary recognized by Spenso parsing. Rewrite patterns rely on those tags and
namespaced symbols. A visually similar untagged function is therefore not automatically the
same tensor object.

Symbolica owns the atom data and its process-wide symbol registry. Idenso's lazily initialized
symbol sets borrow that registry; callers should initialize before parsing or applying rules and
must not treat printed names alone as a complete serialized registry.

== Core symbolic representation

Tensor metadata is authoritative after initial admission. Inferred raw Atom input containing
any `spenso::tensor`-tagged symbol is checked against
the tensor grammar, declared or inferred interface, placeholder scopes and index multiplicities
at that boundary. Tensor-free input is admitted as an opaque scalar with an empty
interface and no live bindings, including malformed tensor-free Spenso operator syntax.
The presence scan includes function heads, variables, exponents and scalar metadata;
other tags, namespaces and callbacks do not exclude scalar admission. Intrinsic normalization,
product readiness and algebra/rewrite guarantees remain separate lazy proofs.
Declared-interface intake and checked-result boundaries retain their existing strict validation.
Debug callback-contract assertions accept tensor-free results for an empty expected interface,
using the same opaque scalar policy as admission; tensor-containing results remain checked.
Ordinary typed algebra derives its result from admitted operands and carries
their structure and live private bindings. Release fast paths do not reconstruct or revalidate
the resulting Atom to recover facts already established by the operation. Symbolica normalization may erase
visible factors and retire their dead private bindings; only live bindings and the declared interface remain authoritative. Callbacks used by ordinary algebra
must preserve the admitted tensor meaning; arbitrary interface-changing transformations belong
at a checked raw-expression boundary.

Raw mutable access invalidates publication. Before further typed algebra,
callers must explicitly call `finish_parts`; algebra entry points reject
unpublished parts instead of re-admitting the payload.

`SymbolicTensor<S, E = Atom>` owns the tensor interface and symbolic payload:

- the structure `S`, defaulting to `OrderedStructure<LibraryRep, AbstractIndex>`;
- the symbolic payload `E`, normally an owned Symbolica `Atom`;
- `is_metric` and `is_composite`, retaining operation classification independently of the
  current Atom's outer syntax; these flags participate in equality and serialization,
  and are not interface certificates;
- cached live explicit-index bindings (`IndexBindings` / `OuterBindings`), classifying the
  current payload's public ports, flat private contractions, scoped private bindings,
  shadowed port bindings and outer bare slots. Multiplication freshens colliding live
  private bindings automatically while rejecting invalid public-port or bare-slot
  multiplicities (`> 2`);
- private admission, observation and completion facts (including deferred `private_owners`,
  regional `admitted_interfaces` and raw `leaf_interfaces`). Construction metadata travels
  with certified operations; payload-specific graphs, observations and completion facts are
  retained only when the operation justifies carrying them to its result.

Only live bindings participate in composition: a product or cancellation that erases a
contracted pair (for example normalizing to `1`, `0`, or a compact `dot`) retires that dead
binding rather than retaining phantom collision history. Addition exports its shared external
interface while each summand binds its internal pairs; a closed scalar power likewise owns its
internal scope. Logical structure separately retains orientation, axis order and the declared
shape of zero.

An exponent has its own scalar scope. Its closed contractions remain visible to
explicit-pair queries through nested powers without adding uses to the surrounding
product, and its chain placeholders cannot borrow an enclosing matrix scope. Open exponent ports
and invalid local multiplicities still fail admission; scalar metadata remains
opaque to observation.

The explicit ordered specialization implements `TensorStructure` and network contraction.
Structural methods delegate to the ordered slots, while permutations rewrite slot atoms and
introduce identity tensors when needed. Its `Contract` implementation multiplies the atoms and
merges their structures; domain-specific cleanup follows separately. `HasStructure` supports
structure types implementing `TensorStructure`, and mapping the structure retains the
expression and classification flags.
Fresh ordered-structure and scalar intake validate explicit-index multiplicities
at admission. The infallible `ScalarTensor::new_scalar` constructor
panics if its supplied scalar has invalid multiplicities.

The same symbolic tensor with `PartialStructure` retains canonical-to-logical layout and
occurrence-local unresolved ports. It owns positional composition, index substitution,
chain/trace assembly, and the fast interface inference used by Python. Unresolved ports remain
distinct under ordered multiplication, and a zero retains its declared shape. This replaces
the former Spynso `StructuredAtom`; Python bindings retain argument conversion, dispatch,
error translation, and presentation metadata. `PartialStructure` does not pretend to implement
the canonical-storage `TensorStructure` contract.

FeynKit retains this carrier through instantiated graph fragments, diagram
numerators, projectors, amplitudes and tensor-reduction results. GammaLoop uses
`SymbolicTensor<IndexedStructure>` for runtime graph fragments, numerator states,
UV sectors and shared numerator definitions. `IndexedStructure` is
`Canonicalized<OrderedStructure<LibraryRep, AbstractIndex>>`: it retains logical
axis order while requiring explicit public indices. Bare `OrderedStructure`
alone would discard the outer layout needed by ranked zeros and component axes.
Model recipes and genuinely scalar coefficients remain
Atoms. Borrowing `expression()` for
a scalar algorithm leaves the source interface available; rebuilding an unrelated
tensor from the returned Atom would lose that interface, regional facts
and reduction caches.
Mathematical equality alone cannot decide whether an old shared carrier may be
reused: `same_reduction_state` also compares its validation and completion state.

`try_into_indexed` checks an unvalidated carrier before converting its interface,
rejects unresolved public ports (including scoped open indices), and transfers
its payload, operation flags and proof handles without allocating indices or
re-sorting canonical slots. Closed scalar shorthand remains valid. New source
values use `infer_indexed`; declared indexed interfaces, including ranked zeros,
use `from_indexed_parts`. Both constructors retain the shared validation rules.
Strict admission also follows reversible cooked index payloads through the
existing cooking owner: an encoded Open or scoped Open cannot become an explicit
port merely by being stored as a Symbol. Only public index metadata is inspected;
opaque named labels and closed compact contractions retain their meaning.
Use receiver syntax for shared methods such as `tensor.try_mul(...)`.
Unqualified associated-call syntax can be ambiguous between the indexed and
partial specializations; static operations require the explicit structure type.

Indexed algebra methods reuse the existing Idenso engine. Consuming conversion
moves the payload, layout and proofs. A borrowed conversion to an owned partial
carrier copies the Atom's packed bytes as well as rank-sized metadata; Symbolica
Atoms are not shared handles. Checked-result publication instead borrows the
original Atom and proof cells through a private `BorrowedTensorParts` view, so
new validation facts update the source and the supplied result moves into its
carrier. Dummy reservation likewise borrows the payload and preserves logical
index order, including the order observable by named-index callbacks.
The generic payload parameter alone does not provide this borrowed engine API:
the existing carrier still owns its proof cells. The private view borrows both,
so observing a source does not update a detached copy of its validation cache.

The reduction planner accepts borrowed or owned input through one `Cow` core.
Validation and wildcard-label handling precede ownership acquisition. An indexed
adapter's owned projection moves into that core; a borrowed partial input is
copied only when a completed result or mutable plan needs ownership. This removes
the extra planner-entry payload copy without changing public method signatures
or identity rules. Completion-policy metadata is retained separately.
Indexed `multiply(self, right: Self)` consumes both operands and moves them into
the existing partial multiplication owner. This avoids copying an already owned
graph-fold accumulator and preserves the same product planning. Compatibility and
multiplicity checks use the operands' public ports and live outer bindings before Atom normalization;
the product receives the derived structure and incrementally propagated outer bindings without
result-payload admission. Callers clone only inputs whose owning graph, shared definition or
Cartesian product needs them again. The partial-interface multiplication method
retains its borrowed API. New products receive new result facts; input reduction
proofs are not certificates for their product. Collection, dimension/index
transforms, notation changes and adjunction still use an owned projection and
therefore copy their inputs. No conversion exports,
decodes or re-infers an admitted payload. Actual workload costs require separate
measurement; explicit indexing is an interface invariant, not a speed guarantee.
A result with unresolved public ports is rejected instead of materialized.
Native FeynKit export uses the standard indexed-to-partial `From` conversion to
transfer the same tensor and proofs into its more general interface. Coefficient
listing remains a partial-engine API because selected subexpressions can have
unresolved ports even when the complete input is scalar; independent diagnostic
oracles may use it without changing GammaLoop's runtime storage contract.

External declared interfaces enter through `from_declared_parts`, which checks
the payload against the logical slots once, rejecting a nonzero payload with an
unrelated declared interface. Bincode instead transports an admitted tensor:
it stores the payload, logical slots, operation flags, retained regional interfaces,
raw leaf ports and optional product-readiness fact. Decode remaps symbols and
checks metadata consistency, then restores admitted proofs without re-inferring the
payload. Future products reuse established readiness
instead of classifying the payload again. Planner graphs, observations and
reduction-completion caches are not serialized. Ranked zero and unresolved
logical axis order survive both boundaries.

Opening dot or chain notation and canonicalizing dummy names establishes new index identities.
Those materialization owners keep the established interface without re-inferring it or
rejecting a valid typed product because its normalized Atom has coalesced into a power.
Ordinary scalar algebra carries the established proofs directly.

The shared `feynkit_graph::NumeratorInterface` codec owns source admission and
export. Diagram DTOs and DOT use ordinary expression strings with optional
`num_interface`, `numerator_prefactor_interface` and `projector_interface`
metadata. The declaration preserves axes that cannot be recovered from source
text alone, especially ranked zero and unresolved logical order. Admission
validates the declaration; it is not a way to certify an arbitrary payload.
Ordinary source text remains unchanged when no metadata is needed. Whole-payload
decoding belongs at an explicit source or backend boundary. Graph transport
instead decodes individual encoded index names, computes their simultaneous
rename and uses the native checked tensor operation.

Canonical singleton `cind(n)` and `find(n)` markers select a concrete component,
so a rank-one leaf ending in one of these markers has a scalar interface. The
shared slot matcher validates a nonnegative integer component and its final
argument position; malformed markers, extra structural arguments and unrelated
functions with the same short name are rejected. This agrees with Spenso's
existing concrete-component interpretation without admitting arbitrary
zero-port vector syntax. The built-in basis vector `δ(cind(k), port)` is
an explicit exception for metadata: its first marker selects the basis component,
while its final argument is the sole tensor port. This does not admit a second
component marker on arbitrary rank-one functions.

Reduction and collection return the same symbolic tensor with a plain Atom
payload and ordered partial interface. Generated sums remain factorized inside
that expression; no alias registry or separate result wrapper is created.
Python returns `TensorExpression` for both scalar and open-tensor results.
`to_expression()` exposes the ordinary Symbolica Atom and `expand()` explicitly
distributes it. The optional aliased implementation and its measurements are
preserved separately in an unpublished local snapshot.

`TensorRule` owns a Symbolica pattern, RHS, conditions and matching settings.
Wildcard closure and eligible literal RHS interfaces are checked once. A rule
whose wildcard bindings determine the tensor shape still checks each distinct
instantiated RHS and each actual target; equal bindings can match alternatives
with different interfaces. Matcher state and callback caches belong to one
application, so a reusable rule does not retain source views or suppress
callbacks across calls. A zero-sized RHS cache preserves per-match callbacks.

Factorized metric/vector contraction is owned by
`SymbolicTensor<PartialStructure>::contract`. It uses the existing component
reducer: only one selected factor contributes alternatives at a time, while
remaining factors carry occurrence-local port overrides. Equal remaining states
share a coefficient. Scalar
spectators, disconnected components and foreign sectors remain factorized.
The projection `Π` between subspaces (`ETS.proj`) is a pairing head like the metric:
contraction, prerequisite seeding and kernel observation treat both alike, and a projection
with two ports external to its domain is terminal.
The current state key retains original factor identity and port bindings, so it
can under-merge different bindings that normalize to equal factors. This is a
performance limitation, not an algebraic equivalence assumption.

Contraction, rule application and polynomial materialization are separate
operations. `TensorExpression.expand()` explicitly materializes arithmetic
sums and products while preserving the checked external tensor interface.
When distributing a sum or positive integer power separates conflicting internal
contractions with temporary dummies (`idenso::temp_k`), `SymbolicTensor::expanded`
compacts any surviving temporary dummy back to its original label or the earliest
non-colliding temporary slot in `temp`-erased factor-skeleton order before
normalizing the sum, so cross-terms from independent product orders combine and
cancel without invoking graph canonicalization.
User normalization callbacks must preserve free indices. Metadata-authoritative
fast paths trust this contract in release builds and check it with debug
assertions; intrinsic normalization skips this observation. Diagnostics name
the operation and source head/payload without replaying callbacks. Zero retains
its nominal rank. Paths which already validate callback output in release keep
returning typed errors, including `with_identity_result`, positional composition
and callback-sensitive unresolved expansion. Debug checks never preempt those
validators. Kernel observations avoid re-inferring known interfaces solely
because a trusted transformation returned.

Function-library wrapping projects the stored interface, including ranked zeros,
rather than recovering it from the source payload. Explicit encoded open indices
retain their owner/axis identities during observation. Generic index projection
matches admitted keys against existing slots without rebuilding index atoms.
Wrapping and negation give entirely named partial/indexed results canonical
free-slot order, while positional and materialized-open interfaces retain their
logical bindings. Named leaf argument order remains unchanged.

Frontier growth is bounded before processing the next factor. The current guard
counts generated alternatives and estimates state bytes; it is not a
strict heap cap on coefficient buffers. If the guard fires, the result retains
exact pending factors, and its internal completion flag remains false. It must
not be certified as fully contracted. Callback-sensitive inputs continue through
the same contractor. A normalizer that turns a free `T(b)` into a scalar
violates the contract and remains a typed-error rejection on checked paths.

Source-attached algebra preserves established interfaces and construction metadata when its
operation owns the invariant. Attaching unrelated raw parts does not establish that invariant:
inference can retain raw repeated ports until `from_produced_parts` merges their explicit
contractions. This intermediate boundary also lets bindings discard stored-data identity when
a declaration becomes a contraction, even if its input and final result have the same rank.
Arbitrary expression replacement and existing callback-sensitive identity
finishers check the actual output in release builds. Metadata-authoritative
fast paths carry metadata and check free-index preservation only in debug builds. That boundary
observes existing ports without temporary index materialization or callback replay;
constructor inference retains its materialization semantics within the same inference owner.
The public `InterfaceInference::replacement_interface` exposes this observation to
adapters. It preserves encoded open owners and logical axis identities while
leaving scalar metadata opaque. A closed interface is not a certificate of
commuting algebra, and observing a bare exact zero cannot recover a typed zero's
carried layout; callers must retain that interface separately.
Index substitution distinguishes graph storage identities from logical unresolved
ports, checks every sum branch, and retains necessary multiplicity checks. Unchanged branches
are borrowed; changed exact sums and products use bulk construction when callback ordering
permits it.

Fully explicit external ports can be compared by their complete slot identities
when normalized factor order changes. This retains the source logical layout
without treating syntax order as axis order. Representation, dimension,
variance, index identity and multiplicity must all agree. Anonymous axes retain
their stricter ordered correspondence: equal rank or equal representations alone
do not justify swapping them. The checked-expression fallback collects tensor
witnesses while leaving unstructured scalar weights opaque, just as ordinary
product inference does. Its final scope and multiplicity validation still runs.
The special affine rank-one rewrite requires a uniquely identified changed
factor with the remaining tensor witnesses fixed.

Before power and interface admission, the existing dot normalizer lowers
nested rank-one notation such as `δ(cind(0),p(mink(d)))` to
`g(δ(cind(0),mink(d)),p(mink(d)))`, retaining the symbolic dimension.
The same contraction accepts scalar-weighted vector sums when the existing
materializer certifies one compatible compact axis and a scalar coefficient.
It retains the summed operand and its scalar spectators without distributing them.
This admission pass leaves explicit metrics, dots, indexed contractions and
scalar payloads unchanged. Callback-sensitive ancestors and metadata remain
on the existing checked path. The native fixed-component delta shares the
intrinsic-normalizer classification used by metric, projection (`Π`), slice, dot and dual
notation:
its normalizer only compares literal components. Descendants are still checked
for callbacks; this classification is not an interface certificate. Full admission
validates the normalized expression before publishing it.

Closed gamma traces emit factored local identities into the tensor expression.
Four-dimensional short-word and symbolic-dimensional recurrence rules
share that result owner. The interface proof checks dimensions, surviving ports,
unresolved identities and normalization behavior. Callback-sensitive output is
validated rather than inheriting the original interface blindly. Neither trace
simplification nor its surrounding scheduler expands the full result.

Exact scalar weights in Dirac words are extracted without distributing their
products. A weighted sum of ordinary slashed vectors enters the same trace
recurrence as one vector argument; it does not generate a Cartesian product of
matrix words. Explicit-index matrix sums remain outside that rule. Weighted
compact metrics and dots share complete-interface admission before bilinear
normalization. Uncontracted mixed physical `gamma0` traces require explicit
four-dimensional spin and Lorentz representations; formal dimensions and
disabled trace evaluation retain their words. A repeated abstract Lorentz
index around `gamma0` has the separate dimension-generic Clifford contraction
`gamma_mu gamma0 gamma^mu = (2-d) gamma0` in physical four-component spinor
space. Open words and enabled traces share this pair-contraction owner. Fixed
components, compact slashes, distinct or incompatible ports, and formal spin
dimensions do not enter that summed-index rule.

Uniformly reversed closed gamma and gamma5 words use the trace transpose
identity before entering those same kernels: reverse the factor order and
restore forward endpoints. The normalization remains local to the trace, so
surrounding callbacks observe the evaluated result in the same pass. Mixed
orientations and open chains remain opaque to that trace-transpose identity,
and gamma5 retains its existing four-dimensional restrictions.
An adjacent pair of ordinary gamma matrices with identical vector arguments
may also have both endpoint orders reversed: its product is the transpose of
the ordinary equal-argument product and has the same metric coefficient.
This local contraction preserves the original spin representation, including
formal spin dimensions, and never treats a mixed-orientation pair as equal.
The same local owner handles equal abstract-index gammas on either side of
physical `gamma0` in a four-dimensional spin representation. Since `gamma0`
is symmetric, transposing the contracted sandwich preserves `(2-D)*gamma0`;
an extra neighboring `gamma0` gives `(2-D)` times the spin metric. The summed
Lorentz dimension remains formal. Fixed/vector arguments, mixed orientations,
incompatible representations and generic spin dimensions keep their existing
rules, and the global parser still leaves reversed open words opaque.

Fixed components of the physical Minkowski basis have a separate local rule.
Their metric contractions use the physical signature while retaining the
symbolic Lorentz dimension. In a four-dimensional spinor representation, a
slash of the temporal basis vector becomes `gamma0`, and `gamma0` anticommutes
with each fixed physical spatial slash. These identities preserve ordered
spinor multiplication and do not set the Lorentz dimension to four. Formal
spin dimensions and unsupported component representations retain their word.

Analytic UV admissibility is separate from general index-pair observation.
A gamma matrix projected onto a validated fixed physical basis vector does not
require an unresolved D-dimensional tensor reduction. The analytic boundary
excludes only recognized physical Minkowski selector leaves (coordinates zero
through three), using borrowed component and representation bounds; it leaves
scalar D and epsilon dependence untouched. Its per-leaf predicate distinguishes
valid selectors from unchecked uses of the same delta head. The query first
requires the original unfiltered admitted index metadata; excluding a leaf cannot
hide a malformed source. Filtered discovery uses a separate fresh cache. General pair
observation still counts these connections when no exclusion is requested, and
unknown/out-of-range selectors and genuine summed Lorentz contractions remain
visible. The borrowed bounds query neither invokes normalization callbacks nor
materializes indices; the compact-vector recognizer keeps its existing grammar.

`map_representation_dimensions` maps representation dimensions in the payload,
logical interface and retained scoped index usage, including ports carried only
by a ranked zero and indices absent after cancellation. Its callback receives
the representation kind and the native slot dimension, and its result is read
natively: algebraic results become `Dimension::Expr` and slice results
`Dimension::Slice`. It does not substitute unrelated scalar
coefficients. `with_lorentz_dimension` delegates to this owner for its
physical-four-dimensional Lorentz replacement. Newly coincident compatible
explicit ports contract; invalid dimensions, incompatible internal pairs and
excess occurrences fail. The operation derives its result metadata from the
mapped source metadata without admitting the rebuilt Atom again. Normalizers
triggered while rebuilding must preserve that mapped tensor meaning. This
operation does not provide component tables for a new formal dimension.

`rename_symbols` applies an injective simultaneous map to the native payload,
logical interface and retained scoped index usage, including symbols inside
native composite dimensions and labels absent from the simplified payload.
Swaps are allowed; collisions
with existing targets that are not themselves renamed are rejected. Mapped
metadata establishes the result's interface and index roles; normalizers
triggered while rebuilding must preserve that mapped tensor meaning.

The native `dirac_adjoint(preserve_indices)` shares preparation and cleanup with
the raw expression operation while retaining the tensor carrier. It dualizes
the external slots and preserves their logical order. Anonymous axes first
become explicit fresh indices through `materialized()`, including for ranked
zero, so their identity survives adjunction. The option retains the historical
boundary-endpoint transpose convention; it does not relax interface validation.
Spinor words receive the required gamma-zero construction and cleanup. Pure
scalar and color expressions retain the existing conjugation semantics. The
typed operation uses `AbstractIndex` directly without a whole-payload
decode-and-reinfer round trip.

`SymbolicNet<Aind>` is a Spenso `Network` whose local tensors are `SymbolicTensor`, whose scalars
are Symbolica atoms, and whose function keys are Symbolica symbols. `SymbolicNetParse` forces
Spenso's `ContainsReps` tensor filter, so representation-bearing functions can become tensor
leaves even without a separate tensor tag. `SymbolicNetExt::simple_execute` uses sequential
Spenso execution and reconstructs the final atom from zero, one, or the result tensor.
Native symbolic consumers can select `AbstractIndex` directly. A legacy index
type is not needed merely to materialize compact notation for a structural
check; decoding and recooking can otherwise introduce collisions between
generated dummies and encoded source names.

The owned network remains the boundary for concrete component execution and
structural consumers which need owned tensors. Symbolic contraction instead
reads Spenso's borrowed operation graph. Public tensor transformations return
the shared typed tensor; raw `Atom` utilities are
explicit lower-level boundaries.

The consuming `SymbolicTensor<PartialStructure>::into_network` specialization
hands off to the existing Spenso component parser. It validates the retained
interface, materializes unresolved ports, and releases its own planning-cache
references before parsing components. Other shared owners can still retain the
same caches. The optional configuration must select reversible index-payload
capture (`CookSourceFilter::IndexPayload`). Representation dimensions are never
cooked: Spenso parses composite dimensions (`Dimension::Expr`, such as
`Nc^2 - 1` or `4 - 2*eps`) and subspace slices (`Dimension::Slice`, such as
`slice(d, 0, 4)`) natively in slot syntax. Actual representation dimensions must be
specialized through the checked dimension owner before finite component
execution. A symbolic dimension does not provide a component table.
This handoff still parses and materializes component tensors. The result includes
`CanonicalLayout`, which downstream code must use
for component coordinates and shadow axes; matching only the port multiset does
not preserve logical axis order. A ranked zero becomes an empty sparse tensor
with its original ports. Concrete components and contraction execution remain
Spenso responsibilities.

With the `IndexPayload` source filter, cooking and inverse restoration
treat Scalar-tagged function containers as opaque metadata. Their nested labels
remain literal, preserving the metadata passed to enclosing
normalization callbacks. Index cooking rewrites only non-native function-valued
index payloads of explicit slots; native `AbstractIndex` forms, fixed components
such as `cind(0)`, which are not summed indices, and every slot dimension,
including composite and slice dimensions, are left unchanged.
`AnyFunction` selection retains its broader traversal and inverse-decoding
behavior.

The indexed `into_network` entry point consumes the same retained carrier and
uses this handoff with an already explicit public interface. Its logical layout,
ranked-zero handling and index-decoding checks are unchanged.

The Atom-like API distinguishes raw replacement from source-attached operations.
Symbolica seals `AtomCore`, preventing a downstream implementation on this
carrier. `with_checked_expression` checks an arbitrary replacement against the
retained interface; `with_transformed_expression` infers an arbitrary transformed
interface. Both are admission boundaries, including for scalar outputs.
`with_rewritten_expression` retains its checked path for callback-sensitive
identity results. Component realization also checks its retained interface at
the network boundary.
`replace` accepts a `TensorRule` whose actual matched interfaces and index bounds
are checked locally. Addition, multiplication and powers use fallible tensor
operations: they check operand metadata and derive result metadata before payload
normalization. `with_algebra_result` and certified identity finishers instead
require the producer's source-attached algebraic invariant. They carry the admitted
structure and proofs when that invariant applies; they do not
certify unrelated replacement Atoms. Producer-certified simultaneous index
relabeling checks injectivity across all live explicit indices (public ports and
live written slots).
There is no typed Taylor-series or general derivative API yet, so GammaLoop
restores scalar-engine results against the retained interface. `expand_dots`
returns the tensor carrier, preserving untouched open ports while checking
transformations that could change them.

An identity dimension mapping retains completed reductions and cached
observations when the admitted payload and logical layout remain unchanged.
Mapping requires published input before invoking the mapper. Raw or mutated parts
must first pass explicit `finish_parts` admission.
The color-construction macros have a separate syntax trap: a bare `object.field`
is representation-pattern shorthand. Literal chain placeholder symbols must use
`Atom::var`, rather than that field shorthand.

The typed coefficient collector is not a drop-in replacement for every scalar
parser. GammaLoop's rational UV shell must keep positive-power numerator blocks
such as `(den + x)^5` factorized while extracting inverse denominator factors.
Its existing scalar parser still uses temporary Atoms and intermediate
inference; `FourDTerm::from_tensor` checks each completed numerator against the
original carrier to restore its logical interface. That residual conversion is
an API limitation, not a claim that all tensor work now avoids parsing.

Because slot dimensions are native, consumers of retained tensors read them
directly: a reducer compares the slot dimension with its own, and a
scalar-ratio validator sees `Nc^2 - 1` as an ordinary scalar after all tensor
factors cancel. Neither use requires decoding the tensor.

Exact compact vector selectors have their own authored-source boundary. FeynKit's
`with_integrated_vector` and `with_external_vector` admit each small selector once
through the shared source codec and return a fallible result. The retained
numerator goes directly to `reduce`, and selectors match it by exact Atom
equality, composite dimensions included. Graph reduction promotes source
Lorentz dimensions through `map_representation_dimensions`, retaining ordered
ports and ranked zero, while projector coefficients use the supplied scalar
dimension. This selector admission is distinct from numerator re-inference and
from a finite component-execution boundary.

== Rewrite families and execution flow

`contract(ContractSettings)` and `simplify_algebra(AlgebraSettings)` lower into one
domain scheduler. Their settings are independent: structural permissions and
connection filters belong to contraction, while identity families, conventions
and algebraic output forms belong to algebra reduction. An enabled identity
authorizes its required contractions without enabling unrelated identities.
`AlgebraContraction` selects additional structural work: `Fully` (the default),
`Dots`, `Minimal`, a `Selected` representation list, or `None`. Enabled identities
still authorize their own prerequisites. `Minimal` and `ContractSettings.expand = false`
retain independent sum alternatives while allowing existing-branch substitutions;
they do not suppress distribution required by an enabled identity. Exact generated
coefficients are collected by default, independently of expanding unrelated input sums.
Opt-in `collect_factors` applies Symbolica's `collect_factors` once to the finished
result of the outer reduction. Collection moves a factor common to every term of a
sum into the enclosing product, so a closed pair of that sum which an enclosing
factor also writes first takes a fresh dummy, the same in every term, and
tensor-bearing powers stay whole rather than raising each base factor. They are
held by placeholder functions whose head has no registered callback, and function
arguments stay opaque, as in Symbolica's collector, so no placeholder reruns a
normalization callback. The result is validated and published as expansion
publishes its separated scopes.
Intermediate passes, isolated BMHV words and typed scalar power payloads keep the
uncollected form, so the scheduler's identity and contraction work is unchanged;
the completion record is attached to the collected result. On every twentieth
graph of the four-loop gluon propagator showcase (249 graphs, `contract="dots"`,
measured 2026-12-26 on a loaded host), final collection added about 6% to the
summed reduction time and removed 8% of the printed output. Collecting after
every intermediate pass instead added about 21%, and its forms differed from
collecting the finished result.
Both settings types have an optional `max_passes`; `None` is unlimited. Completion
is relative to the requested policy.

Each family retains its internal kernel:

- `IndexTooling` parses enough structure to canonicalize tensor indices, list dangling slots,
  wrap all indices or only dummies, and form adjoints;
- Typed `collect` and `coefficient_list` use the shared graph/tape owner to retain selected
  representation sectors while keeping unrelated coefficients factored. Their
  representation filter parses written direct ports through `SlotMatcher`,
  including dual wrappers on explicit and compact representations. Fixed
  component selectors retain their selected tensor interfaces; ordinary opaque
  `F(Q(...))` calls, `pure_scalar` and `bracket` keep their existing boundaries;
- the shared component contractor and internal chain/dot normalization own metric
  contraction, compact scalar products, open chains and closed traces;
- the Dirac pass collects bispinor chains and applies dimension-gated Clifford, trace,
  projector, gamma5, and optional four-dimensional epsilon rules; the opt-in BMHV scheme
  (`GammaScheme::Bmhv(BmhvSpaces::new(d, dh)?)`, module `dirac::bmhv`), whose barred and hatted
  slots are the Spenso slices `mink(slice(d, 0, 4))` and `mink(slice(d, 4, dh))` of the full
  `mink(d)` (a native `mink(4)` or `mink(dh)` is outside the scheme) and whose free full indices
  are embedded through Spenso's projection `Π` (`ETS.proj`), adds two hooks: in the
  Dirac pass, chains and traces first pass through `BmhvSpaces::normalize_word`
  (`dirac/simplify/bmhv_words.rs`) to split full gammas into barred/hatted subspaces, order
  letters, and factorise traces. The shared planner schedules the BMHV tensor rules before
  generic contraction can consume a full Dirac word. Each change consumes the same pass budget
  as other reductions. The rules evaluate pure-full traces in `4 + dh` via `split_full_word`
  and `full_cycles` when trace evaluation is enabled, contract embeddings, and project the
  Levi-Civita tensor when epsilon identities are enabled. When an embedding and a partner that
  exports its full slot meet across a nested sum, only the factors of such pairs are
  distributed. Each distributed sum keeps its private pairs apart under fresh dummies, from the
  other distributed sums and from every slot of the spectators, and each fresh dummy keeps the
  producer owner of the pair it renames and the raw ports of the leaf it rebuilds. The two
  copies of a raised rewritten base rename their pairs into the same record, so the square of
  a distributed sum keeps both. A pair that a summand closes under the name of the slot, or a
  bare scalar slot, is no partner; other factors, such as a scalar color sum, stay spectators.
  `BmhvSpaces::physical_projection`,
  `BmhvSpaces::declare_four_dimensional`, and `BmhvSpaces::embed_in_full_space` are separate
  explicit operations;
- `ColorSimplifier` collects fundamental color lines, closes traces, applies generator,
  structure-constant, Fierz, and Casimir rules, prunes antisymmetric zero terms, and iterates to a
  fixed point;
- the epsilon kernel owns epsilon contractions and reductions; `AlgebraSettings::epsilon_convention`
  (`EpsilonConvention`) selects the four-dimensional Minkowski Levi-Civita normalization
  (`ImaginaryMinus` default, `ImaginaryPlus`, `RealPlus`, `RealMinus`) consistently across
  Dirac, Larin, BMHV, and epsilon passes while keeping Euclidean and colour epsilons at `+det g`;
- `Cookable` replaces selected functions or representation-index payloads with compact symbols,
  either as readable flattened names or reversible Symbolica `UserData::Atom` encodings.
  Repeated representation-index payloads share one cooked symbol within an expression,
  preserving their identity across tensor ports and leaving unselected spectators alone.

Under NDR, the Dirac pass moves chiral factors along an open word using
anticommutation in its Lorentz dimension. The same chiral-letter multiplication
rules combine projectors and gamma fives. The ordinary trace path can reduce an
even pair while retaining a dimensionally ambiguous odd axial trace.

For Larin, the constructors retain the operator type and dimension in a matrix
leaf through composition. Lowering each occurrence allocates fresh dummy
indices. An axial current introduces three gamma matrices contracted with an
epsilon tensor in the caller's Lorentz dimension. The pseudoscalar uses four.
Raw gamma-five words can be lowered when their matrices determine one Lorentz
dimension. The Dirac and epsilon rules then reduce the explicit operators.
The algebra does not attach a perturbative finite renormalization to an operator.
#link("https://arxiv.org/abs/hep-ph/9302240")[Larin, equations 2–9.]

For the Körner–Kreimer–Schilcher (KKS) prescription, fermion-line closure preserves
the reading cut through the non-cyclic container `trace(rep, ordered(factors...))`
(`shadowing::trace_ordered`, `SymbolicTensor::trace_ordered`, or
`SymbolicTensor::trace_ports_ordered`), rather than the cyclic `trace(rep, cyclic(factors...))`
which identifies rotations. Because `spenso::ordered` carries no symmetry attributes,
canonicalization and symbolic composition preserve the reading point while keeping the
trace algebraic inside sums and products. Under `GammaScheme::Kks`, `simplify_algebra`
dispatches ordered traces to `KksTrace::evaluate_with_epsilon_convention` at position zero
(which moves gamma five to the reading cut and projects its odd part onto the physical
four-form), while leaving cyclic odd-axial traces unevaluated. A caller implementing an
average can combine ordered traces directly before calling `simplify_algebra`.
#link("https://arxiv.org/abs/hep-ph/9401354")[Kreimer, section 2 and appendix C.]

Collection gives parser-lowered power arms independent internal labels in both
monomial and factored modes before tape coalescence. Public boundary labels still
connect across arms, and emitted subgraphs retain their admitted regional interfaces. A
coalesced scalar power keeps its dummy scope local; a non-scalar power repeats
its public-port multiplicity checks and rejects excess multiplicities. In monomial mode,
when distributing a selected composite factor would place a closed internal
dummy into a sibling factor's row, collection freshens only those colliding
closed labels—carrying raw leaf ports through the renamed factor and keeping
unopened sums and closed powers private—and defers only when freshening would
rebuild a function head with a non-intrinsic normalizer.

When collection opens an intrinsic sum of at least 1 MiB, it builds and releases
one summand graph at a time. The summands share the admitted leaf ports and
dummy allocator. Each summand must have the same external ports as the first,
including when an earlier summand has already exceeded the tape budget.

Color-only algebra reduces complete selected products. Intermediate collector
frontiers do not choose identities: generated terms need the whole selected
product for dummy-index canonicalization and exact cancellation. Each completed
row first contracts prerequisite paths incident to enabled color seeds, with
the planner's seed policy and status rule. Metrics are prerequisites, not
identity seeds, but remain color algebra: closed delta loops, delta chains and
foreign tensors joined by a delta are rows of their own. With trace evaluation
disabled, a symmetric trace seeds no prerequisite contraction; its row still
applies invariant identities that need no trace, and a changed row may absorb
the trace's own metric. Selected sums stay whole rows. The kernel distributes
them and renames the summand dummies another factor spells, so
`f(p,q,r) f(p,q,s) [g(z,x) g(x,y) + f(p,q,z) f(p,q,y)]` keeps its two dummy
scopes apart for every label order. Only foreign tensors that no color algebra
reaches stay outside the rows. If no completed row changes, it returns the
original expression with the rows' completion state. Existing no-metric and
external-metric guards avoid unnecessary contraction networks.

The same direct `simplify_algebra` call with `AlgebraContraction::None` therefore
proves color zeros beside indexed momentum and Lorentz spectators without a
separate generator proof.
Regression tests vary index-registration order, label order, contraction mode
and spectators, and check completion, exact disabled-trace results,
factorization and retained logical interfaces.

Color and Dirac completion share `CollectedOutput` in
`crates/idenso/src/tensor/collection/collected.rs`, reached through tensor
collection. With coefficient collection enabled, completed color rows register
their terminal results after output contraction. The single-product path finishes
its row through this same owner before reattaching scalar spectators. Factored
collection combines the registered rows with their final weights, grouping by
additive interface before common spectators are reattached. Unchanged complete
rows participate too, so generated and untouched like terms merge and cancel
independently of symbol registration order.

The collector uses rational multivariate polynomials over opaque atom variables.
Source scalar sums retain their boundaries in selected products and power bases;
coefficient collection and numerical distribution expose exact cancellation.
Sum factors containing generators or invariant color tensors remain opaque main variables, so
the terminal trace decomposition is not expanded again by coefficient collection.
Their scalar weights still combine, and numerical distribution can certify a
literal zero against an opened copy without changing any surviving decomposition.
Metric-only sums remain polynomial arithmetic, including their indexed Lorentz
coefficients. A complete row with no color identities and only external color
metrics is terminal even though those free color ports remain.
Exact complex rationals use the same
rational polynomial owner with an opaque numerical imaginary unit, whose powers
normalize on materialization.
Function payloads never receive temporary atom symbols. Unsupported coefficient
domains and excessive degrees retain atom arithmetic. This lets traceless
generator products cancel to literal zero beside scalar or indexed coefficients,
while powers and common spectator products remain factored. Numerical weights
inside scalar power bases may take their canonical distributed form without
expanding the powers.

Color certification remains local to the enabled policy. Collection that changes
the sum or power context of surviving color work revokes the row's fixed-point
certificate; scalar cancellation alone does not require another kernel pass.
Ordinary observations are restored before publishing the result, keeping disabled
traces and foreign-domain work visible to later simplification policies. Confirming
rows can still certify a literal zero across their combined coefficients. Otherwise
a call whose color kernels are unchanged keeps its original grouping, so structural
contraction and coefficient collection cannot alternate equivalent nonzero forms.

Formal SU(N) color reduction recognizes complete invariant fundamental networks
with zero or one external adjoint. Singlet/adjoint projection and the local
cubic symmetric-trace contractions retain other open lines and scalar factors.
Known dimension relations, such as an adjoint dimension `Nc^2 - 1`, are read
from native slot dimensions only for identity selection; the original port
payloads remain intact. An
adjoint generator contracted with its incident chain endpoint vanishes by
structure-constant antisymmetry before network materialization. Trace evaluation
and cross-line Fierz expansion are independent settings.
Adjacent repeated raw adjoint matrices also reduce in their retained word:
`f(i,k,a) f(k,j,a) = -C_A delta(i,j)`. The existing orientation reader supplies
the matrix phases; explicit structure-constant products independently check the
sign. This closes internal color labels before scalar coefficients reach an
analytic backend.

Two invariant symmetric rank-four color tensors sharing two distinct adjoint
ports can close their remaining ports through two structure constants or a raw
two-matrix adjoint word. Invariance gives `C_A/3` times their scalar Gram
contraction; the raw word has the opposite sign. Representation phases,
structure-constant orientation, matching dimensions and complete closed wiring
remain explicit guards. The bounded matcher retains spectator factors rather
than expanding a complete graph numerator. Scalar metadata carrying
representation arguments is excluded from both matrix-chainification paths;
genuine tensor children still participate through their existing owner.

A retained adjoint chain can also connect to a separate fundamental trace or
color line. The product owner exposes that one chain through Spenso's reserved
dummy allocator only when an existing cross-factor identity can consume the
connection. A notation-only opening is discarded, preventing an open/recollect
cycle. This lets the same structure-constant identities act on explicit products
and compact chains without distributing spectator factors or losing the logical
ports of a zero result.

An adjoint word is a path of structure constants, and the structure-constant
loop identities read it as one. Which structure constants the contractor
collects into a word depends on symbol registration order: Symbolica stores
the arguments of the antisymmetric `f` in that order, and chainification takes
the first stored argument as the generator. One closed network can therefore
arrive as explicit structure constants, as a word closed on its own labels,
such as `chain(A,B; F(B),F(C))` for `f(A,u,B) f(u,B,C) = C_A g(A,C)` or the
triangle `chain(A,X; F(C),F(D),F(A))`, or as words closed through each other
and through structure constants. A word lies on a cycle when a summed label
repeats among its endpoints and generator labels, or when two of its summed
ports reach the same connected part of the other adjoint words and structure
constants. Only such words are exposed through the reserved dummy allocator;
the existing two-f and shortest-cycle contractions apply, including the matrix
phases, and only a reduction is committed. An open network keeps a word whose
spelling can still depend on registration order; its value does not. Shared
structure-constant positions represent summed edges only when their indices are
abstract; equal fixed components do not authorize a sum. Fixed uncontracted
spectators are preserved by the local identity. Public symbolic tensor admission
currently rejects the raw fixed-color chain and structure-constant forms used in
these controls, so their fixed-index guard is tested directly at the identity
owner.
Identical materialized factors can normalize to a square. The ordinary and
squared forms share this contraction owner, retaining scalar weights and the
same summed-index guards without distributing sums.

Settings objects are part of the semantics. Gamma ordering and trace evaluation, color Fierz and
invariant substitutions, contraction budgets, and cooking source/tag filters can all
change the result form. Reproducible callers record the exact settings. Color
indices are disjoint from the Dirac, Lorentz and epsilon ones, and a closed color
contraction typically leaves only scalar invariants or zero, so the planner runs
eligible color work first: a color-zero product vanishes before its Dirac words
are evaluated. Open color lines, traces retained by the color policy and words
left unexpanded with Fierz expansion disabled remain color tensors instead. The
planner chooses other eligible work using candidate counts, prerequisites and
estimated growth. Scalar `gram`, `cas` and `idx` invariants are color work only
when the color policy evaluates them for their dimension, and so is a line of
opaque adjoint or sextet matrices beside them, which no color rule reaches,
unless the line lies in the base of an integer power of a sum: the color power
rule distributes that power into products of its terms, which settle again. A
color trace, a color chain whose word is empty or holds an identity line, a
fundamental line, which the color kernel's line collection can join or close, a
literal color metric, and any other color tensor beside them is still color
work. The expression receives one initial candidate scan. Regional replacements
update occurrence counts; unchanged regions are not rescanned. Per-family settled
regions and explicit change flags drive local fixed points.
Completed identical scope observations share immutable storage even during the
initial walk. Each occurrence is still inspected and contributes its counts;
sharing does not skip admission or change the planner's budget. Parent records
retain the shared completed record instead of duplicate observation subtrees.
Regional lookup keys identify subexpressions by byte range in the current
payload. An extracted expression can reuse the observed facts and store its
own ranges, allowing the larger source payload to be freed.
The same observations retain explicit metric and vector source ports by
representation. Their absence can certify a completed structural fallback even
when compact vectors or repeated gamma ports remain. Head occurrence alone
does not establish eligible work. Validated external-port counts also exclude
false connections between same-variance or dimension-incompatible ports.
The observation records the maximum explicit-index count across sum alternatives
and adds counts across product factors. When that maximum equals the established
external boundary, no branch contains an internal pair. This fact survives
regional updates without rescanning an unchanged sum; powered scopes retain
their separate multiplicity checks.

Algebra prerequisites use these same observations to discharge free-port
regions before contraction setup or budget accounting. Unselected scalar
spectators and unrelated tensor factors remain opaque to the collector.

Positive powers of a dot with a native fixed-component selector use the same
intrinsic normalization proof when their scope is copied. An enclosing scalar
spectator therefore does not turn that supported coefficient collection into
a refusal. Callback-sensitive descendants retain the existing refusal path;
this changes neither scalar zero-proof policy nor copy-local index ownership.

The same domain retains its depth-one graph and exact opaque-leaf interfaces.
When a trusted intrinsic rewrite changes topology, unchanged leaves reuse their
logical ports through Spenso's admitted parser entry. That entry skips redundant
admission and dummy-reservation walks; only newly selected boundaries need
interface discovery. Callback-sensitive rewrites discard invalidated interface
facts and retain checked result boundaries.

Admitted parsing and regional interface lookup read retained raw ports first,
preserving declared port order. Without a fact, a non-scalar tensor-tagged
head can supply ports from its written arguments when it has at least one
slot, bare representation, or fixed component, with no nested index or bundle
syntax and no repeated or dual-paired slot. Slots must parse in the requested
`Aind` grammar. Spenso's syntactic readers leave bare representations
unmaterialized, while Idenso's admitted parser assigns them fresh indices.
Expansion and collection carry a self-loop's retained fact through renaming
and symmetry normalization. Canonicalization matches relabelled symmetric,
antisymmetric, and cyclic leaves. A retained fact in written order follows
the normalized arguments, including repeated slots such as in `S(i,i,k,k)`.
For a different declared order, canonicalization rejects ambiguity across
dummy substitutions or matching source leaves. A power of a closed indexed
leaf brackets the contraction so that the copy has its own scope.

A binary product keeps its root interface and every fact that written syntax
cannot recover: declared port orders, self-loops, positional, compact and
built-in leaves, and boundaries of regions other than leaves. It keeps no fact
for a generic leaf whose written explicit ports give the same boundary, which
lookup reads back from the arguments instead, so a growing chain of products
does not copy the facts of every earlier factor. Batched products and sums keep
those facts as well. Release follows source precedence: the first factor's fact
for a leaf decides it, so a later factor cannot supply a different port order
for a leaf whose fact the first factor released. A leaf whose head or arguments
can run a user normalizer always keeps its fact, since canonicalization detects
that callback through the retained fact and observes its output.

Producers which rewrite a released leaf recover its ports from the written
arguments. A mapping, such as a dimension change or an index renaming, retains
the mapped ports as a fact whenever the mapped leaf no longer reads them back,
for example when $T^(mu_4 mu_6)$ becomes the self-loop $T^(mu_6 mu_6)$.
Canonicalization matches each output leaf against the source templates of its
head. When a head also has a template that written syntax cannot derive, such as
a self-loop or a declared order, it restores the written templates of that
head's released leaves from the input, so matching and its ambiguity checks see
the same templates as when every fact is retained.

Callers can read cached facts through `is_certified_closed_scalar()` and
`is_certified_terminal_polynomial()` on both partial and fully indexed tensors.
A missing observation gives `false` without starting a scan. A scalar boundary
alone leaves open the possibility of an internal contraction such as `T(i,i)`.

Identity kernels may publish a terminal polynomial without enumerating every
new scalar coefficient. A generated power such as $M^2$ therefore need not
have a regional observation yet. When a later contraction encounters that
power, the existing scalar-spectator certificate checks its intrinsic metadata,
exact coefficients and empty interface, then retains it as one opaque leaf.
It does not re-admit the whole tensor or invalidate the domain cache. Indexed,
callback-sensitive and inexact powers retain their existing scoped or deferred
paths, and transformation budgets remain unchanged.

== One symbolic contraction path

Prerequisite regions carry the enclosing carrier's admitted proofs
through their local contraction. They return their payload through
`with_identity_result`, retaining its release-time checks for callback-sensitive
publication; region construction does not re-admit the enclosing tensor.

The tensor contractor reads the shared structural graph once, keeping opaque
leaves and their logical ports. It selects an incident factor, visits its
alternatives and applies port substitutions through the existing component
reducer. Equal remaining states merge before result emission. Metrics alone
and metrics with rank-one tensors use this same owner. Powers whose bases
contain local dummy pairs finish that scalar scope before the power is applied.

An explicit metric port may be renamed through native unary conjugation while
preserving the conjugation wrapper, coefficients and slot variance. This does
not permit vector or scalar substitution through conjugation, and arbitrary
broadcast functions remain opaque. Refused vector substitutions do not invoke
their normalizers. Conjugation and contraction remain separate operations.

Callback-sensitive syntax uses the existing ordered substitution schedule and
checked result construction. It does not acquire a trusted interface merely
because a substitution was algebraically a contraction. The example
`g(a,b)*T(a)` whose normalizer turns the free `T(b)` into a scalar violates
the normalization contract and remains a rejection on the checked contractor path.

Ordered substitutions publish the checked surviving interface, including when
the ordered fallback exposes more work for the component reducer. Discovery
probes and refused linear branches do not publish speculative observations.
Exact imaginary coefficients remain scalar leaves of the same graph.

The retained repeated-index observations decide which factor boundaries can
contract. Disjoint open factors stay opaque; their sums are not visited merely because they
contain metrics. Sum alternatives and powers retain the scanner's established
scope rules. Public `ReductionStatus` distinguishes `Complete`, `Deferred` and
`Capped` relative to the requested work. Deferred work is checked again only
when its inputs change; an exhausted frontier is retained exactly. Neither
state is certified complete merely because its algebraic output is valid.

A producer may certify a terminal polynomial region without enumerating every
leaf. That proof retains surviving ports and pending dot notation; arbitrary
collector predicates still inspect unknown leaves. Composing new connections or
crossing a callback boundary invalidates unsupported facts. Exact syntax
observations are shared across regional updates, and changed representations
conservatively identify identity families that must run again. A certified color
fixed point survives another intrinsic or notation-only rewrite only when the
retained head counts prove that it introduces no color work. Traces and chains
are counted by the algebra of their representation, so evaluating a Dirac trace,
even beside color slots, keeps a color fixed point. Only a bispinor trace or a
bispinor chain whose word is empty or holds an identity line is gamma work
without a gamma matrix, so a color or Lorentz trace beside an open bispinor port
is none. Such a bispinor chain counts only when the gamma collector reads it,
through an endpoint or word factor that carries a bispinor representation: a
line between two supplied rank-one vectors reaches no gamma rule while its word
writes only other representations. The color kernel rewrites
the lines of its rows whatever their endpoints. Each settled-region cache
limits retained entries to 64 MiB; that bounds memoization, not reduction or frontier work.

Epsilon simplification uses the same selected collector. It exposes epsilon
bodies and their incident metric/vector factors. Unrelated factors and
callback-sensitive templates remain opaque.

The four-dimensional Minkowski epsilon convention is fixed by
`Tr[gamma5 gamma^mu gamma^nu gamma^rho gamma^sigma] = 4 epsilon^{mu nu rho sigma}`.
With the mostly-minus metric and the existing Weyl gamma5 this means
`epsilon^{0123} = -i`. `contract_epsilon4` reuses the determinant kernel:
its rows are covector components, and four contravariant vector inputs require
lowering their spatial entries first. UFO's real epsilon convention is converted
at generator import by `-i` times Idenso epsilon. Concrete HEP gamma matrices and
symbolic gamma-zero identities keep their existing owners and conventions.
A vector-source sum can also contract through a partner sum when distribution
is permitted and every term exposes exactly one compatible slot. Unsupported
or ambiguous frontiers remain deferred; unrelated factors remain opaque.

`contract_ports` is the separate logical binary composition operation.
`to_dots`, `undo_dots`, `undo_chain` and `undo_trace` change symbolic notation.
`to_dots` converts surviving index-free compact scalar products and performs no
index contraction; undo operations introduce fresh compatible dummy scopes and
never evaluate traces. The intrinsic `g` normalizer exploits dot symmetry at
construction. A finite `expand_dots` request crosses Spenso's component
execution boundary and leaves unrelated factors untouched.

The former network Schoonschip engine, its traversal/order strategy family and
duplicate metric collector have been removed. The shared tensor scheduler runs
one fixed point over affected expression regions, carrying observations
and completion proofs when their invariants allow it. It retains the exact
completed settings for an unchanged expression. An actual expression
change invalidates those completion facts; callback boundaries retain
their existing invalidation rules. Status describes the current request, and
capped or deferred requests never enter the completed-settings cache. Budgets
retain exact unfinished work and do not certify it complete.

The graph, substitution and callback boundaries are detailed in the
#link("schoonschip-net-parsing.typ")[shared contraction architecture note].

== Parsing, shorthand, and index invariants

Spenso representation syntax is the shared contract. Slots carry a representation, dimension,
abstract index, and dual orientation. Products contract matching dual slots; additions must
expose compatible external structure. `chain`, `trace`, `dot`, metrics, and bracket-like syntax
are parser-owned shorthands rather than arbitrary opaque functions.

Spenso parses composite dimensions such as `Nc^2-1` natively: `Dimension::Expr`
holds a `CompositeDimension`, which interns a sum, product or exact integer
power of real rational numbers and plain symbols. Its conversion and its serde
and bincode decoding enforce that form, so a bare number or symbol is always a
concrete or symbolic dimension. Inference, canonicalization, antisymmetric pruning and color
simplification therefore recognize these slots without encoding them, and
canonicalization relabels their contractions while preserving the formal
dimension and the factorized graph numerator. Within a composite dimension,
functions, tagged or user-data symbols, normalization callbacks and non-integer
powers are rejected; a bare symbol is a symbolic dimension whatever its tags.
Representation dimensions are never cooked: composite and slice dimensions
survive index cooking, source export and re-admission in their native slot
syntax, and dimension mapping reads its results natively.

`UndoShorthands` selects Spenso `ShorthandParsing::Expand` modes, parses a symbolic network, and
executes it to reconstruct explicit tensor products with fresh parse-local dummies. The
shared contractor requests opaque shorthand with fast structure inference so it can
simplify contraction boundaries selectively. These two modes are intentionally different:
expansion exposes topology but can grow expressions, while opaque inference preserves compact
syntax and validates its declared boundary.

Metric inner products may retain explicit spectator ports. The shared slot
matcher identifies the contracted implicit axis in each operand; both ordered
and partial inference retain the other ports. Scalar `dot` syntax instead
requires two compatible compact rank-one operands with no spectator ports. Gamma chain assembly exposes only
inner products containing a selected gamma or chain endpoint, through Spenso's
existing shorthand materializer. Scalar dot coefficients and unrelated sectors
remain opaque.

Index wrapping is an ownership operation. `list_dangling` discovers external slots through the
shared parser's structure-only construction; `wrap_indices(scope, dummies_only=True)` eagerly scopes non-external explicit indices, while `claim_private_indices(scope)` records deferred ownership of non-external indices without rewriting the expression until a product brings an owned slot key into collision with another factor; `wrap_indices`'s default scopes all explicit indices while leaving unresolved
open-port markers intact. Deferred private ownership propagates through scalar algebra, index/symbol remapping and additive sums, so non-colliding summands combine and cancel while multi-stage products still wrap colliding private contractions under their original producer scopes. Ownership is keyed by slot, so one tensor attributes each raw private key to a single producer: a sum scopes the summands of distinct producers binding one key under their producers, except summands equal up to a coefficient, which still combine and cancel ($A_a - A_b = 0$). A raw summand matching one already scoped under a producer takes that spelling, so $(A_a + B_b) - A$ keeps $B$ under $b$ and $(A_a + B_b) - B$ keeps $A$ under $a$. Only tensor ports bind: a bare slot such as `mink(4, i)` stays opaque even inside a claimed exponent. The tensor operands of `spenso::dot` write an
explicit contraction: live outer bindings count it, and wrapping, deferred collision scoping, renaming and scalar multiplication
scope or rename it like any other pair, while Scalar metadata keeps its index-shaped data.
Wrapping that would change no index, interface or private owner returns the tensor with its
established regional and raw-port proofs shared rather than projected again.
Unbound chain endpoints do not yet have named indices, so `list_dangling`
rejects them. Scalar metadata stays opaque to that check.

Index canonicalization reconstructs the admitted operation graph without
executing tensor algebra. Closed scalar inverse powers keep their own dummy
scope while their interior indices are canonicalized. These preparation and
conjugation operations remain orthogonal to the reduction planner. Admitted
index labels remain literal even when their spelling resembles a wildcard.
Canonicalization uses literal replacements; adjoint construction reserves the
parser-materialized channels and shares one collision-free dummy allocator.
Colour reduction applies antisymmetry to literal structure-constant slots and
uses Spenso's intrinsic metric rule for closed colour metrics. An open metric
can still serve as a prerequisite when it connects to another colour identity.
Dual-index wrappers remain in the canonical graph. The base index links both
occurrences, while `dind(...)` retains the variance of each occurrence. Erasing
variance and restoring it by function name can turn oppositely oriented metrics
into an invalid tensor square. A closed fundamental metric cycle stays a scalar
with trace equal to its dimension, independent of the dummy labels.

The shared concrete syntax and which crate owns each rewrite are specified in the
#link("spenso-symbolica-syntax-and-rewrites.typ")[Spenso/Idenso Symbolica syntax note].

== Notebook presentation

Spenso's `network::tags::structured` printer describes tensors, gamma and slash
notation, ordered chains and traces, and bra/ket ports as Symbolica print
templates, reusing the tensor, slot, representation and chain recognizers.
Symbolica renders, groups and pages them in plain text, LaTeX, Typst and MathML;
`network::tags::mathml` only adapts that rendering for embedded fragments. Idenso's
Dirac matrices, color tensors and color invariants return structured layouts
through the same path, while output without Spenso settings, such as
`RenderOptions::file()`, stays native and parseable. Idenso retains ownership
of color-invariant semantics. Presentation preserves the source Atom bytes and
the typed logical interface; it does not rewrite tensor algebra.

`idenso::display` holds the language-independent part of this presentation.
`TensorDisplaySettings` selects the notation, `IndexAliases` labels all indices shown
together, and `TensorNotation` prints the original expression with those labels. Spynso's
`DisplaySettings` and FeynKit's half-edge index labels both use these types, so a diagram
and its numerator show the same index symbols.

Spynso's viewer adapter retains typed metadata, an `IndexAliases` table for each display
and a bounded cache of leaf fragments. Alias resolution is scoped to the viewer and
supplied to the printer for each bounded leaf; it requires no complete-source
walk. Symbolica's official `MathMLViewer::expression` owns arithmetic, cursor
caching, responsive layouts, paging and navigation. The pager has no CBOR render
tree, Typst compilation or notation worker.

Explicit expression `to_html()` emits complete direct MathML; it does not page,
truncate or compile Typst. `formatted()`, `paged()` and `to_html()` reject
`notation_source` with `ValueError`. `TensorName` head mappings accept `mathml`
fragments, and callable printers handle `PrintMode.MathML` for both rich display
and complete HTML exports. Typst source is never parsed into MathML.

Bare `to_typst()` remains source-only.
`to_typst_project(..., notation_source=...)` returns a `dict[str, bytes]`
containing `main.typ`, `render.typ`, `notation.typ` and `tree.cbor`, without
invoking a compiler.
Expression `to_svg()` compiles that project through optional Python typst-py
(distribution `typst`); the native extension contains no Rust Typst compiler.
Custom Typst notation belongs to these project and vector exports.

Tensor-network `render()` returns a shared Linnet `DiagramView`. Its live
AnyWidget measures direct MathML labels in the notebook browser before the
existing native `Scene::render` draws the geometry. `view.measured()` retrieves
the completed immutable `DiagramRender`; SVG and HTML retain the measured boxes
and embedded font. Scripts explicitly request `measured(browser="chromium")`
with optional Playwright and Chromium, or return a receipt from the same view's
`measurement_request()` to `measured(measurements=...)`. Pending measurement
raises an error on export; there are no estimated bounds or automatic headless
browser. Default graph SVG uses XHTML `foreignObject` MathML and targets browsers.
For PDF, PNG or Typst SVG import, `view.outlined()` uses optional typst-py to
produce vector labels.

== Features and serialization

Idenso defaults to `native`, forwarding GMP/MPFR support; `wasm` selects the Wasm backend with
default features disabled. The core Rust rewrite layer always includes Symbolica and Spenso's
`symbolica` support. The `spynso3` crate provides the Python methods and automatic representation
initialization; its `python-stubs` feature adds metadata for the unified Spenso module.
`reference-cases` exposes the otherwise test-only curated identity cases.

Binary encoding is always derived for Idenso's zero-sized representation marker types.
The optional `bincode` implementations for partial and indexed symbolic tensors
encode admitted tensor metadata together with the payload, operation flags and
optional product-readiness fact. Restored readiness lets future products reuse
that fact without classifying the decoded payload again. Decode uses the caller's
state map, checks archive magic and version, and verifies that explicit ports in the
logical interface obey valid multiplicities. Indexed
archives additionally reject unresolved public ports. This is a transfer of
authoritative admitted metadata, not raw-expression admission. Disposable planner,
observation, live-binding and reduction-completion caches are not
serialized. These are trusted GammaLoop state files: decode trusts the stored
metadata without observing the payload again, consistently with Symbolica's Atom
decoder, which is not safe for untrusted bytes. A fixed eight-byte magic
(`d9 49 44 45 4e 53 4f 00`) precedes the format version. Version 2 added the
retained regional interfaces and raw leaf ports. Version 3 added native composite
slot dimensions (`Dimension::Expr`), producer-scoped private indices, and factored
branch occurrence histories. Version 4 removed the persisted
occurrence-history section while retaining interfaces, regional facts, raw leaf ports
and product readiness. Version 5, the current format, retires the
`idenso::cooked_dimension_v1_*` encodings, so that composite and slice slot dimensions
are always native. Legacy or unknown formats, including
versions 1 to 4, are rejected before their bytes can become an Atom allocation
length. Explicit indexed
slots were introduced in GammaLoop full-state version 21. Other runtime fields
can require later state versions;
#link("architecture-current.typ#persistence-compatibility-contract")[GammaLoop's persistence contract]
specifies the complete layout. Already lowered standalone evaluator formats are unchanged.
These wire implementations, rewrite settings, symbol
registries, networks and cooked expressions do not together define an Idenso
checkpoint format. Reversible cooking stores the
source atom in Symbolica symbol user data and derives a stable-looking hash name, but recovery
still depends on the matching Symbolica registry and cooking settings. Printed or binary names
alone are not a portable physics-result archive.

Representation dimensions need no such registry: composite and slice
dimensions are plain slot syntax that Spenso parses natively. Index/function
cooking keeps its registry-dependent behavior; construction and cooking remain
separate from reduction.

Index-only cooking preserves validated native named, Open and scoped index forms
in both flattened and reversible modes. Tagged named heads accept `head(owner)`
for local zero and `head(owner, local)` for natural owner/local values. Native
serialization and index cooking canonicalize local zero to `head(owner)`;
`head(owner, 0)` parses to the same index. It interns opaque function-valued labels
with expression-local reuse, retaining their shared identity across representation
kinds. Tagged third-party heads that do not parse as native indices are interned
as opaque labels. Malformed Spenso-owned Open and scope forms remain errors.
The separate all-function cooking mode retains its own source/tag policy.

== Ownership and error boundaries

The public tensor operations retain the logical interface, typed zeros and
metadata in `SymbolicTensor`. Spynso converts arguments, dispatches to this
owner, translates errors and wraps the result. Symbolica owns atom memory,
normalization; Spenso owns graph topology,
logical layouts and component execution.

Structural entry points are fallible. Inference and certified tensor rewrites
report `TensorInferenceError`; network parsing and execution keep their typed
network errors. `dirac_adjoint` reports `AdjointError`, cooking reports
`CookingError`, canonicalization reports `CanonicalizationError`, and raw index
queries report `IndexToolingError`. A raw-expression escape hatch does not
retain a separately declared logical layout automatically. Callers restoring
that layout must supply the original structure.

Composition, inference and cooking preserve underlying admission, slot and
index errors as typed sources. Python bindings translate those errors at the
presentation boundary. The Bincode custom-error interface accepts a diagnostic
string, so formatting is confined to that serialization boundary.

Admission establishes the logical interface and regional facts once.
Typed algebra uses those facts together with live private bindings as the tensor's meaning. Raw admission containing tensor-tagged symbols still rejects
malformed signatures, incompatible sum interfaces, invalid placeholder scopes,
excess index multiplicities and mismatched declared ports; cancellation in a
generated payload is not permission to weaken those checks. A new arbitrary Atom
replacement must establish its own admitted facts.

Gamma identities preserve the source-attached invariant instead of inferring and
validating their generated results again. Generated homogeneous trace sums read the
interface of one representative term through Spenso's existing syntactic
structure reader. This relies on the trace recipe's algebraic invariant;
arbitrary user rewrites cannot claim it. Callback-sensitive results retain
their checked boundary, and unresolved positional ports retain their identity
checks.

Unchanged regions carry the same certificates through planner operations.
Admission does not imply contraction completion or absence of user normalizers: those
are separate facts. Raw mutable payload or interface access invalidates construction
metadata and derived facts; certified algebra carries construction metadata while
discarding caches that describe an earlier payload.
Graph scratch interfaces containing encoded open-port identities are converted
to public logical ports before acquiring a validation certificate.

The historical gamma and alias-domain measurement, including its exact-output
qualification protocol, is preserved with the optional alias implementation in
an unpublished local snapshot.

An earlier full Idenso qualification passed 1,028 tests across five binaries,
with 24 existing skips. It predates the native adjoint, public dimension and
rename operations, anonymous scalar-witness correction and frontend retention
changes described here. It therefore does not qualify those additions. The evaluator uses the retained, indexed numerator store for the selected
representation. Saved states use format 23. Regenerate full states
from formats 20, 21 and 22 before loading them. The integration record (kept on the
optional `pr110-integration-record` branch as `docs/architecture/feynkit-merge-readiness.typ`)
identifies the source revisions and commands used for the earlier measurements.

Domain simplifiers usually leave unmatched syntax unchanged rather than diagnosing it as an
error. A successful return therefore means the configured rewrite reached its fixed point, not
that every physics object was recognized or eliminated. Verification should inspect residual
representation-bearing factors when completeness matters.

== Maintained invariants

- Tensor structure is inferred from tagged representation arguments, including dimension and
  dual orientation; function spelling alone is insufficient.
- Initial admission establishes agreement between the payload and its declared or inferred
  interface. Thereafter structure and regional/leaf interface facts are authoritative;
  ordinary typed operations derive result interfaces and live bindings without re-admitting
  the result Atom. Erased pairs retire with their payload rather than persisting dead
  collision history. Ranked zero retains its declared interface. Permutations preserve
  logical axis correspondence.
- Dummy indices introduced by parsing or shorthand expansion are fresh only within that parse
  state. Cross-expression hygiene remains explicit through wrapping or canonicalization.
- Dimension-specific identities fire only when the required representation dimension can be
  established; four-dimensional gamma/epsilon rules are not generic-dimensional rules. They
  act on the physical four-space: the native `mink(4)` or the first four coordinates of a larger
  space, such as the BMHV barred `mink(slice(d, 0, 4))`. Another four-coordinate slice is not
  physical, and one word or trace never mixes two spellings of the physical space.
- The BMHV scheme (`GammaScheme::Bmhv`) is the only place where words of different Lorentz
  dimensions interact.
- Fixed-point simplifiers compare whole Symbolica atoms, so canonical ordering and normalization
  are part of their termination contract.
- A reversible cooked symbol is meaningful only with its Symbolica user data and matching tag
  policy; a flattened cooked name intentionally cannot reconstruct its source.
- Contraction completeness is an explicit certificate. A valid retained frontier, metric-only
  result, or unrecognized residual tensor is not automatically fully contracted.

== Verification and related documentation

Tests live beside tensor parsing and canonicalization, cooking, index tooling, shorthand
expansion, shared factor-graph contraction, metric/chain normalization, and the
Dirac, color, and epsilon rules. Snapshot tests pin canonical Symbolica strings. Curated FORM
and FeynCalc examples are reference fixtures checked by tests; they are not runtime calls to
those external systems. Benchmarks separately cover Schoonschip modes and vertex-algebra paths.

The default boundary is exercised with `cargo test -p idenso`. Optional representation encoding
uses `cargo test -p idenso --features bincode`; community-module and stub coverage live in
`spynso3` with its `python-stubs` feature. The `reference-cases` feature makes the curated cases available to
non-test consumers but does not add a second simplifier.

For supported workflows, start with the
#link("../../../products/idenso/latest/tutorial/")[controlled identity tutorial], continue with
the #link("../../../products/idenso/latest/guides/algebra/")[algebra and index-hygiene guide],
and consult the
#link("../../../products/idenso/latest/reference/form-color-dirac/")[source-backed rule
specification]. Exact public signatures are in the
#link("../../../products/idenso/latest/reference/rust/idenso/")[native Idenso Rustdoc]
and the
#link("../../../products/idenso/latest/reference/python/spynso3/")[Python community
module reference].

== Factorized canonicalization and symbolic targets

Index canonicalization protects independent scalar factors and reserves explicit external indices
before allocating contraction dummies. Canceled representation groups do not consume canonical dummy
names. The fallible `Concretize` implementation preserves symbolic dimensions and uses the supplied
canonical layout to restore logical slot order in the symbolic expression.


== Historical M1 consolidation measurements

The historical M1 comparison used three alternating fresh-interpreter runs
against the immutable M0 release on CPU 8. The harness is
`examples/notebooks/fermion_ladder.py`. Each run has
one unmeasured warmup. The primary clock includes rule application, contraction
and explicit scalar materialization; FORM uses batched body CPU time, excluding
process startup. These measurements are pinned among cooperating jobs, not on an
exclusive host.

#table(columns: 4,
  table.header([Case], [M0 CPU ms], [M1 CPU ms], [FORM CPU ms]),
  [Historical ladder, early order], [451.95], [150.05], [265.00],
  [Historical ladder, original order], [1112.81], [753.63], [848.00],
  [Physical four-loop gluon, 4D], [763.43], [327.09], [759.00],
  [Physical four-loop gluon, D], [1200.43], [753.08], [1148.00],
  [Physical three-loop fermion, 4D], [0.685], [0.686], [0.360],
  [Physical three-loop fermion, D], [2.144], [2.588], [1.640],
  [Physical four-loop fermion, 4D], [5.592], [5.481], [6.000],
  [Physical four-loop fermion, D], [43.87], [43.94], [55.40],
  [Free length-14 trace, D], [416.37], [456.33], [61.33],
)

The plan's historical reverse/early order is `5,4,6,3,7,2,8,1`. Separate
diagnostic calls give 39.84 ms for contraction and 108.14 ms for explicit
materialization, with 180 literal alias definitions occupying 91,194 bytes. All
three M1 thresholds pass. Diagnostic phase medians are independent samples, so
their sum is not the primary end-to-end measurement. All ladder gains held in
every paired run. Traces retain their existing route at M1; the long free
D-dimensional trace remains a substantial gap and did not improve.

The cohort retains 102 timing records, 34 correctness/diagnostic records and
FORM scripts/results. Exact comparisons cover compatible polynomial bases;
HEP component evaluations and D-to-4 specialization cover the differing
four-dimensional trace bases. Component samples do not prove a general symbolic
identity. Source and installed-core identities remained unchanged throughout.
