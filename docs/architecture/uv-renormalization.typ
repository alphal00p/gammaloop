= UV renormalization architecture
<uv-renormalization-architecture>
#quote(block: true)[
#strong[Reviewed:] 2026-08-17 against `c9f4e32acd2c`

#strong[Lifecycle:] Current implementation architecture. Unsupported
prescription paths are recorded explicitly under
#link(<current-boundaries>)[Current Boundaries];.
]

== Scope
<scope>
This document records the implemented UV-renormalization invariants
shared by the legacy DAG-forest and hedge-poset orchestrators.
Historical revision comparisons, temporary log locations, and
external-reference convention tables belong in tests or investigation
records rather than in the current architecture.

== Orchestrators
<orchestrators>
`UVgenerationSettings::orchestrator` selects one of three execution
modes:

- `legacy_dag_forest` computes the established `Approximation` DAG and
  remains the reference implementation for connected graphs.
- `hedge_poset` is the default. It unfolds commuting UV operations into
  trace levels and stores their results in a compute store. It supports
  disconnected unions.
- `compare` computes both connected-graph backends, compares normalized
  expressions, and returns the legacy result. It is a validation mode,
  not a request to execute the returned integrand with the hedge-poset
  backend.

The backends share analytic operations and result types. Scheduling,
dependency lookup, caching, and disconnected-component composition
belong to the orchestrator because their traversal models differ.

The caller supplies the canonical model explicitly to every backend.
Forest construction, computation, and localization use that model for
particle, mass, and rule queries; the model does not own the traversal or
renormalization policy.

== Scheme and Computation Ownership
<scheme-and-computation-ownership>
The renormalization prescription belongs to the `Spinney`. A compute
node does not copy that policy; it stores computed values:

- the signed local four-dimensional counterterm;
- the integrated counterterm projections;
- cut-dependent local three-dimensional and final integrands.

This separation lets the same integrated result be consumed differently
without storing scheme-specific copies.

== Signs and Integrated Projections
<signs-and-integrated-projections>
Each UV operation supplies its own subtraction sign. In particular, the
local four-dimensional limit constructs the next counterterm as a signed
`-T(...)` operation. Nested signs therefore arise from recursive
operation composition, not from terminal depth or parity.

For a connected counterterm, integration stores a Laurent series from
which two physical projections are obtained:

```text
pole projection:               negative powers of integral(local)
finite-counterterm projection: -nonnegative powers of integral(local)
```

The second projection includes ε⁰ and the retained positive ε powers,
not only the strictly finite coefficient. Those positive powers are
required when factorized component series multiply into the finite part
of a disconnected counterterm.

No extra terminal parity is applied. Adding a sign derived from
operation count would duplicate signs already supplied by the local
operations.

The projections are used as follows:

- a non-root `PolePart` dependency recurses through the completed
  integrated pole only;
- a root `PolePart` result combines its local term with the integrated
  pole;
- an `MUV` dependency combines its local term with the signed finite
  counterterm;
- terminal renormalization output selects the pole or finite projection
  from the source Spinney\'s prescription;
- final three-dimensional integrand assembly always localizes the signed
  finite counterterm, regardless of the terminal prescription.

The last distinction is essential: changing terminal output policy must
not remove the finite addback required when assembling an integrable 3D
expression.

== Disconnected Composition
<disconnected-composition>
Disconnected composition depends on which object is being combined.

=== Four-dimensional local terms
<four-dimensional-local-terms>
Each connected component first obtains its complete recursive
counterterm, including the projection selected by that component\'s
Spinney. The union\'s local counterterm is the product of those full
component counterterms.

=== Integrated terms
<integrated-terms>
Integrated counterterms are scalars and factorize over connected
components. The stored disconnected value provides the product of
component pole projections and the product of component
finite-counterterm projections.

The Vakint return boundary restores Lorentz representations around source
abstract indices in momenta and metrics before further tensor operations.
Existing typed slots keep their dimension and identity; generated integer
indices remain scoped to the current UV node. A source label such as
`hedge(5)` must return as `mink(dim,hedge(5))`, rather than as an untyped
momentum argument mixed with typed tensor factors.

After tensor projection, the known regulated Minkowski slot dimension is restored
to the source representation before backend Laurent expansion. Representation
metadata stays constant during that scalar algebra, preventing derivatives of
metric/index declarations. Scalar evanescent factors still expand, including
inside function coefficients; unrelated representation dimensions are preserved.

A large integrand is expanded, contracted and rewritten in pieces, and the values
of the pieces are added; this limits the memory and does not change the value. A
name that stands for two sums in one term, a name that is open in $d$ and in a part
of $d$, and an index in a denominator are refused by name.

The aggregate is sufficient when every component uses the same terminal
prescription. At terminal use, the hedge-poset backend nevertheless
returns to the component nodes, selects each component\'s own pole or
finite projection, and only then multiplies them. This also handles
mixed prescriptions without storing scheme-specific variants of the
aggregate.

=== Three-dimensional local terms
<three-dimensional-local-terms>
Cut CFF structures need not factorize over disconnected components.
Multiplying complete per-component local results would also multiply the
common root and can duplicate or incorrectly separate intertwined CFF
structure.

The hedge-poset backend therefore replays component-local operation
paths from their common root. At a union it:

+ obtains the replay states for every component;
+ forms compatible combinations of their integrated prefixes;
+ joins those prefixes in the trace/Foata representation;
+ applies each component\'s local operations to the shared incoming
  state.

The construction operates over an arbitrary number of components and is
not special-cased for a two-component spectacles graph.

== Local UV rescaling

Momentum routing precedes hard-scale rescaling. Loop labels are rescaled in
order, including labels belonging to already expanded child cycles. Separate
passes preserve the behavior of nested momentum and index payloads. The
independent substitutions for an existing vacuum mass and the consumed-loop
measure marker share one traversal.

Denominator deformation follows these substitutions so that the newly introduced
parent vacuum mass remains unscaled. Momentum projection is a second pass:
four-argument denominators receive the mass deformation, while other arities
retain their existing momentum-projection behavior. Each pure denominator map
uses a bounded, call-local replacement cache to avoid rebuilding repeated
results across numerator terms. This cache does not retain graph identities or
counterterms between calls.

== Lorentz schemes
<lorentz-schemes>
`UVgenerationSettings::lorentz_scheme` selects how the forest treats Lorentz
dimensions and the Dirac algebra in the kernel of the local and the integrated
counterterm. Those decisions live in `uv::lorentz`: each kernel site (`grow` and
`t` of the local Taylor step, `Integrated::run`) resolves a `LorentzCtx` from
the settings and the model and asks it for the node numerator's Lorentz
dimensions, the local Taylor algebra, the algebra before integration, the
numerator handed to Vakint's topology canonicalization, the cleanup after
integration, and the scalar dimension symbols that the truncation guard
(`DimensionAtTruncation`) refuses before any expansion in the regulator. The
power counting of the conventional scheme (`compute_dod`), the counterterm
identity (the key of the counterterm cache and of R\*'s Δ store) and R\* itself
map every Lorentz slot to $d$ themselves; the BMHV forest counts powers with the
numerator dimensions of its scheme.

The setting has three values. `conventional` is one scheme. `bmhv_direct` and
`bmhv` are two methods of subtraction in one other scheme, that of Breitenlohner,
Maison, 't Hooft and Veltman (BMHV) with $d = 4 - 2 epsilon$. Both methods give the
same counterterms in the same normalisation; they differ in intermediate
quantities and in cost.

- `conventional` is the default: one $d$-dimensional Lorentz space, Idenso's
  default gamma algebra locally and its canonical algebra around the
  integration, and $d$ as the only scalar dimension. It is omitted from
  serialized settings and from the `Debug` text of `UVgenerationSettings`,
  which is written by hand for this reason (R\*'s insertion evaluator and,
  through it, the Δ store key their values on that text), so settings texts and
  every cache key derived from them are unchanged. The other two values are
  named in both.
- `bmhv_direct` is the direct method. Barred (four-dimensional),
  hatted ($(d-4)$-dimensional) and full slots of the numerator are kept apart
  through the Taylor step. A forest element without the source vertex (the
  vertex of an insertion role, which carries ghost number one) is subtracted by
  its poles, one that contains it also by its projected constant: hatted
  external objects set to zero, the result embedded again in the parent. The
  hatted dimension is $-2 epsilon$ everywhere. The keys of a graph are its open
  poles, hatted parts kept, and for a graph of ghost number one the projected
  constant at $epsilon^0$. The option `A` evaluates the complete product at every
  such graph and is the reference; `C` asks for coefficient orders and falls
  back to the complete product where it cannot certify its split. Use this
  method for new calculations.
- `bmhv` is the older, tagged method. It marks the hatted dimension of
  every closed hatted cycle by an evanescent tag $eta$ and keeps the powers of
  $eta$ in the keys. It is kept so that records made with it can be read and
  repeated.

With both methods the Levi-Civita tensor is four-dimensional and written
with $epsilon^(0123) = +1$, only the hedge-poset `renormalization_part` is
admitted, and `LorentzError` names what is refused: the legacy and compare
orchestrators, parametric (three-dimensional) integrands, the export of the
forest by `save`, R\*, the complete counterterm cache, vacuum integrals by any
method other than RustRed, a prescription other than the pole part, more than
one insertion vertex, and a coupling that holds the tag, a dimension or the
regulator. The record that `renormalize --records` writes names the method and
the form of its keys.

=== Written forms that need care in the BMHV scheme
<bmhv-unsafe-input>
The algebra of the BMHV scheme identifies a sum over an index by the name of the
index. Older versions gave a wrong value without a word for some written forms.
Today each of these forms gives the right value, is refused by name, or ends the
program with a message, with *one exception: an open index named `d_` and a number*
(the last point of the list). This concerns numerators, vertex rules and tensors
that you write or edit yourself, and calls of the Idenso functions with your own
expressions.

+ *A power of an expression with a summed index inside.* The square of a trace, or of
  a sum that holds a scalar product in index form, has the right value. The square of
  the scalar product itself is refused: Idenso finds the index in more than two
  places. Write the power as a product and give every copy its own names.
+ *One name for two sums in one term.* In two factors, in two traces, twice in one
  trace, or in two sums that are multiplied, the name is refused by the same check of
  Idenso. Give every sum of the whole expression its own name.
+ *One name in two spaces.* A name that is summed once in $d$ and once in four
  dimensions has the right value. A name that is open in $d$ and in four dimensions, or
  in $d$ and in the hatted space, is refused by the check of the open indices after the
  integration and in the writer of the keys. A name that stands once barred and once
  hatted is refused in the writer of the keys only.
+ *A rule in which terms cancel only after it is multiplied out*, when two sums in it
  share a name. The Taylor step refuses it, and the power counting stops the program
  with a message that names the index. Give the two sums different names; to multiply
  the rule out does not help.
+ *The square of a metric with open indices* has the right value also in the projection
  to four dimensions. *The product of two Levi-Civita tensors* whose arguments are not
  four-dimensional can end the process: where Idenso multiplies the two out, it stops
  with return code 86 and a line that begins with `STOPPED BY NAME`. The test sees this
  for two tensors whose eight arguments are all sums, or all multiples, of full vectors,
  and the same of hatted ones. Contract such tensors before.
+ *A coefficient that is zero but not written as zero* in front of a vector inside a
  Levi-Civita tensor. If the vectors of the argument lie in two spaces, Idenso refuses
  the tensor, in the step after the integration and in the projection too, and so does
  the writer of the keys. If they lie in one space, the value is right. Expand and
  simplify coefficients first.
+ *Colour indices named `d_` and a number.* The colour basis refuses the names that it
  uses itself. *An open Lorentz index with a name of this form is not refused.* The
  writer of the keys then does two things without a message: the index may be
  renumbered, so that the key names another index, and a full vector on it is not split
  into its barred and its hatted part. Never use names of this form in
  your own text, for no kind of index.

The test `the_seven_forms_of_the_manual_are_right_or_refused` runs these forms, each
in one or a few examples, through the step after the integration and, where the form
can occur there, through the writer of the keys, the projection, the Taylor step, the
power counting, the colour basis and Idenso; the test
`an_open_index_named_as_a_summed_one_is_renamed_by_the_key_writer` shows the exception.
They do not run a whole calculation. The list holds the cases that are known; it is not
a proof that there are no others. So give every sum a name of its own, write no power on
an expression with a summed index, and write every coefficient in expanded form. Compare
a value that depends on hand-written tensors with a second way of writing the same
expression.

== Marker Representation
<marker-representation>
UV markers are diagnostic symbolic structure. Approximation,
integration, series, and truncation are distinct canonical function
heads applied to the history of current/given subgraphs. Spenso printing
supplies the compact `K[...]`, angled-bracket, `Σ(...)`, and truncation
notation while structured DOT uses the same underlying atoms. Typst
presentation combines Symbolica\'s Typst arithmetic mode with those
Spenso shorthands; truncation is emitted as `op("Tr")(…)`, which is
valid Typst math, while compact terminal output remains `Tr(…)`.

DOT `full_num` fields contain Typst math fragments because the drawing
template evaluates them in math mode. Per-graph renormalization `.typ`
files wrap the same fragment in a display-math document, while the
accompanying `.txt` files remain the round-trippable Symbolica
representation.

Subgraph labels must be created through the subgraph symbol factory so
every consumer receives the same symbol metadata and print behavior.

== R\* preparation with UV counterterms
<rstar-preparation>

The experimental `uv::rstar` module implements the graph-first preparation
from the unfolded form of Chetyrkin's Eq. (4.49). Its input is a connected,
1PI homogeneous massless graph, initially IR safe, and one selected internal
line. In schematic notation the counterterm is

$ Z_G = -K I_("rem") T_("soft";c,M) [R'_U(G)
  + sum_(gamma in H_c(G)) C^U_(G,gamma) B_gamma] G. $

`RStarPlan` reuses the existing UV spinney catalogue for the ordinary
preparation. The separate IR kernel enumerates strict ancestor chains of each
proper hard component containing the selected line. Its sign is
`-(-1)^forest_length`; its UV calls act from smaller supports to larger
supports on the current quotient. Quotient connectivity and 1PI status are
tested after contraction. The full hard preparation includes its overall
counterterm, which supplies the mixed UV/IR contribution.

Every counterterm call retains its support, contracted insertion slots, open
boundary labels, degree bound, and projection scope. Ordinary child poles
belong inside the parent preparation's pole projection. In a quotient
c-operation, an insertion monomial is evaluated separately, with its Laurent
coefficient and hard loop variables outside that quotient's projection.

Lower-loop counterterms continue to use the ordinary massive R operation.
`RStarPlan.evaluate_uv_children` excludes the N-loop root before constructing
the old forest and retains the selected reference mass in the child
polynomials. `MassiveUvEvaluator` applies the same forest to a decorated
quotient, preserving the existing tensor insertion and contraction machinery.
The shared Vakint bridge unfolds traces and chains before legacy sum-interface
validation, so zero antisymmetric colour factors are removed before their
apparent tensor slots are compared. The R forest, Taylor expansion, and tensor
insertion algorithms are unchanged. The added forest accessor returns the
counterterm before any enclosing global projector.

At the Vakint handoff, GammaLoop identifies its Lorentz slot dimension `dim`
with `4 - 2 epsilon` before tensor reduction, including slots on opaque source
tensors. RustRed keeps these representation labels fixed while Laurent-expanding
scalar coefficients; GammaLoop restores its slot notation after integration.
Scalar evanescent factors still participate in the pole projection.

`TaylorExpansion` operates on an explicit expression whose boundary momenta
already carry a common scaling parameter. The outer substitution is
`mu_squared -> (1-lambda^2)*M_squared`; a remaining loop momentum in
`q + lambda*p` stays unscaled. The hard Taylor operation keeps its reference
mass fixed. Partial Taylor polynomials retain their scaling powers until their
product is truncated to the parent's total degree. A child may scale inherited
mass-squared parameters by `lambda^2` before introducing its own auxiliary
mass. Inserted polynomials participate in these substitutions even when the
selected line has been contracted.

`integrate_single_mass` first uses Vakint's existing vacuum tensor reducer,
then cuts the sole massive propagator. Vakint reduces the resulting massless
p-integral; `p_integral::MassiveClosure` performs the final radial integral
before expanding its epsilon-dependent momentum power. The same configured
normalization applies to every loop, including the closure. The GammaLoop
`forcer` evaluation-method setting selects the branch's p-integral backend.
Remaining massless vacuum integrals vanish, whereas already local terms are
retained. In particular, a swallowed selected line does not justify dropping
a mixed UV/IR polynomial or a quotient UV counterterm.

Each assembled remainder requests only its complete product's poles. An
insertion coefficient with epsilon valuation `v < 0` increases the scalar
integral's required depth by `-v`, preserving finite and higher terms that can
contribute to the final pole. Scalar hard-projector factors such as `1/d` are
included before this precision decision.

`RStarPlan.counterterm` assembles the preparation with general tensor
numerators and nonnegative superficial degree. Its root and hard Taylor
bounds count the total momentum degree, including externally forced vertex
momenta. For example, a ghost self-energy has loop UV degree one but needs
total Taylor degree two to retain its external antighost derivative times
the remaining linear expansion: `T_2[p F(p)] = p T_1[F(p)]`. The physical
vertex momentum is retained, and only the remaining factor needs a
first-order expansion. External projectors are excluded from this numerator.
UV classification still uses the original loop power counting. The existing vacuum tensor
projector first expresses the hard Taylor polynomial in complete local
covariants, leaving scalar hard-loop integrals unevaluated. For example,
`(k.q)^2` becomes `k^2 q^2/d`; the scalar coefficient `k^2/d` stays outside
the quotient UV map, while the complete covariant `q^2` enters it. The same
typed tensor algebra separates these factors for bare hard terms and local
counterterms. Between successive quotient maps, only scalar epsilon powers
are extracted; the complete tensor polynomial, including its metrics,
enters the next map.

This order corrects a tensor-specific ambiguity in the unfolded summary.
Keeping unprojected hard tensor components outside a quotient's pole
projection, while inserting an already tensor-reduced local counterterm,
uses different covariant bases for the two contributions. Since
`K(d/epsilon) != d*K(1/epsilon)`, that can change the final simple pole even
when their integrated hard preparation is UV finite. The hard vacuum
projection makes their bases consistent without computing their scalar
integrals or changing the original R tensor kernels.

All lower-loop UV maps use the ordinary massive routine, while the remaining
single-mass integrals use the p-integral path. Backend availability and loop
limits are those of Vakint. This is an explicit Rust API; the existing
renormalization command still selects its established R-operation implementation.

Exact regressions use the generated Standard Model Feynman rules. They compare
two selected-line choices for a two-loop gluon self-energy, and all eight
internal lines for a three-loop nested ghost self-energy, against ordinary
massive R counterterms. The
latter has a ghost line `A-B-C-D-E-F` and gluon chords `AF`, `BE`, `CD`,
testing ghost and gluon choices and multiple successive IR UV maps.
The one-loop ghost regression also checks the external-derivative Taylor
bookkeeping explicitly. No external projector is used in these comparisons.
With the fixture's `FMFTandMATAD` normalization and additional normalization
one, the ghost evaluations give
`GC_10^6 C_A^3 delta_ab (Q0.Q1) [-1/(48 epsilon^3) + 1/(32 epsilon^2) - 1/(48 epsilon)]`.
This retains the original external momentum orientations and omits global
graph prefactors, as does the counterterm API.

The four-loop nested ghost fixture extends the line to `A-B-C-D-E-F-G-H`
with gluon chords `AH`, `BG`, `CF`, `DE`. It compares all eleven internal
lines and the automatically selected line, and requires a
three-step IR chain. This is a selected-line consistency check; it has no
independent four-loop massive reference attached.
The counterterm is
`i GC_10^8 C_A^4 delta_ab (Q0.Q1) [-1/(384 epsilon^4) + 1/(128 epsilon^3) - 19/(1536 epsilon^2) + 5/(512 epsilon)]`
in the same fixture conventions.

The source identity is K. G. Chetyrkin,
#link("https://arxiv.org/pdf/1701.08627")[arXiv:1701.08627], Eq. (4.49)
in the PDF. Section 2.3 defines the smaller-first c-operation product with
earlier Laurent coefficients outside subsequent maps. Section 4.2 filters
each forest member by strict containment of the hard support; its nested
original supports label successive contracted pieces. The PDF identity is
derived for logarithmic graphs after differentiation. The compensated mass
Taylor expansion for power divergences follows the supplied _Rstar unfolded_
summary and is checked separately against the ordinary massive R operation.

=== Reconstructing the bare pole part

The local counterterm and the complete pole part of the original graph are
different when UV subdivergences are present. For an infrared-finite graph at
off-shell momentum, `RStarPlan.pole_part` uses
`K G = -Delta_U(G) - K sum_(S != empty) Delta_U(S) G/S`.
The sum runs over the same proper UV spinneys as the ordinary preparation.
Each counterterm retains its original tensor attachments. Its reference-mass
parameter is set to zero before insertion into the physical quotient.

Only the overall local counterterm uses the R\* rearrangement. The proper
quotients retain their original external momentum and massless denominators;
they receive no hard Taylor expansion. Their loop count is lower than the
original graph's, so the propagator backend can reconstruct five-loop poles
using at most four-loop p-integrals. Insertion poles are included before
Laurent truncation, retaining the required finite and positive-order terms
of those integrals. Tensor contraction also precedes the final pole projection.
An overall UV-convergent graph has zero local counterterm but can still have
nonlocal subdivergence poles, and is treated by the same reconstruction.

The API currently requires infrared-finite massless propagator graphs at
nonzero external virtuality and the lower-loop integrals supported by Vakint.
It does not recover physical IR poles of an IR-divergent input. Global graph
prefactors and external projectors remain outside both public methods.

The five-loop checks use entries 76, 159, 169, and 203 of
#link("https://arxiv.org/src/2104.08272v1/anc/MasterExpansions.m")[`MasterExpansions.m`],
the ancillary data of
#link("https://arxiv.org/abs/2104.08272")[_Glue-and-Cut at Five Loops_].
The fixtures preserve the published edge lists, have ten unit-power internal
propagators, and use the paper's G-scheme at `Q^2 = mu^2 = 1`. Each fixture
checks all ten internal massive lines plus automatic selection. GammaLoop's
`GScheme` setting selects Vakint's exact built-in normalization. All negative
epsilon powers are compared symbolically:

- Master 159: `36 zeta(3)^2 / (5 epsilon)`.
- Master 169: `441 zeta(7) / (40 epsilon)`.
- Master 76: `4 zeta(5)/epsilon^2 + (10 zeta(6) - 34 zeta(3)^2/5)/epsilon`.
- Master 203: `6 zeta(3)/(5 epsilon^3)
  + (9 zeta(4)/5 + 12 zeta(3)/5)/epsilon^2
  + (18 zeta(4)/5 + 96 zeta(3)/5 - 23 zeta(5)/5)/epsilon`.

The first two graphs are primitive. Master 76 has one proper UV bubble;
master 203 has two disjoint UV bubbles, exercising their product spinney
as well as the individual subtractions. Their proper UV children are one-loop
bubbles. Marking a line inside a bubble also exercises four-loop massive IR
quotient counterterms through Vakint's RustRed backend in symbolic master
mode. GammaLoop selects it with `evaluation_methods = ["rustred", "forcer"]`.
The engine explicitly loads the pinned four-loop external data; one through
three loops are vendored. One inside-bubble mark per nonprimitive master is
also checked using MATAD/FMFT as an independent reduction backend.
These exact reference comparisons use
`fmft.expand_masters = true` and `fmft.susbstitute_masters = false`: FMFT's
default substitution requests numerical constants. Symbolic FMFT and MATAD
output share exact zeta and harmonic-polylogarithm representations so these
constants cancel against each other and the p-integral result before the root
pole projection. The tests do not use a five-loop integral evaluation as
an oracle: the reference coefficients are the published ancillary values.
Lower-loop analytic checks retain the external scale logarithm, the first
open-index bubble moment, and the nonlocal pole of an overall-convergent
bubble-in-kite graph. Inverse powers of the external virtuality remain scalar
invariants during tensor restoration.

=== Extracting dressed propagator insertions

#link("https://arxiv.org/pdf/1801.06084#page=4")[Equation (3.2) of
_The R\*-operation and five-loop calculations_] is an identity of bare
amplitudes. An L-loop massless two-point insertion has a common scale
`(q^2)^(-L epsilon)`. Dividing its full open tensor by L scalar bubbles
removes that scale. Replacing the original region by the scalar bubbles
and their normalized tensor coefficient therefore preserves the bare
integral. For a gluon, both `q^2 g(mu,nu)` and `q(mu) q(nu)` are retained;
individual diagrams are not assumed transverse. Fermion chains and color
ports likewise remain open until their surrounding contractions occur.

This identity does not identify individual local counterterms. In G-scheme,
a nested scalar two-loop example has
`Delta(G) = 1/(2 epsilon^2) - 1/(2 epsilon)`.
Putting `1+epsilon` on a vertex inside its one-loop child gives
`Delta((1+epsilon)G) = 1/(2 epsilon^2) - 1/epsilon`, whereas
`K((1+epsilon) Delta(G)) = 1/(2 epsilon^2)`.
The child's own pole map discards a different finite term. This discrepancy
is checked by an evaluated native R\* regression.

`PropagatorInsertionEvaluator` consequently returns only bare poles. The
original plan's `counterterm_from_pole_part` recovers
`Delta_U(G) = -K (K G + sum_(S != empty) Delta_U(S) G/S)`
using the original proper UV forest. The projected variant contracts the
complete preparation before its final pole projection. It requires a linear
root projector regular in epsilon; child tensors and child pole scopes are
unchanged.

FeynKit detects proper two-boundary 1PI regions without species restrictions.
The evaluator selects a maximal vertex-disjoint set, preferring larger
regions; a selected ancestor includes its nested insertions. Each region is
excised with an explicit ownership map, evaluated by `integrate_propagator`,
then replaced by L scalar bubbles. The coefficient and the final tensor are
transported through these maps. Original global factors remain separate.
The surrogate's bare poles are evaluated directly through four loops; at
five loops they are reconstructed with R\*. Direct evaluation avoids a
redundant surrogate subtraction forest, while recovery of the original
counterterm continues to use the original forest in either case.

For an N-loop parent, a regular normalized coefficient is retained through
`epsilon^(N-1)`, requiring the L-loop insertion through
`epsilon^(N-L-1)`. A normalized coefficient with poles, uncancelled scale
logarithms, or inverse momentum powers is rejected, since those cases need
additional integral depth or a different graph representation. Direct
insertion integrals currently support one through four loops and unit
propagator powers. Physical-cut graphs are unsupported. The original
full-graph APIs remain available.

An evaluator-local, thread-safe cache stores complete bare propagators using
the same dressed-graph isomorphism certificate as the counterterm cache below.
The requested epsilon depth is part of its key. Thus isomorphic insertions
reuse finite and higher-order terms as well as poles, with boundary indices
and momenta transported into the requesting graph.

A hit for the complete propagator returns its amplitude directly. Inserting
that amplitude into a larger graph still leaves its momentum to be integrated.
The factor `(q^2)^(-L epsilon)` induces epsilon-dependent propagator powers;
the current integer-power p-integral interface represents these by the scalar
bubbles. Caching the amplitude does not discard this momentum dependence.

=== Reusing complete UV counterterms

`CountertermCache` stores a connected graph's complete local Delta, including
all proper subtractions, before any enclosing projector or global factor.
The cache is shared by graph workers and by the original-UV and decorated
quotient calls. Concurrent requests for one entry share its computation.
A hit returns the stored tensor before convergence checking, forest construction,
Taylor expansion or vacuum integration. Overall-convergent decorated arguments
store a zero result after validating their pole-part prescription; their symbolic
degree is checked only while filling the entry.

The identity is a canonical colored incidence graph containing particle types,
propagator masses and powers, local numerator syntax and tensor connectivity.
Model and subtraction settings also belong to the key. Vertex and edge labels,
external index names and internal dummy names are not key data. The canonical
isomorphism supplies boundary momentum and tensor-index transport, including
momentum orientation; private indices are freshened when an entry is restored.
Particle topology is compared first, with self-conjugate lines such as gluons
undirected. Arbitrary routing directions are normalized in the numerator with
their exact signs; they do not become particle-edge labels.
Keeping local numerator placement distinguishes decorations whose nested pole
maps differ, including epsilon-dependent vertex factors.
Graph-owned indices are normalized before antisymmetric local rules are
compared. Custom antisymmetric expressions containing unowned private indices
can still cause conservative misses after renaming; a failed match is computed
independently.

On a miss, pole-part subtraction uses the Bogoliubov preparation as a sum over
proper spinneys. Each connected child is replaced by its cached complete Delta,
so nested children can be reused even when the parent itself is new. The
existing Taylor and vacuum integration kernels act on each prepared quotient;
consumed loop measures retain their scaling markers and every child keeps its
own pole projection. The original unfolded forest remains an independent
uncached comparison path. This aggregate recursion currently requires
pole-part subtraction on every support.

For a prepared quotient with `r` remaining loops, the cache requests `r`
Laurent terms from Vakint, so the complete insertion-and-integral product is
retained through `epsilon^(-1)`. Insertion poles and spurious reduction poles
remain in the master coefficients; the master-order planner therefore retains
the finite and positive master orders they promote into that product's poles.
Scalar `d = 4 - 2 epsilon` dependence is exposed before this planning, while
Lorentz-slot dimensions remain metadata. The final tensor contraction still
precedes pole projection. Ordinary forest finite-counterterm depths are unchanged.

=== Batching the remaining scalar integrals

Independent scalar requests from an outer remainder can share one FORCER
invocation. Each request is routed before combination, and scalar tags keep
its homogeneous channels separate. The reduced channels return to their
original massive closures: masses, propagator powers, spectator tensors and
the epsilon depth required by insertion poles remain request-specific.

The raw-output cache retains individual request keys across batches. A worker
publishes the requests it owns before waiting for another worker's requests,
so overlapping batches cannot wait on each other cyclically. Both the queued
closure inputs and the rendered FORM batches are bounded. Strict numerator
verification retains the serial path as an independent comparison.

Outer integration timing includes Taylor expansion, tensor algebra,
conversion to scalar topologies, reduction and Laurent expansion. Its nested
timers separate these stages; their elapsed times must not be added to the
inclusive outer total. FORCER subprocess timing includes startup and table
loading, while a request's backend time can also include waiting for a cached
computation owned by another worker.

=== Choosing the massive line

`RStarPlan.with_automatic_edge(graph, model, settings)` chooses an internal
line before Taylor expansion or counterterm integration. It shares the original UV catalogue
between candidates and constructs each eligible hard component's IR forest
once. `RStarPlan.new` remains available for an explicitly chosen line.

The ranking first minimizes the largest edge-dependent loop reduction.
For each surviving remainder, it cuts the marked line, removes graph bridges,
and counts loops in the remaining connected components. This is a topology
estimate, not a guarantee that the backend will factor every numerator into
independent reductions. IR quotient UV calls
also contribute their loop counts. The undecorated proper UV children are
common across the choices and do not distinguish marks by loop count; their
mass-dependent polynomials and actual costs can still differ. This prefers a
cut that splits the propagator problem into smaller loop integrals, without
ignoring a costly massive IR quotient introduced by the same cut.

Ties minimize surviving graph summands: the ordinary UV terms plus, for each
hard component, its surviving preparation terms times its number of IR forest
terms. Further ties minimize quotient UV calls and then
degree-weighted hard preparations, then prefer a line outside every triangle.
The original edge index provides a deterministic final tie-break.
`estimated_cost` exposes these counts and the triangle flag. The cost
model and evaluator share the same scaleless test: an unintegrated loop
without the massive line vanishes, but a local mixed counterterm survives.

In particular, a line outside all proper UV components has no IR correction.
This can also avoid expensive massive quotient counterterms. Term counts are
structural estimates: numerator zeros, tensor moments, cache reuse and the
cut graph's propagator-reduction difficulty can change the actual runtime.
Preserving triangles retains potential local propagator reductions, but a
graph triangle alone does not certify a Forcer reduction rule: powers and
numerators also matter. The triangle preference breaks the otherwise equal
primitive-master scores. It picks edge 1 for master 159 and edge 7 for master
169, using the edge-list numbering in the fixtures. Counting how many
triangles an edge destroys does not reliably order the remaining choices,
so the tie-break only distinguishes cutting no triangle from cutting some.

IR ancestor enumeration also discards branches with a negative total local
degree before constructing their quotient operators. If the contracted
insertion has degree at most `d(gamma)`, the decorated ancestor's degree is
at most `d(A) - d(gamma) + degree(insertion) <= d(A)`. A negative bound
therefore makes that UV map zero. This uses the total local degree, including
forced external momenta and inherited mass powers, rather than membership in
the original loop-UV catalogue. The evaluator already rejected such
convergent decorated arguments; the earlier filter avoids their preparation.

== Current Boundaries
<current-boundaries>
- Local four-dimensional and integrated counterterm generation currently
  support only `MUV` and `PolePart`. The local three-dimensional kernel
  has an `IR` branch, but integrated `IR` generation is not implemented;
  `VaccuumLimit` and `OS` are also unsupported, while `Unsubtracted` is
  expected to be filtered out before these operations.
- Parametric integrand generation currently supports final 3D output
  only. `FourD` is used by integrated renormalization internally but is
  rejected by the parametric orchestrator.
- The legacy DAG executor constructs union-shaped nodes but does not
  execute multi-parent unions. Disconnected generation therefore
  requires the hedge-poset backend.
- `compare` cannot validate disconnected unions until the legacy backend
  has a corresponding execution path.
- External systems such as RQFT may use different propagator or vertex
  sign conventions. Those graph-specific conversion factors are recorded
  next to the reference expressions in renormalization tests; they are
  not part of the internal recursive sign convention.
