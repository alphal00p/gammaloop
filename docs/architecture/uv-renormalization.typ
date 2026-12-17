= UV renormalization architecture
<uv-renormalization-architecture>
#let slash(body) = math.cancel(body, stroke: 0.55pt)
#quote(block: true)[
#strong[Scope:] Shared soft/UV preparation, CFF and vacuum LTD projection,
and component-local on-shell operations and their admitted forest histories.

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

== Symbolic values and backend boundaries
<symbolic-values-and-backend-boundaries>
Runtime edge and vertex numerators enter UV construction as
`SymbolicTensor<IndexedStructure>`. `FourDSector::atom`, aggregate local-4D
values, `FourDTerm::numerator` and canonical projection numerators retain the
same carrier. Denominator classes, source incidence and momentum provenance
remain separate ownership data. Typed addition and multiplication preserve
logical ports and the rank of zero results.

`IndexedStructure` retains canonical storage and the declared logical axis order
with an explicit abstract index on every free port. Admission rejects unresolved
ports, including scoped unresolved indices, instead of allocating labels.
Closed compact dots and chains remain valid; indexed external interfaces do not
require expanding internal tensor notation or fixing the Lorentz dimension.

Direct-3D `Integrands` keeps an Atom coefficient program beside shared
`FnMapEntry<SymbolicTensor<IndexedStructure>>` definitions. The program's
numerator-family calls stand for those tensors; treating their opaque syntax
as evidence of a scalar interface would erase that distinction. Root
prefactors, markers and scalar energy substitutions remain separate from body
algebra. Final evaluator preparation combines the referenced interfaces before
lowering them through `SymbolicTensor::into_network` to finite components.
Only completed component functions become scalar `FnMapEntry<Atom>` entries.

Symbolica's series engine and the exact CFF energy mapper borrow Atom payloads.
The caller retains the source tensor and checks each returned coefficient or
mapped expression against its interface. Vakint is an explicit Atom backend
boundary: export decodes native index syntax, and returned projected tensors
are restored and checked against their retained source interface before
dimensional algebra resumes. Projected-numerator cleanup materializes native
`AbstractIndex` syntax directly. `IntegratedCts` retains
typed pole and signed finite projections plus its loop-measure scale power.
`Series<AtomField>` is temporary calculation storage. Each completed projection
is checked against the source interface, including a vanishing projection.
Nested forests and the localizer consume those tensors directly.
Disconnected products use typed multiplication before the temporary Laurent
projection, so contracted ports and vanishing products keep the product's
established interface. Scalar marker and loop-measure coefficients do not
replace that tensor ownership.
These boundaries do not authorize distributing a graph numerator.

Symbolica seals `AtomCore`, so a downstream `SymbolicTensor` cannot implement
that trait and inherit its generic operation surface. Tensor-preserving
operations must be explicit in Idenso's API; broader trait interoperability
would require an upstream Symbolica change.

The rewriting APIs distinguish scalar algebra (`with_algebra_result`), checked
interface-preserving substitutions (`with_checked_expression`) and a genuinely
changed interface (`with_transformed_expression`). Indexed results must retain
explicit ports; matching ranks alone cannot certify their identities. Custom
tensor-valued heads must declare their tensor semantics in addition to Symbolica
linearity. Shared definitions reuse their Arc only when both value and `same_reduction_state`
agree: a no-op contraction can establish a new completion certificate without
changing the expression. Typed stage handoffs keep those facts instead of
exporting and admitting the expression again. Timing evidence belongs in the
merge-readiness record; this ownership contract makes no speedup guarantee.

== Physical loop measure
<physical-loop-measure>
The amplitude measure is $product_ell d^4 k_ell \/ \( 2 pi \)^4$. Signed CFF contours use $d q^0 \/ \( 2 pi i \)$, so each remaining CFF loop contributes $i \/ \( 2 pi \)^3$. Integrated UV subgraphs use the same Minkowski convention: `VakintSettings::additional_normalization` defaults to `"1"`; the historical `"-1"` inserted an extra minus sign per integrated loop. The standard Vakint normalization, forest subtraction signs, and causal prescriptions retain their separate meanings. A graph with $L$ loops consequently receives the same phase whether a loop is represented by CFF or by an integrated UV term.

== Dimensional numerator algebra
<dimensional-numerator-algebra>
The covariant `Local4dCts` representation retains symbolic Lorentz dimension `d`; its name does not mean that spin algebra has been evaluated at four. Analytic UV preparation reconstructs the subgraph's Feynman-rule numerator and changes its Minkowski slots to `d` before contracting metrics or evaluating ordinary closed fermion traces. The spinor trace normalization remains four. Expansion is permitted within the subgraph being analytically integrated, while the retained cograph and numerical-production numerator remain factorized.

GammaLoop invokes Idenso's Dirac algebra before and after tensor projection. Vakint sees the Lorentz slots of opaque spin tensors and performs vacuum tensor projection in `d = 4 - 2 epsilon`. Projection can create new contractions between those slots. GammaLoop must restore and simplify the projected tensors in symbolic `d`, expose their scalar dimension dependence, and only then let Vakint select scalar backend orders and form Laurent coefficients. Merely collecting the resulting gamma chains does not evaluate their contractions. No hidden dimension-dependent trace may be deferred to final four-dimensional numerical assembly. The completed analytic result is expanded before its Laurent coefficients are stored and reinserted into the cograph, so equivalent scalar-master groupings produce the same counterterm. This normalization never expands the cograph.

Restoration reattaches the Minkowski representation to numeric backend labels and symbolic native labels. Numeric backend labels become GammaLoop dummies numbered above every dummy already written in the result, and projector indices follow them; a negative or unrepresentable backend number is rejected before any index is renamed or allocated. Native abstract labels retain their source identity. Already represented slots keep their complete interface.

Before reinsertion, completed internal momentum pairs are contracted and written
as scalar products. Each integration then claims deferred ownership of its
remaining private contractions, including those kept only in the index history
of a cancelled term or of a zero result whose every sector cancels, under its
own forest node, and graph-numerator factors claim theirs under their producers.
Non-colliding private contractions stay unscoped across counterterm sums, while
factorized counterterm and cograph products wrap colliding private slot keys in
their producer scopes so independent factors never share a dummy label. Open
boundary ports remain available to the cograph, and its numerator is not
distributed.

Unresolved closed spin/Lorentz traces and internal contractions between open spin chains must report unsupported dimensional algebra. Retained free tensor slots remain a valid external basis. This avoids implicitly assigning a four-dimensional value to an evanescent operator; Sigma tensors also require a symbolic dimensional implementation before analytic UV use.

The structural residual check materializes native indices with the existing
shorthand settings and strict slot-occurrence observer. Both encoded source
dummy names and native generated dummy names remain reserved. A genuine third
compatible occurrence is still an error; changing parser index types does not
relax multiplicity or unresolved-dimensional-algebra checks.

Validated fixed physical Minkowski basis projections are admissible at this
boundary. A connection to `delta(cind(i),mink(d))` for coordinates zero through
three does not require an unrestricted D-dimensional tensor reduction. Borrowed
slot and component bounds recognize these selector leaves without rewriting
the tensor factors or their scalar D and epsilon dependence. The query validates
the original unfiltered multiplicities and scopes before excluding known momenta
and these validated selectors from pair discovery. Unknown or out-of-range
selectors and genuine summed Lorentz contractions remain visible and rejected.

The required backend depth includes epsilon poles in numerator coefficients and loop-normalization factors. Positive epsilon orders needed by enclosing UV operations are retained using the forest's loop-order bound. A backend that cannot supply the required depth must report an error instead of silently returning a shallower expansion. The Laurent-series boundary also verifies integer powers and epsilon-independent coefficients. Supported scalar mathematical functions are expanded there; unresolved opaque epsilon dependence produces an error.

When integrated counterterms are enabled, the shared UV entry inspects the
source payloads of the retained edge and vertex tensors of the current UV
subgraph before simplification. The setting `uv.lorentz_scheme` decides how a
chiral factor there is continued to `d` dimensions; the local counterterms are
evaluated in four dimensions under every scheme. Gamma5 belonging only to the
cograph or an external-state projector is outside this check.

- `conventional` (the default) rejects gamma5 and chiral projectors with
  graph, subgraph and source context, including gamma5 pairs that could
  subsequently cancel.
- `ndr` anticommutes gamma5 with every `d`-dimensional gamma matrix. It
  follows the actual spinor paths of the subgraph: the two ends of every
  internal fermion propagator and the incoming and outgoing spinor ports of
  every Dirac-bilinear vertex are joined, and fermion half-edges the subgraph
  omits are the ends of open lines. Each connected component with a chiral
  factor may have one to three loops; each chiral factor must sit on an open
  line, at most one per line and monomial. A chiral factor on a closed fermion
  loop, including an even number of gamma5 that could cancel, is refused
  before Idenso or Vakint runs, as are chiral propagators, explicit closed
  chiral traces inside a vertex and ambiguous (multi-fermion, Majorana or
  clashing-arrow) fermion flow. Vector-only closed fermion loops may accompany
  an open chiral line. In a nested forest the complete current subgraph is
  inspected, so a child's open chiral vertex that its parent closes into a loop
  is refused, while an admitted child's vertex is counted once.
- `ndr_larin` is the mixed prescription of Bernreuther et al.
  (hep-ph/0504190, Eqs. 11-15; arXiv:1611.07942, section 3.2). A subgraph
  whose chiral factors all sit on open lines is admitted and reduced exactly
  as under `ndr`, unless the complete graph closes such a line into a singlet
  current (below). A subgraph whose chiral factors all sit on closed fermion
  loops is admitted when each such connected component has one to three loops
  and one closed chiral loop, that loop carries one chiral factor per
  monomial, that factor belongs to an axial-vector current `gamma^mu gamma5`
  of a vector boson leaving the subgraph, and nothing closes between two
  vertices of that loop but at most one gluon: no other boson joins two of its
  vertices, and no part of the component off the loop, such as a dressed gluon
  or a three-gluon vertex, attaches to two or more of them without leaving the
  component. That gluon completes the one-loop QCD corrections of the closed
  current: a quark self-energy on one of its propagators, a correction of one
  of its gluon vertices, a gluon across its axial vertex and a further vertex,
  or a gluon across its axial vertex alone (below). This covers the one-loop
  `Z g g` triangle, the two-loop singlet `Z q q~` vertex that encloses it and their three-loop QCD corrections
  outside the closed current or by that one gluon, such as a gluon exchanged along the open line, a
  third gluon between the loop and the line, or a bubble or three-gluon vertex
  on the gluons that reach the line. A subgraph with chiral factors on both
  open lines and closed loops, four or more loops around a closed chiral loop,
  several closed chiral loops in one component, such as the `Z Z` or `Z Z g`
  double triangle, or several axial currents on one loop (whose Levi-Civita
  tensors would need a pairing prescription), a pseudoscalar closed-loop
  vertex, any other correction of the closed current (two gluons, a dressed
  gluon, a three-gluon vertex or an electroweak boson on the loop, or a gluon
  across the axial vertex of a loop with a further current) or a three-loop
  component around the closed loop with a degree of divergence above one, such as the `Z gamma` double triangle, is
  refused with a typed error. `ndr` keeps refusing every closed chiral loop.

  The gluon across the axial vertex forms with the two adjacent propagators a
  one-loop vertex subgraph on which the loop is cut open. Its line is therefore
  classified in the complete graph, the root of the UV wood: a line that closes
  there with exactly one vertex coupling to anything but gluons is a singlet
  current. Its vertex subgraph must have one loop, only gluons among its
  bosons and the axial current as its one chiral vertex; multiloop vertex
  corrections of a singlet current are refused. A quark loop that closes
  through two currents, such as the top line of the `Z* -> t t~` forward graph
  with the `Z` of both amplitudes, is the non-singlet line of each amplitude:
  no UV subgraph contains it, its vertex corrections keep the `ndr` algebra,
  and a closed subgraph around a correction of it is refused. In a
  forward-scattering graph, a loop that every selected Cutkosky cut crosses
  is likewise no singlet current, even with a single current: in the
  interference of the non-singlet `Z* -> t t~` amplitude with the singlet one
  through a closed `b` loop, the cut top loop carries only the `Z` of the
  former. A loop that some cut leaves closed stays a singlet current for every
  cut, because the cuts of one supergraph share one UV forest: in the
  interference of two singlet amplitudes, one cut crossing either closed top
  loop, both loops are read in Larin's form. The cross-section graph hands its
  selected cuts to the UV forests beside the cut sets of the residues
  (`CutStructure::cutkosky_cuts`). A threshold counterterm unites its cut set
  with threshold E-surfaces, which are no Cutkosky cuts: a singlet loop that one
  of them crosses keeps Larin's form, as in the integrand it subtracts.

  The other one-loop QCD corrections of the closed current need no finite
  renormalization: Larin's scheme changes only the axial vertex, so the quark
  self-energy and the `q q g` vertex keep their `ndr` (conventional)
  renormalization constants. The arc of the loop between the ends of such a
  gluon that avoids the axial vertex forms a subgraph without chiral factor,
  which keeps the conventional algebra, and the arc through the axial vertex
  has at least three quark propagators, of degree of divergence `-1` or less
  with the gluon: no UV divergent one-loop subgraph contains the axial vertex,
  so no `ndr` vertex counterterm is reinserted into the Larin trace.
- `bmhv` admits one recognized insertion: a one-loop subgraph whose only
  chiral factor is a single vertex with a current leaving the subgraph, on a
  fermion line with a vector-boson exchange, such as the QCD vertex correction
  of a `Z f f~` coupling. Every chiral monomial of that vertex must be an
  axial-vector current, with a gamma matrix carrying the Lorentz port of a
  vector boson leaving the subgraph; a pseudoscalar insertion such as the
  `G0 t t~` coupling `FFS2` is refused, because the restoration below is the
  axial-vector Ward identity. Multiloop, chiral-propagator, several-insertion,
  singlet (closed fermion loop), non-vector-exchange and non-axial-current
  subgraphs are refused with typed errors. Subgraphs without chiral factors
  keep the conventional algebra.

An `ndr` subgraph runs Idenso's NDR algebra on both sides of the Vakint
projection, with no subspace splitting: on each open line gamma5 moves to the
end, the slash of every massive propagator it passes changes sign while the
mass term keeps its sign, and the anticommuting Ward identity holds without a
finite renormalization (`Z_5^{ns} = 1`). For the one-loop QCD axial vertex the
integrated NDR counterterm equals the BMHV one with the restoration below
through `epsilon^0`.

A closed-loop `ndr_larin` subgraph lowers, in the analytic integrand only, each
closed-loop axial current to Idenso's typed Larin current
`J^mu = epsilon(mu, a, b, c) gamma^a gamma^b gamma^c / 6` before its cyclic
trace is reduced: chiral projectors become `(1 +- gamma5)/2`, `gamma^mu gamma5`
becomes `J^mu` and `gamma5 gamma^mu` becomes `-J^mu`, with the spinor row and
column of the vertex. The current equals the original product in four
dimensions, so the vector part, coupling, normalization, fermion orientation
and model Levi-Civita phase are unchanged, and the four-dimensional local
counterterms keep the original vertex. The child triangle and its enclosing
parent reach this lowering through the same complete-subgraph integrand, so
the same insertion is continued in both. Idenso's Larin algebra keeps the
`d`-dimensional Levi-Civita contractions symbolic until the Laurent expansion,
after every pole has multiplied its evanescent factor. The integrated
counterterm is the MS-bar subtraction of the Larin-continued numerator without
a finite singlet renormalization: the two-loop singlet pole
`3 C_F T_R / (2 epsilon) (alpha_s/(2 pi))^2` and the finite
`Z_5^s` restoration `3 C_F T_R / 4 (alpha_s/(2 pi))^2` of one closed flavour do
not depend on its mass, so they cancel in an anomaly-free doublet sum such as
the third-generation `t + b` contribution to `Z -> b b~`. The scheme is
qualified for such doublet sums. The same holds through three loops: every
nonvanishing admitted component around the closed axial loop has a degree of
divergence of at most one, so its overall counterterms are polynomials of at most first
degree in the loop mass, and the trace of the odd Larin current keeps only its
even powers, so no counterterm depends on it. The power-divergent one- and
two-loop components, `Z` mixing with a photon or a gluon through the closed
loop, vanish by Furry's theorem, color or the Levi-Civita tensor of one
momentum; at three loops the degree is checked. A single-flavour singlet
current remains an open extension.

The finite non-singlet renormalization of a correction across the closed
current does not cancel in the doublet: it multiplies the mass-dependent
lower-order singlet amplitude, `Z_5^{ns,(1)} (F(m_t) - F(m_b))`. The one-loop
vertex subgraph `gamma` of the current is lowered to the same Larin current as
the closed loop, which a single Dirac scheme requires: an anticommuting
counterterm reinserted into the Larin trace would differ from it at order
`epsilon`, times the poles of the enclosing loops. Its axial Dirac factor is
`(6 - d)^2`, from the two contractions of three antisymmetrized gamma matrices,
equal to the BMHV factor `(2 - dh)^2` below, so the restoration is the same:
`-4` times the terms of the `1/epsilon` residue that carry the Levi-Civita
tensor of the current, `Z_5^{ns,(1)} = -4 C_F alpha_s/(4 pi)` times the tree
current. The vector monomials carry no Levi-Civita tensor and are not
renormalized. The restored counterterm agrees with the `ndr` one through
`epsilon^0` and stays in the Larin representation in which the node of the
enclosing subgraph given `gamma` reads it. In the two-loop `Z g g` triangle
corrected by that gluon, the simple poles of the two axial nodes that close the
loop are opposite, and every counterterm of the forest is independent of the
loop mass. The finite `Z_5^{ns,(2)}` of the two-loop corrections of the
current is not implemented, which is why they are refused.

A closed chiral trace leaves Levi-Civita tensors in the four-dimensional
local counterterms, with rescaled momenta among their arguments. Before the
local-4D and direct-3D Taylor series in `t`, the tensor is distributed over the
sums and scalar factors of its vector arguments, which moves every power of `t`
outside it; the CFF numerator energy analysis treats it as multilinear, like
`dot` and the spenso projectors. The analytic Laurent coefficients keep
Idenso's `d`-dimensional Levi-Civita contractions (on the open line of the
two-loop vertex as `epsilon^{abc mu} gamma_a gamma_b gamma_c`), and the
numerical tensor library evaluates the tensor in four dimensions with
`epsilon^{0123} = -i`, the normalization of the Weyl-basis `gamma5` trace
`Tr[gamma5 gamma^a gamma^b gamma^c gamma^d] = 4 epsilon^{abcd}`.

Every counterterm of the triangle forest is independent of the triangle mass,
so in the doublet difference `F(m_t) - F(m_b)` the local and integrated
counterterms cancel point by point: that difference is independent of the UV
mass at every phase-space point. The singlet pole lies in the overall node of
the vertex; the node of the vertex given its triangle vanishes, because the
integrated triangle counterterm reinserted into the vertex cancels its local
triangle counterterm exactly.

For an admitted subgraph the analytic addback runs Idenso's BMHV algebra with
full dimension `d` and hatted dimension `dh`. The open Lorentz ports are barred
(four-dimensional) through `PiBar` embeddings, while loop momenta and internal
lines stay full. After the BMHV reduction, the barred and hatted loop-momentum
components are written through their full components and the embedding tensors,
so the Vakint tensor projection runs in `d` dimensions. The BMHV algebra then
closes the embeddings into `gbar`, `ghat` and the evanescent tag `dh`, the
barred ports are identified with their original ports, and only then are
`d = 4 - 2 epsilon` and `dh = -2 epsilon` substituted before the Laurent
expansion. A pole multiplying `dh` therefore leaves its finite remainder.

The renormalized non-singlet axial current carries the finite factor
`Z_5 = 1 - 4 C_F alpha_s/(4 pi)`, restoring the anticommuting Ward identity.
For the admitted vertex the axial part of the integrated counterterm's
`1/epsilon` residue is `C_F alpha_s/(4 pi)` times the tree insertion in Feynman
gauge, so the restoration adds `-4` times that axial residue. The BMHV Dirac
factor `(2 - dh)^2` of the axial vertex differs from the anticommuting
`(2 + dh)^2` by `-8 dh`; after restoration the axial vertex agrees with the
anticommuting result through `epsilon^0`, while the vector part is unchanged.

The generation setting `uv.project_integrated_uv_cts_onto_tensor_integrals` defaults to `true`. It selects Vakint's universal tensor kernels and isolated scalar coefficients; `false` supplies the complete numerator to the selected tensor backend. This choice is independent of backend selection: the native FeynKit tensor reducer is the default, while AlphaLoop uses FORM. Scalar-master evaluation has its own backend policy. After tensor reduction, both projection modes use the same scalar coefficient kernel, retaining loop-independent factors outside the analytic backend and restoring them before final Laurent projection. Distinct denominator topologies remain separate; both projection modes use the same GammaLoop dimensional-algebra boundaries and conservative forest epsilon depth. Positive epsilon prefactors do not reduce that depth, and final truncation removes any excess orders.

Physical fixed momentum components are lowered to contractions with fixed basis
vectors at the Vakint boundary. Spatial basis contractions retain their Minkowski
signs; repeated `cind(0)` factors are independent temporal projections, not a dummy
index occurring more than twice. Open tensor ports and powered scalar spectators
remain owned by the shared tensor interface.

== Orchestrators
<orchestrators>
`UVgenerationSettings::orchestrator` selects one of three execution
modes:

- `legacy_dag_forest` computes the established `Approximation` DAG and
  remains the reference implementation for connected graphs. It does not
  compute disconnected UV unions; those require `hedge_poset`.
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

Comparison normalization sets the Lorentz dimension to four and reversibly cooks
index syntax for checked `SymbolicTensor` admission. Colour simplification selects
only colour identities but keeps the default `Fully` structural policy, which permits
chain and trace collection. The following explicit metric/vector contraction disables
chain and trace collection for that call. Scalar-product notation is then normalized
and the original index encoding restored. Admission and normalization errors propagate
to the comparison caller. No Dirac or epsilon identity is enabled by this normalization,
and unrelated scalar coefficient factorization is retained.

Exact finite-component certificates keep the tensor's external interface while
contracting its finite entries. Scalar normalization extracts numeric content
from integer powers before protecting their bodies. Functions, fractional
powers, and guarded inverse factors remain opaque. Positive scalar powers share
their complete base with linear occurrences; a summed base remains one opaque
factor. Restoring it may expose another linear cancellation, so the same
protected pass repeats only after a strict expression-size decrease.
Completed scalar components establish the absence of tensor interfaces once per
scope, avoiding repeated subtree scans. Tensor-bearing scopes keep the existing
factor-specific checks. The positive-power lookup skips summed-base
normalization when no such base was found; neither guard isolation nor the
collected expression changes.
The shared Spenso scalar collector owns literal numeric-content extraction;
GammaLoop uses that owner at its factor-preserving boundary.
Literal numeric content uses the real rational GCD of all real and imaginary
coefficient coordinates, including implicit units. The first coefficient in
coefficient-free body order chooses a phase in `{1, -1, i, -i}` so its remaining
real part is positive and its imaginary part is nonnegative. This preserves
opposite and quarter-turned power owners without invoking Gaussian-integer GCD
or changing any symbolic factor boundary.
Numerical weights are distributed once at each current product/sum boundary,
from the bottom up. Other multiplicative factors remain intact; rewritten
scalar subtrees are not recursively revisited. This avoids repeated copying
of deep signed sums in the scalar evaluator while preserving function,
inverse-power and guarded boundaries. Common numeric content is then
extracted by the same exact rule. Both enclosing normalization loops require
strictly smaller expressions before another pass.

Each finite-component pass makes one bounded collection in repeated literal
scalar factors. Complete scalar sums are admitted only after checking their
native scalar interface. A retained sum owns its proper additive subsets,
identified by their direct coefficient-free terms; selecting both would hide
their linear relation. Distinct summed candidates with the same
coefficient-free support also leave their constituents available to the
collector; complete positive-power bases remain opaque. Unrelated product
factors stay outside the exact coefficient rows. Recomposition can expose another cancellation, so the same
deterministic pass repeats only after a strict size decrease, at most eight
times.

For a residual at fixed tensor coordinates, the test certificate can prove
a product zero by proving any one scalar factor zero. It checks the size
and scalar interface of that factor before combining its rational terms
over a common denominator. A large spectator can therefore stay intact.
For a sum of products, the certificate can also factor bounded scalar sums
and powers in a copy of each term. It accepts this proof only if the
reassembled sum fits the result-size limit and collects to exact zero.
An inconclusive proof preserves the residual and its factors. Both checks
use exact algebra and preserve graph numerator factorization.

Compact scalar collection also canonicalizes the precision metadata of an
exactly zero component in a complex floating coefficient to its nonzero
partner's precision. The nonzero component's value and precision bytes remain
unchanged. This permits exact reconstruction of expressions containing the
same numerical master coefficients without a tolerance or finite-value
rounding; it does not establish the analytic accuracy of those coefficients.
Source-frame certificates compare the independently normalized operands;
subtracting them first can itself recreate differing zero metadata.

`Graph::parametric_integrands` supplies all requested three-dimensional
representations in their configured order to the backend selected by the full
generation settings. The graph owns this operation; the requested model remains
an explicit input rather than being replaced by its stored model. Each backend
unfolds its forest once and computes the requested local four-dimensional Taylor terms and
integrated Vakint counterterms during the first selected representation pass.
The hedge-poset owner makes this prefix explicit through `prepare_four_d` before
its cut-dependent `compute` call. No prefix executes for an empty representation
list. Both phases contribute to the same measured shared-preparation time.
Subsequent passes reuse those values and rebuild the cut-dependent 3D
projection and final integrand for the selected representation. Each
completed result is extracted before the next pass replaces the transient
cut store. `compare` performs this shared preparation independently for
each backend and compares the result for every requested representation.

One bounded projection cache remains local to the graph and backend across
all requested representations, so equal canonical Taylor sectors are reused.
Exact source and native-generation cache identities retain the full generation
options, including the representation and occurrence-local bounds. Each pass
reports only its own additional shared preparation time. Cached
payloads retain their certified numerator assignment; reuse never turns
independent Taylor sources into one capacity or coefficient sum. An LTD
source contributes its complete residue sum once, with its own numerator
maps, rather than once per possible production-orientation host.

== Scheme and Computation Ownership
<scheme-and-computation-ownership>
The renormalization prescription belongs to the `Spinney`. A compute
node does not copy that policy; it stores computed values:

- the signed local four-dimensional counterterm;
- the integrated counterterm projections;
- cut-dependent local three-dimensional and final integrands.

This separation lets the same integrated result be consumed differently
without storing scheme-specific copies.

For a degree-one quark self-energy, define a fixed future-directed unit
velocity $v$, $p_("OS")=m v$, $P_sigma=(1+sigma slash(v))/2$, and
$O[X]=sum_(sigma=plus.minus 1)P_sigma X(sigma p_("OS"))$.
`uv.on_shell_subtraction_velocity` stores exact rational components and
defaults to $(1,0,0,0)$. It does not track a live component momentum.
The complete OS operation is $T_("OS")[X]=U_1[X]+O[X]-U_1[O[X]]$.
Projectors multiply on the outgoing spinor port in that order, and the
ordinary UV operation acts on both completed projected branches. The forest
minus is applied once to this complete operator. An enclosing operation acts
on the complete child, including its finite analytic coefficient.

The on-shell substitution belongs to one component. Its own incoming boundary
momentum is replaced by $sigma p_("OS")$ while the surrounding cograph keeps
its live momentum. The point retains its physical-mass dependence, so a later
UV Taylor operation scales $p_("OS")$ together with $m$. Separate point owners
must remain distinct from live cograph momenta even when their source edge or
mass symbol coincides. Exact numerator and denominator certificates retain
these component domains and fixed energy and spatial shifts.

Each four-dimensional sector stores the complete signed local expression and,
when the scheme requires it, a separate signed analytic input. An OS sector
integrates only $-V[X]=-(U_1-U_1 O)[X]$. Its local $-O[X]$ supplies the physical
mass correction; analytically adding back that physical branch would change
the mass scheme. A canonical two-loop QCD gluon parent with a completed
one-loop OS quark child has a separately certified vanishing integrated soft
jet. Only that nested family may use the parent's signed vacuum remainder
$-(U_2-U_2 S_1)[X]$ as its analytic input; its full local soft branch remains.
The bare two-loop parent retains the ordinary full analytic input. An MUV
parent above an OS child also integrates its complete local expansion: the
child's physical point scales with its mass, so the projector branches of a
degree-zero parent recombine into the vacuum child. The
ordered algebra, all-dimensional Ward derivation, independent mass/field
references, and the separate exact, local-limit and integrated validation
claims are maintained in
#link("on-shell-counterterms.typ")[On-shell massive-fermion counterterms].

Four-dimensional recursive state stores completed signed counterterm sectors
with their active component frames and frozen integrated frames. A containing
operator acts on each complete sector and extends the loop generators fixed by
its children. A spinney inherits the union of its components' loop generators;
its containing component supplies the remaining quotient directions. Surviving
child boundary momenta remain expressions in these coordinates and the current
component's external momenta. They are not additional required loop generators:
for a boundary momentum $q = r + p$, the containing soft operation scales
$p$ while retaining its loop coordinate $r$. Pure and nested terms must use a
consistent expansion basis; completed child loops cannot be redefined by an
external-momentum shift. No change of loop variables is applied to a completed
child to fit an enclosing basis.

The `has_soft_ancestry` flag records an
executed nonzero soft branch and propagates through later operators and
disconnected products; degree-zero H or a zero S branch introduces no flag.
The orchestrator validates scheme assignments before computation, while direct
`uv_limit` calls retain cheap invariant checks using this metadata. Ordinary
scheme controls are constructed explicitly in tests, without carrying a second
symbolic counterterm through production recursion. The corresponding
`has_on_shell_ancestry` flag retains the completed OS history even when a later
vacuum projection contains no explicit point; a containing IR operation must
still satisfy its topology and actual-rule Ward certificate.

== Nested soft-counterterm oracle
<nested-soft-toy>
The local-4D regression
`production_nested_toy_forest_terms_match_the_explicit_derivation` checks each
signed forest family before regrouping. The following scalar oracle makes the
physical-mass and completed-child dependence explicit. Use Minkowski products,
$V_ell = ell^2 - m^2$, $U_ell = ell^2 - M^2$, $r = k - p$,
$K = k dot.op p$, and $P = p dot.op q$, with child degree one and parent degree
two. Define

$ A = frac(k_0 + m, V_k V_r), quad C = frac(p_0, V_p V_(p + q)), quad X = A C. $

For $H = U + S - U S$, the child projections are

$ U_(gamma, 1) A = frac(k_0 + m, U_k^2) + frac(2 k_0 K, U_k^3), $
$ S_(gamma, 0) A = frac(k_0 + m, V_k^2), $
$ U_(gamma, 1) S_(gamma, 0) A = frac(k_0 + m, U_k^2). $

Thus the completed child is
$hat(A) = H_gamma A = (k_0 + m) / V_k^2 + 2 k_0 K / U_k^3$.
The soft part retains the physical mass $m$; $M$ enters through the UV part.
Write

$ A_0 = frac(k_0, U_k U_r), quad
  g_0 = frac(k_0, U_k^2) + frac(2 k_0 K, U_k^3), $
$ L_m = frac(1, V_p^2) - frac(2 P, V_p^3), quad
  Q_U = frac(4 P^2, U_p^4) - frac(q^2, U_p^3). $

Applying the parent to the bare and completed children gives the four families

$ F_nothing = frac(p_0 A, V_p V_(p + q)), quad
  F_gamma = -frac(p_0 hat(A), V_p V_(p + q)), $
$ F_Gamma = -p_0 A L_m - p_0 A_0 Q_U, quad
  F_(gamma; Gamma) = p_0 hat(A) L_m + p_0 g_0 Q_U. $

Their sum is

$ R = p_0 (A - hat(A)) (frac(1, V_p V_(p + q)) - L_m)
    + p_0 (g_0 - A_0) Q_U. $

The $g_0$ term is essential: the parent acts on the completed child, including
its UV contribution. Holding the child fixed would miss this nested term.
The test compares the four families independently and then checks their hard
and soft scaling; the regrouped sum alone cannot certify forest ownership.

== Signs and Integrated Projections
<signs-and-integrated-projections>
Each UV operation supplies its own subtraction sign. In particular, the
local four-dimensional limit constructs the next counterterm as a signed
`-T(...)` operation. Nested signs therefore arise from recursive
operation composition, not from terminal depth or parity.

For a connected counterterm, the native Laurent series is temporary calculation
storage for the signed analytic input $A$. This is the complete local expression
by default, with the OS and certified nested-IR exceptions described above.
`IntegratedCts` retains two typed physical projections with the source logical
interface, including a vanishing projection:

```text
pole projection:               negative powers of integral(A)
finite-counterterm projection: -nonnegative powers of integral(A)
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
- an `MUV`, `IR`, or `OS` dependency combines its local term with the signed finite
  counterterm;
- terminal renormalization output selects the pole or finite projection
  from the source Spinney\'s prescription;
- final three-dimensional integrand assembly always localizes the signed
  finite counterterm, regardless of the terminal prescription.

The last distinction is essential: changing terminal output policy must
not remove the finite addback required when assembling an integrable 3D
expression.

For OS this gives a local $-(O+V)$ and a normalized localized addback
$+N "Fin"[V]$, with $[N]=1$. Their integrated sum is
$-[O]-"Pole"[V]$: masses are on shell, while fields and couplings remain
MS-bar. Terminal `renormalize` output selects the finite vacuum scheme
correction; it does not export the physical OS mass term retained in the
local branch. The stored analytic series therefore must not be described
as the integral of the complete OS counterterm.

Vacuum masses carry hard weight within the component on which a Taylor operation acts. The four-dimensional route uses `mUV -> mUV/t` in its inverse-hard expansion; direct three-dimensional Taylor expansion uses `mUV -> lambda*mUV` with its forward hard scale. The auxiliary on-shell-energy deformation mass retains its separate role in the propagator rewrite.

A localized integrated contribution keeps its finite coefficient in the active expression. Its mass dependence scales when the current Taylor subgraph contains the coefficient's integrated owner, and stays fixed when the owner is disjoint. A later enclosing Taylor operation can therefore scale a coefficient that an earlier disjoint operation left fixed. Only the separate normalized localization kernel remains frozen outside all later Taylor operations.

The finite coefficient is stored as a shared numerator definition, using the existing residue-key owner to apply its component momentum map exactly once. Scalar CFF branch weights and the frozen kernel remain separate. A later cograph numerator is another shared factor; it does not absorb or remap the integrated tensor vertex. This permits open spinor coefficients to be added to local counterterms without asking scalar branch assembly to combine incompatible tensor interfaces. The localization regression checks both the scalar affine substitution and the exact product of separate finite and cograph matrices.

The direct route retains this distinction with a transient one-argument `mUV(owner)` application of the existing vacuum-mass symbol. Each connected integrated coefficient is tagged before coefficients are multiplied. The owner uses the existing subgraph encoding: Taylor expansion scales the entire mass application for a contained owner, leaves a disjoint owner unchanged, and rejects partial overlaps. `DirectSector::combine` restores physical `mUV` on output copies; stored sectors retain their owners for further forest steps. This introduces no helper, type or symbol. Four-dimensional disconnected composition already applies the Taylor operations to their own components; the retained-tensor change preserves that mass ownership and the projection signs.

Consumed loop measures are recorded separately. Writing `s = uvIntegratedLoopScale`, `IntegratedCts` projects a coefficient `C` whose integration consumed `r` loops as `C(mUV) * s^(4*r)`. The enclosing four-dimensional Taylor operation transforms `s -> s*t`, supplying `t^(4*r)` to compensate consumed loop measures without cancelling the coefficient's mass rescaling. Integration and physical projection set `s = 1`. The active denominator rewrite introduces the unscaled vacuum mass for the enclosing propagator basis.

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
Integrated coefficients have no remaining loop dependence from their
integrated components, but can retain open tensor indices. They factorize
over disjoint connected components. The stored disconnected value provides the product of
component pole projections and the product of component
finite-counterterm projections.

The aggregate is sufficient when every component uses the same terminal
prescription. At terminal use, the hedge-poset backend nevertheless
returns to the component nodes, selects each component\'s own pole or
finite projection, and only then multiplies them. This also handles
mixed prescriptions without storing scheme-specific variants of the
aggregate.

=== Direct three-dimensional local terms
<direct-three-dimensional-local-terms>
Both direct local-3D representations start from the production CFF residue
family and apply UV Taylor operations after energy integration. They share
the same transformed branch bodies. If the generalized residue map is
`{ k -> C_k }`, the orientation-parametric form is `sum_k sigma(k) C_k`,
where `sigma(k)` selects the complete key: loop map, edge map, numerator
sampling map and physical direction metadata. Taylor operations treat this
selector as opaque and act branchwise without expanding the graph numerator.
`explicit_orientation_sum_only=true` replaces the selectors by one and sums
the same bodies.

An OS operation also needs the original physical $O$ branches of its own
component. A proper component generates their residues from its original
propagators and ordered projected numerator in a compatible source frame,
then attaches the live cograph. This reuses exact numerator and denominator
certificates, including fixed energy shifts, on that physical source; it does
not construct a recursive local-4D Taylor counterterm as a fallback. A
completed proper source replays its child, including a finite prefix when
present, within that source frame. In both direct representations the complete
operation is $O[X]+U_1[X-O[X]]$ before the one forest minus. Applying a fixed
point to the entire surrounding CFF expression would violate this ownership.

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

The general replay construction operates over an arbitrary number of
components. OS adds the narrower direct-source history bounds recorded below;
these do not restrict ordinary or soft replay.

Finite prefixes enter this replay as connected coefficients with their source
owners retained. Algebraic physical-mass factors carry that owner's mass tag;
scalar logarithms remain fixed coefficients of the soft jet. An enclosing
operation promotes the tags of contained children, including children whose
loops have already been integrated. A disjoint sibling with the same mass keeps
its own tag. The normalized frozen kernels remain outside the Taylor operation.
This preserves the engineering weight of finite mass vertices without rescaling
unrelated factors in a disconnected product.

The projected local-4D route is separate: it completes the Taylor expansion in four dimensions, reconstructs the exact source occurrence graph, and certifies the signed numerator mapping and denominator reconstruction before projecting that completed term to the requested representation. CFF selects a factorized minimax EMR capacity assignment for derivative-created occurrences. Ordinary LTD retains the certified physical affine assignment without numerator-degree analysis; repeated LTD poles require bounds for exact finite sampling. Canonical denominator classes also gate the raw physical degree report, so diagnostic reporting does not reintroduce degree analysis for ordinary LTD. Direct OS reuses the original-source certificates and applies its own post-residue Taylor operations and component replay.

Final assembly retains the existing cut-keyed `Integrands` roots and shared
numerator definitions. Projected sectors complete their source-local residue sums
before the outer assembly; UV markers and tensor replacements use the existing
expression operations. CFF/from4D keeps its already-summed `SingleParametric`
construction. LTD uses the same generic evaluator builder for its complete sum,
with `SingleParametric` and `SummedFunctionMap` available when requested. The direct
CFF/from3D Taylor path keeps its existing keyed-family representation.

Requesting LTD requires local UV counterterms from expanded four-dimensional integrands and a complete orientation sum. Mixed CFF/LTD generation uses that same UV setting for both representations. Individual raised threshold residue-order coefficients may differ between CFF and LTD. Their complete contribution for each physical degenerate cut/residue must agree locally, with all pieces multiplying the same observable function grouped together. LTD threshold localization uses its own denominator factors and never reconstructs CFF to fix those individual coefficients.

== Marker Representation
<marker-representation>
UV markers are diagnostic symbolic structure. Approximation,
integration, series, and truncation are distinct canonical function
heads applied to the history of current/given subgraphs. Marker
calls remain actual arguments rather than hidden body constants, so an outer
approximation or cograph prefix updates each history before evaluator binding.
This does not distribute the numerator. Spenso printing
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

== UV profiling from the CLI
<uv-profiling-from-the-cli>
`profile ultra-violet` probes the generated integrand along rays on which one or more loop momenta are scaled to infinity. It works for both amplitudes and Local-Unitarity cross sections. The ordinary, fast invocation is:

```text
profile ultra-violet -p <process> -i <integrand>
```

By default, `--selected-limits only-divergent` is active. For each graph, this mode uses the graph's expected bare UV degrees to retain only cycle unions with degree of divergence greater than or equal to zero. It profiles each distinct cycle union once in one generated physical loop-momentum basis, preferring the generation LMB when that basis represents the cycle. Thus the default avoids the old Cartesian scan over every loop subset in every LMB while still testing every expected divergent cycle. The target cycles are enumerated on the same physical domain as UV generation: dummy edges are excluded for amplitudes; LU first removes the incoming side and then enumerates separately in the complement of every compatible exact physical cut. If the stored physical LMBs cannot represent an expected divergent cycle exactly, profiling reports an error instead of silently claiming complete coverage.

The exhaustive behavior remains available explicitly:

```text
profile ultra-violet -p <process> -i <integrand> \
  --selected-limits all
```

`all` visits every nonempty loop-coordinate subset of every generated physical LMB. The same graph-theoretic cycle may consequently appear in several rows; that repetition is intentional because this mode audits all LMB representations. Cutkosky cuts do not create duplicate rows: in LU mode they are compatibility alternatives for a limit, not an additional profiling dimension.

One graph can be selected by its name, numeric ID, or `#`-prefixed numeric ID:

```text
profile ultra-violet -p <process> -i <integrand> --graph GL0
profile ultra-violet -p <process> -i <integrand> --graph '#2'
```

For a cross section, a particular physical Cutkosky cut can additionally be selected by its edge IDs. A graph selection is required:

```text
profile ultra-violet -p <process> -i <integrand> \
  --graph GL0 --cutkosky-cut 2,5
```

`--cut-edges` is a visible alias for `--cutkosky-cut`. The edge order is immaterial. GammaLoop rejects a missing, ambiguous, or amplitude-mode cut selection and reports the available physical cuts for a missing match.

=== Physical cuts and LU residue groups
<physical-cuts-and-lu-residue-groups>
Two identities must remain distinct when propagators are raised. Several physical Cutkosky cuts can correspond to the same normalized E-surface residue. Production LU evaluates that residue group once and emits an event tagged with the group's deterministic first cut. Therefore selecting any non-representative physical cut in that group correctly projects the weight of the representative event; evaluating another independent residue would double-count the group.

The selected physical cut nevertheless remains authoritative for deciding which UV limits exist. A cycle is compatible with a cut precisely when it does not contain an edge of that cut. Consequently:

- with `--cutkosky-cut` (or `--cut-edges`), compatibility is tested against exactly the requested physical edge set, even if another raised-edge alias belongs to the same residue group;
- without a cut selection, an LU limit is retained when it is compatible with at least one exact physical cut of the graph.

The second rule applies in both selected-limit modes. In exhaustive `all` mode it means that every nonempty LMB subset which is physically compatible with at least one cut is present, while the subset is still evaluated only once as part of the graph's summed LU integrand. In `only-divergent` mode the same compatibility filter is applied before retaining the unique expected-divergent cycle representatives.

=== Result and failure summaries
<result-and-failure-summaries>
The command first prints one detailed fitted-slope table per selected graph. The final `UV limit tests` line reports the passed and total counts. If any limit fails, it is followed by one colored rounded table containing only the failures, with columns for graph, selected cut edges, LMB, fixed and scaled loop edges, orientation, and failure reason. This final table is intended to make failures actionable without searching all successful rows. `--per-orientation` is available only for the orientation-parametric, localized direct-local3D representation; it includes orientation-local fits and failures in addition to the summed fit. Selector-free explicit-sum direct local3D and projected local4D are summed representations and reject this option rather than claiming per-production-orientation finiteness.

Each finite-precision ray is first fitted over its complete scale range. A missing or non-linear fit, or an invalid sample, triggers a complete Arb reevaluation of that ray. A sample that remains invalid prevents a fit and is reported as `missing_fit`; it cannot certify a zero tail. The profiler retains only the final weighted magnitude after evaluator-owned orientation summation and any selected-cut projection, and takes its logarithm before narrowing to the regression's `f64` inputs. The reported power is then fitted on the longest high-scale suffix with at least half of the samples (and at least five) whose $R^2$ is at least `0.99`; this permits a short pre-asymptotic transient without discarding isolated points. A fit which still has no such asymptotic suffix is reported as `unstable_fit`, even when its raw slope happens to lie below the UV threshold. At least five scale points are consequently required. The minimum and maximum scale exponents must also be finite and strictly increasing, so the fitted suffix is always the large-scale end of the ray.

Some rays vanish instead of following a power law. LU rays outside every compatible cut evaluate to exact zeros. The UV tails of vacuum-subtracted thermal integrands are suppressed by their occupations: their Arb samples fall faster than any power, then underflow to exact zeros. Cross sections, and amplitudes profiled with `--allow-vanishing-missing-fits`, accept a ray without an asymptotic power-law fit when it vanishes on a high-scale suffix at least as long as the fit window. A suffix with at most one nonzero sample must end in an exact zero; an isolated nonzero sample earlier in that suffix is allowed, but a nonzero endpoint is not evidence of vanishing. Otherwise, the nonzero samples must decay along their least concave majorant in the $(log lambda, log |f|)$ plane, with any exact zeros confined to the trailing samples. That majorant must fall faster than the threshold power from its first sample, and its last segment must be the final sampled step unless only exact zeros follow. For a nonzero tail, the initial envelope bounds at the start and at two later, evenly spaced sample indices must each become at least twice as negative. This conservative finite-window heuristic requires sustained acceleration; merely meeting the DOD threshold or having one steep final step is insufficient. It is evidence for thermal exponential suppression, not a proof of asymptotic behavior. The first bound describes decay over the sampled window, while the majorant bridges isolated dips. Such a dip occurs, for example, where Arb resolves an exact cancellation of a leading occupation at one scale and exposes the smaller remainder. A tail which flattens, rises or fluctuates above the threshold-power line is still reported as `unstable_fit`, and an asymptotic power-law fit always takes precedence.

For accepted tails, tables label the sparse terminal-zero evidence as `zero tail`. A finite envelope bound is labelled `decaying tail`, with `≤` and the measured bound in the slope column. Both leave the fitted DOD and $R^2$ blank rather than interpreting non-power-law evidence as a fitted power of negative infinity. With the exemption disabled, tables retain the failure and any available fit, noting the tail evidence without accepting it. The serialized `decay_slope` retains its finite bound or `"-inf"` marker for terminal-zero evidence.

== Current Boundaries
<current-boundaries>
- Local three-dimensional, local four-dimensional, and integrated counterterms
  support `MUV`, `PolePart`, and `IR` within the supported wood assignments.
  Positive-degree `IR` uses the completed soft prescription H; degree-zero H
  reduces to U. Integrated `IR` uses the signed finite projection described above.
- Scheme validation rejects a positive-degree MUV parent containing a
  positive-degree IR child: its reduced-cograph subtraction lacks the containing
  soft branch. It also rejects IR and PolePart components in one nested or
  disconnected UV wood until their combined integrated policy is implemented.
  Components that cannot occur together in a wood do not trigger this rejection.
- A degree-one quark two-point component with equal boundary masses and an
  open outgoing spinor port supports `OS` through local 4D, its vacuum-only
  analytic correction, projected CFF and both direct 3D representations.
  The algebraic massless specialization agrees with H1. This does not impose
  OS field residues: the implemented scheme keeps fields and couplings MS-bar.
- Nested OS/OS and OS-parent/IR-child assignments are admitted. An IR parent
  above OS additionally requires a degree-two parent and the canonical-QCD
  two-loop self-energy-insertion certificate: exact comparison of actual native
  propagator and vertex tensors, equal masses and color flow. Autogenerated
  metadata alone is insufficient. The certificate does not authorize arbitrary
  modified numerators or a higher-loop mixed history.
- The projected local-4D route also admits an OS parent over a completed MUV
  child of any degree, a degree-zero MUV parent over a completed OS child, and
  disconnected OS/MUV and OS/IR pairs. Each disconnected factor is its complete
  recursive counterterm, so the union contains local/local, local/frozen,
  frozen/local and frozen/frozen products, and its terminal projections are
  selected per component. Both direct 3D representations reject these
  histories with a typed error. A degree-two MUV parent over a one-loop OS
  child is admitted on the projected route only for the two-loop insertion
  with the canonical-QCD Ward certificate above. It applies $U$ to the
  vacuum child and the frozen addback, and the zero-integral soft jet
  $S-U S$ to the child's on-shell remainder; its analytic input is the vacuum
  child alone. Other positive-degree MUV parents over OS, and every
  OS/PolePart combination (which would need pole-times-positive-epsilon
  reconstruction), remain rejected. The CFF projection of this soft branch,
  like that of the IR parent over OS, carries the exact denominator
  reconstruction certificate. The physical NNLO massive-bottom forward graphs
  generate only admitted mixed relations. The N3LO building-block census
  admits every history except the degree-one $gamma g g$ bottom triangle over
  OS, which has no Ward certificate; see the
  #link("on-shell-counterterms.typ")[OS design and validation note].
- Direct OS source replay admits a primitive one-loop component, the complete
  paired graph domain, or a proper two-loop component with exactly one
  classified connected proper descendant that is a degree-one one-loop OS
  component. Other proper multiloop histories are rejected. Direct disconnected
  OS replay admits at most two primitive one-loop OS components; a disjoint
  multiloop component or three OS factors requires the projected route. These
  are implementation admission bounds, not a claim that arbitrary larger
  graphs satisfy the independent validation gates in the
  #link("on-shell-counterterms.typ")[OS design and validation note].
- `Unsubtracted` is
  expected to be filtered out before these operations. These checks are skipped
  when UV subtraction itself is disabled.
- Parametric integrand generation currently supports final 3D output
  only. `FourD` is used by integrated renormalization internally but is
  rejected by the parametric orchestrator.
- The parametric orchestrator receives the full generation settings so
  wood construction can see the medium. It rejects
  `local_uv_cts_from_expanded_4d_integrands` for medium modes and vacuum
  subtraction; their thermal-weight ownership is documented in
  #link("architecture-current.typ#3-2-three-dimensional-representations-and-numerator-energy-ownership")[the current architecture].
- LTD is vacuum-only and uses the projected local-4D route. Direct local-3D Taylor
  subtraction and orientation-local evaluation remain CFF-only.
- The legacy DAG executor constructs union-shaped nodes but does not
  execute multi-parent unions. Disconnected generation therefore
  requires the hedge-poset backend.
- `compare` cannot validate disconnected unions until the legacy backend
  has a corresponding execution path.
- External systems such as RQFT may use different propagator or vertex
  sign conventions. Those graph-specific conversion factors are recorded
  next to the reference expressions in renormalization tests; they are
  not part of the internal recursive sign convention.
