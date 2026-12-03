# Massless propagator integrals (p-integrals) in vakint: binding interface

Status: binding M1 interface (2026-11-03). Implementation agents follow it; a deviation needs a recorded decision.
Code vocabulary: `src/p_integral.rs` (registry data and shared types, compiled and tested).
Scope: 1L-4L massless single-scale propagator integrals with Forcer coverage; 5L is next and must not be blocked.
Out of scope: R*, massive p-integrals, tensor p-integrals (open loop indices or loop momenta contracted with
spectator vectors), non-integer user powers.

Ownership in M1:
- frontend agent: sections 1-3 (input, inference, normalization, registry, catalogue, matching, routing, DOT);
- Forcer agent: sections 4-5 (vendoring, FORM 5 detection, `EvaluationMethod::Forcer`, the shared p-finalizer,
  the p-master table, `LoopNormalizationFactor::GScheme`);
- RustRed agents: section 6 (M2).
- Both vakint agents share `src/p_integral.rs`: extend it, never renumber `P_FAMILIES`.

## 1. Atom syntax

A p-integral is an ordinary vakint integral:

```text
numerator * topo(prop(id, edge(a, b), momentum, 0, power) * ...)
```

- Momentum: a linear combination of loop momenta `k(j)` and exactly one external head `p(i)`, for any
  `i >= 1`.
  - `edge(a, b)` means the momentum flows from `a` to `b`, as for vacuum integrals.
  - At every vertex `v`, `balance(v) = sum(out) - sum(in)`. The integral is valid only if
    `balance = +p(i)` at one vertex (where q enters), `-p(i)` at one other vertex (where q leaves), and `0` everywhere
    else.
  - Prop ids are distinct integers (positive by convention; the DOT ingress uses FeynKit edge ids) and need not be
    contiguous; vertex ids are nonnegative integers.
- Mass: the literal `0` in every prop.
- Power: an integer. `power <= 0` pinches the line, and a negative power becomes a numerator factor.
- Numerator: a polynomial in `dot(k(j),k(l))`, `dot(k(j),p(i))`, `dot(p(i),p(i))` (or the contracted index form
  `k(j,mu)*p(i,mu)`), with any ε- or parameter-dependent scalar coefficients.
  - Other external vectors `p(m)`, `m != i`, may appear only in loop-momentum-free factors.
  - Reciprocal line squares (`p_integral::reciprocal`). Supported, and only this: a reciprocal of a product of powers
    of squares of lines of the family or of the user's graph, `1/(λ·dot(q,q)^m)^n` (any written form whose expansion is
    that, dot or contracted-index spelling, `λ` an exact rational of any size, `q` a line momentum up to sign, any
    `m >= 1`, any current power of that line). It is absorbed term by term before keys are collected: the numerator is
    split by its vector of reciprocal powers and each part becomes a request on the same family with that line raised
    by `n·m`, times `λ^-n` (with propagators `1/dot(q,q)^a` no sign arises). A reciprocal whose base expands to a
    nonzero loop-free value is that value's reciprocal (a spectator). Lines with equal squares (equal or opposite
    momenta, merged by normalization) are one class: its aggregate initial power and aggregate shift decide, in either
    order of the lines. Everything else is a typed refusal (`InvalidNumerator`, naming the factor), never a value: an
    identically zero base, a loop-dependent reciprocal that is no line square, a loop-dependent base to a non-integer
    power. Every line power of a request is checked at the request boundary (the absorption and the split): an absolute
    power above `2^20` is refused as out of range, never wrapped or negated.
  - Zeros decided from the topology (normalization of a graph scaleless by its powers or of a massless vacuum graph, a
    scaleless sector of the split, the direct reader's scaleless cut, on the public, ordinary-closure, direct-closure
    and strict-boundary entries alike). Such a zero is returned only when all of the following hold; otherwise the
    input is refused with a typed error:
    - the graph data are validated: integer ids, vertices and powers, line momenta integer combinations of `k(j)` and
      (p-integrals) one `p(i)` with integer labels; a massless vacuum line carries loop momenta alone (momentum
      conservation is not required there: the scaling argument does not use it);
    - every loop momentum of the numerator is bound: a `k(j)` carried by a line of that graph (on a closure, routed
      onto the cut's lines);
    - the numerator is domain-valid: no non-finite number anywhere (coefficients, exponents, function and vector
      arguments), and no base of a power that is not a positive integer is identically zero over a common denominator
      in the rational algebra (`1/((1+t)^2-t^2-2t-1)`, `1/(s/(x+1)-s(x-1)/(x^2-1))` are refused; a generic symbol
      such as `1/x` is an admissible denominator);
    - the residual is a polynomial in the bound loop momenta with loop-free spectators (a reciprocal of a pinched line
      can lift the graph first, `reciprocal::lift_graph`: a term whose raised graph is scaleless vanishes, the pinched
      classes are raised by the largest shift of the other terms and each term is multiplied by the line squares it
      lacks), or, on a massless vacuum graph, its only loop-dependent denominators are products of powers of squares
      of that graph's own lines (`reciprocal::certify_vacuum`). A general homogeneous denominator (`1/dot(k(1),k(2))^2`
      on the sunset, `1/(dot(k(1),k(1))+dot(k(2),k(2)))`) is refused: homogeneity alone does not define such an
      integral. (Review 4 narrowed the vacuum rule to line squares; homogeneous non-line quadrics evaluated to zero at
      `b58c8c7a95`.)
  - Analytic line markers: `ep(q,m)` and its explicit power `(-dot(q,q)/μ²)^(-m ε)` (section "Epsilon-raised
    propagators") are recognised before the polynomial certificate of a scaleless cut and go to their evaluator
    (`raised_cut` on the ordinary path, `evaluate_raised_direct` on the strict boundary; the direct reader declines
    them), with the same value on the direct batch, the evaluated strict boundary and block sources.
  - No guaranteed support: a reciprocal of the square of a momentum that is no line of the user's graph. At the
    request level it matches when the family completion that normalization selects (from the graph's lines alone)
    has that line, and is refused by name otherwise, so of two symmetric inputs one may evaluate and the other be
    refused; a completion-only match that evaluates is a correct value. To guarantee the match, declare the line in
    the graph at power 0 (`P2L(p(1),1,1,0,0,1)` times `1/dot(k(1)+p(1),k(1)+p(1))`, not the three-line sunset
    `k(1), k(2), k(1)+k(2)+p(1)` times the same reciprocal).
  - A loop-dependent factor to a non-integer power (for example `dot(k(1),p(1))^(1/2)`) is refused as a
    "reciprocal numerator factor ... non-integer power" (before this feature: "tensor p-integrals are not supported
    yet"); the error variant (`InvalidNumerator`) is unchanged.
  - Cost for polynomial numerators (what was measured, nothing more): in the folded RustRed path a request served
    by the request memo is not scanned for reciprocals (the memo holds only reciprocal-free requests, and it is
    consulted first); a missed request is scanned once, one pass over the parsed numerator, measured at 0.020-0.023 s
    for each 6.1-7.1 MB parsed numerator of the 43753 replay (a single-threaded scan, on a heavily loaded host; an
    extrapolation gives a few tenths of a second per 100 MB parsed, beside a split that costs seconds). The unfolded
    reduction, the single-request Forcer entry and the public normalization of a pinched or scaleless graph also
    scan once per request; a scaleless cut of the direct reader certifies its numerator once (once per block for the
    remainder boundary), and the split (`parts::split_with`) certifies the whole numerator of every request whose
    sector is scaleless by its powers, once per such request (a pass that ends at the first non-polynomial factor; a
    non-scaleless request is not scanned there). The non-finite check of the scalar admission runs inside its
    existing visitor and adds no pass. End-to-end timings of the cleared 43753 request (cold and warm, alternating with the base)
    did not resolve a difference: the host's load varied them by up to tenfold.
- Metric: vakint's Minkowski metric (+,-,-,-). Propagators are `1/(k_e^2)^a`. The Euclidean scale is
  `Q^2 = -dot(p(i),p(i))`, which is positive for spacelike `p(i)`.
- Short form: `topo(NAME(±p(i), a_1, ..., a_N))`.
  - `NAME` is a family of section 2, the `a_n` are the integer powers of its N lines in canonical order (`0` pinches
    a line), and the canonical `p(1)` is the first argument.
  - ISP powers never appear in the short form: ISPs go in the numerator, as dot products.

Example, the 2-loop kite with one dot and a rank-2 numerator in the user's own routing, with q written as `p(3)`:

```text
dot(k(1),p(3))^2 * topo(prop(1,edge(1,3),k(1),0,2)*prop(2,edge(1,4),p(3)-k(1),0,1)
  *prop(3,edge(3,4),k(2),0,1)*prop(4,edge(3,2),k(1)-k(2),0,1)*prop(5,edge(4,2),p(3)-k(1)+k(2),0,1))
```

Kind inference (no flag):
- The integral is a p-integral (`IntegralKind::Propagator`) iff some prop momentum contains a head `p(_)`, or its
  short-form head is a p family name. Otherwise it is a vacuum integral (`IntegralKind::Vacuum`), exactly as today.
- This is unambiguous: no vacuum topology has `p` in its prop momenta, and the vacuum `UNKNOWN` matcher refuses them.
  The Atom therefore stays self-describing without a flag argument.
- Out of domain (M1 review F1): a `topo` with `p` in its momenta that is well formed but not a p-integral vakint
  covers is an unknown integral under `allow_unknown_integrals` (the default), like any integral vakint does not know,
  and an error (items 1, 2, 4 and 8 below) otherwise. Out of domain means: a massive line (item 1), several external
  heads (item 2), a non-integer power (item 4), more than four loops or a graph outside the registry (item 8). The
  unknown integral is `topo(UNKNOWN(...))` of the long form (after the exact normalization of items 5-6 when only item
  8 applies); its momenta keep `p(i)` (only this fallback admits them; at base 64090b527 the `UNKNOWN` matcher refused
  `p` heads) and its loop count is the number of `k(j)`. The `UNKNOWN` matcher needs the prop ids `1..N`: an input
  whose ids have a gap, also when the normalization merged a line that is not the last one, fails closed with that
  matcher's error ("UNKNOWN integrals must have propagator ids ranging from 1 to ..."). No backend evaluates an
  unknown integral with `p(i)` (pySecDec takes external momenta only in numerators), so evaluating it, or matching
  the `topo(UNKNOWN(...))` output again, is the error "out-of-domain p-integral (...): an unknown integral with an
  external momentum p(i), which no backend evaluates"; `to_canonical` passes it through once. `Vakint::tensor_reduce`
  refuses it with the same error: a vacuum projection of its numerator would be wrong, and zero at odd rank.
  `Vakint::evaluate` reports this error whatever the numerator, with one exception: an input with a tree line and a
  float coefficient may stop earlier at `MalformedGraph` (the input coefficients are staged on the raw graph), which
  is an error all the same. `Vakint::evaluate_integral` does not canonicalize, so a raw input reports it for item 8,
  and the error of its own item for items 1, 2 and 4; no evaluation method is reached. A short form out
  of domain (a non-integer power) is no unknown integral and keeps its error. Malformed inputs (not a `prop`, a bad edge or vertex id, repeated prop ids, no external head,
  broken momentum conservation, a loop-count mismatch, a momentum that is not an integer combination of heads, a
  non-unimodular routing) are errors under any setting, also when the input is out of domain as well: malformed
  wins, every structural check runs before an out-of-domain reason is returned. With several external heads,
  conservation means that every vertex balance is free of `k(j)` (the heads injected at a vertex are arbitrary).
  A non-unimodular routing of a graph in the registry is rejected by its affine routing (Matching); for an
  out-of-domain input or a graph outside the registry it is checked on the chords of a spanning tree (their loop
  momentum coefficients must have determinant ±1). The numerator of an unknown integral is not inspected (as for a
  vacuum `UNKNOWN`): a tensor numerator is an error (item 7) only on a p-integral in the domain.
- In code: `p_integral::input::PRejection { OutOfDomain(String), Malformed(VakintError) }`; the fallback is
  `Topologies::match_propagator(input, allow_unknown_integrals)`.
- Inference lives in `p_integral::infer_kind(integral: AtomView) -> Result<IntegralKind, VakintError>`.
  `Vakint::match_topologies_for_settings` dispatches on it before any vacuum or five-loop matcher runs.

Validation, in this order. Every error is `VakintError::InvalidIntegralFormat("p-integral: ...")` unless stated.
The order is that of the checks, not of the reports: the out-of-domain reasons (items 1, 2, the non-integer power of
item 4) are only recorded, and reported after the structural checks passed (malformed wins, see "Out of domain"):
1. A nonzero mass in any prop: "p-integrals are massless; prop {id} has mass {m}".
2. More than one external head, e.g. `p(1)` and `p(2)`: "a p-integral has one external momentum; found {heads}".
   A sum `p(1)+p(2)` injected at one vertex is rejected the same way: define `q` as a single head.
3. Vertex balances not of the form above: "momentum conservation: {vertex} -> {balance}". With several heads
   (item 2, out of domain), a vertex balance that contains a loop momentum.
4. Non-integer power: "powers must be integers". A cycle rank different from the number of distinct `k(j)` heads:
   "the routing does not match the graph's loop count".
5. Normalization (exact, before matching):
   - a. A line whose momentum has no loop momentum (it carries only `±p(i)`) is a tree factor. It becomes the
     numerator factor `dot(p(i),p(i))^(-a)`, and the line is contracted.
   - b. Lines with identical quadrics (`q_e^2` equal after expansion) merge into the lowest id, adding their powers.
   - c. Lines with `power <= 0` are contracted (their vertices merge). A negative power multiplies the numerator by
     `dot(q_e,q_e)^(-a)` in the user's momenta.
6. Scaleless check, which gives an exact `0` term and is not an error. After normalization the integral vanishes iff:
   - the two external vertices coincide; or
   - a self-loop remains; or
   - a vertex `v` separates the graph into a component that contains neither external vertex.

   The same rule also makes a vacuum `topo` with every mass literally `0` and no `p` exactly zero.
7. Numerator: an open loop index, or a loop momentum contracted with `p(m)`, `m != i`, gives
   `VakintError::InvalidNumerator("p-integral: tensor p-integrals are not supported yet: ...")`.
   The tensor prepass (`tensor_reduce_for_evaluation`) must not project p-integral terms; it only puts them in
   scalar-product form.
8. More than 4 loops, or a graph that is in no catalogue (section 2): `VakintError::UnreckognizedIntegral`, with the
   note "p-integral not covered by the 1L-4L registry", without `allow_unknown_integrals`; with it, the unknown
   integral of "Out of domain" above (after its routing passed the unimodularity check).

## 2. Topology registry and matching

### Families

Families: cut one edge orbit of every (L+1)-loop cubic vacuum graph that has no 1- or 2-edge cut. This gives
1 / 1 / 3 / 11 families at 1 / 2 / 3 / 4 loops, frozen in `p_integral::P_FAMILIES`. The generator lives in
`tools/p_integral_registry/`; its 4L tops match Forcer's named top-level topologies one to one.

| name | L | Forcer | vacuum parent, cut edge orbit | lines | ISPs |
|---|---|---|---|---|---|
| `P1L` | 1 | - | 2L sunset | 2 | - |
| `P2L` | 2 | - | 3L tetrahedron K4 (orbit 6) | 5 | - |
| `P3L_LA` | 3 | (Mincer LA) | 4L prism, a rung (3) | 8 | (k(1)-k(2))^2 |
| `P3L_BE` | 3 | (Mincer BE) | 4L prism, a triangle edge (6) | 8 | (k(2)-p(1))^2 |
| `P3L_NO` | 3 | (Mincer NO) | 4L K3,3 (9) | 8 | (k(1)-k(2))^2 |
| `P4L_LA4` | 4 | la4 | 5L graph A, edge 25 (1) | 11 | (k(1)-k(2))^2, (k(1)-k(3))^2, (k(2)-k(3))^2 |
| `P4L_J1` | 4 | j1 | graph A, edge 01 (2) | 11 | (k(1)-k(3))^2, (k(2)-p(1))^2, (k(3)-p(1))^2 |
| `P4L_J2` | 4 | j2 | graph A, edge 02 (4) | 11 | (k(1)-k(2))^2, (k(1)-p(1))^2, (k(2)-p(1))^2 |
| `P4L_J4` | 4 | j4 | graph B, edge 36 (6) | 11 | (k(1)-k(4))^2, (k(2)-k(4))^2, (k(1)-p(1))^2 |
| `P4L_J5` | 4 | j5 | graph A, edge 03 (4) | 11 | (k(1)-k(2))^2, (k(1)-k(3))^2, (k(3)-p(1))^2 |
| `P4L_J6` | 4 | j6 | graph A, edge 34 (1) | 11 | (k(1)-k(3))^2, (k(1)-k(4))^2, (k(4)-p(1))^2 |
| `P4L_J11` | 4 | j11 | graph B, edge 03 (3) | 11 | (k(1)-k(2))^2, (k(1)-k(3))^2, (k(2)-k(3))^2 |
| `P4L_HAHA` | 4 | haha | cube Q3 (12) | 11 | (k(1)-k(2))^2, (k(1)-k(4))^2, (k(2)-p(1))^2 |
| `P4L_NO1` | 4 | no1 | Wagner M8, a rim edge (8) | 11 | (k(1)-k(2))^2, (k(1)-k(3))^2, (k(2)-p(1))^2 |
| `P4L_NO2` | 4 | no2 | Wagner M8, a spoke (4) | 11 | (k(1)-k(2))^2, (k(2)-k(3))^2, (k(3)-p(1))^2 |
| `P4L_NO3` | 4 | no3 | graph B, edge 01 (3) | 11 | (k(2)-k(3))^2, (k(1)-p(1))^2, (k(3)-p(1))^2 |

Graph A has edges {01,02,03,12,14,25,34,36,47,56,57,67}. Graph B has edges {01,02,03,12,14,25,36,37,46,47,56,57}.

Canonical routing (the `lines` long form of each entry):
- q (`p(1)`) enters at vertex 1 and leaves at vertex 2. The lines carrying `p(1)` form one path between them.
- Line `i <= L` carries `k(i)` alone; the other lines are BFS-tree lines. Coefficients are in {-1,0,1}.
- ISPs are greedy, in the order (differences of two loop momenta, then k(i)-p(1)). The family denominators are the
  lines followed by the ISPs. This order is the RustRed slot order.
- Three `src/p_integral.rs` tests pin the counts, the q flow and the completeness of the scalar products.

### Registry code

Extend the vacuum code; do not duplicate it:
- Add `Topology::Propagator(Integral)`, a distinct variant, so that no vacuum backend can claim a p-family by
  loop count.
- Add the constructor `Integral::new_propagator(family: &PFamilyData)`.
  - It admits `p(1)` in momenta and mass `0`, and its short pattern is `NAME(p1_, pow1_, ..., powN_)`.
  - `applicable_evaluation_methods` is `[RustRed, Forcer]`.
- `Topologies::generate_topologies()` appends the 16 families with no contraction entries: the catalogue covers
  pinches.
- Admit external heads in `Graph::new_from_atom`, `canonicalize_lmb` (the loop-id check counts `k` heads only) and
  `get_individual_momenta`.

### Catalogue

Add `PCatalogue`, modelled on `FiveLoopCatalogue` / `momentum_mapping`, built lazily per loop count and shared
behind `OnceLock`:
- For each family and each line subset S, contract S. Drop scaleless results (rule of section 1, item 6).
- Key: the Symbolica `CanonicalForm` of the contracted multigraph, with the two external vertices coloured alike
  (q reversal is a symmetry).
- Value: `(family index, sorted S, vertex map)`. The first family in table order wins, then the lexicographically
  smallest S. This is deterministic.
- 4L size: 11 x 2^11 = 22,528 contractions.
- At 5L (64 x 2^14 ≈ 1 M) eager enumeration is not affordable. The catalogue API must allow a shipped index or an
  on-demand search, and nothing may assume eager enumeration.
- Implemented (frontend, M1): the catalogue is split into strata of one loop count and one line count, each built
  under its own `OnceLock` on first lookup. A lookup builds only its stratum (at 5L, inputs with few pinches touch
  small strata), and a shipped index can replace one stratum without changing callers.

### Matching

Matching of a normalized input:
1. Look up the canonical form of the input graph.
   - Implemented: the input is first labelled canonically with its powers as edge colours, and that labelled graph
     is then keyed without powers. The line correspondence thus depends only on the (graph, powers) isomorphism
     class: reroutings, edge flips, q reversal and head renaming give identical canonical output, and vertex
     relabelings do too unless an automorphism preserves the powers (then the outputs are equivalent).
2. Read off the line correspondence (try each assignment of parallel lines) and the orientation `σ`.
   `σ = +1` iff the user's in-vertex maps to canonical vertex 1. Parallel lines are assigned in order of power.
3. Solve the affine routing (below).
4. Build `ReplacementRules`:
   - `canonical_topology = Topology::Propagator(family)`;
   - `canonical_expression_substitutions`: `pow(n)` -> the matched power (`0` for pinched lines),
     `p(1) -> σ·p(i)`;
   - `numerator_substitutions`: `k(j,idx___)` -> its image;
   - `edge_ids_canonical_to_input_map`;
   - a new field `propagator: Option<PropagatorWitness>`. The witness also carries `powers` (the matched power of
     every canonical line, 0 for pinched ones), so the glue reads the backend `powers` and `external`
     (`canonical_external() = σ·p(i)`) from it directly.
5. No graph match: as section 1 item 8 (`UnreckognizedIntegral` without `allow_unknown_integrals`, with it the
   unknown integral). There is no quadric-search fallback in M1. Normalization (merging
   identical quadrics, contracting pinched lines) turns self-energy-insertion graphs into contractions of the tops.
   The census test of section 7 proves coverage, and any uncovered graph is added as a new data family, never as
   special code.

### Affine routing

Extend `routing.rs`; the vacuum call is the `None` case:

```rust
pub(crate) struct AffineRouting {
    /// (input k(j), image Σ M_jl k(l) + c_j·p_user), M integer with |det M| = 1.
    pub images: Vec<(Atom, Atom)>,
    /// The canonical p(1) is external_sign·p_user.
    pub external_sign: i8,
}
pub(crate) fn input_loop_momenta_in_canonical_basis_affine(
    equations: &[(Atom, Atom)],          // (input line momentum, ± canonical line momentum)
    external: Option<(&Atom, &Atom, i8)>, // (user head p(i), canonical head p(1), σ from the vertex map)
) -> Result<AffineRouting, VakintError>;
```

Algorithm:
1. Substitute `p(1) -> σ·p_user` in the canonical momenta, with σ taken from the vertex map.
2. Solve for the input loop momenta on an independent set of lines, treating `p_user` as known.
3. Check every line up to its sign and `|det M| = 1`.
4. Search the line signs as today. If no sign choice works, retry with `-σ` before failing.
   Implemented order: written orientations with `σ`, then with `-σ`, then the line-sign search with `σ` and `-σ`.
   An input already written in the family routing (every line equal to its oriented image) keeps its loop momenta.

The canonical numerator is the user numerator with these images; it keeps the user's head `p(i)`. It is returned
as an expanded polynomial in `dot(k(j),k(l))`, `dot(k(j),p(i))` and `dot(p(i),p(i))`.

`Vakint::to_canonical` returns the family long form with matched powers (zero-power lines kept) and `σ·p(i)`, or the
short form `NAME(σ·p(i), a_1..a_N)`.

## 3. DOT ingress (HEPKit / FeynKit conventions)

Input: a compact FeynKit DOT with exactly two dangling legs, written as invisible endpoint nodes:

```text
digraph p2l_kite {
  exte0 [style=invis]; exte1 [style=invis];
  exte0 -> v1 [id=0 particle="phi"];
  v2 -> exte1 [id=1 particle="phi"];
  v2 -> v4 [id=2 particle="phi" lmb_id=0];
  v3 -> v4 [id=3 particle="phi" lmb_id=1];
  v4 -> v1 [id=4 particle="phi"];
  v3 -> v2 [id=5 particle="phi"];
  v1 -> v3 [id=6 particle="phi" power=2];
}
```

`VakintExpression::from_diagram` extension, behind the `feynkit-ingress` feature:
- It accepts uncut diagrams with exactly two external legs. Every internal denominator must be massless after
  `parameter_substitutions`.
- `p(1)` is the momentum flowing into the graph through the external leg with the smallest edge id. It is derived
  from that leg's stored signature, whichever external FeynKit chose as dependent.
- Leg particle and orientation (both legs incoming is allowed) only fix that sign.
- The new option `DiagramIntegralOptions::external_momentum: Option<Atom>` renames `p(1)` (it must be a bare
  `p(i)`).
- `external_momenta` (spectators) must be empty for p-graphs in M1.
- Powers, physical slots, contraction and numerator handling are unchanged. FeynKit `P(0)` scalar products in the
  numerator map to `p(1)` products. Implemented: every graph line is written as a `prop` with its power, zero and
  negative ones included, and the ordinary normalization of section 1 (tree lines, merged quadrics, contractions,
  scaleless zero) applies to the resulting Atom exactly as to a written one.

Export: `p_integral::to_dot(integral: AtomView, particle: &str) -> Result<String, VakintError>`.
- Input: a p-integral `topo` with nonnegative powers and no tree line: zero-power lines are contracted and repeated
  quadrics merged first (section 1, item 5); anything that needs a numerator factor, or is scaleless, is rejected.
- It writes the DOT above: `exte0 -> v{in}`, `v{out} -> exte1`, one edge per line with `power=a` when `a != 1`,
  and `lmb_id` on the lines that carry a single `k(j)`. Numerators are not exported.
- Test model: one scalar `phi` with vertices of valence 3 to 10 (fixture `tests/fixtures/phi_p_graphs.json`).

Round trip:
- `atom -> to_dot -> FeynmanDiagram::from_dot -> from_diagram` gives an atom with the same family, sector, witness
  sign convention and identical Retain-mode results.
- `dot -> atom -> dot -> atom` is a fixed point after the first export.

## 4. Normalization and output

Definition (Minkowski, as for vacuum):

```text
I = [F]^L ∫ ∏_j d^d k_j  N(k, q) / ∏_e (k_e^2)^(a_e),    d = 4 - 2ε
```

- `F` is `VakintSettings::integral_normalization_factor`. One setting serves vacuum and p-integrals: an expression
  may mix both, and the measure must be common.
- Wick rotation gives `I = [F·i·π^(d/2)]^L (-1)^(Σa + r) I_E`.
  - `I_E` uses the measure `d^d k_E/π^(d/2)` and Euclidean props.
  - `r` is the degree of a numerator monomial in Minkowski scalar products, `q·q` included.
- `I_E = (Q^2)^(w - Lε) (εG(1,1))^L C_G(ε)`, where:
  - `Q^2 = -dot(p(i),p(i))`;
  - `w = 2L - Σa + r` (an integer);
  - `G(1,1) = Γ(ε)Γ(1-ε)^2/Γ(2-2ε)`;
  - `C_G` is the G-scheme value at `Q^2 = 1`. This is exactly Forcer's normalization, checked by probe: the bubble
    is `GschemeConstants(0,0) = 1/ε`.

Backend boundary (`p_integral::ReducedPropagatorValue`): every backend returns, per homogeneous part,
`scale_power = w` and `reduced = (-1)^(Σa+r) C_G`:
- `reduced` is exact in ε, in the common p-master basis:
  - `vakint::PMaster(name)`: Forcer's `Master(name)`, e.g. `no1`, `haha`, `t105`, `fastar2`;
  - `vakint::PG(x1,x2)`, with `x1 >= x2 >= 0`: Forcer's `GschemeConstants(x1,x2)`, which is exactly
    `(1+x1+x2)·G(1+x1ε, 1+x2ε)/(ε G(1,1))`, with
    `G(a,b) = Γ(a+b-d/2)Γ(d/2-a)Γ(d/2-b)/(Γ(a)Γ(b)Γ(d-a-b))`. This was checked numerically against the
    `G10` and `G20` expansions of Masters.prc.
- Coefficients are rational in ε.

Shared p-finalizer (`p_integral::finalize::finalize(values, loops, external, settings, master_mode, backend)`, owned
by the Forcer agent, used by both backends; `backend` names the backend in `MissingMasterOrders` reports):

```text
I = Σ_w [F·i·π^(d/2)·εG(1,1)]^L · (-dot(p,p))^w · (-dot(p,p)/mursq)^(-Lε) · mursq^(-Lε) · reduced_w
```

- The explicit `(Q^2/μ^2)^(-Lε)` factor is kept separate from `(μ^2)^(-Lε)`. This mirrors the vacuum's
  `logmUVmu`/`log_mu_sq` split: normalizations that carry `exp(log_mu_sq)^(ε L)` (MSbar, GScheme) cancel
  `mursq^(-Lε)` symbolically.
- Master modes are identical to RustRed's (`RustRedMasterMode`):
  - `Retain`: exact, masters symbolic, no expansion;
  - `Symbolic`: expanded, `PG` expanded exactly, `PMaster` replaced by its exact Masters.prc coefficients with the
    constants symbolic (`zeta(n)`, `MZV(...)`), as RustRed's `Symbolic` mode substitutes exact master formulas;
  - `Numerical`: `PG` from exact Γ series; `PMaster` from the table, with `Oep` tails.
- `Symbolic` and `Numerical` expand in ε through `number_of_terms_in_epsilon_expansion - L - 1` and finish with
  `truncation_guard::ensure_known_orders`. The numerical constants are evaluated by the caller's numerical boundary
  (`EvaluationMethod::numerical_output`), as for the other backends.
- The expansion (`p_integral/laurent.rs`) writes every master monomial as
  `rational(ε) × exp(Σ log Γ(1+cε) + scale logarithms) × PMaster(ε)` and multiplies the three Laurent series with
  expanded coefficients, each to the depth the others' valuations require. Symbolica's generic series of the Γ
  products took minutes for one 4L ε^0 coefficient; this takes milliseconds.
- Logs appear as `log(-dot(p(i),p(i))/mursq)`, always in dot notation. The polynomial factors follow
  `use_dot_product_notation`.

New normalization `LoopNormalizationFactor::GScheme`:
- The per-loop factor is `(i·π^(d/2))^(-1) · exp(log_mu_sq)^ε / (ε G(1,1))`, built in `to_atom` from exact Γ
  functions. Custom strings still exclude Γ.
- With it, `I = (-1)^(Σa+r)·(Q^2)^w·(Q^2/μ^2)^(-Lε)·C_G`: the Forcer G-scheme value at `Q^2 = μ^2`.
- The default normalization stays `pySecDec`, as for vacuum.

p-master table (`PMaster` values):
- It is parsed once (`OnceLock`) from the vendored `form_src/forcer/forcer/Masters.prc` (the verbatim upstream file
  is the single source).
- `id Master(name) = Σ ep^k*(...)`, where `+ep^K*(ALARMname)` becomes `ε^K·Oep(K, PMaster(name))`.
- Constant map:
  - `z2..z12` -> `zeta(n)`;
  - `z5z3` -> `MZV(5,3)`, `z7z3` -> `MZV(7,3)`, `z5z3z3` -> `MZV(5,3,3)`, `z9z3` -> `MZV(9,3)`,
    `z6z4z1z1` -> `MZV(6,4,1,1)`.
- `vakint::MZV(n_1,...,n_k)` is a new built-in constant, `Σ_{m_1>...>m_k>=1} ∏ m_i^(-n_i)` (Forcer/datamine
  convention). Its exact definition (inspection) is the GPL `(-1)^k G(0^(n_1-1),1,...,0^(n_k-1),1; 1)`. Symbolica's
  GPL evaluator stops at weight six, so numerically `MZV(...)` becomes the evaluable terminal
  `MZVvalue(mzv_indices(...))` of `p_integral/mzv.rs` (Hölder convolution at 1/2, any weight and precision).
- Pinned by tests: `MZV(5,3) = 0.03770767298484754401130478229...`, and `ζ(5)ζ(3) = MZV(5,3) + MZV(3,5) + ζ(8)`
  numerically.
- The table is built in (the Forcer backend must work without external data). Masters.prc is under the vendoring
  permission.

Exact backend comparison:
- Retain-mode results are compared in the tag basis (`p_integral::compare::tag_basis`, section 6): `PG` and
  `PGamma` factors become products of `Γ(1+mε)`, then the coefficients of the monomials `Π Γ(1+mε)^e × Π PMaster`
  are compared: `(c_A - c_B).together() == 0`.
- Numerical results are compared at `p(i) = (0,0,0,1)` (`Q^2 = 1`) and `mursq = 1`, to `1e-30` relative.
- Both backends share the same finalizer, so a disagreement is a reduction disagreement.

## 5. Backend contract

Each backend implements:

```rust
fn reduce_p(family: &PFamilyData, powers: &[i64], canonical_numerator: AtomView,
            external: &Atom, settings: &VakintSettings) -> Result<Vec<ReducedPropagatorValue>, VakintError>
```

Inputs:
- `powers` is in canonical line order (0 = pinched, all >= 0 after normalization).
- `canonical_numerator` is a scalar polynomial in canonical `k(j)` and the user head.
- `external` is the canonical `p(1)` written in the user head, `σ·p(i)`.
- These are independent of `ReplacementRules`, so the backends can be built in parallel with the frontend. The
  glue reads them from the witness: `ReplacementRules::propagator_request(numerator)` returns the
  `PropagatorRequest { family, powers, canonical_numerator, external }` that `Vakint::forcer_evaluate` passes to
  `reduce_p` and the finalizer.

Results are exact in ε. Expansion, normalization, master substitution and the `Oep` guard happen only in the shared
finalizer.

### Forcer backend (`EvaluationMethod::Forcer(ForcerOptions)`; `ForcerOptions { master_mode }`)

Wiring:
- `supports`: `Topology::Propagator` with `1 <= L <= 4`, and FORM >= 5 at `form_exe_path` (a per-process probe,
  `lib.rs::forcer_form_probe`): a host without FORM 5 never runs Forcer code. `validate_settings` requires FORM 5
  up front only when the evaluation order is Forcer alone; in a mixed order Forcer then simply supports nothing.
- `dependencies() = [VakintDependency::Forcer]`: FORM at `form_exe_path` with version `>= 5.0.0`
  (`MINIMAL_FORCER_FORM_VERSION`), probed once per process like FORM today.
- `EvaluationOrder::all()` = [RustRed, Forcer, AlphaLoop, MATAD, FMFT, PySecDec]. `available()` drops Forcer without
  FORM 5. Add `EvaluationOrder::forcer_only()`. Python accepts `"forcer"`.
- `CitationSource::Forcer` cites arXiv:1704.06650 and the Zenodo DOI.
- An explicit Forcer request without FORM 5 is the new
  `VakintError::ForcerUnavailable { form_exe_path, reason }`:
  > "the Forcer backend (massless propagator integrals) needs FORM >= 5.0.0, but '{form_exe_path}' {reason}.
  > Install FORM 5 (https://github.com/form-dev/form) and expose it through PATH, FORM_PATH or form_exe_path."
  The same error replaces `NoEvaluationMethodFound` when no method of the order evaluates a p-integral and FORM 5 is
  missing (Forcer is the only p-integral backend until RustRed ships p data).

Vendoring:
- `crates/vakint/form_src/forcer/`: verbatim upstream `forcer.h` and the 19 files of `forcer/` from
  benruijl/forcer `68a30bf` (`68a30bfb2aec3672a2f674ca8666bfc970105e24`), unmodified. vakint never calls
  `gschemeexpand` or `msbarexpand`, so the depth patch of the study copy is not needed.
- `build.rs` embeds the files gzip-compressed (flate2 build-dependency; ~1.1 MB instead of 9.6 MB).
- At runtime they are materialized once per process into `<temporary_directory|TMPDIR>/vakint-forcer-68a30bf-<uid>/`
  (atomic rename) and symlinked into each FORM run directory. FORM includes `forcer.h` from there, so the directory
  is reused only when it is a private (mode 0700, not a link) directory of the current user holding byte for byte
  the embedded sources; anything else (a directory planted by another user of a shared /tmp, a damaged copy) is
  ignored and the sources go to a fresh private directory of the process.

`form_src/forcer/NOTICE` (exact content):

```text
Forcer: a FORM program for massless four-loop propagator integrals.
Authors: Ben Ruijl, Takahiro Ueda, Jos Vermaseren (ERC Advanced Grant 320651, HEPGAME).
Upstream: https://github.com/benruijl/forcer, commit 68a30bfb2aec3672a2f674ca8666bfc970105e24 (vendored unmodified).
Reference: B. Ruijl, T. Ueda, J.A.M. Vermaseren, arXiv:1704.06650; Zenodo DOI 10.5281/zenodo.1043944.
Masters.prc expansions follow R.N. Lee, A.V. Smirnov, V.A. Smirnov, arXiv:1108.0732.
The upstream repository carries no LICENSE file. These sources are redistributed inside vakint with the
permission of the Forcer authors (Ben Ruijl, collaborator), granted on 2026-11-03.
```

Input generation:
- The input is the uncontracted (cubic) family graph, a top-level Forcer topology: Forcer momenta `p1..pN` are all
  the family lines in canonical order, oriented as the canonical edges. `Q` is the canonical `p(1)`.
- One `vx(...)` per family vertex: `+p` for incoming lines, `-p` for outgoing lines, `Q` at vertex 1 and `-Q` at
  vertex 2.
- Propagators are written `1/(pj.pj)^a` for the positive-power lines only. A pinched line keeps its place in the
  vertices without a propagator, and Forcer's own reduction hands the sector over to its subtopology.
- Never contract the pinched lines: Forcer matches the input only against its own topologies, whose vertices carry
  at most four momenta, and silently drops any other input (a wrong zero). Contracted sectors have vertices with
  five or six momenta for 3700 of the 4703 non-scaleless sectors of the registry (3L: 97, 4L: 3606).
- Fail closed: Forcer's warning `the following diagram did not match a topology` on standard output is the error
  `VakintError::ForcerUnrecognizedTopology`, never a zero.
- The canonical `k(j)` are solved in line momenta and `Q` (a pinched loop line is solved through the remaining
  lines).
- The numerator becomes FORM dot products (`p1.p3`, `Q.p2`, `Q.Q`). It is split by degree `r` into separate
  `Local F{r}` expressions, because Forcer sets `Q.Q = 1`.
- Template `templates/run_forcer.txt`: `#include- forcer.h`, the locals, `#call Forcer()` (exact, no expansion),
  then `#write` per local.
- Run `form` when `n_cores = 1`, otherwise the sibling `tform -w{n_cores}` (fall back to `form`).

Output parsing:
- `rat(a,b)` -> `a/b`, `ep` -> ε, `GschemeConstants(x1,x2)` -> `PG(x1,x2)`, `Master(n)` -> `PMaster(n)`.
- Any other symbol is a `FormOutputParsingError`.
- Each part becomes `ReducedPropagatorValue { scale_power: 2L-Σa+r, reduced: (-1)^(Σa+r)·parsed }`.
- Measured (FORM 5.0.0, one core): a 4L `haha` with a rank-2 numerator, exact, takes 5.1 s and 31 MB.

### RustRed backend

`EvaluationMethod::RustRed`, unchanged options (`master_mode`); no new option, setting or Python API:
- `supports` (structural): `Topology::Propagator` with `1 <= L <= 4`.
- `has_data` for a p-integral: the engine's RustRed p library (section 6) has a scope containing `L`. RustRed is
  the default for 1L-4L p-integrals whenever its library is available; Forcer is the fallback. Without a library
  for `L` the p-integral goes to the next method of the order, Forcer, exactly as 4L vacuum yields to FMFT. When no other
  method supports it either, the error stays `ForcerUnavailable` (no FORM 5) or `NoEvaluationMethodFound`: RustRed
  is never chosen for a p-integral it has no library for (`Vakint::evaluation_method` falls back to RustRed only to
  report missing vacuum data), on the expression path and the term path alike.
- It returns the same `ReducedPropagatorValue`s as Forcer and uses the same finalizer; see section 6.

## 6. RustRed backend (one RustRed p library program: 1L-3L built in, 1L-4L from vakint-external-data)

Code: `src/rustred_evaluation/p_integral.rs` (dispatch, lowering, rendering), `src/rustred_evaluation/p_data.rs`
(the library of an engine), RustRed's `rustred::propagator` (the library program, plan M2 sections 3-4). Crate entry
points of `rustred_evaluation::p_integral`: `supports` and `has_p_data` (dispatch), `evaluate_ordered_batch` (a batch
of matched contributions, finalized) and `reduce_requests` (backend requests in, the reduced values per external head
and scale power out, before the finalizer: the level at which tests compare with Forcer's `combine_parts`).

The library program:
- RustRed reduces p-integrals with ONE library program per release scope (a range of loop counts): one census of
  owner classes over all families of the scope, one rule cascade (Forcer's: insertion, series-parallel, carpet,
  triangle, custom owners), one step cache for every loop count. Its identity is `PLibrary::identity()`, the scope
  and every `P_*` version constant of RustRed; no digest.
- An engine takes its library from, in this order:
  1. a library injected into the engine (`Vakint::inject_p_library`, hidden from the documentation; tests inject
     RustRed's one-loop reference library `rustred::propagator::testing::one_loop_reference_library()`);
  2. the external data the engine loaded (`load_external_data`): the directory `<root>/p/p-library-<a>-<b>/` written
     by `rustred p-package` for the scope `a..=b`, loaded through `rustred_app::propagator::load_p_library`
     (`PLibrarySource::Directory`). Exactly one library directory may exist under `p/`; a `p/` area without one, with
     several, or holding a file or a symlink in their place is an error, and so is a library whose scope differs
     from its directory name;
  3. else the library the external data's `p_integral/` area lists (`<root>/p_integral/p-library-<a>-<b>/`, an entry
     of `libraries` in `p_integral/manifest.json`; see "Four-loop library" below): how vakint-external-data ships the
     scope 1-4 library;
  4. the built-in 1L-3L library embedded from `data/p/` (`PLibrarySource::Memory`; see "Built-in library" below).
- Every library is checked once before first use: the coefficient context is `{d}`; every vakint family of the
  scope has a top presentation (`PLibrary::top_presentation(P_FAMILIES[i].name)`) whose line slots are vakint's
  canonical lines in order (momenta up to an overall sign, no eps units), followed by ISP slots only; every
  terminal maps onto `1` or a Forcer master that `Masters.prc` tabulates (without a basis map only the unit
  terminal may exist). Any failure is a typed error, never a silent fallback to Forcer.
- A `p/` area that is present but broken counts as data: its p-integrals fail closed with its error.

Built-in library:
- `data/p/p-library-1-3/` is the directory `rustred p-package --max-loops 3` writes at the pinned RustRed revision
  (scope 1-3: the 5 vakint tops of 1-3 loops, 43 DAG nodes, the Custom owners NO and t1star05, the basis layer
  `layer/p-layer.json` onto Forcer's masters `no` and `t105`; 54 files, about 0.9 MB). `data/p/manifest.json`
  (schema `vakint.p-data.v1`) records the library directory, its identity and versions (copied from its
  `library.json`) and every file with its size and sha256. `build.rs` embeds `data/p/` with the vendored data; the
  vacuum `data/manifest.json` and loop packs do not change.
- On first use the embedded files are checked against the manifest (a missing, extra or altered file fails) and
  loaded once per process through `load_p_library(PLibrarySource::Memory)`, without re-running the descent
  certificate: `rustred p-package` certified the files when it wrote them (it loads its output back with the
  certificate), their sha256 pins them, and the shipping tests compare them with the current RustRed assembly. The
  library's identity must be the manifest's.
- Default order: `EvaluationOrder::all()` puts RustRed before Forcer, so with the built-in library alone 1L-3L
  p-integrals go to RustRed and 4L p-integrals (outside its scope) to Forcer. Massive closures
  (`p_integral::MassiveClosure`) follow the same dispatch.
- Fail closed: a `p/` area of the loaded external data that cannot be resolved (no or several library directories,
  a file or symlink in their place) counts as data for every loop count, so its error also stops 4L p-integrals
  from going to Forcer. A built-in library that fails its checks fails every p-integral of its scope.
- Regeneration (after a RustRed pin that changes a `P_*` version or the assembly): run `rustred p-package
  --max-loops 3 --out crates/vakint/data/p/p-library-1-3` with the pinned RustRed, then rewrite the manifest with
  `VAKINT_P_DATA=write` on the test `the_p_data_manifest_lists_the_shipped_library_files`
  (`tests/p_library_shipping_tests.rs`). The shipping tests check the versions and identity against RustRed, the
  shipped families against vakint's and RustRed's, the library against `assemble_p_package` with the shipped Custom
  payloads (`equivalent_p_libraries`, never bytes), the DAG keys against `rustred_topology` run in vakint's build
  (graphica skew), and the terminals against `{1, PMaster(no), PMaster(t105)}`.

p master catalogue (five-loop masters; `p_integral/master_catalogue.rs`):
- Version 2 (schema `vakint.p-master-catalogue.v2`, `P_MASTER_CATALOGUE_VERSION = 2`; version 1 files are still read)
  adds, per master, `unknown_through` (file default `unknown_through_default`; the last EXPECTED order) and
  `placeholder` masters without coefficients: orders `known_through+1..=unknown_through` become the exact symbols
  `UNKNOWN(symbol, k)`, ALARM (`Oep`) starts at `unknown_through + 1`. A result containing UNKNOWN symbols is the
  typed error `UnknownMasterCoefficients` (every (master id, order) that entered it) unless the setting
  `allow_unknown_master_coefficients` (Python keyword of the same name) keeps them. Its default is taken from
  `VAKINT_ALLOW_UNKNOWN_MASTER_COEFFICIENTS` when the settings are built: `1`, `true`, `on` or `allow` (trimmed, any
  case) make it true; any other value, or no variable, make it false. An explicit setting or keyword wins. ALARM is always
  `MissingMasterOrders`. Depth bound and design: the six-loop R* beta function needs every five-loop p-integral
  through ε^0, so a master is needed through the deepest pole of its reduction coefficients; the uniform default is
  `unknown_through_default: 12` (largest pole seen 11, valid runs <= 9), with ALARM as the fail-closed guard beyond.
- A catalogue file (schema `vakint.p-master-catalogue.v1`, version constant `P_MASTER_CATALOGUE_VERSION = 1`,
  normalisation `g-scheme` = the `C_G` above) lists masters (`id`, `symbol` rendered `PMaster(symbol)`, `loops`,
  `graph`, `leading_order`, exact or numerical coefficients with `significant_digits`, `unknown_from`) and the map of
  RustRed residual terminals `PResidual(node, k..)` onto them (`status` `mapped` with a combination exact in `d`,
  `unmapped`, or `additional` for the extra terminals of boxed nodes).
- `finalize::finalize_with(.., PMasterSource)` substitutes catalogue masters through their known depth plus
  `ε^k·Oep(k, PMaster(symbol))`, so the vacuum guards apply one to one: required orders and spurious poles through
  `MissingMasterOrders` (backend label with the data version and the request), masters declared without
  coefficients (`PMasterCatalogueError::MissingCoefficients`), undeclared masters, unmapped terminals, numerical-only
  coefficients in Symbolic mode, and digits below `run_time_decimal_precision` or without validated digits
  (`PMasterCatalogueError::Digits`). Retain only warns and keeps unmapped terminals as `PResidual`.
- No catalogue ships yet (Retain-only five-loop p-integrals first): without one, Symbolic and Numerical refuse a
  `PResidual` with `PMasterCatalogueError::NoCatalogue`. `tools/p_integral_registry/ggppss_catalogue.py` converts
  vakint-external-data's `p_integral/masters/5L-ggppss/masters.jsonl` (281 masters, exact through the first
  undetermined order) and merges a terminal map. `PMasterSource::forcer()` is the unchanged 1L-4L path.

Four-loop library:
- RustRed is the default for 1L-4L p-integrals whenever its library is available; Forcer is the fallback. The
  library of scope 1-4 is reachable through vakint-external-data's `p_integral` branch (not yet released): after
  `load_external_data` of such a checkout, 4L p-integrals go to RustRed. Any other library whose scope includes four
  loops does the same: a package named by `VAKINT_P_LIBRARY` or `load_p_library_directory`, or a
  `p/p-library-<a>-<b>` directory of a loaded checkout (used before the library listed in its `p_integral/` area).
  Without such a library 4L stays on Forcer. There is no
  order code: the dispatch asks only whether the engine's library covers `L` (`has_p_data`).
- The library is `rustred p-package --max-loops 4 --reuse-custom <owners>` at the pinned RustRed: the 16 vakint tops
  of 1-4 loops (all eleven 4L families), 438 DAG nodes with Forcer's actions (the four diamond nodes d384, d394, d399
  and no3 as Custom owners), 25 Custom owners with their stored LP counts, and the basis layer onto Forcer's 16
  masters (`P_BASIS_MASTERS_1_TO_4`: no, t105 and the 14 four-loop masters). 470 files, about 50 MB raw, the largest
  `census.json` at about 22.6 MB, so no file needs compression or splitting (the area's per-file rule: below 100 MB,
  compressed or split above 50 MB). It does not fit the vakint crate (crates.io limit about 10 MB), so it is not
  vendored (user ruling, 2026-11-09).
- vakint-external-data lists it in `p_integral/manifest.json` as `{"directory": "p-library-1-4", "schema":
  "rustred.p-owner-library.v1", "scope": [1, 4], "identity": <PLibrary::identity()>, "files": {<path>: {"sha256",
  "bytes"}}}` (`tools/p_integral_area.py stage-library --package <dir>`); the root key pins the area manifest by
  sha256. vakint adopts exactly one listed library of the supported `P_LIBRARY_SCHEMA`: each file is checked against
  its entry, the library loads without re-running the descent certificate (as the built-in one) and must carry the
  identity its entry records. An unlisted library directory, an entry of another schema and an area manifest of
  another schema are ignored with one stderr line each; a listed supported library that fails a check fails every
  p-integral of its scope closed, never falls back to the built-in library or to Forcer.
- One program per engine: the listed 1-4 library supersedes the built-in 1-3 library for every loop count (one stderr
  line when it loads), so 1L-3L inputs reduce in the 1-4 program too, with the same values. It loads once per process
  (about 4 s, mostly the family decode of the 4L nodes, against about 0.13 s for 1-3).
- Fail closed after selection: a 4L input that the library does not cover is a typed error naming the integral;
  there is no Forcer retry after a RustRed error (a silent retry would hide a coverage hole).
- Tests: `p_integrals_go_to_rustred_within_the_library_scope_else_to_forcer` (the dispatch with and without a listed
  4L library), `the_default_path_with_external_data_matches_forcer_at_four_loops` (the default path through
  `load_external_data` against frozen Forcer values; needs `VAKINT_TEST_P_LIBRARY_1_4`), the ignored
  `the_one_to_four_library_regenerates_from_its_payloads` (certificate, LP recount, assembly) and the four-loop
  Tier A battery against Forcer (full profile).
- Regeneration (after a RustRed pin that changes a `P_*` version or the assembly): `rustred p-package --max-loops 4
  --reuse-custom <owners> --out <dir>`, then `tools/p_integral_area.py stage-library --package <dir> --replace` and a
  re-prepared shipped cache (below) in one data commit of vakint-external-data.

Evaluation (`p_integral::evaluate_ordered_batch`):
- The matched p contributions of one loop count and master mode form one ordered batch (key: loop count, master
  mode), kept in a map of their own next to the vacuum batches, whose keys and order are unchanged; the p batches run
  after the vacuum batches and are labelled `<L>L / <mode> / p` in the progress monitor. The direct entry points
  (`EvaluationMethod::evaluate_integral`, `VakintTerm::evaluate_integral`) run the same path with one contribution.
- Each contribution's backend request (section 5) is split by the shared `p_integral::parts` (the split Forcer
  renders): homogeneous parts with scale power `w`, the non-rational coefficient and a polynomial in the canonical
  scalar products `k(i)·k(j)` and `k(i)·Q`. A scaleless sector is an exact zero.
- Channels: (loop count, external head `p(i)`, `w`, non-rational coefficient). All families of the loop count share
  one request per channel (one frontier); different `w` or coefficients never share one, so the coefficient
  context stays `{d}` for the `Z_p(d)` replay.
- Lowering: every scalar product of a monomial is the top presentation's affine form in its slots
  (`Presentation::express_scalar_product`, Minkowski with `q·q = -1`); a slot factor `D_s^m` lowers the slot power by
  `m`. The line slots carry the positive line powers (a negative power is already a numerator factor of the part),
  ISPs appear at negative powers. Inputs are `(top presentation, IntegralKey over lines then ISPs, rational
  coefficient)`.
- One `PReductionRequest` per channel: `arithmetic = settings.rustred_ordered_weight_arithmetic()` (default
  `modular_polynomial`, the `Z_p(d)` replay; `exact` gives the same result), `scheduler = ordered_scheduler(settings)`
  (`n_cores` threads), the library's step cache under the settings' `ordered_cache`, `uncovered = Reject`,
  `onto_masters = true`, the native reduction limits. The request runs inside a reduction-math timing span. A key
  the library does not cover (`PError::Uncovered`, `MissingOwner`) fails closed with an error that names the vakint
  integrals of the channel (family and line powers, e.g. `P2L(1,1,1,1,1)`) next to RustRed's owner class and key.
- Request-level concurrency (`VakintSettings::p_request_concurrency`, `PRequestConcurrency`; default: one request
  after another, as above). With `max_in_flight = K > 1` (and a Symbolica license) the requests of one
  `reduce_folded_channels` call, and in stage d) the requests of every context of the capture as one list, run up to
  `K` at once, each on its own thread; the requests in flight hold at most `n_cores` RustRed threads together. By
  default each request takes its share of the free threads by its estimated cost (input entries weighted by the loop
  count; largest first; at least one, at most `MAX_AUTO_THREADS_PER_REQUEST` = 32, and at most twice its share of
  all threads by its part of the remaining cost), the requests started when no other can start sharing every free
  thread; `threads_per_request = T` fixes `T` (then `in flight × T ≤ n_cores`). An ordered weight arithmetic with a
  fixed worker count gets at most the request's threads. A memory budget `memory_budget_bytes` bounds the peak: every
  request carries a reserve, `request_memory_bytes` when set, else its input entries (the `(key, coefficient)` rows
  over every basis) times `request_memory_per_input_bytes` (default 3 KiB) plus `request_memory_per_input_thread_bytes`
  (default 320 B) per RustRed thread beyond the first, at least 64 MiB: a request's peak grows with its threads (its
  replay runs on all of them). Measured on the four-loop requests of two hard five-loop buckets: 1.0 to 2.4 kB per
  entry at one thread, 0.06 to 0.24 kB more per entry and thread (the largest request, 12.9 million entries: 28 GiB
  at one thread, about 73 GiB at 14 and 93 GiB at 23). A request starts only while the resident memory plus the
  reserves of every request in flight and its own at one thread stay within the budget, and the threads it gets are
  then lowered, from the request holding the most, until the reserves fit (the resident memory already holds the
  growth of the requests in flight, so this errs on the safe side); while the largest waiting request does not fit,
  smaller ones that fit start. The peak stays within the
  budget as long as no request outgrows its reserve and nothing else in the process grows. A request that outgrows its
  reserve is neither stopped nor slowed: the peak then exceeds the budget by what the requests in flight grew beyond
  their reserves (the trace below records each request's reserve and the resident memory during it; inputs whose
  requests grow more per entry need a larger `request_memory_per_input_bytes` or a fixed `request_memory_bytes`). One
  request always runs, so a request whose reserve alone exceeds the budget runs alone. Requests start largest first and their results are
  assembled in the fixed request order: values, captures, digests and record texts equal the sequential run's for
  every completion order (RustRed's results do not depend on its thread count); the request statistics too, except
  RustRed's work counters and, with `capture_readers > 1`, the order of the requests within a context (both below).
  On a failure (an error or a panic) the requests after the first failed one in request order are not started, the
  earlier ones finish, and that first failure is returned (an error) or raised (a panic), as on the sequential path;
  requests after it may have run, which leaves only cache entries behind. With checkpoints, the
  channel replay or the tangent-field sweep (`rustred_p_sweep`, which groups a call's channels by presentation) the
  call stays sequential. A bucket job (`stages::run_bucket_directory` / `run_bucket_manifest`)
  then also reads and parses its captures on `capture_readers` threads (default `n_cores`), at most four per reader
  ahead of the merge, which still absorbs them one at a time in file order, and combines the parts of the merge that
  grow with every capture (remnant value, dispositions, provenance) once at the end: the merged capture and the merge
  report are the sequential ones. Parsing on several threads registers new symbols (e.g. spectator symbols) in
  another order than a sequential read, so the channels of a context are ordered differently in memory and their
  requests are sent, and listed in the statistics, in another order within the context, as after a sequential read
  of the files in another order; values, written captures and series are unaffected. `capture_readers = 1` keeps the
  sequential order. The per-request work counters (`rule_applications`, ...) depend on which request computed a
  shared step of the in-memory step cache first, so they change with the execution order; values never do. `VAKINT_P_REQUEST_TRACE=<file>`
  appends one JSON line per concurrent request (start, end, threads, reserve, calling-thread CPU, resident memory),
  one per call (requests held back by the memory budget, peak reserves) and one per merge (mode, shards, wall, push
  and finish seconds): diagnostics only. `stage_bucket` exposes the setting as `--requests-in-flight K
  [--threads-per-request T] [--memory-budget-gib M [--request-memory-gib R | --request-memory-per-input-kib P
  [--request-memory-per-input-thread-kib Q]]] [--capture-readers C]`.
- The result is `(εG(1,1))^-L Σ c·I_M(x)` at `Q² = 1` (plan convention C3), which is exactly `reduced =
  (-1)^(Σa+r)·C_G`: the part's Wick sign `(-1)^(Σa+r)` belongs to the Forcer path only and is never applied again.
  Terms are rendered as `Σ coefficient(d = 4-2ε) · Π PGamma(m)^e · (1 | PMaster(name))` (convention C4), where
  `vakint::PGamma(m) = Γ(1+mε)`; the coefficient of each tag and master is one simplified rational function of `ε`.
  A residual terminal, an untabulated master or a nonzero condition that vanishes at `d = 4-2ε` fails closed.
- The values of each (loop count, external head) are finalized by the shared p-finalizer with the backend name
  `RustRed` (normalization, `(Q²)^w`, Laurent expansion and the `Oep` guard; Retain keeps `PGamma` and `PMaster`
  symbolic). The finalized batch joins the expression without RustRed's vacuum master substitution; Numerical mode
  goes through the same numerical boundary as Forcer's values.
- Exact comparison with Forcer uses the tag basis (`p_integral::compare::tag_basis`): `PG` and `PGamma` are both
  products of `Γ(1+mε)` with rational coefficients in `ε`.

Step cache:
- One Ordered step cache per library program, shared by every loop count of its scope, in the engine's
  `ordered_cache` settings (off, read-only, read-write; in memory or under `directory`).
- Its directory under `directory` is a textual rendering of the library identity: `p-library-<a>-<b>_<value>_...`
  with the value of every `P_*` version constant and of RustRed's `ORDERED_STEP_CACHE_SCHEMA` and
  `ORDERED_STEP_SEMANTICS`, each without its `rustred` prefix (`PLibrary::identity()` itself is about 490 bytes,
  above `NAME_MAX`). A version bump names a new directory; RustRed's binding stamp check still guards the files.
  An injected library adds `_injected`: it is any program a caller built, so scope and versions do not tell it from
  the shipped library of the same scope, and it never shares that library's directory or in-memory cache. External
  data and the built-in library of one identity are the same program and share one directory.
- The cache statistics report the program `p-library-<a>-<b>`, its origin (`injected`, `external-data`,
  `built-in`) as data version, zero `rule_tables` (64 hexadecimal digits; the p program has no rule-table digest)
  and, when the cache has a directory, `directory = <ordered_cache.directory>/<the textual name above>` instead of
  `<program>.<rule tables>.<stamp>`. The p program never uses a shipped cache of a vacuum loop pack.
- Shipped p cache (`rustred_evaluation/p_shipped_cache.rs`): an external-data root read from a directory may carry a
  top-level `p_integral/` area, declared by the root-manifest key `p_integral` (`manifest`, `manifest_sha256`; area
  schema `vakint.external-data.p-integral.v1`, metadata `p_integral/ordered-cache.json` of schema
  `vakint.external-data.p-ordered-cache.v1`). It holds a light Ordered step cache of the default program, the
  scope 1-4 library the area lists (RustRed's manifest, shards and tail table), recorded on a fixed workload tuned to
  the benchmark and test batteries (`tests/support/p_cache.rs`: the 1L-3L benchmark grid, the 2L/3L physics cells,
  the Forcer batteries, the anchors and the 4L anchors; the 4L benchmark cells would take hours and gigabytes). It is
  recorded under `exact`: RustRed records the same steps under the three weight arithmetics, so one cache serves
  them all (`p_cache_maintenance replay` checks 0 misses under each). Its cache files stay within the light budget
  of 16,000,000 bytes. Validity is by versions only: the cache
  is used iff its label, directory name, library identity, binding stamp and tail versions are those of the running
  build and every listed file matches its sha256 and size; otherwise the program reports `Rejected` (one stderr line)
  and reduces cold, with the same values. Only a resource limit propagates. An injected library, a root without the
  area and a packed release (the key, no area) ship no p cache. Read-only settings use the area in place, a
  read-write directory installs a copy. The branch `p_integral` of vakint-external-data carries the area; it is not
  released. Regeneration: the example `p_cache_maintenance prepare --artifacts <checkout>` (cold read-write run of
  the workload with the library the checkout lists, then `export_ordered_caches`), `tools/p_integral_area.py stage
  --replace` in vakint-external-data, then `p_cache_maintenance check` and `replay --arithmetic
  exact,modular_polynomial,modular_sampled`.
- Once a p library is loaded (`Vakint::loaded_p_library`; listing never loads one), its program is part of
  `load_ordered_cache`, `shipped_ordered_caches` and `export_ordered_caches` (written as `p_integral/` of the export).

Five-loop p-integrals:
- Registry: `P_INTEGRAL_LOOP_COUNTS = 1..=5` with the 64 five-loop tops of RustRed's `p-families-5L.v1.json`
  (Forcer stays at one to four loops); a six-loop graph is outside the 1L-5L registry. A five-loop package may hold
  only some tops; a missing top is "no family" on request.
- Package location: the heavy 1-5 package is not built in and not yet a downloadable asset. Name its
  directory with `Vakint::load_p_library_directory(dir, verify)` or the environment variable
  `VAKINT_P_LIBRARY=<dir>` (any directory name; the layout `rustred p-package` or `p5l_library assemble` writes),
  used ahead of external and built-in data; it loads without the descent certificate unless
  `VAKINT_P_LIBRARY_VERIFY=1` (a verified five-loop load takes about half an hour). Its `p-master-catalogue.json` and
  `masters/` apply as for `load_p_library_directory` (`VAKINT_P_MASTER_CATALOGUE` and `VAKINT_P_MASTERS_DIRECTORY`
  still win). The directory is recorded as
  the package of RustRed's reproduction commands. An optional `open-nodes.json` sidecar (schema
  `rustred.p-open-nodes.v1`, read by RustRed's loader) declares nodes not closed (T266).
- Build: five-loop charts have 20 slots and RustRed compiles arities 1..=16 by default. Build vakint with
  `--features vakint/five-loop-p` and `RUSTRED_RUNTIME_ARITIES=1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,20`
  (build-time variable of `rustred-core/build.rs`; the feature alone keeps 1..=16). The default build is unchanged.
  A five-loop request on a default build fails with RustRed's arity error naming `RUSTRED_RUNTIME_ARITIES`.
- Errors: RustRed's typed refusals pass through unchanged as `RustRedEvaluationError::PRefusal`
  (`RustRedEvaluationError::p_refusal()` returns the `PError`): `OutsideBox` (a key of a boxed node outside its box,
  with the violated bound), `OutsideCertifiedSet` (outside the certified key set of a boxed node) and
  `NodeNotClosed` (a node the package declares not closed). The message names the node, the key, the violated
  bound, RustRed's request, the reproduction command (`cargo run --release -p rustred-app --example p5l_library --
  reduce '<package>' p<id>:<powers>`, plus the arity-20 build it needs at five loops) and the vakint integrals.
- Coverage policy `VakintSettings::rustred_p_uncovered`: `Reject` (default) fails with the typed refusal; `Retain`
  (decision Q9, the vacuum path's retained unresolved masters) keeps such a key as `PResidual(node, k..)` with a
  warning, under `master_mode=retain` only (the other modes reject); a Retain request runs without the step cache.
- Sweep `VakintSettings::rustred_p_sweep` (`RustRedPSweepSettings`): RustRed's tangent-field sweep (RustRed
  `docs/tangent_sweep.md`) for keys the tables refuse. It solves weighted sums of one top topology with relations that
  never raise a denominator power, exactly in `d`, and returns them on the masters of the p library. The sweep
  settings exist in the Rust API only: no Python keyword sets them, and no vakint environment variable switches the
  sweep on or chooses its data, so a Python run never sweeps and uses neither stored sweep data nor campaign
  packages; a campaign needs a Rust caller that sets `policy` and `campaign_directory`. Under `cache: Default` the
  cache root is `<vakint cache directory>/p_sweep`: the Ordered step cache's directory when one is set, else
  `$VAKINT_CACHE_DIR`, else `$XDG_CACHE_HOME/vakint`, else `$HOME/.cache/vakint` (see `cache`). The
  struct is `non_exhaustive`: start from `RustRedPSweepSettings::default()` and set its fields (`policy`,
  `cost_limit_core_hours`, `campaign_directory`, `accept_uncertified`, `data`, `require_data`, `cache`, `min_loops`,
  `node_policy`, `package_first`).
  - `policy`: `Off` (default: the tables only, results unchanged); `WhenRefused`: the tables first; a topology with a
    key refused as `NodeNotClosed`, `OutsideBox` or `OutsideCertifiedSet` goes to the sweep with all keys of that
    folded channel (RustRed's `sweep_refusal` finds the certain refusals without table work, the others are found by
    the attempt, which is repeated per topology: wasted work, never a wrong value); `Always`: every topology the sweep
    supports (tests, comparisons), the others by the tables. A refusal of another kind, and a topology the sweep does
    not support (lines with a power shift), keep today's behaviour, including `rustred_p_uncovered = Retain`.
  - Loop floor: `min_loops` (default `0`, no floor): channels with fewer loops go to the tables alone, as with `Off`;
    the policy applies from that loop count on. A campaign of heavy five-loop requests sets `Always`, a limit of `0`,
    a campaign directory and `min_loops = 5`, so that the one- to four-loop requests of the same calls stay with the
    tables instead of being swept inline or packaged (with limit `0` and no floor, an entry's first light call would
    already end in `PSweepCampaign`). The floor changes no value and is not in the route identity.
  - Per sector node: `node_policy` (`BTreeMap<usize, RustRedPSweepPolicy>`, default empty) gives the keys whose
    sector belongs to a library node their own policy. The key is the node index of the key's sector: the DAG node
    (`PClassRecord::node` of the library's census) of the class that owns the key's set of positive lines, NOT a
    presentation id. Keys reach the sweep on top-frame presentations, and one frame holds keys of many sectors (the
    top, lower-line sectors, template subsectors), so a per-presentation choice cannot separate them. vakint finds the
    sector as the reduction does: it mirrors RustRed's `PEngine::sector_owner` on the public census (support = the
    slots of positive power with `Presentation::forced_axes`; an owner sector of `census.classes` is its own class,
    any other has the class of its `census.sectors` fate), about one map lookup per key, and only while the map has
    entries. A key of a listed node takes its policy, every other key (unlisted node, zero sector) takes `policy`.
    Inside a channel the keys of one presentation are split: the `Always` keys form that channel's right-hand side of
    the presentation's sweep (where the sweep supports it), the `WhenRefused` keys go to the tables first and join
    that right-hand side when the tables refuse, the `Off` keys go to the tables; the partial reductions add per
    channel (every route ends on the masters). A split demand is a demand of its own: its digest differs from the
    demand of the whole presentation, so packages and stored results made for whole presentations (for example under
    a global `Always`) are not used for it. Everything else holds per key with its own policy: the loop floor, one
    unit per swept presentation across the call, the cost limit and the campaign. The stored data are looked up for a
    batch when `policy` is not `Off` (as without the map) or when the batch has a key whose node the map gives a
    policy other than `Off`; only then can `require_data` fail. A node index that is not a node of the loaded library
    is ignored, not an error (a list is made for one library revision, and the route changes no value). Any entry
    other than `Off`, with a known node or not, puts the call on the sweep's route as a global policy other than `Off`
    does: the diagnostic folds refuse it, the concurrent request plan is not used, and the reduction line of a capture
    records the strongest policy in force (` sweep=Always` when `policy` or an entry is `Always`, else
    ` sweep=WhenRefused`). The statistics count as before: swept keys in `sweeps`, `sweep_sums`, `sweep_keys` and the
    stored-data counters, table work in `reductions` (one per library reduction; a channel whose keys have different
    policies makes one per policy with table work); there is no counter per node. A level-1 checkpoint key of a
    channel adds the listed nodes that change the policy of one of its keys. An empty map is the behaviour without the
    field; the `Debug` text of the settings adds `, node_policy: {}` after `min_loops: <n>` (with entries
    `, node_policy: {25: Always, 2420: WhenRefused}`, ascending node indices).
  - Package-first rounds: `package_first` (default `false`: not used). Without it a batch does all its table work and
    only then forms its units and writes its packages, so a batch whose table work runs out of memory writes no package,
    and the table work of a round that ends in `PSweepCampaign` is thrown away. With it a batch first takes the keys
    whose route is known without table work: the `Always` keys on presentations the sweep supports and the
    `WhenRefused` keys of a channel and presentation that `sweep_refusal` certainly refuses. Their units are handled as
    any unit (campaign results and stored results read, packages written above the cost limit, sweeps run below it)
    BEFORE any table work. If one of them is a package without a result, the batch ends there with `PSweepCampaign`
    and does no table work in that round. Otherwise it goes on with the table work of its other keys; `WhenRefused`
    keys that the tables refuse only on the attempt then form units of their own: a second unit, and so a second
    package with its own digest, of a presentation whose first package was already written. The first package's demand
    never changes. Values are those without the setting (every key keeps its policy and route); the grouping of swept
    keys into units, and so packages and digests, differ only where `WhenRefused` keys are refused on the attempt beside
    keys swept first. A production loop sets it with a cost limit of `0` and a campaign directory: round 1 writes the
    packages of the swept keys and stops; after the runs, round 2 reads them, does the table work, and writes the
    packages of keys refused on the attempt, if any. Not in the route identity. The `Debug` text of the settings adds
    `, package_first: false` after `node_policy: {..}`.
  - Unit: one sweep per top presentation of a call (in stage d, `stages::reduce`, of all contexts of the capture
    together: one package per top presentation across the contexts), one right-hand side per folded channel (and
    context), i.e. per spectator monomial and scale power (`spectator_terms` and the fold separate everything that is
    not rational in `d`). The
    diagnostic `VAKINT_P_FOLD=off` and `basis` do not form such channels: with a policy other than `Off` they are
    refused by name. Channel replay (`VAKINT_P_CHANNEL_REPLAY`) is not used for swept channels.
  - Staged captures: the reduction line records the policy (` sweep=<policy>`, nothing when `Off`), the remnant mode
    does not. A capture with a remnant leaf lowered with the sweep on by an earlier vakint (its remnant mode ends in
    ` sweep=<policy>`) is refused by the stage check (`remnant_mode differs`): lower it again. The reduction line keeps
    the policy, but the reduced fingerprint (`ReducedCapture::fingerprint`, the bucket's `reduced_fingerprint`) leaves
    it out, and `ReducedCapture::absorb` merges captures whose lines differ only in it. The merged line names the
    stronger policy (`WhenRefused` over none, `Always` over both). The line names the settings' route, not what ran: a
    capture with no swept channel, e.g. below `min_loops`, still carries it. Only `policy` is recorded (the strongest
    policy in force with a `node_policy`). `min_loops`, `node_policy`, `cost_limit_core_hours`, `campaign_directory`,
    `data`, `require_data`, `cache` and `accept_uncertified` are not, so with `accept_uncertified` on an uncertified
    campaign result is used under the same line. Under `WhenRefused`, a
    bucket that `Off` reduces under the default `rustred_p_uncovered = Reject` gets the same reduced fingerprint and
    series as with `Off`: the sweep runs only where the tables certainly refuse. The reduced fingerprints differ in
    general under `Always`, where a swept channel's nonzero conditions come from the terminals' table rows and parts are
    merged in vakint's order, and only the series can agree. They also differ under `Retain`, where the sweep reduces
    keys the tables keep as residuals, so the series differ too. The file bytes, and so its blake3, the bucket receipt
    and the generation id, keep the line and differ between policies.
  - Cost: `cost_limit_core_hours` (default 2) bounds RustRed's estimate of the whole exact result of one unit (values
    times primes, plus the learning). The estimate is a guide only: it was found 8 to 16 times too high at three
    loops and 3 to 4 times too low at five loops (RustRed recalibrates it), so an inline run or a package can be
    chosen where the other is better; it costs time, never a value. Below the limit vakint runs the sweep with the
    certificate of
    every value on. Above it nothing is run: the packages are written to `campaign_directory` and the call returns
    `RustRedEvaluationError::PSweepCampaign` (`directory`, per package the digest, the number of keys and the
    estimate). `0` always writes a package; without a directory a sweep above the limit is the error
    `RustRedEvaluationError::PSweepOverLimit` (the integrals, the estimate and the limit). `n_cores = 1` runs on the
    calling thread.
  - Campaign: each package is a subdirectory `<loops>L-<family>-<first 16 digits of the digest>` with RustRed's
    `spec.json` and `demand.json` and vakint's `vakint.json` (what the demand came from; not read back). Run
    `rustred tangent-sweep --spec <package>/spec.json` (or its plan / points / finish modes as a cluster array), which
    writes `<package>/result.json`, then repeat the evaluation with the same `campaign_directory`: vakint reads the
    results, and continues as if it had swept itself. The digest is RustRed's; a result of another demand is refused
    (`RustRedEvaluationError::PSweep`). One outcome names the packages of all contexts of a staged reduction and of
    all batches (one per loop count) of an evaluation; a batch or context that has a package sweeps nothing (the others
    are evaluated meanwhile and their value is not returned). A call with any package still missing its result returns
    `PSweepCampaign` again. The factorised entries (`evaluate_factorized`, `evaluate_factorized_ports`, the closure
    entries) return it as `FactorizedError::PSweepCampaign` (accessor `p_sweep_campaign()`), with the same text. A
    call goes on after a campaign over the terms and marker monomials of a marked input (`Vakint::evaluate`,
    `evaluate_integral`, and so the factorised direct and ports entries), over the key plans and declined patterns of
    `RemainderBoundary::evaluate`, and over the records of the closure entry. It returns one campaign that names the
    packages of all of them, each once and in order; a factorised outcome keeps the context of the first. Any other
    error is returned at once, and packages written earlier in that call stay in the directory without being named. A
    campaign of an analytic or loop-free pattern of `RemainderBoundary::evaluate` is returned before its key plans are
    reduced, and a campaign of an analytic pattern of a staged lowering (stage c) before stage d. The raised cuts (one
    reduction per marker monomial), `MassiveClosure::evaluate` (per topology and per term), the massive-closure
    batches and direct sums, and the graph entry still stop at the first. A package is written once: a call of the
    same demand reports it from its files and keeps an
    operator's edit of its `spec.json` (workers, certificate). A result is used only if every value it used was
    certified (its statistics: `uncertified` is 0, or else `values` minus `certified`; the RustRed of this pin marks the
    certification of every value in the points files and counts both over all values of the result, so a result made
    in pieces (plan / points / finish, or resumed) counts as certified when every value was, while an older RustRed
    counted only the values of the finishing call; a result that records neither counts as not certified):
    otherwise `RustRedEvaluationError::PSweepUncertified`, unless
    `accept_uncertified` is on. A stored result (`data`) is held to the same rule: RustRed refuses one that does not
    record every value as certified (a `Reduction` error naming the file and `accept_uncertified`), unless
    `accept_uncertified` is on. `rustred tangent-sweep-data verify` checks integrity only, not certification. The
    right-hand sides of a package are in the canonical
    order of their channels, so its demand and digest do not depend on the process. `vakint.json` is information
    only.
  - Measured cost (2026-11-30, a busy shared machine; none of it comes from the estimate): one sweep of a three-loop
    top (a corner, a dot or a linear numerator) 8 to 30 s on one thread; the four-loop P4L_LA4 top (with its table
    comparison) 1009 s on one thread (570 s at a lower load); a five-loop 12-line key of the T266 presentation
    (`Pbc09329a50dbf2f3_e1`, lines 8 and 9 pinched) 647 s on 16 cores, 1.9 core-hours (estimate 2.4), memory peak
    9 GB, equal to the tables; run with the five-loop build (`vakint/five-loop-p` and
    `RUSTRED_RUNTIME_ARITIES=1,..,16,20`). The hard sums of a six-loop calculation (several spectators, high rank)
    are of campaign size: they go through the campaign directory.
  - Builds: a five-loop key needs the arity-20 build (above). On a build without it the sweep is refused by name
    before anything runs (RustRed itself would otherwise work for hours and end in an `Unsupported`).
  - Residual terminals: integrals of a node the package declares not closed are refused under
    `rustred_p_uncovered = Reject` (the default), with the tables' typed refusal (`NodeNotClosed`) naming the terminal,
    as the tables refuse its keys; under `Retain` they stay `PResidual(node, k..)`. Everything else is mapped to masters
    by RustRed, or the sweep is an error.
  - Stored sweep data (`data`, `RustRedPSweepData`; read only while `policy` is not `Off`, or for a batch with a key
    that `node_policy` gives another policy): what a finished sweep
    produced that is worth reusing, in RustRed's format (`rustred.p-sweep-data.v1`, RustRed
    `propagator::sweep_data`): per topology the independent terminals and the exact relations of the other terminals
    of a box through them (a basis), the terminals on the library's masters (rows), and exact results keyed by the
    digest of their demand. The three choices:
    - `FromExternalData` (default): sweep data are looked up only beside the p library directory that was loaded,
      and only when that directory lies in a directory named `p_integral`. vakint then reads
      `<library directory>/../manifest.json`, key `sweep_data`. This holds for a library listed in the `p_integral/`
      area of loaded external data, and also for a package named by `VAKINT_P_LIBRARY` or `load_p_library_directory`
      that lies in such a directory. The built-in library, a library from a `p/` directory of a checkout (its
      parent is `p`), a package whose parent directory is not named `p_integral`, a missing area manifest and a
      manifest without the key give no stored data, silently. With `require_data` set (default `false`), each of
      these, an empty `sweep_data` list and a manifest with no entry of this schema and library identity are instead
      the error `PSweepDataNotFound`, which names the library directory, the reason and this layout. The lookup is
      then made at the start of each swept batch, before its tables. `Vakint::p_sweep_data_directory(&settings)`
      makes the same lookup at once (a start-up check, on the run's engine after its library is set; it does not
      consult the policy) and returns the directory found. `require_data` has no effect with `Directory` (it fails
      closed already), with `Disabled` or under the policy `Off` (unless `node_policy` gives a key of the batch another
      policy). Data bound to another library by their own
      `INDEX.json` while the manifest entry names the library in use remain a note, not this error. The package
      path is not canonicalised: only the name
      of its literal parent directory counts. A relative `VAKINT_P_LIBRARY=p-library-1-5` run from inside the
      area, or a symlink to the package placed outside a `p_integral` directory, finds no sweep data. An entry of `sweep_data` is
      `{"directory": <plain relative path>, "schema": "rustred.p-sweep-data.v1", "identity": <library identity>,
      "files": {<path below the directory>: {"sha256": .., "bytes": ..}}}` (other fields are not read). An entry
      is used when its `schema` is `rustred.p-sweep-data.v1` and its `identity` equals the identity of the loaded
      library. An entry of another schema or of another library is ignored, with one stderr line per such entry
      (each distinct note is printed once per process). The evaluation fails (broken data) on any of: an area
      manifest that cannot be read or parsed; a `sweep_data` value that is not a list; any entry that does not
      parse; two matching entries; for the selected entry, a `directory` or a listed file name that is not a
      plain relative path; a listed directory that is missing or lists no files; a file that is present but not
      listed, or listed but missing; a symlink or other non-plain file; a file whose sha256 or size differs from its
      entry. The area manifest itself is not checked against the root manifest's `manifest_sha256` nor against the
      area schema (the listed-library loader checks both): sweep data are trusted on their own sha256 and size
      entries only. The lookup is made when a call reaches the sweep; opened data are kept for the rest of the
      process, by area directory and library identity, so files changed on disk later in the process are not
      checked again.
      `load_official_external_data` installs from a download (a release tag or `latest`) only the loop packs
      `<n>L/`, never the `p_integral/` area, so such an install gives no sweep data. Sweep data are found beside
      any loaded p library whose directory lies in a directory named `p_integral` that holds a `manifest.json`:
      a library listed in the area of a checkout loaded with `load_external_data` (also through
      `load_rustred_artifacts` with a release root), or in place by `load_official_external_data` from
      `local_artifacts_path` or from the current directory when that is a checkout; or a `VAKINT_P_LIBRARY` /
      `load_p_library_directory` package placed in such a directory. RustRed's
      `rustred tangent-sweep-data seal|masters|add-result|index|verify` writes and checks a sweep-data directory.
    - `Directory(path)`: a directory of sweep data. When it is opened, its `INDEX.json` is read and checked, and
      every file the index lists must exist. A basis or rows file is checked against the blake3 content digest that
      the index records, when it is first read. A result file is matched by its demand digest and its number of
      sums; it has no content hash. An edited coefficient in it is used as it is. No sha256 or size is checked. If the
      index is bound to another p library than the loaded one, vakint prints one stderr line and does not use its rows.
    - `Disabled`: no stored data.
    - Use: a unit whose demand digest has a stored result takes it (no sweep, no package, whatever the
      estimate) when the result records every value as certified or `accept_uncertified` is on; otherwise the
      evaluation fails, naming the file; a unit whose keys lie in the box of a stored basis is swept onto exactly those
      terminals (a sum the basis does not cover is swept again with RustRed's own choice: time, never a value), and
      packages are written with them (a package whose sum needs a terminal the stored basis does not cover stops in its
      plan with an error naming the basis: set `"terminals": "automatic"` in its `spec.json` and run it again); stored
      rows take terminals to the masters before the tables do. Under `VAKINT_P_PHASES` (section "Environment variables
      of the p route" below), the stderr line `vakint-p-sweep sweeps=.. results_read=.. sums=.. keys=.. seconds=..` is
      printed after a call that swept or read a campaign result; it ends with ` stored_results=.. stored_bases=..
      stored_rows=..` when stored data served something. A unit served by a stored result also counts in `sweeps=`, so
      `sweeps=1` alone does not mean that a sweep ran. Results of a campaign get their digests from the packages vakint
      writes (above), so a later call of the same demand finds them by construction.
  - Cache (`cache`, `RustRedPSweepCache`; used only while `policy` is not `Off`): a lasting directory of what sweeps
    learn, keyed as RustRed keys it: per topology (family name and slots) the structures of its sectors and dot
    states, shared by all its requests, and per demand digest the plan and the points (a stopped call resumes).
    Fields are not kept (they depend on the prime; for a five-loop top several GB per prime): each call removes its
    own. `Default`: `<vakint cache directory>/p_sweep` (the Ordered step cache's directory when one is set, else
    `$VAKINT_CACHE_DIR`, else `$XDG_CACHE_HOME/vakint`, else `$HOME/.cache/vakint`, as for the relation cache; an
    empty variable counts as unset, and when none of them is known there is no cache): the
    learning of a hard five-loop top costs about 18 core-hours for about 0.3 GB of structures, so it is kept unless
    `Disabled`; `Directory(path)`. Neither setting changes a value nor the route identity of captures.
    - Inline sweeps only: the cache is used only by sweeps that vakint runs itself. A campaign package records
      neither the cache root nor the stored-data directory. Its `spec.json` receives, from stored data, only the
      terminals of a stored basis whose box holds its keys. `rustred tangent-sweep` run on a package learns in the work directory its
      `spec.json` names (`work`) and has no cache option.
    - Layout: `<root>/f2/<family>-<first 16 hex digits of the digest of its slots>/`, where `<family>` is the family
      name with every character other than ASCII letters, digits, `_`, `.` and `-` replaced by `_`; with
      `structures/` (shared by every request of the family), `masters/` (rows of the terminal step, one file per
      library) and `requests/<first 16 hex digits of the demand digest>[-automatic]/` (`plan.json` and
      `points/*.points` of one request; the `-automatic` directory holds a request swept again with RustRed's own
      terminal choice after a stored basis did not cover it). `f2` names the format
      of the structure files. Directories of earlier layouts under the same root (`v*`, and `f*` of another format)
      are read, never written: their structures are used in place, and their `masters/` files and a request's
      `plan.json` and `*.points` files are copied into `f2/` the first time they are wanted. A copied plan that the
      solver no longer accepts as it is gets made again, and its points are set aside. A request already planned in
      the cache on other terminals (before stored data with a covering basis arrived, or on an earlier release's
      basis) keeps that plan and its points. Its result is on the plan's terminals and the value is the same. Stored
      rows serve the terminals the basis shares; the others go through the terminal step (statistics: a fallback). To
      have it on the stored basis, remove `<cache>/f2/<family>-<slots16>/requests/<first 16 hex digits of the demand
      digest>`. Apart from the fields a call
      removes itself, nothing in the cache is pruned: structures, rows, plans, points and earlier layouts stay until
      they are removed by hand.
- Terminals: residual terminals render as `PResidual(node, k..)`; the finalizer resolves them through the p master
  source (`finalize_with`): five-loop channels use the engine's catalogue (`Vakint::set_p_master_catalogue`), one to
  four loops the Forcer table. Without a catalogue `Retain` returns them and `Symbolic`/`Numerical` refuse
  (`PMasterCatalogueError::NoCatalogue`, decision Q3). The catalogue guards mirror the five-loop vacuum path:
  required number of coefficients and spurious poles after truncation (`MissingMasterOrders`), missing master
  (`MissingCoefficients`, `UndeclaredMasters`, `UnmappedTerminals`), required digits (no validated digits: an
  error; fewer than requested: a warning, as the vacuum path's `PrecisionWarning`). Every message names the
  request's vakint integrals.
- Reproduction: `VAKINT_DUMP_ORDERED_REQUEST=<dir>` writes every p request (`P<L>-<pid>-<seq>.request.json`, schema
  `vakint.p-request.v1`: library identity, inputs with presentation, family, powers and exact coefficient, the
  vakint integrals, the RustRed reproduction command) and its result (`.result.json`: the digest of the exact
  reduction, scheme `vakint.p-output.v1`, or the error text); `VAKINT_DUMP_ORDERED_REQUEST_ONLY=1` stops after the
  first written p request.

Not yet: caller families (`register_family`, run-time key computation) and `LocusPolicy` plumbing; the release of
the `p_integral` area of vakint-external-data; phase-level progress of a p request (the monitor counts its
channels as cohorts).

### Environment variables of the p route

The vakint crate reads the variables below at run time, besides those named in the sections above
(`VAKINT_P_LIBRARY`, `VAKINT_P_LIBRARY_VERIFY`, `VAKINT_P_MASTER_CATALOGUE`, `VAKINT_P_MASTERS_DIRECTORY`,
`VAKINT_P_REQUEST_TRACE`, `VAKINT_DUMP_ORDERED_REQUEST`, `VAKINT_DUMP_ORDERED_REQUEST_ONLY`, `VAKINT_CACHE_DIR`);
the last list below names the crate's general variables, which are not specific to the p route. Ordinary use
needs none of them. An unset variable keeps the default route. How a set value is read is given per entry; for the
two RustRed route switches, a value that is non-empty after trimming is an explicit choice (an empty or
whitespace-only value counts as unset), and a value outside the listed `off` words (orbit routes) or `on` words
(staged transport) is not the default. Most of them are read once per process, so set them before the first
evaluation. No environment variable switches the tangent-field sweep on or sets its fields. Its default cache root
is `<vakint cache directory>/p_sweep`: the Ordered step cache's directory when one is set, else `$VAKINT_CACHE_DIR`,
else `$XDG_CACHE_HOME/vakint`, else `$HOME/.cache/vakint` (section 6, `cache`), and the RustRed sweep it runs reads RustRed's
own `RUSTRED_SWEEP_PROGRESS` (any value: per-line-count progress on stderr) and `RUSTRED_REPLAY_SIMD` (`off` or
`0`: scalar code).

RustRed route switches. vakint resolves them once per process, before it uses its first p library. They change
no value and no capture or library identity.
- `RUSTRED_P_ORBIT_ROUTES` (trimmed; empty counts as unset): Route keys are orbit-canonicalised only when it is set
  to a value other than `0`, `off`, `no` or `false`. Unset, vakint switches this canonicalisation off on every p
  library it opens. Apply keys are canonicalised either way.
- `RUSTRED_P_ROUTE_STAGED`: when it is unset, empty or whitespace only, vakint sets it to `1` in its own process
  environment before its first p library, so that RustRed's first p engine reads it and Route steps use RustRed's
  staged transport. Any other value is left as it is. RustRed stages only on exactly `1`, `on` or `true`
  (untrimmed); every other value (for example `0` or `yes`) is the one-step transport. vakint's record line trims
  the value, so write it without surrounding spaces: ` 1` is recorded as `route_staged=1(env)` while RustRed runs
  the one-step transport. A RustRed p engine built in the process before vakint's first p library keeps what it
  read.
- `RUSTRED_MODULAR_POLY_SAMPLED_ABOVE`: RustRed's threshold of the sampled replay of polynomial lifts (`off` or `0`:
  never sampled; `n`: above `n` factors; unset: RustRed's default). vakint sets no default; it only records an
  explicit value.
- Every stage d) record carries the route line `orbit_routes=on|off route_staged=1|0`. `(env)` follows a value
  that came from an explicit variable, and ` sampled_above=<value>(env)` is appended when
  `RUSTRED_MODULAR_POLY_SAMPLED_ABOVE` is set.

Route and default switches:
- `VAKINT_ALLOW_UNKNOWN_MASTER_COEFFICIENTS`: the default of `allow_unknown_master_coefficients` (section "p master
  catalogue" above); read each time settings are built.
- `VAKINT_P_CLOSED_ROUTING`: by default, the product of a closed factorized-numerator value (one with no open
  slots) is routed into the record's loop basis before idenso contracts it. `off` or `0` contracts the edge momenta
  as they are instead (the former route). A value whose loop basis cannot be used, or whose routed product idenso
  refuses, is contracted on the former route in any case. The two routes are meant to give the same value; the code
  does not compare them at run time.
- `VAKINT_P_FOLD=off|basis|coefficient` (`0` and `false` also mean `off`; unset or any other value: `coefficient`):
  how a p request forms its reductions. `coefficient`: one reduction per loop count, head, scale power and
  spectator monomial, with the epsilon-rational parts in the inputs as rational functions of `d`; `basis`: one per
  epsilon basis function as well, with rational inputs, the basis functions multiplied in after the reduction;
  `off`: one per non-rational coefficient.
- `VAKINT_P_CHANNEL_REPLAY=1` (only this value): with the `coefficient` fold and without the tangent-field sweep,
  RustRed's channel replay reduces together the folded channels of one loop count whose most complex input reaches
  that loop count's maximum, when there are at least two of them. The other channels are reduced on their own.
  Under `VAKINT_STRICT=1` those channels are reduced one at a time instead.
- `VAKINT_DOT_CONVERSION=onepass|fast|slow|check`: the conversion from dot notation. Unset or `onepass` (default):
  every `dot_pow` is opened in one structural pass. Any other value takes the stepwise expansion: `slow` applies
  its steps to the whole expression, `check` runs both the term-wise and the whole-expression steps and panics on
  any difference, and every other value (`fast`) applies the steps term by term.
- `RUST_MIN_STACK=<bytes>`: the stack size of vakint's p request threads (a number; at least 64 MiB whatever the
  value). The Python module's request thread also takes at least this size.
- `BETA_RUSTRED_MAX_RANK=<n>`: with RustRed selected, a massive-closure p-integral of numerator rank above `n` goes
  to Forcer. While the variable holds a non-negative integer (any other value counts as unset), the direct
  closure lowering and the p hand-over decline every closure, whatever its rank ("not reduced by RustRed
  alone"), so every closure leaves those routes for the analytic or the ordinary path; under `VAKINT_STRICT=1` the direct reader's decline of a closure without an
  analytic route is a `StrictFallback` error.
- `BETA_RUSTRED_MAX_RANK_PHYSICAL=<n>`: with RustRed selected, a physical (non-closure) p-integral of numerator rank
  above `n` goes to the evaluation order's Forcer entry, if the order has one (otherwise it stays on RustRed). For
  both variables, unset (or not a number) keeps every rank on RustRed. A run that sets them needs FORM 5 and the
  vendored Forcer for the integrals sent there.
- Off switches of the default route: `VAKINT_P_DIRECT_REQUESTS=off` (or `0`, `false`) keeps plain requests on the
  ordinary split and lowering; `VAKINT_P_REQUEST_MEMO=off` (or `0`, `false`) disables the memo of split, lowered
  and folded request inputs; `VAKINT_P_BOUNDARY_BLOCKS=off` (or `0`) reads each assembled boundary pattern
  numerator on its own instead of reusing blocks; `VAKINT_DIRECT_PREFIX_TRIE=off` (or `0`) uses one product per
  group in the direct reader; `VAKINT_DIRECT_READER=prefix` multiplies prefix products instead of the Horner
  evaluation; `VAKINT_LOWERING=legacy` evaluates direct closure inputs on the ordinary path (default `direct`);
  `VAKINT_MAP_IMAGES=former` computes the images of the vacuum map at every occurrence (default: once per call);
  `VAKINT_ALGEBRA_LEGACY=split_numeric` (or `all`, in a comma list) disables the numeric loop polynomials of the
  split; `VAKINT_WITNESS_SCREEN_OPAQUE=0` (or `off`, `false`) restores the plain grammar of the five-loop witness screen for
  every numerator.
- `VAKINT_P_ZERO_PRUNE=off|end|early|check` (`on`, `1`, `true` mean `early`; default `off`): zero-sector pruning
  in the direct lowering. `check` prunes as `early`, also substitutes every bucket without pruning, and fails the
  lowering when the keys outside zero sectors or their values differ. An unknown value prints one stderr line and
  keeps `off`.
- Strictness: `VAKINT_STRICT=1` makes every thread strict (a fallback site returns `VakintError::StrictFallback`
  instead of letting another route run). `VAKINT_P_DIRECT_STRICT=1` keeps its narrower meaning: the boundary's
  pattern declines only.
- `VAKINT_P_CHANNEL_LIMIT=<k>`: on the checkpoint or channel-replay path, at most `k` channels are reduced one by
  one (smallest first within each loop count); the next one stops the call with an error, and checkpoints are kept.
  Channels the replay reduces together are not counted.

Diagnostics (no value depends on them):
- `VAKINT_P_PHASES` (any value other than `0`): profiling lines on stderr. `vakint-phase <name> <seconds>
  rss_gib=<GiB>` per timed phase; `vakint-phase-info <name> terms=.. bytes=.. dots=.. vectors=.. walk_s=..` (the
  size of an expression at a phase boundary) and `vakint-phase-info p.direct_lowering ..`; after each p reduction
  call `vakint-p-dispatch ..`, `vakint-p-reduce requests=.. channels=.. ..` and the `vakint-p-sweep` line (section
  6, "Stored sweep data"); `vakint-massive-stage <stage> <seconds>`; and per closed value
  `vakint-phase-info front.closed_routing basis=.. route=routed|former ..`, where a retry on the former route after
  an idenso refusal adds `retry=1 retries_in_process=<n>`.
- `BETA_RUSTRED_DUMP_DIR=<dir>` (an existing directory): writes the p-integrals of every RustRed closure reduction
  slower than 1 s to `<dir>/closure-<nnnnn>.txt` (numbered from 00000 in each process, so a later run overwrites an
  earlier one; write errors are ignored), one vakint expression per line after a `# rustred_seconds` line.
- `VAKINT_P_KEY_DUMP=<file>` appends every reduced key of a folded channel (`loops<TAB>presentation<TAB>powers`); a
  file that cannot be opened switches the dump off silently. `VAKINT_P_KEY_DUMP=stderr` prints `VAKINT_P_KEY` lines
  with the record context instead, and then also the keys of lowered captures (stage c).
- `VAKINT_P_FOLD_CHECK=<file>`: runs every RustRed closure job unfolded (`VAKINT_P_FOLD=off`) and folded
  (`VAKINT_P_FOLD_CHECK_MODE=coefficient|basis|off`; unset or any other value: the default fold, `coefficient`),
  returns the unfolded value, appends one JSON line per job, and fails the evaluation (without a line) when the two
  finalized values differ, so this diagnostic can stop a run. `VAKINT_P_FOLD_CHECK_ORDER=fold-first` runs the
  folded job first; `only` runs the chosen mode alone and returns its value, with no comparison.
- Comparison modes: `VAKINT_LOWERING=check` (direct and ordinary lowering compared, the direct value returned,
  `LOWERING_CHECK` lines; with `VAKINT_LOWERING_CHECK_DUMP=<dir>` every pair that is not identical, even when equal
  after expansion, is written to `<dir>/mismatch-<n>.txt`), `VAKINT_LOWERING_SUMCHECK` (summed closures
  against the sum of their values), `VAKINT_MAP_IMAGES=compare`, `VAKINT_ALGEBRA_CHECK=split_numeric`
  (`SPLIT_CHECK` lines), `VAKINT_SERIES_COMPARE=1`.
- Logs and dumps: `VAKINT_LOWERING_CENSUS=<file>` (one JSON line per call of the lowering stages),
  `VAKINT_DUMP_SPLIT_INPUTS=<dir>` (every split input), `VAKINT_SERIES_DECLINE_LOG=<file>` (declined series
  inputs), `VAKINT_CLOSURE_DUMP_NETWORK=<file>` (the network of each closure, on the routed and the expanded path, written
  over the file each time, so it holds the last one; write errors are ignored), `VAKINT_CLOSURE_PROFILE`
  (`CLOSURE_PROFILE` and `EXPANDED_PROFILE` lines), `VAKINT_SHARE_MERGE_DEBUG` (refused colour-channel merges), `VAKINT_WITNESS_LOG=<file>`
  (the five-loop witness selection), `VAKINT_RECORD_LOG=1` (one `VAKINT_RECORD` line per factorised record),
  `VAKINT_TIMING_RESOURCES=1` (thread CPU time and resident memory at every timing stage),
  `VAKINT_RESOURCE_GUARD_SNAPSHOT=<path>` (input of the progress monitor's resource display; it arms no guard).

General variables of the crate (not specific to the p route):
- `FORM_PATH` (default `form_exe_path`; unset: `form`) and `PYTHON_BIN_PATH` (default `python_exe_path`; unset:
  `python3`).
- `VAKINT_NO_CLEAN_TMP_DIR` (any value): the default of `clean_tmp_dir` is false, so temporary directories are kept.
- `VAKINT_NO_DISPLAY_FORMS` (any value): symbols are printed without their display forms.
- `NO_COLOR` (any value): no colours in printed presentations and in the progress monitor. `TERM=dumb`: the
  progress monitor does not open its terminal screen.
- With the feature `feynkit-ingress`: `REFPATH_DEBUG` and `REFPATH_DEBUG_COLOUR` (any value: trace lines on stderr)
  and `REFPATH_DEBUG_DIR=<dir>` (a numerator that `VakintExpression::from_diagram` refuses is written there as
  `<run>.<name>.numerator`).

### Bucket merge for a caller that reads its members (`stages::BucketMerge`, `stages::read_in_order`)

The bucket jobs (`stages::reduce_and_finalize_bucket`, `run_bucket_directory`, `run_bucket_manifest`) merge their
lowered captures through `stages::BucketMerge`. A caller that reads, verifies and admits each member capture itself
uses the same entry: `BucketMerge::new(&settings)` (the mode of the settings, `MergeMode::from_settings`: request-level
concurrency off is exactly the loop `merged = first; merged.absorb(capture)` per capture; on, the deferred merge with
the rows of every channel on `min(n_cores, 16)` shard threads), `push(capture)` per admitted capture in the caller's
order (the first capture becomes the merge), `exact_through_bound()` at any point, `finish()` →
`MergedBucket { capture, report, timings }`. The merged capture (bytes, fingerprint, provenance) and the `MergeReport`
(`rows_in` the rows of every pushed capture; `cancelled`, `depth_lowered`, `contexts_only_*` summed over the steps;
`rows_out`) equal the step-by-step absorb loop's in the same order, and `exact_through_bound()` equals that loop's
bound after the same pushes: the bound reads only depths, truncations, witnesses, channel loop counts and the
remnant's order, which every mode keeps current; rows, the remnant value, the order of the dispositions and diverged
provenance are combined at `finish`. `MergeTimings` (serialisable): mode, shards, captures, absorbs, refused pushes,
seconds in `push`, in `finish` and from creation to the end. A refused push (`Incompatible`: headers checked before
anything is taken) leaves the merge unchanged; dropping the merge stops and joins its shard threads. Memory: the merge
plus the capture pushed (step); one remnant value per capture more (deferred); with shards the rows live on the shard
threads plus at most 256 queued channel parts per shard.

`read_in_order(&settings, count, init, read, consume)` is the ordered parallel prefetch of the bucket jobs for such a
caller: `read(state, index)` (the caller's read, verification and admission) runs on the `capture_readers` threads of
the settings (one, on the calling thread, with the concurrency off), at most four items per reader ahead; `init`
gives each reader thread its own state (e.g. its own database handle); `consume` takes the items in index order and
the call returns its value with `ReadTimings` (items, readers, seconds reading, seconds waiting). Reader threads carry
the caller's Symbolica resource budgets, vakint request scopes (`Cancellation`) and route-census strict scope, and the
route counts they record go to the consuming thread; vakint's timing spans, p-reduction statistics, key-dump
context, allocation-accounting registration and every thread-local of the caller's own crates are not carried (a
caller re-enters its own scopes in `init` or around `read`); reading a capture consults none of them. Several readers
register new symbols in another order than one reader (the channels of a context, hence the requests of a reduction
and their listing, are ordered differently); merged, reduced and series bytes and the report are the same for every
reader count, and one reader keeps the sequential order. When `consume` returns early (an error), the readers stop
after the item at hand and are joined.

Two phases, the members and then the carrier of a fold when it lowers the bound:

```rust
let mut merge = BucketMerge::new(&settings);
let (members_read, read) = read_in_order(&settings, members.len(),
    || open_read_only(db_path),                       // per reader thread
    |db, i| read_member(db, &members[i]),             // read + verify + admit -> (capture, admission)
    |items| -> Result<()> {
        for item in items { let (capture, admission) = item?; admissions.push(admission); merge.push(capture)?; }
        Ok(()) });
members_read?;
let before = merge.exact_through_bound();             // between the phases: equal to the absorb loop's
if fold_lowers(declared, before) { merge.push(fold_carrier()?)?; }
let after = merge.exact_through_bound();
let merged = merge.finish()?;                          // merged.capture, merged.report, merged.timings
```

## 7. Test plan

Rules:
- Every test is one short call of a shared helper in the new `tests/support/p_integrals.rs`. Helpers:
  `forcer_settings()`, `rustred_p_settings()`, `assert_p_backends_agree(input, laurent_terms)` (exact Retain
  comparison plus Numerical to 1e-30), `assert_p_routing_invariant(input, seeds)`, `assert_p_dot_round_trip(atom)`,
  `assert_p_scaleless(input)`, `assert_p_error(input, fragment)` (with `allow_unknown_integrals: false`),
  `assert_p_malformed(input, fragment)` (an error under either setting), `assert_p_unknown(input, fragment)` (section 1,
  "Out of domain": `topo(UNKNOWN(input))` by default, the error otherwise, never a value),
  `assert_p_identity(lhs, rhs)` (exact live Forcer equality of a non-zero value, symbolic masters, G-scheme, through
  `ε^(5-L)`: an identity between finite four-loop integrals needs `ε^0`), `p_identity_sides(lhs, rhs, normalization)`
  (the two values, for a test that an identity can fail), `fake_form(version)` (a FORM that only reports its version)
  and `fake_python(version)` (the same for the Python of pySecDec).
- `tests/vacuum_byte_identity.rs` renders every public step on vacuum inputs on the RustRed, alphaLoop, MATAD and
  all-backends lanes and compares the bytes with `tests/fixtures/vacuum_byte_identity.txt`, written by the same test
  at the base of M2-V1. The shared paths edited for p-integrals must not change it. The report also holds the symbol
  table, to read by hand: the test skips it, because a later symbol moves no term of any output, and the order of the
  numerical source symbols of the FORM lanes differs between processes.
- Forcer battery data are frozen in `tests/fixtures/forcer/p{L}l_battery.json`: the canonical input (family, powers,
  numerator, external), the raw exact Forcer output of each homogeneous part, FORM version and Forcer commit.
  Without FORM, they test the input generation, the parser, the finalizer and RustRed.
- With FORM 5 (`VAKINT_TEST_FORM5=/path/to/form`, or the default `form` when it is FORM 5, as in the dev shell and
  CI) every case also runs live and must reproduce the fixture; `VAKINT_FORCER_FIXTURES=write` regenerates them.
- Four-loop Forcer data (M3-V7; one parse test per file in `tests/p_fixtures4_tests.rs`): `p4l_anchors.json` (every
  master of Forcer's four-loop basis at its Forcer definition, with the source path:line, frozen for M3-T17),
  `p4l_battery.json` (all eleven families: top, ISP at rank 2, rank 3 with `p(1)`, a dot; M2's three-loop `Oep`
  boundary in `boundary`; the nodes Forcer cannot check whole-family, T147, T152 and T153, in `forcer_blind`) and
  `p4l_grid.json` (the 165 four-loop benchmark tops and a seeded sample of labelled sectors). Each battery and grid
  case records its `depth`: the most Laurent terms (at most 16) at which its frozen value finalizes in `Symbolic` mode
  (G-scheme), that order, the masters whose `ALARM` orders stop one term more, and the value there as unit-scale
  Laurent coefficients from `ε^-L` (`Q² = μ² = 1`; the raw outputs stay in the file). Battery cases also record
  `eleven_terms`: the 11-term value (I-7), or the expected `MissingMasterOrders` of an `Oep` case. Depths come from
  the frozen outputs without FORM (`VAKINT_FORCER_FIXTURES=depths`; the ignored
  `every_four_loop_grid_depth_is_the_finalizers` recomputes all grid depths); the files are written once with
  `VAKINT_FORCER_FIXTURES=write VAKINT_FORCER_FIXTURES_WORKERS=4` (`tform -w4`), one test at a time. Only the M1
  four-loop cases run live in the gate.
- Fast gate (`just test_vakint`): everything at 1L-3L plus a few frozen 4L cases. Slow 4L RustRed cases go in the
  `test_vakint` profile's default-filter (never in `slow::` modules); `test_vakint_full` runs everything.

Per loop count:
- 1L (`P1L`):
  - powers `a, b` in -2..3 and numerators `dot(k,q)^n`, `n <= 4`: exact against the closed G-function form and
    against Forcer;
  - scaleless cases (`a <= 0` or `b <= 0`) are exactly 0.
- 2L (`P2L`): every sector with dots 0-2 and rank 0-4, symbolic and numerical against Forcer; the kite gives
  `6ζ(3)` at ε^0 (G-scheme).
- 3L (`LA`, `BE`, `NO`): tops and sectors with rank 0/2/4 and dots 0-2. The 3L reductions produce
  `PMaster(no)` and `PMaster(t105)` (measured), which need their Masters.prc orders.
- 4L (11 tops): scalar, rank 2 and one dot per top. Benchmark-grid subset in the full suite; `haha` rank 2 in the
  gate (frozen).
- Every loop count:
  - Routing invariance: random unimodular `k -> Mk + c·q` maps, vertex relabelings, edge flips, q reversal
    (`p(1) -> -p(1)` in every prop) and head renaming (`p(1) -> p(3)`) give identical Retain results.
  - DOT round trip of every top and of three pinched sectors per loop count.
  - `Oep` guard, at 3L and 4L (1L-2L have only exact `PG`): a case where a `1/ε^k` coefficient pulls a `PMaster`
    tail into the requested order gives `MissingMasterOrders`, and the same request one order lower passes.
  - Error cases of section 1: massive line, two heads, broken conservation, non-integer power, tensor numerator,
    5L input, non-unimodular routing; the same out-of-domain inputs are `UNKNOWN` under `allow_unknown_integrals`, the
    malformed ones stay errors (also when they are out of domain as well), and unknown vacuum integrals are unchanged.
  - Normalization: tree line, merged identical quadrics, negative power; evaluated (live Forcer): tree lines of power 1
    and 2, a negative short-form power, a negative long-form power (`-1` and `-2`), a reversed short-form head, and a
    bubble chain through a cut vertex (`1/ε^2`, not scaleless).
  - Analytic identities (live Forcer, `tests/p_integral_forcer_tests.rs::identities`): odd and even rank and the
    reversed external momentum (`σ = -1`) at 1L-4L (`k·q = (k² + q² - (k-q)²)/2` and its partial fractions on the
    bubble, the kite, `NO` and `LA4`); index notation and linear `dot` arguments (also FORM-free on canonical forms).
  - The `Oep` guard through `Vakint::evaluate` at 4L (`P4L_NO1`, symbolic and numerical masters): 10 Laurent terms
    pass and 11 give `MissingMasterOrders`, in both modes.
  - G-scheme on vacuum integrals (FORM-free, RustRed: the massive tadpole is `1/ε - 2 + ζ2 ε`) and on a vacuum plus a
    p-integral (FORM 5).
  - FORM older than 5 (fake FORM 4.3.1, FORM-free): the Forcer check of the settings validation passes for a mixed
    order (`EvaluationOrder::all()` may still fail on a missing pySecDec, so `all()` without pySecDec is the order
    asserted to validate), a vacuum integral evaluates, a p-integral reports `ForcerUnavailable`, and an order of
    Forcer alone fails validation.
  - The MZV evaluator (`src/p_integral/mzv.rs`): stuffle relations at weights 8-12, one for every multiple constant
    of the master table (`ζ(5,3)`, `ζ(7,3)`, `ζ(9,3)`, `ζ(5,3,3)`, and `ζ(6)ζ(4,1,1)` with `ζ(6) = π^6/945` for
    `ζ(6,4,1,1)`), and duality for every `ζ(n)` and `MZV(...)` of the master table, directly and through the numerical
    evaluator. Duality only tests the word and index handling: the Hölder convolution gives a word and its dual the
    same split products, so it holds even with a wrong `Li(1/2)`; the stuffles are the value checks.
  - Forcer sources: a foreign or modified materialized directory is never used
    (`forcer::tests::untrusted_source_directories_are_never_used`).
- Registry and catalogue:
  - the `src/p_integral.rs` data tests;
  - catalogue determinism;
  - census: every 1PI cubic p-multigraph with <= 4 loops is covered after normalization;
  - the scaleless rule equals RustRed's zero analyzer on all sectors (M2).

### Epsilon-raised propagators

On the RustRed evaluation path, a long-form massless topology can carry
`ep(q,m)` alongside its propagators. It multiplies the integrand by
`(-q²/μ²)^(-m ε)`. The momentum must match a propagator up to sign,
and the raising must be a nonnegative integer. Markers may also multiply the topology in the numerator. For example,

```
topo(prop(1,edge(0,1),k(1),0,1)*prop(2,edge(0,1),p(1)-k(1),0,1)*ep(k(1),1))
```

Vakint represents each unit raising by a G-scheme bubble in series with
the line. RustRed reduces the resulting integer family. Vakint removes the
auxiliary bubble normalization and applies the requested normalization to the
physical loops. The lifted topology must be covered by the loaded library
(up to five integration loops). A scalar unit two-line bubble also supports higher raisings through its exact gamma integral. The Laurent upper order remains
`number_of_terms_in_epsilon_expansion - physical_loops - 1`. Include
spectator pole factors in the input if they affect the required order.

For a massive one-line closure the same marker on the closing momentum
changes the radial gamma integral. With a cut of L loops, the two gamma
arguments use the slope L+1+m, while the normalization and the Laurent
budget still count L+1 loops. The scale factor includes
`(μ²/M²)^(m ε)`. The closure accepts both `ep(p(i),m)` and the
corresponding power of the Euclidean square.

A cut may carry both closing-momentum and internal-line raisings. An
internal raising is reduced in its lifted integer family. Its extra
scale power is then passed to the radial integration, along with the
explicit closing-momentum raisings. The auxiliary loop contributes no
additional physical loop normalization.
