//! FORMAT ADDITION (NO byte of an output of a model WITHOUT a group of kind `flavour` changes): THE FLAVOUR FACTOR. In
//! a model with a flavour group (generation spaces of symbolic dimension, Yukawa matrices as declared tensors), the
//! generation part of every network term is not projected but walked (`networks::flavour`) into a canonical flavour
//! factor (`flavour_words`), and every value is keyed by (`j`, `dimension_factor`, `flavour`): a coordinate, a
//! contracted value, a class-record value and a key zero in the sum carry the key `"flavour": <the canonical text>`
//! (`"1"` for the trivial factor; the powers of the generation dimension are in it, never in `dimension_factor`);
//! entries are sorted by (`j`, `dimension_factor`, `flavour` text). The schema is decided by the LOADED MODEL, never by
//! the file ([`FormatVersion`], [`ValueForm`]): with a flavour group a `coordinates.jsonl` line is
//! `gamma5.multiplet.coordinates/2`, a contracted record's `contraction.schema` `gamma5.multiplet.contracted/2` and a
//! class record `gamma5.multiplet.class/2`, and EVERY value carries `flavour` (also a file with no value); without one
//! every file is `/1` and no value carries it. Every strict reader takes the form of the loaded model and refuses a
//! file that disagrees (`flavour_schema`); each text is admitted for the class (canonical, the model's alphabet, the
//! class's start and end labels); a repeated key is refused (`duplicate_key`). `/2` is the ONE schema of these
//! additions: the class-header slot `direct` joins it (not defined here). The readers of values that do not handle
//! words read the `/1` form only (the port's class-record reader refuses a model with a flavour group,
//! `FlavourFactor`). `class_bases.jsonl` keeps `/1`: its basis is the gauge basis; `heads.groups` lists no flavour
//! group (it has no port head). The residual statement of a coordinates line covers the gauge components; the flavour
//! part is checked at a numeric dimension by `networks-verify --flavour-values` (`verify::verify_flavour`).
//!
//! FORMAT ADDITION (NO byte of an output of a model WITH values changes): THE NETWORKS-ONLY MODE IS NAMED. For a model
//! whose index block has NO values (no concrete model) the DOT-only mode writes `networks.jsonl` and
//! `class_bases.jsonl` but no `coordinates.jsonl` and no basis, BY DESIGN; every class line of such a run then carries
//! the key `"mode": "networks_only"` (absent from every line of a model with values), and its fixed texts that describe
//! groups and the prime-field arithmetic, `arithmetic` and `heads.text`, are null (`heads.groups` lists the block's
//! groups as before; `conventions` is the block's own field, copied as before); the builder says so on its stdout
//! ("networks only: ..."). The strict reader accepts `mode` only with that one value and only on a line without values
//! (a concrete model, a basis or computed zeros with `mode`: refused), refuses the mode with a fixed text not null, and
//! refuses a line without `mode` whose fixed texts are null (lost, not by design).
//!
//! NOTE: (1) the class record's `c12` keys are `summary`, `unclean`, `cleaned`: `unclean` and `cleaned` count the
//! graphs whose RAW record has an engine check flag raised, and whose RAW record was cleaned by the engine's exact
//! reduction; (2) `heads` (in `class_bases.jsonl` and the class header) is an OBJECT `{"text", "groups"}` that names,
//! per group, the declared tensor each port head denotes with its slot order (from the model's `groups[].heads`), so
//! that a reader with only the file and the model evaluates every basis expression.
//!
//! NOTE: a basis `delta[G](x, y)` joins one label of the group's `F` space and one of its dual `Fbar`, IN EITHER ORDER
//! (the port writes `delta` as a symmetric head, whose arguments Symbolica orders; about 19 classes have the `Fbar`
//! label first); `HEADS_TEXT` ("x an F label, y an Fbar label") and the entry `heads.groups[].delta.slots` are kept
//! byte for byte (they are written in every output) and name the two spaces, NOT an order. `T[G](a, i, j)` keeps its
//! order exactly (`a` adjoint, `i` the row in `Fbar`, `j` the column in `F`) and `epsf[G]` its order with the sign of
//! the reordering carried by the term's `coef` (the port's `epsf` is antisymmetric: that is the `-1` of two classes).
//! The readers check every factor's slot types (`check_basis_slots`): `T` (A, Fbar, F) in that order; `epsf` all F or
//! all Fbar; `delta` one F and one Fbar; every summed label on one F-type and one Fbar-type slot (or two adjoint).
//!
//! NOTE: two keys name the model: `model_fingerprint` (FeynKit's `Model::fingerprint()` of the loaded model, the value
//! the DOTs carry in their graph attribute `model_fingerprint`) and `model_file_sha256` (the sha256 of the model FILE's
//! bytes, what `sha256sum` prints) stands beside it, in `networks.jsonl`, `class_bases.jsonl` and the class header.
//!
//! FORMAT ADDITION: the class header has `loop_ratio` (the engine's per-loop ratio the weight `(-1)^(order - loops)`
//! assumes, `"-1"`) and `loop_ratio_from` (`"records"`: read from the summed records' `loop_ratio`, equal in all;
//! `"engine_settings"`: the raw records of today's engine carry no such field, so the tool computes it from the
//! engine's BMHV settings with `gammalooprs::uv::bmhv_order1::loop_ratio`, the runner's own function); a contracted
//! line may copy a raw `loop_ratio`; the class sum refuses by name (`loop_ratio`) records that differ among themselves,
//! some with and some without it, or a ratio other than `-1`.
//!
//! NOTE: (1) the generator matrices are NAMED (`sigma_1..3 / 2`; `lambda_1..8 / 2` with their standard phases); (2) the
//! example's normalisation and Gram entry of `T[W](o(1,0),s(1),s(2))*T[W](o(2,0),s(2),s(1))` are 3/4 (test
//! `networks_values`: `(n^2 - 1)/4`);
//! (3) `occurrences[].row` is defined through the format-2 `color_structures`; (4) FORMAT: every group entry of
//! `heads` gains `"delta"` (the built-in delta a basis `delta` head denotes, with its slot order).
//!
//! THE FROZEN FORMATS of the DOT-only mode. This module documentation is THE REFERENCE TEXT of the formats; the types
//! below write and read them (a reader refuses an unknown or a missing key by name, `format_key`). Every number written
//! is exact text; how it was obtained is stated in the header of the file that holds it (`arithmetic`), never claimed
//! "exact" beyond that.
//!
//! # Files
//!
//! Per class `<class>` (the class name as the graph ids carry it: the class fields joined by `_`), the DOT-only mode
//! writes, from the DOTs and the model alone, without engine records:
//! - `<out>/<class>/networks.jsonl`: one line per (graph, decoration) ([`NetworksLine`]), for every model with an
//!   `index_model` block, values or not; the empty decoration `[]` of a label-free graph has its line;
//! - `<out>/<class>/coordinates.jsonl`: one line per line of `networks.jsonl`, same order ([`CoordinatesLine`]),
//!   ONLY for a model with groups and values (its concrete model named), never inside `networks.jsonl`;
//! - `<out>/class_bases.jsonl`: ONE line per class of the run ([`ClassBasisLine`]), refused classes and classes without
//!   graphs included.
//!
//! The contraction tool writes per chunk `contracted.jsonl` ([`CONTRACTED_SCHEMA`], one line per graph) and per class
//! at the barrier `class_record.json` ([`CLASS_RECORD_SCHEMA`], one JSON document). Lines of `networks.jsonl` and
//! `coordinates.jsonl` are sorted by graph id, then by decoration (`labels`, in the order of [`Monomial`]);
//! `class_bases.jsonl` by class name.
//!
//! # Common pieces
//!
//! - **monomial / decoration** (`labels`): an array of `[label_id, vertex]` pairs, ascending (by label id, then
//!   vertex), one pair per labelled occurrence; `label_id` is the row's `label` of `index_model.rules`, `vertex` the
//!   DOT vertex id (the node's `id`, the second argument of `lab(<id>, <vertex>)` in the DOT and the records). `[]` is
//!   the unit monomial of a graph without labelled occurrence. EXACTLY the monomial of `occurrence_labels.monomials`
//!   and `input_monomials[].labels`; the join of a line to the raw Lorentz-Dirac coefficient of a record is (`graph` =
//!   record `id`, `labels`).
//! - **number** (`qi`): a string in `index_model::Qi::to_text` form (`"3"`, `"-1/2"`, `"i"`, `"-1/2*i"`,
//!   `"(1/2+3*i)"`), read by `Qi::parse`. An element of `Q(i)`.
//! - **label** (argument of a factor): `{"leg": k, "slot": s}` an OPEN label: slot `s` (0-based) of the particle
//!   entry of CLASS LEG `k` (1-based class position), or `{"sum": n}` (n >= 1) a SUMMED label, exactly twice in its
//!   product. This is `index_model::Label` (`OpenLabel {leg, slot}`, `Summed(n)`).
//! - **slot** of a leg: `{"space": <declared space>, "group": <group name> | null, "rep": "A" | "F" | "Fbar" | null}`
//!   (`group`, `rep` from the group whose `spaces` map names the space; `null` for a space of no group).
//! - **class leg** (`legs[]`; [`ClassLeg`]): `{"leg": k, "particle": <in `networks.jsonl`: the format-2 name of the
//!   vertex leg it binds, all legs incoming; in `class_bases.jsonl` and the class header: the CLASS FIELD (the same
//!   name for a multiplet model; for a model of components, the field whose component the graph carries)>, "state":
//!   "incoming" | "outgoing" (the DOT's `external.state`), "external_index": i (the DOT's `external.index`), "slots":
//!   [slot..] (the particle's effective entry)}`. In `networks.jsonl` each leg also carries the graph's join: `"edge"`
//!   (DOT edge id of the external edge), `"edge_particle"` (the edge's `particle`), `"vertex"` (DOT vertex id it ends
//!   on), `"vertex_slot"` (its 0-based leg position in that vertex's rule: `target_slot` for `ext -> v`, `source_slot`
//!   for `v -> ext`).
//!
//! **THE LEG JOIN (a rule, with its counter-example).** Class leg `k` is NOT in general the external edge with
//! `external.index` `k - 1`: the generator numbers the class's INCOMING legs first (particles with a positive PDG code,
//! in class order), then the OUTGOING ones (negative code, in class order) (`fr/group_graphs.rs`, `Scheme::process`:
//! `position[i]` is the class leg of external index `i`). Counter-example: class `gh_G Qbar src_Qbar`, DOT a graph of
//! `gh_G_Qbar_src_Qbar` (su2_check): `external.index` 1 is `src_Qbar2`, class leg 3; `external.index` 2 is `Q2`
//! outgoing, class leg 2. The builder recomputes `position` from the class and refuses by name (`leg_join`) a DOT whose
//! external states or particles disagree. A reader joins a class leg to a DOT by `external_index` (or `edge`) and to an
//! engine record by `edge` (= record `legs[].edge`), never by position. The particle of a class leg is the vertex
//! leg's: for `ext -> v` (incoming) the edge particle, for `v -> ext`
//! (outgoing) its antiparticle. Internal half-edges: `leg(k)` of a row at vertex `v` binds the half-edge whose
//! `source_slot` / `target_slot` at `v` is `k - 1`; the rule's leg particle is the edge particle `P` at the target
//! end and `anti(P)` at the source end (undirected: `P` at both, self-conjugate); a propagator joins slot `s` of its
//! two ends by `delta[S](x_source, x_target)`, `S` the target end's slot space (a declared metric replaces it).
//!
//! # `networks.jsonl` ([`NETWORKS_SCHEMA`])
//! ```text
//! {"schema": "gamma5.multiplet.networks/1", "class": "W_W", "graph": "W_W-0123456789abcdef", "loops": 2,
//!  "model_fingerprint": <DOT graph attribute model_fingerprint>, "model_file_sha256": <sha256 of the model file>,
//!  "index_model_sha256": <index_model::fingerprint>,
//!  "labels": [[101, 3]],
//!  "occurrences": [{"vertex": 0, "rule": "S0_W_W_W", "row": 0, "label": null},
//!                  {"vertex": 3, "rule": "S0_W_W_W_W", "row": 0, "label": 101}, ...],
//!  "legs": [{"leg": 1, "particle": "W", "state": "incoming", "external_index": 0,
//!            "slots": [{"space": "W.A", "group": "W", "rep": "A"}],
//!            "edge": 0, "edge_particle": "W", "vertex": 0, "vertex_slot": 0}, ...],
//!  "multidegree": {"physical": {"GW": 4}, "bookkeeping": {}},
//!  "network": {"zero": false, "sha256": <CanonicalNetwork::sha256>, "canonical": <CanonicalNetwork::to_bytes>,
//!              "terms": [{"coef": "-1", "params": {}, "dims": {"number": 1, "symbols": {}},
//!                         "factors": [{"head": "epsA", "args": [{"leg": 1, "slot": 0}, {"sum": 1}, {"sum": 2}]},
//!                                     {"head": "delta", "space": "W.A", "args": [{"leg": 2, "slot": 0}, {"sum": 3}]}],
//!                         "content": {"epsA": 2}}]}}
//! ```
//! - `model_fingerprint` (here, in `class_bases.jsonl` and the class header): FeynKit's `Model::fingerprint()` of the
//!   model the run loads (FeynKit's hash of the parsed model, computed by FeynKit; in a DOT its graph attribute
//!   `model_fingerprint`, which FeynKit checks against the loaded model when it reads the DOT); NOT a hash of the file.
//!   `model_file_sha256`: the sha256 (lower-case hex) of the model FILE's bytes, as `sha256sum` prints it
//!   (`group_graphs::Scheme::model_sha256`). `index_model_sha256`: `index_model::fingerprint` of the block.
//! - `occurrences`: EVERY vertex of the DOT with an interaction, ascending `vertex`; `row` is the 0-based position of
//!   the row the decoration chooses among the rule's label rows `(<row>)*lab(<id>)` in the model's format-2
//!   `vertex_rules[].color_structures` (0 for a rule with one row, which carries no label), `label` that row's id. The
//!   format-2 rows are in the order of the block's `index_model.rules[rule].rows` (the block is the authority and the
//!   model's rows must match it): the builder refuses by name a model where they differ (`label_rows_disagree`), so a
//!   reader may take the row order from `color_structures` alone.
//! - `multidegree`: the sum over the occurrences of their rules' coupling-order maps, split by format 2's order kind:
//!   `physical` = kind `coupling`, `bookkeeping` = every other kind; orders with power 0 omitted.
//! - `network`: THE canonical form (`ValidatedModel::canonical`, the one function) of the decoration's network `C_d`:
//!   `canonical` is its byte encoding (`gamma5-canon/1` text) and `sha256` its hash; `terms` the same terms as JSON.
//!   `zero` is true iff the canonical form has no term: a STRUCTURAL zero (symmetries, no identity applied), never a
//!   value zero (that is `coordinates.jsonl`'s). Per term: `coef` its number; `params` the parameter monomial (name ->
//!   power); `dims` THE DIMENSION FACTOR of closed delta loops, `number` times `symbols` (declared dimension symbols ->
//!   power), apart from `coef` and `params`; `factors` the declared tensors (`head` = tensor name) and the open-open
//!   deltas left by the canonical form (`head` = `"delta"`, with `space`: first argument in `space`, second in its
//!   dual); `content` the exact TENSOR CONTENT of the product (declared tensor -> count; deltas not counted), kept
//!   apart from the multidegree.
//!
//! # `coordinates.jsonl` ([`COORDINATES_SCHEMA`])
//! ```text
//! {"schema": "gamma5.multiplet.coordinates/1", "class": "W_W", "graph": "W_W-0123456789abcdef", "labels": [[101, 3]],
//!  "network_sha256": <equal to the networks.jsonl line's>, "index_model_sha256": ..., "concrete_model": "sm_one_family",
//!  "basis_id": "W_W/0123456789abcdef", "basis_sha256": ...,
//!  "coordinates": [{"j": 0, "dimension_factor": {}, "value": "-6"}],
//!  "zero": false, "residual": {"zero": true, "components": 9, "evaluations": 24}, "primes": [2146435201, 1074266113, 1107296257]}
//! ```
//! - `coordinates`: for EVERY `j` of the class basis (ascending), the coordinate `c_j` of `C_d = sum_j c_j B_j` (`c =
//!   G^-1 <B*, C>`), zeros written (`"0"`); `dimension_factor` is the monomial of the declared dimension symbols the
//!   concrete model leaves UNBOUND (`{}` when every dimension is bound: bound ones are multiplied into `value`); one
//!   entry per (`j`, `dimension_factor`), ascending. A class basis with no element (no invariant) gives `"coordinates":
//!   []`.
//! - `zero`: every coordinate is zero: a COMPUTED zero of the contraction with values (with the residual below).
//! - `residual`: `C_d - sum_j c_j B_j` was evaluated at EVERY component of the open labels in every prime and every
//!   embedding used (`components` = number of components of the open labels, `evaluations` = components x primes x
//!   embeddings) and is zero there; a non-zero residual is a refusal by name (`residual`), never a line.
//! - `primes`: the primes the reconstruction used, the last one the confirming prime (see `arithmetic`).
//!
//! # `class_bases.jsonl` ([`CLASS_BASIS_SCHEMA`])
//! ```text
//! {"schema": "gamma5.multiplet.class_basis/1", "class": "W_W", "legs": [<class legs>],
//!  "model_fingerprint": ..., "model_file_sha256": ..., "index_model_sha256": ..., "concrete_model": "sm_one_family" | null,
//!  "conventions": <index_model.conventions, copied>, "heads": <heads object>, "arithmetic": <ARITHMETIC_TEXT object>,
//!  "status": "generated" | "refused" | "no_graphs", "refusal": null | {"name", "graph", "labels", "detail"},
//!  "counts": {"graphs": 7, "decorations": 9, "computed_zero_decorations": 1 | null, "computed_zero_graphs": 0 | null},
//!  "basis": null | {"id": "W_W/<first 16 hex of sha256>", "sha256": <sha256 of the canonical JSON bytes of
//!            {"elements", "gram", "groups"}>,
//!            "groups": [{"group": "W", "kind": "SU", "n": 2, "slots": [{"leg": 1, "slot": 0, "rep": "A"}, ...],
//!                        "spanning": 1, "chosen": [0], "rank": 1, "null_space_dimension": 1, "invariant_count": 1}],
//!            "elements": [{"j": 0, "name": "W0", "per_group": [0],
//!                          "expression": [{"coef": "1", "factors": [{"head": "T", "group": "W", "args": [..]}, ..]}],
//!                          "text": "1*T[W](o(1,0),s(1),s(2))*T[W](o(2,0),s(2),s(1))", "normalisation": "3/4"}],
//!            "gram": [["3/4"]], "completeness": {"rank": 1, "null_space_dimension": 1, "invariant_count": 1}}}
//! ```
//! - `status`: `generated` (graphs exist, every network built and, with values, projected with a zero residual);
//!   `refused` (with `refusal`: the first refusal by name, the graph and decoration where it happened); `no_graphs`
//!   (the class has no graph at the run's order: NOT a zero; the reader decides "proved empty" or "refused" for the
//!   plan). This mode never writes "proved empty".
//! - `counts.computed_zero_*`: decorations (graphs) whose coordinates are all zero; `null` without values.
//! - `basis` (`null` for a model without values or groups, and for a class refused before its basis): the class basis
//!   is the PRODUCT over the class's groups with declared spaces (in the order of `index_model.groups`) of one basis
//!   per group; a U(1) group without spaces contributes nothing (factor 1). Per group: `slots` the open slots of the
//!   class in that group's spaces (class leg order, then slot order); `spanning` the size of the port's spanning set
//!   (`bases::group_tensors` on those slots), `chosen` the indices of its maximal independent subset in the set's order
//!   (by value), `rank` its size, `null_space_dimension` the dimension of the joint null space of the generators on the
//!   ordered-tuple space (`GaugeFactor::invariant_tensors`), `invariant_count` = `classes::invariant_trace(factor,
//!   [(rep of slot, 1)..])`. COMPLETENESS: `rank == null_space_dimension == invariant_count` for every group, else the
//!   class is refused by name (`basis_incomplete`); `completeness` holds the products over the groups. `elements`: the
//!   product basis, `j` = 0, 1, ... in lexicographic order of `per_group` (the index into each group's chosen elements,
//!   groups in `groups` order); a class without any group slot has ONE element `j = 0` with `expression` `[{"coef":
//!   "1", "factors": []}]`; a group with `null_space_dimension` 0 makes `elements` empty (every network of the class
//!   must then contract to zero). `expression`: the element in the PORT's heads on the class's leg labels (summed
//!   labels renumbered across the groups' factors), terms of factors `{"head": "T" | "delta" | "epsf", "group":
//!   <group>, "args": [label..]}` with the meaning of `heads`; `text` a print of it (heads written `T[<group>]`, labels
//!   `o(leg,slot)`, `s(n)`); `normalisation` = `<B_j*, B_j>` (sum over components of `|B_j|^2`); `gram[j][k]` = `<B_j*,
//!   B_k>`.
//! - `heads` ([`heads_json`]): `{"text": <HEADS_TEXT>, "groups": [{"group": <name>, "kind": "SU", "n": n, "spaces":
//!   {"A": <space>, "F": <space>, "Fbar": <space>}, "T": {"tensor": <groups[].heads.generator> | null, "slots": [A,
//!   Fbar, F spaces]}, "epsf": [{"tensor": <an epsilon of groups[].heads.epsilon>, "slots": [..]}..], "structure":
//!   <groups[].heads.structure> | null, "dsym": <groups[].heads.dsym> | null, "delta": {"tensor": "delta[<F space>]",
//!   "slots": [<F space>, <Fbar space>]}}]}` for every group of the block with `spaces` (ordered as
//!   `index_model.groups`). Port head -> declared tensor: `T[G](a, i, j)` IS the group's generator tensor with its
//!   slots in the same order (a in `A`, i in `Fbar` = the row, j in `F` = the column); `epsf[G](x_1..x_N)` IS the
//!   epsilon tensor of the group whose slots are all in the space of the `x` (all `F` or all `Fbar`), arguments in the
//!   same order, the sign of a reordering in the term's `coef`; `delta[G](x, y)` IS the built-in delta of the group's
//!   `F` space joining its two arguments, ONE an `F` label and the OTHER an `Fbar` label, IN EITHER ORDER (the entry's
//!   `delta.slots` names the two spaces, not an order; `HEADS_TEXT`'s "x an F label, y an Fbar label" likewise; both
//!   are kept as written for byte identity of the outputs). The numerical meaning (`text`, [`HEADS_TEXT`]): `T(a, i,
//!   j)` = `(T_F^a)_{i j}` of the group (Pauli / 2 for SU(2), Gell-Mann / 2 for SU(3), in `fr/groups`' order), `a` an
//!   adjoint label, `i` the ROW (on the barred side: paired with an `Fbar` leg slot or a `T`'s column), `j` the COLUMN;
//!   the structure tensor of the group is DEFINED by `[T^a, T^b] = i f^{abc} T^c` and does not occur in a basis;
//!   `delta(x, y)` = `delta_{xy}` (an `F` label with an `Fbar` label, or two adjoint labels); `epsf(i_1, .., i_N)` =
//!   the Levi-Civita symbol with `epsf(1, 2, .., N) = +1` (components 1-based), on N labels all `F` or all `Fbar`
//!   (convention (iii): `eps_12 = +1`).
//!
//! # `arithmetic` (in `class_bases.jsonl` and the class record header; [`ARITHMETIC_TEXT`])
//! Every coordinate, normalisation and Gram entry is computed in prime fields `GF(p)` (the primes of
//! `exact::PrimeSequence::standard`, in which `-1, 2, 3, 5, 6, 7, 10` are squares), in EVERY embedding of the
//! number field of the values: both signs of `i` and, when an SU(3) group is present (its tables hold `sqrt 3`),
//! both signs of `sqrt 3` (four embeddings; the `sqrt 3`-conjugate tables are `fr/groups`' tables with the adjoint
//! component of the last diagonal generator negated on every adjoint slot); a coordinate must be the same in both
//! signs of `sqrt 3` (else refused, `sqrt3_dependent`); its real and imaginary parts come from the two signs of `i`
//! (`PrimeField::split_gaussian`). Each rational is RECONSTRUCTED by the Chinese remainder theorem over the first
//! `k` primes and CONFIRMED by prime `k + 1` (`exact::reconstruct_rationals_over`, `k` up to 7): the reconstruction
//! bound is `|numerator|, |denominator| <= floor(sqrt(M / 2))`, `M` the product of the `k` primes (about 2^15 for one
//! prime of 31 bits, 2^30 for two). A failed reconstruction (no confirmation within 8 primes) is a refusal by name
//! (`reconstruction`); a non-zero residual in ANY prime or embedding is a refusal by name (`residual`); neither ever
//! falls back to another value. What this establishes: the written rational is the unique one within the bound
//! that agrees with every computation in `k + 1` independent primes; the contraction itself is checked against
//! `index_model::values::evaluate` on small networks (tests) and, on every class, by the second implementation
//! (rung C).
//!
//! # Class record `class_record.json` ([`CLASS_RECORD_SCHEMA`])
//! ```text
//! {"schema": "gamma5.multiplet.class/1",
//!  "header": {"class": "W_W", "order": 2, "legs": [<class legs, each also with "edge", "momentum", "hedge" of the
//!             engine records' legs[] joined by edge>], "formulation": "multiplet",
//!             "emission_mode": "ordered_assignments", "key_form": "gamma5_index/1", "value_form": "bmhv_blocks/2",
//!             "model_fingerprint": ..., "model_file_sha256": ..., "index_model_sha256": ..., "concrete_model": ...,
//!             "engine_commit": ...,
//!             "contraction_tool_commit": ..., "conventions": {..}, "heads": <heads object>, "arithmetic": {..},
//!             "momentum_eliminated": 2 | null, "dimensions": {"N_g": 3}, "row_form": <the run's setting> | null,
//!             "loop_ratio": "-1", "loop_ratio_from": "records" | "engine_settings"},
//!  "basis": <the class's class_bases.jsonl "basis", identical>,
//!  "keys": [{"r": 0, "k": 3, "by_invariant": [{"j": 0, "dimension_factor": {}, "value": <group_sum's canonical
//!            text of sum_graphs (-1)^(order-loops) value_j>, "terms": 4}]}],
//!  "keys_zero_in_sum": [{"r": 0, "k": 5, "j": 0, "dimension_factor": {}}],
//!  "graphs": [{"id": ..., "loops": 2, "weight": 1, "computed_zero": false,
//!              "decorations": [{"labels": [[101, 3]], "network_sha256": ..., "computed_zero": false}]}],
//!  "c12": {"summary": <group_sum's c12 over the contracted records' verbatim copies> | null, "unclean": 0, "cleaned": 2},
//!  "refusals": []}
//! ```
//! - `keys`: one entry per `(r, k)` (ascending) with a non-zero sum for some `j`; `by_invariant` per (`j`,
//!   `dimension_factor`) (ascending) with a non-zero sum; `value` and `terms` are `group_sum`'s (one call per (`j`,
//!   `dimension_factor`) on the contracted records flattened to that `j`; weight `(-1)^(order - loops)`, the graph's
//!   overall factor inside its values). `keys_zero_in_sum`: the (`r`, `k`, `j`, `dimension_factor`) some graph holds
//!   whose sum is zero. `graphs[].computed_zero`: every decoration's coordinates zero.
//! - `c12.summary`: `group_sum`'s `c12` (unchanged). `c12.unclean`: the number of graphs whose RAW record is unclean
//!   (one of the engine's `checks` flags is true: `gammaloop-renorm-forest` `record_unclean`); `c12.cleaned`: the
//!   number whose RAW record was cleaned by the engine's exact reduction (`removed_by_exact_reduction` or
//!   `exact_reduction` set and not false, empty or zero: `record_cleaned`) or whose contracted line carries erased
//!   groups (groups on coloured elements only leave no trace in the first two) (changed after the freeze, see the top).
//! - `refusals`: always `[]` (a refused class has no class record; its refusal is in `class_bases.jsonl`).
//!
//! # Contracted graph record `contracted.jsonl` ([`CONTRACTED_SCHEMA`])
//! The raw record's fields copied verbatim EXCEPT: `index_model` (`{"sha256": <same>, "state": "contracted"}`),
//! `key_form` (`"gamma5_index/1"`), `keys` (replaced), and the label-bearing fields REMOVED and named in
//! `contraction.removed_fields`: `occurrence_labels`, `input_monomials`, `elements`, `keys_before_mass_identification`,
//! `numerators_at_tag_zero`, `key_terms` (a contracted record holds no label). Added: `"value_form": "bmhv_blocks/2"`,
//! `"class_legs"` (the class legs with the graph's join), `"decorations": [{"labels", "network_sha256"}]`,
//! `"contraction": {"schema": "gamma5.multiplet.contracted/1", "tool_commit", "basis_id", "basis_sha256",
//! "removed_fields": [..]}` (a direct run's line also `raw_line_sha256` and, where there are any, `closed_elements`,
//! [`crate::campaign`]); `"keys": [{"r", "k", "by_invariant": [{"j", "dimension_factor", "value"}]}]` with
//! `value = sum_m c_{m,j} V_m(r,k)` (the `/2` text; zero values omitted). `c12` is the raw field verbatim.

use std::collections::BTreeMap;

use serde_json::{Map, Value, json};

use crate::index_model::{Qi, canonical_json_bytes};

/// Schema of a `networks.jsonl` line.
pub const NETWORKS_SCHEMA: &str = "gamma5.multiplet.networks/1";
/// Schema of a `coordinates.jsonl` line.
pub const COORDINATES_SCHEMA: &str = "gamma5.multiplet.coordinates/1";
/// Schema of a `class_bases.jsonl` line.
pub const CLASS_BASIS_SCHEMA: &str = "gamma5.multiplet.class_basis/1";
/// Schema of a class record.
pub const CLASS_RECORD_SCHEMA: &str = "gamma5.multiplet.class/1";
/// The schema `/2` of a class record: a record with the direct stamp (`ClassHeader.direct`); the per-invariant
/// `flavour` key is defined in this `/2` too. The ONE constant of this schema: a direct class record's header
/// carries the value form [`DIRECT_VALUE_FORM`], `direct_option`, `constant` and the three flagged-group fields
/// ([`crate::direct_admission::D21_FIELDS`]).
pub const CLASS_RECORD_SCHEMA_V2: &str = "gamma5.multiplet.class/2";
/// The value form of the direct method's records: the direct key form, defined once
/// ([`crate::direct::DIRECT_KEY_FORM`]).
pub use crate::direct::DIRECT_KEY_FORM as DIRECT_VALUE_FORM;
/// The `constant` of a direct class sum over ONE chunk's contracted lines (`gammaloop-contract-networks class-sum
/// --chunk`): a partial sum, never a class record. Every final reader refuses it by name (`PartialClassRecord`).
pub const PARTIAL_CONSTANT: &str = "partial";

/// Whether a class record's document is of the direct method: the schema [`CLASS_RECORD_SCHEMA_V2`], or a header with
/// the direct stamp (THE predicate, the [`crate::direct_admission::class_header_stamped`]).
pub fn is_direct_class_record(v: &Value) -> bool {
    v["schema"] == CLASS_RECORD_SCHEMA_V2 || crate::direct_admission::class_header_stamped(&v["header"])
}

/// The refusal of a partial class sum ([`PARTIAL_CONSTANT`]) by a final reader, by name; `None` for any other
/// document.
pub fn partial_class_record(v: &Value) -> Option<String> {
    (v["header"]["constant"] == PARTIAL_CONSTANT).then(|| {
        format!(
            "PartialClassRecord: class {}: the constant {PARTIAL_CONSTANT:?} is a sum over one chunk (--chunk), not a \
             class record; a final reader takes the class sum over the class's whole roster",
            v["header"]["class"]
        )
    })
}

/// Schema named in a contracted record's `contraction` field.
pub const CONTRACTED_SCHEMA: &str = "gamma5.multiplet.contracted/1";
/// The schema `/2` of a contracted line: a line with the direct stamp (and `flavour` key).
pub const CONTRACTED_SCHEMA_V2: &str = "gamma5.multiplet.contracted/2";

/// THE version rule of the class and contracted formats, in one place: a document with the direct stamp is `/2`
/// ([`CLASS_RECORD_SCHEMA_V2`], [`CONTRACTED_SCHEMA_V2`]); a tagged one-family document stays `/1`, byte for byte.
/// Returns `(class record schema, contracted schema)`.
#[must_use]
pub fn schemas(direct: bool) -> (&'static str, &'static str) {
    if direct {
        (CLASS_RECORD_SCHEMA_V2, CONTRACTED_SCHEMA_V2)
    } else {
        (CLASS_RECORD_SCHEMA, CONTRACTED_SCHEMA)
    }
}

/// THE version rule on a document read: `schema` is the document's, `stamped` whether it
/// carries any direct field ([`crate::direct_admission::DIRECT_FIELDS`] or the direct value form), `form` the LOADED
/// MODEL's value form (decided once from the model's flavour group and passed by every caller, never taken from the
/// document). Refusals, each with its parent's name and condition: a stamped document under a flavoured model
/// (`SymbolicModelAdmissionOwed`: the symbolic direct reader is owed); `/1` with a stamp (`DirectStampInSchemaV1`);
/// `/2` without one under [`ValueForm::Plain`] (`SchemaV2WithoutDirectStamp`). Any other schema is the reader's to
/// refuse, by [`schema_of_form`] at each parent's place.
fn admit_schema(
    what: &str,
    schema: &Value,
    stamped: bool,
    form: ValueForm<'_>,
    v1: &str,
    v2: &str,
) -> Result<(), FormatError> {
    if stamped && matches!(form, ValueForm::Flavoured(_)) {
        return Err(symbolic_direct_owed(what));
    }
    if schema == v1 && stamped {
        return Err(ferr(format!(
            "DirectStampInSchemaV1: a {what} of schema {v1} carries the direct stamp; a document with the direct stamp is {v2} (refused)"
        )));
    }
    if schema == v2 && !stamped && matches!(form, ValueForm::Plain) {
        return Err(ferr(format!(
            "SchemaV2WithoutDirectStamp: a {what} of schema {v2} without the direct stamp (the flavour key of {v2} is not read by this reader; refused)"
        )));
    }
    Ok(())
}

/// The schema a strict reader reads in the form `form`, each form's refusal of any other by its parent's name: under
/// [`ValueForm::Plain`] the `/1` of `direct-run` (`{ctx}.schema: <schema>`, the text at the place); under
/// [`ValueForm::Flavoured`] [`check_schema`] (`flavour_schema`). Returns the version read.
fn schema_of_form(schema: &Value, form: ValueForm<'_>, v1: &str, v2: &str, ctx: &str) -> Result<FormatVersion, FormatError> {
    match form {
        ValueForm::Plain => {
            if *schema != v1 {
                return Err(ferr(format!("{ctx}.schema: {schema}")));
            }
            Ok(FormatVersion::V1)
        }
        ValueForm::Flavoured(_) => check_schema(schema, form, v1, v2, ctx),
    }
}

/// THE predicate of a contracted line with the direct stamp (one predicate for the strict reader,
/// [`ContractedLine::read_any`]'s flavoured arm and the class sum): a direct field
/// ([`crate::direct_admission::DIRECT_FIELDS`]), or `key_form` or `value_form` equal to
/// [`crate::direct::DIRECT_KEY_FORM`]. Not an object: `false`.
pub fn contracted_line_stamped(v: &Value) -> bool {
    let Some(o) = v.as_object() else { return false };
    crate::direct_admission::DIRECT_FIELDS.iter().any(|f| o.contains_key(*f))
        || o.contains_key(crate::direct_admission::ERASED_GROUPS_FIELD)
        || o.get("key_form").and_then(Value::as_str) == Some(crate::direct::DIRECT_KEY_FORM)
        || o.get("value_form").and_then(Value::as_str) == Some(crate::direct::DIRECT_KEY_FORM)
}

/// The refusal of a document with the direct stamp under a model with a flavour group: the symbolic direct reader
/// is owed, refused by the existing name `SymbolicModelAdmissionOwed` ([`crate::direct_closing::symbolic_owed`]).
fn symbolic_direct_owed(what: &str) -> FormatError {
    ferr(
        crate::direct_closing::symbolic_owed(
            crate::direct_closing::DirectClosingError::SymbolicModelAdmissionOwed,
            &format!("a {what} with the direct stamp under a model with a flavour group (the symbolic direct reader)"),
        )
        .to_string(),
    )
}

/// Schema of a `coordinates.jsonl` line whose coordinates carry a flavour factor (FORMAT ADDITION, see the
/// module text).
pub const COORDINATES_SCHEMA_FLAVOUR: &str = "gamma5.multiplet.coordinates/2";
/// Schema of a class record whose values carry a flavour factor: THE `/2` ([`CLASS_RECORD_SCHEMA_V2`]).
pub const CLASS_RECORD_SCHEMA_FLAVOUR: &str = CLASS_RECORD_SCHEMA_V2;
/// Schema named in a contracted record whose values carry a flavour factor: THE `/2` ([`CONTRACTED_SCHEMA_V2`]).
pub const CONTRACTED_SCHEMA_FLAVOUR: &str = CONTRACTED_SCHEMA_V2;
/// The key form of contracted and class records.
pub const KEY_FORM: &str = "gamma5_index/1";
/// The form of each value of a contracted or class record.
pub const VALUE_FORM: &str = "bmhv_blocks/2";
/// The label-bearing raw fields a contracted record does not carry.
pub const REMOVED_FIELDS: &[&str] = &[
    "occurrence_labels",
    "input_monomials",
    "elements",
    "keys_before_mass_identification",
    "numerators_at_tag_zero",
    "key_terms",
];

/// The meaning of the basis heads (copied into every `class_bases.jsonl` line and class header).
pub const HEADS_TEXT: &str = "T(a,i,j) = (T_F^a)_{ij} with T_F^a = sigma_a/2 (a = 1,2,3; the Pauli matrices) for \
SU(2) and T_F^a = lambda_a/2 (a = 1..8; the Gell-Mann matrices in their standard order and phases, lambda_2 = \
[[0,-i,0],[i,0,0],[0,0,0]], lambda_5 = [[0,0,-i],[0,0,0],[i,0,0]], lambda_7 = [[0,0,0],[0,0,-i],[0,i,0]], lambda_8 = \
diag(1,1,-2)/sqrt(3)) for SU(3); adjoint component a-1 is T^a, fundamental components 1..N; a adjoint, i the ROW \
(barred side: paired with an Fbar leg slot or a T's column), j the COLUMN; the structure tensor is DEFINED by \
[T^a,T^b] = i f^{abc} T^c and does not occur in a basis; delta(x,y) = delta_{xy}, x an F label, y an Fbar label (the \
built-in delta of the group's F space); epsf(i_1..i_N) = Levi-Civita with epsf(1,2,..,N) = +1 (components 1-based) \
on N labels all F or all Fbar (eps_12 = +1). Labels: {leg,slot} open (class leg 1-based, slot of its particle entry \
0-based), {sum} summed. In GF(p), i and sqrt(3) are images of both signs (every embedding, see arithmetic).";

/// The `heads` object of `class_bases.jsonl` and the class header: [`HEADS_TEXT`] and, per group of the block with
/// `spaces`, the declared tensors its port heads denote (module documentation).
pub fn heads_json(block: &crate::index_model::IndexModel) -> Value {
    let slots_of = |name: &str| -> Value {
        block
            .tensors
            .iter()
            .find(|t| t.name == name)
            .map(|t| json!(t.slots))
            .unwrap_or(Value::Null)
    };
    let groups: Vec<Value> = block
        .groups
        .iter()
        .flatten()
        .filter(|g| g.kind != crate::index_model::GroupKind::Flavour)
        .filter_map(|g| {
            let spaces = g.spaces.as_ref()?;
            let heads = g.heads.clone().unwrap_or_default();
            Some(json!({
                "group": g.name,
                "kind": format!("{:?}", g.kind).to_uppercase(),
                "n": g.n,
                "spaces": spaces,
                "T": {"tensor": heads.generator, "slots": heads.generator.as_deref().map_or(Value::Null, slots_of)},
                "epsf": heads.epsilon.iter().flatten().map(|e| json!({"tensor": e, "slots": slots_of(e)})).collect::<Vec<_>>(),
                "structure": heads.structure,
                "dsym": heads.dsym,
                "delta": {"tensor": spaces.get("F").map(|f| format!("delta[{f}]")),
                          "slots": [spaces.get("F"), spaces.get("Fbar")]},
            }))
        })
        .collect();
    json!({"text": HEADS_TEXT, "groups": groups})
}

/// The slot types of every factor of a basis (TEXT CORRECTED, see the top): `T` (A, Fbar, F) in that order; `epsf`
/// all F or all Fbar; `delta` one F and one Fbar in either order; every summed label of a term on one F-type and one
/// Fbar-type slot, or on two adjoint slots. The open labels' types come from the class legs (`slots[].rep`).
pub fn check_basis_slots(basis: &Basis, legs: &[ClassLeg]) -> Result<(), FormatError> {
    #[derive(Clone, Copy, PartialEq, Eq, Debug)]
    enum Ty {
        A,
        F,
        Fbar,
    }
    let dual = |t: Ty| match t {
        Ty::A => Ty::A,
        Ty::F => Ty::Fbar,
        Ty::Fbar => Ty::F,
    };
    let open_ty = |leg: u32, slot: u32| -> Result<Ty, FormatError> {
        let l = legs
            .iter()
            .find(|l| l.leg == leg)
            .ok_or_else(|| ferr(format!("basis: label o({leg},{slot}) of no class leg")))?;
        match l.slots.get(slot as usize).and_then(|s| s.rep.as_deref()) {
            Some("A") => Ok(Ty::A),
            Some("F") => Ok(Ty::F),
            Some("Fbar") => Ok(Ty::Fbar),
            other => Err(ferr(format!("basis: label o({leg},{slot}) on a slot of rep {other:?}"))),
        }
    };
    for e in &basis.elements {
        for (n, t) in e.expression.iter().enumerate() {
            let ctx = format!("basis.elements[{}].expression[{n}]", e.j);
            // per argument: its type when known (open labels; T's positions)
            let mut summed: BTreeMap<u32, Vec<Option<Ty>>> = BTreeMap::new();
            let mut pending: Vec<(usize, Vec<Option<Ty>>)> = Vec::new(); // (factor, arg types) of epsf and delta
            for (k, f) in t.factors.iter().enumerate() {
                let mut tys: Vec<Option<Ty>> = Vec::new();
                for a in &f.args {
                    tys.push(match a {
                        LabelRef::Open { leg, slot } => Some(open_ty(*leg, *slot)?),
                        LabelRef::Sum(_) => None,
                    });
                }
                match f.head.as_str() {
                    "T" => {
                        let want = [Ty::A, Ty::Fbar, Ty::F];
                        if tys.len() != 3 {
                            return Err(ferr(format!("{ctx}: T with {} arguments", tys.len())));
                        }
                        for (i, (have, w)) in tys.iter_mut().zip(want).enumerate() {
                            if let Some(h) = have
                                && *h != w
                            {
                                return Err(ferr(format!("{ctx}: T argument {i} is {h:?}, {w:?} wanted (T keeps its order)")));
                            }
                            *have = Some(w);
                        }
                    }
                    "epsf" | "delta" => pending.push((k, tys.clone())),
                    other => return Err(ferr(format!("{ctx}: head {other}"))),
                }
                for (a, ty) in f.args.iter().zip(&tys) {
                    if let LabelRef::Sum(s) = a {
                        summed.entry(*s).or_default().push(if f.head == "T" { *ty } else { None });
                    }
                }
            }
            // epsf and delta: a summed argument takes the dual of its type at its T occurrence (a summed label without
            // a T occurrence is undetermined: refused)
            let mut known: BTreeMap<u32, Ty> = BTreeMap::new();
            for (s, v) in &summed {
                if let Some(t) = v.iter().flatten().next() {
                    known.insert(*s, *t);
                }
            }
            let ty_of = |a: &LabelRef, known: &BTreeMap<u32, Ty>, own: Option<Ty>| -> Option<Ty> {
                match a {
                    LabelRef::Open { .. } => own,
                    // a summed label's type HERE is the dual of its type at its other occurrence
                    LabelRef::Sum(s) => known.get(s).map(|t| dual(*t)),
                }
            };
            for (k, tys) in &pending {
                let f = &t.factors[*k];
                let here: Vec<Ty> = f
                    .args
                    .iter()
                    .zip(tys)
                    .map(|(a, o)| ty_of(a, &known, *o))
                    .collect::<Option<_>>()
                    .ok_or_else(|| ferr(format!("{ctx}: an argument of {} whose slot type is undetermined", f.head)))?;
                if f.head == "epsf" {
                    if !(here.iter().all(|t| *t == Ty::F) || here.iter().all(|t| *t == Ty::Fbar)) {
                        return Err(ferr(format!("{ctx}: epsf on {here:?} (all F or all Fbar wanted)")));
                    }
                } else if here.len() != 2 || !(here.contains(&Ty::F) && here.contains(&Ty::Fbar)) {
                    return Err(ferr(format!("{ctx}: delta on {here:?} (one F and one Fbar wanted, either order)")));
                }
            }
            // every summed label: twice, on dual slots (T's positions known; epsf/delta through `known`)
            for (s, v) in &summed {
                if v.len() != 2 {
                    return Err(ferr(format!("{ctx}: summed label s({s}) occurs {} times", v.len())));
                }
                if let [Some(a), Some(b)] = v.as_slice()
                    && dual(*a) != *b
                {
                    return Err(ferr(format!("{ctx}: summed label s({s}) on {a:?} and {b:?} (dual slots wanted)")));
                }
            }
        }
    }
    Ok(())
}

/// The arithmetic statement (the `text` of the `arithmetic` object).
pub const ARITHMETIC_TEXT: &str = "GF(p) in the primes of exact::PrimeSequence::standard, every embedding (both signs \
of i; with an SU(3) group also both signs of sqrt 3: four), the coordinate equal in both signs of sqrt 3, real and \
imaginary parts from the two signs of i; each rational reconstructed by CRT over the first k primes and confirmed by \
prime k+1 (k <= 7), bound |num|,|den| <= floor(sqrt(M/2)), M the product of the k primes; failed reconstruction: \
refusal `reconstruction`; non-zero residual in any prime or embedding: refusal `residual`; no fallback.";

/// The value object `v` with the key `flavour` added when present (absent without a flavour group).
fn with_flavour(mut v: Value, flavour: &Option<String>) -> Value {
    if let (Some(f), Some(o)) = (flavour, v.as_object_mut()) {
        o.insert("flavour".into(), json!(f));
    }
    v
}

/// The version of a file of the network and class formats (`coordinates.jsonl` lines, contracted lines, class
/// records). The version is decided by the LOADED MODEL, never by the file a reader reads. `/1`: a model without a
/// flavour group (every output of the one-family model, byte-identical). `/2`: the ONE schema of the additions: the
/// per-invariant key `flavour` (a model with a flavour group: EVERY value carries it, an empty file of values
/// included) and the class header's slot `direct` (the coloured mode; a reader refuses a header key it does not
/// know); each absent when unused. No `/3`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FormatVersion {
    /// `/1`.
    #[default]
    V1,
    /// `/2`.
    V2,
}

impl FormatVersion {
    fn schema<'a>(self, v1: &'a str, v2: &'a str) -> &'a str {
        match self {
            FormatVersion::V1 => v1,
            FormatVersion::V2 => v2,
        }
    }
}

/// The admission of a flavour text for ONE class of the LOADED MODEL: parsed (canonical), every letter of the model's
/// alphabet, every word typed, every chain on the class's start and end labels (`networks::flavour::FlavourCtx`).
pub trait FlavourAdmission {
    /// The canonical text admitted, or the refusal (`refused [<name>]: ...`).
    fn admit(&self, text: &str) -> Result<(), String>;
}

/// What the LOADED MODEL demands of a file of values (see [`FormatVersion`]). Every strict reader of a coordinates
/// line, a contracted line and a class record takes one; the file never chooses its own schema.
#[derive(Clone, Copy)]
pub enum ValueForm<'a> {
    /// A model without a flavour group (or a tool that handles no flavour words): schema `/1`; a value with a
    /// `flavour` key is refused.
    Plain,
    /// A model with a flavour group: schema `/2`; EVERY value carries `flavour`, admitted for the class.
    Flavoured(&'a dyn FlavourAdmission),
}

impl ValueForm<'_> {
    /// The version this form demands.
    pub fn version(&self) -> FormatVersion {
        match self {
            ValueForm::Plain => FormatVersion::V1,
            ValueForm::Flavoured(_) => FormatVersion::V2,
        }
    }
}

impl std::fmt::Debug for ValueForm<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            ValueForm::Plain => "ValueForm::Plain",
            ValueForm::Flavoured(_) => "ValueForm::Flavoured",
        })
    }
}

/// The name of the refusal of a value whose `flavour` key disagrees with the loaded model (present without a
/// flavour group, absent with one) or a file whose schema is not the model's.
pub const FLAVOUR_SCHEMA: &str = "flavour_schema";
/// The name of the refusal of a key repeated in one file of values.
pub const DUPLICATE_KEY: &str = "duplicate_key";

/// The keys of a value object under the loaded model's form: `Plain` refuses a `flavour` key, `Flavoured` requires
/// it and admits its text for the class (canonical, the model's alphabet, the class's labels).
fn value_keys<'a>(
    v: &'a Value,
    keys: &[&str],
    ctx: &str,
    form: ValueForm<'_>,
) -> Result<(&'a Map<String, Value>, Option<String>), FormatError> {
    let has = v.as_object().is_some_and(|o| o.contains_key("flavour"));
    match form {
        ValueForm::Plain => {
            if has {
                return Err(ferr(format!(
                    "{FLAVOUR_SCHEMA}: {ctx}: a flavour factor, the loaded model has no flavour group (or the reader handles no words)"
                )));
            }
            Ok((exact_keys(v, keys, ctx)?, None))
        }
        ValueForm::Flavoured(adm) => {
            if !has {
                return Err(ferr(format!(
                    "{FLAVOUR_SCHEMA}: {ctx}: a value without its flavour factor, the loaded model has a flavour group"
                )));
            }
            let mut with: Vec<&str> = keys.to_vec();
            with.push("flavour");
            let o = exact_keys(v, &with, ctx)?;
            let text = get_str(o, "flavour", ctx)?;
            adm.admit(&text).map_err(|e| ferr(format!("{ctx}.flavour: {e}")))?;
            Ok((o, Some(text)))
        }
    }
}

/// The schema of the file against the loaded model's form.
fn check_schema(schema: &Value, form: ValueForm<'_>, v1: &str, v2: &str, ctx: &str) -> Result<FormatVersion, FormatError> {
    let want = form.version();
    if *schema == want.schema(v1, v2) {
        return Ok(want);
    }
    Err(ferr(format!(
        "{FLAVOUR_SCHEMA}: {ctx}.schema: {schema}, the loaded model's is {:?} ({})",
        want.schema(v1, v2),
        match form {
            ValueForm::Plain => "no flavour group",
            ValueForm::Flavoured(_) => "a flavour group",
        }
    )))
}

/// Refuses a key that occurs twice (`duplicate_key`): a value is never summed silently with, nor dropped for, another
/// of the same key.
fn no_duplicates<K: Ord + std::fmt::Debug>(keys: impl Iterator<Item = K>, ctx: &str) -> Result<(), FormatError> {
    let mut seen = std::collections::BTreeSet::new();
    for k in keys {
        if seen.contains(&k) {
            return Err(ferr(format!("{DUPLICATE_KEY}: {ctx}: the key {k:?} occurs twice")));
        }
        seen.insert(k);
    }
    Ok(())
}

/// A refusal of a format reader.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[error("refused [format_key]: {0}")]
pub struct FormatError(pub String);

fn ferr(s: impl Into<String>) -> FormatError {
    FormatError(s.into())
}

/// A decoration / label monomial: `(label id, vertex)` pairs, ascending.
pub type Monomial = Vec<(u64, i64)>;

/// The JSON of a monomial.
pub fn monomial_json(m: &Monomial) -> Value {
    Value::Array(m.iter().map(|(l, v)| json!([l, v])).collect())
}

/// Reads a monomial (ascending order checked).
pub fn read_monomial(v: &Value, ctx: &str) -> Result<Monomial, FormatError> {
    let list = v.as_array().ok_or_else(|| ferr(format!("{ctx}: not a list")))?;
    let mut out = Monomial::new();
    for x in list {
        match x.as_array().map(Vec::as_slice) {
            Some([l, w]) => {
                let (Some(l), Some(w)) = (l.as_u64(), w.as_i64()) else {
                    return Err(ferr(format!("{ctx}: a pair is not [label, vertex]")));
                };
                out.push((l, w));
            }
            _ => return Err(ferr(format!("{ctx}: a pair is not [label, vertex]"))),
        }
    }
    if out.windows(2).any(|w| w[0] >= w[1]) {
        return Err(ferr(format!("{ctx}: the pairs are not ascending")));
    }
    Ok(out)
}

/// Checks that `obj` has exactly the keys `keys` (every one present, no other).
pub fn exact_keys<'a>(v: &'a Value, keys: &[&str], ctx: &str) -> Result<&'a Map<String, Value>, FormatError> {
    let obj = v.as_object().ok_or_else(|| ferr(format!("{ctx}: not an object")))?;
    for k in obj.keys() {
        if !keys.contains(&k.as_str()) {
            return Err(ferr(format!("{ctx}: unknown key {k}")));
        }
    }
    for k in keys {
        if !obj.contains_key(*k) {
            return Err(ferr(format!("{ctx}: missing key {k}")));
        }
    }
    Ok(obj)
}

fn get_str(o: &Map<String, Value>, k: &str, ctx: &str) -> Result<String, FormatError> {
    o[k].as_str()
        .map(str::to_owned)
        .ok_or_else(|| ferr(format!("{ctx}.{k}: not a string")))
}

fn get_opt_str(o: &Map<String, Value>, k: &str, ctx: &str) -> Result<Option<String>, FormatError> {
    match &o[k] {
        Value::Null => Ok(None),
        Value::String(s) => Ok(Some(s.clone())),
        _ => Err(ferr(format!("{ctx}.{k}: not a string or null"))),
    }
}

/// A key's number read as `u32`: a value outside `u32` is refused, never narrowed (`r = 2^32` was read as `r = 0`).
fn get_u32(o: &Map<String, Value>, k: &str, ctx: &str) -> Result<u32, FormatError> {
    let v = get_u64(o, k, ctx)?;
    u32::try_from(v).map_err(|_| ferr(format!("{ctx}.{k}: {v} is out of range (refused, never narrowed)")))
}

fn get_u64(o: &Map<String, Value>, k: &str, ctx: &str) -> Result<u64, FormatError> {
    o[k].as_u64().ok_or_else(|| ferr(format!("{ctx}.{k}: not a non-negative integer")))
}

fn get_i64(o: &Map<String, Value>, k: &str, ctx: &str) -> Result<i64, FormatError> {
    o[k].as_i64().ok_or_else(|| ferr(format!("{ctx}.{k}: not an integer")))
}

fn get_bool(o: &Map<String, Value>, k: &str, ctx: &str) -> Result<bool, FormatError> {
    o[k].as_bool().ok_or_else(|| ferr(format!("{ctx}.{k}: not a boolean")))
}

fn get_list<'a>(o: &'a Map<String, Value>, k: &str, ctx: &str) -> Result<&'a Vec<Value>, FormatError> {
    o[k].as_array().ok_or_else(|| ferr(format!("{ctx}.{k}: not a list")))
}

fn read_qi(v: &Value, ctx: &str) -> Result<Qi, FormatError> {
    let s = v.as_str().ok_or_else(|| ferr(format!("{ctx}: not a number string")))?;
    let q = Qi::parse(s).map_err(|e| ferr(format!("{ctx}: {e}")))?;
    if q.to_text() != s {
        return Err(ferr(format!("{ctx}: {s:?} is not in Qi::to_text form")));
    }
    Ok(q)
}

fn read_powers(v: &Value, ctx: &str) -> Result<BTreeMap<String, u32>, FormatError> {
    let o = v.as_object().ok_or_else(|| ferr(format!("{ctx}: not an object")))?;
    let mut out = BTreeMap::new();
    for (k, x) in o {
        let p = x
            .as_u64()
            .filter(|p| *p > 0 && *p <= u64::from(u32::MAX))
            .ok_or_else(|| ferr(format!("{ctx}.{k}: not a positive power")))?;
        out.insert(k.clone(), p as u32);
    }
    Ok(out)
}

fn powers_json(m: &BTreeMap<String, u32>) -> Value {
    Value::Object(m.iter().map(|(k, p)| (k.clone(), json!(p))).collect())
}

fn read_orders(v: &Value, ctx: &str) -> Result<BTreeMap<String, i64>, FormatError> {
    let o = v.as_object().ok_or_else(|| ferr(format!("{ctx}: not an object")))?;
    o.iter()
        .map(|(k, x)| {
            x.as_i64()
                .filter(|p| *p != 0)
                .map(|p| (k.clone(), p))
                .ok_or_else(|| ferr(format!("{ctx}.{k}: not a non-zero integer")))
        })
        .collect()
}

fn orders_json(m: &BTreeMap<String, i64>) -> Value {
    Value::Object(m.iter().filter(|(_, p)| **p != 0).map(|(k, p)| (k.clone(), json!(p))).collect())
}

/// A label of a factor: open `(leg, slot)` or summed `n`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum LabelRef {
    /// Slot `slot` (0-based) of class leg `leg` (1-based).
    Open {
        /// Class leg, 1-based.
        leg: u32,
        /// Slot of its particle entry, 0-based.
        slot: u32,
    },
    /// A summed label (n >= 1).
    Sum(u32),
}

impl LabelRef {
    /// The JSON form.
    pub fn to_json(self) -> Value {
        match self {
            LabelRef::Open { leg, slot } => json!({"leg": leg, "slot": slot}),
            LabelRef::Sum(n) => json!({"sum": n}),
        }
    }

    /// Reads the JSON form.
    pub fn read(v: &Value, ctx: &str) -> Result<Self, FormatError> {
        let o = v.as_object().ok_or_else(|| ferr(format!("{ctx}: not an object")))?;
        if o.contains_key("sum") {
            let o = exact_keys(v, &["sum"], ctx)?;
            let n = get_u64(o, "sum", ctx)?;
            if n == 0 || n > u64::from(u32::MAX) {
                return Err(ferr(format!("{ctx}.sum: out of range")));
            }
            return Ok(LabelRef::Sum(n as u32));
        }
        let o = exact_keys(v, &["leg", "slot"], ctx)?;
        let leg = get_u64(o, "leg", ctx)?;
        let slot = get_u64(o, "slot", ctx)?;
        if leg == 0 || leg > u64::from(u32::MAX) || slot > u64::from(u32::MAX) {
            return Err(ferr(format!("{ctx}: leg or slot out of range")));
        }
        Ok(LabelRef::Open {
            leg: leg as u32,
            slot: slot as u32,
        })
    }

    /// The print form `o(leg,slot)` / `s(n)`.
    pub fn text(self) -> String {
        match self {
            LabelRef::Open { leg, slot } => format!("o({leg},{slot})"),
            LabelRef::Sum(n) => format!("s({n})"),
        }
    }
}

/// A slot of a class leg.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SlotInfo {
    /// The declared space.
    pub space: String,
    /// The group whose `spaces` names it.
    pub group: Option<String>,
    /// Its label in that group (`A`, `F`, `Fbar`).
    pub rep: Option<String>,
}

impl SlotInfo {
    /// The JSON form.
    pub fn to_json(&self) -> Value {
        json!({"space": self.space, "group": self.group, "rep": self.rep})
    }

    /// Reads the JSON form.
    pub fn read(v: &Value, ctx: &str) -> Result<Self, FormatError> {
        let o = exact_keys(v, &["space", "group", "rep"], ctx)?;
        Ok(Self {
            space: get_str(o, "space", ctx)?,
            group: get_opt_str(o, "group", ctx)?,
            rep: get_opt_str(o, "rep", ctx)?,
        })
    }
}

/// The graph's join of a class leg (in `networks.jsonl`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GraphJoin {
    /// DOT edge id of the external edge.
    pub edge: i64,
    /// The edge's particle.
    pub edge_particle: String,
    /// DOT vertex id it ends on.
    pub vertex: i64,
    /// Its leg position in that vertex's rule.
    pub vertex_slot: u32,
}

/// The engine record's join of a class leg (in the class record header).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RecordJoin {
    /// Record `legs[].edge`.
    pub edge: i64,
    /// Record `legs[].momentum`.
    pub momentum: i64,
    /// Record `legs[].hedge`.
    pub hedge: i64,
}

/// A class leg.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClassLeg {
    /// Class position, 1-based.
    pub leg: u32,
    /// The particle (all legs incoming).
    pub particle: String,
    /// `incoming` / `outgoing`.
    pub state: String,
    /// The DOT's `external.index`.
    pub external_index: u32,
    /// The slots of its particle entry.
    pub slots: Vec<SlotInfo>,
    /// The graph's join (networks.jsonl only).
    pub graph: Option<GraphJoin>,
    /// The record's join (class record only).
    pub record: Option<RecordJoin>,
}

impl ClassLeg {
    /// The JSON form (the join fields present iff set).
    pub fn to_json(&self) -> Value {
        let mut o = json!({
            "leg": self.leg, "particle": self.particle, "state": self.state,
            "external_index": self.external_index,
            "slots": self.slots.iter().map(SlotInfo::to_json).collect::<Vec<_>>(),
        });
        let m = o.as_object_mut().expect("object");
        if let Some(g) = &self.graph {
            m.insert("edge".into(), json!(g.edge));
            m.insert("edge_particle".into(), json!(g.edge_particle));
            m.insert("vertex".into(), json!(g.vertex));
            m.insert("vertex_slot".into(), json!(g.vertex_slot));
        }
        if let Some(r) = &self.record {
            m.insert("edge".into(), json!(r.edge));
            m.insert("momentum".into(), json!(r.momentum));
            m.insert("hedge".into(), json!(r.hedge));
        }
        o
    }

    /// Reads a class leg; `join`: `""` none, `"graph"`, `"record"`.
    pub fn read(v: &Value, join: &str, ctx: &str) -> Result<Self, FormatError> {
        let mut keys = vec!["leg", "particle", "state", "external_index", "slots"];
        match join {
            "graph" => keys.extend(["edge", "edge_particle", "vertex", "vertex_slot"]),
            "record" => keys.extend(["edge", "momentum", "hedge"]),
            _ => {}
        }
        let o = exact_keys(v, &keys, ctx)?;
        let state = get_str(o, "state", ctx)?;
        if state != "incoming" && state != "outgoing" {
            return Err(ferr(format!("{ctx}.state: {state:?}")));
        }
        let leg = get_u64(o, "leg", ctx)?;
        if leg == 0 {
            return Err(ferr(format!("{ctx}.leg: 0")));
        }
        let slots = get_list(o, "slots", ctx)?
            .iter()
            .enumerate()
            .map(|(k, s)| SlotInfo::read(s, &format!("{ctx}.slots[{k}]")))
            .collect::<Result<_, _>>()?;
        Ok(Self {
            leg: leg as u32,
            particle: get_str(o, "particle", ctx)?,
            state,
            external_index: get_u64(o, "external_index", ctx)? as u32,
            slots,
            graph: if join == "graph" {
                Some(GraphJoin {
                    edge: get_i64(o, "edge", ctx)?,
                    edge_particle: get_str(o, "edge_particle", ctx)?,
                    vertex: get_i64(o, "vertex", ctx)?,
                    vertex_slot: get_u64(o, "vertex_slot", ctx)? as u32,
                })
            } else {
                None
            },
            record: if join == "record" {
                Some(RecordJoin {
                    edge: get_i64(o, "edge", ctx)?,
                    momentum: get_i64(o, "momentum", ctx)?,
                    hedge: get_i64(o, "hedge", ctx)?,
                })
            } else {
                None
            },
        })
    }
}

/// One occurrence of a decoration.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Occurrence {
    /// DOT vertex id.
    pub vertex: i64,
    /// The rule.
    pub rule: String,
    /// The chosen row (0-based).
    pub row: usize,
    /// Its label (`None` for a rule of rank 1).
    pub label: Option<u64>,
}

impl Occurrence {
    fn to_json(&self) -> Value {
        json!({"vertex": self.vertex, "rule": self.rule, "row": self.row, "label": self.label})
    }

    fn read(v: &Value, ctx: &str) -> Result<Self, FormatError> {
        let o = exact_keys(v, &["vertex", "rule", "row", "label"], ctx)?;
        Ok(Self {
            vertex: get_i64(o, "vertex", ctx)?,
            rule: get_str(o, "rule", ctx)?,
            row: get_u64(o, "row", ctx)? as usize,
            label: match &o["label"] {
                Value::Null => None,
                x => Some(x.as_u64().ok_or_else(|| ferr(format!("{ctx}.label: not an id or null")))?),
            },
        })
    }
}

/// A factor of a canonical network term.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NetFactor {
    /// A declared tensor name, or `delta`.
    pub head: String,
    /// The space of a `delta` (its first argument's).
    pub space: Option<String>,
    /// The arguments.
    pub args: Vec<LabelRef>,
}

/// A term of a canonical network.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NetTerm {
    /// Its number.
    pub coef: Qi,
    /// Its parameter monomial.
    pub params: BTreeMap<String, u32>,
    /// The number of its dimension factor.
    pub dims_number: u64,
    /// The symbols of its dimension factor.
    pub dims_symbols: BTreeMap<String, u32>,
    /// Its factors.
    pub factors: Vec<NetFactor>,
    /// Its tensor content.
    pub content: BTreeMap<String, u32>,
}

/// The `network` of a `networks.jsonl` line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NetworkJson {
    /// No canonical term.
    pub zero: bool,
    /// `CanonicalNetwork::sha256`.
    pub sha256: String,
    /// `CanonicalNetwork::to_bytes` as text.
    pub canonical: String,
    /// The terms.
    pub terms: Vec<NetTerm>,
}

impl NetworkJson {
    fn to_json(&self) -> Value {
        json!({
            "zero": self.zero, "sha256": self.sha256, "canonical": self.canonical,
            "terms": self.terms.iter().map(|t| json!({
                "coef": t.coef.to_text(),
                "params": powers_json(&t.params),
                "dims": {"number": t.dims_number, "symbols": powers_json(&t.dims_symbols)},
                "factors": t.factors.iter().map(|f| {
                    let mut o = json!({"head": f.head, "args": f.args.iter().map(|a| a.to_json()).collect::<Vec<_>>()});
                    if let Some(s) = &f.space { o["space"] = json!(s); }
                    o
                }).collect::<Vec<_>>(),
                "content": powers_json(&t.content),
            })).collect::<Vec<_>>(),
        })
    }

    fn read(v: &Value, ctx: &str) -> Result<Self, FormatError> {
        let o = exact_keys(v, &["zero", "sha256", "canonical", "terms"], ctx)?;
        let mut terms = Vec::new();
        for (k, t) in get_list(o, "terms", ctx)?.iter().enumerate() {
            let c = format!("{ctx}.terms[{k}]");
            let to = exact_keys(t, &["coef", "params", "dims", "factors", "content"], &c)?;
            let d = exact_keys(&to["dims"], &["number", "symbols"], &format!("{c}.dims"))?;
            let mut factors = Vec::new();
            for (n, f) in get_list(to, "factors", &c)?.iter().enumerate() {
                let fc = format!("{c}.factors[{n}]");
                let is_delta = f.get("head").and_then(Value::as_str) == Some("delta");
                let keys: &[&str] = if is_delta {
                    &["head", "space", "args"]
                } else {
                    &["head", "args"]
                };
                let fo = exact_keys(f, keys, &fc)?;
                factors.push(NetFactor {
                    head: get_str(fo, "head", &fc)?,
                    space: if is_delta { Some(get_str(fo, "space", &fc)?) } else { None },
                    args: get_list(fo, "args", &fc)?
                        .iter()
                        .enumerate()
                        .map(|(a, x)| LabelRef::read(x, &format!("{fc}.args[{a}]")))
                        .collect::<Result<_, _>>()?,
                });
            }
            terms.push(NetTerm {
                coef: read_qi(&to["coef"], &format!("{c}.coef"))?,
                params: read_powers(&to["params"], &format!("{c}.params"))?,
                dims_number: get_u64(d, "number", &c)?,
                dims_symbols: read_powers(&d["symbols"], &format!("{c}.dims.symbols"))?,
                factors,
                content: read_powers(&to["content"], &format!("{c}.content"))?,
            });
        }
        let net = Self {
            zero: get_bool(o, "zero", ctx)?,
            sha256: get_str(o, "sha256", ctx)?,
            canonical: get_str(o, "canonical", ctx)?,
            terms,
        };
        if net.zero != net.terms.is_empty() {
            return Err(ferr(format!("{ctx}.zero: disagrees with the terms")));
        }
        Ok(net)
    }
}

/// A coupling-order vector split by kind.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct Multidegree {
    /// Kind `coupling`.
    pub physical: BTreeMap<String, i64>,
    /// Every other kind.
    pub bookkeeping: BTreeMap<String, i64>,
}

/// A `networks.jsonl` line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NetworksLine {
    /// Class name.
    pub class: String,
    /// Graph id.
    pub graph: String,
    /// Loop count.
    pub loops: u32,
    /// DOT `model_fingerprint` (FeynKit's `Model::fingerprint()`).
    pub model_fingerprint: String,
    /// sha256 of the model file's bytes.
    pub model_file_sha256: String,
    /// `index_model::fingerprint`.
    pub index_model_sha256: String,
    /// The decoration.
    pub labels: Monomial,
    /// Every vertex with its rule and chosen row.
    pub occurrences: Vec<Occurrence>,
    /// The class legs with the graph's join.
    pub legs: Vec<ClassLeg>,
    /// The multidegree.
    pub multidegree: Multidegree,
    /// The canonical network.
    pub network: NetworkJson,
}

impl NetworksLine {
    /// The JSON line.
    pub fn to_json(&self) -> Value {
        json!({
            "schema": NETWORKS_SCHEMA, "class": self.class, "graph": self.graph, "loops": self.loops,
            "model_fingerprint": self.model_fingerprint, "model_file_sha256": self.model_file_sha256,
            "index_model_sha256": self.index_model_sha256,
            "labels": monomial_json(&self.labels),
            "occurrences": self.occurrences.iter().map(Occurrence::to_json).collect::<Vec<_>>(),
            "legs": self.legs.iter().map(ClassLeg::to_json).collect::<Vec<_>>(),
            "multidegree": {"physical": orders_json(&self.multidegree.physical),
                            "bookkeeping": orders_json(&self.multidegree.bookkeeping)},
            "network": self.network.to_json(),
        })
    }

    /// Reads a line (strict).
    pub fn read(v: &Value) -> Result<Self, FormatError> {
        let ctx = "networks.jsonl";
        let o = exact_keys(
            v,
            &[
                "schema", "class", "graph", "loops", "model_fingerprint", "model_file_sha256", "index_model_sha256", "labels",
                "occurrences", "legs", "multidegree", "network",
            ],
            ctx,
        )?;
        if o["schema"] != NETWORKS_SCHEMA {
            return Err(ferr(format!("{ctx}.schema: {}", o["schema"])));
        }
        let md = exact_keys(&o["multidegree"], &["physical", "bookkeeping"], "multidegree")?;
        Ok(Self {
            class: get_str(o, "class", ctx)?,
            graph: get_str(o, "graph", ctx)?,
            loops: get_u32(o, "loops", ctx)?,
            model_fingerprint: get_str(o, "model_fingerprint", ctx)?,
            model_file_sha256: get_str(o, "model_file_sha256", ctx)?,
            index_model_sha256: get_str(o, "index_model_sha256", ctx)?,
            labels: read_monomial(&o["labels"], "labels")?,
            occurrences: get_list(o, "occurrences", ctx)?
                .iter()
                .enumerate()
                .map(|(k, x)| Occurrence::read(x, &format!("occurrences[{k}]")))
                .collect::<Result<_, _>>()?,
            legs: get_list(o, "legs", ctx)?
                .iter()
                .enumerate()
                .map(|(k, x)| ClassLeg::read(x, "graph", &format!("legs[{k}]")))
                .collect::<Result<_, _>>()?,
            multidegree: Multidegree {
                physical: read_orders(&md["physical"], "multidegree.physical")?,
                bookkeeping: read_orders(&md["bookkeeping"], "multidegree.bookkeeping")?,
            },
            network: NetworkJson::read(&o["network"], "network")?,
        })
    }
}

/// One coordinate.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Coordinate {
    /// The basis element.
    pub j: usize,
    /// Unbound dimension symbols -> power.
    pub dimension_factor: BTreeMap<String, u32>,
    /// The canonical text of the flavour factor (a model with a flavour group; `None`: the key is absent).
    pub flavour: Option<String>,
    /// The value.
    pub value: Qi,
}

impl Coordinate {
    /// The JSON form.
    pub fn to_json(&self) -> Value {
        with_flavour(
            json!({"j": self.j, "dimension_factor": powers_json(&self.dimension_factor), "value": self.value.to_text()}),
            &self.flavour,
        )
    }

    /// Reads the JSON form under the loaded model's form.
    pub fn read(v: &Value, ctx: &str, form: ValueForm<'_>) -> Result<Self, FormatError> {
        let (o, flavour) = value_keys(v, &["j", "dimension_factor", "value"], ctx, form)?;
        Ok(Self {
            j: get_u64(o, "j", ctx)? as usize,
            dimension_factor: read_powers(&o["dimension_factor"], &format!("{ctx}.dimension_factor"))?,
            flavour,
            value: read_qi(&o["value"], &format!("{ctx}.value"))?,
        })
    }
}

/// The residual statement of a coordinates line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Residual {
    /// Always true in a written line.
    pub zero: bool,
    /// Components of the open labels.
    pub components: u64,
    /// Components x primes x embeddings.
    pub evaluations: u64,
}

/// A `coordinates.jsonl` line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CoordinatesLine {
    /// Class name.
    pub class: String,
    /// Graph id.
    pub graph: String,
    /// The decoration.
    pub labels: Monomial,
    /// The network's sha256.
    pub network_sha256: String,
    /// `index_model::fingerprint`.
    pub index_model_sha256: String,
    /// The concrete model of the values.
    pub concrete_model: String,
    /// The class basis id.
    pub basis_id: String,
    /// The class basis sha256.
    pub basis_sha256: String,
    /// Every coordinate.
    pub coordinates: Vec<Coordinate>,
    /// Every coordinate zero (computed).
    pub zero: bool,
    /// The residual statement.
    pub residual: Residual,
    /// The primes used (the last the confirming one).
    pub primes: Vec<u64>,
    /// The format version, decided by the loaded model ([`FormatVersion`]).
    pub version: FormatVersion,
}

impl CoordinatesLine {
    /// The JSON line.
    pub fn to_json(&self) -> Value {
        let schema = self.version.schema(COORDINATES_SCHEMA, COORDINATES_SCHEMA_FLAVOUR);
        json!({
            "schema": schema, "class": self.class, "graph": self.graph,
            "labels": monomial_json(&self.labels), "network_sha256": self.network_sha256,
            "index_model_sha256": self.index_model_sha256, "concrete_model": self.concrete_model,
            "basis_id": self.basis_id, "basis_sha256": self.basis_sha256,
            "coordinates": self.coordinates.iter().map(Coordinate::to_json).collect::<Vec<_>>(),
            "zero": self.zero,
            "residual": {"zero": self.residual.zero, "components": self.residual.components,
                         "evaluations": self.residual.evaluations},
            "primes": self.primes,
        })
    }

    /// Reads a line (strict; a residual not zero is refused) under the LOADED MODEL's form: its schema and every
    /// value's `flavour` key as the model demands; a key `(j, dimension_factor, flavour)` repeated is refused
    /// (`duplicate_key`).
    pub fn read(v: &Value, form: ValueForm<'_>) -> Result<Self, FormatError> {
        let ctx = "coordinates.jsonl";
        let o = exact_keys(
            v,
            &[
                "schema", "class", "graph", "labels", "network_sha256", "index_model_sha256", "concrete_model",
                "basis_id", "basis_sha256", "coordinates", "zero", "residual", "primes",
            ],
            ctx,
        )?;
        let version = check_schema(&o["schema"], form, COORDINATES_SCHEMA, COORDINATES_SCHEMA_FLAVOUR, ctx)?;
        let r = exact_keys(&o["residual"], &["zero", "components", "evaluations"], "residual")?;
        let line = Self {
            class: get_str(o, "class", ctx)?,
            graph: get_str(o, "graph", ctx)?,
            labels: read_monomial(&o["labels"], "labels")?,
            network_sha256: get_str(o, "network_sha256", ctx)?,
            index_model_sha256: get_str(o, "index_model_sha256", ctx)?,
            concrete_model: get_str(o, "concrete_model", ctx)?,
            basis_id: get_str(o, "basis_id", ctx)?,
            basis_sha256: get_str(o, "basis_sha256", ctx)?,
            coordinates: get_list(o, "coordinates", ctx)?
                .iter()
                .enumerate()
                .map(|(k, x)| Coordinate::read(x, &format!("coordinates[{k}]"), form))
                .collect::<Result<_, _>>()?,
            zero: get_bool(o, "zero", ctx)?,
            residual: Residual {
                zero: get_bool(r, "zero", "residual")?,
                components: get_u64(r, "components", "residual")?,
                evaluations: get_u64(r, "evaluations", "residual")?,
            },
            primes: get_list(o, "primes", ctx)?
                .iter()
                .map(|p| p.as_u64().ok_or_else(|| ferr("primes: not an integer")))
                .collect::<Result<_, _>>()?,
            version,
        };
        if !line.residual.zero {
            return Err(ferr("residual: not zero"));
        }
        no_duplicates(
            line.coordinates.iter().map(|c| InvariantKey { j: c.j, dimension_factor: c.dimension_factor.clone(), flavour: c.flavour.clone() }),
            &format!("{ctx} graph {} {:?}", line.graph, line.labels),
        )?;
        if line.zero != line.coordinates.iter().all(|c| c.value.is_zero()) {
            return Err(ferr("zero: disagrees with the coordinates"));
        }
        Ok(line)
    }
}

/// A factor of a basis element (port heads).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct BasisFactor {
    /// `T`, `delta` or `epsf`.
    pub head: String,
    /// The group.
    pub group: String,
    /// The arguments.
    pub args: Vec<LabelRef>,
}

/// A term of a basis element.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BasisTerm {
    /// Its number.
    pub coef: Qi,
    /// Its factors.
    pub factors: Vec<BasisFactor>,
}

/// An element `B_j` of a class basis.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BasisElement {
    /// Its index.
    pub j: usize,
    /// Its name.
    pub name: String,
    /// Index into each group's chosen elements.
    pub per_group: Vec<usize>,
    /// The expression in the port's heads.
    pub expression: Vec<BasisTerm>,
    /// `<B_j*, B_j>`.
    pub normalisation: Qi,
}

/// The text print of a basis expression.
pub fn expression_text(e: &[BasisTerm]) -> String {
    if e.is_empty() {
        return "0".into();
    }
    let mut out = String::new();
    for (k, t) in e.iter().enumerate() {
        if k > 0 {
            out.push_str(" + ");
        }
        out.push_str(&t.coef.to_text());
        for f in &t.factors {
            out.push('*');
            out.push_str(&format!(
                "{}[{}]({})",
                f.head,
                f.group,
                f.args.iter().map(|a| a.text()).collect::<Vec<_>>().join(",")
            ));
        }
    }
    out
}

/// One group's part of a class basis.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BasisGroup {
    /// Group name.
    pub group: String,
    /// `SU`.
    pub kind: String,
    /// `n` of SU(n).
    pub n: u32,
    /// The class's open slots of this group: (leg, slot, rep).
    pub slots: Vec<(u32, u32, String)>,
    /// Size of the spanning set.
    pub spanning: usize,
    /// Indices of the maximal independent subset.
    pub chosen: Vec<usize>,
    /// Its size.
    pub rank: usize,
    /// The null-space dimension.
    pub null_space_dimension: usize,
    /// The character count.
    pub invariant_count: usize,
}

/// A class basis.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Basis {
    /// `<class>/<16 hex>`.
    pub id: String,
    /// sha256 of the canonical JSON bytes of `{elements, gram, groups}`.
    pub sha256: String,
    /// Per group.
    pub groups: Vec<BasisGroup>,
    /// The product basis.
    pub elements: Vec<BasisElement>,
    /// `gram[j][k] = <B_j*, B_k>`.
    pub gram: Vec<Vec<Qi>>,
}

impl Basis {
    fn groups_json(&self) -> Value {
        json!(self.groups.iter().map(|g| json!({
            "group": g.group, "kind": g.kind, "n": g.n,
            "slots": g.slots.iter().map(|(l, s, r)| json!({"leg": l, "slot": s, "rep": r})).collect::<Vec<_>>(),
            "spanning": g.spanning, "chosen": g.chosen, "rank": g.rank,
            "null_space_dimension": g.null_space_dimension, "invariant_count": g.invariant_count,
        })).collect::<Vec<_>>())
    }

    fn elements_json(&self) -> Value {
        json!(self.elements.iter().map(|e| json!({
            "j": e.j, "name": e.name, "per_group": e.per_group,
            "expression": e.expression.iter().map(|t| json!({
                "coef": t.coef.to_text(),
                "factors": t.factors.iter().map(|f| json!({
                    "head": f.head, "group": f.group,
                    "args": f.args.iter().map(|a| a.to_json()).collect::<Vec<_>>(),
                })).collect::<Vec<_>>(),
            })).collect::<Vec<_>>(),
            "text": expression_text(&e.expression),
            "normalisation": e.normalisation.to_text(),
        })).collect::<Vec<_>>())
    }

    fn gram_json(&self) -> Value {
        json!(self.gram.iter().map(|r| r.iter().map(Qi::to_text).collect::<Vec<_>>()).collect::<Vec<_>>())
    }

    /// The products of the groups' counts: `(rank, null_space_dimension, invariant_count)`.
    pub fn completeness(&self) -> (usize, usize, usize) {
        self.groups.iter().fold((1, 1, 1), |(a, b, c), g| {
            (a * g.rank, b * g.null_space_dimension, c * g.invariant_count)
        })
    }

    /// The sha256 of the canonical JSON bytes of `{elements, gram, groups}`.
    pub fn content_sha256(&self) -> String {
        use sha2::{Digest, Sha256};
        let v = json!({"elements": self.elements_json(), "gram": self.gram_json(), "groups": self.groups_json()});
        Sha256::digest(canonical_json_bytes(&v))
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect()
    }

    /// Sets `sha256` and `id` from the content.
    pub fn seal(&mut self, class: &str) {
        self.sha256 = self.content_sha256();
        self.id = format!("{class}/{}", &self.sha256[..16]);
    }

    /// The JSON form.
    pub fn to_json(&self) -> Value {
        let (rank, nullity, count) = self.completeness();
        json!({
            "id": self.id, "sha256": self.sha256, "groups": self.groups_json(),
            "elements": self.elements_json(), "gram": self.gram_json(),
            "completeness": {"rank": rank, "null_space_dimension": nullity, "invariant_count": count},
        })
    }

    /// Reads the JSON form (strict; `sha256`, `id`, `completeness` and every `text` re-derived and compared).
    pub fn read(v: &Value, class: &str) -> Result<Self, FormatError> {
        let ctx = "basis";
        let o = exact_keys(v, &["id", "sha256", "groups", "elements", "gram", "completeness"], ctx)?;
        let mut groups = Vec::new();
        for (k, g) in get_list(o, "groups", ctx)?.iter().enumerate() {
            let c = format!("basis.groups[{k}]");
            let go = exact_keys(
                g,
                &[
                    "group", "kind", "n", "slots", "spanning", "chosen", "rank", "null_space_dimension",
                    "invariant_count",
                ],
                &c,
            )?;
            let mut slots = Vec::new();
            for (n, s) in get_list(go, "slots", &c)?.iter().enumerate() {
                let sc = format!("{c}.slots[{n}]");
                let so = exact_keys(s, &["leg", "slot", "rep"], &sc)?;
                slots.push((
                    get_u64(so, "leg", &sc)? as u32,
                    get_u64(so, "slot", &sc)? as u32,
                    get_str(so, "rep", &sc)?,
                ));
            }
            groups.push(BasisGroup {
                group: get_str(go, "group", &c)?,
                kind: get_str(go, "kind", &c)?,
                n: get_u64(go, "n", &c)? as u32,
                slots,
                spanning: get_u64(go, "spanning", &c)? as usize,
                chosen: get_list(go, "chosen", &c)?
                    .iter()
                    .map(|x| x.as_u64().map(|x| x as usize).ok_or_else(|| ferr(format!("{c}.chosen"))))
                    .collect::<Result<_, _>>()?,
                rank: get_u64(go, "rank", &c)? as usize,
                null_space_dimension: get_u64(go, "null_space_dimension", &c)? as usize,
                invariant_count: get_u64(go, "invariant_count", &c)? as usize,
            });
        }
        let mut elements = Vec::new();
        for (k, e) in get_list(o, "elements", ctx)?.iter().enumerate() {
            let c = format!("basis.elements[{k}]");
            let eo = exact_keys(e, &["j", "name", "per_group", "expression", "text", "normalisation"], &c)?;
            let mut expression = Vec::new();
            for (n, t) in get_list(eo, "expression", &c)?.iter().enumerate() {
                let tc = format!("{c}.expression[{n}]");
                let to = exact_keys(t, &["coef", "factors"], &tc)?;
                let mut factors = Vec::new();
                for (m, f) in get_list(to, "factors", &tc)?.iter().enumerate() {
                    let fc = format!("{tc}.factors[{m}]");
                    let fo = exact_keys(f, &["head", "group", "args"], &fc)?;
                    let head = get_str(fo, "head", &fc)?;
                    if !["T", "delta", "epsf"].contains(&head.as_str()) {
                        return Err(ferr(format!("{fc}.head: {head:?} is not a basis head")));
                    }
                    factors.push(BasisFactor {
                        head,
                        group: get_str(fo, "group", &fc)?,
                        args: get_list(fo, "args", &fc)?
                            .iter()
                            .enumerate()
                            .map(|(a, x)| LabelRef::read(x, &format!("{fc}.args[{a}]")))
                            .collect::<Result<_, _>>()?,
                    });
                }
                expression.push(BasisTerm {
                    coef: read_qi(&to["coef"], &format!("{tc}.coef"))?,
                    factors,
                });
            }
            if get_str(eo, "text", &c)? != expression_text(&expression) {
                return Err(ferr(format!("{c}.text: not the print of the expression")));
            }
            elements.push(BasisElement {
                j: get_u64(eo, "j", &c)? as usize,
                name: get_str(eo, "name", &c)?,
                per_group: get_list(eo, "per_group", &c)?
                    .iter()
                    .map(|x| x.as_u64().map(|x| x as usize).ok_or_else(|| ferr(format!("{c}.per_group"))))
                    .collect::<Result<_, _>>()?,
                expression,
                normalisation: read_qi(&eo["normalisation"], &format!("{c}.normalisation"))?,
            });
        }
        let gram = get_list(o, "gram", ctx)?
            .iter()
            .enumerate()
            .map(|(k, r)| {
                r.as_array()
                    .ok_or_else(|| ferr(format!("basis.gram[{k}]: not a list")))?
                    .iter()
                    .enumerate()
                    .map(|(n, x)| read_qi(x, &format!("basis.gram[{k}][{n}]")))
                    .collect::<Result<Vec<_>, _>>()
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut basis = Self {
            id: get_str(o, "id", ctx)?,
            sha256: get_str(o, "sha256", ctx)?,
            groups,
            elements,
            gram,
        };
        let (id, sha) = (basis.id.clone(), basis.sha256.clone());
        basis.seal(class);
        if basis.id != id || basis.sha256 != sha {
            return Err(ferr("basis: id or sha256 not those of its content"));
        }
        if basis.to_json()["completeness"] != o["completeness"] {
            return Err(ferr("basis.completeness: not the products of the groups' counts"));
        }
        Ok(basis)
    }
}

/// A refusal recorded in `class_bases.jsonl`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClassRefusal {
    /// The refusal's name.
    pub name: String,
    /// The graph, if any.
    pub graph: Option<String>,
    /// The decoration, if any.
    pub labels: Option<Monomial>,
    /// What and where.
    pub detail: String,
}

/// The counts of a `class_bases.jsonl` line.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct ClassCounts {
    /// Graphs.
    pub graphs: u64,
    /// Decorations.
    pub decorations: u64,
    /// Decorations with every coordinate zero (`None` without values).
    pub computed_zero_decorations: Option<u64>,
    /// Graphs with every decoration's coordinates zero (`None` without values).
    pub computed_zero_graphs: Option<u64>,
}

/// A `class_bases.jsonl` line.
#[derive(Clone, Debug, PartialEq)]
pub struct ClassBasisLine {
    /// Class name.
    pub class: String,
    /// The class legs (no join).
    pub legs: Vec<ClassLeg>,
    /// FeynKit's `Model::fingerprint()` of the model (the DOTs' `model_fingerprint`).
    pub model_fingerprint: String,
    /// sha256 of the model file's bytes.
    pub model_file_sha256: String,
    /// `index_model::fingerprint`.
    pub index_model_sha256: String,
    /// The concrete model of the values, if any.
    pub concrete_model: Option<String>,
    /// `index_model.conventions`, copied.
    pub conventions: Value,
    /// The `heads` object ([`heads_json`]).
    pub heads: Value,
    /// `generated` / `refused` / `no_graphs`.
    pub status: String,
    /// The refusal of a refused class.
    pub refusal: Option<ClassRefusal>,
    /// The counts.
    pub counts: ClassCounts,
    /// The basis (`None` without values, or refused before it).
    pub basis: Option<Basis>,
    /// THE NETWORKS-ONLY MODE: the model's index block has no values (no concrete model), so `coordinates.jsonl` and
    /// the basis are not written BY DESIGN. Written as `"mode": "networks_only"` (the key [`CLASS_LINE_MODE_KEY`])
    /// with `arithmetic` and `heads.text` null; a line of a model with values has no `mode` key at all (its bytes
    /// are those of the format without the mode).
    pub networks_only: bool,
}

/// The key of the class line that names the networks-only mode (absent with values).
pub const CLASS_LINE_MODE_KEY: &str = "mode";

/// The OPTIONAL key of the class line holding the primes of each basis call (written only by `feynkit-group-graphs
/// networks --record-primes`, absent otherwise: a line without it has the bytes of the format before): `[{"call":
/// "select" | "gram <group>", "primes": [p, ...]}, ...]` in call order.
pub const CLASS_LINE_PRIMES_KEY: &str = "basis_primes";

/// The JSON of [`CLASS_LINE_PRIMES_KEY`].
pub fn basis_primes_json(primes: &[(String, Vec<u64>)]) -> Value {
    json!(primes.iter().map(|(c, p)| json!({"call": c, "primes": p})).collect::<Vec<_>>())
}

fn check_basis_primes(v: &Value) -> Result<(), FormatError> {
    let ctx = CLASS_LINE_PRIMES_KEY;
    let calls = v.as_array().ok_or_else(|| ferr(format!("{ctx}: not an array")))?;
    if calls.is_empty() {
        return Err(ferr(format!("{ctx}: an empty list")));
    }
    let is_prime = |p: u64| p >= 2 && (2..).take_while(|d: &u64| d.saturating_mul(*d) <= p).all(|d| p % d != 0);
    for (n, c) in calls.iter().enumerate() {
        let o = exact_keys(c, &["call", "primes"], &format!("{ctx}[{n}]"))?;
        if !o["call"].is_string() {
            return Err(ferr(format!("{ctx}[{n}].call: not a string")));
        }
        let ps = o["primes"].as_array().ok_or_else(|| ferr(format!("{ctx}[{n}].primes: not an array")))?;
        if ps.is_empty() || ps.iter().any(|p| !p.as_u64().is_some_and(is_prime)) {
            return Err(ferr(format!("{ctx}[{n}].primes: not a non-empty list of primes")));
        }
    }
    Ok(())
}

/// Its one value.
pub const NETWORKS_ONLY: &str = "networks_only";

/// The `arithmetic` object of `class_bases.jsonl` and the class header.
pub fn arithmetic_json() -> Value {
    json!({"text": ARITHMETIC_TEXT, "max_primes": 8})
}

impl ClassBasisLine {
    /// The JSON line. In the networks-only mode the line also has `"mode": "networks_only"`, and `arithmetic` and
    /// `heads.text` (fixed texts on groups and on the prime-field arithmetic) are null; otherwise the line is exactly
    /// what it was without the mode.
    pub fn to_json(&self) -> Value {
        let mut v = self.to_json_with_values();
        if self.networks_only {
            v[CLASS_LINE_MODE_KEY] = json!(NETWORKS_ONLY);
            v["arithmetic"] = Value::Null;
            v["heads"]["text"] = Value::Null;
        }
        v
    }

    fn to_json_with_values(&self) -> Value {
        json!({
            "schema": CLASS_BASIS_SCHEMA, "class": self.class,
            "legs": self.legs.iter().map(ClassLeg::to_json).collect::<Vec<_>>(),
            "model_fingerprint": self.model_fingerprint, "model_file_sha256": self.model_file_sha256,
            "index_model_sha256": self.index_model_sha256,
            "concrete_model": self.concrete_model, "conventions": self.conventions,
            "heads": self.heads, "arithmetic": arithmetic_json(),
            "status": self.status,
            "refusal": self.refusal.as_ref().map(|r| json!({
                "name": r.name, "graph": r.graph, "labels": r.labels.as_ref().map(monomial_json), "detail": r.detail,
            })),
            "counts": {"graphs": self.counts.graphs, "decorations": self.counts.decorations,
                       "computed_zero_decorations": self.counts.computed_zero_decorations,
                       "computed_zero_graphs": self.counts.computed_zero_graphs},
            "basis": self.basis.as_ref().map(Basis::to_json),
        })
    }

    /// Reads a line (strict).
    pub fn read(v: &Value) -> Result<Self, FormatError> {
        let ctx = "class_bases.jsonl";
        // the networks-only mode: the key `mode` with its one value, else absent
        let networks_only = match v.get(CLASS_LINE_MODE_KEY) {
            None => false,
            Some(m) if m == NETWORKS_ONLY => true,
            Some(m) => return Err(ferr(format!("{ctx}.{CLASS_LINE_MODE_KEY}: {m} (only {NETWORKS_ONLY:?})"))),
        };
        let mut keys = vec![
            "schema", "class", "legs", "model_fingerprint", "model_file_sha256", "index_model_sha256", "concrete_model",
            "conventions",
            "heads", "arithmetic", "status", "refusal", "counts", "basis",
        ];
        if networks_only {
            keys.push(CLASS_LINE_MODE_KEY);
        }
        // the primes of the basis calls (optional; the request (8))
        if let Some(p) = v.get(CLASS_LINE_PRIMES_KEY) {
            check_basis_primes(p)?;
            keys.push(CLASS_LINE_PRIMES_KEY);
        }
        let o = exact_keys(v, &keys, ctx)?;
        if o["schema"] != CLASS_BASIS_SCHEMA {
            return Err(ferr(format!("{ctx}.schema: {}", o["schema"])));
        }
        let ho = exact_keys(&o["heads"], &["text", "groups"], "heads")?;
        if networks_only {
            if !ho["text"].is_null() || !ho["groups"].is_array() || !o["arithmetic"].is_null() {
                return Err(ferr(format!("{ctx}: the networks-only mode with heads.text or arithmetic not null")));
            }
            let co = &o["counts"];
            if !o["concrete_model"].is_null()
                || !o["basis"].is_null()
                || !co["computed_zero_decorations"].is_null()
                || !co["computed_zero_graphs"].is_null()
            {
                return Err(ferr(format!(
                    "{ctx}: the networks-only mode with values (a concrete model, a basis or computed zeros): refused"
                )));
            }
        } else if ho["text"] != HEADS_TEXT || !ho["groups"].is_array() || o["arithmetic"] != arithmetic_json() {
            return Err(ferr(format!("{ctx}: heads or arithmetic not this format's")));
        }
        let class = get_str(o, "class", ctx)?;
        let status = get_str(o, "status", ctx)?;
        if !["generated", "refused", "no_graphs"].contains(&status.as_str()) {
            return Err(ferr(format!("{ctx}.status: {status:?}")));
        }
        let refusal = match &o["refusal"] {
            Value::Null => None,
            r => {
                let ro = exact_keys(r, &["name", "graph", "labels", "detail"], "refusal")?;
                Some(ClassRefusal {
                    name: get_str(ro, "name", "refusal")?,
                    graph: get_opt_str(ro, "graph", "refusal")?,
                    labels: match &ro["labels"] {
                        Value::Null => None,
                        l => Some(read_monomial(l, "refusal.labels")?),
                    },
                    detail: get_str(ro, "detail", "refusal")?,
                })
            }
        };
        if (status == "refused") != refusal.is_some() {
            return Err(ferr(format!("{ctx}: a refusal iff the status is refused")));
        }
        let co = exact_keys(
            &o["counts"],
            &["graphs", "decorations", "computed_zero_decorations", "computed_zero_graphs"],
            "counts",
        )?;
        let opt = |k: &str| -> Result<Option<u64>, FormatError> {
            match &co[k] {
                Value::Null => Ok(None),
                x => x.as_u64().map(Some).ok_or_else(|| ferr(format!("counts.{k}"))),
            }
        };
        let legs: Vec<ClassLeg> = get_list(o, "legs", ctx)?
            .iter()
            .enumerate()
            .map(|(k, x)| ClassLeg::read(x, "", &format!("legs[{k}]")))
            .collect::<Result<_, _>>()?;
        let basis = match &o["basis"] {
            Value::Null => None,
            b => Some(Basis::read(b, &class)?),
        };
        if let Some(b) = &basis {
            check_basis_slots(b, &legs)?;
        }
        let counts = ClassCounts {
            graphs: get_u64(co, "graphs", "counts")?,
            decorations: get_u64(co, "decorations", "counts")?,
            computed_zero_decorations: opt("computed_zero_decorations")?,
            computed_zero_graphs: opt("computed_zero_graphs")?,
        };
        if status == "no_graphs" && (counts.graphs, counts.decorations, basis.is_some()) != (0, 0, false) {
            return Err(ferr(format!(
                "{ctx}: the class {class} has the status no_graphs, {} graphs, {} decorations and {} basis",
                counts.graphs,
                counts.decorations,
                if basis.is_some() { "a" } else { "no" }
            )));
        }
        Ok(Self {
            legs,
            model_fingerprint: get_str(o, "model_fingerprint", ctx)?,
            model_file_sha256: get_str(o, "model_file_sha256", ctx)?,
            index_model_sha256: get_str(o, "index_model_sha256", ctx)?,
            concrete_model: get_opt_str(o, "concrete_model", ctx)?,
            conventions: o["conventions"].clone(),
            heads: o["heads"].clone(),
            status,
            refusal,
            counts,
            basis,
            class,
            networks_only,
        })
    }
}

// ------------------------------------------------------------------------------------------------ class record

/// The header of a class record.
#[derive(Clone, Debug, PartialEq)]
pub struct ClassHeader {
    /// Class name.
    pub class: String,
    /// The class order.
    pub order: u32,
    /// The class legs with the records' join.
    pub legs: Vec<ClassLeg>,
    /// FeynKit's `Model::fingerprint()` of the model.
    pub model_fingerprint: String,
    /// sha256 of the model file's bytes.
    pub model_file_sha256: String,
    /// `index_model::fingerprint`.
    pub index_model_sha256: String,
    /// The concrete model of the values.
    pub concrete_model: String,
    /// The engine's commit.
    pub engine_commit: String,
    /// The contraction tool's commit.
    pub contraction_tool_commit: String,
    /// `index_model.conventions`, copied.
    pub conventions: Value,
    /// The `heads` object.
    pub heads: Value,
    /// The external momentum the records eliminate.
    pub momentum_eliminated: Option<i64>,
    /// The dimension symbols with their bound values.
    pub dimensions: BTreeMap<String, i64>,
    /// The run's row form setting.
    pub row_form: Option<String>,
    /// The engine's per-loop ratio (`-1`, the one the weight assumes).
    pub loop_ratio: String,
    /// Where it was read: `records` or `engine_settings`.
    pub loop_ratio_from: String,
    /// The direct form's stamp, the typed stamp of a `/2` header with its three flagged-group fields
    /// ([`crate::direct_admission::DirectClassStamp`]): `None` for a record of the tagged method; `Some` is filled by
    /// READING only ([`ClassRecord::read_any`] through [`crate::direct_admission::admit_direct_class_record`]). The one
    /// writer of a `/2` class record is the class sum; [`ClassRecord::to_json`] refuses a stamped header by name.
    pub direct: Option<crate::direct_admission::DirectClassStamp>,
    /// The external space the header of a DIRECT class record states (lifted on `direct-ext4-carrier`): `None`
    /// when it states none. Filled by READING only, beside [`ClassHeader::direct`] ([`ClassRecord::read_any`]); a
    /// tagged header stating one is refused by the strict reader (an unknown key), and [`ClassRecord::to_json`]
    /// refuses a header carrying one.
    pub external_space: Option<crate::direct::ExternalSpace>,
}

impl ClassHeader {
    /// The form of the record's data: its stamp's ([`crate::direct::DataForm::of_class_stamp`]) with the external
    /// space the header states, else tagged.
    #[must_use]
    pub fn form(&self) -> crate::direct::DataForm {
        self.direct.as_ref().map_or(crate::direct::DataForm::Tagged, |stamp| {
            crate::direct::DataForm::of_class_stamp(stamp).with_space(self.external_space)
        })
    }
}

/// One summed value of a class key.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct InvariantValue {
    /// The basis element.
    pub j: usize,
    /// Unbound dimension symbols -> power.
    pub dimension_factor: BTreeMap<String, u32>,
    /// The canonical text of the flavour factor (`None`: absent, a model without a flavour group).
    pub flavour: Option<String>,
    /// `group_sum`'s canonical text.
    pub value: String,
    /// `group_sum`'s `terms`.
    pub terms: u64,
}

/// One key of a class record.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClassKey {
    /// `r`.
    pub r: u32,
    /// `k`.
    pub k: u32,
    /// Per (j, dimension factor), non-zero.
    pub by_invariant: Vec<InvariantValue>,
}

/// A key zero in the class sum.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ZeroKey {
    /// `r`.
    pub r: u32,
    /// `k`.
    pub k: u32,
    /// The basis element.
    pub j: usize,
    /// Unbound dimension symbols -> power.
    pub dimension_factor: BTreeMap<String, u32>,
    /// The canonical text of the flavour factor (`None`: absent).
    pub flavour: Option<String>,
}

/// A decoration of a graph of a class record.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DecorationRef {
    /// The monomial.
    pub labels: Monomial,
    /// Its network's sha256.
    pub network_sha256: String,
    /// Every coordinate zero.
    pub computed_zero: bool,
}

/// A graph of a class record.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClassGraph {
    /// Graph id.
    pub id: String,
    /// Loop count.
    pub loops: u32,
    /// `(-1)^(order - loops)`.
    pub weight: i64,
    /// Every decoration's coordinates zero.
    pub computed_zero: bool,
    /// The decorations.
    pub decorations: Vec<DecorationRef>,
}

/// The `c12` of a class record (changed after the freeze: `summary`, `unclean`, `cleaned`).
#[derive(Clone, Debug, PartialEq)]
pub struct C12Counts {
    /// `group_sum`'s `c12` (an object, or null).
    pub summary: Value,
    /// Graphs whose RAW record has an engine check flag raised.
    pub unclean: u64,
    /// Graphs whose RAW record was cleaned by the engine's exact reduction.
    pub cleaned: u64,
}

/// A class record `class_record.json` ([`CLASS_RECORD_SCHEMA`]).
#[derive(Clone, Debug, PartialEq)]
pub struct ClassRecord {
    /// The header.
    pub header: ClassHeader,
    /// The basis (equal to the class's `class_bases.jsonl` basis).
    pub basis: Basis,
    /// The keys.
    pub keys: Vec<ClassKey>,
    /// Keys zero in the sum.
    pub keys_zero_in_sum: Vec<ZeroKey>,
    /// The graphs.
    pub graphs: Vec<ClassGraph>,
    /// The C12 summary and counts.
    pub c12: C12Counts,
    /// The format version, decided by the loaded model ([`FormatVersion`]).
    pub version: FormatVersion,
}

fn dimension_json(m: &BTreeMap<String, u32>) -> Value {
    powers_json(m)
}

/// The keys as a class record writes them.
pub(crate) fn keys_json(keys: &[ClassKey]) -> Value {
    let value = |v: &InvariantValue| {
        let dimension_factor = dimension_json(&v.dimension_factor);
        with_flavour(json!({"j": v.j, "dimension_factor": dimension_factor, "value": v.value, "terms": v.terms}), &v.flavour)
    };
    let key = |k: &ClassKey| json!({"r": k.r, "k": k.k, "by_invariant": k.by_invariant.iter().map(value).collect::<Vec<_>>()});
    keys.iter().map(key).collect()
}

/// The keys zero in the sum as a class record writes them.
pub(crate) fn zero_keys_json(keys: &[ZeroKey]) -> Value {
    let key = |z: &ZeroKey| {
        let dimension_factor = dimension_json(&z.dimension_factor);
        with_flavour(json!({"r": z.r, "k": z.k, "j": z.j, "dimension_factor": dimension_factor}), &z.flavour)
    };
    keys.iter().map(key).collect()
}

/// Why [`ClassRecord::to_json`] writes nothing: the header carries a direct stamp (a refusal on the error path, not a
/// panic). The one writer of a `/2` class record is the class sum, `gammaloop_api::commands::contract_networks`; a
/// stamped header is filled by reading only.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[error(
    "StampedClassRecordNotWritten: class {class}: a class record with a direct stamp is written only by the \
     class sum (the /2 writer); this writer writes the tagged form (refused)"
)]
pub struct StampedClassRecordNotWritten {
    /// The class of the refused record.
    pub class: String,
}

impl ClassRecord {
    /// The JSON document of a TAGGED class record ([`CLASS_RECORD_SCHEMA`]).
    ///
    /// # Errors
    ///
    /// [`StampedClassRecordNotWritten`] when the header carries a direct stamp or an external space (which travels
    /// only with a stamp).
    pub fn to_json(&self) -> Result<Value, StampedClassRecordNotWritten> {
        if self.header.direct.is_some() || self.header.external_space.is_some() {
            return Err(StampedClassRecordNotWritten { class: self.header.class.clone() });
        }
        Ok(self.to_json_tagged())
    }

    fn to_json_tagged(&self) -> Value {
        let h = &self.header;
        let schema = self.version.schema(CLASS_RECORD_SCHEMA, CLASS_RECORD_SCHEMA_FLAVOUR);
        json!({
            "schema": schema,
            "header": {
                "class": h.class, "order": h.order,
                "legs": h.legs.iter().map(ClassLeg::to_json).collect::<Vec<_>>(),
                "formulation": "multiplet", "emission_mode": "ordered_assignments",
                "key_form": KEY_FORM, "value_form": VALUE_FORM,
                "model_fingerprint": h.model_fingerprint, "model_file_sha256": h.model_file_sha256,
                "index_model_sha256": h.index_model_sha256,
                "concrete_model": h.concrete_model, "engine_commit": h.engine_commit,
                "contraction_tool_commit": h.contraction_tool_commit,
                "conventions": h.conventions, "heads": h.heads, "arithmetic": arithmetic_json(),
                "momentum_eliminated": h.momentum_eliminated,
                "dimensions": Value::Object(h.dimensions.iter().map(|(k, v)| (k.clone(), json!(v))).collect()),
                "row_form": h.row_form,
                "loop_ratio": h.loop_ratio, "loop_ratio_from": h.loop_ratio_from,
            },
            "basis": self.basis.to_json(),
            "keys": keys_json(&self.keys),
            "keys_zero_in_sum": zero_keys_json(&self.keys_zero_in_sum),
            "graphs": self.graphs.iter().map(|g| json!({
                "id": g.id, "loops": g.loops, "weight": g.weight, "computed_zero": g.computed_zero,
                "decorations": g.decorations.iter().map(|d| json!({
                    "labels": monomial_json(&d.labels), "network_sha256": d.network_sha256,
                    "computed_zero": d.computed_zero,
                })).collect::<Vec<_>>(),
            })).collect::<Vec<_>>(),
            "c12": {"summary": self.c12.summary, "unclean": self.c12.unclean, "cleaned": self.c12.cleaned},
            "refusals": [],
        })
    }

    /// Reads a class record of the TAGGED form (strict: every object's keys exact, the fixed fields checked, the basis
    /// re-sealed, the weights `(-1)^(order - loops)`, `refusals` empty) under the LOADED MODEL's form `form` (its
    /// schema by [`admit_schema`]; every value's and every zero key's `flavour` as the model demands; a key `(r, k)`, a
    /// value key and a zero key repeated are refused, `duplicate_key`). A record of the direct form is refused by name
    /// (`DirectClassRecord`): it is read only by [`ClassRecord::read_any`].
    pub fn read(v: &Value, form: ValueForm<'_>) -> Result<Self, FormatError> {
        if v["header"]["value_form"] == crate::direct::DIRECT_KEY_FORM {
            return Err(ferr(format!(
                "DirectClassRecord: class_record.header.value_form {} is the direct form; this reader reads the tagged form only (refused; ClassRecord::read_any reads both)",
                crate::direct::DIRECT_KEY_FORM
            )));
        }
        if let ValueForm::Plain = form {
            // direct-run's position of the schema rule (before the strict reader's key checks): the refusal order
            // of the plain form unchanged; read_tagged applies the same rule again, to the same verdict
            let stamped = crate::direct_admission::class_header_stamped(&v["header"]);
            admit_schema("class record", &v["schema"], stamped, form, CLASS_RECORD_SCHEMA, CLASS_RECORD_SCHEMA_V2)?;
        }
        Self::read_tagged(v, form)
    }

    /// Reads a class record of either form: the tagged form exactly as [`ClassRecord::read`]; the direct form (the
    /// one written form) through THE admission ([`crate::direct_admission::admit_direct_class_record`]: the header's
    /// stamp, its three flagged-group fields, every key and zero entry), then the same strict reader on the document
    /// without its six direct header keys and its `external_space` (read into [`ClassHeader::external_space`]), then
    /// the key window ([`crate::direct::admit_key`] with the class's order: `PoleOutsideWindow`, a condition of this
    /// reader only). A sum over one chunk is refused first, by name ([`partial_class_record`],
    /// `PartialClassRecord`), the direct form recognised by the one predicate [`is_direct_class_record`].
    ///
    /// # Errors
    ///
    /// `PartialClassRecord`; the admission's refusals by name (the schema rule among them:
    /// `SchemaV2WithoutDirectStamp`, `DirectStampInSchemaV1`); the strict reader's; the key window's. Under
    /// [`ValueForm::Flavoured`]: a record without the stamp is the N_g tagged form, read by [`ClassRecord::read`]; a
    /// stamped one is read by the same admission and the same strict reader in the LOADED MODEL's form: its tagged
    /// schema is the flavour `/2`, every value and zero key carries its `flavour` (one without it refused
    /// `flavour_schema`).
    pub fn read_any(v: &Value, form: ValueForm<'_>) -> Result<Self, FormatError> {
        if let Some(refusal) = partial_class_record(v) {
            return Err(ferr(refusal));
        }
        if let ValueForm::Flavoured(_) = form {
            // The stamp (not the schema: `/2` is also the flavour schema) decides the direct form
            if !(crate::direct_admission::class_header_stamped(&v["header"])
                || v["header"]["value_form"] == crate::direct::DIRECT_KEY_FORM)
            {
                return Self::read(v, form);
            }
        } else if !is_direct_class_record(v) {
            return Self::read(v, form);
        }
        let stamp = crate::direct_admission::admit_direct_class_record(v, form).map_err(ferr)?;
        Self::read_admitted_direct(v, stamp, form)
    }

    /// Reads a direct class sum over ONE chunk (`gammaloop-contract-networks class-sum --chunk`, the constant
    /// [`PARTIAL_CONSTANT`]), `join` the join ([`crate::direct_admission::join_direct_stamps`]) of the admitted stamps
    /// of the chunk's contracted lines: THE admission of the `/2` class document in its chunk mode
    /// ([`crate::direct_admission::admit_direct_class_document`] with
    /// [`crate::direct_admission::ClassDocumentMode::ChunkSum`], the seam the end gate calls), then the strict reader
    /// and the key window of [`ClassRecord::read_any`] (one private helper for both). The record's stamp is the join's
    /// class stamp (its certificate the keys' one); the document's `partial` is checked by the admission. A final
    /// reader never takes a chunk sum ([`ClassRecord::read_any`] refuses it, `PartialClassRecord`): this one is the
    /// multiplet runner's, for the unit's checks of its own chunk.
    ///
    /// # Errors
    ///
    /// The admission's refusals by name (`NotADirectClassDocument`, `SchemaV2WithoutDirectStamp`,
    /// `DirectStampInSchemaV1`; `ClassStampMismatch` for a constant other than `partial`; the join's and the keys'
    /// names); a join whose labels name no class stamp (`UnknownDirectOption`, `UnknownCertificate`,
    /// `InconsistentFlaggedGroups`); the strict reader's; the key window's. `form`: the LOADED MODEL's value form, as
    /// [`ClassRecord::read_any`] takes it.
    pub fn read_chunk_sum(
        v: &Value,
        join: &crate::direct_admission::DirectStamp,
        form: ValueForm<'_>,
    ) -> Result<Self, FormatError> {
        use crate::direct_admission::{ClassDocumentMode, DirectCertificate, DirectClassStamp, DirectOptionLabel};
        crate::direct_admission::admit_direct_class_document(v, ClassDocumentMode::ChunkSum, join, form).map_err(ferr)?;
        let at = format!("class {}: the members' join", v["header"]["class"]);
        let stamp = DirectClassStamp {
            option: DirectOptionLabel::from_label(&join.option)
                .ok_or_else(|| ferr(format!("UnknownDirectOption: {at} has direct_option {}", join.option)))?,
            constant: DirectCertificate::from_label(&join.constant)
                .ok_or_else(|| ferr(format!("UnknownCertificate: {at} has the certificate {}", join.constant)))?,
            flagged: crate::direct_admission::FlaggedGroups::from_label(&join.flagged).ok_or_else(|| {
                ferr(format!("InconsistentFlaggedGroups: {at} has constant_flagged_groups {}", join.flagged))
            })?,
            elements_clean: join.elements_clean,
            retained: join.retained.clone(),
            erased: join.erased.clone(),
        };
        Self::read_admitted_direct(v, stamp, form)
    }

    /// The strict reader of an ADMITTED direct class document (shared by [`ClassRecord::read_any`] and
    /// [`ClassRecord::read_chunk_sum`]): the document without its six direct header keys and its `external_space`
    /// (read into [`ClassHeader::external_space`], `UnknownExternalSpace` refused) through the strict tagged reader,
    /// then the key window ([`crate::direct::admit_key`] under `stamp`'s form and the class's order:
    /// `PoleOutsideWindow`); the record carries `stamp`. `form`: the LOADED MODEL's value form (the tagged schema and
    /// every value's `flavour`).
    fn read_admitted_direct(
        v: &Value,
        stamp: crate::direct_admission::DirectClassStamp,
        form: ValueForm<'_>,
    ) -> Result<Self, FormatError> {
        let hc = "class_record.header";
        let mut tagged = v.clone();
        let ho = tagged["header"]
            .as_object_mut()
            .ok_or_else(|| ferr(format!("{hc}: not an object")))?;
        for f in [crate::direct::OPTION_FIELD, crate::direct::CONSTANT_FIELD]
            .into_iter()
            .chain(crate::direct_admission::D21_FIELDS)
            .chain([crate::direct_admission::ERASED_GROUPS_FIELD])
            // the verdict the class was summed under, admitted with the stamp (`admit_campaign`)
            .chain([crate::campaign::CAMPAIGN_FIELD, crate::campaign::VALUES_OF_FIELD])
        {
            ho.remove(f);
        }
        // the external space the header states travels beside the stamp (an unknown spelling refused by name,
        // `UnknownExternalSpace`)
        let space = ho
            .remove(crate::direct::EXTERNAL_SPACE_FIELD)
            .map(|s| crate::direct::ExternalSpace::from_json(&s))
            .transpose()
            .map_err(|e| ferr(format!("{hc}: {e}")))?;
        ho.insert("value_form".into(), json!(VALUE_FORM));
        // the tagged schema of the loaded model's form (`/1` plain; the flavour `/2` under a flavour group)
        tagged["schema"] = json!(match form {
            ValueForm::Plain => CLASS_RECORD_SCHEMA,
            ValueForm::Flavoured(_) => CLASS_RECORD_SCHEMA_FLAVOUR,
        });
        let mut rec = Self::read_tagged(&tagged, form)?;
        let form = crate::direct::DataForm::of_class_stamp(&stamp).with_space(space);
        for (r, k) in rec
            .keys
            .iter()
            .map(|x| (x.r, x.k))
            .chain(rec.keys_zero_in_sum.iter().map(|z| (z.r, z.k)))
        {
            let (r, k) = (
                i32::try_from(r).map_err(|_| ferr(format!("key r {r}")))?,
                i32::try_from(k).map_err(|_| ferr(format!("key k {k}")))?,
            );
            crate::direct::admit_key(form, r, k, rec.header.order)
                .map_err(|e| ferr(format!("class_record {}: {e}", rec.header.class)))?;
        }
        rec.header.direct = Some(stamp);
        rec.header.external_space = space;
        Ok(rec)
    }

    fn read_tagged(v: &Value, form: ValueForm<'_>) -> Result<Self, FormatError> {
        let ctx = "class_record";
        let o = exact_keys(
            v,
            &["schema", "header", "basis", "keys", "keys_zero_in_sum", "graphs", "c12", "refusals"],
            ctx,
        )?;
        // THE version rule: the schema against the stamp and the loaded model's form
        let stamped = crate::direct_admission::class_header_stamped(&o["header"]);
        admit_schema("class record", &o["schema"], stamped, form, CLASS_RECORD_SCHEMA, CLASS_RECORD_SCHEMA_V2)?;
        let version = schema_of_form(&o["schema"], form, CLASS_RECORD_SCHEMA, CLASS_RECORD_SCHEMA_V2, ctx)?;
        let hc = "class_record.header";
        let ho = exact_keys(
            &o["header"],
            &[
                "class", "order", "legs", "formulation", "emission_mode", "key_form", "value_form", "model_fingerprint",
                "model_file_sha256",
                "index_model_sha256", "concrete_model", "engine_commit", "contraction_tool_commit", "conventions",
                "heads", "arithmetic", "momentum_eliminated", "dimensions", "row_form", "loop_ratio",
                "loop_ratio_from",
            ],
            hc,
        )?;
        if ho["loop_ratio"] != "-1" {
            return Err(ferr(format!("{hc}.loop_ratio: {} (the weight (-1)^(order - loops) assumes -1)", ho["loop_ratio"])));
        }
        if ho["loop_ratio_from"] != "records" && ho["loop_ratio_from"] != "engine_settings" {
            return Err(ferr(format!("{hc}.loop_ratio_from: {}", ho["loop_ratio_from"])));
        }
        for (k, want) in [
            ("formulation", json!("multiplet")),
            ("emission_mode", json!("ordered_assignments")),
            ("key_form", json!(KEY_FORM)),
            ("value_form", json!(VALUE_FORM)),
            ("arithmetic", arithmetic_json()),
        ] {
            if ho[k] != want {
                return Err(ferr(format!("{hc}.{k}: {} (wanted {want})", ho[k])));
            }
        }
        let heads = exact_keys(&ho["heads"], &["text", "groups"], "header.heads")?;
        if heads["text"] != HEADS_TEXT || !heads["groups"].is_array() {
            return Err(ferr("header.heads: not this format's"));
        }
        let class = get_str(ho, "class", hc)?;
        // the numbers that fix the pole window and the units are range-checked, never narrowed
        let order = get_u32(ho, "order", hc)?;
        let dims = ho["dimensions"]
            .as_object()
            .ok_or_else(|| ferr("header.dimensions: not an object"))?
            .iter()
            .map(|(k, x)| {
                x.as_i64()
                    .map(|x| (k.clone(), x))
                    .ok_or_else(|| ferr(format!("header.dimensions.{k}: not an integer")))
            })
            .collect::<Result<_, _>>()?;
        let header = ClassHeader {
            class: class.clone(),
            order,
            legs: get_list(ho, "legs", hc)?
                .iter()
                .enumerate()
                .map(|(k, x)| ClassLeg::read(x, "record", &format!("header.legs[{k}]")))
                .collect::<Result<_, _>>()?,
            model_fingerprint: get_str(ho, "model_fingerprint", hc)?,
            model_file_sha256: get_str(ho, "model_file_sha256", hc)?,
            index_model_sha256: get_str(ho, "index_model_sha256", hc)?,
            concrete_model: get_str(ho, "concrete_model", hc)?,
            engine_commit: get_str(ho, "engine_commit", hc)?,
            contraction_tool_commit: get_str(ho, "contraction_tool_commit", hc)?,
            conventions: ho["conventions"].clone(),
            heads: ho["heads"].clone(),
            momentum_eliminated: match &ho["momentum_eliminated"] {
                Value::Null => None,
                x => Some(x.as_i64().ok_or_else(|| ferr("header.momentum_eliminated: not an integer"))?),
            },
            dimensions: dims,
            row_form: get_opt_str(ho, "row_form", hc)?,
            loop_ratio: get_str(ho, "loop_ratio", hc)?,
            loop_ratio_from: get_str(ho, "loop_ratio_from", hc)?,
            direct: None,
            external_space: None,
        };
        let basis = Basis::read(&o["basis"], &class)?;
        check_basis_slots(&basis, &header.legs)?;
        let mut keys = Vec::new();
        for (n, k) in get_list(o, "keys", ctx)?.iter().enumerate() {
            let kc = format!("keys[{n}]");
            let ko = exact_keys(k, &["r", "k", "by_invariant"], &kc)?;
            let mut by = Vec::new();
            for (m, x) in get_list(ko, "by_invariant", &kc)?.iter().enumerate() {
                let xc = format!("{kc}.by_invariant[{m}]");
                let (xo, flavour) = value_keys(x, &["j", "dimension_factor", "value", "terms"], &xc, form)?;
                let j = get_u64(xo, "j", &xc)? as usize;
                if j >= basis.elements.len() {
                    return Err(ferr(format!("{xc}.j: {j} is not an element of the basis")));
                }
                let value = get_str(xo, "value", &xc)?;
                if value.is_empty() || value.contains("lab(") {
                    return Err(ferr(format!("{xc}.value: empty or holding a label")));
                }
                by.push(InvariantValue {
                    j,
                    dimension_factor: read_powers(&xo["dimension_factor"], &format!("{xc}.dimension_factor"))?,
                    flavour,
                    value,
                    terms: get_u64(xo, "terms", &xc)?,
                });
            }
            no_duplicates(
                by.iter().map(|x| InvariantKey { j: x.j, dimension_factor: x.dimension_factor.clone(), flavour: x.flavour.clone() }),
                &format!("{ctx}.{kc}.by_invariant"),
            )?;
            keys.push(ClassKey {
                r: get_u32(ko, "r", &kc)?,
                k: get_u32(ko, "k", &kc)?,
                by_invariant: by,
            });
        }
        // THE invariant of a class record's entries, both forms: one entry per (r, k), one per (r, k, invariant
        // coordinate) across the non-zero entries AND the zero list together
        no_duplicates(keys.iter().map(|k| (k.r, k.k)), &format!("{ctx}.keys"))?;
        let mut zeros = Vec::new();
        for (n, z) in get_list(o, "keys_zero_in_sum", ctx)?.iter().enumerate() {
            let zc = format!("keys_zero_in_sum[{n}]");
            let (zo, flavour) = value_keys(z, &["r", "k", "j", "dimension_factor"], &zc, form)?;
            let j = get_u64(zo, "j", &zc)? as usize;
            if j >= basis.elements.len() {
                return Err(ferr(format!("{zc}.j: {j} is not an element of the basis")));
            }
            zeros.push(ZeroKey {
                r: get_u32(zo, "r", &zc)?,
                k: get_u32(zo, "k", &zc)?,
                j,
                dimension_factor: read_powers(&zo["dimension_factor"], &format!("{zc}.dimension_factor"))?,
                flavour,
            });
        }
        no_duplicates(
            keys.iter()
                .flat_map(|k| {
                    k.by_invariant.iter().map(move |x| {
                        (k.r, k.k, InvariantKey { j: x.j, dimension_factor: x.dimension_factor.clone(), flavour: x.flavour.clone() })
                    })
                })
                .chain(zeros.iter().map(|z| (z.r, z.k, InvariantKey { j: z.j, dimension_factor: z.dimension_factor.clone(), flavour: z.flavour.clone() }))),
            &format!("{ctx}.keys and keys_zero_in_sum"),
        )?;
        let mut graphs = Vec::new();
        for (n, g) in get_list(o, "graphs", ctx)?.iter().enumerate() {
            let gc = format!("graphs[{n}]");
            let go = exact_keys(g, &["id", "loops", "weight", "computed_zero", "decorations"], &gc)?;
            let loops = get_u32(go, "loops", &gc)?;
            let weight = get_i64(go, "weight", &gc)?;
            let want = if (i64::from(order) - i64::from(loops)) % 2 == 0 { 1 } else { -1 };
            if weight != want {
                return Err(ferr(format!("{gc}.weight: {weight}, (-1)^(order - loops) is {want}")));
            }
            let mut decorations = Vec::new();
            for (m, d) in get_list(go, "decorations", &gc)?.iter().enumerate() {
                let dc = format!("{gc}.decorations[{m}]");
                let dobj = exact_keys(d, &["labels", "network_sha256", "computed_zero"], &dc)?;
                decorations.push(DecorationRef {
                    labels: read_monomial(&dobj["labels"], &format!("{dc}.labels"))?,
                    network_sha256: get_str(dobj, "network_sha256", &dc)?,
                    computed_zero: get_bool(dobj, "computed_zero", &dc)?,
                });
            }
            let computed_zero = get_bool(go, "computed_zero", &gc)?;
            if computed_zero != (!decorations.is_empty() && decorations.iter().all(|d| d.computed_zero)) {
                return Err(ferr(format!("{gc}.computed_zero: disagrees with its decorations")));
            }
            graphs.push(ClassGraph {
                id: get_str(go, "id", &gc)?,
                loops,
                weight,
                computed_zero,
                decorations,
            });
        }
        no_duplicates(graphs.iter().map(|g| g.id.as_str()), &format!("{ctx}.graphs"))?;
        let co = exact_keys(&o["c12"], &["summary", "unclean", "cleaned"], "c12")?;
        if !(co["summary"].is_null() || co["summary"].is_object()) {
            return Err(ferr("c12.summary: not an object or null"));
        }
        if o["refusals"] != json!([]) {
            return Err(ferr("refusals: not empty (a refused class has no class record)"));
        }
        Ok(Self {
            header,
            basis,
            keys,
            keys_zero_in_sum: zeros,
            graphs,
            c12: C12Counts {
                summary: co["summary"].clone(),
                unclean: get_u64(co, "unclean", "c12")?,
                cleaned: get_u64(co, "cleaned", "c12")?,
            },
            version,
        })
    }
}

// ------------------------------------------------------------------------------------------- contracted record

/// The raw record fields a contracted line may carry (copied verbatim), beside its own.
pub const CONTRACTED_COPIED: &[&str] = &[
    "alias_loop_coefficients",
    "checks",
    "couplings",
    "depth_margin",
    "gammaloop_id",
    "key_meaning",
    "loop_momentum_rule",
    "lorentz_scheme",
    "max_split_gammas",
    "open_slot_threshold",
    "parameter_monomial",
    "record_level",
    "momentum_eliminated",
    "uncovered",
    "removed_by_exact_reduction",
    "exact_reduction",
    "loop_ratio",
    // The evidence of a three-loop record (written only when non-empty, copied only when present)
    "master_constants_found",
    // the counts of terms with a repeated Lorentz index that survived the algebra (written only when there is one,
    // copied only when present)
    "open_contractions",
];

/// The keys every contracted line has.
pub const CONTRACTED_REQUIRED: &[&str] = &[
    "schema",
    "id",
    "loops",
    "status",
    "legs",
    "key_form",
    "value_form",
    "index_model",
    "class_legs",
    "decorations",
    "contraction",
    "keys",
    "c12",
];

/// One value of a contracted key.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ContractedValue {
    /// The basis element.
    pub j: usize,
    /// Unbound dimension symbols -> power.
    pub dimension_factor: BTreeMap<String, u32>,
    /// The canonical text of the flavour factor (`None`: absent, a model without a flavour group).
    pub flavour: Option<String>,
    /// `sum_m c_{m,j} V_m(r,k)` (the `/2` text).
    pub value: String,
}

/// The coordinate of one contracted value: EVERY field of [`ContractedValue`] except `value`. A key of a contracted
/// line holds each coordinate once, in both methods ([`ContractedKey::repeated`]), and the class sum looks a value up
/// by the whole coordinate. Extensible: a further coordinate field of [`ContractedValue`] (a flavour, say) is a
/// further field here and in [`ContractedValue::key`], never a closed tuple of today's fields, so two values that
/// differ only in the new field stay two values.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct InvariantKey {
    /// The basis element.
    pub j: usize,
    /// Unbound dimension symbols -> power.
    pub dimension_factor: BTreeMap<String, u32>,
    /// The flavour word of a value of a model with a flavour group (`/2` key); `None` for every value read under
    /// [`ValueForm::Plain`]. Last field: with `None` the derived order of the keys is unchanged.
    pub flavour: Option<String>,
}

/// The key as the `duplicate_key` refusals print it, each form's text its parent's: without a flavour word exactly
/// the derived text of `direct-run` (`InvariantKey { j: .., dimension_factor: . }`); with one the tuple of
/// `ng-d18w-pg` (`(j, dimension_factor, Some(flavour))`).
impl std::fmt::Debug for InvariantKey {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match &self.flavour {
            None => f
                .debug_struct("InvariantKey")
                .field("j", &self.j)
                .field("dimension_factor", &self.dimension_factor)
                .finish(),
            Some(_) => std::fmt::Debug::fmt(&(self.j, &self.dimension_factor, &self.flavour), f),
        }
    }
}

impl ContractedValue {
    /// The value's coordinate (every field but `value`).
    pub fn key(&self) -> InvariantKey {
        let ContractedValue {
            j,
            dimension_factor,
            flavour,
            value: _,
        } = self;
        InvariantKey {
            j: *j,
            dimension_factor: dimension_factor.clone(),
            flavour: flavour.clone(),
        }
    }
}

/// One key of a contracted line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ContractedKey {
    /// `r`.
    pub r: u32,
    /// `k`.
    pub k: u32,
    /// Per (j, dimension factor), non-zero.
    pub by_invariant: Vec<ContractedValue>,
}

impl ContractedKey {
    /// The first value whose coordinate ([`InvariantKey`]) an earlier value of the key already holds; `None` when
    /// every coordinate is held once.
    pub fn repeated(&self) -> Option<&ContractedValue> {
        let mut seen = std::collections::BTreeSet::new();
        self.by_invariant.iter().find(|x| !seen.insert(x.key()))
    }
}

/// A line of `contracted.jsonl`: the raw record's copied fields kept as JSON (`raw`), the contraction's own fields
/// typed.
#[derive(Clone, Debug, PartialEq)]
pub struct ContractedLine {
    /// The copied raw fields: `schema`, `id`, `loops`, `status`, `legs`, `c12` and those of [`CONTRACTED_COPIED`]
    /// present in the raw record.
    pub raw: Map<String, Value>,
    /// `index_model.sha256` (state `contracted`).
    pub index_model_sha256: String,
    /// The class legs with the graph's join.
    pub class_legs: Vec<ClassLeg>,
    /// The decorations.
    pub decorations: Vec<(Monomial, String)>,
    /// The contraction tool's commit.
    pub tool_commit: String,
    /// The basis id.
    pub basis_id: String,
    /// The basis sha256.
    pub basis_sha256: String,
    /// The label-bearing raw fields removed (those of [`REMOVED_FIELDS`] the raw record had).
    pub removed_fields: Vec<String>,
    /// The keys.
    pub keys: Vec<ContractedKey>,
    /// The format version, decided by the loaded model ([`FormatVersion`]).
    pub version: FormatVersion,
}

fn holds_label(v: &Value) -> bool {
    match v {
        Value::String(s) => s.contains("lab("),
        Value::Array(a) => a.iter().any(holds_label),
        Value::Object(o) => o.iter().any(|(k, x)| k.contains("lab(") || holds_label(x)),
        _ => false,
    }
}

impl ContractedLine {
    /// The JSON line.
    pub fn to_json(&self) -> Value {
        let mut o = self.raw.clone();
        o.insert("key_form".into(), json!(KEY_FORM));
        o.insert("value_form".into(), json!(VALUE_FORM));
        o.insert(
            crate::record_admission::STAMP_FIELD.into(),
            crate::record_admission::stamp(&self.index_model_sha256, crate::record_admission::STATE_CONTRACTED),
        );
        o.insert("class_legs".into(), json!(self.class_legs.iter().map(ClassLeg::to_json).collect::<Vec<_>>()));
        o.insert(
            "decorations".into(),
            json!(self
                .decorations
                .iter()
                .map(|(m, s)| json!({"labels": monomial_json(m), "network_sha256": s}))
                .collect::<Vec<_>>()),
        );
        let schema = self.version.schema(CONTRACTED_SCHEMA, CONTRACTED_SCHEMA_FLAVOUR);
        o.insert(
            "contraction".into(),
            json!({"schema": schema, "tool_commit": self.tool_commit, "basis_id": self.basis_id,
                   "basis_sha256": self.basis_sha256, "removed_fields": self.removed_fields}),
        );
        o.insert(
            "keys".into(),
            json!(self
                .keys
                .iter()
                .map(|k| json!({"r": k.r, "k": k.k, "by_invariant": k.by_invariant.iter().map(|v| with_flavour(json!({
                    "j": v.j, "dimension_factor": dimension_json(&v.dimension_factor), "value": v.value,
                }), &v.flavour)).collect::<Vec<_>>()}))
                .collect::<Vec<_>>()),
        );
        Value::Object(o)
    }

    /// Reads a contracted line (strict: the required keys present, no other key than the copied raw fields, no
    /// removed field, no label head anywhere, the stamp `contracted`) under the LOADED MODEL's form (its schema;
    /// every value's `flavour` as the model demands); a key `(r, k)` or a value key `(j, dimension_factor, flavour)`
    /// within one `(r, k)` repeated is refused (`duplicate_key`).
    pub fn read(v: &Value, form: ValueForm<'_>) -> Result<Self, FormatError> {
        let ctx = "contracted.jsonl";
        let o = v.as_object().ok_or_else(|| ferr(format!("{ctx}: not an object")))?;
        // the schema rule before any other check: a /1 line with the direct stamp refused by name; a /2 line is not
        // read by this reader
        let stamped = contracted_line_stamped(v);
        admit_schema("contracted line", &v["contraction"]["schema"], stamped, form, CONTRACTED_SCHEMA, CONTRACTED_SCHEMA_V2)?;
        if matches!(form, ValueForm::Plain) && v["contraction"]["schema"] == CONTRACTED_SCHEMA_V2 {
            return Err(ferr(format!(
                "ContractedV2NotRead: a contracted line of schema {CONTRACTED_SCHEMA_V2} (the direct stamp travels through the contraction once the contraction writes it; refused)"
            )));
        }
        for k in o.keys() {
            if REMOVED_FIELDS.contains(&k.as_str()) {
                return Err(ferr(format!("{ctx}: the removed field {k} is present")));
            }
            if !CONTRACTED_REQUIRED.contains(&k.as_str()) && !CONTRACTED_COPIED.contains(&k.as_str()) {
                return Err(ferr(format!("{ctx}: unknown key {k}")));
            }
        }
        for k in CONTRACTED_REQUIRED {
            if !o.contains_key(*k) {
                return Err(ferr(format!("{ctx}: missing key {k}")));
            }
        }
        if holds_label(v) {
            return Err(ferr(format!("{ctx}: a label head lab( in a contracted record")));
        }
        if o["key_form"] != KEY_FORM || o["value_form"] != VALUE_FORM {
            return Err(ferr(format!("{ctx}: key_form or value_form not this format's")));
        }
        if o["status"] != "ok" {
            return Err(ferr(format!("{ctx}.status: {} (only ok records are contracted)", o["status"])));
        }
        let (stamp_sha, stamp_state) = crate::record_admission::read_stamp(v)
            .map_err(|e| ferr(e.to_string()))?
            .ok_or_else(|| ferr("index_model: no stamp"))?;
        if stamp_state != crate::record_admission::STATE_CONTRACTED {
            return Err(ferr(format!("index_model.state: {stamp_state} (contracted wanted)")));
        }
        let co = exact_keys(
            &o["contraction"],
            &["schema", "tool_commit", "basis_id", "basis_sha256", "removed_fields"],
            "contraction",
        )?;
        // any other schema, each form's refusal at its parent's place
        let version = schema_of_form(&co["schema"], form, CONTRACTED_SCHEMA, CONTRACTED_SCHEMA_V2, "contraction")?;
        let removed_fields: Vec<String> = get_list(co, "removed_fields", "contraction")?
            .iter()
            .map(|x| {
                x.as_str()
                    .filter(|s| REMOVED_FIELDS.contains(s))
                    .map(str::to_owned)
                    .ok_or_else(|| ferr(format!("contraction.removed_fields: {x} is not a removed field")))
            })
            .collect::<Result<_, _>>()?;
        let mut decorations = Vec::new();
        for (n, d) in get_list(o, "decorations", ctx)?.iter().enumerate() {
            let dc = format!("decorations[{n}]");
            let dobj = exact_keys(d, &["labels", "network_sha256"], &dc)?;
            decorations.push((
                read_monomial(&dobj["labels"], &format!("{dc}.labels"))?,
                get_str(dobj, "network_sha256", &dc)?,
            ));
        }
        let mut keys = Vec::new();
        for (n, k) in get_list(o, "keys", ctx)?.iter().enumerate() {
            let kc = format!("keys[{n}]");
            let ko = exact_keys(k, &["r", "k", "by_invariant"], &kc)?;
            let mut by = Vec::new();
            for (m, x) in get_list(ko, "by_invariant", &kc)?.iter().enumerate() {
                let xc = format!("{kc}.by_invariant[{m}]");
                let (xo, flavour) = value_keys(x, &["j", "dimension_factor", "value"], &xc, form)?;
                let value = get_str(xo, "value", &xc)?;
                if value.is_empty() {
                    return Err(ferr(format!("{xc}.value: empty")));
                }
                by.push(ContractedValue {
                    j: get_u64(xo, "j", &xc)? as usize,
                    dimension_factor: read_powers(&xo["dimension_factor"], &format!("{xc}.dimension_factor"))?,
                    flavour,
                    value,
                });
            }
            no_duplicates(by.iter().map(ContractedValue::key), &format!("{ctx} {kc}.by_invariant"))?;
            keys.push(ContractedKey {
                r: get_u32(ko, "r", &kc)?,
                k: get_u32(ko, "k", &kc)?,
                by_invariant: by,
            });
        }
        no_duplicates(keys.iter().map(|k| (k.r, k.k)), &format!("{ctx} keys"))?;
        let mut raw = Map::new();
        for (k, x) in o {
            if ["schema", "id", "loops", "status", "legs", "c12"].contains(&k.as_str())
                || CONTRACTED_COPIED.contains(&k.as_str())
            {
                raw.insert(k.clone(), x.clone());
            }
        }
        Ok(Self {
            raw,
            index_model_sha256: stamp_sha,
            class_legs: get_list(o, "class_legs", ctx)?
                .iter()
                .enumerate()
                .map(|(k, x)| ClassLeg::read(x, "graph", &format!("class_legs[{k}]")))
                .collect::<Result<_, _>>()?,
            decorations,
            tool_commit: get_str(co, "tool_commit", "contraction")?,
            basis_id: get_str(co, "basis_id", "contraction")?,
            basis_sha256: get_str(co, "basis_sha256", "contraction")?,
            removed_fields,
            keys,
            version,
        })
    }

    /// Reads a contracted line of EITHER form: THE admission and reading of a line
    /// ([`crate::direct_admission::contracted_line_v1`]; a `/2` line with the direct stamp as the contraction writes it
    /// is admitted, [`crate::direct_admission:: admit_direct_member`], and read as the `/1` line without its direct
    /// fields; a `/1` line unchanged), then [`ContractedLine::read`], its stamp returned beside as a
    /// [`crate::direct::DataForm`] with the external space the line states (a DIRECT line's `external_space` is read; a
    /// TAGGED line stating one stays refused, `PhysicalOnlyFormNotAdmitted`). One condition of this reader only stays:
    /// the key window ([`crate::direct::admit_key`] with the line's loops: `PoleOutsideWindow`).
    /// [`ContractedLine::read`] still refuses a `/2` line under [`ValueForm::Plain`]. Under [`ValueForm::Flavoured`] a
    /// line without the stamp is the N_g tagged form, read as it is; a stamped one is read by the same admission and
    /// the same strict reader in the LOADED MODEL's form: its tagged schema is the flavour `/2`, every value carries
    /// its `flavour` (one without it refused `flavour_schema`), then the key window. The strict reader itself keeps
    /// refusing a stamped line handed to it directly (`SymbolicModelAdmissionOwed`, a documented limit).
    ///
    /// # Errors
    ///
    /// The admission's refusals by name (`DirectStampInSchemaV1`, `SchemaV2WithoutDirectStamp`, ...);
    /// `PhysicalOnlyFormNotAdmitted`; the key window's; those of [`ContractedLine::read`].
    pub fn read_any(v: &Value, form: ValueForm<'_>) -> Result<(Self, crate::direct::DataForm), FormatError> {
        let o = v.as_object().ok_or_else(|| ferr("contracted.jsonl: not an object"))?;
        // the external space a line states: read for a DIRECT line only (it is carried into its form and compared by
        // the sums and the step); a tagged line stating one stays refused (`PhysicalOnlyFormNotAdmitted`: never
        // mixed with full)
        let space = o
            .get(crate::direct::EXTERNAL_SPACE_FIELD)
            .map(crate::direct::ExternalSpace::from_json)
            .transpose()
            .map_err(|e| ferr(e.to_string()))?;
        if space.is_some() && !contracted_line_stamped(v) {
            return Err(ferr("PhysicalOnlyFormNotAdmitted: a tagged line with external_space is not read (refused)".to_owned()));
        }
        // Under a model with a flavour group a line without the stamp is the N_g form, read as it is; a stamped one
        // goes the direct way below, in the loaded model's form
        if let ValueForm::Flavoured(_) = form {
            if !contracted_line_stamped(v) {
                return Ok((Self::read(v, form)?, crate::direct::DataForm::Tagged));
            }
        }
        let (mut plain, stamp) = crate::direct_admission::contracted_line_v1(v).map_err(ferr)?;
        // The tagged schema of the loaded model's form (the flavour `/2` under a flavour group; `/1` under the plain
        // form, as `contracted_line_v1` writes it, unchanged)
        if stamp.is_some() && matches!(form, ValueForm::Flavoured(_)) {
            plain["contraction"]["schema"] = json!(CONTRACTED_SCHEMA_FLAVOUR);
        }
        let line = Self::read(&plain, form)?;
        let Some(stamp) = stamp else {
            return Ok((line, crate::direct::DataForm::Tagged));
        };
        let form = crate::direct::DataForm::of_stamp(&stamp).map_err(|e| ferr(e.to_string()))?.with_space(space);
        // the key window (a condition of this reader only): (0, k) with k at most the line's loops
        let bad = |f: &str, why: &str| ferr(format!("DirectLineField: {f}: {why} (refused)"));
        let loops = o.get("loops").and_then(Value::as_u64).ok_or_else(|| bad("loops", "missing"))?;
        let max_pole = u32::try_from(loops).map_err(|_| bad("loops", "too large"))?;
        for key in &line.keys {
            let (r, k) = (
                i32::try_from(key.r).map_err(|_| bad("keys", "r"))?,
                i32::try_from(key.k).map_err(|_| bad("keys", "k"))?,
            );
            crate::direct::admit_key(form, r, k, max_pole).map_err(|e| ferr(format!("{e}")))?;
        }
        Ok((line, form))
    }
}
