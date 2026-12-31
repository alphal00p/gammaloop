= Changelog

All notable changes to this project will be documented in this file.

The format is based on #link("https://keepachangelog.com/en/1.0.0/")[Keep a Changelog],
and this project adheres to #link("https://semver.org/spec/v2.0.0.html")[Semantic Versioning].

== Unreleased

=== Fixed

- Keep dangling edges apart from nodes named like their invisible endpoints: the DOT
  writers name those endpoints `ext<edge>` as before, unless a node is already named
  `ext<digits>`, and then lengthen the prefix with underscores (`ext_<edge>`) until it
  is free. A node named `ext0` no longer turns external when the output is read back.
- Keep node identity through the DOT writers: `DotGraph::write_fmt` and `write_io` now
  write `id=<index>` on every named node, so parsing the output keeps each node's index
  instead of reordering named nodes by name (`v10` before `v2`). With pending
  identifications, live nodes are written at their rank. Output for unnamed nodes is
  unchanged unless identifications are pending.
- Enforce bijective permutation mappings at construction and serde/bincode decoding,
  preventing aliased mutable slice iteration. Serialized `map`/`inv` fields and their
  wire format are unchanged; invalid or inconsistent stored mappings are now rejected.
- Rank the empty permutation as zero in both Myrvold–Ruskey ranking methods.
- Reject nonempty constraints passed to `from_mappings` or `from_prefix_sources`
  with size zero, instead of silently returning the empty permutation.

=== Added

- Add `parser::graph_sources`, the verbatim source text of each graph in a DOT input
  with several, comments included.
- Add half-edge graph canonization and isomorphism (`half_edge::canon`), including
  keyed `canonize_by`, `is_isomorphic_by`, automorphism group counts and generators,
  node/edge/half-edge orbits, and `CanonicalForm`.
- Add staged diagram generation (`half_edge::generate`: `Theory`, `Query`, `Plan`,
  `Skeleton`, `Dressed`, `Diagram`, `Classes`, and batched parallel execution hooks).
- Add `Permutation::try_from_map`, `try_from_inv`, `try_from_cycles`, and
  `try_from_cycles_ordered` for fallible construction with `PermutationError`.
- Add `TryFrom<Vec<usize>>` for `Permutation`, with `PermutationError` as its error type.
- Add `Copy` and `Hash` implementations for `PermutationError`.

=== Changed

- *Breaking:* `HedgePairWithData::identity_dot_fmt`, `identity_dot_io`,
  `dot_fmt_with_compass` and `dot_io_with_compass` take the name prefix of the invisible
  endpoints of dangling edges; `dot_fmt` and `dot_io` keep writing `ext<edge>`.
- Subset display symbols (`S_<label>`) return a structured Symbolica print fragment
  that binds as an atom, so their Typst call is never parenthesized inside sums,
  products or powers. Other print modes and file output are unchanged.

=== Removed

- *Breaking:* remove `all_s_t_cuts_impl`; use `all_cuts` / `all_cuts_from_ids`, which
  return an empty result when no terminal-rooted partition exists (including graphs with
  live isolated nodes).

=== Other

- *Breaking:* indexed-vector permutation conversions now return `PermutationError`
  instead of `()`. `from_disjoint_cycles` returns `PermutationError` instead of `String`.
- *Breaking:* extend `PermutationError` with `IndexOutOfRange`, `DuplicateImage`,
  `InverseLengthMismatch`, `InconsistentInverse`, `MissingMapping`,
  `CycleIndexOverflow`, `RepeatedCycleIndex`, and `NonDisjointCycles`, carrying
  the offending values. Mark this public error enum `#[non_exhaustive]` so external
  matches must allow future validation errors.
- *Breaking:* add the `source: PermutationError` field to
  `DotParseError::InvalidExplicitIdPermutation { kind, source }`, preserving the
  underlying error when explicit DOT IDs are invalid.
- *Behaviour:* `from_map` and `from_inv` now panic on duplicate or out-of-range
  images. `from_cycles` and `from_cycles_ordered` now panic on repeated indices
  within one cycle or an index whose successor overflows. Use the new `try_*`
  constructors for untrusted input. Overlap between distinct cycles remains valid
  for the composing constructors; `from_disjoint_cycles` rejects all repetitions.

== #link("https://github.com/alphal00p/linnet/compare/linnet-v0.16.1...linnet-v0.17.0")[0.17.0] - 2026-01-28

=== Other

- force-directed layout
- make the powerset iterator properly size the subset
- upgrade to all spanning _forests_ generation
- Refactor PowersetIterator to support generic ID type
- double ended iterator for subsets
- remove unused crates

== #link("https://github.com/alphal00p/linnet/compare/linnet-v0.16.0...linnet-v0.16.1")[0.16.1] - 2026-01-13

=== Other

- Quote string values in graph and parser outputs
- revert edge, node and hedge index order to be direct (not based on sort)

== #link("https://github.com/alphal00p/linnet/compare/linnet-v0.15.1...linnet-v0.16.0")[0.16.0] - 2026-01-08

=== Other

- Add methods for identifying bridges and non-bridges in subgraphs
- Make `trace_unfold` implementable outside of linnet

== #link("https://github.com/alphal00p/linnet/compare/linnet-v0.15.0...linnet-v0.15.1")[0.15.1] - 2026-01-05

=== Fixed

- fixed ordering problem in merge function and make ordering based on sorting not on direct map

=== Other

- update quote stripping
- Add agent context files and update project tooling
- Add graph algorithms module with topological sort and transitive ops

== #link("https://github.com/alphal00p/linnet/compare/linnet-v0.14.1...linnet-v0.15.0")[0.15.0] - 2025-12-08

=== Other

- Refactor Figment handling and improve data merging logic
- _(clinnet)_ release v0.1.8

== #link("https://github.com/alphal00p/linnet/compare/linnet-v0.14.0...linnet-v0.14.1")[0.14.1] - 2025-12-03

=== Other

- Add parallel processing and directional constraints
- update test
- only swap one edge when connecting identities

== #link("https://github.com/alphal00p/linnet/compare/linnet-v0.13.3...linnet-v0.14.0")[0.14.0] - 2025-11-28

=== Other

- change output name and make it short, and add directional groups

== #link("https://github.com/alphal00p/linnet/compare/linnet-v0.13.2...linnet-v0.13.3")[0.13.3] - 2025-11-24

=== Other

- update symbolica

== #link("https://github.com/alphal00p/linnet/compare/linnet-v0.13.1...linnet-v0.13.2")[0.13.2] - 2025-11-12

=== Other

- update to symbolica 0.20
- better templates
- clinnet for nested dots to pdf
- Add Figment integration for configuration handling

== #link("https://github.com/alphal00p/linnet/compare/linnet-v0.13.0...linnet-v0.13.1")[0.13.1] - 2025-11-05

=== Other

- remove prints

== #link("https://github.com/alphal00p/linnet/compare/v0.11.0...v0.12.0")[0.12.0] - 2025-08-18

=== Other

- all tests pass
- clippy fixes
- write global data outside of `graph[]` scope
- Add ID=ID statements to global data when parsing
- newline after nodes
- dot serialize with name
- write graph name
- correctly parse orientations
- make `iter_edges` iterate with `edge_id` order not involution order

== #link("https://github.com/alphal00p/linnet/compare/v0.10.0...v0.11.0")[0.11.0] - 2025-07-29

=== Other

- serialize global data

== #link("https://github.com/alphal00p/linnet/compare/v0.9.1...v0.10.0")[0.10.0] - 2025-07-29

=== Other

- Add check graph function and extracting by nodes
- Add `is_empty` to Swap trait and update implementations

== #link("https://github.com/alphal00p/linnet/compare/v0.9.0...v0.9.1")[0.9.1] - 2025-07-28

=== Other

- impl asref for newtypes

== #link("https://github.com/alphal00p/linnet/compare/v0.8.0...v0.9.0")[0.9.0] - 2025-07-27

=== Other

- Allow specifying a subgraph in the DOT format.
- Rewrite DOT output to include node, hedge and edge indices and fix bidirectional serialization
- DotGraph has concrete data. Parser now supports global edge and vertex data. Can set edge, vertex and hedge index
- add multi-graph parsing and global graph data

== #link("https://github.com/alphal00p/linnet/compare/v0.7.1...v0.8.0")[0.8.0] - 2025-07-14

=== Other

- clippy fix
- Rename HedgeVec to EdgeVec and introduce HedgeVec
- Add H parameter to HedgeGraph in `iter_edges` and orientation
- add H to SignedCycle
- rename `as_ref` to `to_ref`
- Add `hedge_data` to `hedge_graph`
- add perm by key
- update symbolica
- Fix tree traversal and modify ForestNodeStore API to use Option

== #link("https://github.com/alphal00p/linnet/compare/v0.7.0...v0.7.1")[0.7.1] - 2025-05-24

=== Other

- Fix crown computation by inverting subgraph inclusion check and add inclusion for HedgePair

== #link("https://github.com/alphal00p/linnet/compare/v0.6.3...v0.7.0")[0.7.0] - 2025-05-23

=== Other

- unify iterator signature and remove redundant and misleading functions
- Add zenodo doi

== #link("https://github.com/alphal00p/linnet/compare/v0.6.2...v0.6.3")[0.6.3] - 2025-05-23

=== Other

- improve README

== #link("https://github.com/alphal00p/linnet/compare/v0.6.1...v0.6.2")[0.6.2] - 2025-05-22

=== Other

- remove useless check and set
- Correctly forget identification history and adds subgraph contraction

== #link("https://github.com/alphal00p/linnet/compare/v0.6.0...v0.6.1")[0.6.1] - 2025-05-22

=== Other

- Merge pull request \#11 from `alphal00p/jules_wip_3253120278989361716`

== #link("https://github.com/alphal00p/linnet/compare/v0.5.2...v0.6.0")[0.6.0] - 2025-05-22

=== Fixed

- fix all tests and update symbolica
- fixes `forget_identification_history`, If you delete a subgraph you need

=== Other

- Add crown functions and implement spanning tree enumeration algo based on graph contraction
- PartialEq and Eq for hedgevec
- `from_raw` for hedgevec

== #link("https://github.com/alphal00p/linnet/compare/v0.5.1...v0.5.2")[0.5.2] - 2025-05-09

=== Fixed

- fix involution extraction

=== Other

- Add Permutation iterators, new graph extract test

== #link("https://github.com/alphal00p/linnet/compare/v0.5.0...v0.5.1")[0.5.1] - 2025-05-05

=== Other

- Clean up debug prints and add cycle test

== #link("https://github.com/alphal00p/linnet/compare/v0.4.0...v0.5.0")[0.5.0] - 2025-05-05

=== Fixed

- fixes all around

=== Other

- boundary->crown
- hairs->boundary

== #link("https://github.com/alphal00p/linnet/compare/v0.3.0...v0.4.0")[0.4.0] - 2025-04-30

=== Added

- feature flag bincode and serde

== #link("https://github.com/alphal00p/linnet/compare/v0.2.3...v0.3.0")[0.3.0] - 2025-04-30

=== Fixed

- fixed extraction for childvec forest, all tests pass and fix warnings

=== Other

- adds extract to SmartHedgeVec and involution
- maps now take a FnMut
- derive more (Decode and Encode)

== #link("https://github.com/alphal00p/linnet/compare/v0.2.2...v0.2.3")[0.2.3] - 2025-04-08

=== Other

- unpin serde

== #link("https://github.com/alphal00p/linnet/compare/v0.2.1...v0.2.2")[0.2.2] - 2025-04-01

=== Fixed

- fix test snapshots

=== Other

- raw image

== #link("https://github.com/alphal00p/linnet/compare/v0.2.0...v0.2.1")[0.2.1] - 2025-04-01

=== Other

- Update README.md, logo is a github asset
- put crates badge

== #link("https://github.com/alphal00p/linnet/compare/v0.1.0...v0.2.0")[0.2.0] - 2025-04-01

=== Fixed

- fix cetz orientation

=== Other

- Create release-plz.yml
