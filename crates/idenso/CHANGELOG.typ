= Changelog

All notable changes to this project will be documented in this file.

The format is based on #link("https://keepachangelog.com/en/1.0.0/")[Keep a Changelog],
and this project adheres to #link("https://semver.org/spec/v2.0.0.html")[Semantic Versioning].

== Unreleased

- Representation-dimension cooking is retired: Spenso parses composite
  (`Dimension::Expr`, such as `Nc^2 - 1`) and slice (`Dimension::Slice`)
  dimensions natively. `CookSettings::with_representation_payloads`,
  `CookSettings::dimension_payload`, the `idenso::cooked_dimension_v1_*`
  encoding, `CookingError::{DimensionRequiresReversibleEncoding,
  DimensionCallback, UnsupportedDimensionPayload}` and
  `TensorInferenceError::MappedDimensionEncoding` are removed.
  `CookSourceFilter::RepresentationPayload` becomes
  `CookSourceFilter::IndexPayload(filter)`, which cooks only non-native index
  payloads, and `map_representation_dimensions` reads mapped dimensions natively.
  The bincode tensor archive format advances from version 4 to version 5, so archives
  that can hold encoded dimensions are rejected.
- Unified typed Rust arithmetic across `SymbolicTensor<PartialStructure>` and
  `SymbolicTensor<IndexedStructure>`: all fallible operations borrow their
  operands and return `Result<Self, TensorInferenceError>` under a consistent
  `try_*` family (`try_add`, `try_sub`, `try_add_many`, `try_mul`,
  `try_mul_many`, `try_div`, `try_pow`, `try_pow_int`, `try_scale`, `try_neg`),
  paired with symmetric `std::ops::{Add, Sub, Mul, Div}` (owned and borrowed),
  borrowed `std::ops::Neg`, and non-panicking `ScalarMul<Atom>`.
- `SymbolicTensor::collect_dummies`, for partial and fully indexed tensors, merges
  the summands of a sum which are equal up to renaming their dummy indices. A
  summand matched by a direct renaming keeps its written labels; other candidates
  are canonicalized as with `canonize`. The result keeps the interface of the
  input, including the ports of a cancelled sum, and the producer owners of the
  bindings it keeps as written.
- Persisted explicit-index collision history (`ExplicitIndexOccurrences` and
  `SymbolicTensor::same_collision_history`) is removed; admitted tensors retain
  only their public interface, live private bindings (`IndexBindings` /
  `OuterBindings`), and expression with regional/leaf interface facts.
  `SymbolicTensor::explicit_indices` now reports live explicit indices only, and
  the bincode tensor archive format advances from version 3 to version 4.
- `SymbolicTensor::presentation_port_plan` returns the argument order that shows
  each tensor leaf in the logical order of its expression, without rebuilding the
  leaves. The `PresentationPortPlan` is keyed by the occurrence of a leaf, so equal
  leaves in different terms can have different orders.
  `presentation_fragment` is removed in favour of this plan.
- The Dirac matrices (`gamma`, `gamma0`, `gamma5`, `projp`, `projm`) and the color
  tensors `t` and `f` print through Spenso's structured tensor notation, so Symbolica
  renders, groups and pages them in every mode, including MathML. The color scalars
  `gram`, `cas`, `idx` and `Nc` return structured layouts as well. Their arguments
  keep their own notation and viewer paths, and a degree is now delimited like any
  other script, as in `C_(2)(F)`. Output without Spenso settings, such as
  `RenderOptions::file()`, remains native and parseable.
- `IndexTooling::spenso_print` returns a `String` instead of Symbolica's `AtomPrinter`.

=== Fixed

- `BmhvSpaces::physical_projection` keeps the index pairs of different sums apart
  when it multiplies them out. With one index name in several sums it returned
  `(k.p)^2 - k^2 p^2` as zero.
- `BmhvSpaces::physical_projection` drops a term only if a free hatted object is a
  factor of it, stands at a tensor port, or is a letter of a chain or a trace. Before,
  `1/(1 + khat^2)` and `qhat^2/(q^2 - qbar^2)` became zero and not one. A place that is
  not linear is the base of a power whose exponent is no positive integer, an exponent,
  or all arguments of one call that are not linear, taken together. It passes only
  without a Lorentz object, with only scalar products of two full vectors, or with only
  barred and native objects that have indices in at most one of these two spaces.
  Reduce chains and traces first. Everything else is refused there, even if another
  factor vanishes (`BmhvError::HattedScalarArgument`), and so is another slice of the
  full space than the barred and the hatted one and those within the barred one. A
  surviving term with an unresolved full or hatted contraction is refused, also if the
  summed index has no name, as in a trace, in a chain of several letters or in the
  metric of two tensors, and so is a term with two hatted coordinate vectors. A summed
  index keeps apart from an index of another space with its name.
- The default Dirac scheme no longer moves `gamma5` through gammas of symbolic or
  unknown Lorentz dimension to cancel a pair of `gamma5` in a trace, which applied
  the naive anticommuting prescription without being asked. The pair is reduced
  only when one of the two arcs between the `gamma5` holds four-dimensional gammas
  alone; otherwise the trace stays unevaluated.
- `simplify_algebra` now keeps its input when a complete epsilon simplification
  round rewrites no row, preventing an oscillation between epsilon monomial
  regrouping and colour distribution when both families are enabled together.
- `simplify_algebra` reduces an eligible colour factor before the Dirac,
  BMHV, Larin and epsilon families, so a colour-zero product vanishes without
  evaluating its Dirac words. A Dirac trace beside colour slots, or scalar
  `gram`, `cas` and `idx` invariants that the colour policy does not evaluate,
  no longer schedules another colour round, nor does a line of opaque adjoint
  or sextet matrices beside them unless it lies in the base of an integer power
  of a sum, which the colour power rule distributes. A colour chain whose word
  is empty or holds an identity line, and a fundamental line that can join
  another, are colour work under every policy. Only a trace over a bispinor
  representation or a bispinor chain whose word is empty or holds an identity
  line makes a trace gamma work, so a colour or Lorentz trace beside an open
  bispinor port no longer schedules a gamma round, while an empty bispinor chain
  beside one still closes. Such a bispinor chain is gamma work only through an
  endpoint or word slot that the gamma collector reads, so a line between two
  supplied rank-one vectors no longer schedules a gamma round that cannot reach
  it.
- BMHV embedding distribution expands only the factors in which an embedding
  and a partner export its full slot, keeping every other factor, such as a
  scalar colour sum, as an undistributed spectator. A private pair that a sum
  closes under the name of that slot, or a bare scalar slot, no longer selects
  the sum. The distributed sums keep their private pairs apart from each other
  and from every spectator slot, even a sum that cancels, instead of writing an
  index three times, and each fresh dummy keeps the producer owner of the pair
  it renames and the raw ports of the leaf it rebuilds. The copies of a raised
  rewritten base, in the BMHV tensor rules, `BmhvSpaces::embed_in_full_space`
  and Larin Dirac rewriting, rename their pairs into the same record, so a square
  of a distributed sum keeps both as well.

=== Added

- `GammaScheme` selects the dimensional scheme of `gamma5` and of mixed-dimension
  words through `GammaSimplifySettings::scheme` or `with_scheme`. The default is
  `GammaScheme::FourDimensional`; `GammaScheme::AnticommutingGamma5Pairs` restores
  the naive anticommuting result for traces with an even number of `gamma5`.
- `GammaScheme::Ndr` applies anticommutation on open words and retains ambiguous odd
  axial traces. `Larin` provides bare axial-current and pseudoscalar insertions.
  `Kks` evaluates non-cyclic ordered traces (`spenso::trace(rep, spenso::ordered(...))`,
  built with `SymbolicTensor::trace_ordered` or `trace_ports_ordered`) at their reading cut
  via `KksTrace`.
- `EpsilonConvention` (`ImaginaryMinus` default / FORM, `ImaginaryPlus`,
  `RealPlus` / Peskin–Schroeder, and `RealMinus` / Bjorken–Drell / UFO) configures
  the four-dimensional Minkowski Levi-Civita normalization on `AlgebraSettings`,
  `contract_epsilon4_with_convention`, and `KksTrace::evaluate_with_epsilon_convention`.
  Linear-in-epsilon Dirac/Larin/KKS rules and Minkowski epsilon-pair contractions
  scale together while Euclidean and color epsilons keep `+det g`.
- The BMHV scheme of the gamma algebra, `GammaScheme::Bmhv(BmhvSpaces)`: barred
  (`mink(slice(d, 0, 4))`), hatted (`mink(slice(d, 4, dh))`) and full (`mink(d)`)
  Minkowski slots from `BmhvSpaces::bar_rep`, `hat_rep` and `full_rep`, canonical
  BMHV words, trace factorisation, embeddings of the subspaces through the
  projection `spenso::Π`, the barred Levi-Civita tensor,
  `BmhvSpaces::declare_four_dimensional`, `BmhvSpaces::physical_projection`, and
  `BmhvSpaces::embed_in_full_space`. Every gamma matrix of the scheme lives in
  `4 + dh` dimensions, so the evanescent tag `dh` does not depend on how a word is
  written. BMHV rewrites count toward the shared pass budget and honor the epsilon
  switch. Momentum embedding keeps scalar-function arguments and denominator powers
  scoped and reports a compact subspace vector in an unsupported tensor port.

== #link("https://github.com/alphal00p/spenso/compare/idenso-v0.2.4...idenso-v0.2.5")[0.2.5] - 2026-01-08

=== Fixed

- fix metric initialization and update to symbolica 1.2
- fix initialize to also load ETS

=== Other

- update linnet

== #link("https://github.com/alphal00p/spenso/compare/idenso-v0.2.3...idenso-v0.2.4")[0.2.4] - 2025-12-15

=== Fixed

- fix canonization in presence of duals
- fix gamma normalisation
- fix warnings
- fix `add_assign` with sparse tensors
- fix projp

=== Other

- Import initialize function
- Update symbolica to 1.1.0
- update linnet
- align to atom in argument of cof for Nc
- update linnet
- add readmes
- formatting and add ref for parametric
- update to 0.17 `pyo3_stub_gen`
- update linnet and make classattr to classmethods
- proper imports and feature flags for python
- move initialize to api
- Release spenso-macros 0.3
- update to symbolica 1.0
- update sympolica to 0.20
- Properly precontract scalars
- Add back pyo3-stub-gen-derive
- update to current dev symbolica and add pattern for pslash + m conjugate
- update to linnet 0.13.1
- working canonize (up to functions) and dirac adjoint
- spenso canonize buggy
- `robust_conj` but with lots of `gamma_0s`
- first try conj
- working pow execution with wrapping
- add function generic key

== #link("https://github.com/alphal00p/spenso/compare/idenso-v0.2.1...idenso-v0.2.2")[0.2.2] - 2025-08-18

=== Fixed

- fix cook indices
- fix clippy errors

=== Other

- update linnet to crates
- all tests pass
- Fix Multiple Heads Bug
- update linnet
- update linnet
- update linnet
- update parse problem and add spenso:: to all symbols
- make all symbols take spenso namespace
- operate directly on coefficient list
- remove expand

== #link("https://github.com/alphal00p/spenso/compare/idenso-v0.2.0...idenso-v0.2.1")[0.2.1] - 2025-07-15

=== Fixed

- fix gamma algebra again

=== Other

- update versions

== #link("https://github.com/alphal00p/spenso/compare/idenso-v0.1.0...idenso-v0.2.0")[0.2.0] - 2025-07-15

=== Fixed

- fix `wrap_indices`
- fix gamma algebra≈

=== Other

- allow arbitrary arguments for to dots
