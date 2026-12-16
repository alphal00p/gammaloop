= Changelog

All notable changes to this project will be documented in this file.

The format is based on #link("https://keepachangelog.com/en/1.0.0/")[Keep a Changelog],
and this project adheres to #link("https://semver.org/spec/v2.0.0.html")[Semantic Versioning].

== Unreleased

- `TensorExpression.simplify_algebra` no longer cancels a pair of gamma5 in a
  trace across gammas of symbolic Lorentz dimension by default; such a trace
  stays unevaluated unless one arc between the two gamma5 holds four-dimensional
  gammas alone. The new keyword `gamma_scheme` selects the scheme:
  `"four_dimensional"` (default), `"anticommuting_gamma5_pairs"` (the naive
  anticommuting prescription for traces with an even number of gamma5),
  `"ndr"`, `"larin"`, `"kks"`, or
  `"bmhv"` (the BMHV scheme, paired with `bmhv_dimension`,
  `bmhv_hat_dimension`, and optional `bmhv_four_dimensional`). Other values
  raise `ValueError`.
- `TensorExpression.bmhv_physical_projection(dimension, hat_dimension)` returns
  the four-dimensional limit of a reduced BMHV result while preserving scalar
  evanescent tags.
- `TensorExpression.larin_axial_current(d)` and `TensorExpression.larin_pseudoscalar(d)`
  construct the two bare Larin insertions. `kks_trace(spin, *factors, reading_point=i)`
  evaluates an ordered fermion loop starting at the given matrix.
- `epsilon_convention` on `TensorExpression.simplify_algebra` (when `gamma=True` or
  `epsilon=True`) and `kks_trace` selects the Minkowski Levi-Civita normalization:
  `"imaginary_minus"` (default, FORM `eps^{0123} = -i`), `"imaginary_plus"` (`+i`),
  `"real_plus"` (`+1`, Peskin–Schroeder / FeynCalc), or `"real_minus"` (`-1`,
  Bjorken–Drell / UFO).

- MathML output loads the full STIX Two Math font from a pinned CDN URL when
  it is not installed locally. Expressions share the font download and contain
  no embedded font bytes.
- `symbolica.community.tensor.load_math_font()` returns a style element with
  the bundled font for offline notebooks and standalone HTML exports. Display
  it once before expressions in the same HTML document:

  ```python
  from IPython.display import HTML, display
  from symbolica.community import tensor as spenso

  display(HTML(spenso.load_math_font()))
  ```

  Keep this setup output when saving a notebook. Isolated output frames require
  their own setup; normal online output needs no setup cell.

- `TensorNetwork.trace` and `set_port_indices` raise `ValueError` when the two
  ports they would contract both lie below the same power or function: the
  network cannot express that contraction without materializing the
  operation. A port whose partner lies outside the power or function is
  contracted with the operation's result.
- `TensorNetwork(expression)` admits a plain expression with compact,
  index-free ports, such as `A(euc(2), euc(2))**3`, as `TensorExpression`
  does: it has the same axes and components, or the same `ValueError`.
  Previously the network kept it as an opaque rank-0 scalar.
- `Tensor.to_numpy()` accepts finite numeric Expression literals, including
  exact results of contracting numeric data. Other Expressions, such as `𝜋`,
  still raise `TypeError` without being evaluated; literals outside the
  float64 range raise `ValueError`.

== #link("https://github.com/alphal00p/spenso/compare/spynso3-v0.1.1...spynso3-v0.1.2")[0.1.2] - 2026-01-14

=== Other

- update versions

== #link("https://github.com/alphal00p/spenso/compare/spynso3-v0.1.0...spynso3-v0.1.1")[0.1.1] - 2025-12-15

=== Fixed

- fix sum normalization in network parsing
- fix warnings
- fix `add_assign` with sparse tensors
- fix projp
- fix param docs and iter return type
- fix `pyo3_stubs`

=== Other

- Update implementation to pyo3-stub-gen 0.17
- Update symbolica to 1.1.0
- update linnet
- add readmes
- update to 0.17 `pyo3_stub_gen`
- update linnet and make classattr to classmethods
- move initialize to api
- Release spenso-macros 0.3
- update to symbolica 1.0
- update sympolica to 0.20
- Properly precontract scalars
- Add back pyo3-stub-gen-derive
- update to current dev symbolica and add pattern for pslash + m conjugate
- first try conj
- update python api
- add function generic key
- again
- return any because python is dumb
- update `__iter__` method
- use numpy doc format
- add overloaded pyi stub gen
