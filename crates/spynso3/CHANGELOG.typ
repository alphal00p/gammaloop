= Changelog

All notable changes to this project will be documented in this file.

The format is based on #link("https://keepachangelog.com/en/1.0.0/")[Keep a Changelog],
and this project adheres to #link("https://semver.org/spec/v2.0.0.html")[Semantic Versioning].

== Unreleased

- `TensorNetwork.render`, `to_html` and `to_linnest` accept `settings`, a `DisplaySettings` for
  the nodes and tensor-index edges, and `show_half_edge_index` for the half-edge IDs `h_k`.
  Without them, a graph looks as before.
- Hovering a node, edge or half-edge of a `TensorNetwork` graph shows a compact card, and
  clicking pins it with the full details. A slot half-edge shows the index, representation,
  dimension, duality and metric of its own slot with its tensor, side and slot position, and
  once pinned the exact slot. The `Slots` and dimensions of a node follow the slot
  positions of its tensor, and a contracted slot of a representation with a dual shows the
  variant the tensor owns.
- `index_style="graph"` shows a half-edge by its number alone, as in `μ_4` for
  `hedge(4, 1)` and `μ_(4.2)` for `hedge(4, 2)`. Edges and vertices keep their
  prefix, as in `μ_(e2)` and `μ_(v2)`, and a one-argument `hedge(4)` reads
  `μ_(h(4))`. Dual color indices stay unbarred, as in `i_0`.
- `TensorExpression.collect_dummies()` merges summands which are equal up to
  renaming their dummy indices, keeping the written labels of directly matched
  summands. Use `canonize()` for labels which must agree across expressions.
- `TensorName(..., print=...)` and `TensorName.vector(..., print=...)` accept a
  `symbolica.Print` template for the complete tensor display in plain text,
  LaTeX, Typst and MathML. A `print` callable may return a `Print` template
  as well as a string.
- A `print` callable of a tensor name may take `(expression, ctx)`, like any Symbolica
  printer. `ctx.has_role("spenso::trace")` and `ctx.custom_role` tell whether it is shown
  in a trace, chain, dot product, slash or bra-ket (`spenso::chain`, `spenso::dot`,
  `spenso::slash`, `spenso::braket`). Callables with keyword settings still work.
- A `print` callable of a tensor name runs once for each displayed call in a
  complete export and on a notebook page, also when it declines, returns long
  markup or a template that selects a missing argument. Such a template shows the
  ordinary notation, and so does a returned string without any MathML markup. On a
  notebook page, a callable result or a static `Print` template beyond
  Symbolica's limit of 4096 bytes of MathML gives way to the ordinary notation as well,
  while `to_html()` keeps it complete.
- A notebook page shows a tensor whose index labels do not fit with its arguments
  in logical order, also after `permute_axes`. Beyond 128 reordered arguments the
  page states how many follow instead of falling back to the stored order.
- `index_style="alphabet"` derives the letter of a graph index from its kind and
  number instead of the other indices on display. `hedge(2, 1)`, `edge(2, 1)`,
  `vertex(2, 1)` and `hedge(2, 2)` ordinarily have distinct labels that are the same in
  every expression. A label shifts when an explicit index in the same expression uses
  it. Very large numbers, custom index heads and custom palettes with little room can
  give equal labels in separate expressions. Generated contraction dummies take the
  first labels that the other indices of each expression leave free.
- Index labels with matrices, vectors, cases or braces keep their notation in
  every output format instead of showing an internal index name.
- Tensors use Symbolica's structured layout in every output format. Gamma
  matrices show their Lorentz index first, as in `γ^(μ,a,b)`, scalar products
  keep their parentheses below products and powers. LaTeX writes slashed momenta
  with `\cancel` and plain text writes `slashed(p)`. `index_gap` and `factor_gap` no
  longer affect tensor notation in HTML.
- Plain text, LaTeX and Typst output never contains terminal color codes. Neither
  do `str()` and `repr()` of representations, slots and tensor names, nor the
  descriptions of open axes in MathML.
- `TensorExpression.simplify_algebra` no longer cancels a pair of gamma5 in a
  trace across gammas of symbolic Lorentz dimension by default; such a trace
  stays unevaluated unless one arc between the two gamma5 holds four-dimensional
  gammas alone. The new keyword `gamma_scheme` selects the scheme:
  `"four_dimensional"` (default), `"anticommuting_gamma5_pairs"` (the naive
  anticommuting prescription for traces with an even number of gamma5),
  `"ndr"`, `"larin"`, `"kks"`, or
  `"bmhv"` (the BMHV scheme, paired with `bmhv_dimension`,
  `bmhv_hat_dimension`, and optional `bmhv_four_dimensional`). Other values
  raise `ValueError`. With `full = Representation.mink(d)`, the scheme's barred
  and hatted slots are `full.slice(0, 4)` and `full.slice(4, dh)`; a native
  `Representation.mink(4)` or `Representation.mink(dh)` is not part of it.
- `TensorExpression.bmhv_physical_projection(dimension, hat_dimension)` returns
  the four-dimensional limit of a reduced BMHV result while preserving scalar
  evanescent tags. Its full and barred slots become `Representation.mink(4)`.
- `Representation.slice(offset, length)` returns the orthogonal coordinate
  subspace `spenso::slice(root, offset, length)`, which keeps its provenance:
  `Representation.mink(d).slice(0, 4)` differs from `Representation.mink(4)`.
  Nested slices compose onto the root; concrete bounds outside the space raise
  `ValueError`. `TensorExpression.shape` reports a slice's length.
- `TensorExpression.proj(rep, other)`, `Representation.proj(i, target, j)` and
  `TensorPattern.proj(rep_pattern, i, target_pattern, j)` construct the
  projection `spenso::Π` between subspaces of one space, named by
  `TensorName.proj()`; equal spaces give the metric and disjoint ones zero.
  Ports that are not slices of one representation space, or same-variance
  ports of a dualizable space, raise `ValueError`.
- Dimension arguments accept any Expression that Spenso reads as a dimension,
  including composite dimensions such as `nc**2 - 1` and slices; other
  Expressions raise `ValueError` instead of `TypeError`.
- `TensorExpression.larin_axial_current(d)` and `TensorExpression.larin_pseudoscalar(d)`
  construct the two bare Larin insertions. `trace(spin, *factors, cyclic=False, reading_point=i)`
  and `TensorExpression.trace(cyclic=False, reading_point=i)` emit a non-cyclic
  ordered trace (`spenso::ordered`) that preserves its reading point through
  symbolic composition and evaluates under `simplify_algebra(gamma_scheme="kks")`.
- `epsilon_convention` on `TensorExpression.simplify_algebra` (when `gamma=True` or
  `epsilon=True`) selects the Minkowski Levi-Civita normalization:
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
