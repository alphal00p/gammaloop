= Changelog

All notable changes to this project will be documented in this file.

The format is based on #link("https://keepachangelog.com/en/1.0.0/")[Keep a Changelog],
and this project adheres to #link("https://semver.org/spec/v2.0.0.html")[Semantic Versioning].

== Unreleased

- `NetworkGraph::hedge_slots` gives the slot that each half-edge of a network owns. An edge
  stores one slot, the one of its source: the sink of a contraction owns the dual slot, while
  an operand of a sum or an even power shares the slot of the input it is joined to.
  `NetworkGraph::slot_inputs` lists these inputs.
- The built-in index palettes hold more letters before the first subscript:
  `mink` and `lor` cycle through `μ, ν, ρ, σ, λ, τ, κ, ω`, `euc` and `cof` through
  `i, j, k, l, m, n, r, s`, `cos` through `I, J, K, L, M, N, R, S`, and `bis` and
  `coad` through `a, b, c, d, e, f`. `spf` keeps `α, β, γ, δ`. Every length stays
  coprime to the five lanes of generated graph indices.
- `network::tags::structured::structured_print` describes tensors, metrics, gamma
  matrices, dot products, chains and traces as Symbolica print templates for plain
  text, LaTeX, Typst and MathML. Symbolica renders, groups and pages the original
  arguments.
  Tensors with more than about 500 indices become calls of their head. An index
  order or alias that does not fit one template is reported by Symbolica's strict
  printing instead of being dropped.
- A template registered as `print = PrintFragment` in `symbol!` owns the display of its
  symbol in tensor notation, as a custom printer does. Slashes, chains and tensor
  ports keep that display for a supplied vector, for example its arrow. A dot product
  of such a vector is shown as a call, since the display may include the vector's port. Complete MathML exports keep every term of the template's arguments.
- Tensor notation is Symbolica's scoped printer and asks for
  `PrinterOrder::RegisteredFirst`. A print callback or template that a tensor symbol
  registers is called once per displayed call and owns its display. When it returns
  `None`, or a layout that Symbolica rejects, the tensor keeps its ordinary notation.
  `MathMlPage::check_prints` reports a rejected layout. The registration alone does not
  change dots, slashes, chains and tensor ports, where only `Notation::custom_print` or a
  template makes the display of a supplied vector its own.
- `structured::scoped_options` prepares print options for tensor notation, and
  `structured::unscoped_options` restores them for a label that is printed on its own. A
  callback that formats an argument to text by itself passes it the restored options.
- On an interactive MathML page, a tensor with reordered arguments that exceeds
  Symbolica's limits becomes a call with the arguments in the requested order, or a part
  of them with the number that follows. Symbolica pages all other tensors itself.
- `index_display_fragment` shows an index label that has no template, such as a
  matrix, as its validated source in the current output.
- `network::tags::roles` names the notation around an expression: `TRACE`, `CHAIN`, `DOT`,
  `SLASH` and `BRAKET`, for example `spenso::trace`. A print callback of any symbol in it
  can react through `PrintContext::custom_role` and `PrintContext::has_role`.
- The `tensor_display` wrapper is removed.
- The printers use Symbolica's `RenderOptions` and `PrintContext` instead of
  `PrintOptions` and `PrintState`. `tensor_print` takes `(atom, context)`, so write
  `print = tags::tensor_print` in `symbol!`. The `structured` and
  `mathml` functions and `PrintSettingsExt` take `&RenderOptions`, and `mathml::render`,
  `mathml::expression` and `tensor_custom_print` take the `PrintRole` of the atom.
  `SpensoPrintSettings::print_mode` replaces the conversion into a map.
- `tensor_print` returns a `PrintOutput` layout instead of text and is registered with
  `with_print_output`. Generic tensors and vectors, the metric, dot products, chains,
  traces and ordered products all print through it, so Typst uses plain scripts such as
  `T^("mu")` instead of `attach` columns with hidden copies.
- `prepare_tensor_print` is removed. Print an imported expression, whose tensors have
  no callbacks, with `Render::new(options).with_print(tags::tensor_print).format(&atom)`.
  `spenso_print_scripted_indexed!` and `mathml::scalar_label` are removed as well; use
  `tensor_print` and `mathml::scalar_label_fragment`.
- `HeadSource` and `index_argument` help symbols with their own notation to match it.
  Symbolica colors the heads through `PrintFragment::as_head`.
- A slashed momentum prints as `slashed(p)` in plain text. LaTeX keeps `\cancel{p}` and
  Typst keeps `cancel(p)`.
- `network::tags::mathml` renders through `structured_print` and Symbolica. Slashes use
  Symbolica's slashed accent, indices and factors use its spacing, powers and products of
  a dot product are parenthesized, and a mixed metric is shown as `δ`. The options
  `spenso.index_gap` and `spenso.factor_gap` are still checked but have no effect.
  `expression` accepts at most 64 nested levels, the limit of Symbolica's export.
- Gamma matrices show their Lorentz index before the spinor indices. The heads of
  `gamma`, `gamma0`, `gamma5`, `projp`, `projm`, `t` and `f` are colored in the terminal
  when Symbolica's color options allow it.
- A scalar label imported with `set_scalar_label` no longer hides a template that the
  symbol registers with Symbolica.
- `tensor_symbol!` and `vector_symbol!` accept a `PrintFragment` template or a
  string for `print`, as `symbolica::symbol!` does. A trailing comma is allowed.
- `shadowing::ORDERED` (`spenso::ordered`), `shadowing::trace_ordered`, and
  `shadowing::is_ordered_trace` represent non-cyclic ordered traces
  `trace(rep, ordered(factors...))` whose reading cut survives canonicalization
  and renders with a leading cut bar `Tr(| ...)`.

=== Fixed

- Contracting one index between a sparse and a dense tensor read the metric sign
  of a wrong coordinate after the first stored entry. Representations with an
  inline metric now use the coordinate of each entry.

== #link("https://github.com/alphal00p/spenso/compare/spenso-v0.5.5...spenso-v0.5.6")[0.5.6] - 2026-01-08

=== Fixed

- fix `python_stub_gen` feature
- fix metric initialization and update to symbolica 1.2

=== Other

- update linnet

== #link("https://github.com/alphal00p/spenso/compare/spenso-v0.5.4...spenso-v0.5.5")[0.5.5] - 2025-12-15

=== Fixed

- fix canonization in presence of duals
- fix sum normalization in network parsing
- fix warnings
- fix overflowing slot order
- fix `add_assign` with sparse tensors

=== Other

- Update symbolica to 1.1.0
- update linnet
- add depth to parser, to stop at first mul
- remove more prints
- remove prints
- update linnet
- add readmes
- formatting and add ref for parametric
- update to 0.17 `pyo3_stub_gen`
- update linnet and make classattr to classmethods
- Release spenso-macros 0.3
- update to symbolica 1.0
- update sympolica to 0.20
- Properly precontract scalars
- Add back pyo3-stub-gen-derive
- Updated spenso with minor canonical string update for symbolica f2eb0c1ddcc61c342f2ff9616c2d129141d433dc
- Refactor coefficient conversions to support generic float types
- update to current dev symbolica and add pattern for pslash + m conjugate
- update to linnet 0.13.1
- working canonize (up to functions) and dirac adjoint
- spenso canonize buggy
- `robust_conj` but with lots of `gamma_0s`
- first try conj
- update python api
- working pow and fun execution
- working pow execution with wrapping
- support for executing pow and functions on tensors
- implement function library trait
- add function generic key

== #link("https://github.com/alphal00p/spenso/compare/spenso-v0.5.2...spenso-v0.5.3")[0.5.3] - 2025-08-18

=== Other

- update linnet to crates
- all tests pass
- Fix Multiple Heads Bug
- implement ExportNumber for spenso::Complex
- to Atom for ExpandedIndex
- remove printouts
- update linnet
- update linnet
- update linnet
- add infinite loop error test
- update parse problem and add spenso:: to all symbols
- remove expand

== #link("https://github.com/alphal00p/spenso/compare/spenso-v0.5.1...spenso-v0.5.2")[0.5.2] - 2025-07-15

=== Other

- remove printout

== #link("https://github.com/alphal00p/spenso/compare/spenso-v0.5.0...spenso-v0.5.1")[0.5.1] - 2025-07-15

=== Fixed

- fix gamma algebra

=== Other

- allow arbitrary arguments for to dots
