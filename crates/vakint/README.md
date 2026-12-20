# Vakint

Vakint matches, canonicalizes, tensor-reduces, and evaluates single-scale vacuum integrals for
high-energy physics. It combines Symbolica expression handling with the FORM-independent RustRed
reduction, analytic FORM-backed methods and numerical pySecDec evaluation.

By default Vakint evaluates with RustRed, which needs neither FORM nor pySecDec. The default
evaluation order (`EvaluationOrder::available`) keeps AlphaLoop, MATAD and FMFT after RustRed when
FORM is usable, followed by pySecDec when it can be imported. Explicitly requested FORM-based
backends report a missing FORM installation.

Use the canonical Typst documentation for maintained workflows:

- [overview and backend boundaries](https://alphal00p.github.io/gammaloop/products/vakint/latest/)
- [matching-only tutorial](https://alphal00p.github.io/gammaloop/products/vakint/latest/tutorial/)
- [staged evaluation, numerical substitution, result interpretation, and citations](https://alphal00p.github.io/gammaloop/products/vakint/latest/guides/evaluation/)
- [Rust and Python interfaces](https://alphal00p.github.io/gammaloop/products/vakint/latest/reference/interfaces/)

The crate also contains source examples under [`examples/`](examples/); check them against the
versioned API reference before adapting them. Vakint is exposed to Python through
`symbolica.community.hepkit.vakint` when that community module is included in the installed Symbolica
assembly, not as an independent Python distribution.

The optional `feynkit-ingress` feature exposes the native
`VakintExpression::from_diagram` constructor and `DiagramIntegralOptions`.
It consumes FeynKit's graph, integral family and existing momentum routing,
with native Symbolica scalar products and simultaneous parameter substitutions.
The community-module feature enables this automatically and exports the same
operation as `integral_from_diagram`; no Python-side graph or algebra adapter is
involved. Neither entry point rematches the graph or changes evaluation defaults.

RustRed's one- to three-loop programs and master coefficients are shipped with the crate
(`data/rustred/vacuum`) and are available offline. Four-loop data live in
[vakint-external-data](https://github.com/alphal00p/vakint-external-data); Vakint downloads
nothing. `Vakint::load_external_data(path, 4)` validates and loads a local checkout, and loading a
maximum loop count installs every lower loop count as well. A RustRed entry of the evaluation
order whose four- or five-loop data is not loaded yields to the next supporting backend.

Five-loop massive vacuum integrals of the registered five-loop topologies are reduced with a
RustRed saved application that the caller supplies: `Vakint::with_rustred_application(settings,
path)` loads it and records it in `VakintSettings::rustred_artifact_path`. Their master
coefficients come from the five-loop external data (`Vakint::load_external_data(path, 5)`).
Neither is shipped or downloaded. `rustred_product_limits` bounds the reduction of lower-loop
factor products and `rustred_momentum_match_limits` the search for an admitted five-loop
momentum routing.

RustRed's master mode (`RustRedMasterMode`) retains the masters, expands them symbolically, or
substitutes their numerical values (the default). Evaluation refuses a result that needs master
orders beyond the available Laurent depth, and numerical evaluation names unresolved masters in its
error. A coefficient known to fewer digits than requested is returned with a warning
(`NumericalEvaluationResult::warnings`).

`VakintSettings::n_cores` sets every worker count of one call. It defaults to the cores available
to the process, at most ten, and to one without a Symbolica license; with `n_cores = 1` every
computation runs on the calling thread. `VakintSettings::ordered_weight_arithmetic` selects the
frontier weight arithmetic of RustRed's ordered scheduler (`modular_polynomial` by default,
`modular_sampled` or `exact`), and `VakintSettings::ordered_cache` controls the Ordered step
cache, which records each checked reduction step once and replays it exactly. Neither setting
changes a result.

Symbolica has its own license terms; licensed Symbolica execution uses `SYMBOLICA_LICENSE` in the
environment. FORM, MATAD, FMFT, and pySecDec are required only by the selected evaluation path;
matching can use an empty evaluation order. Contributor policy is in
[`CONTRIBUTING.typ`](../../CONTRIBUTING.typ).

## Testing

From the repository root, `just test vakint` runs the Vakint tests; it loads `SYMBOLICA_LICENSE`
and stages the packaged assets in `SYMBOLICA_DATA_DIRECTORY`, which a bare
`cargo nextest run -p vakint` needs in its environment. The comparisons with the FORM-based
backends need FORM on `PATH`. Tests that need the four-loop external data are ignored by default;
they read the local vakint-external-data checkout named by `VAKINT_TEST_EXTERNAL_DATA`. pySecDec
comparisons run only with `RUN_PYSECDEC_TESTS=1`. Each `#[ignore]` reason says what the test needs.
