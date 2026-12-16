#import "../../shared.typ": release-note

#let changelog = [
= Version history

#release-note([
  This version of Idenso is 0.3.0, but the published changelog currently ends at 0.2.5. Release
  notes for 0.3.0 are not yet available, so the history below is incomplete for that version.
])

== Available history

The #link("version-history/idenso/")[rendered Idenso history] records the published history
through 0.2.5 and links to its canonical source.

When upgrading Idenso, pay particular attention to representation initialization, dummy-index
handling, canonicalization, and Dirac, metric, and color conventions. A rewrite change can alter
the shape or ordering of a symbolic result without changing the mathematical intent, so callers
that persist or compare printed expressions should verify their chosen canonical form.

== Changes after 0.2.5

The default Dirac scheme (`GammaScheme::FourDimensional`) no longer moves `gamma5` through
gammas of symbolic or unknown Lorentz dimension to cancel a pair in a trace; callers that want
the naive anticommuting pair behaviour can opt in with `GammaScheme::AnticommutingGamma5Pairs`
(Python: `gamma_scheme="anticommuting_gamma5_pairs"`).

Rust and Python also expose NDR, Larin and KKS. NDR extends anticommutation to open
lines. Larin supplies bare epsilon-based insertions, and KKS accepts a reading point
on an ordered loop. See “Choosing a gamma-five prescription” on the algebra page.
Minkowski Levi-Civita normalization is configurable via `EpsilonConvention` on
`AlgebraSettings` (Python: `epsilon_convention` on `simplify_algebra` and `kks_trace`),
supporting `"imaginary_minus"` (default), `"imaginary_plus"`, `"real_plus"`, and
`"real_minus"`.

The opt-in BMHV scheme of the gamma algebra (`GammaScheme::Bmhv`; Python:
`gamma_scheme="bmhv"`) splits Lorentz slots into barred (`mink(slice(d, 0, 4))`), hatted
(`mink(slice(d, 4, dh))`) and full (`mink(d)`) ones. The barred and hatted spaces are
coordinate slices of the full space, unlike a native `mink(4)` or `mink(dh)` (Python:
`Representation.mink(d).slice(0, 4)` and `.slice(4, dh)`). The scheme puts every gamma matrix
in the space of dimension `4 + dh`, also in a word of full gammas without gamma5, so no Dirac
word gives `d`:
`tr(gamma^a gamma^c gamma_a gamma_c)` is `-4 (2 + dh) (4 + dh)`, the value of the
`d`-dimensional `-4 d (d - 2)` at `dh = d - 4`, and a chain carries the same tag alone and
inside a larger word. A trace of full gammas alone, written at once or as separate gammas
whose spinor indices close, is evaluated by the trace kernel in dimension `4 + dh` without
splitting it. Printed forms in the BMHV scheme differ from the default scheme's for every
expression with a full gamma, also where the value does not: a free full index appears
through Spenso's projection `spenso::Π` onto the barred and hatted slices (Python:
`TensorExpression.proj`), a full slash as its barred and hatted parts. Callers that compare
canonical strings should compare values. See "The BMHV scheme" on the algebra page.

== Upgrade checklist

Re-run representative identities and verify initialization, dummy-index allocation,
canonicalization, and printed-expression expectations.

== Reproducibility record

For reproducible upgrades, record the Idenso version and enabled features with the calculation.
Do not assume that changes between 0.2.5 and 0.3.0 are fully represented in the available notes.
]
