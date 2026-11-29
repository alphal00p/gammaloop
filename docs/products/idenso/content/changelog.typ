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

The BMHV scheme (`GammaScheme::Bmhv`, Python `gamma_scheme="bmhv"`) puts every gamma matrix in
the space of dimension `4 + dh`, also in a word of full gammas without gamma5: such a word is
now split into barred and hatted gammas like every other word with a full gamma, before any
kernel evaluates it, so no Dirac word gives `d` (`tr(gamma^a gamma^c gamma_a gamma_c)` is
`-4 (2 + dh) (4 + dh)`, formerly `-4 d (d - 2)`; the value at `dh = d - 4` is unchanged). A
chain then carries the same tag alone and inside a larger word. A trace of full gammas alone,
written at once or as separate gammas whose spinor indices close, is evaluated without the
split by the trace kernel in dimension `4 + dh`. Printed forms change for every expression
with a full gamma in the BMHV scheme, also where the value does not: a free full index appears
through the embedding tensors `spenso::PiBar` and `spenso::PiHat`, a full slash as its barred
and hatted parts, and separate full gammas with spinor indices, also in words with gamma5,
are split before the algebra joins them. Callers that compare canonical strings should
compare values or regenerate their references.

== Upgrade checklist

Re-run representative identities and verify initialization, dummy-index allocation,
canonicalization, and printed-expression expectations.

== Reproducibility record

For reproducible upgrades, record the Idenso version and enabled features with the calculation.
Do not assume that changes between 0.2.5 and 0.3.0 are fully represented in the available notes.
]
