#import "../../shared.typ": callout

#let counterterm-extraction = [
= Symbolic ultraviolet counterterms with the BMHV tag

The crate `feynkit-counterterm` extracts the local ultraviolet data of a diagram
symbolically, for renormalisation with a non-anticommuting gamma5 in the
Breitenlohner--Maison--'t Hooft--Veltman (BMHV) scheme. It depends on FeynKit,
Idenso and Spenso only. In Python the operation is
`FeynmanDiagram.extract_counterterm(...)`, which returns a `CountertermLaurent`.

== The chain

For the selected forest element (by default the whole one-loop graph):

+ the Taylor operator to the superficial degree of divergence, every propagator
  expanded around the auxiliary mass `M_UV` (FeynKit's `uv_expansion_of`; line
  masses are the particles' squared masses, including a declared
  `mass_squared`, see the model format page);
+ the tensor reduction first, on the integrand as generated: every occurrence of
  the loop momentum (slashes, barred and hatted components, scalar products of
  barred or hatted vectors) written through its full components and the
  embeddings `spenso::PiBar`, `spenso::PiHat` (`BmhvSpaces::embed_in_full_space`),
  and its monomials reduced in `d` dimensions by FeynKit's `TensorReducer`
  (`k^2` and `k.p` stay unsplit; no `d` is tagged);
+ the Dirac, colour and Levi-Civita algebra in Idenso's BMHV scheme, once: the
  embeddings close into barred and hatted metrics or zero, every Dirac matrix lives
  in `4 + dh` dimensions (a full pair left by the reduction in any Dirac word, with
  or without gamma5, is split into a barred and a hatted pair), and every closed
  hatted cycle gives `dh`;
+ the vacuum integrals `int (k^2)^a / (k^2 - M_UV^2)^b` in closed form, exact in
  `eps`, in the MS-bar measure `mu^(2 eps) int d^d k/(2 pi)^d` with
  `mu^2 -> mu^2 e^gamma_E/(4 pi)`: a rational function of `eps` times
  `egamma(eps) = e^(gamma_E eps) Gamma(1+eps)` and `(mu^2/M_UV^2)^eps`;
+ `dh -> -2 eta` and `d -> 4 - 2 eps` on scalar factors only (a factor that carries
  a representation, such as `mink(d, mu)` or the scalar product of two hatted
  vectors, is never rewritten), and the Laurent series in `eps`.

The symbols `d`, `dh`, `eps`, `eta` and the scale `mu` come from the model's
`regularization` block, or are given explicitly.

== The tag does not depend on how the integrand is written

The coefficient of every `eta^r eps^k` is the same for every writing of the
integrand that differs by the rotation of a trace, the order of factors, the names of
dummies, a loop momentum written as a slash, through explicit full components or in
the form a `d`-dimensional reduction gives (`kslash ... kslash` against
`k^2/d gamma^a ... gamma_a`), a hatted structure written as full minus barred (as the
split vertex rules of a version-2 model do), or gamma5 and projectors moved with the
BMHV anticommutation rules. This is the report's rule (reduce in `d`, then split; only
closed hatted cycles are tagged): a subgraph integrated first carries the tag it has
inside the complete graph. Splitting an external momentum (`p^2` against
`pbar^2 + phat^2`) changes the written form of the coefficients, not their tag. Not
covered: a slash pair inside a Dirac word against a bosonic `k^2` (the first is split,
the second never is, so they differ by the tagged `khat^2`). A word of full gammas without
gamma5 is split like every other Dirac word, so a vector-like fermion loop carries a tag
(`N1 != 0` at ghost number 0 for QED-like vertices) and a Dirac sub-word has the same tag
alone and inside a chiral word (checked in Idenso's BMHV tests against a Clifford oracle in
integer dimensions). The chiral families checked through the extraction are in its
integration test `tag_invariance.rs`; it has no vector-like family yet.

== Errors and limits

Every failure is a `CountertermError` in Python (an `ExtractionError` in Rust), never a
panic: a supplied numerator whose index slots cannot form a tensor network (an index
three times, or two upper colour indices) is refused before the algebra; dimension
symbols that are not the integrand's are named in full; a coupling value with a pole is
refused. So is an inner line that enters the integral and whose particle has another
denominator in the model file than `P^2 - M^2` with its mass, or no propagator: the line would be
calculated with `P^2 - M^2` whatever the file says. A line that the forest element cuts does not
enter, and a denominator enters only if the power of the line is not zero. A width in the file
passes and is not calculated. An inner line whose numerator in the file holds `Mass(id)`, `Width(id)`
or a momentum that names the end of the line is refused with every power, unless the request
supplies the numerator. Splitting full gamma matrices into barred and hatted parts costs `2^n` for `n`
of them in a word with gamma5 (measured on a trace of gamma5 and `n` full slashes: 0.04 s
at `n = 8`, 0.3 s at 10, about 3 s at 12, about a minute at 14, more than half an hour at
16), so a term with more than `max_split_gammas` (default 12; a contracted pair counts
once) full gamma matrices in a term with gamma5, a projector or a gamma of another space
raises an error instead of running without bound. A closed fermion loop of full gammas
alone (a trace, or separate gammas whose spinor indices close) is not split: Idenso evaluates
it with the trace kernel in `4 + dh` dimensions (a test of twelve matrices written both ways runs in
4 s in a debug build, against 63 s with the split). An open chain of full gammas alone is still
split and not counted by this guard. The count is per term, so it is conservative. Coupling names,
dimension symbols and index names are matched literally (a name ending in `_` is not a
wildcard).

== Order `l`

The request (`CountertermRequest` in Rust; keywords in Python) is that of an
order-`l` calculation: the total loop order, the forest element, counterterm
vertices of lower order with their Laurent couplings, the depth in `eps`
(default `l - L`). Loop order one is implemented; a higher order, insertions or a
multi-loop forest element raise a clear error (`CountertermError`). An
enumeration of forests, such as GammaLoop's spinneys and wood, passes each forest
element here and inserts the child results at the contracted vertex.

#callout("Colour convention of model files", [
The generator lowers the UFO colour structure `T(a, i, jb)` to
`t(coad(a), cof(i), dind(cof(jb)))`, which Idenso reads as the matrix element
`(T^a)_(i jb)`, row `i` the quark leg; standard UFO models give the textbook
colour factors this way (the non-abelian over the abelian one-loop quark-gluon
vertex graph is `-27` in Feynman gauge). A model file whose generators mean the
transposed matrices must write the structure constants as `f(a, c, b) = -f(a, b, c)`,
because transposed generators obey `[T^a, T^b] = -i f^(a b c) T^c`; `d` and
`Identity` are unchanged. The model writer of `hepkit_renorm` does this; numerators
are passed to the extraction unchanged.
])
]
