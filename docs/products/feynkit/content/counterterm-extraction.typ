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
  expanded around the auxiliary mass `M_UV` (FeynKit's `uv_expansion_of`; a
  mass that a version-2 model writes in a propagator denominator `P^2 - X` is
  used as `X`);
+ the Dirac, colour and Levi-Civita algebra in Idenso's BMHV scheme;
+ the barred and hatted loop momenta written through the full momentum and the
  embeddings `spenso::PiBar`, `spenso::PiHat`
  (`BmhvSpaces::embed_in_full_space`), the monomials of the loop momentum
  reduced in `d` dimensions by FeynKit's `TensorReducer`, and the scheme again:
  the embeddings close into barred and hatted metrics or zero, and every closed
  hatted cycle into `dh`;
+ the vacuum integrals `int (k^2)^a / (k^2 - M_UV^2)^b` in closed form, exact in
  `eps`, in the MS-bar measure `mu^(2 eps) int d^d k/(2 pi)^d` with
  `mu^2 -> mu^2 e^gamma_E/(4 pi)`: a rational function of `eps` times
  `egamma(eps) = e^(gamma_E eps) Gamma(1+eps)` and `(mu^2/M_UV^2)^eps`;
+ `dh -> -2 eta` and `d -> 4 - 2 eps` on scalar factors only (a factor that carries
  a representation, such as `mink(d, mu)` or the scalar product of two hatted
  vectors, is never rewritten), and the Laurent series in `eps`.

The symbols `d`, `dh`, `eps`, `eta` and the scale `mu` come from the model's
`regularization` block, or are given explicitly.

== The result

`CountertermLaurent` holds `T G = (i/(16 pi^2))^L sum c[r,k] eta^r eps^k` up to a
stated power of `eps`. Each coefficient is a tensor expression with the open
ports of the graph (external indices, spinor ends, colour indices, external
momenta `Q(edge, ...)`), barred, hatted and full objects included. The pole
operators are `k()` (`eta = eps` first, then the pole part), `k_f()` (pole part at
fixed `eta`, `eta` kept) and `k_eta()` (`k_f()` followed by `eta -> eps`). At one
loop `n0()` is the residue of the pole at `eta = 0` and `n1()` the coefficient of
`eta/eps`; `n1(projected=True)` applies the physical projection (hatted external
quantities set to zero, full ports four-dimensional). `poles_independent_of(M_UV)`
checks that the auxiliary mass cancels in the poles.

// docs-example: syntax
```python
from symbolica import S, E
from symbolica.community import hepkit as hep

model = hep.Model.phi4()
diagram = model.process(["phi", "phi"], ["phi", "phi"]).generate_diagrams(loops=1).diagrams[0]
# the evanescent toy integrand int qhat^2 / ((k^2 - m^2)(q^2 - m^2))
laurent = diagram.extract_counterterm(
    numerator=E("gammalooprs::Q(5,spenso::mink(toy::dh,toy::c))^2"),
    overall_factor=False,
    dimension=S("toy::d"), hat_dimension=S("toy::dh"),
    epsilon=S("toy::eps"), tag=S("toy::eta"),
)
n0, n1 = laurent.n0(), laurent.n1()   # qhat^2/3 and q^2/6 - m^2
assert laurent.poles_independent_of(E("feynkit_counterterm::mUV"))
```

== Order `l`

The request (`CountertermRequest` in Rust; keywords in Python) is that of an
order-`l` calculation: the total loop order, the forest element, counterterm
vertices of lower order with their Laurent couplings, the depth in `eps`
(default `l - L`). Loop order one is implemented; a higher order, insertions or a
multi-loop forest element raise a clear error (`CountertermError`). An
enumeration of forests, such as GammaLoop's spinneys and wood, passes each forest
element here and inserts the child results at the contracted vertex.

#callout("Colour lowering of generated diagrams", [
The generator lowers the UFO colour structure `T(a, i, jb)` to
`t(coad(a), cof(i), dind(cof(jb)))`, which Idenso's colour algebra reads with the
generators in the reverse order of the fermion line. Products of generators and
structure constants then have the wrong relative sign. Until the lowering or the
convention is aligned, reverse every fundamental colour line of the numerator
before the extraction (see the test support of `hepkit_renorm`).
])
]
