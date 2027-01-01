#import "../../shared.typ": callout, developer-link, product-link

#let algebra = [
= Syntax, indices, and algebra passes

Idenso consumes the Symbolica function form emitted for Spenso structures. Function heads carry
representation meaning and their arguments carry abstract indices or tensor data. Import the
Spenso community module before parsing so Symbolica attributes, Spenso tags, and dual
representations are registered in one deterministic order.

== Indices and cooking

Free indices describe the result; repeated compatible indices describe contractions. Before
combining independently built expressions, wrap or rename dummy-index namespaces so equal
printed names do not create accidental contractions. Cooking temporarily replaces selected
index payloads or function subexpressions with compact symbols. Rust `CookSettings::uncook`
restores reversible encodings. Python uses `intern="indices"` for reversible index encoding or
`intern="flattened"` for readable index names when constructing or indexing a tensor.
The default `intern=None` leaves indices unchanged; neither mode hides tensor heads.

Cooking changes what downstream matchers can see. Retain the original expression when a later
identity needs the hidden function head or index payload. Typed dummy scoping below does not
hide those tensor structures.

== Keep independent dummy namespaces independent

Two factors may legitimately print the same local dummy name before they are multiplied. Wrap
each factor with a distinct header first, while leaving its external indices untouched:

// docs-example: compile idenso-dummy-namespaces
```python
import symbolica as sp
from symbolica.community.tensor import (
    Representation,
    TensorExpression,
    TensorName,
)

rep = Representation.euc(3)
mu = rep("mu")
nu = rep("nu")
rho = rep("rho")
g = TensorExpression.g(rep)
p = TensorName.vector("p")
q = TensorName.vector("q")

left = TensorExpression(g(mu, nu).to_expression() * p(mu).to_expression())
right = TensorExpression(g(mu, rho).to_expression() * q(mu).to_expression())
safe_product = (
    left.wrap_indices(sp.S("lhs"), dummies_only=True)
    * right.wrap_indices(sp.S("rhs"), dummies_only=True)
)

assert len(safe_product.list_dangling()) == 2
assert (
    safe_product.contract(rank_one=False).to_expression()
    == p(nu).to_expression() * q(rho).to_expression()
)
```

The stable invariant is two free indices, `nu` and `rho`; the two occurrences of local `mu`
belong to separate contractions after wrapping. `wrap_indices(..., dummies_only=True)`
returns a typed tensor with scoped dummy indices and the original external ports. Its default
scopes every explicit index; unresolved ports remain unresolved in either mode. No cooking
roundtrip is required. The generated
#link("reference/python/spynso3/TensorExpression/#exports-tensorexpression-wrap-indices-method")[`wrap_indices` reference]
records the signature; the shared Rust `SymbolicTensor` owns the transformation.

#callout("Interpret index failures before simplifying", [
  More or fewer than two dangling indices means a name collided or a slot's representation or
  duality differs from the intended one. An unchanged plain Symbolica function means it was not
  constructed through Spenso tensor names/representations, or the Spenso module was imported
  only after parsing.
  Correct those structural issues before metric, Dirac, or color simplification.
])

Bracketed products with explicit indices participate directly in metric, Dirac,
epsilon, and color simplification. The rules see contractions across the bracket's
arguments; scalar results and zero lose their wrappers. Unresolved contracted
products retain a bracket when needed to keep powers and denominators atomic.
This normalization preserves unrelated scalar sums and their factorization.

== Metric and epsilon operations

Metric contraction raises, lowers, or identifies compatible Lorentz indices according to the
registered representation. Epsilon identities depend on dimension, ordering, and sign
conventions; expand them only when the next pass benefits from the larger expression. Keep
Minkowski expansion selective to avoid distributing unrelated scalar factors. By default,
four-dimensional Minkowski `spenso::epsilon` uses FORM's imaginary normalization
($epsilon^(0123) = -i$, $op("Tr")[gamma_5 gamma^mu gamma^nu gamma^rho gamma^sigma] = +4 epsilon^(mu nu rho sigma)$,
$epsilon epsilon = +det g$). Select `EpsilonConvention` on `AlgebraSettings` (Python:
`epsilon_convention="imaginary_minus" | "imaginary_plus" | "real_plus" | "real_minus"`) to switch
consistently between imaginary ($plus.minus i$, $+det g$) and real ($plus.minus 1$, $-det g$)
Minkowski conventions while keeping Euclidean and colour epsilons at $+det g$.

== Dirac and color algebra

Dirac passes simplify gamma chains, traces, slashes, and spinor-compatible contractions. Color
passes handle fundamental/adjoint deltas, generators, structure constants, and registered
group parameters. Select the required families explicitly with `simplify_algebra(gamma=True, color=True, epsilon=True)`; the shared planner chooses
their order and revisits only affected domains. Inspect intermediate output when comparing
conventions, without prescribing a global pass pipeline.

For explicit color generators, `dirac_adjoint` exchanges
fundamental and antifundamental slots and transposes the generator ports. This
uses the Hermiticity of the SU(N) generators. Scalar representation labels in
Casimir and index invariants are preserved. Real momenta and couplings still
need explicit assumptions or substitutions for unevaluated conjugations.

Compact fundamental chains and ordered traces of these Hermitian generators
use the same conjugation: reverse the generator sequence and, for open chains,
exchange and dualize the endpoints. Color simplification with
`simplify_algebra(color=True, color_evaluate_traces=False, color_expand_fierz=False)`
collects explicit generator words while retaining compact chains and traces;
this commutes with conjugating an explicit SU(3) network. If both operands
remain explicit, scope their internal dummies before multiplying a word by
its adjoint, as above. A trace of three generators is not assumed real. The
existing trace builder retains cyclic normalization. Symmetric, antisymmetric
and cyclic groups are traversed recursively, keeping the projectors compact.
Reversing an antisymmetric group
produces its permutation sign through Spenso's existing normalization. Numeric
coefficients and scalar symbols, including their sums and products, are
conjugated within groups.
For three generators, the symmetric trace is real and the antisymmetric trace
is purely imaginary. These rules recognize generator words; they do not assign
Hermiticity to arbitrary matrix-valued functions.

Color simplification contracts metrics inside collected chains and traces before
applying trace identities. A symmetric trace through degree four with a repeated
adjoint pair is expanded using Spenso's normalized projector and reduced by the
existing Casimir rules. Open symmetric invariants and higher-degree projectors
remain symbolic; this does not claim a general higher-rank invariant reduction.

#callout("Canonical does not mean physically equivalent by itself", [
  Canonical ordering makes structurally equivalent expressions comparable under the registered
  rules. On-shell relations, gauge choices, dimension-specific identities, and model parameter
  substitutions must still be requested explicitly.
])

=== Choosing a gamma-five prescription

The default `four_dimensional` rules require evidence that a four-dimensional identity
applies. The following prescriptions are explicit choices for dimensionally continued words.
In Rust, select a `GammaScheme` with `GammaSimplifySettings::with_scheme`. Python accepts
the same choice through the `gamma_scheme` argument of `simplify_algebra`.
The examples use four-component spinors with `tr(1) = 4`; `d` is the Lorentz dimension.

- `anticommuting_gamma5_pairs` permits cancellation of gamma-five pairs in even traces.
- `ndr` treats gamma five as anticommuting with ordinary gamma matrices in the full Lorentz
  dimension. For example, an open `gamma5 gamma(mu) gamma5` becomes `-gamma(mu)`.
  A dimensionally ambiguous trace with one remaining gamma five stays available to its caller.
- `larin` expresses bare pseudoscalar and axial-current insertions with epsilon tensors and
  antisymmetrized products of four and three gammas, respectively. The symmetrized axial
  current has its own insertion: choosing it at the vertex preserves information lost when
  matrices from different vertices become one word. In a renormalized calculation the caller
  must supply the finite current renormalization appropriate to the singlet or non-singlet
  observable. #link("https://arxiv.org/abs/hep-ph/9302240")[Larin, equations 2–4.]
- `kks` uses an anticommuting gamma five and an ordered trace functional. Supply the ordered
  factors of the closed fermion line and the reading point before constructing a cyclic trace.
  An already-cyclic word carries no distinguished first vertex. The caller selects admissible
  reading points using the diagram and its divergent subgraphs and performs any required
  average. This distinction also matters for a cyclic word containing chiral projectors:
  their expansion can involve odd axial terms with different readings. Supply the original
  ordered factors to evaluate such a loop. #link("https://arxiv.org/abs/hep-ph/9401354")[Kreimer, section 2 and appendix A.]
- `bmhv` splits the Dirac algebra into physical and evanescent Lorentz subspaces, as detailed
  below.

In Idenso's epsilon normalization, the bare Larin pseudoscalar `P` contains
`epsilon(a,b,c,e) gamma(a) gamma(b) gamma(c) gamma(e) / 24`. Contracting two
such operators gives `tr(P P) = d (d-1) (d-2) (d-3) / 6`. The value is four
at `d=4`; replacing the two insertions by the identity before doing the
dimensional algebra would lose the evanescent terms. A raw `gamma(mu) gamma5`
retains its written product; use `larin_axial_current(d)` for the
symmetrized axial vertex. With three or more epsilons, retain
`epsilon=False` until any required pairing between axial insertions and
external projectors has been specified. The simplifier has no graph-level
record of their origin.

For example, let `T` be the KKS reading of
`[gamma5, gamma(p), gamma(q), gamma(r), gamma(s)]` starting at position zero.
Insert an adjacent contracted pair immediately after gamma five to form
`[gamma5, gamma(a), gamma(a), gamma(p), gamma(q), gamma(r), gamma(s)]`.
Reading this word from position zero gives `d T`. Reading it from the second
gamma of the contracted pair (position two) gives `(8 - d) T`. Both yield
`4 T` in four dimensions. Distinct results in symbolic dimension are the reason
the reading point must be supplied before cyclic trace construction.

=== The BMHV scheme

Gamma-five rules of the default scheme need gammas of dimension four; the simplifier does
not choose a dimensional-regularization prescription for gamma five by itself. The opt-in
scheme of Breitenlohner, Maison, 't Hooft and Veltman is selected in Rust with
`GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(BmhvSpaces::new(d, dh)?))`
and in Python with
`simplify_algebra(gamma_scheme="bmhv", bmhv_dimension=d, bmhv_hat_dimension=dh)`;
the default, `GammaScheme::FourDimensional`, is the algebra described above. The BMHV
subspaces are coordinate slices of the full space, with `dh = d - 4`: `mink(slice(d, 0, 4))`
slots are barred, `mink(slice(d, 4, dh))` hatted and `mink(d)` full (Rust:
`BmhvSpaces::bar_rep`, `hat_rep` and `full_rep`; Python: `Representation.mink(d).slice(0, 4)`
and `Representation.mink(d).slice(4, dh)`). A slice keeps its provenance: a native `mink(4)` or
`mink(dh)` has the same number of coordinates but is not a subspace of `mink(d)` and is not
part of the scheme.
`BmhvSpaces::declare_four_dimensional` (Python: `bmhv_four_dimensional=[...]`) declares
rank-one vectors without hatted part, such as the external momenta of physical legs.

Gamma five anticommutes with barred and commutes with hatted gammas, barred and hatted gammas
anticommute without a metric term, and the Levi-Civita tensor lives on the barred subspace.
Every gamma lives in the space of dimension `4 + dh`, also without gamma five, so no Dirac
word gives `d`. The words that need the scheme are rewritten: a word with a full gamma, a word
mixing spaces, or a word with gamma five or a projector and a hatted gamma; words of barred
gammas alone, or of hatted gammas alone without gamma five, keep the algebra of their space.
Every full gamma of such a word is split (none is contracted in `d`; this step also runs
before every round of the algebra, so a trace closed from open chains is split too; a trace
of full gammas alone, written at once or as separate gammas whose spinor indices close, is
instead evaluated by the trace kernel in dimension `4 + dh`, with the barred and hatted
parts of the full metric for two free full indices): a contracted pair into a barred and a
hatted pair, a slash into its barred and hatted parts, a free full index through Spenso's
projection between subspaces, `spenso::Π(mink(d,mu), mink(slice(d,0,4),x))` for the barred
part and `spenso::Π(mink(d,mu), mink(slice(d,4,dh),y))` for the hatted one (Python:
`TensorExpression.proj`). `Π` is the identity on the coordinates two slices share: two
projections joined in a subspace, `Π(mu, x) Π(x, nu)`, are the barred or hatted part of the
full metric and stay, while gammas, vectors, metrics and the Levi-Civita tensor absorb it. The
word is ordered as barred gammas, hatted gammas, then at most one gamma five or projector,
and a trace factorises into a four-dimensional trace and a hatted trace divided by four.
`dh` therefore arises only from closed hatted cycles and is the evanescent tag of a
calculation, as in
`tr(gamma^a gamma^c gamma_a gamma_c) = -4 (2 + dh) (4 + dh)`; `d` remains only in the full
port of an embedding and in the caller's scalars. The result does not depend on how a word is
written (rotated traces, renamed dummies, a full gamma written as `gbar + ghat`, a projector
written as `(1 ± gamma5)/2`), and a chain simplified alone gives the tag it has inside a
larger word (the chain `gamma^a gamma^c gamma_a = -(2 + dh) gamma^c` alone and inside a chiral
trace). A bosonic `k^2` or `g^mu_mu` outside a Dirac word stays in `d`.
`BmhvSpaces::physical_projection` (Python: `TensorExpression.bmhv_physical_projection(d, dh)`)
returns the four-dimensional limit of a reduced result: hatted external objects vanish, the
barred `Π` identifies a full index with its barred part, and full and barred slots become the
native `mink(4)`. A surviving term with an unresolved full or hatted contraction is refused, and so
is another slice of the full space than the barred and the hatted one and those within the barred
one. A place that is not linear is a power whose exponent is no positive integer, base and exponent
together, or all the arguments of one call that are not linear, together. It passes only without a
Lorentz object, with only scalar products of two full vectors, or with only barred and native objects
that have indices in at most one of these two spaces. It is refused with anything else in it, such as
`khat^2` or `q^2 - qbar^2`, even if another factor vanishes. Reduce chains and traces first.
`BmhvSpaces::embed_in_full_space` writes a loop momentum through its
full components for a `d`-dimensional tensor reduction. A scalar function of a momentum
invariant keeps its argument scope: embedding `F(khat^2)` must leave the component
contraction inside `F`. A summed product of two identical two-gamma traces has
independent internal indices in each copy and reduces to `16 (4 + dh)`.

The #product-link("idenso", page: "guides/gamma5-slices/", label: "gamma-five and slices notebook")
runs these steps live: it compares every `gamma_scheme` and `epsilon_convention` on the same
traces and follows a BMHV calculation from the split to the physical projection.

== Shared structural contraction

`contract()` reads the borrowed Spenso factor graph and applies Idenso’s shared component
reducer. It retains generated sums in factored form and uses the ordered substitution owner
when callbacks require it. Scalar coefficients stay factored. Concrete tensor-network execution
remains a separate Spenso operation when component data are required. Avoid substituting scalar
parameters too early: this can increase expression size without changing tensor incidence.

Concrete syntax and rewrite cases are documented in the
#developer-link(
  "spenso-symbolica-syntax-and-rewrites",
  "spenso-symbolica-syntax-and-rewrites.typ",
  "Spenso/Symbolica syntax note",
)
and the rendered #link("reference/form-color-dirac/")[shipped color and Dirac convention reference].
The #developer-link(
  "schoonschip-network",
  "schoonschip-net-parsing.typ",
  "Schoonschip parsing guide",
)
shows how normalization, network construction, and contraction fit together.

Tensor storage and execution remain owned by #product-link("spenso", label: "Spenso").
]
