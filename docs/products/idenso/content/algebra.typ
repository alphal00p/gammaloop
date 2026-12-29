#import "../../shared.typ": callout, developer-link, product-link

#let algebra = [
= Syntax, indices, and algebra passes

Idenso consumes the Symbolica function form emitted for Spenso structures. Function heads carry
representation meaning and their arguments carry abstract indices or tensor data. Import
`symbolica.community.tensor` before parsing so Symbolica attributes, Spenso tags, and dual
representations are registered in one deterministic order.

== Indices and cooking

Free indices describe the result; repeated compatible indices describe contractions. Before
combining independently built expressions, wrap or rename dummy-index namespaces so equal
printed names do not create accidental contractions. Cooking temporarily replaces selected
index payloads or function subexpressions with compact symbols. Retain the generated map and
settings whenever uncooking is required.

Cooking is especially useful before expensive canonicalization, but it changes what downstream
matchers can see. Uncook before applying an identity whose pattern depends on the hidden tensor
head or index structure.

== Keep independent dummy namespaces independent

Two factors may legitimately print the same local dummy name before they are multiplied. Wrap
each factor with a distinct header first, while leaving its external indices untouched:

// docs-example: compile idenso-dummy-namespaces
```python
import symbolica as sp
from symbolica.community.tensor import Representation, TensorExpression, TensorName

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
```

The stable invariant is two free indices, `nu` and `rho`; the two occurrences of local `mu`
belong to separate contractions after wrapping. The generated
#link("reference/python/spynso3/TensorExpression/")[`TensorExpression` reference] records
`wrap_indices(header, dummies_only=True)`, while the exact
#link("reference/rust/idenso/trait.IndexTooling.html")[`IndexTooling` Rustdoc] covers
the underlying Rust boundary.

#callout("Interpret index failures before simplifying", [
  More or fewer than two dangling indices means a name collided or a slot's representation or
  duality differs from the intended one. An unchanged plain Symbolica function means it was not
  constructed through Spenso tensor names/representations, or the shared tensor module was
  imported only after parsing.
  Correct those structural issues before metric, Dirac, or color simplification.
])

== Metric and epsilon operations

Metric contraction raises, lowers, or identifies compatible Lorentz indices according to the
registered representation. Epsilon identities depend on dimension, ordering, and sign
conventions; expand them only when the next pass benefits from the larger expression. Keep
Minkowski expansion selective to avoid distributing unrelated scalar factors.

== Dirac and color algebra

Dirac passes simplify gamma chains, traces, slashes, and spinor-compatible contractions. Color
passes handle fundamental/adjoint deltas, generators, structure constants, and registered
group parameters. Apply one algebra family at a time and inspect the intermediate expression;
an all-at-once fixed-point loop can obscure which convention produced a sign or normalization.

#callout("Canonical does not mean physically equivalent by itself", [
  Canonical ordering makes structurally equivalent expressions comparable under the registered
  rules. On-shell relations, gauge choices, dimension-specific identities, and model parameter
  substitutions must still be requested explicitly.
])

=== The BMHV scheme

Gamma-five rules of the default scheme need gammas of dimension four; the simplifier does
not choose a dimensional-regularization prescription for gamma five by itself. The opt-in
scheme of Breitenlohner, Maison, 't Hooft and Veltman is selected in Rust with
`GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(BmhvSpaces::new(d, dh)?))`;
the default, `GammaScheme::FourDimensional`, is the algebra described above. In the BMHV
scheme `mink(4)` slots are barred, `mink(dh)` hatted and `mink(d)` full, with `dh = d - 4`.
`BmhvSpaces::declare_four_dimensional` declares rank-one vectors without hatted part, such as
the external momenta of physical legs.

Gamma five anticommutes with barred and commutes with hatted gammas, barred and hatted gammas
anticommute without a metric term, and the Levi-Civita tensor lives on the barred subspace.
Every gamma lives in the space of dimension `4 + dh`, also without gamma five, so no Dirac
word gives `d`. The words that need the scheme are rewritten: a word with a full gamma, a word
mixing spaces, or a word with gamma five or a projector and a hatted gamma; words of barred
gammas alone, or of hatted gammas alone without gamma five, keep the algebra of their space.
Every full gamma of such a word is split (none is contracted in `d`; this step also runs
before every round of the algebra, so a trace closed from open chains is split too; a trace
of full gammas alone, written at once or as separate gammas whose spinor indices close, is
instead evaluated by the trace kernel in dimension `4 + dh`, with `PiBar PiBar + PiHat PiHat`
for two free full indices): a contracted pair into a barred and a hatted pair, a slash into
its barred and hatted parts, a free full index through the embedding tensors
`spenso::PiBar(mink(d,mu), mink(4,x))` and `spenso::PiHat(mink(d,mu), mink(dh,y))`. The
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
`BmhvSpaces::physical_projection` returns the four-dimensional limit of a reduced result and
refuses an expression with a summed full or hatted index. `BmhvSpaces::embed_in_full_space`
writes a loop momentum through its full components for a `d`-dimensional tensor reduction.

#callout("Give every sum a name of its own", [
  A text in which one index stands more than twice in a product is refused. This happens easily with
  a power of an expression that has a summed index inside, or with one name for two sums. Write
  powers as products and rename the summed indices of every copy before you call the algebra. In the
  BMHV scheme a product of two Levi-Civita tensors whose arguments are not four-dimensional can end
  the process with return code 86. Name no index `d_` and a number: an open index with such a name
  is not refused, and it may be renumbered in the keys that GammaLoop writes. The known cases are
  in the section
  "Written forms that need care in the BMHV scheme" of
  #developer-link("uv-renormalization", "uv-renormalization.typ", "the architecture notes on UV renormalization").
])

== Schoonschip network parsing

The Schoonschip path parses large gamma-chain expressions into the same Spenso-compatible
network model before contraction. It resolves aliases and normalizes the expression before
constructing the network. Spenso then plans and executes contractions, while Idenso supplies
the representation and algebra rules. Avoid substituting scalar parameters too early: doing so
can substantially increase intermediate expression size even when the resulting tensor network
is unchanged.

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
