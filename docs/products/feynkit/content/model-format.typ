#let model-format = [
= The model file format, version 2

A FeynKit model file is the JSON form of `feynkit_model::Model`
(`Model::from_json`, `Model::to_json`; in Python `hep.Model.from_json` and
`Model.to_json`). Version 1 is the normalized form of a UFO model: orders,
parameters, particles, propagators, Lorentz structures, couplings and vertex
rules. Version 2 adds optional declarations that a renormalised model needs:
the loop order and role of every vertex rule, the Laurent series of
counterterm couplings in the regulator, typed Lorentz index spaces for
dimensional schemes that split space-time, spin-independent statistics, BRST
sources, the regularisation conventions, and metadata on gauge groups,
multiplets, flavour and the operators of the action.

This page specifies every field of version 2: its type, default and meaning,
the validation applied when a file is read, and how the counterterms of each
loop order, evanescent operators and finite symmetry-restoring counterterms
are encoded. Field names are the JSON keys. "Absent" means the key is missing;
every version-2 field may be absent and then holds the default given here.
A version-2 file has only the keys of this page: any other key is an error (see
below).

== Versions and compatibility

`schema_version` (integer, default `1`) is the first key of the file. A reader
accepts the versions `1` and `2` and rejects any other value, including `0`,
with `UnsupportedSchemaVersion`, before reading the rest of the file.

- A file without `schema_version`, or with `schema_version: 1`, is a version-1
  file. The version-2 keys listed on this page are removed from it before it is
  read, in whatever shape they appear, and every declaration takes its default.
  Earlier tools ignored unknown keys, and some wrote version-2 keys into
  version-1 files as annotations (for example the `hepkit_renorm` writer in its
  `v1` mode, with commuting ghosts). They keep their version-1 meaning. In
  particular a `grassmann_order` in a version-1 file is dropped without a
  message. If it declares the other order than the one read without it (see
  "Grassmann order"), the signs of the rule are wrong.
- Every version-2 field is omitted on output when it holds its default, and
  `schema_version` is omitted when it is `1`. A version-1 model therefore has
  the same canonical JSON, the same fingerprint (the BLAKE3 hash of the
  canonical JSON) and the same saved GammaLoop state as before version 2.
  The test `crates/feynkit-model/tests/schema_v2.rs` checks this against
  fingerprints recorded before the change, for every shipped model.
- A version-2 model keeps `schema_version: 2` on output, even when it declares
  nothing.
- A version-2 file with a key that this page does not list is refused with
  `UnknownKey`, which names the key and the object that holds it. A misspelt
  key, such as `grassman_order`, is not lost. The rule holds for every object of
  the file except the content of `extensions`, where the data of tools belong.
  The keys of the maps `covariant_cut_multiplets`, `representations`,
  `components`, and of the Laurent `terms` and `values`, are data. Version-1
  files keep their rule: unknown keys are ignored.
- The reader of the group graphs in `feynkit-renorm` checks the annotations of
  the operators too, `extensions.hepkit_renorm.operators`. The annotation of an
  operator may hold `bookkeeping`, `laurent_powers`, `laurent_keys`,
  `insertion_only`, `units`, `coefficients`, `singular_coefficients`,
  `evanescent_coefficients` and `renormalisation_constants`. It refuses any
  other name with `UnknownName`, also one that a writer passes on from the
  metadata of an operator; FeynKit itself reads such a file.
- Readers older than version 2 ignore `schema_version` and every version-2
  field, and treat the index wrappers `Bar` and `Hat` as unknown functions, so
  that a wrapped vertex index is not contracted with its propagator. Read
  version-2 files only with a version-2 reader.
- In Python, `UfoLoader` is for UFO models. A `.json` file given to it passes
  through `ufo_model_loader`, which writes only keys of version 1, and not all
  of them: `covariant_cut_multiplets` and the `typstname` and `antitypstname` of
  a particle are lost, and a Goldstone boson marked with `goldstone` or
  `GoldstoneBoson` in place of `goldstoneboson` is read as an ordinary particle,
  all without a message (version 1.0.1 of the loader). A JSON
  model with a `schema_version` other than `1`, or with a key of a version-2
  declaration, is refused. Read a JSON model with `hep.Model(path)` or
  `hep.Model.from_json(text)`; GammaLoop's `import model FILE.json` reads it
  directly as well.

== Expressions and indices

Every symbolic string (parameter expressions, propagator numerators and
denominators, Lorentz and colour structures, couplings, Laurent coefficients,
regularisation symbols) is parsed by Symbolica in the namespace `UFO`, after
the replacements `**` → `^`, `cmath.sqrt`, `math.sqrt` → `sqrt` and
`cmath.pi`, `math.pi` → `pi`. A name without a namespace is the model symbol
`UFO::name`; symbols of other namespaces (`custom::f`) keep their namespace.
The imaginary unit is written `1𝑖`. Output prints expressions in Symbolica's
canonical order with the `UFO` namespace hidden, so a model read and written
twice gives the same text.

Indices of vertex structures follow UFO: a positive integer `k` is an index of
leg `k`, a negative integer `-n` is the contracted dummy `n`; `idx(s, k)` is
the `s`-th index (`s >= 1`) of leg `k` and `dummy(n)` is the dummy `n`. Legs
are numbered from 1 in the order of the vertex rule's `particles`.

== The top level

#table(
  columns: (1.3fr, 1.3fr, .8fr, 3fr),
  table.header([Key], [Type], [Default], [Meaning]),
  [`schema_version`], [integer], [`1`], [Format version, see above.],
  [`name`], [string], [required], [Model name; not empty.],
  [`restriction`], [string or null], [required], [Name of the applied restriction card.],
  [`covariant_cut_multiplets`], [object], [`{}`], [Physical vector PDG code → `[vector, Goldstone, ghost, antighost]` PDG codes of a gauge quartet (version 1).],
  [`orders`], [list of orders], [required], [Coupling orders.],
  [`parameters`], [list], [required], [External and internal parameters.],
  [`particles`], [list], [required], [Particles; each antiparticle is listed separately.],
  [`propagators`], [list], [required], [Propagator templates.],
  [`lorentz_structures`], [list], [required], [Lorentz structures of vertex rules.],
  [`couplings`], [list], [required], [Couplings of vertex rules.],
  [`vertex_rules`], [list], [required], [Vertex rules.],
  [`functions`], [list], [`[]`], [UFO functions: `name`, `arguments` (list of strings), `expression` (string or null).],
  [`form_factors`], [list], [`[]`], [UFO form factors: `name`, `type` (string or null), `value` (string or null).],
  [`regularization`], [object or absent], [absent], [Regulator and conventions (version 2), see the regularisation block.],
  [`gauge_groups`], [list], [`[]`], [Gauge-group factors (version 2), see "Gauge groups, multiplets and flavour".],
  [`flavour`], [object or absent], [absent], [Family structure (version 2), see "Gauge groups, multiplets and flavour".],
  [`operators`], [list], [`[]`], [Terms of the action that vertex rules belong to (version 2), see "Operators".],
  [`extensions`], [object], [`{}`], [Tool-owned annotations, keyed by tool name, preserved verbatim and never interpreted (version 2). They are part of the fingerprint.],
)

== Orders

An order `{"name", "expansion_order", "hierarchy", "kind", "role"}` names a
counted quantity. A coupling lists its powers in `orders`; a vertex rule
carries, for each order, the maximum power over its couplings; a diagram
carries the sum over its vertices, and diagram selection constrains these sums
(`coupling_orders` of the generator). `expansion_order` and `hierarchy` are
integers carried over from UFO; FeynKit does not interpret them.

`kind` (version 2, default `"coupling"`) ties an order to the declared vertex
semantics. In a version-2 model every coupling of every vertex rule is checked
against the orders of each kind the model declares (the powers of several
orders of one kind are added):

#table(
  columns: (1.3fr, 3fr),
  table.header([`kind`], [Required power of the order in every coupling of a rule]),
  [`"coupling"`], [Not constrained: an ordinary power-counting order such as `QCD`.],
  [`"loop_counterterm"`], [The rule's `loop_order`. With such an order `CT`, a diagram with `L` loops and `CT = c` is of loop order `L + c`.],
  [`"insertion"`], [1 on rules with role `"breaking"`, 0 on all other rules.],
  [`"source"`], [The number of legs that are BRST sources.],
  [`"role"`], [1 on rules whose role is the order's `role`, 0 on all other rules. `role` is required for this kind and forbidden for all others.],
)

== Parameters

`{"name", "texname", "typstname", "lhablock", "lhacode", "nature",
"parameter_type", "value", "expression"}`. `nature` is `"external"` (needs a
`value`) or `"internal"` (needs a `value` or an `expression`);
`parameter_type` is `"real"` or `"complex"`; `value` is `[re, im]` or null;
`lhablock` and `lhacode` locate external parameters in a parameter card;
`texname` and `typstname` are display labels. An internal parameter whose
expression vanishes exactly is a structural zero; a declared `ZERO` replaces
it in masses. Version 2 adds nothing to parameters. The regulator, the
evanescent tag and the dimension symbols are not parameters.

== Particles

#table(
  columns: (1.3fr, 1.3fr, 1fr, 3fr),
  table.header([Key], [Type], [Default], [Meaning]),
  [`pdg_code`], [integer], [required], [Unique; antiparticles have the negative code.],
  [`name`, `antiname`], [string], [required], [Unique name and the name of the antiparticle (reciprocal; equal for a self-conjugate particle).],
  [`spin`], [integer], [required], [UFO `2s + 1`: 1 scalar, 2 spinor, 3 vector, 5 tensor; `-1` for Faddeev-Popov ghosts.],
  [`color`], [integer], [required], [UFO SU(3) representation: 1, 3, -3, 6, -6, 8.],
  [`mass`, `width`], [parameter name], [required], [Mass and width parameters.],
  [`mass_squared`], [parameter name], [absent], [Squared mass `M^2` of a particle whose `mass` is `ZERO` and which has no parameter for `M` (version 2), see "Propagators".],
  [`chemical_potential`], [parameter name], [absent], [Thermal chemical potential.],
  [`texname`, `antitexname`, `typstname`, `antitypstname`], [string], [`typstname` absent], [Display labels.],
  [`charge`], [integer, `"p/q"` or integral float], [required], [Exact electric charge in units of the positron charge.],
  [`ghost_number`, `lepton_number`], [integer], [required], [Ghost and lepton numbers.],
  [`y_charge`, `y_charge_right`], [exact rational or null], [null], [Hypercharge `Y` in the convention `Q = T3 + Y/2` (left-handed and right-handed component).],
  [`propagating`], [boolean], [`true`], [UFO's "not a propagator" flag; recorded, not used by the generator. Required `false` for a `brst_source`, which the generator keeps on external legs.],
  [`goldstoneboson`], [boolean], [`false`], [Goldstone boson (aliases `goldstone`, `GoldstoneBoson`).],
  [`propagator`], [propagator name], [absent], [Explicit propagator; it must belong to this particle.],
  [`statistics`], [`"bosonic"`, `"fermionic"`], [derived], [Grassmann parity (version 2).],
  [`field_kind`], [see below], [derived], [Role of the field in the quantised action (version 2).],
  [`source_of`], [particle name], [absent], [For a BRST source: the field whose BRST transformation it couples to (version 2).],
  [`representations`], [object: group → label], [`{}`], [Representation of the particle under each declared gauge group (version 2), see "Gauge groups, multiplets and flavour".],
  [`multiplet`], [object], [absent], [`{"name": string, "components": {space: integer}}`: the multiplet the particle is a component of (version 2), see "Gauge groups, multiplets and flavour".],
)

`field_kind` is one of `"field"` (physical, gauge or sterile field),
`"ghost"`, `"antighost"`, `"brst_source"` and `"auxiliary"` (for example a
Nakanishi-Lautrup field).

*Derived values.* Without a declaration, `statistics` is fermionic if the UFO
spin is even or the ghost number is non-zero, and bosonic otherwise;
`field_kind` is `"ghost"` for a positive ghost number, `"antighost"` for a
negative one and `"field"` otherwise. These are exactly the version-1
predicates, so every version-1 model behaves as before (in particular a
version-1 model declares no BRST source, so none of its particles is
external-only). The Rust and Python
predicates are `statistics()` and `is_grassmann_odd()` (signs of loops and
reordered legs), `field_kind()`, `is_ghost()` (ghost or antighost),
`is_brst_source()`, `is_external_only()` (equal to `is_brst_source()`) and
`is_fermion()`, which keeps its meaning "even UFO spin", i.e. a spinor line.
Statistics and spin are independent: the BRST source of a spinor is a
commuting spinor, the source of a scalar is an anticommuting scalar.

*Validation (version 2).*
- Particle and antiparticle have equal statistics; their field kinds are
  exchanged by conjugation (`ghost` ↔ `antighost`, every other kind
  self-conjugate).
- The antiparticle has the opposite ghost number, except for BRST sources: a
  source and its conjugate are the sources of a conjugate pair of fields and
  have the same ghost number.
- `field` and `auxiliary` have ghost number 0, `ghost` a positive and
  `antighost` a negative one.
- A `brst_source` has `propagating: false`. `source_of` is allowed only on a
  `brst_source` and names a particle that is not a source; the source has the
  opposite statistics, and the ghost numbers of source and field add to `-1`.
  A source that is not self-conjugate has as antiparticle the source of the
  antiparticle of its field (`R`, `Rbar`); a self-conjugate source may belong
  to a field that is not (the source of the ghost `c`, since the antighost has
  no source).
- `representations` and `multiplet` are checked as described in
  see "Gauge groups, multiplets and flavour".
- `mass_squared` requires the mass `ZERO`, is equal for particle and
  antiparticle, and the particle's propagator denominator must be exactly
  `P(idx(1,1))^2 - X` with `X` the declared parameter (no overall factor).

== Propagators

`{"name", "particle", "numerator", "denominator"}` define the line of
`particle`. `idx(1,1)` labels the indices at the end where the particle leaves
its source vertex, `idx(1,2)` those at the end where it enters its sink
vertex; `P(idx(1,1))` (or `P(mu)`) is the line momentum along the particle
flow. `PSlash(i, j)` is the slash of the line momentum, in a propagator only,
with the spinor row index `i` and the column index `j`: the propagator
`<psi psibar>` of a fermion
has its row at the sink end, `PSlash(idx(1,2),idx(1,1))`, and the mass term
`Identity(idx(1,2),idx(1,1))`. The numerator includes the factor `i`; the
denominator is the inverse propagator without `i`, for example
`P(idx(1,1))^2 - MZ^2` (the `+i0` is implicit). A particle without a propagator
of its own uses its antiparticle's with the ends exchanged. Index-space
wrappers are not allowed in propagators.

*Line masses.* FeynKit builds every line denominator (the generator's
massless-line rules, the graph denominators, the UV expansion, amplitudes) from
the particle's mass, never from the propagator denominator: the denominator is
not a second source of the mass. A particle whose model has a parameter only
for the squared mass, such as the Higgs doublet of the unbroken phase with
`P^2 - m2`, declares it with `mass: "ZERO"` and `mass_squared: "m2"` (version 2;
`Particle::symbolic_mass_squared` is `m2`, the mass `m2^(1/2)`); the loader
checks that the denominator is `P^2 - m2`. If `m2` is exactly zero, by its expression or by a restriction
of the model, the particle has no mass and its denominator is `P^2`. A version-1 file keeps the key's
version-1 meaning, none: such a particle is massless for FeynKit whatever its
denominator says. GammaLoop refuses a counterterm graph under the BMHV scheme if one of its
inner lines belongs to a particle whose denominator in the file is not `P^2 - M^2` with the
mass of the particle (`UnsupportedPropagator`; the term `1𝑖*M*Gamma` with the width of the
particle may stand beside it, and it is not written). FeynKit's own one-loop extraction of
counterterms refuses such a line too, if it enters the integral. The mass is compared by the name of its
parameter: write `P(1)^2-MM^2` also when the model defines `MM` by other parameters. A mass that the
graph gives the line does not change what the file needs. No other calculation of a graph compares
the two: its value can then be wrong.

The square of the momentum may be written as `P^2`, or with one index that is the same in both
factors: `P(1)^2`, `P(idx(1,1))^2` or `P(dummy(1))^2`, with any whole numbers. The forms that UFO models
have are read too: `P(dummy(1),idx(1,1))^2`, `P('mu',id)*P('mu',id)`, and `Mass(id)` and `Width(id)` for
the mass and the width of the particle. Give no parameter the name `P`: a denominator that holds it, also
as the mass or the width of the particle, is refused. The three checks, the one of the loader included,
share this list (`Model::line_form` in the crate `feynkit-model`).

In the numerator of a propagator these forms are not supported. The UFO loader writes none of them for the lines that
it makes itself; they come from the `propagators.py` of a model or from a file written by hand. Write the mass and the width there by the names
of their parameters, and the momentum as `P(mu)` or `PSlash(i,j)`. GammaLoop refuses a counterterm graph under
the BMHV scheme, and FeynKit's one-loop extraction a diagram with its own numerators, if the numerator of an inner
line holds `Mass(id)`, `Width(id)`, `P(mu,k)` or `PSlash(i,j,k)`
(`UnreadPropagatorNumerator`). Other calculations do not check this: `Mass(id)` stays an unknown function, and
`P(mu,idx(1,1))` is the momentum that comes in at the first end, minus the momentum of the line. (The second end would
be right and is refused too, because UFO gives a leg number in a propagator no meaning.)

A massless Dirac fermion, a ghost and a photon in the Feynman gauge:

```json
[{"name": "f_prop", "particle": "f", "numerator": "1𝑖*PSlash(idx(1,2),idx(1,1))", "denominator": "P(idx(1,1))^2"},
 {"name": "gh_prop", "particle": "gh", "numerator": "1𝑖", "denominator": "P(idx(1,1))^2"},
 {"name": "A_prop", "particle": "A", "numerator": "-1𝑖*Metric(idx(1,1),idx(1,2))", "denominator": "P(idx(1,1))^2"}]
```

== Lorentz structures and index spaces

`{"name", "spins", "structure"}`; `spins` must equal the UFO spins of the legs
of every vertex rule that uses the structure. The heads known to the
generator are `Identity(i, j)` (spinor identity), `IdentityL(mu, nu)` and
`Metric(mu, nu)`, `Gamma(mu, i, j)`, `Gamma5(i, j)`, `ProjM(i, j)` = `(1 -
gamma5)/2`, `ProjP(i, j)` = `(1 + gamma5)/2`, `Sigma(mu, nu, i, j)`,
`C(i, j)`, `P(mu, k)`, the incoming momentum of leg `k`, `PSlash(i, j, k)` =
`P(mu, k)*Gamma(mu, i, j)`, the slash of that momentum with the same sign, and
`Epsilon(mu, nu, rho, sigma)`, the UFO Levi-Civita tensor (`epsilon^0123 = -1`). A slash that names no leg, `PSlash(i, j)` or `Slash(P)`, is
refused by name in a vertex rule: the text does not say whose momentum it is.

*Index spaces (version 2).* With a regularisation that splits space-time
(BMHV), every Lorentz index lives in the full `d`-dimensional space, in its
four-dimensional subspace or in the `(d - 4)`-dimensional evanescent
subspace. An unwrapped index is full; `Bar(i)` is four-dimensional; `Hat(i)`
is evanescent. `i` is a bare UFO index: `idx(s, k)`, `dummy(n)` or a non-zero
integer. Examples: `Gamma(Bar(idx(1,3)),idx(1,1),dummy(1))*ProjM(dummy(1),idx(1,2))`
is `gammabar^mu P_L`; `Gamma(Hat(dummy(2)),idx(1,2),dummy(1))*P(Hat(dummy(2)),3)`
is the hatted slash of the momentum of leg 3; `P(Hat(dummy(1)),1)*P(Hat(dummy(1)),1)`
is `phat_1^2`; `Metric(Bar(idx(1,1)),Bar(idx(1,2)))` is `gbar^(mu nu)`. A
contracted pair of barred (hatted) indices is a barred (hatted) scalar
product. The rules, checked in version-2 models:
- a wrapper takes exactly one bare index and stands only at a Lorentz
  position: the first argument of `Gamma` and `P`, the first two of `Sigma`,
  `Metric` and `IdentityL`, the four arguments of `Epsilon`. It is never
  nested and never stands in a spinor slot, in another head, in a colour
  structure or in a propagator;
- `Epsilon` is four-dimensional and takes no hatted index;
- within one term of the expanded structure, an index (leg index or dummy)
  carries one space. Different terms of a sum may use different spaces, so
  `P(Bar(idx(1,1)),1)*P(Bar(idx(1,2)),1)+P(Hat(idx(1,1)),1)*P(Hat(idx(1,2)),1)`
  is valid.

A vertex rule is *evanescent* if one of its structures has a hatted index
(`VertexRule::is_evanescent`); this is derived, not declared. The index-space
API is `IndexSpace` (`of_argument`, `wrap`, `lorentz_positions`,
`occurs_in`).

*Lowering.* The generation option `lorentz_spaces` (`LorentzSpaces` in Rust,
the keyword `lorentz_spaces` of `generate_diagrams` and `generate_amplitude`
in Python) chooses the Spenso representation of each space:

#table(
  columns: (1.2fr, 1.6fr, 1.6fr),
  table.header([Space], [`"four_dimensional"` (default)], [`"split"`]),
  [unwrapped (full)], [`mink(4)`], [`mink(d)`],
  [`Bar(i)`], [`mink(4)`], [`mink(4)`],
  [`Hat(i)`], [error], [`mink(dh)`],
)

`d` and `dh` are the `dimension` and `hat_dimension` symbols of the
`regularization` block. The split mode needs a version-2 model that declares
`dimension`; a hatted slot needs `hat_dimension`, and in the default mode a
hatted slot is an error (it has no four-dimensional value): a model with
evanescent counterterms or the breaking vertex `Delta_1` generates in the
default mode only if those rules cannot occur, for example with
`role_counts = {"breaking": 0}` or a `vertex_veto` of the evanescent rules.
In version-1
files the default mode lowers exactly as before version 2 (wrappers are
opaque functions there). In the split mode:
- a wrapped *leg* index is contracted with a propagator or an external state
  in the full space, so the vertex keeps the full slot and an embedding
  tensor carries it into the subspace: `Bar(idx(1,k))` becomes
  `spenso::PiBar(mink(d, leg), mink(4, x))` with a fresh vertex dummy `x` at
  the wrapped position, `Hat(idx(1,k))` uses
  `spenso::PiHat(mink(d, leg), mink(dh, y))` (`LorentzSpaces::embedding`).
  These are Idenso's BMHV embedding tensors (`idenso::dirac::BMHV`), which
  Idenso's BMHV scheme contracts. A wrapped dummy is lowered in place;
- propagators, the slash of `PSlash` and external polarisation vectors are
  full;
- a `Metric` or `IdentityL` between two different spaces is rejected (it has
  no admissible Spenso form): wrap both indices in the same space;
- `Epsilon` takes no hatted index, and its unwrapped indices are lowered to
  the full space like any other: write them barred for the four-dimensional
  Levi-Civita symbol of BMHV (the `hepkit_renorm` writer does);
- the lowered numerators are the faithful representation of the structures
  and are never promoted to `d` dimensions afterwards: an amplitude of a
  split result with a dimension other than 4 is rejected, numerator grouping
  (which samples four-dimensional components) is rejected, and GammaLoop
  refuses split options. Split numerators are evaluated by Idenso's BMHV
  scheme of the Dirac algebra (`GammaScheme::Bmhv` in the gamma simplification
  settings, Python `simplify_algebra(gamma_scheme="bmhv", ...)`).

== Couplings

`{"name", "expression", "orders", "value", "laurent"}`. `name` must be a valid
symbol; `expression` is the coupling; `orders` is a list of `[order, power]`
pairs with declared orders; `value` is `[re, im]` or null (numerical value
after evaluation).

`laurent` (version 2) is `{"variable": symbol, "terms": {power: coefficient}}`:
the Laurent series `sum_k c_k x^k` of `expression` in the regulator `x`.
Powers are JSON keys (`"-1"`, `"0"`, ...); coefficients are expressions that do
not contain `x` and may contain other symbols, in particular the evanescent
tag. `expression` stays mandatory. Validation: the variable is a single
symbol; no coefficient contains it; `expression - sum_k c_k x^k` expands to
zero; if the model declares a `regularization`, the variable is its
`epsilon`, and every coupling whose expression contains `epsilon` has a
`laurent` block. A coupling without the regulator needs none (finite
counterterms). Zero coefficients are dropped, so the output is canonical.
`Coupling.laurent` gives the coefficients (`LaurentSeries`: `coefficient`,
`pole_order`, `to_expression`). After a numerical evaluation the block also
holds `"values": {power: [re, im]}`, the values of the coefficients with the
evanescent tag read as the regulator (see "Status of the consumers"); like
`value`, it is an evaluation cache, absent until then, and a coupling with a
`laurent` block keeps `value` null.

== Vertex rules

`{"name", "particles", "color_structures", "lorentz_structures", "couplings",
"loop_order", "role", "operator", "grassmann_order"}`. `couplings` is a matrix
with one row per colour structure and one column per Lorentz structure, each
entry a coupling name or null. The vertex is
`sum_(c, l) couplings[c][l] * color_structures[c] * lorentz_structures[l]`,
with all momenta incoming; it is the Feynman rule, `i` times the vertex
function (see "Conventions of stored counterterms"). Colour structures follow
UFO: `T(a, i, jb)` is the matrix element `(T^a)_(i jb)` with `i` the leg of the
fundamental representation (the quark) and `jb` that of the antifundamental,
`f` and `d` the structure constants and the symmetric tensor of these
generators (`[T^a, T^b] = i f^(a b c) T^c`), `Identity` the Kronecker delta. A
writer whose generators are the transposed matrices writes `f(a, c, b)` for its
`f(a, b, c)` (the counterterm-extraction page explains why).

#table(
  columns: (1.3fr, 1.3fr, .8fr, 3fr),
  table.header([Key], [Type], [Default], [Meaning (version 2)]),
  [`loop_order`], [integer `>= 0`], [`0`], [Loop order `l` of the rule's coefficient.],
  [`role`], [string], [`"tree"`], [`"tree"`, `"source"`, `"ct_singular"`, `"ct_finite"` or `"breaking"`, below.],
  [`operator`], [operator name], [absent], [The operator (see "Operators") the rule is a Feynman rule of.],
  [`grassmann_order`], [list of leg positions], [derived], [Order of the Grassmann-odd fields in the action monomial, as 0-based positions in `particles`.],
)

The roles:
- `"tree"`: the tree-level action without BRST sources;
- `"source"`: the BRST-source terms of the tree-level action;
- `"ct_singular"`: the singular counterterm `deltaS^(l)` of loop order `l`,
  including its evanescent operators;
- `"ct_finite"`: the finite symmetry-restoring counterterm `DeltaS^(l)` of
  loop order `l`;
- `"breaking"`: a vertex of the breaking insertion of ghost number one (the
  tree-level `Delta_1` at `l = 0`, and the breaking vertices of order `l >= 1`
  such as `b_d deltaS^(l)`), used only in insertion graphs.

*Grassmann order.* The sign of a diagram with Grassmann-odd fields is the sign
of the permutation that brings the odd fields of the vertex monomials, each in
its monomial order, into propagator pairs and external legs in the requested
order. The monomial order is `grassmann_order` when declared. Otherwise it is
that of `VertexRule::undeclared_odd_leg_order`: exactly two odd legs are read
in the order antiparticle (negative PDG code), self-conjugate, particle, which
is the UFO order of `psibar psi` and `cbar c`. This holds also for two legs
that are not conjugate to each other, such as `ubar d` or the antighost and
the ghost of a `W` vertex. Otherwise it is the order of the odd legs in
`particles`. Declare it for every rule with more than two odd legs, or with
two particles or two antiparticles as odd legs, unless the particles order is
the monomial order. A rule of version 1 cannot declare it.

For two self-conjugate legs the chain factors (mode `chain`, squared
amplitudes, and mode `auto` where it keeps them) take the order of the legs in
`particles` as the direction of the line. The row of the Lorentz structure
therefore belongs on the first of the two. If such a rule declares an order,
its chain sign is refused by the name of the rule.

A stored diagram keeps the sign factor that it was written with. Diagrams from
a version of FeynKit that read undeclared legs in another order still load, so
generate them again before they stand beside new ones.

*Validation (version 2).*
- `grassmann_order` is a permutation of the positions of the odd legs.
- Roles `"tree"` and `"source"` have `loop_order` 0; `"ct_singular"` and
  `"ct_finite"` have `loop_order >= 1`; `"breaking"` has any loop order.
- A `"tree"` rule has no BRST-source leg; a `"source"` rule has at least one.
- The ghost numbers of the legs add to 1 and the number of Grassmann-odd legs
  is odd for a `"breaking"` rule; for every other role they add to 0 and the
  number of odd legs is even (the action is even and of ghost number 0).
- In a rule with a role other than `"tree"`, every coupling carries the same
  `orders`, so that the order of the rule is not a mixture.
- Every coupling satisfies the order kinds of the model (see Orders).
- The `operator` exists, has the rule's `loop_order`, and has the rule's
  role, except that an operator of role `"tree"` may have `"source"` rules.

== The regularisation block

#table(
  columns: (1.6fr, 1.1fr, 1fr, 3fr),
  table.header([Key], [Type], [Default], [Meaning]),
  [`scheme`], [`"BMHV"`, `"NDR"`], [required], [`BMHV`: Breitenlohner-Maison-'t Hooft-Veltman, `gamma5` anticommutes only with the barred gammas; `NDR`: anticommuting `gamma5`.],
  [`epsilon`], [symbol], [required], [The regulator `eps`; the space-time dimension is `d = 4 - 2 eps`.],
  [`evanescent_tag`], [symbol], [absent], [The tag `eta` of closed evanescent index cycles, `ghat^mu_mu = -2 eta`; numerically `eta = eps`, kept symbolic until pole parts are taken.],
  [`dimension`], [symbol], [absent], [A symbol standing for `d`, for representations that need a single symbol.],
  [`hat_dimension`], [symbol], [absent], [A symbol standing for `d - 4`; its value is `-2 eta` with a tag, `-2 eps` without.],
  [`renormalization_scale`], [symbol], [absent], [The scale `mu` of the subtraction.],
  [`renormalization_scheme`], [`"MSbar"`, `"MS"`], [`"MSbar"`], [Subtraction scheme of the singular counterterms.],
  [`counterterm_convention`], [object], [see below], [`{"vertex": "i_vertex_function", "loop_factor": "explicit"}`, the only convention of version 2.],
)

The symbols must be pairwise different. `Regularization::dimension_value()`
is `4 - 2 eps`, `hat_dimension_value()` is `-2 eta` or `-2 eps`.

== Gauge groups, multiplets and flavour

A gauge group is `{"name", "kind", "n", "coupling", "native"}`: `kind` is
`"SU"` (with `n >= 2`) or `"U1"` (without `n`, or `n = 1`); `coupling` names the parameter
of the gauge coupling; `native: "color"` marks the SU(3) factor that is the
generator's colour space (the UFO `color` of the particles). At most one group
is native, and only an SU(3) group. Every other group is written in
components: each component of a multiplet is a separate particle, and its
generators appear as numbers in the couplings. The name `flavour` is reserved.

`representations` maps declared group names to labels. For SU(n) the label is
free text (`"3"`, `"3bar"`, `"8"`, `"2"`). For U(1) it is the exact charge
`q` (an integer or `"p/q"`) in the covariant derivative
`D_mu = partial_mu - i g q A_mu` with the group's coupling `g`. For the
hypercharge this is the `Y` of `Q = T3 + Y`; the particle field `y_charge`
keeps FeynKit's convention `Q = T3 + Y/2`, i.e. `y_charge = 2 q`. Writers
must convert. Every particle entry carries its own labels: an antiparticle
entry has the conjugate representation (for example `"3bar"`, and the negated
U(1) charge). This is not checked.

A `multiplet` `{"name", "components"}` places the particle in a multiplet
written in components: `components` maps a declared group name, or
`"flavour"` for the family index, to the 1-based component. Validation: the
spaces are declared groups or `flavour`; components are at least 1; a family
component does not exceed `flavour.families`. The particles of one multiplet
with the same sign of the PDG code (particles and antiparticles are checked
separately) have the same spin, colour, statistics, ghost number, field kind
and representations, label the same spaces, and are distinct components.

`flavour` is `{"families": n, "matrices": [...]}` with `n >= 1`. A matrix
`{"name", "rows", "cols", "entries"}` lists in `entries` `rows` rows of `cols`
parameter names or null (structural zero), for example a Yukawa matrix.
Matrix names are unique and entries are declared parameters.

== Operators

An operator `{"name", "loop_order", "role", "description", "definition",
"vertex_rules"}` is a term of the action: the tree-level action, the breaking
`Delta_1`, an element of an operator basis with its coefficient. `role`
(default `"tree"`) and `loop_order` (default `0`) are those of its rules.
`description` is free text and `definition` the operator in the writer's
notation; neither is parsed. Rules name their operator; `vertex_rules` is
written as the list of rules that name the operator, and if a file gives it,
it must be exactly that set. `Model::operator_vertex_rules` returns them.

== Conventions of stored counterterms

These conventions are part of the format (`counterterm_convention`):
- *Vertex.* A written vertex is `i V_Y`, with `V_Y` the vertex function of the
  local functional `Y` of the operator: the coefficient of the product of the
  leg fields, with `partial_mu -> -i p_mu` for the incoming momentum `p` of
  each leg, summed over all assignments of identical legs, and with the
  Grassmann-odd legs taken as left derivatives in the order of the
  `grassmann_order`. This is the convention of tree-level UFO vertices, so
  counterterm and tree vertices combine without extra factors.
- *Loop factor.* A coupling of loop order `l` contains `(1/(16 pi^2))^l`
  explicitly; consumers multiply nothing.
- *Poles.* The `eps`-dependence of a coupling is its `laurent` block. A
  singular counterterm of order `l` in the MSbar scheme has the powers
  `-l, ..., -1`; positive powers are allowed (products of lower-order
  quantities). The evanescent tag may appear in coefficients.
- *Dimension.* Barred and hatted objects are written with `Bar` and `Hat`;
  everything unwrapped is `d`-dimensional. Nothing is projected to four
  dimensions in a stored counterterm: it enters higher orders as written.

== Encoding the renormalised action at each loop order

A renormalised model up to loop order `L` contains:
- *Tree level* (`loop_order` 0): the regularised action `S_0` with gauge
  fixing and ghosts (role `"tree"`) and its BRST-source terms (role
  `"source"`), and the tree-level breaking `Delta_1 = s S_0` (role
  `"breaking"`, an evanescent rule in BMHV).
- *For each `l = 1, ..., L`:* the singular counterterm `deltaS^(l)` (role
  `"ct_singular"`, `loop_order` `l`, Laurent couplings with poles up to
  `eps^-l`), the finite counterterm `DeltaS^(l)` (role `"ct_finite"`,
  `loop_order` `l`, couplings without `eps`), and the breaking vertices of
  order `l` that insertion graphs of higher orders need (role `"breaking"`,
  `loop_order` `l`).
- *Evanescent operators* are counterterm rules whose structures contain hatted
  indices, or the difference of barred and unwrapped structures: they are
  ordinary `"ct_singular"` rules, and `is_evanescent` marks the hatted ones.
  The barred and unwrapped parts of a counterterm are separate Lorentz
  structures with separate couplings; replacing an unwrapped structure by its
  barred part would change the evanescent operator.
- *Finite symmetry-restoring counterterms* are four-dimensional: every
  metric, momentum and gamma matrix of a `"ct_finite"` rule is barred.

Diagram selection uses the orders or the declared semantics. With an order
`CT` of kind `loop_counterterm`, an order `DELTA` of kind `insertion` and an
order `SRC` of kind `source`, the diagrams of loop order `l` are those with
`loops + CT = l`; Green's functions of the breaking insertion take
`DELTA = 1`, and Green's functions with `n` external sources `SRC = n`. Orders
of kind `role` (for example `CTPOLE` for `"ct_singular"` and `CTFIN` for
`"ct_finite"`) separate the singular and finite counterterm insertions.
Without naming orders, the generation filters `TotalLoopOrderRange` (Python
keyword `total_loop_order`) and `RoleCounts` (`role_counts`) select on the
rules' `loop_order` and `role` directly: the total loop order of a diagram is
its number of loops plus the `loop_order` of its vertices, and `RoleCounts`
bounds the number of vertices of each role. With `loops = (0, l)` and
`total_loop_order = l`, a two-point function gives its `l`-loop graphs and the
lower-loop graphs with counterterm insertions of the missing orders;
`role_counts = {"breaking": 1}` selects the graphs with exactly one breaking
insertion. Rules of a higher loop order than the range allows, and rules of a
role with maximum 0, are removed before enumeration, graphs with more loops
than the maximum total loop order are not enumerated, and both bounds enter
the automatic vertex bound of one- and two-point vertices. That bound is the
largest over the enumerated loop counts `L` of `2L - 2 + E` plus the
low-valent vertices allowed at `L` (a graph with `L` loops has `l - L` loop
orders left for its counterterm vertices).

== Worked example

The fixture `crates/feynkit-model/tests/fixtures/schema_v2_example.json` is a
small version-2 model: a gluon `G`, a quark `Q` whose gauge coupling is left-handed (`gammabar^mu P_L`), the ghost `ghG`, the BRST sources `rhoG`
(of the gluon) and `RQ`, `RQ~` (of the quark), and five kinds of rules. Its
coefficients are those of the one-family Standard Model in the report
_One-loop renormalisation of the Standard Model with a non-anticommuting
gamma5_ (sections 3 and 5); the example is not a complete theory and only
illustrates the encoding. The excerpts below are taken from it.

The regulator, the orders that tie diagram selection to the roles, and the
gauge group:

```json
{
  "schema_version": 2,
  "orders": [
    {"name": "QCD", "expansion_order": 99, "hierarchy": 1},
    {"name": "DELTA", "expansion_order": 1, "hierarchy": 2, "kind": "insertion"},
    {"name": "SRC", "expansion_order": 99, "hierarchy": 3, "kind": "source"},
    {"name": "CT", "expansion_order": 99, "hierarchy": 4, "kind": "loop_counterterm"},
    {"name": "CTPOLE", "expansion_order": 99, "hierarchy": 5, "kind": "role", "role": "ct_singular"},
    {"name": "CTFIN", "expansion_order": 99, "hierarchy": 6, "kind": "role", "role": "ct_finite"}
  ],
  "regularization": {
    "scheme": "BMHV", "epsilon": "eps", "evanescent_tag": "eta",
    "dimension": "d", "hat_dimension": "dh",
    "renormalization_scale": "MU_R", "renormalization_scheme": "MSbar"
  },
  "gauge_groups": [{"name": "SU3C", "kind": "SU", "n": 3, "coupling": "gs", "native": "color"}]
}
```

*A BRST source.* `RQ` is the source `R` of the quark: in the action
`Rbar s Psi - (s Psibar) R`, so `R` couples to the transformation of `Psibar`.
It is a commuting spinor of ghost number `-1` that never propagates; its
conjugate `RQ~` (`Rbar`) also has ghost number `-1` and is the source of `Q`:

```json
{"pdg_code": 9201, "name": "RQ", "antiname": "RQ~", "spin": 2, "color": 3,
 "mass": "ZERO", "width": "ZERO", "texname": "R_Q", "antitexname": "\\bar{R}_Q",
 "charge": 0, "ghost_number": -1, "lepton_number": 0, "y_charge": null,
 "propagating": false, "statistics": "bosonic", "field_kind": "brst_source",
 "source_of": "Q~", "representations": {"SU3C": "3"}}
```

Its vertex `Rbar gh^a Psi` with the Feynman rule `-g_s T^a P_L` (report
eq. V-src-matter) has the odd fields in the order `(gh, Psi)`, legs 2 and 3,
i.e. positions 1 and 2:

```json
{"name": "V_SRC_RQBAR_GHG_Q", "particles": ["RQ~", "ghG", "Q"],
 "color_structures": ["T(2,3,1)"], "lorentz_structures": ["SRC_FUF_L"],
 "couplings": [["GC_SRC_RQ"]], "role": "source", "operator": "S0",
 "grassmann_order": [1, 2]}
```

with `SRC_FUF_L` = `ProjM(idx(1,1),idx(1,3))` and `GC_SRC_RQ` = `-gs`,
orders `QCD 1, SRC 1`.

*The breaking vertex.* `Delta_1` gives, for a left-handed quark with `Psi`
incoming with `p` and `Psibar` outgoing with `p'`, the rule
`g_s T^a (phat-slash P_R - phat'-slash P_L)` (report eq. V-delta). With all
momenta incoming, `p = P(.,3)` and `p' = -P(.,2)`:

```json
{"name": "DELTA_L", "spins": [-1, 2, 2],
 "structure": "Gamma(Hat(dummy(2)),idx(1,2),dummy(1))*P(Hat(dummy(2)),3)*ProjP(dummy(1),idx(1,3))+Gamma(Hat(dummy(2)),idx(1,2),dummy(1))*P(Hat(dummy(2)),2)*ProjM(dummy(1),idx(1,3))"}
```

```json
{"name": "V_DELTA_GHG_QQ", "particles": ["ghG", "Q~", "Q"],
 "color_structures": ["T(1,3,2)"], "lorentz_structures": ["DELTA_L"],
 "couplings": [["GC_DELTA"]], "role": "breaking", "operator": "Delta_1",
 "grassmann_order": [0, 1, 2]}
```

`GC_DELTA` = `gs` with orders `DELTA 1, QCD 1`. The rule is evanescent and
has loop order 0; the odd fields stand in the order `(gh, Psibar, Psi)` of the
monomial.

*A singular counterterm with a Laurent coupling and a hatted structure.* The
gluon two-point rule of `deltaS^(1)` (report table cr-tab-full, `r = G`) is
`-i delta^(ab) (1/(16 pi^2 eps)) [5 g_s^2 (p^2 g^(mu nu) - p^mu p^nu) - 4/3 g_s^2 (pbar^2 gbar^(mu nu) - pbar^mu pbar^nu) - 2/3 g_s^2 phat^2 gbar^(mu nu)]`
for the legs `A^a_mu(p) A^b_nu(-p)`. The unwrapped, barred and hatted parts
are three Lorentz structures:

```json
[{"name": "VV_T", "spins": [3, 3], "structure": "Metric(idx(1,1),idx(1,2))*P(dummy(1),1)*P(dummy(1),1)-P(idx(1,1),1)*P(idx(1,2),1)"},
 {"name": "VV_T_BAR", "spins": [3, 3], "structure": "Metric(Bar(idx(1,1)),Bar(idx(1,2)))*P(Bar(dummy(1)),1)*P(Bar(dummy(1)),1)-P(Bar(idx(1,1)),1)*P(Bar(idx(1,2)),1)"},
 {"name": "VV_HAT", "spins": [3, 3], "structure": "Metric(Bar(idx(1,1)),Bar(idx(1,2)))*P(Hat(dummy(1)),1)*P(Hat(dummy(1)),1)"}]
```

with one coupling each, sharing the orders `CT 1, CTPOLE 1, QCD 2`:

```json
{"name": "GC_CT1_GG_HAT", "expression": "2/3*1𝑖*gs^2/(16*pi^2*eps)",
 "orders": [["CT", 1], ["CTPOLE", 1], ["QCD", 2]], "value": null,
 "laurent": {"variable": "eps", "terms": {"-1": "2/3*1𝑖*gs^2/(16*pi^2)"}}}
```

```json
{"name": "CT1_GG", "particles": ["G", "G"], "color_structures": ["Identity(1,2)"],
 "lorentz_structures": ["VV_T", "VV_T_BAR", "VV_HAT"],
 "couplings": [["GC_CT1_GG_T", "GC_CT1_GG_T_BAR", "GC_CT1_GG_HAT"]],
 "loop_order": 1, "role": "ct_singular", "operator": "dS1_GG"}
```

*A finite restoring counterterm.* The longitudinal gluon counterterm
`i/3 S^(G) (1/(16 pi^2)) delta^(ab) pbar^mu pbar^nu` with `S^(G)/3 = 2/3 g_s^2`
(report eq. cr-fin-2) is purely barred and has no pole:

```json
{"name": "FCT1_GG", "particles": ["G", "G"], "color_structures": ["Identity(1,2)"],
 "lorentz_structures": ["VV_L_BAR"], "couplings": [["GC_FCT1_GG_L"]],
 "loop_order": 1, "role": "ct_finite", "operator": "Q_L_G"}
```

with `VV_L_BAR` = `P(Bar(idx(1,1)),1)*P(Bar(idx(1,2)),1)` and
`GC_FCT1_GG_L` = `2/3*1𝑖*gs^2/(16*pi^2)`, orders `CT 1, CTFIN 1, QCD 2`.

A one-loop self-energy of the gluon then combines the one-loop diagrams
(`loops = 1, CT = 0`) with the tree diagrams of `CT1_GG` and `FCT1_GG`
(`loops = 0, CT = 1`).

== Validation errors

Every violation is a `ModelValidationError` with the entity and the reason:
`UnsupportedSchemaVersion`, `UnknownKey`, `ConjugationMismatch`, `FieldKindGhostNumber`,
`InvalidSource`, `MassSquared`, `GrassmannOrder`, `RoleLoopOrder`, `RoleSourceLegs`,
`RoleGhostNumber`,
`MixedCouplingOrders`, `OrderKindPower`, `OrderDeclaration`,
`OperatorMismatch`, `LaurentVariable`, `LaurentCoefficient`,
`LaurentMismatch`, `RegulatorDependence`, `IndexSpace`, `Regularization`,
`GaugeGroup`, `Representation`, `Multiplet`, `Flavour`, and, for unknown
names, `UnknownReference` and `DuplicateName`. A malformed value of a known
key is a JSON error.

== Status of the consumers

The model layer reads, validates, stores and writes every field and exposes
it in Rust and Python. Diagram generation uses the declarations as follows.

- *Statistics and signs.* Fermion lines are followed on spinor legs only, so
  vertices with three odd legs (the ghost-fermion-antifermion breaking vertex)
  and BRST-source vertices are generated; more than two spinor legs at one
  vertex (a four-fermion operator) remains an error. The sign of an amplitude
  diagram is the global Wick sign of the Grassmann order above, written as
  `GrassmannSign(±1)` in its overall factor, whenever the chain factors
  `InternalFermionLoopSign` and `ExternalFermionOrderingSign` are undefined;
  where they are defined they agree with it and are kept. They read the
  declared orders too: each vertex with two odd legs that declares them in the
  other order than an undeclared rule has gives one more `-1` in
  `InternalFermionLoopSign`. The
  generation option `grassmann_signs` (`"auto"`, `"wick"`,
  `"chain"`) and `grassmann_leg_order` (the order of the external legs, as
  process leg indices: incoming legs first, then outgoing, from 0) select the
  convention explicitly; see the generator's `GrassmannSignMode`. For the
  vertex function `Gamma_(Phi_1 ... Phi_n)` give the legs in the order of the
  fields `Phi_k`, where an outgoing particle stands for the incoming field of
  its antiparticle: for `Gamma_(gh psibar psi)` with the process
  `(gh, psi) -> psi` the order is `[0, 2, 1]`. A diagram with more than one
  Grassmann-odd vertex (two
  breaking insertions) is rejected, because its sign depends on the order of
  the insertions. Cross sections have the chain factors, with the declared
  orders of all vertices of the sewn graph.
- *External-only particles.* Exactly the declared BRST sources
  (`field_kind: "brst_source"`, version 2) are external-only: such a particle
  never appears on an internal line, its external legs carry no wavefunction
  (the vertex slot stays open), and vertex rules whose external-only legs
  cannot all be external legs of the process are removed before enumeration.
  The flag `propagating` is not read by the generator: a particle with
  `propagating: false` and no declared kind (every particle of a version-1
  model, whose version-2 keys are dropped when it is read, for example a
  background field) may run on internal lines and its external legs carry
  their wavefunctions, as with generators before version 2. A model that needs
  a field on external legs only declares it as a `brst_source`, or filters the
  generated graphs itself.
- *Vertex bound.* Without an explicit `max_vertices`, one- and two-point
  vertices (two-point counterterms, source vertices) get the exact bound
  `2L - 2 + E + 2 N_1 + N_2` of Euler's formula, with `N_1`, `N_2` bounded by
  the external-only legs, the upper coupling-order bounds, the upper bound of
  `total_loop_order` or a role maximum of `role_counts`. If one of them is
  bounded by none of these and the low-valent rules can be inserted without
  limit (a one-point rule, or two-point rules that chain a line back to its own
  particle, such as every two-point counterterm), the search stops at
  `2L - 2 + E + 2` vertices (one more with a one-point rule, whose insertions
  add two vertices) and generation fails with `UnboundedLowValentVertices` if a
  graph reaches `2L - 2 + E + 2`, i.e. if the insertions can occur in the
  process; otherwise it returns what an unbounded search returns. Generating from a renormalised model therefore always needs
  `total_loop_order` (or coupling-order bounds, or `max_vertices`).
- *Reversed propagators.* A particle without a propagator of its own uses its
  antiparticle's propagator read on the reversed line, with the edge momentum
  negated in version-2 files (version-1 files keep the historical slot swap
  without the sign, so writers of version-1 files list both propagators).

- *Index spaces.* `Bar` and `Hat` are lowered under the generation option
  `lorentz_spaces` (see "Lorentz structures and index spaces").
- *Selection.* `TotalLoopOrderRange` and `RoleCounts` select on `loop_order`
  and `role` (see "Encoding the renormalised action at each loop order");
  the coupling-order selection is unchanged.
- *Numerical evaluation.* An evaluator may give a coupling with a `laurent`
  block the values of its coefficients instead of a value
  (`EvaluatedValues::laurent_couplings`); they are stored in
  `Coupling::laurent_values` and written as the block's `values`, and `value`
  stays empty. GammaLoop's parameter recomputation (`import model` with a
  parameter card, with or without `--simplify-model`) does so, reading the
  evanescent tag as the regulator (`LaurentSeries::with_tag_identified`):
  powers are regrouped, so `eta / eps` counts towards the power zero. Code
  that reads only `value` (for instance GammaLoop's integrand parameters)
  does not see these couplings yet.
- *GammaLoop.* Physical-process generation excludes the rules of roles
  `"breaking"` and `"source"` unless the generation options bound the role
  counts themselves (`RoleCounts`), and refuses split Lorentz spaces, because
  its numerator pipeline promotes every four-dimensional slot to `d`
  dimensions. External-only particles never appear on internal lines (as in
  FeynKit). Counterterm bookkeeping in GammaLoop's UV subtraction is not
  connected to `loop_order` or `role` yet.
]
