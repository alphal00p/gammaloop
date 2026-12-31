#import "../../shared.typ": callout, source-link

#let quickstart-python = [
= Using FeynKit from Python

FeynKit is a Symbolica community module. Use a combined Symbolica distribution built with
`feynkit-py`; a standalone FeynKit wheel is not produced by this repository. The
#link("guides/community-host/")[host integration guide] gives the registration and packaging
steps. Do not assume that an arbitrary published Symbolica wheel already includes this module.

// docs-example: syntax
```sh
python -c "import symbolica.community.hepkit as hep; print(hep.__name__)"
```

Every example in this manual imports the module as `hep`.

== The pipeline at a glance

Each `Process` method is named after what it returns. The direct path takes three objects
from a model to a result:

#table(
  columns: (auto, 1fr, 1fr),
  table.header([Object], [Created by], [What it holds]),
  [`hep.Model`], [`hep.Model.qed(...)`, `hep.Model.qcd(...)`, `hep.UfoLoader`, JSON],
  [Particles, parameters, couplings and vertex rules],
  [`hep.Process`], [`model.process(incoming, outgoing)`],
  [Validated external states],
  [`hep.diagram.FeynmanDiagramSet`], [`process.generate_diagrams(...)`],
  [Complete diagrams with numerators, a generation report and interference rules],
  [`hep.FeynmanDiagram`], [indexing or iterating the set],
  [One diagram's expressions and graph],
  [`hep.Amplitude`], [`process.amplitude(...)` or `diagrams.to_amplitude()`],
  [The coherent sum of all diagrams],
)

`process.cross_section(...)` is the forward-scattering counterpart of
`process.generate_diagrams(...)` and also returns a `FeynmanDiagramSet`. All three eager
methods take the selection keywords of the next sections, together with numerator keywords
such as `name_prefix="D"` and execution keywords such as `threads=4`.

The staged path describes the same selection as a lazy request, to count, explain, filter with
Python predicates or inspect before paying for numerators:

#table(
  columns: (auto, 1fr, 1fr),
  table.header([Object], [Created by], [What it holds]),
  [`hep.diagram.AmplitudeRequest`], [`process.amplitude_request(...)`],
  [Loop order, coupling orders, restrictions, topology rules and hooks; no work is done yet],
  [`hep.diagram.Counts`], [`request.count()`],
  [Exact totals, without constructing any diagram],
  [`hep.diagram.DiagramSet`], [`request.generate()`],
  [Topologies and particle assignments, no numerators],
  [`hep.diagram.RoutedSet`], [`generated.route()`],
  [Momentum routing and canonical names, ready for selection],
  [`hep.diagram.FeynmanDiagramSet`], [`routed.apply_feynman_rules()`],
  [The same complete diagrams as `process.generate_diagrams(...)`],
  [`hep.Amplitude`], [`diagrams.to_amplitude()`],
  [The coherent sum of all diagrams],
)

Requests are immutable. Fluent methods such as `request.one_pi()`, `request.snails("massless")`
or `request.exclude_particles([...])` return a refined request and leave the original unchanged.
`request.generate_diagrams()` and `request.amplitude()` jump straight to the end of the staged
path, `generated.apply_feynman_rules()` skips routing, and
`process.cross_section_request(...)` returns the `hep.diagram.CrossSectionRequest` counterpart.

The package root re-exports these entry points together with `UfoLoader`, `SquaredAmplitude`,
`Kinematics`, `FourMomentum`, `TensorReducer`, `IntegralFamily`, `Symbols` and `FeynkitError`.
Everything else lives in a domain submodule:
`hep.model`, `hep.ufo`, `hep.diagram`, `hep.amplitude`, `hep.kinematics`,
`hep.observables`, `hep.energy`, `hep.integrals`, `hep.tensor` and `hep.oneloop`. The
#link("reference/interfaces/")[interface guide] maps each submodule to its reference page.

== A squared matrix element in three calls

The tree-level QED process $e^- e^+ -> mu^- mu^+$ goes from a built-in model to the
textbook unpolarized result. The electron and muon are massless so the answer is the familiar
$overline(|cal(M)|^2) = 2 e^4 (t^2 + u^2) \/ s^2$:

// docs-example: compile feynkit-community-quickstart
```python
from symbolica import S
import symbolica.community.hepkit as hep

model = hep.Model.qed(massless=["e-", "mu-"])
amplitude = model.process(["e-", "e+"], ["mu-", "mu+"]).amplitude(loops=0)

# Average the incoming spins, sum the outgoing ones and close the color slots.
unpolarized = amplitude.squared().sum_spins(average_initial=True).sum_colors()

# Dirac traces and Lorentz contractions, down to scalar products of momenta.
dots = (
    unpolarized.expression()
    .simplify_algebra(gamma=True, epsilon=True)
    .contract(collect_chains=False, collect_traces=False)
    .to_dots()
)

# Replace the scalar products by Mandelstam invariants.
s, t, u = S("s", "t", "u")
kinematics = hep.Kinematics.mandelstam(
    [leg.momentum for leg in amplitude.legs],
    [leg.particle.mass**2 for leg in amplitude.legs],
    [s, t, u],
)
matrix_element = kinematics.apply(dots.to_expression())

e = -model.particle("e-").electric_charge
expected = 2 * e**4 * (t**2 + u**2) / s**2
assert (matrix_element - expected).replace(u, -s - t).together() == 0
print(matrix_element.replace(u, -s - t).together())
```

The three calls are `hep.Model.qed`, `model.process` and `process.amplitude(loops=0)`, which
generates the single $s$-channel photon diagram and sums it coherently into a `hep.Amplitude`.
`massless=["e-", "mu-"]` zeroes the two lepton masses; `fermions=[...]` would also drop the
other charged fermions. The `Amplitude` keeps external spinors as open spin ports, includes
each diagram's overall factor and propagators, and expands named couplings. `squared()` pairs
it with its conjugate, and `sum_spins(average_initial=True)` closes every spin port, dividing by
the four incoming spin states. `leg.momentum` is the unindexed external momentum $P_i$ used in
the dot products, so the same three lines build the kinematics for any $2 -> 2$ process. Flux,
phase space and identical-particle factors stay explicit. The
#link("guides/showcases/amplitudes/")[amplitudes showcase] continues this calculation in a
notebook, and #link("tutorial/")[the tutorial] documents the amplitude conventions.

== A one-loop one-particle-irreducible self-energy

`hep.Model.qcd(quarks=["d"], massless=["d"])` is QCD with a single massless quark flavor in one
call. Selection options are plain keywords of `process.generate_diagrams(...)`. `one_pi=True`
keeps only one-particle-irreducible (1PI) diagrams: no internal propagator may disconnect the
diagram when cut. `snails="massless"` also drops the scaleless four-gluon snail, leaving the
gluon, ghost and quark loops of the one-loop gluon self-energy. `name_prefix="D"` gives every
diagram a canonical name and `threads=4` limits the native workers:

```python
import symbolica.community.hepkit as hep

model = hep.Model.qcd(quarks=["d"], massless=["d"])
gluon = model.process(["g"], ["g"])
self_energy = gluon.generate_diagrams(
    loops=1, one_pi=True, snails="massless", name_prefix="D", threads=4
)
print(self_energy.report)

bubble = self_energy[0]
bubble.validate()
assert bubble.loop_count == 1
numerator = bubble.numerator_expression(in_lmb=True)
denominator = bubble.denominator_expression(in_lmb=True)
weight = bubble.overall_factor_expression(evaluate=True)

restored = hep.FeynmanDiagram.from_json(model, bubble.to_json())
assert restored.name == bubble.name
cff = bubble.integrate_energy(method="cff")
print(cff.to_expression())
```

Strict 1PI also removes tree-level exchanges, so it suits a fixed loop order. Use
`one_pi="loops"` to keep tree diagrams in a range such as `loops=(0, 1)`. For
one-particle-reducible amplitudes, `amputated=True` keeps reducible diagrams but vetoes
self-energy insertions on external legs, tadpoles and snails. Field keywords refine either
choice, for example `one_pi=True, snails="massless"` as above, and `qgraf=["onepi", "nosnail"]`
accepts the QGRAF option names `"onepi"`, `"onshell"`, `"notadpole"` and `"nosnail"`.

The same keywords build reusable specification objects. When several requests share a
selection, create `hep.diagram.TopologyRules.one_pi(snails="massless")`,
`hep.diagram.Restrict(exclude_particles=["u", "d"])` or `hep.diagram.Run(threads=4)` once and
pass them as `topology=`, `restrict=` and `run=`; each group takes either the object or its
keywords, not both. The #link("tutorial/")[tutorial] lists every keyword.

A diagram's numerator, denominator and overall factor are separate Symbolica expressions;
multiply all three, together with `numerator_prefactor_expression()`, for the complete
integrand. `diagram.integrate_energy(method="cff")` and
`diagram.integrate_energy(method="ltd")` construct the two energy representations,
`hep.energy.CffRepresentation` and `hep.energy.LtdRepresentation`. Display either object to
explore its terms, or call `to_expression()` for Symbolica algebra. They share one expression
normalization; the #link("reference/interfaces/")[interface guide] documents the energy
factors, contour convention and separate spatial measure. The
#link("guides/showcases/numerical-integration/")[numerical showcase] compares both
representations in the same convention. Literal `method` overloads preserve the concrete
return type in editors and type checkers.

== Filter diagrams while they are generated

Built-in criteria cover loop orders, coupling orders, particles, vertices and topology. For
anything else, describe the selection as a request and register a Python predicate on it.
`gluon.amplitude_request(loops=1).one_pi().snails("massless")` is the fluent spelling of the
keywords above. Generation calls the predicate on partial states and drops whatever it rejects
before numerators are built:

```python
request = gluon.amplitude_request(loops=1).one_pi().snails("massless")

@request.prune_dressings
def no_quarks(view):
    # Hereditary: once a quark is assigned, every refinement still contains it.
    return all(
        not 1 <= abs(stub.data.pdg_code) <= 6
        for _, _, stub in view.edges()
        if stub is not None
    )

gauge_loops = request.generate_diagrams(name_prefix="D")

quark_request = gluon.amplitude_request(loops=1).one_pi().snails("massless")

@quark_request.select
def has_quark(view):
    # Not hereditary ("contains"), so it runs only on complete diagrams.
    return any(
        stub is not None and 1 <= abs(stub.data.pdg_code) <= 6
        for _, _, stub in view.edges()
    )

quark_loops = quark_request.generate_diagrams(name_prefix="D")
assert len(gauge_loops) + len(quark_loops) == len(self_energy)

# A built-in restriction expresses no_quarks without a Python callback.
pure_gauge = gluon.generate_diagrams(
    loops=1, one_pi=True, snails="massless", exclude_particles=["d"], threads=4
)
assert len(pure_gauge) == len(gauge_loops)
```

Use `@request.prune_skeletons` for conditions on the untyped topology,
`@request.prune_dressings` for conditions on particle assignments and `@request.select`
for anything else. A pruning predicate must stay `False` for every refinement of a rejected
state, so it can express "contains no X" but not "contains X"; put conditions of the second
kind in `select`. Hooks belong to the request object: registering a hook again replaces it,
fluent refinements keep the hooks registered so far, and each decorator returns the original
function. The same predicates can be passed as `prune_skeletons=`, `prune_dressings=` and
`select=` keywords of `process.generate_diagrams(...)`, `process.amplitude(...)` or
`process.amplitude_request(...)`. When a built-in criterion expresses the same condition, for
example `exclude_particles=["d"]` in place of `no_quarks`, prefer it: it avoids the Python
callback overhead. The #link("tutorial/")[tutorial] lists the view methods and threading
controls.

== Count, generate and route in stages

Continuing with the QED model of the first example:

```python
process = model.process(["e-", "e+"], ["mu-", "mu+"])
request = process.amplitude_request(loops=0)
counts = request.count()
assert counts.complete and counts.diagrams > 0
generated = request.generate()  # DiagramSet: no numerators yet
assert len(generated) == counts.diagrams
routed = generated.route(name_prefix="D")  # RoutedSet
diagrams = routed.apply_feynman_rules()  # FeynmanDiagramSet
assert len(diagrams) == len(generated)
amplitude = diagrams.to_amplitude()
```

`model.process(incoming, outgoing)` validates external states against the model. Particle
names, PDG codes, and particles obtained from that model can select those states.
Restrictions belong to the request: pass `only_particles=[...]`, `exclude_particles=[...]`,
`only_vertices=[...]` or `exclude_vertices=[...]` to any `Process` method, chain the request
methods of the same names, or pass a reusable `restrict=hep.diagram.Restrict(...)` with the
same keywords. Allow clauses intersect and exclusions unite; `only_vertices=[]` permits no
interactions.

Every physics request requires a finite loop interval: an integer or `(min, max)` pair
takes the request's own domain (`loops=0` or `hep.diagram.Loops.total(0)` for a tree amplitude,
and `loops=1` or `hep.diagram.Loops.forward(1)` for a forward graph with a two-particle tree cut).
Coupling orders accept plain mappings such as `orders={"QCD": 2}` alongside `hep.diagram.Orders(...)`.
The request methods `orders()`, `restrict()`, `topology()` and `symmetrize()` (and `cuts()` on
a `CrossSectionRequest`) read the current specification when called without an argument and
return a refined request when given one, for example `request.orders({"QED": 2})`.
`request.explain()` describes planning constraints; `request.count()` returns exact generation
totals without constructing numerators. `request.generate()` returns a compact `DiagramSet`,
whose indexing and iteration expose prepared assignments. `generated.route(...)`
finalizes signed geometry and resolves named or ID-keyed loop-momentum bases.
The returned `RoutedSet` supports selection by ID, canonical name, pinned name
and cut before `apply_feynman_rules()` constructs local rules or external projectors.
Numerator options passed to `route()` (either via `hep.diagram.NumeratorOptions(...)` or inline
keywords such as `name_prefix="D"`) are retained for that later operation.
With zero-color filtering enabled, a valid name, pin or forced cut can match at
the routed stage and then disappear during `apply_feynman_rules()`, leaving an empty
diagram set. Unknown keys and stale pins still raise selection errors. Vetoes also resolve
against routed sources before filtering. Numerators are constructed only for the
selected subset, and `zero_numerator_count` counts zeros removed from that subset.
Selection preserves canonical output order and interrupted-generation name semantics.
`request.generate_diagrams(...)` (or `request.generate(numerators=True, ...)`) composes
generation and numerator construction in one call, and `generated.apply_feynman_rules(...)`
constructs numerators from an existing `DiagramSet`; both return a `FeynmanDiagramSet`. Use its
`select`, `group`, and `to_amplitude` methods for those later operations.
Threading, cancellation, and progress belong to `hep.diagram.Run(...)` passed to the operation
(defaulting to `progress="auto"`, which shows Marimo progress bars in notebooks and stays
silent elsewhere); `threads=4` is shorthand for `run=hep.diagram.Run(threads=4)` on every
generating, counting, routing, numerator, selection and grouping call. None of these calls
changes the process or request.

Shared defaults apply no particle, coupling-order, bridge, or cyclic-subgraph restriction.
Self-loops are allowed and zero-flow edges are rejected. Names are not computed by default:
pass `name_prefix="D"` to `generate_diagrams`, `amplitude`, `route` or `apply_feynman_rules`
(or `hep.diagram.NumeratorOptions(name_prefix="D")` to `route` or `apply_feynman_rules`) when
names are needed;
without it `diagram.name` is `None`, including after serialization.

In notebooks, displaying a `Process` renders a compact card pairing the reaction schematic
around a central blob with its MathML reaction, model, PDG signature, and channel summary.
`process.render()` returns a displayable `DiagramView` and accepts typed settings from the
shared graph module, for example
`process.render(config=symbolica.community.graph.RenderSettings(node_radius=5))`.
Use `help(symbolica.community.graph.RenderSettings)` to list the options.
Retain the view and display it so the notebook browser can measure its labels.
Once measurement completes, `view.measured().to_svg()` exports the schematic as
text. Scripts can explicitly request a local browser with
`view.measured(browser="chromium").to_svg()`; strict `measured()` raises while
labels are pending. Alternative final states are drawn separately.

Default `view.snapshot()`, `view.to_svg()` and `view.to_html()` export complete
static output without launching a browser. They reuse completed measurements,
otherwise use optional typst-py outlining when available, otherwise estimated
STIX MathML label bounds. Estimates leave measurement pending. Installing
`anywidget` adds live notebook measurement; earlier snapshots remain immutable.

== Inspect model members

Particle masses and physical electric charges are symbolic expressions. The
particle charge includes its sign and is inferred from photon interaction vertices:

```python
import symbolica.community.hepkit as hep

qed_model = hep.Model.qed()
electron = qed_model.particle("e-")
mass, charge = electron.mass, electron.electric_charge
e = -electron.electric_charge
assert charge == -e
assert electron.charge == -1  # dimensionless charge in units of e
```

The charge accessor uses the normalization of minimal photon–fermion or
photon–scalar vertices, without assuming parameter names. A neutral particle
has zero electric charge even in a model without photon interactions.

Model members display their defining data and expressions, rather than only their names:

```python
qed_model.vertex_rules[0]  # ordered legs, color/Lorentz structures, and coupling terms
qed_model.particle("mu-")  # quantum numbers, mass, width, and antiparticle
print(qed_model.vertex_rules[0])  # a complete plain-text summary
```

The same rich and plain-text printers cover `model.parameters`, `model.couplings`,
`model.lorentz_structures`, `model.propagators`, `model.functions`, and `model.form_factors`.
In a notebook, end a cell with a single member to display it; in a terminal, iterate and
`print` the members or use `pprint` on the list.

#callout("Keep the same Symbolica kernel", [
  Numerators are Spenso `TensorExpression` values, subclasses of Symbolica's `Expression`
  with an ordered tensor interface; CFF expressions are ordinary `Expression` values. Algebraic
  methods such as `expand_num()` and `collect_factors()` preserve the tensor type.
  Inherited Symbolica methods remain available directly. Use `to_expression()` to explicitly
  discard the tensor interface and select ordinary expression behavior. The FeynKit module
  must share `symbolica.core` with Spenso, Idenso, and other community modules; independently
  linking a second Symbolica extension breaks that ownership contract.
])

== Exact particle quantum numbers

`Particle.charge` is a Symbolica expression backed by Rust's `Rational`.
JSON stores exact integers and fractions as strings, such as `"-1"` and `"2/3"`.
For string inputs, `Model.from_json` accepts integers and fractions. When
reading a JSON file, `UfoLoader.load` also accepts exact decimal and exponent
spellings such as `"0.5"` and `"1e-3"`.

// docs-example: compile
```python
from symbolica import E, S
import symbolica.community.hepkit as hep

charm = hep.Model.standard_model().particle("c")
assert charm.charge == E("2/3")
assert charm.y_charge == E("1/3")
assert charm.y_charge_right == E("4/3")
assert charm.weak_isospin == E("1/2")
assert charm.weak_isospin_right == E("0")
assert charm.mass == S("UFO::MC")
```

Hypercharge follows $Q = T_3 + Y/2$, as in the
#link("https://pdg.lbl.gov/2025/reviews/rpp2025-rev-standard-model.pdf")[PDG electroweak review].
For fermions, `y_charge` and `weak_isospin` refer to the left-handed component;
`y_charge_right` and `weak_isospin_right` refer to the right-handed component.
Charge conjugation exchanges chirality and reverses the charges: the positron
has left/right hypercharges $2, 1$ and weak-isospin components $0, 1/2$.
`None` means missing metadata, an absent chiral field, or a state without a
definite hypercharge. In particular, the SM has no right-handed neutrino field,
and the neutral real Higgs and Goldstone fields are not hypercharge eigenstates.
Weak isospin is derived from the model's charges, without a PDG-code lookup.

The UFO adapter preserves `Y`, `YRight`, and the optional `charge_exact`
attribute. Integers and fraction strings in those attributes stay exact.
Finite integer-valued floats are accepted. For a fractional float of magnitude
below 4096, the loader uses a fraction with denominator at most $10^6$ only
if it rounds back to exactly the input float. This recovers `2/3` from the
usual UFO expression `charge = 2/3`. Supply other fractions as exact strings.

For serialized model JSON, fractional numeric literals use the same recovery
rule. Integer-valued floating-point literals must have magnitude at most
$2^53 - 1$. Integer JSON tokens in the signed or unsigned 64-bit range and
exact fraction strings retain their values. Export writes the charge as an
exact string.

`mass` returns exact zero for the UFO `ZERO` parameter and a symbol
for every other mass parameter, including parameters whose current value is
zero. The shipped SM values match `restrict_default.json`: electron, muon,
and charm masses and their Yukawa inputs are zero, and the CKM matrix is
identity. These are parameter-card choices; the complete particle and vertex
content is retained. The disk JSON, fixture, and embedded model share the
same Feynman-gauge propagators, Goldstone flags, and Lorentz structures.

== Version and keys of a model file

A model file is one JSON object. It may name the version of its format with
`schema_version`; a file without this key has version 1. `Model(path)` and
`Model.from_json` read versions 1 and 2, `UfoLoader.load` reads version 1, and all
refuse any other version. They also refuse an unknown or repeated key on the model
object or on one of its entries, so a misspelled optional key cannot silently leave
its default in place:

// docs-example: compile
```python
import symbolica.community.hepkit as hep

text = hep.Model.standard_model().to_json()
misspelled = text.replace('"y_charge_right"', '"y_charge_rigth"', 1)
try:
    hep.Model.from_json(misspelled)
except hep.model.ModelError as error:
    assert "unknown field `y_charge_rigth`" in str(error)
else:
    raise AssertionError("the misspelled key was accepted")
```

Correct a misspelled key, keep private notes outside the file, and read a file of a
later version with a build that knows it. The keys `raw_ufo` and `raw_ufo_error`,
which `ufo_model_loader` may add, are accepted and not kept, and `to_json` does not
write them. FeynKit does not check what they contain. The Python
loader does when `UfoLoader.load` reads a JSON file, and it refuses a `raw_ufo` of another
version or layout.

In a file of either version, a Lorentz structure, a propagator or a colour structure must not
contain `Bar(...)` or `Hat(...)`, which other programs write for a part of an index. This is not
the notation for a part of an index here, so `Metric(Bar(-1), 3)` would be read as a metric with an
index named `Bar(-1)`. A function or form factor of that name in the file is not affected.

`UfoLoader.load` checks a JSON file before the Python loader rewrites it, and leaves
its values to that loader. The loader does not keep every accepted key of such a file: it
drops `covariant_cut_multiplets`, a Goldstone flag spelled `goldstone` or `GoldstoneBoson`
instead of `goldstoneboson`, and the particle labels `typstname` and `antitypstname`.
`Model(path)` keeps them all. A file of version 2 is refused on this route, because the
loader would drop the keys of that version: read it with `Model(path)`.

The output of the Python loader follows the same rule as a file: if an installed loader
writes a key that this build does not know, the error names the key and, if it can be
found, the version of the loader.

=== Version 2: the order of anticommuting legs

A vertex rule states the coefficient of a monomial of fields. Fermion and ghost fields
anticommute, $psi overline(psi) = -overline(psi) psi$, so the sign of the coefficient
depends on their order. In a version 1 file, a rule with one antiparticle and one particle
is read as the coefficient of the monomial with the antiparticle first, wherever it stands
in `particles`. For a fermion this is $overline(psi) psi$. The labels in `particles` say
what a leg is. First the self-conjugate legs are set apart. Of the others, those with a
negative PDG code are antiparticles, and the rest are particles.

A version 2 file says which order it means. The key `grassmann_order` of a vertex rule lists
the positions of its anticommuting legs in `particles`, counted from 0, in the order of the
monomial. It names each of these legs once.

// docs-example: compile
```python
import json
import symbolica.community.hepkit as hep

file = json.loads(hep.Model.qed(fermions=["e-"]).to_json())
[rule] = file["vertex_rules"]
assert rule["particles"] == ["e+", "e-", "a"]

file["schema_version"] = 2
rule["grassmann_order"] = [0, 1]  # the coefficient for e+ before e-, as in version 1
model = hep.Model.from_json(json.dumps(file))
assert model.vertex_rules[0].coupling_sign == 1

rule["grassmann_order"] = [1, 0]  # the same coefficient for e- before e+
model = hep.Model.from_json(json.dumps(file))
assert model.vertex_rules[0].coupling_sign == -1
```

FeynKit uses the coefficient of a rule for one fixed order: antiparticles, then
self-conjugate legs, then particles, and legs of one kind as they stand in `particles`.
`coupling_sign` is the sign of the permutation from the stated order to that one. The
numerator that FeynKit builds for a vertex contains it. `couplings` does not: it stays as the
file states it.

For ghosts, the propagator says which field plays the antiparticle. The fixed order,
antiparticle before particle, belongs to a propagator that is the contraction of the particle
field with the antiparticle field, in this order. For a fermion, this is $psi$ with
$overline(psi)$. For an action with the quadratic ghost term $overline(c) (p^2 - M^2) c$, the
propagator `i/(p^2-M^2)` is the contraction of the ghost with the antighost, so the antighost
plays the antiparticle. If this term has the other sign in your action, put the minus sign in
the ghost propagator's `numerator` and keep the denominator `p^2-M^2`. FeynKit builds the
denominator of a diagram from the momentum and mass.

- In a new file, give the negative PDG code to the antighost. Then `grassmann_order` is the
  order of the fields in the monomial of the action, for ghosts as for fermions.
- In the Standard Model file, the labels are the other way round. The label `ghG`, with the
  positive code, stands for the antighost, and the propagator is still `i/(p^2-M^2)`.
  There, the coefficient of the monomial "antighost, ghost" goes with the order that has the
  negative code first. For the rule `V_35` with the legs `["ghG", "ghG~", "g"]`, this is
  `[1, 0]` with the coefficient of the file. The same interaction is `[0, 1]` with the
  opposite coefficient. The section "Ghost slot dictionary" of the
  #source-link("docs/architecture/sm-conventions-audit.typ", label: "Standard Model conventions audit")
  says which field each ghost label stands for. The coefficients given there are those of the
  file.

The fermion sign of a graph, `sign`, its overall factor and the weight of a count,
`physical_weight`, do not contain the `coupling_sign` of its rules. For a rule with one
antiparticle and one particle, they are the same for both ways to write it. If you
multiply one of them with the couplings of the graph yourself, multiply with
`coupling_sign` too. A weight is a sum over graphs, so this works for it only if all these
graphs have the same product of couplings and signs.

After grouping, the overall factor also contains the numerators of the other graphs of the
group, divided by the numerator that is kept. These ratios have the right signs, and with
`"up_to_scalar"` they can contain couplings. The couplings of the graph that is kept still
need `coupling_sign`.

- The key is compulsory in version 2 for every rule with two or more anticommuting legs,
  because a missing order would be a silent sign. The error lists all rules that lack it,
  each with the order that version 1 reads, if there is one. There is none if two legs are of
  one kind, for example two particles. A wrong order is reported before missing ones.
- To convert a file of version 1, set `"schema_version": 2` and state the orders that the
  error gives. For the rules without an order in the error, state the antiparticles, then
  the self-conjugate legs, then the particles, each kind as it stands in `particles`. Then
  `coupling_sign` is 1 for every rule, and a graph that you wrote by hand keeps its value.
  Then follow "Version 2: declared names" below. Declare the missing names, and rename a parameter,
  a coupling, a function or a form factor if its name is built in or two of them have it. In
  version 1, an expression with a built-in name used the built-in symbol. Particles, orders and
  structures can keep their names. If an expression contains a coupling, write out
  the expression of that coupling there. Then check the orders of every coupling whose value or
  whose structures depend on it: they are those of the complete expression. Add what is missing,
  and make one coupling for each term if the terms have different orders.
  The converted model has another fingerprint, so graphs that were saved as JSON or as
  annotated DOT with the old model cannot be read with it.
- A version 1 file that contains the key is refused.
- FeynKit defines the fermion sign of a graph for two kinds of rules: a rule without
  anticommuting legs, and a rule with exactly one antiparticle and one particle. Other
  rules, for example with four fermions or with a self-conjugate fermion, are loaded from a
  version 2 file. If generation, counting or routing meets a graph with one of them, the
  request ends with an error that names the rule. In a version 1 file these rules behave as
  before.
- FeynKit computes the fermion sign along lines that run from an antiparticle leg to a
  particle leg. For two self-conjugate legs, it has no rule for the direction of the line and
  the matching form of the spinor structure. This is why it refuses a graph with such a rule
  from a version 2 file.
- A graph that you write yourself states its own overall factor, or has the factor 1, so it is
  not refused for its fermion sign. The fermion sign in this factor is the one for the fixed
  order above, and not for the order that a rule states. FeynKit puts `coupling_sign` into each
  vertex that it builds. If you write the numerator of a vertex yourself, it must be the one
  for the fixed order too: if you take the coupling from the file, multiply it with
  `coupling_sign`.
- A model keeps the version of its file, `Model.schema_version`, and `to_json` writes
  version 2 as the first key.

=== Version 2: counterterm rules

A model file can contain counterterms beside the rules of the Lagrangian. Three keys of
version 2 describe them, and two more their poles, see below:

#table(
  columns: (auto, auto, 1fr),
  table.header([*Entry*], [*Key*], [*Meaning*]),
  [Vertex rule], [`role`], [`"tree"`, the default, `"ct_finite"` for a finite counterterm, or `"ct_singular"` for one with poles.],
  [Vertex rule], [`loop_order`], [Number of loops of the diagrams that the counterterm belongs to. It is 0, the default, for the role `"tree"`, and at least 1 for a counterterm.],
  [Coupling order], [`kind`], [`"coupling"`, the default, or `"loop_counterterm"` for the order that counts the loops of counterterms. A model has at most one such order, with any name.],
)

A counterterm states its loop order twice, as `loop_order` and as the power of the
`loop_counterterm` order in each of its couplings. The two are compared when the file is read,
and a disagreement is an error that names the rule and the coupling. A rule of role `"tree"`
has the power 0. A file of version 1 with one of these keys is refused, and so is every other
word for `role` or `kind`.

The order selects the counterterms of a request. *It is 0 unless the request names it*, so a
request that does not mention counterterms has none:

// docs-example: compile
```python
import json
import symbolica.community.hepkit as hep

file = json.loads(hep.Model.phi4().to_json())
[tree] = file["vertex_rules"]
file["schema_version"] = 2
file["orders"].append(
    {"name": "CT", "expansion_order": 99, "hierarchy": 1, "kind": "loop_counterterm"}
)
file["couplings"].append(
    {
        "name": "GC_CT",
        "expression": "-1𝑖*lam^2",
        "value": None,
        "orders": [["SCALAR", 2], ["CT", 1]],
    }
)
file["vertex_rules"].append(
    {**tree, "name": "V_CT", "couplings": [["GC_CT"]], "role": "ct_finite", "loop_order": 1}
)
model = hep.Model.from_json(json.dumps(file))
assert model.vertex_rule("V_CT").role == "ct_finite"

process = model.process(["phi", "phi"], ["phi", "phi"])
trees = process.generate_diagrams(loops=0)
assert [vertex.interaction for vertex in trees[0].vertices] == [tree["name"]]
assert trees.report.omitted_counterterms == ["V_CT"]

counterterms = process.generate_diagrams(loops=0, orders={"CT": 1})
assert [vertex.interaction for vertex in counterterms[0].vertices] == ["V_CT"]
```

- The report of a generation and the counts list the rules that were left out in this way.
  `explain()`, warnings and the HTML cards of the report and the counts show up to five names and
  the number of the others. All of them are silent if the request bounds the order itself, for
  example with `{"CT": 0}`.
- A list of allowed rules, `only_vertices`, is an error if one of them is left out only because the
  request does not name the order. So is naming another order that only counterterms carry if at
  least one of them is left out in this way, unless its maximum is 0 or it stands only in the
  perturbative orders, with power 0. Ask for a power of the order, set it to 0, or select rules of
  role `"tree"`. A rule that a restriction or another bound of the request excludes by itself is not
  left out in this sense: it is not listed and causes neither of these errors.
- The loop order is never added to the number of loops. The counterterm diagrams for an
  amplitude with two loops are those with one loop and `CT` equal to 1, and those without a loop
  and `CT` equal to 2: request each number of loops with its power.
- A bound in `orders` of a cross section applies to the whole forward graph: `{"CT": 1}` has one
  counterterm on one side of the cut. To bound each side, put the order in the `CutAmplitude` of
  `cuts`. In the text form of a process, `CT^2==1` is the first and `CT==1` the second. The order
  cannot be a perturbative one. The text does not distinguish case, so no other order of the
  model may have the same name up to case.
- A rule with one or two legs adds no loop, so the number of loops does not bound how many of them a
  diagram has. Without `max_vertices`, a bound follows from the number of loops if each such rule
  has a nonzero power of an order with a maximum, except rules that are left out by default or that
  a selection of rules or particles excludes. If no bound follows, the request is refused, or has no
  diagrams because an external particle is left without a rule. For the order of the counterterms
  every maximum counts. For another order only one for the whole graph does, in `orders` or in the
  squared orders of a cross section; one in the `CutAmplitude`, or in the squared orders of an
  amplitude, does not, even if it excludes the rule by itself. The bound on the vertices that
  follows must not be above 64. A stated `max_vertices` is not narrowed by these maxima, so a wide
  one makes the search slower.
- `self_energies`, `leg_insertions` and `TopologyRules.amputated()` remove only insertions with
  a loop, so a counterterm with two legs stays on an external leg, next to a propagator that
  diverges on shell if the two particles of the rule have the same mass. Leave such a rule out with
  `exclude_vertices`, which removes it from internal lines as well, or drop only these diagrams with
  a `select` hook.
- FeynKit does not check that a finite counterterm belongs to the subtraction in use, and
  `expansion_order` of an order has no effect on a request.
- Grouping never puts diagrams with different powers of the order that counts the loops of
  counterterms into one group. The vertex of a counterterm can be a multiple of that of a tree
  rule, and the sum of the two diagrams would be a diagram of the tree rules times a factor, in
  which nothing shows the counterterm.
- A run has the same name and settings for a file with and without counterterm rules. Keep the
  file with the results.

=== Version 2: declared names

A file of version 2 declares the names in the expressions of its couplings, parameters and
functions, and the scalar factors of its structures. Version 1 has no such check, because old files
may contain names that nothing defines.

- Such a name is a parameter, a function with its arguments, a form factor or, in the expression of
  a function, one of its arguments. A coupling can also have the regulator, see "Version 2: poles
  and the regularization" below.
- The other factors of a structure are tensors with their indices. In a Lorentz structure, these are
  `Identity`, `IdentityL`, `Gamma`, `Gamma5`, `ProjM`, `ProjP`, `Sigma`, `C`, `Metric`, `PSlash`,
  `Epsilon` and the momentum `P`; in a color structure, `Identity`, `Epsilon`, `EpsilonBar`, `T`,
  `f`, `d`, `T6`, `K6` and `K6Bar`.
- A built-in name, such as `pi` or `sqrt`, needs no declaration, but it must have a value there:
  `sqrt(2)`, not `sqrt`. Write it without `UFO::`.
- The function `complexconjugate` of UFO is read as `conj` in the expression of a parameter or a
  coupling, and needs no declaration there. In a structure or a function, write `conj`.
- The names of indices are free, and so are those in propagators and form factors. A misspelled name
  is not found there.
- No expression has the name of a coupling, because nothing would see the orders of that coupling
  there. This holds for propagators, form factors and indices too. The momentum `P(1)` is not a
  coupling `P`.
- Each name belongs to one entry: a parameter, a coupling, a function and a form factor cannot
  have the same name.
- None of these four has a built-in name, such as `pi`, `gamma` or `zeta`: in an expression, that is
  always the built-in symbol. Their names have no namespace, as in `a::b`, but a function, its
  arguments and a form factor may have `UFO::`, which the model leaves out.
- UFO defines `sec`, `csc`, `asec` and `acsc` with an expression. Here they are built in. Leave them
  out, or set their `expression` to `null`. The same is true for every other built-in function in
  `functions` that has a value, such as `tan`. Its name may have `UFO::` or `symbolica::` in front, and
  it needs as many arguments as the built-in one. A function with the name of one without a value,
  such as `arg`, needs another name.
- A function or a form factor does not have the name of a tensor or an index: `P`, `idx`, `dummy` or
  one of the tensors above. The arguments of a function differ from each other and from the
  couplings. An argument has no built-in name, and it does not end in `_`.
- Some names have a meaning of their own. Only a parameter can have the name `ZERO`, and it must be
  zero. No function and no form factor has the name `Slash`, `complex` or `complexconjugate`, but the
  function `complexconjugate` of UFO may stay in `functions`, with one argument and with
  `expression` set to `null`. Write `1𝑖` for `complex(0,1)`. If a parameter has the name `P`, no
  propagator can have `P` without arguments, because that is its momentum: rename the parameter.
- Symbolica changes an expression while it reads it: a term such as `0*typo` is gone, and
  `cos(arg(x))` is `cos(x)`. A wrong name that is lost in this way is not found.
- `coeff(...)` is an error, because it is one number that hides the names in it. A number without a
  value, such as `1/0`, is an error too, but not in a propagator: the numerator of a massive vector
  in the unitary gauge has $1\/M^2$, also if a restriction sets $M = 0$.
- `orders` of a coupling has each order once.
- A function that the importer of a UFO model leaves as a call, for example `reglogp`, must be
  declared in `functions`.

=== Version 2: poles and the regularization

The counterterms of dimensional regularization have poles in $epsilon$, where the dimension is
$d = 4 - 2 epsilon$. `regularization` of the model names $epsilon$, `laurent` of a coupling states
the coefficient of each of its powers, and a rule with poles has the role `"ct_singular"`. For
$cal(L) = -lambda phi^4 \/ 4!$ and one loop, with the `file` of the example above:

// docs-example: compile
```python
file["regularization"] = {"epsilon": "eps"}
file["couplings"].append(
    {
        "name": "GC_POLE",
        "expression": "-3𝑖*lam^2/(32*pi^2*eps)",
        "laurent": {"variable": "eps", "terms": {"-1": "-3𝑖*lam^2/(32*pi^2)"}},
        "orders": [["SCALAR", 2], ["CT", 1]],
        "value": None,
    }
)
file["vertex_rules"].append(
    {
        **tree,
        "name": "V_POLE",
        "couplings": [["GC_POLE"]],
        "role": "ct_singular",
        "loop_order": 1,
    }
)
model = hep.Model.from_json(json.dumps(file))
assert list(model.coupling("GC_POLE").laurent) == [-1]
assert model.regularization == {"epsilon": "eps", "scheme": None}

process = model.process(["phi", "phi"], ["phi", "phi"])
counterterms = process.generate_diagrams(loops=0, orders={"CT": 1})
rules = sorted(diagram.vertices[0].interaction for diagram in counterterms)
assert rules == ["V_CT", "V_POLE"]
```

- The poles of a counterterm and its finite part are two rules. The couplings of a rule of role
  `"ct_singular"` have negative powers of $epsilon$ alone, and none below minus its `loop_order`.
  Those of the roles `"tree"` and `"ct_finite"` have no power but 0. A coupling without `laurent`
  has the power 0.
- The terms add up to `expression` exactly, or the file is refused. Write numbers in the same way
  in both: `0.33` is not `1/3`, and $1\/(2 x + 2 y)$ is compared with $1\/(2 (x + y))$ as another
  expression.
- An expression that has $epsilon$ needs `laurent` with a power other than 0. Write a finite
  coupling without $epsilon$, also if it would cancel as in $(epsilon x + epsilon) \/ epsilon$.
- Only the expression of a coupling can have $epsilon$: not a parameter, a function, a form factor,
  a structure or a propagator.
- The name of $epsilon$ is plain, not built in, and not that of a tensor or an index, such as
  `Epsilon` or `d`. It has no other meaning, as `ZERO`, `Slash`, `complex` and `complexconjugate`
  have, nor in the text of a graph, as `dim`, `dim_hat`, `Nc`, `mUV`, `eid`, `source`, `sink`, `in`
  and `out`. No parameter, coupling, function or form factor has it, and no argument of a function.
- A term that expands to zero, with the parameters as independent symbols, a power that stands
  twice, `laurent` without `regularization` or with another `variable`, and a `value` beside a pole
  are errors. The definitions and the values of the parameters are not used, so a term that they
  make zero is accepted. A restriction that makes every term zero does not remove the rule.
- `regularization` can also have a `scheme`: the treatment of $gamma_5$ and of the Lorentz indices
  that the counterterms belong to. The only one that has a name here is `"BMHV"`, the scheme of
  Breitenlohner, Maison, 't Hooft and Veltman. It does not say which finite counterterms were
  chosen, nor how the poles are subtracted, for example in MS or in MS-bar. Say this where you
  describe the file.
- *Nothing checks whether the counterterms of a file fit the loop diagrams that they are added to.*
  If the file states a scheme, GammaLoop refuses a graph with a counterterm where it subtracts,
  renormalizes or evaluates a vacuum graph; an integrand without a subtraction is built. If it
  states none, GammaLoop computes the finite counterterms as they are.
- A coupling with a power of $epsilon$ other than 0 has no number: `Coupling.value` raises an error,
  and an evaluation leaves it out. Its diagrams keep the name of the coupling in their numerators.
  GammaLoop refuses them. `Coupling.laurent` has the terms, and `Model.regularization` the scheme and
  the name of $epsilon$, which is real in the square of an amplitude.
- A request selects the poles together with the finite counterterms of the same loop order. Leave
  the rules of one role out with `exclude_vertices`.

Try the #link("guides/showcases/first-diagram/")[interactive first-diagram showcase] or choose
a component from the #link("guides/showcases/")[notebook gallery].

Continue with #link("tutorial/")[model inspection and generation], the
#link("guides/tensor-reduction/")[tensor selector example], or
#link("guides/notebooks/")[notebook rendering]. The complete signature and docstring inventory
is in the #link("reference/python/feynkit-community/")[Python API reference], with one page
per domain submodule (for example #link("reference/python/hepkit-diagram/")[`hep.diagram`] and
#link("reference/python/hepkit-amplitude/")[`hep.amplitude`]).
]
