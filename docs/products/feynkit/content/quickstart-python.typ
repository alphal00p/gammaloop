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

A calculation always follows the same five objects:

#table(
  columns: (auto, 1fr, 1fr),
  table.header([Object], [Created by], [What it holds]),
  [`hep.Model`], [`hep.Model.qed()`, `hep.Model.qcd()`, `hep.UfoLoader`, JSON],
  [Particles, parameters, couplings and vertex rules],
  [`hep.Process`], [`model.process(incoming, outgoing)`],
  [Validated external states],
  [`hep.diagram.Request`], [`process.amplitude(...)` or `process.cross_section(...)`],
  [Loop order, coupling orders, restrictions, topology rules and filters; no work is done yet],
  [`hep.diagram.BuiltDiagramSet`], [`request.build()`],
  [Complete diagrams with numerators, a generation report and interference rules],
  [`hep.FeynmanDiagram` / `hep.Amplitude`], [indexing the set / `built.into_amplitude()`],
  [One diagram's expressions and graph, or the coherent sum of all diagrams],
)

`request.build()` is the one-call path. Two optional staged entry points let you look before
paying for numerators: `request.generate()` returns a compact `hep.diagram.DiagramSet`
(topologies and particle assignments, no numerators), and `generated.route()` returns a
`hep.diagram.RoutedSet` with momentum routing and canonical names, ready for selection before
`routed.numerators()` builds the same `BuiltDiagramSet`. `request.count()` gives exact totals
without building anything.

The package root re-exports these entry points together with `UfoLoader`, `SquaredAmplitude`,
`Kinematics`, `FourMomentum`, `TensorReducer`, `IntegralFamily`, `Symbols` and `FeynkitError`.
Everything else lives in a domain submodule:
`hep.model`, `hep.ufo`, `hep.diagram`, `hep.amplitude`, `hep.kinematics`,
`hep.observables`, `hep.energy`, `hep.integrals`, `hep.tensor` and `hep.oneloop`. The
#link("reference/interfaces/")[interface guide] maps each submodule to its reference page.

== A squared matrix element in three calls

The tree-level QED process $e^- e^+ -> mu^- mu^+$ goes from a built-in model to the
textbook unpolarized result. Masses are set to zero so the answer is the familiar
$overline(|cal(M)|^2) = 2 e^4 (t^2 + u^2) \/ s^2$:

// docs-example: compile feynkit-community-quickstart
```python
from symbolica import S
import symbolica.community.hepkit as hep

model = hep.Model.qed().with_massless(["e-", "mu-"])
process = model.process(["e-", "e+"], ["mu-", "mu+"])
diagrams = process.amplitude(loops=0).build(naming="D")
amplitude = diagrams.into_amplitude()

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

The three generation calls are `model.process`, `process.amplitude(loops=0)` and
`request.build`; `into_amplitude()` sums the single $s$-channel photon diagram coherently. The
`Amplitude` keeps external spinors as open spin ports, includes each diagram's overall factor
and propagators, and expands named couplings. `squared()` pairs it with its conjugate, and
`sum_spins(average_initial=True)` closes every spin port, dividing by the four incoming spin
states. `leg.momentum` is the unindexed external momentum $P_i$ used in the dot products, so
the same three lines build the kinematics for any $2 -> 2$ process. Flux, phase space and
identical-particle factors stay explicit. The
#link("guides/showcases/amplitudes/")[amplitudes showcase] continues this calculation in a
notebook, and #link("tutorial/")[the tutorial] documents the amplitude conventions.

== A one-loop one-particle-irreducible diagram

`hep.diagram.TopologyRules.one_pi()` keeps only one-particle-irreducible (1PI) diagrams:
no internal propagator may disconnect the diagram when cut. For the one-loop photon
self-energy it leaves one fermion bubble per charged flavour of the QED model:

```python
import symbolica.community.hepkit as hep

model = hep.Model.qed()
vacuum_polarization = model.process(["a"], ["a"]).amplitude(
    loops=1,
    topology=hep.diagram.TopologyRules.one_pi(),
)
bubbles = vacuum_polarization.build(naming="D")
print(bubbles.report)

bubble = bubbles[0]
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
`hep.diagram.TopologyRules(bridges=hep.diagram.Bridges.one_pi_in_loops())` to keep tree
diagrams in a range such as `loops=(0, 1)`. For one-particle-reducible amplitudes,
`hep.diagram.TopologyRules.amputated()` keeps reducible diagrams but vetoes self-energy
insertions on external legs, tadpoles and snails.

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
anything else, register a Python predicate on the request. Generation calls it on partial
states and drops whatever it rejects before numerators are built:

```python
request = model.process(["a"], ["a"]).amplitude(
    loops=1,
    topology=hep.diagram.TopologyRules.one_pi(),
)

@request.prune_dressings
def leptons_only(view):
    # Hereditary: once a quark is assigned, every refinement still contains it.
    return all(
        abs(stub.data.pdg_code) in (11, 13, 15, 22)
        for _, _, stub in view.edges()
        if stub is not None
    )

@request.select
def has_tau(view):
    # Not hereditary ("contains"), so it runs only on complete diagrams.
    return any(
        stub is not None and abs(stub.data.pdg_code) == 15
        for _, _, stub in view.edges()
    )

tau_bubble = request.build(naming="D")
assert len(tau_bubble) == 1
```

Use `@request.prune_skeletons` for conditions on the untyped topology,
`@request.prune_dressings` for conditions on particle assignments and `@request.select`
for anything else. A pruning predicate must stay `False` for every refinement of a rejected
state, so it can express "contains no X" but not "contains X"; put conditions of the second
kind in `select`. Registering a hook again replaces it, and each decorator returns the original
function. The same predicates can be passed as `prune_skeletons=`, `prune_dressings=` and
`select=` keywords of `process.amplitude(...)`. When a built-in criterion expresses the same
condition, for example `hep.diagram.Restrict().exclude_particles(["u", "d"])`, prefer it:
it avoids the Python callback overhead. The #link("tutorial/")[tutorial] lists the view
methods and threading controls.

== Count, generate and route in stages

```python
process = model.process(["e-", "e+"], ["mu-", "mu+"])
request = process.amplitude(loops=0)
counts = request.count()
assert counts.complete and counts.diagrams > 0
generated = request.generate()
assert len(generated) == counts.diagrams
routed = generated.route(naming="D")
built = routed.numerators()
assert len(built) == len(generated)
```

`model.process(incoming, outgoing)` validates external states against the model. Particle
names, PDG codes, and particles obtained from that model can select those states.
Restrictions belong to the request: pass `restrict=hep.diagram.Restrict().only_vertices([...])`
or `.exclude_particles([...])` to `process.amplitude(...)` or `process.cross_section(...)`.
Allow clauses intersect and exclusions unite; `.only_vertices([])` permits no interactions.

Every physics request requires a finite loop interval: an integer or `(min, max)` pair
takes the request's own domain (`loops=0` or `hep.diagram.Loops.total(0)` for a tree amplitude,
and `loops=1` or `hep.diagram.Loops.forward(1)` for a forward graph with a two-particle tree cut).
Coupling orders accept plain mappings such as `orders={"QCD": 2}` alongside `hep.diagram.Orders(...)`.
`request.explain()` describes planning constraints; `request.count()` returns exact generation
totals without constructing numerators. `request.generate()` returns a compact `DiagramSet`,
whose indexing and iteration expose prepared assignments. `generated.route(...)`
finalizes signed geometry and resolves named or ID-keyed loop-momentum bases.
The returned `RoutedSet` supports selection by ID, canonical name, pinned name
and cut before `numerators()` constructs local rules or external projectors.
Numerator options passed to `route()` (either via `hep.diagram.NumeratorOptions(...)` or inline
keywords such as `naming="D"`) are retained for that later operation.
With zero-color filtering enabled, a valid name, pin or forced cut can match at
the routed stage and then disappear during `numerators()`, leaving an empty built
set. Unknown keys and stale pins still raise selection errors. Vetoes also resolve
against routed sources before filtering. Numerators are constructed only for the
selected subset, and `zero_numerator_count` counts zeros removed from that subset.
Selection preserves canonical output order and interrupted-generation name semantics.
`request.build(...)` composes generation and numerator construction in one call (and
`generated.build(...)` builds from an existing `DiagramSet`), returning a `BuiltDiagramSet`;
use its `select`, `group`, and `into_amplitude` methods for those later operations.
Threading, cancellation, and progress belong to `hep.diagram.Run(...)` passed to the operation
(defaulting to `progress="auto"`, which shows Marimo progress bars in notebooks and stays
silent elsewhere). None of these calls changes the process or request.

Shared defaults apply no particle, coupling-order, bridge, or cyclic-subgraph restriction.
Self-loops are allowed and zero-flow edges are rejected. Names are not computed by default:
pass `naming="D"` (or `hep.diagram.NumeratorOptions(naming=hep.diagram.Naming.named("D"))`)
to `route` or `build` when names are needed; without it `diagram.name` is `None`, including
after serialization.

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

Try the #link("guides/showcases/first-diagram/")[interactive first-diagram showcase] or choose
a component from the #link("guides/showcases/")[notebook gallery].

Continue with #link("tutorial/")[model inspection and generation], the
#link("guides/tensor-reduction/")[tensor selector example], or
#link("guides/notebooks/")[notebook rendering]. The complete signature and docstring inventory
is in the #link("reference/python/feynkit-community/")[Python API reference], with one page
per domain submodule (for example #link("reference/python/hepkit-diagram/")[`hep.diagram`] and
#link("reference/python/hepkit-amplitude/")[`hep.amplitude`]).
]
