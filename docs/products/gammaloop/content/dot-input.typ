#import "../../shared.typ": callout, boundary, product-link, source-link

#let dot-input = [
= GammaLoop DOT input

GammaLoop imports Feynman graphs from Graphviz `digraph` files. The generic DOT syntax and parser
behavior are covered in Linnet's #product-link("linnet", page: "guides/dot-input/", label: "DOT input and graph indices");
this page records GammaLoop's physics contract.

== How GammaLoop reads DOT

`import graphs PATH` reads every `digraph` of a DOT file, or of every `.dot` file in a directory
in file-name order; `import graphs --inline-dot '<DOT>'` reads a string instead. GammaLoop reads
each graph with FeynKit's DOT importer, the one behind `FeynmanDiagram.from_dot`, against the
active model. It accepts two dialects: the compact physics DOT this page describes, and the
annotated DOT written by FeynKit's `FeynmanDiagram.to_dot()`. The annotated dialect is
recognized by its graph attribute `model_fingerprint`, which must match the active model; the
diagram is then restored exactly, including its loop momentum basis and physical cuts.

FeynKit matches particles and interactions, sews cross-section initial states, finds physical
cuts and routes momenta. It then applies the model's Feynman rules to every factor the input
omits: each vertex takes its interaction's vertex factor, each internal edge its propagator
numerator, and the graph the external-state projector built from the polarization vectors and
spinors of its external particles. A vertex or internal-edge `num`, or a graph `projector`,
replaces the corresponding factor; it must use the tensor indices of the model's rules, described
under Numerators and loop bases. GammaLoop refuses a graph whose numerators, projector and
factors together leave a tensor index uncontracted, apart from the colour indices of external
legs. It finally applies the attributes FeynKit does not
interpret: `group_id`, `is_group_master`, `params` and `threshold_counterterms` on the graph,
`dod` on vertices, and `name`, `dod`, `momtrop_edge_power` and `vakint_edge_power` on
edges, together with the `dod_autogen` marker of a full export, whose `dod` must equal the
value GammaLoop generates. The markers `name_autogen` and `num_autogen` of earlier exports are
no longer read and produce a warning. Any other attribute, in compact or annotated DOT and apart from Graphviz presentation attributes, produces
a warning that suggests the canonical spelling of a likely typo or older alias.

== Explore a DOT diagram

Edit an amplitude or cross-section diagram with FeynKit. The notebook parses compact model-aware DOT
into a `FeynmanDiagram` and uses its interactive renderer for the preview.

The notebook loads automatically when it comes into view. The first run downloads Python
and the example packages.

#context if target() == "html" {
  html.elem("div", attrs: (
    class: "live-notebook",
    "data-notebook": "physics_render_settings",
    "aria-label": "Physics DOT rendering notebook",
  ))[
    #html.elem("p", attrs: (class: "live-notebook-fallback"))[
      Enable JavaScript to edit this example here, or open the
      #source-link("crates/linnet-py/examples/physics_render_settings.py", label: "notebook source")
      to run it locally.
    ]
  ]
} else {
  [The online guide includes an interactive notebook. Open the
  #source-link("crates/linnet-py/examples/physics_render_settings.py", label: "physics rendering notebook source")
  to run the same example locally.]
}

The editor accepts compact physics DOT and the annotated format emitted by
`FeynmanDiagram.to_dot()`. FeynKit resolves `particle` or `pdg` against the bundled Standard
Model and infers interaction slots. Without an explicit interaction, only rules of role `tree` are
inferred: supply `int_id` to select a counterterm, or one of several matching `tree` rules.
Invalid particles, interactions, cut pairs, or loop bases produce a parsing error in the notebook.

The amplitude retains the photon/top/gluon example and its explicit external half-edge order.
The cross-section describes electron–positron annihilation into muons. Matching `is_cut` tags
pair its initial-state legs, while `graph [final_state="mu-,mu+"]` requests physical cuts with
those final-state particles. FeynKit sews the initial-state legs, finds matching separating
cuts, and routes momenta through the resulting diagram. The preview opens initial-state
connections into matching left/right legs by default. Turn off *Split initial state* to
draw the sewn graph; the parsed diagram and physical final-state cut remain unchanged. The
preview shows the parsed diagram before the model's Feynman rules fill in omitted numerators and
the projector, and without GammaLoop's evaluator attributes; `import graphs` adds both.

The initial layout uses 100 steps per epoch, 30 epochs, and seed 42, with momentum arrows and
labels disabled. Enable momentum labels to display the parsed diagram's stored loop momentum
basis. The preview and edge table both read the parsed FeynKit diagram. Hover to inspect
physics information, and Shift-click to select vertices, edges, or half-edges near an internal
edge's ends. The SVG has a transparent background and follows the documentation theme.

== Graph shape and half-edges

// docs-example: syntax
```text
digraph box {
  ext [style=invis];
  ext -> v0:0 [particle="e-"];
  v0 -> v1 [id=1, particle="a"];
  v1 -> ext [particle="e+"];
}
```

Use `digraph NAME { ... }`. DOT arrows define the underlying edge orientation. An invisible node
represents an external dangling half-edge: invisible-node to vertex is incoming, and vertex to
invisible-node is outgoing. An edge between two invisible nodes is invalid.

Use one shared `ext [style=invis]` node for all external legs. Each connection still creates a
separate dangling half-edge. Keep the shared node otherwise attribute-free: attributes on a
dangling node are merged into every external edge, so put `particle`, `num`, and other per-leg data
on the edge.

Numeric ports (`vertex:0`) fix half-edge indices; an edge `id=1` fixes its edge index. These are
separate index spaces, and an amplitude keeps both; sewing a cross section renumbers them, as
described below. Assign only indices needed by momentum or numerator references; omitted
indices are allocated automatically. Either endpoint of an internal edge can be indexed
independently. Supplied indices must be unique and in range across the entire graph, including
external legs. A numeric port is not a slot numbered locally within one vertex. Omitted indices
follow parser order, which need not be DOT statement order; see
#product-link("linnet", page: "guides/dot-input/", label: "DOT input and graph indices") for the allocation rules.

#table(
  columns: (auto, 1fr, 1fr),
  table.header([*Input*], [*Drawing*], [*GammaLoop calculation*]),
  [Edge `id=n`], [Names the momentum label $q_n$.],
    [Identifies an edge in momentum expressions such as `Q(n, ...)`.],
  [Numeric port `vertex:h`], [Sets initial row order in both drawing modes and identifies half-edge debug labels.],
    [Orders amplitude external momentum and helicity entries; also supplies tensor-index identities.],
  [Edge `is_cut=k`], [Groups matching cross-section legs at a shared, movable vertical position.],
    [Marks a cross-section initial state and orders its external momentum entries; equal tags sew split legs.],
  [Edge `lmb_id=k`], [Does not rename the edge's $q$ label.],
    [Selects this edge as the carrier of loop momentum `K(k, ...)`.],
)

DOT arrow direction determines incoming versus outgoing, independently of these numbers and of
`dir`. The particle fixes the edge orientation: an edge's own `dir` must agree with it, while a
default `edge [dir=...]` only styles the drawing. For an amplitude, the runtime
external momentum and helicity lists follow increasing dangling half-edge index. Incoming
momenta enter the conservation equation with a plus sign and outgoing momenta with a minus sign.
Automatic placement in both modes uses this half-edge order, separately for the incoming left
column and outgoing right column. Gaps in the indices do not create empty rows. These are initial
vertical positions that layout may adjust; explicit positions still take precedence. Moving a
port index to another leg changes its kinematic-list position and its initial drawing order.
See #product-link("gammaloop", page: "guides/conventions/", label: "Kinematics, normalization, and weights")
for the four-vector and sign conventions.

The graph-level `threshold_counterterms` attribute controls subtraction solve spaces and
weighted variants. Its schema, scoped functions and copyable exports are described in
#product-link("gammaloop", page: "guides/threshold-subtraction/", label: "Threshold subtraction metadata").
These generation-time directives are separate from runtime
#product-link("gammaloop", page: "guides/sampling/", label: "sampling channels and maps").

For example, the edge and half-edge indices deliberately differ here:

// docs-example: syntax
```text
digraph amplitude_order {
  ext [style=invis];
  ext -> v:3 [id=0, particle="H"];
  v:2 -> ext [id=1, particle="H"];
  v:1 -> ext [id=2, particle="H"];
  ext -> v:0 [id=3, particle="H"];
}
```

The incoming half-edges are `0, 3`, so the left column starts with $q_3$ above $q_0$.
The outgoing half-edges are `1, 2`, so the right column starts with $q_2$ above $q_1$.
The runtime external list follows half-edges `0, 1, 2, 3`, belonging to edges `3, 2, 1, 0`.
This ordering does not renumber either collection: edge IDs continue to determine the $q$ labels.

== Cross-section cuts and drawing order

A cross-section input marks each initial state with an `is_cut` tag, either on one internal edge
or on two dangling legs with the same tag. Every external leg of a cross section needs a tag. In
the split form, one leg must be incoming and the other outgoing, both of the same particle. They
still have distinct edge IDs and distinct half-edge IDs. A tagged internal edge is the sewn
initial state itself: its target receives the incoming leg and its source emits the outgoing one.
In this sewn form the edge IDs follow the DOT order, and the tags identify the connections:
sorted numerically, they number the initial states `0, 1, ...`, which is also the order of the
cross-section's external momenta. The incoming half-edges of the tagged edges are therefore
ordered among their own positions by connection; every other half-edge keeps its DOT order. For
example, these two statements in a larger graph identify one split pair:

// docs-example: syntax
```text
ext -> left:0 [id=0, is_cut=0, particle="e-"];
right:7 -> ext [id=5, is_cut=0, particle="e-"];
```

Here `ext` must be declared invisible, and the enclosing graph must have enough edges and
half-edges for the explicit indices. Sharing `id=0` between the two statements would be an error;
sharing `is_cut=0` is what associates them. Use one tag per initial-state pair, with consistent
particle data on its two legs. A cut-tagged dangling leg without its opposite-flow partner is
invalid.

On import, FeynKit sews matching split legs into one edge, then sorts the cut tags numerically and
moves the resulting cut edges and their incoming half-edges to leading indices `0, 1, ...`.
These cut entries determine the cross-section's external momentum order. The other edges follow
in DOT order, and the other half-edges are renumbered too. Indices in `num`, `projector` and
`overall_factor` expressions refer to the DOT input; FeynKit transports them to the sewn
indices. `save dot` writes the connection number `0, 1, ...` as the tag. On import, tags are non-negative integer matching and ordering
values: they need not be contiguous or name an existing half-edge. The index bounds described
above apply to `id` and numeric ports, not to these tags.

The graph attribute `final_state` lists the particles of the physical cuts, comma-separated, for
example `graph [final_state="mu-,mu+"]`. FeynKit keeps the cuts separating the incoming from the
outgoing initial-state legs whose cut edges carry exactly these particles, and refuses a graph
without any. Without `final_state`, every separating cut is physical. `import graphs
--process-spec '<process>'` then keeps only the cuts matching that process definition, for
example `--process-spec 'e+ e- > mu+ mu- [{{1}}]'`. It compares the final state, the unresolved
particles that the bracketed block allows and, if the block also has `{n}`, as in `[{0} {{1}}]`,
the sum of the loops of the two sides. It does not compare the initial state, the lists of allowed
and vetoed particles, the coupling orders or the loops of the forward graph.

The vertices of an imported graph stay as they are, counterterms included, whatever the process says
about their order, here called `CT`. A counterterm makes no particle unresolved, even if the process
names `CT`. A graph with a rule of role `ct_singular`, with its coupling or with the regulator of the
model in a numerator, a projector, a factor, a mass or `params` is refused. An entry of `params`
that is a single name is a symbol of the graph, also if the model has the same name. The names that
GammaLoop uses itself, such as `dim`, `mUV` and `ε`, keep their meaning.

`just draw` renders DOT files directly, without this physics import: it draws a split pair as
given and opens each sewn initial-state edge, tagged by `is_cut` or, at the full level, by the
`connection` of its `external` record, into an incoming leg on the left and an outgoing leg on the
right that share the tag, so a saved cross section is drawn as forward scattering
(`--input split-initial-state=false` keeps the edges sewn). The notebook instead imports compact DOT with FeynKit and selects physical cuts using `final_state`. Both renderers give incoming legs one shared, movable X coordinate on the left and outgoing legs
another on the right. Initial Y positions follow half-edge order separately on each side.
Cross sections additionally group Y coordinates by numeric `is_cut` identity: matching tags
share a freely moving row, seeded from the mean of their starting positions. The tag's numeric
order does not determine drawing order. The existing dangling-centroid repulsion spreads
external endpoints in both modes; its default strength is `gamma-dangling-centroid=1.25`.
Neither mode automatically pins X or Y. All dangling depths are pinned to zero, and explicit
horizontal and vertical placements retain precedence. A tag without a counterpart still gets
its side's X group and its own movable Y group; an untagged leg keeps an independent Y coordinate.

In `just draw`, generated momentum labels use the current drawing edge's `eid`, including on split cut legs: the
example's labels are $q_0$ and $q_5$. With edge IDs fixed, changing `is_cut`, a half-edge port, or
`lmb_id` does not rename these labels. After importing and saving a graph, the labels instead
reflect the edge IDs in that newly exported DOT. Do not infer kinematic-list positions from the drawing's $q$ subscripts.

== Physics attributes

#table(
  columns: (auto, auto, 1fr),
  table.header([*Location*], [*Fields*], [*Meaning*]),
  [Graph], [`num`], [Global numerator factor, default `1`.],
  [Graph], [`projector`], [Replaces the external-state projector built from the model.],
  [Graph], [`overall_factor`], [Graph weight, default `1`.],
  [Graph], [`final_state`], [Particles of a cross section's physical cuts; default: every separating cut.],
  [Graph], [`params`, `group_id`, `is_group_master`], [Additional parameters (separated by `;`) and grouping metadata.],
  [Node], [`int_id`], [UFO interaction name. Without it, only rules of role `tree` match: it is required to select a counterterm, or one of several matching `tree` rules. It must name a rule of the incident particles, also when the vertex has a `num`.],
  [Node], [`num`], [Replaces the interaction's vertex factor, and needs no `int_id`; required for a vertex matching no rule.],
  [Node], [`dod`], [Degree-of-divergence override.],
  [Edge], [`particle`, `pdg`], [Model particle name or signed UFO PDG code; every edge needs one.],
  [Edge], [`dir`], [Must agree with the orientation that the particle fixes.],
  [Edge], [`name`, `mass`], [Optional stable name, and a Symbolica mass replacing the particle's in both the propagator denominator and any model-generated propagator numerator (refused if substitution makes the model propagator singular or if a nonzero mass is given to a massless fermion without an explicit `num`).],
  [Edge], [`lmb_id`], [Loop-momentum slot carried by this internal edge.],
  [Edge], [`num`], [Replaces an internal edge's propagator numerator. External legs carry none: on a leg, any value but `1` is an error.],
  [Edge], [`is_cut`], [Cross-section initial-state tag.],
  [Edge], [`is_dummy`], [Dummy edge, outside interaction matching and the external legs.],
  [Edge], [`dod`, `momtrop_edge_power`, `vakint_edge_power`], [Evaluator controls.],
)

For fermions, signed particles and edge orientation must give a consistent fermion flow around
closed loops and along open fermion lines. A dummy edge takes the vertex slots after the
interaction's legs. External momentum labels are not a current GammaLoop
physics attribute; older examples using `mom` should use edge `particle`/`pdg` and half-edge ports.
The active model supplies propagator tensors; the legacy `propagator` field is not a current
GammaLoop input field. `multiplicity_factor` is likewise a legacy field; current grouping uses
`group_id`, `is_group_master`, and `overall_factor`. GammaLoop no longer reads the `particle_id`,
`vertex_rule_id`, `initial_state_connection` and half-edge `ufo_order` fields of its earlier DOT
exports: name particles with `particle` or `pdg` and interactions with `int_id`, and let FeynKit
order the vertex slots. Compact DOT may also give any other field of FeynKit's annotated export,
such as a vertex `numerator`, `interaction_id` or `feynkit_name`, or the graph `symmetry_factor`,
`cuts`, `spectator_cuts` or `loop_momentum_edges`: FeynKit uses its value where it would
otherwise infer one, and refuses one that contradicts the rest of the graph or its compact
spelling, such as a vertex `numerator` beside a different `num`. Keys that refer to edge or
half-edge indices need the sewn form of a cross section, since sewing split legs renumbers them.
The vertex fields `external_state`, `external_index` and `external_connection` of an earlier
export are refused.

== Numerators and loop bases

A graph, vertex, or edge `num` is parsed as a Symbolica expression, as are `projector` and
`overall_factor`. Quote expressions containing punctuation or spaces. The unqualified name of a
parameter, a coupling or the regulator of the model stands for it unless it is shadowed, see
below. Other unqualified symbols resolve
in the `gammalooprs` namespace, where `Q`, `K`, `P`, `hedge`, `edge` and the polarization heads
live; qualify the others, as in `spenso::mink(4, hedge(3, 1))`. Keep vertex and edge numerators
attached to their owning statement when editing an exported graph. In an edge numerator, `eid`,
`source`, and `sink` refer to that edge's index and its endpoint half-edge indices in the
imported graph, after any sewing; their function forms construct the corresponding tensor-index
identities: `source(1)` is `hedge(h, 1)` for the source half-edge `h`, and `source(0)` is
`hedge(h)`. This local shorthand is resolved for edge numerators, not for an arbitrary graph or
vertex expression.

An explicit factor contracts with the factors the model supplies only through the same tensor
indices. The model's rules give every half-edge its own indices: the k-th index of a Lorentz,
spinor or colour representation on half-edge `h` is `hedge(h, k)`, counted from one, so a gluon
leg on half-edge `4` carries `spenso::mink(4, hedge(4, 1))` and `spenso::coad(8, hedge(4, 1))`.
The external-state projector uses the same identities, for example
`u(0, spenso::bis(4, hedge(0, 1)))` for an incoming fermion on edge `0` and half-edge `0`.
Older GammaLoop graphs counted these indices from zero and wrote the first one as `hedge(h)`.
A compact graph written only with such one-argument indices still imports: each `hedge(h)`
names `hedge(h, 1)`. A compact graph mixing `hedge(h)` with two-argument indices is refused,
because the older convention made its `hedge(h, 1)` the second index; convert it by writing
every index as `hedge(h, k)`. Graphs whose factors are all explicit only need to be
consistent among themselves. Dummy indices local to one factor may use plain names such as
`mu` (each fragment's contracted indices stay private to that fragment) or `vertex(v, k)` /
`edge(e, k)`. On an internal edge with a coloured particle, an explicit `num` that omits that
edge's colour indices automatically receives the model's colour identity when each incident
vertex carries the colour index of its own half-edge. Stating `num_interface`, even as the empty
`num_interface="[]"` of a scalar, opts out; a short export keeps that statement. The
model's projector holds no colour wave functions, so, as in a generated
amplitude, the colour indices of external legs may stay open; evaluating such an amplitude
needs a colour sum or average. For an incoming quark on half-edge `0` and an incoming antiquark
on half-edge `1`, the graph attribute
`num="spenso::g(spenso::dind(spenso::cof(3, hedge(0, 1))), spenso::cof(3, hedge(1, 1)))/3"`
averages it. Cross sections contract colour by sewing.

For example, `num="GC_11*Q(0,cind(0))"` multiplies a Standard Model coupling by
the time component of edge 0. Graph, tensor, Dirac, and color function names
such as `Q`, `cind`, `g`, `mink`, `gamma`, `chain`, `trace`, and `t` resolve to
their registered definitions (`cos(...)` remains the cosine function; write
`spenso::cos` for the color sextet; one-argument `gamma(z)` remains Euler's
Gamma function while three-argument `gamma(bis(4, i), bis(4, j), mink(4, mu))`
resolves to `spenso::gamma`; inside `chain` and `trace` bodies, bare `in` and
`out` resolve to Spenso's chain placeholders unless shadowed by graph-local
`params`). Native Idenso tensor shorthands work directly in DOT expressions:
compact vectors inside `gamma`, `sigma`, `g`, `♭`, `epsilon`, and `spenso::dot`
(such as `Q(eid, mink(4))` or linear combinations like
`2*Q(eid, mink(4)) - P(0, mink(4))`), as well as `chain` and `trace` forms. For
example, a massless top propagator can be written simply as `mass=0`, which
updates both the denominator and the model numerator, or as
`mass=0, num="𝑖*gamma(bis(4,sink(1)),bis(4,source(1)),Q(eid,mink(4)))"` (or with
`chain(bis(4,sink(1)),bis(4,source(1)),gamma(in,out,Q(eid,mink(4))))`): an
explicit `num` replaces only the numerator, so the denominator needs the `mass`
too.
Bare scalar names resolve `dim` (`gammalooprs::dim`), `dim_hat`
(`gammalooprs::dim_hat`), `Nc` (`spenso::Nc`), and
parameters, couplings or the regulator of the loaded model unless shadowed
by a graph-local `params` declaration or an edge-local `eid`, `source`, or
`sink`. An explicit namespace such as `example::GC_11` or `UFO::MT` always
selects that exact symbol. CLI generation prefactors and projectors resolve the
same model and tensor names in the command parser's FeynKit frame (where `dot`
denotes `spenso::dot` rather than GammaLoop DOT's `gammalooprs::dot`).

By contrast, generated `hedge(h)` or `hedge(h, k)` expressions contain explicit tensor-index
identities: `h` is not a local port number within the statement. Preserve the exported topology,
indices, and numerator expressions together. Sewing can move graph records without renaming
those abstract tensor identities, so changing only the printed ports or only numbers in `num`
is not a safe way to renumber an exported calculation.

Edge momenta `Q(e, ...)`, loop momenta `K(k, ...)`, and external momenta `P(p, ...)` use different
indices. Setting `lmb_id=k` chooses the internal edge carrying `K(k, ...)`; it does not set the
edge ID or an external momentum slot. The slots must run from `0` without gaps and complete a
loop momentum basis. Without any `lmb_id`, FeynKit routes momenta through its canonical basis for
the physical cuts it keeps, which keeps beam momenta off cut edges where possible. This is
generation's basis when those cuts are the generated ones. A cross section imported without
`final_state` keeps every separating cut while routing, and `--process-spec` selects among them
only afterwards, so its basis can differ from the generated one; `lmb_id`, which `save dot`
writes, restores the exact basis. The remaining edge
momenta are expressed through the chosen basis and external flows. Exports show these
expressions in `lmb_rep`; they are generated routing information that import ignores, not a
replacement for the `lmb_id` input.

A cross section rescales its loop momenta about the origin of this basis, where each cut edge
carries only its external momentum. The cut energies there must add up to less than the incoming
energy for every cut: a basis whose cut edges carry part of the beam momenta, such as `K + P1`,
can violate this, and GammaLoop then refuses the integrand before evaluating it. A kinematically
closed cut, or incoming momenta outside their centre-of-mass frame, can violate it whatever the
basis; the refusal names which cause applies.

Load a DOT file after importing its model:
// docs-example: syntax

```text
import model assets/models/json/sm/sm.json
import graphs ./my_graphs.dot
```

Save loaded graphs back to DOT with `save dot ./my_graphs_exported`. FeynKit writes the physics of
each graph and GammaLoop adds its own attributes to the same vertices and edges, at one of two
levels:

#table(
  columns: (auto, 1fr, 1fr),
  table.header([], [*Short* (default)], [*Full* (`--include-autogenerated-fields`)]),
  [Dialect], [Compact DOT, as described on this page.], [FeynKit's annotated DOT, with `model_fingerprint`.],
  [Content], [Edge particles, and only where import would derive something else for this graph:
    factors, `lmb_id`, `int_id`, `num`, `projector`, and `final_state` or an explicit cut list;
    GammaLoop's explicit values.],
    [Every FeynKit field, and every GammaLoop value, with `dod_autogen` marking a generated
    `dod`.],
  [Model], [Particles and interactions by name; derived data follow the model in use at import.],
    [Bound to the model structure; import refuses another one.],
  [Guarantee], [`import graphs` restores an equivalent graph: saving it again writes the same short
    file, and at the full level the same text as saving the original at the full level.],
    [Saving the imported graph again reproduces the file byte for byte, and at the short level
    writes the original's short file.],
)

These guarantees hold for graph-level exports: generated diagrams and imported graphs. Once
integrands have been generated, the full level writes the resolved threshold-counterterm
directives; they import as explicit directives, so a short export of the imported graph then
states them.

Both levels record `group_id`, `is_group_master` and `params` when they are set; the short level
writes `threshold_counterterms` only when they differ from the default that import generates,
and on a group member only when they were given. An amplitude
keeps its external legs dangling. A cross section is written as its sewn forward-scattering
graph: at the short level each initial-state connection is one internal edge with an `is_cut`
tag, and the graph has `final_state` when the physical cuts are not all separating cuts; at the
full level the edge carries FeynKit's `external` record and the graph lists its cuts. Exports
also carry display fields for drawings: `lmb_rep` on edges and `overall_factor_evaluated` on the
graph, which import checks against the values it computes, refusing a contradiction by name, and
`full_num` with `-u/--output-full-numerator`, which import ignores because recomputing the full
numerator is expensive. Use
the full level for files that must pin an exact state, such as bug reports and fixtures; the
short level is smaller, easy to edit, and survives model edits that keep the named particles and
interactions.

An edge `name` is written by its owner. FeynKit writes the name of an external leg or sewn
initial state, except FeynKit's own default `ext<k>`, which GammaLoop then writes with the same
value because its default differs. GammaLoop writes the name of any other edge, and only when it
is not the default `e<id>` that import assigns an unnamed edge. The current spelling is `lmb_id`; older wiki examples may use
`lmb_index`.

DOT files saved by earlier GammaLoop versions are not supported, and import never reinterprets
them. It refuses, naming the key, the runtime markers `gammaloop_runtime` and
`canonical_cuts_required` and half-edge `source`/`sink` statements carrying `ufo_order`, and warns
about the ignored `name_autogen` and `num_autogen` markers. In particular, files that
earlier versions saved from graphs with eleven or more vertices may attach vertex `dod` and
`num_interface` values to the wrong vertex. Generate such graphs again, or convert them as
described below and let import derive `dod`.

#callout("Keep external data on edges", [
  A shared invisible node is deliberately compact. Put each external particle, numerator, and
  cut flag on its own connecting edge so those attributes do not get copied to every leg.
])

For PDF figures, run `just draw` from the directory written by `save dot`. See
#product-link("linnet", label: "Clinnet DOT rendering", page: "guides/clinnet/") for renderer
configuration, or #product-link("linnet", label: "Rendering graphs from Python", page: "guides/python-rendering/")
to build graphs with arbitrary Python data and custom drawing selectors.
]

== Explicit conversion of legacy DOT

Earlier GammaLoop exports with `particle_id` and no model fingerprint require
explicit conversion to compact DOT. Replace each `particle_id` with `particle`
(the particle name) or `pdg`; remove `vertex_rule_id`, half-edge `ufo_order`,
`initial_state_connection`, and graph `gammaloop_runtime`. Keep `lmb_id` to retain
the loop basis. FeynKit matches interactions by particles or explicit `int_id`.
Current annotated exports retain their model fingerprint, native indices, and
tensor metadata together. Compact vertex factors use `num`.
