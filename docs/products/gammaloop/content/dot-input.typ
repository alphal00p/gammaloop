#import "../../shared.typ": callout, boundary, product-link, source-link, developer-link

#let dot-input = [
= GammaLoop DOT input

GammaLoop imports Feynman graphs from Graphviz `digraph` files. The generic DOT syntax and parser
behavior are covered in Linnet's #product-link("linnet", page: "guides/dot-input/", label: "DOT input and graph indices");
this page records GammaLoop's physics contract.

== Explore a DOT diagram

Edit an amplitude or cross-section diagram using the same rendering pipeline as `save dot`
followed by `just draw`.

The notebook loads automatically when it comes into view. The first visit downloads browser
Python and its dependencies; rendering then runs locally in your browser.

#context if target() == "html" {
  html.elem("div", attrs: (
    class: "live-notebook",
    "data-notebook": "physics_render_settings",
    "aria-label": "Physics DOT rendering notebook",
  ))[
    #html.elem("p", attrs: (class: "live-notebook-fallback"))[
      This interactive notebook requires JavaScript and this documentation build's notebook
      assets. The #source-link("crates/linnet-py/examples/physics_render_settings.py", label: "physics rendering notebook source")
      is also available to run locally.
    ]
  ]
} else {
  [The online guide includes an interactive notebook. Open the
  #source-link("crates/linnet-py/examples/physics_render_settings.py", label: "physics rendering notebook source")
  to run the same example locally.]
}

Try changing an internal edge's `particle`: `a` draws a photon wave, `g` a gluon coil, `H` a
dashed scalar, and `t` a fermion with its model label. The same generated particle map and
Typst callbacks control these styles in exported GammaLoop drawings.

The initial settings match ordinary `just draw`: 1200 iterations, seed 42, and momentum arrows
and labels disabled. The preview draws edited DOT without importing it into a GammaLoop
calculation, so it does not validate interactions or numerators against the model.

The amplitude assigns half-edge ports `5:12` and `4:15` to put the outgoing leg at vertex `5`
above the leg at vertex `4`. This external order allows the default layout to draw the internal
cycle without crossings. The ports are global half-edge indices; the remaining indices are
inferred. Reordering the DOT statements alone would not establish this order.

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
separate index spaces. Assign only indices needed by momentum or numerator references; omitted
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
  [Numeric port `vertex:h`], [Sets initial amplitude row order and identifies half-edge debug labels.],
    [Orders amplitude external momentum and helicity entries; also supplies tensor-index identities.],
  [Edge `is_cut=k`], [Orders cross-section rows numerically and pairs legs at the same vertical position.],
    [Marks an initial-state cut and orders its external momentum entries; equal tags sew split legs.],
  [Edge `lmb_id=k`], [Does not rename the edge's $q$ label.],
    [Selects this edge as the carrier of loop momentum `K(k, ...)`.],
)

DOT arrow direction determines incoming versus outgoing, independently of these numbers and of
`dir`, which controls the displayed or particle orientation. For an amplitude, the runtime
external momentum and helicity lists follow increasing dangling half-edge index. Incoming
momenta enter the conservation equation with a plus sign and outgoing momenta with a minus sign.
Automatic amplitude placement uses this same half-edge order, separately for the incoming left
column and outgoing right column. Gaps in the indices do not create empty rows. These are initial
vertical positions that layout may adjust; explicit positions still take precedence. Moving a
port index to another leg changes its kinematic-list position and its initial drawing order.
See #product-link("gammaloop", page: "guides/conventions/", label: "Kinematics, normalization, and weights")
for the four-vector and sign conventions.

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

A cross-section input may describe an initial-state cut as an internal edge carrying `is_cut`,
or as two dangling legs with the same `is_cut` value. In the split form, one leg must be incoming
and the other outgoing. They still have distinct edge IDs and distinct half-edge IDs. For example,
these two statements in a larger graph identify one pair:

// docs-example: syntax
```text
ext -> left:0 [id=0, is_cut=0, particle="e-"];
right:7 -> ext [id=5, is_cut=0, particle="e-"];
```

Here `ext` must be declared invisible, and the enclosing graph must have enough edges and
half-edges for the explicit indices. Sharing `id=0` between the two statements would be an error;
sharing `is_cut=0` is what associates them. Use one tag per initial-state pair, with consistent
particle data on its two legs. A cut-tagged dangling leg without its opposite-flow partner is
invalid for a GammaLoop calculation.

On import, GammaLoop sews matching legs into one edge, then sorts the cut tags numerically and
moves the resulting cut edges and their incoming half-edges to leading indices `0, 1, ...`.
These cut entries determine the cross-section's external momentum order. Sewing and this
normalization can change other edge and half-edge indices too. Exports conventionally use the
incoming cut half-edge index as the tag. On import, however, tags are non-negative integer matching and ordering
values: they need not be contiguous or name an existing half-edge. The index bounds described
above apply to `id` and numeric ports, not to these tags.

The notebook and `just draw` render DOT directly, without this physics import or sewing.
Cross-section placement follows the same numeric `is_cut` order as the calculation: incoming
legs occupy rows from top to bottom, and outgoing legs find their row through the matching tag.
For example, tag `2` precedes tag `10`; gaps do not create empty rows. Incoming legs go on the left
and outgoing legs on the right. These cross-section rows are pinned vertically, while amplitude
rows use the adjustable starting positions described above. All dangling depths are pinned to
zero, and explicit horizontal and vertical placements retain precedence. An outgoing cut tag
without an incoming counterpart can still be drawn, but receives no automatic row placement.

Generated momentum labels use the current drawing edge's `eid`, including on split cut legs: the
example's labels are $q_0$ and $q_5$. With edge IDs fixed, changing `is_cut`, a half-edge port, or
`lmb_id` does not rename these labels. After importing and saving a graph, the labels instead
reflect the edge IDs in that newly exported DOT. Do not infer kinematic-list positions from the drawing's $q$ subscripts.

== Physics attributes

#table(
  columns: (auto, auto, 1fr),
  table.header([*Location*], [*Fields*], [*Meaning*]),
  [Graph], [`num`], [Global numerator factor, default `1`.],
  [Graph], [`overall_factor`, `projector`, `params`, `group_id`, `is_group_master`], [Advanced imported-state and grouping metadata.],
  [Node], [`int_id`], [UFO interaction identifier when incident particles do not uniquely select a rule.],
  [Node], [`num`, `dod`], [Vertex numerator override and degree-of-divergence override.],
  [Edge], [`particle`, `pdg`], [Model particle name or signed UFO PDG code.],
  [Edge], [`dir`], [Explicit orientation; otherwise fermion orientation is derived from the signed particle.],
  [Edge], [`name`, `mass`], [Optional stable name and Symbolica mass override.],
  [Edge], [`lmb_id`], [Loop-momentum slot carried by this edge.],
  [Edge], [`num`, `is_cut`, `is_dummy`, `momtrop_edge_power`, `vakint_edge_power`], [Numerator and evaluator controls.],
)

For fermions, signed particles and edge orientation must give a consistent fermion flow around
closed loops and along open fermion lines. External momentum labels are not a current GammaLoop
physics attribute; older examples using `mom` should use edge `particle`/`pdg` and half-edge ports.
The active model supplies propagator tensors; the legacy `propagator` field is not a current
GammaLoop input field. `multiplicity_factor` is likewise a legacy field; current grouping uses
`group_id`, `is_group_master`, and `overall_factor`.

== Numerators and loop bases

A graph, vertex, or edge `num` is parsed as a Symbolica expression. Quote expressions containing
punctuation or spaces. Keep vertex and edge numerators attached to their owning statement when
editing an exported graph. In an edge numerator, `eid`, `source`, and `sink` refer to that edge's
index and its existing endpoint indices; their function forms, such as `source(0)`, construct
corresponding tensor-index identities. This local shorthand is resolved for edge numerators,
not for an arbitrary graph or vertex expression.

By contrast, generated `hedge(h)` or `hedge(h, k)` expressions contain explicit tensor-index
identities: `h` is not a local port number within the statement. Preserve the exported topology,
indices, and numerator expressions together. Sewing can move graph records without renaming
those abstract tensor identities, so changing only the printed ports or only numbers in `num`
is not a safe way to renumber an exported calculation.

The numerators of a graph, its vertices and its edges are multiplied. Give every index that a numerator sums a name that
stands nowhere else in the graph, also if the sum stands in a bracket or below a power: `vertex(v, n)` in the numerator
of vertex `v` and `edge(e, n)` in that of edge `e`, with an `n` of its own for each sum. A graph in which one name stands
for two sums over one space gets no value where a guard of the forest meets it, in every scheme, even if the two sums could
still be told apart. It is recorded as `refused`, or, if both sums stand in one factor of a numerator, as `failed` with a
panic that names the guard (`OneNameForTwoSums`).

One case is a limit of the program and no fault of the graph. An index name that stands once in each of two disjoint loops,
`Q(1, mink(d, n))` at a vertex of one and `Q(5, mink(d, n))` at a vertex of the other, is one sum and has a value. The forest
refuses it all the same (`index name (siblings)`), because it does not tell this case from two sums. Write two names, `n` and
`k`, and join them by a metric in the numerator of a line that is in neither loop: `g(mink(d, n), mink(d, k))`. The graphs that
GammaLoop generates are written in this way.

Edge momenta `Q(e, ...)`, loop momenta `K(k, ...)`, and external momenta `P(p, ...)` use different
indices. Setting `lmb_id=k` chooses the internal edge carrying `K(k, ...)`; it does not set the
edge ID or an external momentum slot. The remaining edge momenta are expressed through the
chosen basis and external flows. Exports show these expressions in `lmb_rep`; they are generated
routing information, not a replacement for the `lmb_id` input.

Load a DOT file after importing its model:
// docs-example: syntax

```text
import model assets/models/json/sm/sm.json
import graphs ./my_graphs.dot
```

Save loaded graphs back to DOT with `save dot ./my_graphs_exported`. GammaLoop fills omitted names,
indices, factors, and loop-momentum basis entries during import/export. The current spelling is
`lmb_id`; older wiki examples may use `lmb_index`.

#callout("Keep external data on edges", [
  A shared invisible node is deliberately compact. Put each external particle, numerator, and
  cut flag on its own connecting edge so those attributes do not get copied to every leg.
])

For PDF figures, run `just draw` from the directory written by `save dot`. See
#product-link("linnet", label: "Clinnet DOT rendering", page: "guides/clinnet/") for renderer
configuration, or #product-link("linnet", label: "Rendering graphs from Python", page: "guides/python-rendering/")
to build graphs with arbitrary Python data and custom drawing selectors.

== UV counterterm records of imported graphs

`renormalize --records <file.jsonl>` evaluates the UV forest of every graph of the selected integrand and writes one
JSON line per graph. Three terms are used here. The *evanescent tag* `eta` marks every factor
`d - 4` that a closed contraction outside four dimensions gives. A *breaking vertex* is an insertion of the terms by which the
regularised theory violates its symmetry; it carries ghost number one. The *order* of a graph is its number of
loops plus the loop orders of the counterterm vertices in it. The line holds the counterterm `Z(G) = -K T Rbar G` (with `bmhv` it is taken with `K_f`, the pole part at fixed
evanescent tag; with `bmhv_direct` it is the open poles, and for a graph of ghost number one its projected constant) by powers of the evanescent tag and of epsilon (`keys`, each value as a Symbolica canonical string),
the external legs in the order of the momenta `P(i)`, and with `--record-level elements` (the default) one record
per forest element (support edges, loops, degree, ghost number, counterterm identifier, prescription and value
before the graph's projector and factors). A record is identified by the graph's name: for canonical FeynKit DOT
this is the diagram name `feynkit_name`, which must be unique within the integrand. `--record-level numerators`
adds the numerator at tag zero of the graph and of every ghost-number-one element (`numerators_at_tag_zero`); every
record also carries the check flags of its pole keys (`checks`). The record names the form of its keys and element
values (`key_form`, read from the forest): under the conventional scheme the forest's raw keys with their contracted
dummy indices renamed canonically (`raw_dummies_renamed/1`), so that the same graph gives the same text in every run
of one binary, but equal values may still print differently (canonicalise before comparing or summing); under
`bmhv_direct` and `bmhv` the forest's canonical forms `bmhv_direct/1` and `bmhv_blocks/2`, written as the forest
returns them, in which equal values print the same text within one binary (compare values across binaries), except
keys with an open spinor line, which have to be compared by value: two such keys can be equal and print differently,
for example one with a Levi-Civita tensor and three gamma matrices and one with five. `bmhv_direct` and
`bmhv` are two methods of subtraction: the keys of a single graph differ, the counterterms of the theory and their
normalisation are the same. The field
`key_meaning` of such a record says in words what its keys and building blocks are. `key_form` does not describe the numerators:
they are always written raw with their dummy indices renamed. An unknown `key_form` is to be read as raw.

Every record carries the graph's loop count `L` (`loops`). The keys hold GammaLoop's loop normalisation
`N_L = -i^(1-L) c^L` with `c = -i/(16 pi^2)` (Vakint's `MSbar` normalisation with the default
`additional_normalization`): `keys / N_L` is the graph's coefficient in units of `(16 pi^2)^(-L)` of the vertex
function, the integrand's Feynman rules read as `i` times the vertex function. The sign alternates with `L`, so
every record is divided by its own `N_L` before records are summed. The forest gives a vertex no loop order: a
counterterm or remainder vertex of loop order `l` inserted into a graph carries its loop factor in its coupling,
`i (16 pi^2)^(-l)` times its coefficient (the convention of the model files written by `hepkit_renorm`), and the
graph then contributes `(16 pi^2)^l keys / N_L` at the order `L + l`.

Under the conventional scheme, without `--symbolic-couplings`, the couplings are expanded after the forest has split its
value into the keys; a coupling whose expansion holds the evanescent tag or the regulator is refused there (pass
`--symbolic-couplings` and substitute the couplings afterwards). The BMHV scheme writes every coupling in the model's
input parameters and refuses the flag. In the BMHV scheme, `--loop-momentum-rule on|off` routes every graph
by the loop-momentum rule (`on`, recommended for long runs) or keeps the graph's own loop-momentum basis, and
`--max-split-gammas <N>` sets the split guard's limit; without them the UV settings decide (rule off, limit 12), and
every record names the values used (`loop_momentum_rule`, `max_split_gammas`; `null` under the conventional
scheme). `--depth-margin <N>` computes every vacuum integral of the forest `N`
orders of epsilon beyond the forest's own depth: the pole keys of margins 0 and 1 agree when that depth is
sufficient. A graph whose evaluation fails or panics is recorded as `failed` with its error, and a graph that the
Lorentz scheme refuses as `refused` (below).

*A run ends at its first graph without a value*, once the record of that graph is written, so that no later graph reads
what it left in memory. The exit status says how the graph ended: 120 if it was refused, 121 if it failed, 122 if it
panicked. The journal's last line is `stopped` with the graph's name. Run the command again with `--resume` for the
graphs behind it: a script that starts `renormalize --records` has to do so after each of 86, 120, 121, 122 and 124
(86 and 124, the wall limit, are explained below).

`--resume` skips every graph that has a record, whatever its status. When all have one, the `finished` line of the
journal counts the graphs of the file whose last record is refused, failed or timed out, also those that are not in this
run; the exit status is then 123 if there is such a graph, and 0 only if every graph of the file has a value. With
`--group-record` it is 1 if a graph of this run has no value, and no group record is written. A program that starts such a
group anew each time, and not with `--resume`, ends at the same graph each time: the graphs behind it get no record, and a
second graph of this kind is seen only when the first one has a value or is taken out. A graph that started and
has no record, since its process was killed or crashed, is evaluated again; after a second such start it is recorded as
`failed`. This holds too for exit status 86: the algebra ends the process, with the name of the condition on the error
output, where an identity of four dimensions meets an argument that is not barred. Under the conventional scheme every
index is written in the full dimension, so a product of two Levi-Civita tensors ends the process there. A graph whose
record is deleted from the file is evaluated again by the next `--resume`. The command expects the same graphs, model and
settings each time: a graph that was changed under the same name, and a changed or another model, are not noticed (only a
changed index-model block is), and the old records stay.

With `bmhv_direct` a run starts on new files, and a stopped run is void and cannot be resumed: a records file, a journal
or a group file that exists is refused (`DirectRecordsExist`), with or without the flag. Make such a run again on fresh
paths. The `started` line of the journal has the SHA-256 of the graph file that `import graphs` has read
(`graph_file_sha256`; `null` for a graph that came another way, for example from a saved state), so a reader can see whether a file was changed since. If a run
ended at a graph without a value, its `stopped` line also has the status and the error of that graph and the
digest and size of the records file (`records_sha256`, `records_bytes`): a program that runs many graphs can note the reason
from it and go on with the other graphs, but no value is read from such a run.

A graph that the Lorentz scheme refuses (an entry without
a kernel of the scheme, an admission or a guard of the scheme) is recorded at once as `refused`, with the name of
the refusal (`refusal`) and its message; it is never evaluated in another scheme, and a sum over a set of graphs
that contains it is not complete. Under the BMHV scheme one of these is `BarredLineIndex`: an index of a line or of
an external leg in dimension 4 (`mink(4, hedge(n))`), which would keep only the four-dimensional part of the line
or the leg. Write the index in the full dimension (a barred vertex embeds it with `PiBar`). In the numerator of a line
the second index of such a `PiBar`, `mink(4, edge(e, n))`, is allowed, and with it the same index at every other place of
this numerator: use its name for nothing else there. Or, if an index in dimension 4 is meant,
set `barred_line_indices = true` in `[global.generation.uv.lorentz_scheme]` (for the scheme `bmhv_direct` in its
nested table `[global.generation.uv.lorentz_scheme.bmhv]`); the record of every graph of the run
then names it; the record of a group of graphs does not, and `gammaloop-contract-networks` does not take such records.
The check is on an index: a momentum written as a compact scalar product in four dimensions
(`dot(Q(n, mink(4)), Q(n, mink(4)))`) is not seen. Another refusal is `UnreadTensor`: a tensor, a vector or a scalar
product in the data of a function declared as a scalar, in a denominator, or in another power that is no natural number, in
the numerator of a vertex or an edge; in the data of such a function a colour index is refused too. A third is
`UnsupportedPropagator`: GammaLoop does not read the denominator of a line in the model file. It writes `P^2 - M^2` with the
mass of the particle, or with the `mass` that the edge gives. A graph is refused if the model file has another denominator
than `P^2 - M^2` with the mass of the particle for one of its inner lines, or no propagator for the particle or its
antiparticle. A `mass` of the edge does not change this comparison. The term `1𝑖*M*Gamma` with the width of the particle may
stand in the file; it is not written. `UnreadPropagatorNumerator` refuses an inner line whose numerator in the model file
holds `Mass(id)`, `Width(id)`, `P(mu,k)` or `PSlash(i,j,k)`: write the mass and the width by the names of their parameters and
the momentum as `P(mu)` or `PSlash(i,j)`. The check of `UnreadTensor` runs when
the graph is evaluated and looks for slots: a momentum in components (`Q(n, cind(0))`) is not seen. Write no momentum
into the arguments of a function other than `dot` and the tensors. In those of a function declared as a scalar, of an
unknown function or of `exp`, the import stops with a panic, before a record is written, where it counts the powers of
the momenta (no `dod` is given); a graph with one in a `log` is refused at its key (`KeyValueHead`).
GammaLoop writes the denominators of the lines itself (`denom`); under the BMHV scheme a numerator that holds one with a
scalar product in its data gets no value. In a text of your own for the BMHV algebra, write the scalar product in the data of
`denom` with `dot` and without an index, `dot(Q(3, mink(d)), Q(3, mink(d)))`. With a named index,
`Q(3, mink(d, a)) * Q(3, mink(d, a))`, the text is refused (`IndexInScalarData`), also where its value would have been right:
the data of a function declared as a scalar are a label and no operands, and a contraction could change such a label.
A spinor, or a trace or a chain of matrices, is refused there too (`WordInScalarData`).
`--wall-limit <seconds>` records a graph whose evaluation runs longer as
`timed_out` (with the limit) and ends the process with exit status 124: run the command again with `--resume`, or, with
`bmhv_direct`, from the start on new files. A
journal `<file.jsonl>.journal` holds the times and ends with a `finished` line when the command completed; it is
locked while a process writes the file. `renormalize --capabilities <file.json>` writes the binary's build
identity, the record schema, the form of the record values per Lorentz scheme (`key_form`, an object with one entry
for each of `conventional`, `bmhv` and `bmhv_direct`), the named engine defects whose fix the binary's code holds
(`fixed_defects`, each declared only together with its regression test) and the largest vacuum loop count the
loaded integral data reach.

// docs-example: syntax
```text
set global file ./bmhv.toml
import model ./model.json
import graphs ./dots -p uv -i graphs
renormalize -p uv -i graphs --records ./records.jsonl
```

The file `bmhv.toml` chooses the scheme with the setting `lorentz_scheme`. Without it the scheme is `conventional`.

// docs-example: syntax
```toml
[global.generation.uv]
generate_integrated = true

[global.generation.uv.lorentz_scheme]
scheme = "bmhv"

[global.generation.uv.vakint]
evaluation_methods = ["rustred"]

[global.generation.uv.renormalization_prescription]
log_divergent = "PolePart"
massive_power_divergent = "PolePart"
massless_power_divergent = "PolePart"
```

With `scheme = "bmhv_direct"` the table `lorentz_scheme` also needs `direct_option = "A"` (the complete product at every root of
ghost number one, the reference) or `"C"` (only the orders of epsilon that are needed there).

Some written forms are refused in the BMHV scheme. Name no index `d_` and a number: the program gives such names to
summed indices, and the two look the same in print. The forms are listed in the section
"Written forms that need care in the BMHV scheme" of
#developer-link("uv-renormalization", "uv-renormalization.typ", "the architecture notes on UV renormalization"). Read it
before you write numerators, vertex rules or tensors by hand.

=== Groups of constants that two programs decide

Under `bmhv_direct` a record can hold groups of terms with constants that have to cancel (`retained_constant_groups`).
The engine reduces each of them exactly. The program `zside` decides them a second time, with code of its own, and
writes its verdicts into a side file. `gammaloop-contract-networks` takes a group out only if both agree that it is
zero. A side file names the source text of the decider that wrote it by its digest: side files made by another build of
the decider are refused, so run `zside` again after an update.
]
