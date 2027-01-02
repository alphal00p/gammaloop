= GammaLoop drawing architecture

#quote(block: true)[
#strong[Status:] Current contract; audited against the implementation on 2026-09-10

The pipeline, ownership, DOT parser fields, typed rendering data, path styles, and subgraph
sections describe the implemented drawing stack. The superseded `*-eval` and
placeholder-interpolation design is preserved separately in
#link("gammaloop-drawing-evaluated-fields-history.typ")[the evaluated-field proposal record].
]

This document describes the drawing path used by GammaLoop and the DOT syntax
that matters at each layer. The important boundary is:

- GammaLoop owns physics graph data, particle and momentum styling, and optional external-edge ordering or placement.
- Linnet/Linnest owns DOT parsing, half-edge graph shape, layout, and generic drawing primitives.
- Kurvst owns Bezier splitting, trimming, and path patterns.
- User-authored render templates are an optional drawing feature, not part of
  GammaLoop's generated physics interaction.

== Pipeline

GammaLoop drawing uses the same DOT files that describe the Feynman graphs. A
rendering run has these steps:

+ GammaLoop writes DOT graph files.
+ GammaLoop writes a model-specific `edge-style.typ`. This file maps particle
   names to Typst style dictionaries and exports callbacks named
   `source-style`, `sink-style`, and `edge-label`.
+ The drawing templates are extracted to `drawings/templates/`. GammaLoop owns
   its app templates there (`figure.typ`, `grid.typ`, `layout.typ`, `layout-core.typ`), while the
   shared Linnest/Kurvst package files keep their canonical workspace layout
   under `drawings/templates/crates/{linnest,kurvst}/typst/`, including the `linnest.wasm`,
   `ec-layout.wasm` and `kurvst.wasm` plugins that the extracted `justfile` passes to the renderer.
+ Clinnet stages the input DOT and a generated Typst entrypoint for each graph, then the `linnet`
   CLI compiles it with an external Typst 0.15 executable. Its thin DOT adapter parses that input
   and delegates graph styling, layout, and drawing to Linnest's generic renderer.
+ `linnet-py` owns a separate in-process preparation boundary. It serializes only names, indices,
   incidence, flow, and orientation into a versioned `linnest-graph-spec` CBOR document; arbitrary
   Python `.data` and DOT `GlobalData` never enter it. The wheel embeds Linnest, Kurvst, CeTZ 0.5.1,
   oxifmt 1.0.0, and MiTeX 0.2.6, stages them with the graph spec, and invokes the embedded Rust Typst compiler. It has
   no Clinnet library dependency and does not discover or launch a Typst executable.
+ Both preparers invoke Typst with constant-sized process arguments. Their generated entrypoints
   statically import the selected template and each referenced user module once, materialize the
   native configuration dictionary, and call the template's mandatory `render(config)` export.
   Configuration is not
   flattened into `sys.inputs`; the Python entrypoint adds `graph-spec-path`, while Clinnet adds
   `data-path` for its DOT adapter.
+ Linnest owns the generic figure/layout implementation. It has no particle, momentum, amplitude,
   or cross-section mode. The GammaLoop path supplies its generated template bundle instead,
   binding the model-specific `edge-style.typ` callbacks and interpreting GammaLoop-owned options
   for its generic, amplitude, and cross-section presets.
+ The DOT and Python adapters first construct a native Linnest graph, then call the shared
   `attach-elements(g, elements)` operation. This uses `graph.map` normalization for structural
   fields such as positions and spring lengths while preserving native Typst data.
+ GammaLoop optionally prepares the dangling endpoints, then supplies ordinary physics style
   callbacks and mode-specific `layout-defaults` to Linnest's `layout-graph(config, g)`.
   Linnest applies final labels and styles with `graph.style`, measures them, translates generic
   constraints and subgraphs, executes layout passes, adjusts label offsets, and draws. Explicit
   pass options override the mode defaults. GammaLoop has no duplicate rendering pipeline.
+ `draw` uses ordinary Linnest node and edge styles for a model-neutral graph. GammaLoop's selected
   template installs the particle and momentum callbacks from `edge-style.typ`. It draws edges and
   labels first, then nodes last so nodes sit on top of edges.
+ FeynKit's Python diagram displays draw natively. `FeynmanDiagram::to_scene` describes the drawing
   `to_linnest` asks Typst for: the graph spec with external-leg pins, particle strokes, decorations
   and flow arrows, label sources, and inspection details. `linnest::svg` lays it out with ImPrEd,
   paints Kurvst geometry, and places labels with the same annotation search; embedded Rust Typst only
   typesets the label pages. Configurations that need Typst (templates, selectors, graph styles,
   drawing options, titles) and cross sections, whose initial states open before layout, still
   compile this Typst renderer.

The rendering contract has no evaluated-string mode. Generated particle styles are ordinary
Typst dictionaries/functions in `edge-style.typ`, backed by
#link("../../assets/embedded/drawing/templates/physics-edge-style.typ")[GammaLoop's
`physics-edge-style.typ`].
Custom executable Typst enters only through an explicitly imported module; DOT strings and plain
Python strings remain data.

== Components

/ `crates/gammalooprs`: Generates physics DOT and the model-specific `edge-style.typ`. It decides how
  a particle should look: photon wave, gluon coil, scalar dashed line, mass
  dependent thickness, labels, and related policy.

/ `crates/linnet`: Provides the half-edge graph data structure and DOT parser. Its parser turns
  invisible DOT nodes into dangling half-edges and preserves unconsumed
  attributes as statement dictionaries.

/ `crates/linnest`: Provides the Typst-facing wasm plugin and Typst wrappers. It parses DOT or a
  versioned native graph spec into graph bytes, owns the generic `render(config)` implementation,
  lays out node and edge positions, exposes graph queries, and provides the domain-neutral CeTZ
  draw API.

/ `crates/kurvst`: Provides the Typst-facing curve wasm plugin. It splits and trims Bezier
  curves, builds Hobby curves through edge layout points, and generates wave,
  zigzag, and coil path patterns.

/ `crates/clinnet`: Provides the external-Typst CLI used to batch-render DOT files and assemble
  grid PDFs. Its generic template is a thin DOT-ingestion adapter over Linnest's renderer. Every
  custom figure template must export `render(config)`.

/ `crates/linnet-py`: Owns Linnet `HedgeGraph` topology through a selectable vector or forest node
  store. It exposes declarative construction, graph-bound subgraphs, topology algorithms and
  transformations,
  typed drawing metadata and render configuration, explicit DOT codecs, and module references.
  Subgraphs retain Linnet's native half-edge set and add only the zero-crown node IDs that the set
  cannot represent, keeping isolated nodes visible to Python graph operations.
  Its rendering methods and notebook SVG display prepare a versioned CBOR topology and typed Typst
  configuration, then compile the staged standalone project in-process through the `typst` Python
  package. It shares Linnest's renderer with Clinnet but owns its native preparation and package
  staging.

GammaLoop's particle policy is ordinary Typst styling and has no Python dependency. Its exported
`figure.typ` is a DOT adapter requiring `data-path`; Python's renderer supplies `graph-spec-path`
instead, so selecting that figure directly from Python is not supported. Python callers can use
generic `DrawingSelectors` or an imported Typst styling module, and retain Python's separate data
model. The editable Python physics example is an independent example, not GammaLoop infrastructure.

== Data Ownership

GammaLoop DOT has two kinds of data.

Physics data is read by GammaLoop when a graph is parsed as a physics graph.
Examples are `particle`, `pdg`, `lmb_id`, `num`, `int_id`, and
`overall_factor`.

Generic drawing data is read by Linnest's drawing template. Examples are display labels,
half-edge compass points, and subgraph selections by compass. Particle and cut identifiers are
GammaLoop template extensions rather than Linnest drawing fields.

The Python API makes this boundary explicit. `Node.data`, `Edge.data`, and
`HalfEdge.data` retain arbitrary Python objects by identity; the renderer never inspects or
serializes them. Their corresponding mutable `drawing` views accept only the closed native value
model and template extensions. Python drawing selectors may inspect live element views, but only
their validated results enter `config.elements`.

DOT conversion is a separate, explicit boundary. Python import and export require a `DotCodec`.
The canonical Linnest codec retains its supported drawing subset while dropping arbitrary element
`.data`; the topology codec drops element data and drawing. Both preserve graph and element names
and the separate `GlobalData`. Rendering does not use either codec to guess a representation for
arbitrary `.data`: it stages a versioned topology-only CBOR graph spec separately and sends typed
drawing records through `config.elements`.

The same DOT file may contain both kinds of data for drawing. If a manually
decorated DOT file is later fed back into GammaLoop's physics parser, keep in
mind that drawing-only fields may produce unknown-attribute warnings unless the
physics parser has explicitly whitelisted them. The drawing templates treat
GammaLoop-only physics fields as ordinary metadata unless a callback chooses to
use them.

== DOT Shape

Use DOT `digraph` syntax:

```dot
digraph demo {
  graph [overall_factor="1"];
  edge [particle="a"];

  ext0 [style=invis];
  ext0 -> v0:0 [id=0, is_cut=0, initial_state_connection=true];
  v0:1 -> v1:2 [id=1, particle="d", lmb_id=0];
  v1:3 -> ext1 [id=2, particle="a", is_cut=0, initial_state_connection=true];
  ext1 [style=invis];
}
```

Important parser rules:

- `style=invis` on a node marks that node as a dangling external half-edge. It
  is not a normal drawn node in the half-edge graph.
- An edge from an invisible node to a real node becomes an incoming dangling
  half-edge at the real node.
- An edge from a real node to an invisible node becomes an outgoing dangling
  half-edge at the real node.
- An edge between two invisible nodes is invalid.
- `node:port` and `node:port:compass` are preserved as half-edge data. The port
  becomes the hedge id/port label; the compass is used by drawing subgraphs such
  as `subgraph.compass(g, "e")`.
- `edge [key=value]` and `node [key=value]` defaults are merged into individual
  edges and nodes before GammaLoop or Linnest sees the final statements.
- Attribute values are handled as strings after DOT parsing. Quote complex
  expressions and values containing spaces or punctuation.

== GammaLoop DOT Syntax

GammaLoop expects canonical attribute names. Some older aliases may be mentioned
by warnings, but new DOT should use the names below.

=== Graph Attributes

/ `num`: Global numerator factor. Default is `1`.

/ `overall_factor`: Symbolica expression multiplying the graph. Default is `1`.

/ `projector`: Optional projector expression. If omitted, GammaLoop builds the polarization
  projector from external particles.

/ `params`: Semicolon-separated Symbolica expressions used as additional parameters.

/ `group_id`: Optional graph-group id. Graphs with the same group id are evaluated as one
  group.

/ `is_group_master`: Boolean marking the master graph inside a group. If no master is provided,
  GammaLoop chooses one.

Export-only graph attributes include `overall_factor_evaluated`; they are useful
for inspection but are not input knobs.

=== Node Attributes

/ `int_id`: UFO vertex-rule id. If omitted, GammaLoop infers the vertex rule from the
  oriented incident particles when possible.

/ `num`: Explicit vertex numerator. If present, it is used instead of a UFO vertex
  rule.

/ `dod`: Degree of divergence override for the vertex.

/ `name`: Optional semantic name stored on the parsed vertex. The DOT node id itself is
  still the graph topology handle.

GraphViz-only presentation fields such as `label`, `shape`, `style`, `pos`,
`color`, and `fillcolor` are ignored by GammaLoop's physics parser.

=== Edge Attributes

/ `id`: Numeric edge id. Linnet consumes this as the internal edge index rather than
  keeping it as a normal edge statement. Drawing callbacks expose the drawn edge
  index as `eid`.

/ `particle`: Model particle name, for example `"a"`, `"d"`, `"d~"`, `"g"`, `"ghG"`, or
  `"W+"`.

/ `pdg`: Alternative to `particle`; looked up through the model PDG code.

/ `mass`: Symbolica mass expression. With `particle`, this overrides the model mass for
  that edge. Without `particle`, it creates a mass-only scalar-like edge.

/ `dir`: DOT direction/orientation. `forward` means default orientation, `back` means
  reversed, and `none` means undirected. If omitted, GammaLoop derives the
  orientation from the particle.

/ `source`, `sink`: Linnet half-edge payloads, which GammaLoop does not read. The
  `ufo_order` slot statements of earlier exports are refused: FeynKit assigns slots from
  the interaction.

/ `lmb_id`: Loop-momentum-basis id for a chosen loop edge.

/ `is_cut`: The initial-state connection of a sewn internal edge, or the shared key of
  the two dangling halves of a split one. Drawings open sewn edges into forward
  scattering.

/ `num`: Explicit edge numerator. The parser localizes `edgeid(...)`, `sourceid(...)`,
  and `sinkid(...)` placeholders to the concrete edge and hedge indices.

/ `dod`: Degree of divergence override for the edge.

/ `name`: Optional semantic edge name.

/ `is_dummy`: Boolean marking a dummy edge. Dummy edges are filtered out of some physics
  operations and vertex matching.

/ `momtrop_edge_power`: Optional Symbolica expression controlling the momentum power used by the
  momtrop sampler. This does not change the graph topology.

/ `vakint_edge_power`: Optional integer controlling the momentum power used by vakint evaluation.
  This does not change the graph topology.

Physics DOT exporters may also write `lmb_rep`, a display field that import never
reads, and the `dod_autogen` marker, which import reads to keep the `dod` beside it
flagged as generated; that `dod` must equal the generated value. None of these is normal user input.

== Drawing DOT Syntax

The drawing templates receive the parsed graph after Linnest layout. All
unconsumed DOT statements are available to callbacks as edge or node data.

=== Node Data In Drawing

The `draw` callback data for nodes includes:

- `vid`: zero-based node index in the drawn graph.
- `node`: the full node object.
- `name`: the node name.
- every node statement preserved from DOT.

By default, `draw` uses the node name as the label and computes a circle radius
that fits the label. Users can override this in Typst with `node-label` and
`node-style` callbacks.

=== Edge Data In Drawing

The `draw` callback data for edges includes:

- `eid`: zero-based edge index in the drawn graph.
- `edge`: the full edge object.
- `source-statement`: source half-edge statement, if present.
- `sink-statement`: sink half-edge statement, if present.
- `source-half-edge`: source half-edge object with node, hedge, port, and compass data.
- `sink-half-edge`: sink half-edge object with node, hedge, port, and compass data.
- `orientation`: `default`, `reversed`, or `undirected`.
- `ext`: boolean, true for dangling half-edges.
- every edge statement preserved from DOT.

GammaLoop's generated `edge-style.typ` uses `particle` to look up the default
edge style. A user can add drawing-only fields without affecting the generated
GammaLoop styles.

== Typed Render Configuration And Precedence

`Graph.render_config` stores typed `GraphStyleOptions`, ordered `LayoutSettings`, `DrawOptions`,
and Python `DrawingSelectors`. A sparse per-call configuration overlays the graph configuration.
Python renders geometry directly to SVG and uses Typst only for labels and titles. Ordered
layout passes continue natively from the preceding geometry; unsupported executable styles
raise an error. Python exposes no custom templates, document-source compiler, or bundled
Typst plugin assets.

The `Graph.render_config` object itself is live and mutable, while its nested option objects are
immutable values whose getters reconstruct copies. Replace `style`, `layouts`, `drawing`, or
`selectors` after changing an option. `RenderSettings.overlay` returns a new configuration, and
per-call overlays do not mutate the graph configuration.

The shipped Python notebook display is always generic, even when topology has dangling edges. Core
Linnet has no `RenderMode`, `PhysicsOptions`, or topology-based diagram inference. GammaLoop's CLI
and generated bundle select GammaLoop's `figure.typ` and provide its mode and particle settings as
template-owned options. Those standalone Typst bundles are separate from Python's native renderer.

In standalone Typst bundles, attachment correlates node, edge, and half-edge records by topology index before optional domain
preparation. Linnest composes edge layers once: graph defaults, explicit draw edge styles, record
edge styles, draw endpoint styles, then endpoint-local styles. Native labels and callbacks remain
Typst values. Explicit XY placement remains authoritative; GammaLoop's external preparation always
replaces dangling depth with a hard zero pin, including unmatched cuts and pre-positioned legs.

Generic Python selectors run before staging and may inspect arbitrary element `.data`. They return
detached `NodeDrawing`, `EdgeDrawing`, or `HalfEdgeDrawing` values and fill only fields that the
element did not set explicitly. Selector results never become Typst callbacks and arbitrary
Python objects never enter `config.elements`.

Plain strings are escaped content. `None`, `AUTO`, and `INHERIT` have distinct native meanings;
lengths, colors, strokes, marks, labels, layouts, routing, and the remaining finite choices use
their value classes or enums. A `TypstModule` reference is the only executable extension point:
its `value`, `content`, or `function` export is statically imported, and `call`/`bind` produce a
validated reference. The renderer does not accept raw Typst expressions and does not call
`eval`.

These rules complement the generated particle callback implementation in
#link("../../assets/embedded/drawing/templates/impl/physics-edge-style.typ")[the GammaLoop-owned
implementation]; its public callback API lives in
#link("../../assets/embedded/drawing/templates/physics-edge-style.typ")[the same GammaLoop
template bundle].

== GammaLoop Physics Styles And External Placement

The generated model map supplies line geometry and particle labels. The same callbacks work with
DOT graphs and graphs built directly in Typst:

```typst
#import "physics-edge-style.typ" as physics
#import "layout-core.typ": autogen-external-edge-fields
#import "crates/linnest/typst/src/lib.typ": graph
#import "crates/linnest/typst/src/render/layout.typ" as renderer

#context {
  let g = graph.build({
    graph.node(<interaction>)
    graph.edge(graph.sink(<interaction>), particle: "g")
  })
  g = renderer.attach-elements(g, (:))
  g = autogen-external-edge-fields(g, graph: graph)
  g = graph.style(g, ..physics.style(momentum-arrows: true))
  renderer.layout-graph((:), g)
}
```

Momentum arrows are opt-in. Their default combined label stacks the particle-map label above
`$q_(#edge.eid)$` or the routed momentum, in 10pt text by default; explicit labels take precedence.
Routed sums of at least `label-stack-terms` (default `3`) terms split over two lines, and
`label-stack: false` restores one line joined by `label-separator`. `show-momentum: false` and
`show-particle: false` suppress the corresponding portion. Neither a cut sewing tag nor a
momentum expression renumbers the edge ID.

The momentum geometry follows the Xbox example: offset `0.35`, visible length `1.0`, and no ratio cap.
GammaLoop uses a rounded `1pt` stroke and a straight arrowhead at scale `1.1`. Its ink and accent
colors are available through `physics.palette`; nodes use a transparent fill and a `1.45pt` outline.
The label gap is `0.20`, reduced to `0.10` when momentum labels are disabled. Use
`momentum-arrow-side: auto`, `"left"`, or `"right"` relative to source-to-sink flow.
Automatic sides follow the edge's bend relative to its source-to-sink chord, independently of
label visibility, size, or relaxed position. Straight edges, dangling legs, and closed chords
use the signed offset as a deterministic fallback. The label carrier uses that same side;
turning momentum labels off never selects the opposite side of the edge.
`momentum-arrow-shift` moves the arrow; `momentum-label-shift` defaults to that shift but can be
set independently. `momentum-label-anchor` controls label anchoring. These options also accept
per-edge `momentum-*` fields. A full-path `label-only: true, label: auto` carrier reuses the
ordinary measured label, preventing arrow-length changes from clamping its location. Explicit
style arrays can remove the carrier; the ordinary edge label then supplies the fallback.
Prepared external legs keep their combined labels outside the free endpoint. Their automatic
anchor follows the actual direction from the attached node to that endpoint, so explicit
placements can put incoming or outgoing legs on either side. Left endpoints anchor east, right
endpoints west, and vertical endpoints anchor south or north; explicit user anchors take precedence.
Their default momentum style leaves Linnest's solved label position intact; explicit momentum
shifts or `momentum-label-anchor` select the path-relative placement instead. Unmatched cut legs receive the same outward anchors.
A dangling leg that `overlays.to-annulus` glues to the annulus seam (`annulus-seam: true`, on the
edge or its data) has no free endpoint: its label follows its carrier like a paired edge's, at
least the painted edge band (`0.06` plus pattern amplitude) and its `label-gap` (`0.15` by
default) from it, as in native SVG's annulus scenes. Only an authored `label-pos` (the edge
record's `label-pos-set`) pins such a label; positions computed by layout do not. A crowded carrier-following
label may step out by the gap tiers `0.30` and `0.62` (biases `0.10` and `0.35`) in both
renderers, native SVG's `DEFAULT_GAP_TIERS`.
Amplitude and cross-section layout presets use label length scale `0.45` with momentum labels
and `0.30` without them; explicit layout-pass settings still take precedence.

Use `just draw --input debug=true` to show Linnest's ordinary node IDs `$n_i$` and all half-edge
IDs `$h_i$`, independently of momentum arrows. The `just draw-debug` shortcut writes
`drawings-debug.pdf`. This selects ID labels without CeTZ canvas debug guides. Native
`style.node-label` and `draw.show-half-edge-ids` overrides remain authoritative, and explicit
endpoint labels retain Linnest's normal precedence over the generated half-edge IDs.
The typed GammaLoop entrypoint accepts the same flag as `config.options.debug`; the direct
`layout` adapter accepts `debug: true`.

Half-edge labels have two more independent modes. `show-half-edge-ids: true` labels every
half-edge with `$h_k$` and draws no node IDs; `show-tensor-indices: true` labels it with the
tensor indices that the numerator attaches to that half-edge. Spin comes first:

- spin $<= 1$: no index;
- even spin $2n$: $n$ bispinor indices (Spenso `bis`);
- odd spin $2n + 1 > 1$: $n$ Lorentz indices (`mink`).

Color follows. On the source half-edge, color `3` gives a fundamental index (`cof`), `-3` its
dual, `6` a sextet index (`cos`), `-6` its dual, and `8` an adjoint index (`coad`). Sink
half-edges conjugate the triplet and sextet. The `k`-th index of a family on half-edge `h` is
GammaLoop's numerator index `hedge(h, k)`, with `k = 1` for a unique family, and both renderers
print it exactly as Spenso's tensor display prints that index: `index-style: "alphabet"` (the
default) takes the half-edge's letter of the family's palette, such as `$lambda$` and `$e$` for
a gluon on half-edge 4, where half-edges 0 to 7 take the eight Lorentz, fundamental and sextet
letters without a subscript and half-edges 0 to 5 the six bispinor and adjoint ones; `"graph"`
writes the half-edge number, as in `$mu_4$` and `$mu_(4.2)$`, with dual color indices unbarred,
as in `$i_0$`; `"raw"` keeps Spenso's own `hedge` notation. `show-dimensions: true` prints the
whole slot, as in `$upright("mink")_4^lambda$`. FeynKit's native scenes take these from
`SceneOptions::tensor_display`, and its `to_linnest` output prints every style and dimension
setting as trusted math content in a top-level `tensor-index-labels` dictionary, keyed by
half-edge ID and passed to the templates as a render option; the labels extend the numerator's
own indices: a numerator slot lends its dimension, such as `D`, and the numerator keeps exactly
the labels it prints alone. Endpoint data never supplies labels, and the templates never
evaluate it: they print only validated half-edge IDs and ordinals. Without that option the
templates emulate the same labels, short of numerator collisions. The particle-map entries carry UFO `spin` and `color` codes for this
purpose, and FeynKit's model `edge-style.typ` dictionaries do the same. Explicit `indices` on
endpoint data, or in a port statement that is a JSON object whose `indices` entries are index
names or dictionaries with a known `kind`, override the derived set. Typst's `json` has no
fallible form, so the templates check a statement's JSON grammar before decoding it: other
brace-prefixed statements, such as a DOT port `source="{port}"` or a hand-written
`external="{leg}"`, stay plain statements instead of aborting the render. With both modes on, a
label reads `$h_k : lambda, e$`; a half-edge without indices shows only `$h_k$`. Labels use the
diagram's native half-edge ID: explicit `diagram-hedge` endpoint data, as FeynKit emits it,
takes precedence over inspection identities and then over the original half-edge of an opened
cut, so an opened initial-state leg keeps the ID of the half-edge it came from. Linnest's own
`h_i` fallback and its identity links resolve the same precedence. FeynKit's inspection
identities (`source-hedge`, `sink-hedge`) name the same native half-edges in both renderers, so a
displayed `$h_k$` is the half-edge its link selects and `subgraph(half_edges=...)` accepts.
Inspecting a half-edge names its side of the edge, whether or not its indices are drawn: FeynKit
adds a `source-details` and a `sink-details` object to the inspection data, each with a `summary`
such as `g · source · μ, a`, the `properties` rows of the compact card an inspector shows on hover,
which name the representation and dimension of every index, and the `expanded-properties` rows that
pinning the card adds, which hold the slot expression in the numerator. Linnest takes both
objects out of the shared data and merges each one into the link of its own half: the `properties`
after the edge's own rows and in place of those with the same label, every other field in place of
the edge's. An edge link therefore carries neither object and an opened cut keeps the side it draws.
An inspector shows the optional `chip` and `badge` beside the ID and `context` on the line below, as
TensorNetwork drawings set them, and names the half-edges of an edge from its `source-hedge` and
`sink-hedge`, which both renderers fill in with the displayed half-edge IDs where the inspection
data leaves them out. The hover cards of HTML galleries pin and dismiss in the same way, over static
views and live layouts. A card offers pinning only while its target is unselected, since clicking a
selected one deselects it. A host that handles the clicks on a target itself, as the LTD explorer does, marks it
with `data-linnet-hover-only`, since its card can never be pinned and shows all rows on hover. The details of a half never replace its topology: Linnest ignores an `edge`,
`source`, `sink`, `orientation`, `source-hedge`, `sink-hedge`, `half-edge`, `node`, `flow` or `pair`
among them. Label links in
Linnest's native SVG also name their side in `data-linnet-half-edge-target` and keep a `<title>` in
the compact widget transport, where other hit regions leave it to the popup.
Half-edge labels are set at 60% of the `9pt` text size (`5.4pt`: Linnest's `0.60em`, the physics
`half-edge-label-size: 5.4pt`, 72% of the `7.5pt` physics edge-label size, and native MathML's
`mathsize="60%"`, centered in its `foreignObject` by a flex container, which sets it on no
`9px` line strut). The label source keeps its `<mstyle mathsize="60%">` wrapper, but a typeset
page and the browser measurement probe move a sole wrapper's `mathsize` onto the outer `<math>`,
since Firefox otherwise keeps the `<math>` box at `9px` (an `11pt` box for a `7.2pt` `h_3` estimate)
and paints subscripts into the leaders. Labels are set in the secondary
`palette.half-edge` ink (`#6d597a`, `#cbb8d9` in dark themes) unless a custom `label-fill` is
inherited. Linnest sets the label in `0.60em` around the label content, so an absolute physics size
is kept and an `em` size scales the `0.60em`. Each label prefers `0.25` of its half from the vertex
(`0.75` on a sink half, whose vertex is at its end, self-loops included) and slides at `16` steps
within most of its half, arc fractions `[0.14, 0.85]` of a source half or `[0.15, 0.86]` of a sink
half, widened to include an explicit `position`, so the labels around a crowded vertex stagger along
their halves. In native LTD scenes, whose explorer swaps in cut and pole split variants that leave
each paired half a stub of at least `0.3` of its length, paired halves slide only within
`[0.14, 0.28]` of their vertex (mirrored on sink halves), so each leader's dot stays on the painted
stub. Crowded labels then step out by six gap tiers: `0.22`, `0.45` and `0.70` (biases `0.10`,
`0.25` and `0.50`), about a half, one and one and a half label heights; a costlier `1.15` (bias
`0.80`), nearly three heights, that lets a label of a crowded vertex leave the pocket between short
halves; and `1.60` and `2.10` (biases `1.00` and `1.30`), which let a label whose scripts stack
step past a neighbour as tall, or past a momentum label. A half-edge label's collision
padding is `0.08`, so it can sit close to its vertex and neighbours. In a drawing with half-edge
labels the other labels pad by `0.15` instead of the shared `0.6`, which would push particle labels
off their curves beside the small half-edge labels; `label-collision-padding: auto` selects either
default, and an explicit value overrides it. The Typst plugin and the native search read the same
per-placement `label-padding` and gap tiers. A leader ties each label to its half in both
renderers: a dot of radius `1.15pt` on the half where the label
was placed, with a `0.45pt` paper halo, and a `0.55pt` round-capped hairline at 65% opacity from
the dot toward the label center that stops `0.08` graph units (`1.08pt`) short of the label box, omitted when
the dot lies within `0.04` of the way to that padded box. Leaders paint over edges, patterns and
arrowheads and under momentum arrows, fixed ones included, labels and vertices; they are not
collision strokes, but the shared label search of both renderers scores each candidate's leader:
entering another label's padded box costs `4 + 4 * depth / short_side`, two leaders crossing cost
`0.5`, and a label with a leader whose padded box meets another label's pays a fixed `16` penalty
on top of box-overlap cost, so the search prefers separating label boxes, then avoiding leader cuts,
and finally untangling crossed leaders. The same `16` penalty applies per node or other obstacle that
covers part of the label's text, since vertices paint over labels. Only native SVG paints half-edge
labels last, above the vertices and every hit region, so that the hit box of a wide vertex, which has
the size of the vertex, never takes the pointer from a label beside it. Native SVG writes the leaders as `.linnet-half-edge-leader` groups in the half-edge
ink with a white halo and `pointer-events="none"`, which the explorer's sanitizer keeps and
`themed_svg` restates in CSS;
Typst writes the 65% opaque hairline as the eight-digit `#6d597aa6`, which `themed_svg` maps to
`--feynkit-half-edge-leader` (`#cbb8d9a6` in dark themes) beside the half-edge ink and surface.
Typst's `half-edge-label-style` accepts `leader: false` to drop a leader and `leader-color`,
which the physics callback sets to the label's ink, or to the half-edge ink for a gradient or
tiling label fill; a gradient or tiling `leader-color` paints the hairline without fading it.
The physics `half-edge-label-style` callback
keeps each label box `0.26` plus the pattern amplitude from its carrier (native SVG clears the
painted band, `0.06` plus the amplitude, by `0.20`), so that even on a straight half each
leader's hairline runs `2.43pt`, past its `1.375pt` dot and halo, and, with momentum arrows
on, prefers the side opposite the drawn
arrow, honouring `momentum-arrow-side` and `momentum-arrow-offset` endpoint data as the arrow
does: a paired edge's single arrow follows its source endpoint, and a dangling edge's follows
its only endpoint. The side stays a preference, so crowded labels may still cross or step
out. The `half-edge-label-offset` and `half-edge-label-side` options override both choices;
an explicit side is fixed. A draw-level `half-edge-label-style` patches this callback rather
than replacing it.

From the CLI, `just draw-half-edge-ids` and `just draw-indices` write `drawings-half-edge-ids.pdf`
and `drawings-indices.pdf`, and `just draw --input show-half-edge-ids=true --input
show-tensor-indices=true` combines them. `debug=true` still implies half-edge IDs unless
`draw.show-half-edge-ids` overrides it. Linnest itself exposes the generic `half-edge-label` and
`half-edge-label-style` callbacks on `draw` and `graph.style`; an explicit `draw` value of `none`
inherits the `graph.style` callback. The style dictionary may set the
placement keys `position` (arc-length fraction along the half-edge, also for an explicit
`anchor`), `side` (fixed `"left"`, `"right"` or
signed number), `preferred-side` (where an automatic side starts), `offset`, `gap-tiers`,
`leader` (`false` drops the leader), and `leader-color`.
Without an explicit `anchor`, half-edge labels join the label collision search, sliding along
their half, crossing it with an automatic side, and stepping out by their gap tiers to avoid
vertices, painted edges and other labels. With `identity-targets`, the label text links to its
half-edge identity. Native SVG scenes expose the same modes through
`SceneOptions::show_half_edge_index`, `SceneOptions::show_tensor_indices` and
`SceneOptions::tensor_display`, which hepkit surfaces as `DiagramStyle(show_half_edge_index=...,
show_tensor_indices=..., tensor_settings=..., index_style=..., show_dimensions=...)`. Scenes from
`FeynmanDiagram::to_scene` and `SceneOptions::process_scene` render through their
`Scene::svg_theme`, `feynkit_graph::themed_svg`, so standalone SVGs follow light and dark themes;
node fills marked `data-linnet-literal-fill` keep their color, and explorer thumbnails drop the
theme to paint in the surrounding text color.

CLI paint overrides accept named colors and hex colors, for example
`just momentum_paint='#3d2645' draw-momentum`.

Amplitude preparation orders incoming and outgoing edges by edge ID and places their columns.
Cross-section preparation pairs sides through `is_cut`, places incoming legs in the left column
and outgoing legs in the right column, and hard-pins each pair to the same Y coordinate.
A cross section may also arrive as the unsplit forward-scattering graph: each initial-state
connection is one edge between two vertices, tagged by `is_cut` (compact DOT, FeynKit's native
drawing) or by the `connection` of a non-null `external` statement (annotated FeynKit DOT).
Before mode detection, `layout` calls `open-initial-states` from `layout-core.typ`, which opens
each such edge into a left leg at its sink and a right leg at its source, both carrying the tag.
Final-state cut edges stay paired. FeynKit's generated document calls the same function. The
option `split-initial-state=false` (`config.options` or the `layout` argument) keeps the edges
sewn, and auto mode still lays such a graph out as a cross section; dangling-pair inputs need no
opening and render unchanged.
Explicit user XY placements retain precedence over automatic placement; supplying one axis
does not disable automatic placement of the other.
Whenever preparation runs, every dangling edge receives `graph.pos(z: graph.pin(0))`, even if
already placed or missing a matching cut tag. Internal edges and node depths are untouched.

== Pattern Style Dictionaries

Kurvst patterns are selected through Typst style dictionaries, not through a
special physics DOT field. A style dictionary may contain:

- `pattern`: `"wave"`, `"zigzag"`, `"coil"`, `"normal"`, or `"curve"`.
- `pattern-amplitude`
- `pattern-wavelength`
- `pattern-phase`
- `pattern-samples-per-period`
- `pattern-coil-longitudinal-scale`
- `pattern-accuracy`

Style dictionaries may also contain path-geometry keys. Linnest consumes these
keys while resolving graph edge layers and delegates the actual path operations
to Kurvst's path-in/path-out helpers:

- `offset`: normal offset for the half-edge path.
- `length`: maximum visible arc length for a centered parallel path.
- `ratio`: maximum visible fraction of the base edge length for a centered
  parallel path.
- `resolve-length`: how to combine `length` and `ratio`.
- `accuracy`: Kurbo fitting tolerance for the parallel path.
- `optimize`: whether Kurbo should optimize the fitted path.
- `offset-side: "label"`: choose the sign of `offset` so the path is on the
  same side as the edge label.

`draw` also accepts `edge-offset`, `edge-length`, `edge-ratio`,
`edge-resolve-length`, `edge-accuracy`, and `edge-optimize` as defaults for both
half edges. Derived paths are computed on the base edge geometry before patterns
and other decorations; node outsets then trim the shifted path, so it remains
shortened at node boundaries. When both length and ratio limits are set,
`resolve-length` decides which visible span to use. For paired edges, Linnest
computes that centered visible interval once on the full edge and then projects
it onto the source and sink halves, so a short layer can cross the source/sink
split instead of being shortened independently on each half. The reusable
operations live in Kurvst (`layer`, `center-outset`, `segments`, and `length`);
Linnest's `draw` layer only maps graph styles and label
positions onto those primitives.

Kurvst follows CeTZ's Rust boundary style: Typst sees explicit CBOR wire
dictionaries and Rust converts those dictionaries to `kurbo::BezPath` internally.
That keeps the public Typst API path-in/path-out without tying path objects to
Kurbo's serde representation.

GammaLoop-generated particle styles produce these dictionaries directly. Python callers express
the same values through typed edge and half-edge drawing styles, or reference a dictionary
exported by an explicit `TypstModule`. A DOT attribute is never interpreted as Typst source.

== Subgraph Drawing

Subgraph shading is a drawing feature. In Typst, callers can construct a
subgraph and pass it to `draw`:

```typ
#let east = subgraph.compass(layed-out, "e")
#draw(layed-out, subgraph: east)
```

Compass subgraphs use half-edge compass data from DOT ports such as `v:0:e` or
from Typst-built half-edge dictionaries such as `(node: a, compass: "e")`.

`draw` shades included half-edges with `subgraph-edge-style`. By default this
is an underlay, so the normal edge style remains visible on top.

== Practical Guidance

For GammaLoop-generated diagrams:

- Put physics data in canonical GammaLoop fields.
- Let GammaLoop generate `edge-style.typ`.
- Use the GammaLoop DOT template through Clinnet, or its styling callbacks directly in Typst.
- Put executable custom styles in an imported Typst module, not in DOT strings.

For manually edited drawing DOT:

- Use `display-label` or `label` as data labels; templates do not expand `{field}` placeholders
  or recognize `label-template`.
- Keep custom styles in the typed render configuration or an imported Typst module instead of a
  DOT string.
- Treat drawing-only DOT as a render artifact if those fields are not yet
  accepted by the GammaLoop physics parser.
