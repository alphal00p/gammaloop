// Public drawing API.
//
// Keep the user-facing drawing functions and their documentation here. The
// helper-heavy implementation lives in `impl/draw.typ`.

// Keep wrapper captures limited to their implementation functions.
#import "impl/draw.typ": (
  _overlay-style as _impl-overlay-style,
  draw as _impl-draw,
  edge-halves as _impl-edge-halves,
  to-cetz-edge-halves as _impl-to-cetz-edge-halves,
)

#let _overlay-style = _impl-overlay-style

/// Split a laid-out graph edge into source and sink half-edge paths.
///
/// The returned dictionary has `source`, `sink`, `curve`, and `split-gap`. The
/// path follows the source route points, edge layout point, and reversed sink
/// route points. The split point is the edge layout point, so a zero-gap pair
/// joins smoothly there. Repeated consecutive routed points are collapsed for
/// drawing. `split-gap` reports the effective gap when a requested half-gap is
/// longer than either half-edge.
/// -> dictionary
#let edge-halves(
  /// Edge record returned by `graph.edges(layout(g))`. -> dictionary
  edge,
  /// Node records returned by `graph.nodes(layout(g))`. -> array
  nodes,
  /// Hobby curl used for the source-to-edge and edge-to-sink curves. -> float
  omega: 1.0,
  /// Arc-length trim applied at the source node side. -> int | float
  source-outset: 0,
  /// Arc-length trim applied at the sink node side. -> int | float
  sink-outset: 0,
  /// Total arc-length gap centered on the edge layout point. -> int | float
  split-gap: 0,
  /// Arc-length accuracy used while trimming. -> float
  accuracy: 0.001,
) = {
  _impl-edge-halves(
    edge,
    nodes,
    (
      omega: omega,
      source-outset: source-outset,
      sink-outset: sink-outset,
      split-gap: split-gap,
      accuracy: accuracy,
    ),
  )
}

/// Draw the two halves of a laid-out graph edge through CeTZ.
///
/// `source-style` applies from the source node to the edge layout point, and
/// `sink-style` applies from the edge layout point to the sink node.
/// -> content
#let to-cetz-edge-halves(
  /// Edge record returned by `graph.edges(layout(g))`. -> dictionary
  edge,
  /// Node records returned by `graph.nodes(layout(g))`. -> array
  nodes,
  /// Coordinate length for one graph-layout unit. Numbers are interpreted as em.
  /// -> int | float | length | ratio
  unit: 1,
  /// Hobby curl used for the source-to-edge and edge-to-sink curves. -> float
  omega: 1.0,
  /// Arc-length trim applied at the source node side. -> int | float
  source-outset: 0,
  /// Arc-length trim applied at the sink node side. -> int | float
  sink-outset: 0,
  /// Total arc-length gap centered on the edge layout point. -> int | float
  split-gap: 0,
  /// Arc-length accuracy used while trimming. -> float
  accuracy: 0.001,
  /// CeTZ style for the source half edge. -> dictionary
  source-style: (:),
  /// CeTZ style for the sink half edge. -> dictionary
  sink-style: (:),
) = {
  _impl-to-cetz-edge-halves(
    edge,
    nodes,
    (
      unit: unit,
      omega: omega,
      source-outset: source-outset,
      sink-outset: sink-outset,
      split-gap: split-gap,
      accuracy: accuracy,
      source-style: source-style,
      sink-style: sink-style,
    ),
  )
}

/// Draw a graph object with CeTZ.
///
/// The graph must already have positions, either from `layout` or from explicit
/// `pos` values passed to graph node or edge items. Paired
/// edges without an explicit edge position use the midpoint of their endpoint
/// nodes. Node and edge Typst style dictionaries or callbacks are evaluated and
/// forwarded to CeTZ.
///
/// ```example
/// #let positioned = graph.build({
///   graph.node(<left>, label: [left], pos: graph.pos(x: 0, y: 0))
///   graph.node(<right>, label: [right], pos: graph.pos(ref: <left>, dx: 2.5, dy: 0))
///   graph.edge(graph.source(<left>), graph.sink(<right>))
///   graph.edge(graph.source(<right>), <right-out>, pos: graph.pos(ref: <right>, dx: 0.9, dy: 0.7))
/// },
///   name: "positioned",
/// )
/// #draw(positioned, source-style: (stroke: black + 0.7pt), sink-style: (stroke: black + 0.7pt))
/// ```
///
/// ```example
/// #let parallel-base-edge = 0
/// #let source-patterns = (
///   "coil",
///   "zigzag",
///   "coil",
///   "wave",
///   "zigzag",
///   "coil",
///   "wave",
///   "zigzag",
/// )
/// #let sink-patterns = (
///   "coil",
///   "zigzag",
///   "coil",
///   "zigzag",
///   "coil",
///   "wave",
///   "coil",
///   "wave",
/// )
/// #let parallel-layer(edge, mark: none) = if edge.eid == parallel-base-edge {
///   (
///     offset: -0.5,
///     length: 1.5,
///     ratio: 0.5,
///     resolve-length: "min",
///     stroke: (paint: rgb("#2f6f4e"), thickness: 1.1pt, cap: "round"),
///     mark: mark,
///   )
/// } else { none }
/// #let stack(base, layer) = if layer == none { base } else { (base, layer) }
/// #let source-stroke(edge) = if edge.eid == parallel-base-edge {
///   (paint: gray, thickness: 0.75pt, cap: "round")
/// } else {
///   (paint: red, thickness: 1.2pt, cap: "round")
/// }
/// #let sink-stroke(edge) = if edge.eid == parallel-base-edge {
///   (paint: gray, thickness: 0.75pt, cap: "round")
/// } else {
///   (paint: blue, thickness: 1.2pt, cap: "round", dash: "dotted")
/// }
/// #let source-style(edge) = {
///   let base = (
///     stroke: source-stroke(edge),
///     pattern: source-patterns.at(edge.eid),
///     pattern-amplitude: 0.18,
///     pattern-wavelength: 0.55,
///     pattern-coil-longitudinal-scale: 1.6,
///   )
///   stack(base, parallel-layer(edge))
/// }
/// #let sink-style(edge) = {
///   let base = (
///     stroke: sink-stroke(edge),
///     pattern: sink-patterns.at(edge.eid),
///     pattern-amplitude: 0.18,
///     pattern-wavelength: 0.55,
///     pattern-coil-longitudinal-scale: 1.6,
///   )
///   stack(base, parallel-layer(edge, mark: (end: (symbol: "straight"), scale: 0.75)))
/// }
/// #let g = graph.build({
///   graph.node(<a>, label: [a hi])
///   graph.node(<c>)
///   graph.node(<d>)
///   graph.node(<e>)
///   graph.edge(graph.source(<a>), <ac>, graph.sink(<c>), pos: graph.pos(x: 0, y: 0.75, mode: "pin"))
///   graph.edge(graph.source(<c>), <ca>, graph.sink(<a>, compass: "e"))
///   graph.edge(graph.source(<c>), <cd>, graph.sink(<d>, compass: "e"))
///   graph.edge(graph.source(<e>), <ed>, graph.sink(<d>, compass: "e"))
///   graph.edge(graph.source(<e>), <ea>, graph.sink(<a>, compass: "e"))
///   graph.edge(graph.source(<d>), <d-out>)
///   graph.edge(graph.source(<e>, compass: "e"), <e-out>)
///   graph.edge(graph.source(<a>), <a-out>)
/// },
///   name: "demo",
/// )
/// #let layed-out = layout(g)
/// #let east = subgraph.compass(layed-out, "e")
/// #draw(layed-out, subgraph: east, source-style: source-style, sink-style: sink-style)
/// ```
///
/// ```example
/// #let p = graph.build({
///   graph.node(<pa>, label: [a], pos: graph.pos(y: 0, mode: "pin"))
///   graph.node(<pc>, label: [c], pos: graph.pos(y: 0, mode: "pin"))
///   graph.node(<pc1>, label: [c], pos: graph.pos(y: 0, mode: "pin"))
///   graph.node(<pc2>, label: [c], pos: graph.pos(y: 0, mode: "pin"))
///   graph.edge(graph.source(<pa>), <e0>, graph.sink(<pc>))
///   graph.edge(graph.source(<pc2>), <e1>, graph.sink(<pc1>))
/// },
///   name: "parallel demo",
/// )
/// #let parallel-edge-style(edge) = (
///     offset: -0.5,
///     length: 1.4,
///     ratio: 0.5,
///     resolve-length: "min",
///     stroke: (paint: rgb("#2f6f4e"), thickness: 1.1pt, cap: "round"),
///   )
///
/// #let focused-base-style(edge) = (
///   stroke: (paint: gray, thickness: 0.7pt, cap: "round"),
///   pattern: "coil",
///   pattern-amplitude: 0.14,
///   pattern-wavelength: 0.45,
///   pattern-coil-longitudinal-scale: 1.5,
/// )
/// #let focused-source-style(edge) = (focused-base-style(edge), parallel-edge-style(edge))
/// #let focused-sink-style(edge) = (focused-base-style(edge), parallel-edge-style(edge) + (
///   mark: (end: ">"),
/// ))
/// #draw(layout(p, g-center: 0.004, label-steps: 0,), unit: 1.25, source-style: focused-source-style, sink-style: focused-sink-style)
/// ```
///
/// ```example
/// #let g = graph.build({
///   graph.node(<a>, pos: graph.pos(x: 0, y: 0, mode: "pin"))
///   graph.node(<c>, pos: graph.pos(x: 3, y: 0, mode: "pin"))
///   graph.node(<d>, pos: graph.pos(x: 3, y: -1, mode: "pin"))
///   graph.edge(graph.source(<a>), <ac>, graph.sink(<c>), orientation: "default")
///   graph.edge(graph.source(<a>), <ad>, graph.sink(<d>), orientation: "reversed")
/// },
///   name: "oriented marks",
/// )
/// #let arrow = (
///   end: (symbol: ">", fill: black, anchor: "center", shorten-to: auto),
///   scale: 0.75,
/// )
/// #let oriented-arrow = (
///   stroke: black + 0.7pt,
///   mark: arrow,
///   mark-position: "center-if-dangling",
///   mark-orientation: "edge",
/// )
/// #draw(layout(g), unit: 1.4, source-style: oriented-arrow, sink-style: oriented-arrow)
/// ```
///
/// A style layer may set `crossing-under` to a visible edge's integer id or
/// Typst label name and `crossing-gap` (default `0.55`) to the total arc length
/// hidden around each proper centerline intersection. References are resolved
/// independently of edge order. The current layer is split with Kurvst, so
/// patterned phases continue across the hidden spans. A mark on the same layer
/// is emitted once on its uncut carrier, so splitting the painted path neither
/// removes nor duplicates it. Dangling layers and paired layers with one
/// continuous source/sink paint style are supported. On a
/// paired layer both half styles must specify the same target and gap. The cut
/// layer cannot participate in a subgraph underlay. References to self,
/// unknown, or invisible edges are errors.
/// A valid pair with no proper interior intersection is left unchanged.
///
/// SVG inspection normally uses the drawn graph's IDs. Display transformations
/// may also supply `title`, `summary`, and `properties` in `inspection` data.
/// `summary` supplies the hover text; `title` names the click inspector and
/// `properties` is an array of `(label, value)` string pairs shown as detail rows.
/// A hovered or pinned card shows `chip`, such as an index or a name, and `badge`,
/// such as its representation, beside the ID, and `"context"`, which Typst reserves
/// and which therefore needs its quotes as a key, on the line below.
/// `expanded-properties` are further rows like `properties`, for exact or long
/// values, which only the pinned card shows.
/// These fields augment the standard topology and selection information.
/// Display transformations can retain a source graph's identities with native `inspection` data:
/// nodes accept `(node, edges)` and edges accept `(edge, source, sink,
/// source-hedge, sink-hedge)`. These override inspection and selection only;
/// layout, drawing callbacks, and subgraphs still use the drawn graph's IDs.
/// Edges also accept `source-details` and `sink-details`, dictionaries that
/// extend the inspection data of that half-edge alone, for example with its own
/// `summary` and `properties`. The latter follow the `properties` of the edge
/// and replace those with the same label, while every other field replaces that
/// of the edge. They describe the half-edge but never
/// rename it: the topology fields `edge`, `source`, `sink`, `orientation`,
/// `source-hedge`, `sink-hedge`, `half-edge`, `node`, `flow` and `pair` are ignored.
/// -> content
#let draw(
  /// Graph object with positions from `layout` or explicit graph API `pos` fields. -> dictionary
  graph,
  /// Additional values merged into node and edge callback dictionaries.
  /// -> dictionary
  scope: (:),
  /// Coordinate length for one graph-layout unit. `auto` uses any unit stored
  /// by `graph.style`, falling back to `1em`. Numbers are interpreted as em.
  /// -> auto | int | float | length | ratio
  unit: auto,
  /// Optional title displayed above the diagram. Use `auto` for the graph name.
  /// -> none | auto | content | string
  title: none,
  /// Optional subgraph or array of subgraphs whose half-edges are shaded.
  /// Array entries may be subgraph objects or records like
  /// `(subgraph: sg, edge-style: (stroke: red + 2pt))`.
  /// Each selection must have topology compatible with the graph.
  /// -> none | dictionary | array
  subgraph: none,
  /// Emit inspection links for graph nodes, edges and half-edges. With `auto`,
  /// HTML and SVG bundle documents with an explicit format enable links.
  /// Standalone SVG shares Typst's paged target with PDF and PNG. Pass
  /// `--input linnest-identity-targets=true` for interactive standalone SVG.
  /// -> auto | bool
  identity-targets: auto,
  /// Debug level. `1` enables CeTZ canvas debug; `2` also marks edge positions.
  /// -> bool | int
  debug: false,
  /// Show the padded boxes used by label placement: dashed purple for
  /// label–label clearance, cyan for label–obstacle clearance, and orange for
  /// node/edge obstacles. Base pair padding is shared equally; label boxes also
  /// include `label-collision-padding`. Ordinary painted edges penalize only
  /// intersections with the unpadded text box; self-loop bends retain clearance
  /// boxes. Green boxes show momentum shafts and arrowheads. Floating
  /// overlays do not affect placement, canvas bounds, or interaction targets.
  /// -> bool
  debug-label-collisions: false,
  /// Extra padding on every side of label collision boxes, in canvas units.
  /// Adds to the base label–label and label–obstacle clearances; zero restores
  /// those base boxes. Affects sliding/side choices, not the normal label gap
  /// or the text–edge intersection test. Arrow and text slide together; coupled
  /// moves help crowded annotations pass one another. `auto` is `0.6`, or the
  /// compact `0.15` when the drawing shows half-edge labels, so that particle
  /// labels stay by their curves beside them; half-edge labels themselves pad
  /// by `0.08`. Native SVG applies the same defaults.
  /// -> auto | int | float
  label-collision-padding: auto,
  /// Clearance from a dangling endpoint to the nearest side of its automatic
  /// label's text box, in canvas units, measured along the outward tangent.
  /// Explicit label positions and path-attached labels keep their placement.
  /// -> int | float
  external-label-gap: 0.25,
  /// Show `h_i` beside every half-edge without an explicit endpoint label or
  /// a `half-edge-label` result. `i` is the half-edge's displayed ID, which its
  /// identity link also names: endpoint `data.diagram-hedge`, then the edge's
  /// `inspection.source-hedge` / `sink-hedge`, then the `origin` of an opened
  /// cut, then the drawn `hedge`.
  /// -> bool
  show-half-edge-ids: false,
  /// Half-edge label content or callback. `none` uses any `graph.style`
  /// default. A callback receives the half-edge record extended with
  /// `side: "source" | "sink"` and `edge`, the edge callback data, and may
  /// return `none`. Explicit endpoint `data.label` values take precedence; with
  /// `show-half-edge-ids`, unlabeled half-edges fall back to `h_i`.
  /// -> none | content | string | function
  half-edge-label: none,
  /// Half-edge label style or callback receiving the same dictionary as
  /// `half-edge-label`; it patches any `graph.style` default. Placement keys are
  /// removed before the rest is forwarded to `cetz.draw.content`: `position`
  /// (arc fraction along the half in its own direction: `auto` is `0.25` from
  /// the vertex, so `0.25` along source halves and `0.75` along sink halves,
  /// including a self-loop's, or a number in `[0, 1]`), `side` (`auto`, or a
  /// fixed `"left"`, `"right"`, or signed number relative to source-to-sink
  /// travel), `preferred-side` (where `side: auto` starts; `auto` prefers the
  /// left of source halves and the right of sink halves), `offset` (graph units,
  /// default `0.26`), `gap-tiers` (`auto`, `none`, or an array of
  /// `(extra:, bias:)` steps beyond `offset`), `leader` (`auto` or `true` ties
  /// the label to its half; `false` leaves it floating), and `leader-color`
  /// (`auto` is the half-edge ink `rgb("#6d597a")`). Label text defaults to
  /// `0.60em` (5.4pt at 9pt, as native SVG's `mathsize="60%"`); content with
  /// its own absolute size keeps it, while an `em` size scales this `0.60em`.
  /// Without an explicit `anchor`, the label's measured box keeps `offset` from
  /// its half and joins the label collision search with a small collision
  /// padding: it may slide along most of its half from near its vertex
  /// (`[0.14, 0.85]` of a source half, `[0.15, 0.86]` of a sink half, widened to
  /// include an explicit `position`), with `side: auto` cross to the other side,
  /// and step out by its gap tiers (`auto` steps `0.22`, `0.45`, `0.70`,
  /// `1.15`, `1.60` and `2.10` further, at biases `0.10`, `0.25`, `0.50`,
  /// `0.80`, `1.00` and `1.30`) to avoid vertices, painted edges and other
  /// labels. With gap tiers it may also trail away from its vertex, its box
  /// beginning at its point on the half rather than straddling it, beside the
  /// half or `0.45` or `1.15` further at biases `0.20`, `0.35` and `0.90`; a
  /// label without gap tiers keeps its box centred. An explicit `anchor` places that anchor `offset` along the normal
  /// at `position`. The leader is a dot on the half where the label is placed
  /// and a `0.55pt` hairline, 65% opaque (a gradient or tiling `leader-color`
  /// paints it as is), from the dot toward the label that stops `0.08` short
  /// of its box; the dot has a white halo and the hairline is omitted when the
  /// box nearly touches the dot. Leaders paint over edges and under momentum
  /// arrows, labels and vertices. They are no collision strokes, but the
  /// collision search scores them: a leader entering another label's box or
  /// crossing another leader costs, so labels rather move, as they do from
  /// behind a vertex that would cover their text. With
  /// `identity-targets`, the label text links to its half-edge's identity.
  /// -> dictionary | function | none
  half-edge-label-style: (:),
  /// Default CeTZ node radius. Use `auto` to fit the node label. -> auto | int | float | array
  node-radius: auto,
  /// Minimum radius used when `node-radius` is `auto`. -> int | float
  node-min-radius: 0.16,
  /// Extra canvas-unit padding around labels when `node-radius` is `auto`.
  /// -> int | float
  node-label-padding: 0.08,
  /// Default CeTZ node fill. -> any
  node-fill: white,
  /// Default CeTZ node stroke. -> any
  node-stroke: black,
  /// Edge clearance from node centers. `auto` uses each node circle radius.
  /// Increase this when labels extend beyond the circle. -> auto | int | float
  node-outset: auto,
  /// Default node-label style forwarded to `cetz.draw.content`. -> dictionary
  node-label-style: (:),
  /// Node style dictionary or callback. A callback receives node data. -> dictionary | function | none
  node-style: (:),
  /// Node label content or callback. `auto` uses the node name. -> auto | content | string | function | none
  node-label: auto,
  /// CeTZ-compatible node drawing callback. `auto` draws the default circular
  /// node and label. A callback receives `(node, box)` and should return CeTZ
  /// draw elements; `box` contains `name`, `center`, `width`, `height`, `unit`,
  /// `label`, `label-style`, `style`, `radius`, and `node`.
  /// Generated cut boundary nodes skip this callback and all node painting;
  /// they retain a named position and zero-size anchor box for incident edges.
  /// -> auto | function
  draw-node: auto,
  /// Additional CeTZ elements drawn after the edges, labels, and nodes in the
  /// same canvas. A callback receives `(graph, bounds)` and returns CeTZ
  /// elements. `bounds` contains numeric `left`, `right`, `top`, `bottom`,
  /// `width`, and `height` in graph units, enclosing the rendered graph before
  /// overlays and canvas padding. It includes shapes, curves, and label boxes;
  /// CeTZ does not add stroke thickness to path bounds. `top` is the greatest
  /// y coordinate, and all fields are zero for an empty drawing.
  /// Use `graph.nodes` / `graph.edges` to inspect the positioned graph.
  /// These elements share `unit` and contribute to canvas bounds, but do not
  /// participate in graph layout.
  /// -> none | array | function
  draw-after: none,
  /// Optional overlay geometry avoided during automatic label placement.
  /// Accepts an array of CeTZ drawing elements (such as `overlays.cut-through`
  /// or `overlays.seam-cuts`), a dictionary `(boxes: ((left:, right:, bottom:, top:), ...), elements: (...))`
  /// in graph coordinates, or a callback `(graph, bounds) => ...` returning
  /// either form. Evaluated before label relaxation so labels steer clear of
  /// cut rays, punctures, flags, and reserved disks without affecting graph layout.
  /// -> none | array | dictionary | function
  label-avoid: none,
  /// Default CeTZ edge stroke. -> any
  edge-stroke: 0.1em,
  /// Default logical-edge style dictionary, layers, or callback. An edge's
  /// `style:` value patches this default; `auto` delegates and `none` hides the
  /// edge without changing its topology. Stored `graph.style` edge and endpoint
  /// defaults are composed first, followed by this style, record edge style,
  /// draw endpoint style, and endpoint-local style. Shared logical-edge callbacks
  /// run once before the two halves are composed.
  /// -> dictionary | array | function | none
  edge-style: (:),
  /// Default normal offset for edge paths. Applied to the base edge geometry
  /// before patterns; node outsets then trim the shifted path. -> int | float
  edge-offset: 0,
  /// Maximum visible arc length for centered parallel edge paths. `none` keeps
  /// the full shifted path. -> none | int | float
  edge-length: none,
  /// Maximum visible fraction of the full offset path length for centered edge
  /// paths. Combined with `edge-length` according to `edge-resolve-length`.
  /// -> none | int | float
  edge-ratio: none,
  /// Resolve `edge-length` and `edge-ratio`. Accepted string
  /// values are `"min"`/`"shorter"`, `"max"`/`"longer"`, `"length"`/`"fixed"`,
  /// `"ratio"`/`"relative"`, or `"none"`/`"full"`. A function receives
  /// `(offset-path-length, length, ratio)`. -> string | function
  edge-resolve-length: "min",
  /// Arc-length accuracy for fitted parallel edge paths. -> float
  edge-accuracy: 0.001,
  /// Let Kurbo optimize the fitted parallel path. -> bool
  edge-optimize: true,
  /// Total arc-length gap centered on the source/sink split at the edge layout
  /// point. A per-layer `split-gap` overrides this value. -> int | float
  edge-split-gap: 0,
  /// Tangent constraint at dangling edge positions. `"horizontal"` and
  /// `"vertical"` preserve `bend` while making the corresponding endpoint
  /// tangent exact. A per-layer `dangling-tangent` overrides this value.
  /// -> auto | string
  edge-dangling-tangent: auto,
  /// Source half-edge style dictionary, array of layer dictionaries, or
  /// callback. A `"center"` or numeric mark on a common source/sink paint layer
  /// is placed once on the complete derived layer, so it follows `shift`.
  /// `mark-position` also accepts a numeric path-length ratio from `0` to `1`;
  /// `mark-shift` moves a centered or numeric mark by signed arc length, with
  /// positive values moving toward the derived path's end. This also works on
  /// patterned dangling and asymmetric paired layers without resetting pattern
  /// phase. `mark-position: "center-if-dangling"` centers dangling marks while
  /// retaining the paired-edge split point selected by `mark-orientation`.
  /// `mark-orientation: "edge"` makes a mark follow `edge.orientation` instead
  /// of raw path direction; reversed edges move the mark to the sink half and
  /// flip it, while undirected edges suppress it. Heads span a chord between
  /// two points on the full carrier: triangle and straight heads use their
  /// geometric tip and back; other marks use their declared tip/base anchors.
  /// Centered heads straddle the requested arc position, so their chord center
  /// can lie off the curve. Near endpoints the interval moves inward; the head
  /// fits the chord longitudinally while keeping its width. Interior marks
  /// overlay the unshortened curve; end shafts meet the appropriate head contact.
  /// `source-anchor` may be a CeTZ anchor name such as `"north"` or `"south"`
  /// to route this endpoint from a measured node-box anchor. By default,
  /// anchored paired edges use two smooth cubic halves through the edge layout
  /// point while preserving the endpoint anchor tangents. Set
  /// `route: "hobby-through"` to instead build a single Hobby spline through
  /// the source anchor, source guide, edge point, sink guide, and sink anchor,
  /// then split source/sink styling at the edge point. `route: "direct"` keeps
  /// the same anchored cubic routing but suppresses the default edge-position
  /// Hobby route.
  /// Half-edge `route-points` are followed by default on ordinary, anchored,
  /// and dangling edges using a Hobby spline. They are ordered from each node
  /// toward the edge layout point. Set `route-points: "ignore"` on both halves
  /// to suppress them. The source/sink style split remains at the edge point.
  /// `route: "straight-through"` draws the two straight force springs from
  /// source to edge position and from edge position to sink.
  /// `pattern-natural-endpoints` defaults to `false`. For built-in coil strings
  /// (`"coil"`, `"helix"`, `"spring"`) on complete continuous paths with both
  /// endpoints anchored, `true` constructs a fitted `kurvst.coil` dictionary in
  /// Typst and applies it once via ordinary `kurvst.pattern`: full-amplitude
  /// inward endpoint phases and half-integer coil periods, with exact endpoints
  /// and no taper, straight stubs, or connectors. This overrides `pattern-phase`,
  /// bypasses `pattern-fit` integer fitting, and ignores `pattern-endpoint-slope`
  /// (`endpoint-ramp: false`). Fitted dictionaries also work directly as
  /// `pattern` without this flag; see the Kurvst manual's Path Patterns section
  /// for the fitting formula and one-pass application settings. Other patterns
  /// ignore this flag. Without it, anchored coils use the 75%-wavelength
  /// endpoint taper (capped at half the path length), with a squared
  /// longitudinal envelope.
  /// Without automatic fitting, `pattern-fit: true` adjusts the wavelength to the
  /// nearest whole number of periods on a complete, unbroken edge.
  /// `pattern-phase` is in radians; `calc.pi / 2` gives coils matching,
  /// gently tapered endpoint phases without straight end sections.
  /// `pattern-endpoint-slope` sets the taper's initial slope, from 0 to 3.
  /// Zero (default) keeps tangential ends; positive values allow angled ends
  /// without detaching them. The angle also depends on phase, amplitude, and
  /// wavelength.
  /// When `source-style` and `sink-style` share a pattern and differ only in
  /// stroke (for example colour), the whole edge is patterned once, fitted like
  /// a single edge, and cut at the edge layout point, so each half keeps its own
  /// stroke while the coil runs continuously through the split.
  /// Other split-style halves and partially anchored paths, such as crossing-gap
  /// fragments, keep the requested wavelength, taper only anchored endpoints,
  /// and preserve phase continuity across hidden spans. Neither automatic coil
  /// construction nor integer fitting applies. A path with gaps is patterned
  /// per continuous run, carrying the phase across each gap.
  /// A finite layer can set `shift` to move along the logical edge, with
  /// positive values moving toward its end. `label` attaches content near the
  /// layer midpoint; `label-shift` (default `0`) moves its reference point by
  /// signed arc length on that derived path, clamped to the path's endpoints.
  /// Positive values move toward its end without moving or trimming the layer.
  /// Automatic labels slide along the path and may switch sides to reduce
  /// overlaps while preserving `label-gap`; `label-shift` sets their preferred
  /// position. Set `label-slide: false` to keep that exact position and side.
  /// Explicit anchors also stay fixed. `label-path` can attach a short path
  /// (for example a momentum arrow) to a full-length invisible label carrier.
  /// Its dictionary uses ordinary path style options: offset, length, ratio,
  /// shift, stroke and mark. Arrow and label share the chosen arc displacement
  /// and side; their configured relative shift is preserved. Automatic choices
  /// keep the complete arrow inside the carrier. Disabling label sliding pins
  /// both; hiding the label leaves the arrow at its configured position.
  /// `label-side` is `auto`, `"left"`, `"right"`, or a signed number; `auto`
  /// prefers the layout's original side but can flip to avoid overlaps. Explicit
  /// side choices stay fixed while the label slides. If a label-side
  /// offset has no layout direction yet, both offset and label follow the sign
  /// of `offset` (positive means left).
  /// With `label-style.anchor` omitted or set to `auto` (also `"auto"`), the
  /// centered label's actual CeTZ box clears the local tangent line by
  /// `label-gap`, accounting for text bounds, wrapping, padding and rotation.
  /// This is not minimum distance to the finite curved shaft. An explicit
  /// anchor, including `"center"`, instead sits at the shifted reference point
  /// plus `label-gap` along the chosen normal, without box correction.
  /// Negative gaps are clamped to zero. Other `label-style` fields are forwarded
  /// to `cetz.draw.content`. An attached
  /// label replaces the ordinary painted edge label, which may still provide
  /// its pre-layout measurement and side. Attached labels do not add separate
  /// pre-layout collision constraints. `label: auto` reuses the ordinary edge
  /// label and its content style. `label-only: true` makes the layer an invisible
  /// label carrier: strokes, fills, patterns, marks, crossings and subgraph edge
  /// styling cannot paint it. Its geometry still controls label placement. If no
  /// visible endpoint layer carries a label, the ordinary edge label is drawn.
  /// -> dictionary | array | function | none
  source-style: (:),
  /// Sink half-edge style dictionary, array of layer dictionaries, or callback.
  /// A callback receives edge data. `mark-position: "center-if-dangling"` has
  /// the same dangling-edge behavior as for `source-style`, and
  /// `mark-orientation: "edge"` participates in the same orientation-aware mark
  /// placement.
  /// `sink-anchor` may be a CeTZ anchor name such as `"north"` or `"south"`
  /// to route this endpoint into a measured node-box anchor.
  /// `route: "direct"` has the same meaning as in `source-style`.
  /// -> dictionary | array | function | none
  sink-style: (:),
  /// Edge label content or callback. A callback receives edge data.
  /// -> content | string | function | none
  edge-label: none,
  /// Edge-label style forwarded to `cetz.draw.content`; use `anchor` to choose
  /// which point of the label is placed at the layout label position. A
  /// callback receives edge data.
  /// -> dictionary | function | none
  edge-label-style: (:),
  /// Hobby curl used at the endpoints of paired edge curves. -> float
  edge-omega: 1.0,
  /// Optional style key for anchored source/sink routes. Set
  /// `anchor-control-distance` in `source-style` or `sink-style` to override
  /// that endpoint's automatic guide distance in graph units. Per-edge endpoint
  /// styles control each end independently; `auto` is resolved independently.
  /// Set it in `edge-style` to supply a shared distance for both ends.
  /// -> auto | int | float
  /// Arc-length accuracy for trimming edge curves at node outsets. -> float
  edge-trim-accuracy: 0.001,
  /// CeTZ canvas padding. -> none | int | float | array | dictionary
  padding: 0.4,
  /// Radius for edge-position markers shown at `debug >= 2`. -> int | float
  debug-edge-radius: 0.08,
  /// Fill for edge-position markers shown at `debug >= 2`. -> any
  debug-edge-fill: rgb("#ff9f1c"),
  /// Stroke for edge-position markers shown at `debug >= 2`. -> any
  debug-edge-stroke: rgb("#d72638") + 0.35pt,
  /// Label fill for edge-position markers shown at `debug >= 2`. -> any
  debug-edge-label-fill: rgb("#7a1020"),
  /// Default CeTZ style used to shade half-edges included in `subgraph`.
  /// Individual subgraph records may override this with `edge-style`.
  /// -> dictionary
  subgraph-edge-style: (stroke: rgb("#ffd166") + 4.5pt),
  /// Draw subgraph shading below the normal half-edge style. -> bool
  subgraph-edge-underlay: true,
) = {
  _impl-draw(
    graph,
    (
      scope: scope,
      unit: unit,
      title: title,
      subgraph: subgraph,
      identity-targets: identity-targets,
      debug: debug,
      debug-label-collisions: debug-label-collisions,
      label-collision-padding: label-collision-padding,
      external-label-gap: external-label-gap,
      show-half-edge-ids: show-half-edge-ids,
      half-edge-label: half-edge-label,
      half-edge-label-style: half-edge-label-style,
      node-radius: node-radius,
      node-min-radius: node-min-radius,
      node-label-padding: node-label-padding,
      node-fill: node-fill,
      node-stroke: node-stroke,
      node-outset: node-outset,
      node-label-style: node-label-style,
      node-style: node-style,
      node-label: node-label,
      draw-node: draw-node,
      draw-after: draw-after,
      label-avoid: label-avoid,
      edge-stroke: edge-stroke,
      edge-style: edge-style,
      edge-offset: edge-offset,
      edge-length: edge-length,
      edge-ratio: edge-ratio,
      edge-resolve-length: edge-resolve-length,
      edge-accuracy: edge-accuracy,
      edge-optimize: edge-optimize,
      edge-split-gap: edge-split-gap,
      edge-dangling-tangent: edge-dangling-tangent,
      source-style: source-style,
      sink-style: sink-style,
      edge-label: edge-label,
      edge-label-style: edge-label-style,
      edge-omega: edge-omega,
      edge-trim-accuracy: edge-trim-accuracy,
      padding: padding,
      debug-edge-radius: debug-edge-radius,
      debug-edge-fill: debug-edge-fill,
      debug-edge-stroke: debug-edge-stroke,
      debug-edge-label-fill: debug-edge-label-fill,
      subgraph-edge-style: subgraph-edge-style,
      subgraph-edge-underlay: subgraph-edge-underlay,
    ),
  )
}
