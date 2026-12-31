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
/// The graph needs positions, either from `layout` or from explicit `pos` values on
/// its nodes and edges. A paired edge without a position uses the midpoint of its
/// endpoint nodes. Style nodes and edges with dictionaries, or with callbacks that
/// receive each record.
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
/// *Crossings.* Set these on the style layer that should be interrupted:
///
/// - `crossing-under` names the visible edge that passes over it, by integer id or
///   Typst label. References are resolved independently of edge order; self,
///   unknown, and invisible edges are errors.
/// - `crossing-gap` (default `0.55`) is the total arc length hidden around each
///   proper centerline intersection. A pair without one is left unchanged.
///
/// Patterns keep their phase across the hidden spans, and a mark on the layer is
/// drawn once, on its uncut carrier. Dangling layers work, as do paired layers with
/// one continuous source/sink paint style whose halves name the same target and
/// gap. A cut layer cannot take part in a subgraph underlay.
///
/// *Inspection.* Links in SVG output use the drawn graph's IDs. Nodes and edges may
/// carry an `inspection` dictionary that changes what a reader sees:
///
/// - `summary` is the hover text, `title` names the click inspector, and
///   `properties` is an array of `(label, value)` string pairs shown as detail rows.
/// - `(node, edges)` on nodes and `(edge, source, sink, source-hedge, sink-hedge)`
///   on edges keep the identities of a source graph after a display transformation.
/// - `chip`, such as an index or a name, and `badge`, such as its representation,
///   appear beside the ID on a hovered or pinned card. `"context"` appears on the
///   line below. Typst reserves this word, so the key needs its quotes.
/// - `expanded-properties` lists further rows like `properties`, for exact or
///   long values. Only the pinned card shows them.
/// - `source-details` and `sink-details` on an edge are dictionaries that extend
///   the inspection data of that half-edge alone. Their `properties` follow those
///   of the edge and replace rows with the same label. Every other field
///   replaces that of the edge. Details never rename a half-edge, so the
///   topology fields `edge`, `source`, `sink`, `orientation`, `source-hedge`,
///   `sink-hedge`, `half-edge`, `node`, `flow`, and `pair` are ignored.
///
/// These fields affect inspection and selection only. Layout, drawing callbacks, and
/// subgraphs still use the drawn graph's IDs.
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
  /// Show the padded boxes used by label placement:
  ///
  /// - dashed purple for label–label clearance,
  /// - cyan for label–obstacle clearance,
  /// - orange for node and edge obstacles,
  /// - green for momentum shafts and arrowheads.
  ///
  /// Base pair padding is shared equally; label boxes also include
  /// `label-collision-padding`. Ordinary painted edges penalize only intersections
  /// with the unpadded text box; self-loop bends retain clearance boxes. The boxes
  /// do not affect placement, canvas bounds, or interaction targets.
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
  /// Additional CeTZ elements drawn after the edges, labels, and nodes in the same
  /// canvas, or a callback `(graph, bounds) => ...` returning them. They share `unit`
  /// and contribute to canvas bounds, but do not take part in graph layout.
  ///
  /// Inspect the positioned graph with `graph.nodes` and `graph.edges`. `bounds` holds
  /// numeric `left`, `right`, `top`, `bottom`, `width`, and `height` in graph units. It
  /// encloses shapes, curves, and label boxes before overlays and canvas padding,
  /// without stroke thickness. `top` is the greatest y coordinate, and all fields are
  /// zero for an empty drawing.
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
  /// Default style of the whole edge: a dictionary, an array of layers, or a callback
  /// receiving edge data. It accepts the options of `source-style`. An edge's own
  /// `style:` value patches this default; `auto` delegates to it, and `none` hides the
  /// edge without changing its topology.
  ///
  /// Styles compose in this order, later ones winning: stored `graph.style` edge and
  /// endpoint defaults, this style, the edge's own style, `source-style` or
  /// `sink-style`, and the endpoint's own style. A callback shared by both halves runs
  /// once.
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
  /// Source half-edge style: a dictionary, an array of layer dictionaries drawn in
  /// order, or a callback receiving edge data. Every layer accepts CeTZ's `stroke`,
  /// `fill`, and `mark`, and the options below.
  ///
  /// *Marks and orientation*
  ///
  /// - `mark-position` is `"center"`, a ratio of the path length from `0` to `1`, or
  ///   `"center-if-dangling"`, which centers the marks of dangling edges and keeps
  ///   those of paired edges at the source/sink split point.
  /// - `mark-shift` moves a centered or numeric mark by signed arc length, positive
  ///   toward the end of the derived path, without resetting the pattern phase.
  /// - `mark-orientation: "edge"` follows `edge.orientation` instead of the raw path
  ///   direction: reversed edges carry the flipped mark on the sink half, and
  ///   undirected edges carry none.
  /// - A `"center"` or numeric mark shared by the source and sink layers is drawn
  ///   once on the complete derived layer, so it follows `shift`.
  /// - Heads span a chord between two points of the full carrier. Triangle and
  ///   straight heads use their geometric tip and back; other marks use their
  ///   declared tip and base anchors. A centered head straddles its arc position, so
  ///   its chord center can lie off the curve.
  /// - Near endpoints the chord moves inward, and the head fits it lengthwise while
  ///   keeping its width. Interior marks overlay the unshortened curve; end shafts
  ///   meet the head at its contact point.
  ///
  /// *Anchors and routing*
  ///
  /// - `source-anchor` routes this endpoint from a CeTZ anchor of the measured node
  ///   box, such as `"north"` or `"south"`.
  /// - By default, anchored paired edges use two smooth cubic halves through the edge
  ///   layout point that keep the tangents at the anchors.
  /// - `route: "hobby-through"` builds one Hobby spline through the source anchor,
  ///   source guide, edge point, sink guide, and sink anchor instead.
  /// - `route: "direct"` keeps the anchored cubics but suppresses the default Hobby
  ///   route through the edge position.
  /// - `route: "straight-through"` draws the two straight force springs from the
  ///   source to the edge position and on to the sink.
  /// - Half-edge `route-points`, ordered from each node toward the edge layout point,
  ///   are followed with a Hobby spline on ordinary, anchored, and dangling edges.
  ///   Set `route-points: "ignore"` on both halves to suppress them.
  /// - `anchor-control-distance` overrides this endpoint's automatic guide distance,
  ///   in graph units. Set it in `edge-style` to supply both ends; `auto` is resolved
  ///   for each end independently.
  ///
  /// Every route splits its source and sink styles at the edge point.
  ///
  /// *Patterns and fitted coils*
  ///
  /// - `pattern` is a Kurvst pattern name or dictionary, sized by `pattern-amplitude`
  ///   and `pattern-wavelength`.
  /// - `pattern-phase` is in radians; `calc.pi / 2` gives coils matching, gently
  ///   tapered endpoint phases without straight end sections.
  /// - `pattern-fit: true` adjusts the wavelength to the nearest whole number of
  ///   periods on a complete, unbroken edge.
  /// - `pattern-endpoint-slope` sets the initial slope of the endpoint taper, from `0`
  ///   (default, tangential ends) to `3`. Positive values allow angled ends that stay
  ///   attached; the angle also depends on phase, amplitude, and wavelength.
  /// - `pattern-natural-endpoints: true` fits a built-in coil (`"coil"`, `"helix"`, or
  ///   `"spring"`) to a complete continuous path anchored at both ends. It keeps full
  ///   amplitude, half-integer periods, and exact endpoints, without a taper, stubs, or
  ///   connectors. It overrides `pattern-phase`, `pattern-fit`, and
  ///   `pattern-endpoint-slope`; other patterns ignore it. The default is `false`.
  /// - A fitted `kurvst.coil` dictionary also works directly as `pattern`, without that
  ///   flag. The Path Patterns section of the Kurvst manual gives its settings.
  ///
  /// Without a fit, anchored coils taper over 75% of a wavelength, capped at half the
  /// path length, with a squared longitudinal envelope.
  ///
  /// Source and sink styles that share a pattern and differ only in stroke are
  /// patterned once, fitted like a single edge, and cut at the edge layout point, so
  /// the coil runs continuously through the split. Other split-style halves and
  /// partially anchored paths, such as crossing-gap fragments, keep the requested
  /// wavelength and taper only anchored endpoints; neither kind of fit applies. A path
  /// with gaps is patterned per continuous run, carrying the phase across each gap.
  ///
  /// *Offsets and shifts*
  ///
  /// - `offset` draws the layer on a fitted parallel path, positive to the left.
  ///   `offset-side: "label"` chooses the side of the edge label instead. If the layout
  ///   gives no label direction yet, offset and label both follow the sign of `offset`.
  /// - `length`, `ratio`, and `resolve-length` shorten the layer around its midpoint, as
  ///   `edge-length`, `edge-ratio`, and `edge-resolve-length` do for every edge.
  /// - `shift` moves a shortened layer along the logical edge, positive toward its end.
  /// - `split-gap` and `dangling-tangent` override `edge-split-gap` and
  ///   `edge-dangling-tangent` for this layer.
  ///
  /// *Path-attached labels and `label-path`*
  ///
  /// - `label` attaches content near the layer's midpoint and replaces the ordinary
  ///   painted edge label, which may still provide the size and side used by layout.
  ///   `label: auto` reuses the ordinary label and its style. Attached labels add no
  ///   collision constraints before layout.
  /// - `label-shift` (default `0`) moves the label's reference point by signed arc
  ///   length on the derived path, clamped to its endpoints. The layer itself stays put.
  /// - `label-side` is `auto`, `"left"`, `"right"`, or a signed number. `auto` prefers
  ///   the layout's side but can flip to avoid overlaps; an explicit side stays fixed
  ///   while the label slides.
  /// - `label-gap` is the clearance between the path and the label's measured box,
  ///   including wrapping, padding, and rotation. Negative gaps count as zero.
  /// - `label-style` is forwarded to `cetz.draw.content`. With an explicit `anchor`, even
  ///   `"center"`, the label sits at its reference point plus `label-gap` along the
  ///   chosen normal, without box correction.
  /// - `label-slide: false` pins the label. Otherwise automatic labels slide along the
  ///   path, and may switch sides, to reduce overlaps; `label-shift` sets their
  ///   preferred position. Explicit anchors also stay fixed.
  /// - `label-only: true` makes the layer an invisible label carrier. Strokes, fills,
  ///   patterns, marks, crossings, and subgraph styling cannot paint it.
  /// - `label-path` attaches a short path, for example a momentum arrow, to such a
  ///   carrier. Its dictionary takes the ordinary `offset`, `length`, `ratio`, `shift`,
  ///   `stroke`, and `mark`. Arrow and label move together, keep their relative shift,
  ///   and share a side; the complete arrow stays inside the carrier. Pinning the
  ///   label pins both, and hiding it leaves the arrow at its configured position.
  ///
  /// The ordinary edge label is drawn when no visible endpoint layer carries a label.
  /// -> dictionary | array | function | none
  source-style: (:),
  /// Sink half-edge style: a dictionary, an array of layer dictionaries, or a callback
  /// receiving edge data. It accepts the options of `source-style`, with
  /// `sink-anchor` routing this endpoint into a measured node-box anchor.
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
