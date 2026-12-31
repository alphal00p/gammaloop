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

/// Splits a laid-out edge into source and sink paths at its layout point.
///
/// The curve follows the source route points, the edge point, then the sink
/// route points in reverse. Consecutive repeated points collapse for drawing.
/// With no gap, the halves join smoothly at the edge point.
///
/// The result has four fields.
///
/// - `source` and `sink` give the two half-edge paths.
/// - `curve` gives the full carrier.
/// - `split-gap` gives the effective gap. Check it if the requested half-gap
///   might be longer than either half-edge.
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

/// Draws the two halves of a laid-out edge with CeTZ.
///
/// Give the halves different colors with `source-style` and `sink-style`.
/// The first runs from the source node to the edge layout point. The
/// second continues from there to the sink.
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

/// Draws a graph with CeTZ.
///
/// Use the positions from `layout` or supply `pos` on nodes and edges
/// yourself. Here we can draw the graph as soon as we've built it.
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
/// Notice that the paired edge needs no position of its own. It uses the
/// midpoint of its two nodes. The dangling edge gets an explicit free end.
///
/// You can style nodes and edges with dictionaries or pass callbacks that
/// receive each record. Let's give the two halves different strokes and
/// highlight the half-edges that point east.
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
/// The source and sink callbacks use `eid` to pick patterns. Only the
/// edge with index `0` gets an extra parallel layer. Let's take a closer
/// look at how to draw a short arrow next to a coil.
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
/// Both halves share the gray coil and the green offset layer. Only the
/// sink adds an end mark. To let the graph choose which half carries a
/// mark, give both halves the same style and use `mark-orientation: "edge"`.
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
/// Here `<ac>` gets its mark on the source half. The reversed edge `<ad>`
/// gets a flipped mark on the sink half.
///
/// *Crossings*
///
/// To draw one edge under another, set these fields on the interrupted layer.
///
/// - `crossing-under` identifies the visible upper edge by integer ID or Typst
///   label, independently of edge order. Self-references, unknown edges, and
///   invisible targets raise errors.
/// - `crossing-gap` (default `0.55`) gives the total arc length to hide around
///   each proper centerline intersection. Without an intersection the edges
///   stay as they are.
///
/// Patterns keep their phase across a gap. Marks appear once on the uncut
/// carrier. Use a dangling layer or a continuous paired layer whose halves
/// share carrier and pattern geometry, target, and gap. A cut layer can't
/// participate in a subgraph underlay.
///
/// *Inspecting a drawing*
///
/// SVG links use the IDs in the drawn graph. To customize the inspector,
/// give a node or edge an `inspection` dictionary.
///
/// - `summary` supplies the hover text and `title` names the click inspector.
/// - `properties` lists detail rows as `(label, value)` string pairs.
/// - To retain identities from a source graph after a display transformation,
///   use `(node, edges)` on nodes and `(edge, source, sink, source-hedge,
///   sink-hedge)` on edges.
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
/// These fields affect only inspection and selection. Layout, callbacks,
/// and subgraphs still use the drawn graph's IDs.
/// -> content
#let draw(
  /// Graph object with positions from `layout` or explicit graph API `pos` fields. -> dictionary
  graph,
  /// Additional values merged into node and edge callback dictionaries.
  /// -> dictionary
  scope: (:),
  /// The length of one graph unit. Numbers count ems. With `auto` you get
  /// the unit saved by `graph.style`, or `1em` if you didn't set one.
  /// -> auto | int | float | length | ratio
  unit: auto,
  /// Optional title displayed above the diagram. Use `auto` for the graph name.
  /// -> none | auto | content | string
  title: none,
  /// Which half-edges to shade. Give one subgraph or an array of selections
  /// compatible with the graph's topology. Each array entry can be a subgraph
  /// or a record such as `(subgraph: sg, edge-style: (stroke: red + 2pt))`
  /// to choose a highlight for just that selection.
  /// -> none | dictionary | array
  subgraph: none,
  /// Whether to link nodes, edges, and half-edges to inspection data.
  ///
  /// With `auto`, HTML and SVG bundle documents with an explicit format
  /// enable links. A standalone SVG shares Typst's paged target with PDF and
  /// PNG. Use `--input linnest-identity-targets=true` to enable its links.
  /// -> auto | bool
  identity-targets: auto,
  /// With `1` you see CeTZ canvas debugging. With `2` you also see edge positions.
  /// -> bool | int
  debug: false,
  /// Shows the padded boxes used for label placement.
  ///
  /// - Dashed purple boxes show the clearance between labels.
  /// - Cyan boxes show clearance from obstacles.
  /// - Orange boxes mark node and edge obstacles.
  /// - Green boxes mark momentum shafts and arrowheads.
  ///
  /// Each pair shares its base padding equally. Label boxes also include
  /// `label-collision-padding`. Ordinary painted edges count only if they cross
  /// the unpadded text box. Self-loop bends keep their clearance boxes.
  ///
  /// Showing these boxes leaves placement, canvas bounds, and interaction
  /// targets unchanged.
  /// -> bool
  debug-label-collisions: false,
  /// Extra space on every side of a label collision box, in canvas units.
  /// With `0` you get the base clearances between labels and around obstacles.
  /// This changes where labels slide and which side they choose. The normal
  /// gap and the text–edge intersection test stay the same.
  ///
  /// An arrow slides with its text. Moving neighboring annotations together
  /// helps them pass one another in crowded drawings.
  ///
  /// With `auto` you get `0.6`, or the compact `0.15` when the drawing shows
  /// half-edge labels, so that particle labels stay by their curves. Half-edge
  /// labels themselves pad by `0.08`. Native SVG applies the same defaults.
  /// -> auto | int | float
  label-collision-padding: auto,
  /// How far the nearest side of an automatic label's box should clear a
  /// dangling endpoint. Measure along the outward tangent in canvas units.
  /// Explicit positions and labels attached to paths keep their placement.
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
  /// How to draw a node. With `auto` you get a circle and its label.
  /// For a custom shape, give a callback that takes `(node, box)` and returns
  /// CeTZ drawing elements.
  ///
  /// The box contains `name`, `center`, `width`, `height`, `unit`, `label`,
  /// `label-style`, `style`, `radius`, and `node`. Generated cut boundary
  /// nodes skip both painting and this callback. Their named positions and
  /// zero-size boxes still anchor incident edges.
  /// -> auto | function
  draw-node: auto,
  /// What to add to the same canvas after drawing edges, labels, and nodes.
  ///
  /// - Pass an array of CeTZ elements for a fixed overlay.
  /// - Pass `(graph, bounds) => ...` to place elements relative to the drawing.
  ///   Use `graph.nodes` and `graph.edges` to inspect the positioned graph.
  /// - Leave this at `none` to omit the overlay.
  ///
  /// The numeric `left`, `right`, `top`, `bottom`, `width`, and `height` fields
  /// of `bounds` use graph units. The top is the largest y coordinate. The
  /// bounds enclose shapes, curves, and label boxes before overlays and canvas
  /// padding, excluding stroke thickness. An empty drawing gives six zeros.
  ///
  /// Overlays share `unit` and can enlarge the canvas without changing graph layout.
  /// -> none | array | function
  draw-after: none,
  /// What labels should avoid. Use this to leave space for cut rays,
  /// punctures, flags, or reserved disks before label relaxation.
  ///
  /// - Give an array of CeTZ elements, for example from `overlays.cut-through`
  ///   or `overlays.seam-cuts`.
  /// - Supply `(boxes: ((left:, right:, bottom:, top:), ...), elements: (...))`
  ///   in graph coordinates.
  /// - Pass a callback `(graph, bounds) => ...` returning either form.
  ///
  /// You can reuse the callback from `draw-after`. The obstacles affect
  /// label placement without moving the graph.
  /// -> none | array | dictionary | function
  label-avoid: none,
  /// Default CeTZ edge stroke. -> any
  edge-stroke: 0.1em,
  /// The style of the whole edge. Give a dictionary, an array of layers,
  /// or a callback that receives edge data. You can use all the options of
  /// `source-style`. A callback shared by both halves runs once.
  ///
  /// Styles combine in the following order, with later settings taking priority.
  ///
  /// + Edge and endpoint defaults stored by `graph.style`.
  /// + This `edge-style`.
  /// + The edge's own `style`. A patch changes individual settings, `auto`
  ///   delegates, and `none` hides the edge while keeping its topology.
  /// + `source-style` or `sink-style`.
  /// + The endpoint's own style.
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
  /// How to combine `edge-length` and `edge-ratio`.
  ///
  /// - `"min"` or `"shorter"` takes the shorter result.
  /// - `"max"` or `"longer"` takes the longer one.
  /// - `"length"` or `"fixed"` uses the requested length.
  /// - `"ratio"` or `"relative"` uses the fraction of the offset path.
  /// - `"none"` or `"full"` leaves the path whole.
  /// - A function receives `(offset-path-length, length, ratio)`. -> string | function
  edge-resolve-length: "min",
  /// Arc-length accuracy for fitted parallel edge paths. -> float
  edge-accuracy: 0.001,
  /// Let Kurbo optimize the fitted parallel path. -> bool
  edge-optimize: true,
  /// Total arc-length gap centered on the source/sink split at the edge layout
  /// point. A per-layer `split-gap` overrides this value. -> int | float
  edge-split-gap: 0,
  /// How to approach the free end of a dangling edge. Choose `"horizontal"`
  /// or `"vertical"` for an exact tangent while keeping `bend`, or `auto`
  /// for the usual route. Override it on one layer with `dangling-tangent`.
  /// -> auto | string
  edge-dangling-tangent: auto,
  /// How to draw the source half. You can pass a single dictionary, an
  /// array of layer dictionaries in drawing order, or a callback that
  /// receives edge data. Each layer accepts CeTZ's `stroke`, `fill`, and
  /// `mark` plus the following options.
  ///
  /// *Marks and orientation*
  ///
  /// - Use `mark-position: "center"` or a ratio from `0` to `1` along the
  ///   path. With `"center-if-dangling"` only dangling marks move to the
  ///   center. Paired marks stay at the source/sink split.
  /// - `mark-shift` moves a centered or numeric mark by a signed arc length
  ///   without resetting pattern phase. Positive values move toward the
  ///   end of the derived path.
  /// - `mark-orientation: "edge"` follows `edge.orientation`. A default edge
  ///   has a source mark, a reversed edge a flipped sink mark, and an
  ///   undirected edge no mark.
  /// - If both halves share a centered or numeric mark, it appears once
  ///   on the full derived layer and follows `shift`.
  ///
  /// A head spans a chord of the full carrier. Triangle and straight heads
  /// use the tip and the center of the back. Other marks use their declared
  /// tip and base anchors. A centered head straddles its arc position, so
  /// the chord midpoint can lie off the curve.
  ///
  /// Near an endpoint the chord moves inward. The head fits it lengthwise
  /// while keeping its width. Interior marks sit on the unshortened curve.
  /// With shortening, a filled end head meets the shaft at its contact
  /// point and a straight open head keeps the shaft up to its tip.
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
  /// - `anchor-control-distance` sets the guide distance for this endpoint
  ///   in graph units. Set it in `edge-style` to supply both ends. Each
  ///   end resolves `auto` independently.
  ///
  /// Every route splits its source and sink styles at the edge point.
  ///
  /// *Patterns and fitted coils*
  ///
  /// - `pattern` is a Kurvst pattern name or dictionary, sized by `pattern-amplitude`
  ///   and `pattern-wavelength`.
  /// - `pattern-phase` uses radians. With `calc.pi / 2` a coil has matching,
  ///   gently tapered endpoint phases without straight end sections.
  /// - `pattern-fit: true` adjusts the wavelength to the nearest whole number of
  ///   periods on a complete, unbroken edge.
  /// - `pattern-endpoint-slope` sets the initial slope of the taper. It
  ///   ranges from `0` (the default, tangential ends) to `3`. Positive values
  ///   allow an angled end that stays attached. Phase, amplitude, and
  ///   wavelength also influence the angle.
  /// - `pattern-natural-endpoints: true` fits a built-in `"coil"`, `"helix"`,
  ///   or `"spring"` on a complete continuous path anchored at both ends.
  ///   Half-integer periods give full amplitude and exact endpoints without
  ///   taper, stubs, or connectors. This overrides `pattern-phase`, `pattern-fit`,
  ///   and `pattern-endpoint-slope`. Other patterns ignore it. The default is `false`.
  /// - A fitted `kurvst.coil` dictionary also works directly as `pattern`, without that
  ///   flag. The Path Patterns section of the Kurvst manual gives its settings.
  ///
  /// Without a fit, anchored coils taper over 75% of a wavelength, capped at half the
  /// path length, with a squared longitudinal envelope.
  ///
  /// If the halves share a pattern and differ only in stroke, Linnest fits
  /// and patterns the edge once, then splits it at the edge layout point.
  /// This keeps the coil continuous through a color change.
  ///
  /// Other split-style halves and partially anchored paths such as crossing-gap
  /// fragments keep their requested wavelength. Neither fit applies, and only
  /// anchored endpoints taper. On a path with gaps each continuous run carries
  /// the phase on across the gap.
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
  /// - For `label-side`, choose `"left"`, `"right"`, or a signed number to
  ///   keep the side fixed as the label slides. With `auto` the label prefers
  ///   the layout's side but can flip to avoid overlaps.
  /// - `label-gap` is the clearance between the path and the label's measured box,
  ///   including wrapping, padding, and rotation. Negative gaps count as zero.
  /// - `label-style` is forwarded to `cetz.draw.content`. With an explicit `anchor`, even
  ///   `"center"`, the label sits at its reference point plus `label-gap` along the
  ///   chosen normal, without box correction.
  /// - Use `label-slide: false` to pin the label. Otherwise it can slide along
  ///   the path and may switch sides to avoid overlaps. `label-shift` gives
  ///   its preferred position. Explicit anchors also stay fixed.
  /// - `label-only: true` makes the layer an invisible label carrier. Strokes, fills,
  ///   patterns, marks, crossings, and subgraph styling cannot paint it.
  /// - Use `label-path` to attach a short path such as a momentum arrow to
  ///   this carrier. The dictionary takes the usual `offset`, `length`,
  ///   `ratio`, `shift`, `stroke`, and `mark`. The arrow and label share a
  ///   side and move together, keeping their relative shift and the entire
  ///   arrow inside the carrier. Pinning the label pins both. Hiding the
  ///   label leaves the arrow at its configured position.
  ///
  /// The ordinary edge label is drawn when no visible endpoint layer carries a label.
  /// -> dictionary | array | function | none
  source-style: (:),
  /// How to draw the sink half. Pass a dictionary, an array of layer
  /// dictionaries, or a callback on edge data. Use the same options as
  /// `source-style`, with `sink-anchor` to route this end into an anchor
  /// on the measured node box.
  /// -> dictionary | array | function | none
  sink-style: (:),
  /// Edge label content or callback. A callback receives edge data.
  /// -> content | string | function | none
  edge-label: none,
  /// Style to pass to `cetz.draw.content`, or a callback on edge data.
  /// Use `anchor` to choose which point of the label sits at the position
  /// computed by layout.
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
