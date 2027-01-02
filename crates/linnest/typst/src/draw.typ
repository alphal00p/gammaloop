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
/// The result contains four fields.
///
/// - `source` and `sink` are the two half-edge paths.
/// - `curve` is the full carrier.
/// - `split-gap` is the effective gap, which can be smaller than requested
///   if either half-edge is shorter than half the gap.
///
/// ```illustration
/// #let g = samples.link-graph(rise: 1)
/// #let halves = edge-halves(edges(g).first(), nodes(g),
///   source-outset: 0.25, sink-outset: 0.25, split-gap: 0.6)
/// #cetz.canvas(length: 5mm, {
///   curve.to-cetz(halves.source, stroke: teal + 1.5pt)
///   curve.to-cetz(halves.sink, stroke: navy + 1.5pt)
/// })
/// ```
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
/// The `source-style` applies from the source node to the edge layout
/// point, and `sink-style` applies from that point to the sink.
///
/// ```illustration
/// #let g = samples.link-graph(rise: 1)
/// #cetz.canvas(length: 5mm, {
///   to-cetz-edge-halves(edges(g).first(), nodes(g),
///     source-style: (stroke: teal + 1.5pt),
///     sink-style: (stroke: navy + 1.5pt))
/// })
/// ```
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
  /// CeTZ style for the source half-edge. -> dictionary
  source-style: (:),
  /// CeTZ style for the sink half-edge. -> dictionary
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
/// Positions can come from `layout` or from explicit `pos` fields on
/// nodes and edges.
///
/// ```example
/// #let g = build({
///   node(<a>, label: [a], pos: pos(x: 0, y: 0))
///   node(<b>, label: [b], pos: pos(ref: <a>, dx: 3, dy: 0))
///   edge(source(<a>), sink(<b>))
///   edge(source(<b>), pos: pos(ref: <b>, dx: 1, dy: 1))
/// })
/// #draw(g, unit: 1.6)
/// ```
///
/// A paired edge without an explicit position uses the midpoint of its two
/// nodes. A dangling edge needs a position for its free end.
///
/// Node and edge styles accept dictionaries or callbacks on individual
/// records. The source and sink halves can have independent strokes.
///
/// ```example
/// #let g = samples.diamond
/// #let east = subgraph.compass(g, "e")
/// #draw(g, subgraph: east, unit: 2.4,
///   source-style: e => (stroke: teal + 1.2pt),
///   sink-style: e => (stroke: navy + 1.2pt,
///     pattern: if e.eid == 0 { "wave" } else { "zigzag" }))
/// ```
///
/// The `eid` field identifies the edge in a style callback. Returning an
/// array of layers combines several strokes on one edge.
///
/// ```example
/// #let g = samples.link-graph()
/// #let coil = (stroke: gray + 0.8pt, pattern: "coil",
///   pattern-amplitude: 0.16, pattern-wavelength: 0.5)
/// #let arrow = (stroke: teal + 1pt, offset: 0.6, length: 2)
/// #draw(g, unit: 2.2, source-style: (coil, arrow),
///   sink-style: (coil, arrow + (mark: (end: ">"),)))
/// ```
///
/// A mark specified only on the sink layer stays on that half. To orient
/// a mark according to the edge, give both halves the same style and set
/// `mark-orientation: "edge"`.
///
/// ```example
/// #let g = build({
///   node(<a>, label: [a], pos: pos(x: 0, y: 0))
///   node(<c>, label: [c], pos: pos(x: 4, y: 1))
///   node(<d>, label: [d], pos: pos(x: 4, y: -1))
///   edge(source(<a>), <ac>, sink(<c>))
///   edge(source(<a>), <ad>, sink(<d>), orientation: "reversed")
/// })
/// #let oriented-arrow = (stroke: navy + 1pt, mark: (end: ">"),
///   mark-orientation: "edge", mark-position: "center-if-dangling")
/// #draw(g, unit: 1.7, source-style: oriented-arrow, sink-style: oriented-arrow)
/// ```
///
/// Default orientation places the mark on the source half. Reversing the
/// edge moves the mark to the sink half and reverses its direction.
///
/// *Crossings*
///
/// Two fields on the interrupted layer control gaps at crossings.
///
/// - `crossing-under` identifies the visible upper edge by integer ID or Typst
///   label, independently of edge order. Self-references, unknown edges, and
///   invisible targets raise errors.
/// - `crossing-gap` (default `0.55`) gives the total arc length to hide around
///   each proper centerline intersection. A shared endpoint alone creates
///   no gap.
///
/// Patterns retain their phase across a gap. Marks appear once on the
/// uncut carrier. The interrupted layer can be dangling or paired. In a
/// pair, both halves must share carrier and pattern geometry, target, and
/// gap. Layers with crossing gaps cannot participate in a subgraph underlay.
///
/// ```illustration
/// #let g = build({
///   node(<a>, pos: pos(x: -2, y: 1)); node(<b>, pos: pos(x: 2, y: -1))
///   node(<c>, pos: pos(x: -2, y: -1)); node(<d>, pos: pos(x: 2, y: 1))
///   edge(<over>, source(<a>), sink(<b>))
///   edge(<under>, source(<c>), sink(<d>))
/// })
/// #let panel(gap) = draw(g, unit: 1.8, edge-style: e => {
///   if e.edge.name == <under> {
///     (crossing-under: <over>, crossing-gap: gap, stroke: teal + 1.6pt)
///   } else { (stroke: navy + 1pt) }
/// })
/// <<<#panel(0.6)
/// >>>#samples.compare((0.25, 0.9), panel)
/// ```
///
/// *Inspecting a drawing*
///
/// SVG links use IDs from the drawn graph. An `inspection` dictionary
/// on a node or edge customizes the inspector.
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
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #draw(g, scope: (ink: teal,), unit: 1.8,
  ///   edge-style: e => (stroke: e.ink + 1.5pt))
  /// ```
  /// -> dictionary
  scope: (:),
  /// Length of one graph unit. Numeric values are multiples of `1em`.
  /// With `auto`, the unit comes from `graph.style` and defaults to `1em`.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(x) = draw(g, unit: x,
  ///   edge-stroke: navy + 1pt)
  /// <<<#panel(1.5)
  /// >>>#samples.compare((1, 2), panel, captions: ("1 em", "2 em"))
  /// ```
  /// -> auto | int | float | length | ratio
  unit: auto,
  /// Optional title displayed above the diagram. Use `auto` for the graph name.
  ///
  /// ```illustration
  /// #let g = samples.diamond
  /// #draw(g, title: [Two paths], unit: 1.6)
  /// ```
  /// -> none | auto | content | string
  title: none,
  /// A subgraph or array of subgraphs to highlight. Each selection must match
  /// the graph's topology. Array entries can also be records of the form
  /// `(subgraph: sg, edge-style: (stroke: red + 2pt))` to override the
  /// highlight style for an individual selection.
  ///
  /// ```illustration
  /// #let g = samples.diamond
  /// #let a = subgraph.select(g, nodes: (<a>,))
  /// #let d = subgraph.select(g, nodes: (<d>,))
  /// #draw(g, unit: 1.8, subgraph: (a,
  ///   (subgraph: d, edge-style: (stroke: aqua + 4pt))))
  /// ```
  /// -> none | dictionary | array
  subgraph: none,
  /// Whether to link nodes, edges, and half-edges to inspection data.
  ///
  /// With `auto`, links are enabled in HTML and in SVG bundle documents
  /// with an explicit format. Standalone SVG shares Typst's paged target
  /// with PDF and PNG. Enable links in standalone SVG with
  /// `--input linnest-identity-targets=true`.
  ///
  /// ```illustration
  /// #let g = samples.compact-link
  /// #draw(g, identity-targets: true, unit: 5.2,
  ///   show-half-edge-ids: true)
  /// ```
  /// -> auto | bool
  identity-targets: auto,
  /// Debug level `1` displays CeTZ canvas diagnostics and `2` adds edge positions.
  ///
  /// ```illustration
  /// #let g = samples.link-graph(rise: 0.8)
  /// #let panel(level) = draw(g, debug: level,
  ///   unit: 2, padding: 0.9)
  /// <<<#panel(2)
  /// >>>#samples.compare((1, 2), panel)
  /// ```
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
  ///
  /// ```illustration
  /// #let g = samples.link-graph(rise: 0.5)
  /// #let panel(show-boxes) = draw(g, debug-label-collisions: show-boxes,
  ///   edge-label: [$p_1$], edge-label-style: (anchor: "south", padding: 0.35),
  ///   unit: 2, padding: 1)
  /// <<<#panel(true)
  /// >>>#samples.compare((false, true), panel)
  /// ```
  /// -> bool
  debug-label-collisions: false,
  /// Extra space on every side of a label collision box, in canvas units.
  /// At `0`, only the base clearances between labels and around obstacles
  /// apply. Extra padding affects displacement along the path and side
  /// selection, independently of the normal gap and text–edge intersection test.
  ///
  /// An arrow moves with its label. The search can move neighboring annotations
  /// together to resolve overlaps.
  ///
  /// With `auto`, the padding is `0.6`, or the compact `0.15` when the drawing
  /// shows half-edge labels, so that particle labels stay by their curves.
  /// Half-edge labels themselves pad by `0.08`. Native SVG applies the same
  /// defaults.
  ///
  /// ```illustration
  /// #let g = samples.link-graph(rise: 0.6)
  /// #let panel(x) = draw(g, label-collision-padding: x,
  ///   unit: 2, edge-label: [$q$], edge-label-style: (anchor: "south", padding: 0.35),
  ///   debug-label-collisions: true, padding: 1)
  /// <<<#panel(0.45)
  /// >>>#samples.compare((0, 0.45), panel)
  /// ```
  /// -> auto | int | float
  label-collision-padding: auto,
  /// Minimum clearance from a dangling endpoint to the nearest side of an
  /// automatic label box, measured along the outward tangent in canvas units.
  /// Explicit positions and labels attached to paths take precedence.
  ///
  /// ```illustration
  /// #let g = build({
  ///   node(<a>, label: [a], pos: pos(x: 0, y: 0))
  ///   edge(source(<a>), pos: pos(x: 3, y: 0))
  /// })
  /// #let panel(x) = draw(g, external-label-gap: x,
  ///   edge-label: [$p$], unit: 2)
  /// <<<#panel(0.6)
  /// >>>#samples.compare((0.1, 1.2), panel)
  /// ```
  /// -> int | float
  external-label-gap: 0.25,
  /// Show `h_i` beside every half-edge without an explicit endpoint label or
  /// a `half-edge-label` result.
  ///
  /// Here `i` is the displayed ID, which the half-edge's identity link also
  /// names. It comes from the first of these sources that is available.
  ///
  /// + `data.diagram-hedge` on the endpoint.
  /// + `inspection.source-hedge` or `inspection.sink-hedge` on the edge.
  /// + The `origin` of an opened cut.
  /// + The drawn `hedge`.
  ///
  /// ```illustration
  /// #let g = samples.diamond
  /// #draw(g, show-half-edge-ids: true, unit: 2.8)
  /// ```
  /// -> bool
  show-half-edge-ids: false,
  /// Half-edge label content or callback. With `none`, the default comes from
  /// `graph.style`.
  ///
  /// A callback receives the half-edge record extended with `side`, either
  /// `"source"` or `"sink"`, and `edge`, the edge callback data. It may return
  /// `none`. An explicit `data.label` on the endpoint takes precedence. With
  /// `show-half-edge-ids`, half-edges without a label fall back to `h_i`.
  ///
  /// ```illustration
  /// #let g = samples.diamond
  /// #let names = (source: $s$, sink: $t$)
  /// #draw(g, unit: 2.8, half-edge-label: h =>
  ///   $#names.at(h.side)_(#h.edge.eid)$)
  /// ```
  /// -> none | content | string | function
  half-edge-label: none,
  /// Half-edge label style or callback, which receives the same dictionary as
  /// `half-edge-label`. The result patches any `graph.style` default.
  ///
  /// These keys control placement. All others go to `cetz.draw.content`.
  ///
  /// - `position` is the arc fraction along the half in its own direction, a
  ///   number in `[0, 1]`. With `auto`, the label sits a quarter of the way from
  ///   the vertex, at `0.25` along source halves and `0.75` along sink halves,
  ///   including those of a self-loop.
  /// - `side` is `auto` or a fixed `"left"`, `"right"`, or signed number relative
  ///   to travel from source to sink.
  /// - `preferred-side` is where `side: auto` starts. With `auto`, source halves
  ///   prefer the left and sink halves the right.
  /// - `offset` is the distance from the half in graph units, by default `0.26`.
  /// - `gap-tiers` lists further steps beyond `offset` as `(extra:, bias:)`
  ///   records. Use `none` to disable them.
  /// - `leader` ties the label to its half with `auto` or `true`, and leaves it
  ///   floating with `false`.
  /// - `leader-color` paints the leader. With `auto`, it uses the half-edge ink
  ///   `rgb("#6d597a")`.
  ///
  /// ```illustration
  /// #let g = samples.compact-link
  /// #let panel(x) = draw(g, unit: 5.2, show-half-edge-ids: true,
  ///   half-edge-label-style: (offset: x, gap-tiers: none))
  /// <<<#panel(0.4)
  /// >>>#samples.compare((0.15, 0.4), panel)
  /// ```
  ///
  /// Text defaults to `0.60em`, which is 5.4pt at 9pt and matches the
  /// `mathsize="60%"` of native SVG. Content with an absolute size keeps it, and
  /// an `em` size scales this default.
  ///
  /// *Avoiding collisions*
  ///
  /// Without an explicit `anchor`, the measured box keeps `offset` from its half
  /// and joins the label collision search with a small padding. It avoids
  /// vertices, painted edges, and other labels in these ways.
  ///
  /// - It slides along most of its half, over `[0.14, 0.85]` of a source half or
  ///   `[0.15, 0.86]` of a sink half, widened to include an explicit `position`.
  /// - With `side: auto`, it can cross to the other side.
  /// - It steps out by its gap tiers. With `auto`, the steps are `0.22`, `0.45`,
  ///   `0.70`, `1.15`, `1.60`, and `2.10`, at biases `0.10`, `0.25`, `0.50`,
  ///   `0.80`, `1.00`, and `1.30`.
  /// - With gap tiers, it can also trail away from its vertex, so that the box
  ///   begins at its point on the half instead of straddling it. This happens
  ///   beside the half or `0.45` or `1.15` further, at biases `0.20`, `0.35`, and
  ///   `0.90`. Without gap tiers the box stays centered.
  ///
  /// An explicit `anchor` instead places that anchor `offset` along the normal at
  /// `position`.
  ///
  /// *Leaders*
  ///
  /// A leader is a dot with a white halo on the half and a `0.55pt` hairline at
  /// 65% opacity that stops `0.08` short of the label box. A gradient or tiling
  /// `leader-color` paints the hairline as is. When the box nearly touches the
  /// dot, the hairline is omitted.
  ///
  /// Leaders are painted over edges and under momentum arrows, labels, and
  /// vertices. They are not collision strokes, but the search penalizes a leader
  /// that enters another label's box or crosses another leader. It also moves
  /// labels out from behind a vertex that would cover their text.
  ///
  /// With `identity-targets`, the label text links to its half-edge.
  /// -> dictionary | function | none
  half-edge-label-style: (:),
  /// Default CeTZ node radius. Use `auto` to fit the node label.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(x) = draw(g, node-radius: x,
  ///   unit: 1.8)
  /// <<<#panel(0.4)
  /// >>>#samples.compare((0.4, 0.8), panel)
  /// ```
  /// -> auto | int | float | array
  node-radius: auto,
  /// Minimum radius used when `node-radius` is `auto`.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(x) = draw(g, node-min-radius: x,
  ///   unit: 1.8, node-label: none)
  /// <<<#panel(0.6)
  /// >>>#samples.compare((0.2, 0.6), panel)
  /// ```
  /// -> int | float
  node-min-radius: 0.16,
  /// Extra canvas-unit padding around labels when `node-radius` is `auto`.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(x) = draw(g, node-label-padding: x,
  ///   unit: 1.8, node-label: [$v_i$])
  /// <<<#panel(0.35)
  /// >>>#samples.compare((0, 0.35), panel)
  /// ```
  /// -> int | float
  node-label-padding: 0.08,
  /// Default CeTZ node fill.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #draw(g, node-fill: aqua.lighten(70%), unit: 2)
  /// ```
  /// -> any
  node-fill: white,
  /// Default CeTZ node stroke.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #draw(g, node-stroke: navy + 1.6pt, unit: 2)
  /// ```
  /// -> any
  node-stroke: black,
  /// Edge clearance from node centers. `auto` uses each node circle radius.
  /// Increase this when labels extend beyond the circle.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(x) = draw(g, node-outset: x,
  ///   unit: 2, node-radius: 0.4)
  /// <<<#panel(0.85)
  /// >>>#samples.compare((auto, 0.85), panel)
  /// ```
  /// -> auto | int | float
  node-outset: auto,
  /// Default node-label style forwarded to `cetz.draw.content`.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #draw(g, unit: 2, node-label: [$alpha$],
  ///   node-label-style: (padding: 0, anchor: "center"))
  /// ```
  /// -> dictionary
  node-label-style: (:),
  /// Node style dictionary or callback. A callback receives node data.
  ///
  /// ```illustration
  /// #let g = samples.diamond
  /// #draw(g, unit: 2, node-style: n => (
  ///   fill: if n.vid == 0 { yellow } else { white },
  ///   stroke: navy + 1pt, radius: 0.46,
  /// ))
  /// ```
  /// -> dictionary | function | none
  node-style: (:),
  /// Node label content or callback. `auto` uses the node name.
  ///
  /// ```illustration
  /// #let g = samples.diamond
  /// #draw(g, unit: 1.8, node-label: n => [$v_(#n.vid)$])
  /// ```
  /// -> auto | content | string | function | none
  node-label: auto,
  /// Node rendering. The default `auto` draws a circle and its label.
  /// A custom callback takes `(node, box)` and returns CeTZ elements.
  ///
  /// The box contains `name`, `center`, `width`, `height`, `unit`, `label`,
  /// `label-style`, `style`, `radius`, and `node`. Generated cut boundary
  /// nodes skip both painting and this callback. Their named positions and
  /// zero-size boxes still anchor incident edges.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #draw(g, unit: 2, node-outset: 0.5, draw-node: (n, b) => {
  ///   let (x, y) = b.center
  ///   cetz.draw.line((x - 0.5, y), (x, y+0.5), (x+0.5, y), (x, y - 0.5),
  ///     close: true, fill: aqua.lighten(75%), stroke: navy + 1pt)
  ///   cetz.draw.content(b.center, b.label)
  /// })
  /// ```
  /// -> auto | function
  draw-node: auto,
  /// Overlay rendered on the same canvas after edges, labels, and nodes.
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
  ///
  /// ```illustration
  /// #let g = samples.diamond
  /// #draw(g, unit: 1.8, draw-after: (g, bounds) => {
  ///   let y = bounds.bottom - 0.4
  ///   cetz.draw.line((bounds.left, y), (bounds.right, y),
  ///     stroke: teal + 1pt, mark: (start: "<", end: ">"))
  /// })
  /// ```
  /// -> none | array | function
  draw-after: none,
  /// Obstacles for label placement, such as cut rays, punctures, flags,
  /// or reserved disks.
  ///
  /// - Give an array of CeTZ elements, for example from `overlays.cut-through`
  ///   or `overlays.seam-cuts`.
  /// - Supply `(boxes: ((left:, right:, bottom:, top:), ...), elements: (...))`
  ///   in graph coordinates.
  /// - Pass a callback `(graph, bounds) => ...` returning either form.
  ///
  /// The same callback can also serve as `draw-after`. The obstacles affect
  /// label placement without changing the graph geometry.
  ///
  /// ```illustration
  /// #let g = layout(
  ///   samples.bubble, algorithm: "impred", impred-steps: 120,
  /// )
  /// #let cut = (g, _) => overlays.cut-through(g, (<bot>, <top>))
  /// #let panel(avoid) = draw(g, unit: 1.5, edge-label: e => {
  ///   if e.edge.name in (<bot>, <top>) { [$k_(#e.eid)$] }
  /// }, draw-after: cut, label-avoid: avoid)
  /// <<<#panel(cut)
  /// >>>#samples.compare((none, cut), panel, captions: ("paint only", "reserve space"))
  /// ```
  /// -> none | array | dictionary | function
  label-avoid: none,
  /// Default CeTZ edge stroke.
  ///
  /// ```illustration
  /// #let g = samples.link-graph(rise: 1)
  /// #draw(g, edge-stroke: teal + 1.6pt, unit: 1.8)
  /// ```
  /// -> any
  edge-stroke: 0.1em,
  /// Style for the entire edge. A dictionary, an array of layers, or a callback
  /// on edge data can specify any of the `source-style` options. A callback
  /// shared by both halves runs once.
  ///
  /// Styles combine in the following order, with later settings taking priority.
  ///
  /// + Edge and endpoint defaults stored by `graph.style`.
  /// + This `edge-style`.
  /// + The edge's own `style`. A patch changes individual settings, `auto`
  ///   delegates, and `none` hides the edge while keeping its topology.
  /// + `source-style` or `sink-style`.
  /// + The endpoint's own style.
  ///
  /// ```illustration
  /// #let g = samples.diamond
  /// #draw(g, unit: 1.8, edge-style: e => (
  ///   stroke: if e.edge.name == <bc> { orange + 2pt } else { navy + 0.8pt },
  /// ))
  /// ```
  /// -> dictionary | array | function | none
  edge-style: (:),
  /// Default normal offset of the base edge path before pattern application.
  /// Node outsets trim the shifted path.
  ///
  /// ```illustration
  /// #let g = samples.link-graph(rise: 0.8)
  /// #let panel(x) = draw(g, edge-offset: x,
  ///   unit: 2, edge-accuracy: 0.001, edge-optimize: true)
  /// <<<#panel(0.45)
  /// >>>#samples.compare((-0.45, 0.45), panel)
  /// ```
  /// -> int | float
  edge-offset: 0,
  /// Maximum visible arc length for centered parallel edge paths. `none` keeps
  /// the full shifted path.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(x) = draw(g, edge-length: x,
  ///   unit: 2, edge-offset: 0.45)
  /// <<<#panel(2.5)
  /// >>>#samples.compare((1, 2.5), panel)
  /// ```
  /// -> none | int | float
  edge-length: none,
  /// Maximum visible fraction of the full offset path length for centered edge
  /// paths. Combined with `edge-length` according to `edge-resolve-length`.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(x) = draw(g, edge-ratio: x,
  ///   unit: 2, edge-offset: 0.45)
  /// <<<#panel(0.75)
  /// >>>#samples.compare((0.25, 0.75), panel)
  /// ```
  /// -> none | int | float
  edge-ratio: none,
  /// Rule for combining `edge-length` and `edge-ratio`.
  ///
  /// - `"min"` or `"shorter"` takes the shorter result.
  /// - `"max"` or `"longer"` takes the longer one.
  /// - `"length"` or `"fixed"` uses the requested length.
  /// - `"ratio"` or `"relative"` uses the fraction of the offset path.
  /// - `"none"` or `"full"` leaves the path whole.
  /// - A function receives `(offset-path-length, length, ratio)`.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(mode) = draw(g, edge-resolve-length: mode,
  ///   unit: 1.7, edge-length: 1, edge-ratio: 0.7, edge-offset: 0.4)
  /// <<<#panel("min")
  /// >>>#samples.compare(("min", "max", "none"), panel)
  /// ```
  /// -> string | function
  edge-resolve-length: "min",
  /// Arc-length accuracy for fitted parallel edge paths. -> float
  edge-accuracy: 0.001,
  /// Whether Kurbo optimizes the fitted parallel path. -> bool
  edge-optimize: true,
  /// Total arc-length gap centered on the source/sink split at the edge layout
  /// point. A per-layer `split-gap` overrides this value.
  ///
  /// ```illustration
  /// #let g = samples.link-graph(rise: 1)
  /// #let panel(x) = draw(g, edge-split-gap: x,
  ///   unit: 2)
  /// <<<#panel(0.8)
  /// >>>#samples.compare((0, 0.8), panel)
  /// ```
  /// -> int | float
  edge-split-gap: 0,
  /// Tangent at the free end of a dangling edge. The values `"horizontal"`
  /// and `"vertical"` constrain the tangent while preserving `bend`. The
  /// default `auto` leaves the route unconstrained. The layer override is
  /// `dangling-tangent`.
  ///
  /// ```illustration
  /// #let g = build({
  ///   node(<a>, label: [a], pos: pos(x: 0, y: 0))
  ///   edge(source(<a>), pos: pos(x: 3, y: 1.5))
  /// })
  /// #let panel(axis) = draw(g, edge-dangling-tangent: axis,
  ///   unit: 2, edge-style: (mark: (end: ">"),))
  /// <<<#panel("horizontal")
  /// >>>#samples.compare(("horizontal", "vertical"), panel)
  /// ```
  /// -> auto | string
  edge-dangling-tangent: auto,
  /// Style for the source half. Accepts a dictionary, an array of layers
  /// in drawing order, or a callback on edge data. Each layer supports
  /// the CeTZ fields `stroke`, `fill`, and `mark` and the options below.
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
  /// An arrowhead spans a chord of the full carrier. Triangle and straight
  /// heads use the tip and the center of the base. Other marks use their
  /// declared tip and base anchors. A centered head straddles its arc
  /// position, so the chord midpoint can lie off the curve.
  ///
  /// Near an endpoint the chord shifts inward. The head compresses lengthwise
  /// if necessary, retaining its width. Interior marks use the unshortened
  /// curve. With shortening enabled, the shaft ends at the inner contact
  /// of a filled head or at the tip of a straight open head.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(t) = draw(g, unit: 2, edge-style: (
  ///   mark: (end: ">"), mark-position: t, mark-shift: 0.1,
  ///   mark-orientation: "edge", stroke: navy + 1pt))
  /// <<<#panel("center")
  /// >>>#samples.compare((0.3, "center", 0.7), panel)
  /// ```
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
  /// ```illustration
  /// #let g = samples.link-graph(rise: 1.4)
  /// #let panel(route) = draw(g, unit: 1.9, edge-style: (
  ///   source-anchor: "north", sink-anchor: "north",
  ///   anchor-control-distance: 1, route: route))
  /// <<<#panel("hobby-through")
  /// >>>#samples.compare(("straight-through", "direct", "hobby-through"), panel)
  /// ```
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
  /// - A fitted `kurvst.coil` dictionary can serve as `pattern` directly.
  ///   The Kurvst manual describes its settings under Path Patterns.
  ///
  /// Without a fit, anchored coils taper over 75% of a wavelength, capped at half the
  /// path length, with a squared longitudinal envelope.
  ///
  /// If the halves share a pattern and differ only in stroke, Linnest fits
  /// and patterns the edge once, then splits it at the edge layout point.
  /// This keeps the coil continuous through a color change.
  ///
  /// For halves with incompatible styles and partially anchored paths,
  /// including crossing-gap fragments, neither fit applies. The requested
  /// wavelength remains unchanged, only anchored endpoints taper, and
  /// the pattern phase continues across gaps.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(kind) = draw(g, unit: 2.3, edge-style: (
  ///   stroke: navy + 0.9pt, pattern: kind, pattern-fit: true,
  ///   pattern-amplitude: 0.19, pattern-wavelength: 0.64))
  /// <<<#panel("coil")
  /// >>>#samples.compare(("wave", "zigzag", "coil"), panel)
  /// ```
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(slope) = draw(g, unit: 2.4, edge-style: (
  ///   pattern: "coil", pattern-phase: calc.pi / 2,
  ///   pattern-amplitude: 0.25, pattern-wavelength: 0.8,
  ///   pattern-endpoint-slope: slope, pattern-natural-endpoints: slope == 3))
  /// <<<#panel(2)
  /// >>>#samples.compare((0, 2, 3), panel, captions: ("tangent", "slope 2", "natural"))
  /// ```
  ///
  /// *Offsets and shifts*
  ///
  /// - `offset` draws the layer on a fitted parallel path, positive to the left.
  ///   `offset-side: "label"` places the layer on the edge label's side.
  ///   Without a label direction, the sign of `offset` determines both sides.
  /// - `length`, `ratio`, and `resolve-length` shorten the layer around its midpoint, as
  ///   `edge-length`, `edge-ratio`, and `edge-resolve-length` do for every edge.
  /// - `shift` moves a shortened layer along the logical edge, positive toward its end.
  /// - `split-gap` and `dangling-tangent` override `edge-split-gap` and
  ///   `edge-dangling-tangent` for this layer.
  ///
  /// ```illustration
  /// #let g = samples.link-graph(rise: 0.7)
  /// #let panel(s) = draw(g, unit: 2, edge-style: (
  ///   (stroke: navy + 0.8pt,),
  ///   (offset: 0.5, shift: s, ratio: 0.4, stroke: teal + 1.4pt)))
  /// <<<#panel(0.65)
  /// >>>#samples.compare((-0.65, 0.65), panel)
  /// ```
  ///
  /// *Path-attached labels and `label-path`*
  ///
  /// - `label` attaches content near the layer's midpoint and replaces the ordinary
  ///   painted edge label, which may still provide the size and side used by layout.
  ///   `label: auto` reuses the ordinary label and its style. Attached labels add no
  ///   collision constraints before layout.
  /// - `label-shift` (default `0`) moves the label's reference point by signed arc
  ///   length on the derived path, clamped to its endpoints. The stroke remains fixed.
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
  /// ```illustration
  /// #let g = samples.link-graph(rise: 0.6)
  /// #let panel(side) = draw(g, unit: 2.2, edge-style: (
  ///   (stroke: navy + 0.9pt,),
  ///   (label: [$p$], label-only: true, label-side: side,
  ///    label-gap: 0.6, label-slide: false, label-shift: 0.2,
  ///    label-path: (offset: 0.36, offset-side: "label",
  ///      length: 1.8, stroke: teal + 0.8pt, mark: (end: ">")))))
  /// <<<#panel("left")
  /// >>>#samples.compare(("left", "right"), panel)
  /// ```
  ///
  /// The ordinary edge label is drawn when no visible endpoint layer carries a label.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #draw(g, unit: 2, source-style: (stroke: teal + 1.5pt),
  ///   sink-style: (stroke: navy + 1.5pt))
  /// ```
  /// -> dictionary | array | function | none
  source-style: (:),
  /// Style for the sink half. Accepts a dictionary, an array of layers,
  /// or a callback on edge data. The options match `source-style`, with
  /// `sink-anchor` specifying the anchor on the measured sink node box.
  ///
  /// ```illustration
  /// #let g = samples.link-graph(rise: 1.5)
  /// #draw(g, unit: 2, source-style: (source-anchor: "north",),
  ///   sink-style: (sink-anchor: "north", anchor-control-distance: 1,
  ///     stroke: teal + 1.5pt))
  /// ```
  /// -> dictionary | array | function | none
  sink-style: (:),
  /// Edge label content or callback. A callback receives edge data.
  ///
  /// ```illustration
  /// #let g = samples.diamond
  /// #draw(g, unit: 2.4, edge-label: e => [$p_(#e.eid)$],
  ///   edge-label-style: e => (
  ///     anchor: if e.edge.name == <bc> { "west" } else { "south" },
  ///     padding: 0.3,
  ///   ))
  /// ```
  /// -> content | string | function | none
  edge-label: none,
  /// Style passed to `cetz.draw.content`, or a callback on edge data.
  /// The `anchor` field specifies which point on the label coincides with
  /// the position computed by layout.
  ///
  /// ```illustration
  /// #let g = samples.link-graph(rise: 1)
  /// #draw(g, unit: 1.8, edge-label: [$q$],
  ///   edge-label-style: (anchor: "south", padding: 0.2))
  /// ```
  /// -> dictionary | function | none
  edge-label-style: (:),
  /// Hobby curl used at the endpoints of paired edge curves.
  ///
  /// ```illustration
  /// #let g = samples.link-graph(rise: 1.8)
  /// #let panel(x) = draw(g, edge-omega: x,
  ///   unit: 2, edge-trim-accuracy: 0.001)
  /// <<<#panel(0.1)
  /// >>>#samples.compare((0.1, 3.0), panel)
  /// ```
  /// -> float
  edge-omega: 1.0,
  /// Arc-length accuracy for trimming edge curves at node outsets. -> float
  edge-trim-accuracy: 0.001,
  /// CeTZ canvas padding.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(p) = box(stroke: gray + 0.4pt,
  ///   draw(g, unit: 1.5, padding: p))
  /// <<<#panel(0.8)
  /// >>>#samples.compare((0.1, 0.8), panel)
  /// ```
  /// -> none | int | float | array | dictionary
  padding: 0.4,
  /// Radius for edge-position markers shown at `debug >= 2`.
  ///
  /// ```illustration
  /// #let g = samples.link-graph(rise: 0.7)
  /// #draw(g, debug: 2, unit: 2, padding: 0.8,
  ///   debug-edge-radius: 0.18, debug-edge-fill: yellow,
  ///   debug-edge-stroke: navy, debug-edge-label-fill: navy)
  /// ```
  /// -> int | float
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
  /// Draw subgraph shading below the normal half-edge style.
  ///
  /// ```illustration
  /// #let g = samples.diamond
  /// #let s = subgraph.select(g, edges: (<ab>, <bd>))
  /// #let panel(under) = draw(g, subgraph-edge-underlay: under,
  ///   subgraph: s, unit: 1.7, subgraph-edge-style: (stroke: aqua + 4pt))
  /// <<<#panel(true)
  /// >>>#samples.compare((true, false), panel, captions: ("under", "over"))
  /// ```
  /// -> bool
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
