// Scale-invariant topological, cut, counterterm, and strip-to-annulus overlay
// primitives for CeTZ canvases and `draw(..., draw-after: ...)` callbacks.
//
// Public contracts live here; geometry helpers live in `impl/overlays.typ`.

#import "impl/overlays.typ" as _impl

/// Draws an oriented puncture at a point on the canvas.
///
/// The mark keeps its physical size in points (`pt`) when you change the
/// canvas `unit`. Choose its orientation using the right-hand rule.
///
/// - `"in"` draws $times.o$ for a vector into the page. A clockwise crossing
///   counts as $+1$.
/// - `"out"` draws $dot.o$ for a vector out of the page. A counterclockwise
///   crossing counts as $+1$.
///
/// ```example
/// #import "@preview/cetz:0.5.1" as cetz
/// #cetz.canvas(length: 8mm, {
///   overlays.puncture((-0.5, 0), color: rgb("#dc2626"), orientation: "in")
///   overlays.puncture((0.5, 0), color: rgb("#2563eb"), orientation: "out")
/// })
/// ```
/// -> content
#let puncture(
  /// Puncture position `(x, y)` or `(x: ..., y: ...)` in canvas units. -> array | dictionary
  pos,
  /// Physical radius of the puncture circle. -> length | int | float
  radius: 3.6pt,
  /// Stroke paint for the circle and cross/dot. -> color
  color: rgb("#dc2626"),
  /// Background fill inside the puncture circle. -> color | none
  fill: white,
  /// Stroke thickness. -> length
  thickness: 1.0pt,
  /// The direction of the normal, `"in"` ($times.o$, clockwise) or
  /// `"out"` ($dot.o$, counterclockwise). -> string
  orientation: "in",
) = _impl.puncture(
  pos,
  radius: radius,
  color: color,
  fill: fill,
  thickness: thickness,
  orientation: orientation,
)

/// Draws a UV counterterm as a bold cross $times$ of fixed physical size.
///
/// You can tell it apart from a circular puncture $times.o$ by its outline.
/// The three styles follow FeynKit's renormalization convention.
///
/// - `"ms-bar"` draws an open cross with white fill.
/// - `"on-shell"` fills the cross with a solid color.
/// - `"unspecified"` gives the open cross a dashed outline.
///
/// ```example
/// #import "@preview/cetz:0.5.1" as cetz
/// #cetz.canvas(length: 8mm, {
///   overlays.counterterm((-0.8, 0), scheme: "ms-bar")
///   overlays.counterterm((0.0, 0), scheme: "on-shell")
///   overlays.counterterm((0.8, 0), scheme: "unspecified")
/// })
/// ```
/// -> content
#let counterterm(
  /// Insertion position `(x, y)` or `(x: ..., y: ...)` in canvas units. -> array | dictionary
  pos,
  /// Renormalization scheme treatment (`"ms-bar"`, `"on-shell"`, or `"unspecified"`). -> string
  scheme: "ms-bar",
  /// Physical half-size of the cross. -> length | int | float
  radius: 4.5pt,
  /// Cross stroke and on-shell fill paint. -> color
  color: rgb("#e4504f"),
  /// Fill inside the cross. With `auto` an on-shell cross uses `color`
  /// and the others use `white`. -> auto | color | none
  fill: auto,
  /// Outline stroke thickness. -> length
  thickness: 0.9pt,
) = _impl.counterterm(
  pos,
  scheme: scheme,
  radius: radius,
  color: color,
  fill: fill,
  thickness: thickness,
)

/// Draws a triangular pennant at `tip` along the travel direction `dir`.
///
/// With `side: 1` the pennant points along the right-hand normal `(dy, -dx)`
/// to mark the $+1$ crossing direction. It keeps its size as you scale the canvas.
///
/// ```example
/// #import "@preview/cetz:0.5.1" as cetz
/// #cetz.canvas(length: 8mm, {
///   cetz.draw.line((0, 0), (0, 1.2), stroke: rgb("#dc2626") + 1pt)
///   overlays.cut-flag((0, 1.2), (0, 1), color: rgb("#dc2626"))
/// })
/// ```
/// -> content
#let cut-flag(
  /// Mast tip `(x, y)` or `(x: ..., y: ...)` in canvas units. -> array | dictionary
  tip,
  /// Non-zero ray travel direction `(dx, dy)` in canvas units. -> array | dictionary
  dir,
  /// Pennant and mast paint. -> color
  color: rgb("#dc2626"),
  /// Use `1` for the right-hand normal or `-1` for the left. -> int
  side: 1,
  /// Uniform scale factor applied to `hoist` and `fly`. -> int | float
  scale: 1.0,
  /// Physical height of the triangle base along the mast. -> length | int | float
  hoist: 4.2pt,
  /// Physical extent of the pennant tip perpendicular to the mast. -> length | int | float
  fly: 5.4pt,
  /// Mast collar stroke thickness. -> length
  thickness: 1.0pt,
) = _impl.cut-flag(
  tip,
  dir,
  color: color,
  side: side,
  scale: scale,
  hoist: hoist,
  fly: fly,
  thickness: thickness,
)

/// Draws a cut ray from `origin` with a pennant marking the $+1$ side.
///
/// To share one puncture among several rays, use `show-puncture: false`
/// after the first ray. All rays still use `puncture-radius`, so they start
/// at the same rim and reach matching tips. The pennant keeps its physical size.
///
/// ```example
/// #import "@preview/cetz:0.5.1" as cetz
/// #cetz.canvas(length: 8mm, {
///   overlays.rooted-cut-ray((0, 0), angle: 0deg, length: 1.6, color: rgb("#dc2626"))
/// })
/// ```
/// -> content
#let rooted-cut-ray(
  /// Puncture position `(x, y)` or `(x: ..., y: ...)` in canvas units. -> array | dictionary
  origin,
  /// Ray departure angle. -> angle
  angle: 90deg,
  /// Ray length in canvas units outside the puncture rim. -> int | float
  length: 1.5,
  /// Ray and pennant paint. -> color
  color: rgb("#dc2626"),
  /// Color of the puncture. By default it matches `color`. -> auto | color
  puncture-color: auto,
  /// Optional CeTZ dash pattern for shifted or auxiliary rays. -> none | string | array
  dash: none,
  /// Ray stroke thickness. -> length
  thickness: 1.05pt,
  /// Flag normal orientation (`1` right-hand, `-1` left-hand). -> int
  side: 1,
  /// Scale multiplier for the pennant flag. -> int | float
  flag-scale: 1.0,
  /// Physical puncture radius. -> length | int | float
  puncture-radius: 3.6pt,
  /// Use `"in"` or `"out"` for the right-hand rule, or `auto` to follow `side`. -> auto | string
  orientation: auto,
  /// Set `false` when drawing multiple rays sharing one puncture. -> bool
  show-puncture: true,
) = _impl.rooted-cut-ray(
  origin,
  angle: angle,
  length: length,
  color: color,
  puncture-color: puncture-color,
  dash: dash,
  thickness: thickness,
  side: side,
  flag-scale: flag-scale,
  puncture-radius: puncture-radius,
  orientation: orientation,
  show-puncture: show-puncture,
)

/// Draws a smooth cut through the positions of the edges you choose.
///
/// Use this in `draw(..., draw-after: (g, bounds) => ...)`. Give the edges
/// as Typst labels (`<e1>`), strings (`"e1"`), or numeric IDs (`0`). Linnest
/// works out the coordinates, angle, and length, including the overhang,
/// optional starting puncture, and oriented flag.
///
/// ```example
/// #let g = graph.build({
///   graph.node(<a>, pos: graph.pos(x: -1, y: 0.6))
///   graph.node(<b>, pos: graph.pos(x: -1, y: -0.6))
///   graph.node(<c>, pos: graph.pos(x: 1, y: 0.6))
///   graph.node(<d>, pos: graph.pos(x: 1, y: -0.6))
///   graph.edge(<top>, graph.source(<a>), graph.sink(<c>))
///   graph.edge(<bot>, graph.source(<b>), graph.sink(<d>))
/// })
/// #draw(layout(g, steps: 0, epochs: 0), padding: 0.8, draw-after: (sg, _) => {
///   overlays.cut-through(sg, (<bot>, <top>))
/// })
/// ```
/// -> content
#let cut-through(
  /// Solved graph object passed to `draw-after`. -> dictionary
  solved-graph,
  /// Ordered array of edge labels, string names, or numeric IDs crossed by the cut. -> array
  edges,
  /// Cut curve and pennant paint. -> color
  color: rgb("#dc2626"),
  /// Optional CeTZ dash pattern, or `none` for solid. -> none | string | array
  dash: "dashed",
  /// Cut stroke thickness. -> length
  thickness: 1.05pt,
  /// Extension past the first and last crossed edge in canvas units. -> int | float
  overhang: 0.72,
  /// Where the cut begins. With `"bottom"` the puncture sits at the bottom,
  /// and with `"top"` it sits at the top. Use the same `root` for `draw-annulus`. -> string
  root: "bottom",
  /// How to visit the edges. With `"auto"` the cut sweeps monotonically from
  /// `root`. With `"given"` it visits the edges in the order you supplied. -> string
  order: "auto",
  /// Use `1` to point right relative to the cut and `-1` to point left.
  /// With `auto` the flag follows `root` so it points from left to right. -> auto | int
  side: auto,
  /// Whether to draw a crossing pennant flag at the end of the cut. -> bool
  flag: true,
  /// Scale multiplier for the pennant flag. -> int | float
  flag-scale: 0.88,
  /// Whether to draw an oriented puncture at the start of the cut. -> bool
  show-puncture: true,
  /// Puncture paint; defaults to `color`. -> auto | color
  puncture-color: auto,
  /// Physical puncture radius. -> length | int | float
  puncture-radius: 3.6pt,
  /// Puncture orientation (`"in"` or `"out"`); `auto` syncs with `side`. -> auto | string
  orientation: auto,
  /// Reverse the traversal direction along `edges`. -> bool
  reverse: false,
) = _impl.cut-through(
  solved-graph,
  edges,
  color: color,
  dash: dash,
  thickness: thickness,
  overhang: overhang,
  root: root,
  order: order,
  side: side,
  flag: flag,
  flag-scale: flag-scale,
  show-puncture: show-puncture,
  puncture-color: puncture-color,
  puncture-radius: puncture-radius,
  orientation: orientation,
  reverse: reverse,
)

/// Draws one Kurvst path underneath one or more others.
///
/// Pass a single path dictionary or an array of paths as `over`. At every
/// transverse intersection Linnest trims a length of arc from `under`.
/// The gap is transparent, so even a colored background shows through.
///
/// ```example
/// #import "@preview/cetz:0.5.1" as cetz
/// #cetz.canvas(length: 8mm, {
///   let u = curve.line((-0.8, -0.4), (0.8, 0.4))
///   let o = curve.line((-0.8, 0.4), (0.8, -0.4))
///   overlays.under-path(u, o, gap: 0.45, stroke: black + 1pt)
///   curve.to-cetz(o, stroke: black + 1pt)
/// })
/// ```
/// -> content
#let under-path(
  /// Kurvst path passing underneath. -> dictionary
  under,
  /// Kurvst path or array of paths passing over `under`. -> dictionary | array
  over,
  /// Total trimmed arc-length gap centered on each intersection. -> int | float
  gap: 0.24,
  /// Kurvst intersection/trimming accuracy. -> float
  accuracy: 0.001,
  /// Additional CeTZ style arguments forwarded to `curve.to-cetz`. -> any
  ..style,
) = _impl.under-path(under, over, gap: gap, accuracy: accuracy, ..style)

/// Returns a rounded polygon enclosing the points in `pts`.
///
/// The boundary runs counterclockwise around the Minkowski sum of the 2D
/// convex hull and a disc of radius `radius`. Give the resulting `(x, y)`
/// points to `cetz.draw.line` with `close: true`.
///
/// ```example
/// #overlays.rounded-hull(((0, 0), (2, 0), (1, 2), (1, 0.5)), 0.4, steps: 4).len()
/// ```
/// -> array
#let rounded-hull(
  /// Array of `(x, y)` or `(x: ..., y: ...)` points. -> array
  pts,
  /// Padding disc radius in canvas units. -> int | float
  radius,
  /// Angular subdivisions per rounded corner. -> int
  steps: 10,
) = _impl.rounded-hull(pts, radius, steps: steps)

/// Draws a rounded background around a group of vertices.
///
/// In `draw(..., draw-after: (g, bounds) => ...)`, choose the vertices by
/// Typst label (`<a>`), string name (`"a"`), or numeric node ID. The hull
/// follows their solved positions.
///
/// -> content
#let vertex-hull(
  /// Solved graph object passed to `draw-after`. -> dictionary
  solved-graph,
  /// Array of vertex labels, string names, or node IDs to enclose. -> array
  names,
  /// Hull padding radius in canvas units. -> int | float
  radius: 0.6,
  /// Hull stroke and tint paint. -> color
  color: rgb("#475569"),
  /// Fill transparency passed to `color.transparentize`, or `none` for no fill. -> ratio | none
  fill-alpha: 90%,
  /// Hull dash pattern, or `none` for solid. -> none | string | array
  dash: "dotted",
  /// Hull stroke thickness. -> length
  thickness: 0.85pt,
  /// Angular subdivisions per rounded corner. -> int
  steps: 10,
  /// CeTZ layer on which to draw the hull. -> int
  layer: -1,
) = _impl.vertex-hull(
  solved-graph,
  names,
  radius: radius,
  color: color,
  fill-alpha: fill-alpha,
  dash: dash,
  thickness: thickness,
  steps: steps,
  layer: layer,
)

/// Draws the two vertical copies of a periodic seam.
///
/// Use this on the `left` and `right` boundaries of a strip made with
/// `graph.cut(...)` or `graph.cut-edges(...)`. You can add a crossing flag
/// to each line.
///
/// -> content
#let seam-cuts(
  /// Solved cut graph passed to `draw-after`. -> dictionary
  solved-graph,
  /// Bounds record passed to `draw-after`. -> dictionary
  bounds,
  /// Seam line and flag paint. -> color
  color: rgb("#2563eb"),
  /// Line stroke thickness. -> length
  thickness: 0.9pt,
  /// Vertical extension beyond `bounds.top`/`bounds.bottom` when `height: auto`. -> int | float
  pad-y: 0.9,
  /// Explicit total seam height centered on boundary endpoints, or `auto`. -> auto | int | float
  height: auto,
  /// With `"bottom"` the flags sit at the top. With `"top"` they sit at the
  /// bottom. Use the same `root` for `draw-annulus`. -> string
  root: "bottom",
  /// Whether to draw crossing pennant flags at the exit end of each seam. -> bool
  flags: true,
  /// Use `1` for the right-hand side or `-1` for the left. With `auto` the
  /// flags follow `root` so they point right. -> auto | int
  flag-side: auto,
  /// Flag scale multiplier. -> int | float
  flag-scale: 0.78,
  /// Which boundary sides to decorate. -> array
  sides: ("left", "right"),
) = _impl.seam-cuts(
  solved-graph,
  bounds,
  color: color,
  thickness: thickness,
  pad-y: pad-y,
  height: height,
  root: root,
  flags: flags,
  flag-side: flag-side,
  flag-scale: flag-scale,
  sides: sides,
)

/// Draws a shaded, rounded box behind each group of boundary endpoints.
///
/// For a strip from `graph.cut(...)` or `graph.cut-edges(...)`, give the
/// group key in one of the following places.
///
/// - `boundary.data.crossings.at(boundary.crossing).group` for one crossing.
/// - `boundary.data.group` for the boundary.
/// - `data.group` together with `data.side` on a dangling edge.
///
/// -> content
#let endpoint-clusters(
  /// Solved cut graph passed to `draw-after`. -> dictionary
  solved-graph,
  /// Dictionary mapping group keys (e.g. `"p1"`, `"p2"`) to fill colors. -> dictionary
  fills: (:),
  /// Horizontal box padding in canvas units. -> int | float
  pad-x: 0.5,
  /// Vertical box padding in canvas units. -> int | float
  pad-y: 0.42,
  /// Corner radius in canvas units. -> int | float
  radius: 0.25,
  /// CeTZ layer on which to draw the cluster boxes. -> int
  layer: -1,
) = _impl.endpoint-clusters(
  solved-graph,
  fills: fills,
  pad-x: pad-x,
  pad-y: pad-y,
  radius: radius,
  layer: layer,
)

/// Builds a coordinate map `(x, y) => (x', y')` from a periodic strip to
/// a punctured annulus centered at `(0, 0)`.
///
/// - The horizontal coordinate runs from `bounds.left` to `bounds.right`.
///   It maps linearly to angle starting at `seam-angle`, so both ends
///   meet along the same ray.
/// - The transverse coordinate runs from `bounds.bottom` to `bounds.top`
///   and maps to a radius in `[r-in, r-out]`.
///
/// ```example
/// #let m = overlays.annulus-map((left: -1, right: 1, bottom: -1, top: 1), r-in: 1.0, r-out: 2.0)
/// #m((-1, 1)).len()
/// ```
/// -> function
#let annulus-map(
  /// Strip coordinate bounds `(left:, right:, bottom:, top:)`. -> dictionary
  bounds,
  /// Inner radius at the `root` side of the strip. -> int | float
  r-in: 1.0,
  /// Outer radius at the opposite side of the strip. -> int | float
  r-out: 2.6,
  /// Angle of the glued periodic seam ray. -> angle
  seam-angle: 90deg,
  /// Which edge of the strip shrinks to the inner puncture (`"bottom"` or `"top"`). -> string
  root: "bottom",
  /// How to sweep around the ring.
  ///
  /// - `-1` goes clockwise ($times.o$).
  /// - `1` goes counterclockwise ($dot.o$).
  /// - `auto` preserves orientation by using `-1` for `"bottom"` and `1` for `"top"`. -> auto | int
  direction: auto,
  /// Shorthand for `radial-scale: "conformal"`. -> bool
  conformal: false,
  /// How to space the rings. Choose `"linear"`, `"area"` for bands of
  /// equal area, or `"conformal"`. -> auto | string
  radial-scale: auto,
  /// Exponent in `v^radial-warp` for the normalized transverse coordinate.
  /// Use a value below `1` to expand the inner band. -> int | float
  radial-warp: 1.0,
) = _impl.annulus-map(
  bounds,
  r-in: r-in,
  r-out: r-out,
  seam-angle: seam-angle,
  root: root,
  direction: direction,
  conformal: conformal,
  radial-scale: radial-scale,
  radial-warp: radial-warp,
)

/// Wraps a laid-out periodic strip around a punctured annulus.
///
/// The map transforms node and edge positions and each half-edge's
/// `route-points`. The result is a dictionary with two entries.
///
/// - `graph` is a native Linnest graph. Give it to `linnest.draw(...)`
///   to keep WebAssembly label placement, momentum arrows, `pattern-fit`
///   coils, and `crossing-under` gaps.
/// - `info` supplies `map`, `seam-angle`, `root`, `direction`, `r-in`,
///   `r-out`, and `puncture-radius` for `overlays.annulus-cut`.
///
/// -> dictionary
#let to-annulus(
  /// Solved periodic cut graph returned by `layout(...)`. -> dictionary
  solved-graph,
  /// Inner radius of the annulus in graph units. -> int | float
  r-in: 1.0,
  /// Outer radius of the annulus in graph units. -> int | float
  r-out: 2.6,
  /// Where the two sides meet. With `auto` the seam sits at `-90deg`
  /// in canonical mode and `90deg` otherwise. -> auto | angle
  seam-angle: auto,
  /// Which edge of the strip shrinks to the inner puncture (`"bottom"`, `"top"`, `"auto"`, or `auto`). -> auto | string
  root: auto,
  /// Use the canonical initial-state cut at the bottom (`-90deg`) with
  /// an inward puncture ($times.o$, clockwise) and automatic vertical flipping. -> bool
  canonical: false,
  /// Use `-1` for clockwise or `1` for counterclockwise.
  /// With `auto` the direction follows `canonical` and `root`. -> auto | int
  direction: auto,
  /// Shorthand for `radial-scale: "conformal"`. -> bool
  conformal: false,
  /// Radial scaling law (`"linear"`, `"area"`, or `"conformal"`). -> auto | string
  radial-scale: auto,
  /// Power exponent applied to normalized transverse coordinate `v^radial-warp`. -> int | float
  radial-warp: 1.0,
  /// Proportional horizontal stretch factor applied to external / seam-margin legs before wrapping. -> int | float
  external-stretch: 2.0,
  /// Tangent constraint for dangling seam legs (`"horizontal"` or `"straight"`). -> string
  dangling-tangent: "horizontal",
  /// Curve sampling density used to generate per-half-edge `route-points`. -> int
  samples: 18,
  /// Physical puncture radius stored in `info` for `overlays.annulus-cut`. -> length | int | float
  puncture-radius: 3.6pt,
) = _impl.to-annulus(
  solved-graph,
  r-in: r-in,
  r-out: r-out,
  seam-angle: seam-angle,
  root: root,
  canonical: canonical,
  direction: direction,
  conformal: conformal,
  radial-scale: radial-scale,
  radial-warp: radial-warp,
  external-stretch: external-stretch,
  dangling-tangent: dangling-tangent,
  samples: samples,
  puncture-radius: puncture-radius,
)

/// Draws a periodic strip as an annulus with one rooted seam ray.
///
/// Start with a laid-out graph from `graph.cut` or `graph.cut-edges`.
/// `overlays.to-annulus` brings the left and right seams together, and
/// `linnest.draw` renders the result.
///
/// The central hole, seam ray, and `cuts` automatically go into `label-avoid`.
/// This lets the WebAssembly optimizer place particle and momentum labels
/// clear of the overlays.
///
/// ```example
/// #let g = graph.build({
///   graph.node(<a>, pos: graph.pos(x: -1, y: 0.7))
///   graph.node(<b>, pos: graph.pos(x: -1, y: -0.7))
///   graph.node(<c>, pos: graph.pos(x: 1, y: 0.7))
///   graph.node(<d>, pos: graph.pos(x: 1, y: -0.7))
///   graph.edge(<t>, graph.source(<a>), graph.sink(<c>))
///   graph.edge(<b>, graph.source(<b>), graph.sink(<d>))
///   graph.edge(<l>, graph.source(<a>), graph.sink(<b>))
///   graph.edge(<r>, graph.source(<c>), graph.sink(<d>))
///   graph.edge(<p1>, graph.source(<c>), graph.sink(<a>))
///   graph.edge(<p2>, graph.source(<d>), graph.sink(<b>))
/// })
/// #let cut-g = graph.cut-edges(g, (p1: (group: "p1", y: 0.7), p2: (group: "p2", y: -0.7)), x: (left: -2.2, right: 2.2))
/// #overlays.draw-annulus(layout(cut-g, steps: 0, epochs: 0), unit: 7mm, show-grid: true)
/// ```
/// -> content
#let draw-annulus(
  /// Solved periodic cut graph returned by `layout(graph.cut-edges(...))`. -> dictionary
  solved-graph,
  /// Inner radius of the annulus in canvas units. -> int | float
  r-in: 1.0,
  /// Outer radius of the annulus in canvas units. -> int | float
  r-out: 2.6,
  /// Angle of the glued seam ray. With `auto` you get `-90deg` in
  /// canonical mode and `90deg` otherwise. -> auto | angle
  seam-angle: auto,
  /// The side that becomes the inner puncture. Choose `"bottom"`, `"top"`,
  /// `"auto"`, or `auto`. The last follows `canonical`. -> auto | string
  root: auto,
  /// Whether to use the canonical forward-scattering view. It places the
  /// initial-state ray at the bottom (`-90deg`) with an inward puncture
  /// ($times.o$, clockwise). With `root: "auto"` the strip flips vertically
  /// when needed to put the core on top. -> bool
  canonical: false,
  /// How to sweep around the ring.
  ///
  /// - `-1` goes clockwise ($times.o$).
  /// - `1` goes counterclockwise ($dot.o$).
  /// - `auto` uses `-1` in canonical mode and preserves orientation otherwise. -> auto | int
  direction: auto,
  /// Shorthand for `radial-scale: "conformal"`. -> bool
  conformal: false,
  /// How to space the rings. Use `"linear"`, `"area"` for bands of equal
  /// area, or `"conformal"`. -> auto | string
  radial-scale: auto,
  /// Exponent in `v^radial-warp` for the normalized transverse coordinate.
  /// Values below `1` expand the inner band. -> int | float
  radial-warp: 1.0,
  /// How far to stretch the external legs at the seam horizontally before
  /// wrapping. Values above `1` widen the arc around the seam ray. -> int | float
  external-stretch: 2.0,
  /// How dangling legs approach the seam. With `"horizontal"` the join
  /// across the ray is $C^1$ smooth. With `"straight"` the segments in the
  /// strip are straight. -> string
  dangling-tangent: "horizontal",
  /// CeTZ canvas length unit. -> int | float | length
  unit: 8mm,
  /// CeTZ canvas padding. -> int | float | array | dictionary
  padding: 0.5,
  /// Curve sampling resolution per edge before Hobby spline refitting. -> int
  samples: 18,
  /// Optional edge-style callback, dictionary, or layer array. -> auto | function | dictionary | array
  edge-style: auto,
  /// Optional source-style callback, dictionary, or layer array. -> auto | function | dictionary | array
  source-style: auto,
  /// Optional sink-style callback, dictionary, or layer array. -> auto | function | dictionary | array
  sink-style: auto,
  /// Fallback edge stroke when no style callback is supplied. -> stroke
  edge-stroke: rgb("#18181b") + 0.95pt,
  /// Optional edge label content or callback `(edge) => content`. -> none | content | function
  edge-label: none,
  /// Extra style arguments forwarded to `cetz.draw.content` for edge labels. -> dictionary
  edge-label-style: (:),
  /// Internal vertex circle radius in canvas units; `auto` fits each vertex
  /// label, as in `draw`. -> auto | int | float
  node-radius: 0.16,
  /// Default internal vertex fill. -> color | none
  node-fill: white,
  /// Default internal vertex stroke. -> stroke | none
  node-stroke: rgb("#18181b") + 0.95pt,
  /// Optional per-node style dictionary or callback `(node) => (radius:, fill:, stroke:)`. -> none | dictionary | function
  node-style: none,
  /// Optional node label content or callback `(node) => content`. -> none | content | function
  node-label: none,
  /// Extra style arguments forwarded to `cetz.draw.content` for node labels. -> dictionary
  node-label-style: (:),
  /// Color of the central puncture and glued seam ray. -> color
  seam-color: rgb("#2563eb"),
  /// Seam ray stroke thickness. -> length
  seam-thickness: 1.0pt,
  /// Radial extension of the seam ray beyond `r-out`. -> int | float
  seam-pad: 0.45,
  /// Whether to draw the glued seam ray. -> bool
  show-seam: true,
  /// Whether to draw the central puncture mark at `(0, 0)`. -> bool
  show-puncture: true,
  /// Whether to draw the oriented crossing flag at the outer end of the seam ray. -> bool
  show-flag: true,
  /// Scale multiplier for the seam pennant flag. -> int | float
  flag-scale: 0.85,
  /// Physical puncture radius. -> length | int | float
  puncture-radius: 3.6pt,
  /// Dictionary mapping boundary group keys to fill colors straddling the seam. -> dictionary
  cluster-fills: (:),
  /// Radius of shaded seam cluster badges in canvas units. -> int | float
  cluster-radius: 0.28,
  /// Draw a faint polar grid showing the image of the flat strip grid. -> bool
  show-grid: false,
  /// Number of concentric reference rings when `show-grid: true`. -> int
  grid-rings: 3,
  /// Number of radial spokes when `show-grid: true`. -> int
  grid-spokes: 4,
  /// Stroke for the optional polar reference grid. -> stroke
  grid-stroke: 0.35pt + rgb("#e4e4e7"),
  /// Final-state cuts from the shared central puncture. For each cut, give
  /// an edge array or a dictionary `(edges:, color:, dash:, overhang:, ...)`. -> array
  cuts: (),
  /// Optional override for `linnest.draw`'s `label-collision-padding`. -> auto | int | float
  label-collision-padding: auto,
  /// Forwarded to `linnest.draw(debug-label-collisions: ...)` to visualize label collision boxes. -> bool
  debug-label-collisions: false,
  /// A callback to add your own drawing after the graph. It receives
  /// `(graph:, annulus-graph:, map:, nodes:, bounds:, seam-angle:, root:,
  /// direction:, r-in:, r-out:, puncture-radius:, drawn-bounds:)`. Here
  /// `bounds` belongs to the flat strip and `drawn-bounds` to the rendered
  /// annulus, as `linnest.draw` passes to its `draw-after`. An array of CeTZ
  /// elements is drawn as is. -> none | array | function
  draw-after: none,
  /// Further named `linnest.draw` options, such as `show-half-edge-ids`,
  /// `half-edge-label-style`, `identity-targets`, `subgraph`,
  /// `subgraph-edge-underlay`, or `title`. A `label-avoid` value is avoided
  /// together with the seam, puncture, flag, and declarative cuts.
  /// -> arguments
  ..draw-options,
) = _impl.draw-annulus(
  solved-graph,
  r-in: r-in,
  r-out: r-out,
  seam-angle: seam-angle,
  root: root,
  canonical: canonical,
  direction: direction,
  conformal: conformal,
  radial-scale: radial-scale,
  radial-warp: radial-warp,
  external-stretch: external-stretch,
  dangling-tangent: dangling-tangent,
  unit: unit,
  padding: padding,
  samples: samples,
  edge-style: edge-style,
  source-style: source-style,
  sink-style: sink-style,
  edge-stroke: edge-stroke,
  edge-label: edge-label,
  edge-label-style: edge-label-style,
  node-radius: node-radius,
  node-fill: node-fill,
  node-stroke: node-stroke,
  node-style: node-style,
  node-label: node-label,
  node-label-style: node-label-style,
  seam-color: seam-color,
  seam-thickness: seam-thickness,
  seam-pad: seam-pad,
  show-seam: show-seam,
  show-puncture: show-puncture,
  show-flag: show-flag,
  flag-scale: flag-scale,
  puncture-radius: puncture-radius,
  cluster-fills: cluster-fills,
  cluster-radius: cluster-radius,
  show-grid: show-grid,
  grid-rings: grid-rings,
  grid-spokes: grid-spokes,
  grid-stroke: grid-stroke,
  cuts: cuts,
  label-collision-padding: label-collision-padding,
  debug-label-collisions: debug-label-collisions,
  draw-after: draw-after,
  ..draw-options,
)

/// Draws a final-state cut from the shared puncture through `edges`.
///
/// The ray ends beyond `r-out` with an oriented pennant. You can add it
/// to `overlays.draw-annulus` in either of two ways.
///
/// - List it in `draw-annulus(..., cuts: ((edges: ..., color: ...),))`.
/// - Call `draw-annulus(..., draw-after: info => overlays.annulus-cut(info, edges))`.
///
/// -> content
#let annulus-cut(
  /// Context dictionary passed by `draw-annulus` to `draw-after`. -> dictionary
  info,
  /// Edge labels, string names, or numeric IDs crossed by the final-state cut. -> array
  edges,
  /// Cut curve and pennant paint. -> color
  color: rgb("#dc2626"),
  /// Optional CeTZ dash pattern, or `none` for solid. -> none | string | array
  dash: "dashed",
  /// Cut stroke thickness. -> length
  thickness: 1.05pt,
  /// Radial extension outside `info.r-out` in canvas units. -> int | float
  overhang: 0.72,
  /// Use `"auto"` to sweep outward from `info.root` or `"given"` to
  /// keep the order of `edges`. -> string
  order: "auto",
  /// Flag side (`1` right-hand, `-1` left-hand); `auto` matches `info.direction`. -> auto | int
  side: auto,
  /// Whether to draw the crossing pennant flag at the outer tip. -> bool
  flag: true,
  /// Scale multiplier for the pennant flag. -> int | float
  flag-scale: 0.88,
  /// Puncture rim trim radius; `auto` inherits `info.puncture-radius`. -> auto | length | int | float
  puncture-radius: auto,
) = _impl.annulus-cut(
  info,
  edges,
  color: color,
  dash: dash,
  thickness: thickness,
  overhang: overhang,
  order: order,
  side: side,
  flag: flag,
  flag-scale: flag-scale,
  puncture-radius: puncture-radius,
)

/// Builds source and sink styles that leave a gap across each cut edge.
///
/// With `gap: 0.40` and `endpoint: "none"` you see a pair of half-edges
/// `{h, iota(h)}` separated by empty space. Solid strokes end in butt caps.
/// You can add endpoint marks or a dotted link across the gap.
///
/// If you pass a style bundle such as the result of `physics.style(...)`,
/// the wrapper keeps other keys such as `edge-label` and `edge-label-style`.
/// Spread the result directly into
/// `graph.style(g, ..overlays.cut-edge-style(phys, cut-ids))`.
///
/// To include dangling initial-state legs, set `initial-state: true` or
/// supply `seam-color`.
///
/// - On an open strip, `open-gap: 0.0` takes the legs right up to the seam
///   without leaving a bridge.
/// - On an annulus from `overlays.to-annulus` or `overlays.draw-annulus`,
///   each half stops `gap / 2` short of the seam ray.
///
/// -> dictionary
#let cut-edge-style(
  /// A bundle with `source-style` and `sink-style`, or one edge style
  /// given as a dictionary or callback. -> dictionary | function
  style,
  /// Edge labels, string names, or numeric IDs crossed by the final-state cut. -> array
  cut-edges,
  /// Final-state cut endpoint paint (used when `endpoint` is not `"none"`). -> color
  color: rgb("#dc2626"),
  /// Also apply half-edge cut styling to dangling initial-state / seam half-edges. -> bool
  initial-state: false,
  /// Endpoint paint for initial-state / seam half-edges (`auto` uses `rgb("#2563eb")` when `initial-state: true`). -> auto | color
  seam-color: auto,
  /// Total arc-length split gap centered on paired cut edges and glued annulus seams (`gap / 2` per half-edge). -> int | float
  gap: 0.40,
  /// How wide to make a break in a dashed or dotted stroke.
  ///
  /// - `auto` uses `max(gap, 0.78)` so the break stands out from the dashes.
  /// - `none` keeps `gap`.
  /// - A number sets the gap directly. -> auto | none | int | float
  dashed-gap: auto,
  /// Split trim applied to open (non-glued) dangling seam half-edges (`0.0` runs flush into the seam wall). -> int | float
  open-gap: 0.0,
  /// Marks on paired cuts and glued seams. Choose `"none"`, `"hairline"`,
  /// `"bar"`, `"slash"`, `"diamond"`, `"diamond-solid"`, or `"bead"`.
  /// You can also supply your own CeTZ mark dictionary. -> none | string | dictionary
  endpoint: "none",
  /// Endpoint glyph preset for open (non-glued) seams (`auto` uses `"none"`). -> auto | none | string | dictionary
  open-endpoint: auto,
  /// Whether to draw a faint dotted pairing link across paired / glued split gaps. -> bool
  show-bridge: false,
  /// Whether to draw a dotted stub across `open-gap` on open seams. -> bool
  show-open-bridge: false,
  /// Dotted pairing link paint. -> color
  bridge-color: luma(165),
  /// Fill paint for hollow endpoint presets (`"bead"`, `"diamond"`). -> color | none
  bead-fill: white,
  /// Stroke override for endpoint glyphs; `auto` derives from `color` / `seam-color`. -> auto | stroke | none
  bead-stroke: auto,
  /// CeTZ mark scale used by `endpoint: "bead"`. -> int | float
  bead-scale: 0.56,
) = _impl.cut-edge-style(
  style,
  cut-edges,
  color: color,
  initial-state: initial-state,
  seam-color: seam-color,
  gap: gap,
  dashed-gap: dashed-gap,
  open-gap: open-gap,
  endpoint: endpoint,
  open-endpoint: open-endpoint,
  show-bridge: show-bridge,
  show-open-bridge: show-open-bridge,
  bridge-color: bridge-color,
  bead-fill: bead-fill,
  bead-stroke: bead-stroke,
  bead-scale: bead-scale,
)

/// Marks the free end of every dangling half-edge in a standalone graph.
///
/// This wraps `source-style` and `sink-style`. By default you get a fine
/// perpendicular tick (`endpoint: "hairline"`). You can trim each end with
/// `gap` and add a dotted link.
///
/// -> dictionary
#let half-edge-style(
  /// A bundle with `source-style` and `sink-style`, or one edge style
  /// given as a dictionary or callback. -> dictionary | function
  style,
  /// Endpoint mark paint. -> color
  color: rgb("#18181b"),
  /// How much space to leave at the tip. Each open end loses `gap / 2`.
  /// With `0` the mark sits right at the tip. -> int | float
  gap: 0.0,
  /// A CeTZ mark dictionary or a preset. Choose `"hairline"`, `"none"`,
  /// `"bar"`, `"slash"`, `"diamond"`, `"diamond-solid"`, or `"bead"`. -> none | string | dictionary
  endpoint: "hairline",
  /// Whether to draw a faint dotted link across the trimmed tip (`gap / 2`). -> bool
  show-bridge: false,
  /// Dotted link paint. -> color
  bridge-color: luma(165),
  /// Fill paint for hollow endpoint presets (`"bead"`, `"diamond"`). -> color | none
  bead-fill: white,
  /// Stroke override for endpoint glyphs; `auto` derives from `color`. -> auto | stroke | none
  bead-stroke: auto,
  /// CeTZ mark scale used by `endpoint: "bead"`. -> int | float
  bead-scale: 0.54,
) = _impl.half-edge-style(
  style,
  color: color,
  gap: gap,
  endpoint: endpoint,
  show-bridge: show-bridge,
  bridge-color: bridge-color,
  bead-fill: bead-fill,
  bead-stroke: bead-stroke,
  bead-scale: bead-scale,
)
