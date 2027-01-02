// Scale-invariant topological, cut, counterterm, and strip-to-annulus overlay
// primitives for CeTZ canvases and `draw(..., draw-after: ...)` callbacks.
//
// Public contracts live here; geometry helpers live in `impl/overlays.typ`.

#import "impl/overlays.typ" as _impl

/// Draws an oriented puncture at a point on the canvas.
///
/// The radius is a physical length independent of the canvas `unit`.
/// The right-hand rule determines positive crossing direction.
///
/// - `"in"` draws $times.o$ for a vector into the page. A clockwise crossing
///   counts as $+1$.
/// - `"out"` draws $dot.o$ for a vector out of the page. A counterclockwise
///   crossing counts as $+1$.
///
/// ```example
/// #let mark(dir) = cetz.canvas({
///   overlays.puncture((0, 0), orientation: dir, radius: 5pt,
///     color: if dir == "in" { maroon } else { navy })
/// })
/// <<<#mark("in")
/// >>>#samples.compare(("in", "out"), mark)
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
/// The cross has no enclosing circle. Its outline and fill encode the
/// renormalization scheme according to FeynKit's convention.
///
/// - `"ms-bar"` draws an open cross with white fill.
/// - `"on-shell"` fills the cross with a solid color.
/// - `"unspecified"` gives the open cross a dashed outline.
///
/// ```example
/// #let mark(scheme) = cetz.canvas({
///   overlays.counterterm((0, 0), scheme: scheme,
///     color: maroon, radius: 6pt, thickness: 1pt)
/// })
/// <<<#mark("ms-bar")
/// >>>#samples.compare(("ms-bar", "on-shell", "unspecified"), mark)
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
/// to mark the $+1$ crossing direction. Its physical size is independent
/// of the canvas scale.
///
/// ```example
/// #let flag(side) = cetz.canvas(length: 8mm, {
///   cetz.draw.line((0, 0), (0, 1.2), stroke: navy + 1pt)
///   overlays.cut-flag((0, 1.2), (0, 1), color: navy,
///     side: side, scale: 1.25, hoist: 5pt, fly: 7pt)
/// })
/// <<<#flag(1)
/// >>>#samples.compare((-1, 1), flag)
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
/// For rays sharing one puncture, set `show-puncture: false` after the
/// first ray. All rays use `puncture-radius` to start at the same rim.
/// The pennant has a fixed physical size.
///
/// ```example
/// #cetz.canvas(length: 8mm, {
///   overlays.rooted-cut-ray((0, 0), angle: 30deg,
///     length: 2.2, color: navy, dash: "dashed",
///     puncture-color: teal, orientation: "out", flag-scale: 1.2)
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

/// Draws a smooth cut through the positions of specified edges.
///
/// In a `draw-after` callback, identify the edges by Typst labels (`<e1>`),
/// strings (`"e1"`), or numeric IDs (`0`). The solved positions determine
/// the coordinates, angle, and length of the cut, including its overhang,
/// optional starting puncture, and oriented flag.
///
/// ```example
/// #let g = samples.strip
/// #let panel(root) = draw(g, unit: 1.7, draw-after: (g, _) => {
///   overlays.cut-through(g, (<bot>, <top>), root: root)
/// })
/// <<<#panel("bottom")
/// >>>#samples.compare(("bottom", "top"), panel)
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
  /// Puncture position at the `"bottom"` or `"top"` of the cut.
  /// Use the same `root` for `draw-annulus`. -> string
  root: "bottom",
  /// Traversal order. The default `"auto"` sweeps monotonically from
  /// `root`, while `"given"` preserves the supplied edge order. -> string
  order: "auto",
  /// Use `1` to point right relative to the cut and `-1` to point left.
  /// With `auto` the flag follows `root` so it points from left to right. -> auto | int
  side: auto,
  /// Whether to draw a crossing pennant flag at the end of the cut.
  ///
  /// ```illustration
  /// #let g = samples.strip
  /// #let panel(flag) = draw(g, unit: 1.7, draw-after: (g, _) => {
  ///   overlays.cut-through(g, (<bot>, <top>), flag: flag,
  ///     overhang: 1, side: 1, color: teal, puncture-radius: 4pt)
  /// })
  /// <<<#panel(true)
  /// >>>#samples.compare((false, true), panel)
  /// ```
  /// -> bool
  flag: true,
  /// Scale multiplier for the pennant flag. -> int | float
  flag-scale: 0.88,
  /// Whether to draw an oriented puncture at the start of the cut. -> bool
  show-puncture: true,
  /// Puncture paint, defaulting to `color`. -> auto | color
  puncture-color: auto,
  /// Physical puncture radius. -> length | int | float
  puncture-radius: 3.6pt,
  /// Puncture orientation (`"in"` or `"out"`). With `auto`, `side` determines the orientation. -> auto | string
  orientation: auto,
  /// Reverse the traversal direction along `edges`.
  ///
  /// ```illustration
  /// #let g = samples.strip
  /// #let panel(flip) = draw(g, unit: 1.6, draw-after: (g, _) => {
  ///   overlays.cut-through(g, (<bot>, <top>), order: "given",
  ///     reverse: flip, show-puncture: false, color: navy)
  /// })
  /// <<<#panel(false)
  /// >>>#samples.compare((false, true), panel, captions: ("given", "reversed"))
  /// ```
  /// -> bool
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
/// The `over` argument accepts a path dictionary or an array of paths.
/// At each transverse intersection, Linnest removes an arc from `under`.
/// The resulting gap is transparent against any background.
///
/// ```example
/// #let cross(gap) = cetz.canvas(length: 1cm, {
///   let u = curve.line((-1, -0.5), (1, 0.5))
///   let o = curve.line((-1, 0.5), (1, -0.5))
///   overlays.under-path(u, o, gap: gap, accuracy: 0.001, stroke: teal + 1.4pt)
///   curve.to-cetz(o, stroke: navy + 1pt)
/// })
/// <<<#cross(0.45)
/// >>>#samples.compare((0.25, 0.65), cross)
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
/// convex hull and a disc of radius `radius`. Pass the resulting `(x, y)`
/// points to `cetz.draw.line` with `close: true`.
///
/// ```example
/// #let pts = ((0, 0), (2, 0), (1, 1.5), (1, 0.5))
/// #cetz.canvas(length: 7mm, {
///   let hull = overlays.rounded-hull(pts, 0.4, steps: 8)
///   cetz.draw.line(..hull, close: true, stroke: navy, fill: aqua.lighten(85%))
///   for p in pts { cetz.draw.circle(p, radius: 0.1, fill: teal) }
/// })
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
/// In a `draw-after` callback, identify vertices by Typst label (`<a>`),
/// string name (`"a"`), or numeric node ID. The hull encloses their solved
/// positions.
///
/// ```illustration
/// #let g = samples.diamond
/// #draw(g, unit: 1.8, draw-after: (g, _) => {
///   overlays.vertex-hull(g, (<a>, <b>, <c>), radius: 0.65,
///     color: teal, fill-alpha: 80%, dash: "dashed", layer: -1)
/// })
/// ```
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
/// The lines mark the `left` and `right` boundaries of a strip produced
/// by `graph.cut(...)` or `graph.cut-edges(...)`. Each line can carry a
/// crossing flag.
///
/// ```illustration
/// #let g = samples.strip
/// #let panel(root) = draw(g, unit: 1.8, draw-after: (g, bounds) => {
///   overlays.seam-cuts(g, bounds, root: root, pad-y: 0.7,
///     color: navy, flags: true, flag-scale: 1)
/// })
/// <<<#panel("bottom")
/// >>>#samples.compare(("bottom", "top"), panel)
/// ```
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
  /// Root side. Flags appear opposite the root, at the top for `"bottom"`
  /// and the bottom for `"top"`. Use the same `root` for `draw-annulus`. -> string
  root: "bottom",
  /// Whether to draw crossing pennant flags at the exit end of each seam. -> bool
  flags: true,
  /// Use `1` for the right-hand side or `-1` for the left. With `auto` the
  /// flags follow `root` so they point right. -> auto | int
  flag-side: auto,
  /// Flag scale multiplier. -> int | float
  flag-scale: 0.78,
  /// Boundary sides on which to draw the seam.
  ///
  /// ```illustration
  /// #let g = samples.strip
  /// #draw(g, unit: 1.8, draw-after: (g, bounds) => {
  ///   overlays.seam-cuts(g, bounds, sides: ("left",),
  ///     height: 3, flag-side: 1, color: navy)
  /// })
  /// ```
  /// -> array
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
/// For a strip produced by `graph.cut(...)` or `graph.cut-edges(...)`,
/// the group key can occur in three locations.
///
/// - `boundary.data.crossings.at(boundary.crossing).group` for one crossing.
/// - `boundary.data.group` for the boundary.
/// - `data.group` together with `data.side` on a dangling edge.
///
/// Matching colors identify endpoints that coincide on the annulus.
///
/// ```illustration
/// #let g = samples.strip
/// #draw(g, unit: 2, draw-after: (g, _) => {
///   overlays.endpoint-clusters(g, pad-x: 0.35, pad-y: 0.35,
///     fills: (p: aqua.lighten(60%), q: yellow.lighten(50%)))
/// })
/// ```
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
/// For equally spaced rows in the strip, the radial scale determines the
/// spacing of the corresponding concentric circles.
///
/// ```example
/// #let bounds = (left: 0, right: 12, bottom: 0, top: 4)
/// #let panel(mode) = cetz.canvas(length: 4mm, {
///   let wrap = overlays.annulus-map(bounds, r-in: 0.5,
///     r-out: 2.8, radial-scale: mode, seam-angle: 0deg)
///   for y in range(5) {
///     let ring = range(48).map(i => wrap((i / 4, y)))
///     cetz.draw.line(..ring, close: true, stroke: navy + 0.7pt)
///   }
/// })
/// <<<#panel("conformal")
/// >>>#samples.compare(("linear", "area", "conformal"), panel)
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
  /// Strip boundary mapped to the inner radius (`"bottom"` or `"top"`). -> string
  root: "bottom",
  /// Angular direction around the annulus.
  ///
  /// - `-1` goes clockwise ($times.o$).
  /// - `1` goes counterclockwise ($dot.o$).
  /// - `auto` preserves orientation by using `-1` for `"bottom"` and `1` for `"top"`. -> auto | int
  direction: auto,
  /// Shorthand for `radial-scale: "conformal"`. -> bool
  conformal: false,
  /// Radial scaling law. Use `"linear"` for equal radial spacing,
  /// `"area"` for equal areas, or `"conformal"`. -> auto | string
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

/// Maps a positioned periodic strip to a punctured annulus.
///
/// The map transforms node and edge positions and each half-edge's
/// `route-points`. The result is a dictionary with two entries.
///
/// - `graph` is a native Linnest graph. Rendering it with `linnest.draw(...)`
///   preserves WebAssembly label placement, momentum arrows, `pattern-fit`
///   coils, and `crossing-under` gaps.
/// - `info` supplies `map`, `seam-angle`, `root`, `direction`, `r-in`,
///   `r-out`, and `puncture-radius` for `overlays.annulus-cut`.
///
/// ```illustration
/// #let g = samples.strip
/// #let wrapped = overlays.to-annulus(g, canonical: true, samples: 12)
/// #draw(wrapped.graph, unit: 5mm, node-label: none,
///   draw-after: (_, _) => overlays.annulus-cut(wrapped.info, (<bot>, <top>)))
/// ```
/// -> dictionary
#let to-annulus(
  /// Solved periodic cut graph returned by `layout(...)`. -> dictionary
  solved-graph,
  /// Inner radius of the annulus in graph units. -> int | float
  r-in: 1.0,
  /// Outer radius of the annulus in graph units. -> int | float
  r-out: 2.6,
  /// Seam angle. With `auto`, the angle is `-90deg` in canonical mode and
  /// `90deg` otherwise. -> auto | angle
  seam-angle: auto,
  /// Strip boundary mapped to the inner radius (`"bottom"`, `"top"`, `"auto"`, or `auto`). -> auto | string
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
/// The input is a positioned graph from `graph.cut` or `graph.cut-edges`.
/// The `overlays.to-annulus` transformation identifies the left and right
/// seams before `linnest.draw` renders the result.
///
/// The central hole, seam ray, and `cuts` are automatic `label-avoid`
/// obstacles for the WebAssembly optimizer during particle and momentum
/// label placement.
///
/// ```example
/// #let g = samples.strip
/// #let panel(canonical) = overlays.draw-annulus(g,
///   unit: 5mm, samples: 12, canonical: canonical, show-grid: true,
///   grid-rings: 3, grid-spokes: 8, grid-stroke: luma(210) + 0.4pt, seam-color: navy)
/// <<<#panel(true)
/// >>>#samples.compare((false, true), panel, captions: ("default", "canonical"))
/// ```
/// -> content
#let draw-annulus(
  /// Solved periodic cut graph returned by `layout(graph.cut-edges(...))`. -> dictionary
  solved-graph,
  /// Inner radius of the annulus in canvas units. -> int | float
  r-in: 1.0,
  /// Outer radius of the annulus in canvas units. -> int | float
  r-out: 2.6,
  /// Angle of the glued seam ray. With `auto`, the angle is `-90deg` in
  /// canonical mode and `90deg` otherwise.
  ///
  /// ```illustration
  /// #let g = samples.strip
  /// #let panel(angle) = overlays.draw-annulus(g, unit: 5mm,
  ///   samples: 12, seam-angle: angle, root: "top", direction: 1)
  /// <<<#panel(90deg)
  /// >>>#samples.compare((0deg, 90deg), panel)
  /// ```
  /// -> auto | angle
  seam-angle: auto,
  /// The side that becomes the inner puncture. Choose `"bottom"`, `"top"`,
  /// `"auto"`, or `auto`. The last follows `canonical`. -> auto | string
  root: auto,
  /// Whether to use the canonical forward-scattering view. It places the
  /// initial-state ray at the bottom (`-90deg`) with an inward puncture
  /// ($times.o$, clockwise). With `root: "auto"` the strip flips vertically
  /// when needed to put the core on top. -> bool
  canonical: false,
  /// Angular direction around the annulus.
  ///
  /// - `-1` goes clockwise ($times.o$).
  /// - `1` goes counterclockwise ($dot.o$).
  /// - `auto` uses `-1` in canonical mode and preserves orientation otherwise. -> auto | int
  direction: auto,
  /// Shorthand for `radial-scale: "conformal"`.
  ///
  /// ```illustration
  /// #let g = samples.strip
  /// #let panel(on) = overlays.draw-annulus(g, unit: 5mm,
  ///   samples: 12, r-in: 0.6, r-out: 2.6, conformal: on, show-grid: true)
  /// <<<#panel(true)
  /// >>>#samples.compare((false, true), panel, captions: ("linear", "conformal"))
  /// ```
  /// -> bool
  conformal: false,
  /// Radial scaling law. Use `"linear"` for equal radial spacing,
  /// `"area"` for equal areas, or `"conformal"`. -> auto | string
  radial-scale: auto,
  /// Exponent in `v^radial-warp` for the normalized transverse coordinate.
  /// Values below `1` expand the inner band.
  ///
  /// ```illustration
  /// #let g = map(samples.strip, node: (
  ///   a: (pos: pos(x: -1, y: 0.1),),
  ///   c: (pos: pos(x: 1, y: 0.1),),
  /// ))
  /// #let panel(warp) = overlays.draw-annulus(g, unit: 5mm, samples: 12,
  ///   show-grid: true, radial-warp: warp, dangling-tangent: "straight")
  /// <<<#panel(0.5)
  /// >>>#samples.compare((0.5, 2), panel)
  /// ```
  /// -> int | float
  radial-warp: 1.0,
  /// Horizontal stretch factor for external legs before the annulus
  /// transformation. Values above `1` increase the angular separation of
  /// vertices on opposite sides of the seam.
  ///
  /// ```illustration
  /// #let g = samples.strip
  /// #let panel(x) = overlays.draw-annulus(g, unit: 5mm,
  ///   external-stretch: x, canonical: true, samples: 12)
  /// <<<#panel(3)
  /// >>>#samples.compare((1, 3), panel)
  /// ```
  /// -> int | float
  external-stretch: 2.0,
  /// Tangent constraint at the seam. The `"horizontal"` setting gives
  /// a $C^1$ join across the ray, while `"straight"` gives straight
  /// segments in the strip. -> string
  dangling-tangent: "horizontal",
  /// CeTZ canvas length unit. -> int | float | length
  unit: 8mm,
  /// CeTZ canvas padding. -> int | float | array | dictionary
  padding: 0.5,
  /// Curve sampling resolution per edge before Hobby spline refitting. -> int
  samples: 18,
  /// Optional edge-style callback, dictionary, or layer array.
  ///
  /// ```illustration
  /// #let g = samples.strip
  /// #overlays.draw-annulus(g, unit: 6mm, samples: 12, padding: 0.6,
  ///   edge-style: (stroke: navy + 1pt,),
  ///   source-style: (stroke: teal + 1pt,), sink-style: (stroke: navy + 1pt,),
  ///   node-radius: 0.22, node-fill: white, node-stroke: navy,
  ///   seam-thickness: 1.4pt, seam-pad: 0.7)
  /// ```
  /// -> auto | function | dictionary | array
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
  /// Optional per-node style dictionary or callback `(node) => (radius:, fill:, stroke:)`.
  ///
  /// ```illustration
  /// #let g = samples.strip
  /// #overlays.draw-annulus(g, unit: 5mm, samples: 12,
  ///   edge-stroke: navy + 1pt, node-style: (fill: yellow, radius: 0.35),
  ///   node-label: n => str(n.name), node-label-style: (padding: 0,),
  ///   show-seam: false, show-flag: false)
  /// ```
  /// -> none | dictionary | function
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
  /// an edge array or a dictionary `(edges:, color:, dash:, overhang:, ...)`.
  ///
  /// ```illustration
  /// #let g = samples.strip
  /// #overlays.draw-annulus(g, unit: 5mm, samples: 12,
  ///   cuts: ((edges: (<bot>, <top>), color: maroon),),
  ///   seam-color: navy, cluster-radius: 0.36, cluster-fills: (p: aqua, q: yellow))
  /// ```
  /// -> array
  cuts: (),
  /// Optional override for `linnest.draw`'s `label-collision-padding`. -> auto | int | float
  label-collision-padding: auto,
  /// Forwarded to `linnest.draw(debug-label-collisions: ...)` to visualize label collision boxes.
  ///
  /// ```illustration
  /// #let g = samples.strip
  /// #overlays.draw-annulus(g, unit: 6mm, samples: 12,
  ///   edge-label: e => if e.edge.name == <top> { [$k$] },
  ///   edge-label-style: (padding: 0.12,),
  ///   debug-label-collisions: true, label-collision-padding: 0.2)
  /// ```
  /// -> bool
  debug-label-collisions: false,
  /// Callback for additional drawing after the graph. Its argument is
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
/// The ray extends beyond `r-out` and ends in an oriented pennant.
/// The `overlays.draw-annulus` function supports two ways to include it.
///
/// - List it in `draw-annulus(..., cuts: ((edges: ..., color: ...),))`.
/// - Call `draw-annulus(..., draw-after: info => overlays.annulus-cut(info, edges))`.
///
/// ```illustration
/// #let g = samples.strip
/// #overlays.draw-annulus(g, unit: 5mm, samples: 12,
///   draw-after: info => overlays.annulus-cut(info, (<bot>, <top>),
///     color: teal, flag-scale: 1.2, overhang: 1))
/// ```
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
  /// Flag side (`1` right-hand, `-1` left-hand). The default `auto` matches `info.direction`. -> auto | int
  side: auto,
  /// Whether to draw the crossing pennant flag at the outer tip. -> bool
  flag: true,
  /// Scale multiplier for the pennant flag. -> int | float
  flag-scale: 0.88,
  /// Puncture rim trim radius. The default `auto` inherits `info.puncture-radius`. -> auto | length | int | float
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
/// The default `gap: 0.40` separates the two half-edges at the cut.
/// Solid strokes end in butt caps. Optional endpoint marks or a dotted
/// link can indicate the pairing.
///
/// For a style bundle, the wrapper preserves other keys such as `edge-label`
/// and `edge-label-style`. Spread the result directly into
/// `graph.style(g, ..overlays.cut-edge-style(phys, cut-ids))`.
///
/// To include dangling initial-state legs, set `initial-state: true` or
/// supply `seam-color`.
///
/// - On an open strip, `open-gap: 0.0` extends each leg to the seam.
/// - On an annulus from `overlays.to-annulus` or `overlays.draw-annulus`,
///   each half stops `gap / 2` short of the seam ray.
///
/// ```illustration
/// #let g = samples.link-graph()
/// #let panel(mark) = draw(g, unit: 2,
///   ..overlays.cut-edge-style((stroke: navy + 1.2pt,), (<e>,),
///     gap: 0.9, endpoint: mark))
/// <<<#panel("bar")
/// >>>#samples.compare(("none", "hairline", "bar", "slash", "diamond", "diamond-solid", "bead"), panel, columns: 4)
/// ```
/// -> dictionary
#let cut-edge-style(
  /// A bundle with `source-style` and `sink-style`, or one edge style
  /// given as a dictionary or callback. -> dictionary | function
  style,
  /// Edge labels, string names, or numeric IDs crossed by the final-state cut. -> array
  cut-edges,
  /// Final-state cut endpoint paint (used when `endpoint` is not `"none"`). -> color
  color: rgb("#dc2626"),
  /// Also apply half-edge cut styling to dangling initial-state / seam half-edges.
  ///
  /// ```illustration
  /// #let g = samples.strip
  /// #draw(g, unit: 2, ..overlays.cut-edge-style((stroke: navy,), (),
  ///   initial-state: true, seam-color: teal, open-gap: 0.4,
  ///   open-endpoint: "bar", show-open-bridge: true))
  /// ```
  /// -> bool
  initial-state: false,
  /// Endpoint paint for initial-state / seam half-edges (`auto` uses `rgb("#2563eb")` when `initial-state: true`). -> auto | color
  seam-color: auto,
  /// Total arc-length split gap centered on paired cut edges and glued annulus seams (`gap / 2` per half-edge).
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let panel(gap) = draw(g, unit: 2,
  ///   ..overlays.cut-edge-style((stroke: navy + 1pt,), (<e>,),
  ///     gap: gap, endpoint: "bead", bead-fill: yellow, bead-scale: 0.6,
  ///     bead-stroke: navy + 0.6pt, show-bridge: true, bridge-color: gray))
  /// <<<#panel(0.6)
  /// >>>#samples.compare((0.6, 1.4), panel)
  /// ```
  /// -> int | float
  gap: 0.40,
  /// Gap width for dashed or dotted strokes.
  ///
  /// - `auto` uses `max(gap, 0.78)` to distinguish the cut from ordinary dashes.
  /// - `none` keeps `gap`.
  /// - A number sets the gap directly.
  ///
  /// ```illustration
  /// #let g = samples.link-graph()
  /// #let dashed = (stroke: (paint: navy, dash: "dashed", thickness: 1pt),)
  /// #let panel(gap) = draw(g, unit: 2, ..overlays.cut-edge-style(
  ///   dashed, (<e>,), dashed-gap: gap, endpoint: "bar"))
  /// <<<#panel(0.4)
  /// >>>#samples.compare((0.4, 1.4), panel)
  /// ```
  /// -> auto | none | int | float
  dashed-gap: auto,
  /// Trim on open seam half-edges. At `0.0`, each leg extends to the seam. -> int | float
  open-gap: 0.0,
  /// Marks on paired cuts and glued seams. Choose `"none"`, `"hairline"`,
  /// `"bar"`, `"slash"`, `"diamond"`, `"diamond-solid"`, or `"bead"`.
  /// A custom CeTZ mark dictionary is also valid. -> none | string | dictionary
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
  /// Endpoint stroke. With `auto`, the paint comes from `color` or `seam-color`. -> auto | stroke | none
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
/// The wrapper applies to both `source-style` and `sink-style`. The default
/// `endpoint: "hairline"` draws a perpendicular tick. The `gap` option
/// trims each end, with an optional dotted link across the trimmed part.
///
/// ```illustration
/// #let g = samples.strip
/// #let panel(mark) = draw(g, unit: 1.6,
///   ..overlays.half-edge-style((stroke: navy + 1pt,),
///     endpoint: mark, gap: 0.3, color: teal))
/// <<<#panel("bead")
/// >>>#samples.compare(("hairline", "bead"), panel)
/// ```
/// -> dictionary
#let half-edge-style(
  /// A bundle with `source-style` and `sink-style`, or one edge style
  /// given as a dictionary or callback. -> dictionary | function
  style,
  /// Endpoint mark paint. -> color
  color: rgb("#18181b"),
  /// Each open end is trimmed by `gap / 2`. At `0`, the mark lies at the
  /// original endpoint. -> int | float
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
  /// Endpoint stroke. With `auto`, the paint comes from `color`. -> auto | stroke | none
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
