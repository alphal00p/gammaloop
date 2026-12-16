// Scale-invariant topological, cut, and boundary overlay primitives for CeTZ
// canvases and `draw(..., draw-after: ...)` callbacks.
//
// Public contracts live here; geometry helpers live in `impl/overlays.typ`.

#import "impl/overlays.typ" as _impl

/// Draw a scale-invariant puncture mark ($\otimes$) in physical typographic
/// units (`pt`), independent of the canvas coordinate `unit`.
///
/// ```example
/// #import "@preview/cetz:0.5.1" as cetz
/// #cetz.canvas(length: 8mm, {
///   overlays.puncture(0, 0, color: rgb("#dc2626"))
/// })
/// ```
/// -> content
#let puncture(
  /// Horizontal coordinate in canvas units. -> int | float
  x,
  /// Vertical coordinate in canvas units. -> int | float
  y,
  /// Physical radius of the puncture circle. -> length
  radius: 3.6pt,
  /// Stroke paint for the circle and cross. -> color
  color: rgb("#dc2626"),
  /// Background fill inside the puncture circle. -> color | none
  fill: white,
  /// Stroke thickness. -> length
  thickness: 1.0pt,
) = _impl.puncture(
  x,
  y,
  radius: radius,
  color: color,
  fill: fill,
  thickness: thickness,
)

/// Draw a scale-invariant geometric triangle pennant flag at `tip` oriented
/// along travel direction `dir`. With `side: 1`, the pennant flies toward the
/// right-hand normal `(dy, -dx)`, marking the $+1$ crossing direction.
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
  /// Normal orientation: `1` flies to the right-hand normal, `-1` to the left. -> int
  side: 1,
  /// Uniform scale factor applied to `hoist` and `fly`. -> int | float
  scale: 1.0,
  /// Physical height of the triangle base along the mast. -> length
  hoist: 4.2pt,
  /// Physical extent of the pennant tip perpendicular to the mast. -> length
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

/// Draw a rooted oriented cut ray anchored at puncture `(x, y)` with a
/// scale-invariant triangle pennant indicating the $+1$ crossing side.
///
/// ```example
/// #import "@preview/cetz:0.5.1" as cetz
/// #cetz.canvas(length: 8mm, {
///   overlays.rooted-cut-ray(0, 0, angle: 0deg, length: 1.6, color: rgb("#dc2626"))
/// })
/// ```
/// -> content
#let rooted-cut-ray(
  /// Puncture x-coordinate in canvas units. -> int | float
  x,
  /// Puncture y-coordinate in canvas units. -> int | float
  y,
  /// Ray departure angle. -> angle
  angle: 90deg,
  /// Ray length in canvas units outside the puncture rim. -> int | float
  length: 1.5,
  /// Ray and pennant paint. -> color
  color: rgb("#dc2626"),
  /// Puncture paint; defaults to `color`. -> auto | color
  puncture-color: auto,
  /// Optional CeTZ dash pattern for shifted or auxiliary rays. -> none | string | array
  dash: none,
  /// Ray stroke thickness. -> length
  thickness: 1.05pt,
  /// Flag normal orientation (`1` right-hand, `-1` left-hand). -> int
  side: 1,
  /// Scale multiplier for the pennant flag. -> int | float
  flag-scale: 1.0,
  /// Physical puncture radius. -> length
  puncture-radius: 3.6pt,
  /// Set `false` when drawing multiple rays sharing one puncture. -> bool
  show-puncture: true,
) = _impl.rooted-cut-ray(
  x,
  y,
  angle: angle,
  length: length,
  color: color,
  puncture-color: puncture-color,
  dash: dash,
  thickness: thickness,
  side: side,
  flag-scale: flag-scale,
  puncture-radius: puncture-radius,
  show-puncture: show-puncture,
)

/// Draw a Kurvst path `under` with true transparent arc-length gaps trimmed
/// around every transverse intersection with `over` (no opaque white masks).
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
  /// Kurvst path passing over `under`. -> dictionary
  over,
  /// Total trimmed arc-length gap centered on each intersection. -> int | float
  gap: 0.24,
  /// Kurvst intersection/trimming accuracy. -> float
  accuracy: 0.001,
  /// Additional CeTZ style arguments forwarded to `curve.to-cetz`. -> any
  ..style,
) = _impl.under-path(under, over, gap: gap, accuracy: accuracy, ..style)

/// Compute the Minkowski sum of the convex hull of `pts` with a disc of
/// `radius`, returned as a closed counter-clockwise array of `(x, y)` points.
///
/// ```example
/// #overlays.rounded-hull(((0, 0), (1, 0)), 0.4, steps: 4).len()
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

/// Draw a rounded background hull enclosing a subset `names` of solved vertices
/// inside a `draw(..., draw-after: (g, bounds) => ...)` callback.
///
/// -> content
#let vertex-hull(
  /// Solved graph object passed to `draw-after`. -> dictionary
  solved-graph,
  /// Array of vertex names or node IDs to enclose. -> array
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
  layer: layer,
)

/// Draw vertical periodic seam-cut lines (with optional crossing flags) at the
/// `left` and `right` boundaries of a `graph.cut(...)` diagram.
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
  /// Whether to draw crossing pennant flags at the top of each seam. -> bool
  flags: true,
  /// Flag side (`1` points right, `-1` points left). -> int
  flag-side: 1,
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
  flags: flags,
  flag-side: flag-side,
  flag-scale: flag-scale,
  sides: sides,
)

/// Draw shaded rounded boxes behind grouped boundary endpoints of a
/// `graph.cut(...)` diagram (grouping via `crossing.group` or edge `data.group`).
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
