// Scale-invariant topological, cut, counterterm, and strip-to-annulus overlay
// primitives for CeTZ canvases and `draw(..., draw-after: ...)` callbacks.
//
// Public contracts live here; geometry helpers live in `impl/overlays.typ`.

#import "impl/overlays.typ" as _impl

/// Draw a scale-invariant oriented puncture mark in physical typographic units
/// (`pt`), independent of the canvas coordinate `unit`.
///
/// Follows the right-hand rule: `orientation: "in"` draws $times.o$ (vector
/// into the page, clockwise $+1$ crossing) and `orientation: "out"` draws
/// $dot.o$ (vector out of the page, counter-clockwise $+1$ crossing).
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
  /// Right-hand-rule orientation: `"in"` ($times.o$, CW) or `"out"` ($dot.o$, CCW). -> string
  orientation: "in",
) = _impl.puncture(
  pos,
  radius: radius,
  color: color,
  fill: fill,
  thickness: thickness,
  orientation: orientation,
)

/// Draw a scale-invariant UV counterterm insertion mark (bold saltire $times$,
/// distinct from circular $times.o$ punctures) in physical typographic units.
///
/// Schemes follow FeynKit's renormalization display convention:
/// - `"ms-bar"`: open white-filled outline cross,
/// - `"on-shell"`: solid filled cross,
/// - `"unspecified"`: open cross with dashed outline.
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
  /// Interior fill override; `auto` uses `color` for `"on-shell"` and `white` otherwise. -> auto | color | none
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

/// Draw a rooted oriented cut ray anchored at puncture `origin` with a
/// scale-invariant triangle pennant indicating the $+1$ crossing side.
///
/// `puncture-radius` is honored even when `show-puncture: false`, so multiple
/// rays sharing one puncture start cleanly at its rim and reach matching tips.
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
  /// Physical puncture radius. -> length | int | float
  puncture-radius: 3.6pt,
  /// Puncture right-hand-rule orientation (`"in"` or `"out"`); `auto` syncs with `side`. -> auto | string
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

/// Draw a declarative cut curve threading smoothly through an ordered list of
/// solved `edges` inside a `draw(..., draw-after: (g, bounds) => ...)` callback.
///
/// Eliminates manual `(x, y, angle, length)` coordinate guessing: pass edge
/// labels (`<e1>`), string names (`"e1"`), or numeric IDs (`0`) and the cut
/// automatically threads through their solved positions with overhang, an
/// optional starting puncture, and an oriented crossing flag.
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
  /// Common root side of the cut (`"bottom"` roots punctures at the bottom, `"top"` at the top; matches `draw-annulus(root: ...)`). -> string
  root: "bottom",
  /// Edge traversal order (`"auto"` sweeps monotonically from `root`, `"given"` keeps caller order). -> string
  order: "auto",
  /// Flag normal orientation (`1` right-hand, `-1` left-hand); `auto` syncs with `root` so flags point left-to-right. -> auto | int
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

/// Draw a Kurvst path `under` with true transparent arc-length gaps trimmed
/// around every transverse intersection with `over` (no opaque white masks).
///
/// `over` may be a single Kurvst path dictionary or an array of over-crossing
/// paths.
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

/// Compute the Minkowski sum of the 2D convex hull of `pts` with a disc of
/// `radius`, returned as a counter-clockwise polygon boundary of `(x, y)`
/// points (pass `close: true` to `cetz.draw.line`).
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

/// Draw a rounded background hull enclosing a subset `names` of solved vertices
/// inside a `draw(..., draw-after: (g, bounds) => ...)` callback.
///
/// Accepts vertex labels (`<a>`), string names (`"a"`), or numeric node IDs.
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

/// Draw vertical periodic seam-cut lines (with optional crossing flags) at the
/// `left` and `right` boundaries of a `graph.cut(...)` / `graph.cut-edges(...)`
/// diagram.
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
  /// Common root side of the seam cuts (`"bottom"` puts flags at top, `"top"` puts flags at bottom; matches `draw-annulus(root: ...)`). -> string
  root: "bottom",
  /// Whether to draw crossing pennant flags at the exit end of each seam. -> bool
  flags: true,
  /// Flag side (`1` right-hand, `-1` left-hand); `auto` syncs with `root` so flags point right. -> auto | int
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

/// Draw shaded rounded boxes behind grouped boundary endpoints of a
/// `graph.cut(...)` or `graph.cut-edges(...)` diagram.
///
/// Reads group keys from `boundary.data.crossings.at(boundary.crossing).group`,
/// direct `boundary.data.group`, or dangling edge `data.group` (with `data.side`).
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

/// Build a coordinate map `(x, y) => (x', y')` that glues the periodic strip
/// `[bounds.left, bounds.right] x [bounds.bottom, bounds.top]` into a punctured
/// annulus around `(0, 0)`.
///
/// Horizontal strip coordinate `x` maps linearly to angle starting at
/// `seam-angle` (so `bounds.left` and `bounds.right` glue together along that
/// ray), and transverse coordinate `y` maps to radius in `[r-in, r-out]`.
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
  /// Angular sweep direction (`-1` CW matching $times.o$, `1` CCW matching $dot.o$); `auto` keeps the embedding orientation-preserving (`-1` for `"bottom"`, `1` for `"top"`). -> auto | int
  direction: auto,
  /// Shorthand for `radial-scale: "conformal"`. -> bool
  conformal: false,
  /// Radial scaling law (`"linear"`, `"area"` equal-area bands, or `"conformal"`). -> auto | string
  radial-scale: auto,
  /// Power exponent applied to normalized transverse coordinate `v^radial-warp` (`< 1` expands the inner band). -> int | float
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

/// Transform a solved periodic cut graph into a native `linnest` annulus graph
/// `(graph:, info:)` by mapping node positions, edge positions, and per-half-edge
/// `route-points` onto the punctured ring.
///
/// The returned `graph` can be passed directly to `linnest.draw(...)` to retain
/// Linnest's full WASM label-placement optimizer, momentum arrows, `pattern-fit`
/// coils, and `crossing-under` gaps; `info` carries `map`, `seam-angle`, `root`,
/// `direction`, `r-in`, `r-out`, and `puncture-radius` for `overlays.annulus-cut`.
///
/// -> dictionary
#let to-annulus(
  /// Solved periodic cut graph returned by `layout(...)`. -> dictionary
  solved-graph,
  /// Inner radius of the annulus in graph units. -> int | float
  r-in: 1.0,
  /// Outer radius of the annulus in graph units. -> int | float
  r-out: 2.6,
  /// Angle of the glued periodic seam ray (`auto` uses `-90deg` when `canonical: true`, else `90deg`). -> auto | angle
  seam-angle: auto,
  /// Which edge of the strip shrinks to the inner puncture (`"bottom"`, `"top"`, `"auto"`, or `auto`). -> auto | string
  root: auto,
  /// Canonical mode: bottom IS cut (`-90deg`), inward cross puncture ($times.o$, CW), auto vertical flip. -> bool
  canonical: false,
  /// Angular sweep direction (`-1` CW, `1` CCW); `auto` follows `canonical` / `root`. -> auto | int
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

/// Draw a laid-out periodic cut graph (`graph.cut` / `graph.cut-edges`)
/// embedded on a punctured annulus by gluing its left and right seams into a
/// single rooted cut ray.
///
/// Internally calls `overlays.to-annulus` and renders through native
/// `linnest.draw`, automatically registering the central hole, seam ray, and
/// `cuts` in `label-avoid` so Linnest's WASM label optimizer steers particle
/// and momentum labels clear of overlays.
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
  /// Angle of the glued periodic seam cut ray (`auto` uses `-90deg` when `canonical: true`, else `90deg`). -> auto | angle
  seam-angle: auto,
  /// Which edge of the strip shrinks to the inner puncture (`"bottom"`, `"top"`, `"auto"`, or `auto` which follows `canonical`). -> auto | string
  root: auto,
  /// Canonical forward-scattering mode: always places the initial-state cut ray at the bottom (`-90deg`) with an inward cross puncture ($times.o$, CW) and automatically flips vertically (`root: "auto"`) when needed so the core sits on top. -> bool
  canonical: false,
  /// Angular sweep direction (`-1` CW matching $times.o$, `1` CCW matching $dot.o$); `auto` uses `-1` in `canonical` mode, otherwise stays orientation-preserving. -> auto | int
  direction: auto,
  /// Shorthand for `radial-scale: "conformal"`. -> bool
  conformal: false,
  /// Radial scaling law (`"linear"`, `"area"` equal-area bands, or `"conformal"`). -> auto | string
  radial-scale: auto,
  /// Power exponent applied to normalized transverse coordinate `v^radial-warp` (`< 1` expands the inner band). -> int | float
  radial-warp: 1.0,
  /// Proportional horizontal stretch factor applied to external / seam-margin legs before wrapping (`> 1` widens the angular arc around the seam ray). -> int | float
  external-stretch: 2.0,
  /// Tangent constraint for dangling seam legs (`"horizontal"` glues $C^1$-smoothly across the seam ray; `"straight"` uses straight strip segments). -> string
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
  /// Optional declarative final-state cuts radiating from the shared central puncture; each entry is an edge array or `(edges:, color:, dash:, overhang:, ...)` dictionary. -> array
  cuts: (),
  /// Optional override for `linnest.draw`'s `label-collision-padding`. -> auto | int | float
  label-collision-padding: auto,
  /// Forwarded to `linnest.draw(debug-label-collisions: ...)` to visualize label collision boxes. -> bool
  debug-label-collisions: false,
  /// Optional post-draw callback receiving `(graph:, annulus-graph:, map:, nodes:, bounds:, seam-angle:, root:, direction:, r-in:, r-out:, puncture-radius:, drawn-bounds:)`,
  /// where `bounds` is the flat strip's and `drawn-bounds` the rendered
  /// annulus's, as `linnest.draw` passes to its `draw-after`. An array of CeTZ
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

/// Draw a final-state cut ray radiating from the shared central puncture of
/// `overlays.draw-annulus` through `edges` and exiting outside `r-out` with an
/// oriented crossing pennant flag.
///
/// Call inside `draw-annulus(..., draw-after: info => overlays.annulus-cut(info, edges))`
/// or declaratively via `draw-annulus(..., cuts: ((edges: ..., color: ...),))`.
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
  /// Edge traversal order (`"auto"` sweeps outward from `info.root`, `"given"` keeps caller order). -> string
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

/// Wrap `source-style` and `sink-style` so cut edges render as cleanly split
/// half-edge pairs `{h, iota(h)}` with butt caps and negative-space separation
/// (default `endpoint: "none"`, `gap: 0.40`), plus optional delicate endpoint
/// marks (`"hairline"`, `"bar"`, `"slash"`, `"diamond"`, `"diamond-solid"`,
/// `"bead"`, or a custom CeTZ mark dictionary) and optional dotted pairing link.
///
/// Pass a style bundle dictionary (such as the return value of
/// `physics.style(...)`) as `style` — all other keys (`edge-label`,
/// `edge-label-style`, etc.) are preserved so the returned dictionary can be
/// spread directly into `graph.style(g, ..overlays.cut-edge-style(phys, cut-ids))`.
///
/// Set `initial-state: true` (or supply `seam-color`) to style dangling
/// initial-state / seam half-edges automatically:
/// - on an *open flat strip*, they run flush into the seam line (`open-gap: 0.0`, no orphan bridge),
/// - on a *glued annulus* (`overlays.to-annulus` / `overlays.draw-annulus`), they automatically split symmetrically by `gap / 2` across the seam ray.
///
/// -> dictionary
#let cut-edge-style(
  /// Style bundle dictionary with `source-style`/`sink-style`, or a single edge-style callback/dict. -> dictionary | function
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
  /// Split gap override for dashed/dotted strokes (`auto` widens to `max(gap, 0.78)` so the break exceeds the dash pitch; `none` uses `gap`). -> auto | none | int | float
  dashed-gap: auto,
  /// Split trim applied to open (non-glued) dangling seam half-edges (`0.0` runs flush into the seam wall). -> int | float
  open-gap: 0.0,
  /// Endpoint glyph preset for paired cuts & glued seams (`"none"`, `"hairline"`, `"bar"`, `"slash"`, `"diamond"`, `"diamond-solid"`, `"bead"`, or a CeTZ mark dict). -> none | string | dictionary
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

/// Wrap `source-style` and `sink-style` so every unpaired (dangling) half-edge
/// in a standalone graph carries a delicate termination mark (default
/// `endpoint: "hairline"`) at its open end, with optional trim `gap` and
/// dotted pairing link.
///
/// -> dictionary
#let half-edge-style(
  /// Style bundle dictionary with `source-style`/`sink-style`, or a single edge-style callback/dict. -> dictionary | function
  style,
  /// Endpoint mark paint. -> color
  color: rgb("#18181b"),
  /// Optional total split gap (trims each dangling open end by `gap / 2`; `0` places the mark right at the open tip). -> int | float
  gap: 0.0,
  /// Endpoint glyph preset (`"hairline"`, `"none"`, `"bar"`, `"slash"`, `"diamond"`, `"diamond-solid"`, `"bead"`, or a CeTZ mark dict). -> none | string | dictionary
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
