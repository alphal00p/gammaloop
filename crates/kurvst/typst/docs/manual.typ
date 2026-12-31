#import "@preview/tidy:0.4.3"
#import "../src/lib.typ" as kurvst
#import "@preview/cetz:0.5.1" as cetz

#let package-version = toml("../typst.toml").package.version

// Geometry and native drawing helpers shared by the documented examples.
#let demo-scale = 36pt
#let demo-segment = (
  start: (0.0, 1.0),
  control-start: (0.85, 0.1),
  control-end: (2.15, 1.9),
  end: (3.0, 1.0),
)
#let demo-start = (0.0, 1.2)
#let demo-through = (1.5, 0.2)
#let demo-end = (3.0, 1.2)

#let native-point(point, dx: 0, dy: 0) = (
  (point.at(0) + dx) * demo-scale,
  (point.at(1) + dy) * demo-scale,
)

#let native-cubic-items(segment, dx: 0, dy: 0) = (
  curve.move(native-point(segment.start, dx: dx, dy: dy)),
  curve.cubic(
    native-point(segment.control-start, dx: dx, dy: dy),
    native-point(segment.control-end, dx: dx, dy: dy),
    native-point(segment.end, dx: dx, dy: dy),
  ),
)

#let native-scene(body, width: 128pt, height: 82pt) = block(
  width: width,
  height: height,
  inset: 0pt,
  body,
)

#let native-cubic(segment, stroke: black + 0.6pt, dx: 0, dy: 0) = place(
  dx: 0pt,
  dy: 0pt,
  curve(stroke: stroke, ..native-cubic-items(segment, dx: dx, dy: dy)),
)

#let native-cubics(segments, stroke: black + 0.6pt, dx: 0, dy: 0) = place(
  dx: 0pt,
  dy: 0pt,
  curve(
    stroke: stroke,
    ..segments
      .map(segment => native-cubic-items(segment, dx: dx, dy: dy))
      .flatten(),
  ),
)

#let native-polyline(points, stroke: black + 0.6pt, dx: 0, dy: 0) = {
  if points.len() < 2 {
    ()
  } else {
    place(
      dx: 0pt,
      dy: 0pt,
      curve(
        stroke: stroke,
        curve.move(native-point(points.at(0), dx: dx, dy: dy)),
        ..points
          .slice(1)
          .map(point => curve.line(native-point(point, dx: dx, dy: dy))),
      ),
    )
  }
}

#let native-dot(point, fill: black, radius: 2.2pt, dx: 0, dy: 0) = {
  let pos = native-point(point, dx: dx, dy: dy)
  place(
    dx: pos.at(0) - radius,
    dy: pos.at(1) - radius,
    circle(radius: radius, fill: fill),
  )
}

// Show a runnable example beside its figure, or above it when `stacked`. The
// code sees the bindings introduced under "First Path". Other targets than
// paged output, such as the website, keep the plain code block.
#let manual-example(code, scope: (:), stacked: false) = context {
  if target() != "paged" { return code }
  let bindings = (kurvst: kurvst, cetz: cetz, segment: demo-segment)
  let source = {
    set text(size: 0.92em)
    show raw.where(block: true): set block(fill: none, inset: 0pt)
    code
  }
  let figure = align(
    center + horizon,
    scale(
      if stacked { 100% } else { 150% },
      reflow: true,
      eval(code.text, mode: "markup", scope: bindings + scope),
    ),
  )
  let rule = 0.5pt + luma(215)
  block(
    width: 100%,
    breakable: false,
    radius: 3pt,
    stroke: rule,
    above: 1em,
    below: 1.2em,
    if stacked {
      grid(
        columns: 1fr,
        inset: (x: 8pt, y: 7pt),
        grid.cell(fill: luma(250), source),
        grid.hline(stroke: rule),
        figure,
      )
    } else {
      grid(
        columns: (1.5fr, 1fr),
        inset: (x: 8pt, y: 7pt),
        grid.cell(fill: luma(250), source),
        grid.vline(stroke: rule),
        figure,
      )
    },
  )
}

#let manual = [
  `kurvst` is a Typst package backed by `kurvst.wasm`, a small Kurbo-based
  plugin. Its public API is path-based: construct a path dictionary, pass that
  path into transforms, and draw the returned path.

  It exposes Bezier utilities that are awkward or unavailable in native Typst:

  - constructing cubic and Hobby paths,
  - trimming paths by arc length,
  - generating sampled path patterns,
  - fitting Kurbo offset/parallel paths,
  - converting returned path geometry to CeTZ drawing commands.

  == Choose an import path

  Import Kurvst from Typst Universe. It needs Typst 0.15.0 or newer:

  #raw(
    "#import \"@preview/kurvst:" + package-version + "\" as kurvst",
    lang: "typ",
    block: true,
  )

  Keep the module name: `path`, `line`, `length`, and other exports would
  otherwise shadow Typst's own functions.

  Three other import paths serve documents that need unpublished sources:

  - *Local package.* Install the package directory in Typst's `@local`
    namespace and replace `@preview` with `@local`.
  - *Clinnet templates.* A Clinnet run writes its bundled copy below
    `build/templates/crates/kurvst/typst/`, so a custom template in
    `build/templates/` imports `"crates/kurvst/typst/src/lib.typ"`.
  - *GammaLoop checkout.* Repository examples live one directory beside `src/`
    and import `"../src/lib.typ"`.

  Keep `kurvst.wasm`, `typst.toml`, and the `src/` tree together when copying the
  package to another Typst project.

  == First Path

  Path geometry points are two-item tuples, such as `(1.2, -0.4)`. A cubic
  segment is a dictionary with `start`, `control-start`, `control-end`, and
  `end`. The examples in this guide use the following `segment` and draw with
  CeTZ:

  ```typ
  #import "@preview/cetz:0.5.1" as cetz
  #let segment = (
    start: (0, 1),
    control-start: (0.85, 0.1),
    control-end: (2.15, 1.9),
    end: (3, 1),
  )
  ```

  Use `from-cubic(segment)` once to turn that cubic dictionary into a path
  dictionary. Every transform takes a path and returns a new one, so keep the
  returned dictionaries intact until the final drawing step:

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let trimmed = kurvst.trim(
    base, start-outset: 0.4, end-outset: 0.2,
  )
  #let shifted = kurvst.parallel(trimmed, distance: 0.2)

  #cetz.canvas({
    kurvst.to-cetz(base, stroke: gray + 0.5pt)
    kurvst.to-cetz(trimmed, stroke: rgb("#d72638") + 1pt)
    kurvst.to-cetz(shifted, stroke: rgb("#1f6f50") + 1pt)
  })
  ```)

  Returned paths contain a curve-command wire path in `path`. Rust converts that
  wire path to Kurbo's `BezPath` internally, and every path-level Kurvst function
  accepts either a returned dictionary or the raw wire path.

  == Path Wire Format

  A Kurvst wire path is a dictionary with one `elements` array. The elements mirror
  Typst's native `curve` commands, but points are plain numeric tuples:

  #manual-example(```typ
  #let path = (
    elements: (
      (kind: "move", start: (0, 0)),
      (kind: "line", end: (0.6, 0.3)),
      (kind: "quad", control: (1, 1), end: (1.4, 0.3)),
      (
        kind: "cubic",
        control-start: (1.8, -0.4),
        control-end: (2.4, 1.0),
        end: (3.0, 0),
      ),
      (kind: "close", mode: "straight"),
    ),
  )
  #cetz.canvas(kurvst.to-cetz(
    path,
    fill: rgb("#edf7f2"),
    stroke: rgb("#1f6f50") + 0.8pt,
  ))
  ```)

  The supported element kinds are:

  - `move`: starts a subpath at `start`.
  - `line`: adds a straight segment ending at `end`.
  - `quad`: adds a quadratic segment using `control` and `end`.
  - `cubic`: adds a cubic segment using `control-start`, `control-end`, and `end`.
  - `close`: closes the current subpath. `mode` is optional and defaults to
    `"straight"` when emitted by Kurvst.

  Prefer the path fragment helpers for new code. `line`, `quad`, and `cubic`
  include their start points, so fragments can be built independently:

  #manual-example(```typ
  #let custom = kurvst.path(
    kurvst.line((0, 0), (0.6, 0.3)),
    kurvst.quad((0.6, 0.3), (1.0, 1.0), (1.4, 0.3)),
    kurvst.cubic(
      (1.4, 0.3), (1.8, -0.4), (2.4, 1.0), (3.0, 0),
    ),
  )
  #cetz.canvas({
    kurvst.to-cetz(custom, stroke: rgb("#1f6f50") + 0.8pt)
    for point in kurvst.points(custom) {
      cetz.draw.circle(point, radius: 0.05, fill: white)
    }
  })
  ```)

  `arc(center, radius, start, stop)` builds a circular arc from cubic pieces of
  at most 90°. Angles are measured counterclockwise from the positive x axis in
  y-up coordinates, as in CeTZ; `stop < start` runs clockwise:

  #manual-example(```typ
  #let stadium = kurvst.path(
    kurvst.arc((1, 0.5), 1, 0deg, 180deg),
    kurvst.line((0, 0.5), (0, -0.5)),
    kurvst.arc((1, -0.5), 1, 180deg, 360deg),
    kurvst.close(),
  )
  #cetz.canvas(length: 7mm, kurvst.to-cetz(
    stadium,
    fill: rgb("#edf7f2"),
    stroke: rgb("#1f6f50") + 0.8pt,
  ))
  ```)

  `path` and `append` flatten fragments. If an appended fragment starts where
  the current path ends, its leading `move` is skipped; if it starts elsewhere, the
  `move` begins a new subpath. The edited path can go straight back into Kurvst
  transforms:

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let extended = kurvst.append(
    base, kurvst.line(segment.end, (3.4, 0.58)),
  )
  #let trimmed = kurvst.trim(extended, start-outset: 0.3)
  #let shifted = kurvst.parallel(trimmed, distance: 0.15)

  #cetz.canvas({
    kurvst.to-cetz(extended, stroke: gray + 0.5pt)
    kurvst.to-cetz(shifted, stroke: rgb("#1f6f50") + 1pt)
  })
  ```)

  Use `elements` when you need the raw command stream, `points` for the
  visited endpoints, `segments` for cubic segment dictionaries, `to-native`
  for native Typst drawing, and `to-cetz-data` or `to-cetz` for CeTZ.

  == Paths And Trimming

  `cubic` constructs a path from one cubic Bezier. `trim` trims by curve
  distance from the start and/or end and returns another path dictionary. The
  outsets are arc lengths, not Bezier parameters:

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let quarter = kurvst.length(base) / 4
  #let middle = kurvst.trim(
    base, start-outset: quarter, end-outset: quarter,
  )
  #cetz.canvas({
    kurvst.to-cetz(base, stroke: gray + 0.5pt)
    kurvst.to-cetz(middle, stroke: rgb("#1f6f50") + 1.2pt)
  })
  ```)

  `intersections(a, b)` returns transverse crossings sorted by arc distance along
  `a`. Each record includes `point`, `distance-a`, `distance-b`, segment indices,
  and local segment parameters. Path-endpoint and tangential contacts are
  omitted, so the distances can be passed directly to path-splitting logic:

  #manual-example(```typ
  #let a = kurvst.hobby-spline(
    ((0, 0), (1, 1), (2, 0), (3, 1)),
  )
  #let b = kurvst.cubic(
    (0, 0.9), (1, 0), (2, 1.2), (3, 0.2),
  )
  #cetz.canvas({
    kurvst.to-cetz(a, stroke: rgb("#1f6f50") + 0.9pt)
    kurvst.to-cetz(b, stroke: rgb("#355c9a") + 0.9pt)
    for hit in kurvst.intersections(a, b) {
      cetz.draw.circle(
        hit.point, radius: 0.07,
        fill: rgb("#d72638"), stroke: white + 0.6pt,
      )
    }
  })
  ```)

  `hobby-through(start, through, end)` builds a smooth open curve through three
  points; `segments` returns the two cubic halves split at `through`.
  `hobby-spline(points)` does the same for any open point sequence with at least
  two points. Both return path dictionaries and can be passed directly to
  path-level helpers.

  #manual-example(```typ
  #let points = (
    (0, 0), (0.9, 0.8), (1.8, -0.3), (2.8, 0.4),
  )
  #let spline = kurvst.hobby-spline(points)
  #let shifted = kurvst.parallel(spline, distance: 0.2)
  #let wiggle = kurvst.pattern(
    spline,
    pattern: kurvst.wave(samples-per-period: 24),
    amplitude: 0.1,
    wavelength: 0.4,
  )
  #cetz.canvas({
    kurvst.to-cetz(spline, stroke: gray + 0.45pt)
    kurvst.to-cetz(shifted, stroke: rgb("#1f6f50") + 0.8pt)
    kurvst.to-cetz(wiggle, stroke: rgb("#355c9a") + 0.8pt)
    for point in points {
      cetz.draw.circle(point, radius: 0.05, fill: white)
    }
  })
  ```)

  `split-through` combines Hobby spline construction with endpoint trimming and
  returns one path part between each consecutive point. Consumers such as Linnest
  can wrap it for graph-edge geometry.

  == Path Patterns

  `pattern` generates a one-dimensional pattern along any path dictionary.
  Built-ins are regular Typst dictionaries:

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let patterns = (
    kurvst.wave(),
    kurvst.zigzag(),
    kurvst.coil(longitudinal-scale: 1.6),
  )
  #cetz.canvas({
    for (row, pattern) in patterns.enumerate() {
      cetz.draw.group({
        cetz.draw.translate(y: -0.75 * row)
        kurvst.to-cetz(kurvst.pattern(
          base, pattern: pattern,
          amplitude: 0.14, wavelength: 0.5,
        ), stroke: rgb("#1f6f50") + 0.8pt)
      })
    }
  })
  ```)

  String names `"wave"`, `"zigzag"`, and `"coil"` are accepted for convenience,
  but they are resolved in Typst before calling wasm.

  === Split a finished pattern

  Pass `split-at: (s1, s2, ...)` to divide the finished pattern at arc distances
  along its input carrier. The result retains the unchanged full `path` and adds
  `parts`, an array of drawable path dictionaries. Sampling, phase, endpoint
  tapering, and spline fitting use the full carrier once; the parts are exact
  subdivisions of those fitted segments. This allows different colors or gaps
  without changing the coil shape. Distances are mapped linearly between carrier
  samples, rather than measured along the longer decorated curve.

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let L = kurvst.length(base)
  #let decorated = kurvst.pattern(
    base,
    pattern: kurvst.coil(),
    amplitude: 0.14,
    wavelength: 0.4,
    split-at: (L / 2 - 0.15, L / 2 + 0.15),
  )
  #let (left, gap, right) = decorated.parts
  #cetz.canvas({
    kurvst.to-cetz(left, stroke: rgb("#355c9a") + 0.8pt)
    kurvst.to-cetz(right, stroke: rgb("#d72638") + 0.8pt)
  })
  ```)

  Cuts must be finite. They are sorted and clamped to `[0, L]`; duplicate cuts
  and cuts at the endpoints retain empty parts, so there are always one more
  parts than cuts. With no cuts, the only part is the full pattern. A zero-length
  carrier produces empty parts.

  === Custom patterns

  Custom patterns use the same object shape as the built-ins:

  #manual-example(```typ
  #let hook = (
    kind: "points",
    name: "hook",
    interpolation: "linear",
    points: (
      (at: 0, x: 0, y: 0),
      (at: 0.25, x: 0.15, y: 1),
      (at: 0.5, x: 0, y: 0),
      (at: 0.75, x: -0.15, y: -1),
      (at: 1, x: 0, y: 0),
    ),
  )
  #let base = kurvst.from-cubic(segment)
  #cetz.canvas({
    kurvst.to-cetz(base, stroke: gray + 0.45pt)
    kurvst.to-cetz(kurvst.pattern(
      base, pattern: hook,
      amplitude: 0.15, wavelength: 0.5,
    ), stroke: rgb("#1f6f50") + 0.8pt)
  })
  ```)

  `at` is the phase position inside one wavelength, from `0` to `1`. The `x`
  coordinate offsets along the path tangent and `y` offsets along the path normal;
  both are scaled by `amplitude`. If `at` is omitted, points are spaced evenly.
  Use `interpolation: "linear"` for corners and `"smooth"` for a spline through
  sampled points.

  === Choose how a coil ends

  A periodic coil needs help at its endpoints, where its longitudinal offset
  would otherwise put the first and last visible points inside the turn. Kurvst
  offers three finishes:

  #manual-example(stacked: true, ```typ
  #let base = kurvst.from-cubic(segment)
  #let L = kurvst.length(base)
  #let size = (amplitude: 0.16, wavelength: 0.42)

  // 1. Periodic coil: the amplitude tapers in and out along the path.
  #let tapered = kurvst.pattern(base, pattern: kurvst.coil(), ..size)

  // 2. The same taper, leaving each endpoint at an angle.
  #let angled = kurvst.pattern(
    base, pattern: kurvst.coil(), ..size, phase: calc.pi / 2, endpoint-slope: 1,
  )

  // 3. Fitted coil: full amplitude and complete turns from end to end.
  #let coil = kurvst.coil(fit-length: L, ..size)
  #let fitted = kurvst.pattern(
    base,
    pattern: coil,
    amplitude: size.amplitude,
    wavelength: L,
    samples-per-period: coil.points.len() - 1,
    phase: 0,
  )

  #cetz.canvas(length: 14mm, {
    for (column, (name, path)) in (
      ([tapered], tapered), ([`endpoint-slope: 1`], angled), ([`fit-length: L`], fitted),
    ).enumerate() {
      cetz.draw.group({
        cetz.draw.translate(x: 3.8 * column)
        kurvst.to-cetz(base, stroke: gray + 0.4pt)
        kurvst.to-cetz(path, stroke: rgb("#1f6f50") + 0.9pt)
        cetz.draw.content((1.5, 0.35), name)
      })
    }
  })
  ```)

  *Tapered.* Patterns with `endpoint-ramp: true`, including periodic coils, taper
  amplitude over 75% of a wavelength at each anchored endpoint, capped at half the
  path length for short paths. The longitudinal offset uses the square of the taper
  envelope, letting the coil open sideways before it starts doubling back.

  *Angled.* On `kurvst.pattern`, `endpoint-slope: 0` keeps the taper tangential to
  the base path. Values from `0` to `3` control the envelope's initial slope;
  try `1` for an angled finish with coil `phase: calc.pi / 2`. This keeps the
  endpoint attached and still flattens the envelope into the full-sized coil.
  It is not an angle: the direction also depends on amplitude, wavelength,
  and the lateral offset at the endpoint phase. Unanchored endpoints and
  patterns without `endpoint-ramp` are unaffected.

  *Fitted.* Set `fit-length: L` to return an ordinary normalized point-pattern
  dictionary spanning `P = max(1, round(L / wavelength)) - 0.5` coil periods, using
  the requested wavelength. It retains full amplitude with inward endpoint phases,
  exact zero offsets at both ends, and `endpoint-ramp: false`: no taper,
  straight stubs, or connectors. Longitudinal fitting depends on `amplitude`,
  so apply the dictionary once over a carrier of length `L` with the same
  amplitude, a wavelength of `L`, all its samples, and zero phase, as above.

  `kurvst.coil` defaults to `samples-per-period: 16`,
  `longitudinal-scale: 1.25`, `fit-length: none`, `amplitude: 0.1`, and
  `wavelength: 1.0`. With `fit-length: none`, the periodic coil is unchanged;
  `amplitude` and `wavelength` are used only for fitting.

  Fitting requires positive, finite `fit-length` and `wavelength`, finite
  `amplitude`, and finite, nonnegative `longitudinal-scale`. Kurvst's numeric
  engine owns fitting and sampling. To paint a fitted coil without transferring
  its points through Typst, pass a dictionary with `kind: "fitted-coil"`,
  `fit-length: L`, and the same fitting parameters directly as `pattern`.
  Keep the outer `amplitude`, `wavelength: L`, and `phase: 0`; the engine
  selects the fitted sample count. The public `kurvst.coil(...).points` uses
  that same sampler. As for other point patterns, curved carriers use local
  tangent/normal offsets, not evaluation at a corrected arc distance.
  `endpoint-slope` has no effect with `endpoint-ramp: false`.

  == Parallel Paths

  `parallel` uses Kurbo's offset curve fitter to produce a path at a fixed
  normal distance from the source path. Positive distances follow the left normal
  of the path direction; negative distances follow the right normal.
  `start-outset` and `end-outset` trim the fitted path by arc length after the
  offset is computed.

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let left = kurvst.parallel(
    base, distance: 0.2,
    start-outset: 0.5, end-outset: 0.5,
  )
  #let right = kurvst.parallel(base, distance: -0.2)
  #cetz.canvas({
    kurvst.to-cetz(base, stroke: gray + 0.5pt)
    kurvst.to-cetz(left, stroke: rgb("#1f6f50") + 1pt)
    kurvst.to-cetz(right, stroke: rgb("#355c9a") + 1pt)
  })
  ```)

  == Stroke Outlines

  `outline` turns a stroked path into a closed region, so a line drawing
  becomes a filled solid with the same visible shape. It wraps Kurbo's
  stroker: `join` is `"miter"`, `"round"`, or `"bevel"`, and `cap` (or
  `start-cap` and `end-cap` separately) is `"butt"`, `"square"`, or `"round"`.
  Open subpaths become one contour; closed subpaths become an outer and an inner
  contour, so fill with the default non-zero rule.

  #manual-example(```typ
  #let base = kurvst.path(
    kurvst.line((0, 1), (0, 0)),
    kurvst.cubic((0, 0), (1, 0), (2, 1), (3, 0)),
  )
  #let solid = kurvst.outline(
    base, width: 0.2, cap: "round",
  )
  #cetz.canvas({
    kurvst.to-cetz(
      solid,
      fill: rgb("#edf7f2"),
      stroke: rgb("#1f6f50") + 0.7pt,
    )
    kurvst.to-cetz(base, stroke: gray + 0.4pt)
  })
  ```)

  CeTZ `merge-path` bridges separate subpaths with straight lines. That leaves
  fills unchanged, but a stroked outline with several contours shows the bridge;
  use `to-native` to stroke the contours themselves.
  See `examples/outline-logo.typ` for a full logo converted to solids.

  == Path Layers

  `layer` is a convenience wrapper for drawing derived visible paths. It
  combines side-aware offsetting, endpoint outsets, and shortening into one
  path-in/path-out operation. Offsetting happens first: `length` is a fixed
  visible arc length, `ratio` is a fraction of the full offset path length before
  trimming, and `resolve-length` decides how to combine them. The default
  `"min"` keeps whichever limit is shorter. `start-outset`, `end-outset`, and
  `shift` are arc distances on the offset path. Positive `shift` moves the
  shortened interval toward the path end; it is clamped to preserve the endpoint
  outsets.

  #manual-example(```typ
  #let base = kurvst.hobby-spline(
    ((0, 0), (0.9, 0.8), (1.8, -0.3), (2.8, 0.4)),
  )
  #let layer = kurvst.layer(
    base,
    offset: 0.2,
    length: 1.6,
    ratio: 0.5,
    resolve-length: "min",
    shift: 0.35,
  )
  #cetz.canvas({
    kurvst.to-cetz(base, stroke: gray + 0.5pt)
    kurvst.to-cetz(
      layer,
      stroke: rgb("#1f6f50") + 1pt,
      mark: (end: ">", fill: rgb("#1f6f50")),
    )
  })
  ```)

  Use `side-point` to choose the sign of the offset from a point on the desired
  side of the original path, before offsetting or trimming. Drawing packages can
  use this to place derived layers on the same side as an edge label without
  knowing anything about the physics or graph style that requested the layer:

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #cetz.canvas({
    kurvst.to-cetz(base, stroke: gray + 0.5pt)
    for (label, paint) in (
      ((1.5, 1.7), rgb("#1f6f50")),
      ((1.5, 0.3), rgb("#355c9a")),
    ) {
      cetz.draw.circle(label, radius: 0.04, fill: paint)
      kurvst.to-cetz(kurvst.layer(
        base, offset: 0.25, length: 1.4,
        side-point: label,
      ), stroke: paint + 1pt)
    }
  })
  ```)

  The returned `offset` records the resolved signed distance, including for
  empty paths. When processing fragments of the same carrier, reuse this value
  with `side-point: none` so all fragments use the full carrier's side choice.

  == Native Drawing Primitives

  Kurvst returns dictionaries and arrays. The core geometry can be drawn without
  CeTZ by emitting native `curve` content. Native coordinates grow downward, so
  the same path appears mirrored compared with a CeTZ canvas:

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #kurvst.to-native(
    base, unit: 36pt, stroke: rgb("#1f6f50") + 1pt,
  )
  ```)

  == CeTZ Interoperability

  The CeTZ helpers are thin adapters over the same returned geometry. Use them
  when the surrounding document already lives in a CeTZ canvas, or when you want
  CeTZ path merging and styling:

  #manual-example(```typ
  #cetz.canvas({
    let base = kurvst.from-cubic(segment)
    kurvst.to-cetz(base, stroke: rgb("#d72638") + 0.6pt)

    let path = kurvst.pattern(
      base,
      pattern: kurvst.coil(longitudinal-scale: 1.6),
      amplitude: 0.12,
      wavelength: 0.45,
    )
    kurvst.to-cetz(path, stroke: rgb("#355c9a") + 0.8pt)
    cetz.draw.content((1.5, 1.6), [$k$])
  })
  ```)

  == Quick Reference

  Every function below is a member of the `kurvst` module. Path arguments and
  results are path dictionaries, so the rows compose freely.

  #table(
    columns: (auto, 1fr, 1fr),
    table.header([*Task*], [*Functions*], [*Result*]),
    [Construct], [`path`, `line`, `quad`, `cubic`, `arc`, `close`, `from-cubic`],
    [A path built from fragments.],
    [Interpolate], [`hobby-through`, `hobby-spline`, `split-through`],
    [A smooth path through points, or one part per span.],
    [Edit], [`append`, `from-elements`, `move-to`, `line-to`, `quad-to`, `cubic-to`],
    [A path assembled from raw commands.],
    [Transform], [`trim`, `parallel`, `layer`, `layers`, `outline`],
    [A trimmed, offset, shortened, or stroked-out path.],
    [Decorate], [`pattern` with `wave`, `zigzag`, `coil`, or a point pattern],
    [A decorated path and its `parts`.],
    [Query], [`length`, `intersections`, `frames`, `points`, `segments`, `elements`],
    [Numbers and records for further geometry.],
    [Evaluate], [`cubic-point`, `cubic-tangent`, `center-outset`, `resolve-length`],
    [Values on one segment, and visible-length arithmetic.],
    [Draw], [`to-native`, `to-cetz`, `to-cetz-data`, `pattern-to-cetz`],
    [Typst `curve` content or CeTZ elements.],
  )

  == Generated Reference

  #context {
    show pad: it => if target() == "html" { html.elem("div", it.body) } else { it }
    show stack: it => if target() == "html" {
      html.elem("div", it.children.filter(child => type(child) == content).join(" "))
    } else { it }
    show h: it => if target() == "html" { " " } else { it }
    show v: it => if target() == "html" { parbreak() } else { it }
    // Tighten Tidy's gap between functions.
    show v.where(amount: 4.8em): it => if target() == "html" { parbreak() } else {
      v(2.4em, weak: true)
    }
    let tidy-style = dictionary(tidy.styles.default)
    let _ = tidy-style.insert(
      "show-example",
      tidy-style.show-example.with(scale-preview: 100%),
    )
    if target() == "paged" {
      let _ = tidy-style.insert("show-outline", (module, ..) => grid(
        columns: (1fr,) * 4,
        row-gutter: 0.7em,
        ..module.functions.map(function => raw(function.name + "()")),
        ..module.variables.map(variable => raw(variable.name)),
      ))
    }
    let docs = tidy.parse-module(
      read("../src/lib.typ"),
      name: "kurvst",
      scope: (
        cetz: cetz,
        kurvst: kurvst,
        demo-segment: demo-segment,
        demo-start: demo-start,
        demo-through: demo-through,
        demo-end: demo-end,
        native-scene: native-scene,
        native-cubic: native-cubic,
        native-cubics: native-cubics,
        native-polyline: native-polyline,
        native-dot: native-dot,
      ),
    )
    tidy.show-module(
      docs,
      style: tidy-style,
      show-module-name: false,
      enable-cross-references: false,
    )
  }
]

// Standalone PDF. Importers such as the website take only the bindings above:
// everything from here on styles and lays out this file when compiled itself.
#let repository = "https://github.com/alphal00p/gammaloop"
#let online-guide = "https://alphal00p.github.io/gammaloop/products/gammaloop/latest/guides/kurvst/"
#let accent = rgb("#1f6f50")
#let pale-accent = rgb("#edf7f2")
#let rule-color = rgb("#cfe0d8")
#let muted = rgb("#5d6863")

// `typst_packages.py validate` compares the title's version with `typst.toml`.
#set document(title: "Kurvst Manual " + package-version, author: "GammaLoop contributors")
#set page(
  paper: "a4",
  margin: (x: 20mm, top: 19mm, bottom: 18mm),
  header: context if counter(page).get().first() > 1 {
    set text(size: 8pt, fill: muted)
    grid(columns: (1fr, auto), [Kurvst], [Version #package-version])
    line(length: 100%, stroke: 0.35pt + rule-color)
  },
  footer: context if counter(page).get().first() > 1 {
    align(center, text(size: 8pt, fill: muted, counter(page).display("1")))
  },
)
#set text(font: "Libertinus Serif", size: 10.5pt)
#set par(justify: true, leading: 0.65em)
#set table(
  inset: 6pt,
  stroke: 0.4pt + rule-color,
  fill: (_, y) => if y == 0 { pale-accent },
)
#show table: set par(justify: false)
#show link: set text(fill: accent)
#show raw: set text(font: "DejaVu Sans Mono")
#show raw.where(block: true): set block(
  width: 100%,
  fill: luma(250),
  inset: 8pt,
  radius: 3pt,
)

// The manual's sections start at level 2, below the website's page title.
#set heading(numbering: (_, ..levels) => numbering("1.1", ..levels))
#show heading: set text(fill: accent)
#show heading.where(level: 2): set text(size: 1.15em)
#show heading.where(level: 2): set block(above: 1.8em, below: 0.9em)
// Tidy sets every function, "Parameters" line and parameter as a heading: number
// the functions only, and keep the parameters out of the PDF bookmarks.
#show selector.or(
  heading.where(level: 4),
  heading.where(level: 5),
): set heading(numbering: none, outlined: false, bookmarked: false)
#let reference = heading.where(level: 2, body: [Generated Reference])
#show reference: it => pagebreak(weak: true) + it

#align(center)[
  #v(25mm)
  #text(size: 35pt, weight: "bold", fill: accent)[Kurvst]
  #v(5mm)
  #text(size: 16pt, fill: muted)[Curves, patterns, and parallel paths for Typst]
  #v(13mm)
  #text(size: 11pt)[User manual · version #package-version]
  #v(14mm)
  #block(width: 76%, inset: 14pt, radius: 5pt, fill: pale-accent)[
    Build Bezier and Hobby paths as plain Typst dictionaries, trim, offset, and
    decorate them by arc length, then draw them natively or with CeTZ.
  ]
  #v(25mm)
  #link(repository)[Repository] ·
  #link(repository + "/blob/main/crates/kurvst/typst/LICENSE")[MIT license] ·
  #link(online-guide)[Online guide]
]

#pagebreak()
#text(size: 22pt, weight: "bold", fill: accent)[Contents]
#v(5mm)
#outline(
  title: none,
  indent: auto,
  target: selector.or(
    heading.where(level: 2),
    selector(heading.where(level: 3)).before(reference),
  ),
)
#pagebreak()

#manual
