#import "@preview/tidy:0.4.3"
#import "../src/lib.typ" as kurvst
#import "@preview/cetz:0.5.1" as cetz

#let package-version = toml("../typst.toml").package.version

// Examples share the same coordinates in the guide and the reference.
#let demo-segment = (
  start: (0, 1), control-start: (0.85, 0.1),
  control-end: (2.15, 1.9), end: (3, 1),
)
#let inks = (rgb("#147356"), rgb("#385fa2"), rgb("#c84536"))
#let guide-ink = rgb("#a4b1b9")
#let demo-base = kurvst.from-cubic(demo-segment)
#let demo-rail = kurvst.line((0, 0), (3, 0))
#let demo-knots = ((0, 0), (0.9, 0.8), (1.8, -0.3), (3, 0.4))

// Draw the actual path dictionaries in a shared coordinate system. Each
// additional stroke gets its own ink. Controls and guides stay in the back.
#let sketch(
  guide: none, controls: (), dots: (), vectors: (), normals: false,
  length: 11mm, ..paths,
) = cetz.canvas(length: length, {
  if guide != none { kurvst.to-cetz(guide, stroke: guide-ink + 0.85pt) }
  if controls.len() > 1 {
    cetz.draw.line(..controls, stroke: (paint: guide-ink, thickness: 0.65pt, dash: "dashed"))
    for p in controls {
      cetz.draw.circle(p, radius: 0.055, stroke: guide-ink + 0.8pt, fill: white)
    }
  }
  for (i, path) in paths.pos().enumerate() {
    kurvst.to-cetz(path, stroke: inks.at(calc.rem(i, 3)) + 1.5pt)
  }
  for (p, vector) in vectors {
    let (x, y) = vector
    let norm = calc.sqrt(x*x + y*y)
    if norm == 0 { continue }
    let arrow(dx, dy, paint) = cetz.draw.line(
      p, (p.first() + 0.43*dx/norm, p.last() + 0.43*dy/norm),
      stroke: paint + 0.85pt, mark: (end: ">", length: 3pt, width: 3pt),
    )
    arrow(x, y, inks.at(1))
    if normals { arrow(-y, x, inks.last()) }
  }
  for p in dots {
    cetz.draw.circle(p, radius: 0.073, fill: rgb("#d72638"), stroke: white + 0.65pt)
  }
})
// Pass plain values for simple cases or (caption, arguments...) for a
// comparison where the caption is more useful than the raw argument list.
#let swatches(values, render) = grid(
  columns: (auto, auto), align: (right + horizon, center + horizon),
  column-gutter: 9pt, row-gutter: 7pt,
  ..values.map(value => {
    let (label, ..args) = if type(value) == array { value } else { (str(value), value) }
    (text(size: 8.5pt, fill: rgb("#415962"), label), render(..args))
  }).flatten(),
)
#let gallery(values, render) = grid(
  columns: (1fr,) * values.len(), column-gutter: 12pt, row-gutter: 7pt,
  align: center + horizon,
  ..values.map(render),
  ..values.map(value => text(size: 9pt, fill: inks.first(), value)),
)
#let bindings = (
  kurvst: kurvst, cetz: cetz, segment: demo-segment,
  base: demo-base, rail: demo-rail, knots: demo-knots,
  sketch: sketch, swatches: swatches, gallery: gallery, inks: inks,
)
// Website cells import this file, so they need the same names at top level.
#let (segment, base, rail, knots) = bindings

// Let Tidy split display-only and preview-only lines for both targets.
// The website frames the drawing as an SVG after the cleaned code. Documentation
// cells replace it with their live output after a run.
#let example-layout(code, preview, stacked: false, zoom: 100%) = context {
  if target() != "paged" {
    // A frame has no page width. Stacked galleries need one for their `1fr`
    // columns, which would otherwise collapse and overlap the drawings.
    let width = if stacked { 150mm } else { auto }
    return {
      code
      html.elem(
        "div",
        attrs: (class: "documentation-static-output"),
        html.frame(block(width: width, scale(zoom, reflow: true, preview))),
      )
    }
  }
  set text(font: "Libertinus Serif", size: 10pt)
  set par(justify: false)
  let source = {
    set text(size: 9.3pt)
    show raw.where(block: true, lang: "typ"): set block(fill: none, inset: 0pt)
    code
  }
  let figure = align(center + horizon, scale(zoom, reflow: true, preview))
  let rule = 0.5pt + rgb("#cfe0d8")
  block(
    width: 100%, breakable: false, radius: 3pt, stroke: rule,
    above: 0.9em, below: 1.1em,
    grid(
      columns: if stacked { (1fr,) } else { (1.5fr, 1fr) },
      inset: (x: 8pt, y: 8pt),
      grid.cell(fill: rgb("#f6f9f8"), source),
      if stacked { grid.hline(stroke: rule) } else { grid.vline(stroke: rule) },
      figure,
    ),
  )
}
#let manual-example(code, stacked: false) = tidy.show-example.show-example(
  code, scope: bindings, mode: "markup",
  layout: example-layout.with(stacked: stacked, zoom: if stacked { 100% } else { 145% }),
)

#let manual = [
  #let tip(title, body) = context {
    let note = [*#title* #body]
    if target() == "html" {
      html.elem("div", attrs: (class: "callout", role: "note"), note)
    } else {
      block(
        width: 100%, breakable: false, inset: 9pt, radius: 3pt,
        fill: rgb("#edf7f2"), stroke: (left: 2.2pt + rgb("#1f6f50")),
        note,
      )
    }
  }

  Kurvst brings #link("https://github.com/linebender/kurbo")[Kurbo], Rust's
  2D curve engine, to Typst through WebAssembly. The plugin uses Kurbo's
  `BezPath` and arc-length parameterization to trim Bézier paths by distance
  and fit patterns without losing phase across joins and gaps. It also finds
  transverse intersections, builds parallel offsets and expands strokes into
  closed outlines. Use `to-cetz` to draw on a
  #link("https://typst.app/universe/package/cetz")[CeTZ] canvas or
  `to-native` to draw a standalone Typst `curve`.

  == Choose an import path

  Use Typst 0.15.0 or newer. Import Kurvst from Typst Universe with an alias
  to keep `kurvst.line` distinct from Typst's `line`. The examples use CeTZ.

  #raw(
    "#import \"@preview/kurvst:" + package-version + "\" as kurvst\n"
      + "#import \"@preview/cetz:0.5.1\" as cetz",
    lang: "typ",
    block: true,
  )

  - *Local package.* For a local installation, change `@preview` to `@local`
    in the Kurvst import.
  - *Clinnet template.* From `build/templates/`, import
    `"crates/kurvst/typst/src/lib.typ"`.
  - *GammaLoop checkout.* From the package's `examples/` directory, import
    `"../src/lib.typ"`.

  Keep `typst.toml`, `src/`, and `kurvst.wasm` together when copying the package.

  == Building and Joining Paths

  Use `path` to join a line, a quadratic Bézier, and a cubic Bézier into one
  curve. Each fragment starts where the previous one ends. The circles mark
  the endpoints returned by `points`, including the two joins.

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

  When a fragment starts away from the previous endpoint, `path` starts a
  separate subpath. Insert a line to bridge the gap. In this stadium,
  `line` connects the two semicircles on the left and `close()` draws the
  right side back to the starting point.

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

  `arc(center, radius, start, stop)` approximates an arc with cubic segments
  spanning at most 90° each. In CeTZ, angles increase counterclockwise from
  the positive x axis. For a clockwise arc, use `stop < start`.

  #block(sticky: true)[
    Use `append` to extend an existing path. The examples below share a
    cubic Bézier segment with two endpoints and two control points, each
    specified as a numeric pair `(x, y)`.
  ]

  ```typ
  #let segment = (
    start: (0, 1),
    control-start: (0.85, 0.1),
    control-end: (2.15, 1.9),
    end: (3, 1),
  )
  ```

  #context if target() == "paged" {
    block(width: 100%, breakable: false, inset: 10pt, gallery(
      ("Control polygon", "On the curve", "Directions"), name => {
        let ts = (0.2, 0.5, 0.8)
        let points = ts.map(t => kurvst.cubic-point(demo-segment, t))
        sketch(
          demo-base, length: 13mm,
          controls: if name == "Control polygon" { demo-segment.values() } else { () },
          dots: if name == "Control polygon" { kurvst.points(demo-base) } else { points },
          vectors: if name == "Directions" {
            ts.map(t => (kurvst.cubic-point(demo-segment, t), kurvst.cubic-tangent(demo-segment, t)))
          } else { () },
        )
      },
    ))
  }

  The first edge of the control polygon, from `start` to `control-start`,
  sets the initial tangent. The last edge, from `control-end` to `end`,
  sets the final tangent.

  `from-cubic` turns `segment` into a path. Here `append` joins a line
  at `segment.end`. For a smooth join, align the line with the final
  tangent. Each operation returns a new path, so the original stays intact.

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

  `hobby-spline` fits an open curve through two or more knots in order.
  The green offset and the blue wave both follow the same spline.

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

  For three knots, `hobby-through(start, through, end)` returns a path
  with two cubic segments that meet at `through`. Use `segments` to
  retrieve their control points.

  == Cutting, Trimming, and Intersections

  `trim` removes an arc length from either end of a path. To retain the
  middle half, set both outsets to one quarter of the total length.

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

  #tip[Arc-length coordinates.][
    Equal increments of the Bézier parameter generally cover unequal
    distances. Use `kurvst.length(base) / 4` to locate the quarter point
    by arc length.
  ]

  To offset only the retained section, pass the result of `trim` to `parallel`.
  The outsets apply to the gray curve. The green curve follows the remaining
  red section at a distance of `0.2` units.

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

  `split-through` fits the entire spline and returns a path for each pair
  of consecutive knots. Only the outer ends are trimmed, so adjacent spans
  remain continuous at interior knots. The spans can then be drawn as
  separate graph edges, for example in Linnest.

  #manual-example(```typ
  #let knots = ((0, 0), (0.9, 0.8), (1.8, -0.3), (3, 0.4))
  #let pieces = kurvst.split-through(
    knots, omega: 0.2,
    start-outset: 0.35, end-outset: 0.2,
  )
  #let (first, middle, last) = pieces.parts
  >>>#sketch(first, middle, last, guide: pieces.curve, dots: knots)
  ```)

  `intersections(a, b)` returns transverse crossings in order of increasing
  arc distance along `a`, excluding tangencies and path endpoints.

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

  Each hit gives the crossing `point`, segment indices `segment-a` and
  `segment-b`, and local Bézier parameters `t-a` and `t-b`. Kurvst refines
  the crossing on both curves to the requested tolerance (`accuracy: 0.001`
  by default).

  The arc distances `hit.distance-a` and `hit.distance-b` locate the same
  crossing on each path. To keep the rest of `a` after the crossing, use
  `kurvst.trim(a, start-outset: hit.distance-a)`.

  `frames` samples positions and tangents at specified arc distances. For a
  unit tangent `(x, y)` (blue), the left unit normal is `(-y, x)` (red).
  Multiplying this normal by a fixed distance gives a consistent label
  offset along the curve.

  #manual-example(```typ
  #let walk = range(6).map(i => 0.25 + i/2)
  #let base = kurvst.from-cubic(segment)
  #cetz.canvas({
    kurvst.to-cetz(base, stroke: rgb("#1f6f50") + 1pt)
    for f in kurvst.frames(base, walk) {
      let (x, y) = cetz.vector.norm(f.tangent)
      let arrow(v, color) = cetz.draw.line(
        f.point, (rel: cetz.vector.scale(v, 0.43)),
        stroke: color + 0.85pt,
        mark: (end: ">", length: 3pt, width: 3pt),
      )
      arrow((x, y), blue)
      arrow((-y, x), red)
    }
  })
  ```)

  === Endpoint curvature

  The Hobby parameter `omega` controls the endpoint curl while keeping
  the knots fixed. The gray reference curve uses the default `omega: 1.0`.

  #manual-example(stacked: true, ```typ
  #let knots = ((0, 0), (0.9, 0.8), (1.8, -0.3), (3, 0.4))
  #let fit(w) = kurvst.hobby-spline(knots, omega: w)
  #let reference = fit(1.0)
  >>>#gallery(("0.2", "1.0", "2.0"), w =>
  >>>  sketch(fit(float(w)), guide: reference, dots: knots, length: 13mm))
  ```)

  == Path Patterns

  The WebAssembly plugin samples the path, or _carrier_, by arc length and
  fits the pattern in a single call. Waves, zigzags, and coils keep their
  phase across joins, even when the segments have different lengths.

  #manual-example(stacked: true, ```typ
  #let base = kurvst.from-cubic(segment)
  #let pattern(kind) = kurvst.pattern(
    base, pattern: kind, amplitude: 0.14, wavelength: 0.5,
    coil-longitudinal-scale: 1.6,
  )
  #let kinds = ("wave", "zigzag", "coil")
  >>>#gallery(kinds, kind => sketch(pattern(kind), guide: base, length: 14mm))
  ```)

  Waves and zigzags displace samples along the carrier's normal. A coil
  also displaces them along the tangent, allowing each turn to double back.

  Select a pattern by name or pass a pattern directly. For example,
  `kurvst.wave(samples-per-period: 24)` sets the sampling density, and
  `kurvst.coil(fit-length: L)` fits the turns to a carrier of length `L`.

  === Split a finished pattern

  `split-at` divides a finished pattern without restarting its phase. Cut
  on either side of the midpoint to recolor the middle section or leave a
  gap for a label.

  #manual-example(stacked: true, ```typ
  #let base = kurvst.from-cubic(segment)
  #let L = kurvst.length(base)
  #let decorated = kurvst.pattern(
    base, pattern: kurvst.coil(), amplitude: 0.14, wavelength: 0.4,
    split-at: (L / 2 - 0.32, L / 2 + 0.32),
  )
  #let (left, gap, right) = decorated.parts
  >>>#gallery(("Whole coil", "Three colors", "Leave a gap"), name => cetz.canvas(length: 14mm, {
  >>>  if name == "Whole coil" {
  >>>    kurvst.to-cetz(decorated.path, stroke: inks.first() + 1.2pt)
  >>>  } else {
  >>>    kurvst.to-cetz(left, stroke: inks.first() + 1.2pt)
  >>>    kurvst.to-cetz(right, stroke: inks.at(1) + 1.2pt)
  >>>    if name == "Three colors" {
  >>>      kurvst.to-cetz(gap, stroke: inks.last() + 1.2pt)
  >>>    } else {
  >>>      cetz.draw.content((1.63, 1), [$k$])
  >>>    }
  >>>  }
  >>>}))
  ```)

  Kurvst samples the full carrier, applies the endpoint taper, and fits
  the pattern before splitting it. Each entry in `parts` is an exact
  subdivision of that fit. The complete path remains in `decorated.path`.

  #tip[Cut positions.][
    The gap spans `0.64` units along the carrier. The corresponding section
    of the coil is longer. Kurvst maps each carrier distance to the fitted
    pattern by linear interpolation between sample positions.
  ]

  Cut distances must be finite. Kurvst sorts them and clamps them to
  `[0, L]`. Duplicate cuts and cuts at the endpoints produce empty parts,
  so the number of parts is always one greater than the number of cuts.
  With no cuts, the single part contains the full pattern. A zero-length
  carrier produces only empty parts.

  === Custom patterns

  A custom point pattern specifies one period in the local tangent and
  normal coordinates of the carrier. The following pattern adds a
  tangential displacement to each extremum of a zigzag.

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

  `amplitude` scales both the tangential offset `x` and the normal offset
  `y`. The optional `at` field specifies the position within a period as a
  fraction from `0` to `1`. Omitting `at` spaces the samples evenly.

  With `interpolation: "linear"`, straight segments connect successive
  samples. The `"smooth"` option fits a cubic spline through them.

  === Endpoint anchors

  `anchor-start` and `anchor-end` constrain the two endpoints independently.
  At a phase of $pi / 2$, the unanchored coil starts at a crest, offset from
  the carrier by its full amplitude.

  #manual-example(stacked: true, ```typ
  #let rail = kurvst.line((0, 0), (3, 0))
  #let coil(start, end) = kurvst.pattern(
    rail, pattern: "coil", phase: calc.pi / 2, amplitude: 0.25,
    anchor-start: start, anchor-end: end,
  )
  >>>#gallery(("Neither", "Start", "End", "Both"), label => {
  >>>  let p = coil(label in ("Start", "Both"), label in ("End", "Both"))
  >>>  sketch(p, guide: rail, dots: kurvst.points(rail), length: 11mm)
  >>>})
  ```)

  At a fixed phase, `endpoint-slope` controls the taper near each anchor
  while preserving the endpoint positions.

  #manual-example(stacked: true, ```typ
  #let turn(s) = kurvst.pattern(
    rail, pattern: "coil", phase: calc.pi / 2, amplitude: 0.37,
    wavelength: 1.5, endpoint-slope: s,
  )
  >>>#gallery(("0", "1", "2.5"), s => sketch(turn(float(s)), guide: rail, dots: kurvst.points(rail), length: 14mm))
  ```)

  === Coil fitting and tapering

  A periodic coil tapers at each anchored end. The taper can produce a
  tangential or angled join. A fitted coil instead adjusts the spacing of
  the turns to maintain full amplitude over the length of the carrier.

  #tip[Endpoint slope.][
    `endpoint-slope` sets the initial slope of the taper in the range `0`
    to `3`. The resulting angle also depends on amplitude, wavelength, and
    the normal displacement at the endpoint phase. The setting has no effect
    on unanchored ends or on patterns without a ramp, including fitted coils.
  ]

  #manual-example(stacked: true, ```typ
  #let base = kurvst.from-cubic(segment)
  #let L = kurvst.length(base)
  #let size = (amplitude: 0.16, wavelength: 0.42)

  // 1. Taper the amplitude at both ends.
  #let tapered = kurvst.pattern(base, pattern: kurvst.coil(), ..size)

  // 2. The same taper, leaving each endpoint at an angle.
  #let angled = kurvst.pattern(
    base, pattern: kurvst.coil(), ..size, phase: calc.pi / 2, endpoint-slope: 1,
  )

  // 3. Fit the turns and keep the full amplitude.
  #let coil = kurvst.coil(fit-length: L, ..size)
  #let fitted = kurvst.pattern(
    base,
    pattern: coil,
    amplitude: size.amplitude,
    wavelength: L,
    samples-per-period: coil.points.len() - 1,
    phase: 0,
  )

  >>>#let results = (tapered: tapered, angled: angled, fitted: fitted)
  >>>#gallery(results.keys(), key => sketch(
  >>>  results.at(key), guide: base, length: 14mm, dots: kurvst.points(base),
  >>>))
  ```)

  *Tapered.* A periodic coil uses `endpoint-ramp: true`. The taper extends
  over 75% of a wavelength at each anchored end, up to half the carrier
  length. The normal displacement scales with the taper and the tangential
  displacement with its square.

  *Angled.* The default `endpoint-slope: 0` gives a tangential join. With
  `phase: calc.pi / 2` and `endpoint-slope: 1`, the normal displacement
  has a nonzero initial slope. The taper flattens at full amplitude.

  *Fitted.* `coil(fit-length: L, ..size)` selects inward-facing phases
  with zero displacement at both endpoints. The resulting pattern uses
  `endpoint-ramp: false` and requires no connecting segments.

  The two `wavelength` arguments have different roles. In `coil`, the
  requested spacing determines the number of periods,
  `P = max(1, round(L / wavelength)) - 0.5`. The fitted coil stores all
  `P` periods in one normalized point pattern. In `pattern`, use
  `wavelength: L` to apply that pattern exactly once.

  Set `phase: 0` and `samples-per-period: coil.points.len() - 1` to use
  every fitted interval. Pass the same `amplitude` to both functions because
  the fit depends on the tangential displacement.

  The defaults for `kurvst.coil` are `samples-per-period: 16`,
  `longitudinal-scale: 1.25`, and `fit-length: none`. Only fitted coils
  use the additional options `amplitude: 0.1` and `wavelength: 1.0`.

  Fitting requires finite values for `fit-length`, `wavelength`,
  `amplitude`, and `longitudinal-scale`. The length and wavelength must
  be positive, and the longitudinal scale must be nonnegative.

  To avoid transferring the sample points to Typst, pass a dictionary with
  `kind: "fitted-coil"`, `fit-length: L`, and the fitting options directly
  to `pattern`. Keep the same outer `amplitude`, `wavelength: L`, and
  `phase: 0`. The plugin selects the sample count and uses the same sampler
  as `kurvst.coil(...).points`.

  On a curved carrier, the plugin applies both offsets in the local frame
  at the original sample position. A tangential offset leaves the arc
  distance used to evaluate that frame unchanged.

  == Parallel Paths

  `parallel` fits a path at a signed distance along the normal. In CeTZ's
  y-up coordinates, positive distances offset the curve to the left of its
  direction of travel and negative distances to the right.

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

  `parallel` measures `start-outset` and `end-outset` along the fitted
  offset path. To measure the outsets along the original curve, apply
  `trim` before `parallel`.

  == Stroke Outlines

  `outline` converts a stroke into a closed path. Its interior fill and
  boundary stroke can then be styled independently.

  #manual-example(```typ
  #let base = kurvst.path(
    kurvst.line((-0.6, 0), (0, 0)),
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

  `join` controls the shape of corners and accepts `"miter"`, `"round"`,
  or `"bevel"`. The `cap` option sets both ends of an open path. Use
  `start-cap` and `end-cap` to override either end.

  A butt cap stops at the endpoint. Square and round caps extend half a
  stroke width beyond it. The dashed centerline marks the original path.

  #manual-example(stacked: true, ```typ
  #let corner = kurvst.path(
    kurvst.line((0, 0), (1, 1.5)), kurvst.line-to((2, 0)),
  )
  #let ribbon(join, cap) = kurvst.outline(corner, width: 0.45, join: join, cap: cap)
  >>>#gallery(("miter · butt", "round · round", "bevel · square"), label => {
  >>>  let (join, cap) = label.split(" · ")
  >>>  cetz.canvas(length: 14mm, {
  >>>    kurvst.to-cetz(ribbon(join, cap), fill: rgb("#a9d8c6"), stroke: none)
  >>>    kurvst.to-cetz(corner, stroke: (paint: inks.at(1), thickness: 0.7pt, dash: "dashed"))
  >>>  })
  >>>})
  ```)

  Kurbo produces one contour for each open subpath and an outer and inner
  contour for each closed subpath. Use the default non-zero fill rule. At a
  sharp corner the contour crosses itself inside the shape. The fill covers
  this fold, but a boundary stroke would show it.
  For a complete drawing, see `examples/outline-logo.typ`.

  #tip[Stroking separate contours.][
    CeTZ's `merge-path` connects subpaths with straight segments. These
    segments leave the fill unchanged but become visible when stroked.
    Use `to-native` to stroke the contours separately.
  ]

  == Path Layers

  `layer` offsets a path, selects a section of it, and shifts that section
  along the offset. For an arrow alongside a spline, a fixed length limits
  the size of the arrow on long paths and a ratio limits it on short paths.

  #manual-example(```typ
  #let base = kurvst.hobby-spline(
    ((0, 0), (0.9, 0.8), (1.8, -0.3), (2.8, 0.4)),
  )
  #let layer = kurvst.layer(
    base,
    offset: 0.2, shift: 0.35,
    length: 1.6, ratio: 0.5, resolve-length: "min",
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

  The fixed target `length` is an arc distance. The relative target `ratio`
  is a fraction of the full offset path, measured before trimming. The
  default `resolve-length: "min"` selects the shorter target.

  `layer` centers the section between `start-outset` and `end-outset`.
  A positive `shift` moves the section toward the end of the offset path.
  Kurvst clamps the shift to keep the section within both outsets.

  With `length: 2` and `ratio: 0.5`, the targets agree at four units.
  Red dots mark the endpoints each rule selects.

  #manual-example(stacked: true, ```typ
  #let part(n, rule) = kurvst.layer(
    kurvst.line((0, 0), (n, 0)), length: 2, ratio: 0.5, resolve-length: rule,
  )
  >>>#grid(columns: (auto,) + (1fr,) * 4, column-gutter: 8pt, row-gutter: 10pt,
  >>>  align: center + horizon, [], ..("min", "max", "length", "ratio").map(raw),
  >>>  ..(3, 5).map(n => (text(size: 9pt, [#n units]), ..("min", "max", "length", "ratio").map(rule => {
  >>>    let p = part(n, rule)
  >>>    sketch(p, guide: kurvst.line((0, 0), (n, 0)), dots: kurvst.points(p), length: 6mm)
  >>>  }))).flatten(),
  >>>)
  ```)

  Pass a label's position as `side-point` to set the sign of `offset`
  and place the layer on the same side as the label.

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #cetz.canvas({
    kurvst.to-cetz(base, stroke: gray + 0.5pt)
    for (label, paint) in (
      ((1.5, 1.7), rgb("#1f6f50")),
      ((1.5, 0.3), rgb("#355c9a")),
    ) {
      cetz.draw.circle(
        label, radius: 0.06, fill: paint, stroke: none,
      )
      kurvst.to-cetz(kurvst.layer(
        base, offset: 0.25, length: 1.4,
        side-point: label,
      ), stroke: paint + 1pt)
    }
  })
  ```)

  Kurvst evaluates the tangent at `t = 0.5` on the middle cubic of the
  original path and tests which side of that tangent contains `side-point`.
  For an even number of segments it uses the second of the two middle
  cubics.

  #tip[Consistent offsets across fragments.][
    Even an empty layer records its signed `offset`. Compute the offset
    once on the full carrier and reuse it with `side-point: none` on
    each fragment to preserve the chosen side.
  ]

  == Native Drawing and CeTZ

  `to-native` draws a Kurvst path as a Typst `curve`. Set `unit` to the
  physical length of one path unit.

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let draw(unit) = kurvst.to-native(
    base, unit: unit, stroke: rgb("#1f6f50") + 1pt,
  )
  #stack(dir: ttb, spacing: 5pt, draw(18pt), draw(36pt))
  ```)

  Positive y points down in native Typst and up in CeTZ, so the same curve
  appears vertically flipped. Doubling `unit` from `18pt` to `36pt` doubles
  the curve's dimensions and leaves the stroke width unchanged.

  CeTZ provides coordinate systems, anchors and transforms for 2D and 3D
  drawings. `to-cetz` forwards styles and marks such as arrowheads to
  CeTZ's `merge-path`. The label and coil share the canvas coordinates.

  #manual-example(```typ
  #cetz.canvas({
    let base = kurvst.from-cubic(segment)
    kurvst.to-cetz(base, stroke: rgb("#d72638") + 0.6pt)

    let path = kurvst.pattern(
      base,
      pattern: kurvst.coil(longitudinal-scale: 1.6),
      amplitude: 0.12, wavelength: 0.45,
    )
    kurvst.to-cetz(path, stroke: rgb("#355c9a") + 0.8pt)
    cetz.draw.content((1.5, 1.6), [$k$])
  })
  ```)

  Use `to-cetz-data` to inspect each subpath's origin, closure flag and segments.

  === Transparent crossings

  `cetz.draw.boolean` computes the union, difference or intersection of closed
  paths in one plane. `kurvst.outline` sets each ribbon's width, so both use
  `stroke: none`. CeTZ subtracts a wider copy of the green ribbon from the blue
  one. The gold disk shows through a gap of `(0.6 - 0.4) / 2 = 0.1` units on
  each side.

  #manual-example(```typ
  #cetz.canvas({
    let strand(y) = kurvst.cubic(
      (0, y), (1.6, y), (1.4, -y), (3, -y),
    )
    let (under, over) = (strand(0.8), strand(-0.8))
    let band(path, width, fill: none) = kurvst.to-cetz(
      kurvst.outline(path, width: width, cap: "round"),
      close: true, fill: fill, stroke: none,
    )
    cetz.draw.circle(
      (1.5, 0), radius: 0.8,
      fill: rgb("#ffe2a0"), stroke: none,
    )
    cetz.draw.boolean(
      band(under, 0.4), band(over, 0.6),
      op: "difference", fill: rgb("#355c9a"), stroke: none,
    )
    band(over, 0.4, fill: rgb("#1f6f50"))
  })
  ```)

  The cover's braided cinquefoil uses the same cut at each crossing.
  In `examples/knot-logo.typ`, CeTZ groups the contours of each letter
  into a compound path so the holes stay open when the letters are joined.

  == Path Wire Format

  To inspect or emit paths directly, use the underlying command stream.
  A _wire path_ is a dictionary with an `elements` array. Each element is a
  drawing command, similar to those of Typst's `curve`. The WebAssembly
  plugin converts this array to Kurbo's `BezPath`.

  The following commands reproduce the first example in “Building and
  Joining Paths” and close the contour for filling.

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

  - `move` starts a subpath at `start`.
  - `line` draws a straight segment to `end`.
  - `quad` draws a quadratic Bézier to `end` with control point `control`.
  - `cubic` draws a cubic Bézier to `end` using `control-start` and `control-end`.
  - `close` returns to the start of the subpath. The optional `mode` defaults
    to `"straight"` in paths that Kurvst emits.

  Path operations accept either a wire path or a result dictionary with a
  `path` field, such as the return value of `trim`.

  `elements` returns the raw commands. Use `from-elements` to turn an
  array of commands back into a path. For higher-level inspection, `points`
  returns the endpoints and `segments` returns the equivalent cubic segments.

  Both `path` and `append` omit a fragment's leading `move` when it starts
  at the current point. Otherwise, the `move` starts a separate subpath.

  == Quick Reference

  The `kurvst` module exports the following functions. Path operations
  accept the result dictionaries of other path operations directly.

  #table(
    columns: (auto, 1fr, 1fr),
    table.header([*Task*], [*Functions*], [*Result*]),
    [Construct], [`path`, `line`, `quad`, `cubic`, `arc`, `close`, `line-segment`, `from-cubic`],
    [A path built from fragments.],
    [Interpolate], [`hobby-through`, `hobby-spline`, `split-through`],
    [A smooth path through points, or one part per span.],
    [Edit], [`append`, `from-elements`, `move-to`, `line-to`, `quad-to`, `cubic-to`],
    [A path assembled from raw commands.],
    [Transform], [`trim`, `parallel`, `layer`, `layers`, `outline`],
    [A trimmed, offset, or shortened path, a set of layers, or a stroke outline.],
    [Decorate], [`pattern` with `wave`, `zigzag`, `coil`, or a point pattern],
    [A decorated path and its `parts`.],
    [Query], [`length`, `intersections`, `frames`, `region-samples`, `points`, `segments`, `elements`],
    [Distances, points, tangents, crossings, or drawing commands.],
    [Evaluate], [`point`, `outset-point`, `cubic-point`, `cubic-tangent`, `center-outset`, `resolve-length`],
    [A point or tangent on a cubic, a trim distance, or a visible length.],
    [Draw], [`to-native`, `to-cetz`, `to-cetz-data`, `pattern-to-cetz`],
    [Typst `curve` content or CeTZ elements.],
  )

  == Generated Reference

  The reference examples use `segment` from “Building and Joining Paths”
  and the following three bindings.

  ```typ
  #let base = kurvst.from-cubic(segment)
  #let rail = kurvst.line((0, 0), (3, 0))
  #let knots = ((0, 0), (0.9, 0.8), (1.8, -0.3), (3, 0.4))
  ```

  Gray indicates the reference path. When several paths share a diagram,
  they appear in green, blue, and red, in that order. Red dots mark sample
  points or endpoints.

  #context {
    set text(size: 10pt) if target() == "paged"
    show pad: it => if target() == "html" { html.elem("div", it.body) } else { it }
    show stack: it => if target() == "html" {
      html.elem("div", it.children.filter(child => type(child) == content).join(" "))
    } else { it }
    show h: it => if target() == "html" { " " } else { it }
    show v: it => if target() == "html" { parbreak() } else { it }
    // Tighten Tidy's gap between functions.
    show v.where(amount: 4.8em): it => if target() == "html" { parbreak() } else {
      v(2em, weak: true)
    }
    let tidy-style = dictionary(tidy.styles.default)
    // Keep code and output together, just as in the guide above.
    let _ = tidy-style.insert("show-example", (..args) => tidy.show-example.show-example(
      ..args, layout: example-layout,
    ))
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
      scope: bindings,
    )
    tidy.show-module(
      docs,
      style: tidy-style,
      show-module-name: false,
      enable-cross-references: false,
      break-param-descriptions: false,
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
#show raw.where(block: true, lang: "typ"): set block(
  width: 100%,
  fill: luma(250),
  inset: 8pt,
  radius: 3pt,
)

// The manual's sections start at level 2, below the website's page title.
#set heading(numbering: (_, ..levels) => numbering("1.1", ..levels))
#let title-font = ("Hanken Grotesk", "Libertinus Serif")
#show heading: set text(font: title-font, fill: accent)
#show heading.where(level: 2, body: [Choose an import path]): set heading(numbering: none)
#show heading.where(level: 2): set text(size: 1.15em)
#show heading.where(level: 2): set block(above: 1.8em, below: 0.9em)
// Tidy sets every function, "Parameters" line and parameter as a heading: number
// the functions only, and keep the parameters out of the PDF bookmarks.
#show selector.or(
  heading.where(level: 4),
  heading.where(level: 5),
): set heading(numbering: none, outlined: false, bookmarked: false)
#let reference = heading.where(level: 2, body: [Generated Reference])
// Keep these sections with their first drawing or table.
#show selector.or(
  heading.where(level: 3, body: [Endpoint anchors]),
  heading.where(level: 2, body: [Stroke Outlines]),
  heading.where(level: 2, body: [Path Layers]),
  heading.where(level: 2, body: [Path Wire Format]),
  heading.where(level: 2, body: [Quick Reference]),
): it => pagebreak(weak: true) + it

#{
  import "rosette.typ" as art
  import "wordmark.typ": wordmark
  set par(justify: false)
  set text(size: 12pt, fill: art.night)
  set align(center)
  let slate = rgb("#466863")
  let meta = text.with(font: "DejaVu Sans Mono", size: 9pt, fill: slate)
  let rule = line(length: 100%, stroke: .6pt + art.rule)
  stack(
    dir: ttb,
    grid(
      columns: (1fr, auto), align: left + horizon,
      meta(weight: "bold", tracking: 1pt)[USER MANUAL],
      meta[Version #package-version],
    ),
    14pt, rule,
    1fr,
    text(font: title-font, size: 80pt, wordmark),
    16pt,
    text(font: title-font, size: 21pt, weight: 500, fill: slate, art.subtitle),
    1fr,
    art.rosette(280pt),
    0.4fr,
    [
      Kurvst fits two waves between the parallel edges of a closed spline. \
      CeTZ cuts a gap in the filled outlines at each of the five crossings.
    ],
    1.2fr,
    rule, 14pt,
    [
      #link(online-guide)[Online guide]
      #h(1fr)
      #link(repository + "/tree/main/crates/kurvst/typst/examples")[Examples]
      #h(1fr)
      #link(repository)[Repository]
      #h(1fr)
      #link(repository + "/blob/main/crates/kurvst/typst/LICENSE")[MIT license]
    ],
  )
}

#pagebreak()
#text(font: title-font, size: 22pt, weight: "bold", fill: accent)[Contents]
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
