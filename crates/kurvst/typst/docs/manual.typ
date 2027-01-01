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
  length: 13mm, ..paths,
) = cetz.canvas(length: length, {
  if guide != none { kurvst.to-cetz(guide, stroke: guide-ink + 0.7pt) }
  if controls.len() > 1 {
    cetz.draw.line(..controls, stroke: (paint: guide-ink, thickness: 0.6pt, dash: "dashed"))
    for p in controls {
      cetz.draw.circle(p, radius: 0.055, stroke: guide-ink + 0.75pt, fill: white)
    }
  }
  for (i, path) in paths.pos().enumerate() {
    kurvst.to-cetz(path, stroke: inks.at(calc.rem(i, 3)) + 1.15pt)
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
    cetz.draw.circle(p, radius: 0.075, fill: rgb("#d72638"), stroke: white + 0.55pt)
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

#let _example-code(code) = {
  set par(justify: false, leading: 0.42em)
  show raw.where(block: true): set block(
    width: auto, inset: 0pt, outset: 0pt, fill: none, above: 0pt, below: 0pt,
  )
  show raw: set text(size: 8.5pt)
  code
}

#let _example-listing(code) = block(
  width: 100%,
  outset: 0.5em,
  radius: 4pt,
  fill: gradient.linear(
    dir: ltr,
    (rgb("#f2f8f5"), 0%), (rgb("#f2f8f5"), 55%),
    (white, 84%), (white, 100%),
  ),
  code,
)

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
  block(
    width: 100%, breakable: false, above: 1.3em, below: 1.5em,
    {
      set text(font: "Libertinus Serif", size: 10pt)
      set par(justify: false, leading: 0.42em)
      let source = _example-code(code)
      let figure = scale(zoom, reflow: true, preview)
      layout(size => {
        let gap = 1.2em.to-absolute()
        let code-width = measure(source).width
        let output-width = calc.max(
          measure(figure).width,
          measure(width: size.width, figure).width,
        )
        let beside = not stacked and output-width <= 0.52 * size.width and (
          code-width + output-width + gap <= size.width
        )
        grid(
          columns: if beside { (1fr, auto) } else { (1fr,) },
          align: horizon,
          gutter: gap,
          _example-listing(source),
          align(center, if output-width > size.width {
            scale(size.width / output-width * 100%, reflow: true, figure)
          } else { figure }),
        )
      })
    },
  )
}
#let manual-example(code, stacked: false) = tidy.show-example.show-example(
  code, scope: bindings, mode: "markup",
  layout: example-layout.with(stacked: stacked, zoom: 100%),
)

#let _reference-parameter(render, name, ..args) = {
  let entry = render(name, ..args)
  block(width: 100%, inset: entry.inset, breakable: false, entry.body)
}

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
  2D curve engine, into Typst through a bundled WebAssembly plugin. Using
  Kurbo's `BezPath` representation and arc-length parameterization, Kurvst
  trims Bézier paths by physical distance and decorates them with waves,
  zigzags, and coils whose phase stays continuous across segment joins and
  gaps. It also locates transverse intersections, constructs parallel
  offsets, and expands strokes into closed outlines. Render any finished
  path onto a #link("https://typst.app/universe/package/cetz")[CeTZ] canvas
  with `to-cetz` or emit a standalone Typst `curve` with `to-native`.

  == Choose an import path

  Kurvst requires Typst 0.15.0 or newer. Import it from Typst Universe
  under an alias so `kurvst.line` stays distinct from Typst's built-in
  `line` (the examples throughout this manual also use CeTZ).

  #raw(
    "#import \"@preview/kurvst:" + package-version + "\" as kurvst\n"
      + "#import \"@preview/cetz:0.5.1\" as cetz",
    lang: "typ",
    block: true,
  )

  - *Local package.* For a local installation, replace `@preview` with
    `@local` in the Kurvst import.
  - *GammaLoop checkout.* From the package's `examples/` directory, import
    `"../src/lib.typ"`.

  When copying the package by hand, keep `typst.toml`, `src/`, and
  `kurvst.wasm` together in the same directory.

  == Building and Joining Paths

  Complex drawings rarely consist of a single primitive. `path` stitches
  lines, quadratic Béziers, cubic Béziers, and circular arcs into one
  continuous curve whenever each fragment starts where the previous one
  ended. In the example below, the open circles mark the endpoints returned
  by `points`, including the two internal joins.

  #manual-example(```typ
  #let custom = kurvst.path(
    kurvst.line((0, 0), (0.6, 0.3)),
    kurvst.quad((0.6, 0.3), (1.0, 1.0), (1.4, 0.3)),
    kurvst.cubic(
      (1.4, 0.3), (1.8, -0.4), (2.4, 1.0), (3.0, 0),
    ),
  )
  #cetz.canvas(length: 14mm, {
    kurvst.to-cetz(custom, stroke: rgb("#1f6f50") + 1.1pt)
    for point in kurvst.points(custom) {
      cetz.draw.circle(
        point, radius: 0.055,
        fill: white, stroke: rgb("#1f6f50") + 0.75pt,
      )
    }
  })
  ```)

  If a fragment starts away from the previous endpoint, `path` opens a
  separate subpath; insert a straight `line` to bridge the gap instead. In
  this stadium shape, `line` connects the two semicircles on the left and
  `close()` closes the right side back to the starting point.

  #manual-example(```typ
  #let stadium = kurvst.path(
    kurvst.arc((1, 0.5), 1, 0deg, 180deg),
    kurvst.line((0, 0.5), (0, -0.5)),
    kurvst.arc((1, -0.5), 1, 180deg, 360deg),
    kurvst.close(),
  )
  #cetz.canvas(length: 10mm, kurvst.to-cetz(
    stadium,
    fill: rgb("#edf7f2"),
    stroke: rgb("#1f6f50") + 1.1pt,
  ))
  ```)

  `arc(center, radius, start, stop)` approximates any circular arc with
  cubic segments spanning at most 90° each. On CeTZ's y-up canvas, angles
  increase counterclockwise from the positive x axis, so choosing
  `stop < start` traces the arc clockwise.

  #block(sticky: true)[
    To extend an existing path without rebuilding it from scratch, use
    `append`. The next several examples share a single cubic Bézier
    `segment` defined by two endpoints and two control points as numeric
    `(x, y)` pairs:
  ]

  ```typ
  #let segment = (
    start: (0, 1),
    control-start: (0.85, 0.1),
    control-end: (2.15, 1.9),
    end: (3, 1),
  )
  ```

  #context {
    let body = gallery(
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
    )
    if target() != "paged" {
      html.elem(
        "div",
        attrs: (class: "documentation-static-output"),
        html.frame(block(width: 150mm, body)),
      )
    } else {
      block(width: 100%, breakable: false, inset: 10pt, body)
    }
  }

  The first leg of the control polygon (`start` to `control-start`) sets
  the initial tangent, while the final leg (`control-end` to `end`) sets
  the exit tangent. Converting `segment` with `from-cubic` and extending it
  with `append` joins a straight tail at `segment.end`—aligned with the
  exit tangent for a smooth transition—and because every Kurvst operation
  is pure, the original `base` remains unchanged.

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let extended = kurvst.append(
    base, kurvst.line(segment.end, (3.425, 0.55)),
  )
  #let trimmed = kurvst.trim(extended, start-outset: 0.3)
  #let shifted = kurvst.parallel(trimmed, distance: 0.15)

  #cetz.canvas(length: 14mm, {
    kurvst.to-cetz(extended, stroke: gray + 0.6pt)
    kurvst.to-cetz(shifted, stroke: rgb("#1f6f50") + 1.15pt)
  })
  ```)

  When you know the points a curve should pass through rather than its
  Bézier handles, `hobby-spline` fits a smooth open curve through two or
  more knots in order. Once fitted, any downstream transform—such as the
  green parallel offset and blue wave below—operates directly on the
  spline.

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
  #cetz.canvas(length: 14mm, {
    kurvst.to-cetz(spline, stroke: gray + 0.55pt)
    kurvst.to-cetz(shifted, stroke: rgb("#1f6f50") + 1.1pt)
    kurvst.to-cetz(wiggle, stroke: rgb("#355c9a") + 1.05pt)
    for point in points {
      cetz.draw.circle(
        point, radius: 0.055,
        fill: white, stroke: rgb("#1f6f50") + 0.75pt,
      )
    }
  })
  ```)

  For the common three-point case, `hobby-through(start, through, end)`
  builds a two-cubic path meeting smoothly at `through`, whose individual
  control points you can inspect with `segments`.

  == Cutting, Trimming, and Intersections

  Because diagram edges rarely run all the way to vertex centers, `trim`
  removes a specified arc length within the configured tolerance from
  either end of a path. Setting both outsets to one quarter of
  `kurvst.length(base)` isolates the middle half cleanly.

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let quarter = kurvst.length(base) / 4
  #let middle = kurvst.trim(
    base, start-outset: quarter, end-outset: quarter,
  )
  #cetz.canvas(length: 14mm, {
    kurvst.to-cetz(base, stroke: gray + 0.6pt)
    kurvst.to-cetz(middle, stroke: rgb("#1f6f50") + 1.2pt)
  })
  ```)

  #tip[Arc-length coordinates.][
    Equal steps in the Bézier parameter $t$ generally traverse unequal
    distances along the curve. Measure with `kurvst.length(...)` to obtain
    uniform geometric fractions.
  ]

  Composing `trim` before `parallel` measures the outsets along the
  original gray curve and then offsets only the retained red span by `0.2`
  units.

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let trimmed = kurvst.trim(
    base, start-outset: 0.4, end-outset: 0.2,
  )
  #let shifted = kurvst.parallel(trimmed, distance: 0.2)

  #cetz.canvas(length: 14mm, {
    kurvst.to-cetz(base, stroke: gray + 0.6pt)
    kurvst.to-cetz(trimmed, stroke: rgb("#d72638") + 1.1pt)
    kurvst.to-cetz(shifted, stroke: rgb("#1f6f50") + 1.1pt)
  })
  ```)

  When a multi-segment route needs to be styled span by span—for example,
  consecutive edges in Linnest—`split-through` fits one unified Hobby
  spline across all knots and returns a separate path per span, trimming
  only the outer endpoints so interior joins maintain $G^1$ tangent
  continuity.

  #manual-example(```typ
  #let knots = ((0, 0), (0.9, 0.8), (1.8, -0.3), (3, 0.4))
  #let pieces = kurvst.split-through(
    knots, omega: 0.2,
    start-outset: 0.35, end-outset: 0.2,
  )
  #let (first, middle, last) = pieces.parts
  <<<#cetz.canvas(length: 14mm, {
  <<<  kurvst.to-cetz(first, stroke: rgb("#147356") + 1.15pt)
  <<<  kurvst.to-cetz(middle, stroke: rgb("#385fa2") + 1.15pt)
  <<<  kurvst.to-cetz(last, stroke: rgb("#c84536") + 1.15pt)
  <<<})
  >>>#sketch(first, middle, last, guide: pieces.curve, dots: knots, length: 14mm)
  ```)

  #block(sticky: true)[
    To detect crossings between two curves, `intersections(a, b)` finds all
    transverse hits in order of increasing arc distance along `a`, ignoring
    tangencies and shared endpoints.
  ]

  #manual-example(```typ
  #let a = kurvst.hobby-spline(
    ((0, 0), (1, 1), (2, 0), (3, 1)),
  )
  #let b = kurvst.cubic(
    (0, 0.9), (1, 0), (2, 1.2), (3, 0.2),
  )
  #cetz.canvas(length: 14mm, {
    kurvst.to-cetz(a, stroke: rgb("#1f6f50") + 1.1pt)
    kurvst.to-cetz(b, stroke: rgb("#355c9a") + 1.1pt)
    for hit in kurvst.intersections(a, b) {
      cetz.draw.circle(
        hit.point, radius: 0.075,
        fill: rgb("#d72638"), stroke: white + 0.55pt,
      )
    }
  })
  ```)

  Each crossing record supplies the intersection `point`, segment indices
  `segment-a` and `segment-b`, local parameters `t-a` and `t-b`, and arc
  distances `distance-a` and `distance-b`, refined to `accuracy: 0.001` by
  default. Because arc distances match `trim` directly, calling
  `kurvst.trim(a, start-outset: hit.distance-a)` immediately yields the
  portion of `a` beyond the crossing.

  For placing labels, ticks, or custom marks along a curve, `frames`
  evaluates positions and tangents at any list of arc distances. Given a
  unit tangent `(x, y)` (blue), rotating by 90° gives the left unit normal
  `(-y, x)` (red), letting you offset annotations uniformly along bends.

  #manual-example(```typ
  #let walk = range(6).map(i => 0.25 + i/2)
  #let base = kurvst.from-cubic(segment)
  #cetz.canvas(length: 14mm, {
    kurvst.to-cetz(base, stroke: rgb("#1f6f50") + 1.15pt)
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

  #block(sticky: true)[
    === Endpoint curvature

    Hobby's curl parameter `omega` tunes how sharply the spline bends near
    its two ends without moving any knot; the gray reference below uses the
    default `omega: 1.0`.
  ]

  #manual-example(stacked: true, ```typ
  #let knots = ((0, 0), (0.9, 0.8), (1.8, -0.3), (3, 0.4))
  #let fit(w) = kurvst.hobby-spline(knots, omega: w)
  #let reference = fit(1.0)
  <<<// Renders the "0.2" panel below.
  <<<#cetz.canvas(length: 14mm, kurvst.to-cetz(fit(0.2), stroke: rgb("#1f6f50") + 1.15pt))
  >>>#gallery(("0.2", "1.0", "2.0"), w =>
  >>>  sketch(fit(float(w)), guide: reference, dots: knots, length: 13mm))
  ```)

  #block(sticky: true)[
    == Path Patterns

    Decorating a multi-segment curve segment by segment breaks wave phase at
    every join. Instead, Kurvst's WebAssembly plugin samples the entire
    underlying _carrier_ by arc length and fits the pattern in a single pass,
    keeping waves, zigzags, and coils seamless even across segments of very
    different lengths.
  ]

  #manual-example(stacked: true, ```typ
  #let base = kurvst.from-cubic(segment)
  #let pattern(kind) = kurvst.pattern(
    base, pattern: kind, amplitude: 0.14, wavelength: 0.5,
    coil-longitudinal-scale: 1.6,
  )
  #let kinds = ("wave", "zigzag", "coil")
  <<<// Renders the "coil" panel below.
  <<<#cetz.canvas(length: 14mm, kurvst.to-cetz(pattern("coil"), stroke: rgb("#1f6f50") + 1.15pt))
  >>>#gallery(kinds, kind => sketch(pattern(kind), guide: base, length: 14mm))
  ```)

  Waves and zigzags displace points purely along the carrier's normal,
  whereas a coil also adds a tangential displacement so each loop can curl
  back across itself. Pass a pattern by name or construct a configured
  pattern dictionary directly—such as `kurvst.wave(samples-per-period: 24)`
  for higher sampling density or `kurvst.coil(fit-length: L)` to lock the
  loops neatly to a carrier of length `L`.

  #block(sticky: true)[
    === Split a finished pattern

    To change color mid-edge or open a gap for a crossing or label without
    breaking phase, pass carrier arc distances to `split-at`. Kurvst
    evaluates the full carrier, applies any endpoint taper, fits the
    complete pattern (still returned in `decorated.path`), and subdivides
    the finished curve cleanly into `decorated.parts`.
  ]

  #manual-example(stacked: true, ```typ
  #let base = kurvst.from-cubic(segment)
  #let L = kurvst.length(base)
  #let decorated = kurvst.pattern(
    base, pattern: kurvst.coil(), amplitude: 0.14, wavelength: 0.4,
    split-at: (L / 2 - 0.32, L / 2 + 0.32),
  )
  #let (left, gap, right) = decorated.parts
  <<<// Renders the "Leave a gap" panel below.
  <<<#cetz.canvas(length: 14mm, {
  <<<  kurvst.to-cetz(left, stroke: rgb("#147356") + 1.15pt)
  <<<  kurvst.to-cetz(right, stroke: rgb("#385fa2") + 1.15pt)
  <<<  cetz.draw.content((1.63, 1), [$k$])
  <<<})
  >>>#gallery(("Whole coil", "Three colors", "Leave a gap"), name => cetz.canvas(length: 14mm, {
  >>>  if name == "Whole coil" {
  >>>    kurvst.to-cetz(decorated.path, stroke: inks.first() + 1.15pt)
  >>>  } else {
  >>>    kurvst.to-cetz(left, stroke: inks.first() + 1.15pt)
  >>>    kurvst.to-cetz(right, stroke: inks.at(1) + 1.15pt)
  >>>    if name == "Three colors" {
  >>>      kurvst.to-cetz(gap, stroke: inks.last() + 1.15pt)
  >>>    } else {
  >>>      cetz.draw.content((1.63, 1), [$k$])
  >>>    }
  >>>  }
  >>>}))
  ```)

  #tip[Cut positions.][
    Here the gap spans `0.64` units along the carrier, even though the
    coiled arc itself is longer. Kurvst maps each carrier distance onto the
    fitted pattern by linear interpolation between sample positions.
  ]

  All cut distances must be finite; Kurvst sorts and clamps them to
  `[0, L]`, producing exactly one more part than the number of cuts
  (duplicate or endpoint cuts yield empty parts, an empty cut list returns
  the full pattern as one part, and a zero-length carrier yields empty
  parts).

  #block(sticky: true)[
    === Custom patterns

    Beyond the built-in styles, a custom point pattern defines one repeating
    period in the carrier's local tangent (`x`) and normal (`y`) frame. The
    `hook` pattern below tilts every peak of a zigzag strongly forward and
    backward along the tangent, shown alongside a stock zigzag on the same
    carrier.
  ]

  #manual-example(stacked: true, ```typ
  #let hook = (
    kind: "points",
    name: "hook",
    interpolation: "linear",
    points: (
      (at: 0, x: 0, y: 0),
      (at: 0.25, x: 0.8, y: 1),
      (at: 0.5, x: 0, y: 0),
      (at: 0.75, x: -0.8, y: -1),
      (at: 1, x: 0, y: 0),
    ),
  )
  #let base = kurvst.from-cubic(segment)
  #let draw-pattern(pat) = kurvst.pattern(
    base, pattern: pat, amplitude: 0.16, wavelength: 0.5,
  )
  <<<// Renders the "Custom hook" panel below.
  <<<#cetz.canvas(length: 14mm, {
  <<<  kurvst.to-cetz(base, stroke: gray + 0.55pt)
  <<<  kurvst.to-cetz(draw-pattern(hook), stroke: rgb("#1f6f50") + 1.15pt)
  <<<})
  >>>#gallery(("Standard zigzag", "Custom hook"), label => sketch(
  >>>  draw-pattern(if label == "Custom hook" { hook } else { "zigzag" }),
  >>>  guide: base, length: 16mm,
  >>>))
  ```)

  `amplitude` scales both `x` and `y` uniformly. The optional `at` field
  places each sample as a fraction of the period in `[0, 1]` (omitting it
  spaces samples evenly), while `interpolation` chooses between straight
  `"linear"` segments and a `"smooth"` cubic spline.

  #block(sticky: true)[
    === Endpoint anchors

    By default, decorated paths pull smoothly back onto both endpoints of
    the carrier. Setting `anchor-start` and `anchor-end` independently
    releases either end—for instance, at `phase: calc.pi / 2`, an
    unanchored coil begins right on a crest offset by its full amplitude.
  ]

  #manual-example(stacked: true, ```typ
  #let rail = kurvst.line((0, 0), (3, 0))
  #let coil(start, end) = kurvst.pattern(
    rail, pattern: "coil", phase: calc.pi / 2, amplitude: 0.25,
    anchor-start: start, anchor-end: end,
  )
  <<<// Renders the "Start" panel below.
  <<<#cetz.canvas(length: 14mm, kurvst.to-cetz(coil(true, false), stroke: rgb("#1f6f50") + 1.15pt))
  >>>#let item(label) = {
  >>>  let p = coil(label in ("Start", "Both"), label in ("End", "Both"))
  >>>  stack(dir: ttb, spacing: 5pt,
  >>>    sketch(p, guide: rail, dots: kurvst.points(rail), length: 14mm),
  >>>    text(size: 9pt, fill: inks.first(), label),
  >>>  )
  >>>}
  >>>#grid(columns: (1fr, 1fr), column-gutter: 20pt, row-gutter: 12pt,
  >>>  align: center + horizon,
  >>>  ..("Neither", "Start", "End", "Both").map(item),
  >>>)
  ```)

  #block(sticky: true)[
    When an endpoint is anchored at a fixed phase, `endpoint-slope` tunes how
    steeply the taper leaves the vertex without moving the endpoint itself;
    the dashed blue rays mark the exit tangent at each endpoint.
  ]

  #manual-example(stacked: true, ```typ
  #let turn(s) = kurvst.pattern(
    rail, pattern: "coil", phase: calc.pi / 2, amplitude: 0.37,
    wavelength: 1.5, endpoint-slope: s,
  )
  <<<// Renders the "1" panel below.
  <<<#cetz.canvas(length: 14mm, kurvst.to-cetz(turn(1), stroke: rgb("#1f6f50") + 1.15pt))
  >>>#gallery(("0", "1", "2.5"), s => {
  >>>  let p = turn(float(s))
  >>>  let L = kurvst.length(p)
  >>>  let ends = kurvst.frames(p, (0, L))
  >>>  cetz.canvas(length: 14mm, {
  >>>    kurvst.to-cetz(rail, stroke: rgb("#a4b1b9") + 0.7pt)
  >>>    for (i, f) in ends.enumerate() {
  >>>      let (tx, ty) = f.tangent
  >>>      let norm = calc.sqrt(tx * tx + ty * ty)
  >>>      if norm > 0 {
  >>>        let dir = if i == 0 { 0.85 } else { -0.85 }
  >>>        let q = (f.point.first() + dir * tx / norm, f.point.last() + dir * ty / norm)
  >>>        cetz.draw.line(f.point, q,
  >>>          stroke: (paint: inks.at(1), thickness: 0.85pt, dash: "dashed"))
  >>>      }
  >>>    }
  >>>    kurvst.to-cetz(p, stroke: inks.first() + 1.15pt)
  >>>    for pt in kurvst.points(rail) {
  >>>      cetz.draw.circle(pt, radius: 0.075, fill: rgb("#d72638"), stroke: white + 0.55pt)
  >>>    }
  >>>  })
  >>>})
  ```)

  === Coil fitting and tapering

  A periodic coil tapers smoothly into each anchored vertex (either
  tangentially or at an angle), whereas a _fitted_ coil adjusts the spacing
  of its loops so every turn keeps full amplitude right up to both ends.

  #tip[Endpoint slope.][
    `endpoint-slope` accepts values from `0` to `3`, though the visible
    exit angle also depends on amplitude, wavelength, and the normal
    displacement at the endpoint phase. It has no effect on unanchored ends
    or patterns without a ramp, including fitted coils.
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
  <<<// Renders the "fitted" panel below.
  <<<#cetz.canvas(length: 14mm, kurvst.to-cetz(fitted, stroke: rgb("#1f6f50") + 1.15pt))

  >>>#let results = (tapered: tapered, angled: angled, fitted: fitted)
  >>>#gallery(results.keys(), key => sketch(
  >>>  results.at(key), guide: base, length: 14mm, dots: kurvst.points(base),
  >>>))
  ```)

  - *Tapered.* A periodic coil enables `endpoint-ramp: true`, ramping over
    75% of a wavelength at each anchored end (capped at half the carrier
    length), scaling the normal displacement linearly with the ramp and the
    tangential displacement with its square.
  - *Angled.* Replacing the default `endpoint-slope: 0` (an approximately
    tangential join, leaving only a small residual exit angle from discrete
    sampling) with `phase: calc.pi / 2` and `endpoint-slope: 1` exits each
    endpoint at a nonzero angle before settling to full amplitude.
  - *Fitted.* `kurvst.coil(fit-length: L, ..size)` chooses inward-facing
    endpoint phases with zero displacement (`endpoint-ramp: false`), so the
    loops meet both vertices directly without a taper or end stubs.

  The two `wavelength` arguments play distinct roles in the fitted
  case: `coil` uses the requested spacing to pick a half-integer number of
  periods `P = max(1, round(L / wavelength)) - 0.5` and packs all `P`
  periods into one normalized point pattern, so `pattern` must receive
  `wavelength: L`, `phase: 0`, the same `amplitude`, and
  `samples-per-period: coil.points.len() - 1` to apply it once at full
  resolution. (By default, `kurvst.coil` uses `samples-per-period: 16`,
  `longitudinal-scale: 1.25`, and `fit-length: none`; fitted coils also
  default to `amplitude: 0.1` and `wavelength: 1.0`, requiring positive
  finite length/wavelength and a nonnegative finite longitudinal scale.)

  To skip sending sample points back to Typst, pass a dictionary with
  `kind: "fitted-coil"`, `fit-length: L`, and the fitting options straight
  to `pattern` (keeping the matching outer `amplitude`, `wavelength: L`,
  and `phase: 0`); the plugin picks the sample count using the same sampler
  as `kurvst.coil(...).points`. On curved carriers, both tangent and normal
  offsets are evaluated in the local frame of the original sample position.

  #block(sticky: true)[
    == Parallel Paths

    `parallel` constructs an offset curve at a signed distance along the
    normal. On CeTZ's y-up canvas, positive distances shift the curve to
    the left of its direction of travel and negative distances shift it to
    the right.
  ]

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let left = kurvst.parallel(
    base, distance: 0.2,
    start-outset: 0.5, end-outset: 0.5,
  )
  #let right = kurvst.parallel(base, distance: -0.2)
  #cetz.canvas(length: 14mm, {
    kurvst.to-cetz(base, stroke: gray + 0.6pt)
    kurvst.to-cetz(left, stroke: rgb("#1f6f50") + 1.15pt)
    kurvst.to-cetz(right, stroke: rgb("#355c9a") + 1.15pt)
  })
  ```)

  When you pass `start-outset` or `end-outset` to `parallel`, Kurvst
  measures those distances along the newly fitted offset curve; if you
  prefer to measure outsets along the original path, call `trim` before
  `parallel`.

  #block(sticky: true)[
    == Stroke Outlines

    Sometimes a single stroke is not enough—for instance, when a ribbon
    needs both a fill and an outline, or when cutting one curve out of
    another with Boolean operations. `outline` expands any stroked path
    into a closed contour whose interior and boundary can be styled
    independently.
  ]

  #manual-example(```typ
  #let base = kurvst.path(
    kurvst.line((-0.6, 0), (0, 0)),
    kurvst.cubic((0, 0), (1, 0), (2, 1), (3, 0)),
  )
  #let solid = kurvst.outline(
    base, width: 0.2, cap: "round",
  )
  #cetz.canvas(length: 14mm, {
    kurvst.to-cetz(
      solid,
      fill: rgb("#edf7f2"),
      stroke: rgb("#1f6f50") + 1pt,
    )
    kurvst.to-cetz(base, stroke: gray + 0.55pt)
  })
  ```)

  Corner shapes are set by `join` (`"miter"`, `"round"`, or `"bevel"`),
  while `cap` sets both ends of an open path (or override each end with
  `start-cap` and `end-cap`). A `"butt"` cap stops flush at the endpoint,
  whereas `"square"` and `"round"` caps extend half a stroke width beyond
  the dashed centerline.

  #manual-example(stacked: true, ```typ
  #let corner = kurvst.path(
    kurvst.line((0, 0), (1, 1.5)), kurvst.line-to((2, 0)),
  )
  #let ribbon(join, cap) = kurvst.outline(corner, width: 0.45, join: join, cap: cap)
  <<<// Renders the "round · round" panel below.
  <<<#cetz.canvas(length: 14mm, kurvst.to-cetz(
  <<<  ribbon("round", "round"),
  <<<  fill: rgb("#a9d8c6"), stroke: none,
  <<<))
  >>>#gallery(("miter · butt", "round · round", "bevel · square"), label => {
  >>>  let (join, cap) = label.split(" · ")
  >>>  cetz.canvas(length: 14mm, {
  >>>    kurvst.to-cetz(ribbon(join, cap), fill: rgb("#a9d8c6"), stroke: none)
  >>>    kurvst.to-cetz(corner, stroke: (paint: inks.at(1), thickness: 0.7pt, dash: "dashed"))
  >>>  })
  >>>})
  ```)

  Kurbo emits one contour for each open subpath and an outer/inner pair for
  each closed subpath, intended for the default non-zero fill rule. At
  tight corners the expanded contour can fold across itself inside the
  ribbon—invisible when filled, though visible if stroked. See
  `examples/outline-logo.typ` for a complete drawing built this way.

  #tip[Stroking separate contours.][
    CeTZ's `merge-path` bridges disconnected subpaths with straight
    segments—harmless for fills, but visible when stroked. Use `to-native`
    to stroke multiple contours separately.
  ]

  #block(sticky: true)[
    == Path Layers

    Momentum arrows and callout brackets along curved edges need to stay
    parallel to the edge, never grow longer than a fixed length on long
    curves, and shrink gracefully on short curves. `layer` packages that
    entire pipeline—offsetting a path, trimming a bounded span, and
    shifting it along the offset—into one call.
  ]

  #manual-example(```typ
  #let base = kurvst.hobby-spline(
    ((0, 0), (0.9, 0.8), (1.8, -0.3), (2.8, 0.4)),
  )
  #let layer = kurvst.layer(
    base,
    offset: 0.2, shift: 0.35,
    length: 1.6, ratio: 0.5, resolve-length: "min",
  )
  #cetz.canvas(length: 14mm, {
    kurvst.to-cetz(base, stroke: gray + 0.6pt)
    kurvst.to-cetz(
      layer,
      stroke: rgb("#1f6f50") + 1.15pt,
      mark: (end: ">", fill: rgb("#1f6f50")),
    )
  })
  ```)

  Here `length` requests an absolute arc distance while `ratio` requests a
  fraction of the full untrimmed offset path, and the default
  `resolve-length: "min"` picks whichever is shorter. The resulting span is
  centered between `start-outset` and `end-outset`, then slid forward by
  `shift` (clamped so it never crosses either outset). With `length: 2` and
  `ratio: 0.5`, the two targets meet at four units; red dots below mark the
  endpoints chosen by each rule, with the resulting arc length labeled
  under each bar.

  #manual-example(stacked: true, ```typ
  #let part(n, rule) = kurvst.layer(
    kurvst.line((0, 0), (n, 0)), length: 2, ratio: 0.5, resolve-length: rule,
  )
  <<<// Renders the 3-unit "min" cell below.
  <<<#cetz.canvas(length: 10mm, kurvst.to-cetz(part(3, "min"), stroke: rgb("#1f6f50") + 1.15pt))
  >>>#grid(columns: (auto,) + (1fr,) * 4, column-gutter: 8pt, row-gutter: 10pt,
  >>>  align: center + horizon, [], ..("min", "max", "length", "ratio").map(raw),
  >>>  ..(3, 5).map(n => (text(size: 9pt, [#n units]), ..("min", "max", "length", "ratio").map(rule => {
  >>>    let p = part(n, rule)
  >>>    let len = calc.round(kurvst.length(p), digits: 1)
  >>>    stack(dir: ttb, spacing: 3pt,
  >>>      cetz.canvas(length: 6.6mm, {
  >>>        kurvst.to-cetz(kurvst.line((0, 0), (n, 0)), stroke: rgb("#a4b1b9") + 0.8pt)
  >>>        kurvst.to-cetz(p, stroke: inks.first() + 1.2pt)
  >>>        for pt in kurvst.points(p) {
  >>>          cetz.draw.circle(pt, radius: 0.14, fill: rgb("#d72638"), stroke: white + 0.5pt)
  >>>        }
  >>>      }),
  >>>      text(size: 8pt, fill: rgb("#415962"))[#len],
  >>>    )
  >>>  }))).flatten(),
  >>>)
  ```)

  When a label's coordinates are known rather than the sign of `offset`
  facing it, pass that coordinate as `side-point` and Kurvst chooses the
  sign of `offset` automatically to place the layer on the label's side.

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #cetz.canvas(length: 14mm, {
    kurvst.to-cetz(base, stroke: gray + 0.6pt)
    for (label, paint) in (
      ((1.5, 1.7), rgb("#1f6f50")),
      ((1.5, 0.3), rgb("#355c9a")),
    ) {
      cetz.draw.circle(
        label, radius: 0.065, fill: paint, stroke: none,
      )
      kurvst.to-cetz(kurvst.layer(
        base, offset: 0.25, length: 1.4,
        side-point: label,
      ), stroke: paint + 1.15pt)
    }
  })
  ```)

  To decide the side, Kurvst evaluates the tangent at `t = 0.5` on the
  middle cubic of the original path (the second of the two middle cubics
  when the segment count is even) and checks which half-plane contains
  `side-point`.

  #tip[Consistent offsets across fragments.][
    Even an empty layer records its resolved signed `offset`. Compute the
    signed offset once on the full carrier and reuse it with
    `side-point: none` on each fragment so every piece stays on the same
    side.
  ]

  #block(sticky: true)[
    == Native Drawing and CeTZ

    For lightweight inline graphics without a CeTZ canvas, `to-native` emits
    a native Typst `curve` where `unit` sets the physical length of one path
    unit.
  ]

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let draw(unit) = kurvst.to-native(
    base, unit: unit, stroke: rgb("#1f6f50") + 1.1pt,
  )
  #stack(dir: ttb, spacing: 6pt, draw(24pt), draw(48pt))
  ```)

  Because positive y points downward in native Typst and upward in CeTZ,
  the curve flips vertically; doubling `unit` from `24pt` to `48pt` doubles
  its physical dimensions while keeping stroke thickness unchanged.

  For full figures with anchors, labels, and transforms, `to-cetz` forwards
  strokes, fills, and arrowheads straight to CeTZ's `merge-path`, letting
  Kurvst curves and CeTZ annotations share one coordinate system (use
  `to-cetz-data` to inspect each subpath's origin, closure flag, and
  segments programmatically).

  #manual-example(```typ
  #cetz.canvas(length: 14mm, {
    let base = kurvst.from-cubic(segment)
    kurvst.to-cetz(base, stroke: rgb("#d72638") + 0.75pt)

    let path = kurvst.pattern(
      base,
      pattern: kurvst.coil(longitudinal-scale: 1.6),
      amplitude: 0.12, wavelength: 0.45,
    )
    kurvst.to-cetz(path, stroke: rgb("#355c9a") + 1.05pt)
    cetz.draw.content((1.5, 1.6), [$k$])
  })
  ```)

  === Transparent crossings

  Pairing `kurvst.outline` with `cetz.draw.boolean` produces clean
  over-under crossings over any colored background—no white halo mask
  needed. Below, CeTZ subtracts a `0.6`-unit green ribbon from the
  `0.4`-unit blue strand, leaving a crisp `0.1`-unit transparent gap on
  either side through which the gold disk remains visible.

  #manual-example(```typ
  #cetz.canvas(length: 14mm, {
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

  The braided cinquefoil on the cover uses this exact difference cut at all
  five crossings, and `examples/knot-logo.typ` groups each letter's
  contours into a compound path so interior counters stay open when joined.

  #block(sticky: true)[
    == Path Wire Format

    Underneath the high-level helpers, every Kurvst curve is a plain Typst
    dictionary—a _wire path_—holding an `elements` array of drawing
    commands analogous to Typst's `curve`, which the WebAssembly plugin
    translates directly to Kurbo's `BezPath`. The wire path below recreates
    the opening example from “Building and Joining Paths” and closes it for
    filling.
  ]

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
  #cetz.canvas(length: 14mm, kurvst.to-cetz(
    path,
    fill: rgb("#edf7f2"),
    stroke: rgb("#1f6f50") + 1.1pt,
  ))
  ```)

  - `move` starts a subpath at `start`.
  - `line` draws a straight segment to `end`.
  - `quad` draws a quadratic Bézier to `end`, using `control` to determine
    the endpoint tangents.
  - `cubic` draws a cubic Bézier to `end` with handles `control-start` and
    `control-end`.
  - `close` closes the current subpath back to its start (the optional
    `mode` defaults to `"straight"` in emitted paths).

  Every path operation accepts either a raw wire path or a result
  dictionary with a `path` field (such as the return value of `trim`), so
  calls compose cleanly without unwrapping. Use `elements` and
  `from-elements` to convert between paths and command arrays, or `points`
  and `segments` for higher-level endpoint and cubic inspection. Both
  `path` and `append` drop a fragment's leading `move` whenever it
  coincides with the current point, starting a new subpath only when there
  is a jump.

  #block(sticky: true)[
    == Quick Reference

    The `kurvst` module exports the functions below; path operations accept
    the result dictionaries of other path operations directly.
  ]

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
  points or endpoints. Each reference listing ends with a representative
  rendering or evaluation call; where a figure shows multiple swatches or
  panels, it compares variations of that displayed call.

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
      let _ = tidy-style.insert("show-parameter-block",
        _reference-parameter.with(tidy-style.show-parameter-block))
      let _ = tidy-style.insert("show-function", (fn, style-args) => {
        if style-args.colors == auto { style-args.colors = tidy.styles.default.colors }
        let desc = fn.description
        let fence = desc.position("```")
        let (lead, rest) = if fence != none and fence <= 450 {
          (desc.slice(0, fence), desc.slice(fence))
        } else {
          let split = desc.position("\n\n")
          if split == none or desc.len() <= 450 {
            (desc, "")
          } else {
            (desc.slice(0, split), desc.slice(split))
          }
        }
        block(sticky: true, width: 100%, above: 1.4em, below: 0.4em)[
          #heading(fn.name, level: style-args.first-heading-level + 1)
          #if style-args.enable-cross-references {
            label(style-args.label-prefix + fn.name + "()")
          }
          #if lead.trim() != "" {
            tidy.utilities.eval-docstring(lead, style-args)
          }
        ]
        if rest.trim() != "" {
          tidy.utilities.eval-docstring(rest, style-args)
        }
        block(breakable: style-args.break-param-descriptions, {
          heading(
            tidy.utilities.get-local-name("parameters", style-args: style-args),
            level: style-args.first-heading-level + 2,
          )
          (style-args.style.show-parameter-list)(fn, style-args: style-args)
        })
        for (name, info) in fn.args {
          if style-args.omit-private-parameters and name.starts-with("_") {
            continue
          }
          let types = info.at("types", default: ())
          let description = info.at("description", default: "")
          if description == "" and style-args.omit-empty-param-descriptions { continue }
          (style-args.style.show-parameter-block)(
            name, types, tidy.utilities.eval-docstring(description, style-args),
            style-args,
            show-default: "default" in info,
            default: info.at("default", default: none),
            function-name: style-args.label-prefix + fn.name,
          )
        }
        v(4.8em, weak: true)
      })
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
#show raw.where(block: true): set text(size: 8.5pt)
#show raw.where(block: true): set par(justify: false, leading: 0.42em)
#show raw.where(block: true, lang: "typ"): set block(
  width: 100%,
  breakable: false,
  above: 1.2em,
  below: 1.4em,
  outset: 0.5em,
  inset: 0pt,
  radius: 4pt,
  fill: gradient.linear(
    dir: ltr,
    (rgb("#f2f8f5"), 0%), (rgb("#f2f8f5"), 55%),
    (white, 84%), (white, 100%),
  ),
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
