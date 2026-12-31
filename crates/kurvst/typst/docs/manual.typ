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
// The website takes the cleaned code without placing a paged drawing.
#let example-layout(code, preview, stacked: false, zoom: 100%) = context {
  if target() != "paged" { return code }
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

  Suppose you want to draw a coil along a curved line and leave a gap for a
  label. Where should the next turn start? With Kurvst you can draw the whole
  coil first, then leave out just the piece behind the label.

  In this guide we'll build a cubic Bézier curve, trim it, and draw a second
  curve alongside it. We'll also fit a Hobby spline through a set of points
  and see how to make a pattern follow its bends.

  == Choose an import path

  Let's start by importing Kurvst from Typst Universe. You'll need Typst
  0.15.0 or newer.

  #raw(
    "#import \"@preview/kurvst:" + package-version + "\" as kurvst",
    lang: "typ",
    block: true,
  )

  #tip[Keep the module name.][
    With `kurvst.line` you can still use Typst's own `line` in the same
    document. Importing everything with `*` would shadow `line`, `path`,
    `length`, and other built-ins.
  ]

  If you're working with an unpublished version, choose the import that
  matches your project.

  - *Local package.* Install the package directory in Typst's `@local`
    namespace and change `@preview` to `@local`.
  - *Clinnet template.* Clinnet puts its copy in `build/templates/crates/kurvst/typst/`.
    From `build/templates/`, import `"crates/kurvst/typst/src/lib.typ"`.
  - *GammaLoop checkout.* The examples sit beside `src/` and import
    `"../src/lib.typ"`.

  When you copy the package, keep `typst.toml`, `src/`, and `kurvst.wasm`
  together. The last file is a small WebAssembly plugin built on Kurbo.

  == First Path

  For our first drawing we'll use CeTZ. Each point is a pair of numbers,
  such as `(1.2, -0.4)`. Let's give our cubic two endpoints and two control
  points, and keep this `segment` handy for the examples that follow.

  ```typ
  #import "@preview/cetz:0.5.1" as cetz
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

  The first handle tells the curve which way to set off. The second
  tells it how to arrive. Try moving one of them while leaving the
  endpoints alone.

  Now let's shorten the curve at both ends and draw a parallel curve.
  `from-cubic` turns our segment into a path. Each transform gives us a new
  path dictionary, so we can draw all three together.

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

  Notice the little gray ends peeking out from under the red line. We took
  `0.4` off the start and `0.2` off the end. The green curve follows just the
  red part because we passed `trimmed` to `parallel`.

  == Path Wire Format

  You can pass the whole result of `trim` to the next function. If you're
  curious about the geometry inside, look at its `path` field. This is the
  _wire path_, a dictionary with a single `elements` array.

  Let's write one by hand. The commands mirror Typst's `curve` commands
  and use plain number pairs for the points.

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

  Follow the outline from `(0, 0)`. We used all five kinds of element.

  - `move` starts a subpath at `start`.
  - `line` draws a straight segment to `end`.
  - `quad` draws a quadratic Bézier to `end` with control point `control`.
  - `cubic` draws a cubic Bézier to `end` using `control-start` and `control-end`.
  - `close` returns to the start of the subpath. The optional `mode` defaults
    to `"straight"` in paths that Kurvst emits.

  Kurvst's path functions accept both the raw wire path and the dictionary
  containing it. The Rust plugin converts the wire path to Kurbo's `BezPath`.

  For everyday use, try `line`, `quad`, and `cubic`. Each fragment includes
  its own start point, so you can build the pieces independently. Let's
  draw the same segments again and mark the points where they meet.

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

  Notice that `points` gives us the endpoints, leaving out the control
  points. We've also left off `close`, so the straight edge across the
  bottom is gone.

  What if we want round ends? Let's use `arc(center, radius, start, stop)`
  to build a stadium out of two semicircles and two straight sides.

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

  We only wrote one `line`. The final `close` draws the other side for us.
  Each arc consists of cubic pieces spanning at most 90°. Angles increase
  counterclockwise from the positive x axis in CeTZ's y-up coordinates.
  To go clockwise, choose `stop < start`.

  Now let's add a short straight tail to our first curve. We can pass the
  result of `append` straight to `trim` and `parallel`.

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

  The tail starts at `segment.end`, so the curve and the line form one
  continuous path. Both `path` and `append` flatten fragments and skip a
  leading `move` when the endpoints meet. If they differ, the `move` starts
  a new subpath.

  Use `elements` for the raw commands, `points` for the visited endpoints,
  or `segments` for cubic segment dictionaries. To draw the result, choose
  `to-native` for Typst or `to-cetz` for CeTZ. You can also get the CeTZ
  path data directly with `to-cetz-data`.

  == Paths And Trimming

  How do we pick out the middle half of a curve? Let's measure our cubic
  with `length` and trim a quarter of that distance off each end.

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

  The green part covers half the distance along the curve. You can use
  either outset on its own, too.

  #tip[Measuring a curve.][
    Imagine laying a thread along the curve and straightening it out.
    That's the length `trim` uses. A Bézier parameter of `0.25` needn't
    put you a quarter of the way along the thread.
  ]

  Let's walk along the curve in steps of half a unit. At each stop,
  the blue arrow points ahead and the red one points to our left.
  To get that left normal, turn the unit tangent `(x, y)` into
  `(-y, x)`. You can use it to offset a label.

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

  Now suppose we want to cut a path wherever another one crosses it.
  Let's mark those crossings first.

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

  Each red dot marks a transverse crossing. `intersections(a, b)` skips
  tangencies and path endpoints, and sorts the crossings by distance along
  `a`. You can use `distance-a` and `distance-b` directly to split either path.

  Each record also gives you the `point`, the segment indices `segment-a`
  and `segment-b`, and the local Bézier parameters `t-a` and `t-b`.

  You may have noticed that we gave `cubic` two control points, whereas
  `hobby-spline` took a list of points to pass through. Let's mark those
  points and add a wave to the spline.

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

  The gray spline passes through all four circles. Try moving one of them
  by changing its coordinates in `points`. Both the green parallel path and
  the blue wave follow the new spline.

  `hobby-spline(points)` builds an open path through two or more points.
  For three points you can also use `hobby-through(start, through, end)`.
  Both return paths. Calling `segments` on the latter gives you two cubics
  that meet at `through`.

  If you need to draw each span separately, `split-through` fits the spline,
  trims the outer ends, and gives you one path per consecutive pair of points.
  A drawing package such as Linnest can use those parts for graph edges.

  === How much should the ends bend?

  Look at the first and last dots. We'll leave all four dots in place
  and vary `omega`. The pale line keeps the default fit for comparison.

  #manual-example(stacked: true, ```typ
  #let knots = ((0, 0), (0.9, 0.8), (1.8, -0.3), (3, 0.4))
  #let fit(w) = kurvst.hobby-spline(knots, omega: w)
  #let reference = fit(1.0)
  >>>#gallery(("0.2", "1.0", "2.0"), w =>
  >>>  sketch(fit(float(w)), guide: reference, dots: knots, length: 13mm))
  ```)

  Now try drawing just the spans between the dots. We can shorten the
  two outer ends without opening little gaps at the interior joins.

  #manual-example(```typ
  #let pieces = kurvst.split-through(
    knots, omega: 0.2,
    start-outset: 0.35, end-outset: 0.2,
  )
  #let (first, middle, last) = pieces.parts
  >>>#sketch(first, middle, last, guide: pieces.curve, dots: knots)
  ```)

  == Path Patterns

  Let's go back to our first cubic and try three patterns on it. We'll
  call the path that carries the pattern the _carrier_.

  #manual-example(stacked: true, ```typ
  #let base = kurvst.from-cubic(segment)
  #let pattern(kind) = kurvst.pattern(
    base, pattern: kind, amplitude: 0.14, wavelength: 0.5,
    coil-longitudinal-scale: 1.6,
  )
  #let kinds = ("wave", "zigzag", "coil")
  >>>#gallery(kinds, kind => sketch(pattern(kind), guide: base, length: 14mm))
  ```)

  Follow the gray line through each drawing. All three have
  the same amplitude and wavelength. The coil doubles back because it also
  moves along the tangent.

  Each pattern is an ordinary Typst dictionary. For the defaults you can
  also pass `"wave"`, `"zigzag"`, or `"coil"`. Typst looks up the dictionary
  before calling the WebAssembly plugin.

  === Split a finished pattern

  Let's make room for that label. We'll cut the coil twice, once on each
  side of the midpoint, and draw only the outer pieces in different colors.

  #manual-example(stacked: true, ```typ
  #let base = kurvst.from-cubic(segment)
  #let L = kurvst.length(base)
  #let decorated = kurvst.pattern(
    base, pattern: kurvst.coil(), amplitude: 0.14, wavelength: 0.4,
    split-at: (L / 2 - 0.15, L / 2 + 0.15),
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
  >>>      cetz.draw.content((1.5, 1), [$k$])
  >>>    }
  >>>  }
  >>>}))
  ```)

  Notice how the turns line up across the gap. Kurvst samples the whole
  carrier once, taking care of phase, endpoint tapering, and spline fitting
  before it cuts. Each entry in `parts` is an exact subdivision of the fitted
  path. You can still draw the complete coil using `decorated.path`.

  #tip[How wide is the gap?][
    Here the gap spans `0.3` units along the original carrier. The coil
    itself is longer! Give `split-at` distances along the carrier and Kurvst
    will map them linearly between samples.
  ]

  Cuts must be finite. Kurvst sorts them and clamps them to `[0, L]`.
  Repeated cuts and cuts at either end keep an empty piece, so you always
  get one more part than cuts. With no cuts you get just the full pattern.
  A carrier of length zero gives you empty parts.

  === Custom patterns

  To make a pattern of your own, describe one period with a few points.
  We'll use the same dictionary format as the built-ins and give this
  zigzag a little hook.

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

  Look at the two tips of the hook. We moved the first forward along the
  tangent with `x: 0.15` and the second backward with `x: -0.15`. The `y`
  values move them along the normal. `amplitude` scales both offsets.

  `at` tells Kurvst where each point falls within one wavelength, from `0`
  to `1`. Leave it out to space the points evenly. Try changing
  `interpolation: "linear"` to `"smooth"` to draw a spline through the
  samples and round off the corners.

  === Which ends should touch the line?

  Let's start a quarter turn into a coil. This puts the first crest
  right above the first red dot. Anchor one end at a time and watch
  where the crest goes.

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

  The anchored tips now meet their dots. How steeply should they
  leave them? Let's hold the phase fixed and change just `endpoint-slope`.

  #manual-example(stacked: true, ```typ
  #let turn(s) = kurvst.pattern(
    rail, pattern: "coil", phase: calc.pi / 2, amplitude: 0.37,
    wavelength: 1.5, endpoint-slope: s,
  )
  >>>#gallery(("0", "1", "2.5"), s => sketch(turn(float(s)), guide: rail, dots: kurvst.points(rail), length: 14mm))
  ```)

  === Choose how a coil ends

  A coil moves along the tangent as well as across the path. At either end,
  that motion could put the tip inside a turn. Let's compare three ways to
  bring the coil right up to the endpoints.

  - For a gentle start and finish, taper the first and last turns.
  - To leave the path at an angle, change the slope of the taper.
  - To keep the full amplitude, fit the turns to the length of the path.

  #tip[Choosing a slope.][
    `endpoint-slope` sets the initial slope of the taper from `0` to `3`.
    The angle you see also depends on the amplitude, wavelength, and lateral
    offset at the endpoint phase. This option has no effect on unanchored
    ends or on patterns without a ramp, including fitted coils.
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

  *Tapered.* The coil on the left opens sideways before it starts
  doubling back. With `endpoint-ramp: true`, as on a periodic coil, the
  amplitude tapers over 75% of a wavelength at each anchored end. On short
  paths the taper stops at half the path length. The longitudinal offset
  follows the square of this taper.

  *Angled.* Compare the middle coil with the first. By default,
  `endpoint-slope: 0` makes the coil leave the path tangentially. Here we
  used `1` with `phase: calc.pi / 2` to start at an angle. The ends stay
  attached and the taper levels off as the coil reaches full size.

  *Fitted.* The turns of the right-hand coil keep their full amplitude
  all the way to the ends. `coil(fit-length: L, ..size)` chooses inward-facing
  phases with exactly zero offset at both ends. With `endpoint-ramp: false`
  there's no taper, straight stub, or connector.

  Why do we give `wavelength` twice? In `coil` it's the spacing we'd like.
  Kurvst uses it to fit `P = max(1, round(L / wavelength)) - 0.5` periods
  into one normalized point pattern. In `pattern` we set `wavelength: L`
  so that the entire design appears exactly once.

  Use `phase: 0` and all the samples (`coil.points.len() - 1` intervals).
  Keep the same `amplitude` in both calls because it affects the fit along
  the path.

  By default, `kurvst.coil` uses `samples-per-period: 16`,
  `longitudinal-scale: 1.25`, `fit-length: none`, `amplitude: 0.1`, and
  `wavelength: 1.0`. With `fit-length: none` you get the periodic coil.
  Only fitting uses the last two options.

  For a fitted coil, all four measurements must be finite. Use positive
  `fit-length` and `wavelength`, any finite `amplitude`, and a nonnegative
  `longitudinal-scale`.

  If you only want to draw the coil, you can leave the points in the
  geometry engine. For the `pattern` argument, pass a dictionary with
  `kind: "fitted-coil"`, `fit-length: L`, and the same fitting options.
  Keep the outer `amplitude`, `wavelength: L`, and `phase: 0`. The engine
  chooses the sample count and uses the same sampler as
  `kurvst.coil(...).points`.

  On a bend, each sample moves along its local tangent and normal, just as
  in other point patterns. Kurvst doesn't reevaluate the curve at a shifted
  arc distance.

  == Parallel Paths

  Suppose you want a line on each side of a curve. Imagine walking along
  the curve from start to finish. A positive `distance` puts the new line
  on your left and a negative one puts it on your right.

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

  Notice how the green line stops short at both ends. `parallel` first uses
  Kurbo to fit a path at a fixed normal distance. Only then do `start-outset`
  and `end-outset` remove `0.5` each, measured along the green path.

  == Stroke Outlines

  What if you want a thick line with a border of its own? Let's turn the
  stroke into a closed shape with `outline`. We can then fill the shape
  and stroke its edge independently.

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

  The thin gray line shows our original path. Notice the rounded ends of
  the filled region. You can choose `"butt"`, `"square"`, or `"round"` for
  `cap`, or set `start-cap` and `end-cap` individually. At corners, `join`
  can be `"miter"`, `"round"`, or `"bevel"`.

  Try the three joins on the same sharp corner. The dashed centerline
  stops at the same place each time. Compare the extra ink at its ends.

  #manual-example(stacked: true, ```typ
  #let corner = kurvst.path(
    kurvst.line((0, 0), (1, 1.5)), kurvst.line-to((2, 0)),
  )
  #let ribbon(join, cap) = kurvst.outline(corner, width: 0.45, join: join, cap: cap)
  >>>#gallery(("miter · butt", "round · round", "bevel · square"), label => {
  >>>  let (join, cap) = label.split(" · ")
  >>>  cetz.canvas(length: 14mm, {
  >>>    kurvst.to-cetz(ribbon(join, cap), fill: rgb("#d5ebe4"), stroke: inks.first() + 0.9pt)
  >>>    kurvst.to-cetz(corner, stroke: (paint: inks.at(1), thickness: 0.7pt, dash: "dashed"))
  >>>  })
  >>>})
  ```)

  Kurbo's stroker gives you one contour for each open subpath. A closed
  subpath gives you an outer and an inner contour. Fill these with the
  default non-zero rule. For a complete drawing, see `examples/outline-logo.typ`.

  #tip[An unexpected line across a shape?][
    CeTZ's `merge-path` joins separate subpaths with straight lines. These
    bridges leave the fill unchanged but show up when you stroke the outline.
    Use `to-native` to stroke the contours separately.
  ]

  == Path Layers

  Let's put a short arrow alongside our spline. We'd like the arrow to be
  at most `1.6` units long and to cover at most half the parallel path.
  With `layer` we can specify both limits in one call.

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

  The arrow sits a little past the center. `layer` first offsets the path,
  then measures `length` as a fixed distance and `ratio` as a fraction of
  the full offset path before trimming. By default, `resolve-length: "min"`
  picks the shorter length.

  `start-outset`, `end-outset`, and `shift` are arc distances on that same
  offset path. A positive `shift` moves the shortened section toward the
  end. Kurvst clamps the shift so it respects both outsets.

  Which limit wins if we make the path longer? Let's try two lengths
  and keep the fixed target at two units. The red dots mark the ends
  of the visible piece.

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

  Look down the `length` column. Both strokes are the same size.
  In the `ratio` column the lower one has grown with the line.
  That's why `min` switches from the relative to the fixed length.

  Now suppose you want the arrow on the same side as an edge label.
  You already know where the label is, so let's pass that position as
  `side-point` and let Kurvst choose the sign of the offset.

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #cetz.canvas({
    kurvst.to-cetz(base, stroke: gray + 0.5pt)
    for (label, paint) in (
      ((1.5, 1.7), rgb("#1f6f50")),
      ((1.5, 0.3), rgb("#355c9a")),
    ) {
      cetz.draw.circle(label, radius: 0.06, fill: paint, stroke: none)
      kurvst.to-cetz(kurvst.layer(
        base, offset: 0.25, length: 1.4,
        side-point: label,
      ), stroke: paint + 1pt)
    }
  })
  ```)

  Both calls use `offset: 0.25`, yet each line appears on the side of
  the dot we passed in. Kurvst chooses the side on the original path before it
  offsets or trims anything. This lets a drawing package position a layer
  using just the label location, independently of the graph style or physics.

  #tip[Working with fragments.][
    Even an empty layer records the signed distance in `offset`. Compute
    it once on the full carrier and reuse it with `side-point: none` on
    every fragment to keep them all on the same side.
  ]

  == Native Drawing Primitives

  So far we've drawn our paths in a CeTZ canvas. To put a curve directly
  into a Typst document, pass the same path dictionary to `to-native`.

  #manual-example(```typ
  #let base = kurvst.from-cubic(segment)
  #let draw(unit) = kurvst.to-native(
    base, unit: unit, stroke: rgb("#1f6f50") + 1pt,
  )
  #stack(dir: ttb, spacing: 5pt, draw(18pt), draw(36pt))
  ```)

  Does the bend look familiar? It's our first cubic, flipped vertically.
  Native Typst `curve` coordinates increase downward along the y axis.
  The upper curve uses `18pt` per unit. Doubling that to `36pt` makes the
  lower curve twice as large without thickening its stroke.

  == CeTZ Interoperability

  If you're already using CeTZ, you can use its path merging and styling
  with the very same geometry. Let's add a label above a coil.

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

  We drew the red curve and blue coil with `kurvst.to-cetz` and placed
  $k$ with `cetz.draw.content`. All three use the canvas coordinate system.

  == Quick Reference

  You'll find all these functions in the `kurvst` module. Whenever a
  function returns a path dictionary, you can pass it straight to the
  next path operation.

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

  Let's keep a few paths on hand while we try the options. The examples
  below use the `segment` from “First Path” and these three bindings.

  ```typ
  #let base = kurvst.from-cubic(segment)
  #let rail = kurvst.line((0, 0), (3, 0))
  #let knots = ((0, 0), (0.9, 0.8), (1.8, -0.3), (3, 0.4))
  ```

  Read each picture from left to right. A gray line shows the original
  path. When we draw several paths together, the first is green, the
  second blue and the third red. Red dots mark the points we're looking at.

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
#show heading.where(level: 2, body: [Quick Reference]): it => pagebreak(weak: true) + it

#align(center)[
  #v(25mm)
  #text(size: 35pt, weight: "bold", fill: accent)[Kurvst]
  #v(5mm)
  #text(size: 16pt, fill: muted)[Curves, patterns, and parallel paths for Typst]
  #v(13mm)
  #text(size: 11pt)[User manual · version #package-version]
  #v(14mm)
  #block(width: 76%, inset: 14pt, radius: 5pt, fill: pale-accent)[
    Follow a Bézier curve from its first control points to a finished
    drawing. Along the way we'll trim it, draw parallel paths, and fit
    a coil around its bends.
  ]
  #v(15mm)
  #{
    let wave = kurvst.pattern(
      demo-base, pattern: "coil", amplitude: 0.13, wavelength: 0.33,
      split-at: (1.41, 1.82),
    )
    cetz.canvas(length: 33mm, {
      kurvst.to-cetz(demo-base, stroke: guide-ink + 0.7pt)
      kurvst.to-cetz(wave.parts.first(), stroke: inks.first() + 1.9pt)
      kurvst.to-cetz(wave.parts.last(), stroke: inks.at(1) + 1.9pt)
      cetz.draw.content((1.5, 1.0), box(fill: white, inset: 3pt)[$k$])
    })
  }
  #v(15mm)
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
