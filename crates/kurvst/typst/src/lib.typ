// Public Kurvst API.
//
// Keep path constructors, geometry helpers, and emitters here. The implementation
// lives in `impl.typ`.

// Import each implementation directly so wrappers capture only the function
// they use, rather than repeatedly hashing the complete implementation module.
#import "impl.typ": (
  append as _impl-append,
  arc as _impl-arc,
  outline as _impl-outline,
  center-outset as _impl-center-outset,
  close as _impl-close,
  coil as _impl-coil,
  cubic as _impl-cubic,
  cubic-point as _impl-cubic-point,
  cubic-tangent as _impl-cubic-tangent,
  cubic-to as _impl-cubic-to,
  elements as _impl-elements,
  frames as _impl-frames,
  from-cubic as _impl-from-cubic,
  from-elements as _impl-from-elements,
  hobby-spline as _impl-hobby-spline,
  hobby-through as _impl-hobby-through,
  intersections as _impl-intersections,
  layer as _impl-layer,
  layers as _impl-layers,
  layer-defaults as _impl-layer-defaults,
  length as _impl-length,
  line as _impl-line,
  line-segment as _impl-line-segment,
  line-to as _impl-line-to,
  move-to as _impl-move-to,
  outset-point as _impl-outset-point,
  parallel as _impl-parallel,
  path as _impl-path,
  pattern as _impl-pattern,
  pattern-to-cetz as _impl-pattern-to-cetz,
  point as _impl-point,
  points as _impl-points,
  quad as _impl-quad,
  quad-to as _impl-quad-to,
  region-samples as _impl-region-samples,
  resolve-length as _impl-resolve-length,
  segments as _impl-segments,
  split-through as _impl-split-through,
  to-cetz as _impl-to-cetz,
  to-cetz-data as _impl-to-cetz-data,
  to-native as _impl-to-native,
  trim as _impl-trim,
  wave as _impl-wave,
  zigzag as _impl-zigzag,
)

/// Samples the point and tangent at each arc distance along a path.
///
/// Each stop gives you a `point` and a `tangent`. The tangent tells you
/// which way you're heading, but its length can vary. Here we've drawn
/// the tangents in blue, all the same length. Rotate a blue arrow 90°
/// to the left and you get its red partner.
///
/// ```example
/// #let steps = (0.3, 1.1, 1.9, 2.7)
/// #let frames = kurvst.frames(base, steps, format: "array")
/// #let arrows = frames.map(f => (f.point, f.tangent))
/// >>>#sketch(base, vectors: arrows, normals: true)
/// ```
///
/// Need the samples as bytes? Use `"cbor"` and decode them when you're
/// ready to draw. Try a deliberately loose tolerance, then tighten it
/// and watch the first two dots move. The last one stays at the tip
/// because `4` takes us past the end.
///
/// ```example
/// #let marks(tol) = {
///   let data = kurvst.frames(
///     base, (0.2, 2.6, 4),
///     accuracy: tol, format: "cbor",
///   )
///   cbor(data).map(f => f.point)
/// }
/// >>>#swatches((0.5, 0.0001), tol => sketch(base, dots: marks(tol)))
/// ```
///
/// -> array | bytes
#let frames(
  /// Kurvst path to follow. An empty path gives you `none` at every stop. -> dictionary
  path,
  /// Arc lengths measured from the start, in path units. Kurvst uses
  /// the same measurements as `trim` and keeps your stops in order.
  /// Distances outside the path land on the nearest endpoint. -> array
  distances,
  /// Positive tolerance for measuring arc lengths. Smaller values
  /// locate each stop more precisely. -> int | float
  accuracy: 0.001,
  /// Choose `"array"` for the records or `"cbor"` for the same records
  /// encoded as bytes. -> string
  format: "array"
) = _impl-frames(
  path, distances, accuracy: accuracy, format: format,
)

/// Samples the visible portions of a path in equal arc-length regions.
/// Each region can overlap several cubic parts.
///
/// Hidden parts count toward the length but contribute no points.
/// Each trimmed cubic includes both endpoints, so adjacent samples can
/// share a point.
///
/// Watch the dots get closer as we halve the step. Each color covers
/// one third of the distance along the curve.
///
/// ```example
/// #let parts = ((
///   segments: kurvst.segments(base),
///   visible: true,
/// ),)
/// #let samples(step) = kurvst.region-samples(
///   parts, regions: 3, step: step,
///   unit: 30, accuracy: 0.0001,
/// )
/// >>>#swatches((10, 5), step => cetz.canvas(length: 11mm, {
/// >>>  kurvst.to-cetz(base, stroke: luma(200) + 0.5pt)
/// >>>  for (region, points) in samples(step) {
/// >>>    for p in points { cetz.draw.circle(p, radius: 0.05, stroke: none, fill: inks.at(region)) }
/// >>>  }
/// >>>}))
/// ```
///
/// What if the middle span is hidden? Keep it in `parts` to leave
/// a gap in the samples without moving the region boundaries.
///
/// ```example
/// #let p = kurvst.hobby-spline(knots)
/// #let parts = kurvst.segments(p).enumerate().map(
///   ((i, s)) => (segments: (s,), visible: i != 1),
/// )
/// #let groups = kurvst.region-samples(
///   parts, unit: 30, step: 5,
/// )
/// >>>#sketch(guide: p, dots: groups.map(group => group.last()).join())
/// ```
///
/// -> array
#let region-samples(
  /// Parts with cubic `segments` and a boolean `visible` field. -> array
  parts,
  /// How many regions to sample. With `4`, each covers a quarter of the total length. -> int
  regions: 4,
  /// Coordinate scale applied before the maximum sampling step. -> int | float
  unit: 1,
  /// Maximum control-polygon step after scaling. -> int | float
  step: 4,
  /// Positive arc-length tolerance. -> int | float
  accuracy: 0.001,
) = _impl-region-samples(parts, regions: regions, unit: unit, step: step, accuracy: accuracy)

/// Returns the numeric point `(x, y)`.
///
/// ```example
/// #let a = kurvst.point(0, 0)
/// #let b = kurvst.point(3, 1)
/// #let p = kurvst.point(1, 1)
/// >>>#sketch(kurvst.path(kurvst.line(a, p), kurvst.line-to(b)), guide: kurvst.line(a, b), dots: (a, p, b))
/// ```
///
/// -> array
#let point(
  /// X coordinate. -> int | float
  x,
  /// Y coordinate. -> int | float
  y,
) = _impl-point(x, y)

/// The default geometry options for `layer`. You can override individual
/// entries and pass the dictionary to `layer` with the spread operator.
///
/// ```example
/// #let style = kurvst.layer-defaults
/// #let short = style + (offset: 0.3, ratio: 0.5)
/// #let band = kurvst.layer(base, ..short)
/// >>>#sketch(band, guide: kurvst.layer(base, ..style))
/// ```
///
/// -> dictionary
#let layer-defaults = _impl-layer-defaults

/// Builds one smooth sine wave for `pattern`.
///
/// The dots show the samples in one period. Try a small count first
/// so you can see how the spline runs through them.
///
/// ```example
/// #let wave(n) = kurvst.wave(samples-per-period: n)
/// #let cycle(n) = kurvst.pattern(
///   rail, pattern: wave(n), wavelength: 3,
///   amplitude: 0.45, samples-per-period: n,
/// )
/// >>>#swatches((4, 12), n => sketch(cycle(n), guide: rail,
/// >>>  dots: wave(n).points.map(p => (3 * p.at, 0.45 * p.y))))
/// ```
///
/// -> dictionary
#let wave(
  /// Number of samples used to approximate one wave period. -> int
  samples-per-period: 16,
) = _impl-wave(samples-per-period: samples-per-period)

/// Builds a triangular wave with straight sides and sharp corners.
///
/// ```example
/// #let teeth = kurvst.pattern(
///   rail, pattern: kurvst.zigzag(),
///   amplitude: 0.24, wavelength: 0.75,
/// )
/// >>>#sketch(teeth, guide: rail, dots: kurvst.points(teeth).slice(1, 3))
/// ```
///
/// -> dictionary
#let zigzag() = _impl-zigzag()

/// Builds a smooth coil for `pattern`.
///
/// For a repeating coil, use `kurvst.coil()`. To fit the turns to a particular
/// path, pass its length as `fit-length`.
///
/// Start at zero to get a wave. As the longitudinal scale grows,
/// each turn reaches farther back over the one before it.
///
/// ```example
/// #let loops(scale) = kurvst.coil(
///   longitudinal-scale: scale,
///   samples-per-period: 24,
/// )
/// >>>#swatches((0, 1, 1.8), s => sketch(kurvst.pattern(
/// >>>  rail, pattern: loops(s), amplitude: 0.22, wavelength: 0.65,
/// >>>  samples-per-period: 24,
/// >>>), guide: rail))
/// ```
///
/// Compare the tapered ends of a repeating coil with a full set of
/// turns fitted to the same three units.
///
/// ```example
/// #let size = (amplitude: 0.23, wavelength: 0.65)
/// #let repeat = kurvst.pattern(
///   rail, pattern: "coil", ..size,
/// )
/// #let coil = kurvst.coil(fit-length: 3, ..size)
/// #let fit = kurvst.pattern(
///   rail, pattern: coil, wavelength: 3,
///   amplitude: size.amplitude,
///   samples-per-period: coil.points.len() - 1,
/// )
/// >>>#swatches((("repeat", repeat), ("fit", fit)), p =>
/// >>>  sketch(p, guide: rail, dots: kurvst.points(rail)))
/// ```
///
/// -> dictionary
#let coil(
  /// Number of samples used to approximate one coil period. -> int
  samples-per-period: 16,
  /// How far each turn reaches along the tangent. Use a finite, nonnegative
  /// value when fitting. -> int | float
  longitudinal-scale: 1.25,
  /// How to finish the coil.
  ///
  /// - With `none` the coil repeats and tapers at anchored ends.
  /// - A positive, finite length fits a half-integer number of periods
  ///   with inward-facing ends and no taper.
  ///
  /// Apply the fitted pattern once with `wavelength` equal to `fit-length`,
  /// `phase: 0`, and `samples-per-period` equal to `coil.points.len() - 1`,
  /// where `coil` is the returned dictionary.
  /// -> none | int | float
  fit-length: none,
  /// The finite amplitude used to fit the turns along the path. Pass the
  /// same value to `pattern`. -> int | float
  amplitude: 0.1,
  /// The desired spacing when fitting. It must be positive and finite. -> int | float
  wavelength: 1.0,
) = {
  _impl-coil(
    samples-per-period: samples-per-period,
    longitudinal-scale: longitudinal-scale,
    fit-length: fit-length,
    amplitude: amplitude,
    wavelength: wavelength,
  )
}

/// Moves a point by the given distance in the direction of a target.
/// The point stops at the target. Coincident points stay put.
///
/// Where will we land after one unit? After five? The second step
/// would take us past the end, so we stop there.
///
/// ```example
/// #let step(d) = kurvst.outset-point(
///   (0, 0), (3, 0), distance: d,
/// )
/// >>>#swatches((1, 5), d => sketch(kurvst.line((0, 0), step(d)), guide: rail, dots: (step(d),)))
/// ```
///
/// -> array
#let outset-point(
  /// Point to move. -> array
  from,
  /// The point to move toward. -> array
  toward,
  /// Distance to move from `from` toward `toward`. -> int | float
  distance: 0,
) = _impl-outset-point(from, toward, distance: distance)

/// Starts a new subpath with a `move` element.
///
/// Lift the pen between the two strokes.
///
/// ```example
/// #let pair = kurvst.path(
///   kurvst.move-to((0, 0)),
///   kurvst.line-to((1, 0.7)),
///   kurvst.move-to((2, 0.7)),
///   kurvst.line-to((3, 0)),
/// )
/// >>>#sketch(pair, dots: ((0, 0), (2, 0.7)))
/// ```
///
/// -> dictionary
#let move-to(
  /// New current point and subpath start. -> array
  start,
) = _impl-move-to(start)

/// Builds a `line` element from the current point to `end`.
///
/// ```example
/// #let roof = kurvst.path(
///   kurvst.move-to((0, 0)),
///   kurvst.line-to((1.5, 1)),
///   kurvst.line-to((3, 0)),
/// )
/// >>>#sketch(roof, guide: rail, dots: kurvst.points(roof))
/// ```
///
/// -> dictionary
#let line-to(
  /// Line endpoint. -> array
  end,
) = _impl-line-to(end)

/// Builds a `quad` element from the current point using one control point.
///
/// ```example
/// #let arch = kurvst.path(
///   kurvst.move-to((0, 0)),
///   kurvst.quad-to((1, 1.6), (3, 0)),
/// )
/// >>>#sketch(arch, controls: ((0, 0), (1, 1.6), (3, 0)), dots: kurvst.points(arch))
/// ```
///
/// -> dictionary
#let quad-to(
  /// Quadratic control point. -> array
  control,
  /// Quadratic endpoint. -> array
  end,
) = _impl-quad-to(control, end)

/// Builds a `cubic` element from the current point using two control points.
///
/// ```example
/// #let bend = kurvst.path(
///   kurvst.move-to((0, 0)),
///   kurvst.cubic-to((1, 1), (2, -1), (3, 0)),
/// )
/// >>>#sketch(bend, controls: ((0, 0), (1, 1), (2, -1), (3, 0)), dots: kurvst.points(bend))
/// ```
///
/// -> dictionary
#let cubic-to(
  /// Cubic control point near the start point. -> array
  control-start,
  /// Cubic control point near the endpoint. -> array
  control-end,
  /// Cubic endpoint. -> array
  end,
) = _impl-cubic-to(control-start, control-end, end)

/// Builds a `close` element that returns to the start of the subpath.
///
/// Look at the lower edge. Typst's native renderer can follow the
/// tangents at both ends to close the curve smoothly. CeTZ and the
/// geometry operations close it with a straight segment.
///
/// ```example
/// #let dome = kurvst.cubic(
///   (0, 1), (0, 0), (2, 0), (2, 1),
/// )
/// #let loop(mode) = kurvst.append(
///   dome, kurvst.close(mode: mode),
/// )
/// >>>#swatches(("straight", "smooth"), mode => kurvst.to-native(
/// >>>  loop(mode), unit: 24pt, stroke: inks.first() + 1pt, fill: rgb("#dcf2ea"),
/// >>>))
/// ```
///
/// -> dictionary
#let close(
  /// Native Typst curve close mode. -> string
  mode: "straight",
) = _impl-close(mode: mode)

/// Builds a path dictionary from an array of drawing commands.
///
/// ```example
/// #let commands = (
///   kurvst.move-to((0, 0)),
///   kurvst.line-to((1, 0)),
///   kurvst.quad-to((2, 1.4), (3, 0)),
/// )
/// #let p = kurvst.from-elements(commands)
/// >>>#sketch(p, dots: kurvst.points(p))
/// ```
///
/// -> dictionary
#let from-elements(
  /// Array of Kurvst path elements. -> array
  elements,
) = _impl-from-elements(elements)

/// Joins fragments and elements into a single path dictionary.
///
/// ```example
/// #let path = kurvst.path(
///   kurvst.line((0, 0), (1, 0)),
///   kurvst.quad((1, 0), (2, 1), (3, 0)),
/// )
/// >>>#sketch(path, dots: (kurvst.points(path).at(1),))
/// ```
///
/// The fragments meet at `(1, 0)`, so Kurvst skips the second `move`.
/// If you start elsewhere, you get a new subpath.
/// -> dictionary
#let path(
  /// Path fragments, path elements, or element arrays to concatenate. -> any
  ..parts,
) = _impl-path(..parts)

/// Adds fragments or elements to a path and returns the extended path.
/// The same rules for joining fragments apply as in `path`.
///
/// Add a tail at the last point. The original path is still available
/// if we want to draw it in a different color.
///
/// ```example
/// #let tail = kurvst.line-to((3.7, 0.25))
/// #let extended = kurvst.append(base, tail)
/// >>>#sketch(extended, base, dots: (segment.end,))
/// ```
///
/// -> dictionary
#let append(
  /// Base Kurvst path dictionary. -> dictionary
  path,
  /// Path fragments, path elements, or element arrays to append. -> any
  ..parts,
) = _impl-append(path, ..parts)

/// Builds a straight path from `start` to `end`.
///
/// ```example
/// #let slope = kurvst.line((0, 0), (3, 1))
/// >>>#sketch(slope, guide: rail, dots: kurvst.points(slope))
/// ```
///
/// -> dictionary
#let line(
  /// Start point. -> array
  start,
  /// Endpoint. -> array
  end,
) = _impl-line(start, end)

/// Builds a quadratic Bézier path with one control point.
///
/// Move the control point to the right. The ends stay put.
///
/// ```example
/// #let arch(x) = kurvst.quad(
///   (0, 0), (x, 1.6), (3, 0),
/// )
/// >>>#swatches((0.5, 2.5), x => sketch(arch(x),
/// >>>  controls: ((0, 0), (x, 1.6), (3, 0)), dots: kurvst.points(arch(x)), length: 9mm))
/// ```
///
/// -> dictionary
#let quad(
  /// Start point. -> array
  start,
  /// Quadratic control point. -> array
  control,
  /// Endpoint. -> array
  end,
) = _impl-quad(start, control, end)

/// Builds a cubic Bézier path with two control points.
///
/// Follow the dashed lines at either end to see which way the curve
/// leaves the first dot and arrives at the last one.
///
/// ```example
/// #let s = kurvst.cubic(
///   (0, 0), (0.5, 1), (2.5, -1), (3, 0),
/// )
/// >>>#sketch(s, controls: ((0, 0), (0.5, 1), (2.5, -1), (3, 0)), dots: kurvst.points(s))
/// ```
///
/// -> dictionary
#let cubic(
  /// Start point. -> array
  start,
  /// Cubic control point near `start`. -> array
  control-start,
  /// Cubic control point near `end`. -> array
  control-end,
  /// Endpoint. -> array
  end,
) = _impl-cubic(start, control-start, control-end, end)

/// Approximates a circular arc with cubic segments of at most 90° each.
/// For a semicircle, try `kurvst.arc((0, 0), 1, 0deg, 180deg)`.
///
/// Both arcs start on the right. The smaller one goes clockwise.
///
/// ```example
/// #let a = kurvst.arc((0, 0), 1, 0deg, 150deg)
/// #let b = kurvst.arc((0, 0), 0.7, 0deg, -90deg)
/// >>>#sketch(a, b, guide: kurvst.line((0, 0), (1, 0)), dots: ((0, 0), (1, 0), (0.7, 0)))
/// ```
///
/// -> dictionary
#let arc(
  /// Arc center. -> array
  center,
  /// Positive arc radius. -> int | float
  radius,
  /// Start angle, measured counterclockwise from the positive x axis. -> angle
  start,
  /// End angle. Use `stop < start` to go clockwise. -> angle
  stop,
) = _impl-arc(center, radius, start, stop)

/// Turns a cubic segment dictionary into a path you can trim or draw.
///
/// ```example
/// #let p = kurvst.from-cubic(segment)
/// #let end = kurvst.trim(p, start-outset: 2)
/// >>>#sketch(end, guide: p, controls: segment.values())
/// ```
///
/// -> dictionary
#let from-cubic(
  /// Segment with `start`, `control-start`, `control-end`, and `end`. -> dictionary
  segment,
) = _impl-from-cubic(segment)

/// Represents a straight line as a cubic segment dictionary.
///
/// A straight segment has control points too. Here they lie on the line.
///
/// ```example
/// #let s = kurvst.line-segment((0, 0), (3, 0.7))
/// #let p = kurvst.from-cubic(s)
/// >>>#sketch(p, dots: (s.control-start, s.control-end))
/// ```
///
/// -> dictionary
#let line-segment(
  /// Start point. -> array
  start,
  /// Endpoint. -> array
  end,
) = _impl-line-segment(start, end)

/// Returns the path's drawing commands in order.
///
/// Keep the move and the two strokes but drop the closing edge.
///
/// ```example
/// #let hood = kurvst.path(
///   kurvst.quad((0, 0), (1, 2), (2, 0.4)),
///   kurvst.line-to((3, 0)), kurvst.close(),
/// )
/// #let commands = kurvst.elements(hood)
/// #let open = kurvst.from-elements(
///   commands.slice(0, -1),
/// )
/// >>>#sketch(open, guide: hood, dots: kurvst.points(open))
/// ```
///
/// -> array
#let elements(
  /// Kurvst path dictionary to inspect. -> dictionary
  path,
) = _impl-elements(path)

/// Returns the points the path visits, including moves and closing points.
/// Control points stay out of the list.
///
/// ```example
/// #let p = kurvst.append(
///   base, kurvst.line-to((3.6, 0.4)),
/// )
/// #let visits = kurvst.points(p)
/// >>>#sketch(p, controls: segment.values(), dots: visits)
/// ```
///
/// -> array
#let points(
  /// Kurvst path dictionary to inspect. -> dictionary
  path,
) = _impl-points(path)

/// Evaluates a cubic Bézier segment at `t`.
/// With `0` you get its start point and with `1` its endpoint.
///
/// Mark three equally spaced parameters. How far apart are they
/// on the curve?
///
/// ```example
/// #let ts = (0.25, 0.5, 0.75)
/// #let dots = ts.map(t =>
///   kurvst.cubic-point(segment, t)
/// )
/// >>>#sketch(base, dots: dots)
/// ```
///
/// -> array
#let cubic-point(
  /// Segment with `start`, `control-start`, `control-end`, and `end`. -> dictionary
  segment,
  /// Segment parameter in the range `[0, 1]`. -> int | float
  t,
) = _impl-cubic-point(segment, t)

/// Evaluates the tangent vector of a cubic segment at `t`.
/// The vector is unnormalized.
///
/// The arrows show direction. We've given them the same length so
/// it's easy to compare their slopes.
///
/// ```example
/// #let arrows = (0.25, 0.5, 0.75).map(t => (
///   kurvst.cubic-point(segment, t),
///   kurvst.cubic-tangent(segment, t),
/// ))
/// >>>#sketch(base, vectors: arrows, dots: arrows.map(pair => pair.first()))
/// ```
///
/// -> array
#let cubic-tangent(
  /// Segment with `start`, `control-start`, `control-end`, and `end`. -> dictionary
  segment,
  /// Segment parameter in the range `[0, 1]`. -> int | float
  t,
) = _impl-cubic-tangent(segment, t)

/// Returns the drawable parts of a path as cubic segment dictionaries.
///
/// Draw each cubic in its own color.
///
/// ```example
/// #let p = kurvst.hobby-spline(knots)
/// #let spans = kurvst.segments(p)
/// #let paths = spans.map(kurvst.from-cubic)
/// >>>#sketch(..paths, dots: knots)
/// ```
///
/// -> array
#let segments(
  /// Kurvst path dictionary to convert. -> dictionary
  path,
) = _impl-segments(path)

/// Measures the distance along a path.
///
/// Stretch a thread along the curve, then compare it with a straight
/// line between the same two points.
///
/// ```example
/// #let size(p) = calc.round(
///   kurvst.length(p, accuracy: 0.0001),
///   digits: 3,
/// )
/// #let chord = kurvst.line(segment.start, segment.end)
/// >>>#swatches((base, chord).map(p => (str(size(p)), p)),
/// >>>  p => sketch(p, dots: kurvst.points(p)))
/// ```
///
/// -> int | float
#let length(
  /// Kurvst path dictionary to measure. -> dictionary
  path,
  /// Tolerance for arc lengths in the Rust geometry engine. -> float
  accuracy: 0.001,
) = _impl-length(path, accuracy: accuracy)

/// Finds transverse crossings in order of increasing distance along `a`.
///
/// Each crossing gives you `point`, the arc distances `distance-a` and
/// `distance-b`, segment indices `segment-a` and `segment-b`, and local
/// parameters `t-a` and `t-b`. Tangencies and path endpoints are skipped.
///
/// ```example
/// #let a = kurvst.hobby-spline(knots)
/// #let b = kurvst.line((0, 0.2), (3, 0.2))
/// #let hits = kurvst.intersections(
///   a, b, accuracy: 0.0001,
/// )
/// #let dots = hits.map(hit => hit.point)
/// >>>#sketch(a, b, dots: dots)
/// ```
///
/// -> array
#let intersections(
  /// First Kurvst path dictionary. -> dictionary
  a,
  /// Second Kurvst path dictionary. -> dictionary
  b,
  /// Absolute geometry and arc-length tolerance. -> float
  accuracy: 0.001,
) = _impl-intersections(a, b, accuracy: accuracy)

/// Chooses a visible length from a fixed distance and a fraction of the path.
///
/// For example, `kurvst.resolve-length(10, length: 6, ratio: 0.5)` returns
/// `5`. With a named method, a single positive target wins by itself, and
/// no positive targets give `none`.
///
/// The colored bar starts at zero. Compare a fixed two units with
/// half of our three-unit line, then try a rule of your own.
///
/// ```example
/// #let target(method) = kurvst.resolve-length(
///   3, length: 2, ratio: 0.5, method: method,
/// )
/// #let mean = v => (v.length + v.ratio) / 2
/// >>>#swatches(("min", "max", "length", "ratio", "mean", "full"), key => {
/// >>>  let n = target(if key == "mean" { mean } else { key })
/// >>>  sketch(kurvst.line((0, 0), (if n == none { 3 } else { n }, 0)), guide: rail, dots: ((1.5, 0), (2, 0)))
/// >>>})
/// ```
///
/// -> none | int | float
#let resolve-length(
  /// Full base path arc length. -> int | float
  base-length,
  /// Fixed target arc length. -> none | int | float
  length: none,
  /// Relative target length as a fraction of `base-length`. -> none | int | float
  ratio: none,
  /// How to choose between two positive targets.
  ///
  /// - `"min"` or `"shorter"` takes the shorter distance.
  /// - `"max"` or `"longer"` takes the longer distance.
  /// - `"length"` or `"fixed"` takes the fixed distance.
  /// - `"ratio"` or `"relative"` takes the relative distance.
  /// - `"none"` or `"full"` returns `none`.
  ///
  /// You can also supply a function. It receives one dictionary with
  /// `base-length`, `length`, and `ratio`, even if a target is missing.
  /// Here `ratio` is already a distance. Missing or nonpositive targets
  /// appear as `none`. -> string | function
  method: "min",
) = {
  _impl-resolve-length(
    base-length,
    length: length,
    ratio: ratio,
    method: method,
  )
}

/// Computes how much more to trim from each end to center a shorter layer.
/// If the target already covers the available length, the result is `0`.
///
/// The upper piece is what's left after the first trim. The lower
/// piece sits in its middle. Try making the first trim longer.
///
/// ```example
/// #let extra = kurvst.center-outset(
///   3, length: 1.5, ratio: 0.4,
///   resolve-length: "min",
///   start-outset: 0.6, end-outset: 0.2,
/// )
/// #let rest = kurvst.trim(
///   rail, start-outset: 0.6, end-outset: 0.2,
/// )
/// #let middle = kurvst.trim(
///   rest, start-outset: extra, end-outset: extra,
/// )
/// >>>#stack(dir: ttb, spacing: 7pt,
/// >>>  sketch(rest, guide: rail, dots: kurvst.points(rest)),
/// >>>  sketch(middle, guide: rail, dots: kurvst.points(middle)),
/// >>>  [#calc.round(extra, digits: 2) more at each end],
/// >>>)
/// ```
///
/// -> int | float
#let center-outset(
  /// Full base path arc length. -> int | float
  base-length,
  /// Fixed target visible length. -> none | int | float
  length: none,
  /// Relative target visible length as a fraction of `base-length`. -> none | int | float
  ratio: none,
  /// How to combine `length` and `ratio`. See `method` in `resolve-length`. -> string | function
  resolve-length: "min",
  /// Already-applied trim at the start of the path. -> int | float
  start-outset: 0,
  /// Already-applied trim at the end of the path. -> int | float
  end-outset: 0,
) = _impl-center-outset(
  base-length,
  length: length,
  ratio: ratio,
  resolve-length: resolve-length,
  start-outset: start-outset,
  end-outset: end-outset,
)

/// Trims a path by distance along the curve from either or both ends.
///
/// Compare removing one unit at the start, at the end, and half
/// a unit from each.
///
/// ```example
/// #let part(a, b) = kurvst.trim(
///   base, start-outset: a, end-outset: b,
///   accuracy: 0.0001,
/// )
/// >>>#swatches((("start", 1, 0), ("end", 0, 1), ("both", 0.5, 0.5)), (a, b) => {
/// >>>  let p = part(a, b)
/// >>>  sketch(p, guide: base, dots: kurvst.points(p))
/// >>>})
/// ```
///
/// -> dictionary
#let trim(
  /// Kurvst path dictionary to trim. -> dictionary
  path,
  /// Arc length removed from the start. -> int | float
  start-outset: 0,
  /// Arc length removed from the end. -> int | float
  end-outset: 0,
  /// Tolerance for arc lengths in the Rust geometry engine. -> float
  accuracy: 0.001,
) = {
  _impl-trim(
    path,
    start-outset: start-outset,
    end-outset: end-outset,
    accuracy: accuracy,
  )
}

/// Fits a smooth, open Hobby curve through three points.
/// Its two cubic segments meet at `through`.
///
/// All three curves visit the same red dots. Watch the direction
/// in which the curve leaves the first one.
///
/// ```example
/// #let arch(w) = kurvst.hobby-through(
///   (0, 0), (1, 0.9), (3, 0),
///   omega: w, accuracy: 0.0001,
/// )
/// >>>#swatches((0.2, 1.0, 2.0), w =>
/// >>>  sketch(arch(w), guide: rail, dots: kurvst.points(arch(w)), length: 9mm))
/// ```
///
/// -> dictionary
#let hobby-through(
  /// Start point. -> array
  start,
  /// Intermediate point that the curve passes through. -> array
  through,
  /// Endpoint. -> array
  end,
  /// Hobby curl/tension parameter. -> float
  omega: 1.0,
  /// How closely the Rust geometry engine approximates the curve. -> float
  accuracy: 0.001,
) = {
  _impl-hobby-through(start, through, end, omega: omega, accuracy: accuracy)
}

/// Fits an open Hobby spline through the points in the order you give them.
///
/// Compare `omega` values of `0.2` (green), `1.0` (gray) and `2.0` (blue).
/// Watch the turns near the outer knots.
///
/// ```example
/// #let fit(w) = kurvst.hobby-spline(
///   knots, omega: w, accuracy: 0.0001,
/// )
/// >>>#sketch(fit(0.2), fit(2.0), guide: fit(1.0), dots: knots, length: 14mm)
/// ```
///
/// -> dictionary
#let hobby-spline(
  /// Two or more points for the open spline to pass through. -> array
  points,
  /// Hobby curl/tension parameter. -> float
  omega: 1.0,
  /// How closely the Rust geometry engine approximates the curve. -> float
  accuracy: 0.001,
) = {
  _impl-hobby-spline(points, omega: omega, accuracy: accuracy)
}

/// Repeats a pattern along a path, keeping its phase across segment boundaries.
///
/// Start with the same line and change just the pattern. The coil
/// has an extra control for the reach of each turn.
///
/// ```example
/// #let draw(kind) = kurvst.pattern(
///   rail, pattern: kind, amplitude: 0.22,
///   wavelength: 0.75, samples-per-period: 24,
///   coil-longitudinal-scale: 1.5,
/// )
/// >>>#swatches(("wave", "zigzag", "coil"), kind => sketch(draw(kind), guide: rail))
/// ```
///
/// What happens if we round off the zigzag? Four steps per period
/// put a sample right at each peak and valley. Compare the straight
/// lines between them with the spline through the same points.
///
/// ```example
/// #let motif(style) = (
///   kind: "points", interpolation: style,
///   points: (0, 1, 0, -1, 0).map(y => (x: 0, y: y)),
/// )
/// #let repeat(style) = kurvst.pattern(
///   rail, pattern: motif(style), amplitude: 0.36,
///   wavelength: 1.5, samples-per-period: 4,
/// )
/// >>>#swatches(("linear", "smooth"), s => sketch(repeat(s), guide: rail))
/// ```
///
/// Back to the wave. First double its height, then double the spacing.
///
/// ```example
/// #let ripple(a, w) = kurvst.pattern(
///   rail, amplitude: a, wavelength: w,
/// )
/// >>>#swatches((("original", 0.14, 0.75), ("height", 0.28, 0.75), ("spacing", 0.14, 1.5)),
/// >>>  (a, w) => sketch(ripple(a, w), guide: rail))
/// ```
///
/// A quarter turn moves the crest to the start. Leave the ends free
/// to see the full displacement.
///
/// ```example
/// #let shifted(angle) = kurvst.pattern(
///   rail, amplitude: 0.2, phase: angle,
///   anchor-start: false, anchor-end: false,
/// )
/// >>>#swatches((("0", 0), ("π/2", calc.pi / 2)), angle =>
/// >>>  sketch(shifted(angle), guide: rail, dots: kurvst.points(rail)))
/// ```
///
/// Which end should meet its red dot? Here we anchor just the start,
/// just the end, then both.
///
/// ```example
/// #let anchored(a, b) = kurvst.pattern(
///   rail, pattern: "coil", phase: calc.pi / 2,
///   amplitude: 0.22, anchor-start: a,
///   anchor-end: b,
/// )
/// >>>#swatches((("start", true, false), ("end", false, true), ("both", true, true)),
/// >>>  (a, b) => sketch(anchored(a, b), guide: rail, dots: kurvst.points(rail)))
/// ```
///
/// Look closely at the first turn. The slope changes how it leaves
/// the line while keeping the tip in place.
///
/// ```example
/// #let taper(s) = kurvst.pattern(
///   rail, pattern: "coil", amplitude: 0.32,
///   wavelength: 1.5, phase: calc.pi / 2,
///   endpoint-slope: s,
/// )
/// >>>#swatches((0, 1, 2.5), s => sketch(taper(s), guide: rail, dots: kurvst.points(rail)))
/// ```
///
/// Change color twice or leave a gap. Follow the last crest across
/// the two rows to check that the phase hasn't moved.
///
/// ```example
/// #let wave = kurvst.pattern(
///   rail, amplitude: 0.23, wavelength: 0.7,
///   split-at: (1.2, 1.65), accuracy: 0.0001,
/// )
/// #let (a, gap, b) = wave.parts
/// >>>#stack(dir: ttb, spacing: 8pt, sketch(a, b, gap), sketch(a, b))
/// ```
///
/// Try changing the cuts. The untouched `wave.path` is still available.
/// -> dictionary
#let pattern(
  /// Base Kurvst path dictionary. -> dictionary
  path,
  /// What to repeat along the path. You can pass
  ///
  /// - a name such as `"wave"`, `"zigzag"`, or `"coil"`,
  /// - a pattern dictionary from `wave`, `zigzag`, or `coil`,
  /// - your own `kind: "points"` dictionary with `"linear"` or `"smooth"`
  ///   interpolation, or
  /// - a `kind: "fitted-coil"` dictionary for native fitting. -> string | dictionary
  pattern: "wave",
  /// Normal amplitude of the pattern in path units. -> int | float
  amplitude: 0.1,
  /// Distance along the base path covered by one period. -> int | float
  wavelength: 1.0,
  /// Initial phase offset in radians. -> int | float
  phase: 0,
  /// Samples per period for built-in names and smooth point patterns. -> int
  samples-per-period: 16,
  /// How far the turns reach along the path when you pass `"coil"`. -> int | float
  coil-longitudinal-scale: 1.25,
  /// Force the generated path to start on the base path. -> bool
  anchor-start: true,
  /// Force the generated path to end on the base path. -> bool
  anchor-end: true,
  /// The initial slope of the taper at an anchored end, from `0` to `3`.
  /// With `0` the pattern leaves the path tangentially. A positive slope
  /// can give an angled end if the lateral offset at that phase is nonzero.
  /// The slope doesn't specify an angle. It has no effect on unanchored
  /// ends or patterns without a ramp, including fitted coils. -> int | float
  endpoint-slope: 0,
  /// Finite distances along the base path at which to cut the finished
  /// pattern. For example, `(1, 2)` gives you three drawable `parts` and
  /// leaves the full `path` intact. Kurvst sorts the cuts and clamps them
  /// to the path. Duplicate cuts and endpoint cuts keep empty parts. -> array
  split-at: (),
  /// How closely the Rust geometry engine approximates the curve. -> float
  accuracy: 0.001,
) = _impl-pattern(
  path,
  pattern: pattern,
  amplitude: amplitude,
  wavelength: wavelength,
  phase: phase,
  samples-per-period: samples-per-period,
  coil-longitudinal-scale: coil-longitudinal-scale,
  anchor-start: anchor-start,
  anchor-end: anchor-end,
  endpoint-slope: endpoint-slope,
  split-at: split-at,
  accuracy: accuracy,
)

/// Draws a pattern directly on a CeTZ canvas.
/// Pass geometry options as you would to `pattern` and put the drawing
/// options in `style`.
///
/// ```example
/// #cetz.canvas({
///   kurvst.pattern-to-cetz(
///     rail, pattern: "zigzag", unit: 1.3,
///     amplitude: 0.18, wavelength: 0.6,
///     style: (stroke: teal + 1.2pt),
///   )
/// })
/// ```
///
/// -> array
#let pattern-to-cetz(
  /// Base Kurvst path dictionary. -> dictionary
  path,
  /// Scale applied to the generated coordinates. -> int | float | length
  unit: 1,
  /// CeTZ drawing style. -> dictionary
  style: (:),
  /// Named options for `pattern`. -> arguments
  ..options,
) = _impl-pattern-to-cetz(path, unit: unit, style: style, ..options.named())

/// Fits a parallel path at a fixed normal distance, then trims its ends.
///
/// The green curve goes left as you follow the path. Trim it at
/// both ends and leave the blue one at full length.
///
/// ```example
/// #let left = kurvst.parallel(
///   base, distance: 0.26,
///   start-outset: 0.55, end-outset: 0.25,
/// )
/// #let right = kurvst.parallel(base, distance: -0.26)
/// >>>#sketch(left, right, guide: base, dots: kurvst.points(left))
/// ```
///
/// For a closer look at fitting, mark the ends of the fitted cubics.
/// Tightening `accuracy` adds pieces. The last two rows match because
/// the current engine accepts `optimize` without changing the fit.
///
/// ```example
/// #let fit(tol, opt) = kurvst.parallel(
///   base, distance: 0.2,
///   accuracy: tol, optimize: opt,
/// )
/// >>>#swatches((("0.01 · off", 0.01, false), ("0.0001 · off", 0.0001, false),
/// >>>  ("0.0001 · on", 0.0001, true)), (tol, opt) => {
/// >>>  let p = fit(tol, opt)
/// >>>  sketch(p, guide: base, dots: kurvst.points(p))
/// >>>})
/// ```
///
/// -> dictionary
#let parallel(
  /// Base Kurvst path dictionary. -> dictionary
  path,
  /// Signed distance along the normal. Positive values go left as you
  /// follow the path and negative values go right. -> int | float
  distance: 0,
  /// Arc length removed from the start of the offset path. -> int | float
  start-outset: 0,
  /// Arc length removed from the end of the offset path. -> int | float
  end-outset: 0,
  /// How closely the Rust geometry engine approximates the curve. -> float
  accuracy: 0.001,
  /// Reserved for fit optimization. Both values currently give the same path. -> bool
  optimize: true,
) = {
  _impl-parallel(
    path,
    distance: distance,
    start-outset: start-outset,
    end-outset: end-outset,
    accuracy: accuracy,
    optimize: optimize,
  )
}

/// Turns a stroke into a closed outline you can fill.
/// An open subpath gives you one contour. A closed one gives you an outer
/// and an inner contour for the default non-zero fill rule.
///
/// Look at the peak and the two feet. Each row uses the same
/// setting for both caps.
///
/// ```example
/// #let roof = kurvst.path(
///   kurvst.line((0, 0), (1.5, 1.2)),
///   kurvst.line-to((3, 0)),
/// )
/// #let ribbon(j, c) = kurvst.outline(
///   roof, width: 0.5, join: j, cap: c,
/// )
/// >>>#swatches(("miter · butt", "round · round", "bevel · square"), label => {
/// >>>  let (j, c) = label.split(" · ")
/// >>>  cetz.canvas(length: 8mm, {
/// >>>    kurvst.to-cetz(ribbon(j, c), stroke: inks.first() + 0.8pt, fill: rgb("#cbe9dc"))
/// >>>    kurvst.to-cetz(roof, stroke: inks.at(1) + 0.5pt)
/// >>>  })
/// >>>})
/// ```
///
/// Try a tighter miter limit on a sharp corner. We've rounded
/// just the left end to make it easy to tell the ends apart.
///
/// ```example
/// #let peak = kurvst.path(
///   kurvst.line((0, 0), (0.6, 1.4)),
///   kurvst.line-to((1.2, 0)),
/// )
/// #let tip(limit) = kurvst.outline(
///   peak, width: 0.35, miter-limit: limit,
///   start-cap: "round", end-cap: "butt",
///   accuracy: 0.0001,
/// )
/// >>>#swatches((1, 4), n => cetz.canvas(length: 9mm,
/// >>>  kurvst.to-cetz(tip(n), fill: rgb("#cbe9dc"), stroke: inks.first() + 0.8pt)))
/// ```
///
/// -> dictionary
#let outline(
  /// Kurvst path dictionary to stroke. -> dictionary
  path,
  /// Stroke width in path units. -> int | float
  width: 0.1,
  /// How corners meet. Choose `"miter"`, `"round"`, or `"bevel"`. -> string
  join: "miter",
  /// Maximum miter length in stroke widths. Longer miters become bevels. -> int | float
  miter-limit: 4,
  /// How to finish both ends. Choose `"butt"`, `"square"`, or `"round"`. -> string
  cap: "butt",
  /// Cap at the start of each subpath. With `auto`, this follows `cap`. -> auto | string
  start-cap: auto,
  /// Cap at the end of each subpath. With `auto`, this follows `cap`. -> auto | string
  end-cap: auto,
  /// Curve fitting tolerance passed to the Rust geometry engine. -> float
  accuracy: 0.001,
) = _impl-outline(
  path,
  width: width,
  join: join,
  miter-limit: miter-limit,
  cap: cap,
  start-cap: start-cap,
  end-cap: end-cap,
  accuracy: accuracy,
)

/// Offsets a path, then shortens and shifts the visible section.
///
/// The returned path includes the signed `offset` chosen before trimming,
/// even for an empty result. Reuse it with `side-point: none` to keep
/// fragments on the same side of the original path.
///
/// Compare a fixed length above the curve with a fraction below it.
///
/// ```example
/// #let a = kurvst.layer(base, offset: 0.25, length: 1)
/// #let b = kurvst.layer(base, offset: -0.25, ratio: 0.7)
/// >>>#sketch(a, b, guide: base)
/// ```
///
/// Which length wins? The fixed target is two units. The relative one
/// is just one unit on this line.
///
/// ```example
/// #let window(rule) = kurvst.layer(
///   rail, length: 2, ratio: 1/3,
///   resolve-length: rule,
/// )
/// >>>#swatches(("min", "max", "length", "ratio"), rule =>
/// >>>  sketch(window(rule), guide: rail, dots: kurvst.points(window(rule))))
/// ```
///
/// Slide the short piece as far as it will go in either direction.
/// The red dots mark the stops.
///
/// ```example
/// #let slide(s) = kurvst.layer(
///   rail, length: 1, shift: s,
///   start-outset: 0.4, end-outset: 0.2,
/// )
/// >>>#swatches((-1, 0, 1), s => sketch(slide(s), guide: rail, dots: ((0.4, 0), (2.8, 0))))
/// ```
///
/// Let the dot choose the side. Both calls use the same positive offset.
///
/// ```example
/// #let near(y) = kurvst.layer(
///   base, offset: 0.3, ratio: 0.65,
///   side-point: (1.5, y),
///   accuracy: 0.0001, optimize: false,
/// )
/// >>>#swatches((1.6, 0.4), y => sketch(near(y), guide: base, dots: ((1.5, y),)))
/// ```
///
/// -> dictionary
#let layer(
  /// Base Kurvst path dictionary. -> dictionary
  path,
  /// Signed distance along the normal. Positive values go left as you
  /// follow the path and negative values go right. -> int | float
  offset: 0,
  /// Fixed target visible length. -> none | int | float
  length: none,
  /// Fraction of the full offset path to keep. -> none | int | float
  ratio: none,
  /// How to combine `length` and `ratio`. See `method` in `resolve-length`. -> string | function
  resolve-length: "min",
  /// How far to slide the layer along the offset path. Positive values
  /// move it toward the end, up to the outsets. -> int | float
  shift: 0,
  /// Arc length removed from the start. -> int | float
  start-outset: 0,
  /// Arc length removed from the end. -> int | float
  end-outset: 0,
  /// A point on the original path's desired side. It sets the sign of `offset`. -> none | array
  side-point: none,
  /// How closely the Rust geometry engine approximates the curve. -> float
  accuracy: 0.001,
  /// Reserved for fit optimization. Both values currently give the same path. -> bool
  optimize: true,
) = _impl-layer(
  path,
  offset: offset,
  length: length,
  ratio: ratio,
  resolve-length: resolve-length,
  shift: shift,
  start-outset: start-outset,
  end-outset: end-outset,
  side-point: side-point,
  accuracy: accuracy,
  optimize: optimize,
)

/// Builds several shifted layers from one path, preparing the carrier once.
/// Offset and length work just as in @layer.
///
/// Place three short strokes in one go. The outer two stop at the
/// outsets even if you ask for a larger shift.
///
/// ```example
/// #let marks = kurvst.layers(
///   base, (-2, 0, 2), offset: 0.28,
///   length: 0.65, ratio: 0.25,
///   resolve-length: "min",
///   start-outset: 0.2, end-outset: 0.2,
///   side-point: (1.5, 0.3),
///   accuracy: 0.0001, optimize: true,
///   format: "array",
/// )
/// >>>#sketch(..marks.map(m => m.path), guide: base, dots: ((1.5, 0.3),))
/// ```
///
/// Decode a multi-segment footprint. Doubling `unit` doubles the
/// coordinates in the footprint while the layer stays the same size.
///
/// ```example
/// #let spline = kurvst.hobby-spline(knots)
/// #let packed(u) = kurvst.layers(
///   spline, (0,), ratio: 0.8,
///   format: "cbor", unit: u,
/// )
/// #let footprint(u) = cbor(
///   packed(u).footprints,
/// ).first()
/// >>>#swatches((1, 2), u => {
/// >>>  let (origin, closed, commands) = footprint(u).segments.first()
/// >>>  let path = kurvst.path(kurvst.move-to(origin), ..commands.map(cmd => kurvst.cubic-to(..cmd.slice(1))))
/// >>>  sketch(path, dots: kurvst.points(path), length: 6mm)
/// >>>})
/// ```
///
/// -> array | dictionary
#let layers(
  /// Base Kurvst path dictionary. -> dictionary
  path,
  /// Arc-length displacements, clamped as in @layer. -> array
  shifts,
  /// Signed distance along the normal. Positive values go left as you
  /// follow the path and negative values go right. -> int | float
  offset: 0,
  /// Fixed target visible length. -> none | int | float
  length: none,
  /// Relative target visible length. -> none | int | float
  ratio: none,
  /// How to combine `length` and `ratio`. See `method` in `resolve-length`. -> string | function
  resolve-length: "min",
  /// Arc length removed from the start. -> int | float
  start-outset: 0,
  /// Arc length removed from the end. -> int | float
  end-outset: 0,
  /// Optional point choosing the offset sign. -> none | array
  side-point: none,
  /// Geometry approximation accuracy. -> float
  accuracy: 0.001,
  /// Reserved for fit optimization. Both values currently give the same path. -> bool
  optimize: true,
  /// Which results to return.
  ///
  /// - `"array"` gives you each layer's `path` dictionary and drawable
  ///   cubic `segments`.
  /// - `"cbor"` gives you encoded native `layers` and `footprints`, together
  ///   with `count`, `nonzero`, `supported`, `all-single`, and the shared
  ///   `offset`. The encoded paths omit that shared field. -> string
  format: "array",
  /// Scale for multi-segment footprints only. Single-segment Bézier
  /// footprints keep a scale of `1` to match the drawing. -> int | float
  unit: 1,
) = _impl-layers(
  path, shifts, offset: offset, length: length, ratio: ratio,
  resolve-length: resolve-length, start-outset: start-outset,
  end-outset: end-outset, side-point: side-point, accuracy: accuracy,
  optimize: optimize, format: format, unit: unit,
)

/// Draws a path as a native Typst `curve`, with positive y pointing down.
///
/// ```example
/// #let dome = kurvst.path(
///   kurvst.quad((0, 1), (1, -1), (2, 1)),
///   kurvst.close(),
/// )
/// #grid(
///   columns: 2, gutter: 12pt, align: bottom,
///   kurvst.to-native(dome, unit: 18pt, stroke: blue),
///   kurvst.to-native(
///     dome, unit: 32pt, stroke: teal + 1.2pt,
///     fill: teal.lighten(80%),
///   ),
/// )
/// ```
///
/// -> content
#let to-native(
  /// Kurvst path dictionary to emit. -> dictionary
  path,
  /// Scale for the coordinates. With `1cm`, `(2, 0)` lies 2 cm to the
  /// right of the origin. -> int | float | length | ratio
  unit: 1,
  /// Native `curve` style arguments. -> any
  ..style,
) = _impl-to-native(path, unit: unit, ..style)

/// Converts a path to CeTZ subpaths of the form `(origin, closed, segments)`.
/// A line is `("l", end)` and a cubic is
/// `("c", control-start, control-end, end)`.
///
/// Use the scaled endpoints to place the dots. The cubic command
/// also gives you two Bézier handles.
///
/// ```example
/// #let (start, closed, commands) = kurvst.to-cetz-data(
///   base, unit: 1.3,
/// ).first()
/// #let end = commands.first().last()
/// >>>#cetz.canvas({
/// >>>  kurvst.to-cetz(base, unit: 1.3, stroke: inks.first() + 1pt)
/// >>>  cetz.draw.line(start, ..commands.first().slice(1), stroke: (dash: "dashed", paint: gray, thickness: 0.6pt))
/// >>>  for p in (start, end) { cetz.draw.circle(p, radius: 0.07, fill: inks.last(), stroke: none) }
/// >>>})
/// ```
///
/// -> array
#let to-cetz-data(
  /// Kurvst path dictionary to convert. -> dictionary
  path,
  /// Scale for the coordinates passed to CeTZ. -> int | float | length | ratio
  unit: 1,
) = _impl-to-cetz-data(path, unit: unit)

/// Draws a path inside a CeTZ canvas. Pass options such as
/// `stroke: blue + 1pt` directly to this function.
///
/// ```example
/// #cetz.canvas({
///   kurvst.to-cetz(base, stroke: gray + 0.6pt)
///   kurvst.to-cetz(
///     base, unit: 1.4, stroke: teal + 1.2pt,
///     mark: (end: ">"),
///   )
/// })
/// ```
///
/// -> content
#let to-cetz(
  /// Kurvst path dictionary to draw. -> dictionary
  path,
  /// Scale for the coordinates passed to CeTZ. -> int | float | length | ratio
  unit: 1,
  /// CeTZ draw style arguments forwarded to `merge-path`. -> any
  ..style,
) = _impl-to-cetz(path, unit: unit, ..style)

/// Fits a Hobby spline and returns one path for each consecutive pair of
/// points. The result contains the original `curve` and its `parts`.
/// Only the first and last ends are trimmed.
///
/// Leave the two interior joins alone and shorten just the outer spans.
///
/// ```example
/// #let spans = kurvst.split-through(
///   knots, omega: 0.2,
///   start-outset: 0.4, end-outset: 0.2,
///   accuracy: 0.0001,
/// )
/// >>>#sketch(..spans.parts, guide: spans.curve, dots: knots)
/// ```
///
/// -> dictionary
#let split-through(
  /// Two or more points for the curve to pass through. -> array
  points,
  /// Hobby curl/tension parameter. -> float
  omega: 1.0,
  /// Arc length removed from the first span start. -> int | float
  start-outset: 0,
  /// Arc length removed from the last span end. -> int | float
  end-outset: 0,
  /// How closely the Rust geometry engine approximates the curve. -> float
  accuracy: 0.001,
) = {
  _impl-split-through(
    points,
    omega: omega,
    start-outset: start-outset,
    end-outset: end-outset,
    accuracy: accuracy,
  )
}
