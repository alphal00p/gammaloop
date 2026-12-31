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
/// Distances are clamped to the path, using the same prefix trim as `trim`.
/// Tangents are unnormalized. An empty path gives you `none`
/// for every distance.
///
/// - `"array"` returns the decoded records.
/// - `"cbor"` keeps the records encoded for another native geometry operation.
/// -> array | bytes
#let frames(path, distances, accuracy: 0.001, format: "array") = _impl-frames(
  path, distances, accuracy: accuracy, format: format,
)

/// Samples the visible portions of a path in equal arc-length regions.
/// Each region can overlap several cubic parts.
///
/// Hidden parts count toward the length but contribute no points.
/// Each trimmed cubic includes both endpoints, so adjacent samples can
/// share a point.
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
/// -> array
#let point(
  /// X coordinate. -> int | float
  x,
  /// Y coordinate. -> int | float
  y,
) = _impl-point(x, y)

/// The default geometry options for `layer`. You can override individual
/// entries and pass the dictionary to `layer` with the spread operator.
/// -> dictionary
#let layer-defaults = _impl-layer-defaults

/// Builds one smooth sine wave for `pattern`.
/// -> dictionary
#let wave(
  /// Number of samples used to approximate one wave period. -> int
  samples-per-period: 16,
) = _impl-wave(samples-per-period: samples-per-period)

/// Builds a triangular wave with straight sides and sharp corners.
/// -> dictionary
#let zigzag() = _impl-zigzag()

/// Builds a smooth coil for `pattern`.
///
/// For a repeating coil, use `kurvst.coil()`. To fit the turns to a particular
/// path, pass its length as `fit-length`.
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
/// -> dictionary
#let move-to(
  /// New current point and subpath start. -> array
  start,
) = _impl-move-to(start)

/// Builds a `line` element from the current point to `end`.
/// -> dictionary
#let line-to(
  /// Line endpoint. -> array
  end,
) = _impl-line-to(end)

/// Builds a `quad` element from the current point using one control point.
/// -> dictionary
#let quad-to(
  /// Quadratic control point. -> array
  control,
  /// Quadratic endpoint. -> array
  end,
) = _impl-quad-to(control, end)

/// Builds a `cubic` element from the current point using two control points.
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
/// -> dictionary
#let close(
  /// Native Typst curve close mode. -> string
  mode: "straight",
) = _impl-close(mode: mode)

/// Builds a path dictionary from an array of drawing commands.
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
/// #kurvst.to-native(path, unit: 1cm)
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
/// -> dictionary
#let append(
  /// Base Kurvst path dictionary. -> dictionary
  path,
  /// Path fragments, path elements, or element arrays to append. -> any
  ..parts,
) = _impl-append(path, ..parts)

/// Builds a straight path from `start` to `end`.
/// -> dictionary
#let line(
  /// Start point. -> array
  start,
  /// Endpoint. -> array
  end,
) = _impl-line(start, end)

/// Builds a quadratic Bézier path with one control point.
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
/// -> dictionary
#let from-cubic(
  /// Segment with `start`, `control-start`, `control-end`, and `end`. -> dictionary
  segment,
) = _impl-from-cubic(segment)

/// Represents a straight line as a cubic segment dictionary.
/// -> dictionary
#let line-segment(
  /// Start point. -> array
  start,
  /// Endpoint. -> array
  end,
) = _impl-line-segment(start, end)

/// Returns the path's drawing commands in order.
/// -> array
#let elements(
  /// Kurvst path dictionary to inspect. -> dictionary
  path,
) = _impl-elements(path)

/// Returns the points the path visits, including moves and closing points.
/// Control points stay out of the list.
/// -> array
#let points(
  /// Kurvst path dictionary to inspect. -> dictionary
  path,
) = _impl-points(path)

/// Evaluates a cubic Bézier segment at `t`.
/// With `0` you get its start point and with `1` its endpoint.
/// -> array
#let cubic-point(
  /// Segment with `start`, `control-start`, `control-end`, and `end`. -> dictionary
  segment,
  /// Segment parameter in the range `[0, 1]`. -> int | float
  t,
) = _impl-cubic-point(segment, t)

/// Evaluates the tangent vector of a cubic segment at `t`.
/// The vector is unnormalized.
/// -> array
#let cubic-tangent(
  /// Segment with `start`, `control-start`, `control-end`, and `end`. -> dictionary
  segment,
  /// Segment parameter in the range `[0, 1]`. -> int | float
  t,
) = _impl-cubic-tangent(segment, t)

/// Returns the drawable parts of a path as cubic segment dictionaries.
/// -> array
#let segments(
  /// Kurvst path dictionary to convert. -> dictionary
  path,
) = _impl-segments(path)

/// Measures the distance along a path.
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
/// ```example
/// #let path = kurvst.line((0, 0), (3, 0))
/// #let part = kurvst.trim(path, start-outset: 1)
/// #kurvst.length(part)
/// ```
///
/// Here we remove one unit at the start and leave the end in place.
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
/// ```example
/// #let path = kurvst.line((0, 0), (3, 0))
/// #let wave = kurvst.pattern(
///   path, wavelength: 0.5,
/// )
/// #kurvst.to-native(wave, unit: 1cm)
/// ```
///
/// With a wavelength of `0.5`, six periods fit along this three-unit line.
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
  /// Whether Kurbo should simplify the fitted path. -> bool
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
  /// Whether Kurbo should simplify fitted parallel paths. -> bool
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
  /// Optimize fitted parallel paths. -> bool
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
/// -> array
#let to-cetz-data(
  /// Kurvst path dictionary to convert. -> dictionary
  path,
  /// Scale for the coordinates passed to CeTZ. -> int | float | length | ratio
  unit: 1,
) = _impl-to-cetz-data(path, unit: unit)

/// Draws a path inside a CeTZ canvas. Pass options such as
/// `stroke: blue + 1pt` directly to this function.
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
