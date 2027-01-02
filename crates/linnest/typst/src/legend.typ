// Data-driven visual-vocabulary and swatch builder for Linnest diagrams.
//
// Public contracts live here; layout and rendering helpers live in
// `impl/legend.typ`.

#import "impl/legend.typ" as _impl

/// Renders CeTZ elements in a fixed-size inline box aligned to the
/// surrounding text baseline.
///
/// ```example
/// #legend.swatch(width: 0.8, height: 0.6, length: 5mm, baseline: 22%, {
///   cetz.draw.circle((0, 0), radius: 0.34,
///     fill: aqua.lighten(75%), stroke: navy + 1pt)
/// }) vertex
/// ```
/// -> content
#let swatch(
  /// CeTZ commands to draw inside `[-width, width] x [-height, height]`. -> content
  body,
  /// Half-width of the invisible bounding frame in canvas units. -> int | float
  width: 2.0,
  /// Half-height of the invisible bounding frame in canvas units. -> int | float
  height: 0.58,
  /// Canvas unit length. -> length
  length: 4.2mm,
  /// Vertical baseline shift passed to `box`. -> length | ratio
  baseline: 22%,
) = _impl.swatch(
  body,
  width: width,
  height: height,
  length: length,
  baseline: baseline,
)

/// Draws a horizontal sample edge with `linnest.draw`.
///
/// Reusing the diagram's `edge-style`, `source-style`, or `sink-style`
/// callback keeps the swatch consistent with the rendered edge.
///
/// ```example
/// #legend.edge-swatch(unit: 1.3, length: 2.5,
///   edge-style: (stroke: navy + 1pt, pattern: "wave",
///     pattern-amplitude: 0.14, pattern-wavelength: 0.55)) photon
/// ```
/// -> content
#let edge-swatch(
  /// Style for the whole sample edge. Use a callback, dictionary, or
  /// array of layers as in `draw`. -> auto | function | dictionary | array
  edge-style: auto,
  /// Style for the source half, passed to `draw`. -> auto | function | dictionary | array
  source-style: auto,
  /// Style for the sink half, passed to `draw`. -> auto | function | dictionary | array
  sink-style: auto,
  /// Edge data passed to the style callback, such as `(particle: "g")`.
  ///
  /// ```illustration
  /// #legend.edge-swatch(edge-data: (particle: "g"), length: 3,
  ///   edge-style: e => if e.particle == "g" {
  ///     (stroke: navy + 1pt, pattern: "coil",
  ///       pattern-amplitude: 0.14, pattern-wavelength: 0.5)
  ///   }) gluon
  /// ```
  /// -> dictionary
  edge-data: (:),
  /// Edge orientation (`"default"`, `"reversed"`, or `"undirected"`).
  ///
  /// ```illustration
  /// #let sample(dir) = legend.edge-swatch(
  ///   orientation: dir, unit: 1.5, length: 3, padding: 0.25, identity-targets: false,
  ///   edge-style: (mark: (end: ">"), mark-orientation: "edge"),
  ///   source-style: (stroke: navy + 1pt,), sink-style: (stroke: teal + 1pt,))
  /// <<<#sample("default")
  /// >>>#samples.compare(("default", "reversed", "undirected"), sample)
  /// ```
  /// -> string
  orientation: "default",
  /// Diagram coordinate unit passed to `graph.style`. -> int | float | length
  unit: 1.0,
  /// Horizontal span between the two hidden endpoints in graph units. -> int | float
  length: 1.44,
  /// Canvas padding passed to `draw`. -> int | float
  padding: 0.08,
  /// Vertical baseline shift passed to `box`. -> length | ratio
  baseline: 22%,
  /// Whether to link to the SVG or HTML graph inspector. Links are disabled
  /// by default for swatches. -> auto | bool
  identity-targets: false,
  /// Optional `draw-after` callback for annotating the swatch edge.
  ///
  /// ```illustration
  /// #legend.edge-swatch(length: 3, unit: 1.4, draw-after: (_, _) => {
  ///   overlays.counterterm((0, 0), scheme: "on-shell")
  /// }) insertion
  /// ```
  /// -> none | function
  draw-after: none,
) = _impl.edge-swatch(
  edge-style: edge-style,
  source-style: source-style,
  sink-style: sink-style,
  edge-data: edge-data,
  orientation: orientation,
  unit: unit,
  length: length,
  padding: padding,
  baseline: baseline,
  identity-targets: identity-targets,
  draw-after: draw-after,
)

/// Draws two crossing lines with a transparent gap in the lower line.
/// The gap uses `overlays.under-path` and preserves the background color.
///
/// ```example
/// #let crossing(gap) = legend.under-crossing-swatch(
///   color: navy, thickness: 1.2pt, gap: gap, length: 8mm,
///   width: 1.2, height: 0.6)
/// <<<#crossing(0.45)
/// >>>#samples.compare((0.25, 0.65), crossing)
/// ```
/// -> content
#let under-crossing-swatch(
  /// Line paint. -> color
  color: rgb("#18181b"),
  /// Line stroke thickness. -> length
  thickness: 0.95pt,
  /// Gap length in swatch canvas units. -> int | float
  gap: 0.52,
  /// Half-width of the swatch box. -> int | float
  width: 1.25,
  /// Half-height of the swatch box. -> int | float
  height: 0.58,
  /// Canvas unit length. -> length
  length: 4.2mm,
) = _impl.under-crossing-swatch(
  color: color,
  thickness: thickness,
  gap: gap,
  width: width,
  height: height,
  length: length,
)

/// Builds a key from labeled swatches in one or more sections.
///
/// ```example
/// #let vertex = legend.swatch(width: 0.7, {
///   cetz.draw.circle((0, 0), radius: 0.3, fill: navy)
/// })
/// #let cross = legend.under-crossing-swatch(color: navy)
/// >>>#block(width: 10cm)[
/// #legend.key(title: [Reading the diagram], accent: navy, (
///   (title: [Nodes], items: ((vertex, [interaction]),)),
///   (title: [Edges], items: ((cross, [crossing]),)),
/// ))
/// >>>]
/// ```
///
/// Sections share the available width equally by default. Vertical rules
/// separate columns, with horizontal rules above and below the key.
///
/// Each section is a dictionary with the following fields.
///
/// - `items` holds an array of `(swatch, label)` pairs.
/// - `columns` sets the number of pairs per row. The default `1` stacks
///   pairs vertically.
/// - For groups with different spacing or column counts, supply `blocks`
///   in place of `items`. Each block takes `(items: ..., columns: ...,
///   column-gutter: ..., row-gutter: ...)`.
/// - `title` adds an optional section heading.
/// - `width` sets the section's column track size and defaults to `1fr`.
/// -> content
#let key(
  /// One dictionary per section, in column order. -> array
  sections,
  /// The title above all sections. Use `none` to omit the title bar. -> none | content
  title: [Visual Vocabulary],
  /// Accent paint for the title, section headings, and top rule. -> color
  accent: rgb("#1b4965"),
  /// Base text paint for swatch labels. -> color
  text-color: rgb("#18181b"),
  /// Base label font size. -> length
  font-size: 7.5pt,
  /// Overall title font size. -> length
  title-size: 8.6pt,
  /// Section header font size. -> length
  header-size: 7.6pt,
  /// Horizontal gutter between columns and hairline dividers.
  ///
  /// ```illustration
  /// #let line = legend.edge-swatch(length: 2.5)
  /// #let coil = legend.edge-swatch(length: 2.5, edge-style: (
  ///   stroke: black + 0.6pt, pattern: "coil", pattern-fit: true,
  ///   pattern-amplitude: 0.15, pattern-wavelength: 0.45))
  /// #let wave = legend.edge-swatch(length: 2.5, edge-style: (
  ///   stroke: black + 0.6pt, pattern: "wave",
  ///   pattern-amplitude: 0.10, pattern-wavelength: 0.50))
  /// >>>#block(width: 11cm)[
  /// #legend.key(title: [Particles], accent: navy, text-color: black,
  ///   font-size: 9pt, title-size: 11pt, header-size: 10pt,
  ///   column-gutter: 12pt, above: 2pt, below: 2pt, divider-height: 24pt, (
  ///     (title: [Matter], items: ((line, [fermion]),)),
  ///     (title: [Bosons], columns: 2, items: ((coil, [gluon]), (wave, [photon]))),
  ///   ))
  /// >>>]
  /// ```
  /// -> length
  column-gutter: 7pt,
  /// Height of the dividers. With `auto` each `grid.vline` spans the full height. -> auto | length
  divider-height: auto,
  /// Vertical space above the key block. -> length
  above: 6pt,
  /// Vertical space below the key block. -> length
  below: 10pt,
) = _impl.key(
  sections,
  title: title,
  accent: accent,
  text-color: text-color,
  font-size: font-size,
  title-size: title-size,
  header-size: header-size,
  column-gutter: column-gutter,
  divider-height: divider-height,
  above: above,
  below: below,
)
