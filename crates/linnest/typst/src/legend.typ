// Data-driven visual-vocabulary and swatch builder for Linnest diagrams.
//
// Public contracts live here; layout and rendering helpers live in
// `impl/legend.typ`.

#import "impl/legend.typ" as _impl

/// Draws a fixed-size inline sample from your CeTZ commands.
///
/// The sample aligns with the surrounding text baseline, so you can also
/// use it in a sentence.
///
/// ```example
/// #import "@preview/cetz:0.5.1" as cetz
/// #legend.swatch(width: 1.3, {
///   cetz.draw.circle((0, 0), radius: 0.35, fill: white, stroke: black + 1pt)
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
/// Pass the same `edge-style`, `source-style`, or `sink-style` callback you
/// use in the figure. When you change the style, the key follows along.
///
/// ```example
/// #legend.edge-swatch(
///   edge-style: _ => (stroke: (paint: black, thickness: 1pt, cap: "round"), pattern: "wave", pattern-amplitude: 0.14, pattern-wavelength: 0.55),
/// ) photon
/// ```
/// -> content
#let edge-swatch(
  /// Style for the whole sample edge. Use a callback, dictionary, or
  /// array of layers as in `draw`. -> auto | function | dictionary | array
  edge-style: auto,
  /// Style for just the source half, passed to `draw`. -> auto | function | dictionary | array
  source-style: auto,
  /// Style for just the sink half, passed to `draw`. -> auto | function | dictionary | array
  sink-style: auto,
  /// Data for your style callback to read, for example `(particle: "g")`. -> dictionary
  edge-data: (:),
  /// Edge orientation (`"default"`, `"reversed"`, or `"undirected"`). -> string
  orientation: "default",
  /// Diagram coordinate unit passed to `graph.style`. -> int | float | length
  unit: 1.0,
  /// Horizontal span between the two hidden endpoints in graph units. -> int | float
  length: 1.44,
  /// Canvas padding passed to `draw`. -> int | float
  padding: 0.08,
  /// Vertical baseline shift passed to `box`. -> length | ratio
  baseline: 22%,
  /// Whether to link to the SVG or HTML graph inspector. Swatches leave
  /// these links off by default. -> auto | bool
  identity-targets: false,
  /// Optional `draw-after` callback for annotating the swatch edge. -> none | function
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

/// Draws a pair of crossing lines with one passing under the other.
///
/// `overlays.under-path` cuts a transparent gap along the lower line,
/// so the background shows through.
///
/// ```example
/// #legend.under-crossing-swatch() over/under crossing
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
/// #legend.key(
///   title: [Diagram Key],
///   (
///     (
///       title: [Edges],
///       items: (
///         (legend.under-crossing-swatch(), [crossing]),
///       ),
///     ),
///     (
///       title: [Cuts],
///       items: (
///         (legend.swatch(width: 1.5, {
///           overlays.rooted-cut-ray((-1.0, 0.0), angle: 0deg, length: 1.4)
///         }), [rooted cut ray]),
///       ),
///     ),
///   ),
/// )
/// ```
///
/// Here the two sections share the width equally. Thin vertical lines
/// separate the columns, with rules at the top and bottom and no outer frame.
///
/// Give each section a dictionary with the following fields.
///
/// - `items` holds an array of `(swatch, label)` pairs.
/// - `columns` sets how many pairs fit in a row. With the default `1`,
///   pairs stack vertically. With `2` you get two pairs per row.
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
  /// Horizontal gutter between columns and hairline dividers. -> length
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
