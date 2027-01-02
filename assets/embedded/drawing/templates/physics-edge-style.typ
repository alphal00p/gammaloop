// Public physics edge-style API.
//
// Keep documented defaults here. The implementation lives in
// `impl/physics-edge-style.typ` and takes explicit values/options.

#import "impl/physics-edge-style.typ" as _impl


/// GammaLoop's default neutral and charged-particle paints, and the muted
/// `half-edge` ink of the subordinate half-edge ID and index labels.
/// -> dictionary
#let palette = (ink: rgb("#3d2645"), accent: rgb("#6f4d85"), half-edge: rgb("#6d597a"))

/// Default vertex appearance; explicit node styles remain authoritative.
/// -> dictionary
#let node-style = (fill: none, stroke: palette.ink + 1.45pt)

/// Conventional massive-particle stroke thickness.
/// -> length
#let massive = 1.55pt

/// Conventional massless-particle stroke thickness.
/// -> length
#let massless = 1.0pt

/// Dash pattern used for scalar-style lines.
/// -> array
#let dashed = (0.1em, 0.45em)

/// Dotted dash style used for ghost-style lines.
/// -> string
#let dotted = "dotted"

/// Build a rounded CeTZ stroke dictionary accepted by `linnest.draw`.
/// -> dictionary
#let stroke-style(c: palette.ink, thickness: massless, dash: none) = {
  let stroke = (paint: c, thickness: thickness, cap: "round")
  if dash == none {
    (stroke: stroke)
  } else {
    (stroke: stroke + (dash: dash))
  }
}

/// Source-half stroke helper.
/// -> dictionary
#let source-stroke(c: palette.ink, thickness: massless, dash: none) = {
  stroke-style(c: c, thickness: thickness, dash: dash)
}

/// Sink-half stroke helper. With `orientation-split: true`, the lightening makes
/// the two halves encode the graph's source/sink split without arrowheads.
/// -> dictionary
#let sink-stroke(
  c: palette.ink,
  thickness: massless,
  dash: none,
  lighten: 45%,
) = {
  stroke-style(c: c.lighten(lighten), thickness: thickness, dash: dash)
}

/// CeTZ marker used for fermion particle-flow arrows on the main edge.
/// -> dictionary
#let fermion-arrow-mark = (
  end: (
    symbol: ">",
    fill: palette.ink,
    stroke: palette.ink + 0.3pt,
    anchor: "center",
    shorten-to: auto,
  ),
  scale: 1.05,
)

/// Mark an edge-map entry as a fermion so the main edge receives one
/// particle-flow arrow that follows `edge.orientation`. This is separate from
/// optional momentum arrows.
/// -> dictionary
#let fermion-flow = (
  fermion-arrow: true,
)

/// Photon-style wave pattern.
/// -> dictionary
#let wave = (
  pattern: "wave",
  pattern-amplitude: 0.14,
  pattern-wavelength: 0.55,
)

/// Gluon-style coil pattern.
/// -> dictionary
#let coil = (
  pattern: "coil",
  pattern-amplitude: 0.15,
  pattern-wavelength: 0.45,
  pattern-fit: true,
  pattern-phase: calc.pi / 2,
  pattern-natural-endpoints: true,
  pattern-coil-longitudinal-scale: 1.4,
)

/// Weak-boson-style zigzag pattern.
/// -> dictionary
#let zigzag = (
  pattern: "zigzag",
  pattern-amplitude: 0.14,
  pattern-wavelength: 0.55,
)

/// Fallback style entry used when an edge has no known particle type.
/// -> dictionary
#let default-edge = (
  source: source-stroke(),
  sink: sink-stroke(),
  label: none,
)

#let _photon = (
  source: source-stroke(c: palette.ink, thickness: massless) + wave,
  sink: sink-stroke(c: palette.ink, thickness: massless) + wave,
  label: $ gamma $,
  spin: 3,
  color: 1,
)
#let _gluon = (
  source: source-stroke(c: palette.ink, thickness: massless) + coil,
  sink: sink-stroke(c: palette.ink, thickness: massless) + coil,
  label: $ g $,
  spin: 3,
  color: 8,
)
#let _fermion = (
  source: source-stroke(c: palette.accent, thickness: massless),
  sink: sink-stroke(c: palette.accent, thickness: massless),
  fermion-arrow: true,
  label: $ f $,
  spin: 2,
  color: 1,
)
#let _scalar = (
  source: source-stroke(c: palette.ink, thickness: massive, dash: dashed),
  sink: sink-stroke(c: palette.ink, thickness: massive, dash: dashed),
  label: $ phi $,
  spin: 1,
  color: 1,
)
#let _ghost = (
  source: source-stroke(c: palette.ink, thickness: massless, dash: dotted),
  sink: sink-stroke(c: palette.ink, thickness: massless, dash: dotted),
  label: $ c $,
  spin: -1,
  color: 1,
)

/// Small model-neutral particle map for standalone physics diagrams. Common
/// aliases share line geometry but retain their conventional label. Entries
/// carry UFO `spin` and `color` codes for half-edge tensor indices. GammaLoop
/// generated `edge-style.typ` files pass their model-specific map to `style`.
/// -> dictionary
#let default-map = (
  "a": _photon,
  "gamma": _photon,
  "γ": _photon,
  "photon": _photon,
  "g": _gluon,
  "gluon": _gluon,
  "fermion": _fermion,
  "anti-fermion": _fermion + (label: $ overline(f) $),
  "e-": _fermion + (label: $ e^(-) $),
  "e+": _fermion + (label: $ e^(+) $),
  "mu-": _fermion + (label: $ mu^(-) $),
  "mu+": _fermion + (label: $ mu^(+) $),
  "tau-": _fermion + (label: $ tau^(-) $),
  "tau+": _fermion + (label: $ tau^(+) $),
  "q": _fermion + (label: $ q $, color: 3),
  "qbar": _fermion + (label: $ overline(q) $, color: -3),
  "scalar": _scalar,
  "ghost": _ghost,
)

#let _momentum-arrow-stroke = (paint: palette.ink, thickness: 1pt, cap: "round")

/// Default style for source-to-sink momentum arrow layers. The requested length
/// is capped at half the offset carrier's arc length.
/// -> dictionary
#let momentum-arrow-defaults = (
  offset: 0.48,
  length: 1.4,
  ratio: 0.5,
  stroke: _momentum-arrow-stroke,
  mark: (end: "straight", scale: 0.8),
)

/// Return an edge's particle name, stripping the quotes often present in DOT
/// statement values.
/// -> none | string
#let particle-name(edge) = {
  let particle = edge.at("particle", default: none)
  if particle == none {
    let data = edge.at("data", default: none)
    if type(data) == dictionary {
      particle = data.at("particle", default: none)
    }
  }
  if particle == none {
    none
  } else {
    str(particle).trim("\"")
  }
}

/// Return the style-map entry for an edge.
/// -> dictionary
#let edge-entry(edge, map: default-map, default: default-edge) = {
  let particle = particle-name(edge)
  if particle == none {
    default
  } else {
    map.at(particle, default: default)
  }
}

/// Convert DOT-ish values to plain text.
/// -> string
#let text-value(value) = str(value).trim("\"")

#let eval-scope(map: default-map) = (
  palette: palette,
  node-style: node-style,
  massive: massive,
  massless: massless,
  dashed: dashed,
  dotted: dotted,
  stroke-style: stroke-style,
  source-stroke: source-stroke,
  sink-stroke: sink-stroke,
  fermion-arrow-mark: fermion-arrow-mark,
  fermion-flow: fermion-flow,
  wave: wave,
  coil: coil,
  zigzag: zigzag,
  default-edge: default-edge,
  default-map: default-map,
  map: map,
)

/// Evaluate a string-valued style expression in the edge scope.
/// -> any
#let eval-expression(value, edge, map: default-map, scope: (:)) = {
  eval(text-value(value), scope: eval-scope(map: map) + scope + edge)
}

#let _assert-typst-fields-mode(mode) = {
  if mode != "plain" and mode != "eval" {
    panic("typst-fields must be \"plain\" or \"eval\"")
  }
}

/// Convert a style label value to content. In `mode: "eval"`, string values are
/// evaluated in the edge scope.
/// -> none | content
#let label-content(value, edge, mode: "plain", map: default-map, scope: (:)) = {
  _assert-typst-fields-mode(mode)
  if value == none {
    none
  } else if type(value) == content {
    value
  } else if mode == "eval" {
    eval-expression(value, edge, map: map, scope: scope)
  } else {
    [#text-value(value)]
  }
}

/// Convert a style value to a dictionary. In `mode: "eval"`, string values are
/// evaluated in the edge scope.
/// -> dictionary
#let style-dict(value, edge, mode: "plain", map: default-map, scope: (:)) = {
  _assert-typst-fields-mode(mode)
  if value == none {
    (:)
  } else if type(value) == dictionary {
    value
  } else if mode == "eval" {
    eval-expression(value, edge, map: map, scope: scope)
  } else {
    (:)
  }
}

#let _field-value(edge, fields) = {
  if fields == none {
    none
  } else if type(fields) == array {
    let value = none
    for field in fields {
      if value == none {
        value = edge.at(field, default: none)
      }
    }
    value
  } else {
    edge.at(fields, default: none)
  }
}

/// Signed terms of a routed momentum signature, loop momenta first, as
/// `(negative: bool, label: content)` records. Edges without routing metadata
/// return `none`.
/// -> none | array
#let momentum-terms(edge, external-sum-label: none) = {
  let signature = _field-value(edge, "momentum-signature")
  if signature == none { return none }
  let terms = ()
  for (index, coefficient) in signature.loops.enumerate() {
    if coefficient != 0 {
      let label = [$k_(#index)$]
      if calc.abs(coefficient) != 1 { label = [#calc.abs(coefficient)#label] }
      terms.push((negative: coefficient < 0, label: label))
    }
  }
  let ext = signature.external
  let collapse-ext = (
    external-sum-label != none
      and ext.len() >= 2
      and ext.first() != 0
      and ext.all(c => c == ext.first())
  )
  if collapse-ext {
    let coefficient = ext.first()
    let label = if calc.abs(coefficient) == 1 {
      external-sum-label
    } else {
      [#calc.abs(coefficient)#external-sum-label]
    }
    terms.push((negative: coefficient < 0, label: label))
  } else {
    for (index, coefficient) in ext.enumerate() {
      if coefficient != 0 {
        let label = [$p_(#index)$]
        if calc.abs(coefficient) != 1 { label = [#calc.abs(coefficient)#label] }
        terms.push((negative: coefficient < 0, label: label))
      }
    }
  }
  terms
}

/// Join momentum terms into a sum. A `continued` line starts with its binary
/// operator, so a sum split over lines reads as one expression.
/// -> content
#let momentum-sum(terms, continued: false) = {
  let result = none
  for term in terms {
    result = if result != none {
      if term.negative { [#result $-$ #term.label] } else { [#result $+$ #term.label] }
    } else if continued {
      if term.negative { [$-$ #term.label] } else { [$+$ #term.label] }
    } else if term.negative { [$-#term.label$] } else { term.label }
  }
  if result == none { [$0$] } else { result }
}

/// Render a routed momentum signature, or read an explicit momentum field.
/// Edges without routing metadata retain their edge-index label.
/// -> none | any
#let momentum-value(edge, fields: ("momentum", "mom", "q")) = {
  let terms = momentum-terms(edge)
  if terms == none { _field-value(edge, fields) } else { momentum-sum(terms) }
}

/// Return the edge index used by optional edge labels. The DOT `id` statement
/// wins over the renderer-local `eid`.
/// -> none | any
#let edge-index(edge, fields: ("id", "eid")) = _field-value(edge, fields)

#let _has-source(edge) = {
  edge.at("source-half-edge", default: none) != none
}

#let _has-sink(edge) = {
  edge.at("sink-half-edge", default: none) != none
}

/// Return the exposed half-edge index for dangling edges only.
/// -> none | any
#let dangling-half-edge-index(edge) = {
  if not edge.at("ext", default: false) {
    none
  } else {
    let half-edge = if not _has-source(edge) {
      edge.at("sink-half-edge", default: none)
    } else if not _has-sink(edge) {
      edge.at("source-half-edge", default: none)
    } else {
      none
    }
    if half-edge == none {
      none
    } else {
      half-edge.at("statement", default: half-edge.at(
        "id",
        default: half-edge.at("hedge", default: none),
      ))
    }
  }
}

/// Return the diagram half-edge ID of a Linnest half-edge callback record
/// `(..half-edge, side:, edge:)`. A native `diagram-hedge` endpoint data field
/// wins, then `inspection.source-hedge` / `inspection.sink-hedge` identities,
/// followed by the original half-edge
/// (`origin`) of a leg opened by `open-initial-states`, then the drawn `hedge`.
/// -> none | int
#let half-edge-id(half-edge) = _impl.half-edge-id(half-edge)

/// The Typst math source of tensor index `hedge(id, ordinal)` of a half-edge,
/// exactly as FeynKit's native renderer prints it with Spenso's tensor display.
/// `kind` is one of `"bispinor"` (Spenso `bis`), `"lorentz"` (`mink`),
/// `"fundamental"` (`cof`), `"antifundamental"` (dual `cof`), `"adjoint"`
/// (`coad`), `"sextet"` (`cos`) or `"antisextet"` (dual `cos`). An `ordinal`
/// distinguishes repeated families; a unique family has the local index 1.
///
/// `index-style: "alphabet"` takes the half-edge's letter of the family's
/// palette, such as `μ`, `τ_1` or `a`; `"graph"` writes the half-edge, as in
/// `μ_4` or `μ_(4.2)`; `"raw"` keeps Spenso's own digits, `⁴.¹`. `show-dimensions: true`
/// prints the whole slot, as in `mink_4^(τ_1)`. Only FeynKit's trusted
/// `tensor-index-labels` know a numerator's dimensions and label collisions.
/// `id` must be a non-negative and `ordinal` a positive integer.
///
/// ```example
/// #physics.half-edge-index-source("lorentz", 4)
/// ```
/// -> str
#let half-edge-index-source(
  kind,
  id,
  ordinal: none,
  index-style: "alphabet",
  show-dimensions: false,
) = _impl.index-source(
  kind,
  id,
  local: if ordinal == none { 1 } else { ordinal },
  style: index-style,
  show-dimensions: show-dimensions,
)

/// Render one tensor index of half-edge `id` as math content; see
/// `half-edge-index-source` for the kinds, `index-style` and
/// `show-dimensions`.
/// -> content
#let half-edge-index(
  kind,
  id,
  ordinal: none,
  index-style: "alphabet",
  show-dimensions: false,
) = _impl.index-content(
  kind,
  id,
  ordinal: ordinal,
  style: index-style,
  show-dimensions: show-dimensions,
)

/// Tensor indices of a half-edge callback record as an array of math content:
/// spin indices first, then color indices, matching FeynKit's
/// `Particle::half_edge_tensor_indices`. Explicit `indices` on native half-edge
/// data, or in a JSON object port statement, take precedence; entries may be
/// content, index-kind strings, or `(kind:, ordinal:, hedge:)` dictionaries
/// with a known kind, a non-negative integer `hedge` and a positive integer
/// `ordinal`, where present. Other `indices` do not override, and an
/// index family without its own `hedge` is dropped unless the half-edge has
/// an ID.
/// Next, `tensor-index-labels`, which FeynKit passes as a render option, supply
/// the labels of its native renderer for `index-style` and `show-dimensions`:
/// a dictionary from half-edge IDs, as strings, to index styles, to `"false"`
/// and `"true"` dimension settings, to arrays of math content. Endpoint data
/// never supplies them and is never evaluated.
/// Otherwise the edge's map entry supplies UFO `spin` and `color` codes:
/// fermions carry a bispinor index, other bosons with spin a Lorentz index;
/// color triplets and sextets carry fundamental indices on source halves and
/// their conjugates on sink halves (reversed for antiparticle codes), and
/// octets carry an adjoint index, each printed by `half-edge-index`. Entries
/// without codes carry none.
/// -> array
#let half-edge-tensor-indices(
  half-edge,
  edge,
  map: default-map,
  default: default-edge,
  index-style: "alphabet",
  show-dimensions: false,
  tensor-index-labels: (:),
) = _impl.half-edge-tensor-indices(half-edge, edge, (
  map: map,
  default: default,
  index-style: index-style,
  show-dimensions: show-dimensions,
  tensor-index-labels: tensor-index-labels,
  api: (edge-entry: edge-entry),
))

#let _api() = (
  eval-scope()
    + (
      momentum-arrow-defaults: momentum-arrow-defaults,
      particle-name: particle-name,
      edge-entry: edge-entry,
      text-value: text-value,
      label-content: label-content,
      style-dict: style-dict,
      momentum-value: momentum-value,
      momentum-terms: momentum-terms,
      momentum-sum: momentum-sum,
      edge-index: edge-index,
      dangling-half-edge-index: dangling-half-edge-index,
      half-edge-id: half-edge-id,
      half-edge-index: half-edge-index,
      half-edge-index-source: half-edge-index-source,
      half-edge-tensor-indices: half-edge-tensor-indices,
    )
)

/// Style callback for the source half edge.
///
/// `momentum-arrows: true` adds a short parallel arrow and a full-path label
/// carrier while the main edge retains its normal particle style. Side, shift,
/// and label geometry can be set globally or through edge `momentum-*` fields.
/// `momentum-label-slide` enables collision avoidance along the carrier; set it
/// to `false` to retain the requested label shift. Endpoint `momentum-*` data
/// overrides edge data; both halves of a paired edge follow the source endpoint.
/// -> dictionary | array
#let source-style(
  edge,
  map: default-map,
  default: default-edge,
  typst-fields: "plain",
  scope: (:),
  orientation-split: false,
  momentum-arrows: false,
  momentum-arrow-offset: momentum-arrow-defaults.offset,
  momentum-arrow-length: momentum-arrow-defaults.length,
  momentum-arrow-ratio: momentum-arrow-defaults.ratio,
  momentum-arrow-stroke: none,
  momentum-arrow-mark: momentum-arrow-defaults.mark,
  momentum-arrow-side: auto,
  momentum-arrow-shift: 0,
  momentum-label-gap: 0.20,
  momentum-label-shift: auto,
  momentum-label-slide: true,
  momentum-label-side: auto,
  momentum-label-anchor: auto,
) = _impl.source-style(edge, (
  map: map,
  default: default,
  typst-fields: typst-fields,
  scope: scope,
  orientation-split: orientation-split,
  momentum-arrows: momentum-arrows,
  momentum-arrow-offset: momentum-arrow-offset,
  momentum-arrow-length: momentum-arrow-length,
  momentum-arrow-ratio: momentum-arrow-ratio,
  momentum-arrow-stroke: momentum-arrow-stroke,
  momentum-arrow-mark: momentum-arrow-mark,
  momentum-arrow-side: momentum-arrow-side,
  momentum-arrow-shift: momentum-arrow-shift,
  momentum-label-gap: momentum-label-gap,
  momentum-label-shift: momentum-label-shift,
  momentum-label-slide: momentum-label-slide,
  momentum-label-side: momentum-label-side,
  momentum-label-anchor: momentum-label-anchor,
  api: _api(),
))

/// Style callback for the sink half edge.
///
/// `momentum-arrows: true` adds a parallel arrow toward the sink node, so
/// momentum always flows source to sink independently of `edge.orientation`.
/// An omitted label shift follows the arrow shift on the full-path carrier.
/// On a paired edge the arrow follows the source endpoint's `momentum-*` data.
/// -> dictionary | array
#let sink-style(
  edge,
  map: default-map,
  default: default-edge,
  typst-fields: "plain",
  scope: (:),
  orientation-split: false,
  momentum-arrows: false,
  momentum-arrow-offset: momentum-arrow-defaults.offset,
  momentum-arrow-length: momentum-arrow-defaults.length,
  momentum-arrow-ratio: momentum-arrow-defaults.ratio,
  momentum-arrow-stroke: none,
  momentum-arrow-mark: momentum-arrow-defaults.mark,
  momentum-arrow-side: auto,
  momentum-arrow-shift: 0,
  momentum-label-gap: 0.20,
  momentum-label-shift: auto,
  momentum-label-slide: true,
  momentum-label-side: auto,
  momentum-label-anchor: auto,
) = _impl.sink-style(edge, (
  map: map,
  default: default,
  typst-fields: typst-fields,
  scope: scope,
  orientation-split: orientation-split,
  momentum-arrows: momentum-arrows,
  momentum-arrow-offset: momentum-arrow-offset,
  momentum-arrow-length: momentum-arrow-length,
  momentum-arrow-ratio: momentum-arrow-ratio,
  momentum-arrow-stroke: momentum-arrow-stroke,
  momentum-arrow-mark: momentum-arrow-mark,
  momentum-arrow-side: momentum-arrow-side,
  momentum-arrow-shift: momentum-arrow-shift,
  momentum-label-gap: momentum-label-gap,
  momentum-label-shift: momentum-label-shift,
  momentum-label-slide: momentum-label-slide,
  momentum-label-side: momentum-label-side,
  momentum-label-anchor: momentum-label-anchor,
  api: _api(),
))

/// Edge-label callback.
///
/// Native and DOT `display-label` or `label` values take precedence. Otherwise
/// combine the particle-map label with requested metadata. Momentum is always
/// `$q_(#edge.eid)$`; cut pairing and external ordering never rename it.
/// With `label-stack: true`, the particle name sits centered above its
/// momentum, and momentum sums of at least `label-stack-terms` terms split over
/// two lines; `label-stack: false` joins everything with `label-separator`.
/// Explicit false `show-*` flags suppress their portion, including all labels:
///
/// ```example
/// #let callbacks = physics.style(
///   momentum-arrows: true,
///   show-edge-index: true,
///   show-particle: auto,
/// )
/// ```
/// -> none | content
#let edge-label(
  edge,
  map: default-map,
  default: default-edge,
  typst-fields: "plain",
  scope: (:),
  show-momentum: false,
  show-edge-index: false,
  show-half-edge-index: false,
  show-particle: auto,
  edge-index-fields: ("id", "eid"),
  edge-index-prefix: [e],
  half-edge-index-prefix: [h],
  particle-prefix: none,
  label-separator: [, ],
  label-stack: true,
  label-stack-terms: 3,
  label-inline-terms: none,
  external-sum-label: none,
  label-size: 7.5pt,
  label-fill: palette.ink,
) = _impl.edge-label(edge, (
  map: map,
  default: default,
  typst-fields: typst-fields,
  scope: scope,
  show-momentum: show-momentum,
  show-edge-index: show-edge-index,
  show-half-edge-index: show-half-edge-index,
  show-particle: show-particle,
  edge-index-fields: edge-index-fields,
  edge-index-prefix: edge-index-prefix,
  half-edge-index-prefix: half-edge-index-prefix,
  particle-prefix: particle-prefix,
  label-separator: label-separator,
  label-stack: label-stack,
  label-stack-terms: label-stack-terms,
  label-inline-terms: label-inline-terms,
  external-sum-label: external-sum-label,
  label-size: label-size,
  label-fill: label-fill,
  api: _api(),
))

/// Half-edge label callback for Linnest's `half-edge-label`.
///
/// `show-half-edge-ids` shows the diagram half-edge ID `$h_k$` (see
/// `half-edge-id`); `show-tensor-indices` shows `half-edge-tensor-indices`,
/// such as `$lambda, e$` for a gluon on half-edge 4, in `index-style` and
/// with `show-dimensions` as `half-edge-index` prints them, or as FeynKit's
/// `tensor-index-labels` hold them. With both,
/// half-edges carrying indices read `$h_k : lambda, e$` and the others
/// `$h_k$`, at `half-edge-label-size`
/// (default `5.4pt`: 60% of 9pt text, as Linnest's own `0.60em` half-edge text
/// and native SVG's `mathsize="60%"`). An absolute size is kept as is; an
/// `em` size scales Linnest's `0.60em`. `half-edge-label-fill: auto` uses the
/// secondary `palette.half-edge` ink while `label-fill` is the default
/// `palette.ink`, and inherits a custom `label-fill`. Returns `none` when neither
/// is requested, so Linnest's own `show-half-edge-ids` fallback still applies.
/// -> none | content
#let half-edge-label(
  half-edge,
  map: default-map,
  default: default-edge,
  show-half-edge-ids: false,
  show-tensor-indices: false,
  index-style: "alphabet",
  show-dimensions: false,
  tensor-index-labels: (:),
  half-edge-label-size: 5.4pt,
  half-edge-label-fill: auto,
  label-fill: palette.ink,
) = _impl.half-edge-label(half-edge, (
  map: map,
  default: default,
  show-half-edge-ids: show-half-edge-ids,
  show-tensor-indices: show-tensor-indices,
  index-style: index-style,
  show-dimensions: show-dimensions,
  tensor-index-labels: tensor-index-labels,
  half-edge-label-size: half-edge-label-size,
  half-edge-label-fill: half-edge-label-fill,
  label-fill: label-fill,
  api: _api(),
))

/// Half-edge label placement callback for Linnest's `half-edge-label-style`.
///
/// `half-edge-label-offset: auto` keeps the label box `0.26` plus the half's
/// pattern amplitude from the carrier, so labels sit outside coils, waves and
/// zigzags with room for the leader that ties each to its half to show past
/// its dot. The leader takes the label's ink, `leader-color` from
/// `half-edge-label-fill` and `label-fill` as `half-edge-label` resolves them,
/// or the half-edge ink for a gradient or tiling label fill; a draw-level
/// `half-edge-label-style` patch of `(leader: false)` removes leaders. With
/// momentum arrows enabled, `half-edge-label-side: auto` returns
/// a `preferred-side` opposite the drawn momentum arrow, honoring
/// `momentum-arrow-side` and `momentum-arrow-offset` data as the arrow does:
/// paired edges share one arrow resolved from the source endpoint, while a
/// dangling edge's endpoint owns its arrow. Linnest keeps the side automatic,
/// so crowded labels may still cross the half or step further out. Without
/// momentum arrows, Linnest prefers the left of source halves and the right of
/// sink halves. Explicit sides, `"left"`, `"right"`, or a signed number, are
/// fixed. Returns no placement when neither `show-half-edge-ids` nor
/// `show-tensor-indices` is requested.
/// -> dictionary
#let half-edge-label-style(
  half-edge,
  map: default-map,
  default: default-edge,
  show-half-edge-ids: false,
  show-tensor-indices: false,
  half-edge-label-offset: auto,
  half-edge-label-side: auto,
  half-edge-label-fill: auto,
  label-fill: palette.ink,
  momentum-arrows: false,
  momentum-arrow-offset: momentum-arrow-defaults.offset,
  momentum-arrow-side: auto,
) = _impl.half-edge-label-style(half-edge, (
  map: map,
  default: default,
  show-half-edge-ids: show-half-edge-ids,
  show-tensor-indices: show-tensor-indices,
  half-edge-label-offset: half-edge-label-offset,
  half-edge-label-side: half-edge-label-side,
  half-edge-label-fill: half-edge-label-fill,
  label-fill: label-fill,
  momentum-arrows: momentum-arrows,
  momentum-arrow-offset: momentum-arrow-offset,
  momentum-arrow-side: momentum-arrow-side,
  api: _api(),
))

/// Preserve explicit anchors and resolve prepared external labels outward from
/// their actual endpoint direction, independently of incoming/outgoing flow.
/// -> dictionary
#let edge-label-style(edge) = {
  let anchor = edge.at("label-anchor", default: none)
  if type(anchor) == str { anchor = anchor.trim("\"") }
  if anchor in (auto, "auto") and edge.at("ext", default: false) {
    let source = edge.at("source-node", default: none)
    let sink = edge.at("sink-node", default: none)
    let node = if source == none { sink } else { source }
    let record = edge.at("edge", default: none)
    let pos = if type(record) == dictionary {
      record.at("pos", default: none)
    } else { none }
    // Measurement has no node aliases; anchoring affects drawing, not text size.
    if node != none and pos != none {
      let dx = pos.x - node.pos.x
      let dy = pos.y - node.pos.y
      anchor = if dx < -1e-9 { "east" } else if dx > 1e-9 { "west" }
        else if dy > 0 { "south" } else if dy < 0 { "north" } else { "center" }
    } else { anchor = none }
  }
  if type(anchor) == str { (anchor: anchor) } else { (:) }
}

/// Bundle source-style, sink-style, edge-label and edge-label-style callbacks
/// with shared options for `graph.style` or `linnest.draw`, without Python.
/// Both halves use the source color by default. Set `orientation-split: true`
/// to use the particle map's separate source and sink colors.
/// Momentum arrows are opt-in; enabling them also enables combined particle and `q_(eid)` labels
/// unless `show-momentum` is explicitly set. Arrow length never clamps labels.
/// Combined labels stack the particle above its momentum and split sums of at
/// least `label-stack-terms` terms over two lines; set `label-stack: false` for
/// one `label-separator`-joined line.
/// `show-half-edge-ids` and `show-tensor-indices` add `half-edge-label` and
/// `half-edge-label-style` output: `$h_k$`, tensor indices such as
/// `$lambda, e$` in `index-style` and with `show-dimensions` (see
/// `half-edge-index`; FeynKit's `tensor-index-labels` replace derived ones, see
/// `half-edge-tensor-indices`), or both as `$h_k : lambda, e$`, sized by
/// `half-edge-label-size` and painted with `half-edge-label-fill` (`auto`
/// uses `palette.half-edge` with the default `label-fill`, else inherits it),
/// as is the leader tying each label to its half. Placement follows
/// `half-edge-label-offset` and `half-edge-label-side`; see
/// `half-edge-label-style`. The older
/// `show-half-edge-index` only adds dangling half-edge indices to edge labels.
/// Prepared external labels retain their outward endpoint position by default;
/// explicit momentum shifts or `momentum-label-anchor` select path-relative placement.
/// Momentum arrows and their labels move together in Linnest's collision optimizer
/// while retaining their normal offsets. `momentum-label-shift` selects a preferred
/// arc-length position; `momentum-label-slide: false` pins the annotation there.
/// `momentum-label-side: auto` inherits the arrow side, leaving automatic arrows
/// free to switch sides. Explicit anchors are pinned.
///
/// ````example
/// #let g = build({
///   node(<a>,pos:pos(y:0))
///   node(<b>,pos:pos(y:0))
///   edge(source(<a>), <g-edge>, sink(<b>), particle: "g")
///   edge(source(<a>), <g-edge2>, sink(<b>), particle: "g")
///   edge(source(<a>), <g-edge3>, sink(<b>), particle: "g")
/// },
///   name: "physics",
/// )
/// #let a = ```dot
/// digraph {
/// 0 [dod="-100" num="1"];
///	1 [dod="-100" num="1"];
///	2 [dod="-100" num="1"];
///	3 [dod="-100" num="1"];
///	4 [dod="-100" num="1"];
///	5 [dod="-100" num="1"];
///	6 [dod="-100" num="1"];
///	exte0	 [style=invis];
///	exte0	-> 2:0	 [id=0  dod="-100" lmb_rep="P(0,a___)" num="1" particle="d" pin="x:@-left"];
///	exte1	 [style=invis];
///	exte1	-> 1:1	 [id=1 dir=back  dod="-100" lmb_rep="P(1,a___)" num="1" particle="d~" pin="x:@-left"];
///	exte2	 [style=invis];
///	exte2	-> 1:2	 [id=2 dir=none  dod="-100" lmb_rep="P(2,a___)" mass="0" num="1" particle="H" pin="x:@-left"];
///	exte3	 [style=invis];
///	exte3	-> 2:3	 [id=3 dir=none  dod="-100" is_dummy="true" lmb_rep="0" mass="0" num="1" particle="H" pin="x:@-left"];
///	exte4	 [style=invis];
///	6:4	-> exte4	 [id=4 dir=none  dod="-100" lmb_rep="P(3,a___)" mass="0" num="1" particle="H" pin="x:@+right"];
///	exte5	 [style=invis];
///	1:5	-> exte5	 [id=5 dir=none  dod="-100" is_dummy="true" lmb_rep="0" mass="0" num="1" particle="H" pin="x:@+right"];
///	exte6	 [style=invis];
///	5:6	-> exte6	 [id=6 dir=none  dod="-100" lmb_rep="P(4,a___)" num="1" particle="H" pin="x:@+right"];
///	exte7	 [style=invis];
///	4:7	-> exte7	 [id=7 dir=none  dod="-100" lmb_rep="P(5,a___)" num="1" particle="H" pin="x:@+right"];
///	exte8	 [style=invis];
///	3:8	-> exte8	 [id=8 dir=none  dod="-100" lmb_rep="-1*P(3,a___)+-1*P(4,a___)+-1*P(5,a___)+P(0,a___)+P(1,a___)+P(2,a___)" num="1" particle="H" pin="x:@+right"];
///	0:9	-> 1:10	 [id=9  dod="-100" lmb_id="1" lmb_rep="K(1,a___)" num="1" particle="t"];
///	0:11	-> 2:12	 [id=10 dir=none  dod="-100" lmb_rep="-1*P(0,a___)+K(0,a___)" num="1" particle="g"];
///	5:13	-> 0:14	 [id=11  dod="-100" lmb_rep="-1*P(0,a___)+K(0,a___)+K(1,a___)" num="1" particle="t"];
///	6:24	-> 1:18	 [id=12 dir=none  dod="-100" lmb_rep="-1*P(3,a___)+K(0,a___)" mass="((Q(2,spenso::cind(0)))^2+(Q(2,spenso::cind(1)))^2*-1+(Q(2,spenso::cind(2)))^2*-1+(Q(2,spenso::cind(3)))^2*-1)^(1/2)" num="1" particle="g"];
///	1:15	-> 4:16	 [id=13  dod="-100" lmb_rep="-1*P(3,a___)+K(0,a___)+K(1,a___)+P(1,a___)+P(2,a___)" num="1" particle="t"];
///	2:17	-> 6:23	 [id=14  dod="-100" lmb_id="0" lmb_rep="K(0,a___)" num="1" particle="d"];
///	4:19	-> 3:20	 [id=15  dod="-100" lmb_rep="-1*P(3,a___)+-1*P(5,a___)+K(0,a___)+K(1,a___)+P(1,a___)+P(2,a___)" num="1" particle="t"];
///	3:21	-> 5:22	 [id=16  dod="-100" lmb_rep="-1*P(0,a___)+K(0,a___)+K(1,a___)+P(4,a___)" num="1" particle="t"];
///}
///
/// ```
/// #let (source-style, sink-style, edge-label, ..callbacks) = physics.style(momentum-arrows: true, show-edge-index: true)
/// #draw(
///   layout(g,beta: 100),
///   source-style: source-style,
///   sink-style:   sink-style,
///   edge-label: edge-label,
/// )
/// #let g = parse(a.text).at(0)
/// #draw(
///   layout(layout(g,beta: 100,epochs:300,steps:200),subgraph: subgraph.bits(g,(false,false,false,false,false,true,true,true,true,true,true,true,true,true,true,true,true,true,true,true,true,true,true,true,true))),
///   source-style: source-style,
///   sink-style:   sink-style,
///   edge-label: edge-label,
/// )
/// ````
/// -> dictionary
#let style(
  map: default-map,
  default: default-edge,
  typst-fields: "plain",
  scope: (:),
  orientation-split: false,
  momentum-arrows: false,
  momentum-arrow-offset: momentum-arrow-defaults.offset,
  momentum-arrow-length: momentum-arrow-defaults.length,
  momentum-arrow-ratio: momentum-arrow-defaults.ratio,
  momentum-arrow-stroke: none,
  momentum-arrow-mark: momentum-arrow-defaults.mark,
  momentum-arrow-side: auto,
  momentum-arrow-shift: 0,
  momentum-label-gap: auto,
  momentum-label-shift: auto,
  momentum-label-slide: true,
  momentum-label-side: auto,
  momentum-label-anchor: auto,
  show-momentum: auto,
  show-edge-index: false,
  show-half-edge-index: false,
  show-particle: auto,
  edge-index-fields: ("id", "eid"),
  edge-index-prefix: [e],
  half-edge-index-prefix: [h],
  particle-prefix: none,
  label-separator: [, ],
  label-stack: true,
  label-stack-terms: 3,
  label-inline-terms: none,
  external-sum-label: none,
  label-size: 7.5pt,
  label-fill: palette.ink,
  show-half-edge-ids: false,
  show-tensor-indices: false,
  index-style: "alphabet",
  show-dimensions: false,
  tensor-index-labels: (:),
  half-edge-label-size: 5.4pt,
  half-edge-label-fill: auto,
  half-edge-label-offset: auto,
  half-edge-label-side: auto,
) = {
  // Reject a misspelled index style before any label is drawn.
  let _ = _impl.index-style(index-style)
  (
    node-style: node-style,
    edge-label-style: edge-label-style,
    source-style: edge => source-style(
      edge,
      map: map,
      default: default,
      typst-fields: typst-fields,
      scope: scope,
      orientation-split: orientation-split,
      momentum-arrows: momentum-arrows,
      momentum-arrow-offset: momentum-arrow-offset,
      momentum-arrow-length: momentum-arrow-length,
      momentum-arrow-ratio: momentum-arrow-ratio,
      momentum-arrow-stroke: momentum-arrow-stroke,
      momentum-arrow-mark: momentum-arrow-mark,
      momentum-arrow-side: momentum-arrow-side,
      momentum-arrow-shift: momentum-arrow-shift,
      momentum-label-gap: if momentum-label-gap != auto {
        momentum-label-gap
      } else if show-momentum == false { 0.10 } else { 0.20 },
      momentum-label-shift: momentum-label-shift,
      momentum-label-slide: momentum-label-slide,
      momentum-label-side: momentum-label-side,
      momentum-label-anchor: momentum-label-anchor,
    ),
    sink-style: edge => sink-style(
      edge,
      map: map,
      default: default,
      typst-fields: typst-fields,
      scope: scope,
      orientation-split: orientation-split,
      momentum-arrows: momentum-arrows,
      momentum-arrow-offset: momentum-arrow-offset,
      momentum-arrow-length: momentum-arrow-length,
      momentum-arrow-ratio: momentum-arrow-ratio,
      momentum-arrow-stroke: momentum-arrow-stroke,
      momentum-arrow-mark: momentum-arrow-mark,
      momentum-arrow-side: momentum-arrow-side,
      momentum-arrow-shift: momentum-arrow-shift,
      momentum-label-gap: if momentum-label-gap != auto {
        momentum-label-gap
      } else if show-momentum == false { 0.10 } else { 0.20 },
      momentum-label-shift: momentum-label-shift,
      momentum-label-slide: momentum-label-slide,
      momentum-label-side: momentum-label-side,
      momentum-label-anchor: momentum-label-anchor,
    ),
    edge-label: edge => edge-label(
      edge,
      map: map,
      default: default,
      typst-fields: typst-fields,
      scope: scope,
      show-momentum: if show-momentum == auto {
        let enabled = edge.at("momentum-arrows", default: momentum-arrows)
        enabled in (true, "true", "\"true\"")
      } else { show-momentum },
      show-edge-index: show-edge-index,
      show-half-edge-index: show-half-edge-index,
      show-particle: show-particle,
      edge-index-fields: edge-index-fields,
      edge-index-prefix: edge-index-prefix,
      half-edge-index-prefix: half-edge-index-prefix,
      particle-prefix: particle-prefix,
      label-separator: label-separator,
      label-stack: label-stack,
      label-stack-terms: label-stack-terms,
      label-inline-terms: label-inline-terms,
      external-sum-label: external-sum-label,
      label-size: label-size,
      label-fill: label-fill,
    ),
    half-edge-label: half-edge => half-edge-label(
      half-edge,
      map: map,
      default: default,
      show-half-edge-ids: show-half-edge-ids,
      show-tensor-indices: show-tensor-indices,
      index-style: index-style,
      show-dimensions: show-dimensions,
      tensor-index-labels: tensor-index-labels,
      half-edge-label-size: half-edge-label-size,
      half-edge-label-fill: half-edge-label-fill,
      label-fill: label-fill,
    ),
    half-edge-label-style: half-edge => half-edge-label-style(
      half-edge,
      map: map,
      default: default,
      show-half-edge-ids: show-half-edge-ids,
      show-tensor-indices: show-tensor-indices,
      half-edge-label-offset: half-edge-label-offset,
      half-edge-label-side: half-edge-label-side,
      half-edge-label-fill: half-edge-label-fill,
      label-fill: label-fill,
      momentum-arrows: momentum-arrows,
      momentum-arrow-offset: momentum-arrow-offset,
      momentum-arrow-side: momentum-arrow-side,
    ),
  )
}
