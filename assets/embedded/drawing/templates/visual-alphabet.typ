// Data-driven physics & Local-Unitarity / KLN visual alphabet built on
// `linnest.legend`, `linnest.overlays`, and `physics-edge-style.typ`.
//
// Pass a `linnest` module (importing `@local/linnest` or `crates/linnest/typst/src/lib.typ`)
// so this template stays independent of package installation paths.

#import "@preview/cetz:0.5.1" as cetz
#import "physics-edge-style.typ" as default-physics

/// Semantic palette for physics propagators, cuts, shadings, and beam clusters.
/// -> dictionary
#let palette = (
  ink: rgb("#18181b"),
  accent: rgb("#1b4965"),
  lepton: rgb("#9d174d"),
  ghost: rgb("#0f766e"),
  raised: rgb("#b45309"),
  cut: rgb("#dc2626"),
  cut-alt: rgb("#7c3aed"),
  beam1: rgb("#2563eb"),
  beam2: rgb("#ea580c"),
  beam3: rgb("#15803d"),
  sub: rgb("#475569"),
)

#let _fermion-mark(c) = (
  end: (
    symbol: ">",
    fill: c,
    stroke: c + 0.25pt,
    anchor: "center",
    shorten-to: auto,
  ),
  scale: 0.92,
)

#let _entry(
  physics,
  c: palette.ink,
  thickness: 0.9pt,
  dash: none,
  pattern: (:),
  arrow: false,
  label: none,
) = {
  let s = physics.source-stroke(c: c, thickness: thickness, dash: dash) + pattern
  let k = physics.sink-stroke(c: c, thickness: thickness, dash: dash) + pattern
  let out = (source: s, sink: k, label: label)
  if arrow {
    out.insert("fermion-arrow", true)
    out.insert("fermion-arrow-mark", _fermion-mark(c))
  }
  out
}

/// Default particle style map in crisp print-black ink with distinct semantic
/// accents for leptons, Faddeev–Popov ghosts, and raised propagators.
/// -> dictionary
#let particle-map(physics: default-physics, colors: palette) = (
  "d": _entry(physics, c: colors.ink, arrow: true, label: $q$),
  "q": _entry(physics, c: colors.ink, arrow: true, label: $q$),
  "fermion": _entry(physics, c: colors.ink, arrow: true, label: $f$),
  "e": _entry(physics, c: colors.lepton, arrow: true, label: $e^-$),
  "lepton": _entry(physics, c: colors.lepton, arrow: true, label: $e^-$),
  "a": _entry(physics, c: colors.ink, pattern: physics.wave, label: $gamma$),
  "photon": _entry(physics, c: colors.ink, pattern: physics.wave, label: $gamma$),
  "g": _entry(physics, c: colors.ink, pattern: physics.coil, label: $g$),
  "gluon": _entry(physics, c: colors.ink, pattern: physics.coil, label: $g$),
  "scalar": _entry(physics, c: colors.ink, thickness: 1.45pt, dash: physics.dashed, label: $phi$),
  "ghG": _entry(physics, c: colors.ghost, dash: physics.dotted, arrow: true, label: $c$),
  "ghost": _entry(physics, c: colors.ghost, dash: physics.dotted, arrow: true, label: $c$),
  "plain": _entry(physics, c: colors.ink, label: none),
  "raised": _entry(physics, c: colors.raised, thickness: 1.45pt, label: none),
)

/// Default ordered list of `(particle-key, display-label)` rows shown in the
/// propagators block.
/// -> array
#let default-particles = (
  ("d", [quark]),
  ("e", [lepton]),
  ("a", [photon]),
  ("g", [gluon]),
  ("scalar", [scalar]),
  ("ghG", [FP ghost]),
  ("plain", [edge]),
  ("raised", [raised]),
)

/// Render a selective, data-driven physics visual vocabulary table whose
/// propagator swatches are rendered directly through `linnest.draw` using the
/// supplied `physics.style` map so the key cannot drift from the figures.
///
/// Pass `groups` as any non-empty subset of `("propagators", "vertices", "cuts")`
/// to print only the columns relevant to a paper.
/// -> content
#let vocabulary(
  /// Imported Linnest module exporting `legend`, `overlays`, `curve`, `graph`, `draw`. -> module
  linnest,
  /// Physics edge-style module (defaults to `physics-edge-style.typ`). -> module
  physics: default-physics,
  /// Semantic palette dictionary (defaults to `palette`). -> dictionary
  colors: palette,
  /// Particle map passed to `physics.style(map: ...)`; `auto` uses `particle-map(...)`. -> auto | dictionary
  map: auto,
  /// Ordered `(particle-key, label)` array rendered in the propagators section. -> array
  particles: default-particles,
  /// Subset of `("propagators", "vertices", "cuts")` to include. -> array
  groups: ("propagators", "vertices", "cuts"),
  /// Overall title; pass `none` to omit. -> none | content
  title: [Visual Vocabulary],
  /// Vertical height of hairline dividers between columns. -> length
  divider-height: 92pt,
) = {
  let lg = linnest.legend
  let ov = linnest.overlays
  let cv = linnest.curve
  let pmap = if map == auto { particle-map(physics: physics, colors: colors) } else { map }
  let styled = physics.style(map: pmap, momentum-arrows: false, show-particle: false)

  let edge-swatch(key) = lg.edge-swatch(
    source-style: styled.source-style,
    sink-style: styled.sink-style,
    edge-data: (particle: key),
    unit: 1.0,
    length: 1.44,
    padding: 0.08,
    draw-after: if key == "raised" {
      (sg, _) => {
        let nodes = linnest.graph.nodes(sg)
        let a = nodes.at(0).pos
        let b = nodes.at(1).pos
        cetz.draw.circle(
          ((a.x + b.x) / 2, (a.y + b.y) / 2),
          radius: 0.095,
          fill: white,
          stroke: (paint: colors.raised, thickness: 1.2pt),
        )
      }
    } else {
      none
    },
  )

  let prop-section = (
    title: [Propagators & Crossings],
    width: 1.00fr,
    blocks: (
      (
        columns: 2,
        column-gutter: 4.5pt,
        row-gutter: 3.5pt,
        items: particles.map(((k, lbl)) => (edge-swatch(k), lbl)),
      ),
      (
        columns: 1,
        column-gutter: 6pt,
        row-gutter: 3.5pt,
        gap-above: 3.5pt,
        items: (
          (lg.under-crossing-swatch(color: colors.ink), [over/under crossing]),
          (
            lg.swatch(width: 1.25, {
              cetz.draw.line((-1.0, 0), (-0.26, 0), stroke: (paint: colors.ink, thickness: 0.95pt, cap: "round"))
              cetz.draw.line((0.26, 0), (1.0, 0), stroke: (paint: colors.ink, thickness: 0.95pt, cap: "round"))
              cetz.draw.line((-0.26, 0), (0.26, 0), stroke: (paint: luma(150), thickness: 0.65pt, dash: "dotted"))
              cetz.draw.circle((-0.26, 0), radius: 0.08, fill: colors.ink, stroke: none)
              cetz.draw.circle((0.26, 0), radius: 0.08, fill: colors.ink, stroke: none)
            }),
            [half-edge pair ${h, iota(h)}$],
          ),
          (
            lg.swatch(width: 1.25, {
              cetz.draw.line((-1.0, 0.20), (1.0, 0.20), stroke: (paint: colors.ink, thickness: 0.9pt, cap: "round"))
              cetz.draw.line((-0.14, 0.20), (0.14, 0.20), stroke: (paint: colors.ink, thickness: 0.9pt), mark: (end: ">", scale: 0.40, fill: colors.ink))
              cetz.draw.line((-0.68, -0.30), (0.68, -0.30), stroke: (paint: colors.ink, thickness: 0.65pt, cap: "round"), mark: (end: "straight", scale: 0.50, stroke: colors.ink + 0.65pt))
            }),
            [filled: fermion flow; open: momentum ($s -> t$)],
          ),
        ),
      ),
    ),
  )

  let vertex-section = (
    title: [Vertices, Shadings & Hulls],
    width: 0.96fr,
    column-gutter: 6pt,
    row-gutter: 5.5pt,
    items: (
      (
        lg.swatch(width: 1.48, {
          cetz.draw.circle((-0.62, 0), radius: 0.36, fill: white, stroke: colors.ink + 1.05pt)
          cetz.draw.content((-0.62, 0), text(size: 5.4pt, fill: colors.ink)[$L$])
          cetz.draw.circle((0.62, 0), radius: 0.36, fill: colors.ink, stroke: colors.ink + 1.05pt)
          cetz.draw.content((0.62, 0), text(size: 5.4pt, fill: white)[$R$])
        }),
        [amplitude $L$ / shaded $R$],
      ),
      (
        lg.swatch(width: 1.48, {
          cetz.draw.circle((-0.64, 0), radius: 0.50, fill: colors.sub.transparentize(90%), stroke: colors.ink + 0.6pt)
          cetz.draw.circle((-0.64, 0), radius: 0.33, fill: white, stroke: colors.ink + 1.05pt)
          cetz.draw.circle((0.64, 0), radius: 0.50, fill: colors.sub.transparentize(90%), stroke: colors.ink + 0.6pt)
          cetz.draw.circle((0.64, 0), radius: 0.33, fill: colors.ink, stroke: colors.ink + 1.05pt)
        }),
        [fixed roots $v_"in"$, $v_"out"$],
      ),
      (
        lg.swatch(width: 1.48, {
          cetz.draw.circle((0, 0), radius: 0.34, fill: colors.ink, stroke: colors.ink + 1.05pt)
          cetz.draw.content((0, 0), text(size: 5.0pt, fill: white)[$v_*$])
          cetz.draw.circle((0, 0), radius: 0.52, fill: none, stroke: (paint: colors.ink, thickness: 0.8pt, dash: "densely-dashed"))
        }),
        [max-time $v_*$ (LTE)],
      ),
      (
        lg.swatch(width: 1.48, {
          cetz.draw.circle((-0.68, 0), radius: 0.46, fill: colors.sub.transparentize(92%), stroke: (paint: colors.sub, thickness: 0.72pt, dash: "dotted"))
          cetz.draw.circle((-0.68, 0), radius: 0.24, fill: white, stroke: colors.ink + 0.9pt)
          cetz.draw.rect((0.12, -0.34), (1.30, 0.34), radius: 0.14, fill: colors.sub.transparentize(90%), stroke: (paint: colors.sub, thickness: 0.78pt, dash: "dashed"))
        }),
        [hull encloses $S$ / UV box],
      ),
    ),
  )

  let cuts-section = (
    title: [Cuts, Rays & Semantic Colors],
    width: 1.38fr,
    column-gutter: 6pt,
    row-gutter: 4.0pt,
    items: (
      (
        lg.swatch(width: 1.92, {
          ov.rooted-cut-ray(-1.42, 0.06, angle: 0deg, length: 1.56, color: colors.cut, flag-scale: 0.86, puncture-radius: 3.1pt)
          cetz.draw.line((-0.62, 0.48), (-0.62, -0.44), stroke: colors.ink + 0.88pt, mark: (end: ">", scale: 0.36, fill: colors.ink))
          cetz.draw.content((1.16, 0.02), box(fill: white, stroke: 0.5pt + colors.cut.lighten(25%), radius: 2pt, inset: (x: 2.2pt, y: 1.1pt), text(size: 5.5pt, top-edge: "bounds", bottom-edge: "bounds", fill: colors.cut)[$+1$]))
        }),
        [puncture $times.o$, ref. cut $r$ (flag $->$ $+1$)],
      ),
      (
        lg.swatch(width: 1.92, {
          ov.rooted-cut-ray(-1.58, 0.0, angle: 0deg, length: 1.24, color: colors.beam1, puncture-color: colors.beam1, flag-scale: 0.78, puncture-radius: 2.8pt)
          cetz.draw.line((0.28, 0.0), (1.68, 0.0), stroke: (paint: colors.ghost, thickness: 0.92pt, dash: "dashed", cap: "round"))
          ov.cut-flag((1.68, 0.0), (1, 0), color: colors.ghost, scale: 0.76, thickness: 0.9pt)
        }),
        [IS ray (blue); shifted $r'$ (teal)],
      ),
      (
        lg.swatch(width: 1.92, {
          cetz.draw.circle((0.85, 0), radius: 0.44, fill: colors.cut.transparentize(90%), stroke: none)
          cetz.draw.line((-1.15, 0), (0.85, 0), stroke: (paint: colors.ink, thickness: 0.9pt))
          let ca = cv.arc((0.85, 0), 0.62, 125deg, 235deg)
          cv.to-cetz(ca, stroke: (paint: colors.cut, thickness: 1.0pt, dash: "densely-dashed", cap: "round"))
          cetz.draw.circle((0.85, 0), radius: 0.25, fill: colors.ink, stroke: colors.ink + 0.9pt)
        }),
        [Cutkosky / final-state cut],
      ),
      (
        lg.swatch(width: 1.92, {
          cetz.draw.line((-1.62, 0.20), (-0.42, 0.20), stroke: (paint: colors.beam1.transparentize(65%), thickness: 3.4pt, cap: "round"))
          cetz.draw.line((-1.62, 0.20), (-0.42, 0.20), stroke: (paint: colors.ink, thickness: 0.8pt))
          cetz.draw.line((-1.62, -0.24), (-0.42, -0.24), stroke: (paint: colors.beam2.transparentize(65%), thickness: 3.4pt, cap: "round"))
          cetz.draw.line((-1.62, -0.24), (-0.42, -0.24), stroke: (paint: colors.ink, thickness: 0.8pt))
          cetz.draw.rect((-0.14, -0.26), (0.38, 0.26), radius: 0.1, fill: colors.beam1.transparentize(72%), stroke: colors.beam1 + 0.5pt)
          cetz.draw.rect((0.54, -0.26), (1.06, 0.26), radius: 0.1, fill: colors.beam2.transparentize(72%), stroke: colors.beam2 + 0.5pt)
          cetz.draw.rect((1.22, -0.26), (1.74, 0.26), radius: 0.1, fill: colors.beam3.transparentize(72%), stroke: colors.beam3 + 0.5pt)
        }),
        [$h_e > 0$ / $< 0$; beams $U_1, U_2, U_3$],
      ),
      (
        lg.swatch(width: 1.92, {
          cetz.draw.line((-1.55, 0.0), (0.15, 0.0), stroke: (paint: colors.cut-alt.lighten(78%), thickness: 3.8pt, cap: "round"))
          cetz.draw.line((-1.55, 0.0), (0.15, 0.0), stroke: (paint: colors.cut-alt, thickness: 1.05pt))
        }),
        [lifted cycle / $W = 2$ cut],
      ),
    ),
  )

  let lookup = (
    propagators: prop-section,
    vertices: vertex-section,
    cuts: cuts-section,
  )
  let selected = groups.map(g => lookup.at(g))

  lg.key(
    selected,
    title: title,
    accent: colors.accent,
    text-color: colors.ink,
    divider-height: divider-height,
  )
}
