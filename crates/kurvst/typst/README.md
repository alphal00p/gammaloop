# Kurvst

Kurvst wraps Rust's [Kurbo](https://github.com/linebender/kurbo) library
(`kurbo` crate) in a WebAssembly plugin for Typst. Use it to build 2D Bézier
curves, measure and trim them by arc length, find intersections, create
parallel offsets, fit patterns and turn strokes into outlines.

![A woven cinquefoil knot beside a fitted coil, a wave, a custom pulse and a momentum arrow](docs/showcase.png)

## Kurvst and CeTZ

[CeTZ](https://typst.app/universe/package/cetz) provides a 2D and 3D canvas
with coordinate systems, anchors, transforms, labels, styles and marks such
as arrowheads. Use `cetz.draw.boolean` for the union, difference or
intersection of closed paths, including compound paths.

Kurvst complements CeTZ with 2D path operations. It fits Hobby splines,
finds transverse intersections and builds parallel offsets along the local
normal. It measures and trims curves by arc length to a specified tolerance.
Fitted waves, coils and custom patterns keep their phase when split at
chosen distances along the curve.

Use `to-cetz` to draw on the canvas, `to-cetz-data` to access the subpaths,
or `to-native` to draw a standalone Typst `curve`. For filled vector artwork,
`kurvst.outline` expands a stroke into a closed path. The
[knot logo](examples/knot-logo.typ) uses `cetz.draw.boolean` with
`op: "difference"` to cut transparent gaps around the crossing stroke.

## Quickstart

`hobby-spline` fits a smooth curve through the given points. The same spline
can serve as the baseline for a wave and the reference for a parallel path.

```typ
#import "@preview/cetz:0.5.1"
#import "@preview/kurvst:0.1.0" as kurvst

#let spline = kurvst.hobby-spline(((0, 0), (1.5, 1.2), (3, 0), (4.5, 1)))
#let wave = kurvst.pattern(spline, pattern: "wave", amplitude: 0.12, wavelength: 0.5)
#let rail = kurvst.parallel(spline, distance: 0.35)

#cetz.canvas({
  kurvst.to-cetz(wave, stroke: blue + 1pt)
  kurvst.to-cetz(rail, stroke: 1pt)
})
```

The wavelength is measured along the spline, so the spacing stays uniform
through bends. The parallel path is offset along the local normal.

Use `to-native` to draw a path as a Typst `curve` outside a CeTZ canvas.

```typ
#import "@preview/kurvst:0.1.0" as kurvst

#let spline = kurvst.hobby-spline(((0, 0), (1.5, 1.2), (3, 0), (4.5, 1)))
#kurvst.to-native(spline, unit: 1cm, stroke: 1pt)
```

`unit` sets the physical length of one path unit. The positive y axis
points down in native Typst and up in CeTZ.

## Working with paths

Each transform returns a new path dictionary. For example, pass the result
of `trim` directly to `pattern` to start a wave at the trimmed endpoint.

| Task | Functions |
| --- | --- |
| Construct | `path`, `line`, `quad`, `cubic`, `arc`, `append` |
| Interpolate points | `hobby-spline`, `hobby-through`, `split-through` |
| Transform | `trim`, `parallel`, `layer`, `outline` |
| Decorate | `pattern` with `wave`, `zigzag`, `coil`, or your own points |
| Measure | `length`, `intersections`, `frames` |
| Draw | `to-native`, `to-cetz`, `to-cetz-data` |

- To remove the first quarter of a spline, set
  `start-outset: kurvst.length(spline) / 4`.
- A periodic coil tapers at anchored ends. Use `coil(fit-length: L)` to
  fit full-amplitude turns to a path of length `L`.
- `split-at` subdivides the fitted pattern at distances along the original
  path. Omitting a section leaves a gap without a phase shift.

## Documentation and examples

The [online guide](https://alphal00p.github.io/gammaloop/products/gammaloop/latest/guides/kurvst/)
and [PDF manual](docs/manual.pdf) pair each example with its drawing.
The [manual source](docs/manual.typ) and [standalone examples](examples/)
include the complete Typst code.

## Compatibility and license

Kurvst requires Typst 0.15.0 or newer. Typst downloads CeTZ automatically,
including for documents that use only `to-native`.

Kurvst is part of [GammaLoop](https://github.com/alphal00p/gammaloop) and is
available under the [MIT license](LICENSE). See the
[contributor guide](https://github.com/alphal00p/gammaloop/blob/main/CONTRIBUTING.typ)
for development instructions.
