# Kurvst

Kurvst uses Rust's [Kurbo](https://github.com/linebender/kurbo) in WebAssembly to bring fast path patterns to Typst.
Join curves, cut by arc length, find intersections, and draw parallel offsets.

![A woven cinquefoil knot beside a fitted coil, a wave, a custom pulse and a momentum arrow](docs/showcase.png)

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
