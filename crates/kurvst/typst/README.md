# Kurvst

Bezier and Hobby curves, arc-length trimming, path patterns, and parallel paths for Typst,
drawn natively or with CeTZ.

![Kurvst curves, patterns, and parallel paths](docs/showcase.png)

## Quickstart

Build a path, transform it, and draw the result:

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

`to-native` draws the same paths as native Typst curves, without a CeTZ canvas:

```typ
#import "@preview/kurvst:0.1.0" as kurvst

#let spline = kurvst.hobby-spline(((0, 0), (1.5, 1.2), (3, 0), (4.5, 1)))
#kurvst.to-native(spline, unit: 1cm, stroke: 1pt)
```

## Features

Paths are plain Typst dictionaries. Every transform takes a path and returns a path, so
calls compose freely.

| Task | Functions |
| --- | --- |
| Construct | `path`, `line`, `quad`, `cubic`, `arc`, `append` |
| Interpolate points | `hobby-spline`, `hobby-through`, `split-through` |
| Transform | `trim`, `parallel`, `layer`, `outline` |
| Decorate | `pattern` with `wave`, `zigzag`, `coil`, or your own points |
| Measure | `length`, `intersections`, `frames` |
| Draw | `to-native`, `to-cetz`, `to-cetz-data` |

- **Arc-length geometry:** trims, wavelengths, and shifts are distances along the curve,
  not Bezier parameters.
- **Clean coil ends:** taper a periodic coil, angle its ends, or fit complete turns to the
  path with `coil(fit-length: ..)`.
- **Splittable patterns:** `split-at` cuts a finished pattern into parts, so colors and gaps
  never restart its phase.

The geometry engine is [Kurbo](https://github.com/linebender/kurbo), compiled to a small
WebAssembly plugin.

## Documentation and examples

- [Kurvst curve and path guide](https://alphal00p.github.io/gammaloop/products/gammaloop/latest/guides/kurvst/):
  the manual online
- [`docs/manual.pdf`](docs/manual.pdf): the same manual with every example rendered, from
  [`docs/manual.typ`](docs/manual.typ)
- [`examples/`](examples/): complete drawings to start from

## Compatibility and license

Kurvst requires Typst 0.15.0 or newer. Typst fetches its CeTZ dependency automatically.

Kurvst is available under the [MIT license](LICENSE). It is developed in
[GammaLoop](https://github.com/alphal00p/gammaloop); see
[`CONTRIBUTING.typ`](https://github.com/alphal00p/gammaloop/blob/main/CONTRIBUTING.typ) to
contribute.
