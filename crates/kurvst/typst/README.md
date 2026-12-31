# Kurvst

Draw Bézier curves and Hobby splines in Typst. You can trim a curve, run a wave
along it, or draw a second curve alongside it, all from the same path.

![Kurvst curves, patterns, and parallel paths](docs/showcase.png)

## Quickstart

Let's draw a wave and a parallel line that follow the same bends. We only need
to give `hobby-spline` four points. Kurvst takes care of the control points.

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

Notice how the blue wave follows the spline even as it changes direction.
The wavelength of `0.5` is measured along the spline. Try changing the last
point and both curves will follow it.

To see the spline itself, you can draw it as a native Typst curve without a
CeTZ canvas.

```typ
#import "@preview/kurvst:0.1.0" as kurvst

#let spline = kurvst.hobby-spline(((0, 0), (1.5, 1.2), (3, 0), (4.5, 1)))
#kurvst.to-native(spline, unit: 1cm, stroke: 1pt)
```

Here, one path unit is `1cm`. Positive y points down in native Typst and up
in CeTZ, so the bends appear flipped.

## Working with paths

A path is a plain Typst dictionary. Each transform gives you a new path, so
you can trim the spline first and then pass the result to `pattern`.

| Task | Functions |
| --- | --- |
| Construct | `path`, `line`, `quad`, `cubic`, `arc`, `append` |
| Interpolate points | `hobby-spline`, `hobby-through`, `split-through` |
| Transform | `trim`, `parallel`, `layer`, `outline` |
| Decorate | `pattern` with `wave`, `zigzag`, `coil`, or your own points |
| Measure | `length`, `intersections`, `frames` |
| Draw | `to-native`, `to-cetz`, `to-cetz-data` |

- **Measure along the curve.** Trims, wavelengths, and shifts use arc length.
  To trim a quarter off the start, use `start-outset: kurvst.length(spline) / 4`.
- **Choose how a coil ends.** Taper the ends, let them meet the path at an
  angle, or fit the turns to the whole path with `coil(fit-length: ..)`.
- **Change colors mid-turn.** Use `split-at` to cut the finished pattern.
  You can even leave a gap and the wave will pick up in phase on the other side.

Kurvst uses [Kurbo](https://github.com/linebender/kurbo) for the geometry,
compiled into a small WebAssembly plugin.

## Documentation and examples

Read the [online guide](https://alphal00p.github.io/gammaloop/products/gammaloop/latest/guides/kurvst/)
or open the [PDF manual](docs/manual.pdf) to see each example alongside its
drawing. You can also browse the [manual source](docs/manual.typ) and adapt a
[complete drawing](examples/) for your document.

## Compatibility and license

You'll need Typst 0.15.0 or newer. Typst fetches Kurvst's CeTZ dependency
automatically, even if you only draw native curves.

Kurvst is part of [GammaLoop](https://github.com/alphal00p/gammaloop) and is
available under the [MIT license](LICENSE). Contributions are welcome!
See the [contributor guide](https://github.com/alphal00p/gammaloop/blob/main/CONTRIBUTING.typ)
to get started.
