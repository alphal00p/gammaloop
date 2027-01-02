# FeynKit

FeynKit is a standalone toolkit for perturbative quantum field theory. It
provides:

- normalized and UFO models;
- Feynman-diagram generation with exact symmetry factors;
- graphs and loop-momentum bases;
- cross-free family (CFF) representations;
- amplitudes;
- kinematics and observables;
- covariant tensor reduction;
- tropical momentum-space sampling.

The `feynkit` crate is a feature-gated facade over the focused crates of the
family:

- `feynkit-model`
- `feynkit-graph`
- `feynkit-generator`
- `feynkit-cff`
- `feynkit-amplitude`
- `feynkit-kinematics`
- `feynkit-observables`
- `feynkit-tensor`
- `feynkit-ufo`
- `feynkit-tropical`

The default features cover models, graphs, generation, CFF, amplitudes,
kinematics, observables and tensor reduction. Enable `ufo` only when the
application also provides an attached Python interpreter, and `tropical` for
tropical sampling. Depend on a focused crate directly when you need fewer
dependencies.

```toml
[dependencies]
feynkit = "0.1"
```

The [FeynKit manual](https://alphal00p.github.io/gammaloop/products/feynkit/latest/)
covers the Rust and Python quickstarts, tutorials, guides and API reference.

## License

FeynKit is available under the MIT License. `feynkit-tropical` derives from
[momtrop](https://github.com/alphal00p/momtrop), which is also MIT licensed.

FeynKit uses Symbolica, so library users must configure their own Symbolica
license. GammaLoop's OEM license does not extend to standalone FeynKit use.

## Citation

FeynKit is archived on Zenodo as its own versioned software family. Cite the
DOI of the version you used; see [`CITATION.cff`](CITATION.cff) and the
[software citation note](https://github.com/alphal00p/gammaloop/blob/main/docs/architecture/software-citation.typ).
