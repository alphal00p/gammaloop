<div align="center">
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/alphal00p/gammaloop/main/assets/gammalooplogo-dark.svg">
  <img src="https://raw.githubusercontent.com/alphal00p/gammaloop/main/assets/gammalooplogo-light.svg" width="300">
</picture>

<a href="https://nix-ci.com/gh:alphal00p:gammaloop/main"><img src="https://nix-ci.com/badge/gh:alphal00p:gammaloop/main?v=2" alt="Nix-CI" height="20"></a>
<a href="https://github.com/alphal00p/gammaloop/actions/workflows/continuous-integration.yml"><img src="https://github.com/alphal00p/gammaloop/actions/workflows/continuous-integration.yml/badge.svg?branch=main" alt="GitHub Actions" height="20"></a>
<a href="https://www.alphaloop.ch/"><img src="https://img.shields.io/badge/docs-alphaloop.ch-blue" alt="Documentation" height="20"></a>
<!--[![crates.io](https://img.shields.io/crates/v/spenso.svg)](https://crates.io/crates/spenso)
[![Build Status](https://github.com/alphal00p/spenso/actions/workflows/ci.yml/badge.svg)](https://github.com/alphal00p/spenso/actions/workflows/ci.yml)
[![codecov](https://codecov.io/github/alphal00p/spenso/graph/badge.svg?token=ST0XA54QSF)](https://codecov.io/github/alphal00p/spenso)
[![Ask DeepWiki](https://deepwiki.com/badge.svg)](https://deepwiki.com/alphal00p/spenso)-->
</div>

# GammaLoop

GammaLoop computes differential collider cross-sections with Local Unitarity. It combines a
stateful command-line application with Rust and Python APIs and the FeynKit, Linnet, Spenso,
Idenso, and Vakint research libraries.

The [live αLoop documentation](https://alphal00p.github.io/gammaloop/) is the user entry point.
Its canonical sources are Typst files under [`docs/products`](docs/products); this README is only
the compatibility index shown by GitHub and package tooling.

## Start here

- [Build, create, inspect, and resume a GammaLoop state](https://alphal00p.github.io/gammaloop/products/gammaloop/latest/tutorial/)
- [Generate processes and manage integration workspaces](https://alphal00p.github.io/gammaloop/products/gammaloop/latest/guides/process-generation/)
- [Inspect events, selectors, and observables from Python or Rust](https://alphal00p.github.io/gammaloop/products/gammaloop/latest/guides/events-and-observables/)
- [Choose the CLI, Rust, or Python interface and enable shell completion](https://alphal00p.github.io/gammaloop/products/gammaloop/latest/reference/interfaces/)
- [Browse the generated API and CLI reference](https://alphal00p.github.io/gammaloop/products/gammaloop/latest/reference/)

For a source checkout, the supported environment and a quick smoke test are:

```bash
nix develop
just build-cli-release
./gammaloop --help
```

The tutorial explains non-Nix prerequisites, the repository wrapper, state paths, run-card
replay, and the cost of the maintained scientific examples.

## Standalone FeynKit toolkit

The `feynkit-*` crates expose reusable model loading, graph generation, CFF,
kinematics, and tensor reduction through Rust and `symbolica.community.hepkit`.
Start with the [FeynKit manual](https://alphal00p.github.io/gammaloop/products/feynkit/latest/),
its [Rust quickstart](https://alphal00p.github.io/gammaloop/products/feynkit/latest/quickstart/rust/),
or its [Python quickstart](https://alphal00p.github.io/gammaloop/products/feynkit/latest/quickstart/python/).
The [canonical Typst manual](docs/products/feynkit/main.typ) also covers tensor selectors,
notebook rendering, and registration in the combined Symbolica host.

## Related products

- [Linnet](https://alphal00p.github.io/gammaloop/products/linnet/latest/): half-edge graphs, Linnest layout, and Clinnet rendering
- [Spenso](https://alphal00p.github.io/gammaloop/products/spenso/latest/): typed tensors and executable tensor networks
- [Idenso](https://alphal00p.github.io/gammaloop/products/idenso/latest/): symbolic tensor identities and rewrites
- [Vakint](https://alphal00p.github.io/gammaloop/products/vakint/latest/): vacuum-integral matching and evaluation
- [Tydenso](tydenso/README.md): the Typst interface to Spenso and Idenso, with an independent Wasm workspace under `tydenso/`

Spenso's matching Typst, HTML, SVG, and notebook display API is documented in the
[Python guide](https://alphal00p.github.io/gammaloop/products/spenso/latest/guides/python/),
including SVG export through the optional Python package typst (typst-py).

See [www.alphaloop.ch](https://www.alphaloop.ch) for the broader project and literature.

## License and citation

Code written for this repository is available under the [MIT License](LICENSE). Symbolica and
other third-party software keep their own terms. The `gammaloop` command-line application
activates GammaLoop's Symbolica OEM license. The Rust and Python libraries, and standalone use of
FeynKit, Spenso, Idenso, Vakint, or Linnet's `symbolica` feature, need your own
`SYMBOLICA_LICENSE`.

GammaLoop, the complete monorepo, and the library families have separate versioned Zenodo
records. Cite the DOI of the version used in a calculation; see [`CITATION.cff`](CITATION.cff)
and the [software citation note](docs/architecture/software-citation.typ). Maintainers release
through the [release procedure](docs/architecture/releasing.typ).

## Contributing

Read [`CONTRIBUTING.typ`](CONTRIBUTING.typ) before editing. Typst is the canonical format for
authored documentation; files named exactly `README.md` and `AGENTS.md` are compatibility
exceptions and should remain concise indexes.

User-facing references:

- [GammaLoop DOT input format](https://alphal00p.github.io/gammaloop/products/gammaloop/latest/guides/dot-input/)
- [Process and graph generation](https://alphal00p.github.io/gammaloop/products/gammaloop/latest/guides/process-generation/)
