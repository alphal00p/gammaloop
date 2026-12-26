# Vakint

Vakint matches, canonicalizes, tensor-reduces, and evaluates single-scale vacuum integrals for
high-energy physics. It combines Symbolica expression handling with analytic FORM-backed methods
and numerical pySecDec evaluation.

Use the canonical Typst documentation for maintained workflows:

- [overview and backend boundaries](https://alphal00p.github.io/gammaloop/products/vakint/latest/)
- [matching-only tutorial](https://alphal00p.github.io/gammaloop/products/vakint/latest/tutorial/)
- [staged evaluation, numerical substitution, result interpretation, and citations](https://alphal00p.github.io/gammaloop/products/vakint/latest/guides/evaluation/)
- [Rust and Python interfaces](https://alphal00p.github.io/gammaloop/products/vakint/latest/reference/interfaces/)

The crate also contains source examples under [`examples/`](examples/); check them against the
versioned API reference before adapting them. Vakint is exposed to Python through
`symbolica.community.hepkit.vakint` when that community module is included in the installed Symbolica
assembly, not as an independent Python distribution.

FORM, MATAD, FMFT, and pySecDec are required only by the selected evaluation path; matching can
use an empty evaluation order. Contributor policy is in [`CONTRIBUTING.typ`](../../CONTRIBUTING.typ).

## License

Vakint is available under the MIT License. It uses Symbolica, which has its own license terms:
library users must configure their own Symbolica license, because GammaLoop's OEM license does
not extend to standalone Vakint use.

## Citation

Vakint versions `0.1.0`, `0.1.2` and later are archived in a versioned Zenodo record. Cite the
DOI of the version you used; see [`CITATION.cff`](CITATION.cff) and the
[software citation note](https://github.com/alphal00p/gammaloop/blob/main/docs/architecture/software-citation.typ).
