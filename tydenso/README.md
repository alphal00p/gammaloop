# Tydenso

Tydenso is GammaLoop's Typst interface to Spenso and Idenso. Its nested Cargo
workspace intentionally keeps the WebAssembly dependency graph separate from
GammaLoop's native Python and command-line builds.

The complete Typst package lives in [`typst`](typst), including its manual,
examples, tests, compressed engine, and small inflater plugin. Build and check
it from the repository root with:

```sh
just tydenso::build
TYMBOLICA_CHECKOUT=/path/to/symbolica-typst-plugin just tydenso::check
just tydenso::manual
```

The interop tests require `TYMBOLICA_CHECKOUT` to point to
[`symbolica-dev/symbolica-typst-plugin`](https://github.com/symbolica-dev/symbolica-typst-plugin) at Git HEAD
`442dffba00638a8f777933d3906167fd9af3cc61`, the source of the crates.io release
`symbolica-typst-plugin` 0.1.0 resolved by the nested Rust workspace. The check uses Nix to rebuild its combined algebra and integration engine
in a temporary copy. GammaLoop, Tydenso and the Typst plugin resolve Symbolica 3.1.0, Numerica 3.1.0
and Graphica 3.0.1 from crates.io, as selected in the root `Cargo.lock`,
so their Atom payload formats agree.
It preserves the checkout and reuses compiled dependencies in
`target/tymbolica` at the repository root. The Rust payload dependency is the
crates.io release built from that revision.

See the [Tydenso manual source](typst/manual.typ) for the public Typst interface.

Tydenso is licensed under the [MIT license](LICENSE) carried in this directory.
