#import "../../shared.typ": release-note, source-link

#let changelog = [
= Version history

#release-note([
  GammaLoop does not yet have a consolidated changelog. Repository tags and their linked pull
  requests are the available release record. This page makes that gap explicit instead of
  presenting development documentation as a complete release history.
])

== Components and version sources

- Repository revision: #link("https://github.com/alphal00p/gammaloop/tags")[GammaLoop tags and releases].
- Python distribution: #source-link("pyproject.toml", label: "pyproject.toml").
- Core Rust library: #source-link("crates/gammalooprs/Cargo.toml", label: "gammalooprs package metadata").
- Rust/Python application API: #source-link("crates/gammaloop-api/Cargo.toml", label: "gammaloop-api package metadata").

These components can evolve independently. Record all of them when reporting a result or asking
for support.

== Choosing the matching documentation

The `latest` channel follows current development. Documentation under `snapshots/<tag>` stays
with a tagged release. Use the snapshot matching your checkout whenever command options, state
files, or API signatures differ from `latest`.

== Upgrade checklist

Release notes currently live with repository tags and their linked pull requests rather than in
one consolidated changelog. Review them before upgrading, especially when you depend on
persisted states, CLI scripts, Python bindings, or numerical results. Keep a copy of valuable
state directories and re-run validation samples after changing versions.

== Changes that a script or a result can notice

These changes came with the scheme of Breitenlohner, Maison, 't Hooft and Veltman (BMHV) for the
ultraviolet forest. They also reach calculations that do not use that scheme.

- *Exit status.* `gammaloop` now ends with exit status 1 when a command given on the command line
  or in a run card fails, when the session cannot start, or when the state cannot be saved. It
  used to end with 0. A script that stops at the first failing program will now stop there. A
  command that fails while you type in an interactive session does not change the status.
- *A counterterm could be missing.* For two or more divergent loops without a common vertex the
  program could leave out the product of their counterterms, depending on the numbering of the
  lines. The counterterm of the whole graph was then wrong, without a message. Compute a graph with
  two or more such loops again if you rely on an older result. The degree of divergence of such
  loops is now the sum of their degrees. The orchestrators `legacy_dag_forest` and `compare` do not
  support such graphs: they stop with `Union not implemented`, and they do not refuse a product of
  which one part is not subtracted. Use the default `hedge_poset`.
- *Stored counterterms.* Start a new store for `DeltaBackingStore`: rows of older versions can lack
  the product named above, or hold a value for a graph that is refused now, since one index name
  stands for two sums in it. The number `DELTA_SEMANTICS` in the key of a row is now 3, so the
  program does not find such rows any more.
- *The degree of divergence when a leading power cancels.* A subgraph whose leading power of the
  loop momentum cancels between the terms of its vertices was treated as power divergent. With the
  same prescription for logarithmic and power divergences, which is the default, its value does not
  change. With different prescriptions it can.
- *The column "bare DOD" of the ultraviolet profile.* Degrees below -2 are now exact; they used to
  stop at -2. A numerator that vanishes is shown as "zero numerator"; it used to be shown as 0. In
  the function `compute_dod` it is the number -1073741824. No counterterm changes with this.
- *An error in place of a value.* With the default orchestrator, three inputs that gave a value
  before are now refused: a divergent subgraph for which no loop-momentum basis is found
  (`DivergentWithoutBasis`), a product of disjoint loops of which one part is not subtracted
  (`UnionNotFactorized`), and a loop-momentum basis along a guide that leaves out vertices of
  its component (`ForestGuideMismatch`), which only a debug build noticed.
- *Values that were wrong.* Some older values were wrong, without a message: where two sums of one
  term had got the same index name; under the BMHV scheme, where a projection onto the
  four-dimensional or the evanescent part had an index of the other part or two full indices; and
  where a vertex rule holds `PSlash(i, j, leg)`, whose momentum lacked its sign on a leg that leaves
  the vertex. The value is now right, or the graph is refused by name. Apart from the points above,
  we know of no other reason for a changed value. Some graphs with a right value are refused too, for
  example one with the same index name in two disjoint loops: give every sum in a numerator an index
  name of its own. Compute again what you rely on.
- *Memory on Linux.* The program no longer uses transparent huge pages, and the programs it
  starts do not either. This changes memory use and run time, not results. Set
  `MIMALLOC_ALLOW_THP=1` to have them again. Any value other than 0, 1, false, true, off, on, no
  or yes is an error.
- *Switches of the environment.* `GAMMALOOP_FAST_RESTORE` and `GAMMALOOP_FAST_SCALAR_VACUUM` (`on`,
  `off` or `shadow`), `GAMMALOOP_BMHV_WORD_MEMO` (`on` or `off`) and `GAMMALOOP_BMHV_MEMO_CAP_BYTES`
  (a number of bytes) choose between code paths of the BMHV scheme with equal results. Three
  switches also act in a calculation that does not use the scheme: `GAMMALOOP_DIRECT_MATERIALIZE`
  (on by default) takes a faster path with the same result, `GAMMALOOP_DIRECT_MATERIALIZE_CHECK`
  (off by default) compares the two paths, and `GAMMALOOP_CHECK_FAST_DOD` (off by default) computes
  every degree of divergence in two ways and compares them. Every run reads all switches, writes
  one line about them into its log, and stops on a value it does not know.
- *The printed form of a counterterm with a Levi-Civita tensor.* The algebra now makes a second
  pass over such an expression if it is not larger than 512 KiB. The value is the same; the text can
  differ from that of an older version. Compare values, not texts.
- *The Rust interface.* The trait `UltravioletGraph` has new required methods, `Spinney::new` and
  the functions that build the woods return a `Result`, and `ApproximationType` has a new value. A
  program built on the crate `gammalooprs` has to be adapted.
- *Building.* A plain `cargo build` now links eight programs in place of one, and the package
  `zstd-sys` needs a C compiler. `just build-cli` builds one program, as before.

== Reproducibility record

Include the repository tag or commit, the Python distribution version, the `gammalooprs` version,
the run card, and any relevant settings overrides. This makes a calculation easier to reproduce
and distinguishes a software change from a configuration change.
]
