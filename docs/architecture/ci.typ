= CI maintenance and measurements

Use `just ci-checks` for the selected local suite and `just ci-checks-and-upload`
before final review. The latter runs static checks and publishes compiled runtime
producers without running the runtime suite. NixCI runs that suite after the push.
See #link("../../CONTRIBUTING.typ#nixci-cache")[CONTRIBUTING.typ] for credentials,
licenses and retries. `just check` checks compilation through the selected
backend without running tests.

== Native development commands

The root Just recipes default to `backend=auto`. On configured Linux system-store
hosts outside CI (`CI` and `GITHUB_ACTIONS` unset), Hybrid dyndrv handles
interactive Rust builds, tests, listings, checks, Clippy and runs. Otherwise the
dispatcher selects the Nix build derivations and runtime runners when Nix is
available, or Cargo/Nextest and Maturin. The dispatcher prints the selected
backend and propagates its failures.
Use `just backend=cargo COMMAND`, `just test-cargo CRATE` or
`just build-cargo CRATE` for explicit local Cargo iteration. An explicit Cargo
override uses host tools when Cargo is available and otherwise bootstraps the
pinned native environment with Nix. Use `./scripts/with_dev_env.sh just
backend=cargo COMMAND` to select the pinned toolchain and native libraries
directly. This launcher caches a GC-rooted environment keyed by lockfile and
bootstrap inputs, avoiding the full flake source import on each invocation. See
#link("../../CONTRIBUTING.typ#development-commands")[Common Commands] for command
scope, specialized workflow exceptions and local `fmt` / `clean` operations.

`backend=dyndrv` explicitly selects the worker revision pinned in `flake.lock`.
Hybrid uses the live workspace and Cargo's local build state, with optional
compiler reuse from the system store. CI check and upload recipes use the Nix CI
graph. See #link("../../CONTRIBUTING.typ#dyndrv-development")[the dyndrv workflow]
for host requirements, qualification commands and retained state.

The Nix shell backend snapshots paths tracked by JJ or Git and copies
their live contents, including uncommitted edits. It excludes `target/` and
`.venv/`, and ignored files are not imported just because they exist beneath
the workspace root. Newly added inputs must be tracked. The bootstrap pins
shell tools before constructing the snapshot, keeps its tooling and source alive
for the command, and cleans up afterward. Nix evaluation and
build subprocesses receive an environment without `SYMBOLICA_LICENSE` or
`SYMBOLICA_LICENSE_SIGNED`.

Use `just test CRATE[,CRATE...] [NEXTEST_ARGS...]` for one or more workspace crates,
including libraries outside GammaLoop's core. `just test-all` and `just test-ci`
retain whole-workspace selection. For example:

```sh
just test spenso
just test idenso,feynkit-graph,feynkit-generator
just test linnest -E 'test(layout)'
just test gammaloop-integration-tests --test test_runs
```

Native commands share `.config/build-profile` (default `ci-optim`, matching CI).
`just profile=dev COMMAND` and `just profile=release COMMAND` select explicit
profiles for Rust and Python alike. The environment override is
`GAMMALOOP_BUILD_PROFILE`. For tests, `--cargo-profile` changes compilation
and `--profile` selects the Nextest runtime profile.

Cargo uses one native Nextest invocation with `--workspace` or repeated `-p`
selections. Features follow Cargo defaults and the caller's explicit flags;
`--lib` and `--test` are Cargo build selectors. This avoids repeated compilation
across per-package feature contexts and produces one JUnit report containing the
selected tests, without later package runs overwriting earlier results. Cargo
listing emits native Nextest JSON directly. Python API tests remain opt-in:
`just test-python-api` adds `--features python-api-tests` and requires a prepared
Python environment, as described in
#link("../../CONTRIBUTING.typ#api-python-interop")[API / Python Interop].

The Nix workspace graph owns archive selection, feature validation and platform
filters. Explicit features outside the cached contexts are rejected before
building. Cargo validates its own feature selections. `just ci-update`
regenerates the Guppy graph, static Cargo unit graph and NixCI scheduling configuration;
there is no separate development-test metadata file.

With Nix, the command builds or substitutes only that crate's archives and
runner dependencies, using the same feature contexts and runtime setup as CI.
Crates represented in multiple groups run each matching context, including the
integration/Python split with its prepared Python runtime. Test filters select
runtime execution without invalidating compilation artifacts. Tests execute on
every invocation, even when all compiled inputs and the runner are already cached.
An empty context is allowed when another context selects tests; an entirely
empty selection fails unless `--no-tests=pass` or `--no-tests=warn` is supplied.
`--profile ci_slow`, `--profile ci_validation` and `--profile manual_validation`
also select the slow lane's stack and worker settings.
Pass `-E` and `-P` separately from other short options; clusters such as `-vE`
are rejected so they cannot override mandatory platform exclusions.
The shell backend prints a fresh local directory under `target/test-reports/`,
with reports organized by group. Execution runs as the invoking user outside
the Nix builder, using a private writable source snapshot, home, cache and
temporary directory. `GAMMALOOP_WORKSPACE_ROOT`, `NEXTEST_WORKSPACE_ROOT` and
`INSTA_WORKSPACE_ROOT` point fixture and snapshot lookup at the relocated source
for that invocation. These are runner-owned overrides, not persistent shell
configuration; direct stub generators also honor the workspace-root overrides.
The source snapshot retains its CI group's context, including sibling
helper crates launched by documentation tests; compiled archives remain selected
per crate. A runtime resolves the license before replacing its home/config
directories: a nonempty `SYMBOLICA_LICENSE`, then `SYMBOLICA_LICENSE_SIGNED`,
then the caller's `${XDG_CONFIG_HOME:-$HOME/.config}/symbolica/license`.
The staged source is removed on exit, including generated failure state;
reports copied to the requested destination remain available.
`just test-nix CRATE[,CRATE...]` remains an explicit Nix-only command;
`just test-nix-all` selects the full CI aggregate.

The same runners are available as
`nix run .#test-CRATE -- REPORT_DIR NEXTEST_ARGS...`; for example:

```sh
nix run .#test-linnest -- target/test-reports/linnest -E 'test(layout)'
```

`just test-nix` uses the Nix shell backend. Runtime arguments are executable arguments,
not Nix evaluation inputs. `nix build .#test-CRATE` only prepares an executable;
it neither runs tests nor produces reports.
`just test-nix-runner` checks argument handling and archive reuse using Kurvst's
small test suite, plus documentation fixtures and the integration/Python split.
`just development-check` runs shell-command, wheel and publication regressions
without compiling workspace code.

`just build CRATE [CARGO_ARGS...]`, ordinary CLI builds, tests and wheels use the
shared profile. Explicit release recipes retain `release`; CLI variants retain
`ufo-import` and optional `abi3`. `check`, `clippy`, `doc` and `run` use the same shell entry point.
`nix/development.nix` owns the native build/check/doc/wheel derivations; compatible
builds reuse CI library artifacts. Built executables are atomically copied into
`target/PROFILE/` (`target/debug/` for `dev`) with fresh modification times for
the CLI launcher's profile selection described in Common Commands. Each installed
binary retains its own GC root at `target/nix/bin/PROFILE/BINARY`; another build
cannot discard the closure of a binary it did not replace. The UFO-enabled CLI
wrapper pins Python 3.13, its matching UFO runtime and renderer data, while wheel
builds retain the selected packaging interpreter.

`just python-wheel gammaloop|community` builds a native wheel;
`just python-develop gammaloop|community` also installs it in an existing virtual
environment. `--python`, `VIRTUAL_ENV`, the matching `CONDA_PREFIX`, then root
`.venv` determine the installation interpreter; system installs fail. All three
backends install built wheels with uv, forcing reinstallation only of the
selected distribution; dependency resolution may still change other packages.
Python source changes require rebuilding and reinstalling;
deliberately editable workflows can use manual `maturin develop`.

The default `gammaloop` wheel builds the separate `gammaloop._gammaloop` extension, using the
installed compatible Symbolica Python package. Building a combined kernel is
optional and requires selecting `community` explicitly.

Community is that combined `symbolica` host under
`examples/notebooks/symbolica-host`, registering FeynKit, Linnet and Spenso as
`hepkit`, `graph` and `tensor`, using the shared profile. It does not include
GammaLoop, and these recipes do not offer a standalone `feynkit-py` wheel.
GammaLoop accepts `--abi3`. Existing
`build-api` variants retain their profile and ABI choices. See
#link("../../CONTRIBUTING.typ#native-python")[Native Python packaging] for
dependency provisioning and explicit `--no-deps` use with existing Community
environments; root lockfile synchronization can replace the combined host.
The default `development-wheel` flake package is a GammaLoop extension
derivation using the shared profile, even without an explicit wheel request.

Nix wheel outputs retain extracted native extensions so Nix records their
runtime library references. Installation keeps a GC root under
`ENV/.nix-python/DISTRIBUTION`; exported wheels keep
`OUTPUT/.nix-WHEEL_FILENAME`. Installation and root replacement are serialized;
failed installations retain their pending root and the previous environment root.
Before installation, the selected interpreter checks the Nix native payload's
loader compatibility. Full package imports must pass before the permanent root
is replaced. Builds on Darwin omit Linux wheel compatibility flags; runtime
compatibility on each deployment host remains necessary.
Retain these roots while using the wheels,
which depend on the native Nix store. Packaged initializers supply a default
`SYMBOLICA_DATA_DIRECTORY` for renderer data without overriding an explicit
value.

== Local CI preparation

On `itphlies`, run `just ci-checks-and-upload` before pushing CI-enabled work.
The configured Nix daemon downloads matching cached outputs as needed; the
command checks static inputs, builds missing runtime producers and uploads their
closures. Finish the upload before pushing so NixCI can reuse that
work. Keep substitution enabled rather than downloading the whole cache or
forcing rebuilds.

In a non-colocated JJ workspace, `GAMMALOOP_CI_FLAKE_REF` can select the exact
Git-backed flake URI for the final commit. Job selection comes from that
flake's exposed `lib.SYSTEM.cachePublication.local`, and the same command builds
and uploads those selected jobs from that source, retaining its revision in generated documentation links
and excluding ignored local build artifacts. Its default remains the local
flake; the selected revision must match the code being qualified and pushed.

The local selection is `configuration.onlyBuild` in `nix/ci.nix` for the current
system. It includes static checks, group Nextest archives, runtime launchers
and the support outputs they consume. On x86_64 Linux, Nextest, the native CLI,
the Python module, the notebook host wheel, workspace Clippy, doctests and
documentation use the committed cargo-dyndrv unit graph.
`dyndrv-ci-shared-units` prepares compiler units needed by multiple jobs.
The selected native jobs on this platform do not restore Crane archives.
WASM still uses Crane for `wasm32-unknown-unknown`. Other platforms retain
the Crane native producers. Use the preview below to inspect the selection
for the current workspace graph. Publication follows
actual output references, including runtime closures and barriers;
licensed test results remain local execution output. Request-specific native
development builds and wheels are outside this selection. The normal
`gammaloop` CLI and fixed `notebook-host-wheel` are publication roots for
hosted readiness. The notebook performance runner and installed-wheel
documentation checks use that same pure Community wheel. The documentation
checks exercise the wheel's installed resource layout.

On x86_64 Linux, GitHub's shared producer job publishes `notebook-host-wheel`,
`gammaloop`, `gammaloop-python-module` and the `gammaloop-nextest-binaries`
check under an 8 GiB raw NAR limit. The fallback selection publishes
`crane-ci-prebuild` in place of the notebook host wheel. Documentation jobs obtain their compiler outputs
through the authenticated NixCI cache. The 8 GiB raw NAR limit applies to paths
absent from the authenticated NixCI cache and the configured upstream cache, and
the producer also logs its complete realized closure size. Matrix workers wait
for the Hestia manifest when the producer publishes missing paths; with a fully
substituted closure, workers use NixCI and upstream substitution directly.
Self-contained full merged archives drop input references, so this closure omits
many intermediate archives selected by the local upload command. A successful
GitHub producer publication does not imply
that every local CI producer is available from the cache. Closure size and
coverage must be measured from realized outputs; a partial local store cannot
establish the full publication size or all omitted producers.

Use `just ci-upload-preview [scope]` to inspect these boundaries. The scope is
`local`, `github` or `both`, defaulting to `both`; for example,
`just ci-upload-preview github` inspects the compact publication. The report
lists comparable selected attributes, output paths and realized/missing status, and sums
deduplicated closure paths and raw NAR bytes for realized roots. Missing roots
make the measurement partial. Selected CI producers outside GitHub's realized
requisites are confirmed absent from its full closure only when all GitHub
roots are realized. Raw NAR bytes do not measure compressed transfer size.

The tracked-source preview has a different flake identity from raw `.#`
publication: revision, NAR hash and modification metadata can differ, and raw
directory filters can include untracked files. The documentation runner and
shared-unit barrier include revision metadata, so
`publication.sourceRevisionDependent` lists them separately. The preview reports
their attributes without evaluating their derivations, so it can stay offline with
import-from-derivation disabled. Reported bytes are a comparable-root
subtotal; the entire local upload size remains unknown when roots are excluded,
even when comparable coverage is complete. This does not change upload selection.

The preview evaluates offline with import-from-derivation disabled and queries
the local store. It never realizes or downloads selected artifact outputs,
uploads, or runs tests. The existing `develop.sh` entry may first bootstrap
pinned shell and Python inspection tools; that tooling bootstrap is the limited
exception to read-only inspection.

== Configuration and cache boundaries

#table(
  columns: (1fr, 1fr),
  table.header([File], [Responsibility]),
  [`flake.nix`], [Compose public packages, checks, apps and development shells],
  [`nix/rust-workspace.nix`], [Rust sources, features, build profiles and artifact reuse],
  [`nix/development.nix`], [Native build, check, Clippy, Rustdoc and wheel derivations],
  [`nix/documentation.nix`], [Documentation sources, reusable build artifacts and publication checks],
  [`nix/cargo-runtime.nix`], [Prepared Cargo environments for licensed doctest and documentation execution as the invoking user],
  [`nix/native-ci-runtime.nix`], [Licensed doctest and documentation launchers for prebuilt compiler artifacts and executables],
  [`nix/ci.nix`], [Test groups, required producers and NixCI scheduling],
  [`nix/dyndrv-ci.nix`], [Static cargo-dyndrv compiler unit derivations],
  [`scripts/*_dyndrv_ci_*.py`], [Export Cargo unit graphs, execute compiler plans and stage Nextest archives],
  [`nix/ci-workspace-graph.json`, `nix/dyndrv-ci-graph.json`, `nix-ci.nix`], [Generated workspace and compiler unit graphs and self-contained NixCI configuration],
  [`scripts/develop.sh`], [Backend selection and tooling bootstrap],
  [`scripts/develop_nix.sh`], [Tracked source snapshots, Nix commands and native artifact retention],
  [`scripts/with_dev_env.sh`, `nix/native-dev-env.nix`], [Cached lockfile-pinned native development tools],
  [`scripts/develop_dyndrv.sh`, `nix/dyndrv-bootstrap.nix`, `nix/dyndrv.nix`], [Pinned worker bootstrap, compiler environment and explicit dyndrv dispatch],
  [`scripts/python_wheel.py`], [Python interpreter selection, wheel packaging and installation],
  [`justfile`, `just/tests.just`], [Public native development commands],
  [`just/ci.just`], [Local checks, uploads, regeneration and reporting],
  [`.github/scripts/run-nix-ci-check.sh`, `.github/workflows/nix.yml`], [Realize check inputs, execute each runtime runner and export timing metadata],
  [`.github/scripts/ci-report.mjs`], [Collect and compare existing CI runs],
)

Actions use Rust 1.98.1, matching the Nix toolchain, for native and WebAssembly
builds. Update the toolchains deliberately together.
Main's native Actions jobs install Just 1.58.0 rather than the Ubuntu package,
which cannot parse the shared recipe attributes. Fast-test jobs also install
Typst 0.15.1 and prebuilt Jujutsu 0.45.1 for drawing and provenance tests.
These tools are verified before the test suite starts on Linux and macOS.
Manual dispatches can set `run_native_tests = false` for static-check debugging.
It defaults to true. Main pushes schedule the native tests when the changed
paths include native build inputs or CI code. Nix's runtime suite is independent
of this manual option.

Nix Actions producers and matrix workers authenticate to the NixCI cache before
realizing their exact inputs. They build one derivation at a time with four build
cores and retain output roots through Hestia publication. Nix's automatic store
collection keeps a 4–8 GiB free-space watermark; the producer checks for at least
12 GiB free before compiling and reports free space after realization. The
8 GiB publication limit is independent of temporary compiler and store usage.
Documentation Pages uses Hestia as a read-only substituter and uses the
authenticated NixCI cache when credentials are configured.

Automatic NixCI work covers tests, Clippy, doctests, formatting, graph validation,
the full documentation publication check, necessary producers and final success.
The documentation check validates generated references and examples, renders
latest and snapshot sites, checks their HTML, and exercises publication behavior.
It executes as the invoking user with a runtime license; reusable Cargo
artifacts are scheduled separately. `just ci-checks` selects the same runtime
suite; uploads select its runners and compiled producers. Public flake `checks`
exclude licensed runtime checks. `nix flake check` covers unlicensed build/static
checks, including packaging, standalone Rustdoc, the persistent Typst renderer
and WASM; it does not establish licensed test success.

`hydraJobs` and `hydraJobsMain` retain executable runner derivations at their
licensed attributes. NixCI invokes `nix-ci-check-*` packages through its run
jobs. The Actions matrix explicitly restores runtime rows omitted by Hestia's
cache filter and executes each runner after building or substituting it.
`.github/scripts/run-nix-ci-check.sh` separates build and runtime exit status;
either failure fails the job. A cached runner still runs its tests.

`just test-nix-all`, `just doctest-nix` and the documentation step of
`just ci-checks` execute `nix-ci-check-gammaloop-nextest`,
`nix-ci-check-gammaloop-doctest` and `nix-ci-check-alphal00p-docs`.
These wrappers print their local report directory and accept an explicit
destination as their first argument. The Nextest runner also accepts runtime
selection arguments after that destination.

`nix/native-ci-runtime.nix` stages private sources and resolves the caller's
license for x86_64 Linux documentation and doctest runs. Doctests invoke
Rustdoc with the linked libraries from Cargo's workspace doctest graph.
Rustdoc compiles the snippets at runtime. Documentation invokes the prebuilt
catalog exporters, Python inventory exporters, examples test harness and
site builder. Per-crate Rustdoc produces HTML and search-index contributions
for each product. The product assembly merges those contributions with the
pinned Rustdoc's `--merge=finalize` pass and copies `{theme.css, help.html, settings.html}`
from a tiny empty-crate stub pass.
`nix/cargo-runtime.nix` supplies the prepared Cargo environment on other
platforms. Both runtime paths use private scratch directories and resolve
licenses outside evaluation and derivation attributes.

The generic documentation packages `alphal00p-docs-pages` and
`alphal00p-docs-snapshot-fixture` are executables accepting one absent or empty
output directory. For example, `nix run .#alphal00p-docs-pages -- target/docs-pages`
renders and validates pages locally. Compiled documentation inputs stay
cacheable; building the package prepares its runner rather than rendering pages.
The pages runner reads `ALPHAL00P_DOCS_CHANNEL` (`latest` by default) and requires
`ALPHAL00P_DOCS_SNAPSHOT_TAG` exactly when the channel is `snapshot`.

Compilation stays per crate. Source filtering preserves unaffected packages;
manifest and lockfile changes still invalidate broadly. Test dependencies avoid
multi-crate cycles: Linnet enables its own optional test features, and Spenso owns
the macro integration test. Regenerate Hakari after dependency/feature changes so
the shared cache does not retain unused build dependencies. Native package builds,
test harnesses and documentation share the optimized CI profile, compatible
features, Python interpreter and compiled library artifacts. On Linux, Nix
builds and native development shells use GCC with Nix-wrapped mold to preserve
library discovery and runtime search paths. Python extensions retain their ABI
and extension settings. Documentation stub exporters remain
separate because their global type registries can change the generated APIs when
combined. Unit-test crates and Rustdoc snippets still require their own compilation.
On x86_64 Linux the Clippy and doctest compiler units use per-package source
inputs. The doctest launcher stages the workspace test sources at runtime
for snippets that read fixtures.

Test-only Rust modules belong in the `ownTest` source list in
`nix/rust-workspace.nix`. Production library inputs exclude those files; unit-test
producers include them. Native and WASM arithmetic, Python embedding and extension
linking, and the lean/full Typst renderer remain distinct configurations.

Prebuild and normal dependency commands omit feature selections already encoded
by their generated Cargo anchors. Test dependency commands retain features on
selected component crates and all forwarded selectors, since a selector can
activate an optional dependency on a selected root. Expanded feature vectors still define
cache contexts and workspace checks.

On platforms with a locked Symbolica wheel, core API tests import UFO models
using Python packages pinned in `uv.lock`. These dependencies enter the runtime
environment through `PYTHONPATH`; they do not change the shared compiler
interpreter or compiled test archives. The wheel tags in `nix/ci.nix` define the
supported platforms: Linux on x86-64 and macOS on ARM. On Linux ARM, the core
group omits this runtime and excludes the two UFO-import tests through a Nextest
run-time filter, while loader-version validation still runs. Archive filtersets
cannot select individual tests. Explicitly requesting
`gammaloop-ufo-python-runtime` on Linux ARM reports the missing upstream wheel.

The NLO acceptance cases share one executable. Their assertions, workloads
and runtime worker reservations are unchanged.

== Browser and widget coverage

`packages.x86_64-linux.nix-ci-check-gammaloop-nextest-browser` is a separate
licensed runtime executable, scheduled by the `gammaloop-nextest-browser` NixCI
launcher. Run it with
`nix run .#nix-ci-check-gammaloop-nextest-browser -- target/test-reports/browser`.
It reuses
per-crate nextest archives for Linnet rendering, Spynso and FeynKit. Nixpkgs
from `flake.lock` supplies Chromium, Python Playwright, AnyWidget, Marimo and typst-py;
there is no browser installation or package resolution at test time. The same
pinned STIX Two Math assets used by the documentation renderer enter through
`SYMBOLICA_DATA_DIRECTORY`. Browser font requests are fulfilled from that bundle.

The check runs the ignored real widget/Chromium regressions, the native MathML
producer/client round trip, tensor font/layout and library-grid checks, and
FeynKit CFF/LTD/scoped energy displays. Fixtures come from the archived native
owners, with disposable loopback servers and browser processes owned by the
runner. Fresh per-package JUnit identities select validators for the producers
that actually ran. The live MathML producer shares the caller's native test
selection while the runner coordinates its client. Browser runners reject
Nextest stress options before launching native tests.
Optional Typst-only tests also run in this dependency-complete group. Ordinary Spynso nextest runs include the paging harness; only
its live AnyWidget case skips when that optional package cannot import.
The embedded interpreter is the PyO3 compile interpreter, whose store closure
contains Python's standard library. The browser group adds its optional Python
packages through `PYTHONPATH`, without changing the compiled interpreter.

== Fast tests and the full main suite

The shared Nextest configuration owns test selection. Ordinary local test
recipes and NixCI use `ci_gammaloop`: each test has a four-minute execution
limit, and a timeout fails. Compilation is outside that limit. Tests are
classified by measured duration, rather than excluding every `slow` module.
Other scalar cross-section tests remain eligible despite their `slow` module
names; the GL16 quartic case belongs to the long lane. A fast suite can still take
longer than four minutes because the limit applies to each test. NixCI splits
the `integration` group across four `hash:k/4` Nextest partitions
(`gammaloop-nextest-integration-1..4`) that reuse the single
`gammaloop-nextest-binaries-integration` archive.

The required external NixCI core job runs the direct soft-gluon shared-family
comparison with all Nextest slots reserved. Its reference evaluator exceeded
18 GiB in isolation. Hosted native and Nix core jobs exclude its
`large-memory-worker` group. The disjoint finite-prefix comparison peaked at
2.62 GiB and remains enabled on hosted workers with all slots reserved.

Every main push also runs the supported hosted suite through `hydraJobsMain`.
Non-integration package groups use `ci_full`. Integration runs its ordinary
fast selection plus four disjoint `ci_slow` partitions, including all six
mandatory soft-counterterm acceptance cases. These partitions reuse the
existing optimized archives and do not introduce another feature set or
compile each shard independently. Missing main-run license credentials fail
the workflow rather than silently dropping licensed tests. Standard branch
Nix jobs continue to use `hydraJobs` and do not select the long partitions.

Two integration cases exceed or nearly exhaust a long partition's two-hour
deadline and run in the scheduled long validation instead: GL262's three-route
local-UV comparison (issue \#334) and the photonic amplitudes. The
`ci_validation` profile selects them and gives each its own deadline. The
`Long validation` workflow runs each case as a separate job every Saturday
and on manual dispatch, which can select a single case. Each job reuses the
integration archive that main's Nix workflow published and fails early if it
is missing, rather than compiling it within its budget. `just test-validation`
runs the same cases with the selected backend; narrow it with `-E`.
Hosted runners stop a job after six hours, so a case whose measured budget
exceeds that needs a self-hosted runner.

GL262's first route took 5,627 s on main's CI. On the shared development host its three routes took
11,688–14,993 s, 15,205 s and 4,463 s. That totals about 2.4 times the first
route, or about 14,000 s on CI. The 330-minute deadline adds about 40 % headroom,
and its 355-minute job fits the hosted limit. Slower hosts, the development host included,
exceed that deadline. The photonic amplitudes took 6,167 s and 5,868 s on
the development host. Main's long-4 totals imply about 5,900–6,500 s on CI, 82–90 % of a
partition's deadline. Their 160-minute deadline adds about 50 % headroom over
the upper estimate, and their job allows 185 minutes.

The Mercedes graph with one extra loop (issue \#328) is a manual validation
only. It integrates three masses, and with its current sampling the estimate
cannot resolve the analytic target within any CI budget. No CI job selects it.
The `manual_validation` profile has no deadline and reports every hour;
`just test-manual-validation` runs it. Whether its runtime is a performance
regression is tracked separately.

`ci_full` includes nonignored slow cases. Existing quarantines and manual
external-backend checks remain explicit exclusions in the configuration;
their absence from automatic coverage does not establish that they are
unsupported. Ignored tests are not enabled wholesale.

Each Nextest runtime copies available per-package JUnit reports with individual
case durations into its local report directory, including reports emitted by a
failed test run. GitHub Actions exports test names, statuses and
durations to a CSV artifact. Captured test output, expressions and raw logs
are excluded. A failed preparation or runtime still fails the job, even when
there is no report or timing CSV to upload. Reports are execution output outside
the Nix store.
Nextest reservations continue to protect shared
generated-state folders and large evaluator allocations. Four shards permit
separate workers to run long cases concurrently; they do not remove these
protections within a worker. The full and slow profiles report a slow test
at 60 minutes and terminate it at 120 minutes by default, with a 30-second
grace period. The four-route massless soft-forest fixture keeps its
separate deadline. Partitioning by hash is deterministic but does not
guarantee an optimal balance of measured durations.

The Spenso group also runs `spynso3` unit and integration tests for typed tensor
APIs and shared Symbolica expressions. Spynso's embedded `typst/*.typ` files are
production inputs to its package and dependent builds. Its display integration
test mocks Typst and checks the missing-optional-renderer behavior.

Consumers overlay ordered dependency archives directly before Cargo runs,
avoiding separately compressed intermediate merges. Consumers that overlay
multiple archives publish self-contained compressed outputs. Compiler query
caches are enabled for compatible seeded builds and compiler-state production.
Cargo runtime launchers disable incremental compilation. The documentation
producer and launchers install the same generated WASM with preserved store
timestamps. The producer refreshes the synthetic dependency in the lockfile
and rebuilds the `gammaloop-api` and `clinnet` units that embed those bytes.
Cargo can rebuild these units when absolute asset paths recorded in the
producer's dep-info are missing from the runtime's staged checkout.
Recursive inheritance,
writable extraction, Cargo fingerprints and epoch-1 timestamps must survive
changes to archive handling. Stable publication outputs depend on the artifacts,
not the commit. Runners retain the archives and runtime inputs needed to execute
their selected tests. The local upload command selects static checks, runtime
runners and compiled producers; runtime results are not cacheable Nix checks.
Building or substituting these outputs is preparation only. NixCI `test` jobs
run with `in-repo = false` and `skip-if-already-passed = true`, so NixCI skips
unchanged runner derivations that already passed and executes only suites whose
inputs changed. Test groups are scheduled and reported independently.

The local upload command keeps all selected outputs rooted through temporary
result links until cache publication finishes. The command removes those links
on exit. This prevents concurrent garbage collection from deleting a realized
producer between the build and upload stages.

Synchronous dependency discovery incorporates Syd's PR \#104 suggestion while
retaining the explicit graph. Local uploads adapt \#105 through the Just command;
entering a shell installs no global upload hook.

== Performance measurements

=== Gammabench performance tracker

Open #link("https://alphal00p.github.io/gammabench/ci-history/")[Benchmarks]
in the site navigation to follow workloads across main-branch runs. Switch
between generation time in seconds and the paired change relative to the
baseline measured on the same runner. Select a run to inspect its case results
and the discovery or confirmation measurements behind them.

For a proposed change, use the exact-run link in its Actions summary or open
the #link("https://alphal00p.github.io/gammabench/previews/")[PR previews].

=== Marimo notebook cells

The *Example notebook cell timings* job runs the Marimo apps in `examples/`
and each crate's `examples/` directory. It builds a native Python runtime for
each revision, then runs whole notebooks in fresh processes on the same host.
Each enabled cell has its own elapsed wall time. An exception or an enabled
cell that never finishes fails collection. Environment builds, kernel startup
and browser painting fall outside the cell timer. For the streaming layout
example, the cell timer ends when it starts the background animation.

The runner alternates baseline and candidate for five pairs. A slowdown must
exceed *both 20% and 150 ms* and meet the paired gate's `v2` directional noise and agreement
checks. A suspected regression or noisy measurement triggers five independent
confirmation pairs for that notebook. A regression must reproduce in both
batches. When one batch passes and the other is noisy, the combined ten-pair samples
must also pass (with `sqrt(5 / n)` margin scaling). Confirmed regressions and unresolved comparisons block readiness.
Cells without a counterpart are listed as added or removed. A baseline that
predates the combined native notebook host gets an explicit baseline-unavailable
result after the candidate examples have executed successfully.

The numerical CFF/LTD notebook times construction of the native OneLOop C0
expression evaluator in a fresh interpreter. Its setup cell has a one-second
median wall-time budget. The previous combined cell took at most 0.83 seconds
in 35 hosted baseline observations on `cd79757a`. The runner checks the budget
even when the setup cell first appears. A breach needs independent confirmation.
The reference cell then evaluates the current kinematics with the prepared
evaluator and uses the usual paired thresholds. When the baseline still has
the combined C0 cell, the runner also executes the split notebook with the
baseline interpreter for the warm comparison. The other cells keep their
original baseline measurements. Native timing requires the reference to be
available.

For `examples/notebooks/feynkit/05_four_loop_numerator_marimo.py`, the
collector runs diagram generation once and replays the cells downstream of
`topology_choice` across a fixed, generator-order-independent set of 15
four-loop diagrams covering six exact `(internal particle content, symmetry
factor, vertex interaction counts)` equivalence classes (pure three-gluon,
mixed three- and four-gluon, quark-loop, ghost-loop, and mixed quark+ghost+4g
topologies), accumulating each downstream cell's wall time across all 15
graphs. Recording the canonical class descriptors in `settings` keeps baseline
and candidate comparisons invariant to diagram emission order and prevents
single-graph index-0 shifts from creating spurious regressions.

The job summary names affected cells; its `notebook-cells-` artifact retains
the individual timings, source identities, interaction settings and verdicts.
To run one comparison locally, use the same pinned gammabench framework and
native interpreters as `.github/workflows/notebook-performance.yml`:

```bash
python3 .github/scripts/notebook_cell_gate.py \
  --baseline-root "$base" --baseline-python "$base_python" \
  --candidate-root "$head" --candidate-python "$head_python" \
  --notebook examples/notebooks/feynkit/05_four_loop_numerator_marimo.py \
  --output notebook-cells.json
```

=== Measurement procedure

GammaLoop's adapter in `.github/scripts/run_performance.py` prepares one suite per
manifest case and delegates paired execution, numerical qualification, regression
screening and sealed evidence to the commit-pinned gammabench framework.
The fixture manifest and native measurement semantics remain in this repository.
`benchmarks/performance/gammabench.rev` pins the framework by complete commit.
Every performance-based change must add a representative case to `suite.toml` and the
corresponding benchmark in gammabench; see
#link("../../CONTRIBUTING.typ#performance-benchmarks")[the contributor requirement].

`.github/scripts/run_performance.py` compares two normal CLI packages on one
worker, outside cached Nix check derivations. Build each revision once; every
measurement generates a fresh state and uses that revision's own serialized
format. The baseline and candidate commits, fixture, point corpus and settings
are recorded by their hashes. Both revisions receive identical settings and
run with one worker. Scalar model and restriction files are imported from the
shared candidate repository and included in the workload hash. The SM cases
use the builtin `sm-default` name instead, so each binary loads its own
embedded model and a change to the SM JSON format cannot stop the baseline
from parsing it. Every result must still agree between revisions.

The Actions workflow authenticates NixCI downloads with the repository's
`NIXCI_NETRC` secret, containing only the `cache.nix-ci.com` machine entry.
It checks access before building, configures the Nix daemon to use that file,
and uploads both exact normal CLI closures after realization. Hestia remains
a read-only secondary cache. The temporary credential file has mode 0600 and
is removed on success or failure. Compiler products are cached; measurements
always run afresh.

The single manifest in `benchmarks/performance/suite.toml` defines twenty-five
revision comparisons. Twenty-two build CFF integrands: the physical workload,
twelve scalar route cases (three single-graph probes and one combined
three-graph scalar corpus across all three routes), two evaluator-layout cases,
two thermal cases, one tensor-reduction case, one threshold-subtracted cross
section with overlapping E-surfaces, one NNLO threshold case, one saved-state
case and one three-loop UV-forest case. The twenty-third generates and groups
diagrams only, and the twenty-fourth and twenty-fifth time `idenso` operations
that no CLI card reaches. A twenty-sixth fast comparison runs LTD and CFF on the
same candidate; the slow Arb comparison requires explicit selection. Scalar route
cases share their point corpus and settings. The runner renders `scalar.toml`
with each workload's graph (or combined multi-graph corpus DOT) and route
settings; the other cases use fixed cards. The exact rendered card and declared inputs,
including DOT graphs and shared model and restriction files, are hashed before
measurement. Both
revisions receive those same bytes.

#table(
  columns: (1fr, 1fr, 1fr),
  table.header([Input], [Coverage], [Routes]),
  [Physical gg → hhh GL15], [Threshold-subtracted amplitude], [One parametric route],
  [Scalar GL04, q₁²], [Quadratic Lorentz numerator], [All three LU routes],
  [Scalar GL16, q₇²], [A different quadratic topology], [All three LU routes],
  [Scalar GL02, (q₁⁰)⁴], [Quartic energy numerator], [All three LU routes],
  [Scalar 3-loop corpus (GL04, GL16, GL02)], [Combined three-graph integrand generation and summed evaluation], [All three LU routes],
  [Scalar GL16 evaluator probe], [Reachable aliases and selected function maps], [All four evaluator methods],
  [Two-loop gluon self-energy GL1], [Weighted local-UV guards and runtime arithmetic], [All four evaluator methods],
  [Thermal gluon self-energy GL1], [QCD numerators with thermal weights and nested local UV forests], [SingleParametric and SummedFunctionMap],
  [Thermal GL1 with tensor numerators], [Joint preparation of many color and Lorentz tensor families without prior algebra], [SingleParametric],
  [Two-loop γ\* → d d̄ top bubble], [Dirac, colour and Lorentz reduction in nested local and integrated UV terms], [SingleParametric],
  [NNLO e⁺e⁻ → tt̄h GL638], [Threshold-subtracted cross section with overlapping E-surfaces], [SingleParametric],
  [NNLO e⁺e⁻ → tt̄h GL297], [One large SM numerator shared by local and integrated UV terms and threshold counterterms], [SingleParametric],
  [Saved-state gluon self-energy GL1 (`sm-gl1-state-io`)], [Symbolica state export and import, CLI startup], [SingleParametric],
  [Three-loop ghost self-energy d2 and d9], [Generation of nested, overlapping three-loop QCD UV forests, including spinney power counting], [SingleParametric],
  [Electroweak diagram grouping], [Exact numerator grouping with symbolic electroweak parameters], [Diagrams only; no evaluator],
  [BMHV sums of settled summands], [Repeated tensor passes in `simplify_algebra` and `physical_projection`], [Native `idenso` producer],
  [Colour factors beside Dirac traces], [Colour-first scheduling of colour-zero and Fierz words beside four-dimensional traces; colour-invariant spectators of BMHV embedding distribution], [Native `idenso` producer],
)

The scalar routes are orientation-local 3D with the summed evaluator,
explicit-sum 3D and projected local 4D with the single parametric evaluator.
All use local and integrated UV counterterms together with threshold
subtraction. The small DOT inputs preserve the source graph's edge ownership,
LMB, phases and vertex factors. Only the selected edge receives the numerator
probe and its corresponding degree of divergence. Both revisions import the
same candidate-side graph bytes, included in the fixture fingerprint; UV
forests, counterterms and evaluators are generated afresh in every trial.
These fixtures exercise numerator and route differences without relying on
the exactly vanishing massless cuts of several Lorentz-quartic examples.

The two evaluator probes exercise complementary performance mechanisms.
GL16 includes local and integrated UV terms, with 174 orientations in each of
two evaluator stacks and substantial shared alias catalogs. GL1 retains nine
orientations with one fermion-edge sign fixed, plus local UV terms. Integrated
addbacks, soft counterterms, threshold subtraction and thermal settings are
disabled for GL1. Separate retained-source validation found repeated weighted
guards in GL1: shared regions reduced root guards from 93 to 21 and final
SingleParametric root inversions from 639 to 299. These diagnostic exports are
outside the measured path. Both probes build SingleParametric, Iterative,
SummedFunctionMap and Summed, then check all four at the same two fixed points.
They pin graph and LMB selectors and sum their retained orientations, with
stability rotations disabled.

The `gamma-star-ddbar-top-bubble` case gates symbolic tensor reduction. Its open
quark line, closed top loop and gluon exchange pass through idenso's Dirac,
colour and Lorentz simplification while local and integrated UV counterterms
are built, and that work dominates its generation time. The native Spenso
duration covers only evaluator-network construction, so whole-process
generation time is the relevant metric. The two-loop light-by-light graph GL16
reduces larger tensors, but one generation takes about 30 seconds and five
pairs would exceed the four-minute budget.

The additional `gl04-q1-squared-ltd-vs-cff-4d` case uses the same scalar card,
four points, local 4D UV counterterms and threshold subtraction. It generates
CFF and LTD separately with the same candidate executable, and selects each
representation explicitly at a single Double stability level. Every timed
sample must report exactly one successful two-probe attempt in that representation.
After each timed batch, displayed real and imaginary extrema are collected using
the same per-sample Jacobian normalization as the warmup. The LTD/CFF case rejects
invalid values or extrema outside the existing component-wise correctness
tolerance; this check adds no work to the measured interval.
Native residue-map sizes are recorded separately; physical cut and threshold
edge identities must match. This is a same-revision comparison, not a historical
LTD measurement on a baseline that does not support LTD. Its two rendered-card
hashes differ, while the shared physical settings, corpus, binary and commit
identities must agree. Both generation and warmed runtime use a 50% relative
ceiling, retaining the 0.5-second and one-microsecond absolute floors and the
same paired-noise and independent-confirmation rules. The other revision
comparisons keep their original policies.

Only this frozen GL04 q1² comparison has an imaginary-zero certificate. The
unique simple massless edge 1 is canceled by its numerator; both cuts carrying
threshold counterterms contain that edge. The surviving cut `[3,4]` has no
thresholds and a real scalar phase, preserved by the MUV/MSbar integrated UV
normalization and real sampling/flux factors. The producer checks frozen source,
model, card and corpus identities, saved phase-relevant defaults, and the actual
simple-cut/threshold catalogue. Each of the four imaginary remainders must
independently satisfy `abs(Im) ≤ sqrt(2⁻⁵²) E_cm³` at the fixed `E_cm = 1`, using
the existing dimensioned scalar zero policy. Real components retain the 10⁻⁹
relative check with no absolute allowance. Raw outputs and strict mismatch counts
remain recorded; timed extrema retain their strict per-point warmup comparison.

The thermal probe generates the same GL1 graph, without its orientation
pattern, in thermodynamic equilibrium at inverse temperature one and muB = 3,
with a fixed timelike external momentum. Its quark loop and triple-gluon vertex
supply QCD numerators with thermal weights. Vacuum subtraction is off: it
would remove the two-loop forest in which both overlapping one-loop
counterterms nest. Only local UV counterterms are built; integrated addbacks
more than triple its generation time, and building all four evaluators would
also exceed the case budget. It builds and checks SingleParametric and
SummedFunctionMap at two fixed points, with graph and LMB selectors pinned,
all orientations summed and stability rotations disabled. Three-loop QCD
vacuum graphs keep nested forests with vacuum subtraction, but each takes
minutes and over 1 GB to generate on one worker.

The second thermal probe repeats this case with `do_algebra = false`. Color and
Lorentz tensors then reach evaluator construction, which decides whether to
close or factor the shared numerator families. All families of this graph close
in joint bodies. The other GL1 cases simplify the algebra first, and
each GL15 or GL297 stack has a single family, so none of them measures this. The
GL1 orientation pattern keeps half of the orientations and only SingleParametric
is built, which holds five comparison pairs to about a minute.

The overlap-subspace threshold probe `gl638-overlap-subspace` evaluates the
four-loop forward-scattering graph GL638 of e⁺e⁻ → tt̄h at NNLO and 1 TeV. Its explicit
threshold directives assign one- and two-loop subspaces, which collect
E-surfaces of several cuts into three solve groups. At each of its four fixed
points the origin center is rejected in two groups. Each sample therefore
solves two Clarabel overlap problems, with five and seven surfaces, and
evaluates thirteen LU threshold counterterms. Canonical cut and overlap
preparation takes about 70% of the warmed runtime, and evaluators under 5%.
The first stability level is `Double` and no selectors are active, so the
guarded 256-bit canonical geometry applies. Fixed beam helicities, one retained
orientation and disabled UV subtraction keep generation near five seconds;
without UV counterterms the values are pointwise comparisons, not an integrable
cross section. Every search finds a common center in its first solve. The
gate therefore does not time the pair table, answer reuse or separation certificates,
which the captured fixtures in `tests/resources/graphs/ir_safe_thresholds`
cover in unit tests.

The NNLO probe `gl297-nnlo-thresholds` generates the four-loop
forward-scattering graph GL297 for e⁺e⁻ → tt̄h with the graph's explicit
threshold metadata, local and integrated UV counterterms and threshold
subtraction. Every Cutkosky cut and threshold counterterm builds its own
evaluator stack around the same large SM numerator, so this case measures whether those stacks reuse its contraction. The masses
are set before generation because generation decides which thresholds exist.
The orientation pattern keeps four orientations and sixteen stacks; the full
sum would exceed the case budget. Threshold counterterms contribute at both
fixed points. Only SingleParametric is built: the other evaluator methods are
covered by the smaller probes. This case has a six-minute budget,
so that a confirmation, which raises it to ten pairs, still fits on a noisy
hosted runner.

The `ew-diagram-grouping` case generates diagrams and groups them by exact
numerator comparison, without building integrands. Its first process is
three-loop $e^+ e^- -> t overline(t)$ through photon and Z exchange with two
closed quark loops, which takes most of the time. The second is the two-loop
photon self-energy with photon or Z exchange inside a quark loop of any flavor.
Model parameters stay symbolic and color is closed, so grouping uses the
parameter-point prescreen, planned contractions modulo a prime and exact scalar
ratios in the shared field. In a call-count check on the candidate that
introduced these paths, the prescreen refuted 66 of 138 tested pairs; the run
made 130 modular and 174 exact planned contractions and formed 174 exact
quotients. Graphs with open color bypass the prescreen, so amplitudes with
external gluons would not cover it.

After the timed process, the runner exports the groups from the saved state
with `save dot`. The record of each group holds its size, its master diagram
number (which must appear once with unit ratio), its summed factor,
the number, nonzero ratio and factor of every member diagram, and the edges of
the master diagram. Ratios and summed factors are kept as reduced fractions, never
as floating-point numbers. For each process the correctness vector holds the
number of groups, the number of members and the SHA-256 digest of the sorted
records as eight pairs $(1, w + 1)$ of 32-bit words $w$. These integers are exact
in double precision and both revisions must agree exactly. A changed ratio
therefore counts even if the summed factor stays the same, as does an exchange
of members between groups of equal size. The length is fixed, so a different
grouping counts as a correctness mismatch rather than malformed evidence.
Members are identified by their number in the generated diagram list. A change
that renumbers the diagrams or the vertices of a master is thus reported as a
mismatch and needs a review of the exported groups.

The export must contain exactly the declared `kind/process/integrand`
directories, with one complete graph per DOT file. Repeated statements, several
graphs in a file and a diagram that belongs to two groups are rejected, and so
is a factor or ratio that is not an explicit rational number. The workload is
small enough for a confirmation run to fit the four-minute budget.

The `sm-gl1-state-io` case generates GL1 with the builtin `sm-default` model,
one evaluator and no UV counterterms, then starts two more CLI processes on the
generated state, both with `--read-only-state -n`. The first runs
`save state -p` into fifty new folders; the second loads the state and quits
without saving. `state_save_seconds` and `state_load_seconds` are the Hyperfine
wall times of these complete processes. Both include CLI startup, and the save
metric includes the one load that must precede it. The commands exist on every
baseline CLI, and each revision reads only states it wrote itself.

Every save calls `fsync` on each file and folder it writes. On the shared disk of
a hosted runner those waits took between a sixth and three quarters of the save
process and varied enough to leave unchanged code inconclusive. On Linux the
runner therefore saves into a temporary folder on the `tmpfs` at `/dev/shm`. The
process still serializes the state and makes the same `write`, `rename` and
`fsync` calls, but never waits for a device. `state_save_seconds` thus measures
serialization and system calls, not disk throughput.

All fifty saved states exist at the same time. Together they take about 24 MiB
in 750 files, far more than their Symbolica archives alone. Before the paired
comparison starts, the runner checks that `/dev/shm` is a writable `tmpfs` with
ample room: for fifty saves, 150 MiB and 2048 inodes available to an unprivileged
user. It then creates one temporary folder there and passes it to every trial of
both revisions, so the two sides never save to different storage. If the check
fails, as on macOS, or the folder cannot be created, both revisions save next to
the generated state. The scope of `state_save_seconds` names the selected storage,
which keeps times from `tmpfs` and from disk in separate histories.

The trials run one after another and save directly into that folder; none creates
a folder of its own on `tmpfs`. After both timed processes of a trial have
finished, the adapter checks every copy, copies the last one next to the generated
state and empties the folder, also after a failure. Each trial first removes
whatever a killed predecessor left there, so at most one trial's saves occupy
`tmpfs`. The parent reads the device and inode of its folder once, right after
creating it, and passes them to both adapters. Before each cleanup pass the runner
opens the folder without following links and verifies its name prefix, owner,
device and inode. It then removes the contents through that open directory
descriptor, so replacing the path during a pass cannot redirect the removals.

The parent runner removes the folder after the comparison, even if an adapter was
killed for exceeding its budget. This cleanup is best effort: if a removal fails,
the runner prints a warning to standard error and keeps the sealed capture valid.
Files can stay behind if the parent runner itself is killed, if `/dev/shm` denies
their removal, or if the folder is renamed or replaced before a cleanup. In the
last case the runner warns and leaves a replacement untouched; a trial whose
folder was replaced is rejected.

The Symbolica archive in this state is about 44 kB, but an unbuffered export
writes it in over ten thousand calls of a few bytes. On a hosted runner they add
about 3.5 milliseconds to a save of about 15. Fifty saves lift that cost to
roughly 0.17 seconds, above the 0.1-second floor that twenty saves would not
reach, so losing the export buffer blocks the gate. The import happens once per
process and its ten thousand unbuffered reads take only about five milliseconds.
The load metric therefore detects larger load or startup regressions, not the
loss of the import buffer alone. The state is also too small to measure the
effect of transparent huge pages on large runs; the peak RAM limit only guards
against a gross increase.

A state without a manifest or with an empty Symbolica archive is rejected,
because the CLI would otherwise start from a blank state and exit successfully.
The warmed runtime is measured on the last saved copy, so its correctness check
covers a complete export, import, export and import.

Generation uses Hyperfine 2.0.0 to measure the complete import, generation and state-save CLI process. Its raw export is retained and verified against the numeric metric, as are the save and load exports of the saved-state case; this scope supersedes the earlier Python-controller clock.
Except for `ew-diagram-grouping`, graph enumeration is outside this timing
because every workload imports a fixed DOT input. GL15 retains the original
top-pentagon topology, projector, loop basis and numerical corpus independently
of generator numbering. Its import and integrand construction are still measured
on both revisions.
The companion `benchmarks/performance/gg-hhh-topology.toml` card supports a
separate local topology-generation comparison. It enumerates the complete
ungrouped gg → hhh process with the same explicit projector. Compare fresh CLI
processes in five alternating baseline/candidate pairs, and verify the exported
particle/vertex topology multiset with fixed external labels and overall factors
outside the timed process. This diagnostic is separate from the twenty-six-case
CI gate (twenty-two CFF revision comparisons plus the grouping, two `idenso` and
LTD/CFF comparisons) and does not certify symbolic numerator equivalence by
topology alone.
Numeric metadata retains the native per-graph total and the Spenso, Symbolica
and compilation durations from `generation_summary.json`. The native total
excludes CLI initialization, import and state saving. Evaluator-layout,
thermal and NNLO probe cases also gate each evaluator's construction duration
from the existing structured milestones, summed across the graph's complete
evaluator stacks. Missing, duplicate or unfinished stages invalidate the
measurement.
Whole-generation peak RAM is
gated separately from Hyperfine's exact kernel `memory_peak_resident` export;
it is not attributed to individual evaluator modes, while the CLI's polled
`generation_summary.json` sample is retained only as auxiliary metadata.
Runtime measures the existing `bench` command at four distinct fixed points
for the original cases and the overlap-subspace threshold probe, and two points
for each evaluator, thermal, tensor, NNLO, saved-state or UV-forest probe,
with caching disabled and evaluator compilation disabled. Each point is
repeated within its own warmed benchmark. GL15 fixes one helicity/external
configuration and selects one orientation and LMB channel, with stability
rotations disabled. Scalar route cases retain the correctness tests' rotation settings
and sum all orientations and LMB channels at nine-dimensional points.
`bench` disables event generation for its timed batches; selectors and
observables are absent. It resolves the model and warms up the integrand once
before its warmup samples, so neither the calibration nor any timed batch
includes that preparation. This measures fixed-point integrand evaluation rather
than a batch of changing integration points. Large scalar numerators,
compiled evaluators and loads from a cold page cache remain outside this fast gate.
The extended scalar correctness suite supplies timing telemetry for the
long Lorentz-quartic cases, including GL16 q₇⁴, on main.
The requested benchmark duration per point is five seconds for GL15, two
seconds for the scalar route cases, 0.75 seconds per evaluator for GL16,
thermal GL1, GL638, saved-state GL1 and the three-loop ghost UV case
(`ghg-3l-uv`, two points), and one second per evaluator for GL1, the top bubble
and GL297. Shorter runs let runner
timing noise alone make unchanged warm runtimes inconclusive, while a
comparison with confirmation must still fit its case budget. Every point uses ten warmup samples and ten timed batches. The CLI
calibrates sample counts from its warmup, so the actual warmed loop can be
shorter than that target. Each revision generates its state once per trial,
regardless of the number of methods.

Measurement schema 2 records a separate numeric output vector and runtime
metric for every requested evaluator method. Each method must match its own
revision's reference evaluator and the baseline reference at every corpus point.
This also rejects a method-specific incorrect result shared by both revisions.
The runner generates one fresh state per revision and trial, then switches
evaluator methods in one read-only benchmark session. Timings are never
averaged across evaluator methods.

Five baseline/candidate pairs alternate execution order. A suspected regression
requires another five pairs starting in the opposite order. Generation must
increase by more than 20% and 0.5 seconds; each evaluator's construction by
more than 20% and 0.1 seconds; the state save process by more than 15%
and the state load process by more than 20%, both with a 0.1-second floor; each warmed runtime by more than 15% and one
microsecond per sample; peak RAM by more than 20% and 64 MiB. At least four
pairs must be slower, and the effect must exceed three times the robust paired noise estimate.
Noise can make a comparison inconclusive only when the paired absolute delta
plus its noise margin also exceeds the absolute budget. Large relative noise
on a tiny operation does not by itself block the gate.
This is a noise-screening policy, not a statistical confidence interval.
Every physical result must be finite, nonzero and agree between the paired
revisions or representations.
Scalar results use relative tolerance 10⁻⁹ with no absolute allowance, because
an absolute floor suitable for GL15 could mask changes to their smaller values.
Each topology/route comparison, including any confirmation run, has a
four-minute budget, except the NNLO probe with six minutes. The collection can take longer than four minutes.
Building the two CLI binaries is outside that budget. Exceeding it yields
an inconclusive failure rather than a claimed performance regression.

The `idenso` family covers operations that the CLI does not expose, such as the
BMHV scheme. `idenso_sample.nix` compiles the one source `idenso_sample.rs` as
an example of each revision's normal `idenso` crate, using only its public API
and existing dependencies. The producer takes a case name from its table. For
each operation it runs one untimed warmup, then times the reduction of a freshly
admitted tensor in every iteration. The manifest declares the `iterations`; the
runner passes that count to the producer and rejects a report with any other
warmup or iteration count. Admission is recorded separately, and
canonicalization stays outside the clock. Every iteration must reproduce the
warmup's canonical expression, string, slots and term count. The gate compares
the SHA-256 of the canonical string as eight 32-bit words, the term and slot
counts, and the SHA-256 of the ordered slots as eight more words, without any
tolerance. A reordered tensor interface therefore fails even when the expression
is unchanged. Hex digests and slot names stay in the private report. The Nix
build runs only the producer's license-free tests; it also installs
`idenso_sample_tests`, whose licensed workload tests the invoking user runs
before measuring. Each operation's mean may not increase by more than 15% and
one millisecond, under the same pairing, noise and confirmation rules.

To add a case, extend `Case::ALL` and add a workload with `family = "idenso"`. A
case that times other operations declares its own `required_metrics`, named
`<operation>_seconds_per_sample`, and may override `iterations`. The operations
must exist in the baseline's public API. To run one case locally, without a CLI
build:

```sh
for side in baseline candidate; do
  # $baseline and $candidate are complete commits of the repository in $PWD.
  nix build --impure --file benchmarks/performance/idenso_sample.nix \
    --argstr revisionRoot "$PWD" --argstr revision "${!side}" \
    --out-link "/tmp/idenso-$side"
  "/tmp/idenso-$side/bin/idenso_sample_tests" --test-threads 1
done
python3 .github/scripts/run_performance.py \
  --case bmhv-settled-summands --input-root "$PWD" \
  --baseline-commit "$baseline" --candidate-commit "$candidate" \
  --baseline-idenso-producer /tmp/idenso-baseline/bin/idenso_sample \
  --candidate-idenso-producer /tmp/idenso-candidate/bin/idenso_sample \
  --work-dir /fresh/private/idenso --output-dir /fresh/public/idenso
```

The explicit `paper-massless-soft-cff4d-arb` case uses the existing paper B.1
massless soft-counterterm graph and its complete CFF/from4D sum. It retains
the original IR prescriptions, external momenta and masses; that fixture
disables integrated UV and threshold counterterms. The stored binary64
momentum bits come from the original full-subset UV-profile ray with seed
1342 and scale 10¹². Complete signed edge routing certifies each revision's
positive-unit permutation into the canonical physical loop-edge basis.
Catalogue ordering, internal tree serialization and historical timing values
are not part of this certificate.

Numerator inlining is explicitly enabled, matching the production default.
The benchmark sets `store_atom = false` to avoid retaining symbolic expressions
that are unnecessary for numerical evaluation.

This slow gate generates one fresh state per revision, then runs five AB/BA
runtime pairs through the same shared `precise_sample.rs` producer, compiled
independently against each revision's normal API through its existing Crane
crate-build owner. Each trial starts a fresh process, resolves the integrand's
model, calls public runtime warmup, performs one numerical warmup and measures
one forced 1000-bit Arb call with point caching disabled. Both calls must have
one stable Arb attempt with the original two probes. The gate checks both native
`evaluator_evaluation_time` and the complete warmed physical call, so moving work
outside the evaluator timer cannot hide a regression. State loading and model
warmup are recorded separately. Generation is a single preparation observation,
not a paired generation verdict. The twenty-two CFF revision cases' generation policy is
unchanged. A declared two-hour budget includes preparation and any independent
timing confirmation. The same 15% plus one-microsecond runtime policy applies.

The slow gate preserves both native decimal components and the strict 10⁻⁵
relative comparison as diagnostic evidence. The fixture-specific source predicate
certifies only the real component as analytically zero;
when both producers pass that predicate, each real remainder must independently
satisfy `abs(Re) ≤ sqrt(2⁻⁹⁹⁹) E_cm⁻⁷`, following the existing dimensioned scalar
zero policy. The imaginary comparison retains the original relative tolerance
with no absolute allowance. No binary64 conversion or other component's scale
enters these comparisons. Raw strict mismatch counts remain in the report.
A numerical mismatch remains a failure while timing measurements and required
confirmation continue; a timeout remains incomplete evidence. Only this precise
case sets `confirm_on_correctness_failure = true`; the fast cases retain the
framework's default confirmation behavior.

These two certified-zero cases use gammabench's explicit `certified_zero`
contract: a certificate with an `id` and `sha256`, and component-specific
`index` and `absolute_bound` entries. Each adapter result must carry the exact
declared certificate. GammaLoop's `GLFixture` owns the physical proof and
dimensioned bounds; the framework verifies certificate identity and applies
only the declared component allowances. It retains raw values and strict
mismatch diagnostics alongside the qualified result. The slow case selects
`correctness_format = "decimal"` so this comparison never rounds through
binary64, and `budget_class = "slow"` for its 7200-second deadline. The NNLO
probe also selects this class, because gammabench limits the default class to
240 seconds, but keeps its 360-second budget and the fast confirmation behavior.
Other fast CLI cases retain the 240-second default. Each precise role prepares its state once inside
its first trial, sharing that deadline with all paired samples and any
confirmation. This preparation is not a paired generation metric.

Use an adequately provisioned host such as `itphlies`: exact-main generation
has exceeded 21 GB, whereas the
#link("https://docs.github.com/en/actions/reference/runners/github-hosted-runners")[standard hosted Ubuntu runner]
provides 16 GB.
The existing Actions job explicitly selects `--lane fast`; it does not claim
coverage of the slow gate. No larger paid or self-hosted runner is configured
by this change. To run the slow gate locally, build the normal CLI packages and
the two shared precise producers at the actual baseline and candidate commits:

```sh
ulimit -s 65536
export RUST_MIN_STACK=67108864
nix build --impure --file benchmarks/performance/precise_sample.nix \
  --argstr revisionRoot /path/to/baseline --argstr revision "$BASELINE" \
  --out-link /tmp/precise-baseline
nix build --impure --file benchmarks/performance/precise_sample.nix \
  --argstr revisionRoot /path/to/candidate --argstr revision "$CANDIDATE" \
  --out-link /tmp/precise-candidate
python3 .github/scripts/run_performance.py \
  --case paper-massless-soft-cff4d-arb --input-root "$PWD" \
  --baseline-commit "$BASELINE" --candidate-commit "$CANDIDATE" \
  --baseline-binary "$BASELINE_CLI" --candidate-binary "$CANDIDATE_CLI" \
  --baseline-precise-producer /tmp/precise-baseline/bin/precise_sample \
  --candidate-precise-producer /tmp/precise-candidate/bin/precise_sample \
  --work-dir /fresh/private/paper-arb --output-dir /fresh/public/paper-arb
```

Both producers receive identical source and fixture bytes. The manifest hashes
the physical certificate, graph, model, prescriptions and producer source;
measurement metadata also records the actual executable hashes. Run with the
usual licensed environment and memory watchdog. `--lane all` includes this
slow case together with the twenty-six fast comparisons.

The comparator exits zero for a clean comparison, one for a confirmed
regression or changed result, and two for invalid, incomplete or inconclusive
measurements. The public output directory contains revision/workload
fingerprints, numeric measurements and the comparison report. Generated states
and raw process logs stay in the private work directory.

Uploading these measurements does not enforce a performance budget. A merge
gate must run the harness freshly and require its zero exit status. The existing
required `NixCI readiness` check aggregates the performance job together with
configuration validation. A planned measurement must succeed; failed,
cancelled or unexpectedly skipped measurements fail the aggregate.

Automatic paired benchmarks run for non-draft, same-repository PRs marked
`final-review` when the pinned candidate/base diff changes Rust code, model
or calculation inputs, dependencies, build settings or the benchmark itself.
Documentation-only and integration-test-body changes skip the measurement.
The gates use the same unit-test source boundaries as Nix, recorded in
`nix/own-test-sources.toml`.
Merge-group commits apply the same relevance test using the queue's head/base
SHAs. PR and merge-group CLI comparisons can record an explicit skip artifact
when the CLI store outputs, the `crate-idenso` store outputs and the benchmark
inputs all match. The separate `Performance main` workflow records fresh CLI and
notebook measurements against the previous main SHA for every main push. Its
publisher requires sealed benchmark evidence. PR and merge-group notebook comparisons skip when the
runtime derivations and notebook inputs match. Ordinary feature-branch pushes
do not trigger this workflow. Manual benchmark dispatch remains available.

A relevant new commit while `final-review` remains set must rerun the gate.
Returning to development means removing that label; PR-number concurrency
cancels superseded work. Compiled CLI packages are reused from Nix caches. When a comparison runs,
the benchmark measures fresh states. All twenty-six fast cases run sequentially on
one worker in a single runner invocation and pinned runtime shell, to avoid timing
interference and reuse the two CLI packages and two `idenso` producers built once
before measurement.
The runner gives each case separate work and output subdirectories. Every case
must pass; a failing case does not prevent the remaining cases from recording
their own reports. The performance manifest and cards are excluded from the
drawing WASM source, which the CLI embeds, so changing a benchmark does not
invalidate that compiled dependency. Runtime tools come from the pinned Nixpkgs
input without building the full development shell.
The signed license is scoped to the measurement step, and uploads contain
only numeric evidence and revision/workload metadata.

=== Sealed results and premerge previews

Each case retains discovery and any confirmation as separate immutable snapshots.
The five-pair confirmation begins in the opposite order and shares the original
case budget: 360 seconds for the NNLO probe, 240 seconds for the other fast CLI
cases and 120 seconds for each native `idenso` case. Numeric evidence includes
the complete source commits, fixture hashes, output vectors and native metrics.
CLI cases also retain their Nix package identities and Hyperfine exports. The
`idenso` cases have neither: their producers report native JSON, from which only
the validated numbers are kept. Private states and logs are never part of the
upload.

`Publish performance results` runs from the default branch after the measurement
workflow completes. It verifies the source run, PR identity and artifact before
using `GAMMABENCH_PUBLISH_TOKEN`, a fine-grained token restricted to gammabench
Contents read/write. Candidate code is not executed in that publisher.
Main captures append to gammabench main; PR captures append to its separate
`pr-results` branch. One Pages deployment serves both histories.
Each PR has a stable landing page and permanent links for each measured SHA,
run and attempt. PR evidence never becomes a main-history point on merge.

Failed and inconclusive measurements are published too. Publication errors are
separate from the numerical gate. To retry publication without rerunning the
benchmark, manually dispatch `Publish performance results` with the original
Actions run ID and attempt while its 14-day artifact is available. Identical
redeliveries are no-ops; conflicting evidence is rejected. Results committed to
gammabench have no automatic expiration.

== Final-review readiness

`nix-ci.nix` is self-contained. Its top-level `enable` boolean is manually
controlled; `just ci-update` reads and preserves that value while regenerating
all other fields. The graph check still compares the complete generated file,
so either boolean is valid locally but missing/nonboolean values and scheduling
drift fail. `dependency-discovery.enable` remains independent. Disabling remote
NixCI does not disable local checks or cache uploads.

The NixCI readiness workflow first evaluates the PR head configuration.
Its `NixCI readiness` check requires a non-draft PR with `final-review`
and top-level `enable = true`. Draft and unlabeled PRs fail this merge gate while
remaining usable for development and feedback. Main pushes and merge-group
commits require enabled configuration without a label condition.

The full GitHub Actions build workflows run automatically on pushes to `main`,
not on PRs, merge groups, or feature-branch pushes. This includes Nix, Continuous integration,
Documentation Pages, Linnet Python WebAssembly, and Typst package mirroring.
Existing manual dispatch, scheduled maintenance/acceptance checks, and release-tag
publishing remain available. The readiness workflow retains PR and merge-group
triggers and invokes the scoped performance job described above. The
`final-review` label gates readiness and PR performance measurements, not the
full build workflows or NixCI itself; labels
do not alter committed NixCI configuration or cancel already-running NixCI jobs.

Agents disable NixCI during implementation unless instructed otherwise. Before
final review, enable it, validate/upload the final code, push, and then apply the
label. Returning to development means removing the label and committing
`enable = false`. Keep `main` enabled. See
#link("../../CONTRIBUTING.typ#ci-readiness")[the contributor workflow].

For rollout, create the `final-review` label first. After the readiness workflow
is merged and its successful check is registered, add `NixCI readiness`, bound
to GitHub Actions, to the existing `PRs must pass` ruleset. Preserve the required
`NixCI` suite status from NixCI and all unrelated
rules. The readiness check supplements successful tests; it does not replace them.

Prefer an available completion notification over keeping an agent polling CI.
Retain the commit/run identity and logs, yield after dispatch, and verify the
result when notified. Local validation and uploads must finish successfully
before pushing. Notification support depends on the execution environment;
this repository does not install a CI-to-agent wake-up service. See
#link("../../CONTRIBUTING.typ#ci-completion")[the completion workflow].

== Branch maintenance

After rebasing an active branch onto the CI changes, preserve its test groups and
source filters, run `just ci-update`, and commit `nix/ci-workspace-graph.json`
and `nix-ci.nix`. There is no separate development test metadata file. FeynKit
needs its eighth group, nine extracted crates, embedded fixtures, optional Python
dependencies, boundary checks and Python stub checks. Its extracted libraries
must remain independent of GammaLoop and its private workspace-hack dependency.
The shared FeynKit branch was not changed by the experiments.

The `ci-cache-base` input pins a compatible compiler-state seed. Keep that commit
reachable in published history. Refresh deliberately after a green revision with
`just ci-cache-base FULL_COMMIT_SHA`; rebasing or cleaning history alone is not a
reason to invalidate it. See the #link("nix-crane-cache-reuse.typ")[cache-reuse audit]
for earlier investigation and implementation details.

The optional `ci-compiler-state` package collects compiler state for a compatible
baseline; neither ordinary local uploads nor the compact GitHub producer job
select it. Publish that baseline once after its revision is publishable, then
pin it with `just ci-cache-base FULL_COMMIT_SHA`. Do not publish every commit's
compiler state as part of the ordinary upload cycle.

== Measured results

These measurements describe earlier implementations and revisions, not validation
of the current FeynKit Nix port. The historical warm implementation could reuse
cached test-result checks. Current runners always execute licensed tests; their
runtime cost and correctness require fresh evidence for the candidate revision.

The Cargo dependency cleanup was compared locally with `246c03693` on Rust
1.98.1, using eight jobs, `ci-optim`, no incremental compilation, and the same 631
selected tests from the Linnet and Spenso groups (658 listed, identical filters).

#table(
  columns: (1fr, 1fr, 1fr),
  table.header([Local Cargo workflow], [Before], [After]),
  [Empty-target test build and execution], [6m52s], [6m13s],
  [Empty-target check followed by tests], [10m31s], [7m12s],
)

These are single pairs on a shared host with vendored dependencies available,
not full-suite or remote measurements. Direct test CPU time fell 4.4%; most of
the larger combined gain comes from checking. Both unchanged retries compiled
nothing. Nix archive inventories matched all 631 tests; the selected Nix suite
passed 1,633 runtime tests (including five Python cases), 43 doctests and static
checks. FeynKit graph evaluation preserved its groups and extracted-crate cache
boundaries; its runtime suite was not rerun for this cleanup.

The final warm comparison used the same main application layout:
#link("https://nix-ci.com/gh:alphal00p:gammaloop/codex%2Fci-clan-cache-fixed-validation/f1ed70f585d293ecb851cf39f28821a69b33ac05")[baseline]
and #link("https://nix-ci.com/gh:alphal00p:gammaloop/codex%2Fci-lazy-check-runners/dd6ba768692302ca4855727110c4d8422b0979f9")[candidate].

#table(
  columns: (1fr, 1fr, 1fr),
  table.header([Warm NixCI measurement], [Before], [After]),
  [Required checks], [8m26s], [3m46s],
  [Whole suite], [8m37s], [4m05s],
  [Observed worker minutes], [6.98], [3.96],
  [Logged artifact restores], [1.31 GiB], [8,160 bytes],
  [Final success after required checks], [11s], [19s],
  [Cached build jobs], [53/53], [53/53],
)

All eight test jobs passed without compilation or executed test summaries. Their
truncated output paths prevent the generic reporter from proving result reuse
for every job. This is one warm pair; waiting conditions also differed. Reported
artifact sizes exclude other traffic, including 13.4 MiB shown by one inner Nix
command. Worker minutes are observed log spans, not billed time or CHF.

Two unresolved observations accompany this pair: 46 previously readable unchanged
cache roots returned HTTP 404 before republishing, and the doctest appeared started
with empty logs before a 78-second gap in observed worker activity ended. Their
causes are unknown. No abandoned workers, repeated builds, replaced logs or
transfer errors were observed in the completed pair.

Earlier local comparisons measured different scopes:

#table(
  columns: (1fr, 1fr, 1fr),
  table.header([Controlled local runtime comparison], [Before / Cargo], [After / Nix]),
  [Main source edit, including evaluation/setup], [10m12s], [4m53s],
  [FeynKit source edit, including evaluation/setup], [9m58s], [5m00s],
  [Main project-cold build and tests: Cargo versus Nix], [21m46s], [28m48s],
)

These include Python preparation and all runtime groups, but exclude Clippy and
doctests. Each comparison matches application code within its own layout; it does
not measure the crate split itself. The cold pair used identical toolchains and
eight CPUs, an empty Cargo target and a disposable Nix store without project
outputs. External toolchains, native libraries and crate sources were available;
remote builders, downloads and uploads were disabled. Nix still took 32.3% longer.

The complete local correctness runs passed 1,633 tests/43 doctests on main and
1,834 tests/62 doctests on FeynKit, with matching inventories, filters and existing
skips, including five Python cases per layout. FeynKit's boundary checks passed;
its Python-stub workflow was preserved but stub generation was not rerun. A
pre-existing probe expecting a `feynkit-py` edit to affect only that crate failed:
its API consumer also depends on it. That assertion was not changed. An unchanged
retry passed two intermittent main state-file failures; that failed attempt is
excluded from successful timings. The final runner fix separately passed eight
cached checks without compiler artifacts/downloads, a real five-test Clinnet cache
miss, and a missing-license failure. Consolidation preserved all 63 compared Nix
output identities and all 11 required local checks; those checks reused results.

Detailed evidence remains in these file histories, ending at the pre-cleanup
commit `0cc8cd2`:
#link("https://github.com/alphal00p/gammaloop/commits/0cc8cd2bb42a2e5d1bebe468df347d1d5420d897/docs/ci-final-warm-comparison.json")[final warm data history],
#link("https://github.com/alphal00p/gammaloop/commits/0cc8cd2bb42a2e5d1bebe468df347d1d5420d897/docs/ci-artifact-preparation-results.json")[local artifact and coverage history],
#link("https://github.com/alphal00p/gammaloop/commits/0cc8cd2bb42a2e5d1bebe468df347d1d5420d897/docs/ci-cold-cargo-comparison.json")[cold commands and results history], and
#link("https://github.com/alphal00p/gammaloop/commits/0cc8cd2bb42a2e5d1bebe468df347d1d5420d897/docs")[experiment history].
This keeps generated reports and experiment diaries out of the maintained source tree.

== Collecting another comparison

Run `just ci-report MANIFEST OUTPUT_DIR`. It selects pinned Node and uses an
authenticated `gh` for GitHub. The reporter only reads existing runs; it never
launches, retries or cancels jobs. Put generated output outside the source tree.
A minimal manifest for reading an existing suite is:

```json
{
  "repository": "alphal00p/gammaloop",
  "runs": [{
    "layout": "main",
    "variant": "candidate",
    "scenario": "warm",
    "sha": "dd6ba768692302ca4855727110c4d8422b0979f9",
    "suiteUrl": "https://nix-ci.com/gh:alphal00p:gammaloop/codex%2Fci-lazy-check-runners/dd6ba768692302ca4855727110c4d8422b0979f9"
  }]
}
```

Add a `baseline` entry with matching `layout`, `scenario` and optional `pair`
(default `"1"`) for paired percentages. Use a new pair label for repeats. Each
entry requires a full SHA and exact commit-level suite URL. Duplicate suites and
ambiguous pairs are rejected. Optional `actionRunIds` limits workflows; otherwise
all Actions runs for the SHA and every attempt are retained.

For controlled comparisons, supply the same explicit `requiredAttributes` in both
entries: every test group, doctest, Clippy, formatting and graph check. Otherwise
the default is all observed test jobs plus the three static checks. A runner's
build alone does not satisfy its required test phase. Missing groups, incomplete
logs, failed suites or ambiguous clocks prevent accepted paired percentages.
Coverage equivalence is never inferred: compare inventories, filters, features,
Python behavior, license settings and static-check results separately.

The output contains `report.md`, `report.json`, CSV tables for suites, jobs,
Actions, transfers, compilations, repeated derivations, incidents and pairs, plus
`raw/N/` evidence and the input manifest. Use a fresh directory for each snapshot;
existing files are overwritten. New raw files are owner-readable/writable; review
them before sharing. Exit status is 0 for complete evidence, 2 for a partial report,
and 1 for invalid invocation or manifest.

Metric interpretation:

- Required latency ends at the last intended check; whole-suite latency ends at
  the last completed job. Final-success tail is reported separately. Recorded
  `submittedAt`/`submissionCompletedAt` push bounds can additionally measure elapsed
  time from submission; commit author dates are not submission clocks.
- Worker minutes sum observed worker spans. Check duration and pre/post-worker
  gaps stay separate; a pre-worker gap does not prove queue time.
- Only completed transfer messages supply sizes/times. Intervals are unioned per
  worker before summing, because downloads and uploads can overlap. Content sizes
  are not wire bytes; timers may include decompression, import and locking.
- `Compiling`, `Checking` and Cargo command durations remain separate by context.
  Repeated crate names can mean different features or profiles. Only the same
  full derivation path built under different job URLs establishes repeated Nix work.
- Historical test execution is classified as `executed`, `reused` or `unknown`.
  Fetching a runner wrapper proves neither execution nor test-result reuse;
  current licensed runners must provide fresh execution evidence. Nextest
  `failed` includes `timedOut`;
  do not add those counters together.

To replay without network calls, add `offline` to an entry, with `suite`, `checks`,
`jobs` and `actions` paths pointing at a saved `raw/N/` snapshot's corresponding
JSON files. Paths resolve relative to the manifest; log paths in `jobs.json`
resolve relative to that index. The reporter accepts the earlier collector's job
index too. Keep raw evidence alongside the report so replays remain possible.

To preserve unusual service behavior, retain snapshots when observed; final logs
may overwrite earlier attempts. The optional manifest fields are:

#table(
  columns: (1fr, 1fr),
  table.header([Field], [Evidence to save]),
  [`observationFiles`], [Snapshot JSON with `at` and `suites: [{spec: {sha, suiteUrl}, suite: API_RESPONSE}]`],
  [`dependencySnapshot`], [`{sha, file}` for that exact revision's generated config containing `dependencies`],
  [`observedInterruptions`], [Entries `{jobUrl, observedAt, evidenceFile}`; evidence repeats the URL with `status: "abandoned"` and optional prior log `file`],
  [`observedLogReplacements`], [Same entry fields; evidence repeats URL/time with earlier `file` and later `replacement.file`],
)

Evidence paths resolve relative to the manifest, linked logs relative to their
evidence file. The reporter copies them into `raw/N/` for offline replay; point
future manifests at those copies. Replaced logs and abandoned work make current
resource totals lower bounds, even after a successful retry. Prior totals are not
added because streams may overlap. Queue observations require every declared
prerequisite to be successful in the same snapshot; they do not prove continuous
queue time or its cause. Transfer errors, invalid clocks, mismatched outcomes and
repeated attempts retain evidence without attributing a backend cause.

Run the reporter's offline regression checks with
`node --test .github/scripts/ci-report.test.mjs`.
