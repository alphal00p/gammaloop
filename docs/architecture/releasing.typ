= Releasing workspace software

A release starts with a reviewed version pull request, followed by one
protected workflow. The `Release` workflow
(#link("../../.github/workflows/release.yml")[`release.yml`]) makes two kinds of
release:

- A full release, tagged `vX.Y.Z`, publishes every public crate to crates.io,
  the `gammaloop` Python distribution to PyPI, a GitHub release and the Zenodo
  archives.
- A single-crate release, tagged `<crate>-vX.Y.Z`, publishes one public crate to
  crates.io and creates its GitHub release, without PyPI or Zenodo. It is
  described under _Single-crate releases_ below.

Everything is published from a validated annotated tag that points to a commit
on `main`: either a pushed tag or one that a manual run creates once the
package gates pass. A full release runs these steps in order:

+ Validate the release source.
+ Build and check the Rust packages, Typst packages and Python distributions
  without registry credentials.
+ Create the annotated `vX.Y.Z` tag.
+ Publish every public crate to crates.io in dependency order.
+ Create the component tags and the immutable GitHub release.
+ Publish the `gammaloop` Python distribution to PyPI from that release.
+ Archive the citable software families on Zenodo, as described in the
  #link("software-citation.typ")[software citation note].
+ Tag the standalone Typst package mirrors and submit the Typst packages to
  Typst Universe, as described under _Typst packages_ below.

A tag created with the workflow token starts no other workflow, so a manual run
starts the `Documentation Pages` workflow for its tag's documentation snapshot
itself. It does so whenever a tag filter of `Documentation Pages` matches the
tag, as for `vX.Y.Z` and `linnet-vX.Y.Z`, including a retry for an existing tag:
`Documentation Pages` keeps an identical snapshot and refuses to replace a
different one. A pushed tag starts `Documentation Pages` directly. Its builder
accepts only a tag whose prefix names a component of
#link("../products/registry.toml")[`docs/products/registry.toml`], so every
public crate whose tag a filter matches, such as `feynkit-tropical` under
`feynkit-*-v*`, must be registered there; `test_release_source.py` checks this.

One `Release` run proceeds at a time in the repository: the workflow's
concurrency group is `release-<repository>` and never cancels a running
release. Overlapping releases would otherwise race. A full release and a
single-crate release of one of its crates could both find the version missing
on crates.io and both upload it, and two full releases could finish out of
order and leave the older one as GitHub's latest release. Serializing whole
runs, rather than only the publishing jobs, also keeps each release's tags,
GitHub release, PyPI upload and Zenodo deposits together. GitHub's `queue`
option for concurrency, which would queue several pending runs, is not used
because `actionlint` does not accept it yet. GitHub therefore keeps only one
pending run per group: a newer run cancels a pending one, which must be rerun
once the active release finishes. Push release tags one at a time, or rerun the
cancelled runs; every stage is retry-safe. Zenodo publication also shares its
queue with the `Zenodo backfill` workflow.

Jobs after validation run only while the run is not cancelled
(`!cancelled()`) and their prerequisites succeeded. Cancelling a run therefore
stops publication even after the gates passed; rerun it to resume.

== Published packages

`PUBLISH_CRATES` in `release.yml` is the only list of crates published to
crates.io. It also fixes the publication order: a crate appears after
everything it depends on, including its internal dev-dependencies. The
`Validate release source` job runs
#link("../../.github/scripts/release_source.py")[`release_source.py`], which
compares that list with the manifests. It stops the release if any of these is
true:

- A crate is public but missing from the list, or listed but marked
  `publish = false`.
- A public crate depends on a private crate.
- A dependency that crates.io receives has no version requirement, or one that
  accepts every version, such as `*`. Workspace-inherited dependencies count.
- An internal dependency has no `version` next to its `path`, or that version
  does not match the dependency's manifest.
- A crate is listed before one of its dependencies (full releases only).

The ten private crates are the six `alphal00p-docs-*` crates,
`gammaloop-integration-tests`, `gammaloop-workspace-hack`, `linnet-py` and
`feynkit-py`. The validator checks this set against `publish = false` in the
manifests and `release = false` in
#link("../../release-plz.toml")[`release-plz.toml`], so private crates never
receive a version pull request.

Every public crate needs a `description` and the GammaLoop repository URL.
Every workspace package declares or inherits the `MIT` license. The canonical
MIT text lives in #link("../../LICENSE")[`LICENSE`].

The private `gammaloop-workspace-hack` crate is never published, and
`cargo hakari publish` cannot remove it from Linnet and Spenso, whose features
name it. The release jobs therefore strip it from the public manifests with
#link("../../.github/scripts/strip_workspace_hack.py")[`strip_workspace_hack.py`]
and package every public crate in one `cargo package` invocation. Cargo
resolves the crates' dependencies on each other through a local registry
overlay, so crates that depend on versions released in the same run package
before any of them is published. Publishing then uses `cargo publish` from the
same stripped manifests, one crate at a time. It resolves crates released
earlier in the run from crates.io, so its archive embeds a different
`Cargo.lock`. Before each upload, the job checks that the archive Cargo will
upload has the preflight archive's sources, with
#link("../../.github/scripts/compare_crate_archives.py")[`compare_crate_archives.py`].
After it, the job checks that crates.io serves exactly the uploaded archive.
The jobs restore the manifests with `git checkout` afterwards.

The `gammaloop` Python distribution is built by Maturin from
`crates/gammaloop-api`. Its version is dynamic and comes from that crate, so
there is no separate Python version to edit. The `gammalooprs` and
`gammaloop-api` versions must be identical. The release gate builds and imports
a wheel from the extracted source distribution. That sdist keeps only the
workspace members `gammaloop-api` needs, so `pyproject.toml` does not set
Maturin's `locked` option: Cargo prunes the unused entries of the copied
`Cargo.lock` and keeps every remaining pin.

== Single-crate releases

A crate of `PUBLISH_CRATES` can be released on its own, for example to publish
a Linnet fix without a GammaLoop release. Push an annotated `<crate>-vX.Y.Z`
tag, such as `linnet-v0.18.1`, on a commit of `main`. Alternatively, run the
`Release` workflow on `main` with the version and the crate name; that run
creates the tag after the gates pass.

The `Validate release source` job applies the dependency rules above to that
crate and also requires that:

- its manifest has version `X.Y.Z`;
- every workspace crate it depends on, through normal, build or versioned
  development dependencies, is on crates.io at the version the workspace
  gives it, and that version is not yanked.

A missing or yanked dependency fails the run before anything is built, naming
the dependency to release first with its own tag; a full release publishes
everything together instead. A Zenodo family's core crate, such as `linnet`,
also keeps its family's version rules: its version must be newer than the
production baseline, and may neither regress from nor change content under an
earlier package tag.

The gate packages only that crate, which resolves its workspace dependencies
from crates.io, so the gate fetches the locked dependencies rather than
listing the package offline. It checks all of the crate's targets in the
workspace, then builds the packaged archive outside the workspace against the
crates.io versions that the archive's lock file pins, which catches sources that
need an unreleased change of a dependency. It checks the archive with its
default features and again with every optional feature that enables another
public workspace crate, such as FeynKit's `tropical` and `ufo` or Linnet's
`symbolica`; `release_source.py integration-features` selects them. Publication follows the crates.io stage of a
full release for the one crate. The workflow then creates a GitHub release
named `<crate> X.Y.Z` with the `.crate` archive and `SHA256SUMS`, without
marking it as the repository's latest release.

A single-crate release publishes nothing to PyPI or Zenodo and creates no other
tag. The next full release reuses the published crate if its sources are
unchanged. A family whose core crate already has its `<crate>-vX.Y.Z` tag is
archived on Zenodo from that tag's commit.

The crate of a `<crate>-vX.Y.Z` tag is everything before its last `-v`, as for
documentation snapshots. The trigger also matches pushed tags that name no crate
of `PUBLISH_CRATES`, such as the `gammaloop-python-v*` and
`idenso-community-v*` documentation tags, or `feynkit-viewer-v0.1.0`, whose
prefix merely starts with `feynkit`.
The family version rules read earlier package tags the same way, so such a tag
never counts as a malformed `feynkit` tag.
The workflow selects nothing for them and skips every job, so they leave no
failed run. A manual run with any other crate name fails. The package tags that
a full release creates use the workflow token and start no workflow, so they
never start single-crate releases.

== Typst packages

The repository develops three Typst packages: Kurvst (`crates/kurvst/typst`),
Linnest (`crates/linnest/typst`) and Tydenso (`tydenso/typst`).
#link("../../.github/scripts/typst_packages.py")[`typst_packages.py`] describes
them once: their sources, the Cargo manifests that version them, their plugin
assets, the public crates that release them and their standalone mirrors. The
workflows below call it instead of repeating these facts.

Each `typst.toml` version equals the version of the crate that builds the
package's plugin, or of Tydenso's nested Cargo workspace. After release-plz
updates the release pull request, `Prepare release` runs
`typst_packages.py sync-versions` on its branch and commits the changed files.
Besides the manifests, the command updates the files that import a package by
its own version: every package's `README.md`, and Tydenso's
`examples/local-package.typ`, which `just tydenso::check` compiles against
Tydenso installed under its manifest version. It changes nothing in a package
where a file names the package without a complete `"@preview/NAME:X.Y.Z"` or
`"@local/NAME:X.Y.Z"` specification, such as one that lacks its closing quote.
Validation rejects such a specification and any version mismatch, so run the
same command after bumping Tydenso by hand. Linnest's playground exports import
`@preview/linnest` at the `linnest` crate version, which a unit test checks
against its `typst.toml`.

The committed `manual.pdf` files show their package version too, in the text and
in the document title. `Prepare release` does not install Typst, so recompile
the manual of each bumped package from the repository root with Typst 0.15.1:

```sh
typst compile --ignore-system-fonts --font-path docs/assets/fonts --creation-timestamp 0 --root . crates/kurvst/typst/docs/manual.typ
typst compile --ignore-system-fonts --font-path docs/assets/fonts --creation-timestamp 0 --root . crates/linnest/typst/docs/manual.typ
typst compile --ignore-system-fonts --font-path docs/assets/fonts --creation-timestamp 0 --root . tydenso/typst/manual.typ
```

`typst_packages.py validate` reads the title from the metadata of each PDF and
rejects a manual of another version, so a release cannot tag a stale one. It
cannot tell whether a manual of the right version matches its source: recompile
it after editing the source as well.

`typst_packages.py validate` also checks the Typst Universe requirements: the
manifest fields, a `README.md` and `LICENSE` that `exclude` keeps in the
bundle, non-empty plugin assets below 10 MiB, of which raw `.wasm` files start
with the WebAssembly header, a bundle below 15 MiB, an archive below 30 MiB, and
Linnest's sibling import of Kurvst. Each `README.md` must show a Typst code
block that imports the current `@preview` version outside comments and raw text,
and the relative targets of its Markdown links and HTML `href` and `src`
attributes must resolve within the submitted archive, which keeps the files that
`exclude` lists but not `tests` or `benches`. Typst Universe rejects symbolic links, so a
package tree must contain none, broken links included. Every command also
refuses to read or write through a link, such as a linked `typst.toml`, Cargo
manifest, self-importing file, repository root or staging target. The script
reads `exclude`
as the `typst/packages` bundler does: a leading `./` is dropped, a pattern
without a slash matches a name at any depth, `*` stays within one path component
while a `**` component spans several, unescaped trailing whitespace is dropped
while a trailing `\ ` keeps its space, an excluded directory takes its contents
with it, and hidden files never reach the bundle. The bundler also reads
`.gitignore` and `.ignore` files as further exclusions, so validation refuses
them in a submitted package tree; their patterns belong in `exclude`.
`Validate release source` runs it for every package of a full release. A
single-crate release validates the packages that its crate builds or embeds,
with the packages they import: Kurvst for `kurvst`, and Kurvst and Linnest for
`linnest`, `clinnet` and `gammaloop-api`.

The `Gate Typst packages` job stages those packages for the `@local` and
`@preview` namespaces, builds their plugin crates for `wasm32-unknown-unknown`,
and compiles, with Typst 0.15.1, a document per package and namespace that
imports the staged package and calls its plugin, along with every quickstart in
the package's `README.md`. Each document compiles twice:
against the staged files, as submitted, and against the bundle alone, without
the files that `exclude` leaves out of the download, so that excluding a file
that the package imports fails the gate. The staged manual compiles once, with
its package directory as the project root, so a manual that imports a file by
its path in this repository fails too. The release tag waits for this gate,
which a crate without a Typst package skips. Staging leaves out `tests` and
`benches`, which Typst Universe does not accept, keeps the documentation that
the `exclude` list leaves out of the downloaded bundle, and rewrites Linnest's
`#import "../../../kurvst/typst/src/lib.typ": *` to import Kurvst from the
target namespace.

`Mirror Typst packages` copies Kurvst and Linnest, with their manuals, examples
and tests, to the standalone `lcnbr/kurvst` and `lcnbr/linnest` repositories on
every change on `main`, where Linnest imports `@local/kurvst`. After the GitHub
release, `Release` dispatches it on `main` with the released packages, the
release commit and the release tag, since a branch named like the tag could
shadow a dispatch on the tag. The workflow runs `typst_packages.py` from the
commit it runs on, checks that the release commit is on `main` and that the tag
points to it, and copies the packages from that commit. It then tags their
snapshots `vX.Y.Z` in the mirrors without moving the mirror branches; an
existing tag must hold the same files.

The workflow runs in two jobs. The `stage` job holds no mirror credentials. It
checks the inputs, including that `tag_packages` names only known Typst
packages, stages both packages and uploads their snapshots as one archive, whose
SHA-256 digest is an output of the job. The `mirror` job runs only for a
workflow run on `main`, in the `typst-mirror` environment that holds
`TYPST_MIRROR_TOKEN`. It checks the downloaded archive against that digest
before it checks out the mirrors, and then pushes or tags the snapshots. It runs
no code of the packages. Dispatched on another branch, the workflow runs only
the `stage` job: the `typst-mirror-snapshots` artifact is a preview of the
mirrored files, and the run neither accesses the token nor changes a mirror.

A rerun uses the commit of the original run. Before it pushes, the `mirror` job
compares the files that trigger the workflow between that commit and the head of
`main`. If they differ, the job skips the push with a notice, so rerunning an
older run does not roll the mirrors back; the run of the newer commit updates
them. Release tags are not subject to this check.

Typst Universe publishes a package when its pull request to
#link("https://github.com/typst/packages")[`typst/packages`] merges.
`Publish Typst packages`
(#link("../../.github/workflows/publish-typst.yml")[`publish-typst.yml`]) takes
the packages, a GammaLoop commit or fully qualified ref such as
`refs/tags/v0.3.5`, an optional Kurvst version for Linnest to import and a
dry-run switch. A ref that is not fully qualified could name a branch and a tag
alike, so `Release` passes the validated release commit. Unless the run is a
dry run, the commit must be on `main`.

The workflow runs in two jobs. The `stage` job holds no credentials. It checks
out the requested commit as data only and runs `typst_packages.py` from the
commit that the workflow itself runs on, so no code of the requested ref runs.
It stages each package at `packages/preview/<name>/<version>` of a sparse
`typst/packages` checkout, compiles it as the release gate does, and uploads the
staged submissions with their plan. The plan records the source commit, the
requested packages and the SHA-256 digest of every staged file; the job's
outputs carry the same commit and packages and the digest of the plan. A dry
run ends there. Otherwise the `publish` job, which runs only for a workflow run
on `main`, in the `typst-universe` environment that holds the token, downloads
the staged submissions and checks them with
`typst_packages.py verify-submission` from the workflow's commit. The plan must
have the digest, commit and packages that the `stage` job reported, each ready
submission's `typst.toml` must name its package and version, and the
downloaded tree must hold exactly the listed files, with their digests and
without symbolic links. The job then syncs the fork with `typst/packages`,
pushes `gammaloop-release/<name>-<version>` to the fork and opens a pull
request. It runs no code of the requested ref. A package's first submission
opens as a draft, so that the maintainer can explain its name. A rerun updates
the branch and keeps an open pull request's description. A version that
`typst/packages` already contains is skipped if its files match and fails the
run otherwise. When the `TYPST_PACKAGES_FORK` variable is set, `Release`
dispatches the workflow after a full release and after a `kurvst` or `linnest`
release.

Linnest imports a published Kurvst, so Kurvst is submitted first. While
`typst/packages` lacks the Kurvst version that Linnest imports, Linnest waits:
the run succeeds, and its summary and a notice give the rerun that submits the
same release. Once the Kurvst pull request merges, rerun
`Publish Typst packages` with `packages=linnest`, `ref` set to the commit that
the first run submitted, and `kurvst_preview_version` set to the Kurvst version
that it imported, as in
`packages=linnest ref=<commit> kurvst_preview_version=0.1.0`. A different
`kurvst_preview_version` instead imports another Kurvst version that is already
published.

One-time setup:

+ Fork `typst/packages` and set the repository variable `TYPST_PACKAGES_FORK`
  to the fork, such as `lcnbr/packages`.
+ Create the `typst-universe` environment, restricted to `main`, with the
  `TYPST_UNIVERSE_TOKEN` secret: a token of the fork's owner that can push to
  the fork and open pull requests on `typst/packages`, such as a classic token
  with the `public_repo` scope.
+ Create the `typst-mirror` environment, restricted to `main`, with the
  `TYPST_MIRROR_TOKEN` secret: a token with read and write access to the contents
  of `lcnbr/kurvst` and `lcnbr/linnest`. Delete any repository secret of that
  name, which workflows on every branch could read.

== Symbolica licensing

The `gammaloop` CLI activates GammaLoop's Symbolica application (OEM) key when
it starts, including a CLI installed from crates.io with
`cargo install gammaloop-api`. Setting `NO_SYMBOLICA_OEM_LICENSE` when
compiling the binary opts out. The Python wheels contain only the extension
module, without the CLI.

The key does not extend to library use. These need the user's own
`SYMBOLICA_LICENSE`:

- the `gammalooprs` and `gammaloop-api` Rust libraries;
- the `gammaloop` Python module;
- Spenso with Symbolica integration, Idenso and Vakint;
- FeynKit;
- Linnet's optional `symbolica` feature.

The Rust release gates compile the CLI with `NO_SYMBOLICA_OEM_LICENSE=1`. No
release job receives a licensed secret.

== One-time repository setup

+ Allow GitHub Actions to create pull requests. If pull requests created with
  `GITHUB_TOKEN` do not start the required checks, give the `Prepare release`
  workflow a narrowly scoped GitHub App token instead.
+ Under *Settings > Releases*, enable release immutability before the first
  automated release. It protects the canonical assets and the `vX.Y.Z` tag that
  PyPI and Zenodo consume. It applies only to releases created after it is
  enabled. See
  #link("https://docs.github.com/en/code-security/how-tos/secure-your-supply-chain/establish-provenance-and-integrity/prevent-release-changes")[GitHub's immutable release settings].
+ Under *Settings > Rules > Rulesets*, create an active tag ruleset for `*-v*`
  with *Restrict updates* and *Restrict deletions*. Leave *Restrict creations*
  disabled so that the workflow can create new component tags and maintainers
  can push single-crate tags. Release immutability protects only the canonical
  tag.
+ Create the `release-tag`, `crates-io`, `pypi`, `github-release`, `zenodo` and
  `zenodo-sandbox` environments, and restrict them to the protected release
  path. Required reviewers add a manual gate. Leave them off the publishing
  environments if releases should run unattended once the tag exists.
+ Configure crates.io Trusted Publishing for every public crate, using
  `.github/workflows/release.yml` and the `crates-io` environment. crates.io
  can only add a Trusted Publisher to a crate that already exists, so new
  names need the bootstrap described below.
+ Configure PyPI Trusted Publishing for the `gammaloop` project, using
  `.github/workflows/release.yml` and the `pypi` environment.
+ Create separate Zenodo personal access tokens on
  #link("https://zenodo.org/")[production] and
  #link("https://sandbox.zenodo.org/")[sandbox]. Give each token only the
  `deposit:write` and `deposit:actions` scopes. Store each one as the
  `ZENODO_TOKEN` secret of its own environment (`zenodo` or `zenodo-sandbox`).
  Never use a token on the other service or as a repository-wide secret.
+ In the `alphaloop` community settings on both services, set the submission
  policy to let curators, managers and owners publish without review. The
  token owner must be an owner of both communities.

== Zenodo sandbox and historical migration

Run the `Zenodo sandbox` workflow from `main` before the first production
deposit, and again after any change to Zenodo metadata or automation. It
packages the current sources and publishes test versions, suffixed with the
run number, on Zenodo Sandbox. It then audits their files, metadata, DOI
relations and community membership. The sandbox is a separate service, so a
successful run creates nothing in production.

After a successful sandbox run, run the production `Zenodo backfill` workflow
once, from a reviewed `main` commit. It reads
#link("../../.zenodo/backfill.json")[`.zenodo/backfill.json`] and creates the
historical versions in chronological order. It starts independent Spenso and
Idenso lineages and adopts the existing Linnet lineage.

The backfill covers every family that has a production baseline. FeynKit has
none: its first automated release starts a new concept record. Normal releases
refuse to publish until every production baseline in
#link("../../.zenodo/records.json")[`.zenodo/records.json`] exists. The
backfill must therefore finish before the first automated release.

Then download the backfill result artifact and record the new concept record
IDs in `.zenodo/records.json`, in a follow-up pull request. Add the same
concept DOIs to the matching citation files. Do the same for FeynKit after its
first release, keeping its `production_baseline_version` null: it stays out of
the backfill, and a recorded concept forbids releases from starting another.
Each family carries a stable marker, so retries find the new lineages even
before that follow-up is merged.

A family's next release needs a new version if its own registry entry,
metadata, citation file or archived paths changed since its last component
tag. Recording a concept changes only that family's entry and citation file,
so only that family needs a new version.

== Normal release

+ Review the draft pull request opened by `Prepare release`. Check its
  versions and complete the release entries of the hand-maintained Typst
  changelogs (`crates/*/CHANGELOG.typ`) in the same pull request; release-plz
  does not write changelogs. Then mark it ready for review.
+ Once its versions are final, run `just ci-update` on its branch on an
  `x86_64-linux` host and push the regenerated files. The version bumps change
  the versioned package IDs in `nix/dyndrv-ci-graph.json`, which NixCI compares
  byte for byte. Only `x86_64-linux` regenerates that file; on macOS,
  `just ci-update` skips it and leaves the stale graph in place. Regenerating
  it needs Nix, which `Prepare release` does not run.
+ Recompile the manual of every Typst package whose version changed, as
  described under _Typst packages_, and push the PDFs. `Validate release source`
  rejects a manual of another version. A comment on the pull request repeats
  this step and the previous one.
+ Merge it after CI passes.
+ Run the `Release` workflow on `main` with the new version, without the `v`
  prefix, and with a blank crate.
+ Approve the protected environments if repository policy requires it.

A maintainer can also start the same workflow by pushing an annotated
`vX.Y.Z` tag. The manual run is preferred, because it creates the tag only
after the package gates pass. From the tag onwards, everything is published
automatically, with no per-release Zenodo form to fill in.

Never move or reuse a release tag or a published version.

Each publishing stage can be retried safely. The GitHub release stores the
gated Python distributions before PyPI receives them, so an interrupted PyPI
upload resumes with the original bytes. A file that already exists on a
registry must match the canonical release artifact. For crates, the contents
must match once Cargo's generated VCS and lock metadata is removed. If the
contents differ, or crates.io lists the version as yanked, the release stops
and the version must be bumped.

A run that finds an existing GitHub release accepts it only if its assets match
the run's own. Crate archives must be identical. Every file of the wheels and the
source distribution, including the compiled extension, must equal the file that
the run built and gated from the release commit;
#link("../../.github/scripts/compare_python_distributions.py")[`compare_python_distributions.py`]
also compares entry types, symlink targets and permissions. It ignores
only the order, timestamps, owners and compression of the archive entries. A
complete new run rebuilds the distributions and can therefore stop here if a
toolchain or system library changed since the release. To resume an interrupted
release, prefer *Re-run failed jobs*, which reuses the distributions that the run
already gated, for as long as its artifacts are retained (seven days).

== First release migration

The existing releases predate this process and must not be moved. The first
automated release must advance every family beyond its production baseline:

#table(
  columns: (1fr, 1fr, 1fr),
  table.header([Family], [Production baseline], [Prepared version]),
  [GammaLoop and monorepo], [`0.3.4`], [`0.3.5`],
  [Spenso], [`0.6.0`], [`0.7.0`],
  [Idenso], [`0.3.0`], [`0.4.0`],
  [Vakint], [`0.1.2`], [`0.2.0`],
  [Linnet], [`0.17.0`], [`0.18.0`],
  [FeynKit], [none], [`0.1.0`],
)

A changed crate whose current version is already on crates.io also needs a new
version.

Twenty-two public crates are not yet registered on crates.io:

- the Symbolica helpers: `symbolica-notation`, `symbolica-utils`,
  `symbolica-data`;
- the Linnet companions: `kurvst`, `linnest`, `linnet-render-py`;
- `three-dimensional-reps`;
- the eleven FeynKit crates: `feynkit-tropical`, `feynkit-model`,
  `feynkit-kinematics`, `feynkit-ufo`, `feynkit-observables`, `feynkit-graph`,
  `feynkit-cff`, `feynkit-amplitude`, `feynkit-tensor`, `feynkit-generator`,
  `feynkit`;
- the GammaLoop crates: `gammaloop-tracing-filter-macros`,
  `gammaloop-tracing-filter`, `gammalooprs`, `gammaloop-api`.

To bootstrap them:

+ Merge the first release pull request.
+ From that exact, clean `main` commit, use a maintainer token to publish every
  crate version that is not yet on crates.io, the way the workflow does:

  ```sh
  python3 .github/scripts/strip_workspace_hack.py $PUBLISH_CRATES
  cargo publish --no-verify --allow-dirty --package symbolica-notation ...
  git checkout -- Cargo.lock crates/*/Cargo.toml
  ```

  Pass one `--package` for each crate in `PUBLISH_CRATES`. Cargo publishes them
  in dependency order and waits for each to reach the index before publishing
  its dependants. If it stops partway, rerun it with only the crates still
  missing.
+ Register Trusted Publishers for the new names.
+ Run the `Release` workflow. It checks the crate archives already published,
  skips them, and goes on to PyPI, the tags, the GitHub release and Zenodo.

Publishing the whole chain by hand means crates.io Trusted Publishing never
has to create a new package name. Later releases do not need this bootstrap.

== Zenodo integration boundary

All Zenodo network operations live in
#link("../../.github/scripts/zenodo.py")[`.github/scripts/zenodo.py`]. It
currently uses Zenodo's legacy deposition API, which Zenodo
#link("https://help.zenodo.org/docs/about/whats-changed/")[plans to deprecate].
Keep the record manifest and the workflow payload independent of that API.
The client can then move to Zenodo's replacement API without changing release
tags or creating replacement DOI lineages.
