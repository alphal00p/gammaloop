= Software citation and Zenodo archives

Zenodo archives this repository as seven independent software families. Each
family has two kinds of DOI:

- a stable *concept DOI* for the project as a whole;
- a distinct *version DOI* for every archived release.

When reporting a calculation, cite the version DOI, so that the cited sources
and files cannot change. Use the concept DOI only to refer to a project without
naming a version.

#link("../../.zenodo/records.json")[`.zenodo/records.json`] defines the
families. The `Release` workflow archives them, as described in the
#link("releasing.typ")[release note].

== Citable families

#table(
  columns: (auto, 1fr, auto),
  table.header([Family], [Archived crates and files], [Version and tag]),
  [`gammaloop-monorepo`], [The complete tracked repository],
  [GammaLoop release, `vX.Y.Z`],
  [`gammaloop`],
  [`gammalooprs`, `gammaloop-api`, `gammaloop-tracing-filter`,
    `gammaloop-tracing-filter-macros` and the Python source distribution],
  [`gammaloop-api` version, `vX.Y.Z`],
  [`spenso`], [`spenso`, `spenso-macros`, `spenso-hep-lib` and `spynso3`],
  [`spenso` version, `spenso-vX.Y.Z`],
  [`idenso`], [`idenso`], [`idenso` version, `idenso-vX.Y.Z`],
  [`vakint`], [`vakint`], [`vakint` version, `vakint-vX.Y.Z`],
  [`linnet`],
  [`linnet`, `clinnet`, `linnest`, `kurvst`, `linnet-render-py` and the
    `linnet-py` sources],
  [`linnet` version, `linnet-vX.Y.Z`],
  [`feynkit`],
  [`feynkit` and the ten `feynkit-*` library crates, including
    `feynkit-tropical`, plus the `feynkit-py` sources],
  [`feynkit` version, `feynkit-vX.Y.Z`],
)

Crates outside the component families, such as the Symbolica helpers and
`three-dimensional-reps`, are archived with the monorepo.

=== Linnet

Linnet continues its existing
#link("https://doi.org/10.5281/zenodo.15494393")[concept DOI `10.5281/zenodo.15494393`].
The adopted `0.17.0` record keeps the creators and the CC-BY-4.0 metadata it
was published with; the migration does not rewrite that history. That record
also predates the shared grant and community policy: it does not acknowledge
the grant and is not part of the `alphaloop` community. Later Linnet versions
use the repository's MIT license, the shared grant and the community.

=== Spenso and Idenso

Spenso and Idenso start independent release series, from `0.6.0` and `0.3.0`.
Both derive from the frozen
#link("https://doi.org/10.5281/zenodo.15913113")[combined legacy concept DOI `10.5281/zenodo.15913113`].

=== FeynKit

FeynKit has no release history. Its first automated release creates a new
concept record. The registry marks such a family with
`production_baseline_version: null`, and the backfill skips it. Once its
concept record ID is recorded, the baseline stays null; later releases must
then continue that concept rather than start a new one.

=== Concept DOIs not yet recorded

The other concept DOIs are recorded in `records.json` after their first
production deposits. Until then, their citation files leave the DOI out rather
than publish a placeholder.

== Historical archives

The one-time migration backfills:

- the full monorepo at versions `0.2.0`, `0.2.1`, `0.3.0`, `0.3.3` and `0.3.4`,
  from their Git tags;
- GammaLoop at the same five versions from Git tags, plus the PyPI-only
  versions `0.0.1`, `0.1.0`, `0.1.1`, `0.3.1` and `0.3.2`, which have no
  repository tag;
- Vakint at versions `0.1.0` and `0.1.2`.

Earlier Spenso and Idenso releases stay represented by their combined legacy
record. Linnet continues its existing Zenodo history instead of starting a new
concept.

Historical GammaLoop and monorepo records keep the layout and source artifacts
of their own version. They do not claim the current workspace split or artifact
set.

== Archived files and relations

Each automated family version contains:

- a deterministic source archive;
- the family's canonical `.crate` archives;
- a release-specific `CITATION.cff`;
- the MIT license;
- `PROVENANCE.json` and `SHA256SUMS`.

The GammaLoop family also contains the Python source distribution. Backfilled
records instead contain the source artifacts listed for that release. Python
wheels stay on PyPI and the GitHub release and are deliberately left out of
Zenodo, which keeps the citable archive platform-independent and source-based.

DOI relations link the families:

- The monorepo version links to the exact component version DOIs with
  `hasPart`.
- Each component version links back to the monorepo concept DOI with
  `isPartOf`.

Automation reuses an existing version only when its immutable files and stable
metadata match, so retrying a release does not create a duplicate citation.

The historical migration links in one direction only. Backfilled component
records link to the monorepo concept, but published historical monorepo
records are not rewritten to add component DOIs. Exact `hasPart` links start
with the automated releases.

== Citation files

GitHub displays the root #link("../../CITATION.cff")[`CITATION.cff`] for the
GammaLoop product. The monorepo and component citation files are:

- #link("../../.zenodo/citation/gammaloop-monorepo.cff")[GammaLoop monorepo];
- #link("../../crates/spenso/CITATION.cff")[Spenso];
- #link("../../crates/idenso/CITATION.cff")[Idenso];
- #link("../../crates/vakint/CITATION.cff")[Vakint];
- #link("../../crates/linnet/CITATION.cff")[Linnet];
- #link("../../crates/feynkit/CITATION.cff")[FeynKit].

The checked-in files describe the current families without a release version.
During a release, automation generates an archived copy that adds the version
DOI, concept DOI, version and release date. Every Zenodo record page also
offers BibTeX and other citation formats.

== License, Symbolica and acknowledgement

Code written in this repository is available under the MIT License. Symbolica
and other third-party software keep their own terms.

The `gammaloop` CLI activates GammaLoop's Symbolica OEM key. That key does not
cover library use: the GammaLoop Rust and Python libraries, Spenso with
Symbolica integration, Idenso, Vakint, FeynKit and Linnet's optional
`symbolica` feature all need the user's own Symbolica license. Historical
versions keep their original Symbolica integration; check the archived sources
of the cited version.

FeynKit's `feynkit-tropical` crate is derived from
#link("https://github.com/alphal00p/momtrop")[momtrop], which is also MIT
licensed.

New records in every family acknowledge Swiss National Science Foundation grant
`PCEFP2_203335` and are submitted to the `alphaloop` Zenodo community. The
adopted Linnet `0.17.0` baseline is the only exception.
