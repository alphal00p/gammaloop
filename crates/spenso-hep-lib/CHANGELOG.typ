= Changelog

All notable changes to this project will be documented in this file.

The format is based on #link("https://keepachangelog.com/en/1.0.0/")[Keep a Changelog],
and this project adheres to #link("https://semver.org/spec/v2.0.0.html")[Semantic Versioning].

== Unreleased

=== Added

- the four-dimensional Levi-Civita tensor `spenso::epsilon` in `hep_lib` and
  `hep_lib_atom`, with `epsilon^{0123} = -i` so that
  `Tr[gamma5 gamma^a gamma^b gamma^c gamma^d] = 4 epsilon^{abcd}` with the Weyl
  `gamma5` of the library

== #link("https://github.com/alphal00p/spenso/compare/spenso-hep-lib-v0.1.6...spenso-hep-lib-v0.1.7")[0.1.7] - 2026-01-14

=== Other

- update versions

== #link("https://github.com/alphal00p/spenso/compare/spenso-hep-lib-v0.1.5...spenso-hep-lib-v0.1.6")[0.1.6] - 2026-01-08

=== Fixed

- fix `python_stub_gen` feature
- fix metric initialization and update to symbolica 1.2

== #link("https://github.com/alphal00p/spenso/compare/spenso-hep-lib-v0.1.4...spenso-hep-lib-v0.1.5")[0.1.5] - 2025-12-15

=== Fixed

- fix warnings
- fix `add_assign` with sparse tensors

=== Other

- Update symbolica to 1.1.0
- update linnet
- add readmes
- Release spenso-macros 0.3
- update to symbolica 1.0
- update sympolica to 0.20
- Properly precontract scalars
- Refactor coefficient conversions to support generic float types
- working pow and fun execution
- working pow execution with wrapping
- add function generic key

== #link("https://github.com/alphal00p/spenso/compare/spenso-hep-lib-v0.1.2...spenso-hep-lib-v0.1.3")[0.1.3] - 2025-08-18

=== Other

- all tests pass
- update linnet

== #link("https://github.com/alphal00p/spenso/compare/spenso-hep-lib-v0.1.1...spenso-hep-lib-v0.1.2")[0.1.2] - 2025-07-15

=== Fixed

- fix gamma algebra again

=== Other

- update versions

== #link("https://github.com/alphal00p/spenso/compare/spenso-hep-lib-v0.1.0...spenso-hep-lib-v0.1.1")[0.1.1] - 2025-07-15

=== Fixed

- fix gamma algebra≈

=== Other

- update release action
- allow arbitrary arguments for to dots
