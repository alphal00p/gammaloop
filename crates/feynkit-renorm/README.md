# FeynKit renorm

`feynkit-renorm` is the Rust home of the algebraic part of the BMHV
renormalisation recipe (non-anticommuting `gamma5`, Slavnov-Taylor restoring
counterterms): model specification, local functionals, operator bases, the
linearised Slavnov-Taylor operator, matching, and the finite
symmetry-restoring counterterms. It was ported module by module from the Python
package `hepkit_renorm`, and every module is compared with a fixed version of
that package, the oracle.

## Programs

- `feynkit-group-graphs`: the graphs of a class of legs from a model file, and
  the plan of a run;
- `feynkit-bases`: the operator bases of an order;
- `feynkit-mu-ladder`: the steps of an order after its records are there: the
  closing, its checks and the insertion model of the next order;
- `feynkit-multiplet-writer`: model files with one rule per multiplet vertex;
- `feynkit-index-model`: the check of such a file against its schema;
- `feynkit-second-contraction`: a second, independent contraction of the
  records of a class with its index networks;
- `feynkit-direct-completion`, `feynkit-direct-qual`: the check that a run is
  complete, and the comparison of the direct method with an older run.

The values of the graphs come from GammaLoop (`renormalize --records`); the
crates `gammaloop-renorm` and `gammaloop-renorm-forest` run many graphs in units
that can be stopped and resumed. Read the section "Written forms that need care
in the BMHV scheme" in `docs/architecture/uv-renormalization.typ` before you
write rules or tensors by hand. Name no index `d_` and a number: an open index
with such a name is not refused, it may be renumbered, and its key is then wrong.

No test of this repository covers the insertion step of order two from the
records of a whole order, and none sums a complete class with more than one loop
with the program's own class sum. At higher loop orders these tests use
individual graphs or copies of their records.

## Tests that need a commit

A result file states the commit of the program that wrote it, and a program that
does not know its commit refuses to write one. The variable `GAMMALOOP_ID` gives
the commit when the program is built. In a build without it 26 tests check only
this refusal, print `NOT TESTED` and count as passed (21 in `tests/ng_result.rs`,
4 in `groups::projection_tests` of `gammaloop-renorm-forest`, 1 in
`tests/campaign.rs` of `gammaloop-api`), and one more test of
`tests/campaign.rs` checks less. To run them whole:

```sh
GAMMALOOP_ID=$(git rev-parse HEAD) cargo nextest run --success-output final \
  -p feynkit-renorm -p gammaloop-renorm-forest -p gammaloop-api
```

## Comparison with the oracle

`tests/harness.rs` compares this workspace with the frozen oracle on exported
data (`tests/fixtures`, language neutral):

- `specs`: the specifications of the shipped models and of anomalous test
  models (the one-family Standard Model without one fermion multiplet);
- `fields`, `classes`: field tables and leg classes with structure counts;
- `anomaly`: the anomaly tensor per fermion multiplet and per combination of
  gauge factors, and the sum (zero for the shipped models only);
- `bases`, `names`: basis elements as canonical strings with exact values on
  explicit samples in `D = 4, 6, 8, 10` (the three-family model: `D = 4, 6`);
  `names` is the map from the oracle's stable names to the fingerprints on the
  exported samples in `D = 4, 6`;
- `samples`: the explicit samples (integers of `GF(p)`);
- `functionals`: values of every coefficient of the frozen stores on every class;
- `evaluator`: functionals that exercise the paths of an evaluator which no
  basis element reaches, and values of the functionals of `orders`;
- `btable`: the `b` table at unit couplings and at two random rational points,
  and the images `b Q`;
- `orders`, `runs`, `golden`: the synthetic inputs and outputs of the
  order-`l` tests, results of runs of the oracle, and frozen data files.

`tests/harness/oracle.rs` is a test-only evaluator of the oracle's functionals
on those samples; `tests/harness/map.rs` is a test-only map of the oracle's
heads onto Idenso/Spenso, written so that the oracle's own reader reads it back.

The fixtures and their provenance (commit of the oracle, command, sha256 of
every file) come from one command:

```sh
python python/hepkit_renorm/tools/export_fixtures.py --oracle 85a68ac6a --run sm_one_family=<run directory of the oracle>
```

A run takes hours and is made beforehand (`--make-run sm_one_family=<new directory>`),
with a manifest of the commit and of its files; the export refuses a run that is
not one of the oracle, and the harness refuses fixtures that do not come from the
oracle commit it names or from the export script as it stands. The same script
with `--check-rust <directory>` compares what the harness writes for the package's
own readers: the mapped vertex functions, the values of the functionals on
samples drawn in Rust, and a rewritten model file (the directory is printed by
the test `mapped_vertex_functions_are_written_for_the_python_reader`).
