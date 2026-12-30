# NNLO QCD correction to e+ e- > t t~ H: production runs

Everything needed to repeat the integration of the 166 graphs of `../graphs`: e+e- > photon* > t t~ H at 600 GeV,
one massless quark flavour, on-shell top mass (173 GeV), MS-bar couplings (including the Yukawa coupling) at 91.188 GeV.

**Sum of the 166 graphs: +3.229e-6 +- 0.034e-6 pb = +0.218 +- 0.002 % of LO** (LO = 1.4779e-3 pb), 424 core-hours, state of
30 December 2026, 13:30 UTC. It contains runs 1 to 3 and the first three graphs of run 4 (GL286, GL302, GL638), which
continues all sequences to an error of 0.030e-6 pb. Runs 1 to 3 alone give +3.218e-6 +- 0.035e-6 pb.

## Contents

| | |
|---|---|
| `graphs.json`, `graphs/` | graph file and the three generation settings of every graph; 63 files are those of `../graphs`, 103 differ (65 have the gluon as loop momentum in the self-energies, the others different threshold metadata) |
| `card.toml` | template of the run card with all other settings |
| `plans/run1.json` ... `run4.json` | points per channel and scrambling, seeds, version of the sampler |
| `data/samplers_first.tar.xz`, `samplers_second.tar.xz` | channels, weights and fitted densities of the two versions of the sampler |
| `data/sobol.json` | direction numbers of the quasi-random sequences |
| `data/runs.tar.xz` | sums per channel and scrambling behind the result above |
| `data/channel_lists.tar.xz` | channels before any fit |
| `reference.json` | value, error and the 8 independent estimates of every graph |
| `first_sampler.patch` | turns the sampler of this branch into its first version, which computed about 70 % of the points |
| `sampler_tool/` | fit, pruning and normalisation test of the sampler files (Rust) |

## Repeat the sum from the stored runs

Needs only Python with numpy:

    python combine.py run1 run2 run3 run4 --compare reference.json

## Repeat the integration

1. Choose a folder for everything that is generated: `export TTH_WORK=/path/with/20GB`.
2. Build both programs from the repository root. A Symbolica licence is needed for more than one core.

       production=examples/cli/epem_a_ttxh/NNLO/production
       build="bash scripts/develop.sh --backend cargo build -p gammaloop-api --bin gammaloop --features ufo-import"
       mkdir -p $TTH_WORK/bin
       $build && cp target/ci-optim/gammaloop $TTH_WORK/bin/gammaloop_second
       git apply $production/first_sampler.patch
       $build && cp target/ci-optim/gammaloop $TTH_WORK/bin/gammaloop_first
       git apply -R $production/first_sampler.patch

3. In this folder, generate the states and run the plans in order. A finished graph is skipped when a command is repeated.

       python generate.py --cores 4
       for run in 1 2 3 4; do python produce.py plans/run$run.json $TTH_WORK/run$run --workers 3 --threads 15; done
       python combine.py $TTH_WORK/run1 $TTH_WORK/run2 $TTH_WORK/run3 $TTH_WORK/run4 --compare reference.json

`--graphs GL134,GL638` restricts every command to some graphs. Run 1 takes 164 core-hours, run 2 42, run 3 194 and run 4
about 180. Run 3 and run 4 continue the sequences of points of run 1 and run 2. A graph needs up to 6 GB.

A quick test repeats parts of the stored runs and compares them channel by channel:

    python generate.py --graphs GL134,GL612
    python check_run.py run1 --graphs GL134,GL612 --draws 100000

Done on 30 December with states and programs made from this branch: GL086, GL134, GL142, GL236, GL592 and GL612 of run 1 and
GL086, GL448 and GL592 of run 2 accept the same points as the stored runs. The sums of the channels agree to 2e-10 or better
(median of a graph). The largest difference is 1e-3, in a channel with 32 points, where rounding had spoilt one point of the stored
run. The complete runs of GL134 and GL142 give the stored values to 13 digits. The stored runs used Symbolica 3.0.2, this branch 3.1.0.

## Go on from here

- `python plan_next.py 2e-8 plan.json run1 run2 run3 run4` plans the continuation to a smaller error of the sum.
- `python fit.py channel_lists OUT` fits new densities (after `cargo build --release` in `sampler_tool/`), with
  `--extend` also for the channels of the second version. The fitted files are not identical to the stored ones, because
  the fit starts from other points; the integrals do not depend on them.
- `sampler_tool/target/release/tth-sampler-tool check SAMPLER.json 1000000` tests that every channel integrates to its
  accepted fraction. It uses the second version of the sampler and reads the files of both.
- `python check_evaluation.py --graphs GL134` compares the recorded evaluation with GammaLoop's ordinary one.

## Limits

- The channel lists come from a Python prototype that reads the thresholds of a generated state. It is not included, so
  the sampler files of another process cannot be made with this folder.
- The switches `GL55_*`, `GL66_REST` and `GL_LU_SCALE_EXACT` are environment variables of a prototype; `common.py` sets
  them. The new code has no unit tests and was not formatted or checked with Clippy as CONTRIBUTING.typ asks.
- `GL66_REST=1` (a gluon at rest in the start point) and the envelope of the threshold counterterms are chosen per graph,
  see `rest` and `damper` in the sampler files.
