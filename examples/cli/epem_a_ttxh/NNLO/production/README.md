# NNLO QCD correction to e+ e- > t t~ H: production runs

Everything needed to repeat the integration of the 166 graphs of `../graphs`: e+e- > photon* > t t~ H at 600 GeV,
one massless quark flavour, on-shell top mass (173 GeV), MS-bar couplings (including the Yukawa coupling) at 91.188 GeV.

**Sum of the 166 graphs: +3.016e-6 +- 0.028e-6 pb = +0.204 +- 0.002 % of LO** (LO = 1.4779e-3 pb), 30 December 2026.

This is the sum of runs 1 to 4, +3.266e-6 +- 0.027e-6 pb, minus a bias of +0.250e-6 +- 0.007e-6 pb, which products of
threshold counterterms cause in 12 graphs, see "Products of counterterms". The value quoted before, +3.229e-6 +- 0.034e-6 pb from
runs 1 to 3 and the first three graphs of run 4 (GL286, GL302, GL638), still contains the bias.

Distributions of the Higgs boson: `distributions.typ` describes the general method, with the usual scaling of the loop momenta, and
`higgs.typ` a second one with a special scaling. The two agree (`check_methods.py`).

## Contents

| | |
|---|---|
| `graphs.json`, `graphs/` | graph file and the three generation settings of every graph; 63 files are those of `../graphs`, 103 differ (65 have the gluon as loop momentum in the self-energies, the others different threshold metadata) |
| `card.toml` | template of the run card with all other settings |
| `plans/run1.json` ... `run4.json` | points per channel and scrambling, seeds, version of the sampler |
| `data/samplers_first.tar.xz`, `samplers_second.tar.xz` | channels, weights and fitted densities of the two versions of the sampler |
| `data/sobol.json` | direction numbers of the quasi-random sequences |
| `data/runs.tar.xz` | sums per channel and scrambling of the four runs |
| `data/product_bias.json` | bias of the products of counterterms: draws per channel and results |
| `plans/uv_mass_1.json`, `uv_mass_2.json`, `uv_mass_repeat.json` | points of the tests with another UV mass and another scale |
| `data/tests.tar.xz` | sums per channel and scrambling of these tests |
| `data/graph_kinds.json` | loop in a gluon line and kind of two-loop UV counterterm of every graph |
| `data/channel_lists.tar.xz` | channels before any fit |
| `reference.json` | value, error and the 8 independent estimates of every graph |
| `distributions.typ`, `distribution*.py`, `observables.py`, `observables.json`, `event_histograms.py`, `plans/distribution_*.json` | distributions with the usual scaling |
| `data/distributions.npz`, `data/lo_nlo.json` | their results, and the LO and NLO distributions |
| `check_methods.py`, `check_edges.py`, `check_derivatives.py`, `check_top_pairs.py` | tests of these distributions |
| `higgs.typ`, `higgs*.py`, `plan_higgs.py`, `plans/higgs_*.json` | distributions in the Higgs momentum with a special scaling |
| `data/higgs*.npz`, `data/higgs_lo_nlo.json`, `data/analysis_HwU_tth.f` | their results, the LO and NLO distributions, and the MadGraph analysis for both methods |
| `first_sampler.patch` | turns the sampler of this branch into its first version, which computed about 70 % of the points |
| `sampler_tool/` | fit, pruning and normalisation test of the sampler files (Rust) |

## Repeat the sum from the stored runs

Needs only Python with numpy:

    python combine.py run1 run2 run3 run4 --compare reference.json
    python combine.py run1 run2 run3 run4:GL286,GL302,GL638

Both print the sum of the runs, the bias and the corrected sum. The sum of the runs in the second line is the value quoted before.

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

`--graphs GL134,GL638` restricts a command to some graphs; `combine.py` takes `run4:GL134,GL638` instead. Run 1 takes 164
core-hours, run 2 42, run 3 194 and run 4 about 170. These are sums of the running times of all threads; run 4 counted 229,
because the machine was overloaded. Run 3 and run 4 continue the sequences of points of run 1 and run 2. A graph needs up to 6 GB.

`python product_bias.py $TTH_WORK/bias.json` repeats the measurement of the bias (18 core-hours); it needs `gammaloop_second` only.

A quick test repeats parts of the stored runs and compares them channel by channel:

    python generate.py --graphs GL134,GL612
    python check_run.py run1 --graphs GL134,GL612 --draws 100000

Done on 30 December with states and programs made from this branch: GL086, GL134, GL142, GL236, GL592 and GL612 of run 1,
GL086, GL448 and GL592 of run 2 and GL086, GL142, GL236, GL448, GL592 and GL612 of run 4 accept the same points as the stored
runs. The sums of the channels agree to 2e-10 or better (median of a graph). The largest difference is 1e-3, in small channels of
GL448; in the one that was examined, rounding had spoilt one point of the stored run. The complete runs of GL134 and GL142 give the
stored values to 13 digits. The stored runs used Symbolica 3.0.2, this branch 3.1.0.

## Products of counterterms

A cut with a loop on each side has products L R of a left and a right threshold counterterm. GammaLoop shares the start points of
the counterterm rays between neighbouring cuts, so that the poles of these cuts cancel. Through the thresholds of the other
cuts, the start point of each side can depend on the loop momentum of the other side. A counterterm integrates to zero only around
a fixed start point, so the integral of L R is then not zero. The effect is small in every graph (0.5 % of GL297, 0.1 % of
GL638, GL168 and GL677, less in the others), but it is 8 % of the sum, because the graphs cancel by a factor of 260.

`GL_PRODUCT=bias` evaluates what has to be subtracted, (L - L') (R - R'). L' and R' use the start points of the cut's own thresholds, which
depend on the cut momenta only. `GL_PRODUCT=exact` replaces L R by L' R + L R' - L' R', where every term integrates to zero. Both
modes work in GammaLoop's ordinary evaluation, not in the recorded one. The runs used neither; the bias is subtracted afterwards.

Tests of these statements (scripts not included):

- Without random numbers, by quadrature: the difference of the counterterms without and with an envelope integrates to zero along
  every ray from a start point, at most 3e-5 of the integral of its absolute value (882 rays in 134 graphs). A product integrated along a ray
  on each side gives zero as well if the start points do not depend on the other loop (GL138 and GL162, 4e-8).
- The bias does not depend on L' and R': start points moved by 15 GeV give +1.84(11)e-7 instead of +1.64(4)e-7 pb for GL297.
- shared - exact = bias holds point by point to rounding, and `product_bias.py` with the program of this branch gives the stored result of GL612.
- With GammaLoop's default settings, where the start point is the origin if it lies inside all thresholds, the bias of GL297 is
  +1.5(3)e-7 pb. GL168, GL568 and GL638 have none within 4e-9 pb there.

## Tests with another UV mass and another scale

    python uv_mass.py
    python scale.py

evaluate the stored sums (31 December, new random numbers). 140 graphs have UV counterterms; the other 26 depend neither on the UV
mass nor on the scale. The core-hours include the check of the largest samples in arbitrary precision.

| test | result |
|---|---|
| UV mass 100 instead of 50 GeV, same points (229 core-hours) | the sum changes by -5.2(4.6)e-8 pb, zero is expected; the 72 graphs with a two-loop UV counterterm by -2.8(3.1)e-8, the other 68 by -2.4(3.4)e-8 |
| repeat of five graphs that stood out, with new random numbers (18 core-hours) | GL009, GL056, GL232 and GL248 (top loop in the gluon line of a top self-energy) changed by -1.71(43)e-8 pb in the first test and by +0.17(8)e-8 in the repeat: the deviation was a fluctuation |
| scale 182.4 instead of 91.2 GeV, same points (75 core-hours with the next one) | +94.88(7)e-6 pb, the renormalisation group requires +94.79(1)e-6 |
| scale 45.6 instead of 91.2 GeV | -59.49(7)e-6 pb, required -59.39(1)e-6 |

The graphs with a light-quark loop, a top loop, a gluon or ghost loop in a gluon line and all others agree with the renormalisation
group separately, within 1.5 sigma. The NLO correction needed for this comparison comes from MadGraph5_aMC, see `scale.py`.

Neither test sees a wrong constant in a UV counterterm, because such a constant depends neither on the UV mass nor on the scale.

To repeat the tests, run the same plans with other settings:

    for part in uv_mass_1 uv_mass_2 uv_mass_repeat; do
        python produce.py plans/$part.json $TTH_WORK/$part/uv50
        python produce.py plans/$part.json $TTH_WORK/$part/uv100 --setting general.m_uv=100.0
    done
    python uv_mass.py $TTH_WORK/uv_mass_1 $TTH_WORK/uv_mass_2
    python produce.py plans/uv_mass_1.json $TTH_WORK/mu182 --setting general.mu_r=182.376
    python produce.py plans/uv_mass_1.json $TTH_WORK/mu46 --setting general.mu_r=45.594
    python scale.py $TTH_WORK/uv_mass_1/uv50 $TTH_WORK/mu182 $TTH_WORK/mu46

`check_run.py scale/mu46 --graphs GL612` repeats a part of a stored test. Done on 31 December for GL086, GL236, GL448 and GL612 with the
UV mass 100 GeV and the scale 45.6 GeV: the same points are accepted, the sums of the channels agree to 3e-12 (largest median of a graph;
largest single difference 1.2e-4, in a small channel of GL448).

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
  them. Only `momentum/flow.rs` and `replay/observables.rs` have unit tests. The older files of the new code
  are not formatted, and nothing was checked with Clippy as CONTRIBUTING.typ asks. The existing unit tests of `gammalooprs` pass as far as they run without a Symbolica licence.
- Next to a gluon of about 1e-6 GeV even double-double values can be wrong by many orders of magnitude. Since January such points are
  recognised by their binary64 value (more than 1e8 times the mean) and evaluated in arbitrary precision at once. The stored runs were
  made before, when only the largest samples were repeated in arbitrary precision. `common.py` refuses a run whose list of largest samples ends before the wrong values do. This happened in run 4 for
  GL224 and GL490, where an earlier version of the plan gave one channel far too many draws. Both graphs were repeated with the
  sizes in `plans/run4.json`.
- A recording finds the start points of the counterterm rays by their values. Until January two start points with exactly the same
  value were taken for one. This gave wrong weights in GL596 with a fixed Higgs momentum. The stored runs are not affected: parts of
  all four runs, repeated after the correction for the eight graphs where such values occur (GL076, GL358, GL382, GL438, GL474, GL490,
  GL524, GL554), give the same sums.
- `GL66_REST=1` (a gluon at rest in the start point) and the envelope of the threshold counterterms are chosen per graph,
  see `rest` and `damper` in the sampler files.
