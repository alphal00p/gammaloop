= Distribution in the Higgs momentum with a special scaling

Same process, graphs and parameters as in `README.md`. This method gives only
distributions in the momentum `|p|` of the Higgs boson, its transverse momentum
and the cosine of its angle to the beam, and it needs a start of the scaling
that exists only for this momentum and these graphs. `distributions.typ`
describes the general method, with the usual scaling and for any observable. The
two methods test each other, and they agree.

*Result, 1 January 2027 (219 core-hours): the NNLO correction is -5 % of LO for
slow Higgs bosons, changes sign at 143 GeV and grows to +52 % above 160 GeV,
where the tops become slow.* The small correction to the total cross section,
+0.2 %, is a cancellation between these regions.

#table(
  columns: 5,
  align: (left, right, right, right, right),
  table.header([Higgs momentum (GeV)], [LO (1e-6 pb)], [NLO correction (% of LO)], [NNLO correction (1e-6 pb)], [NNLO correction (% of LO)]),
  [0-10], [0.914], [+2.2], [-0.0478(39)], [-5.23(42)],
  [10-20], [6.292], [+2.0], [-0.3143(88)], [-4.99(14)],
  [20-30], [16.548], [+2.3], [-0.863(13)], [-5.218(80)],
  [30-40], [30.759], [+2.5], [-1.606(16)], [-5.223(51)],
  [40-50], [47.718], [+2.8], [-2.457(20)], [-5.149(42)],
  [50-60], [66.093], [+3.2], [-3.317(24)], [-5.019(37)],
  [60-70], [84.568], [+3.8], [-4.112(27)], [-4.863(32)],
  [70-80], [101.946], [+4.5], [-4.939(30)], [-4.844(29)],
  [80-90], [117.208], [+5.4], [-5.403(31)], [-4.609(26)],
  [90-100], [129.528], [+6.7], [-5.690(35)], [-4.393(27)],
  [100-110], [138.255], [+8.3], [-5.529(37)], [-3.999(27)],
  [110-120], [142.859], [+10.4], [-4.990(37)], [-3.493(26)],
  [120-130], [142.853], [+13.4], [-4.108(40)], [-2.876(28)],
  [130-140], [137.659], [+17.6], [-2.369(42)], [-1.721(30)],
  [140-150], [126.354], [+24.3], [+0.494(43)], [+0.391(34)],
  [150-160], [106.976], [+36.4], [+5.386(59)], [+5.035(56)],
  [160-172.8], [81.736], [+85.0], [+42.60(14)], [+52.12(17)],
  [all], [1478.3], [+16.0], [+2.74(17)], [+0.185(12)],
)

The errors are statistical. LO and NLO contain the MS-bar Yukawa coupling, like
the NNLO correction. The known terms for slow tops, which go like 1/v^2 and 1/v
with their velocity v, describe the growth at the end of the spectrum
(`higgs_threshold.py`). Fixed-order results are not reliable in the last bins.

== Method

Usually all loop momenta of a point scale about zero until the energies of a cut
add up to 600 GeV. Every cut then has its own Higgs momentum, and large terms
that cancel between two cuts can end up in different bins. Here the scaling
leaves the Higgs momentum p unchanged. It starts where the massless lines are at
rest and the tops have -p/2 each; this point lies inside the energy surfaces of
all cuts. All cuts of a point then have the same p, and its complete weight
fills one bin:

- Nothing cancels between different bins, so the errors per bin are as small as
  for the total. With GammaLoop's events they are about 15 times larger in GL612
  and up to 600 times larger in GL244, for the same number of points.
- The derivative in a cut with a repeated propagator does not act on the
  observable. With the usual scaling it does, and events do not contain this
  term. In graphs with a massless loop in a gluon line their bins are then wrong
  (GL070, GL244 and GL348: up to 6 sigma with 1.5 million points, with the right
  total). Only the sum of all graphs is right, by gauge invariance.

At the end of the spectrum, 172.8 GeV, the tops have almost no relative
momentum. Their energies hardly change along this path, and cuts with a repeated
propagator get large weights of both signs. Above a limit P the path therefore
starts from the configuration with the Higgs momentum P, and p scales as well.
It stays above P and keeps its direction, so the sum over all p > P is exact,
but it cannot be divided into bins. The main runs have P = 160 GeV. Separate
runs with P = 170 GeV, which only draw points with p > 160 GeV, resolve the
rest.

GL362, GL558 and GL654 have no common starting point, because two different
gluons are cut together with the Higgs boson. They use GammaLoop's events with
the usual scaling. Their part of the errors is small.

The bias of the products of counterterms (see `README.md`) depends on the path.
It was measured again, per bin, and is subtracted.

The code is in `crates/gammalooprs/src/momentum/flow.rs` and in the sampler. The
switch is `GL_LU_FLOW=s1,..;a1,..;P` with the Higgs momentum `p = sum s_i k_i`,
the start `a_i p` of every loop momentum and the limit P in GeV. The scripts set
it for samplers with `_higgs` in their name: `first_higgs160`,
`second_higgs160`, and `first_higgs170from160` for the end of the spectrum.
`common.py` makes these files from the usual samplers.

== Scripts

#table(
  columns: (auto, 1fr),
  align: left,
  [`higgs.py`],
  [distributions with LO and NLO from the stored results or from run folders;
    writes JSON and HwU files],
  [`higgs_path.py`], [path, bins and sampler files],
  [`higgs_events.py`],
  [the three graphs with GammaLoop's events; also a test of the path for other
    graphs],
  [`higgs_bias.py`], [bias of the products of counterterms per bin],
  [`higgs_lo.py`],
  [LO by quadrature, NLO from histograms of MadGraph5_aMC made with
    `data/analysis_HwU_tth.f`],
  [`higgs_scale.py`], [test of the scale dependence in every bin],
  [`higgs_threshold.py`],
  [test of the end of the spectrum against the known terms for slow tops],
  [`plan_higgs.py`, `plan_next.py --higgs`],
  [plans for more points and for first runs],
)

```sh
python higgs.py
python higgs.py --quantity transverse --edges 0,20,40,60,80,100,120,140,160,180 --hwu transverse.HwU
python higgs_scale.py
python higgs_threshold.py
```

use the stored results. Edges are multiples of 1.25 GeV, and of 0.05 for the
cosine.

To repeat the runs, generate the states as described in `README.md`; only
`gammaloop_second` is needed.

```sh
python produce.py plans/higgs_1.json $TTH_WORK/higgs_1 --workers 8 --threads 5
python produce.py plans/higgs_end_1.json $TTH_WORK/higgs_end_1 --workers 8 --threads 5
python higgs_events.py plans/higgs_events.json $TTH_WORK/higgs_events
python higgs_bias.py $TTH_WORK/product_bias
python produce.py plans/higgs_2.json $TTH_WORK/higgs_2 --workers 8 --threads 5
python higgs.py $TTH_WORK/higgs_1 $TTH_WORK/higgs_2 $TTH_WORK/higgs_end_1 $TTH_WORK/higgs_events $TTH_WORK/product_bias
python produce.py plans/higgs_scale.json $TTH_WORK/higgs_mu182 --setting general.mu_r=182.376
python higgs_scale.py $TTH_WORK/higgs_1 $TTH_WORK/higgs_mu182
```

== Tests

#table(
  columns: (2fr, 3fr),
  align: left,
  table.header([test], [result]),
  [sum of all bins against runs 1 to 4, each graph],
  [163 graphs: mean square of the deviations 1.1 in units of the errors, largest
    2.9 sigma (GL650)],
  [sum of all graphs],
  [+2.74(17)e-6 pb, runs 1 to 4 give +3.016(28)e-6: 1.6 sigma],
  [bins against GammaLoop's events with the usual scaling],
  [GL134, GL142, GL592 and GL612 agree (mean square of the deviations 0.7, 0.5,
    1.5 and 1.1)],
  [bins against the method with the usual scaling (`check_methods.py`)],
  [agreement: chi2 26 for 17 bins with the independent run of that method (8 %)
    and 33 with all its runs (2 %); the differences of the single graphs are as
    large as their errors predict. The disagreement with its first run was a
    fluctuation, see `distributions.typ`.],
  [GL014, GL238, GL297 and GL304 repeated with other random numbers (22
    core-hours, `plans/higgs_repeat.json` and `higgs_end_repeat.json`, not part
    of the results)],
  [mean square of the deviations 1.0 for the sum of the four graphs and 1.7 for
    the single graphs, 1.2 is expected],
  [another limit P (60 to 170 GeV)],
  [the totals of the graphs tested do not change],
  [scale 182.4 instead of 91.2 GeV, a quarter of the points],
  [the change agrees with the renormalisation group in nine bins (mean square
    1.05, 1 % of the change in most bins). Its sum over the bins is 2.4 sigma
    low. GL512 and GL632, which contribute a third of this, agree with the usual
    scaling within 0.5 sigma when they have ten times more points.],
  [end of the spectrum],
  [the NNLO correction minus the known terms for slow tops is smooth: 22.5,
    22.1, 20.6, 19.7, 18.0, 14.4(4) and 6(1) times (alpha_s/pi)^2 LO in the bins
    100-110, 110-120, ..., 150-160 and 160-172.8 GeV],
  [LO],
  [the quadrature gives the LO cross section to 10 digits, and its bins agree
    with MadGraph],
  [recorded against ordinary evaluation],
  [600 random points in each of the 163 graphs: larger differences than 1e-3 of
    the value and 1e-4 of the mean weight in 67 points, without effect on the
    sums],
  [unit tests in `flow.rs`],
  [the Jacobian of the path against a numerical determinant, derivatives, and
    the composition of two scalings],
)

== Limits

- Above 170 GeV the distribution in `|p|` is one bin. The transverse momentum
  there is distributed like LO divided by the square of the velocity of the
  tops, see `higgs.py`.
- Bins narrower than 1.25 GeV need new runs, because only the sums of the cells
  are kept.
- The distribution of another particle needs another path, with a start that
  keeps the momentum of that particle.
- `GL_LU_FLOW` does not work together with prepared cut hosts
  (`prepared_lu_hosts`); the program stops with an error.
