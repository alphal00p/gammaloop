= Distributions with the usual scaling

Same process, graphs and parameters as in `README.md`. All loop momenta scale
about zero as usual, `k -> t k`. The method works for any process and for every
observable that the threshold counterterms allow (see "Which observables").
`higgs.typ` describes a second method for the Higgs boson only, with a special
scaling. The two test each other, and they agree.

*Result, 1 January 2027 (257 core-hours): the NNLO correction in bins of the
Higgs momentum, with errors of 0.013 to 0.024 % of LO between 30 and 140 GeV.*
The bias of the products of counterterms (see `README.md`) is subtracted in both
columns of the table. With the usual scaling it is 0.1 % of LO in the first bin,
falls to 0.01 % at 110 GeV and is smaller above. Its measurement took another 43
core-hours.

#table(
  columns: 4,
  align: (left, right, right, right),
  table.header([Higgs momentum (GeV)], [NNLO correction (1e-6 pb)], [NNLO correction (% of LO)], [special scaling (% of LO)]),
  [0-10], [-0.0478(19)], [-5.16(20)], [-5.16(42)],
  [10-20], [-0.3320(52)], [-5.277(82)], [-5.00(14)],
  [20-30], [-0.8679(61)], [-5.237(37)], [-5.210(80)],
  [30-40], [-1.6121(74)], [-5.235(24)], [-5.217(51)],
  [40-50], [-2.457(10)], [-5.152(21)], [-5.152(42)],
  [50-60], [-3.313(12)], [-5.017(18)], [-5.024(37)],
  [60-70], [-4.148(13)], [-4.901(15)], [-4.858(32)],
  [70-80], [-4.866(16)], [-4.775(15)], [-4.846(29)],
  [80-90], [-5.331(18)], [-4.550(15)], [-4.611(26)],
  [90-100], [-5.623(18)], [-4.344(14)], [-4.395(27)],
  [100-110], [-5.563(21)], [-4.021(15)], [-3.996(27)],
  [110-120], [-5.093(19)], [-3.565(13)], [-3.492(26)],
  [120-130], [-4.097(18)], [-2.870(13)], [-2.878(28)],
  [130-140], [-2.391(25)], [-1.736(18)], [-1.720(30)],
  [140-150], [+0.457(39)], [+0.361(31)], [+0.391(34)],
  [150-160], [+5.574(70)], [+5.215(65)], [+5.039(56)],
  [160-172.8], [+42.805(71)], [+52.345(87)], [+52.10(17)],
  [all], [+3.093(53)], [+0.2092(36)], [+0.185(12)],
)

== Do the two methods agree?

Yes. The first run with the usual scaling seemed to disagree with the special
scaling, but this was a statistical fluctuation. `check_methods.py` shows it
with the stored results. The percentages are the fractions of simulated runs
with a larger chi2.

#table(
  columns: 3,
  align: (left, right, right),
  table.header([run with the usual scaling], [chi2 against the sharp bins of the special scaling], [chi2 with the same smooth edges on both data sets]),
  [first run, 134 core-hours], [38.5 for 17 (0.5 %)], [29.0 for 16 (6 %)],
  [independent run, 116 core-hours], [26.4 for 17 (8 %)], [17.7 for 16 (38 %)],
  [all runs], [33.1 for 17 (2 %)], [20.5 for 16 (24 %)],
)

- In the first run the bin from 110 to 120 GeV deviated by -0.12 % of LO (3.2
  sigma) and the one from 150 to 160 GeV by +0.42 % (2.8 sigma). In the
  independent run, with the same program and other random numbers, these
  deviations are -0.04 and +0.09 %, and no bin deviates by more than 1.8 sigma.
- The two deviations belong together. With smooth edges a point contributes to
  several bins, so their noise is correlated, for these two bins by -0.6.
- A smaller part of the two deviations, -0.05 and +0.09 %, is noise of the
  special scaling. It is present in all comparisons with its sharp bins, which
  scatter about its own smooth bins with chi2 27.7 for 15 (3 %).
- The fluctuation was a rare one. The two runs with the usual scaling differ by
  chi2 27.9 for 16 (5 %), and by 3.7 sigma between 120 and 130 GeV. Only 0.8 %
  of the simulated runs have a larger deviation in any bin.
- The errors are right. The differences of the single graphs between the two
  runs have a mean square of 1.23 in units of their errors, and 1.21 is
  expected. Between the two methods it is 1.19, as expected. No graph stands
  out.
- The average of all runs contains the first one, so a part of its fluctuation
  remains.

== Why histograms of events are not enough

A point has one event per cut, and the cuts have different final states. Two
things go wrong when the weights of the events are put into bins:

- Close to soft and collinear configurations two cuts have large weights of
  opposite sign. Their final states differ a little, and where the edge of a bin
  lies between them, the large weights do not cancel. These rare points dominate
  the error.
- In a cut with a repeated propagator the residue is a derivative with respect
  to `t`, and the observable depends on `t` as well. Its derivative is missing
  in the events. For a bin it would be a delta function at the edges. The bins
  of such a graph are then wrong. Only the sum over all graphs could be right,
  by gauge invariance. 83 of the 166 graphs have such cuts, those with a
  self-energy on a line that is cut.

Both only happen because a bin is not a smooth function of the observable. For
smooth functions the sum over the cuts is as regular as for the total cross
section, and the quasi-random points work as well as for the total.

== Method

The bins get smooth edges. A bin is then a smooth function `F` of the observable
`O`, and a point contributes

```text
sum over the cuts of [ w_c F(O) + w_c1 dF(O)/dt + w_c2 d^2F(O)/dt^2 / 2 ].
```

The last two terms exist only for repeated propagators. `w_c1` is the residue
with an additional factor `t - t*`, where `t*` is the scale of the cut, `w_c2`
the one with its square, and `O` is the observable for momenta scaled with `t`.

A smooth edge must not change the content of a bin. It is chosen so that the
content is exact for a class of distributions, which makes the assumption
explicit. There are three variants, all from the same stored sums:

- *Fitted edges* (default): exact if the distribution, divided by the phase
  space, is a cubic polynomial within a window around the edge. At the end of
  the spectrum, where the tops become slow, it may also contain the powers 1/v^2
  and 1/v of their velocity. With the window of 60 GeV the bins are exact to
  0.01 % of LO for a smooth spectrum that agrees with the result
  (`check_edges.py`). A wider window gives smaller errors, but with 80 GeV this
  systematic error is already as large as the statistical one.
- *Local edges* (`--units`): steps with a range of a few units, without
  knowledge about the ends. They also work close to points where the
  distribution itself is singular, if the unit is small compared to the distance
  from the edge to this point. They are not exact for edges within five units of
  the ends of the spectrum.
- *Sharp bins for the bounded part* (`--sharp`): events of a point that are
  close to each other form a group. With the sum `W` of their weights,
  `v_c = W |w_c| / sum |w|` is never larger in size than `W` and fills a bin
  with sharp edges. Only the rest `w_c - v_c`, which adds up to zero in the
  group, gets smooth edges. These are local ones: the rest alone is not
  distributed like the cross section, and fitted edges give wrong bins.

The last two assume less, and their errors are up to eleven times larger. They
serve as a test of the first.

The result of a fit is smooth, so neighbouring bins are correlated.
`distribution.py -o` writes the covariance matrix.

== Which observables

Where a threshold of one cut is another cut of the graph, for example if the
tops exchange a gluon after their production, the graphs here have no
counterterm for it: the singularities of the two cuts cancel. This needs equal
values of the observable in both cuts. It holds for the total cross section and
for everything that depends on the Higgs boson only, because the Higgs line is
the same in all cuts. It does not hold for the momentum of a top, or for the
mass of the two tops when gluons are emitted: the errors are then useless, up to
millions of per cent. Such observables need graphs with counterterms for these
thresholds too, and for these the damping of soft gluons of the branches
`smooth-moments-theta-sampling` or `feat/sharp-observable-sectoring`.

Observables that distinguish top and antitop must be averages over both (several
sets in `particles`), because GammaLoop evaluates only one of two charge
conjugate graphs.

== Scripts

#table(
  columns: (auto, 1fr),
  align: left,
  [`observables.json`], [definitions of the observables and of their bins],
  [`observables.py`], [smooth edges, and bins from the stored sums],
  [`produce.py --observables observables.json`],
  [runs with histograms of all these observables],
  [`distribution.py`], [bins, errors and covariance, relative to LO],
  [`distribution_bias.py`],
  [bias of the products of counterterms in the same histograms],
  [`distribution_lo.py`, `data/lo_nlo.json`], [LO and NLO from MadGraph5_aMC],
  [`plan_next.py --restart`, `plan_next.py`],
  [plans for first runs and for their continuation],
  [`event_histograms.py`],
  [the same filling for the events of GammaLoop's ordinary evaluation, for any
    process],
  [`check_methods.py`],
  [the two methods against each other, and two runs of the same method],
  [`check_edges.py`, `check_derivatives.py`, `check_top_pairs.py`],
  [tests, see below],
)

These commands use the stored results, `data/distributions.npz`:

```sh
python distribution.py
python distribution.py --observable higgs_cosine
python distribution.py --observable higgs_transverse --edges 0,20,40,60,80,100,120,140,160,180 -o transverse.json
python distribution.py --sharp
python check_methods.py
python check_edges.py
```

To repeat the runs, generate the states as described in `README.md`; only
`gammaloop_second` is needed.

```sh
python produce.py plans/distribution_1.json $TTH_WORK/distribution_1 --workers 8 --threads 5 --observables observables.json
python produce.py plans/distribution_2.json $TTH_WORK/distribution_2 --workers 7 --threads 5 --observables observables.json
python produce.py plans/distribution_repeat.json $TTH_WORK/distribution_repeat --workers 4 --threads 10 --observables observables.json
python produce.py plans/distribution_3.json $TTH_WORK/distribution_3 --workers 8 --threads 5 --observables observables.json
python distribution_bias.py $TTH_WORK/distribution_product_bias --graphs GL638 --scale 0.0625
python distribution_bias.py $TTH_WORK/distribution_product_bias
python distribution.py $TTH_WORK/distribution_{1,2,repeat,3,product_bias}
```

Plan 2 continues the sequences of points of plan 1, and both together are the
first run. Plan 3 is the independent run of all graphs.
`distribution_repeat.json` repeats the four graphs that deviated most in the
first run (GL014, GL238, GL297 and GL304). GL638 gets a sixteenth of the usual
points for its bias, because all of them would take 120 core-hours.

The filling in the runs is in
`crates/gammalooprs/src/integrands/process/replay/observables.rs`. GammaLoop's
ordinary events carry the weights `w_c1` and `w_c2` as additional weights
`observable_derivative:1` and `observable_derivative:2`.

== Tests

#table(
  columns: (2fr, 3fr),
  align: left,
  table.header([test], [result]),
  [`check_methods.py`: momentum against the special scaling, two independent
    runs against each other],
  [agreement, see above],
  [transverse momentum and cosine against the special scaling, all runs],
  [mean square of the deviations in units of the errors 1.2 (9 bins) and 0.5 (10
    bins)],
  [`check_edges.py`: fitted edges for a smooth spectrum that agrees with the
    result],
  [systematic error of the bins at most 0.005 % of LO for the momentum and 0.012
    % for the transverse momentum with a window of 60 GeV, 0.016 and 0.040 %
    with 80 GeV],
  [other windows in the same runs, momentum],
  [40 GeV: chi2 21 for 15 independent combinations of the bins. 80 GeV: 81 for
    14, its systematic error is visible.],
  [fitted edges against local ones (`--units 36`) in the same runs],
  [momentum: chi2 22 for 16, after subtraction of the error that the local edges
    are known to have at the end of the spectrum, -0.2 and +0.3 % of LO in the
    last two bins; transverse momentum: 12 for 14],
  [fitted edges against `--sharp` in the same runs],
  [momentum: chi2 22 for the 11 bins from 30 to 140 GeV. The first bin differs
    by 0.6(3) % and the last one by 0.5(2) % of LO, because the local edges of
    `--sharp` are not exact there. Transverse momentum: 14 for 15, cosine: 9 for
    9.],
  [sum of the bins], [+3.093(53)e-6 pb, runs 1 to 4 give +3.016(28)e-6],
  [sums of 3072 points each of GL014, GL244 and GL612, with and without
    histograms, and with the program from before this change],
  [identical in every digit],
  [single graphs against the special scaling, 1 million points each, bounded
    part sharp],
  [GL070, GL142, GL244, GL348, GL592 and GL612 agree, mean squares from 0.4 to
    1.5],
  [`check_derivatives.py GL244,GL014 --points 60`],
  [the weights obey the relation between two functions `h(t)` point by point,
    with first and second derivatives: largest relative deviation 8e-14. Without
    the additional weights the median deviation is 28 to 69 %.],
  [histograms of a run against `event_histograms.py`],
  [same bins to 1e-6 of their errors for GL612, and to 0.19 of their errors for
    GL244, where some points need arbitrary precision],
  [`check_top_pairs.py --points 3000000 --threads 2 --seed 7`: top momentum in
    e+ e- to top pairs at NLO, from ordinary events],
  [total correction 10.10(7) % of LO, known 10.06 %. Eight bins with local edges
    agree with the exact tree-level result: chi2/n 0.5 and 0.7 for units of 1
    and 2 GeV. With 5 GeV the bin next to the singular point is 15 % too large.],
  [Higgs distributions of this process at NLO from ordinary events, against
    MadGraph5_aMC (script not included, earlier form of the smooth edges)],
  [total +2.35(4)e-4 pb, MadGraph +2.364e-4 pb; chi2/n of the bins between 0.5
    and 1.0],
  [sharp bins for single events, 1 million points each (script not included)],
  [errors of typical bins 4 to 11 times those of the special scaling for GL070,
    GL244, GL348 and GL612, and wrong bins where propagators are repeated; no
    difference for GL134, GL142 and GL592],
)

The unit tests in `replay/observables.rs` compare the derivatives of the
observables and of the splines with finite differences, and check that the
filling keeps the total and the first moment of every group of events.

== Limits

- Selections (cuts on other variables) have the same problem as the edges of
  bins and need smooth edges as well. They are not implemented.
- GammaLoop's standard histograms do not use this method yet. Their option
  `misbinning_max_normalized_distance` gives all events of a group the same
  weight, without the rest. A copy of this rule, with a distance of half a bin,
  shifts bins of GL612 by up to 17 standard deviations of 1 million points.
- The fitted edges are made for the sum of all graphs. Near its end the spectrum
  of a single graph can rise more steeply or less. In the sum 76 % of the
  content above 170 GeV lies above 171.25 GeV, between the 74 % of LO/v^2 and
  the 77 % of all known terms. In the graphs with a self-energy on a top line it
  is 66 %, in those without repeated propagators 83 to 90 %. With the present
  errors this is not visible in the bins.
- The fitted edges need the powers of the phase space at both ends of the
  distribution (`fit` in `observables.json`) and a window for which the
  distribution is smooth enough. Other windows, `--units` and `--sharp` test
  this.
