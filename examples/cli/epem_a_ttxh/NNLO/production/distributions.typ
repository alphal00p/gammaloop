= Distributions with the usual scaling

Same process, graphs and parameters as in `README.md`. All loop momenta scale
about zero as usual, `k -> t k`. The method works for any process and for every
observable that the threshold counterterms allow (see "Which observables").
`higgs.typ` describes a second method for the Higgs boson only, with a special
scaling. The two test each other.

*Result, 1 January 2027 (134 core-hours): the NNLO correction in bins of the
Higgs momentum, with errors of 0.02 to 0.04 % of LO between 30 and 140 GeV.* It
is preliminary for two reasons:

- The bias of the products of counterterms (see `README.md`) is not subtracted
  yet, in neither column of the table. With the special scaling, where it is
  known, it is 0.02 to 0.15 % of LO below 120 GeV and smaller above.
- The two methods agree less well than they should: chi2 is 37 for the 17 bins,
  which has a probability of 0.3 %. The largest deviations are -0.12 % of LO
  (3.4 sigma) between 110 and 120 GeV and +0.42 % (2.9 sigma) between 150 and
  160 GeV. With identical smooth edges on both data sets the probability is 4 %.
  Neither the form of the edges nor the biases measured so far explain this.
  GL297 deviates most.

#table(
  columns: 4,
  align: (left, right, right, right),
  table.header([Higgs momentum (GeV)], [NNLO correction (1e-6 pb)], [NNLO correction (% of LO)], [special scaling (% of LO)]),
  [0-10], [-0.0490(26)], [-5.29(28)], [-5.07(42)],
  [10-20], [-0.3280(68)], [-5.21(11)], [-4.92(14)],
  [20-30], [-0.8643(82)], [-5.215(49)], [-5.149(80)],
  [30-40], [-1.5971(95)], [-5.187(31)], [-5.161(51)],
  [40-50], [-2.421(15)], [-5.078(31)], [-5.104(42)],
  [50-60], [-3.320(19)], [-5.029(29)], [-4.983(37)],
  [60-70], [-4.099(22)], [-4.842(26)], [-4.819(32)],
  [70-80], [-4.829(25)], [-4.738(24)], [-4.807(29)],
  [80-90], [-5.290(31)], [-4.515(26)], [-4.584(26)],
  [90-100], [-5.560(34)], [-4.295(26)], [-4.367(27)],
  [100-110], [-5.555(35)], [-4.015(25)], [-3.976(27)],
  [110-120], [-5.147(36)], [-3.602(25)], [-3.474(26)],
  [120-130], [-4.174(33)], [-2.923(23)], [-2.866(28)],
  [130-140], [-2.436(49)], [-1.769(35)], [-1.710(30)],
  [140-150], [+0.538(77)], [+0.425(61)], [+0.397(34)],
  [150-160], [+5.84(15)], [+5.46(14)], [+5.042(56)],
  [160-172.8], [+42.59(15)], [+52.08(18)], [+52.10(17)],
  [all], [+3.293(66)], [+0.2228(45)], [+0.207(12)],
)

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
  0.01 % of LO for a known spectrum of the same shape (`check_edges.py`). A
  wider window gives smaller errors, but with 80 GeV this systematic error is
  already as large as the statistical one.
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

The last two assume less, and their errors are up to twelve times larger. They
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
  [`check_edges.py`, `check_derivatives.py`, `check_top_pairs.py`],
  [tests, see below],
)

These commands use the stored results, `data/distributions.npz`:

```sh
python distribution.py
python distribution.py --observable higgs_cosine
python distribution.py --observable higgs_transverse --edges 0,20,40,60,80,100,120,140,160,180 -o transverse.json
python distribution.py --sharp
python check_edges.py
```

To repeat the runs, generate the states as described in `README.md`; only
`gammaloop_second` is needed.

```sh
python produce.py plans/distribution_1.json $TTH_WORK/distribution_1 --workers 8 --threads 5 --observables observables.json
python produce.py plans/distribution_2.json $TTH_WORK/distribution_2 --workers 7 --threads 5 --observables observables.json
python distribution.py $TTH_WORK/distribution_1 $TTH_WORK/distribution_2
python distribution_bias.py $TTH_WORK/distribution_product_bias
```

The filling in the runs is in
`crates/gammalooprs/src/integrands/process/replay/observables.rs`. GammaLoop's
ordinary events carry the weights `w_c1` and `w_c2` as additional weights
`observable_derivative:1` and `observable_derivative:2`.

== Tests

#table(
  columns: (2fr, 3fr),
  align: left,
  table.header([test], [result]),
  [all bins against the special scaling, 166 graphs, both before the subtraction
    of the bias],
  [momentum: chi2 37 for 17 bins, see above. Mean square of the deviations in
    units of the errors 0.8 for the transverse momentum (9 bins) and 0.5 for the
    cosine (10 bins)],
  [`check_edges.py`: fitted edges for LO times the known terms for slow tops],
  [systematic error of the bins at most 0.008 % of LO for the momentum and 0.014
    % for the transverse momentum with a window of 60 GeV, 0.022 and 0.047 %
    with 80 GeV],
  [fitted edges against local ones (`--units 36`) in the same runs],
  [chi2 15 for 16 independent combinations of the bins of the momentum, 8 for 14
    of the transverse momentum],
  [fitted edges against `--sharp` in the same runs],
  [chi2 24 for 16 (momentum), 11 for 15 (transverse momentum) and 10 for 9
    (cosine)],
  [sum of the bins],
  [+3.293(66)e-6 pb, runs 1 to 4 give +3.266(27)e-6 before the subtraction of
    the bias],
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
- The fitted edges need the powers of the phase space at both ends of the
  distribution (`fit` in `observables.json`) and a window for which the
  distribution is smooth enough. Other windows, `--units` and `--sharp` test
  this.
