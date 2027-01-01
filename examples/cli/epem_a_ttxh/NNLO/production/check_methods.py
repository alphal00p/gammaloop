"""The two methods for the Higgs momentum against each other, and two independent runs of the same method.

check_methods.py [--trials 1000]

Uses the stored results of distribution.py and higgs.py. The first run with the usual scaling consists of
plans/distribution_1.json and its continuation distribution_2.json. The independent one, distribution_3.json, has
other random numbers. The bias of the products of counterterms is subtracted where the methods differ.

The special scaling (higgs.py) is compared with its sharp bins, and with the same smooth edges on both data sets. For
the second comparison every spline gets its mean value in the cells of higgs.py. The last cell, from 170 GeV to the end
of the spectrum, is filled with the spectrum of check_edges.py. The special scaling alone, sharp bins against smooth ones,
shows how much its own noise contributes to the first comparison.

For every comparison the script prints the differences in % of LO and in units of their errors, chi2 with the full
covariance matrix, and how often simulations give a larger chi2 or a larger deviation in any bin. The usual tables do not
hold here: covariances estimated from 8 scramblings make chi2 larger. The same follows for the bins of all single graphs.
"""

import argparse
import json

import numpy as np

import distribution
import higgs
from check_edges import spectrum
from common import HERE
from distribution_lo import lower_orders
from higgs_path import LARGEST
from observables import cardinal, fitted_steps, matrix

NAME, SCRAMBLINGS = "higgs_momentum", 8


def planned(graphs, plan):
    """The runs with the seeds of a plan."""
    items = json.loads((HERE / "plans" / plan).read_text())["graphs"].items()
    return {
        graph: [run for run in graphs[graph] if run.key[1] == item["seed"]]
        for graph, item in items
    }


def usual(graphs, rows):
    """{graph: [(value, covariance) of every sequence of points]}, weighted with the numbers of points."""
    found = {}
    for graph, runs in graphs.items():
        points, found[graph] = sum(run.points for run in runs), []
        for run in runs:
            estimates, covariance = run.bins(NAME, rows)
            weight = run.points / points
            found[graph].append((weight * estimates.mean(0), weight**2 * covariance))
    return found


def special(graphs, cells, rows):
    """The same for the special scaling. `rows` are the bins as functions of the cells, given by their edges."""
    found = {}
    for graph, runs in graphs.items():
        value, covariance, _ = higgs.distribution({graph: runs}, "momentum", cells)
        found[graph] = [(rows @ value, rows @ covariance @ rows.T)]
    return found


def averages(definition, cells):
    """Mean values of the splines in the cells of higgs.py: an array [spline, cell]."""
    intervals = definition["splines"]["intervals"]
    width = definition["splines"]["high"] / intervals
    knots = np.append(np.arange(intervals) * width, LARGEST)
    momenta, size, correction, _ = spectrum(
        np.unique(np.append(knots, cells[:-1]).round(9))
    )
    size = np.where(momenta > cells[-2], size * correction, size)
    values = cardinal(momenta[:, None] / width - np.arange(intervals + 3) + 3)
    means = np.zeros((len(cells) - 1, intervals + 3))
    np.add.at(means, np.digitize(momenta, cells) - 1, size[:, None] * values)
    return (means / means.sum(1, keepdims=True)).T


def chi2(difference, covariance):
    """chi2 and the number of independent bins, because smooth bins can be nearly dependent."""
    size, vectors = np.linalg.eigh(covariance)
    good = size > 1e-4 * size[-1]
    return ((difference @ vectors)[good] ** 2 / size[good]).sum(), good.sum()


def largest(difference, covariance):
    return np.abs(difference / np.sqrt(np.diag(covariance))).max()


def flat(terms):
    """Graphs, values and covariances of all contributions to a sum of `terms`."""
    parts = [
        (graph, sign * value, covariance)
        for sign, graphs in terms
        for graph, runs in graphs.items()
        for value, covariance in runs
    ]
    return tuple(np.array(part) for part in zip(*parts))


def simulations(covariances, trials, seed=1):
    """Estimates of zero from 8 scramblings: means, and deviations whose squares add up to the covariances."""
    size, vectors = np.linalg.eigh(covariances)
    roots = vectors * np.sqrt(np.maximum(size, 0) * SCRAMBLINGS)[:, None]
    generator = np.random.default_rng(seed)
    for _ in range(trials):
        draws = generator.standard_normal((len(roots), SCRAMBLINGS, len(roots[0])))
        draws = np.einsum("gij,gsj->gsi", roots, draws)
        mean = draws.mean(1)
        moved = (draws - mean[:, None]) / np.sqrt(SCRAMBLINGS * (SCRAMBLINGS - 1))
        yield mean, moved


def compare(label, terms, lo, trials):
    """Print the sum of `terms`, a list of (sign, {graph: [(value, covariance)]}), which should be zero."""
    _, values, covariances = flat(terms)
    values, covariances = values / lo, covariances / np.outer(lo, lo)
    difference, covariance = values.sum(0), covariances.sum(0)
    (found, number), most = (f(difference, covariance) for f in (chi2, largest))
    larger = np.zeros(2)
    for mean, moved in simulations(covariances, trials):
        moved = moved.reshape(-1, len(lo))
        trial = mean.sum(0), moved.T @ moved
        larger += chi2(*trial)[0] > found, largest(*trial) > most
    larger *= 100 / trials
    print(label)
    print("  % of LO", *(f"{100 * x:+6.2f}" for x in difference))
    error = np.sqrt(np.diag(covariance))
    print("  sigma  ", *(f"{x:+6.1f}" for x in difference / error))
    print(
        f"  chi2 {found:.1f} for {number} bins, {larger[0]:.1f} % are larger; ", end=""
    )
    print(f"largest {most:.1f} sigma, {larger[1]:.1f} % are larger", flush=True)


def single(terms, trials):
    """Print how the differences of the single graphs are distributed."""
    names, values, covariances = flat(terms)
    graphs, owner = np.unique(names, return_inverse=True)

    def summary(values, variances):
        sums = np.zeros((2, len(graphs), values.shape[1]))
        np.add.at(sums[0], owner, values)
        np.add.at(sums[1], owner, variances)
        squares = sums[0] ** 2 / sums[1]
        return squares.mean(), squares.max()

    found = summary(values, np.diagonal(covariances, axis1=1, axis2=2))
    trial = np.array(
        [
            summary(mean, (moved**2).sum(1))
            for mean, moved in simulations(covariances, trials)
        ]
    )
    larger = 100 * np.mean(trial > found, axis=0)
    print(f"  {len(graphs)} single graphs: mean square in units of the ", end="")
    print(f"errors {found[0]:.2f}, expected {trial[:, 0].mean():.2f}, ", end="")
    print(f"{larger[0]:.1f} % are larger; largest {found[1] ** 0.5:.1f} ", end="")
    print(f"sigma, {larger[1]:.1f} % are larger", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=1000)
    trials = parser.parse_args().trials
    definition = json.loads((HERE / "observables.json").read_text())[NAME]
    edges = np.array(definition["bins"]["edges"], float)
    lo = lower_orders(NAME, edges)[0]
    steps = fitted_steps(definition, edges)
    rows = matrix(definition, edges, steps, everything=True)
    graphs, bias = distribution.read([distribution.STORED])
    first = usual(planned(graphs, "distribution_1.json"), rows)
    second = usual(planned(graphs, "distribution_3.json"), rows)
    everything, shift = usual(graphs, rows), (-1, usual(bias, rows))
    fixed, fixed_bias = higgs.read([HERE / "data" / "higgs.npz"])
    unit = np.eye(len(lo))
    sharp = [(-1, special(fixed, edges, unit)), (1, special(fixed_bias, edges, unit))]
    smooth = []
    for sign, data, last in ((-1, fixed, 170), (1, fixed_bias, 160)):
        cells = np.append(np.arange(0, last + 1, 1.25), edges[-1])
        bins = (steps[:-1] - steps[1:]) @ averages(definition, cells)
        smooth.append((sign, special(data, cells, bins)))
        if data is fixed:
            inside = (cells[:-1] >= edges[:-1, None]) & (cells[1:] <= edges[1:, None])
            scatter = [(1, special(data, cells, inside - bins))]
    print("bins from", *(f"{edge:g}" for edge in edges[:-1]), "GeV")
    for name, data in (
        ("first run", first),
        ("independent run", second),
        ("all runs", everything),
    ):
        for label, other in (("sharp bins", sharp), ("same smooth edges", smooth)):
            terms = [(1, data), shift, *other]
            compare(f"{name} - special scaling, {label}", terms, lo, trials)
            if other is smooth:
                single(terms, trials)
    label = "special scaling alone, sharp bins - same smooth edges"
    compare(label, scatter, lo, trials)
    terms = [(1, second), (-1, first)]
    compare("independent run - first run", terms, lo, trials)
    single(terms, trials)


if __name__ == "__main__":
    main()
