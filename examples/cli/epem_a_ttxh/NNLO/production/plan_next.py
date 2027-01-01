"""Plan the continuation of finished runs to a smaller error of the sum.

plan_next.py ERROR OUT.json RUN ... [--restart SEED | --higgs SEED]

With --restart the plan is for new runs with other points. The numbers of points come from the spreads in the
given runs, and graph number i gets the seed SEED + i. With --higgs these runs keep the Higgs momentum
fixed (higgs_path.py).

The numbers of points follow from the measured spreads and times of all channels, so that the
error of the sum is smallest for the CPU time. Where a graph has several independent runs, the one
with the smallest squared error per CPU time is continued.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from common import read_runs, sampler_file
from higgs_path import LIMIT

DRAW = 3e-6  # seconds for a draw that gives no point


class Costs:
    """Squared spread and time per draw of every channel of one graph."""

    def __init__(self, estimate):
        self.used = estimate.draws > 0
        self.weights = estimate.weights
        self.scramblings = estimate.scramblings
        self.have = np.round(estimate.draws / estimate.scramblings).astype(int)
        # Eight scramblings give a noisy variance per channel. Half of it is replaced by the
        # variance of random points divided by the measured gain of the graph.
        gain = np.clip(
            (estimate.random_error / max(estimate.channel_error, 1e-300)) ** 2, 0.7, 20
        )
        self.square = np.where(
            self.used,
            0.5 * estimate.variance * estimate.draws + 0.5 * estimate.spread / gain,
            0,
        )
        self.seconds = estimate.seconds / estimate.points * estimate.accepted + DRAW

    def share(self):
        """Contribution to the cost of a given error of the sum."""
        return (self.weights * np.sqrt(self.square * self.seconds)).sum()

    def sizes(self, scale):
        """Points per scrambling of every channel, powers of two, at least the present ones."""
        draws = (
            scale
            * self.weights
            * np.sqrt(self.square / self.seconds)
            / self.scramblings
        )
        powers = 2.0 ** np.clip(np.round(np.log2(np.maximum(draws, 1))), 4, 26)
        return np.where(self.used, np.maximum(powers, self.have), 0).astype(int)

    def squared_error(self, sizes):
        used = self.used
        parts = self.weights[used] ** 2 * self.square[used]
        return (parts / (sizes[used] * self.scramblings)).sum()

    def core_hours(self, sizes):
        return (sizes * self.scramblings * self.seconds).sum() / 3600


def best(estimates):
    """The run with the smallest squared error per CPU time."""
    return min(
        estimates,
        key=lambda item: item.channel_error * item.random_error * item.seconds,
    )


def with_path(estimate):
    """Take the weights of the sampler for a fixed Higgs momentum; False if there is none."""
    try:
        file = sampler_file(f"{estimate.sampler}_higgs{LIMIT:g}", estimate.graph)
    except ValueError as reason:
        print(reason)
        return False
    estimate.weights = np.array(json.loads(file.read_text())["weights"])
    estimate.draws = np.where(estimate.weights > 0, estimate.draws, 0)
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("error", type=float, help="wanted error of the sum in pb")
    parser.add_argument("out", type=Path)
    parser.add_argument("runs", nargs="+")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--restart", type=int, metavar="SEED")
    group.add_argument("--higgs", type=int, metavar="SEED")
    arguments = parser.parse_args()
    seed = arguments.restart if arguments.higgs is None else arguments.higgs
    chosen = {
        graph: best(runs.values()) for graph, runs in read_runs(arguments.runs).items()
    }
    if arguments.higgs is not None:
        chosen = {
            graph: estimate for graph, estimate in chosen.items() if with_path(estimate)
        }
    costs = {graph: Costs(estimate) for graph, estimate in chosen.items()}
    if seed is not None:
        for item in costs.values():
            item.have[:] = 0
    total = sum(item.share() for item in costs.values())

    def sizes(core_hours):
        return {
            graph: item.sizes(core_hours * 3600 / total)
            for graph, item in costs.items()
        }

    def error(plan):
        return (
            sum(item.squared_error(plan[graph]) for graph, item in costs.items()) ** 0.5
        )

    low, high = 1.0, 1e6
    middle = 1e3
    while high / low > 1.01:
        middle = (low * high) ** 0.5
        if error(sizes(middle)) > arguments.error:
            low = middle
        else:
            high = middle
    plan = sizes(middle)
    present = {graph: item.have for graph, item in costs.items()}
    hours = sum(item.core_hours(plan[graph]) for graph, item in costs.items())
    new = {
        graph: item.core_hours(plan[graph] - present[graph])
        for graph, item in costs.items()
    }
    print(
        f"expected error {error(plan):.2e} pb, {hours:.0f} core-hours in all", end=", "
    )
    print(f"{sum(new.values()):.0f} of them new")
    graphs = {}
    for graph in sorted(chosen, key=lambda item: -new[item]):
        if (plan[graph] > present[graph]).any():
            graphs[graph] = {
                "sampler": chosen[graph].sampler,
                "program": chosen[graph].program,
                "seed": chosen[graph].seed,
                "scramblings": chosen[graph].scramblings,
                "sizes": [int(size) for size in plan[graph] - present[graph]],
                "first": [int(size) for size in present[graph]],
            }
    if seed is not None:
        for number, graph in enumerate(sorted(graphs)):
            graphs[graph].update(program="second", seed=seed + number)
            if arguments.higgs is not None:
                graphs[graph]["sampler"] += f"_higgs{LIMIT:g}"
            del graphs[graph]["first"]
    arguments.out.write_text(json.dumps({"graphs": graphs}) + "\n")


if __name__ == "__main__":
    main()
