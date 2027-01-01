"""Plan the continuation of runs with a fixed Higgs momentum for the precision of the distribution.

plan_higgs.py CORE_HOURS OUT.json RUN ... [--below | --restart SUFFIX SEED]

The new points minimise the sum over the bins of (error / wanted error)^2 for the given CPU time. The wanted
errors have a fixed ratio to the LO cross section of a bin, WANTED, and a larger one above the limit
of the path, where the correction is large. Bins with little LO cross section count less.

With --below only the bins below the limit count; the others then come from runs for the end of the spectrum.

With --restart the plan is for new runs instead, with the samplers `first_SUFFIX` and `second_SUFFIX`, for
example higgs170from160 for the end of the spectrum. Graph number i gets the seed SEED + i.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from common import run_folder
from higgs import lower_orders, read
from higgs_path import AXES, FIRST, LIMIT, split_name

WANTED = 1e-3  # error / LO below the limit
ABOVE = 1e-2  # error / LO above it
FLOOR = 2e-5  # pb, smallest LO cross section that is used for this
DRAW = 3e-6  # seconds for a draw that gives no point


class Costs:
    """Squared spread, in units of the wanted errors, and time per draw of every channel."""

    def __init__(self, graph, item, folders, wanted, edges):
        cells = np.round(np.array(edges) / 1.25).astype(int)
        size = len(item.weights)
        squares, accepted = np.zeros((size, len(wanted))), np.zeros(size)
        for folder in folders:
            data = np.load(folder / f"{graph}.npz")["squares"].astype(float)
            inside = data[:, FIRST[0] + 1 : FIRST[0] + 1 + AXES[0]["bins"]]
            for number, (a, b) in enumerate(zip(cells[:-1], cells[1:])):
                squares[: len(data), number] += inside[:, a:b].sum(1)
            run = json.loads((folder / f"{graph}.json").read_text())
            np.add.at(
                accepted, [t[0] for t in run["tasks"]], [s[0] for s in run["sums"]]
            )
        draws = item.draws.sum(0)
        self.have, self.used = item.draws[0].astype(int), draws > 0
        count = np.maximum(draws, 1)
        mean = np.stack(
            [
                item.parts[:, :, FIRST[0] + 1 + a : FIRST[0] + 1 + b].sum(2).mean(0)
                for a, b in zip(cells[:-1], cells[1:])
            ],
            axis=1,
        )
        random = squares / count[:, None] * item.weights[:, None] ** 2 - mean**2
        random = np.maximum(random, 0) @ (1 / wanted**2)
        # Eight scramblings give a noisy variance per channel; it only sets the gain of the graph.
        measured = np.stack(
            [
                item.parts[:, :, FIRST[0] + 1 + a : FIRST[0] + 1 + b]
                .sum(2)
                .var(0, ddof=1)
                for a, b in zip(cells[:-1], cells[1:])
            ],
            axis=1,
        ) @ (1 / wanted**2)
        gain = (random / count).sum() / max((measured / len(item.draws)).sum(), 1e-300)
        self.square = random / np.clip(gain, 0.7, 20)
        self.seconds = item.seconds / item.points * accepted / count + DRAW
        self.scramblings = len(item.draws)

    def share(self):
        return np.sqrt(self.square * self.seconds).sum()

    def sizes(self, scale, least):
        """Points per scrambling of every channel, powers of two, at least `least`."""
        draws = scale * np.sqrt(self.square / self.seconds) / self.scramblings
        powers = 2.0 ** np.clip(np.round(np.log2(np.maximum(draws, 1))), 4, 26)
        return np.where(self.used, np.maximum(powers, least), 0).astype(int)

    def hours(self, sizes):
        return (sizes * self.scramblings * self.seconds).sum() / 3600

    def merit(self, sizes):
        used = self.used
        return (self.square[used] / (sizes[used] * self.scramblings)).sum()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hours", type=float, help="core-hours of the new points")
    parser.add_argument("out", type=Path)
    parser.add_argument("runs", nargs="+")
    parser.add_argument("--below", action="store_true")
    parser.add_argument("--restart", nargs=2, metavar=("SUFFIX", "SEED"))
    arguments = parser.parse_args()
    edges = np.append(np.arange(0, LIMIT + 1, 10.0), 180.0)
    if arguments.restart:
        _, _, lowest = split_name(f"first_{arguments.restart[0]}")
        edges = np.append([0.0], edges[edges >= lowest]) if lowest else edges
    lo = np.maximum(lower_orders("momentum", edges)[0], FLOOR)
    wanted = lo * np.where(edges[:-1] < LIMIT, WANTED, ABOVE)
    counted = np.ones(len(wanted), bool)
    if arguments.restart and lowest:
        counted[0] = False  # these points are not drawn
    if arguments.below:
        counted[edges[:-1] >= LIMIT] = False
    wanted[~counted] = 1e6
    folders = [run_folder(name) for name in arguments.runs]
    costs, chosen = {}, {}
    for graph, runs in read(folders)[0].items():
        if len(runs) != 1:
            raise SystemExit(f"{graph}: give runs of one sequence only")
        mine = [folder for folder in folders if (folder / f"{graph}.npz").exists()]
        chosen[graph] = runs[0]
        costs[graph] = Costs(graph, runs[0], mine, wanted, edges)
    zero = {graph: 0 * item.have for graph, item in costs.items()}
    have = zero if arguments.restart else {g: item.have for g, item in costs.items()}

    def plan(scale):
        return {graph: item.sizes(scale, have[graph]) for graph, item in costs.items()}

    def new_hours(sizes):
        return sum(item.hours(sizes[g] - have[g]) for g, item in costs.items())

    low, high = 1e-6, 1e12
    while high / low > 1.01:
        middle = (low * high) ** 0.5
        low, high = (
            (middle, high)
            if new_hours(plan(middle)) < arguments.hours
            else (low, middle)
        )
    sizes = plan(low)
    hours = {g: item.hours(sizes[g] - have[g]) for g, item in costs.items()}
    merit = sum(item.merit(sizes[graph]) for graph, item in costs.items())
    print(f"{sum(hours.values()):.0f} core-hours, mean error / wanted error", end=" ")
    print(f"{(merit / counted.sum()) ** 0.5:.2f}")
    largest = sorted(hours, key=lambda graph: -hours[graph])
    print("largest:", " ".join(f"{g}:{hours[g]:.1f}" for g in largest[:12]))
    graphs = {}
    for number, graph in enumerate(sorted(costs)):
        new = sizes[graph] - have[graph]
        if (new > 0).any():
            sampler, seed = chosen[graph].key
            graphs[graph] = {
                "sampler": sampler,
                "program": "second",
                "seed": seed,
                "scramblings": costs[graph].scramblings,
                "sizes": new.tolist(),
                "first": have[graph].tolist(),
            }
            if arguments.restart:
                suffix, seed = arguments.restart
                name = f"{split_name(sampler)[0]}_{suffix}"
                graphs[graph].update(sampler=name, seed=int(seed) + number)
    ordered = {graph: graphs[graph] for graph in largest if graph in graphs}
    arguments.out.write_text(json.dumps({"graphs": ordered}) + "\n")


if __name__ == "__main__":
    main()
