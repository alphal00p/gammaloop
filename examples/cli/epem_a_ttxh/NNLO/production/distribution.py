"""Distributions in observables of the final state, with the usual scaling of all loop momenta.

distribution.py [RUN ...] [--observable higgs_momentum] [--edges 0,10,20,...] [--window GEV | --units N | --sharp]
                [-o RESULT.json] [--store RUNS.npz]

RUN is an output folder of `produce.py --observables`, see observables.json for the definitions, or a file
written with --store; the default is data/distributions.npz with the stored results. Runs with the same sampler
and seed continue the same sequences of points and are merged. Runs of distribution_bias.py, with
`product_bias` in the name of the folder, are subtracted. --store keeps the sums of every graph and scrambling
over the channels, with four digits.

The bins have smooth edges (see observables.py and distributions.typ). By default the smooth edge is fitted to what is known
about the ends of the distribution, and it acts on all weights: the bins are then exact if the distribution
divided by the phase space is a cubic polynomial within `--window` of every edge (check_edges.py). --units uses
simpler, local edges instead, which assume less and also work near singular points of the distribution. With
--sharp only the part of the weights that cancels between near events gets smooth edges. They are local, because
this part is not distributed like the cross section, and fitted edges would be wrong for it.

The output file contains the covariance matrix of the bins. Neighbouring bins are correlated.
"""

import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from common import HERE, run_folder, sampler_file
from distribution_lo import lower_orders
from observables import fitted_steps, local_steps, matrix, positions

STORED = HERE / "data" / "distributions.npz"


class Histograms:
    """Estimates [scrambling, channel, sum] of one graph from one sequence of points."""

    def __init__(self, key, definitions, points, seconds, parts):
        self.key, self.definitions = tuple(key), definitions
        self.points, self.seconds, self.parts = points, seconds, parts
        self.draws = self.weights = None

    @classmethod
    def of_runs(cls, graph, folders):
        """From runs that continue each other."""
        reached, points, used = defaultdict(int), 0, 0.0
        for folder in folders:
            item = json.loads((folder / f"{graph}.json").read_text())
            sums = np.load(folder / f"{graph}.npz")["observables"]
            tasks = np.array(item["tasks"])
            if not reached:
                key, definitions = (item["sampler"], item["seed"]), item["observables"]
                file = json.loads(sampler_file(item["sampler"], graph).read_text())
                weights = np.array(file["weights"])
                shape = tasks[:, 1].max() + 1, len(weights)
                draws, total = np.zeros(shape), np.zeros((*shape, sums.shape[1]))
            elif key != (item["sampler"], item["seed"]):
                raise ValueError(f"{graph}: runs with different sequences")
            elif contents(definitions) != contents(item["observables"]):
                raise ValueError(f"{graph}: runs with different observables")
            for channel, scrambling, first, count in item["tasks"]:
                if reached[channel, scrambling] != first:
                    raise ValueError(f"{graph}: the sequences do not continue")
                reached[channel, scrambling] += count
            np.add.at(draws, (tasks[:, 1], tasks[:, 0]), tasks[:, 3])
            np.add.at(total, (tasks[:, 1], tasks[:, 0]), sums)
            points += int(sum(row[0] for row in item["sums"]))
            seconds = item["seconds"]
            used += sum(
                seconds[name] for name in ("sampler", "replay", "precise", "standard")
            ) + item["threads"] * seconds.get("arb_wall", 0)
        parts = total / np.maximum(draws, 1)[:, :, None] * weights[None, :, None]
        result = cls(key, definitions, points, used, parts)
        result.draws, result.weights = draws, weights
        return result

    def bins(self, name, rows):
        """Estimates [scrambling, bin] and the covariance of the bins from the channels.

        `rows` are the bins as functions of the sums, see observables.matrix.
        """
        first, end, _ = positions(self.definitions)[name]
        parts = self.parts[:, :, first:end] @ rows.T
        moved = parts - parts.mean(0)
        scramblings = len(parts)
        covariance = np.einsum("sci,scj->ij", moved, moved)
        return parts.sum(1), covariance / (scramblings - 1) / scramblings


def contents(definitions):
    """What the sums of a run depend on."""
    keys = ("particles", "variable", "cells", "splines", "distance")
    return [[item[key] for key in keys] for item in definitions.values()]


def read(names):
    """Two dictionaries {graph: [Histograms of every sequence of points]}: the runs and those of the bias."""
    found, folders = ({}, {}), defaultdict(list)
    for name in names:
        if str(name).endswith(".npz"):
            data = np.load(name)
            definitions = json.loads(str(data["definitions"]))
            for row, parts in zip(json.loads(str(data["runs"])), data["parts"]):
                run = Histograms(
                    row["key"],
                    definitions,
                    row["points"],
                    row["seconds"],
                    parts[:, None].astype(float),
                )
                found[row["bias"]].setdefault(row["graph"], []).append(run)
            continue
        folder = run_folder(name)
        bias = "product_bias" in folder.name
        for path in sorted(folder.glob("GL*.npz")):
            item = json.loads(path.with_suffix(".json").read_text())
            folders[bias, path.stem, item["sampler"], item["seed"]].append(folder)
    for (bias, graph, *_), runs in folders.items():
        found[bias].setdefault(graph, []).append(Histograms.of_runs(graph, runs))
    return tuple({graph: part[graph] for graph in sorted(part)} for part in found)


def store(path, graphs, bias, bits=14):
    """Write the sums of all runs, added over the channels, with `bits` binary digits."""
    rows, parts = [], []
    for number, part in enumerate((graphs, bias)):
        for graph, runs in part.items():
            for run in runs:
                row = {"graph": graph, "bias": number, "key": run.key}
                rows.append({**row, "points": run.points, "seconds": run.seconds})
                parts.append(run.parts.sum(1))
                definitions = run.definitions
    digits, exponent = np.frexp(np.array(parts))
    parts = np.ldexp(np.round(digits * 2**bits), exponent - bits).astype("<f4")
    np.savez_compressed(
        path, runs=json.dumps(rows), definitions=json.dumps(definitions), parts=parts
    )


def total(graphs, name, rows):
    """Bins summed over the graphs and their covariance, and the values of the single graphs.

    Several sequences of points are weighted with their numbers of points.
    """
    covariance, single = 0.0, {}
    for graph, runs in graphs.items():
        weights = np.array([run.points for run in runs], float)
        weights /= weights.sum()
        results = [run.bins(name, rows) for run in runs]
        single[graph] = sum(w * r[0].mean(0) for w, r in zip(weights, results))
        covariance = covariance + sum(w * w * r[1] for w, r in zip(weights, results))
    return sum(single.values()), covariance, single


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="*", default=[STORED])
    parser.add_argument("--observable", default="higgs_momentum")
    parser.add_argument("--edges", help="comma-separated, default: observables.json")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--window", type=float, help="of the fitted smooth edges")
    group.add_argument("--units", type=int, help="local smooth edges")
    group.add_argument("--sharp", action="store_true", help="sharp bins where possible")
    parser.add_argument("-o", "--output", type=Path)
    parser.add_argument("--store", type=Path)
    arguments = parser.parse_args()
    graphs, bias = read(arguments.runs)
    if arguments.store:
        store(arguments.store, graphs, bias)
    definition = json.loads((HERE / "observables.json").read_text())
    definition = definition[arguments.observable]
    edges = definition["bins"]["edges"]
    if arguments.edges:
        edges = [float(x) for x in arguments.edges.split(",")]
    if arguments.units or arguments.sharp:
        units = arguments.units or definition["splines"]["intervals"]
        steps = local_steps(definition, edges, units)
    else:
        steps = fitted_steps(definition, edges, arguments.window)
    rows = matrix(definition, edges, steps, everything=not arguments.sharp)
    value, covariance, _ = total(graphs, arguments.observable, rows)
    if bias:
        shift, more, _ = total(bias, arguments.observable, rows)
        value, covariance = value - shift, covariance + more
    error = np.sqrt(np.diag(covariance))
    hours = sum(run.seconds for runs in graphs.values() for run in runs) / 3600
    print(f"{len(graphs)} graphs, {hours:.1f} core-hours, {arguments.observable}")
    lower = lower_orders(arguments.observable, edges)
    for number, (a, b, v, e) in enumerate(zip(edges[:-1], edges[1:], value, error)):
        line = f"{a:8g} - {b:<8g} {v:+.4e} +- {e:.1e} pb"
        if lower is not None:
            lo, nlo = lower[0][number], lower[1][number]
            line += f"  {100 * v / lo:+8.3f} +- {100 * e / lo:.3f} % of LO"
            line += f"  (LO {lo:.4e} pb, NLO {100 * nlo / lo:+.1f} %)"
        print(line)
    print(f"sum {value.sum():+.4e} +- {covariance.sum() ** 0.5:.1e} pb")
    if arguments.output:
        result = {
            "edges": list(edges),
            "value": value.tolist(),
            "error": error.tolist(),
            "covariance": covariance.tolist(),
        }
        if lower is not None:
            names = ("lo", "nlo", "lo_error", "nlo_error")
            result.update({k: v.tolist() for k, v in zip(names, lower)})
        arguments.output.write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
