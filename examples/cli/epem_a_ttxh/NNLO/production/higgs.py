"""Distribution of the Higgs momentum from runs with a fixed Higgs momentum.

higgs.py [RUN ...] [--quantity momentum] [--edges 0,10,20,...] [-o RESULT.json] [--hwu RESULT.HwU]
         [--store RUNS.npz]

RUN is an output folder of produce.py, higgs_events.py or higgs_bias.py, or a file written with --store; the
default is data/higgs.npz with the stored results. Runs with the same sampler and seed continue the same
sequences of points and are merged. A run contributes to the bins that its path
resolves (higgs_path.py): bins that end at or below its limit, and the one from the limit to the end of the
spectrum. Runs for the end of the spectrum replace the others there. Runs whose folder name contains
`product_bias` are subtracted.

--store keeps the cells of every graph and scrambling, summed over the channels, with four digits.

Quantities: `momentum` |p|, `transverse` momentum, `cosine` of the angle to the beam, and `momentum_p2`,
|p| with the additional weight P2(cosine). The edges must be multiples of 1.25 GeV, for the cosine
of 0.05.

The transverse momentum is known point by point where |p| is fixed. Runs for the end of the spectrum
(from160) are added to those that end at the same limit. Above the last limit only the total and its
P2 moment are known; they are distributed over the angles exactly and over |p| like LO / v^2, where v
is the velocity of the tops in their common frame. Above 170 GeV this leaves an uncertainty of 1 % in |p|.
"""

import argparse
import functools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from common import HERE, run_folder, sampler_file
from higgs_lo import density
from higgs_path import (
    AXES,
    ENERGY,
    FIRST,
    HIGGS,
    LARGEST,
    LIMIT,
    TOP,
    split_name,
)
from scale import A, CF, G0, MT, MU


@functools.cache
def angular_shares(limit, edges, order=60):
    """Parts of a cross section above `limit` in bins of the transverse momentum.

    The first row multiplies the total, the second one the P2 moment.
    """
    nodes, measure = np.polynomial.legendre.leggauss(order)
    x = 1 - ((nodes + 1) / 2) ** 2  # square root at the end of the spectrum
    momenta = limit + (LARGEST - limit) * x
    energy = np.hypot(momenta, HIGGS)
    slow = 1 - 4 * TOP**2 / (ENERGY**2 + HIGGS**2 - 2 * ENERGY * energy)
    shape = density(momenta)[0] / slow * measure * (nodes + 1)
    shape /= shape.sum()
    below = []
    for edge in edges:
        c = np.sqrt(np.maximum(1 - (edge / momenta) ** 2, 0))
        below.append((shape @ (1 - c), 2.5 * shape @ (c - c**3)))
    return np.diff(np.array(below), axis=0).T


class Cells:
    """Estimates [scrambling, channel, cell] of one graph from one sequence of points."""

    def __init__(self, sampler, seed, points, seconds, parts, draws=None, weights=None):
        self.key, self.points, self.seconds = (sampler, seed), points, seconds
        self.parts, self.draws, self.weights = parts, draws, weights
        # The usual scaling (higgs_events.py) gives every cut its own bin.
        _, self.limit, self.lowest = split_name(sampler) or (None, np.inf, 0.0)

    @classmethod
    def of_runs(cls, graph, folders):
        """From runs that continue each other."""
        reached, points, used = defaultdict(int), 0, 0.0
        for folder in folders:
            item = json.loads((folder / f"{graph}.json").read_text())
            sums = np.load(folder / f"{graph}.npz")["sums"].astype(float)
            tasks = np.array(item["tasks"])
            if not reached:
                key = (item["sampler"], item["seed"])
                file = json.loads(sampler_file(item["sampler"], graph).read_text())
                weights = np.array(file["weights"])
                shape = tasks[:, 1].max() + 1, len(weights)
                draws, total = np.zeros(shape), np.zeros((*shape, FIRST[-1]))
            elif key != (item["sampler"], item["seed"]):
                raise ValueError(f"{graph}: runs with different sequences")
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
        return cls(*key, points, used, parts, draws, weights)

    def resolves(self, quantity, edges):
        """Which bins the run can fill."""
        low, high = np.array(edges[:-1]), np.array(edges[1:])
        if quantity == "cosine":
            return np.full(len(low), self.lowest == 0)
        if quantity == "transverse":
            return np.full(len(low), True)
        last = (low <= self.limit) & (high >= LARGEST)
        return (low >= self.lowest) & ((high <= self.limit) | last)

    def bins(self, quantity, edges, end=False):
        """Estimates [scrambling, bin] and squared errors of the bins from the channels.

        With `end`, the transverse momenta of the points above the limit are included.
        """
        number = [axis["quantity"] for axis in AXES].index(quantity)
        axis, first = AXES[number], FIRST[number] + 1
        width = (axis["high"] - axis["low"]) / axis["bins"]
        cells = np.round((np.array(edges) - axis["low"]) / width).astype(int)
        if np.abs(cells * width + axis["low"] - edges).max() > 1e-9:
            raise ValueError(f"the edges must be multiples of {width}")
        inside = self.parts[:, :, first : first + axis["bins"]]
        parts = np.stack(
            [inside[:, :, a:b].sum(2) for a, b in zip(cells[:-1], cells[1:])], axis=2
        )
        if quantity == "transverse" and end and self.limit < LARGEST:
            # one cell of |p| holds all points above the limit
            cell = 1 + int(round(self.limit * AXES[0]["bins"] / AXES[0]["high"]))
            for number, share in zip((0, 2), angular_shares(self.limit, tuple(edges))):
                parts += self.parts[:, :, FIRST[number] + cell, None] * share
        return parts.sum(1), parts.var(0, ddof=1).sum(0) / len(parts)


def read(names):
    """Two dictionaries {graph: [Cells of independent runs]}: the runs and those of the bias.

    `names` are run folders, in the order of the sequences, and files written by `store`.
    """
    found, folders = ({}, {}), defaultdict(list)
    for name in names:
        if str(name).endswith(".npz"):
            data = np.load(name)
            for row, parts in zip(json.loads(str(data["runs"])), data["parts"]):
                item = Cells(**row["run"], parts=parts[:, None].astype(float))
                found[row["bias"]].setdefault(row["graph"], []).append(item)
            continue
        folder = run_folder(name)
        for path in sorted(folder.glob("GL*.npz")):
            item = json.loads(path.with_suffix(".json").read_text())
            bias = "product_bias" in folder.name
            folders[bias, path.stem, item["sampler"], item["seed"]].append(folder)
    for (bias, graph, *_), runs in folders.items():
        found[bias].setdefault(graph, []).append(Cells.of_runs(graph, runs))
    return tuple({graph: part[graph] for graph in sorted(part)} for part in found)


def store(path, graphs, bias, bits=14):
    """Write the cells of all runs, summed over the channels, with `bits` binary digits."""
    rows, parts = [], []
    for number, part in enumerate((graphs, bias)):
        for graph, runs in part.items():
            for item in runs:
                (sampler, seed), points, seconds = item.key, item.points, item.seconds
                run = dict(sampler=sampler, seed=seed, points=points, seconds=seconds)
                rows.append({"graph": graph, "bias": number, "run": run})
                parts.append(item.parts.sum(1))
    digits, exponent = np.frexp(np.array(parts))
    parts = np.ldexp(np.round(digits * 2**bits), exponent - bits).astype("<f4")
    np.savez_compressed(path, runs=json.dumps(rows), parts=parts)


def segments(runs):
    """Groups of runs for neighbouring ranges of |p|, and whether the range is the last one."""
    groups, start = [], 0.0
    while members := [item for item in runs if item.lowest == start]:
        groups.append(members)
        (start,) = {item.limit for item in members}
    return [(members, members is groups[-1]) for members in groups]


def average(graph, runs, quantity, edges, end):
    """Mean of independent runs, weighted with their numbers of points.

    A bin is taken only from the most specialised runs that resolve it: where there are runs for the end of
    the spectrum, the others do not count. Weights from the measured errors would be biased,
    because a run with few points in a bin can have a small error by chance.
    """
    estimates, weights = [], []
    for item in runs:
        estimates.append(item.bins(quantity, edges, end)[0])
        weights.append(np.where(item.resolves(quantity, edges), item.points, 0))
    weights, lowest = np.array(weights, float), np.array([item.lowest for item in runs])
    best = np.where(weights > 0, lowest[:, None], -1).max(0)
    weights[lowest[:, None] < best] = 0
    if (missing := weights.sum(0) == 0).any():
        raise SystemExit(f"{graph}: no run resolves the bins {np.where(missing)[0]}")
    weights /= weights.sum(0)
    value, covariance = 0.0, 0.0
    for weight, rows in zip(weights, estimates):
        value = value + weight * rows.mean(0)
        spread = np.atleast_2d(np.cov(rows.T, ddof=1)) / len(rows)
        covariance = covariance + weight[:, None] * weight * spread
    return value, covariance


def distribution(graphs, quantity, edges):
    """Values and covariance of the bins summed over the graphs, and the single graphs."""
    count = len(edges) - 1
    values, covariance, single = np.zeros(count), np.zeros((count, count)), {}
    for graph, runs in graphs.items():
        value, square = np.zeros(count), np.zeros((count, count))
        parts = segments(runs) if quantity == "transverse" else [(runs, False)]
        for members, end in parts:
            mean, spread = average(graph, members, quantity, edges, end)
            value, square = value + mean, square + spread
        values, covariance = values + value, covariance + square
        single[graph] = (value, np.sqrt(np.diag(square)))
    return values, covariance, single


def corrected(graphs, bias, quantity, edges):
    """The distribution after subtraction of the bias."""
    values, covariance, single = distribution(graphs, quantity, edges)
    if bias:
        shift, more, _ = distribution(bias, quantity, edges)
        values, covariance = values - shift, covariance + more
    return values, covariance, single


def lower_orders(quantity, edges):
    """LO and the NLO correction with its error in the bins, MS-bar Yukawa coupling."""
    data = json.loads((HERE / "data" / "higgs_lo_nlo.json").read_text())
    fine = np.array(data["edges"])
    places = np.digitize((fine[:-1] + fine[1:]) / 2, edges) - 1
    good = (places >= 0) & (places < len(edges) - 1)
    for edge in edges:
        if np.abs(fine - edge).min() > 1e-9:
            return None
    rows = [
        np.bincount(places[good], np.array(values)[good], len(edges) - 1)
        for values in (
            data[quantity]["lo"],
            data[quantity]["nlo_on_shell_yukawa"],
            np.array(data[quantity]["nlo_error"]) ** 2,
        )
    ]
    lo, nlo = rows[:2]
    return lo, nlo + 2 * A * lo * (CF + G0 * np.log(MU**2 / MT**2)), np.sqrt(rows[2])


def write_hwu(path, title, edges, columns):
    """Histograms in the format of GammaLoop and MadGraph; `columns` are (name, values, errors)."""
    with path.open("w") as file:
        for name, values, errors in columns:
            file.write("##& xmin & xmax & central value & dy &\n\n")
            file.write(
                f'<histogram> {len(values)} "{title} |X_AXIS@LIN |Y_AXIS@LIN |TYPE@{name}"\n'
            )
            for row in zip(edges[:-1], edges[1:], values, errors):
                file.write("  " + "   ".join(f"{x:.8e}" for x in row) + "\n")
            file.write("<\\histogram>\n\n\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="*", default=[HERE / "data" / "higgs.npz"])
    parser.add_argument("--quantity", default="momentum")
    parser.add_argument(
        "--edges",
        help=f"comma-separated, default: bins of 10 GeV up to {LIMIT:g}, one above",
    )
    parser.add_argument("-o", "--output", type=Path)
    parser.add_argument("--hwu", type=Path)
    parser.add_argument("--store", type=Path)
    arguments = parser.parse_args()
    edges = np.append(np.arange(0, LIMIT + 1, 10.0), 180.0)
    if arguments.edges:
        edges = np.array([float(edge) for edge in arguments.edges.split(",")])
    elif arguments.quantity == "cosine":
        edges = np.linspace(-1, 1, 11)
    graphs, bias = read(arguments.runs)
    if arguments.store:
        store(arguments.store, graphs, bias)
    values, covariance, single = corrected(graphs, bias, arguments.quantity, edges)
    points = sum(item.points for runs in graphs.values() for item in runs)
    hours = sum(item.seconds for runs in graphs.values() for item in runs) / 3600
    print(f"{len(graphs)} graphs, {points:.2e} points, {hours:.1f} core-hours")
    errors = np.sqrt(np.diag(covariance))
    known = (
        None
        if arguments.quantity == "cosine"
        else lower_orders(arguments.quantity, edges)
    )
    print(f"{arguments.quantity}: NNLO correction in pb", end="")
    print(
        "" if known is None else ", LO, NLO correction / LO, NNLO correction / LO in %"
    )
    for i, (low, high) in enumerate(zip(edges[:-1], edges[1:])):
        line = f"{low:7.2f} {high:7.2f}  {values[i]:+.4e} +- {errors[i]:.1e}"
        if known is not None:
            lo, nlo, _ = (row[i] for row in known)
            line += f"   {lo:.4e}  {100 * nlo / lo:7.2f}"
            line += f"  {100 * values[i] / lo:+8.3f} +- {100 * errors[i] / lo:.3f}"
        print(line)
    print(f"sum {values.sum():+.4e} +- {covariance.sum() ** 0.5:.1e} pb")
    if arguments.output:
        result = {
            "quantity": arguments.quantity,
            "edges": edges.tolist(),
            "values": values.tolist(),
            "errors": errors.tolist(),
            "covariance": covariance.tolist(),
            "graphs": {
                graph: {"values": item[0].tolist(), "errors": item[1].tolist()}
                for graph, item in single.items()
            },
        }
        arguments.output.write_text(json.dumps(result, indent=1) + "\n")
    if arguments.hwu:
        columns = [("NNLO correction", values, errors)]
        if known is not None:
            lo, nlo, nlo_error = known
            columns = [("LO", lo, 0 * lo), ("NLO correction", nlo, nlo_error), *columns]
        write_hwu(arguments.hwu, f"H {arguments.quantity}", edges, columns)


if __name__ == "__main__":
    main()
