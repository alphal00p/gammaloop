"""Higgs momentum with the usual scaling: every cut fills the bin of its own Higgs momentum.

higgs_events.py PLAN OUT [--graphs GL362,GL558] [--threads 30]

The points of a plan are evaluated with GammaLoop's ordinary evaluation and events. This is needed for
GL362, GL558 and GL654, which have no scaling with a fixed Higgs momentum (higgs_path.py), and it tests this
scaling in other graphs. OUT gets the files that produce.py writes for a fixed Higgs momentum.

Bins of single graphs with a massless loop in a cut gluon line do not converge this way: the terms of the
real and the virtual cut cancel like 1/x - 1/x while their Higgs momenta differ by x, and only the sum of
all graphs removes the remainder.
"""

import argparse
import json
import os
import time
from pathlib import Path

# Requests for huge pages made this script ten times slower on a machine with fragmented memory.
os.environ.setdefault("NUMPY_MADVISE_HUGEPAGE", "0")

import numpy as np  # noqa: E402

from common import WORK, evaluate, run, sampler_file  # noqa: E402
from higgs_path import FIRST, cells_of  # noqa: E402
from produce import save_cells, tasks_of  # noqa: E402

PIECE = 2**17  # draws that are evaluated together
BATCH = 100  # largest values that are checked together in arbitrary precision


def pieces(tasks):
    """The tasks in groups of about PIECE draws, as (number of the task, part of the task)."""
    group, count = [], 0
    for number, (channel, scrambling, first, size) in enumerate(tasks):
        for start in range(0, size, PIECE // 4):
            part = min(PIECE // 4, size - start)
            group.append((number, [channel, scrambling, first + start, part]))
            count += part
            if count >= PIECE:
                yield group
                group, count = [], 0
    if group:
        yield group


class Filling:
    """Sums and cells of the tasks of one graph."""

    def __init__(self, count):
        self.cells = np.zeros((count, FIRST[-1], 2))
        self.sums = np.zeros((count, 4))

    def add(self, task, total, weights, momenta, sign=1):
        """Add points with the weights [point, cut] of their cuts, or remove them with sign = -1."""
        count, width = len(self.sums), FIRST[-1]
        parts = np.ones_like(total), total, total**2, np.abs(total)
        for column, part in enumerate(parts):
            self.sums[:, column] += sign * np.bincount(task, part, count)
        point, cut = np.nonzero(weights)
        for cell, extra in cells_of(momenta[point, cut]):
            weight = weights[point, cut] * extra
            # cuts of one point in the same cell add up before the square
            keys, place = np.unique(
                point.astype(np.int64) * width + cell, return_inverse=True
            )
            weight = np.bincount(place, weight)
            index = task[keys // width] * width + keys % width
            for power in (1, 2):
                added = np.bincount(index, sign * weight**power, count * width)
                self.cells[:, :, power - 1] += added.reshape(count, width)


def measure(graph, entry, threads):
    """Filling of one graph, number of points without a value and of corrected values."""
    sampler, tasks = entry["sampler"], tasks_of(entry)
    filling, lost = Filling(len(tasks)), 0
    channel_weights = json.loads(sampler_file(sampler, graph).read_text())["weights"]
    share = np.array([channel_weights[task[0]] / task[3] for task in tasks])
    samples = WORK / "tmp" / f"events_{graph}.bin"
    samples.parent.mkdir(parents=True, exist_ok=True)

    def events_of(rows, arbitrary=False):
        """Value and cuts of every point times its factor, and the Higgs momenta of the cuts."""
        values, events = evaluate(
            graph,
            sampler,
            "second",
            rows[:, 1:13],
            threads,
            arbitrary=arbitrary,
            particle=25,
        )
        return values * rows[:, 13], events[:, :, 0] * rows[:, 13:14], events[:, :, 2:]

    largest = []  # (contribution to the integral, task, row, value, cuts, momenta)
    for group in pieces(tasks):
        numbers, parts = np.array([item[0] for item in group]), [x[1] for x in group]
        run(
            graph,
            sampler,
            entry["program"],
            parts,
            entry["seed"],
            threads,
            top=0,
            collect=str(samples),
        )
        rows = np.fromfile(samples, "<f8").reshape(-1, 15)
        samples.unlink()
        task = numbers[rows[:, 0].astype(int)]
        total, weights, momenta = events_of(rows)
        good = np.isfinite(total) & np.isfinite(weights).all(1)
        lost += int((~good).sum())
        rows, task, total = rows[good], task[good], total[good]
        weights, momenta = weights[good], momenta[good]
        # The events must add up to the value of the point.
        if (np.abs(weights.sum(1) - total) > 1e-6 * np.abs(weights).sum(1)).any():
            raise RuntimeError(f"{graph}: the events do not add up to the integrand")
        filling.add(task, total, weights, momenta)
        size = np.abs(total) * share[task]
        # copies, because a view would keep the arrays of all points
        largest += [
            (
                size[i],
                task[i],
                rows[i].copy(),
                total[i],
                weights[i].copy(),
                momenta[i].copy(),
            )
            for i in np.argsort(-size)[: 4 * BATCH]
        ]
        largest = sorted(largest, key=lambda item: -item[0])[: 4 * BATCH]
    # The largest values again in arbitrary precision, until a batch needs no correction.
    corrected = []
    for start in range(0, len(largest), BATCH):
        batch = largest[start : start + BATCH]
        _, task, rows, old, *cuts = (np.array(item) for item in zip(*batch))
        total, *new_cuts = events_of(rows, arbitrary=True)
        wrong = np.isfinite(total) & (np.abs(total - old) > 1e-2 * np.abs(old))
        filling.add(task[wrong], old[wrong], *(x[wrong] for x in cuts), sign=-1)
        filling.add(task[wrong], total[wrong], *(x[wrong] for x in new_cuts))
        corrected += zip(
            task[wrong].tolist(), old[wrong].tolist(), total[wrong].tolist()
        )
        if not wrong.any():
            break
    return tasks, filling, lost, corrected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--graphs", help="comma-separated, default: all of the plan")
    parser.add_argument("--threads", type=int, default=30)
    arguments = parser.parse_args()
    plan = json.loads(arguments.plan.read_text())["graphs"]
    arguments.out.mkdir(parents=True, exist_ok=True)
    for graph in arguments.graphs.split(",") if arguments.graphs else plan:
        if (arguments.out / f"{graph}.json").exists():
            continue
        started = time.time()
        tasks, filling, lost, corrected = measure(graph, plan[graph], arguments.threads)
        seconds = time.time() - started
        save_cells(arguments.out / f"{graph}.npz", tasks, filling.cells)
        result = {
            "sampler": plan[graph]["sampler"],
            "program": "second",
            "seed": plan[graph]["seed"],
            "threads": arguments.threads,
            "tasks": tasks,
            "sums": filling.sums.tolist(),
            "corrected": corrected,
            "lost": lost,
            "seconds": {
                "sampler": 0,
                "replay": 0,
                "precise": 0,
                "standard": seconds * arguments.threads,
            },
        }
        (arguments.out / f"{graph}.json").write_text(json.dumps(result))
        print(
            f"{graph} {int(filling.sums[:, 0].sum())} points, {lost} without a value,",
            f"{len(corrected)} corrected, {seconds:.0f} s",
            flush=True,
        )


if __name__ == "__main__":
    main()
