"""Bias of the products of counterterms as a distribution in the Higgs momentum.

higgs_bias.py OUT [--graphs GL297,GL638] [--seed 9501] [--threads 30] [--scale 1]

As product_bias.py, but with a fixed Higgs momentum (higgs_path.py). The start points of the counterterm
rays depend on the path, so the bias of a graph is not the one of the usual scaling. The numbers of draws are
those of data/product_bias.json times a power of two, --scale. OUT gets the files that produce.py
writes for a fixed Higgs momentum; higgs.py subtracts them if `product_bias` is part of the name of OUT.
"""

import argparse
import json
import time
from pathlib import Path

import numpy as np

from common import WORK, evaluate, run, sampler_file
from higgs_path import FIRST, LIMIT, cells_of
from produce import save_cells
from product_bias import SCRAMBLINGS, STORED, pieces


def measure(graph, stored, seed, threads, scale):
    """Result of one graph in the form of common.run, with `cells`."""
    sampler = f"{stored['sampler']}_higgs{LIMIT:g}"
    model = stored["runs"][-1]
    data = json.loads(sampler_file(sampler, graph).read_text())
    weights = np.array(data["weights"])
    sizes = [
        int(size * scale) if weight > 0 else 0
        for size, weight in zip(model["sizes"], weights)
    ]
    tasks = [
        [channel, scrambling, 0, size]
        for scrambling in range(SCRAMBLINGS)
        for channel, size in enumerate(sizes)
        if size > 0
    ]
    number = {(task[0], task[1]): index for index, task in enumerate(tasks)}
    (higgs,) = [data["S"][data["flow"]["line"]]]
    typical = model["absolute"] / data["eff"]  # mean size of value times factor
    cells = np.zeros((len(tasks), FIRST[-1], 2))
    sums = np.zeros((len(tasks), 4))
    samples = WORK / "tmp" / f"higgs_bias_{graph}.bin"
    samples.parent.mkdir(parents=True, exist_ok=True)
    started = time.time()
    for group in pieces(sizes):
        run(graph, sampler, "second", group, seed, threads, top=0, collect=str(samples))
        rows = np.fromfile(samples, "<f8").reshape(-1, 15)
        samples.unlink()
        names = np.array([number[item[0], item[1]] for item in group])
        task, factor = names[rows[:, 0].astype(int)], rows[:, 13]
        values = evaluate(
            graph,
            sampler,
            "second",
            rows[:, 1:13],
            threads,
            factors=np.abs(factor) / typical,
            environment={"GL_PRODUCT": "bias"},
        )
        if not np.isfinite(values).all():
            raise RuntimeError(f"{graph}: points without a value")
        total = values * factor
        momenta = np.einsum("l,nlx->nx", higgs, rows[:, 1:13].reshape(-1, 4, 3))
        parts = np.ones_like(total), total, total**2, np.abs(total)
        for column, part in enumerate(parts):
            np.add.at(sums[:, column], task, part)
        for cell, extra in cells_of(momenta, LIMIT):
            np.add.at(cells[:, :, 0], (task, cell), total * extra)
            np.add.at(cells[:, :, 1], (task, cell), (total * extra) ** 2)
    seconds = (time.time() - started) * threads
    return {
        "sampler": sampler,
        "program": "second",
        "seed": seed,
        "threads": threads,
        "tasks": tasks,
        "sums": sums.tolist(),
        "corrected": [],
        "seconds": {"sampler": 0, "replay": 0, "precise": 0, "standard": seconds},
        "cells": cells,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--graphs", help="comma-separated, default: all stored ones")
    parser.add_argument("--seed", type=int, default=9501)
    parser.add_argument("--threads", type=int, default=30)
    parser.add_argument("--scale", type=float, default=1.0)
    arguments = parser.parse_args()
    stored = json.loads(STORED.read_text())
    arguments.out.mkdir(parents=True, exist_ok=True)
    for graph in arguments.graphs.split(",") if arguments.graphs else stored:
        target = arguments.out / f"{graph}.json"
        if target.exists():
            continue
        result = measure(
            graph, stored[graph], arguments.seed, arguments.threads, arguments.scale
        )
        save_cells(target.with_suffix(".npz"), result["tasks"], result.pop("cells"))
        target.write_text(json.dumps(result))
        points = int(sum(row[0] for row in result["sums"]))
        hours = result["seconds"]["standard"] / 3600
        print(f"{graph} {points} points, {hours:.2f} core-hours", flush=True)


if __name__ == "__main__":
    main()
