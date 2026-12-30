"""Bias of the products of counterterms on the two sides of a cut.

product_bias.py OUT.json [--graphs GL297,GL638] [--seed 9401] [--threads 30]

GammaLoop shares the start points of the counterterm rays between neighbouring cuts. In a cut with
a loop on each side, the start point of each side can then depend on the loop momentum of the other
side. A counterterm integrates to zero only around a fixed start point, so the product of the two
counterterms L R has a finite integral. GL_PRODUCT=bias evaluates what has to be subtracted,
(L - L') (R - R'), where L' and R' have the start points of the cut's own thresholds.

Points and weights are those of the production. The numbers of draws per channel are taken from the
stored results in data/product_bias.json, from the run with the same seed if there is one. OUT.json
has the same form as that file.
"""

import argparse
import json
import time
from pathlib import Path

import numpy as np

from common import HERE, WORK, evaluate, run, sampler_file

STORED = HERE / "data" / "product_bias.json"
SCRAMBLINGS = 8
PIECE = 2**21  # draws that are kept in memory


def pieces(sizes):
    """Tasks [channel, scrambling, first point, number] in groups of about PIECE draws."""
    group, count = [], 0
    for scrambling in range(SCRAMBLINGS):
        for channel, size in enumerate(sizes):
            for first in range(0, size, PIECE // 4):
                number = min(PIECE // 4, size - first)
                group.append([channel, scrambling, first, number])
                count += number
                if count >= PIECE:
                    yield group
                    group, count = [], 0
    if group:
        yield group


def measure(graph, stored, seed, threads, environment=None):
    """Integral of the bias for one graph with new scramblings."""
    sampler, runs = stored["sampler"], stored["runs"]
    model = next((item for item in runs if item["seed"] == seed), runs[-1])
    sizes = model["sizes"]
    data = json.loads(sampler_file(sampler, graph).read_text())
    weights = np.array(data["weights"])
    share = weights / np.maximum(sizes, 1)
    typical = model["absolute"] / data["eff"]  # mean size of value times factor
    sums = np.zeros((SCRAMBLINGS, len(weights)))
    points, absolute, started = 0, 0.0, time.time()
    samples = WORK / "tmp" / f"bias_{graph}.bin"
    samples.parent.mkdir(parents=True, exist_ok=True)
    for tasks in pieces(sizes):
        run(graph, sampler, "second", tasks, seed, threads, top=0, collect=str(samples))
        rows = np.fromfile(samples, "<f8").reshape(-1, 15)
        samples.unlink()
        channel, scrambling = np.array(tasks)[rows[:, 0].astype(int), :2].T
        factor = rows[:, 13]
        values = evaluate(
            graph,
            sampler,
            "second",
            rows[:, 1:13],
            threads,
            factors=np.abs(factor) / typical,
            environment={"GL_PRODUCT": "bias", **(environment or {})},
        )
        if not np.isfinite(values).all():
            raise RuntimeError(f"{graph}: points without a value")
        parts = values * factor * share[channel]
        np.add.at(sums, (scrambling, channel), parts)
        absolute += np.abs(parts).sum() / SCRAMBLINGS
        points += len(rows)
    return {
        "seed": seed,
        "sizes": sizes,
        "estimates": sums.sum(1).tolist(),
        "error_from_channels": float((sums.var(0, ddof=1) / SCRAMBLINGS).sum() ** 0.5),
        "points": points,
        "absolute": absolute,
        "seconds": time.time() - started,
    }


def average(runs):
    """Value and error of independent runs of one graph."""
    values = np.array([np.mean(item["estimates"]) for item in runs])
    errors = np.array(
        [np.std(item["estimates"], ddof=1) / SCRAMBLINGS**0.5 for item in runs]
    )
    weights = np.array([1 / item["error_from_channels"] ** 2 for item in runs])
    weights /= weights.sum()
    return float(weights @ values), float(np.linalg.norm(weights * errors))


def correction(graphs):
    """{graph: (bias, error)} of the stored results for the given graphs."""
    stored = json.loads(STORED.read_text())
    return {
        graph: average(item["runs"])
        for graph, item in stored.items()
        if graph in graphs
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--graphs", help="comma-separated, default: all stored ones")
    parser.add_argument("--seed", type=int, default=9401)
    parser.add_argument("--threads", type=int, default=30)
    arguments = parser.parse_args()
    stored = json.loads(STORED.read_text())
    graphs = arguments.graphs.split(",") if arguments.graphs else list(stored)
    result = json.loads(arguments.out.read_text()) if arguments.out.exists() else {}
    for graph in graphs:
        item = measure(graph, stored[graph], arguments.seed, arguments.threads)
        entry = result.setdefault(
            graph, {"sampler": stored[graph]["sampler"], "runs": []}
        )
        entry["runs"].append(item)
        arguments.out.write_text(json.dumps(result) + "\n")
        (value, error), (old, old_error) = (
            average([item]),
            average(stored[graph]["runs"]),
        )
        print(
            f"{graph:6} bias {value:+.3e} +- {error:.1e} pb, {item['points']} points, "
            f"stored {old:+.3e} +- {old_error:.1e} pb",
            flush=True,
        )


if __name__ == "__main__":
    main()
