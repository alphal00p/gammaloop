"""Compare the recorded evaluation with GammaLoop's ordinary one at random production points.

check_evaluation.py [--graphs GL134] [--points 1500] [--threads 15]

Printed are differences of the weights in units of the sum of their absolute values. Three effects
are not errors: where one threshold alone fixes the start point, both rules of GammaLoop for it are
tried; false values of the ordinary evaluation are decided by arbitrary precision; and false
values of the recorded evaluation at points with a very soft gluon are corrected in a production
run by its check of the largest samples, which is not part of this comparison.
"""

import argparse
import json

import numpy as np

from common import GRAPHS, WORK, evaluate, run, sampler_file
from fit import draws


def check(graph, sampler, points, threads):
    data = json.loads(sampler_file(sampler, graph).read_text())
    samples = WORK / "tmp" / f"check_{graph}.bin"
    samples.parent.mkdir(parents=True, exist_ok=True)
    jobs = [
        [channel, 0, 0, int(size)]
        for channel, size in enumerate(8 * draws(data, points / 8))
        if size
    ]
    run(graph, sampler, sampler, jobs, 555, threads, collect=str(samples))
    rows = np.fromfile(samples, "<f8").reshape(-1, 15)
    samples.unlink()
    rows = np.random.default_rng(3).permutation(rows)[:points]
    tasks = rows[:, 0].astype(int)
    scale = np.array([data["weights"][jobs[task][0]] / jobs[task][3] for task in tasks])
    momenta, factor, weight = rows[:, 1:13], rows[:, 13], rows[:, 14]
    ordinary = evaluate(graph, sampler, sampler, momenta, threads) * factor

    def differences():
        return scale * (ordinary - weight)

    other = np.where(~(np.abs(ordinary - weight) <= 1e-6 * np.abs(weight)))[0]
    if len(other) and not data["rest"]:
        second = (
            evaluate(graph, sampler, sampler, momenta[other], threads, rest=1)
            * factor[other]
        )
        closer = np.abs(second - weight[other]) < 0.1 * np.abs(
            ordinary[other] - weight[other]
        )
        ordinary[other[closer]] = second[closer]
    total = (scale * np.abs(weight)).sum()
    largest = np.argsort(-np.abs(differences()))[:12]
    largest = largest[np.abs(differences()[largest]) > 1e-6 * total]
    if len(largest):
        exact = evaluate(
            graph, sampler, sampler, momenta[largest], threads, arbitrary=True
        )
        ordinary[largest] = exact * factor[largest]
    result = differences() / total
    print(
        f"{graph:6} {len(rows)} points: sum of the differences {result.sum():+.1e}, "
        f"largest {np.abs(result).max():.1e}",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graphs", help="comma-separated, default: all 166")
    parser.add_argument("--sampler", default="first", choices=("first", "second"))
    parser.add_argument("--points", type=int, default=1500)
    parser.add_argument("--threads", type=int, default=15)
    arguments = parser.parse_args()
    for graph in arguments.graphs.split(",") if arguments.graphs else GRAPHS:
        check(graph, arguments.sampler, arguments.points, arguments.threads)


if __name__ == "__main__":
    main()
