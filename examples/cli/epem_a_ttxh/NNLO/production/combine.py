"""Sum of all graphs from one or several runs.

combine.py RUN ... [-o RESULT.json] [--compare reference.json]

RUN is an output folder of produce.py or the name of a stored run (run1, run2, ...). With
run4:GL286,GL302 only these graphs of a run are taken. Runs with the same sampler and seed continue
the same sequences of points and are merged. Runs with different sequences are independent; they are
combined with weights from the errors of their channels, which have more degrees of freedom than the
eight scramblings.

The bias of the products of counterterms, see product_bias.py, is subtracted from the sum. The
values of the single graphs in the output are those of the runs.
"""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np

from common import read_runs
from product_bias import correction


def combine(estimates):
    """Weighted mean of independent estimates of one graph."""
    weights = np.array([1 / item.channel_error**2 for item in estimates])
    weights /= weights.sum()

    def quadratic(name):
        errors = np.array([getattr(item, name) for item in estimates])
        return float(((weights * errors) ** 2).sum() ** 0.5)

    return {
        "value": float(sum(w * item.value for w, item in zip(weights, estimates))),
        "error": quadratic("error"),
        "error_from_channels": quadratic("channel_error"),
        "error_random_points": quadratic("random_error"),
        "runs": [
            {
                "sampler": item.sampler,
                "seed": item.seed,
                "points": int(item.points),
                "estimates": [float(value) for value in item.estimates],
            }
            for item in estimates
        ],
    }


def compare(result, reference):
    """Largest differences to a reference result, graph by graph."""
    rows = []
    for graph, item in result["graphs"].items():
        known = {
            (run["sampler"], run["seed"]): run
            for run in reference["graphs"][graph]["runs"]
        }
        for run in item["runs"]:
            other = known.get((run["sampler"], run["seed"]))
            if other and other["points"] == run["points"]:
                pairs = zip(run["estimates"], other["estimates"])
                scale = max(abs(value) for value in other["estimates"])
                rows.append(
                    (max(abs(a - b) for a, b in pairs) / scale, graph, "same points")
                )
        pull = (item["value"] - reference["graphs"][graph]["value"]) / np.hypot(
            item["error"], reference["graphs"][graph]["error"]
        )
        print(
            f"{graph:6} {item['value']:+.8e} +- {item['error']:.1e}, reference", end=" "
        )
        print(
            f"{reference['graphs'][graph]['value']:+.8e}, {pull:+.2f} combined errors"
        )
    for difference, graph, text in sorted(rows, reverse=True):
        print(
            f"{graph:6} {text}: largest relative difference of a scrambling {difference:.1e}"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="+")
    parser.add_argument("-o", "--output", type=Path)
    parser.add_argument("--compare", type=Path, help="reference result")
    arguments = parser.parse_args()
    data = read_runs(arguments.runs)
    graphs = {graph: combine(list(by_key.values())) for graph, by_key in data.items()}
    estimates = [item for by_key in data.values() for item in by_key.values()]

    def quadratic(name):
        return sum(item[name] ** 2 for item in graphs.values()) ** 0.5

    bias = correction(graphs)
    total, error = sum(item["value"] for item in graphs.values()), quadratic("error")
    shift = sum(value for value, _ in bias.values())
    shift_error = sum(item[1] ** 2 for item in bias.values()) ** 0.5
    result = {
        "sum": total - shift,
        "error": (error**2 + shift_error**2) ** 0.5,
        "sum_of_the_runs": total,
        "error_of_the_runs": error,
        "product_bias": bias,
        "error_from_channels": quadratic("error_from_channels"),
        "error_random_points": quadratic("error_random_points"),
        "core_hours": sum(item.seconds for item in estimates) / 3600,
        "points": int(sum(item.points for item in estimates)),
        "graphs": graphs,
    }
    if arguments.compare:
        compare(result, json.loads(arguments.compare.read_text()))
    print(
        f"{len(graphs)} graphs, {result['points']:.2e} points, {result['core_hours']:.1f} core-hours"
    )
    print(f"sum of the runs {total:+.6e} pb")
    print(f"error {error:.2e} pb from the scramblings", end=", ")
    print(f"{result['error_from_channels']:.2e} from the channels", end=", ")
    print(f"{result['error_random_points']:.2e} if the points were random")
    pulls = [
        (a.value - b.value) / np.hypot(a.channel_error, b.channel_error)
        for by_key in data.values()
        for a, b in itertools.combinations(by_key.values(), 2)
    ]
    if pulls:
        print(
            f"{len(pulls)} pairs of independent runs, chi2/n {np.mean(np.square(pulls)):.2f}"
        )
    print(f"bias of the products of counterterms {shift:+.2e} +- {shift_error:.1e} pb")
    print(f"corrected sum {result['sum']:+.4e} +- {result['error']:.1e} pb")
    if arguments.output:
        arguments.output.write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
