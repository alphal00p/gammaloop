"""Test with another mass in the UV counterterms: no integral may change.

uv_mass.py [FOLDER ...]

A FOLDER holds two runs of the same points, `uv50` and `uv100`, with the UV masses 50 and 100 GeV.
Folders that continue the same sequences of points are merged. Without arguments the stored sums
are evaluated: the test of all graphs (uv_mass_1 and uv_mass_2) and the repeat of five graphs with
new random numbers (uv_mass_repeat).

The differences are taken scrambling by scrambling, so the spread of the points cancels. With eight
scramblings a pull follows a t distribution with 7 degrees of freedom: its mean square is 1.4.
"""

import argparse
import json

import numpy as np

from common import HERE, read_runs


def difference(first, second):
    """Change of the integral, error from the scramblings and error from the channels."""
    if (first.draws != second.draws).any():
        raise ValueError(f"{first.graph}: the runs have different points")
    parts = second.parts - first.parts
    total = parts.sum(1)
    count = len(total)
    return (
        total.mean(),
        total.std(ddof=1) / count**0.5,
        (parts.var(0, ddof=1).sum() / count) ** 0.5,
    )


def compare(folders, first, second):
    """{graph: difference} for the runs `first` and `second` in every folder."""
    runs = [
        read_runs(f"{folder}/{name}" for folder in folders) for name in (first, second)
    ]
    result = {}
    for graph, by_key in runs[0].items():
        for key, estimate in by_key.items():
            result[graph] = difference(estimate, runs[1][graph][key])
    seconds = sum(
        item.seconds
        for run in runs
        for by_key in run.values()
        for item in by_key.values()
    )
    return result, seconds / 3600


def summary(name, rows):
    value, error, channels = np.array(rows).T
    total, total_error = value.sum(), np.linalg.norm(error)
    print(
        f"{name:36} {len(rows):3} graphs {total:+.2e} +- {total_error:.1e} pb",
        f"({total / total_error:+.1f} sigma), mean square of the pulls",
        f"{np.mean((value / error) ** 2):.2f}, {np.mean((value / channels) ** 2):.2f}",
        "with the errors of the channels",
    )


def report(folders):
    result, hours = compare(folders, "uv50", "uv100")
    kinds = json.loads((HERE / "data" / "graph_kinds.json").read_text())
    groups = {}
    for graph in result:
        kind = kinds[graph]["two_loop_uv_counterterm"]
        groups.setdefault(kind or "none", []).append(graph)
    print(
        f"UV mass 100 instead of 50 GeV: {', '.join(map(str, folders))}, {hours:.0f} core-hours"
    )
    summary("all", list(result.values()))
    for kind, graphs in sorted(groups.items()):
        summary(f"two-loop counterterm: {kind}", [result[graph] for graph in graphs])
    largest = sorted(
        result, key=lambda graph: -abs(result[graph][0] / result[graph][1])
    )
    for graph in largest[:5]:
        value, error, _ = result[graph]
        print(
            f"   {graph:6} {value:+.2e} +- {error:.1e} pb ({value / error:+.1f} sigma)"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folders", nargs="*")
    folders = parser.parse_args().folders
    for group in (
        [folders] if folders else [["uv_mass_1", "uv_mass_2"], ["uv_mass_repeat"]]
    ):
        report(group)


if __name__ == "__main__":
    main()
