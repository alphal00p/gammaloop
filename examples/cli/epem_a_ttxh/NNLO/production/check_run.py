"""Repeat a part of a stored run and compare it with the stored sums.

check_run.py run1 [--graphs GL134,GL612] [--draws 200000] [--threads 15]

run1 can be any stored run or test, for example scale/mu182.

The smallest channels of the first scrambling are repeated until the number of draws is used up.
The same points must be accepted. Differences of the sums are printed relative to the sum of the
absolute weights of a channel; they come from rounding, because a new state evaluates its
expressions in another order.
"""

import argparse
import json

import numpy as np

from common import run, run_folder


def check(path, draws, threads):
    stored = json.loads(path.read_text())
    tasks = [index for index, task in enumerate(stored["tasks"]) if task[1] == 0]
    tasks.sort(key=lambda index: stored["tasks"][index][3])
    sizes = np.cumsum([stored["tasks"][index][3] for index in tasks])
    chosen = tasks[: max(1, int((sizes <= draws).sum()))]
    result = run(
        path.stem,
        stored["sampler"],
        stored["program"],
        [stored["tasks"][index] for index in chosen],
        stored["seed"],
        threads,
        settings=stored.get("settings", []),
    )
    old = np.array([stored["sums"][index] for index in chosen], float)
    new = np.array(result["sums"], float)
    difference = np.abs(new[:, 1] - old[:, 1]) / np.maximum(old[:, 3], 1e-300)
    print(
        f"{path.stem:6} {len(chosen)} channels, {int(new[:, 0].sum())} points",
        "(the same)" if (new[:, 0] == old[:, 0]).all() else "(NOT THE SAME)",
        f"relative differences of the sums: median {np.median(difference):.1e},",
        f"largest {difference.max():.1e}",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", help="run1, run2, ..., uv_mass_1/uv50, scale/mu182, ...")
    parser.add_argument("--graphs", help="comma-separated, default: all of the run")
    parser.add_argument("--draws", type=int, default=200_000)
    parser.add_argument("--threads", type=int, default=15)
    arguments = parser.parse_args()
    paths = sorted(run_folder(arguments.run).glob("GL*.json"))
    if arguments.graphs:
        wanted = arguments.graphs.split(",")
        missing = set(wanted) - {path.stem for path in paths}
        if missing:
            print("not in this run:", *sorted(missing))
        paths = [path for path in paths if path.stem in wanted]
    for path in paths:
        check(path, arguments.draws, arguments.threads)


if __name__ == "__main__":
    main()
