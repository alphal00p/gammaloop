"""Run a plan: one JSON file per graph in OUT; finished graphs are skipped.

With a fixed Higgs momentum (samplers `first_higgs` and `second_higgs`) there is also a file GLxxx.npz with the
cells of the distributions, see higgs.py. With --observables observables.json this file contains the histograms of
all observables defined there, see distribution.py.

produce.py plans/run1.json OUT [--graphs GL134,GL638] [--workers 3] [--threads 15]
           [--setting general.m_uv=100.0] [--observables observables.json]

--setting changes a setting of the run card and can be repeated. The points stay the same, so runs of
one plan with different settings can be compared point by point, see uv_mass.py and scale.py.
A file OUT/STOP ends the run after the graphs that are being computed.
"""

import argparse
import json
import os
import queue
import threading
import traceback
from pathlib import Path

import numpy as np

from common import Estimate, run


def tasks_of(entry):
    """Tasks of one graph of a plan: every channel in every scrambling."""
    sizes = entry["sizes"]
    first = entry.get("first") or [0] * len(sizes)
    return [
        [channel, scrambling, first[channel], size]
        for scrambling in range(entry["scramblings"])
        for channel, size in enumerate(sizes)
        if size > 0
    ]


def save(path, **arrays):
    """Write arrays in single precision."""
    partial = path.with_suffix(".partial.npz")
    np.savez_compressed(partial, **{k: v.astype("<f4") for k, v in arrays.items()})
    os.replace(partial, path)


def save_cells(path, tasks, cells):
    """Sums [task, cell] and sums of squares [channel, cell]."""
    channels = np.array(tasks)[:, 0]
    squares = np.zeros((channels.max() + 1, cells.shape[1]))
    np.add.at(squares, channels, cells[:, :, 1])
    save(path, sums=cells[:, :, 0], squares=squares)


def produce(graph, entry, out, threads, settings=(), observables=None):
    result = run(
        graph,
        entry["sampler"],
        entry["program"],
        tasks_of(entry),
        entry["seed"],
        threads,
        settings=settings,
        observables=observables,
    )
    result["corrected"] = [
        [result["top"][index][0], old, new] for index, old, new in result["corrected"]
    ]
    if "cells" in result:
        save_cells(out / f"{graph}.npz", result["tasks"], result.pop("cells"))
    if "histograms" in result:
        save(out / f"{graph}.npz", observables=result.pop("histograms"))
    partial = out / f"{graph}.json.partial"
    partial.write_text(json.dumps(result))
    os.replace(partial, out / f"{graph}.json")
    if entry.get("first") and any(entry["first"]):
        return f"{graph:6} continued"
    estimate = Estimate(graph, [result])
    return f"{graph:6} {estimate.value:+.6e} +- {estimate.error:.1e} pb"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--graphs", help="comma-separated, default: all of the plan")
    parser.add_argument(
        "--workers", type=int, default=3, help="graphs at the same time"
    )
    parser.add_argument("--threads", type=int, default=15, help="threads per graph")
    parser.add_argument(
        "--setting", action="append", default=[], help="key=value, for all graphs"
    )
    parser.add_argument("--observables", type=Path, help="definitions of histograms")
    arguments = parser.parse_args()
    plan = json.loads(arguments.plan.read_text())["graphs"]
    observables = None
    if arguments.observables:
        observables = json.loads(arguments.observables.read_text())
    arguments.out.mkdir(parents=True, exist_ok=True)
    waiting, lock = queue.Queue(), threading.Lock()
    for graph in arguments.graphs.split(",") if arguments.graphs else plan:
        if not (arguments.out / f"{graph}.json").exists():
            waiting.put(graph)

    def work():
        while not (arguments.out / "STOP").exists():
            try:
                graph = waiting.get_nowait()
            except queue.Empty:
                return
            try:
                line = produce(
                    graph,
                    plan[graph],
                    arguments.out,
                    arguments.threads,
                    arguments.setting,
                    observables,
                )
            except Exception:  # noqa: BLE001 -- the other graphs go on
                line = f"{graph} FAILED {traceback.format_exc()[-1500:]}"
            with lock:
                print(line, flush=True)
                with (arguments.out / "log.txt").open("a") as log:
                    log.write(line + "\n")

    workers = [threading.Thread(target=work) for _ in range(arguments.workers)]
    for worker in workers:
        worker.start()
    for worker in workers:
        worker.join()


if __name__ == "__main__":
    main()
