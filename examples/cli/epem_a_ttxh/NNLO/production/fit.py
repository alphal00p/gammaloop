"""Fit the channel weights and densities of the sampler files.

fit.py SOURCE OUT [--graphs GL134] [--log2 17] [--extend] [--workers 3] [--threads 15]

SOURCE is `channel_lists` (channels without fitted densities), `first`, `second` or a folder.
Every graph is integrated with 8 scramblings of 2^LOG2 draws, `sampler_tool fit` fits the densities
to these points, and `sampler_tool prune` removes the draws which never give a point. `--extend`
adds the channels of extend.py before the fit.
"""

import argparse
import json
import queue
import subprocess
import threading
import traceback
from pathlib import Path

import numpy as np

from common import GRAPHS, HERE, WORK, run, sampler_file
from extend import extend

TOOL = HERE / "sampler_tool" / "target" / "release" / "tth-sampler-tool"
SCRAMBLINGS = 8


def tool(*arguments):
    result = subprocess.run(
        [str(TOOL), *map(str, arguments)],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    if result.returncode:
        raise RuntimeError(result.stdout[-1000:])
    return result.stdout.strip()


def draws(sampler, points, seconds=2.5e-4):
    """Draws per channel and scrambling for a number of points in all.

    n_j ~ a_j sqrt(p_j / (t p_j + d_j)) with the accepted fraction p_j and the time d_j of a draw
    gives equal fluctuations of the accepted points; `seconds` is the time t of an evaluation.
    """
    weights = np.array(sampler["weights"])
    accepted = np.maximum(np.array(sampler["accepted"]), 2e-5)
    drawing = np.array(sampler["draw_us"]) * 1e-6
    n = np.where(
        weights > 0, weights * np.sqrt(accepted / (seconds * accepted + drawing)), 0
    )
    n *= points / (n * accepted).sum()
    powers = 2.0 ** np.clip(np.round(np.log2(np.maximum(n / SCRAMBLINGS, 1e-9))), 4, 26)
    return np.where(weights > 0, powers, 0).astype(int)


def fit(graph, source, out, arguments):
    folder = WORK / "tmp" / f"fit_{graph}"
    folder.mkdir(parents=True, exist_ok=True)
    start, samples, tasks = (
        folder / f"{graph}.json",
        folder / "samples.bin",
        folder / "tasks.json",
    )
    sampler = json.loads(sampler_file(source, graph).read_text())
    if arguments.extend:
        extend(sampler)
    start.write_text(json.dumps(sampler))
    if arguments.extend or "accepted" not in sampler:
        tool("prune", start, start, arguments.threads)
    sizes = draws(json.loads(start.read_text()), SCRAMBLINGS * 2.0**arguments.log2)
    jobs = [
        [channel, scrambling, 0, int(size)]
        for scrambling in range(SCRAMBLINGS)
        for channel, size in enumerate(sizes)
        if size
    ]
    result = run(
        graph,
        folder,
        "second",
        jobs,
        arguments.seed,
        arguments.threads,
        top=200,
        collect=str(samples),
    )
    # The file holds the values before the check of the largest samples in arbitrary precision.
    mapped = np.memmap(samples, dtype="<f8", mode="r+")
    points = mapped.reshape(-1, 15)
    for index, _, corrected in result["corrected"]:
        momenta = result["top"][index][1]
        points[(points[:, 1] == momenta[0]) & (points[:, 6] == momenta[5]), 14] = (
            corrected
        )
    mapped.flush()
    del points, mapped
    tasks.write_text(json.dumps(jobs))
    fitted = folder / "fitted.json"
    report = tool("fit", start, samples, tasks, fitted, arguments.threads)
    tool("prune", fitted, out / f"{graph}.json", arguments.threads)
    for path in (start, samples, tasks, fitted):
        path.unlink()
    folder.rmdir()
    return f"{graph:6} {report}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source")
    parser.add_argument("out", type=Path)
    parser.add_argument("--graphs", help="comma-separated, default: all 166")
    parser.add_argument("--log2", type=int, default=17)
    parser.add_argument("--seed", type=int, default=23)
    parser.add_argument("--extend", action="store_true")
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--threads", type=int, default=15)
    arguments = parser.parse_args()
    if not TOOL.exists():
        raise SystemExit(
            "build sampler_tool first: cargo build --release in sampler_tool/"
        )
    out = arguments.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    waiting, lock = queue.Queue(), threading.Lock()
    for graph in arguments.graphs.split(",") if arguments.graphs else GRAPHS:
        if not (out / f"{graph}.json").exists():
            waiting.put(graph)

    def work():
        while True:
            try:
                graph = waiting.get_nowait()
            except queue.Empty:
                return
            try:
                line = fit(graph, arguments.source, out, arguments)
            except Exception:  # noqa: BLE001 -- the other graphs go on
                line = f"{graph} FAILED {traceback.format_exc()[-1500:]}"
            with lock:
                print(line, flush=True)

    workers = [threading.Thread(target=work) for _ in range(arguments.workers)]
    for worker in workers:
        worker.start()
    for worker in workers:
        worker.join()


if __name__ == "__main__":
    main()
