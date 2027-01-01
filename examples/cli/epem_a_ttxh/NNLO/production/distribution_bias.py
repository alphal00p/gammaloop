"""Bias of the products of counterterms in the histograms of distribution.py.

distribution_bias.py OUT [--graphs GL297,GL638] [--seed 9601] [--threads 30] [--scale 1]
                     [--observables observables.json]

As product_bias.py, with histograms of all observables. The numbers of draws are those of data/product_bias.json
times a power of two, --scale. OUT gets the files that produce.py writes; distribution.py subtracts them if
`product_bias` is part of the name of OUT.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from common import HERE, run, sampler_file
from produce import save
from product_bias import SCRAMBLINGS, STORED


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--graphs", help="comma-separated, default: all stored ones")
    parser.add_argument("--seed", type=int, default=9601)
    parser.add_argument("--threads", type=int, default=30)
    parser.add_argument("--scale", type=float, default=1.0)
    parser.add_argument("--observables", type=Path, default=HERE / "observables.json")
    arguments = parser.parse_args()
    stored = json.loads(STORED.read_text())
    observables = json.loads(arguments.observables.read_text())
    arguments.out.mkdir(parents=True, exist_ok=True)
    for graph in arguments.graphs.split(",") if arguments.graphs else stored:
        target = arguments.out / f"{graph}.json"
        if target.exists():
            continue
        sampler = stored[graph]["sampler"]
        weights = np.array(
            json.loads(sampler_file(sampler, graph).read_text())["weights"]
        )
        sizes = np.array(stored[graph]["runs"][-1]["sizes"]) * (weights > 0)
        tasks = [
            [channel, scrambling, 0, int(size * arguments.scale)]
            for scrambling in range(SCRAMBLINGS)
            for channel, size in enumerate(sizes)
            if size > 0
        ]
        result = run(
            graph,
            sampler,
            "second",
            tasks,
            arguments.seed,
            arguments.threads,
            top=0,
            observables=observables,
            switches={"GL_PRODUCT": "bias"},
            ordinary=True,
        )
        save(target.with_suffix(".npz"), observables=result.pop("histograms"))
        target.write_text(json.dumps(result))
        hours = result["seconds"]["standard"] / 3600
        print(f"{graph} {hours:.2f} core-hours", flush=True)


if __name__ == "__main__":
    main()
