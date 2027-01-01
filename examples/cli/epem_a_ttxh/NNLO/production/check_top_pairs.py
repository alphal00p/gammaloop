"""Test of the histograms on another process: the top momentum in e+ e- > photon* > t t~ at NLO.

check_top_pairs.py [--points 2000000] [--threads 8] [--seed 1]

GammaLoop's ordinary evaluation computes random points, and event_histograms.py fills the bins. At LO every top has the
same momentum, 245.1 GeV at 600 GeV, so this is a hard case: the distribution is singular there, and the bins below
contain only the emission of a gluon. They are compared with the exact tree-level result, and the sum with
the known NLO correction for massive quarks.
"""

import argparse
import os
import re
import struct
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from common import HERE, REPO, WORK, program
from event_histograms import fill, read
from higgs_lo import ALPHA, GAMMA, METRIC, TOP, UNIT, slash
from observables import local_steps, matrix

ENERGY, STRONG = 600.0, 0.118
LARGEST = (ENERGY**2 / 4 - TOP**2) ** 0.5
COUPLING = (4 * np.pi * ALPHA) ** 2 * (2 / 3) ** 2
NAME = "-p epem_a_tt -i NLO"
EDGES = [0, 60, 100, 140, 160, 180, 200, 220, 240, 250]
OBSERVABLE = {
    "particles": [[6], [-6]],
    "variable": "momentum",
    "cells": {"low": 0, "high": 250, "intervals": 50},
    "splines": {"low": 0, "high": LARGEST, "intervals": 240},
    "distance": 10.0,
}
GENERATE = """[[command_blocks]]
name = "generate"
commands = [
  "import model sm-default.json",
  "run set_model_parameters configure_runtime",
  \"\"\"generate xs e+ e- > t t~ | e+ e- g t t~ ghG ghG~ a QCD^2==2 QED^2==4 [{{2}} QCD=1]
      --numerator-grouping group_identical_graphs_up_to_scalar_rescaling --symmetrize-left-right-states true
      -p epem_a_tt -i NLO --filter-selfenergies true --filter-snails true --filter-tadpoles true
      --n-cut-blobs 1 1 --n-cut-spectators 0 0 --only-diagrams\"\"\",
  "run configure_generation",
  "generate existing -p epem_a_tt -i NLO",
  "save state -o",
]
"""


def emission(momenta, order=48):
    """Tree-level dsigma/dp of the top in e+ e- > t t~ g, in pb/GeV."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    unit, rows = np.eye(4), []
    for p in momenta:
        energy = np.hypot(p, TOP)
        square = (ENERGY - energy) ** 2 - p**2  # mass of antitop and gluon
        other = (ENERGY - energy) * (square + TOP**2) / (2 * square)
        other = other + p * (square - TOP**2) / (2 * square) * nodes
        gluon = ENERGY - energy - other
        size = np.sqrt(other**2 - TOP**2)
        along = (gluon**2 - p**2 - size**2) / (2 * p)
        across = np.sqrt(np.maximum(size**2 - along**2, 0))
        zero = np.zeros(order)
        one = np.tile([energy, 0, 0, p], (order, 1))
        two = np.stack([other, across, zero, along], 1)
        k = np.array([ENERGY, 0, 0, 0]) - one - two
        a, b = (2 * (x * k @ METRIC)[:, None, None] for x in (one, two))
        left, right = slash(one + k) + TOP * unit, -slash(two + k) + TOP * unit
        first, second = slash(one) + TOP * unit, slash(two) - TOP * unit
        total = 0.0
        for m in range(4):
            for n in range(4):
                u, v = GAMMA[m], GAMMA[n]
                amplitude = v @ left @ u / a + u @ right @ v / b
                conjugate = u @ left @ v / a + v @ right @ u / b
                trace = np.einsum(
                    "nab,nbc,ncd,nda->n", first, amplitude, second, conjugate
                )
                total = total + METRIC[m] * METRIC[n] * trace.real
        measure = weights * p * (square - TOP**2) / (2 * square) * p / energy
        rows.append(measure @ total)
    factor = COUPLING / (6 * ENERGY**4) / (4 * (2 * np.pi) ** 3)
    return np.array(rows) * factor * 3 * 4 / 3 * 4 * np.pi * STRONG * UNIT


def exact():
    """LO, the NLO correction to the sum, and the bins below the last one."""
    v = (1 - 4 * TOP**2 / ENERGY**2) ** 0.5
    lo = 4 * np.pi * ALPHA**2 / (3 * ENERGY**2) * 4 / 3 * v * (3 - v**2) / 2 * UNIT

    def dilogarithm(x):
        y = (np.polynomial.legendre.leggauss(200)[0] + 1) / 2
        w = np.polynomial.legendre.leggauss(200)[1] / 2
        return -(w * 2 * y) @ (np.log(1 - x * y**2) / y**2)

    ratio = np.log((1 + v) / (1 - v))
    terms = [
        (2, (1 - v) / (1 + v)),
        (2, (1 + v) / 2),
        (-2, (1 - v) / 2),
        (-4, v),
        (1, v**2),
    ]
    a = np.pi**2 / 6 + np.log((1 + v) / 2) * ratio
    a = (1 + v**2) * (a + sum(c * dilogarithm(x) for c, x in terms))
    a += 3 * v * np.log((1 - v**2) / (4 * v)) - v * np.log(v)
    p, q = (33 + 22 * v**2 - 7 * v**4) / 24, 5 * v / 4 - 3 * v**3 / 4
    change = a / v + (p * ratio + q) / (v * (1 - v**2 / 3))
    nodes, weights = np.polynomial.legendre.leggauss(16)
    tail = [
        weights / 2 * (b - a) @ emission(a + (b - a) * (nodes + 1) / 2)
        for a, b in zip(EDGES[:-2], EDGES[1:-1])
    ]
    return lo, lo * 4 / 3 * STRONG / np.pi * change, np.array(tail)


def call(card, commands, environment=None, options=()):
    argv = [str(program("second")), *options, str(card), "run"]
    argv += ["-D", "sampling_channels=monte_carlo", "-c", "; ".join(commands)]
    result = subprocess.run(
        argv,
        cwd=REPO,
        env={**os.environ, **(environment or {})},
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        check=False,
    )
    return re.sub(r"\x1b\[[0-9;]*m", "", result.stdout + result.stderr)


def state():
    """Generate the two graphs once and return the run card."""
    folder = WORK / "states" / "top_pairs"
    card = WORK / "cards" / "top_pairs.toml"
    card.parent.mkdir(parents=True, exist_ok=True)
    text = (HERE / "card.toml").read_text()
    text = text[: text.index('[[command_blocks]]\nname = "generate"')] + GENERATE
    values = {
        "STATE": str(folder),
        "GRAPH": "top_pairs",
        "REPRESENTATIONS": '["cff"]',
        "PROJECTED_4D_UV": "false",
        "SKIP_THRESHOLDS": "true",
        "LTD_LEVEL": "",
    }
    card.write_text(re.sub(r"@(\w+)@", lambda match: values.get(match[1], ""), text))
    if not folder.exists():
        log = call(card, ["run generate", "quit -n"])
        if not folder.exists():
            raise SystemExit(log[-3000:])
    return card


def evaluate(card, x, choice, threads):
    """Values of points in the unit cube, and their events; not a number where the channel does not exist."""
    with tempfile.TemporaryDirectory(dir=WORK) as folder:
        source, values, events = (
            Path(folder, name) for name in ("in", "out", "events")
        )
        header = struct.pack("<4Q", *x.shape, choice.shape[1], 0)
        source.write_bytes(
            header + x.astype("<f8").tobytes() + choice.astype("<u8").tobytes()
        )
        commands = [
            "run set_model_parameters configure_runtime",
            f"set process {NAME} defaults",
            f"set process {NAME} kv general.generate_events=true",
            f"inspect {NAME} -x 0.5 0.5",
            "quit -n",
        ]
        environment = {
            "GL_BATCH_IN": str(source),
            "GL_BATCH_OUT": str(values),
            "GL_BATCH_EVENTS": str(events),
            "GL_BATCH_THREADS": str(threads),
        }
        log = call(card, commands, environment, ["--read-only-state"])
        if not values.exists():
            raise SystemExit(log[-3000:])
        return np.fromfile(values, "<f8").reshape(len(x), 8)[:, 0], read(events)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--points", type=float, default=2e6)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--seed", type=int, default=1)
    arguments = parser.parse_args()
    card, random = state(), np.random.default_rng(arguments.seed)
    channels = np.array(
        [(graph, channel) for graph in range(2) for channel in range(8)]
    )
    found, _ = evaluate(card, random.random((len(channels), 6)), channels, 1)
    channels = channels[np.isfinite(found)]
    lo, change, tail = exact()
    methods = {
        f"smooth edges, unit {LARGEST / units:.0f} GeV": matrix(
            OBSERVABLE, EDGES, local_steps(OBSERVABLE, EDGES, units)
        )
        for units in (240, 120, 48)
    }
    # first and second moments of the bins and of the sum, for every channel
    moments = {name: np.zeros((2, len(channels), len(EDGES))) for name in methods}
    count, part = np.zeros(len(channels)), 25000 * len(channels)
    for _ in range(max(1, round(arguments.points / part))):
        which = np.repeat(np.arange(len(channels)), 25000)
        value, groups = evaluate(
            card, random.random((part, 6)), channels[which], arguments.threads
        )
        rows = {name: np.zeros((part, len(EDGES))) for name in methods}
        for points, layout, numbers in groups:
            if layout:
                sums = fill(OBSERVABLE, layout, numbers)
                for name, bins in methods.items():
                    rows[name][points, :-1] = sums @ bins.T
        for name in methods:
            rows[name][:, -1] = np.nan_to_num(value)
            for power in (1, 2):
                np.add.at(moments[name][power - 1], which, rows[name] ** power)
        count += 25000
    print(f"{int(count.sum())} points, {len(channels)} channels")
    for name, (first, second) in moments.items():
        mean = first / count[:, None]
        error = np.sqrt(((second / count[:, None] - mean**2) / count[:, None]).sum(0))
        mean = mean.sum(0)
        if name == next(iter(methods)):
            print(
                f"sum: NLO correction {100 * mean[-1] / lo:.3f} +- {100 * error[-1] / lo:.3f} %",
                f"of LO, known {100 * change / lo:.3f} %",
            )
            print("exact bins in pb:", " ".join(f"{x:.3e}" for x in tail))
        pull = (mean[:-2] - tail) / error[:-2]
        print(f"{name}: chi2/n {np.mean(pull**2):.2f}, ratios to the exact bins")
        ratios = zip(mean[:-2] / tail, error[:-2] / tail)
        print("   ", " ".join(f"{x:.3f}({1000 * e:.0f})" for x, e in ratios))


if __name__ == "__main__":
    main()
