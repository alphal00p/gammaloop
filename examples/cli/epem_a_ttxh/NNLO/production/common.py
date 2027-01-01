"""Shared parts of the ttH NNLO production: folders, program calls and the sums of a run.

Folders: everything that is generated goes to TTH_WORK (default: ./tth_nnlo_work).
Programs: TTH_WORK/bin/gammaloop_first and gammaloop_second, see README.md.
"""

import functools
import hashlib
import json
import os
import re
import shutil
import struct
import subprocess
import tarfile
import tempfile
import threading
from pathlib import Path

import numpy as np

from higgs_path import AXES, FIRST, fixed_higgs, split_name, switch
from observables import for_program

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[4]
WORK = Path(os.environ.get("TTH_WORK", "tth_nnlo_work")).resolve()
GRAPHS = json.loads((HERE / "graphs.json").read_text())
INTEGRAND = "-p epem_a_tth -i NNLO"
LOCK = threading.Lock()
CUTS = 64  # largest number of cuts of a graph

# Envelope of the threshold counterterms, chosen per graph (key "damper" of its sampler file).
LOCALISATION = "subtraction.local_ct_settings.uv_localisation"
DAMPERS = {
    "default": [],
    "noenv": [f"{LOCALISATION}.force_uv_dampers_to_one=true"],
    "sliver95": [
        f"{LOCALISATION}.dynamic_width=true",
        f"{LOCALISATION}.sliver_width=0.95",
        f"{LOCALISATION}.smooth_sliver=true",
        f"{LOCALISATION}.gaussian_width=10.0",
    ],
}
RUNTIME = [
    (
        "subtraction.integrated_ct_settings.range = "
        '{type = "infinite", h_function_settings = {function = "exponential", sigma = 2.0}}'
    ),
    "subtraction.overlap_settings.try_origin = false",
]
SWITCHES = {
    "GL55_CENTER": "1",  # counterterm rays start at the deepest common point of the thresholds
    "GL55_COMOVE": "1",  # that point scales with the momenta in the derivative of a raised cut
    "GL55_WEIGHTS": "1",  # scale-free weights between several start points
    "GL55_DISPLACE": "1",  # the rotated copy of a point is also moved by rounding-size steps
    "GL_LU_SCALE_EXACT": "1",  # the scale of a cut is solved to the last digit
}


def program(version):
    """GammaLoop binary with the first or the second version of the sampler."""
    default = WORK / "bin" / f"gammaloop_{version}"
    path = Path(os.environ.get(f"TTH_PROGRAM_{version.upper()}", default)).resolve()
    if not path.exists():
        raise SystemExit(f"{path} is missing; README.md explains how to build it")
    return path


@functools.cache
def _unpack(archive, folder):
    source = HERE / "data" / archive
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    stamp = folder.with_name(folder.name + ".sha256")
    if not folder.exists() or not stamp.exists() or stamp.read_text() != digest:
        partial = folder.with_name(folder.name + ".partial")
        shutil.rmtree(partial, ignore_errors=True)
        with tarfile.open(source) as files:
            files.extractall(partial, filter="data")
        shutil.rmtree(folder, ignore_errors=True)
        partial.rename(folder)
        stamp.write_text(digest)
    return folder


def unpack(archive, folder):
    """Extract an archive of data/ when it is new or has changed, and return the folder."""
    with LOCK:
        return _unpack(archive, folder)


def sampler_file(sampler, graph):
    """Sampler file of a graph: `sampler` is `first`, `second`, `channel_lists` or a folder.

    `first_higgs` and `second_higgs` are the same samplers for a fixed Higgs momentum, see
    higgs_path.py; `first_higgs140` has another limit, `first_higgs170from160` draws only
    Higgs momenta above 160 GeV.
    """
    if parts := split_name(sampler):
        source = sampler_file(parts[0], graph)
        with LOCK:
            return fixed_higgs(source, *parts[1:])
    if sampler in ("first", "second"):
        folder = unpack(f"samplers_{sampler}.tar.xz", WORK / "samplers" / sampler)
    elif sampler == "channel_lists":
        folder = unpack("channel_lists.tar.xz", WORK / "samplers" / sampler)
    else:
        folder = Path(sampler).resolve()
    return folder / f"{graph}.json"


def card(graph):
    """Write the run card of a graph and return its path."""
    settings = GRAPHS[graph]
    path = WORK / "cards" / f"{graph}.toml"
    path.parent.mkdir(parents=True, exist_ok=True)
    ltd = "ltd" in settings["representations"]
    values = {
        "GRAPH": graph,
        "GRAPH_FILE": (HERE / settings["graph"]).resolve(),
        "STATE": WORK / "states" / graph,
        "REPRESENTATIONS": json.dumps(settings["representations"]),
        "PROJECTED_4D_UV": json.dumps(settings["projected_4d_uv"]),
        "SKIP_THRESHOLDS": json.dumps(settings["skip_thresholds_that_are_cuts"]),
        "LTD_LEVEL": (
            '{ precision = "Double", three_dimensional_representation = "ltd", '
            "required_precision_for_re = 1e-6, required_precision_for_im = 1e-6, "
            "escalate_for_large_weight_threshold = 0.9 },"
            if ltd
            else ""
        ),
    }
    text = (HERE / "card.toml").read_text()
    text = re.sub(r"@(\w+)@", lambda match: str(values[match.group(1)]), text)
    path.write_text(text)
    return path


def call(
    version,
    graph,
    commands,
    environment,
    damper="default",
    read_only=True,
    settings=(),
):
    """Run GammaLoop commands on the state of a graph; returns the output without colours.

    `settings` are changes to the run card, such as `general.m_uv=100.0`.
    """
    setup = [
        "run set_model_parameters configure_runtime",
        f"set process {INTEGRAND} defaults",
    ]
    if changes := [*DAMPERS[damper], *settings]:
        setup.append(f"set process {INTEGRAND} kv {' '.join(changes)}")
    setup += [f"set process {INTEGRAND} string '{setting}'" for setting in RUNTIME]
    argv = [str(program(version))]
    if read_only:
        argv.append("--read-only-state")
    argv += [str(card(graph)), "run", "-D", "sampling_channels=monte_carlo"]
    argv += ["-c", "; ".join([*setup, *commands, "quit -n"])]
    inherited = {
        key: value
        for key, value in os.environ.items()
        if not key.startswith(
            ("GL_BATCH", "GL55_", "GL66_", "GL_LU", "GL_PRODUCT", "GL_OWN")
        )
    }
    result = subprocess.run(
        argv,
        cwd=REPO,
        env={**inherited, **SWITCHES, **environment},
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    return result.returncode, re.sub(r"\x1b\[[0-9;]*m", "", result.stdout)


def scratch():
    folder = WORK / "tmp"
    folder.mkdir(parents=True, exist_ok=True)
    return tempfile.TemporaryDirectory(dir=folder)


def run(
    graph,
    sampler,
    version,
    tasks,
    seed,
    threads,
    top=100,
    settings=(),
    observables=None,
    switches=None,
    **options,
):
    """Integrate with recorded evaluations. `settings` are changes to the run card.

    `tasks` are lists [channel, scrambling, first point, number of points]. The result holds for
    every task: accepted points, sum, sum of squares, sum of absolute values, largest weight,
    difference of the two copies, undecided start points, double-double evaluations, ordinary
    evaluations, points without value, points with a single evaluation. With a fixed Higgs momentum
    there are also `cells`, the sums of the weights and of their squares in the cells of
    higgs_path.AXES, as an array [task, cell, 2]. With `observables` (definitions as in
    observables.json) the array `histograms` [task, number] holds the numbers of all of them, see
    observables.py. `switches` are further environment variables of the program.
    """
    path = sampler_file(sampler, graph)
    data = json.loads(path.read_text())
    with scratch() as folder:
        job, output = Path(folder, "job.json"), Path(folder, "out.json")
        cells = Path(folder, "cells.bin")
        histograms = Path(folder, "histograms.bin")
        if "flow" in data:
            options["histograms"] = {"output": str(cells), "axes": AXES}
        if observables:
            options["observables"] = for_program(observables)
            options["observables_output"] = str(histograms)
        job.write_text(
            json.dumps(
                {
                    "sampler": str(path),
                    "sobol": str(HERE / "data" / "sobol.json"),
                    "output": str(output),
                    "seed": seed,
                    "tolerance": [3e-4, 1e-5],
                    "top": top,
                    "tasks": tasks,
                    **options,
                }
            )
        )
        environment = {
            "GL55_PRODUCE": str(job),
            "GL_BATCH_THREADS": str(threads),
            "GL55_FIBERS": "0",
            "GL66_REST": str(data["rest"]),
        }
        if "flow" in data:
            environment["GL_LU_FLOW"] = switch(data)
        environment.update(switches or {})
        point = " ".join(["0.5"] * 12)
        code, log = call(
            version,
            graph,
            [f"inspect {INTEGRAND} -m -x {point}"],
            environment,
            data["damper"],
            settings=settings,
        )
        if not output.exists():
            raise RuntimeError(f"{graph}: exit status {code}\n{log[-2500:]}")
        result = json.loads(output.read_text())
        if "flow" in data:
            result["cells"] = np.fromfile(cells, "<f8").reshape(
                len(tasks), FIRST[-1], 2
            )
        if observables:
            result["observables"] = observables
            result["histograms"] = np.fromfile(histograms, "<f8").reshape(
                len(tasks), -1
            )
    # The largest samples are repeated in arbitrary precision, in batches of `top`, until a batch
    # needs no correction. If the list ends before that, the sums still contain false values.
    checked, points = result["checked"], sum(sums[0] for sums in result["sums"])
    if checked < points and any(
        index >= checked - top for index, _, _ in result["corrected"]
    ):
        raise RuntimeError(
            f"{graph}: false values up to the end of the {checked} largest samples; "
            "probably one channel got far too many draws"
        )
    result.update(sampler=str(sampler), program=version, seed=seed)
    if settings:
        result["settings"] = list(settings)
    return result


def evaluate(
    graph,
    sampler,
    version,
    points,
    threads,
    arbitrary=False,
    rest=None,
    factors=None,
    environment=None,
    particle=None,
):
    """GammaLoop's ordinary evaluation of loop momenta given in the basis of the sampler.

    With `factors`, the rotated copy that tests the precision is evaluated only where the value times
    its factor exceeds 0.1. With `particle`, a PDG number, the result has the additional array
    [point, cut, 5] with the weight of every cut and the momentum E, px, py, pz of this particle.
    """
    data = json.loads(sampler_file(sampler, graph).read_text())
    points = np.asarray(points, float).reshape(len(points), 4, 3)
    if data["routing"] is not None:
        points = np.einsum("ij,njx->nix", np.array(data["routing"], float), points)
    points = np.ascontiguousarray(points.reshape(len(points), 12), dtype="<f8")
    with scratch() as folder:
        source, output = Path(folder, "in.bin"), Path(folder, "out.bin")
        source.write_bytes(struct.pack("<4Q", *points.shape, 0, 1) + points.tobytes())
        if factors is not None:
            Path(folder, "factors.bin").write_bytes(
                np.asarray(factors, "<f8").tobytes()
            )
            environment = {
                "GL_BATCH_WGT": str(Path(folder, "factors.bin")),
                "GL55_ROT": "0.1",
                "GL55_ROT_REF": "1.0",
                **(environment or {}),
            }
        cuts = 0 if particle is None else CUTS
        environment = {
            **(environment or {}),
            "GL_BATCH_IN": str(source),
            "GL_BATCH_OUT": str(output),
            "GL_BATCH_THREADS": str(threads),
            "GL_BATCH_CUTS": str(cuts),
            **({} if particle is None else {"GL_BATCH_PDG": str(particle)}),
            "GL55_FIBERS": "0" if arbitrary else "32",
            "GL66_REST": str(data["rest"] if rest is None else rest),
        }
        if "flow" in data:
            environment["GL_LU_FLOW"] = switch(data)
        inspect = f"inspect {INTEGRAND} -m {'-f ' if arbitrary else ''}-x 0.5 0.5"
        settings = [] if particle is None else ["general.generate_events=true"]
        code, log = call(
            version, graph, [inspect], environment, data["damper"], settings=settings
        )
        if not output.exists():
            raise RuntimeError(f"{graph}: exit status {code}\n{log[-2500:]}")
        values = np.fromfile(output, "<f8").reshape(len(points), 8 + 6 * cuts)
    if particle is None:
        return values[:, 0].copy()
    events = values[:, 8:].reshape(len(points), cuts, 6)[:, :, [0, 2, 3, 4, 5]]
    return values[:, 0].copy(), events


def repair_squares(run):
    """Restore sums of squares that lost their digits.

    A false value of 1e10 or more times the mean, corrected later, leaves nothing of the other
    squares of its task. The mean square of the other tasks of the channel is taken instead.
    """
    tasks, sums = np.array(run["tasks"]), np.array(run["sums"], float)
    largest = np.zeros(len(tasks))
    for task, old, _ in run["corrected"]:
        largest[task] = max(largest[task], abs(old))
    bad = largest**2 * 1e-15 > 1e-3 * sums[:, 3] ** 2 / np.maximum(sums[:, 0], 1)
    for task in np.where(bad)[0]:
        good = (tasks[:, 0] == tasks[task, 0]) & ~bad
        good = good if good.any() else ~bad
        sums[task, 2] = sums[good, 2].sum() / tasks[good, 3].sum() * tasks[task, 3]
    return tasks, sums


class Estimate:
    """Integral of one graph from runs that continue the same sequences of points."""

    def __init__(self, graph, runs):
        self.graph, self.sampler, self.program = (
            graph,
            runs[0]["sampler"],
            runs[0]["program"],
        )
        self.seed, self.settings = runs[0]["seed"], runs[0].get("settings", [])
        self.weights = np.array(
            json.loads(sampler_file(self.sampler, graph).read_text())["weights"]
        )
        reached = {}
        for item in runs:
            if (item["sampler"], item["seed"]) != (self.sampler, self.seed):
                raise ValueError(f"{graph}: runs with different sequences")
            if item.get("settings", []) != self.settings:
                raise ValueError(f"{graph}: runs with different settings")
            for channel, scrambling, first, count in item["tasks"]:
                if reached.get((channel, scrambling), 0) != first:
                    raise ValueError(f"{graph}: the sequences do not continue")
                reached[channel, scrambling] = first + count
        repaired = [repair_squares(item) for item in runs]
        tasks = np.concatenate([item[0] for item in repaired])
        sums = np.concatenate([item[1] for item in repaired])
        size, scramblings = len(self.weights), np.unique(tasks[:, 1])
        self.scramblings = len(scramblings)
        draws, totals = np.zeros((2, self.scramblings, size))
        for row, scrambling in enumerate(scramblings):
            chosen = tasks[:, 1] == scrambling
            draws[row] = np.bincount(tasks[chosen, 0], tasks[chosen, 3], size)
            totals[row] = np.bincount(tasks[chosen, 0], sums[chosen, 1], size)
        means = np.where(draws > 0, totals / np.maximum(draws, 1), 0)
        self.parts = means * self.weights  # per scrambling and channel
        # per channel: draws, variance of the mean (scramblings), variance of one draw
        self.draws = draws.sum(0)
        self.variance = means.var(0, ddof=1) / self.scramblings
        square = np.bincount(tasks[:, 0], sums[:, 2], size) / np.maximum(self.draws, 1)
        mean = totals.sum(0) / np.maximum(self.draws, 1)
        self.spread = np.where(self.draws > 0, np.maximum(square - mean**2, 0), 0)
        accepted = np.bincount(tasks[:, 0], sums[:, 0], size)
        self.accepted = np.where(
            self.draws > 0, accepted / np.maximum(self.draws, 1), 0
        )
        self.points = sums[:, 0].sum()
        self.seconds = sum(
            sum(
                item["seconds"][key]
                for key in ("sampler", "replay", "precise", "standard")
            )
            + item["threads"] * item["seconds"].get("arb_wall", 0)
            for item in runs
        )
        # results of the independent scramblings
        self.estimates = means @ self.weights
        self.value = self.estimates.mean()
        self.error = self.estimates.std(ddof=1) / self.scramblings**0.5
        self.channel_error = float((self.weights**2 * self.variance).sum() ** 0.5)
        used = self.draws > 0
        self.random_error = float(
            (self.weights[used] ** 2 * self.spread[used] / self.draws[used]).sum()
            ** 0.5
        )


def run_folder(name):
    """Folder with the results of a run: a path, a stored run (`run1`) or test (`scale/mu182`)."""
    folder = Path(name)
    if not folder.exists():
        for archive in ("runs", "tests"):
            stored = unpack(f"{archive}.tar.xz", WORK / f"stored_{archive}") / name
            folder = stored if stored.exists() else folder
    if not folder.exists():
        raise SystemExit(f"no runs in {name}")
    return folder


def read_runs(sources):
    """{graph: {(sampler, seed): Estimate}} of run folders or stored runs (`run1`, ...).

    `run4:GL286,GL302` takes only these graphs of a run.
    """
    collected = {}
    for source in sources:
        name, _, graphs = str(source).partition(":")
        for path in sorted(run_folder(name).glob("GL*.json")):
            if graphs and path.stem not in graphs.split(","):
                continue
            item = json.loads(path.read_text())
            key = (item["sampler"], item["seed"])
            collected.setdefault(path.stem, {}).setdefault(key, []).append(item)
    return {
        graph: {key: Estimate(graph, runs) for key, runs in by_key.items()}
        for graph, by_key in sorted(collected.items())
    }
