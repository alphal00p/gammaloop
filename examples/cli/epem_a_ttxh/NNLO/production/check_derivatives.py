"""Test of the weights for the derivatives of observables, point by point.

check_derivatives.py GL244,GL014 [--points 100] [--threads 8]

The weight of a cut is the residue of h(t) f(t), with the function h of Local Unitarity. Like an observable, h is differentiated in
cuts with a repeated propagator. With two functions h and r = h2 / h1, the weights w0, w1, w2 of an event for the function itself
and its first two Taylor coefficients in t / t* must obey

    w0[h2] = r w0[h1] + r' w1[h1] + r'' w2[h1] / 2,    w1[h2] = r w1[h1] + r' w2[h1],    w2[h2] = r w2[h1],

in every point and with all counterterms. The points come from the sampler, and the evaluation is in arbitrary precision.
"""

import argparse
import json
import struct
from pathlib import Path

import numpy as np

from common import GRAPHS, INTEGRAND, SWITCHES, call, run, sampler_file, scratch
from higgs_path import HIGGS

WIDTHS = (1.0, 1.4)  # of h(t) ~ exp(2 - t^2 / width^2 - width^2 / t^2) / width


def sample(graph, count, threads):
    """Momenta of points drawn by all channels, in the basis of the sampler."""
    data = json.loads(sampler_file("first", graph).read_text())
    used = np.flatnonzero(np.array(data["weights"]) > 0)
    tasks = [[int(channel), 0, 0, 64] for channel in used]
    with scratch() as folder:
        file = str(Path(folder, "points"))
        run(graph, "first", "second", tasks, 1, threads, top=0, collect=file)
        momenta = np.fromfile(file, "<f8").reshape(-1, 15)[:, 1:13]
    return momenta[np.linspace(0, len(momenta) - 1, count).astype(int)], data


def evaluate(graph, momenta, data, width, threads):
    """Events of the points with this width of h."""
    k = momenta.reshape(-1, 4, 3)
    if data["routing"] is not None:
        k = np.einsum("ij,njx->nix", np.array(data["routing"], float), k)
    exact = SWITCHES.pop("GL_LU_SCALE_EXACT")  # replaces h(t) by 1/t
    try:
        with scratch() as folder:
            source, output, events = (Path(folder, x) for x in ("in", "out", "events"))
            header = struct.pack("<4Q", len(k), 12, 0, 1)
            source.write_bytes(header + np.ascontiguousarray(k, "<f8").tobytes())
            _, log = call(
                "second",
                graph,
                [f"inspect {INTEGRAND} -m -f -x 0.5 0.5"],
                {
                    "GL_BATCH_IN": str(source),
                    "GL_BATCH_OUT": str(output),
                    "GL_BATCH_EVENTS": str(events),
                    "GL_BATCH_THREADS": str(threads),
                    "GL55_FIBERS": "0",
                    "GL66_REST": str(data["rest"]),
                },
                data["damper"],
                settings=["general.generate_events=true", f"h_function.sigma={width}"],
            )
            if not events.exists():
                raise RuntimeError(log[-3000:])
            with events.open() as lines:
                found = dict(map(json.loads, lines))
    finally:
        SWITCHES["GL_LU_SCALE_EXACT"] = exact
    return [found[number] for number in range(len(k))]


def compare(graph, count, threads):
    """{(cut, derivatives): deviations [point, 3], and those without the derivatives}"""
    momenta, data = sample(graph, count, threads)
    first, second = (evaluate(graph, momenta, data, w, threads) for w in WIDTHS)
    (line,) = np.flatnonzero(np.abs(np.array(data["m"]) - HIGGS) < 1)
    signature = np.array(data["S"][line], float)
    higgs = np.einsum("l,nlx->nx", signature, momenta.reshape(-1, 4, 3))
    a, b = WIDTHS
    p, q = 1 / b**2 - 1 / a**2, b**2 - a**2
    result = {}
    for size, one, two in zip(np.linalg.norm(higgs, axis=1), first, second):
        for event in one["layout"]:
            at = event["momenta"] + 4 * event["pdgs"].index(25)
            t = np.linalg.norm(one["numbers"][at + 1 : at + 4]) / size
            w, found = np.zeros((2, 3))
            for weights, events in ((w, one), (found, two)):
                part = slice(event["weight"], event["weight"] + event["orders"] + 1)
                weights[: event["orders"] + 1] = events["numbers"][part]
            r = a / b * np.exp(-(t**2) * p - q / t**2)
            u1, u2 = -2 * t**2 * p + 2 * q / t**2, -2 * t**2 * p - 6 * q / t**2
            right = [w[0] + u1 * w[1] + (u2 + u1**2) * w[2] / 2, w[1] + u1 * w[2], w[2]]
            used = event["orders"] + 1
            if (np.abs(found[:used]) > 1e-250).all():
                change = np.abs(found - r * np.array(right))[:used] / np.abs(
                    found[:used]
                )
                without = abs(found[0] - r * w[0]) / abs(found[0])
                row = result.setdefault((event["cut"], event["orders"]), ([], []))
                row[0].append(change.max())
                row[1].append(without)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graphs", help="comma-separated")
    parser.add_argument("--points", type=int, default=100)
    parser.add_argument("--threads", type=int, default=8)
    arguments = parser.parse_args()
    for graph in arguments.graphs.split(","):
        if graph not in GRAPHS:
            raise SystemExit(f"no graph {graph}")
        result = compare(graph, arguments.points, arguments.threads)
        for (cut, orders), (change, without) in sorted(result.items()):
            print(
                f"{graph} cut {cut}, {orders} derivatives, {len(change)} points:",
                f"largest relative deviation {max(change):.1e},",
                f"median without the derivatives {np.median(without):.1e}",
            )


if __name__ == "__main__":
    main()
