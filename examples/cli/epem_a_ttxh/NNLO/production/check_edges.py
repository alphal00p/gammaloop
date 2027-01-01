"""Systematic error of the fitted edges of distribution.py for a known spectrum, without random numbers.

check_edges.py [--windows 40,60,80]

The spectrum is LO times the terms of the NNLO correction that are known for slow tops (higgs_threshold.py) plus
the constant REST in units of (alpha_s / pi)^2, which describes what is left of the result between 100 and 130 GeV. Its
shape is close to that of the result. The bins with smooth edges are compared with the exact ones. The distribution
in the cosine needs no such test: a single photon only gives 1 and the square of the cosine, and the edges are exact for them.
"""

import argparse
import json

import numpy as np

from common import HERE
from distribution_lo import lower_orders
from higgs_lo import density
from higgs_path import LARGEST
from higgs_threshold import known_terms, velocity
from observables import cardinal, fitted_steps
from scale import A

CONSTANT, REST = -11.0, 22.0


def spectrum(edges, order=8):
    """Momenta, their weights, and the second angular moment relative to the total."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    x = (nodes + 1) / 2
    widths = np.diff(edges)[:, None]
    momenta = (edges[:-1, None] + widths * np.sin(np.pi / 2 * x) ** 2).ravel()
    weights = (widths * np.pi / 4 * np.sin(np.pi * x) * weights).ravel()
    s0, s2 = density(momenta)
    correction = sum(known_terms(velocity(momenta), CONSTANT)) + REST * A**2
    return momenta, weights * s0 * correction, s2 / s0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--windows", default="40,60,80", help="in GeV")
    arguments = parser.parse_args()
    definitions = json.loads((HERE / "observables.json").read_text())
    nodes, weights = np.polynomial.legendre.leggauss(200)
    cosine, weights = (nodes + 1) / 2, weights / 2
    for name in ("higgs_momentum", "higgs_transverse"):
        definition = definitions[name]
        grid, edges = (
            definition["splines"],
            np.array(definition["bins"]["edges"], float),
        )
        width = grid["high"] / grid["intervals"]
        knots = np.append(np.arange(grid["intervals"]) * width, LARGEST)
        inner = edges[edges < LARGEST]
        momenta, size, ratio = spectrum(np.unique(np.append(knots, inner).round(9)))
        numbers = np.arange(grid["intervals"] + 3)
        if name == "higgs_momentum":
            splines = size @ cardinal(momenta[:, None] / width - numbers + 3)
            above = (momenta > edges[:, None]) @ size
        else:
            angular = 1 + 2.5 * ratio[:, None] * (3 * cosine**2 - 1)
            values = momenta[:, None] * np.sqrt(1 - cosine**2)
            splines = np.zeros(len(numbers))
            for p, w, f in zip(values, size, angular * weights):
                splines += w * f @ cardinal(p[:, None] / width - numbers + 3)
            c = np.sqrt(np.maximum(1 - (edges[:, None] / momenta) ** 2, 0))
            above = (c + 2.5 * ratio * (c**3 - c)) @ size
        exact = above[:-1] - above[1:]
        lo = lower_orders(name, edges)[0]
        print(f"{name}: content of the bins in % of LO")
        print("  spectrum  ", *(f"{100 * x:+7.2f}" for x in exact / lo))
        for window in map(float, arguments.windows.split(",")):
            steps = fitted_steps(definition, edges, window) @ splines
            change = (steps[:-1] - steps[1:] - exact) / lo
            print(f"  window {window:3g}", *(f"{100 * x:+7.3f}" for x in change))


if __name__ == "__main__":
    main()
