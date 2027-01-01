"""Test of the NNLO correction at the end of the Higgs momentum spectrum, where the tops are slow.

higgs_threshold.py [RUN ...] [--edges 130,140,150,160,180]

With the velocity b of the tops in their common frame, a = alpha_s / pi and L = ln(mt^2 / mu^2), the NNLO
correction divided by LO is

    a^2 { CF^2 pi^4 / (12 b^2)
          + CF pi^2 / (2 b) [k + CA (31/36 - 11/6 ln 2b) + TF (-5/9 + 2/3 ln 2b) - b0 L]
          - pi^2 ln b (CF CA + 2/3 CF^2) + c + O(b) }.

The first lines come from the gluon exchange between the slow tops. They do not depend on the process that
makes the pair in this spin state and are taken from e+ e- > t t~ (Czarnecki and Melnikov, Phys. Rev.
Lett. 80 (1998) 2531), with one massless flavour. k is the constant of the NLO correction,
a [CF pi^2 / (2 b) + k], and comes from the histograms of MadGraph (higgs_lo.py). The constant c is not
known for t t~ H. The test is that the rest, divided by a^2 LO, does not grow towards the end of the spectrum.

RUN are the runs for higgs.py, by default the stored ones.
"""

import argparse
import json

import numpy as np

from common import HERE
from higgs import corrected, read
from higgs_lo import density
from higgs_path import ENERGY, HIGGS, LARGEST, TOP
from scale import CA, CF, MT, MU, TF, A, beta

LOG = np.log(MT**2 / MU**2)


def velocity(momentum):
    mass2 = ENERGY**2 + HIGGS**2 - 2 * ENERGY * np.hypot(momentum, HIGGS)
    return np.sqrt(np.maximum(1 - 4 * TOP**2 / mass2, 0))


def known_terms(b, constant):
    """The terms of the NNLO correction divided by LO, with the constant k of the NLO correction."""
    log = np.log(2 * b)
    bracket = (
        constant
        + CA * (31 / 36 - 11 / 6 * log)
        + TF * (-5 / 9 + 2 / 3 * log)
        - beta(2) * LOG
    )
    return (
        A**2 * CF**2 * np.pi**4 / (12 * b**2),
        A**2 * CF * np.pi**2 / (2 * b) * bracket,
        -(A**2) * np.pi**2 * np.log(b) * (CF * CA + 2 / 3 * CF**2),
    )


def singular(low, high, reference, order=40):
    """LO, mean velocity and the known terms in pb for one bin."""
    nodes, measure = np.polynomial.legendre.leggauss(order)
    x, measure = (nodes + 1) / 2, measure / 2
    end = min(high, LARGEST)
    if end == LARGEST:  # square root at the end of the spectrum
        x, measure = 1 - x**2, 2 * x * measure
    momenta = low + (end - low) * x
    weight = density(momenta)[0] * measure * (end - low)
    b, lo = velocity(momenta), weight.sum()
    edges = np.array(reference["edges"])
    bins = (edges[:-1] > low - 1e-9) & (edges[1:] < high + 1e-9)
    nlo = np.array(reference["momentum"]["nlo_on_shell_yukawa"])[bins].sum() / lo
    nlo += 2 * A * (CF - LOG)  # MS-bar Yukawa coupling
    constant = nlo / A - CF * np.pi**2 / 2 * (weight / b).sum() / lo
    terms = [(weight * term).sum() for term in known_terms(b, constant)]
    return lo, lo / (weight / b).sum(), terms


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="*", default=[HERE / "data" / "higgs.npz"])
    parser.add_argument("--edges", default="100,110,120,130,140,150,160,180")
    arguments = parser.parse_args()
    edges = np.array([float(edge) for edge in arguments.edges.split(",")])
    values, covariance, _ = corrected(*read(arguments.runs), "momentum", edges)
    errors = np.sqrt(np.diag(covariance))
    reference = json.loads((HERE / "data" / "higgs_lo_nlo.json").read_text())
    print(
        "   bin in GeV   b     found in pb           1/b^2       1/b         ln b   ",
        end="",
    )
    print("    rest / (a^2 LO)")
    for low, high, value, error in zip(edges[:-1], edges[1:], values, errors):
        lo, b, terms = singular(low, high, reference)
        rest = (value - sum(terms)) / (A**2 * lo)
        print(
            f"{low:6.1f} {high:6.1f}  {b:.3f}  {value:+.3e} +- {error:.1e} ",
            *(f"{term:+.3e} " for term in terms),
            f" {rest:+.1f} +- {error / (A**2 * lo):.1f}",
        )


if __name__ == "__main__":
    main()
