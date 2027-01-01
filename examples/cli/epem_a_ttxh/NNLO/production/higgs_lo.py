"""LO distribution of the Higgs momentum by quadrature, without GammaLoop, and the NLO correction.

higgs_lo.py MADGRAPH.HwU data/higgs_lo_nlo.json

The direction of the Higgs boson relative to the beams follows from the spin of the photon:

    dsigma / (dp dcos) = 1/2 [s0(p) + 5 s2(p) P2(cos)],

where s0 is the distribution in p, and s2 the one with the additional weight P2(cos). The transverse
momentum distribution is an integral over both.

The NLO correction comes from the histograms of MadGraph5_aMC 3.5.8 with the analysis in
data/analysis_HwU_tth.f (on-shell Yukawa coupling, process and parameters as in scale.py, accuracy 1e-4).
"""

import argparse
import json
import re
from pathlib import Path

import numpy as np

from higgs_path import ENERGY, HIGGS, LARGEST, TOP

ALPHA = 1 / 132.507
YUKAWA = 173.0 * (2**0.5 * 1.166390e-05) ** 0.5 * 2**0.5
UNIT = 0.3893793721e9  # GeV^-2 in pb
SIGMA = [
    np.array([[0, 1], [1, 0]], complex),
    np.array([[0, -1j], [1j, 0]]),
    np.array([[1, 0], [0, -1]], complex),
]
ZERO, ONE = np.zeros((2, 2)), np.eye(2)
GAMMA = np.array(
    [np.block([[ONE, ZERO], [ZERO, -ONE]]).astype(complex)]
    + [np.block([[ZERO, s], [-s, ZERO]]) for s in SIGMA]
)
METRIC = np.array([1.0, -1.0, -1.0, -1.0])


def slash(p):
    return np.einsum("m,nm,mab->nab", METRIC, p, GAMMA)


def squared(p1, p2, h):
    """Lepton times hadron tensor for the momenta [n, 4] of top, antitop and Higgs boson."""
    unit = np.eye(4)
    left, right = slash(p1 + h) + TOP * unit, -slash(p2 + h) + TOP * unit
    a = ((p1 + h) ** 2 @ METRIC - TOP**2)[:, None, None]
    b = ((p2 + h) ** 2 @ METRIC - TOP**2)[:, None, None]
    one, two = slash(p1) + TOP * unit, slash(p2) - TOP * unit
    beams = ENERGY / 2 * np.array([[1.0, 0, 0, 1], [1.0, 0, 0, -1]])
    leptons = np.outer(*beams) + np.outer(*beams[::-1])
    leptons = 4 * (leptons - np.diag(METRIC) * ENERGY**2 / 2)
    total = 0.0
    for m in range(4):
        amplitude = left @ GAMMA[m] / a + GAMMA[m] @ right / b
        for n in np.flatnonzero(leptons[m]):
            conjugate = GAMMA[n] @ left / a + right @ GAMMA[n] / b
            trace = np.einsum("nab,nbc,ncd,nda->n", one, amplitude, two, conjugate)
            total = total + leptons[m, n] * METRIC[m] * METRIC[n] * trace.real
    return total


def density(momenta, order=24):
    """s0 and s2 in pb/GeV at the given Higgs momenta."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    azimuth = 2 * np.pi * (np.arange(order) + 0.5) / order
    c, azimuth = (x.ravel() for x in np.meshgrid(nodes, azimuth, indexing="ij"))
    weights = np.repeat(weights / 2 / order, order)
    s = np.sqrt(1 - c**2)
    rows = []
    for p in np.atleast_1d(momenta):
        higgs = np.hypot(p, HIGGS)
        mass = np.sqrt(ENERGY**2 + HIGGS**2 - 2 * ENERGY * higgs)  # of the top pair
        k = np.sqrt(mass**2 / 4 - TOP**2)
        boost, momentum = (ENERGY - higgs) / mass, -p / mass
        values = []
        for cosine in (0.0, 1.0):
            axis = np.array([np.sqrt(1 - cosine**2), 0, cosine])
            second = np.array([0.0, 1.0, 0.0])
            first = np.cross(second, axis)

            def top(sign):
                along = boost * sign * k * c + momentum * mass / 2
                energy = boost * mass / 2 + momentum * sign * k * c
                across = np.outer(np.cos(azimuth), first) + np.outer(
                    np.sin(azimuth), second
                )
                space = sign * k * s[:, None] * across + np.outer(along, axis)
                return np.column_stack([energy, space])

            boson = np.tile([higgs, *(p * axis)], (len(c), 1))
            values.append(weights @ squared(top(1.0), top(-1.0), boson))
        coupling = (4 * np.pi * ALPHA) ** 2 * (2 / 3) ** 2 * 3 * YUKAWA**2 / 2
        phase_space = p**2 / ((2 * np.pi) ** 2 * 2 * higgs) * 2 * k / mass / (8 * np.pi)
        across, along = np.array(values) * (
            coupling * phase_space / (8 * ENERGY**6) * UNIT
        )
        s2 = (along - across) * 2 / 5 / 1.5
        rows.append((2 * across + 2.5 * s2, s2))
    return np.array(rows).T


def cells(edges, order=10):
    """Integrals of s0 and s2 between the edges."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    rows = []
    for low, high in zip(edges[:-1], edges[1:]):
        high = min(high, LARGEST)
        if low >= LARGEST:
            rows.append((0.0, 0.0))
            continue
        x, measure = (nodes + 1) / 2, weights / 2
        if high == LARGEST:  # square root at the end of the spectrum
            x, measure = 1 - x**2, 2 * x * measure
        momenta = low + (high - low) * x
        rows.append((density(momenta) * measure * (high - low)).sum(1))
    return np.array(rows).T


def transverse(edges, order=60):
    """Integrals of the distribution in the transverse momentum between the edges."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    x, measure = (nodes + 1) / 2, weights / 2

    def below(limit):
        total = 0.0
        if limit > 0:
            total += limit * measure @ density(limit * x)[0]
        if limit < LARGEST:
            y = np.sin(np.pi / 2 * x) ** 2
            momenta = limit + (LARGEST - limit) * y
            jacobian = np.pi / 2 * np.sin(np.pi * x) * (LARGEST - limit)
            s0, s2 = density(momenta)
            c = np.sqrt(1 - (limit / momenta) ** 2)
            total += measure * jacobian @ (s0 * (1 - c) + 2.5 * s2 * (c - c**3))
        return total

    return np.diff([below(min(edge, LARGEST)) for edge in edges])


def read_hwu(path):
    """{title: (values, errors)}"""
    histograms, title = {}, None
    for line in path.read_text().splitlines():
        if start := re.match(r'\s*<histogram>\s+\d+\s+"([^|"]*)', line):
            title, rows = start[1].strip(), []
        elif "<\\histogram>" in line:
            histograms[title], title = np.array(rows)[:, 2:].T, None
        elif title and line.strip():
            rows.append([float(x) for x in line.split()])
    return histograms


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("madgraph", type=Path)
    parser.add_argument("out", type=Path)
    arguments = parser.parse_args()
    edges = np.linspace(0, 180, 73)
    s0, s2 = cells(edges)
    lo = {"momentum": s0, "momentum_p2": s2, "transverse": transverse(edges)}
    histograms = read_hwu(arguments.madgraph)
    result = {"edges": edges.tolist()}
    names = {"momentum": "H p", "momentum_p2": "H p P2", "transverse": "H pt"}
    for quantity, name in names.items():
        (full, full_error), (born, born_error) = (
            histograms[name],
            histograms[f"{name} Born"],
        )
        # The Born part is contained in both histograms.
        error = np.sqrt(np.maximum(full_error**2 - born_error**2, 0))
        known = born_error > 0
        pulls = (born - lo[quantity])[known] / born_error[known]
        print(
            f"{quantity:12} LO {lo[quantity].sum():.8e} pb, NLO correction",
            f"{(full - born).sum():.5e} pb; LO of MadGraph: mean square of the",
            f"deviations {np.mean(pulls**2):.2f}",
        )
        result[quantity] = {
            "lo": lo[quantity].tolist(),
            "nlo_on_shell_yukawa": (full - born).tolist(),
            "nlo_error": error.tolist(),
        }
    arguments.out.write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
