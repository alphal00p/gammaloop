"""Scale dependence of the Higgs momentum distribution against the renormalisation group.

higgs_scale.py [CENTRAL DOUBLE] [--edges 0,20,40,...] [--quantity momentum]

CENTRAL and DOUBLE are runs of the same points with a fixed Higgs momentum at mu = 91.188 and 182.376 GeV, as
folders or as files written by higgs.py --store; the default are the stored ones. The
renormalisation group holds in every bin. It needs the LO and NLO distributions, which come from a
quadrature and from MadGraph (higgs_lo.py), so this also tests the assignment of the weights to the bins.
"""

import argparse
import json

import numpy as np

from common import HERE
from higgs import read
from scale import expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    stored = [HERE / "data" / f"higgs_scale_{scale}.npz" for scale in (91, 182)]
    parser.add_argument("central", nargs="?", default=stored[0])
    parser.add_argument("double", nargs="?", default=stored[1])
    parser.add_argument("--edges", default="0,20,40,60,80,100,120,140,160,180")
    parser.add_argument("--quantity", default="momentum")
    arguments = parser.parse_args()
    edges = np.array([float(edge) for edge in arguments.edges.split(",")])
    runs, _ = read([arguments.central])
    other_runs, _ = read([arguments.double])
    change, square = np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
    for graph, (second,) in other_runs.items():
        (first,) = runs[graph]
        if first.key != second.key or first.points != second.points:
            raise SystemExit(f"{graph}: the runs have different points")
        before, _ = first.bins(arguments.quantity, edges)
        after, _ = second.bins(arguments.quantity, edges)
        change += (after - before).mean(0)
        square += (after - before).var(0, ddof=1) / len(before)
    reference = json.loads((HERE / "data" / "higgs_lo_nlo.json").read_text())
    fine = np.array(reference["edges"])
    bins = np.digitize((fine[:-1] + fine[1:]) / 2, edges) - 1
    inside = (bins >= 0) & (bins < len(edges) - 1)
    known = reference[arguments.quantity]

    def collect(name):
        return np.bincount(bins[inside], np.array(known[name])[inside], len(edges) - 1)

    lo, nlo = collect("lo"), collect("nlo_on_shell_yukawa")
    error = np.bincount(
        bins[inside], np.array(known["nlo_error"])[inside] ** 2, len(edges) - 1
    )
    log = np.log(4)
    single, double = expected(nlo, lo)["sum"]
    theory = single * log + double * log**2
    slope = expected(nlo + 1e-6, lo)["sum"][0] - single
    spread = np.sqrt(square)
    theory_error = np.abs(slope) * 1e6 * np.sqrt(error) * log
    pulls = (change - theory) / np.hypot(spread, theory_error)
    print(
        f"{len(other_runs)} graphs, {arguments.quantity}, change from mu0 to 2 mu0 in pb"
    )
    for row in zip(edges[:-1], edges[1:], change, spread, theory, theory_error, pulls):
        low, high, found, a, wanted, b, pull = row
        print(
            f"{low:6.1f} {high:6.1f}  {found:+.3e} +- {a:.1e}, expected {wanted:+.3e}",
            f"+- {b:.1e}, {pull:+.1f} sigma, ratio {found / wanted:.3f}",
        )
    print(f"mean square of the pulls {np.mean(pulls**2):.2f}")
    total = np.hypot(np.linalg.norm(spread), np.linalg.norm(theory_error))
    print(f"sum {change.sum():+.3e}, expected {theory.sum():+.3e} +- {total:.1e}")


if __name__ == "__main__":
    main()
