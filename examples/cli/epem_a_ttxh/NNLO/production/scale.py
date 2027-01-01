"""Test of the dependence on the renormalisation scale mu against the renormalisation group.

scale.py [CENTRAL DOUBLE HALF] [--nlo 2.30527e-4 4.8e-8]

CENTRAL, DOUBLE and HALF are runs of the same points at mu = 91.188, 182.376 and 45.594 GeV. Without
them the stored sums are evaluated.

The values of the couplings are the same at all three scales. The cross section is

    sigma = y(mu)^2 [A0 + a A1 + a^2 A2],   a = alpha_s(mu) / pi,

with da/dln(mu^2) = -b0 a^2 and dy/dln(mu^2) = -y (g0 a + g1 a^2), an MS-bar Yukawa coupling y, two
flavours (the massless one and the top) and an on-shell top mass. Because sigma does not depend on
mu order by order, l = ln(mu^2 / mu0^2) enters the NNLO coefficient as

    A2(mu) = A2(mu0) + 2 g1 A0 l + (2 g0 + b0) (A1(mu0) l + g0 A0 l^2).

The graphs with a loop in a gluon line are compared separately: the gluon self-energy X changes the
NLO correction with an on-shell Yukawa coupling by -(a / 4) beta_X l, and the conversion of the
coupling to MS-bar adds the part with the loop X of the two-loop relation between both top masses.

A1 comes from the NLO correction, which was computed with MadGraph5_aMC 3.5.8 (loop_sm, process
"e+ e- > t t~ h / z [QCD]", on-shell Yukawa coupling, parameters of card.toml, fixed order): two runs
with the accuracies 1e-4 and 4e-5 give +2.30616(158)e-4 and +2.30518(51)e-4 pb.
"""

import argparse
import json
from collections import defaultdict

import numpy as np

from common import HERE, read_runs

LO = 1.478264627910e-3  # pb
A = 0.118 / np.pi
MU, MT = 91.188, 173.0
CF, CA, TF = 4 / 3, 3.0, 1 / 2
G0 = 3 * CF / 4
NAMES = {
    "light quark": "light-quark loop",
    "top": "top loop",
    "gluon": "gluon or ghost loop",
    "ghost": "gluon or ghost loop",
    None: "all others",
}


def beta(flavours):
    return (11 * CA / 3 - 4 * TF * flavours / 3) / 4


def gamma(flavours):
    """Two-loop coefficient of the running of the mass and the Yukawa coupling."""
    return (202 / 3 - 20 * flavours / 9) / 16


def expected(nlo, lo=LO):
    """{kind: (coefficient of l, coefficient of l^2)} in pb.

    `nlo` is the NLO correction with an on-shell Yukawa coupling, `lo` the LO cross section. Both can be
    arrays, for the bins of a distribution.
    """
    log = np.log(MU**2 / MT**2)
    msbar = nlo + 2 * A * lo * (CF + G0 * log)
    factor = 2 * G0 + beta(2)
    total = np.array(
        [2 * gamma(2) * A**2 * lo + factor * A * msbar, factor * G0 * A**2 * lo]
    )

    def loop(self_energy, single, double):
        """`self_energy`: coefficient of the logarithm in the one-loop gluon self-energy.

        `single`, `double`: logarithms of the two-loop relation between pole and MS-bar mass.
        """
        return np.array(
            [
                -A / 4 * self_energy * nlo
                + 2 * A**2 * lo * (single + 2 * double * log),
                2 * A**2 * lo * double,
            ]
        )

    quark = loop(4 * TF / 3, -13 / 36, -1 / 12)
    gluon = loop(-5 * CA / 3, 77 / 24, 5 / 8)  # Feynman gauge
    return {
        "light-quark loop": quark,
        "top loop": quark,
        "gluon or ghost loop": gluon,
        "all others": total - 2 * quark - gluon,
        "sum": total,
    }


def measured(central, double, half):
    """{graph: {name: (value, error)}} from the same points at three scales."""
    runs = [read_runs([name]) for name in (central, double, half)]
    log = np.log(4)
    result = {}
    for graph, by_key in runs[0].items():
        if len(by_key) != 1:
            raise ValueError(f"{graph}: more than one run at the central scale")
        ((key, middle),) = by_key.items()
        up, down = (run[graph][key].estimates - middle.estimates for run in runs[1:])
        rows = {
            "coefficient of ln(mu^2)": (up - down) / (2 * log),
            "coefficient of ln(mu^2)^2": (up + down) / (2 * log**2),
            "2 mu0 minus mu0": up,
            "mu0 / 2 minus mu0": down,
        }
        result[graph] = {
            name: (row.mean(), row.std(ddof=1) / len(row) ** 0.5)
            for name, row in rows.items()
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="*")
    parser.add_argument("--nlo", nargs=2, type=float, default=[2.30527e-4, 4.8e-8])
    arguments = parser.parse_args()
    runs = arguments.runs or ["uv_mass_1/uv50", "scale/mu182", "scale/mu46"]
    if len(runs) != 3:
        parser.error("three runs are needed")
    result = measured(*runs)
    kinds = json.loads((HERE / "data" / "graph_kinds.json").read_text())
    groups = defaultdict(list)
    for graph in result:
        groups[NAMES[kinds[graph]["loop_in_gluon_line"]]].append(graph)
        groups["sum"].append(graph)
    value, error = arguments.nlo
    prediction = expected(value)
    slope = expected(value + error)
    log = np.log(4)
    for kind, (single, double) in prediction.items():
        graphs = groups[kind]
        uncertainty = abs(slope[kind][0] - single)
        print(f"{kind}, {len(graphs)} graphs")
        for name, theory, theory_error in (
            ("coefficient of ln(mu^2)", single, uncertainty),
            ("coefficient of ln(mu^2)^2", double, 0.0),
            ("2 mu0 minus mu0", single * log + double * log**2, uncertainty * log),
            ("mu0 / 2 minus mu0", -single * log + double * log**2, uncertainty * log),
        ):
            found = sum(result[graph][name][0] for graph in graphs)
            spread = np.linalg.norm([result[graph][name][1] for graph in graphs])
            pull = (found - theory) / np.hypot(spread, theory_error)
            print(
                f"   {name:26} {found:+.4e} +- {spread:.1e} pb, expected {theory:+.4e}",
                f"+- {theory_error:.0e}, {pull:+.1f} sigma, ratio {found / theory:.4f}",
            )


if __name__ == "__main__":
    main()
