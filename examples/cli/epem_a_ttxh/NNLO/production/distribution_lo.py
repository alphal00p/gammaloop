"""LO and NLO distributions in the observables of observables.json.

distribution_lo.py MADGRAPH.HwU data/lo_nlo.json

They come from the histograms of MadGraph5_aMC 3.5.8 with the analysis in data/analysis_HwU_tth.f (on-shell Yukawa
coupling, process and parameters as in scale.py, accuracy 1e-4). higgs_lo.py computes the LO distributions of the
Higgs boson independently, by quadrature.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from common import HERE
from higgs_lo import read_hwu
from scale import A, CF, G0, MT, MU

STORED = HERE / "data" / "lo_nlo.json"
TITLES = {
    "higgs_momentum": ("H p", 0, 180),
    "higgs_transverse": ("H pt", 0, 180),
    "higgs_cosine": ("H cos", -1, 1),
    "top_momentum": ("t p", 0, 190),
    "top_transverse": ("t pt", 0, 190),
    "top_cosine": ("t cos", -1, 1),
    "top_pair_mass": ("m ttx", 345, 475),
    "top_higgs_mass": ("m tH", 295, 430),
}


def lower_orders(name, edges):
    """LO and the NLO correction with the MS-bar Yukawa coupling, and their errors; None for edges between the cells."""
    data = json.loads(STORED.read_text()).get(name) if STORED.exists() else None
    if data is None:
        return None
    fine = np.linspace(data["low"], data["high"], len(data["lo"]) + 1)
    places = np.round((np.array(edges) - fine[0]) / (fine[1] - fine[0])).astype(int)
    if places.min() < 0 or places.max() >= len(fine):
        return None
    if np.abs(fine[places] - edges).max() > 1e-9:
        return None
    pairs = list(zip(places[:-1], places[1:]))

    def total(key, power=1):
        values = np.array(data[key]) ** power
        return np.array([values[a:b].sum() for a, b in pairs])

    lo, nlo = total("lo"), total("nlo_on_shell_yukawa")
    nlo = nlo + 2 * A * lo * (CF + G0 * np.log(MU**2 / MT**2))
    return lo, nlo, total("lo_error", 2) ** 0.5, total("nlo_error", 2) ** 0.5


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("madgraph", type=Path)
    parser.add_argument("out", type=Path)
    arguments = parser.parse_args()
    histograms, result = read_hwu(arguments.madgraph), {}
    for name, (title, low, high) in TITLES.items():
        full, full_error = histograms[title]
        born, born_error = histograms[f"{title} Born"]
        # The Born part is contained in both histograms.
        error = np.sqrt(np.maximum(full_error**2 - born_error**2, 0))
        print(f"{name:18} LO {born.sum():.6e} pb, NLO {(full - born).sum():.5e} pb")
        result[name] = {
            "low": low,
            "high": high,
            "lo": born.tolist(),
            "lo_error": born_error.tolist(),
            "nlo_on_shell_yukawa": (full - born).tolist(),
            "nlo_error": error.tolist(),
        }
    arguments.out.write_text(json.dumps(result) + "\n")


if __name__ == "__main__":
    main()
