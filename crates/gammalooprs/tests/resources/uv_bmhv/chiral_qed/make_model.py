"""Write the chiral-QED model fixture of the BMHV chiral-QED tests (format 2),
patterned on the toy model of toy_two_loop/. Run: python3 make_model.py <out.json>."""

import json, sys


def particle(pdg, name, anti, spin, stats, kind, ghost=0, tex=None, antitex=None):
    return {
        "pdg_code": pdg,
        "name": name,
        "antiname": anti,
        "spin": spin,
        "color": 1,
        "mass": "ZERO",
        "width": "ZERO",
        "texname": tex or name,
        "antitexname": antitex or anti,
        "charge": 0,
        "ghost_number": ghost,
        "lepton_number": 0,
        "y_charge": None,
        "propagating": True,
        "statistics": stats,
        "field_kind": kind,
    }


def param(name, code, block="CHIRALQED", nature="external", expr=None):
    return {
        "name": name,
        "lhablock": block if nature == "external" else None,
        "lhacode": [code] if nature == "external" else None,
        "nature": nature,
        "parameter_type": "real",
        "value": [1.0, 0.0] if nature == "external" else [0.0, 0.0],
        "expression": expr,
    }


model = {
    "schema_version": 2,
    "name": "bmhv_chiral_qed",
    "restriction": None,
    "orders": [
        {"name": "QED", "expansion_order": 99, "hierarchy": 1},
        {"name": "DELTA", "expansion_order": 1, "hierarchy": 2, "kind": "insertion"},
        {
            "name": "CT",
            "expansion_order": 99,
            "hierarchy": 3,
            "kind": "loop_counterterm",
        },
        {
            "name": "CTFIN",
            "expansion_order": 99,
            "hierarchy": 4,
            "kind": "role",
            "role": "ct_finite",
        },
    ],
    "parameters": [
        {
            "name": "ZERO",
            "lhablock": None,
            "lhacode": None,
            "nature": "internal",
            "parameter_type": "real",
            "value": [0.0, 0.0],
            "expression": None,
        },
        param("ee", 1),
        param("cK", 2),
        param("cV", 3),
        param("cAA", 4),
    ],
    "particles": [
        particle(9401, "A", "A", 3, "bosonic", "field"),
        particle(9402, "psi", "psi~", 2, "fermionic", "field"),
        particle(-9402, "psi~", "psi", 2, "fermionic", "field"),
        particle(
            9403,
            "gh",
            "gh~",
            -1,
            "fermionic",
            "ghost",
            ghost=1,
            tex="c",
            antitex="\\bar{c}",
        ),
        particle(
            -9403,
            "gh~",
            "gh",
            -1,
            "fermionic",
            "antighost",
            ghost=-1,
            tex="\\bar{c}",
            antitex="c",
        ),
    ],
    "propagators": [
        {
            "name": "A_prop",
            "particle": "A",
            "numerator": "(-1)*1\U0001d456*Metric(idx(1,2),idx(1,1))",
            "denominator": "(P(idx(1,1)))^2",
        },
        {
            "name": "psi_prop",
            "particle": "psi",
            "numerator": "1\U0001d456*PSlash(idx(1,2),idx(1,1))",
            "denominator": "(P(idx(1,1)))^2",
        },
        {
            "name": "psi~_prop",
            "particle": "psi~",
            "numerator": "-1\U0001d456*PSlash(idx(1,1),idx(1,2))",
            "denominator": "(P(idx(1,1)))^2",
        },
        {
            "name": "gh_prop",
            "particle": "gh",
            "numerator": "1\U0001d456",
            "denominator": "(P(idx(1,1)))^2",
        },
        {
            "name": "gh~_prop",
            "particle": "gh~",
            "numerator": "1\U0001d456",
            "denominator": "(P(idx(1,1)))^2",
        },
    ],
    "lorentz_structures": [
        # (gbar^mu P_R)_{leg3, leg2}: the right-handed current (legs A, psi, psi~)
        {
            "name": "VFF_BAR_R",
            "spins": [3, 2, 2],
            "structure": "ProjP(dummy(1),idx(1,2))*Gamma(Bar(idx(1,1)),idx(1,3),dummy(1))",
        },
        # the BRST breaking of the regularised action, Delta_1 (legs gh, psi, psi~):
        # (phat_slash P_L - p'hat_slash P_R) with p = P(2) (psi in) and p' = -P(3) (psibar out):
        # both structures with the coupling +ee
        {
            "name": "UFF_DELTA_L",
            "spins": [-1, 2, 2],
            "structure": "ProjM(dummy(1),idx(1,2))*Gamma(Hat(dummy(2)),idx(1,3),dummy(1))*P(Hat(dummy(2)),2)",
        },
        {
            "name": "UFF_DELTA_R",
            "spins": [-1, 2, 2],
            "structure": "ProjP(dummy(1),idx(1,2))*Gamma(Hat(dummy(2)),idx(1,3),dummy(1))*P(Hat(dummy(2)),3)",
        },
        # lbar_slash P_R (legs psi, psi~)
        {
            "name": "FF_K_R",
            "spins": [2, 2],
            "structure": "ProjP(dummy(1),idx(1,1))*Gamma(Bar(dummy(2)),idx(1,2),dummy(1))*P(Bar(dummy(2)),1)",
        },
        # kbar^2 gbar^{mu nu} (legs A, A)
        {
            "name": "VV_AA_BAR",
            "spins": [3, 3],
            "structure": "Metric(Bar(idx(1,1)),Bar(idx(1,2)))*P(Bar(dummy(1)),1)*P(Bar(dummy(1)),1)",
        },
    ],
    "couplings": [
        {
            "name": "GC_E",
            "expression": "1\U0001d456*ee",
            "orders": [["QED", 1]],
            "value": None,
        },
        {
            "name": "GC_DELTA",
            "expression": "ee",
            "orders": [["DELTA", 1], ["QED", 1]],
            "value": None,
        },
        {
            "name": "GC_CTFIN_K",
            "expression": "cK*ee^2",
            "orders": [["CT", 1], ["CTFIN", 1], ["QED", 2]],
            "value": None,
        },
        {
            "name": "GC_CTFIN_V",
            "expression": "cV*ee^3",
            "orders": [["CT", 1], ["CTFIN", 1], ["QED", 3]],
            "value": None,
        },
        {
            "name": "GC_CTFIN_AA",
            "expression": "cAA*ee^2",
            "orders": [["CT", 1], ["CTFIN", 1], ["QED", 2]],
            "value": None,
        },
    ],
    "vertex_rules": [
        {
            "name": "V_AFF",
            "particles": ["A", "psi", "psi~"],
            "color_structures": ["1"],
            "lorentz_structures": ["VFF_BAR_R"],
            "couplings": [["GC_E"]],
            "operator": "S0",
        },
        {
            "name": "V_DELTA",
            "particles": ["gh", "psi", "psi~"],
            "color_structures": ["1"],
            "lorentz_structures": ["UFF_DELTA_L", "UFF_DELTA_R"],
            "couplings": [["GC_DELTA", "GC_DELTA"]],
            "role": "breaking",
            "operator": "Delta_1",
        },
        {
            "name": "V_CTFIN_K",
            "particles": ["psi", "psi~"],
            "color_structures": ["1"],
            "lorentz_structures": ["FF_K_R"],
            "couplings": [["GC_CTFIN_K"]],
            "loop_order": 1,
            "role": "ct_finite",
            "operator": "DeltaS1_K",
        },
        {
            "name": "V_CTFIN_V",
            "particles": ["A", "psi", "psi~"],
            "color_structures": ["1"],
            "lorentz_structures": ["VFF_BAR_R"],
            "couplings": [["GC_CTFIN_V"]],
            "loop_order": 1,
            "role": "ct_finite",
            "operator": "DeltaS1_V",
        },
        {
            "name": "V_CTFIN_AA",
            "particles": ["A", "A"],
            "color_structures": ["1"],
            "lorentz_structures": ["VV_AA_BAR"],
            "couplings": [["GC_CTFIN_AA"]],
            "loop_order": 1,
            "role": "ct_finite",
            "operator": "DeltaS1_AA",
        },
    ],
    "functions": [],
    "form_factors": [],
    "regularization": {
        "scheme": "BMHV",
        "epsilon": "eps",
        "evanescent_tag": "eta",
        "dimension": "d",
        "hat_dimension": "dh",
        "renormalization_scale": "MU_R",
        "renormalization_scheme": "MSbar",
    },
    "operators": [
        {
            "name": "S0",
            "loop_order": 0,
            "description": "abelian chiral QED with one right-handed Weyl fermion of unit charge and its sterile left-handed partner (Feynman gauge); the fermion line is the full Dirac field, the current is psibar gbar^mu P_R psi",
        },
        {
            "name": "Delta_1",
            "loop_order": 0,
            "role": "breaking",
            "description": "the tree breaking of the BMHV-regularised action: vertex (phat_slash P_L - p'hat_slash P_R), ghost c incoming, psi(p) incoming, psibar(p') outgoing",
        },
        {
            "name": "DeltaS1_K",
            "loop_order": 1,
            "role": "ct_finite",
            "description": "finite symmetry-restoring counterterm c_K psibar i dbar_slash P_R psi (Belusca-Maito et al. 2021, c_K = 1 in Feynman gauge)",
        },
        {
            "name": "DeltaS1_V",
            "loop_order": 1,
            "role": "ct_finite",
            "description": "finite symmetry-restoring counterterm c_V psibar Abar_slash P_R psi (the report's normalisation N1, c_V = -1)",
        },
        {
            "name": "DeltaS1_AA",
            "loop_order": 1,
            "role": "ct_finite",
            "description": "finite photon counterterm c_AA Abar dbar^2 Abar, vertex c_AA kbar^2 gbar^{mu nu} (c_AA = 1/3)",
        },
    ],
    "extensions": {
        "provenance": {
            "reference": "values.json of this directory; Belusca-Maito et al. 2021 (arXiv:2109.11042)"
        }
    },
}
with open(sys.argv[1], "w") as f:
    json.dump(model, f, indent=1, ensure_ascii=False)
    f.write("\n")
