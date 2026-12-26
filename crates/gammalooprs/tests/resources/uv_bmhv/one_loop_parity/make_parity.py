"""Write the one-loop parity fixtures that need no wheel: a scalar model with one
cubic vertex rule and two triangles whose vertex v3 carries a closed Dirac word
of full gamma matrices (the vector-like, chiral-free words of the hand
computation in word_values.json). Run: python3 make_parity.py <directory>."""

import json, os, sys

I = "1\U0001d456"
D = "UFO::d"


def model():
    return {
        "schema_version": 2,
        "name": "bmhv_pure_word",
        "restriction": None,
        "orders": [{"name": "WORD", "expansion_order": 99, "hierarchy": 1}],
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
            {
                "name": "gS",
                "lhablock": "WORD",
                "lhacode": [1],
                "nature": "external",
                "parameter_type": "real",
                "value": [1.0, 0.0],
                "expression": None,
            },
        ],
        "particles": [
            {
                "pdg_code": 9501,
                "name": "S",
                "antiname": "S",
                "spin": 1,
                "color": 1,
                "mass": "ZERO",
                "width": "ZERO",
                "texname": "S",
                "antitexname": "S",
                "charge": 0,
                "ghost_number": 0,
                "lepton_number": 0,
                "y_charge": None,
                "propagating": True,
                "statistics": "bosonic",
                "field_kind": "field",
            }
        ],
        "propagators": [
            {
                "name": "S_prop",
                "particle": "S",
                "numerator": "1",
                "denominator": "(P(idx(1,1)))^2",
            }
        ],
        "lorentz_structures": [{"name": "SSS", "spins": [1, 1, 1], "structure": "1"}],
        "couplings": [
            {"name": "GC_S", "expression": "gS", "orders": [["WORD", 1]], "value": None}
        ],
        "vertex_rules": [
            {
                "name": "V_SSS",
                "particles": ["S", "S", "S"],
                "color_structures": ["1"],
                "lorentz_structures": ["SSS"],
                "couplings": [["GC_S"]],
                "operator": "S0",
            }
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
                "description": "a cubic scalar vertex; the graphs carry the Dirac words in their explicit numerators",
            }
        ],
        "extensions": {
            "provenance": {
                "reference": "word_values.json of this directory: a hand computation under rule alpha and a run of feynkit-counterterm on the same words"
            }
        },
    }


def gamma(a, b, mu):
    return (
        f"spenso::gamma(spenso::bis(4,{a}),spenso::bis(4,{b}),spenso::mink({D},{mu}))"
    )


def q(mu):
    return f"Q(5,spenso::mink({D},{mu}))"


WORDS = {
    # tr(kslash g^s kslash g_s), every matrix full
    "word_trace_a": "*".join(
        [
            gamma("pw::a", "pw::b", "pw::x"),
            q("pw::x"),
            gamma("pw::b", "pw::c", "pw::s"),
            gamma("pw::c", "pw::e", "pw::y"),
            q("pw::y"),
            gamma("pw::e", "pw::a", "pw::s"),
        ]
    ),
    # tr(kslash kslash)
    "word_trace_b": "*".join(
        [
            gamma("pw::a", "pw::b", "pw::x"),
            q("pw::x"),
            gamma("pw::b", "pw::a", "pw::y"),
            q("pw::y"),
        ]
    ),
}


def triangle(name, word):
    return "\n".join(
        [
            f"digraph {name} {{",
            '  num = "1";',
            '  overall_factor = "1";',
            '  overall_factor_evaluated = "1";',
            '  projector = "1";',
            '  v1 [int_id="V_SSS" dod="0" num="1"];',
            '  v2 [int_id="V_SSS" dod="0" num="1"];',
            f'  v3 [int_id="V_SSS" dod="2" num="{word}"];',
            "  ext0 [style=invis];",
            "  ext1 [style=invis];",
            "  ext2 [style=invis];",
            '  ext0 -> v1:0 [id=0 dir=none sink="{ufo_order:0}" dod="-2" num="1" particle="S"];',
            '  ext1 -> v2:1 [id=1 dir=none sink="{ufo_order:0}" dod="-2" num="1" particle="S"];',
            '  v3:2 -> ext2 [id=2 dir=none source="{ufo_order:0}" dod="-2" num="1" particle="S"];',
            '  v1:3 -> v2:4 [id=3 dir=none source="{ufo_order:1}" sink="{ufo_order:1}" dod="-2" num="1" particle="S"];',
            '  v2:5 -> v3:6 [id=4 dir=none source="{ufo_order:2}" sink="{ufo_order:1}" dod="-2" num="1" particle="S"];',
            '  v3:7 -> v1:8 [id=5 dir=none source="{ufo_order:2}" sink="{ufo_order:2}" dod="-2" lmb_id="0" num="1" particle="S"];',
            "}",
            "",
        ]
    )


def values():
    return {
        "provenance": {
            "description": "Pure Dirac words of full gamma matrices (vector-like, no gamma5 or projector) closed into a trace on a vertex of a logarithmically divergent scalar triangle int N(k)/(k^2 (k+p1)^2 (k+p2)^2): the class-(a) words (pure full words in a closed trace) that rule alpha tags at ghost number 0. Values: K_f of the Minkowski integral int d^dk/(2 pi)^d N/(...) in units i/(16 pi^2), the pole only (the triangle's pole does not depend on the external momenta).",
            "computed_by": "a hand computation (exact): rule alpha gives tr(kslash g^s kslash g_s) -> -4 (2+dh)(4+dh) k^2/d and tr(kslash kslash) -> 4 (4+dh) k^2/d after the tensor reduction in d, with dh = -2 eta; the log pole of int k^2/(k^2)^3 is 1/eps in these units and 4/d does not change it",
            "verified_by": "a run of feynkit-counterterm's extract_counterterm on the same words (not committed): N0 = -4, N1 = 6 for word a and N0 = 2, N1 = -1 for word b in that crate's normalisation, so the ratios N1/N0 = -3/2 and -1/2; a second, independent hand derivation gave both",
            "fixtures": "word_model.json and the two DOT graphs are written by make_parity.py of this directory (python3 make_parity.py .)",
            "conventions": "keys of GammaLoop = -c x these values (c the per-loop factor of uv_bmhv_toy.rs); eta the evanescent tag, eps the regulator",
        },
        "word_trace_a": "-(2-2*eta)*(4-2*eta)/eps",
        "word_trace_b": "(4-2*eta)/eps",
        "extract_counterterm_n1_over_n0": {
            "word_trace_a": "6/(-4)",
            "word_trace_b": "-1/2",
        },
    }


out = sys.argv[1]
os.makedirs(out, exist_ok=True)
with open(os.path.join(out, "word_model.json"), "w") as f:
    json.dump(model(), f, indent=1, ensure_ascii=False)
    f.write("\n")
for name, word in WORDS.items():
    with open(os.path.join(out, f"{name}.dot"), "w") as f:
        f.write(triangle(name, word))
with open(os.path.join(out, "word_values.json"), "w") as f:
    json.dump(values(), f, indent=1, ensure_ascii=False)
    f.write("\n")
