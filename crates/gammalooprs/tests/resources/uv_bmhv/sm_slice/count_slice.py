"""The package enumerator's component-level graph counts of the slice's classes: the provenance of `counts.json`.

Test support of `crates/gammalooprs/tests/uv_bmhv_sm_slice.rs` (`sm_slice_graph_counts`). The package's own generator
route:
`hepkit_graphs.component_tuples`, `hepkit_graphs._process`, `hepkit_graphs.generation_options` (format version 2:
loops, total loop order 2, role_counts breaking = (g, g), split Lorentz spaces, Wick sign, no self-energy, tadpole or
snail filter; one-particle irreducible by the binding's default), per component tuple, on the frozen insertion model.
Three graph sets per class: `bare` (two loops, every rule of loop order >= 1 vetoed), `insertion_package_forest`
(one loop with one order-1 vertex: only deltaS1 vetoed), `insertion_bstar` (one loop with
one order-1 vertex of the B* forest form: every rule of loop order >= 1 vetoed except ct_finite = DeltaS1).

Usage:

    PYTHONPATH=python/hepkit_renorm python count_slice.py sm_one_family_bmhv_bstar_insertions.json counts.json

Every count is a value of the enumerator.
"""

import hashlib
import json
import sys
from pathlib import Path

from hepkit_renorm import builtin_model
from hepkit_renorm.hepkit_graphs import _process, component_tuples, generation_options
from hepkit_renorm.output import WrittenModel

CLASSES = [
    ("B B", ("B", "B"), 0),
    ("B gh_B", ("B", "gh_B"), 1),
    ("gh_W L Lbar", ("gh_W", "L", "Lbar"), 1),
]


def main() -> None:
    path, out = Path(sys.argv[1]), Path(sys.argv[2])
    model = builtin_model("sm_one_family")
    written = WrittenModel.from_json(path.read_text(), model)
    hk = written.load()
    rules = written.data["vertex_rules"]
    vetoes = {
        "bare": [r["name"] for r in rules if r["loop_order"] >= 1],
        "insertion_package_forest": [
            r["name"]
            for r in rules
            if r["loop_order"] >= 1 and r["role"] == "ct_singular"
        ],
        "insertion_bstar": [
            r["name"]
            for r in rules
            if r["loop_order"] >= 1 and r["role"] != "ct_finite"
        ],
    }
    result = {
        "provenance": {
            "script": "crates/gammalooprs/tests/resources/uv_bmhv/sm_slice/count_slice.py",
            "package": "hepkit_renorm at commit 85a68ac6a, generator route of hepkit_graphs",
            "model": path.name,
            "model_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "python": sys.version.split()[0],
        },
        "classes": {},
    }
    for name, fields, ghost in CLASSES:
        tuples = component_tuples(written, fields)
        entry = {}
        for key, veto in vetoes.items():
            loops = 2 if key == "bare" else 1
            opts = generation_options(
                written, model, fields, loops=loops, order=2, insertions=ghost
            )
            per_tuple, total = {}, 0
            for particles in tuples:
                inc, outg, index = _process(written, particles)
                o = dict(opts)
                o["grassmann_leg_order"] = sorted(index, key=index.get)
                res = hk.process(inc, outg, vertex_veto=veto).generate_diagrams(**o)
                per_tuple[" ".join(particles)] = len(res.diagrams)
                total += len(res.diagrams)
            entry[key] = {
                "total": total,
                "per_tuple": per_tuple,
            }
        result["classes"][name] = entry
        print(name, {k: v["total"] for k, v in entry.items()}, file=sys.stderr)
    out.write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
