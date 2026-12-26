"""Fixtures of `crates/gammaloop-api/tests/renormalize_records.rs`: FeynKit diagrams as DOT and as complete JSON.

Generated with FeynKit through the Python module ``symbolica.community.hepkit`` (the route of the Python package
``hepkit_renorm``), every diagram with ``projector="1"`` and ``numerator_prefactor="1"`` and split Lorentz spaces:

* ``toy/``: the report's two-loop toy model (``crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop/toy_model.json``),
  G -> E with one breaking vertex: two loops at total loop order 2 (graph (a)), one loop at total loop order 2 (the
  contact graph (c') with the order-1 remainder); ``toy_refused/``: two loops at total loop order 3 with one
  ``ct_singular`` vertex (couplings with powers of epsilon, refused under BMHV); ``toy_one_loop/``: the two one-loop
  graphs of the toy that the forest's own toy tests write by hand (``child.dot``, ``bubble_cal.dot``): G -> F through
  the H bubble with the breaking vertex (the child of graph (a)) and F -> F through the H bubble (the calibration
  bubble; the E-S bubble of the same process is not written);
* ``one_family/``: one diagram of each ghost-number-1 leg class in ``SUBSET`` (with ``--all``: of every
  ghost-number-1 leg class) of the committed one-family model
  (``python/hepkit_renorm/models/generated/sm_one_family_bmhv.json``) with the package's own generation options
  (``hepkit_graphs.generation_options``: loops 1, total loop order 1, role counts breaking (1, 1), split spaces,
  Wick signs in the class leg order): the first component tuple with a diagram, its first diagram.
  ``one_family/model.json`` is NOT a copy of that model: it is the model restricted to the vertex rules of the written
  diagrams (with their Lorentz structures and couplings; every particle, propagator and parameter; no extensions),
  and the diagrams are generated again from it, so that their DOT carries its fingerprint. Each diagram written must
  equal the diagram of the full model in everything but the model fingerprint, the positions of its vertex rules in
  the model's list (``interaction_id``) and the generator's name ``D<n>``, else the script stops.

For each diagram ``<name>.dot`` (``FeynmanDiagram.to_dot``) and ``<name>.json`` (``FeynmanDiagram.to_json``, the
complete serialization); ``manifest.json`` lists them with the generation request and the provenance.

Run from the repository root with the Python of a host wheel built from this tree:
``python -I tests/resources/renormalize_records/make_dots.py . tests/resources/renormalize_records``
(the committed fixtures); ``... make_dots.py . <directory> --all`` writes every class (not committed;
``renormalize_records.rs`` checks such a directory with its ignored test ``dot_fidelity_of_a_generated_set``).
"""

import hashlib
import json
import os
import re
import subprocess
import sys

TOY_MODEL = "crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop/toy_model.json"
ONE_FAMILY_MODEL = "python/hepkit_renorm/models/generated/sm_one_family_bmhv.json"
# Twelve ghost-number-1 classes: the three gauge ghosts with their gauge boson, three gauge bosons, quark, lepton
# and Higgs lines, a Yukawa class and two classes with the source of a matter field.
SUBSET = [
    ("G", "gh_G"),
    ("W", "gh_W"),
    ("B", "gh_B"),
    ("G", "G", "gh_G"),
    ("G", "G", "G", "gh_G"),
    ("gh_G", "Q", "Qbar"),
    ("gh_W", "L", "Lbar"),
    ("gh_B", "E", "Ebar"),
    ("gh_W", "H", "Hdag"),
    ("gh_W", "Lbar", "E", "H"),
    ("gh_W", "gh_W", "L", "src_L"),
    ("gh_G", "gh_G", "Q", "src_Q"),
]
MODEL_INDICES = re.compile(
    r'model_fingerprint="[0-9a-f]+"|interaction_id=[0-9]+|feynkit_name="D[0-9]+"'
)


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def without_model_indices(dot):
    """The DOT text without what names the model rather than the diagram: the fingerprint, the vertex rules'
    positions in the model's list (``interaction_id``; the rule's name stays) and the generator's diagram name
    (``D<n>``, zero-padded to the number of diagrams generated)."""
    return MODEL_INDICES.sub("_", dot)


def pruned_model(definition, rules, digest):
    """``definition`` restricted to the vertex rules named in ``rules``, their Lorentz structures and couplings;
    ``digest``: the sha256 of the source model file."""
    keep = [v for v in definition["vertex_rules"] if v["name"] in rules]
    missing = sorted(set(rules) - {v["name"] for v in keep})
    if missing:
        sys.exit(f"vertex rules not in the model: {missing}")
    lorentz = {name for v in keep for name in v["lorentz_structures"]}
    couplings = {name for v in keep for row in v["couplings"] for name in row}
    pruned = dict(definition)
    pruned["vertex_rules"] = keep
    pruned["lorentz_structures"] = [
        s for s in definition["lorentz_structures"] if s["name"] in lorentz
    ]
    pruned["couplings"] = [c for c in definition["couplings"] if c["name"] in couplings]
    pruned["operators"] = [
        dict(o, vertex_rules=[n for n in o["vertex_rules"] if n in rules])
        for o in definition["operators"]
    ]
    pruned["extensions"] = {
        "renormalize_records": {
            "restricted_from": ONE_FAMILY_MODEL,
            "sha256": digest,
            "vertex_rules": len(keep),
        }
    }
    return pruned


def main():
    root, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    every = "--all" in sys.argv[3:]
    sys.path.insert(0, os.path.join(root, "python", "hepkit_renorm"))
    import symbolica
    from symbolica import E
    from symbolica.community import hepkit

    graphs = []
    common = {
        "projector": E("1"),
        "numerator_prefactor": E("1"),
        "progress": None,
        "threads": 1,
    }

    def write(part, name, diagram, entry):
        os.makedirs(os.path.join(out, part), exist_ok=True)
        with open(os.path.join(out, part, name + ".dot"), "w") as f:
            f.write(diagram.to_dot())
        with open(os.path.join(out, part, name + ".json"), "w") as f:
            f.write(diagram.to_json())
        vertices = sorted(str(v.interaction) for v in diagram.vertices)
        graphs.append(dict(entry, part=part, name=name, vertices=vertices))

    toy = hepkit.Model.from_json(open(os.path.join(root, TOY_MODEL)).read())
    toy_options = dict(
        common,
        lorentz_spaces="split",
        self_energy=None,
        tadpoles=None,
        zero_snails=None,
    )
    for part, label, process, loops, order, roles, vertices in (
        ("toy", "toy", (["G"], ["E"]), 2, 2, {"breaking": (1, 1)}, None),
        ("toy", "toy", (["G"], ["E"]), 1, 2, {"breaking": (1, 1)}, None),
        (
            "toy_refused",
            "toy_refused",
            (["G"], ["E"]),
            2,
            3,
            {"breaking": (1, 1), "ct_singular": (1, 1)},
            None,
        ),
        (
            "toy_one_loop",
            "toy_child",
            (["G"], ["F"]),
            1,
            1,
            {"breaking": (1, 1)},
            ["V_C", "V_D"],
        ),
        (
            "toy_one_loop",
            "toy_bubble",
            (["F"], ["F"]),
            1,
            1,
            {"breaking": (0, 0)},
            ["V_D", "V_D"],
        ),
    ):
        opts = dict(toy_options, loops=loops, total_loop_order=order, role_counts=roles)
        for k, d in enumerate(toy.process(*process).generate_diagrams(**opts)):
            if vertices and sorted(str(v.interaction) for v in d.vertices) != vertices:
                continue
            write(
                part,
                f"{label}_{loops}l_o{order}_{k}",
                d,
                {
                    "model": TOY_MODEL,
                    "process": list(process),
                    "loops": loops,
                    "total_loop_order": order,
                    "role_counts": roles,
                },
            )

    from hepkit_renorm import builtin_model
    from hepkit_renorm.classes import leg_classes
    from hepkit_renorm.hepkit_graphs import (
        _process,
        component_tuples,
        generation_options,
    )
    from hepkit_renorm.output import WrittenModel

    sm = builtin_model("sm_one_family")
    source = os.path.join(root, ONE_FAMILY_MODEL)
    text = open(source).read()
    written = WrittenModel.from_json(text, sm)
    model = written.load()
    chosen = []
    without = []
    for lc in leg_classes(sm, 1):
        fields = tuple(lc.fields)
        if not every and fields not in SUBSET:
            continue
        opts = dict(
            generation_options(written, sm, fields, loops=1, insertions=1), **common
        )
        for particles in component_tuples(written, fields):
            inc, outg, index = _process(written, particles)
            o = dict(opts, grassmann_leg_order=sorted(index, key=index.get))
            ds = model.process(inc, outg).generate_diagrams(**o)
            if len(ds):
                chosen.append((fields, particles, inc, outg, o, ds[0]))
                break
        else:
            without.append(list(fields))

    # The same diagrams from the model restricted to their vertex rules.
    rules = {str(v.interaction) for *_, d in chosen for v in d.vertices}
    small = pruned_model(json.loads(text), rules, sha256(source))
    os.makedirs(os.path.join(out, "one_family"), exist_ok=True)
    small_path = os.path.join(out, "one_family", "model.json")
    with open(small_path, "w") as f:
        json.dump(small, f, indent=1)
        f.write("\n")
    small_model = hepkit.Model.from_json(open(small_path).read())
    for fields, particles, inc, outg, o, full in chosen:
        target = without_model_indices(full.to_dot())
        same = [
            d
            for d in small_model.process(inc, outg).generate_diagrams(**o)
            if without_model_indices(d.to_dot()) == target
        ]
        if not same:
            sys.exit(
                f"{fields}: no diagram of the restricted model equals the full model's"
            )
        write(
            "one_family",
            "_".join(fields),
            same[0],
            {
                "model": "one_family/model.json",
                "class": list(fields),
                "tuple": list(particles),
                "process": [inc, outg],
                "grassmann_leg_order": o["grassmann_leg_order"],
                "options": {
                    k: v
                    for k, v in o.items()
                    if k not in ("projector", "numerator_prefactor")
                },
            },
        )

    head = subprocess.run(
        ["git", "-C", root, "rev-parse", "HEAD"], capture_output=True, text=True
    ).stdout.strip()
    manifest = {
        "provenance": {
            "script": "tests/resources/renormalize_records/make_dots.py",
            "command": "python -I tests/resources/renormalize_records/make_dots.py . <directory>"
            + (" --all" if every else ""),
            "tree": head,
            "symbolica": getattr(symbolica, "__version__", "unknown"),
            "models": {
                TOY_MODEL: sha256(os.path.join(root, TOY_MODEL)),
                ONE_FAMILY_MODEL: sha256(source),
                "one_family/model.json": sha256(small_path),
            },
            "one_family_classes_without_diagram": without,
        },
        "graphs": graphs,
    }
    with open(os.path.join(out, "manifest.json"), "w") as f:
        json.dump(manifest, f, indent=1, default=str)
        f.write("\n")
    print(json.dumps({"graphs": len(graphs), "without_diagram": len(without)}))


if __name__ == "__main__":
    main()
