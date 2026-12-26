"""Write gauge_ghost_model.json: the pure-gauge part of the frozen one-family insertion model.

Input: sm_one_family_bmhv_bstar_insertions.json, sha256 ba8a7a39df0cc192ef10a8a28ca87b0291262e4b0c9930ce2ceb15028680c657
(output.insertion_model of hepkit_renorm at commit 85a68ac6a, schema v2, Feynman gauge; the fixture of
tests/uv_bmhv_sm_slice.rs, see its provenance.json). Usage:
    python3 make_fixture.py <frozen model> gauge_ghost_model.json
Every kept entry is copied verbatim (no value is rewritten). Kept: the gluon, the three SU(2) vectors and their
ghosts; the tree rules (role tree, loop order 0) whose legs are all among them (three- and four-vector vertices,
ghost-vector vertices); the Lorentz structures and couplings these rules use; every parameter; the
operator S0 restricted to the kept rules; orders, regularization and gauge groups. Dropped: every other particle
and rule, the other operators, and the extensions block.
"""

import hashlib
import json
import sys

SOURCE_SHA256 = "ba8a7a39df0cc192ef10a8a28ca87b0291262e4b0c9930ce2ceb15028680c657"
FIELDS = {"G", "gh_G", "W1", "W2", "W3", "gh_W1", "gh_W2", "gh_W3"}


def main(source, target):
    raw = open(source, "rb").read()
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == SOURCE_SHA256, f"unexpected source {digest}"
    model = json.loads(raw)
    anti = {p["antiname"] for p in model["particles"] if p["name"] in FIELDS}
    particles = [p for p in model["particles"] if p["name"] in FIELDS | anti]
    names = {p["name"] for p in particles} | {p["antiname"] for p in particles}
    rules = [
        r
        for r in model["vertex_rules"]
        if r.get("role") == "tree" and r.get("loop_order") == 0 and set(r["particles"]) <= names
    ]
    kept_rules = {r["name"] for r in rules}
    propagators = [p for p in model["propagators"] if p["particle"] in names]
    lorentz_names = {name for r in rules for name in r["lorentz_structures"]}
    coupling_names = {name for r in rules for row in r["couplings"] for name in row if name}
    lorentz = [l for l in model["lorentz_structures"] if l["name"] in lorentz_names]
    couplings = [c for c in model["couplings"] if c["name"] in coupling_names]
    parameters = model["parameters"]  # all nine (the gauge groups refer to every coupling)
    operators = []
    for operator in model["operators"]:
        if operator["name"] == "S0":
            operator = dict(operator)
            operator["vertex_rules"] = [r for r in operator["vertex_rules"] if r in kept_rules]
            operators.append(operator)
    out = {}
    for key, value in model.items():
        if key == "particles":
            out[key] = particles
        elif key == "vertex_rules":
            out[key] = rules
        elif key == "propagators":
            out[key] = propagators
        elif key == "lorentz_structures":
            out[key] = lorentz
        elif key == "couplings":
            out[key] = couplings
        elif key == "parameters":
            out[key] = parameters
        elif key == "operators":
            out[key] = operators
        elif key == "extensions":
            continue
        elif key == "name":
            out[key] = "sm_one_family_frozen_gauge_ghost_part"
        else:
            out[key] = value
    with open(target, "w") as handle:
        json.dump(out, handle, indent=1, sort_keys=True)
        handle.write("\n")
    print(len(particles), "particles,", len(rules), "rules:", ", ".join(sorted(kept_rules)))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
