"""Export the plain-data inputs and outputs of the remainders tests as fixtures for the Rust port (P8 of Revision 4).

Command (cwd python/hepkit_renorm, the package's interpreter):
    PYTHONPATH=.:tests python tests/data/remainders_p8/export_p8.py tests/data/remainders_p8
Writes (numbers exact rationals as strings; class keys "r,k" = coefficient of eta^r eps^-k; store keys "r,e" or "e"):
- chain.json: per family of tests/data/toy_bstar_chain.json and per class record: the inputs (order, target, ghost
  number, class keys, tree) and the outputs of ghost0_remainders / ghost1_remainders and of plain_bstar_entries.
- stores.json: plain stores (PlainStore.to_dict), per case the call (check_insertable / check_class_coverage /
  check_prefix with its arguments) and the outcome of this implementation: "accept" or {"error": class, "message"}.
- witness.json: C12 records, the TagWitness check_tag_witness reports, refused records, and C10 (a') records
  (StructuralZero.to_dict) with their validity.
- locality.json: inputs of ghost0_remainders / ghost1_remainders / plain_bstar_entries with their outcome (C5, the
  pole identity, P D_0, tree exponents and depth) and the windows (remainder_keys, auxiliary_window,
  insertion_window for 1 <= L <= 4, 1 <= T <= 5).
- MANIFEST.json: provenance {commit, overlay, command, inputs sha256, outputs sha256}.
tests/test_remainders.py::test_p8_fixtures_are_current regenerates every file in memory and compares it with the
committed one (provenance excluded). README.md states the conventions.
"""

from __future__ import annotations

import copy
import hashlib
import json
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import test_remainders as tr

from hepkit_renorm.laurent import RATIONAL
from hepkit_renorm.orders import (
    COORDINATES,
    GraphTagRecord,
    PlainEntry,
    PlainStore,
    StructuralZero,
    auxiliary_window,
    check_class_coverage,
    check_insertable,
    check_prefix,
    check_tag_witness,
    ghost0_remainders,
    ghost1_remainders,
    insertion_window,
    plain_bstar_entries,
    remainder_keys,
)

HERE = Path(__file__).parent
COMMAND = "PYTHONPATH=.:tests python tests/data/remainders_p8/export_p8.py tests/data/remainders_p8"
NAMES = ("chain", "stores", "witness", "locality")


def enc(v):
    return {n: str(c) for n, c in sorted(v.items()) if c}


def keyed(d):
    return {f"{r},{k}": enc(v) for (r, k), v in sorted(d.items())}


def by_int(d):
    return {str(n): enc(v) for n, v in sorted(d.items())}


def outcome(call):
    try:
        call()
    except Exception as exc:  # noqa: BLE001 - every outcome is recorded
        return {"error": type(exc).__name__, "message": str(exc)}
    return "accept"


def chain():
    out = {}
    for family in tr.FAMILIES:
        fam = tr.CHAIN["families"][family]
        T = fam["target"]
        recs = []
        for rec in fam["classes"]:
            L, g = rec["order"], rec["ghost"]
            keys = tr.class_keys(rec)
            item = {"class": rec["class"], "ghost_number": g, "order": L, "target": T, "keys": keyed(keys)}
            if g == 0:
                r = ghost0_remainders(keys, order=L, target=T)
                item["out"] = {
                    "deltaS": by_int(r.deltaS[RATIONAL]),
                    "E": by_int(r.E[RATIONAL]),
                    "deltaS_eta": {f"{a},{b}": enc(v) for (a, b), v in sorted(r.deltaS_eta[RATIONAL].items())},
                }
                ents = plain_bstar_entries(ghost0=r, hatted=lambda m: m == "qhat2")
            else:
                tree = {int(e): tr._coords(v) for e, v in rec["tree"].items()}
                item["tree"] = by_int(tree)
                item["tree_upto"] = T - L
                r = ghost1_remainders(keys, tree, order=L, target=T, tree_upto=T - L)
                item["out"] = {
                    "loop": by_int(r.loop[RATIONAL]),
                    "tree": by_int(r.tree),
                    "hat": by_int(r.hat[RATIONAL]),
                    "Lambda": {f"{a},{b}": enc(v) for (a, b), v in sorted(r.Lambda[RATIONAL].items())},
                }
                ents = plain_bstar_entries(ghost1=r, hatted=lambda m: m == "qhat2")
            item["entries"] = [e.to_dict() for e in ents]
            recs.append(item)
        out[family] = recs
    return out


def _set(d, name, key, value):
    for e in d["entries"]:
        if e["name"] == name:
            e["laurent"][key] = value


def _drop(d, *names):
    d["entries"] = [e for e in d["entries"] if e["name"] not in names]
    for name in names:
        d["remainder_classes"].pop(name, None)


def _entry(d, name):
    return next(e for e in d["entries"] if e["name"] == name)


def _witness(*orders, clean=True):
    records = [GraphTagRecord(f"g{o}", 1, ((1, 1),), (), o) for o in orders]
    if not clean:
        records.append(GraphTagRecord("bad", 0, ((1, 1),), (), orders[0]))
    return check_tag_witness(records, raise_on_violation=False)


COMPLETE = [
    f
    for f in tr.FAMILIES
    if {(r["order"], r["ghost"]) for r in tr.CHAIN["families"][f]["classes"]}
    >= {(L, g) for L in range(1, tr.CHAIN["families"][f]["target"]) for g in (0, 1)}
]
"""The families of the slice with class records of both ghost numbers at every order below the target (the slice
holds only some records of the others, so their plain stores are incomplete by construction)."""


def stores():
    cases = []

    def sets(forest, trees):
        return {
            "forest_classes": {
                str(L): {str(g): [list(c) for c in cs] for g, cs in fg.items()} for L, fg in forest.items()
            },
            "tree_classes": {str(L): [list(c) for c in cs] for L, cs in trees.items()},
        }

    def trees_json(t):
        return {str(L): {str(n): enc(v) for n, v in tn.items()} for L, tn in t.items()}

    def add(name, store, call, kind, **args):
        cases.append({"name": name, "store": store.to_dict(), "call": kind, "args": args, "outcome": outcome(call)})

    def insertable(name, store, target, **kw):
        args = {"target": target}
        if "structural" in kw:
            args["structural"] = [z.to_dict() for z in kw["structural"]]
        if "witness" in kw:
            args["witness"] = kw["witness"].to_dict()
        add(name, store, lambda: check_insertable(store, target, **kw), "check_insertable", **args)

    def coverage(name, store, family, forest=None, trees_set=None, trees=None, **kw):
        f0, t0 = tr.chain_sets(family)
        forest = f0 if forest is None else forest
        trees_set = t0 if trees_set is None else trees_set
        args = sets(forest, trees_set)
        if trees is not None:
            args["trees"] = trees_json(trees)
        if "structural" in kw:
            args["structural"] = [z.to_dict() for z in kw["structural"]]
        if "witness" in kw:
            args["witness"] = kw["witness"].to_dict()
        add(
            name,
            store,
            lambda: check_class_coverage(store, forest, trees_set, trees=trees, **kw),
            "check_class_coverage",
            **args,
        )

    s = {f: tr.chain_store(f) for f in tr.FAMILIES}
    for f in COMPLETE:
        T = s[f].target
        insertable(f"{f} at {T}", s[f], T)
        coverage(f"coverage {f}", s[f], f, trees=tr.chain_trees(f))
    insertable("GF@4 at 3", s["GF@4"], 3)
    insertable("GF@3 at 4 (refused: target)", s["GF@3"], 4)

    def variants(family, items):
        base = s[family].to_dict()
        for label, change in items:
            d = copy.deepcopy(base)
            change(d)
            st = PlainStore.from_dict(d)
            insertable(f"{family} variant: {label}", st, s[family].target)

    def add_entry(entry):
        return lambda d: d["entries"].append(entry.to_dict())

    variants(
        "GF@3",
        (
            ("E1 key (1,-1)", lambda d: _set(d, "E1", "1,-1", {"phi_phi_b": "1"})),
            ("hatDelta1 key (0,1)", lambda d: _set(d, "hatDelta1", "1", {"gh_phi_e": "1"})),
            ("hatDelta2 key (2,0) too deep", lambda d: _set(d, "hatDelta2", "2,0", {"gh_phi_e": "1"})),
            ("Lambda1 key (4,-1) outside the window", lambda d: _set(d, "Lambda1", "4,-1", {"gh_phi_e": "1"})),
            (
                "hatDelta2 (0,0) four-dimensional",
                lambda d: _set(d, "hatDelta2", "0", {"gh_phi_b": "1", "gh_phi_e": "1"}),
            ),
            ("hatDelta1 (0,0) on a full element", lambda d: _set(d, "hatDelta1", "0", {"gh_phi_f": "1"})),
            ("DeltaS1 hatted", add_entry(PlainEntry("DeltaS1", 1, "ct_finite", {(0, 0): {"phi_phi_e": 1}}))),
            ("DeltaS1 on a full element", add_entry(PlainEntry("DeltaS1", 1, "ct_finite", {(0, 0): {"phi_phi_f": 1}}))),
            ("DeltaS1 barred", add_entry(PlainEntry("DeltaS1", 1, "ct_finite", {(0, 0): {"phi_phi_b": 1}}))),
            ("DeltaS1 key (0,-1)", add_entry(PlainEntry("DeltaS1", 1, "ct_finite", {(0, -1): {"phi_phi_b": 1}}))),
            ("no hatDelta2", lambda d: _drop(d, "hatDelta2")),
            ("no E1", lambda d: _drop(d, "E1")),
            (
                "E1 without bookkeeping B, key (1,-1)",
                lambda d: (_entry(d, "E1").pop("bookkeeping"), _set(d, "E1", "1,-1", {"phi_phi_b": "1"})),
            ),
            (
                "hatDelta1 without bookkeeping B, four-dimensional",
                lambda d: (_entry(d, "hatDelta1").pop("bookkeeping"), _set(d, "hatDelta1", "0", {"gh_phi_b": "1"})),
            ),
            ("E2 with loop order 1", lambda d: _entry(d, "E2").update(loop_order=1)),
            ("Lambda1 written as a vertex", lambda d: _entry(d, "Lambda1").pop("vertex")),
            ("no deltaS1_eta", lambda d: _drop(d, "deltaS1_eta")),
            ("no Lambda2", lambda d: _drop(d, "Lambda2")),
        ),
    )

    def shift(d):
        lau = _entry(d, "E1")["laurent"]
        _entry(d, "E1")["laurent"] = {"0": lau.get("1,0", {}), "1,0": lau.get("2,0", {})}

    variants(
        "M2@3",
        (
            ("E1 truncated (key (2,0) dropped)", lambda d: _entry(d, "E1")["laurent"].pop("2,0")),
            ("E1 shifted by one power of eta", shift),
        ),
    )
    d = s["GF@4"].to_dict()
    _entry(d, "hatDelta2")["laurent"].pop("2,0")
    shallow = PlainStore.from_dict(d)
    coverage("GF@4: hatDelta2 (2,0) dropped (C10 b)", shallow, "GF@4", trees=tr.chain_trees("GF@4"))
    s3 = s["GF@3"]
    forest3, trees3 = tr.chain_sets("GF@3")
    extra = ("gh", "psi", "psibar")
    coverage(
        "coverage: missing forest class",
        s3,
        "GF@3",
        forest={**forest3, 1: {0: forest3[1][0], 1: forest3[1][1] + [extra]}},
    )
    coverage("coverage: missing tree-only class", s3, "GF@3", trees_set={**trees3, 2: trees3[2] + [extra]})
    for L, n in ((1, 1), (1, 2), (2, 1)):
        bad = tr.chain_trees("GF@3")
        bad[L][n] = COORDINATES.add(bad[L].get(n, {}), {"gh_phi_b": Fraction(1, 3)})
        coverage(f"coverage: wrong tree part at order {L}, eps^{n} (C10 b)", s3, "GF@3", trees=bad)
    bad = tr.chain_trees("GF@3")
    bad[1][0] = {"unknown_element": Fraction(1)}
    coverage("coverage: tree coordinate on an unknown element", s3, "GF@3", trees=bad)
    d = s3.to_dict()
    d["basis"] = dict(d["basis"], agh_gh_b={"class": ["agh", "gh"], "form": "b"})
    _set(d, "E1", "0", {**_entry(d, "E1")["laurent"]["0"], "agh_gh_b": "1"})
    coverage("coverage: E1 on an antighost class (C10 c)", PlainStore.from_dict(d), "GF@3")
    d = s3.to_dict()
    _drop(d, "E2", "deltaS2_eta")
    no_e2 = PlainStore.from_dict(d)
    good = StructuralZero(2, (("phi", "phi"),), True, _witness(1, 2))
    zeros = {
        "valid": good,
        "witness a bare boolean": StructuralZero(2, (("phi", "phi"),), True, True),
        "admission missing": StructuralZero(2, (("phi", "phi"),), None, _witness(1, 2)),
        "witness with a violation": StructuralZero(2, (("phi", "phi"),), True, _witness(1, 2, clean=False)),
        "witness over no graph": StructuralZero(2, (("phi", "phi"),), True, check_tag_witness([])),
        "witness without order 2": StructuralZero(2, (("phi", "phi"),), True, _witness(1)),
        "a ghost-number-1 class": StructuralZero(2, (("gh", "phi"),), True, _witness(1, 2)),
        "other classes": StructuralZero(2, (("phi", "psi"),), True, _witness(1, 2)),
    }
    for label, z in zeros.items():
        insertable(f"no E2, structural zero: {label}", no_e2, 3, structural=[z])
        coverage(f"coverage no E2, structural zero: {label}", no_e2, "GF@3", structural=[z])
    later = _witness(1, 2, 3, clean=False)
    insertable("no E2, valid structural zero withdrawn by a later witness", no_e2, 3, structural=[good], witness=later)
    coverage("coverage no E2, valid structural zero withdrawn", no_e2, "GF@3", structural=[good], witness=later)
    d = s3.to_dict()
    d["remainder_classes"]["hatDelta2"] = []
    coverage(
        "coverage: missing F^1 class with a valid structural zero", PlainStore.from_dict(d), "GF@3", structural=[good]
    )
    s4 = s["GF@4"]

    def prefix(name, old, new):
        cases.append(
            {
                "name": name,
                "store": old.to_dict(),
                "call": "check_prefix",
                "args": {"new": new.to_dict()},
                "outcome": outcome(lambda: check_prefix(old, new)),
            }
        )

    prefix("prefix GF@3 -> GF@4", s3, s4)
    d = s4.to_dict()
    _set(d, "E1", "0", {"phi_phi_b": "1/7"})
    prefix("prefix GF@3 -> GF@4 with E1 changed", s3, PlainStore.from_dict(d))
    d = s4.to_dict()
    _set(d, "Lambda1", "0,-1", {"gh_phi_e": "1"})
    prefix("prefix GF@3 -> GF@4 with a key absent in the old window", s3, PlainStore.from_dict(d))
    d3, d4 = s3.to_dict(), s4.to_dict()
    for d in (d3, d4):
        _set(d, "Lambda1", "4,-1", {"gh_phi_e": "1"})
    prefix("prefix with an uncertified key in both stores", PlainStore.from_dict(d3), PlainStore.from_dict(d4))
    return cases


def witness():
    records = [
        {
            "graph": "g0",
            "ghost_number": 0,
            "order": 2,
            "keys": [[0, 1], [0, 2]],
            "children": [{"child": "c", "ordinary": True}],
        },
        {
            "graph": "g1",
            "ghost_number": 1,
            "order": 2,
            "keys": [[1, 1]],
            "children": [
                {"child": "a", "ordinary": False, "keys": [[1, 1]], "hatted": True},
                {"child": "b", "ordinary": True, "keys": [[1, 1]]},
            ],
        },
        {"graph": "g2", "ghost_number": 0, "order": 1, "keys": [[1, 2]], "children": []},
        {
            "graph": "g3",
            "ghost_number": 1,
            "keys": [],
            "children": [{"child": "w", "ordinary": True, "keys": [[0, 1]], "hatted": True}],
        },
    ]
    clean = [
        {"graph": "h1", "ghost_number": 1, "order": 1, "keys": [[1, 1]], "children": []},
        {
            "graph": "h2",
            "ghost_number": 0,
            "order": 2,
            "keys": [[0, 1], [0, 2]],
            "children": [
                {
                    "child": "photon (k^2 - kbar^2) gbar: legitimate, hatted false",
                    "ordinary": True,
                    "keys": [[0, 1]],
                    "hatted": False,
                }
            ],
        },
    ]
    w = check_tag_witness(records, raise_on_violation=False)
    wc = check_tag_witness(clean, raise_on_violation=False)
    refused = [
        {"records": [{"graph": "x", "ghost_number": 0, "keys": [[-1, 1]]}]},
        {"records": [{"graph": "x", "ghost_number": 0, "keys": [[0, 0]]}]},
        {
            "records": [
                {
                    "graph": "x",
                    "ghost_number": 0,
                    "keys": [],
                    "children": [{"child": "c", "ordinary": True, "keys": [[-1, 2]]}],
                }
            ]
        },
    ]
    for case in refused:
        case["outcome"] = outcome(lambda c=case: check_tag_witness(c["records"], raise_on_violation=False))
    zeros = []
    for label, z in (
        ("valid", StructuralZero(2, (("phi", "phi"),), True, wc)),
        ("bare boolean witness", StructuralZero(2, (("phi", "phi"),), True, True)),
        ("violated witness", StructuralZero(2, (("phi", "phi"),), True, w)),
        ("empty witness", StructuralZero(2, (("phi", "phi"),), True, check_tag_witness([]))),
        ("witness without order 2", StructuralZero(2, (("phi", "phi"),), True, _witness(1))),
        ("no class", StructuralZero(2, (), True, wc)),
        ("a class twice", StructuralZero(2, (("phi", "phi"), ("phi", "phi")), True, wc)),
    ):
        zeros.append({"name": label, "record": z.to_dict(), "valid": z.valid, "problem": z.problem()})
    return {
        "violated": {"records": records, "witness": w.to_dict()},
        "clean": {"records": clean, "witness": wc.to_dict()},
        "refused": refused,
        "structural_zeros": zeros,
    }


def locality():
    x = {"x": Fraction(1)}
    cases = []
    for label, call, inp in (
        (
            "logM at order 2",
            lambda: ghost0_remainders({RATIONAL: {(0, 1): x}, "logM": {(1, 1): x}}, order=2, target=3),
            {"ghost": 0, "order": 2, "target": 3, "keys": {"1": {"0,1": {"x": "1"}}, "logM": {"1,1": {"x": "1"}}}},
        ),
        (
            "zeta3 at order 2",
            lambda: ghost0_remainders({RATIONAL: {(0, 1): x}, "zeta3": {(1, 1): x}}, order=2, target=3),
            {"ghost": 0, "order": 2, "target": 3, "keys": {"1": {"0,1": {"x": "1"}}, "zeta3": {"1,1": {"x": "1"}}}},
        ),
        (
            "zeta3 at order 3",
            lambda: ghost0_remainders({RATIONAL: {(0, 1): x}, "zeta3": {(1, 1): x}}, order=3, target=4),
            {"ghost": 0, "order": 3, "target": 4, "keys": {"1": {"0,1": {"x": "1"}}, "zeta3": {"1,1": {"x": "1"}}}},
        ),
        (
            "ghost 1: L at order 2",
            lambda: ghost1_remainders({RATIONAL: {(1, 1): x}, "L": {(1, 1): x}}, {}, order=2, target=3),
            {
                "ghost": 1,
                "order": 2,
                "target": 3,
                "keys": {"1": {"1,1": {"x": "1"}}, "L": {"1,1": {"x": "1"}}},
                "tree": {},
            },
        ),
        (
            "surviving eps^-1 of D^(2)",
            lambda: ghost1_remainders({(0, 1): x, (1, 1): x}, {}, order=2, target=3),
            {"ghost": 1, "order": 2, "target": 3, "keys": {"1": {"0,1": {"x": "1"}, "1,1": {"x": "1"}}}, "tree": {}},
        ),
        (
            "surviving eps^-2 of D^(2)",
            lambda: ghost1_remainders({(0, 2): x}, {}, order=2, target=3),
            {"ghost": 1, "order": 2, "target": 3, "keys": {"1": {"0,2": {"x": "1"}}}, "tree": {}},
        ),
        (
            "pole identity with the tree",
            lambda: ghost1_remainders({(0, 1): x}, {-1: {"x": Fraction(-1)}}, order=2, target=3),
            {"ghost": 1, "order": 2, "target": 3, "keys": {"1": {"0,1": {"x": "1"}}}, "tree": {"-1": {"x": "-1"}}},
        ),
        (
            "tree exponent below -order",
            lambda: ghost1_remainders({}, {-3: x}, order=2, target=3),
            {"ghost": 1, "order": 2, "target": 3, "keys": {}, "tree": {"-3": {"x": "1"}}},
        ),
        (
            "tree shallower than T - L",
            lambda: ghost1_remainders({}, {}, order=1, target=3, tree_upto=1),
            {"ghost": 1, "order": 1, "target": 3, "keys": {}, "tree": {}, "tree_upto": 1},
        ),
        (
            "k outside 1..order",
            lambda: ghost0_remainders({(0, 3): x}, order=2, target=3),
            {"ghost": 0, "order": 2, "target": 3, "keys": {"1": {"0,3": {"x": "1"}}}},
        ),
        (
            "P D_0 != 0 (plain_bstar_entries, hatted(name) = name ends with _e)",
            lambda: plain_bstar_entries(
                ghost1=ghost1_remainders({(1, 1): {"x_b": Fraction(1)}}, {}, order=1, target=2),
                hatted=lambda n: n.endswith("_e"),
            ),
            {"ghost": 1, "order": 1, "target": 2, "keys": {"1": {"1,1": {"x_b": "1"}}}, "tree": {}},
        ),
    ):
        cases.append({"name": label, "input": inp, "outcome": outcome(call)})
    windows = {
        f"{L},{T}": {
            "remainder_keys": [list(k) for k in remainder_keys(L, T)],
            "auxiliary_window": [list(k) for k in auxiliary_window(L, T)],
            "insertion_window": [list(k) for k in insertion_window(L, T)],
        }
        for L in range(1, 5)
        for T in range(1, 6)
    }
    return {"cases": cases, "windows": windows}


def build() -> dict[str, str]:
    """``{name: file text}`` of the four fixtures (without provenance: that is MANIFEST.json)."""
    out = {}
    for name, fn in (("chain", chain), ("stores", stores), ("witness", witness), ("locality", locality)):
        out[name] = json.dumps({"cases": fn()}, indent=1, sort_keys=True) + "\n"
    return out


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    texts = build()
    for name, text in texts.items():
        (out / f"{name}.json").write_text(text)
    head = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    status = subprocess.run(["git", "status", "--porcelain", "--", "."], capture_output=True, text=True).stdout.split(
        "\n"
    )
    pkg = Path.cwd()
    inputs = [
        "hepkit_renorm/orders.py",
        "tests/test_remainders.py",
        "tests/data/toy_bstar_chain.json",
        "tests/data/remainders_p8/export_p8.py",
    ]
    manifest = {
        "provenance": {
            "commit": head,
            "overlay": sorted(s.strip() for s in status if s.strip()),
            "command": COMMAND,
            "inputs_sha256": {p: _sha(pkg / p) for p in inputs},
            "outputs_sha256": {f"{n}.json": _sha(out / f"{n}.json") for n in texts},
        }
    }
    (out / "MANIFEST.json").write_text(json.dumps(manifest, indent=1, sort_keys=True) + "\n")
    for n in texts:
        print(n, "written")


if __name__ == "__main__":
    main(sys.argv[1])
