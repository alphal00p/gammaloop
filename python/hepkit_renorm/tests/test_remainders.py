"""The remainders of bookkeeping B* and their checks (hepkit_renorm.orders; GENERAL_BOOKKEEPING (GB) 2.2-2.10, checks
C4-C6, C10-C12; WORKPACKAGES section ``remainders``).

The exact reference is ``tests/data/toy_bstar_chain.json``: a slice of the B* reference of package ``toy_bstar_ref``
(its engine run unchanged; provenance in the file), the scalar two-point toy families with the coordinates ``qbar2``
(barred ``q^2``) and ``qhat2`` (hatted ``q^2``). Its class keys ``c[r, k]`` are the inputs, its ``E*``, ``hatDelta*``
and auxiliary keys the expected outputs. They are checked twice: on plain coordinate maps (the oracle form a port
reads) and through the functional layer (``order_entries`` on local functionals of the toy model of
``tests/toy_two_loop``, where ``qbar2``/``qhat2`` are the barred/hatted two-point functionals of one ghost-number-0 and
one ghost-number-1 class).
"""

from __future__ import annotations

import copy
import json
from fractions import Fraction
from pathlib import Path

import pytest
from toy_two_loop.model import toy_model

from hepkit_renorm import model_from_dict
from hepkit_renorm import tensors as tn
from hepkit_renorm.brst import BRST
from hepkit_renorm.fingerprint import is_zero
from hepkit_renorm.functional import Density, LocalFunctional, Occurrence
from hepkit_renorm.laurent import RATIONAL, NonLocalReadout
from hepkit_renorm.matching import OrderContext
from hepkit_renorm.orders import (
    COORDINATES,
    ChildTagRecord,
    ClassCoverageError,
    ClassSums,
    GraphTagRecord,
    InsertabilityError,
    KeyFits,
    NonLocalRemainder,
    OrderResult,
    PlainEntry,
    PlainStore,
    RemainderIdentityError,
    StructuralZero,
    TagWitnessError,
    auxiliary_window,
    check_class_coverage,
    check_eta_evanescent,
    check_insertable,
    check_prefix,
    check_strata,
    check_tag_witness,
    child_tag_record,
    counterterm_model,
    fit_keys,
    ghost0_remainders,
    ghost1_remainders,
    has_hatted_object,
    hatted_part,
    insertion_window,
    loop_factor,
    order_entries,
    plain_bstar_entries,
    remainder_keys,
    tree_classes,
    tree_series,
    update_store,
)
from hepkit_renorm.output import WriterError
from hepkit_renorm.store import OrderStore, Role, StoreEntry, tree_store

DATA = Path(__file__).parent / "data"
CHAIN = json.loads((DATA / "toy_bstar_chain.json").read_text())
FAMILIES = sorted(CHAIN["families"])

QED = {
    "name": "chiral_qed",
    "gauge": {"X": {"group": "U(1)", "coupling": "e"}},
    "fermions": {"P": {"chirality": "L", "X": "1"}, "N": {"chirality": "R", "X": "1"}},
    "gauge_fixing": {"kind": "linear_covariant", "xi": "xi"},
}


# ---------------------------------------------------------------------------------------------- the reference slice
def _coords(d: dict) -> dict[str, Fraction]:
    return {m: Fraction(v) for m, v in d.items() if Fraction(v)}


def class_keys(rec: dict) -> dict[tuple[int, int], dict[str, Fraction]]:
    return {tuple(int(x) for x in rk.split(",")): _coords(v) for rk, v in rec["keys"].items()}


def reference_aux(rec: dict) -> dict[tuple[int, int], dict[str, Fraction]]:
    """The reference's auxiliary window: the class keys ``c[r, k]`` it certifies (both ghost numbers)."""
    out: dict[tuple[int, int], dict[str, Fraction]] = {}
    for name, v in rec["aux_window"].items():
        mono, rk = name.split()
        r, k = (int(x) for x in rk.split(","))
        if Fraction(v):
            out.setdefault((r, k), {})[mono] = Fraction(v)
    return out


def by_n(d: dict) -> dict[int, dict[str, Fraction]]:
    return {int(n): _coords(v) for n, v in d.items()}


@pytest.mark.parametrize("family", FAMILIES)
def test_chain_plain_reproduces_the_reference(family):
    """GB 2.3, 2.4 on plain data: ``E*[n]``, ``hatDelta*[n]`` exactly the reference's, at exactly the keys ``n <= T -
    L``; ``deltaS<L>_eta = -c0`` and ``Lambda<L> = c1`` exactly on the certified window ``r - k <= T - L``."""
    fam = CHAIN["families"][family]
    T = fam["target"]
    for rec in fam["classes"]:
        L = rec["order"]
        keys = class_keys(rec)
        depth = range(T - L + 1)
        window = set(auxiliary_window(L, T))
        aux = reference_aux(rec)
        assert set(aux) <= window
        want_aux = {rk: v for rk, v in keys.items() if rk in window}
        assert aux == want_aux, (family, rec["class"], L)
        if rec["ghost"] == 0:
            out = ghost0_remainders(keys, order=L, target=T)
            ref = by_n(rec["E"])
            assert set(out.E[RATIONAL]) == set(depth)
            assert {n: v for n, v in out.E[RATIONAL].items() if v} == {n: v for n, v in ref.items() if v}
            assert out.deltaS_eta[RATIONAL] == {(r, -k): COORDINATES.neg(v) for (r, k), v in aux.items()}
            # deltaS = -pole(j): the true MS-bar poles of the class
            for j in range(1, L + 1):
                pole = COORDINATES.total(v for (r, k), v in keys.items() if k - r == j)
                assert out.deltaS[RATIONAL][j] == COORDINATES.neg(pole)
        else:
            tree = {int(e): _coords(v) for e, v in rec["tree"].items()}
            out = ghost1_remainders(keys, tree, order=L, target=T)
            ref = by_n(rec["hatDelta"])
            assert set(out.hat[RATIONAL]) == set(depth)
            assert {n: v for n, v in out.hat[RATIONAL].items() if v} == {n: v for n, v in ref.items() if v}
            assert out.Lambda[RATIONAL] == {(r, -k): v for (r, k), v in aux.items()}
            # [0] is hatted: P D_0 = 0
            assert all(m == "qhat2" for m in out.hat[RATIONAL][0])
            entries = plain_bstar_entries(ghost1=out, hatted=lambda m: m == "qhat2")
            hat = next(e for e in entries if e.name == f"hatDelta{L}")
            assert set(hat.keys) <= set(remainder_keys(L, T))


def test_windows():
    """GB 2.7: the remainder keys ``(n, 0)``, ``n <= T - L``; the auxiliary window ``1 <= k <= L``, ``r - k <= T -
    L``; the insertion window of C7 one power of ``eta`` wider; nothing stored when ``T <= L``."""
    for L in range(1, 5):
        for T in range(1, 6):
            assert remainder_keys(L, T) == tuple((n, 0) for n in range(max(T - L + 1, 0)))
            aux = set(auxiliary_window(L, T))
            brute = {(r, k) for r in range(0, 12) for k in range(1, 6) if k <= L and r - k <= T - L}
            assert aux == (brute if T > L else set())
            ins = set(insertion_window(L, T))
            brute_ins = {(r, k) for r in range(0, 12) for k in range(1, 6) if k <= L and r - k <= T - L + 1}
            assert ins == (brute_ins if T >= L else set())
            if T > L:
                assert aux < ins


# ---------------------------------------------------------------------------------------------- plain stores
PLAIN_CLASSES = {0: ("phi", "phi"), 1: ("gh", "phi")}
PLAIN_BASIS = {
    f"{'_'.join(c)}_{form}": {"class": list(c), "form": form} for c in PLAIN_CLASSES.values() for form in ("b", "e")
}


def plain_name(ghost: int, mono: str) -> str:
    return f"{'_'.join(PLAIN_CLASSES[ghost])}_{'e' if mono == 'qhat2' else 'b'}"


def named(v: dict[str, Fraction], ghost: int) -> dict[str, Fraction]:
    return {plain_name(ghost, m): c for m, c in v.items()}


def hatted_plain(name: str) -> bool:
    return name.endswith("_e")


def chain_store(family: str, *, records: list | None = None) -> PlainStore:
    """The plain B* store of a family of the reference (every order ``L <= T - 1``)."""
    fam = CHAIN["families"][family]
    T = fam["target"]
    entries: list[PlainEntry] = []
    classes: dict[str, list] = {}
    for rec in records if records is not None else fam["classes"]:
        L, g = rec["order"], rec["ghost"]
        keys = {rk: named(v, g) for rk, v in class_keys(rec).items()}
        if g == 0:
            out = plain_bstar_entries(ghost0=ghost0_remainders(keys, order=L, target=T), hatted=hatted_plain)
            classes[f"E{L}"] = [PLAIN_CLASSES[0]]
        else:
            tree = {int(e): named(_coords(v), 1) for e, v in rec["tree"].items()}
            out = plain_bstar_entries(ghost1=ghost1_remainders(keys, tree, order=L, target=T), hatted=hatted_plain)
            classes[f"hatDelta{L}"] = [PLAIN_CLASSES[1]]
        entries += out
    return PlainStore(T, tuple(entries), PLAIN_BASIS, classes, frozenset({"agh"}))


def chain_trees(family: str) -> dict[int, dict[int, dict[str, Fraction]]]:
    fam = CHAIN["families"][family]
    return {
        rec["order"]: {int(e): named(_coords(v), 1) for e, v in rec["tree"].items() if int(e) >= 0}
        for rec in fam["classes"]
        if rec["ghost"] == 1
    }


def chain_sets(family: str):
    fam = CHAIN["families"][family]
    orders = range(1, fam["target"])
    forest = {L: {g: [PLAIN_CLASSES[g]] for g in (0, 1)} for L in orders}
    return forest, {L: [PLAIN_CLASSES[1]] for L in orders}


def test_plain_store_round_trip():
    s = chain_store("GF@4")
    back = PlainStore.from_dict(json.loads(json.dumps(s.to_dict())))
    assert back.to_dict() == s.to_dict()


def test_chain_stores_are_insertable_and_prefixes():
    """V24 and C11 on the reference: a store with ``E1 != 0`` and a ``hatDelta1`` with an ``r > k`` origin
    (``c1[2, 1]``), written for targets 3 and 4, is accepted at its target (and below); the target-3 store is refused
    at target 4 naming its target, and it is a prefix of the target-4 store (C11)."""
    s3, s4 = chain_store("GF@3"), chain_store("GF@4")
    assert s3.entry("E1").coefficient((0, 0)) and s3.entry("hatDelta1").coefficient((1, 0))
    assert class_keys(CHAIN["families"]["GF@3"]["classes"][1]).get((2, 1))  # the r > k origin of hatDelta1[1]
    check_insertable(s3, 3)
    check_insertable(s4, 4)
    check_insertable(s4, 3)
    with pytest.raises(InsertabilityError, match="written for target 3"):
        check_insertable(s3, 4)
    check_prefix(s3, s4)
    # a changed value on a key of the old window, and a key the old store does not hold, are both refused
    bad = PlainStore.from_dict(copy.deepcopy(s4.to_dict()))
    d = bad.to_dict()
    for e in d["entries"]:
        if e["name"] == "E1":
            e["laurent"]["0"] = {"phi_phi_b": "1/7"}
    with pytest.raises(InsertabilityError, match="'E1', key \\(0, 0\\)"):
        check_prefix(s3, PlainStore.from_dict(d))
    d = s4.to_dict()
    for e in d["entries"]:
        if e["name"] == "Lambda1":
            e["laurent"]["0,-1"] = {"gh_phi_e": "1"}
    with pytest.raises(InsertabilityError, match="'Lambda1', key \\(0, -1\\)"):
        check_prefix(s3, PlainStore.from_dict(d))


def test_plain_store_refusals():
    """V24 on plain stores: a missing ``hatDelta<L>`` or ``E<L>``; a B* vertex key ``(1, -1)`` or ``(0, 1)`` and an
    auxiliary key outside the window, named with entry and key; a ``hatDelta<L>[(0, 0)]`` with a four-dimensional
    coordinate (C4); a ``DeltaS<L>`` with a hatted coordinate or another key."""
    s = chain_store("GF@3")
    base = s.to_dict()

    def variant(change) -> PlainStore:
        d = copy.deepcopy(base)
        change(d)
        return PlainStore.from_dict(d)

    def drop(name):
        def change(d):
            d["entries"] = [e for e in d["entries"] if e["name"] != name]
            d["remainder_classes"].pop(name, None)

        return change

    def set_key(name, key, value):
        def change(d):
            for e in d["entries"]:
                if e["name"] == name:
                    e["laurent"][key] = value

        return change

    def add_entry(entry: PlainEntry):
        def change(d):
            d["entries"].append(entry.to_dict())

        return change

    with pytest.raises(InsertabilityError, match="no hatDelta2"):
        check_insertable(variant(drop("hatDelta2")), 3)
    with pytest.raises(InsertabilityError, match="no E1"):
        check_insertable(variant(drop("E1")), 3)
    with pytest.raises(InsertabilityError, match=r"'E1': keys \[\(1, -1\)\]"):
        check_insertable(variant(set_key("E1", "1,-1", {"phi_phi_b": "1"})), 3)
    with pytest.raises(InsertabilityError, match=r"'hatDelta1': keys \[\(0, 1\)\]"):
        check_insertable(variant(set_key("hatDelta1", "1", {"gh_phi_e": "1"})), 3)
    with pytest.raises(InsertabilityError, match=r"'hatDelta2': keys \[\(2, 0\)\]"):
        check_insertable(variant(set_key("hatDelta2", "2,0", {"gh_phi_e": "1"})), 3)
    with pytest.raises(InsertabilityError, match=r"'Lambda1': auxiliary keys \[\(4, -1\)\]"):
        check_insertable(variant(set_key("Lambda1", "4,-1", {"gh_phi_e": "1"})), 3)
    with pytest.raises(InsertabilityError, match=r"'hatDelta2', key \(0, 0\).*\['gh_phi_b'\]"):
        check_insertable(variant(set_key("hatDelta2", "0", {"gh_phi_b": "1", "gh_phi_e": "1"})), 3)
    ds_hat = PlainEntry("DeltaS1", 1, Role.CT_FINITE.value, {(0, 0): {"phi_phi_e": Fraction(1)}})
    with pytest.raises(InsertabilityError, match="'DeltaS1', key \\(0, 0\\): a hatted coordinate"):
        check_insertable(variant(add_entry(ds_hat)), 3)
    ds_key = PlainEntry("DeltaS1", 1, Role.CT_FINITE.value, {(0, -1): {"phi_phi_b": Fraction(1)}})
    with pytest.raises(InsertabilityError, match="DeltaS<L> has the key \\(0, 0\\) only"):
        check_insertable(variant(add_entry(ds_key)), 3)
    check_insertable(variant(add_entry(PlainEntry("DeltaS1", 1, "ct_finite", {(0, 0): {"phi_phi_b": 1}}))), 3)


def test_plain_class_coverage():
    """C10 on plain stores: the reference stores pass (a), (b) and (c); a missing forest class, a class passed in
    ``tree_classes`` only, a wrong tree part (C10 (b)) and an entry on an antighost class are refused, naming the
    class and the set; a class recorded as computed with a zero result is accepted."""
    for family in ("GF@3", "GF@4", "GFsq@3"):
        forest, trees_set = chain_sets(family)
        check_class_coverage(chain_store(family), forest, trees_set, trees=chain_trees(family))
    s = chain_store("GF@3")
    forest, trees_set = chain_sets("GF@3")
    extra = ("gh", "psi", "psibar")
    with pytest.raises(ClassCoverageError, match=r"order 1: the class \('gh', 'psi', 'psibar'\) of F\^1 \(forest\)_1"):
        check_class_coverage(s, {**forest, 1: {0: forest[1][0], 1: forest[1][1] + [extra]}}, trees_set)
    with pytest.raises(ClassCoverageError, match=r"order 2: the class \('gh', 'psi', 'psibar'\) of T \(tree\)_2"):
        check_class_coverage(s, forest, {**trees_set, 2: trees_set[2] + [extra]})
    with pytest.raises(ClassCoverageError, match=r"the class \('phi', 'psi'\) of F\^0_1"):
        check_class_coverage(s, {**forest, 1: {0: forest[1][0] + [("phi", "psi")], 1: forest[1][1]}}, trees_set)
    # recorded as computed with a zero result: accepted
    d = s.to_dict()
    d["remainder_classes"]["hatDelta1"].append(list(extra))
    d["remainder_classes"]["E1"].append(["phi", "psi"])
    zero_ok = PlainStore.from_dict(d)
    check_class_coverage(
        zero_ok,
        {**forest, 1: {0: forest[1][0] + [("phi", "psi")], 1: forest[1][1] + [extra]}},
        {**trees_set, 1: trees_set[1] + [extra]},
        trees=chain_trees("GF@3"),
    )
    # C10 (b): a tree coefficient that the stored remainder does not carry
    trees = chain_trees("GF@3")
    trees[1][1] = COORDINATES.add(trees[1].get(1, {}), {"gh_phi_b": Fraction(1, 3)})
    with pytest.raises(ClassCoverageError, match=r"order 1, class \('gh', 'phi'\), key \(1, 0\)"):
        check_class_coverage(s, forest, trees_set, trees=trees)
    # C10 (c): an entry with an antighost leg
    basis = dict(PLAIN_BASIS, agh_gh_b={"class": ["agh", "gh"], "form": "b"})
    d = s.to_dict()
    d["basis"] = basis
    for e in d["entries"]:
        if e["name"] == "E1":
            e["laurent"]["0"]["agh_gh_b"] = "1"
    with pytest.raises(ClassCoverageError, match=r"'E1': the class \('agh', 'gh'\) has an antighost"):
        check_class_coverage(PlainStore.from_dict(d), forest, trees_set)


def test_structural_zero_records():
    """C10 (a') and its use in ``check_insertable``: a class of ``F^0_L`` may be recorded zero by structure only with
    a passing admission check and a clean C12; a record with either missing or failed is refused."""
    s = chain_store("GF@3")
    forest, trees_set = chain_sets("GF@3")
    d = s.to_dict()
    d["entries"] = [e for e in d["entries"] if e["name"] != "E2"]
    d["remainder_classes"].pop("E2")
    no_e2 = PlainStore.from_dict(d)
    with pytest.raises(InsertabilityError, match="no E2"):
        check_insertable(no_e2, 3)
    with pytest.raises(ClassCoverageError, match=r"F\^0_2"):
        check_class_coverage(no_e2, forest, trees_set)
    good = StructuralZero(2, (PLAIN_CLASSES[0],), admission=True, witness=True)
    check_insertable(no_e2, 3, structural=[good])
    check_class_coverage(no_e2, forest, trees_set, structural=[good])
    for bad in (
        StructuralZero(2, (PLAIN_CLASSES[0],), admission=True, witness=False),
        StructuralZero(2, (PLAIN_CLASSES[0],), admission=None, witness=True),
    ):
        with pytest.raises(InsertabilityError, match="admission .* C12"):
            check_insertable(no_e2, 3, structural=[bad])
        with pytest.raises(ClassCoverageError, match="C10 \\(a'\\)"):
            check_class_coverage(no_e2, forest, trees_set, structural=[bad])
    # a record of other classes does not cover the missing one
    other = StructuralZero(2, (("phi", "psi"),), admission=True, witness=True)
    with pytest.raises(ClassCoverageError, match=r"F\^0_2"):
        check_class_coverage(no_e2, forest, trees_set, structural=[other])


def test_locality_and_identities_on_plain_data():
    """C5 and C6 on plain data: ``"logM"`` or ``"L"`` at one key raise ``NonLocalRemainder``; ``"zeta3"`` is accepted at
    ``L = 3`` and refused at ``L = 2``; a ``D^(2)`` whose ``(0, -1)`` key survives (the pole identity fails) raises
    ``RemainderIdentityError``; ``hatDelta*[0]`` with a four-dimensional coordinate (``P D_0 != 0``) too."""
    keys = {(0, 1): {"x": Fraction(1)}, (1, 1): {"x": Fraction(1, 2)}}
    for channel in ("logM", "L"):
        with pytest.raises(NonLocalRemainder, match=f"'{channel}' at key \\(1, 1\\)"):
            ghost0_remainders({RATIONAL: keys, channel: {(1, 1): {"x": Fraction(1)}}}, order=2, target=3)
        assert issubclass(NonLocalRemainder, NonLocalReadout)
    out = ghost0_remainders({RATIONAL: keys, "zeta3": {(1, 1): {"x": Fraction(1)}}}, order=3, target=4)
    assert out.E["zeta3"][0] == {"x": Fraction(1)}
    with pytest.raises(NonLocalRemainder, match="'zeta3'"):
        ghost0_remainders({RATIONAL: keys, "zeta3": {(1, 1): {"x": Fraction(1)}}}, order=2, target=3)
    # the unprojected pole identity: D_{-1} = sum_{k-r=1} c1 + tree[-1]
    with pytest.raises(RemainderIdentityError, match="eps\\^-1"):
        ghost1_remainders({(0, 1): {"x": Fraction(1)}, (1, 1): {"x": Fraction(1)}}, {}, order=2, target=3)
    ok = ghost1_remainders({(0, 1): {"x": Fraction(1)}}, {-1: {"x": Fraction(-1)}}, order=2, target=3)
    assert ok.hat[RATIONAL][0] == {}
    with pytest.raises(RemainderIdentityError, match="eps\\^-2"):
        ghost1_remainders({(0, 2): {"x": Fraction(1)}}, {}, order=2, target=3)
    with pytest.raises(RemainderIdentityError, match="P D_0"):
        plain_bstar_entries(
            ghost1=ghost1_remainders({(1, 1): {"x_b": Fraction(1)}}, {}, order=1, target=2), hatted=hatted_plain
        )
    with pytest.raises(ValueError, match="1 <= k <= 2"):
        ghost0_remainders({(0, 3): {"x": Fraction(1)}}, order=2, target=3)


def test_strata_add_up():
    """The loop strata kept for C7 add up to the class sums (:func:`check_strata`)."""
    rec = CHAIN["families"]["GF@3"]["classes"][2]
    keys = class_keys(rec)
    half = {rk: {m: c / 2 for m, c in v.items()} for rk, v in keys.items()}
    check_strata(ClassSums(("phi", "phi"), 0, 2, keys, {1: half, 2: half}))
    with pytest.raises(RemainderIdentityError, match="key \\(0, 1\\)"):
        check_strata(ClassSums(("phi", "phi"), 0, 2, keys, {2: half}))
    with pytest.raises(RemainderIdentityError, match="outside 1..2"):
        check_strata(ClassSums(("phi", "phi"), 0, 2, keys, {3: keys}))


# ---------------------------------------------------------------------------------------------- C12
def test_tag_witness_on_records():
    """C12 on per-graph records: clean records pass; a ghost-number-0 graph with a key ``r >= 1``, an ordinary child
    with a tagged key or with a hatted object fail, naming graph, child and key; a tagged child that contains the
    ghost-number-1 vertex is legitimate."""
    clean = [
        {"graph": "g0", "ghost_number": 0, "keys": [[0, 1], [0, 2]], "children": [{"child": "c", "ordinary": True}]},
        {
            "graph": "g1",
            "ghost_number": 1,
            "keys": [[1, 1], [2, 2]],
            "children": [
                {"child": "a", "ordinary": False, "keys": [[1, 1]], "hatted": True},
                {"child": "b", "ordinary": True, "keys": [[0, 1]]},
            ],
        },
    ]
    w = check_tag_witness(clean)
    assert w.clean and w.graphs == 2
    bad = [
        GraphTagRecord("g0", 0, ((0, 1), (1, 1))),
        GraphTagRecord("g1", 1, ((1, 1),), (ChildTagRecord("b", True, ((1, 1),)),)),
        GraphTagRecord("g2", 1, (), (ChildTagRecord("w", True, ((0, 1),), True),)),
    ]
    w = check_tag_witness(bad, raise_on_violation=False)
    assert not w.clean and len(w.violations) == 3
    assert "graph g0 (ghost number 0): tagged key (1, 1)" in w.violations
    assert "graph g1, ordinary child b: tagged key (1, 1)" in w.violations
    assert "graph g2, ordinary child w: a hatted object in its pole" in w.violations
    with pytest.raises(TagWitnessError, match="graph g0"):
        check_tag_witness(bad)


def _two_point(model, a: str, b: str, head, k: int = 1) -> LocalFunctional:
    mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    return LocalFunctional.integrate(
        Density.monomial(model.fields, k * head(mu, nu), Occurrence(a, (), (mu,)), Occurrence(b, (), (nu,)))
    )


@pytest.fixture(scope="module")
def toy():
    model = toy_model()
    return model, BRST(model)


def test_hatted_detector_projects(toy):
    """C12 (ii) decides "hatted" by projection: a child pole written "full minus barred" (``g - gbar``) has no hatted
    head, which a syntactic scan misses, and is flagged; a barred one is not."""
    model, _ = toy
    H = tn.HEADS
    full_minus_barred = LocalFunctional.integrate(
        _two_point(model, "F", "F", H["g"]) - _two_point(model, "F", "F", H["gbar"])
    )
    assert not any(h in str(full_minus_barred.expr) for h in ("ghat", "sphat", "gammahat"))
    assert has_hatted_object(model, full_minus_barred)
    assert not has_hatted_object(model, _two_point(model, "F", "F", H["gbar"]))
    assert is_zero(
        model, LocalFunctional.integrate(hatted_part(model, full_minus_barred) - _two_point(model, "F", "F", H["ghat"]))
    )
    rec = child_tag_record(model, "c", True, {(0, 1): full_minus_barred, (1, 1): LocalFunctional(model.fields)})
    assert rec.keys == ((0, 1),) and rec.hatted
    with pytest.raises(TagWitnessError, match="ordinary child c: a hatted object"):
        check_tag_witness([GraphTagRecord("G", 0, ((0, 1),), (rec,))])


# ---------------------------------------------------------------------------------------------- the functional layer
def functional_of(model, coords: dict[str, Fraction], ghost: int) -> LocalFunctional:
    """``qbar2`` / ``qhat2`` as the barred / hatted two-point functional of ``(F, F)`` (ghost 0) or ``(gh_X, F)``."""
    a = "F" if ghost == 0 else "gh_X"
    total = Density(model.fields)
    for m, c in coords.items():
        head = tn.HEADS["ghat" if m == "qhat2" else "gbar"]
        total = total + _two_point(model, a, "F", head).scale(num(c))
    return LocalFunctional.integrate(total)


def num(c: Fraction):
    from symbolica import Expression

    return Expression.num(c.numerator) / c.denominator


FCLASS = {0: ("F", "F"), 1: ("F", "gh_X")}


def chain_results(model, brst, family: str) -> list[OrderResult]:
    fam = CHAIN["families"][family]
    T = fam["target"]
    out: dict[int, OrderResult] = {}
    for rec in fam["classes"]:
        L, g = rec["order"], rec["ghost"]
        res = out.setdefault(L, OrderResult(L, None, None, target=T, model=model, brst=brst))
        keys = {rk: functional_of(model, v, g) for rk, v in class_keys(rec).items()}
        fits = KeyFits(g, L, keys, (FCLASS[g],))
        if g == 0:
            res.ghost0 = fits
        else:
            res.ghost1 = fits
            res.tree = {int(e): functional_of(model, _coords(v), 1) for e, v in rec["tree"].items()}
    return [out[L] for L in sorted(out)]


def unit(entry: StoreEntry, key) -> LocalFunctional:
    return LocalFunctional.integrate(entry.coefficient(key).scale(loop_factor(-entry.loop_order)))


def same(model, a: LocalFunctional, b: LocalFunctional) -> bool:
    d = LocalFunctional.integrate(a - b)
    return d.is_zero() or is_zero(model, d)


@pytest.mark.parametrize("family", ["GF@4", "GFsq@3"])
def test_chain_through_order_entries(toy, family):
    """``order_entries`` on the reference's class keys given as local functionals: ``E<L>``, ``hatDelta<L>``,
    ``deltaS<L>_eta``, ``Lambda<L>`` equal the reference at every key, with exactly the keys of GB 2.7; the store
    built by ``update_store`` records its target and classes and passes ``check_insertable`` (C4 included)."""
    model, brst = toy
    fam = CHAIN["families"][family]
    T = fam["target"]
    store = OrderStore(model.fields)
    for res in chain_results(model, brst, family):
        L = res.order
        by = {e.name: e for e in order_entries(res, target=T)}
        assert set(by) == {f"E{L}", f"deltaS{L}_eta", f"hatDelta{L}", f"Lambda{L}"}
        assert by[f"E{L}"].role is Role.CT_FINITE and by[f"hatDelta{L}"].role is Role.BREAKING
        assert not by[f"Lambda{L}"].vertex and not by[f"deltaS{L}_eta"].vertex
        for rec in fam["classes"]:
            if rec["order"] != L:
                continue
            g = rec["ghost"]
            name, ref = (f"E{L}", by_n(rec["E"])) if g == 0 else (f"hatDelta{L}", by_n(rec["hatDelta"]))
            entry = by[name]
            assert set(entry.keys) <= set(remainder_keys(L, T))
            for n in range(T - L + 1):
                assert same(model, unit(entry, (n, 0)), functional_of(model, ref.get(n, {}), g)), (name, n)
            aux = by[f"deltaS{L}_eta" if g == 0 else f"Lambda{L}"]
            sign = -1 if g == 0 else 1
            want = reference_aux(rec)
            assert {(r, -k) for (r, k) in want} == set(aux.keys)
            for (r, k), v in want.items():
                assert same(
                    model, unit(aux, (r, -k)), LocalFunctional.integrate(functional_of(model, v, g).scale(sign))
                )
        update_store(store, res, target=T)
    assert store.target == T
    canon = {g: tuple(sorted(c, key=model.fields.order)) for g, c in FCLASS.items()}
    assert store.remainder_classes["E1"] == (canon[0],) and store.remainder_classes["hatDelta1"] == (canon[1],)
    check_insertable(store, T)
    back = OrderStore.from_json(model, store.to_json())
    assert back.target == T and back.remainder_classes == store.remainder_classes


def test_functional_stores_are_prefixes(toy):
    """C11 on functional stores: the store of the reference family written for target 3 is a prefix of the one
    written for target 4 (same values on every key of the old window); a changed coefficient is refused."""
    model, brst = toy

    def build(family: str) -> OrderStore:
        store = OrderStore(model.fields)
        for res in chain_results(model, brst, family):
            update_store(store, res, target=CHAIN["families"][family]["target"])
        return store

    s3, s4 = build("GF@3"), build("GF@4")
    check_prefix(s3, s4, model=model)
    with pytest.raises(ValueError, match="needs the model"):
        check_prefix(s3, s4)
    bad = OrderStore(model.fields, target=4)
    for e in s4:
        if e.name == "E1":
            laurent = dict(e.laurent)
            laurent[(0, 0)] = LocalFunctional.integrate(laurent[(0, 0)].scale(2))
            e = StoreEntry(e.name, e.loop_order, e.role, laurent, e.description, e.bookkeeping, e.vertex)
        bad.add(e)
    with pytest.raises(InsertabilityError, match="'E1', key \\(0, 0\\)"):
        check_prefix(s3, bad, model=model)


def test_functional_refusals(toy):
    """V24 on functional stores: a target-2 store is refused at target 3 naming its target; a store without
    ``hatDelta1`` (a one-loop store; a target-2 store without it) is refused at target 2; ``check_eta_evanescent``
    refuses a ``hatDelta2[(0, 0)]`` with a four-dimensional coordinate and one written "full minus barred"; a
    ``DeltaS1`` with a hatted coordinate is refused (by projection when the model is given)."""
    model, brst = toy
    H = tn.HEADS
    results = chain_results(model, brst, "GF@3")
    two = OrderStore(model.fields)
    res1 = results[0]
    res1.target = 2
    update_store(two, res1, target=2)
    check_insertable(two, 2)
    with pytest.raises(InsertabilityError, match="written for target 2"):
        check_insertable(two, 3)
    with pytest.raises(InsertabilityError, match="written for target 1"):
        check_insertable(OrderStore(model.fields), 2)
    no_hat = OrderStore(model.fields, target=2)
    for e in two:
        if e.name != "hatDelta1":
            no_hat.add(e)
    with pytest.raises(InsertabilityError, match="no hatDelta1"):
        check_insertable(no_hat, 2)
    hatted = _two_point(model, "gh_X", "F", H["ghat"])
    for bad in (
        LocalFunctional.integrate(hatted + _two_point(model, "gh_X", "F", H["gbar"])),
        LocalFunctional.integrate(_two_point(model, "gh_X", "F", H["g"]) - _two_point(model, "gh_X", "F", H["gbar"])),
    ):
        entry = StoreEntry("hatDelta2", 2, Role.BREAKING, {(0, 0): bad}, "", "B")
        with pytest.raises(InsertabilityError, match="'hatDelta2', key \\(0, 0\\)"):
            check_eta_evanescent(entry)
    check_eta_evanescent(StoreEntry("hatDelta2", 2, Role.BREAKING, {(0, 0): hatted}, "", "B"))
    for ds, needs_model in (
        (_two_point(model, "F", "F", H["ghat"]), False),
        (_two_point(model, "F", "F", H["g"]), True),
    ):
        store = OrderStore(model.fields, target=2)
        for e in two:
            store.add(e)
        store.add(StoreEntry("DeltaS1", 1, Role.CT_FINITE, {0: LocalFunctional.integrate(ds.scale(loop_factor(1)))}))
        if needs_model:
            check_insertable(store, 2)  # no hatted head: the syntactic scan does not see it
        with pytest.raises(InsertabilityError, match="'DeltaS1', key \\(0, 0\\): a hatted coordinate"):
            check_insertable(store, 2, model=model)


def test_functional_identities(toy):
    """C6 in the functional layer: ``P D_0 != 0``, a surviving pole of ``D``, a direct diagonal fit that differs
    from the sum of the per-key fits, and an antighost class that is not the source-shift image are refused; a
    computed zero is written as a zero ``(0, 0)`` key and recorded."""
    model, brst = toy
    H = tn.HEADS
    qbar = _two_point(model, "gh_X", "F", H["gbar"])
    qhat = _two_point(model, "gh_X", "F", H["ghat"])
    zero = LocalFunctional(model.fields)

    def result(ghost1=None, ghost0=None, tree=None):
        return OrderResult(2, None, None, target=3, model=model, brst=brst, ghost0=ghost0, ghost1=ghost1, tree=tree)

    with pytest.raises(RemainderIdentityError, match="P D_0"):
        order_entries(result(KeyFits(1, 2, {(1, 1): qbar}, (FCLASS[1],)), tree={}))
    with pytest.raises(RemainderIdentityError, match="eps\\^-1"):
        order_entries(result(KeyFits(1, 2, {(0, 1): qhat}, (FCLASS[1],)), tree={}))
    with pytest.raises(RemainderIdentityError, match="direct fit"):
        order_entries(result(KeyFits(1, 2, {(1, 1): qhat}, (FCLASS[1],), diagonal={0: zero}), tree={}))
    q0 = _two_point(model, "F", "F", H["gbar"])
    with pytest.raises(RemainderIdentityError, match="direct fit"):
        order_entries(result(ghost0=KeyFits(0, 2, {(1, 1): q0}, (FCLASS[0],), diagonal={0: zero})))
    agh = LocalFunctional.integrate(Density.monomial(model.fields, 1, Occurrence("agh_X"), Occurrence("gh_X")))
    with pytest.raises(RemainderIdentityError, match="antighost or auxiliary leg"):
        order_entries(result(ghost0=KeyFits(0, 2, {(1, 1): LocalFunctional.integrate(q0 + agh)}, (FCLASS[0],))))
    by = {
        e.name: e
        for e in order_entries(
            result(ghost0=KeyFits(0, 2, {}, (FCLASS[0],)), ghost1=KeyFits(1, 2, {}, (FCLASS[1],)), tree={})
        )
    }
    assert by["E2"].keys == ((0, 0),) and by["E2"].coefficient(0, 0).is_zero()
    assert by["hatDelta2"].keys == ((0, 0),) and by["Lambda2"].keys == ((0, -1),)


def test_transcendental_channels_are_kept(toy):
    """C5 in the functional layer: at order 3 a ``zeta3`` part of the class keys is written into ``E3``, ``hatDelta3``
    and the auxiliary keys as ``constant_symbol("zeta3")`` times its functional; at order 2 it is refused."""
    from hepkit_renorm.orders import constant_symbol

    model, brst = toy
    H = tn.HEADS
    q0 = _two_point(model, "F", "F", H["gbar"])
    q1 = _two_point(model, "gh_X", "F", H["ghat"])
    z = constant_symbol("zeta3")
    fits0 = KeyFits(0, 3, {(1, 1): q0}, (FCLASS[0],), {"zeta3": {(1, 1): q0, (2, 1): q0}})
    fits1 = KeyFits(1, 3, {(1, 1): q1}, (FCLASS[1],), {"zeta3": {(1, 1): q1}})
    res = OrderResult(3, None, None, target=4, model=model, brst=brst, ghost0=fits0, ghost1=fits1, tree={})
    by = {e.name: e for e in order_entries(res)}
    from symbolica import Expression

    zero = LocalFunctional(model.fields)
    for name, key, rational, part in (
        ("E3", (0, 0), q0, q0),
        ("E3", (1, 0), zero, q0),
        ("deltaS3_eta", (1, -1), LocalFunctional.integrate(q0.scale(-1)), LocalFunctional.integrate(q0.scale(-1))),
        ("hatDelta3", (0, 0), q1, q1),
        ("Lambda3", (1, -1), q1, q1),
    ):
        got = by[name].coefficient(key).scale(loop_factor(-3)).expr.expand()
        at0 = LocalFunctional(model.fields, got.replace(z, Expression.num(0)))
        at1 = LocalFunctional(model.fields, got.replace(z, Expression.num(1)))
        assert same(model, at0, rational), (name, key)
        assert same(model, LocalFunctional.integrate(at1 - at0), part), (name, key)
    with pytest.raises(NonLocalRemainder, match="zeta3"):
        order_entries(
            OrderResult(
                2,
                None,
                None,
                target=3,
                model=model,
                brst=brst,
                ghost0=KeyFits(0, 2, {(1, 1): q0}, (FCLASS[0],), {"zeta3": {(1, 1): q0}}),
            )
        )


def test_tree_classes_and_tree_series(toy):
    """``tree_series``: ``b_d`` of the poles of ``deltaS^(l)`` with ``d = 4 - 2 eps`` expanded and ``b_d DeltaS^(l)``;
    ``tree_classes`` (``T_L``) lists the ghost-number-1 classes with a hatted ``eps^0`` part or any ``eps^n`` part."""
    model, brst = toy
    from symbolica import Expression

    store = OrderStore(model.fields, target=3)
    mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    # a ghost-number-0 pole with an explicit d: its b_d at eps^0 comes from d = 4 - 2 eps alone
    a, b = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    c1 = LocalFunctional.integrate(
        Density.monomial(
            model.fields,
            (tn.d - 4) * tn.HEADS["ghat"](mu, nu) * tn.HEADS["g"](a, b),
            Occurrence("X", (a,), (mu,)),
            Occurrence("X", (b,), (nu,)),
        )
    )
    series = tree_series(1, store, brst, singular={1: c1}, upto=1)
    assert set(series) <= {-1, 0, 1}
    assert -1 not in series  # (d - 4)/eps has no pole
    plain = tree_series(
        1,
        store,
        brst,
        singular={1: LocalFunctional.integrate(c1.map_coefficients(lambda c: c.replace(tn.d, Expression.num(4))))},
        upto=1,
    )
    assert not plain
    assert 0 in series
    classes = tree_classes(model, series, order=1, target=3)
    assert classes and all(sum(model.fields[x].ghost_number for x in c) == 1 for c in classes)


# ---------------------------------------------------------------------------------------------- chiral QED: C10 (b) and the writer
@pytest.fixture(scope="module")
def qed():
    model = model_from_dict(QED)
    brst = BRST(model)
    return model, brst, OrderContext(model, brst=brst)


STERILE_CLASS = ("gh_X", "P", "Pbar")


def _q_r(model, brst, ctx) -> LocalFunctional:
    """The element of ``Q`` whose ``b_d`` has a hatted part on ``(gh_X, P, Pbar)`` (``Q_R``, report eq:bd-Oc)."""
    simp = model.simplifier()
    for e in ctx.Q.elements:
        img = LocalFunctional.integrate(brst.b_d(e.functional))
        ev = LocalFunctional.integrate(img.evanescent(simp))
        if any(sorted(c) == sorted(STERILE_CLASS) for c in ev.leg_classes()):
            return e.functional
    raise AssertionError("no Q_R element")


def test_sterile_tree_part_is_checked(qed):
    """C10 (b) (r21_fix): with a ``Q_R`` term ``z != 0`` in ``DeltaS1`` of chiral QED (synthetic), a store whose
    ``hatDelta1`` lacks the tree part ``z Delta_1`` on the sterile component of ``(gh_X, P, Pbar)`` is refused naming
    class, key and component; with it stored there, it is accepted. The class is in ``T_1``."""
    model, brst, ctx = qed
    z = num(Fraction(3, 5))
    ds = LocalFunctional.integrate(_q_r(model, brst, ctx).scale(z))
    store0 = tree_store(model, brst)
    tree = tree_series(1, store0, brst, singular={}, restoring=ds, upto=1)
    assert any(sorted(c) == sorted(STERILE_CLASS) for c in tree_classes(model, tree, order=1, target=2))
    simp = model.simplifier()
    hat0 = LocalFunctional.integrate(tree[0].evanescent(simp))
    lf = loop_factor(1)
    canon = tuple(sorted(STERILE_CLASS, key=model.fields.order))

    def store_with(value: LocalFunctional) -> OrderStore:
        st = OrderStore(model.fields, target=2)
        st.add(StoreEntry("hatDelta1", 1, Role.BREAKING, {(0, 0): LocalFunctional.integrate(value.scale(lf))}, "", "B"))
        st.add(StoreEntry("Lambda1", 1, Role.BREAKING, {(0, -1): LocalFunctional(model.fields)}, "", "B", False))
        st.add(StoreEntry("E1", 1, Role.CT_FINITE, {(0, 0): LocalFunctional(model.fields)}, "", "B"))
        st.record_classes("hatDelta1", [canon])
        st.record_classes("E1", [])
        return st

    sets = ({1: {0: [], 1: [canon]}}, {1: [canon]})
    with pytest.raises(ClassCoverageError, match=r"order 1, class .*key \(0, 0\).*sterile"):
        check_class_coverage(store_with(LocalFunctional(model.fields)), *sets, model=model, trees={1: tree})
    check_class_coverage(store_with(hat0), *sets, model=model, trees={1: tree}, brst=brst)


def test_writer_refuses_an_auxiliary_key_outside_the_window(qed):
    """GB 2.7, C11: the writer refuses an auxiliary key with ``r - k = T - L + 1``; ``check_insertable`` too."""
    model, brst, _ = qed
    st = tree_store(model, brst)
    st.target = 2
    zero = LocalFunctional(model.fields)
    st.add(StoreEntry("hatDelta1", 1, Role.BREAKING, {(0, 0): zero}, "", "B"))
    st.add(StoreEntry("E1", 1, Role.CT_FINITE, {(0, 0): zero}, "", "B"))
    mu = tn.fresh(tn.LORENTZ)
    lam = LocalFunctional.integrate(
        Density.monomial(model.fields, 1, Occurrence("gh_X", (), (mu,)), Occurrence("X", (mu,)))
    )
    st.add(StoreEntry("Lambda1", 1, Role.BREAKING, {(3, -1): lam}, "", "B", False))
    with pytest.raises(InsertabilityError, match=r"'Lambda1': auxiliary keys \[\(3, -1\)\]"):
        check_insertable(st, 2)
    with pytest.raises(WriterError, match="Lambda1"):
        counterterm_model(model, st)


# ---------------------------------------------------------------------------------------------- order 2 on chiral QED
@pytest.fixture(scope="module")
def qed2(qed):
    model, brst, _ = qed
    return OrderContext(model, 2, brst=brst)


def _combination(ctx, elements, seed: int, *, hatted_only: bool = False) -> LocalFunctional:
    """A random combination of basis elements with polynomial coefficients on their graded supports (as the fits
    reconstruct them, :meth:`~hepkit_renorm.matching.OrderContext.support`)."""
    import random

    from hepkit_renorm.matching import combine

    rng = random.Random(seed)
    coeffs = {}
    for e in elements:
        if hatted_only and not e.hatted:
            continue
        poly = {}
        for exp in ctx.support(e.functional):
            c = Fraction(rng.randint(-7, 7), rng.randint(1, 5))
            if c:
                poly[tuple(exp)] = c
        if poly:
            coeffs[e.name] = poly
    return combine(ctx, list(elements), coeffs)


def _amplitude(f: LocalFunctional, order: int) -> LocalFunctional:
    """The class data of a vertex function ``V_f`` at order ``l``: ``(-i)^(l-1) V_f`` (matching docstring 'Units')."""
    return LocalFunctional.integrate(f.scale((-tn.I) ** (order - 1)))


def test_fit_keys_and_order_entries_at_order_two(qed2):
    """The fit route: per-key class data (``KeyData`` amplitudes of random combinations of the ghost-0 basis on ``(X,
    X)`` and of the ghost-1 basis on ``(X, gh_X)``, hatted at ``r = k``) are fitted per key of the window by
    ``fit_keys`` (with the direct diagonal fits of C6 and the loop strata of C7), and ``order_entries`` at target 3
    writes ``E2[n] = sum_{r-k=n} c0``, ``hatDelta2[n] = sum_{r-k=n} c1`` (no tree side here) and the auxiliary keys."""
    from hepkit_renorm.matching import KeyData

    ctx = qed2
    model = ctx.model
    c0, c1 = [("X", "X")], [("X", "gh_X")]
    b0, b1 = ctx.all_order(0).restrict(c0), ctx.all_order(1).restrict(c1)
    keys0 = {
        rk: _combination(ctx, b0.elements, 10 + n)
        for n, rk in enumerate([(0, 1), (0, 2), (1, 1), (1, 2), (2, 1), (3, 2)])
    }
    keys1 = {(1, 1): _combination(ctx, b1.elements, 30, hatted_only=True), (2, 1): _combination(ctx, b1.elements, 31)}
    lower = {(1, 1): _combination(ctx, b0.elements, 40)}
    data0 = KeyData(2, {rk: _amplitude(f, 2) for rk, f in keys0.items()}, lower={1: lower})
    data1 = KeyData(2, {rk: _amplitude(f, 2) for rk, f in keys1.items()})
    fits0 = fit_keys(ctx, data0, ghost_number=0, target=3, classes=c0, basis=b0, strata=True)
    fits1 = fit_keys(ctx, data1, ghost_number=1, target=3, classes=c1, basis=b1)
    assert set(fits0.keys) == set(auxiliary_window(2, 3)) and set(fits0.strata) == {1, 2}
    for rk in auxiliary_window(2, 3):
        assert same(model, fits0.strata[2][rk], keys0.get(rk, LocalFunctional(model.fields))), rk
    res = OrderResult(2, None, None, target=3, model=model, brst=ctx.brst, ghost0=fits0, ghost1=fits1, tree={})
    by = {e.name: e for e in order_entries(res)}
    for n in (0, 1):
        want0 = LocalFunctional.integrate(
            sum((fits0.keys[(r, k)] for (r, k) in fits0.keys if r - k == n), Density(model.fields))
        )
        assert same(model, unit(by["E2"], (n, 0)), want0), n
        want1 = LocalFunctional.integrate(sum((keys1[(r, k)] for (r, k) in keys1 if r - k == n), Density(model.fields)))
        assert same(model, unit(by["hatDelta2"], (n, 0)), want1), n
    assert same(model, unit(by["deltaS2_eta"], (0, -2)), LocalFunctional.integrate(keys0[(0, 2)].scale(-1)))
    assert set(by["Lambda2"].keys) == {(1, -1), (2, -1)}


def test_standard_entries_at_order_two(qed2):
    """``order_entries`` at order 2 (the writer of ``deltaS2`` per pole order, ``DeltaS2``, ``bd_deltaS2`` per pole
    order, ``bd_DeltaS2``, ``Sq2``), from the results of the matching and the restoring solve (stand-ins with the
    same attributes), at target 2: no B* entry."""
    from types import SimpleNamespace

    ctx = qed2
    model, brst = ctx.model, ctx.brst
    b0 = ctx.all_order(0).restrict([("X", "X")])
    C1, C2 = _combination(ctx, b0.elements, 1), _combination(ctx, b0.elements, 2)
    DS = _combination(ctx, [e for e in b0.elements if not e.hatted], 3)
    singular = SimpleNamespace(
        context=ctx,
        poles={
            1: SimpleNamespace(functional=lambda m=RATIONAL: C1, transcendental={}),
            2: SimpleNamespace(functional=lambda m=RATIONAL: C2, transcendental={}),
        },
    )
    restoring = SimpleNamespace(functional=lambda: DS)
    sq = {
        -1: LocalFunctional.integrate(C1.scale(loop_factor(2))),
        0: LocalFunctional.integrate(DS.scale(loop_factor(2))),
    }
    res = OrderResult(2, singular, restoring, target=2, quadratic=sq)
    by = {e.name: e for e in order_entries(res)}
    assert list(by) == ["deltaS2", "DeltaS2", "bd_deltaS2", "bd_DeltaS2", "Sq2"]
    assert by["deltaS2"].keys == ((0, -2), (0, -1)) and by["bd_deltaS2"].keys == ((0, -2), (0, -1))
    assert by["DeltaS2"].keys == ((0, 0),) and by["Sq2"].keys == ((0, -1), (0, 0))
    assert same(model, unit(by["deltaS2"], (0, -2)), C2) and same(model, unit(by["deltaS2"], (0, -1)), C1)
    assert same(model, unit(by["bd_deltaS2"], (0, -2)), LocalFunctional.integrate(brst.b_d(C2)))
    assert by["Sq2"].bookkeeping == by["bd_deltaS2"].bookkeeping == "A" and by["deltaS2"].bookkeeping == ""
    with pytest.raises(ValueError, match="eps powers -2..0"):
        order_entries(OrderResult(2, singular, restoring, target=2, quadratic={1: sq[0]}))


def test_standard_entries_keep_the_transcendental_channels(qed2):
    """At order 3 the ``zeta3`` part of a pole fit is written into ``deltaS3`` and ``bd_deltaS3`` as
    ``constant_symbol("zeta3")`` times its functional (stand-ins for the matching results)."""
    from types import SimpleNamespace

    from symbolica import Expression

    from hepkit_renorm.orders import constant_symbol

    ctx = qed2
    model, brst = ctx.model, ctx.brst
    b0 = ctx.all_order(0).restrict([("X", "X")])
    C1, Z1 = _combination(ctx, b0.elements, 1), _combination(ctx, b0.elements, 5)
    DS = _combination(ctx, [e for e in b0.elements if not e.hatted], 3)
    fit = SimpleNamespace(functional=lambda m=RATIONAL: C1 if m == RATIONAL else Z1, transcendental={"zeta3": {}})
    res = OrderResult(3, SimpleNamespace(context=ctx, poles={1: fit}), SimpleNamespace(functional=lambda: DS), target=3)
    by = {e.name: e for e in order_entries(res)}
    z = constant_symbol("zeta3")
    for name, rational, part in (
        ("deltaS3", C1, Z1),
        ("bd_deltaS3", LocalFunctional.integrate(brst.b_d(C1)), LocalFunctional.integrate(brst.b_d(Z1))),
    ):
        got = by[name].coefficient(0, -1).scale(loop_factor(-3)).expr.expand()
        at0 = LocalFunctional(model.fields, got.replace(z, Expression.num(0)))
        at1 = LocalFunctional(model.fields, got.replace(z, Expression.num(1)))
        assert same(model, at0, rational), name
        assert same(model, LocalFunctional.integrate(at1 - at0), part), name
