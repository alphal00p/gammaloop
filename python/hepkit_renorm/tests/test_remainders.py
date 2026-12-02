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
import re
from fractions import Fraction
from pathlib import Path

import pytest
from symbolica import Expression, S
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
    TagWitness,
    TagWitnessError,
    auxiliary_window,
    check_class_coverage,
    check_eta_evanescent,
    check_insertable,
    check_prefix,
    check_strata,
    c12_hatted_part,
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
            assert remainder_keys(L, T) == (tuple((n, 0) for n in range(T - L + 1)) if T > L else ())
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
    f"{'_'.join(c)}_{form}": {"class": list(c), "form": form}
    for c in PLAIN_CLASSES.values()
    for form in ("b", "e", "f")
}
PLAIN_GHOST = {"phi": 0, "gh": 1, "agh": -1, "psi": 0, "psibar": 0}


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
    return PlainStore(T, tuple(entries), PLAIN_BASIS, classes, frozenset({"agh"}), PLAIN_GHOST)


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
    # review M6: a DeltaS on a FULL element and a hatDelta[0] on a full element are refused (form 'b' / 'e' only)
    ds_full = PlainEntry("DeltaS1", 1, Role.CT_FINITE.value, {(0, 0): {"phi_phi_f": Fraction(1)}})
    with pytest.raises(InsertabilityError, match="'DeltaS1', key \\(0, 0\\): a hatted coordinate"):
        check_insertable(variant(add_entry(ds_full)), 3)
    with pytest.raises(InsertabilityError, match=r"'hatDelta1', key \(0, 0\).*\['gh_phi_f'\]"):
        check_insertable(variant(set_key("hatDelta1", "0", {"gh_phi_f": "1"})), 3)
    with pytest.raises(ValueError, match="no form 'b'"):
        PlainStore(3, (), {"x": {"class": ["phi", "phi"], "form": "full"}})


def test_plain_store_refusals_by_name_and_stored_identities():
    """Review M4, M5: B* entries are recognised by NAME (an ``E1`` or ``hatDelta1`` without bookkeeping ``B`` is
    refused, so its keys cannot escape the windows; an ``E2`` labelled loop order 1; an auxiliary entry written as a
    vertex); a truncated ``E1`` (the former sharp bound) and an ``E1`` shifted by one power of ``eta`` fail the stored
    C6 identity ``E<L>[n] = -sum_{r-k=n} deltaS<L>_eta``; ``E<L>`` without ``deltaS<L>_eta`` and ``hatDelta<L>``
    without ``Lambda<L>`` are refused."""
    m2 = chain_store("M2@3")
    check_insertable(m2, 3)
    base = m2.to_dict()

    def variant(change) -> PlainStore:
        d = copy.deepcopy(base)
        change(d)
        return PlainStore.from_dict(d)

    def entry(d, name):
        return next(e for e in d["entries"] if e["name"] == name)

    def no_flag(name, key=None, value=None):
        def change(d):
            e = entry(d, name)
            e.pop("bookkeeping")
            if key is not None:
                e["laurent"][key] = value

        return change

    with pytest.raises(InsertabilityError, match="'E1': a B\\* entry has bookkeeping 'B'"):
        check_insertable(variant(no_flag("E1", "1,-1", {"phi_phi_b": "1"})), 3)
    with pytest.raises(InsertabilityError, match="'hatDelta1': a B\\* entry has bookkeeping 'B'"):
        check_insertable(variant(no_flag("hatDelta1", "0", {"gh_phi_b": "1"})), 3)
    with pytest.raises(InsertabilityError, match="'E2': loop order 1, the name says 2"):
        check_insertable(variant(lambda d: entry(d, "E2").update(loop_order=1)), 3)
    with pytest.raises(InsertabilityError, match="'Lambda1': a B\\* entry of this name is an auxiliary"):
        check_insertable(variant(lambda d: entry(d, "Lambda1").pop("vertex")), 3)
    assert entry(base, "E1")["laurent"].get("2,0")  # M2: E1 has eta^1 and eta^2
    with pytest.raises(InsertabilityError, match="'E1', key \\(2, 0\\): .*truncated or shifted"):
        check_insertable(variant(lambda d: entry(d, "E1")["laurent"].pop("2,0")), 3)

    def shift(d):
        lau = entry(d, "E1")["laurent"]
        entry(d, "E1")["laurent"] = {k: v for k, v in (("0", lau.get("1,0", {})), ("1,0", lau.get("2,0", {})))}

    with pytest.raises(InsertabilityError, match="'E1', key \\(0, 0\\): .*truncated or shifted"):
        check_insertable(variant(shift), 3)
    with pytest.raises(InsertabilityError, match="E1 but no deltaS1_eta"):
        check_insertable(
            variant(lambda d: d.update(entries=[e for e in d["entries"] if e["name"] != "deltaS1_eta"])), 3
        )
    with pytest.raises(InsertabilityError, match="hatDelta2 but no Lambda2"):
        check_insertable(variant(lambda d: d.update(entries=[e for e in d["entries"] if e["name"] != "Lambda2"])), 3)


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


def witness_of(*orders: int, clean: bool = True):
    """A C12 result over one clean graph per order (or with a violation)."""
    records = [GraphTagRecord(f"g{o}", 1, ((1, 1),), (), o) for o in orders]
    if not clean:
        records.append(GraphTagRecord("bad", 0, ((1, 1),), (), orders[0]))
    return check_tag_witness(records, raise_on_violation=False)


def test_structural_zero_records():
    """C10 (a') and its use in ``check_insertable``: a class of ``F^0_L`` may be recorded zero by structure only with
    a passing admission check and a clean C12 witness (a :class:`TagWitness` over at least one graph and every order
    up to the record's: review M3, physics F6); a record with either missing or failed, a bare boolean, an empty
    witness, a witness without the record's order, a record on a ghost-number-1 class, and any record once a later
    witness has a violation are refused; a record excuses ``F^0_L`` classes only (never a missing ``F^1_L``)."""
    s = chain_store("GF@3")
    forest, trees_set = chain_sets("GF@3")
    d = s.to_dict()
    d["entries"] = [e for e in d["entries"] if e["name"] not in ("E2", "deltaS2_eta")]
    d["remainder_classes"].pop("E2")
    no_e2 = PlainStore.from_dict(d)
    with pytest.raises(InsertabilityError, match="no E2"):
        check_insertable(no_e2, 3)
    with pytest.raises(ClassCoverageError, match=r"F\^0_2"):
        check_class_coverage(no_e2, forest, trees_set)
    w12 = witness_of(1, 2)
    good = StructuralZero(2, (PLAIN_CLASSES[0],), admission=True, witness=w12)
    assert good.valid and StructuralZero.from_dict(json.loads(json.dumps(good.to_dict()))) == good
    check_insertable(no_e2, 3, structural=[good], witness=witness_of(1, 2, 3))
    check_class_coverage(no_e2, forest, trees_set, structural=[good])
    for bad, why in (
        (StructuralZero(2, (PLAIN_CLASSES[0],), admission=True, witness=True), "no C12 witness"),
        (StructuralZero(2, (PLAIN_CLASSES[0],), admission=True, witness=None), "no C12 witness"),
        (StructuralZero(2, (PLAIN_CLASSES[0],), admission=None, witness=w12), "admission check did not pass"),
        (StructuralZero(2, (PLAIN_CLASSES[0],), True, witness_of(1, 2, clean=False)), "has violations"),
        (StructuralZero(2, (PLAIN_CLASSES[0],), True, check_tag_witness([])), "checked no graph"),
        (StructuralZero(2, (PLAIN_CLASSES[0],), True, witness_of(1)), r"no graph of the orders \[2\]"),
        (StructuralZero(2, (PLAIN_CLASSES[1],), True, w12), "ghost number 1, not 0"),
        (StructuralZero(2, (), True, w12), "names no class"),
    ):
        assert bad.valid is (why == "ghost number 1, not 0")
        with pytest.raises(InsertabilityError, match=f"C12.*{why}"):
            check_insertable(no_e2, 3, structural=[bad])
        with pytest.raises(ClassCoverageError, match=f"{why}.*C10 \\(a'\\)"):
            check_class_coverage(no_e2, forest, trees_set, structural=[bad])
    # a later C12 failure withdraws the record
    later = witness_of(1, 2, 3, clean=False)
    with pytest.raises(InsertabilityError, match="withdrawn"):
        check_insertable(no_e2, 3, structural=[good], witness=later)
    with pytest.raises(ClassCoverageError, match="withdrawn"):
        check_class_coverage(no_e2, forest, trees_set, structural=[good], witness=later)
    # a record of other classes does not cover the missing one
    other = StructuralZero(2, (("phi", "psi"),), admission=True, witness=w12)
    with pytest.raises(ClassCoverageError, match=r"F\^0_2"):
        check_class_coverage(no_e2, forest, trees_set, structural=[other])
    # never a ghost-number-1 class: a missing F^1 class is refused although a valid record stands for order 2
    d = s.to_dict()
    d["remainder_classes"]["hatDelta2"] = []
    no_f1 = PlainStore.from_dict(d)
    with pytest.raises(ClassCoverageError, match=r"F\^1 \(forest\)_2"):
        check_class_coverage(no_f1, forest, trees_set, structural=[good])
    # also when the record names that ghost-number-1 class and the store does not know the ghost numbers
    d.pop("ghost_numbers")
    blind = PlainStore.from_dict(d)
    named = StructuralZero(2, (PLAIN_CLASSES[0], PLAIN_CLASSES[1]), admission=True, witness=w12)
    with pytest.raises(ClassCoverageError, match=r"F\^1 \(forest\)_2"):
        check_class_coverage(blind, forest, trees_set, structural=[named])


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
    # review m3: malformed keys are refused; the records and the witness round-trip through JSON
    for key in ([-1, 1], [0, 0]):
        with pytest.raises(ValueError, match="r >= 0 and k >= 1"):
            check_tag_witness([{"graph": "x", "ghost_number": 0, "keys": [key]}])
    with pytest.raises(ValueError, match="r >= 0 and k >= 1"):
        ChildTagRecord("c", True, ((-1, 2),))
    for rec in bad:
        assert GraphTagRecord.from_dict(json.loads(json.dumps(rec.to_dict()))) == rec
    ordered = check_tag_witness([GraphTagRecord("a", 1, (), (), 2), GraphTagRecord("b", 0, ((0, 1),), (), 1)])
    assert ordered.orders == (1, 2) and TagWitness.from_dict(json.loads(json.dumps(ordered.to_dict()))) == ordered


def _two_point(model, a: str, b: str, head, k: int = 1) -> LocalFunctional:
    mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    return LocalFunctional.integrate(
        Density.monomial(model.fields, k * head(mu, nu), Occurrence(a, (), (mu,)), Occurrence(b, (), (nu,)))
    )


@pytest.fixture(scope="module")
def toy():
    model = toy_model()
    return model, BRST(model)


def test_p8_fixtures_are_current():
    """Review M9: the plain-data fixtures for the Rust port (``tests/data/remainders_p8``, README there) are what the
    code produces now: every file regenerated in memory equals the committed bytes, and ``MANIFEST.json`` names their
    sha256. Regenerate with the command in ``MANIFEST.json`` after a change of an expected value."""
    import hashlib
    import importlib.util

    here = DATA / "remainders_p8"
    spec = importlib.util.spec_from_file_location("remainders_p8_export", here / "export_p8.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    manifest = json.loads((here / "MANIFEST.json").read_text())["provenance"]
    for name, text in mod.build().items():
        assert (here / f"{name}.json").read_text() == text, name
        assert hashlib.sha256(text.encode()).hexdigest() == manifest["outputs_sha256"][f"{name}.json"], name


def test_hatted_detector_projects(toy):
    """C12 (ii) with the coordinator's confirmed reading (FACTS 2026-12-01 15:02 UTC; review F1/M2): a full BOSONIC
    object is not split, so an in-place child pole ``(k^2 - kbar^2) gbar`` written "full minus barred" is NOT flagged
    (it is legitimate) and its C12 is clean; an explicit hatted head is flagged; a barred pole is not. The full
    projection (:func:`hatted_part`, used for ``DeltaS``) still sees the rest-space part."""
    model, _ = toy
    H = tn.HEADS
    full_minus_barred = LocalFunctional.integrate(
        _two_point(model, "F", "F", H["g"]) - _two_point(model, "F", "F", H["gbar"])
    )
    assert not has_hatted_object(model, full_minus_barred)
    assert c12_hatted_part(model, full_minus_barred).is_zero()
    assert has_hatted_object(model, _two_point(model, "F", "F", H["ghat"]))
    assert not has_hatted_object(model, _two_point(model, "F", "F", H["gbar"]))
    assert is_zero(
        model, LocalFunctional.integrate(hatted_part(model, full_minus_barred) - _two_point(model, "F", "F", H["ghat"]))
    )
    rec = child_tag_record(model, "c", True, {(0, 1): full_minus_barred, (1, 1): LocalFunctional(model.fields)})
    assert rec.keys == ((0, 1),) and not rec.hatted
    assert check_tag_witness([GraphTagRecord("G", 0, ((0, 1),), (rec,), 2)]).clean
    explicit = child_tag_record(model, "h", True, {(0, 1): _two_point(model, "F", "F", H["ghat"])})
    with pytest.raises(TagWitnessError, match="ordinary child h: a hatted object"):
        check_tag_witness([GraphTagRecord("G", 0, ((0, 1),), (explicit,))])


def test_hatted_detector_on_chiral_qed(qed):
    """The C12 (ii) detector on chiral QED: ``(k^2 - kbar^2) gbar`` on ``(X, X)`` (an evanescent photon
    self-energy pole) is not flagged and a ghost-number-0 parent with it is clean; a Dirac child on ``W`` written with a
    FULL gamma (positive control), with ``gammahat``, or "full minus barred" (``gamma - gammabar``) is flagged and
    fails C12; a barred gamma is not."""
    model = qed[0]
    H = tn.HEADS
    mu, nu, a, b = (tn.fresh(tn.LORENTZ) for _ in range(4))
    photon = LocalFunctional.integrate(
        Density.monomial(
            model.fields,
            (H["g"](a, b) - H["gbar"](a, b)) * H["gbar"](mu, nu),
            Occurrence("X", (mu,), (a,)),
            Occurrence("X", (nu,), (b,)),
        )
    )
    assert not photon.is_zero() and not has_hatted_object(model, photon)
    assert not is_zero(model, hatted_part(model, photon))  # the full projection would have flagged it
    rec = child_tag_record(model, "photon", True, {(0, 1): photon})
    assert check_tag_witness([GraphTagRecord("G", 0, ((0, 1), (0, 2)), (rec,), 2)]).clean
    s, t, rho = tn.fresh(tn.SPINOR), tn.fresh(tn.SPINOR), tn.fresh(tn.LORENTZ)

    def dirac(head) -> LocalFunctional:
        return LocalFunctional.integrate(
            Density.monomial(
                model.fields, head(rho, s, t), Occurrence("Pbar", (s,)), Occurrence("X", (rho,)), Occurrence("P", (t,))
            )
        )

    flagged = {
        "gamma": dirac(H["gamma"]),
        "gammahat": dirac(H["gammahat"]),
        "gamma - gammabar": LocalFunctional.integrate(dirac(H["gamma"]) - dirac(H["gammabar"])),
    }
    for name, f in flagged.items():
        assert has_hatted_object(model, f), name
        child = child_tag_record(model, "vertex", True, {(0, 1): f})
        with pytest.raises(TagWitnessError, match="ordinary child vertex: a hatted object"):
            check_tag_witness([GraphTagRecord("G", 0, ((0, 1),), (child,))])
    assert not has_hatted_object(model, dirac(H["gammabar"]))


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
            res.tree_upto = T - L  # the reference's tree side is complete to eps^(T - L)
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
    check_insertable(store, T, model=model)  # with the stored C6 identity E<L> = -sum deltaS<L>_eta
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
        return OrderResult(
            2, None, None, target=3, model=model, brst=brst, ghost0=ghost0, ghost1=ghost1, tree=tree, tree_upto=1
        )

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
    res = OrderResult(3, None, None, target=4, model=model, brst=brst, ghost0=fits0, ghost1=fits1, tree={}, tree_upto=1)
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


def test_direct_fit_check_covers_every_channel(toy):
    """Review m4: C6's comparison of the direct diagonal fit with the sum of the per-key fits runs on every channel:
    a ``zeta3`` part of the direct fit that the per-key fits do not have is refused; the consistent data pass."""
    model, brst = toy
    q0 = _two_point(model, "F", "F", tn.HEADS["gbar"])
    zero = LocalFunctional(model.fields)

    def result(direct_z):
        fits = KeyFits(
            0,
            3,
            {(1, 1): q0},
            (FCLASS[0],),
            {"zeta3": {(1, 1): q0}},
            diagonal={0: q0, 1: zero},
            diagonal_transcendental={"zeta3": {0: direct_z}},
        )
        return OrderResult(3, None, None, target=4, model=model, brst=brst, ghost0=fits)

    order_entries(result(q0))
    with pytest.raises(RemainderIdentityError, match="key \\(0, 0\\), channel 'zeta3'.*direct fit"):
        order_entries(result(zero))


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


def test_tree_depth_is_checked(toy):
    """Physics review F2: the depth of the tree side is a check, not a convention. ``tree_series`` records ``upto``;
    ``order_entries`` refuses a tree side of unknown depth and one shallower than ``T - l`` (naming the entry and the
    missing powers), so ``hatDelta*[n >= 1]`` can never silently lose its ``eps^n`` tree part; the plain layer refuses
    a declared depth below ``T - l``."""
    model, brst = toy
    res = chain_results(model, brst, "GFsq@3")[0]  # order 1, target 3: the tree is needed to eps^2
    assert res.tree.get(1) is not None  # GFsq has a tree part at eps^1
    order_entries(res)
    res.tree_upto = None
    with pytest.raises(ValueError, match="depth of the tree side is not recorded"):
        order_entries(res)
    res.tree_upto = 1
    with pytest.raises(ValueError, match=r"hatDelta1: the tree side was expanded to eps\^1 only.*missing n = \[2\]"):
        order_entries(res)
    series = tree_series(1, OrderStore(model.fields, target=3), brst, singular={}, upto=0)
    assert series.upto == 0 and isinstance(series, dict)
    res.tree, res.tree_upto = series, None
    with pytest.raises(ValueError, match=r"expanded to eps\^0 only.*missing n = \[1, 2\]"):
        order_entries(res)
    with pytest.raises(ValueError, match="expanded to eps\\^0 only"):
        ghost1_remainders({}, {}, order=1, target=2, tree_upto=0)
    ghost1_remainders({}, {}, order=1, target=2, tree_upto=1)


def test_tree_part_at_the_deepest_key_is_checked():
    """C10 (b) at ``n = T - L`` (review mutant 'skip the deepest key'): a wrong tree coefficient at ``eps^(T-L)`` is
    refused, for ``L = 1`` (``n = 2``) and ``L = 2`` (``n = 1``) of GF@3."""
    s = chain_store("GF@3")
    forest, trees_set = chain_sets("GF@3")
    for L, n in ((1, 2), (2, 1)):
        trees = chain_trees("GF@3")
        trees[L][n] = COORDINATES.add(trees[L].get(n, {}), {"gh_phi_b": Fraction(1, 5)})
        with pytest.raises(ClassCoverageError, match=rf"order {L}, class \('gh', 'phi'\), key \({n}, 0\)"):
            check_class_coverage(s, forest, trees_set, trees=trees)
    trees = chain_trees("GF@3")
    trees[1][0] = {"unknown_element": Fraction(1)}
    with pytest.raises(ClassCoverageError, match="does not have"):
        check_class_coverage(s, forest, trees_set, trees=trees)


def test_prefix_refuses_an_uncertified_old_key():
    """Review m1: ``check_prefix`` refuses an old store with a key outside its window, also when the new store carries
    the same key (the docstring's promise)."""
    s3, s4 = chain_store("GF@3"), chain_store("GF@4")
    d3, d4 = s3.to_dict(), s4.to_dict()
    for d in (d3, d4):
        for e in d["entries"]:
            if e["name"] == "Lambda1":
                e["laurent"]["4,-1"] = {"gh_phi_e": "1"}
    with pytest.raises(InsertabilityError, match=r"C11: the old store \(target 3\).*'Lambda1'"):
        check_prefix(PlainStore.from_dict(d3), PlainStore.from_dict(d4))
    # a one-loop store (target 1) holds the eq:m-LP hatDelta1 at its own target: a prefix of a target-2 store
    one = PlainStore(1, (PlainEntry("hatDelta1", 1, "breaking", {(0, 0): {"gh_phi_e": 1}}, "B"),), PLAIN_BASIS)
    two = PlainStore(2, (PlainEntry("hatDelta1", 1, "breaking", {(0, 0): {"gh_phi_e": 1}}, "B"),), PLAIN_BASIS)
    check_prefix(one, two)


def test_class_sums_round_trip():
    """Review M8 (C7 data): ``ClassSums`` keeps ``residues`` and ``insertions`` through JSON."""
    rec = CHAIN["families"]["GF@3"]["classes"][2]
    keys = class_keys(rec)
    cs = ClassSums(
        ("phi", "phi"),
        0,
        2,
        keys,
        {2: keys},
        {(("phi", "phi"), 1, 0, 1): {0: {"x": Fraction(1, 3)}}},
        {(1, ("phi", "phi")): {(1, 1): {"x": Fraction(-2)}}},
    )
    back = ClassSums.from_dict(json.loads(json.dumps(cs.to_dict())))
    assert back == cs


def test_fit_keys_records_only_the_stated_classes(qed2):
    """Review M1: ``fit_keys`` never records the fit universe as computed. Without ``classes`` and without a provider
    that declares ``computed_classes`` nothing is recorded, so C10 (a) refuses the forest classes; with the
    declaration only the declared classes are recorded (intersected with ``classes`` when both are given). The
    window is empty here (``T = l``), so no fit runs."""
    from hepkit_renorm.matching import KeyData

    ctx = qed2
    data = KeyData(2, {})
    assert fit_keys(ctx, data, ghost_number=0, target=2, diagonal=False).classes == ()
    data.computed_classes = [("X", "X")]
    assert fit_keys(ctx, data, ghost_number=0, target=2, diagonal=False).classes == (("X", "X"),)
    got = fit_keys(ctx, data, ghost_number=0, target=2, diagonal=False, classes=[("X", "X"), ("P", "Pbar")])
    assert got.classes == (("X", "X"),)
    # recorded as computed on (X, X) only: C10 (a) refuses the forest class (P, Pbar)
    model = ctx.model
    store = OrderStore(model.fields, target=3)
    zero = LocalFunctional(model.fields)
    store.add(StoreEntry("E1", 1, Role.CT_FINITE, {(0, 0): zero}, "", "B"))
    store.add(StoreEntry("hatDelta1", 1, Role.BREAKING, {(0, 0): zero}, "", "B"))
    store.record_classes("E1", got.classes)
    store.record_classes("hatDelta1", [])
    forest = {1: {0: [("X", "X"), ("P", "Pbar")], 1: []}}
    with pytest.raises(ClassCoverageError, match=r"of F\^0_1 \(forest\) has no computed E1|F\^0_1"):
        check_class_coverage(store, forest, {1: []})


def test_singular_readout_and_explicit_d(toy):
    """Physics review F4, F5: the written ``deltaS<l>`` (the matched ``C_j``) must equal ``-pole(j)`` of the per-key
    fits on their classes (a sign flip is refused); an explicit ``d`` in a per-key fit is refused before the
    projection; ``D_0`` written with a FULL metric (``g - gbar`` after the tree's ``-gbar``: its hatted part is not
    syntactically hatted) is stored with hatted heads only (the projection of ``hatDelta*[0]``, mutation 4c)."""
    from types import SimpleNamespace

    model, brst = toy
    H = tn.HEADS
    q0 = _two_point(model, "F", "F", H["gbar"])
    q0b = _two_point(model, "F", "F", H["ghat"])
    keys = {(0, 1): q0, (0, 2): q0b, (1, 1): q0}

    def neg(f):
        return LocalFunctional.integrate(f.scale(-1))

    def singular(c1, c2):
        def fit(c):
            return SimpleNamespace(functional=lambda m=RATIONAL, c=c: c, transcendental={})

        return SimpleNamespace(context=SimpleNamespace(model=model, brst=brst), poles={1: fit(c1), 2: fit(c2)})

    def result(sing):
        return OrderResult(2, sing, None, target=3, model=model, brst=brst, ghost0=KeyFits(0, 2, keys, (FCLASS[0],)))

    by = {e.name: e for e in order_entries(result(singular(neg(q0), neg(q0b))))}
    assert set(by) == {"E2", "deltaS2_eta"}
    with pytest.raises(RemainderIdentityError, match=r"deltaS2: eps\^-1, channel '1'.*differs from -pole\(1\)"):
        order_entries(result(singular(q0, neg(q0b))))
    with_d = LocalFunctional.integrate(q0.scale(tn.d - 4))
    with pytest.raises(RemainderIdentityError, match="E2: key \\(1, 1\\).*explicit dimension d"):
        order_entries(
            OrderResult(
                2, None, None, target=3, model=model, brst=brst, ghost0=KeyFits(0, 2, {(1, 1): with_d}, (FCLASS[0],))
            )
        )
    # D_0 = (g - gbar) on (gh_X, F): stored as ghat
    full = _two_point(model, "gh_X", "F", H["g"])
    bar = _two_point(model, "gh_X", "F", H["gbar"])
    res = OrderResult(
        2,
        None,
        None,
        target=3,
        model=model,
        brst=brst,
        ghost1=KeyFits(1, 2, {(1, 1): full}, (FCLASS[1],)),
        tree={0: neg(bar)},
        tree_upto=1,
    )
    hat = {e.name: e for e in order_entries(res)}["hatDelta2"]
    stored = hat.coefficient(0, 0)
    assert "ghat" in str(stored.expr) and not any(h in str(stored.expr) for h in ("gbar", "g("))
    assert same(model, unit(hat, (0, 0)), _two_point(model, "gh_X", "F", H["ghat"]))
    check_eta_evanescent(hat)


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
    res = OrderResult(
        2, None, None, target=3, model=model, brst=ctx.brst, ghost0=fits0, ghost1=fits1, tree={}, tree_upto=1
    )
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


# ---------------------------------------------------------------------------------------------- C10 (c): where the ghost equation is tested
# The writer's antighost vertices of the remainders (GB 2.2, request R5; derivation in S/writer_agh_report.md section 0):
# non-abelian toy of ``test_bases`` (SU(2) x U(1), without its scalar mass term); synthetic remainders on the ``src_X`` classes, since no stored B*
# class of chiral QED or of the order loop's toy has a source leg and the SM's order-1 ones are zero (GB 2.2).
AGH_SRC = ("gh_X_gh_X_src_X_e1", "gh_X_gh_Y_src_X_e1", "gh_X_gh_Y_src_X_e2", "X_gh_X_gh_X_src_X_e1")  # hatted
AGH_BAR = ("gh_X_gh_X_src_X_b1", "gh_X_gh_Y_src_X_b2")  # barred (an eta^1 coordinate)


@pytest.fixture(scope="module")
def agh_toy():
    from test_bases import TOY

    # the toy without its scalar mass term: format version 2 needs a squared-mass parameter (the toy's is 2 mphi)
    spec = {k: v for k, v in copy.deepcopy(TOY).items() if k not in ("potential", "parameters")}
    model = model_from_dict(spec)
    brst = BRST(model)
    ctx = OrderContext(model, brst=brst)
    return (
        model,
        brst,
        {1: {e.name: e for e in ctx.all_order(1).elements}, 0: {e.name: e for e in ctx.all_order(0).elements}},
    )


def _agh_stored(model, elements, names, coefficients=None) -> LocalFunctional:
    """``sum c_k Q_k`` over the named all-order elements, stored as :func:`order_entries` stores a B* entry (antighost
    classes checked to be the source-shift image, then dropped)."""
    from hepkit_renorm.orders import _stored

    coefficients = coefficients or [1] * len(names)
    total = LocalFunctional(model.fields)
    for name, c in zip(names, coefficients):
        c = Fraction(c)
        total = LocalFunctional.integrate(
            total + elements[name].functional.scale(Expression.num(c.numerator) / c.denominator)
        )
    return _stored(model, total)


def _agh_store(model, brst, hat: dict, e1: dict | None = None, target: int = 2) -> OrderStore:
    """The toy's tree store at ``target`` with ``hatDelta1`` = ``hat`` (``{key: functional in package units}``) and
    ``E1`` = ``e1`` (a computed zero by default), both in loop-factor units as the order loop stores them."""
    store = tree_store(model, brst)
    store.target = target
    zero = LocalFunctional(model.fields)
    store.add(StoreEntry("hatDelta1", 1, Role.BREAKING, {k: _scaled_lf(v) for k, v in hat.items()}, "", "B"))
    store.add(
        StoreEntry("E1", 1, Role.CT_FINITE, {k: _scaled_lf(v) for k, v in (e1 or {(0, 0): zero}).items()}, "", "B")
    )
    return store


def _scaled_lf(f: LocalFunctional) -> LocalFunctional:
    return LocalFunctional.integrate(f.scale(loop_factor(1)))


def _agh_insertion(model, store, parameters: bool = False):
    from hepkit_renorm.output import WriterOptions, insertion_model

    return insertion_model(
        model, store, WriterOptions(schema="v2", substitutions={}, coefficient_parameters=parameters)
    )


def _ext(written) -> dict:
    """The writer's extension block (format version 2: ``extensions.hepkit_renorm``; version 1: ``hepkit_renorm``)."""
    d = written.data
    return d.get("extensions", {}).get("hepkit_renorm") or d["hepkit_renorm"]


def _rules(written, entry: str, antighost: bool | None = None) -> list[dict]:
    """The written rules of ``entry`` (only those with / without an antighost leg when ``antighost`` is given)."""
    vertices = written.reverse_map.vertices
    out = []
    for v in written.data["vertex_rules"]:
        rec = vertices[v["name"]]
        if rec.entry != entry:
            continue
        if antighost is not None and antighost != any(f.startswith("agh_") for f in rec.fields):
            continue
        out.append(v)
    return out


def _structures(written, rules: list[dict]) -> list[str]:
    lor = {x["name"]: x for x in written.data["lorentz_structures"]}
    out = []
    for v in rules:
        for name in v["lorentz_structures"]:
            x = lor[name]
            out.append(x.get("v2_overrides", {}).get("structure", x["structure"]))
    return out


def _agh_written_without_shift(monkeypatch, model, store, parameters: bool):
    """The insertion model with the writer's source shift switched off (the writer of ``8ccbbba9d`` in this
    respect): the reference of the byte-identity test and the negative control of the others."""
    from hepkit_renorm import output

    with monkeypatch.context() as m:
        m.setattr(output._Writer, "with_antighost_images", lambda self, e: e)
        return _agh_insertion(model, store, parameters)


def test_writer_carries_the_agh_vertices_of_stored_source_classes(agh_toy, monkeypatch):
    """Review M7 / request R5 (formerly a strict xfail): a ``hatDelta1`` on ``src_X`` classes stored as
    :func:`order_entries` stores it (antighost classes checked, then dropped) gets its ``agh_X`` vertices in the
    insertion model, and they are exactly the rules of the same entry stored with its antighost classes (control:
    the writer does not shift twice). The block ``antighost_images`` records the source classes and their images;
    without the shift there is no ``agh`` vertex (the gap the xfail named). An entry whose antighost class is not
    the image of its source classes is refused."""
    model, brst, els = agh_toy
    names = ("gh_X_gh_X_src_X_b1", "gh_X_gh_X_src_X_e1", "gh_X_gh_Y_src_X_b1", "gh_X_gh_Y_src_X_b2")
    full = LocalFunctional(model.fields)
    for n in names:
        full = LocalFunctional.integrate(full + els[1][n].functional)
    assert any("agh_X" in c for c in full.leg_classes())
    kept = _agh_stored(model, els[1], names)
    assert not any("agh_X" in c for c in kept.leg_classes())

    w_kept = _agh_insertion(model, _agh_store(model, brst, {(0, 0): kept}))
    w_full = _agh_insertion(model, _agh_store(model, brst, {(0, 0): full}))
    agh = _rules(w_kept, "hatDelta1", True)
    assert {tuple(w_kept.reverse_map.vertices[v["name"]].fields) for v in agh} == {
        ("gh_X", "gh_X", "agh_X"),
        ("gh_X", "agh_X", "gh_Y"),
    }
    assert len(agh) == 6  # three components of each class
    # the same rules, couplings and structures as the entry stored with its antighost classes
    assert json.dumps(w_kept.data["vertex_rules"]) == json.dumps(w_full.data["vertex_rules"])
    assert w_kept.data["couplings"] == w_full.data["couplings"]
    assert w_kept.data["lorentz_structures"] == w_full.data["lorentz_structures"]
    images = _ext(w_kept)["insertion_model"]["antighost_images"]
    assert images == {
        "hatDelta1": {
            "0": [
                {"source_class": ["gh_X", "gh_X", "src_X"], "antighost_classes": [["gh_X", "gh_X", "agh_X"]]},
                {"source_class": ["gh_X", "gh_Y", "src_X"], "antighost_classes": [["gh_X", "agh_X", "gh_Y"]]},
            ]
        }
    }
    # the gap: without the shift the stored entry has no agh vertex
    assert (
        _rules(
            _agh_written_without_shift(monkeypatch, model, _agh_store(model, brst, {(0, 0): kept}), False),
            "hatDelta1",
            True,
        )
        == []
    )
    # an antighost part that is not the image (here: twice the image) is refused, never shifted twice
    twice = LocalFunctional.integrate(full + (full - kept))
    with pytest.raises(
        WriterError, match=r"hatDelta1, key \(0, 0\): the class \('gh_X', 'gh_X', 'agh_X'\).*not the src_A"
    ):
        _agh_insertion(model, _agh_store(model, brst, {(0, 0): twice}))


_INDEX = re.compile(r"(?:dummy|idx)\(\d+(?:,\d+)?\)")


def _unhatted_indices(structure: str, wrapper: str) -> list[str]:
    """Lorentz indices of a version-2 structure that are not wrapped by ``wrapper(...)``."""
    return [m.group(0) for m in _INDEX.finditer(structure) if not structure[: m.start()].endswith(f"{wrapper}(")]


@pytest.mark.parametrize("parameters", [False, True], ids=["direct", "parameter_form"])
def test_written_agh_vertices_are_hatted_never_full(agh_toy, parameters):
    """The form test (FACTS 11:21, 14:58): the ``agh`` rules of a hatted ``eta^0`` coordinate carry a hatted object on
    every Lorentz index (no full metric, no full momentum, no "full minus barred" pair: every index of every
    version-2 structure is ``Hat(...)``); with a barred ``eta^1`` coordinate added, every structure is purely hatted
    or purely barred and both occur (``(src_A + d agh)_W``: the momentum takes the continuation of the source's
    index; nothing full appears). Both forms of the writer."""
    model, brst, els = agh_toy
    hat = _agh_stored(model, els[1], AGH_SRC, [1, 2, -3, 5])
    bar = _agh_stored(model, els[1], AGH_BAR, [7, -1])
    w = _agh_insertion(model, _agh_store(model, brst, {(0, 0): hat}), parameters)
    agh = _rules(w, "hatDelta1", True)
    assert len(agh) >= 6
    for s in _structures(w, agh):
        assert "Bar(" not in s and _unhatted_indices(s, "Hat") == [], s
    w = _agh_insertion(model, _agh_store(model, brst, {(0, 0): hat, (1, 0): bar}), parameters)
    assert set(_ext(w)["insertion_model"]["antighost_images"]["hatDelta1"]) == {"0", "1,0"}
    kinds = set()
    for s in _structures(w, _rules(w, "hatDelta1", True)):
        hatted, barred = _unhatted_indices(s, "Hat") == [], _unhatted_indices(s, "Bar") == []
        assert hatted or barred, s  # no full index, never full minus barred in one structure
        kinds.add("hat" if hatted else "bar")
    assert kinds == {"hat", "bar"}


def test_one_written_agh_vertex_against_the_hand_derivation(agh_toy):
    """The value test (report section 0, worked example): ``hatDelta1[(0,0)] = (3/5) Q`` with ``Q =
    gh_X_gh_Y_src_X_e1 = tr(T^a T^b) ghat_{mu nu} gh_X^b gh_Y d^nu rho^mu_a`` (+ its image). By hand: the ``src`` rule
    of ``(gh_X, gh_Y, src_X)`` is ``(3/5) (1/(32 pi^2)) phat_3^mu`` and the ``agh`` rule of ``(gh_X, agh_X, gh_Y)`` is
    ``(3/5) i/(32 pi^2) phat_2 . phat_2`` (``-i p`` on the source's index, one exchange of odd legs), coupling by the
    inserted-coupling rule ``i (16 pi^2)^-1 x v``, operator ``hatDelta1``, loop order 1, key ``(0, 0)``, absolutely."""
    from test_output import ufo_expression

    model, brst, els = agh_toy
    stored = _agh_stored(model, els[1], ("gh_X_gh_Y_src_X_e1",), [Fraction(3, 5)])
    w = _agh_insertion(model, _agh_store(model, brst, {(0, 0): stored}))
    lor = {x["name"]: x for x in w.data["lorentz_structures"]}
    cps = {x["name"]: x for x in w.data["couplings"]}
    pi = S("pi")
    found = {}
    for v in _rules(w, "hatDelta1"):
        rec = w.reverse_map.vertices[v["name"]]
        assert rec.loop_order == 1 and v["operator"] == "hatDelta1" and v["role"] == "breaking"
        ((gc,),) = v["couplings"]
        (ls,) = v["lorentz_structures"]
        coupling = ufo_expression(cps[gc]["expression"]).replace(pi, Expression.num(1))
        structure = lor[ls].get("v2_overrides", lor[ls])["structure"]
        found[tuple(v["particles"])] = (coupling.expand(), sorted(structure.split("*")))  # a product: its factors
    hk_i = S("hkI")
    for a in (1, 2, 3):
        src = found[(f"gh_X{a}", "gh_Y", f"src_X{a}")]
        agh = found[(f"gh_X{a}", f"gh_X{a}~", "gh_Y")]
        assert src == (Expression.num(3) / 160, sorted(["Metric(Hat(dummy(1)),Hat(idx(1,3)))", "P(Hat(dummy(1)),3)"]))
        assert agh == (
            Expression.num(3) / 160 * hk_i,
            sorted(["Metric(Hat(dummy(1)),Hat(dummy(2)))", "P(Hat(dummy(1)),2)", "P(Hat(dummy(2)),2)"]),
        )
    assert len(found) == 6


@pytest.mark.parametrize("parameters", [False, True], ids=["direct", "parameter_form"])
def test_the_antighost_equation_holds_for_the_written_remainders(agh_toy, parameters, monkeypatch):
    """GB 2.2 / report section 0 item 5: the remainders the insertion model writes (``hatDelta1`` at two keys with
    hatted and barred coordinates, ``E1`` on a ghost-0 ``src_X`` class) satisfy ``dS/d agh + d_mu dS/d src^mu = 0``
    for both factors (:meth:`BRST.ghost_equation`, functional derivatives: independent of the shift), agree with the
    store on every class without an antighost leg, and every written rule (``agh`` rules included), read back from its
    strings, is ``i V`` of that functional at its components. Negative controls: the image with the opposite sign
    violates the equation; without the shift the direct form has no antighost rule at all and the parameter form
    refuses the entry (its basis elements carry the image, so the stored coordinates do not reproduce it)."""
    from test_output_orders import keyed_vertex_check, parameters_of
    from written_model_support import file_parameters

    from hepkit_renorm.fingerprint import is_zero as fp_zero

    model, brst, els = agh_toy
    hat = _agh_stored(model, els[1], AGH_SRC, [1, 2, -3, 5])
    bar = _agh_stored(model, els[1], AGH_BAR, [7, -1])
    g0 = [n for n in els[0] if "src_X" in n and n.startswith("X_gh_X_src_X")][:2]
    assert g0
    e1 = _agh_stored(model, els[0], tuple(g0), [2, -1])
    store = _agh_store(model, brst, {(0, 0): hat, (1, 0): bar}, {(0, 0): e1})
    w = _agh_insertion(model, store, parameters)
    assert set(w.written) == {"hatDelta1", "E1"}
    assert set(_ext(w)["insertion_model"]["antighost_images"]) == {"hatDelta1", "E1"}
    pi = Expression.PI

    def zero(f: LocalFunctional) -> bool:
        return f.is_zero() or fp_zero(model, LocalFunctional(f.fields, f.expr.replace(pi, Expression.num(7))))

    from hepkit_renorm.classes import EXCLUDED_KINDS

    for name in ("hatDelta1", "E1"):
        for key, f in w.written[name].laurent.items():
            stored = store.entry(name).coefficient(key)
            plain = LocalFunctional.integrate(
                Density.from_monomials(
                    f.fields,
                    [m for m in f.monomials() if not any(model.fields[x].kind in EXCLUDED_KINDS for x in m.fields())],
                )
            )
            assert zero(LocalFunctional.integrate(plain - stored)), (name, key)
            assert any("agh_X" in c for c in f.leg_classes()), (name, key)
            for factor in ("X", "Y"):
                assert brst.ghost_equation(f, factor).simplify(model.simplifier()).is_zero(), (name, key, factor)
            # negative control: the image with the opposite sign breaks the equation of the non-abelian factor
            flipped = LocalFunctional.integrate(stored - (f - stored))
            assert not brst.ghost_equation(flipped, "X").simplify(model.simplifier()).is_zero(), (name, key)
    # every written rule of the two remainders (agh rules included) against i V of the written functionals, key by
    # key and component by component (a component without a rule must vanish)
    shown = OrderStore(model.fields)
    for e in w.written.values():
        shown.add(e)
    params = parameters_of(model, w) if parameters else file_parameters(model, w.data, w.reverse_map)
    counts, failures = keyed_vertex_check(model, shown, w, params)
    assert failures == [] and counts["nonzero"] > 0, failures[:5]
    if parameters:  # without the shift the parameter form refuses (the basis elements carry the image)
        with pytest.raises(WriterError, match="do not reproduce the coefficient"):
            _agh_written_without_shift(monkeypatch, model, store, parameters)
    else:  # without the shift the direct form drops the agh rules silently (the gap of R5)
        off = _agh_written_without_shift(monkeypatch, model, store, parameters)
        assert _rules(off, "hatDelta1", True) == [] and _rules(off, "E1", True) == []


@pytest.mark.parametrize("parameters", [False, True], ids=["direct", "parameter_form"])
def test_a_model_without_source_remainders_is_written_as_before(agh_toy, parameters, monkeypatch):
    """Byte identity: remainders without a ``src_A`` class (toy: ``hatDelta1`` on ``(X, gh_X, P, Pbar)``-type and
    other non-source classes, ``E1`` zero) are written byte for byte as by the writer without the shift (the writer
    of ``8ccbbba9d`` in this respect; S/writer_agh_report.md compares the order loop's outputs with ``8ccbbba9d``
    itself), the entries are passed through untouched and no ``antighost_images`` block is written."""
    model, brst, els = agh_toy
    plain = [n for n, e in els[1].items() if not any("src_" in x for c in e.classes for x in c)][:3]
    assert len(plain) == 3
    stored = _agh_stored(model, els[1], tuple(plain), [1, -2, 3])
    store = _agh_store(model, brst, {(0, 0): stored})
    new = _agh_insertion(model, store, parameters)
    old = _agh_written_without_shift(monkeypatch, model, store, parameters)
    assert new.written == {}
    assert "antighost_images" not in _ext(new)["insertion_model"]
    assert new.json_string() == old.json_string()


def test_a_source_class_whose_image_vanishes_is_recorded_as_a_computed_zero(agh_toy):
    """ "Zeros recorded as computed" (package text): ``F = int rho_Y^mu d^nu (d_mu c d_nu c)`` (``c = gh_Y``; the
    bracket is antisymmetric in ``mu, nu``) has a non-zero ``src_Y`` rule, but its image ``int (d^mu agh_Y) d^nu (...)``
    vanishes by integration by parts: no ``agh_Y`` rule is written and the class is recorded with an empty image
    list (direct form; the operator lies outside the all-order basis, so the parameter form does not apply)."""
    model, brst, _ = agh_toy
    mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    f = LocalFunctional.integrate(
        Density.monomial(
            model.fields, 1, Occurrence("src_Y", (mu,)), Occurrence("gh_Y", (), (nu, mu)), Occurrence("gh_Y", (), (nu,))
        )
        + Density.monomial(
            model.fields, 1, Occurrence("src_Y", (mu,)), Occurrence("gh_Y", (), (mu,)), Occurrence("gh_Y", (), (nu, nu))
        )
    )
    w = _agh_insertion(model, _agh_store(model, brst, {(0, 0): f}))
    assert _ext(w)["insertion_model"]["antighost_images"] == {
        "hatDelta1": {"0": [{"source_class": ["gh_Y", "gh_Y", "src_Y"], "antighost_classes": []}]}
    }
    assert [w.reverse_map.vertices[v["name"]].fields for v in _rules(w, "hatDelta1")] == [("gh_Y", "gh_Y", "src_Y")]
