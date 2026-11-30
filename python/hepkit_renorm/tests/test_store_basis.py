"""The basis decomposition of store entries, the basis records, the target and the remainder classes (``store.py``).

An entry of loop order ``>= 2`` may carry the coordinates of each Laurent coefficient on the all-order basis; the
store keeps the basis records they refer to and checks the decomposition exactly on fingerprints. The records here
are built from one leg class, the gluon two-point class: the four-dimensional (barred) elements of
``counterterm_basis`` restricted to it and the evanescent (hatted) elements of the ``singular_basis`` built on them.
The coefficients are exact rationals times coupling monomials, chosen in the test (the test checks storage and the
exact check, not physics). Every new field is written only when present, so the committed one-loop stores are
written byte for byte as before.
"""

from __future__ import annotations

import copy
import gzip
import json
import pickle
from fractions import Fraction

import numpy as np
import pytest
from conftest import DATA
from symbolica import Expression

from hepkit_renorm import tensors as tn
from hepkit_renorm.bases import counterterm_basis, singular_basis
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.functional import Density, LocalFunctional
from hepkit_renorm.store import (
    EVANESCENT_TAG,
    BasisRecord,
    DecompositionError,
    LaurentKey,
    OrderStore,
    Role,
    StoreEntry,
)

GLUON = ("G", "G")
# the order stores the committed models are reproduced from (test_generated_models.py)
STORES = {"sm_one_family_store.json.gz": "sm_one_family", "sm_store.json.gz": "sm"}


def _text(name: str) -> str:
    return gzip.decompress((DATA / name).read_bytes()).decode()


def _num(q: Fraction) -> Expression:
    return Expression.num(q.numerator) / Expression.num(q.denominator)


@pytest.fixture(scope="module")
def one_family(sm) -> OrderStore:
    return OrderStore.from_json(sm, _text("sm_one_family_store.json.gz"))


@pytest.fixture(scope="module")
def gluon_basis(sm) -> list[tuple[BasisRecord, LocalFunctional]]:
    """Records (stable-style names ``G_G_b<n>``, ``G_G_e<n>``) and the functionals they were made from: the barred
    elements of the gluon class and the hatted elements of the singular basis that live in that class."""
    q = counterterm_basis(sm, classes=[GLUON])
    sing = singular_basis(q)
    out = []
    for n, e in enumerate(q.elements, start=1):
        out.append((BasisRecord.from_functional(f"G_G_b{n}", e.functional, 0, "b", "self"), e.functional))
    hatted = [e for e in sing.evanescent if GLUON in e.classes]
    for n, e in enumerate(hatted, start=1):
        out.append((BasisRecord.from_functional(f"G_G_e{n}", e.functional, 0, "e", "self"), e.functional))
    assert len(q.elements) >= 2 and len(hatted) >= 2
    return out


@pytest.fixture(scope="module")
def fp6(sm) -> Fingerprinter:
    return Fingerprinter(sm, dimension=6, seed=11)


def _combination(sm, pieces: list[LocalFunctional], coeffs: list[Expression]) -> LocalFunctional:
    total = Density(sm.fields)
    for f, c in zip(pieces, coeffs):
        total = total + f.scale(c)
    return LocalFunctional.integrate(total)


def _decomposed_entry(sm, gluon_basis, name, loop_order, role, keys, bookkeeping="", vertex=True):
    """An entry whose coefficient at the k-th key is sum_alpha c[k][alpha] Q_alpha with exact coefficients that
    differ from key to key (rationals times coupling monomials); returns the entry and the coordinates."""
    gs, g = sm.param("g_s"), sm.param("g")
    laurent, coords = {}, {}
    for k, key in enumerate(keys):
        cs = {}
        for a, (record, _) in enumerate(gluon_basis):
            if (a + k) % 4 == 3:
                continue  # every key leaves some elements out
            q = Fraction((-1) ** a * (2 * a + 3 * k + 1), 7 + a + k)
            cs[record.name] = _num(q) * gs ** (2 * (1 + (a + k) % 2)) * (g**2 if a % 3 == 1 else Expression.num(1))
        coords[key] = cs
        laurent[key] = _combination(sm, [f for r, f in gluon_basis if r.name in cs], list(cs.values()))
    entry = StoreEntry(name, loop_order, role, laurent, "decomposed probe", bookkeeping, vertex, coords)
    return entry, coords


def _store(sm, one_family, gluon_basis, *entries, target=1) -> OrderStore:
    store = OrderStore(sm.fields, target=target)
    for record, _ in gluon_basis:
        store.add_basis(record)
    for e in list(one_family) + list(entries):
        store.add(e)
    return store


def _fingerprints(fp: Fingerprinter, f: LocalFunctional) -> list[np.ndarray]:
    p = fp.field.p
    return [fp.functional(f, fp.samples(list(cls), 2)) % p for cls in f.leg_classes()[:3]]


# ------------------------------------------------------------------------------------------- byte identity


@pytest.mark.parametrize("name", sorted(STORES))
def test_committed_stores_have_no_new_field_and_reserialise_byte_identically(name):
    from hepkit_renorm import builtin_model

    text = _text(name)
    store = OrderStore.from_json(builtin_model(STORES[name]), text)
    assert not store.basis and not store.remainder_classes and store.target == 1
    assert all(e.coefficients is None for e in store)
    doc = json.loads(text)
    assert set(doc) == {"entries"} and not any("coefficients" in d for d in doc["entries"])
    assert store.to_json() == text


# ------------------------------------------------------------------------------------------- records


def test_basis_records(sm, gluon_basis):
    record, f = gluon_basis[0]
    assert record.definition == f.expr.to_canonical_string() and len(record.digest) == 12
    assert int(record.digest, 16) >= 0 and len({r.digest for r, _ in gluon_basis}) == len(gluon_basis)
    assert record.functional(sm.fields) == f
    doc = record.to_dict()
    assert list(doc) == [
        "name",
        "digest",
        "definition",
        "ghost_number",
        "form",
        "hermitian",
        "sterile",
        "flavour_legs",
    ]
    assert BasisRecord.from_dict(doc) == record
    sterile = BasisRecord(
        "gh_G_Q~s_Qbar_b1", record.definition, 1, "b", "none", sterile="Q", flavour_legs=["Q", "Qbar"]
    )
    assert sterile.flavour_legs == ("Q", "Qbar")
    assert BasisRecord.from_dict(json.loads(json.dumps(sterile.to_dict()))) == sterile
    stale = dict(doc, digest="0" * 12)
    with pytest.raises(ValueError, match="digest"):
        BasisRecord.from_dict(stale)
    other = dict(doc, definition=gluon_basis[1][0].definition)  # a definition changed under its old digest
    with pytest.raises(ValueError, match="digest"):
        BasisRecord.from_dict(other)
    bad = [
        dict(name=""),
        dict(name="G__G_b1"),
        dict(name="G G_b1"),
        dict(form="d"),
        dict(hermitian="yes"),
        dict(ghost_number=True),
        dict(ghost_number=0.0),
        dict(sterile=""),
        dict(definition=""),
        dict(definition=record.definition + " "),  # not canonical
    ]
    for change in bad:
        with pytest.raises(ValueError):
            BasisRecord(**{**record.__dict__, **change})


def test_store_basis_refusals(sm, gluon_basis):
    store = OrderStore(sm.fields)
    (r1, _), (r2, _) = gluon_basis[:2]
    store.add_basis(r1)
    store.add_basis(r1)  # the same record again: nothing changes
    assert list(store.basis) == [r1.name] and store.basis[r1.name] is r1
    with pytest.raises(ValueError, match="another content"):
        store.add_basis(BasisRecord(r1.name, r2.definition, 0, "b", "self"))
    with pytest.raises(ValueError, match="definition of"):
        store.add_basis(BasisRecord("G_G_b99", r1.definition, 0, "b", "self"))
    with pytest.raises(ValueError, match="fields"):
        store.add_basis(BasisRecord("G_G_b98", r2.definition, 0, "b", "self", sterile="NoSuchField"))
    with pytest.raises(TypeError):
        store.add_basis(r2.to_dict())
    with pytest.raises(TypeError):
        store.basis["x"] = r2  # read-only view


# ------------------------------------------------------------------------------------------- decomposition


def test_order2_decomposition_round_trips_and_checks(sm, one_family, gluon_basis, fp6):
    """An order-2 entry with keys (0,-2), (0,-1) decomposed on the records: JSON round trip byte-exact, and the
    decomposition passes the exact check before and after the trip."""
    entry, coords = _decomposed_entry(sm, gluon_basis, "deltaS2", 2, Role.CT_SINGULAR, [(0, -2), (0, -1)])
    assert entry.keys == ((0, -2), (0, -1))
    assert entry.basis_names() == sorted({n for cs in coords.values() for n in cs})
    entry.check_decomposition(fp6, {r.name: r for r, _ in gluon_basis})
    store = _store(sm, one_family, gluon_basis, entry, target=2)
    text = store.to_json()
    doc = json.loads(text)
    assert list(doc) == ["basis", "entries", "target"]
    assert [b["name"] for b in doc["basis"]] == [r.name for r, _ in gluon_basis]
    written = doc["entries"][-1]["coefficients"]
    assert list(written) == ["-2", "-1"] and all(list(cs) == sorted(cs) for cs in written.values())
    assert all("coefficients" not in d for d in doc["entries"][:-1])
    back = OrderStore.from_json(sm, text)
    assert back.to_json() == text and back.target == 2
    got = back.entry("deltaS2")
    assert got == entry
    for key, cs in coords.items():
        assert dict(got.coefficients[key]) == cs and dict(got.coefficients[key[1]]) == cs
    got.check_decomposition(fp6, back.basis)
    back.check_decompositions(fp6)
    assert pickle.loads(pickle.dumps(got)) == got and copy.deepcopy(got) == got


def test_wrong_decomposition_fails(sm, one_family, gluon_basis, fp6):
    entry, coords = _decomposed_entry(sm, gluon_basis, "deltaS2", 2, Role.CT_SINGULAR, [(0, -2), (0, -1)])
    basis = {r.name: r for r, _ in gluon_basis}
    key = (0, -1)
    name = sorted(coords[key])[1]
    wrong = {k: dict(cs) for k, cs in coords.items()}
    wrong[key][name] = wrong[key][name] + Expression.num(1) / 13 * sm.param("g_s") ** 2
    bad = StoreEntry(entry.name, 2, entry.role, dict(entry.laurent), "", "", True, wrong)
    with pytest.raises(DecompositionError, match=r"\(0, -1\)"):
        bad.check_decomposition(fp6, basis)
    dropped = {k: dict(cs) for k, cs in coords.items()}
    del dropped[(0, -2)][sorted(coords[(0, -2)])[0]]
    with pytest.raises(DecompositionError, match=r"\(0, -2\)"):
        StoreEntry(entry.name, 2, entry.role, dict(entry.laurent), "", "", True, dropped).check_decomposition(
            fp6, basis
        )
    # a wrong coefficient written into the file loads and fails the check
    doc = json.loads(_store(sm, one_family, gluon_basis, entry, target=2).to_json())
    cs = doc["entries"][-1]["coefficients"]["-2"]
    first = sorted(cs)[0]
    cs[first] = (-Expression.parse(cs[first])).to_canonical_string()
    with pytest.raises(DecompositionError):
        OrderStore.from_dict(sm, doc).check_decompositions(fp6)
    # the records alone do not decide: the same coefficients on swapped elements fail
    swapped = dict(basis)
    a, b = sorted(coords[key])[:2]
    swapped[a], swapped[b] = basis[b], basis[a]
    with pytest.raises(DecompositionError):
        entry.check_decomposition(fp6, swapped)
    with pytest.raises(ValueError, match="lacks"):
        entry.check_decomposition(fp6, {})


def test_decomposition_refusals(sm, one_family, gluon_basis):
    entry, coords = _decomposed_entry(sm, gluon_basis, "deltaS2", 2, Role.CT_SINGULAR, [(0, -2), (0, -1)])
    laurent = dict(entry.laurent)
    some = sorted(coords[(0, -1)])[0]
    with pytest.raises(ValueError, match="loop order >= 2"):
        StoreEntry("deltaS1x", 1, Role.CT_SINGULAR, laurent, "", "", True, coords)
    with pytest.raises(ValueError, match="exactly the Laurent keys"):
        StoreEntry("deltaS2", 2, Role.CT_SINGULAR, laurent, "", "", True, {(0, -1): coords[(0, -1)]})
    with pytest.raises(ValueError, match="exactly the Laurent keys"):
        StoreEntry("deltaS2", 2, Role.CT_SINGULAR, laurent, "", "", True, {**coords, (1, -1): {}})
    with pytest.raises(ValueError, match="twice"):
        StoreEntry("deltaS2", 2, Role.CT_SINGULAR, laurent, "", "", True, {**coords, -1: coords[(0, -1)]})
    for symbol in (EVANESCENT_TAG, tn.d):
        tagged = {**coords, (0, -1): {**coords[(0, -1)], some: coords[(0, -1)][some] * symbol}}
        with pytest.raises(ValueError, match="free of"):
            StoreEntry("deltaS2", 2, Role.CT_SINGULAR, laurent, "", "", True, tagged)
    with pytest.raises(TypeError):
        StoreEntry("deltaS2", 2, Role.CT_SINGULAR, laurent, "", "", True, {**coords, (0, -1): {some: 0.5}})
    with pytest.raises(TypeError):
        StoreEntry("deltaS2", 2, Role.CT_SINGULAR, laurent, "", "", True, {**coords, (0, -1): [some]})
    # an exact zero is dropped; an integer is an exact number
    zeroed = {**coords, (0, -1): {**coords[(0, -1)], "G_G_b1": 0, "G_G_e1": Expression.num(0)}}
    names = StoreEntry("deltaS2", 2, Role.CT_SINGULAR, laurent, "", "", True, zeroed).coefficients[-1]
    assert "G_G_b1" not in names and "G_G_e1" not in names
    # the store refuses an entry whose decomposition names an element it has not recorded
    store = OrderStore(sm.fields)
    with pytest.raises(ValueError, match="basis lacks"):
        store.add(entry)
    assert one_family.entry("deltaS1").basis_names() == []
    with pytest.raises(ValueError, match="no basis decomposition"):
        one_family.entry("deltaS1").check_decomposition(None, {})


def test_n0_and_positive_keys_round_trip_and_fingerprint(sm, one_family, gluon_basis, fp6):
    """Keys (1,0), (2,0) (eta-lift of a remainder) and (0,1): round trip, decomposition, fingerprints in D = 6."""
    keys: list[LaurentKey] = [(0, 0), (1, 0), (2, 0)]
    e2, _ = _decomposed_entry(sm, gluon_basis, "E2", 2, Role.CT_FINITE, keys, "B")
    x2, _ = _decomposed_entry(sm, gluon_basis, "X2", 2, Role.BREAKING, [(0, 1)], "A")
    store = _store(sm, one_family, gluon_basis, e2, x2, target=4)
    doc = json.loads(store.to_json())
    assert list(doc["entries"][-2]["laurent"]) == ["0", "1,0", "2,0"]
    assert list(doc["entries"][-2]["coefficients"]) == ["0", "1,0", "2,0"]
    assert list(doc["entries"][-1]["laurent"]) == ["1"] and list(doc["entries"][-1]["coefficients"]) == ["1"]
    back = OrderStore.from_json(sm, store.to_json())
    assert back.to_json() == store.to_json()
    for entry in (e2, x2):
        got = back.entry(entry.name)
        assert got == entry and got.keys == entry.keys
        for key in entry.keys:
            a, b = _fingerprints(fp6, entry.coefficient(key)), _fingerprints(fp6, got.coefficient(key))
            assert a and all(np.array_equal(u, v) for u, v in zip(a, b)) and any(np.any(u) for u in a)
    back.check_decompositions(fp6)


# ------------------------------------------------------------------------------------------- target, classes


def test_target_and_remainder_classes_round_trip(sm, one_family, gluon_basis, fp6):
    e2, _ = _decomposed_entry(sm, gluon_basis, "E2", 2, Role.CT_FINITE, [(0, 0), (1, 0)], "B")
    hat, _ = _decomposed_entry(sm, gluon_basis, "hatDelta2", 2, Role.BREAKING, [(0, 0), (1, 0)], "B")
    aux, _ = _decomposed_entry(sm, gluon_basis, "Lambda2", 2, Role.BREAKING, [(1, -1)], "B", vertex=False)
    store = _store(sm, one_family, gluon_basis, hat, aux, e2, target=3)
    # given in any order, field order inside a class free; stored canonically
    store.record_classes("E2", [("Q", "G", "Qbar"), ("G", "G"), ("H", "Hdag"), ("G", "G", "G")])
    store.record_classes("hatDelta2", [["Qbar", "gh_G", "Q"], ["gh_B", "Hdag", "H"]])
    order = sm.fields.order
    expected_e2 = sorted(
        [tuple(sorted(c, key=order)) for c in [("Q", "G", "Qbar"), ("G", "G"), ("H", "Hdag"), ("G", "G", "G")]],
        key=lambda c: (len(c), [order(x) for x in c]),
    )
    assert store.remainder_classes["E2"] == tuple(expected_e2)
    assert list(store.remainder_classes) == ["hatDelta2", "E2"]  # in the order of the entries
    text = store.to_json()
    doc = json.loads(text)
    assert list(doc) == ["basis", "entries", "target", "remainder_classes"] and doc["target"] == 3
    assert list(doc["remainder_classes"]) == ["hatDelta2", "E2"]
    assert doc["remainder_classes"]["E2"] == [list(c) for c in expected_e2]
    back = OrderStore.from_json(sm, text)
    assert back.target == 3 and back.to_json() == text
    assert dict(back.remainder_classes) == dict(store.remainder_classes)
    back.check_decompositions(fp6)
    # recording again replaces; a computed-zero class is just a class of the list
    store.record_classes("E2", [("G", "G")])
    assert store.remainder_classes["E2"] == (("G", "G"),)
    with pytest.raises(TypeError):
        store.remainder_classes["E2"] = ()  # read-only view
    for name, classes, match in [
        ("E3", [("G", "G")], "no such store entry"),
        ("Lambda2", [("G", "G")], "vertex"),  # an auxiliary entry has no class list
        ("deltaS1", [("G", "G")], "bookkeeping-B"),
        ("E2", [("G", "G"), ("G", "G")], "twice"),
        ("E2", [("G", "Gluon")], "unknown fields"),
        ("E2", [()], "non-empty"),
        ("E2", ["G G"], "non-empty"),
    ]:
        with pytest.raises(ValueError, match=match):
            store.record_classes(name, classes)
    with pytest.raises(TypeError):
        store.record_classes("E2", "G")
    # without a class list nothing is written; a store whose list was corrupted is refused on writing
    plain = _store(sm, one_family, gluon_basis, e2, target=3)
    assert "remainder_classes" not in plain.to_dict()
    plain._remainder_classes["E2"] = (("G", "G"), ("G", "G"))
    with pytest.raises(ValueError):
        plain.to_dict()
    unknown = json.loads(text)
    unknown["remainder_classes"]["deltaS1"] = [["G", "G"]]
    with pytest.raises(ValueError, match="bookkeeping-B"):
        OrderStore.from_dict(sm, unknown)


def test_store_pickles(sm, one_family, gluon_basis):
    e2, _ = _decomposed_entry(sm, gluon_basis, "E2", 2, Role.CT_FINITE, [(0, 0), (1, 0)], "B")
    store = _store(sm, one_family, gluon_basis, e2, target=3)
    store.record_classes("E2", [("G", "G")])
    back = pickle.loads(pickle.dumps(store))
    assert back.to_json() == store.to_json()
