"""Store keys ``(r, e)`` (``eta^r epsilon^e``), the ``vertex`` flag and the store's target order (``store.py``).

The coefficients of the store are free of the evanescent tag: its powers are the first component of the key, so
the fingerprinter evaluates every coefficient without a value for ``eta``. The keys are not bounded by the loop
order: the eta-lifted remainders of bookkeeping B* have keys ``(n, 0)`` with ``n`` up to ``T - L`` and exact data
may have ``e > 0``. One-loop stores (no key with ``r > 0``, every entry a vertex, target 1) are written byte for
byte as before.
"""

from __future__ import annotations

import gzip
import json

import numpy as np
import pytest
from conftest import DATA

from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.functional import LocalFunctional
from hepkit_renorm.orders import loop_factor
from hepkit_renorm.store import EVANESCENT_TAG, LaurentKey, OrderStore, Role, StoreEntry, laurent_key

# the order stores of the committed models: the stage-A one-family store and the three-family store that
# test_generated_models.py reproduces the committed three-family models from
STORES = {"sm_one_family_store.json.gz": "sm_one_family", "sm_store.json.gz": "sm"}


def _text(name: str) -> str:
    return gzip.decompress((DATA / name).read_bytes()).decode()


@pytest.fixture(scope="module")
def one_family(sm) -> OrderStore:
    return OrderStore.from_json(sm, _text("sm_one_family_store.json.gz"))


@pytest.fixture(scope="module")
def pieces(one_family) -> list[LocalFunctional]:
    """Four independent non-zero eta-free functionals of the one-family store (stand-ins for coefficients), in
    loop-factor units (the fingerprinter has no value for ``pi``)."""
    units = loop_factor(-1)
    return [
        LocalFunctional.integrate(one_family.entry(name).coefficient(k).scale(units))
        for name, k in (("deltaS1", -1), ("DeltaS1", 0), ("bd_DeltaS1", 0), ("bd_deltaS1", -1))
    ]


@pytest.fixture(scope="module")
def fp6(sm) -> Fingerprinter:
    return Fingerprinter(sm, dimension=6, seed=7)


def _store_with(sm, one_family, *entries: StoreEntry, target: int = 1) -> OrderStore:
    store = OrderStore(sm.fields, target=target)
    for e in one_family:
        store.add(e)
    for e in entries:
        store.add(e)
    return store


def _fingerprints(fp: Fingerprinter, f: LocalFunctional) -> list[np.ndarray]:
    """The values of ``f`` on two samples of each of its first three leg classes."""
    p = fp.field.p
    return [fp.functional(f, fp.samples(list(cls), 2)) % p for cls in f.leg_classes()[:3]]


# ------------------------------------------------------------------------------------------- byte identity


@pytest.mark.parametrize("name", sorted(STORES))
def test_committed_stores_reserialise_byte_identically(name):
    from hepkit_renorm import builtin_model

    text = _text(name)
    store = OrderStore.from_json(builtin_model(STORES[name]), text)
    assert store.target == 1 and all(e.vertex for e in store)
    assert all(r == 0 for e in store for r, _ in e.keys)
    assert store.to_json() == text  # the decompressed file, byte for byte


# ------------------------------------------------------------------------------------------- keys


def test_key_normalisation():
    assert laurent_key(-2) == (0, -2) and laurent_key((3, 1)) == (3, 1) and laurent_key((0, 0)) == (0, 0)
    for bad in [(-1, 0), (1, 2, 3), (1.0, 0), "0", (True, 0), True]:
        with pytest.raises((TypeError, ValueError)):
            laurent_key(bad)


def test_plain_key_is_r_zero(one_family, pieces):
    a, b = pieces[:2]
    plain = StoreEntry("x1", 1, Role.CT_SINGULAR, {-1: a, 0: b})
    paired = StoreEntry("x1", 1, Role.CT_SINGULAR, {(0, -1): a, (0, 0): b})
    assert plain == paired and plain.keys == ((0, -1), (0, 0)) and plain.powers == (-1, 0)
    assert plain.laurent[-1] is a and plain.laurent[(0, 0)] is b and -1 in plain.laurent and (0, -1) in plain.laurent
    assert plain.coefficient(-1) is a and plain.coefficient(0, -1) is a and plain.coefficient((0, -1)) is a
    assert plain.coefficient(1, -1).is_zero() and plain.coefficient(5).is_zero()
    with pytest.raises(TypeError):
        plain.coefficient(r=-1)  # positional only: a lone keyword r would be read as the power of epsilon
    with pytest.raises(TypeError):
        plain.coefficient(0, e=-1)
    assert plain.to_dict()["laurent"].keys() == {"-1", "0"}
    with pytest.raises(ValueError, match="twice"):
        StoreEntry("x1", 1, Role.CT_SINGULAR, {-1: a, (0, -1): b})
    with pytest.raises(ValueError):
        StoreEntry("x1", 1, Role.CT_SINGULAR, {(-1, -1): a})
    with pytest.raises(ValueError):
        StoreEntry("t", 0, Role.TREE, {(1, 0): a})


def test_tagged_entry_round_trips_and_fingerprints(sm, one_family, pieces, fp6):
    """Keys (1,-1), (2,-1), (0,-2), (0,0): JSON round trip, and every coefficient fingerprints in D = 6."""
    keys: list[LaurentKey] = [(1, -1), (2, -1), (0, -2), (0, 0)]
    entry = StoreEntry("deltaS2_eta", 2, Role.CT_SINGULAR, dict(zip(keys, pieces)), "probe", "B", vertex=False)
    assert entry.keys == ((0, -2), (0, 0), (1, -1), (2, -1))
    with pytest.raises(ValueError, match="eta"):
        _ = entry.powers
    doc = json.loads(_store_with(sm, one_family, entry).to_json())["entries"][-1]
    assert list(doc["laurent"]) == ["-2", "0", "1,-1", "2,-1"] and doc["vertex"] is False
    store = _store_with(sm, one_family, entry)
    back = OrderStore.from_json(sm, store.to_json())
    assert back.to_json() == store.to_json()
    got = back.entry("deltaS2_eta")
    assert got == entry and not got.vertex and got.bookkeeping == "B"
    for (r, e), f in zip(keys, pieces):
        assert got.coefficient(r, e) == f
        a, b = _fingerprints(fp6, f), _fingerprints(fp6, got.coefficient(r, e))
        assert a and all(np.array_equal(x, y) for x, y in zip(a, b))
        assert any(np.any(x) for x in a)


def test_eta_lift_keys_and_positive_powers(sm, one_family, pieces, fp6):
    """The eta-lifted remainders of B*: keys (n, 0) for n = 0..4 (not bounded by the loop order 1), and keys with
    e > 0, in coefficient(r, e), keys, the serialisation and the round trip."""
    lift = {(n, 0): pieces[n % 4].scale(n + 1) for n in range(5)}
    lift = {k: LocalFunctional.integrate(v) for k, v in lift.items()}
    e1 = StoreEntry("E1", 1, Role.CT_FINITE, lift, "eta-lift", "B")
    positive = {(0, 1): pieces[0], (0, 3): pieces[1], (2, 1): pieces[2], (4, 2): pieces[3]}
    x = StoreEntry("X2", 2, Role.BREAKING, positive, "exact data", "A")
    assert e1.keys == tuple((n, 0) for n in range(5)) and e1.vertex
    assert x.keys == ((0, 1), (0, 3), (2, 1), (4, 2))
    store = _store_with(sm, one_family, e1, x, target=5)
    doc = json.loads(store.to_json())
    assert doc["target"] == 5
    assert list(doc["entries"][-2]["laurent"]) == ["0", "1,0", "2,0", "3,0", "4,0"]
    assert list(doc["entries"][-1]["laurent"]) == ["1", "3", "2,1", "4,2"]
    assert "vertex" not in doc["entries"][-2] and "vertex" not in doc["entries"][-1]
    back = OrderStore.from_json(sm, store.to_json())
    assert back.target == 5 and back.to_json() == store.to_json()
    for name, coeffs in (("E1", lift), ("X2", positive)):
        got = back.entry(name)
        assert got.keys == tuple(sorted(coeffs))
        for (r, e), f in coeffs.items():
            assert got.coefficient(r, e) == f
            a, b = _fingerprints(fp6, f), _fingerprints(fp6, got.coefficient(r, e))
            assert a and all(np.array_equal(u, v) for u, v in zip(a, b))
        assert got.coefficient(5, 0).is_zero() and got.coefficient(0, -1).is_zero()
        with pytest.raises(ValueError):
            _ = got.powers
    only_positive = StoreEntry("Y2", 2, Role.BREAKING, {1: pieces[0], (0, 2): pieces[1]})
    assert only_positive.powers == (1, 2) and only_positive.to_dict()["laurent"].keys() == {"1", "2"}


def test_eta_inside_a_coefficient_does_not_fingerprint(pieces, fp6):
    """The fingerprinter has no value for the tag; this is why its powers are keys."""
    tagged = LocalFunctional.integrate(pieces[1].scale(EVANESCENT_TAG))
    cls = tagged.leg_classes()[0]
    with pytest.raises(KeyError, match="eta"):
        fp6.functional(tagged, fp6.samples(list(cls), 2))


@pytest.mark.parametrize("text", ["0,-1", "0,0", "-0", "+1", "01", "1, 0", "1,+0", "-1,0", "1,", ",1", "a"])
def test_non_canonical_key_text_is_refused(sm, one_family, text):
    doc = json.loads(one_family.to_json())
    doc["entries"][2]["laurent"] = {text: next(iter(doc["entries"][2]["laurent"].values()))}
    with pytest.raises(ValueError):
        OrderStore.from_dict(sm, doc)


# ------------------------------------------------------------------------------------------- vertex flag, target


def test_vertex_flag_filters_entries(sm, one_family, pieces):
    aux = StoreEntry("Lambda1", 1, Role.BREAKING, {(1, -1): pieces[2]}, "auxiliary", "B", vertex=False)
    hat = StoreEntry("hatDelta1", 1, Role.BREAKING, {(0, 0): pieces[2], (1, 0): pieces[3]}, "remainder", "B")
    store = _store_with(sm, one_family, aux, hat, target=2)
    names = [e.name for e in one_family]
    assert [e.name for e in store.entries(vertex=True)] == names + ["hatDelta1"]
    assert [e.name for e in store.entries(vertex=False)] == ["Lambda1"]
    assert [e.name for e in store.entries()] == names + ["Lambda1", "hatDelta1"]
    assert [e.name for e in store.entries(bookkeeping="A", vertex=True)] == names
    assert [e.name for e in store.entries(bookkeeping="B", roles=[Role.BREAKING], vertex=True)] == [
        "Delta1",
        "hatDelta1",
    ]
    with pytest.raises(TypeError):
        StoreEntry("y", 1, Role.BREAKING, {0: pieces[0]}, vertex=0)
    doc = json.loads(store.to_json())
    doc["entries"][-2]["vertex"] = "no"
    with pytest.raises(ValueError, match="boolean"):
        OrderStore.from_dict(sm, doc)


def test_target(sm, one_family):
    assert one_family.target == 1 and "target" not in one_family.to_dict()
    for t in (2, 3, 4):
        store = _store_with(sm, one_family, target=t)
        text = store.to_json()
        assert json.loads(text)["target"] == t and OrderStore.from_json(sm, text).target == t
    for bad in (0, -1, True, 1.5):
        with pytest.raises(ValueError):
            OrderStore(sm.fields, target=bad)
        store = _store_with(sm, one_family, target=2)
        store.target = bad  # a later assignment is checked when the store is written
        with pytest.raises(ValueError):
            store.to_dict()


def test_explicit_defaults_are_read_and_written_canonically(sm, one_family):
    """The key spelling is unique and the output canonical: explicitly written default values are accepted on
    reading and dropped on writing."""
    text = one_family.to_json()
    doc = json.loads(text)
    doc["target"] = 1
    for d in doc["entries"]:
        d["vertex"] = True
        d.setdefault("bookkeeping", "")
    back = OrderStore.from_dict(sm, doc)
    assert back.target == 1 and all(e.vertex for e in back)
    assert back.to_json() == text
