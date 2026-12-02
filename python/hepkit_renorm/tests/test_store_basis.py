"""The basis decomposition of store entries, the basis records, the target and the remainder classes (``store.py``).

An entry of loop order ``>= 2`` may carry the coordinates of each Laurent coefficient on the all-order basis; the
store keeps the basis records they refer to and checks the decomposition with the package's zero test in the
dimensions (6, 8, 10). The records here are built mostly from one leg class, the gluon two-point class: the
four-dimensional (barred) elements of ``counterterm_basis`` restricted to it, the hatted element of the
``singular_basis`` built on them that lives on that class alone, and the barred elements with every barred metric
made hatted; one barred three-gluon element gives a second class. The coefficients are exact rationals times coupling
monomials, chosen in the test (the test checks storage and the exact check, not physics). Every new field is written
only when present, so the committed one-loop stores are written byte for byte as before.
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
from test_remainders import agh_toy  # noqa: F401 -- the fixture: the writer's SU(2) x U(1) toy
from symbolica import Expression

from hepkit_renorm import builtin_model
from hepkit_renorm import tensors as tn
from hepkit_renorm.bases import breaking_basis, counterterm_basis, singular_basis
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.functional import Density, LocalFunctional
from hepkit_renorm.store import (
    DECOMPOSITION_DIMENSIONS,
    EVANESCENT_TAG,
    BasisRecord,
    DecompositionError,
    LaurentKey,
    OrderStore,
    Role,
    StoreEntry,
)

GLUON = ("G", "G")
GLUON3 = ("G", "G", "G")
# the order stores the committed models are reproduced from (test_generated_models.py)
STORES = {"sm_one_family_store.json.gz": "sm_one_family", "sm_store.json.gz": "sm"}


def _text(name: str) -> str:
    return gzip.decompress((DATA / name).read_bytes()).decode()


def _num(q: Fraction) -> Expression:
    return Expression.num(q.numerator) / Expression.num(q.denominator)


@pytest.fixture(scope="module")
def one_family(sm) -> OrderStore:
    return OrderStore.from_json(sm, _text("sm_one_family_store.json.gz"))


def _all_hatted(f: LocalFunctional) -> LocalFunctional:
    """``f`` with every barred metric made hatted."""
    x, y = Expression.parse("x_"), Expression.parse("y_")
    return LocalFunctional(f.fields, f.expr.replace(tn.gbar(x, y), tn.ghat(x, y)))


@pytest.fixture(scope="module")
def gluon_basis(sm) -> list[tuple[BasisRecord, LocalFunctional]]:
    """Records (stable-style names ``G_G_b<n>``, ``G_G_e<n>``) and the functionals they were made from: the barred
    elements of the gluon class; the hatted element of the singular basis that lives on that class alone (the other
    one there is "full minus barred" over three classes, which is not a basis element) and the barred elements with
    every metric hatted."""
    q = counterterm_basis(sm, classes=[GLUON])
    sing = singular_basis(q)
    out = []
    for n, e in enumerate(q.elements, start=1):
        out.append((BasisRecord.from_functional(f"G_G_b{n}", e.functional, 0, "b", "self"), e.functional))
    hatted = [e.functional for e in sing.evanescent if e.classes == (GLUON,)]
    hatted += [_all_hatted(e.functional) for e in q.elements]
    for n, f in enumerate(hatted, start=1):
        out.append((BasisRecord.from_functional(f"G_G_e{n}", f, 0, "e", "self"), f))
    assert len(q.elements) >= 2 and len(hatted) >= 3
    return out


@pytest.fixture(scope="module")
def three_gluon(sm) -> tuple[BasisRecord, LocalFunctional]:
    """A barred element of the second class ``(G, G, G)``."""
    f = counterterm_basis(sm, classes=[GLUON3]).elements[0].functional
    return BasisRecord.from_functional("G_G_G_b1", f, 0, "b", "self"), f


@pytest.fixture(scope="module")
def sm3():
    """The three-family Standard Model (fields with a flavour index)."""
    return builtin_model("sm")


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
    stale = dict(doc, digest="0" * 12)
    with pytest.raises(ValueError, match="digest"):
        BasisRecord.from_dict(stale)
    for key in ("digest", "sterile", "flavour_legs"):  # every written key is required on reading
        with pytest.raises(KeyError):
            BasisRecord.from_dict({k: v for k, v in doc.items() if k != key})
    other = dict(doc, definition=gluon_basis[1][0].definition)  # a definition changed under its old digest
    with pytest.raises(ValueError, match="digest"):
        BasisRecord.from_dict(other)
    bad = [
        dict(name=""),
        dict(name="G__G_b1"),
        dict(name="G G_b1"),
        dict(form="d"),
        dict(hermitian="yes"),
        dict(hermitian="none"),  # the kinds are those of bases.AllOrderElement.hermiticity
        dict(hermitian="complex"),  # the kind of every element of ghost number not 0, and of no other
        dict(ghost_number=True),
        dict(ghost_number=0.0),
        dict(sterile=""),
        dict(definition=""),
        dict(definition=record.definition + " "),  # not canonical
    ]
    for change in bad:
        with pytest.raises(ValueError):
            BasisRecord(**{**record.__dict__, **change})


def test_record_form_is_the_form_of_the_definition(sm, gluon_basis):
    """``form`` is checked against the definition (syntactically, on the canonical density): ``b`` needs a barred
    representative, ``e`` a hatted object in every monomial; "full minus barred" and full objects are neither."""
    barred = next(r for r, _ in gluon_basis if r.form == "b")
    hatted = next(r for r, _ in gluon_basis if r.form == "e")
    with pytest.raises(ValueError, match="form 'b', but the definition is of form 'e'"):
        BasisRecord("X_b1", hatted.definition, 0, "b", "self")
    with pytest.raises(ValueError, match="form 'e', but the definition is of form 'b'"):
        BasisRecord("X_e1", barred.definition, 0, "e", "self")
    full_minus_barred = [e for e in singular_basis(counterterm_basis(sm, classes=[GLUON])).evanescent]
    full_minus_barred = [e.functional for e in full_minus_barred if GLUON in e.classes and len(e.classes) > 1]
    assert full_minus_barred
    continued = singular_basis(counterterm_basis(sm, classes=[GLUON])).continued[0].functional
    mixed = LocalFunctional.integrate(barred.functional(sm.fields) + hatted.functional(sm.fields))
    for f in full_minus_barred + [continued, mixed]:
        for form in ("b", "e"):
            with pytest.raises(ValueError, match="neither barred nor hatted"):
                BasisRecord.from_functional("X_1", f, 0, form, "self")


def test_record_fields_are_those_of_the_definition(sm, sm3, gluon_basis):
    """Ghost number, sterile leg and flavour legs are checked against the definition's leg classes."""
    element = breaking_basis(sm3, classes=[("gh_G", "Q", "Qbar")]).elements[0].functional
    sterile = BasisRecord.from_functional(
        "gh_G_Q~s_Qbar_b1", element, 1, "b", "complex", sterile="Q", flavour_legs=["Q", "Qbar"]
    )
    assert sterile.flavour_legs == ("Q", "Qbar")
    assert BasisRecord.from_dict(json.loads(json.dumps(sterile.to_dict()))) == sterile
    store = OrderStore(sm3.fields)
    store.add_basis(sterile)
    gluon = gluon_basis[0][0]
    fresh = OrderStore(sm3.fields)  # the same definition under another name would be refused for that alone
    bad = [
        (fresh, BasisRecord.from_functional("gh_b", element, 0, "b", "pair"), "ghost number"),
        (fresh, BasisRecord.from_functional("gh_b", element, 2, "b", "complex"), "ghost number"),
        (fresh, BasisRecord.from_functional("gh_b", element, 1, "b", "complex", sterile="gh_G"), "not a fermion"),
        (fresh, BasisRecord.from_functional("gh_b", element, 1, "b", "complex", sterile="L"), "not a leg"),
        (fresh, BasisRecord.from_functional("gh_b", element, 1, "b", "complex", flavour_legs=["L"]), "not legs"),
        (fresh, BasisRecord.from_functional("gh_b", element, 1, "b", "complex", flavour_legs=["Q", "Q"]), "not legs"),
        (fresh, BasisRecord.from_functional("gh_b", element, 1, "b", "complex", flavour_legs=["gh_G"]), "flavour"),
        (OrderStore(sm.fields), BasisRecord("G_G_b9", gluon.definition, 7, "b", "complex"), "ghost number"),
        (OrderStore(sm.fields), BasisRecord("G_G_b9", gluon.definition, 0, "b", "self", sterile="Q"), "ghost number"),
        (OrderStore(sm.fields), BasisRecord("G_G_b9", gluon.definition, 0, "b", "self", flavour_legs=["G"]), "flav"),
    ]
    for target, record, match in bad:
        with pytest.raises(ValueError, match=match):
            target.add_basis(record)
    assert list(store.basis) == [sterile.name]
    # the hermiticity kind: "complex" iff the ghost number is not 0; "self" iff the classes are self-conjugate
    with pytest.raises(ValueError, match="complex"):
        BasisRecord.from_functional("gh_c", element, 1, "b", "pair")
    pair_element = counterterm_basis(sm, classes=[("gh_W", "H", "src_H")]).elements[0].functional
    pair = BasisRecord.from_functional("gh_W_H_src_H_b1", pair_element, 0, "b", "pair")
    OrderStore(sm.fields).add_basis(pair)
    for record in [
        BasisRecord.from_functional("gh_W_H_src_H_b1", pair_element, 0, "b", "self"),
        BasisRecord("G_G_b9", gluon.definition, 0, "b", "pair"),
    ]:
        with pytest.raises(ValueError, match="self-conjugate"):
            OrderStore(sm.fields).add_basis(record)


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


def test_order2_decomposition_round_trips_and_checks(sm, one_family, gluon_basis):
    """An order-2 entry with keys (0,-2), (0,-1) decomposed on the records: JSON round trip byte-exact, and the
    decomposition passes the exact check before and after the trip."""
    entry, coords = _decomposed_entry(sm, gluon_basis, "deltaS2", 2, Role.CT_SINGULAR, [(0, -2), (0, -1)])
    assert entry.keys == ((0, -2), (0, -1))
    assert entry.basis_names() == sorted({n for cs in coords.values() for n in cs})
    entry.check_decomposition(sm, {r.name: r for r, _ in gluon_basis})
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
    got.check_decomposition(sm, back.basis)
    back.check_decompositions(sm)
    assert pickle.loads(pickle.dumps(got)) == got and copy.deepcopy(got) == got


def test_wrong_decomposition_fails(sm, one_family, gluon_basis, three_gluon, monkeypatch):
    entry, coords = _decomposed_entry(sm, gluon_basis, "deltaS2", 2, Role.CT_SINGULAR, [(0, -2), (0, -1)])
    basis = {r.name: r for r, _ in gluon_basis}
    key = (0, -1)
    name = sorted(coords[key])[1]
    wrong = {k: dict(cs) for k, cs in coords.items()}
    wrong[key][name] = wrong[key][name] + Expression.num(1) / 13 * sm.param("g_s") ** 2
    bad = StoreEntry(entry.name, 2, entry.role, dict(entry.laurent), "", "", True, wrong)
    with pytest.raises(DecompositionError, match=r"\(0, -1\)"):
        bad.check_decomposition(sm, basis)
    dropped = {k: dict(cs) for k, cs in coords.items()}
    del dropped[(0, -2)][sorted(coords[(0, -2)])[0]]
    with pytest.raises(DecompositionError, match=r"\(0, -2\)"):
        StoreEntry(entry.name, 2, entry.role, dict(entry.laurent), "", "", True, dropped).check_decomposition(sm, basis)
    # a wrong coefficient written into the file loads and fails the check
    doc = json.loads(_store(sm, one_family, gluon_basis, entry, target=2).to_json())
    cs = doc["entries"][-1]["coefficients"]["-2"]
    first = sorted(cs)[0]
    cs[first] = (-Expression.parse(cs[first])).to_canonical_string()
    with pytest.raises(DecompositionError):
        OrderStore.from_dict(sm, doc).check_decompositions(sm)
    # the records alone do not decide: the same coefficients on swapped elements fail
    swapped = dict(basis)
    a, b = sorted(coords[key])[:2]
    swapped[a], swapped[b] = basis[b], basis[a]
    with pytest.raises(DecompositionError):
        entry.check_decomposition(sm, swapped)
    with pytest.raises(ValueError, match="lacks"):
        entry.check_decomposition(sm, {})
    # a wrong coordinate of a hatted element (invisible at D = 4, where every hatted element vanishes)
    hatted = sorted(n for n in coords[key] if basis[n].form == "e")[0]
    wrong_hat = {k: dict(cs) for k, cs in coords.items()}
    wrong_hat[key][hatted] = wrong_hat[key][hatted] + Expression.num(1) / 13 * sm.param("g_s") ** 2
    bad_hat = StoreEntry(entry.name, 2, entry.role, dict(entry.laurent), "", "", True, wrong_hat)
    with pytest.raises(DecompositionError, match=r"\(0, -1\)"):
        bad_hat.check_decomposition(sm, basis)
    # an element of another class that the Laurent coefficient does not have, and a zero coefficient decomposed
    record3, _ = three_gluon
    with_basis3 = {**basis, record3.name: record3}
    spurious = {k: dict(cs) for k, cs in coords.items()}
    spurious[key][record3.name] = sm.param("g_s") ** 3
    with pytest.raises(DecompositionError, match=r"\(0, -1\)"):
        StoreEntry(entry.name, 2, entry.role, dict(entry.laurent), "", "", True, spurious).check_decomposition(
            sm, with_basis3
        )
    zero = StoreEntry("deltaS2", 2, entry.role, {(0, -1): LocalFunctional(sm.fields)}, "", "", True, {key: coords[key]})
    with pytest.raises(DecompositionError, match=r"\(0, -1\)"):
        zero.check_decomposition(sm, basis)
    # the dimensions: every one >= 6 and one >= 8 (DESIGN S22: (6, 8, 10) at orders >= 2)
    assert DECOMPOSITION_DIMENSIONS == (6, 8, 10)
    for dims in [(4, 6, 8), (6,), (), (6, 7)]:
        with pytest.raises(ValueError, match="dimensions"):
            entry.check_decomposition(sm, basis, dimensions=dims)
    entry.check_decomposition(sm, basis, dimensions=(8,))
    # the zero test of the difference runs in every dimension it is given (default: all of (6, 8, 10))
    import hepkit_renorm.store as store_module

    seen = []
    real = store_module.is_zero

    def spy(model, functional, **kwargs):
        seen.append(tuple(kwargs["dimensions"]))
        return real(model, functional, **kwargs)

    monkeypatch.setattr(store_module, "is_zero", spy)
    entry.check_decomposition(sm, basis)
    assert seen and set(seen) == {DECOMPOSITION_DIMENSIONS}
    monkeypatch.undo()
    # a record handed in that contradicts its definition is refused (not only those of a store)
    some = sorted(coords[key])[0]
    lying = BasisRecord(some, basis[some].definition, 7, basis[some].form, "complex")
    with pytest.raises(ValueError, match="ghost number"):
        entry.check_decomposition(sm, {**basis, some: lying})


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
    # a float inside an Expression, also when read from a file
    floating = Expression.parse("0.5") * sm.param("g_s") ** 2
    with pytest.raises(ValueError, match="exact"):
        StoreEntry("deltaS2", 2, Role.CT_SINGULAR, laurent, "", "", True, {**coords, (0, -1): {some: floating}})
    doc = entry.to_dict()
    doc["coefficients"]["-1"][some] = floating.to_canonical_string()
    with pytest.raises(ValueError, match="exact"):
        StoreEntry.from_dict(sm.fields, doc)
    # a Laurent coefficient with d (it would have to be re-expanded into epsilon keys first): at D = 6 the
    # coefficient (d - 4)/2 Q equals Q, so a single-dimension check could not tell it from the decomposition {Q: 1}
    q1 = gluon_basis[0][1]
    with_d = LocalFunctional.integrate(q1.scale((tn.d - 4) / 2 * sm.param("g_s") ** 2))
    with pytest.raises(ValueError, match="contain d"):
        StoreEntry(
            "deltaS2", 2, Role.CT_SINGULAR, {(0, -1): with_d}, "", "", True, {(0, -1): {"G_G_b1": sm.param("g_s") ** 2}}
        )
    StoreEntry("deltaS2", 2, Role.CT_SINGULAR, {(0, -1): with_d})  # without a decomposition it may carry d
    with pytest.raises(TypeError):
        StoreEntry("deltaS2", 2, Role.CT_SINGULAR, laurent, "", "", True, {**coords, (0, -1): [some]})
    # an exact zero is dropped; an integer is an exact number
    zeroed = {**coords, (0, -1): {**coords[(0, -1)], "G_G_b1": 0, "G_G_e1": Expression.num(0)}}
    names = StoreEntry("deltaS2", 2, Role.CT_SINGULAR, laurent, "", "", True, zeroed).coefficients[-1]
    assert "G_G_b1" not in names and "G_G_e1" not in names
    # coordinates given in any name order are kept, and written, in ascending name order
    backwards = {k: dict(sorted(cs.items(), reverse=True)) for k, cs in coords.items()}
    assert any(list(cs) != sorted(cs) for cs in backwards.values())
    reordered = StoreEntry("deltaS2", 2, Role.CT_SINGULAR, laurent, "", "", True, backwards)
    assert all(list(cs) == sorted(cs) for cs in reordered.coefficients.values())
    written = json.loads(json.dumps(reordered.to_dict()))["coefficients"]
    assert all(list(cs) == sorted(cs) for cs in written.values()) and reordered.coefficients == entry.coefficients
    # the store refuses an entry whose decomposition names an element it has not recorded
    store = OrderStore(sm.fields)
    with pytest.raises(ValueError, match="basis lacks"):
        store.add(entry)
    assert one_family.entry("deltaS1").basis_names() == []
    with pytest.raises(ValueError, match="no basis decomposition"):
        one_family.entry("deltaS1").check_decomposition(sm, {})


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
    back.check_decompositions(sm)


# ------------------------------------------------------------------------------------------- target, classes


def test_target_and_remainder_classes_round_trip(sm, one_family, gluon_basis):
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
    back.check_decompositions(sm)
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
        ("E2", [("gh_G", "Q", "Qbar")], "ghost number 1"),  # a ghost-1 class on a ghost-0 remainder
        ("hatDelta2", [("G", "G")], "ghost number 0"),  # a ghost-0 class on a ghost-1 remainder
        ("E2", [("agh_G", "gh_G")], "antighost"),
        ("E2", [("b_G", "G")], "auxiliary"),
        ("E2", [("G",)], "two legs"),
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


# ------------------------------------------------------------------------------------------- B* remainders in src_A~
def test_a_bstar_remainder_is_checked_in_the_continued_source(agh_toy):  # noqa: F811 -- the imported fixture
    """Request R1 of the package writer_agh (GENERAL_BOOKKEEPING 2.2): a B* remainder (``hatDelta<L>``, ``E<L>``) is
    a functional of ``src_A~ = src_A + d agh`` stored through its classes without an antighost leg, while each basis
    element carries its antighost image, so :meth:`StoreEntry.check_decomposition` compares the stored coefficient
    continued in ``src_A~`` (as the writer writes it) with ``sum c Q``. On the SU(2) x U(1) toy of the writer's tests:
    ``hatDelta2[(0, 0)] = (3/5) Q`` with ``Q = gh_X_gh_Y_src_X_e1`` (a non-zero ``src_X`` coordinate), stored as the
    order loop stores it, passes (it was refused before); a wrong coefficient fails; an entry that holds its antighost
    class passes when that class is the image and fails when it is not; an entry of every bookkeeping is compared as
    stored (no continuation)."""
    from test_remainders import _agh_stored

    model, _, els = agh_toy
    name = "gh_X_gh_Y_src_X_e1"
    q = els[1][name].functional
    record = BasisRecord.from_functional(name, q, 1, "e", "complex")
    basis = {name: record}
    three = Fraction(3, 5)
    stored = _agh_stored(model, els[1], (name,), [three])
    agh = [c for c in q.leg_classes() if "agh_X" in c]
    assert agh and not [c for c in stored.leg_classes() if "agh_X" in c]  # stored without its antighost class

    def entry(value, coefficient=three, bookkeeping="B"):
        return StoreEntry(
            "hatDelta2", 2, Role.BREAKING, {(0, 0): value}, "", bookkeeping, True, {(0, 0): {name: _num(coefficient)}}
        )

    entry(stored).check_decomposition(model, basis)
    with pytest.raises(DecompositionError, match=r"hatDelta2.*\(0, 0\) differs .*src_A~"):
        entry(stored, Fraction(2, 5)).check_decomposition(model, basis)
    full = LocalFunctional.integrate(q.scale(_num(three)))  # with its antighost class, the image
    entry(full).check_decomposition(model, basis)
    image = LocalFunctional.integrate(full - stored)  # the antighost class alone
    wrong = LocalFunctional.integrate(stored - image)  # the antighost class with the opposite sign
    with pytest.raises(DecompositionError, match="src_A~"):
        entry(wrong).check_decomposition(model, basis)
    entry(full, bookkeeping="").check_decomposition(model, basis)  # not a remainder: compared as stored
    with pytest.raises(DecompositionError, match=r"differs from its decomposition on the basis$"):
        entry(stored, bookkeeping="").check_decomposition(model, basis)


def test_the_driver_record_round_trips(sm, one_family, gluon_basis):
    """The order loop's block (``OrderStore.driver_record``, ``hepkit_renorm.driver`` 'Fit records') is part of the
    store schema: written under ``"driver_record"`` after the other keys, read back equal (JSON round trip byte-exact);
    a store without it reads with an empty record and writes no key (the committed one-loop stores are unchanged,
    ``test_committed_stores_have_no_new_field_and_reserialise_byte_identically``); a non-mapping is refused."""
    store = _store(sm, one_family, gluon_basis, target=2)
    assert store.driver_record == {} and "driver_record" not in json.loads(store.to_json())
    record = {
        "fits": {
            "hatDelta1": {
                "B gh_B": {
                    "fit_dimensions": [6],
                    "status": "fitted, not verified",
                    "rule1": {"h": 0, "t": 2, "set": [6], "decided": False},
                }
            }
        },
        "failed_checks": {"1": ["a check"]},
    }
    store.set_driver_record(record)
    text = store.to_json()
    doc = json.loads(text)
    assert list(doc)[-1] == "driver_record" and doc["driver_record"] == record
    back = OrderStore.from_json(sm, text)
    assert back.driver_record == record and back.to_json() == text
    got = back.driver_record
    got["fits"].clear()  # a copy: the store's record is not changed through it
    assert back.driver_record == record
    with pytest.raises(TypeError, match="a mapping"):
        store.set_driver_record([("fits", {})])
