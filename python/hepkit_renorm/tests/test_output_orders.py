"""The writer at order ``l``: keys ``(r, e)``, the two files of bookkeeping B*, auxiliary entries, marker orders, the
internal-parameter form of a store of order 2 with target 3 (:mod:`hepkit_renorm.output`, sections "Laurent keys",
"Two files", "Internal-parameter form").

A synthetic store of target ``T = 3`` (the coefficients are pieces of the committed one-family store in loop-factor
units of order 2: stand-ins, the test checks writing, not physics) with

* ``deltaS2`` (keys ``(0,-2)``, ``(0,-1)``) and ``DeltaS2`` (``(0,0)``) on the gluon two-point class,
* the B* remainders ``E2`` (``ct_finite``, ``(0,0)``, ``(1,0)``) and ``hatDelta2`` (``breaking``, ``(0,0)`` hatted,
  ``(1,0)``) and the bookkeeping-A piece ``Sq2`` (``(0,-1)``, ``(0,0)``) on ``(gh_G, Q, Qbar)``,
* the auxiliary ``Lambda2`` (``vertex = False``, keys ``(1,-1)``, ``(2,-1)``),

is written as the renormalised (physical) model and as the insertion model, each with today's couplings and in the
internal-parameter form. Checks: the physical file has no remainder (rules, operators, a ``ct_finite`` selection of
``G -> G``), the insertion model has each remainder as its own operator; both load with FeynKit; every written vertex
equals ``i V`` of the store coefficient key by key ``(r, e)`` (eta-polynomials included; fingerprints, ``D = 6``); the
couplings of the insertion model are recomputed from its parameters alone with the tag identified; the auxiliary
entry is in the extension only; both forms have equal vertex functions; the refusals (a B* operator with an explicit
``d``, a key outside the window of the target, a B* entry without a target above its order, the tag inside a store
coefficient). After the review: a ``d`` inside a pole coefficient (re-expanded into the keys, ``b_d`` of it written
from every key), a finite part of the singular entry refused, a ``b_d`` entry that is not ``b_d`` of its source
refused, a non-hermitian ghost-number-0 entry refused, the bytes of the parameter form independent of the process
history.
"""

from __future__ import annotations

import dataclasses
import gzip
import itertools
import json
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pytest
from conftest import DATA
from parameter_support import resolve, ufo_value
from symbolica import AtomType, Expression, S
from written_model_support import (
    file_components,
    file_parameters,
    leg_labels,
    numeric,
    reduced_samples,
    written_vertex,
)

from hepkit_renorm import tensors as tn
from hepkit_renorm.bases import all_order_basis
from hepkit_renorm.brst import BRST
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.functional import Density, LocalFunctional
from hepkit_renorm.orders import feynman_gauge, loop_factor, prune
from hepkit_renorm.output import WriterError, WriterOptions, component_samples, insertion_model, write_model
from hepkit_renorm.rules import is_vertex_class, vertex_rule
from hepkit_renorm.store import EVANESCENT_TAG, OrderStore, Role, StoreEntry

pytestmark = pytest.mark.requires_licence

G0 = [("G", "G")]
G1 = [("gh_G", "Q", "Qbar")]
LOOP = (Expression.num(16) * Expression.PI**2) ** -1
REMAINDERS = ("E2", "hatDelta2")


# ---------------------------------------------------------------------------------------------- the store
def _restrict(f: LocalFunctional, cls) -> LocalFunctional:
    key = sorted(cls)
    return LocalFunctional.integrate(
        Density.from_monomials(f.fields, [m for m in f.monomials() if sorted(m.fields()) == key])
    )


@pytest.fixture(scope="module")
def one_family(sm):
    return OrderStore.from_json(sm, gzip.open(DATA / "sm_one_family_store.json.gz").read().decode())


def order_two_store(sm, one_family) -> OrderStore:
    """The synthetic store of target 3 (module docstring)."""
    simp = sm.simplifier()
    gg = _restrict(one_family.entry("deltaS1").coefficient(-1), G0[0])
    gg_finite = _restrict(one_family.entry("DeltaS1").coefficient(0), G0[0])
    tree_breaking = _restrict(one_family.entry("Delta1").coefficient(0), G1[0])
    hatted = LocalFunctional.integrate(tree_breaking.evanescent(simp))
    bd_pole = _restrict(one_family.entry("bd_deltaS1").coefficient(-1), G1[0])
    bd_finite = _restrict(one_family.entry("bd_DeltaS1").coefficient(0), G1[0])

    def scaled(f, c=1):
        return LocalFunctional.integrate(f.scale(LOOP * c))

    store = OrderStore(sm.fields, target=3)
    store.add(one_family.entry("S0"))
    store.add(one_family.entry("Delta1"))
    store.add(StoreEntry("deltaS2", 2, Role.CT_SINGULAR, {-2: scaled(gg, 3), -1: scaled(gg, Expression.num(-5) / 7)}))
    store.add(StoreEntry("DeltaS2", 2, Role.CT_FINITE, {0: scaled(gg_finite, 2)}))
    store.add(StoreEntry("E2", 2, Role.CT_FINITE, {(0, 0): scaled(gg_finite, 3), (1, 0): scaled(gg, 2)}, "", "B"))
    store.add(
        StoreEntry("hatDelta2", 2, Role.BREAKING, {(0, 0): scaled(hatted, LOOP), (1, 0): scaled(bd_pole)}, "", "B")
    )
    store.add(StoreEntry("Sq2", 2, Role.BREAKING, {(0, -1): scaled(bd_pole, 2), (0, 0): scaled(bd_finite)}, "", "A"))
    store.add(
        StoreEntry(
            "Lambda2",
            2,
            Role.BREAKING,
            {(1, -1): scaled(bd_pole), (2, -1): scaled(bd_pole, 3)},
            "auxiliary",
            "B",
            vertex=False,
        )
    )
    return store


@pytest.fixture(scope="module")
def store(sm, one_family):
    return order_two_store(sm, one_family)


@pytest.fixture(scope="module")
def bases(sm):
    """The all-order bases restricted to the classes of the synthetic entries (names unchanged)."""
    return {0: all_order_basis(sm, 0, classes=G0), 1: all_order_basis(sm, 1, classes=G1)}


def options(sm, bases, parameters: bool) -> WriterOptions:
    return WriterOptions(schema="v2", substitutions=feynman_gauge(sm), coefficient_parameters=parameters, bases=bases)


@pytest.fixture(scope="module")
def files(sm, store, bases):
    """``{(insertion model?, parameter form?): WrittenModel}``."""
    out = {}
    for parameters in (False, True):
        opt = options(sm, bases, parameters)
        out[(False, parameters)] = write_model(sm, store, opt)
        out[(True, parameters)] = insertion_model(sm, store, opt)
    return out


@pytest.fixture(scope="module")
def hk():
    """The installed HepKIT, if it reads and generates from format version 2 (the stage-E wheel, ``PYTE``); the
    tests that load or generate are skipped with the PyPI wheel."""
    from symbolica.community import hepkit

    generate = getattr(getattr(hepkit, "Process", None), "generate_diagrams", None)
    if not hasattr(hepkit.Model, "scalar_bindings") or "role_counts" not in (getattr(generate, "__doc__", "") or ""):
        pytest.skip("the installed HepKIT does not generate from format version 2 (run with the stage-E wheel)")
    return hepkit


# ---------------------------------------------------------------------------------------------- readers
EPS = S("test_output_orders::eps")


def _powers(expr: Expression, x: Expression) -> dict[int, Expression]:
    """``{r: c_r}`` of a Laurent polynomial ``sum_r c_r x^r``."""
    out: dict[int, Expression] = {}
    expr = expr.expand()
    for term in list(expr) if expr.get_type() == AtomType.Add else [] if expr == Expression.num(0) else [expr]:
        r = 0
        for fa in list(term) if term.get_type() == AtomType.Mul else [term]:
            if fa == x:
                r = 1
            elif fa.get_type() == AtomType.Pow and next(iter(fa)) == x:
                r = int(list(fa)[1].to_canonical_string())
        out[r] = out.get(r, Expression.num(0)) + (term / x**r).expand()
    return out


def _tag_powers(expr: Expression) -> dict[int, Expression]:
    """``{r: c_r}`` of a polynomial ``sum_r c_r eta^r``."""
    return _powers(expr, EVANESCENT_TAG)


def parameters_of(sm, written) -> dict[str, Expression]:
    """UFO name -> package expression: the reverse map's external parameters, the tag, every internal parameter
    resolved from the file (:mod:`parameter_support`)."""
    doc, rmap = written.data, written.reverse_map
    externals = {u: rmap.symbol(sm, u) for u, (k, _) in rmap.parameters.items() if k in ("coupling", "parameter")}
    values = resolve(doc, externals)
    values[doc["regularization"]["evanescent_tag"]] = EVANESCENT_TAG
    return values


def keyed_vertex_check(sm, store, written, params, *, dimension: int = 6, samples: int = 2, numbers=()):
    """Every vertex group (store entry, leg class) of a written file against ``i V`` of the store, key by key
    ``(r, e)`` (the ``eps^e`` term of the Laurent blocks, split by powers of the tag; a ``d`` in a store coefficient
    re-expanded as ``4 - 2 eps`` into the keys), at every component choice; a component without written rules must
    vanish. Returns ``(counts, failures)``."""
    doc = written.data
    table = sm.fields
    subs = [(sm.gauge_fixing.xi, Expression.num(v)) for v in feynman_gauge(sm).values()]
    particles = file_components(sm, doc)
    by_components = {v: k for k, v in particles.items()}
    choices_of = defaultdict(list)
    for f, comps in particles.values():
        choices_of[f].append(comps)
    rules_by = defaultdict(list)
    for r in doc["vertex_rules"]:
        rules_by[(r["operator"], tuple(r["particles"]))].append(r)
    written_ops = {o["name"] for o in doc["operators"]}
    fp = Fingerprinter(sm, dimension=dimension, seed=11)
    p = fp.field.p
    readable = sm.simplifier(expand_projectors=False)
    counts, failures = defaultdict(int), []
    for entry in store.entries(vertex=True):
        if entry.name not in written_ops:
            continue
        classes = entry.leg_classes()
        if entry.role is Role.TREE:
            classes = [c for c in classes if is_vertex_class(table, c)]
        for cls in classes:
            expected: dict[tuple[int, int], Expression] = {}
            for r, e in entry.keys:
                value = vertex_rule(entry.coefficient((r, e)), tuple(cls), readable, eliminate=None).value
                for a, b in subs:
                    value = value.replace(a, b)
                value = (tn.I * value).replace(tn.d, 4 - 2 * EPS)
                for k, c in _powers(value, EPS).items():
                    expected[(r, e + k)] = expected.get((r, e + k), Expression.num(0)) + c
            legs = fp.legs(cls)
            for choice in itertools.product(*(sorted(choices_of[f]) for f in cls)):
                if any(
                    cls[i] == cls[j] and choice[i] > choice[j] for i in range(len(cls)) for j in range(i + 1, len(cls))
                ):
                    continue
                names = tuple(by_components[(f, c)] for f, c in zip(cls, choice))
                rules = rules_by.get((entry.name, names), [])
                csmp = component_samples(fp, cls, choice, samples, salt=3)
                rsmp = reduced_samples(sm, fp.samples(list(cls), samples, salt=3), choice)
                got: dict[tuple[int, int], Expression] = {}
                for e in sorted({k[1] for k in expected} | {-2, -1, 0, 1}):
                    w = written_vertex(doc, rules, leg_labels(sm, legs), params, e) if rules else Expression.num(0)
                    for r, c in _tag_powers(w).items():
                        got[(r, e)] = c
                for key in sorted(set(expected) | set(got)):
                    want, have = expected.get(key, Expression.num(0)), got.get(key, Expression.num(0))
                    for a, b in numbers:
                        want, have = want.replace(a, b), have.replace(a, b)
                    want = fp.evaluate(numeric(want), csmp)
                    have = fp.evaluate(numeric(have), rsmp)
                    counts["comparisons"] += 1
                    counts["nonzero"] += bool(np.any(want % p))
                    if np.any((want - have) % p):
                        failures.append((entry.name, names, key))
    return dict(counts), failures


# ---------------------------------------------------------------------------------------------- tests
def test_the_store_refuses_the_tag_inside_a_coefficient(sm, one_family):
    """The tag is a key of the store, never a factor of a coefficient (the writer writes ``eta^r`` from the key)."""
    gg = _restrict(one_family.entry("deltaS1").coefficient(-1), G0[0])
    with pytest.raises(ValueError, match="E9.*evanescent tag"):
        StoreEntry("E9", 2, Role.CT_FINITE, {(0, 0): LocalFunctional.integrate(gg.scale(EVANESCENT_TAG))}, "", "B")
    StoreEntry("E9", 2, Role.CT_FINITE, {(1, 0): gg}, "", "B")


def test_physical_file_has_no_remainder_and_the_insertion_model_has_them(files):
    for parameters in (False, True):
        physical, insertion = files[(False, parameters)].data, files[(True, parameters)].data
        ops = {o["name"] for o in physical["operators"]}
        assert ops == {"S0", "Delta1", "deltaS2", "DeltaS2", "Sq2"}
        assert not {v["operator"] for v in physical["vertex_rules"]} & set(REMAINDERS)
        assert "insertion_model" not in physical["extensions"]["hepkit_renorm"]
        iops = {o["name"]: o for o in insertion["operators"]}
        assert set(iops) == ops | set(REMAINDERS)
        ext = insertion["extensions"]["hepkit_renorm"]
        assert ext["insertion_model"]["physical"] is False and set(ext["insertion_model"]["remainders"]) == set(
            REMAINDERS
        )
        assert insertion["name"].endswith("_bstar_insertions")
        for name in REMAINDERS:
            # each remainder is its own operator, with its own rules, loop order 2, the bookkeeping in the extension
            assert iops[name]["loop_order"] == 2 and iops[name]["vertex_rules"]
            assert {v["operator"] for v in insertion["vertex_rules"] if v["name"] in iops[name]["vertex_rules"]} == {
                name
            }
            assert ext["operators"][name]["bookkeeping"] == "B" and ext["operators"][name]["insertion_only"] is True
            assert ext["operators"][name]["laurent_keys"] == [[0, 0], [1, 0]]
        assert iops["E2"]["role"] == "ct_finite" and iops["hatDelta2"]["role"] == "breaking"


def test_auxiliary_entry_only_in_the_extension(files, store):
    for written in files.values():
        d = written.data
        assert "Lambda2" not in {o["name"] for o in d["operators"]}
        assert not [v for v in d["vertex_rules"] if v["operator"] == "Lambda2"]
        aux = d["extensions"]["hepkit_renorm"]["auxiliary"]["Lambda2"]
        assert aux["role"] == "breaking" and aux["bookkeeping"] == "B" and aux["loop_order"] == 2
        # the coefficients, keys spelt as in the order store, are the store's (canonical density strings)
        lam = store.entry("Lambda2")
        assert set(aux["laurent"]) == set(lam.to_dict()["laurent"]) == {"1,-1", "2,-1"}
        for text, key in (("1,-1", (1, -1)), ("2,-1", (2, -1))):
            assert LocalFunctional(lam.fields, Expression.parse(aux["laurent"][text])) == lam.coefficient(key)
        if written.options.coefficient_parameters:
            keys = {k for table in aux["coefficients"].values() for k in table}
            assert keys == {"t1em1", "t2em1"}


def test_both_files_load_with_feynkit(files, hk):
    for written in files.values():
        loaded = hk.Model.from_json(written.json_string(None))
        assert getattr(loaded, "schema_version", 2) == 2
        assert len(loaded.vertex_rules) == len(written.data["vertex_rules"])


def test_ct_finite_selection_of_the_physical_file_has_no_remainder(files, hk):
    """A selection of finite counterterm vertices of order 2 on ``G -> G``: the physical file gives ``DeltaS2`` only;
    the insertion model, with the marker order ``REMB = 0``, the same (without it, ``E2`` too)."""

    def interactions(written, orders, roles):
        model = hk.Model.from_json(written.json_string(None))
        found = model.process(["G"], ["G"]).generate_diagrams(
            loops=0,
            coupling_orders=orders,
            role_counts=roles,
            max_vertices=1,
            maximum_bridges=None,
            progress=None,
            lorentz_spaces="split",
        )
        return sorted({v.interaction.split("_")[0] for dg in found for v in dg.vertices})

    orders, roles = {"CT": 2, "CTFIN": 1, "DELTA": 0, "SRC": 0}, {"ct_finite": 1, "ct_singular": 0, "breaking": 0}
    for parameters in (False, True):
        assert interactions(files[(False, parameters)], orders, roles) == ["DeltaS2"]
    assert interactions(files[(True, False)], orders, roles) == ["DeltaS2", "E2"]
    assert interactions(files[(True, True)], {**orders, "REMB": 0}, roles) == ["DeltaS2"]
    assert interactions(files[(True, True)], {**orders, "REMB": 1}, roles) == ["E2"]


def test_couplings_are_the_store_coefficients_key_by_key(sm, store, files):
    """Every written vertex group of the insertion model, in both forms, equals ``i V`` of the store per key
    ``(r, e)``: the Laurent blocks of the eta-polynomials included (fingerprints, ``D = 6``)."""
    for parameters in (False, True):
        written = files[(True, parameters)]
        params = parameters_of(sm, written) if parameters else file_parameters(sm, written.data, written.reverse_map)
        counts, failures = keyed_vertex_check(sm, store, written, params)
        assert failures == [], failures[:5]
        assert counts["nonzero"] > 0


def test_eta_couplings_have_laurent_blocks_and_no_eps(files):
    for written in files.values():
        d = written.data
        couplings = {c["name"]: c for c in d["couplings"]}
        rec = written.reverse_map
        for v in d["vertex_rules"]:
            for row in v["couplings"]:
                for name in row:
                    if name is None:
                        continue
                    c = couplings[name]
                    if "eta" in c["expression"]:
                        assert "laurent" in c, name
                    if v["operator"] in REMAINDERS:
                        assert set(c["laurent"]["terms"]) == {"0"} and "eps" not in c["expression"], name
            if written.options.coefficient_parameters and v["operator"] in REMAINDERS:
                assert dict(rec.vertex(v["name"]).orders).get("REMB") == 1
            if written.options.coefficient_parameters and v["operator"] == "Sq2":
                assert dict(rec.vertex(v["name"]).orders).get("SQ") == 1


def test_insertion_model_couplings_from_its_parameters_alone(files, hk):
    """The couplings of the insertion model in the parameter form are recomputed by FeynKit's own resolution of the
    parameters (``Model.scalar_bindings``: the card's values for the external parameters, the internal definitions
    of the file), with the tag identified with the regulator (``eta^r eps^e -> eps^(r+e)``, as GammaLoop's
    ``with_tag_identified``): every Laurent coefficient becomes a number, nothing but parameters is bound."""
    written = files[(True, True)]
    d = written.data
    model = hk.Model.from_json(written.json_string(None))
    bindings = model.scalar_bindings()
    values = {k.get_name().split("::")[-1]: v for k, v in bindings.items()}
    assert any(name.startswith("hD2__") for name in values)
    eps = S("test_output_orders::eps")
    checked = 0
    for c in d["couplings"]:
        if "laurent" not in c:
            continue
        total = Expression.num(0)
        for power, text in c["laurent"]["terms"].items():
            known = {**values, "eta": eps, "eps": eps}
            total = total + ufo_value(text, known) * eps ** int(power)
        total = total.expand()
        assert {x.get_name() for x in total.get_all_symbols()} <= {eps.get_name(), Expression.PI.get_name()}, c
        checked += "eta" in json.dumps(c["laurent"])
    assert checked > 0


def test_option_off_and_on_have_equal_vertex_functions(sm, store, files):
    """Rule by rule groups: the two forms of the insertion model give the same vertex function per key (both equal
    the store, :func:`test_couplings_are_the_store_coefficients_key_by_key`), and the parameter form writes no rule
    of another (operator, particles) group."""
    off, on = files[(True, False)].data, files[(True, True)].data
    groups_off = {(v["operator"], tuple(v["particles"])) for v in off["vertex_rules"]}
    groups_on = {(v["operator"], tuple(v["particles"])) for v in on["vertex_rules"]}
    assert groups_on <= groups_off
    zero = groups_off - groups_on
    if zero:  # a group of the option-off file without counterpart vanishes
        params = file_parameters(sm, off, files[(True, False)].reverse_map)
        _, failures = keyed_vertex_check(sm, store, files[(True, False)], params)
        assert failures == []


def test_parameters_of_the_remainders(files):
    d = files[(True, True)].data
    names = {p["name"]: p for p in d["parameters"]}
    hd = [n for n in names if n.startswith("hD2__")]
    e2 = [n for n in names if n.startswith("E2__")]
    assert hd and e2
    assert all("__e0" in n or "__t1e0" in n for n in hd + e2)
    assert all(names[n]["parameter_type"] == "complex" for n in hd)
    assert all(names[n]["parameter_type"] == "real" for n in e2)
    # the hatted (0, 0) key of hatDelta2 has hatted coordinates only (form e)
    basis = d["extensions"]["hepkit_renorm"]["basis"]
    rmap = d["extensions"]["hepkit_renorm"]["reverse_map"]["parameters"]
    assert all(rmap[n][0] in ("coefficient", "coefficient_total") for n in hd + e2)
    # reverse map: "hD2:<alpha>:<key>[:<kappa>]"; every parameter is listed with its operator in the basis block
    e0 = {rmap[n][1].split(":")[1] for n in hd if rmap[n][1].split(":")[2] == "e0"}
    assert e0 and all(basis[a]["form"] == "e" for a in e0)
    for n in hd + e2:
        alpha = rmap[n][1].split(":")[1]
        assert n in basis[alpha]["parameters"] or rmap[n][0] == "coefficient_total", n
        assert "eps" not in (names[n]["expression"] or "") and "eta" not in (names[n]["expression"] or "")


def test_explicit_d_in_a_bstar_operator_is_refused(sm, store, bases):
    """A basis operator with an explicit ``d`` (a unit rule with an ``eps^j``, ``j != 0``) in a B* remainder is
    refused, naming the entry and the operator (an untagged ``eps`` in a ghost-number-1 insertion)."""
    basis = bases[1]
    probe = write_model(sm, store, options(sm, bases, True))
    refs = probe.data["extensions"]["hepkit_renorm"]["reverse_map"]["parameters"]
    refs = [ref.split(":") for name, (kind, ref) in refs.items() if name.startswith("Sq2__") and kind == "coefficient"]
    used = {r[1] for r in refs if r[2] == "e0"}
    assert used
    target = sorted(used)[0]
    elements = [
        dataclasses.replace(el, functional=LocalFunctional.integrate(el.functional.scale(tn.d / 4)))
        if el.name == target
        else el
        for el in basis.elements
    ]
    synthetic = dataclasses.replace(basis, elements=elements, dimensions=(8,))
    hat_store = OrderStore(sm.fields, target=3)
    for e in store:
        if e.name in ("S0", "Delta1"):
            hat_store.add(e)
    sq = store.entry("Sq2")
    hat_store.add(StoreEntry("hatDelta2", 2, Role.BREAKING, {(0, 0): sq.coefficient(0)}, "", "B"))
    with pytest.raises(WriterError, match=rf"hatDelta2.*{target}"):
        insertion_model(sm, hat_store, options(sm, {0: bases[0], 1: synthetic}, True))


def test_keys_outside_the_window_are_refused(sm, store, bases):
    bad = OrderStore(sm.fields, target=3)
    for e in store:
        if e.name in ("S0", "Delta1"):
            bad.add(e)
    e2 = store.entry("E2")
    bad.add(StoreEntry("E2", 2, Role.CT_FINITE, {(2, 0): e2.coefficient((0, 0))}, "", "B"))
    with pytest.raises(WriterError, match="E2.*window"):
        insertion_model(sm, bad, options(sm, bases, False))
    lam = store.entry("Lambda2")
    # auxiliary keys (r, -k): r - k <= T - L = 1 and 1 <= k <= L = 2, each condition alone
    for key in ((3, -1), (0, -3), (1, 0)):
        aux = OrderStore(sm.fields, target=3)
        for e in store:
            if e.name in ("S0", "Delta1"):
                aux.add(e)
        aux.add(StoreEntry("Lambda2", 2, Role.BREAKING, {key: lam.coefficient((1, -1))}, "", "B", vertex=False))
        with pytest.raises(WriterError, match="Lambda2: keys " + re.escape(f"[{key}]") + " outside the window"):
            write_model(sm, aux, options(sm, bases, False))


def test_bstar_entries_need_a_target_above_their_order(sm, store, bases):
    """A B* entry (remainder or auxiliary) of loop order ``L`` exists only for a store target ``T > L``."""
    for name in ("E2", "Lambda2"):
        low = OrderStore(sm.fields, target=2)
        for e in store:
            if e.name in ("S0", "Delta1"):
                low.add(e)
        entry = store.entry(name)
        key = (0, 0) if name == "E2" else (1, -1)
        low.add(StoreEntry(name, 2, entry.role, {key: entry.coefficient(key)}, "", "B", vertex=entry.vertex))
        with pytest.raises(WriterError, match=rf"{name}: a bookkeeping-B\* entry of loop order 2 .* target is 2"):
            insertion_model(sm, low, options(sm, bases, False))


def test_complete_basis_rules_option(sm, store, bases):
    """Decision D23 (b) as a writer option: every operator of the basis of an object's ghost number gets its rules,
    with a parameter of value zero where the coefficient vanishes; the vertex functions are the store's."""
    opt = dataclasses.replace(options(sm, bases, True), basis_rules="complete")
    written = write_model(sm, store, opt)
    records = {p["name"]: p for p in written.data["parameters"] if p["nature"] == "internal"}
    for key in ("em2", "em1"):
        for el in bases[0]:
            assert any(n.startswith(f"C2__{el.name}__{key}") for n in records), (el.name, key)
    zero = [n for n, p in records.items() if p["expression"] == "(0)"]
    assert zero
    populated = write_model(sm, store, options(sm, bases, True))
    assert len(written.data["vertex_rules"]) > len(populated.data["vertex_rules"])
    params = parameters_of(sm, written)
    _, failures = keyed_vertex_check(sm, store, written, params)
    assert failures == []


def test_named_constants_are_parameters_with_a_value(sm, one_family, bases):
    """A coefficient with a named constant (``zeta3`` from three loops on): the constant is an internal parameter
    with a value and no expression, which the coefficient parameters use."""
    zeta3 = S("test_output_orders::zeta3")
    gg = _restrict(one_family.entry("deltaS1").coefficient(-1), G0[0])
    small = OrderStore(sm.fields, target=2)
    small.add(one_family.entry("S0"))
    small.add(StoreEntry("deltaS2", 2, Role.CT_SINGULAR, {-1: LocalFunctional.integrate(gg.scale(LOOP * zeta3))}))
    opt = dataclasses.replace(options(sm, bases, True), constants={zeta3.get_name(): ("zeta3", 1.2020569031595942)})
    written = write_model(sm, small, opt)
    records = {p["name"]: p for p in written.data["parameters"]}
    assert records["zeta3"]["expression"] is None and records["zeta3"]["value"] == [1.2020569031595942, 0.0]
    c2 = [p for n, p in records.items() if n.startswith("C2__")]
    assert c2 and all("zeta3" in p["expression"] for p in c2)
    assert written.reverse_map.parameters["zeta3"] == ("named_constant", zeta3.get_name())
    values = resolve(
        written.data,
        {
            u: written.reverse_map.symbol(sm, u)
            for u, (k, _) in written.reverse_map.parameters.items()
            if k in ("coupling", "parameter")
        },
        constants={"zeta3": zeta3},
    )
    values["eta"] = EVANESCENT_TAG
    _, failures = keyed_vertex_check(sm, small, written, values, numbers=[(zeta3, Expression.num(1000039))])
    assert failures == []


def test_a_stored_decomposition_must_equal_the_writers(sm, store, bases, files):
    """``StoreEntry.coefficients`` (orders ``>= 2``), when present, is asserted equal to the writer's own coordinates:
    the decomposition read back from the parameter form is accepted, a changed coordinate is refused."""
    from hepkit_renorm.store import BasisRecord

    written = files[(False, True)]
    values = parameters_of(sm, written)
    rmap = written.data["extensions"]["hepkit_renorm"]["reverse_map"]["parameters"]
    entry = store.entry("deltaS2")
    coords: dict = {key: {} for key in entry.keys}
    for name, (kind, ref) in rmap.items():
        if kind != "coefficient":
            continue
        obj, alpha, key = ref.split(":")[:3]
        if obj == "C2" and key in ("em2", "em1"):
            k = (0, -int(key[2:]))
            coords[k][alpha] = coords[k].get(alpha, Expression.num(0)) + values[name]
    assert all(coords.values())

    def with_coefficients(c):
        out = OrderStore(sm.fields, target=3)
        for el in bases[0]:
            if any(el.name in v for v in c.values()):
                out.add_basis(
                    BasisRecord(
                        el.name,
                        el.functional.expr.to_canonical_string(),
                        0,
                        el.form,
                        el.hermiticity,
                        None,
                        el.flavour_legs,
                    )
                )
        for e in store:
            if e.name in ("S0", "Delta1"):
                out.add(e)
        out.add(StoreEntry("deltaS2", 2, Role.CT_SINGULAR, dict(entry.laurent), coefficients=c))
        return out

    write_model(sm, with_coefficients(coords), options(sm, bases, True))
    key = (0, -1)
    alpha = sorted(coords[key])[0]
    wrong = {k: dict(v) for k, v in coords.items()}
    wrong[key][alpha] = wrong[key][alpha] * 2
    with pytest.raises(WriterError, match=f"deltaS2.*{alpha}"):
        write_model(sm, with_coefficients(wrong), options(sm, bases, True))


# ---------------------------------------------------------------------------------------------- after the review
def _base_store(sm, store, target: int = 2) -> OrderStore:
    out = OrderStore(sm.fields, target=target)
    for e in store:
        if e.name in ("S0", "Delta1"):
            out.add(e)
    return out


def _b_d(sm, f: LocalFunctional, order: int = 2) -> LocalFunctional:
    """``b_d f`` of a coefficient of loop order ``order`` as the order step stores it (classes that cancel removed, in
    loop-factor units)."""
    image = BRST(sm).b_d(LocalFunctional.integrate(f.scale(loop_factor(-order))))
    return LocalFunctional.integrate(prune(sm, LocalFunctional.integrate(image)).scale(loop_factor(order)))


def test_d_in_a_pole_coefficient_is_re_expanded_with_its_b_d(sm, one_family, store, bases):
    """The store allows ``d`` in a coefficient (the writer re-expands ``d = 4 - 2 eps``). A ``deltaS2`` stored at
    ``(0, -2)`` as ``(d/4) X`` is ``X/eps^2 - X/(2 eps)``: its ``b_d`` entry, stored at ``(0, -2)`` only, is written in
    the parameter form from every re-expanded key of ``deltaS2`` (the ``eps^-1`` piece of ``b_d`` included); both forms
    give the store's vertex functions key by key, re-expanded, and the parameters of ``deltaS2`` are poles only."""
    gg = _restrict(one_family.entry("deltaS1").coefficient(-1), G0[0])
    pole = LocalFunctional.integrate(gg.scale(LOOP * 3 * tn.d / 4))
    small = _base_store(sm, store)
    small.add(StoreEntry("deltaS2", 2, Role.CT_SINGULAR, {-2: pole}))
    small.add(StoreEntry("bd_deltaS2", 2, Role.BREAKING, {-2: _b_d(sm, pole)}, "", "A"))
    for parameters in (False, True):
        written = write_model(sm, small, options(sm, bases, parameters))
        params = parameters_of(sm, written) if parameters else file_parameters(sm, written.data, written.reverse_map)
        counts, failures = keyed_vertex_check(sm, small, written, params)
        assert failures == [], (parameters, failures[:5])
        assert counts["nonzero"] > 0
        bd_rules = [v for v in written.data["vertex_rules"] if v["operator"] == "bd_deltaS2"]
        couplings = {c["name"]: c for c in written.data["couplings"]}
        powers = {
            p for v in bd_rules for row in v["couplings"] for c in row if c for p in couplings[c]["laurent"]["terms"]
        }
        assert {"-2", "-1"} <= powers, powers
        if parameters:
            names = [p["name"] for p in written.data["parameters"] if p["name"].startswith("C2__")]
            assert names and {n.split("__")[2] for n in names} == {"em2", "em1"}, names


def test_a_finite_part_of_the_singular_entry_is_refused(sm, one_family, store, bases):
    """``deltaS2`` stored at ``(0, -1)`` as ``(d/4) X`` has a finite part ``-X/2`` once ``d`` is re-expanded. The
    parameter form gives ``deltaS<l>`` the pole keys of ``C<l>`` and ``DeltaS<l>`` the others (``C2__<alpha>__e0``):
    refused, naming the entry and the key, with and without ``DeltaS2`` (no collision of parameter names); today's
    form writes it."""
    gg = _restrict(one_family.entry("deltaS1").coefficient(-1), G0[0])
    finite = _restrict(one_family.entry("DeltaS1").coefficient(0), G0[0])
    for with_finite in (False, True):
        small = _base_store(sm, store)
        small.add(
            StoreEntry("deltaS2", 2, Role.CT_SINGULAR, {-1: LocalFunctional.integrate(gg.scale(LOOP * tn.d / 4))})
        )
        if with_finite:
            small.add(StoreEntry("DeltaS2", 2, Role.CT_FINITE, {0: LocalFunctional.integrate(finite.scale(LOOP))}))
        write_model(sm, small, options(sm, bases, False))
        with pytest.raises(WriterError, match=r"deltaS2: keys \[\(0, 0\)\] after d = 4 - 2 eps is re-expanded"):
            write_model(sm, small, options(sm, bases, True))


def test_a_b_d_entry_that_is_not_b_d_of_its_source_is_refused(sm, store, bases):
    """The rules of ``bd_deltaS2`` are written from the parameters of ``deltaS2``: a stored ``bd_deltaS2`` that is not
    ``b_d deltaS2`` (here twice it) is refused naming the entry; ``b_d deltaS2`` itself is accepted and gives the
    store's vertex functions with the marker ``BDPOLE`` on every rule."""
    source = store.entry("deltaS2")
    for factor in (1, 2):
        small = _base_store(sm, store)
        small.add(source)
        bd = {key: LocalFunctional.integrate(_b_d(sm, source.coefficient(key)).scale(factor)) for key in source.keys}
        small.add(StoreEntry("bd_deltaS2", 2, Role.BREAKING, bd, "", "A"))
        if factor == 2:
            with pytest.raises(
                WriterError, match="bd_deltaS2: the coefficient of eta.0 eps.-2 .* not that of b_d deltaS2"
            ):
                write_model(sm, small, options(sm, bases, True))
            continue
        written = write_model(sm, small, options(sm, bases, True))
        _, failures = keyed_vertex_check(sm, small, written, parameters_of(sm, written))
        assert failures == []
        rules = [v for v in written.data["vertex_rules"] if v["operator"] == "bd_deltaS2"]
        assert rules and all(dict(written.reverse_map.vertex(v["name"]).orders).get("BDPOLE") == 1 for v in rules)


def test_a_non_hermitian_ghost_zero_entry_is_refused(sm, one_family, store, bases):
    """The parameter form writes real coordinates and hermitian ``"self"`` matrices at ghost number 0: an entry that is
    not hermitian (``(1 + i) X`` on the gluon two-point class) is refused, naming the entry, the class and its
    operators; today's form writes it as stored."""
    gg = _restrict(one_family.entry("deltaS1").coefficient(-1), G0[0])
    small = _base_store(sm, store)
    small.add(StoreEntry("deltaS2", 2, Role.CT_SINGULAR, {-1: LocalFunctional.integrate(gg.scale(LOOP * (1 + tn.I)))}))
    write_model(sm, small, options(sm, bases, False))
    with pytest.raises(WriterError, match=r"deltaS2, key \(0, -1\): the coefficient is not hermitian .*G_G_b1"):
        write_model(sm, small, options(sm, bases, True))


_HISTORY = """
import gzip, hashlib, sys
from hepkit_renorm import builtin_model
from hepkit_renorm.bases import all_order_basis
history = sys.argv[1]
if history == "toy first":
    all_order_basis(builtin_model("toy_flavour"), 0)
sm = builtin_model("sm_one_family")
if history == "tree first":
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.orders import feynman_gauge
    from hepkit_renorm.output import WriterOptions, tree_model
    tree_model(sm, WriterOptions(schema="v2", substitutions=feynman_gauge(sm)), brst=BRST(sm))
from conftest import DATA
from test_output_orders import order_two_store
from hepkit_renorm.orders import feynman_gauge
from hepkit_renorm.output import WriterOptions, insertion_model
from hepkit_renorm.store import OrderStore
store = order_two_store(sm, OrderStore.from_json(sm, gzip.open(DATA / "sm_one_family_store.json.gz").read().decode()))
bases = {
    0: all_order_basis(sm, 0, classes=[("G", "G"), ("Q", "Qbar"), ("G", "Q", "Qbar")]),
    1: all_order_basis(sm, 1, classes=[("gh_G", "Q", "Qbar")]),
}
opt = WriterOptions(schema="v2", substitutions=feynman_gauge(sm), coefficient_parameters=True, bases=bases)
text = insertion_model(sm, store, opt).json_string()
print(hashlib.sha256(text.encode()).hexdigest())
"""


def test_parameter_form_does_not_depend_on_the_process_history():
    """The insertion model of the synthetic store in the parameter form (with the classes ``Q Qbar`` and ``G Q Qbar``,
    whose basis definitions carry two Kronecker deltas, and the auxiliary ``Lambda2``) has the same bytes written in a
    fresh process, after the version-2 tree model (which changes Symbolica's symbol order and, with it, the dummy
    labels of the canonical densities) and after the toy's all-order basis: the basis definitions and origins and the
    auxiliary coefficients are printed with history-independent labels."""
    tests = Path(__file__).parent
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(tests.parent), str(tests)]))
    runs = [
        subprocess.Popen(
            [sys.executable, "-c", _HISTORY, history], cwd=tests.parent, env=env, text=True, stdout=subprocess.PIPE
        )
        for history in ("fresh", "tree first", "toy first")
    ]
    digests = [run.communicate()[0].strip().splitlines()[-1] for run in runs]
    assert all(run.returncode == 0 for run in runs)
    assert len(set(digests)) == 1, digests
