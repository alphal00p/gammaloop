"""The order-1 entries of the two-loop toy (report 02_method sec:m-beyond), derived by the package's own pieces on the
class ``(F, gh_X)`` of the subgraph (:mod:`toy_two_loop.model`), compared with the exact oracle
(:mod:`toy_two_loop.oracle`, run at test time); the oracle's own two-loop numbers, per graph and unprojected; and the
absolute constants between the two (units, constants and conventions: :mod:`toy_two_loop`, "Conventions").

Ratios on samples (the first tests) see neither a common factor nor a sign; the tests "absolute" fit the package's
values exactly (complex rationals, both embeddings of ``i``) and compare them with the oracle times the derived
constant, at three coupling sets (:data:`COUPLINGS`): a factor 2 or a sign flip anywhere fails them.
"""

from __future__ import annotations

import functools
from fractions import Fraction

import numpy as np
import pytest
import sympy as sp
from symbolica import AtomType, Expression

from hepkit_renorm import tensors as tn
from hepkit_renorm.brst import BRST
from hepkit_renorm.exact import default_field
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.functional import Density, LocalFunctional, Occurrence
from hepkit_renorm.laurent import Readout
from hepkit_renorm.linalg import solve, split_gaussian
from hepkit_renorm.orders import loop_factor
from hepkit_renorm.store import Role, StoreEntry
from toy_two_loop import model as toy
from toy_two_loop.oracle import PB2, PH2, PIECES, toy_reference

pytestmark = pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")

SAMPLES = 6

COUPLINGS = (
    dict(toy.VALUES),
    {**toy.VALUES, "gF": Fraction(3), "gA": Fraction(11), "gB": Fraction(2), "gD": Fraction(5)},
    {**toy.VALUES, "gF": Fraction(7), "gA": Fraction(2), "gB": Fraction(13), "gD": Fraction(3)},
)
"""Three coupling sets (:data:`toy_two_loop.model.VALUES` first): every constant is checked on each."""

Values = dict[tuple[int, int], dict[str, tuple[Fraction, Fraction]]]
"""``{(r, k): {structure: (re, im)}}``: keys as exact complex rationals per structure."""


@pytest.fixture(scope="module")
def order1():
    return toy.derive_order1()


@pytest.fixture(scope="module")
def reference():
    return toy_reference()


def _structure(order1, head: str, coefficient) -> LocalFunctional:
    """``coefficient head(mu, nu) gh_X d_mu d_nu F``: the momentum structure ``k^2`` (``head`` = ``g``), ``kbar^2``
    or ``khat^2`` of the class of the subgraph (``k`` the momentum of ``F``), ``coefficient`` a rational number."""
    tab = order1.model.fields
    mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    q = Fraction(str(coefficient))
    c = tn.HEADS[head](mu, nu) * Expression.num(q.numerator) / Expression.num(q.denominator)
    return LocalFunctional.integrate(Density.monomial(tab, c, Occurrence(toy.GHOST), Occurrence("F", (), (mu, nu))))


def _fingerprint(order1, dimension: int, salt: int = 7):
    fp = order1.context.fingerprinter(default_field(), dimension)
    return fp, fp.samples(list(toy.SUBGRAPH_CLASS), SAMPLES, salt)


def _ratios(a: np.ndarray, b: np.ndarray, p: int) -> set[int]:
    a, b = np.asarray(a, dtype=object) % p, np.asarray(b, dtype=object) % p
    assert all(int(x) for x in b), "the reference vanishes on a sample"
    return {int(x) * pow(int(y), -1, p) % p for x, y in zip(a, b)}


def _unit(model, metric: str, other: str) -> LocalFunctional:
    """``metric(mu, nu) gh_X d_mu d_nu other`` (vertex function ``V(metric gh_X dd other)``)."""
    mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    return LocalFunctional.integrate(
        Density.monomial(model.fields, tn.HEADS[metric](mu, nu), Occurrence(toy.GHOST), Occurrence(other, (), (mu, nu)))
    )


def _fit(model, values: dict, structures: dict, cls, data_of) -> Values:
    """The data ``data_of(fp, samples) -> {(r, k): values}`` as exact complex rationals on the vertex functions of
    ``structures`` (``{name: functional}``) in ``D = 6``, the parameters at ``values``; both embeddings of ``i``; the
    solution must be unique."""
    field = default_field()
    per_sign = {}
    for sign in (1, -1):
        fp = Fingerprinter(model, field, 6, seed=23, values=values, i_sign=sign)
        smp = fp.samples(list(cls), len(structures) + 4, salt=29)
        a = np.stack([fp.functional(f, smp) for f in structures.values()], axis=1)
        per_sign[sign] = {rk: solve(a, v, field, require_unique=True) for rk, v in data_of(fp, smp).items()}
    out: Values = {}
    for rk, plus in per_sign[1].items():
        re, im = split_gaussian(plus, per_sign[-1][rk], field)
        per = {
            name: (field.reconstruct(int(re[j])), field.reconstruct(int(im[j])))
            for j, name in enumerate(structures)
            if re[j] or im[j]
        }
        if per:
            out[rk] = per
    return out


def _times(keys: dict, re: Fraction, im: Fraction, names: dict[str, str]) -> Values:
    """Oracle keys ``{(r, k): {oracle structure: sympy rational}}`` times ``re + i im``, structures renamed."""
    return {
        rk: {names[s]: (re * Fraction(str(v)), im * Fraction(str(v))) for s, v in per.items()}
        for rk, per in keys.items()
    }


OUTER = {"pb2": "gbar", "ph2": "ghat"}
"""The oracle's structures of the class ``(E, gh_X)`` -> the package's ``V(gbar gh_X dd E)``, ``V(ghat gh_X dd E)``."""


def _outer(model) -> dict:
    return {"gbar": _unit(model, "gbar", "E"), "ghat": _unit(model, "ghat", "E")}


def _class_data(computer, cls):
    return lambda fp, smp: dict(computer.laurent(cls, fp, smp).coefficients)


@functools.lru_cache(maxsize=None)
def _order1_at(items: tuple) -> toy.Order1:
    """:func:`toy_two_loop.model.derive_order1` at the coupling set ``dict(items)`` (cached)."""
    return toy.derive_order1(values=dict(items))


# ---------------------------------------------------------------------------------------------- order 1, ratios
def test_subgraph_class_holds_the_bubble_of_degree_two(order1):
    """One graph in ``(F, gh_X)`` at order 1: the ``H H`` bubble between ``D`` and ``C``, symmetry factor 1/2, Wick
    sign +1, degree 2 (the actual dimensions of the rules, couplings dimensionless), and the back-end returns exactly
    the keys ``c[0, 1]`` and ``c[1, 1]``."""
    enum, recs = order1.data.computer.records(toy.SUBGRAPH_CLASS)
    assert len(recs) == 1
    (graph,) = recs
    names = sorted(enum.families[f].name for f, _ in enum.topologies[0].vertices)
    assert names == ["DeltaToy", "S0"]
    assert sorted(p.fields for p in graph.propagators) == [("H", "H"), ("H", "H")]
    assert graph.symmetry_factor == Fraction(1, 2)
    assert graph.grassmann_sign(order1.model.fields) == 1
    assert graph.superficial_degree(order1.model.fields) == 2
    fp, smp = _fingerprint(order1, 6)
    lau = order1.data.computer.laurent(toy.SUBGRAPH_CLASS, fp, smp)
    assert sorted(k for k, v in lau.coefficients.items() if np.any(np.asarray(v) % fp.field.p)) == [(0, 1), (1, 1)]


def test_pole_and_kf11_equal_the_oracle_up_to_one_constant(order1, reference):
    """``pole(1)`` and ``kf(1, 1)`` of the class data, raw and localised, equal the oracle's ``N0 = e0 khat^2``
    and ``N1 = -2 c3 k^2`` times one common non-zero constant (ratio on samples; the constant itself:
    :func:`test_order1_constant_is_two_gf_gd_absolute`). Cited (report 02_method sec:m-beyond, the check of the toy
    graph: ``K_f T_2 gamma = (khat^2/3 + eta k^2/6)/eps``, in the oracle's units): ``e0 = 1/3``, ``n1 = 1/6``."""
    assert (reference.e0, reference.n1) == (sp.Rational(1, 3), sp.Rational(1, 6))
    o0 = _structure(order1, "ghat", reference.e0)
    o1 = _structure(order1, "g", reference.n1)
    ctx = order1.context
    found = set()
    for dimension in (6, 8):
        fp, smp = _fingerprint(order1, dimension)
        p = fp.field.p
        v0, v1 = fp.functional(o0, smp), fp.functional(o1, smp)
        raw0 = order1.data.values(Readout.pole(1), toy.SUBGRAPH_CLASS, fp, smp)
        raw1 = order1.data.values(Readout.kf(1, 1), toy.SUBGRAPH_CLASS, fp, smp)
        loc0 = fp.functional(order1.n0.functional(ctx), smp)
        loc1 = fp.functional(order1.n1.functional(ctx), smp)
        for x, y in ((raw0, v0), (raw1, v1), (loc0, v0), (loc1, v1)):
            found |= _ratios(x, y, p)
    assert len(found) == 1 and 0 not in found, found


def test_pole_is_purely_hatted_and_n1_is_full(order1):
    """``N0`` lives on ``khat^2`` only (zero on four-dimensional samples), ``N1`` on the full ``k^2`` (barred and
    hatted parts equal): the localised forms."""
    simp = order1.model.simplifier()
    n0 = order1.n0.functional(order1.context)
    n1 = order1.n1.functional(order1.context)
    assert not n0.is_zero() and n0.physical(simp).is_zero()
    bar, hat = n1.physical(simp), n1.evanescent(simp)
    assert not bar.is_zero() and not hat.is_zero()
    fp, smp = _fingerprint(order1, 6)
    p = fp.field.p
    ratio = _ratios(
        fp.functional(LocalFunctional.integrate(bar), smp), fp.functional(_structure(order1, "gbar", 1), smp), p
    )
    ratio_hat = _ratios(
        fp.functional(LocalFunctional.integrate(hat), smp), fp.functional(_structure(order1, "ghat", 1), smp), p
    )
    assert ratio == ratio_hat and len(ratio) == 1


def test_physical_n1_is_the_barred_part_and_b_of_the_restoring_term(order1):
    """``localise(Readout.finite(), physical=True)`` in four dimensions is ``P N1`` (the barred part of ``N1``), and
    the toy's ``DeltaS1`` satisfies ``b DeltaS1 = -P N1`` (and ``b_d DeltaS1 = b DeltaS1``: it is barred)."""
    ctx, brst = order1.context, order1.brst
    simp = order1.model.simplifier()
    pn1 = order1.pn1.functional(ctx)
    bar = LocalFunctional.integrate(order1.n1.functional(ctx).physical(simp))
    b = LocalFunctional.integrate(brst.b(order1.restoring))
    b_d = LocalFunctional.integrate(brst.b_d(order1.restoring))
    for dimension in (4, 6):
        fp, smp = _fingerprint(order1, dimension, salt=11)
        p = fp.field.p
        vp = fp.functional(pn1, smp) % p
        assert np.any(vp)
        assert np.array_equal(vp, fp.functional(bar, smp) % p)
        assert not np.any((fp.functional(b, smp) + vp) % p)
        assert not np.any((fp.functional(b_d, smp) + vp) % p)


def _unscaled(entry, key) -> LocalFunctional:
    """The coefficient ``key`` of an entry with the loop factor removed."""
    return LocalFunctional.integrate(entry.coefficient(key).scale(loop_factor(1) ** -1))


def test_entries_are_written_as_order_entries_writes_them(order1):
    """``bd_deltaS1 = -N0/eps`` and ``bd_DeltaS1 = b_d DeltaS1 = -P N1`` (bookkeeping A), ``hatDelta1 = Evan N1``
    (bookkeeping B), each with the loop factor ``1/(16 pi^2)``, role ``breaking``, loop order 1."""
    ctx = order1.context
    simp = order1.model.simplifier()
    names = [(e.name, e.loop_order, e.role, e.bookkeeping, e.keys) for e in order1.entries]
    assert names == [
        ("bd_deltaS1", 1, Role.BREAKING, "A", ((0, -1),)),
        ("bd_DeltaS1", 1, Role.BREAKING, "A", ((0, 0),)),
        ("hatDelta1", 1, Role.BREAKING, "B", ((0, 0),)),
    ]
    targets = {
        "bd_deltaS1": ((0, -1), LocalFunctional.integrate(order1.n0.functional(ctx).scale(-1))),
        "bd_DeltaS1": ((0, 0), LocalFunctional.integrate(order1.pn1.functional(ctx).scale(-1))),
        "hatDelta1": ((0, 0), LocalFunctional.integrate(order1.n1.functional(ctx).evanescent(simp))),
    }
    for name, (key, target) in targets.items():
        got = _unscaled(order1.entry(name), key)
        for dimension in (4, 6, 8):
            fp, smp = _fingerprint(order1, dimension, salt=13)
            p = fp.field.p
            assert np.array_equal(fp.functional(got, smp) % p, fp.functional(target, smp) % p), (name, dimension)


def test_hat_delta1_is_purely_hatted_and_equals_evan_n1(order1, reference):
    """``hatDelta1`` has no four-dimensional part, equals ``Evan N1`` (from ``match_remainder``) and is the oracle's
    ``Evan N1 = -2 c3 khat^2`` times the constant of :func:`test_pole_and_kf11_equal_the_oracle_up_to_one_constant`."""
    simp = order1.model.simplifier()
    hat = _unscaled(order1.entry("hatDelta1"), (0, 0))
    assert not hat.is_zero()
    assert hat.physical(simp).is_zero()
    split = hat.split_lorentz(simp).expr.expand()
    terms = list(split) if split.get_type() == AtomType.Add else [split]
    assert terms and all(tn.is_evanescent(t) for t in terms)
    remainder = order1.remainder.functional()
    fp, smp = _fingerprint(order1, 6, salt=17)
    p = fp.field.p
    assert np.array_equal(fp.functional(hat, smp) % p, fp.functional(remainder, smp) % p)
    constant = _ratios(
        order1.data.values(Readout.pole(1), toy.SUBGRAPH_CLASS, fp, smp),
        fp.functional(_structure(order1, "ghat", reference.e0), smp),
        p,
    )
    assert _ratios(fp.functional(hat, smp), fp.functional(_structure(order1, "ghat", reference.n1), smp), p) == constant


def test_bd_delta_s1_is_barred(order1):
    """``bd_DeltaS1`` is written barred (a four-dimensional object: every metric ``gbar``, no hatted object and no
    full metric), so that inside loops it is a barred contraction (DESIGN S29); its vertex rule at order 2:
    ``test_toy_generation.py``."""
    simp = order1.model.simplifier()
    f = order1.entry("bd_DeltaS1").coefficient((0, 0))
    assert f.evanescent(simp).is_zero() and not f.is_zero()
    assert not tn.contains_head(f.expr, tn.HEADS["ghat"]) and not tn.contains_head(f.expr, tn.HEADS["g"])
    assert tn.contains_head(f.expr, tn.HEADS["gbar"])


# ---------------------------------------------------------------------------------------------- stored form
FULL_HEADS = ("g", "sp", "gamma")
BARRED_HEADS = ("gbar", "spbar", "gammabar")
HATTED_HEADS = ("ghat", "sphat", "gammahat")


def _written_form(expr: Expression) -> tuple[set[str], list[str]]:
    """The heads of the full, barred and hatted objects a stored expression contains, and its terms in which a
    Lorentz label is contracted only outside barred and hatted objects (an implicit full metric, e.g. ``d_mu X
    d_mu Y``); the expression is read as written (expanded, nothing split or simplified)."""
    heads = {h for h in FULL_HEADS + BARRED_HEADS + HATTED_HEADS if tn.contains_head(expr, tn.HEADS[h])}
    split = {tn.HEADS[h].get_name() for h in BARRED_HEADS + HATTED_HEADS}

    def carried(e: Expression) -> list[Expression]:
        if e.get_type() == AtomType.Fn and e.get_name() in split:
            return [lab for lab in tn.labels_in(e) if tn.label_space(lab) == "lorentz"]
        if e.get_type() in (AtomType.Fn, AtomType.Mul, AtomType.Add, AtomType.Pow):
            return [lab for a in e for lab in carried(a)]
        return []

    expanded = expr.expand()
    terms = list(expanded) if expanded.get_type() == AtomType.Add else [expanded]
    implicit = []
    for term in terms:
        inside = {str(lab) for lab in carried(term)}
        if any(tn.label_space(lab) == "lorentz" and str(lab) not in inside for lab in tn.labels_in(term)):
            implicit.append(str(term))
    return heads, implicit


EXPECTED_FORM = {"hatDelta1": {"ghat"}, "bd_deltaS1": {"ghat"}, "bd_DeltaS1": {"gbar"}}
"""The heads of each stored order-1 entry: ``hatDelta1 = Evan N1`` and ``bd_deltaS1 = -N0/eps`` hatted, ``bd_DeltaS1
= -P N1`` barred."""


def test_every_stored_order1_entry_is_written_hatted_or_barred(order1):
    """The STORED form of every order-1 entry, every key (``MODEL_REPRESENTATION.md`` 1.4, ``GENERAL_BOOKKEEPING.md``
    2.5): hatted objects written hatted, barred ones barred, no full object (``g``, ``sp``, ``gamma``) and no Lorentz
    label contracted outside a barred or hatted head; hence never "full minus barred". The package's rule
    derivation splits a full metric and cannot see that form (next test); the GammaLoop route inserts it as full."""
    assert sorted(e.name for e in order1.entries) == sorted(EXPECTED_FORM)
    for entry in order1.entries:
        for key in entry.keys:
            heads, implicit = _written_form(entry.coefficient(key).expr)
            assert heads == EXPECTED_FORM[entry.name], (entry.name, key, heads)
            assert not implicit, (entry.name, key, implicit)


def test_full_minus_barred_is_seen_only_in_the_stored_form(order1):
    """``hatDelta1`` written as ``r (g - gbar) gh_X dd F`` (the inadmissible form; on the GammaLoop route it is
    inserted with ``g`` full and gives ``-17/432`` instead of ``-5/432``): equal to the hatted form on every sample
    and as an order-2 vertex rule of the package (both are split into barred plus hatted), so only the stored-form
    test above can tell them apart, and it does."""
    model = order1.model
    hat = order1.entry("hatDelta1")
    coefficient = _unscaled(hat, (0, 0))
    fp, smp = _fingerprint(order1, 6, salt=19)
    p = fp.field.p
    unit = fp.functional(_unit(model, "ghat", "F"), smp)
    (r,) = _ratios(fp.functional(coefficient, smp), unit, p)
    r = fp.field.reconstruct(r)
    mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    weight = Expression.num(r.numerator) / Expression.num(r.denominator)
    wrong = LocalFunctional.integrate(
        Density.monomial(
            model.fields,
            (tn.HEADS["g"](mu, nu) - tn.HEADS["gbar"](mu, nu)) * weight,
            Occurrence(toy.GHOST),
            Occurrence("F", (), (mu, nu)),
        )
    )
    for dimension in (6, 8):
        fpd, smpd = _fingerprint(order1, dimension, salt=19)
        p = fpd.field.p
        assert np.array_equal(fpd.functional(coefficient, smpd) % p, fpd.functional(wrong, smpd) % p)
    wrong = LocalFunctional.integrate(wrong.scale(loop_factor(1)))
    mutant = StoreEntry(hat.name, hat.loop_order, hat.role, {(0, 0): wrong}, hat.description, hat.bookkeeping)
    rules = []
    for entry in (hat, mutant):
        store = toy.tree_store(model, order1.brst)
        store.add(entry)
        cc = toy.computer(model, store, 2, "B")
        (rule,) = {f.name: f for f in cc.families}["hatDelta1"].rules.values()
        rules.append(rule.value)
    assert (rules[0] - rules[1]).expand() == Expression.num(0), rules
    heads, _ = _written_form(wrong.expr)
    assert heads != EXPECTED_FORM["hatDelta1"] and "g" in heads


# ---------------------------------------------------------------------------------------------- absolute constants
@pytest.mark.parametrize("values", COUPLINGS, ids=["values", "set2", "set3"])
def test_order1_constant_is_two_gf_gd_absolute(reference, values):
    """The child's class data, fitted exactly: ``c[0, 1] = K_1 e0 V(ghat gh_X dd F)``, ``c[1, 1] = K_1 n1 V(g gh_X dd
    F)`` with ``K_1 = 2 gF gD`` (conventions of :mod:`toy_two_loop`), real; ``e0``, ``n1`` from the oracle."""
    model = toy.toy_model()
    cc = toy.computer(model, toy.tree_store(model, BRST(model)), 1)
    got = _fit(
        model,
        values,
        {"gbar": _unit(model, "gbar", "F"), "ghat": _unit(model, "ghat", "F")},
        toy.SUBGRAPH_CLASS,
        _class_data(cc, toy.SUBGRAPH_CLASS),
    )
    k1 = 2 * values["gF"] * values["gD"]
    e0, n1 = Fraction(str(reference.e0)), Fraction(str(reference.n1))
    zero = Fraction(0)
    assert got == {(0, 1): {"ghat": (k1 * e0, zero)}, (1, 1): {"gbar": (k1 * n1, zero), "ghat": (k1 * n1, zero)}}


def test_stored_entries_are_absolute(order1, reference):
    """Every stored order-1 entry is ``loop_factor(1) K_1`` times the oracle's object, exactly (values on samples in
    ``D = 4, 6, 8``, not ratios): ``hatDelta1 = K_1 n1 khat^2``, ``bd_deltaS1 = -K_1 e0 khat^2`` at ``eps^-1``,
    ``bd_DeltaS1 = -K_1 n1 kbar^2``, ``K_1 = 2 gF gD``."""
    k1 = 2 * toy.VALUES["gF"] * toy.VALUES["gD"]
    e0, n1 = Fraction(str(reference.e0)), Fraction(str(reference.n1))
    targets = {
        "hatDelta1": ((0, 0), _structure(order1, "ghat", k1 * n1)),
        "bd_deltaS1": ((0, -1), _structure(order1, "ghat", -k1 * e0)),
        "bd_DeltaS1": ((0, 0), _structure(order1, "gbar", -k1 * n1)),
    }
    for name, (key, target) in targets.items():
        got = _unscaled(order1.entry(name), key)
        for dimension in (4, 6, 8):
            fp, smp = _fingerprint(order1, dimension, salt=31)
            p = fp.field.p
            assert np.array_equal(fp.functional(got, smp) % p, fp.functional(target, smp) % p), (name, dimension)


@pytest.mark.parametrize("values", COUPLINGS, ids=["values", "set2", "set3"])
def test_cograph_is_ga_gb_times_the_oracle_absolute(reference, values):
    """The cograph of ``(E, gh_X)`` with a unit vertex ``V(m gh_X dd F)`` at order 0, for ``m`` = ``ghat``, ``gbar``,
    ``g`` (the oracle's ``khat^2``, ``kbar^2``, ``k^2``), computed by the package's one-loop back-end and fitted exactly
    on ``V(gbar gh_X dd E)``, ``V(ghat gh_X dd E)``: ``K_cog = gA gB`` times the oracle's unprojected cograph
    (:meth:`~toy_two_loop.oracle.ToyReference.cograph`), every key and both structures. An independent check of the
    oracle's one-loop tensor reduction and of its contraction keeping ``phat^2``."""
    model = toy.toy_model()
    brst = BRST(model)
    k_cog = values["gA"] * values["gB"]
    for metric, vertex in (("ghat", (1, 0, 0)), ("g", (0, 1, 0)), ("gbar", (0, 0, 1))):
        store = toy.tree_store(model, brst)
        store.add(StoreEntry("Unit", 0, Role.BREAKING, {0: _unit(model, metric, "F")}, f"unit vertex {metric}"))
        cc = toy.computer(model, store, 1)
        (graph,) = cc.records(toy.TOY_CLASS)[1]
        assert graph.loops == 1
        got = _fit(model, values, _outer(model), toy.TOY_CLASS, _class_data(cc, toy.TOY_CLASS))
        want = _times(reference.keys(reference.cograph(*vertex)), k_cog, Fraction(0), OUTER)
        assert got == want, (metric, got, want)


@pytest.mark.parametrize("values", COUPLINGS, ids=["values", "set2", "set3"])
def test_order2_constant_on_c_prime_absolute(order1, reference, values):
    """Graph (c') at order 2 through the package's own order-2 class sum (``in_order``): the class ``(E, gh_X)`` of a
    store with ``S0`` and the derived ``hatDelta1`` (no tree breaking, so (c') is its only graph), fitted exactly:
    ``K_2 = -2i gF gD gA gB`` times the oracle's (c') (:meth:`~toy_two_loop.oracle.ToyReference.graph_keys`), every
    key and both structures; ``hatDelta1`` is derived at each coupling set."""
    o1 = order1 if values == toy.VALUES else _order1_at(tuple(sorted(values.items())))
    model = o1.model
    store = toy.tree_store(model, o1.brst, breaking=False)
    store.add(o1.entry("hatDelta1"))
    cc = toy.computer(model, store, 2, "B")
    recs = cc.records(toy.TOY_CLASS)[1]
    assert [g.loops for g in recs] == [1]
    got = _fit(model, values, _outer(model), toy.TOY_CLASS, _class_data(cc, toy.TOY_CLASS))
    k2 = 2 * values["gF"] * values["gD"] * values["gA"] * values["gB"]
    assert got == _times(reference.graph_keys("(c')"), Fraction(0), -k2, OUTER)


# ---------------------------------------------------------------------------------------------- the oracle's numbers
def test_the_oracle_checks_hold(reference):
    """The oracle's own identities, computed now (its printed checks): (1) ``S_A = S_B`` at ``eta = eps`` through
    ``eps^0``; (2) ``P_phys S_B`` has no ``eta^0`` term; (3) the B readout ``sum_r c[r, r]`` equals the exact finite
    part at ``eta = eps``; (5) ``A - B`` at fixed ``eta`` is the cograph with ``(eta/eps - 1) N1``, the barred and
    hatted parts inserted separately, and vanishes at ``eta = eps``."""
    ns, eta = reference.namespace, reference.eta
    eps, cog, c3 = ns["EPS"], ns["cog"], ns["c3"]
    s_a, s_b = ns["S_A"](eps), ns["S_B"](eps)
    assert all(sp.simplify((s_a - s_b).coeff(k)) == 0 for k in range(-3, 2)), reference.checks()
    s_be = ns["S_B"](eta)
    assert all(sp.expand(s_be.coeff(k)).coeff(eta, 0) == 0 for k in range(-3, 2)), reference.checks()
    read_b = sum(s_be.coeff(-r).coeff(eta, r) for r in range(1, 4))
    assert sp.simplify(read_b - s_a.coeff(0)) == 0, reference.checks()
    s_ae = ns["S_A"](eta)
    predicted = cog(0, 0, 2 * c3, eta) - cog(0, 2 * c3 * eta * eps.inv(), 0, eta) + cog(2 * c3, 0, 0, eta)
    assert all(sp.simplify((s_ae - s_be - predicted).coeff(k)) == 0 for k in range(-3, 1)), reference.checks()


def test_the_oracle_gives_the_reports_numbers(reference):
    """Cited: report 02_method sec:m-beyond, the check of the toy graph (oracle's units: Euclidean, ``d^dk /
    pi^(d/2)``, coefficient of ``pbar^2``, ``L = log p^2``): the tagged coefficients of ``P_phys S_B`` are ``1/72``
    at ``eta/eps^2`` and ``-5/432`` at ``eta/eps`` and there is no other pole; ``-5/432`` is the exact finite part of
    the sum at ``eta = eps``; in A at fixed ``eta`` the coefficient of ``eta/eps`` is ``(L + gammaE)/12 - 89/432`` and
    its readout misses the exact value by ``(L + gammaE)/12 - 7/36``."""
    ns, eta = reference.namespace, reference.eta
    log, gamma_e = reference.log, reference.gamma_e
    s_be = ns["S_B"](eta)
    poles = {}
    for k in (1, 2, 3):
        for (r,), v in sp.Poly(sp.expand(s_be.coeff(-k)), eta).terms():
            if v != 0:
                poles[(r, k)] = v
    assert poles == {(1, 2): sp.Rational(1, 72), (1, 1): sp.Rational(-5, 432)}
    exact = sp.expand(ns["S_A"](ns["EPS"]).coeff(0))
    assert exact == sp.Rational(-5, 432)
    s_ae = ns["S_A"](eta)
    a_coefficient = sp.expand(s_ae.coeff(-1)).coeff(eta, 1)
    assert sp.expand(a_coefficient - ((log + gamma_e) / 12 - sp.Rational(89, 432))) == 0
    read_a = sum(sp.expand(s_ae.coeff(-r)).coeff(eta, r) for r in range(1, 4))
    assert sp.expand(read_a - exact - ((log + gamma_e) / 12 - sp.Rational(7, 36))) == 0


@pytest.mark.parametrize("piece", sorted(PIECES))
def test_unprojected_pieces_project_to_the_oracles_own(reference, piece):
    """Every unprojected piece at ``pb2 = 1``, ``ph2 = 0`` (``P_phys``) is the oracle's own function: ``graph``,
    ``cog`` with the vertices of the child, of ``hatDelta1``, ``bd_deltaS1`` and ``bd_DeltaS1``, ``S_A``, ``S_B``."""
    ns, eta = reference.namespace, reference.eta
    eps, cog, e0, c3 = ns["EPS"], ns["cog"], ns["e0"], ns["c3"]
    inv = eps.inv()
    own = {
        "(a) bare": ns["graph"](eta),
        "(a) child": cog(-e0 * inv, 2 * c3 * eta * inv, 0, eta),
        "(a)": ns["graph"](eta) + cog(-e0 * inv, 2 * c3 * eta * inv, 0, eta),
        "(c')": cog(-2 * c3, 0, 0, eta),
        "S_B": ns["S_B"](eta),
        "(c) bd_deltaS1": cog(-e0 * inv, 0, 0, eta),
        "(c) bd_DeltaS1": cog(0, 0, 2 * c3, eta),
        "S_A": ns["S_A"](eta),
    }[piece]
    mine = reference.unprojected(piece)
    for k in range(-3, 2):
        projected = sp.expand(mine.get(k, 0)).subs({PB2: 1, PH2: 0})
        assert sp.simplify(projected - own.coeff(k)) == 0, (piece, k)


def test_per_graph_keys_of_bookkeeping_b(reference):
    """Per graph, unprojected (:meth:`~toy_two_loop.oracle.ToyReference.graph_keys`): the poles of (a) with its child
    in place and of (c') are local (rational: no ``L``, no ``gammaE``) in both structures, (a) alone is not, and
    ``(a) + (c') = S_B`` key by key; at ``pb2`` the sum is the report's (previous test), at ``ph2`` it keeps its
    ``eta^0`` keys (``P_phys`` removes them)."""
    a, c_prime, s_b = (reference.graph_keys(g) for g in ("(a)", "(c')", "S_B"))
    for keys in (a, c_prime, s_b):
        assert keys and all(v.is_Rational for per in keys.values() for v in per.values()), keys
    bare = reference.graph_keys("(a) bare")
    assert any(not v.is_Rational for per in bare.values() for v in per.values())
    total: dict = {}
    for keys in (a, c_prime):
        for rk, per in keys.items():
            for s, v in per.items():
                total[rk, s] = total.get((rk, s), 0) + v
    assert {x: v for x, v in total.items() if v != 0} == {(rk, s): v for rk, per in s_b.items() for s, v in per.items()}
    assert {rk: per["pb2"] for rk, per in s_b.items() if "pb2" in per} == {
        (1, 2): sp.Rational(1, 72),
        (1, 1): sp.Rational(-5, 432),
    }
    assert any(r == 0 for (r, _), per in s_b.items() if "ph2" in per)
