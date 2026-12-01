"""The order-l step and the order store it leaves for order l + 1 (hepkit_renorm.orders), on the toy model of
test_matching.py (fast); the Standard-Model store and model file are tested in test_sm_gates.py (slow). The tree side
of order 2 (V25) on chiral QED and ``Sq2`` on the one-family store (slow) are at the end; the bookkeeping-B*
remainders and their checks are in test_remainders.py."""

from fractions import Fraction

import pytest
from symbolica import Expression
from test_matching import TOY, equal_external, q

from hepkit_renorm import Density, LocalFunctional, Occurrence, model_from_dict
from hepkit_renorm.bases import shift_gauge_sources
from hepkit_renorm.brst import BRST
from hepkit_renorm.matching import FunctionalData, OrderContext, field_directions
from hepkit_renorm.orders import counterterm_model, loop_factor, order_entries, prune, run_order, update_store
from hepkit_renorm.store import OrderStore, Role, StoreEntry, tree_store


@pytest.fixture(scope="module")
def toy():
    return model_from_dict(TOY)


@pytest.fixture(scope="module")
def brst(toy):
    return BRST(toy)


@pytest.fixture(scope="module")
def result(toy, brst):
    ctx = OrderContext(toy, brst=brst)
    gx, gy = toy.param("gx"), toy.param("gy")
    dirs = {d.name: d.functional for d in field_directions(toy, brst.action)}
    C = LocalFunctional.integrate(
        dirs["Z[X]"].scale(q(3, 2) * gx**2)
        + dirs["Z[gh_X]"].scale(gx**2)
        + ctx.singular.evanescent[0].functional.scale(-(gx**2))
    )
    vertex = next(e for e in ctx.Q.elements if set(e.leg_class) == {"P", "Pbar", "Y"})
    X = LocalFunctional.integrate(brst.b(vertex.functional).scale(-(gx**2) * gy))
    data = FunctionalData(brst, counterterm=C, breaking=X)
    return run_order(ctx, data, data), vertex


def test_run_order(result):
    res, vertex = result
    assert res.order == 1 and res.poles.holds and res.breaking.closed and not res.breaking.anomaly.anomalous
    assert res.restoring.unique and set(res.restoring.nonzero()) == {vertex.name}


def test_store_entries_and_bookkeeping(toy, brst, result):
    res, _ = result
    entries = order_entries(res)
    by = {e.name: e for e in entries}
    assert list(by) == ["deltaS1", "DeltaS1", "bd_deltaS1", "bd_DeltaS1"]
    assert by["deltaS1"].role is Role.CT_SINGULAR and by["deltaS1"].powers == (-1,)
    assert by["DeltaS1"].role is Role.CT_FINITE and by["DeltaS1"].powers == (0,)
    assert by["bd_deltaS1"].bookkeeping == by["bd_DeltaS1"].bookkeeping == "A"
    store = update_store(tree_store(toy, brst), res)
    assert [e.name for e in store.entries(bookkeeping="B")] == ["S0", "Delta1", "deltaS1", "DeltaS1"]
    assert len(store.entries(bookkeeping="A")) == 6 and len(store.entries(max_loop_order=0)) == 2
    back = OrderStore.from_json(toy, store.to_json())
    assert [e.bookkeeping for e in back] == [e.bookkeeping for e in store]
    # the loop factor is written out: deltaS1 = (1/(16 pi^2)) C / eps
    lf = loop_factor(1)
    c = LocalFunctional.integrate(by["deltaS1"].coefficient(-1).scale(1 / lf))
    assert equal_external(toy, c, res.singular.functional(), (6,))
    # entries of one bookkeeping only
    entry = StoreEntry("x", 1, Role.BREAKING, {0: by["bd_DeltaS1"].coefficient(0)}, "", "B")
    assert entry.bookkeeping == "B"
    with pytest.raises(ValueError):
        StoreEntry("x", 1, Role.BREAKING, {0: by["bd_DeltaS1"].coefficient(0)}, "", "C")


def test_prune_removes_cancelling_classes(toy, brst):
    """b_d of the shifted gauge source has auxiliary-field terms that cancel (-d b + d b); prune drops the class."""
    labels = toy.slot_labels("gh_X")
    src = toy.fields["X"].source
    mu = toy.slot_labels(src)[0]
    rho = LocalFunctional.integrate(
        Density.monomial(toy.fields, 1, Occurrence(src, (mu,) + labels), Occurrence("gh_X", labels, (mu,)))
    )
    image = LocalFunctional.integrate(brst.b_d(shift_gauge_sources(toy, rho)))
    aux = [c for c in image.leg_classes() if "b_X" in c]
    assert aux
    assert not [c for c in prune(toy, image).leg_classes() if "b_X" in c]


def test_counterterm_model_loads(toy, brst, result):
    res, _ = result
    written = counterterm_model(toy, update_store(tree_store(toy, brst), res))
    ops = {v["operator"] for v in written.data["vertex_rules"]}
    assert {"S0", "Delta1", "deltaS1", "DeltaS1", "bd_deltaS1", "bd_DeltaS1"} <= ops
    assert len(written.load().vertex_rules) == len(written.data["vertex_rules"])
    # squared momenta are written with two dummies and a metric, never as a repeated factor P(d,k)*P(d,k)
    import re

    for lz in written.data["lorentz_structures"]:
        factors = re.findall(r"P\(dummy\(\d+\),\d+\)", lz["structure"])
        assert len(factors) == len(set(factors)), lz["structure"]


# ---------------------------------------------------------------------------------------------- order l >= 2 (remainders)
QED_SPEC = {
    "name": "chiral_qed",
    "gauge": {"X": {"group": "U(1)", "coupling": "e"}},
    "fermions": {"P": {"chirality": "L", "X": "1"}, "N": {"chirality": "R", "X": "1"}},
    "gauge_fixing": {"kind": "linear_covariant", "xi": "xi"},
}


def _random_combination(rng, elements, dependent_on_d: bool) -> LocalFunctional:
    """``sum_alpha c_alpha E_alpha`` with small random rationals (``c_alpha = a + b d`` when ``dependent_on_d``)."""
    from hepkit_renorm import tensors as tn

    total = Density(elements[0].functional.fields)
    for e in elements:
        a = q(rng.randint(-5, 5), rng.randint(1, 4))
        c = a + q(rng.randint(-3, 3), rng.randint(1, 3)) * tn.d if dependent_on_d else a
        total = total + e.functional.scale(c)
    return LocalFunctional.integrate(total)


def _taylor_in_d(fp, f: LocalFunctional, smp, power: int, degree: int = 3) -> list[int]:
    """The coefficient of ``(d - 4)^power`` of the vertex function of ``f`` on ``smp`` (mod p), from ``f`` evaluated
    with ``d`` replaced by ``4, 5, ..., 4 + degree`` (Lagrange interpolation; an expansion independent of
    ``orders.tree_series``)."""
    from hepkit_renorm import tensors as tn

    p = fp.field.p
    xs = list(range(degree + 1))
    vals = [
        [int(v) % p for v in fp.functional(LocalFunctional(f.fields, f.expr.replace(tn.d, Expression.num(4 + x))), smp)]
        for x in xs
    ]
    # Newton -> monomial coefficients in t = d - 4, exactly mod p
    out = []
    for s in range(smp.n):
        ys = [vals[i][s] for i in xs]
        coeffs = [0] * (degree + 1)
        for i in xs:
            # Lagrange basis l_i(t) = prod_{j != i} (t - x_j)/(x_i - x_j), expanded
            poly = [1]
            denom = 1
            for j in xs:
                if j == i:
                    continue
                poly = [(a - j * b) % p for a, b in zip([0] + poly, poly + [0])]
                denom = denom * (i - j) % p
            scale = ys[i] * pow(denom, p - 2, p) % p
            for m, c in enumerate(poly):
                coeffs[m] = (coeffs[m] + scale * c) % p
        out.append(coeffs[power] if power < len(coeffs) else 0)
    return out


def test_tree_finite_against_an_independent_expansion():
    """V25: ``tree_finite(2, store, brst)``, the ``eps^0`` coefficient of ``V_{b_d deltaS^(2)} + V_{[S_q(C)]^(2)}``
    with ``d = 4 - 2 eps``, equals the expansion recomputed here from the ``d``-dependence of the vertex functions
    (interpolation in ``d``; ``f(4 - 2 eps) eps^s`` at ``eps^e`` is ``(-2)^(e-s)`` times the coefficient of ``(d -
    4)^(e-s)``), in ``D = 4, 6``, on chiral QED with random ``C1``, ``DeltaS1`` and a ``d``-dependent ``C2 = {eps^-2,
    eps^-1}``; so are the pole coefficients ``eps^-2``, ``eps^-1`` of :func:`tree_series` (physics review F3: there the
    ``[S_q(C)]^(2)`` pieces are non-zero, so a tree side without them differs). Negative controls: ``b_d`` taken at ``d
    = 4`` differs at ``eps^0``; the expansion without ``S_q`` differs at a pole."""
    import random

    from hepkit_renorm.exact import default_field
    from hepkit_renorm.orders import tree_finite, tree_series
    from hepkit_renorm.quadratic import quadratic_pieces

    model = model_from_dict(QED_SPEC)
    brst = BRST(model)
    ctx = OrderContext(model, brst=brst)
    rng = random.Random(25)
    sing = list(ctx.singular.elements)
    C1 = _random_combination(rng, sing, False)
    DS1 = _random_combination(rng, [e for e in ctx.Q.elements if not any("src" in x for x in e.leg_class)], False)
    C22, C21 = _random_combination(rng, sing, True), _random_combination(rng, sing, True)
    lf1, lf2 = loop_factor(1), loop_factor(2)
    store = tree_store(model, brst)
    store.target = 2
    store.add(StoreEntry("deltaS1", 1, Role.CT_SINGULAR, {-1: LocalFunctional.integrate(C1.scale(lf1))}))
    store.add(StoreEntry("DeltaS1", 1, Role.CT_FINITE, {0: LocalFunctional.integrate(DS1.scale(lf1))}))
    store.add(
        StoreEntry(
            "deltaS2",
            2,
            Role.CT_SINGULAR,
            {-2: LocalFunctional.integrate(C22.scale(lf2)), -1: LocalFunctional.integrate(C21.scale(lf2))},
        )
    )
    got = {0: tree_finite(2, store, brst)}
    series = tree_series(2, store, brst, upto=0)
    assert series.upto == 0
    got.update({e: series.get(e, LocalFunctional(model.fields)) for e in (-2, -1)})
    # the independent pieces: b_d C2_j at eps^-j, and [S_q(C)]^(2) at eps^e, all without the loop factor
    bd = [(LocalFunctional.integrate(brst.b_d(C22)), -2), (LocalFunctional.integrate(brst.b_d(C21)), -1)]
    sq = [(LocalFunctional.integrate(f.scale(1 / lf2)), e) for e, f in quadratic_pieces(store, 2, brst).items()]
    pieces = bd + sq
    assert any(tn_d_in(f) for f, e in pieces if e < 0)  # the expansion has something to do
    assert any(e < 0 and not f.is_zero() for f, e in sq)  # S_q has pole pieces
    field = default_field()
    p = field.p
    point = OrderContext(model, brst=brst, fixed={"e": Fraction(3, 2), "xi": Fraction(1)})

    def expansion(parts, fp, smp, e: int) -> list[int]:
        want = [0] * smp.n
        for f, shift in parts:
            if e - shift < 0:
                continue
            coeff = _taylor_in_d(fp, f, smp, e - shift)
            factor = pow(-2, e - shift, p) % p
            want = [(w + factor * c) % p for w, c in zip(want, coeff)]
        return want

    controls = without_sq = 0
    for D in (4, 6):
        fp = point.fingerprinter(field, D)
        for e in (-2, -1, 0):
            for cls in got[e].leg_classes() or [("X", "gh_X")]:
                smp = fp.samples(list(cls), 3, salt=25)
                want = expansion(pieces, fp, smp, e)
                have = [int(v) % p for v in fp.functional(got[e], smp)]
                assert have == want, (D, e, cls)
                without_sq += expansion(bd, fp, smp, e) != want
                if e == 0:
                    at_four = [0] * smp.n
                    for f, shift in pieces:
                        if shift == 0:
                            at_four = [(w + c) % p for w, c in zip(at_four, _taylor_in_d(fp, f, smp, 0))]
                    controls += at_four != want
    assert controls  # the negative control differs somewhere
    assert without_sq  # and a tree side without [S_q(C)]^(2) differs


def tn_d_in(f: LocalFunctional) -> bool:
    from hepkit_renorm import tensors as tn

    return tn.d in f.expr.get_all_symbols()


@pytest.mark.slow
def test_sq2_entry_on_the_one_family_store(sm):
    """``Sq2`` (bookkeeping A) of the one-family store at target 2 has the keys ``(0, -2), (0, -1), (0, 0)`` and is
    non-zero on 41 classes (the count of ``scout_delta`` section 3 and of ``test_sq``, cited)."""
    import gzip
    from pathlib import Path

    from test_sq import _not_in_c, _store_with

    from hepkit_renorm.fingerprint import is_zero
    from hepkit_renorm.orders import sq_entry
    from hepkit_renorm.quadratic import quadratic_pieces

    brst = BRST(sm)
    data = Path(__file__).parent / "data" / "sm_one_family_store.json.gz"
    store = OrderStore.from_json(sm, gzip.decompress(data.read_bytes()).decode())
    full = _store_with(store, _not_in_c(sm, brst, store, 1, 2, loop_factor(1)), 2)
    entry = sq_entry(sm, quadratic_pieces(full, 2, brst), 2)
    assert entry.name == "Sq2" and entry.bookkeeping == "A" and entry.role is Role.BREAKING
    assert entry.keys == ((0, -2), (0, -1), (0, 0))
    units = [LocalFunctional.integrate(f.scale(loop_factor(-2))) for f in entry.laurent.values()]  # no pi
    classes = {c for f in units for c in f.leg_classes()}

    def part(f: LocalFunctional, c) -> LocalFunctional:
        return LocalFunctional.integrate(
            Density.from_monomials(sm.fields, [m for m in f.monomials() if sorted(m.fields()) == sorted(c)])
        )

    nonzero = [c for c in classes if any(not is_zero(sm, part(f, c)) for f in units)]
    assert len(nonzero) == 41
