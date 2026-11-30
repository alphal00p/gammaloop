"""The quadratic Slavnov-Taylor pieces: ``S_q(A, B)``, ``[S_q(C)]^(l)``, ``bd_split`` and the field-name look-ups of
``brst.py`` / ``baction.py`` (stage E, package ``sq_bilinear``; DESIGN V15).

References: report 02_method sec:m-vi (eq:m-S-exact, eq:m-glue), sec:m-beyond (the worked example of
``[S_q(C)]^(2)``, eq:c-bd-DS); 03_setup eq:Lext, eq:ST.

The oracle of ``S_q`` on vertex functions is the gluing rule eq:m-glue, copied from the stage-E scout prototype
``SCRATCHPAD/automation/stageE/scout_delta/sq_prototype.py`` (function ``glue``) and extended here to formal
parameters: for every pair ``(Phi, Phi^*)`` and every split ``J u I`` of the legs (order kept),
``V^A(Phi^*, J)`` (source leg first, incoming momentum ``-k``) times ``V^B(Phi, I)`` (momentum ``k = sum_J p_j``), the
glued legs carrying the same labels, times ``s_Phi`` and the sign of the permutation of the odd legs. It uses only
``LocalFunctional.vertex_function`` and fingerprints, never ``functional_derivative`` or ``quadratic_part``, and its
pair signs ``s_Phi`` are derived in this file from ``L_ext`` (:func:`independent_pair_signs`), not taken from
``BRST.pairs``.

Which check fixes which sign of the source antibrackets (the request of the outside review, general/external2_astra.md
section 5 and risk 3: the source/kinetic example of the report cannot fix every source sign):

* ``s_Phi`` of every pair with ``s Phi != 0``: fixed by ``L_ext = sum_pairs s_Phi int Phi^* s Phi`` source by source
  (:func:`test_pair_signs_from_L_ext`), independently of the worked example, and compared with ``BRST.pairs``.
* ``s_Phi`` of a pair with ``s Phi = 0`` (the abelian ghost ``gh_B``): ``L_ext`` does not see it; it is read off the
  gauge fermion term ``kappa Phi^* Phi`` (``s_Phi = (-1)^{|Phi^*|} kappa``), again independently of ``BRST``.
* ``(sign, side)`` of ``quadratic_bilinear`` relative to ``s_Phi``: fixed by ``glue == quadratic_bilinear`` with the
  independent signs, class by class (worked example, store classes, the whole-action check).
* the order of the bilinear (which functional gives the source): ``S_q(z Y_R, k K)`` is the report's vertex and
  ``S_q(k K, z Y_R)`` vanishes on that class; ``S_q(A, B) != S_q(B, A)`` on the one-family store, with the glue of
  each ordering separately on the classes where they differ. (Polarisation ``S_q(A + B) = S_q(A) + S_q(B) + S_q(A, B)
  + S_q(B, A)`` holds for every bilinear with ``S_q(F) = S_q(F, F)``, a symmetrised or reversed one included: it is a
  consistency check of ``quadratic_part`` against the bilinear, not a check of the order.)
* the grade and Laurent combination at order three (grades ``(1, 2)`` and ``(2, 1)``): fixed by the ``t^3`` coefficient
  of the glue of the whole action ``S_0 + t C^(1)(eps) + t^2 C^(2)(eps)`` with formal ``t`` and ``eps``
  (:func:`test_grades_1_2_and_2_1_from_the_whole_action`), every open vertex in ``D = 6`` before any projection, at
  every power of ``eps`` (poles, constant, positive powers).

``C^(L) = deltaS<L> + DeltaS<L>``, never a remainder (``GENERAL_BOOKKEEPING`` 2.1): the stores of
:func:`test_counterterms_are_never_the_remainders`, of the order-three checks and of the glue on the one-family store
also hold every other entry of the lower orders (bookkeeping B*: ``E<L>``, ``hatDelta<L>``, ``deltaS<L>_eta``,
``Lambda<L>``; bookkeeping A: ``bd_*<L>``, ``Sq<L>``) with content that would change ``[S_q(C)]`` if it entered ``C``.
"""

from __future__ import annotations

import dataclasses
import gzip
import itertools
from collections import Counter
from collections.abc import Sequence
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from symbolica import Expression, S

from hepkit_renorm import tensors as tn
from hepkit_renorm.baction import bd_split, breaking_by_factor, coupling_direction, ghost_direction
from hepkit_renorm.brst import BRST, SourcePair
from hepkit_renorm.exact import default_field
from hepkit_renorm.fingerprint import Fingerprinter, is_zero
from hepkit_renorm.functional import Density, Leg, LocalFunctional, Occurrence, field_symbol
from hepkit_renorm.groups import casimir_value
from hepkit_renorm.orders import loop_factor
from hepkit_renorm.quadratic import counterterm_series, laurent_bilinear, quadratic_pieces
from hepkit_renorm.spec import GaugeFixing, Model
from hepkit_renorm.store import OrderStore, Role, StoreEntry

DATA = Path(__file__).parent / "data"
_A = S("a_")
_T = S("hepkit_renorm_test_sq_t")
_EPS = S("hepkit_renorm_test_sq_eps")


def num(q) -> Expression:
    q = Fraction(q)
    return Expression.num(q.numerator) / q.denominator


@pytest.fixture(scope="module")
def brst(sm):
    return BRST(sm)


@pytest.fixture(scope="module")
def store(sm):
    """The order store of the one-family run (stage A, ``tests/data/sm_one_family_store.json.gz``)."""
    return OrderStore.from_json(sm, gzip.decompress((DATA / "sm_one_family_store.json.gz").read_bytes()).decode())


def integrate(d: Density) -> LocalFunctional:
    return LocalFunctional.integrate(d)


def unit(store: OrderStore, name: str, e: int) -> LocalFunctional:
    """The coefficient of ``eps^e`` of a store entry without its loop factor ``(1/(16 pi^2))^L`` (the fingerprinter
    has no value for ``pi``)."""
    entry = store.entry(name)
    return integrate(entry.coefficient(e).scale(loop_factor(-entry.loop_order)))


def part(model, functional: LocalFunctional, keep) -> LocalFunctional:
    """The monomials of ``functional`` whose field list satisfies ``keep``."""
    return integrate(Density.from_monomials(model.fields, [m for m in functional.monomials() if keep(m.fields())]))


def nonzero_classes(model, functional: LocalFunctional) -> list[tuple[str, ...]]:
    """The leg classes on which ``functional`` does not vanish (certified zero test class by class)."""
    return [
        c
        for c in functional.leg_classes()
        if not is_zero(model, part(model, functional, lambda fs, c=c: sorted(fs) == sorted(c)))
    ]


# ---------------------------------------------------------------------------------------------- independent signs
def independent_pair_signs(model, brst: BRST) -> dict[str, int]:
    """``{source: s_Phi}`` derived here, without ``BRST.pairs``: ``L_ext`` restricted to the monomials of one
    source ``Phi^*`` equals ``s_Phi int Phi^* (s Phi)`` (``s`` a left derivation, sources invariant, ``Phi^*``
    leftmost so that ``dL / dPhi^* = s_Phi s Phi``); the sign is read off by fingerprints (``+`` or ``-`` of the probe
    vanishes, certified). For ``s Phi = 0`` the gauge fermion term ``kappa int Phi^* Phi`` gives ``s_Phi = (-1)^{|Phi^*|}
    kappa`` (same rule, read off ``Psi`` instead of ``s Psi``)."""
    out = {}
    for name, info in model.fields.items():
        if info.source is None:
            continue
        src = info.source
        labels = model.slot_labels(name)
        variation = brst.variation(name, labels)
        has_src = lambda fs, src=src: src in fs  # noqa: E731
        if not variation.is_zero():
            mine = part(model, brst.external, has_src)
            probe = integrate(Density.monomial(model.fields, 1, Occurrence(src, labels)) * variation)
        else:
            mine = part(model, brst.gauge_fermion_sources, has_src)
            probe = integrate(Density.monomial(model.fields, 1, Occurrence(src, labels), Occurrence(name, labels)))
        plus, minus = is_zero(model, integrate(mine - probe)), is_zero(model, integrate(mine + probe))
        assert plus != minus, f"L_ext is not +-int {src} s{name}"
        sign = 1 if plus else -1
        if variation.is_zero() and model.fields.odd(src):
            sign = -sign
        out[src] = sign
    return out


def independent_pairs(model, brst: BRST) -> list[SourcePair]:
    """The pairs with the signs of :func:`independent_pair_signs` (left derivatives only: ``sign = left_sign``)."""
    signs = independent_pair_signs(model, brst)
    return [
        SourcePair(n, fi.source, signs[fi.source], "left", signs[fi.source])
        for n, fi in model.fields.items()
        if fi.source is not None
    ]


# ---------------------------------------------------------------------------------------------- the gluing oracle
def _perm_sign(seq) -> int:
    seq, sign = list(seq), 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                sign = -sign
    return sign


def _classes(functional: LocalFunctional) -> set[tuple[str, ...]]:
    return {tuple(sorted(m.fields())) for m in functional.monomials()}


def glue(model, pairs: Sequence[SourcePair], A: LocalFunctional, B: LocalFunctional, legs: Sequence[Leg]):
    """``V_{S_q(A, B)}`` on ``legs`` by eq:m-glue (module docstring); coefficients may contain formal symbols."""
    fields = model.fields
    n = len(legs)
    total = Expression.num(0)
    odd = [fields.odd(leg.field) for leg in legs]
    ca, cb = _classes(A), _classes(B)
    for pr in pairs:
        for mask in itertools.product((0, 1), repeat=n):  # 1: leg glued to the source side (js), 0: field side (fs)
            js = [i for i in range(n) if mask[i]]
            fs = [i for i in range(n) if not mask[i]]
            if tuple(sorted([pr.source] + [legs[i].field for i in js])) not in ca:
                continue
            if tuple(sorted([pr.field] + [legs[i].field for i in fs])) not in cb:
                continue
            src = Leg(pr.source, tuple(tn.fresh(s.space) for s in fields[pr.source].slots), 97)
            fld = Leg(pr.field, src.labels, 98)  # the glued legs carry the same labels
            va = A.vertex_function([src] + [legs[i] for i in js], None, momentum_conservation=False)
            vb = B.vertex_function([fld] + [legs[i] for i in fs], None, momentum_conservation=False)
            k = Expression.num(0)
            for i in js:
                k = k + tn.p(legs[i].momentum, _A)
            va = va.replace(tn.p(97, _A), -k)
            vb = vb.replace(tn.p(98, _A), k)
            sgn = _perm_sign([i for i in js + fs if odd[i]])
            total = total + (va * vb).expand() * (pr.left_sign * sgn)
    return total


def glue_classes(model, pairs, A: LocalFunctional, B: LocalFunctional) -> set[tuple[str, ...]]:
    """Every leg class (canonical order) that the gluing of ``A`` (source side) and ``B`` (field side) can reach."""
    order = model.fields.order
    out = set()
    for pr in pairs:
        for ca in _classes(A):
            if pr.source not in ca:
                continue
            rest_a = Counter(ca)
            rest_a[pr.source] -= 1
            for cb in _classes(B):
                if pr.field not in cb:
                    continue
                rest = rest_a + Counter(cb)
                rest[pr.field] -= 1
                legs = sorted(rest.elements(), key=order)
                if legs:
                    out.add(tuple(legs))
    return out


def values(fp: Fingerprinter, expr: Expression, smp) -> np.ndarray:
    return fp.evaluate(expr, smp) % fp.field.p


# ---------------------------------------------------------------------------------------------- worked example
def worked_example_pieces(sm, brst):
    """``Y_R`` (the ``Q`` part of ``L_ext``: report's ``int [Rs s Psi - (s Psibar) srcF]``) and
    ``K = int Qbar i gammabar^mu P_L d_mu Q`` (report sec:m-beyond, example of ``[S_q(C)]^(2)``)."""
    F = sm.fields
    Y_R = part(sm, brst.external, lambda fs: bool({"src_Q", "src_Qbar"} & set(fs)))
    lq = sm.slot_labels("Q")
    sb, t, u = tn.fresh(tn.SPINOR), tn.fresh(tn.SPINOR), tn.fresh(tn.SPINOR)
    mu = tn.fresh(tn.LORENTZ)
    K = integrate(
        Density.monomial(
            F,
            tn.I * tn.gammabar(mu, sb, t) * tn.PL(t, u),
            Occurrence("Qbar", (sb,) + tuple(lq[1:])),
            Occurrence("Q", (u,) + tuple(lq[1:]), (mu,)),
        )
    )
    return Y_R, K


def report_vertex(sm, legs, coefficient: Expression) -> Expression:
    """``coefficient * i g_s T^a delta_{w' w} [gammabar^nu q_nu P_L]`` on ``(gh_G(q), Qbar(p'), Q(p))``."""
    (ga,), (sQb, cQb, wQb), (sQ, cQ, wQ) = (leg.labels for leg in legs)
    nu, x = tn.fresh(tn.LORENTZ), tn.fresh(tn.SPINOR)
    return (
        tn.I
        * coefficient
        * sm.coupling("G")
        * tn.T(ga, cQb, cQ)
        * tn.delta(wQb, wQ)
        * tn.gammabar(nu, sQb, x)
        * tn.p(legs[0].momentum, nu)
        * tn.PL(x, sQ)
    )


@pytest.mark.parametrize("D", [4, 6])
def test_worked_example(sm, brst, D):
    """``[S_q(C)]^(2)`` on ``(gh_G(q), Qbar(p'), Q(p))`` with ``C = z Y_R + k K`` is ``+ i z k g_s T^a slashbar(q)
    P_L`` (report sec:m-beyond). Two independent checks of ``quadratic_bilinear(C, C)``: the report's vertex and the
    glue oracle (vertex functions, signs from ``L_ext``). Two consistency checks that run the same
    ``quadratic_bilinear``: ``quadratic_part(C)`` and the second difference of ``ST(S_0 + t C)`` (they pin
    ``quadratic_part = S_q(F, F)`` and ``ST = S_q + linear part``). ``S_q(z Y_R, k K)`` alone is the vertex and
    ``S_q(k K, z Y_R)`` vanishes on the class (the source comes from the first argument)."""
    Y_R, K = worked_example_pieces(sm, brst)
    z, k = num("3/7"), num("5/11")
    A, B = integrate(Y_R.scale(z)), integrate(K.scale(k))
    C = integrate(A + B)
    pairs = independent_pairs(sm, brst)
    fp = Fingerprinter(sm, default_field(), D, seed=11)
    p = fp.field.p
    smp = fp.samples(["gh_G", "Qbar", "Q"], 4, salt=5)
    legs = list(smp.legs)
    formula = values(fp, report_vertex(sm, legs, z * k), smp)
    assert np.any(formula)
    v_bil = fp.functional(brst.quadratic_bilinear(C, C), smp) % p
    v_part = fp.functional(brst.quadratic_part(C), smp) % p
    v_glue = values(fp, glue(sm, pairs, C, C, legs), smp)
    st = brst.slavnov_taylor
    second = integrate(
        st(integrate(brst.action + C.scale(2))) - st(integrate(brst.action + C)).scale(2) + st(brst.action)
    )
    v_second = fp.functional(second, smp) * pow(2, p - 2, p) % p
    for v in (v_bil, v_part, v_glue, v_second):
        assert np.array_equal(v, formula)
    assert np.array_equal(fp.functional(brst.quadratic_bilinear(A, B), smp) % p, formula)
    assert not np.any(fp.functional(brst.quadratic_bilinear(B, A), smp) % p)


def test_worked_example_through_the_store(sm, brst):
    """``quadratic_pieces`` on a store with the report's normalisation: ``deltaS1 = (z_s Y_R + k_s K)/eps`` and
    ``DeltaS1 = z_f Y_R`` (``z^R`` has a pole and a finite part, ``k`` only a pole). On ``(gh_G, Qbar, Q)``:
    ``eps^-2`` gives ``i z_s k_s g_s T^a slashbar(q) P_L``, ``eps^-1`` gives ``i z_f k_s ...``, no ``eps^0`` term
    (D = 4, 6)."""
    Y_R, K = worked_example_pieces(sm, brst)
    zs, ks, zf = num("3/7"), num("5/11"), num("-2/13")
    st = OrderStore(sm.fields)
    st.add(StoreEntry("deltaS1", 1, Role.CT_SINGULAR, {-1: integrate(Y_R.scale(zs) + K.scale(ks))}))
    st.add(StoreEntry("DeltaS1", 1, Role.CT_FINITE, {0: integrate(Y_R.scale(zf))}))
    assert quadratic_pieces(st, 1, brst) == {}
    pieces = quadratic_pieces(st, 2, brst)
    for D in (4, 6):
        fp = Fingerprinter(sm, default_field(), D, seed=11)
        p = fp.field.p
        smp = fp.samples(["gh_G", "Qbar", "Q"], 4, salt=6)
        legs = list(smp.legs)
        for e, coefficient in ((-2, zs * ks), (-1, zf * ks)):
            want = values(fp, report_vertex(sm, legs, coefficient), smp)
            assert np.any(want)
            assert np.array_equal(fp.functional(pieces[e], smp) % p, want), (D, e)
        assert 0 not in pieces or not np.any(fp.functional(pieces[0], smp) % p)


def test_negative_controls_fail_the_worked_example(sm, brst):
    """Negative controls: (a) a swapped-factor bilinear ``sum sign (dR B/dX)(d_side A/dX^*)`` (the factors in the
    other order, the field derivative taken from the side where it now stands) gives minus the report's vertex;
    (b) the pairs of ``Q`` and ``Qbar`` with flipped signs give a different vertex; (c) the reversed bilinear
    ``S_q(B, A)`` on the cross term gives zero."""
    Y_R, K = worked_example_pieces(sm, brst)
    z, k = num("3/7"), num("5/11")
    C = integrate(Y_R.scale(z) + K.scale(k))
    fp = Fingerprinter(sm, default_field(), 6, seed=11)
    p = fp.field.p
    smp = fp.samples(["gh_G", "Qbar", "Q"], 4, salt=5)
    formula = values(fp, report_vertex(sm, list(smp.legs), z * k), smp)

    def swapped(a: LocalFunctional, b: LocalFunctional) -> LocalFunctional:
        total = Density(sm.fields)
        for pr in brst.pairs:
            labels = sm.slot_labels(pr.field)
            total = total + (
                b.functional_derivative(pr.field, labels, "right") * a.functional_derivative(pr.source, labels, pr.side)
            ).scale(pr.sign)
        return integrate(total)

    v_swapped = fp.functional(swapped(C, C), smp) % p
    assert np.array_equal(v_swapped, (-formula) % p)
    flipped = [
        dataclasses.replace(pr, sign=-pr.sign, left_sign=-pr.left_sign) if pr.field in ("Q", "Qbar") else pr
        for pr in brst.pairs
    ]
    v_flipped = fp.functional(brst.quadratic_bilinear(C, C, flipped), smp) % p
    assert not np.array_equal(v_flipped, formula)
    v_reversed = fp.functional(brst.quadratic_bilinear(integrate(K.scale(k)), integrate(Y_R.scale(z))), smp) % p
    assert not np.any(v_reversed)


# ---------------------------------------------------------------------------------------------- signs
def test_pair_signs_from_L_ext(sm, brst):
    """Every ``s_Phi`` derived independently (:func:`independent_pair_signs`) equals ``BRST.pairs``; with these signs
    ``L_ext - sum_pairs s_Phi int Phi^* s Phi`` vanishes (certified). Fixes every pair sign with ``s Phi != 0``
    independently of the worked example; ``gh_B`` (``s omega_B = 0``) is fixed by the gauge fermion."""
    signs = independent_pair_signs(sm, brst)
    assert signs == {pr.source: pr.left_sign for pr in brst.pairs}
    total = Density(sm.fields)
    for pr in brst.pairs:
        labels = sm.slot_labels(pr.field)
        variation = brst.variation(pr.field, labels)
        if not variation.is_zero():
            total = total + (Density.monomial(sm.fields, 1, Occurrence(pr.source, labels)) * variation).scale(
                signs[pr.source]
            )
    assert is_zero(sm, integrate(brst.external - total))
    assert {pr.field for pr in brst.pairs if brst.variation(pr.field, sm.slot_labels(pr.field)).is_zero()} == {"gh_B"}


# ---------------------------------------------------------------------------------------------- the store
def test_polarisation_and_order_on_the_store(sm, brst, store):
    """``S_q(A + B) = S_q(A) + S_q(B) + S_q(A, B) + S_q(B, A)`` with ``A = deltaS1``, ``B = DeltaS1`` of the
    one-family store (a consistency check of ``quadratic_part`` against the bilinear: it holds for any bilinear with
    ``S_q(F) = S_q(F, F)``, also a symmetrised or reversed one); ``S_q(A, B) != S_q(B, A)`` (certified non-zero
    difference); on the classes where they differ (up to four legs) the glue of ``(A, B)`` and of ``(B, A)``
    (independent signs) equals each ordering separately in ``D = 6``: this is what fails for a symmetrised or reversed
    bilinear."""
    A, B = unit(store, "deltaS1", -1), unit(store, "DeltaS1", 0)
    ab, ba = brst.quadratic_bilinear(A, B), brst.quadratic_bilinear(B, A)
    rest = integrate(brst.quadratic_part(integrate(A + B)) - brst.quadratic_part(A) - brst.quadratic_part(B) - ab - ba)
    assert is_zero(sm, rest)
    diff = integrate(ab - ba)
    fp = Fingerprinter(sm, default_field(), 6, seed=13)
    p = fp.field.p
    pairs = independent_pairs(sm, brst)
    differing = []
    for cls in diff.leg_classes():
        if len(cls) > 4:
            continue
        smp = fp.samples(list(cls), 3, salt=7)
        if np.any(fp.functional(diff, smp) % p):
            differing.append((cls, smp))
    assert differing, "S_q(A, B) = S_q(B, A) on every class up to four legs"
    for cls, smp in differing:
        legs = list(smp.legs)
        assert np.array_equal(fp.functional(ab, smp) % p, values(fp, glue(sm, pairs, A, B, legs), smp)), cls
        assert np.array_equal(fp.functional(ba, smp) % p, values(fp, glue(sm, pairs, B, A, legs), smp)), cls


def test_physical_part_of_bd_DeltaS1_is_b(sm, brst, store):
    """``bd_split``: ``b_d F = P b_d F + Evan b_d F`` exactly; for the barred ``F = DeltaS1`` of the store,
    ``(P b_d F)|_(d=4) = b F`` (certified in D = 4, 6, 8) and ``Evan b_d F != 0``; ``bd_split`` refuses an odd
    functional."""
    simp = sm.simplifier()
    F = unit(store, "DeltaS1", 0)
    assert F.evanescent(simp).is_zero()
    image, physical, evanescent = bd_split(brst, F)
    assert integrate(image - physical - evanescent).is_zero() or is_zero(sm, integrate(image - physical - evanescent))
    assert is_zero(sm, integrate(physical.four_dimensional_limit(simp) - brst.b(F)))
    assert not is_zero(sm, evanescent, dimensions=(6,))
    with pytest.raises(ValueError):
        bd_split(brst, integrate(Density.monomial(sm.fields, 1, Occurrence("gh_B", ()))))


def test_evanescent_bd_DeltaS1_is_eq_c_bd_DS(sm, brst, store):
    """Report eq:c-bd-DS: ``Evan b_d DeltaS^(1) = -1/4 lf sum_r C_A(r) g_r^2 Delta_1^(r)`` with ``C_A`` the adjoint
    Casimir of each factor (``groups.casimir_value``, zero for U(1)), in units of ``lf = 1/(16 pi^2)``; certified on every
    class (D = 4, 6, 8). The non-zero classes are those of ``Delta_1^(r)`` of the non-abelian factors (five in the
    one-family model)."""
    _, _, evanescent = bd_split(brst, unit(store, "DeltaS1", 0))
    field = default_field()
    expected = Density(sm.fields)
    for r, delta in breaking_by_factor(brst).items():
        fac = sm.factors[r]
        if fac.abelian:
            continue
        ca = casimir_value(fac, "A", field)
        expected = expected + delta.scale(-num(ca) / 4 * sm.coupling(r) ** 2)
    expected = integrate(expected)
    assert is_zero(sm, integrate(evanescent - expected))
    nonzero = nonzero_classes(sm, evanescent)
    assert nonzero == nonzero_classes(sm, expected)
    assert len(nonzero) == 5


# ---------------------------------------------------------------------------------------------- C^(L) (GB 2.1)
def _store_with(base: OrderStore, extra: Sequence[StoreEntry], target: int) -> OrderStore:
    """A copy of ``base`` with the target order ``target`` and the entries ``extra`` added."""
    out = OrderStore(base.fields, target=target)
    for entry in [*base, *extra]:
        out.add(entry)
    return out


def _not_in_c(
    sm, brst, store: OrderStore, order: int, target: int, scale: Expression | None = None
) -> list[StoreEntry]:
    """The entries of loop order ``order`` other than ``deltaS<order>`` and ``DeltaS<order>`` that a store computed
    for the target ``target`` holds (DESIGN 7, the table of :mod:`hepkit_renorm.store`), those ``store`` lacks:
    bookkeeping B* ``E<L>`` (ct_finite, a vertex, keys ``(n, 0)`` with ``n <= target - L``), ``hatDelta<L>``
    (breaking, a vertex, the same keys), ``deltaS<L>_eta`` (ct_singular, auxiliary, keys ``(r, -k)`` with
    ``1 <= k <= L``, ``1 <= r <= k + target - L``), ``Lambda<L>`` (breaking, auxiliary, the same keys); bookkeeping A
    ``bd_deltaS<L>``, ``bd_DeltaS<L>`` and ``Sq<L>`` (``L >= 2``). The ghost-number-0 entries hold distinct multiples
    of ``Y_R + K`` (a BRST source and its field, so each would change ``[S_q(C)]`` if it entered ``C``), the
    ghost-number-1 entries multiples of ``b_d (Y_R + K)``; ``scale`` multiplies every coefficient (the loop factor of
    a store that carries it)."""
    Y_R, K = worked_example_pieces(sm, brst)
    even = integrate(Y_R + K) if scale is None else integrate((Y_R + K).scale(scale))
    odd = integrate(brst.b_d(even))
    depth = target - order
    lifted = [(n, 0) for n in range(depth + 1)]
    tagged = [(r, -k) for k in range(1, order + 1) for r in range(1, k + depth + 1)]
    shapes = [
        (f"E{order}", Role.CT_FINITE, "B", True, lifted, even),
        (f"hatDelta{order}", Role.BREAKING, "B", True, lifted, odd),
        (f"deltaS{order}_eta", Role.CT_SINGULAR, "B", False, tagged, even),
        (f"Lambda{order}", Role.BREAKING, "B", False, tagged, odd),
        (f"bd_deltaS{order}", Role.BREAKING, "A", True, [(0, -k) for k in range(1, order + 1)], odd),
        (f"bd_DeltaS{order}", Role.BREAKING, "A", True, [(0, 0)], odd),
    ]
    if order >= 2:
        shapes.append((f"Sq{order}", Role.BREAKING, "A", True, [(0, -k) for k in range(order + 1)], odd))
    have = {entry.name for entry in store}
    out = []
    for i, (name, role, bookkeeping, vertex, keys, f) in enumerate(shapes):
        if name in have:
            continue
        laurent = {key: integrate(f.scale(num(Fraction(j + 1, i + 2)))) for j, key in enumerate(keys)}
        out.append(StoreEntry(name, order, role, laurent, "not part of C (test)", bookkeeping, vertex))
    return out


def _nonzero_difference(model, a: dict, b: dict, e: int) -> bool:
    """Whether the ``eps^e`` coefficients of two ``quadratic_pieces`` results differ (certified)."""
    zero = LocalFunctional(model.fields)
    return not is_zero(model, integrate(a.get(e, zero) - b.get(e, zero)))


def test_counterterms_are_never_the_remainders(sm, brst, store):
    """``GENERAL_BOOKKEEPING`` 2.1: ``C^(L) = deltaS^(L) + DeltaS^(L)``, the true counterterms, never the remainders.
    A store that also holds every other entry of order 1 (:func:`_not_in_c`, target 2: ``E1`` of role ``ct_finite``
    and a vertex like ``DeltaS1``, ``hatDelta1``, ``deltaS1_eta``, ``Lambda1``, ``bd_*1``) gives the
    ``counterterm_series`` and ``quadratic_pieces`` of the store without them: on the worked-example store and on the
    one-family store. Control: ``E1``'s ``(0, 0)`` coefficient added to ``DeltaS1`` (what a ``C`` that took ``E1``
    would be) changes ``[S_q(C)]^(2)`` at ``eps^-1`` and ``eps^0``, so the content is not inert. ``deltaS1`` and
    ``DeltaS1`` that are not counterterms of every bookkeeping are refused, not skipped."""
    Y_R, K = worked_example_pieces(sm, brst)
    zs, ks, zf = num("3/7"), num("5/11"), num("-2/13")
    plain = OrderStore(sm.fields)
    plain.add(StoreEntry("deltaS1", 1, Role.CT_SINGULAR, {-1: integrate(Y_R.scale(zs) + K.scale(ks))}))
    plain.add(StoreEntry("DeltaS1", 1, Role.CT_FINITE, {0: integrate(Y_R.scale(zf))}))
    extra = _not_in_c(sm, brst, plain, 1, 2)
    assert {e.name for e in extra} == {"E1", "hatDelta1", "deltaS1_eta", "Lambda1", "bd_deltaS1", "bd_DeltaS1"}
    full = _store_with(plain, extra, 2)
    assert counterterm_series(full, 1) == counterterm_series(plain, 1)
    pieces = quadratic_pieces(plain, 2, brst)
    assert quadratic_pieces(full, 2, brst) == pieces

    e1 = next(e for e in extra if e.name == "E1").coefficient(0)
    folded = OrderStore(sm.fields)
    folded.add(plain.entry("deltaS1"))
    folded.add(StoreEntry("DeltaS1", 1, Role.CT_FINITE, {0: integrate(plain.entry("DeltaS1").coefficient(0) + e1)}))
    with_e1 = quadratic_pieces(folded, 2, brst)
    assert [e for e in (-2, -1, 0) if _nonzero_difference(sm, with_e1, pieces, e)] == [-1, 0]

    lf = loop_factor(1)
    one_family = _store_with(store, _not_in_c(sm, brst, store, 1, 2, lf), 2)
    assert {"E1", "hatDelta1", "deltaS1_eta", "Lambda1"} <= {e.name for e in one_family}
    assert counterterm_series(one_family, 1) == counterterm_series(store, 1)
    assert quadratic_pieces(one_family, 2, brst) == quadratic_pieces(store, 2, brst)

    even, odd = e1, integrate(brst.b_d(e1))
    for bad in (
        StoreEntry("deltaS1", 1, Role.CT_SINGULAR, {-1: even}, bookkeeping="B"),
        StoreEntry("DeltaS1", 1, Role.CT_FINITE, {0: even}, vertex=False),
        StoreEntry("deltaS1", 1, Role.BREAKING, {-1: odd}),
        StoreEntry("DeltaS1", 1, Role.CT_SINGULAR, {0: even}),
    ):
        wrong = OrderStore(sm.fields)
        wrong.add(bad)
        with pytest.raises(ValueError, match="not a counterterm"):
            counterterm_series(wrong, 1)


# ---------------------------------------------------------------------------------------------- order three
def _order3_store(sm, brst, store=None) -> OrderStore:
    """A store with ``C^(1)`` (keys -1, 0, 1) and ``C^(2)`` (keys -2, -1, 0, 1) built from pieces with BRST sources
    and the fields they pair with (random rational combinations, distinct per grade and key). Without ``store``:
    small pieces (``Y_R``, the ghost and gauge-source parts of ``L_ext`` and the whole ``L_ext``, i.e. every source
    of the model, the kinetic term ``K``, the ``Q`` gauge vertex, the ghost terms of ``S_0`` and its classes with
    ``Ebar`` or with ``B`` and at most three legs); with ``store``: in addition the one-family ``deltaS1`` and ``DeltaS1``."""
    Y_R, K = worked_example_pieces(sm, brst)
    Y_gh = part(sm, brst.external, lambda fs: "src_gh_G" in fs)
    Y_A = part(sm, brst.external, lambda fs: "src_G" in fs)
    V = part(sm, brst.classical, lambda fs: sorted(fs) in (sorted(["G", "Q", "Qbar"]), sorted(["Q", "Qbar"])))
    Gh = part(sm, brst.gauge_fixing, lambda fs: "agh_G" in fs and "b_G" not in fs)
    # the abelian sector and a Yukawa term: B and Ebar enter only here (U(1) ghosts square to zero in L_ext alone)
    VB = part(sm, brst.classical, lambda fs: "Ebar" in fs or ("B" in fs and len(fs) <= 3))
    blocks = [Y_R, Y_gh, Y_A, brst.external, K, V, Gh, VB]
    if store is not None:
        blocks += [unit(store, "deltaS1", -1), unit(store, "DeltaS1", 0)]
    rng = np.random.default_rng(20261130)

    def combo() -> LocalFunctional:
        out = Density(sm.fields)
        for b in blocks:
            out = out + b.scale(num(Fraction(int(rng.integers(-9, 10)), int(rng.integers(1, 8)))))
        return integrate(out)

    st = OrderStore(sm.fields)
    st.add(StoreEntry("deltaS1", 1, Role.CT_SINGULAR, {-1: combo()}))
    st.add(StoreEntry("DeltaS1", 1, Role.CT_FINITE, {0: combo(), 1: combo()}))
    st.add(StoreEntry("deltaS2", 2, Role.CT_SINGULAR, {-2: combo(), -1: combo()}))
    st.add(StoreEntry("DeltaS2", 2, Role.CT_FINITE, {0: combo(), 1: combo()}))
    return st


def _whole_action(sm, brst, st: OrderStore) -> LocalFunctional:
    """``S_0 + sum_L t^L sum_e eps^e C^(L)_e`` with formal symbols ``t``, ``eps`` (read entry by entry, not through
    :func:`counterterm_series`)."""
    total = Density(sm.fields) + brst.action
    for entry in st:
        for (r, e), f in entry.laurent.items():
            assert r == 0
            total = total + f.scale(_T**entry.loop_order * _EPS**e)
    return integrate(total)


def _coefficients(expr: Expression, t_power: int, shift: int) -> dict[int, Expression]:
    """``{e: coefficient of t^t_power eps^e}`` of a polynomial in ``t`` and Laurent polynomial in ``eps`` (``eps^shift``
    clears the poles)."""
    out = {}
    for tk, ct in (expr * _EPS**shift).expand().coefficient_list(_T):
        if tk != _T**t_power:
            continue
        for ek, ce in ct.coefficient_list(_EPS):
            power = next(k for k in range(4 * shift) if ek == _EPS**k)
            out[power - shift] = ce
    return out


def _check_grades_1_2_and_2_1(sm, brst, st: OrderStore, D: int = 6) -> dict:
    """``[S_q(C)]^(3)`` of :func:`quadratic_pieces` against the ``t^3`` coefficient of the glue of the whole action
    (independent signs) on every class either side reaches, every power of ``eps``, ``D`` open (no projection).
    ``quadratic_pieces`` runs on ``st`` with every other entry of orders 1 and 2 added (:func:`_not_in_c`, target 3);
    the whole action is built from ``st`` alone (``GENERAL_BOOKKEEPING`` 2.1)."""
    extra = _not_in_c(sm, brst, st, 1, 3) + _not_in_c(sm, brst, st, 2, 3)
    pieces = quadratic_pieces(_store_with(st, extra, 3), 3, brst)
    action = _whole_action(sm, brst, st)
    pairs = independent_pairs(sm, brst)
    shift = 4
    # a t^3 term needs both glued vertices from the counterterms (S_0 carries t^0): the classes the counterterm part
    # of the action can reach, and every class of the result under test
    counterterms = integrate(action - brst.action)
    classes = glue_classes(sm, pairs, counterterms, counterterms) | {
        c for f in pieces.values() for c in f.leg_classes()
    }
    fp = Fingerprinter(sm, default_field(), D, seed=17)
    p = fp.field.p
    nonzero: dict[int, int] = {}
    for cls in sorted(classes, key=lambda c: (len(c), [sm.fields.order(x) for x in c])):
        smp = fp.samples(list(cls), 3, salt=19)
        oracle = _coefficients(glue(sm, pairs, action, action, list(smp.legs)), 3, shift)
        for e in sorted(set(oracle) | set(pieces)):
            want = values(fp, oracle[e], smp) if e in oracle else np.zeros(smp.n, dtype=np.int64)
            got = fp.functional(pieces[e], smp) % p if e in pieces else np.zeros(smp.n, dtype=np.int64)
            assert np.array_equal(got, want), (cls, e)
            if np.any(want):
                nonzero[e] = nonzero.get(e, 0) + 1
    return {"classes": len(classes), "nonzero": nonzero, "pieces": sorted(pieces)}


def test_grades_1_2_and_2_1_from_the_whole_action(sm, brst):
    """The source antibrackets of grades ``(1, 2)`` and ``(2, 1)`` generated a second way: the ``t^3`` coefficient of
    the glue of ``S_0 + t C^(1)(eps) + t^2 C^(2)(eps)`` (formal ``t``, ``eps``; no grade split, no Laurent product,
    no ``functional_derivative``; pair signs from ``L_ext``) equals ``quadratic_pieces(store, 3)`` on every open vertex
    in ``D = 6``, at the poles ``eps^-3 .. eps^-1``, the constant and the positive powers ``eps^1, eps^2``; every one of
    these powers is non-zero on some class."""
    result = _check_grades_1_2_and_2_1(sm, brst, _order3_store(sm, brst))
    print("grades (1,2), (2,1):", result)
    assert set(result["nonzero"]) == set(range(-3, 3)), result


@pytest.mark.slow
def test_grades_1_2_and_2_1_with_the_store_counterterms(sm, brst, store):
    """As :func:`test_grades_1_2_and_2_1_from_the_whole_action`, with the one-family ``deltaS1`` and ``DeltaS1`` mixed
    into every coefficient: every class of the Standard-Model counterterms."""
    result = _check_grades_1_2_and_2_1(sm, brst, _order3_store(sm, brst, store))
    print("grades (1,2), (2,1) with the store counterterms:", result)
    assert set(result["nonzero"]) == set(range(-3, 3)), result


def test_quadratic_pieces_input_checks(sm, brst, store):
    """``quadratic_pieces`` needs every lower order in the store and refuses ``eta`` keys; ``counterterm_series``
    sums ``deltaS<L>`` and ``DeltaS<L>``; ``laurent_bilinear`` multiplies the Laurent series."""
    with pytest.raises(ValueError):
        quadratic_pieces(store, 3, brst)
    series = counterterm_series(store, 1)
    assert sorted(series) == [-1, 0]
    assert series[-1] == store.entry("deltaS1").coefficient(-1)
    tagged = OrderStore(sm.fields)
    tagged.add(StoreEntry("deltaS1", 1, Role.CT_SINGULAR, {(1, -1): series[-1]}))
    with pytest.raises(ValueError):
        counterterm_series(tagged, 1)
    Y_R, K = worked_example_pieces(sm, brst)
    prod = laurent_bilinear(brst, {-1: Y_R, 2: Y_R}, {1: K})
    assert sorted(prod) == [0, 3]
    assert prod[0] == brst.quadratic_bilinear(Y_R, K) == prod[3]
    with pytest.raises(ValueError):
        brst.quadratic_bilinear(integrate(Density.monomial(sm.fields, 1, Occurrence("gh_B", ()))), K)


@pytest.mark.slow
def test_glue_equals_quadratic_pieces_on_the_store(sm, brst, store):
    """``[S_q(C)]^(2)`` of the one-family store (``C^(1) = deltaS1 + DeltaS1``) against the glue of the store's
    coefficients (independent signs), every class, ``eps^-2, -1, 0``, D = 6: equal everywhere; 70 classes, 41 with a
    non-zero coefficient (the counts of the scout ``scout_delta`` sec. 3, cited). ``quadratic_pieces`` runs on the store
    with the other order-1 entries of a target-2 store added (:func:`_not_in_c`; ``GENERAL_BOOKKEEPING`` 2.1)."""
    full = _store_with(store, _not_in_c(sm, brst, store, 1, 2, loop_factor(1)), 2)
    pieces = {e: integrate(f.scale(loop_factor(-2))) for e, f in quadratic_pieces(full, 2, brst).items()}
    Cs, DS = unit(store, "deltaS1", -1), unit(store, "DeltaS1", 0)
    pairs = independent_pairs(sm, brst)
    combos = {-2: [(Cs, Cs)], -1: [(Cs, DS), (DS, Cs)], 0: [(DS, DS)]}
    classes = sorted({c for f in pieces.values() for c in f.leg_classes()})
    fp = Fingerprinter(sm, default_field(), 6, seed=13)
    p = fp.field.p
    nonzero = 0
    for cls in classes:
        smp = fp.samples(list(cls), 3, salt=7)
        legs = list(smp.legs)
        any_nonzero = False
        for e, combo in combos.items():
            want = np.zeros(smp.n, dtype=object)
            for a, b in combo:
                want = (want + values(fp, glue(sm, pairs, a, b, legs), smp)) % p
            got = fp.functional(pieces[e], smp) % p if e in pieces else np.zeros(smp.n, dtype=np.int64)
            assert np.array_equal(got, want.astype(np.int64)), (cls, e)
            any_nonzero |= bool(np.any(want))
        nonzero += any_nonzero
    assert (len(classes), nonzero) == (70, 41)


# ---------------------------------------------------------------------------------------------- field names
_NEW_PREFIX = {"ghost": "omega_", "antighost": "omegabar_", "auxiliary": "nl_"}


class _RenamedGhosts(Model):
    """The model with non-default names of the ghosts, antighosts and ghost sources (open issue 7); ``renaming`` maps
    every default name to the new one. The auxiliary fields ``b_F`` keep their names here (with a symbolic gauge
    parameter ``spec.parameter_dimensions``, run when a model is built, looks them up as ``f"b_{factor}"``; see
    :class:`_RenamedGaugeSector`), and so do the gauge fields: ``spec.parameter_dimensions`` and ``action.py``
    (covariant derivative, field strength, fermion gauge vertices) take the gauge field of a factor to be named after
    the factor."""

    renamed_kinds = ("ghost", "antighost")

    def _derive_fields(self):
        infos = super()._derive_fields()
        ren = {fi.name: _NEW_PREFIX[fi.kind] + fi.factor for fi in infos if fi.kind in self.renamed_kinds}
        ren.update({fi.source: "zeta_" + fi.factor for fi in infos if fi.kind == "ghost"})
        self.renaming = ren

        def r(x):
            return ren.get(x, x) if x else x

        return [
            dataclasses.replace(
                fi, name=r(fi.name), conjugate=r(fi.conjugate), source=r(fi.source), source_of=r(fi.source_of)
            )
            for fi in infos
        ]


class _RenamedGaugeSector(_RenamedGhosts):
    """:class:`_RenamedGhosts` with the auxiliary fields renamed as well (``b_F -> nl_F``). Needs a numeric gauge
    parameter: ``spec.parameter_dimensions`` reads ``f"b_{factor}"`` only for a symbolic ``xi``."""

    renamed_kinds = ("ghost", "antighost", "auxiliary")


def renamed_model(sm, cls: type[Model] = _RenamedGhosts, **changes) -> Model:
    """The model ``sm`` rebuilt as ``cls`` (default names for ``cls = Model``) with the spec fields ``changes``."""
    spec = {f.name: getattr(sm, f.name) for f in dataclasses.fields(sm) if f.init}
    return cls(**{**spec, **changes})


def _mapped(f: LocalFunctional, mapping, fields) -> LocalFunctional:
    """``f`` over the field table ``fields`` with the field symbols renamed by ``mapping``."""
    expr = f.expr
    for a, b in mapping.items():
        expr = expr.replace(a, b)
    return LocalFunctional(fields, expr)


def _symbols(renaming: dict[str, str]) -> tuple[dict, dict]:
    """The renaming as symbol maps ``(new -> old, old -> new)``."""
    back = {field_symbol(new): field_symbol(old) for old, new in renaming.items()}
    forth = {field_symbol(old): field_symbol(new) for old, new in renaming.items()}
    return back, forth


def _same(model, back, f1: LocalFunctional, f2: LocalFunctional) -> bool:
    """``f1`` (over ``model``) equals ``f2`` of the renamed model mapped back: exact equality of the canonical densities,
    else the certified zero test."""
    diff = integrate(f1 - _mapped(f2, back, model.fields))
    return diff.is_zero() or is_zero(model, diff)


def test_field_names_are_looked_up(sm, brst, store):
    """Open issue 7: on a model whose ghosts, antighosts and ghost sources carry non-default names,
    ``BRST`` and the ``baction`` functions give the results of the default-named model (mapped back by the renaming;
    exact equality of the canonical densities, else the certified zero test)."""
    other = renamed_model(sm)
    ren = other.renaming
    assert set(ren) & set(other.fields) == set()
    back, forth = _symbols(ren)
    b2 = BRST(other)

    def same(f1: LocalFunctional, f2: LocalFunctional) -> bool:
        return _same(sm, back, f1, f2)

    assert b2.gauge_sector("G").ghost == ren["gh_G"]
    assert brst.gauge_sector("W").antighost == "agh_W"
    assert same(brst.action, b2.action)
    assert same(brst.breaking, b2.breaking)
    assert {(ren.get(p.field, p.field), ren.get(p.source, p.source), p.sign, p.side) for p in brst.pairs} == {
        (p.field, p.source, p.sign, p.side) for p in b2.pairs
    }
    for factor in sm.factors:
        assert same(breaking_by_factor(brst)[factor], breaking_by_factor(b2)[factor])
        assert same(ghost_direction(brst, factor), ghost_direction(b2, factor))
        assert same(coupling_direction(brst, factor), coupling_direction(b2, factor))
    F = unit(store, "DeltaS1", 0)
    for x, y in zip(bd_split(brst, F), bd_split(b2, _mapped(F, forth, other.fields))):
        assert same(x, y)
    C = unit(store, "deltaS1", -1)
    C2 = _mapped(C, forth, other.fields)
    assert same(brst.quadratic_bilinear(C, F), b2.quadratic_bilinear(C2, _mapped(F, forth, other.fields)))


def test_auxiliary_names_are_looked_up(sm):
    """Open issue 7 for the auxiliary fields: in Feynman gauge (``xi = 1``, the report's gauge) a model whose
    auxiliary fields are renamed together with the ghosts, antighosts and ghost sources (:class:`_RenamedGaugeSector`)
    gives the results of the default-named model in the same gauge: ``gauge_sector``; ``S_0`` (its gauge-fixing part
    is ``s`` of ``omegabar (d.A + xi/2 b)``: the auxiliary field of the gauge fermion and the image ``s omegabar =
    b``); ``Delta_1``; the pairs; and the linear identities of report eq:linear-ids on ``S_0`` (``gauge_condition``,
    ``ghost_equation``; the latter fails on ``L_gf`` alone)."""
    feynman = GaugeFixing("linear_covariant", Expression.num(1))
    plain = renamed_model(sm, Model, gauge_fixing=feynman)
    other = renamed_model(sm, _RenamedGaugeSector, gauge_fixing=feynman)
    ren = other.renaming
    assert {"b_G", "b_W", "b_B"} <= set(ren)
    assert set(ren) & set(other.fields) == set()
    back, _ = _symbols(ren)
    b1, b2 = BRST(plain), BRST(other)
    for factor in sm.factors:
        assert b1.gauge_sector(factor).auxiliary == f"b_{factor}"
        assert b2.gauge_sector(factor).auxiliary == ren[f"b_{factor}"]
    assert _same(plain, back, b1.gauge_fixing, b2.gauge_fixing)
    assert _same(plain, back, b1.action, b2.action)
    assert _same(plain, back, b1.breaking, b2.breaking)
    assert {(ren.get(p.field, p.field), ren.get(p.source, p.source), p.sign, p.side) for p in b1.pairs} == {
        (p.field, p.source, p.sign, p.side) for p in b2.pairs
    }
    simp = other.simplifier()
    for factor in sm.factors:
        assert b2.gauge_condition(b2.action, factor).simplify(simp).is_zero(), factor
        assert b2.ghost_equation(b2.action, factor).simplify(simp).is_zero(), factor
        assert not b2.ghost_equation(b2.gauge_fixing, factor).simplify(simp).is_zero(), factor
