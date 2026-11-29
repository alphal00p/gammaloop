"""Independent review of the three-family run (stage D review): the results of ``python -m hepkit_renorm sm``
verified without the driver's comparison code, without the package's flavour layer (:mod:`hepkit_renorm.flavour`,
:mod:`hepkit_renorm.flavour_checks`) and without its evaluators, in explicit flavour components (``N_f = 3``,
flavour labels summed explicitly, explicit random complex Yukawa matrices with independent formal conjugates).

Data: the golden three-family run of the package (``tests/data/sm_solve_golden.json``, ``sm_store.json.gz``,
``sm_order_data.json.gz``) or a finished run directory ``HEPKIT_RENORM_SM3_RUN`` (its ``run_report.json``,
``sm_store.json``, ``sm_order_data.json``).

Expectations, derived here (units ``1/(16 pi^2)``, poles ``1/eps``; dictionary in ``tests/independent_flavour.py``
and in the docstrings below):

* constants and beta functions: the gauge sector from the one-family constants of ``final_counterterms.json``
  plus ``N_f - 1`` times the fermion-loop part of one family (only closed fermion loops depend on ``N_f``); the
  Yukawa, quartic and mass beta functions from Luo and Xiao, hep-ph/0207271 eq. (3)-(4) (one loop), with the
  dictionary from their Lagrangian ``-L = ebar F_L phi^+ l + dbar F_D phi^+ q + ubar H phi^{c+} q + h.c. + m^2
  phi^+ phi + lambda/2 (phi^+ phi)^2`` (``phi^c = i tau_2 phi^*`` = our ``Htilde``) to ours: ``F_L = y_e^dagger``,
  ``F_D = y_d^dagger``, ``H = y_u^dagger``, ``lambda_LX = 2 lambda``, ``g_1^2 = 5/3 g'^2``; the field
  renormalisations from the flavour flow of the one-loop self-energies (``Qbar_i (y_u y_u^dagger)_ij Q_j`` from the
  ``U H`` loop, ``Ubar (y_u^dagger y_u) U``, ...) with the one-family coefficients;
* the singular counterterm on every class: the Feynman rules of stage A's independent review with the flavour
  identity replaced by ``delta Z_f`` (kinetic), ``delta Z_f - C_ad`` (gauge vertex), the Yukawa matrix by
  ``delta y + (delta Z_row y + y delta Z_col + delta Z_H y)/2`` (bare Lagrangian), the fermion-loop sums by ``N_f``
  and ``y_k^2`` by ``Tr(y_k y_k^dagger)``;
* the restoring counterterm on every class: ``stageD/run_sm/RESULTS.md`` sec. 5 (the matrices ``nu_fr``, traces,
  ``N_f`` times the pure-gauge terms);
* ``V_X + V_{b DeltaS} = 0`` on every ghost-number-1 class (D = 4, physical spinors);
* spurion covariance and invariance under a permutation of the generations of every entry of order 1 and of
  ``X_1``; hermiticity of the counterterm action.
"""

from __future__ import annotations

import gzip
import json
import re
import os
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from independent_flavour import (
    MATRICES,
    FlavourEvaluator,
    FlavourPoint,
    eye,
    flavour_key,
    frac,
    inv,
    mm,
    random_gl,
    role,
    rotate,
    tr,
)
from independent_support import P
from symbolica import Expression
from test_independent_v5_v8_run import _dot, _lor, _physical, _plain, _quartic_trace, _spin

from hepkit_renorm import builtin_model
from hepkit_renorm.functional import LocalFunctional
from hepkit_renorm.store import OrderStore

pytestmark = [pytest.mark.requires_licence,
              pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")]

DATA = Path(__file__).parent / "data"
NF = 3
COUPLING = {"G": "g_s", "W": "g", "B": "gp"}


# ---------------------------------------------------------------------------------------------- the run
@pytest.fixture(scope="module")
def sm3():
    return builtin_model("sm")


@pytest.fixture(scope="module")
def run_data(sm3):
    """``(results, store, X_1)``: the results (constants, beta, gamma as flavour tensors), the order store and
    ``X_1`` of the golden three-family run or of ``HEPKIT_RENORM_SM3_RUN``."""
    given = os.environ.get("HEPKIT_RENORM_SM3_RUN")
    if given:
        d = Path(given)
        results = json.loads((d / "run_report.json").read_text())["results"]["1"]
        store_text = (d / "sm_store.json").read_text()
        order = json.loads((d / "sm_order_data.json").read_text())
    else:
        results = json.loads((DATA / "sm_solve_golden.json").read_text())
        store_text = gzip.decompress((DATA / "sm_store.json.gz").read_bytes()).decode()
        order = json.loads(gzip.decompress((DATA / "sm_order_data.json.gz").read_bytes()).decode())
    store = OrderStore.from_json(sm3, store_text)
    X1 = LocalFunctional(sm3.fields, Expression.parse(order["orders"][0]["X"]), _canonical=True)
    return results, store, X1


@pytest.fixture(scope="module")
def golden1():
    return json.loads((DATA / "final_counterterms.json").read_text())


def _entry(store, name) -> LocalFunctional:
    e = store.entry(name)
    (power,) = e.powers
    return e.coefficient(power)


# ---------------------------------------------------------------------------------------------- invariants
class Inv:
    """The group invariants and the flavour matrices of one point (independent of the run)."""

    def __init__(self, pt: FlavourPoint, model, nf: int = NF) -> None:
        self.pt = pt
        v = pt.params
        self.v = v
        gs2, g2, gp2 = (v[n] ** 2 % P for n in ("g_s", "g", "gp"))
        self.gs2, self.g2, self.gp2 = gs2, g2, gp2
        self.C_ad = {"G": 3 * gs2 % P, "W": 2 * g2 % P, "B": 0}
        self.S_H = {"G": 0, "W": frac(Fraction(1, 2)) * g2 % P, "B": frac(Fraction(1, 2)) * gp2 % P}
        self.C_H = (frac(Fraction(3, 4)) * g2 + frac(Fraction(1, 4)) * gp2) % P
        # per family: S^(r) = sum over Weyl multiplets of T(R) x (dimension of the rest), Y^2 x dimension for U(1)
        S1 = {"G": 0, "W": 0, "B": 0}
        self.C_f = {}
        for f, fm in model.fermions.items():
            dims = {"G": 3 if fm.reps.get("G") not in (None, "1") else 1,
                    "W": 2 if fm.reps.get("W") not in (None, "1") else 1}
            y = Fraction(fm.reps.get("B", "0"))
            S1["G"] += Fraction(1, 2) * dims["W"] if dims["G"] == 3 else 0
            S1["W"] += Fraction(1, 2) * dims["G"] if dims["W"] == 2 else 0
            S1["B"] += y * y * dims["G"] * dims["W"]
            self.C_f[f] = (frac(Fraction(4, 3)) * gs2 * (dims["G"] == 3) + frac(Fraction(3, 4)) * g2 * (dims["W"] == 2)
                           + frac(y * y) * gp2) % P
        self.S1 = {"G": frac(S1["G"]) * gs2 % P, "W": frac(S1["W"]) * g2 % P, "B": frac(S1["B"]) * gp2 % P}
        self.S = {r: nf * s % P for r, s in self.S1.items()}
        # matrices: Y and the formal daggers Yd = Yc^T
        L = pt.letters()
        self.Yu, self.Yd, self.Ye = L["y_u"], L["y_d"], L["y_e"]
        self.Yud, self.Ydd, self.Yed = L["y_u^dag"], L["y_d^dag"], L["y_e^dag"]
        uu, dd, ee = mm(self.Yu, self.Yud), mm(self.Yd, self.Ydd), mm(self.Ye, self.Yed)
        self.uu, self.dd, self.ee = uu, dd, ee
        self.Y2 = (3 * tr(uu) + 3 * tr(dd) + tr(ee)) % P
        self.Y4 = (3 * tr(mm(uu, uu)) + 3 * tr(mm(dd, dd)) + tr(mm(ee, ee))) % P
        one = eye(pt.nf)
        # field renormalisations: delta Z_f = -(C_f 1 + Yc_f) (flavour flow of the self-energies, module docstring)
        yc = {"Q": (uu + dd) * frac(Fraction(1, 2)) % P, "U": mm(self.Yud, self.Yu), "D": mm(self.Ydd, self.Yd),
              "L": ee * frac(Fraction(1, 2)) % P, "E": mm(self.Yed, self.Ye)}
        self.dZ = {f: (-(self.C_f[f] * one + yc[f])) % P for f in yc}
        self.dZ_H = (2 * self.C_H - self.Y2) % P
        lam, m2 = v["lambda"], v["m2"]
        # Luo-Xiao, one loop, in our variables (module docstring): beta_y = B_y y with B_y hermitian
        gauge = {"y_u": (frac(Fraction(17, 12)) * gp2 + frac(Fraction(9, 4)) * g2 + 8 * gs2) % P,
                 "y_d": (frac(Fraction(5, 12)) * gp2 + frac(Fraction(9, 4)) * g2 + 8 * gs2) % P,
                 "y_e": (frac(Fraction(15, 4)) * gp2 + frac(Fraction(9, 4)) * g2) % P}
        h = frac(Fraction(3, 2))
        self.B = {"y_u": (h * (uu - dd) + (self.Y2 - gauge["y_u"]) * one) % P,
                  "y_d": (h * (dd - uu) + (self.Y2 - gauge["y_d"]) * one) % P,
                  "y_e": (h * ee + (self.Y2 - gauge["y_e"]) * one) % P}
        self.beta = {n: mm(self.B[n], L[n]) for n in MATRICES}
        self.beta_dag = {n: mm(L[n + "^dag"], self.B[n]) for n in MATRICES}
        # lambda_LX = 2 lambda: 2 beta_lambda = 12 (2 lambda)^2 - (9/5 g1^2 + 9 g2^2)(2 lambda) + (27/100 g1^4 +
        # 9/10 g1^2 g2^2 + 9/4 g2^4) + 4 Y2 (2 lambda) - 4 H(S), g1^2 = 5/3 gp^2, H(S) = Y4
        g1s = frac(Fraction(5, 3)) * gp2 % P
        b_lx = (12 * (2 * lam) ** 2 - (frac(Fraction(9, 5)) * g1s + 9 * g2) * 2 * lam
                + frac(Fraction(27, 100)) * g1s ** 2 + frac(Fraction(9, 10)) * g1s * g2 + frac(Fraction(9, 4)) * g2 ** 2
                + 4 * self.Y2 * 2 * lam - 4 * self.Y4) % P
        self.beta_lambda = b_lx * frac(Fraction(1, 2)) % P
        # beta_m2 = m^2 [6 lambda_LX + 2 Y2 - 9/10 g1^2 - 9/2 g2^2]
        self.beta_m2 = m2 * (12 * lam + 2 * self.Y2 - frac(Fraction(9, 10)) * g1s - frac(Fraction(9, 2)) * g2) % P
        half = frac(Fraction(1, 2))
        self.dy = {n: self.beta[n] * half % P for n in MATRICES}
        self.dy_dag = {n: self.beta_dag[n] * half % P for n in MATRICES}
        self.dlambda = self.beta_lambda * half % P
        self.dm2 = self.beta_m2 * half % P

    def vertex_matrix(self, name: str, dagger: bool = False) -> np.ndarray:
        """``delta y + (delta Z_row y + y delta Z_col + delta Z_H y)/2`` (``f_0 = Z^(1/2) f``, ``fbar_0 = fbar
        Z^(1/2)``, ``H_0 = Z_H^(1/2) H``) or its formal dagger."""
        row, col = MATRICES[name]
        L = self.pt.letters()
        half = frac(Fraction(1, 2))
        if not dagger:
            y = L[name]
            return (self.dy[name] + half * (mm(self.dZ[row], y) + mm(y, self.dZ[col]) + self.dZ_H * y)) % P
        yd = L[name + "^dag"]
        return (self.dy_dag[name] + half * (mm(yd, self.dZ[row]) + mm(self.dZ[col], yd) + self.dZ_H * yd)) % P


# ---------------------------------------------------------------------------------------------- 1. constants
def _gauge_constants(golden1, nf: int) -> dict[str, dict[str, Fraction]]:
    """The gauge-sector constants at ``nf`` families, as ``{name: {coupling: coefficient of coupling^2}}``: one
    family (``final_counterterms.json``) plus ``nf - 1`` times the fermion-loop part ``-2/3 S1^(r)`` of ``delta
    Z_A`` (also in ``delta Z_omega = delta Z_A + 2 (Ztilde_3 - 1)``: the ghost self-energy has no fermion loop) and
    ``-1/2`` of it in ``delta Z_g`` (``beta_g = b g^3``, ``b_3 = -11 + 4/3 N_f``, ...)."""
    z = golden1["delta_S"]["Z_factors"]["values_in_kappa_units"]
    S1 = {"G": Fraction(2), "W": Fraction(2), "B": Fraction(10, 3)}           # per family, sum over Weyl multiplets
    import sympy

    def coef(text, c):
        return Fraction(str(sympy.sympify(text).coeff(sympy.Symbol(c), 2)))

    out = {}
    for r, c in COUPLING.items():
        f = -Fraction(2, 3) * S1[r] * (nf - 1)
        out[f"Z[{r}]"] = coef(z["dZ_A"][r], c) + f
        out[f"Z[gh_{r}]"] = coef(z["dZ_omega"][r], c) + f
        out[f"d[{c}]"] = coef(z["dZ_g"][r], c) - f / 2               # delta g = (delta Z_g) g
    return out


def test_gauge_constants_one_family_limit_and_three_families(run_data, golden1):
    """Gauge-sector constants: the N_f formula reproduces the standard b coefficients and the run."""
    results, _, _ = run_data
    one = _gauge_constants(golden1, 1)
    three = _gauge_constants(golden1, 3)
    # beta_g = 2 delta g: b_3 = -11 + 4 N_f/3, b_2 = -22/3 + 4 N_f/3 + 1/6, b_1 = 20 N_f/9 + 1/6
    for nf, c in ((1, one), (3, three)):
        assert 2 * c["d[g_s]"] == -11 + Fraction(4, 3) * nf
        assert 2 * c["d[g]"] == Fraction(-22, 3) + Fraction(4, 3) * nf + Fraction(1, 6)
        assert 2 * c["d[gp]"] == Fraction(20, 9) * nf + Fraction(1, 6)
    cons = results["constants"]
    pt = FlavourPoint(builtin_model("sm"), 4, 1)
    for name, coef in three.items():
        r = name[2:-1].replace("gh_", "")
        c = COUPLING.get(r, r)
        val = pt.params[c]
        expect = frac(coef) * val ** 2 % P * (val if name.startswith("d[") else 1) % P
        assert set(cons[name]) == {"1"}, (name, cons[name])
        assert pt.scalar(cons[name]["1"]) == expect, (name, cons[name], coef)


@pytest.mark.parametrize("seed", [1, 2])
def test_matrix_constants_and_beta_functions(run_data, sm3, seed):
    """delta Z_f, delta Z_H, delta y_k, delta lambda, delta m^2 and the beta functions at random complex matrices
    (independent formal conjugates) against the literature (Luo-Xiao) and the flavour flow; gamma = -delta Z."""
    results, _, _ = run_data
    pt = FlavourPoint(sm3, 4, 100 + seed)
    iv = Inv(pt, sm3)
    cons, beta, gamma = results["constants"], results["beta"], results["gamma"]
    bad = []
    for f in ("Q", "U", "D", "L", "E"):
        if not np.array_equal(pt.tensor(cons[f"Z[{f}]"]), iv.dZ[f]):
            bad.append(f"Z[{f}]")
        if not np.array_equal(pt.tensor(gamma[f]), (-iv.dZ[f]) % P):
            bad.append(f"gamma[{f}]")
    if pt.tensor(cons["Z[H]"])[0, 0] != iv.dZ_H or pt.tensor(gamma["H"])[0, 0] != (-iv.dZ_H) % P:
        bad.append("Z[H]")
    for n in MATRICES:
        if not np.array_equal(pt.tensor(cons[f"d[{n}]"]), iv.dy[n]):
            bad.append(f"d[{n}]")
        if not np.array_equal(pt.tensor(beta[n]), iv.beta[n]):
            bad.append(f"beta[{n}]")
    if pt.tensor(cons["d[lambda]"])[0, 0] != iv.dlambda or pt.tensor(beta["lambda"])[0, 0] != iv.beta_lambda:
        bad.append("lambda")
    if pt.tensor(cons["d[m2]"])[0, 0] != iv.dm2 or pt.tensor(beta["m2"])[0, 0] != iv.beta_m2:
        bad.append("m2")
    assert not bad, bad


def test_matrix_constants_one_family_limit(golden1, sm3):
    """The matrix formulas at N_f = 1 with real Yukawas equal the one-family constants of the report."""
    import sympy

    z = golden1["delta_S"]["Z_factors"]["values_in_kappa_units"]
    pt = FlavourPoint(sm3, 4, 7, nf=1)
    for n in MATRICES:                                   # real: conj(y) = y
        pt.Yc[n] = pt.Y[n].copy()
    iv = Inv(pt, sm3, nf=1)
    vals = {sympy.Symbol(k): v for k, v in pt.params.items()}
    for n in MATRICES:
        vals[sympy.Symbol(n)] = int(pt.Y[n][0, 0])

    def ev(text):
        e = sympy.sympify(text.replace("lambda", "lam"))
        e = e.subs({sympy.Symbol("lam"): pt.params["lambda"]})
        num, den = sympy.fraction(sympy.together(e.subs(vals)))
        return int(num) % P * pow(int(den), -1, P) % P

    for f in ("Q", "U", "D", "L", "E"):
        assert iv.dZ[f][0, 0] == ev(z["dZ_f"][f]), f
    assert iv.dZ_H == ev(z["dZ_H"])
    for k in ("u", "d", "e"):
        assert iv.dy[f"y_{k}"][0, 0] == ev(z["dy"][k]), k
    assert iv.dlambda == ev(z["dlambda"])
    assert iv.dm2 == ev(z["dm2"])


# ---------------------------------------------------------------------------------------------- evaluation helpers
def _value(pt: FlavourPoint, F: LocalFunctional, legs, moms, pols, mats=None, cache=None) -> int:
    key = (id(F), tuple((l.field, l.momentum) for l in legs))
    if cache is not None and key in cache:
        expr = cache[key]
    else:
        expr = F.vertex_function(legs)
        if cache is not None:
            cache[key] = expr
    if mats is None:
        return pt.ev.value(expr, pols, moms)
    params = dict(pt.params)
    if not pt.model.flavour_matrices:                 # one generation, real Yukawa couplings: y is a scalar
        params.update({n: int(Y[0, 0]) for n, (Y, _) in mats.items()})
    return FlavourEvaluator(pt.D, params, pt.nf, mats).value(expr, pols, moms)


def _barred(pt, legs, moms, pols):
    m = pt.ev.bar_mask
    bm = {k: v * m % P for k, v in moms.items()}
    bp = dict(pols)
    for leg in legs:
        for lab in leg.labels:
            if pt.ev.space(lab)[0] == "lor":
                key = pt.ev.label_key(lab)
                bp[key] = pols[key] * m % P
    return bm, bp


def _deltas(pt, la, lb, pols, M=None) -> int:
    """Group Kronecker deltas of two legs of one multiplet; the flavour slot contracted with ``M`` (identity by
    default) from the start leg ``la`` to the end leg ``lb``."""
    out, flav = 1, False
    for a, b in zip(la.labels, lb.labels):
        sp = pt.ev.space(a)
        if sp[0] in ("lor", "spin"):
            continue
        ka, kb = pt.ev.label_key(a), pt.ev.label_key(b)
        if sp[0] == "flav":
            flav = True
            m = eye(pt.nf) if M is None else M
            out = out * int(mm(pols[ka], m, pols[kb])) % P
        else:
            out = out * _plain(pols[ka], pols[kb]) % P
    if M is not None and not flav:                    # one generation: no flavour slot, M is 1 x 1
        out = out * int(M[0, 0]) % P
    return out


def _with_start_matrix(pt, legs, pols, M):
    """``(polarisations, factor)``: the start flavour polarisation replaced by ``M^T e_s``, so that a flavour delta
    between the start and the end leg evaluates to ``e_s^T M e_e``; without flavour slots (one generation) the
    polarisations unchanged and the factor ``M[0, 0]``."""
    new, factor = dict(pols), 1
    starts = [leg for leg in legs if role(pt.model, leg.field) == "start"]
    for leg in starts:
        k = flavour_key(pt, leg)
        new[k] = mm(M.T, pols[k])
    if not starts:
        factor = int(M[0, 0])
    return new, factor


def _mats_replaced(pt, iv: Inv, name):
    """Matrices with ``y_name -> M`` and ``conj(y_name) -> (M^dagger)^T`` (``M`` = :meth:`Inv.vertex_matrix`)."""
    mats = pt.matrices()
    mats[name] = (iv.vertex_matrix(name), iv.vertex_matrix(name, dagger=True).T % P)
    return mats


# ---------------------------------------------------------------------------------------------- 2. deltaS^(1)
def _expected_singular(pt: FlavourPoint, model, tree, fields, cache):
    """V of C (units 1/(16 pi^2 eps)) at explicit flavour components; None: no rule (must vanish)."""
    fi = [model.fields[f] for f in fields]
    kinds = sorted(x.kind for x in fi)
    iv = Inv(pt, model, pt.nf)
    legs = pt.legs(fields)
    moms, pols = pt.data(legs)
    ev = pt.ev

    def tree_v(bar=False, p=None, mats=None):
        p = pols if p is None else p
        if bar:
            m, p = _barred(pt, legs, moms, p)
            return _value(pt, tree, legs, m, p, mats, cache)
        return _value(pt, tree, legs, moms, p, mats, cache)

    factors = {x.factor for x in fi if x.factor is not None}
    r = next(iter(factors)) if len(factors) == 1 else None
    C_ad, S, S_H, C_H, Y2 = iv.C_ad, iv.S, iv.S_H, iv.C_H, iv.Y2
    f = frac
    if kinds == ["gauge", "gauge"] and len(factors) == 1:
        a, b = legs
        k = moms[1]
        e1, e2 = pols[_lor(pt, a)], pols[_lor(pt, b)]
        dl = _deltas(pt, a, b, pols)
        bar, hat = ev.bar_mask, ev.hat_mask
        T = (_dot(pt, k, k) * _dot(pt, e1, e2) - _plain(k, e1) * _plain(k, e2)) % P
        Tb = (_dot(pt, k, k, bar) * _dot(pt, e1, e2, bar) - _plain(k, e1, bar) * _plain(k, e2, bar)) % P
        Th = _dot(pt, k, k, hat) * _dot(pt, e1, e2, bar) % P
        c1 = (f(Fraction(5, 3)) * C_ad[r] - f(Fraction(1, 3)) * S_H[r]) % P
        c2, c3 = f(Fraction(2, 3)) * S[r] % P, f(Fraction(1, 3)) * S[r] % P
        assert tree_v() == (-T * dl) % P
        return (-(c1 * T - c2 * Tb - c3 * Th) * dl) % P, legs, moms, pols
    if kinds == ["gauge"] * 3 and r is not None:
        return ((f(Fraction(2, 3)) * C_ad[r] - f(Fraction(1, 3)) * S_H[r]) * tree_v()
                - f(Fraction(2, 3)) * S[r] * tree_v(True)) % P, legs, moms, pols
    if kinds == ["gauge"] * 4 and r is not None:
        return (-f(Fraction(1, 3)) * (C_ad[r] + S_H[r]) * tree_v() - f(Fraction(2, 3)) * S[r] * tree_v(True)) % P, \
            legs, moms, pols
    if kinds == ["antighost", "ghost"] and r is not None:
        return f(Fraction(1, 2)) * C_ad[r] * tree_v() % P, legs, moms, pols
    if kinds == ["antighost", "gauge", "ghost"] and r is not None:
        return -f(Fraction(1, 2)) * C_ad[r] * tree_v() % P, legs, moms, pols
    srcs = [x for x in fi if x.kind == "source"]
    if len(srcs) == 1 and kinds.count("ghost") >= 1:
        target = model.fields[srcs[0].source_of]
        gf = next(x.factor for x in fi if x.kind == "ghost")
        if target.kind == "gauge" and kinds == ["ghost", "source"]:
            return f(Fraction(1, 2)) * C_ad[gf] * tree_v() % P, legs, moms, pols
        if (target.kind == "gauge" and kinds == ["gauge", "ghost", "source"]) or \
                (target.kind == "ghost" and kinds == ["ghost", "ghost", "source"]) or \
                target.kind in ("fermion", "fermion_bar", "scalar", "scalar_conj"):
            return -f(Fraction(1, 2)) * C_ad[gf] * tree_v() % P, legs, moms, pols
    if kinds == ["fermion", "fermion_bar"]:
        order = sorted(fields, key=lambda x: 0 if model.fields[x].kind == "fermion_bar" else 1)
        legs = pt.legs(order)
        moms, pols = pt.data(legs)
        lb, lf = legs
        mult = model.fields[lf.field].multiplet
        k = moms[lf.momentum]
        eb, ef = pols[_spin(pt, lb)], pols[_spin(pt, lf)]
        slash = sum(ev.metric[m] * k[m] * ev.gammas[m] for m in range(pt.D)) % P
        slashbar = sum(ev.metric[m] * k[m] * ev.gammas[m] for m in range(4)) % P
        one = np.eye(ev.S, dtype=object)
        proj = (one + (-1 if model.fields[lf.field].chirality == "L" else 1) * ev.g5) * frac(Fraction(1, 2)) % P
        assert _value(pt, tree, legs, moms, pols, None, cache) == \
            int(eb.dot(slash % P).dot(ef) % P) * _deltas(pt, lb, lf, pols) % P
        return int(eb.dot(slashbar.dot(proj) % P).dot(ef) % P) * _deltas(pt, lb, lf, pols, iv.dZ[mult]) % P, \
            legs, moms, pols
    if kinds == ["scalar", "scalar_conj"]:
        a, b = legs
        k = moms[1]
        dl = _deltas(pt, a, b, pols)
        p2, pb2, ph2 = (_dot(pt, k, k, m) for m in (None, ev.bar_mask, ev.hat_mask))
        m2 = iv.v["m2"]
        assert tree_v() == (p2 - m2) * dl % P
        # 2 C_H p^2 - Y2 (pbar^2 + 2/3 phat^2) - (delta m^2 + delta Z_H m^2)
        val = (2 * C_H * p2 - Y2 * pb2 - f(Fraction(2, 3)) * Y2 * ph2 - (iv.dm2 + iv.dZ_H * m2)) % P
        return val * dl % P, legs, moms, pols
    if kinds == ["gauge", "scalar", "scalar_conj"]:
        return ((2 * C_H - C_ad[r]) * tree_v() - Y2 * tree_v(True)) % P, legs, moms, pols
    if kinds == ["gauge", "gauge", "scalar", "scalar_conj"]:
        rs = [x.factor for x in fi if x.kind == "gauge"]
        return ((2 * C_H - C_ad[rs[0]] - C_ad[rs[1]]) * tree_v() - Y2 * tree_v(True)) % P, legs, moms, pols
    if kinds == ["scalar", "scalar", "scalar_conj", "scalar_conj"]:
        zz = (iv.dlambda * pow(iv.v["lambda"], -1, P) + 2 * iv.dZ_H) % P
        return zz * tree_v() % P, legs, moms, pols
    if kinds == ["fermion", "fermion_bar", "gauge"]:
        mult = next(x.multiplet for x in fi if x.kind == "fermion")
        rr = next(x.factor for x in fi if x.kind == "gauge")
        p, factor = _with_start_matrix(pt, legs, pols, (iv.dZ[mult] - C_ad[rr] * eye(pt.nf)) % P)
        return factor * tree_v(p=p) % P, legs, moms, pols
    if kinds in (["fermion", "fermion_bar", "scalar"], ["fermion", "fermion_bar", "scalar_conj"]):
        mults = {x.multiplet for x in fi if x.kind in ("fermion", "fermion_bar")}
        name = next(n for n, (row, col) in MATRICES.items() if {row, col} == mults)
        return tree_v(mats=_mats_replaced(pt, iv, name)), legs, moms, pols
    return None, legs, moms, pols


def _check_classes(functional, expected, model, tree, seeds, D, nf=NF):
    cache: dict = {}
    seen, bad, unlisted = 0, [], []
    for seed in seeds:
        pt = FlavourPoint(model, D, seed, nf=nf)
        for cls in functional.leg_classes():
            expect, legs, moms, pols = expected(pt, model, tree, cls, cache)
            got = _value(pt, functional, legs, moms, pols, None, cache) * pow(pt.lf, -1, P) % P   # units lf
            if expect is None:
                if got:
                    unlisted.append(cls)
                continue
            seen += 1
            if got != expect:
                bad.append(cls)
    return seen, sorted(set(bad)), sorted(set(unlisted))


def test_singular_counterterm_in_flavour_components(run_data, sm3):
    """deltaS^(1) of the run (invariant and evanescent part, D = 6) on every class at explicit flavour components
    equals the rules derived in the module docstring; no other class."""
    _, store, _ = run_data
    C = _entry(store, "deltaS1")
    tree = _entry(store, "S0")
    seen, bad, unlisted = _check_classes(C, _expected_singular, sm3, tree, (11,), 6)
    assert not unlisted, f"classes of deltaS without a rule: {unlisted}"
    assert not bad, f"classes that differ: {bad}"
    assert seen >= 45


def test_flavour_rules_at_one_generation_reproduce_stage_a():
    """Calibration of the expectations: the same rule functions at N_f = 1 (real Yukawa couplings) against stage A's
    one-family store (``tests/data/sm_one_family_store.json.gz``, whose deltaS^(1) and DeltaS^(1) the stage A review
    verified against the report), every class of deltaS^(1) and DeltaS^(1)."""
    sm1 = builtin_model("sm_one_family")
    store = OrderStore.from_json(sm1, gzip.decompress((DATA / "sm_one_family_store.json.gz").read_bytes()).decode())
    tree = _entry(store, "S0")
    for name, expected, n in (("deltaS1", _expected_singular, 45), ("DeltaS1", _expected_finite, 30)):
        seen, bad, unlisted = _check_classes(_entry(store, name), expected, sm1, tree, (12,), 6, nf=1)
        assert not unlisted and not bad and seen >= n, (name, seen, bad, unlisted)


# ---------------------------------------------------------------------------------------------- 3. DeltaS^(1)
def _nu(iv: Inv) -> dict[tuple[str, str], np.ndarray]:
    """RESULTS.md sec. 1: C_f 1 + nu_fr / 2 written as the coefficient matrix of the fermion-gauge vertex."""
    h = frac(Fraction(1, 2))
    q = frac(Fraction(1, 4))
    uU, dD, eE = mm(iv.Yud, iv.Yu), mm(iv.Ydd, iv.Yd), mm(iv.Yed, iv.Ye)
    z = np.zeros_like(iv.uu)
    return {("Q", "G"): (h * iv.uu + h * iv.dd) % P, ("Q", "W"): z, ("Q", "B"): (2 * iv.uu - iv.dd) % P,
            ("U", "G"): uU, ("U", "B"): q * uU % P, ("D", "G"): dD, ("D", "B"): (-h * dD) % P,
            ("L", "W"): z, ("L", "B"): iv.ee, ("E", "B"): h * eE % P}


def _expected_finite(pt: FlavourPoint, model, tree, fields, cache):
    """V of DeltaS^(1) (units 1/(16 pi^2)) from RESULTS.md sec. 5; None: no rule (must vanish)."""
    fi = [model.fields[f] for f in fields]
    kinds = sorted(x.kind for x in fi)
    iv = Inv(pt, model, pt.nf)
    legs = pt.legs(fields)
    moms, pols = pt.data(legs)
    ev = pt.ev
    factors = sorted({x.factor for x in fi if x.factor is not None})
    gs2 = iv.gs2
    tu, td, te = tr(iv.uu), tr(iv.dd), tr(iv.ee)

    def tree_v(bar=False, p=None):
        p = pols if p is None else p
        if bar:
            m, p = _barred(pt, legs, moms, p)
            return _value(pt, tree, legs, m, p, None, cache)
        return _value(pt, tree, legs, moms, p, None, cache)

    if kinds == ["gauge", "gauge"] and len(factors) == 1:
        r = factors[0]
        a, b = legs
        k = moms[1]
        e1, e2 = pols[_lor(pt, a)], pols[_lor(pt, b)]
        val = frac(Fraction(1, 3)) * iv.S[r] * _plain(k, e1, ev.bar_mask) % P * _plain(k, e2, ev.bar_mask) % P
        return val * _deltas(pt, a, b, pols) % P, legs, moms, pols
    if kinds == ["gauge"] * 3 and len(factors) == 1 and factors[0] != "B":
        return -frac(Fraction(1, 3)) * iv.S[factors[0]] * tree_v(True) % P, legs, moms, pols
    if kinds == ["gauge"] * 4:
        return pt.nf * _quartic_trace(pt, model, legs, pols) % P, legs, moms, pols
    if kinds == ["fermion", "fermion_bar", "gauge"]:
        mult = next(x.multiplet for x in fi if x.kind == "fermion")
        r = next(x.factor for x in fi if x.kind == "gauge")
        p, factor = _with_start_matrix(pt, legs, pols, (iv.C_f[mult] * eye(pt.nf) + _nu(iv)[(mult, r)]) % P)
        return (-factor * tree_v(p=p)) % P, legs, moms, pols
    srcs = [x for x in fi if x.kind == "source"]
    if len(srcs) == 1 and kinds.count("ghost") == 1 and \
            model.fields[srcs[0].source_of].kind in ("fermion", "fermion_bar"):
        r = next(x.factor for x in fi if x.kind == "ghost")
        return (-frac(Fraction(1, 4)) * iv.C_ad[r]) * tree_v() % P, legs, moms, pols
    if kinds == ["gauge", "scalar", "scalar_conj"] and factors[0] in ("W", "B"):
        return -iv.Y2 * frac(Fraction(1, 3)) * tree_v(True) % P, legs, moms, pols
    if kinds == ["gauge", "gauge", "scalar", "scalar_conj"]:
        if factors == ["G"]:
            a, b = [l for l in legs if model.fields[l.field].kind == "gauge"]
            h = [l for l in legs if model.fields[l.field].kind != "gauge"]
            val = -(tu + td) * gs2 % P * _deltas(pt, a, b, pols) % P * _deltas(pt, h[0], h[1], pols) % P
            return val * _dot(pt, pols[_lor(pt, a)], pols[_lor(pt, b)], ev.bar_mask) % P, legs, moms, pols
        coeff = {("W",): iv.Y2, ("B", "W"): tu + 2 * td,
                 ("B",): frac(Fraction(13, 3)) * tu + frac(Fraction(7, 3)) * td + 3 * te}.get(tuple(factors))
        if coeff is None:
            return None, legs, moms, pols
        return -coeff * tree_v(True) % P, legs, moms, pols
    return None, legs, moms, pols


def test_restoring_counterterm_in_flavour_components(run_data, sm3):
    """DeltaS^(1) of the run on every class at explicit flavour components equals RESULTS.md sec. 5 (fermion-gauge
    vertices with the matrices nu_fr, no Yukawa word on W, traces on the Higgs-gauge vertices, N_f x the pure
    gauge terms); no other class."""
    _, store, _ = run_data
    dS = _entry(store, "DeltaS1")
    tree = _entry(store, "S0")
    seen, bad, unlisted = _check_classes(dS, _expected_finite, sm3, tree, (21,), 6)
    assert not unlisted, f"classes of DeltaS without a rule: {unlisted}"
    assert not bad, f"classes that differ: {bad}"
    assert seen >= 30


def test_restoring_check_sees_a_trace_in_place_of_a_word(run_data, sm3, monkeypatch):
    """Negative control of the restoring check: the word y_u y_u^dag of the gluon-Q vertex replaced by
    Tr(y_u y_u^dag) 1 (identical at one family) or a word put on the W-Q vertex is seen."""
    _, store, _ = run_data
    dS, tree = _entry(store, "DeltaS1"), _entry(store, "S0")
    cls = tuple(sorted(("G", "Q", "Qbar"), key=sm3.fields.order))
    clsw = tuple(sorted(("W", "Q", "Qbar"), key=sm3.fields.order))
    good = _nu

    def wrong_trace(iv):
        out = good(iv)
        h = frac(Fraction(1, 2))
        out[("Q", "G")] = (h * tr(iv.uu) * eye(iv.pt.nf) + h * iv.dd) % P
        return out

    def wrong_w(iv):
        out = good(iv)
        out[("Q", "W")] = iv.uu
        return out

    for wrong, c in ((wrong_trace, cls), (wrong_w, clsw)):
        pt = FlavourPoint(sm3, 6, 23)
        expect, legs, moms, pols = _expected_finite(pt, sm3, tree, c, {})
        got = _value(pt, dS, legs, moms, pols) * pow(pt.lf, -1, P) % P
        assert got == expect
        monkeypatch.setattr(__import__(__name__), "_nu", wrong)
        pt = FlavourPoint(sm3, 6, 23)
        expect, legs, moms, pols = _expected_finite(pt, sm3, tree, c, {})
        assert _value(pt, dS, legs, moms, pols) * pow(pt.lf, -1, P) % P != expect
        monkeypatch.setattr(__import__(__name__), "_nu", good)


# ---------------------------------------------------------------------------------------------- 4. X_1 + b DeltaS
@pytest.mark.slow
def test_restoring_condition_at_random_complex_matrices(run_data, sm3):
    """V_{X_1} + V_{b DeltaS^(1)} = 0 on every ghost-number-1 class (D = 4, physical spinors, random matrices
    with independent conjugates)."""
    from hepkit_renorm.brst import BRST

    _, store, X1 = run_data
    dS = _entry(store, "DeltaS1")
    brst = BRST(sm3)
    bdS = LocalFunctional.integrate(brst.b(dS))
    classes = sorted(set(X1.leg_classes()) | set(bdS.leg_classes()))
    pt = FlavourPoint(sm3, 4, 31)
    bad, nonzero = [], 0
    for cls in classes:
        legs = pt.legs(cls)
        moms, pols = pt.data(legs)
        _physical(pt, sm3, legs, pols)
        x = _value(pt, X1, legs, moms, pols)
        nonzero += bool(x)
        if (x + _value(pt, bdS, legs, moms, pols) * pow(pt.lf, -1, P)) % P:          # DeltaS carries lf
            bad.append(cls)
    assert len(classes) >= 50 and nonzero >= 40
    assert not bad, bad


# ---------------------------------------------------------------------------------------------- 5. covariance
def _covariant(model, F: LocalFunctional, A_of, D: int, seed: int) -> tuple[int, list]:
    pt = FlavourPoint(model, D, seed)
    A = A_of(pt)
    nonzero, bad = 0, []
    for cls in F.leg_classes():
        legs = pt.legs(cls)
        moms, pols = pt.data(legs)
        expr = F.vertex_function(legs)
        v0 = pt.ev.value(expr, pols, moms)
        mats, rp = rotate(pt, A, legs, pols)
        v1 = FlavourEvaluator(D, pt.params, pt.nf, mats).value(expr, rp, moms)
        nonzero += bool(v0)
        if v0 != v1:
            bad.append(cls)
    return nonzero, bad


def _permutation(pt):
    perm = np.zeros((pt.nf, pt.nf), dtype=object)
    for i, j in enumerate((2, 0, 1)):
        perm[i, j] = 1
    return {f: perm for f in ("Q", "U", "D", "L", "E")}


@pytest.mark.slow
@pytest.mark.parametrize("entry", ["deltaS1", "DeltaS1", "bd_deltaS1", "bd_DeltaS1", "X1"])
def test_spurion_covariance_and_generation_permutation(run_data, sm3, entry):
    """Every entry of order 1 and X_1 is invariant under independent random GL(3) rotations of the five
    multiplets with the matrices as spurions, and under a cyclic permutation of the generations (D = 6)."""
    _, store, X1 = run_data
    F = X1 if entry == "X1" else _entry(store, entry)
    nz, bad = _covariant(sm3, F, random_gl, 6, 61)
    assert nz and not bad, (entry, bad)
    nz2, bad2 = _covariant(sm3, F, _permutation, 6, 62)
    assert nz2 and not bad2, (entry, bad2)


def test_covariance_negative_control(run_data, sm3):
    """The covariance test sees a broken flavour structure: y_u y_u^dag replaced by y_u^dag y_u in a Q vertex is
    not even well typed (U and Q rotate differently) and fails."""
    pt = FlavourPoint(sm3, 4, 71)
    A = random_gl(pt)
    legs = pt.legs(("G", "Q", "Qbar"))
    moms, pols = pt.data(legs)
    e = Expression.parse
    good = "conj(y_u(flav(70023),flav(1)))*y_u(flav(70033),flav(1))"
    wrong = "conj(y_u(flav(1),flav(70023)))*y_u(flav(1),flav(70033))"
    keys = {flavour_key(pt, l): l for l in legs if role(sm3, l.field)}
    assert set(keys) == {"hepkit_renorm::flav(70023)", "hepkit_renorm::flav(70033)"} or len(keys) == 2
    for text, ok in ((good, True), (wrong, False)):
        expr = e(text.replace("flav", "hepkit_renorm::flav").replace("y_u", "hepkit_renorm_cparam::y_u"))
        v0 = pt.ev.value(expr, pols, moms)
        mats, rp = rotate(pt, A, legs, pols)
        v1 = FlavourEvaluator(4, pt.params, pt.nf, mats).value(expr, rp, moms)
        assert (v0 == v1) == ok


# ---------------------------------------------------------------------------------------------- 6. hermiticity
@pytest.mark.slow
@pytest.mark.parametrize("entry", ["deltaS1", "DeltaS1"])
def test_counterterm_action_is_hermitian(run_data, sm3, entry):
    """F - F^dagger vanishes at explicit flavour components (D = 6; F^dagger from the package's formal
    conjugation, the zero test here)."""
    _, store, _ = run_data
    F = _entry(store, entry)
    G = LocalFunctional.integrate(F - F.conjugate())
    pt = FlavourPoint(sm3, 6, 81)
    bad, nz = [], 0
    for cls in F.leg_classes():
        legs = pt.legs(cls)
        moms, pols = pt.data(legs)
        nz += bool(pt.ev.value(F.vertex_function(legs), pols, moms))
        if pt.ev.value(G.vertex_function(legs), pols, moms):
            bad.append(cls)
    assert nz and not bad, bad


@pytest.mark.slow
@pytest.mark.parametrize("entry", ["deltaS1", "DeltaS1"])
def test_breaking_insertions_are_the_b_d_images(run_data, sm3, entry):
    """The stored breaking insertions ``bd_deltaS1``, ``bd_DeltaS1`` equal ``b_d`` of the stored counterterms at
    explicit flavour components (D = 6; ``b_d`` from the package, the zero test here)."""
    from hepkit_renorm.brst import BRST

    _, store, _ = run_data
    F = _entry(store, entry)
    G = _entry(store, "bd_" + entry)
    bdF = LocalFunctional.integrate(BRST(sm3).b_d(F))
    pt = FlavourPoint(sm3, 6, 83)
    classes = sorted(set(G.leg_classes()) | set(bdF.leg_classes()))
    bad, nz = [], 0
    for cls in classes:
        legs = pt.legs(cls)
        moms, pols = pt.data(legs)
        g = pt.ev.value(G.vertex_function(legs), pols, moms)
        nz += bool(g)
        if g != pt.ev.value(bdF.vertex_function(legs), pols, moms):
            bad.append(cls)
    assert nz and not bad, bad


def test_inverse_mod_p():
    pt = FlavourPoint(builtin_model("sm"), 4, 3)
    a = pt.random_matrix()
    assert np.array_equal(mm(a, inv(a)), eye(3))


# ---------------------------------------------------------------------------------------------- 7. written models
def _ckm(t12: Fraction, t23: Fraction, t13: Fraction, a: Fraction, b: Fraction):
    """A unitary CKM matrix over Q(i) in the PDG parametrisation (``s = 2t/(1+t^2)``, ``c = (1-t^2)/(1+t^2)``,
    ``e^{i delta} = (a + i b)/(a - i b)``), and its complex conjugate (``i -> -i``), as values in GF(P)."""
    from independent_support import IU

    sc = {}
    for k, t in (("12", t12), ("23", t23), ("13", t13)):
        sc["s" + k] = frac(2 * t / (1 + t * t))
        sc["c" + k] = frac((1 - t * t) / (1 + t * t))

    def mat(i_unit):
        e = (frac(a) + i_unit * frac(b)) * pow((frac(a) - i_unit * frac(b)) % P, -1, P) % P
        eb = pow(e, -1, P)
        s12, s23, s13, c12, c23, c13 = (sc[k] for k in ("s12", "s23", "s13", "c12", "c23", "c13"))
        v = [[c12 * c13, s12 * c13, s13 * eb],
             [-s12 * c23 - c12 * s23 * s13 * e, c12 * c23 - s12 * s23 * s13 * e, s23 * c13],
             [s12 * s23 - c12 * c23 * s13 * e, -c12 * s23 - s12 * c23 * s13 * e, c23 * c13]]
        return np.array(v, dtype=object) % P, e

    V, e = mat(IU)
    Vc, ec = mat((-IU) % P)
    return sc, V, Vc, e, ec


_CC = __import__("re").compile(r"complexconjugate\(([A-Za-z_0-9]+)\)")


def _coupling(pt, text: str, scale: Expression, moms) -> int:
    from test_independent_v5_v8_run import _parse_ufo

    c = (_parse_ufo(_CC.sub(r"cc__\1", text)) * scale).expand()
    return pt.ev._scalar(c, moms)


def _written_groups(doc, operators, wanted):
    rm = doc["hepkit_renorm"]["reverse_map"]["vertices"]
    groups: dict = {}
    for rule in doc["vertex_rules"]:
        rec = rm[rule["name"]]
        if rule["operator"] in operators and tuple(sorted(rec["fields"])) in wanted:
            groups.setdefault((rule["operator"], tuple(rec["particles"])), (rec, []))[1].append(rule)
    return groups


def _flavour_components(model, rec) -> list[int]:
    return [c[1] for comps, f in zip(rec["components"], rec["fields"]) for c in comps
            if model.fields[f].slots[c[0]].space.kind == "flavour"]


def _check_written(pt, store, doc, groups, n_per_class: int) -> tuple[int, list, int]:
    """Written couplings x colour x Lorentz (stage A's own UFO reader) against the store's vertex functions with
    the component slots set to unit vectors (reverse map) and the other slots contracted with random
    polarisations, legs in the written order (no Grassmann sign); ``n_per_class`` component patterns per
    (operator, leg class), flavour off-diagonal ones first. Returns (checked, failures, off-diagonal checked)."""
    from independent_support import IU
    from test_independent_v5_v8_run import _ufo_value

    model = pt.model
    lorentz = {x["name"]: x["structure"] for x in doc["lorentz_structures"]}
    couplings = {x["name"]: x["expression"] for x in doc["couplings"]}
    eps = Expression.parse("eps")
    by_class: dict = {}
    for (op, parts), (rec, rules) in sorted(groups.items()):
        diag = len(set(_flavour_components(model, rec))) <= 1
        by_class.setdefault((op, tuple(sorted(rec["fields"]))), []).append((diag, parts, rec, rules))
    checked, bad, offdiag = 0, [], 0
    for (op, _), items in sorted(by_class.items()):
        F = _entry(store, op)
        for diag, parts, rec, rules in sorted(items, key=lambda x: (x[0], x[1]))[:n_per_class]:
            legs = pt.legs(rec["fields"])
            moms, pols = pt.data(legs)
            for leg, comps in zip(legs, rec["components"]):
                for slot, comp in comps:
                    k = pt.ev.label_key(leg.labels[slot])
                    v = np.zeros(len(pols[k]), dtype=object)
                    v[comp] = 1
                    pols[k] = v
            expect = _value(pt, F, legs, moms, pols)
            wl = {}
            for k, leg in enumerate(legs, start=1):
                data = {"momentum": leg.momentum, "colrep": None}
                for lab in leg.labels:
                    sp, kk = pt.ev.space(lab), pt.ev.label_key(lab)
                    if sp[0] == "lor":
                        data["lor"] = pols[kk]
                    elif sp[0] == "spin":
                        data["spin"] = pols[kk]
                    elif sp[1] == "G":
                        data["col"], data["colrep"] = pols[kk], sp[0]
                wl[k] = data
            # both sides carry 1/(16 pi^2); the written coupling of a pole entry also 1/eps
            scale = eps if -1 in store.entry(op).powers else Expression.num(1)
            got = 0
            for rule in rules:
                for ci, col in enumerate(rule["color_structures"]):
                    cval = _ufo_value(pt, col, "colour", wl, moms)
                    for li, lname in enumerate(rule["lorentz_structures"]):
                        gc = rule["couplings"][ci][li]
                        if gc is None or not cval:
                            continue
                        got = (got + _coupling(pt, couplings[gc], scale, moms) * cval % P
                               * _ufo_value(pt, lorentz[lname], "lorentz", wl, moms)) % P
            checked += 1
            offdiag += not diag
            if got != IU * expect % P:
                bad.append((op, parts))
    return checked, bad, offdiag


WRITTEN_CLASSES = {
    tuple(sorted(c)) for c in (
        ("G", "Q", "Qbar"), ("B", "Q", "Qbar"), ("W", "Q", "Qbar"), ("G", "U", "Ubar"), ("B", "D", "Dbar"),
        ("B", "E", "Ebar"), ("B", "L", "Lbar"), ("Q", "Qbar"), ("U", "Ubar"), ("Qbar", "U", "Hdag"),
        ("Q", "Ubar", "H"), ("Qbar", "D", "H"), ("Q", "Dbar", "Hdag"), ("Lbar", "E", "H"), ("L", "Ebar", "Hdag"),
        ("Qbar", "D", "H", "gh_W"), ("Q", "Qbar", "gh_G"), ("Q", "Qbar", "gh_B"), ("D", "Dbar", "gh_B"),
        ("H", "Hdag", "B", "B"), ("H", "Hdag", "W", "W"), ("gh_G", "src_Q", "Q"), ("G", "G"),
        ("G", "gh_G", "Q", "Qbar"), ("W", "gh_W", "Q", "Qbar"),
    )
}


def _check_missing(pt, store, doc, groups) -> tuple[int, list]:
    """Completeness of the written components: for every written rule of the sample, the same components with every
    other pair of generations on its flavoured legs; where no rule is written the store's vertex must vanish."""
    model = pt.model
    rm = doc["hepkit_renorm"]["reverse_map"]["particles"]
    name = {(rec["field"], tuple(map(tuple, rec["components"]))): p for p, rec in rm.items()}
    written = set(groups)
    tested, bad = 0, []
    seen = set()
    for (op, parts), (rec, _) in sorted(groups.items()):
        flav_legs = [k for k, f in enumerate(rec["fields"]) if role(model, f)]
        if len(flav_legs) != 2:
            continue
        for i in range(NF):
            for j in range(NF):
                comps = [list(map(list, c)) for c in rec["components"]]
                for k in flav_legs:
                    g = i if role(model, rec["fields"][k]) == "start" else j
                    comps[k] = [[s, g] if model.fields[rec["fields"][k]].slots[s].space.kind == "flavour" else [s, c]
                                for s, c in comps[k]]
                new = tuple(name[(f, tuple(map(tuple, c)))] for f, c in zip(rec["fields"], comps))
                if (op, new) in written or (op, new) in seen:
                    continue
                seen.add((op, new))
                F = _entry(store, op)
                legs = pt.legs(rec["fields"])
                moms, pols = pt.data(legs)
                for leg, cc in zip(legs, comps):
                    for slot, comp in cc:
                        kk = pt.ev.label_key(leg.labels[slot])
                        v = np.zeros(len(pols[kk]), dtype=object)
                        v[comp] = 1
                        pols[kk] = v
                tested += 1
                if _value(pt, F, legs, moms, pols):
                    bad.append((op, new))
    return tested, bad


def _sm3_dir() -> Path:
    given = os.environ.get("HEPKIT_RENORM_SM3_RUN")
    if not given:
        pytest.skip("HEPKIT_RENORM_SM3_RUN (a finished three-family run with --mass-basis) is not set")
    return Path(given)


_WRAPPED = re.compile(r"(Bar|Hat)\(((?:idx|dummy)\([^()]*\))\)")


def _written_document(path: Path) -> dict:
    """A written model file as this module's UFO reader reads it: a file in format version 2 is shown in the
    version-1 encoding of the same content (reverse map at the top level; ``Bar(i)`` / ``Hat(i)`` wrappers as the
    markers ``bmhv::bar(i)`` / ``bmhv::hat(i)``), so that both versions of the writer are checked by one reader."""
    doc = json.loads(path.read_text())
    if doc.get("schema_version") != 2:
        return doc
    doc["hepkit_renorm"] = doc["extensions"]["hepkit_renorm"]
    for rec in doc["lorentz_structures"]:
        marks = dict.fromkeys(_WRAPPED.findall(rec["structure"]))
        body = _WRAPPED.sub(lambda m: m.group(2), rec["structure"])
        rec["structure"] = "*".join([body] + [f"bmhv::{kind.lower()}({ix})" for kind, ix in marks])
    return doc


@pytest.mark.slow
def test_written_model_against_the_store(run_data, sm3):
    """The general-matrix model ``sm_renormalised.json`` (own UFO reader) against the store, component by
    component, for a sample of every operator that includes flavour off-diagonal vertices."""
    from independent_support import IU

    d = _sm3_dir()
    _, store, _ = run_data
    doc = _written_document(d / "sm_renormalised.json")
    pt = FlavourPoint(sm3, 6, 91)
    pt.params["iu"] = IU
    for n in MATRICES:
        for i in range(NF):
            for j in range(NF):
                pt.params[f"{n}_{i + 1}_{j + 1}"] = int(pt.Y[n][i, j])
                pt.params[f"cc__{n}_{i + 1}_{j + 1}"] = int(pt.Yc[n][i, j])
    pt.ev = FlavourEvaluator(pt.D, pt.params, pt.nf, pt.matrices())
    groups = _written_groups(doc, ("S0", "deltaS1", "DeltaS1", "bd_deltaS1", "bd_DeltaS1"), WRITTEN_CLASSES)
    checked, bad, off = _check_written(pt, store, doc, groups, 3)
    assert not bad, bad
    assert checked >= 50 and off >= 25, (checked, off)
    tested, missing = _check_missing(pt, store, doc, groups)
    assert not missing, missing
    assert tested >= 10


@pytest.mark.slow
def test_written_mass_basis_model_against_the_store(run_data, sm3):
    """The mass-basis model ``sm_renormalised_mass_basis.json`` against the store evaluated at ``y_u = diag``,
    ``y_e = diag``, ``y_d = V diag`` with ``V`` an exactly unitary CKM matrix over Q(i) (own PDG parametrisation);
    the written CKM entries and their internal expressions are checked first."""
    import re

    from independent_support import IU

    d = _sm3_dir()
    _, store, _ = run_data
    doc = _written_document(d / "sm_renormalised_mass_basis.json")
    sc, V, Vc, e, ec = _ckm(Fraction(1, 3), Fraction(2, 7), Fraction(1, 5), Fraction(3), Fraction(2))
    assert np.array_equal(mm(V, Vc.T), eye(3))                    # unitary
    pt = FlavourPoint(sm3, 6, 92)
    pt.params["iu"] = IU
    D = {n: [pt.smp.element() for _ in range(NF)] for n in MATRICES}
    diag = {n: np.diag(np.array(D[n], dtype=object)) for n in MATRICES}
    pt.Y = {"y_u": diag["y_u"], "y_e": diag["y_e"], "y_d": mm(V, diag["y_d"])}
    pt.Yc = {"y_u": diag["y_u"], "y_e": diag["y_e"], "y_d": mm(Vc, diag["y_d"])}
    for n in MATRICES:
        for k in range(NF):
            pt.params[f"{n}_{k + 1}"] = int(D[n][k])
    for k, val in sc.items():
        pt.params["CKM_" + k] = val
    pt.params["CKM_phase"], pt.params["cc__CKM_phase"] = e, ec
    for i in range(NF):
        for j in range(NF):
            pt.params[f"CKM_{i + 1}_{j + 1}"] = int(V[i, j])
            pt.params[f"cc__CKM_{i + 1}_{j + 1}"] = int(Vc[i, j])
    pt.ev = FlavourEvaluator(pt.D, pt.params, pt.nf, pt.matrices())
    # the internal parameters as written
    params = {p["name"]: p for p in doc["parameters"]}
    for i in range(NF):
        for j in range(NF):
            text = params[f"CKM_{i + 1}_{j + 1}"]["expression"]
            assert _coupling(pt, text, Expression.num(1), {}) == V[i, j], (i, j, text)
    for k in ("12", "23", "13"):
        assert re.fullmatch(rf"\(1-CKM_s{k}\^2\)\^\(1/2\)", params[f"CKM_c{k}"]["expression"])
        assert (sc["c" + k] ** 2 + sc["s" + k] ** 2) % P == 1
    assert params["CKM_phase"]["expression"] == "exp(1𝑖*CKM_delta)"
    groups = _written_groups(doc, ("S0", "deltaS1", "DeltaS1", "bd_deltaS1", "bd_DeltaS1"), WRITTEN_CLASSES)
    checked, bad, off = _check_written(pt, store, doc, groups, 3)
    assert not bad, bad
    assert checked >= 50 and off >= 15, (checked, off)
