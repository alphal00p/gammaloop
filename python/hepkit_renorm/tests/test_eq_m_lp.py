"""Report eq:m-LP class by class at one loop (port of ``SCRATCHPAD/automation/stageE/scout_delta/check_LP.py``;
WORKPACKAGES section ``remainders``; GENERAL_BOOKKEEPING 2.4 at ``l = 1``):

    b_d deltaS^(1) + b_d DeltaS^(1) = -Lambda_1 + hatDelta^(1),
    i V_{Lambda_1} = sum_G K_f T G = (i/(16 pi^2)) (N0/eps + N1)        (class data, full spinors)
    V_{hatDelta^(1)} = Evan[(1/(16 pi^2)) sum N1] + Evan V_{b_d DeltaS^(1)}

In units of ``1/(16 pi^2)`` (``C`` = ``deltaS1`` at ``eps^-1``, ``DS`` = ``DeltaS1``, both without the loop factor, from
the package's own one-loop run of the model):

- pole: ``N0 + V_{b_d C} = 0`` (``D = 4, 6``; ``8`` with ``--runslow``, every class but :data:`PENTAGON`, whose
  ``D = 4, 6`` run is itself marked slow);
- finite: ``F := N1 + V_{b_d DS}`` vanishes in ``D = 4`` (it is purely evanescent) and equals ``V_hat`` on fresh
  samples in ``D = 6`` (and 8), with ``hat = eq_m_lp(R, DS) = R + Evan b_d DS``, ``R`` =
  :func:`~hepkit_renorm.matching.match_remainder` (the construction of ``orders.order_entries``); ``hat = 0`` in
  ``D = 4``.

Negative controls: without ``R`` the finite identity fails on ``(X, gh_X)`` in ``D = 6``; with the four-dimensional
part ``X_1 = -b DS`` added to ``hat`` (a remainder written "full") the check ``hat = 0`` in ``D = 4`` fails.
The model and the point are ``tests/data/chiral_qed.toml`` and ``tests/data/point_qed.json`` (provenance in the files).
"""

from __future__ import annotations

import gzip
import json
import os
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from hepkit_renorm.brst import BRST
from hepkit_renorm.class_results import ClassComputer, ResultCache
from hepkit_renorm.driver import RunOptions, renormalise
from hepkit_renorm.exact import default_field
from hepkit_renorm.functional import LocalFunctional
from hepkit_renorm.loopdata import ResolvedLoopData
from hepkit_renorm.matching import OrderContext, match_remainder
from hepkit_renorm.orders import eq_m_lp, loop_factor
from hepkit_renorm.spec import builtin_model, load_model
from hepkit_renorm.store import OrderStore, tree_store

pytestmark = pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")

DATA = Path(__file__).parent / "data"
PROCESSES = int(os.environ.get("HEPKIT_RENORM_PROCESSES", "4"))
SAMPLES = 3
SALT = 1777
"""Samples of the identities (the fits of ``match_remainder`` use their own salt, so these are fresh samples)."""


def point(name: str) -> dict[str, Fraction]:
    doc = json.loads((DATA / f"{name}.json").read_text())
    return {k: Fraction(v) for k, v in doc["point"].items()}


def unit(store: OrderStore, name: str, e: int) -> LocalFunctional:
    entry = store.entry(name)
    return LocalFunctional.integrate(entry.coefficient(e).scale(loop_factor(-entry.loop_order)))


QED_MODEL = load_model(DATA / "chiral_qed.toml")
QED_CLASSES = [tuple(c) for c in OrderContext(QED_MODEL).classes(1)]


class Setup:
    """The one-loop store of the model (the package's own run), the context at the point, the loop data."""

    def __init__(self, model, store: OrderStore, fixed: dict[str, Fraction], cache: Path):
        self.model = model
        self.brst = BRST(model)
        self.ctx = OrderContext(model, brst=self.brst, fixed=fixed)
        assert len(self.ctx.space) == 0, "every parameter is fixed"
        self.C = unit(store, "deltaS1", -1)
        self.DS = unit(store, "DeltaS1", 0)
        self.bdC = LocalFunctional.integrate(self.brst.b_d(self.C))
        self.bdDS = LocalFunctional.integrate(self.brst.b_d(self.DS))
        self.computer = ClassComputer(
            model, tree_store(model, self.brst), 1, cache=ResultCache(cache), processes=PROCESSES
        )
        self.data = ResolvedLoopData(self.computer, self.ctx.space, processes=PROCESSES, cache=ResultCache(cache))
        self.field = default_field()
        self._loops: dict = {}

    def loops(self, cls, D):
        """``(N0, N1, samples, fingerprinter)`` of the class in ``D`` on the identity samples (zero without graphs)."""
        key = (cls, D)
        if key not in self._loops:
            fp = self.ctx.fingerprinter(self.field, D)
            smp = fp.samples(list(cls), SAMPLES, SALT)
            if self.computer.records(cls)[1]:
                lau = self.computer.compute(cls, fp, smp).laurent
                support = {rk for rk, v in lau.coefficients.items() if np.any(np.asarray(v) % self.field.p)}
                assert all(r <= k for r, k in support), (cls, D, support)  # Lambda_1 has no key r > k (DESIGN V3)
                n0, n1 = lau.coefficient(0, 1), lau.coefficient(1, 1)
            else:
                n0 = n1 = np.zeros(SAMPLES, dtype=np.int64)
            self._loops[key] = (np.asarray(n0, dtype=object), np.asarray(n1, dtype=object), smp, fp)
        return self._loops[key]

    def remainder(self, cls, dims) -> LocalFunctional:
        if not self.computer.records(cls)[1]:
            return LocalFunctional(self.model.fields)
        return match_remainder(
            self.ctx, self.data, self.DS, [cls], dimensions=tuple(d for d in dims if d > 4)
        ).functional()

    def values(self, f: LocalFunctional, smp, fp) -> np.ndarray:
        return np.asarray(fp.functional(f, smp), dtype=object) % self.field.p


def check_class(setup: Setup, cls, dims, *, hat=None) -> dict:
    """The identities of the module docstring on one class; returns what failed (empty: eq:m-LP holds)."""
    p = setup.field.p
    if hat is None:
        hat = eq_m_lp(setup.model, setup.brst, setup.remainder(cls, dims), setup.DS)
    failed = {}
    for D in dims:
        n0, n1, smp, fp = setup.loops(cls, D)
        if np.any((n0 + setup.values(setup.bdC, smp, fp)) % p):
            failed[f"pole D{D}"] = True
        fin = (n1 + setup.values(setup.bdDS, smp, fp)) % p
        vh = setup.values(hat, smp, fp)
        if D == 4:
            if np.any(fin):
                failed["F != 0 in D4"] = True
            if np.any(vh):
                failed["hat != 0 in D4"] = True
        elif not np.array_equal(fin, vh):
            failed[f"F != V_hat in D{D}"] = True
    return failed


@pytest.fixture(scope="module")
def qed(tmp_path_factory):
    out = tmp_path_factory.mktemp("eq_m_lp_qed")
    run = renormalise(QED_MODEL, RunOptions(output=out, processes=PROCESSES, pole_identity=False))
    return Setup(QED_MODEL, run.store, point("point_qed"), out / "lp_cache")


def test_the_classes():
    """All ghost-number-1 classes of chiral QED with physical legs (the classes of the pole identity of the driver)."""
    assert len(QED_CLASSES) == 12 and len(PENTAGON) == 1
    assert all(sum(QED_MODEL.fields[x].ghost_number for x in c) == 1 for c in QED_CLASSES)


PENTAGON = [c for c in QED_CLASSES if c.count("X") >= 4]
"""``(X, X, X, X, gh_X)``: 48 one-loop graphs without a pole (``N0 = N1 = 0``), about 32 minutes in ``D = 4, 6`` on 16
workers (measured 2026-12-01: 1937 s); slow. In ``D = 8`` it is not run (the scout stopped it unfinished after 25
minutes on 8 workers; its ``D = 8`` cost is several times that of ``D = 6``)."""


def _param(cls, slow: bool):
    return pytest.param(cls, id=" ".join(cls), marks=pytest.mark.slow) if slow else pytest.param(cls, id=" ".join(cls))


@pytest.mark.parametrize("cls", [_param(c, c in PENTAGON) for c in QED_CLASSES])
def test_eq_m_lp_class_by_class(qed, cls):
    assert check_class(qed, cls, (4, 6)) == {}


@pytest.mark.slow
@pytest.mark.parametrize("cls", [_param(c, False) for c in QED_CLASSES if c not in PENTAGON])
def test_eq_m_lp_class_by_class_in_eight_dimensions(qed, cls):
    assert check_class(qed, cls, (4, 6, 8)) == {}


def test_negative_controls(qed):
    """Without ``R`` the finite identity fails where the class has an evanescent ``N1`` (``(X, gh_X)``, D = 6); a
    remainder with the four-dimensional part ``X_1 = -b DS`` added fails ``hat = 0`` in ``D = 4``."""
    cls = ("X", "gh_X") if ("X", "gh_X") in QED_CLASSES else ("gh_X", "X")
    R = qed.remainder(cls, (4, 6))
    assert not R.is_zero()
    no_r = eq_m_lp(qed.model, qed.brst, LocalFunctional(qed.model.fields), qed.DS)
    assert "F != V_hat in D6" in check_class(qed, cls, (4, 6), hat=no_r)
    X1 = LocalFunctional.integrate(qed.brst.b(qed.DS).scale(-1))
    full = LocalFunctional.integrate(eq_m_lp(qed.model, qed.brst, R, qed.DS) + X1)
    assert "hat != 0 in D4" in check_class(qed, cls, (4, 6), hat=full)


@pytest.mark.slow
def test_standard_model_classes_without_graphs(tmp_path):
    """eq:m-LP on the ghost-number-1 classes of the one-family Standard Model without a one-loop graph (store of the
    stage-A run, ``tests/data/sm_one_family_store.json.gz``; point ``tests/data/point_sm.json``): there ``N0 = N1 =
    0``, so ``b_d C`` vanishes, ``b_d DS`` vanishes in ``D = 4`` and equals ``Evan b_d DS`` in ``D = 6``."""
    model = builtin_model("sm_one_family")
    store = OrderStore.from_json(model, gzip.decompress((DATA / "sm_one_family_store.json.gz").read_bytes()).decode())
    setup = Setup(model, store, point("point_sm"), tmp_path / "cache")
    zero = [tuple(c) for c in setup.ctx.classes(1) if not setup.computer.records(tuple(c))[1]]
    assert zero
    for cls in zero:
        assert check_class(setup, cls, (4, 6)) == {}, cls
