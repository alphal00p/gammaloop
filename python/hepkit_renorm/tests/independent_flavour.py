"""Independent flavour layer for the ``test_independent_flavour*`` review tests (stage D review).

Extends the independent evaluator of the stage A reviews (``tests/independent_support.py``: Weyl representation,
own generators, a 62-bit prime) to flavour, without the package's flavour code (:mod:`hepkit_renorm.flavour`,
:mod:`hepkit_renorm.flavour_checks`, the fingerprints):

* a flavour label is an index ``1..N_f`` contracted with a polarisation vector of length ``N_f``;
* a matrix head ``y(a, b)`` is the entry ``Y[a, b]`` of an explicit ``N_f x N_f`` matrix and ``conj(y(a, b))`` the
  entry ``Yc[a, b]`` of a *second, independent* matrix (decision 2: ``y`` and its formal conjugate are independent;
  the letter ``y^dagger`` between ``(a, b)`` is therefore ``Yc[b, a]``, i.e. the matrix ``Yd = Yc^T``);
* flavour structures are parsed from their printed form (``"[y_d y_d^dag y_u]_(0,0)"``, ``"Tr(y_u y_u^dag)"``,
  ``"1"``) and multiplied out here;
* spurion rotations are applied to the explicit data: ``f -> A f``, ``fbar -> fbar A^{-1}``, ``y -> A_row y
  A_col^{-1}``, ``y^dagger -> A_col y^dagger A_row^{-1}``; a covariant vertex function contracted with
  polarisations is invariant when the polarisation of a ``fbar``-like leg goes to ``A^{-T} e`` and that of an
  ``f``-like leg to ``A e`` (:func:`rotate`).

Everything is exact in ``GF(P)``.
"""

from __future__ import annotations

import re
from collections.abc import Mapping
from fractions import Fraction

import numpy as np
from independent_support import Evaluator, P, Sampler, fe
from symbolica import Expression

FACTOR_DIMS = {"G": 3, "W": 2}
SCALARS = ("g_s", "g", "gp", "lambda", "m2")
MATRICES = {"y_u": ("Q", "U"), "y_d": ("Q", "D"), "y_e": ("L", "E")}     # (row, column): read off models/sm.toml


# ---------------------------------------------------------------------------------------------- matrices mod P
def mm(*ms) -> np.ndarray:
    out = np.asarray(ms[0], dtype=object) % P
    for m in ms[1:]:
        out = out.dot(np.asarray(m, dtype=object)) % P
    return out


def eye(n: int) -> np.ndarray:
    return np.eye(n, dtype=object)


def tr(m: np.ndarray) -> int:
    return int(np.trace(m) % P)


def inv(m: np.ndarray) -> np.ndarray:
    """Inverse modulo ``P`` (Gauss-Jordan)."""
    n = m.shape[0]
    a = np.concatenate([np.asarray(m, dtype=object) % P, eye(n)], axis=1)
    for c in range(n):
        piv = next(r for r in range(c, n) if a[r, c] % P)
        a[[c, piv]] = a[[piv, c]]
        a[c] = a[c] * pow(int(a[c, c]), -1, P) % P
        for r in range(n):
            if r != c and a[r, c]:
                a[r] = (a[r] - a[r, c] * a[c]) % P
    return a[:, n:] % P


# ---------------------------------------------------------------------------------------------- the evaluator
class FlavourEvaluator(Evaluator):
    """:class:`independent_support.Evaluator` with flavour labels of dimension ``nf`` and explicit matrices:
    ``mats[name] = (Y, Yc)`` (values of ``y(a, b)`` and of ``conj(y(a, b))``)."""

    def __init__(self, D: int, params: Mapping[str, int], nf: int, mats: Mapping[str, tuple]) -> None:
        super().__init__(D, params, FACTOR_DIMS)
        self.nf = nf
        self.mats = dict(mats)

    def dim(self, sp):
        if sp[0] == "flav":
            return self.nf
        return super().dim(sp)

    def _tensor(self, e: Expression, momenta):
        name = e.get_name().split("::")[-1]
        if name in self.mats:
            return self.mats[name][0], list(e)
        if name == "conj":
            inner = next(iter(e))
            iname = inner.get_name().split("::")[-1]
            if iname in self.mats:
                return self.mats[iname][1], list(inner)
            raise ValueError(f"conj of {inner}")
        return super()._tensor(e, momenta)


# ---------------------------------------------------------------------------------------------- flavour structures
_CHAIN = re.compile(r"\[([^\]]*)\]_\((\d+),(\d+)\)")
_TRACE = re.compile(r"Tr\(([^)]*)\)")


def word_matrix(word: str, mats: Mapping[str, np.ndarray], nf: int) -> np.ndarray:
    """``"y_d y_d^dag y_u"`` as a product of the explicit matrices (``mats`` holds ``y`` and ``y^dag``)."""
    out = eye(nf)
    for letter in word.split():
        out = mm(out, mats[letter])
    return out


def structure_matrix(text: str, mats: Mapping[str, np.ndarray], nf: int) -> np.ndarray:
    """A printed structure as an ``nf x nf`` matrix (traces times the chain; ``"1"`` the identity). Only structures
    with at most one chain (from start label 0 to end label 0) occur in the results."""
    chains = _CHAIN.findall(text)
    traces = _TRACE.findall(text)
    rest = _TRACE.sub("", _CHAIN.sub("", text)).strip()
    assert rest in ("", "1"), text
    assert len(chains) <= 1 and all(c[1:] == ("0", "0") for c in chains), text
    out = word_matrix(chains[0][0], mats, nf) if chains else eye(nf)
    for t in traces:
        out = out * tr(word_matrix(t, mats, nf)) % P
    return out


# ---------------------------------------------------------------------------------------------- random points
class FlavourPoint:
    """Random data: scalar parameters, matrices ``Y`` and independent conjugates ``Yc`` (``Yd = Yc^T`` is the
    value of the letter ``y^dagger``); legs with labels ``70000 + 10 k + j``; momenta and polarisations."""

    def __init__(self, model, D: int, seed: int, nf: int = 3) -> None:
        self.model = model
        self.D = D
        self.nf = nf
        self.smp = Sampler(seed)
        self.params = {n: self.smp.element() for n in SCALARS}
        self.params["xi"] = 1
        # pi (store entries of loop order 1 carry 1/(16 pi^2); the written couplings write it as ``pi``) and the
        # regulator ``eps`` of the written couplings: arbitrary values
        self.params["𝜋"] = self.params["pi"] = self.smp.element()
        self.params["eps"] = self.smp.element()
        self.lf = pow(16 * self.params["pi"] ** 2 % P, -1, P)
        self.Y = {n: self.random_matrix() for n in MATRICES}
        self.Yc = {n: self.random_matrix() for n in MATRICES}
        if not model.flavour_matrices:          # one generation, real Yukawa couplings: scalars, conj(y) = y
            assert nf == 1
            self.Yc = {n: y.copy() for n, y in self.Y.items()}
            self.params.update({n: int(y[0, 0]) for n, y in self.Y.items()})
        self.ev = FlavourEvaluator(D, self.params, nf, self.matrices())

    def random_matrix(self) -> np.ndarray:
        return np.array([[self.smp.element() for _ in range(self.nf)] for _ in range(self.nf)], dtype=object)

    def matrices(self) -> dict[str, tuple]:
        return {n: (self.Y[n], self.Yc[n]) for n in MATRICES}

    def letters(self) -> dict[str, np.ndarray]:
        out = {}
        for n in MATRICES:
            out[n] = self.Y[n]
            out[n + "^dag"] = self.Yc[n].T % P
        return out

    def structure(self, text: str) -> np.ndarray:
        return structure_matrix(text, self.letters(), self.nf)

    def legs(self, fields):
        out = []
        for k, f in enumerate(fields, start=1):
            labs = tuple(sl.space.label(70_000 + 10 * k + j) for j, sl in enumerate(self.model.fields[f].slots))
            out.append(_leg(f, labs, k))
        return out

    def data(self, legs):
        moms = self.smp.momenta(len(legs), self.D)
        pols = {}
        for leg in legs:
            for lab in leg.labels:
                pols[self.ev.label_key(lab)] = self.smp.vector(self.ev.dim(self.ev.space(lab)))
        return moms, pols

    def scalar(self, text: str) -> int:
        """A scalar coefficient (Symbolica or Python syntax) at this point."""
        return self.ev._scalar(Expression.parse(text.replace("**", "^").replace("g'", "gp")), {})

    def tensor(self, doc: Mapping[str, str]) -> np.ndarray:
        """A flavour tensor ``{structure: coefficient}`` of the run report as an explicit matrix (a scalar times the
        identity for a parameter without flavour)."""
        out = np.zeros((self.nf, self.nf), dtype=object)
        for s, c in doc.items():
            out = (out + self.scalar(c) * self.structure(s)) % P
        return out


def _leg(field, labels, k):
    from hepkit_renorm.functional import Leg

    return Leg(field, labels, k)


# ---------------------------------------------------------------------------------------------- roles and rotations
def role(model, field: str) -> str | None:
    """``"start"`` (transforms like ``fbar``: ``fbar``, the source of ``f``), ``"end"`` (like ``f``), ``None``
    without a flavour slot. Derived here from the field kinds, not from :func:`hepkit_renorm.flavour.flavour_role`."""
    fi = model.fields[field]
    if not fi.slots or fi.slots[-1].space.kind != "flavour":
        return None
    if fi.kind == "fermion":
        return "end"
    if fi.kind == "fermion_bar":
        return "start"
    assert fi.kind == "source"
    return "start" if model.fields[fi.source_of].kind == "fermion" else "end"


def flavour_key(pt: FlavourPoint, leg) -> str | None:
    labs = [pt.ev.label_key(lab) for lab in leg.labels if pt.ev.space(lab)[0] == "flav"]
    return labs[0] if labs else None


def rotate(pt: FlavourPoint, A: Mapping[str, np.ndarray], legs, pols) -> tuple[dict, dict]:
    """Rotated matrices and polarisations. A monomial ``fbar_i M_ij f_j`` contracted with polarisations is
    ``e_s^T M e_e``; invariance under ``f -> A f``, ``fbar -> fbar A^{-1}``, ``M -> A M A^{-1}`` reads
    ``(A^{-T} e_s)^T (A M A^{-1}) (A e_e) = e_s^T M e_e``: start polarisations go to ``A^{-T} e``, end polarisations
    to ``A e``. Matrices: ``Y -> A_row Y A_col^{-1}``; ``y^dagger -> A_col y^dagger A_row^{-1}``, i.e. the values of
    ``conj(y)`` (``Yc = (y^dagger)^T``) go to ``A_row^{-T} Yc A_col^T``."""
    mats = {}
    for n, (row, col) in MATRICES.items():
        Y, Yc = pt.Y[n], pt.Yc[n]
        mats[n] = (mm(A[row], Y, inv(A[col])), mm(inv(A[row]).T, Yc, A[col].T))
    new = dict(pols)
    for leg in legs:
        r = role(pt.model, leg.field)
        if r is None:
            continue
        key = flavour_key(pt, leg)
        mult = pt.model.fields[leg.field].multiplet
        a = A[mult]
        new[key] = mm(inv(a).T, pols[key]) if r == "start" else mm(a, pols[key])
    return mats, new


def random_gl(pt: FlavourPoint) -> dict[str, np.ndarray]:
    out = {}
    for f in ("Q", "U", "D", "L", "E"):
        while True:
            a = pt.random_matrix()
            try:
                inv(a)
                break
            except StopIteration:
                continue
        out[f] = a
    return out


def frac(x) -> int:
    return fe(Fraction(x))
