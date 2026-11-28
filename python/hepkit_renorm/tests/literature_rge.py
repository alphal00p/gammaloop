"""Independent reference for the one-loop beta functions of the Standard Model with ``N_f`` families: the general
one-loop formulas of a gauge theory with Weyl fermions and real scalars (Luo, Wang, Xiao, hep-ph/0211440, eqs. for
beta(g), beta^a_I of the Yukawa couplings, beta_abcd^I of the quartic couplings and beta_{m^2_ab}^I; they agree with
Machacek and Vaughn), evaluated exactly over GF(p) on explicit components.

The dictionary from the specification's Lagrangian (models/sm.toml) to theirs is derived here, not quoted:

* fermions: the left-handed Weyl components ``q`` (of ``Q``), ``u^c``, ``d^c`` (the conjugates of the right-handed
  ``U``, ``D``), ``l`` (of ``L``) and ``e^c``; with ``Psi = (xi, eta^dagger)``, ``Psibar_1 P_R Psi_2 =
  xi_1^dagger eta_2^dagger``, so ``-y_u(i,j) Qbar_i Htilde P_R U_j + h.c.`` has the holomorphic part
  ``-conj(y_u)(i,j) eps(a,b) H_b q_ai u^c_j`` (``Htilde_a = eps(a,b) H^*_b``, ``eps(1,2) = 1``), and
  ``-y_d Qbar H P_R D``, ``-y_e Lbar H P_R E`` give ``-conj(y_d)(i,j) H^*_a q_ai d^c_j`` and ``-conj(y_e)(i,j)
  H^*_a l_ai e^c_j``. Their ``-(1/2) Y^A_jk psi_j psi_k phi_A + h.c.`` (symmetric ``Y^A``) has therefore
  ``Y^A[q_ai, u^c_j] = conj(y_u)(i,j) eps(a,b) dH_b/dphi_A`` etc.: **their Yukawa tensor is built from the complex
  conjugate matrices**, and their ``beta^A`` is the beta function of ``conj(y)``;
* scalars: ``H_1 = (phi_1 + i phi_2)/sqrt2``, ``H_2 = (phi_3 + i phi_4)/sqrt2``; ``V = m2 H^dag H + lambda
  (H^dag H)^2 = (1/2) m^2_ab phi_a phi_b + (1/4!) lambda_abcd phi^4`` with ``m^2_ab = m2 delta_ab`` and
  ``lambda_abcd = 2 lambda (d_ab d_cd + d_ac d_bd + d_ad d_bc)``;
* gauge: ``D = d - i g_k t^A_k A^A_k`` (the specification's sign, the beta functions do not depend on it); the
  Casimirs and Dynkin indices per Weyl component, ``kappa = 1/2``.

The term ``(1/2)[Y_2^+(F) Y^a + Y^a Y_2(F)]`` is taken as ``(1/2)[Y_2(F)^T Y^a + Y^a Y_2(F)]``, the covariant
reading (``Y^a -> U^* Y^a U^dagger``, ``Y_2(F) = Y^{dagger a} Y^a -> U Y_2 U^dagger``); at one family both
readings coincide, so the three-family comparison tests it.

The prime ``p = 998244353 = 1 mod 8`` contains ``i`` and ``sqrt 2``: every formula is a polynomial with
coefficients in ``Z[i, 1/2, sqrt 2]``, so the comparison at random points is an exact identity test.
"""

from __future__ import annotations

import itertools
from collections.abc import Sequence
from fractions import Fraction

import numpy as np

P = 998244353


def _sqrt(a: int) -> int:
    """A square root mod P (Tonelli-Shanks)."""
    a %= P
    q, s = P - 1, 0
    while q % 2 == 0:
        q, s = q // 2, s + 1
    z = next(z for z in range(2, P) if pow(z, (P - 1) // 2, P) == P - 1)
    m, c, t, r = s, pow(z, q, P), pow(a, q, P), pow(a, (q + 1) // 2, P)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2, i = t2 * t2 % P, i + 1
        b = pow(c, 1 << (m - i - 1), P)
        m, c, t, r = i, b * b % P, t * b * b % P, r * b % P
    return r


I = _sqrt(P - 1)
SQRT2 = _sqrt(2)
INV = {k: pow(k, P - 2, P) for k in range(1, 50)}


def frac(a: int, b: int = 1) -> int:
    return a % P * pow(b, P - 2, P) % P


def mat(a) -> np.ndarray:
    return np.asarray(a, dtype=object) % P


def mm(*ms) -> np.ndarray:
    out = ms[0]
    for m in ms[1:]:
        out = (out.dot(m)) % P
    return out


def dag(m: np.ndarray) -> np.ndarray:
    """Hermitian conjugate of a matrix of the form re + i im is not available mod P: the callers keep explicit
    conjugate matrices; this is the transpose of the given conjugate values."""
    return m.T % P


def sm_one_loop(
    nf: int, y: dict[str, np.ndarray], ybar: dict[str, np.ndarray], gs: int, g: int, gp: int, lam: int, m2: int
) -> dict[str, object]:
    """The one-loop beta functions (units 1/(16 pi^2)) of the SM with ``nf`` families at the given values over GF(P):
    ``{"y_u": beta of y_u (nf x nf), ..., "lambda", "m2", "g_s", "g", "gp"}`` (``y`` the matrices, ``ybar`` the
    values of their complex conjugates, chosen independently: a formal identity test)."""
    # Weyl components: (kind, colour, isospin, flavour)
    comps = []
    for i in range(nf):
        comps += [("q", c, a, i) for c in range(3) for a in range(2)]
        comps += [("uc", c, 0, i) for c in range(3)] + [("dc", c, 0, i) for c in range(3)]
        comps += [("l", 0, a, i) for a in range(2)] + [("ec", 0, 0, i)]
    index = {c: k for k, c in enumerate(comps)}
    n = len(comps)
    # dH_b/dphi_A and dH^*_b/dphi_A
    dh = np.zeros((4, 2), dtype=object)
    dhs = np.zeros((4, 2), dtype=object)
    h = INV[2] * SQRT2 % P  # 1/sqrt2
    dh[0, 0], dh[1, 0], dh[2, 1], dh[3, 1] = h, I * h % P, h, I * h % P
    dhs[0, 0], dhs[1, 0], dhs[2, 1], dhs[3, 1] = h, (-I) * h % P, h, (-I) * h % P
    eps = [[0, 1], [P - 1, 0]]
    Y = [np.zeros((n, n), dtype=object) for _ in range(4)]

    def put(A, j, k, v):
        Y[A][j, k] = (Y[A][j, k] + v) % P
        Y[A][k, j] = (Y[A][k, j] + v) % P if j != k else Y[A][j, k]

    for A in range(4):
        for i in range(nf):
            for j in range(nf):
                for a in range(2):
                    for c in range(3):
                        coeff_u = sum(eps[a][b] * dh[A, b] for b in range(2)) % P
                        put(A, index[("q", c, a, i)], index[("uc", c, 0, j)], ybar["y_u"][i, j] * coeff_u % P)
                        put(A, index[("q", c, a, i)], index[("dc", c, 0, j)], ybar["y_d"][i, j] * dhs[A, a] % P)
                    put(A, index[("l", 0, a, i)], index[("ec", 0, 0, j)], ybar["y_e"][i, j] * dhs[A, a] % P)
    # the conjugate tensors Y^{dagger A} = conj(Y^A)^T: built from y (the conjugate of ybar) and conjugate dH
    Yd = [np.zeros((n, n), dtype=object) for _ in range(4)]

    def putd(A, j, k, v):
        Yd[A][j, k] = (Yd[A][j, k] + v) % P
        Yd[A][k, j] = (Yd[A][k, j] + v) % P if j != k else Yd[A][j, k]

    for A in range(4):
        for i in range(nf):
            for j in range(nf):
                for a in range(2):
                    for c in range(3):
                        coeff_u = sum(eps[a][b] * dhs[A, b] for b in range(2)) % P
                        putd(A, index[("q", c, a, i)], index[("uc", c, 0, j)], y["y_u"][i, j] * coeff_u % P)
                        putd(A, index[("q", c, a, i)], index[("dc", c, 0, j)], y["y_d"][i, j] * dh[A, a] % P)
                    putd(A, index[("l", 0, a, i)], index[("ec", 0, 0, j)], y["y_e"][i, j] * dh[A, a] % P)
    # (Y^dagger is the transpose of the symmetric conjugate tensor: symmetric, so equal)
    # Casimirs C_2(F) per component (g_k^2 C_2^k), hypercharges
    hyper = {"q": frac(1, 6), "uc": frac(-2, 3), "dc": frac(1, 3), "l": frac(-1, 2), "ec": frac(1)}
    c3 = {"q": frac(4, 3), "uc": frac(4, 3), "dc": frac(4, 3), "l": 0, "ec": 0}
    c2 = {"q": frac(3, 4), "uc": 0, "dc": 0, "l": frac(3, 4), "ec": 0}
    cas = np.zeros((n, n), dtype=object)
    for k, (kind, _, _, _) in enumerate(comps):
        cas[k, k] = (gs * gs * c3[kind] + g * g * c2[kind] + gp * gp * hyper[kind] ** 2) % P
    Y2F = sum(mm(Yd[A], Y[A]) for A in range(4)) % P
    Y2S = np.zeros((4, 4), dtype=object)
    for A in range(4):
        for B in range(4):
            Y2S[A, B] = INV[2] * (np.trace(mm(Yd[A], Y[B])) + np.trace(mm(Yd[B], Y[A]))) % P
    kappa = INV[2]
    beta = []
    for A in range(4):
        b = INV[2] * (mm(Y2F.T, Y[A]) + mm(Y[A], Y2F)) % P
        for B in range(4):
            b = (b + 2 * mm(Y[B], Yd[A], Y[B]) + 2 * kappa * Y[B] * Y2S[A, B]) % P
        b = (b - 3 * (mm(cas, Y[A]) + mm(Y[A], cas))) % P
        beta.append(b)
    # back to the matrices: their beta^A is the beta function of conj(y); conj(beta_y) per matrix
    out: dict[str, object] = {}
    sel = {
        "y_u": (("q", 0, 0), "uc", 2, lambda: sum(eps[0][b] * dh[2, b] for b in range(2)) % P),
        "y_d": (("q", 0, 0), "dc", 0, lambda: dhs[0, 0]),
        "y_e": (("l", 0, 0), "ec", 0, lambda: dhs[0, 0]),
    }
    for name, ((k1, c1, a1), k2, A, coeff) in sel.items():
        inv = pow(int(coeff()), P - 2, P)
        m = np.zeros((nf, nf), dtype=object)
        for i in range(nf):
            for j in range(nf):
                m[i, j] = beta[A][index[(k1, c1, a1, i)], index[(k2, c1 if k2 != "ec" else 0, 0, j)]] * inv % P
        out["conj:" + name] = m
    # consistency: beta^A is the Yukawa tensor of the extracted matrices (no other structure)
    out["tensor_consistent"] = _consistent(nf, comps, index, beta, out, dh, dhs, eps)
    # quartic: lambda_abcd = 2 lambda (dd + dd + dd)
    d = np.eye(4, dtype=object)
    lam4 = np.zeros((4,) * 4, dtype=object)
    for a, b, c, e in itertools.product(range(4), repeat=4):
        lam4[a, b, c, e] = 2 * lam * (d[a, b] * d[c, e] + d[a, c] * d[b, e] + d[a, e] * d[b, c]) % P
    theta = _scalar_generators(g, gp)
    c2s = (g * g * frac(3, 4) + gp * gp * frac(1, 4)) % P
    y2s = Y2S[0, 0]
    perms = list(itertools.permutations(range(4)))
    idx = (0, 0, 0, 0)

    def sym(f):
        return sum(f(*[idx[p] for p in perm]) for perm in perms) % P

    lam2 = (
        INV[8]
        * sym(lambda a, b, c, e: sum(lam4[a, b, x, z] * lam4[x, z, c, e] for x in range(4) for z in range(4)))
        % P
    )
    H = INV[4] * sym(lambda a, b, c, e: np.trace(mm(Y[a], Yd[b], Y[c], Yd[e]))) % P
    anti = [[(mm(ta, tb) + mm(tb, ta)) % P for tb in theta] for ta in theta]
    Aq = (
        INV[8]
        * sym(
            lambda a, b, c, e: sum(
                anti[x][z][a, b] * anti[x][z][c, e] for x in range(len(theta)) for z in range(len(theta))
            )
        )
        % P
    )
    b1111 = (lam2 - 8 * kappa * H + 2 * kappa * 4 * y2s * lam4[idx] - 3 * 4 * c2s * lam4[idx] + 3 * Aq) % P
    out["lambda"] = b1111 * INV[6] % P
    # scalar mass: m^2_ab = m2 delta_ab
    bm = (sum(m2 * lam4[0, 0, x, x] for x in range(4)) - 3 * 2 * c2s * m2 + 2 * kappa * 2 * y2s * m2) % P
    out["m2"] = bm
    # gauge couplings: -g^3 {11/3 C_2(G) - 4/3 kappa S_2(F) - 1/6 S_2(S)}
    s3 = frac(4, 2) * nf  # SU(3): per family q (2 triplets) + uc + dc: 4 Weyl triplets x 1/2
    s2 = frac(4, 2) * nf  # SU(2): per family 3 (q) + 1 (l) doublets x 1/2
    s1 = nf * (6 * frac(1, 36) + 3 * frac(4, 9) + 3 * frac(1, 9) + 2 * frac(1, 4) + 1) % P
    out["g_s"] = (-pow(gs, 3, P) * (frac(11, 3) * 3 - frac(4, 3) * kappa * s3)) % P
    out["g"] = (-pow(g, 3, P) * (frac(11, 3) * 2 - frac(4, 3) * kappa * s2 - frac(1, 6) * 1)) % P
    out["gp"] = (-pow(gp, 3, P) * (0 - frac(4, 3) * kappa * s1 - frac(1, 6) * 4 * frac(1, 4))) % P
    return out


def _scalar_generators(g: int, gp: int) -> list[np.ndarray]:
    """``g_k theta^A_k`` on the real components (``theta = -i T`` structure: ``D phi = d phi - i g theta A phi``),
    from the complex doublet generators ``T = sigma/2`` and ``Y = 1/2``: ``H -> T H`` written on ``(Re, Im)``."""
    h = INV[2]
    sig = [
        np.array([[0, 1], [1, 0]], dtype=object),
        np.array([[0, -I], [I, 0]], dtype=object),
        np.array([[1, 0], [0, P - 1]], dtype=object),
    ]
    gens = [(g, s * h % P) for s in sig] + [(gp, np.eye(2, dtype=object) * h % P)]
    out = []
    # phi = (Re H1, Im H1, Re H2, Im H2) * sqrt2; H = U phi with U[b, A] = dH_b/dphi_A; theta = U^{-1} T U
    u = np.zeros((2, 4), dtype=object)
    s = INV[2] * SQRT2 % P
    u[0, 0], u[0, 1], u[1, 2], u[1, 3] = s, I * s % P, s, I * s % P
    ubar = np.zeros((2, 4), dtype=object)
    ubar[0, 0], ubar[0, 1], ubar[1, 2], ubar[1, 3] = s, (-I) * s % P, s, (-I) * s % P
    # phi_A = sum_b (conj(U)[b, A] H_b + U[b, A] H^*_b) / 2 * 2 ... use the real form directly:
    # T acts on H and conj(T) on H^*; phi = M (H, H^*) with M the inverse of (U; ubar)
    full = np.concatenate([u, ubar]) % P  # (H, H^*) = full phi
    inv = _inverse(full)
    for coupling, t in gens:
        tc = t.T % P  # conj(T) = T^T for hermitian T
        big = np.zeros((4, 4), dtype=object)
        big[:2, :2] = t
        big[2:, 2:] = (-tc) % P  # H^* -> -conj(T) H^*
        theta = coupling * mm(inv, big, full) % P
        if np.any((theta + theta.T) % P):
            raise AssertionError("the real scalar generators are not antisymmetric")
        out.append(theta)
    return out


def _inverse(a: np.ndarray) -> np.ndarray:
    n = a.shape[0]
    m = np.concatenate([a % P, np.eye(n, dtype=object)], axis=1)
    for c in range(n):
        r = next(r for r in range(c, n) if m[r, c] % P)
        m[[c, r]] = m[[r, c]]
        m[c] = m[c] * pow(int(m[c, c]), P - 2, P) % P
        for r in range(n):
            if r != c and m[r, c] % P:
                m[r] = (m[r] - m[r, c] * m[c]) % P
    return m[:, n:]


def _consistent(nf, comps, index, beta, out, dh, dhs, eps) -> bool:
    n = len(comps)
    for A in range(4):
        ref = np.zeros((n, n), dtype=object)
        for i in range(nf):
            for j in range(nf):
                for a in range(2):
                    for c in range(3):
                        cu = sum(eps[a][b] * dh[A, b] for b in range(2)) % P
                        for k1, k2, v in (
                            (("q", c, a, i), ("uc", c, 0, j), out["conj:y_u"][i, j] * cu),
                            (("q", c, a, i), ("dc", c, 0, j), out["conj:y_d"][i, j] * dhs[A, a]),
                        ):
                            ref[index[k1], index[k2]] = (ref[index[k1], index[k2]] + v) % P
                            ref[index[k2], index[k1]] = (ref[index[k2], index[k1]] + v) % P
                    k1, k2 = index[("l", 0, a, i)], index[("ec", 0, 0, j)]
                    v = out["conj:y_e"][i, j] * dhs[A, a] % P
                    ref[k1, k2] = (ref[k1, k2] + v) % P
                    ref[k2, k1] = (ref[k2, k1] + v) % P
        if np.any((ref - beta[A]) % P):
            return False
    return True


# ---------------------------------------------------------------------------------------------- our results
def structure_matrix(key: str, y: dict[str, np.ndarray], ybar: dict[str, np.ndarray], nf: int):
    """The value over GF(P) of a structure written by ``str(Structure)`` (``"[y_u y_u^dag y_u]_(0,0) Tr(y_d
    y_d^dag)"``, ``"Tr(...)"``, ``"1"``) at the matrices ``y`` and the conjugate values ``ybar``
    (``y^dag = ybar^T``): a matrix for a chain, a number for traces only."""

    def word(text: str) -> np.ndarray:
        out = np.eye(nf, dtype=object)
        for letter in text.split():
            if letter == "1":
                continue
            name, dg = (letter[:-4], True) if letter.endswith("^dag") else (letter, False)
            out = mm(out, ybar[name].T % P if dg else y[name])
        return out

    chain, scale = None, 1
    rest = key
    if rest.startswith("["):
        body, rest = rest[1:].split("]_(0,0)", 1)
        chain = word(body)
    for part in rest.split("Tr(")[1:]:
        scale = scale * int(np.trace(word(part.split(")")[0]))) % P
    if chain is None:
        return scale
    return chain * scale % P


def evaluate_tensor(
    per: dict[str, dict[tuple, object]],
    names: Sequence[str],
    point: dict[str, int],
    y: dict[str, np.ndarray],
    ybar: dict[str, np.ndarray],
    nf: int,
):
    """``sum_W c_W(point) W`` over GF(P) for a constant ``{structure: polynomial}`` (:meth:`SingularResult.
    matrices`; complex coefficients ``(re, im)`` with ``i`` the root of -1 mod P)."""
    total = 0
    for key, poly in per.items():
        c = 0
        for e, coeff in poly.items():
            re, im = coeff if isinstance(coeff, tuple) else (coeff, 0)
            mono = 1
            for name, k in zip(names, e):
                mono = mono * pow(point[name], int(k), P) % P
            c = (
                c
                + (
                    frac(Fraction(re).numerator, Fraction(re).denominator)
                    + I * frac(Fraction(im).numerator, Fraction(im).denominator)
                )
                * mono
            ) % P
        total = (total + c * structure_matrix(key, y, ybar, nf)) % P
    return total
