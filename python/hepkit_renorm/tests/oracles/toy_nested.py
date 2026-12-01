# Provenance: a copy of SCRATCHPAD/phase7/verify_beyond/toy_nested.py of the one-loop gamma5 project (the exact
# computation of the two-loop toy of report 02_method sec:m-beyond; sha256 of the source
# 5e9497a27f220eb2156615b2aba86f26e71580d8455a9c486419183fc2b61571), copied by the stage-E package toy_fixture on
# 2026-12-01. Changes: these comment lines and the Ruff formatting of the repository (layout only; the computation
# and its printed lines are unchanged, checked by comparing the output of both files on the four argument sets
# "", "1 2", "2 1 l", "2 1 l+k kp"). It is a script: run it as `python toy_nested.py 2 1 l+k kp` (the report's
# configuration), or through tests/toy_two_loop/oracle.py, which runs it at test time and reads its objects.
"""Toy check of the two bookkeepings of sec:m-beyond (two loops, one evanescent insertion).

Euclidean massless integrals, measure d^dk / pi^(d/2), d = 4 - 2 eps.
Inner subgraph (ghost-number-1 analogue: one evanescent vertex, dg = 2):
    gamma(k) = int_l (lhat + khat)^2 / (l^2 (l+k)^2)
Outer cograph (dg = 0 overall):
    int_k V(k) / ((k^2)^2 (k+p)^2)
Tag rule: tensor reduction in d dimensions with the full metric, then splitting;
closed hatted trace ghat^mu_mu = -2 eta, barred trace 4, unsplit trace d.
P_phys: phat -> 0 at the end; results are coefficients of (pbar^2)^0 times powers of L = log p^2.

Checks
 (1) S_A(eps) == S_B(eta = eps, eps).
 (2) P_phys S_B has no eta^0 term.
 (3) B readout  sum_r [eta^r eps^-r]  ==  exact finite part of P_phys S at eta = eps; it is local (no L).
 (4) A evaluated at fixed eta: tagged pole coefficients contain L (non-local), and its tagged readout
     differs from the exact value.
 (5) A - B at fixed eta == cograph o [ (eta/eps) (-N1) + (Pphys N1 + Evan N1) ] (N1 = -2 c3 k^2), i.e.
     -(eta/eps - 1) cograph o N1 up to the barred/hatted split, and it vanishes at eta = eps.
Truncated Laurent series in eps are implemented by hand (dict power -> coefficient).
"""

import sys
import sympy as sp

eta, L, EG = sp.symbols("eta L gammaE")
Z = {2: sp.zeta(2), 3: sp.zeta(3), 4: sp.zeta(4), 5: sp.zeta(5)}
NMAX = 3  # keep powers eps^k with k <= NMAX
NMIN = -6


class S:
    def __init__(self, c=None):
        self.c = {k: v for k, v in (c or {}).items() if NMIN <= k <= NMAX}

    @staticmethod
    def const(x):
        return S({0: sp.sympify(x)})

    def __add__(self, o):
        o = o if isinstance(o, S) else S.const(o)
        r = dict(self.c)
        for k, v in o.c.items():
            r[k] = r.get(k, 0) + v
        return S(r)

    __radd__ = __add__

    def __neg__(self):
        return S({k: -v for k, v in self.c.items()})

    def __sub__(self, o):
        return self + (-(o if isinstance(o, S) else S.const(o)))

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        o = o if isinstance(o, S) else S.const(o)
        r = {}
        for k1, v1 in self.c.items():
            for k2, v2 in o.c.items():
                k = k1 + k2
                if k <= NMAX:
                    r[k] = r.get(k, 0) + v1 * v2
        return S({k: sp.expand(v) for k, v in r.items()})

    __rmul__ = __mul__

    def inv(self):
        lo = min(k for k, v in self.c.items() if sp.simplify(v) != 0)
        a0 = self.c[lo]
        # self = a0 eps^lo (1 + u)
        u = S({k - lo: sp.expand(v / a0) for k, v in self.c.items() if k != lo})
        r = S.const(1)
        term = S.const(1)
        for _ in range(NMAX - NMIN + 2):
            term = term * (-u)
            r = r + term
        return S({k - lo: sp.expand(v / a0) for k, v in r.c.items()})

    def __truediv__(self, o):
        o = o if isinstance(o, S) else S.const(o)
        return self * o.inv()

    def coeff(self, k):
        return sp.expand(self.c.get(k, 0))


EPS = S({1: sp.Integer(1)})


def expS(x):
    """exp(x) for a series x with no negative powers."""
    x0 = x.coeff(0)
    u = x - x0
    r = S.const(1)
    term = S.const(1)
    for n in range(1, NMAX + 2):
        term = term * u * sp.Rational(1, n)
        r = r + term
    return r * sp.exp(x0)


def gamma1(x):
    """Gamma(1 + x), x = c eps."""
    e = -EG * x
    xp = x
    for k in range(2, 6):
        xp = xp * x
        e = e + (sp.Integer(-1) ** k * Z[k] / k) * xp
    return expS(e)


def gm(n, c):
    """Gamma(n + c eps), integer n."""
    x = c * EPS
    g = gamma1(x)
    if n >= 1:
        for j in range(1, n):
            g = g * (x + j)
        return g
    for j in range(n, 1):
        g = g / (x + j)
    return g


def G(a, b):
    """int 1/((k^2)^a ((k+p)^2)^b) = G(a,b) (p^2)^(d/2-a-b); a = (na, ca) means na + ca eps."""
    (na, ca), (nb, cb) = a, b
    if (cb == 0 and nb <= 0) or (ca == 0 and na <= 0):
        return S({})
    # d/2 = 2 - eps
    return (
        gm(na + nb - 2, ca + cb + 1)
        * gm(2 - na, -1 - ca)
        * gm(2 - nb, -1 - cb)
        / (gm(na, ca) * gm(nb, cb) * gm(4 - na - nb, -2 - ca - cb))
    )


def coeffs(a, b):
    (na, ca), (nb, cb) = a, b
    Sc = G(a, b)
    V = (G(a, (nb - 1, cb)) - G((na - 1, ca), b) - G(a, b)) * sp.Rational(1, 2)
    kp2 = (
        G(a, (nb - 2, cb))
        + G((na - 2, ca), b)
        + G(a, b)
        - 2 * G((na - 1, ca), (nb - 1, cb))
        - 2 * G(a, (nb - 1, cb))
        + 2 * G((na - 1, ca), b)
    ) * sp.Rational(1, 4)
    k2 = G((na - 1, ca), b)
    dS = 4 - 2 * EPS
    T1 = (k2 - kp2) / (dS - 1)
    T2 = kp2 - T1
    return Sc, V, T1, T2


# inner subgraph
S1, V1, T11, T21 = coeffs((1, 0), (1, 0))
INNER = sys.argv[3] if len(sys.argv) > 3 else "l+k"
E = (S1 + 2 * V1 + T21) if INNER == "l+k" else T21  # coefficient of khat^2 (k^2)^-eps
print("inner numerator: hat(%s)^2" % INNER)
C3 = T11  # coefficient of ghat^mu_mu k^2 (k^2)^-eps
e0, c3 = E.coeff(-1), C3.coeff(-1)
print("inner subgraph: pole of khat^2 coefficient e0 =", e0, ", pole of trace coefficient c3 =", c3)
print("  Kf T gamma = (e0 khat^2 - 2 eta c3 k^2)/eps : N0 = e0 khat^2, N1 = -2 c3 k^2")

# outer integrals
OA, OB = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (2, 1)
print("outer denominators (k^2)^%d ((k+p)^2)^%d" % (OA, OB))
Sa, Va, T1a, T2a = coeffs((OA, 1), (OB, 0))  # khat^2 (k^2)^-eps / outer
Sb, Vb, T1b, T2b = coeffs((OA, 0), (OB, 0))  # local vertex
I_e = G((OA - 1, 1), (OB, 0))
I_0 = G((OA - 1, 0), (OB, 0))


def rank3(a, b):
    (na, ca), (nb, cb) = a, b
    g = lambda i, j: G((na - j, ca), (nb - i, cb))  # X^i Y^j, X=(k+p)^2, Y=k^2, p^2=1
    K1 = (g(1, 1) - g(0, 2) - g(0, 1)) * sp.Rational(1, 2)
    K3 = (
        g(3, 0)
        - 3 * g(2, 1)
        - 3 * g(2, 0)
        + 3 * g(1, 2)
        + 6 * g(1, 1)
        + 3 * g(1, 0)
        - g(0, 3)
        - 3 * g(0, 2)
        - 3 * g(0, 1)
        - g(0, 0)
    ) * sp.Rational(1, 8)
    A = (K1 - K3) / (3 - 2 * EPS)
    B = K3 - 3 * A
    return A, B


KP = len(sys.argv) > 4 and sys.argv[4] == "kp"
if KP:
    print("outer numerator factor (k.p)")
    A3a, B3a = rank3((OA, 1), (OB, 0))
    A3b, B3b = rank3((OA, 0), (OB, 0))
    _, Ve, _, _ = coeffs((OA - 1, 1), (OB, 0))
    _, V0, _, _ = coeffs((OA - 1, 0), (OB, 0))


def pw(n):  # (p^2)^(-n eps)
    return expS(S({1: -n * L}))


def graph(et):  # (a), P_phys
    if KP:
        return (E * (-2 * et) * A3a + (-2 * et) * C3 * Ve) * pw(2)
    return (E * (-2 * et) * T1a + (-2 * et) * C3 * I_e) * pw(2)


def cog(vh, vk, vb, et):  # cograph o (vh khat^2 + vk k^2 + vb kbar^2), P_phys
    if KP:
        return (vh * (-2 * et) * A3b + vk * V0 + vb * (6 * A3b + B3b)) * pw(1)
    return (vh * (-2 * et) * T1b + vk * I_0 + vb * (4 * T1b + T2b)) * pw(1)


def S_A(et):  # (a) + (c):  - cograph o Kop T gamma - cograph o Pphys N1
    return graph(et) + cog(-e0 * EPS.inv(), 0, 2 * c3, et)


def S_B(et):  # (a) - cograph o Kf T gamma + cograph o hatDelta (hatDelta = Evan N1 = -2 c3 khat^2)
    return graph(et) + cog(-e0 * EPS.inv(), 2 * c3 * et * EPS.inv(), 0, et) + cog(-2 * c3, 0, 0, et)


def show(name, s, kmin=-3, kmax=0):
    for k in range(kmin, kmax + 1):
        v = sp.simplify(s.coeff(k))
        if v != 0:
            print("   %s eps^%d : %s" % (name, k, sp.factor(sp.collect(v, eta))))


SA = S_A(EPS)
SB = S_B(EPS)
print("(1) S_A - S_B at eta = eps, coefficients eps^-3..0:", [sp.simplify((SA - SB).coeff(k)) for k in range(-3, 1)])
SBe = S_B(eta)
print("(2) eta^0 part of P_phys S_B:", [sp.simplify(SBe.coeff(k).coeff(eta, 0)) for k in range(-3, 2)])
show("exact S(eta=eps)", SA)
exact = sp.simplify(SA.coeff(0))
readB = sp.simplify(sum(SBe.coeff(-r).coeff(eta, r) for r in range(1, 4)))
print("(3) B readout =", readB, " ; exact finite part =", exact, " ; equal:", sp.simplify(readB - exact) == 0)
print("    tagged pole coefficients of B (must be L-free):")
for r in range(1, 3):
    for k in range(1, 4):
        v = sp.simplify(SBe.coeff(-k).coeff(eta, r))
        if v != 0:
            print("     eta^%d eps^-%d : %s" % (r, k, v))
SAe = S_A(eta)
print("(4) tagged pole coefficients of A at fixed eta:")
for r in range(1, 3):
    for k in range(1, 4):
        v = sp.simplify(SAe.coeff(-k).coeff(eta, r))
        if v != 0:
            print("     eta^%d eps^-%d : %s" % (r, k, v))
readA = sp.simplify(sum(SAe.coeff(-r).coeff(eta, r) for r in range(1, 4)))
print("    A tagged readout =", readA, " ; minus exact =", sp.simplify(readA - exact))
D = SAe - SBe
pred = cog(0, 0, 2 * c3, eta) - cog(0, 2 * c3 * eta * EPS.inv(), 0, eta) + cog(2 * c3, 0, 0, eta)
print("(5) (A - B) - prediction at fixed eta:", [sp.simplify((D - pred).coeff(k)) for k in range(-3, 1)])
print("    (A - B) at eta = eps:", [sp.simplify((SA - SB).coeff(k)) for k in range(-3, 2)])

print("full P_phys S_B(eta):")
for k in range(-3, 2):
    print("  eps^%d :" % k, sp.factor(sp.collect(sp.simplify(SBe.coeff(k)), eta)))
print("pieces at fixed eta (eps^-2..0): graph, -cog Kf, cog hatDelta")
for nm, x in (
    ("graph", graph(eta)),
    ("sub", cog(-e0 * EPS.inv(), 2 * c3 * eta * EPS.inv(), 0, eta)),
    ("hat", cog(-2 * c3, 0, 0, eta)),
):
    print(" ", nm, [sp.simplify(x.coeff(k)) for k in range(-2, 1)])
