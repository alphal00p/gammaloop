# Exact IBP reduction imported by toy_two_loop.py. Not run by the Rust tests.
"""Exact IBP reduction of the equal-mass two-loop vacuum family (Laporta, coefficients in QQ(d)).

Family (Euclidean, unit mass m = M^2 = 1, measure d^dk/pi^(d/2) per loop):
    J(a, b, c) = int int 1 / (D1^a D2^b D3^c),  D1 = k1^2 + 1, D2 = k2^2 + 1, D3 = (k1 + k2)^2 + 1.
Mass dimension restored by J(a,b,c) ~ (M^2)^(d - a - b - c).  The family is S3 symmetric (equal masses).
Masters: T1^2 (T1 = int 1/(k^2 + 1) = Gamma(1 - d/2)) and S = J(1, 1, 1).
Integrals with one index <= 0 are products of one-loop tadpoles (closed form below); two indices <= 0: 0.

API
    reduce(a, b, c) -> (coefficient of S, coefficient of T1^2), both elements of QQ(d)
    tadpole(n) -> T(n) / T1 in QQ(d):  T(n) = int 1/(k^2+1)^n = Gamma(n - d/2)/Gamma(n)

Run as a script: prints a table of reductions (used in notes.md) and the timing.
"""
from __future__ import annotations

import functools
import itertools
import sys
import time

import sympy as sp
from sympy import QQ

d = sp.Symbol('d')
K = QQ.frac_field(d)
D = K.from_sympy(d)
ONE = K.one
ZERO = K.zero


def kq(x) -> object:
    return K.from_sympy(sp.sympify(x))


# ------------------------------------------------------------------------------------------- one loop
@functools.lru_cache(maxsize=None)
def tadpole(n: int):
    """T(n)/T1 with T(n) = int d^dk/pi^(d/2) 1/(k^2+1)^n = Gamma(n - d/2)/Gamma(n); T(n<=0) = 0."""
    if n <= 0:
        return ZERO
    r = ONE
    for j in range(1, n):            # Gamma(n - d/2) / Gamma(1 - d/2) = prod_{j=1}^{n-1} (j - d/2)
        r = r * (kq(j) - D / 2) / kq(j)
    return r


@functools.lru_cache(maxsize=None)
def tadpole_num(p: int, n: int):
    """int (k^2)^p / (k^2+1)^n  divided by T1:  k^2 = D - 1."""
    r = ZERO
    for s in range(p + 1):
        r += kq(sp.binomial(p, s) * (-1) ** (p - s)) * tadpole(n - s)
    return r


def angular(j: int):
    """<(k1.k2)^(2j)> = (k1^2 k2^2)^j (2j-1)!! / (d (d+2) ... (d+2j-2))."""
    r = ONE
    for i in range(j):
        r = r * kq(2 * i + 1) / (D + kq(2 * i))
    return r


@functools.lru_cache(maxsize=None)
def factorised(a: int, b: int, n: int):
    """J(a, b, -n) = int int D3^n / (D1^a D2^b) with a, b >= 1, n >= 0, in units of T1^2.
    D3 = k1^2 + k2^2 + 2 k1.k2 + 1; odd powers of k1.k2 vanish."""
    r = ZERO
    # multinomial over (k1^2)^i (k2^2)^j (2 k1.k2)^l 1^(n-i-j-l)
    for i in range(n + 1):
        for j in range(n + 1 - i):
            for l in range(0, n + 1 - i - j, 2):
                coef = sp.factorial(n) / (sp.factorial(i) * sp.factorial(j) * sp.factorial(l) * sp.factorial(n - i - j - l))
                half = l // 2
                r += kq(coef * 2 ** l) * angular(half) * tadpole_num(i + half, a) * tadpole_num(j + half, b)
    return r


# ------------------------------------------------------------------------------------------- IBP system
def canon(idx):
    return tuple(sorted(idx, reverse=True))


def boundary(idx):
    """Value (cS, cT) of an integral with some index <= 0, else None."""
    a, b, c = canon(idx)
    if c > 0:
        return None
    if b <= 0:
        return (ZERO, ZERO)          # two non-positive indices: scaleless
    return (ZERO, factorised(a, b, -c))


def ibp_relations(a, b, c):
    """The IBP identities for seed (a, b, c) (unit mass), as dicts {index triple: coefficient}.
    Derived in notes.md section 2.2:  d/dk1 . k1  and  d/dk1 . k2 (others follow by symmetry, added explicitly).
    """
    rels = []
    for (A, B, C, perm) in [
        (a, b, c, lambda x, y, z: (x, y, z)),
        (b, a, c, lambda x, y, z: (y, x, z)),        # k1 <-> k2
        (c, b, a, lambda x, y, z: (z, y, x)),        # line 1 <-> line 3 (relabel momenta)
        (a, c, b, lambda x, y, z: (x, z, y)),
        (b, c, a, lambda x, y, z: (z, x, y)),
        (c, a, b, lambda x, y, z: (y, z, x)),
    ]:
        # relation 1: (d - 2A - C) J + 2A J(A+1) - C J(A-1, C+1) + C J(B-1, C+1) + C J(C+1) = 0
        r1 = {}
        def add(r, idx, v):
            key = perm(*idx)
            r[key] = r.get(key, ZERO) + v
        add(r1, (A, B, C), D - kq(2 * A + C))
        add(r1, (A + 1, B, C), kq(2 * A))
        add(r1, (A - 1, B, C + 1), kq(-C))
        add(r1, (A, B - 1, C + 1), kq(C))
        add(r1, (A, B, C + 1), kq(C))
        # relation 2: -A [J(A+1,C-1) - J - J(A+1,B-1) + J(A+1)] - C [J(B-1,C+1) + J - J(A-1,C+1) - J(C+1)] = 0
        r2 = {}
        add(r2, (A + 1, B, C - 1), kq(-A))
        add(r2, (A, B, C), kq(A) - kq(C))
        add(r2, (A + 1, B - 1, C), kq(A))
        add(r2, (A + 1, B, C), kq(-A))
        add(r2, (A, B - 1, C + 1), kq(-C))
        add(r2, (A - 1, B, C + 1), kq(C))
        add(r2, (A, B, C + 1), kq(C))
        rels += [r1, r2]
    return rels


def weight(idx):
    a, b, c = canon(idx)
    return (a + b + c, a, b, c)


class Reducer:
    def __init__(self, max_sum: int):
        self.table = {(1, 1, 1): (ONE, ZERO)}     # canonical index -> (cS, cT)
        self.max_sum = max_sum
        self._build()

    def _value(self, idx):
        bnd = boundary(idx)
        if bnd is not None:
            return bnd
        return self.table.get(canon(idx))

    def _build(self):
        # Seeds in order of increasing weight; each relation is solved for its most complex unknown integral
        # (Laporta's ordering), all others must already be known.
        seeds = sorted({canon(s) for s in itertools.product(range(1, self.max_sum), repeat=3)
                        if sum(s) <= self.max_sum - 1}, key=weight)
        pending = []
        for s in seeds:
            pending += ibp_relations(*s)
        progress = True
        while progress:
            progress = False
            rest = []
            for rel in pending:
                # combine coefficients on canonical keys
                comb = {}
                for idx, v in rel.items():
                    key = canon(idx) if boundary(idx) is None else ('B', idx)
                    comb[key] = comb.get(key, ZERO) + v
                unknown = [k for k, v in comb.items() if k[0] != 'B' and v != ZERO and k not in self.table]
                if not unknown:
                    continue
                if len(unknown) > 1:
                    rest.append(rel)
                    continue
                top = unknown[0]
                if sum(top) > self.max_sum:
                    continue
                cS, cT = ZERO, ZERO
                for k, v in comb.items():
                    if k == top or v == ZERO:
                        continue
                    val = boundary(k[1]) if k[0] == 'B' else self.table[k]
                    cS += v * val[0]
                    cT += v * val[1]
                piv = comb[top]
                self.table[top] = (-cS / piv, -cT / piv)
                progress = True
            pending = rest

    def reduce(self, a, b, c):
        v = self._value((a, b, c))
        if v is None:
            raise KeyError((a, b, c))
        return v

    def check_closure(self):
        """Every IBP relation of every seed within range must vanish identically after reduction."""
        bad = 0
        n = 0
        for s in itertools.product(range(0, self.max_sum), repeat=3):
            if sum(max(x, 0) for x in s) > self.max_sum - 1:
                continue
            for rel in ibp_relations(*s):
                if any(self._value(idx) is None for idx in rel):
                    continue
                cS = sum((v * self._value(idx)[0] for idx, v in rel.items()), ZERO)
                cT = sum((v * self._value(idx)[1] for idx, v in rel.items()), ZERO)
                n += 1
                if cS != ZERO or cT != ZERO:
                    bad += 1
        return n, bad


def as_expr(x):
    return sp.factor(K.to_sympy(x))


if __name__ == '__main__':
    t0 = time.time()
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    R = Reducer(N)
    t1 = time.time()
    print('reduced %d integrals with index sum <= %d in %.2fs' % (len(R.table), N, t1 - t0))
    n, bad = R.check_closure()
    print('closure: %d IBP relations re-evaluated, %d nonzero  (%.2fs)' % (n, bad, time.time() - t1))
    dens = set()
    for idx in sorted(R.table, key=weight):
        cS, cT = R.table[idx]
        for x in (cS, cT):
            den = sp.factor(sp.denom(K.to_sympy(x)))
            for f, _ in sp.factor_list(den)[1]:
                dens.add(f)
    print('irreducible denominator factors of all coefficients:', sorted(map(str, dens)))
    for idx in [(2, 1, 1), (2, 2, 1), (3, 1, 1), (2, 2, 2), (4, 1, 1), (3, 2, 1)]:
        cS, cT = R.reduce(*idx)
        print('J%s = [%s] S + [%s] T1^2' % (idx, as_expr(cS), as_expr(cT)))
