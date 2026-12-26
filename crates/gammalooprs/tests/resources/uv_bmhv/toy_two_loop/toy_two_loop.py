# The vacuum-integral route of the two-loop toy, oracle of toy_values.json.
# Run: python3 -I toy_two_loop.py (sympy, about 30 s). Not run by the Rust tests.
"""The two-loop toy (see toy_nested.py) through the route of the UV forest:
T^(2) with one auxiliary mass M on every line -> split tensor reduction with two loop momenta (full metric, then
projection; closed hatted cycle dh = -2 eta) -> IBP to the masters S, T1^2 -> Laurent series in eps with eta kept
-> K_f.  Compared with the exact massless reference toy_nested.py of this directory (args 2 1 l+k kp).

Euclidean, measure d^dk/pi^(d/2) per loop (as toy_nested.py), d = 4 - 2 eps, m = M^2.
Graph (a):  G = int_k int_l (k.p) (lhat + khat)^2 / (l^2 (l+k)^2 (k^2)^2 (k+p)^2),  dg(G) = 2.
Subgraph:   gamma(k) = int_l (lhat + khat)^2 / (l^2 (l+k)^2),  dg = 2.
Bookkeeping B: S_B = G - cograph o K_f T gamma + cograph o hatDelta,  hatDelta = Evan N1 = khat^2/6.
Reference (P_phys, coefficient of pbar^2): graph + subtraction = eta/(72 eps^2) - 17 eta/(432 eps) (from the pieces
printed by toy_nested.py), (c') = eta/(36 eps), total eta/(72 eps^2) - 5 eta/(432 eps).

T^(2) of G with M on every line (only p is small besides M in expansion numerators; (k.p) already has degree 1):
    T G = -2 (k.p)^2 (lhat+khat)^2 / (D_l D_q D_k^4),  q = l + k,  D_x = x^2 + m   (odd-rank terms vanish)
Subtraction term, variant 'cmm' (child pole of the subgraph *as it appears in T G*, i.e. with mass M on its lines):
    K_f gamma_M = (khat^2/3 + eta k^2/6 + kappa eta m)/eps,  kappa = 1;  variant 'naive': kappa = 0.
    T^(2) of cograph o CT = -2 (k.p)^2 CT(k) / D_k^4   (M^2 of the CT counted as hard, degree 0)

Run: python -I toy_two_loop.py (sympy)
"""
import sys
import time

import sympy as sp

sys.path.insert(0, __file__.rsplit('/', 1)[0])
import ibp_sunset as ibp  # noqa: E402

t0 = time.time()
eps, eta, Lm, s0, s1 = sp.symbols('eps eta Lm s0 s1')   # Lm = log(m); s0, s1: unidentified-on-purpose constants
EG = sp.EulerGamma
d = ibp.d
R = ibp.Reducer(10)
DEPTH = 0          # keep eps^-2 .. eps^DEPTH


def J(a, b, c):
    """(cS, cT) of J(a,b,c) at unit mass (d-exact)."""
    return R.reduce(a, b, c)


def lin(terms):
    """sum of coef * J(...) with coef in QQ(d) or rational: terms = [(coef, (a,b,c)), ...]"""
    cS = cT = ibp.ZERO
    for coef, idx in terms:
        c = ibp.kq(coef)
        s_, t_ = J(*idx)
        cS += c * s_
        cT += c * t_
    return cS, cT


def poly_D(coeffs, base):
    """Expand prod of (linear combinations of D1, D2, D3, m=1) over the base denominator powers.
    coeffs: list of factors, each a dict {'D1':c, 'D2':c, 'D3':c, '1':c}; base = (a,b,c) denominator powers."""
    terms = {(0, 0, 0): sp.Integer(1)}
    for fac in coeffs:
        new = {}
        for shift, c in terms.items():
            for key, v in fac.items():
                s = list(shift)
                if key != '1':
                    s[int(key[1]) - 1] += 1
                s = tuple(s)
                new[s] = new.get(s, 0) + c * v
        terms = new
    return [(c, (base[0] - s[0], base[1] - s[1], base[2] - s[2])) for s, c in terms.items() if c != 0]


# Family: D1 = D_l (k1 = l), D2 = D_k (k2 = k), D3 = D_q (q = k1 + k2).  m = 1.
k2_ = {'D2': 1, '1': -1}                                   # k^2
q2_ = {'D3': 1, '1': -1}                                   # q^2
kq_ = {'D3': sp.Rational(1, 2), 'D2': sp.Rational(1, 2), 'D1': sp.Rational(-1, 2), '1': sp.Rational(-1, 2)}  # k.q
base = (1, 4, 1)
X = lin(poly_D([k2_, q2_], base))                           # int int k^2 q^2 / (D_l D_k^4 D_q)
Y = lin(poly_D([kq_, kq_], base))                           # int int (k.q)^2 / (...)
D_ = ibp.D
# rank-4 tensor int k^mu k^nu q^rho q^sigma F = A g^{mu nu} g^{rho sigma} + B (g^{mu rho} g^{nu sigma} + g^{mu sigma} g^{nu rho})
detf = D_ * (D_ + 2) * (D_ - 1)
A = tuple(((D_ + 1) * x - 2 * y) / detf for x, y in zip(X, Y))
B = tuple((D_ * y - x) / detf for x, y in zip(X, Y))


def two_loop_value(c):
    """unit-mass (cS, cT) -> sympy expression in eps: cS S + cT T1^2, S = G1^2 s(eps), T1 = G1/(eps(eps-1))."""
    G1 = sp.gamma(1 + eps)
    s = -sp.Rational(3, 2) / eps ** 2 - sp.Rational(9, 2) / eps + s0 + s1 * eps
    cS = ibp.K.to_sympy(c[0]).subs(d, 4 - 2 * eps)
    cT = ibp.K.to_sympy(c[1]).subs(d, 4 - 2 * eps)
    return cS * G1 ** 2 * s + cT * (G1 / (eps * (eps - 1))) ** 2


def one_loop(p, n):
    """int (k^2)^p / D^n at unit mass: tadpole_num * T1."""
    return ibp.K.to_sympy(ibp.tadpole_num(p, n)).subs(d, 4 - 2 * eps) * sp.gamma(1 + eps) / (eps * (eps - 1))


dd = 4 - 2 * eps
dh = -2 * eta
mass2 = sp.exp(-2 * eps * Lm)        # m^(d-4)   (two loops, dimensionless graph)
mass1 = sp.exp(-eps * Lm)            # m^(d/2-2) (one loop)

# Graph (a): -2 p_mu p_nu ghat_{rho sigma} T^{mu nu rho sigma}
#   = -2 [A p^2 dh + 2 B phat^2]   (basis: full p^2, phat^2)
graph = {'p2': -2 * dh * two_loop_value(A) * mass2, 'ph2': -4 * two_loop_value(B) * mass2}
# one-loop pieces of the cograph with a vertex V(k):
#   (k.p)^2 khat^2 -> (k^2)^2/(d(d+2)) (p^2 dh + 2 phat^2);  (k.p)^2 k^2 -> (k^2)^2 p^2/d;  (k.p)^2 -> k^2 p^2/d
I22, I12 = one_loop(2, 4), one_loop(1, 4)


def cograph(v_hat, v_k2, v_m):
    """T^(2) of int (k.p) V(k) / ((k^2)^2 (k+p)^2) with V = v_hat khat^2 + v_k2 k^2 + v_m m  ->  -2 (k.p)^2 V / D^4."""
    return {'p2': -2 * mass1 * (v_hat * dh * I22 / (dd * (dd + 2)) + v_k2 * I22 / dd + v_m * I12 / dd),
            'ph2': -2 * mass1 * (v_hat * 2 * I22 / (dd * (dd + 2)))}


def series(expr, lo=-2, hi=DEPTH):
    s = sp.series(sp.expand(expr), eps, 0, hi + 1).removeO()
    return {k: sp.simplify(sp.expand(s.coeff(eps, k))) for k in range(lo, hi + 1)}


def show(name, dct, lo=-2, hi=-1):
    for basis in ('p2', 'ph2'):
        ser = series(dct[basis], lo, hi)
        print('  %-28s [%s]  ' % (name, 'p^2 (full)' if basis == 'p2' else 'phat^2') +
              ', '.join('eps^%d: %s' % (k, sp.factor(v)) for k, v in ser.items()))


def add(*ds):
    return {b: sum(x[b] for x in ds) for b in ('p2', 'ph2')}


cprime = cograph(sp.Rational(1, 6), 0, 0)                   # (c'): hatDelta = khat^2/6, no pole
print('graph (a), T^(2) with M on every line:')
show('graph', graph, -2, 0)
for kappa, label in ((1, 'cmm'), (0, 'naive')):
    sub = cograph(-sp.Rational(1, 3) / eps, -eta / 6 / eps, -kappa * eta / eps)
    tot = add(graph, sub)
    print('variant %s (kappa = %d):' % (label, kappa))
    show('subtraction', sub, -2, 0)
    show('graph + subtraction  [K_f]', tot)
    show('S_B = + (c\')', add(tot, cprime))
# Projected (P_phys: phat -> 0, p^2 -> pbar^2) totals for the record
sub = cograph(-sp.Rational(1, 3) / eps, -eta / 6 / eps, -eta / eps)
SB = add(graph, sub, cprime)
ser = series(SB['p2'], -2, -1)
ok = sp.simplify(ser[-2] - eta / 72) == 0 and sp.simplify(ser[-1] + sp.Rational(5, 432) * eta) == 0
print('P_phys K_f S_B (coefficient of pbar^2):', ser, ' == {eta/72, -5 eta/432}:', ok)
print('[%.1fs]' % (time.time() - t0))
