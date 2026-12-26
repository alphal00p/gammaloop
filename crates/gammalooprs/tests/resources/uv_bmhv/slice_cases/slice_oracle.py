"""Exact oracle of the one-loop values in this directory (classifier.json, dirac_word.json, metric_trace.json,
vakint_boundary.json). Not run by the Rust tests.

Run: python3 -I slice_oracle.py   (sympy; prints every value and exits non-zero if a fixture differs)

Conventions (those of the fixtures): Euclidean, measure exp(gamma_E eps) d^dk/pi^(d/2), d = 4 - 2 eps; the
Lorentz space splits into a barred (4) and a hatted (h = dh) part, h = -2 eta. A tensor integral is reduced in d
dimensions with the full metric and then split:
    <k^mu k^nu>             = g^{mu nu} (k^2)/d,
    <k^mu k^nu k^rho k^sig> = (g g + g g + g g) (k^2)^2/(d (d + 2)),
so a closed full metric is d, a closed barred one 4, a closed hatted one h, and a mixed barred-hatted one 0.
One-loop tadpole master (only its 1/eps coefficient is used; it carries no exp(gamma_E eps) dependence):
    I(a, n) = int (k^2)^a/(k^2 + M2)^n = Gamma(a + d/2) Gamma(n - a - d/2)/(Gamma(d/2) Gamma(n)) M2^(d/2 + a - n).
"""
import json
import pathlib
import sys

import sympy as sp

eps, eta, h, d, M2, k2, kh2 = sp.symbols('eps eta h d M2 k2 kh2')
HERE = pathlib.Path(__file__).resolve().parent


def pole(expr):
    """Coefficient of 1/eps (expr given as a function of d = 4 - 2 eps, h and the rest)."""
    expr = sp.gammasimp(expr.subs(d, 4 - 2 * eps))
    return sp.simplify(sp.series(expr, eps, 0, 1).removeO().coeff(eps, -1))


def tadpole(a, n, mass=1):
    """I(a, n) with M2 = mass (M2 kept symbolic when mass is M2)."""
    return (sp.gamma(a + d / 2) * sp.gamma(n - a - d / 2) / (sp.gamma(d / 2) * sp.gamma(n))
            * mass ** (d / 2 + a - n))


def fixture(name, *path):
    value = json.loads((HERE / name).read_text())
    for key in path:
        value = value[key]
    if isinstance(value, str):
        return sp.sympify(value.replace('^', '**'), locals={'eps': eps, 'eta': eta, 'h': h, 'd': d, 'M2': M2,
                                                             'k2': k2, 'kh2': kh2})
    return sp.Integer(value)


def on_shell(expr):
    return sp.expand(expr.subs(h, -2 * eta))


values = {}
# classifier: int (kbar^2 - khat^2 + m^2)/(k^2 + m^2)^3 at m = 1; kbar^2 -> 4 k^2/d, khat^2 -> h k^2/d.
values[('classifier.json', 'pole')] = on_shell(pole((4 - h) / d * tadpole(1, 3) + tadpole(0, 3))) / eps
# pure Dirac word: gamma_mu gamma^mu with every matrix in 4 + h (an eps-free scalar), times the unit bubble.
values[('dirac_word.json', 'pole')] = on_shell((4 + h) * pole(tadpole(0, 2))) / eps
# closed full metric d times int khat^2/(k^2 + 1)^3; the wrong reading closes it as 4 + h.
values[('metric_trace.json', 'pole')] = on_shell(pole(d * h / d * tadpole(1, 3))) / eps
values[('metric_trace.json', 'pole_with_four_plus_dh')] = on_shell(pole((4 + h) * h / d * tadpole(1, 3))) / eps

# The seven pieces of the toy's one-loop child: int N/P^n, P = l^2 + M2, 1/eps coefficient over that of int 1/P^2;
# k is the boundary momentum (k2 = k.k, kh2 = khat.khat, khat.k = kh2).
unit = pole(tadpole(0, 2, M2))
pieces = {
    'T1': h / d * tadpole(1, 2, M2),                                          # lhat^2 / P^2
    'T2': 0,                                                                  # lhat^2 (l.k) / P^3 (odd)
    'T3': k2 * h / d * tadpole(1, 3, M2),                                     # lhat^2 k^2 / P^3
    'T4': (h * k2 + 2 * kh2) / (d * (d + 2)) * tadpole(2, 4, M2),             # lhat^2 (l.k)^2 / P^4
    'T5': 0,                                                                  # lhat.khat / P^2 (odd)
    'T6': kh2 / d * tadpole(1, 3, M2),                                        # (lhat.khat) (l.k) / P^3
    'T7': kh2 * tadpole(0, 2, M2),                                            # khat^2 / P^2
}
weights = json.loads((HERE / 'vakint_boundary.json').read_text())['toy_child_assembly']['coefficients']
assembly = 0
for name, integral in pieces.items():
    value = on_shell(sp.simplify(pole(sp.sympify(integral)) / unit))
    values[('vakint_boundary.json', 'toy_child_pieces', name)] = value
    assembly += weights[name] * value
values[('vakint_boundary.json', 'toy_child_assembly', 'pole')] = sp.expand(assembly)
# rank four: (g g + g g + g g) contracted with ghat ghat gives h^2 + 2 h, with gbar ghat 4 h; with g g: d^2 + 2 d.
values[('vakint_boundary.json', 'rank_four_averages', 'hat_hat')] = sp.factor((h * h + 2 * h) / (d * d + 2 * d))
values[('vakint_boundary.json', 'rank_four_averages', 'bar_hat')] = sp.factor((4 * h + 0 + 0) / (d * d + 2 * d))

bad = 0
for (name, *path), value in values.items():
    expected = fixture(name, *path)
    same = sp.simplify(value - expected) == 0
    bad += not same
    print(f"{name} {'/'.join(path)}: {value}   fixture {expected}   {'equal' if same else 'DIFFERENT'}")
print(f'{len(values)} values, {bad} different')
sys.exit(1 if bad else 0)
