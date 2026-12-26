"""Fixture vacuum_two_loop_rustred.json: the equal-mass two-loop vacuum family reduced by Vakint's RustRed (exact
in d).

Run from the repository's root (writes the fixture to the path given as second argument, default: print to stdout):
    SYMBOLICA_LICENSE=... <python with the PyPI symbolica 3.0.3 wheel> -I \
        crates/gammalooprs/tests/resources/uv_literature/make_rustred_fixture.py 11 \
        crates/gammalooprs/tests/resources/uv_literature/vacuum_two_loop_rustred.json [tmpdir]

RustRed of the PyPI wheel (symbolica 3.0.3 with HepKIT/Vakint), `substitute_masters=False`, MS-bar, Minkowski,
propagators 1/(k^2 - muvsq). For every canonical index triple a >= b >= c >= 1 with a + b + c <= N the raw result is
divided by the convention prefactor
    J_M(a,b,c) = (-1)^(a+b+c+1)/(256 pi^4) (mursq/muvsq)^(2 eps) muvsq^(4-a-b-c)
                 [cS(d) miT111 + cT(d) Gam(1,1)^2/(eps^2 (1-eps)^2)],   d = 4 - 2 eps,
(the MS-bar Minkowski measure per loop against the Euclidean unit-mass measure d^dk/pi^(d/2), the mass dimension
restored, and the two-loop tadpole master written through Gam(1,1)), and the two coefficients cS, cT (the Euclidean
unit-mass reduction J = cS S + cT T1^2) are written as rational functions of d. The script fails if the quotient is
not of this form (any other symbol left in cS or cT, or a remainder that is not proportional to Gam(1,1)^2).
"""

import json
import sys
import time

from symbolica import E, S
from symbolica.community.hepkit.vakint import Vakint, VakintEvaluationMethod

N = int(sys.argv[1]) if len(sys.argv) > 1 else 11
OUT = sys.argv[2] if len(sys.argv) > 2 else None
TMP = sys.argv[3] if len(sys.argv) > 3 else "vakint_tmp"
t0 = time.time()
vk = Vakint(
    integral_normalization_factor="MSbar",
    mu_r_sq_symbol=S("vakint::mursq"),
    number_of_terms_in_epsilon_expansion=3,
    evaluation_order=[
        VakintEvaluationMethod.new_rustred_method(substitute_masters=False)
    ],
    temporary_directory=TMP,
)

eps = E("ε", default_namespace="vakint")
d = S("d")
miT111 = E("miT111", default_namespace="vakint")
gam = E("Gam(1,1)", default_namespace="vakint")
allowed = {"d"}

triples = sorted(
    {
        (a, b, c)
        for a in range(1, N)
        for b in range(1, a + 1)
        for c in range(1, b + 1)
        if a + b + c <= N
    },
    key=lambda t: (sum(t), t),
)


def symbols_of(expr):
    return {
        str(s).split("::")[-1]
        for s in expr.get_all_symbols(include_function_symbols=True)
    }


def as_d_function(expr):
    """eps -> (4 - d)/2, then an exact rational function of d, printed as a Symbolica expression string."""
    x = expr.replace(eps, (E("4") - E("d")) / 2)
    rp = x.to_rational_polynomial()
    out = rp.to_expression()
    extra = symbols_of(out) - allowed
    if extra:
        raise SystemExit(f"coefficient depends on {sorted(extra)}: {out}")
    return out


entries = []
for a, b, c in triples:
    topo = (
        f"topo(prop(1,edge(1,2),k(1),muvsq,{a})*prop(2,edge(1,2),k(2),muvsq,{b})"
        f"*prop(3,edge(2,1),k(1)+k(2),muvsq,{c}))"
    )
    got = vk.evaluate(E(topo, default_namespace="vakint"))
    sign = (-1) ** (a + b + c + 1)
    pref = E(
        f"{sign}/256*𝜋^(-4)*mursq^(2*ε)*(muvsq^(-1))^(2*ε)*muvsq^({4 - a - b - c})",
        default_namespace="vakint",
    )
    quotient = (got / pref).expand()
    c_s = quotient.coefficient(miT111)
    rest = (quotient - (c_s * miT111)).expand()
    c_t = (rest * eps**2 * (1 - eps) ** 2 / gam**2).expand()
    cs_d = as_d_function(c_s)
    ct_d = as_d_function(c_t)
    entries.append(
        {
            "indices": [a, b, c],
            "sunset": str(cs_d).replace("**", "^"),
            "tadpole_squared": str(ct_d).replace("**", "^"),
            "rustred_raw": str(got),
        }
    )

doc = {
    "provenance": (
        "Vakint RustRed (PyPI symbolica 3.0.3 / HepKIT, substitute_masters=False, MS-bar, Minkowski), "
        "generated from the repository's root by python3 -I "
        f"crates/gammalooprs/tests/resources/uv_literature/make_rustred_fixture.py {N} <this file>; "
        "coefficients divided by the convention prefactor (the script's docstring): "
        "J_M(a,b,c) = (-1)^(a+b+c+1)/(256 pi^4) (mursq/muvsq)^(2 eps) muvsq^(4-a-b-c) "
        "[sunset(d) miT111 + tadpole_squared(d) Gam(1,1)^2/(eps^2 (1-eps)^2)], d = 4 - 2 eps; "
        "sunset and tadpole_squared are the Euclidean unit-mass reduction J = cS S + cT T1^2"
    ),
    "dimension": "d",
    "max_index_sum": N,
    "integrals": entries,
}
text = json.dumps(doc, indent=1, ensure_ascii=False) + "\n"
if OUT:
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
else:
    sys.stdout.write(text)
print(
    f"{len(entries)} integrals (index sum <= {N}) in {time.time() - t0:.1f}s",
    file=sys.stderr,
)
