"""Grassmann signs, external-only sources and the vertex bound through the installed HepKIT module.

Run from the repository root against an environment with the Community host
installed: ``python crates/feynkit-py/tests/installed_grassmann_signs.py``.
"""

from pathlib import Path

from symbolica.community import hepkit as hep

ROOT = Path(__file__).resolve().parents[3]
NATIVE = ROOT / "crates/feynkit-generator/tests/fixtures/bmhv_native_v2.json"
NO_FILTERS = dict(self_energy=None, tadpoles=None, zero_snails=None, progress=None)


def signs(result):
    """The Grassmann sign of every diagram, from its evaluated overall factor."""
    values = []
    for diagram in result:
        factor = str(diagram.overall_factor_expression())
        sign = -1 if "GrassmannSign(-1)" in factor else 1
        for head in ("InternalFermionLoopSign(-1)", "ExternalFermionOrderingSign(-1)"):
            if head in factor:
                sign = -sign
        values.append(sign)
    return sorted(values)


model = hep.Model.from_json(NATIVE.read_text())

# Standard processes keep their chain factors by default and agree with the
# Wick sign.
process = model.process(["G", "G"], ["G", "G"])
options = dict(loops=1, max_vertices=4, coupling_orders={"GW": 0, "GY": 0}, **NO_FILTERS)
default = process.generate_diagrams(**options)
wick = process.generate_diagrams(grassmann_signs="wick", **options)
chain = process.generate_diagrams(grassmann_signs="chain", **options)
assert len(default) == len(wick) == len(chain) > 0
assert all("GrassmannSign" not in str(d.overall_factor_expression()) for d in default)
assert all("GrassmannSign" in str(d.overall_factor_expression()) for d in wick)
for left, right in zip(chain, wick):
    assert left.overall_factor_expression(evaluate=True) == right.overall_factor_expression(evaluate=True)

# <omega_G Psibar_Q Psi_Q> with the Delta insertion: all +1 in the report's
# leg order, without a vertex bound.
result = model.process(["ghG", "Q1"], ["Q1"]).generate_diagrams(
    loops=1, coupling_orders={"DELTA": 1}, grassmann_leg_order=[0, 2, 1], **NO_FILTERS
)
assert signs(result) == [1] * 9, signs(result)

# <rho omega> and <omega rho> differ by the exchange of two odd legs.
for order, expected in (([0, 1], [1]), ([1, 0], [-1])):
    result = model.process(["rhoG", "ghG"], []).generate_diagrams(
        loops=0, coupling_orders={"SRC": 1}, grassmann_leg_order=order, **NO_FILTERS
    )
    assert signs(result) == expected

# Sources are external-only: no diagram of <omega_B omega_B> has an internal R.
result = model.process(["ghB", "ghB"], []).generate_diagrams(
    loops=1, coupling_orders={"SRC": 2, "DELTA": 0}, max_vertices=2, **NO_FILTERS
)
assert len(result) == 0

for invalid in (dict(grassmann_signs="global"), dict(grassmann_leg_order=[0, 1])):
    try:
        model.process(["ghG", "Q1"], ["Q1"]).generate_diagrams(loops=0, **invalid, **NO_FILTERS)
    except (ValueError, hep.GenerationError) as error:
        assert "grassmann" in str(error).lower() or "global" in str(error), error
    else:
        raise AssertionError(f"{invalid} was accepted")

print("ok")
