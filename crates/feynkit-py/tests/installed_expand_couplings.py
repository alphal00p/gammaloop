"""Coupling and parameter expansion preserve tensor ports and their precise Python return types."""

import json
from typing_extensions import assert_type

from symbolica import E, Expression, S
from symbolica.community import hepkit as hep
from symbolica.community.tensor import (
    Representation,
    TensorExpression,
    TensorName,
    TensorStructure,
)

model = hep.Model.standard_model()
coupling = S("UFO::GC_11")
analytic = model.coupling("GC_11").expression
assert_type(model.expand_couplings(coupling), Expression)
plain = model.expand_couplings(coupling)
assert type(plain) is Expression
assert plain == analytic

# Deliberately use noncanonical logical port order, including typed zero tensors.
lorentz = Representation.mink(4)
vector = TensorName.vector("coupling_test::v")
ordered = vector(lorentz("nu")) * vector(lorentz("mu"))
for source in (
    coupling * ordered,
    (coupling + 1) * ordered,
    (coupling - analytic) * ordered,
    0 * ordered,
    TensorExpression(coupling),
    ordered,
):
    assert isinstance(source, TensorExpression)
    before = source.to_expression()
    result = model.expand_couplings(source)
    assert_type(result, TensorExpression)
    assert type(result) is TensorExpression
    assert result.structure.axes == source.structure.axes
    assert result.to_expression() == model.expand_couplings(before)
    assert source.to_expression() == before
    assert model.expand_couplings(result) == result

cancelled = model.expand_couplings((coupling - analytic) * ordered)
assert isinstance(cancelled, TensorExpression)
assert not cancelled and cancelled.rank == 2
assert model.expand_couplings(coupling * ordered) == analytic * ordered

# A user-defined vanishing coupling must retain the rank of an open tensor too.
definition = json.loads(model.to_json())
next(c for c in definition["couplings"] if c["name"] == "GC_11")["expression"] = "0"
zero_model = hep.Model.from_json(json.dumps(definition))
zero = zero_model.expand_couplings(coupling * ordered)
assert isinstance(zero, TensorExpression)
assert not zero and zero.structure.axes == ordered.structure.axes

# Exercise a factored generated numerator without expanding its local factors.
diagram = model.process(["e-", "e+"], ["a", "a"]).generate_diagrams(
    loops=hep.diagram.Loops.total(0), name_prefix="D"
)[0]
numerator = diagram.numerator_expression(in_lmb=True)
expanded = model.expand_couplings(numerator)
assert expanded.structure.axes == numerator.structure.axes
assert expanded.to_expression() == model.expand_couplings(numerator.to_expression())
assert not expanded.to_expression().matches(S("UFO::GC_3"))

# Follow the notebook's weighted numerator through both multiplication orders.
weight = diagram.overall_factor_expression(evaluate=True)
assert_type(numerator * weight, TensorExpression)
assert_type(weight * numerator, TensorExpression)
for weighted in (numerator * weight, weight * numerator):
    massless = model.expand_couplings(weighted)
    assert_type(massless, TensorExpression)
    collected = massless.with_lorentz_dimension(S("D")).collect_factors()
    assert_type(collected, TensorExpression)
    assert_type(collected.structure, TensorStructure)
    assert type(collected) is TensorExpression
    assert (
        collected.structure.axes
        == numerator.with_lorentz_dimension(S("D")).structure.axes
    )

assert model.expand_couplings(E("0")) == 0

# Parameters expand to their definitions with the same types and ports.
strong = model.parameter("G")
assert_type(model.expand_parameters(strong.symbol), Expression)
assert model.expand_parameters(strong.symbol) == strong.expression
assert_type(model.expand_parameters(strong.symbol * ordered), TensorExpression)
assert model.expand_parameters(strong.symbol * ordered) == strong.expression * ordered

# The square of a mass that a model file states by its square is the stated parameter.
definition = json.loads(hep.Model.phi4().to_json())
definition["schema_version"] = 2
next(p for p in definition["parameters"] if p["name"] == "mass")["name"] = "m2"
definition["particles"][0].update(mass="ZERO", mass_squared="m2")
definition["propagators"][0]["denominator"] = "P^2 - m2"
squared_mass_model = hep.Model.from_json(json.dumps(definition))
difference = squared_mass_model.particle("phi").mass ** 2 - S("UFO::m2")
assert difference != 0
assert squared_mass_model.expand_parameters(difference) == 0

# Unqualified user symbols share E's module namespace even when it is customized.
SYMBOLICA_NAMESPACE = "coupling_input"
expression = model.parse_expression("weight*GC_11*Q(0,cind(0))")
assert_type(expression, Expression)
momentum = E("gammalooprs::Q(0,spenso::cind(0))")
assert model.expand_couplings(expression) == E("weight") * analytic * momentum

print(
    "Coupling and parameter expansion: overloads, coefficients, ordered ports, zeros, "
    "squared mass and diagram passed"
)
