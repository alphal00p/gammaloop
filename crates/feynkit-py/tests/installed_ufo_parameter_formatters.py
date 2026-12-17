"""Run in a fresh interpreter: UFO parsing must not create unformatted symbols."""

import json
import tempfile
from pathlib import Path

from symbolica import S
from symbolica.community import hepkit as hep
from symbolica.community.tensor import TensorExpression

root = Path(__file__).resolve().parents[3]
model = hep.UfoLoader(simplify_model=False).load(root / "assets/models/ufo/sm").model
assert model.particle("e-").electric_charge == -model.parameter("ee").symbol
for parameter in model.parameters:
    if parameter.texname:
        assert parameter.texname in parameter.symbol.to_latex(), parameter.name
        typst = parameter.symbol.to_typst()
        assert (parameter.typstname or "") in typst, parameter.name
assert model.parameter("aEW").typstname is None
assert 'α_("EW")' in model.parameter("aEW").symbol.to_typst()

# This model supplies LaTeX names only. Its derived labels also reach symbols that
# notebook code created before the import.
S("UFO::mass_scalar_1")
scalars = hep.UfoLoader(simplify_model=False).load(root / "assets/models/ufo/scalars")
for name, typst, mathml in [
    ("lam", "λ", "<mi>λ</mi>"),
    ("mass_scalar_1", "m_(1)", "<msub><mi>m</mi><mn>1</mn></msub>"),
    ("width_scalar_2", "w_(2)", "<msub><mi>w</mi><mn>2</mn></msub>"),
]:
    parameter = scalars.model.parameter(name)
    assert parameter.typstname is None and parameter.mathmlname is None
    assert typst in TensorExpression(parameter.symbol).to_typst(), name
    assert mathml in parameter._repr_html_(), name

# The loader also accepts JSON. Preserve its labels across the intermediate
# Python model, which does not include texnames in its own JSON export.
definition = json.loads(hep.Model.scalar_qed().to_json())
for parameter in definition["parameters"]:
    if parameter["name"] == "mass":
        parameter["name"] = "importMass"
        parameter["texname"] = "m_{test}"
        parameter["typstname"] = "m_(upright(test))"
for particle in definition["particles"]:
    if particle["mass"] == "mass":
        particle["mass"] = "importMass"
for propagator in definition["propagators"]:
    propagator["denominator"] = propagator["denominator"].replace("mass", "importMass")
with tempfile.TemporaryDirectory() as directory:
    path = Path(directory) / "labelled.json"
    path.write_text(json.dumps(definition), encoding="utf-8")
    imported = hep.UfoLoader(simplify_model=False).load(path).model
    mass = imported.parameter("importMass")
    assert mass.texname == "m_{test}"
    assert "m_{test}" in mass.symbol.to_latex()
    assert mass.typstname == "m_(upright(test))"
    assert mass.typstname in mass.symbol.to_typst()
    assert imported.particle("phi+").electric_charge == imported.parameter("e").symbol
    assert (
        imported.particle("phi-").electric_charge
        == -imported.particle("phi+").electric_charge
    )

print("UFO-first and JSON loader parameter formatters passed")
