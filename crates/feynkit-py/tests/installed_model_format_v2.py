"""Model format version 2 through the installed HepKIT module.

Run from the repository root against an environment with the Community host
installed: ``python crates/feynkit-py/tests/installed_model_format_v2.py``.
"""

import json
from pathlib import Path

from symbolica import E
from symbolica.community import hepkit as hep

ROOT = Path(__file__).resolve().parents[3]
EXAMPLE = ROOT / "crates/feynkit-model/tests/fixtures/schema_v2_example.json"

# Version-1 models: defaults equal the version-1 predicates.
sm = hep.Model.standard_model()
assert sm.schema_version == 1
assert sm.regularization is None and sm.operators == [] and sm.gauge_groups == []
assert sm.flavour is None and sm.extensions == {}
for particle in sm.particles:
    odd = particle.spin % 2 == 0 or particle.ghost_number != 0
    assert particle.is_grassmann_odd == odd, particle.name
    assert particle.statistics == ("fermionic" if odd else "bosonic")
    assert particle.is_ghost == (particle.ghost_number != 0), particle.name
    assert particle.is_external_only == (not particle.propagating)
    assert not particle.is_brst_source and particle.source_of is None
for vertex in sm.vertex_rules:
    assert (vertex.loop_order, vertex.role, vertex.operator) == (0, "tree", None)
    assert vertex.grassmann_order is None and not vertex.is_evanescent
assert all(coupling.laurent is None for coupling in sm.couplings)
assert {order["kind"] for order in sm.orders} == {"coupling"}

# The version-2 example.
text = EXAMPLE.read_text()
model = hep.Model.from_json(text)
assert model.schema_version == 2
rho = model.particle("rhoG")
assert rho.field_kind == "brst_source" and rho.is_brst_source
assert rho.is_external_only and not rho.propagating and rho.is_grassmann_odd
assert rho.source_of.name == "G" and rho.ghost_number == -1
spinor_source = model.particle("RQ")
assert spinor_source.statistics == "bosonic" and spinor_source.is_fermion
assert model.particle("ghG~").field_kind == "antighost"
assert model.particle("Q").multiplet == {"name": "Q", "components": {"flavour": 1}}
assert model.particle("Q").representations == {"SU3C": "3"}

counterterm = next(v for v in model.vertex_rules if v.name == "CT1_GG")
assert (counterterm.loop_order, counterterm.role) == (1, "ct_singular")
assert counterterm.operator == "dS1_GG" and counterterm.is_evanescent
breaking = next(v for v in model.vertex_rules if v.name == "V_DELTA_GHG_QQ")
assert breaking.role == "breaking" and breaking.grassmann_order == [0, 1, 2]
assert breaking.odd_leg_order() == [0, 1, 2]

coupling = model.coupling("GC_CT1_GG_HAT")
assert coupling.laurent_variable == E("UFO::eps")
assert set(coupling.laurent) == {-1}
residue = coupling.laurent[-1]
assert (residue / E("UFO::eps") - coupling.expression).expand() == 0

regularization = model.regularization
assert regularization["scheme"] == "BMHV"
assert regularization["epsilon"] == E("UFO::eps")
assert regularization["evanescent_tag"] == E("UFO::eta")
assert regularization["renormalization_scheme"] == "MSbar"
assert regularization["counterterm_convention"] == {
    "vertex": "i_vertex_function",
    "loop_factor": "explicit",
}
assert model.gauge_groups == [
    {"name": "SU3C", "kind": "SU", "n": 3, "coupling": "gs", "native": "color"}
]
assert model.flavour == {"families": 1, "matrices": {}}
assert [op["name"] for op in model.operators] == ["S0", "Delta_1", "dS1_GG", "Q_L_G"]
assert model.operators[2]["vertex_rules"] == ["CT1_GG"]
assert model.extensions["example"]["reference"].startswith("one_loop_gamma5")
orders = {order["name"]: order for order in model.orders}
assert orders["CTPOLE"]["kind"] == "role" and orders["CTPOLE"]["role"] == "ct_singular"

# Round trip: every declaration is written back.
written = json.loads(model.to_json(pretty=False))
assert written["schema_version"] == 2
assert hep.Model.from_json(model.to_json()).to_json() == model.to_json()
assert written["particles"][5]["source_of"] == "G"

# Validation errors reach Python.
broken = json.loads(text)
broken["vertex_rules"][4]["grassmann_order"] = [0, 1]
try:
    hep.Model.from_json(json.dumps(broken))
except Exception as error:  # noqa: BLE001 - the binding maps model errors to one class
    assert "Grassmann order" in str(error), error
else:
    raise AssertionError("an invalid Grassmann order was accepted")

print("model format version 2: ok")
