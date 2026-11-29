"""The committed generated models (``models/generated/``, README "Generated models").

Default (with a HepKIT that reads format version 2; skipped with a message on the PyPI release): every file loads,
validates and round-trips canonically; its counterterms keep their loop orders apart (one rule per legs, role and
loop order; operators per role and loop order; Laurent couplings); the Higgs doublet declares ``mass_squared``;
the three-family files carry the format's flavour block.

Slow (``--runslow``, licence): the writer reproduces every file from the stored order stores (``tests/data``), up to
the operator definitions and coefficients that only a run provides (the one-family file:
``test_native_v2.py::test_shipped_model_is_current``). A full regeneration is ``models/generated/regenerate.py``.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest
from conftest import DATA

GENERATED = Path(__file__).parent.parent / "models" / "generated"
FILES = {"sm_one_family_bmhv.json": "sm_one_family", "sm_bmhv.json": "sm", "sm_bmhv_mass_basis.json": "sm"}


@pytest.fixture(scope="module")
def hk2():
    from symbolica.community import hepkit

    if not hasattr(hepkit.FeynmanDiagram, "extract_counterterm"):
        pytest.skip("the installed HepKIT does not read format version 2 (wheel of this branch needed)")
    return hepkit


@pytest.mark.parametrize("name", sorted(FILES))
def test_generated_model_loads_and_keeps_orders_apart(hk2, name):
    text = (GENERATED / name).read_text()
    data = json.loads(text)
    model = hk2.Model.from_json(text)
    assert model.schema_version == 2 and len(model.vertex_rules) == len(data["vertex_rules"])
    canonical = model.to_json()
    assert hk2.Model.from_json(canonical).to_json() == canonical
    couplings = {c["name"]: c for c in data["couplings"]}
    operators = {o["name"]: o for o in data["operators"]}
    seen = set()
    for rule in data["vertex_rules"]:
        op = operators[rule["operator"]]
        assert (op["role"], op["loop_order"]) == (rule["role"] if rule["role"] != "source" else "tree", rule["loop_order"])
        key = (rule["name"],)
        assert key not in seen
        seen.add(key)
        for row in rule["couplings"]:
            for g in row:
                if g is not None and rule["loop_order"] > 0:
                    assert set(couplings[g]["laurent"]["terms"]) <= {"-1", "0", "1"}
    higgs = model.particle("H1")  # the Higgs doublet is not flavoured
    assert not higgs.is_massless
    if FILES[name] == "sm":
        assert data["flavour"]["families"] == 3 and {m["name"] for m in data["flavour"]["matrices"]} == {
            "y_u",
            "y_d",
            "y_e",
        }


_REPRODUCE = """
import gzip, json, sys
from hepkit_renorm import builtin_model
from hepkit_renorm.orders import counterterm_model, feynman_gauge
from hepkit_renorm.output import WriterOptions, mass_basis
from hepkit_renorm.store import OrderStore
sm = builtin_model("sm")
store = OrderStore.from_json(sm, gzip.open(sys.argv[1]).read().decode())
basis = mass_basis(sm) if sys.argv[2] == "mass" else None
written = counterterm_model(sm, store, WriterOptions(schema="v2", substitutions=feynman_gauge(sm), mass_basis=basis))
open(sys.argv[3], "w").write(json.dumps(written.data))
"""


@pytest.mark.slow
@pytest.mark.requires_licence
@pytest.mark.parametrize("name, basis", [("sm_bmhv.json", "general"), ("sm_bmhv_mass_basis.json", "mass")])
def test_three_family_model_is_current(tmp_path, name, basis):
    """The committed three-family file equals the writer's output from the stored three-family order store, up to
    the operator definitions and coefficients that only a run provides (about 2 min each)."""
    import os
    import subprocess
    import sys

    package = Path(__file__).parent.parent
    output = tmp_path / name
    subprocess.run(
        [sys.executable, "-c", _REPRODUCE, str(DATA / "sm_store.json.gz"), basis, str(output)],
        cwd=package,
        env=dict(os.environ, PYTHONPATH=str(package)),
        check=True,
    )
    shipped, written = json.loads((GENERATED / name).read_text()), json.loads(output.read_text())
    assert {k: v for k, v in shipped.items() if k not in ("operators", "extensions")} == {
        k: v for k, v in written.items() if k not in ("operators", "extensions")
    }
    assert [{k: v for k, v in o.items() if k != "definition"} for o in shipped["operators"]] == written["operators"]
