"""Typed Lorentz index spaces and the loop-order and role selection through the installed HepKIT module.

Run from the repository root against an environment with the Community host
installed: ``python crates/feynkit-py/tests/installed_lorentz_spaces.py``.
"""

import re
from pathlib import Path

from symbolica.community import hepkit as hep

ROOT = Path(__file__).resolve().parents[3]
EXAMPLE = ROOT / "crates/feynkit-model/tests/fixtures/schema_v2_example.json"
NO_FILTERS = dict(self_energy=None, tadpoles=None, zero_snails=None, progress=None)

model = hep.Model.from_json(EXAMPLE.read_text())
gluon = model.process(["G"], ["G"])

# The hatted counterterm structure has no four-dimensional lowering.
try:
    gluon.generate_diagrams(coupling_orders={"CT": 1}, **NO_FILTERS)
except Exception as error:  # noqa: BLE001 - the binding raises a generation error
    assert "hatted index" in str(error), error
else:
    raise AssertionError("a hatted slot must need split Lorentz spaces")

# Split spaces: full slots in d, barred legs embedded through PiBar, hatted
# dummies in dh.
split = gluon.generate_diagrams(lorentz_spaces="split", coupling_orders={"CT": 1, "CTPOLE": 1}, **NO_FILTERS)
assert len(split) == 1
# The canonical string without symbol attributes: spenso::{...}::mink(...) reads spenso::mink(...).
numerator = re.sub(r"::\{[^}]*\}::", "::", split[0].numerator_expression().to_canonical_string())
for piece in ("feynkit_generator::PiBar(", "mink(UFO::d,", "mink(UFO::dh,", "mink(4,"):
    assert piece in numerator, (piece, numerator)

# Split numerators already carry their dimensions: an amplitude must not promote them.
quark = model.process(["Q"], ["Q", "G"])
split_tree = dict(lorentz_spaces="split", coupling_orders={"QCD": 1}, **NO_FILTERS)
assert quark.generate_amplitude(**split_tree) is not None
try:
    quark.generate_amplitude(dimension=6, **split_tree)
except hep.GenerationError as error:
    assert "not promoted" in str(error), error
else:
    raise AssertionError("a split amplitude must refuse a dimension other than 4")

# Total loop order 1 = the one-loop graphs plus the tree graphs with one
# order-1 counterterm.
common = dict(lorentz_spaces="split", **NO_FILTERS)
total = gluon.generate_diagrams(
    loops=(0, 1), total_loop_order=1, coupling_orders={"QCD": 2, "SRC": 0, "DELTA": 0}, **common
)
one_loop = gluon.generate_diagrams(loops=1, coupling_orders={"QCD": 2, "CT": 0, "SRC": 0, "DELTA": 0}, **common)
counterterms = gluon.generate_diagrams(coupling_orders={"QCD": 2, "CT": 1}, **common)
assert len(counterterms) == 2
assert len(total) == len(one_loop) + len(counterterms), (len(total), len(one_loop), len(counterterms))

# Exactly one breaking vertex selects the Delta insertions.
insertion = model.process(["ghG", "Q"], ["Q"])
by_role = insertion.generate_diagrams(
    loops=(0, 1), role_counts={"breaking": 1}, coupling_orders={"QCD": 3, "CT": 0}, lorentz_spaces="split", **NO_FILTERS
)
by_order = insertion.generate_diagrams(
    loops=(0, 1), coupling_orders={"QCD": 3, "CT": 0, "DELTA": 1}, lorentz_spaces="split", **NO_FILTERS
)
assert len(by_role) == len(by_order) > 1

for keyword, value, name in (("lorentz_spaces", "bmhv", "bmhv"), ("role_counts", {"counterterm": 1}, "counterterm")):
    try:
        gluon.generate_diagrams(**{keyword: value}, **NO_FILTERS)
    except ValueError as error:
        assert name in str(error), error
    else:
        raise AssertionError(f"{keyword}={value!r} must be rejected")

print("ok")
