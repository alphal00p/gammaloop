"""Smoke test for an installed combined Symbolica community wheel.

This is intentionally not a workspace test: `feynkit-py` is an rlib, while the
external Symbolica community host builds and installs the single native wheel.
"""

import json
import sys

from symbolica import Expression, S
from symbolica.community import hepkit as feynkit
from symbolica.community.tensor import TensorName

assert feynkit.__name__ == "symbolica.community.hepkit"
# The host chooses the private registration name; public classes must have
# exactly one loaded native owner, without importing the GammaLoop application.
native_owners = [
    module
    for name, module in sys.modules.items()
    if name.startswith("symbolica.community.")
    and name.endswith("_native")
    and getattr(module, "FeynmanDiagram", None) is feynkit.FeynmanDiagram
]
assert len(native_owners) == 1
assert "_gammaloop" not in sys.modules

for exported_type in (
    feynkit.Model,
    feynkit.Process,
    feynkit.FeynmanDiagram,
    feynkit.TensorReducer,
    feynkit.CffRepresentation,
    feynkit.LtdRepresentation,
    feynkit.FourMomentum,
    feynkit.JetDefinition,
    feynkit.Helicity,
    feynkit.ObservableEvent,
    feynkit.ObservableEntry,
    feynkit.ObservableQuantity,
    feynkit.ObservableAccumulator,
    feynkit.ObservableSnapshot,
):
    assert exported_type.__module__ == "symbolica.community.hepkit"

momentum = feynkit.ThreeMomentum(3.0, 4.0, 0.0).on_shell()
assert momentum.components() == (5.0, 3.0, 4.0, 0.0)
assert Expression.__module__ == "symbolica.core"

quantity_definition = {"type": "particle", "pdgs": [1], "quantity": "Px"}
quantity = feynkit.ObservableQuantity(json.dumps(quantity_definition))
events = [
    feynkit.ObservableEvent(
        [], [feynkit.FourMomentum(4, 0.75, 0, 0)], [], [1], (10, 0)
    ),
    feynkit.ObservableEvent(
        [], [feynkit.FourMomentum(4, 1.25, 0, 0)], [], [1], (-6, 0)
    ),
]
assert quantity.evaluate(events[0])[0].value == 0.75
for incoming, outgoing, incoming_pdgs, outgoing_pdgs in [
    ([feynkit.FourMomentum(5, 3, 4, 0)], [], [], []),
    ([], [feynkit.FourMomentum(5, 3, 4, 0)], [], []),
    ([], [], [1], []),
    ([], [], [], [1]),
]:
    try:
        feynkit.ObservableEvent(incoming, outgoing, incoming_pdgs, outgoing_pdgs)
    except feynkit.ObservableError as error:
        assert error.__cause__ is not None
    else:
        raise AssertionError("mismatched momentum and PDG lengths accepted")
observable_settings = json.dumps(
    {
        "quantities": {"px": quantity_definition},
        "observables": {
            "px": {
                "quantity": "px",
                "kind": "continuous",
                "x_min": 0,
                "x_max": 2,
                "n_bins": 2,
                "misbinning_max_normalized_distance": 0.51,
            }
        },
    }
)
accumulator = feynkit.ObservableAccumulator(observable_settings)
assert all(accumulator.passes_selectors(event) for event in events)
accumulator.accumulate_sample([events])
accumulator.accumulate_sample([events], coefficient=0)
snapshot = accumulator.snapshot()
raw_histogram = json.loads(snapshot.to_json())["histograms"]["px"]
assert raw_histogram["sample_count"] == 2
assert raw_histogram["statistics"]["mitigated_cluster_count"] == 1
assert [entry["sum_weights"] for entry in raw_histogram["bins"]] == [2, 2]
restored = feynkit.ObservableSnapshot.from_json(snapshot.to_json())
resumed = feynkit.ObservableAccumulator(observable_settings)
resumed.restore_snapshot(restored)
assert json.loads(resumed.snapshot().to_json()) == json.loads(snapshot.to_json())
resumed.merge_snapshot(restored)
assert json.loads(resumed.snapshot().to_json())["histograms"]["px"]["sample_count"] == 4
assert "_gammaloop" not in sys.modules

dimension = S("feynkit_install_test::D")
mu = S("feynkit_install_test::mu")
nu = S("feynkit_install_test::nu")
mink = S("spenso::mink")
dot = S("spenso::dot")
loop_momentum = TensorName.vector("feynkit_install_test::k").to_expression()
projector_momentum = TensorName.vector("feynkit_install_test::p").to_expression()
tensor_input = (
    loop_momentum(mink(dimension, mu))
    * loop_momentum(mink(dimension, nu))
    * projector_momentum(mink(dimension, mu))
    * projector_momentum(mink(dimension, nu))
)
tensor_reduced = (
    feynkit.TensorReducer(dimension, integrated=[loop_momentum])
    .reduce(tensor_input)
    .to_expression()
)
tensor_expected = (
    dot(loop_momentum(mink(dimension)), loop_momentum(mink(dimension)))
    * dot(
        projector_momentum(mink(dimension)),
        projector_momentum(mink(dimension)),
    )
    / dimension
)
assert tensor_reduced == tensor_expected
