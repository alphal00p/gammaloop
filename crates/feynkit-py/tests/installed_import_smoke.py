"""Smoke test for an installed combined Symbolica community wheel.

This is intentionally not a workspace test: `feynkit-py` is an rlib, while the
external Symbolica community host builds and installs the single native wheel.
"""

import importlib
import json
import sys
from types import ModuleType

import symbolica.community.hepkit
import symbolica.community.hepkit.diagram
from symbolica import Expression, S
from symbolica.community import hepkit as feynkit
from symbolica.community.graph import Bridges as GraphBridges
from symbolica.community.hepkit import Model, Process, diagram
from symbolica.community.hepkit.diagram import (
    AmplitudeRequest,
    CrossSectionRequest,
    FeynmanDiagramIterator,
    FeynmanDiagramSet,
    Restrict,
    TopologyRules,
)
from symbolica.community.hepkit.energy import CffRepresentation
from symbolica.community.hepkit.kinematics import ThreeMomentum
from symbolica.community.tensor import TensorName

PACKAGE = "symbolica.community.hepkit"
SUBMODULES = (
    "model",
    "ufo",
    "diagram",
    "amplitude",
    "kinematics",
    "observables",
    "energy",
    "integrals",
    "tensor",
)
# Headline entry points re-exported by the package, with their owning submodule.
HEADLINE = {
    "Model": "model",
    "UfoLoader": "ufo",
    "Process": "diagram",
    "FeynmanDiagram": "diagram",
    "Amplitude": "amplitude",
    "SquaredAmplitude": "amplitude",
    "Kinematics": "kinematics",
    "FourMomentum": "kinematics",
    "IntegralFamily": "integrals",
    "TensorReducer": "tensor",
}

assert feynkit.__name__ == PACKAGE
assert symbolica.community.hepkit is feynkit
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

# Every domain submodule is a real module: an attribute of the package, published in
# sys.modules under its qualified name, importable and documented.
for name in SUBMODULES:
    module = getattr(feynkit, name)
    qualified = f"{PACKAGE}.{name}"
    assert isinstance(module, ModuleType), name
    assert module.__name__ == qualified, module.__name__
    assert sys.modules[qualified] is module, qualified
    assert importlib.import_module(qualified) is module, qualified
    assert module.__doc__ and "Examples\n--------" in module.__doc__, qualified
    classes = [
        value
        for value in vars(module).values()
        if isinstance(value, type) and value.__module__ == qualified
    ]
    assert classes, qualified

# All four import styles resolve to the same native objects.
assert (
    symbolica.community.hepkit.diagram is diagram is feynkit.diagram
)  # import pkg.sub
assert feynkit.diagram.TopologyRules is diagram.TopologyRules is TopologyRules
assert feynkit.diagram.Restrict is Restrict
assert feynkit.diagram.AmplitudeRequest is AmplitudeRequest
assert feynkit.diagram.CrossSectionRequest is CrossSectionRequest
assert feynkit.diagram.FeynmanDiagramSet is FeynmanDiagramSet
assert feynkit.diagram.FeynmanDiagramIterator is FeynmanDiagramIterator
# The staged request and built-set names of the previous API are gone everywhere.
for removed in ("Request", "BuiltDiagramSet", "BuiltDiagramIterator"):
    assert not hasattr(feynkit, removed), removed
    assert not hasattr(feynkit.diagram, removed), removed
    try:
        exec(f"from symbolica.community.hepkit.diagram import {removed}", {})  # noqa: S102
    except ImportError:
        pass
    else:
        raise AssertionError(f"{removed} is still importable from hepkit.diagram")
assert feynkit.kinematics.ThreeMomentum is ThreeMomentum
assert feynkit.energy.CffRepresentation is CffRepresentation
assert Model is feynkit.Model is feynkit.model.Model
assert Process is feynkit.Process is feynkit.diagram.Process
# The diagram submodule re-exports the linnet bridge policy used by TopologyRules.
assert feynkit.diagram.Bridges is GraphBridges
assert repr(TopologyRules.one_pi().bridges) == repr(GraphBridges.one_pi())

# Headline entry points are the submodule classes themselves, not copies.
for name, owner in HEADLINE.items():
    exported = getattr(feynkit, name)
    assert exported is getattr(getattr(feynkit, owner), name), name
    assert exported.__module__ == f"{PACKAGE}.{owner}", (name, exported.__module__)
assert feynkit.Symbols.__module__ == PACKAGE
assert feynkit.FeynkitError.__module__ == PACKAGE
assert issubclass(feynkit.FeynkitError, Exception)

# Every other class lives only in its domain submodule.
public_types = {
    name
    for name, value in vars(feynkit).items()
    if not name.startswith("_") and isinstance(value, type)
}
assert public_types == set(HEADLINE) | {"Symbols", "FeynkitError"}, public_types
for name in (
    "AmplitudeRequest",
    "CrossSectionRequest",
    "Restrict",
    "TopologyRules",
    "Bridges",
    "Veto",
    "Run",
    "Loops",
    "Orders",
    "Cuts",
    "Naming",
    "NumeratorOptions",
    "Grouping",
    "Selection",
    "Symmetrize",
    "DiagramSet",
    "RoutedSet",
    "FeynmanDiagramSet",
    "FeynmanDiagramIterator",
    "GenerationError",
    "ThreeMomentum",
    "Boost",
    "Rotation",
    "Helicity",
    "JetDefinition",
    "AmplitudeOptions",
    "ModelError",
    "Particle",
    "LoadedModel",
    "CffRepresentation",
    "LtdRepresentation",
    "EnergySurface",
    "CffError",
    "ObservableEvent",
    "ObservableAccumulator",
    "IntegralMapping",
    "TensorReductionError",
):
    assert not hasattr(feynkit, name), name
    assert name not in getattr(feynkit, "__all__", ()), name
    try:
        exec(f"from symbolica.community.hepkit import {name}", {})  # noqa: S102
    except ImportError:
        pass
    else:
        raise AssertionError(f"{name} is still importable from the package root")

# Domain errors derive from the package base error and live in their submodules.
for owner, error in (
    ("model", "ModelError"),
    ("ufo", "UfoLoadError"),
    ("diagram", "GenerationError"),
    ("diagram", "DiagramError"),
    ("amplitude", "AmplitudeError"),
    ("kinematics", "KinematicsError"),
    ("observables", "ObservableError"),
    ("energy", "CffError"),
    ("integrals", "IntegralFamilyError"),
    ("tensor", "TensorReductionError"),
):
    error_type = getattr(getattr(feynkit, owner), error)
    assert issubclass(error_type, feynkit.FeynkitError), error
    assert error_type.__module__ == f"{PACKAGE}.{owner}", error

for exported_type, owner in (
    (feynkit.energy.CffRepresentation, "energy"),
    (feynkit.energy.LtdRepresentation, "energy"),
    (feynkit.kinematics.JetDefinition, "kinematics"),
    (feynkit.kinematics.Helicity, "kinematics"),
    (feynkit.observables.ObservableEvent, "observables"),
    (feynkit.observables.ObservableEntry, "observables"),
    (feynkit.observables.ObservableQuantity, "observables"),
    (feynkit.observables.ObservableAccumulator, "observables"),
    (feynkit.observables.ObservableSnapshot, "observables"),
    (feynkit.diagram.TopologyRules, "diagram"),
    (feynkit.diagram.AmplitudeRequest, "diagram"),
    (feynkit.diagram.CrossSectionRequest, "diagram"),
    (feynkit.diagram.DiagramSet, "diagram"),
    (feynkit.diagram.RoutedSet, "diagram"),
    (feynkit.diagram.FeynmanDiagramSet, "diagram"),
    (feynkit.diagram.FeynmanDiagramIterator, "diagram"),
    (feynkit.diagram.Restrict, "diagram"),
    (feynkit.ufo.LoadedModel, "ufo"),
    (feynkit.model.Particle, "model"),
    (feynkit.amplitude.AmplitudeOptions, "amplitude"),
    (feynkit.integrals.IntegralMapping, "integrals"),
):
    assert exported_type.__module__ == f"{PACKAGE}.{owner}", exported_type

momentum = ThreeMomentum(3.0, 4.0, 0.0).on_shell()
assert momentum.components() == (5.0, 3.0, 4.0, 0.0)
assert Expression.__module__ == "symbolica.core"

quantity_definition = {"type": "particle", "pdgs": [1], "quantity": "Px"}
quantity = feynkit.observables.ObservableQuantity(json.dumps(quantity_definition))
events = [
    feynkit.observables.ObservableEvent(
        [], [feynkit.FourMomentum(4, 0.75, 0, 0)], [], [1], (10, 0)
    ),
    feynkit.observables.ObservableEvent(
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
        feynkit.observables.ObservableEvent(
            incoming, outgoing, incoming_pdgs, outgoing_pdgs
        )
    except feynkit.observables.ObservableError as error:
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
accumulator = feynkit.observables.ObservableAccumulator(observable_settings)
assert all(accumulator.passes_selectors(event) for event in events)
accumulator.accumulate_sample([events])
accumulator.accumulate_sample([events], coefficient=0)
snapshot = accumulator.snapshot()
raw_histogram = json.loads(snapshot.to_json())["histograms"]["px"]
assert raw_histogram["sample_count"] == 2
assert raw_histogram["statistics"]["mitigated_cluster_count"] == 1
assert [entry["sum_weights"] for entry in raw_histogram["bins"]] == [2, 2]
restored = feynkit.observables.ObservableSnapshot.from_json(snapshot.to_json())
resumed = feynkit.observables.ObservableAccumulator(observable_settings)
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
